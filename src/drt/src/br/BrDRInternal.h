// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Internal implementation header for BonnRoute detailed routing.
// Private to src/drt/src/br/.

#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "br/BonnRouteDR.h"
#include "br/BonnRouteDRParams.h"
#include "br/BrAccessFootprint.h"
#include "br/BrBusyThreads.h"
#include "br/BrCore.h"
#include "br/BrDistanceRules.h"
#include "br/BrFastGrid.h"
#include "br/BrGeometry.h"
#include "br/BrOffTrackSearch.h"
#include "br/BrOrderedBoxSchedule.h"
#include "br/BrPartialRipup.h"
#include "br/BrPatchEco.h"
#include "br/BrPathCleanup.h"
#include "br/BrPinAccess.h"
#include "br/BrPotentialOracle.h"
#include "br/BrSameNetRules.h"
#include "br/BrShapeGrid.h"
#include "br/BrTailPipeline.h"
#include "br/BrWireModel.h"
#include "db/obj/frBTerm.h"
#include "db/obj/frBlockObject.h"
#include "db/obj/frInstTerm.h"
#include "frBaseTypes.h"
#include "frRTree.h"
#include "frRegionQuery.h"
#include "odb/dbTransform.h"
#include "odb/geom.h"

namespace odb {
class dbBlock;
}

namespace utl {
class Logger;
}

namespace drt {

class frBlock;
class frDesign;
class frInst;
class frLayer;
class frNet;
class frViaDef;
struct RouterConfiguration;

namespace br_detail {

inline br::Rect brRect(const odb::Rect& r)
{
  return {r.xMin(), r.yMin(), r.xMax(), r.yMax()};
}

inline br::ShapeType routedType(const br::ShapeRole role)
{
  return role == br::ShapeRole::kPreferredWire
                 || role == br::ShapeRole::kNonPreferredWire
                 || role == br::ShapeRole::kRealWire
             ? br::ShapeType::kWire
             : br::ShapeType::kVia;
}

inline br::Box toBox(const odb::Rect& r)
{
  return {r.xMin(), r.yMin(), r.xMax(), r.yMax()};
}

inline odb::Rect toRect(const br::Box& b)
{
  return odb::Rect(b.xlo, b.ylo, b.xhi, b.yhi);
}

inline br::GridPoint toGrid(const odb::Point& p)
{
  return {p.x(), p.y()};
}

inline odb::Point toPoint(const br::GridPoint& p)
{
  return odb::Point(p.x, p.y);
}

// The lattice isometry of an odb transform (images of three points).
inline br::Isometry isometryOf(const odb::dbTransform& t)
{
  odb::Point o(0, 0);
  odb::Point ex(1, 0);
  odb::Point ey(0, 1);
  t.apply(o);
  t.apply(ex);
  t.apply(ey);
  br::Isometry m;
  m.m00 = ex.x() - o.x();
  m.m10 = ex.y() - o.y();
  m.m01 = ey.x() - o.x();
  m.m11 = ey.y() - o.y();
  m.dx = o.x();
  m.dy = o.y();
  return m;
}

// The net's pins (instance and top-level terms) whose shapes on `layer`
// contain p, with those shapes.
template <typename F>
void forEachNetPinAt(frRegionQuery* rq,
                     const frNet* net,
                     const frLayerNum layer,
                     const odb::Point& p,
                     F&& fn)
{
  frRegionQuery::Objects<frBlockObject> result;
  rq->query(odb::Rect(p, p), layer, result);
  for (const auto& [rect, obj] : result) {
    const frNet* owner = nullptr;
    if (obj->typeId() == frcInstTerm) {
      owner = static_cast<const frInstTerm*>(obj)->getNet();
    } else if (obj->typeId() == frcBTerm) {
      owner = static_cast<const frBTerm*>(obj)->getNet();
    }
    if (owner == net && rect.intersects(p)) {
      fn(obj, rect);
    }
  }
}

}  // namespace br_detail

class BonnRouteDRImpl
{
 public:
  // block: source of the global routing congestion (dbGCellGrid) used by
  // wire spreading; may be nullptr.
  BonnRouteDRImpl(frDesign* design,
                  utl::Logger* logger,
                  RouterConfiguration* router_cfg,
                  const BonnRouteDRParams& params,
                  odb::dbBlock* block = nullptr);
  ~BonnRouteDRImpl();
  bool spreadLayer(int z) const;
  void buildJogTiles();

  void main();

  // Incremental mode (BrIncremental.cpp, arXiv:2111.06169 Sec. 5.2).
  // True if this routing space belongs to `design` and can be updated.
  bool residentFor(const frDesign* design) const;
  // Builds the routing space from the design and its existing routing
  // (first call without BonnRoute, or incremental_resident 0).
  void buildFromDesign();
  // After main(): turns the routes written by main() into input routing and
  // releases all reservations, so that later incremental calls start from
  // the routing space of the design as written.
  void keepRoutingSpace();
  // Updates the routing space with the design changes, routes the nets
  // that need routing against the existing routing and writes them;
  // `regions` receives the areas FlexDR checks afterwards.
  void routeIncremental(std::vector<odb::Rect>& regions);
  void setPatchEcoCallback(BonnRouteDR::PatchEcoCallback cb)
  {
    patch_eco_cb_ = std::move(cb);
  }

 private:
  struct LayerInfo
  {
    frLayerNum fr = 0;
    frLayer* layer = nullptr;
    frCoord width = 0;
    frCoord pitch = 0;
    bool horizontal = true;
    // Via to the next track layer and its shapes relative to the origin.
    const frViaDef* up_via = nullptr;
    odb::Rect up_pad;    // bottom pad on this layer
    odb::Rect up_cut;    // cut on fr + 1
    odb::Rect down_pad;  // top pad of the via coming from below
    frCoord cut_spacing = 0;
    frCoord eol_width = 0;
    frCoord eol_space = 0;
  };
  // Routed geometry of one net, as written to frNet.
  // Routed geometry; wire_type selects the width (wires) and the NDR
  // spacing of the shapes (Sec. 3.2); access paths keep the default rule,
  // as drt tapers NDR wires at pins.
  struct OutWire
  {
    frLayerNum layer;
    odb::Point begin;
    odb::Point end;
    // A min-area extension beyond a via at `begin`: written as a patch wire
    // (FlexDR's form; its connectivity check removes dangling segments).
    bool patch = false;
    int wire_type = 0;
  };
  struct OutVia
  {
    const frViaDef* def;
    odb::Point point;
    int wire_type = 0;
  };
  // A shape on a drt layer; role selects its shape class (Sec. 3.1), ndr
  // the nondefault rule of a routed shape of an NDR net.
  struct RShape
  {
    frLayerNum layer;
    odb::Rect rect;
    br::ShapeRole role = br::ShapeRole::kFixed;
    int ndr = 0;
  };
  struct AccessOption
  {
    size_t vertex = 0;
    br::Cost cost = 0;
    int z = 0;
    std::vector<OutWire> wires;
    std::vector<OutVia> vias;
    // Planar access: the stub ends on the pin at `ap` (truncated end).
    bool planar = false;
    odb::Point ap;
    frLayerNum ap_layer = 0;
    // The path from the pin to the vertex as route nodes (drt layer
    // numbers); the post-processing combines it with on-track paths.
    std::vector<br::RouteNode> route;
    // Generated on the blockage grid (legality is checked for all shapes).
    bool offtrack = false;
    // Index in `vias` of the access point's own via, whose pin-layer pad
    // and cut pin access has checked; -1 if none.
    int pin_via = -1;
  };
  struct Term
  {
    std::vector<AccessOption> options;
    std::vector<RShape> reservation;
    bool reservation_active = false;
    int chosen = -1;
    // The pin, for dynamic generation of access paths.
    frInstTerm* inst_term = nullptr;
    frBTerm* bterm = nullptr;
    int primary = -1;
  };
  bool pinViaCorner(const Term& term, const OutVia& via) const;
  // Why a net is left to FlexDR (reportLeftNets): the step at which its
  // last connect() failed, the outcome of its last rip-up sequence, and the
  // output guard that dropped its routing.
  enum LeftStep : uint8_t
  {
    kLeftNone = 0,
    kLeftAccess,        // a pin without a feasible access option
    kLeftNoPath,        // a connection without a path in the net's area
    kLeftSearchBudget,  // a search stopped at its label or effort budget
    kNumLeftSteps
  };
  enum RipupOutcome : uint8_t
  {
    kRipupNotStarted = 0,
    kRipupBudget,         // the phase's effort budget was used up
    kRipupDepth,          // ripup_depth reached
    kRipupNoPath,         // no path in rip-up mode (LeftStep says why)
    kRipupVictimLimit,    // a victim was ripped up max_ripups times already
    kRipupVictimFailed,   // a victim could not be routed again
    kRipupVictimLevel,    // a victim above the pass's rip-up level
    kRipupVictimOutside,  // a victim not resident in the partition region
    kNumRipupOutcomes
  };
  // Rip-up sequences of one worker: where the running sequence failed first
  // (outcome and depth of that call) and counters.
  struct RipupState
  {
    uint8_t outcome = kRipupNotStarted;
    int outcome_depth = 0;
    int64_t sequences = 0;
    int64_t routed = 0;
    int64_t budget_skips = 0;
    int64_t events = 0;  // victims ripped up
    int64_t rollbacks = 0;
    int64_t plain_connects = 0;
    int64_t mode_connects = 0;
    double plain_seconds = 0;
    double mode_seconds = 0;
    // Victims ripped up, by their rip-up level (index 1..6).
    std::array<int64_t, br::kMaxRemovableLevel + 1> victims_by_level{};
    // Sequences that failed at a victim above the pass's level, at a victim
    // outside the partition region.
    int64_t victim_level_failures = 0;
    int64_t victim_outside_failures = 0;
    int64_t settled = 0;
    // partial_ripup statistics.
    int64_t partial_victims = 0;
    int64_t partial_no_reconnect = 0;
    int64_t partial_fallbacks = 0;
    int64_t partial_shapes_kept = 0;
    int64_t partial_shapes_removed = 0;
  };
  enum LeftGuard : uint8_t
  {
    kGuardNone = 0,
    kGuardPinContact,      // a pin contact away from the pin's access points
    kGuardOnTrack,         // a wire off the tracks of an on-track-only layer
    kGuardMissingContact,  // a pin without a contact FlexDR recognises
  };
  // What blocks the access options of a pin at the end of routing, the
  // least severe kind over its options.
  enum AccessBlock : uint8_t
  {
    kAccessNoOption = 0,  // the pin has no access option
    kAccessFeasible,      // an option is legal now
    kAccessRouted,        // routed shapes of other nets only
    kAccessReservation,   // reservations of other nets
    kAccessFixed,         // blockages or pins of other nets
    kNumAccessBlocks
  };
  // D1 S2: the connections a net closed so far, from which connect
  // resumes: joined terms (term 0 always), terms whose access path is part
  // of a post-processed connection, chosen access options, track vertices
  // that carry metal (sources of later connections), and the geometry.
  struct PartialState
  {
    bool valid = false;
    int net = -1;  // the net whose connect produced it
    int joined = 0;
    std::vector<char> connected;
    std::vector<char> consumed;
    std::vector<int> chosen;
    std::vector<size_t> tree;
    // partial_ripup: additional surviving multi-terminal components beyond
    // component 0 (whose vertices are in `tree`), to be reconnected into one
    // tree without tearing down healthy branches.
    std::vector<std::vector<size_t>> extra_components;
    std::vector<std::vector<int>> extra_component_terms;
    std::vector<OutWire> wires;
    std::vector<OutVia> vias;
  };
  struct NetData
  {
    frNet* net = nullptr;
    int id = 0;
    uint8_t left_step = kLeftNone;
    int left_term = -1;
    uint8_t ripup_outcome = kRipupNotStarted;
    uint8_t left_guard = kGuardNone;
    std::vector<Term> terms;
    std::vector<OutWire> wires;
    std::vector<OutVia> vias;
    std::vector<RShape> shapes;  // committed shapes
    std::vector<RShape> pins;    // pin shapes in the shape grid
    std::vector<std::pair<frLayerNum, odb::Point>> pin_points;
    // planar_first: lower vertices of vias the searches may not place
    // (pad on an own pin, neither FlexPA-approved nor clean); sorted.
    std::vector<size_t> forbidden_pin_vias;
    // Legal input wires reserved for this net (arXiv:2111.06169 Sec. 5.2)
    // and the track-graph edges they cover.
    std::vector<RShape> input_reservation;
    bool input_reserved = false;
    std::vector<br::DiscountRun> discount_runs;
    // Guide tiles (z, tile x, tile y), deduplicated.
    std::vector<std::array<int, 3>> guide_tiles;
    // Tiles (z, tile x * tiles_y + tile y) with GR extra space for the net.
    std::vector<std::pair<int, int>> extra_space_tiles;
    // Timing attributes loaded from kTimingProperty (grt/BonnRouteTiming.h).
    bool has_timing = false;
    double timing_slack = 0.0;
    double timing_criticality = 0.0;
    double timing_weight = 0.0;
    int timing_min_layer = 0;  // 1-based routing level from property
    bool spread_critical = false;
    bool timing_priority = false;
    // Lowest track layer z with zero layer-range penalty (-1: no penalty).
    int preferred_min_z = -1;
    std::vector<br::Cost> layer_wire_penalty;
    // Routing read from the design (incremental mode, Sec. 5.2): routed
    // shapes of the net in the routing space while input_present.
    std::vector<RShape> input_shapes;
    bool input_present = false;
    // The input shapes were ripped up in this call: the frNet's routing is
    // replaced when the net is written.
    bool input_removed = false;
    // Terms built for this incremental call (access and guide tiles).
    bool prepared = false;
    // Kept pin-to-pin paths of the input routing are a terminal of the
    // net in this call (Fig. 9 of arXiv:2111.06169).
    bool keeps_input = false;
    // The frNet was deleted from the design.
    bool dead = false;
    // Fingerprints of the frNet's routing and pins at the last update.
    uint64_t routing_fp = 0;
    uint64_t terms_fp = 0;
    int ripups = 0;
    bool routed = false;
    bool failed = false;
    bool skip = false;
    // Sec. 4.4 / 5.1: the net's connections failed in the guide area; its
    // next attempt starts in the area dilated by retry_dilation.
    bool dilated_area = false;
    // Sec. 5.1: the net has a nondefault wire type, or a pin, reservation
    // or access path shape of a wide class; its updates and queries reach
    // the layer's whole rule distance (buildPartitionHalos, markWideNets).
    bool wide_shapes = false;
    // Highest track layer of the net's search area in this call (-1: no
    // limit); incremental_diode_node sets 0.
    int max_layer = -1;
    int64_t hpwl = 0;
    // Wire type (Sec. 3.2): 0 = default rule, else the net's NDR.
    int wire_type = 0;
    // keep_partial: shapes holds the committed shapes of partial_state.
    bool partial = false;
    PartialState partial_state;
  };

  // partition_check (Sec. 5.1): the steps of a net's unit of work, the
  // phases they run in, and per (phase, step, read / write) the number of
  // units by the tiles their accesses reach beyond the net's core tile box.
  enum FootprintStep
  {
    kStepAccess = 0,   // own-shape overlay, access option legality
    kStepRegenerate,   // dynamic generation of access paths
    kStepSearch,       // connections in the guide area
    kStepRetrySearch,  // the net again in the area dilated by retry_dilation
    kStepCommit,       // conflict check and insertion of the routed shapes
    kStepRelease,      // release of the reservations
    kNumFootprintSteps
  };
  enum FootprintPhase
  {
    kPhaseRegion = 0,  // a net of a partition region
    kPhaseTailSearch,  // speculative search of a tail attempt
    kPhaseTailCommit,  // decision and commit of a tail attempt
    kNumFootprintPhases
  };
  struct FootprintStats
  {
    static constexpr int kReachBins = 10;  // 0 .. 8 tiles, 9 or more
    using Histogram = std::array<int64_t, kReachBins>;
    std::array<int64_t, kNumFootprintPhases> units{};
    std::array<int64_t, kNumFootprintPhases> outside_box_units{};
    std::array<int64_t, kNumFootprintPhases> outside_region_units{};
    // [phase][step][0 reads, 1 writes]
    std::array<std::array<std::array<Histogram, 2>, kNumFootprintSteps>,
               kNumFootprintPhases>
        reach{};
    // The first units whose accesses left their partition region.
    std::vector<std::string> region_examples;
  };

  // Per-thread search state (Sec. 5.1: nets in disjoint areas are routed
  // in parallel).
  struct alignas(64) Worker
  {
    // partition_check: the accesses of the net being routed, its phase, and
    // the statistics of the units finished on this worker.
    br::AccessFootprint footprint;
    FootprintPhase footprint_phase = kPhaseRegion;
    FootprintStats footprint_stats;
    // Searching in a speculative batch: read-only on shared routing space.
    bool speculative = false;
    bool defer_history = false;
    // Sec. 5.1: the partition region of the thread (nullptr: the whole
    // chip). A net continues in the dilated area only where that area's tile
    // box lies inside the region; otherwise connect() stops and sets
    // area_deferred, and the net continues in a later partition or the tail.
    const br::TileBox* limit = nullptr;
    bool area_deferred = false;
    // Bound on dynamically regenerated access options (speculative tail box or
    // region/box rip-up limit): new options whose dilated area leaves this box
    // are discarded so scheduled tile boxes stay exact.
    const br::TileBox* access_box = nullptr;
    int access_box_dilation = 0;
    // Rip-up mode: shapes up to this rip-up level may be removed.
    br::RipupLevel max_ripup_level = br::kMaxRemovableLevel;
    // region_ripup_effort: the rip-up sequences of this worker's regions,
    // the vertices they settled in the current region, and the rip-up
    // history increments of its regions (merged into the fast grid after
    // each partition; increments commute).
    RipupState ripup;
    int64_t region_ripup_settled = 0;
    std::vector<size_t> history_bumps;
    // keep_partial: progress of the last failed connectInRegion, partial
    // commits of the regions, connects that resumed a partial net.
    PartialState progress;
    int64_t partial_commits = 0;
    int64_t partial_resumes = 0;
    int64_t tail_partial_commits = 0;
    // Vertices settled by this worker's tail searches whose attempt was
    // decided as a conflict (ripup_effort_conflicts_excluded).
    int64_t conflict_settled = 0;
    int64_t area_deferrals = 0;
    // Settled-vertex budget of the current connect (0: none), the settled
    // count at its start, and whether a search was skipped for it.
    int64_t effort_budget = 0;
    int conflict_pass = 0;
    int64_t effort_start = 0;
    bool effort_exceeded = false;
    // Spreading tiles of the net being routed (extra space mode).
    std::vector<std::vector<uint8_t>> spread_mask;
    br::Region region;
    std::unique_ptr<br::PathSearch> search;
    std::unique_ptr<br::IntervalSearch> interval_search;
    br::PotentialOracle potential;
    int64_t potential_fallbacks = 0;
    double potential_seconds = 0;
    int64_t potential_checks = 0;
    int64_t potential_mismatches = 0;
    // potential_check: pops and settled vertices of the checked searches
    // with the potential and of their pi_H repetitions (same state).
    int64_t potential_check_pops = 0;
    int64_t potential_check_settled = 0;
    int64_t potential_check_plain_pops = 0;
    int64_t potential_check_plain_settled = 0;
    // Guide path of the last buildPathRegion: planar tile steps minus the
    // tile distance of its ends.
    int path_detour = 0;
    // Scratch of the guide-path search for connection regions.
    std::vector<uint32_t> tile_guide;
    std::vector<uint32_t> tile_seen;
    std::vector<uint32_t> tile_target;
    std::vector<int64_t> tile_parent;
    uint32_t tile_epoch = 0;
    // Sec. 5.1: a thread changes the routing space only inside its region;
    // shape grid and fast grid are chunked by global routing tile, so the
    // worker updates them in place. Its configuration transitions are
    // memoised here.
    br::ShapeGridWriteCache cache;
    // The net being connected: its own shapes, the fast-grid overlay with
    // them removed and the reader of connect's own legality checks.
    std::vector<br::FastGridBuilder::OwnShape> own_shapes;
    br::FastGridOverlay overlay;
    br::FastGridReader reader;
    int64_t connects = 0;
    int64_t own_shape_count = 0;
    int64_t fast_grid_queries = 0;
    int64_t checker_queries = 0;
    int64_t aborted_searches = 0;
    br::CleanupStats cleanup;
    int64_t regenerations = 0;
    int64_t ripup_regenerations = 0;
    int64_t tail_regenerations = 0;
    // connect() calls that failed because a pin had no feasible access
    // option even after dynamic generation.
    int64_t access_failures = 0;
    // (net, term) of each such failure (offtrack_access_report only).
    std::vector<std::pair<int, int>> access_failure_terms;
    int64_t regenerated_paths = 0;
    int64_t searches = 0;
    int64_t path_region_searches = 0;
    // connection_path_first: guide-path searches of connections of a net in
    // a dilated area or in rip-up mode, and those that found a path.
    int64_t path_first_searches = 0;
    int64_t path_first_found = 0;
    int64_t heap_pops = 0;
    int64_t held_pops = 0;
    int64_t ray_inline_steps = 0;
    int64_t pattern_fast_hits = 0;
    int64_t settled = 0;
  };
  struct RipupCandidate
  {
    std::optional<NetData> net;
    bool found = false;
    uint64_t net_version = 0;
    br::TileBox reads;
    std::vector<size_t> history;
    int64_t settled = 0;
    double seconds = 0;
  };

  struct RipupBatch
  {
    size_t first = 0;
    std::vector<RipupCandidate> candidates;
    std::vector<uint64_t> net_versions;
    br::TileBox previous_writes;
    int64_t searched = 0;
    int64_t reused = 0;
    int64_t invalidated = 0;
    int64_t searched_settled = 0;
    int64_t reused_settled = 0;
    double search_seconds = 0;
  };

  // Saved routing of a net, for restoring a failed rip-up sequence.
  struct SavedRouting
  {
    int net;
    bool was_routed;
    std::vector<OutWire> wires;
    std::vector<OutVia> vias;
    std::vector<std::pair<frLayerNum, odb::Point>> pin_points;
    std::vector<int> chosen;
    std::vector<char> reserved;
    std::vector<size_t> option_counts;
    bool input_reserved;
    bool was_partial = false;
    PartialState partial_state;
    bool input_present;
  };

  void buildTrackGraph();
  void buildFixed();
  void buildNets();
  void buildAccess(NetData& net);
  void reserveAccess(NetData& net);

  // Off-track pin access (Sec. 3.7-3.8, 4.3-4.4); see OffTrack.md.
  class Legality;
  // Same-net label rules of a net's searches (BonnRouteLabelRules.h).
  class LabelRules;
  struct AccessStats
  {
    int64_t pins = 0;
    int64_t searches = 0;
    int64_t paths = 0;
    int64_t empty = 0;
    int64_t fallback = 0;
    int64_t drc_rejected = 0;
    int64_t same_net_rejected = 0;
    int64_t offgrid_rejected = 0;
    int64_t grid_vertices = 0;
    int64_t settled = 0;
    double search_seconds = 0;
    int64_t instances = 0;
    int64_t classes = 0;
    int64_t class_reused = 0;
    int64_t reselected = 0;
    int64_t mapping_failed = 0;
    int64_t selections = 0;
    int64_t selection_nodes = 0;
    int64_t selection_optimal = 0;
    int64_t primaries = 0;
    double seconds = 0;
    // Why catalogues stayed empty, and the first such pins.
    int64_t empty_no_pin = 0;
    int64_t empty_no_targets = 0;
    int64_t empty_no_path = 0;
    int64_t empty_rejected = 0;
    int64_t macro_pins = 0;
    int64_t member_regenerated = 0;
    // offtrack_algorithm3_fallback: instances with a pin without a primary
    // path on the Hanan grid, and those whose Algorithm 3 catalogues assign
    // more pins.
    int64_t fallback_instances = 0;
    int64_t fallback_improved = 0;
    // offtrack_complete_selection: instances whose selection is complete
    // after the variants, instances that keep a pin without a primary path,
    // and the instances per kept variant (index into the variant list).
    int64_t completion_complete = 0;
    int64_t completion_incomplete = 0;
    std::array<int64_t, 8> completion_kept{};
    // D10 pin classes: classes, mapped paths of member pins and those
    // illegal at the member.
    int64_t pin_classes = 0;
    int64_t mapped_options = 0;
    int64_t mapped_dropped = 0;
    // Sampled comparison of a member pin's mapped catalogue with the one
    // generated at the member: sampled pins, equal (target, cost) sets,
    // pins whose whole search environment equals the representative's
    // (and of those, related by a translation, and their unequal sets).
    int64_t sample_pins = 0;
    int64_t sample_equal = 0;
    int64_t sample_mapped_only = 0;  // (target, cost) only in the mapped
    int64_t sample_own_only = 0;     // (target, cost) only in the own
    int64_t sample_same_environment = 0;
    int64_t sample_same_environment_translated = 0;
    int64_t sample_same_environment_translated_unequal = 0;
    // M3 (c): blockage-grid lines and vertices inside the window with the
    // grid in use and with the other grid (Hanan / Algorithm 3).
    int64_t grid_lines = 0;
    int64_t grid_lines_other = 0;
    int64_t grid_vertices_other = 0;
    int64_t search_states = 0;
    std::vector<std::string> empty_examples;
    // Thread seconds of the catalogue steps besides the search: on-track
    // targets, obstacle collection, blockage grid, exact path checks, and
    // the conflict-free selection.
    double target_seconds = 0;
    double blockage_seconds = 0;
    double grid_seconds = 0;
    double check_seconds = 0;
    double selection_seconds = 0;
    void add(const AccessStats& o);
  };
  // Wall seconds of the steps of buildOffTrackAccess (verbose log).
  struct AccessPhases
  {
    double pin_map = 0;
    double signatures = 0;
    double classification = 0;
    double class_catalogues = 0;
    double members = 0;
    double member_mapping = 0;
    double member_legality = 0;
    double member_catalogues = 0;
    double member_solve = 0;
    double member_reservations = 0;
    double top_level_pins = 0;
  };
  AccessPhases access_phases_;
  // Wall seconds of the setup steps of main() (verbose log).
  struct SetupPhases
  {
    double track_graph = 0;
    double routing_space = 0;
    double spreading = 0;
    double workers = 0;
    double nets = 0;
    double fixed_insert = 0;  // total: query, classes, shape-grid insert
    double fixed_query = 0;
    double fixed_classes = 0;
    double fast_grid_rebuild = 0;
    double compaction = 0;
    double same_net_rules = 0;
    double guide_tiles_and_stubs = 0;
    double offtrack_access = 0;
    double stub_reservations = 0;
    double input_wires = 0;
  };
  SetupPhases setup_phases_;
  // Fingerprints of the access catalogues, primaries and reservations after
  // setup, and of the routing before writeNets (verbose log).
  uint64_t accessDigest() const;
  uint64_t routingDigest() const;
  void buildSameNetRules();
  // pre_skip: net skip flags before buildAccess.
  void buildOffTrackAccess(const std::vector<char>& pre_skip);
  // offtrack_access_report: the catalogues and primary paths after setup,
  // and the access failures and left nets after routing.
  void reportOffTrackAccess() const;
  void reportAccessFailures() const;
  std::string termName(const Term& term) const;
  // Rectangles of the pin on its access layer (the lowest routing layer
  // that is a track layer or directly below the lowest one).
  // A start of catalogue paths: an access point with its up via, if any.
  struct AccessSource
  {
    frLayerNum layer = 0;
    odb::Point point;
    const frViaDef* via = nullptr;
    // The access point pin access chose for the pin (always for top-level
    // pins).
    bool preferred = true;
    bool corner = false;
  };
  // The access points of the pin of `term` (FlexDR's: the instance's pin
  // access index, no-rotation transform; index 0 for top-level pins).
  // `preferred_only`: the access point pin access chose per pin (the
  // instance pin's access point), else all of the pin access index.
  void accessSources(const Term& term,
                     std::vector<AccessSource>& out,
                     bool preferred_only = false) const;
  // Wires of a layer that must stay on its tracks in the preferred
  // direction (multi-patterned, RECTONLY, RIGHTWAYONGRIDONLY: drt treats
  // them as unidirectional; FlexDR cannot route a wrong-way piece there).
  bool onTracksOnly(frLayerNum layer) const;
  bool wireOnTracks(const OutWire& wire) const;
  int64_t wrong_way_nets_ = 0;
  int64_t connected_vias_ = 0;
  int64_t notch_fills_ = 0;
  void accessPointsOf(const frBlockObject* pin,
                      std::vector<br::RouteNode>& out) const;
  // Pin contacts of the net's geometry that are not access points (wire
  // ends truncated on a pin and via pads at the via origin); see
  // br::pinContactViolations.
  // With `vias`, via pads are counted instead of truncated ends.
  int64_t pinContactViolations(const NetData& net,
                               const std::vector<OutWire>& wires,
                               const std::vector<OutVia>& vias,
                               bool count_vias = false) const;
  // True unless p lies on a pin of `net` on `layer` away from its access
  // points (no new nodes there in the post-processing).
  bool nodeAllowed(int net, frLayerNum layer, const odb::Point& p) const;
  // p is an access point (on `layer`) of a pin of the net there.
  bool atAccessPoint(const NetData& net,
                     frLayerNum layer,
                     const odb::Point& p) const;
  // Pins of the net without a contact FlexDR recognises (a wire end in
  // the net's pin points, or a via at an access point), with writeNets'
  // split `wires`; such a net is left to FlexDR.
  int pinsWithoutContact(const NetData& net,
                         const std::vector<OutWire>& wires) const;
  int64_t uncontacted_nets_ = 0;
  int64_t uncontacted_pins_ = 0;
  int64_t guard_nets_ = 0;
  int64_t guard_contacts_ = 0;
  // Via pads on pins away from access points (not a FlexDR term: retained
  // vias are never marked connected); reported only.
  int64_t guard_via_contacts_ = 0;
  bool pinShapes(const Term& term,
                 frLayerNum& layer,
                 std::vector<odb::Rect>& rects) const;
  // Catalogue of the pin's off-track access paths against the current
  // routing space (Sec. 4.3).
  // `extra_radius` pitches beyond offtrack_radius (dynamic generation).
  void offTrackCatalogue(int net,
                         const Term& term,
                         const Worker* worker,
                         std::vector<AccessOption>& out,
                         AccessStats& stats,
                         const br::CatalogueVariant& variant
                         = br::CatalogueVariant()) const;
  void candidateOf(const AccessOption& option,
                   int net,
                   br::AccessCandidate& candidate) const;
  // Chooses primary paths for `pins` (net ids per pin) by destructive
  // bounding; -1 for pins without a feasible path.
  std::vector<int> choosePrimaries(
      const std::vector<const std::vector<AccessOption>*>& catalogues,
      const std::vector<int>& nets,
      AccessStats& stats) const;
  bool regenerateAccess(NetData& net, int t, Worker& worker);
  // term.options := catalogue followed by the term's access stubs.
  static void keepStubs(Term& term, std::vector<AccessOption>& catalogue);
  bool optionLegal(const AccessOption& option,
                   int net,
                   const Worker* worker) const;
  bool optionRemovable(const AccessOption& option,
                       int net,
                       br::RipupLevel max_level) const;
  bool shapeExceedsLevel(const RShape& shape,
                         int net,
                         br::RipupLevel max_level) const;
  bool routedExceedsLevel(const RShape& shape,
                          int net,
                          br::RipupLevel max_level) const;
  bool optionFitsAccessBox(const NetData& net,
                           const AccessOption& opt,
                           const br::TileBox& box,
                           int dilation) const;
  void applyCriticalRipupLevels();
  const frViaDef* viaDefAbove(frLayerNum lower) const;
  // Route nodes -> wires and vias of the net; via defs of `hints` at their
  // points take precedence over the defaults.
  void routeToGeometry(const std::vector<br::RouteNode>& nodes,
                       const std::vector<OutVia>& hints,
                       NetData& net) const;
  // Sec. 4.4 post-processing of one connection.
  void postprocessConnection(std::vector<br::RouteNode>& nodes,
                             const std::vector<OutVia>& hints,
                             int net,
                             Worker& worker,
                             std::vector<OutWire>& patches) const;
  // `local`: the worker whose region contains the net (Sec. 5.1).
  // Releasing with `pending` collects the fast-grid recomputation there for
  // one later flush; without it the release flushes at once.
  void setReservations(NetData& net,
                       bool active,
                       Worker* local = nullptr,
                       br::FastGridBuilder::PendingRemovals* pending = nullptr);
  void reserveInputWires();
  void setInputReservation(NetData& net, bool active, Worker* local = nullptr);
  // Diff-net conflict with the shapes of an R-tree (input wires only).
  bool treeConflicts(const RTree<int>& tree,
                     const RShape& shape,
                     int net) const;
  // Cost unit of the search: discount_denominator when discounts are used.
  br::Cost unit() const { return graph_.wire_unit; }
  // Reservations need wire costs per DBU above 1 (discounted runs), which
  // only the vertex search supports; spreading and potentials work with
  // both searches.
  bool modernSearch() const { return params_.reservations; }
  // Tiles where global routing left room for spreading (Sec. 4.2).
  void buildSpreadTiles();
  void setReservation(Term& term,
                      int net,
                      bool active,
                      Worker* local = nullptr);
  void accessShapes(const AccessOption& option,
                    std::vector<RShape>& shapes) const;
  // extra_dilation enlarges the routing area of later rip-up passes.
  bool connect(NetData& net,
               bool ripup,
               Worker& worker,
               int extra_dilation = 0);
  bool connectWithoutOwnShapes(NetData& net,
                               bool ripup,
                               Worker& worker,
                               int extra_dilation);
  // plain_valid (connection_path_first 2, rip-up mode): the access options
  // that are legal without rip-up; nullptr: none. resume_from
  // (connection_path_first): the connections an attempt of this connect
  // closed in the guide area; the call continues from them instead of the
  // net's committed partial routing.
  bool connectInRegion(NetData& net,
                       int dilation,
                       bool ripup,
                       const std::vector<std::vector<char>>& valid,
                       Worker& worker,
                       const std::vector<std::vector<char>>* plain_valid
                       = nullptr,
                       const PartialState* resume_from = nullptr);
  // Measurement M5 (debug group bonnroute_search): one line per search of
  // connectInRegion; statistics only.
  void logSearchStatistics(const NetData& net,
                           const Worker& worker,
                           const br::SearchRequest& request,
                           const br::SearchResult& result,
                           bool path_region,
                           int dilation,
                           bool ripup) const;
  void buildRegion(const NetData& net, int dilation, br::Region& region);
  void buildGuideTiles(NetData& net);
  // Region of the guide path from the routed component to the nearest
  // unconnected terminal; false if the guides do not connect them.
  bool buildPathRegion(const NetData& net,
                       const std::vector<char>& connected,
                       const std::vector<size_t>& tree,
                       const std::vector<std::vector<char>>& valid,
                       Worker& worker,
                       const std::vector<std::vector<size_t>>* extra_targets
                       = nullptr,
                       const std::vector<char>* extra_connected = nullptr);
  // Tile box of the net's guides, access options and pins.
  br::TileBox netCoreTileBox(const NetData& net) const;
  // Highest track layer of the net's routing area: guides and access
  // options plus layer_dilation.
  int netTopLayer(const NetData& net) const;
  // Highest track layer of the access paths of the net's pins: the track
  // layer above each pin's layer (offTrackCatalogue, buildAccess).
  int netAccessTopLayer(const NetData& net) const;
  // Halo of the net's box: the larger of area_halo_tiles_ at netTopLayer
  // and access_halo_tiles_ at netAccessTopLayer.
  int netHaloTiles(const NetData& net) const;
  // Tile box of the net's searches and commit in its guide area dilated by
  // `dilation` tiles, with halo, clipped to the tile grid.
  br::TileBox netAreaTileBox(const NetData& net, int dilation) const;
  // Tile box of everything the net's searches may touch, with halo.
  void netTileBox(const NetData& net,
                  int& xlo,
                  int& ylo,
                  int& xhi,
                  int& yhi) const;
  // netTileBox clipped to the tile grid.
  br::TileBox netClippedTileBox(const NetData& net) const;
  // Tile box of a net in the speculative tail (adds margin for dynamically
  // regenerated access options when tail_regenerate_access is enabled).
  br::TileBox speculativeTileBox(const NetData& net) const;
  // partition_check: starts / ends recording the accesses of `net`'s unit
  // of work on `worker` (whose footprint the caller installed); `region`
  // is the partition region of the unit, if any.
  void beginFootprint(Worker& worker,
                      const NetData& net,
                      FootprintPhase phase,
                      const br::TileBox& box);
  void endFootprint(Worker& worker,
                    const NetData& net,
                    const br::TileBox* region);
  void reportFootprints();
  void routeParallel(const std::vector<int>& order, std::vector<int>& failed);
  // D6: the batch size policy of the speculative tail.
  br::TailBatchPolicy tailBatchPolicy() const;
  // DRT-9134 line of one tail pass; DRT-9135 when the counts are not
  // conserved.
  void reportTailOutcomes(const std::string& stage,
                          const br::TailOutcomes& outcomes) const;
  // settled_budget: stop starting sequences once the serial worker settled
  // this many vertices in the phase (0: unlimited).
  void routeRipupQueue(const std::vector<int>& failed,
                       int64_t settled_budget = 0);
  void repairConflicts(const std::vector<int>& failed);
  void repairJointly();
  // Ordered root decisions and recursive victim sequences of one pass.
  void routeSerialRipupPass(std::vector<int>& queue,
                            int pass,
                            int64_t settled_budget,
                            int64_t& serial_settled,
                            RipupBatch* batch);
  void searchRipupBatch(const std::vector<int>& queue,
                        size_t first,
                        int pass,
                        RipupBatch& batch);
  RipupCandidate* reuseRipupCandidate(size_t index, int net, RipupBatch& batch);
  void completeSerialRipup(int net,
                           bool routed,
                           const std::vector<SavedRouting>& journal,
                           std::vector<int>& unrouted);
  // ripup_partitions: one round of region-parallel rip-up sequences over
  // `queue` (pass `pass`); returns the settled vertices of the round.
  int64_t parallelRipupRound(const std::vector<int>& queue,
                             int pass,
                             int round,
                             int64_t settled_budget);
  // Parallel rip-up rounds: rounds, sequences, nets routed, rollbacks,
  // region budget stops, wall seconds.
  int64_t parallel_ripup_rounds_ = 0;
  int64_t parallel_ripup_sequences_ = 0;
  int64_t parallel_ripup_routed_ = 0;
  int64_t parallel_ripup_rollbacks_ = 0;
  int64_t parallel_ripup_budget_stops_ = 0;
  double parallel_ripup_seconds_ = 0;
  // ripup_boxes: one pass of the rip-up queue under OrderedBoxSchedule.
  // `queue` becomes the nets still unrouted; `settled` counts the vertices
  // the phase's sequences settled, against settled_budget.
  void routeRipupBoxes(std::vector<int>& queue,
                       int pass,
                       int64_t settled_budget,
                       int64_t& settled);
  // Box steps of a sequence: margin, 4 x margin, whole chip.
  static constexpr int kRipupBoxSteps = 3;
  struct RipupBoxStats
  {
    int64_t chunks = 0;
    std::array<int64_t, kRipupBoxSteps> sequences{};
    std::array<int64_t, kRipupBoxSteps> routed{};
    int64_t widened = 0;
    // ripup_box_chunk_retry: sequences run again in their own chunk.
    int64_t retried_in_chunk = 0;
    int64_t longest_chain = 0;
    // Sum of the chunks' longest chains (tasks) and critical paths (s).
    int64_t chain_sum = 0;
    double critical_path = 0;
    double wall = 0;
    double busy = 0;
    double capacity = 0;
    br::BusyThreads::Seconds busy_threads{};
  };
  RipupBoxStats ripup_box_stats_;
  // dependency_trace: the accesses of a footprint as trace text (tiles when
  // `tiles`, else tile boxes), and the trace file.
  static std::string traceAccesses(const br::AccessFootprint& footprint,
                                   bool tiles);
  void writeTrace(const std::vector<std::string>& lines);
  std::unique_ptr<std::ofstream> dependency_trace_out_;
  // try_plain: first try the connection without rip-up. The nets of the
  // rip-up queue have just failed that search, so their sequences start
  // with the rip-up mode search (which finds a legal path at no penalty
  // when one exists).
  // `worker` searches and `state` counts; `resident` (nullptr: the serial
  // phase) is the partition region the sequence stays in: victims must be
  // resident there and the worker's write cache is used.
  bool ripupSequence(int net,
                     int depth,
                     int dilation,
                     std::vector<SavedRouting>& journal,
                     bool try_plain,
                     Worker& worker,
                     RipupState& state,
                     const br::TileBox* resident,
                     RipupCandidate* candidate = nullptr);
  // region_ripup_effort: rip-up sequence of `net` inside `region` on the
  // region's thread; region_settled_start is the worker's settled count at
  // the region's start. True if the net is routed (and committed).
  bool regionRipup(NetData& net,
                   Worker& worker,
                   const br::TileBox& region,
                   int64_t region_settled_start);
  SavedRouting saveRouting(const NetData& net) const;
  // Rip-up sequences of the serial phase (outcome of the running sequence,
  // counters).
  RipupState serial_ripup_;
  // Kinds of shapes of other nets that `shape` violates: bit 0 blockages,
  // bit 1 pins, bit 2 reservations, bit 3 routed wires and vias.
  int blockerKinds(const RShape& shape, int net) const;
  AccessBlock accessBlock(const NetData& net, const Term& term) const;
  // Log: the nets left to FlexDR by cause; debug group bonnroute_left
  // prints one line per net.
  void reportLeftNets() const;
  int64_t input_wires_ = 0;
  int64_t input_reserved_ = 0;
  // `local`: the worker whose region contains the net (nullptr: serial).
  void restoreRouting(const SavedRouting& saved, Worker* local = nullptr);
  void pathToGeometry(const std::vector<size_t>& path, NetData& net) const;
  void shapesOf(const NetData& net, std::vector<RShape>& shapes) const;
  void viaShapes(const OutVia& via, std::vector<RShape>& shapes) const;
  RShape wireShape(const OutWire& wire) const;
  // Distance rules, shape classes and wire types from the drt tech (Sec.
  // 3.1, 3.2), the shape grid (Sec. 3.3), checker (3.4) and fast grid (3.6).
  void buildRoutingSpace();
  void rebuildFastGrid(const std::vector<uint8_t>* layers = nullptr);
  // Shape-grid layer of a drt layer, or -1: track layers, their cuts, and
  // the pin layer and cut directly below the lowest track layer.
  int gridLayer(const frLayerNum layer) const
  {
    if (layer < 0 || layer >= static_cast<int>(grid_of_fr_.size())) {
      return -1;
    }
    return grid_of_fr_[layer];
  }
  // Thread-safe (per-thread class cache).
  br::ClassId shapeClass(const RShape& shape, int grid_layer) const;
  // Grid layer above a cut layer that holds its inter-layer projection, or
  // -1 (Sec. 3.2).
  int projectionLayer(const int grid_layer) const
  {
    const int above = grid_layer + 2;
    if (grid_layer < track_grid_layers_ && grid_layer % 2 == 1
        && above < track_grid_layers_
        && shape_classes_.layer(above).projection_spacing > 0) {
      return above;
    }
    return -1;
  }
  // Inserts / removes a shape in the shape grid (with the inter-layer
  // projection of a cut, Sec. 3.2) and updates the fast grid (Sec. 3.6).
  // `pending`: removals of a group, recomputed by FastGridBuilder::flush().
  void changeShape(const RShape& shape,
                   br::ShapeType type,
                   int owner,
                   bool insert,
                   Worker* local,
                   br::FastGridBuilder::PendingRemovals* pending = nullptr,
                   bool update_fast_grid = true);
  // Sec. 4.4: the shapes of the components being connected (pins,
  // reservations), removed from routing space during the net's searches
  // through a fast-grid overlay.
  void ownShapes(const NetData& net,
                 std::vector<br::FastGridBuilder::OwnShape>& out) const;
  // Track-graph vertex kind usable by `net`: the fast grid, and where it
  // reports a blockage, the distance rule checker with the net's own
  // shapes treated as removed (Sec. 4.4).
  bool usable(size_t v, br::Kind kind, int net) const;
  void commitNet(NetData& net, Worker* local = nullptr);
  // Sec. 5.1: a sequence of balanced partitions into thread regions.
  // initial_regions: regions of the first partition, 0 = parameter;
  // stage names the step in the log.
  void routePartitions(const std::vector<int>& order,
                       std::vector<int>& failed,
                       int initial_regions = 0,
                       const char* stage = "partition");
  void routeSpeculative(const std::vector<int>& order,
                        std::vector<int>& failed,
                        const char* stage);
  // One pass of routeSpeculative: nets over the settled budget (0: none)
  // go to `deferred`, in net order. routeSpeculativePipeline schedules the
  // pass with TailLookahead (tail_lookahead) or TailPipeline.
  void routeSpeculativeBatches(const std::vector<int>& order,
                               std::vector<int>& failed,
                               std::vector<int>& deferred,
                               const std::string& stage,
                               int threads,
                               int64_t budget);
  void routeSpeculativePipeline(const std::vector<int>& order,
                                std::vector<int>& failed,
                                std::vector<int>& deferred,
                                const std::string& stage,
                                int threads,
                                int64_t budget);
  // Estimated search effort of a tail net (orders the searches of a batch).
  double tailSearchEstimate(const NetData& net) const;
  // Routing digest of all nets (FNV-1a over net id, routed flag, wires,
  // vias and pin points).
  uint64_t tailRoutingDigest() const;
  void partitionRegions(const std::vector<int>& nets,
                        const std::vector<std::array<int, 4>>& boxes,
                        int count,
                        bool shifted,
                        std::vector<std::array<int, 4>>& regions) const;
  void ripupNet(NetData& net, Worker* local = nullptr);
  // Sec. 3.4 / 4.4: component-level partial rip-up of `victim` against
  // `aggressor_shapes`. Returns true if partial rip-up was applied (leaving
  // `victim` either still fully routed or in `victim.partial` with surviving
  // multi-terminal components); false if caller should perform full ripupNet.
  bool partialRipupVictim(NetData& victim,
                          const std::vector<RShape>& aggressor_shapes,
                          Worker* local,
                          RipupState& state);
  void componentTrackVertices(const NetData& net,
                              const br::PartialComponent& comp,
                              std::vector<size_t>& out) const;
  // Removes the committed shapes of `net` from the routing space.
  void uncommitShapes(NetData& net, Worker* local);
  // keep_partial: whether `progress` joined more terms than the net's
  // committed partial routing (term 0 alone without one).
  static bool progressAdds(const NetData& net, const PartialState& progress)
  {
    return progress.valid && progress.net == net.id
           && progress.connected.size() == net.terms.size()
           && progress.joined > (net.partial ? net.partial_state.joined : 1);
  }
  // keep_partial: commits `state` as the net's partial routing.
  void commitPartial(NetData& net, const PartialState& state, Worker* local);
  // Rip-up victims: nets reported by the distance rule checker as blocking
  // the net's new shapes (Sec. 3.4, 4.2).
  void collectVictims(const NetData& net, std::vector<int>& victims) const;
  // Distance rule check of a shape against everything but `net`'s own
  // shapes (the adapter for off-track paths and pin access).
  bool shapeConflicts(const RShape& shape,
                      int net,
                      const Worker* worker = nullptr) const;
  // Conflicts with routed shapes and reservations of other nets only
  // (blockages and pins are not looked at): the pin-layer pad and cut of an
  // access point's via, whose fixed surroundings pin access checked.
  bool routedConflicts(const RShape& shape, int net) const;
  frCoord spacing(int z, frCoord width1, frCoord width2, frCoord prl) const;
  void writeNets();
  // Debug group bonnroute_same_net_trace (results unchanged): writes, per
  // routed net, the chosen access path of every pin and the routed wires
  // and vias to $RESULTS_DIR/bonnroute_same_net_trace.txt, so that a marker
  // of the hand-off state can be assigned to the access paths, the on-track
  // paths and the min-area pieces of its net.
  void writeSameNetTrace() const;
  // start_check: FlexPA's via check on the written vias (statistics only).
  void checkPathStarts();
  // FlexPA's via check (FlexPA::isViaViolationFree) of via `def` at p on the
  // pin `term` (frInstTerm or frBTerm) of `net`; with own_net_only, only
  // markers whose sources are all `net` count.
  bool viaCheckClean(frBlockObject* term,
                     frNet* net,
                     const frViaDef* def,
                     const odb::Point& p,
                     bool own_net_only) const;
  // planar_first: NetData::forbidden_pin_vias of every net, or of the nets
  // `only` (incremental calls: the nets prepared in the call).
  void buildPinViaLegality(const std::vector<int>* only = nullptr);
  // The access point of `term` (frInstTerm or frBTerm) at p on layer, or
  // nullptr.
  const frAccessPoint* accessPointAt(const frBlockObject* term,
                                     frLayerNum layer,
                                     const odb::Point& p) const;
  // Per-layer GCell-tile spatial index for notch fills of earlier nets.
  struct NotchFillIndex;
  // notch_fill for one written net; fills of earlier nets are in `fills` and
  // indexed in `fill_index`.
  void fillNotches(frNet* net,
                   int id,
                   std::vector<std::pair<frLayerNum, odb::Rect>>& fills,
                   NotchFillIndex& fill_index);
  // collapse_bridges: replace via up, one wire, via down by a wrong-way
  // wire on the lower layer where that wire is legal and neither via lies
  // on a pin of the net (pin contacts stay as routed). Returns the count.
  int64_t collapseBridges();
  // Generalized bridge collapse: replace via up, two perpendicular wires
  // (L-shape), via down by two perpendicular wires on the target layer.
  int64_t collapseLBridges();
  // Patch isolated stacked/boundary via pads on layers with min_area > 0
  // that were not covered by per-connection cleanup (e.g. connection-boundary
  // stacked vias). Returns {violations_found, patched}.
  std::pair<int64_t, int64_t> patchIsolatedViaMinArea();
  // Post-route DRC-verified antenna layer-jumper insertion before writeNets().
  // Returns {nets_improved, jumpers_inserted}.
  std::pair<int64_t, int64_t> insertAntennaJumpers();
  // Post-route DRC-verified multi-cut (double-via) DFM upgrade before
  // writeNets(). Returns {vias_upgraded, eligible_vias}.
  std::pair<int64_t, int64_t> upgradeMultiCutVias();
  struct BridgeStats
  {
    int64_t candidates = 0;
    int64_t other_wire = 0;
    int64_t patch = 0;
    int64_t other_via_or_pin = 0;
    int64_t pin_contact = 0;  // a bridge via on a pin of the net
    int64_t illegal = 0;
    int64_t illegal_routed = 0;
    int64_t illegal_fixed = 0;
    int64_t collapsed = 0;
  } bridge_stats_, lower_bridge_stats_;

  // Incremental mode (BrIncremental.cpp).
  struct FixedEntry
  {
    RShape shape;
    br::ShapeType type;
    int owner;
  };
  // Fixed shapes of an instance in the routing space and the state they
  // were read in.
  struct InstRecord
  {
    std::string name;
    odb::Rect bbox;
    int orient = 0;
    const void* master = nullptr;
    std::vector<const frNet*> term_nets;
    std::vector<FixedEntry> shapes;
    bool seen = false;
  };
  struct SyncStats
  {
    int64_t instances_changed = 0;
    int64_t nets_reread = 0;
    int64_t nets_added = 0;
    int64_t nets_removed = 0;
    int64_t shapes_removed = 0;
    int64_t shapes_inserted = 0;
    std::vector<odb::Rect> inst_regions;
    std::unordered_set<const frInst*> changed_insts;
  };
  // buildFixed hook: records the fixed shapes of instances.
  void recordFixedShape(const frBlockObject* obj,
                        const RShape& shape,
                        br::ShapeType type,
                        int owner);
  void recordInstanceState(const frInst* inst, InstRecord& record) const;
  void readInstanceShapes(const frInst* inst, InstRecord& record);
  void removeInstanceShapes(InstRecord& record, SyncStats& stats);
  void syncInstances(SyncStats& stats);
  void syncNets(SyncStats& stats);
  // Routed shapes of the frNet's own geometry (wires, vias, patches).
  void routingShapes(const frNet* net, std::vector<RShape>& shapes) const;
  // The routed shape of a patch wire (or notch fill) as routingShapes reads
  // it from the design.
  RShape patchShape(frLayerNum layer, const odb::Rect& rect) const;
  // incremental_check: design routing shapes outside the routing space.
  void checkRoutingSpace(int64_t& nets, int64_t& uncovered) const;
  static uint64_t routingFingerprint(const frNet* net);
  static uint64_t termsFingerprint(const frNet* net);
  int addNetData(frNet* net);
  // Wire type of the net's nondefault rule, 0 for the default rule.
  int ndrType(const frNet* net) const;
  void setInputShapes(NetData& net,
                      bool present,
                      br::FastGridBuilder::PendingRemovals* pending = nullptr);
  void insertDesignRouting();
  bool routableType(const NetData& net) const;
  // Terms, access catalogues and guide tiles of a net routed in this call;
  // false if BonnRoute cannot route it (FlexDR does).
  bool prepareNet(NetData& net,
                  const std::unordered_set<const frInst*>& changed_insts);
  // Rip-up hook: a victim of an incremental call is prepared before it is
  // removed; false keeps it in place.
  bool prepareVictim(int net);
  // Sec. 5.2 / Fig. 9: pieces of a net's input routing (wires, vias,
  // patches) classified into kept pin-to-pin paths, reservations and
  // dropped pieces.
  struct InputPiece
  {
    std::vector<RShape> shapes;
    const frBlockObject* obj = nullptr;
    int kind = 0;  // 0 wire, 1 via, 2 patch
  };
  struct InputClassification
  {
    std::vector<InputPiece> pieces;
    std::vector<char> kept;
    std::vector<char> reserved;
    // Component label per term (net.terms order) and per piece.
    std::vector<int> term_label;
    std::vector<int> piece_label;
    bool complete = false;
    bool any_illegal = false;
  };
  struct ClassifyStats
  {
    int64_t nets = 0;
    int64_t pieces = 0;
    int64_t illegal = 0;
    int64_t kept = 0;
    int64_t reserved = 0;
    int64_t dropped = 0;
    int64_t discount_runs = 0;
  };
  void classifyInput(const NetData& net, InputClassification& out) const;
  // Applies a classification: dropped pieces leave the routing space,
  // reserved ones become reservations of the net (with discount runs on
  // their tracks), kept ones stay.
  void applyClassification(NetData& net,
                           const InputClassification& c,
                           ClassifyStats& stats);
  // Terms of a component joined by kept pieces become one terminal whose
  // options include the track vertices on the kept pieces.
  void mergeKeptComponents(NetData& net, const InputClassification& c);
  // incremental_diode_node: new diode pins of a net, the gates they serve
  // and the targets of one diode's connection.
  struct DiodeConnection
  {
    std::vector<std::pair<const frInstTerm*, const frInstTerm*>> pairs;
    // Access options of the paired gates before the merge.
    std::vector<AccessOption> gate_options;
    std::unordered_set<size_t> targets;
    // Per pair: the gate's own options before the merge, the first cap
    // (lowest violating layer from the antenna checker, else 0), the cap the
    // diode was routed under (-1: unrestricted), whether the checker paired it.
    std::vector<std::vector<AccessOption>> gate_options_by_pair;
    std::vector<int> start_cap;
    std::vector<int> achieved;
    std::vector<char> from_checker;
  };
  // A gate pin with an antenna violation (ant::AntennaChecker) and the
  // track layer of its lowest violating layer.
  struct GateViolation
  {
    std::string inst;
    std::string term;
    int z = 0;
  };
  // Antenna checker violations of the nets `ids` (their odb routing).
  void antennaViolationsOf(
      const std::vector<int>& ids,
      std::unordered_map<int, std::vector<GateViolation>>& out) const;
  // Routes the diodes of a net one at a time, each against its own gate's
  // node under a rising cap; commits the union of the connections.
  bool routeDiodeNet(int id, const InputClassification& c, DiodeConnection& dc);
  std::unordered_map<int, DiodeConnection> diode_connections_;
  // Before mergeKeptComponents: false if the net has no new diode pin or
  // its kept routing is not one component.
  bool planDiodeConnection(const NetData& net,
                           const InputClassification& c,
                           const std::vector<GateViolation>* violations,
                           DiodeConnection& out) const;
  // Targets of the diode connections with the search capped at track layer
  // `cap`: track vertices at or below it on kept metal joined to a paired
  // gate through layers at or below it, and the gates' options there.
  void diodeTargets(const InputClassification& c,
                    DiodeConnection& dc,
                    int cap) const;
  // The pins a and b of `net` are joined by its metal on the layers at or
  // below track layer `cap` (antenna node of that layer).
  bool joinedOnLowLayers(const frNet* net,
                         const frInstTerm* a,
                         const frInstTerm* b,
                         int cap) const;
  std::unordered_map<int, InputClassification> classified_;
  std::unordered_map<const frInst*, InstRecord> inst_records_;
  bool record_fixed_ = false;
  bool incremental_active_ = false;
  // writeNets() writes only the nets marked here (empty: all routed nets).
  std::vector<char> write_mask_;
  const frDesign* built_design_ = nullptr;
  const frBlock* built_block_ = nullptr;
  const std::unordered_set<const frInst*>* victim_changed_insts_ = nullptr;
  // Bulk updates of the incremental mode change the shape grid only; the
  // fast grid is rebuilt afterwards.
  bool grid_only_ = false;
  // Incremental calls: wire costs scaled to the discount denominator and
  // the vertex search set up (enableIncrementalDiscounts).
  bool incremental_discounts_ = false;
  void enableIncrementalDiscounts();
  // Components of the net's routing and pins in the design (touching metal
  // on a layer joins two objects); 1 for a connected net. Debug check of
  // the nets written by an incremental call.
  int routingComponents(const frNet* net) const;
  void gridOnlyChange(const RShape& shape,
                      br::ShapeType type,
                      int owner,
                      bool insert);

  int tileX(const frCoord x) const
  {
    return std::clamp((x - tile_x0_) / tile_dx_, 0, tiles_x_ - 1);
  }
  int tileY(const frCoord y) const
  {
    return std::clamp((y - tile_y0_) / tile_dy_, 0, tiles_y_ - 1);
  }

  frDesign* design_;
  utl::Logger* logger_;
  RouterConfiguration* router_cfg_;
  BonnRouteDRParams params_;

  br::TrackGraph graph_;
  // Interning is internally locked (classes appear during routing).
  mutable br::ShapeClassTable shape_classes_;
  uint64_t class_generation_ = 0;
  // Wire type 0: default widths and vias (the fast-grid wire type); then
  // one wire type per non-default rule (Sec. 3.2).
  std::vector<br::WireType> wire_types_;
  // Per wire type and track layer: wire width and via definition; nets per
  // wire type; wire type of each NDR. Wire types 1.. are the NDRs, ordered
  // by their number of nets (the first ones are fast, Sec. 3.6).
  std::vector<std::vector<frCoord>> type_widths_;
  std::vector<std::vector<const frViaDef*>> type_vias_;
  std::vector<int> type_nets_;
  std::unordered_map<const frNonDefaultRule*, int> ndr_type_;
  int fast_types_ = 1;
  br::ShapeGrid shape_grid_;
  br::DistanceRuleChecker checker_;
  br::FastGrid grid_;
  br::FastGridBuilder fast_builder_;
  br::ShapeGridWriteCache serial_cache_;
  // Shape-grid layers per drt layer (-1: not covered); number of track
  // grid layers (2 z + 1 for z track layers); the low layers follow.
  std::vector<int> grid_of_fr_;
  int track_grid_layers_ = 0;
  // Tiles between a net's routing area and its partition box border, so
  // that its routing-space updates and queries stay inside (Sec. 5.1): the
  // value for a routing area on all layers.
  int halo_tiles_ = 1;
  // Largest distance at which an update or query of a shape-grid layer
  // reads or writes (rule reach, model, one cell), per layer; and the same
  // with the rule reach of the narrow classes, which holds for nets whose
  // own shapes are all narrow on a layer without wide fast-grid models:
  // their block and tile accesses use narrowReach(), wide shapes come from
  // the locked wide-shape lists.
  std::vector<int64_t> need_by_grid_layer_;
  std::vector<int64_t> narrow_need_by_grid_layer_;
  // The halo per net (buildPartitionHalos). area_halo_tiles_[z]: routing
  // area up to track layer z; such a net reads and writes the grid layers
  // up to the cut layer above z and the low layers, so the interaction
  // distances of the layers above z, the largest ones, do not enter.
  // access_halo_tiles_[z]: pins with access paths up to track layer z
  // (reservation release and dynamic generation of access paths around the
  // pins).
  std::vector<int> area_halo_tiles_;
  std::vector<int> access_halo_tiles_;
  // The same tables for nets without wide shapes (NetData::wide_shapes).
  std::vector<int> narrow_area_halo_tiles_;
  std::vector<int> narrow_access_halo_tiles_;
  // Routed shapes of a wide class inserted or removed by a partition thread
  // for a net that was not marked wide_shapes (expected: none).
  std::atomic<int64_t> unexpected_wide_updates_{0};
  bool wide_nets_marked_ = false;
  bool fast_grid_deferred_ = false;
  std::atomic<uint64_t> deferred_fast_layers_{0};
  std::unique_ptr<std::atomic<uint64_t>[]> deferred_dirty_tiles_;
  size_t deferred_dirty_words_per_layer_ = 0;
  size_t deferred_dirty_total_words_ = 0;
  void resetDeferredDirtyTiles();
  void markDeferredDirtyTiles(int z, const br::Rect& rect, int64_t need);
  bool deferredTileDirty(int z, int tx, int ty) const;
  void buildPartitionHalos();
  // Sets NetData::wide_shapes from the net's wire type, pins, reservations
  // and the shapes of its access options (end of setup).
  void markWideNets();
  // NetData::wide_shapes of one net (as markWideNets).
  bool netHasWideShapes(const NetData& net) const;
  // Largest distance at which two shapes of the routing space interact
  // (any layer, incl. via-layer rules), plus one pitch.
  int64_t interaction_reach_ = 0;
  size_t label_limit_ = 0;
  std::atomic<int64_t> inconsistent_updates_{0};
  // Debug group bonnroute_connect: one line per search of a connection
  // (phase, area, settled vertices) and one per partition region.
  bool trace_connections_ = false;
  std::vector<Worker> workers_;
  std::vector<LayerInfo> layers_;  // per z
  std::vector<int> z_of_fr_;       // routing layer -> z, -1
  std::vector<int> cut_z_of_fr_;   // cut layer -> lower z, -1
  frCoord tile_x0_ = 0;
  frCoord tile_y0_ = 0;
  frCoord tile_dx_ = 1;
  frCoord tile_dy_ = 1;
  int tiles_x_ = 1;
  odb::Rect die_;
  odb::dbBlock* block_ = nullptr;
  std::vector<std::vector<uint8_t>> spread_tiles_;
  std::vector<std::vector<uint8_t>> jog_low_tiles_;
  int64_t jog_low_tile_count_ = 0;
  // Global routing extra space (Sec. 2.1) per net, read from odb.
  void loadExtraSpace();
  bool timingAware() const;
  void loadTimingInfo();
  void applyLayerPenalty(NetData& net, int min_level, int penalty_mult) const;
  int64_t extra_space_nets_ = 0;
  int64_t extra_space_tiles_ = 0;
  int64_t spread_tile_count_ = 0;
  int64_t timing_annotated_nets_ = 0;
  int64_t spread_critical_nets_ = 0;
  int64_t layer_penalty_nets_ = 0;
  int64_t timing_priority_nets_ = 0;
  int tiles_y_ = 1;

  std::vector<NetData> nets_;
  std::unordered_map<const frNet*, int> net_index_;
  // Same-net rules and tau per track layer z; cleanup layers per drt layer.
  std::vector<br::SameNetLayerRules> same_net_rules_;
  std::vector<br::GeoCoord> tau_;
  std::vector<br::CleanupLayer> cleanup_layers_;
  AccessStats access_stats_;
  // Statistics.
  int64_t ripup_budget_skipped_ = 0;
  double partition_wall_ = 0;
  double partition_busy_ = 0;
  double partition_capacity_ = 0;
  BonnRouteDR::PatchEcoCallback patch_eco_cb_;
  int64_t patch_eco_invocations_ = 0;
};

// The diff-net legality adapter (br::DiffNetLegality) of the off-track
// modules over the shape grid and the distance rule checker (Sec. 3.3, 3.4):
// shapes of the asking net count as removed (Sec. 4.4). Off-track shapes
// are classified by their geometry (no line-end of their own; stored
// shapes keep theirs).
class BonnRouteDRImpl::Legality final : public br::DiffNetLegality
{
 public:
  Legality(const BonnRouteDRImpl& dr, const Worker* worker)
      : dr_(dr), worker_(worker)
  {
  }

  bool allowed(int layer, const br::Box& box, int net) const override;
  // Exact check of a shape with its role (wire model, via pad, cut).
  bool allowedShape(const RShape& shape, int net) const;
  void blockages(int layer,
                 const br::Box& window,
                 int net,
                 const br::Box& model,
                 std::vector<br::Box>& out) const override;
  bool conflict(int layer, const br::Box& a, const br::Box& b) const override;

 private:
  const BonnRouteDRImpl& dr_;
  const Worker* worker_;
};

}  // namespace drt
