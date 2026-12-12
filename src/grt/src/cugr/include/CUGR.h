#pragma once

#include <array>
#include <csignal>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "AbstractCugrRenderer.h"
#include "grt/GRoute.h"
#include "odb/PtrSetMap.h"
#include "odb/geom.h"

namespace odb {
class dbDatabase;
class dbNet;
class dbITerm;
class dbBTerm;
}  // namespace odb

namespace sta {
class dbSta;
class dbNetwork;
}  // namespace sta

namespace stt {
class SteinerTreeBuilder;
}  // namespace stt

namespace utl {
class Logger;
class ServiceRegistry;
}  // namespace utl

namespace est {
class ParasiticsService;
}  // namespace est

namespace grt {

class Design;
class GridGraph;
class GRNet;
class GRTreeNode;
struct BonnRouteDualState;
struct BonnRouteParams;
class BoxT;
class PointT;

struct Constants
{
  double weight_wire_length = 0.5;
  double weight_via_number = 4.0;
  double weight_short_area = 500.0;

  int min_routing_layer = 1;

  double cost_logistic_slope = 1.0;

  // allowed stem length increase to trunk length ratio
  double max_detour_ratio = 0.25;
  int target_detour_count = 20;

  double via_multiplier = 2.0;
  // Charge vias' flanking wire edges in the congestion model.
  bool via_demand_enabled = true;

  double maze_logistic_slope = 0.5;

  // Min net length (routed-tree length, gcells) for res-aware; shorter nets
  // are skipped.
  int resistance_min_net_length = 3;

  // Scales the res-aware resistance cost to CUGR's wire-cost magnitude.
  double resistance_weight = 50.0;

  double pin_patch_threshold = 20.0;
  int pin_patch_padding = 1;
  double wire_patch_threshold = 2.0;
  double wire_patch_inflation_rate = 1.2;

  // Cost multiplier for wires that don't fit an edge, biasing vias to climb to
  // a free layer; 0 disables the gate.
  double congestion_gate_penalty = 4.0;

  bool write_heatmap = false;

  // BonnRoute gcell_scale: gcells of this many default tiles per side.
  int gcell_scale = 1;
  // Skip CUGR's obstacle capacity deduction when BonnRoute replaces capacities.
  bool skip_obstacle_capacity = false;
};

class CUGR
{
 public:
  CUGR(odb::dbDatabase* db,
       utl::Logger* log,
       utl::ServiceRegistry* service_registry,
       stt::SteinerTreeBuilder* stt_builder,
       sta::dbSta* sta);
  ~CUGR();
  void init(int min_routing_layer,
            int max_routing_layer,
            const odb::PtrSet<odb::dbNet>& clock_nets,
            bool adopting_routes = false);
  // Reset per-session netlist state (like FastRouteCore::clear); Tcl-applied
  // configuration survives, and init() rebuilds design_/grid_graph_.
  void clear();
  // Returns the nets an incremental route also moved to relieve overflow.
  std::vector<odb::dbNet*> route(bool incremental,
                                 bool pin_access_updated = true);
  // Takes the current overflow as the reference the overflow relief keeps.
  void captureOverflowBaseline();
  // Keeps the overflow relief off a net whose pins here are out of date.
  void markNetStale(odb::dbNet* db_net);
  void write(const std::string& guide_file);
  NetRouteMap getRoutes();
  GRoute getNetRoute(odb::dbNet* db_net);
  void updateDbCongestion();
  // Rewrite the usage of just `tiles` (GCell indices).  Capacity is left
  // alone: rerouting moves demand between edges without changing what they
  // can hold.
  void updateDbCongestionTiles(const std::vector<odb::Point>& tiles);
  // GCells whose reported usage changed since the last odb refresh.
  const std::vector<odb::Point>& getCongestionDirtyTiles() const;
  void clearCongestionDirtyTiles();
  void gcellCongestion(int layer, int x, int y, double& cap, double& use) const;
  // CUGR-native congestion table (GRT-0130): fractional tracks, demand and
  // overflow split into wire vs via-stub shares (proportional attribution);
  // sub-min layers shown as all-zero rows. The caller decides when to print.
  void reportCongestion() const;
  void getITermsAccessPoints(
      odb::dbNet* net,
      odb::PtrMap<odb::dbITerm, odb::Point3D>& access_points);
  void getBTermsAccessPoints(
      odb::dbNet* net,
      odb::PtrMap<odb::dbBTerm, odb::Point3D>& access_points);
  void setCriticalNetsPercentage(float percentage)
  {
    critical_nets_percentage_ = percentage;
  }
  float getCriticalNetsPercentage() const { return critical_nets_percentage_; }
  void setResistanceAware(bool resistance_aware)
  {
    resistance_aware_ = resistance_aware;
  }
  // Developer debug switch. Applied at the next init(); an existing grid
  // keeps its demand model.
  void setViaDemandEnabled(bool enabled)
  {
    constants_.via_demand_enabled = enabled;
  }
  void setResAwareNetsPercentage(float percentage)
  {
    res_aware_percentage_ = percentage;
  }
  void setCongestionIterations(int iterations)
  {
    congestion_iterations_ = iterations;
  }
  void setVerbose(bool verbose) { verbose_ = verbose; }
  // BonnRoute resource-sharing global routing replaces the pattern stages of
  // a full (non-incremental) route; see BonnRoute.h.
  void setBonnRoute(bool enabled) { bonnroute_ = enabled; }
  // Side of a CUGR gcell in DBU (0 before init).
  int getGridlineSize() const;
  // Union of the CUGR gcells that contain (x0, y0) and (x1, y1).
  odb::Rect gcellUnion(int x0, int y0, int x1, int y1) const;
  // True when BonnRoute runs on coarse gcells (gcell_scale > 1) while
  // projecting guides and dbGCellGrid onto the standard fine tile grid.
  bool isFineGuides() const;
  // Standard fine gcell box containing (x, y).
  odb::Rect fineGCellBox(int x, int y) const;
  // Unique 1x1 standard fine gcell boxes inside `coarse_box` that cover a pin
  // of `db_net` on layers <= layer_1based.
  std::vector<odb::Rect> pinFineCellsInBox(odb::dbNet* db_net,
                                           int layer_1based,
                                           const odb::Rect& coarse_box) const;
  // Union of standard fine gcells covering all pins of `db_net` inside
  // `coarse_box` (empty inverted rect if none).
  odb::Rect finePinBBox(odb::dbNet* db_net, const odb::Rect& coarse_box) const;
  // True if `box` spans >= 2 standard fine gcells perpendicular to
  // `layer_1based`'s preferred routing direction.
  bool fineBoxSpansPerpendicular(int layer_1based, const odb::Rect& box) const;
  bool isBonnRoute() const { return bonnroute_; }
  // Returns false for an unknown parameter name.
  bool setBonnRouteParam(const std::string& name, double value);
  void setNumThreads(int threads) { num_threads_ = threads; }
  void updateNet(odb::dbNet* net);
  void removeNet(odb::dbNet* net);
  // Transfer removed net tree ownership to preserved net without removing
  // its GridGraph usage. Called at inDbNetPostMerge time. Returns false if
  // the trees cannot be joined; the caller then reroutes the preserved net.
  bool mergeNet(odb::dbNet* preserved_net,
                odb::dbNet* removed_net,
                const std::vector<GSegment>& connection);
  // True if the edge on (layer_index, tile_x, tile_y) has capacity left for
  // db_net's NDR demand on that layer (1.0 for non-NDR nets); the CUGR
  // analog of FastRouteCore::hasAvailableResources.
  bool hasAvailableResources(odb::dbNet* db_net,
                             int layer_index,
                             int tile_x,
                             int tile_y) const;
  // True if a complete jumper -- the wire on layer_index between the tiles
  // plus a two-layer via stack at each endpoint -- fits the headroom of
  // every edge it would charge, accumulating demands that share an edge.
  bool hasJumperResources(odb::dbNet* db_net,
                          int layer_index,
                          int init_tile_x,
                          int init_tile_y,
                          int final_tile_x,
                          int final_tile_y) const;
  // Debug group "jumper_rejections" (log only): per routing layer the edges
  // by capacity class with their use, and the flank demands of a jumper's
  // via stack ending on the layer.
  void logJumperLayerResources(const char* phase) const;
  // Debug group "jumper_rejections" (log only): the overflow of every edge
  // (GridGraph::edgeFlatIndex order), and one line per edge whose overflow
  // grew since `before`, with the kind of the edge in db_net's route.
  std::vector<double> edgeOverflows() const;
  void logOverflowIncrease(const std::vector<double>& before,
                           odb::dbNet* db_net,
                           const GRoute& route) const;
  // Adopts an externally restored routing (journal restore): rebuilds the
  // net's routing tree from the segments and swaps the grid-graph demand
  // without scheduling a reroute. Returns false if the net must be rerouted.
  bool restoreNetRoute(odb::dbNet* db_net, const GRoute& route);
  // Batch parallel adoption right after init(): builds routing trees and
  // matches pin access points in parallel without reconstructing fresh GRNets,
  // then commits GridGraph usage in deterministic net order.
  void adoptInitialRoutes(const std::vector<odb::dbNet*>& nets,
                          const std::vector<GRoute>& primary_routes,
                          const std::vector<const GRoute*>& fallback_routes,
                          int& from_wires,
                          int& from_guides,
                          int& failed);

  const std::vector<int>& getOriginalResources() const;
  void computeCongestionInformation();
  const std::vector<int>& getTotalCapacityPerLayer() const;
  const std::vector<int>& getTotalUsagePerLayer() const;
  const std::vector<int>& getTotalOverflowPerLayer() const;
  const std::vector<int>& getMaxHorizontalOverflows() const;
  const std::vector<int>& getMaxVerticalOverflows() const;

  int totalOverflow();
  void saveCongestion();

  // GUI stage-by-stage topology debug for one net (global_route_debug).
  void initDebugRenderer(std::unique_ptr<AbstractCugrRenderer> renderer);
  AbstractCugrRenderer* getDebugRenderer() const;
  void setDebugNet(odb::dbNet* net, const CugrDebugStages& stages);

 private:
  // True if (layer_0, tile_x, tile_y) indexes an existing grid edge.
  bool isEdgeInGrid(int layer_0, int tile_x, int tile_y) const;
  // Refresh net slacks, re-mark the res-aware/critical set, and demote
  // non-critical nets so the next stage routes critical nets first.
  // `extend_res_aware` false keeps the resistance-aware set but refreshes the
  // inputs of its score.
  void updateCriticalNets(const std::vector<int>& net_indices,
                          bool extend_res_aware = true);
  // Refresh every net's slack; runs the full parasitics estimate once per
  // route(), then re-estimates only the collected rerouted nets.
  void updateNetSlacks(const std::vector<int>& net_indices);
  // Collect nets a stage rerouted so the next slack sweep re-estimates
  // their parasitics; call after the stage's reroute loop.
  void collectReroutedNets(const std::vector<int>& net_indices);
  // Re-estimate parasitics for the collected rerouted nets, then clear the
  // set.
  void updateReroutedParasitics(est::ParasiticsService& estimator);
  // Re-estimate every dirty net's parasitics, leaving the dirty list intact.
  void refreshDirtyParasitics(est::ParasiticsService& estimator);
  // Refresh the slack of the given nets from STA, without re-extracting
  // parasitics (incremental scope).
  void refreshNetSlacks(const std::vector<int>& net_indices);
  // Slack value at the critical_nets_percentage_ percentile of the nets.
  float criticalSlackThreshold() const;
  // Push nets with slack above the threshold to the back of the default
  // ordering by maxing their slack; res-aware nets are exempt.
  void demoteNonCriticalNets(float slack_th);
  float getNetSlack(odb::dbNet* net);
  void setInitialNetSlacks(const std::vector<int>& net_indices);
  // Builds a routing tree spanning the segments' gcells; nullptr if the
  // segments are malformed or disconnected.
  std::shared_ptr<GRTreeNode> buildTreeFromRoute(const GRoute& route) const;
  // Debug (set_debug_level GRT verify_demand 1): recompute grid-graph demand
  // from every committed tree and report drift from the tracked demand.
  void verifyDemandConsistency(const char* tag);

  /**
   * @brief Computes per-layer NDR demand / cost multipliers for a net.
   *
   * Per-layer formula matches FastRoute's
   * `GlobalRouter::computeUserLayerNdr` shape:
   *   `ndr_pitch  = ndr_width / 2 + ndr_spacing + default_width / 2`
   *   `factor[l]  = max(1.0, ndr_pitch / default_pitch)`
   *
   * @param db_net The net whose NDR (if any) we are reading.
   *
   * @returns Vector of length `grid_graph_->getNumLayers()`; entry
   *          `l` is the factor on layer `l`, or 1.0 on layers
   *          without an NDR rule (and for nets that carry no NDR
   *          at all).
   */
  std::vector<double> computeNdrCosts(odb::dbNet* db_net) const;

  std::vector<int> computeNdrWidths(odb::dbNet* db_net) const;
  /**
   * @brief Builds the rip-up set: the nets with a positive relief score.
   *
   * @param net_indices Output: cleared and refilled with the selected
   *                    net indices.
   * @param threshold   Per-edge utilization cutoff in [0.0, 1.0]
   *                    (default 1.0 = strict overflow).
   */
  void updateCongestedNets(std::vector<int>& net_indices,
                           double threshold = 1.0);

  void patternRoute(std::vector<int>& net_indices);
  void bonnRoute(std::vector<int>& net_indices);
  void bonnRouteIncremental(std::vector<int>& net_indices);
  void completeBonnRoute(const std::vector<GRNet*>& nets);
  std::vector<int> relieveIncrementalOverflowBonnRoute(bool pin_access_updated);
  int fineCellIndex(int dimension, int coord) const;
  void reportBonnRouteCapacityOverflow() const;
  void exportBonnRouteExtraSpace(bool incremental,
                                 const std::vector<int>& net_indices);
  // Layers (horizontal, vertical) of the bridges exported for pin links.
  std::array<int, 2> pinBridgeLayers(const GRNet* net) const;
  // Re-route the critical nets on real 3D-tree resistance, right after the
  // neutral first PatternRoute.
  void patternRouteResAware(std::vector<int>& net_indices);
  void patternRouteWithDetours(std::vector<int>& net_indices);
  // How a rip-up and reroute pass treats its nets; the relief alters it.
  struct RerouteOptions
  {
    // Per net index, finite for a relief neighbor: the longest planar route,
    // in gcells, its reroute may leave; it also must lower overflow.
    std::vector<double> relief_max_length;
    // Refresh slacks and the critical set before a maze pass.
    bool refresh_critical = true;
  };
  // iterativeRRR re-enters this stage, so the caller labels the debug dump.
  // Rolls back the reroutes its accept test rejects; returns the accepted
  // reroutes' total overflow change (<= 0 up to the test's float slack).
  double mazeRoute(std::vector<int>& net_indices,
                   CugrStage stage,
                   int iteration,
                   const RerouteOptions& options);

  // Debug print after a maze pass: the total overflow (group rrr).
  void debugPass(const char* stage, int iteration = -1);
  /**
   * @brief Stage 5 — iterative rip-up and re-route.
   *
   * Wraps the maze stage in a loop that sharpens the logistic cost
   * slope each pass (so `PatternRoute` and the maze cost surface
   * penalise full edges more aggressively) and reroutes the nets whose
   * removal relieves overflow (`updateCongestedNets`).
   *
   * Early-exits when the integer overflow metric (`totalOverflow()`)
   * is already zero, so designs that finished stage 4 clean pay no
   * cost. Stops after two passes in a row that each remove less than one
   * track, unless a congested NDR net still awaits its soft-NDR demotion.
   * Emits `GRT-0117` per iteration and, in full route only when overflow
   * remains, `GRT-0124` on that stop and `GRT-0118` when the loop ends
   * (incremental defers to the session-end `GRT-0128`).
   *
   * @param net_indices Reused scratch buffer (cleared on entry by
   *                    `updateCongestedNets`).
   * @param options     How each pass treats its nets (`RerouteOptions`).
   */
  void iterativeRRR(std::vector<int>& net_indices,
                    const RerouteOptions& options);
  // Incremental: reroutes the nets sharing added overflow; returns those moved.
  std::vector<int> relieveIncrementalOverflow();
  // A routing edge as (layer, x, y), as GridGraph::collectTreeEdges lists it.
  using EdgeId = std::array<int, 3>;
  // An edge's overflow above the baseline: what incremental calls added.
  double addedOverflow(const EdgeId& edge) const;
  // The edges of the nets' trees that carry added overflow, sorted.
  std::vector<EdgeId> findCongestedEdges(
      const std::vector<int>& net_indices) const;
  // Added overflow summed over the edges.
  double sumAddedOverflow(const std::vector<EdgeId>& edges) const;
  // Routed nets outside the candidates that use an edge, near its gcell.
  std::vector<int> findNetsOnCongestedEdges(
      const std::vector<EdgeId>& edges,
      const std::vector<char>& is_candidate) const;
  // res_aware_order selects the multi-factor res-aware ordering; false uses
  // the default slack/bbox order.
  void sortNetIndices(std::vector<int>& net_indices,
                      bool res_aware_order) const;
  // Order for passes that reroute one net at a time against all others:
  // non-critical nets largest first, then critical nets, worst slack last.
  void sortRerouteIndices(std::vector<int>& net_indices) const;
  // sortNetIndices for res-aware or incremental routing, else
  // sortRerouteIndices.
  void sortForReroute(std::vector<int>& net_indices) const;
  void getGuides(const GRNet* net,
                 std::vector<std::pair<int, grt::BoxT>>& guides);
  // Append net's routing tree to route as GRoute segments.
  void buildNetRoute(const GRNet* net, GRoute& route) const;
  int gridlineCenter(int dimension, int index) const;
  void printStatistics() const;

  // Tile classification for debugCongestion2D.
  struct Congestion2D
  {
    double total_3d_overflow = 0.0;
    double total_2d_overflow = 0.0;
    int tiles_3d_only = 0;
    int tiles_2d = 0;
  };
  Congestion2D computeCongestion2D() const;

  /**
   * @brief Diagnoses whether residual overflow is spreadable.
   *
   * For each `(direction, x, y)` tile, sums capacity and demand across
   * all same-direction routing layers and classifies the tile:
   *
   *   - **2D-aggregate overflow** (`sum_demand > sum_capacity`): true
   *     planar congestion — no layer-assignment policy can avoid it.
   *   - **3D-only overflow** (per-layer overflow but the aggregate has
   *     slack): some same-direction layer at the same tile still has
   *     unused capacity. The router could in principle redistribute
   *     the demand there.
   *
   * Reports `3D overflow / 2D-aggregate / spreadable = 3D − 2D` (the
   * gap is the upper bound on how much overflow a perfect layer
   * assignment could clear). Gated on `debugPrint(GRT, "rrr_2d", 1)`,
   * so default builds pay only the gate check. Enable via Tcl with
   * `set_debug_level GRT rrr_2d 1`.
   */
  void debugCongestion2D() const;

  // Per-stage GUI debug state; renderer stays null unless the GUI is up.
  struct Debug
  {
    std::unique_ptr<AbstractCugrRenderer> renderer;
    odb::dbNet* net = nullptr;
    CugrDebugStages stages;
  };
  Debug debug_;

  bool debugStageEnabled(CugrStage stage) const;
  // Stage-boundary hook: logs the net's slack, and draws/pauses under a GUI.
  void debugNetTopology(CugrStage stage, int iteration);
  // The logging half of the hook; needs no GUI.
  void reportDebugNetSlack(const GRNet* net, CugrStage stage, int iteration);
  // Refresh parasitics as the next stage would, so the slack is current.
  void refreshParasiticsForDebug();
  // True if a liberty library is loaded, i.e. slacks are meaningful.
  bool hasTiming() const;

  std::unique_ptr<Design> design_;
  std::unique_ptr<GridGraph> grid_graph_;
  std::vector<int> net_indices_;
  std::vector<std::unique_ptr<GRNet>> gr_nets_;
  std::unordered_map<odb::dbNet*, GRNet*> db_net_map_;
  // Nets merged into a survivor; removeNet() must NOT remove their GridGraph
  // usage.
  std::unordered_set<odb::dbNet*> merged_nets_;

  odb::dbDatabase* db_;
  utl::Logger* logger_;
  utl::ServiceRegistry* service_registry_;
  stt::SteinerTreeBuilder* stt_builder_;
  sta::dbSta* sta_;

  Constants constants_;

  int area_of_pin_patches_ = 0;
  int area_of_wire_patches_ = 0;

  float critical_nets_percentage_ = 10;
  int congestion_iterations_ = 5;
  bool verbose_ = true;
  bool bonnroute_ = false;
  int num_threads_ = 1;
  std::unique_ptr<BonnRouteParams> bonnroute_params_;
  std::unique_ptr<BonnRouteDualState> bonnroute_dual_state_;
  std::array<std::vector<int>, 2> fine_gridlines_;
  // CUGR's edge capacities before BonnRoute's Sec. 2.5 estimate replaced
  // them (GridGraph::edgeFlatIndex order); empty otherwise.
  std::vector<double> bonnroute_cugr_capacity_;
  // Extra space of the BonnRoute trees, encoded, until the end of route().
  struct BonnRouteSpace
  {
    GRNet* net;
    std::shared_ptr<GRTreeNode> tree;
    std::string encoded;
  };
  std::vector<BonnRouteSpace> bonnroute_space_;
  // Encoded timing properties (grt/BonnRouteTiming.h) until the end of route().
  struct BonnRouteTiming
  {
    GRNet* net;
    std::string encoded;
  };
  std::vector<BonnRouteTiming> bonnroute_timing_;
  bool bonnroute_timing_active_ = false;

  // Suppresses the global parasitics re-estimate during incremental routing.
  bool incremental_routing_ = false;
  bool has_adopted_routes_ = false;
  // True once route() has done its one full parasitics estimate.
  bool full_slack_update_done_ = false;
  // Nets rerouted since the last slack sweep re-estimated their parasitics.
  std::vector<int> parasitics_dirty_nets_;
  // Dirty-net set for the current incremental pass; scopes congestion checks.
  std::vector<int> incremental_candidates_;
  // Per-edge overflow at the last captureOverflowBaseline; relief ignores it.
  std::vector<std::pair<EdgeId, double>> overflow_baseline_;

  bool resistance_aware_ = false;
  // Per-run normalisers for getResAwareScore (default 1 => well-defined).
  float worst_slack_ = 1.0f;
  float worst_resistance_ = 1.0f;
  int worst_fanout_ = 1;
  int worst_net_length_ = 1;

  // Percent of eligible candidate nets marked res-aware; set via
  // -res_aware_nets_percentage (FastRoute default).
  float res_aware_percentage_ = 15.0f;

  // Select the res-aware net set (like FastRoute updateSlacks) and refresh the
  // worst_* normalisers; no-op unless resistance_aware_.
  // `extend_res_aware` false only refreshes resistance, length and the
  // normalisers.
  void markResAwareNets(const std::vector<int>& net_indices,
                        bool extend_res_aware);

  // FR-style ordering score (lower routes first): slack/resistance/fanout/
  // length blend, each normalised by the per-run worst.
  float getResAwareScore(const GRNet* net) const;

  std::vector<int> nets_to_route_;
};

}  // namespace grt
