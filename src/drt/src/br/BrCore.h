// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// BonnRoute detailed routing core (Gester et al., TODAES 18(2), 2013,
// Sec. 4.1, 4.2): the on-track vertex and interval path searches with
// future cost. They read legality from the fast grid (Sec. 3.6, see
// BrFastGrid.h), which forwards marked edges and other wire types to the
// distance rule checker. Independent of the drt database so it can be
// tested in isolation; BonnRouteDR adapts it to frDesign.

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "br/BrFastGrid.h"
#include "br/BrSearchQueue.h"
#include "br/BrTrackGraph.h"

namespace drt::br {

// A track-graph vertex by layer, track and position.
struct At
{
  int z;
  int i;
  int j;
};

// Routing area R of one search: allowed global routing tiles per layer.
// A cell is 0 (outside), 1 (tile of the area) or 2 (widened part of the
// area, where SearchRequest::corridor_cost_percent applies). allow() makes a
// cell a tile of the area whatever it was before; allowWidened() marks only
// cells outside the area, so the result is independent of the call order.
struct Region
{
  int tiles_x = 1;
  int tiles_y = 1;
  std::vector<std::vector<uint8_t>> allowed;  // [z][tx * tiles_y + ty]

  void init(int num_layers, int tx, int ty)
  {
    tiles_x = tx;
    tiles_y = ty;
    allowed.assign(num_layers, std::vector<uint8_t>(size_t(tx) * ty, 0));
  }
  std::vector<std::pair<int, size_t>> touched;
  // Clears the allowed tiles in O(#allowed).
  void reset()
  {
    for (const auto& [z, index] : touched) {
      allowed[z][index] = 0;
    }
    touched.clear();
    bx_lo = by_lo = std::numeric_limits<int>::max();
    bx_hi = by_hi = -1;
  }
  bool allowedTile(int z, int tx, int ty) const
  {
    return z >= 0 && z < static_cast<int>(allowed.size()) && tx >= 0
           && tx < tiles_x && ty >= 0 && ty < tiles_y
           && allowed[z][size_t(tx) * tiles_y + ty] != 0;
  }
  // Bounding box of all allowed tiles.
  int bx_lo = std::numeric_limits<int>::max();
  int by_lo = std::numeric_limits<int>::max();
  int bx_hi = -1;
  int by_hi = -1;

  void allow(int z, int tx, int ty)
  {
    if (z >= 0 && z < static_cast<int>(allowed.size()) && tx >= 0
        && tx < tiles_x && ty >= 0 && ty < tiles_y) {
      uint8_t& cell = allowed[z][size_t(tx) * tiles_y + ty];
      if (!cell) {
        touched.emplace_back(z, size_t(tx) * tiles_y + ty);
      }
      cell = 1;
      bx_lo = std::min(bx_lo, tx);
      by_lo = std::min(by_lo, ty);
      bx_hi = std::max(bx_hi, tx);
      by_hi = std::max(by_hi, ty);
    }
  }
  // Adds a tile as widened part; a tile of the area stays one.
  void allowWidened(int z, int tx, int ty)
  {
    if (z >= 0 && z < static_cast<int>(allowed.size()) && tx >= 0
        && tx < tiles_x && ty >= 0 && ty < tiles_y) {
      uint8_t& cell = allowed[z][size_t(tx) * tiles_y + ty];
      if (!cell) {
        cell = 2;
        touched.emplace_back(z, size_t(tx) * tiles_y + ty);
      }
      bx_lo = std::min(bx_lo, tx);
      by_lo = std::min(by_lo, ty);
      bx_hi = std::max(bx_hi, tx);
      by_hi = std::max(by_hi, ty);
    }
  }
  // Vertex (i, j) of layer z lies in the widened part.
  bool widened(const TrackLayer& l, int z, int i, int j) const
  {
    const int t = l.track_tile[i];
    const int p = l.pos_tile[j];
    const int tx = l.horizontal ? p : t;
    const int ty = l.horizontal ? t : p;
    return allowed[z][size_t(tx) * tiles_y + ty] == 2;
  }
  bool contains(const TrackLayer& l, int z, int i, int j) const
  {
    const int t = l.track_tile[i];
    const int p = l.pos_tile[j];
    const int tx = l.horizontal ? p : t;
    const int ty = l.horizontal ? t : p;
    return allowed[z][size_t(tx) * tiles_y + ty] != 0;
  }
};

// Target cluster for the future cost: a rectangle on a layer range.
struct TargetBox
{
  Coord xlo, ylo, xhi, yhi;
  int zlo, zhi;
  // Smallest terminal cost of the targets in the box; added to the bound.
  Cost cost = 0;
};

class SimplePotential;

// Lower bound on the cost from a location to the targets of a search
// (future cost of Sec. 4.1; potentials of arXiv:2111.06169). It must be
// feasible for the search graph: pi(v) <= c(v, w) + pi(w) on every edge.
class FutureCostOracle
{
 public:
  virtual ~FutureCostOracle() = default;
  virtual Cost query(int z, Coord x, Coord y) const = 0;
  // Non-null when this oracle is backed directly by a SimplePotential
  // (allows PathSearch to call SimplePotential::query without virtual
  // dispatch).
  virtual const SimplePotential* asSimplePotential() const { return nullptr; }
};

// Same-net rules between the vias of the searching net (Lef58Rules.md).
// A via is given by its lower vertex (zv, i, j) on via layer zv (between
// track layers zv and zv + 1). The vertex search refuses a via that
// allowed() rejects (against the net's cuts outside the search) or that
// pairAllowed() rejects together with the via by which the path entered
// the current layer, when both are on via layer zv: the path turns back on
// `turn_layer` (zv or zv + 1), and the pads of the two vias on the other
// layer are not connected by it.
class SameNetVias
{
 public:
  virtual ~SameNetVias() = default;
  virtual bool allowed(int zv, int i, int j) const = 0;
  virtual bool pairAllowed(int zv, int i, int j, int i0, int j0, int turn_layer)
      const = 0;
  // Via layers with rules (the search checks only their vias).
  bool active(const int zv) const
  {
    return zv >= 0 && zv < static_cast<int>(layers.size()) && layers[zv] != 0;
  }
  std::vector<uint8_t> layers;
  // The search looks for the entering via within this distance (DBU, in x
  // and y) of the vertex.
  Coord reach = 0;
};

// Same-net rules as a label system (BrSameNetLabels.h, SameNetLabels.md).
class SameNetLabels;
struct LabelRun;
struct LabelVia;

// Preferred-direction edges (j, j + 1) for jlo <= j < jhi on track i of
// layer z that the searching net may use at a discount (reservations of
// its input wiring, arXiv:2111.06169 Sec. 5.2).
struct DiscountRun
{
  int z, i, jlo, jhi;
};

struct SearchRequest
{
  int32_t net = -1;
  const Region* region = nullptr;
  // Source vertices with their initial cost (0 on the routed tree, stub
  // cost at pin attachments).
  std::vector<std::pair<size_t, Cost>> sources;
  // Target vertices: (vertex, terminal cost, target id).
  struct Target
  {
    size_t vertex;
    Cost cost;
    int id;
  };
  std::vector<Target> targets;
  std::vector<TargetBox> target_boxes;
  // Wire type of the connection (Sec. 4.1: "a wiretype w"); wire types
  // outside the fast grid are answered by the distance rule checker.
  int wire_type = 0;
  // Rip-up mode (Sec. 4.2): vertices and edges whose shapes become legal
  // after ripping up shapes of ripup level <= max_ripup_level are usable at
  // ripup_cost * (1 + history).
  bool ripup = false;
  Cost ripup_cost = 0;
  RipupLevel max_ripup_level = kMaxRemovableLevel;
  // Fast-grid words near the searching net's own shapes with those shapes
  // removed (Sec. 4.4); nullptr: none.
  const FastGridOverlay* overlay = nullptr;
  // Per-vertex label budget of the search (0: unlimited); a search that
  // exceeds it stops without a path and reports `aborted`.
  size_t label_limit = 0;
  bool use_intervals = true;
  // Interval property (ii) of Sec. 4.1 for vias as well as jogs. Without
  // it, intervals ignore via availability and relax vias per vertex.
  bool interval_via_property = true;
  // Among intervals at the same key, process the one whose J_I(delta)
  // reaches the smallest future cost first (the vertex search's deeper-
  // first rule) instead of the largest (Algorithm 4, line 12). Both are
  // exact; this one reaches the targets early in the last key level.
  bool interval_nearest_first = false;
  // pi_H of Sec. 4.1 with lb_via(z) = cost of the cheapest via stack from z
  // to a target layer (exact); false keeps dz * (cheapest via).
  bool exact_future_cost = true;
  // Optional future cost; nullptr selects the l1 bound pi_H on the target
  // boxes. The interval search uses an oracle as pi with property (i)
  // checked between neighbours (it needs wire_unit 1); only the vertex
  // search supports discounts.
  const FutureCostOracle* future_cost = nullptr;
  std::vector<DiscountRun> discounts;
  Cost discount_rate = 0;  // cost per DBU of a discounted edge
  // Wire spreading (Gester et al. 2013, Sec. 4.2): in tiles where global
  // routing left room ([z][tx * tiles_y + ty] != 0), entering a wire vertex
  // next to an occupied track costs spread_cost, which keeps the tracks
  // beside routed wires free where space allows. In the interval search
  // such vertices are singletons and the cost enters the wire relaxations.
  const std::vector<std::vector<uint8_t>>* spread_tiles = nullptr;
  Cost spread_cost = 0;
  // Minimum neighbor wire RipupLevel that triggers spread_cost (1 = any
  // occupied track; higher values protect only critical/fixed wires).
  RipupLevel spread_min_level = 1;
  // Per-layer additive wire cost per DBU (Gester et al. 2013, Sec. 5.1
  // layer-range penalty): added to preferred-direction wire and jog rates on
  // layer z. Empty means 0 on all layers; all entries must be >= 0.
  std::vector<Cost> layer_wire_penalty;
  // Same-net via rules (vertex search only; nullptr: none).
  const SameNetVias* same_net_vias = nullptr;
  // Vertex search: a wire or jog step that ends in the widened part of the
  // region (Region::widened) costs this percentage more ("higher cost for
  // deviating from global routing"). Costs only grow, so every future cost
  // (target boxes, PotentialOracle) stays a lower bound. The interval search
  // does not price it; BonnRouteDR sets it only for the vertex search.
  int corridor_cost_percent = 0;
  // Vertex search: in tiles where global routing left most tracks of the
  // layer free ([z][tx * tiles_y + ty] != 0), jogs cost the layer's
  // jog_factor_low instead of jog_factor (a wrong-way wire blocks the
  // crossing tracks it uses, which matters where they are in demand).
  const std::vector<std::vector<uint8_t>>* jog_low_tiles = nullptr;
  // Same-net rules as a label system (vertex search only; nullptr: none;
  // SameNetLabels.md). The plain search runs first and its path is checked
  // against the rules; the label search follows when the path violates one
  // (mode 1) or always (mode 2, a measurement), and its path replaces the
  // plain one when it is a simple path with fewer violations. Mode 3
  // observes: it checks the plain path and keeps it (no label search).
  SameNetLabels* same_net_labels = nullptr;
  int same_net_label_mode = 1;
  // The label search settles at most this multiple of the vertices the plain
  // search settled, plus same_net_label_effort_base labels (0: no bound).
  int same_net_label_effort = 32;
  int64_t same_net_label_effort_base = 4096;
  // The label search stops at paths that cost this much more than the plain
  // path (0: no bound).
  Cost same_net_label_detour = 0;
  // Vertex search: inline zero-reduced-cost / direct-continuation preferred-
  // direction ray fast-forward with single-unpack 64-bit fast-grid words and
  // neighbor-track spread/jog reuse. Bit-exact with the plain vertex search.
  bool ray_fast_forward = true;
  // Vertex search: exact O(1) pattern probe (0-hop, straight, vertical via
  // stack, 1-bend L, 2-bend Z / short jog) before setting up the search
  // window and A* heap. Accepts only a legal path whose exact cost equals the
  // admissible global lower bound across all (source, target) pairs.
  bool pattern_fast_path = false;
};

struct SearchResult
{
  bool found = false;
  Cost cost = kInfCost;
  int target_id = -1;
  size_t target_vertex = 0;
  std::vector<size_t> path;  // from target back to a source
  // Statistics.
  int64_t heap_pops = 0;
  int64_t heap_pushes = 0;
  int64_t settled = 0;
  // Legality queries answered by the fast grid / the distance rule checker.
  int64_t fast_grid_queries = 0;
  int64_t checker_queries = 0;
  // Run labels popped, and those whose continuation (the run label they
  // pushed one position further along the track) is the very next pop
  // (vertex search).
  int64_t run_label_pops = 0;
  int64_t run_continuations = 0;
  // Pops answered by the last pushed item without a heap operation
  // (vertex search, SearchQueue).
  int64_t held_pops = 0;
  // Preferred-direction ray steps taken inline without heap push/pop.
  int64_t ray_inline_steps = 0;
  // 1 when answered directly by the exact O(1) pattern fast-path.
  int64_t pattern_fast_hits = 0;
  bool aborted = false;  // label budget exceeded
  // Same-net label search (SearchRequest::same_net_labels): what followed
  // the plain search.
  enum LabelOutcome : uint8_t
  {
    kLabelsOff = 0,         // no rules, or no path
    kLabelsClean,           // the plain path satisfies the rules
    kLabelsResolved,        // replaced by a path without violations
    kLabelsImproved,        // replaced by a path with fewer violations
    kLabelsNoProgression,   // the label search found none (plain path kept)
    kLabelsRepeatedVertex,  // its progression is no path (plain path kept)
    kLabelsNotBetter,       // its path has no fewer violations (kept)
    kLabelsEffort,  // stopped at the effort, detour or label bound (kept)
    kLabelsObserved,  // mode 3: the plain path violates a rule (kept)
  };
  uint8_t label_outcome = kLabelsOff;
  // Rule violations of the plain path and of the label search's path, the
  // costs of both (kInfCost: none) and the labels the label search settled.
  int plain_violations = 0;
  int label_violations = 0;
  Cost plain_cost = kInfCost;
  Cost label_cost = kInfCost;
  int64_t label_settled = 0;
};

// Counters of the same-net label search of one PathSearch (SameNetLabels.md).
struct LabelStatistics
{
  int64_t checked_paths = 0;    // paths of the plain search checked
  int64_t violating_paths = 0;  // of them with a rule violation
  // Violations of the plain paths by rule: a via against the net's shapes
  // outside the search, two vias of the path, a via against the access path
  // of the path's source, of its target.
  int64_t static_violations = 0;
  int64_t pair_violations = 0;
  int64_t source_violations = 0;
  int64_t target_violations = 0;
  int64_t label_searches = 0;
  int64_t resolved = 0;
  int64_t improved = 0;
  int64_t no_progression = 0;
  int64_t repeated_vertex = 0;
  int64_t not_better = 0;
  int64_t effort_stops = 0;
  int64_t label_settled = 0;   // labels settled by the label searches
  int64_t plain_settled = 0;   // vertices settled by their plain searches
  int64_t label_nodes = 0;     // labels created
  int64_t anchored_nodes = 0;  // of them with an anchor
  // Violations left in the paths handed back (kept plain paths and
  // improved paths) and the cost added by the replaced paths.
  int64_t violations_left = 0;
  Cost added_cost = 0;
  double seconds = 0;  // thread time of the label searches
  // Diagnostics (SameNetLabelRules::setDiagnostics): the conflicting shape
  // pairs of the violating plain paths, by rule (via against the net's
  // shapes outside the search, two vias, via against the source's access
  // path, against the target's), by rule family (cut; metal: spacing only,
  // with a line-end rule, other side or corner rules) and by what fills the
  // gap between the two shapes (nothing; the net's shapes outside the
  // search, the access paths and the straight run; the path's own wires and
  // vias in addition; no facing gap, the shapes lie diagonally).
  int64_t conflicts[4][4][4] = {};
  void add(const LabelStatistics& o);
};

// pi_H of Sec. 4.1 over the target boxes of a search, in flat arrays: per
// box its bounds, per (layer, box) the via bound plus terminal cost. The
// value at (z, x, y) is min over boxes of l1 distance * rate + constant.
class TargetBoxBound
{
 public:
  // via_prefix[z] = cost of the vias 0 -> z; min_via_cost bounds a via
  // when exact_future_cost is off. When prune_rate > 0, boxes strictly
  // dominated at every (z, x, y) by another box are pruned (exact).
  void setup(const SearchRequest& request,
             const std::vector<Cost>& via_prefix,
             Cost min_via_cost,
             Cost prune_rate = 0);
  bool empty() const { return xlo_.empty(); }
  size_t size() const { return xlo_.size(); }
  // Via bound plus terminal cost of box b from layer z.
  Cost constant(const int z, const size_t b) const
  {
    return constant_[static_cast<size_t>(z) * xlo_.size() + b];
  }
  Cost at(const int z, const Coord x, const Coord y, const Cost rate) const
  {
    const size_t n = xlo_.size();
    const Cost* constant = constant_.data() + static_cast<size_t>(z) * n;
    Cost best = kInfCost;
    for (size_t b = 0; b < n; b++) {
      const Cost dx = std::max({0, xlo_[b] - x, x - xhi_[b]});
      const Cost dy = std::max({0, ylo_[b] - y, y - yhi_[b]});
      best = std::min(best, (dx + dy) * rate + constant[b]);
    }
    return best;
  }
  // Exact future-cost change along an axis-parallel ray step from coordinate
  // `prev` to `next` when both lie on the same side outside all target boxes.
  bool rayDelta(const bool horizontal,
                const Coord prev,
                const Coord next,
                const Cost rate,
                Cost& delta) const
  {
    const Coord lo = horizontal ? min_xlo_ : min_ylo_;
    const Coord hi = horizontal ? max_xhi_ : max_yhi_;
    if (next > prev) {
      if (next <= lo) {
        delta = -(static_cast<Cost>(next) - prev) * rate;
        return true;
      }
      if (prev >= hi) {
        delta = (static_cast<Cost>(next) - prev) * rate;
        return true;
      }
    } else {
      if (next >= hi) {
        delta = -(static_cast<Cost>(prev) - next) * rate;
        return true;
      }
      if (prev <= lo) {
        delta = (static_cast<Cost>(prev) - next) * rate;
        return true;
      }
    }
    return false;
  }

 private:
  std::vector<Coord> xlo_;
  std::vector<Coord> xhi_;
  std::vector<Coord> ylo_;
  std::vector<Coord> yhi_;
  std::vector<Cost> constant_;
  Coord min_xlo_ = 0;
  Coord max_xhi_ = 0;
  Coord min_ylo_ = 0;
  Coord max_yhi_ = 0;
};

// Per-vertex labels of a search window, stored in pages that a search
// allocates when it touches them: memory follows the explored part of the
// window, not its bounding box (a net spanning the die has a window of
// most of the track graph). Pages are reused by later searches. With
// kClear, a page is reset to Label{} when a search first touches it, so
// labels need no epoch of their own; otherwise stale labels carry older
// epochs. A search may be limited to a number of pages; beyond it, labels
// go to a scratch page and overflow() is set (the search then stops).
// Between searches at most kKeptBytes of pages stay allocated.
template <typename Label, bool kClear = false>
class PagedLabels
{
 public:
  static constexpr int kPageBits = 10;
  static constexpr size_t kPageSize = size_t{1} << kPageBits;
  static constexpr size_t kKeptBytes = size_t{16} << 20;

  // Starts a search over `size` window vertices with at most `limit`
  // labels (0: unlimited); returns its epoch.
  uint32_t reset(const size_t size, const size_t limit = 0)
  {
    const size_t kept = kKeptBytes / (kPageSize * sizeof(Label));
    if (pool_.size() > kept) {
      pool_.resize(kept);
    }
    limit_pages_ = limit == 0 ? 0 : (limit + kPageSize - 1) / kPageSize;
    overflow_ = false;
    const size_t pages = (size >> kPageBits) + 1;
    if (slots_.size() < pages) {
      slots_.resize(pages, Slot{});
    }
    used_ = 0;
    if (++epoch_ == 0) {
      std::fill(slots_.begin(), slots_.end(), Slot{});
      for (auto& page : pool_) {
        std::fill(page.get(), page.get() + kPageSize, Label{});
      }
      epoch_ = 1;
    }
    return epoch_;
  }
  Label& operator[](const size_t index)
  {
    const Slot& slot = slots_[index >> kPageBits];
    if (slot.epoch == epoch_) {
      return slot.page[index & (kPageSize - 1)];
    }
    return touch(index);
  }
  // Read-only lookup: returns pointer to existing label in the current epoch,
  // or nullptr without allocating a page or affecting overflow().
  const Label* peek(const size_t index) const
  {
    const Slot& slot = slots_[index >> kPageBits];
    return slot.epoch == epoch_ ? &slot.page[index & (kPageSize - 1)] : nullptr;
  }
  bool overflow() const { return overflow_; }
  size_t bytes() const
  {
    return slots_.capacity() * sizeof(Slot)
           + pool_.size() * kPageSize * sizeof(Label);
  }
  // Largest page count a search has used.
  size_t peakPages() const { return peak_pages_; }

 private:
  // A page of the window: its storage while `epoch` is the current one.
  struct Slot
  {
    Label* page = nullptr;
    uint32_t epoch = 0;
  };
  // First touch of a page in this search.
  [[gnu::noinline]] Label& touch(const size_t index)
  {
    Slot& slot = slots_[index >> kPageBits];
    if (limit_pages_ != 0 && used_ >= limit_pages_) {
      overflow_ = true;
      if (!scratch_) {
        scratch_ = std::make_unique<Label[]>(1);
      }
      scratch_[0] = Label{};
      return scratch_[0];
    }
    if (used_ == pool_.size()) {
      pool_.push_back(std::make_unique<Label[]>(kPageSize));
    }
    slot.page = pool_[used_++].get();
    slot.epoch = epoch_;
    peak_pages_ = std::max(peak_pages_, used_);
    if constexpr (kClear) {
      std::fill(slot.page, slot.page + kPageSize, Label{});
    }
    return slot.page[index & (kPageSize - 1)];
  }

  std::vector<Slot> slots_;
  std::vector<std::unique_ptr<Label[]>> pool_;
  std::unique_ptr<Label[]> scratch_;
  size_t used_ = 0;
  size_t limit_pages_ = 0;
  size_t peak_pages_ = 0;
  bool overflow_ = false;
  uint32_t epoch_ = 0;
};

// Vertex search with future cost on the track graph (use_intervals = 0).
class PathSearch
{
 public:
  PathSearch(const TrackGraph& graph, const FastGrid& grid)
      : graph_(graph), grid_(grid)
  {
  }
  // The plain search, followed by the same-net label search when the
  // request has rules (SearchRequest::same_net_labels).
  SearchResult run(const SearchRequest& request);
  size_t scratchBytes() const { return labels_.bytes(); }
  size_t peakScratchBytes() const
  {
    return labels_.peakPages() * Labels::kPageSize * sizeof(Label);
  }
  const LabelStatistics& labelStatistics() const { return label_stats_; }

 private:
  // One label per vertex (Sec. 4.1).
  SearchResult runPlain(const SearchRequest& request);
  void initSearchState(const SearchRequest& request);
  bool tryFastPatternPath(const SearchRequest& request, SearchResult& result);
  bool window_ready_ = false;
  enum Parent : uint8_t
  {
    kSource = 0,
    kFromLower = 1,       // along: came from j - 1
    kFromHigher = 2,      // along: came from j + 1
    kFromTrackBelow = 3,  // jog: came from i - 1
    kFromTrackAbove = 4,  // jog: came from i + 1
    kFromLayerBelow = 5,  // via from z - 1
    kFromLayerAbove = 6,  // via from z + 1
  };
  // A heap entry at vertex (z, i, j). Ties of key and g are broken by the
  // vertex in (z, i, j) order, which is the order of the vertex ids:
  // `order` packs (z, i, j, dir + 1) so that one comparison breaks them
  // (a vertex is queued at most once per g, so dir never decides).
  struct Item
  {
    Cost key;
    Cost g;
    uint64_t order;
    int32_t aux;
    bool operator>(const Item& o) const
    {
      if (key != o.key) {
        return key > o.key;
      }
      if (g != o.g) {
        return g < o.g;  // deeper first on ties
      }
      return order > o.order;
    }
  };
  // dir: 0 vertex label, +1 / -1 ray, 2 sink.
  Item makeItem(const Cost key,
                const Cost g,
                const int z,
                const int i,
                const int j,
                const int aux,
                const int dir) const
  {
    return Item{key, g, order_.pack(z, i, j, dir), aux};
  }

  Cost futureCost(int z, Coord x, Coord y) const;
  // FastGridReader::level, inlined: the run cursors answer most queries
  // without a call.
  RipupLevel level(const At a, Kind k) const
  {
    return detail::levelOf(
        grid_,
        a.z,
        a.i,
        a.j,
        k,
        req_->wire_type,
        reader_.ignoredOwner(),
        &counters_,
        [this](int z, int i, int j) { return reader_.wiringWord(z, i, j); },
        [this](int z, int i, int c) { return reader_.viaWord(z, i, c); });
  }
  // A vertex or edge of level l may be entered: legal, or removable in
  // rip-up mode.
  bool usable(const RipupLevel l) const
  {
    return l == kLegal || (req_->ripup && l <= req_->max_ripup_level);
  }
  // Rip-up penalty of entering a of level l.
  Cost penalty(At a, RipupLevel l) const;
  Cost penaltyFast(const At a, const RipupLevel l) const
  {
    return l == kLegal ? 0 : penalty(a, l);
  }
  RipupLevel oracleEdgeLevel(const int z,
                             const int i,
                             const int j,
                             const Kind kind) const
  {
    counters_.checker++;
    const LegalityOracle* oracle = grid_.oracle();
    return oracle != nullptr
               ? oracle->edgeLevel(
                     z, i, j, req_->wire_type, kind, reader_.ignoredOwner())
               : kNotRemovable;
  }
  bool enter(const At a, const Kind k) const { return usable(level(a, k)); }
  // SearchQueue on queue_. Item::operator> is a strict total order (no
  // two queued items share key, g and vertex), so the pop sequence is that
  // of any other heap.
  void push(const Item& item)
  {
    queue_.push(item);
    res_->heap_pushes++;
  }
  bool relax(int z, int i, int j, Cost g, Parent parent, int8_t dir);
  bool relaxLocal(int z,
                  int i,
                  int j,
                  size_t li,
                  Cost g,
                  Parent parent,
                  int8_t dir,
                  Cost& out_key);
  // Cost of the preferred-direction edge between positions j and j2,
  // including the wire spreading cost of entering j2.
  Cost wireCost(int z, int i, int j, int j2) const;
  Cost spreadCost(int z, int i, int j) const;
  Cost layerPenalty(int z) const
  {
    return z < static_cast<int>(req_->layer_wire_penalty.size())
               ? req_->layer_wire_penalty[z]
               : 0;
  }
  Cost jogFactor(int z, int i, int j) const;
  // Surcharge of a step of cost `base` that ends at (z, i, j).
  Cost corridorCost(int z, int i, int j, Cost base) const;
  void settle(int z, int i, int j, Cost g);
  bool settleFast(int z,
                  int i,
                  int j,
                  size_t li,
                  Cost g,
                  Cost key,
                  uint64_t own_word,
                  bool has_below,
                  uint64_t below_word,
                  bool has_above,
                  uint64_t above_word,
                  bool& sink_pushed);
  Cost peekDist(const size_t li) const
  {
    const size_t page = li >> kLabelPageBits;
    if (page == label_page_) {
      return label_ptr_[li & (Labels::kPageSize - 1)].dist;
    }
    const Label* l = labels_.peek(li);
    return l != nullptr ? l->dist : kInfCost;
  }
  void runFastLoop();
  // The via by which the path to the settled vertex (z, i, j) entered layer
  // z, as via layer and lower vertex; false if the path starts on the layer
  // or the via is farther than `reach` in x or y.
  bool enteringVia(int z, int i, int j, Coord reach, At& via) const;

  const TrackGraph& graph_;
  const FastGrid& grid_;
  const SearchRequest* req_ = nullptr;
  SearchResult* res_ = nullptr;
  mutable LegalityCounters counters_;
  mutable FastGridReader reader_;
  Cost min_via_cost_ = 0;
  std::vector<Cost> via_prefix_;  // via_prefix_[z] = cost of vias 0 -> z
  Cost min_wire_rate_ = 1;
  TargetBoxBound boxes_;
  const SimplePotential* simple_oracle_ = nullptr;

  // Search window: per layer track range [i0, i0 + ni) and position range
  // [j0, j0 + nj) covering the region; local index = wbase + di * nj + dj.
  struct Window
  {
    int i0 = 0, ni = 0, j0 = 0, nj = 0;
    size_t wbase = 0;
  };
  bool local(int z, int i, int j, size_t& index) const
  {
    const Window& w = window_[z];
    const int di = i - w.i0;
    const int dj = j - w.j0;
    if (di < 0 || di >= w.ni || dj < 0 || dj >= w.nj) {
      return false;
    }
    index = w.wbase + static_cast<size_t>(di) * w.nj + dj;
    return true;
  }
  void setupWindow(const SearchRequest& request);
  std::vector<Window> window_;

  // Labels of one search (pages reset on first touch, see PagedLabels):
  // dist = kInfCost until the vertex is labelled; marks tell sources,
  // targets (target_index) and discounted edges (j, j + 1) at j.
  enum Mark : uint8_t
  {
    kMarkSource = 1,
    kMarkTarget = 2,
    kMarkDiscount = 4,
  };
  struct Label
  {
    Cost dist = kInfCost;
    int32_t target_index = 0;
    uint8_t parent = 0;
    uint8_t marks = 0;
  };
  using Labels = PagedLabels<Label, /*kClear=*/true>;
  static constexpr int kLabelPageBits = Labels::kPageBits;
  mutable Labels labels_;
  mutable size_t label_page_ = std::numeric_limits<size_t>::max();
  mutable Label* label_ptr_ = nullptr;
  Label& labelAt(const size_t li) const
  {
    const size_t page = li >> kLabelPageBits;
    if (page == label_page_) {
      return label_ptr_[li & (Labels::kPageSize - 1)];
    }
    Label& l = labels_[li];
    if (!labels_.overflow()) {
      label_page_ = page;
      label_ptr_ = &l - (li & (Labels::kPageSize - 1));
    }
    return l;
  }
  uint32_t epoch_ = 0;
  SearchQueue<Item> queue_;
  VertexOrder order_;  // Item::order

  // --- Same-net label search (BrLabelSearch.cpp, SameNetLabels.md) ---
  // It runs after the plain search of the same request and reads that
  // search's window, marks (sources, targets, discounts) and reader.
  // A label is a vertex with a type: free (0), a via of the path (1 + the
  // via's lower vertex) or the access path of a source entry
  // (kSourceAnchor | entry). kJoinedRun marks a typed label whose path ran
  // along one track since the via or the source, without a jog
  // (br::LabelRun).
  static constexpr uint64_t kSourceAnchor = uint64_t{1} << 63;
  static constexpr uint64_t kJoinedRun = uint64_t{1} << 62;
  static constexpr uint32_t kNoLabel = 0xffffffffu;
  struct LabelNode
  {
    size_t local = 0;     // window index of the vertex
    uint64_t anchor = 0;  // label type
    size_t vertex = 0;    // track-graph vertex
    Cost dist = kInfCost;
    uint32_t parent = kNoLabel;
  };
  struct LabelItem
  {
    Cost key;
    Cost g;
    uint64_t order;
    uint32_t node;
    int32_t target;  // target entry of a sink item, -1 otherwise
    bool operator>(const LabelItem& o) const
    {
      if (key != o.key) {
        return key > o.key;
      }
      if (g != o.g) {
        return g < o.g;  // deeper first on ties
      }
      if (order != o.order) {
        return order > o.order;
      }
      if (node != o.node) {
        return node > o.node;
      }
      return target > o.target;
    }
  };
  struct LabelViolations
  {
    int fixed = 0;   // via against the net's shapes outside the search
    int pair = 0;    // two vias of the path
    int source = 0;  // via against the source's access path
    int target = 0;  // via against the target's access path
    int total() const { return fixed + pair + source + target; }
  };
  // The path check and the label search that follow the plain search.
  void applySameNetLabels(const SearchRequest& request, SearchResult& result);
  // Rule violations of a path (target first, as SearchResult::path) that
  // starts at source entry `source` and ends at target entry `target`.
  LabelViolations labelViolations(const std::vector<size_t>& path,
                                  int source,
                                  int target) const;
  // The vias of a path (target first) from its source, each with the
  // straight run that leads to it from the previous via (from the source for
  // the first one; none across a jog), and the straight run after the last
  // via; `wires`: every step of the path along one layer.
  void pathVias(const std::vector<size_t>& path,
                std::vector<LabelVia>& vias,
                std::vector<LabelRun>& runs_before,
                LabelRun& end_run,
                std::vector<LabelRun>* wires) const;
  // The entry the plain search uses at a vertex: the first cheapest one.
  int sourceEntryAt(size_t vertex) const;
  int targetEntryAt(size_t vertex) const;
  // Dijkstra on (vertex, label type); true when it reached a target.
  bool runLabelled(Cost plain_cost,
                   int64_t plain_settled,
                   std::vector<size_t>& path,
                   Cost& cost,
                   int& target,
                   int64_t& settled,
                   bool& stopped);
  uint32_t findLabel(size_t local, uint64_t anchor) const;
  uint32_t makeLabel(size_t local, uint64_t anchor, size_t vertex);
  void growLabelTable();
  // A label of type `anchor` at window index `local` with cost g is
  // dominated by the free label or by the joined label of its type.
  bool dominated(size_t local, uint64_t anchor, Cost g) const;
  void relaxLabel(int z,
                  int i,
                  int j,
                  Cost g,
                  uint64_t anchor,
                  uint32_t parent);
  // The label type after a wire step (jog false) or a jog to (z, i, j): the
  // anchor while (z, i, j) is in its window, kJoinedRun only after a wire.
  uint64_t keptAnchor(uint64_t anchor, int z, int i, int j, bool jog) const;
  // The straight run of a label at (z, i, j) with type `anchor` (none
  // without kJoinedRun).
  LabelRun labelRun(uint64_t anchor, int z, int i, int j) const;
  void expandLabel(uint32_t node, int z, int i, int j, Cost g);
  std::vector<LabelNode> label_nodes_;
  std::vector<uint32_t> label_table_;  // open addressing: node index + 1
  SearchQueue<LabelItem> label_queue_;
  // (window index, target entry) of every target entry, sorted.
  std::vector<std::pair<size_t, int>> label_targets_;
  LabelStatistics label_stats_;
};

// Interval-based shortest path search (Sec. 4.1, Algorithm 4; Hetzel 1998,
// Peyer et al. 2009). Vertices of a track are grouped on the fly into
// maximal intervals I on which (i) the future cost changes by exactly the
// distance between vertices and (ii) the jog edges are the same. Each
// interval keeps a set L(I) of non-redundant labels (v, delta) with reduced
// distance d(v') = delta + |v - v'| - pi(v) + pi(v'); intervals are
// processed at their frontier J_I(delta) in increasing delta. Via edges are
// relaxed per vertex of J_I(delta): their positions interleave on layers
// whose neighbours have different pitches, so requiring (ii) for vias would
// reduce most intervals to single vertices. Target vertices and vertices
// with rip-up penalties form single-vertex intervals.
class IntervalSearch
{
 public:
  IntervalSearch(const TrackGraph& graph, const FastGrid& grid)
      : graph_(graph), grid_(grid)
  {
  }
  SearchResult run(const SearchRequest& request);
  size_t scratchBytes() const { return labels_.bytes(); }
  size_t peakScratchBytes() const
  {
    return labels_.peakPages() * Labels::kPageSize * sizeof(VertexLabel);
  }
  int64_t intervals() const { return num_intervals_; }
  int64_t labels() const { return num_labels_; }
  // Why intervals end (Sec. 4.1 properties), counted per interval end.
  enum IntervalEnd : uint8_t
  {
    kEndTrack = 0,        // end of the track or of the search window
    kEndStartVertex,      // the start vertex cannot join any interval
    kEndNeighbour,        // neighbour unusable, target, source or outside R
    kEndWireEdge,         // preferred-direction edge unusable
    kEndJogProperty,      // property (ii) differs for jogs
    kEndViaProperty,      // property (ii) differs for vias only
    kEndFutureCostSlope,  // property (i) fails
    kNumIntervalEnds
  };
  int64_t intervalEnds(IntervalEnd reason) const { return ends_[reason]; }
  int64_t intervalVertices() const { return interval_vertices_; }

 private:
  struct Label
  {
    int k;       // position index within the interval (0 = target end)
    Cost delta;  // reduced distance at k
    int32_t pred_interval;  // -1 for a source label
    int pred_k;
    int64_t order;  // preserve the oldest label when envelope values tie
  };
  struct Interval
  {
    int z, i;
    int ja, jb;  // position range, inclusive
    int dir;     // +1: k = j - ja (target end at ja); -1: k = jb - j
    Cost future_at_ja;
    std::vector<Label> labels;  // ordered by k
    // Prefix minima of delta - 2*x and suffix minima of delta. They query
    // the lower envelope in O(log labels) without scanning every label.
    std::vector<int> prefix_best;
    std::vector<int> suffix_best;
    int frontier = 0;  // vertices with k < frontier are settled
    int n() const { return jb - ja + 1; }
    int jOf(int k) const { return dir > 0 ? ja + k : jb - k; }
    int kOf(int j) const { return dir > 0 ? j - ja : jb - j; }
    Cost futureCost(const TrackLayer& layer, int j) const
    {
      return future_at_ja
             + dir
                   * (static_cast<Cost>(layer.positions[j])
                      - layer.positions[ja]);
    }
  };
  struct Event
  {
    Cost key;
    Cost max_future;
    int32_t interval;  // -1: sink (target reached), kPendingEvent
    int32_t aux;       // frontier at enqueue time, target index, pending index
    bool operator>(const Event& o) const
    {
      if (key != o.key) {
        return key > o.key;
      }
      // Algorithm 4, line 12: among intervals at delta, choose the one
      // whose settled run contains the largest future cost (max_future is
      // its negation with interval_nearest_first). Sinks come first.
      if (max_future != o.max_future) {
        return max_future < o.max_future;
      }
      return interval > o.interval;
    }
  };

  Cost futureCost(int z, int i, int j) const;
  // Wire spreading cost of entering wire vertex (z, i, j) along its track
  // (as PathSearch::spreadCost).
  Cost spreadCost(int z, int i, int j) const;
  Cost layerPenalty(int z) const
  {
    return z < static_cast<int>(req_->layer_wire_penalty.size())
               ? req_->layer_wire_penalty[z]
               : 0;
  }
  // FastGridReader::level, inlined: the run cursors answer most queries
  // of a track scan without a call.
  RipupLevel level(const At a, Kind k) const
  {
    return detail::levelOf(
        grid_,
        a.z,
        a.i,
        a.j,
        k,
        req_->wire_type,
        reader_.ignoredOwner(),
        &counters_,
        [this](int z, int i, int j) { return reader_.wiringWord(z, i, j); },
        [this](int z, int i, int c) { return reader_.viaWord(z, i, c); });
  }
  bool usableZero(At v, Kind k) const;
  bool enter(At v, Kind k) const;
  Cost penalty(At v, Kind k) const;
  bool inWindow(int z, int i, int j, size_t& li) const;
  int intervalOf(int z, int i, int j);
  int buildInterval(int z, int i, int j);
  // What the interval search needs to know about a vertex, computed once
  // per search into its vertex label: its jog and via transitions
  // (property (ii)) and the levels its interval membership depends on.
  enum : uint16_t
  {
    kTransJogBelow = 1,
    kTransJogAbove = 2,
    kTransViaBelow = 4,
    kTransViaAbove = 8,
    kTransPenalty = 16,    // an existing transition carries a rip-up penalty
    kInfoWireLegal = 32,   // kWire
    kInfoJogLegal = 64,    // kJog
    kInfoEdgeLegal = 128,  // kWireEdge to position j + 1
    kInfoVias = 256,       // the via bits are computed
    kInfoSpread = 512,     // entering the vertex costs the spreading cost
  };
  struct VertexLabel;
  uint16_t info(int z, int i, int j, VertexLabel& label) const;
  uint16_t viaInfo(int z, int i, int j, VertexLabel& label) const;
  // The fast-grid words of the vertex and its neighbours give all levels
  // at once; wire types outside the fast grid and marked edges go through
  // levelOf to the checker.
  uint16_t computeInfo(int z, int i, int j, bool vias) const;
  uint16_t computeVias(int z, int i, int j, uint64_t own) const;
  // Via transitions are part of the interval property, or carry rip-up
  // penalties that make vertices singletons: needed to build intervals.
  bool vias_at_build_ = true;
  Cost value(const Interval& iv, int k) const;
  const Label* argLabel(const Interval& iv, int k) const;
  void rebuildEnvelope(Interval& iv);
  int frontierEnd(const Interval& iv, Cost delta) const;
  void addLabel(int interval, int k, Cost delta, int pred_interval, int pred_k);
  // Settles J_I(delta) = [frontier, g) (g < 0: computed) and relaxes it.
  void process(int interval, Cost delta, int g);
  void pushEvent(int interval);

  const TrackGraph& graph_;
  const FastGrid& grid_;
  const SearchRequest* req_ = nullptr;
  SearchResult* res_ = nullptr;
  mutable LegalityCounters counters_;
  mutable FastGridReader reader_;
  Cost min_via_cost_ = 0;
  std::vector<Cost> via_prefix_;  // via_prefix_[z] = cost of vias 0 -> z
  TargetBoxBound boxes_;

  struct Window
  {
    int i0 = 0, ni = 0, j0 = 0, nj = 0;
    size_t wbase = 0;
  };
  std::vector<Window> window_;
  // Per-vertex state of one search (pages reset on first touch, see
  // PagedLabels); marks tell which fields hold data of this search.
  enum VertexMark : uint8_t
  {
    kMarkInterval = 1,  // interval_id: the vertex's interval
    kMarkSource = 2,
    kMarkTarget = 4,    // target_index
    kMarkInfo = 8,      // info
    kMarkPending = 16,  // pending_*: best deferred label
  };
  struct VertexLabel
  {
    // Best deferred label of a vertex outside every interval (see
    // relaxations in process): delta and predecessor.
    Cost pending_delta = 0;
    int32_t interval_id = 0;
    int32_t target_index = 0;
    int32_t pending_pred_interval = 0;
    int32_t pending_pred_k = 0;
    uint16_t info = 0;
    uint8_t marks = 0;
  };
  bool nearest_first_ = false;
  Cost tieKey(const Cost pi) const { return nearest_first_ ? -pi : pi; }
  static constexpr Cost kSinkTie = kInfCost;
  // Event::interval of a deferred label; Event::aux indexes pending_.
  static constexpr int32_t kPendingEvent = -2;
  struct Pending
  {
    int32_t z, i, j;
  };
  std::vector<Pending> pending_;
  // Event::interval of the jogs of a settled run J = [f, g) of a plain
  // interval (relaxed by relaxJogs); Event::aux indexes jog_runs_.
  static constexpr int32_t kJogEvent = -3;
  struct JogRun
  {
    int32_t interval;
    int32_t f, g;
    int32_t di;
    Cost delta;
  };
  std::vector<JogRun> jog_runs_;
  void relaxJogs(const JogRun& run);
  // While direct_, pushEvent stores the event in direct_event_ instead.
  bool direct_ = false;
  Event direct_event_{0, 0, -1, 0};
  using Labels = PagedLabels<VertexLabel, /*kClear=*/true>;
  mutable Labels labels_;
  // labels_[li] through the last page used (most lookups stay on a track).
  VertexLabel& label(const size_t li) const
  {
    if ((li >> kLabelPageBits) == label_page_) {
      return label_base_[li & kLabelPageMask];
    }
    VertexLabel& l = labels_[li];
    if (!labels_.overflow()) {
      label_page_ = li >> kLabelPageBits;
      label_base_ = &l - (li & kLabelPageMask);
    }
    return l;
  }
  static constexpr int kLabelPageBits = Labels::kPageBits;
  static constexpr size_t kLabelPageMask = Labels::kPageSize - 1;
  mutable size_t label_page_ = ~size_t{0};
  mutable VertexLabel* label_base_ = nullptr;
  // Per target box of the track being built: cross cost, along range.
  std::vector<std::array<Cost, 3>> track_future_;
  uint32_t epoch_ = 0;
  // intervals_[0, num_used_) belong to the current search; the others keep
  // their label storage for later searches (at most kKeptIntervals).
  std::vector<Interval> intervals_;
  int num_used_ = 0;
  static constexpr size_t kKeptIntervals = size_t{1} << 16;
  std::vector<Event> heap_;
  int64_t num_intervals_ = 0;
  std::array<int64_t, kNumIntervalEnds> ends_{};
  int64_t interval_vertices_ = 0;
  int64_t num_labels_ = 0;
};

}  // namespace drt::br
