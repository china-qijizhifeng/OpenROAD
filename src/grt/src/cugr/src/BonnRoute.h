// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// BonnRoute global routing (Gester et al., "BonnRoute: Algorithms and Data
// Structures for Fast and Good VLSI Routing", TODAES 18(2), 2013, Sec. 2):
// min-max resource sharing (Algorithm 2) over the CUGR 3D grid graph with a
// path-composition Steiner oracle (Algorithm 1), followed by randomized
// rounding and re-choosing among the generated candidates (Sec. 2.4).
//
// Resources are the CUGR wire edges (demand as committed by
// GridGraph::addTreeUsage, including via-pad flank demand) plus one objective
// resource (wire length + vias, CUGR cost weights). With extra_space, a net
// may also take extra space s(n, e) on its wire edges, and power and yield
// loss are two further resources (Sec. 2.1, Fig. 1; BonnRouteResources.h). Edge
// capacities follow Sec. 2.5 (BonnRouteCapacity.h) or, with capacity_model 0,
// CUGR's model. Pins are vertex sets V_p joined by zero-cost cliques
// (Sec. 2.1-2.2); the trees keep the used clique edges as pin links
// (GRTreeNode::isPinLink). The routing trees left on the nets are committed to
// the grid graph so that every CUGR downstream step (maze clean-up, guides,
// congestion report) applies as is.

#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "BonnRouteCapacity.h"
#include "BonnRouteResources.h"
#include "GRTree.h"
#include "geo.h"
#include "grt/BonnRouteExtraSpace.h"
#include "grt/BonnRouteTiming.h"

namespace utl {
class Logger;
}

namespace grt {

class GridGraph;
class GRNet;

// The estimator input of Sec. 2.5 (BonnRouteCapacity.h) for CUGR's grid,
// layers and blockages; capacities come back in GridGraph::edgeFlatIndex
// order.
bonnroute::CapacityGrid capacityGridFromCugr(const GridGraph& grid_graph);

struct BonnRouteParams
{
  // Algorithm 2: number of phases t and price update parameter epsilon.
  int phases = 125;
  double epsilon = 1.0;
  // A net keeps its previous solution while its current price is within
  // this factor of a certified lower bound of the current oracle optimum
  // (see the reuse certificate in resourceSharing()).
  double reuse_tolerance = 0.1;
  // Objective resource bound: (1 + slack) * congestion-free objective.
  double objective_slack = 0.05;
  // Objective weights, CUGR units: per M2 pitch of wire / per via.
  double wire_weight = 0.5;
  double via_weight = 4.0;
  // Oracle search region: net bbox expanded by margin + ratio * max(w, h).
  int margin = 3;
  double margin_ratio = 0.25;
  // Capacity floor used to normalise resource usage of blocked edges.
  double min_capacity = 0.25;
  // Nets processed with frozen prices per parallel batch. Fixed size keeps
  // results independent of the thread count.
  int batch_size = 128;
  int threads = 1;
  // Randomized rounding seed and re-choose passes.
  unsigned seed = 1;
  int repair_passes = 8;
  // Extra oracles only for nets crossing an overflowed edge after rounding.
  int overflow_passes = 0;
  // Zero-overflow objective polish passes after repair_passes: switches nets
  // to lower-objective candidates already explored in resource sharing when
  // doing so does not increase overflow on any edge.
  int objective_polish_passes = 2;
  // Pins as vertex sets V_p (Sec. 2.1): the cells of the pin's access
  // points (shape cells for a pin without any); false = one pre-selected
  // cell per pin.
  bool pin_sets = true;
  // Edge capacities: 1 = Sec. 2.5 estimate, 0 = CUGR's capacity model.
  int capacity_model = 1;
  // Sec. 2.5 refinements of capacity_model 1.
  bool capacity_single_tile = true;
  bool capacity_intra_tile = true;
  bool capacity_stacked_vias = true;
  double capacity_blockage_extension = 1.0;
  int capacity_single_tile_layers = 2;
  double capacity_single_tile_margin = 0.25;
  // Deterministic checkerboard parallelization + L1 A* for single-tile nets.
  bool capacity_parallel_single_tile = true;
  // Keep CUGR obstacle deduction for verbose capacity comparison.
  bool compare_cugr_capacity = false;
  // Resource sharing early stopping (primal-dual convergence).
  bool early_stop = false;
  int min_phases = 25;
  double stop_max_load = 1.0;
  double stop_call_ratio = 1.0;
  double stop_load_tol = 1e-3;
  int stop_patience = 5;
  // Guess-and-adapt for the objective bound (Sec. 2.1).
  bool adapt_objective = false;
  // Oracle on the whole grid graph instead of the expanded net bbox.
  bool full_graph = false;
  // Run CUGR maze rip-up and reroute on nets still on overflowed edges.
  bool maze_cleanup = true;
  // Require BonnRoute for all tree construction, including incremental calls.
  bool native_only = false;
  // Sec. 2.2: the oracle's Dijkstra uses goal orientation (A*) with a
  // consistent lower bound: l1 distance times the cheapest edge and via
  // costs, and ALT bounds from `landmarks` landmarks [Goldberg and
  // Harrelson 2005] recomputed every `landmark_refresh` phases.
  int goal_orientation = 1;
  // Tighten the high-fanout A* bound using one box per target terminal.
  bool goal_target_boxes = false;
  int landmarks = 0;
  int landmark_refresh = 25;
  // Debug: rerun every oracle without goal orientation and compare the
  // connection costs (reported as "goal check").
  bool goal_check = false;
  // Sec. 2.3/5.1: threads route nets concurrently and update the shared
  // prices as they go (volatility-tolerant block solver, Mueller et al.
  // 2011), without frozen batches or a barrier per batch; one barrier per
  // phase. Results then depend on thread timing. 0 = deterministic
  // frozen-price batches.
  bool concurrent_prices = false;
  // Variant: CUGR gcells of gcell_scale x the default tile (Sec. 2.1 sizes
  // tiles for 50-100 minimum-width wires per layer; OpenROAD's default
  // tile holds about 10 tracks). When fine_guides is true (or coarse_scale > 1
  // is set), BonnRoute runs on coarse gcells while guides and dbGCellGrid are
  // projected onto the standard fine tile grid so DR keeps fast tile sizes.
  int gcell_scale = 1;
  bool fine_guides = false;
  // Incremental BonnRoute GR (persistent dual prices on global_route
  // -end_incremental).
  bool incremental_bonnroute = true;
  int incremental_phases = 15;
  // Sec. 2.1: extra space s(n, e) >= 0 per used wire edge, in tracks on the
  // grid {0, extra_space_step, ..., extra_space_max}, with the resources
  // power and yield loss whose use decreases with s (Fig. 1). Their bounds
  // are power_target / yield_target times the congestion-free value without
  // extra space (<= 0 disables the resource) and grow when a resource
  // proves the bottleneck (resource_adapt). coupling_fraction is the share
  // of the layer's edge (sidewall) capacitance that couples to the
  // neighbor wires at minimum spacing.
  bool extra_space = false;
  double extra_space_step = 0.5;
  double extra_space_max = 2.0;
  double power_target = 1.0;
  double yield_target = 1.0;
  double coupling_fraction = 0.5;
  bool resource_adapt = true;
  // Timing-driven extra space (Held et al., TCAD 2018): a criticality-weighted
  // wire-capacitance resource that allocates GR extra space preferentially to
  // timing-critical nets (and clock nets when timing_clock_weight > 0).
  bool timing_extra_space = false;
  double timing_target = 1.0;
  double timing_critical_share = 0.10;
  double timing_slack_margin_ps = 0.0;
  double timing_weight_exponent = 2.0;
  double timing_clock_weight = 1.0;
  // Export per-net timing attributes (kTimingProperty) to ODB for DR.
  bool timing_export = false;
  bool verbose = true;
  // Algorithm profile: 0 = 2013-improved (default), 1 = 2013-reimpl,
  // 2 = 2021 (same GR as 2013-reimpl).
  int profile = 0;

  // Returns false if the name is unknown.
  bool set(const std::string& name, double value);
  void applyProfile(int which);
  const char* profileName() const;
};

// Persistent dual prices retained across incremental BonnRoute GR calls.
struct BonnRouteDualState
{
  int x_size = 0;
  int y_size = 0;
  int num_layers = 0;
  int min_layer = 0;
  double epsilon = 1.0;
  int phases_done = 0;
  std::vector<double> log_price;
  double log_objective_price = 0.0;
  double objective_bound = 1.0;
  double shift = 0.0;
  bool valid = false;
};

class BonnRouteGlobal
{
 public:
  BonnRouteGlobal(GridGraph* grid_graph,
                  std::vector<GRNet*> nets,
                  const BonnRouteParams& params,
                  utl::Logger* logger);
  ~BonnRouteGlobal();

  // Optional per-net timing capacitance weights (parallel to `nets`);
  // if unset when timing_extra_space is enabled, derived from GRNet slacks.
  void setNetTimingWeights(std::vector<double> weights)
  {
    timing_weights_ = std::move(weights);
  }
  // Routes every net; on return each net has a routing tree whose usage is
  // committed to the grid graph.
  void run();
  // Routes the supplied subset of dirty/relocated nets incrementally using
  // warm-started dual prices and live grid-graph headroom, updating dual_state.
  void runIncremental(BonnRouteDualState& dual_state);
  // Export dual prices after a full run for subsequent incremental calls.
  BonnRouteDualState exportDualState() const;
  int phasesDone() const { return phases_done_; }
  // CUGR's capacities (GridGraph::edgeFlatIndex order) before capacity
  // model 1 replaced them; empty for capacity model 0.
  const std::vector<double>& cugrCapacity() const { return cugr_capacity_; }
  // Extra space of the committed trees after trimming to the capacity left
  // by all wires; one entry per net with some extra space.
  struct NetSpace
  {
    GRNet* net = nullptr;
    std::shared_ptr<GRTreeNode> tree;  // the tree the space belongs to
    std::vector<bonnroute::ExtraSpaceEdge> edges;
  };
  const std::vector<NetSpace>& extraSpace() const { return extra_space_; }

 private:
  friend class BonnRouteTestPeer;
  // A pin is the set V_p of grid vertices of its shapes (Sec. 2.1); the
  // oracle may connect it at any of them (zero-cost clique K(V_p)).
  struct Terminal
  {
    std::vector<std::array<int, 3>> cells;  // (layer, x, y)
    int pin_index = -1;
  };
  struct NodeRec
  {
    int16_t layer;
    int16_t x;
    int16_t y;
    int32_t parent;  // index into the node list, -1 for the root
    // GRNet pin index if the edge from the parent is a pin link, else -1.
    int32_t pin = -1;
  };
  struct Candidate
  {
    std::vector<NodeRec> nodes;                      // preorder
    std::vector<std::pair<uint32_t, double>> usage;  // resource -> demand
    double objective = 0.0;
    uint64_t hash = 0;
    int count = 0;
    // Extra space s > 0 per wire edge resource (Sec. 2.1), sorted.
    std::vector<std::pair<uint32_t, float>> space;
    // Representative cell of each terminal (same order as
    // NetState::terminals): a cell of the pin in the tree, preferring one
    // with a wire or via.
    std::vector<std::array<int16_t, 3>> pin_cells;
  };
  // Canonical form of an oracle tree: its unit edges as (lower vertex,
  // higher vertex, pin + 1) in edgeIndex() numbering, sorted, one entry per
  // vertex pair with the smallest pin (a wire or via sorts before a pin
  // link). buildCandidate reads exactly this set besides the net, so a tree
  // with a known key builds the candidate stored under it.
  struct TreeKey
  {
    uint64_t hash = 0;
    std::vector<std::array<uint32_t, 3>> edges;
    // The candidate index insertCandidate returned for this tree, and the
    // tree's own objective (equal usage does not imply equal objective).
    int candidate = -1;
    double objective = 0.0;
  };
  struct NetState
  {
    GRNet* net = nullptr;
    std::vector<Terminal> terminals;
    BoxT region;
    std::vector<Candidate> candidates;
    // Every tree the oracle returned during resource sharing, with the
    // candidate it maps to (written only when the net's result is applied).
    std::vector<TreeKey> tree_keys;
    int last = -1;
    double last_log_cost = 0.0;      // log of the oracle value (absolute prices)
    double last_linear_limit = 0.0;  // exp(last_log_cost + log_tol - shift_)
    int chosen = -1;
    bool trivial = false;
    // Single-cell net: the pin stack at `trivial_point`.
    PointT trivial_point;
    int trivial_low = 0;
    int trivial_top = 0;
    // Congestion-free objective of the phase-0 oracle and its ln; together
    // with the objective price it bounds opt_n(y) from below (reuse
    // certificate, see resourceSharing()).
    double base_objective = 0.0;
    double log_base_objective = -1e300;
    // Critical-path capacitance weight for timing_extra_space (>= 0).
    double timing_weight = 0.0;
    int oracle_failures = 0;
  };
  // Destructive interference size of the x86-64/AArch64 targets we build for.
  static constexpr std::size_t kCacheLine = 64;
  // Stage and phase timing of the reports (wall clock).
  using SteadyClock = std::chrono::steady_clock;
  static double secondsBetween(const SteadyClock::time_point from,
                               const SteadyClock::time_point to)
  {
    return std::chrono::duration<double>(to - from).count();
  }
  // Cost and path signature of one Algorithm 1 connection (goal_check).
  struct Segment
  {
    double cost = 0.0;
    uint64_t path = 0;
  };
  struct GoalEntry
  {
    double key;  // dist + h
    double dist;
    int32_t node;      // region vertex * 3 + via state
    uint32_t version;  // target set the key's h was computed for
    // Cell of the node: a pop needs no index decode.
    int16_t layer;
    int16_t x;
    int16_t y;
  };
  struct GoalTarget
  {
    int16_t l;
    int16_t pad;
    int32_t x;
    int32_t y;
  };
  struct GoalBox
  {
    int16_t ll;
    int16_t hl;
    int32_t lx;
    int32_t hx;
    int32_t ly;
    int32_t hy;
  };
  // Lower bound h of one oracle call (see goalBound()).
  struct GoalContext
  {
    // Full cost per unit of |dx|, |dy| and per via; objective part alone.
    double cx = 0.0;
    double cy = 0.0;
    double cv = 0.0;
    double ox = 0.0;
    double oy = 0.0;
    double ov = 0.0;
    const uint8_t* via_steps = nullptr;  // [mask][from][to]
    std::vector<GoalTarget> targets;
    std::vector<GoalBox> target_boxes;
    bool exact = true;
    bool use_boxes = false;
    int lx = 0;
    int hx = 0;
    int ly = 0;
    int hy = 0;
    int ll = 0;
    int hl = 0;
    // ALT: landmark distances of the targets per landmark, as an interval.
    const float* alt = nullptr;
    double alt_scale = 0.0;
    std::vector<float> alt_lo;
    std::vector<float> alt_hi;
    uint32_t version = 0;
  };
  // Per-thread Dijkstra state over the search region, reset by epoch stamps.
  // Each thread's instance is cache-line aligned: the heap's end pointer is
  // written on every push and pop, and must not share a line with another
  // thread's vector headers (std::vector<Scratch> stores them contiguously).
  struct alignas(kCacheLine) Scratch
  {
    std::vector<double> dist;
    std::vector<int32_t> parent;
    std::vector<uint32_t> stamp;
    std::vector<uint32_t> tree_stamp;
    std::vector<uint32_t> term_stamp;
    std::vector<int32_t> term;
    std::vector<std::pair<double, int64_t>> heap;
    std::vector<GoalEntry> goal_heap;
    GoalContext goal;
    // Reusable per-oracle-call buffers (avoids malloc/free per call).
    std::vector<int32_t> pin_head;
    std::vector<int32_t> pin_tail;
    std::vector<int32_t> pin_term;
    std::vector<int32_t> pin_next;
    std::vector<char> connected;
    std::vector<std::array<int64_t, 2>> edges;
    std::vector<int> edge_pins;
    std::vector<int64_t> pending;
    std::vector<int64_t> added;
    // Project the parent chain onto a simple path and attach it to the tree.
    void attachPath(int64_t node);
    uint32_t epoch = 0;
    int64_t pops = 0;
    int64_t settled = 0;
    // Wall seconds spent in buildCandidate by this thread.
    double build_seconds = 0.0;
    // buildCandidate's forest: tree vertices sorted by edgeIndex() key, and
    // per vertex its links (CSR), forest degree and state.
    struct TreeVertex
    {
      uint32_t key;
      int16_t layer;
      int16_t x;
      int16_t y;
    };
    struct TreeLink
    {
      int32_t neighbor;  // vertex id
      int32_t pin;       // GRNet pin of a pin link, -1 for a wire or via
    };
    std::vector<TreeVertex> tree_vertices;
    std::vector<std::array<uint32_t, 3>> tree_edges;  // calls without a key
    std::vector<std::array<int32_t, 2>> edge_ends;
    std::vector<int32_t> link_begin;
    std::vector<int32_t> link_fill;
    std::vector<TreeLink> links;
    std::vector<int32_t> degree;
    std::vector<uint8_t> alive;
    std::vector<uint8_t> visited;
    std::vector<uint8_t> pinned;
    std::vector<int32_t> cell_begin;   // per terminal, into cell_vertex
    std::vector<int32_t> cell_vertex;  // vertex of each terminal cell, or -1
    std::vector<int32_t> terminal_begin;
    std::vector<int32_t> terminal_ids;
    std::vector<int32_t> present;
    std::vector<int32_t> leaves;
    std::vector<int32_t> representative;
    std::vector<std::pair<int32_t, int32_t>> dfs_stack;
    // Reusable scratch buffers for computeCandidateDemand().
    std::vector<std::array<int, 3>> usage_wires;
    std::vector<std::array<int, 4>> usage_spans;
    std::vector<std::pair<uint32_t, double>> usage_buf;

    // n vertices; dist / parent / stamp are per (vertex, via state) node.
    void prepare(const size_t n)
    {
      if (tree_stamp.size() < n) {
        dist.resize(3 * n);
        parent.resize(3 * n);
        stamp.resize(3 * n, 0);
        tree_stamp.resize(n, 0);
        term_stamp.resize(n, 0);
        term.resize(n);
      }
      if (++epoch == 0) {
        std::ranges::fill(stamp, 0);
        std::ranges::fill(tree_stamp, 0);
        std::ranges::fill(term_stamp, 0);
        epoch = 1;
      }
      heap.clear();
      goal_heap.clear();
    }
  };
  struct OracleResult
  {
    bool ok = false;
    // >= 0: the tree has a known key; the candidate is state.candidates[known]
    // and `candidate` holds only the tree's objective.
    int known = -1;
    // The call computed `key` (resource sharing without extra space).
    bool keyed = false;
    // Key of a new tree (keyed oracle calls only), to be stored with the
    // candidate index once the result is applied.
    TreeKey key;
    Candidate candidate;
    double log_cost = 0.0;
    double search_cost = 0.0;  // Dijkstra length of the last connection
    double exact_cost = 0.0;
    bool checked = false;
    bool mismatch = false;
  };

  void prepareNets();
  // Sec. 2.1 extra space: per-layer models, bounds and the edge cost.
  void initSpaceModels();
  bool netUsesSpace(const NetState& state) const;
  // Cost of the extra space part of wire edge (layer, x, y) at the current
  // prices: min over s of (space, power, yield, timing) minus nothing that
  // the plain wire cost already holds; `space` receives the minimizer.
  double spaceCost(int layer,
                   int x,
                   int y,
                   double timing_weight,
                   double* space) const;
  // Visits every wire unit edge (layer, lower cell x, y) of a candidate.
  template <typename F>
  void forEachWireEdge(const Candidate& candidate, F&& fn) const;
  // Power and yield of a candidate's wires with no extra space.
  void zeroSpaceResources(const Candidate& candidate,
                          double& power,
                          double& yield) const;
  // Guess-and-adapt of the power / yield bounds (Sec. 2.1).
  void adaptResourceBounds(int done);
  // Guess-and-adapt of the objective bound (Sec. 2.1).
  void adaptObjectiveBound(int done, double initial_log_objective);
  // Compute candidate resource demand directly from candidate.nodes without
  // allocating a temporary GRTreeNode hierarchy.
  void computeCandidateDemand(
      const NetState& state,
      const Candidate& candidate,
      Scratch& scratch,
      std::vector<std::pair<uint32_t, double>>& usage) const;
  // Early stopping check for resource sharing.
  bool checkEarlyStop(int done,
                      int64_t phase_calls,
                      int num_nets,
                      double lambda_max,
                      double& best_lambda_max,
                      int& plateau_phases,
                      const char*& reason) const;
  void trimAndExportSpace();
  // ", power load .., yield load .." for the phase reports.
  std::string resourceLoads(int done) const;
  double edgeLength(int layer, int x, int y) const;
  // Path composition Steiner tree (Algorithm 1) under the current prices.
  OracleResult oracle(const NetState& state,
                      Scratch& scratch,
                      bool objective_only,
                      bool whole_grid,
                      std::vector<Segment>* segments = nullptr) const;
  template <bool kGoal>
  OracleResult oracleImpl(const NetState& state,
                          Scratch& scratch,
                          bool objective_only,
                          bool whole_grid,
                          std::vector<Segment>* segments) const;
  void initGoal(GoalContext& goal,
                const NetState& state,
                bool objective_only,
                int x0,
                int y0,
                int x1,
                int y1,
                int num_layers) const;
  void setGoalTargets(GoalContext& goal,
                      const NetState& state,
                      const std::vector<char>& connected,
                      int num_layers) const;
  double goalBound(const GoalContext& goal, int l, int x, int y) const;
  // Phase-start lower bounds: cheapest wire price per direction and the
  // landmark distances of the congestion part of the costs.
  void updateGoalBounds(bool landmarks);
  void landmarkDijkstra(int64_t source, std::vector<double>& dist) const;
  double viaPriceBound(int l, int x, int y) const;
  void buildViaSteps();
  // Debug comparison of a goal-oriented oracle call with plain Dijkstra.
  void checkGoal(const NetState& state,
                 Scratch& reference,
                 bool objective_only,
                 bool whole_grid,
                 bool ok,
                 const std::vector<Segment>& segments);
  // tree_edges holds vertex pairs; edge_pins[i] is the GRNet pin index of
  // pair i if it is a pin-clique edge, else -1.
  // Without need_usage (the congestion-free pilot reads only the tree and
  // its objective) the demand list and hash stay empty.
  // tree_edges is the canonical edge list (TreeKey::edges);
  // scratch.tree_vertices holds the cells of its vertices, sorted by key.
  bool buildCandidate(const NetState& state,
                      const std::vector<std::array<uint32_t, 3>>& tree_edges,
                      Scratch& scratch,
                      bool need_usage,
                      Candidate& candidate) const;
  // Congestion-free oracle pass: objective bound and reuse certificate;
  // with stack_counts, the via stacks through each (layer, x, y).
  void pilot(std::vector<double>* stack_counts);
  void estimateCapacities();
  void applyCapacities(const std::vector<double>& capacities);
  void reportCapacities() const;
  double padCost(int layer, int x, int y, double pad, const GRNet* net) const;
  double padCostFactor(int layer,
                       int x,
                       int y,
                       double pad,
                       double factor) const;
  // The pad lengths a via move puts on layer L: the lower pad of a via
  // from L, the upper pad of a via from L - 1, and the column increments
  // when the column entered L from below / from above.
  enum class PadKind : uint8_t
  {
    kLower = 0,
    kUpper = 1,
    kColumnFromBelow = 2,
    kColumnFromAbove = 3
  };
  static constexpr int kPadKinds = 4;
  // pad / flank sum of that pad at (x, y) on L, 0 where no demand arises.
  double padQuotient(int layer, PadKind kind, int x, int y) const;
  // padCostFactor with the quotient taken from padQuotient().
  double padCostQuotient(int layer,
                         int x,
                         int y,
                         double quotient,
                         double factor) const;
  std::shared_ptr<GRTreeNode> buildTree(const Candidate& candidate) const;
  // Price of a candidate: objective weight * objective + prices * usage.
  double linearCost(
      double objective,
      const std::vector<std::pair<uint32_t, double>>& usage) const;
  double logCost(const Candidate& candidate) const;
  double linearCost(const Candidate& candidate) const;
  // The usage of an oracle result: its own or that of the known candidate.
  const std::vector<std::pair<uint32_t, double>>& resultUsage(
      const NetState& state,
      const OracleResult& result) const;
  // Stores the result of a successful oracle call; returns the candidate.
  int storeResult(NetState& state, OracleResult&& result);
  // Adds the candidate's usage to the log prices; the weights of the touched
  // resources are refreshed once per batch by refreshWeights().
  void applyPrices(const Candidate& candidate);
  void refreshWeights();
  // Concurrent variant: atomic log-price adds and monotone weight stores.
  void applyPricesConcurrent(const Candidate& candidate);
  // Price reads that tolerate concurrent updates (plain loads on x86).
  double price(const uint32_t r) const
  {
    double out;
    __atomic_load(&weight_[r], &out, __ATOMIC_RELAXED);
    return out;
  }
  // During marginal overflow repair the price array holds free capacity
  // with this net removed. Via pads can consume far less than one track.
  double demandCost(uint32_t resource, double use) const
  {
    const double value = price(resource);
    return marginal_penalty_ > 0.0
               ? marginal_penalty_ * std::max(0.0, use - value)
               : value * use;
  }
  double marginal_penalty_ = 0.0;
  double objectiveWeight() const
  {
    double out;
    __atomic_load(&objective_weight_, &out, __ATOMIC_RELAXED);
    return out;
  }
  void resourceSharingConcurrent(double log_tolerance,
                                 double initial_log_objective);
  // Largest fractional edge load so far: max ln y_r / (epsilon * phases).
  double maxEdgeLoad(int done) const;
  void renormalize();
  int insertCandidate(NetState& state, Candidate&& candidate);
  void resourceSharing();
  void roundAndRepair();
  void repairOverflow(std::vector<double>& demand);
  void exchangeOverflow(std::vector<double>& demand,
                        Scratch& scratch,
                        int passes);
  void commit();

  // Resource indexing over the CUGR wire edges.
  uint32_t edgeIndex(int layer, int x, int y) const
  {
    return (static_cast<uint32_t>(layer) * x_size_ + x) * y_size_ + y;
  }
  double wireObjective(int layer, int x, int y) const;
  double wireCost(int layer, int x, int y, double factor) const;

  GridGraph* grid_graph_;
  std::vector<GRNet*> nets_;
  BonnRouteParams params_;
  utl::Logger* logger_;

  int x_size_ = 0;
  int y_size_ = 0;
  int num_layers_ = 0;
  double m2_pitch_ = 1.0;

  std::vector<double> capacity_;           // capacity minus background demand
  std::vector<double> norm_capacity_;      // max(capacity_, min_capacity)
  std::vector<double> log_price_;          // ln y_r (absolute)
  std::vector<double> initial_log_price_;  // non-empty in incremental mode
  std::vector<double> weight_;             // exp(ln y_r - shift_) / norm_cap
  double objective_bound_ = 1.0;
  double shift_ = 0.0;
  double renorm_log_tolerance_ = 0.0;
  // Separate high-contention atomic/concurrent price scalars onto distinct
  // cache lines to avoid 32-64 core false sharing in concurrent_prices mode.
  alignas(64) double log_objective_price_ = 0.0;
  alignas(64) double objective_weight_ = 0.0;  // exp(ln y_obj - shift_) / bound
  alignas(64) double max_log_price_ = 0.0;
  // Per-layer via pad lengths of a single via starting at layer l
  // (lower pad on l, upper pad on l + 1).
  std::vector<double> via_pad_lower_;
  std::vector<double> via_pad_upper_;
  // Static grid geometry of the cost functions, per layer: preferred
  // direction, wire objective per edge index, and the flank edges a via pad
  // at index c spreads over (lengths of edges c - 1 and c, and their sum).
  struct PadFlank
  {
    int sum = 0;
    bool lower = false;
    bool higher = false;
  };
  std::vector<int> layer_direction_;
  std::array<std::vector<double>, 2> wire_objective_;  // [direction][index]
  std::array<std::vector<double>, 2> edge_length_;     // DBU, [dir][index]
  std::vector<std::vector<PadFlank>> pad_flank_;       // [layer][index]
  std::vector<std::vector<double>> pad_quotient_;      // [layer][index * kinds]
  // Resources whose log price changed in the current batch.
  std::vector<uint32_t> touched_;
  std::vector<uint32_t> touched_stamp_;
  uint32_t touched_epoch_ = 0;
  bool via_demand_ = true;
  // Layers below this hold no routing capacity (pin layers): not priced.
  int min_layer_ = 0;

  std::vector<NetState> states_;
  // Extra space (Sec. 2.1 + Held et al. TCAD 2018): resources num_edges_
  // (power), num_edges_ + 1 (yield), and num_edges_ + 2 (timing-weighted
  // capacitance) follow the edge resources.
  uint32_t num_edges_ = 0;
  uint32_t power_resource_ = 0;
  uint32_t yield_resource_ = 0;
  uint32_t timing_resource_ = 0;
  bool use_space_ = false;
  bool use_power_ = false;
  bool use_yield_ = false;
  bool use_timing_ = false;
  bonnroute::SpaceGrid space_grid_;
  std::vector<bonnroute::SpaceLayerModel> space_model_;  // per layer
  std::vector<double> timing_weights_;  // optional per-net input weights
  std::vector<double> base_power_;  // per net order index, congestion-free
  std::vector<double> base_yield_;
  std::vector<double> base_timing_;
  int bound_adaptations_ = 0;
  std::vector<NetSpace> extra_space_;
  std::unique_ptr<bonnroute::CapacityEstimator> estimator_;
  std::vector<double> cugr_capacity_;
  double estimate_time_ = 0.0;
  double base_objective_ = 0.0;
  std::vector<int> order_;  // nets taking part in resource sharing

  // Goal orientation (Sec. 2.2).
  std::vector<uint8_t> via_steps_;              // [lo][hi][mask][from][to]
  std::vector<double> ndr_min_;                 // per layer, over the nets
  std::array<double, 2> min_weight_{0.0, 0.0};  // per direction
  std::vector<int64_t> landmark_vertices_;
  std::vector<float> landmark_dist_;  // vertex * landmarks + k
  double landmark_shift_ = 0.0;
  bool landmarks_valid_ = false;
  int landmark_updates_ = 0;
  double landmark_time_ = 0.0;
  // Wall seconds of the pilot's oracle calls spent in buildCandidate, summed
  // over the threads.
  double pilot_build_time_ = 0.0;
  int64_t search_pops_ = 0;
  int64_t search_settled_ = 0;
  std::atomic<int64_t> goal_checked_{0};
  std::atomic<int64_t> goal_segments_{0};
  std::atomic<int64_t> goal_ties_{0};
  std::atomic<int64_t> goal_mismatches_{0};

  // Statistics.
  int phases_done_ = 0;
  int64_t oracle_calls_ = 0;
  int64_t reuses_ = 0;
  int64_t cost_checks_ = 0;
  int64_t cost_mismatches_ = 0;
  bool incremental_mode_ = false;
  bool detailed_timing_ = false;
};

}  // namespace grt
