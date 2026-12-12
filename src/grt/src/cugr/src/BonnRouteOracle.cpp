// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "BonnRoute.h"

#include <omp.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "GRNet.h"
#include "GRTree.h"
#include "GridGraph.h"
#include "Layers.h"
#include "geo.h"
#include "utl/Logger.h"
#include "utl/timer.h"

namespace grt {

using utl::GRT;

double BonnRouteGlobal::wireObjective(const int layer,
                                      const int x,
                                      const int y) const
{
  const int direction = layer_direction_[layer];
  return wire_objective_[direction][direction == MetalLayer::H ? x : y];
}

double BonnRouteGlobal::wireCost(const int layer,
                                 const int x,
                                 const int y,
                                 const double factor) const
{
  return objectiveWeight() * wireObjective(layer, x, y)
         + demandCost(edgeIndex(layer, x, y), factor);
}

double BonnRouteGlobal::padCost(const int layer,
                                const int x,
                                const int y,
                                const double pad,
                                const GRNet* net) const
{
  return padCostFactor(layer, x, y, pad, net->getNdrCost(layer));
}

double BonnRouteGlobal::padCostFactor(const int layer,
                                      const int x,
                                      const int y,
                                      const double pad,
                                      const double factor) const
{
  if (!via_demand_ || pad <= 0.0) {
    return 0.0;
  }
  const int direction = layer_direction_[layer];
  const PadFlank& flank = pad_flank_[layer][direction == MetalLayer::H ? x : y];
  if (flank.sum == 0) {
    return 0.0;
  }
  const double demand = pad / flank.sum * factor;
  double cost = 0.0;
  if (flank.lower) {
    const int lx = direction == MetalLayer::H ? x - 1 : x;
    const int ly = direction == MetalLayer::H ? y : y - 1;
    cost += price(edgeIndex(layer, lx, ly)) * demand;
  }
  if (flank.higher) {
    cost += price(edgeIndex(layer, x, y)) * demand;
  }
  return cost;
}

double BonnRouteGlobal::padQuotient(const int layer,
                                    const PadKind kind,
                                    const int x,
                                    const int y) const
{
  const int direction = layer_direction_[layer];
  const int c = direction == MetalLayer::H ? x : y;
  return pad_quotient_[layer][c * kPadKinds + static_cast<int>(kind)];
}

double BonnRouteGlobal::padCostQuotient(const int layer,
                                        const int x,
                                        const int y,
                                        const double quotient,
                                        const double factor) const
{
  if (quotient == 0.0) {
    return 0.0;
  }
  const int direction = layer_direction_[layer];
  const PadFlank& flank = pad_flank_[layer][direction == MetalLayer::H ? x : y];
  const double demand = quotient * factor;
  double cost = 0.0;
  if (flank.lower) {
    const int lx = direction == MetalLayer::H ? x - 1 : x;
    const int ly = direction == MetalLayer::H ? y : y - 1;
    cost += demandCost(edgeIndex(layer, lx, ly), demand);
  }
  if (flank.higher) {
    cost += demandCost(edgeIndex(layer, x, y), demand);
  }
  return cost;
}

void BonnRouteGlobal::Scratch::attachPath(int64_t node)
{
  // Do not mark vertices until reaching the existing tree. The parent
  // chain can revisit a vertex in a different via state; stopping there
  // would discard the part that connects this branch to the tree.
  added.clear();
  while (tree_stamp[node / 3] != epoch) {
    added.push_back(node / 3);
    node = parent[node];
  }
  // Erase cycles in the projected path. Only its surviving vertices
  // become sources for the next connection.
  size_t kept = 0;
  for (const auto vertex : added) {
    if (tree_stamp[vertex] == epoch) {
      while (added[kept - 1] != vertex) {
        tree_stamp[added[--kept]] = 0;
      }
    } else {
      tree_stamp[vertex] = epoch;
      added[kept++] = vertex;
    }
  }
  added.resize(kept);
  for (size_t i = 0; i < kept; ++i) {
    edges.push_back({added[i], i + 1 < kept ? added[i + 1] : node / 3});
    edge_pins.push_back(-1);
  }
}

// Algorithm 1 under the current prices. Search states are (vertex, how a
// via column was entered) so that a stacked via is charged its column pad
// max(upper, lower) on intermediate layers, as GridGraph commits it.
BonnRouteGlobal::OracleResult BonnRouteGlobal::oracle(
    const NetState& state,
    Scratch& scratch,
    const bool objective_only,
    const bool whole_grid,
    std::vector<Segment>* segments) const
{
  if (params_.goal_orientation != 0) {
    return oracleImpl<true>(
        state, scratch, objective_only, whole_grid, segments);
  }
  return oracleImpl<false>(
      state, scratch, objective_only, whole_grid, segments);
}

namespace {

template <typename T, typename Comp>
inline void heap4Push(std::vector<T>& heap, const T& val, Comp&& comp)
{
  size_t i = heap.size();
  heap.push_back(val);
  T* data = heap.data();
  while (i > 0) {
    const size_t p = (i - 1) >> 2;
    if (!comp(data[p], val)) {
      break;
    }
    data[i] = data[p];
    i = p;
  }
  data[i] = val;
}

template <typename T, typename Comp>
inline size_t heap4SiftDown(std::vector<T>& heap,
                            size_t i,
                            const T& val,
                            Comp&& comp)
{
  const size_t n = heap.size();
  T* data = heap.data();
  while (true) {
    const size_t c = (i << 2) + 1;
    if (c >= n) {
      break;
    }
    size_t best = c;
    const size_t end = std::min(n, c + 4);
    for (size_t k = c + 1; k < end; ++k) {
      if (comp(data[best], data[k])) {
        best = k;
      }
    }
    if (!comp(val, data[best])) {
      break;
    }
    data[i] = data[best];
    i = best;
  }
  data[i] = val;
  return i;
}

template <typename T, typename Comp>
inline T heap4Pop(std::vector<T>& heap, Comp&& comp)
{
  T top = heap.front();
  const T last = heap.back();
  heap.pop_back();
  if (!heap.empty()) {
    heap4SiftDown(heap, 0, last, comp);
  }
  return top;
}

}  // namespace

// kGoal = Sec. 2.2's goal orientation: the same search with the heap keyed
// by dist + h, h a consistent lower bound of the remaining distance to the
// unconnected terminals (goalBound()). Without it the search is plain
// Dijkstra keyed by dist.
template <bool kGoal>
BonnRouteGlobal::OracleResult BonnRouteGlobal::oracleImpl(
    const NetState& state,
    Scratch& scratch,
    const bool objective_only,
    const bool whole_grid,
    std::vector<Segment>* segments) const
{
  OracleResult result;
  const GRNet* net = state.net;
  const BoxT region = (whole_grid || params_.full_graph)
                          ? BoxT(0, 0, x_size_ - 1, y_size_ - 1)
                          : state.region;
  const int x0 = region.lx();
  const int y0 = region.ly();
  const int x1 = region.hx();
  const int y1 = region.hy();
  const int width = x1 - x0 + 1;
  const int height = y1 - y0 + 1;
  const LayerRange& range = net->getLayerRange();
  const int num_layers = std::min(range.max_layer, num_layers_ - 1) + 1;
  const int64_t plane = static_cast<int64_t>(width) * height;
  const size_t n = static_cast<size_t>(plane) * num_layers;
  scratch.prepare(n);
  auto index = [&](int l, int x, int y) -> int64_t {
    return l * plane + static_cast<int64_t>(x - x0) * height + (y - y0);
  };
  auto greater = [](const std::pair<double, int64_t>& a,
                    const std::pair<double, int64_t>& b) { return a > b; };
  // Goal orientation: heap entries carry dist + h, the target-set version
  // their h was computed for, and the node's cell (no decode on a pop).
  GoalContext& goal = scratch.goal;
  if constexpr (kGoal) {
    initGoal(goal, state, objective_only, x0, y0, x1, y1, num_layers);
  }
  [[maybe_unused]] auto goal_greater
      = [](const GoalEntry& a, const GoalEntry& b) {
          if (a.key != b.key) {
            return a.key > b.key;
          }
          if (a.dist != b.dist) {
            return a.dist < b.dist;  // deeper first among equal keys
          }
          return a.node > b.node;
        };
  auto vertex_of = [&](int64_t v) {
    const int l = static_cast<int>(v / plane);
    const int64_t rem = v % plane;
    return std::array<int, 3>{l,
                              x0 + static_cast<int>(rem / height),
                              y0 + static_cast<int>(rem % height)};
  };
  // (l, x, y) is the cell of `node`; callers know it from the move.
  auto push = [&](double d, int64_t node, int l, int x, int y) {
    if constexpr (kGoal) {
      heap4Push(scratch.goal_heap,
                GoalEntry{d + goalBound(goal, l, x, y),
                          d,
                          static_cast<int32_t>(node),
                          goal.version,
                          static_cast<int16_t>(l),
                          static_cast<int16_t>(x),
                          static_cast<int16_t>(y)},
                goal_greater);
    } else {
      heap4Push(scratch.heap, std::make_pair(d, node), greater);
    }
  };
  auto relax = [&](int64_t from, int64_t to, double d, int l, int x, int y) {
    if (scratch.stamp[to] != scratch.epoch || d < scratch.dist[to]) {
      scratch.stamp[to] = scratch.epoch;
      scratch.dist[to] = d;
      scratch.parent[to] = static_cast<int32_t>(from);
      push(d, to, l, x, y);
    }
  };

  const int num_terminals = static_cast<int>(state.terminals.size());
  auto& pin_head = scratch.pin_head;
  auto& pin_tail = scratch.pin_tail;
  auto& pin_term = scratch.pin_term;
  auto& pin_next = scratch.pin_next;
  pin_head.clear();
  pin_tail.clear();
  pin_term.clear();
  pin_next.clear();
  for (int t = 0; t < num_terminals; t++) {
    for (const auto& c : state.terminals[t].cells) {
      if (c[0] >= num_layers) {
        continue;
      }
      const int64_t v = index(c[0], c[1], c[2]);
      if (scratch.term_stamp[v] != scratch.epoch) {
        scratch.term_stamp[v] = scratch.epoch;
        scratch.term[v] = static_cast<int32_t>(pin_head.size());
        pin_head.push_back(-1);
        pin_tail.push_back(-1);
      }
      const int32_t slot = scratch.term[v];
      const int32_t idx = static_cast<int32_t>(pin_term.size());
      pin_term.push_back(t);
      pin_next.push_back(-1);
      if (pin_head[slot] < 0) {
        pin_head[slot] = idx;
      } else {
        pin_next[pin_tail[slot]] = idx;
      }
      pin_tail[slot] = idx;
    }
  }
  auto& connected = scratch.connected;
  connected.assign(num_terminals, 0);
  int remaining = num_terminals;
  auto& edges = scratch.edges;
  auto& edge_pins = scratch.edge_pins;
  edges.clear();
  edge_pins.clear();
  auto add_source = [&](int64_t v, int l, int x, int y) {
    scratch.tree_stamp[v] = scratch.epoch;
    const int64_t node = v * 3;
    scratch.stamp[node] = scratch.epoch;
    scratch.dist[node] = 0.0;
    scratch.parent[node] = -1;
    push(0.0, node, l, x, y);
  };
  // Sec. 2.2: "To find T*, we can add the edges of the clique K(V_p) for
  // each pin p in n with zero cost, and use an approximation algorithm for
  // the Steiner tree problem in weighted graphs." Algorithm 1 runs in G plus
  // these cliques: once a vertex of V_p joins the tree, every vertex of V_p
  // is reached at no cost and becomes a source. The clique edges are kept as
  // pin links; buildCandidate prunes the ones no branch uses.
  auto& pending = scratch.pending;
  auto connect_at = [&](int64_t first) {
    pending.assign(1, first);
    for (size_t k = 0; k < pending.size(); k++) {
      const int64_t v = pending[k];
      if (scratch.term_stamp[v] != scratch.epoch) {
        continue;
      }
      for (int32_t pi = pin_head[scratch.term[v]]; pi >= 0; pi = pin_next[pi]) {
        const int t = pin_term[pi];
        if (connected[t]) {
          continue;
        }
        connected[t] = 1;
        remaining--;
        for (const auto& c : state.terminals[t].cells) {
          if (c[0] >= num_layers) {
            continue;
          }
          const int64_t w = index(c[0], c[1], c[2]);
          if (scratch.tree_stamp[w] != scratch.epoch) {
            edges.push_back({v, w});
            edge_pins.push_back(state.terminals[t].pin_index);
            add_source(w, c[0], c[1], c[2]);
            pending.push_back(w);
          }
        }
      }
    }
  };
  auto refresh_targets = [&]() {
    if constexpr (kGoal) {
      setGoalTargets(goal, state, connected, num_layers);
    }
  };
  // Algorithm 1, step 1: the component of the first terminal (driver).
  {
    const auto& c = state.terminals[0].cells.front();
    const int64_t root = index(c[0], c[1], c[2]);
    add_source(root, c[0], c[1], c[2]);
    connect_at(root);
    refresh_targets();
  }
  auto heap_empty = [&]() {
    if constexpr (kGoal) {
      return scratch.goal_heap.empty();
    } else {
      return scratch.heap.empty();
    }
  };
  const double obj = objectiveWeight();
  const bool net_extra = netUsesSpace(state);
  const bool extra = net_extra && !objective_only;
  double ndr_costs[32];
  std::vector<double> ndr_costs_vec;
  double* ndr_cost = ndr_costs;
  if (num_layers > 32) {
    ndr_costs_vec.resize(num_layers);
    ndr_cost = ndr_costs_vec.data();
  }
  for (int layer = 0; layer < num_layers; layer++) {
    ndr_cost[layer] = net->getNdrCost(layer);
  }
  double last_connection_cost = 0.0;
  auto& added = scratch.added;
  while (!heap_empty() && remaining > 0) {
    double d;
    int64_t node;
    int l;
    int x;
    int y;
    if constexpr (kGoal) {
      const GoalEntry entry = scratch.goal_heap.front();
      scratch.pops++;
      d = entry.dist;
      node = entry.node;
      if (d > scratch.dist[node]) {
        heap4Pop(scratch.goal_heap, goal_greater);
        continue;
      }
      l = entry.layer;
      x = entry.x;
      y = entry.y;
      if (entry.version != goal.version) {
        // Fewer targets since the push: h can only have grown. Re-key the
        // root in place if it is no longer the minimum (avoids pop + push).
        const double key = d + goalBound(goal, l, x, y);
        if (key > entry.key) {
          GoalEntry rekeyed = entry;
          rekeyed.key = key;
          rekeyed.version = goal.version;
          if (heap4SiftDown(scratch.goal_heap, 0, rekeyed, goal_greater) != 0) {
            continue;
          }
        }
      }
      heap4Pop(scratch.goal_heap, goal_greater);
    } else {
      const auto top = heap4Pop(scratch.heap, greater);
      d = top.first;
      node = top.second;
      scratch.pops++;
      if (d > scratch.dist[node]) {
        continue;
      }
      const auto cell = vertex_of(node / 3);
      l = cell[0];
      x = cell[1];
      y = cell[2];
    }
    scratch.settled++;
    const int64_t u = node / 3;
    const int s = static_cast<int>(node % 3);
    bool has_unconnected_pin = false;
    if (scratch.tree_stamp[u] != scratch.epoch
        && scratch.term_stamp[u] == scratch.epoch) {
      for (int32_t pi = pin_head[scratch.term[u]]; pi >= 0; pi = pin_next[pi]) {
        if (!connected[pin_term[pi]]) {
          has_unconnected_pin = true;
          break;
        }
      }
    }
    if (has_unconnected_pin) {
      // Algorithm 1, step 5: add the path to the tree, then let the pins
      // it reached join with all their vertices.
      last_connection_cost = d;
      scratch.attachPath(node);
      if (segments != nullptr) {
        uint64_t key = 1469598103934665603ULL;
        for (const int64_t v : added) {
          key = (key ^ static_cast<uint64_t>(v)) * 1099511628211ULL;
        }
        segments->push_back({d, key});
      }
      for (const int64_t v : added) {
        const auto [vl, vx, vy] = vertex_of(v);
        add_source(v, vl, vx, vy);
      }
      for (const int64_t v : added) {
        connect_at(v);
      }
      refresh_targets();
      continue;
    }
    if (l >= range.min_layer && l <= range.max_layer) {
      const double factor = ndr_cost[l];
      auto wire = [&](int ex, int ey) {
        if (objective_only) {
          return wireObjective(l, ex, ey);
        }
        double c = wireCost(l, ex, ey, factor);
        if (extra) {
          // Eq. (1): the edge cost with the optimum extra space.
          c += spaceCost(l, ex, ey, state.timing_weight, nullptr);
        }
        return c;
      };
      if (layer_direction_[l] == MetalLayer::H) {
        if (x > x0) {
          relax(node, (u - height) * 3, d + wire(x - 1, y), l, x - 1, y);
        }
        if (x < x1) {
          relax(node, (u + height) * 3, d + wire(x, y), l, x + 1, y);
        }
      } else {
        if (y > y0) {
          relax(node, (u - 1) * 3, d + wire(x, y - 1), l, x, y - 1);
        }
        if (y < y1) {
          relax(node, (u + 1) * 3, d + wire(x, y), l, x, y + 1);
        }
      }
    }
    if (l + 1 < num_layers) {
      double c = params_.via_weight;
      if (!objective_only) {
        // Pad on l: lower pad of this via, or the column increment when the
        // column already came up into l.
        const PadKind kind_l
            = (s == 1 && l > 0) ? PadKind::kColumnFromBelow : PadKind::kLower;
        const double factor_l = ndr_cost[l];
        const double factor_up = ndr_cost[l + 1];
        c = obj * params_.via_weight
            + padCostQuotient(l, x, y, padQuotient(l, kind_l, x, y), factor_l)
            + padCostQuotient(l + 1,
                              x,
                              y,
                              padQuotient(l + 1, PadKind::kUpper, x, y),
                              factor_up);
      }
      relax(node, (u + plane) * 3 + 1, d + c, l + 1, x, y);
    }
    if (l > 0) {
      double c = params_.via_weight;
      if (!objective_only) {
        const PadKind kind_l
            = (s == 2) ? PadKind::kColumnFromAbove : PadKind::kUpper;
        const double factor_l = ndr_cost[l];
        const double factor_down = ndr_cost[l - 1];
        c = obj * params_.via_weight
            + padCostQuotient(l, x, y, padQuotient(l, kind_l, x, y), factor_l)
            + padCostQuotient(l - 1,
                              x,
                              y,
                              padQuotient(l - 1, PadKind::kLower, x, y),
                              factor_down);
      }
      relax(node, (u - plane) * 3 + 2, d + c, l - 1, x, y);
    }
  }
  if (remaining > 0) {
    return result;
  }
  result.search_cost = last_connection_cost;
  // Canonical tree (TreeKey): unit edges in edgeIndex() numbering, and the
  // cells of their ends for buildCandidate.
  const bool keyed = !objective_only && !net_extra;
  std::vector<std::array<uint32_t, 3>>& tree_edges
      = keyed ? result.key.edges : scratch.tree_edges;
  tree_edges.clear();
  scratch.tree_vertices.clear();
  for (size_t i = 0; i < edges.size(); i++) {
    const auto a = vertex_of(edges[i][0]);
    const auto b = vertex_of(edges[i][1]);
    uint32_t ka = edgeIndex(a[0], a[1], a[2]);
    uint32_t kb = edgeIndex(b[0], b[1], b[2]);
    if (ka == kb) {
      continue;
    }
    scratch.tree_vertices.push_back({ka,
                                     static_cast<int16_t>(a[0]),
                                     static_cast<int16_t>(a[1]),
                                     static_cast<int16_t>(a[2])});
    scratch.tree_vertices.push_back({kb,
                                     static_cast<int16_t>(b[0]),
                                     static_cast<int16_t>(b[1]),
                                     static_cast<int16_t>(b[2])});
    if (ka > kb) {
      std::swap(ka, kb);
    }
    tree_edges.push_back({ka, kb, static_cast<uint32_t>(edge_pins[i] + 1)});
  }
  std::ranges::sort(tree_edges);
  // One entry per vertex pair, the smallest pin first (a wire or via before
  // a pin link between the same cells).
  {
    size_t kept = 0;
    for (size_t i = 0; i < tree_edges.size(); i++) {
      if (kept > 0 && tree_edges[kept - 1][0] == tree_edges[i][0]
          && tree_edges[kept - 1][1] == tree_edges[i][1]) {
        continue;
      }
      tree_edges[kept++] = tree_edges[i];
    }
    tree_edges.resize(kept);
  }
  // A tree the net's oracle returned before maps to the stored candidate;
  // buildCandidate would rebuild it unchanged. With extra space the demand
  // depends on the prices, so those calls always build.
  if (keyed) {
    result.keyed = true;
    uint64_t hash = 1469598103934665603ULL;
    for (const auto& e : tree_edges) {
      for (const uint32_t v : e) {
        hash = (hash ^ v) * 1099511628211ULL;
      }
    }
    result.key.hash = hash;
    for (const TreeKey& known : state.tree_keys) {
      if (known.hash == hash && known.edges == tree_edges) {
        result.known = known.candidate;
        result.candidate.objective = known.objective;
        result.ok = true;
        return result;
      }
    }
  }
  std::ranges::sort(scratch.tree_vertices,
                    [](const Scratch::TreeVertex& a,
                       const Scratch::TreeVertex& b) { return a.key < b.key; });
  {
    auto& vertices = scratch.tree_vertices;
    size_t kept = 0;
    for (size_t i = 0; i < vertices.size(); i++) {
      if (kept > 0 && vertices[kept - 1].key == vertices[i].key) {
        continue;
      }
      vertices[kept++] = vertices[i];
    }
    vertices.resize(kept);
  }
  SteadyClock::time_point build_start;
  if (detailed_timing_) {
    build_start = SteadyClock::now();
  }
  const bool built = buildCandidate(
      state, tree_edges, scratch, !objective_only, result.candidate);
  if (detailed_timing_) {
    scratch.build_seconds += secondsBetween(build_start, SteadyClock::now());
  }
  if (!built) {
    return result;
  }
  result.ok = true;
  return result;
}

// ---------------------------------------------------------------------------
// Goal orientation (Sec. 2.2: "a variant of goal-orientation with landmarks
// [Goldberg and Harrelson 2005]").
//
// Every oracle edge cost is (objective weight) * (wire objective or via
// weight) + (price part: wire weight * NDR factor, or via-pad prices). Prices
// never decrease (applyPrices only adds), so bounds taken from earlier prices
// stay lower bounds. h(v) = max(L1(v), O(v) + A(v)), each term a consistent
// lower bound of the remaining distance to the nearest unconnected target:
//   L1: min over targets of cx|dx| + cy|dy| + cv * vias(dx, dy, l -> l_t),
//       with cx = objective weight * cheapest wire objective in the region
//       + cheapest wire price per direction (phase start) * the net's
//       smallest NDR factor, cv = objective weight * via weight, and
//       vias() the fewest layer changes that reach a wire layer of each
//       needed direction and then the target layer (via_steps_);
//   O:  the objective part of L1 alone;
//   A:  ALT on the price part: max over landmarks of the distance of the
//       landmark distance d_k(v) to the targets' interval [min, max] of
//       d_k(t), with d_k from a Dijkstra over the per-edge minimum price
//       part (smallest NDR factor, cheapest via-entry state).
// The objective and price parts of a path bound O and A separately, so
// O + A is a lower bound; L1, O and A are 1-Lipschitz along every edge with
// respect to its cost, so the max is consistent.

namespace {
constexpr int kExactTargets = 16;
constexpr int kMaxTargetBoxes = 48;
constexpr uint8_t kUnreachable = 255;
}  // namespace

void BonnRouteGlobal::buildViaSteps()
{
  const int L = num_layers_;
  via_steps_.assign(static_cast<size_t>(L) * L * 4 * L * L, kUnreachable);
  for (int lo = 0; lo < L; lo++) {
    for (int hi = lo; hi < L; hi++) {
      // Wire layers lo..hi; vias pass any layer 0..hi.
      auto bits = [&](int l) {
        if (l < lo || l > hi) {
          return 0;
        }
        return layer_direction_[l] == MetalLayer::H ? 1 : 2;
      };
      uint8_t* table
          = via_steps_.data() + (static_cast<size_t>(lo) * L + hi) * 4 * L * L;
      for (int from = 0; from <= hi; from++) {
        // BFS over (layer, directions seen).
        std::vector<int> dist(static_cast<size_t>(L) * 4, -1);
        std::vector<std::pair<int, int>> queue;
        const int start_bits = bits(from);
        dist[from * 4 + start_bits] = 0;
        queue.emplace_back(from, start_bits);
        for (size_t k = 0; k < queue.size(); k++) {
          const auto [l, seen] = queue[k];
          for (const int next : {l - 1, l + 1}) {
            if (next < 0 || next > hi) {
              continue;
            }
            const int nseen = seen | bits(next);
            if (dist[next * 4 + nseen] < 0) {
              dist[next * 4 + nseen] = dist[l * 4 + seen] + 1;
              queue.emplace_back(next, nseen);
            }
          }
        }
        for (int mask = 0; mask < 4; mask++) {
          for (int to = 0; to <= hi; to++) {
            int best = -1;
            for (int seen = 0; seen < 4; seen++) {
              const int dd = dist[to * 4 + seen];
              if ((seen & mask) == mask && dd >= 0 && (best < 0 || dd < best)) {
                best = dd;
              }
            }
            // A direction without a wire layer: no path; fall back to the
            // layer distance (any value is admissible then).
            table[(mask * L + from) * L + to] = static_cast<uint8_t>(
                best >= 0 ? std::min(best, 254) : std::abs(from - to));
          }
        }
      }
    }
  }
}

void BonnRouteGlobal::initGoal(GoalContext& goal,
                               const NetState& state,
                               const bool objective_only,
                               const int x0,
                               const int y0,
                               const int x1,
                               const int y1,
                               const int num_layers) const
{
  const GRNet* net = state.net;
  const LayerRange& range = net->getLayerRange();
  auto cheapest = [&](int direction, int lo, int hi) {
    double best = 0.0;
    bool any = false;
    for (int c = lo; c < hi; c++) {
      const double w = wire_objective_[direction][c];
      best = any ? std::min(best, w) : w;
      any = true;
    }
    return best;
  };
  const double objective_x = cheapest(MetalLayer::H, x0, x1);
  const double objective_y = cheapest(MetalLayer::V, y0, y1);
  const double scale = objective_only ? 1.0 : objectiveWeight();
  goal.ox = scale * objective_x;
  goal.oy = scale * objective_y;
  goal.ov = scale * params_.via_weight;
  goal.cx = goal.ox;
  goal.cy = goal.oy;
  goal.cv = goal.ov;
  if (!objective_only) {
    double factor = std::numeric_limits<double>::infinity();
    for (int l = std::max(0, range.min_layer); l < num_layers; l++) {
      factor = std::min(factor, net->getNdrCost(l));
    }
    if (std::isfinite(factor)) {
      goal.cx += min_weight_[MetalLayer::H] * factor;
      goal.cy += min_weight_[MetalLayer::V] * factor;
    }
  }
  const int lo = std::clamp(range.min_layer, 0, num_layers - 1);
  const int L = num_layers_;
  goal.via_steps
      = via_steps_.data()
        + (static_cast<size_t>(lo) * L + (num_layers - 1)) * 4 * L * L;
  const int K = params_.landmarks;
  goal.alt = nullptr;
  if (!objective_only && K > 0 && landmarks_valid_) {
    goal.alt = landmark_dist_.data();
    goal.alt_scale = std::exp(landmark_shift_ - shift_);
    goal.alt_lo.assign(K, 0.0F);
    goal.alt_hi.assign(K, 0.0F);
  }
  goal.version = 0;
}

void BonnRouteGlobal::setGoalTargets(GoalContext& goal,
                                     const NetState& state,
                                     const std::vector<char>& connected,
                                     const int num_layers) const
{
  goal.targets.clear();
  goal.target_boxes.clear();
  for (size_t t = 0; t < state.terminals.size(); t++) {
    if (connected[t]) {
      continue;
    }
    const auto first = goal.targets.size();
    for (const auto& c : state.terminals[t].cells) {
      if (c[0] < num_layers) {
        goal.targets.push_back(
            {static_cast<int16_t>(c[0]), 0, c[1], c[2]});
      }
    }
    if (params_.goal_target_boxes && first < goal.targets.size()) {
      const auto& start = goal.targets[first];
      GoalBox box{start.l, start.l, start.x, start.x, start.y, start.y};
      for (size_t i = first + 1; i < goal.targets.size(); ++i) {
        const auto& cell = goal.targets[i];
        box.ll = std::min(box.ll, cell.l);
        box.hl = std::max(box.hl, cell.l);
        box.lx = std::min(box.lx, cell.x);
        box.hx = std::max(box.hx, cell.x);
        box.ly = std::min(box.ly, cell.y);
        box.hy = std::max(box.hy, cell.y);
      }
      goal.target_boxes.push_back(box);
    }
  }
  goal.exact = goal.targets.size() <= kExactTargets;
  goal.use_boxes = !goal.exact && !goal.target_boxes.empty()
                   && goal.target_boxes.size() <= kMaxTargetBoxes;
  goal.lx = goal.ly = goal.ll = std::numeric_limits<int>::max();
  goal.hx = goal.hy = goal.hl = std::numeric_limits<int>::min();
  for (const GoalTarget& t : goal.targets) {
    goal.lx = std::min(goal.lx, t.x);
    goal.hx = std::max(goal.hx, t.x);
    goal.ly = std::min(goal.ly, t.y);
    goal.hy = std::max(goal.hy, t.y);
    goal.ll = std::min(goal.ll, static_cast<int>(t.l));
    goal.hl = std::max(goal.hl, static_cast<int>(t.l));
  }
  if (goal.alt != nullptr) {
    const int K = params_.landmarks;
    for (int k = 0; k < K; k++) {
      float lo = std::numeric_limits<float>::infinity();
      float hi = -std::numeric_limits<float>::infinity();
      for (const GoalTarget& t : goal.targets) {
        const int64_t vertex = static_cast<int64_t>(edgeIndex(t.l, t.x, t.y));
        const float d = goal.alt[vertex * K + k];
        lo = std::min(lo, d);
        hi = std::max(hi, d);
      }
      goal.alt_lo[k] = lo;
      goal.alt_hi[k] = hi;
    }
  }
  goal.version++;
}

double BonnRouteGlobal::goalBound(const GoalContext& goal,
                                  const int l,
                                  const int x,
                                  const int y) const
{
  const size_t n_targets = goal.targets.size();
  if (n_targets == 0) {
    return 0.0;
  }
  const int L = num_layers_;
  const int stride = L * L;
  const uint8_t* const vs0 = goal.via_steps + l * L;
  if (goal.alt == nullptr) {
    // Without landmarks only the full l1 bound is used.
    if (goal.exact) {
      const GoalTarget* const ts = goal.targets.data();
      if (n_targets == 1) {
        const GoalTarget& t = ts[0];
        const int dx = std::abs(x - t.x);
        const int dy = std::abs(y - t.y);
        const int mask = (dx != 0 ? 1 : 0) | (dy != 0 ? 2 : 0);
        const int vias = vs0[mask * stride + t.l];
        return goal.cx * dx + goal.cy * dy + goal.cv * vias;
      }
      const double cx = goal.cx;
      const double cy = goal.cy;
      const double cv = goal.cv;
      double full = std::numeric_limits<double>::infinity();
      for (size_t i = 0; i < n_targets; ++i) {
        const GoalTarget& t = ts[i];
        const int dx = std::abs(x - t.x);
        const int dy = std::abs(y - t.y);
        const int mask = (dx != 0 ? 1 : 0) | (dy != 0 ? 2 : 0);
        const int vias = vs0[mask * stride + t.l];
        full = std::min(full, cx * dx + cy * dy + cv * vias);
      }
      return full;
    }
    auto gap = [](int v, int lo, int hi) {
      return v < lo ? lo - v : (v > hi ? v - hi : 0);
    };
    if (goal.use_boxes) {
      const double cx = goal.cx;
      const double cy = goal.cy;
      const double cv = goal.cv;
      double full = std::numeric_limits<double>::infinity();
      for (const GoalBox& b : goal.target_boxes) {
        const int dx = gap(x, b.lx, b.hx);
        const int dy = gap(y, b.ly, b.hy);
        int vias;
        if (b.ll == b.hl) {
          const int mask = (dx != 0 ? 1 : 0) | (dy != 0 ? 2 : 0);
          vias = vs0[mask * stride + b.ll];
        } else {
          vias = gap(l, b.ll, b.hl);
        }
        full = std::min(full, cx * dx + cy * dy + cv * vias);
      }
      return full;
    }
    const int dx = gap(x, goal.lx, goal.hx);
    const int dy = gap(y, goal.ly, goal.hy);
    const int dl = gap(l, goal.ll, goal.hl);
    return goal.cx * dx + goal.cy * dy + goal.cv * dl;
  }
  double full;
  double objective;
  if (goal.exact) {
    full = std::numeric_limits<double>::infinity();
    objective = full;
    for (const GoalTarget& t : goal.targets) {
      const int dx = std::abs(x - t.x);
      const int dy = std::abs(y - t.y);
      const int mask = (dx != 0 ? 1 : 0) | (dy != 0 ? 2 : 0);
      const int vias = vs0[mask * stride + t.l];
      full = std::min(full, goal.cx * dx + goal.cy * dy + goal.cv * vias);
      objective
          = std::min(objective, goal.ox * dx + goal.oy * dy + goal.ov * vias);
    }
  } else if (goal.use_boxes) {
    auto gap = [](int v, int lo, int hi) {
      return v < lo ? lo - v : (v > hi ? v - hi : 0);
    };
    full = std::numeric_limits<double>::infinity();
    objective = full;
    for (const GoalBox& b : goal.target_boxes) {
      const int dx = gap(x, b.lx, b.hx);
      const int dy = gap(y, b.ly, b.hy);
      int vias;
      if (b.ll == b.hl) {
        const int mask = (dx != 0 ? 1 : 0) | (dy != 0 ? 2 : 0);
        vias = vs0[mask * stride + b.ll];
      } else {
        vias = gap(l, b.ll, b.hl);
      }
      full = std::min(full, goal.cx * dx + goal.cy * dy + goal.cv * vias);
      objective
          = std::min(objective, goal.ox * dx + goal.oy * dy + goal.ov * vias);
    }
  } else {
    auto gap = [](int v, int lo, int hi) {
      return v < lo ? lo - v : (v > hi ? v - hi : 0);
    };
    const int dx = gap(x, goal.lx, goal.hx);
    const int dy = gap(y, goal.ly, goal.hy);
    const int dl = gap(l, goal.ll, goal.hl);
    full = goal.cx * dx + goal.cy * dy + goal.cv * dl;
    objective = goal.ox * dx + goal.oy * dy + goal.ov * dl;
  }
  if (goal.alt == nullptr) {
    return full;
  }
  const int K = params_.landmarks;
  const float* d = goal.alt + static_cast<int64_t>(edgeIndex(l, x, y)) * K;
  double alt = 0.0;
  for (int k = 0; k < K; k++) {
    const double dv = d[k];
    const double below = goal.alt_lo[k] - dv;
    const double above = dv - goal.alt_hi[k];
    // Float storage: give back the rounding of both distances.
    const double slack
        = 1.2e-7
          * (std::abs(dv)
             + std::max(std::abs(goal.alt_lo[k]), std::abs(goal.alt_hi[k])));
    alt = std::max(alt, std::max(below, above) - slack);
  }
  return std::max(full, objective + alt * goal.alt_scale);
}

// Lower bound of the price part of a via between l and l + 1 at (x, y):
// the cheaper direction and via-entry state, smallest NDR factors.
double BonnRouteGlobal::viaPriceBound(const int l,
                                      const int x,
                                      const int y) const
{
  const double lower = via_pad_lower_[l];
  const double up_l = l > 0 ? std::min(lower,
                                       std::max(via_pad_upper_[l - 1], lower)
                                           - via_pad_upper_[l - 1])
                            : lower;
  const double up
      = padCostFactor(l, x, y, up_l, ndr_min_[l])
        + padCostFactor(l + 1, x, y, via_pad_upper_[l], ndr_min_[l + 1]);
  const double upper = via_pad_upper_[l];
  const double down_h = std::min(
      upper, std::max(upper, via_pad_lower_[l + 1]) - via_pad_lower_[l + 1]);
  const double down = padCostFactor(l + 1, x, y, down_h, ndr_min_[l + 1])
                      + padCostFactor(l, x, y, lower, ndr_min_[l]);
  return std::min(up, down);
}

void BonnRouteGlobal::landmarkDijkstra(const int64_t source,
                                       std::vector<double>& dist) const
{
  const int64_t X = x_size_;
  const int64_t Y = y_size_;
  const int64_t P = X * Y;
  dist.assign(P * num_layers_, std::numeric_limits<double>::infinity());
  using Entry = std::pair<double, int64_t>;
  std::vector<Entry> heap;
  auto greater = [](const Entry& a, const Entry& b) { return a > b; };
  dist[source] = 0.0;
  heap.emplace_back(0.0, source);
  while (!heap.empty()) {
    std::pop_heap(heap.begin(), heap.end(), greater);
    const double d = heap.back().first;
    const int64_t v = heap.back().second;
    heap.pop_back();
    if (d > dist[v]) {
      continue;
    }
    const int y = static_cast<int>(v % Y);
    const int x = static_cast<int>((v / Y) % X);
    const int l = static_cast<int>(v / P);
    auto relax = [&](int64_t w, double c) {
      if (d + c < dist[w]) {
        dist[w] = d + c;
        heap.emplace_back(d + c, w);
        std::push_heap(heap.begin(), heap.end(), greater);
      }
    };
    if (l >= min_layer_) {
      const double f = ndr_min_[l];
      if (layer_direction_[l] == MetalLayer::H) {
        if (x > 0) {
          relax(v - Y, weight_[edgeIndex(l, x - 1, y)] * f);
        }
        if (x + 1 < X) {
          relax(v + Y, weight_[edgeIndex(l, x, y)] * f);
        }
      } else {
        if (y > 0) {
          relax(v - 1, weight_[edgeIndex(l, x, y - 1)] * f);
        }
        if (y + 1 < Y) {
          relax(v + 1, weight_[edgeIndex(l, x, y)] * f);
        }
      }
    }
    if (l + 1 < num_layers_) {
      relax(v + P, viaPriceBound(l, x, y));
    }
    if (l > 0) {
      relax(v - P, viaPriceBound(l - 1, x, y));
    }
  }
}

void BonnRouteGlobal::updateGoalBounds(const bool landmarks)
{
  // Cheapest current wire price per direction on the priced layers.
  min_weight_ = {std::numeric_limits<double>::infinity(),
                 std::numeric_limits<double>::infinity()};
  for (int l = min_layer_; l < num_layers_; l++) {
    const int direction = layer_direction_[l];
    const int xe = direction == MetalLayer::H ? x_size_ - 1 : x_size_;
    const int ye = direction == MetalLayer::H ? y_size_ : y_size_ - 1;
    double best = min_weight_[direction];
    for (int x = 0; x < xe; x++) {
      for (int y = 0; y < ye; y++) {
        best = std::min(best, weight_[edgeIndex(l, x, y)]);
      }
    }
    min_weight_[direction] = best;
  }
  for (double& w : min_weight_) {
    if (!std::isfinite(w)) {
      w = 0.0;
    }
  }
  const int K = params_.landmarks;
  if (!landmarks || K <= 0) {
    return;
  }
  utl::Timer timer;
  const int64_t R = static_cast<int64_t>(num_layers_) * x_size_ * y_size_;
  std::vector<std::vector<double>> dist(K);
  if (landmark_vertices_.empty()) {
    // Spread over the die boundary (where farthest-point selection ends up
    // on a nearly uniform grid), alternating the lowest priced and the top
    // layer.
    const int64_t perimeter = 2 * static_cast<int64_t>(x_size_ - 1)
                              + 2 * static_cast<int64_t>(y_size_ - 1);
    for (int k = 0; k < K; k++) {
      int64_t p = perimeter > 0 ? perimeter * k / K : 0;
      int x = 0;
      int y = 0;
      if (p < x_size_ - 1) {
        x = static_cast<int>(p);
      } else if ((p -= x_size_ - 1) < y_size_ - 1) {
        x = x_size_ - 1;
        y = static_cast<int>(p);
      } else if ((p -= y_size_ - 1) < x_size_ - 1) {
        x = x_size_ - 1 - static_cast<int>(p);
        y = y_size_ - 1;
      } else {
        p -= x_size_ - 1;
        y = y_size_ - 1 - static_cast<int>(p);
      }
      const int l = k % 2 == 0 ? std::min(min_layer_, num_layers_ - 1)
                               : num_layers_ - 1;
      landmark_vertices_.push_back(edgeIndex(l, x, y));
    }
  }
  {
    const int threads = std::max(1, params_.threads);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (int k = 0; k < K; k++) {
      landmarkDijkstra(landmark_vertices_[k], dist[k]);
    }
  }
  landmark_dist_.resize(R * K);
  for (int64_t v = 0; v < R; v++) {
    for (int k = 0; k < K; k++) {
      // Unreachable vertices give no bound.
      const double d = dist[k][v];
      landmark_dist_[v * K + k]
          = std::isfinite(d) ? static_cast<float>(d) : 0.0F;
    }
  }
  // An unreachable vertex has distance 0 for every landmark; with a finite
  // target interval this could overstate h. Disable ALT if any exist.
  bool all_finite = true;
  for (int k = 0; k < K && all_finite; k++) {
    for (int64_t v = 0; v < R; v++) {
      if (!std::isfinite(dist[k][v])) {
        all_finite = false;
        break;
      }
    }
  }
  landmarks_valid_ = all_finite;
  landmark_shift_ = shift_;
  landmark_updates_++;
  landmark_time_ += timer.elapsed();
}

void BonnRouteGlobal::checkGoal(const NetState& state,
                                Scratch& reference,
                                const bool objective_only,
                                const bool whole_grid,
                                const bool ok,
                                const std::vector<Segment>& segments)
{
  std::vector<Segment> expected;
  const OracleResult r = oracleImpl<false>(
      state, reference, objective_only, whole_grid, &expected);
  goal_checked_++;
  bool mismatch = r.ok != ok;
  const size_t n = std::min(segments.size(), expected.size());
  for (size_t i = 0; i < n && !mismatch; i++) {
    const double a = segments[i].cost;
    const double b = expected[i].cost;
    goal_segments_++;
    if (std::abs(a - b) > 1e-9 * std::max(1.0, std::abs(b))) {
      mismatch = true;
      if (goal_mismatches_ < 5) {
        logger_->report(
            "BonnRoute goal check: net {} connection {} cost {:.12g}, "
            "Dijkstra {:.12g}.",
            state.net->getName(),
            i,
            a,
            b);
      }
      break;
    }
    if (segments[i].path != expected[i].path) {
      goal_ties_++;  // equal cost, other path: later connections differ
      break;
    }
  }
  if (mismatch) {
    goal_mismatches_++;
  }
}

bool BonnRouteGlobal::buildCandidate(
    const NetState& state,
    const std::vector<std::array<uint32_t, 3>>& tree_edges,
    Scratch& scratch,
    const bool need_usage,
    Candidate& candidate) const
{
  // The forest: vertices (sorted by key, scratch.tree_vertices), adjacency
  // lists sorted by neighbor key (vertex ids follow the key order). A vertex
  // leaves the forest when it is pruned or loses its last link; the links of
  // a vertex in the forest are those to neighbors in the forest.
  const auto& vertices = scratch.tree_vertices;
  const int num_vertices = static_cast<int>(vertices.size());
  auto vertex_id = [&](uint32_t key) {
    const auto it = std::ranges::lower_bound(
        vertices, key, {}, &Scratch::TreeVertex::key);
    return it != vertices.end() && it->key == key
               ? static_cast<int32_t>(it - vertices.begin())
               : -1;
  };
  auto& link_begin = scratch.link_begin;
  auto& links = scratch.links;
  auto& degree = scratch.degree;
  auto& alive = scratch.alive;
  link_begin.assign(num_vertices + 1, 0);
  degree.assign(num_vertices, 0);
  alive.assign(num_vertices, 1);
  auto& edge_ends = scratch.edge_ends;
  edge_ends.clear();
  for (const auto& e : tree_edges) {
    const int32_t a = vertex_id(e[0]);
    const int32_t b = vertex_id(e[1]);
    edge_ends.push_back({a, b});
    degree[a]++;
    degree[b]++;
  }
  for (int v = 0; v < num_vertices; v++) {
    link_begin[v + 1] = link_begin[v] + degree[v];
  }
  links.resize(link_begin[num_vertices]);
  {
    auto& fill = scratch.link_fill;
    fill.assign(link_begin.begin(), link_begin.end() - 1);
    for (size_t i = 0; i < tree_edges.size(); i++) {
      const auto [a, b] = edge_ends[i];
      const int32_t pin = static_cast<int32_t>(tree_edges[i][2]) - 1;
      links[fill[a]++] = {b, pin};
      links[fill[b]++] = {a, pin};
    }
    for (int v = 0; v < num_vertices; v++) {
      std::sort(links.begin() + link_begin[v],
                links.begin() + link_begin[v + 1],
                [](const Scratch::TreeLink& p, const Scratch::TreeLink& q) {
                  return p.neighbor < q.neighbor;
                });
    }
  }
  int num_alive = num_vertices;
  // Calls fn(link) for the links of v in the forest, in neighbor order.
  auto for_links = [&](int32_t v, auto&& fn) {
    for (int32_t i = link_begin[v]; i < link_begin[v + 1]; i++) {
      if (alive[links[i].neighbor]) {
        fn(links[i]);
      }
    }
  };
  auto in_forest = [&](int32_t v) { return v >= 0 && alive[v]; };

  // Terminal cells and their vertices; the terminals at each vertex.
  const int num_terminals = static_cast<int>(state.terminals.size());
  auto& cell_begin = scratch.cell_begin;
  auto& cell_vertex = scratch.cell_vertex;
  cell_begin.assign(num_terminals + 1, 0);
  cell_vertex.clear();
  auto& terminal_begin = scratch.terminal_begin;
  auto& terminal_ids = scratch.terminal_ids;
  terminal_begin.assign(num_vertices + 1, 0);
  for (int t = 0; t < num_terminals; t++) {
    for (const auto& c : state.terminals[t].cells) {
      const int32_t v = vertex_id(edgeIndex(c[0], c[1], c[2]));
      cell_vertex.push_back(v);
      if (v >= 0) {
        terminal_begin[v + 1]++;
      }
    }
    cell_begin[t + 1] = static_cast<int32_t>(cell_vertex.size());
  }
  for (int v = 0; v < num_vertices; v++) {
    terminal_begin[v + 1] += terminal_begin[v];
  }
  terminal_ids.resize(terminal_begin[num_vertices]);
  {
    auto& fill = scratch.link_fill;
    fill.assign(terminal_begin.begin(), terminal_begin.end() - 1);
    for (int t = 0; t < num_terminals; t++) {
      for (int32_t i = cell_begin[t]; i < cell_begin[t + 1]; i++) {
        if (cell_vertex[i] >= 0) {
          terminal_ids[fill[cell_vertex[i]]++] = t;
        }
      }
    }
  }
  // Prune clique edges that end in a cell no branch uses, unless that cell
  // is the only one of some pin in the forest.
  auto& present = scratch.present;
  present.assign(num_terminals, 0);
  for (int t = 0; t < num_terminals; t++) {
    for (int32_t i = cell_begin[t]; i < cell_begin[t + 1]; i++) {
      present[t] += in_forest(cell_vertex[i]) ? 1 : 0;
    }
  }
  // The only link of v in the forest (degree 1).
  auto only_link = [&](int32_t v) {
    for (int32_t i = link_begin[v];; i++) {
      if (alive[links[i].neighbor]) {
        return links[i];
      }
    }
  };
  auto prunable = [&](int32_t v) {
    if (!alive[v] || degree[v] != 1 || only_link(v).pin < 0) {
      return false;
    }
    for (int32_t i = terminal_begin[v]; i < terminal_begin[v + 1]; i++) {
      if (present[terminal_ids[i]] <= 1) {
        return false;
      }
    }
    return true;
  };
  // Without any edge left, every pin contains this one cell.
  const auto& start = state.terminals[0].cells.front();
  uint32_t sole = edgeIndex(start[0], start[1], start[2]);
  auto& leaves = scratch.leaves;
  leaves.clear();
  for (int32_t v = 0; v < num_vertices; v++) {
    if (prunable(v)) {
      leaves.push_back(v);  // key order
    }
  }
  for (size_t i = 0; i < leaves.size(); i++) {
    const int32_t v = leaves[i];
    if (!prunable(v)) {
      continue;
    }
    const int32_t w = only_link(v).neighbor;
    degree[w]--;
    alive[v] = 0;
    num_alive--;
    for (int32_t k = terminal_begin[v]; k < terminal_begin[v + 1]; k++) {
      present[terminal_ids[k]]--;
    }
    if (degree[w] == 0) {
      alive[w] = 0;
      num_alive--;
      sole = vertices[w].key;
    } else if (prunable(w)) {
      leaves.push_back(w);
    }
  }
  // Representative cell of each pin: one in the forest, preferably with a
  // wire or via.
  const bool single_cell = num_alive == 0;
  auto& representative = scratch.representative;  // terminal cell index
  representative.assign(num_terminals, -1);
  auto& pinned = scratch.pinned;
  pinned.assign(num_vertices, 0);
  candidate.pin_cells.clear();
  for (int t = 0; t < num_terminals; t++) {
    const auto& cells = state.terminals[t].cells;
    int best = -1;
    for (size_t i = 0; i < cells.size(); i++) {
      const int32_t v = cell_vertex[cell_begin[t] + i];
      if (single_cell ? edgeIndex(cells[i][0], cells[i][1], cells[i][2]) != sole
                      : !in_forest(v)) {
        continue;
      }
      bool physical = false;
      if (!single_cell) {
        for_links(v, [&](const Scratch::TreeLink& link) {
          physical = physical || link.pin < 0;
        });
      }
      if (best < 0 || physical) {
        best = static_cast<int>(i);
        if (physical) {
          break;
        }
      }
    }
    if (best < 0) {
      return false;
    }
    representative[t] = best;
    const int32_t v = cell_vertex[cell_begin[t] + best];
    if (v >= 0) {
      pinned[v] = 1;
    }
    const auto& c = cells[best];
    candidate.pin_cells.push_back({static_cast<int16_t>(c[0]),
                                   static_cast<int16_t>(c[1]),
                                   static_cast<int16_t>(c[2])});
  }
  // Axis of a unit edge: 0 = x, 1 = y, 2 = via.
  auto axis = [&](int32_t a, int32_t b) {
    const Scratch::TreeVertex& pa = vertices[a];
    const Scratch::TreeVertex& pb = vertices[b];
    if (pa.layer != pb.layer) {
      return 2;
    }
    return pa.x != pb.x ? 0 : 1;
  };

  candidate.nodes.clear();
  candidate.objective = 0.0;
  candidate.nodes.push_back({candidate.pin_cells[0][0],
                             candidate.pin_cells[0][1],
                             candidate.pin_cells[0][2],
                             -1});
  int num_vias = 0;
  if (!single_cell) {
    const int32_t root = cell_vertex[cell_begin[0] + representative[0]];
    auto& visited = scratch.visited;
    visited.assign(num_vertices, 0);
    visited[root] = 1;
    // (node index, vertex) whose unexplored neighbours are pending.
    auto& stack = scratch.dfs_stack;
    stack.assign(1, {0, root});
    while (!stack.empty()) {
      const auto [node_index, vertex] = stack.back();
      stack.pop_back();
      for (int32_t li = link_begin[vertex]; li < link_begin[vertex + 1]; li++) {
        const Scratch::TreeLink link = links[li];
        if (!alive[link.neighbor] || visited[link.neighbor]) {
          continue;
        }
        const int32_t next = link.neighbor;
        if (link.pin >= 0) {
          // Pin link: the pin's own metal, no wire or via.
          visited[next] = 1;
          const Scratch::TreeVertex& pc = vertices[next];
          candidate.nodes.push_back(
              {pc.layer, pc.x, pc.y, node_index, link.pin});
          stack.emplace_back(static_cast<int32_t>(candidate.nodes.size() - 1),
                             next);
          continue;
        }
        // Walk a straight run of wire or via unit edges.
        const int run_axis = axis(vertex, next);
        int32_t prev = vertex;
        int32_t cur = next;
        while (true) {
          visited[cur] = 1;
          const Scratch::TreeVertex& pp = vertices[prev];
          if (run_axis == 2) {
            num_vias++;
          } else {
            const Scratch::TreeVertex& pc = vertices[cur];
            candidate.objective += wireObjective(
                pp.layer, std::min(pp.x, pc.x), std::min(pp.y, pc.y));
          }
          if (pinned[cur] || degree[cur] != 2) {
            break;
          }
          // The two links of cur in the forest, in neighbor order.
          Scratch::TreeLink pair[2];
          int found = 0;
          for_links(cur, [&](const Scratch::TreeLink& l) {
            if (found < 2) {
              pair[found] = l;
            }
            found++;
          });
          const Scratch::TreeLink& after
              = pair[0].neighbor == prev ? pair[1] : pair[0];
          if (after.pin >= 0 || visited[after.neighbor]
              || axis(cur, after.neighbor) != run_axis) {
            break;
          }
          prev = cur;
          cur = after.neighbor;
        }
        const Scratch::TreeVertex& pc = vertices[cur];
        candidate.nodes.push_back({pc.layer, pc.x, pc.y, node_index});
        stack.emplace_back(static_cast<int32_t>(candidate.nodes.size() - 1),
                           cur);
      }
    }
  }
  candidate.objective += params_.via_weight * num_vias;
  candidate.usage.clear();
  candidate.hash = 0;
  candidate.count = 0;
  if (!need_usage) {
    return true;
  }

  auto& usage = scratch.usage_buf;
  computeCandidateDemand(state, candidate, scratch, usage);
  candidate.space.clear();
  if (netUsesSpace(state)) {
    // Sec. 2.2: b* = (chi(T*), s) with the extra space s that minimizes
    // each edge's cost; the edge uses w(n, e) + s, power, yield and timing
    // capacitance their gamma(s) (Fig. 1; Held et al., TCAD 2018).
    double power = 0.0;
    double yield = 0.0;
    for (const auto& [l, x, y] : scratch.usage_wires) {
      double space = 0.0;
      spaceCost(l, x, y, state.timing_weight, &space);
      const uint32_t r = edgeIndex(l, x, y);
      if (space > 0.0) {
        usage.emplace_back(r, space);
        candidate.space.emplace_back(r, static_cast<float>(space));
      }
      const double length = edgeLength(l, x, y);
      power += length * space_model_[l].powerPerLength(space);
      yield += length * space_model_[l].yieldPerLength(space);
    }
    if (use_power_) {
      usage.emplace_back(power_resource_, power);
    }
    if (use_yield_) {
      usage.emplace_back(yield_resource_, yield);
    }
    if (use_timing_ && state.timing_weight > 0.0) {
      usage.emplace_back(timing_resource_, state.timing_weight * power);
    }
  }
  std::ranges::sort(usage);
  candidate.usage.clear();
  for (const auto& [r, d] : usage) {
    if (!candidate.usage.empty() && candidate.usage.back().first == r) {
      candidate.usage.back().second += d;
    } else {
      candidate.usage.emplace_back(r, d);
    }
  }
  uint64_t hash = 1469598103934665603ULL;
  for (const auto& [r, d] : candidate.usage) {
    hash = (hash ^ r) * 1099511628211ULL;
    hash = (hash ^ static_cast<uint64_t>(std::llround(d * 1048576.0)))
           * 1099511628211ULL;
  }
  candidate.hash = hash;
  candidate.count = 0;
  return true;
}

void BonnRouteGlobal::computeCandidateDemand(
    const NetState& state,
    const Candidate& candidate,
    Scratch& scratch,
    std::vector<std::pair<uint32_t, double>>& usage) const
{
  usage.clear();
  auto& wires = scratch.usage_wires;
  auto& spans = scratch.usage_spans;
  wires.clear();
  spans.clear();
  const auto& nodes = candidate.nodes;
  for (const NodeRec& rec : nodes) {
    if (rec.parent < 0 || rec.pin >= 0) {
      continue;
    }
    const NodeRec& up = nodes[rec.parent];
    if (up.layer == rec.layer) {
      const int layer = rec.layer;
      if (layer_direction_[layer] == MetalLayer::H) {
        const int lo = std::min<int>(rec.x, up.x);
        const int hi = std::max<int>(rec.x, up.x);
        for (int c = lo; c < hi; c++) {
          wires.push_back({layer, c, rec.y});
        }
      } else {
        const int lo = std::min<int>(rec.y, up.y);
        const int hi = std::max<int>(rec.y, up.y);
        for (int c = lo; c < hi; c++) {
          wires.push_back({layer, rec.x, c});
        }
      }
    } else {
      const int lo = std::min<int>(rec.layer, up.layer);
      const int hi = std::max<int>(rec.layer, up.layer);
      spans.push_back({rec.x, rec.y, lo, hi});
    }
  }
  std::ranges::sort(wires);
  wires.erase(std::ranges::unique(wires).begin(), wires.end());
  const GRNet* net = state.net;
  for (const auto& [layer, x, y] : wires) {
    usage.emplace_back(edgeIndex(layer, x, y), net->getNdrCost(layer));
  }
  if (!via_demand_ || spans.empty()) {
    return;
  }
  std::ranges::sort(spans);
  for (size_t i = 0; i < spans.size();) {
    const auto [x, y, low, first_high] = spans[i];
    int high = first_high;
    for (i++; i < spans.size() && spans[i][0] == x && spans[i][1] == y
              && spans[i][2] <= high;
         i++) {
      high = std::max(high, spans[i][3]);
    }
    for (int l = low; l <= high && l < num_layers_; l++) {
      const double upper = l > low ? via_pad_upper_[l - 1] : 0.0;
      const double lower = l < high ? via_pad_lower_[l] : 0.0;
      const double pad = std::max(upper, lower);
      const int dir = layer_direction_[l];
      const PadFlank& flank = pad_flank_[l][dir == MetalLayer::H ? x : y];
      if (flank.sum == 0) {
        continue;
      }
      const double demand = (pad / flank.sum) * net->getNdrCost(l);
      if (flank.lower) {
        const int lx = dir == MetalLayer::H ? x - 1 : x;
        const int ly = dir == MetalLayer::H ? y : y - 1;
        usage.emplace_back(edgeIndex(l, lx, ly), demand);
      }
      if (flank.higher) {
        usage.emplace_back(edgeIndex(l, x, y), demand);
      }
    }
  }
}

std::shared_ptr<GRTreeNode> BonnRouteGlobal::buildTree(
    const Candidate& candidate) const
{
  if (candidate.nodes.empty()) {
    return nullptr;
  }
  std::vector<std::shared_ptr<GRTreeNode>> nodes;
  nodes.reserve(candidate.nodes.size());
  for (const NodeRec& rec : candidate.nodes) {
    nodes.push_back(std::make_shared<GRTreeNode>(rec.layer, rec.x, rec.y));
    if (rec.parent >= 0) {
      nodes[rec.parent]->addChild(nodes.back(), rec.pin);
    }
  }
  return nodes.front();
}

}  // namespace grt
