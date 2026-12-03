// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Same-net label search of the vertex search (SameNetLabels.md):
//  A. no rule mapped: the label search returns the cost of the plain search
//     (free labels only, and with label types that forbid nothing);
//  B. rules mapped by a pseudo-random oracle: the cost equals the cheapest
//     simple path that satisfies every rule, found by enumeration, and the
//     returned path satisfies every rule;
//  C. the rule model on shapes (br::SameNetLabelRules): its windows contain
//     every position at which a rule can be violated, and the paths of the
//     label search have no conflicting shapes when checked shape by shape;
//     in half of the cases notch-fillable pairs are exempt;
//  D. the effort and detour bounds of one label search;
//  E. same_net_vias together with labels: equal cost without label rules,
//     no forbidden via in a returned path;
//  F. (inside B and C) mode 3, the observation: the plain path is kept, its
//     check equals the rules written out, no label search runs, and a
//     violating path of the shape rules has its conflicting pairs recorded.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <queue>
#include <random>
#include <set>
#include <utility>
#include <vector>

#include "BonnRouteRoutingSpaceTestUtil.h"
#include "br/BrCore.h"
#include "br/BrFastGrid.h"
#include "br/BrSameNetLabels.h"
#include "br/BrWireModel.h"

using namespace drt::br;

namespace {

// Stands in for the distance rule checker (as in BonnRouteCoreTest).
struct TestOracle : LegalityOracle
{
  const FastGrid* grid = nullptr;
  std::map<std::pair<size_t, int>, RipupLevel> edges;
  RipupLevel vertexLevel(int z, int i, int j, int t, Kind k, int32_t)
      const override
  {
    return grid->level(z, i, j, k, t - 1);
  }
  RipupLevel edgeLevel(int z, int i, int j, int t, Kind k, int32_t)
      const override
  {
    if (t >= grid->numWireTypes()) {
      return grid->level(z, i, j, k, t - 1);
    }
    const auto it = edges.find({grid->graph().vertex(z, i, j), k});
    return it == edges.end() ? kNotRemovable : it->second;
  }
};

// The search graph edge by edge, as the vertex search prices it.
struct Ref
{
  const TrackGraph& g;
  const FastGrid& f;
  const SearchRequest& r;
  bool enter(size_t v, Kind k) const
  {
    const RipupLevel l = f.level(v, k, r.wire_type);
    return l == kLegal || (r.ripup && l <= r.max_ripup_level);
  }
  Cost pen(size_t v, Kind k) const
  {
    return f.level(v, k, r.wire_type) == kLegal
               ? 0
               : r.ripup_cost * (1 + f.history(v));
  }
  Cost corridor(int z, int i, int j, Cost base) const
  {
    return r.corridor_cost_percent != 0
                   && r.region->widened(g.layers[z], z, i, j)
               ? base * r.corridor_cost_percent / 100
               : 0;
  }
  // Cost of the edge u -> w; kInfCost if the search has no such edge.
  Cost edge(size_t u, size_t w, bool u_source) const
  {
    int z, i, j, z2, i2, j2;
    g.decode(u, z, i, j);
    g.decode(w, z2, i2, j2);
    const TrackLayer& l = g.layers[z];
    if (!r.region->contains(g.layers[z2], z2, i2, j2)) {
      return kInfCost;
    }
    if (z == z2 && i == i2 && std::abs(j - j2) == 1) {
      const size_t e = j2 > j ? u : w;
      if (!(u_source || enter(u, kWire)) || !enter(w, kWire)
          || !enter(e, kWireEdge)) {
        return kInfCost;
      }
      Cost rate = g.wire_unit;
      for (const DiscountRun& d : r.discounts) {
        if (d.z == z && d.i == i && std::min(j, j2) >= d.jlo
            && std::min(j, j2) < d.jhi) {
          rate = r.discount_rate;
        }
      }
      Cost spread = 0;
      if (r.spread_cost != 0 && r.spread_tiles != nullptr) {
        const int t = l.track_tile[i];
        const int p = l.pos_tile[j2];
        const int tx = l.horizontal ? p : t;
        const int ty = l.horizontal ? t : p;
        if ((*r.spread_tiles)[z][static_cast<size_t>(tx) * g.tiles_y + ty]) {
          for (const int di : {-1, 1}) {
            if (i + di >= 0 && i + di < l.numTracks()
                && f.level(g.vertex(z, i + di, j2), kWire, r.wire_type)
                       != kLegal) {
              spread = r.spread_cost;
            }
          }
        }
      }
      const Cost base = std::abs(l.positions[j2] - l.positions[j]) * rate;
      return base + corridor(z2, i2, j2, base) + pen(w, kWire)
             + pen(e, kWireEdge) + spread;
    }
    if (z == z2 && j == j2 && std::abs(i - i2) == 1) {
      const size_t e = i2 > i ? u : w;
      if (!l.jogs || !(u_source || enter(u, kJog)) || !enter(w, kJog)
          || !enter(e, kJogEdge)) {
        return kInfCost;
      }
      const Cost base = l.jog_factor * std::abs(l.tracks[i2] - l.tracks[i]);
      return base + corridor(z2, i2, j2, base) + pen(w, kJog)
             + pen(e, kJogEdge) + (u_source ? 0 : pen(u, kJog));
    }
    if (z2 == z + 1 && l.up_track[j] == i2 && l.up_pos[i] == j2) {
      if (!(enter(u, kViaUpPad) && enter(u, kCutUp) && enter(w, kViaDownPad))) {
        return kInfCost;
      }
      return g.via_cost[z] + pen(u, kViaUpPad) + pen(u, kCutUp)
             + pen(w, kViaDownPad);
    }
    if (z2 == z - 1 && l.down_track[j] == i2 && l.down_pos[i] == j2) {
      if (!(enter(w, kViaUpPad) && enter(w, kCutUp) && enter(u, kViaDownPad))) {
        return kInfCost;
      }
      return g.via_cost[z - 1] + pen(w, kViaUpPad) + pen(w, kCutUp)
             + pen(u, kViaDownPad);
    }
    return kInfCost;
  }
  // The neighbours of v in the track graph (up to six).
  int neighbours(size_t v, size_t out[6]) const
  {
    int z, i, j;
    g.decode(v, z, i, j);
    const TrackLayer& l = g.layers[z];
    int n = 0;
    if (j > 0) {
      out[n++] = g.vertex(z, i, j - 1);
    }
    if (j + 1 < l.numPositions()) {
      out[n++] = g.vertex(z, i, j + 1);
    }
    if (i > 0) {
      out[n++] = g.vertex(z, i - 1, j);
    }
    if (i + 1 < l.numTracks()) {
      out[n++] = g.vertex(z, i + 1, j);
    }
    if (z + 1 < g.numLayers() && l.up_track[j] >= 0 && l.up_pos[i] >= 0) {
      out[n++] = g.vertex(z + 1, l.up_track[j], l.up_pos[i]);
    }
    if (z > 0 && l.down_track[j] >= 0 && l.down_pos[i] >= 0) {
      out[n++] = g.vertex(z - 1, l.down_track[j], l.down_pos[i]);
    }
    return n;
  }
};

// The via between two vertices of different layers.
LabelVia viaBetween(const TrackGraph& g, size_t a, size_t b)
{
  int za, ia, ja, zb, ib, jb;
  g.decode(a, za, ia, ja);
  g.decode(b, zb, ib, jb);
  return za < zb ? LabelVia{za, ia, ja} : LabelVia{zb, ib, jb};
}

bool isVia(const TrackGraph& g, size_t a, size_t b)
{
  int za, ia, ja, zb, ib, jb;
  g.decode(a, za, ia, ja);
  g.decode(b, zb, ib, jb);
  return za != zb;
}

// The first cheapest source entry of a vertex (the entry the searches use).
int sourceEntry(const SearchRequest& q, size_t v)
{
  int best = -1;
  for (size_t k = 0; k < q.sources.size(); k++) {
    if (q.sources[k].first == v
        && (best < 0 || q.sources[k].second < q.sources[best].second)) {
      best = static_cast<int>(k);
    }
  }
  return best;
}

int targetEntryOfId(const SearchRequest& q, int id)
{
  for (size_t k = 0; k < q.targets.size(); k++) {
    if (q.targets[k].id == id) {
      return static_cast<int>(k);
    }
  }
  return -1;
}

Point vertexPoint(const TrackGraph& g, size_t v)
{
  const auto [x, y] = g.point(v);
  return {x, y};
}

// Every rule on a path, pair by pair (independent of the search's own
// check): violations of a path given target first, as SearchResult::path.
// A via has a straight run from the previous via (from the source for the
// first one) when no jog lies between; the last via has one to the end
// when no jog follows it. With `whole_path` the rules see the path's wires
// and vias (SameNetLabels::setPath), as the check of a found path does.
int strictViolations(const TrackGraph& g,
                     SameNetLabels& rules,
                     const std::vector<size_t>& path,
                     int source,
                     int target,
                     bool whole_path = true)
{
  std::vector<LabelVia> vias;
  std::vector<LabelRun> before;
  std::vector<LabelRun> wires;
  std::vector<size_t> forward(path.rbegin(), path.rend());
  bool jogged = false;
  size_t last = forward.front();
  for (size_t k = 0; k + 1 < forward.size(); k++) {
    int za, ia, ja, zb, ib, jb;
    g.decode(forward[k], za, ia, ja);
    g.decode(forward[k + 1], zb, ib, jb);
    if (za != zb) {
      vias.push_back(viaBetween(g, forward[k], forward[k + 1]));
      before.push_back(jogged ? LabelRun{}
                              : LabelRun{za,
                                         vertexPoint(g, last),
                                         vertexPoint(g, forward[k])});
      last = forward[k];
      jogged = false;
      continue;
    }
    if (ia != ib) {
      jogged = true;
    }
    wires.push_back(
        LabelRun{za, vertexPoint(g, forward[k]), vertexPoint(g, forward[k + 1])});
  }
  LabelRun after;
  if (!vias.empty() && !jogged) {
    int z, i, j;
    g.decode(forward.back(), z, i, j);
    after = LabelRun{z, vertexPoint(g, last), vertexPoint(g, forward.back())};
  }
  if (whole_path) {
    rules.setPath(wires, vias);
  }
  int n = 0;
  for (size_t a = 0; a < vias.size(); a++) {
    n += !rules.viaAllowed(vias[a]);
    n += rules.sourceAnchored(source)
         && !rules.viaSourceAllowed(
             source, vias[a], a == 0 ? before[0] : LabelRun{});
    n += !rules.viaTargetAllowed(
        target, vias[a], a + 1 == vias.size() ? after : LabelRun{});
    for (size_t b = a + 1; b < vias.size(); b++) {
      n += !rules.viaPairAllowed(
          vias[a], vias[b], b == a + 1 ? before[b] : LabelRun{});
    }
  }
  rules.clearPath();
  return n;
}

// Cost of a returned path that ends at target entry `target`.
Cost pathCost(const Ref& ref,
              const SearchRequest& q,
              const std::vector<size_t>& path,
              int target)
{
  if (path.empty() || target < 0 || q.targets[target].vertex != path.front()) {
    return kInfCost;
  }
  const int s = sourceEntry(q, path.back());
  if (s < 0) {
    return kInfCost;
  }
  std::set<size_t> src;
  for (const auto& [v, c] : q.sources) {
    src.insert(v);
  }
  Cost c = q.sources[s].second;
  for (size_t k = path.size() - 1; k > 0; k--) {
    const Cost e = ref.edge(path[k], path[k - 1], src.count(path[k]) > 0);
    if (e >= kInfCost) {
      return kInfCost;
    }
    c += e;
  }
  return c + q.targets[target].cost;
}

// Cheapest simple path that satisfies every rule, by depth-first
// enumeration of the simple paths with a lower bound on the rest (the
// distances to the targets without rules).
struct Enumeration
{
  const TrackGraph& g;
  const Ref& ref;
  const SearchRequest& q;
  SameNetLabels& rules;
  int64_t step_limit;

  Enumeration(const TrackGraph& graph,
              const Ref& reference,
              const SearchRequest& request,
              SameNetLabels& label_rules,
              int64_t limit)
      : g(graph),
        ref(reference),
        q(request),
        rules(label_rules),
        step_limit(limit)
  {
  }

  std::vector<Cost> rest;  // distance to a target without rules
  std::vector<char> is_source;
  std::vector<char> on_path;
  std::vector<LabelVia> vias;
  Cost best = kInfCost;
  int64_t steps = 0;
  bool complete = true;

  void run()
  {
    const size_t n = g.numVertices();
    is_source.assign(n, 0);
    for (const auto& [v, c] : q.sources) {
      is_source[v] = 1;
    }
    // Backward Dijkstra from the targets.
    rest.assign(n, kInfCost);
    using P = std::pair<Cost, size_t>;
    std::priority_queue<P, std::vector<P>, std::greater<>> heap;
    for (const auto& t : q.targets) {
      if (t.cost < rest[t.vertex]) {
        rest[t.vertex] = t.cost;
        heap.push({t.cost, t.vertex});
      }
    }
    while (!heap.empty()) {
      const auto [d, w] = heap.top();
      heap.pop();
      if (d > rest[w]) {
        continue;
      }
      size_t nb[6];
      const int count = ref.neighbours(w, nb);
      for (int k = 0; k < count; k++) {
        const size_t u = nb[k];
        const Cost e = ref.edge(u, w, is_source[u]);
        if (e < kInfCost && d + e < rest[u]) {
          rest[u] = d + e;
          heap.push({rest[u], u});
        }
      }
    }
    on_path.assign(n, 0);
    std::set<size_t> starts;
    for (const auto& [v, c] : q.sources) {
      starts.insert(v);
    }
    for (const size_t v : starts) {
      const int s = sourceEntry(q, v);
      vias.clear();
      on_path[v] = 1;
      visit(v, q.sources[s].second, s, false, v);
      on_path[v] = 0;
    }
  }

  // `jogged`: a jog since the last via (since the source without a via);
  // `last`: the vertex of the last via on this layer (the source).
  LabelRun runTo(bool jogged, size_t last, size_t v) const
  {
    if (jogged) {
      return {};
    }
    int z, i, j;
    g.decode(v, z, i, j);
    return {z, vertexPoint(g, last), vertexPoint(g, v)};
  }

  void visit(size_t v, Cost cost, int source, bool jogged, size_t last)
  {
    if (++steps > step_limit) {
      complete = false;
      return;
    }
    for (size_t t = 0; t < q.targets.size(); t++) {
      if (q.targets[t].vertex != v || cost + q.targets[t].cost >= best) {
        continue;
      }
      bool ok = true;
      for (size_t a = 0; a < vias.size(); a++) {
        ok = ok
             && rules.viaTargetAllowed(
                 static_cast<int>(t),
                 vias[a],
                 a + 1 == vias.size() ? runTo(jogged, last, v) : LabelRun{});
      }
      if (ok) {
        best = cost + q.targets[t].cost;
      }
    }
    size_t nb[6];
    const int count = ref.neighbours(v, nb);
    // Towards the targets first (insertion sort of at most six entries).
    for (int a = 1; a < count; a++) {
      for (int b = a; b > 0
                      && std::pair(rest[nb[b]], nb[b])
                             < std::pair(rest[nb[b - 1]], nb[b - 1]);
           b--) {
        std::swap(nb[b], nb[b - 1]);
      }
    }
    for (int k = 0; k < count && complete; k++) {
      const size_t w = nb[k];
      if (on_path[w] || rest[w] >= kInfCost) {
        continue;
      }
      const Cost e = ref.edge(v, w, is_source[v]);
      if (e >= kInfCost || cost + e + rest[w] >= best) {
        continue;
      }
      const bool via_step = isVia(g, v, w);
      bool jog_step = false;
      if (via_step) {
        const LabelVia via = viaBetween(g, v, w);
        const LabelRun run = runTo(jogged, last, v);
        bool ok = rules.viaAllowed(via)
                  && !(rules.sourceAnchored(source)
                       && !rules.viaSourceAllowed(
                           source, via, vias.empty() ? run : LabelRun{}));
        for (size_t a = 0; a < vias.size(); a++) {
          ok = ok
               && rules.viaPairAllowed(
                   vias[a], via, a + 1 == vias.size() ? run : LabelRun{});
        }
        if (!ok) {
          continue;
        }
        vias.push_back(via);
      } else {
        int zv, iv, jv, zw, iw, jw;
        g.decode(v, zv, iv, jv);
        g.decode(w, zw, iw, jw);
        jog_step = iv != iw;
      }
      on_path[w] = 1;
      if (via_step) {
        visit(w, cost + e, source, false, w);
      } else {
        visit(w, cost + e, source, jogged || jog_step, last);
      }
      on_path[w] = 0;
      if (via_step) {
        vias.pop_back();
      }
    }
  }
};

uint64_t mix(uint64_t x)
{
  x ^= x >> 33;
  x *= 0xff51afd7ed558ccdULL;
  x ^= x >> 33;
  x *= 0xc4ceb9fe1a85ec53ULL;
  x ^= x >> 33;
  return x;
}

// Pseudo-random rules: every pair of objects closer than `radius` (in x and
// in y) is forbidden with a given percentage; the windows hold every
// position within the radius.
struct HashRules : SameNetLabels
{
  const TrackGraph* g = nullptr;
  const SearchRequest* q = nullptr;
  uint64_t seed = 0;
  Coord radius = 0;
  int fixed_percent = 0;
  int pair_percent = 0;
  int source_percent = 0;
  int target_percent = 0;
  // A forbidden pair is allowed along a straight run with this percentage
  // (shapes joined into one bar by the run's wire).
  int joined_percent = 0;
  // With false, no label type exists (free labels only).
  bool windows = true;
  // Three of four sources have an access path.
  bool anchored_sources = true;

  Point at(const LabelVia& v) const
  {
    const auto [x, y] = g->layers[v.zv].point(v.i, v.j);
    return {x, y};
  }
  Point atVertex(size_t v) const
  {
    const auto [x, y] = g->point(v);
    return {x, y};
  }
  bool near(const Point& a, const Point& b) const
  {
    return std::abs(a.x - b.x) <= radius && std::abs(a.y - b.y) <= radius;
  }
  uint64_t id(const LabelVia& v) const { return g->vertex(v.zv, v.i, v.j); }
  bool draw(uint64_t a, uint64_t b, uint64_t salt, int percent) const
  {
    return static_cast<int>(mix(seed ^ mix(a * 0x9e3779b97f4a7c15ULL + salt)
                                ^ mix(b * 0xc2b2ae3d27d4eb4fULL + 7 * salt))
                            % 100)
           < percent;
  }

  void prepare(const SearchRequest& request) override { q = &request; }
  bool viaAllowed(const LabelVia& via) override
  {
    return !draw(id(via), 0, 1, fixed_percent);
  }
  bool joined(const LabelRun& run, uint64_t a, uint64_t b, uint64_t salt) const
  {
    return run.straight() && draw(a, b, salt + 10, joined_percent);
  }
  bool viaPairAllowed(const LabelVia& a,
                      const LabelVia& b,
                      const LabelRun& run) override
  {
    if (a == b) {
      return false;
    }
    if (!near(at(a), at(b))) {
      return true;
    }
    const uint64_t lo = std::min(id(a), id(b));
    const uint64_t hi = std::max(id(a), id(b));
    return !draw(lo, hi, 2, pair_percent) || joined(run, lo, hi, 2);
  }
  bool sourceAnchored(int source) override
  {
    return source >= 0 && anchored_sources && !draw(source, 0, 3, 25);
  }
  bool viaSourceAllowed(int source,
                        const LabelVia& via,
                        const LabelRun& run) override
  {
    if (!sourceAnchored(source)
        || !near(atVertex(q->sources[source].first), at(via))) {
      return true;
    }
    return !draw(source, id(via), 4, source_percent)
           || joined(run, source, id(via), 4);
  }
  bool viaTargetAllowed(int target,
                        const LabelVia& via,
                        const LabelRun& run) override
  {
    if (target < 0 || !near(atVertex(q->targets[target].vertex), at(via))) {
      return true;
    }
    return !draw(target, id(via), 5, target_percent)
           || joined(run, target, id(via), 5);
  }
  bool viaReaches(const LabelVia& via, int z, int i, int j) override
  {
    if (!windows) {
      return false;
    }
    const auto [x, y] = g->layers[z].point(i, j);
    const Point p{x, y};
    const Point origin = at(via);
    if (near(p, origin)) {
      return true;
    }
    Rect box{origin.x, origin.y, origin.x, origin.y};
    bool any = false;
    for (size_t t = 0; t < q->targets.size(); t++) {
      if (!viaTargetAllowed(static_cast<int>(t), via, LabelRun{})) {
        const Point tp = atVertex(q->targets[t].vertex);
        box = box.hull(Rect{tp.x, tp.y, tp.x, tp.y});
        any = true;
      }
    }
    return any && box.bloated(radius, radius).contains(p);
  }
  bool sourceReaches(int source, int z, int i, int j) override
  {
    if (!windows || !sourceAnchored(source)) {
      return false;
    }
    const auto [x, y] = g->layers[z].point(i, j);
    return near(Point{x, y}, atVertex(q->sources[source].first));
  }
};

struct Case
{
  TrackGraph g;
  FastGrid f;
  TestOracle legality;
  Region region;
  SearchRequest q;
  std::vector<std::vector<uint8_t>> spread_tiles;
  int tile = 1;
  Coord span = 0;
};

// A random search instance with blockages, removable shapes, rip-up mode,
// wire spreading and, with `modern`, a corridor price and discounted runs.
// `size`: 0 = a few dozen vertices (for the enumeration), 1 = as
// BonnRouteCoreTest.
void makeCase(std::mt19937& rng, int size, bool modern, Case& c)
{
  TrackGraph& g = c.g;
  const int Z = 2 + rng() % (size == 0 ? 2 : 3);
  const int span = size == 0 ? 60 + rng() % 90 : 200 + rng() % 400;
  c.span = span;
  std::vector<std::vector<Coord>> tr(Z);
  for (int z = 0; z < Z; z++) {
    const int pitch = 20 + rng() % 30;
    const int off = rng() % pitch;
    for (int x = off; x < span; x += pitch + (rng() % 5 == 0 ? rng() % 30 : 0)) {
      tr[z].push_back(x);
    }
    if (tr[z].empty()) {
      tr[z].push_back(off);
    }
  }
  g.layers.resize(Z);
  for (int z = 0; z < Z; z++) {
    TrackLayer& l = g.layers[z];
    l.horizontal = (z % 2) == 0;
    l.tracks = tr[z];
    std::vector<Coord> pos;
    if (z > 0) {
      pos.insert(pos.end(), tr[z - 1].begin(), tr[z - 1].end());
    }
    if (z + 1 < Z) {
      pos.insert(pos.end(), tr[z + 1].begin(), tr[z + 1].end());
    }
    std::sort(pos.begin(), pos.end());
    pos.erase(std::unique(pos.begin(), pos.end()), pos.end());
    l.positions = pos;
    l.jogs = rng() % 3 != 0;
    l.jog_factor = 1 + rng() % 5;
  }
  if (modern) {
    g.wire_unit = 4;
    for (TrackLayer& l : g.layers) {
      l.jog_factor *= 4;
    }
  }
  for (int z = 0; z + 1 < Z; z++) {
    g.via_cost.push_back((10 + rng() % 120) * g.wire_unit);
  }
  const int tile = 40 + rng() % 200;
  c.tile = tile;
  auto tf = [&](Coord x) { return x / tile; };
  g.finalize(tf, tf);
  const int T = span / tile + 1;
  g.tiles_x = g.tiles_y = T;
  FastGrid& f = c.f;
  f.init(&g, 2);
  c.legality.grid = &f;
  f.setOracle(&c.legality);
  const double pfix = (rng() % 20) / 100.0;
  const double prout = (rng() % 15) / 100.0;
  std::uniform_real_distribution<double> u(0, 1);
  for (size_t v = 0; v < g.numVertices(); v++) {
    for (int t = 0; t < 2; t++) {
      for (int k = 0; k <= kViaDownPad; k++) {
        if (u(rng) < pfix) {
          f.setLevel(v, (Kind) k, t, kNotRemovable);
        } else if (u(rng) < prout) {
          f.setLevel(v, (Kind) k, t, 1 + rng() % kMaxRemovableLevel);
        }
      }
    }
    for (const Kind e : {kWireEdge, kJogEdge}) {
      if (u(rng) < 0.04) {
        f.setEdgeQuery(v, e, true);
        c.legality.edges[{v, e}]
            = u(rng) < 0.5 ? kNotRemovable : 1 + rng() % kMaxRemovableLevel;
      }
    }
    if (u(rng) < 0.05) {
      f.bumpHistory(v);
    }
  }
  Region& reg = c.region;
  reg.init(Z, T, T);
  const bool full = rng() % 3 != 0;
  const bool corridor = modern && rng() % 2;
  for (int z = 0; z < Z; z++) {
    for (int x = 0; x < T; x++) {
      for (int y = 0; y < T; y++) {
        if (full || u(rng) < 0.8) {
          if (corridor && rng() % 3 == 0) {
            reg.allowWidened(z, x, y);
          } else {
            reg.allow(z, x, y);
          }
        }
      }
    }
  }
  SearchRequest& q = c.q;
  q.net = rng() % 3;
  q.region = &reg;
  q.use_intervals = false;
  q.corridor_cost_percent = corridor ? 1 + static_cast<int>(rng() % 300) : 0;
  q.ripup = rng() % 2;
  q.ripup_cost = 50 + rng() % 500;
  q.max_ripup_level = 1 + rng() % kMaxRemovableLevel;
  q.wire_type = rng() % 3;
  if (rng() % 2) {
    c.spread_tiles.assign(Z, std::vector<uint8_t>(size_t(T) * T, 0));
    for (auto& layer_tiles : c.spread_tiles) {
      for (auto& tile_flag : layer_tiles) {
        tile_flag = rng() % 2;
      }
    }
    q.spread_tiles = &c.spread_tiles;
    q.spread_cost = (modern ? 4 : 1) * (1 + rng() % 60);
  }
  if (modern) {
    q.discount_rate = 3;
    const int discounts = rng() % 6;
    for (int d = 0; d < discounts; d++) {
      const int z = rng() % Z;
      const TrackLayer& l = g.layers[z];
      const int i = rng() % l.numTracks();
      const int jlo = rng() % l.numPositions();
      const int jhi
          = std::min(l.numPositions() - 1, jlo + 1 + (int) (rng() % 40));
      q.discounts.push_back({z, i, jlo, jhi});
    }
  }
  const int ns = 1 + rng() % 4;
  const int nt = 1 + rng() % 5;
  auto rv = [&]() { return (size_t) (rng() % g.numVertices()); };
  for (int s = 0; s < ns; s++) {
    // Now and then a second entry at the vertex of the previous one.
    const size_t v = s > 0 && rng() % 4 == 0 ? q.sources.back().first : rv();
    q.sources.push_back({v, (Cost) (rng() % 3 == 0 ? rng() % 100 : 0)});
  }
  for (int t = 0; t < nt; t++) {
    const size_t v
        = t > 0 && rng() % 4 == 0 ? q.targets.back().vertex : rv();
    int z, i, j;
    g.decode(v, z, i, j);
    const auto [x, y] = g.layers[z].point(i, j);
    q.targets.push_back({v, (Cost) (rng() % 100), t});
    q.target_boxes.push_back({x, y, x, y, z, z, q.targets.back().cost});
  }
}

int failures = 0;

void fail(const char* what, int test, int c)
{
  if (++failures <= 20) {
    printf("FAIL %s: test %d case %d\n", what, test, c);
  }
}

// A. No rule mapped.
void testNoRules(int cases)
{
  int64_t searches = 0;
  int64_t found = 0;
  int64_t anchored = 0;
  for (int c = 0; c < cases; c++) {
    std::mt19937 rng(1000 + c);
    Case k;
    makeCase(rng, 1, c % 2 == 1, k);
    // Rules that forbid nothing (all percentages 0). Cases 0, 1 mod 4: no
    // label type at all; cases 2, 3 mod 4: vias and access paths of sources
    // are label types with windows.
    HashRules rules;
    rules.g = &k.g;
    rules.seed = c;
    rules.radius = 60;
    rules.windows = c % 4 >= 2;
    rules.anchored_sources = rules.windows;
    PathSearch plain_search(k.g, k.f);
    const SearchResult plain = plain_search.run(k.q);
    k.q.same_net_labels = &rules;
    k.q.same_net_label_mode = 2;
    k.q.same_net_label_effort = 0;
    PathSearch search(k.g, k.f);
    const SearchResult r = search.run(k.q);
    searches++;
    if (plain.found != r.found || (plain.found && plain.cost != r.cost)
        || (plain.found && plain.path != r.path)) {
      fail("no rules: result differs from the plain search", 0, c);
      continue;
    }
    if (!plain.found) {
      continue;
    }
    found++;
    anchored += search.labelStatistics().anchored_nodes;
    if (r.plain_violations != 0 || r.label_cost != plain.cost
        || r.label_outcome != SearchResult::kLabelsNotBetter) {
      fail("no rules: label search cost differs from the plain cost", 0, c);
      printf("  plain %lld label %lld outcome %d violations %d\n",
             (long long) plain.cost,
             (long long) r.label_cost,
             (int) r.label_outcome,
             r.plain_violations);
    }
  }
  printf("A no rules: %lld searches, %lld with a path, %lld anchored labels\n",
         (long long) searches,
         (long long) found,
         (long long) anchored);
  if (found < cases / 4 || anchored == 0) {
    fail("no rules: too few paths or no anchored label", 0, -1);
  }
}

struct Tally
{
  int64_t cases = 0;
  int64_t found = 0;
  int64_t violating = 0;
  int64_t resolved = 0;
  int64_t improved = 0;
  int64_t no_progression = 0;
  int64_t repeated = 0;
  int64_t not_better = 0;
  int64_t enumerated = 0;
  int64_t enumeration_limit = 0;
  int64_t equal_to_enumeration = 0;
  int64_t costlier = 0;
  // Clean plain paths that violate the rules without the path's own metal.
  int64_t joined_by_path = 0;
};

// Checks one search with rules against the enumeration; `mode` as
// SearchRequest::same_net_label_mode.
template <typename PathClean>
void checkAgainstEnumeration(Case& k,
                             SameNetLabels& rules,
                             int mode,
                             int test,
                             int c,
                             Tally& tally,
                             PathClean&& path_clean)
{
  Ref ref{k.g, k.f, k.q};
  k.q.same_net_labels = nullptr;
  PathSearch plain_search(k.g, k.f);
  const SearchResult plain = plain_search.run(k.q);
  k.q.same_net_labels = &rules;
  k.q.same_net_label_mode = mode;
  k.q.same_net_label_effort = 0;
  PathSearch search(k.g, k.f);
  const SearchResult r = search.run(k.q);
  tally.cases++;
  if (plain.found != r.found) {
    fail("found differs from the plain search", test, c);
    return;
  }
  // The enumeration needs the rules prepared for this request.
  rules.prepare(k.q);
  Enumeration all(k.g, ref, k.q, rules, 3000000);
  all.run();
  if (!all.complete) {
    tally.enumeration_limit++;
  } else {
    tally.enumerated++;
  }
  if (!plain.found) {
    if (all.complete && all.best < kInfCost) {
      fail("enumeration finds a path, the plain search none", test, c);
    }
    return;
  }
  tally.found++;
  const int plain_source = sourceEntry(k.q, plain.path.back());
  const int plain_target = targetEntryOfId(k.q, plain.target_id);
  const int plain_strict
      = strictViolations(k.g, rules, plain.path, plain_source, plain_target);
  if (r.plain_violations != plain_strict || r.plain_cost != plain.cost) {
    fail("violations of the plain path", test, c);
  }
  // Shape rules (test 2): the check of the whole plain path agrees with the
  // shapes written out.
  if (test == 2
      && (plain_strict == 0) != path_clean(plain, plain_source, plain_target)) {
    fail("check of the plain path differs from the shapes", test, c);
  }
  if (plain_strict > 0) {
    tally.violating++;
  }
  const int target = targetEntryOfId(k.q, r.target_id);
  const int source = sourceEntry(k.q, r.path.back());
  const Cost recomputed = pathCost(ref, k.q, r.path, target);
  if (recomputed != r.cost || r.path.front() != r.target_vertex) {
    fail("cost of the returned path", test, c);
  }
  const int strict = strictViolations(k.g, rules, r.path, source, target);
  std::vector<size_t> sorted = r.path;
  std::sort(sorted.begin(), sorted.end());
  if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) {
    fail("the returned path repeats a vertex", test, c);
  }
  switch (r.label_outcome) {
    case SearchResult::kLabelsClean:
      if (plain_strict != 0 || r.path != plain.path || mode != 1
          || !path_clean(r, source, target)) {
        fail("clean outcome", test, c);
      }
      break;
    case SearchResult::kLabelsResolved:
      tally.resolved++;
      if (strict != 0 || plain_strict == 0 || r.cost < plain.cost
          || r.cost != r.label_cost || !path_clean(r, source, target)) {
        fail("resolved path violates a rule", test, c);
      }
      break;
    case SearchResult::kLabelsImproved:
      tally.improved++;
      if (strict >= plain_strict || strict == 0 || r.cost != r.label_cost) {
        fail("improved path", test, c);
      }
      break;
    case SearchResult::kLabelsNoProgression:
      tally.no_progression++;
      if (r.path != plain.path || r.cost != plain.cost) {
        fail("plain path kept without a progression", test, c);
      }
      break;
    case SearchResult::kLabelsRepeatedVertex:
      tally.repeated++;
      if (r.path != plain.path || r.cost != plain.cost) {
        fail("plain path kept after a repeated vertex", test, c);
      }
      break;
    case SearchResult::kLabelsNotBetter:
      tally.not_better++;
      if (r.path != plain.path || r.cost != plain.cost) {
        fail("plain path kept when the label path is no better", test, c);
      }
      break;
    default:
      fail("unexpected outcome", test, c);
  }
  const bool searched = r.label_outcome != SearchResult::kLabelsClean;
  if (searched && r.label_cost < kInfCost && r.label_cost < plain.cost) {
    fail("label search cheaper than the plain search", test, c);
  }
  if (!all.complete) {
    return;
  }
  // Enumeration: the cheapest simple path that satisfies every rule.
  if (r.label_outcome == SearchResult::kLabelsClean) {
    // The enumeration applies the rules without the path's own metal: a
    // plain path clean only with its own metal can be cheaper.
    const bool joined = strictViolations(
                            k.g, rules, plain.path, plain_source, plain_target, false)
                        > 0;
    if (joined ? all.best < plain.cost : all.best != plain.cost) {
      fail("clean plain path is not the enumeration's optimum", test, c);
    }
    (joined ? tally.joined_by_path : tally.equal_to_enumeration)++;
    return;
  }
  // The label search optimises over progressions, a relaxation: its cost
  // never exceeds the enumeration's.
  if (r.label_cost > all.best) {
    fail("label search costlier than the enumeration", test, c);
    printf("  label %lld enumeration %lld plain %lld outcome %d\n",
           (long long) r.label_cost,
           (long long) all.best,
           (long long) plain.cost,
           (int) r.label_outcome);
  }
  if (r.label_outcome == SearchResult::kLabelsResolved
      || (r.label_outcome == SearchResult::kLabelsNotBetter
          && plain_strict == 0)) {
    // A simple path without violations: it is the optimum.
    if (r.label_cost != all.best) {
      fail("accepted path differs from the enumeration's optimum", test, c);
      printf("  label %lld enumeration %lld plain %lld\n",
             (long long) r.label_cost,
             (long long) all.best,
             (long long) plain.cost);
    }
    tally.equal_to_enumeration++;
    tally.costlier += r.label_cost > plain.cost;
  }
  if (r.label_outcome == SearchResult::kLabelsNoProgression
      && all.best < kInfCost) {
    fail("enumeration finds a path, the label search none", test, c);
  }
}

// F. Mode 3 (observation) on the case of a B or C check: the returned path
// is the plain path, its outcome says whether it violates a rule, and no
// label search runs. With `shape_rules` (diagnostics on), a violating path
// has at least one recorded conflicting pair.
int64_t observed_paths = 0;
void checkObservation(Case& k,
                      SameNetLabels& rules,
                      const SameNetLabelRules* shape_rules,
                      int test,
                      int c)
{
  k.q.same_net_labels = nullptr;
  PathSearch plain_search(k.g, k.f);
  const SearchResult plain = plain_search.run(k.q);
  k.q.same_net_labels = &rules;
  k.q.same_net_label_mode = 3;
  PathSearch search(k.g, k.f);
  const SearchResult r = search.run(k.q);
  if (r.found != plain.found || r.path != plain.path
      || r.cost != plain.cost) {
    fail("observation changed the path", test, c);
    return;
  }
  if (search.labelStatistics().label_searches != 0) {
    fail("observation ran a label search", test, c);
  }
  if (!plain.found) {
    return;
  }
  rules.prepare(k.q);
  const int strict = strictViolations(k.g,
                                      rules,
                                      plain.path,
                                      sourceEntry(k.q, plain.path.back()),
                                      targetEntryOfId(k.q, plain.target_id));
  const uint8_t expected = strict > 0 ? SearchResult::kLabelsObserved
                                      : SearchResult::kLabelsClean;
  if (r.label_outcome != expected || r.plain_violations != strict) {
    fail("observation outcome", test, c);
  }
  if (strict > 0) {
    observed_paths++;
    if (shape_rules != nullptr && shape_rules->conflictPairs().empty()) {
      fail("observed path without a recorded conflicting pair", test, c);
    }
  }
}

void printTally(const char* name, const Tally& t)
{
  printf(
      "%s: %lld cases, %lld with a path, %lld plain paths with violations; "
      "label search: %lld resolved, %lld improved, %lld without "
      "progression, %lld repeated vertex, %lld no better; enumeration "
      "complete in %lld (limit in %lld), cost equal in %lld (%lld above "
      "the plain cost); %lld plain paths clean only with their own "
      "metal\n",
      name,
      (long long) t.cases,
      (long long) t.found,
      (long long) t.violating,
      (long long) t.resolved,
      (long long) t.improved,
      (long long) t.no_progression,
      (long long) t.repeated,
      (long long) t.not_better,
      (long long) t.enumerated,
      (long long) t.enumeration_limit,
      (long long) t.equal_to_enumeration,
      (long long) t.costlier,
      (long long) t.joined_by_path);
}

// B. Pseudo-random rules against the enumeration.
void testHashRules(int cases)
{
  Tally tally;
  for (int c = 0; c < cases; c++) {
    std::mt19937 rng(50000 + c);
    Case k;
    makeCase(rng, 0, c % 3 == 2, k);
    HashRules rules;
    rules.g = &k.g;
    rules.seed = 77 * c + 1;
    rules.radius = 10 + rng() % 50;
    rules.fixed_percent = rng() % 3 == 0 ? rng() % 25 : 0;
    rules.pair_percent = rng() % 80;
    rules.source_percent = rng() % 2 ? rng() % 80 : 0;
    rules.target_percent = rng() % 2 ? rng() % 80 : 0;
    rules.joined_percent = (c / 2) % 2 == 1 ? 50 : 0;
    checkAgainstEnumeration(k,
                            rules,
                            1 + c % 2,
                            1,
                            c,
                            tally,
                            [](const SearchResult&, int, int) { return true; });
    if (c % 4 == 3) {
      checkObservation(k, rules, nullptr, 1, c);
    }
  }
  printTally("B hash rules", tally);
  if (tally.resolved < cases / 50 || tally.costlier < cases / 100
      || tally.enumerated < cases / 2) {
    fail("hash rules: too few resolved or enumerated cases", 1, -1);
  }
}

// C. The rule model on shapes.
// A shape of the test's own bookkeeping: (shape-grid layer, placed shape).
using Placed = std::pair<int, PlacedShape>;

bool rectsTouch(const Rect& a, const Rect& b)
{
  return a.xlo <= b.xhi && b.xlo <= a.xhi && a.ylo <= b.yhi && b.ylo <= a.yhi;
}

// The notch-fillable exemption of the case (SameNetLabelRules::
// setNotchFillable): the minimum width per shape-grid layer, empty for none,
// and the pairs it exempted.
std::vector<Coord> notch_min_width;
int64_t notch_exempted = 0;
// Diagonal metal pairs that violate only corner or side rules (no conflict).
int64_t diagonal_without_spacing = 0;

// A metal pair with a gap in x or in y, an overlap of at least the minimum
// width along the gap, that violates only the spacing requirement.
bool notchFillableReference(const ShapeClassTable& classes,
                            int layer,
                            const PlacedShape& a,
                            const PlacedShape& b)
{
  if (layer >= static_cast<int>(notch_min_width.size())
      || notch_min_width[layer] <= 0 || classes.layer(layer).via_layer) {
    return false;
  }
  const Coord gap_x = std::max(b.rect.xlo - a.rect.xhi, a.rect.xlo - b.rect.xhi);
  const Coord gap_y = std::max(b.rect.ylo - a.rect.yhi, a.rect.ylo - b.rect.yhi);
  Coord overlap = 0;
  if (gap_x > 0 && gap_y < 0) {
    overlap = -gap_y;
  } else if (gap_y > 0 && gap_x < 0) {
    overlap = -gap_x;
  }
  return overlap > 0 && overlap >= notch_min_width[layer]
         && violationMask(classes, a, b) == kViolSpacing;
}

// The rule between two shapes, written out for the test.
bool shapesConflict(const ShapeClassTable& classes,
                    int layer_a,
                    const PlacedShape& a,
                    int layer_b,
                    const PlacedShape& b)
{
  if (layer_a != layer_b) {
    return false;
  }
  if (classes.layer(layer_a).via_layer) {
    return !(a.rect == b.rect) && shapesViolate(classes, a, b);
  }
  if (rectsTouch(a.rect, b.rect)) {
    return false;
  }
  // Diagonal pieces (apart in x and in y): the spacing requirement only.
  const bool apart_x = a.rect.xhi < b.rect.xlo || b.rect.xhi < a.rect.xlo;
  const bool apart_y = a.rect.yhi < b.rect.ylo || b.rect.yhi < a.rect.ylo;
  if (apart_x && apart_y) {
    const uint32_t mask = violationMask(classes, a, b);
    diagonal_without_spacing += mask != 0 && (mask & kViolSpacing) == 0;
    return (mask & kViolSpacing) != 0;
  }
  if (!shapesViolate(classes, a, b)) {
    return false;
  }
  if (notchFillableReference(classes, layer_a, a, b)) {
    notch_exempted++;
    return false;
  }
  return true;
}

Point viaPointOf(const TrackGraph& g, const LabelVia& via)
{
  const auto [x, y] = g.layers[via.zv].point(via.i, via.j);
  return {x, y};
}

void viaPlaced(const TrackGraph& g,
               const WireType& type,
               const LabelVia& via,
               std::vector<Placed>& out)
{
  const ViaModel& m = type.via[via.zv];
  const auto [x, y] = g.layers[via.zv].point(via.i, via.j);
  const Point p{x, y};
  out.push_back({wiringGridLayer(via.zv),
                 PlacedShape{m.bottom.rect.translated(p), m.bottom.cls, 3}});
  out.push_back({viaGridLayer(via.zv),
                 PlacedShape{m.cut.rect.translated(p), m.cut.cls, 3}});
  out.push_back({wiringGridLayer(via.zv + 1),
                 PlacedShape{m.top.rect.translated(p), m.top.cls, 3}});
}

// The bar of a straight run, written out: the wire type's square model
// swept along the run; metal on its layer that touches the wire and stays
// inside its band across the track is one piece with it.
struct RunBar
{
  int layer = -1;
  Rect wire;
  bool horizontal = true;
};

RunBar runBar(const TrackGraph& g, const WireType& type, const LabelRun& run)
{
  RunBar bar;
  if (!run.straight()) {
    return bar;
  }
  const Rect& m = type.preferred[run.z].rect;
  bar.layer = wiringGridLayer(run.z);
  bar.horizontal = g.layers[run.z].horizontal;
  bar.wire = Rect{std::min(run.from.x, run.to.x) + m.xlo,
                  std::min(run.from.y, run.to.y) + m.ylo,
                  std::max(run.from.x, run.to.x) + m.xhi,
                  std::max(run.from.y, run.to.y) + m.yhi};
  return bar;
}

bool inBar(const RunBar& bar, int layer, const Rect& r)
{
  if (layer != bar.layer || !rectsTouch(r, bar.wire)) {
    return false;
  }
  return bar.horizontal ? r.ylo >= bar.wire.ylo && r.yhi <= bar.wire.yhi
                        : r.xlo >= bar.wire.xlo && r.xhi <= bar.wire.xhi;
}

int64_t bar_exempted = 0;

// The gap rule, written out: two metal shapes that face each other across a
// gap (in x with an overlap in y, or the converse) are one polygon when
// every unit cell of the gap's rectangle lies in a shape of `cover` on
// their layer or in the bar's wire.
int64_t gap_exempted = 0;

bool gapCoveredReference(const ShapeClassTable& classes,
                         const int layer,
                         const Rect& a,
                         const Rect& b,
                         const std::vector<Placed>& cover,
                         const RunBar& bar)
{
  if (classes.layer(layer).via_layer) {
    return false;
  }
  const Coord gx = std::max(b.xlo - a.xhi, a.xlo - b.xhi);
  const Coord gy = std::max(b.ylo - a.yhi, a.ylo - b.yhi);
  Rect gap;
  if (gx > 0 && gy < 0) {
    gap = Rect{std::min(a.xhi, b.xhi),
               std::max(a.ylo, b.ylo),
               std::max(a.xlo, b.xlo),
               std::min(a.yhi, b.yhi)};
  } else if (gy > 0 && gx < 0) {
    gap = Rect{std::max(a.xlo, b.xlo),
               std::min(a.yhi, b.yhi),
               std::min(a.xhi, b.xhi),
               std::max(a.ylo, b.ylo)};
  } else {
    return false;
  }
  for (Coord x = gap.xlo; x < gap.xhi; x++) {
    for (Coord y = gap.ylo; y < gap.yhi; y++) {
      auto holds = [&](const Rect& r) {
        return r.xlo <= x && x + 1 <= r.xhi && r.ylo <= y && y + 1 <= r.yhi;
      };
      bool in = bar.layer == layer && holds(bar.wire);
      for (const Placed& p : cover) {
        in = in || (p.first == layer && holds(p.second.rect));
      }
      if (!in) {
        return false;
      }
    }
  }
  return true;
}

const std::vector<Placed> kNoCover;

bool anyConflict(const ShapeClassTable& classes,
                 const std::vector<Placed>& a,
                 const std::vector<Placed>& b,
                 const RunBar& bar = RunBar{},
                 const std::vector<Placed>& cover = kNoCover)
{
  for (const Placed& x : a) {
    for (const Placed& y : b) {
      if (!shapesConflict(classes, x.first, x.second, y.first, y.second)) {
        continue;
      }
      if (inBar(bar, x.first, x.second.rect)
          && inBar(bar, y.first, y.second.rect)) {
        bar_exempted++;
        continue;
      }
      if (gapCoveredReference(
              classes, x.first, x.second.rect, y.second.rect, cover, bar)) {
        gap_exempted++;
        continue;
      }
      return true;
    }
  }
  return false;
}

std::vector<Placed> joinedShapes(const std::vector<Placed>& a,
                                 const std::vector<Placed>& b,
                                 const std::vector<Placed>& c = kNoCover)
{
  std::vector<Placed> out = a;
  out.insert(out.end(), b.begin(), b.end());
  out.insert(out.end(), c.begin(), c.end());
  return out;
}

void testShapeRules(int cases)
{
  Tally tally;
  int64_t window_checks = 0;
  int64_t pair_conflicts = 0;
  int64_t source_conflicts = 0;
  int64_t target_conflicts = 0;
  int64_t static_conflicts = 0;
  int64_t run_checks = 0;
  bar_exempted = 0;
  gap_exempted = 0;
  for (int c = 0; c < cases; c++) {
    std::mt19937 rng(90000 + c);
    Case k;
    makeCase(rng, 0, false, k);
    const TrackGraph& g = k.g;
    const int Z = g.numLayers();
    ShapeClassTable classes;
    classes.setLayers(test::randomRules(rng, Z, true));
    WireTypeGeometry geometry;
    geometry.name = "default";
    for (int z = 0; z < Z; z++) {
      geometry.width.push_back(test::randomInt(rng, 6, 12));
    }
    for (int z = 0; z + 1 < Z; z++) {
      WireTypeGeometry::Via via;
      via.valid = true;
      const Coord a = test::randomInt(rng, 3, 9);
      const Coord b = test::randomInt(rng, 3, 9);
      const Coord cut = test::randomInt(rng, 2, 4);
      via.bottom = {-a, -b, a, b};
      via.cut = {-cut, -cut, cut, cut};
      via.top = {-b, -a, b, a};
      geometry.via.push_back(via);
    }
    const WireType type = makeWireType(geometry, classes);
    SameNetLabelRules rules(classes, g, type);
    // Cases 2, 3 mod 4: notch-fillable pairs are no conflict.
    notch_min_width.clear();
    if ((c / 2) % 2 == 1) {
      notch_min_width.assign(classes.numLayers(), 0);
      for (int z = 0; z < Z; z++) {
        notch_min_width[wiringGridLayer(z)] = test::randomInt(rng, 2, 8);
      }
      rules.setNotchFillable(notch_min_width);
    }
    // Shapes of the net outside the search.
    std::vector<Placed> fixed;
    for (int n = rng() % 6; n > 0; n--) {
      const int z = rng() % Z;
      const int layer = wiringGridLayer(z);
      const Coord x = test::randomInt(rng, 0, k.span);
      const Coord y = test::randomInt(rng, 0, k.span);
      const Rect rect{x,
                      y,
                      x + test::randomInt(rng, 4, 30),
                      y + test::randomInt(rng, 4, 30)};
      const ClassId cls = classes.classify(layer, rect, ShapeRole::kFixed);
      rules.addStaticShape(layer, rect, cls);
      fixed.push_back({layer, PlacedShape{rect, cls, 3}});
    }
    // Wires of earlier connections: bars along the layer's direction at a
    // vertex, often wide enough to hold the via pads beside them.
    for (int n = rng() % 8; n > 0; n--) {
      const int z = rng() % Z;
      const TrackLayer& l = g.layers[z];
      const auto [x, y] = l.point(rng() % l.numTracks(), rng() % l.numPositions());
      const Coord half = test::randomInt(rng, 3, 10);
      const Coord lo = test::randomInt(rng, 0, 40);
      const Coord hi = test::randomInt(rng, 0, 40);
      const Rect rect = l.horizontal
                            ? Rect{x - lo, y - half, x + hi, y + half}
                            : Rect{x - half, y - lo, x + half, y + hi};
      const int layer = wiringGridLayer(z);
      const ClassId cls
          = classes.classify(layer, rect, ShapeRole::kPreferredWire);
      rules.addStaticShape(layer, rect, cls);
      fixed.push_back({layer, PlacedShape{rect, cls, 3}});
    }
    // Access paths: a pad near the vertex of some sources and targets.
    std::vector<size_t> target_vertices;
    for (const auto& t : k.q.targets) {
      target_vertices.push_back(t.vertex);
    }
    rules.setEntries(static_cast<int>(k.q.sources.size()), target_vertices);
    std::vector<std::vector<Placed>> source_shapes(k.q.sources.size());
    std::vector<std::vector<Placed>> target_shapes(k.q.targets.size());
    auto pad_near = [&](size_t v, std::vector<Placed>& out) {
      int z, i, j;
      g.decode(v, z, i, j);
      const auto [x, y] = g.layers[z].point(i, j);
      const int layer = wiringGridLayer(z);
      const Coord dx = test::randomInt(rng, -30, 30);
      const Coord dy = test::randomInt(rng, -30, 30);
      const Coord a = test::randomInt(rng, 3, 9);
      const Coord b = test::randomInt(rng, 3, 9);
      const Rect rect{x + dx - a, y + dy - b, x + dx + a, y + dy + b};
      const ClassId cls = classes.classify(layer, rect, ShapeRole::kViaPad);
      out.push_back({layer, PlacedShape{rect, cls, 3}});
    };
    for (size_t s = 0; s < k.q.sources.size(); s++) {
      if (rng() % 3 != 0) {
        pad_near(k.q.sources[s].first, source_shapes[s]);
        for (const Placed& p : source_shapes[s]) {
          rules.addSourceShape(static_cast<int>(s),
                               p.first,
                               p.second.rect,
                               p.second.cls);
        }
      }
    }
    for (size_t t = 0; t < k.q.targets.size(); t++) {
      if (rng() % 3 != 0) {
        pad_near(k.q.targets[t].vertex, target_shapes[t]);
        for (const Placed& p : target_shapes[t]) {
          rules.addTargetShape(static_cast<int>(t),
                               p.first,
                               p.second.rect,
                               p.second.cls);
        }
      }
    }
    // Every via of the track graph.
    std::vector<LabelVia> vias;
    for (int z = 0; z + 1 < Z; z++) {
      const TrackLayer& l = g.layers[z];
      for (int i = 0; i < l.numTracks(); i++) {
        for (int j = 0; j < l.numPositions(); j++) {
          if (l.up_track[j] >= 0 && l.up_pos[i] >= 0) {
            vias.push_back({z, i, j});
          }
        }
      }
    }
    // The vertices from which a via is placed: its lower and upper vertex.
    auto ends = [&](const LabelVia& via, int out[2][3]) {
      const TrackLayer& l = g.layers[via.zv];
      out[0][0] = via.zv;
      out[0][1] = via.i;
      out[0][2] = via.j;
      out[1][0] = via.zv + 1;
      out[1][1] = l.up_track[via.j];
      out[1][2] = l.up_pos[via.i];
    };
    // The answers equal the rule written out shape by shape, and the
    // windows hold every position at which a rule can be violated.
    for (const LabelVia& a : vias) {
      std::vector<Placed> sa;
      viaPlaced(g, type, a, sa);
      const bool fixed_conflict
          = anyConflict(classes, sa, fixed, RunBar{}, fixed);
      static_conflicts += fixed_conflict;
      if (rules.viaAllowed(a) == fixed_conflict) {
        fail("viaAllowed differs from the shapes", 2, c);
      }
      for (size_t s = 0; s < source_shapes.size(); s++) {
        const std::vector<Placed> cover
            = joinedShapes(fixed, source_shapes[s]);
        const bool conflict
            = anyConflict(classes, sa, source_shapes[s], RunBar{}, cover);
        source_conflicts += conflict;
        if (rules.viaSourceAllowed(static_cast<int>(s), a, LabelRun{})
                == conflict
            || rules.sourceAnchored(static_cast<int>(s))
                   == source_shapes[s].empty()) {
          fail("viaSourceAllowed differs from the shapes", 2, c);
        }
        {
          int z, i, j;
          g.decode(k.q.sources[s].first, z, i, j);
          const Point pa = viaPointOf(g, a);
          const Point ps = vertexPoint(g, k.q.sources[s].first);
          if ((z == a.zv || z == a.zv + 1)
              && (g.layers[z].horizontal ? pa.y == ps.y : pa.x == ps.x)) {
            const LabelRun run{z, ps, pa};
            run_checks++;
            if (rules.viaSourceAllowed(static_cast<int>(s), a, run)
                == anyConflict(classes,
                               sa,
                               source_shapes[s],
                               runBar(g, type, run),
                               cover)) {
              fail("viaSourceAllowed along a run differs from the shapes", 2, c);
            }
          }
        }
        if (conflict) {
          int e[2][3];
          ends(a, e);
          for (int side = 0; side < 2; side++) {
            window_checks++;
            if (!rules.sourceReaches(
                    static_cast<int>(s), e[side][0], e[side][1], e[side][2])) {
              fail("source window misses a conflicting via", 2, c);
            }
          }
        }
      }
      for (size_t t = 0; t < target_shapes.size(); t++) {
        const std::vector<Placed> cover
            = joinedShapes(fixed, target_shapes[t]);
        const bool conflict
            = anyConflict(classes, sa, target_shapes[t], RunBar{}, cover);
        target_conflicts += conflict;
        if (rules.viaTargetAllowed(static_cast<int>(t), a, LabelRun{})
            == conflict) {
          fail("viaTargetAllowed differs from the shapes", 2, c);
        }
        {
          int z, i, j;
          g.decode(k.q.targets[t].vertex, z, i, j);
          const Point pa = viaPointOf(g, a);
          const Point pt = vertexPoint(g, k.q.targets[t].vertex);
          if ((z == a.zv || z == a.zv + 1)
              && (g.layers[z].horizontal ? pa.y == pt.y : pa.x == pt.x)) {
            const LabelRun run{z, pa, pt};
            run_checks++;
            if (rules.viaTargetAllowed(static_cast<int>(t), a, run)
                == anyConflict(classes,
                               sa,
                               target_shapes[t],
                               runBar(g, type, run),
                               cover)) {
              fail("viaTargetAllowed along a run differs from the shapes", 2, c);
            }
          }
        }
        if (conflict) {
          // The label keeps the via up to the target's vertex when that
          // vertex is on a layer of the via.
          int z, i, j;
          g.decode(k.q.targets[t].vertex, z, i, j);
          if (z == a.zv || z == a.zv + 1) {
            window_checks++;
            if (!rules.viaReaches(a, z, i, j)) {
              fail("via window misses a conflicting target", 2, c);
            }
          }
        }
      }
      for (const LabelVia& b : vias) {
        if (a == b) {
          if (rules.viaPairAllowed(a, b, LabelRun{})) {
            fail("the same via twice is allowed", 2, c);
          }
          continue;
        }
        std::vector<Placed> sb;
        viaPlaced(g, type, b, sb);
        const bool conflict = anyConflict(classes, sa, sb, RunBar{}, fixed);
        pair_conflicts += conflict;
        if (rules.viaPairAllowed(a, b, LabelRun{}) == conflict) {
          fail("viaPairAllowed differs from the shapes", 2, c);
        }
        // Along a straight run on a common layer, when both vias lie on
        // one track of it.
        for (const int z : {a.zv, a.zv + 1}) {
          if (z != b.zv && z != b.zv + 1) {
            continue;
          }
          const Point pa = viaPointOf(g, a);
          const Point pb = viaPointOf(g, b);
          if (g.layers[z].horizontal ? pa.y != pb.y : pa.x != pb.x) {
            continue;
          }
          const LabelRun run{z, pa, pb};
          const bool joined
              = anyConflict(classes, sa, sb, runBar(g, type, run), fixed);
          run_checks++;
          if (rules.viaPairAllowed(a, b, run) == joined) {
            fail("viaPairAllowed along a run differs from the shapes", 2, c);
          }
        }
        if (conflict) {
          // b is placed from one of its vertices; on a layer of a the label
          // must still carry a.
          int e[2][3];
          ends(b, e);
          for (int side = 0; side < 2; side++) {
            if (e[side][0] == a.zv || e[side][0] == a.zv + 1) {
              window_checks++;
              if (!rules.viaReaches(a, e[side][0], e[side][1], e[side][2])) {
                fail("via window misses a conflicting via", 2, c);
              }
            }
          }
        }
      }
    }
    // The label search with these rules against the enumeration; resolved
    // paths are checked shape by shape.
    k.q.wire_type = 0;
    auto path_clean = [&](const SearchResult& r, int source, int target) {
      // The vias from the source, with the straight run before each and
      // after the last one (none across a jog).
      std::vector<std::vector<Placed>> placed;
      std::vector<RunBar> before;
      RunBar after;
      // The path's own metal: its wires (the wire type's model swept from
      // vertex to vertex) and its via pads.
      std::vector<Placed> own;
      size_t last = r.path.back();
      bool jogged = false;
      for (size_t n = r.path.size(); n-- > 1;) {
        int za, ia, ja, zb, ib, jb;
        g.decode(r.path[n], za, ia, ja);
        g.decode(r.path[n - 1], zb, ib, jb);
        if (za == zb) {
          const Point pa = vertexPoint(g, r.path[n]);
          const Point pb = vertexPoint(g, r.path[n - 1]);
          const bool along
              = g.layers[za].horizontal ? pa.y == pb.y : pa.x == pb.x;
          const WireModel& m
              = along ? type.preferred[za] : type.non_preferred[za];
          const Rect wire{std::min(pa.x, pb.x) + m.rect.xlo,
                          std::min(pa.y, pb.y) + m.rect.ylo,
                          std::max(pa.x, pb.x) + m.rect.xhi,
                          std::max(pa.y, pb.y) + m.rect.yhi};
          own.push_back({wiringGridLayer(za), PlacedShape{wire, m.cls, 3}});
        }
        if (za != zb) {
          placed.emplace_back();
          viaPlaced(g, type, viaBetween(g, r.path[n], r.path[n - 1]),
                    placed.back());
          before.push_back(
              jogged ? RunBar{}
                     : runBar(g,
                              type,
                              LabelRun{za,
                                       vertexPoint(g, last),
                                       vertexPoint(g, r.path[n])}));
          last = r.path[n];
          jogged = false;
        } else if (ia != ib) {
          jogged = true;
        }
      }
      if (!placed.empty() && !jogged) {
        int z, i, j;
        g.decode(r.path.front(), z, i, j);
        after = runBar(g,
                       type,
                       LabelRun{z,
                                vertexPoint(g, last),
                                vertexPoint(g, r.path.front())});
      }
      const size_t n = placed.size();
      for (const std::vector<Placed>& via : placed) {
        own.push_back(via[0]);  // bottom pad
        own.push_back(via[2]);  // top pad
      }
      const std::vector<Placed> with_own = joinedShapes(fixed, own);
      for (size_t a = 0; a < n; a++) {
        if (anyConflict(classes, placed[a], fixed, RunBar{}, with_own)
            || anyConflict(classes,
                           placed[a],
                           source_shapes[source],
                           a == 0 ? before[0] : RunBar{},
                           joinedShapes(fixed, source_shapes[source], own))
            || anyConflict(classes,
                           placed[a],
                           target_shapes[target],
                           a + 1 == n ? after : RunBar{},
                           joinedShapes(fixed, target_shapes[target], own))) {
          return false;
        }
        for (size_t b = a + 1; b < n; b++) {
          if (anyConflict(classes,
                          placed[a],
                          placed[b],
                          b == a + 1 ? before[b] : RunBar{},
                          with_own)) {
            return false;
          }
        }
      }
      return true;
    };
    checkAgainstEnumeration(k, rules, 1 + c % 2, 2, c, tally, path_clean);
    rules.setDiagnostics(true);
    rules.setPairDiagnostics(true);
    checkObservation(k, rules, &rules, 2, c);
    rules.setDiagnostics(false);
    rules.setPairDiagnostics(false);
  }
  printTally("C shape rules", tally);
  printf(
      "C shape rules: conflicts of a via with fixed shapes %lld, with a "
      "source's access path %lld, with a target's %lld, between two vias "
      "%lld; %lld window checks; %lld notch-fillable pairs exempted; %lld "
      "checks along straight runs, %lld shape pairs joined by a run; %lld "
      "shape pairs whose gap the net's metal fills; %lld diagonal metal "
      "pairs with only corner or side rules violated\n",
      (long long) static_conflicts,
      (long long) source_conflicts,
      (long long) target_conflicts,
      (long long) pair_conflicts,
      (long long) window_checks,
      (long long) notch_exempted,
      (long long) run_checks,
      (long long) bar_exempted,
      (long long) gap_exempted,
      (long long) diagonal_without_spacing);
  notch_min_width.clear();
  if (tally.resolved < cases / 100 || pair_conflicts == 0
      || source_conflicts == 0 || target_conflicts == 0
      || static_conflicts == 0 || window_checks == 0 || notch_exempted == 0
      || run_checks == 0 || bar_exempted == 0 || gap_exempted == 0
      || diagonal_without_spacing == 0
      || tally.joined_by_path == 0) {
    fail("shape rules: a rule kind without a case", 2, -1);
  }
}


// D. The bounds of one label search. For a resolved connection with
// label_settled labels and an extra cost of `extra` over the plain path:
// an effort bound of label_settled keeps the label path and one less keeps
// the plain path; a detour bound of `extra` keeps the label path and one
// less keeps the plain path (outcome kLabelsEffort in both refusals).
void testBounds(int cases)
{
  int64_t resolved = 0;
  int64_t effort_checks = 0;
  int64_t detour_checks = 0;
  for (int c = 0; c < cases; c++) {
    std::mt19937 rng(70000 + c);
    Case k;
    makeCase(rng, 0, c % 3 == 2, k);
    HashRules rules;
    rules.g = &k.g;
    rules.seed = 31 * c + 5;
    rules.radius = 10 + rng() % 50;
    rules.pair_percent = 20 + rng() % 60;
    rules.target_percent = rng() % 60;
    k.q.same_net_labels = &rules;
    k.q.same_net_label_mode = 1;
    k.q.same_net_label_effort = 0;
    k.q.same_net_label_detour = 0;
    PathSearch unbounded(k.g, k.f);
    const SearchResult r = unbounded.run(k.q);
    if (!r.found || r.label_outcome != SearchResult::kLabelsResolved) {
      continue;
    }
    resolved++;
    PathSearch plain_search(k.g, k.f);
    SearchRequest plain_request = k.q;
    plain_request.same_net_labels = nullptr;
    const SearchResult plain = plain_search.run(plain_request);
    auto expect = [&](const SearchResult& b, bool label_path, const char* what) {
      const bool ok
          = label_path
                ? (b.label_outcome == SearchResult::kLabelsResolved
                   && b.path == r.path && b.cost == r.cost)
                : (b.label_outcome == SearchResult::kLabelsEffort
                   && b.path == plain.path && b.cost == plain.cost);
      if (!ok) {
        fail(what, 3, c);
        printf("  outcome %d cost %lld (label %lld plain %lld)\n",
               (int) b.label_outcome,
               (long long) b.cost,
               (long long) r.cost,
               (long long) plain.cost);
      }
    };
    // Effort: the bound is effort * plain settled + base.
    for (const int64_t bound : {r.label_settled, r.label_settled - 1}) {
      SearchRequest q = k.q;
      q.same_net_label_effort = 1;
      q.same_net_label_effort_base = bound - r.settled;
      PathSearch search(k.g, k.f);
      expect(search.run(q), bound == r.label_settled, "effort bound");
      effort_checks++;
    }
    const Cost extra = r.cost - r.plain_cost;
    for (const Cost detour : {extra, extra - 1}) {
      if (detour <= 0) {
        continue;  // 0 is no bound
      }
      SearchRequest q = k.q;
      q.same_net_label_detour = detour;
      PathSearch search(k.g, k.f);
      expect(search.run(q), detour == extra, "detour bound");
      detour_checks++;
    }
  }
  printf("D bounds: %lld resolved connections, %lld effort checks, %lld "
         "detour checks\n",
         (long long) resolved,
         (long long) effort_checks,
         (long long) detour_checks);
  if (resolved < cases / 50 || detour_checks < 2 * cases / 200) {
    fail("bounds: too few resolved connections or detours", 3, -1);
  }
}

// Same-net via rules of master (SearchRequest::same_net_vias) that forbid
// pseudo-random vias; pairs are always allowed.
struct HashVias : SameNetVias
{
  const TrackGraph* g = nullptr;
  uint64_t seed = 0;
  int percent = 0;
  bool allowed(int zv, int i, int j) const override
  {
    return static_cast<int>(mix(seed ^ mix(g->vertex(zv, i, j) + 11)) % 100)
           >= percent;
  }
  bool pairAllowed(int, int, int, int, int, int) const override { return true; }
};

// E. same_net_vias together with labels: with label rules that forbid
// nothing, the label search (mode 2) costs as much as the plain search with
// the same SameNetVias, and no returned path has a via SameNetVias forbids.
void testSameNetVias(int cases)
{
  int64_t found = 0;
  int64_t vias = 0;
  for (int c = 0; c < cases; c++) {
    std::mt19937 rng(80000 + c);
    Case k;
    makeCase(rng, 1, c % 2 == 1, k);
    HashVias same_net;
    same_net.g = &k.g;
    same_net.seed = 13 * c + 3;
    same_net.percent = 10 + rng() % 40;
    same_net.layers.assign(k.g.numLayers(), 1);
    k.q.same_net_vias = &same_net;
    PathSearch plain_search(k.g, k.f);
    const SearchResult plain = plain_search.run(k.q);
    HashRules rules;
    rules.g = &k.g;
    rules.seed = c;
    rules.radius = 60;
    k.q.same_net_labels = &rules;
    k.q.same_net_label_mode = 2;
    k.q.same_net_label_effort = 0;
    PathSearch search(k.g, k.f);
    const SearchResult r = search.run(k.q);
    if (plain.found != r.found
        || (plain.found
            && (r.label_cost != plain.cost || r.path != plain.path))) {
      fail("same_net_vias: label search differs from the plain search", 4, c);
      continue;
    }
    if (!r.found) {
      continue;
    }
    found++;
    for (size_t n = r.path.size(); n-- > 1;) {
      if (isVia(k.g, r.path[n], r.path[n - 1])) {
        const LabelVia v = viaBetween(k.g, r.path[n], r.path[n - 1]);
        vias++;
        if (!same_net.allowed(v.zv, v.i, v.j)) {
          fail("same_net_vias: a forbidden via in the path", 4, c);
        }
      }
    }
  }
  printf("E same_net_vias: %lld paths, %lld vias\n",
         (long long) found,
         (long long) vias);
  if (found < cases / 4 || vias == 0) {
    fail("same_net_vias: too few paths", 4, -1);
  }
}

}  // namespace

int main(int argc, char** argv)
{
  const int scale = argc > 1 ? std::atoi(argv[1]) : 1;
  testNoRules(1500 * scale);
  testHashRules(4000 * scale);
  testShapeRules(1500 * scale);
  testBounds(2000 * scale);
  testSameNetVias(600 * scale);
  printf("F observation: %lld violating plain paths kept\n",
         (long long) observed_paths);
  if (observed_paths == 0) {
    fail("observation: no violating path", 3, -1);
  }
  if (failures > 0) {
    printf("FAILED: %d failures\n", failures);
    return 1;
  }
  printf("PASSED\n");
  return 0;
}
