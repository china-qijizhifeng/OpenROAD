// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Unit tests for Issue #39 DR core timing-driven features:
//  1. Per-net layer-range additive penalty (P24 Sec. 5.1) promotes long wires
//     to upper layers while keeping short wires on lower layers.
//  2. Potential admissibility and consistency (pi_H, L1Potential,
//     SimplePotential, GeneralPotential) with layer-range penalties,
//     discounts, corridor surcharges and targeted spreading.
//  3. Exact differential equivalence between plain Dijkstra, PathSearch and
//     IntervalSearch under layer-range penalties and spread_min_level.

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <queue>
#include <random>
#include <utility>
#include <vector>

#include "br/BrCore.h"
#include "br/BrFastGrid.h"
#include "br/BrPotential.h"
#include "br/BrPotentialOracle.h"
#include "br/BrTrackGraph.h"

using namespace drt::br;

namespace {

void check(const bool cond, const char* msg)
{
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    std::exit(1);
  }
}

TrackGraph buildGrid(const int layers,
                     const int tracks_per_layer,
                     const Coord pitch,
                     const Cost via_cost,
                     const Cost wire_unit = 1)
{
  TrackGraph g;
  g.wire_unit = wire_unit;
  g.tiles_x = 4;
  g.tiles_y = 4;
  g.layers.resize(layers);
  g.via_cost.assign(std::max(0, layers - 1), via_cost * wire_unit);
  std::vector<Coord> coords;
  coords.reserve(tracks_per_layer);
  for (int k = 0; k < tracks_per_layer; k++) {
    coords.push_back(k * pitch);
  }
  for (int z = 0; z < layers; z++) {
    TrackLayer& l = g.layers[z];
    l.horizontal = (z % 2) == 0;
    l.tracks = coords;
    l.positions = coords;
    l.jogs = true;
    l.jog_factor = 4 * wire_unit;
    l.jog_factor_low = 4 * wire_unit;
  }
  const Coord tile_span = std::max<Coord>(1, (tracks_per_layer * pitch) / 4);
  g.finalize(
      [&](Coord x) { return std::clamp<int>(x / tile_span, 0, g.tiles_x - 1); },
      [&](Coord y) {
        return std::clamp<int>(y / tile_span, 0, g.tiles_y - 1);
      });
  return g;
}

Region fullRegion(const TrackGraph& g)
{
  Region r;
  r.init(g.numLayers(), g.tiles_x, g.tiles_y);
  for (int z = 0; z < g.numLayers(); z++) {
    for (int tx = 0; tx < g.tiles_x; tx++) {
      for (int ty = 0; ty < g.tiles_y; ty++) {
        r.allow(z, tx, ty);
      }
    }
  }
  return r;
}

GCellGrid makeGCellGrid(const TrackGraph& g,
                        const int tracks_per_layer,
                        const Coord pitch)
{
  const Coord tile_span = std::max<Coord>(1, (tracks_per_layer * pitch) / 4);
  return GCellGrid{0,
                   0,
                   tile_span,
                   tile_span,
                   0,
                   0,
                   g.tiles_x * tile_span,
                   g.tiles_y * tile_span};
}

// Reference Dijkstra pricing the exact same graph as PathSearch /
// IntervalSearch.
struct RefSearch
{
  const TrackGraph& g;
  const FastGrid& f;
  const SearchRequest& r;

  Cost layerPen(const int z) const
  {
    return z < static_cast<int>(r.layer_wire_penalty.size())
               ? r.layer_wire_penalty[z]
               : 0;
  }
  bool enter(const size_t v, const Kind k) const
  {
    const RipupLevel l = f.level(v, k, r.wire_type);
    return l == kLegal || (r.ripup && l <= r.max_ripup_level);
  }
  Cost pen(const size_t v, const Kind k) const
  {
    return f.level(v, k, r.wire_type) == kLegal
               ? 0
               : r.ripup_cost * (1 + f.history(v));
  }
  Cost corridor(const int z, const int i, const int j, const Cost base) const
  {
    return r.corridor_cost_percent != 0
                   && r.region->widened(g.layers[z], z, i, j)
               ? base * r.corridor_cost_percent / 100
               : 0;
  }
  Cost edgeCost(const size_t u, const size_t w, const bool u_source) const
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
      rate += layerPen(z);
      Cost spread = 0;
      if (r.spread_cost != 0 && r.spread_tiles != nullptr) {
        const int t = l.track_tile[i];
        const int p = l.pos_tile[j2];
        const int tx = l.horizontal ? p : t;
        const int ty = l.horizontal ? t : p;
        const RipupLevel min_lvl = std::max<RipupLevel>(1, r.spread_min_level);
        if ((*r.spread_tiles)[z][static_cast<size_t>(tx) * g.tiles_y + ty]) {
          for (const int di : {-1, 1}) {
            if (i + di >= 0 && i + di < l.numTracks()
                && f.level(g.vertex(z, i + di, j2), kWire, r.wire_type)
                       >= min_lvl) {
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
      if (!l.jogs) {
        return kInfCost;
      }
      const size_t e = i2 > i ? u : w;
      if (!(u_source || enter(u, kJog)) || !enter(w, kJog)
          || !enter(e, kJogEdge)) {
        return kInfCost;
      }
      const Cost base
          = (l.jog_factor + layerPen(z)) * std::abs(l.tracks[i2] - l.tracks[i]);
      return base + corridor(z2, i2, j2, base) + pen(w, kJog) + pen(e, kJogEdge)
             + (u_source ? 0 : pen(u, kJog));
    }
    if (std::abs(z - z2) == 1) {
      const int exp_i2 = z2 > z ? l.up_track[j] : l.down_track[j];
      const int exp_j2 = z2 > z ? l.up_pos[i] : l.down_pos[i];
      if (i2 != exp_i2 || j2 != exp_j2) {
        return kInfCost;
      }
      const size_t lo = z2 > z ? u : w;
      const size_t hi = z2 > z ? w : u;
      if (!enter(lo, kViaUpPad) || !enter(lo, kCutUp)
          || !enter(hi, kViaDownPad)) {
        return kInfCost;
      }
      return g.via_cost[std::min(z, z2)] + pen(lo, kViaUpPad) + pen(lo, kCutUp)
             + pen(hi, kViaDownPad);
    }
    return kInfCost;
  }

  Cost run() const
  {
    const size_t n = g.numVertices();
    std::vector<Cost> dist(n, kInfCost);
    std::vector<uint8_t> is_source(n, 0);
    using Entry = std::pair<Cost, size_t>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> pq;
    for (const auto& [v, c] : r.sources) {
      is_source[v] = 1;
      if (c < dist[v]) {
        dist[v] = c;
        pq.emplace(c, v);
      }
    }
    while (!pq.empty()) {
      const auto [d, u] = pq.top();
      pq.pop();
      if (d > dist[u]) {
        continue;
      }
      int z, i, j;
      g.decode(u, z, i, j);
      const TrackLayer& l = g.layers[z];
      auto try_edge = [&](size_t w) {
        const Cost c = edgeCost(u, w, is_source[u] != 0);
        if (c < kInfCost && d + c < dist[w]) {
          dist[w] = d + c;
          pq.emplace(d + c, w);
        }
      };
      if (j > 0) {
        try_edge(g.vertex(z, i, j - 1));
      }
      if (j + 1 < l.numPositions()) {
        try_edge(g.vertex(z, i, j + 1));
      }
      if (i > 0) {
        try_edge(g.vertex(z, i - 1, j));
      }
      if (i + 1 < l.numTracks()) {
        try_edge(g.vertex(z, i + 1, j));
      }
      if (z + 1 < g.numLayers() && l.up_track[j] >= 0 && l.up_pos[i] >= 0) {
        try_edge(g.vertex(z + 1, l.up_track[j], l.up_pos[i]));
      }
      if (z > 0 && l.down_track[j] >= 0 && l.down_pos[i] >= 0) {
        try_edge(g.vertex(z - 1, l.down_track[j], l.down_pos[i]));
      }
    }
    Cost best = kInfCost;
    for (const auto& t : r.targets) {
      if (dist[t.vertex] < kInfCost) {
        best = std::min(best, dist[t.vertex] + t.cost);
      }
    }
    return best;
  }
};

void testLayerRangePromotion()
{
  // 4-layer grid (z=0 H, z=1 V, z=2 H, z=3 V), pitch=100, via_cost=300.
  const TrackGraph g = buildGrid(4, 16, 100, 300, 1);
  FastGrid f;
  f.init(&g, 1);
  const Region reg = fullRegion(g);
  PathSearch ps(g, f);
  IntervalSearch is(g, f);

  auto make_req = [&](int j_end, std::vector<Cost> penalties) {
    SearchRequest req;
    req.region = &reg;
    req.sources = {{g.vertex(0, 4, 0), 0}};
    const size_t tv = g.vertex(0, 4, j_end);
    req.targets = {{tv, 0, 0}};
    const auto [tx, ty] = g.point(tv);
    req.target_boxes = {{tx, ty, tx, ty, 0, 0, 0}};
    req.layer_wire_penalty = std::move(penalties);
    return req;
  };

  // Long run (1400 DBU): without penalty stays on z=0 (cost 1400).
  {
    const SearchRequest req = make_req(14, {});
    const SearchResult r1 = ps.run(req);
    const SearchResult r2 = is.run(req);
    check(r1.found && r2.found, "long unpenalized found");
    check(r1.cost == 1400 && r2.cost == 1400, "long unpenalized cost 1400");
    bool used_upper = false;
    for (const size_t v : r1.path) {
      int z, i, j;
      g.decode(v, z, i, j);
      used_upper |= (z >= 2);
    }
    check(!used_upper, "unpenalized stays on z=0");
  }

  // Long run (1400 DBU) with penalty {4, 2, 0, 0} (min_layer = z=2):
  // Staying on z=0 costs 1400 * (1 + 4) = 7000.
  // Climbing z=0 -> z=1 -> z=2 (600), running 1400 on z=2 (1400),
  // descending z=2 -> z=1 -> z=0 (600) costs 2600 -> promotes to z=2!
  {
    const SearchRequest req = make_req(14, {4, 2, 0, 0});
    const SearchResult r1 = ps.run(req);
    const SearchResult r2 = is.run(req);
    check(r1.found && r2.found, "long penalized found");
    check(r1.cost == 2600 && r2.cost == 2600, "long penalized promoted cost");
    bool used_z2 = false;
    for (const size_t v : r1.path) {
      int z, i, j;
      g.decode(v, z, i, j);
      used_z2 |= (z == 2);
    }
    check(used_z2, "long penalized promoted to z=2");
  }

  // Short run (200 DBU) with same penalty {4, 2, 0, 0}:
  // Staying on z=0 costs 200 * 5 = 1000 < 1200 + 200 = 1400 -> stays on z=0!
  {
    const SearchRequest req = make_req(2, {4, 2, 0, 0});
    const SearchResult r1 = ps.run(req);
    const SearchResult r2 = is.run(req);
    check(r1.found && r2.found, "short penalized found");
    check(r1.cost == 1000 && r2.cost == 1000, "short penalized stays on z=0");
    bool used_upper = false;
    for (const size_t v : r1.path) {
      int z, i, j;
      g.decode(v, z, i, j);
      used_upper |= (z >= 1);
    }
    check(!used_upper, "short penalized avoids unnecessary vias");
  }
}

void testTargetedSpreadingMinLevel()
{
  // Single layer (z=0 H) with 5 tracks, pitch=100, jog_factor=4.
  // Place a regular net (level=1) on track 2, and a critical net (level=3)
  // on track 0. Route on track 1 from j=0 to j=6.
  const TrackGraph g = buildGrid(2, 8, 100, 500, 1);
  FastGrid f;
  f.init(&g, 1);
  for (int j = 0; j < 8; j++) {
    f.setLevel(g.vertex(0, 2, j), kWire, 0, 1);  // regular neighbor on track 2
    f.setLevel(g.vertex(0, 0, j), kWire, 0, 3);  // critical neighbor on track 0
  }
  const Region reg = fullRegion(g);
  std::vector<std::vector<uint8_t>> spread_tiles(
      g.numLayers(),
      std::vector<uint8_t>(static_cast<size_t>(g.tiles_x) * g.tiles_y, 1));

  SearchRequest req;
  req.region = &reg;
  req.sources = {{g.vertex(0, 3, 0), 0}};
  const size_t tv = g.vertex(0, 3, 6);
  req.targets = {{tv, 0, 0}};
  const auto [tx, ty] = g.point(tv);
  req.target_boxes = {{tx, ty, tx, ty, 0, 0, 0}};
  req.spread_tiles = &spread_tiles;
  req.spread_cost = 100;

  PathSearch ps(g, f);
  IntervalSearch is(g, f);

  // Track 3 is adjacent to track 2 (level=1, regular).
  // With spread_min_level = 1: entering each vertex on track 3 pays +100
  // spread cost (600 + 6*100 = 1200, or jog to track 4 and back = 800 + 600 =
  // 1400).
  req.spread_min_level = 1;
  const SearchResult r_all = ps.run(req);
  const SearchResult i_all = is.run(req);
  const Cost ref_all = RefSearch{g, f, req}.run();
  check(r_all.found && r_all.cost == ref_all && i_all.cost == ref_all,
        "spread_min_level=1 matches reference");
  check(r_all.cost == 1200, "spread_min_level=1 penalizes regular neighbor");

  // With spread_min_level = 3: regular neighbor (level=1) is ignored!
  req.spread_min_level = 3;
  const SearchResult r_crit = ps.run(req);
  const SearchResult i_crit = is.run(req);
  const Cost ref_crit = RefSearch{g, f, req}.run();
  check(r_crit.found && r_crit.cost == ref_crit && i_crit.cost == ref_crit,
        "spread_min_level=3 matches reference");
  check(r_crit.cost == 600, "spread_min_level=3 ignores regular neighbor");

  // Now route on track 1 (adjacent to critical track 0, level=3):
  // spread_min_level = 3 MUST still penalize track 1!
  req.sources = {{g.vertex(0, 1, 0), 0}};
  const size_t tv1 = g.vertex(0, 1, 6);
  req.targets = {{tv1, 0, 0}};
  const auto [tx1, ty1] = g.point(tv1);
  req.target_boxes = {{tx1, ty1, tx1, ty1, 0, 0, 0}};
  const SearchResult r_prot = ps.run(req);
  const SearchResult i_prot = is.run(req);
  const Cost ref_prot = RefSearch{g, f, req}.run();
  check(r_prot.found && r_prot.cost == ref_prot && i_prot.cost == ref_prot,
        "spread_min_level=3 protects critical neighbor");
  check(r_prot.cost == 1200, "critical neighbor triggers spread_cost");
}

void verifyPotentialConsistency(const TrackGraph& g,
                                const FastGrid& f,
                                const SearchRequest& req,
                                const FutureCostOracle& oracle)
{
  const RefSearch ref{g, f, req};
  for (const auto& t : req.targets) {
    int z, i, j;
    g.decode(t.vertex, z, i, j);
    const auto [x, y] = g.layers[z].point(i, j);
    check(oracle.query(z, x, y) <= t.cost, "potential admissible at target");
  }
  const size_t n = g.numVertices();
  for (size_t u = 0; u < n; u++) {
    int z, i, j;
    g.decode(u, z, i, j);
    const TrackLayer& l = g.layers[z];
    if (!req.region->contains(l, z, i, j)) {
      continue;
    }
    const auto [ux, uy] = l.point(i, j);
    const Cost pu = oracle.query(z, ux, uy);
    if (pu >= kInfCost) {
      continue;
    }
    auto check_edge = [&](size_t w) {
      const Cost c = ref.edgeCost(u, w, false);
      if (c >= kInfCost) {
        return;
      }
      int z2, i2, j2;
      g.decode(w, z2, i2, j2);
      const auto [wx, wy] = g.layers[z2].point(i2, j2);
      const Cost pw = oracle.query(z2, wx, wy);
      check(pu <= c + pw, "potential consistent on edge");
    };
    if (j > 0) {
      check_edge(g.vertex(z, i, j - 1));
    }
    if (j + 1 < l.numPositions()) {
      check_edge(g.vertex(z, i, j + 1));
    }
    if (i > 0) {
      check_edge(g.vertex(z, i - 1, j));
    }
    if (i + 1 < l.numTracks()) {
      check_edge(g.vertex(z, i + 1, j));
    }
    if (z + 1 < g.numLayers() && l.up_track[j] >= 0 && l.up_pos[i] >= 0) {
      check_edge(g.vertex(z + 1, l.up_track[j], l.up_pos[i]));
    }
    if (z > 0 && l.down_track[j] >= 0 && l.down_pos[i] >= 0) {
      check_edge(g.vertex(z - 1, l.down_track[j], l.down_pos[i]));
    }
  }
}

void testRandomizedPotentialsAndDifferential()
{
  std::mt19937 rng(39);
  const int tracks = 8;
  const Coord pitch = 100;
  const int layers = 4;

  for (int trial = 0; trial < 40; trial++) {
    const bool use_discounts = (trial % 2) == 1;
    const Cost wire_unit = use_discounts ? 4 : 1;
    const TrackGraph g = buildGrid(layers, tracks, pitch, 250, wire_unit);
    FastGrid f;
    f.init(&g, 1);

    // Random obstacles with levels 1..3 and unremovable.
    for (int z = 0; z < layers; z++) {
      for (int i = 0; i < tracks; i++) {
        for (int j = 0; j < tracks; j++) {
          const int roll = static_cast<int>(rng() % 10);
          if (roll < 2) {
            const RipupLevel lvl = roll == 0
                                       ? static_cast<RipupLevel>(1 + rng() % 3)
                                       : kNotRemovable;
            f.setLevel(g.vertex(z, i, j), kWire, 0, lvl);
          }
        }
      }
    }

    Region reg;
    reg.init(layers, g.tiles_x, g.tiles_y);
    for (int z = 0; z < layers; z++) {
      for (int tx = 0; tx < g.tiles_x; tx++) {
        for (int ty = 0; ty < g.tiles_y; ty++) {
          if (rng() % 8 != 0 || (tx == 0 && ty == 0)
              || (tx == g.tiles_x - 1 && ty == g.tiles_y - 1)) {
            if (trial % 4 == 0 && tx == 1 && ty == 1) {
              reg.allowWidened(z, tx, ty);
            } else {
              reg.allow(z, tx, ty);
            }
          }
        }
      }
    }

    std::vector<std::vector<uint8_t>> spread_tiles(
        layers,
        std::vector<uint8_t>(static_cast<size_t>(g.tiles_x) * g.tiles_y, 0));
    for (int z = 0; z < layers; z++) {
      for (size_t k = 0; k < spread_tiles[z].size(); k++) {
        spread_tiles[z][k] = static_cast<uint8_t>(rng() % 2);
      }
    }

    SearchRequest req;
    req.region = &reg;
    req.ripup = (trial % 3) == 0;
    req.ripup_cost = 400 * wire_unit;
    req.max_ripup_level = 2;
    req.spread_tiles = &spread_tiles;
    req.spread_cost = 50 * wire_unit;
    req.spread_min_level = static_cast<RipupLevel>(1 + (rng() % 3));
    if (use_discounts) {
      req.discount_rate = 3;
      req.discounts.push_back({static_cast<int>(rng() % layers),
                               static_cast<int>(rng() % tracks),
                               1,
                               tracks - 2});
      req.corridor_cost_percent = (trial % 4 == 0) ? 25 : 0;
    }

    // Random decreasing layer-range penalty on lower layers.
    const int min_z = 1 + static_cast<int>(rng() % (layers - 1));
    const Cost pen_step = (1 + static_cast<Cost>(rng() % 4)) * wire_unit;
    req.layer_wire_penalty.assign(layers, 0);
    for (int z = 0; z < min_z; z++) {
      req.layer_wire_penalty[z] = pen_step * (min_z - z);
    }

    const size_t sv = g.vertex(0, 0, 0);
    const size_t tv
        = g.vertex(static_cast<int>(rng() % layers), tracks - 1, tracks - 1);
    req.sources = {{sv, 0}};
    req.targets = {{tv, 25 * wire_unit, 0}};
    const auto [tx, ty] = g.point(tv);
    int tz, ti, tj;
    g.decode(tv, tz, ti, tj);
    req.target_boxes = {{tx, ty, tx, ty, tz, tz, 25 * wire_unit}};

    const Cost expected = RefSearch{g, f, req}.run();
    PathSearch ps(g, f);
    const SearchResult r_pih = ps.run(req);
    check(r_pih.found == (expected < kInfCost), "pi_H found matches ref");
    if (r_pih.found) {
      check(r_pih.cost == expected, "pi_H cost matches ref");
    }

    const GCellGrid gcells = makeGCellGrid(g, tracks, pitch);
    PotentialOracle oracle;
    for (const auto model : {PotentialOracle::Model::kL1,
                             PotentialOracle::Model::kSimple,
                             PotentialOracle::Model::kGeneral}) {
      oracle.prepare(model, g, req, gcells, 3, 4);
      verifyPotentialConsistency(g, f, req, oracle);
      SearchRequest preq = req;
      preq.future_cost = &oracle;
      const SearchResult r_pot = ps.run(preq);
      check(r_pot.found == (expected < kInfCost),
            "potential PathSearch found matches ref");
      if (r_pot.found) {
        check(r_pot.cost == expected, "potential PathSearch cost matches ref");
      }
      if (!use_discounts && req.corridor_cost_percent == 0) {
        IntervalSearch is(g, f);
        const SearchResult i_pot = is.run(preq);
        check(i_pot.found == (expected < kInfCost),
              "potential IntervalSearch found matches ref");
        if (i_pot.found) {
          check(i_pot.cost == expected,
                "potential IntervalSearch cost matches ref");
        }
      }
    }
    if (!use_discounts && req.corridor_cost_percent == 0) {
      IntervalSearch is(g, f);
      const SearchResult i_pih = is.run(req);
      check(i_pih.found == (expected < kInfCost),
            "pi_H IntervalSearch found matches ref");
      if (i_pih.found) {
        check(i_pih.cost == expected, "pi_H IntervalSearch cost matches ref");
      }
    }
  }
}

}  // namespace

int main()
{
  testLayerRangePromotion();
  testTargetedSpreadingMinLevel();
  testRandomizedPotentialsAndDifferential();
  std::printf("BonnRouteTimingTest: all checks passed.\n");
  return 0;
}
