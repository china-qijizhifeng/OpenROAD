// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Unit tests for:
// 1. PathSearch inline preferred-direction ray fast-forward (bit-exact
//    equivalence against ray_fast_forward = false across spreading,
//    discounts, corridor_cost, jog_low_tiles, ripup, same_net_vias,
//    marked edges, slow wire types, overlays, dense fast grid, and all
//    future-cost potentials).
// 2. Clustered TargetBox admissibility and exact shortest-path cost
//    equivalence with pi_H, L1Potential, SimplePotential and
//    GeneralPotential.
// 3. SearchQueue::beatsTop exactness.

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include "br/BrCore.h"
#include "br/BrFastGrid.h"
#include "br/BrPotential.h"
#include "br/BrPotentialOracle.h"
#include "br/BrSearchQueue.h"
#include "br/BrTrackGraph.h"

namespace {

using namespace drt::br;

int failures = 0;

#define CHECK(cond, ...)                                            \
  do {                                                              \
    if (!(cond)) {                                                  \
      failures++;                                                   \
      if (failures <= 25) {                                         \
        std::printf("FAIL %s:%d: %s: ", __FILE__, __LINE__, #cond); \
        std::printf(__VA_ARGS__);                                   \
        std::printf("\n");                                          \
      }                                                             \
    }                                                               \
  } while (0)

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

struct TestVias : SameNetVias
{
  const TrackGraph* g = nullptr;
  std::set<std::tuple<int, int, int>> banned;
  Coord block = 0;

  bool allowed(int zv, int i, int j) const override
  {
    return !banned.contains({zv, i, j});
  }
  bool pairAllowed(int zv, int i, int j, int i0, int j0, int) const override
  {
    const auto [x, y] = g->layers[zv].point(i, j);
    const auto [x0, y0] = g->layers[zv].point(i0, j0);
    return std::abs(x - x0) >= block || std::abs(y - y0) >= block;
  }
};

void testSearchQueueBeatsTop()
{
  struct Entry
  {
    int key;
    int id;
    bool operator>(const Entry& o) const
    {
      return key != o.key ? key > o.key : id > o.id;
    }
  };
  std::mt19937 rng(42);
  SearchQueue<Entry> q;
  std::vector<Entry> ref;
  int next_id = 1;
  for (int step = 0; step < 5000; step++) {
    const Entry probe{static_cast<int>(rng() % 200), next_id++};
    bool expected = true;
    for (const Entry& e : ref) {
      if (!(e > probe)) {
        expected = false;
        break;
      }
    }
    CHECK(q.beatsTop(probe) == expected,
          "step %d: beatsTop=%d expected=%d",
          step,
          q.beatsTop(probe) ? 1 : 0,
          expected ? 1 : 0);
    if (ref.empty() || rng() % 3 != 0) {
      const Entry e{static_cast<int>(rng() % 200), next_id++};
      q.push(e);
      ref.push_back(e);
    } else {
      const Entry got = q.pop();
      auto best = std::min_element(
          ref.begin(), ref.end(), [](const Entry& a, const Entry& b) {
            return b > a;
          });
      CHECK(got.key == best->key && got.id == best->id,
            "step %d: pop mismatch",
            step);
      ref.erase(best);
    }
  }
}

void buildRandomGraph(std::mt19937& rng,
                      TrackGraph& g,
                      int& tile,
                      int& span,
                      int& T)
{
  const int Z = 3 + static_cast<int>(rng() % 3);
  const int pitches[5] = {20, 28, 20, 40, 40};
  span = 400 + static_cast<int>(rng() % 300);
  tile = 100;
  T = (span + tile) / tile + 1;
  g.tiles_x = T;
  g.tiles_y = T;
  g.wire_unit = (rng() % 2 == 0) ? 1 : 4;
  g.layers.resize(Z);
  for (int z = 0; z < Z; z++) {
    TrackLayer& l = g.layers[z];
    l.horizontal = (z % 2 == 0);
    l.jogs = (z > 0 || rng() % 3 != 0);
    l.jog_factor = (2 + static_cast<int>(rng() % 4)) * g.wire_unit;
    l.jog_factor_low = std::max<Cost>(g.wire_unit, l.jog_factor - g.wire_unit);
    for (Coord c = 0; c <= span; c += pitches[z % 5]) {
      l.tracks.push_back(c);
    }
  }
  for (int z = 0; z < Z; z++) {
    std::set<Coord> pos;
    if (z > 0) {
      pos.insert(g.layers[z - 1].tracks.begin(), g.layers[z - 1].tracks.end());
    }
    if (z + 1 < Z) {
      pos.insert(g.layers[z + 1].tracks.begin(), g.layers[z + 1].tracks.end());
    }
    g.layers[z].positions.assign(pos.begin(), pos.end());
  }
  g.via_cost.resize(Z - 1);
  for (int z = 0; z < Z - 1; z++) {
    g.via_cost[z] = (40 + static_cast<int>(rng() % 80)) * g.wire_unit;
  }
  auto to_tile = [&](Coord c) {
    return std::clamp(static_cast<int>(c / tile), 0, T - 1);
  };
  g.finalize(to_tile, to_tile);
}

void testRayFastForwardBitExact()
{
  std::mt19937 rng(20261203);
  int64_t total_pops_plain = 0;
  int64_t total_pops_fast = 0;
  int64_t total_fg_plain = 0;
  int64_t total_fg_fast = 0;
  int64_t total_inline = 0;
  int64_t total_settled = 0;
  int64_t total_pat_hits = 0;

  for (int c = 0; c < 250; c++) {
    TrackGraph g;
    int tile = 0;
    int span = 0;
    int T = 0;
    buildRandomGraph(rng, g, tile, span, T);
    const int Z = g.numLayers();

    FastGrid f;
    f.init(&g, 2);
    if (c % 3 == 0) {
      for (int z = 0; z < Z; z += 2) {
        f.setDense(z, true);
      }
    }
    TestOracle oracle;
    oracle.grid = &f;
    f.setOracle(&oracle);

    auto rv = [&]() { return static_cast<size_t>(rng() % g.numVertices()); };
    // Populate obstacles, marked edges, and history.
    for (int k = 0; k < 120; k++) {
      const size_t v = rv();
      const Kind kind = static_cast<Kind>(rng() % 5);
      const RipupLevel lvl = static_cast<RipupLevel>(1 + rng() % 7);
      f.setLevel(v, kind, 0, lvl);
      if (rng() % 4 == 0) {
        f.bumpHistory(v);
      }
    }
    for (int k = 0; k < 25; k++) {
      const size_t v = rv();
      int z, i, j;
      g.decode(v, z, i, j);
      const Kind ek = (rng() % 2 == 0) ? kWireEdge : kJogEdge;
      if ((ek == kWireEdge && j + 1 < g.layers[z].numPositions())
          || (ek == kJogEdge && i + 1 < g.layers[z].numTracks())) {
        f.setEdgeQuery(v, ek, true);
        oracle.edges[{v, ek}] = static_cast<RipupLevel>(rng() % 8);
      }
    }

    Region reg;
    reg.init(Z, T, T);
    for (int z = 0; z < Z; z++) {
      for (int tx = 0; tx < T; tx++) {
        for (int ty = 0; ty < T; ty++) {
          const int r = static_cast<int>(rng() % 10);
          if (r < 7) {
            reg.allow(z, tx, ty);
          } else if (r < 9) {
            reg.allowWidened(z, tx, ty);
          }
        }
      }
    }

    SearchRequest q;
    q.region = &reg;
    q.wire_type = (c % 11 == 0) ? 2 : 0;  // exercise checker fallback too
    q.ripup = (c % 2 == 1);
    q.ripup_cost = 100 * g.wire_unit;
    q.max_ripup_level = static_cast<RipupLevel>(1 + rng() % 5);
    q.corridor_cost_percent = (c % 3 == 0) ? 25 : 0;
    q.exact_future_cost = (c % 5 != 0);

    // Sources and targets.
    const int ns = 1 + static_cast<int>(rng() % 3);
    for (int s = 0; s < ns; s++) {
      const size_t v = rv();
      int z, i, j;
      g.decode(v, z, i, j);
      const TrackLayer& l = g.layers[z];
      const int tx = l.horizontal ? l.pos_tile[j] : l.track_tile[i];
      const int ty = l.horizontal ? l.track_tile[i] : l.pos_tile[j];
      reg.allow(z, tx, ty);
      q.sources.emplace_back(v, static_cast<Cost>(rng() % 50) * g.wire_unit);
    }
    const int nt = 1 + static_cast<int>(rng() % 6);
    for (int t = 0; t < nt; t++) {
      const size_t v = rv();
      int z, i, j;
      g.decode(v, z, i, j);
      const auto [x, y] = g.layers[z].point(i, j);
      const Cost tc = static_cast<Cost>(rng() % 80) * g.wire_unit;
      q.targets.push_back({v, tc, t});
      q.target_boxes.push_back({x, y, x, y, z, z, tc});
    }

    // Discounts when wire_unit == 4.
    if (g.wire_unit == 4 && c % 2 == 0) {
      q.discount_rate = 3;
      for (int k = 0; k < 6; k++) {
        const int z = static_cast<int>(rng() % Z);
        const int i = static_cast<int>(rng() % g.layers[z].numTracks());
        const int np = g.layers[z].numPositions();
        if (np > 2) {
          const int a = static_cast<int>(rng() % (np - 1));
          const int b = a + 1 + static_cast<int>(rng() % (np - 1 - a));
          q.discounts.push_back({z, i, a, b});
        }
      }
    }

    // Wire spreading and jog_low_tiles.
    std::vector<std::vector<uint8_t>> spread_tiles;
    std::vector<std::vector<uint8_t>> jog_low_tiles;
    if (c % 2 == 0) {
      spread_tiles.assign(Z,
                          std::vector<uint8_t>(static_cast<size_t>(T) * T, 0));
      for (auto& layer_tiles : spread_tiles) {
        for (uint8_t& flag : layer_tiles) {
          flag = (rng() % 3 != 0) ? 1 : 0;
        }
      }
      q.spread_tiles = &spread_tiles;
      q.spread_cost = (10 + static_cast<int>(rng() % 30)) * g.wire_unit;
    }
    if (c % 3 == 1) {
      jog_low_tiles.assign(Z,
                           std::vector<uint8_t>(static_cast<size_t>(T) * T, 0));
      for (auto& layer_tiles : jog_low_tiles) {
        for (uint8_t& flag : layer_tiles) {
          flag = (rng() % 2 == 0) ? 1 : 0;
        }
      }
      q.jog_low_tiles = &jog_low_tiles;
    }

    // Same-net vias.
    TestVias vias;
    if (c % 4 == 2) {
      vias.g = &g;
      vias.reach = 80;
      vias.block = 30;
      vias.layers.assign(Z, 1);
      for (int k = 0; k < 20; k++) {
        int z, i, j;
        g.decode(rv(), z, i, j);
        if (z + 1 < Z) {
          vias.banned.insert({z, i, j});
        }
      }
      q.same_net_vias = &vias;
    }

    // Optional overlay.
    FastGridOverlay overlay;
    if (c % 5 == 0) {
      overlay.owner = 7;
      const int z = static_cast<int>(rng() % Z);
      const int i = static_cast<int>(rng() % g.layers[z].numTracks());
      const int np = g.layers[z].numPositions();
      if (np > 4) {
        overlay.addWiringRun(z, i, {1, np / 2, 0});
      }
      q.overlay = &overlay;
    }

    // Potential oracle: cycle through pi_H, L1, Simple, General.
    PotentialOracle pot;
    const int pot_mode = c % 4;
    if (pot_mode > 0) {
      const GCellGrid gcells{0, 0, tile, tile, 0, 0, span, span};
      pot.prepare(static_cast<PotentialOracle::Model>(pot_mode - 1),
                  g,
                  q,
                  gcells,
                  3,
                  4);
      q.future_cost = &pot;
    }

    PathSearch ps(g, f);
    q.ray_fast_forward = false;
    q.pattern_fast_path = false;
    const SearchResult r_plain = ps.run(q);
    q.ray_fast_forward = true;
    q.pattern_fast_path = false;
    const SearchResult r_fast = ps.run(q);
    q.pattern_fast_path = true;
    const SearchResult r_pat = ps.run(q);

    CHECK(r_pat.found == r_plain.found, "case %d: pat found mismatch", c);
    CHECK(r_pat.aborted == r_plain.aborted, "case %d: pat aborted mismatch", c);
    CHECK(r_pat.cost == r_plain.cost,
          "case %d: pat cost %lld != %lld",
          c,
          static_cast<long long>(r_pat.cost),
          static_cast<long long>(r_plain.cost));
    if (r_pat.found) {
      CHECK(!r_pat.path.empty(), "case %d: pat empty path", c);
      CHECK(r_pat.path.front() == r_pat.target_vertex,
            "case %d: pat front != target_vertex",
            c);
    }
    total_pat_hits += r_pat.pattern_fast_hits;

    CHECK(r_fast.found == r_plain.found, "case %d: found mismatch", c);
    CHECK(r_fast.aborted == r_plain.aborted, "case %d: aborted mismatch", c);
    CHECK(r_fast.cost == r_plain.cost,
          "case %d: cost %lld != %lld",
          c,
          static_cast<long long>(r_fast.cost),
          static_cast<long long>(r_plain.cost));
    if (pot_mode == 0) {
      // With pi_H (default future cost), ray fast-forward is strictly
      // bit-exact on path, target, and settled count.
      CHECK(r_fast.target_id == r_plain.target_id,
            "case %d: target_id %d != %d",
            c,
            r_fast.target_id,
            r_plain.target_id);
      CHECK(r_fast.target_vertex == r_plain.target_vertex,
            "case %d: target_vertex mismatch",
            c);
      CHECK(r_fast.path == r_plain.path, "case %d: path mismatch", c);
      CHECK(r_fast.settled == r_plain.settled,
            "case %d: settled %lld != %lld",
            c,
            static_cast<long long>(r_fast.settled),
            static_cast<long long>(r_plain.settled));
      CHECK(r_fast.heap_pops <= r_plain.heap_pops,
            "case %d: heap_pops grew %lld > %lld",
            c,
            static_cast<long long>(r_fast.heap_pops),
            static_cast<long long>(r_plain.heap_pops));
    }

    total_pops_plain += r_plain.heap_pops;
    total_pops_fast += r_fast.heap_pops;
    total_fg_plain += r_plain.fast_grid_queries;
    total_fg_fast += r_fast.fast_grid_queries;
    total_inline += r_fast.ray_inline_steps;
    total_settled += r_fast.settled;
  }

  CHECK(total_inline > 0, "expected positive inline ray steps");
  CHECK(total_pat_hits > 0, "expected positive pattern fast-path hits");
  CHECK(total_pops_fast < total_pops_plain,
        "expected fewer heap pops: fast=%lld plain=%lld",
        static_cast<long long>(total_pops_fast),
        static_cast<long long>(total_pops_plain));
  CHECK(total_fg_fast < total_fg_plain,
        "expected fewer fast-grid queries: fast=%lld plain=%lld",
        static_cast<long long>(total_fg_fast),
        static_cast<long long>(total_fg_plain));
  std::printf(
      "ray fast-forward: settled %lld | pops %lld -> %lld (%.2fx) | "
      "fast-grid %lld -> %lld (%.2fx) | inline steps %lld\n",
      static_cast<long long>(total_settled),
      static_cast<long long>(total_pops_plain),
      static_cast<long long>(total_pops_fast),
      total_pops_fast > 0
          ? static_cast<double>(total_pops_plain) / total_pops_fast
          : 0.0,
      static_cast<long long>(total_fg_plain),
      static_cast<long long>(total_fg_fast),
      total_fg_fast > 0 ? static_cast<double>(total_fg_plain) / total_fg_fast
                        : 0.0,
      static_cast<long long>(total_inline));
}

void testClusteredTargetBoxesAndPotentials()
{
  std::mt19937 rng(987654);
  int64_t settled_pih = 0;
  int64_t settled_simple = 0;
  int64_t settled_general = 0;
  size_t total_point_boxes = 0;
  size_t total_clustered_boxes = 0;

  for (int c = 0; c < 120; c++) {
    TrackGraph g;
    int tile = 0;
    int span = 0;
    int T = 0;
    buildRandomGraph(rng, g, tile, span, T);
    const int Z = g.numLayers();

    FastGrid f;
    f.init(&g, 1);
    for (int k = 0; k < 80; k++) {
      const size_t v = static_cast<size_t>(rng() % g.numVertices());
      f.setLevel(v, static_cast<Kind>(rng() % 5), 0, kNotRemovable);
    }

    Region reg;
    reg.init(Z, T, T);
    for (int z = 0; z < Z; z++) {
      for (int tx = 0; tx < T; tx++) {
        for (int ty = 0; ty < T; ty++) {
          if (rng() % 5 != 0) {
            reg.allow(z, tx, ty);
          }
        }
      }
    }

    SearchRequest q;
    q.region = &reg;
    q.exact_future_cost = true;
    const size_t sv = static_cast<size_t>(rng() % g.numVertices());
    {
      int z, i, j;
      g.decode(sv, z, i, j);
      const TrackLayer& l = g.layers[z];
      const int tx = l.horizontal ? l.pos_tile[j] : l.track_tile[i];
      const int ty = l.horizontal ? l.track_tile[i] : l.pos_tile[j];
      reg.allow(z, tx, ty);
      q.sources = {{sv, 0}};
    }

    // Create 1..4 target pins, each with up to 8 clustered access options
    // across 1..2 layers, and cluster per (pin, layer).
    const int num_pins = 1 + static_cast<int>(rng() % 4);
    std::vector<TargetBox> point_boxes;
    std::vector<TargetBox> clustered_boxes;
    int tid = 0;
    for (int p = 0; p < num_pins; p++) {
      const int base_z = static_cast<int>(rng() % Z);
      const int base_i = static_cast<int>(rng() % g.layers[base_z].numTracks());
      const int base_j
          = static_cast<int>(rng() % g.layers[base_z].numPositions());
      const size_t box_begin = clustered_boxes.size();
      const int opts = 2 + static_cast<int>(rng() % 7);
      for (int o = 0; o < opts; o++) {
        const int z = (o % 3 == 0 && base_z + 1 < Z) ? base_z + 1 : base_z;
        const TrackLayer& l = g.layers[z];
        const int i = std::clamp(
            base_i + static_cast<int>(rng() % 5) - 2, 0, l.numTracks() - 1);
        const int j = std::clamp(
            base_j + static_cast<int>(rng() % 5) - 2, 0, l.numPositions() - 1);
        const size_t v = g.vertex(z, i, j);
        const auto [x, y] = l.point(i, j);
        const Cost tc = static_cast<Cost>(rng() % 60) * g.wire_unit;
        q.targets.push_back({v, tc, tid++});
        point_boxes.push_back({x, y, x, y, z, z, tc});
        bool merged = false;
        for (size_t bi = box_begin; bi < clustered_boxes.size(); bi++) {
          TargetBox& b = clustered_boxes[bi];
          if (b.zlo == z && b.zhi == z) {
            b.xlo = std::min(b.xlo, x);
            b.xhi = std::max(b.xhi, x);
            b.ylo = std::min(b.ylo, y);
            b.yhi = std::max(b.yhi, y);
            b.cost = std::min(b.cost, tc);
            merged = true;
            break;
          }
        }
        if (!merged) {
          clustered_boxes.push_back({x, y, x, y, z, z, tc});
        }
      }
    }
    CHECK(clustered_boxes.size() <= point_boxes.size(),
          "case %d: clustered boxes grew (%zu vs %zu)",
          c,
          clustered_boxes.size(),
          point_boxes.size());
    total_point_boxes += point_boxes.size();
    total_clustered_boxes += clustered_boxes.size();

    PathSearch ps(g, f);
    // Reference: unclustered point boxes with pi_H and ray_fast_forward =
    // false.
    q.target_boxes = point_boxes;
    q.future_cost = nullptr;
    q.ray_fast_forward = false;
    const SearchResult ref = ps.run(q);

    // Clustered boxes with pi_H, L1, Simple, General.
    q.target_boxes = clustered_boxes;
    q.ray_fast_forward = true;
    const SearchResult r_pih = ps.run(q);
    CHECK(r_pih.found == ref.found && (!ref.found || r_pih.cost == ref.cost),
          "case %d: clustered pi_H mismatch %lld vs %lld",
          c,
          static_cast<long long>(r_pih.cost),
          static_cast<long long>(ref.cost));
    settled_pih += r_pih.settled;

    PotentialOracle pot;
    const GCellGrid gcells{0, 0, tile, tile, 0, 0, span, span};
    for (const PotentialOracle::Model m : {PotentialOracle::Model::kL1,
                                           PotentialOracle::Model::kSimple,
                                           PotentialOracle::Model::kGeneral}) {
      pot.prepare(m, g, q, gcells, 3, 4);
      q.future_cost = &pot;
      const SearchResult r = ps.run(q);
      CHECK(r.found == ref.found && (!ref.found || r.cost == ref.cost),
            "case %d model %d: cost mismatch %lld vs %lld",
            c,
            static_cast<int>(m),
            static_cast<long long>(r.cost),
            static_cast<long long>(ref.cost));
      if (m == PotentialOracle::Model::kSimple) {
        settled_simple += r.settled;
      } else if (m == PotentialOracle::Model::kGeneral) {
        settled_general += r.settled;
      }
    }
  }
  CHECK(total_clustered_boxes * 2 <= total_point_boxes,
        "expected >=2x box reduction: clustered=%zu point=%zu",
        total_clustered_boxes,
        total_point_boxes);
  std::printf(
      "clustered target boxes: boxes %zu -> %zu | settled pi_H=%lld "
      "simple=%lld general=%lld\n",
      total_point_boxes,
      total_clustered_boxes,
      static_cast<long long>(settled_pih),
      static_cast<long long>(settled_simple),
      static_cast<long long>(settled_general));
}

void testSimplePotentialRayDelta()
{
  std::mt19937 rng(314159);
  int64_t checked = 0;
  int64_t hits = 0;
  for (int c = 0; c < 100; c++) {
    const int Z = 3 + static_cast<int>(rng() % 5);
    LayerCostRates rates;
    rates.horizontal.resize(Z);
    rates.vertical.resize(Z);
    rates.via_up.resize(Z - 1);
    const bool unidirectional = (c % 2 == 0);
    for (int z = 0; z < Z; z++) {
      const bool horiz = (z % 2 == 0);
      const Cost pref = (c % 5 == 0 && z == 2) ? 3 : 4;
      const Cost jog = unidirectional ? kInfCost : 16;
      rates.horizontal[z] = horiz ? pref : jog;
      rates.vertical[z] = horiz ? jog : pref;
      if (z + 1 < Z) {
        rates.via_up[z] = (c % 7 == 0 && z == 1) ? kInfCost : (40 + (z * 10));
      }
    }
    const int nt = 1 + static_cast<int>(rng() % 8);
    std::vector<TargetRectangle> targets;
    for (int t = 0; t < nt; t++) {
      const Coord x0 = 200 + static_cast<Coord>(rng() % 400);
      const Coord y0 = 200 + static_cast<Coord>(rng() % 400);
      targets.push_back({x0,
                         y0,
                         x0 + static_cast<Coord>(rng() % 40),
                         y0 + static_cast<Coord>(rng() % 40),
                         static_cast<int>(rng() % Z),
                         static_cast<Cost>(rng() % 200)});
    }
    SimplePotential sp;
    sp.prepare(rates, targets);
    for (int q = 0; q < 200; q++) {
      const int z = static_cast<int>(rng() % Z);
      const bool horiz = (z % 2 == 0);
      const Coord x = static_cast<Coord>(rng() % 900);
      const Coord y = static_cast<Coord>(rng() % 900);
      const Coord step
          = (rng() % 2 == 0 ? 1 : -1) * static_cast<Coord>(1 + rng() % 50);
      const Coord x2 = horiz ? (x + step) : x;
      const Coord y2 = horiz ? y : (y + step);
      const Cost h1 = sp.query(z, x, y);
      const Cost h2 = sp.query(z, x2, y2);
      // Cross-check fast query paths (fast_two_func_, fast_uni_, dominance
      // pruning) against the O(l) Theorem 3 sweep reference.
      Cost ref_h1 = kInfCost;
      for (const TargetRectangle& t : targets) {
        const Cost dx = std::max<Cost>({0, t.xlo - x, x - t.xhi});
        const Cost dy = std::max<Cost>({0, t.ylo - y, y - t.yhi});
        const Cost d = sp.pointDistanceSweep(t.z, z, dx, dy);
        if (d < kInfCost && t.terminal_cost < kInfCost) {
          ref_h1 = std::min(ref_h1, std::min(kInfCost, d + t.terminal_cost));
        }
      }
      CHECK(h1 == ref_h1,
            "case %d q %d z=%d: query=%lld != sweep_ref=%lld",
            c,
            q,
            z,
            static_cast<long long>(h1),
            static_cast<long long>(ref_h1));
      Cost delta = 0;
      if (h1 < kInfCost
          && sp.rayDelta(z, horiz, horiz ? x : y, horiz ? x2 : y2, delta)) {
        hits++;
        CHECK(h1 + delta == h2,
              "case %d q %d z=%d horiz=%d: h1=%lld + delta=%lld != h2=%lld",
              c,
              q,
              z,
              horiz ? 1 : 0,
              static_cast<long long>(h1),
              static_cast<long long>(delta),
              static_cast<long long>(h2));
      }
      checked++;
    }
  }
  CHECK(hits > 0, "expected positive rayDelta hits");
  std::printf("SimplePotential rayDelta: %lld/%lld hits, 0 failures\n",
              static_cast<long long>(hits),
              static_cast<long long>(checked));
}

}  // namespace

int main()
{
  testSearchQueueBeatsTop();
  testSimplePotentialRayDelta();
  testRayFastForwardBitExact();
  testClusteredTargetBoxesAndPotentials();
  if (failures != 0) {
    std::printf("FAILED: %d failures\n", failures);
    return 1;
  }
  std::printf("PASS\n");
  return 0;
}
