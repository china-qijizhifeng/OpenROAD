// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Unit tests for:
// 1. Per-layer blocked-track pricing for vias and jogs (Ahrens et al.,
//    arXiv:2111.06169, Sec. 5.1) via br::computeBlockedTrackCosts.
// 2. Strict admissibility and consistency of pi_H (TargetBoxBound) and
//    PotentialOracle (kL1, kSimple, kGeneral) with per-layer via/jog costs,
//    plus exactness of PathSearch and IntervalSearch against Dijkstra.
// 3. Spatial checkerboard partitioning (br::buildCheckerboardPlan) and
//    thread-count-independent deterministic parallel reservation updates on
//    ShapeGrid + FastGrid (incremental vs. deferred partial rebuild).

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <thread>
#include <vector>

#include "br/BrCore.h"
#include "br/BrDistanceRules.h"
#include "br/BrFastGrid.h"
#include "br/BrGeometry.h"
#include "br/BrPinAccess.h"
#include "br/BrPotential.h"
#include "br/BrPotentialOracle.h"
#include "br/BrShapeGrid.h"
#include "br/BrTrackGraph.h"
#include "br/BrWireModel.h"

using namespace drt::br;

namespace {

struct LayerSpec
{
  bool horizontal;
  Coord pitch;
  Coord width;
  Coord spacing;
  bool jogs;
};

struct ViaSpec
{
  Coord bottom_half_x;
  Coord bottom_half_y;
  Coord cut_half;
  Coord top_half_x;
  Coord top_half_y;
};

void buildTech(const std::vector<LayerSpec>& layers,
               const std::vector<ViaSpec>& vias,
               ShapeClassTable& classes,
               WireType& wire_type)
{
  const int num_z = static_cast<int>(layers.size());
  std::vector<LayerRules> rules;
  WireTypeGeometry geom;
  geom.name = "default";
  for (int z = 0; z < num_z; z++) {
    LayerRules lr;
    lr.via_layer = false;
    lr.horizontal = layers[z].horizontal;
    lr.spacing = SpacingTable::constant(layers[z].spacing);
    rules.push_back(lr);
    geom.width.push_back(layers[z].width);
    if (z + 1 < num_z) {
      LayerRules vr;
      vr.via_layer = true;
      vr.horizontal = layers[z].horizontal;
      vr.spacing = SpacingTable::constant(vias[z].cut_half * 2);
      rules.push_back(vr);
      geom.via.push_back({true,
                          {-vias[z].bottom_half_x,
                           -vias[z].bottom_half_y,
                           vias[z].bottom_half_x,
                           vias[z].bottom_half_y},
                          {-vias[z].cut_half,
                           -vias[z].cut_half,
                           vias[z].cut_half,
                           vias[z].cut_half},
                          {-vias[z].top_half_x,
                           -vias[z].top_half_y,
                           vias[z].top_half_x,
                           vias[z].top_half_y}});
    }
  }
  classes.setLayers(std::move(rules));
  wire_type = makeWireType(geom, classes);
}

int testBlockedTrackCostDerivation()
{
  int fails = 0;
  // 1. Uniform pitch layers with standard pads (pads fit within 1 track).
  {
    const std::vector<LayerSpec> layers{
        {true, 140, 70, 65, true},
        {false, 140, 70, 65, true},
        {true, 140, 70, 65, true},
    };
    const std::vector<ViaSpec> vias{
        {35, 35, 35, 35, 35},
        {35, 35, 35, 35, 35},
    };
    ShapeClassTable classes;
    WireType wt;
    buildTech(layers, vias, classes, wt);
    const BlockedTrackCosts costs = computeBlockedTrackCosts(
        classes, wt, {140, 140, 140}, {true, true, true}, 10);
    for (int z = 0; z < 3; z++) {
      if (costs.jog_factor[z] != 10) {
        std::printf("uniform jog_factor[%d]=%lld != 10\n",
                    z,
                    static_cast<long long>(costs.jog_factor[z]));
        fails++;
      }
    }
    for (int z = 0; z < 2; z++) {
      // Standard via blocks 1 extra track on adj layer; k-pitch jog blocks k-1.
      // Bridge beats jog strictly iff k - 1 > 1 <=> k >= 3.
      if (costs.bridge_crossover_up[z] != 3
          || costs.bridge_crossover_down[z] != 3) {
        std::printf("uniform crossover[%d] up=%d down=%d != 3\n",
                    z,
                    costs.bridge_crossover_up[z],
                    costs.bridge_crossover_down[z]);
        fails++;
      }
      const int64_t vc = costs.via_cost[z];
      // Verify iff condition: bridge < jog iff k >= 3.
      for (int k = 1; k <= 6; k++) {
        const int64_t jog_cost = costs.jog_factor[z] * k * 140;
        const int64_t bridge_cost = 2 * vc + k * 140;
        const bool bridge_cheaper = bridge_cost < jog_cost;
        if (bridge_cheaper != (k >= 3)) {
          std::printf("uniform iff failed z=%d k=%d bridge=%lld jog=%lld\n",
                      z,
                      k,
                      static_cast<long long>(bridge_cost),
                      static_cast<long long>(jog_cost));
          fails++;
        }
      }
    }
  }

  // 2. Multi-tier pitch stack (Nangate45-like M2..M10): verify upper metal via
  //    cost scales > 10x lower metal AND satisfies iff on both sides of
  //    pitch transitions (e.g. 280 -> 800).
  {
    const std::vector<LayerSpec> layers{
        {false, 190, 70, 65, true},     // M2
        {true, 140, 70, 65, true},      // M3
        {false, 280, 140, 140, true},   // M4
        {true, 280, 140, 140, true},    // M5
        {false, 280, 140, 140, true},   // M6
        {true, 800, 400, 400, true},    // M7
        {false, 800, 400, 400, true},   // M8
        {true, 1600, 800, 800, true},   // M9
        {false, 1600, 800, 800, true},  // M10
    };
    const std::vector<ViaSpec> vias{
        {35, 35, 35, 35, 35},       // V23
        {35, 35, 35, 70, 70},       // V34
        {70, 70, 70, 70, 70},       // V45
        {70, 70, 70, 70, 70},       // V56
        {70, 70, 70, 200, 200},     // V67
        {200, 200, 200, 200, 200},  // V78
        {200, 200, 200, 400, 400},  // V89
        {400, 400, 400, 400, 400},  // V910
    };
    ShapeClassTable classes;
    WireType wt;
    buildTech(layers, vias, classes, wt);
    std::vector<Coord> pitches;
    std::vector<bool> jogs;
    for (const LayerSpec& l : layers) {
      pitches.push_back(l.pitch);
      jogs.push_back(l.jogs);
    }
    const BlockedTrackCosts costs
        = computeBlockedTrackCosts(classes, wt, pitches, jogs, 10);
    // M9-M10 via cost should be >= 10x M2-M3 via cost.
    if (costs.via_cost.back() < 9 * costs.via_cost.front()) {
      std::printf("upper via cost %lld not >> lower via cost %lld\n",
                  static_cast<long long>(costs.via_cost.back()),
                  static_cast<long long>(costs.via_cost.front()));
      fails++;
    }
    // Check M2(190) <-> M3(140) (via index 0): both require strictly fewer
    // blocked tracks (k = 3), and the intervals overlap so iff holds on both.
    if (costs.bridge_crossover_up[0] != 3
        || costs.bridge_crossover_down[0] != 3) {
      std::printf("M2-M3 crossover up=%d down=%d expected 3/3\n",
                  costs.bridge_crossover_up[0],
                  costs.bridge_crossover_down[0]);
      fails++;
    }
    const int64_t vc23 = costs.via_cost[0];
    for (int k = 1; k <= 6; k++) {
      if ((2 * vc23 + k * 190 < 10 * k * 190) != (k >= 3)) {
        std::printf("M2->M3 iff failed at k=%d vc=%lld\n",
                    k,
                    static_cast<long long>(vc23));
        fails++;
      }
      if ((2 * vc23 + k * 140 < 10 * k * 140) != (k >= 3)) {
        std::printf("M3->M2 iff failed at k=%d vc=%lld\n",
                    k,
                    static_cast<long long>(vc23));
        fails++;
      }
    }
    // Check M6(280) <-> M7(800) transition (via index 4):
    // M6->M7: bridge blocks 800, jog blocks (k-1)*280 -> crossover k=4.
    // M7->M6: bridge blocks 1 track, jog blocks k-1 tracks -> crossover k=3.
    if (costs.bridge_crossover_up[4] != 4
        || costs.bridge_crossover_down[4] != 3) {
      std::printf("M6-M7 crossover up=%d down=%d expected 4/3\n",
                  costs.bridge_crossover_up[4],
                  costs.bridge_crossover_down[4]);
      fails++;
    }
    if (costs.via_cost[4] <= costs.via_cost[3]
        || costs.via_cost[5] <= costs.via_cost[4]) {
      std::printf("upper tier via costs not monotonic: %lld, %lld, %lld\n",
                  static_cast<long long>(costs.via_cost[3]),
                  static_cast<long long>(costs.via_cost[4]),
                  static_cast<long long>(costs.via_cost[5]));
      fails++;
    }
  }

  // 3. Fat via pad blocking neighboring tracks (sky130hd M4-M5 style).
  {
    const std::vector<LayerSpec> layers{
        {false, 920, 300, 300, true},    // met4
        {true, 3400, 1600, 1600, true},  // met5
    };
    const std::vector<ViaSpec> vias{
        {590, 590, 400, 710, 710},  // M4M5: 590+150+300=1040 > 920 -> 3 tracks
    };
    ShapeClassTable classes;
    WireType wt;
    buildTech(layers, vias, classes, wt);
    const BlockedTrackCosts costs
        = computeBlockedTrackCosts(classes, wt, {920, 3400}, {true, true}, 10);
    if (costs.bridge_tracks_lower[0] != 3
        || costs.bridge_tracks_upper[0] != 1) {
      std::printf("fat via pad tracks lower=%d upper=%d expected 3/1\n",
                  costs.bridge_tracks_lower[0],
                  costs.bridge_tracks_upper[0]);
      fails++;
    }
    // On met4, two fat pads block 4 extra tracks on met4 + 1 track on met5:
    // 4*920 + 3400 = 7080 -> jog needs (k-1)*920 > 7080 -> k >= 9.
    if (costs.bridge_crossover_up[0] != 9) {
      std::printf("fat via crossover_up=%d expected 9\n",
                  costs.bridge_crossover_up[0]);
      fails++;
    }
    if (costs.via_cost[0] <= 20000) {
      std::printf("fat via cost too small: %lld\n",
                  static_cast<long long>(costs.via_cost[0]));
      fails++;
    }
  }

  // 4. Unidirectional lower layer + bidirectional upper layer (asap7 M7->M8).
  {
    const std::vector<LayerSpec> layers{
        {false, 64, 32, 32, false},  // M7 unidirectional
        {true, 80, 40, 40, true},    // M8 bidirectional
    };
    const std::vector<ViaSpec> vias{
        {16, 16, 16, 20, 20},
    };
    ShapeClassTable classes;
    WireType wt;
    buildTech(layers, vias, classes, wt);
    const BlockedTrackCosts costs
        = computeBlockedTrackCosts(classes, wt, {64, 80}, {false, true}, 10);
    // M8->M7: bridge blocks 1 track, jog blocks k-1 tracks -> crossover k=3.
    const int64_t vc = costs.via_cost[0];
    if ((2 * vc + 160 < 10 * 160) || !(2 * vc + 240 < 10 * 240)) {
      std::printf("uni/bi transition iff failed: vc=%lld\n",
                  static_cast<long long>(vc));
      fails++;
    }
  }

  return fails;
}

class ZeroOracle final : public FutureCostOracle
{
 public:
  Cost query(int, Coord, Coord) const override { return 0; }
};

int testFutureCostAdmissibilityAndSearch()
{
  int fails = 0;
  // Build a 4-layer graph with strongly varying per-layer blocked-track costs
  // (pitches 140, 140, 280, 800).
  const std::vector<LayerSpec> specs{
      {true, 140, 70, 65, true},
      {false, 140, 70, 65, true},
      {true, 280, 140, 140, true},
      {false, 800, 400, 400, true},
  };
  const std::vector<ViaSpec> vias{
      {35, 35, 35, 35, 35},
      {35, 35, 35, 70, 70},
      {70, 70, 70, 200, 200},
  };
  ShapeClassTable classes;
  WireType wt;
  buildTech(specs, vias, classes, wt);
  std::vector<Coord> pitches;
  std::vector<bool> jogs;
  for (const LayerSpec& s : specs) {
    pitches.push_back(s.pitch);
    jogs.push_back(s.jogs);
  }
  const BlockedTrackCosts costs
      = computeBlockedTrackCosts(classes, wt, pitches, jogs, 10);

  auto make_graph = [&](const Cost wire_unit) {
    TrackGraph g;
    g.wire_unit = wire_unit;
    g.tiles_x = 4;
    g.tiles_y = 4;
    const Coord max_coord = 3200;
    for (int z = 0; z < 4; z++) {
      TrackLayer tl;
      tl.horizontal = specs[z].horizontal;
      tl.jogs = specs[z].jogs;
      tl.jog_factor = costs.jog_factor[z] * wire_unit;
      tl.jog_factor_low = (z == 0 ? 4 : costs.jog_factor[z]) * wire_unit;
      for (Coord c = 0; c <= max_coord; c += specs[z].pitch) {
        tl.tracks.push_back(c);
      }
      g.layers.push_back(std::move(tl));
    }
    for (int z = 0; z < 4; z++) {
      std::vector<Coord> pos;
      for (const int nz : {z - 1, z + 1}) {
        if (nz >= 0 && nz < 4) {
          pos.insert(pos.end(),
                     g.layers[nz].tracks.begin(),
                     g.layers[nz].tracks.end());
        }
      }
      std::ranges::sort(pos);
      pos.erase(std::ranges::unique(pos).begin(), pos.end());
      g.layers[z].positions = std::move(pos);
    }
    for (int z = 0; z < 3; z++) {
      g.via_cost.push_back(costs.via_cost[z] * wire_unit);
    }
    g.finalize([](Coord x) { return std::clamp(x / 900, 0, 3); },
               [](Coord y) { return std::clamp(y / 900, 0, 3); });
    return g;
  };

  std::mt19937 rng(4040);
  for (const Cost wire_unit : {Cost{1}, Cost{4}}) {
    const TrackGraph g = make_graph(wire_unit);
    FastGrid grid;
    grid.init(&g, 1);
    const GCellGrid ggrid{0, 0, 900, 900, 0, 3600, 0, 3600};

    for (int trial = 0; trial < 20; trial++) {
      Region region;
      region.init(g.numLayers(), g.tiles_x, g.tiles_y);
      for (int z = 0; z < g.numLayers(); z++) {
        for (int tx = 0; tx < g.tiles_x; tx++) {
          for (int ty = 0; ty < g.tiles_y; ty++) {
            if (trial % 3 != 0 || (tx + ty) % 3 != 1 || z >= 2) {
              region.allow(z, tx, ty);
            }
          }
        }
      }

      auto random_vertex = [&]() {
        const int z = static_cast<int>(rng() % g.numLayers());
        const TrackLayer& l = g.layers[z];
        for (int tries = 0; tries < 50; tries++) {
          const int i = static_cast<int>(rng() % l.numTracks());
          const int j = static_cast<int>(rng() % l.numPositions());
          if (region.contains(l, z, i, j)) {
            return g.vertex(z, i, j);
          }
        }
        return g.vertex(3, 0, 0);
      };

      SearchRequest req;
      req.net = 0;
      req.region = &region;
      req.exact_future_cost = true;
      req.sources.emplace_back(random_vertex(), 0);
      const int ntargets = 1 + static_cast<int>(rng() % 3);
      for (int t = 0; t < ntargets; t++) {
        const size_t tv = random_vertex();
        const Cost tcost = static_cast<Cost>((rng() % 50) * wire_unit);
        req.targets.push_back({tv, tcost, t});
        int z, i, j;
        g.decode(tv, z, i, j);
        const auto [x, y] = g.layers[z].point(i, j);
        req.target_boxes.push_back({x, y, x, y, z, z, tcost});
      }
      if (wire_unit == 4) {
        req.discount_rate = 3;
        const int z = 0;
        const TrackLayer& l = g.layers[z];
        if (l.numTracks() > 1 && l.numPositions() > 3) {
          req.discounts.push_back({z, 1, 0, std::min(5, l.numPositions() - 1)});
        }
      }

      // Check consistency of TargetBoxBound (pi_H) and all PotentialOracle
      // models on every track graph edge in the region.
      std::vector<Cost> via_prefix(g.numLayers(), 0);
      for (int z = 1; z < g.numLayers(); z++) {
        via_prefix[z] = via_prefix[z - 1] + g.via_cost[z - 1];
      }
      TargetBoxBound boxes;
      boxes.setup(req, via_prefix, g.minViaCost());
      const Cost min_rate = req.discounts.empty()
                                ? g.wire_unit
                                : std::min(g.wire_unit, req.discount_rate);

      auto check_potential = [&](const char* name, auto&& pi_fn) {
        for (const auto& t : req.targets) {
          int z, i, j;
          g.decode(t.vertex, z, i, j);
          const auto [x, y] = g.layers[z].point(i, j);
          const Cost pt = pi_fn(z, x, y);
          if (pt > t.cost) {
            std::printf("%s inadmissible at target: %lld > %lld\n",
                        name,
                        static_cast<long long>(pt),
                        static_cast<long long>(t.cost));
            fails++;
          }
        }
        for (int z = 0; z < g.numLayers(); z++) {
          const TrackLayer& l = g.layers[z];
          for (int i = 0; i < l.numTracks(); i++) {
            for (int j = 0; j < l.numPositions(); j++) {
              if (!region.contains(l, z, i, j)) {
                continue;
              }
              const auto [x, y] = l.point(i, j);
              const Cost pu = pi_fn(z, x, y);
              if (pu >= kInfCost) {
                continue;
              }
              // Preferred edge to j + 1 (exact cost: discount_rate only on
              // discounted runs, wire_unit elsewhere).
              if (j + 1 < l.numPositions() && region.contains(l, z, i, j + 1)) {
                const auto [x2, y2] = l.point(i, j + 1);
                const Cost dist = std::abs(l.positions[j + 1] - l.positions[j]);
                bool disc = false;
                for (const DiscountRun& run : req.discounts) {
                  if (run.z == z && run.i == i && j >= run.jlo && j < run.jhi) {
                    disc = true;
                    break;
                  }
                }
                const Cost edge
                    = dist * (disc ? req.discount_rate : g.wire_unit);
                const Cost pw = pi_fn(z, x2, y2);
                if (pu > edge + pw || pw > edge + pu) {
                  std::printf(
                      "%s inconsistent pref edge z=%d: %lld vs %lld + %lld\n",
                      name,
                      z,
                      static_cast<long long>(pu),
                      static_cast<long long>(edge),
                      static_cast<long long>(pw));
                  fails++;
                  return;
                }
              }
              // Jog edge to i + 1.
              if (l.jogs && i + 1 < l.numTracks()
                  && region.contains(l, z, i + 1, j)) {
                const auto [x2, y2] = l.point(i + 1, j);
                const Cost dist = std::abs(l.tracks[i + 1] - l.tracks[i]);
                const Cost edge
                    = dist * std::min(l.jog_factor, l.jog_factor_low);
                const Cost pw = pi_fn(z, x2, y2);
                if (pu > edge + pw) {
                  std::printf(
                      "%s inconsistent jog edge z=%d: %lld > %lld + %lld\n",
                      name,
                      z,
                      static_cast<long long>(pu),
                      static_cast<long long>(edge),
                      static_cast<long long>(pw));
                  fails++;
                  return;
                }
              }
              // Via edge up to z + 1.
              if (z + 1 < g.numLayers() && l.up_track[j] >= 0
                  && l.up_pos[i] >= 0
                  && region.contains(
                      g.layers[z + 1], z + 1, l.up_track[j], l.up_pos[i])) {
                const Cost pw = pi_fn(z + 1, x, y);
                if (pu > g.via_cost[z] + pw) {
                  std::printf(
                      "%s inconsistent via edge z=%d: %lld > %lld + %lld\n",
                      name,
                      z,
                      static_cast<long long>(pu),
                      static_cast<long long>(g.via_cost[z]),
                      static_cast<long long>(pw));
                  fails++;
                  return;
                }
              }
            }
          }
        }
      };

      check_potential("pi_H", [&](int z, Coord x, Coord y) {
        return boxes.at(z, x, y, min_rate);
      });

      ZeroOracle zero;
      SearchRequest ref_req = req;
      ref_req.future_cost = &zero;
      PathSearch ref_search(g, grid);
      const SearchResult ref = ref_search.run(ref_req);

      // PathSearch with pi_H.
      PathSearch pi_search(g, grid);
      const SearchResult r_pi = pi_search.run(req);
      if (r_pi.found != ref.found || (ref.found && r_pi.cost != ref.cost)) {
        std::printf("PathSearch pi_H mismatch: found %d/%d cost %lld/%lld\n",
                    r_pi.found,
                    ref.found,
                    static_cast<long long>(r_pi.cost),
                    static_cast<long long>(ref.cost));
        fails++;
      }

      // PathSearch with PotentialOracle (kL1, kSimple, kGeneral).
      for (const PotentialOracle::Model model :
           {PotentialOracle::Model::kL1,
            PotentialOracle::Model::kSimple,
            PotentialOracle::Model::kGeneral}) {
        PotentialOracle oracle;
        oracle.prepare(model, g, req, ggrid, 3, wire_unit);
        check_potential("PotentialOracle", [&](int z, Coord x, Coord y) {
          return oracle.query(z, x, y);
        });
        SearchRequest oreq = req;
        oreq.future_cost = &oracle;
        PathSearch osearch(g, grid);
        const SearchResult r_o = osearch.run(oreq);
        if (r_o.found != ref.found || (ref.found && r_o.cost != ref.cost)) {
          std::printf(
              "PathSearch PotentialOracle(%d) mismatch: found %d/%d cost "
              "%lld/%lld\n",
              static_cast<int>(model),
              r_o.found,
              ref.found,
              static_cast<long long>(r_o.cost),
              static_cast<long long>(ref.cost));
          fails++;
        }
      }

      // IntervalSearch with pi_H when wire_unit == 1.
      if (wire_unit == 1) {
        IntervalSearch iv_search(g, grid);
        const SearchResult r_iv = iv_search.run(req);
        if (r_iv.found != ref.found || (ref.found && r_iv.cost != ref.cost)) {
          std::printf(
              "IntervalSearch pi_H mismatch: found %d/%d cost %lld/%lld\n",
              r_iv.found,
              ref.found,
              static_cast<long long>(r_iv.cost),
              static_cast<long long>(ref.cost));
          fails++;
        }
      }
    }
  }
  return fails;
}

int testCheckerboardPlanAndParallelReservations()
{
  int fails = 0;
  std::mt19937 rng(4041);

  // 1. Verify buildCheckerboardPlan invariants across random 2D box layouts.
  for (int trial = 0; trial < 200; trial++) {
    const int n = 20 + static_cast<int>(rng() % 200);
    std::vector<std::array<int, 4>> boxes;
    boxes.reserve(n);
    for (int k = 0; k < n; k++) {
      const int x0 = static_cast<int>(rng() % 40);
      const int y0 = static_cast<int>(rng() % 40);
      const int w = (rng() % 20 == 0) ? static_cast<int>(rng() % 12)
                                      : static_cast<int>(rng() % 3);
      const int h = (rng() % 20 == 0) ? static_cast<int>(rng() % 12)
                                      : static_cast<int>(rng() % 3);
      boxes.push_back({x0, y0, x0 + w, y0 + h});
    }
    const int block_size = 4 + static_cast<int>(rng() % 8);
    const CheckerboardPlan plan = buildCheckerboardPlan(boxes, block_size);

    std::vector<int> seen(n, 0);
    for (const auto& round : plan.rounds) {
      for (size_t b = 0; b < round.size(); b++) {
        for (size_t p = 0; p < round[b].size(); p++) {
          const int k = round[b][p];
          if (k < 0 || k >= n) {
            fails++;
            continue;
          }
          seen[k]++;
          if (p > 0 && round[b][p - 1] >= k) {
            std::printf("bin not sorted\n");
            fails++;
          }
        }
        // Every box in bin b must be disjoint from every box in bin b2 > b.
        for (size_t b2 = b + 1; b2 < round.size(); b2++) {
          for (const int ka : round[b]) {
            for (const int kb : round[b2]) {
              const auto& a = boxes[ka];
              const auto& c = boxes[kb];
              const bool overlap = a[0] <= c[2] && c[0] <= a[2] && a[1] <= c[3]
                                   && c[1] <= a[3];
              if (overlap) {
                std::printf("checkerboard overlap between bins in round!\n");
                fails++;
                return fails;
              }
            }
          }
        }
      }
    }
    for (const int k : plan.remainder) {
      if (k < 0 || k >= n) {
        fails++;
        continue;
      }
      seen[k]++;
    }
    for (int k = 0; k < n; k++) {
      if (seen[k] != 1) {
        std::printf("item %d seen %d times\n", k, seen[k]);
        fails++;
      }
    }
  }

  // 2. Verify deterministic thread-count-independent parallel reservation
  //    writes on ShapeGrid + FastGrid (serial vs. 4-thread incremental vs.
  //    4-thread deferred + partial rebuild).
  const std::vector<LayerSpec> specs{
      {true, 20, 10, 10, true},
      {false, 20, 10, 10, true},
      {true, 40, 20, 20, true},
  };
  const std::vector<ViaSpec> vias{
      {5, 5, 5, 5, 5},
      {5, 5, 5, 10, 10},
  };
  ShapeClassTable classes;
  WireType wt;
  buildTech(specs, vias, classes, wt);
  std::vector<WireType> wire_types{wt};

  const int tiles_x = 12;
  const int tiles_y = 12;
  const Coord tile_size = 100;
  TrackGraph graph;
  graph.tiles_x = tiles_x;
  graph.tiles_y = tiles_y;
  for (int z = 0; z < 3; z++) {
    TrackLayer tl;
    tl.horizontal = specs[z].horizontal;
    tl.jogs = true;
    tl.jog_factor = 10;
    tl.jog_factor_low = 10;
    for (Coord c = 0; c < tiles_x * tile_size; c += specs[z].pitch) {
      tl.tracks.push_back(c);
    }
    graph.layers.push_back(std::move(tl));
  }
  for (int z = 0; z < 3; z++) {
    std::vector<Coord> pos;
    for (const int nz : {z - 1, z + 1}) {
      if (nz >= 0 && nz < 3) {
        pos.insert(pos.end(),
                   graph.layers[nz].tracks.begin(),
                   graph.layers[nz].tracks.end());
      }
    }
    std::ranges::sort(pos);
    pos.erase(std::ranges::unique(pos).begin(), pos.end());
    graph.layers[z].positions = std::move(pos);
  }
  graph.via_cost = {200, 400};
  graph.finalize(
      [=](Coord x) { return std::clamp(x / tile_size, 0, tiles_x - 1); },
      [=](Coord y) { return std::clamp(y / tile_size, 0, tiles_y - 1); });

  struct InstReservation
  {
    int net = 0;
    int grid_layer = 0;
    Rect rect;
    ClassId cls = 0;
  };
  std::vector<InstReservation> items;
  std::vector<std::array<int, 4>> tile_boxes;
  for (int k = 0; k < 160; k++) {
    const Coord x = 40 + static_cast<Coord>(rng() % (tiles_x * tile_size - 80));
    const Coord y = 40 + static_cast<Coord>(rng() % (tiles_y * tile_size - 80));
    const Rect r{x - 5, y - 5, x + 15, y + 5};
    const int g = (k % 2 == 0) ? 0 : 2;  // layer 0 or 1
    const ClassId cls = wt.preferred[g / 2].cls;
    items.push_back({k, g, r, cls});
    const int tx0 = std::max(0, (r.xlo - tile_size) / tile_size);
    const int ty0 = std::max(0, (r.ylo - tile_size) / tile_size);
    const int tx1 = std::min(tiles_x - 1, (r.xhi + tile_size) / tile_size);
    const int ty1 = std::min(tiles_y - 1, (r.yhi + tile_size) / tile_size);
    tile_boxes.push_back({tx0, ty0, tx1, ty1});
  }
  const CheckerboardPlan plan = buildCheckerboardPlan(tile_boxes, 6);

  auto run_mode = [&](const int threads, const bool defer_fast_grid) {
    ShapeGrid sg;
    std::vector<ShapeGridLayerGeometry> geoms;
    for (int g = 0; g < classes.numLayers(); g++) {
      ShapeGridLayerGeometry lg;
      lg.horizontal = classes.layer(g).horizontal;
      lg.along_origin = 0;
      lg.cross_origin = 0;
      lg.along_cell = 20;
      lg.cross_cell = 20;
      lg.along_cells = (tiles_x * tile_size) / 20;
      lg.cross_cells = (tiles_y * tile_size) / 20;
      geoms.push_back(lg);
    }
    sg.init(&classes,
            geoms,
            ChunkAxis{0, tile_size, tiles_x},
            ChunkAxis{0, tile_size, tiles_y});
    DistanceRuleChecker checker;
    checker.init(&sg);
    FastGrid fg;
    fg.init(&graph, 1);
    FastGridBuilder builder;
    builder.init(&graph, &wire_types, 1, &checker, &fg);
    for (const auto& job : builder.rebuildJobs()) {
      builder.rebuildVertices(job[0], job[1], job[2]);
      builder.rebuildJogBits(job[0], job[1], job[2]);
    }

    std::vector<uint8_t> accepted(items.size(), 0);
    auto process_item = [&](const int k, ShapeGridWriteCache& cache) {
      const InstReservation& item = items[k];
      if (checker.shapeLevel(item.grid_layer, item.rect, item.cls, 3, item.net)
          != kLegal) {
        return;
      }
      accepted[k] = 1;
      sg.insert(item.grid_layer,
                item.rect,
                item.cls,
                ShapeType::kReservation,
                item.net,
                cache);
      if (!defer_fast_grid) {
        builder.shapeInserted(item.grid_layer,
                              PlacedShape{item.rect, item.cls, 3},
                              kNotRemovable);
      }
    };

    for (const auto& round : plan.rounds) {
      if (threads <= 1) {
        ShapeGridWriteCache cache;
        for (const auto& bin : round) {
          for (const int k : bin) {
            process_item(k, cache);
          }
        }
      } else {
        std::atomic<size_t> next_bin{0};
        std::vector<std::thread> workers;
        for (int t = 0; t < threads; t++) {
          workers.emplace_back([&]() {
            ShapeGridWriteCache cache;
            while (true) {
              const size_t b = next_bin.fetch_add(1);
              if (b >= round.size()) {
                break;
              }
              for (const int k : round[b]) {
                process_item(k, cache);
              }
            }
          });
        }
        for (std::thread& th : workers) {
          th.join();
        }
      }
    }
    {
      ShapeGridWriteCache cache;
      for (const int k : plan.remainder) {
        process_item(k, cache);
      }
    }
    if (defer_fast_grid) {
      // Partial rebuild on layers 0 and 1 (touched by reservations).
      for (const auto& job : builder.rebuildJobs()) {
        if (job[0] <= 1) {
          builder.rebuildVertices(job[0], job[1], job[2]);
        }
      }
      for (const auto& job : builder.rebuildJobs()) {
        if (job[0] <= 1) {
          builder.rebuildJogBits(job[0], job[1], job[2]);
        }
      }
    }

    // Fingerprint accepted decisions + every FastGrid vertex & via word.
    uint64_t digest = 1469598103934665603ULL;
    auto mix = [&](const uint64_t v) {
      digest ^= v;
      digest *= 1099511628211ULL;
    };
    for (const uint8_t a : accepted) {
      mix(a);
    }
    for (int z = 0; z < graph.numLayers(); z++) {
      const TrackLayer& l = graph.layers[z];
      for (int i = 0; i < l.numTracks(); i++) {
        for (int j = 0; j < l.numPositions(); j++) {
          mix(fg.wiringWord(z, i, j));
        }
        for (int c = 0; c < fg.numViaPositions(z); c++) {
          mix(fg.viaWord(z, i, c));
        }
      }
    }
    return digest;
  };

  const uint64_t d_serial = run_mode(1, false);
  const uint64_t d_par4_inc = run_mode(4, false);
  const uint64_t d_par4_def = run_mode(4, true);
  if (d_serial != d_par4_inc) {
    std::printf(
        "checkerboard parallel incremental digest mismatch: %016llx vs "
        "%016llx\n",
        static_cast<unsigned long long>(d_serial),
        static_cast<unsigned long long>(d_par4_inc));
    fails++;
  }
  if (d_serial != d_par4_def) {
    std::printf(
        "checkerboard parallel deferred digest mismatch: %016llx vs %016llx\n",
        static_cast<unsigned long long>(d_serial),
        static_cast<unsigned long long>(d_par4_def));
    fails++;
  }
  return fails;
}

}  // namespace

int main()
{
  int fails = 0;
  fails += testBlockedTrackCostDerivation();
  fails += testFutureCostAdmissibilityAndSearch();
  fails += testCheckerboardPlanAndParallelReservations();
  if (fails != 0) {
    std::printf("BonnRouteBlockedTrackCostTest FAILED (%d failures)\n", fails);
    return 1;
  }
  std::printf("BonnRouteBlockedTrackCostTest PASSED\n");
  return 0;
}
