// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Unit tests for BonnRoute Issue #36:
//  1. Component-level partial rip-up (BrPartialRipup): 2-pin fallback, 3-pin
//     single detached terminal, 4-pin multi-component split, redundant loop
//     remaining connected, patch-via coupling, stacked-via/dead-end leaf
//     pruning, and randomized BFS invariant verification across 2,000 random
//     multi-pin multi-layer nets.
//  2. Rip-up level protection across passes (ShapeGrid + DistanceRuleChecker +
//     FastGrid + PathSearch): pass 0 protects higher-level critical nets while
//     allowing level-1 rip-up; pass 1 unlocks higher removable levels while
//     keeping reservations/blockages non-removable.
//  3. Dynamic off-track access regeneration (BrOffTrackSearch +
//  BrBlockageGrid):
//     when all near-radius tracks are blocked by routed wires, regenerating
//     with expanded radius recovers clean legal off-track paths.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <queue>
#include <random>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include "br/BrBlockageGrid.h"
#include "br/BrCore.h"
#include "br/BrDistanceRules.h"
#include "br/BrFastGrid.h"
#include "br/BrGeometry.h"
#include "br/BrOffTrackSearch.h"
#include "br/BrPartialRipup.h"
#include "br/BrShapeGrid.h"
#include "br/BrTrackGraph.h"
#include "br/BrWireModel.h"

namespace {

using namespace drt::br;

int failures = 0;

#define CHECK(cond, ...)                                            \
  do {                                                              \
    if (!(cond)) {                                                  \
      failures++;                                                   \
      if (failures <= 30) {                                         \
        std::printf("FAIL %s:%d: %s: ", __FILE__, __LINE__, #cond); \
        std::printf(__VA_ARGS__);                                   \
        std::printf("\n");                                          \
      }                                                             \
    }                                                               \
  } while (0)

bool pointOn(const Coord x, const Coord y, const PartialWire& w)
{
  return x >= std::min(w.x0, w.x1) && x <= std::max(w.x0, w.x1)
         && y >= std::min(w.y0, w.y1) && y <= std::max(w.y0, w.y1);
}

bool segTouch(const PartialWire& a, const PartialWire& b)
{
  if (a.layer != b.layer) {
    return false;
  }
  return std::max(std::min(a.x0, a.x1), std::min(b.x0, b.x1))
             <= std::min(std::max(a.x0, a.x1), std::max(b.x0, b.x1))
         && std::max(std::min(a.y0, a.y1), std::min(b.y0, b.y1))
                <= std::min(std::max(a.y0, a.y1), std::max(b.y0, b.y1));
}

// Independent BFS verification of connectivity on kept non-patch wires + vias.
std::vector<int> bfsTermComponents(const std::vector<PartialWire>& wires,
                                   const std::vector<PartialVia>& vias,
                                   const std::vector<PartialTerm>& terms,
                                   const std::vector<uint8_t>& keep_wire,
                                   const std::vector<uint8_t>& keep_via)
{
  const int W = static_cast<int>(wires.size());
  const int V = static_cast<int>(vias.size());
  const int T = static_cast<int>(terms.size());
  const int N = W + V + T;
  std::vector<std::vector<int>> adj(N);
  for (int i = 0; i < W; i++) {
    if (!keep_wire[i] || wires[i].patch) {
      continue;
    }
    for (int k = i + 1; k < W; k++) {
      if (keep_wire[k] && !wires[k].patch && segTouch(wires[i], wires[k])) {
        adj[i].push_back(k);
        adj[k].push_back(i);
      }
    }
    for (int j = 0; j < V; j++) {
      if (keep_via[j]
          && (wires[i].layer == vias[j].layer1
              || wires[i].layer == vias[j].layer2)
          && pointOn(vias[j].x, vias[j].y, wires[i])) {
        adj[i].push_back(W + j);
        adj[W + j].push_back(i);
      }
    }
    for (int t = 0; t < T; t++) {
      if (terms[t].valid && wires[i].layer == terms[t].layer
          && pointOn(terms[t].x, terms[t].y, wires[i])) {
        adj[i].push_back(W + V + t);
        adj[W + V + t].push_back(i);
      }
    }
  }
  for (int j = 0; j < V; j++) {
    if (!keep_via[j]) {
      continue;
    }
    for (int k = j + 1; k < V; k++) {
      if (keep_via[k] && vias[j].x == vias[k].x && vias[j].y == vias[k].y
          && (vias[j].layer1 == vias[k].layer1
              || vias[j].layer1 == vias[k].layer2
              || vias[j].layer2 == vias[k].layer1
              || vias[j].layer2 == vias[k].layer2)) {
        adj[W + j].push_back(W + k);
        adj[W + k].push_back(W + j);
      }
    }
    for (int t = 0; t < T; t++) {
      if (terms[t].valid
          && (vias[j].layer1 == terms[t].layer
              || vias[j].layer2 == terms[t].layer)
          && vias[j].x == terms[t].x && vias[j].y == terms[t].y) {
        adj[W + j].push_back(W + V + t);
        adj[W + V + t].push_back(W + j);
      }
    }
  }
  std::vector<int> comp(N, -1);
  int cid = 0;
  for (int s = 0; s < N; s++) {
    if (comp[s] >= 0) {
      continue;
    }
    std::queue<int> q;
    q.push(s);
    comp[s] = cid;
    while (!q.empty()) {
      const int u = q.front();
      q.pop();
      for (const int v : adj[u]) {
        if (comp[v] < 0) {
          comp[v] = cid;
          q.push(v);
        }
      }
    }
    cid++;
  }
  std::vector<int> term_comp(T);
  for (int t = 0; t < T; t++) {
    term_comp[t] = comp[W + V + t];
  }
  return term_comp;
}

void testTwoPinFallback()
{
  const std::vector<PartialWire> wires = {
      {2, 0, 0, 100, 0, false, false},
      {2, 100, 0, 200, 0, false, true},
  };
  const std::vector<PartialVia> vias = {};
  const std::vector<PartialTerm> terms = {
      {2, 0, 0, true},
      {2, 200, 0, true},
  };
  const PartialRipupResult res = computePartialRipup(wires, vias, terms);
  CHECK(!res.usable, "2-pin cut must fall back to full rip-up");
  CHECK(res.components.empty(), "2-pin cut must have no surviving components");
  CHECK(!res.still_connected, "2-pin cut is not still_connected");
}

void testThreePinSingleDetachedAndStubPruned()
{
  // T-net: T0(0,0) -- (100,0) -- T1(200,0); branch (100,0) -- (100,50) --
  // (100,100) [conflicting] -- T2(100,150).
  // Removing the conflicting segment leaves a dead stub (100,0)--(100,50) that
  // must be pruned, keeping only T0--T1 and detaching T2 as a singleton.
  const std::vector<PartialWire> wires = {
      {2, 0, 0, 200, 0, false, false},       // 0: T0--T1 trunk (keep)
      {2, 100, 0, 100, 50, false, false},    // 1: dead stub after cut (prune!)
      {2, 100, 50, 100, 100, false, true},   // 2: conflicting (remove)
      {2, 100, 100, 100, 150, false, false}  // 3: T2 island (remove)
  };
  const std::vector<PartialVia> vias = {};
  const std::vector<PartialTerm> terms = {
      {2, 0, 0, true},
      {2, 200, 0, true},
      {2, 100, 150, true},
  };
  const PartialRipupResult res = computePartialRipup(wires, vias, terms);
  CHECK(res.usable, "3-pin T-net should use partial rip-up");
  CHECK(!res.still_connected, "T2 is detached");
  CHECK(res.components.size() == 1, "expected 1 surviving component");
  CHECK(res.components[0].terms == (std::vector<int>{0, 1}),
        "expected {0, 1} in surviving component");
  CHECK(res.singleton_terms == (std::vector<int>{2}),
        "expected T2 as singleton");
  CHECK(res.keep_wire == (std::vector<uint8_t>{1, 0, 0, 0}),
        "dead stub and T2 island must be pruned, keeping only wire 0");
}

void testFourPinSplitIntoTwoComponents()
{
  // H-net: left vertical T0(0,0)--T1(0,100) on L2; right vertical
  // T2(200,0)--T3(200,100) on L2; horizontal bridge on L4 via two vias, middle
  // segment conflicts. Both left and right components survive, bridge stubs +
  // vias are pruned!
  const std::vector<PartialWire> wires = {
      {2, 0, 0, 0, 100, false, false},      // 0: left component (keep)
      {2, 200, 0, 200, 100, false, false},  // 1: right component (keep)
      {4, 0, 50, 80, 50, false, false},     // 2: left bridge stub (prune)
      {4, 80, 50, 120, 50, false, true},    // 3: conflicting bridge (remove)
      {4, 120, 50, 200, 50, false, false},  // 4: right bridge stub (prune)
  };
  const std::vector<PartialVia> vias = {
      {2, 4, 0, 50, false},    // 0: dead-end via after bridge cut (prune)
      {2, 4, 200, 50, false},  // 1: dead-end via after bridge cut (prune)
  };
  const std::vector<PartialTerm> terms = {
      {2, 0, 0, true},
      {2, 0, 100, true},
      {2, 200, 0, true},
      {2, 200, 100, true},
  };
  const PartialRipupResult res = computePartialRipup(wires, vias, terms);
  CHECK(res.usable, "H-net split must be usable");
  CHECK(!res.still_connected, "H-net is split into 2 components");
  CHECK(res.components.size() == 2, "expected 2 surviving components");
  CHECK(res.singleton_terms.empty(), "expected 0 singletons");
  CHECK(res.components[0].terms == (std::vector<int>{0, 1}),
        "comp 0 should be {0, 1}");
  CHECK(res.components[1].terms == (std::vector<int>{2, 3}),
        "comp 1 should be {2, 3}");
  CHECK(res.keep_wire == (std::vector<uint8_t>{1, 1, 0, 0, 0}),
        "bridge stubs must be pruned");
  CHECK(res.keep_via == (std::vector<uint8_t>{0, 0}),
        "half-disconnected bridge vias must be pruned");
}

void testRedundantLoopStillConnected()
{
  // Rectangle loop connecting T0(0,0), T1(100,0), T2(100,100); top edge
  // (0,100)--(100,100) conflicts; left edge (0,0)--(0,100) becomes a dead stub
  // and is pruned, while T0--T1--T2 stays completely connected!
  const std::vector<PartialWire> wires = {
      {2, 0, 0, 100, 0, false, false},      // 0: bottom (keep)
      {2, 100, 0, 100, 100, false, false},  // 1: right (keep)
      {2, 0, 100, 100, 100, false, true},   // 2: top conflicting (remove)
      {2, 0, 0, 0, 100, false, false},      // 3: left dead stub (prune)
  };
  const std::vector<PartialVia> vias = {};
  const std::vector<PartialTerm> terms = {
      {2, 0, 0, true},
      {2, 100, 0, true},
      {2, 100, 100, true},
  };
  const PartialRipupResult res = computePartialRipup(wires, vias, terms);
  CHECK(res.usable, "loop cut should be usable");
  CHECK(res.still_connected, "all 3 terms must remain connected");
  CHECK(res.components.size() == 1, "expected 1 component");
  CHECK(res.keep_wire == (std::vector<uint8_t>{1, 1, 0, 0}),
        "dead stub wire 3 must be pruned");
}

void testPatchViaCoupling()
{
  // 3-pin net: T0(0,0)--L2--(50,0)--via0(L2-L4)--L4--(100,0)--T1(100,0) with
  // patch0 on via0 (L4); plus branch (50,0)--via1(L2-L4)--L4--(50,100)--T2 with
  // conflicting patch1 on via1 (L4). Conflicting patch1 must remove via1 (and
  // detach T2), while surviving via0 keeps patch0!
  const std::vector<PartialWire> wires = {
      {2, 0, 0, 50, 0, false, false},      // 0: T0--via0
      {4, 50, 0, 100, 0, false, false},    // 1: via0--T1
      {4, 50, 0, 50, -10, true, false},    // 2: patch0 on via0 (keep!)
      {2, 50, 0, 50, 50, false, false},    // 3: branch to via1 (prune)
      {4, 50, 50, 50, 100, false, false},  // 4: via1--T2 (remove)
      {4, 50, 50, 60, 50, true, true},     // 5: conflicting patch1 (remove)
      {2, 50, 50, 40, 50, true, false},    // 6: sibling patch on via1 (remove)
  };
  const std::vector<PartialVia> vias = {
      {2, 4, 50, 0, false},   // 0: essential via (keep)
      {2, 4, 50, 50, false},  // 1: via coupled to conflicting patch1 (remove)
  };
  const std::vector<PartialTerm> terms = {
      {2, 0, 0, true},
      {4, 100, 0, true},
      {4, 50, 100, true},
  };
  const PartialRipupResult res = computePartialRipup(wires, vias, terms);
  CHECK(res.usable, "patch-via coupling test should be usable");
  CHECK(!res.still_connected, "T2 must be detached after via1 removal");
  CHECK(res.keep_via == (std::vector<uint8_t>{1, 0}),
        "via0 kept, via1 removed");
  CHECK(res.keep_wire == (std::vector<uint8_t>{1, 1, 1, 0, 0, 0, 0}),
        "patch0 kept with via0; patch1 and sibling patch removed with via1");
}

void testRandomizedInvariants()
{
  std::mt19937 rng(20261203U);
  int usable_cases = 0;
  int split_cases = 0;
  int still_connected_cases = 0;

  for (int trial = 0; trial < 2000; trial++) {
    const int num_terms = 2 + static_cast<int>(rng() % 9);
    const int grid_w = 5;
    const int grid_h = 5;
    const int num_layers = 3;  // layers 0, 2, 4
    auto coord
        = [](const int g) -> Coord { return static_cast<Coord>(g) * 20; };
    auto layer_of = [](const int z) -> int { return z * 2; };

    std::vector<PartialWire> wires;
    std::vector<PartialVia> vias;
    std::vector<PartialTerm> terms;

    // Place unique terminals on the 3D grid.
    std::set<std::tuple<int, int, int>> used_pts;
    while (static_cast<int>(terms.size()) < num_terms) {
      const int z = static_cast<int>(rng() % num_layers);
      const int gx = static_cast<int>(rng() % grid_w);
      const int gy = static_cast<int>(rng() % grid_h);
      if (used_pts.insert({z, gx, gy}).second) {
        terms.push_back({layer_of(z), coord(gx), coord(gy), true});
      }
    }

    // Connect terminals with L-shaped routes + occasional redundant loops.
    auto add_link = [&](const PartialTerm& a, const PartialTerm& b) {
      int cur_x = a.x;
      int cur_y = a.y;
      int cur_l = a.layer;
      if (cur_x != b.x) {
        wires.push_back({cur_l, cur_x, cur_y, b.x, cur_y, false, false});
        cur_x = b.x;
      }
      if (cur_y != b.y) {
        wires.push_back({cur_l, cur_x, cur_y, cur_x, b.y, false, false});
        cur_y = b.y;
      }
      while (cur_l < b.layer) {
        vias.push_back({cur_l, cur_l + 2, cur_x, cur_y, false});
        cur_l += 2;
      }
      while (cur_l > b.layer) {
        vias.push_back({cur_l - 2, cur_l, cur_x, cur_y, false});
        cur_l -= 2;
      }
    };
    for (int t = 1; t < num_terms; t++) {
      const int p = static_cast<int>(rng() % t);
      add_link(terms[p], terms[t]);
    }
    if (num_terms >= 3 && (rng() % 2 == 0)) {
      const int a = static_cast<int>(rng() % num_terms);
      const int b = (a + 1) % num_terms;
      add_link(terms[a], terms[b]);
    }
    // Add optional patches on random vias.
    for (const PartialVia& v : vias) {
      if (rng() % 3 == 0) {
        wires.push_back({v.layer2, v.x, v.y, v.x + 5, v.y, true, false});
      }
    }

    // Mark random subset of wires/vias conflicting.
    const int conflict_pct = 5 + static_cast<int>(rng() % 35);
    for (PartialWire& w : wires) {
      w.conflicting = static_cast<int>(rng() % 100) < conflict_pct;
    }
    for (PartialVia& v : vias) {
      v.conflicting = static_cast<int>(rng() % 100) < conflict_pct;
    }

    const PartialRipupResult res = computePartialRipup(wires, vias, terms);
    if (!res.usable) {
      for (const uint8_t k : res.keep_wire) {
        CHECK(k == 0, "unusable result must keep 0 wires (trial %d)", trial);
      }
      for (const uint8_t k : res.keep_via) {
        CHECK(k == 0, "unusable result must keep 0 vias (trial %d)", trial);
      }
      continue;
    }
    usable_cases++;
    if (res.components.size() >= 2) {
      split_cases++;
    }
    if (res.still_connected) {
      still_connected_cases++;
    }

    // Invariant 1: no conflicting wire or via survives.
    for (size_t i = 0; i < wires.size(); i++) {
      CHECK(!(wires[i].conflicting && res.keep_wire[i]),
            "conflicting wire %zu kept (trial %d)",
            i,
            trial);
    }
    for (size_t j = 0; j < vias.size(); j++) {
      CHECK(!(vias[j].conflicting && res.keep_via[j]),
            "conflicting via %zu kept (trial %d)",
            j,
            trial);
    }
    // Invariant 2: every kept patch attaches to a kept via.
    for (size_t i = 0; i < wires.size(); i++) {
      if (!res.keep_wire[i] || !wires[i].patch) {
        continue;
      }
      bool has_via = false;
      for (size_t j = 0; j < vias.size(); j++) {
        if (res.keep_via[j] && vias[j].x == wires[i].x0
            && vias[j].y == wires[i].y0
            && (vias[j].layer1 == wires[i].layer
                || vias[j].layer2 == wires[i].layer)) {
          has_via = true;
          break;
        }
      }
      CHECK(has_via, "orphan patch %zu kept (trial %d)", i, trial);
    }
    // Invariant 3: terminal partition matches independent BFS on kept geometry.
    const std::vector<int> bfs_comp
        = bfsTermComponents(wires, vias, terms, res.keep_wire, res.keep_via);
    std::vector<int> seen_term(num_terms, 0);
    std::set<int> used_bfs_comps;
    for (const PartialComponent& c : res.components) {
      CHECK(c.terms.size() >= 2, "component has < 2 terms (trial %d)", trial);
      const int cid = bfs_comp[c.terms[0]];
      CHECK(used_bfs_comps.insert(cid).second,
            "two PartialComponents share BFS component (trial %d)",
            trial);
      for (const int t : c.terms) {
        CHECK(bfs_comp[t] == cid,
              "term %d not connected to comp (trial %d)",
              t,
              trial);
        seen_term[t]++;
      }
    }
    for (const int t : res.singleton_terms) {
      CHECK(used_bfs_comps.insert(bfs_comp[t]).second,
            "singleton term %d connected to another term (trial %d)",
            t,
            trial);
      seen_term[t]++;
    }
    for (int t = 0; t < num_terms; t++) {
      CHECK(seen_term[t] == 1,
            "term %d seen %d times (trial %d)",
            t,
            seen_term[t],
            trial);
    }
    const bool all_same = std::ranges::all_of(
        bfs_comp, [&](const int c) { return c == bfs_comp[0]; });
    CHECK(res.still_connected == all_same,
          "still_connected mismatch (trial %d)",
          trial);
  }
  CHECK(usable_cases > 100, "expected > 100 usable randomized cases");
  CHECK(split_cases > 10, "expected > 10 multi-component split cases");
  CHECK(still_connected_cases > 10, "expected > 10 still-connected cases");
  std::printf(
      "partial_ripup random: 2000 trials, %d usable, %d multi-component "
      "splits, %d still-connected\n",
      usable_cases,
      split_cases,
      still_connected_cases);
}

void testRipupLevelProtection()
{
  // Build a 1-layer track graph with 3 horizontal tracks (y = 0, 20, 40) and
  // x positions 0..100 step 20.
  // Blockage (non-removable, level 7) blocks track 0 at x = 40.
  // Net 10 (critical, rip-up level 3) blocks track 1 at x = 40.
  // Net 20 (regular, rip-up level 1) blocks track 2 at x = 40.
  // Pass 0 (max_ripup_level = 1) must route through regular net 20 on track 2
  // and refuse critical net 10 on track 1.
  // If regular net 20 is replaced by critical net 11 (level 3), pass 0 fails,
  // while pass 1 (max_ripup_level = 6) unlocks level 3 and succeeds!
  // Reservations stay non-removable (level 7) even at max_ripup_level = 6.
  TrackGraph graph;
  graph.layers.resize(1);
  graph.layers[0].horizontal = true;
  graph.layers[0].tracks = {0, 20, 40};
  graph.layers[0].positions = {0, 20, 40, 60, 80, 100};
  graph.layers[0].jogs = true;
  ChunkAxis cx{0, 40, 3};
  ChunkAxis cy{0, 40, 2};
  graph.tiles_x = cx.count;
  graph.tiles_y = cy.count;
  graph.finalize([&](Coord x) { return cx.of(x); },
                 [&](Coord y) { return cy.of(y); });

  LayerRules lr;
  lr.via_layer = false;
  lr.horizontal = true;
  lr.spacing = SpacingTable::constant(6);
  ShapeClassTable classes;
  classes.setLayers({lr});

  WireTypeGeometry wtg;
  wtg.name = "default";
  wtg.width = {8};
  std::vector<WireType> types;
  types.push_back(makeWireType(wtg, classes));
  const ClassId cid = types[0].preferred[0].cls;

  ShapeGridLayerGeometry geom;
  geom.horizontal = true;
  geom.along_origin = -20;
  geom.cross_origin = -20;
  geom.along_cell = 20;
  geom.cross_cell = 20;
  geom.along_cells = 8;
  geom.cross_cells = 5;
  ShapeGrid shape_grid;
  shape_grid.init(&classes, {geom}, cx, cy);
  // Net 10 is critical (level 3), net 20 is regular (level 1).
  shape_grid.setNetRipupLevel(30, 1);
  shape_grid.setNetRipupLevel(10, 3);
  shape_grid.setNetRipupLevel(20, 1);
  CHECK(shape_grid.netRipupLevel(10) == 3, "critical net level must be 3");
  CHECK(shape_grid.netRipupLevel(20) == 1, "regular net level must be 1");

  DistanceRuleChecker checker(&shape_grid);
  FastGrid fast_grid;
  fast_grid.init(&graph, 1);
  FastGridBuilder builder;
  builder.init(&graph, &types, 1, &checker, &fast_grid);

  auto rebuild = [&]() {
    builder.rebuildVertices(0, 0, graph.layers[0].numTracks());
    std::vector<FastGridBuilder::JogBits> jogs;
    builder.computeJogBits(0, 0, graph.layers[0].numTracks() - 1, jogs);
    builder.writeJogBits(jogs);
  };

  // Place blockage on track 0 (y=0), critical net 10 on track 1 (y=20),
  // regular net 20 on track 2 (y=40), all at x=40.
  ShapeGridWriteCache cache;
  const Rect blk{36, -4, 44, 4};
  const Rect crit{36, 16, 44, 24};
  const Rect reg{36, 36, 44, 44};
  shape_grid.insert(0, blk, cid, ShapeType::kBlockage, kNoNet, cache);
  shape_grid.insert(0, crit, cid, ShapeType::kWire, 10, cache);
  shape_grid.insert(0, reg, cid, ShapeType::kWire, 20, cache);
  rebuild();

  // Checker reports exact rip-up levels.
  std::vector<BlockingNet> blocking;
  CHECK(checker.shapeLevel(0, Rect{36, 16, 44, 24}, cid, 3, 30, &blocking) == 3,
        "critical net shapeLevel must be 3");
  CHECK(blocking.size() == 1 && blocking[0].net == 10 && blocking[0].level == 3,
        "blocking net must report net 10 at level 3");
  CHECK(checker.shapeLevel(0, Rect{36, 36, 44, 44}, cid, 3, 30, &blocking) == 1,
        "regular net shapeLevel must be 1");
  CHECK(checker.shapeLevel(0, Rect{36, -4, 44, 4}, cid, 3, 30, &blocking)
            == kNotRemovable,
        "blockage shapeLevel must be kNotRemovable");

  Region region;
  region.init(1, graph.tiles_x, graph.tiles_y);
  for (int x = 0; x < graph.tiles_x; x++) {
    for (int y = 0; y < graph.tiles_y; y++) {
      region.allow(0, x, y);
    }
  }
  PathSearch search(graph, fast_grid);
  SearchRequest req;
  req.net = 30;
  req.region = &region;
  req.ripup = true;
  req.ripup_cost = 40;
  req.sources = {{graph.vertex(0, 1, 0), 0}};
  req.targets = {{graph.vertex(0, 1, 5), 0, 0}};
  req.target_boxes = {{100, 20, 100, 20, 0, 0, 0}};

  // Pass 0 (max_ripup_level = 1): cannot cross critical net 10 on track 1;
  // must detour to track 2 (level 1 regular net 20).
  req.max_ripup_level = 1;
  const SearchResult r0 = search.run(req);
  CHECK(r0.found, "pass 0 should find route through level-1 regular net");
  bool touched_crit = false;
  bool touched_reg = false;
  for (const size_t v : r0.path) {
    if (v == graph.vertex(0, 1, 2)) {
      touched_crit = true;
    }
    if (v == graph.vertex(0, 2, 2)) {
      touched_reg = true;
    }
  }
  CHECK(!touched_crit, "pass 0 must NOT cross critical net (level 3)");
  CHECK(touched_reg, "pass 0 must detour via level-1 net on track 2");

  // Replace regular net 20 with critical net 11 (level 3): pass 0 must fail,
  // pass 1 (max_ripup_level = 6) must unlock level 3 and succeed straight
  // through track 1!
  shape_grid.setNetRipupLevel(11, 3);
  shape_grid.remove(0, reg, cid, ShapeType::kWire, 20, cache);
  shape_grid.insert(0, reg, cid, ShapeType::kWire, 11, cache);
  rebuild();

  req.max_ripup_level = 1;
  const SearchResult r1 = search.run(req);
  CHECK(!r1.found, "pass 0 must fail when only critical/fixed paths remain");

  req.max_ripup_level = kMaxRemovableLevel;
  const SearchResult r2 = search.run(req);
  CHECK(r2.found, "pass 1 (level 6) must unlock level-3 critical net");

  // Verify reservations remain non-removable (level 7) even at level 6.
  shape_grid.remove(0, crit, cid, ShapeType::kWire, 10, cache);
  shape_grid.remove(0, reg, cid, ShapeType::kWire, 11, cache);
  shape_grid.insert(0, crit, cid, ShapeType::kReservation, 10, cache);
  shape_grid.insert(0, reg, cid, ShapeType::kReservation, 11, cache);
  rebuild();
  const SearchResult r3 = search.run(req);
  CHECK(!r3.found, "reservations must remain non-removable even at level 6");
}

void testDynamicAccessRegeneration()
{
  // Pin at (0, 0) on layer 0. Near targets at (20, 0) and (0, 20) are enclosed
  // inside obstacles from routed wires; dynamic regeneration expands the window
  // and targets to y = 40 (2 pitches farther out) and finds clean tau-feasible
  // off-track paths around the routed obstacles.
  const std::vector<Box> obstacles = {
      Box{15, -5, 25, 25},
      Box{-25, 15, 10, 25},
  };
  auto run_search
      = [&](const std::vector<OffTrackTarget>& targets, const Box& window) {
          BlockageGridInput bg;
          bg.layers.push_back({10, obstacles, false});
          bg.points.push_back({0, 0});
          for (const OffTrackTarget& t : targets) {
            bg.points.push_back(t.p);
          }
          bg.borders.push_back(window);
          const std::vector<BlockageGridLayer> grids = buildBlockageGrid(bg);

          OffTrackLayer layer;
          layer.grid = grids[0];
          layer.obstacles = obstacles;
          layer.wires = true;
          layer.cost_x = 1;
          layer.cost_y = 4;

          OffTrackRequest req;
          req.layers = {layer};
          req.window = window;
          req.sources = {{0, {0, 0}, 0}};
          req.targets = targets;
          req.max_targets = 4;
          OffTrackSearch search;
          return search.run(req);
        };

  // Near targets (all fall inside routed obstacles).
  const std::vector<OffTrackTarget> near_targets = {
      {0, {20, 0}, 1},
      {0, {0, 20}, 2},
  };
  const OffTrackResult near_res
      = run_search(near_targets, Box{-30, -20, 30, 30});
  CHECK(
      near_res.paths.empty(),
      "near-radius catalogue must find 0 paths when near targets are blocked");

  // Dynamic regeneration: expand radius by 2 pitches to reach track y = 40.
  const std::vector<OffTrackTarget> regen_targets = {
      {0, {20, 0}, 1},
      {0, {0, 20}, 2},
      {0, {0, 40}, 3},
      {0, {40, 40}, 4},
  };
  const OffTrackResult regen_res
      = run_search(regen_targets, Box{-40, -30, 50, 50});
  CHECK(!regen_res.paths.empty(),
        "dynamic regeneration must find legal path around blocking shapes");
  for (const OffTrackPath& path : regen_res.paths) {
    CHECK(path.target_id >= 3,
          "regenerated path must land on unblocked farther track");
  }
}

}  // namespace

int main()
{
  testTwoPinFallback();
  testThreePinSingleDetachedAndStubPruned();
  testFourPinSplitIntoTwoComponents();
  testRedundantLoopStillConnected();
  testPatchViaCoupling();
  testRandomizedInvariants();
  testRipupLevelProtection();
  testDynamicAccessRegeneration();
  if (failures > 0) {
    std::printf("BonnRoutePartialRipupTest: %d failures\n", failures);
    return 1;
  }
  std::printf("BonnRoutePartialRipupTest: PASS\n");
  return 0;
}
