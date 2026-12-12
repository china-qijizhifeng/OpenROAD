// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <utility>
#include <vector>

#include "dr/FlexDR.h"
#include "dr/FlexWavefront.h"
#include "fixture.h"
#include "gtest/gtest.h"
#include "rp/FlexRP.h"

namespace drt {
namespace {

TEST(FlexWavefrontTest, CostThenSignedDistanceThenLayerAndPath)
{
  // Parent indices identify the expected pop order independently of the
  // packed key. Exercise full and partial groups at multiple heap levels.
  constexpr auto max_cost = std::numeric_limits<frCost>::max();
  constexpr auto min_dist = std::numeric_limits<frCoord>::min();
  constexpr auto max_dist = std::numeric_limits<frCoord>::max();
  std::vector<FlexWavefrontGrid> nodes;
  for (const auto cost : {0u, 1u, max_cost}) {
    for (const auto dist : {min_dist, -1, 0, 1, max_dist}) {
      for (const int z : {1, 0}) {
        for (const auto path : {max_cost, 0u}) {
          const auto id = static_cast<frMIdx>(nodes.size());
          nodes.emplace_back(0, 0, z, 0, 0, false, 0, dist, path, cost, 0, id);
        }
      }
    }
  }
  std::mt19937 rng(2026);
  std::shuffle(nodes.begin(), nodes.end(), rng);
  FlexWavefront queue;
  for (const auto& node : nodes) {
    queue.push(node);
  }
  for (frMIdx i = 0; i < static_cast<frMIdx>(nodes.size()); ++i) {
    ASSERT_FALSE(queue.empty());
    EXPECT_EQ(queue.popTop().getParentIdx(), i);
  }
  EXPECT_TRUE(queue.empty());
}

TEST(FlexWavefrontTest, EqualChildrenKeepLeftmostLabel)
{
  // Equivalent labels can carry different NDR source taper boxes.
  FlexWavefront queue;
  for (int i = 0; i < 6; ++i) {
    const frCost cost = i == 0 ? 0 : (i == 5 ? 2 : 1);
    queue.push(FlexWavefrontGrid(0, 0, 0, 0, 0, false, 0, 0, 0, cost, 0, i));
  }
  EXPECT_EQ(queue.popTop().getParentIdx(), 0);
  EXPECT_EQ(queue.popTop().getParentIdx(), 1);
}

TEST_F(Fixture, CommitParentOnlyWhenAChildIsPushed)
{
  // Two sources reach P from opposite directions. The target is isolated
  // so search drains the queue. C either dead-ends or has one exit.
  //
  //     S
  //     |
  // D   P--C[--X]
  //     |
  //     S
  router_cfg->TOP_ROUTING_LAYER = 2;
  auto* block = design->getTopBlock();
  block->addTrackPattern(std::make_unique<frTrackPattern>(false, 0, 3, 100, 2));
  block->addTrackPattern(std::make_unique<frTrackPattern>(true, 0, 4, 100, 2));
  makeSpacingConstraint(2);
  FlexRP(design.get(), logger.get(), router_cfg.get()).main();
  FlexDRViaData vias;
  FlexDRWorker worker(&vias, design.get(), logger.get(), router_cfg.get());
  const odb::Rect box(-100, -100, 400, 300);
  worker.setRouteBox(box);
  worker.setDRIter(0);
  for (const bool dead_end : {true, false}) {
    SCOPED_TRACE(dead_end);
    FlexGridGraph graph(
        design->getTech(), logger.get(), &worker, router_cfg.get());
    frLayerCoordTrackPatternMap xs{{0, {}}, {2, {}}, {4, {}}};
    auto ys = xs;
    for (int x = 0; x < 4; ++x) {
      xs[2][100 * x] = nullptr;
    }
    for (int y = 0; y < 3; ++y) {
      ys[2][100 * y] = nullptr;
    }
    graph.init(design.get(), box, box, xs, ys, true, false);
    graph.setCost(4, 8, 16);
    for (int x = 0; x < 4; ++x) {
      for (int y = 0; y < 3; ++y) {
        graph.removeEdge(x, y, 0, frDirEnum::E);
        graph.removeEdge(x, y, 0, frDirEnum::N);
      }
    }
    ASSERT_TRUE(graph.addEdge(1, 0, 0, frDirEnum::N, box, true));
    ASSERT_TRUE(graph.addEdge(1, 1, 0, frDirEnum::N, box, true));
    ASSERT_TRUE(graph.addEdge(1, 1, 0, frDirEnum::E, box, true));
    if (dead_end) {
      // Penalize the second approach to P so the first C pops before it.
      graph.setBlocked(1, 1, 0, frDirEnum::N);
    } else {
      ASSERT_TRUE(graph.addEdge(2, 1, 0, frDirEnum::E, box, true));
    }
    std::vector<FlexMazeIdx> sources{{1, 0, 0}, {1, 2, 0}};
    for (const auto& src : sources) {
      graph.setSrc(src);
    }
    const FlexMazeIdx dst(0, 1, 0);
    graph.setDst(dst);
    drPin pin;
    auto ap = std::make_unique<drAccessPattern>();
    ap->setMazeIdx(dst);
    pin.addAccessPattern(std::move(ap));
    std::vector<FlexMazeIdx> path;
    auto lo = sources.front();
    auto hi = sources.back();
    std::map<FlexMazeIdx, frBox3D*> tapers;
    EXPECT_EQ(
        graph.search(sources, &pin, path, lo, hi, {100, 100}, tapers, false),
        MazeSearchStatus::kNoPath);
    // Both sources, both P and both C labels. Only the first C may push X:
    // the other would commit a conflicting predecessor at P.
    EXPECT_EQ(graph.getProbePops(), dead_end ? 6u : 7u);
  }
}

}  // namespace
}  // namespace drt
