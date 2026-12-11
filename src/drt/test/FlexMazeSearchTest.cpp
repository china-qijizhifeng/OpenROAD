// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <map>
#include <memory>
#include <random>
#include <tuple>
#include <vector>

#include "dr/AbstractDRGraphics.h"
#include "dr/FlexDR.h"
#include "fixture.h"
#include "gtest/gtest.h"
#include "rp/FlexRP.h"

namespace drt {
namespace {

// Attaching graphics selects the original push/pop loop for every expansion.
class HeapObserver : public AbstractDRGraphics
{
 public:
  void startWorker(FlexDRWorker*) override {}
  void startIter(int, RouterConfiguration*) override {}
  void endWorker(int) override {}
  void startNet(drNet*) override {}
  void midNet(drNet*) override {}
  void endNet(drNet*) override {}
  void searchNode(const FlexGridGraph*, const FlexWavefrontGrid&) override {}
  void init() override {}
  void show(bool) override {}
  void debugWholeDesign() override {}
};

class FlexMazeSearchTest : public Fixture
{
 protected:
  void prepare(int width, int height)
  {
    router_cfg->TOP_ROUTING_LAYER = 2;
    auto* block = design->getTopBlock();
    block->addTrackPattern(
        std::make_unique<frTrackPattern>(false, 0, height, 100, 2));
    block->addTrackPattern(
        std::make_unique<frTrackPattern>(true, 0, width, 100, 2));
    makeSpacingConstraint(2);
    auto ndr = std::make_unique<frNonDefaultRule>();
    ndr->setWidth(100, 0);
    ndr->setSpacing(120, 0);
    design->getTech()->addNDR(std::move(ndr));
    FlexRP(design.get(), logger.get(), router_cfg.get()).main();
  }

  auto run(int width,
           int height,
           unsigned seed,
           bool observe,
           bool ndr,
           bool cancel)
  {
    FlexDRViaData vias;
    FlexDRWorker worker(&vias, design.get(), logger.get(), router_cfg.get());
    const odb::Rect box(-100, -100, width * 100, height * 100);
    worker.setRouteBox(box);
    worker.setDRIter(0);
    WorkerCancelRequest request;
    if (cancel) {
      worker.setCancelRequest(&request);
      request.request();
    }
    FlexGridGraph graph(
        design->getTech(), logger.get(), &worker, router_cfg.get());
    // initEdges borrows per-layer maps while looking up both neighboring
    // layers. Materialize all three entries before taking those references.
    frLayerCoordTrackPatternMap xs{{0, {}}, {2, {}}, {4, {}}};
    auto ys = xs;
    for (int x = 0; x < width; ++x) {
      xs[2][100 * x] = nullptr;
    }
    for (int y = 0; y < height; ++y) {
      ys[2][100 * y] = nullptr;
    }
    graph.init(design.get(), box, box, xs, ys, true, false);
    graph.setCost(4, 8, 16);
    HeapObserver observer;
    if (observe) {
      graph.setGraphics(&observer);
    }
    if (ndr) {
      graph.setNDR(design->getTech()->getNondefaultRules().front().get());
    }
    std::mt19937 rng(seed);
    for (int x = 0; x < width; ++x) {
      for (int y = 0; y < height; ++y) {
        if (x + 1 < width) {
          EXPECT_TRUE(graph.addEdge(x, y, 0, frDirEnum::E, box, true));
        }
        if (y + 1 < height) {
          EXPECT_TRUE(graph.addEdge(x, y, 0, frDirEnum::N, box, true));
        }
        if (height > 1 && rng() % 3 == 0) {
          graph.setBlocked(x, y, 0, frDirEnum::E);
        }
        if (height > 1 && rng() % 3 == 0) {
          graph.setBlocked(x, y, 0, frDirEnum::N);
        }
      }
    }
    FlexMazeIdx src(0, 0, 0), dst(width - 1, height - 1, 0);
    std::vector<FlexMazeIdx> sources{src}, path;
    graph.setSrc(src);
    frBox3D left(0, 0, width / 2, height - 1, 0, 0),
        top(0, height / 2, width - 1, height - 1, 0, 0);
    std::map<FlexMazeIdx, frBox3D*> tapers{{src, &left}};
    if (height > 1) {
      sources.emplace_back(0, height - 1, 0);
      graph.setSrc(sources.back());
      tapers.emplace(sources.back(), &top);
    }
    graph.setDst(dst);
    drPin pin;
    auto ap = std::make_unique<drAccessPattern>();
    ap->setMazeIdx(dst);
    pin.addAccessPattern(std::move(ap));
    auto lo = src, hi = sources.back();
    const auto status = graph.search(
        sources, &pin, path, lo, hi, {width * 50, height * 50}, tapers, false);
    return std::tuple(status,
                      path,
                      sources,
                      lo,
                      hi,
                      graph.getProbePops(),
                      worker.getAstarPops());
  }
};

TEST_F(FlexMazeSearchTest, CompetingNeighborsAndTaperedSourcesMatchHeap)
{
  prepare(16, 8);
  for (bool ndr : {false, true}) {
    for (unsigned seed = 0; seed < 32; ++seed) {
      SCOPED_TRACE(seed);
      SCOPED_TRACE(ndr);
      const auto baseline = run(16, 8, seed, true, ndr, false);
      ASSERT_EQ(std::get<0>(baseline), MazeSearchStatus::kFound);
      EXPECT_EQ(run(16, 8, seed, false, ndr, false), baseline);
    }
  }
}

TEST_F(FlexMazeSearchTest, StraightRunPollsCancellationAtTheSamePop)
{
  const int width = WorkerCancelPoll::kPopsPerCheck + 4;
  prepare(width, 1);
  const auto baseline = run(width, 1, 0, true, false, true);
  ASSERT_EQ(std::get<0>(baseline), MazeSearchStatus::kCancelled);
  ASSERT_EQ(std::get<6>(baseline), WorkerCancelPoll::kPopsPerCheck);
  EXPECT_EQ(run(width, 1, 0, false, false, true), baseline);
}

TEST(FlexWavefrontQueue, DelayedCandidateMustBeatAllSiblingsAndTies)
{
  FlexWavefront queue;
  auto node = [](const frCost cost) {
    return FlexWavefrontGrid(4,
                             0,
                             0,
                             0,
                             0,
                             false,
                             300,
                             100,
                             300,
                             cost,
                             static_cast<uint8_t>(frDirEnum::E),
                             3);
  };
  const auto straight = node(400);
  EXPECT_TRUE(queue.beatsTop(straight));
  queue.push(node(500));
  EXPECT_TRUE(queue.beatsTop(straight));
  queue.push(straight);
  EXPECT_FALSE(queue.beatsTop(straight));
  queue.push(node(350));
  EXPECT_FALSE(queue.beatsTop(straight));
}

}  // namespace
}  // namespace drt
