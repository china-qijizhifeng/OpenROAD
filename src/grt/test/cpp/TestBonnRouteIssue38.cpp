// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Unit tests for BonnRoute GR issue #38:
//  - Pillar 1: zero-allocation candidate demand equivalence & multi-thread
//    determinism with single parallel region per phase;
//  - Pillar 2: resource sharing early stopping & adaptive objective bound;
//  - Pillar 3: coarse-grid GR -> standard fine GCell guide projection;
//  - Pillar 4: incremental BonnRoute GR with retained dual prices & overflow
//    relocation.

#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "BonnRoute.h"
#include "CUGR.h"
#include "Design.h"
#include "GRNet.h"
#include "GRTree.h"
#include "GridGraph.h"
#include "grt/GRoute.h"
#include "gtest/gtest.h"
#include "odb/PtrSetMap.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace grt {

class BonnRouteTestPeer
{
 public:
  using Scratch = BonnRouteGlobal::Scratch;
  static void escapeTightRows(BonnRouteGlobal& router)
  {
    // Every horizontal edge near the pins can carry the wire or a pad
    // alone, but not both. Moving to the next row just moves the excess.
    for (const int layer : {1, 3}) {
      for (int x = 0; x + 1 < router.x_size_; ++x) {
        for (int y = 0; y < 4; ++y) {
          router.capacity_[router.edgeIndex(layer, x, y)] = 1.1;
        }
      }
    }
    const auto& net = router.states_.at(0);
    std::vector<double> demand(router.capacity_.size());
    int tight = 0;
    for (const auto& [r, d] : net.candidates.at(net.chosen).usage) {
      demand[r] += d;
      tight += d > router.capacity_[r];
    }
    ASSERT_EQ(tight, 2);
    router.objective_weight_ = 1;
    router.min_weight_ = {0, 0};
    Scratch scratch;
    router.exchangeOverflow(demand, scratch, 3);
    for (const auto& [r, d] : net.candidates.at(net.chosen).usage) {
      EXPECT_LE(d, router.capacity_[r]);
      demand[r] -= d;
    }
    EXPECT_TRUE(std::ranges::all_of(
        demand, [](double d) { return d > -1e-9 && d < 1e-9; }));
  }

  static void exchangeTracks(BonnRouteGlobal& router)
  {
    // One net is confined to row 0. Only the other can free the M4
    // track by changing rows, but it does not touch the M2 overflow.
    auto& flexible = router.states_.at(0);
    auto& confined = router.states_.at(1);
    router.order_ = {0, 1};
    confined.region = BoxT(0, 0, 1, 0);
    const uint32_t lower = router.edgeIndex(1, 0, 0);
    const uint32_t upper = router.edgeIndex(3, 0, 0);
    std::vector<double> demand(router.capacity_.size());
    for (const auto& net : router.states_) {
      for (const auto& [r, d] : net.candidates.at(net.chosen).usage) {
        demand[r] += d;
      }
    }
    ASSERT_EQ(demand[lower], 1.0);
    ASSERT_EQ(demand[upper], 1.0);
    router.capacity_[lower] = 0.95;
    router.capacity_[upper] = 1.0;
    router.objective_weight_ = 1;
    router.min_weight_ = {0, 0};
    const auto original = demand;
    const int first = flexible.chosen;
    const int second = confined.chosen;
    Scratch scratch;
    router.exchangeOverflow(demand, scratch, 1);
    EXPECT_EQ(demand, original);
    EXPECT_EQ(flexible.chosen, first);
    EXPECT_EQ(confined.chosen, second);
    router.exchangeOverflow(demand, scratch, 2);
    EXPECT_NE(flexible.chosen, first);
    EXPECT_NE(confined.chosen, second);
    EXPECT_EQ(demand[lower], 0.0);
    EXPECT_EQ(demand[upper], 1.0);
    for (const auto& net : router.states_) {
      for (const auto& [r, d] : net.candidates.at(net.chosen).usage) {
        ASSERT_LE(demand[r], router.capacity_[r]);
        demand[r] -= d;
      }
    }
    EXPECT_TRUE(std::ranges::all_of(demand, [](double d) { return d == 0; }));
  }
  static void blockAndRepair(BonnRouteGlobal& router, uint32_t edge)
  {
    auto& net = router.states_.at(0);
    std::vector<double> demand(router.capacity_.size(), 0.0);
    for (const auto& [r, d] : net.candidates.at(net.chosen).usage) {
      demand[r] += d;
    }
    ASSERT_GE(demand[edge], 1.0);
    router.capacity_[edge] = 0.0;
    const auto prices = router.weight_;
    const auto objective = router.objective_weight_;
    router.repairOverflow(demand);
    EXPECT_EQ(router.weight_, prices);
    EXPECT_EQ(router.objective_weight_, objective);
    EXPECT_EQ(demand[edge], 0.0);
    for (const auto& [r, d] : net.candidates.at(net.chosen).usage) {
      demand[r] -= d;
    }
    EXPECT_TRUE(std::ranges::all_of(demand, [](double d) { return d == 0; }));
  }
  static std::vector<std::pair<uint32_t, double>> usage(
      const BonnRouteGlobal& router,
      int index)
  {
    const auto& state = router.states_[index];
    return state.candidates[state.chosen].usage;
  }
  static uint32_t edgeIndex(const BonnRouteGlobal& router,
                            int layer,
                            int x,
                            int y)
  {
    return router.edgeIndex(layer, x, y);
  }
  static int64_t goalMismatches(const BonnRouteGlobal& router)
  {
    return router.goal_mismatches_.load();
  }
  static int64_t goalChecks(const BonnRouteGlobal& router)
  {
    return router.goal_checked_.load();
  }
};

namespace {

class BonnRouteIssue38Test : public testing::Test
{
 protected:
  void SetUp() override
  {
    db_.reset(odb::dbDatabase::create());
    db_->setLogger(&logger_);
    tech_ = odb::dbTech::create(db_.get(), "test_tech");
    auto* chip = odb::dbChip::create(db_.get(), tech_);
    block_ = odb::dbBlock::create(chip, "test_block");
    // 12000 x 9000 die: fine gcell 1500 -> 8x6 fine cells; scale 2 -> 4x3.
    block_->setDieArea(odb::Rect(0, 0, 12000, 9000));
    block_->setMinRoutingLayer(2);
    block_->setMaxRoutingLayer(4);
    for (int z = 0; z < 4; z++) {
      if (z > 0) {
        const std::string cut = "V" + std::to_string(z);
        odb::dbTechLayer::create(tech_, cut.c_str(), odb::dbTechLayerType::CUT);
      }
      const std::string name = "M" + std::to_string(z + 1);
      auto* metal = odb::dbTechLayer::create(
          tech_, name.c_str(), odb::dbTechLayerType::ROUTING);
      metal->setDirection(z % 2 == 1 ? odb::dbTechLayerDir::HORIZONTAL
                                     : odb::dbTechLayerDir::VERTICAL);
      metal->setWidth(40);
      metal->setSpacing(40);
      metal->setPitch(100);
      layers_.push_back(metal);
      auto* tracks = odb::dbTrackGrid::create(block_, metal);
      tracks->addGridPatternX(0, 121, 100);
      tracks->addGridPatternY(0, 91, 100);
    }
  }

  odb::dbNet* addNet(const std::string& name,
                     const std::vector<std::array<int, 5>>& pins)
  {
    auto* net = odb::dbNet::create(block_, name.c_str());
    for (size_t p = 0; p < pins.size(); p++) {
      const auto [layer, x0, y0, x1, y1] = pins[p];
      const std::string term_name = name + "_p" + std::to_string(p);
      auto* term = odb::dbBTerm::create(net, term_name.c_str());
      term->setIoType(p == 0 ? odb::dbIoType::INPUT : odb::dbIoType::OUTPUT);
      auto* pin = odb::dbBPin::create(term);
      pin->setPlacementStatus(odb::dbPlacementStatus::PLACED);
      odb::dbBox::create(pin, layers_[layer], x0, y0, x1, y1);
    }
    return net;
  }

  void build(const Constants& constants = {})
  {
    design_ = std::make_unique<Design>(
        db_.get(), &logger_, constants, 2, 4, odb::PtrSet<odb::dbNet>{}, false);
    grid_ = std::make_unique<GridGraph>(design_.get(), constants, &logger_);
    nets_.clear();
    for (const CUGRNet& base : design_->getAllNets()) {
      nets_.push_back(std::make_unique<GRNet>(base, grid_.get()));
    }
  }

  utl::Logger logger_;
  std::unique_ptr<odb::dbDatabase, decltype(&odb::dbDatabase::destroy)> db_{
      nullptr,
      odb::dbDatabase::destroy};
  odb::dbTech* tech_ = nullptr;
  odb::dbBlock* block_ = nullptr;
  std::vector<odb::dbTechLayer*> layers_;
  std::unique_ptr<Design> design_;
  std::unique_ptr<GridGraph> grid_;
  std::vector<std::unique_ptr<GRNet>> nets_;
};

TEST(BonnRoutePath, ViaStateRevisitStillConnectsToTree)
{
  // Backtrace 4 -> 3 (via up) -> 2 -> 3 (via down) -> 1 -> tree.
  // Stopping on the repeated vertex would leave a disconnected cycle.
  BonnRouteTestPeer::Scratch scratch;
  scratch.epoch = 3;
  scratch.tree_stamp = {3, 0, 0, 0, 0};
  scratch.parent.resize(15, -1);
  scratch.parent[12] = 10;
  scratch.parent[10] = 6;
  scratch.parent[6] = 11;
  scratch.parent[11] = 3;
  scratch.parent[3] = 0;
  scratch.attachPath(12);
  const std::vector<std::array<int64_t, 2>> expected{{4, 3}, {3, 1}, {1, 0}};
  EXPECT_EQ(scratch.edges, expected);
  EXPECT_EQ(scratch.added, (std::vector<int64_t>{4, 3, 1}));
  EXPECT_NE(scratch.tree_stamp[2], scratch.epoch);
  // A later branch at the discarded vertex must also reach the tree.
  scratch.attachPath(6);
  EXPECT_EQ(scratch.edges.back(), (std::array<int64_t, 2>{2, 3}));
  EXPECT_EQ(scratch.edges.size(), scratch.edge_pins.size());
}

TEST_F(BonnRouteIssue38Test, OverflowRepairFindsDetourAndPreservesPrices)
{
  addNet("straight", {{1, 200, 200, 240, 240}, {1, 7700, 200, 7740, 240}});
  build();
  BonnRouteParams params;
  params.phases = 1;
  params.verbose = false;
  params.capacity_model = 0;
  ASSERT_TRUE(params.set("overflow_passes", 8));
  std::vector<GRNet*> nets{nets_.front().get()};
  BonnRouteGlobal router(grid_.get(), nets, params, &logger_);
  router.run();
  const auto edge = BonnRouteTestPeer::edgeIndex(router, 1, 2, 0);
  BonnRouteTestPeer::blockAndRepair(router, edge);
}

TEST_F(BonnRouteIssue38Test, OverflowExchangeCommitsOnlyAnImprovingGroup)
{
  addNet("flexible", {{3, 200, 200, 240, 240}, {3, 1800, 200, 1840, 240}});
  addNet("confined", {{1, 200, 200, 240, 240}, {1, 1800, 200, 1840, 240}});
  Constants constants;
  constants.via_demand_enabled = false;
  build(constants);
  BonnRouteParams params;
  params.capacity_model = 0;
  params.phases = 1;
  params.verbose = false;
  std::vector<GRNet*> nets{nets_[0].get(), nets_[1].get()};
  if (nets.front()->getName() != "flexible") {
    std::swap(nets[0], nets[1]);
  }
  BonnRouteGlobal router(grid_.get(), nets, params, &logger_);
  router.run();
  BonnRouteTestPeer::exchangeTracks(router);
}

TEST_F(BonnRouteIssue38Test, OverflowExchangeAccountsForWireAndLandingTogether)
{
  // The via demand proxy is 2 * (area / width - width) = 600 DBU,
  // or 0.2 tracks on both flanks of each endpoint.
  layers_[1]->setArea(40 * 340);
  layers_[3]->setArea(40 * 340);
  addNet("pads", {{2, 1700, 200, 1740, 240}, {2, 7700, 200, 7740, 240}});
  build();
  BonnRouteParams params;
  params.capacity_model = 0;
  params.full_graph = true;
  params.phases = 1;
  params.verbose = false;
  std::vector<GRNet*> nets{nets_.front().get()};
  BonnRouteGlobal router(grid_.get(), nets, params, &logger_);
  router.run();
  BonnRouteTestPeer::escapeTightRows(router);
}

TEST_F(BonnRouteIssue38Test, CandidateDemandMatchesTreeAndMultiThreadExact)
{
  for (int i = 0; i < 16; i++) {
    const int y = 200 + (i % 4) * 2000 + (i / 4) * 150;
    addNet("n" + std::to_string(i),
           {{0, 200, y, 240, y + 40},
            {0, 6200, y + 1500, 6240, y + 1540},
            {3, 10800, y, 10840, y + 40}});
  }

  auto run_threads = [&](int threads) {
    build();
    BonnRouteParams params;
    params.phases = 15;
    params.batch_size = 4;
    params.threads = threads;
    params.verbose = false;
    params.full_graph = true;
    std::vector<GRNet*> nets;
    for (auto& net : nets_) {
      nets.push_back(net.get());
    }
    BonnRouteGlobal router(grid_.get(), nets, params, &logger_);
    router.run();

    // Verify each candidate's demand matches GridGraph::forEachTreeDemand.
    std::vector<std::vector<std::pair<uint32_t, double>>> all_usage;
    for (size_t i = 0; i < nets_.size(); i++) {
      const auto cand_usage = BonnRouteTestPeer::usage(router, i);
      std::vector<std::pair<uint32_t, double>> expected;
      grid_->forEachTreeDemand(
          nets_[i]->getRoutingTree(),
          nets_[i]->getNdrCosts(),
          [&](int l, PointT edge, CapacityT d) {
            expected.emplace_back(
                BonnRouteTestPeer::edgeIndex(router, l, edge.x(), edge.y()), d);
          });
      std::ranges::sort(expected);
      std::vector<std::pair<uint32_t, double>> merged;
      for (const auto& [r, d] : expected) {
        if (!merged.empty() && merged.back().first == r) {
          merged.back().second += d;
        } else {
          merged.emplace_back(r, d);
        }
      }
      EXPECT_EQ(cand_usage.size(), merged.size());
      const size_t n = std::min(cand_usage.size(), merged.size());
      for (size_t k = 0; k < n; k++) {
        EXPECT_EQ(cand_usage[k].first, merged[k].first);
        EXPECT_NEAR(cand_usage[k].second, merged[k].second, 1e-12);
      }
      all_usage.push_back(cand_usage);
    }
    return all_usage;
  };

  const auto u1 = run_threads(1);
  const auto u4 = run_threads(4);
  EXPECT_EQ(u1, u4);
}

TEST_F(BonnRouteIssue38Test, EarlyStopAndAdaptiveObjectiveBound)
{
  for (int i = 0; i < 8; i++) {
    const int y = 300 + i * 800;
    addNet("n" + std::to_string(i),
           {{1, 200, y, 240, y + 40}, {1, 10800, y, 10840, y + 40}});
  }
  build();

  BonnRouteParams params;
  params.phases = 125;
  params.early_stop = true;
  params.min_phases = 8;
  params.stop_max_load = 1.0;
  params.stop_call_ratio = 0.01;
  params.adapt_objective = true;
  params.objective_slack = 0.0;
  params.verbose = false;
  params.full_graph = true;

  std::vector<GRNet*> nets;
  for (auto& net : nets_) {
    nets.push_back(net.get());
  }
  BonnRouteGlobal router(grid_.get(), nets, params, &logger_);
  router.run();

  EXPECT_GE(router.phasesDone(), 8);
  EXPECT_LT(router.phasesDone(), 125);
  EXPECT_TRUE(router.exportDualState().valid);
  for (const auto& net : nets_) {
    EXPECT_NE(net->getRoutingTree(), nullptr);
  }
}

TEST_F(BonnRouteIssue38Test, CoarseToFineGuideProjectionAndFineGCellGrid)
{
  // Place M1 pins at two different fine cells (0,0) and (1,1) inside coarse
  // cell (0,0) for a local net, plus a global net crossing the die.
  odb::dbNet* local_net = addNet(
      "local_m1", {{0, 200, 200, 240, 240}, {0, 1700, 1700, 1740, 1740}});
  odb::dbNet* global_net = addNet(
      "global_m1", {{0, 200, 200, 240, 240}, {0, 10700, 7700, 10740, 7740}});

  CUGR cugr(db_.get(), &logger_, nullptr, nullptr, nullptr);
  cugr.setVerbose(false);
  cugr.setCriticalNetsPercentage(0);
  cugr.setBonnRoute(true);
  ASSERT_TRUE(cugr.setBonnRouteParam("coarse_scale", 2));
  ASSERT_TRUE(cugr.setBonnRouteParam("phases", 10));
  cugr.init(2, 4, {});
  EXPECT_TRUE(cugr.isFineGuides());
  EXPECT_EQ(cugr.getGridlineSize(), 3000);

  cugr.route(/*incremental=*/false);
  cugr.updateDbCongestion();

  // ODB dbGCellGrid must use the standard fine tile size (1500), not 3000!
  odb::dbGCellGrid* gcell = block_->getGCellGrid();
  ASSERT_NE(gcell, nullptr);
  int origin_x = 0;
  int count_x = 0;
  int step_x = 0;
  gcell->getGridPatternX(0, origin_x, count_x, step_x);
  EXPECT_EQ(step_x, 1500);
  // 12000 / 1500 with strict `c + step < high` absorbs the final remainder:
  // gridlines 0, 1500, 3000, 4500, 6000, 7500, 9000, 12000 -> 7 fine cells.
  EXPECT_EQ(count_x, 7);

  // Coarse cell (0, 0) spans [0, 3000] x [0, 3000] (2x2 fine gcells).
  const odb::Rect coarse00 = cugr.gcellUnion(500, 500, 500, 500);
  EXPECT_EQ(coarse00, odb::Rect(0, 0, 3000, 3000));

  // Projected M1 pin guides for local_net inside coarse (0, 0) must be two
  // distinct 1x1 fine gcells [0,1500]x[0,1500] and [1500,3000]x[1500,3000].
  const std::vector<odb::Rect> local_cells
      = cugr.pinFineCellsInBox(local_net, 1, coarse00);
  ASSERT_EQ(local_cells.size(), size_t{2});
  EXPECT_EQ(local_cells[0], odb::Rect(0, 0, 1500, 1500));
  EXPECT_EQ(local_cells[1], odb::Rect(1500, 1500, 3000, 3000));
  for (const odb::Rect& r : local_cells) {
    EXPECT_EQ(r.dx(), 1500);
    EXPECT_EQ(r.dy(), 1500);
  }
  const odb::Rect local_bbox = cugr.finePinBBox(local_net, coarse00);
  EXPECT_EQ(local_bbox, odb::Rect(0, 0, 3000, 3000));
  EXPECT_TRUE(cugr.fineBoxSpansPerpendicular(2, local_bbox));

  // Global net's M1 pin inside coarse (0, 0) projects to a single 1x1 fine
  // cell.
  const std::vector<odb::Rect> global_cells
      = cugr.pinFineCellsInBox(global_net, 1, coarse00);
  ASSERT_EQ(global_cells.size(), size_t{1});
  EXPECT_EQ(global_cells[0], odb::Rect(0, 0, 1500, 1500));
}

TEST_F(BonnRouteIssue38Test, RestorePreservesPinBridgesAndPhysicalDemand)
{
  auto* net = addNet("bridge",
                     {{1, 100, 1600, 140, 1640},
                      {1, 1600, 1600, 5900, 1640},
                      {1, 6200, 1600, 6240, 1640}});
  CUGR cugr(db_.get(), &logger_, nullptr, nullptr, nullptr);
  cugr.setVerbose(false);
  cugr.setCriticalNetsPercentage(0);
  cugr.setBonnRoute(true);
  ASSERT_TRUE(cugr.setBonnRouteParam("phases", 1));
  ASSERT_TRUE(cugr.setBonnRouteParam("capacity_model", 0));
  cugr.init(2, 4, {});
  cugr.route(false);
  auto usage = [&](int x) {
    double cap, use;
    cugr.gcellCongestion(1, x, 1, cap, use);
    return use;
  };
  GRoute route = cugr.getNetRoute(net);
  ASSERT_TRUE(std::ranges::any_of(route, &GSegment::is_pin_bridge));
  const double left = usage(1);
  const double right = usage(2);
  // Antenna repair adopts the exported segments as a new tree. Neither
  // the first adoption nor repeating it should charge the pin's metal.
  ASSERT_TRUE(cugr.restoreNetRoute(net, route));
  EXPECT_DOUBLE_EQ(usage(1), left);
  EXPECT_DOUBLE_EQ(usage(2), right);
  route = cugr.getNetRoute(net);
  ASSERT_TRUE(std::ranges::any_of(route, &GSegment::is_pin_bridge));
  // A physical wire on one half of the bridge must still count, even
  // when the bridge was visited first in the segment list.
  route.emplace_back(2250, 2250, 2, 3750, 2250, 2);
  ASSERT_TRUE(cugr.restoreNetRoute(net, route));
  EXPECT_DOUBLE_EQ(usage(1), left + 1);
  EXPECT_DOUBLE_EQ(usage(2), right);
  ASSERT_TRUE(cugr.restoreNetRoute(net, cugr.getNetRoute(net)));
  EXPECT_DOUBLE_EQ(usage(1), left + 1);
  EXPECT_DOUBLE_EQ(usage(2), right);
}

TEST_F(BonnRouteIssue38Test, IncrementalBonnRouteRoutesDirtyNetsCleanly)
{
  // Create initial routed nets across the die.
  std::vector<odb::dbNet*> initial_nets;
  for (int i = 0; i < 6; i++) {
    const int y = 300 + i * 1200;
    initial_nets.push_back(
        addNet("init_" + std::to_string(i),
               {{1, 200, y, 240, y + 40}, {1, 10800, y, 10840, y + 40}}));
  }

  CUGR cugr(db_.get(), &logger_, nullptr, nullptr, nullptr);
  cugr.setVerbose(false);
  cugr.setCriticalNetsPercentage(0);
  cugr.setBonnRoute(true);
  ASSERT_TRUE(cugr.setBonnRouteParam("phases", 10));
  ASSERT_TRUE(cugr.setBonnRouteParam("incremental_bonnroute", 1));
  ASSERT_TRUE(cugr.setBonnRouteParam("incremental_phases", 10));
  ASSERT_TRUE(cugr.setBonnRouteParam("native_only", 1));
  cugr.init(2, 4, {});
  cugr.route(/*incremental=*/false);
  EXPECT_EQ(cugr.totalOverflow(), 0);

  // Add two new dirty nets and update one existing net incrementally.
  odb::dbNet* dirty1 = addNet(
      "dirty_1", {{1, 200, 600, 240, 640}, {2, 10800, 6600, 10840, 6640}});
  odb::dbNet* dirty2 = addNet(
      "dirty_2", {{1, 1700, 300, 1740, 340}, {1, 9200, 7700, 9240, 7740}});
  cugr.updateNet(dirty1);
  cugr.updateNet(dirty2);
  cugr.updateNet(initial_nets[0]);

  cugr.route(/*incremental=*/true);
  EXPECT_EQ(cugr.totalOverflow(), 0);
  EXPECT_FALSE(cugr.getNetRoute(dirty1).empty());
  EXPECT_FALSE(cugr.getNetRoute(dirty2).empty());
  EXPECT_FALSE(cugr.getNetRoute(initial_nets[0]).empty());

  // Second incremental round verifies persistent dual state survives multiple
  // rounds (e.g. repair_design -> repair_timing -> recover_power).
  odb::dbNet* dirty3 = addNet(
      "dirty_3", {{1, 3200, 1800, 3240, 1840}, {2, 7700, 4800, 7740, 4840}});
  cugr.updateNet(dirty3);
  cugr.route(/*incremental=*/true);
  EXPECT_EQ(cugr.totalOverflow(), 0);
  EXPECT_FALSE(cugr.getNetRoute(dirty3).empty());

  // The same call must not silently switch to pattern routing when the
  // native incremental engine is disabled.
  ASSERT_TRUE(cugr.setBonnRouteParam("incremental_bonnroute", 0));
  cugr.updateNet(dirty3);
  EXPECT_THROW(cugr.route(/*incremental=*/true), std::runtime_error);
}

TEST_F(BonnRouteIssue38Test, NativeEcoRelievesFractionalOverflowAfterAdoption)
{
  // Adopt a wire occupying the last M2 track, as after detailed routing.
  // There is no saved dual. A new single-cell stack needs 0.2 tracks on
  // each of two M2 edges; the layer's integer overflow stays zero.
  layers_[1]->setLayerAdjustment(0.95);
  layers_[1]->setArea(40 * 340);
  auto* wire
      = addNet("wire", {{1, 200, 200, 240, 240}, {1, 7700, 200, 7740, 240}});
  CUGR cugr(db_.get(), &logger_, nullptr, nullptr, nullptr);
  cugr.setVerbose(false);
  cugr.setCriticalNetsPercentage(0);
  cugr.setBonnRoute(true);
  ASSERT_TRUE(cugr.setBonnRouteParam("native_only", 1));
  ASSERT_TRUE(cugr.setBonnRouteParam("overflow_passes", 12));
  cugr.init(2, 4, {}, /*adopting_routes=*/true);
  const GRoute original{GSegment(750, 750, 2, 8250, 750, 2)};
  int wires, guides, failed;
  cugr.adoptInitialRoutes({wire}, {original}, {nullptr}, wires, guides, failed);
  ASSERT_EQ(wires, 1);
  cugr.captureOverflowBaseline();
  auto* stack
      = addNet("stack", {{1, 3200, 200, 3240, 240}, {2, 3200, 200, 3240, 240}});
  cugr.updateNet(stack);
  // A timing trial runs before legalization. Its provisional pin centers
  // must not displace the wire just to eliminate fractional overflow.
  EXPECT_TRUE(cugr.route(true, /*pin_access_updated=*/false).empty());
  EXPECT_EQ(cugr.totalOverflow(), 0);
  const auto trial = cugr.edgeOverflows();
  EXPECT_NEAR(*std::ranges::max_element(trial), 0.2, 1e-9);
  cugr.updateNet(stack);
  const auto moved = cugr.route(true, /*pin_access_updated=*/true);
  EXPECT_EQ(moved, std::vector<odb::dbNet*>{wire});
  EXPECT_FALSE(cugr.getNetRoute(wire).empty());
  for (const double overflow : cugr.edgeOverflows()) {
    EXPECT_LE(overflow, 1e-9);
  }
  // Reinitializing without any adopted route must clear the permission
  // to start from live demand alone.
  cugr.init(2, 4, {}, /*adopting_routes=*/true);
  cugr.updateNet(wire);
  EXPECT_THROW(cugr.route(true), std::runtime_error);
}

TEST_F(BonnRouteIssue38Test, IncrementalBonnRouteRelocatesOverflowNeighbors)
{
  // Narrow corridor on row 0 of M2/M4 via obstructions leaving ~1 track on
  // M2 (x=3000..4500, y=0..1500), while row 1 (y=1500..3000) is open.
  // Route an initial net through row 0, then add a dirty net anchored in row 0
  // and verify incremental BonnRoute routes cleanly without congestion drift.
  odb::dbObstruction::create(block_, layers_[1], 3200, 200, 4300, 1450);
  odb::dbObstruction::create(block_, layers_[3], 3200, 0, 4300, 1450);
  odb::dbNet* n0 = addNet("corridor_init",
                          {{1, 200, 50, 240, 90}, {1, 7700, 50, 7740, 90}});

  CUGR cugr(db_.get(), &logger_, nullptr, nullptr, nullptr);
  cugr.setVerbose(false);
  cugr.setCriticalNetsPercentage(0);
  cugr.setBonnRoute(true);
  ASSERT_TRUE(cugr.setBonnRouteParam("phases", 10));
  ASSERT_TRUE(cugr.setBonnRouteParam("incremental_bonnroute", 1));
  ASSERT_TRUE(cugr.setBonnRouteParam("incremental_phases", 10));
  ASSERT_TRUE(cugr.setBonnRouteParam("maze_cleanup", 0));
  cugr.init(2, 4, {});
  cugr.route(/*incremental=*/false);
  EXPECT_FALSE(cugr.getNetRoute(n0).empty());

  odb::dbNet* n1 = addNet("corridor_dirty",
                          {{1, 200, 50, 240, 90}, {1, 7700, 50, 7740, 90}});
  cugr.updateNet(n1);
  cugr.route(/*incremental=*/true);
  EXPECT_FALSE(cugr.getNetRoute(n1).empty());
  EXPECT_EQ(cugr.totalOverflow(), 0);
}

TEST_F(BonnRouteIssue38Test, HighFanoutPerTerminalGoalBoxExactness)
{
  // Create a 22-pin net (> kExactTargets = 16) spanning the grid so
  // setGoalTargets() uses per-terminal GoalBoxes, and verify goal_check = true
  // finds zero cost mismatches against plain Dijkstra.
  std::vector<std::array<int, 5>> pins;
  for (int i = 0; i < 22; i++) {
    const int x = 200 + (i % 6) * 1800;
    const int y = 200 + (i / 6) * 1600;
    pins.push_back({1, x, y, x + 40, y + 40});
  }
  addNet("high_fanout", pins);
  for (int i = 0; i < 6; i++) {
    const int y = 600 + i * 1000;
    addNet("bg_" + std::to_string(i),
           {{1, 200, y, 240, y + 40}, {1, 10800, y, 10840, y + 40}});
  }
  build();

  BonnRouteParams params;
  params.phases = 12;
  params.early_stop = false;
  params.goal_orientation = 1;
  ASSERT_TRUE(params.set("goal_target_boxes", 1));
  params.goal_check = true;
  params.verbose = false;
  params.full_graph = true;

  std::vector<GRNet*> nets;
  for (auto& net : nets_) {
    nets.push_back(net.get());
  }
  BonnRouteGlobal router(grid_.get(), nets, params, &logger_);
  router.run();
  EXPECT_GT(BonnRouteTestPeer::goalChecks(router), 0);
  EXPECT_EQ(BonnRouteTestPeer::goalMismatches(router), 0);
  for (const auto& net : nets_) {
    EXPECT_NE(net->getRoutingTree(), nullptr);
  }
}

}  // namespace
}  // namespace grt
