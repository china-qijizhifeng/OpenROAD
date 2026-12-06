// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <string>
#include <vector>

#include "dpl/Opendp.h"
#include "fusion/CongestionGrid.h"
#include "fusion/UnifiedMoveEvaluator.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

class UnifiedMoveEvaluatorFixture : public odb::SimpleDbFixture
{
 protected:
  UnifiedMoveEvaluatorFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");

    site_ = odb::dbSite::create(lib_, "core_site");
    site_->setWidth(1000);
    site_->setHeight(1000);
    site_->setClass(odb::dbSiteClass::CORE);

    master_x1_ = odb::dbMaster::create(lib_, "buf_x1");
    master_x1_->setWidth(1000);
    master_x1_->setHeight(1000);
    master_x1_->setType(odb::dbMasterType::CORE);
    master_x1_->setSite(site_);
    odb::dbMTerm::create(
        master_x1_, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
    odb::dbMTerm::create(
        master_x1_, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);
    master_x1_->setFrozen();

    master_x2_ = odb::dbMaster::create(lib_, "buf_x2");
    master_x2_->setWidth(2000);
    master_x2_->setHeight(1000);
    master_x2_->setType(odb::dbMasterType::CORE);
    master_x2_->setSite(site_);
    odb::dbMTerm::create(
        master_x2_, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
    odb::dbMTerm::create(
        master_x2_, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);
    master_x2_->setFrozen();

    const odb::Rect area(0, 0, 8000, 4000);
    block_->setDieArea(area);
    block_->setCoreArea(area);
    for (int r = 0; r < 4; ++r) {
      odb::dbRow::create(block_,
                         ("row_" + std::to_string(r)).c_str(),
                         site_,
                         0,
                         r * 1000,
                         odb::dbOrientType::R0,
                         odb::dbRowDir::HORIZONTAL,
                         8,
                         1000);
    }
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbLib* lib_ = nullptr;
  odb::dbSite* site_ = nullptr;
  odb::dbMaster* master_x1_ = nullptr;
  odb::dbMaster* master_x2_ = nullptr;
};

TEST_F(UnifiedMoveEvaluatorFixture, AcceptsImprovingMoveAndRejectsCongestedMove)
{
  odb::dbInst* u1 = odb::dbInst::create(block_, master_x1_, "u1");
  odb::dbInst* u2 = odb::dbInst::create(block_, master_x1_, "u2");
  odb::dbNet* n = odb::dbNet::create(block_, "n_sig");
  u1->findITerm("y")->connect(n);
  u2->findITerm("a")->connect(n);
  u1->setOrigin(1000, 1000);
  u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u2->setOrigin(6000, 1000);
  u2->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  CongestionGrid::Config cfg;
  cfg.nx = 4;
  cfg.ny = 2;
  cfg.tile_wire_capacity = 0.5;
  cfg.max_pins_per_tile = 2.0;
  CongestionGrid grid(&ctx.store(), cfg);
  ctx.deltaBus().addSubscriber(&grid);

  dpl::Opendp opendp(db_.get(), &logger_);
  auto legalizer = [&](const std::vector<odb::dbInst*>& insts) -> int64_t {
    return opendp.legalizeLocalWindow(insts).total_displacement;
  };
  // Simple deterministic proxy probe: timing improves if u1 is resized to x2.
  auto probe = [&](MoveMetrics& m) {
    if (u1->getMaster() == master_x2_) {
      m.wns = -10.0;
      m.tns = -20.0;
    } else {
      m.wns = -50.0;
      m.tns = -100.0;
    }
  };

  UnifiedMoveEvaluator eval(ctx, &grid, legalizer, probe);
  UnifiedCostWeights weights;
  weights.alpha_tns = 1.0;
  weights.beta_wns = 2.0;
  weights.lambda_cong = 5.0;
  weights.lambda_pin = 100.0;

  // Move 1: crowding u2 onto u1's tile worsens pin density without timing gain
  // -> must be rejected and rolled back cleanly.
  const MoveEvalResult r_reject = eval.evaluateAndApply(
      [&]() {
        u2->setOrigin(1000, 1000);
        return true;
      },
      weights);
  EXPECT_FALSE(r_reject.accepted);
  EXPECT_EQ(r_reject.reject_reason, "no_objective_improvement");
  EXPECT_EQ(u2->getLocation(), odb::Point(6000, 1000));

  // Move 2: move u1 outside die with tight displacement cap -> rejected by
  // on-the-fly legalization displacement guardrail.
  UnifiedCostWeights tight_disp = weights;
  tight_disp.max_displacement_dbu = 100;
  const MoveEvalResult r_disp = eval.evaluateAndApply(
      [&]() {
        u1->swapMaster(master_x2_);
        u1->setOrigin(-2000, -1000);
        return true;
      },
      tight_disp);
  EXPECT_FALSE(r_disp.accepted);
  EXPECT_EQ(r_disp.reject_reason, "displacement_limit_exceeded");
  EXPECT_EQ(u1->getMaster(), master_x1_);
  EXPECT_EQ(u1->getLocation(), odb::Point(1000, 1000));

  // Move 3: clean resize improving WNS/TNS within displacement budget ->
  // accepted and committed.
  const MoveEvalResult r_accept = eval.evaluateAndApply(
      [&]() {
        u1->swapMaster(master_x2_);
        return true;
      },
      weights);
  EXPECT_TRUE(r_accept.accepted);
  EXPECT_LT(r_accept.delta_cost, 0.0);
  EXPECT_EQ(u1->getMaster(), master_x2_);

  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
  EXPECT_TRUE(grid.validateConsistency(1e-6, &err)) << err;
  EXPECT_EQ(eval.evaluatedCount(), 3u);
  EXPECT_EQ(eval.acceptedCount(), 1u);
  EXPECT_EQ(eval.rejectedCount(), 2u);
  EXPECT_EQ(eval.baselineCacheHits(), 2u);

  ctx.deltaBus().removeSubscriber(&grid);
}

}  // namespace
}  // namespace ord::fusion
