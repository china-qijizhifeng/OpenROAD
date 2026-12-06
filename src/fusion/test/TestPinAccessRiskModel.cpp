// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <string>

#include "fusion/FusionTx.h"
#include "fusion/PinAccessRiskModel.h"
#include "fusion/UnifiedMoveEvaluator.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

class PinAccessRiskFixture : public odb::SimpleDbFixture
{
 protected:
  PinAccessRiskFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");

    site_ = odb::dbSite::create(lib_, "core_site");
    site_->setWidth(1000);
    site_->setHeight(1000);
    site_->setClass(odb::dbSiteClass::CORE);

    master_ = odb::dbMaster::create(lib_, "inv_pa");
    master_->setWidth(1000);
    master_->setHeight(1000);
    master_->setType(odb::dbMasterType::CORE);
    master_->setSite(site_);
    auto* m_a = odb::dbMTerm::create(
        master_, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
    auto* m_y = odb::dbMTerm::create(
        master_, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);

    // Give distinct pin geometries so pins land at well-defined coordinates.
    auto* layer = db_->getTech()->findLayer("L1");
    if (layer != nullptr) {
      auto* pin_a = odb::dbMPin::create(m_a);
      odb::dbBox::create(pin_a, layer, 100, 400, 200, 600);
      auto* pin_y = odb::dbMPin::create(m_y);
      odb::dbBox::create(pin_y, layer, 800, 400, 900, 600);
    }
    master_->setFrozen();

    const odb::Rect area(0, 0, 8000, 4000);
    block_->setDieArea(area);
    block_->setCoreArea(area);
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbLib* lib_ = nullptr;
  odb::dbSite* site_ = nullptr;
  odb::dbMaster* master_ = nullptr;
};

TEST_F(PinAccessRiskFixture, DetectsDistinctNetConflictsAndIgnoresSameNet)
{
  odb::dbInst* u1 = odb::dbInst::create(block_, master_, "u1");
  odb::dbInst* u2 = odb::dbInst::create(block_, master_, "u2");
  odb::dbNet* n1 = odb::dbNet::create(block_, "n1");
  odb::dbNet* n2 = odb::dbNet::create(block_, "n2");
  odb::dbNet* n3 = odb::dbNet::create(block_, "n3");

  // Connect u1/y and u2/a to distinct nets first so adjacent placement creates
  // a pin-access conflict at the shared boundary.
  u1->findITerm("a")->connect(n1);
  u1->findITerm("y")->connect(n2);
  u2->findITerm("a")->connect(n3);

  u1->setOrigin(1000, 1000);
  u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u2->setOrigin(2000, 1000);  // u1/y @ x=1850, u2/a @ x=2150 -> dist 300
  u2->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  PinAccessRiskModel::Config cfg;
  cfg.nx = 4;
  cfg.ny = 2;
  cfg.min_pin_pitch_dbu = 500;
  cfg.tracks_per_tile = 8.0;
  cfg.conflict_track_penalty = 0.6;
  PinAccessRiskModel model(cfg);

  const auto summary_conflict = model.analyze(ctx.store());
  EXPECT_GT(summary_conflict.total_conflict_pairs, 0u);
  EXPECT_GT(summary_conflict.total_pin_access_energy, 0.0);
  EXPECT_GT(summary_conflict.max_tile_blocked_tracks, 0.0);

  const InstHandle h1 = ctx.store().findInst(u1);
  const InstHandle h2 = ctx.store().findInst(u2);
  ASSERT_TRUE(static_cast<bool>(h1));
  ASSERT_TRUE(static_cast<bool>(h2));
  EXPECT_GT(ctx.store().analysis().inst_pin_access_cost[h1.index], 0.0f);
  EXPECT_GT(ctx.store().analysis().inst_pin_access_cost[h2.index], 0.0f);

  // Reconnect u2/a to the SAME net n2 as u1/y -> conflict disappears.
  u2->findITerm("a")->connect(n2);
  (void) ctx.deltaBus().flush();
  const auto summary_same_net = model.analyze(ctx.store());
  EXPECT_EQ(summary_same_net.total_conflict_pairs, 0u);
  EXPECT_DOUBLE_EQ(summary_same_net.total_pin_access_energy, 0.0);

  // Restore distinct net and separate u2 far away -> zero conflict.
  u2->findITerm("a")->connect(n3);
  u2->setOrigin(6000, 1000);
  (void) ctx.deltaBus().flush();
  const auto summary_far = model.analyze(ctx.store());
  EXPECT_EQ(summary_far.total_conflict_pairs, 0u);
  EXPECT_DOUBLE_EQ(summary_far.total_pin_access_energy, 0.0);
}

TEST_F(PinAccessRiskFixture, UnifiedMoveEvaluatorRejectsPinAccessConflict)
{
  odb::dbInst* u1 = odb::dbInst::create(block_, master_, "u1");
  odb::dbInst* u2 = odb::dbInst::create(block_, master_, "u2");
  odb::dbNet* n1 = odb::dbNet::create(block_, "n1");
  odb::dbNet* n2 = odb::dbNet::create(block_, "n2");
  u1->findITerm("y")->connect(n1);
  u2->findITerm("a")->connect(n2);

  u1->setOrigin(1000, 1000);
  u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u2->setOrigin(5000, 1000);
  u2->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  PinAccessRiskModel::Config cfg;
  cfg.nx = 4;
  cfg.ny = 2;
  cfg.min_pin_pitch_dbu = 600;
  PinAccessRiskModel pa_model(cfg);

  // Small timing gain when u2 moves closer, but overshadowed by lambda_pa.
  auto probe = [&](MoveMetrics& m) {
    m.wns = (u2->getLocation().x() < 3000) ? -9.9 : -10.0;
    m.tns = m.wns;
  };

  UnifiedMoveEvaluator eval(ctx, nullptr, nullptr, probe, &pa_model);
  UnifiedCostWeights weights;
  weights.alpha_tns = 1.0;
  weights.beta_wns = 1.0;
  weights.lambda_pa = 100.0;

  // Moving u2 right next to u1 creates a pin-access conflict -> rejected.
  const MoveEvalResult res = eval.evaluateAndApply(
      [&]() {
        u2->setOrigin(2000, 1000);
        return true;
      },
      weights);
  EXPECT_FALSE(res.accepted);
  EXPECT_GT(res.after.pin_access_energy, res.before.pin_access_energy);
  EXPECT_EQ(u2->getLocation(), odb::Point(5000, 1000));

  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
}

TEST_F(PinAccessRiskFixture, IncrementalDeltaUpdatesMatchFullAnalysis)
{
  odb::dbInst* u1 = odb::dbInst::create(block_, master_, "u1");
  odb::dbInst* u2 = odb::dbInst::create(block_, master_, "u2");
  odb::dbInst* u3 = odb::dbInst::create(block_, master_, "u3");
  odb::dbNet* n1 = odb::dbNet::create(block_, "n1");
  odb::dbNet* n2 = odb::dbNet::create(block_, "n2");
  odb::dbNet* n3 = odb::dbNet::create(block_, "n3");

  u1->findITerm("y")->connect(n1);
  u2->findITerm("a")->connect(n2);
  u3->findITerm("a")->connect(n3);

  u1->setOrigin(1000, 1000);
  u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u2->setOrigin(5000, 1000);
  u2->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u3->setOrigin(6000, 2000);
  u3->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  PinAccessRiskModel::Config cfg;
  cfg.nx = 4;
  cfg.ny = 2;
  cfg.min_pin_pitch_dbu = 500;
  PinAccessRiskModel pa_model(cfg);
  pa_model.attach(&ctx.store());
  ctx.deltaBus().addSubscriber(&pa_model);

  EXPECT_EQ(pa_model.totalConflictPairs(), 0u);

  // Move u2 next to u1 -> incremental update must detect conflict.
  u2->setLocation(2000, 1000);
  (void) ctx.deltaBus().flush();
  EXPECT_GT(pa_model.totalConflictPairs(), 0u);
  EXPECT_GE(pa_model.incrementalUpdateCount(), 1u);
  std::string err;
  EXPECT_TRUE(pa_model.validateConsistency(ctx.store(), 1e-6, &err)) << err;

  // Speculative mirror inside FusionTx + rollback -> must match full rebuild.
  {
    FusionTx tx(ctx);
    u2->setLocationOrient(odb::dbOrientType::MY);
    (void) ctx.deltaBus().flush();
    EXPECT_EQ(pa_model.totalConflictPairs(), 0u);
    EXPECT_TRUE(pa_model.validateConsistency(ctx.store(), 1e-6, &err)) << err;
    tx.rollback();
  }
  EXPECT_GT(pa_model.totalConflictPairs(), 0u);
  EXPECT_TRUE(pa_model.validateConsistency(ctx.store(), 1e-6, &err)) << err;

  // Reconnect u2/a onto n1 -> conflict resolves incrementally.
  u2->findITerm("a")->connect(n1);
  (void) ctx.deltaBus().flush();
  EXPECT_EQ(pa_model.totalConflictPairs(), 0u);
  EXPECT_TRUE(pa_model.validateConsistency(ctx.store(), 1e-6, &err)) << err;

  ctx.deltaBus().removeSubscriber(&pa_model);
}

}  // namespace
}  // namespace ord::fusion
