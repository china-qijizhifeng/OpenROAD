// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <string>
#include <vector>

#include "br/BrIncrementalCore.h"
#include "br/BrPatchEco.h"
#include "dpl/Opendp.h"
#include "fusion/FusionTx.h"
#include "fusion/PatchEcoCoordinator.h"
#include "fusion/PinAccessRiskModel.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

class PatchEcoFixture : public odb::SimpleDbFixture
{
 protected:
  PatchEcoFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");

    site_ = odb::dbSite::create(lib_, "core_site");
    site_->setWidth(1000);
    site_->setHeight(1000);
    site_->setClass(odb::dbSiteClass::CORE);

    master_ = odb::dbMaster::create(lib_, "buf_asym");
    master_->setWidth(1000);
    master_->setHeight(1000);
    master_->setType(odb::dbMasterType::CORE);
    master_->setSite(site_);
    auto* m_a = odb::dbMTerm::create(
        master_, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
    auto* m_y = odb::dbMTerm::create(
        master_, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);
    auto* layer = db_->getTech()->findLayer("L1");
    if (layer != nullptr) {
      auto* pa = odb::dbMPin::create(m_a);
      odb::dbBox::create(pa, layer, 100, 400, 200, 600);
      auto* py = odb::dbMPin::create(m_y);
      odb::dbBox::create(py, layer, 800, 400, 900, 600);
    }
    master_->setFrozen();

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
  odb::dbMaster* master_ = nullptr;
};

TEST_F(PatchEcoFixture, ResolvesPatchDrcViaMirrorOrShiftAndBridgesBonnRoute)
{
  // Exercise BonnRoute Sec. 5.2 PieceGraph incremental classification helper.
  drt::br::PieceGraph pg;
  pg.num_nodes = 5;
  // Nodes 0, 2 are pins; node 1 is a legal bridge between them (kept);
  // node 3 is legal hanging wire (reserved); node 4 is illegal piece (ripup).
  pg.is_pin = {1, 0, 1, 0, 0};
  pg.legal = {1, 1, 1, 1, 0};
  pg.is_short = {0, 0, 0, 0, 0};
  pg.edges = {{0, 1}, {1, 2}, {2, 3}, {3, 4}};
  const drt::br::IncrementalPieceSummary piece_summary
      = drt::br::classifyIncrementalPieces(pg);
  EXPECT_EQ(piece_summary.kept_count, 1u);
  EXPECT_EQ(piece_summary.reserved_count, 1u);
  EXPECT_EQ(piece_summary.ripup_count, 1u);

  // Set up two adjacent instances with distinct nets colliding at boundary.
  odb::dbInst* u1 = odb::dbInst::create(block_, master_, "u1");
  odb::dbInst* u2 = odb::dbInst::create(block_, master_, "u2");
  odb::dbNet* n1 = odb::dbNet::create(block_, "n1");
  odb::dbNet* n2 = odb::dbNet::create(block_, "n2");
  u1->findITerm("y")->connect(n1);
  u2->findITerm("a")->connect(n2);
  u1->setOrigin(1000, 1000);
  u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u2->setOrigin(2000, 1000);
  u2->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  dpl::Opendp opendp(db_.get(), &logger_);
  auto legalizer = [&](const std::vector<odb::dbInst*>& insts) -> int64_t {
    return opendp.legalizeLocalWindow(insts).total_displacement;
  };

  // Use PinAccessRiskModel as the local DR conflict oracle.
  PinAccessRiskModel::Config pa_cfg;
  pa_cfg.nx = 4;
  pa_cfg.ny = 2;
  pa_cfg.min_pin_pitch_dbu = 500;
  PinAccessRiskModel pa_model(pa_cfg);

  auto dr_oracle = [&]() -> PatchDrOutcome {
    const auto s = pa_model.analyze(ctx.store());
    return PatchDrOutcome{.drc_count = s.total_conflict_pairs,
                          .timing_cost = 0.0,
                          .routable = true};
  };

  // Build BonnRoute PatchEcoRequest -> PatchEcoSpec.
  drt::br::PatchEcoRequest br_req;
  br_req.patch_bbox = {1000, 1000, 3000, 2000};
  br_req.failing_net_ids = {n1->getId(), n2->getId()};
  br_req.candidate_inst_ids = {u2->getId()};
  br_req.trigger = drt::br::PatchEcoTrigger::kPinAccessFail;

  PatchEcoSpec spec;
  spec.patch_bbox = odb::Rect(br_req.patch_bbox.x_min,
                              br_req.patch_bbox.y_min,
                              br_req.patch_bbox.x_max,
                              br_req.patch_bbox.y_max);
  spec.failing_net_ids = br_req.failing_net_ids;
  spec.candidate_inst_ids = br_req.candidate_inst_ids;

  PatchEcoCoordinator coord(ctx, legalizer, dr_oracle);
  PatchEcoConfig eco_cfg;
  eco_cfg.site_width_dbu = 1000;
  eco_cfg.enable_mirror = true;
  eco_cfg.max_shift_sites = 2;

  const PatchEcoResult res = coord.resolvePatch(spec, eco_cfg);
  EXPECT_TRUE(res.improved);
  EXPECT_GT(res.initial_drc, 0u);
  EXPECT_EQ(res.final_drc, 0u);
  EXPECT_EQ(res.accepted_inst_db_id, u2->getId());
  EXPECT_EQ(res.action_taken, "mirror");
  EXPECT_EQ(u2->getOrient(), odb::dbOrientType::MY);

  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
}

TEST_F(PatchEcoFixture, ResolvesPatchDrcViaLegalizedSiteShiftWhenMirrorDisabled)
{
  odb::dbInst* u1 = odb::dbInst::create(block_, master_, "u1");
  odb::dbInst* u2 = odb::dbInst::create(block_, master_, "u2");
  odb::dbNet* n1 = odb::dbNet::create(block_, "n1");
  odb::dbNet* n2 = odb::dbNet::create(block_, "n2");
  u1->findITerm("y")->connect(n1);
  u2->findITerm("a")->connect(n2);
  u1->setOrigin(1000, 1000);
  u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u2->setOrigin(2000, 1000);
  u2->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  dpl::Opendp opendp(db_.get(), &logger_);
  auto legalizer = [&](const std::vector<odb::dbInst*>& insts) -> int64_t {
    return opendp.legalizeLocalWindow(insts).total_displacement;
  };
  PinAccessRiskModel::Config pa_cfg;
  pa_cfg.nx = 4;
  pa_cfg.ny = 2;
  pa_cfg.min_pin_pitch_dbu = 500;
  PinAccessRiskModel pa_model(pa_cfg);
  auto dr_oracle = [&]() -> PatchDrOutcome {
    const auto s = pa_model.analyze(ctx.store());
    return PatchDrOutcome{.drc_count = s.total_conflict_pairs,
                          .timing_cost = 0.0,
                          .routable = true};
  };

  PatchEcoCoordinator coord(ctx, legalizer, dr_oracle);
  PatchEcoSpec spec;
  spec.candidate_inst_ids = {u2->getId()};
  PatchEcoConfig eco_cfg;
  eco_cfg.site_width_dbu = 1000;
  eco_cfg.enable_mirror = false;
  eco_cfg.max_shift_sites = 2;

  const PatchEcoResult res = coord.resolvePatch(spec, eco_cfg);
  EXPECT_TRUE(res.improved);
  EXPECT_EQ(res.final_drc, 0u);
  EXPECT_EQ(res.action_taken, "shift_+1_site");
  EXPECT_EQ(u2->getLocation(), odb::Point(3000, 1000));

  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
}

TEST_F(PatchEcoFixture, RollsBackCleanlyWhenNoCandidateResolvesDrc)
{
  odb::dbInst* u1 = odb::dbInst::create(block_, master_, "u1");
  u1->setOrigin(2000, 1000);
  u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  auto always_stuck_oracle = [&]() -> PatchDrOutcome {
    return PatchDrOutcome{
        .drc_count = 3u, .timing_cost = 1.0, .routable = true};
  };

  PatchEcoCoordinator coord(ctx, nullptr, always_stuck_oracle);
  PatchEcoSpec spec;
  spec.candidate_inst_ids = {u1->getId()};
  PatchEcoConfig eco_cfg;
  eco_cfg.max_total_attempts = 4;

  const PatchEcoResult res = coord.resolvePatch(spec, eco_cfg);
  EXPECT_FALSE(res.improved);
  EXPECT_EQ(res.initial_drc, 3u);
  EXPECT_EQ(res.final_drc, 3u);
  EXPECT_EQ(res.attempts, 4u);
  EXPECT_EQ(res.action_taken, "none");
  // State must be restored bit-for-bit to original origin and orient.
  EXPECT_EQ(u1->getLocation(), odb::Point(2000, 1000));
  EXPECT_EQ(u1->getOrient(), odb::dbOrientType::R0);

  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
}

}  // namespace
}  // namespace ord::fusion
