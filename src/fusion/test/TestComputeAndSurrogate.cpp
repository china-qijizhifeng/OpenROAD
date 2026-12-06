// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "fusion/ComputeBackend.h"
#include "fusion/CongestionGrid.h"
#include "fusion/FusionTx.h"
#include "fusion/PinAccessRiskModel.h"
#include "fusion/SurrogateModel.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

TEST(ComputeBackendTest, DeterministicReductionIsBitExact1TvsNT)
{
  constexpr size_t kN = 10000;
  std::vector<float> a(kN);
  std::vector<float> b(kN);
  for (size_t i = 0; i < kN; ++i) {
    a[i] = static_cast<float>((i % 97) * 0.137 - 4.21);
    b[i] = static_cast<float>((i % 53) * 0.271 + 1.09);
  }

  ComputeBackend b1(BackendKind::kCpuScalar, /*num_threads=*/1);
  ComputeBackend b4(BackendKind::kCpuSimd, /*num_threads=*/4);
  ComputeBackend bg(BackendKind::kGpuOptional, /*num_threads=*/8);

  const double s1 = b1.deterministicDot(a.data(), b.data(), kN, 128);
  const double s4 = b4.deterministicDot(a.data(), b.data(), kN, 128);
  const double sg = bg.deterministicDot(a.data(), b.data(), kN, 128);

  const auto cmp14 = ComputeBackend::compareVectors({s1}, {s4}, 0.0);
  const auto cmp1g = ComputeBackend::compareVectors({s1}, {sg}, 0.0);
  EXPECT_TRUE(cmp14.bit_exact);
  EXPECT_TRUE(cmp1g.bit_exact);
  EXPECT_DOUBLE_EQ(cmp14.max_abs_diff, 0.0);
  EXPECT_DOUBLE_EQ(cmp1g.max_abs_diff, 0.0);
}

class SurrogateFixture : public odb::SimpleDbFixture
{
 protected:
  SurrogateFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");

    site_ = odb::dbSite::create(lib_, "core_site");
    site_->setWidth(1000);
    site_->setHeight(1000);
    site_->setClass(odb::dbSiteClass::CORE);

    master_ = odb::dbMaster::create(lib_, "buf_s");
    master_->setWidth(1000);
    master_->setHeight(1000);
    master_->setType(odb::dbMasterType::CORE);
    master_->setSite(site_);
    odb::dbMTerm::create(
        master_, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
    odb::dbMTerm::create(
        master_, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);
    master_->setFrozen();

    block_->setDieArea(odb::Rect(0, 0, 8000, 4000));
    block_->setCoreArea(odb::Rect(0, 0, 8000, 4000));
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbLib* lib_ = nullptr;
  odb::dbSite* site_ = nullptr;
  odb::dbMaster* master_ = nullptr;
};

TEST_F(SurrogateFixture, RanksCrowdedHotspotTileHigherThanSparseRegion)
{
  // Crowd 4 instances into tile (0, 0) [0..2000, 0..2000] while leaving
  // tile (3, 1) [6000..8000, 2000..4000] sparse.
  std::vector<odb::dbInst*> insts;
  for (int i = 0; i < 4; ++i) {
    odb::dbInst* inst = odb::dbInst::create(
        block_, master_, ("c_" + std::to_string(i)).c_str());
    inst->setOrigin((i % 2) * 500, (i / 2) * 500);
    inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    insts.push_back(inst);
  }
  odb::dbNet* n1 = odb::dbNet::create(block_, "n_hot_1");
  odb::dbNet* n2 = odb::dbNet::create(block_, "n_hot_2");
  insts[0]->findITerm("y")->connect(n1);
  insts[1]->findITerm("a")->connect(n1);
  insts[2]->findITerm("y")->connect(n2);
  insts[3]->findITerm("a")->connect(n2);

  FusionContext ctx(block_);
  CongestionGrid::Config gcfg;
  gcfg.nx = 4;
  gcfg.ny = 2;
  gcfg.tile_wire_capacity = 0.5;
  gcfg.max_pins_per_tile = 2.0;
  CongestionGrid grid(&ctx.store(), gcfg);
  ctx.deltaBus().addSubscriber(&grid);

  PinAccessRiskModel::Config pa_cfg;
  pa_cfg.nx = 4;
  pa_cfg.ny = 2;
  pa_cfg.min_pin_pitch_dbu = 1000;
  PinAccessRiskModel pa_model(pa_cfg);
  pa_model.analyze(ctx.store());

  const NetHandle h1 = ctx.store().findNet(n1);
  ctx.store().mutableAnalysis().net_coupling_cap[h1.index] = 1.5f;
  ctx.store().mutableAnalysis().net_worst_slack[h1.index] = -3.0f;

  FastPhysicalSurrogate surrogate;
  const SurrogatePrediction pred
      = surrogate.predictFromState(ctx.store(), grid, &pa_model);

  ASSERT_EQ(pred.tile_drc_prob.size(), 8u);
  // Tile (0, 0) is index 0; sparse tile (3, 1) is index 7.
  EXPECT_GT(pred.tile_drc_prob[0], pred.tile_drc_prob[7]);
  EXPECT_GT(pred.tile_drc_prob[0], 0.5);
  EXPECT_GT(pred.tile_si_risk[0], pred.tile_si_risk[7]);
  ASSERT_FALSE(pred.top_hotspot_tiles.empty());
  EXPECT_EQ(pred.top_hotspot_tiles.front(), 0u);

  ctx.deltaBus().removeSubscriber(&grid);
}

}  // namespace
}  // namespace ord::fusion
