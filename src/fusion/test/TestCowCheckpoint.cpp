// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cstdint>
#include <string>
#include <vector>

#include "fusion/CheckpointManager.h"
#include "fusion/CongestionGrid.h"
#include "fusion/CowSlab.h"
#include "fusion/FusionTx.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

TEST(CowSlabTest, SharesPagesZeroCopyAndIsolatesWrites)
{
  CowSlab<int32_t, 64> base;
  base.resize(256, 0);
  for (uint32_t i = 0; i < 256; ++i) {
    base.set(i, static_cast<int32_t>(i * 10));
  }
  EXPECT_EQ(base.pageCount(), 4u);
  EXPECT_EQ(base.sharedPageCount(), 0u);
  EXPECT_EQ(base.uniquePageCount(), 4u);

  // Clone shares all 4 pages without copying data.
  CowSlab<int32_t, 64> branch = base;
  EXPECT_EQ(base.sharedPageCount(), 4u);
  EXPECT_EQ(branch.sharedPageCount(), 4u);
  EXPECT_EQ(branch.uniquePageCount(), 0u);

  // Writing the identical value preserves sharing.
  EXPECT_FALSE(branch.set(10, 100));
  EXPECT_EQ(branch.sharedPageCount(), 4u);

  // Writing a modified element on page 2 only duplicates page 2.
  EXPECT_TRUE(branch.set(130, 9999));
  EXPECT_EQ(branch.sharedPageCount(), 3u);
  EXPECT_EQ(branch.uniquePageCount(), 1u);
  EXPECT_EQ(base[130], 1300);
  EXPECT_EQ(branch[130], 9999);
  EXPECT_EQ(branch[10], 100);
}

class CheckpointFixture : public odb::SimpleDbFixture
{
 protected:
  CheckpointFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");

    site_ = odb::dbSite::create(lib_, "core_site");
    site_->setWidth(1000);
    site_->setHeight(1000);
    site_->setClass(odb::dbSiteClass::CORE);

    m1_ = odb::dbMaster::create(lib_, "buf1");
    m1_->setWidth(1000);
    m1_->setHeight(1000);
    m1_->setType(odb::dbMasterType::CORE);
    m1_->setSite(site_);
    odb::dbMTerm::create(
        m1_, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
    odb::dbMTerm::create(
        m1_, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);
    m1_->setFrozen();

    m2_ = odb::dbMaster::create(lib_, "buf2");
    m2_->setWidth(2000);
    m2_->setHeight(1000);
    m2_->setType(odb::dbMasterType::CORE);
    m2_->setSite(site_);
    odb::dbMTerm::create(
        m2_, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
    odb::dbMTerm::create(
        m2_, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);
    m2_->setFrozen();

    block_->setDieArea(odb::Rect(0, 0, 100000, 10000));
    block_->setCoreArea(odb::Rect(0, 0, 100000, 10000));
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbLib* lib_ = nullptr;
  odb::dbSite* site_ = nullptr;
  odb::dbMaster* m1_ = nullptr;
  odb::dbMaster* m2_ = nullptr;
};

TEST_F(CheckpointFixture, MultiBranchCowCheckpointAndExactRestore)
{
  // Create 150 instances (>2 CoW pages) so partial edits share untouched pages.
  std::vector<odb::dbInst*> insts;
  for (int i = 0; i < 150; ++i) {
    odb::dbInst* inst
        = odb::dbInst::create(block_, m1_, ("u_" + std::to_string(i)).c_str());
    inst->setOrigin((i % 50) * 2000, (i / 50) * 1000);
    inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    insts.push_back(inst);
  }
  odb::dbNet* net = odb::dbNet::create(block_, "n_crit");
  insts[0]->findITerm("y")->connect(net);
  insts[1]->findITerm("a")->connect(net);

  FusionContext ctx(block_);
  CongestionGrid::Config gcfg;
  gcfg.nx = 8;
  gcfg.ny = 4;
  CongestionGrid grid(&ctx.store(), gcfg);
  ctx.deltaBus().addSubscriber(&grid);

  const NetHandle nh = ctx.store().findNet(net);
  ctx.store().mutableAnalysis().net_worst_slack[nh.index] = -12.5f;

  CheckpointManager ckpt(ctx);
  ASSERT_TRUE(ckpt.saveCheckpoint("root"));

  // Branch A: mutate only insts[0] (resize + move + mirror) and slack.
  insts[0]->swapMaster(m2_);
  insts[0]->setLocationOrient(odb::dbOrientType::MY);
  insts[0]->setLocation(10000, 2000);
  (void) ctx.deltaBus().flush();
  ctx.store().mutableAnalysis().net_worst_slack[nh.index] = -3.0f;
  ASSERT_TRUE(ckpt.saveCheckpoint("branch_a", "root"));

  // Verify CoW sharing between branch_a and root: majority of pages shared.
  const CheckpointStats st_a = ckpt.stats("branch_a");
  EXPECT_GT(st_a.shared_pages, 0u);
  EXPECT_GT(st_a.unique_pages, 0u);
  EXPECT_GT(st_a.shared_pages, st_a.unique_pages);

  // Restore root and branch into Branch B.
  ASSERT_TRUE(ckpt.restoreCheckpoint("root"));
  EXPECT_EQ(insts[0]->getMaster(), m1_);
  EXPECT_EQ(insts[0]->getOrient(), odb::dbOrientType::R0);
  EXPECT_EQ(insts[0]->getLocation(), odb::Point(0, 0));
  EXPECT_FLOAT_EQ(ctx.store().analysis().net_worst_slack[nh.index], -12.5f);

  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
  EXPECT_TRUE(grid.validateConsistency(1e-6, &err)) << err;

  // Switch back to branch_a and verify exact restoration.
  ASSERT_TRUE(ckpt.restoreCheckpoint("branch_a"));
  EXPECT_EQ(insts[0]->getMaster(), m2_);
  EXPECT_EQ(insts[0]->getOrient(), odb::dbOrientType::MY);
  EXPECT_EQ(insts[0]->getLocation(), odb::Point(10000, 2000));
  EXPECT_FLOAT_EQ(ctx.store().analysis().net_worst_slack[nh.index], -3.0f);
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
  EXPECT_TRUE(grid.validateConsistency(1e-6, &err)) << err;

  ctx.deltaBus().removeSubscriber(&grid);
}

}  // namespace
}  // namespace ord::fusion
