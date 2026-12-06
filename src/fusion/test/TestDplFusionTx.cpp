// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <string>
#include <vector>

#include "dpl/Opendp.h"
#include "fusion/FusionTx.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

class DplFusionTxFixture : public odb::SimpleDbFixture
{
 protected:
  DplFusionTxFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");

    // Set up a legal 4-row x 20-site core grid (site = 1000 x 1000 DBU)
    // and a properly site-bound standard-cell master before freezing.
    site_ = odb::dbSite::create(lib_, "core_site");
    site_->setWidth(1000);
    site_->setHeight(1000);
    site_->setClass(odb::dbSiteClass::CORE);

    cell_master_ = odb::dbMaster::create(lib_, "buf_core");
    cell_master_->setWidth(1000);
    cell_master_->setHeight(1000);
    cell_master_->setType(odb::dbMasterType::CORE);
    cell_master_->setSite(site_);
    odb::dbMTerm::create(
        cell_master_, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
    odb::dbMTerm::create(
        cell_master_, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);
    cell_master_->setFrozen();

    const odb::Rect area(0, 0, 20000, 4000);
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
                         20,
                         1000);
    }
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbLib* lib_ = nullptr;
  odb::dbMaster* cell_master_ = nullptr;
  odb::dbSite* site_ = nullptr;
};

TEST_F(DplFusionTxFixture, LocalWindowLegalizeCommitsAndRollsBackCleanly)
{
  odb::dbInst* inst = odb::dbInst::create(block_, cell_master_, "u1");
  // Place inside core on an off-site/out-of-die coordinate to force snapping.
  inst->setOrigin(2000, 1000);
  inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  dpl::Opendp opendp(db_.get(), &logger_);

  // Speculative move outside die + local legalization + rollback.
  {
    FusionTx tx(ctx);
    inst->setOrigin(-500, -300);
    const dpl::Opendp::LocalLegalizeResult res
        = opendp.legalizeLocalWindow({inst});
    EXPECT_EQ(res.moved_count, 1u);
    EXPECT_GT(res.total_displacement, 0);
    EXPECT_GE(inst->getLocation().x(), 0);
    EXPECT_GE(inst->getLocation().y(), 0);
    tx.rollback();
  }

  // Original pre-tx coordinate and FusionStore must be restored bit-exactly.
  EXPECT_EQ(inst->getLocation(), odb::Point(2000, 1000));
  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
  const InstHandle h = ctx.store().findInst(inst);
  ASSERT_TRUE(ctx.store().isAlive(h));
  EXPECT_EQ(ctx.store().geom().inst_lx[h.index], 2000);
  EXPECT_EQ(ctx.store().geom().inst_ly[h.index], 1000);

  // Speculative move outside die + local legalization + commit.
  odb::Point legalized_pt;
  {
    FusionTx tx(ctx);
    inst->setOrigin(25000, 9000);
    const dpl::Opendp::LocalLegalizeResult res
        = opendp.legalizeLocalWindow({inst});
    EXPECT_EQ(res.moved_count, 1u);
    EXPECT_GT(res.total_displacement, 0);
    legalized_pt = inst->getLocation();
    EXPECT_LE(legalized_pt.x(), 19000);
    EXPECT_LE(legalized_pt.y(), 3000);
    tx.commit();
  }

  EXPECT_EQ(inst->getLocation(), legalized_pt);
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
  EXPECT_EQ(ctx.store().geom().inst_lx[h.index], legalized_pt.x());
  EXPECT_EQ(ctx.store().geom().inst_ly[h.index], legalized_pt.y());
}

}  // namespace
}  // namespace ord::fusion
