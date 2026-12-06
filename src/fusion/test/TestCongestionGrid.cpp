// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <string>

#include "fusion/CongestionGrid.h"
#include "fusion/FusionTx.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

class CongestionGridFixture : public odb::SimpleDbFixture
{
 protected:
  CongestionGridFixture()
  {
    create2LevetDbNoBTerms();
    block_ = db_->getChip()->getBlock();
    block_->setDieArea(odb::Rect(0, 0, 4000, 4000));
    block_->findInst("i1")->setOrigin(200, 200);
    block_->findInst("i1")->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    block_->findInst("i2")->setOrigin(200, 3200);
    block_->findInst("i2")->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    block_->findInst("i3")->setOrigin(3200, 1800);
    block_->findInst("i3")->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  }

  odb::dbBlock* block_ = nullptr;
};

TEST_F(CongestionGridFixture,
       IncrementalMatchesFullRebuildAcrossMoveAndRollback)
{
  FusionContext ctx(block_);
  CongestionGrid::Config cfg;
  cfg.nx = 4;
  cfg.ny = 4;
  cfg.tile_wire_capacity = 0.5;
  cfg.max_pins_per_tile = 2.0;

  CongestionGrid grid(&ctx.store(), cfg);
  ctx.deltaBus().addSubscriber(&grid);

  std::string err;
  EXPECT_TRUE(grid.validateConsistency(1e-6, &err)) << err;
  const double initial_energy = grid.congestionEnergy();
  const double initial_pin_energy = grid.pinDensityEnergy();

  odb::dbInst* i3 = block_->findInst("i3");
  ASSERT_NE(i3, nullptr);

  // Move i3 inside a rolled-back transaction; grid must stay consistent both
  // mid-transaction and after rollback.
  {
    FusionTx tx(ctx);
    i3->setOrigin(200, 200);  // Crowd i3 onto i1's tile (6 pins in tile (0,0)).
    (void) ctx.deltaBus().flush();
    EXPECT_TRUE(grid.validateConsistency(1e-6, &err)) << err;
    EXPECT_GT(grid.pinDensityEnergy(), initial_pin_energy);
    tx.rollback();
  }

  EXPECT_TRUE(grid.validateConsistency(1e-6, &err)) << err;
  EXPECT_NEAR(grid.congestionEnergy(), initial_energy, 1e-6);
  EXPECT_NEAR(grid.pinDensityEnergy(), initial_pin_energy, 1e-6);

  // Commit a move and verify incremental update count & exact parity.
  {
    FusionTx tx(ctx);
    i3->setOrigin(1500, 1500);
    tx.commit();
  }
  EXPECT_GE(grid.incrementalUpdateCount(), 2u);
  EXPECT_TRUE(grid.validateConsistency(1e-6, &err)) << err;

  ctx.deltaBus().removeSubscriber(&grid);
}

}  // namespace
}  // namespace ord::fusion
