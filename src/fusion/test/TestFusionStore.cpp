// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cstdint>
#include <string>

#include "fusion/FusionStore.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbDeltaBus.h"
#include "odb/dbTypes.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

class FusionStoreFixture : public odb::SimpleDbFixture
{
 protected:
  FusionStoreFixture()
  {
    create2LevetDbNoBTerms();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");
    and2_ = lib_->findMaster("and2");
    or2_ = lib_->findMaster("or2");
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbLib* lib_ = nullptr;
  odb::dbMaster* and2_ = nullptr;
  odb::dbMaster* or2_ = nullptr;
};

TEST_F(FusionStoreFixture, InitialSyncAndCachelineAlignment)
{
  FusionStore store(block_);
  std::string err;
  EXPECT_TRUE(store.validateConsistency(&err)) << err;
  EXPECT_EQ(store.liveInstCount(), 3u);
  EXPECT_EQ(store.liveNetCount(), 7u);
  EXPECT_EQ(store.livePinCount(), 9u);

  // Verify 64-byte alignment of hot coordinate columns.
  EXPECT_EQ(reinterpret_cast<uintptr_t>(store.geom().inst_lx.data()) % 64u, 0u);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(store.geom().inst_ly.data()) % 64u, 0u);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(store.geom().pin_x.data()) % 64u, 0u);
  EXPECT_EQ(reinterpret_cast<uintptr_t>(store.geom().pin_y.data()) % 64u, 0u);
}

TEST_F(FusionStoreFixture, IncrementalPlacementUpdateSkipsCsrRebuild)
{
  odb::dbDeltaBus bus(block_);
  FusionStore store(block_);
  bus.addSubscriber(&store);

  const uint64_t initial_rebuilds = store.csrRebuildCount();
  odb::dbInst* i1 = block_->findInst("i1");
  ASSERT_NE(i1, nullptr);
  i1->setOrigin(1000, 2000);
  i1->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  const odb::ChangeSet delta = bus.flush();
  EXPECT_FALSE(delta.empty());
  EXPECT_EQ(store.csrRebuildCount(), initial_rebuilds);
  EXPECT_EQ(store.incrementalUpdateCount(), 1u);

  std::string err;
  EXPECT_TRUE(store.validateConsistency(&err)) << err;

  const InstHandle h = store.findInst(i1);
  ASSERT_TRUE(store.isAlive(h));
  EXPECT_EQ(store.geom().inst_lx[h.index], 1000);
  EXPECT_EQ(store.geom().inst_ly[h.index], 2000);
}

TEST_F(FusionStoreFixture, GenerationalHandleGuardsAgainstSlotReuse)
{
  odb::dbDeltaBus bus(block_);
  FusionStore store(block_);
  bus.addSubscriber(&store);

  odb::dbInst* temp = odb::dbInst::create(block_, and2_, "temp_inst");
  (void) bus.flush();
  const InstHandle old_handle = store.findInst(temp);
  ASSERT_TRUE(store.isAlive(old_handle));

  odb::dbInst::destroy(temp);
  (void) bus.flush();
  EXPECT_FALSE(store.isAlive(old_handle));

  odb::dbInst* replacement = odb::dbInst::create(block_, or2_, "new_inst");
  (void) bus.flush();
  const InstHandle new_handle = store.findInst(replacement);
  ASSERT_TRUE(store.isAlive(new_handle));
  // Slot is reused but generation must advance so old_handle stays dead.
  EXPECT_EQ(new_handle.index, old_handle.index);
  EXPECT_GT(new_handle.generation, old_handle.generation);
  EXPECT_FALSE(store.isAlive(old_handle));

  std::string err;
  EXPECT_TRUE(store.validateConsistency(&err)) << err;
}

TEST_F(FusionStoreFixture, MasterSwapAndSnapshotRestore)
{
  odb::dbDeltaBus bus(block_);
  FusionStore store(block_);
  bus.addSubscriber(&store);

  odb::dbInst* i2 = block_->findInst("i2");
  ASSERT_NE(i2, nullptr);
  i2->setOrigin(400, 800);
  i2->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  (void) bus.flush();

  const FusionStore::Snapshot snap = store.takeSnapshot();
  const InstHandle h2 = store.findInst(i2);
  store.mutableAnalysis().inst_ir_drop[h2.index] = 0.042f;

  i2->swapMaster(or2_);
  i2->setOrigin(900, 1200);
  (void) bus.flush();
  EXPECT_EQ(store.geom().inst_master_id[h2.index], or2_->getId());
  EXPECT_EQ(store.geom().inst_lx[h2.index], 900);

  // Snapshot restore reverts in-memory SoA columns to snapshot state.
  store.restoreSnapshot(snap);
  EXPECT_EQ(store.geom().inst_master_id[h2.index], and2_->getId());
  EXPECT_EQ(store.geom().inst_lx[h2.index], 400);
  EXPECT_FLOAT_EQ(store.analysis().inst_ir_drop[h2.index], 0.0f);
}

}  // namespace
}  // namespace ord::fusion
