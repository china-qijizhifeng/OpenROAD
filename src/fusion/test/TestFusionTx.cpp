// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cstdint>
#include <string>
#include <vector>

#include "fusion/FusionTx.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

class RecordingParticipant : public IFusionTxParticipant
{
 public:
  RecordingParticipant(std::string tag,
                       const uint32_t scope,
                       std::vector<std::string>* log)
      : tag_(std::move(tag)), scope_(scope), log_(log)
  {
  }

  uint32_t scopeMask() const override { return scope_; }
  void onTxBegin(const uint32_t depth) override
  {
    log_->push_back(tag_ + ":begin:" + std::to_string(depth));
  }
  void onTxCommit(const uint32_t depth) override
  {
    log_->push_back(tag_ + ":commit:" + std::to_string(depth));
  }
  void onTxRollback(const uint32_t depth) override
  {
    log_->push_back(tag_ + ":rollback:" + std::to_string(depth));
  }

 private:
  std::string tag_;
  uint32_t scope_;
  std::vector<std::string>* log_;
};

class FusionTxFixture : public odb::SimpleDbFixture
{
 protected:
  FusionTxFixture()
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

TEST_F(FusionTxFixture, RollbackRestoresOriginOrientStatusMasterAndStore)
{
  odb::dbInst* i1 = block_->findInst("i1");
  ASSERT_NE(i1, nullptr);
  i1->setOrigin(100, 200);
  i1->setOrient(odb::dbOrientType::R0);
  i1->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  std::vector<std::string> log;
  RecordingParticipant dpl_p("dpl", toScope(TxScope::kLegalization), &log);
  RecordingParticipant est_p("est", toScope(TxScope::kParasitics), &log);
  ctx.registerParticipant(&dpl_p);
  ctx.registerParticipant(&est_p);

  {
    FusionTx tx(ctx);
    i1->setOrigin(777, 888);
    // Orientation and placement status are restored directly in dbJournal
    // without ODB callbacks; FusionTx must still keep FusionStore in sync.
    i1->setOrient(odb::dbOrientType::MY);
    i1->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    i1->swapMaster(or2_);
    odb::dbInst::create(block_, and2_, "transient_buf");

    // Flush mid-transaction so FusionStore observes the speculative state.
    (void) ctx.deltaBus().flush();
    std::string mid_err;
    EXPECT_TRUE(ctx.store().validateConsistency(&mid_err)) << mid_err;
    EXPECT_EQ(ctx.store().liveInstCount(), 4u);
    // Scope exit without commit() triggers RAII rollback.
  }

  EXPECT_EQ(ctx.txDepth(), 0u);
  EXPECT_EQ(i1->getLocation(), odb::Point(100, 200));
  EXPECT_EQ(i1->getOrient(), odb::dbOrientType::R0);
  EXPECT_EQ(i1->getPlacementStatus(), odb::dbPlacementStatus::PLACED);
  EXPECT_EQ(i1->getMaster(), and2_);
  EXPECT_EQ(block_->findInst("transient_buf"), nullptr);

  std::string post_err;
  EXPECT_TRUE(ctx.store().validateConsistency(&post_err)) << post_err;
  EXPECT_EQ(ctx.store().liveInstCount(), 3u);

  const InstHandle h1 = ctx.store().findInst(i1);
  ASSERT_TRUE(ctx.store().isAlive(h1));
  EXPECT_EQ(ctx.store().geom().inst_lx[h1.index], 100);
  EXPECT_EQ(ctx.store().geom().inst_ly[h1.index], 200);
  EXPECT_EQ(ctx.store().geom().inst_orient[h1.index],
            static_cast<uint8_t>(odb::dbOrientType::R0));
  EXPECT_EQ(ctx.store().geom().inst_status[h1.index],
            static_cast<uint8_t>(odb::dbPlacementStatus::PLACED));

  // Verify strict forward begin / reverse rollback ordering across engines.
  EXPECT_EQ(log,
            (std::vector<std::string>{
                "dpl:begin:1",
                "est:begin:1",
                "est:rollback:1",
                "dpl:rollback:1",
            }));
}

TEST_F(FusionTxFixture, NestedCommitAndInnerRollbackPreserveConsistency)
{
  odb::dbInst* i1 = block_->findInst("i1");
  odb::dbInst* i2 = block_->findInst("i2");
  ASSERT_NE(i1, nullptr);
  ASSERT_NE(i2, nullptr);
  i1->setOrigin(10, 20);
  i1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  i2->setOrigin(30, 40);
  i2->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  std::vector<std::string> log;
  RecordingParticipant est_p("est", toScope(TxScope::kParasitics), &log);
  ctx.registerParticipant(&est_p);

  {
    FusionTx outer(ctx);
    i1->setOrigin(111, 222);

    // Inner transaction 1: rejected.
    {
      FusionTx inner_reject(ctx);
      i2->setOrigin(999, 999);
      i2->swapMaster(or2_);
      inner_reject.rollback();
    }
    EXPECT_EQ(i2->getLocation(), odb::Point(30, 40));
    EXPECT_EQ(i2->getMaster(), and2_);

    // Inner transaction 2: committed into outer.
    {
      FusionTx inner_accept(ctx);
      i2->setOrigin(333, 444);
      inner_accept.commit();
    }

    outer.commit();
  }

  EXPECT_EQ(ctx.txDepth(), 0u);
  EXPECT_EQ(i1->getLocation(), odb::Point(111, 222));
  EXPECT_EQ(i2->getLocation(), odb::Point(333, 444));
  EXPECT_EQ(i2->getMaster(), and2_);

  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
  EXPECT_EQ(log,
            (std::vector<std::string>{
                "est:begin:1",
                "est:begin:2",
                "est:rollback:2",
                "est:begin:2",
                "est:commit:2",
                "est:commit:1",
            }));
}

}  // namespace
}  // namespace ord::fusion
