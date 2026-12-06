// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <cstdint>
#include <vector>

#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbDeltaBus.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace odb {
namespace {

class RecordingSubscriber : public IDeltaSubscriber
{
 public:
  explicit RecordingSubscriber(const uint32_t mask) : mask_(mask) {}

  uint32_t interestMask() const override { return mask_; }
  void onDeltaFlush(const ChangeSet& delta) override
  {
    received_.push_back(delta);
  }

  const std::vector<ChangeSet>& received() const { return received_; }

 private:
  uint32_t mask_;
  std::vector<ChangeSet> received_;
};

class DeltaBusFixture : public SimpleDbFixture
{
 protected:
  DeltaBusFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");
    and2_ = lib_->findMaster("and2");
    or2_ = lib_->findMaster("or2");
  }

  dbBlock* block_ = nullptr;
  dbLib* lib_ = nullptr;
  dbMaster* and2_ = nullptr;
  dbMaster* or2_ = nullptr;
};

TEST_F(DeltaBusFixture, CapturesCanonicalSortedIdsAndBBoxes)
{
  dbDeltaBus bus(block_);
  RecordingSubscriber all_sub(toMask(DeltaMask::kAll));
  RecordingSubscriber route_sub(toMask(DeltaMask::kGlobalRoute));
  bus.addSubscriber(&all_sub);
  bus.addSubscriber(&route_sub);

  // Create objects in reverse/mixed order and mutate repeatedly to verify
  // canonical ascending deduplicated IDs.
  dbNet* n1 = dbNet::create(block_, "n1");
  dbNet* n2 = dbNet::create(block_, "n2");
  dbInst* i1 = dbInst::create(block_, and2_, "i1");
  dbInst* i2 = dbInst::create(block_, and2_, "i2");

  i2->findITerm("a")->connect(n2);
  i1->findITerm("a")->connect(n1);
  i2->setOrigin(200, 300);
  i2->setPlacementStatus(dbPlacementStatus::PLACED);
  i1->setOrigin(100, 150);
  i1->setPlacementStatus(dbPlacementStatus::PLACED);

  EXPECT_TRUE(bus.hasPending());
  const ChangeSet c1 = bus.flush();
  EXPECT_EQ(c1.from_epoch, 0u);
  EXPECT_EQ(c1.to_epoch, 1u);
  EXPECT_TRUE(hasDelta(c1.mask, DeltaMask::kConnectivity));
  EXPECT_TRUE(hasDelta(c1.mask, DeltaMask::kPlacement));
  EXPECT_TRUE(
      std::is_sorted(c1.dirty_inst_ids.begin(), c1.dirty_inst_ids.end()));
  EXPECT_TRUE(std::is_sorted(c1.dirty_net_ids.begin(), c1.dirty_net_ids.end()));
  EXPECT_EQ(c1.dirty_inst_ids,
            (std::vector<uint32_t>{i1->getId(), i2->getId()}));
  EXPECT_EQ(c1.dirty_net_ids,
            (std::vector<uint32_t>{n1->getId(), n2->getId()}));
  EXPECT_EQ(c1.created_inst_ids,
            (std::vector<uint32_t>{i1->getId(), i2->getId()}));
  EXPECT_EQ(c1.created_net_ids,
            (std::vector<uint32_t>{n1->getId(), n2->getId()}));

  // Route subscriber was filtered out by interestMask.
  EXPECT_EQ(all_sub.received().size(), 1u);
  EXPECT_TRUE(route_sub.received().empty());

  // Empty flush must not advance epoch or notify subscribers.
  const ChangeSet empty = bus.flush();
  EXPECT_TRUE(empty.empty());
  EXPECT_EQ(bus.epoch(), 1u);
  EXPECT_EQ(all_sub.received().size(), 1u);

  // Move i1 and capture both pre-move and post-move bboxes.
  const Rect pre_bbox = i1->getBBox()->getBox();
  i1->setOrigin(500, 600);
  const Rect post_bbox = i1->getBBox()->getBox();
  const ChangeSet c2 = bus.flush();
  EXPECT_EQ(c2.from_epoch, 1u);
  EXPECT_EQ(c2.to_epoch, 2u);
  EXPECT_TRUE(hasDelta(c2.mask, DeltaMask::kPlacement));
  EXPECT_EQ(c2.dirty_inst_ids, (std::vector<uint32_t>{i1->getId()}));
  EXPECT_EQ(c2.dirty_net_ids, (std::vector<uint32_t>{n1->getId()}));
  EXPECT_GE(c2.dirty_bboxes.size(), 2u);
  EXPECT_NE(std::find(c2.dirty_bboxes.begin(), c2.dirty_bboxes.end(), pre_bbox),
            c2.dirty_bboxes.end());
  EXPECT_NE(
      std::find(c2.dirty_bboxes.begin(), c2.dirty_bboxes.end(), post_bbox),
      c2.dirty_bboxes.end());
}

TEST_F(DeltaBusFixture, TracksMasterSwapAndExplicitEngineMarks)
{
  dbDeltaBus bus(block_);
  RecordingSubscriber gr_sub(toMask(DeltaMask::kGlobalRoute));
  bus.addSubscriber(&gr_sub);

  dbNet* n1 = dbNet::create(block_, "n1");
  dbInst* i1 = dbInst::create(block_, and2_, "i1");
  i1->findITerm("a")->connect(n1);
  i1->setOrigin(100, 100);
  i1->setPlacementStatus(dbPlacementStatus::PLACED);
  (void) bus.flush();

  i1->swapMaster(or2_);
  const ChangeSet swap_delta = bus.flush();
  EXPECT_TRUE(hasDelta(swap_delta.mask, DeltaMask::kMasterSwap));
  EXPECT_EQ(swap_delta.dirty_inst_ids, (std::vector<uint32_t>{i1->getId()}));
  EXPECT_EQ(swap_delta.dirty_net_ids, (std::vector<uint32_t>{n1->getId()}));

  bus.markGlobalRouteDirty(n1);
  const ChangeSet gr_delta = bus.flush();
  EXPECT_TRUE(hasDelta(gr_delta.mask, DeltaMask::kGlobalRoute));
  EXPECT_EQ(gr_sub.received().size(), 1u);
  EXPECT_EQ(gr_sub.received()[0].dirty_net_ids,
            (std::vector<uint32_t>{n1->getId()}));
}

TEST_F(DeltaBusFixture, NestedTxCaptureTracksAcrossMidTxFlush)
{
  dbDeltaBus bus(block_);
  dbNet* n1 = dbNet::create(block_, "n1");
  dbInst* i1 = dbInst::create(block_, and2_, "i1");
  dbInst* i2 = dbInst::create(block_, and2_, "i2");
  i1->findITerm("a")->connect(n1);
  (void) bus.flush();

  bus.pushTxCapture();
  i1->setOrigin(10, 20);
  (void) bus.flush();  // Mid-transaction flush.

  bus.pushTxCapture();
  i2->setOrigin(30, 40);
  bus.commitTxCapture();  // Merge inner into outer.

  const dbDeltaBus::TxCapture outer = bus.popTxCapture();
  EXPECT_TRUE(hasDelta(outer.mask, DeltaMask::kPlacement));
  EXPECT_EQ(outer.inst_ids, (std::vector<uint32_t>{i1->getId(), i2->getId()}));
  EXPECT_EQ(outer.net_ids, (std::vector<uint32_t>{n1->getId()}));
}

}  // namespace
}  // namespace odb
