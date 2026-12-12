// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cstdint>
#include <list>
#include <memory>
#include <utility>
#include <vector>

#include "br/BrIoPinArea.h"
#include "br/BrIoPinRepair.h"
#include "db/obj/frBPin.h"
#include "db/obj/frBTerm.h"
#include "db/obj/frBlock.h"
#include "db/obj/frBoundary.h"
#include "db/obj/frMarker.h"
#include "db/obj/frNet.h"
#include "db/obj/frShape.h"
#include "db/tech/frConstraint.h"
#include "db/tech/frLayer.h"
#include "fixture.h"
#include "gc/FlexGC.h"
#include "gtest/gtest.h"

namespace drt {
namespace {

class IoPinRepairTest : public Fixture
{
 protected:
  void SetUp() override
  {
    frBoundary boundary;
    boundary.setPoints({{0, 0}, {5000, 0}, {5000, 5000}, {0, 5000}});
    design->getTopBlock()->setBoundaries({boundary});
    auto area = std::make_unique<frAreaConstraint>(20000);
    design->getTech()->getLayer(2)->setAreaConstraint(area.get());
    design->getTech()->addUConstraint(std::move(area));
    makeSpacingConstraint(2);
  }

  void pin(frNet* net, const odb::Rect& box)
  {
    auto term = std::make_unique<frBTerm>("io");
    term->addToNet(net);
    auto port = std::make_unique<frBPin>();
    auto shape = std::make_unique<frRect>();
    shape->setLayerNum(2);
    shape->setBBox(box);
    port->addPinFig(std::move(shape));
    term->addPin(std::move(port));
    net->addBTerm(term.get());
    design->getTopBlock()->addTerm(std::move(term));
  }

  std::list<std::unique_ptr<frMarker>> checkGeometry()
  {
    FlexGCWorker checker(design->getTech(), logger.get(), router_cfg.get());
    const odb::Rect box(0, 0, 5000, 5000);
    checker.setDrcBox(box);
    checker.setExtBox(box);
    checker.init(design.get());
    checker.main();
    std::list<std::unique_ptr<frMarker>> markers;
    for (const auto& marker : checker.getMarkers()) {
      markers.push_back(std::make_unique<frMarker>(*marker));
    }
    return markers;
  }

  int64_t area(const frNet* net)
  {
    std::vector<br::Box> boxes;
    for (const auto& shape : net->getShapes()) {
      const odb::Rect b = shape->getBBox();
      boxes.push_back({b.xMin(), b.yMin(), b.xMax(), b.yMax()});
    }
    for (const auto& patch : net->getPatchWires()) {
      const odb::Rect b = patch->getBBox();
      boxes.push_back({b.xMin(), b.yMin(), b.xMax(), b.yMax()});
    }
    return br::unionArea(boxes);
  }
};

TEST_F(IoPinRepairTest, NativeAreaPatchFitsAsymmetricGap)
{
  frNet* net = makeNet("internal");
  net->setHasInitialRouting(true);
  makePathsegExt(net, 2, {1000, 1000}, {1010, 1000});
  // After 100 spacing, only [930,1130] is free. Neither a centered
  // extension nor a one-sided extension fits.
  makePathsegExt(makeNet("left"), 2, {400, 1000}, {780, 1000});
  makePathsegExt(makeNet("right"), 2, {1280, 1000}, {1700, 1000});
  initRegionQuery();
  const auto before = checkGeometry();
  ASSERT_EQ(before.size(), 1);
  ASSERT_EQ(
      br::repairMarkers(design.get(), logger.get(), router_cfg.get(), before),
      1);
  ASSERT_EQ(net->getPatchWires().size(), 1);
  EXPECT_EQ(net->getPatchWires().front()->getBBox(),
            odb::Rect(930, 950, 1130, 1050));
  EXPECT_TRUE(checkGeometry().empty());
}

TEST_F(IoPinRepairTest, NativeAreaPatchRollsBackWhenSurrounded)
{
  frNet* net = makeNet("internal");
  net->setHasInitialRouting(true);
  makePathsegExt(net, 2, {1000, 1000}, {1010, 1000});
  makePathsegExt(makeNet("left"), 2, {400, 1000}, {790, 1000});
  makePathsegExt(makeNet("right"), 2, {1210, 1000}, {1700, 1000});
  makePathsegExt(makeNet("top"), 2, {930, 1210}, {1070, 1210});
  makePathsegExt(makeNet("bottom"), 2, {930, 790}, {1070, 790});
  initRegionQuery();
  const auto before = checkGeometry();
  ASSERT_EQ(before.size(), 1);
  EXPECT_EQ(
      br::repairMarkers(design.get(), logger.get(), router_cfg.get(), before),
      0);
  EXPECT_TRUE(net->getPatchWires().empty());
  const auto after = checkGeometry();
  ASSERT_EQ(after.size(), 1);
  EXPECT_EQ(before.front()->getBBox(), after.front()->getBBox());
  EXPECT_EQ(before.front()->getConstraint(), after.front()->getConstraint());
}

TEST_F(IoPinRepairTest, PreservesRoutedWiresAndIsIdempotent)
{
  frNet* io = makeNet("io");
  pin(io, odb::Rect(0, 950, 100, 1050));
  makePathsegExt(io, 2, {50, 1000}, {60, 1000});
  frNet* internal = makeNet("internal");
  makePathsegExt(internal, 2, {2000, 2000}, {3000, 2000});
  const odb::Rect io_before = io->getShapes().front()->getBBox();
  const odb::Rect internal_before = internal->getShapes().front()->getBBox();
  initRegionQuery();
  br::repairIoPinArea(design.get(), logger.get(), router_cfg.get());
  ASSERT_EQ(io->getPatchWires().size(), 1);
  EXPECT_GE(area(io), 20000);
  EXPECT_EQ(io->getShapes().front()->getBBox(), io_before);
  EXPECT_EQ(internal->getShapes().front()->getBBox(), internal_before);
  EXPECT_TRUE(internal->getPatchWires().empty());
  br::repairIoPinArea(design.get(), logger.get(), router_cfg.get());
  EXPECT_EQ(io->getPatchWires().size(), 1);
}

TEST_F(IoPinRepairTest, DoesNotJoinSeparateComponentsThroughPinPurpose)
{
  frNet* io = makeNet("io");
  pin(io, odb::Rect(0, 700, 100, 1300));
  makePathsegExt(io, 2, {50, 800}, {60, 800});
  makePathsegExt(io, 2, {50, 1200}, {60, 1200});
  initRegionQuery();
  br::repairIoPinArea(design.get(), logger.get(), router_cfg.get());
  ASSERT_EQ(io->getPatchWires().size(), 2);
  EXPECT_GE(area(io), 40000);
}

TEST_F(IoPinRepairTest, RejectsExtensionTowardDifferentNet)
{
  frNet* io = makeNet("io");
  pin(io, odb::Rect(0, 950, 100, 1050));
  makePathsegExt(io, 2, {50, 1000}, {60, 1000});
  frNet* blocker = makeNet("blocker");
  makePathsegExt(blocker, 2, {300, 1000}, {400, 1000});
  initRegionQuery();
  br::repairIoPinArea(design.get(), logger.get(), router_cfg.get());
  EXPECT_TRUE(io->getPatchWires().empty());
  EXPECT_TRUE(blocker->getPatchWires().empty());
  EXPECT_LT(area(io), 20000);
}

TEST_F(IoPinRepairTest, SplitsExtensionBetweenNearbyNets)
{
  frNet* io = makeNet("io");
  pin(io, odb::Rect(900, 950, 1100, 1050));
  makePathsegExt(io, 2, {1000, 1000}, {1010, 1000});
  frNet* left = makeNet("left");
  frNet* right = makeNet("right");
  makePathsegExt(left, 2, {700, 1000}, {720, 1000});
  makePathsegExt(right, 2, {1280, 1000}, {1300, 1000});
  initRegionQuery();
  br::repairIoPinArea(design.get(), logger.get(), router_cfg.get());
  ASSERT_EQ(io->getPatchWires().size(), 1);
  EXPECT_GE(area(io), 20000);
  EXPECT_TRUE(left->getPatchWires().empty());
  EXPECT_TRUE(right->getPatchWires().empty());
  const odb::Rect patch = io->getPatchWires().front()->getBBox();
  EXPECT_LT(patch.xMin(), 950);
  EXPECT_GT(patch.xMax(), 1060);
}

}  // namespace
}  // namespace drt
