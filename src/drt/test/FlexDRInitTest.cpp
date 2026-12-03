// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "db/obj/frBPin.h"
#include "db/obj/frBTerm.h"
#include "db/obj/frGCellPattern.h"
#include "db/obj/frInst.h"
#include "db/obj/frNet.h"
#include "db/obj/frShape.h"
#include "db/obj/frVia.h"
#include "dr/FlexDR.h"
#include "fixture.h"
#include "gtest/gtest.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"

namespace drt {
namespace {

class FlexDRInitTest : public Fixture
{
 protected:
  FlexDRInitTest()
  {
    addLayer(design->getTech(), "v1", odb::dbTechLayerType::CUT);
    addLayer(design->getTech(),
             "m2",
             odb::dbTechLayerType::ROUTING,
             odb::dbTechLayerDir::VERTICAL);

    std::vector<frGCellPattern> gcell_patterns;
    gcell_patterns.emplace_back(false, 0, 1000, 10);
    gcell_patterns.emplace_back(true, 0, 1000, 10);
    design->getTopBlock()->setGCellPatterns(gcell_patterns);
    router_cfg->MAX_THREADS = 4;
    router_cfg->VERBOSE = 0;
  }

  frBTerm* addBTerm(frNet* net,
                    const std::string& name,
                    const odb::Rect& rect,
                    const frLayerNum layer)
  {
    auto bterm = std::make_unique<frBTerm>(name);
    bterm->addToNet(net);
    auto bpin = std::make_unique<frBPin>();
    auto pin_rect = std::make_unique<frRect>();
    pin_rect->setBBox(rect);
    pin_rect->setLayerNum(layer);
    pin_rect->addToPin(bpin.get());
    bpin->addPinFig(std::move(pin_rect));
    bterm->addPin(std::move(bpin));
    frBTerm* ptr = bterm.get();
    design->getTopBlock()->addTerm(std::move(bterm));
    net->addBTerm(ptr);
    return ptr;
  }
};

TEST_F(FlexDRInitTest, ViaConnectionMatchesSerialForLargeAndSmallNets)
{
  auto* via_def = makeViaDef("via12", 3, {-50, -50}, {50, 50});

  // Large net (> 16 terms) exercises the per-net RTree path, including
  // order-sensitive overlapping layer2/layer1 terms and BTerms.
  auto [macro, db_macro] = makeMacro("big_macro", 0, 0, 20000, 20000);
  // 18 spaced pins on layer 2 (bottom of via12).
  for (int i = 0; i < 18; ++i) {
    const frCoord x = 500 + i * 500;
    makeMacroPin(macro, "p" + std::to_string(i), x - 40, 460, x + 40, 540, 2);
  }
  // Order-sensitive pair A: top-layer pin appears BEFORE bottom-layer pin
  // -> original loop sets topConnected first, then bottomConnected.
  makeMacroPin(macro, "ovA_top", 1000 - 40, 2000 - 40, 1000 + 40, 2000 + 40, 4);
  makeMacroPin(macro, "ovA_bot", 1000 - 40, 2000 - 40, 1000 + 40, 2000 + 40, 2);
  // Order-sensitive pair B: bottom-layer pin appears BEFORE top-layer pin
  // -> original loop sets bottomConnected and returns before checking top.
  makeMacroPin(macro, "ovB_bot", 2000 - 40, 2000 - 40, 2000 + 40, 2000 + 40, 2);
  makeMacroPin(macro, "ovB_top", 2000 - 40, 2000 - 40, 2000 + 40, 2000 + 40, 4);

  frInst* inst = makeInst("u_big", macro, db_macro);
  frNet* large_net = makeNet("large_net");
  large_net->setHasInitialRouting(true);
  for (const auto& inst_term : inst->getInstTerms()) {
    inst_term->addToNet(large_net);
    large_net->addInstTerm(inst_term.get());
  }
  addBTerm(large_net,
           "io_top",
           odb::Rect(3000 - 40, 2000 - 40, 3000 + 40, 2000 + 40),
           4);
  addBTerm(large_net,
           "io_bot",
           odb::Rect(4000 - 40, 2000 - 40, 4000 + 40, 2000 + 40),
           2);

  frVia* via_p0 = makeVia(via_def, large_net, {500, 500});
  frVia* via_p17 = makeVia(via_def, large_net, {500 + 17 * 500, 500});
  frVia* via_miss = makeVia(via_def, large_net, {500, 3500});
  frVia* via_ov_a = makeVia(via_def, large_net, {1000, 2000});
  frVia* via_ov_b = makeVia(via_def, large_net, {2000, 2000});
  frVia* via_io_top = makeVia(via_def, large_net, {3000, 2000});
  frVia* via_io_bot = makeVia(via_def, large_net, {4000, 2000});

  // Small net (<= 16 terms) exercises the direct scan path.
  frNet* small_net = makeNet("small_net");
  small_net->setHasInitialRouting(true);
  addBTerm(small_net,
           "s_top",
           odb::Rect(5000 - 40, 2000 - 40, 5000 + 40, 2000 + 40),
           4);
  addBTerm(small_net,
           "s_bot",
           odb::Rect(5000 - 40, 2000 - 40, 5000 + 40, 2000 + 40),
           2);
  frVia* via_small_both = makeVia(via_def, small_net, {5000, 2000});
  frVia* via_small_miss = makeVia(via_def, small_net, {6000, 2000});

  // Net without initial routing should not be marked.
  frNet* unrouted_net = makeNet("unrouted_net");
  unrouted_net->setHasInitialRouting(false);
  addBTerm(unrouted_net,
           "u_bot",
           odb::Rect(7000 - 40, 2000 - 40, 7000 + 40, 2000 + 40),
           2);
  frVia* via_unrouted = makeVia(via_def, unrouted_net, {7000, 2000});

  FlexDR dr(nullptr, design.get(), logger.get(), nullptr, router_cfg.get());
  dr.init();

  EXPECT_TRUE(via_p0->isBottomConnected());
  EXPECT_FALSE(via_p0->isTopConnected());
  EXPECT_TRUE(via_p17->isBottomConnected());
  EXPECT_FALSE(via_p17->isTopConnected());
  EXPECT_FALSE(via_miss->isBottomConnected());
  EXPECT_FALSE(via_miss->isTopConnected());

  // Visit-order-exact checks on overlapping pins.
  EXPECT_TRUE(via_ov_a->isBottomConnected());
  EXPECT_TRUE(via_ov_a->isTopConnected());
  EXPECT_TRUE(via_ov_b->isBottomConnected());
  EXPECT_FALSE(via_ov_b->isTopConnected());

  EXPECT_FALSE(via_io_top->isBottomConnected());
  EXPECT_TRUE(via_io_top->isTopConnected());
  EXPECT_TRUE(via_io_bot->isBottomConnected());
  EXPECT_FALSE(via_io_bot->isTopConnected());

  EXPECT_TRUE(via_small_both->isBottomConnected());
  EXPECT_TRUE(via_small_both->isTopConnected());
  EXPECT_FALSE(via_small_miss->isBottomConnected());
  EXPECT_FALSE(via_small_miss->isTopConnected());

  EXPECT_FALSE(via_unrouted->isBottomConnected());
  EXPECT_FALSE(via_unrouted->isTopConnected());
}

TEST_F(FlexDRInitTest, SkipRedundantInitDRObjWhenAlreadyInitialized)
{
  auto* via_def = makeViaDef("via12", 3, {-50, -50}, {50, 50});
  frNet* net = makeNet("sig");
  net->setHasInitialRouting(true);
  addBTerm(net, "p0", odb::Rect(960, 960, 1040, 1040), 2);
  addBTerm(net, "p1", odb::Rect(1960, 960, 2040, 1040), 2);
  frVia* via0 = makeVia(via_def, net, {1000, 1000});

  // Pre-initialize DRObj as TA kLeftByBonnRoute does before FlexDR.
  design->getRegionQuery()->initDRObj();
  // Add a second via after initDRObj() without updating RQ so we can prove
  // FlexDR::init() genuinely skips a redundant initDRObj() rebuild.
  frVia* via1 = makeVia(via_def, net, {2000, 1000});

  FlexDR dr(nullptr, design.get(), logger.get(), nullptr, router_cfg.get());
  dr.setDRObjInitialized(true);
  dr.init();

  EXPECT_TRUE(via0->isBottomConnected());
  EXPECT_TRUE(via1->isBottomConnected());
  frRegionQuery::Objects<frBlockObject> hits;
  design->getRegionQuery()->queryDRObj(
      odb::Rect(900, 900, 2100, 1100), 3, hits);
  ASSERT_EQ(hits.size(), 1);
  EXPECT_EQ(hits[0].second, via0);
}

}  // namespace
}  // namespace drt
