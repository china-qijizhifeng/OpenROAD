// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <array>
#include <memory>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "db/drObj/drShape.h"
#include "db/drObj/drVia.h"
#include "dr/FlexDR.h"
#include "fixture.h"
#include "gc/FlexGC_impl.h"
#include "gtest/gtest.h"

namespace drt {

class GCUpdateFixture : public Fixture
{
 protected:
  FlexDRWorker dr{nullptr, design.get(), logger.get(), router_cfg.get()};
  FlexGCWorker incremental{design->getTech(),
                           logger.get(),
                           router_cfg.get(),
                           &dr};
  FlexGCWorker reference{design->getTech(),
                         logger.get(),
                         router_cfg.get(),
                         &dr};
  std::array<drNet*, 3> nets{};
  size_t special_rectangles_seen = 0;

  void initialize()
  {
    auto* tech = design->getTech();
    addLayer(tech, "via1", odb::dbTechLayerType::CUT);
    addLayer(tech, "m2", odb::dbTechLayerType::ROUTING);
    makeSpacingConstraint(2);
    makeSpacingConstraint(4);
    for (int i = 0; i < static_cast<int>(nets.size()); ++i) {
      auto net = std::make_unique<drNet>(
          makeNet(("n" + std::to_string(i)).c_str()), router_cfg.get());
      nets[i] = net.get();
      dr.initNet_addNet(std::move(net));
    }
    auto ndr = std::make_unique<frNonDefaultRule>();
    ndr->setSpacing(120, 0);
    ndr->setSpacing(120, 1);
    nets[0]->getFrNet()->updateNondefaultRule(ndr.get());
    tech->addNDR(std::move(ndr));
    initRegionQuery();
    for (auto* gc : {&incremental, &reference}) {
      gc->setExtBox({0, 0, 5000, 5000});
      gc->setDrcBox({0, 0, 5000, 5000});
      gc->initPA0(design.get());
      for (int i = 0; i < static_cast<int>(nets.size()); ++i) {
        auto* net = gc->getNet(nets[i]->getFrNet());
        for (int layer : {2, 4}) {
          int x = 400 + 120 * i;
          net->addPolygon({x, 400, x + 100, 500}, layer, true);
        }
        net->addRectangle({1200 + 100 * i, 400, 1250 + 100 * i, 450}, 3, true);
      }
      gc->initPA1();
    }
  }

  static auto rectKey(const odb::Rect& bounds, gcRect& rect)
  {
    return std::tuple(bounds,
                      rect.getNet()->getOwner(),
                      rect.getPin()->getId(),
                      rect.getLayerNum(),
                      rect.isFixed(),
                      rect.isTapered());
  }

  void compareQueries(int layer)
  {
    const box_t box(point_t(0, 0), point_t(5000, 5000));
    auto queries = [&](FlexGCWorker& gc) {
      auto& rq = gc.impl_->rq_;
      std::vector<std::pair<segment_t, gcSegment*>> edges;
      std::vector<rq_box_value_t<gcRect*>> rects;
      std::vector<rq_box_value_t<gcRect>> special;
      rq.queryPolygonEdge(box, layer, edges);
      rq.queryMaxRectangle(box, layer, rects);
      rq.querySpcRectangle(box, layer, special);

      using RectKey = decltype(rectKey({}, std::declval<gcRect&>()));
      std::vector<RectKey> max_rectangles, spacing_rectangles;
      for (const auto& [bounds, rect] : rects) {
        max_rectangles.push_back(rectKey(bounds, *rect));
      }
      for (auto& [bounds, rect] : special) {
        spacing_rectangles.push_back(rectKey(bounds, rect));
      }
      std::vector<std::tuple<odb::Point, odb::Point, frBlockObject*, int, bool>>
          segments;
      for (const auto& [line, edge] : edges) {
        segments.emplace_back(odb::Point(line.first.x(), line.first.y()),
                              odb::Point(line.second.x(), line.second.y()),
                              edge->getNet()->getOwner(),
                              edge->getPin()->getId(),
                              edge->isFixed());
      }
      return std::tuple(segments, max_rectangles, spacing_rectangles);
    };
    const auto expected = queries(reference);
    special_rectangles_seen += std::get<2>(expected).size();
    EXPECT_EQ(queries(incremental), expected);
  }

  static void addPatch(FlexGCWorker& worker, drNet* net, int layer, int x)
  {
    auto patch = std::make_unique<drPatchWire>();
    patch->setOrigin({x, 450});
    patch->setOffsetBox({0, -50, 240, 50});
    patch->setLayerNum(layer);
    patch->addToNet(net);
    worker.impl_->pwires_.push_back(std::move(patch));
  }

  void updateAndCompare()
  {
    incremental.updateGCWorker();
    reference.impl_->updateGCWorker(false);
    for (int layer : {2, 3, 4}) {
      SCOPED_TRACE(layer);
      compareQueries(layer);
    }
    incremental.main();
    reference.main();
    const auto& a = incremental.getMarkers();
    const auto& b = reference.getMarkers();
    ASSERT_EQ(a.size(), b.size());
    for (size_t i = 0; i < a.size(); ++i) {
      EXPECT_EQ(a[i]->getBBox(), b[i]->getBBox());
      EXPECT_EQ(a[i]->getLayerNum(), b[i]->getLayerNum());
      EXPECT_EQ(a[i]->getSrcs(), b[i]->getSrcs());
      EXPECT_EQ(a[i]->getConstraint(), b[i]->getConstraint());
      EXPECT_EQ(a[i]->getVictims(), b[i]->getVictims());
      EXPECT_EQ(a[i]->getAggressors(), b[i]->getAggressors());
      EXPECT_EQ(a[i]->hasDir(), b[i]->hasDir());
      EXPECT_EQ(a[i]->isH(), b[i]->isH());
    }
  }
};

TEST_F(GCUpdateFixture, OrderedQueriesAndMarkersMatchFullRebuild)
{
  initialize();
  auto* via_def = makeViaDef("v12", 3, {-50, -50}, {50, 50});
  std::mt19937 rng(79);
  size_t marker_count = 0;
  for (int round = 0; round < 64; ++round) {
    SCOPED_TRACE(round);
    auto* net = nets[rng() % nets.size()];
    net->clearRouteConnFigs();
    const int layer = (rng() % 2) ? 2 : 4;
    const int x = 400 + 10 * (rng() % 30);
    const int y = 400 + 10 * (rng() % 12);
    if (round % 4 == 1) {
      auto via = std::make_unique<drVia>(via_def);
      via->setOrigin({x, y});
      net->addRoute(std::move(via));
    } else if (round % 4 != 0) {
      auto route = std::make_unique<drPathSeg>();
      route->setLayerNum(layer);
      route->setPoints({x, y}, {x + 300, y});
      frSegStyle style;
      style.setWidth(100);
      style.setBeginStyle(frcTruncateEndStyle, 0);
      style.setEndStyle(frcTruncateEndStyle, 0);
      route->setStyle(style);
      if (net->getFrNet()->hasNDR()) {
        auto taper = std::make_unique<drPathSeg>(*route);
        taper->setPoints({x + 250, y}, {x + 400, y});
        taper->setTapered(true);
        net->addRoute(std::move(taper));
      }
      net->addRoute(std::move(route));
    }
    for (auto* gc : {&incremental, &reference}) {
      gc->updateDRNet(net);
      if (round % 3 == 0) {
        // A GC-generated patch may belong to another net. Its owner is
        // discovered through the patch itself during updateGCWorker().
        addPatch(*gc, nets[(round + 1) % nets.size()], layer, x);
      }
    }
    updateAndCompare();
    marker_count += incremental.getMarkers().size();
  }
  EXPECT_GT(marker_count, 0);
  EXPECT_GT(special_rectangles_seen, 0);
}

}  // namespace drt
