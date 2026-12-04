// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

#include "PdnTest.h"
#include "connect.h"
#include "domain.h"
#include "grid.h"
#include "grid_component.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "omp.h"
#include "shape.h"
#include "techlayer.h"
#include "via.h"

namespace pdn {
namespace {

struct ViaSummary
{
  int lower_layer = 0;
  int upper_layer = 0;
  odb::Rect area;

  bool operator==(const ViaSummary& other) const = default;
};

class TestPDNParallelVias : public PdnTest
{
 protected:
  static std::vector<ViaSummary> collectVias(const Grid& grid)
  {
    std::vector<ViaPtr> vias;
    grid.getVias(vias);
    std::vector<ViaSummary> summaries;
    summaries.reserve(vias.size());
    for (const auto& via : vias) {
      summaries.push_back({via->getLowerLayer()->getNumber(),
                           via->getUpperLayer()->getNumber(),
                           via->getArea()});
    }
    std::ranges::sort(summaries, [](const ViaSummary& a, const ViaSummary& b) {
      return std::tie(a.lower_layer, a.upper_layer, a.area)
             < std::tie(b.lower_layer, b.upper_layer, b.area);
    });
    return summaries;
  }
};

TEST_F(TestPDNParallelVias, ParallelMakeViasMatchesSerialBitExact)
{
  auto stack = makeRoutingStack(3, /*min_width=*/100);
  odb::dbTechLayer* m1 = stack.routing[0];
  odb::dbTechLayer* m2 = stack.routing[1];
  odb::dbTechLayer* m3 = stack.routing[2];

  block()->setDieArea(odb::Rect(0, 0, 100000, 100000));
  block()->setCoreArea(odb::Rect(0, 0, 100000, 100000));
  odb::dbNet* vdd = odb::dbNet::create(block(), "VDD");
  vdd->setSigType(odb::dbSigType::POWER);
  odb::dbNet* vss = odb::dbNet::create(block(), "VSS");
  vss->setSigType(odb::dbSigType::GROUND);

  VoltageDomain domain(/*pdngen=*/nullptr, block(), vdd, vss, {}, &logger_);

  // Build 160 horizontal M1 shapes and 40 vertical M3 shapes (> 128 shapes and
  // > 1024 intersection vias) plus overlapping M3 straps to test overlap
  // filtering and M2 obstructions to test obstruction filtering.
  Shape::ShapeTreeMap global_shapes;
  Shape::ObstructionTreeMap obstructions;

  std::vector<ShapePtr> m1_shapes;
  for (int i = 0; i < 160; ++i) {
    odb::dbNet* net = (i % 2 == 0) ? vdd : vss;
    const int y = 1000 + i * 500;
    auto s = std::make_shared<Shape>(m1,
                                     net,
                                     odb::Rect(0, y, 90000, y + 200),
                                     odb::dbWireShapeType::FOLLOWPIN);
    m1_shapes.push_back(s);
  }
  global_shapes[m1] = Shape::ShapeTree(m1_shapes.begin(), m1_shapes.end());

  std::vector<ShapePtr> m3_shapes;
  for (int j = 0; j < 40; ++j) {
    odb::dbNet* net = (j % 2 == 0) ? vdd : vss;
    const int x = 1000 + j * 2000;
    auto s = std::make_shared<Shape>(
        m3, net, odb::Rect(x, 0, x + 200, 90000), odb::dbWireShapeType::STRIPE);
    m3_shapes.push_back(s);
    // Add overlapping narrower & equal-width straps on every 5th column to
    // exercise overlap screening and tie-breaking.
    if (j % 5 == 0) {
      auto overlap_smaller
          = std::make_shared<Shape>(m3,
                                    net,
                                    odb::Rect(x + 20, 0, x + 180, 90000),
                                    odb::dbWireShapeType::STRIPE);
      m3_shapes.push_back(overlap_smaller);
    }
    if (j % 10 == 0) {
      auto overlap_equal
          = std::make_shared<Shape>(m3,
                                    net,
                                    odb::Rect(x, 0, x + 200, 90000),
                                    odb::dbWireShapeType::STRIPE);
      m3_shapes.push_back(overlap_equal);
    }
  }
  global_shapes[m3] = Shape::ShapeTree(m3_shapes.begin(), m3_shapes.end());

  // Intermediate M2 obstructions blocking a slice of vias.
  std::vector<ShapePtr> m2_obs;
  for (int k = 0; k < 10; ++k) {
    const int y = 5000 + k * 6000;
    m2_obs.push_back(std::make_shared<Shape>(
        m2, odb::Rect(10000, y, 50000, y + 800), Shape::kBlockObs));
  }
  obstructions[m2] = Shape::ObstructionTree(m2_obs.begin(), m2_obs.end());

  omp_set_num_threads(1);
  TestGrid serial_grid(&domain, "serial_grid", /*starts_with_power=*/true, {});
  serial_grid.addConnect(std::make_unique<Connect>(&serial_grid, m1, m3));
  serial_grid.makeVias(global_shapes, obstructions);
  const auto serial_vias = collectVias(serial_grid);

  omp_set_num_threads(4);
  TestGrid parallel_grid(
      &domain, "parallel_grid", /*starts_with_power=*/true, {});
  parallel_grid.addConnect(std::make_unique<Connect>(&parallel_grid, m1, m3));
  parallel_grid.makeVias(global_shapes, obstructions);
  const auto parallel_vias = collectVias(parallel_grid);

  EXPECT_GT(serial_vias.size(), 1000U);
  EXPECT_EQ(serial_vias, parallel_vias);
}

}  // namespace
}  // namespace pdn
