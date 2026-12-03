// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <string>
#include <tuple>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "fin/Finale.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/dbWireCodec.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace fin {
namespace {

using odb::dbBlock;
using odb::dbBox;
using odb::dbChip;
using odb::dbDatabase;
using odb::dbFill;
using odb::dbInst;
using odb::dbLib;
using odb::dbMaster;
using odb::dbMPin;
using odb::dbMTerm;
using odb::dbNet;
using odb::dbObstruction;
using odb::dbTech;
using odb::dbTechLayer;
using odb::dbTechLayerDir;
using odb::dbTechLayerType;
using odb::dbWire;
using odb::dbWireEncoder;
using odb::dbWireType;
using odb::Rect;

struct FillRecord
{
  int layer_num;
  int x_lo;
  int y_lo;
  int x_hi;
  int y_hi;
  uint32_t mask;
  bool needs_opc;

  auto operator<=>(const FillRecord&) const = default;
};

struct TestChip
{
  dbDatabase* db{nullptr};
  dbTech* tech{nullptr};
  dbBlock* block{nullptr};
  std::vector<dbTechLayer*> layers;
  std::vector<std::vector<Rect>> non_fills;

  ~TestChip()
  {
    if (db != nullptr) {
      dbDatabase::destroy(db);
    }
  }
};

TestChip buildConcaveMultiLayerChip()
{
  TestChip chip;
  chip.db = dbDatabase::create();
  chip.db->setDbuPerMicron(1000);
  chip.tech = dbTech::create(chip.db, "test_tech");

  const char* names[4] = {"M1", "M2", "M3", "M4"};
  const dbTechLayerDir dirs[4] = {dbTechLayerDir::HORIZONTAL,
                                  dbTechLayerDir::VERTICAL,
                                  dbTechLayerDir::HORIZONTAL,
                                  dbTechLayerDir::VERTICAL};
  for (int i = 0; i < 4; ++i) {
    dbTechLayer* layer
        = dbTechLayer::create(chip.tech, names[i], dbTechLayerType::ROUTING);
    layer->setDirection(dirs[i]);
    layer->setWidth(200);
    layer->setSpacing(200);
    layer->setPitch(400);
    chip.layers.push_back(layer);
  }
  chip.non_fills.resize(4);

  dbLib* lib = dbLib::create(chip.db, "test_lib", chip.tech, ',');
  dbMaster* master = dbMaster::create(lib, "CELL1");
  master->setWidth(2000);
  master->setHeight(2000);
  dbMTerm* mterm = dbMTerm::create(master, "A", odb::dbIoType::INPUT);
  dbMPin* mpin = dbMPin::create(mterm);
  dbBox::create(mpin, chip.layers[0], 200, 200, 1800, 1800);
  master->setFrozen();

  dbChip* db_chip = dbChip::create(chip.db, chip.tech);
  chip.block = dbBlock::create(db_chip, "top");
  chip.block->setDefUnits(1000);
  chip.block->setDieArea(Rect(0, 0, 40000, 40000));

  // Add instances on M1 creating a grid of holes.
  for (int ix = 0; ix < 4; ++ix) {
    for (int iy = 0; iy < 4; ++iy) {
      const std::string name
          = "u_" + std::to_string(ix) + "_" + std::to_string(iy);
      dbInst* inst = dbInst::create(chip.block, master, name.c_str());
      const int ox = 4000 + ix * 9000;
      const int oy = 4000 + iy * 9000;
      inst->setOrigin(ox, oy);
      inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
      chip.non_fills[0].emplace_back(ox + 200, oy + 200, ox + 1800, oy + 1800);
    }
  }

  // Add fill obstructions forming L-shapes, U-shapes, and interior holes on
  // M2, M3, M4.
  auto add_obs = [&](int layer_idx, int x1, int y1, int x2, int y2) {
    dbObstruction* obs = dbObstruction::create(
        chip.block, chip.layers[layer_idx], x1, y1, x2, y2);
    obs->setFillObstruction();
    chip.non_fills[layer_idx].emplace_back(x1, y1, x2, y2);
  };

  // M2: L-shaped notch + interior islands
  add_obs(1, 0, 0, 15000, 15000);
  add_obs(1, 22000, 12000, 26000, 26000);
  add_obs(1, 10000, 28000, 30000, 32000);

  // M3: U-shaped channel + staircase notches
  add_obs(2, 12000, 10000, 28000, 24000);
  add_obs(2, 0, 26000, 8000, 40000);
  add_obs(2, 32000, 0, 40000, 14000);

  // M4: routed wire segments creating concave polygons
  dbNet* net = dbNet::create(chip.block, "n0");
  dbWire* wire = dbWire::create(net);
  dbWireEncoder enc;
  enc.begin(wire);
  enc.newPath(chip.layers[3], dbWireType::ROUTED);
  enc.addPoint(10000, 5000);
  enc.addPoint(10000, 35000);
  enc.newPath(chip.layers[3], dbWireType::ROUTED);
  enc.addPoint(25000, 8000);
  enc.addPoint(25000, 32000);
  enc.end();
  // Wire width is 200, half-width 100.
  chip.non_fills[3].emplace_back(9900, 4900, 10100, 35100);
  chip.non_fills[3].emplace_back(24900, 7900, 25100, 32100);

  return chip;
}

std::string writeRulesFile(const std::string& filename)
{
  const std::filesystem::path dir = ::testing::TempDir();
  const std::filesystem::path path = dir / filename;
  std::ofstream out(path);
  out << R"({
    "layers": {
      "M1": {
        "name": "M1",
        "space_to_outline": 1.0,
        "non-opc": {
          "datatype": [0, 1],
          "width": [2.0, 1.0],
          "height": [2.0, 1.0],
          "space_to_fill": 0.4,
          "space_to_non_fill": 1.0
        },
        "opc": {
          "halo": 1.0,
          "width": [0.8],
          "height": [0.4],
          "space_to_fill": 0.3,
          "space_to_non_fill": 0.5,
          "space_line_end": 0.5
        }
      },
      "M2_M3": {
        "names": ["M2", "M3"],
        "space_to_outline": 1.0,
        "non-opc": {
          "datatype": [0],
          "width": [3.0, 1.5, 0.8],
          "height": [2.0, 1.0, 0.6],
          "space_to_fill": 0.5,
          "space_to_non_fill": 1.0
        }
      },
      "M4": {
        "name": "M4",
        "space_to_outline": 1.0,
        "non-opc": {
          "datatype": [0, 1, 2],
          "width": [2.5, 1.2],
          "height": [2.5, 1.2],
          "space_to_fill": 0.4,
          "space_to_non_fill": 1.0
        }
      }
    }
  })";
  out.close();
  return path.string();
}

std::vector<FillRecord> collectFills(dbBlock* block)
{
  std::vector<FillRecord> fills;
  for (dbFill* fill : block->getFills()) {
    Rect r;
    fill->getRect(r);
    fills.push_back({fill->getTechLayer()->getNumber(),
                     r.xMin(),
                     r.yMin(),
                     r.xMax(),
                     r.yMax(),
                     fill->maskNumber(),
                     fill->needsOPC()});
  }
  return fills;
}

TEST(TestDensityFill, DeterminismAcrossThreadCounts)
{
  const std::string rules = writeRulesFile("fin_determinism_rules.json");
  const Rect fill_area(0, 0, 40000, 40000);

  auto run_with_threads = [&](int threads) {
#ifdef _OPENMP
    omp_set_num_threads(threads);
#else
    (void) threads;
#endif
    TestChip chip = buildConcaveMultiLayerChip();
    utl::Logger logger;
    Finale finale(chip.db, &logger);
    finale.densityFill(rules.c_str(), fill_area);
    return collectFills(chip.block);
  };

  const std::vector<FillRecord> fills_1t = run_with_threads(1);
  const std::vector<FillRecord> fills_4t = run_with_threads(4);

  EXPECT_GT(fills_1t.size(), 100U);
  EXPECT_EQ(fills_1t, fills_4t);

  // Verify OPC fills and multi-mask fills were generated.
  bool saw_opc = false;
  bool saw_multi_mask = false;
  for (const FillRecord& f : fills_1t) {
    if (f.needs_opc) {
      saw_opc = true;
    }
    if (f.mask > 1) {
      saw_multi_mask = true;
    }
  }
  EXPECT_TRUE(saw_opc);
  EXPECT_TRUE(saw_multi_mask);
}

TEST(TestDensityFill, SpacingAndBoundsCompliance)
{
  const std::string rules = writeRulesFile("fin_spacing_rules.json");
  const Rect fill_area(2000, 2000, 38000, 38000);

  TestChip chip = buildConcaveMultiLayerChip();
  utl::Logger logger;
  Finale finale(chip.db, &logger);
  finale.densityFill(rules.c_str(), fill_area);

  const std::vector<FillRecord> fills = collectFills(chip.block);
  ASSERT_GT(fills.size(), 50U);

  // Group fills by layer index (0..3).
  std::vector<std::vector<FillRecord>> by_layer(4);
  for (const FillRecord& f : fills) {
    EXPECT_GE(f.x_lo, fill_area.xMin());
    EXPECT_GE(f.y_lo, fill_area.yMin());
    EXPECT_LE(f.x_hi, fill_area.xMax());
    EXPECT_LE(f.y_hi, fill_area.yMax());
    EXPECT_GT(f.x_hi, f.x_lo);
    EXPECT_GT(f.y_hi, f.y_lo);

    int layer_idx = -1;
    for (int i = 0; i < 4; ++i) {
      if (chip.layers[i]->getNumber() == f.layer_num) {
        layer_idx = i;
        break;
      }
    }
    ASSERT_GE(layer_idx, 0);
    by_layer[layer_idx].push_back(f);
  }

  // Every layer should receive fills.
  for (int i = 0; i < 4; ++i) {
    EXPECT_GT(by_layer[i].size(), 0U) << "Layer " << i << " got no fills";
  }

  // Check spacing to non-fill shapes on every layer.
  for (int i = 0; i < 4; ++i) {
    for (const FillRecord& f : by_layer[i]) {
      const int min_space = (i == 0 && f.needs_opc) ? 500 : 1000;
      for (const Rect& nf : chip.non_fills[i]) {
        const bool sep_x = (f.x_hi + min_space <= nf.xMin())
                           || (nf.xMax() + min_space <= f.x_lo);
        const bool sep_y = (f.y_hi + min_space <= nf.yMin())
                           || (nf.yMax() + min_space <= f.y_lo);
        EXPECT_TRUE(sep_x || sep_y)
            << "Fill violates space_to_non_fill on layer " << i;
      }
    }
  }

  // Check fill-to-fill spacing on every layer.
  const int min_fill_space[4] = {300, 500, 500, 400};
  for (int i = 0; i < 4; ++i) {
    const auto& lf = by_layer[i];
    for (size_t a = 0; a < lf.size(); ++a) {
      for (size_t b = a + 1; b < lf.size(); ++b) {
        const int sp = min_fill_space[i];
        const bool sep_x = (lf[a].x_hi + sp <= lf[b].x_lo)
                           || (lf[b].x_hi + sp <= lf[a].x_lo);
        const bool sep_y = (lf[a].y_hi + sp <= lf[b].y_lo)
                           || (lf[b].y_hi + sp <= lf[a].y_lo);
        EXPECT_TRUE(sep_x || sep_y)
            << "Fill-to-fill spacing violation on layer " << i;
      }
    }
  }
}

}  // namespace
}  // namespace fin
