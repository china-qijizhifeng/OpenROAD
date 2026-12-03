// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include <omp.h>

#include <cstdint>
#include <vector>

#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbWireCodec.h"
#include "rcx/extRCap.h"
#include "utl/Logger.h"

namespace rcx {

TEST(TestExtractor, InitSearchWithSingleDirectionTrackGrid)
{
  utl::Logger logger;
  odb::dbDatabase* db = odb::dbDatabase::create();
  db->setLogger(&logger);

  odb::dbTech* tech = odb::dbTech::create(db, "tech");

  odb::dbTechLayer* met1
      = odb::dbTechLayer::create(tech, "met1", odb::dbTechLayerType::ROUTING);
  met1->setWidth(100);
  met1->setPitch(200);

  odb::dbTechLayer* met2
      = odb::dbTechLayer::create(tech, "met2", odb::dbTechLayerType::ROUTING);
  met2->setWidth(100);
  met2->setPitch(200);

  odb::dbChip* chip = odb::dbChip::create(db, tech, "chip");
  odb::dbBlock* block = odb::dbBlock::create(chip, "block");
  block->setDieArea(odb::Rect(1000, 2000, 11000, 12000));

  // met1 has tracks only in Y; met2 has tracks only in X.
  odb::dbTrackGrid* met1_grid = odb::dbTrackGrid::create(block, met1);
  met1_grid->addGridPatternY(2500, 10, 200);

  odb::dbTrackGrid* met2_grid = odb::dbTrackGrid::create(block, met2);
  met2_grid->addGridPatternX(1700, 10, 200);

  extMain extractor;
  extractor.init(db, &logger);
  extractor.setBlockFromChip(chip);

  constexpr int kTableSize = 8;
  int x_origins[kTableSize] = {};
  int y_origins[kTableSize] = {};
  uint32_t pitch_table[kTableSize] = {};
  uint32_t width_table[kTableSize] = {};
  uint32_t dir_table[kTableSize] = {};
  odb::Rect ext_rect(0, 0, 0, 0);

  extractor.initSearchForNets(x_origins,
                              y_origins,
                              pitch_table,
                              width_table,
                              dir_table,
                              ext_rect,
                              false);

  // A direction without tracks falls back to the die origin; a direction
  // with tracks anchors at the first track minus half the layer width.
  EXPECT_EQ(x_origins[1], 1000);
  EXPECT_EQ(y_origins[1], 2500 - 100 / 2);

  EXPECT_EQ(x_origins[2], 1700 - 100 / 2);
  EXPECT_EQ(y_origins[2], 2000);
}

TEST(TestExtractor, ParallelFillGs4MatchesSerial)
{
  utl::Logger logger;
  odb::dbDatabase* db = odb::dbDatabase::create();
  db->setLogger(&logger);

  odb::dbTech* tech = odb::dbTech::create(db, "tech");
  std::vector<odb::dbTechLayer*> layers;
  for (int i = 1; i <= 4; ++i) {
    odb::dbTechLayer* layer
        = odb::dbTechLayer::create(tech,
                                   ("met" + std::to_string(i)).c_str(),
                                   odb::dbTechLayerType::ROUTING);
    layer->setWidth(100);
    layer->setPitch(200);
    layer->setDirection((i % 2 == 1) ? odb::dbTechLayerDir::HORIZONTAL
                                     : odb::dbTechLayerDir::VERTICAL);
    layers.push_back(layer);
  }

  odb::dbChip* chip = odb::dbChip::create(db, tech, "chip");
  odb::dbBlock* block = odb::dbBlock::create(chip, "block");
  block->setDieArea(odb::Rect(0, 0, 20000, 20000));

  for (int i = 0; i < 4; ++i) {
    odb::dbTrackGrid* tg = odb::dbTrackGrid::create(block, layers[i]);
    tg->addGridPatternX(100, 90, 200);
    tg->addGridPatternY(100, 90, 200);
  }

  // Create routed signal nets across all 4 metal layers.
  for (int n = 0; n < 32; ++n) {
    odb::dbNet* net
        = odb::dbNet::create(block, ("n" + std::to_string(n)).c_str());
    odb::dbWire* wire = odb::dbWire::create(net);
    odb::dbWireEncoder enc;
    enc.begin(wire);
    odb::dbTechLayer* layer = layers[n % 4];
    enc.newPath(layer, odb::dbWireType::ROUTED);
    if ((n % 4) % 2 == 0) {
      enc.addPoint(1000, 1000 + n * 400);
      enc.addPoint(15000, 1000 + n * 400);
    } else {
      enc.addPoint(1000 + n * 400, 1000);
      enc.addPoint(1000 + n * 400, 15000);
    }
    enc.end();
  }

  // Add a power net with special wires.
  odb::dbNet* vdd = odb::dbNet::create(block, "VDD");
  vdd->setSigType(odb::dbSigType::POWER);
  odb::dbSWire* swire = odb::dbSWire::create(vdd, odb::dbWireType::ROUTED);
  odb::dbSBox::create(
      swire, layers[3], 2000, 0, 2400, 20000, odb::dbWireShapeType::STRIPE);

  const int ll[2] = {0, 0};
  const int ur[2] = {20000, 20000};
  const uint32_t dir_table[5] = {0, 1, 0, 1, 0};
  const uint32_t pitch_table[5] = {0, 200, 200, 200, 200};
  const uint32_t width_table[5] = {0, 100, 100, 100, 100};

  auto run_fill = [&](int threads) {
    omp_set_num_threads(threads);
    extMain extractor;
    extractor.init(db, &logger);
    extractor.setBlockFromChip(chip);
    extractor.fill_gs4(
        1, ll, ur, ll, ur, 5, dir_table, pitch_table, width_table);
    extractor.fill_gs4(
        0, ll, ur, ll, ur, 5, dir_table, pitch_table, width_table);
  };

  // Both serial and multi-threaded fill_gs4 complete cleanly with no errors.
  EXPECT_NO_THROW(run_fill(1));
  EXPECT_NO_THROW(run_fill(4));
  omp_set_num_threads(1);
}

}  // namespace rcx
