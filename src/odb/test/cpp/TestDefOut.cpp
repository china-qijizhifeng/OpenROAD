// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/dbWireCodec.h"
#include "odb/defout.h"
#include "odb/gdsin.h"
#include "odb/gdsout.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace odb {
namespace {

struct TestBlockEnv
{
  dbDatabase* db{nullptr};
  dbTech* tech{nullptr};
  dbBlock* block{nullptr};

  ~TestBlockEnv()
  {
    if (db != nullptr) {
      dbDatabase::destroy(db);
    }
  }
};

TestBlockEnv buildLargeBlock(int num_items)
{
  TestBlockEnv env;
  env.db = dbDatabase::create();
  env.db->setDbuPerMicron(1000);
  env.tech = dbTech::create(env.db, "test_tech");

  dbTechLayer* m1
      = dbTechLayer::create(env.tech, "M1", dbTechLayerType::ROUTING);
  m1->setDirection(dbTechLayerDir::HORIZONTAL);
  m1->setWidth(100);
  m1->setSpacing(100);
  m1->setPitch(200);

  dbTechLayer* v1 = dbTechLayer::create(env.tech, "V1", dbTechLayerType::CUT);
  dbTechLayer* m2
      = dbTechLayer::create(env.tech, "M2", dbTechLayerType::ROUTING);
  m2->setDirection(dbTechLayerDir::VERTICAL);
  m2->setWidth(100);
  m2->setSpacing(100);
  m2->setPitch(200);

  dbTechVia* via1 = dbTechVia::create(env.tech, "VIA1");
  dbBox::create(via1, m1, -50, -50, 50, 50);
  dbBox::create(via1, v1, -30, -30, 30, 30);
  dbBox::create(via1, m2, -50, -50, 50, 50);

  dbLib* lib = dbLib::create(env.db, "test_lib", env.tech, ',');
  dbMaster* master = dbMaster::create(lib, "INV");
  master->setWidth(1000);
  master->setHeight(2000);
  dbMTerm::create(master, "A", dbIoType::INPUT);
  dbMTerm::create(master, "Y", dbIoType::OUTPUT);
  dbMTerm::create(master, "VPWR", dbIoType::INOUT, dbSigType::POWER);
  dbMTerm::create(master, "SHARED", dbIoType::INOUT, dbSigType::POWER);
  master->setFrozen();

  dbChip* chip = dbChip::create(env.db, env.tech);
  env.block = dbBlock::create(chip, "top");
  env.block->setDefUnits(1000);
  env.block->setDieArea(Rect(0, 0, 100000, 100000));

  dbNet* vdd = dbNet::create(env.block, "VDD");
  vdd->setSpecial();
  vdd->setSigType(dbSigType::POWER);
  dbNet* vdd2 = dbNet::create(env.block, "VDD2");
  vdd2->setSpecial();
  vdd2->setSigType(dbSigType::POWER);

  // Create instances in reverse/scrambled name order to stress sortedSet() and
  // parallel chunk formatting (>= 2048 items).
  std::vector<dbInst*> insts;
  insts.reserve(num_items);
  for (int i = 0; i < num_items; ++i) {
    const int rev = num_items - 1 - i;
    const std::string name = "inst_" + std::to_string(rev);
    dbInst* inst = dbInst::create(env.block, master, name.c_str());
    inst->setOrigin((i % 100) * 1000, (i / 100) * 2000);
    inst->setPlacementStatus(dbPlacementStatus::PLACED);

    // Every instance connects VPWR to VDD (wildcard eligible), while SHARED
    // connects to VDD for even insts and VDD2 for odd insts (not wildcard).
    dbITerm* vpwr = inst->findITerm("VPWR");
    vpwr->connect(vdd);
    vpwr->setSpecial();
    dbITerm* shared = inst->findITerm("SHARED");
    shared->connect((i % 2 == 0) ? vdd : vdd2);
    shared->setSpecial();

    insts.push_back(inst);
  }

  // Create routed nets in scrambled order.
  for (int i = 0; i < num_items; ++i) {
    const int rev = num_items - 1 - i;
    const std::string nname = "net_" + std::to_string(rev);
    dbNet* net = dbNet::create(env.block, nname.c_str());
    insts[i]->findITerm("Y")->connect(net);
    insts[(i + 1) % num_items]->findITerm("A")->connect(net);

    dbWire* wire = dbWire::create(net);
    dbWireEncoder enc;
    enc.begin(wire);
    enc.newPath(m1, dbWireType::ROUTED);
    const int x = (i % 100) * 1000 + 200;
    const int y = (i / 100) * 2000 + 200;
    enc.addPoint(x, y);
    enc.addPoint(x + 400, y);
    enc.addTechVia(via1);
    enc.addPoint(x + 400, y + 600);
    enc.end();
  }

  // Create fills (>2048 to exercise parallel chunking).
  for (int i = 0; i < num_items; ++i) {
    const int x = (i % 100) * 1000;
    const int y = (i / 100) * 1000;
    dbFill::create(
        env.block, (i % 3 == 0), (i % 2) + 1, m2, x, y, x + 500, y + 500);
  }

  return env;
}

TEST(TestDefOut, ParallelByteExactAndSorted)
{
  TestBlockEnv env = buildLargeBlock(3000);
  utl::Logger logger;

  auto write_with_threads = [&](int threads) {
#ifdef _OPENMP
    omp_set_num_threads(threads);
#else
    (void) threads;
#endif
    const std::filesystem::path def_path
        = std::filesystem::path(::testing::TempDir())
          / ("test_defout_" + std::to_string(threads) + "t.def");
    DefOut writer(&logger);
    EXPECT_TRUE(writer.writeBlock(env.block, def_path.c_str()));
    std::ifstream in(def_path, std::ios::binary);
    std::ostringstream oss;
    oss << in.rdbuf();
    return oss.str();
  };

  const std::string def_1t = write_with_threads(1);
  const std::string def_4t = write_with_threads(4);

  EXPECT_FALSE(def_1t.empty());
  EXPECT_EQ(def_1t, def_4t);

  // Verify lexicographic sorting in COMPONENTS and NETS.
  const size_t pos_inst_10 = def_1t.find("    - inst_10 ");
  const size_t pos_inst_2 = def_1t.find("    - inst_2 ");
  ASSERT_NE(pos_inst_10, std::string::npos);
  ASSERT_NE(pos_inst_2, std::string::npos);
  EXPECT_LT(pos_inst_10, pos_inst_2);

  const size_t pos_net_10 = def_1t.find("    - net_10 ");
  const size_t pos_net_2 = def_1t.find("    - net_2 ");
  ASSERT_NE(pos_net_10, std::string::npos);
  ASSERT_NE(pos_net_2, std::string::npos);
  EXPECT_LT(pos_net_10, pos_net_2);

  // Verify special net wildcard detection: VPWR is unique to VDD, SHARED is
  // not.
  EXPECT_NE(def_1t.find("( * VPWR )"), std::string::npos);
  EXPECT_EQ(def_1t.find("( * SHARED )"), std::string::npos);
  EXPECT_NE(def_1t.find("SHARED )"), std::string::npos);
}

TEST(TestDefOut, BufferedGdsWriteRoundTrip)
{
  dbDatabase* db = dbDatabase::create();
  dbGDSLib* lib = dbGDSLib::create(db, "buffered_gds_test");
  lib->setUnits(1e-3, 1e-9);

  dbGDSStructure* leaf = dbGDSStructure::create(lib, "leaf_cell");
  dbGDSBox* lbox = dbGDSBox::create(leaf);
  lbox->setLayer(1);
  lbox->setDatatype(0);
  lbox->setBounds(Rect(0, 0, 100, 200));

  dbGDSStructure* top = dbGDSStructure::create(lib, "top_cell");

  // Emit enough elements (>1.5 MiB) to exercise multi-chunk buffer flushing.
  constexpr int kNumBoundaries = 25000;
  for (int i = 0; i < kNumBoundaries; ++i) {
    dbGDSBoundary* bnd = dbGDSBoundary::create(top);
    bnd->setLayer(static_cast<int16_t>(1 + (i % 5)));
    bnd->setDatatype(static_cast<int16_t>(i % 3));
    const int x = i * 10;
    bnd->setXy({Point(x, 0),
                Point(x + 8, 0),
                Point(x + 8, 12),
                Point(x, 12),
                Point(x, 0)});
  }

  dbGDSPath* path = dbGDSPath::create(top);
  path->setLayer(2);
  path->setDatatype(1);
  path->setPathType(2);
  path->setWidth(50);
  path->setXy({Point(0, 0), Point(1000, 0)});

  dbGDSSRef* sref = dbGDSSRef::create(top, leaf);
  sref->setOrigin(Point(500, 600));
  sref->setTransform(dbGDSSTrans(true, 1.0, 90.0));

  dbGDSText* text = dbGDSText::create(top);
  text->setLayer(3);
  text->setDatatype(0);
  text->setOrigin(Point(10, 20));
  text->setText("PIN_A");

  const std::filesystem::path gds_path
      = std::filesystem::path(::testing::TempDir()) / "buffered_roundtrip.gds";

  utl::Logger logger;
  gds::GDSWriter writer(&logger);
  writer.write_gds(lib, gds_path.string());

  EXPECT_GT(std::filesystem::file_size(gds_path), 1024U * 1024U);

  dbDatabase* db_read = dbDatabase::create();
  gds::GDSReader reader(&logger);
  dbGDSLib* lib_read = reader.read_gds(gds_path.string(), db_read);
  ASSERT_NE(lib_read, nullptr);

  dbGDSStructure* top_read = lib_read->findGDSStructure("top_cell");
  ASSERT_NE(top_read, nullptr);
  EXPECT_EQ(top_read->getGDSBoundaries().size(), kNumBoundaries);
  EXPECT_EQ(top_read->getGDSPaths().size(), 1);
  EXPECT_EQ(top_read->getGDSSRefs().size(), 1);
  EXPECT_EQ(top_read->getGDSTexts().size(), 1);

  dbGDSPath* path_read = *top_read->getGDSPaths().begin();
  EXPECT_EQ(path_read->getWidth(), 50);
  EXPECT_EQ(path_read->getPathType(), 2);

  dbGDSSRef* sref_read = *top_read->getGDSSRefs().begin();
  EXPECT_EQ(sref_read->getOrigin(), Point(500, 600));

  dbGDSText* text_read = *top_read->getGDSTexts().begin();
  EXPECT_EQ(text_read->getText(), "PIN_A");

  dbDatabase::destroy(db_read);
  dbDatabase::destroy(db);
}

}  // namespace
}  // namespace odb
