// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/defin.h"
#include "odb/geom.h"
#include "odb/lefin.h"
#include "omp.h"
#include "ppl/IOPlacer.h"
#include "tst/fixture.h"

namespace ppl {
namespace {

class ParallelHungarianTest : public tst::Fixture
{
 protected:
  struct PinPlacement
  {
    int x = 0;
    int y = 0;
    std::string layer;

    bool operator==(const PinPlacement& other) const = default;
  };

  std::map<std::string, PinPlacement> runOnFreshDb(const int threads,
                                                   const int slots_per_section)
  {
    omp_set_num_threads(threads);

    odb::dbDatabase* fresh_db = odb::dbDatabase::create();
    fresh_db->setLogger(&logger_);
    odb::lefin lef_reader(fresh_db, &logger_, false);
    const std::string lef_path
        = getFilePath("_main/test/Nangate45/Nangate45.lef");
    odb::dbLib* lib = lef_reader.createTechAndLib(
        "nangate45", "nangate45", lef_path.c_str());
    EXPECT_NE(lib, nullptr);

    odb::dbChip* chip = odb::dbChip::create(fresh_db, lib->getTech());
    std::vector<odb::dbLib*> libs{lib};
    odb::defin def_reader(fresh_db, &logger_);
    const std::string def_path = getFilePath("_main/src/ppl/test/gcd.def");
    EXPECT_TRUE(def_reader.readChip(libs, def_path.c_str(), chip));
    odb::dbBlock* block = chip->getBlock();

    IOPlacer placer(fresh_db, &logger_);
    odb::dbTech* tech = fresh_db->getTech();
    placer.addHorLayer(tech->findLayer("metal3"));
    placer.addVerLayer(tech->findLayer("metal2"));
    placer.getParameters()->setSlotsPerSection(slots_per_section);
    placer.runHungarianMatching(false);

    std::map<std::string, PinPlacement> result;
    for (odb::dbBTerm* bterm : block->getBTerms()) {
      const odb::Rect box = bterm->getBBox();
      std::string layer_name;
      for (odb::dbBPin* bpin : bterm->getBPins()) {
        for (odb::dbBox* geom : bpin->getBoxes()) {
          if (geom->getTechLayer() != nullptr) {
            layer_name = geom->getTechLayer()->getName();
            break;
          }
        }
      }
      result[bterm->getName()] = {box.xCenter(), box.yCenter(), layer_name};
    }

    odb::dbDatabase::destroy(fresh_db);
    return result;
  }
};

TEST_F(ParallelHungarianTest, MultiSectionMatchingIsBitExactAcrossThreads)
{
  // Small section size creates many independent edge sections.
  const auto p1 = runOnFreshDb(1, 10);
  const auto p4 = runOnFreshDb(4, 10);

  ASSERT_FALSE(p1.empty());
  EXPECT_EQ(p1, p4);
}

TEST_F(ParallelHungarianTest, LargeSectionMatchingIsBitExactAcrossThreads)
{
  const auto p1 = runOnFreshDb(1, 200);
  const auto p4 = runOnFreshDb(4, 200);

  ASSERT_FALSE(p1.empty());
  EXPECT_EQ(p1, p4);
}

}  // namespace
}  // namespace ppl
