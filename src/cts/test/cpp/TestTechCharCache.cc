// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <unistd.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "CtsOptions.h"
#include "TechChar.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "tst/IntegratedFixture.h"

namespace cts {

namespace {

class EnvVarGuard
{
 public:
  EnvVarGuard(const char* name, const std::string& val) : name_(name)
  {
    if (const char* old = std::getenv(name)) {
      had_old_ = true;
      old_val_ = old;
    }
    setenv(name, val.c_str(), 1);
  }
  ~EnvVarGuard()
  {
    if (had_old_) {
      setenv(name_.c_str(), old_val_.c_str(), 1);
    } else {
      unsetenv(name_.c_str());
    }
  }

 private:
  std::string name_;
  bool had_old_ = false;
  std::string old_val_;
};

class TechCharCacheTest : public tst::IntegratedFixture
{
 protected:
  TechCharCacheTest()
      : tst::IntegratedFixture(tst::Technology::kNangate45,
                               "_main/src/cts/test/")
  {
  }

  void SetUp() override
  {
    chip_ = odb::dbChip::create(db_.get(), db_->getTech());
    block_ = odb::dbBlock::create(chip_, "top");
    block_->setDefUnits(2000);
    ep_.setHWireClkRC(db_->getTech(), sta_->cmdScene(), 1.0e5, 1.5e-10);
    ep_.setVWireClkRC(db_->getTech(), sta_->cmdScene(), 1.0e5, 1.5e-10);
  }

  odb::dbChip* chip_ = nullptr;
};

TEST_F(TechCharCacheTest, DiskCacheRoundTripIsBitExactAndDetectsChanges)
{
  const std::filesystem::path cache_dir
      = std::filesystem::temp_directory_path()
        / ("cts_techchar_cache_ut_" + std::to_string(getpid()));
  std::error_code ec;
  std::filesystem::remove_all(cache_dir, ec);

  EnvVarGuard guard("OPENROAD_CTS_TECHCHAR_CACHE_DIR", cache_dir.string());

  auto make_options = [&]() {
    CtsOptions opts(&logger_, &stt_);
    opts.setBufferList({"CLKBUF_X1", "CLKBUF_X3"});
    opts.setRootBuffer("CLKBUF_X3");
    opts.setSinkBuffer("CLKBUF_X1");
    opts.setCharWirelengthIterations(2);
    opts.setSlewSteps(3);
    opts.setCapSteps(4);
    return opts;
  };

  // Cold run populates the disk cache.
  CtsOptions opts_cold = make_options();
  TechChar tc_cold(&opts_cold,
                   db_.get(),
                   sta_.get(),
                   &resizer_,
                   &ep_,
                   db_network_,
                   &logger_);
  tc_cold.create();

  // Verify exactly one cache file was written.
  std::vector<std::filesystem::path> cache_files;
  ASSERT_TRUE(std::filesystem::exists(cache_dir));
  for (const auto& entry : std::filesystem::directory_iterator(cache_dir)) {
    if (entry.path().extension() == ".bin") {
      cache_files.push_back(entry.path());
    }
  }
  ASSERT_EQ(cache_files.size(), 1u);

  // Warm run loads from disk cache and must match every segment bit-for-bit.
  CtsOptions opts_warm = make_options();
  TechChar tc_warm(&opts_warm,
                   db_.get(),
                   sta_.get(),
                   &resizer_,
                   &ep_,
                   db_network_,
                   &logger_);
  tc_warm.create();

  EXPECT_EQ(tc_cold.getMinSegmentLength(), tc_warm.getMinSegmentLength());
  EXPECT_EQ(tc_cold.getMaxSegmentLength(), tc_warm.getMaxSegmentLength());
  EXPECT_EQ(tc_cold.getMaxCapacitance(), tc_warm.getMaxCapacitance());
  EXPECT_EQ(tc_cold.getMaxSlew(), tc_warm.getMaxSlew());
  EXPECT_EQ(tc_cold.getActualMinInputCap(), tc_warm.getActualMinInputCap());
  EXPECT_EQ(tc_cold.getLengthUnit(), tc_warm.getLengthUnit());

  std::vector<unsigned> cold_keys;
  std::vector<unsigned> warm_keys;
  tc_cold.forEachWireSegment(
      [&](unsigned idx, const WireSegment&) { cold_keys.push_back(idx); });
  tc_warm.forEachWireSegment(
      [&](unsigned idx, const WireSegment&) { warm_keys.push_back(idx); });
  ASSERT_EQ(cold_keys.size(), warm_keys.size());
  ASSERT_FALSE(cold_keys.empty());

  for (unsigned idx : cold_keys) {
    const WireSegment& a = tc_cold.getWireSegment(idx);
    const WireSegment& b = tc_warm.getWireSegment(idx);
    EXPECT_EQ(a.getLength(), b.getLength());
    EXPECT_EQ(a.getLoad(), b.getLoad());
    EXPECT_EQ(a.getOutputSlew(), b.getOutputSlew());
    EXPECT_DOUBLE_EQ(a.getPower(), b.getPower());
    EXPECT_EQ(a.getDelay(), b.getDelay());
    EXPECT_EQ(a.getInputCap(), b.getInputCap());
    EXPECT_EQ(a.getInputSlew(), b.getInputSlew());
    EXPECT_EQ(a.getWl2FirstBuffer(), b.getWl2FirstBuffer());
    EXPECT_EQ(a.getLastWl(), b.getLastWl());
    ASSERT_EQ(a.getNumBuffers(), b.getNumBuffers());
    for (unsigned k = 0; k < a.getNumBuffers(); ++k) {
      EXPECT_DOUBLE_EQ(a.getBufferLocation(k), b.getBufferLocation(k));
      EXPECT_EQ(a.getBufferMaster(k), b.getBufferMaster(k));
    }
  }

  // Corrupt the cache file and verify graceful fallback recomputation.
  {
    std::ofstream ofs(cache_files[0], std::ios::binary | std::ios::trunc);
    ofs << "corrupted_payload";
  }
  CtsOptions opts_corrupt = make_options();
  TechChar tc_corrupt(&opts_corrupt,
                      db_.get(),
                      sta_.get(),
                      &resizer_,
                      &ep_,
                      db_network_,
                      &logger_);
  ASSERT_NO_THROW(tc_corrupt.create());
  EXPECT_EQ(tc_corrupt.getMaxSlew(), tc_cold.getMaxSlew());

  // Changing buffer list must produce a distinct cache key and second file.
  CtsOptions opts_diff = make_options();
  opts_diff.setBufferList({"CLKBUF_X3"});
  opts_diff.setSinkBuffer("CLKBUF_X3");
  TechChar tc_diff(&opts_diff,
                   db_.get(),
                   sta_.get(),
                   &resizer_,
                   &ep_,
                   db_network_,
                   &logger_);
  tc_diff.create();

  size_t num_bin_files = 0;
  for (const auto& entry : std::filesystem::directory_iterator(cache_dir)) {
    if (entry.path().extension() == ".bin") {
      ++num_bin_files;
    }
  }
  EXPECT_EQ(num_bin_files, 2u);

  std::filesystem::remove_all(cache_dir, ec);
}

}  // namespace
}  // namespace cts
