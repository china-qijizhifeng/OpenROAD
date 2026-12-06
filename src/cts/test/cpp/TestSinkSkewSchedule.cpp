// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cmath>
#include <cstdint>
#include <vector>

#include "cts/SinkSkewSchedule.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace cts {
namespace {

class SinkSkewScheduleFixture : public odb::SimpleDbFixture
{
 protected:
  SinkSkewScheduleFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");
    and2_ = lib_->findMaster("and2");
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbLib* lib_ = nullptr;
  odb::dbMaster* and2_ = nullptr;
};

TEST_F(SinkSkewScheduleFixture, NormalizesTwoSidedScheduleToOneSidedDelayOnly)
{
  odb::dbInst* r0 = odb::dbInst::create(block_, and2_, "r0");
  odb::dbInst* r1 = odb::dbInst::create(block_, and2_, "r1");
  odb::dbInst* r2 = odb::dbInst::create(block_, and2_, "r2");

  SinkSkewSchedule schedule;
  schedule.setTargetLatency(r0, -50e-12);
  schedule.setTargetLatency(r1, 0.0);
  schedule.setTargetLatency(r2, +120e-12);

  const double shift = schedule.normalizeOneSided();
  EXPECT_NEAR(shift, 50e-12, 1e-18);
  EXPECT_NEAR(schedule.targetLatency(r0), 0.0, 1e-18);
  EXPECT_NEAR(schedule.targetLatency(r1), 50e-12, 1e-18);
  EXPECT_NEAR(schedule.targetLatency(r2), 170e-12, 1e-18);
  EXPECT_NEAR(schedule.maxScheduleSpan(), 170e-12, 1e-18);
}

TEST_F(SinkSkewScheduleFixture,
       SkewAwareClusteringSeparatesColocatedDivergentSkewSinks)
{
  // Four sinks arranged in two co-located spatial pairs:
  //   Pair A at x=0:   s0 (0 ps),   s1 (200 ps)
  //   Pair B at x=10:  s2 (0 ps),   s3 (200 ps)
  // With weight=0 (legacy zero-skew), spatial proximity groups {s0,s1} and
  // {s2,s3} (intra-cluster skew spread = 200 ps).
  // With weight>0 (CCD useful-skew), skew similarity groups {s0,s2} and
  // {s1,s3} (intra-cluster skew spread = 0 ps).
  const std::vector<SinkSkewSchedule::SinkEntry> sinks = {
      {/*inst_id=*/1u, /*x=*/0.0, /*y=*/0.0, /*target_latency=*/0.0},
      {/*inst_id=*/2u, /*x=*/1.0, /*y=*/0.0, /*target_latency=*/200e-12},
      {/*inst_id=*/3u, /*x=*/10.0, /*y=*/0.0, /*target_latency=*/0.0},
      {/*inst_id=*/4u, /*x=*/11.0, /*y=*/0.0, /*target_latency=*/200e-12},
  };

  SinkSkewSchedule legacy_zero_weight;
  EXPECT_DOUBLE_EQ(legacy_zero_weight.clusterWeight(), 0.0);
  EXPECT_DOUBLE_EQ(legacy_zero_weight.skewPenalty(0.0, 200e-12), 0.0);
  const auto spatial_clusters
      = legacy_zero_weight.partitionBySkewSimilarity(sinks, /*max_size=*/2u);
  ASSERT_EQ(spatial_clusters.size(), 2u);
  EXPECT_NEAR(
      legacy_zero_weight.maxIntraClusterSkewSpread(sinks, spatial_clusters),
      200e-12,
      1e-18);

  SinkSkewSchedule ccd_schedule;
  // 1e12 distance units / second => 200 ps costs 200 units >> 10 spatial units.
  ccd_schedule.setClusterWeight(1e12);
  const auto ccd_clusters
      = ccd_schedule.partitionBySkewSimilarity(sinks, /*max_size=*/2u);
  ASSERT_EQ(ccd_clusters.size(), 2u);
  EXPECT_NEAR(
      ccd_schedule.maxIntraClusterSkewSpread(sinks, ccd_clusters), 0.0, 1e-18);
}

}  // namespace
}  // namespace cts
