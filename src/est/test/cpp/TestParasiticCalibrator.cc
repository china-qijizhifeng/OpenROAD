// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cmath>
#include <vector>

#include "est/ParasiticCalibrator.h"
#include "fusion/FusionTx.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace est {
namespace {

class ParasiticCalibratorFixture : public odb::SimpleDbFixture
{
 protected:
  ParasiticCalibratorFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    tech_ = db_->getTech();
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbTech* tech_ = nullptr;
};

TEST_F(ParasiticCalibratorFixture,
       ConvergesWithinOnePercentAndIsolatesTechCorner)
{
  CalibrationConfig cfg;
  cfg.damping = 0.6;
  ParasiticCalibrator cal(cfg);

  CalibrationKey key_c0;
  key_c0.tech = tech_;
  key_c0.corner_idx = 0;
  key_c0.layer_idx = 2;
  key_c0.fanout_bucket = ParasiticCalibrator::fanoutBucket(3);
  key_c0.source_tier = ord::fusion::ParasiticTier::kSteiner;

  CalibrationKey key_c1 = key_c0;
  key_c1.corner_idx = 1;

  // Simulate true Tier-3 (rcx) ground truth being 1.25x R and 1.15x C on
  // corner 0, and 0.85x R / 0.90x C on corner 1.
  for (int iter = 0; iter < 6; ++iter) {
    cal.fitBatch({
        {.key = key_c0,
         .predicted_r = 100.0,
         .predicted_c = 20.0,
         .reference_r = 125.0,
         .reference_c = 23.0},
        {.key = key_c1,
         .predicted_r = 100.0,
         .predicted_c = 20.0,
         .reference_r = 85.0,
         .reference_c = 18.0},
    });
  }

  const CalibrationFactors f0 = cal.factors(key_c0);
  const CalibrationFactors f1 = cal.factors(key_c1);
  EXPECT_LT(f0.last_rel_r_error, 0.01);
  EXPECT_LT(f0.last_rel_c_error, 0.01);
  EXPECT_LT(f1.last_rel_r_error, 0.01);
  EXPECT_LT(f1.last_rel_c_error, 0.01);
  EXPECT_NEAR(f0.r_scale, 1.25, 0.01);
  EXPECT_NEAR(f0.c_scale, 1.15, 0.01);
  EXPECT_NEAR(f1.r_scale, 0.85, 0.01);
  EXPECT_NEAR(f1.c_scale, 0.90, 0.01);

  // Unknown tech pointer must remain isolated at uncalibrated (1.0, 1.0).
  CalibrationKey unknown_tech_key = key_c0;
  unknown_tech_key.tech = nullptr;
  const CalibrationFactors f_unk = cal.factors(unknown_tech_key);
  EXPECT_DOUBLE_EQ(f_unk.r_scale, 1.0);
  EXPECT_DOUBLE_EQ(f_unk.c_scale, 1.0);

  // Verify FusionStore calibration updates Tier-2 nets in place.
  odb::dbNet* n1 = odb::dbNet::create(block_, "n_cal");
  ord::fusion::FusionContext ctx(block_);
  const ord::fusion::NetHandle h1 = ctx.store().findNet(n1);
  ASSERT_TRUE(static_cast<bool>(h1));
  ctx.store().mutableAnalysis().net_rc_tier[h1.index]
      = static_cast<uint8_t>(ord::fusion::ParasiticTier::kTrack);
  ctx.store().mutableAnalysis().net_total_cap[h1.index] = 10.0f;
  ctx.store().mutableAnalysis().net_coupling_cap[h1.index] = 2.0f;

  CalibrationKey track_key;
  track_key.tech = tech_;
  track_key.corner_idx = 0;
  track_key.layer_idx = 2;
  track_key.fanout_bucket = ParasiticCalibrator::fanoutBucket(0);
  track_key.source_tier = ord::fusion::ParasiticTier::kTrack;
  CalibrationConfig exact_cfg;
  exact_cfg.damping = 1.0;
  ParasiticCalibrator track_cal(exact_cfg);
  track_cal.recordSample({.key = track_key,
                          .predicted_r = 10.0,
                          .predicted_c = 10.0,
                          .reference_r = 11.0,
                          .reference_c = 12.0});

  const uint32_t updated
      = track_cal.calibrateFusionStore(ctx.store(), tech_, 0, 2);
  EXPECT_EQ(updated, 1u);
  EXPECT_NEAR(ctx.store().analysis().net_total_cap[h1.index], 12.0f, 1e-4f);
  EXPECT_NEAR(ctx.store().analysis().net_coupling_cap[h1.index], 2.4f, 1e-4f);
}

TEST(ParasiticCalibratorSiTest, ScalesSiDeltaDelayWithTimingWindowOverlap)
{
  SiDelayInput disjoint;
  disjoint.victim_driver_res = 200.0;
  disjoint.victim_window_earliest = 1.0;
  disjoint.victim_window_latest = 2.0;
  disjoint.aggressors = {{.coupling_cap = 0.05,
                          .aggressor_slew = 0.1,
                          .window_earliest = 5.0,
                          .window_latest = 6.0}};
  const SiDelayResult res_disjoint
      = ParasiticCalibrator::estimateSiDeltaDelay(disjoint);
  EXPECT_DOUBLE_EQ(res_disjoint.worst_setup_delta_delay, 0.0);
  EXPECT_DOUBLE_EQ(res_disjoint.worst_hold_delta_delay, 0.0);

  SiDelayInput partial = disjoint;
  partial.aggressors[0].window_earliest = 1.5;
  partial.aggressors[0].window_latest = 2.5;
  const SiDelayResult res_partial
      = ParasiticCalibrator::estimateSiDeltaDelay(partial);

  SiDelayInput full = disjoint;
  full.aggressors[0].window_earliest = 1.0;
  full.aggressors[0].window_latest = 2.0;
  const SiDelayResult res_full
      = ParasiticCalibrator::estimateSiDeltaDelay(full);

  EXPECT_GT(res_partial.worst_setup_delta_delay, 0.0);
  EXPECT_GT(res_full.worst_setup_delta_delay,
            res_partial.worst_setup_delta_delay);
  EXPECT_LT(res_partial.worst_hold_delta_delay, 0.0);
  EXPECT_LT(res_full.worst_hold_delta_delay,
            res_partial.worst_hold_delta_delay);
}

}  // namespace
}  // namespace est
