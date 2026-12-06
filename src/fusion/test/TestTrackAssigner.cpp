// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cmath>
#include <cstdint>
#include <vector>

#include "fusion/FusionTx.h"
#include "fusion/TrackAssigner.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "src/odb/test/cpp/helper/helper.h"

namespace ord::fusion {
namespace {

class TrackAssignerFixture : public odb::SimpleDbFixture
{
 protected:
  TrackAssignerFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
  }

  odb::dbBlock* block_ = nullptr;
};

TEST_F(TrackAssignerFixture, SeparatesCoActiveTimingWindowsAndPacksDisjointOnes)
{
  TrackPanelConfig cfg;
  cfg.num_tracks = 8;
  cfg.displacement_weight = 1.0;
  cfg.si_coupling_weight = 500.0;
  cfg.unit_coupling_cap_per_dbu = 1.0e-3;
  cfg.unit_ground_cap_per_dbu = 2.0e-3;
  TrackAssigner assigner(cfg);

  // Two critical segments with identical preferred track and overlapping timing
  // windows [1.0, 2.0] and [1.2, 2.2] must be separated by at least 2 tracks
  // (non-adjacent) to avoid SI coupling.
  std::vector<TrackSegment> coactive = {
      {.segment_id = 1,
       .net_db_id = 10,
       .layer = 2,
       .start = 0,
       .end = 1000,
       .preferred_track = 3,
       .timing_window_earliest = 1.0,
       .timing_window_latest = 2.0,
       .criticality = 0.9},
      {.segment_id = 2,
       .net_db_id = 20,
       .layer = 2,
       .start = 0,
       .end = 1000,
       .preferred_track = 3,
       .timing_window_earliest = 1.2,
       .timing_window_latest = 2.2,
       .criticality = 0.9},
  };

  const TrackAssignResult res_coactive = assigner.assignPanel(coactive);
  ASSERT_EQ(res_coactive.assignments.size(), 2u);
  EXPECT_EQ(res_coactive.overflow_count, 0u);
  const int32_t sep_coactive
      = std::abs(res_coactive.assignments[0].assigned_track
                 - res_coactive.assignments[1].assigned_track);
  EXPECT_GE(sep_coactive, 2);
  EXPECT_DOUBLE_EQ(res_coactive.total_effective_coupling_cap, 0.0);

  // Disjoint timing windows [0.0, 1.0] vs [5.0, 6.0] with modest coupling
  // weight and higher displacement weight can pack onto adjacent tracks cleanly
  // with zero effective SI switching coupling.
  TrackPanelConfig pack_cfg = cfg;
  pack_cfg.displacement_weight = 50.0;
  pack_cfg.si_coupling_weight = 50.0;
  TrackAssigner pack_assigner(pack_cfg);
  std::vector<TrackSegment> disjoint = coactive;
  disjoint[0].timing_window_earliest = 0.0;
  disjoint[0].timing_window_latest = 1.0;
  disjoint[1].timing_window_earliest = 5.0;
  disjoint[1].timing_window_latest = 6.0;

  const TrackAssignResult res_disjoint = pack_assigner.assignPanel(disjoint);
  EXPECT_EQ(res_disjoint.overflow_count, 0u);
  const int32_t sep_disjoint
      = std::abs(res_disjoint.assignments[0].assigned_track
                 - res_disjoint.assignments[1].assigned_track);
  EXPECT_EQ(sep_disjoint, 1);
  EXPECT_GT(res_disjoint.total_raw_coupling_cap, 0.0);
  EXPECT_DOUBLE_EQ(res_disjoint.total_effective_coupling_cap, 0.0);
}

TEST_F(TrackAssignerFixture, EnforcesNdrSpacingAndAnnotatesFusionStoreTier2)
{
  odb::dbNet* n1 = odb::dbNet::create(block_, "clk_bus_0");
  odb::dbNet* n2 = odb::dbNet::create(block_, "sig_aggr_1");

  FusionContext ctx(block_);

  TrackPanelConfig cfg;
  cfg.num_tracks = 6;
  cfg.displacement_weight = 10.0;
  cfg.si_coupling_weight = 10.0;
  cfg.unit_ground_cap_per_dbu = 1.0e-3;
  cfg.unit_coupling_cap_per_dbu = 5.0e-4;
  TrackAssigner assigner(cfg);

  // n1 requests 2 extra NDR guard tracks -> n2 must be >= 3 tracks away.
  std::vector<TrackSegment> segs = {
      {.segment_id = 1,
       .net_db_id = n1->getId(),
       .layer = 3,
       .start = 100,
       .end = 1100,
       .preferred_track = 1,
       .timing_window_earliest = 0.5,
       .timing_window_latest = 1.5,
       .criticality = 1.0,
       .ndr_extra_tracks = 2},
      {.segment_id = 2,
       .net_db_id = n2->getId(),
       .layer = 3,
       .start = 100,
       .end = 1100,
       .preferred_track = 1,
       .timing_window_earliest = 0.5,
       .timing_window_latest = 1.5,
       .criticality = 0.5,
       .ndr_extra_tracks = 0},
  };

  const TrackAssignResult res = assigner.assignPanel(segs);
  EXPECT_EQ(res.overflow_count, 0u);
  const int32_t sep = std::abs(res.assignments[0].assigned_track
                               - res.assignments[1].assigned_track);
  EXPECT_GE(sep, 3);

  const uint32_t updated = TrackAssigner::annotateFusionStore(ctx.store(), res);
  EXPECT_EQ(updated, 2u);

  const NetHandle h1 = ctx.store().findNet(n1);
  const NetHandle h2 = ctx.store().findNet(n2);
  ASSERT_TRUE(static_cast<bool>(h1));
  ASSERT_TRUE(static_cast<bool>(h2));
  EXPECT_EQ(ctx.store().analysis().net_rc_tier[h1.index],
            static_cast<uint8_t>(ParasiticTier::kTrack));
  EXPECT_EQ(ctx.store().analysis().net_rc_tier[h2.index],
            static_cast<uint8_t>(ParasiticTier::kTrack));
  EXPECT_NEAR(ctx.store().analysis().net_total_cap[h1.index], 1.0f, 1e-4f);
  EXPECT_DOUBLE_EQ(ctx.store().analysis().net_coupling_cap[h1.index], 0.0);
}

}  // namespace
}  // namespace ord::fusion
