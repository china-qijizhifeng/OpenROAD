// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <unordered_map>
#include <vector>

#include "fusion/FusionStore.h"

namespace ord::fusion {

// Routing panel segment input for SI- and timing-window-driven track
// assignment.
struct TrackSegment
{
  uint32_t segment_id = 0;
  uint32_t net_db_id = 0;
  int32_t layer = 0;
  int32_t start = 0;
  int32_t end = 0;
  int32_t preferred_track = 0;
  double timing_window_earliest = 0.0;
  double timing_window_latest = 0.0;
  double criticality = 0.0;  // Normalized [0, 1]
  int32_t ndr_extra_tracks = 0;
};

struct TrackPanelConfig
{
  int32_t num_tracks = 16;
  double unit_ground_cap_per_dbu = 2.0e-4;
  double unit_coupling_cap_per_dbu = 1.0e-4;
  double displacement_weight = 1.0;
  double si_coupling_weight = 100.0;
  double timing_window_margin = 0.0;
};

struct TrackAssignment
{
  uint32_t segment_id = 0;
  uint32_t net_db_id = 0;
  int32_t assigned_track = -1;
  bool overflow = false;
  double parallel_run_length = 0.0;
  double raw_coupling_cap = 0.0;
  double effective_coupling_cap = 0.0;
};

struct NetTrackParasitics
{
  uint32_t net_db_id = 0;
  double ground_cap = 0.0;
  double coupling_cap = 0.0;
  double effective_coupling_cap = 0.0;
  double total_cap = 0.0;
};

struct TrackAssignResult
{
  std::vector<TrackAssignment> assignments;
  std::vector<NetTrackParasitics> net_parasitics;
  uint32_t overflow_count = 0;
  double total_displacement = 0.0;
  double total_raw_coupling_cap = 0.0;
  double total_effective_coupling_cap = 0.0;
};

// SI- and timing-window-driven Track Assigner (Tier-2 RC fidelity).
//
// Assigns panel segments to tracks in deterministic canonical order, separating
// co-active timing-window nets to minimize parallel-run-length (PRL) coupling
// while respecting NDR spacing and annotating Tier-2 RC values back into
// FusionStore::AnalysisCols.
class TrackAssigner
{
 public:
  TrackAssigner() = default;
  explicit TrackAssigner(const TrackPanelConfig& config);

  void setConfig(const TrackPanelConfig& config);
  const TrackPanelConfig& config() const { return config_; }

  // Returns [0, 2] effective Miller switching factor based on timing-window
  // overlap (0 when windows are disjoint beyond margin).
  static double timingWindowSwitchingFactor(const TrackSegment& a,
                                            const TrackSegment& b,
                                            double margin = 0.0);

  // Computes parallel run length (DBU) between two normalized intervals.
  static int64_t parallelRunLength(const TrackSegment& a,
                                   const TrackSegment& b);

  // Solves track assignment for a routing panel deterministically.
  TrackAssignResult assignPanel(
      const std::vector<TrackSegment>& segments) const;

  // Annotates Tier-2 (ParasiticTier::kTrack) net_total_cap, net_coupling_cap,
  // and net_rc_tier onto live nets in FusionStore. Returns number of nets
  // annotated.
  static uint32_t annotateFusionStore(FusionStore& store,
                                      const TrackAssignResult& result);

 private:
  TrackPanelConfig config_;
};

}  // namespace ord::fusion
