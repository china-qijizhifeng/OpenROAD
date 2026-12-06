// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <vector>

#include "fusion/FusionStore.h"
#include "odb/geom.h"

namespace ord::fusion {

// Front-loaded Pin-Access conflict graph & local track-blockage estimator.
//
// Evaluates pin proximity conflicts across distinct signal nets directly on
// FusionStore's resident SoA pin columns, writes per-instance risk scores into
// FusionStore::AnalysisCols::inst_pin_access_cost, and exports per-tile
// blocked-track deductions for global routing capacity models (e.g. BonnRoute
// Sec. 2.5 capacity / CongestionGrid).
class PinAccessRiskModel
{
 public:
  struct Config
  {
    int32_t nx = 16;
    int32_t ny = 16;
    // Distinct-net pins closer than min_pin_pitch_dbu incur an access conflict.
    int32_t min_pin_pitch_dbu = 400;
    double tracks_per_tile = 10.0;
    double conflict_track_penalty = 0.5;
  };

  struct Summary
  {
    uint32_t total_conflict_pairs = 0;
    double total_pin_access_energy = 0.0;
    double max_tile_blocked_tracks = 0.0;
  };

  PinAccessRiskModel() = default;
  explicit PinAccessRiskModel(const Config& config);

  void setConfig(const Config& config);
  const Config& config() const { return config_; }

  // Analyzes all live instances/pins in `store`, updates
  // store.mutableAnalysis().inst_pin_access_cost, and populates per-tile
  // blocked-track estimates in deterministic canonical order.
  Summary analyze(FusionStore& store);

  double tileBlockedTracks(int32_t tx, int32_t ty) const;
  const std::vector<double>& tileTrackBlockage() const
  {
    return tile_blocked_tracks_;
  }
  double totalEnergy() const { return last_summary_.total_pin_access_energy; }
  uint32_t totalConflictPairs() const
  {
    return last_summary_.total_conflict_pairs;
  }

 private:
  int32_t tileX(int32_t x) const;
  int32_t tileY(int32_t y) const;
  uint32_t tileIndex(int32_t tx, int32_t ty) const
  {
    return static_cast<uint32_t>(tx * config_.ny + ty);
  }

  Config config_;
  odb::Rect area_;
  double tile_w_ = 1.0;
  double tile_h_ = 1.0;
  std::vector<double> tile_blocked_tracks_;
  Summary last_summary_;
};

}  // namespace ord::fusion
