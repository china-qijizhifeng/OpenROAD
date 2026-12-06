// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "fusion/FusionStore.h"
#include "odb/dbDeltaBus.h"
#include "odb/geom.h"

namespace ord::fusion {

// Front-loaded Pin-Access conflict graph & local track-blockage estimator.
//
// Evaluates pin proximity conflicts across distinct signal nets directly on
// FusionStore's resident SoA pin columns, writes per-instance risk scores into
// FusionStore::AnalysisCols::inst_pin_access_cost, and exports per-tile
// blocked-track deductions for global routing capacity models (e.g. BonnRoute
// Sec. 2.5 capacity / CongestionGrid).
//
// Supports both fast sweep-pruned full analysis (`analyze()`) and
// O(dirty_tiles) incremental maintenance via odb::IDeltaSubscriber (`attach()`
// + `onDeltaFlush()`).
class PinAccessRiskModel : public odb::IDeltaSubscriber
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

  // Attaches to `store` and runs an initial full analysis so subsequent
  // dbDeltaBus flushes update only affected tiles and their 8-neighbors.
  Summary attach(FusionStore* store);
  bool isAttachedTo(const FusionStore* store) const
  {
    return initialized_ && attached_store_ == store;
  }

  // odb::IDeltaSubscriber
  uint32_t interestMask() const override
  {
    return odb::DeltaMask::kPlacement | odb::DeltaMask::kMasterSwap
           | odb::DeltaMask::kConnectivity;
  }
  void onDeltaFlush(const odb::ChangeSet& delta) override;

  // Analyzes all live instances/pins in `store`, updates
  // store.mutableAnalysis().inst_pin_access_cost, and populates per-tile
  // blocked-track estimates in deterministic canonical order.
  Summary analyze(FusionStore& store);

  double tileBlockedTracks(int32_t tx, int32_t ty) const;
  const std::vector<double>& tileTrackBlockage() const
  {
    return tile_blocked_tracks_;
  }
  const Summary& summary() const { return last_summary_; }
  double totalEnergy() const { return last_summary_.total_pin_access_energy; }
  uint32_t totalConflictPairs() const
  {
    return last_summary_.total_conflict_pairs;
  }
  uint64_t incrementalUpdateCount() const { return incremental_updates_; }

  // Verifies incremental state matches a fresh full analysis within `tol`.
  bool validateConsistency(FusionStore& store,
                           double tol = 1e-5,
                           std::string* error_out = nullptr) const;

 private:
  struct PinEntry
  {
    int32_t x = 0;
    int32_t y = 0;
    uint32_t inst_row = 0;
    uint32_t net_row = 0;
    uint32_t tile_idx = 0;
  };

  int32_t tileX(int32_t x) const;
  int32_t tileY(int32_t y) const;
  uint32_t tileIndex(int32_t tx, int32_t ty) const
  {
    return static_cast<uint32_t>(tx * config_.ny + ty);
  }
  void evaluateTilePair(uint32_t t_a,
                        uint32_t t_b,
                        double sign,
                        std::vector<uint32_t>* touched_insts = nullptr,
                        std::vector<uint32_t>* touched_tiles = nullptr);

  Config config_;
  odb::Rect area_;
  double tile_w_ = 1.0;
  double tile_h_ = 1.0;

  FusionStore* attached_store_ = nullptr;
  bool initialized_ = false;
  uint64_t incremental_updates_ = 0;

  std::vector<std::vector<PinEntry>> tile_pins_;
  std::vector<std::vector<uint32_t>> inst_tiles_;
  std::vector<double> inst_risk_;
  std::vector<double> tile_blocked_raw_;
  std::vector<double> tile_blocked_tracks_;
  int64_t conflict_pairs_signed_ = 0;
  double total_energy_accum_ = 0.0;
  Summary last_summary_;
};

}  // namespace ord::fusion
