// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <map>
#include <utility>
#include <vector>

#include "fusion/FusionStore.h"

namespace odb {
class dbBlock;
class dbTech;
}  // namespace odb

namespace est {

// Isolation key for Tier 0-3 parasitic calibration: per technology, corner,
// metal layer, fanout bucket, and source estimation tier.
struct CalibrationKey
{
  const odb::dbTech* tech = nullptr;
  int corner_idx = 0;
  int layer_idx = 0;
  uint8_t fanout_bucket = 0;
  ord::fusion::ParasiticTier source_tier = ord::fusion::ParasiticTier::kSteiner;

  bool operator<(const CalibrationKey& other) const;
  bool operator==(const CalibrationKey& other) const = default;
};

struct CalibrationFactors
{
  double r_scale = 1.0;
  double c_scale = 1.0;
  uint64_t sample_count = 0;
  double last_rel_r_error = 0.0;
  double last_rel_c_error = 0.0;
};

struct CalibrationSample
{
  CalibrationKey key;
  double predicted_r = 0.0;
  double predicted_c = 0.0;
  double reference_r = 0.0;
  double reference_c = 0.0;
};

struct CalibrationConfig
{
  double damping = 0.6;
  double min_scale = 0.25;
  double max_scale = 4.0;
};

struct SiAggressor
{
  double coupling_cap = 0.0;
  double aggressor_slew = 0.0;
  double window_earliest = 0.0;
  double window_latest = 0.0;
};

struct SiDelayInput
{
  double victim_driver_res = 0.0;
  double victim_window_earliest = 0.0;
  double victim_window_latest = 0.0;
  double window_margin = 0.0;
  std::vector<SiAggressor> aggressors;
};

struct SiDelayResult
{
  double worst_setup_delta_delay = 0.0;
  double worst_hold_delta_delay = 0.0;
  double total_effective_coupling_cap = 0.0;
};

// Auto-calibrates fast Tier-0/1/2 parasitic estimates (Steiner, GRT, Track)
// against Tier-3 (rcx / signoff extraction) samples per (tech, corner, layer,
// fanout_bucket), and provides an in-loop SI delta-delay estimator driven by
// timing-window overlap.
class ParasiticCalibrator
{
 public:
  ParasiticCalibrator() = default;
  explicit ParasiticCalibrator(const CalibrationConfig& config);

  void setConfig(const CalibrationConfig& config);
  const CalibrationConfig& config() const { return config_; }

  static uint8_t fanoutBucket(uint32_t fanout);

  // Records a single Tier-3 reference calibration sample with damped ratio
  // update.
  void recordSample(const CalibrationSample& sample);

  // Fits a batch of samples per key in deterministic key order.
  void fitBatch(const std::vector<CalibrationSample>& samples);

  CalibrationFactors factors(const CalibrationKey& key) const;
  std::pair<double, double> apply(const CalibrationKey& key,
                                  double raw_r,
                                  double raw_c) const;

  // Applies calibrated capacitance multipliers onto live nets in FusionStore
  // based on each net's current ParasiticTier and fanout bucket.
  uint32_t calibrateFusionStore(ord::fusion::FusionStore& store,
                                const odb::dbTech* tech,
                                int corner_idx,
                                int layer_idx) const;

  // Reads Tier-3 extracted parasitics populated in ODB (e.g. by OpenRCX
  // rcx::Ext::extract() into dbRSeg/dbCapNode) and fits calibration factors
  // against each live net's Tier-0/1/2 estimate in `store`. Returns the number
  // of reference nets sampled.
  uint32_t recordFromBlockExtraction(odb::dbBlock* block,
                                     const ord::fusion::FusionStore& store,
                                     int corner_idx = 0,
                                     int layer_idx = 0);

  // In-loop SI delta-delay model using timing-window overlap and Miller
  // switching factor k in [0, 2].
  static SiDelayResult estimateSiDeltaDelay(const SiDelayInput& input);

  void clear() { table_.clear(); }
  size_t entryCount() const { return table_.size(); }

 private:
  CalibrationConfig config_;
  std::map<CalibrationKey, CalibrationFactors> table_;
};

}  // namespace est
