// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "fusion/CongestionGrid.h"
#include "fusion/FusionStore.h"
#include "fusion/PinAccessRiskModel.h"

namespace ord::fusion {

struct TileFeatures
{
  int32_t tx = 0;
  int32_t ty = 0;
  double rudy_ratio = 0.0;
  double pin_density_ratio = 0.0;
  double pin_access_blocked_tracks = 0.0;
  double max_net_coupling_cap = 0.0;
  double worst_net_slack = 0.0;
};

struct SurrogatePrediction
{
  std::vector<double> tile_drc_prob;
  std::vector<double> tile_si_risk;
  double max_drc_prob = 0.0;
  double mean_drc_prob = 0.0;
  double max_si_risk = 0.0;
  uint32_t hotspot_tile_count = 0;
  std::vector<uint32_t> top_hotspot_tiles;
};

// Pluggable surrogate interface for sub-millisecond DRC hotspot & SI risk
// prediction directly on FusionStore SoA + tile grids (supporting both built-in
// analytical/logistic surrogates and external ML/ONNX models).
class ISurrogateModel
{
 public:
  virtual ~ISurrogateModel() = default;
  virtual std::string modelName() const = 0;
  virtual SurrogatePrediction predict(
      const std::vector<TileFeatures>& features) const
      = 0;
};

// Lightweight built-in calibrated physical surrogate predicting post-DR DRC
// hotspot probability and SI risk per tile from RUDY, pin density, pin-access
// track blockage, and Tier-2 coupling cap.
class FastPhysicalSurrogate : public ISurrogateModel
{
 public:
  struct Config
  {
    double w_rudy = 2.4;
    double w_pin = 1.8;
    double w_pa = 0.9;
    double bias_drc = -3.0;
    double w_coupling = 2.0;
    double w_neg_slack = 0.4;
    double bias_si = -2.2;
    double hotspot_threshold = 0.5;
    uint32_t max_top_hotspots = 8;
  };

  FastPhysicalSurrogate() = default;
  explicit FastPhysicalSurrogate(const Config& config) : config_(config) {}

  std::string modelName() const override
  {
    return "fast_physical_surrogate_v1";
  }

  static std::vector<TileFeatures> extractTileFeatures(
      const FusionStore& store,
      const CongestionGrid& grid,
      const PinAccessRiskModel* pa_model = nullptr);

  SurrogatePrediction predict(
      const std::vector<TileFeatures>& features) const override;

  SurrogatePrediction predictFromState(const FusionStore& store,
                                       const CongestionGrid& grid,
                                       const PinAccessRiskModel* pa_model
                                       = nullptr) const;

 private:
  Config config_;
};

}  // namespace ord::fusion
