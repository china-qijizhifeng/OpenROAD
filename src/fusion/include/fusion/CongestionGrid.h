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

// Incremental 2D RUDY wire-congestion & pin-density field synchronized with a
// resident FusionStore via odb::IDeltaSubscriber.
//
// Maintains cached per-net RUDY footprints and per-instance pin footprints so
// incremental placement/connectivity edits update tile demand in
// O(|dirty_nets| + |dirty_insts|) while matching a fresh full rebuild.
class CongestionGrid : public odb::IDeltaSubscriber
{
 public:
  struct Config
  {
    int32_t nx = 16;
    int32_t ny = 16;
    double tile_wire_capacity = 10.0;
    double max_pins_per_tile = 16.0;
  };

  CongestionGrid() = default;
  CongestionGrid(const FusionStore* store, const Config& config);

  void configure(const FusionStore* store, const Config& config);
  void rebuildFromStore();

  // odb::IDeltaSubscriber
  uint32_t interestMask() const override
  {
    return odb::DeltaMask::kPlacement | odb::DeltaMask::kMasterSwap
           | odb::DeltaMask::kConnectivity | odb::DeltaMask::kGlobalRoute;
  }
  void onDeltaFlush(const odb::ChangeSet& delta) override;

  int32_t nx() const { return config_.nx; }
  int32_t ny() const { return config_.ny; }
  const Config& config() const { return config_; }
  const odb::Rect& area() const { return area_; }

  int32_t tileX(int32_t x) const;
  int32_t tileY(int32_t y) const;
  uint32_t tileIndex(int32_t tx, int32_t ty) const
  {
    return static_cast<uint32_t>(tx * config_.ny + ty);
  }

  double wireDemand(int32_t tx, int32_t ty) const;
  double pinCount(int32_t tx, int32_t ty) const;
  // Normalized congestion ratio U_t / C_t at physical coordinate (x, y).
  double congestionRatioAt(int32_t x, int32_t y) const;

  // Smooth quadratic overflow potentials suitable for unified move scoring and
  // differentiable placement penalties.
  double congestionEnergy() const;
  double pinDensityEnergy() const;
  double maxCongestionRatio() const;

  uint64_t incrementalUpdateCount() const { return incremental_updates_; }

  // Verifies incremental tile grids match a fresh full rebuild within tol.
  bool validateConsistency(double tol = 1e-6,
                           std::string* error_out = nullptr) const;

 private:
  struct NetFootprint
  {
    bool active = false;
    int32_t tx0 = 0;
    int32_t ty0 = 0;
    int32_t tx1 = 0;
    int32_t ty1 = 0;
    double demand_per_tile = 0.0;
  };

  struct InstPinFootprint
  {
    bool active = false;
    std::vector<uint32_t> tile_indices;
  };

  NetFootprint computeNetFootprint(uint32_t net_row) const;
  InstPinFootprint computeInstPinFootprint(uint32_t inst_row) const;
  void applyNetFootprint(const NetFootprint& fp, double sign);
  void applyInstPinFootprint(const InstPinFootprint& fp, double sign);
  void updateSingleNet(uint32_t net_db_id);
  void updateSingleInst(uint32_t inst_db_id);

  const FusionStore* store_ = nullptr;
  Config config_;
  odb::Rect area_;
  double tile_w_ = 1.0;
  double tile_h_ = 1.0;

  std::vector<double> wire_demand_;
  std::vector<double> pin_count_;
  // Indexed by canonical ODB dbId for O(1) incremental subtract/add.
  std::vector<NetFootprint> net_footprints_;
  std::vector<InstPinFootprint> inst_footprints_;

  uint64_t incremental_updates_ = 0;
};

}  // namespace ord::fusion
