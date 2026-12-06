// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "fusion/CongestionGrid.h"
#include "fusion/FusionTx.h"
#include "fusion/PinAccessRiskModel.h"

namespace odb {
class dbInst;
}  // namespace odb

namespace ord::fusion {

// Weights for the unified Lagrangian move objective:
//   dJ = -alpha_tns * dTNS - beta_wns * dWNS + gamma_hold * dHoldViol
//        + eta_power * dPower + delta_area * dArea
//        + lambda_cong * dCongEnergy + lambda_pin * dPinEnergy
//        + lambda_disp * disp_dbu
// Note: TNS and WNS are slacks (higher/less negative is better), so positive
// alpha_tns / beta_wns reward slack increases (negative dJ).
struct UnifiedCostWeights
{
  double alpha_tns = 1.0;
  double beta_wns = 2.0;
  double gamma_hold = 5.0;
  double eta_power = 0.0;
  double delta_area = 0.0;
  double lambda_cong = 1.0;
  double lambda_pin = 0.5;
  double lambda_pa = 1.0;
  double lambda_disp = 0.0;

  double min_improvement = 1e-9;
  int64_t max_displacement_dbu = std::numeric_limits<int64_t>::max();
  double max_wns_degradation = std::numeric_limits<double>::infinity();
};

struct MoveMetrics
{
  double tns = 0.0;
  double wns = 0.0;
  double hold_viol = 0.0;
  double power = 0.0;
  double area = 0.0;
  double congestion_energy = 0.0;
  double pin_density_energy = 0.0;
  double pin_access_energy = 0.0;
  int64_t displacement_dbu = 0;
};

struct MoveEvalResult
{
  bool accepted = false;
  double delta_cost = 0.0;
  MoveMetrics before;
  MoveMetrics after;
  std::string reject_reason;
};

// Transactional unified move evaluator coordinating FusionTx, on-the-fly
// local legalization, incremental CongestionGrid updates, and timing/power
// probes under a single scalar cost function dJ.
class UnifiedMoveEvaluator
{
 public:
  // Callback legalizing a set of dirtied instances in place inside the active
  // FusionTx; returns total Manhattan displacement in DBU.
  using LocalLegalizerFn
      = std::function<int64_t(const std::vector<odb::dbInst*>&)>;
  // Callback populating timing/power fields (tns, wns, hold_viol, power) of
  // MoveMetrics from the live engine state.
  using TimingPowerProbeFn = std::function<void(MoveMetrics&)>;

  UnifiedMoveEvaluator(FusionContext& ctx,
                       CongestionGrid* congestion_grid = nullptr,
                       LocalLegalizerFn local_legalizer = nullptr,
                       TimingPowerProbeFn timing_probe = nullptr,
                       PinAccessRiskModel* pa_model = nullptr);

  static double computeDeltaCost(const MoveMetrics& before,
                                 const MoveMetrics& after,
                                 const UnifiedCostWeights& weights);

  // Executes apply_move inside a nested FusionTx, runs optional on-the-fly
  // local legalization, refreshes FusionStore & CongestionGrid, evaluates dJ,
  // and commits iff accepted; otherwise rolls back atomically.
  MoveEvalResult evaluateAndApply(const std::function<bool()>& apply_move,
                                  const UnifiedCostWeights& weights);

  // Enables/disables epoch-keyed baseline metric caching across consecutive
  // moves (default: true). Avoids redundant baseline timing/congestion probes
  // when no external mutation occurred since the previous commit or rollback.
  void setBaselineCaching(bool enabled);
  void invalidateBaselineCache() { has_cached_baseline_ = false; }

  uint64_t evaluatedCount() const { return evaluated_count_; }
  uint64_t acceptedCount() const { return accepted_count_; }
  uint64_t rejectedCount() const { return rejected_count_; }
  uint64_t baselineCacheHits() const { return baseline_cache_hits_; }

 private:
  MoveMetrics captureMetrics(int64_t displacement_dbu) const;
  double computeTotalArea() const;

  FusionContext& ctx_;
  CongestionGrid* congestion_grid_ = nullptr;
  LocalLegalizerFn local_legalizer_;
  TimingPowerProbeFn timing_probe_;
  PinAccessRiskModel* pa_model_ = nullptr;

  bool baseline_caching_enabled_ = true;
  bool has_cached_baseline_ = false;
  uint64_t cached_baseline_epoch_ = 0;
  MoveMetrics cached_baseline_;

  uint64_t evaluated_count_ = 0;
  uint64_t accepted_count_ = 0;
  uint64_t rejected_count_ = 0;
  uint64_t baseline_cache_hits_ = 0;
};

}  // namespace ord::fusion
