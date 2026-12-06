// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/UnifiedMoveEvaluator.h"

#include <cstdint>
#include <utility>
#include <vector>

#include "odb/db.h"
#include "odb/dbDeltaBus.h"

namespace ord::fusion {

UnifiedMoveEvaluator::UnifiedMoveEvaluator(FusionContext& ctx,
                                           CongestionGrid* congestion_grid,
                                           LocalLegalizerFn local_legalizer,
                                           TimingPowerProbeFn timing_probe,
                                           PinAccessRiskModel* pa_model)
    : ctx_(ctx),
      congestion_grid_(congestion_grid),
      local_legalizer_(std::move(local_legalizer)),
      timing_probe_(std::move(timing_probe)),
      pa_model_(pa_model)
{
}

void UnifiedMoveEvaluator::setBaselineCaching(const bool enabled)
{
  baseline_caching_enabled_ = enabled;
  if (!enabled) {
    has_cached_baseline_ = false;
  }
}

double UnifiedMoveEvaluator::computeTotalArea() const
{
  return static_cast<double>(ctx_.store().liveTotalAreaDbu2());
}

MoveMetrics UnifiedMoveEvaluator::captureMetrics(
    const int64_t displacement_dbu) const
{
  MoveMetrics m;
  m.area = computeTotalArea();
  if (congestion_grid_ != nullptr) {
    m.congestion_energy = congestion_grid_->congestionEnergy();
    m.pin_density_energy = congestion_grid_->pinDensityEnergy();
  }
  if (pa_model_ != nullptr) {
    m.pin_access_energy
        = pa_model_->isAttachedTo(&ctx_.store())
              ? pa_model_->totalEnergy()
              : pa_model_->analyze(ctx_.store()).total_pin_access_energy;
  }
  m.displacement_dbu = displacement_dbu;
  if (timing_probe_) {
    timing_probe_(m);
  }
  return m;
}

double UnifiedMoveEvaluator::computeDeltaCost(const MoveMetrics& before,
                                              const MoveMetrics& after,
                                              const UnifiedCostWeights& weights)
{
  const double d_tns = after.tns - before.tns;
  const double d_wns = after.wns - before.wns;
  const double d_hold = after.hold_viol - before.hold_viol;
  const double d_power = after.power - before.power;
  const double d_area = after.area - before.area;
  const double d_cong = after.congestion_energy - before.congestion_energy;
  const double d_pin = after.pin_density_energy - before.pin_density_energy;
  const double d_pa = after.pin_access_energy - before.pin_access_energy;
  const double d_disp = static_cast<double>(after.displacement_dbu);

  return (-weights.alpha_tns * d_tns) + (-weights.beta_wns * d_wns)
         + (weights.gamma_hold * d_hold) + (weights.eta_power * d_power)
         + (weights.delta_area * d_area) + (weights.lambda_cong * d_cong)
         + (weights.lambda_pin * d_pin) + (weights.lambda_pa * d_pa)
         + (weights.lambda_disp * d_disp);
}

MoveEvalResult UnifiedMoveEvaluator::evaluateAndApply(
    const std::function<bool()>& apply_move,
    const UnifiedCostWeights& weights)
{
  ++evaluated_count_;
  MoveEvalResult result;

  // Flush any stray pending deltas before capturing baseline metrics.
  if (ctx_.deltaBus().hasPending()) {
    (void) ctx_.deltaBus().flush();
  }
  const uint64_t pre_epoch = ctx_.deltaBus().epoch();
  if (baseline_caching_enabled_ && has_cached_baseline_
      && cached_baseline_epoch_ == pre_epoch) {
    result.before = cached_baseline_;
    ++baseline_cache_hits_;
  } else {
    result.before = captureMetrics(/*displacement_dbu=*/0);
    if (baseline_caching_enabled_) {
      cached_baseline_ = result.before;
      cached_baseline_epoch_ = pre_epoch;
      has_cached_baseline_ = true;
    }
  }

  FusionTx tx(ctx_);
  auto finish_rollback = [&](const char* reason) {
    tx.rollback();
    ++rejected_count_;
    result.reject_reason = reason;
    if (baseline_caching_enabled_) {
      // State is restored to result.before; advance cached epoch past the
      // rollback flush so the next move reuses result.before without
      // re-probing.
      cached_baseline_ = result.before;
      cached_baseline_epoch_ = ctx_.deltaBus().epoch();
      has_cached_baseline_ = true;
    }
    return result;
  };

  if (!apply_move || !apply_move()) {
    result.after = result.before;
    return finish_rollback("candidate_apply_failed");
  }

  // Flush speculative deltas so FusionStore & CongestionGrid reflect the edit
  // and yield the exact canonical list of touched instances.
  const odb::ChangeSet move_delta = ctx_.deltaBus().flush();

  int64_t displacement = 0;
  if (local_legalizer_ && ctx_.block() != nullptr
      && !move_delta.dirty_inst_ids.empty()) {
    std::vector<odb::dbInst*> touched;
    touched.reserve(move_delta.dirty_inst_ids.size());
    for (const uint32_t inst_id : move_delta.dirty_inst_ids) {
      if (odb::dbInst* inst
          = odb::dbInst::getValidInst(ctx_.block(), inst_id)) {
        touched.push_back(inst);
      }
    }
    if (!touched.empty()) {
      displacement = local_legalizer_(touched);
      if (ctx_.deltaBus().hasPending()) {
        (void) ctx_.deltaBus().flush();
      }
    }
  }

  result.after = captureMetrics(displacement);
  result.delta_cost = computeDeltaCost(result.before, result.after, weights);

  const double wns_loss = result.before.wns - result.after.wns;
  if (displacement > weights.max_displacement_dbu) {
    return finish_rollback("displacement_limit_exceeded");
  }
  if (wns_loss > weights.max_wns_degradation) {
    return finish_rollback("wns_degradation_exceeded");
  }
  if (result.delta_cost >= -weights.min_improvement) {
    return finish_rollback("no_objective_improvement");
  }

  tx.commit();
  ++accepted_count_;
  result.accepted = true;
  if (baseline_caching_enabled_) {
    cached_baseline_ = result.after;
    cached_baseline_.displacement_dbu = 0;
    cached_baseline_epoch_ = ctx_.deltaBus().epoch();
    has_cached_baseline_ = true;
  }
  return result;
}

}  // namespace ord::fusion
