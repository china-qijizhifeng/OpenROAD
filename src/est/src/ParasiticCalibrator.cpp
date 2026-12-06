// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "est/ParasiticCalibrator.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

#include "odb/db.h"

namespace est {

bool CalibrationKey::operator<(const CalibrationKey& other) const
{
  return std::make_tuple(tech,
                         corner_idx,
                         layer_idx,
                         fanout_bucket,
                         static_cast<uint8_t>(source_tier))
         < std::make_tuple(other.tech,
                           other.corner_idx,
                           other.layer_idx,
                           other.fanout_bucket,
                           static_cast<uint8_t>(other.source_tier));
}

ParasiticCalibrator::ParasiticCalibrator(const CalibrationConfig& config)
{
  setConfig(config);
}

void ParasiticCalibrator::setConfig(const CalibrationConfig& config)
{
  config_ = config;
  config_.damping = std::clamp(config_.damping, 0.01, 1.0);
  config_.min_scale = std::max(1e-3, config_.min_scale);
  config_.max_scale = std::max(config_.min_scale, config_.max_scale);
}

uint8_t ParasiticCalibrator::fanoutBucket(const uint32_t fanout)
{
  if (fanout <= 2u) {
    return 0u;
  }
  if (fanout <= 4u) {
    return 1u;
  }
  if (fanout <= 8u) {
    return 2u;
  }
  if (fanout <= 16u) {
    return 3u;
  }
  return 4u;
}

void ParasiticCalibrator::recordSample(const CalibrationSample& sample)
{
  fitBatch({sample});
}

void ParasiticCalibrator::fitBatch(
    const std::vector<CalibrationSample>& samples)
{
  struct Accum
  {
    double pred_r_sum = 0.0;
    double ref_r_sum = 0.0;
    double pred_c_sum = 0.0;
    double ref_c_sum = 0.0;
    uint64_t count = 0;
  };

  std::map<CalibrationKey, Accum> grouped;
  for (const CalibrationSample& s : samples) {
    if (s.predicted_r <= 0.0 && s.predicted_c <= 0.0) {
      continue;
    }
    Accum& acc = grouped[s.key];
    if (s.predicted_r > 0.0 && s.reference_r > 0.0) {
      acc.pred_r_sum += s.predicted_r;
      acc.ref_r_sum += s.reference_r;
    }
    if (s.predicted_c > 0.0 && s.reference_c > 0.0) {
      acc.pred_c_sum += s.predicted_c;
      acc.ref_c_sum += s.reference_c;
    }
    ++acc.count;
  }

  for (const auto& [key, acc] : grouped) {
    CalibrationFactors& f = table_[key];
    if (acc.pred_r_sum > 0.0 && acc.ref_r_sum > 0.0) {
      const double target_r = acc.ref_r_sum / acc.pred_r_sum;
      f.r_scale
          = std::clamp(f.r_scale + config_.damping * (target_r - f.r_scale),
                       config_.min_scale,
                       config_.max_scale);
      const double calibrated_r = acc.pred_r_sum * f.r_scale;
      f.last_rel_r_error
          = std::abs(calibrated_r - acc.ref_r_sum) / acc.ref_r_sum;
    }
    if (acc.pred_c_sum > 0.0 && acc.ref_c_sum > 0.0) {
      const double target_c = acc.ref_c_sum / acc.pred_c_sum;
      f.c_scale
          = std::clamp(f.c_scale + config_.damping * (target_c - f.c_scale),
                       config_.min_scale,
                       config_.max_scale);
      const double calibrated_c = acc.pred_c_sum * f.c_scale;
      f.last_rel_c_error
          = std::abs(calibrated_c - acc.ref_c_sum) / acc.ref_c_sum;
    }
    f.sample_count += acc.count;
  }
}

CalibrationFactors ParasiticCalibrator::factors(const CalibrationKey& key) const
{
  const auto it = table_.find(key);
  if (it == table_.end()) {
    return CalibrationFactors{};
  }
  return it->second;
}

std::pair<double, double> ParasiticCalibrator::apply(const CalibrationKey& key,
                                                     const double raw_r,
                                                     const double raw_c) const
{
  const CalibrationFactors f = factors(key);
  return {raw_r * f.r_scale, raw_c * f.c_scale};
}

uint32_t ParasiticCalibrator::calibrateFusionStore(
    ord::fusion::FusionStore& store,
    const odb::dbTech* tech,
    const int corner_idx,
    const int layer_idx) const
{
  const auto& geom = store.geom();
  const auto& topo = store.topo();
  auto& analysis = store.mutableAnalysis();

  const uint32_t num_nets = geom.net_alive.size();
  uint32_t updated = 0u;
  for (uint32_t r = 1u; r < num_nets; ++r) {
    if (geom.net_alive[r] == 0u) {
      continue;
    }
    if (r >= analysis.net_rc_tier.size()
        || r >= analysis.net_total_cap.size()) {
      continue;
    }
    const auto tier
        = static_cast<ord::fusion::ParasiticTier>(analysis.net_rc_tier[r]);
    if (tier == ord::fusion::ParasiticTier::kNone
        || tier == ord::fusion::ParasiticTier::kDetailRoute) {
      continue;
    }
    uint32_t pin_count = 0u;
    if (r + 1u < topo.net_pin_offsets.size()) {
      pin_count = topo.net_pin_offsets[r + 1u] - topo.net_pin_offsets[r];
    }
    const uint32_t fanout = pin_count > 0u ? (pin_count - 1u) : 0u;

    CalibrationKey key;
    key.tech = tech;
    key.corner_idx = corner_idx;
    key.layer_idx = layer_idx;
    key.fanout_bucket = fanoutBucket(fanout);
    key.source_tier = tier;

    const auto it = table_.find(key);
    if (it == table_.end()) {
      continue;
    }
    const double c_scale = it->second.c_scale;
    analysis.net_total_cap[r] = static_cast<float>(
        static_cast<double>(analysis.net_total_cap[r]) * c_scale);
    if (r < analysis.net_coupling_cap.size()) {
      analysis.net_coupling_cap[r] = static_cast<float>(
          static_cast<double>(analysis.net_coupling_cap[r]) * c_scale);
    }
    ++updated;
  }
  return updated;
}

uint32_t ParasiticCalibrator::recordFromBlockExtraction(
    odb::dbBlock* block,
    const ord::fusion::FusionStore& store,
    const int corner_idx,
    const int layer_idx)
{
  if (block == nullptr || corner_idx < 0) {
    return 0u;
  }
  const odb::dbTech* tech
      = block->getDb() != nullptr ? block->getDb()->getTech() : nullptr;
  const auto& geom = store.geom();
  const auto& topo = store.topo();
  const auto& analysis = store.analysis();

  std::vector<CalibrationSample> samples;
  const uint32_t num_nets = geom.net_alive.size();
  for (uint32_t r = 1u; r < num_nets; ++r) {
    if (geom.net_alive[r] == 0u || r >= analysis.net_rc_tier.size()
        || r >= analysis.net_total_cap.size()) {
      continue;
    }
    const auto tier
        = static_cast<ord::fusion::ParasiticTier>(analysis.net_rc_tier[r]);
    if (tier == ord::fusion::ParasiticTier::kNone
        || tier == ord::fusion::ParasiticTier::kDetailRoute) {
      continue;
    }
    const double pred_c = static_cast<double>(analysis.net_total_cap[r]);
    if (pred_c <= 0.0) {
      continue;
    }
    odb::dbNet* db_net = odb::dbNet::getValidNet(block, geom.net_db_id[r]);
    if (db_net == nullptr) {
      continue;
    }
    const double ref_c = db_net->getTotalCapacitance(
        static_cast<uint32_t>(corner_idx), /*cc=*/true);
    const double ref_r
        = db_net->getTotalResistance(static_cast<uint32_t>(corner_idx));
    if (ref_c <= 0.0) {
      continue;
    }

    uint32_t pin_count = 0u;
    if (r + 1u < topo.net_pin_offsets.size()) {
      pin_count = topo.net_pin_offsets[r + 1u] - topo.net_pin_offsets[r];
    }
    const uint32_t fanout = pin_count > 0u ? (pin_count - 1u) : 0u;

    CalibrationSample s;
    s.key.tech = tech;
    s.key.corner_idx = corner_idx;
    s.key.layer_idx = layer_idx;
    s.key.fanout_bucket = fanoutBucket(fanout);
    s.key.source_tier = tier;
    s.predicted_c = pred_c;
    s.reference_c = ref_c;
    if (ref_r > 0.0) {
      s.predicted_r = ref_r;
      s.reference_r = ref_r;
    }
    samples.push_back(s);
  }

  if (!samples.empty()) {
    fitBatch(samples);
  }
  return static_cast<uint32_t>(samples.size());
}

SiDelayResult ParasiticCalibrator::estimateSiDeltaDelay(
    const SiDelayInput& input)
{
  SiDelayResult res;
  if (input.victim_driver_res <= 0.0 || input.aggressors.empty()) {
    return res;
  }

  constexpr double kElmoreStepFactor = 0.6931471805599453;  // ln(2)
  const double v0
      = std::min(input.victim_window_earliest, input.victim_window_latest);
  const double v1
      = std::max(input.victim_window_earliest, input.victim_window_latest);
  const double margin = std::max(0.0, input.window_margin);
  const double v_span = std::max(1e-9, (v1 - v0) + 2.0 * margin);

  for (const SiAggressor& agg : input.aggressors) {
    if (agg.coupling_cap <= 0.0) {
      continue;
    }
    const double a0 = std::min(agg.window_earliest, agg.window_latest);
    const double a1 = std::max(agg.window_earliest, agg.window_latest);
    const double lo = std::max(v0 - margin, a0 - margin);
    const double hi = std::min(v1 + margin, a1 + margin);
    if (hi < lo) {
      // Disjoint timing windows: aggressor stays quiet while victim switches
      // (static ground-equivalent Miller factor k = 1.0 -> zero extra SI
      // delta).
      continue;
    }
    const double a_span = std::max(1e-9, (a1 - a0) + 2.0 * margin);
    const double overlap
        = std::clamp((hi - lo) / std::min(v_span, a_span), 0.0, 1.0);
    // Setup push-out uses opposite-direction switching (extra k in [0, 1] above
    // static k=1, i.e. total effective Miller factor 1 + overlap in [1, 2]).
    const double k_setup_extra = overlap;
    const double eff_cap_setup = agg.coupling_cap * (1.0 + k_setup_extra);
    res.total_effective_coupling_cap += eff_cap_setup;
    res.worst_setup_delta_delay += kElmoreStepFactor * input.victim_driver_res
                                   * agg.coupling_cap * k_setup_extra;
    // Hold speed-up uses same-direction switching (Miller factor down to
    // 1 - overlap -> negative delay shift).
    res.worst_hold_delta_delay -= kElmoreStepFactor * input.victim_driver_res
                                  * agg.coupling_cap * overlap;
  }

  return res;
}

}  // namespace est
