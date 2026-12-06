// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "cts/SinkSkewSchedule.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "odb/db.h"

namespace cts {

void SinkSkewSchedule::clear()
{
  targets_by_id_.clear();
}

void SinkSkewSchedule::setTargetLatency(const odb::dbInst* inst,
                                        const double target_seconds)
{
  if (inst == nullptr) {
    return;
  }
  setTargetLatencyById(inst->getId(), target_seconds);
}

void SinkSkewSchedule::setTargetLatencyById(const uint32_t inst_id,
                                            const double target_seconds)
{
  targets_by_id_[inst_id] = target_seconds;
}

uint32_t SinkSkewSchedule::loadFromBlockProperties(
    odb::dbBlock* block,
    const char* prop_name,
    const bool normalize_one_sided)
{
  clear();
  if (block == nullptr || prop_name == nullptr) {
    return 0u;
  }
  uint32_t loaded = 0u;
  for (odb::dbInst* inst : block->getInsts()) {
    if (odb::dbDoubleProperty* prop
        = odb::dbDoubleProperty::find(inst, prop_name)) {
      setTargetLatencyById(inst->getId(), prop->getValue());
      ++loaded;
    }
  }
  if (normalize_one_sided && loaded > 0u) {
    (void) normalizeOneSided();
  }
  return loaded;
}

bool SinkSkewSchedule::hasTargetLatency(const odb::dbInst* inst) const
{
  if (inst == nullptr) {
    return false;
  }
  return targets_by_id_.find(inst->getId()) != targets_by_id_.end();
}

double SinkSkewSchedule::targetLatency(const odb::dbInst* inst) const
{
  if (inst == nullptr) {
    return 0.0;
  }
  return targetLatencyById(inst->getId());
}

double SinkSkewSchedule::targetLatencyById(const uint32_t inst_id) const
{
  const auto it = targets_by_id_.find(inst_id);
  return it != targets_by_id_.end() ? it->second : 0.0;
}

double SinkSkewSchedule::normalizeOneSided()
{
  if (targets_by_id_.empty()) {
    return 0.0;
  }
  double min_t = std::numeric_limits<double>::infinity();
  for (const auto& [id, t] : targets_by_id_) {
    min_t = std::min(min_t, t);
  }
  if (!std::isfinite(min_t) || min_t == 0.0) {
    return 0.0;
  }
  for (auto& [id, t] : targets_by_id_) {
    t -= min_t;
  }
  return -min_t;
}

double SinkSkewSchedule::maxScheduleSpan() const
{
  if (targets_by_id_.empty()) {
    return 0.0;
  }
  double min_t = std::numeric_limits<double>::infinity();
  double max_t = -std::numeric_limits<double>::infinity();
  for (const auto& [id, t] : targets_by_id_) {
    min_t = std::min(min_t, t);
    max_t = std::max(max_t, t);
  }
  return max_t - min_t;
}

double SinkSkewSchedule::skewPenalty(const double target_a,
                                     const double target_b) const
{
  if (cluster_weight_ <= 0.0) {
    return 0.0;
  }
  return cluster_weight_ * std::abs(target_a - target_b);
}

double SinkSkewSchedule::combinedDistance(const double xa,
                                          const double ya,
                                          const double target_a,
                                          const double xb,
                                          const double yb,
                                          const double target_b) const
{
  const double manhattan = std::abs(xa - xb) + std::abs(ya - yb);
  return manhattan + skewPenalty(target_a, target_b);
}

std::vector<std::vector<uint32_t>> SinkSkewSchedule::partitionBySkewSimilarity(
    const std::vector<SinkEntry>& sinks,
    const uint32_t max_cluster_size) const
{
  std::vector<std::vector<uint32_t>> clusters;
  if (sinks.empty() || max_cluster_size == 0u) {
    return clusters;
  }

  // Deterministic canonical order by inst_id so partitioning is invariant to
  // input container order.
  std::vector<uint32_t> order(sinks.size());
  for (uint32_t i = 0; i < sinks.size(); ++i) {
    order[i] = i;
  }
  std::sort(
      order.begin(), order.end(), [&](const uint32_t a, const uint32_t b) {
        return sinks[a].inst_id < sinks[b].inst_id;
      });

  std::vector<bool> assigned(sinks.size(), false);
  for (const uint32_t seed_idx : order) {
    if (assigned[seed_idx]) {
      continue;
    }
    assigned[seed_idx] = true;
    std::vector<uint32_t> cluster{seed_idx};
    const SinkEntry& seed = sinks[seed_idx];

    while (cluster.size() < max_cluster_size) {
      int best_candidate = -1;
      double best_dist = std::numeric_limits<double>::infinity();
      for (const uint32_t cand_idx : order) {
        if (assigned[cand_idx]) {
          continue;
        }
        const SinkEntry& cand = sinks[cand_idx];
        const double d = combinedDistance(seed.x,
                                          seed.y,
                                          seed.target_latency,
                                          cand.x,
                                          cand.y,
                                          cand.target_latency);
        if (d < best_dist) {
          best_dist = d;
          best_candidate = static_cast<int>(cand_idx);
        }
      }
      if (best_candidate < 0) {
        break;
      }
      assigned[best_candidate] = true;
      cluster.push_back(static_cast<uint32_t>(best_candidate));
    }
    clusters.push_back(std::move(cluster));
  }
  return clusters;
}

double SinkSkewSchedule::maxIntraClusterSkewSpread(
    const std::vector<SinkEntry>& sinks,
    const std::vector<std::vector<uint32_t>>& clusters) const
{
  double worst_spread = 0.0;
  for (const auto& cluster : clusters) {
    if (cluster.size() < 2u) {
      continue;
    }
    double min_t = std::numeric_limits<double>::infinity();
    double max_t = -std::numeric_limits<double>::infinity();
    for (const uint32_t idx : cluster) {
      min_t = std::min(min_t, sinks[idx].target_latency);
      max_t = std::max(max_t, sinks[idx].target_latency);
    }
    worst_spread = std::max(worst_spread, max_t - min_t);
  }
  return worst_spread;
}

}  // namespace cts
