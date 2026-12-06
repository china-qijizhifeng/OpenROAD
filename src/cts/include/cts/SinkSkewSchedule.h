// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <unordered_map>
#include <vector>

namespace odb {
class dbBlock;
class dbInst;
}  // namespace odb

namespace cts {

// Per-sink useful-skew target latency schedule bridging rsz::SkewLPSolver
// into TritonCTS / SinkClustering (Concurrent Clock & Data, CCD).
//
// Keyed deterministically by canonical odb::dbInst::getId(). Default cluster
// weight is 0.0 so legacy zero-skew CTS behavior remains bit-exact unchanged
// unless explicitly opted in.
class SinkSkewSchedule
{
 public:
  struct SinkEntry
  {
    uint32_t inst_id = 0;
    double x = 0.0;
    double y = 0.0;
    double target_latency = 0.0;  // seconds (>= 0 after normalizeOneSided())
  };

  SinkSkewSchedule() = default;

  void clear();
  bool empty() const { return targets_by_id_.empty(); }
  size_t size() const { return targets_by_id_.size(); }

  void setTargetLatency(const odb::dbInst* inst, double target_seconds);
  void setTargetLatencyById(uint32_t inst_id, double target_seconds);

  // Loads per-instance useful-skew targets written by rsz::computeSkewBudget()
  // (default property name "useful_skew_target") directly from ODB. Returns
  // the number of annotated instances loaded.
  uint32_t loadFromBlockProperties(odb::dbBlock* block,
                                   const char* prop_name = "useful_skew_target",
                                   bool normalize_one_sided = true);

  bool hasTargetLatency(const odb::dbInst* inst) const;
  double targetLatency(const odb::dbInst* inst) const;
  double targetLatencyById(uint32_t inst_id) const;

  // Shifts all target latencies by -min_k(t_k) so every target is >= 0.0
  // (physically realizable delay-only clock tree schedule). Returns the shift.
  double normalizeOneSided();
  double maxScheduleSpan() const;

  // Spatial-vs-skew clustering weight alpha (units: distance units / second).
  // When alpha <= 0, skew distance penalty is strictly 0.0.
  void setClusterWeight(double alpha) { cluster_weight_ = alpha; }
  double clusterWeight() const { return cluster_weight_; }

  double skewPenalty(double target_a, double target_b) const;
  double combinedDistance(double xa,
                          double ya,
                          double target_a,
                          double xb,
                          double yb,
                          double target_b) const;

  // Deterministic 3D (x, y, alpha * target_latency) greedy sink clustering
  // bounded by max_cluster_size. Useful both as a CCD pre-clustering reference
  // and for unit verification of skew separation.
  std::vector<std::vector<uint32_t>> partitionBySkewSimilarity(
      const std::vector<SinkEntry>& sinks,
      uint32_t max_cluster_size) const;

  double maxIntraClusterSkewSpread(
      const std::vector<SinkEntry>& sinks,
      const std::vector<std::vector<uint32_t>>& clusters) const;

 private:
  std::unordered_map<uint32_t, double> targets_by_id_;
  double cluster_weight_ = 0.0;
};

}  // namespace cts
