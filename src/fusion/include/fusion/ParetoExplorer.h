// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "fusion/CheckpointManager.h"

namespace ord::fusion {

struct RecipeKnobSet
{
  std::string recipe_id;
  double density_weight = 1.0;
  double timing_weight = 1.0;
  double congestion_weight = 1.0;
  double skew_cluster_weight = 0.0;
  double pin_access_weight = 1.0;
  int32_t max_patch_shift_sites = 2;
};

struct PpaMetrics
{
  double wns = 0.0;                 // Higher (less negative) is better
  double tns = 0.0;                 // Higher (less negative) is better
  double power = 0.0;               // Lower is better
  double area = 0.0;                // Lower is better
  uint32_t drc_count = 0;           // Lower is better
  double surrogate_drc_risk = 0.0;  // Lower is better
};

struct TelemetryRecord
{
  std::string recipe_id;
  std::string checkpoint_name;
  uint32_t fidelity_stage = 0;
  PpaMetrics metrics;
  double scalar_score = 0.0;  // Lower is better
  bool promoted = false;

  // Deterministic JSON object representation for agentic/RL control loops.
  std::string toJson() const;
};

// Multi-fidelity Successive-Halving Pareto explorer operating over in-memory
// CoW CheckpointManager branches.
class ParetoExplorer
{
 public:
  struct SearchConfig
  {
    uint32_t num_stages = 3;
    double halving_ratio = 0.5;
    std::string root_checkpoint = "explorer_root";
    bool restore_best_on_finish = true;
  };

  struct SearchResult
  {
    std::vector<TelemetryRecord> telemetry;
    std::vector<size_t> final_stage_indices;
    std::vector<size_t> pareto_indices;
    std::string best_recipe_id;
    std::string best_checkpoint;

    std::string telemetryJson() const;
  };

  // Callback executing fidelity stage `stage` for `recipe` on the currently
  // restored design state; returns observed PPA metrics and scalar score
  // (lower is better).
  using StageEvalFn
      = std::function<std::pair<PpaMetrics, double>(const RecipeKnobSet& recipe,
                                                    uint32_t stage)>;

  // Returns true iff `a` Pareto-dominates `b` across (wns, tns, power, area,
  // drc_count).
  static bool dominates(const PpaMetrics& a, const PpaMetrics& b);

  // Extracts sorted indices of non-dominated records from `records`.
  static std::vector<size_t> computeParetoFront(
      const std::vector<TelemetryRecord>& records);

  static SearchResult runMultiFidelitySearch(
      CheckpointManager& ckpt,
      const std::vector<RecipeKnobSet>& recipes,
      const StageEvalFn& eval_stage,
      const SearchConfig& config);

  static SearchResult runMultiFidelitySearch(
      CheckpointManager& ckpt,
      const std::vector<RecipeKnobSet>& recipes,
      const StageEvalFn& eval_stage)
  {
    return runMultiFidelitySearch(ckpt, recipes, eval_stage, SearchConfig{});
  }
};

}  // namespace ord::fusion
