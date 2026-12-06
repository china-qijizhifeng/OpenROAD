// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/ParetoExplorer.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace ord::fusion {

namespace {

std::string escapeJson(const std::string& s)
{
  std::string out;
  out.reserve(s.size() + 4);
  for (const char c : s) {
    switch (c) {
      case '"':
        out += "\\\"";
        break;
      case '\\':
        out += "\\\\";
        break;
      case '\n':
        out += "\\n";
        break;
      default:
        out.push_back(c);
        break;
    }
  }
  return out;
}

}  // namespace

std::string TelemetryRecord::toJson() const
{
  std::ostringstream oss;
  oss << std::fixed << std::setprecision(6);
  oss << "{\"recipe_id\":\"" << escapeJson(recipe_id) << "\",\"checkpoint\":\""
      << escapeJson(checkpoint_name) << "\",\"stage\":" << fidelity_stage
      << ",\"wns\":" << metrics.wns << ",\"tns\":" << metrics.tns
      << ",\"power\":" << metrics.power << ",\"area\":" << metrics.area
      << ",\"drc_count\":" << metrics.drc_count
      << ",\"surrogate_drc_risk\":" << metrics.surrogate_drc_risk
      << ",\"scalar_score\":" << scalar_score
      << ",\"promoted\":" << (promoted ? "true" : "false") << "}";
  return oss.str();
}

std::string ParetoExplorer::SearchResult::telemetryJson() const
{
  std::ostringstream oss;
  oss << "{\"best_recipe_id\":\"" << escapeJson(best_recipe_id)
      << "\",\"best_checkpoint\":\"" << escapeJson(best_checkpoint)
      << "\",\"pareto_count\":" << pareto_indices.size() << ",\"records\":[";
  for (size_t i = 0; i < telemetry.size(); ++i) {
    if (i > 0) {
      oss << ",";
    }
    oss << telemetry[i].toJson();
  }
  oss << "]}";
  return oss.str();
}

bool ParetoExplorer::dominates(const PpaMetrics& a, const PpaMetrics& b)
{
  constexpr double kEps = 1e-9;
  const bool no_worse = (a.wns >= b.wns - kEps) && (a.tns >= b.tns - kEps)
                        && (a.power <= b.power + kEps)
                        && (a.area <= b.area + kEps)
                        && (a.drc_count <= b.drc_count);
  if (!no_worse) {
    return false;
  }
  const bool strictly_better = (a.wns > b.wns + kEps) || (a.tns > b.tns + kEps)
                               || (a.power < b.power - kEps)
                               || (a.area < b.area - kEps)
                               || (a.drc_count < b.drc_count);
  return strictly_better;
}

std::vector<size_t> ParetoExplorer::computeParetoFront(
    const std::vector<TelemetryRecord>& records)
{
  std::vector<size_t> front;
  for (size_t i = 0; i < records.size(); ++i) {
    bool dominated = false;
    for (size_t j = 0; j < records.size(); ++j) {
      if (i == j) {
        continue;
      }
      if (dominates(records[j].metrics, records[i].metrics)) {
        dominated = true;
        break;
      }
    }
    if (!dominated) {
      front.push_back(i);
    }
  }
  return front;
}

ParetoExplorer::SearchResult ParetoExplorer::runMultiFidelitySearch(
    CheckpointManager& ckpt,
    const std::vector<RecipeKnobSet>& recipes,
    const StageEvalFn& eval_stage,
    const SearchConfig& config)
{
  SearchResult result;
  if (recipes.empty() || !eval_stage || config.num_stages == 0u) {
    return result;
  }

  ckpt.saveCheckpoint(config.root_checkpoint);

  struct ActiveBranch
  {
    RecipeKnobSet recipe;
    std::string checkpoint;
    size_t last_record_idx = 0;
  };

  std::vector<ActiveBranch> active;
  active.reserve(recipes.size());
  for (const RecipeKnobSet& r : recipes) {
    active.push_back({r, config.root_checkpoint, 0});
  }

  const double ratio = std::clamp(config.halving_ratio, 0.1, 1.0);

  for (uint32_t stage = 0u; stage < config.num_stages; ++stage) {
    std::vector<size_t> stage_record_indices;
    stage_record_indices.reserve(active.size());

    for (ActiveBranch& br : active) {
      const std::string parent_ckpt = br.checkpoint;
      ckpt.restoreCheckpoint(parent_ckpt);

      const auto [metrics, score] = eval_stage(br.recipe, stage);
      const std::string next_ckpt
          = br.recipe.recipe_id + "_s" + std::to_string(stage);
      ckpt.saveCheckpoint(next_ckpt, parent_ckpt);

      TelemetryRecord rec;
      rec.recipe_id = br.recipe.recipe_id;
      rec.checkpoint_name = next_ckpt;
      rec.fidelity_stage = stage;
      rec.metrics = metrics;
      rec.scalar_score = score;
      rec.promoted = false;

      const size_t rec_idx = result.telemetry.size();
      result.telemetry.push_back(std::move(rec));
      stage_record_indices.push_back(rec_idx);
      br.checkpoint = next_ckpt;
      br.last_record_idx = rec_idx;
    }

    // Deterministic ranking of active branches by scalar score, DRC, WNS, ID.
    std::sort(active.begin(),
              active.end(),
              [&](const ActiveBranch& a, const ActiveBranch& b) {
                const TelemetryRecord& ra = result.telemetry[a.last_record_idx];
                const TelemetryRecord& rb = result.telemetry[b.last_record_idx];
                return std::make_tuple(ra.scalar_score,
                                       ra.metrics.drc_count,
                                       -ra.metrics.wns,
                                       ra.recipe_id)
                       < std::make_tuple(rb.scalar_score,
                                         rb.metrics.drc_count,
                                         -rb.metrics.wns,
                                         rb.recipe_id);
              });

    if (stage + 1u < config.num_stages) {
      const size_t keep = std::max<size_t>(
          1u,
          static_cast<size_t>(
              std::ceil(static_cast<double>(active.size()) * ratio)));
      for (size_t i = 0; i < keep && i < active.size(); ++i) {
        result.telemetry[active[i].last_record_idx].promoted = true;
      }
      for (size_t i = keep; i < active.size(); ++i) {
        ckpt.dropCheckpoint(active[i].checkpoint);
      }
      if (keep < active.size()) {
        active.resize(keep);
      }
    } else {
      result.final_stage_indices = stage_record_indices;
      if (!active.empty()) {
        result.telemetry[active.front().last_record_idx].promoted = true;
        result.best_recipe_id = active.front().recipe.recipe_id;
        result.best_checkpoint = active.front().checkpoint;
      }
    }
  }

  // Extract Pareto frontier over final-stage telemetry records.
  std::vector<TelemetryRecord> final_records;
  final_records.reserve(result.final_stage_indices.size());
  for (const size_t idx : result.final_stage_indices) {
    final_records.push_back(result.telemetry[idx]);
  }
  const std::vector<size_t> local_front = computeParetoFront(final_records);
  for (const size_t li : local_front) {
    result.pareto_indices.push_back(result.final_stage_indices[li]);
  }

  if (config.restore_best_on_finish && !result.best_checkpoint.empty()) {
    ckpt.restoreCheckpoint(result.best_checkpoint);
  }
  return result;
}

}  // namespace ord::fusion
