// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Timing attributes of nets handed from OpenSTA / global routing to
// BonnRoute global and detailed routing (Held et al., TCAD 2018; Gester et
// al., TODAES 2013, Sec. 2.1, 4.2, 5.1).
//
// Each annotated net carries an odb::dbStringProperty named kTimingProperty
// whose value encodeNetTiming() produced:
//   "v1 <slack_s> <criticality> <weight> <min_layer>"
// where:
//  - slack_s is the net's OpenSTA setup slack in seconds (negative =
//  violating),
//  - criticality is in [0, 1] (1.0 = most critical, 0.0 = non-critical),
//  - weight >= 0 is the net's capacitance weight for timing-driven extra space,
//  - min_layer is the optional recommended 1-based routing level (0 = none).
//
// Header-only and free of odb so that drt can include it alone.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace grt::bonnroute {

inline constexpr const char* kTimingProperty = "bonnroute_timing";
inline constexpr double kUnconstrainedSlack = 1e20;

struct NetTimingInfo
{
  double slack = 0.0;        // seconds (OpenSTA max setup slack)
  double criticality = 0.0;  // [0, 1], 1 = most critical
  double weight = 0.0;       // capacitance weight >= 0
  int min_layer = 0;         // recommended 1-based routing level (0 = none)

  bool operator==(const NetTimingInfo& other) const = default;
};

struct TimingNetInput
{
  int id = 0;
  double slack = 0.0;  // seconds; >= kUnconstrainedSlack means unconstrained
  bool is_clock = false;
};

struct TimingWeightConfig
{
  // Top fraction of constrained signal nets marked critical (0 = use margin
  // or negative slack only).
  double critical_share = 0.10;
  // Extra slack margin in picoseconds above max(0, worst_slack).
  double slack_margin_ps = 0.0;
  // Criticality-to-weight exponent: weight = criticality ^ weight_exponent.
  double weight_exponent = 2.0;
  // Capacitance weight assigned to clock nets (0 disables clock weighting).
  double clock_weight = 1.0;
  // Recommended 1-based minimum routing level for critical signal nets (0 =
  // unspecified).
  int critical_min_layer = 0;
};

// "v1 slack criticality weight min_layer".
inline std::string encodeNetTiming(const NetTimingInfo& info)
{
  char buffer[128];
  std::snprintf(buffer,
                sizeof(buffer),
                "v1 %.9g %.6f %.6f %d",
                info.slack,
                info.criticality,
                info.weight,
                info.min_layer);
  return std::string(buffer);
}

// Returns false (and resets `info`) for an unknown or malformed format.
inline bool decodeNetTiming(const std::string& text, NetTimingInfo& info)
{
  info = NetTimingInfo{};
  if (text.rfind("v1 ", 0) != 0) {
    return false;
  }
  const char* p = text.c_str() + 3;
  char* end = nullptr;
  const double slack = std::strtod(p, &end);
  if (end == p || *end != ' ') {
    return false;
  }
  p = end + 1;
  const double criticality = std::strtod(p, &end);
  if (end == p || *end != ' ') {
    return false;
  }
  p = end + 1;
  const double weight = std::strtod(p, &end);
  if (end == p || *end != ' ') {
    return false;
  }
  p = end + 1;
  const long min_layer = std::strtol(p, &end, 10);
  if (end == p || *end != '\0') {
    return false;
  }
  if (!std::isfinite(slack) || !std::isfinite(criticality)
      || !std::isfinite(weight)) {
    return false;
  }
  info.slack = slack;
  info.criticality = std::clamp(criticality, 0.0, 1.0);
  info.weight = std::max(0.0, weight);
  info.min_layer = std::max(0, static_cast<int>(min_layer));
  return true;
}

// Computes per-net timing criticality and capacitance weights in the same
// index order as `nets`. Ties in slack are broken deterministically by `id`.
inline std::vector<NetTimingInfo> computeNetTimingWeights(
    const std::vector<TimingNetInput>& nets,
    const TimingWeightConfig& config)
{
  std::vector<NetTimingInfo> out(nets.size());
  std::vector<size_t> signal_indices;
  signal_indices.reserve(nets.size());
  for (size_t i = 0; i < nets.size(); i++) {
    const TimingNetInput& n = nets[i];
    if (n.is_clock) {
      out[i].slack = (std::isfinite(n.slack) && n.slack < kUnconstrainedSlack)
                         ? n.slack
                         : 0.0;
      if (config.clock_weight > 0.0) {
        out[i].criticality = 1.0;
        out[i].weight = config.clock_weight;
      }
      continue;
    }
    if (std::isfinite(n.slack) && n.slack < kUnconstrainedSlack) {
      out[i].slack = n.slack;
      signal_indices.push_back(i);
    } else {
      out[i].slack = kUnconstrainedSlack;
    }
  }
  if (signal_indices.empty()) {
    return out;
  }
  std::ranges::sort(signal_indices, [&](size_t a, size_t b) {
    if (nets[a].slack != nets[b].slack) {
      return nets[a].slack < nets[b].slack;
    }
    return nets[a].id < nets[b].id;
  });
  const double worst_slack = nets[signal_indices.front()].slack;
  const bool has_share = config.critical_share > 0.0;
  const bool has_margin = config.slack_margin_ps > 0.0;
  size_t share_count = 0;
  double share_cut = worst_slack;
  if (has_share) {
    const double clamped_share = std::clamp(config.critical_share, 0.0, 1.0);
    share_count = std::clamp(
        static_cast<size_t>(std::ceil(signal_indices.size() * clamped_share)),
        size_t{1},
        signal_indices.size());
    share_cut = nets[signal_indices[share_count - 1]].slack;
  }
  const double margin_cut
      = std::max(0.0, worst_slack) + config.slack_margin_ps * 1e-12;
  double cutoff_slack = 0.0;
  if (has_share && has_margin) {
    cutoff_slack = std::max(share_cut, margin_cut);
  } else if (has_share) {
    cutoff_slack = share_cut;
  } else if (has_margin) {
    cutoff_slack = margin_cut;
  } else {
    cutoff_slack = 0.0;
  }
  const double span = cutoff_slack - worst_slack;
  const double exponent = std::max(0.0, config.weight_exponent);
  for (size_t rank = 0; rank < signal_indices.size(); rank++) {
    const size_t idx = signal_indices[rank];
    const double slack = nets[idx].slack;
    bool selected = false;
    if (has_share && !has_margin) {
      selected = rank < share_count;
    } else if (has_share && has_margin) {
      selected = (rank < share_count) || (slack <= margin_cut);
    } else if (has_margin) {
      selected = slack <= margin_cut;
    } else {
      selected = slack < 0.0;
    }
    if (!selected) {
      continue;
    }
    double crit = 1.0;
    if (span > 1e-15) {
      const double raw = std::clamp((cutoff_slack - slack) / span, 0.0, 1.0);
      crit = 0.05 + 0.95 * raw;
    }
    out[idx].criticality = crit;
    out[idx].weight = std::pow(crit, exponent);
    out[idx].min_layer = std::max(0, config.critical_min_layer);
  }
  return out;
}

}  // namespace grt::bonnroute
