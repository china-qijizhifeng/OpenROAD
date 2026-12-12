// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "BonnRoute.h"

#include <algorithm>
#include <string>

namespace grt {

void BonnRouteParams::applyProfile(const int which)
{
  profile = (which == 1 || which == 2) ? which : 0;
  // Both: Algorithm 2 with t = 125, epsilon = 1 (Sec. 2.3), pin vertex
  // sets (Sec. 2.1) and the Sec. 2.5 capacity estimate, goal-oriented
  // Dijkstra in the oracle (Sec. 2.2).
  phases = 125;
  epsilon = 1.0;
  pin_sets = true;
  capacity_model = 1;
  goal_orientation = 1;
  gcell_scale = 1;
  if (profile >= 1) {
    // 2013-reimpl and 2021 (the 2021 paper changes DR only): goal orientation
    // with landmarks (Sec. 2.2), volatility-tolerant concurrent price
    // updates (Sec. 2.3) and the extra space assignment with power and
    // yield resources (Sec. 2.1, Fig. 1).
    landmarks = 8;
    concurrent_prices = true;
    extra_space = true;
  } else {
    // 2013-improved: the l1 bound (faster than landmarks here) and
    // deterministic frozen-price batches; extra space stays off until it
    // has been measured.
    landmarks = 0;
    concurrent_prices = false;
    extra_space = false;
  }
}

const char* BonnRouteParams::profileName() const
{
  return profile == 2 ? "2021"
                      : (profile == 1 ? "2013-reimpl" : "2013-improved");
}

bool BonnRouteParams::set(const std::string& name, const double value)
{
  if (name == "profile") {
    applyProfile(static_cast<int>(value));
  } else if (name == "phases") {
    phases = std::max(1, static_cast<int>(value));
  } else if (name == "epsilon") {
    epsilon = value;
  } else if (name == "reuse_tolerance") {
    reuse_tolerance = value;
  } else if (name == "objective_slack") {
    objective_slack = value;
  } else if (name == "wire_weight") {
    wire_weight = value;
  } else if (name == "via_weight") {
    via_weight = value;
  } else if (name == "margin") {
    margin = static_cast<int>(value);
  } else if (name == "margin_ratio") {
    margin_ratio = value;
  } else if (name == "min_capacity") {
    min_capacity = value;
  } else if (name == "batch_size") {
    batch_size = std::max(1, static_cast<int>(value));
  } else if (name == "threads") {
    threads = std::max(1, static_cast<int>(value));
  } else if (name == "seed") {
    seed = static_cast<unsigned>(value);
  } else if (name == "repair_passes") {
    repair_passes = static_cast<int>(value);
  } else if (name == "overflow_passes") {
    overflow_passes = std::clamp(static_cast<int>(value), 0, 16);
  } else if (name == "objective_polish_passes") {
    objective_polish_passes = std::max(0, static_cast<int>(value));
  } else if (name == "pin_sets") {
    pin_sets = value != 0.0;
  } else if (name == "full_graph") {
    full_graph = value != 0.0;
  } else if (name == "maze_cleanup") {
    maze_cleanup = value != 0.0;
  } else if (name == "native_only") {
    native_only = value != 0.0;
  } else if (name == "capacity_model") {
    capacity_model = std::clamp(static_cast<int>(value), 0, 1);
  } else if (name == "capacity_single_tile") {
    capacity_single_tile = value != 0.0;
  } else if (name == "capacity_intra_tile") {
    capacity_intra_tile = value != 0.0;
  } else if (name == "capacity_stacked_vias") {
    capacity_stacked_vias = value != 0.0;
  } else if (name == "capacity_blockage_extension") {
    capacity_blockage_extension = std::max(0.0, value);
  } else if (name == "capacity_single_tile_layers") {
    capacity_single_tile_layers = std::max(1, static_cast<int>(value));
  } else if (name == "capacity_single_tile_margin") {
    capacity_single_tile_margin = std::max(0.0, value);
  } else if (name == "capacity_parallel_single_tile") {
    capacity_parallel_single_tile = value != 0.0;
  } else if (name == "compare_cugr_capacity") {
    compare_cugr_capacity = value != 0.0;
  } else if (name == "early_stop") {
    early_stop = value != 0.0;
  } else if (name == "min_phases") {
    min_phases = std::max(1, static_cast<int>(value));
  } else if (name == "stop_max_load") {
    stop_max_load = std::max(0.0, value);
  } else if (name == "stop_call_ratio") {
    stop_call_ratio = std::clamp(value, 0.0, 1.0);
  } else if (name == "stop_load_tol") {
    stop_load_tol = std::max(0.0, value);
  } else if (name == "stop_patience") {
    stop_patience = std::max(1, static_cast<int>(value));
  } else if (name == "adapt_objective") {
    adapt_objective = value != 0.0;
  } else if (name == "goal_target_boxes") {
    goal_target_boxes = value != 0.0;
  } else if (name == "goal_orientation") {
    goal_orientation = std::clamp(static_cast<int>(value), 0, 1);
  } else if (name == "landmarks") {
    landmarks = std::clamp(static_cast<int>(value), 0, 64);
  } else if (name == "landmark_refresh") {
    landmark_refresh = std::max(1, static_cast<int>(value));
  } else if (name == "goal_check") {
    goal_check = value != 0.0;
  } else if (name == "concurrent_prices") {
    concurrent_prices = value != 0.0;
  } else if (name == "gcell_scale") {
    gcell_scale = std::clamp(static_cast<int>(value), 1, 64);
  } else if (name == "fine_guides") {
    fine_guides = value != 0.0;
  } else if (name == "coarse_scale") {
    const int scale = std::clamp(static_cast<int>(value), 1, 64);
    gcell_scale = scale;
    fine_guides = scale > 1;
  } else if (name == "incremental_bonnroute") {
    incremental_bonnroute = value != 0.0;
  } else if (name == "incremental_phases") {
    incremental_phases = std::max(1, static_cast<int>(value));
  } else if (name == "extra_space") {
    extra_space = value != 0.0;
  } else if (name == "extra_space_step") {
    extra_space_step = std::max(0.0, value);
  } else if (name == "extra_space_max") {
    extra_space_max = std::max(0.0, value);
  } else if (name == "power_target") {
    power_target = value;
  } else if (name == "yield_target") {
    yield_target = value;
  } else if (name == "coupling_fraction") {
    coupling_fraction = std::clamp(value, 0.0, 1.0);
  } else if (name == "resource_adapt") {
    resource_adapt = value != 0.0;
  } else if (name == "timing_extra_space") {
    timing_extra_space = value != 0.0;
  } else if (name == "timing_target") {
    timing_target = value;
  } else if (name == "timing_critical_share") {
    timing_critical_share = std::clamp(value, 0.0, 1.0);
  } else if (name == "timing_slack_margin_ps") {
    timing_slack_margin_ps = std::max(0.0, value);
  } else if (name == "timing_weight_exponent") {
    timing_weight_exponent = std::max(0.0, value);
  } else if (name == "timing_clock_weight") {
    timing_clock_weight = std::max(0.0, value);
  } else if (name == "timing_export") {
    timing_export = value != 0.0;
  } else if (name == "verbose") {
    verbose = value != 0.0;
  } else {
    return false;
  }
  return true;
}

}  // namespace grt
