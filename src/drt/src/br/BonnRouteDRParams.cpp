// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BonnRouteDRParams.h"

#include <algorithm>
#include <string>

#include "br/BrCore.h"
#include "br/BrFastGrid.h"

namespace drt {

void BonnRouteDRParams::applyProfile(const int which)
{
  profile = (which == 1 || which == 2) ? which : 0;
  if (profile >= 1) {
    // 2013-reimpl: Gester et al. 2013 as written. Interval search with
    // property (ii) for vias and the Algorithm 4 tie order (Sec. 4.1),
    // rip-up sequences (Sec. 4.4), the partition sequence to its end
    // (Sec. 5.1), pi_H with the exact via bound and the blockage-aware
    // pi_P on detours (Sec. 4.1), wire spreading (Sec. 4.2).
    use_intervals = true;
    interval_via_property = true;
    interval_nearest_first = false;
    ripup = true;
    tail_batch = 0;
    potential = 4;
    spreading = true;
  } else {
    // 2013-improved: measured optimizations (vertex search, speculative
    // tail batches, unresolved nets to FlexDR), and wire spreading (Sec.
    // 4.2): without it neighbours pack densely, and signal coupling
    // capacitance (+1.4..+4.0% against FlexDR) costs setup slack.
    use_intervals = false;
    interval_via_property = true;
    interval_nearest_first = false;
    ripup = false;
    tail_batch = 32;
    tail_order = true;
    tail_pipeline = false;
    tail_lookahead = true;
    tail_retry_delay = 1;
    tail_defer_settled = 300000;
    tail_first_settled = 100000;
    tail_deferred_batch = 128;
    potential = 2;
    target_box_clustering = true;
    ray_fast_forward = true;
    pattern_fast_path = true;
    spreading = true;
  }
  partitions = true;
  critical_nets = true;
  // Sec. 3.2 / 5.1: NDR nets with their wire types in every profile. Left
  // to FlexDR, they are its largest clean-up (ibex: 17 clock nets) and, in
  // incremental calls, need track assignment.
  route_ndr_nets = true;
  component_regions = true;
  exact_future_cost = true;
  offtrack_access = true;
  postprocess = true;
  access_classes = true;
  reservations = false;
  // Sec. 5.2 incremental routing of the later detailed_route -bonnroute
  // calls (the post-antenna ECO routes), in every profile.
  incremental = true;
  if (profile == 2) {
    // 2021: the bulk routing experiment of Ahrens et al., arXiv:2111.06169
    // (Table 3) on top of 2013-reimpl: the general-model potential for every
    // search, in the interval search. Reservations (Sec. 5.2, Tables 4-6)
    // belong to incremental routing, whose input is a legal detailed
    // routing; `reservations 1` with discount 3/4 enables them separately.
    potential = 3;
    discount_numerator = 3;
    discount_denominator = 4;
  }
}

const char* BonnRouteDRParams::profileName() const
{
  return profile == 2 ? "2021"
                      : (profile == 1 ? "2013-reimpl" : "2013-improved");
}

bool BonnRouteDRParams::set(const std::string& name, const double value)
{
  const int v = static_cast<int>(value);
  if (name == "profile") {
    applyProfile(v);
  } else if (name == "via_cost") {
    via_cost = v;
  } else if (name == "jog_factor") {
    jog_factor = std::max(1, v);
  } else if (name == "layer_blocked_track_costs") {
    layer_blocked_track_costs = v != 0;
  } else if (name == "ripup_cost") {
    ripup_cost = v;
  } else if (name == "max_ripups") {
    max_ripups = v;
  } else if (name == "critical_ripup_level") {
    critical_ripup_level = std::clamp<int>(v, 1, br::kMaxRemovableLevel);
  } else if (name == "first_pass_ripup_level") {
    first_pass_ripup_level = std::clamp<int>(v, 1, br::kMaxRemovableLevel);
  } else if (name == "partial_fallback_all") {
    partial_fallback_all = v != 0;
  } else if (name == "partial_ripup") {
    partial_ripup = std::clamp(v, 0, 2);
  } else if (name == "ripup_regenerate_access") {
    ripup_regenerate_access = v != 0;
  } else if (name == "tail_regenerate_access") {
    tail_regenerate_access = std::clamp(v, 0, 2);
  } else if (name == "region_ripup_effort") {
    region_ripup_effort = std::max(0, v);
  } else if (name == "keep_partial") {
    keep_partial = v != 0;
  } else if (name == "connection_path_first") {
    connection_path_first = std::clamp(v, 0, 2);
  } else if (name == "ripup_partitions") {
    ripup_partitions = std::max(0, v);
  } else if (name == "ripup_boxes") {
    ripup_boxes = v != 0;
  } else if (name == "ripup_box_margin") {
    ripup_box_margin = std::max(0, v);
  } else if (name == "ripup_box_chunk") {
    ripup_box_chunk = std::max(1, v);
  } else if (name == "ripup_box_chunk_retry") {
    ripup_box_chunk_retry = v != 0;
  } else if (name == "ripup_box_order") {
    ripup_box_order = v != 0;
  } else if (name == "max_access_jog") {
    max_access_jog = v;
  } else if (name == "max_access_options") {
    max_access_options = std::max(1, v);
  } else if (name == "pin_cost") {
    pin_cost = v;
  } else if (name == "layer_dilation") {
    layer_dilation = v;
  } else if (name == "retry_dilation") {
    retry_dilation = v;
  } else if (name == "guide_dilation") {
    guide_dilation = std::max(0, v);
  } else if (name == "corridor_cost") {
    corridor_cost = std::max(0, v);
  } else if (name == "use_intervals") {
    use_intervals = v != 0;
  } else if (name == "ripup") {
    ripup = v != 0;
  } else if (name == "interval_via_property") {
    interval_via_property = v != 0;
  } else if (name == "interval_nearest_first") {
    interval_nearest_first = v != 0;
  } else if (name == "reservations") {
    reservations = v != 0;
  } else if (name == "discount_numerator") {
    discount_numerator = std::max(1, v);
  } else if (name == "discount_denominator") {
    discount_denominator = std::max(1, v);
  } else if (name == "reserve_min_layer") {
    reserve_min_layer = std::max(0, v);
  } else if (name == "potential") {
    potential = std::clamp(v, 0, 5);
  } else if (name == "potential_general_min_tiles") {
    potential_general_min_tiles = std::max(0, v);
  } else if (name == "target_box_clustering") {
    target_box_clustering = v != 0;
  } else if (name == "ray_fast_forward") {
    ray_fast_forward = v != 0;
  } else if (name == "pattern_fast_path") {
    pattern_fast_path = v != 0;
  } else if (name == "exact_future_cost") {
    exact_future_cost = v != 0;
  } else if (name == "potential_check") {
    potential_check = v != 0;
  } else if (name == "lef58_rules") {
    lef58_rules = v != 0;
  } else if (name == "same_net_vias") {
    same_net_vias = v != 0;
  } else if (name == "same_net_labels") {
    same_net_labels = std::clamp(v, 0, 3);
  } else if (name == "same_net_label_effort") {
    same_net_label_effort = std::max(0, v);
  } else if (name == "same_net_label_detour") {
    same_net_label_detour = std::max(0, v);
  } else if (name == "same_net_label_notch_exempt") {
    same_net_label_notch_exempt = v != 0;
  } else if (name == "notch_fill") {
    notch_fill = v != 0;
  } else if (name == "final_ripup") {
    final_ripup = v != 0;
  } else if (name == "final_ripup_max_share") {
    final_ripup_max_share = std::clamp(v, 0, 100);
  } else if (name == "final_ripup_effort") {
    final_ripup_effort = std::max(0, v);
  } else if (name == "ripup_effort_conflicts_excluded") {
    ripup_effort_conflicts_excluded = v != 0;
  } else if (name == "speculative_ripup") {
    speculative_ripup = std::clamp(v, 0, 256);
  } else if (name == "final_ripup_budget") {
    final_ripup_budget = std::max<int64_t>(0, static_cast<int64_t>(value));
  } else if (name == "potential_detour_tiles") {
    potential_detour_tiles = std::max(0, v);
  } else if (name == "critical_nets") {
    critical_nets = v != 0;
  } else if (name == "route_ndr_nets") {
    route_ndr_nets = v != 0;
  } else if (name == "fast_ndr_permille") {
    fast_ndr_permille = std::clamp(v, 0, 1000);
  } else if (name == "fast_wire_types") {
    fast_wire_types = std::clamp(v, 1, br::FastGrid::kMaxWireTypes);
  } else if (name == "tail_batch") {
    tail_batch = std::max(0, v);
  } else if (name == "tail_batch_min") {
    tail_batch_min = std::max(0, v);
  } else if (name == "tail_batch_high") {
    tail_batch_high = std::clamp(v, 0, 100);
  } else if (name == "tail_batch_low") {
    tail_batch_low = std::clamp(v, 0, 100);
  } else if (name == "tail_batch_max") {
    tail_batch_max = std::max(0, v);
  } else if (name == "tail_threads") {
    tail_threads = std::max(0, v);
  } else if (name == "tail_order") {
    tail_order = v != 0;
  } else if (name == "tail_pipeline") {
    tail_pipeline = v != 0;
  } else if (name == "tail_lookahead") {
    tail_lookahead = v != 0;
  } else if (name == "tail_retry_delay") {
    tail_retry_delay = std::max(1, v);
  } else if (name == "tail_deferred_pass") {
    tail_deferred_pass = v != 0;
  } else if (name == "tail_deferred_settled") {
    tail_deferred_settled = std::max(0, v);
  } else if (name == "tail_deferred_batch") {
    tail_deferred_batch = std::max(0, v);
  } else if (name == "tail_defer_settled") {
    tail_defer_settled = std::max(0, v);
  } else if (name == "tail_first_settled") {
    tail_first_settled = std::max(0, v);
  } else if (name == "partitions") {
    partitions = v != 0;
  } else if (name == "partition_regions") {
    partition_regions = std::max(0, v);
  } else if (name == "tail_regions") {
    tail_regions = std::max(0, v);
  } else if (name == "spread_from_extra_space") {
    spread_from_extra_space = v != 0;
  } else if (name == "spread_critical_only") {
    spread_critical_only = v != 0;
  } else if (name == "spread_critical_share") {
    spread_critical_share = std::clamp(value, 0.0, 1.0);
  } else if (name == "spread_slack_margin_ps") {
    spread_slack_margin_ps = std::max(0.0, value);
  } else if (name == "spread_critical_clocks") {
    spread_critical_clocks = v != 0;
  } else if (name == "spread_protect_critical") {
    spread_protect_critical = v != 0;
  } else if (name == "clock_min_layer") {
    clock_min_layer = std::max(0, v);
  } else if (name == "clock_layer_penalty") {
    clock_layer_penalty = std::max(0, v);
  } else if (name == "clock_layer_min_hpwl") {
    clock_layer_min_hpwl = std::max(0.0, value);
  } else if (name == "critical_min_layer") {
    critical_min_layer = std::max(0, v);
  } else if (name == "critical_layer_penalty") {
    critical_layer_penalty = std::max(0, v);
  } else if (name == "critical_layer_share") {
    critical_layer_share = std::clamp(value, 0.0, 1.0);
  } else if (name == "critical_layer_min_hpwl") {
    critical_layer_min_hpwl = std::max(0.0, value);
  } else if (name == "critical_signal_priority") {
    critical_signal_priority = std::max(0, v);
  } else if (name == "critical_signal_priority_share") {
    critical_signal_priority_share = std::clamp(value, 0.0, 1.0);
  } else if (name == "spreading") {
    spreading = v != 0;
  } else if (name == "jog_factor_low") {
    jog_factor_low = std::max(0, v);
  } else if (name == "jog_low_utilization") {
    jog_low_utilization = std::clamp(v, 0, 100);
  } else if (name == "collapse_bridges") {
    collapse_bridges = v != 0;
  } else if (name == "collapse_lower_bridges") {
    collapse_lower_bridges = v != 0;
  } else if (name == "preserve_antenna_jumpers") {
    preserve_antenna_jumpers = v != 0;
  } else if (name == "post_route_antenna_jumpers") {
    post_route_antenna_jumpers = v != 0;
  } else if (name == "multi_cut_vias") {
    multi_cut_vias = std::clamp(v, 0, 2);
  } else if (name == "spread_unidirectional") {
    spread_unidirectional = v != 0;
  } else if (name == "spread_cost") {
    spread_cost = std::max(0, v);
  } else if (name == "spread_utilization") {
    spread_utilization = std::clamp(v, 0, 1000);
  } else if (name == "component_regions") {
    component_regions = v != 0;
  } else if (name == "ripup_depth") {
    ripup_depth = std::max(0, v);
  } else if (name == "ripup_passes") {
    ripup_passes = std::max(1, v);
  } else if (name == "offtrack_access") {
    offtrack_access = v != 0;
  } else if (name == "offtrack_radius") {
    offtrack_radius = std::max(0, v);
  } else if (name == "offtrack_regenerate") {
    offtrack_regenerate = std::max(0, v);
  } else if (name == "offtrack_tau") {
    offtrack_tau = std::max(0, v);
  } else if (name == "offtrack_notch_tau") {
    offtrack_notch_tau = v != 0;
  } else if (name == "offtrack_hanan_grid") {
    offtrack_hanan_grid = v != 0;
  } else if (name == "offtrack_on_track_ties") {
    offtrack_on_track_ties = v != 0;
  } else if (name == "offtrack_pin_classes") {
    offtrack_pin_classes = v != 0;
  } else if (name == "offtrack_parallel_setup") {
    offtrack_parallel_setup = std::clamp(v, 0, 2);
  } else if (name == "offtrack_access_stats") {
    offtrack_access_stats = v != 0;
  } else if (name == "offtrack_catalogue_sample") {
    offtrack_catalogue_sample = std::max(0, v);
  } else if (name == "offtrack_access_report") {
    offtrack_access_report = std::max(0, v);
  } else if (name == "offtrack_algorithm3_fallback") {
    offtrack_algorithm3_fallback = v != 0;
  } else if (name == "offtrack_complete_selection") {
    offtrack_complete_selection = std::clamp(v, 0, 2);
  } else if (name == "access_classes") {
    access_classes = v != 0;
  } else if (name == "access_class_margin") {
    access_class_margin = std::max(0, v);
  } else if (name == "offtrack_macro_pins") {
    offtrack_macro_pins = v != 0;
  } else if (name == "access_node_limit") {
    access_node_limit = std::max(1, v);
  } else if (name == "access_track_weight") {
    access_track_weight = std::max(0, v);
  } else if (name == "access_direction_weight") {
    access_direction_weight = std::max(0, v);
  } else if (name == "access_spread_weight") {
    access_spread_weight = std::max(0, v);
  } else if (name == "postprocess") {
    postprocess = v != 0;
  } else if (name == "offtrack_from_access_points") {
    offtrack_from_access_points = v != 0;
  } else if (name == "offtrack_preferred_access_points") {
    offtrack_preferred_access_points = v != 0;
  } else if (name == "search_label_mb") {
    search_label_mb = std::max(0, v);
  } else if (name == "fast_grid_dense") {
    fast_grid_dense = v != 0;
  } else if (name == "fast_grid_memory_mb") {
    fast_grid_memory_mb = std::max(0, v);
  } else if (name == "cleanup_incremental_iterations") {
    cleanup_incremental_iterations = std::clamp(v, 0, 2);
  } else if (name == "cleanup_incremental_attempts") {
    cleanup_incremental_attempts = std::clamp(v, 0, 3);
  } else if (name == "conflict_passes") {
    conflict_passes = std::clamp(v, 0, 8);
  } else if (name == "joint_repair") {
    joint_repair = std::clamp(v, 0, 4);
  } else if (name == "joint_augment") {
    joint_augment = std::clamp(v, 0, 4);
  } else if (name == "joint_pin_radius") {
    joint_pin_radius = std::clamp(v, 0, 16);
  } else if (name == "native_closure") {
    native_closure = std::clamp(v, 0, 2);
  } else if (name == "repair_markers") {
    repair_markers = v != 0;
  } else if (name == "cleanup_check_only_workers") {
    cleanup_check_only_workers = v != 0;
  } else if (name == "partition_check") {
    partition_check = v != 0;
  } else if (name == "dependency_trace") {
    dependency_trace = v != 0;
    partition_check = partition_check || dependency_trace;
  } else if (name == "start_check") {
    start_check = std::clamp(v, 0, 1);
  } else if (name == "io_pin_area") {
    io_pin_area = v != 0;
  } else if (name == "planar_first") {
    planar_first = v != 0;
  } else if (name == "cleanup_normalize_initial_routing") {
    cleanup_normalize_initial_routing = v != 0;
  } else if (name == "cleanup_grid_workers_ahead") {
    cleanup_grid_workers_ahead = v != 0;
  } else if (name == "cleanup_reroutes_per_net") {
    cleanup_reroutes_per_net = std::clamp(v, 0, 16);
  } else if (name == "left_net_track_assignment") {
    left_net_track_assignment = v != 0;
  } else if (name == "incremental") {
    incremental = v != 0;
  } else if (name == "incremental_resident") {
    incremental_resident = v != 0;
  } else if (name == "reserve_short_pitches") {
    reserve_short_pitches = std::max(0, v);
  } else if (name == "incremental_reservations") {
    incremental_reservations = v != 0;
  } else if (name == "incremental_potential") {
    incremental_potential = std::clamp(v, 0, 4);
  } else if (name == "incremental_ripup") {
    incremental_ripup = v != 0;
  } else if (name == "incremental_diode_node") {
    incremental_diode_node = v != 0;
  } else if (name == "incremental_check") {
    incremental_check = std::clamp(v, 0, 2);
  } else if (name == "verbose") {
    verbose = v != 0;
  } else {
    return false;
  }
  return true;
}

}  // namespace drt
