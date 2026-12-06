# SPDX-License-Identifier: BSD-3-Clause
# Unified E2E QoR Closure flow driver (supports baseline, m1, m2, m3, m4).
# Env vars:
#   DESIGN         = jpeg_sky130hd | ibex_sky130hd | aes_nangate45 | aes_asap7
#   QOR_MODE       = baseline | m1 | m2 | m3 | m4
#   THREADS        = 4 | 8 (default 8)
#   USE_BONNROUTE  = 0 | 1 (default 1)
#   OUT_JSON       = path to output JSON
#   RESULTS_DIR    = results directory

set design_cfg [expr {[info exists ::env(DESIGN)] ? $::env(DESIGN) : "ibex_sky130hd"}]
set qor_mode   [expr {[info exists ::env(QOR_MODE)] ? $::env(QOR_MODE) : "baseline"}]
set threads    [expr {[info exists ::env(THREADS)] ? $::env(THREADS) : 8}]
set use_br     [expr {[info exists ::env(USE_BONNROUTE)] ? $::env(USE_BONNROUTE) : 1}]
set out_json   [expr {[info exists ::env(OUT_JSON)] ? $::env(OUT_JSON) : ""}]

set script_dir [file dirname [file normalize [info script]]]
source "$script_dir/qor_metrics.tcl"

# Override cpu_count to match THREADS
rename ::cpu_count ::__orig_cpu_count
proc ::cpu_count {} "return $threads"

source "helpers.tcl"
source "flow_helpers.tcl"

# Load design parameters matching test/<design_cfg>.tcl
switch -- $design_cfg {
  "jpeg_sky130hd" {
    source "sky130hd/sky130hd.vars"
    set design "jpeg"
    set top_module "jpeg_encoder"
    set synth_verilog "jpeg_sky130hd.v"
    set sdc_file "jpeg_sky130hd.sdc"
    set die_area {0 0 1500 1500}
    set core_area {10 10 1490 1490}
    set slew_margin 20
    set cap_margin 20
    set global_place_density 0.5
  }
  "ibex_sky130hd" {
    source "sky130hd/sky130hd.vars"
    set design "ibex"
    set top_module "ibex_core"
    set synth_verilog "ibex_sky130hd.v"
    set sdc_file "ibex_sky130hd.sdc"
    set die_area {0 0 800 800}
    set core_area {10 10 790 790}
    set slew_margin 30
    set cap_margin 25
    set global_place_density 0.5
  }
  "aes_nangate45" {
    source "Nangate45/Nangate45.vars"
    set design "aes"
    set top_module "aes_cipher_top"
    set synth_verilog "aes_nangate45.v"
    set sdc_file "aes_nangate45.sdc"
    set die_area {0 0 1020 920.8}
    set core_area {10 12 1010 911.2}
    set cap_margin 20
  }
  "aes_asap7" {
    source "asap7/asap7.vars"
    set design "aes"
    set top_module "aes_cipher_top"
    set synth_verilog "aes_asap7.v"
    set sdc_file "aes_asap7.sdc"
    set die_area {0.0 0.0 68.746 68.746}
    set core_area {2.052 2.160 66.744 66.690}
  }
  default {
    error "Unknown DESIGN=$design_cfg"
  }
}

proc stage_run { name body } {
  set t0 [clock milliseconds]
  uplevel 1 $body
  set dt [expr {([clock milliseconds] - $t0) / 1000.0}]
  puts [format "STAGE_TIMER %-28s %.3f s" $name $dt]
}

set flow_t0 [clock milliseconds]

stage_run "init_floorplan_pdn" {
  read_libraries
  read_verilog $synth_verilog
  link_design $top_module
  read_sdc $sdc_file
  set_thread_count $threads
  initialize_floorplan -site $site -die_area $die_area -core_area $core_area
  source $tracks_file
  remove_buffers
  if { $pre_placed_macros_file != "" } { source $pre_placed_macros_file }
  if { [have_macros] } {
    lassign $macro_place_halo halo_x halo_y
    set_macro_base_halo $halo_x $halo_y
    set report_dir [make_result_file ${design}_${platform}_rtlmp]
    rtl_macro_placer -report_directory $report_dir
  }
  eval tapcell $tapcell_args
  source $pdn_cfg
  pdngen
}

foreach layer_adjustment $global_routing_layer_adjustments {
  lassign $layer_adjustment layer adjustment
  set_global_routing_layer_adjustment $layer $adjustment
}
set_routing_layers -signal $global_routing_layers -clock $global_routing_clock_layers
set_macro_extension 2

# Feature gates by milestone
set enable_m1 [expr {$qor_mode in {"m1" "m2" "m3" "m4"}}]
set enable_m2 [expr {$qor_mode in {"m2" "m3" "m4"}}]
set enable_m3 [expr {$qor_mode in {"m3" "m4"}}]
set enable_m4 [expr {$qor_mode in {"m4"}}]

set gpl_extra_args {}
if { $enable_m1 } {
  set cap [expr {[info exists ::env(COMPACT_DENSITY_CAP)] ? $::env(COMPACT_DENSITY_CAP) : 0.52}]
  set cong_w [expr {[info exists ::env(GPL_CONG_WEIGHT)] ? $::env(GPL_CONG_WEIGHT) : 0.30}]
  set pa_w   [expr {[info exists ::env(GPL_PA_WEIGHT)] ? $::env(GPL_PA_WEIGHT) : 0.25}]
  # Replace blind uniform 8-site padding on sky130hd with surgical congestion+PA fields
  if { $platform eq "sky130hd" } {
    set global_place_pad 2
    set detail_place_pad 1
  }
  lappend gpl_extra_args -compact_density_cap $cap -congestion_field_weight $cong_w -pin_access_risk_weight $pa_w
}

stage_run "gpl_skip_io" {
  global_placement -density $global_place_density \
    -pad_left $global_place_pad -pad_right $global_place_pad -skip_io {*}$gpl_extra_args
}
stage_run "place_pins" {
  place_pins -hor_layers $io_placer_hor_layer -ver_layers $io_placer_ver_layer
}
stage_run "gpl_routability" {
  global_placement -routability_driven -density $global_place_density \
    -pad_left $global_place_pad -pad_right $global_place_pad {*}$gpl_extra_args
}

source $layer_rc_file
set_wire_rc -signal -layer $wire_rc_layer
set_wire_rc -clock -layer $wire_rc_layer_clk
set_dont_use $dont_use
estimate_parasitics -placement

stage_run "repair_design" {
  repair_design -slew_margin $slew_margin -cap_margin $cap_margin
  repair_tie_fanout -separation $tie_separation $tielo_port
  repair_tie_fanout -separation $tie_separation $tiehi_port
}

set_placement_padding -global -left $detail_place_pad -right $detail_place_pad
stage_run "dpl_prects" {
  detailed_placement
  if { $enable_m2 } {
    if { [info commands optimize_mirroring] ne "" } {
      catch { optimize_mirroring -pa_weight 0.5 } err
      if { $err ne "" } { optimize_mirroring }
    }
  }
}

# M2/M3: Pre-CTS Fusion setup + area recovery + Stage-1 SkewLPSolver
if { $enable_m2 } {
  stage_run "prects_fusion_opt" {
    if { $enable_m3 } {
      # Ensure DRV clean and pre-CTS setup optimization
      repair_timing -setup -phases "LEGACY FUSION"
    }
    if { $enable_m4 && [info commands syn::physical_remap] ne "" } {
      if { [sta::worst_slack -max] < 0.0 } {
        stage_run "prects_physical_remap" {
          syn::physical_remap -top_k_cones 180 -max_leaves 4 -max_cells 6 -apply
          detailed_placement
          estimate_parasitics -placement
          repair_design -slew_margin $slew_margin -cap_margin $cap_margin
          repair_timing -setup -phases "LEGACY FUSION"
        }
      }
    }
    if { $enable_m4 && [info commands fusion_pareto_explore] ne "" } {
      fusion_pareto_explore -branches 2
    } elseif { [info commands repair_area] ne "" } {
      repair_area -slack_margin 0.15
    } else {
      repair_timing -recover_power 100
    }
    detailed_placement
  }
}

# M3: Stage 1 SkewLPSolver -> ODB useful_skew_target -> Stage 2 3D CTS
stage_run "cts" {
  repair_clock_inverters
  if { $enable_m3 } {
    if { [info commands compute_skew_budget] ne "" } {
      compute_skew_budget -max_skew 150e-12 -hold_margin 50e-12 -one_sided
    }
    set cts_buf_list $cts_buffer
    if { $platform eq "sky130hd" } {
      set cts_buf_list {sky130_fd_sc_hd__clkbuf_1 sky130_fd_sc_hd__clkbuf_2 sky130_fd_sc_hd__clkbuf_4 sky130_fd_sc_hd__clkbuf_8 sky130_fd_sc_hd__clkbuf_16}
    }
    clock_tree_synthesis -root_buf $cts_buffer -buf_list $cts_buf_list \
      -sink_clustering_enable \
      -sink_clustering_max_diameter $cts_cluster_diameter \
      -skew_cluster_weight 0.35 \
      -useful_skew
  } else {
    clock_tree_synthesis -root_buf $cts_buffer -buf_list $cts_buffer \
      -sink_clustering_enable \
      -sink_clustering_max_diameter $cts_cluster_diameter
  }
  repair_clock_nets
  detailed_placement
}

set_propagated_clock [all_clocks]
estimate_parasitics -placement

stage_run "postcts_timing_opt" {
  if { $enable_m2 } {
    # Allow controlled gate cloning + FUSION phase (RelocateCell + SwapPins + Sizing)
    if { $enable_m3 } {
      set clk_period [get_property [lindex [all_clocks] 0] period]
      set setup_gb [expr {$enable_m4 ? ($clk_period * 0.04) : ($clk_period * 0.025)}]
      set hold_gb  [expr {$clk_period * 0.008}]
      repair_timing -setup -setup_margin $setup_gb -phases "LEGACY FUSION LAST_GASP"
      repair_timing -hold -hold_margin $hold_gb
    } else {
      repair_timing -phases "LEGACY FUSION LAST_GASP"
    }
    if { [info commands repair_area] ne "" } {
      repair_area -slack_margin 0.15
    }
  } else {
    repair_timing -skip_gate_cloning
  }
}

stage_run "dpl_postcts" {
  detailed_placement
  if { $enable_m2 } {
    catch { optimize_mirroring -pa_weight 0.5 }
  }
}

flasheda_qor::collect_metrics "post_dpl"

stage_run "pin_access" {
  pin_access
}

stage_run "global_route" {
  set route_guide [make_result_file ${design}_${platform}.route_guide]
  if { $use_br } {
    global_route -bonnroute -guide_file $route_guide -congestion_iterations 100 -verbose
  } else {
    global_route -guide_file $route_guide -congestion_iterations 100 -verbose
  }
}

if { $enable_m4 } {
  if { [info commands run_track_assignment] ne "" } {
    stage_run "track_assign" {
      run_track_assignment
    }
  }
  stage_run "postgrt_timing_opt" {
    set rc_c_scale [expr {$platform eq "asap7" ? 1.05 : 1.22}]
    if { [info commands set_rc_calibration_scale] ne "" } {
      set_rc_calibration_scale -cap_scale $rc_c_scale -res_scale 1.0
    }
    estimate_parasitics -global_routing
    set clk_period [get_property [lindex [all_clocks] 0] period]
    set grt_setup_gb [expr {$clk_period * 0.015}]
    set grt_hold_gb  [expr {$clk_period * 0.005}]
    if { [sta::worst_slack -max] < $grt_setup_gb || [sta::worst_slack -min] < $grt_hold_gb } {
      global_route -start_incremental
      if { [sta::worst_slack -max] < $grt_setup_gb } {
        repair_timing -setup -setup_margin $grt_setup_gb -phases "LEGACY FUSION LAST_GASP" -max_passes 4
      }
      if { [sta::worst_slack -min] < $grt_hold_gb } {
        repair_timing -hold -hold_margin $grt_hold_gb
      }
      detailed_placement
      pin_access
      global_route -end_incremental
    }
    if { [info commands set_rc_calibration_scale] ne "" } {
      set_rc_calibration_scale -reset
    }
  }
}

stage_run "ant_grt" {
  repair_antennas -iterations 5
  check_antennas
}

stage_run "detailed_route" {
  if { $use_br } {
    if { $enable_m4 } {
      set_bonnroute_dr_param layer_blocked_track_costs 1
    }
    detailed_route -bonnroute \
      -output_drc [make_result_file "${design}_${platform}_route_drc.rpt"] \
      -output_maze [make_result_file "${design}_${platform}_maze.log"] \
      -no_pin_access -verbose 0
  } else {
    detailed_route \
      -output_drc [make_result_file "${design}_${platform}_route_drc.rpt"] \
      -output_maze [make_result_file "${design}_${platform}_maze.log"] \
      -no_pin_access -verbose 0
  }
}

stage_run "ant_drt" {
  set repair_antennas_iters 0
  set previous_antenna_signature ""
  while { [check_antennas] && $repair_antennas_iters < 8 } {
    set antenna_signature [ant::antenna_violation_signature]
    if { $antenna_signature eq $previous_antenna_signature } { break }
    set previous_antenna_signature $antenna_signature
    repair_antennas
    if { $use_br } {
      detailed_route -bonnroute \
        -output_drc [make_result_file "${design}_${platform}_ant_fix_drc.rpt"] \
        -output_maze [make_result_file "${design}_${platform}_ant_fix_maze.log"] \
        -no_pin_access -verbose 0
    } else {
      detailed_route \
        -output_drc [make_result_file "${design}_${platform}_ant_fix_drc.rpt"] \
        -output_maze [make_result_file "${design}_${platform}_ant_fix_maze.log"] \
        -no_pin_access -verbose 0
    }
    incr repair_antennas_iters
  }
  check_antennas
}

# M4: OpenRCX Tier-3 Calibration + Post-Route Patch Co-ECO
set rcx_corner_defined 0
if { $enable_m4 && $rcx_rules_file ne "" } {
  stage_run "postroute_rc_cal_co_eco" {
    define_process_corner -ext_model_index 0 X
    set rcx_corner_defined 1
    extract_parasitics -ext_model_file $rcx_rules_file
    set spef_pre [make_result_file ${design}_${platform}_pre_eco.spef]
    write_spef $spef_pre
    read_spef $spef_pre
    if { [info commands calibrate_parasitics] ne "" } {
      calibrate_parasitics
    }
    set wns_max [sta::worst_slack -max]
    set wns_min [sta::worst_slack -min]
    if { $wns_max < 0.0 || $wns_min < 0.0 } {
      if { [info commands post_route_co_eco] ne "" } {
        post_route_co_eco -max_rounds 2
      }
    }
  }
}

stage_run "filler_check" {
  filler_placement $filler_cells
  check_placement -verbose
}

stage_run "rcx_sta" {
  if { $rcx_rules_file != "" } {
    if { !$rcx_corner_defined } {
      define_process_corner -ext_model_index 0 X
    }
    extract_parasitics -ext_model_file $rcx_rules_file
    set spef_file [make_result_file ${design}_${platform}.spef]
    write_spef $spef_file
    read_spef $spef_file
  } else {
    estimate_parasitics -global_routing
  }
}

set flow_dt [expr {([clock milliseconds] - $flow_t0) / 1000.0}]
puts [format "STAGE_TIMER %-28s %.3f s" "TOTAL_FLOW" $flow_dt]

flasheda_qor::collect_metrics "final_${qor_mode}" $out_json
