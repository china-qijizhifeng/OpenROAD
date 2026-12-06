# SPDX-License-Identifier: BSD-3-Clause
# W5-B Experiment 1: Same-CTS-checkpoint fair router & signoff alignment.
# Env vars:
#   MODE           = score_final | route_from_cts
#   DEF_FILE       = path to cts.def or final.def
#   SDC_FILE       = path to final.sdc
#   THREADS        = thread count (default 4)
#   USE_BONNROUTE  = 1 (default 1)
#   USE_TRACK_ASSIGN = 0|1
#   OUT_JSON       = path to output JSON
#   OUT_DEF        = optional output routed DEF

set mode [expr {[info exists ::env(MODE)] ? $::env(MODE) : "score_final"}]
set def_file $::env(DEF_FILE)
set sdc_file $::env(SDC_FILE)
set threads [expr {[info exists ::env(THREADS)] ? $::env(THREADS) : 4}]
set use_br [expr {[info exists ::env(USE_BONNROUTE)] ? $::env(USE_BONNROUTE) : 1}]
set out_json [expr {[info exists ::env(OUT_JSON)] ? $::env(OUT_JSON) : ""}]
set out_def [expr {[info exists ::env(OUT_DEF)] ? $::env(OUT_DEF) : ""}]

set script_dir [file dirname [file normalize [info script]]]
source "$script_dir/qor_metrics.tcl"

# Assumes CWD is OpenROAD/test
source "helpers.tcl"
source "flow_helpers.tcl"
source "sky130hd/sky130hd.vars"

set_thread_count $threads
read_libraries
read_def $def_file
read_sdc $sdc_file
set_propagated_clock [all_clocks]

source $layer_rc_file
set_wire_rc -signal -layer $wire_rc_layer
set_wire_rc -clock -layer $wire_rc_layer_clk
set_dont_use $dont_use

foreach layer_adjustment $global_routing_layer_adjustments {
  lassign $layer_adjustment layer adjustment
  set_global_routing_layer_adjustment $layer $adjustment
}
set_routing_layers -signal $global_routing_layers -clock $global_routing_clock_layers

if { $mode eq "route_from_cts" } {
  set t0 [clock milliseconds]
  pin_access
  set t_pa [expr {([clock milliseconds] - $t0) / 1000.0}]

  set t1 [clock milliseconds]
  if { $use_br } {
    global_route -bonnroute -congestion_iterations 100 -verbose
  } else {
    global_route -congestion_iterations 100 -verbose
  }
  set t_gr [expr {([clock milliseconds] - $t1) / 1000.0}]

  set t2 [clock milliseconds]
  check_antennas
  set t_ant_gr [expr {([clock milliseconds] - $t2) / 1000.0}]

  set t3 [clock milliseconds]
  if { $use_br } {
    detailed_route -bonnroute -verbose 0 \
      -output_drc [make_result_file "same_cts_drc.rpt"] \
      -output_maze [make_result_file "same_cts_maze.log"]
  } else {
    detailed_route -no_pin_access -verbose 0 \
      -output_drc [make_result_file "same_cts_drc.rpt"] \
      -output_maze [make_result_file "same_cts_maze.log"]
  }
  set t_dr1 [expr {([clock milliseconds] - $t3) / 1000.0}]

  set t4 [clock milliseconds]
  set repair_iters 0
  set prev_sig ""
  while { [check_antennas] && $repair_iters < 5 } {
    set sig [ant::antenna_violation_signature]
    if { $sig eq $prev_sig } { break }
    set prev_sig $sig
    repair_antennas
    if { $use_br } {
      detailed_route -bonnroute -no_pin_access -verbose 0 \
        -output_drc [make_result_file "same_cts_ant_drc.rpt"] \
        -output_maze [make_result_file "same_cts_ant_maze.log"]
    } else {
      detailed_route -no_pin_access -verbose 0 \
        -output_drc [make_result_file "same_cts_ant_drc.rpt"] \
        -output_maze [make_result_file "same_cts_ant_maze.log"]
    }
    incr repair_iters
  }
  check_antennas
  set t_ant_dr [expr {([clock milliseconds] - $t4) / 1000.0}]
  set t_total [expr {([clock milliseconds] - $t0) / 1000.0}]
  puts "SAME_CTS_TIMING pa_s=[format %.2f $t_pa] gr_s=[format %.2f $t_gr] ant_gr_s=[format %.2f $t_ant_gr] dr1_s=[format %.2f $t_dr1] ant_dr_s=[format %.2f $t_ant_dr] route_total_s=[format %.2f $t_total]"

  if { $out_def ne "" } {
    write_def $out_def
  }
}

# Unified OpenRCX 3D extraction + OpenSTA scoring
define_process_corner -ext_model_index 0 X
extract_parasitics -ext_model_file $rcx_rules_file
set spef_tmp [make_result_file "same_cts_score.spef"]
write_spef $spef_tmp
read_spef $spef_tmp

flasheda_qor::collect_metrics $mode $out_json
