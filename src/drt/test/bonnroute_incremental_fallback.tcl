# Incremental BonnRoute must prepare cross-worker routing for excluded NDR nets.
source "helpers.tcl"
set test_name bonnroute_incremental_fallback

read_lef Nangate45/Nangate45_tech.lef
read_lef Nangate45/Nangate45_stdcell.lef
read_def ta_ap_aligned.def
read_guides ta_ap_aligned.route_guide

# This net spans several worker windows. The other net keeps initial routing
# so each ECO call takes the incremental BonnRoute path.
create_ndr -name FALLBACK_NDR -spacing {*1} -width {*1}
assign_ndr -ndr FALLBACK_NDR -net net_M2
set_bonnroute_dr_param profile 0
set_bonnroute_dr_param offtrack_access 0
set_bonnroute_dr_param postprocess 0
set_bonnroute_dr_param incremental 1
# Every incremental call checks that the routing space covers the design routing.
set_bonnroute_dr_param incremental_check 2
# NDR nets left to FlexDR (route_ndr_nets 0) exercise the fallback path.
set_bonnroute_dr_param route_ndr_nets 0
set_bonnroute_dr_param cleanup_incremental_attempts 1
set_debug_level DRT bonnroute_cleanup_worker 1

# The cap applies to the first clean-up only. Check the actual workers:
# the ECO still needs the full strategy budget for the excluded net.
proc route_and_check_budget { expected } {
  tee -variable log { detailed_route -bonnroute -verbose 0 }
  set budgets {}
  foreach line [split $log "\n"] {
    if { [regexp {worker iter 0 .*maze_end_iter (\d+)} $line -> budget] } {
      lappend budgets $budget
    }
  }
  if { [lsort -unique $budgets] ne $expected } {
    error "Expected iteration 0 budget $expected, got: $budgets"
  }
}

route_and_check_budget 1

set_bonnroute_dr_param native_closure 1
foreach resident {1 0} {
  set_bonnroute_dr_param incremental_resident $resident
  set net [[ord::get_db_block] findNet net_M2]
  odb::dbWire_destroy [$net getWire]
  route_and_check_budget 3
  if { [$net getWire] eq "NULL" } {
    error "NDR fallback net was not routed (resident=$resident)"
  }
  if { [detailed_route_num_drvs] != 0 } {
    error "NDR fallback routing has DRC violations (resident=$resident)"
  }
}

puts "pass"
