# Clean initial and ECO routing must pass the full checker without a
# FlexDR search. An excluded net must not be accepted as a clean ECO.
source "helpers.tcl"
read_lef Nangate45/Nangate45_tech.lef
read_lef Nangate45/Nangate45_stdcell.lef
read_def ta_ap_aligned.def
read_guides ta_ap_aligned.route_guide

set_bonnroute_profile 2013-improved
set_bonnroute_dr_param offtrack_access 0
set_bonnroute_dr_param postprocess 0
set_bonnroute_dr_param incremental 1
set_bonnroute_dr_param conflict_passes 2
set_bonnroute_dr_param joint_repair 4
set_bonnroute_dr_param joint_augment 4
set_bonnroute_dr_param joint_pin_radius 6
set_bonnroute_dr_param repair_markers 1
set_bonnroute_dr_param native_closure 2

proc check_native {} {
  tee -variable log { detailed_route -bonnroute -verbose 0 }
  if { ![string match "*skipping FlexDR search*" $log]
       || [detailed_route_num_drvs] != 0 || ![design_is_routed] } {
    error "BonnRoute did not close the design"
  }
}
check_native
set net [[ord::get_db_block] findNet net_M2]
odb::dbWire_destroy [$net getWire]
check_native

create_ndr -name FALLBACK_NDR -spacing {*1} -width {*1}
assign_ndr -ndr FALLBACK_NDR -net net_M2
set_bonnroute_dr_param route_ndr_nets 0
odb::dbWire_destroy [$net getWire]
if { ![catch { detailed_route -bonnroute -verbose 0 } message]
     || ![string match "*DRT-9171*" $message] || [$net getWire] ne "NULL" } {
  error "Strict routing must reject an excluded net: $message"
}
puts pass
