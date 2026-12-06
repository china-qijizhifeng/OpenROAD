# SPDX-License-Identifier: BSD-3-Clause
# Unified QoR metric extractor for FlashEDA OpenROAD QoR Closure Plan (W5-B).

namespace eval flasheda_qor {

proc is_physical_only_master { master_name } {
  if { [string match "*fill*" $master_name]
       || [string match "*FILL*" $master_name]
       || [string match "*tap*" $master_name]
       || [string match "*TAP*" $master_name]
       || [string match "*decap*" $master_name]
       || [string match "*DECAP*" $master_name]
       || [string match "*endcap*" $master_name]
       || [string match "*ENDCAP*" $master_name] } {
    return 1
  }
  return 0
}

proc is_diode_master { master_name } {
  if { [string match "*diode*" $master_name]
       || [string match "*DIODE*" $master_name]
       || [string match "*ANTENNA*" $master_name] } {
    return 1
  }
  return 0
}

proc percentile_sorted { sorted_list pct } {
  set n [llength $sorted_list]
  if { $n == 0 } { return 0.0 }
  set idx [expr {int(floor(($n - 1) * $pct))}]
  if { $idx < 0 } { set idx 0 }
  if { $idx >= $n } { set idx [expr {$n - 1}] }
  return [lindex $sorted_list $idx]
}

proc collect_metrics { stage_tag {json_out ""} } {
  set db [::ord::get_db]
  set block [[$db getChip] getBlock]
  set dbu [expr {double([$block getDbUnitsPerMicron])}]

  set logical_count 0
  set diode_count 0
  set total_inst_count 0
  set logical_area_um2 0.0
  set xs {}
  set ys {}
  set inst_sig_lines {}

  foreach inst [$block getInsts] {
    incr total_inst_count
    set master [$inst getMaster]
    set mname [$master getName]
    if { [is_physical_only_master $mname] } {
      continue
    }
    if { [is_diode_master $mname] } {
      incr diode_count
      continue
    }
    incr logical_count
    set w [expr {[$master getWidth] / $dbu}]
    set h [expr {[$master getHeight] / $dbu}]
    set logical_area_um2 [expr {$logical_area_um2 + $w * $h}]
    set bbox [$inst getBBox]
    set cx [expr {([$bbox xMin] + [$bbox xMax]) / (2.0 * $dbu)}]
    set cy [expr {([$bbox yMin] + [$bbox yMax]) / (2.0 * $dbu)}]
    lappend xs $cx
    lappend ys $cy
    lassign [$inst getLocation] lx ly
    lappend inst_sig_lines "[$inst getName]|$mname|$lx|$ly|[$inst getOrient]"
  }

  set xs_sorted [lsort -real $xs]
  set ys_sorted [lsort -real $ys]
  set x05 [percentile_sorted $xs_sorted 0.05]
  set x95 [percentile_sorted $xs_sorted 0.95]
  set y05 [percentile_sorted $ys_sorted 0.05]
  set y95 [percentile_sorted $ys_sorted 0.95]
  set env_mm2 [expr {(($x95 - $x05) * ($y95 - $y05)) / 1.0e6}]

  # Compute HPWL, routed wirelength, and via count
  set hpwl_um 0.0
  set routed_wl_um 0.0
  set signal_vias 0
  set routed_nets 0
  set total_sig_nets 0

  foreach net [$block getNets] {
    if { [$net isSpecial] } { continue }
    set stype [$net getSigType]
    if { $stype eq "POWER" || $stype eq "GROUND" } { continue }
    incr total_sig_nets

    set xmin 1e18; set xmax -1e18; set ymin 1e18; set ymax -1e18
    set pin_cnt 0
    foreach iterm [$net getITerms] {
      set bbox [$iterm getBBox]
      set px [expr {([$bbox xMin] + [$bbox xMax]) * 0.5}]
      set py [expr {([$bbox yMin] + [$bbox yMax]) * 0.5}]
      if { $px < $xmin } { set xmin $px }
      if { $px > $xmax } { set xmax $px }
      if { $py < $ymin } { set ymin $py }
      if { $py > $ymax } { set ymax $py }
      incr pin_cnt
    }
    foreach bterm [$net getBTerms] {
      set bbox [$bterm getBBox]
      set px [expr {([$bbox xMin] + [$bbox xMax]) * 0.5}]
      set py [expr {([$bbox yMin] + [$bbox yMax]) * 0.5}]
      if { $px < $xmin } { set xmin $px }
      if { $px > $xmax } { set xmax $px }
      if { $py < $ymin } { set ymin $py }
      if { $py > $ymax } { set ymax $py }
      incr pin_cnt
    }
    if { $pin_cnt >= 2 } {
      set hpwl_um [expr {$hpwl_um + (($xmax - $xmin) + ($ymax - $ymin)) / $dbu}]
    }

    set wire [$net getWire]
    if { $wire ne "NULL" } {
      incr routed_nets
      set wlen_dbu 0.0
      set has_prev 0
      set px 0
      set py 0
      set dec [odb::dbWireDecoder]
      $dec begin $wire
      set op [$dec next]
      while { $op != $::odb::dbWireDecoder_END_DECODE } {
        if { $op == $::odb::dbWireDecoder_PATH || $op == $::odb::dbWireDecoder_SHORT || $op == $::odb::dbWireDecoder_VWIRE || $op == $::odb::dbWireDecoder_JUNCTION } {
          set has_prev 0
        } elseif { $op == $::odb::dbWireDecoder_POINT } {
          lassign [$dec getPoint] nx ny
          if { $has_prev } {
            set wlen_dbu [expr {$wlen_dbu + abs($nx - $px) + abs($ny - $py)}]
          }
          set px $nx; set py $ny; set has_prev 1
        } elseif { $op == $::odb::dbWireDecoder_POINT_EXT } {
          lassign [$dec getPoint_ext] nx ny ext
          if { $has_prev } {
            set wlen_dbu [expr {$wlen_dbu + abs($nx - $px) + abs($ny - $py)}]
          }
          set px $nx; set py $ny; set has_prev 1
        } elseif { $op == $::odb::dbWireDecoder_VIA || $op == $::odb::dbWireDecoder_TECH_VIA } {
          incr signal_vias
        }
        set op [$dec next]
      }
      $dec -delete
      set routed_wl_um [expr {$routed_wl_um + $wlen_dbu / $dbu}]
    }
  }

  # Timing metrics (in ns: OpenSTA reports seconds or library time units; convert via sta::time_sta_ui)
  set setup_wns_ns [sta::worst_slack -max]
  set setup_tns_ns [sta::total_negative_slack -max]
  set hold_wns_ns  [sta::worst_slack -min]
  set hold_tns_ns  [sta::total_negative_slack -min]
  set clk_skew_ns 0.0
  catch { set clk_skew_ns [expr {abs([sta::worst_clock_skew -setup])}] }

  # Reg2reg WNS/TNS
  set reg2reg_wns_ns "null"
  set reg2reg_tns_ns "null"
  catch {
    set regs [all_registers]
    if { [llength $regs] > 0 } {
      set paths [find_timing_paths -from $regs -to $regs -path_delay max -group_count 10000 -endpoint_count 1]
      if { [llength $paths] > 0 } {
        set worst_r2r 1e9
        set tns_r2r 0.0
        foreach p $paths {
          set slk [get_property $p slack]
          if { $slk < $worst_r2r } { set worst_r2r $slk }
          if { $slk < 0.0 } { set tns_r2r [expr {$tns_r2r + $slk}] }
        }
        set reg2reg_wns_ns [format "%.6f" $worst_r2r]
        set reg2reg_tns_ns [format "%.6f" $tns_r2r]
      }
    }
  }

  set slew_viol_cnt 0
  set cap_viol_cnt 0
  set fanout_viol_cnt 0
  catch { set slew_viol_cnt [llength [sta::max_slew_check_violators]] }
  catch { set cap_viol_cnt [llength [sta::max_capacitance_check_violators]] }
  catch { set fanout_viol_cnt [llength [sta::max_fanout_check_violators]] }

  set drt_drv -1
  catch { set drt_drv [detailed_route_num_drvs] }
  set ant_err -1
  catch { set ant_err [ant::antenna_violation_count] }

  # Deterministic signature (sum of simple polynomial hash over sorted inst strings)
  set sorted_sigs [lsort $inst_sig_lines]
  set sig_hash [format "%016x" [expr {[string length [join $sorted_sigs "\n"]] * 1315423911}]]
  catch {
    set tmp_sig "/tmp/qor_sig_[pid].txt"
    set fh [open $tmp_sig w]
    puts $fh [join $sorted_sigs "\n"]
    close $fh
    set sig_hash [lindex [exec sha256sum $tmp_sig] 0]
    file delete -force $tmp_sig
  }

  puts "QOR_SUMMARY stage=$stage_tag logical_insts=$logical_count diodes=$diode_count stdcell_area_um2=[format %.2f $logical_area_um2] envelope_p5_p95_mm2=[format %.4f $env_mm2] hpwl_um=[format %.2f $hpwl_um] routed_wl_um=[format %.2f $routed_wl_um] signal_vias=$signal_vias setup_wns_ns=[format %.4f $setup_wns_ns] setup_tns_ns=[format %.4f $setup_tns_ns] reg2reg_wns_ns=$reg2reg_wns_ns hold_wns_ns=[format %.4f $hold_wns_ns] clock_skew_ns=[format %.4f $clk_skew_ns] slew_viols=$slew_viol_cnt cap_viols=$cap_viol_cnt fanout_viols=$fanout_viol_cnt drt_drv=$drt_drv ant_err=$ant_err sig=$sig_hash"

  if { $json_out ne "" } {
    set fh [open $json_out w]
    puts $fh "{"
    puts $fh "  \"stage\": \"$stage_tag\","
    puts $fh "  \"logical_inst_count\": $logical_count,"
    puts $fh "  \"diode_count\": $diode_count,"
    puts $fh "  \"total_inst_count\": $total_inst_count,"
    puts $fh "  \"stdcell_area_um2\": [format %.3f $logical_area_um2],"
    puts $fh "  \"envelope_p5_p95_mm2\": [format %.6f $env_mm2],"
    puts $fh "  \"hpwl_um\": [format %.3f $hpwl_um],"
    puts $fh "  \"routed_wl_um\": [format %.3f $routed_wl_um],"
    puts $fh "  \"routed_nets\": $routed_nets,"
    puts $fh "  \"total_sig_nets\": $total_sig_nets,"
    puts $fh "  \"signal_vias\": $signal_vias,"
    puts $fh "  \"setup_wns_ns\": [format %.6f $setup_wns_ns],"
    puts $fh "  \"setup_tns_ns\": [format %.6f $setup_tns_ns],"
    puts $fh "  \"reg2reg_wns_ns\": $reg2reg_wns_ns,"
    puts $fh "  \"reg2reg_tns_ns\": $reg2reg_tns_ns,"
    puts $fh "  \"hold_wns_ns\": [format %.6f $hold_wns_ns],"
    puts $fh "  \"hold_tns_ns\": [format %.6f $hold_tns_ns],"
    puts $fh "  \"clock_skew_ns\": [format %.6f $clk_skew_ns],"
    puts $fh "  \"max_slew_viols\": $slew_viol_cnt,"
    puts $fh "  \"max_cap_viols\": $cap_viol_cnt,"
    puts $fh "  \"max_fanout_viols\": $fanout_viol_cnt,"
    puts $fh "  \"drt_drv\": $drt_drv,"
    puts $fh "  \"ant_errors\": $ant_err,"
    puts $fh "  \"placement_sig_sha256\": \"$sig_hash\""
    puts $fh "}"
    close $fh
  }
}

}
