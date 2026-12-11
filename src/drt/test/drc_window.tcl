# The upper worker starts at y=96600. The NDR extends its context down to
# 93000, picking up both vias (one reaches 93005) and the vertical wires,
# but neither the horizontal wires nor the notch fill (top at 92985).
# The worker covering the jogs sees all the metal on both nets.
source "helpers.tcl"
read_lef sky130hd/sky130hd.tlef
read_def drc_window.def

set full [make_result_file drc_window.full.rpt]
set local [make_result_file drc_window.local.rpt]
drt::check_drc -output_file $full
drt::check_drc -box {190000 92660 239200 92995} -output_file $local

foreach report [list $full $local] {
  set stream [open $report r]
  set markers [read $stream]
  close $stream
  if { [regexp -all {violation type:} $markers] != 1
    || ![regexp {violation type: Metal Spacing\s+srcs: net:open_notch\s} $markers] } {
    error "Expected spacing on open_notch only in $report: $markers"
  }
}
puts pass
