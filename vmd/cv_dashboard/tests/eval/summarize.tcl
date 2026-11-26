# Summary tables of an evaluation (results.tsv written by run_eval.tcl)
# Usage: tclsh summarize.tcl <results.tsv>

if { [llength $argv] != 1 } {
  puts "Usage: tclsh summarize.tcl <results.tsv>"
  exit 1
}
set f [open [lindex $argv 0]]
set header [split [gets $f] "\t"]
set rows [list]
while { [gets $f line] >= 0 } {
  if { $line eq "" } continue
  set row [dict create]
  foreach k $header v [split $line "\t"] { dict set row $k $v }
  lappend rows $row
}
close $f

set models [lsort -unique [lmap r $rows { dict get $r model }]]
set cases [list]
foreach r $rows {
  set c "[dict get $r system]/[dict get $r case]"
  if { $c ni $cases } { lappend cases $c }
}

proc pct { n total } {
  if { $total == 0 } { return "-" }
  return "[expr { round(100.0 * $n / $total) }]%"
}

# Per model
puts [format "%-22s %5s %12s %12s %12s %7s %8s" model runs first_valid final_valid content_ok rounds seconds]
foreach m $models {
  set n 0; set fv 0; set lv 0; set ok 0; set rounds 0; set secs 0.0
  foreach r $rows {
    if { [dict get $r model] ne $m } continue
    incr n
    incr fv [dict get $r first_valid]
    incr lv [dict get $r final_valid]
    incr ok [dict get $r content_ok]
    incr rounds [dict get $r rounds]
    set secs [expr { $secs + [dict get $r seconds] }]
  }
  puts [format "%-22s %5d %12s %12s %12s %7.2f %8.1f" $m $n [pct $fv $n] [pct $lv $n] \
          [pct $ok $n] [expr { double($rounds) / $n }] [expr { $secs / $n }]]
}

# Per case: content_ok runs / runs, for each model
puts ""
set line [format "%-34s" case]
foreach m $models { append line [format " %18s" $m] }
puts $line
foreach c $cases {
  set line [format "%-34s" $c]
  foreach m $models {
    set n 0; set ok 0
    foreach r $rows {
      if { [dict get $r model] ne $m || "[dict get $r system]/[dict get $r case]" ne $c } continue
      incr n
      incr ok [dict get $r content_ok]
    }
    append line [format " %18s" [expr { $n ? "$ok/$n" : "-" }]]
  }
  puts $line
}

# Most frequent failures
puts "\nFailures (count):"
set counts [dict create]
foreach r $rows {
  foreach fl [split [dict get $r failures] ";"] {
    set fl [string trim $fl]
    if { $fl eq "" } continue
    dict incr counts "[dict get $r case]: $fl"
  }
}
foreach { k n } [lsort -stride 2 -index 1 -integer -decreasing $counts] {
  puts [format "%4d  %s" $n $k]
}
