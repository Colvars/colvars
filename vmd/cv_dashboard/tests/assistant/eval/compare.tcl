# Compare evaluations (results.tsv files written by run_eval.tcl), e.g. before and after a
# change: content_ok per model and per case, side by side
# Usage: tclsh compare.tcl <label1>=<results1.tsv> <label2>=<results2.tsv> ...

if { [llength $argv] < 2 } {
  puts "Usage: tclsh compare.tcl <label1>=<results1.tsv> <label2>=<results2.tsv> ..."
  exit 1
}

set labels [list]
foreach arg $argv {
  if { ![regexp {^([^=]+)=(.+)$} $arg -> label file] } {
    puts "Arguments must be <label>=<file>"
    exit 1
  }
  lappend labels $label
  set f [open $file]
  set header [split [gets $f] "\t"]
  while { [gets $f line] >= 0 } {
    if { $line eq "" } continue
    set row [dict create]
    foreach k $header v [split $line "\t"] { dict set row $k $v }
    set model [dict get $row model]
    set case "[dict get $row system]/[dict get $row case]"
    foreach key [list "$label $model" "$label $model $case"] {
      dict incr runs $key
      dict incr ok $key [dict get $row content_ok]
      dict incr valid $key [dict get $row final_valid]
    }
    dict set models $model 1
    dict set cases $case 1
  }
  close $f
}
set models [lsort [dict keys $models]]

proc ratio { d key } {
  global runs
  if { ![dict exists $runs $key] } { return "-" }
  set n [dict get $runs $key]
  set k [expr { [dict exists $d $key] ? [dict get $d $key] : 0 }]
  return "[expr { round(100.0 * $k / $n) }]%"
}

puts "content_ok (final_valid) per model:"
set line [format "%-20s" model]
foreach l $labels { append line [format " %16s" $l] }
puts $line
foreach m $models {
  set line [format "%-20s" $m]
  foreach l $labels {
    append line [format " %16s" "[ratio $ok "$l $m"] ([ratio $valid "$l $m"])"]
  }
  puts $line
}

puts "\ncontent_ok runs per case (each model: [join $labels { / }]):"
set line [format "%-34s" case]
foreach m $models { append line [format " %20s" [string map {qwen2.5-coder: q} $m]] }
puts $line
foreach c [dict keys $cases] {
  set line [format "%-34s" $c]
  foreach m $models {
    set cells [list]
    foreach l $labels {
      set key "$l $m $c"
      lappend cells [expr { [dict exists $runs $key] ?
        [expr { [dict exists $ok $key] ? [dict get $ok $key] : 0 }] : "-" }]
    }
    append line [format " %20s" [join $cells /]]
  }
  puts $line
}
