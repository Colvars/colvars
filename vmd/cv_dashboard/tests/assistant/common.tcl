# Common setup for the Dashboard tests that run in a plain Tcl shell (tclsh)
# Usage, at the top of a test script:
#   source [file join [file dirname [info script]] common.tcl]

set testdir [file dirname [file normalize [info script]]]
set dashdir [file dirname $testdir]

namespace eval ::cv_dashboard {
  variable template_dir [file join $::dashdir templates]
}
source [file join $dashdir cv_dashboard_llm.tcl]

set ::fails 0
set ::checks 0

# Compare a result with its expected value
proc check { name got expected } {
  incr ::checks
  if { $got ne $expected } {
    puts "FAIL $name\n  got:      $got\n  expected: $expected"
    incr ::fails
  } else {
    puts "ok   $name"
  }
}

# Compare a result with a glob pattern
proc check_match { name pattern got } {
  incr ::checks
  if { ![string match $pattern $got] } {
    puts "FAIL $name\n  got:      $got\n  expected: $pattern"
    incr ::fails
  } else {
    puts "ok   $name"
  }
}

# Define a proc from one of the Dashboard files without sourcing the whole file
# (most Dashboard files need VMD)
proc load_proc { file name } {
  set f [open [file join $::dashdir $file]]
  set text [read $f]
  close $f
  set start [string first "proc $name " $text]
  if { $start < 0 } { error "proc $name not found in $file" }
  set end [string first "\n\}\n" $text $start]
  uplevel #0 [string range $text $start [expr { $end + 2 }]]
}

proc finish {} {
  puts "[file tail [info script]]: $::checks checks, $::fails failures"
  exit [expr { $::fails > 0 }]
}
