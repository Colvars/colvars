# Common setup for the Dashboard tests that run in a plain Tcl shell (tclsh)
# Usage, at the top of a test script:
#   source [file join [file dirname [info script]] common.tcl]

set testdir [file dirname [file normalize [info script]]]
set dashdir [file dirname [file dirname $testdir]]

namespace eval ::CVDash { variable libdir [file join $::dashdir lib] }
# (the parent of the dialogs, which the tests replace)
namespace eval ::CVDash::GUI { variable w .cvdash }
namespace eval ::CVDash::Core {}
foreach f { config.tcl llm.tcl llm_gui.tcl } {
  source -encoding utf-8 [file join $dashdir lib $f]
}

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

proc finish {} {
  puts "[file tail [info script]]: $::checks checks, $::fails failures"
  exit [expr { $::fails > 0 }]
}
