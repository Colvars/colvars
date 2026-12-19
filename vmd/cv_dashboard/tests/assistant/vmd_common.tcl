# Common setup for the Dashboard tests that run in VMD (with graphics, for Tk)
# Usage, at the top of a test script run from this directory with vmd -e:
#   set test_name <name>
#   source [file join [expr { [info script] ne "" ? [file dirname [info script]] : [pwd] }] vmd_common.tcl]

set testdir [file dirname [file normalize [info script]]]
set dashdir [file dirname [file dirname $testdir]]
set topdir [file dirname [file dirname $dashdir]]

# Use the Dashboard from this source tree, not the one installed with VMD
package forget cv_dashboard
source -encoding utf-8 [file join $dashdir cv_dashboard.tcl]

# Test system: deca-alanine (104 atoms, segment BH, residues 1 to 10)
set datadir [file join $topdir lammps tests library common]
mol new [file join $datadir da.psf]
mol addfile [file join $datadir da.coor.pdb]
mol addfile [file join $datadir da.coor.pdb]

# Files written by the tests (reference coordinates...) go to a temporary directory
set workdir [file join [pwd] cv_dashboard_vmd_test_[pid]]
file mkdir $workdir
cd $workdir

# (no preferences read or written)
set ::CVDash::Prefs::file ""
cv_dashboard
# The series are not needed, and would be computed while the tests wait
set ::CVDash::GUI::S(auto_compute) 0

# Dialogs are printed instead of shown; the answer is taken from ::dialog_answer
set ::dialog_answer ok
set ::dialogs [list]
proc tk_messageBox { args } {
  set msg [dict get $args -message]
  lappend ::dialogs $msg
  puts "(dialog: [string map {\n " "} $msg] -> $::dialog_answer)"
  return $::dialog_answer
}

set ::fails 0
set ::checks 0

proc check { name got expected } {
  incr ::checks
  if { $got ne $expected } {
    puts "FAIL $name\n  got:      $got\n  expected: $expected"
    incr ::fails
  } else {
    puts "ok   $name"
  }
}

proc check_match { name pattern got } {
  incr ::checks
  if { ![string match $pattern $got] } {
    puts "FAIL $name\n  got:      $got\n  expected: $pattern"
    incr ::fails
  } else {
    puts "ok   $name"
  }
}

proc check_close { name got expected tol } {
  incr ::checks
  if { ![string is double -strict $got] || abs($got - $expected) > $tol } {
    puts "FAIL $name\n  got:      $got\n  expected: $expected +/- $tol"
    incr ::fails
  } else {
    puts "ok   $name"
  }
}

# Values of all colvars after an update
proc colvar_values {} {
  ::CVDash::Core::sync_frame
  set values [dict create]
  foreach c [cv list] { dict set values $c [cv colvar $c value] }
  return $values
}

# Mock language model server (mock_llm_server.py, needs python3); returns its base URL
proc start_mock_server {} {
  set ::mock_log [file join $::workdir mock_llm_server.log]
  set ::mock_server [open "|python3 -I [list [file join $::testdir mock_llm_server.py]] 0 [list $::mock_log]" r]
  gets $::mock_server port
  return http://127.0.0.1:$port
}

# Wait for the running assistant request to complete
proc wait_request {} {
  proc wait_loop {} {
    if { $::CVDash::LLM::llm_chan ne "" } { after 100 wait_loop } else { set ::request_done 1 }
  }
  after 100 wait_loop
  vwait ::request_done
}

proc finish {} {
  if { [info exists ::mock_server] } {
    catch { exec kill [pid $::mock_server] }
    catch { close $::mock_server }
  }
  cd $::testdir
  file delete -force $::workdir
  puts "$::test_name: $::checks checks, $::fails failures"
  quit
}
