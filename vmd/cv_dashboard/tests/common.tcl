# Shared by the tests: paths, the test system, check.
#   cd vmd/cv_dashboard; vmd -dispdev text -e tests/test_core.tcl < /dev/null
# (VMD's -e does not set [info script], so paths are taken from the cwd or
# from $CVDASH_ROOT.)
set ::root [file normalize [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}]]
# the Dashboard of this tree, not the one installed with VMD
package forget cv_dashboard
source -encoding utf-8 [file join $::root cv_dashboard.tcl]
# A protein of 200 to 400 residues and at least 100 frames (the checks use
# atom numbers up to 3000)
if {![info exists ::env(CVDASH_TEST_PSF)] || ![info exists ::env(CVDASH_TEST_DCD)]} {
    puts "FAIL set CVDASH_TEST_PSF and CVDASH_TEST_DCD (see tests/README.md)"
    quit
}
set ::psf [file normalize $::env(CVDASH_TEST_PSF)]; set ::dcd [file normalize $::env(CVDASH_TEST_DCD)]
set ::out [file normalize [expr {[info exists ::env(CVDASH_OUT)] ? $::env(CVDASH_OUT) : [file join $::root tests out]}]]
file mkdir $::out
# (the files that the dashboard writes in the working folder)
cd $::out
set ::fails 0
set ::checks 0
# cond: an expression, evaluated in the caller (an error fails the check).
proc check {what cond} {
    incr ::checks
    if {[catch {uplevel 1 [list expr $cond]} ok]} {
        puts "FAIL $what (error: $ok)"
        incr ::fails
    } elseif {$ok} {
        puts "PASS $what"
    } else {
        puts "FAIL $what"
        incr ::fails
    }
}
# The error message of a script, or "" when it succeeds.
proc err {script} {
    if {[catch {uplevel 1 $script} msg]} { return $msg }
    return ""
}
proc near {a b {tol 1e-6}} { expr {abs($a - $b) <= $tol * max(1.0, abs($b))} }
proc load_system {{last 49}} {
    set m [mol new $::psf waitfor all]
    mol addfile $::dcd first 0 last $last waitfor all molid $m
    set s [atomselect $m "protein and name CA"]
    set ::resids [lsort -integer -unique [$s get resid]]
    $s delete
    check "the test system has a protein of 60 residues or more" {[llength $::resids] >= 60}
    return $m
}
# A selection of the protein's residues number a to b, counted from 1 (the
# numbering of the test system may start anywhere).
proc resid {a {b ""}} {
    if {$b eq ""} { return "resid [lindex $::resids $a-1]" }
    return "resid [lindex $::resids $a-1] to [lindex $::resids $b-1]"
}
proc done {} {
    puts "RESULT checks=$::checks fails=$::fails"
}
# A small configuration on atoms of the test system (1-based numbers).
set ::cfg {
# distances and angles of the test system
colvar {
    name d1
    # between two alpha carbons
    distance {
        group1 { atomNumbers 5 }
        group2 { atomNumbers 200 }
    }
}
colvar {
    name ang
    angle {
        group1 { atomNumbers 5 }
        group2 { atomNumbers 100 }
        group3 { atomNumbers 200 }
    }
}
colvar {
    name phi
    dihedral {
        group1 { atomNumbers 5 }
        group2 { atomNumbers 100 }
        group3 { atomNumbers 200 }
        group4 { atomNumbers 300 }
    }
}
colvar {
    name dv
    distanceVec {
        group1 { atomNumbers 5 }
        group2 { atomNumbers 200 }
    }
}
harmonic {
    name h1
    colvars d1
    centers 30.0
    forceConstant 2.0
}
harmonicWalls {
    colvars ang
    lowerWalls 60
    upperWalls 100
    forceConstant 1.0
}
}
