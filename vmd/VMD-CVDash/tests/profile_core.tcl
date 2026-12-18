# Profile of the core (text mode): where the time goes in applying and
# editing a configuration, computing the series, statistics, export and
# sessions, on a large system.
#   cd VMD-CVDash; CVDASH_PROF_PSF=heavy.psf CVDASH_PROF_DCD=heavy.dcd CVDASH_PROF_COPIES=10 \
#     CVDASH_OUT=/tmp/cvd vmd -dispdev text -e tests/profile_core.tcl < /dev/null
#   cat /tmp/cvd/profile_core.txt
# CVDASH_PROF_WALL=1: wall-clock times, without the per-procedure profile.
# Without CVDASH_PROF_*, the test system of the other tests (its protein
# atoms, 1000 frames).
source [file join [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}] tests common.tcl]
package require cvdash
source [file join $::root tests prof.tcl]
set rep [open [file join $::out profile_core.txt] w]
proc say {m} { puts $::rep $m; flush $::rep }

set psf [expr {[info exists ::env(CVDASH_PROF_PSF)] ? $::env(CVDASH_PROF_PSF) : $::psf}]
set dcd [expr {[info exists ::env(CVDASH_PROF_DCD)] ? $::env(CVDASH_PROF_DCD) : $::dcd}]
set copies [expr {[info exists ::env(CVDASH_PROF_COPIES)] ? $::env(CVDASH_PROF_COPIES) : 1}]
set t [clock milliseconds]
set m [mol new $psf waitfor all]
for {set i 0} {$i < $copies} {incr i} { mol addfile $dcd waitfor all molid $m }
set nf [molinfo $m get numframes]
say "System: [molinfo $m get numatoms] atoms, $nf frames (loaded in [expr {[clock milliseconds] - $t}] ms)"

# The configuration: small colvars, and large ones over every heavy atom
# (their reference positions inline: a large text).
set heavy [atomselect $m "noh and not water" frame 0]
set hids [lmap i [$heavy list] {expr {$i + 1}}]
set href [join [lmap p [$heavy get {x y z}] {format "(%.4f, %.4f, %.4f)" {*}$p}] " "]
$heavy delete
set ca [atomselect $m "name CA" frame 0]
set cids [lmap i [$ca list] {expr {$i + 1}}]
set cref [join [lmap p [$ca get {x y z}] {format "(%.4f, %.4f, %.4f)" {*}$p}] " "]
$ca delete
set n1 [lindex $cids 5]; set n2 [lindex $cids 60]; set n3 [lindex $cids 120]; set n4 [lindex $cids 200]
set cfg ""
foreach {name a b} [list d1 $n1 $n2 d2 $n2 $n3 d3 $n3 $n4 d4 $n1 $n4] {
    append cfg "colvar \{\n    name $name\n    distance \{\n        group1 \{ atomNumbers $a \}\n        group2 \{ atomNumbers $b \}\n    \}\n\}\n"
}
append cfg "colvar \{\n    name ang\n    angle \{\n        group1 \{ atomNumbers $n1 \}\n        group2 \{ atomNumbers $n2 \}\n        group3 \{ atomNumbers $n3 \}\n    \}\n\}\n"
append cfg "colvar \{\n    name phi\n    dihedral \{\n        group1 \{ atomNumbers $n1 \}\n        group2 \{ atomNumbers $n2 \}\n        group3 \{ atomNumbers $n3 \}\n        group4 \{ atomNumbers $n4 \}\n    \}\n\}\n"
append cfg "colvar \{\n    name dv\n    distanceVec \{\n        group1 \{ atomNumbers $n1 \}\n        group2 \{ atomNumbers $n4 \}\n    \}\n\}\n"
append cfg "colvar \{\n    name rmsd_heavy\n    # every heavy atom\n    rmsd \{\n        atoms \{ atomNumbers $hids \}\n        refPositions $href\n    \}\n\}\n"
append cfg "colvar \{\n    name rgyr\n    gyration \{\n        atoms \{ atomNumbers $hids \}\n    \}\n\}\n"
append cfg "colvar \{\n    name orient\n    orientation \{\n        atoms \{ atomNumbers $cids \}\n        refPositions $cref\n    \}\n\}\n"
append cfg "harmonic \{\n    name h1\n    colvars d1\n    centers 20\n    forceConstant 2\n\}\n"
append cfg "harmonicWalls \{\n    name w1\n    colvars ang\n    lowerWalls 40\n    upperWalls 120\n    forceConstant 1\n\}\n"
append cfg "harmonic \{\n    name h2\n    colvars rmsd_heavy\n    centers 1.0\n    forceConstant 5\n\}\n"
say "Configuration: [string length $cfg] characters, [regexp -all {\ncolvar} "\n$cfg"] colvars, 3 biases"

cvdash attach $m
say "VMD [vmdinfo version], Colvars [::CVDash::Core::version], Tcl [info patchlevel]; compiled backend: [expr {$::CVDash::Stats::native ? "used" : "not used ($::CVDash::Stats::native_note)"}]"
if {[info exists ::env(CVDASH_PROF_WALL)]} {
    say "Wall-clock times only (CVDASH_PROF_WALL)"
} else {
    prof::instrument
    say [format "Profiler: %.2f µs per wrapped call (subtracted)" $::prof::overhead]
}

proc phase {title script {top 12}} {
    prof::reset
    set t [clock microseconds]
    uplevel 1 $script
    set ms [expr {([clock microseconds] - $t) / 1000.0}]
    say ""
    prof::report $::rep $top [format "%s: %.1f ms" $title $ms]
    return $ms
}

phase "Apply the configuration (cvdash config)" { cvdash config $cfg -quiet 1 }
phase "Columns and their information (prepare)" { set job [::CVDash::Core::prepare 0 -1 1] }

# The series as the window computes them: 50 ms at a time.
set ms [phase "The series, in 50-ms steps as the window does" {
    set j [::CVDash::Core::prepare 0 -1 1]
    set steps 0
    while {![::CVDash::Core::job_done $j]} { set j [::CVDash::Core::advance $j 50]; incr steps }
    set res [::CVDash::Core::finish $j]
    ::CVDash::Core::publish $res
} 14]
say [format "   %d steps; %.1f µs per frame" $steps [expr {1000.0 * $ms / $nf}]]

# What the module itself costs: its update and reading the values
prof::reset
set cvs [cv list]; set bs [cv list biases]
set t [clock microseconds]
for {set f 0} {$f < $nf} {incr f} { cv frame $f; cv update }
set upd [expr {([clock microseconds] - $t) / 1000.0}]
set t [clock microseconds]
for {set f 0} {$f < $nf} {incr f} {
    cv frame $f; cv update
    foreach c $cvs { cv colvar $c value }
    foreach b $bs { cv bias $b energy }
    foreach c $cvs { cv colvar $c getappliedforce }
    cv getenergy; cv getatomappliedforcesrms; cv getatomappliedforcesmax
}
set all [expr {([clock microseconds] - $t) / 1000.0}]
say ""
say "== The module alone over $nf frames"
say [format "   cv frame + cv update:                     %8.1f ms (%.1f µs per frame)" $upd [expr {1000.0 * $upd / $nf}]]
say [format "   ... + reading every value, energy, force: %8.1f ms (%.1f µs per frame)" $all [expr {1000.0 * $all / $nf}]]
say [format "   the dashboard's series job, in 50-ms steps: %6.1f ms (%.0f%% more than reading alone)" $ms [expr {100.0 * ($ms - $all) / $all}]]

# One-shot job (no steps), to see what the steps cost
set ms1 [prof::ms {
    set j [::CVDash::Core::prepare 0 -1 1]
    set j [::CVDash::Core::advance $j -1]
}]
say [format "   the same job in one step:                  %6.1f ms" $ms1]

phase "Statistics of every column (with autocorrelation)" {
    foreach id [::CVDash::Core::columns] { ::CVDash::Core::stats $id }
}
phase "Statistics of every column (without autocorrelation, as the table)" {
    ::CVDash::Stats::clear
    array unset ::CVDash::Core::info_cache stats,*
    foreach id [::CVDash::Core::columns] { ::CVDash::Core::stats $id 0 }
}
set lt [lindex [cvdash series rmsd_heavy] 1]
phase "Autocorrelation time of the heavy-atom RMSD" { lassign [::CVDash::Stats::tau $lt] tau g }
say [format "   τ = %.1f frames, g = %.1f" $tau $g]
set xs [lindex [cvdash series d1] 1]; set ys [lindex [cvdash series ang] 1]
phase "A 40 × 40 histogram of two colvars" { ::CVDash::Stats::hist2d $xs $ys 40 40 {*}[::CVDash::Stats::range $xs 0 360 0] {*}[::CVDash::Stats::range $ys 0 360 0] }
phase "The correlation matrix of every column, as the window computes it" {
    set cols [lmap id [::CVDash::Core::columns] {
        set mm [::CVDash::Core::meta $id]
        list [::CVDash::Core::values $id] [dict get $mm periodic] [expr {[dict exists $mm period] ? [dict get $mm period] : 360.0}]
    }]
    ::CVDash::Stats::corr_matrix $cols
}
say "   [llength [::CVDash::Core::columns]] columns, [expr {[llength [::CVDash::Core::columns]] * ([llength [::CVDash::Core::columns]] - 1) / 2}] pairs"
phase "Export (configuration, series, statistics, histograms, colvars.traj, metadata)" {
    cvdash export [file join $::out prof_export] -prefix p
}
phase "Session save" { cvdash session save [file join $::out prof.cvdash] }
say [format "   %.0f kB" [expr {[file size [file join $::out prof.cvdash]] / 1024.0}]]
phase "Session load" { cvdash session load [file join $::out prof.cvdash] -mol $m }
phase "Import colvars.traj" { set tag [cvdash traj load [file join $::out prof_export p.colvars.traj]] }
phase "Edit one small colvar (replace: the module is built again)" {
    cvdash config [cvdash text d2] -replace d2
}
phase "Edit the large colvar (replace)" {
    cvdash config [cvdash text rmsd_heavy] -replace rmsd_heavy
}
phase "Add one small colvar (no rebuild)" {
    cvdash config "colvar \{\n    name d9\n    distance \{\n        group1 \{ atomNumbers $n1 \}\n        group2 \{ atomNumbers $n3 \}\n    \}\n\}"
}
phase "Change of units (rebuild)" { cvdash units gromacs; cvdash units real }
phase "The whole configuration as text (cvdash text) × 10" { for {set i 0} {$i < 10} {incr i} { cvdash text } }
phase "Values at one frame (Core::now) × 100, frames changing" {
    for {set i 0} {$i < 100} {incr i} { animate goto [expr {$i % $nf}]; ::CVDash::Core::now }
}
phase "Information on every colvar and bias, after a change" {
    ::CVDash::Core::_changed
    foreach c [cvdash list] { ::CVDash::Core::colvar_info $c }
    foreach b [cvdash list biases] { ::CVDash::Core::bias_info $b }
}
cvdash view targets {rmsd_heavy d1} {h2}
phase "3D: gradients of the heavy-atom RMSD and a distance, 20 frames" {
    ::CVDash::Viz::show grads on
    for {set i 0} {$i < 20} {incr i} { animate goto $i; ::CVDash::Viz::redraw }
}
phase "3D: forces of a bias on every heavy atom, 20 frames" {
    ::CVDash::Viz::show grads off
    ::CVDash::Viz::show forces on
    for {set i 0} {$i < 20} {incr i} { animate goto $i; ::CVDash::Viz::redraw }
}
::CVDash::Viz::show forces off
say ""
say "done"
close $rep
quit
