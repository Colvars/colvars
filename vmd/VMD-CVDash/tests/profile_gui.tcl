# Profile of the window: opening it, drawing each plot, hovering, following
# the trajectory, the editor on a large configuration, the 3D view and
# figures.
#   cd VMD-CVDash
#   echo 'source tests/profile_gui.tcl' > /tmp/run.tcl
#   CVDASH_PROF_PSF=heavy.psf CVDASH_PROF_DCD=heavy.dcd CVDASH_PROF_COPIES=10 \
#     CVDASH_OUT=/tmp/cvd vmd -dispdev win -e /tmp/run.tcl < /dev/null
#   cat /tmp/cvd/profile_gui.txt
# CVDASH_PROF_WALL=1: wall-clock times, without the per-procedure profile.
# (Sourced: VMD's -e reads a file line by line, and in a window it did not
# get through this one read that way.)
source [file join [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}] tests common.tcl]
package require cvdash
::CVDash::_load_tk
source [file join $::root tests prof.tcl]
set rep [open [file join $::out profile_gui.txt] w]
proc say {m} { puts $::rep $m; flush $::rep }
proc tk_messageBox {args} { return ok }
set ::CVDash::Prefs::file ""

set psf [expr {[info exists ::env(CVDASH_PROF_PSF)] ? $::env(CVDASH_PROF_PSF) : $::psf}]
set dcd [expr {[info exists ::env(CVDASH_PROF_DCD)] ? $::env(CVDASH_PROF_DCD) : $::dcd}]
set copies [expr {[info exists ::env(CVDASH_PROF_COPIES)] ? $::env(CVDASH_PROF_COPIES) : 1}]
set m [mol new $psf waitfor all]
for {set i 0} {$i < $copies} {incr i} { mol addfile $dcd waitfor all molid $m }
set nf [molinfo $m get numframes]
say "System: [molinfo $m get numatoms] atoms, $nf frames; VMD [vmdinfo version], Tk [info patchlevel]; compiled backend: [expr {$::CVDash::Stats::native ? "used" : "not used ($::CVDash::Stats::native_note)"}]"

# a configuration with small colvars and one over every heavy atom
set heavy [atomselect $m "noh and not water" frame 0]
set hids [lmap i [$heavy list] {expr {$i + 1}}]
set href [join [lmap p [$heavy get {x y z}] {format "(%.4f, %.4f, %.4f)" {*}$p}] " "]
$heavy delete
set ca [atomselect $m "name CA" frame 0]
set cids [lmap i [$ca list] {expr {$i + 1}}]
$ca delete
set n1 [lindex $cids 5]; set n2 [lindex $cids 60]; set n3 [lindex $cids 120]; set n4 [lindex $cids 200]
set cfg ""
foreach {name a b} [list d1 $n1 $n2 d2 $n2 $n3 d3 $n3 $n4 d4 $n1 $n4] {
    append cfg "colvar \{\n    name $name\n    distance \{\n        group1 \{ atomNumbers $a \}\n        group2 \{ atomNumbers $b \}\n    \}\n\}\n"
}
append cfg "colvar \{\n    name ang\n    angle \{\n        group1 \{ atomNumbers $n1 \}\n        group2 \{ atomNumbers $n2 \}\n        group3 \{ atomNumbers $n3 \}\n    \}\n\}\n"
append cfg "colvar \{\n    name phi\n    dihedral \{\n        group1 \{ atomNumbers $n1 \}\n        group2 \{ atomNumbers $n2 \}\n        group3 \{ atomNumbers $n3 \}\n        group4 \{ atomNumbers $n4 \}\n    \}\n\}\n"
append cfg "colvar \{\n    name rmsd_heavy\n    rmsd \{\n        atoms \{ atomNumbers $hids \}\n        refPositions $href\n    \}\n\}\n"
append cfg "harmonic \{\n    name h1\n    colvars d1\n    centers 20\n    forceConstant 2\n\}\n"
append cfg "harmonicWalls \{\n    name w1\n    colvars ang\n    lowerWalls 40\n    upperWalls 120\n    forceConstant 1\n\}\n"
cvdash attach $m
cvdash config $cfg -quiet 1
if {[info exists ::env(CVDASH_PROF_WALL)]} {
    say "Wall-clock times only (CVDASH_PROF_WALL)"
} else {
    prof::instrument
    say [format "Profiler: %.2f µs per wrapped call (subtracted)" $::prof::overhead]
}

proc phase {title script {top 10}} {
    prof::reset
    set t [clock microseconds]
    uplevel 1 $script
    set ms [expr {([clock microseconds] - $t) / 1000.0}]
    say ""
    prof::report $::rep $top [format "%s: %.1f ms" $title $ms]
    return $ms
}
proc wait_series {} {
    for {set i 0} {$i < 3000 && ([::CVDash::Core::current_job] ne "" || $::CVDash::GUI::S(busy) || ![::CVDash::Core::has_data] || [::CVDash::Core::stale])} {incr i} {
        after 10; update
    }
}

phase "Open the window (and compute the series in the background)" {
    cvdash
    update
    wait_series
}
::CVDash::GUI::set_appearance 12 medium
update
set c0 .cvdash.pw.right.nb.timeline.c
say "   plot canvas [winfo width $c0] × [winfo height $c0] px"

# each plot drawn
::CVDash::GUI::select_colvars {d1 d2 d3 d4 ang phi}
update
foreach {key opts label} {
    timeline {tl_mode overlay} "Time series, 6 series, one axis"
    timeline {tl_mode stacked} "Time series, 6 series, one axis each"
    timeline {tl_mode overlay tl_avg 51} "Time series with a running mean of 51"
    dist {dist_show density} "Distribution, 6 series"
    dist {dist_show pmf} "Free energy, 6 series"
    corr {corr_show matrix} "Correlation matrix"
    corr {corr_show acf} "Autocorrelations, 6 series"
} {
    foreach {k v} $opts { set ::CVDash::GUI::S($k) $v }
    ::CVDash::GUI::show_tab $key
    update
    phase "Draw: $label" { ::CVDash::GUI::redraw } 6
}
::CVDash::GUI::select_colvars {d1 ang}
foreach {opts label} {
    {pair_show points} "2D, points"
    {pair_show fe} "2D, free energy"
} {
    foreach {k v} $opts { set ::CVDash::GUI::S($k) $v }
    ::CVDash::GUI::show_tab pair
    update
    phase "Draw: $label" { ::CVDash::GUI::redraw } 6
}
foreach {key label} {energy "Bias energy" forces "Forces on the colvars"} {
    ::CVDash::GUI::select_colvars {}
    ::CVDash::GUI::show_tab $key
    update
    phase "Draw: $label" { ::CVDash::GUI::redraw } 6
}

# hovering: 100 pointer positions across each plot
foreach {key sel opts} {timeline {d1 d2 d3 d4 ang phi} {tl_mode overlay} dist {d1 ang} {} pair {d1 ang} {pair_show points} corr {} {corr_show matrix}} {
    foreach {k v} $opts { set ::CVDash::GUI::S($k) $v }
    ::CVDash::GUI::select_colvars $sel
    ::CVDash::GUI::show_tab $key
    update
    set c .cvdash.pw.right.nb.$key.c
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    set ms [phase "Hover over $key: 100 positions" {
        for {set i 0} {$i < 100} {incr i} {
            ::CVDash::GUI::_hover $key $c [expr {$x0 + ($x1 - $x0) * $i / 99.0}] [expr {($y0 + $y1) / 2.0}]
        }
    } 4]
    say [format "   %.2f ms per pointer move" [expr {$ms / 100.0}]]
}

# following the trajectory: what a frame change costs the window
::CVDash::GUI::select_colvars {d1 d2 ang}
::CVDash::GUI::show_tab timeline
update
set ms [phase "Frame changes: tables and plot markers, 50 frames" {
    for {set i 0} {$i < 50} {incr i} { animate goto [expr {($i * 37) % $nf}]; ::CVDash::GUI::_frame_changed }
} 8]
say [format "   %.2f ms per frame" [expr {$ms / 50.0}]]
set ::CVDash::Viz::O(atoms) 1; set ::CVDash::Viz::O(grads) 1
::CVDash::GUI::select_colvars {rmsd_heavy}
::CVDash::GUI::viz_changed
update
set ms [phase "Frame changes with the gradients of the heavy-atom RMSD in 3D, 20 frames" {
    for {set i 0} {$i < 20} {incr i} { animate goto $i; ::CVDash::Viz::redraw; ::CVDash::GUI::_frame_changed }
} 8]
say [format "   %.1f ms per frame" [expr {$ms / 20.0}]]
::CVDash::GUI::viz_off

# the tables after a change of the configuration
phase "Tables after a change (config_changed without the series)" { ::CVDash::GUI::config_changed 0 } 8
phase "Select a colvar (status with its statistics, plots, 3D)" { ::CVDash::GUI::select_colvars {rmsd_heavy}; ::CVDash::GUI::_selection_changed } 8

# the editor on the whole configuration (a large text)
phase "Editor: open the whole configuration" { ::CVDash::Editor::open all; update } 8
set t .cvdash.editor.main.r.t
say "   [string length [$t get 1.0 end]] characters, [lindex [split [$t index end] .] 0] lines"
phase "Editor: highlight the whole text" { ::CVDash::Editor::_highlight } 5
$t mark set insert 1.7
phase "Editor: match the first brace (the block ends at the end of the text)" { for {set i 0} {$i < 10} {incr i} { ::CVDash::Editor::_match } } 5
phase "Editor: line numbers" { for {set i 0} {$i < 10} {incr i} { ::CVDash::Editor::_gutter } } 5
destroy .cvdash.editor

# export from the window: in the background; its longest step, which is
# the longest the window waits (the autocorrelations computed afresh)
array unset ::CVDash::Core::info_cache stats,*
set xdir [file join $::out prof_export_gui]
file delete -force $xdir
set ::longest 0
rename ::CVDash::Export::advance ::CVDash::Export::advance_timed
proc ::CVDash::Export::advance {args} {
    set t [clock microseconds]
    set r [::CVDash::Export::advance_timed {*}$args]
    set ::longest [expr {max($::longest, [clock microseconds] - $t)}]
    return $r
}
phase "Export from the window (every file, in the background)" {
    ::CVDash::GUI::_export_begin [::CVDash::Export::start [::CVDash::Export::plan $xdir p]] $xdir
    while {$::CVDash::GUI::export_job ne ""} { after 2; update }
} 8
rename ::CVDash::Export::advance {}
rename ::CVDash::Export::advance_timed ::CVDash::Export::advance
say [format "   its longest step (the window waits no longer): %.0f ms" [expr {$::longest / 1000.0}]]

phase "Figures: every plot as PNG" {
    cvdash figures [file join $::out prof_figs] -formats {png} -width 500 -height 320 -dpi 100
} 10
say ""
say "done"
close $rep
after idle quit
