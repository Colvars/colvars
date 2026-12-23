# How the window's costs grow with the frames (N), the columns (C) and the
# atoms of a colvar (A): time of each action, the longest time the window
# is blocked, and the redraws and module updates each action makes. The
# molecule and the series are synthetic: no test system is needed.
#   cd vmd/cv_dashboard
#   echo 'source tests/profile_scaling.tcl' > /tmp/run.tcl
#   CVDASH_OUT=/tmp/cvd vmd -e /tmp/run.tcl < /dev/null
#   cat /tmp/cvd/profile_scaling.txt
# CVDASH_SCALING_N, CVDASH_SCALING_C, CVDASH_SCALING_A: lists of sizes.
# CVDASH_NATIVE=0: without the compiled backend; CVDASH_NATIVE_LIB: a
# library to use, built elsewhere.
# The times with "paint" include drawing by the X server (an XSync), but
# not VMD's rendering of the 3D view.
set ::root [file normalize [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}]]
set ::out [file normalize [expr {[info exists ::env(CVDASH_OUT)] ? $::env(CVDASH_OUT) : [file join $::root tests out]}]]
file mkdir $::out
if {[info exists ::env(CVDASH_NATIVE_LIB)]} { load $::env(CVDASH_NATIVE_LIB) Cvdash_native }
package forget cv_dashboard
source -encoding utf-8 [file join $::root cv_dashboard.tcl]
::CVDash::_load_tk
cd $::out
proc tk_messageBox {args} { puts "MESSAGE $args"; return ok }
set ::CVDash::Prefs::file ""
set ::rep [open [file join $::out profile_scaling.txt] w]
proc say {m} { puts $::rep $m; flush $::rep }
proc _sizes {v def} { expr {[info exists ::env($v)] ? $::env($v) : $def} }
set ::Ns [_sizes CVDASH_SCALING_N {100 1000 10000}]
set ::Cs [_sizes CVDASH_SCALING_C {5 20 100}]
set ::As [_sizes CVDASH_SCALING_A {100 1000 10000}]

#---------------------------------------------------------------------------
# Measuring
#---------------------------------------------------------------------------

# Calls counted: redraws of a plot, the tables built, module updates.
array set ::cnt {draw 0 table 0 cv 0 viz 0}
proc count_calls {} {
    foreach p [info procs ::CVDash::Plots::draw_*] { trace add execution $p enter {incr ::cnt(draw);#} }
    trace add execution ::CVDash::GUI::populate enter {incr ::cnt(table);#}
    trace add execution ::CVDash::Viz::_update_graphics enter {incr ::cnt(viz);#}
}
# (the module makes its command again at each "cv molid": wrapped after it)
proc count_cv {} {
    catch {rename ::_cv_module {}}
    rename ::cv ::_cv_module
    proc ::cv {args} {
        if {[lindex $args 0] eq "update"} { incr ::cnt(cv) }
        uplevel 1 [list ::_cv_module {*}$args]
    }
}
proc median {l} { set l [lsort -real $l]; lindex $l [expr {[llength $l] / 2}] }
proc ms {script} { set t [clock microseconds]; uplevel #0 $script; expr {([clock microseconds] - $t) / 1000.0} }
# The median time (ms) of a script run n times.
proc med {n script} { set l {}; for {set i 0} {$i < $n} {incr i} { lappend l [ms $script] }; median $l }
# Draw what is waiting, and wait for the X server.
proc paint {} { update idletasks; winfo pointerxy . }

# An action as the user makes it: {total longest draws tables cv} (ms):
# the script, then the events it left for wait ms. longest: the longest
# time without handling events.
proc action {script {wait 250}} {
    update
    array set ::cnt {draw 0 table 0 cv 0 viz 0}
    set t [ms $script]
    set busy $t; set longest $t
    set end [expr {[clock milliseconds] + $wait}]
    while {[clock milliseconds] < $end} {
        set d $::cnt(draw)
        set t [ms {update; winfo pointerxy .}]
        if {$t > 1.0} { set busy [expr {$busy + $t}] }
        set longest [expr {max($longest, $t)}]
        if {$::cnt(draw) != $d} { set end [expr {[clock milliseconds] + $wait}] }
        after 1
    }
    list $busy $longest $::cnt(draw) $::cnt(table) $::cnt(cv)
}
proc say_action {what r} {
    say [format "  %-44s %8.1f %8.1f   %2d draws %2d tables %2d cv update" $what {*}$r]
}
proc say_ms {what t {extra ""}} { say [format "  %-44s %8.2f  %s" $what $t $extra] }

#---------------------------------------------------------------------------
# Synthetic molecule, configuration and series
#---------------------------------------------------------------------------

# The frames are read from a file made here: VMD 2.1 can crash on deleting a
# frame made with "animate dup" (Timestep's copy leaves "structure" unset).
proc molecule {natoms nframes} {
    set f [file join $::out scaling]
    set fh [open $f.xyz w]
    puts $fh "$natoms\nsynthetic"
    set x {}; set y {}; set z {}
    for {set i 0} {$i < $natoms} {incr i} {
        lappend x [expr {3.0 * ($i % 20) + 0.3 * sin($i)}]
        lappend y [expr {3.0 * (($i / 20) % 20) + 0.3 * cos(2 * $i)}]
        lappend z [expr {3.0 * ($i / 400) + 0.3 * sin(3 * $i)}]
        puts $fh "C [lindex $x end] [lindex $y end] [lindex $z end]"
    }
    close $fh
    set frame ""
    foreach v [list $x $y $z] {
        set b [binary format r* $v]
        set l [binary format i [string length $b]]
        append frame $l $b $l
    }
    set m [mol new $f.xyz waitfor all]
    set ::frame($m) $frame; set ::natoms($m) $natoms
    grow $m $nframes
    return $m
}
proc grow {m nframes} {
    set k [expr {$nframes - [molinfo $m get numframes]}]
    if {$k <= 0} return
    set f [file join $::out scaling.dcd]
    set fh [open $f w]
    fconfigure $fh -translation binary
    set head "CORD[binary format i9ri10 [list $k 0 1 $k 0 0 0 0 0] 1.0 {0 0 0 0 0 0 0 0 0 24}]"
    foreach b [list $head [binary format ia80 1 ""] [binary format i $::natoms($m)]] {
        set l [binary format i [string length $b]]
        puts -nonewline $fh $l$b$l
    }
    for {set i 0} {$i < $k} {incr i} { puts -nonewline $fh $::frame($m) }
    close $fh
    mol addfile $f type dcd waitfor all molid $m
    file delete $f
    if {[molinfo $m get numframes] != $nframes} { error "the synthetic trajectory was not read" }
}

# C scalar colvars: three distances for every two dihedrals.
proc config {C} {
    set t ""
    for {set i 0} {$i < $C} {incr i} {
        set a [expr {1 + 7 * $i}]
        if {$i % 5 < 3} {
            append t "colvar \{\n    name d$i\n    distance \{\n        group1 \{ atomNumbers $a \}\n        group2 \{ atomNumbers [expr {$a + 33}] \}\n    \}\n\}\n"
        } else {
            append t "colvar \{\n    name phi$i\n    dihedral \{\n        group1 \{ atomNumbers $a \}\n        group2 \{ atomNumbers [expr {$a + 21}] \}\n        group3 \{ atomNumbers [expr {$a + 45}] \}\n        group4 \{ atomNumbers [expr {$a + 67}] \}\n    \}\n\}\n"
        }
    }
    return $t
}
# A column as the module gives it: strings. Distances: an autoregressive
# series (every third one slow); dihedrals: diffusion across the period.
proc series {id n} {
    set out {}
    expr {srand(1 + [string length $id] * 1000 + [scan [regsub -all {\D} $id ""] %d])}
    set k [scan [regsub -all {\D} $id ""] %d]
    set x 0.0
    if {[string match phi* $id]} {
        for {set i 0} {$i < $n} {incr i} {
            set x [expr {$x + 40.0 * (rand() - 0.5)}]
            set x [expr {$x - 360.0 * floor(($x + 180.0) / 360.0)}]
            lappend out [format %.14g $x]
        }
    } else {
        set a [expr {$k % 3 == 2 ? 0.999 : 0.9}]
        for {set i 0} {$i < $n} {incr i} {
            set x [expr {$a * $x + rand() - 0.5}]
            lappend out [format %.14g [expr {10.0 + $x}]]
        }
    }
    return $out
}
# A finished job with synthetic values (the state in which _job_step calls
# finish).
proc finished_job {} {
    set j [::CVDash::Core::prepare 0 -1 1]
    set n [llength [dict get $j frames]]
    set data {}
    foreach id [dict get $j ids] { dict set data $id [series $id $n] }
    dict set j data $data
    dict set j k $n
}
proc settings {args} { foreach {k v} $args { set ::CVDash::GUI::S($k) $v } }
proc canvas_of {key} { return .cvdash.pw.right.nb.$key.c }

#---------------------------------------------------------------------------
# Scenarios
#---------------------------------------------------------------------------

# Costs with C colvars over N frames.
proc scenario_window {m N C} {
    cvdash reset
    cvdash attach $m
    count_cv
    cvdash config [config $C] -quiet 1
    update
    ::CVDash::GUI::show_tab timeline
    settings tl_mode overlay tl_avg 0
    set ::J [finished_job]
    say ""
    say "N = $N frames, C = $C columns"
    say [format "  %-44s %8s %8s" "action (ms)" busy longest]
    # the end of a job, as _job_step does it, with five rows selected
    ::CVDash::Core::publish [::CVDash::Core::finish $::J]
    ::CVDash::GUI::series_changed
    ::CVDash::GUI::select_colvars {d0 d1 d2 phi3 phi4}
    action {}
    set ::J [finished_job]
    say_action "End of a job" [action {
        ::CVDash::Core::publish [::CVDash::Core::finish $::J]
        ::CVDash::GUI::series_changed
    }]
    # ... its parts, with fresh values
    set ::J [finished_job]
    say_ms "   part: finish (check the values)" [ms { set ::R [::CVDash::Core::finish $::J] }]
    ::CVDash::Core::publish $::R
    say_ms "   part: statistics of the table" [ms {::CVDash::GUI::update_stats}]
    say_ms "   part: table, statistics kept" [med 5 {::CVDash::GUI::populate}]
    say_ms "   part: values at the frame" [med 5 {::CVDash::GUI::update_now}]
    update
    # rows selected
    ::CVDash::GUI::select_colvars {d0}; action {}
    array unset ::CVDash::Core::info_cache stats,*
    say_action "Select a row (slow series)" [action {::CVDash::GUI::select_colvars {d2}}]
    say_action "Select it again (statistics kept)" [action {::CVDash::GUI::select_colvars {d0}; update; ::CVDash::GUI::select_colvars {d2}}]
    # a change of the configuration, without computing the series
    say_action "Add a colvar" [action {cvdash config "colvar \{\n    name new\n    distance \{\n        group1 \{ atomNumbers 3 \}\n        group2 \{ atomNumbers 50 \}\n    \}\n\}" -quiet 1}]
    say_action "Edit a colvar (the module built again)" [action {cvdash config [cvdash text new] -replace new -quiet 1}]
    say_action "Delete a colvar" [action {cvdash delete new}]
    if {$C > 5 && $C != [lindex $::Cs 1]} return
    scenario_plots $N
}

# Until a second plot is drawn, no item uses the plots' fonts while a plot is
# being redrawn (its canvas is emptied first): Tk then frees them, and opens
# them again at each "font measure". Measured once, with and without a label
# that keeps them; the other scenarios run with several plots drawn.
proc scenario_fonts {m} {
    cvdash reset
    cvdash attach $m
    count_cv
    cvdash config [config 5] -quiet 1
    ::CVDash::Core::publish [::CVDash::Core::finish [finished_job]]
    ::CVDash::GUI::series_changed
    ::CVDash::GUI::show_tab timeline
    ::CVDash::GUI::select_colvars {d0 d1 d2 phi3 phi4}
    action {}
    say ""
    say_ms "Time series, no other plot drawn yet" [med 5 {::CVDash::GUI::redraw}]
    foreach f {CvdSmall CvdText} { label .cvdash.keep$f -font $f }
    say_ms "   with the fonts kept in use" [med 5 {::CVDash::GUI::redraw}]
    foreach f {CvdSmall CvdText} { destroy .cvdash.keep$f }
    ::CVDash::GUI::show_tab dist
    action {}
}

proc scenario_plots {N} {
    # (series of the configuration as it is now, after the edits above)
    ::CVDash::Core::publish [::CVDash::Core::finish [finished_job]]
    ::CVDash::GUI::series_changed
    say [format "  %-44s %8s %8s  %s" "plots of 5 columns (ms)" code "+paint" "canvas items"]
    foreach {key opts sel label} {
        timeline {tl_mode overlay tl_avg 0}  {d0 d1 d2 phi3 phi4} "Time series, one axis"
        timeline {tl_mode overlay tl_avg 0}  {d0 d1 d2}           "   linear only"
        timeline {tl_mode overlay tl_avg 0}  {phi3 phi4}          "   periodic only"
        timeline {tl_mode stacked tl_avg 0}  {d0 d1 d2 phi3 phi4} "Time series, one axis each"
        timeline {tl_mode overlay tl_avg 51} {d0 d1 d2}           "Time series, linear, running mean"
        dist {dist_show density} {d0 d1 d2}  "Distribution, 3 linear"
        dist {dist_show pmf}     {phi3 phi4} "Free energy, 2 periodic"
        pair {pair_show points}  {d0 phi3}   "2D, points"
        pair {pair_show density} {d0 phi3}   "2D, density"
        corr {corr_show matrix}  {}          "Correlation matrix (kept)"
        corr {corr_show acf}     {d0 d1 d2 phi3 phi4} "Autocorrelations (kept)"
    } {
        settings {*}$opts
        ::CVDash::GUI::select_colvars $sel
        ::CVDash::GUI::show_tab $key
        action {} 100
        set code [med 5 {::CVDash::GUI::redraw; update idletasks; winfo pointerxy .}]
        set t [med 5 {::CVDash::GUI::redraw}]
        paint
        say [format "  %-44s %8.2f %8.2f  %d" $label $t $code [llength [[canvas_of $key] find all]]]
        set first [expr {$key eq "timeline" && $label eq "Time series, one axis"}]
        if {$first || $key in {dist pair} && $opts ne {pair_show density}} {
            scenario_pointer $key
        }
        if {$first} { scenario_wheel }
    }
}
# Moving the pointer, and VMD's frame.
proc scenario_pointer {key} {
    set c [canvas_of $key]
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    set ::K $key; set ::KC $c
    set t [ms [list apply {{key c x0 x1 y} {
        for {set i 0} {$i < 100} {incr i} { ::CVDash::GUI::_hover $key $c [expr {$x0 + ($x1 - $x0) * $i / 99.0}] $y }
    }} $key $c $x0 $x1 [expr {($y0 + $y1) / 2.0}]]]
    say_ms "   hover, per move" [expr {$t / 100.0}]
    set nf [molinfo $::CVDash::Core::molid get numframes]
    set l {}; set lp {}
    array set ::cnt {cv 0}
    set s $::CVDash::GUI::S(track_frame); set ::CVDash::GUI::S(track_frame) 0
    for {set i 0} {$i < 20} {incr i} {
        animate goto [expr {($i * 37 + 1) % $nf}]
        lappend l [ms {::CVDash::GUI::_frame_changed}]
        lappend lp [expr {[lindex $l end] + [ms paint]}]
    }
    set ::CVDash::GUI::S(track_frame) $s
    say_ms "   frame change, table and marker" [median $l] [format "+paint %.2f, %.1f cv update" [median $lp] [expr {$::cnt(cv) / 20.0}]]
    # the marker alone: what would remain without the table's update
    say_ms "   marker alone, with paint" [med 20 {::CVDash::Plots::cursor_$::K $::KC; paint}]
}
proc scenario_wheel {} {
    set c [canvas_of timeline]
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    set ::WX [expr {int(($x0 + $x1) / 2)}]; set ::WY [expr {int(($y0 + $y1) / 2)}]
    say_action "Wheel: 10 steps at once" [action {
        for {set i 0} {$i < 10} {incr i} { ::CVDash::GUI::_wheel timeline [canvas_of timeline] $::WX $::WY 120 }
    }]
    ::CVDash::GUI::zoom_all
    update
}

# Gradients and forces of colvars on A atoms, and large atom lists.
proc scenario_atoms {A} {
    set m [molecule $A 20]
    cvdash reset
    cvdash attach $m
    count_cv
    set ids {}; set h1 {}; set h2 {}
    for {set i 1} {$i <= $A} {incr i} { lappend ids $i; lappend [expr {$i <= $A / 2 ? "h1" : "h2"}] $i }
    foreach v {ids h1 h2} {
        set l [set $v]; set rows {}
        for {set i 0} {$i < [llength $l]} {incr i 12} { lappend rows [join [lrange $l $i [expr {$i + 11}]] " "] }
        set $v "atomNumbers \{\n            [join $rows "\n            "]\n        \}"
    }
    set cfg "colvar \{\n    name rg\n    gyration \{\n        atoms \{ $ids \}\n    \}\n\}\n"
    append cfg "colvar \{\n    name dv\n    distanceVec \{\n        group1 \{ $h1 \}\n        group2 \{ $h2 \}\n    \}\n\}\n"
    append cfg "harmonic \{\n    name h1\n    colvars rg\n    centers 1\n    forceConstant 1\n\}\n"
    append cfg "harmonic \{\n    name h2\n    colvars rg\n    centers 2\n    forceConstant 1\n\}\n"
    set ::cfgA $cfg
    say ""
    say "A = $A atoms (configuration: [string length $cfg] characters)"
    say_ms "Apply the configuration" [ms {cvdash config $::cfgA -quiet 1}]
    action {}
    say_ms "   colvar_info of both, afresh" [med 5 {
        array unset ::CVDash::Core::info_cache cv,*
        ::CVDash::Core::colvar_info rg; ::CVDash::Core::colvar_info dv
    }]
    say_ms "   of which Config::components" [med 5 {
        foreach c {rg dv} { ::CVDash::Config::components [dict get [::CVDash::Core::block colvar $c] text] }
    }]
    say_action "Edit the large colvar" [action {cvdash config [cvdash text rg] -replace rg -quiet 1}]
    say_ms "cv frame + cv update" [med 5 {cv frame 1; cv update}]
    set ::CVDash::GUI::S(track_frame) 0
    foreach {what cvs bs label} {
        grads  rg {} "Gradient of a scalar colvar"
        grads  dv {} "Gradients of a vector colvar (3 components)"
        forces {} h1 "Forces of one bias"
        forces {} {h1 h2} "Forces of two biases"
    } {
        cvdash view clear
        ::CVDash::Viz::set_targets $cvs $bs
        ::CVDash::Viz::show $what on
        ::CVDash::Viz::redraw
        set reps [expr {$A > 1000 ? 3 : 8}]
        array set ::cnt {cv 0}
        set l {}
        for {set i 0} {$i < $reps} {incr i} {
            animate goto [expr {$i + 2}]
            # (the trace would draw again when idle)
            lappend l [ms {::CVDash::Viz::redraw}]
            catch {after cancel ::CVDash::Viz::_redraw}; set ::CVDash::Viz::pending 0
        }
        set n [llength $::CVDash::Viz::gids]
        set cvn [expr {$::cnt(cv) / double($reps)}]
        say_ms $label [median $l] [format "%d graphics items, %.1f cv update" $n $cvn]
        # what the parts cost
        if {$what eq "grads"} {
            set ::P $cvs
            say_ms "   of which the gradients" [med 3 {
                foreach k [expr {$::P eq "dv" ? {0 1 2} : 0}] { ::CVDash::Viz::gradient $::P $k }
            }]
        } else {
            set ::P $bs
            say_ms "   of which the forces" [med 3 { foreach b $::P { ::CVDash::Viz::bias_forces $b } }]
        }
        say_ms "   of which deleting the arrows" [ms {::CVDash::Viz::clear_graphics}]
    }
    cvdash view clear
    set ::CVDash::GUI::S(track_frame) 1
    cvdash reset
    mol delete $m
    update
}

# Importing a colvars.traj with more rows than frames.
proc scenario_traj {m} {
    cvdash reset
    cvdash attach $m
    set nf [molinfo $m get numframes]
    say ""
    foreach stride {1 10 100} {
        set n [expr {$stride * $nf}]
        if {$n > 100000} continue
        set f [file join $::out scaling_$stride.colvars.traj]
        set fh [open $f w]
        puts $fh "# step         a b c d e f g h i j"
        for {set i 0} {$i <= $n} {incr i} {
            set row [format %12d $i]
            for {set k 0} {$k < 10} {incr k} { append row [format " %21.14e" [expr {sin(0.01 * $i + $k)}]] }
            puts $fh $row
        }
        close $fh
        set ::F $f
        say_ms "Import [expr {$n + 1}] rows × 10 columns, $nf frames" [ms {cvdash traj load $::F}]
        file delete $f
        foreach e [::CVDash::Core::imports] { ::CVDash::Core::remove_import [dict get $e tag] }
    }
}

#---------------------------------------------------------------------------

proc run_all {} {
    set ::CVDash::GUI::S(auto_compute) 0
    set m [molecule 1000 [lindex $::Ns 0]]
    cvdash attach $m
    cvdash
    update
    ::CVDash::GUI::set_appearance 12 medium
    settings auto_compute 0
    update
    count_calls
    set c [canvas_of timeline]
    say "VMD [vmdinfo version], Colvars [::CVDash::Core::version], Tk [info patchlevel]; compiled backend: [expr {$::CVDash::Stats::native ? "used" : "not used ($::CVDash::Stats::native_note)"}]; plot [winfo width $c] × [winfo height $c] px"
    scenario_fonts $m
    foreach N $::Ns {
        grow $m $N
        foreach C $::Cs { scenario_window $m $N $C }
        if {$N == 1000} { scenario_traj $m }
        # the most points drawn one by one
        if {$N < 7999 && [lindex $::Ns end] > 7999 && $N == [lindex $::Ns end-1]} {
            grow $m 7999
            cvdash reset; cvdash attach $m; count_cv
            cvdash config [config 5] -quiet 1
            ::CVDash::Core::publish [::CVDash::Core::finish [finished_job]]
            ::CVDash::GUI::series_changed
            settings pair_show points
            ::CVDash::GUI::select_colvars {d0 phi3}
            ::CVDash::GUI::show_tab pair
            action {}
            say ""
            say_ms "2D points at N = 7999, with paint" [med 5 {::CVDash::GUI::redraw; paint}] \
                "[llength [[canvas_of pair] find withtag points]] points"
        }
    }
    mol delete $m
    foreach A $::As { scenario_atoms $A }
    say ""
    say "done"
}
if {[catch run_all err]} { say "ERROR $::errorInfo" }
close $::rep
quit
