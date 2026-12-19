# Windowed: the window, every plot and option, hover and click, the
# tables, the editor (apply, refused text, rollback), the 3D view,
# sessions, export, figures, a movie, appearance.
#   cd vmd/cv_dashboard; CVDASH_OUT=/tmp/cvd vmd -e tests/test_gui.tcl < /dev/null
#   grep -E "FAIL|RESULT" /tmp/cvd/gui.log
source [file join [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}] tests common.tcl]
set ::logf [open [file join $::out gui.log] w]
# (VMD's windowed console is not stdout: everything goes to the log)
rename puts _puts
proc puts {args} {
    if {[llength $args] == 1} { _puts $::logf [lindex $args 0]; flush $::logf; return }
    _puts {*}$args
}
# Dialogs answer at once (the tests run unattended); their messages are kept.
set ::dialogs {}
set ::answer yes
proc tk_messageBox {args} {
    lappend ::dialogs [dict get $args -message]
    set t [expr {[dict exists $args -type] ? [dict get $args -type] : "ok"}]
    switch -- $t { yesno { return $::answer } okcancel { return [expr {$::answer eq "yes" ? "ok" : "cancel"}] } default { return ok } }
}
proc wait_series {} {
    for {set i 0} {$i < 300 && ([::CVDash::Core::current_job] ne "" || $::CVDash::GUI::S(busy))} {incr i} { after 20; update }
    for {set i 0} {$i < 30} {incr i} { after 10; update }
}
proc canvas_of {key} { return .cvdash.pw.right.nb.$key.c }
# A plot drawn or a message, but no error.
proc plot_no_error {key} {
    set c [canvas_of $key]
    foreach id [$c find all] {
        if {[$c type $id] eq "text" && [$c itemcget $id -text] eq "Plot error"} { return 0 }
    }
    return 1
}
proc plot_ok {key} {
    set c [canvas_of $key]
    # a plot that failed shows "Plot error"
    foreach id [$c find all] {
        if {[$c type $id] eq "text" && [$c itemcget $id -text] eq "Plot error"} { return 0 }
    }
    expr {[llength [$c find all]] > 5}
}

set ::CVDash::Prefs::file ""
set m [load_system 99]
cvdash config $::cfg -quiet 1
set w [cvdash]
update
check "window opens" {[winfo exists .cvdash] && $w eq ".cvdash"}
wait_series
check "the series are computed on opening" {[::CVDash::Core::has_data] && [llength [::CVDash::Core::frames]] == 100}
check "the colvar table lists the colvars" {[.cvdash.pw.left.cvs.tf.t children {}] eq {c:d1 c:ang c:phi c:dv}}
check "a vector has its components" {[.cvdash.pw.left.cvs.tf.t children c:dv] eq {k:dv:1 k:dv:2 k:dv:3}}
check "the biases are folded, and counted" {![winfo ismapped .cvdash.pw.left.bias] && [.cvdash.pw.left.biast cget -text] eq "▸ Biases (2)"}
.cvdash.pw.left.biast invoke; update
check "   a click shows them" {[winfo ismapped .cvdash.pw.left.bias] && [.cvdash.pw.left.biast cget -text] eq "▾ Biases (2)"}
check "the bias table" {[.cvdash.pw.left.bias.tf.t children {}] eq {b:h1 b:harmonicwalls1}}
animate goto 12
update; after 200; update
set now [.cvdash.pw.left.cvs.tf.t set c:d1 now]
check "the Now column follows the frame" {[near $now [measure bond {4 199} molid $m frame 12] 1e-3]}
set T .cvdash.pw.left.cvs.tf.t
check "Mean and SD: not by default" {[$T cget -displaycolumns] eq "now" && [$T set c:d1 mean] eq ""}
set w0 [winfo reqwidth .cvdash.pw.left]
set ::CVDash::GUI::S(show_stats) 1; ::CVDash::GUI::_stats_visible; update
set w1 [winfo reqwidth .cvdash.pw.left]
set ::CVDash::GUI::S(show_stats) 0; ::CVDash::GUI::_stats_visible; update
check "   the panel is narrower without them ($w0, $w1 px)" {$w0 < $w1 && [winfo reqwidth .cvdash.pw.left] == $w0}
set ::CVDash::GUI::S(show_stats) 1; ::CVDash::GUI::_stats_visible; update
check "Mean and SD are shown on request" {[$T cget -displaycolumns] eq {now mean sd}}
check "   with their values" {[.cvdash.pw.left.cvs.tf.t set c:d1 mean] ne "" && [.cvdash.pw.left.cvs.tf.t set k:dv:2 sd] ne ""}

#--- every plot and its options
::CVDash::GUI::select_colvars {d1 ang}
update
foreach key {timeline dist pair energy forces corr} {
    ::CVDash::GUI::show_tab $key
    update
    check "plot $key draws" {[plot_ok $key]}
}
foreach {key opt vals} {
    timeline tl_mode {auto overlay stacked}  timeline tl_avg {0 11}  timeline tl_unwrap {0 1}  timeline x_axis {frame time}
    dist dist_show {density counts pmf}  dist dist_bins {auto 20}  dist dist_cum {0 1}
    pair pair_show {points density fe}  pair pair_path {0 1}  pair pair_swap {0 1}
    energy en_total {0 1}  forces fo_show {colvars atoms}  corr corr_show {matrix acf}
} {
    ::CVDash::GUI::show_tab $key
    foreach v $vals {
        set ::CVDash::GUI::S($opt) $v
        ::CVDash::GUI::redraw
        update
        check "plot $key with $opt $v" {[plot_ok $key]}
    }
}
foreach {k v} {tl_mode auto tl_avg 0 tl_unwrap 0 x_axis frame dist_show density dist_bins auto dist_cum 0 pair_show points
               pair_path 0 pair_swap 0 fo_show colvars corr_show matrix} { set ::CVDash::GUI::S($k) $v }
::CVDash::GUI::select_colvars {}
foreach key {timeline dist pair corr} {
    ::CVDash::GUI::show_tab $key
    update
    check "plot $key with nothing selected (every colvar)" {[plot_ok $key]}
}

#--- a series without values in the frames shown (an imported column with gaps)
set tf [file join $::out gaps.colvars.traj]
set fh [open $tf w]; puts $fh "# step x"
for {set i 0} {$i <= 100} {incr i} { puts $fh [format "%d %s" $i [expr {$i < 60 ? "nan" : $i * 0.1}]] }
close $fh
set tag [cvdash traj load $tf]
update
::CVDash::GUI::select_columns [list d1 traj:$tag:x]
set ::CVDash::GUI::S(win_from) 0; set ::CVDash::GUI::S(win_to) 40
foreach {key opt val} {timeline tl_mode stacked timeline tl_mode overlay dist dist_mean 1 pair pair_show points corr corr_show matrix corr corr_show acf} {
    set ::CVDash::GUI::S($opt) $val
    ::CVDash::GUI::show_tab $key
    update
    check "plot $key ($opt $val) with a series missing in the frames shown" {[plot_no_error $key]}
}
set ::CVDash::GUI::S(win_from) ""; set ::CVDash::GUI::S(win_to) ""
set ::CVDash::GUI::S(corr_show) matrix; set ::CVDash::GUI::S(tl_mode) auto
cvdash traj remove $tag

#--- the compiled plot lines: the Tcl ones, exactly
if {[::CVDash::Stats::native_has polyline]} {
    set c [canvas_of timeline]
    ::CVDash::GUI::show_tab timeline
    update
    expr {srand(5)}
    set same 1
    foreach n {300 5000} {
        set xs {}; set ys {}
        for {set i 0} {$i < $n} {incr i} { lappend xs $i; lappend ys [expr {$i % 97 == 3 ? "" : 100.0 * rand()}] }
        set a [::CVDash::Plots::_line $c $xs $ys]
        set pa [::CVDash::Plot::wrapped_runs $c $xs [lmap y $ys {expr {$y eq "" ? "" : 3.6 * $y - 180}}] 360.0]
        set ::CVDash::Stats::native 0
        set b [::CVDash::Plots::_line $c $xs $ys]
        set pb [::CVDash::Plot::wrapped_runs $c $xs [lmap y $ys {expr {$y eq "" ? "" : 3.6 * $y - 180}}] 360.0]
        set ::CVDash::Stats::native 1
        if {$a ne $b || $pa ne $pb || [llength $a] < 20 || [llength $pa] < 2} { set same 0 }
    }
    check "compiled plot lines and periodic runs = the Tcl ones (every point, and pixel columns)" {$same}
}

#--- hover, click, zoom
::CVDash::GUI::select_colvars {d1}
::CVDash::GUI::show_tab timeline
update
set c [canvas_of timeline]
lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
set x [expr {($x0 + $x1) / 2.0}]; set y [expr {($y0 + $y1) / 2.0}]
set txt [::CVDash::Plots::hover_timeline $c $x $y]
check "hover: the frame and the value" {[string match "frame *: d1 *" $txt]}
::CVDash::GUI::_press timeline $c $x $y 0
::CVDash::GUI::_release timeline $c $x $y
update
set f [molinfo $m get frame]
check "click: VMD goes to that frame (got $f)" {abs($f - 50) <= 2}
::CVDash::Plots::wheel_timeline $c $x $y 120
check "scroll zooms the frames shown" {$::CVDash::GUI::S(win_from) ne "" && $::CVDash::GUI::S(win_to) - $::CVDash::GUI::S(win_from) < 99}
set a $::CVDash::GUI::S(win_from)
::CVDash::GUI::_press timeline $c $x $y 0
::CVDash::GUI::_motion timeline $c [expr {$x + 60}] $y
::CVDash::GUI::_release timeline $c [expr {$x + 60}] $y
check "drag moves them" {$::CVDash::GUI::S(win_from) < $a}
::CVDash::GUI::zoom_all
foreach k {1 2 3} { ::CVDash::Plots::wheel_timeline $c $x $y 120; update }
set z [list $::CVDash::GUI::S(win_from) $::CVDash::GUI::S(win_to)]
::CVDash::GUI::_press timeline $c $x $y 0
set l {}
foreach dx {40 80 120} { ::CVDash::GUI::_motion timeline $c [expr {$x + $dx}] $y; update; lappend l $::CVDash::GUI::S(win_from) }
::CVDash::GUI::_release timeline $c [expr {$x + 120}] $y
update
check "a drag goes on after each redraw ($l)" {[lindex $l 0] > [lindex $l 1] && [lindex $l 1] > [lindex $l 2]}
check "   and keeps the number of frames" {abs($::CVDash::GUI::S(win_to) - $::CVDash::GUI::S(win_from) - [lindex $z 1] + [lindex $z 0]) <= 1}
# off centre, the steps one by one and at once
set x2 [expr {$x0 + 0.25 * ($x1 - $x0)}]
::CVDash::GUI::zoom_all; update
foreach k {1 2 3 4} { ::CVDash::Plots::wheel_timeline $c $x2 $y 120; update }
set z [list $::CVDash::GUI::S(win_from) $::CVDash::GUI::S(win_to)]
::CVDash::GUI::zoom_all; update
set ::ndraw 0
trace add execution ::CVDash::Plots::draw_timeline enter {incr ::ndraw;#}
foreach k {1 2 3 4} { ::CVDash::Plots::wheel_timeline $c $x2 $y 120 }
update
trace remove execution ::CVDash::Plots::draw_timeline enter {incr ::ndraw;#}
check "scroll steps at once: one redraw ($::ndraw)" {$::ndraw == 1}
check "   and the frames of steps one by one ($z)" {$z eq [list $::CVDash::GUI::S(win_from) $::CVDash::GUI::S(win_to)]}
#--- the values of the table: from the series; F5: from the module
cvdash -quiet 1
update
animate goto 20; after 200; update
set tv .cvdash.pw.left.cvs.tf.t
proc visit {f g} { foreach x [list $f $g] { animate goto $x; update; after 200; update } }
set v0 [$tv set c:d1 now]
set s [atomselect $m "index 4" frame 20]; set p0 [$s get {x y z}]
$s moveby {25 0 0}
visit 21 20
check "atoms moved by hand: the table shows the series" {[$tv set c:d1 now] eq $v0}
::CVDash::GUI::refresh_all; update
set v1 [$tv set c:d1 now]
check "   F5: the module's value ($v0, $v1)" {$v1 ne $v0 && [near $v1 [measure bond {4 199} molid $m frame 20] 1e-3]}
visit 21 20
check "   the series again after a change of frame" {[$tv set c:d1 now] eq $v0}
set ::CVDash::GUI::S(series_values) 0
::CVDash::GUI::_source_changed
visit 21 20
check "   the option off: the module's at every frame" {[$tv set c:d1 now] eq $v1}
set ::CVDash::GUI::S(series_values) 1
$s set {x y z} $p0; $s delete
::CVDash::GUI::_source_changed
#--- tables filled again: one redraw; a new selection is still drawn
::CVDash::GUI::show_tab timeline; after 80; update
set ::ndraw 0
trace add execution ::CVDash::Plots::draw_timeline enter {incr ::ndraw;#}
::CVDash::GUI::select_colvars {ang}; after 80; update; after 80; update
check "a selection is drawn ($::ndraw)" {$::ndraw == 1}
set ::ndraw 0
::CVDash::GUI::series_changed; after 80; update; after 80; update
check "new series: one redraw ($::ndraw)" {$::ndraw == 1}
trace remove execution ::CVDash::Plots::draw_timeline enter {incr ::ndraw;#}
#--- a zoomed plot of time follows the frame, moving once per width
proc win {} { list $::CVDash::GUI::S(win_from) $::CVDash::GUI::S(win_to) }
proc go {f} { animate goto $f; update; after 200; update; win }
set moves {}
animate goto 8; update; after 200; update
set ::CVDash::GUI::S(win_from) 5; set ::CVDash::GUI::S(win_to) 14
::CVDash::GUI::redraw
foreach f {14 15 20 14 29 0} { lappend moves [go $f] }
check "zoomed time series: follows the frame ($moves)" {$moves eq {{5 14} {15 24} {15 24} {5 14} {25 34} {0 9}}}
check "   the cursor is shown" {[llength [.cvdash.pw.right.nb.timeline.c find withtag cursor]] > 0}
::CVDash::GUI::show_tab dist
check "   not from the other plots" {[go 20] eq {0 9}}
::CVDash::GUI::show_tab timeline
::CVDash::GUI::zoom_all
check "   nor when all frames are shown" {[go 25] eq {{} {}}}
check "tabs: the correlation before the biases' plots" {[dict keys $::CVDash::GUI::tabs] eq {timeline dist pair corr energy forces}}
#--- slow 3D graphics wait for the frame to stay
::CVDash::GUI::select_colvars {d1}; after 80; update; after 80; update
cvdash view grads on
update
set ::CVDash::Viz::slow -1
set ::nviz 0
trace add execution ::CVDash::Viz::_update_graphics enter {incr ::nviz;#}
foreach f {30 31 32 33} { animate goto $f; update; after 20; update }
set n1 $::nviz
after 400; update
check "slow 3D graphics: drawn once the frame stays ($n1, $::nviz)" {$n1 == 0 && $::nviz == 1}
animate goto 34
::CVDash::Viz::flush
check "   or before rendering" {$::nviz == 2}
trace remove execution ::CVDash::Viz::_update_graphics enter {incr ::nviz;#}
set ::CVDash::Viz::slow 50
cvdash view clear
::CVDash::GUI::select_colvars {d1}; after 80; update
check "the plot fonts stay in use" {[winfo exists .cvdash_fonts] && ![winfo ismapped .cvdash_fonts]}
::CVDash::GUI::zoom_all
check "double-click: all frames" {$::CVDash::GUI::S(win_from) eq ""}
::CVDash::GUI::show_tab dist
update
set c [canvas_of dist]
lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
::CVDash::GUI::_press dist $c [expr {$x0 + 3}] [expr {($y0 + $y1) / 2}] 0
update
set k [::CVDash::Core::frame_to_sample [molinfo $m get frame]]
lassign [cvdash series d1] - dv
check "distribution click: a frame with a small value" {[lindex $dv $k] <= [::CVDash::Stats::quantile [lsort -real $dv] 0.1]}
# (the series plotted first, with periodic values as on the axis)
proc dist_rank {} {
    lassign [::CVDash::Plots::_dist_order $::c] ks vs
    lsearch -exact $ks [::CVDash::Core::frame_to_sample [molinfo $::m get frame]]
}
focus -force $c; update
event generate $c <Home>; update
check "distribution keys: Home, the lowest value" {[dist_rank] == 0}
set seen {}; set vals {}
for {set i 0} {$i < 100} {incr i} {
    set f [molinfo $m get frame]
    lappend seen $f
    set v [lindex [::CVDash::Core::values [lindex $::CVDash::Plots::hit($c,dist) 0 0]] [::CVDash::Core::frame_to_sample $f]]
    lassign $::CVDash::Plots::hit($c,dist) - lo hi - - - per period
    if {$per} { set v [::CVDash::Stats::wrap $v $period [expr {($lo + $hi) / 2.0}]] }
    lappend vals $v
    event generate $c <Right>; update
}
check "distribution keys: Right, every frame in the order of the values" \
    {[llength [lsort -unique $seen]] == 100 && $vals eq [lsort -real $vals] && $seen ne [lsort -integer $seen]}
check "distribution keys: stops at the highest value" {[molinfo $m get frame] == [lindex $seen end]}
event generate $c <Shift-Left>; update
check "distribution keys: Shift+Left, 10 values down" {[dist_rank] == 89}
event generate $c <End>; update
check "distribution keys: End, the highest value" {[dist_rank] == 99}
# a range of frames that does not contain the current one
set ::CVDash::GUI::S(win_from) 20; set ::CVDash::GUI::S(win_to) 60
animate goto 80
::CVDash::GUI::redraw; update
set v80 [lindex [::CVDash::Core::values [lindex $::CVDash::Plots::hit($c,dist) 0 0]] 80]
lassign $::CVDash::Plots::hit($c,dist) - lo hi - - - per period
if {$per} { set v80 [::CVDash::Stats::wrap $v80 $period [expr {($lo + $hi) / 2.0}]] }
lassign [::CVDash::Plots::_dist_order $c] ks vs
set below [llength [lmap v $vs {expr {$v <= $v80 ? $v : [continue]}}]]
event generate $c <Right>; update
check "distribution keys: from a frame outside the range, the next value" {[dist_rank] == min($below, [llength $ks] - 1)}
animate goto 80; update
event generate $c <Left>; update
check "distribution keys: from a frame outside the range, the value before" {[dist_rank] == max($below - 1, 0)}
set ::CVDash::GUI::S(win_from) ""; set ::CVDash::GUI::S(win_to) ""
::CVDash::GUI::redraw; update
::CVDash::GUI::select_colvars {d1 ang}
::CVDash::GUI::show_tab pair
update
set c [canvas_of pair]
set k 30
set px [::CVDash::Plot::X $c [lindex [cvdash series d1] 1 $k]]
set py [::CVDash::Plot::Y $c [lindex [cvdash series ang] 1 $k]]
::CVDash::GUI::_press pair $c $px $py 0
check "2D click: the frame of that point" {[molinfo $m get frame] == $k}
set txt [::CVDash::Plots::hover_pair $c $px $py]
check "2D hover: the frame of the point under the pointer ($txt)" {[string match "frame $k: d1 *" $txt]}
# a place of the plot far from every point: the values there, and a click
# goes to the nearest frame all the same
lassign [::CVDash::Plot::area $c] ax0 ay0 ax1 ay1
set best ""
foreach cx [list [expr {$ax0 + 2}] [expr {$ax1 - 2}]] {
    foreach cy [list [expr {$ay0 + 2}] [expr {$ay1 - 2}]] {
        set dmin ""; set kmin -1; set kk 0
        foreach x [lindex [cvdash series d1] 1] y [lindex [cvdash series ang] 1] {
            set d [expr {hypot([::CVDash::Plot::X $c $x] - $cx, [::CVDash::Plot::Y $c $y] - $cy)}]
            if {$dmin eq "" || $d < $dmin} { set dmin $d; set kmin $kk }
            incr kk
        }
        if {$best eq "" || $dmin > [lindex $best 0]} { set best [list $dmin $kmin $cx $cy] }
    }
}
lassign $best dmin kmin cx cy
check "2D hover far from the points ([format %.0f $dmin] px): the values there" {$dmin < 12 || ![string match "frame *" [::CVDash::Plots::hover_pair $c $cx $cy]]}
::CVDash::GUI::_press pair $c $cx $cy 0
check "2D click far from the points: the nearest frame" {[molinfo $m get frame] == $kmin}
animate goto $k
update
::CVDash::GUI::show_tab corr
update
set c [canvas_of corr]
lassign $::CVDash::Plots::hit($c,matrix) ids R left top cell n
::CVDash::GUI::_press corr $c [expr {$left + 1.5 * $cell}] [expr {$top + 0.5 * $cell}] 0
update
check "correlation click: the pair in the 2D plot" {$::CVDash::GUI::S(tab) eq "pair" && [::CVDash::GUI::selected_columns] eq [list [lindex $ids 0] [lindex $ids 1]]}
::CVDash::GUI::step_frame 1
check "frame keys: one frame on" {[molinfo $m get frame] == 31}
::CVDash::GUI::step_frame end
check "frame keys: the end" {[molinfo $m get frame] == 99}

#--- the 3D view follows the selection
set nreps [molinfo $m get numreps]
::CVDash::GUI::select_colvars {d1}
update; after 100; update
set ::CVDash::Viz::O(atoms) 1
::CVDash::GUI::viz_changed
update; after 100; update
check "3D: the atoms of the selected colvar" {[molinfo $m get numreps] == $nreps + 2}
::CVDash::GUI::select_colvars {ang}
update; after 150; update
check "3D: follows the selection" {[molinfo $m get numreps] == $nreps + 3}
set ::CVDash::Viz::O(grads) 1
::CVDash::GUI::viz_changed
update; after 100; update
check "3D: gradients" {[llength $::CVDash::Viz::gids] >= 6}
animate goto 5
update; after 200; update
check "3D: gradients follow the frame" {[llength $::CVDash::Viz::gids] >= 6}
::CVDash::GUI::viz_off
update; after 100; update
check "3D: hide all" {[molinfo $m get numreps] == $nreps && [llength $::CVDash::Viz::gids] == 0}

#--- the editor
::CVDash::GUI::select_colvars {d1}
::CVDash::GUI::edit selected
update
# the atoms along the gradient: one colvar, one component; put back after
set s [atomselect $m all]; set xyz0 [$s get {x y z}]
.cvdash.pw.left.cvs.tf.t selection set c:dv
::CVDash::GUI::animate_gradient
check "gradient animation: a vector: one component is asked for" {[string match "Select one component of dv*" $::CVDash::GUI::S(status)]}
::CVDash::GUI::select_columns {dv[1] dv[2]}
::CVDash::GUI::status ""
::CVDash::GUI::animate_gradient
check "gradient animation: not with two components" {[string match "Select one component*" $::CVDash::GUI::S(status)]}
::CVDash::GUI::select_colvars d1
::CVDash::GUI::status ""
set t0 [clock milliseconds]
::CVDash::GUI::animate_gradient
check "gradient animation: done, the atoms are back" {[clock milliseconds] - $t0 > 1900 && $::CVDash::GUI::S(status) eq "" && [$s get {x y z}] eq $xyz0}
$s delete
# a message and a long explanation in an empty plot do not overlap
toplevel .emptyplot; pack [canvas .emptyplot.c -width 300 -height 300]; update
::CVDash::Plot::empty .emptyplot.c "No colvars" [string repeat "Define colvars with the buttons below the table. " 8]
lassign [.emptyplot.c find all] e1 e2
check "empty plot: the title is above the text" {[lindex [.emptyplot.c bbox $e1] 3] <= [lindex [.emptyplot.c bbox $e2] 1]}
destroy .emptyplot
# the keys of the 3D window, as an option
animate goto 4
::CVDash::GUI::_vmd_key {step_frame 1}
check "3D window keys: off" {[molinfo $m get frame] == 4}
set ::CVDash::GUI::S(vmd_keys) 1; ::CVDash::GUI::_vmd_keys_changed
::CVDash::GUI::_vmd_key {step_frame 1}
check "3D window keys: on" {[molinfo $m get frame] == 5}
set ::CVDash::GUI::S(vmd_keys) 0

set t .cvdash.editor.main.r.t
check "editor: the colvar's text with its comments" {[winfo exists $t] && [string match "*# between two alpha carbons*" [$t get 1.0 end]]}
check "editor: highlighted" {[llength [$t tag ranges block]] > 0 && [llength [$t tag ranges comment]] > 0}
# line numbers: one per line, a long line (wrapped) too
$t insert 3.0 "    # [string repeat {a long line } 1500]\n"
update
::CVDash::Editor::_gutter
set g .cvdash.editor.main.r.g
set nums [lmap id [$g find all] {$g itemcget $id -text}]
set top [lindex [split [$t index @0,0] .] 0]
set want {}
for {set i 0} {$i < [llength $nums]} {incr i} { lappend want [expr {$top + $i}] }
check "editor: line numbers, one per line ($nums)" {[llength $nums] >= 4 && $nums eq $want && 3 in $nums && 4 in $nums}
$t delete 3.0 4.0
$t replace 1.0 end [string map {"atomNumbers 200" "atomNumbers 250"} [$t get 1.0 end-1c]]
::CVDash::Editor::apply 0
update
animate goto 3
check "editor: apply replaces the colvar" {[near [cvdash value d1] [measure bond {4 249} molid $m frame 3] 1e-5]}
check "editor: the bias on it is kept" {"h1" in [cvdash list biases]}
set before [cvdash text]
$t replace 1.0 end "colvar \{\n    name d1\n    distance \{\n        group1 \{ atomNumbers 5 \}\n    \}\n\}"
::CVDash::Editor::apply 0
update
check "editor: a refused text shows the module's error" {[string match "*refused*group2*" $::CVDash::Editor::E(msg)]}
check "editor: and changes nothing" {[cvdash text] eq $before}
$t replace 1.0 end "colvar \{\n    name d1\n    distance \{\n"
::CVDash::Editor::apply 0
update
check "editor: an unclosed brace: its line is marked" {[llength [$t tag ranges errline]] > 0}
set ::answer yes
::CVDash::Editor::revert
::CVDash::Editor::close
check "editor: closed" {![winfo exists .cvdash.editor]}
::CVDash::GUI::edit new colvar
update
set t .cvdash.editor.main.r.t
$t replace 1.0 end "colvar \{\n    name newcv\n    distance \{\n        group1 \{ atomNumbers 10 \}\n        group2 \{ atomNumbers 40 \}\n    \}\n\}"
::CVDash::Editor::apply 1
update
check "editor: a new colvar" {"newcv" in [cvdash list] && ![winfo exists .cvdash.editor]}
wait_series
check "a new colvar: the series again (automatic)" {"newcv" in [::CVDash::Core::columns cv] && ![::CVDash::Core::stale]}
# the assistant: its tab with a new colvar, and its button
set nbe .cvdash.editor.main.l.nb
::CVDash::GUI::act new_cv; update
check "editor: the assistant's tab with a new colvar, the text ready" {[$nbe select] eq "$nbe.ai" && [$nbe tab $nbe.ai -text] eq "AI assistant"}
check "   the text not scrolled to the right" {[lindex [.cvdash.editor.main.r.t xview] 0] == 0}
::CVDash::GUI::edit new bias; update
check "   the templates with a new bias" {[$nbe select] eq "$nbe.tpl"}
::CVDash::Editor::close; update
::CVDash::GUI::edit templates colvar; update
check "   and with a colvar from a template" {[$nbe select] eq "$nbe.tpl"}
::CVDash::Editor::close; update
::CVDash::GUI::edit assistant colvar; update
check "AI assistant from the New menu: ready to type the request" {[$nbe select] eq "$nbe.ai" && [focus -lastfor .cvdash.editor] eq "$nbe.ai.request"}
# without an API key: how to give one, and nothing is sent
set ks [list $::CVDash::LLM::llm_url $::CVDash::LLM::llm_key]
set had [info exists ::env(ANTHROPIC_API_KEY)]
if {$had} { set old $::env(ANTHROPIC_API_KEY); unset ::env(ANTHROPIC_API_KEY) }
set ::CVDash::LLM::llm_key ""
set ::CVDash::LLM::llm_url "https://api.anthropic.com/v1/messages"
check "no API key: the variable to set is named" {[string match "Model:*ANTHROPIC_API_KEY*" [$nbe.ai.status cget -text]]}
check "   the panel is not stretched by it ([winfo reqwidth $nbe.ai.status] px)" {[winfo reqwidth $nbe.ai.status] < 250}
# Markdown in the replies
set lg $nbe.ai.log
::CVDash::LLM::llm_log assistant "The **force** of `d1`:\n- *one* \[exit\] \$x"
check "AI assistant: formatted reply" {[string match "*Assistant\nThe force of d1:\n\u2022 one \\\[exit\\\] \$x\n" [$lg get 1.0 end-1c]]}
check "   the styles" {[lmap t {md_bold md_code md_italic} { $lg get {*}[$lg tag ranges $t] }] eq {force d1 one} && [llength [$lg tag ranges md_bullet]] == 2}
check "   read-only, the selection visible over it" {[$lg cget -state] eq "disabled" && [lindex [$lg tag names] end] eq "sel"}
rename ::CVDash::LLM::llm_markdown ::CVDash::LLM::real_markdown
proc ::CVDash::LLM::llm_markdown {text} { error "failed" }
::CVDash::LLM::llm_log assistant "a **b**"
check "   the text as typed if the formatting fails" {[string match "*Assistant\na \\*\\*b\\*\\*\n" [$lg get 1.0 end-1c]]}
rename ::CVDash::LLM::llm_markdown ""
rename ::CVDash::LLM::real_markdown ::CVDash::LLM::llm_markdown
# the keys of the request box
rename ::CVDash::LLM::llm_generate ::CVDash::LLM::real_generate
proc ::CVDash::LLM::llm_generate {} { incr ::nsent }
set ::nsent 0
set rq $nbe.ai.request
::focus -force $rq; update
$rq insert end a
event generate $rq <Shift-Return>; update
check "request box: Shift+Enter starts a line, nothing sent" {[$rq get 1.0 end-1c] eq "a\n" && $::nsent == 0}
event generate $rq <Control-Return>; update
check "   Ctrl+Enter neither sends nor closes the editor, and says so" {$::nsent == 0 && [winfo exists .cvdash.editor] && [$rq get 1.0 end-1c] eq "a\n" && [string match "Enter sends*" [$nbe.ai.status cget -text]]}
# in the configuration, it applies and closes
rename ::CVDash::Editor::apply ::CVDash::Editor::real_apply
proc ::CVDash::Editor::apply {close_after} { lappend ::napply $close_after }
set et .cvdash.editor.main.r.t
::focus -force $et; update
set before [$et get 1.0 end-1c]
foreach k {Return KP_Enter} {
    set ::napply {}
    event generate $et <Control-$k>; update
    check "   Ctrl+$k in the configuration applies and closes, once, without a new line" {$::napply eq "1" && [$et get 1.0 end-1c] eq $before}
}
rename ::CVDash::Editor::apply ""
rename ::CVDash::Editor::real_apply ::CVDash::Editor::apply
::focus -force $rq; update
event generate $rq <Return>; update
check "   Enter sends" {$::nsent == 1 && [$rq get 1.0 end-1c] eq "a\n"}
$nbe.ai.generate configure -state disabled
event generate $rq <Return>; update
check "   but not while a request runs: the text stays" {$::nsent == 1 && [$rq get 1.0 end-1c] eq "a\n"}
$nbe.ai.generate configure -state normal
rename ::CVDash::LLM::llm_generate ""
rename ::CVDash::LLM::real_generate ::CVDash::LLM::llm_generate
$rq delete 1.0 end
$nbe.ai.request insert end "a distance"
::CVDash::LLM::llm_generate
check "   nothing is sent, the request stays" {$::CVDash::LLM::llm_chan eq "" && [$nbe.ai.request get 1.0 end-1c] eq "a distance"}
set ::env(ANTHROPIC_API_KEY) test-key
check "   not with the variable set" {[::CVDash::LLM::llm_key_hint] eq ""}
unset ::env(ANTHROPIC_API_KEY)
set ::CVDash::LLM::llm_key typed
check "   nor with a typed key" {![string match "*No API key*" [$nbe.ai.status cget -text]]}
set ::CVDash::LLM::llm_key ""
set ::CVDash::LLM::llm_url "http://localhost:11434/api/chat"
check "   nor with a local server" {![string match "*No API key*" [$nbe.ai.status cget -text]]}
if {$had} { set ::env(ANTHROPIC_API_KEY) $old }
lassign $ks ::CVDash::LLM::llm_url ::CVDash::LLM::llm_key
::CVDash::Editor::open new colvar [dict get [::CVDash::Config::templates colvar] "basic colvar"]
update
.cvdash.editor.main.r.t delete 1.0 end
.cvdash.editor.main.l.nb.tpl.list selection clear 0 end
.cvdash.editor.main.l.nb.tpl.list selection set 0
::CVDash::Editor::insert_template
check "editor: a template inserted" {[string match "*colvar \{*" [.cvdash.editor.main.r.t get 1.0 end]]}
set ::CVDash::Editor::E(seltext) "protein and [resid 5 7] and name CA"
set ::CVDash::Editor::E(auto) 1
::CVDash::Editor::insert_selection
check "editor: atoms from a selection, kept up to date" {[string match "*# VMD_selection: protein and [resid 5 7] and name CA*atomNumbers*" [.cvdash.editor.main.r.t get 1.0 end]]}
set ::answer yes
::CVDash::Editor::close

#--- table actions
::CVDash::GUI::select_colvars {newcv}
::CVDash::GUI::duplicate_selected
check "duplicate" {"newcv~1" in [cvdash list]}
::CVDash::GUI::select_colvars {newcv~1}
::CVDash::GUI::copy_selected
set clip [clipboard get]
check "copy: the text on the clipboard" {[string match "*name newcv~1*" $clip]}
::CVDash::GUI::paste_config
check "paste: a copy with a new name" {"newcv~2" in [cvdash list]}
set ::answer yes
::CVDash::GUI::select_colvars {newcv~1 newcv~2}
::CVDash::GUI::delete_selected
check "delete (confirmed)" {"newcv~1" ni [cvdash list] && "newcv~2" ni [cvdash list]}
::CVDash::GUI::select_colvars {ang}
animate goto 7
::CVDash::GUI::restrain_selected
set nb [lindex [cvdash list biases] end]
check "restrain here" {[string match harmonic* $nb] && "ang" in [dict get [::CVDash::Core::bias_info $nb] colvars]}
wait_series
::CVDash::GUI::show_tab energy
update
check "the new bias in the energy plot" {[plot_ok energy]}
cvdash delete $nb

#--- units
set ::CVDash::GUI::S(units) gromacs
::CVDash::GUI::_units_chosen
wait_series
check "units in the window" {[cvdash units] eq "gromacs"}
set ::CVDash::GUI::S(units) real
::CVDash::GUI::_units_chosen
wait_series

#--- sessions
set sf [file join $::out gui.cvdash]
set ::CVDash::GUI::S(tab) dist
::CVDash::GUI::select_colvars {phi}
set ::CVDash::GUI::S(dist_show) pmf
set ::CVDash::GUI::S(session_file) $sf
::CVDash::GUI::save_session 0
check "session saved" {[file exists $sf]}
set ::CVDash::GUI::S(dist_show) density
cvdash reset
::CVDash::GUI::config_changed 0
::CVDash::GUI::open_session_dialog $sf
update
check "session: the configuration back" {[cvdash list] eq {d1 ang phi dv newcv} && [string match "*# between two alpha carbons*" [cvdash text d1]]}
check "session: the series back" {[::CVDash::Core::has_data] && ![::CVDash::Core::stale]}
check "session: the window back" {$::CVDash::GUI::S(dist_show) eq "pmf" && [::CVDash::GUI::selected_colvars] eq {phi}}

#--- series from a script: the window keeps their frames and time per frame
cvdash -step 2 -dt 2.5 -quiet 1
wait_series
check "series from a script: their step and time per frame in Options" {$::CVDash::GUI::S(step) == 2 && $::CVDash::GUI::S(dt) == 2.5}
::CVDash::GUI::set_appearance $::CVDash::GUI::S(ui_font) $::CVDash::GUI::S(ui_window)
check "   still after the window is rebuilt" {[::CVDash::Core::dt] == 2.5}
cvdash -step 1 -dt 0 -quiet 1
wait_series

#--- export, figures, a movie
set ::CVDash::GUI::S(out_dir) [file join $::out guiexp]
set ::CVDash::GUI::S(out_prefix) g
# (the status of the selection restored above comes 40 ms later)
update; after 100; update
::CVDash::GUI::export_dialog
::CVDash::GUI::_export_run
check "export from the window: in the background" {$::CVDash::GUI::export_job ne "" && [::CVDash::GUI::busy] && ![winfo exists .cvdash.export]}
for {set i 0} {$i < 500 && $::CVDash::GUI::export_job ne ""} {incr i} { after 10; update }
check "   every file written" {[llength [glob -nocomplain [file join $::out guiexp g*]]] == 6 && ![::CVDash::GUI::busy]}
check "   and said so ($::CVDash::GUI::S(status))" {[string match "6 files written to *" $::CVDash::GUI::S(status)]}
file delete -force [file join $::out guiexp2]
set ::CVDash::GUI::S(out_dir) [file join $::out guiexp2]
::CVDash::GUI::export_dialog
::CVDash::GUI::_export_run
::CVDash::GUI::cancel
check "   cancelled at once: nothing half written" {$::CVDash::GUI::export_job eq "" && ![::CVDash::GUI::busy] && [llength [glob -nocomplain [file join $::out guiexp2 *.tmp*]]] == 0}
check "   and said so" {[string match "Export cancelled*" $::CVDash::GUI::S(status)]}
set ::CVDash::GUI::S(out_dir) [file join $::out guiexp]
# one file (File ▸ Export ▸ Statistics), the save dialog answered
set qf [file join $::out guiexp quick_stats.csv]
file delete -force $qf
rename tk_getSaveFile tk_getSaveFile_orig
proc tk_getSaveFile {args} { return $::qf }
::CVDash::GUI::quick_export stats
rename tk_getSaveFile {}
rename tk_getSaveFile_orig tk_getSaveFile
for {set i 0} {$i < 500 && $::CVDash::GUI::export_job ne ""} {incr i} { after 10; update }
check "   one file: the statistics" {[file exists $qf] && [string match "1 file written to *" $::CVDash::GUI::S(status)]}
set r [cvdash figures [file join $::out figs] -formats {png pdf} -sheet 1 -letters 1 -3d 1 -width 400 -height 260 -dpi 100]
check "figures: every plot, the 3D view and a sheet" {[llength $r] >= 14 && [file exists [file join $::out figs cvdash_sheet.png]]}
if {[::CVDash::Movie::ffmpeg] ne ""} {
    set mv [cvdash movie [file join $::out gui.mp4] -plots {timeline pair} -3d 1 -step 10 -width 640 -height 360 -quiet 1]
    check "a movie" {[file size $mv] > 1000}
} else {
    puts "SKIP movie: no ffmpeg"
}

#--- appearance: nothing cut off
foreach {font theme} {16 flat 9 host 12 auto} {
    ::CVDash::GUI::set_appearance $font compact $theme
    update
    lassign [::CVDash::GUI::needed_size] nw nh
    if {[::CVDash::GUI::_fit_screen $nw $nh] ne [list $nw $nh]} {
        puts $::logf "SKIP appearance $font pt, $theme: the screen is too small for a window of $nw x $nh"
        continue
    }
    check "appearance $font pt, $theme: the window holds its widgets" {[winfo width .cvdash] >= $nw - 2 && [winfo height .cvdash] >= $nh - 2}
}
# the 3D controls that apply to the colvars and the selection
set L .cvdash.pw.left
set D .cvdash.settings.f.l.v3d
::CVDash::GUI::settings_dialog; update
proc shown {x} { expr {[winfo manager $x] ne ""} }
proc nap {ms} { after $ms {set ::napped 1}; vwait ::napped }
::CVDash::GUI::viz_off
::CVDash::GUI::select_colvars {}; nap 200
check "3D: atoms and gradients always, the rest not" {[shown $L.show.atoms] && [shown $L.show.grads] && ![shown $L.show.rot] && ![shown $L.show.volmaps] && ![shown $L.show2.anim] && ![shown $L.show2.off]}
::CVDash::GUI::select_colvars d1; nap 200
check "3D: animation with one scalar" {[shown $L.show2.anim]}
::CVDash::GUI::select_colvars dv; nap 200
check "3D: not with a vector" {![shown $L.show2.anim]}
::CVDash::GUI::select_columns {dv[2]}; nap 200
check "3D: with one component" {[shown $L.show2.anim]}
cvdash view atoms on; nap 200
check "3D: Hide all when something is shown" {[shown $L.show2.off]}
$L.show2.off invoke; nap 200
check "3D: hidden" {![shown $L.show2.off] && !$::CVDash::Viz::O(atoms)}
cvdash config "colvar \{\n name ori\n orientation \{\n  atoms \{ atomNumbers 1 2 3 4 5 \}\n  refPositions (0,0,0) (1,0,0) (0,1,0) (0,0,1) (1,1,0)\n \}\n\}"
nap 300
check "3D: rotations with a quaternion colvar" {[shown $L.show.rot] && [shown $D.rot_f] && ![shown $D.volmaps_f]}
::CVDash::Core::delete ori; ::CVDash::GUI::config_changed 0; nap 200
check "3D: and not after it" {![shown $L.show.rot] && ![shown $D.rot_f]}
::CVDash::GUI::_settings_cancel
# running mean: a second line for each series, on one axis or on several
::CVDash::GUI::show_tab timeline
::CVDash::GUI::select_colvars {d1 ang}; nap 200
foreach mode {overlay stacked} {
    set ::CVDash::GUI::S(tl_mode) $mode
    foreach a {0 11} { set ::CVDash::GUI::S(tl_avg) $a; ::CVDash::GUI::redraw; set nl($a) [llength [[canvas_of timeline] find withtag series]] }
    check "running mean: $mode" {$nl(0) == 2 && $nl(11) == 4}
}
set ::CVDash::GUI::S(tl_mode) auto; set ::CVDash::GUI::S(tl_avg) 0
# double-click: a colvar is edited, the empty part of the table makes a new one
set T $L.cvs.tf.t
proc dbl {x y} { foreach i {1 2} { event generate $::T <ButtonPress-1> -x $x -y $y; event generate $::T <ButtonRelease-1> -x $x -y $y }; update }
wm deiconify .cvdash; update
destroy .cvdash.editor; nap 400
foreach it [$T children {}] { $T item $it -open 0 }
$T see c:d1; update
lassign [$T bbox c:d1] bx by bw bh
dbl [expr {$bx + 60}] [expr {$by + $bh / 2}]
check "double-click on a colvar: edited" {[winfo exists .cvdash.editor] && $::CVDash::Editor::mode ne "new"}
destroy .cvdash.editor; nap 600
dbl 60 [expr {[winfo height $T] - 5}]
check "double-click on the empty part: new colvar ([$T identify region 60 [expr {[winfo height $T] - 5}]])" {[winfo exists .cvdash.editor] && $::CVDash::Editor::mode eq "new"}
destroy .cvdash.editor
# settings: the 3D options apply at once, Cancel restores them but not what is shown
::CVDash::GUI::settings_dialog; update
set ::CVDash::Viz::O(atom_radius) 1.5
set ::CVDash::Viz::O(atoms) 1
::CVDash::GUI::viz_changed
::CVDash::GUI::_settings_cancel
check "settings: Cancel restores the 3D options" {$::CVDash::Viz::O(atom_radius) == 0.5 && $::CVDash::Viz::O(atoms)}
::CVDash::GUI::viz_off
::CVDash::GUI::settings_dialog; update
set ::CVDash::Viz::O(atom_radius) 1.5
::CVDash::GUI::_settings_apply
check "   OK keeps them" {$::CVDash::Viz::O(atom_radius) == 1.5}
set ::CVDash::Viz::O(atom_radius) 0.5
# settings: Cancel restores, OK applies the units
::CVDash::GUI::settings_dialog; update
set key0 $::CVDash::LLM::llm_key
set ::CVDash::LLM::llm_key changed
::CVDash::GUI::_settings_cancel
check "settings: Cancel restores the assistant's" {$::CVDash::LLM::llm_key eq $key0 && ![winfo exists .cvdash.settings]}
check "status bar: frame and units" {[string match "Frame *real*" $::CVDash::GUI::S(context)]}
check "the window fits in 800 pixels" {[lindex [::CVDash::GUI::needed_size] 1] <= 770}
set ::CVDash::GUI::S(show_opts) 1
::CVDash::GUI::panels_changed
update
check "the plot options panel" {[winfo ismapped .cvdash.pw.opts]}
set ::CVDash::GUI::S(show_left) 0
::CVDash::GUI::panels_changed
update
check "the left panel hidden" {![winfo ismapped .cvdash.pw.left]}

# statistics that take time: the table's a few rows at a time, the
# autocorrelation time after the plots (the same text in the end)
set T .cvdash.pw.left.cvs.tf.t
proc table_stats {} { global T; lmap it [concat [$T children {}] [concat {*}[lmap p [$T children {}] {$T children $p}]]] {list $it [$T set $it mean] [$T set $it sd]} }
array unset ::CVDash::Core::info_cache stats,*
::CVDash::GUI::update_stats; nap 300
set all [table_stats]
rename ::CVDash::Stats::mean_sd ::CVDash::Stats::real_mean_sd
proc ::CVDash::Stats::mean_sd {args} { after 30; ::CVDash::Stats::real_mean_sd {*}$args }
array unset ::CVDash::Core::info_cache stats,*
set t0 [clock milliseconds]
::CVDash::GUI::update_stats
set dt [expr {[clock milliseconds] - $t0}]
set nw [llength [lsearch -all [table_stats] *…*]]
check "slow statistics: the first rows at once, the others later ($dt ms, $nw waiting)" {$nw > 0 && $dt < 150}
::CVDash::GUI::populate
set t0 [clock milliseconds]
while {[clock milliseconds] - $t0 < 8000 && [lsearch [table_stats] *…*] >= 0} { nap 20 }
check "   the table filled again meanwhile: complete, the same values" {[table_stats] eq $all}
rename ::CVDash::Stats::mean_sd ""
rename ::CVDash::Stats::real_mean_sd ::CVDash::Stats::mean_sd

set keep $::CVDash::Core::analysis
set a $keep
set rep [expr {3000 / [llength [dict get $a frames]] + 1}]
dict set a frames [concat {*}[lrepeat $rep [dict get $a frames]]]
foreach id [dict get $a ids] { dict set a data $id [concat {*}[lrepeat $rep [dict get $a data $id]]] }
set nat $::CVDash::Stats::native
set ::CVDash::Stats::native 0
::CVDash::Core::publish $a
::CVDash::GUI::select_colvars {}; update
$T selection set c:d1
::CVDash::GUI::_selection_changed
set s1 $::CVDash::GUI::S(status)
check "long series: the status line without the autocorrelation time first ($s1)" {[string match "*mean*autocorrelation time …*" $s1]}
nap 1500
set s2 $::CVDash::GUI::S(status)
check "   then with it ($s2)" {$s2 eq [::CVDash::GUI::_column_summary d1 0] && [string match "*effective samples*" $s2]}
::CVDash::Core::publish $a
::CVDash::GUI::_selection_changed
::CVDash::GUI::status "something else"
nap 1000
check "   not over another message" {$::CVDash::GUI::S(status) eq "something else"}
::CVDash::Core::publish $a
::CVDash::GUI::_selection_changed
$T selection set {}; ::CVDash::GUI::_selection_changed
nap 500
check "   not computed once another row is selected" {[array names ::CVDash::Core::info_cache stats,tau,*] eq ""}
::CVDash::Core::publish $keep
$T selection set c:d1; ::CVDash::GUI::_selection_changed
check "short series: at once" {[string match "*effective samples*" $::CVDash::GUI::S(status)]}
set ::CVDash::Stats::native $nat

check "no unexpected dialogs" {[llength [lsearch -all -inline -not -glob $::dialogs {*Delete*}]] <= 3}
puts "dialogs: $::dialogs"
done
quit
