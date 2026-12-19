#
# Colvars Dashboard - the plots
#
# Each plot key has draw_<key> c, and optionally hover_<key> c x y (the
# read-out text), click_<key> c x y add, cursor_<key> c (VMD's frame
# changed), wheel_<key> and drag_<key>. What a hover or a click needs is
# kept in hit(c,...) when the plot is drawn. The plots show the colvars
# and biases selected in the tables (or all of them), in the colours of
# the 3D view; the plots of time follow VMD's frame.
#

namespace eval ::CVDash::Plots {
    variable hit
    variable cache
    variable images {}
    variable dashes {{} {6 3} {2 2} {8 3 2 3} {4 4}}
    variable pickcell 12        ;# px: a point this near the pointer is hovered
}

proc ::CVDash::Plots::S {key} { set ::CVDash::GUI::S($key) }
proc ::CVDash::Plots::lw {} {
    set v [S plot_lw]
    expr {[::CVDash::_finite $v] && $v > 0 ? $v : 1.4}
}
proc ::CVDash::Plots::ps {} {
    set v [S plot_ps]
    expr {[::CVDash::_finite $v] && $v > 0 ? $v : 1.6}
}
proc ::CVDash::Plots::gridopt {} { list grid [expr {[S plot_grid] ? 1 : 0}] }
# Legend in the top margin: items {label colour ...}, where a colour can be
# {colour dash} (a dashed series: its key is a line).
proc ::CVDash::Plots::legend {c items {y ""}} {
    if {![S plot_legend]} return
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    set rh [::CVDash::Plot::rowh]
    if {$y eq ""} { set y [expr {5 + $rh / 2.0}] }
    set x $x0
    foreach {lab spec} $items {
        lassign $spec col dash
        set tw [expr {[font measure CvdSmall $lab] + 26}]
        if {$x + $tw > $x1 && $x > $x0} { set x $x0; set y [expr {$y + $rh}] }
        if {[llength $spec] > 1} {
            $c create line $x $y [expr {$x + 13}] $y -fill $col -dash $dash -width 2.5 -tags legend
        } else {
            $c create rectangle $x [expr {$y - 4}] [expr {$x + 12}] [expr {$y + 4}] -fill $col -outline "" -tags legend
        }
        $c create text [expr {$x + 16}] $y -text $lab -anchor w -font CvdSmall -fill $::CVDash::Plot::theme(text) -tags legend
        set x [expr {$x + $tw}]
    }
}
# A legend key: the colour, with the dash when there is one.
proc ::CVDash::Plots::key_of {id k} {
    lassign [style_of $id $k] col dash
    expr {[llength $dash] ? [list $col $dash] : $col}
}
proc ::CVDash::Plots::legend_rows {c items {ml ""} {mr 18}} {
    if {![S plot_legend] || [llength $items] == 0} { return 0 }
    if {$ml eq ""} { set ml [::CVDash::Plot::ml] }
    ::CVDash::Plot::legend_rows $c $items $ml $mr
}
proc ::CVDash::Plots::pal {key def} {
    set v [S $key]
    expr {[::CVDash::Cmap::valid $v] ? $v : $def}
}
proc ::CVDash::Plots::_num {key def {lo -1e300} {hi 1e300}} {
    set v [string trim [S $key]]
    expr {[::CVDash::_finite $v] && $v >= $lo && $v <= $hi ? $v : $def}
}

proc ::CVDash::Plots::invalidate {} {
    variable cache; variable hit
    array unset cache
    array unset hit
    release_images
}
proc ::CVDash::Plots::release_images {} {
    variable images
    foreach img $images { catch {image delete $img} }
    set images {}
}

# Start a plot: clear the canvas and its hit data. Returns 0 (after a
# message) when there are no series.
proc ::CVDash::Plots::_begin {c key} {
    variable hit
    $c delete all
    array unset hit $c,*
    set hit($c,key) $key
    if {![::CVDash::Core::has_data] && ![llength [::CVDash::Core::imports]]} {
        if {![llength [::CVDash::Core::colvars]]} {
            ::CVDash::Plot::empty $c "No colvars" "Define colvars with the buttons below the table (New ▾: a template; Add from: the protein, VMD's labels), or load a Colvars configuration (Load config)."
        } else {
            ::CVDash::Plot::empty $c "No series yet" "Press Compute (the green button) to compute the colvars and biases over the trajectory."
        }
        return 0
    }
    return 1
}

# A note under the plot's top edge when the series are not those of the
# configuration any more.
proc ::CVDash::Plots::_stale_note {c} {
    if {![::CVDash::Core::stale]} return
    lassign [::CVDash::Plot::size $c] W H
    $c create text [expr {$W - 6}] 3 -anchor ne -text "the configuration has changed: Compute" \
        -font CvdSmall -fill #b45309 -tags note
}

proc ::CVDash::Plots::now_frame {} {
    set m $::CVDash::Core::molid
    if {![::CVDash::Core::_mol_exists $m]} { return -1 }
    molinfo $m get frame
}

#---------------------------------------------------------------------------
# What the plots show
#---------------------------------------------------------------------------

# The x axis of the plots of time: {frame "Frame"} or {time "Time (ps)"}.
proc ::CVDash::Plots::xaxis {} {
    set dt [::CVDash::Core::dt]
    if {[S x_axis] eq "time" && $dt > 0} { return [list time "Time (ps)" $dt] }
    if {[S x_axis] eq "time" && $dt <= 0} { return [list frame "Frame (set a time per frame in Options for ps)" 1] }
    list frame "Frame" 1
}
proc ::CVDash::Plots::xv {f} {
    lassign [xaxis] mode lab dt
    expr {$mode eq "time" ? $f * $dt : $f}
}
# xv of every frame of a list.
proc ::CVDash::Plots::xvs {frames} {
    lassign [xaxis] mode lab dt
    if {$mode ne "time"} { return $frames }
    lmap f $frames {expr {$f * $dt}}
}
proc ::CVDash::Plots::xf {x} {
    lassign [xaxis] mode lab dt
    expr {$mode eq "time" ? $x / $dt : $x}
}

# The analysed frames shown (Plot options ▸ Frames, or zoomed): {k0 k1}.
proc ::CVDash::Plots::frame_range {} {
    set fr [::CVDash::Core::frames]
    set n [llength $fr]
    set k0 0; set k1 [expr {$n - 1}]
    set a [string trim [S win_from]]; set b [string trim [S win_to]]
    if {$a ne "" && [string is double -strict $a]} { set k0 [::CVDash::Core::frame_to_sample [expr {round($a)}]] }
    if {$b ne "" && [string is double -strict $b]} { set k1 [::CVDash::Core::frame_to_sample [expr {round($b)}]] }
    if {$k1 < $k0} { lassign [list $k1 $k0] k0 k1 }
    if {$k1 - $k0 < 1 && $n > 1} { set k0 [expr {max(0, $k0 - 1)}]; set k1 [expr {min($n - 1, $k0 + 1)}] }
    list $k0 $k1
}

# The scalar series of the selection: column ids (colvars, their
# components, imported columns), or of every colvar when nothing is
# selected (at most max).
proc ::CVDash::Plots::selected_columns {{max 12} {fallback 1}} {
    set out {}
    foreach id [::CVDash::GUI::selected_columns] {
        if {[catch {::CVDash::Core::meta $id}]} continue
        lappend out $id
    }
    if {![llength $out] && $fallback} { set out [::CVDash::Core::columns {cv}] }
    lrange $out 0 [expr {$max - 1}]
}

# Colour and dash of a column: a colvar's colour (as in 3D; its
# components dashed), a bias's colour, or the series palette in turn.
proc ::CVDash::Plots::style_of {id k} {
    variable dashes
    set m [::CVDash::Core::meta $id]
    set p [pal pal_series vmd]
    set dash {}
    switch -- [dict get $m kind] {
        cv - force - bias {
            set col [expr {$p eq "vmd" ? [::CVDash::Cmap::vmd_color [dict get $m color]] : [::CVDash::Cmap::series_color $k 10 $p]}]
            if {[dict get $m comp] > 1} { set dash [lindex $dashes [expr {([dict get $m comp] - 1) % [llength $dashes]}]] }
        }
        total { set col #111827 }
        atoms { set col [expr {[dict get $m name] eq "rms" ? "#2563eb" : "#dc2626"}] }
        default { set col [::CVDash::Cmap::series_color [expr {$k + 3}] 10 [expr {$p eq "vmd" ? "tableau" : $p}]] }
    }
    list $col $dash
}

proc ::CVDash::Plots::label_of {id} {
    set m [::CVDash::Core::meta $id]
    set l [dict get $m label]
    return $l
}
proc ::CVDash::Plots::unit_of {id} {
    dict get [::CVDash::Core::meta $id] unit
}
# A value with its unit, for read-outs.
proc ::CVDash::Plots::fmtv {v {unit ""}} {
    if {$v eq "" || ![string is double -strict $v]} { return "–" }
    set s [format %.4g $v]
    expr {$unit eq "" ? $s : ($unit eq "°" ? "$s°" : "$s $unit")}
}

# The axis title of columns: their unit when they share one.
proc ::CVDash::Plots::_ytitle {ids {what "Value"}} {
    set units [lsort -unique [lmap id $ids {unit_of $id}]]
    if {[llength $ids] == 1} {
        set u [unit_of [lindex $ids 0]]
        return "[label_of [lindex $ids 0]][expr {$u ne "" ? " ($u)" : ""}]"
    }
    if {[llength $units] == 1 && [lindex $units 0] ne ""} { return "$what ([lindex $units 0])" }
    return $what
}

# The values of a column over the frames shown (periodic ones unwrapped
# when the option says so).
proc ::CVDash::Plots::_vals {id k0 k1} {
    set v [lrange [::CVDash::Core::values $id] $k0 $k1]
    set m [::CVDash::Core::meta $id]
    if {[dict get $m periodic] && [S tl_unwrap]} { set v [::CVDash::Stats::unwrap $v [dict get $m period]] }
    return $v
}

# The restraints on a scalar column of a colvar: {{kind value bias} ...}
# (kind: center, lower, upper).
proc ::CVDash::Plots::restraints {id} {
    set m [::CVDash::Core::meta $id]
    if {[dict get $m kind] ne "cv"} { return {} }
    set cv [dict get $m name]
    set comp [dict get $m comp]
    set out {}
    foreach b [::CVDash::Core::biases_of $cv] {
        set bi [::CVDash::Core::bias_info $b]
        set i [lsearch -exact [dict get $bi colvars] $cv]
        foreach {key kind} {centers center lower lower upper upper} {
            set v [lindex [dict get $bi $key] $i]
            if {$v eq ""} continue
            if {$comp > 0} { set v [lindex $v [expr {$comp - 1}]] } elseif {[llength $v] != 1} continue
            if {[string is double -strict $v]} { lappend out [list $kind $v $b] }
        }
    }
    return $out
}

# Polyline coordinates of xs, ys: with more points than pixels, the
# smallest and largest value of each pixel column, so that spikes stay.
proc ::CVDash::Plots::_line {c xs ys} {
    if {[::CVDash::Stats::native_has polyline]} { return [::cvdash_native::polyline $xs $ys {*}[::CVDash::Plot::xform $c]] }
    set n [llength $xs]
    # (the transform inline: X and Y of the plot toolkit, once per point)
    lassign [::CVDash::Plot::xform $c] x0 xmin dx w y1 ymin dy h
    set px [expr {max(10, int($w))}]
    set out {}
    if {$n <= 2 * $px} {
        foreach x $xs y $ys {
            if {$y eq ""} continue
            lappend out [expr {$x0 + ($x - $xmin) / $dx * $w}] [expr {$y1 - ($y - $ymin) / $dy * $h}]
        }
        return $out
    }
    set cur ""
    foreach x $xs y $ys {
        if {$y eq ""} continue
        set X [expr {int($x0 + ($x - $xmin) / $dx * $w)}]
        if {$X ne $cur} {
            if {$cur ne ""} {
                lappend out $cur [expr {$y1 - ($first - $ymin) / $dy * $h}]
                if {$lo != $first} { lappend out $cur [expr {$y1 - ($lo - $ymin) / $dy * $h}] }
                if {$hi != $first && $hi != $lo} { lappend out $cur [expr {$y1 - ($hi - $ymin) / $dy * $h}] }
                if {$last != $hi && $last != $lo} { lappend out $cur [expr {$y1 - ($last - $ymin) / $dy * $h}] }
            }
            set cur $X; set first $y; set lo $y; set hi $y
        } else {
            if {$y < $lo} { set lo $y }
            if {$y > $hi} { set hi $y }
        }
        set last $y
    }
    if {$cur ne ""} { lappend out $cur [expr {$y1 - ($first - $ymin) / $dy * $h}] $cur [expr {$y1 - ($last - $ymin) / $dy * $h}] }
    return $out
}

# Draw a periodic series without the jumps across the period.
proc ::CVDash::Plots::_series_line {c xs ys col dash width periodic period tags} {
    if {$periodic && ![S tl_unwrap]} {
        foreach run [::CVDash::Plot::wrapped_runs $c $xs $ys $period] {
            $c create line $run -fill $col -dash $dash -width $width -tags $tags
        }
        return
    }
    set pts [_line $c $xs $ys]
    if {[llength $pts] >= 4} { $c create line $pts -fill $col -dash $dash -width $width -tags $tags }
}

#---------------------------------------------------------------------------
# Plots of time: shared parts
#---------------------------------------------------------------------------

# Axes over the frames shown; returns {xs k0 k1}.
proc ::CVDash::Plots::_time_axes {c ymin ymax ytitle rows {mt ""}} {
    lassign [frame_range] k0 k1
    set fr [lrange [::CVDash::Core::frames] $k0 $k1]
    set xs [xvs $fr]
    if {$ymax - $ymin < 1e-12} { set ymin [expr {$ymin - 0.5}]; set ymax [expr {$ymax + 0.5}] }
    set pad [expr {0.06 * ($ymax - $ymin)}]
    if {$mt eq ""} { set mt [::CVDash::Plot::top_margin $rows] }
    ::CVDash::Plot::setup $c [lindex $xs 0] [lindex $xs end] [expr {$ymin - $pad}] [expr {$ymax + $pad}] \
        [list [::CVDash::Plot::ml] $mt 18 [::CVDash::Plot::mb]]
    ::CVDash::Plot::axes $c [lindex [xaxis] 1] $ytitle auto auto [gridopt]
    list $xs $k0 $k1
}

proc ::CVDash::Plots::_time_cursor {c} {
    variable hit
    $c delete cursor
    if {![S plot_cursor] || ![info exists hit($c,time)]} return
    set f [now_frame]
    if {$f < 0} return
    set x [xv $f]
    foreach area $hit($c,time) {
        lassign $area x0 y0 x1 y1 key
        set px [::CVDash::Plot::X $key $x]
        if {$px < $x0 - 0.5 || $px > $x1 + 0.5} continue
        $c create line $px $y0 $px $y1 -fill #d62728 -width 1.2 -tags cursor
    }
}

# A zoomed plot of time follows the current frame: when the cursor goes out
# of the frames shown, they move so that it is near the side it came from, with
# most of the plot ahead (a redraw once per plot width, not at each frame), or
# in the middle after a jump. Returns 1 if they moved.
proc ::CVDash::Plots::follow_frame {} {
    variable drag
    if {![S plot_cursor] || [array size drag] || $::CVDash::Movie::running} { return 0 }
    if {[string trim [S win_from]] eq "" && [string trim [S win_to]] eq ""} { return 0 }
    set f [now_frame]
    if {$f < 0} { return 0 }
    set k [::CVDash::Core::frame_to_sample $f]
    if {$k < 0} { return 0 }
    lassign [frame_range] k0 k1
    if {$k >= $k0 && $k <= $k1} { return 0 }
    set n [expr {$k1 - $k0}]
    set out [expr {$k > $k1 ? $k - $k1 : $k0 - $k}]
    set ahead [expr {$out > $n / 2 ? $n / 2 : $k > $k1 ? $n / 10 : $n - $n / 10}]
    set fr [::CVDash::Core::frames]
    set a [expr {max(0, min($k - $ahead, [llength $fr] - 1 - $n))}]
    set ::CVDash::GUI::S(win_from) [lindex $fr $a]
    set ::CVDash::GUI::S(win_to) [lindex $fr [expr {$a + $n}]]
    return 1
}

# The analysed frame under x (a pixel of a plot of time), or -1.
proc ::CVDash::Plots::_frame_at {c x} {
    set f [xf [::CVDash::Plot::invX $c $x]]
    set k [::CVDash::Core::frame_to_sample [expr {round($f)}]]
    if {$k < 0} { return -1 }
    return $k
}

proc ::CVDash::Plots::_click_time {c x y} {
    if {![::CVDash::Plot::inside $c $x $y]} return
    set k [_frame_at $c $x]
    if {$k >= 0} { ::CVDash::GUI::goto_frame [lindex [::CVDash::Core::frames] $k] }
}

# Scroll: zoom the time axis about the pointer; drag: move it. Several events
# can come before the plot is drawn again (redraw_idle): the pointer is
# placed in the range set by the last one, not on the axis still shown.
proc ::CVDash::Plots::_wheel_time {c x y delta} {
    if {![::CVDash::Plot::inside $c $x $y]} return
    set fr [::CVDash::Core::frames]
    if {[llength $fr] < 3} return
    lassign [frame_range] k0 k1
    set a [lindex $fr $k0]; set b [lindex $fr $k1]
    lassign [::CVDash::Plot::area $c] x0 - x1
    set f [expr {$a + ($x - $x0) / double($x1 - $x0) * ($b - $a)}]
    set k [expr {$delta > 0 ? 0.8 : 1.25}]
    set na [expr {$f - ($f - $a) * $k}]; set nb [expr {$f + ($b - $f) * $k}]
    set lo [lindex $fr 0]; set hi [lindex $fr end]
    if {$nb - $na < 3} return
    if {$na <= $lo && $nb >= $hi} { set ::CVDash::GUI::S(win_from) ""; set ::CVDash::GUI::S(win_to) "" } else {
        set ::CVDash::GUI::S(win_from) [expr {int(max($lo, round($na)))}]
        set ::CVDash::GUI::S(win_to) [expr {int(min($hi, round($nb)))}]
    }
    ::CVDash::GUI::redraw_idle
}
proc ::CVDash::Plots::_drag_time {c phase x y shift} {
    variable drag    ;# (not in hit, which a redraw clears)
    switch -- $phase {
        start {
            lassign [frame_range] k0 k1
            set fr [::CVDash::Core::frames]
            set drag($c) [list $x [lindex $fr $k0] [lindex $fr $k1] \
                [expr {([lindex $fr $k1] - [lindex $fr $k0]) / double(max(1, [lindex [::CVDash::Plot::area $c] 2] - [lindex [::CVDash::Plot::area $c] 0]))}]]
        }
        move - end {
            if {![info exists drag($c)]} return
            lassign $drag($c) x0 a b perpx
            if {$phase eq "end"} { unset drag($c) }
            set fr [::CVDash::Core::frames]
            set lo [lindex $fr 0]; set hi [lindex $fr end]
            set d [expr {-($x - $x0) * $perpx}]
            if {$a + $d < $lo} { set d [expr {$lo - $a}] }
            if {$b + $d > $hi} { set d [expr {$hi - $b}] }
            if {$a == $lo && $b == $hi} return
            set ::CVDash::GUI::S(win_from) [expr {int(round($a + $d))}]
            set ::CVDash::GUI::S(win_to) [expr {int(round($b + $d))}]
            ::CVDash::GUI::redraw_idle
        }
    }
}

#---------------------------------------------------------------------------
# Time series
#---------------------------------------------------------------------------

proc ::CVDash::Plots::draw_timeline {c} {
    variable hit
    if {![_begin $c timeline]} return
    if {![::CVDash::Core::has_data]} {
        ::CVDash::Plot::empty $c "No series yet" "Press Compute: the imported columns are shown with the frames of the series."
        return
    }
    set ids [selected_columns 12]
    if {![llength $ids]} {
        ::CVDash::Plot::empty $c "No colvars" "Define colvars with the buttons below the table."
        return
    }
    lassign [frame_range] k0 k1
    set items {}
    set k 0
    foreach id $ids {
        lappend items [label_of $id] [key_of $id $k]
        incr k
    }
    # automatic layout: one axis each when the series have different units
    set mode [S tl_mode]
    if {$mode eq "auto"} {
        set mode [expr {[llength [lsort -unique [lmap id $ids {unit_of $id}]]] > 1 ? "stacked" : "overlay"}]
        # (strips of at least ~50 px, or one axis)
        lassign [::CVDash::Plot::size $c] W H
        if {$mode eq "stacked" && ($H - 90) / double([llength $ids]) < 50} { set mode overlay }
    }
    if {$mode eq "stacked" && [llength $ids] > 1} {
        _timeline_stacked $c $ids $items $k0 $k1
    } else {
        _timeline_overlay $c $ids $items $k0 $k1
    }
    _stale_note $c
    cursor_timeline $c
}

proc ::CVDash::Plots::_timeline_overlay {c ids items k0 k1} {
    variable hit
    set ymin 1e300; set ymax -1e300
    set data {}
    foreach id $ids {
        set v [_vals $id $k0 $k1]
        dict set data $id $v
        foreach y $v {
            if {$y eq ""} continue
            if {$y < $ymin} { set ymin $y }
            if {$y > $ymax} { set ymax $y }
        }
    }
    if {$ymin > $ymax} { set ymin 0; set ymax 1 }
    set marks {}
    if {[S tl_restraints]} {
        foreach id $ids { foreach r [restraints $id] { lappend marks [concat $r $id] } }
        # restraints near the data widen the axis; far ones are marked at its edge
        set span [expr {max(1e-9, $ymax - $ymin)}]
        foreach r $marks {
            set v [lindex $r 1]
            if {$v >= $ymin - 0.5 * $span && $v <= $ymax + 0.5 * $span} {
                set ymin [expr {min($ymin, $v)}]; set ymax [expr {max($ymax, $v)}]
            }
        }
    }
    set rows [legend_rows $c $items]
    lassign [_time_axes $c $ymin $ymax [_ytitle $ids] $rows] xs
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    foreach r $marks { _restraint_line $c $r $ids "" [expr {[llength $ids] == 1}] }
    set w [lw]
    set k 0
    foreach id $ids {
        lassign [style_of $id $k] col dash
        set m [::CVDash::Core::meta $id]
        set per [expr {[dict get $m periodic] && ![S tl_unwrap]}]
        set ys [dict get $data $id]
        _series_mean $c $c $xs $ys $col $dash $w $per [expr {[dict exists $m period] ? [dict get $m period] : 360}]
        incr k
    }
    legend $c $items
    set hit($c,time) [list [list $x0 $y0 $x1 $y1 $c]]
    set hit($c,timeline) [list $ids $k0 $k1]
}

# A restraint as a line: the centre dashed, walls dotted with the side
# beyond them shaded.
proc ::CVDash::Plots::_restraint_line {c r ids {key ""} {shade 1}} {
    lassign $r kind v b id
    if {$key eq ""} { set key $c }
    lassign [::CVDash::Plot::area $key] x0 y0 x1 y1
    set py [::CVDash::Plot::Y $key $v]
    set k [lsearch $ids $id]
    lassign [style_of $id $k] col
    set clipped [expr {$py < $y0 || $py > $y1}]
    set py [expr {max($y0, min($y1, $py))}]
    if {$kind eq "center"} {
        $c create line $x0 $py $x1 $py -fill $col -dash {6 4} -width 1 -tags restraint
        set txt "$b centre [::CVDash::Plot::tickfmt $v][expr {$clipped ? " (off the axis)" : ""}]"
    } else {
        set fill [::CVDash::Cmap::tint $col 0.9]
        if {!$clipped && $shade} {
            if {$kind eq "lower"} {
                $c create rectangle $x0 $py $x1 $y1 -fill $fill -outline "" -tags {restraint shade}
            } else {
                $c create rectangle $x0 $y0 $x1 $py -fill $fill -outline "" -tags {restraint shade}
            }
            $c lower shade
            $c lower plotbg
        }
        $c create line $x0 $py $x1 $py -fill $col -dash {2 3} -width 1 -tags restraint
        set txt "$b $kind wall [::CVDash::Plot::tickfmt $v]"
    }
    set tid [$c create text [expr {$x1 - 3}] [expr {$py - 2}] -text $txt -anchor se -font CvdSmall -fill $col -tags restraint]
    lassign [$c bbox $tid] a b cc d
    set bg [$c create rectangle [expr {$a - 2}] $b [expr {$cc + 1}] $d -fill $::CVDash::Plot::theme(plotbg) -outline "" -tags restraint]
    $c raise $tid $bg
}

proc ::CVDash::Plots::_timeline_stacked {c ids items k0 k1} {
    variable hit
    set rows [legend_rows $c $items]
    lassign [::CVDash::Plot::size $c] W H
    set mt [::CVDash::Plot::top_margin $rows]
    set mb [::CVDash::Plot::mb]
    set n [llength $ids]
    set gap 8
    set strip [expr {($H - $mt - $mb - ($n - 1) * $gap) / double($n)}]
    if {$strip < 30} {
        ::CVDash::Plot::empty $c "Not enough room" "Select fewer series, or show them on one axis (Plot options, Layout)."
        return
    }
    set fr [lrange [::CVDash::Core::frames] $k0 $k1]
    set xs [xvs $fr]
    set areas {}
    set w [lw]
    set k 0
    set lh [::CVDash::Plot::lh]
    foreach id $ids {
        set sub $c.s$k
        set ys [_vals $id $k0 $k1]
        set v [lsearch -all -inline -not -exact $ys ""]
        # (a series without a value in these frames: an empty strip)
        if {![llength $v]} { set v {0.0 1.0} }
        set lo [::tcl::mathfunc::min {*}$v]; set hi [::tcl::mathfunc::max {*}$v]
        if {[S tl_restraints]} {
            foreach r [restraints $id] {
                set rv [lindex $r 1]
                if {$rv >= $lo - 0.5 * ($hi - $lo) && $rv <= $hi + 0.5 * ($hi - $lo)} {
                    set lo [expr {min($lo, $rv)}]; set hi [expr {max($hi, $rv)}]
                }
            }
        }
        if {$hi - $lo < 1e-12} { set lo [expr {$lo - 0.5}]; set hi [expr {$hi + 0.5}] }
        set pad [expr {0.08 * ($hi - $lo)}]
        set top [expr {$mt + $k * ($strip + $gap)}]
        # a strip: the plot toolkit's transform under a key of its own
        set ::CVDash::Plot::G($sub,W) $W; set ::CVDash::Plot::G($sub,H) $H
        array set ::CVDash::Plot::G [list $sub,x0 [::CVDash::Plot::ml] $sub,y0 $top $sub,x1 [expr {$W - 18}] \
            $sub,y1 [expr {$top + $strip}] $sub,xmin [lindex $xs 0] $sub,xmax [lindex $xs end] \
            $sub,ymin [expr {$lo - $pad}] $sub,ymax [expr {$hi + $pad}] $sub,W $W $sub,H $H]
        lassign [::CVDash::Plot::area $sub] x0 y0 x1 y1
        $c create rectangle $x0 $y0 $x1 $y1 -fill $::CVDash::Plot::theme(plotbg) -outline "" -tags {bg plotbg}
        foreach t [::CVDash::Plot::nice_ticks [expr {$lo - $pad}] [expr {$hi + $pad}] [expr {max(2, int($strip / 30))}]] {
            set py [::CVDash::Plot::Y $sub $t]
            if {[S plot_grid]} { $c create line $x0 $py $x1 $py -fill $::CVDash::Plot::theme(grid) -tags grid }
            $c create text [expr {$x0 - 5}] $py -text [::CVDash::Plot::tickfmt $t] -anchor e -font CvdSmall -fill $::CVDash::Plot::theme(text) -tags axis
        }
        $c create line $x0 $y1 $x1 $y1 -fill $::CVDash::Plot::theme(axis) -tags axis
        $c create line $x0 $y0 $x0 $y1 -fill $::CVDash::Plot::theme(axis) -tags axis
        lassign [style_of $id $k] col dash
        if {[S tl_restraints]} { foreach r [restraints $id] { _restraint_line $c [concat $r $id] $ids $sub } }
        set m [::CVDash::Core::meta $id]
        set per [expr {[dict get $m periodic] && ![S tl_unwrap]}]
        _series_mean $c $sub $xs $ys $col $dash $w $per [expr {[dict exists $m period] ? [dict get $m period] : 360}]
        set u [unit_of $id]
        $c create text [expr {$x0 + 5}] [expr {$y0 + 3}] -anchor nw -text "[label_of $id][expr {$u ne "" ? " ($u)" : ""}]" \
            -font CvdSmall -fill $col -tags label
        lappend areas [list $x0 $y0 $x1 $y1 $sub]
        incr k
    }
    # the x axis of the last strip
    set last $c.s[expr {$n - 1}]
    lassign [::CVDash::Plot::area $last] x0 y0 x1 y1
    foreach t [::CVDash::Plot::nice_ticks [lindex $xs 0] [lindex $xs end] [expr {max(3, int(($x1 - $x0) / 90))}]] {
        set px [::CVDash::Plot::X $last $t]
        if {$px < $x0 - 0.5 || $px > $x1 + 0.5} continue
        $c create line $px $y1 $px [expr {$y1 + 4}] -fill $::CVDash::Plot::theme(axis) -tags axis
        $c create text $px [expr {$y1 + 6}] -text [::CVDash::Plot::tickfmt $t] -anchor n -font CvdSmall -fill $::CVDash::Plot::theme(text) -tags axis
    }
    $c create text [expr {($x0 + $x1) / 2.0}] [expr {$y1 + 6 + $lh + 3}] -text [lindex [xaxis] 1] -anchor n \
        -font CvdText -fill $::CVDash::Plot::theme(text) -tags axis
    # the canvas's own transform: the whole height, for clicks and zooms
    ::CVDash::Plot::setup $c [lindex $xs 0] [lindex $xs end] 0 1 [list [::CVDash::Plot::ml] $mt 18 $mb]
    legend $c $items
    set hit($c,time) $areas
    set hit($c,timeline) [list $ids $k0 $k1 stacked]
}
# A series in the plot or strip `key`; with a running mean, the mean over the
# series in a lighter colour (not for wrapped periodic series).
proc ::CVDash::Plots::_series_mean {c key xs ys col dash width periodic period} {
    set avg [S tl_avg]
    if {[string is integer -strict $avg] && $avg > 1 && !$periodic} {
        _series_line_in $c $key $xs $ys [::CVDash::Cmap::tint $col 0.6] $dash 1 0 $period
        _series_line_in $c $key $xs [::CVDash::Stats::running_mean $ys $avg] $col $dash [expr {$width * 1.5}] 0 $period
        return
    }
    _series_line_in $c $key $xs $ys $col $dash $width $periodic $period
}
proc ::CVDash::Plots::_series_line_in {c key xs ys col dash width periodic period} {
    if {$periodic} {
        foreach run [::CVDash::Plot::wrapped_runs $key $xs $ys $period] {
            $c create line $run -fill $col -dash $dash -width $width -tags series
        }
        return
    }
    set pts [_line $key $xs $ys]
    if {[llength $pts] >= 4} { $c create line $pts -fill $col -dash $dash -width $width -tags series }
}

proc ::CVDash::Plots::cursor_timeline {c} { _time_cursor $c }

proc ::CVDash::Plots::hover_timeline {c x y} {
    variable hit
    if {![info exists hit($c,timeline)] || ![::CVDash::Plot::inside $c $x $y]} { return "" }
    lassign $hit($c,timeline) ids
    set k [_frame_at $c $x]
    if {$k < 0} { return "" }
    set f [lindex [::CVDash::Core::frames] $k]
    set parts {}
    foreach id [lrange $ids 0 5] {
        lappend parts "[label_of $id] [fmtv [lindex [::CVDash::Core::values $id] $k] [unit_of $id]]"
    }
    set t [expr {[::CVDash::Core::dt] > 0 ? " ([::CVDash::Plot::fmt [expr {$f * [::CVDash::Core::dt]}]] ps)" : ""}]
    return "frame $f$t: [join $parts {, }][expr {[llength $ids] > 6 ? " …" : ""}]"
}
proc ::CVDash::Plots::click_timeline {c x y add} { _click_time $c $x $y }
proc ::CVDash::Plots::wheel_timeline {c x y d} { _wheel_time $c $x $y $d }
proc ::CVDash::Plots::drag_timeline {c phase x y shift} { _drag_time $c $phase $x $y $shift }

#---------------------------------------------------------------------------
# Distribution
#---------------------------------------------------------------------------

proc ::CVDash::Plots::draw_dist {c} {
    variable hit; variable dist_order
    unset -nocomplain dist_order($c)
    if {![_begin $c dist]} return
    set ids [selected_columns 6]
    if {![llength $ids]} { ::CVDash::Plot::empty $c "No colvars" "Define colvars with the buttons below the table."; return }
    # one axis: the series with the unit of the first
    set u0 [unit_of [lindex $ids 0]]
    set skipped [lmap id $ids {expr {[unit_of $id] ne $u0 ? [label_of $id] : [continue]}}]
    set ids [lmap id $ids {expr {[unit_of $id] eq $u0 ? $id : [continue]}}]
    lassign [frame_range] k0 k1
    set per 0; set period 360.0; set wrap 0.0
    set all {}
    foreach id $ids {
        set m [::CVDash::Core::meta $id]
        if {[dict get $m periodic]} { set per 1; set period [dict get $m period]; set wrap [dict get $m wrap] }
        lappend all {*}[lsearch -all -inline -not -exact [lrange [::CVDash::Core::values $id] $k0 $k1] ""]
    }
    if {[llength $all] < 2} { ::CVDash::Plot::empty $c "Too few values" "At least two analysed frames are needed."; return }
    # periodic series share one period; others the range of all
    set mixed [expr {$per && [llength [lsort -unique [lmap id $ids {dict get [::CVDash::Core::meta $id] periodic}]]] > 1}]
    if {$mixed} { set per 0 }
    lassign [::CVDash::Stats::range $all $per $period $wrap] lo hi
    set marks {}
    if {[S dist_restraints]} {
        foreach id $ids { foreach r [restraints $id] { lappend marks [concat $r $id] } }
        if {!$per} {
            set span [expr {$hi - $lo}]
            foreach r $marks {
                set v [lindex $r 1]
                if {$v >= $lo - 0.3 * $span && $v <= $hi + 0.3 * $span} { set lo [expr {min($lo, $v)}]; set hi [expr {max($hi, $v)}] }
            }
        }
    }
    set nb [S dist_bins]
    if {![string is integer -strict $nb] || $nb < 2} { set nb [::CVDash::Stats::auto_bins $all $lo $hi] }
    set w [expr {($hi - $lo) / double($nb)}]
    set show [S dist_show]
    set T [_num dist_T 300 1 1e5]
    set kT [::CVDash::Stats::kT [::CVDash::Core::units] $T]
    set curves {}
    set ymax 0.0; set ymin 0.0
    foreach id $ids {
        set m [::CVDash::Core::meta $id]
        set v [lsearch -all -inline -not -exact [lrange [::CVDash::Core::values $id] $k0 $k1] ""]
        set cnt [::CVDash::Stats::histogram $v $nb $lo $hi [expr {$per && [dict get $m periodic]}] $period]
        switch -- $show {
            counts  { set y $cnt }
            pmf     { set y [::CVDash::Stats::free_energy $cnt $kT] }
            default { set y [::CVDash::Stats::density $cnt $w] }
        }
        foreach q $y { if {$q ne "" && $q > $ymax} { set ymax $q } }
        lappend curves $id $y $v
    }
    if {$ymax <= 0} { set ymax 1 }
    set items {}
    set k 0
    foreach id $ids {
        lappend items [label_of $id] [key_of $id $k]
        incr k
    }
    set rows [legend_rows $c $items]
    set ytitle [dict get {counts "Frames" density "Probability density" pmf ""} $show]
    if {$show eq "pmf"} { set ytitle "Free energy −kT ln P ([::CVDash::Core::unit_of energy], [::CVDash::Plot::fmt $T] K)" }
    set mr [expr {[S dist_cum] ? 40 : 18}]
    ::CVDash::Plot::setup $c $lo $hi 0 [expr {$ymax * 1.06}] \
        [list [::CVDash::Plot::ml] [::CVDash::Plot::top_margin $rows] $mr [::CVDash::Plot::mb]]
    set xt [_ytitle $ids]
    ::CVDash::Plot::axes $c $xt $ytitle [expr {$per ? [_period_ticks $lo $hi] : "auto"}] auto [gridopt]
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    foreach r $marks {
        set px [::CVDash::Plot::X $c [lindex $r 1]]
        if {$px < $x0 || $px > $x1} continue
        lassign [style_of [lindex $r 3] [lsearch $ids [lindex $r 3]]] col
        $c create line $px $y0 $px $y1 -fill $col -dash [expr {[lindex $r 0] eq "center" ? {6 4} : {2 3}}] -tags restraint
    }
    set single [expr {[llength $ids] == 1}]
    set k 0
    set lw [lw]
    foreach {id y v} $curves {
        lassign [style_of $id $k] col dash
        if {$single && $show ne "pmf"} {
            for {set i 0} {$i < $nb} {incr i} {
                set q [lindex $y $i]
                if {$q eq "" || $q <= 0} continue
                set a [::CVDash::Plot::X $c [expr {$lo + $i * $w}]]
                set b [::CVDash::Plot::X $c [expr {$lo + ($i + 1) * $w}]]
                $c create rectangle $a [::CVDash::Plot::Y $c $q] $b $y1 -fill [::CVDash::Cmap::tint $col 0.45] \
                    -outline [::CVDash::Cmap::tint $col 0.2] -tags bars
            }
        } else {
            # steps (a line through the bin centres for a free energy)
            set pts {}
            for {set i 0} {$i < $nb} {incr i} {
                set q [lindex $y $i]
                if {$q eq ""} {
                    if {[llength $pts] >= 4} { $c create line $pts -fill $col -dash $dash -width $lw -tags series }
                    set pts {}
                    continue
                }
                if {$show eq "pmf"} {
                    lappend pts [::CVDash::Plot::X $c [expr {$lo + ($i + 0.5) * $w}]] [::CVDash::Plot::Y $c $q]
                } else {
                    lappend pts [::CVDash::Plot::X $c [expr {$lo + $i * $w}]] [::CVDash::Plot::Y $c $q] \
                                [::CVDash::Plot::X $c [expr {$lo + ($i + 1) * $w}]] [::CVDash::Plot::Y $c $q]
                }
            }
            if {[llength $pts] >= 4} { $c create line $pts -fill $col -dash $dash -width $lw -tags series }
        }
        if {[S dist_mean] && [llength $v]} {
            set st [::CVDash::Stats::describe $v [dict get [::CVDash::Core::meta $id] periodic] $period 0]
            set px [::CVDash::Plot::X $c [dict get $st mean]]
            if {$px >= $x0 && $px <= $x1} { $c create line $px $y0 $px $y1 -fill $col -width 1 -dash {1 2} -tags mean }
        }
        if {[S dist_cum] && [llength $v]} {
            set sv [lsort -real $v]
            set n [llength $sv]
            set pts {}
            foreach i [::CVDash::Plot::decimate_idx $n [expr {int(2 * ($x1 - $x0))}]] {
                set xx [lindex $sv $i]
                if {$per} { set xx [::CVDash::Stats::wrap $xx $period $wrap] }
                lappend pts [::CVDash::Plot::X $c $xx] [expr {$y1 - ($y1 - $y0) * ($i + 1.0) / $n}]
            }
            if {!$per && [llength $pts] >= 4} { $c create line $pts -fill [::CVDash::Cmap::tint $col 0.3] -width 1 -tags cumulative }
        }
        incr k
    }
    if {[S dist_cum]} {
        foreach q {0 0.5 1} {
            set py [expr {$y1 - ($y1 - $y0) * $q}]
            $c create line $x1 $py [expr {$x1 + 4}] $py -fill $::CVDash::Plot::theme(axis) -tags axis
            $c create text [expr {$x1 + 6}] $py -text $q -anchor w -font CvdSmall -fill $::CVDash::Plot::theme(muted) -tags axis
        }
        $c create line $x1 $y0 $x1 $y1 -fill $::CVDash::Plot::theme(axis) -tags axis
    }
    legend $c $items
    if {[llength $skipped]} {
        $c create text [expr {$x1 - 4}] [expr {$y0 + 4}] -anchor ne -font CvdSmall -fill $::CVDash::Plot::theme(muted) \
            -text "not shown (other units): [join $skipped {, }]" -tags note
    }
    set hit($c,dist) [list $ids $lo $hi $nb $w $curves $per $period $k0 $k1]
    _stale_note $c
    cursor_dist $c
}

proc ::CVDash::Plots::_period_ticks {lo hi} {
    set step [expr {($hi - $lo) / 6.0}]
    set out {}
    for {set i 0} {$i <= 6} {incr i} { lappend out [expr {$lo + $i * $step}] }
    return $out
}

# The current value of each series: a short line at the top of the axis.
proc ::CVDash::Plots::cursor_dist {c} {
    variable hit
    $c delete cursor
    if {![S plot_cursor] || ![info exists hit($c,dist)]} return
    set f [now_frame]
    if {$f < 0} return
    lassign $hit($c,dist) ids lo hi nb w curves per period
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    set k [::CVDash::Core::frame_to_sample $f]
    set i 0
    foreach id $ids {
        set v [lindex [::CVDash::Core::values $id] $k]
        if {$v eq ""} { incr i; continue }
        if {$per && [dict get [::CVDash::Core::meta $id] periodic]} { set v [::CVDash::Stats::wrap $v $period [expr {($lo + $hi) / 2.0}]] }
        set px [::CVDash::Plot::X $c $v]
        if {$px >= $x0 && $px <= $x1} {
            lassign [style_of $id $i] col
            $c create line $px $y0 $px $y1 -fill #d62728 -width 1.2 -tags cursor
            $c create polygon [expr {$px - 5}] $y0 [expr {$px + 5}] $y0 $px [expr {$y0 + 7}] -fill $col -outline #d62728 -tags cursor
        }
        incr i
    }
}

proc ::CVDash::Plots::hover_dist {c x y} {
    variable hit
    if {![info exists hit($c,dist)] || ![::CVDash::Plot::inside $c $x $y]} { return "" }
    lassign $hit($c,dist) ids lo hi nb w curves
    set v [::CVDash::Plot::invX $c $x]
    set i [expr {int(floor(($v - $lo) / $w))}]
    if {$i < 0 || $i >= $nb} { return "" }
    set parts {}
    foreach {id y vals} $curves {
        lappend parts "[label_of $id] [fmtv [lindex $y $i]]"
    }
    set u [unit_of [lindex $ids 0]]
    format "%s to %s: %s" [fmtv [expr {$lo + $i * $w}]] [fmtv [expr {$lo + ($i + 1) * $w}] $u] [join $parts {, }]
}

# Click: the analysed frame whose value (of the first series) is nearest.
proc ::CVDash::Plots::click_dist {c x y add} {
    variable hit
    if {![info exists hit($c,dist)] || ![::CVDash::Plot::inside $c $x $y]} return
    lassign $hit($c,dist) ids lo hi nb w curves per period k0 k1
    set target [::CVDash::Plot::invX $c $x]
    set vals [::CVDash::Core::values [lindex $ids 0]]
    set best ""; set bk -1
    for {set k $k0} {$k <= $k1} {incr k} {
        set v [lindex $vals $k]
        if {$v eq ""} continue
        set d [expr {abs($v - $target)}]
        if {$per} { set d [expr {min($d, $period - $d)}] }
        if {$best eq "" || $d < $best} { set best $d; set bk $k }
    }
    if {$bk >= 0} { ::CVDash::GUI::goto_frame [lindex [::CVDash::Core::frames] $bk] }
}

# The plotted frames in the order of their values of the first series, as
# on the axis (kept until the plot is drawn again): {samples values}.
proc ::CVDash::Plots::_dist_order {c} {
    variable hit; variable dist_order
    if {[info exists dist_order($c)]} { return $dist_order($c) }
    lassign $hit($c,dist) ids lo hi nb w curves per period k0 k1
    set all [::CVDash::Core::values [lindex $ids 0]]
    set pairs {}
    for {set k $k0} {$k <= $k1} {incr k} {
        set v [lindex $all $k]
        if {$v eq ""} continue
        if {$per} { set v [::CVDash::Stats::wrap $v $period [expr {($lo + $hi) / 2.0}]] }
        lappend pairs [list $k $v]
    }
    set pairs [lsort -real -index 1 $pairs]
    set dist_order($c) [list [lmap p $pairs {lindex $p 0}] [lmap p $pairs {lindex $p 1}]]
}

# The frame d places after the current one in that order (d: an integer,
# start or end), or -1 without a plot.
proc ::CVDash::Plots::step_dist {c d} {
    variable hit
    if {![info exists hit($c,dist)]} { return -1 }
    lassign [_dist_order $c] ks vs
    set n [llength $ks]
    if {$n == 0} { return -1 }
    switch -- $d {
        start { set r 0 }
        end   { set r [expr {$n - 1}] }
        default {
            set k [::CVDash::Core::frame_to_sample [now_frame]]
            set r [lsearch -exact -integer $ks $k]
            if {$r < 0} {
                # a frame that is not plotted: from where its value would be
                lassign $hit($c,dist) ids lo hi nb w curves per period
                set v [lindex [::CVDash::Core::values [lindex $ids 0]] $k]
                if {$v ne ""} {
                    if {$per} { set v [::CVDash::Stats::wrap $v $period [expr {($lo + $hi) / 2.0}]] }
                    set r [lsearch -real -bisect $vs $v]
                }
                if {$d < 0} { incr r }
            }
            set r [expr {max(0, min($n - 1, $r + $d))}]
        }
    }
    lindex [::CVDash::Core::frames] [lindex $ks $r]
}

#---------------------------------------------------------------------------
# Two colvars against each other
#---------------------------------------------------------------------------

proc ::CVDash::Plots::_pair_ids {} {
    set ids [selected_columns 12 0]
    if {[llength $ids] < 2} {
        set more [::CVDash::Core::columns {cv}]
        foreach id $more { if {$id ni $ids} { lappend ids $id } }
    }
    set ids [lrange $ids 0 1]
    if {[llength $ids] == 2 && [S pair_swap]} { set ids [lreverse $ids] }
    return $ids
}

proc ::CVDash::Plots::draw_pair {c} {
    variable hit; variable pickcell
    if {![_begin $c pair]} return
    set ids [_pair_ids]
    if {[llength $ids] < 2} {
        ::CVDash::Plot::empty $c "Two colvars" "This plot shows two colvars (or components) against each other: select two in the table."
        return
    }
    lassign $ids ix iy
    lassign [frame_range] k0 k1
    set mx [::CVDash::Core::meta $ix]; set my [::CVDash::Core::meta $iy]
    set xs [lrange [::CVDash::Core::values $ix] $k0 $k1]
    set ys [lrange [::CVDash::Core::values $iy] $k0 $k1]
    set xper [dict get $mx periodic]; set yper [dict get $my periodic]
    set px [expr {$xper ? [dict get $mx period] : 360.0}]; set py [expr {$yper ? [dict get $my period] : 360.0}]
    set okx [lsearch -all -inline -not -exact $xs ""]; set oky [lsearch -all -inline -not -exact $ys ""]
    if {[llength $okx] < 2 || [llength $oky] < 2} {
        ::CVDash::Plot::empty $c "Too few values" "[label_of [expr {[llength $okx] < 2 ? $ix : $iy}]] has fewer than two values in the frames shown."
        return
    }
    lassign [::CVDash::Stats::range $okx $xper $px [expr {$xper ? [dict get $mx wrap] : 0}]] xlo xhi
    lassign [::CVDash::Stats::range $oky $yper $py [expr {$yper ? [dict get $my wrap] : 0}]] ylo yhi
    if {!$xper} { set d [expr {0.04 * ($xhi - $xlo)}]; set xlo [expr {$xlo - $d}]; set xhi [expr {$xhi + $d}] }
    if {!$yper} { set d [expr {0.04 * ($yhi - $ylo)}]; set ylo [expr {$ylo - $d}]; set yhi [expr {$yhi + $d}] }
    set show [S pair_show]
    set cmap [pal pair_cmap viridis]
    set top [expr {16 + [::CVDash::Plot::bar_height] + 4}]
    set mr 18
    ::CVDash::Plot::setup $c $xlo $xhi $ylo $yhi [list [::CVDash::Plot::ml] $top $mr [::CVDash::Plot::mb]]
    ::CVDash::Plot::axes $c [_ytitle [list $ix]] [_ytitle [list $iy]] \
        [expr {$xper ? [_period_ticks $xlo $xhi] : "auto"}] [expr {$yper ? [_period_ticks $ylo $yhi] : "auto"}] [gridopt]
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    set n [llength $xs]
    set fr [lrange [::CVDash::Core::frames] $k0 $k1]
    if {$show in {density fe}} {
        set nb [S pair_bins]
        if {![string is integer -strict $nb] || $nb < 4} { set nb 40 }
        set g [::CVDash::Stats::hist2d $xs $ys $nb $nb $xlo $xhi $ylo $yhi $xper $yper $px $py]
        set T [_num pair_T 300 1 1e5]
        set kT [::CVDash::Stats::kT [::CVDash::Core::units] $T]
        set mxc 0
        foreach row $g { foreach q $row { if {$q > $mxc} { set mxc $q } } }
        set femax 0.0
        if {$show eq "fe"} {
            foreach row $g { foreach q $row { if {$q > 0} { set femax [expr {max($femax, -$kT * log(double($q) / $mxc))}] } } }
            set cap [_num pair_fecap "" 0 1e9]
            if {$cap ne "" && $cap > 0} { set femax [expr {min($femax, $cap)}] }
            if {$femax <= 0} { set femax 1.0 }
        }
        set wx [expr {($xhi - $xlo) / double($nb)}]; set wy [expr {($yhi - $ylo) / double($nb)}]
        set j 0
        foreach row $g {
            set i 0
            foreach q $row {
                if {$q > 0} {
                    if {$show eq "fe"} {
                        set t [expr {min(1.0, -$kT * log(double($q) / $mxc) / $femax)}]
                    } else {
                        set t [expr {log(1.0 + $q) / log(1.0 + $mxc)}]
                    }
                    set col [::CVDash::Cmap::at $cmap $t]
                    $c create rectangle [::CVDash::Plot::X $c [expr {$xlo + $i * $wx}]] [::CVDash::Plot::Y $c [expr {$ylo + ($j + 1) * $wy}]] \
                        [expr {[::CVDash::Plot::X $c [expr {$xlo + ($i + 1) * $wx}]] + 0.5}] [expr {[::CVDash::Plot::Y $c [expr {$ylo + $j * $wy}]] + 0.5}] \
                        -fill $col -outline "" -tags cells
                }
                incr i
            }
            incr j
        }
        $c raise grid
        set lut [lmap i [::CVDash::Plot::decimate_idx 256 48] {::CVDash::Cmap::at $cmap [expr {$i / 255.0}]}]
        if {$show eq "fe"} {
            ::CVDash::Plot::colorbar_titled $c $x0 6 $lut 0 [::CVDash::Plot::fmt $femax] \
                [list "ΔG = −kT ln P/Pmax ([::CVDash::Core::unit_of energy], [::CVDash::Plot::fmt $T] K)" "ΔG ([::CVDash::Core::unit_of energy])" "ΔG"]
        } else {
            ::CVDash::Plot::colorbar_titled $c $x0 6 $lut 0 $mxc [list "frames per bin (log scale)" "frames (log)" ""]
        }
        set hit($c,grid) [list $g $nb $xlo $xhi $ylo $yhi $kT $mxc]
    }
    if {$show eq "points" || [S pair_path]} {
        set points [expr {$show eq "points"}]; set path [S pair_path]
        # At most 2000 points in the window (an item each, the slowest part);
        # figures, drawn once, have up to 4000.
        set most [expr {$points && [string match .cvdash.* $c] ? 2000 : 4000}]
        set step [expr {max(1, ($n + $most - 1) / $most)}]
        set r [expr {[ps] * 1.3}]
        set cx [expr {($xlo + $xhi) / 2.0}]; set cy [expr {($ylo + $yhi) / 2.0}]
        set wx [expr {0.5 * ($x1 - $x0)}]; set wy [expr {0.5 * ($y1 - $y0)}]
        set line {}
        for {set k 0} {$k < $n} {incr k $step} {
            set x [lindex $xs $k]; set y [lindex $ys $k]
            if {$x eq "" || $y eq ""} continue
            if {$xper} { set x [::CVDash::Stats::wrap $x $px $cx] }
            if {$yper} { set y [::CVDash::Stats::wrap $y $py $cy] }
            set X [::CVDash::Plot::X $c $x]; set Y [::CVDash::Plot::Y $c $y]
            if {$path} {
                if {[llength $line] && (abs($X - [lindex $line end-1]) > $wx && $xper || abs($Y - [lindex $line end]) > $wy && $yper)} {
                    if {[llength $line] >= 4} { $c create line $line -fill #9ca3af -width 0.8 -tags path }
                    set line {}
                }
                lappend line $X $Y
            }
            if {$points} {
                set col [::CVDash::Cmap::at $cmap [expr {$n > 1 ? double($k) / ($n - 1) : 0.5}]]
                $c create oval [expr {$X - $r}] [expr {$Y - $r}] [expr {$X + $r}] [expr {$Y + $r}] -fill $col -outline "" -tags points
                lappend pick([expr {int($X) / $pickcell}],[expr {int($Y) / $pickcell}]) [expr {$k0 + $k}] $X $Y
            }
        }
        if {[llength $line] >= 4} { $c create line $line -fill #9ca3af -width 0.8 -tags path }
        $c raise points
        if {$show eq "points"} { set hit($c,pick) [array get pick] }
        if {$show eq "points"} {
            set lut [lmap i [::CVDash::Plot::decimate_idx 256 48] {::CVDash::Cmap::at $cmap [expr {$i / 255.0}]}]
            set lo [xv [lindex $fr 0]]; set hi [xv [lindex $fr end]]
            ::CVDash::Plot::colorbar_titled $c $x0 6 $lut [::CVDash::Plot::fmt $lo] [::CVDash::Plot::fmt $hi] \
                [list [expr {[lindex [xaxis] 0] eq "time" ? "time (ps)" : "frame"}] ""]
        }
    }
    if {[S pair_restraints]} {
        foreach {id axis} [list $ix x $iy y] {
            foreach r [restraints $id] {
                lassign $r kind v b
                lassign [style_of $id [expr {$axis eq "x" ? 0 : 1}]] col
                set dash [expr {$kind eq "center" ? {6 4} : {2 3}}]
                if {$axis eq "x"} {
                    set p [::CVDash::Plot::X $c $v]
                    if {$p >= $x0 && $p <= $x1} { $c create line $p $y0 $p $y1 -fill $col -dash $dash -tags restraint }
                } else {
                    set p [::CVDash::Plot::Y $c $v]
                    if {$p >= $y0 && $p <= $y1} { $c create line $x0 $p $x1 $p -fill $col -dash $dash -tags restraint }
                }
            }
        }
    }
    set r [::CVDash::Stats::corr $xs $ys $xper $yper $px $py]
    set note [expr {$r ne "" ? "r = [format %.3f $r]" : ""}]
    if {$show eq "points" && $step > 1} { append note [expr {$note ne "" ? " · " : ""}] "1 frame in $step shown" }
    if {$note ne ""} {
        $c create text [expr {$x1 - 4}] [expr {$y0 + 4}] -anchor ne -text $note -font CvdSmall \
            -fill $::CVDash::Plot::theme(muted) -tags note
    }
    set hit($c,pair) [list $ix $iy $k0 $k1 $xper $yper $px $py $xlo $xhi $ylo $yhi]
    _stale_note $c
    cursor_pair $c
}

proc ::CVDash::Plots::cursor_pair {c} {
    variable hit
    $c delete cursor
    if {![S plot_cursor] || ![info exists hit($c,pair)]} return
    set f [now_frame]
    if {$f < 0} return
    lassign $hit($c,pair) ix iy k0 k1 xper yper px py xlo xhi ylo yhi
    set k [::CVDash::Core::frame_to_sample $f]
    set x [lindex [::CVDash::Core::values $ix] $k]; set y [lindex [::CVDash::Core::values $iy] $k]
    if {$x eq "" || $y eq ""} return
    if {$xper} { set x [::CVDash::Stats::wrap $x $px [expr {($xlo + $xhi) / 2.0}]] }
    if {$yper} { set y [::CVDash::Stats::wrap $y $py [expr {($ylo + $yhi) / 2.0}]] }
    set X [::CVDash::Plot::X $c $x]; set Y [::CVDash::Plot::Y $c $y]
    set r [expr {max(5, [ps] * 3)}]
    $c create oval [expr {$X - $r}] [expr {$Y - $r}] [expr {$X + $r}] [expr {$Y + $r}] -outline #d62728 -width 2 -tags cursor
    $c create oval [expr {$X - 1.5}] [expr {$Y - 1.5}] [expr {$X + 1.5}] [expr {$Y + 1.5}] -fill #d62728 -outline "" -tags cursor
}

# The analysed frame nearest to a point of the plot (in pixels), or -1:
# {k distance}. The points drawn are kept by cells of pickcell pixels, so
# the points near the pointer are found without looking at the others;
# near: only those (for hovering), else any analysed frame if none is near.
proc ::CVDash::Plots::_pair_nearest {c x y {near 0}} {
    variable hit; variable pickcell
    if {[info exists hit($c,pick)]} {
        set cx [expr {int($x) / $pickcell}]; set cy [expr {int($y) / $pickcell}]
        set best ""; set bk -1
        foreach i [list [expr {$cx - 1}] $cx [expr {$cx + 1}]] {
            foreach j [list [expr {$cy - 1}] $cy [expr {$cy + 1}]] {
                if {![dict exists $hit($c,pick) $i,$j]} continue
                foreach {k X Y} [dict get $hit($c,pick) $i,$j] {
                    set d [expr {hypot($X - $x, $Y - $y)}]
                    if {$best eq "" || $d < $best} { set best $d; set bk $k }
                }
            }
        }
        if {$bk >= 0 || $near} { return [list $bk $best] }
    }
    lassign $hit($c,pair) ix iy k0 k1 xper yper px py xlo xhi ylo yhi
    set xs [::CVDash::Core::values $ix]; set ys [::CVDash::Core::values $iy]
    set best ""; set bk -1
    set cx [expr {($xlo + $xhi) / 2.0}]; set cy [expr {($ylo + $yhi) / 2.0}]
    for {set k $k0} {$k <= $k1} {incr k} {
        set a [lindex $xs $k]; set b [lindex $ys $k]
        if {$a eq "" || $b eq ""} continue
        if {$xper} { set a [::CVDash::Stats::wrap $a $px $cx] }
        if {$yper} { set b [::CVDash::Stats::wrap $b $py $cy] }
        set d [expr {hypot([::CVDash::Plot::X $c $a] - $x, [::CVDash::Plot::Y $c $b] - $y)}]
        if {$best eq "" || $d < $best} { set best $d; set bk $k }
    }
    list $bk $best
}

proc ::CVDash::Plots::hover_pair {c x y} {
    variable hit; variable pickcell
    if {![info exists hit($c,pair)] || ![::CVDash::Plot::inside $c $x $y]} { return "" }
    lassign $hit($c,pair) ix iy
    set vx [::CVDash::Plot::invX $c $x]; set vy [::CVDash::Plot::invY $c $y]
    set t "[label_of $ix] [fmtv $vx [unit_of $ix]], [label_of $iy] [fmtv $vy [unit_of $iy]]"
    if {[info exists hit($c,grid)]} {
        lassign $hit($c,grid) g nb xlo xhi ylo yhi kT mxc
        set i [expr {int(($vx - $xlo) / ($xhi - $xlo) * $nb)}]; set j [expr {int(($vy - $ylo) / ($yhi - $ylo) * $nb)}]
        if {$i >= 0 && $i < $nb && $j >= 0 && $j < $nb} {
            set q [lindex $g $j $i]
            append t ": $q frames"
            if {$q > 0 && [S pair_show] eq "fe"} { append t ", ΔG [format %.2f [expr {-$kT * log(double($q) / $mxc)}]] [::CVDash::Core::unit_of energy]" }
        }
        return $t
    }
    lassign [_pair_nearest $c $x $y 1] k d
    if {$k >= 0 && $d < $pickcell} {
        set f [lindex [::CVDash::Core::frames] $k]
        return "frame $f: [label_of $ix] [fmtv [lindex [::CVDash::Core::values $ix] $k] [unit_of $ix]], [label_of $iy] [fmtv [lindex [::CVDash::Core::values $iy] $k] [unit_of $iy]]"
    }
    return $t
}
proc ::CVDash::Plots::click_pair {c x y add} {
    variable hit
    if {![info exists hit($c,pair)] || ![::CVDash::Plot::inside $c $x $y]} return
    lassign [_pair_nearest $c $x $y] k d
    if {$k >= 0} { ::CVDash::GUI::goto_frame [lindex [::CVDash::Core::frames] $k] }
}

#---------------------------------------------------------------------------
# Bias energy and forces
#---------------------------------------------------------------------------

proc ::CVDash::Plots::_lines_plot {c key ids ytitle {zero 0}} {
    variable hit
    lassign [frame_range] k0 k1
    set ymin 1e300; set ymax -1e300
    set data {}
    foreach id $ids {
        set v [lrange [::CVDash::Core::values $id] $k0 $k1]
        dict set data $id $v
        foreach y $v {
            if {$y eq ""} continue
            if {$y < $ymin} { set ymin $y }
            if {$y > $ymax} { set ymax $y }
        }
    }
    if {$ymin > $ymax} { set ymin 0.0; set ymax 1.0 }
    if {$zero} { set ymin [expr {min($ymin, 0)}]; set ymax [expr {max($ymax, 0)}] }
    set items {}
    set k 0
    foreach id $ids {
        lappend items [label_of $id] [key_of $id $k]
        incr k
    }
    set rows [legend_rows $c $items]
    lassign [_time_axes $c $ymin $ymax $ytitle $rows] xs
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    if {$zero && 0 >= [::CVDash::Plot::invY $c $y1] && 0 <= [::CVDash::Plot::invY $c $y0]} {
        set p [::CVDash::Plot::Y $c 0]
        $c create line $x0 $p $x1 $p -fill $::CVDash::Plot::theme(axis) -tags zero
    }
    set k 0
    foreach id $ids {
        lassign [style_of $id $k] col dash
        set w [expr {[dict get [::CVDash::Core::meta $id] kind] eq "total" ? [lw] * 1.4 : [lw]}]
        _series_line $c $xs [dict get $data $id] $col $dash $w 0 360 series
        incr k
    }
    legend $c $items
    set hit($c,time) [list [list $x0 $y0 $x1 $y1 $c]]
    set hit($c,$key) [list $ids $k0 $k1]
    _stale_note $c
    _time_cursor $c
}

proc ::CVDash::Plots::draw_energy {c} {
    if {![_begin $c energy]} return
    if {![::CVDash::Core::has_data] || ![llength [::CVDash::Core::columns {bias}]]} {
        ::CVDash::Plot::empty $c "No biases" "Add a bias (Variables ▸ Biases ▸ New), or restrain the selected colvars (Edit ▸ Restrain), and compute the series."
        return
    }
    set sel [::CVDash::GUI::selected_biases]
    set ids {}
    foreach id [::CVDash::Core::columns {bias}] {
        if {![llength $sel] || [dict get [::CVDash::Core::meta $id] name] in $sel} { lappend ids $id }
    }
    if {[S en_total] && [llength [::CVDash::Core::columns {total}]]} { lappend ids E:total }
    _lines_plot $c energy $ids "Bias energy ([::CVDash::Core::unit_of energy])" 1
}
proc ::CVDash::Plots::cursor_energy {c} { _time_cursor $c }
proc ::CVDash::Plots::hover_energy {c x y} { _hover_lines $c energy $x $y }
proc ::CVDash::Plots::click_energy {c x y add} { _click_time $c $x $y }
proc ::CVDash::Plots::wheel_energy {c x y d} { _wheel_time $c $x $y $d }
proc ::CVDash::Plots::drag_energy {c phase x y shift} { _drag_time $c $phase $x $y $shift }

proc ::CVDash::Plots::_hover_lines {c key x y} {
    variable hit
    if {![info exists hit($c,$key)] || ![::CVDash::Plot::inside $c $x $y]} { return "" }
    lassign $hit($c,$key) ids
    set k [_frame_at $c $x]
    if {$k < 0} { return "" }
    set parts {}
    foreach id [lrange $ids 0 5] { lappend parts "[label_of $id] [fmtv [lindex [::CVDash::Core::values $id] $k] [unit_of $id]]" }
    return "frame [lindex [::CVDash::Core::frames] $k]: [join $parts {, }]"
}

proc ::CVDash::Plots::draw_forces {c} {
    if {![_begin $c forces]} return
    if {![::CVDash::Core::has_data] || ![llength [::CVDash::Core::columns {force}]]} {
        ::CVDash::Plot::empty $c "No forces" "Biases apply forces: add one (Variables ▸ Biases ▸ New), and compute the series."
        return
    }
    if {[S fo_show] eq "atoms"} {
        _lines_plot $c forces {atoms:rms atoms:max} "Force on the atoms ([::CVDash::Core::unit_of energy]/[::CVDash::Core::unit_of length])" 1
        return
    }
    set sel [::CVDash::GUI::selected_colvars]
    set ids {}
    foreach id [::CVDash::Core::columns {force}] {
        set nm [dict get [::CVDash::Core::meta $id] name]
        if {(![llength $sel] && [llength [::CVDash::Core::biases_of $nm]]) || $nm in $sel} { lappend ids $id }
    }
    if {![llength $ids]} {
        ::CVDash::Plot::empty $c "No force on these colvars" "No bias acts on the selected colvars."
        return
    }
    _lines_plot $c forces $ids "Bias force on the colvar (energy per colvar unit)" 1
}
proc ::CVDash::Plots::cursor_forces {c} { _time_cursor $c }
proc ::CVDash::Plots::hover_forces {c x y} { _hover_lines $c forces $x $y }
proc ::CVDash::Plots::click_forces {c x y add} { _click_time $c $x $y }
proc ::CVDash::Plots::wheel_forces {c x y d} { _wheel_time $c $x $y $d }
proc ::CVDash::Plots::drag_forces {c phase x y shift} { _drag_time $c $phase $x $y $shift }

#---------------------------------------------------------------------------
# Correlation: the matrix, and autocorrelations
#---------------------------------------------------------------------------

proc ::CVDash::Plots::draw_corr {c} {
    if {![_begin $c corr]} return
    if {![::CVDash::Core::has_data]} { ::CVDash::Plot::empty $c "No series yet" "Press Compute."; return }
    if {[S corr_show] eq "acf"} { _draw_acf $c } else { _draw_matrix $c }
    _stale_note $c
}

proc ::CVDash::Plots::_draw_matrix {c} {
    variable hit; variable cache
    set ids [selected_columns 40 0]
    if {[llength $ids] < 2} { set ids [lrange [::CVDash::Core::columns {cv}] 0 39] }
    if {[llength $ids] < 2} { ::CVDash::Plot::empty $c "One colvar" "The correlation matrix needs two colvars or components at least."; return }
    lassign [frame_range] k0 k1
    set key [list $::CVDash::Core::aserial $ids $k0 $k1]
    if {![info exists cache(corr)] || [lindex $cache(corr) 0] ne $key} {
        set cols {}
        foreach id $ids {
            set m [::CVDash::Core::meta $id]
            lappend cols [list [lrange [::CVDash::Core::values $id] $k0 $k1] [dict get $m periodic] \
                [expr {[dict exists $m period] ? [dict get $m period] : 360.0}]]
        }
        set cache(corr) [list $key [::CVDash::Stats::corr_matrix $cols]]
    }
    set R [lindex $cache(corr) 1]
    set n [llength $ids]
    set labels [lmap id $ids {label_of $id}]
    set lw 0
    foreach l $labels { set lw [expr {max($lw, [font measure CvdSmall $l])}] }
    lassign [::CVDash::Plot::size $c] W H
    set lw [expr {min($lw, int($W * 0.3))}]
    set top [expr {16 + [::CVDash::Plot::bar_height] + 6}]
    set left [expr {$lw + 12}]
    set side [expr {min($W - $left - 18, $H - $top - $lw - 14)}]
    if {$side < 60} { ::CVDash::Plot::empty $c "Not enough room" "Make the window larger, or select fewer colvars."; return }
    set cell [expr {$side / double($n)}]
    set left [expr {$left + max(0, ($W - $left - 18 - $side) / 2)}]
    set cmap [pal corr_cmap bluered]
    for {set i 0} {$i < $n} {incr i} {
        for {set j 0} {$j < $n} {incr j} {
            set r [lindex $R $i $j]
            set xa [expr {$left + $j * $cell}]; set ya [expr {$top + $i * $cell}]
            set col [expr {$r eq "" ? "#e5e7eb" : [::CVDash::Cmap::at $cmap [expr {($r + 1) / 2.0}]]}]
            $c create rectangle $xa $ya [expr {$xa + $cell + 0.5}] [expr {$ya + $cell + 0.5}] -fill $col -outline "" -tags cells
            if {[S corr_values] && $r ne "" && $cell >= [font measure CvdSmall "−0.00"] + 4 && $cell >= [::CVDash::Plot::lh] + 2} {
                set ink [expr {abs($r) > 0.6 ? "white" : "#111827"}]
                $c create text [expr {$xa + $cell / 2}] [expr {$ya + $cell / 2}] -text [string map {- −} [format %.2f $r]] \
                    -font CvdSmall -fill $ink -tags values
            }
        }
        set l [::CVDash::Plot::elide CvdSmall $lw [lindex $labels $i]]
        $c create text [expr {$left - 6}] [expr {$top + ($i + 0.5) * $cell}] -text $l -anchor e -font CvdSmall -fill $::CVDash::Plot::theme(text) -tags axis
        $c create text [expr {$left + ($i + 0.5) * $cell}] [expr {$top + $side + 6}] -text $l -anchor e -angle 90 \
            -font CvdSmall -fill $::CVDash::Plot::theme(text) -tags axis
    }
    $c create rectangle $left $top [expr {$left + $side}] [expr {$top + $side}] -outline $::CVDash::Plot::theme(axis) -tags axis
    set lut [lmap i [::CVDash::Plot::decimate_idx 256 48] {::CVDash::Cmap::at $cmap [expr {$i / 255.0}]}]
    ::CVDash::Plot::colorbar_titled $c $left 6 $lut −1 1 [list "correlation (circular for periodic colvars)" "correlation" ""]
    variable hit
    set hit($c,matrix) [list $ids $R $left $top $cell $n]
}

proc ::CVDash::Plots::_matrix_cell {c x y} {
    variable hit
    if {![info exists hit($c,matrix)]} { return "" }
    lassign $hit($c,matrix) ids R left top cell n
    set j [expr {int(floor(($x - $left) / $cell))}]; set i [expr {int(floor(($y - $top) / $cell))}]
    if {$i < 0 || $j < 0 || $i >= $n || $j >= $n} { return "" }
    list $i $j
}

proc ::CVDash::Plots::_draw_acf {c} {
    variable hit; variable cache
    set ids [selected_columns 8]
    if {![llength $ids]} { ::CVDash::Plot::empty $c "No colvars" ""; return }
    lassign [frame_range] k0 k1
    set step [dict get $::CVDash::Core::analysis step]
    set n [expr {$k1 - $k0 + 1}]
    if {$n < 8} { ::CVDash::Plot::empty $c "Too few frames" "Autocorrelations need 8 analysed frames at least."; return }
    set maxlag [string trim [S corr_maxlag]]
    set curves {}
    set taus {}
    foreach id $ids {
        # (τ and the curve share their sums with the table and export)
        lassign [::CVDash::Core::tau $id $k0 $k1] tau g
        lappend taus $tau $g
        set L [expr {[string is integer -strict $maxlag] && $maxlag > 0 ? $maxlag / $step : int(min($n / 3, max(20, 8 * $tau + 10)))}]
        set L [expr {max(2, min($L, $n - 1))}]
        lappend curves $id [::CVDash::Core::acf $id $L $k0 $k1]
    }
    set Lmax 0
    foreach {id a} $curves { set Lmax [expr {max($Lmax, [llength $a] - 1)}] }
    lassign [xaxis] mode xlab dt
    set scale [expr {$mode eq "time" ? $step * $dt : $step}]
    set items {}
    set k 0
    foreach {id a} $curves {
        lassign [style_of $id $k] col
        lassign [lrange $taus [expr {2 * $k}] [expr {2 * $k + 1}]] tau g
        lappend items [format "%s: τ %s, g %.3g" [label_of $id] [::CVDash::Plot::fmt [expr {$tau * $scale}]] $g] $col
        incr k
    }
    set rows [legend_rows $c $items]
    ::CVDash::Plot::setup $c 0 [expr {$Lmax * $scale}] -0.25 1.05 \
        [list [::CVDash::Plot::ml] [::CVDash::Plot::top_margin $rows] 18 [::CVDash::Plot::mb]]
    ::CVDash::Plot::axes $c "Lag ([expr {$mode eq "time" ? "ps" : "frames"}])" "Autocorrelation" auto auto [gridopt]
    lassign [::CVDash::Plot::area $c] x0 y0 x1 y1
    set p0 [::CVDash::Plot::Y $c 0]
    $c create line $x0 $p0 $x1 $p0 -fill $::CVDash::Plot::theme(axis) -tags zero
    set k 0
    foreach {id a} $curves {
        lassign [style_of $id $k] col dash
        set xs {}
        for {set i 0} {$i < [llength $a]} {incr i} { lappend xs [expr {$i * $scale}] }
        set pts [_line $c $xs $a]
        if {[llength $pts] >= 4} { $c create line $pts -fill $col -dash $dash -width [lw] -tags series }
        set tau [lindex $taus [expr {2 * $k}]]
        set px [::CVDash::Plot::X $c [expr {$tau * $scale}]]
        if {$px >= $x0 && $px <= $x1} { $c create line $px $p0 $px [expr {$p0 - 8}] -fill $col -width 2 -tags tau }
        incr k
    }
    legend $c $items
    set hit($c,acf) [list $ids $curves $scale]
}

proc ::CVDash::Plots::hover_corr {c x y} {
    variable hit
    if {[info exists hit($c,matrix)]} {
        set ij [_matrix_cell $c $x $y]
        if {$ij eq ""} { return "" }
        lassign $ij i j
        lassign $hit($c,matrix) ids R
        set a [lindex $ids $i]; set b [lindex $ids $j]
        set r [lindex $R $i $j]
        set pa [dict get [::CVDash::Core::meta $a] periodic]; set pb [dict get [::CVDash::Core::meta $b] periodic]
        set kind [expr {$pa && $pb ? "circular" : ($pa || $pb ? "circular–linear" : "Pearson")}]
        return "[label_of $a] and [label_of $b]: r = [expr {$r eq "" ? "–" : [format %.3f $r]}] ($kind) · click: the 2D plot"
    }
    if {[info exists hit($c,acf)] && [::CVDash::Plot::inside $c $x $y]} {
        lassign $hit($c,acf) ids curves scale
        set lag [expr {int(round([::CVDash::Plot::invX $c $x] / $scale))}]
        set parts {}
        foreach {id a} $curves { if {$lag >= 0 && $lag < [llength $a]} { lappend parts "[label_of $id] [format %.3f [lindex $a $lag]]" } }
        return "lag [::CVDash::Plot::fmt [expr {$lag * $scale}]]: [join $parts {, }]"
    }
    return ""
}
proc ::CVDash::Plots::click_corr {c x y add} {
    variable hit
    if {![info exists hit($c,matrix)]} return
    set ij [_matrix_cell $c $x $y]
    if {$ij eq ""} return
    lassign $ij i j
    lassign $hit($c,matrix) ids
    ::CVDash::GUI::select_columns [list [lindex $ids $i] [lindex $ids $j]]
    ::CVDash::GUI::show_tab pair
}
