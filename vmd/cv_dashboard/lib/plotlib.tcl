#
# Colvars Dashboard - minimal canvas plotting toolkit
#
# A plot is a canvas plus a data->pixel transform stored in G($c,*).
#

namespace eval ::CVDash::Plot {
    namespace export X Y
    variable G
    variable theme
    array set theme {
        bg      #ffffff
        plotbg  #fcfcfd
        grid    #eceef3
        axis    #9aa1ad
        text    #3b4250
        muted   #8a909c
        cursor  #d62728
        accent  #1f5fae
    }
}

proc ::CVDash::Plot::init_fonts {} {
    # With the window's fonts module: one family and size for everything.
    if {[namespace exists ::CVDash::Fonts]} { ::CVDash::Fonts::init; return }
    foreach {name spec} {
        CvdSmall {-family Helvetica -size 10}
        CvdText  {-family Helvetica -size 11}
        CvdBold  {-family Helvetica -size 11 -weight bold}
        CvdTitle {-family Helvetica -size 12 -weight bold}
        CvdBig   {-family Helvetica -size 16 -weight bold}
    } {
        if {$name ni [font names]} { font create $name {*}$spec }
    }
}

# Drawing size of a canvas: its on-screen size, or its configured size when
# it is not mapped (off-screen rendering for figure export).
proc ::CVDash::Plot::size {c} {
    if {[winfo ismapped $c] && [winfo width $c] >= 50} {
        return [list [winfo width $c] [winfo height $c]]
    }
    return [list [$c cget -width] [$c cget -height]]
}

# Sizes that follow the text size (the window's, or the figures' reference
# size), never smaller than those of the 10-12 pt plot fonts.
proc ::CVDash::Plot::lh {{f CvdSmall}} { font metrics $f -linespace }
# left margin: tick labels ("−180") and the rotated axis title
proc ::CVDash::Plot::ml {} { expr {max(58, 6 + [font measure CvdSmall "−180"] + 6 + [lh CvdText] + 2)} }
# bottom margin: tick labels and the axis title
proc ::CVDash::Plot::mb {} { expr {max(42, 6 + [lh] + 3 + [lh CvdText] + 2)} }
# a legend row, and the top margin over `rows` of them
proc ::CVDash::Plot::rowh {} { expr {max(15, [lh] + 2)} }
proc ::CVDash::Plot::top_margin {rows} { expr {16 + $rows * [rowh]} }
# height of a colour bar with its end labels
proc ::CVDash::Plot::bar_height {} { expr {8 + 2 + [lh]} }

# Define the data window and margins {left top right bottom} for canvas c.
proc ::CVDash::Plot::setup {c xmin xmax ymin ymax {margins {58 22 18 42}}} {
    variable G
    lassign $margins ml mt mr mb
    lassign [size $c] W H
    if {$xmax == $xmin} { set xmax [expr {$xmin + 1}] }
    if {$ymax == $ymin} { set ymax [expr {$ymin + 1}] }
    array set G [list $c,x0 $ml $c,y0 $mt \
        $c,x1 [expr {$W - $mr}] $c,y1 [expr {$H - $mb}] \
        $c,xmin $xmin $c,xmax $xmax $c,ymin $ymin $c,ymax $ymax \
        $c,W $W $c,H $H]
}

proc ::CVDash::Plot::X {c x} {
    variable G
    expr {$G($c,x0) + ($x - $G($c,xmin)) / double($G($c,xmax) - $G($c,xmin)) * ($G($c,x1) - $G($c,x0))}
}
proc ::CVDash::Plot::Y {c y} {
    variable G
    expr {$G($c,y1) - ($y - $G($c,ymin)) / double($G($c,ymax) - $G($c,ymin)) * ($G($c,y1) - $G($c,y0))}
}
# The transform of X and Y as numbers, for loops over many points (the same
# arithmetic as X and Y, in the same order): {x0 xmin dx w y1 ymin dy h},
#   X = x0 + (x - xmin) / dx * w      Y = y1 - (y - ymin) / dy * h
proc ::CVDash::Plot::xform {c} {
    variable G
    list $G($c,x0) $G($c,xmin) [expr {double($G($c,xmax) - $G($c,xmin))}] [expr {$G($c,x1) - $G($c,x0)}] \
        $G($c,y1) $G($c,ymin) [expr {double($G($c,ymax) - $G($c,ymin))}] [expr {$G($c,y1) - $G($c,y0)}]
}
proc ::CVDash::Plot::invX {c px} {
    variable G
    expr {$G($c,xmin) + ($px - $G($c,x0)) / double($G($c,x1) - $G($c,x0)) * ($G($c,xmax) - $G($c,xmin))}
}
proc ::CVDash::Plot::invY {c py} {
    variable G
    expr {$G($c,ymin) + ($G($c,y1) - $py) / double($G($c,y1) - $G($c,y0)) * ($G($c,ymax) - $G($c,ymin))}
}
proc ::CVDash::Plot::inside {c px py} {
    variable G
    expr {$px >= $G($c,x0) && $px <= $G($c,x1) && $py >= $G($c,y0) && $py <= $G($c,y1)}
}
proc ::CVDash::Plot::area {c} {
    variable G
    list $G($c,x0) $G($c,y0) $G($c,x1) $G($c,y1)
}

# "Nice" tick positions covering [lo, hi] with about n ticks.
proc ::CVDash::Plot::nice_ticks {lo hi {n 6}} {
    set span [expr {double($hi - $lo)}]
    if {$span <= 0} { return [list $lo] }
    set raw [expr {$span / max(1, $n)}]
    set mag [expr {pow(10, floor(log10($raw)))}]
    set f [expr {$raw / $mag}]
    if {$f < 1.5} { set s 1 } elseif {$f < 3} { set s 2 } elseif {$f < 7} { set s 5 } else { set s 10 }
    set step [expr {$s * $mag}]
    set t [expr {ceil($lo / $step) * $step}]
    set out {}
    while {$t <= $hi + 1e-9 * $span} {
        lappend out [expr {abs($t) < 1e-12 ? 0.0 : $t}]
        set t [expr {$t + $step}]
    }
    return $out
}

proc ::CVDash::Plot::fmt {v} {
    if {$v == int($v) && abs($v) < 1e9} { return [expr {int($v)}] }
    if {abs($v) >= 100} { return [format %.0f $v] }
    if {abs($v) >= 1} { return [format %.1f $v] }
    # (0.005 and 0.015 stay apart)
    if {abs($v) < 0.1} { return [format %.3g $v] }
    return [format %.2f $v]
}

# A tick label: the fewest decimals that write the tick exactly (nice
# ticks: 25.75 and 25.8 never print alike), in scientific notation for
# very large or small values.
proc ::CVDash::Plot::tickfmt {v} {
    set a [expr {abs($v)}]
    if {$a < 1e-12} { return 0 }
    if {$a >= 1e6 || $a < 1e-4} { return [format %.3g $v] }
    for {set d 0} {$d <= 5} {incr d} {
        set t [format %.${d}f $v]
        if {abs($t - $v) <= 1e-9 * max(1.0, $a)} { return $t }
    }
    format %.4g $v
}

# Background, grid, ticks, axis labels.
#   xticks/yticks: explicit list, or "auto"
proc ::CVDash::Plot::axes {c xlabel ylabel {xticks auto} {yticks auto} {opts {}}} {
    variable G; variable theme
    set o [dict merge {xfmt ::CVDash::Plot::tickfmt yfmt ::CVDash::Plot::tickfmt grid 1} $opts]
    lassign [area $c] x0 y0 x1 y1
    $c create rectangle $x0 $y0 $x1 $y1 -fill $theme(plotbg) -outline "" -tags {bg plotbg}
    # ticks whose labels do not touch: fewer "nice" ticks, or every k-th of
    # the given ones
    set xl [_fit_ticks $c x $xticks [dict get $o xfmt] [expr {max(3, int(($x1 - $x0) / 90))}]]
    set yl [_fit_ticks $c y $yticks [dict get $o yfmt] [expr {max(3, int(($y1 - $y0) / 45))}]]
    lassign $xl xticks xlab
    lassign $yl yticks ylab
    foreach t $xticks {
        set px [X $c $t]
        if {$px < $x0 - 0.5 || $px > $x1 + 0.5} continue
        if {[dict get $o grid]} { $c create line $px $y0 $px $y1 -fill $theme(grid) -tags grid }
        $c create line $px $y1 $px [expr {$y1 + 4}] -fill $theme(axis) -tags axis
        if {$t in $xlab} {
            $c create text $px [expr {$y1 + 6}] -text [{*}[dict get $o xfmt] $t] -anchor n \
                -font CvdSmall -fill $theme(text) -tags axis
        }
    }
    # the x labels' boxes, so that a y label in the corner does not cover one
    set lh [lh]
    set xboxes {}
    foreach t $xlab {
        set px [X $c $t]
        set hw [expr {[font measure CvdSmall [{*}[dict get $o xfmt] $t]] / 2.0}]
        lappend xboxes [list [expr {$px - $hw}] [expr {$y1 + 6}] [expr {$px + $hw}] [expr {$y1 + 6 + $lh}]]
    }
    foreach t $yticks {
        set py [Y $c $t]
        if {$py < $y0 - 0.5 || $py > $y1 + 0.5} continue
        if {[dict get $o grid]} { $c create line $x0 $py $x1 $py -fill $theme(grid) -tags grid }
        $c create line [expr {$x0 - 4}] $py $x0 $py -fill $theme(axis) -tags axis
        set tw [font measure CvdSmall [{*}[dict get $o yfmt] $t]]
        set yb [list [expr {$x0 - 6 - $tw}] [expr {$py - $lh / 2.0}] [expr {$x0 - 6}] [expr {$py + $lh / 2.0}]]
        foreach b $xboxes {
            if {[lindex $yb 0] < [lindex $b 2] - 1 && [lindex $b 0] < [lindex $yb 2] - 1 &&
                [lindex $yb 1] < [lindex $b 3] - 1 && [lindex $b 1] < [lindex $yb 3] - 1} { set t "" }
        }
        if {$t ne "" && $t in $ylab} {
            $c create text [expr {$x0 - 6}] $py -text [{*}[dict get $o yfmt] $t] -anchor e \
                -font CvdSmall -fill $theme(text) -tags axis
        }
    }
    $c create line $x0 $y1 $x1 $y1 -fill $theme(axis) -tags axis
    $c create line $x0 $y0 $x0 $y1 -fill $theme(axis) -tags axis
    lassign [size $c] W H
    if {$xlabel ne ""} {
        # centred under the plot, but on the canvas
        set f [_fit_font $xlabel [expr {$W - 4}]]
        set tw [font measure $f $xlabel]
        set cx [expr {max($tw / 2.0 + 2, min($W - $tw / 2.0 - 2, ($x0 + $x1) / 2.0))}]
        $c create text $cx [expr {$y1 + 6 + $lh + 3}] -text $xlabel -anchor n -font $f -fill $theme(text) -tags axis
    }
    if {$ylabel ne ""} {
        set f [_fit_font $ylabel [expr {$H - 4}]]
        set tw [font measure $f $ylabel]
        set cy [expr {max($tw / 2.0 + 2, min($H - $tw / 2.0 - 2, ($y0 + $y1) / 2.0))}]
        $c create text [expr {max(14, 2 + [lh $f] / 2.0)}] $cy -text $ylabel -angle 90 -anchor center \
            -font $f -fill $theme(text) -tags axis
    }
}

# The axis-title font: the text font, or the small one when the text font
# does not fit in `room` pixels.
proc ::CVDash::Plot::_fit_font {txt room} {
    expr {[font measure CvdText $txt] <= $room ? "CvdText" : "CvdSmall"}
}

# Ticks of one axis, and the ones that get a label: {ticks labelled}.
# "auto": the nice ticks, fewer until their labels have room. A given list:
# every k-th tick labelled (preferring the set with 0).
proc ::CVDash::Plot::_fit_ticks {c axis ticks fmt n} {
    variable G
    if {$ticks eq "auto"} {
        set lo $G($c,${axis}min); set hi $G($c,${axis}max)
        for {set k $n} {$k >= 1} {incr k -1} {
            set ticks [nice_ticks $lo $hi $k]
            if {[_labels_fit $c $axis $ticks $fmt]} break
        }
        return [list $ticks $ticks]
    }
    for {set k 1} {$k <= max(1, [llength $ticks])} {incr k} {
        set best ""
        for {set r 0} {$r < $k} {incr r} {
            set sub {}
            for {set i $r} {$i < [llength $ticks]} {incr i $k} { lappend sub [lindex $ticks $i] }
            if {![_labels_fit $c $axis $sub $fmt]} continue
            if {$best eq "" || (0 in $sub && 0 ni $best) || (0.0 in $sub && 0.0 ni $best)} { set best $sub }
        }
        if {$best ne ""} { return [list $ticks $best] }
    }
    return [list $ticks [lrange $ticks 0 0]]
}
proc ::CVDash::Plot::_labels_fit {c axis ticks fmt} {
    variable G
    set gap 6
    set lh [font metrics CvdSmall -linespace]
    set prev ""
    foreach t $ticks {
        if {$axis eq "x"} {
            set p [X $c $t]
            if {$p < $G($c,x0) - 0.5 || $p > $G($c,x1) + 0.5} continue
            set hw [expr {[font measure CvdSmall [{*}$fmt $t]] / 2.0}]
            if {$prev ne "" && $p - $hw < $prev + $gap} { return 0 }
            set prev [expr {$p + $hw}]
        } else {
            set p [Y $c $t]
            if {$p < $G($c,y0) - 0.5 || $p > $G($c,y1) + 0.5} continue
            if {$prev ne "" && abs($prev - $p) < $lh + 1} { return 0 }
            set prev $p
        }
    }
    return 1
}

# A colour bar (up to 140 px wide) with a title to its right, both inside
# the canvas: the bar narrows, then a shorter title (titles: the wordings,
# preferred first) is used, then none.
proc ::CVDash::Plot::colorbar_titled {c x y colors lo hi titles {tags legend}} {
    variable theme
    lassign [size $c] W H
    set room [expr {$W - 4 - $x}]
    set bw ""; set title ""
    foreach t $titles {
        set w [expr {min(140, $room - [font measure CvdSmall $t] - 6)}]
        if {$w >= 70} { set bw $w; set title $t; break }
    }
    if {$bw eq ""} { set bw [expr {max(40, min(140, $room))}] }
    colorbar $c $x $y $bw 8 $colors $lo $hi "" $tags
    if {$title ne ""} {
        $c create text [expr {$x + $bw + 6}] [expr {$y + 4}] -text $title -anchor w -font CvdSmall \
            -fill $theme(muted) -tags $tags
    }
}

# The first of several wordings that fits in maxw pixels (the last one
# otherwise).
proc ::CVDash::Plot::first_fit {font maxw args} {
    foreach t $args { if {[font measure $font $t] <= $maxw} { return $t } }
    lindex $args end
}
# A text cut to maxw pixels, ending with "…" when cut.
proc ::CVDash::Plot::elide {font maxw text} {
    if {[font measure $font $text] <= $maxw} { return $text }
    set lo 0; set hi [string length $text]
    while {$lo < $hi} {
        set mid [expr {($lo + $hi + 1) / 2}]
        if {[font measure $font "[string range $text 0 [expr {$mid - 1}]]…"] <= $maxw} { set lo $mid } else { set hi [expr {$mid - 1}] }
    }
    return "[string trimright [string range $text 0 [expr {$lo - 1}]]]…"
}

# Centered placeholder message.
proc ::CVDash::Plot::empty {c msg {sub ""}} {
    variable theme
    $c delete all
    lassign [size $c] W H
    # the title ends, and the text below it starts, at fixed heights: the text
    # may take several lines
    $c create text [expr {$W/2}] [expr {$H/2}] -text $msg -font CvdTitle -fill $theme(muted) -anchor s
    if {$sub ne ""} {
        $c create text [expr {$W/2}] [expr {$H/2 + 6}] -text $sub -font CvdText -anchor n \
            -fill $theme(muted) -width [expr {max(200, $W - 80)}] -justify center
    }
}

# Legend in the top margin, wrapping onto extra rows. items: {label color ...}
# legend_rows gives the number of rows before the plot is set up, so the top
# margin can make room.
proc ::CVDash::Plot::legend_rows {c items {ml 58} {mr 18}} {
    set avail [expr {max(100, [lindex [size $c] 0] - $ml - $mr)}]
    set rows 1; set x 0
    foreach {lab col} $items {
        set tw [expr {[font measure CvdSmall $lab] + 26}]
        if {$x + $tw > $avail && $x > 0} { incr rows; set x 0 }
        set x [expr {$x + $tw}]
    }
    return $rows
}
proc ::CVDash::Plot::legend {c items {y ""}} {
    variable theme
    lassign [area $c] x0 y0 x1 y1
    set rh [rowh]
    if {$y eq ""} { set y [expr {5 + $rh / 2.0}] }
    set x $x0
    foreach {lab col} $items {
        set tw [expr {[font measure CvdSmall $lab] + 26}]
        if {$x + $tw > $x1 && $x > $x0} { set x $x0; set y [expr {$y + $rh}] }
        $c create rectangle $x [expr {$y - 4}] [expr {$x + 12}] [expr {$y + 4}] \
            -fill $col -outline "" -tags legend
        $c create text [expr {$x + 16}] $y -text $lab -anchor w -font CvdSmall \
            -fill $theme(text) -tags legend
        set x [expr {$x + $tw}]
    }
}

# Horizontal colour bar: colors = list of Tk colours, placed at (x,y,w,h).
proc ::CVDash::Plot::colorbar {c x y w h colors lo hi {label ""} {tags colorbar}} {
    variable theme
    set n [llength $colors]
    for {set i 0} {$i < $n} {incr i} {
        set xa [expr {$x + $w * double($i) / $n}]
        set xb [expr {$x + $w * double($i + 1) / $n + 0.5}]
        $c create rectangle $xa $y $xb [expr {$y + $h}] -fill [lindex $colors $i] -outline "" -tags $tags
    }
    $c create rectangle $x $y [expr {$x + $w}] [expr {$y + $h}] -outline $theme(axis) -tags $tags
    $c create text $x [expr {$y + $h + 2}] -text $lo -anchor nw -font CvdSmall -fill $theme(text) -tags $tags
    $c create text [expr {$x + $w}] [expr {$y + $h + 2}] -text $hi -anchor ne -font CvdSmall -fill $theme(text) -tags $tags
    if {$label ne ""} {
        $c create text [expr {$x + $w / 2.0}] [expr {$y + $h + 2}] -text $label -anchor n \
            -font CvdSmall -fill $theme(muted) -tags $tags
    }
}

# Break a (wrapped) angle series into polyline runs, splitting at ±180 jumps.
#   xs, ys: data lists. Returns a list of flat pixel coordinate lists.
proc ::CVDash::Plot::wrapped_runs {c xs ys {period 360.0}} {
    if {[::CVDash::Stats::native_has wrapped_runs]} { return [::cvdash_native::wrapped_runs $xs $ys $period {*}[xform $c]] }
    set runs {}
    set cur {}
    set prev ""
    set half [expr {$period / 2.0}]
    lassign [xform $c] x0 xmin dx w y1 ymin dy h
    foreach x $xs y $ys {
        if {$y eq ""} {
            # a missing value breaks the line
            if {[llength $cur] >= 4} { lappend runs $cur }
            set cur {}; set prev ""
            continue
        }
        if {$prev ne "" && abs($y - $prev) > $half} {
            if {[llength $cur] >= 4} { lappend runs $cur }
            set cur {}
        }
        lappend cur [expr {$x0 + ($x - $xmin) / $dx * $w}] [expr {$y1 - ($y - $ymin) / $dy * $h}]
        set prev $y
    }
    if {[llength $cur] >= 4} { lappend runs $cur }
    return $runs
}

# Evenly thin a list to at most n elements (keeps first and last).
proc ::CVDash::Plot::decimate_idx {len n} {
    if {$len <= $n} {
        set out {}
        for {set i 0} {$i < $len} {incr i} { lappend out $i }
        return $out
    }
    set out {}
    for {set k 0} {$k < $n} {incr k} {
        lappend out [expr {int(round(double($k) * ($len - 1) / ($n - 1)))}]
    }
    return $out
}
