#
# Colvars Dashboard - statistics of the series (no Tk dependency)
#
# Periodic colvars (dihedrals: period 360°) use circular statistics: the
# mean of the unit vectors, the circular standard deviation √(−2 ln R),
# histograms over one period, and autocorrelations of the unit vectors.
#

namespace eval ::CVDash::Stats {
    variable cache
    variable pi [expr {acos(-1)}]
    # Boltzmann's constant in the energy unit of each unit system
    variable kB {real 0.0019872041 gromacs 0.0083144626 metal 8.617333262e-5 electron 3.166811563e-6}
}

proc ::CVDash::Stats::clear {} { variable cache; array unset cache }

# The values of a series without its missing ones ("").
proc ::CVDash::Stats::present {xs} { lsearch -all -inline -not -exact $xs "" }
# Two series at the frames where both have a value: {xs ys}.
proc ::CVDash::Stats::pairs {xs ys} {
    if {[lsearch -exact $xs ""] < 0 && [lsearch -exact $ys ""] < 0} { return [list $xs $ys] }
    set a {}; set b {}
    foreach x $xs y $ys {
        if {$x eq "" || $y eq ""} continue
        lappend a $x; lappend b $y
    }
    list $a $b
}

proc ::CVDash::Stats::kT {units T} {
    variable kB
    if {![dict exists $kB $units]} { set units real }
    expr {[dict get $kB $units] * $T}
}

# x wrapped into [wrap − period/2, wrap + period/2).
proc ::CVDash::Stats::wrap {x period {center 0.0}} {
    set lo [expr {$center - $period / 2.0}]
    expr {$x - $period * floor(($x - $lo) / $period)}
}

# A periodic series made continuous (no jumps of more than half a period).
proc ::CVDash::Stats::unwrap {xs period} {
    set out {}
    set prev ""
    set shift 0.0
    set half [expr {$period / 2.0}]
    foreach x $xs {
        if {$x eq ""} { lappend out ""; continue }
        if {$prev ne ""} {
            set d [expr {$x - $prev}]
            if {$d > $half} { set shift [expr {$shift - $period}] } elseif {$d < -$half} { set shift [expr {$shift + $period}] }
        }
        lappend out [expr {$x + $shift}]
        set prev $x
    }
    return $out
}

# n mean sd min max (and for a periodic series: the circular mean, the
# circular sd, R; min and max within the period), and the median, the
# autocorrelation time tau (frames between analysed frames), the
# statistical inefficiency g = 1 + 2 tau and the effective number of
# samples n/g.
proc ::CVDash::Stats::describe {xs {periodic 0} {period 360.0} {full 1}} {
    set n [llength $xs]
    if {$n == 0} { return [dict create n 0] }
    set lo [lindex $xs 0]; set hi $lo
    foreach x $xs {
        if {$x < $lo} { set lo $x }
        if {$x > $hi} { set hi $x }
    }
    set out [dict merge [dict create n $n min $lo max $hi] [mean_sd $xs $periodic $period]]
    if {$periodic} {
        # the median of the angles measured from the circular mean
        set mean [dict get $out mean]
        set d [lmap x $xs {expr {$x - $mean - $period * floor(($x - $mean + $period / 2.0) / $period)}}]
        dict set out median [wrap [expr {$mean + [quantile [lsort -real $d] 0.5]}] $period $mean]
    } else {
        dict set out median [quantile [lsort -real $xs] 0.5]
    }
    # (without full: no autocorrelation, which costs the most)
    if {!$full} { return $out }
    with_tau $out [tau $xs $periodic $period]
}

# The part of describe that the colvar table shows, without the search for
# the extremes and the sort: n periodic mean sd (and R).
proc ::CVDash::Stats::mean_sd {xs {periodic 0} {period 360.0}} {
    variable pi
    set n [llength $xs]
    if {$n == 0} { return [dict create n 0] }
    set out [dict create n $n periodic $periodic]
    if {$periodic} {
        set k [expr {2 * $pi / $period}]
        set sc 0.0; set ss 0.0
        foreach x $xs { set sc [expr {$sc + cos($k * $x)}]; set ss [expr {$ss + sin($k * $x)}] }
        set R [expr {sqrt($sc * $sc + $ss * $ss) / $n}]
        set mean [expr {atan2($ss, $sc) / $k}]
        set sd [expr {$R > 1e-12 ? sqrt(max(0.0, -2.0 * log(min(1.0, $R)))) / $k : $period / 2.0}]
        dict set out mean $mean
        dict set out sd $sd
        dict set out R $R
    } else {
        set s 0.0
        foreach x $xs { set s [expr {$s + $x}] }
        set mean [expr {$s / $n}]
        set v 0.0
        foreach x $xs { set v [expr {$v + ($x - $mean) * ($x - $mean)}] }
        dict set out mean $mean
        dict set out sd [expr {$n > 1 ? sqrt($v / ($n - 1)) : 0.0}]
    }
    return $out
}

# The q-quantile of a sorted list (linear interpolation).
proc ::CVDash::Stats::quantile {sorted q} {
    set n [llength $sorted]
    if {$n == 0} { return "" }
    set p [expr {$q * ($n - 1)}]
    set i [expr {int(floor($p))}]
    set f [expr {$p - $i}]
    if {$i >= $n - 1} { return [lindex $sorted end] }
    expr {[lindex $sorted $i] * (1 - $f) + [lindex $sorted [expr {$i + 1}]] * $f}
}

#---------------------------------------------------------------------------
# Distributions
#---------------------------------------------------------------------------

# A range for the histogram of xs: one period around the wrap centre, or
# the data's range with a little room.
proc ::CVDash::Stats::range {xs periodic period wrap} {
    if {$periodic} { return [list [expr {$wrap - $period / 2.0}] [expr {$wrap + $period / 2.0}]] }
    set lo [::tcl::mathfunc::min {*}$xs]; set hi [::tcl::mathfunc::max {*}$xs]
    if {$hi - $lo < 1e-12} { set lo [expr {$lo - 0.5}]; set hi [expr {$hi + 0.5}] }
    list $lo $hi
}

# Counts of xs in nb bins over [lo, hi] (values outside are left out; a
# periodic series is wrapped into the range first). Returns the counts.
proc ::CVDash::Stats::histogram {xs nb lo hi {periodic 0} {period 360.0}} {
    set c [lrepeat $nb 0]
    set w [expr {double($hi - $lo) / $nb}]
    if {$w <= 0} { return $c }
    foreach x $xs {
        if {$x eq ""} continue
        if {$periodic} { set x [expr {$x - $period * floor(($x - $lo) / $period)}] }
        set k [expr {int(floor(($x - $lo) / $w))}]
        if {$k == $nb && $x <= $hi + 1e-9 * abs($w)} { set k [expr {$nb - 1}] }
        if {$k >= 0 && $k < $nb} { lset c $k [expr {[lindex $c $k] + 1}] }
    }
    return $c
}

# A number of bins for n samples (Freedman–Diaconis, between 10 and 120).
proc ::CVDash::Stats::auto_bins {xs lo hi} {
    set n [llength $xs]
    if {$n < 4} { return 10 }
    set s [lsort -real $xs]
    set iqr [expr {[quantile $s 0.75] - [quantile $s 0.25]}]
    if {$iqr <= 0} { return [expr {min(120, max(10, int(sqrt($n))))}] }
    set h [expr {2.0 * $iqr / pow($n, 1.0 / 3)}]
    expr {max(10, min(120, int(ceil(($hi - $lo) / $h))))}
}

# Probability density of counts (bins of width w).
proc ::CVDash::Stats::density {counts w} {
    set n [::tcl::mathop::+ 0 {*}$counts]
    if {$n == 0 || $w <= 0} { return [lmap c $counts {expr {0.0}}] }
    lmap c $counts {expr {double($c) / ($n * $w)}}
}

# Free energy −kT ln P of counts, 0 at the most populated bin; "" where
# a bin is empty.
proc ::CVDash::Stats::free_energy {counts kT} {
    set mx [::tcl::mathfunc::max 0 {*}$counts]
    if {$mx == 0} { return [lmap c $counts {expr {""}}] }
    lmap c $counts {expr {$c > 0 ? -$kT * log(double($c) / $mx) : ""}}
}

# Counts on an nx × ny grid: a list of ny rows (bottom to top) of nx counts.
proc ::CVDash::Stats::hist2d {xs ys nx ny xlo xhi ylo yhi {xper 0} {yper 0} {period 360.0} {yperiod ""}} {
    if {$yperiod eq ""} { set yperiod $period }
    set g [lrepeat [expr {$nx * $ny}] 0]
    set wx [expr {double($xhi - $xlo) / $nx}]; set wy [expr {double($yhi - $ylo) / $ny}]
    foreach x $xs y $ys {
        if {$x eq "" || $y eq ""} continue
        if {$xper} { set x [expr {$x - $period * floor(($x - $xlo) / $period)}] }
        if {$yper} { set y [expr {$y - $yperiod * floor(($y - $ylo) / $yperiod)}] }
        set i [expr {int(floor(($x - $xlo) / $wx))}]
        set j [expr {int(floor(($y - $ylo) / $wy))}]
        if {$i == $nx} { incr i -1 }
        if {$j == $ny} { incr j -1 }
        if {$i < 0 || $i >= $nx || $j < 0 || $j >= $ny} continue
        set k [expr {$j * $nx + $i}]
        lset g $k [expr {[lindex $g $k] + 1}]
    }
    set rows {}
    for {set j 0} {$j < $ny} {incr j} { lappend rows [lrange $g [expr {$j * $nx}] [expr {($j + 1) * $nx - 1}]] }
    return $rows
}

#---------------------------------------------------------------------------
# Correlations
#---------------------------------------------------------------------------

proc ::CVDash::Stats::pearson {xs ys} {
    lassign [pairs $xs $ys] xs ys
    set n [llength $xs]
    if {$n < 3 || [llength $ys] != $n} { return "" }
    set dx [vecsub $xs [lrepeat $n [vecmean $xs]]]
    set dy [vecsub $ys [lrepeat $n [vecmean $ys]]]
    set cxx [_dot $dx $dx]; set cyy [_dot $dy $dy]
    if {$cxx <= 0 || $cyy <= 0} { return "" }
    expr {[_dot $dx $dy] / sqrt($cxx * $cyy)}
}

# Circular–circular correlation (Jammalamadaka–SenGupta) of two periodic
# series, and circular–linear (Mardia, signed by the sine term) of a
# periodic one with a linear one.
proc ::CVDash::Stats::circ_circ {as bs period {bperiod ""}} {
    variable pi
    if {$bperiod eq ""} { set bperiod $period }
    set k [expr {2 * $pi / $period}]
    set kb [expr {2 * $pi / $bperiod}]
    set ma [dict get [describe_mean $as $k] mean]
    set mb [dict get [describe_mean $bs $kb] mean]
    set num 0.0; set da 0.0; set db 0.0
    foreach a $as b $bs {
        set sa [expr {sin($k * $a - $ma)}]; set sb [expr {sin($kb * $b - $mb)}]
        set num [expr {$num + $sa * $sb}]; set da [expr {$da + $sa * $sa}]; set db [expr {$db + $sb * $sb}]
    }
    if {$da <= 0 || $db <= 0} { return "" }
    expr {$num / sqrt($da * $db)}
}
proc ::CVDash::Stats::describe_mean {as k} {
    set sc 0.0; set ss 0.0
    foreach a $as { set sc [expr {$sc + cos($k * $a)}]; set ss [expr {$ss + sin($k * $a)}] }
    dict create mean [expr {atan2($ss, $sc)}]
}
proc ::CVDash::Stats::circ_lin {as xs period} {
    variable pi
    set k [expr {2 * $pi / $period}]
    set c [lmap a $as {expr {cos($k * $a)}}]
    set s [lmap a $as {expr {sin($k * $a)}}]
    _circ_lin_r [pearson $xs $c] [pearson $xs $s] [pearson $c $s]
}
# (from the correlations of x with cos, x with sin, and cos with sin)
proc ::CVDash::Stats::_circ_lin_r {rxc rxs rcs} {
    if {$rxc eq "" || $rxs eq "" || $rcs eq ""} { return "" }
    set den [expr {1 - $rcs * $rcs}]
    if {$den <= 1e-12} { return "" }
    set r2 [expr {($rxc * $rxc + $rxs * $rxs - 2 * $rxc * $rxs * $rcs) / $den}]
    set r [expr {sqrt(max(0.0, min(1.0, $r2)))}]
    # the sign of the stronger term, so that the matrix shows a direction
    expr {abs($rxs) >= abs($rxc) ? ($rxs < 0 ? -$r : $r) : ($rxc < 0 ? -$r : $r)}
}

# The correlations of every pair of columns, as corr gives them, the matrix
# as a list of rows (1.0 on the diagonal). cols: {values periodic period}
# of each column, all of one length. What corr computes per pair from
# each column (deviations from the mean, their sums of squares, the sines
# and cosines of an angle) is computed once per column: a pair is then one
# to three dot products (40 columns, 780 pairs: about 50 ms with the
# compiled backend instead of 0.8 s). Columns with missing values, or too
# short: corr of their pairs.
proc ::CVDash::Stats::corr_matrix {cols} {
    set prep {}
    foreach col $cols {
        lassign $col xs per period
        if {[llength $xs] < 3 || [lsearch -exact $xs ""] >= 0} { lappend prep ""; continue }
        lappend prep [_corr_prep $xs $per $period]
    }
    set n [llength $cols]
    set R {}
    for {set i 0} {$i < $n} {incr i} {
        set row {}
        for {set j 0} {$j < $n} {incr j} {
            if {$i == $j} { lappend row 1.0; continue }
            if {$j < $i} { lappend row [lindex $R $j $i]; continue }
            set pi [lindex $prep $i]; set pj [lindex $prep $j]
            if {$pi eq "" || $pj eq ""} {
                lassign [lindex $cols $i] xs xper xp
                lassign [lindex $cols $j] ys yper yp
                lappend row [corr $xs $ys $xper $yper $xp $yp]
            } else {
                lappend row [_corr_pair $pi $pj]
            }
        }
        lappend R $row
    }
    return $R
}

# What corr needs of a column without missing values: {lin d cxx} (the
# deviations from the mean and their sum of squares, as pearson has them),
# or for an angle {per sa da c s rcs}: its sines from its circular mean (as
# circ_circ has them) and their sum of squares, and the deviations and sums
# of squares of its cosines and sines (as pearson has them in circ_lin).
proc ::CVDash::Stats::_corr_prep {xs per period} {
    variable pi
    set n [llength $xs]
    if {!$per} {
        set d [vecsub $xs [lrepeat $n [vecmean $xs]]]
        return [list lin $d [_dot $d $d]]
    }
    set k [expr {2 * $pi / $period}]
    set ma [dict get [describe_mean $xs $k] mean]
    set sa [lmap a $xs {expr {sin($k * $a - $ma)}}]
    set c [lmap a $xs {expr {cos($k * $a)}}]
    set s [lmap a $xs {expr {sin($k * $a)}}]
    set dc [vecsub $c [lrepeat $n [vecmean $c]]]
    set ds [vecsub $s [lrepeat $n [vecmean $s]]]
    set cc [_dot $dc $dc]; set ss [_dot $ds $ds]
    set rcs [expr {$cc <= 0 || $ss <= 0 ? "" : [_dot $dc $ds] / sqrt($cc * $ss)}]
    list per $sa [_dot $sa $sa] [list $dc $cc] [list $ds $ss] $rcs
}
# pearson of two prepared parts {d cxx}.
proc ::CVDash::Stats::_pearson_prep {a b} {
    lassign $a dx cxx; lassign $b dy cyy
    if {$cxx <= 0 || $cyy <= 0} { return "" }
    expr {[_dot $dx $dy] / sqrt($cxx * $cyy)}
}
proc ::CVDash::Stats::_corr_pair {a b} {
    if {[lindex $a 0] eq "lin" && [lindex $b 0] eq "lin"} {
        return [_pearson_prep [lrange $a 1 2] [lrange $b 1 2]]
    }
    if {[lindex $a 0] eq "per" && [lindex $b 0] eq "per"} {
        # circ_circ
        lassign $a - sa da; lassign $b - sb db
        if {$da <= 0 || $db <= 0} { return "" }
        return [expr {[_dot $sa $sb] / sqrt($da * $db)}]
    }
    # circ_lin: the angle's cosines and sines against the linear column
    if {[lindex $a 0] eq "per"} { lassign [list $b $a] a b }
    lassign $b - - - dc ds rcs
    set x [lrange $a 1 2]
    _circ_lin_r [_pearson_prep $x $dc] [_pearson_prep $x $ds] $rcs
}

# The correlation of two columns by their kinds (the periods of x and y;
# yperiod "": the same).
proc ::CVDash::Stats::corr {xs ys xper yper {period 360.0} {yperiod ""}} {
    if {$yperiod eq ""} { set yperiod $period }
    lassign [pairs $xs $ys] xs ys
    if {[llength $xs] < 3} { return "" }
    if {$xper && $yper} { return [circ_circ $xs $ys $period $yperiod] }
    if {$xper} { return [circ_lin $xs $ys $period] }
    if {$yper} { return [circ_lin $ys $xs $yperiod] }
    pearson $xs $ys
}

#---------------------------------------------------------------------------
# Autocorrelation
#---------------------------------------------------------------------------

# The autocovariances of a series, lag by lag:
#   cov(t) = sum over i of d(i) d(i+t), divided by n − t,
# d being the deviations from the mean (a periodic series: of its unit
# vectors, the sums of both parts). They are computed as far as needed and
# kept by the caller (see tau and acf), so that a longer window or a longer
# plot costs only the lags not yet computed.
#
# Two ways, whichever costs less: direct sums, one lag at a time (VMD's
# vecdot is a Tcl procedure: about 60 ns per value and lag), or an FFT
# that gives every lag at once (a real FFT of the zero-padded series, its
# power spectrum, and a real FFT back: about 350 ns per point and level;
# the same sums to rounding). So the first lags are direct, and the long
# windows of slowly decorrelating series come from an FFT: 10,000 values,
# every lag to 3333, in about 80 ms instead of 2 s.
#
# With the compiled backend (native/, optional), every lag comes from its
# FFT at once: 10,000 values in under a millisecond.
namespace eval ::CVDash::Stats {
    variable twiddles           ;# FFT tables by length
    variable cost_direct 60.0   ;# ns per value and lag (and part)
    variable cost_fft 350.0     ;# ns per point and level (periodic: 1.4 times)
    variable native 0           ;# the compiled backend is used
    variable native_note "not loaded"
    variable native_version 1.0 ;# (the version of the package cvdash_native it knows)
}

# Whether the compiled backend is used and has a command (a library built
# from older sources may lack the newer ones).
proc ::CVDash::Stats::native_has {cmd} {
    variable native
    expr {$native && [llength [info commands ::cvdash_native::$cmd]]}
}

# The sum of the products of two lists: VMD's vecdot (a Tcl procedure), or
# the compiled backend's, 30 times faster and rounded the same way.
proc ::CVDash::Stats::_dot {a b} {
    variable native
    if {$native} { return [::cvdash_native::dot $a $b] }
    vecdot $a $b
}

# The compiled backend: native/cvdash_native-<os>-<machine>.<ext> when it
# was built by hand (see native/CMakeLists.txt), else the package
# cvdash_native installed with VMD's plugins (see the Makefile). Used when
# it loads, has exactly the version expected here and gives the sums of the
# Tcl code on a test series; CVDASH_NATIVE=0 turns it off.
# native_note: why it is not used ("" when it is).
proc ::CVDash::Stats::_load_native {} {
    variable native; variable native_note; variable native_version
    set native 0
    if {[info exists ::env(CVDASH_NATIVE)] && [string is false -strict $::env(CVDASH_NATIVE)]} {
        set native_note "turned off (CVDASH_NATIVE)"
        return 0
    }
    set plat [string map {" " ""} "$::tcl_platform(os)-$::tcl_platform(machine)"]
    if {![llength [info commands ::cvdash_native::acov]]} {
        set f [file join [file dirname $::CVDash::libdir] native cvdash_native-$plat[info sharedlibextension]]
        if {[file exists $f]} {
            set bad [catch {load $f Cvdash_native} err]
        } else {
            set bad [catch {package require -exact cvdash_native $native_version} err]
        }
        if {$bad} {
            if {[string match "can't find package*" $err]} {
                set others [lsearch -all -inline -not -exact [package versions cvdash_native] $native_version]
                set native_note [expr {[llength $others] ?
                    "version $native_version not installed (found: [join $others {, }])" : "not installed for $plat"}]
            } elseif {[string match "*Team ID*" $err]} {
                set native_note "refused by macOS: this VMD's code signature allows only its own libraries"
            } else {
                set native_note "not loadable: [string range [lindex [split $err \n] 0] 0 160]"
            }
            return 0
        }
    }
    set v [package provide cvdash_native]
    if {$v ne $native_version} {
        set native_note "of another version ($v, not $native_version)"
        return 0
    }
    foreach per {0 1} {
        set xs {}
        for {set i 0} {$i < 40} {incr i} { lappend xs [expr {($per ? 150.0 : 1.0) * sin(0.7 * $i) + 0.05 * $i}] }
        if {[catch {::cvdash_native::acov $xs 20 $per 360.0} a] || [llength $a] != 21} {
            set native_note "gives no result"
            return 0
        }
        set parts [_deviations $xs $per 360.0]
        set b [_acov_direct $parts 40 0 20 {}]
        foreach p $a q $b {
            if {abs($p - $q) > 1e-9 * abs([lindex $b 0])} { set native_note "gives other sums than the Tcl code"; return 0 }
        }
        set d [lindex $parts 0]
        if {[catch {::cvdash_native::dot $d $xs} p] || abs($p - [vecdot $d $xs]) > 1e-12 * abs([vecdot $d $xs])} {
            set native_note "gives other sums than the Tcl code"
            return 0
        }
    }
    # the running mean and the check of numbers, where the library has them
    set ys [lreplace $xs 7 9 "" "" ""]
    if {[llength [info commands ::cvdash_native::running_mean]] &&
        ([catch {::cvdash_native::running_mean $ys 5} a] || $a ne [running_mean $ys 5])} {
        set native_note "gives other running means than the Tcl code"
        return 0
    }
    if {[llength [info commands ::cvdash_native::plain]] &&
        ([catch {list [::cvdash_native::plain {1 -2.5 3e-4 .5}] [::cvdash_native::plain {1 nan}] [::cvdash_native::plain {1 {}} 1] [::cvdash_native::plain {010 1}]} a] || $a ne {1 0 1 0})} {
        set native_note "checks numbers otherwise than the Tcl code"
        return 0
    }
    set native_note ""
    set native 1
}

# The deviations from the mean of each part of a series: {xs} or the
# cosines and sines of a periodic series.
proc ::CVDash::Stats::_deviations {xs periodic period} {
    variable pi
    set n [llength $xs]
    if {$periodic} {
        set k [expr {2 * $pi / $period}]
        set parts [list [lmap x $xs {expr {cos($k * $x)}}] [lmap x $xs {expr {sin($k * $x)}}]]
    } else {
        set parts [list $xs]
    }
    lmap p $parts { vecsub $p [lrepeat $n [vecmean $p]] }
}

# The autocovariances at lags 0..maxlag (at least) of values without
# missing ones; have: those already computed, lags 0 to its length − 1.
# upto: the longest lag worth computing when an FFT is used (it costs the
# same for every lag up to it).
proc ::CVDash::Stats::_acov {xs maxlag periodic period {have {}} {upto ""}} {
    variable cost_direct; variable cost_fft; variable native
    set n [llength $xs]
    set maxlag [expr {min($maxlag, $n - 1)}]
    set t0 [llength $have]
    if {$t0 > $maxlag} { return $have }
    if {$native} {
        # (every lag up to upto: it costs next to nothing)
        return [::cvdash_native::acov $xs [expr {$upto eq "" ? $maxlag : max($maxlag, $upto)}] $periodic $period]
    }
    set parts [_deviations $xs $periodic $period]
    set up [expr {$upto eq "" ? $maxlag : min($n - 1, max($maxlag, $upto))}]
    set N 2
    while {$N < $n + $up} { set N [expr {2 * $N}] }
    set direct [expr {$cost_direct * [llength $parts] * ($maxlag + 1 - $t0) * $n}]
    set fft [expr {$cost_fft * $N * log($N) / log(2) * ($periodic ? 1.4 : 1.0)}]
    # (for tau, a batch of direct sums too short is followed by the FFT
    # anyway: direct only when it costs less than half)
    if {$fft < ($upto eq "" ? 1.0 : 2.0) * $direct} { return [_acov_fft $parts $n $N $up] }
    _acov_direct $parts $n $t0 $maxlag $have
}

# Direct sums, lags t0..maxlag, after those in have.
proc ::CVDash::Stats::_acov_direct {parts n t0 maxlag have} {
    set out $have
    for {set t $t0} {$t <= $maxlag} {incr t} {
        set c 0.0
        foreach d $parts { set c [expr {$c + [_dot [lrange $d 0 end-$t] [lrange $d $t end]]}] }
        lappend out [expr {$c / ($n - $t)}]
    }
    return $out
}

# By FFT, every lag 0..up: the series padded with zeros to N ≥ n + up
# points (a power of 2, so no sum wraps around).
proc ::CVDash::Stats::_acov_fft {parts n N up} {
    set m [expr {$N / 2}]
    set pad [lrepeat [expr {$N - $n}] 0.0]
    if {[llength $parts] == 2} {
        # both parts at once, as the real and imaginary parts of one
        # complex series z: the power of the two is (|Z(k)|² + |Z(N−k)|²)/2
        lassign $parts a b
        set zr [concat $a $pad]; set zi [concat $b $pad]
        _fft zr zi
        set P {}
        for {set k 0} {$k <= $m} {incr k} {
            set j [expr {($N - $k) % $N}]
            set ar [lindex $zr $k]; set ai [lindex $zi $k]; set br [lindex $zr $j]; set bi [lindex $zi $j]
            lappend P [expr {($ar * $ar + $ai * $ai + $br * $br + $bi * $bi) / 2.0}]
        }
    } else {
        lassign [_rfft [concat [lindex $parts 0] $pad]] xr xi
        set P [lmap a $xr b $xi {expr {$a * $a + $b * $b}}]
    }
    # back: the spectrum is real and even, so its transform is real (and
    # the forward transform is the inverse one, but for 1/N)
    lassign [_rfft [concat $P [lreverse [lrange $P 1 end-1]]]] r
    set out {}
    for {set t 0} {$t <= $up} {incr t} { lappend out [expr {[lindex $r $t] / $N / ($n - $t)}] }
    return $out
}

# cos and sin of −2πk/n for k < n/2, and the bit-reversed order of 0..n−1.
proc ::CVDash::Stats::_twiddles {n} {
    variable twiddles; variable pi
    if {![info exists twiddles($n)]} {
        set a [expr {-2.0 * $pi / $n}]
        set c {}; set s {}
        for {set k 0} {$k < $n / 2} {incr k} { lappend c [expr {cos($a * $k)}]; lappend s [expr {sin($a * $k)}] }
        set rev {0}
        for {set l 1} {$l < $n} {incr l $l} {
            set rev [concat [lmap r $rev {expr {2 * $r}}] [lmap r $rev {expr {2 * $r + 1}}]]
        }
        set twiddles($n) [list $c $s $rev]
    }
    return $twiddles($n)
}

# In-place complex FFT (radix 2, forward) of the caller's lists named rv
# and iv, of a power-of-2 length.
proc ::CVDash::Stats::_fft {rv iv} {
    upvar 1 $rv re $iv im
    set n [llength $re]
    if {$n < 2} return
    lassign [_twiddles $n] wc ws rev
    set re [lmap j $rev {lindex $re $j}]
    set im [lmap j $rev {lindex $im $j}]
    for {set i 0} {$i < $n} {incr i 2} {
        set j [expr {$i + 1}]
        set ur [lindex $re $i]; set ui [lindex $im $i]; set xr [lindex $re $j]; set xi [lindex $im $j]
        lset re $i [expr {$ur + $xr}]; lset im $i [expr {$ui + $xi}]
        lset re $j [expr {$ur - $xr}]; lset im $j [expr {$ui - $xi}]
    }
    for {set h 2} {$h < $n} {incr h $h} {
        set len [expr {2 * $h}]
        set st [expr {$n / $len}]
        for {set k 0} {$k < $h} {incr k} {
            set wr [lindex $wc [expr {$k * $st}]]; set wi [lindex $ws [expr {$k * $st}]]
            for {set i $k} {$i < $n} {incr i $len} {
                set j [expr {$i + $h}]
                set xr [lindex $re $j]; set xi [lindex $im $j]
                set tr [expr {$wr * $xr - $wi * $xi}]; set ti [expr {$wr * $xi + $wi * $xr}]
                set ur [lindex $re $i]; set ui [lindex $im $i]
                lset re $i [expr {$ur + $tr}]; lset im $i [expr {$ui + $ti}]
                lset re $j [expr {$ur - $tr}]; lset im $j [expr {$ui - $ti}]
            }
        }
    }
}

# The transform X(k), k = 0..N/2, of N real values (N a power of 2 ≥ 4):
# one complex FFT of length N/2, of the even values as the real parts and
# the odd ones as the imaginary parts, then separated. Returns {re im}.
proc ::CVDash::Stats::_rfft {xs} {
    set N [llength $xs]
    set m [expr {$N / 2}]
    set zr [lmap {a b} $xs {set a}]; set zi [lmap {a b} $xs {set b}]
    _fft zr zi
    lassign [_twiddles $N] wc ws
    set Xr {}; set Xi {}
    for {set k 0} {$k <= $m} {incr k} {
        set k1 [expr {$k % $m}]; set k2 [expr {($m - $k) % $m}]
        set ar [lindex $zr $k1]; set ai [lindex $zi $k1]; set br [lindex $zr $k2]; set bi [lindex $zi $k2]
        # the transforms of the even values, (Z(k) + Z*(m−k))/2, and of the
        # odd ones, (Z(k) − Z*(m−k))/2i
        set er [expr {($ar + $br) / 2.0}]; set ei [expr {($ai - $bi) / 2.0}]
        set qr [expr {($ai + $bi) / 2.0}]; set qi [expr {($br - $ar) / 2.0}]
        if {$k < $m} { set c [lindex $wc $k]; set s [lindex $ws $k] } else { set c -1.0; set s 0.0 }
        lappend Xr [expr {$er + $c * $qr - $s * $qi}]
        lappend Xi [expr {$ei + $c * $qi + $s * $qr}]
    }
    list $Xr $Xi
}

# Normalised autocorrelation of xs at lags 0..maxlag (a periodic series:
# of its unit vectors). covvar: the name of the caller's variable that
# keeps the autocovariances of this series (see _acov), or "".
proc ::CVDash::Stats::acf {xs maxlag {periodic 0} {period 360.0} {covvar ""}} {
    if {$covvar ne ""} { upvar 1 $covvar cov }
    if {![info exists cov]} { set cov {} }
    # (missing values left out: the frames around them are joined)
    set xs [present $xs]
    set n [llength $xs]
    if {$n < 2} { return [list 1.0] }
    set maxlag [expr {min($maxlag, $n - 1)}]
    if {[llength $cov] <= $maxlag} { set cov [_acov $xs $maxlag $periodic $period $cov] }
    set c0 [lindex $cov 0]
    if {$c0 <= 0} { return [lrepeat [expr {$maxlag + 1}] 0.0] }
    lmap c [lrange $cov 0 $maxlag] {expr {$c / $c0}}
}

# Integrated autocorrelation time tau (in analysed frames), with Sokal's
# window (the sum stops at the first lag W ≥ 5 tau), and the statistical
# inefficiency g = 1 + 2 tau. Returns {tau g}; lags are computed in
# growing batches, so a series that decorrelates fast costs little.
# covvar: as for acf.
proc ::CVDash::Stats::tau {xs {periodic 0} {period 360.0} {covvar ""}} {
    if {$covvar ne ""} { upvar 1 $covvar cov }
    if {![info exists cov]} { set cov {} }
    set xs [present $xs]
    set n [llength $xs]
    if {$n < 8} { return {0.0 1.0} }
    set lim [expr {max(4, min(5000, $n / 3))}]
    # (16 lags: the window of most series of forces and energies)
    set L [expr {min($lim, 16)}]
    while 1 {
        if {[llength $cov] <= $L} { set cov [_acov $xs $L $periodic $period $cov $lim] }
        set c0 [lindex $cov 0]
        if {$c0 <= 0} { return {0.0 1.0} }
        # (an FFT gives more lags than asked for)
        set L [expr {min($lim, [llength $cov] - 1)}]
        set t 0.0
        for {set w 1} {$w <= $L} {incr w} {
            set t [expr {$t + [lindex $cov $w] / $c0}]
            if {$w >= 5 * max(0.5, $t + 0.5)} {
                set tau [expr {max(0.0, $t)}]
                return [list $tau [expr {1 + 2 * $tau}]]
            }
        }
        if {$L >= $lim} {
            set tau [expr {max(0.0, $t)}]
            return [list $tau [expr {1 + 2 * $tau}]]
        }
        # the next batch: as long as the window that an exponential decay
        # through the last lag would need, with a margin (or 4 times longer):
        # no direct sums computed only to be computed again by FFT, and no
        # more lags than needed (only the cost depends on it)
        set next [expr {$L * 4}]
        set rho [expr {[lindex $cov $L] / $c0}]
        if {$rho > 0.0 && $rho < 1.0} { set next [expr {max($L + 8, int(6.0 * -$L / log($rho)) + 10)}] }
        set L [expr {min($lim, $next)}]
    }
}

# Statistics (of describe) with the autocorrelation time {tau g}: tau, g,
# the effective number of samples n/g and the standard error of the mean.
proc ::CVDash::Stats::with_tau {st tg} {
    lassign $tg t g
    set n [dict get $st n]
    if {$n == 0} { return $st }
    dict set st tau $t
    dict set st g $g
    dict set st neff [expr {$n / $g}]
    if {![dict get $st periodic] && $n > 1} { dict set st sem [expr {[dict get $st sd] * sqrt($g / $n)}] }
    return $st
}

# Running mean over w samples (centred), of the values present; "" where
# a value is missing.
proc ::CVDash::Stats::running_mean {ys w} {
    variable native
    set n [llength $ys]
    if {$w < 2 || $n < 3} { return $ys }
    if {$native && [native_has running_mean]} { return [::cvdash_native::running_mean $ys $w] }
    set h [expr {$w / 2}]
    set pre [list 0.0]; set cnt [list 0]
    set sum 0.0; set k 0
    foreach y $ys {
        if {$y ne ""} { set sum [expr {$sum + $y}]; incr k }
        lappend pre $sum; lappend cnt $k
    }
    # the sums and counts of the windows [i - h, i + h] (clipped at the
    # ends) as differences of the prefix lists, by VMD's vecsub
    set nu [expr {max(0, $n - $h)}]
    set upper [concat [lrange $pre [expr {$h + 1}] [expr {$h + $nu}]] [lrepeat [expr {$n - $nu}] [lindex $pre end]]]
    set lower [concat [lrepeat [expr {$n - $nu}] [lindex $pre 0]] [lrange $pre 0 [expr {$nu - 1}]]]
    set cu [concat [lrange $cnt [expr {$h + 1}] [expr {$h + $nu}]] [lrepeat [expr {$n - $nu}] [lindex $cnt end]]]
    set cl [concat [lrepeat [expr {$n - $nu}] [lindex $cnt 0]] [lrange $cnt 0 [expr {$nu - 1}]]]
    lmap y $ys s [vecsub $upper $lower] m [vecsub $cu $cl] { expr {$y eq "" ? "" : $s / $m} }
}

::CVDash::Stats::_load_native
