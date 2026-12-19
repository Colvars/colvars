# Text mode: the faster paths give what the plain ones gave. The
# autocorrelation by FFT and by direct sums, τ against the former
# implementation, the sums shared by the table, the plot and export,
# export in steps (cancelled, or stopped by a change), the colvars.traj
# writer, and the 3D arrows (drawn, deleted, nothing left behind).
#   cd vmd/cv_dashboard; vmd -dispdev text -e tests/test_fast.tcl < /dev/null | grep -E "FAIL|RESULT"
source [file join [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}] tests common.tcl]

# The former implementation (direct sums, batches computed afresh).
proc old_acf {xs maxlag {periodic 0} {period 360.0}} {
    set xs [::CVDash::Stats::present $xs]
    if {[llength $xs] < 2} { return [list 1.0] }
    if {$periodic} {
        set k [expr {2 * acos(-1) / $period}]
        set parts [list [lmap x $xs {expr {cos($k * $x)}}] [lmap x $xs {expr {sin($k * $x)}}]]
    } else {
        set parts [list $xs]
    }
    set n [llength $xs]
    set maxlag [expr {min($maxlag, $n - 1)}]
    set num [lrepeat [expr {$maxlag + 1}] 0.0]
    foreach p $parts {
        set m [vecmean $p]
        set d [vecsub $p [lrepeat $n $m]]
        for {set t 0} {$t <= $maxlag} {incr t} {
            set c [vecdot [lrange $d 0 end-$t] [lrange $d $t end]]
            lset num $t [expr {[lindex $num $t] + $c / ($n - $t)}]
        }
    }
    set c0 [lindex $num 0]
    if {$c0 <= 0} { return [lrepeat [expr {$maxlag + 1}] 0.0] }
    lmap c $num {expr {$c / $c0}}
}
proc old_tau {xs {periodic 0} {period 360.0}} {
    set xs [::CVDash::Stats::present $xs]
    set n [llength $xs]
    if {$n < 8} { return {0.0 1.0} }
    set lim [expr {max(4, min(5000, $n / 3))}]
    set L [expr {min($lim, 64)}]
    while 1 {
        set a [old_acf $xs $L $periodic $period]
        if {[lindex $a 0] == 0} { return {0.0 1.0} }
        set t 0.0
        for {set w 1} {$w <= $L} {incr w} {
            set t [expr {$t + [lindex $a $w]}]
            if {$w >= 5 * max(0.5, $t + 0.5)} {
                set tau [expr {max(0.0, $t)}]
                return [list $tau [expr {1 + 2 * $tau}]]
            }
        }
        if {$L >= $lim} {
            set tau [expr {max(0.0, $t)}]
            return [list $tau [expr {1 + 2 * $tau}]]
        }
        set L [expr {min($lim, $L * 4)}]
    }
}
proc ar1 {n phi {scale 1.0}} {
    set y 0.0; set out {}
    for {set i 0} {$i < $n} {incr i} { set y [expr {$phi * $y + (rand() - 0.5)}]; lappend out [expr {$scale * $y}] }
    return $out
}
proc maxrel {as bs} {
    set s [expr {max(1e-300, abs([lindex $bs 0]))}]
    set m 0.0
    foreach a $as b $bs { set m [expr {max($m, abs($a - $b) / $s)}] }
    return $m
}
# (the direct sums alone)
proc direct_acov {xs maxlag per {have {}}} {
    set n [llength $xs]
    ::CVDash::Stats::_acov_direct [::CVDash::Stats::_deviations $xs $per 360.0] $n [llength $have] [expr {min($maxlag, $n - 1)}] $have
}
set native $::CVDash::Stats::native
puts "   (compiled backend: [expr {$native ? "used" : "not used, $::CVDash::Stats::native_note"}])"

#--- the FFT gives the direct sums
expr {srand(11)}
foreach {label xs per} [list "a series" [ar1 3001 0.9] 0 "a periodic series" [ar1 2000 0.97 400.0] 1 \
                             "a short series" [ar1 9 0.5] 0 "two values" {1.0 2.0} 0] {
    set n [llength $xs]
    set parts [::CVDash::Stats::_deviations $xs $per 360.0]
    set up [expr {$n - 1}]
    set N 2; while {$N < $n + $up} { set N [expr {2 * $N}] }
    set f [::CVDash::Stats::_acov_fft $parts $n $N $up]
    set d [direct_acov $xs $up $per]
    check "FFT = direct sums, every lag: $label (n $n; max rel. diff. [format %.1e [maxrel $f $d]])" \
        {[llength $f] == $n && [maxrel $f $d] < 1e-9}
}
if {$native} {
    foreach {label xs per} [list "a series" [ar1 3001 0.9] 0 "a periodic series" [ar1 2000 0.97 400.0] 1 "two values" {1.0 2.0} 0] {
        set n [llength $xs]
        set a [::cvdash_native::acov $xs [expr {$n - 1}] $per 360.0]
        set d [direct_acov $xs [expr {$n - 1}] $per]
        check "compiled backend = direct sums, every lag: $label (max rel. diff. [format %.1e [maxrel $a $d]])" {[llength $a] == $n && [maxrel $a $d] < 1e-9}
    }
    check "   bad input refused" {[err {::cvdash_native::acov {1 x} 1}] ne "" && [err {::cvdash_native::acov {1 2} 1 1 0}] ne "" && [::cvdash_native::acov {} 3] eq ""}
    check "   reported by cvdash info" {[dict get [cvdash info] native] == 1}
} else {
    check "without the compiled backend: said why ([dict get [cvdash info] native_note])" {[dict get [cvdash info] native] == 0 && [dict get [cvdash info] native_note] ne ""}
}
set xs [ar1 500 0.8]
set a [direct_acov $xs 30 0]
check "direct sums continued from those kept = computed at once" {[direct_acov $xs 80 0 $a] eq [direct_acov $xs 80 0]}

#--- τ and the autocorrelation: as before
foreach {label xs per} [list "fast decorrelation (AR 0.8)" [ar1 20000 0.8] 0 \
                             "slow decorrelation (AR 0.99)" [ar1 6000 0.99] 0 \
                             "a periodic random walk" [ar1 3000 0.995 300.0] 1 \
                             "with missing values" [lreplace [ar1 2000 0.95] 100 120 {*}[lrepeat 21 ""]] 0] {
    set t0 [clock microseconds]
    set old [old_tau $xs $per 360.0]
    set t1 [clock microseconds]
    set cov {}
    set new [::CVDash::Stats::tau $xs $per 360.0 cov]
    set t2 [clock microseconds]
    check [format "τ as before: %s (τ %.2f; %.0f → %.0f ms)" $label [lindex $new 0] [expr {($t1 - $t0) / 1000.0}] [expr {($t2 - $t1) / 1000.0}]] \
        {[near [lindex $new 0] [lindex $old 0] 1e-9] && [near [lindex $new 1] [lindex $old 1] 1e-9]}
    set L [expr {min(200, [llength [::CVDash::Stats::present $xs]] - 1)}]
    check "   the autocorrelation from the sums kept = computed afresh" \
        {[maxrel [::CVDash::Stats::acf $xs $L $per 360.0 cov] [old_acf $xs $L $per 360.0]] < 1e-9}
}
set xs [ar1 6000 0.99]
set cov {}
::CVDash::Stats::tau $xs 0 360.0 cov
check "a slowly decorrelating series takes every lag at once, by FFT" {[llength $cov] == 6000 / 3 + 1}
set xs [ar1 6000 0.2]
set cov {}
::CVDash::Stats::tau $xs 0 360.0 cov
check "a fast one only its first lags, directly (compiled: all at once)" {[llength $cov] == ($native ? 6000 / 3 + 1 : 17)}
check "a constant series: τ 0" {[::CVDash::Stats::tau [lrepeat 100 3.0]] eq {0.0 1.0}}

#--- the running mean, the keywords of a block, the dot product: as before
proc old_running_mean {ys w} {
    set n [llength $ys]
    if {$w < 2 || $n < 3} { return $ys }
    set h [expr {$w / 2}]
    set pre [list 0.0]; set cnt [list 0]
    set sum 0.0; set k 0
    foreach y $ys {
        if {$y ne ""} { set sum [expr {$sum + $y}]; incr k }
        lappend pre $sum; lappend cnt $k
    }
    set out {}
    for {set i 0} {$i < $n} {incr i} {
        if {[lindex $ys $i] eq ""} { lappend out ""; continue }
        set a [expr {max(0, $i - $h)}]; set b [expr {min($n - 1, $i + $h)}]
        set m [expr {[lindex $cnt [expr {$b + 1}]] - [lindex $cnt $a]}]
        lappend out [expr {([lindex $pre [expr {$b + 1}]] - [lindex $pre $a]) / $m}]
    }
    return $out
}
set ys [lreplace [ar1 3000 0.9] 500 540 {*}[lrepeat 41 ""]]
set same 1
foreach w {2 3 5 51 998 999 5000} {
    set a [::CVDash::Stats::running_mean $ys $w]; set b [old_running_mean $ys $w]
    foreach p $a q $b { if {($p eq "") != ($q eq "") || ($p ne "" && $p != $q)} { set same 0; break } }
}
check "running mean: the same values (gaps, windows of 2 to 5000)" {$same && [::CVDash::Stats::running_mean {1 2} 5] eq {1 2}}
proc old_level1 {btext} {
    set depth 0
    set out {}
    foreach line [split $btext \n] {
        set seg ""
        foreach ch [split [::CVDash::Config::_code $line] ""] {
            if {$ch eq "\{"} {
                incr depth
                if {$depth == 1} { set seg ""; continue }
            } elseif {$ch eq "\}"} {
                incr depth -1
            }
            if {$depth == 1 && $ch ne "\}"} { append seg $ch }
        }
        lappend out $seg
    }
    return $out
}
set same 1
foreach t [list $::cfg "colvar \{ name x distance \{ group1 \{ atomNumbers 1 \} group2 \{ atomNumbers 2 \} \} lowerBoundary 0 \}" \
               "harmonic \{\n name h # a \{ comment \}\n centers \{1 2\}\n\}" "\}\} stray \{ \{" ""] {
    if {[old_level1 $t] ne [::CVDash::Config::_level1 $t]} { set same 0 }
}
check "the first-level keywords of a block: as before" {$same}
if {$native} {
    set a [ar1 5000 0.5]; set b [ar1 5000 0.7]
    check "compiled dot product = vecdot, exactly" {[::cvdash_native::dot $a $b] == [vecdot $a $b] && [::CVDash::Stats::_dot $a $b] == [vecdot $a $b]}
}

#--- the correlation matrix: as corr gives each pair
set cols {}
lappend cols [list [ar1 2000 0.9] 0 360.0] [list [ar1 2000 0.95 300.0] 1 360.0] [list [ar1 2000 0.8] 0 360.0]
lappend cols [list [ar1 2000 0.97 150.0] 1 180.0] [list [lrepeat 2000 1.5] 0 360.0]
lappend cols [list [lreplace [ar1 2000 0.9] 10 12 "" "" ""] 0 360.0] [list [lreplace [ar1 2000 0.9 200.0] 50 50 ""] 1 360.0]
set R [::CVDash::Stats::corr_matrix $cols]
set same 1; set kinds {}
for {set i 0} {$i < [llength $cols]} {incr i} {
    for {set j 0} {$j < [llength $cols]} {incr j} {
        if {$i == $j} { set want 1.0 } else {
            lassign [lindex $cols $i] xs xp xper; lassign [lindex $cols $j] ys yp yper
            set want [::CVDash::Stats::corr $xs $ys $xp $yp $xper $yper]
        }
        if {[lindex $R $i $j] ne $want} { set same 0; puts "   differs at $i $j: [lindex $R $i $j] / $want" }
    }
}
check "correlation matrix: every pair as corr gives it (linear, two periods, constant, gaps)" {$same && [lindex $R 0 4] eq "" && [lindex $R 1 3] ne ""}

#--- the running mean and the check of numbers of the compiled backend
if {$native} {
    set ys [lreplace [ar1 3000 0.9] 500 540 {*}[lrepeat 41 ""]]
    set same 1
    foreach w {2 3 51 999 5000} {
        set a [::cvdash_native::running_mean $ys $w]
        set ::CVDash::Stats::native 0
        set b [::CVDash::Stats::running_mean $ys $w]
        set ::CVDash::Stats::native 1
        if {$a ne $b} { set same 0 }
    }
    check "compiled running mean = the Tcl one, exactly" {$same}
    set ok 1
    foreach {v want} {1 1 -2.5 1 +3.25e-4 1 .5 1 1. 1 0 1 0.0 1 1e299 1 -9.9e299 1 1e300 0 1e400 0 nan 0 -inf 0 Inf 0
                      0x10 0 010 0 007.5 1 { 1.0} 0 1e 0 e5 0 - 0 . 0 1.2.3 0 1,0 0 {} 0 true 0} {
        set p [::cvdash_native::plain [list $v]]
        if {$p != $want} { set ok 0; puts "   plain \"$v\": $p" }
        # never accepted when the Tcl check refuses it
        if {$p && !([string is double -strict $v] && [::CVDash::_finite $v])} { set ok 0; puts "   plain accepts \"$v\"" }
    }
    check "compiled check of numbers: only plain finite numbers (the rest checked one by one)" {$ok && [::cvdash_native::plain {1 {} 2} 1] && ![::cvdash_native::plain {1 {} 2}]}
}
check "session: numbers and missing values accepted, others refused" \
    {[::CVDash::Session::_nums {1.5 {} -2e-3} 3] && ![::CVDash::Session::_nums {1.5 nan} 2] && ![::CVDash::Session::_nums {1 x} 2] && ![::CVDash::Session::_nums {1 {[exit]}} 2] && ![::CVDash::Session::_nums {1 2} 3]}

#--- colvars.traj: read column by column, the same errors
proc tfile {name text} { set f [file join $::out $name]; set fh [open $f w]; puts -nonewline $fh $text; close $fh; return $f }
set f [tfile t1.colvars.traj "# step a b\n 0 1.0 2.0\n 1 nan 3.0\n 2 4.0 inf\n"]
set r [::CVDash::Traj::read [list $f]]
check "colvars.traj: nan and inf read as missing values" {[dict get $r data a] eq {1.0 {} 4.0} && [dict get $r data b] eq {2.0 3.0 {}}}
set f [tfile t2.colvars.traj "# step a v\n 0 1.0 ( 1 , 2 )\n 1 2.0 ( 3 , 4 )\n"]
set r [::CVDash::Traj::read [list $f]]
check "   vectors" {[dict get $r names] eq [list a {v[1]} {v[2]}] && [dict get $r data {v[2]}] eq {2 4}}
set f [tfile t3.colvars.traj "# step a b\n 0 1 2\n 1 1 2\n 2 1 e5\n 3 1\n 4 1e 2\n"]
check "   the first error is the one of the first line" {[string match "data line 3, column b:*" [err {::CVDash::Traj::read [list $f]}]]}
set f [tfile t4.colvars.traj "# step a b\n 0 1 2\n 1 1\n 2 e5 2\n"]
check "   ... a line too short included" {[string match "data line 2 has 1 values*" [err {::CVDash::Traj::read [list $f]}]]}
set f [tfile t5.colvars.traj "# step a b\n 0 1 2\n 1 e5 e6\n"]
check "   ... of two columns, the first" {[string match "data line 2, column a:*" [err {::CVDash::Traj::read [list $f]}]]}

#--- the sums shared by the statistics, the plot and export
set m [load_system 49]
cvdash attach $m
cvdash config $::cfg -quiet 1
cvdash -quiet 1
set k0 [array names ::CVDash::Core::info_cache stats,acov,*]
# the backend's version: the same in the four files that state it
proc version_in {f re} { set h [open [file join $::CVDash::libdir .. $f]]; set t [read $h]; close $h; regexp -line $re $t -> v; set v }
set nv $::CVDash::Stats::native_version
check "compiled backend: one version ($nv)" {[version_in native/cvdash_native.cpp {^#define CVDASH_NATIVE_VERSION "(.*)"}] eq $nv
    && [version_in native/pkgIndex.tcl {ifneeded cvdash_native (\S+)}] eq $nv && [version_in Makefile {^NATIVEVERSION = (\S+)}] eq $nv}
set t [::CVDash::Core::tau d1]
set keys [array names ::CVDash::Core::info_cache stats,acov,*]
check "Core::tau keeps the sums of the column" {[llength $keys] == [llength $k0] + 1}
check "   the statistics use them (the same τ)" {[dict get [::CVDash::Core::stats d1] tau] == [lindex $t 0]}
check "   the whole range, however given, is one entry" {[::CVDash::Core::tau d1 0 49] eq $t && [llength [array names ::CVDash::Core::info_cache stats,acov,*]] == [llength $keys]}
#--- the statistics of the table: the mean and SD of the full ones, kept
#--- when only the configuration changes
set ok 1
foreach id [::CVDash::Core::columns] {
    set v [lsearch -all -inline -not -exact [::CVDash::Core::values $id] ""]
    set p [dict get [::CVDash::Core::meta $id] periodic]
    set full [::CVDash::Stats::describe $v $p 360.0 0]
    dict for {k x} [::CVDash::Stats::mean_sd $v $p 360.0] { if {$x ne [dict get $full $k]} { set ok 0 } }
    ::CVDash::Core::stats $id 0
}
check "mean and SD alone are those of the full statistics" {$ok}
set keys [lsort [array names ::CVDash::Core::info_cache stats,*]]
cvdash config "colvar \{\n    name extra\n    distance \{\n        group1 \{ atomNumbers 5 \}\n        group2 \{ atomNumbers 100 \}\n    \}\n\}" -quiet 1
check "a change of the configuration keeps the statistics" {[llength $keys] > 0 && [lsort [array names ::CVDash::Core::info_cache stats,*]] eq $keys}
cvdash delete extra
foreach scale {1 10} {
    set fh [open [file join $::out same.colvars.traj] w]; puts $fh "# step x"
    for {set i 0} {$i <= 50} {incr i} { puts $fh "$i [expr {$scale * $i}]" }
    close $fh
    set tag [cvdash traj load [file join $::out same.colvars.traj]]
    lappend means [dict get [::CVDash::Core::stats traj:$tag:x] mean]
    cvdash traj remove $tag
}
check "another file imported under the same name: its own statistics" {[near [lindex $means 1] [expr {10 * [lindex $means 0]}]]}
cvdash -quiet 1
check "new series: the statistics are forgotten" {![llength [array names ::CVDash::Core::info_cache stats,*,0,d1]]}
#--- the values of a frame, from the series or from the module
set ok 1
foreach f {0 7 31} {
    animate goto $f
    set s [::CVDash::Core::now 1]; set l [::CVDash::Core::now]
    if {[llength [dict get $s forces]] != 2 || [llength [dict get $l forces]] != 3 || [dict get $s frame] != $f} { set ok 0 }
    foreach k {colvars biases} {
        if {[dict keys [dict get $s $k]] ne [dict keys [dict get $l $k]]} { set ok 0 }
        dict for {c v} [dict get $s $k] { foreach x $v y [dict get $l $k $c] { if {![near $x $y]} { set ok 0 } } }
    }
    if {![near [dict get $s energy] [dict get $l energy]] || ![near [lindex [dict get $s forces] 1] [lindex [dict get $l forces] 1] 1e-4]} { set ok 0 }
}
check "values at a frame: the series give those of the module" {$ok}
# (the module makes its command again at "cv molid": counted at this frame only)
proc count_updates {script} {
    rename ::cv ::_cv_real
    set ::nup 0
    proc ::cv {args} { if {[lindex $args 0] eq "update"} { incr ::nup }; uplevel 1 [list ::_cv_real {*}$args] }
    try { uplevel 1 $script } finally { rename ::cv {}; rename ::_cv_real ::cv }
    return $::nup
}
check "   without an update of the module" {[count_updates { foreach f {3 4 5 6} { animate goto $f; ::CVDash::Core::now 1 } }] == 0}
animate goto 8
::CVDash::Core::sync_frame
set n [count_updates { set fb [::CVDash::Viz::bias_forces [::CVDash::Core::biases]] }]
check "forces of two biases: three updates ($n)" {$n == 3}
set tot [cv getatomappliedforces]
set ok [expr {[llength $tot] > 0}]
foreach u [lindex [dict get $fb h1] 1] v [lindex [dict get $fb harmonicwalls1] 1] t $tot {
    if {[veclength [vecsub [vecadd $u $v] $t]] > 1e-6 * (1 + [veclength $t])} { set ok 0 }
}
check "   their sum is the module's forces, put back" {$ok}
proc largest {vecs} { tcl::mathfunc::max {*}[lmap v $vecs {veclength $v}] }
set one [largest [lindex [dict get $fb h1] 1]]
cvdash delete harmonicwalls1
::CVDash::Core::sync_frame
set n [count_updates { set fb [::CVDash::Viz::bias_forces h1] }]
check "   the only bias: the same forces without an update" {$n == 0 && $one > 0 && [near $one [largest [lindex [dict get $fb h1] 1]]]}
check "values at a frame: not from the series of another configuration" {[::CVDash::Core::_now_series] eq ""}
cvdash reset
cvdash config $::cfg -quiet 1
cvdash -quiet 1
check "   from new ones" {[::CVDash::Core::_now_series] ne ""}
set nf [molinfo $m get numframes]
mol addfile $::dcd first 0 last 0 waitfor all molid $m
animate goto 3
check "   not when the trajectory has another length" {[::CVDash::Core::_now_series] eq ""}
animate delete beg $nf end $nf $m
cvdash -first 0 -last -1 -step 10 -quiet 1
animate goto 15
check "   nor at a frame that was not computed" {[::CVDash::Core::_now_series] eq "" && [dict get [::CVDash::Core::now 1] frame] == 15}
animate goto 20
check "   only at those computed" {[dict get [::CVDash::Core::_now_series] frame] == 20}
cvdash -quiet 1
#--- the parsing of a colvar, in one pass
set txt "colvar \{\n name a # \{\n width 0.5\n lowerBoundary 1 # c\n upperBoundary 9\n distance\n \{\n group1 \{ atomNumbers \{\n 1 2 3\n 4 5 6\n \} \}\n group2 \{ atomNumbers 7 \}\n \}\n  angle \{\n group1 \{ atomNumbers 1 \} \}\n\}"
check "keywords and components of a colvar" {[::CVDash::Config::block_values $txt {lowerBoundary upperBoundary period}] eq {1 9 {}} && [::CVDash::Config::components $txt] eq {distance angle}}
set a [::CVDash::Core::acf d1 10]
check "   the autocorrelation of the column (as before)" {[llength $a] == 11 && [lindex $a 0] == 1.0 && [maxrel $a [old_acf [lindex [cvdash series d1] 1] 10]] < 1e-9}
set a5 [::CVDash::Core::acf phi 10 5 30]
check "   a range of frames has its own (periodic: as before)" {[maxrel $a5 [old_acf [lrange [lindex [cvdash series phi] 1] 5 30] 10 1 360.0]] < 1e-9}
cvdash -quiet 1
check "   new series drop them" {[llength [array names ::CVDash::Core::info_cache stats,acov,*]] == 0}

#--- the colvars.traj writer: the module's output
set f [file join $::out fast.colvars.traj]
::CVDash::Traj::write_module $f [::CVDash::Core::frames]
set want [cv printframelabels]
foreach fr [::CVDash::Core::frames] { cv frame $fr; cv update; append want [cv printframe] }
::CVDash::Core::sync_frame
set fh [open $f]; set got [read $fh]; close $fh
check "colvars.traj: what the module prints" {$got eq $want}

#--- export in steps
set dir1 [file join $::out fast_all]; set dir2 [file join $::out fast_steps]
file delete -force $dir1 $dir2
set files1 [cvdash export $dir1 -prefix e]
array unset ::CVDash::Core::info_cache stats,*
set j [::CVDash::Export::start [::CVDash::Export::plan $dir2 e]]
set steps 0; set fracs {}
while {![::CVDash::Export::done $j]} { set j [::CVDash::Export::advance $j 0]; incr steps; lappend fracs [::CVDash::Export::fraction $j] }
set files2 [dict get $j out]
check "export in steps: the same files ([llength $files2], $steps steps)" \
    {[lmap f $files1 {file tail $f}] eq [lmap f $files2 {file tail $f}] && $steps > [llength $files2]}
set same 1
foreach a $files1 b $files2 {
    if {[string match *metadata* $a]} continue
    set h [open $a]; set x [read $h]; close $h
    set h [open $b]; set y [read $h]; close $h
    if {$x ne $y} { set same 0; puts "   differs: [file tail $a]" }
}
check "   with the same contents" {$same}
check "   progress goes up to 1" {[lsort -real $fracs] eq $fracs && [lindex $fracs end] == 1.0}
animate goto 7
set dir3 [file join $::out fast_cancel]
file delete -force $dir3
set j [::CVDash::Export::start [::CVDash::Export::plan $dir3 c traj]]
set j [::CVDash::Export::advance $j 0]
set j [::CVDash::Export::advance $j 0]
check "   a colvars.traj being written" {[::CVDash::Export::current $j] eq "traj" && [llength [glob -nocomplain -dir $dir3 *.tmp*]] == 1}
check "   ... VMD's frame back in the module between steps" {[cv frame] == 7}
set out [::CVDash::Export::abort $j]
check "   cancelled: nothing left of it" {$out eq "" && [llength [glob -nocomplain -dir $dir3 *]] == 0 && [cv frame] == 7}
set j [::CVDash::Export::start [::CVDash::Export::plan $dir3 c {config traj}]]
set j [::CVDash::Export::advance $j 0]
set j [::CVDash::Export::advance $j 0]
cvdash config "colvar \{\n    name dd\n    distance \{\n        group1 \{ atomNumbers 5 \}\n        group2 \{ atomNumbers 300 \}\n    \}\n\}"
set e [err {set j [::CVDash::Export::advance $j 0]}]
check "   a change of the configuration stops it" {[string match "*configuration changed*" $e]}
check "   ... the files complete stay, the half-written one goes" \
    {[lmap f [glob -nocomplain -dir $dir3 *] {file tail $f}] eq {c.colvars} && [::CVDash::Export::abort $j] eq [list [file join $dir3 c.colvars]]}
cvdash delete dd
cvdash -quiet 1
set ::CVDash::Core::frozen "a movie is being made"
check "   none while a movie is made" {[string match "*movie*" [err {::CVDash::Export::start [::CVDash::Export::plan $dir3 c config]}]]}
set ::CVDash::Core::frozen ""

#--- the 3D arrows: as the former code drew them
proc ::CVDash::Viz::_arrows_old {m ids vecs colorid {width 1.0} {kind grad}} {
    variable O; variable gids; variable last_scale
    set max2 0.0
    foreach a $ids v $vecs {
        if {[info exists V($a)]} { set V($a) [vecadd $V($a) $v] } else { set V($a) $v }
    }
    foreach a [array names V] { set max2 [expr {max($max2, [veclength2 $V($a)])}] }
    if {$max2 < 1e-24} return
    if {$O(grad_mode) eq "scale"} {
        set fact [expr {$kind eq "grad" ? $O(grad_scale) * $width : $O(grad_scale)}]
    } else {
        set fact [expr {$O(grad_norm) / sqrt($max2)}]
    }
    set s [atomselect $m "index [lsort -integer -unique [array names V]]"]
    set xyz [$s get {x y z}]; set order [$s list]; $s delete
    lappend gids [list $m [graphics $m color $colorid]]
    lappend gids [list $m [graphics $m material $O(material)]]
    set r $O(arrow_radius)
    foreach start $xyz a $order {
        set v [vecscale $fact $V($a)]
        set L [veclength $v]
        if {$L < 0.01} continue
        set end [vecadd $start $v]
        if {$L > 6.0 * $r} {
            set mid [vecadd $start [vecscale [expr {($L - 3.0 * $r) / $L}] $v]]
        } else {
            set mid [vecadd $start [vecscale 0.5 $v]]
        }
        lappend gids [list $m [graphics $m cylinder $start $mid radius $r resolution 12 filled yes]]
        lappend gids [list $m [graphics $m cone $mid $end radius [expr {2.0 * $r}] resolution 12]]
    }
}
set same 1
foreach c {d1 ang dv} {
    lassign [::CVDash::Viz::gradient $c] ids vecs
    foreach p {_arrows_old _arrows} {
        ::CVDash::Viz::clear_graphics
        ::CVDash::Viz::$p $m $ids $vecs 1
        set got($p) [lmap g $::CVDash::Viz::gids {graphics $m info [lindex $g 1]}]
    }
    if {$got(_arrows_old) ne $got(_arrows) || [llength $got(_arrows)] < 3} { set same 0 }
}
::CVDash::Viz::clear_graphics
check "3D arrows: the same cylinders and cones as the former code" {$same}

#--- the 3D arrows: nothing left behind
proc items {m} { llength [graphics $m list] }
set base [items $m]
cvdash view targets {d1 ang dv} {h1}
cvdash view grads on
cvdash view forces on
set ok [expr {[items $m] > $base}]
foreach f {3 9 14 20 26} {
    animate goto $f
    ::CVDash::Viz::redraw
    if {[items $m] != $base + [llength $::CVDash::Viz::gids]} { set ok 0 }
}
check "3D: redrawn frames leave no items behind (each of ours known, colours and materials too)" {$ok}
cvdash view clear
check "   clear removes them all" {[items $m] == $base}

done
quit
