# Text mode: the configuration, its rollback, the series against VMD's own
# measurements, statistics, colvars.traj files, automatic colvars, the 3D
# overlay and export.
#   cd vmd/cv_dashboard; vmd -dispdev text -e tests/test_core.tcl < /dev/null | grep -E "FAIL|RESULT"
source [file join [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}] tests common.tcl]

set m [load_system 49]
check "no module before attach: info" {[dict get [cvdash info] molid] == -1}
check "attach" {[cvdash attach $m] == $m}

#--- the configuration
set r [cvdash config $::cfg -quiet 1]
check "config creates the colvars" {[cvdash list] eq {d1 ang phi dv}}
check "the unnamed bias gets a stable name" {[cvdash list biases] eq {h1 harmonicwalls1}}
check "config returns the names" {$r eq {d1 ang phi dv h1 harmonicwalls1}}
check "comments are kept in the text" {[string match "*# between two alpha carbons*" [cvdash text d1]]}
check "the whole text has every block" {[regexp -all {\n?(colvar|harmonic|harmonicWalls) \{} [cvdash text]] == 6}
check "the module agrees" {[cv list] eq {d1 ang phi dv}}

set before [cvdash text]
set e [err {cvdash config "colvar {\n name bad\n distance {\n group1 { atomNumbers 1 }\n }\n}"}]
check "a refused colvar raises the module's error" {[string match "*group2*" $e]}
check "a refused colvar changes nothing" {[cvdash list] eq {d1 ang phi dv} && [cvdash text] eq $before}
set e [err {cvdash config "colvar {\n name x1\n distance {\n group1 { atomNumbers 1 }\n group2 { atomNumbers 2 }\n }\n}\ncolvar {\n name x2\n distance {\n group1 { atomNumbers 1 }\n }\n}"}]
check "a text refused halfway leaves nothing of it" {$e ne "" && "x1" ni [cvdash list] && "x2" ni [cvdash list]}
check "   and the biases survive" {[cvdash list biases] eq {h1 harmonicwalls1}}
set bad "\ncolvar \{\n name z\n"
check "unbalanced braces: the line is named" {[string match "*line 2*never closed*" [err {cvdash config $bad}]]}
set bad "colvar \{ name z \}\n\}"
check "a stray brace is refused" {[string match "*closes nothing*" [err {cvdash config $bad}]]}
check "a colvar without a name is refused" {[string match "*has no name*" [err {cvdash config "colvar {\n distance {\n group1 { atomNumbers 1 }\n group2 { atomNumbers 2 }\n }\n}"}]]}
check "a duplicate name is refused" {[string match "*exists already*" [err {cvdash config "colvar {\n name d1\n distance {\n group1 { atomNumbers 1 }\n group2 { atomNumbers 2 }\n }\n}"}]]}

# replacing a colvar keeps the biases that act on it
animate goto 3
set d_old [cvdash value d1]
set new "colvar {\n    name d1\n    # now to atom 300\n    distance {\n        group1 { atomNumbers 5 }\n        group2 { atomNumbers 300 }\n    }\n}"
cvdash config $new -replace d1
set s [atomselect $m "index 4 299" frame 3]
set ref [measure bond [$s list] molid $m frame 3]
$s delete
check "replace: the colvar is the new one" {[near [cvdash value d1] $ref 1e-6]}
check "replace: its bias survives" {"h1" in [cvdash list biases]}
check "replace: the order is kept" {[cvdash list] eq {d1 ang phi dv}}
check "replace: the new text is kept" {[string match "*now to atom 300*" [cvdash text d1]]}
set e [err {cvdash config [string map {"name d1" "name d2"} $new] -replace d1}]
check "a rename that orphans a bias is refused" {[string match "*d1*" $e] && "d1" in [cvdash list] && "d2" ni [cvdash list] && "h1" in [cvdash list biases]}
cvdash config [string map {300 200 "now to atom 300" "back to atom 200"} $new] -replace d1

# what the console does is adopted
cv config "colvar {\n name c9\n distance {\n group1 { atomNumbers 10 }\n group2 { atomNumbers 20 }\n }\n}"
check "a colvar made in the console is adopted" {"c9" in [cvdash list] && [string match "*atomNumbers 10*" [cvdash text c9]]}
cv colvar c9 delete
check "a colvar deleted in the console is dropped" {"c9" ni [cvdash list] && ![string match "*c9*" [cvdash text]]}

# duplicate, delete
set r [cvdash duplicate ang]
check "duplicate" {$r eq {ang~1} && "ang~1" in [cvdash list]}
cvdash delete ang~1
check "delete" {"ang~1" ni [cvdash list]}

# units: the configuration is built again
animate goto 0
set dreal [cvdash value d1]
cvdash units gromacs
check "units gromacs" {[cvdash units] eq "gromacs" && [cv units] eq "gromacs"}
check "   distances in nm" {[near [cvdash value d1] [expr {$dreal / 10.0}] 1e-5]}
check "   the units line comes first" {[string match "units gromacs*" [string trimleft [cvdash text]]]}
cvdash units real
check "units real again" {[near [cvdash value d1] $dreal 1e-6]}
check "bad units are refused" {[string match "*unknown units*" [err {cvdash units furlongs}]]}

#--- the series
set t0 [clock milliseconds]
set info [cvdash -first 0 -last -1 -step 1 -quiet 1]
set ms [expr {[clock milliseconds] - $t0}]
check "series: 50 frames" {[dict get $info frames] == 50}
puts "INFO series of 4 colvars, 2 biases x 50 frames in $ms ms"
set cols [cvdash columns]
check "series: the columns" {[lrange $cols 0 6] eq [list d1 ang phi dv\[1\] dv\[2\] dv\[3\] E:h1]}
lassign [cvdash series d1] fr d
lassign [cvdash series ang] - a
lassign [cvdash series phi] - p
lassign [cvdash series {dv[1]}] - x
set ok 1; set oka 1; set okp 1; set okx 1
foreach f $fr dd $d aa $a pp $p xx $x {
    if {![near $dd [measure bond {4 199} molid $m frame $f] 1e-5]} { set ok 0 }
    if {![near $aa [measure angle {4 99 199} molid $m frame $f] 1e-4]} { set oka 0 }
    set ref [measure dihed {4 99 199 299} molid $m frame $f]
    if {abs(fmod($pp - $ref + 540.0, 360.0) - 180.0) > 1e-3} { set okp 0 }
    set s1 [atomselect $m "index 4" frame $f]; set s2 [atomselect $m "index 199" frame $f]
    set v [vecsub [lindex [$s2 get {x y z}] 0] [lindex [$s1 get {x y z}] 0]]
    $s1 delete; $s2 delete
    if {![near $xx [lindex $v 0] 1e-4]} { set okx 0 }
}
check "series: distance = measure bond at every frame" $ok
check "series: angle = measure angle" $oka
check "series: dihedral = measure dihed" $okp
check "series: distanceVec x = coordinates" $okx
lassign [cvdash series E:h1] - eh
set oke 1
foreach dd $d ee $eh { if {![near $ee [expr {0.5 * 2.0 * ($dd - 30.0) ** 2}] 1e-4]} { set oke 0 } }
check "series: harmonic energy = k/2 (d - c)²" $oke
lassign [cvdash series E:harmonicwalls1] - ew
lassign [cvdash series E:total] - et
set okt 1
foreach e1 $eh e2 $ew tt $et { if {![near $tt [expr {$e1 + $e2}] 1e-4]} { set okt 0 } }
check "series: total energy = sum of the biases" $okt
lassign [cvdash series F:d1] - fd
set okf 1
foreach dd $d ff $fd { if {![near $ff [expr {-2.0 * ($dd - 30.0)}] 1e-4]} { set okf 0 } }
check "series: force on d1 = -k (d - c)" $okf
check "series: the module is back at VMD's frame" {[cv frame] == [molinfo $m get frame]}
set info [cvdash -first 10 -last 40 -step 5 -quiet 1]
check "series: first/last/step" {[lindex [cvdash series d1] 0] eq {10 15 20 25 30 35 40}}
check "series: a bad range is refused" {[string match "*no frames*" [err {cvdash -first 60 -quiet 1}]]}
cvdash -quiet 1

#--- statistics
set st [cvdash stats d1]
set sum 0.0
foreach v $d { set sum [expr {$sum + $v}] }
check "stats: mean" {[near [dict get $st mean] [expr {$sum / 50}] 1e-5]}
check "stats: n, min, max" {[dict get $st n] == 50 && [near [dict get $st min] [::tcl::mathfunc::min {*}$d] 1e-5]}
set sp [cvdash stats phi]
check "stats: a dihedral is periodic" {[dict get $sp periodic] == 1 && [dict get $sp R] > 0 && [dict get $sp R] <= 1}
set c [::CVDash::Stats::histogram $d 20 {*}[::CVDash::Stats::range $d 0 360 0]]
check "histogram: every value counted" {[::tcl::mathop::+ {*}$c] == 50}
set c [::CVDash::Stats::histogram {-179 179 -181 181 0} 36 -180 180 1 360]
check "histogram: periodic values wrapped" {[::tcl::mathop::+ {*}$c] == 5 && [lindex $c 0] == 2 && [lindex $c end] == 2}
set fe [::CVDash::Stats::free_energy {10 5 0 1} 0.6]
check "free energy: 0 at the maximum, empty bins empty" {[lindex $fe 0] == 0 && [lindex $fe 2] eq "" && [near [lindex $fe 1] [expr {0.6 * log(2)}] 1e-9]}
check "kT in kcal/mol at 300 K" {[near [::CVDash::Stats::kT real 300] 0.596161 1e-5]}
# the autocorrelation time of an AR(1) series: tau = phi / (1 - phi)
expr {srand(7)}
set y 0.0; set ar {}
for {set i 0} {$i < 20000} {incr i} {
    set y [expr {0.8 * $y + (rand() - 0.5)}]
    lappend ar $y
}
lassign [::CVDash::Stats::tau $ar] tau g
check "tau of AR(1), phi 0.8: about 4 (got [format %.2f $tau])" {abs($tau - 4.0) < 0.8}
set wn {}
for {set i 0} {$i < 5000} {incr i} { lappend wn [expr {rand()}] }
check "tau of white noise: about 0" {[lindex [::CVDash::Stats::tau $wn] 0] < 0.2}
set lin {}
for {set i 0} {$i < 200} {incr i} { lappend lin $i }
check "pearson of a line: 1" {[near [::CVDash::Stats::pearson $lin $lin] 1.0 1e-9]}
check "circular correlation of a dihedral with itself: 1" {[near [::CVDash::Stats::circ_circ $p $p 360] 1.0 1e-6]}
check "unwrap" {[::CVDash::Stats::unwrap {170 -170 -150} 360] == {170.0 190.0 210.0}}

# circular median; periodic series of two periods
set angles {175 179 -179 -177 178 -176 177}
set st [::CVDash::Stats::describe $angles 1 360]
check "circular median of angles around 180" {abs(abs([dict get $st median]) - 178) < 1.01}
set a {}; set b {}
for {set i 0} {$i < 200} {incr i} { lappend a [expr {fmod($i * 7.3, 360) - 180}]; lappend b [expr {fmod($i * 7.3, 360) / 2.0 - 90}] }
check "circular correlation of the same angle in two periods (360, 180): 1" {[near [::CVDash::Stats::corr $a $b 1 1 360 180] 1.0 1e-6]}

#--- colvars.traj
set tf [file join $::out core.colvars.traj]
cvdash traj save $tf
set r [::CVDash::Traj::read [list $tf]]
check "traj: written and read back" {[dict get $r names] eq [list d1 ang phi dv\[1\] dv\[2\] dv\[3\]]}
check "traj: one row per frame" {[llength [dict get $r steps]] == 50}
check "traj: the values" {[near [lindex [dict get $r data d1] 7] [lindex $d 7] 1e-9]}
set tag [cvdash traj load $tf]
lassign [cvdash series traj:$tag:d1] - td
check "traj: imported and matched to the frames" {[near [lindex $td 20] [lindex $d 20] 1e-9]}
check "traj: match with the first step (DCD)" {[::CVDash::Traj::match [lrepeat 51 0] 50] eq {1 1}}
check "traj: match every 2 steps" {[::CVDash::Traj::match [lrepeat 99 0] 50] eq {2 0}}
check "traj: a mismatch is refused" {[string match "*cannot be matched*" [err {::CVDash::Traj::match [lrepeat 77 0] 50}]]}
set bad [file join $::out bad.colvars.traj]
set fh [open $bad w]; puts $fh "# step a b\n 0 1.0 \[exec touch /tmp/cvdash_pwned\]"; close $fh
check "traj: a hostile file is refused and not run" {[err {::CVDash::Traj::read [list $bad]}] ne "" && ![file exists /tmp/cvdash_pwned]}
cvdash traj remove $tag
check "traj: removed" {![llength [lsearch -all -glob [cvdash columns] traj:*]]}

#--- automatic colvars
set r [cvdash auto protein]
check "auto: protein colvars" {"protein_rmsd" in $r && "protein_rgyr" in $r && "protein_orientation" in $r}
animate goto 0
check "auto: the RMSD from frame 0 is 0 at frame 0" {[cvdash value protein_rmsd] < 2e-4}
check "auto: reference positions (inline when short: see test_config.tcl)" {[regexp {refPositions \(|refPositionsFile \S+_ref\.xyz} [cvdash text protein_rmsd]]}
check "auto: again makes nothing new" {[string match "*exist already*" [err {cvdash auto protein}]]}
label add Bonds $m/4 $m/199
set r [cvdash auto labels]
check "auto: a colvar from a bond label" {[llength $r] == 1 && [near [cvdash value [lindex $r 0]] [cvdash value d1] 1e-6]}
label delete Bonds all
cvdash delete {*}$r protein_rmsd protein_rgyr protein_orientation protein_orientation_angle
catch {cvdash delete protein_dipole_magnitude}

# auto-updating selections
set t "colvar {\n    name sel1\n    gyration {\n        atoms {\n            # auto-updating selection: \"protein and [resid 10 12] and name CA\"\n            atomNumbers 1\n        }\n    }\n}"
cvdash config $t
set s [atomselect $m "protein and [resid 10 12] and name CA"]
set want [::CVDash::Config::ids_line [lmap i [$s list] {expr {$i + 1}}]]
$s delete
check "auto-updating selection: the atoms are written" {[llength $want] == 4 && [string match "*$want*" [cvdash text sel1]]}
cvdash delete sel1

# restraint on the current values
animate goto 5
set r [cvdash restrain d1 ang -k 5]
set bi [::CVDash::Core::bias_info [lindex $r 0]]
check "restrain: centred on the current values" {[near [lindex [dict get $bi centers] 0] [cvdash value d1] 1e-4] && [dict get $bi k] == 5.0}
cvdash delete {*}$r

#--- the 3D overlay (text mode)
set nreps [molinfo $m get numreps]
cvdash view targets {d1 ang} {h1}
cvdash view atoms on
check "3D: atom groups (2 + 3)" {[molinfo $m get numreps] == $nreps + 5}
cvdash view grads on
check "3D: gradients drawn" {[llength $::CVDash::Viz::gids] >= 4}
set g1 [llength $::CVDash::Viz::gids]
cvdash view forces on
check "3D: bias forces drawn" {[llength $::CVDash::Viz::gids] > $g1}
check "3D: the biases apply their forces again" {[cv bias harmonicwalls1 get apply_force] == 1}
lassign [::CVDash::Viz::gradient d1] ids gv
set u [vecnorm [vecsub [lindex [[set s1 [atomselect $m "index 199"]] get {x y z}] 0] [lindex [[set s2 [atomselect $m "index 4"]] get {x y z}] 0]]]
$s1 delete; $s2 delete
check "3D: the gradient of a distance is the unit vector" {[near [vecdot [lindex $gv 1] $u] 1.0 1e-5]}
cvdash view rot on
cvdash view clear
check "3D: clear removes our representations" {[molinfo $m get numreps] == $nreps}
check "3D: clear removes our graphics" {[llength $::CVDash::Viz::gids] == 0}

#--- export
set files [cvdash export [file join $::out export] -prefix t]
check "export: every file" {[llength $files] == 6}
set fh [open [file join $::out export t_series.csv]]; set lines [split [string trim [read $fh]] \n]; close $fh
check "export: series CSV (header + 50 rows)" {[llength $lines] == 51 && [string match "frame,d1,ang,*" [lindex $lines 0]]}
check "export: the configuration reads back" {[string match "*name h1*" [cvdash text]]}
set e [err {cvdash export [file join $::out export] -prefix a/b}]
check "export: a bad prefix is refused" {[string match "*plain name*" $e]}

#--- a job cancelled keeps the published series
set before [cvdash series d1]
set j [::CVDash::Core::prepare 0 -1 1]
::CVDash::Core::start_job $j
set j [::CVDash::Core::advance $j 0]
::CVDash::Core::cancel_job
check "cancel: the series are those published" {[cvdash series d1] eq $before}
cvdash config "colvar {\n name c10\n distance {\n group1 { atomNumbers 10 }\n group2 { atomNumbers 20 }\n }\n}"
check "a job of an older configuration is refused" {[string match "*configuration changed*" [err {::CVDash::Core::advance $j 10}]]}
check "the series are stale after a change" {[dict get [cvdash info] stale] == 1}
cvdash delete c10

#--- a colvar outlives its biases (Colvars 2025 deactivates a colvar when its
# last bias is deleted: its value would then stay at the last frame computed)
proc dist_colvar {name a b} {
    return "colvar {\n name $name\n distance {\n group1 { atomNumbers $a }\n group2 { atomNumbers $b }\n }\n}"
}
proc computed {c a b} {
    cvdash -first 0 -last -1 -step 1 -quiet 1
    lassign [cvdash series $c] fr v
    if {[llength [lsort -unique -real $v]] < 2} { return 0 }
    foreach f [list [lindex $fr 0] [lindex $fr end]] x [list [lindex $v 0] [lindex $v end]] {
        if {![near $x [measure bond [list [expr {$a - 1}] [expr {$b - 1}]] molid $::m frame $f] 1e-5]} { return 0 }
    }
    return [expr {[cv colvar $c get active] == 1}]
}
cvdash config "[dist_colvar c11 10 20]\n[dist_colvar c12 30 40]\nharmonic {\n name hc11\n colvars c11\n centers 10\n forceConstant 1\n}" -quiet 1
check "a colvar with a bias is computed" {[computed c11 10 20]}
cvdash delete hc11
check "   and still after its bias is deleted" {[computed c11 10 20]}
cvdash config "harmonic {\n name hpair\n colvars c11 c12\n centers 10 10\n forceConstant 1\n}" -quiet 1
cvdash delete c12
check "   and after deleting the other colvar of its bias (the bias goes too)" {"hpair" ni [cvdash list biases] && [computed c11 10 20]}
set e [err {cvdash config "harmonic {\n name hok\n colvars c11\n centers 10\n forceConstant 1\n}\nharmonic {\n name hbad\n colvars nosuch\n centers 10\n forceConstant 1\n}" -quiet 1}]
check "   and after a refused text made a bias on it" {$e ne "" && "hok" ni [cvdash list biases] && [computed c11 10 20]}
cv config "harmonic {\n name hcon\n colvars c11\n centers 10\n forceConstant 1\n}"
cvdash -first 0 -last -1 -step 1 -quiet 1
cv bias hcon delete
check "   and after its bias is deleted in the console" {"hcon" ni [cvdash list biases] && [computed c11 10 20]}
cvdash delete c11

#--- another molecule
set m2 [load_system 4]
check "attach to another molecule: the configuration moves" {[cvdash attach $m2] == $m2 && [cvdash list] eq {d1 ang phi dv}}
check "   the series of the other molecule are gone" {![::CVDash::Core::has_data]}
cvdash attach $m
mol delete $m2
check "back to the first molecule" {[cv molid] == $m && [cvdash list biases] eq {h1 harmonicwalls1}}

#--- reset
cvdash reset
check "reset: nothing left" {[cvdash list] eq {} && [cvdash list biases] eq {} && [cvdash text] eq ""}

done
quit
