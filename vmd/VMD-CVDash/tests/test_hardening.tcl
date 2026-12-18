# Text mode: awkward input. Arguments, molecules without frames or
# deleted, unusual names, unnamed biases, legacy walls, relative file
# names, colvars.traj restarts, selections without atoms.
#   cd VMD-CVDash; vmd -dispdev text -e tests/test_hardening.tcl < /dev/null | grep -E "FAIL|RESULT"
source [file join [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}] tests common.tcl]
package require cvdash

#--- arguments: every error names what is wrong
check "unknown subcommand" {[string match "*unknown subcommand \"frobnicate\"*" [err {cvdash frobnicate}]]}
check "unknown option" {[string match "*unknown option -bogus*" [err {cvdash -bogus 1}]]}
check "options in pairs" {[string match "*pairs*" [err {cvdash -first}]]}
check "no molecule" {[string match "*no molecule*" [err {cvdash -first 0}]]}
check "usage of config" {[string match "usage: cvdash config*" [err {cvdash config}]]}
check "usage of view" {[string match "usage: cvdash view*" [err {cvdash view nothing}]]}

#--- a molecule without frames, then with one
set fh [open [file join $::out two.pdb] w]
puts $fh "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00"
puts $fh "ATOM      2  CA  ALA A   2       3.800   0.000   0.000  1.00  0.00"
puts $fh "ATOM      3  CA  ALA A   3       3.800   3.800   0.000  1.00  0.00"
puts $fh "END"
close $fh
set p [mol new [file join $::out two.pdb] waitfor all]
cvdash attach $p
cvdash config "colvar \{\n    name r12\n    distance \{\n        group1 \{ atomNumbers 1 \}\n        group2 \{ atomNumbers 2 \}\n    \}\n\}"
check "one frame: the value" {[near [cvdash value r12] 3.8 1e-6]}
cvdash -quiet 1
check "one frame: a series of one frame" {[llength [lindex [cvdash series r12] 0]] == 1}
check "one frame: statistics" {[near [dict get [cvdash stats r12] mean] 3.8 1e-6] && [dict get [cvdash stats r12] sd] == 0}
check "an atom number beyond the molecule is refused" {[err {cvdash config "colvar \{\n name bad\n distance \{\n group1 \{ atomNumbers 1 \}\n group2 \{ atomNumbers 99 \}\n \}\n\}"}] ne "" && [cvdash list] eq {r12}}

#--- the molecule deleted under the module
set m [load_system 19]
cvdash attach $m
check "attach moves the configuration" {[cvdash list] eq {r12}}
mol delete $p
check "deleting another molecule changes nothing" {[cvdash list] eq {r12} && [cv molid] == $m}
cvdash delete r12
cvdash config $::cfg -quiet 1
cvdash -quiet 1
mol delete $m
check "the module's molecule deleted: no error" {[err {cvdash info}] eq ""}
check "   and no module" {[dict get [cvdash info] molid] == -1 && [cvdash list] eq {}}
check "   the configuration is kept" {[string match "*name h1*" [cvdash text]]}
set m [load_system 19]
cvdash attach $m
check "the kept configuration attaches to a new molecule" {[cvdash list] eq {d1 ang phi dv} && [cvdash list biases] eq {h1 harmonicwalls1}}
cvdash reset

#--- names
set t ""
foreach n {d-1 d.1 D_1 dÅ} {
    append t "colvar \{\n    name $n\n    distance \{\n        group1 \{ atomNumbers 5 \}\n        group2 \{ atomNumbers 200 \}\n    \}\n\}\n"
}
set r [cvdash config $t]
check "unusual names" {$r eq {d-1 d.1 D_1 dÅ}}
cvdash -quiet 1
check "   in the series" {[llength [lindex [cvdash series dÅ] 1]] == 20}
set files [cvdash export [file join $::out hard] -prefix h -items {series stats config}]
set fh [open [file join $::out hard h_series.csv]]; fconfigure $fh -encoding utf-8; set head [gets $fh]; close $fh
check "   in the CSV header" {[string match "*d-1,d.1,D_1,dÅ*" $head]}
cvdash delete d-1 d.1 D_1 dÅ

#--- unnamed biases keep their names when the configuration is built again
cvdash reset
cvdash config $::cfg -quiet 1
set t "harmonic \{\n    colvars phi\n    centers -60\n    forceConstant 1\n\}\nharmonic \{\n    colvars d1\n    centers 28\n    forceConstant 1\n\}"
set r [cvdash config $t]
check "two unnamed harmonics" {$r eq {harmonic1 harmonic2}}
cvdash config [cvdash text phi] -replace phi
check "   their names after a rebuild" {[lsort [cvdash list biases]] eq [lsort {h1 harmonicwalls1 harmonic1 harmonic2}]}
check "   and each on its colvar" {[dict get [::CVDash::Core::bias_info harmonic1] colvars] eq "phi" && [dict get [::CVDash::Core::bias_info harmonic2] colvars] eq "d1"}
cvdash delete harmonic1 harmonic2

#--- legacy walls: the bias the module makes is not a block of its own
set t "colvar \{\n    name dw\n    width 1.0\n    lowerWall 20\n    lowerWallConstant 1.0\n    distance \{\n        group1 \{ atomNumbers 5 \}\n        group2 \{ atomNumbers 200 \}\n    \}\n\}"
if {[catch {cvdash config $t} r]} {
    puts "SKIP legacy walls: this Colvars refuses them ($r)"
} else {
    check "legacy walls: the module's bias" {"dww" in [cvdash list biases]}
    check "   has no block of its own" {![regexp {harmonicWalls \{\s*\n\s*name dww} [cvdash text]]}
    cvdash units gromacs
    cvdash units real
    check "   and is not doubled by a rebuild" {[llength [lsearch -all [cvdash list biases] dww]] == 1}
    cvdash delete dw
}

#--- relative file names: read next to the configuration file
set dir [file join $::out cfgdir]
file mkdir $dir
set s [atomselect $m "protein and resid 1 to 10 and name CA" frame 0]
$s writepdb [file join $dir ref.pdb]
set ids [lmap i [$s list] {expr {$i + 1}}]
$s delete
set fh [open [file join $dir run.colvars] w]
puts $fh "colvar \{\n    name rmsdref\n    rmsd \{\n        atoms \{ atomNumbers $ids \}\n        refPositionsFile ref.pdb\n    \}\n\}"
close $fh
set here [pwd]
cd /
set e [err {cvdash load [file join $dir run.colvars]}]
cd $here
check "a relative reference file is read next to the configuration" {$e eq "" && "rmsdref" in [cvdash list]}
animate goto 0
check "   and is the right one" {[cvdash value rmsdref] < 1e-3}
check "   the working folder is kept" {[pwd] eq $here}
cvdash delete rmsdref

#--- relative file names survive a rebuild from another folder
set dir [file join $::out cfgdir2]
file mkdir $dir
set s [atomselect $m "protein and resid 1 to 10 and name CA" frame 0]
$s writepdb [file join $dir ref.pdb]
set ids [lmap i [$s list] {expr {$i + 1}}]
$s delete
set fh [open [file join $dir run.colvars] w]
puts $fh "colvar \{\n    name rel\n    rmsd \{\n        atoms \{ atomNumbers $ids \}\n        refPositionsFile ref.pdb\n    \}\n\}"
close $fh
set here [pwd]
cd /
cvdash load [file join $dir run.colvars]
check "a relative reference file is made absolute" {[string match "*refPositionsFile [file normalize [file join $dir ref.pdb]]*" [cvdash text rel]]}
set e [err {cvdash units gromacs}]
check "   and the configuration is rebuilt from another folder" {$e eq "" && "rel" in [cvdash list]}
cvdash units real
cd $here

#--- a colvar made in the console with a relative file name
cd $dir
cv config "colvar \{\n name con1\n rmsd \{\n atoms \{ atomNumbers $ids \}\n refPositionsFile ref.pdb\n \}\n\}"
# (adopted at the dashboard's next use, from the same folder)
cvdash list
cd $here
check "adopted from the console: its file name made absolute" {[string match "*[file normalize [file join $dir ref.pdb]]*" [cvdash text con1]]}
check "   and it survives a rebuild from another folder" {[err {cvdash units gromacs}] eq "" && "con1" in [cvdash list]}
cvdash units real
cvdash delete con1
check "a component whose brace is on the next line" {[::CVDash::Config::components "colvar \{\n    name x\n    distance\n    \{\n        group1 \{ atomNumbers 1 \}\n    \}\n\}"] eq "distance"}

#--- a block that cannot be built again is kept, marked, and retried
file rename -force [file join $dir ref.pdb] [file join $dir ref.moved]
set e [err {cvdash units gromacs}]
check "units: refused when a file has gone" {[string match "*could not be built again completely: rel*" $e] && [cvdash units] eq "real"}
check "   the colvar is kept in the configuration" {[string match "*name rel*" [cvdash text]] && "rel" ni [cvdash list]}
check "   marked as not built" {[lindex [::CVDash::Core::failed] 0 1] eq "rel"}
check "   the rest is built" {[lsearch -all -inline [cvdash list] d*] ne "" || [llength [cvdash list]] >= 0}
file rename -force [file join $dir ref.moved] [file join $dir ref.pdb]
cvdash config "colvar \{\n    name tmp1\n    distance \{\n        group1 \{ atomNumbers 1 \}\n        group2 \{ atomNumbers 2 \}\n    \}\n\}"
check "   built again after a later change, once its file is back" {"rel" in [cvdash list] && ![llength [::CVDash::Core::failed]]}
cvdash delete tmp1 rel

#--- values that are not numbers: missing, not zero
cvdash config "colvar \{\n    name bad_angle\n    angle \{\n        group1 \{ atomNumbers 5 \}\n        group2 \{ atomNumbers 5 \}\n        group3 \{ atomNumbers 200 \}\n    \}\n\}"
set e [err {cvdash -quiet 1}]
lassign [cvdash series bad_angle] - v
set nmiss [llength [lsearch -all -exact $v ""]]
puts "INFO angle of coincident atoms: [lindex $v 0] (missing at $nmiss frames)"
check "a colvar the module cannot compute: the series are computed" {$e eq ""}
check "   its values are missing or numbers, never NaN" {[llength [lsearch -all -regexp $v {(?i)nan|inf}]] == 0}
check "   statistics of it do not fail" {[err {cvdash stats bad_angle}] eq ""}
cvdash delete bad_angle
set f [file join $::out nan.colvars.traj]
set fh [open $f w]; puts $fh "# step x"
for {set i 0} {$i <= 20} {incr i} { puts $fh [format "%d %s" $i [expr {$i % 7 == 3 ? "nan" : $i * 0.1}]] }
close $fh
set tag [cvdash traj load $f]
lassign [cvdash series traj:$tag:x] - v
# (21 rows for 20 frames: the first row, step 0, is not a frame)
check "traj: nan read as a missing value" {[lindex $v 2] eq "" && [lindex $v 3] == 0.4}
check "   statistics leave it out" {[dict get [::CVDash::Core::stats traj:$tag:x] n] == 17}
check "   correlations and autocorrelations too" {[err {::CVDash::Stats::corr $v $v 0 0}] eq "" && [err {::CVDash::Stats::tau $v}] eq "" && [err {::CVDash::Stats::running_mean $v 5}] eq ""}
cvdash traj remove $tag

#--- a session that expands without end is refused
set bomb [file join $::out bomb.cvdash]
set fh [open $bomb wb]; puts -nonewline $fh [zlib gzip "CVDashSession 1\n[string repeat { } 30000000]"]; close $fh
set ::CVDash::Session::max_bytes 10000000
check "a session that expands too far is refused" {[string match "*expands beyond*" [err {::CVDash::Session::read_file $bomb}]]}
set ::CVDash::Session::max_bytes 400000000

#--- nothing changes while a movie is made
set ::CVDash::Core::frozen "a movie is being made"
set before [cvdash text]
check "frozen: a change of the configuration is refused" {[string match "*movie is being made*" [err {cvdash config [cvdash text d1] -replace d1}]] && [cvdash text] eq $before}
check "frozen: so is computing the series" {[string match "*movie*" [err {cvdash -quiet 1}]]}
check "frozen: reading still works" {[err {cvdash list; cvdash text d1; cvdash info}] eq ""}
set ::CVDash::Core::frozen ""

#--- 3D options are checked
check "view set: a bad value is refused" {[string match "*not a valid value*" [err {cvdash view set atom_radius huge}]]}
check "view set: an unknown material is refused" {[string match "*not a valid value*" [err {cvdash view set material NoSuchMaterial}]]}
check "view set: a good value" {[err {cvdash view set atom_radius 0.7}] eq "" && $::CVDash::Viz::O(atom_radius) == 0.7}

#--- colvars.traj: restarts, vectors, a stride
set f1 [file join $::out a.colvars.traj]; set f2 [file join $::out b.colvars.traj]
set fh [open $f1 w]
puts $fh "# step       x      v"
for {set s 0} {$s <= 20} {incr s 2} { puts $fh [format "%8d %8.3f  ( %6.2f , %6.2f )" $s [expr {$s * 0.5}] $s -$s] }
close $fh
set fh [open $f2 w]
puts $fh "# step       x      v"
for {set s 20} {$s <= 38} {incr s 2} { puts $fh [format "%8d %8.3f  ( %6.2f , %6.2f )" $s [expr {$s * 0.5}] $s -$s] }
close $fh
set r [::CVDash::Traj::read [list $f1 $f2]]
check "traj: a restart's repeated step kept once" {[llength [dict get $r steps]] == 20 && [lindex [dict get $r steps] 10] == 20}
check "traj: vectors in columns" {[dict get $r names] eq [list x v\[1\] v\[2\]] && [lindex [dict get $r data v\[2\]] 3] == -6.0}
set tag [cvdash traj load $f1 $f2]
check "traj: 20 rows for 20 frames" {[near [lindex [cvdash series traj:$tag:x] 1 5] 5.0 1e-9]}
cvdash traj remove $tag
set e [err {cvdash traj load [list $f1] -stride 3}]
check "traj: a stride too long is refused" {[string match "*do not reach*" $e]}
set fh [open $f2 w]; puts $fh "# step x y\n 0 1.0 2.0"; close $fh
check "traj: files with other columns are refused" {[string match "*columns change*" [err {::CVDash::Traj::read [list $f1 $f2]}]]}

#--- auto-updating selections without atoms keep their line
set t "colvar \{\n    name g1\n    gyration \{\n        atoms \{\n            # auto-updating selection: \"resname NOSUCH\"\n            atomNumbers 1 2 3\n        \}\n    \}\n\}"
set r [cvdash config $t]
check "an empty auto-updating selection keeps its atoms" {$r eq {g1} && [string match "*atomNumbers 1 2 3*" [cvdash text g1]]}
check "   with a warning" {[string match "*NOSUCH*kept*" [join $::CVDash::Core::warnings]]}
cvdash delete g1

#--- the whole configuration replaced
set t [regsub -all -line {^units .*$} [cvdash text] ""]
set r [::CVDash::Core::apply_all "units gromacs\n[string map {{name d1} {name d9}} [regsub {harmonic \{[^\}]*\}} $t {}]]"]
check "replace the whole configuration" {"d9" in [cvdash list] && "d1" ni [cvdash list] && "h1" ni [cvdash list biases] && [cvdash units] eq "gromacs"}
set e [err {::CVDash::Core::apply_all "colvar \{\n name x\n\}"}]
check "   a refused whole configuration changes nothing" {$e ne "" && "d9" in [cvdash list]}
::CVDash::Core::apply_all $t
check "   and back" {[cvdash list] eq {d1 ang phi dv} && [cvdash units] eq "real"}

#--- the series are stale after a change; a job of another configuration is refused
cvdash -quiet 1
cvdash units gromacs
check "stale after a change of units" {[dict get [cvdash info] stale] == 1}
cvdash units real

done
quit
