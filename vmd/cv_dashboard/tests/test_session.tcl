# Text mode: sessions (round trip, another molecule, hostile and corrupt
# files, configurations that run code) and the imported series in them.
#   cd vmd/cv_dashboard; vmd -dispdev text -e tests/test_session.tcl < /dev/null | grep -E "FAIL|RESULT"
source [file join [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}] tests common.tcl]

set m [load_system 29]
cvdash attach $m
cvdash config $::cfg -quiet 1
cvdash units real
cvdash -step 2 -dt 1.5 -quiet 1
set tf [file join $::out s.colvars.traj]
cvdash traj save $tf -all 1
set tag [cvdash traj load $tf]
cvdash view targets {d1} {h1}
cvdash view set atom_radius 0.8 grad_mode scale
set sf [file join $::out s.cvdash]
set r [cvdash session save $sf]
check "save" {[file exists $sf] && $r eq $sf}
set before_text [cvdash text]
set before_d1 [cvdash series d1]
set before_imp [cvdash series traj:$tag:ang]

# the same molecule, after everything was cleared
cvdash reset
cvdash traj remove $tag
cvdash view set atom_radius 0.5 grad_mode norm
lassign [cvdash session load $sf] mm cvs bs
check "load: the same molecule" {$mm == $m}
check "load: the configuration, comments included" {[cvdash text] eq $before_text}
check "load: the colvars and biases" {$cvs eq {d1 ang phi dv} && $bs eq {h1 harmonicwalls1}}
check "load: the series" {[cvdash series d1] eq $before_d1 && [::CVDash::Core::dt] == 1.5}
check "load: the series are those of the configuration" {![::CVDash::Core::stale]}
check "load: the values at a frame come from the module, not from the session's series" {[::CVDash::Core::_now_series] eq ""}
check "load: the imported series" {[cvdash series traj:$tag:ang] eq $before_imp}
check "load: the 3D settings" {$::CVDash::Viz::O(atom_radius) == 0.8 && $::CVDash::Viz::O(grad_mode) eq "scale" && $::CVDash::Viz::targets eq {d1}}
check "load: the units" {[cvdash units] eq "real"}

# another molecule with the same atoms: chosen by its atoms, not its files
set m2 [mol new $::psf waitfor all]
mol addfile $::dcd first 0 last 9 waitfor all molid $m2
mol rename $m2 other
mol delete $m
lassign [cvdash session load $sf] mm
check "load: a molecule of the same atoms (the series reach beyond its frames: not restored)" {$mm == $m2 && [cvdash list] eq {d1 ang phi dv} && ![::CVDash::Core::has_data]}
cvdash -quiet 1
check "   the series computed again on it" {[llength [::CVDash::Core::frames]] == 10}
animate goto 2
check "   which have the values at a frame" {[::CVDash::Core::_now_series] ne ""}
# the same number of frames, read again without the window
animate delete beg 0 end -1 $m2
mol addfile $::dcd first 10 last 19 waitfor all molid $m2
animate goto 2
check "   not once other frames were read" {[molinfo $m2 get numframes] == 10 && [::CVDash::Core::_now_series] eq ""}
check "   the module's then" {abs([dict get [::CVDash::Core::now 1] colvars d1] - [cvdash value d1]) < 1e-9 && [dict get [::CVDash::Core::now 1] colvars d1] != [lindex [cvdash series d1] 2]}
cvdash -quiet 1

# a session whose configuration does not fit: nothing changes
set fh [open [file join $::out tiny.pdb] w]
puts $fh "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00"
puts $fh "ATOM      2  CA  ALA A   2       3.800   0.000   0.000  1.00  0.00"
puts $fh "END"
close $fh
set m3 [mol new [file join $::out tiny.pdb] waitfor all]
set e [err {cvdash session load $sf -mol $m3}]
check "a molecule of other atoms is refused" {[string match "*atoms*" $e]}
check "   and nothing changed" {[cv molid] == $m2 && [cvdash list] eq {d1 ang phi dv}}

# hostile and corrupt files
proc write_session {file dict {magic CVDashSession} {ver 1}} {
    set fh [open $file wb]
    puts -nonewline $fh [zlib gzip [encoding convertto utf-8 "$magic $ver\n$dict\n"]]
    close $fh
}
set good [::CVDash::Session::read_file $sf]
set bad [file join $::out bad.cvdash]
set fh [open $bad w]; puts $fh "not a session"; close $fh
check "a text file is refused" {[string match "*not a Colvars Dashboard session*" [err {cvdash session load $bad}]]}
write_session $bad $good OtherPlugin
check "another plugin's file is refused" {[string match "*not a Colvars Dashboard session*" [err {cvdash session load $bad}]]}
write_session $bad $good CVDashSession 99
check "a newer format is refused" {[string match "*format 99*" [err {cvdash session load $bad}]]}
set fh [open $bad wb]; puts -nonewline $fh "\x1f\x8b\x08garbage"; close $fh
check "corrupt gzip is refused" {[string match "*corrupt*" [err {cvdash session load $bad}]]}
set d $good; dict unset d config
write_session $bad $d
check "an incomplete file is refused" {[string match "*incomplete*" [err {cvdash session load $bad}]]}
set d $good; dict set d analysis data d1 [lrepeat 3 1.0]
write_session $bad $d
check "series of the wrong length are refused" {[string match "*corrupt*" [err {cvdash session load $bad}]]}
set d $good; dict set d analysis data d1 [lreplace [dict get $good analysis data d1] 0 0 {[exec touch /tmp/cvdash_pwned1]}]
write_session $bad $d
check "a value holding a command is refused, not run" {[err {cvdash session load $bad}] ne "" && ![file exists /tmp/cvdash_pwned1]}
set d $good; dict set d gui [dict create settings [dict create tl_avg {[exec touch /tmp/cvdash_pwned2]}]]
write_session $bad $d
cvdash session load $bad -mol $m2
check "window settings are data (never run)" {![file exists /tmp/cvdash_pwned2]}
set d $good; dict set d viz options atom_radius {[exec touch /tmp/cvdash_pwned3]}
write_session $bad $d
cvdash session load $bad -mol $m2
check "3D settings are checked" {![file exists /tmp/cvdash_pwned3] && [string is double $::CVDash::Viz::O(atom_radius)]}
set d $good; dict set d ext [list [dict create tag {x;y} file f files {} names {} data {} stride 1 skip 0]]
write_session $bad $d
check "imported series with a bad tag are refused" {[string match "*imported*" [err {cvdash session load $bad}]]}
set d $good; dict set d config "sourceTclFile [file join $::out evil.tcl]\n[dict get $good config]"
set fh [open [file join $::out evil.tcl] w]; puts $fh "exec touch /tmp/cvdash_pwned4"; close $fh
write_session $bad $d
set e [err {cvdash session load $bad -mol $m2}]
check "a configuration that runs Tcl code is refused" {[string match "*run Tcl code*sourceTclFile*" $e] && ![file exists /tmp/cvdash_pwned4]}
check "   and nothing changed" {[cvdash list] eq {d1 ang phi dv}}
file delete [file join $::out evil.tcl]

# the preferences file is data too
set pf [file join $::out prefs]
set ::CVDash::Prefs::file $pf
set fh [open $pf w]; puts $fh "ui_font {\[exec touch /tmp/cvdash_pwned5\]}\nui_theme flat\nbogus 1\nui_window huge"; close $fh
set p [::CVDash::Prefs::load]
check "preferences: bad entries ignored, never run" {[dict get $p ui_font] == 12 && [dict get $p ui_theme] eq "flat" && [dict get $p ui_window] eq "compact" && ![file exists /tmp/cvdash_pwned5]}

#--- a session moved with its files: they are found again
set A [file join $::out moved_a]; set B [file join $::out moved_b]
file delete -force $A $B
file mkdir [file join $A data] [file join $A out]
file copy $::psf [file join $A data]
set tmp [mol new $::psf waitfor all]
mol addfile $::dcd first 0 last 9 waitfor all molid $tmp
animate write dcd [file join $A data small.dcd] beg 0 end 9 waitfor all $tmp
mol delete $tmp
set mm [mol new [file join $A data [file tail $::psf]] waitfor all]
mol addfile [file join $A data small.dcd] waitfor all molid $mm
set sel [atomselect $mm "index 4 99 199" frame 0]
set fh [open [file join $A data ref.xyz] w]
puts $fh "3\nreference"
foreach p [$sel get {x y z}] { puts $fh "C [join $p { }]" }
close $fh
$sel delete
cvdash attach $mm
cvdash config "colvar \{\n    name r\n    rmsd \{\n        atoms \{ atomNumbers 5 100 200 \}\n        refPositionsFile [file join $A data ref.xyz]\n    \}\n\}"
cvdash -quiet 1
set want [lindex [cvdash series r] 1]
cvdash session save [file join $A out moved.cvdash]
mol delete $mm
file rename $A $B
check "moved session: its folder and files moved" {![file exists $A] && [file exists [file join $B out moved.cvdash]]}
set before [molinfo list]
set e [err {cvdash session load [file join $B out moved.cvdash] -mol load}]
set new [lindex [lmap x [molinfo list] {expr {$x in $before ? [continue] : $x}}] 0]
check "   loads: the molecule from the moved files ($e)" {$e eq "" && $new ne "" && [string match "*moved_b*" [lindex [molinfo $new get filename] 0 0]]}
check "   the configuration's file found again (the colvar built)" {"r" in [cvdash list] && ![llength [::CVDash::Core::failed_names]] && [string match "*moved_b*ref.xyz*" [cvdash text r]]}
check "   the series as saved" {[lindex [cvdash series r] 1] eq $want}
if {$new ne ""} { mol delete $new }
file delete -force $B

done
quit
