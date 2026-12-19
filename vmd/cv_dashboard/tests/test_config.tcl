# The configuration text written by the dashboard: special comments, long
# atom lists, reference positions, the default temperature, test loads
# (text mode).
#   vmd -dispdev text -e tests/test_config.tcl < /dev/null | grep -E "FAIL|RESULT"
source [file join [expr {[info exists ::env(CVDASH_ROOT)] ? $::env(CVDASH_ROOT) : [pwd]}] tests common.tcl]
set m [load_system 9]
cvdash attach $m
cd $::out

proc rg {name comment {list "atomNumbers 1"}} {
    return "colvar \{\n    name $name\n    gyration \{\n        atoms \{\n            $comment\n            $list\n        \}\n    \}\n\}"
}
proc longest {text} { tcl::mathfunc::max {*}[lmap l [split $text \n] {string length $l}] }
proc rgyr {seltext} { set s [atomselect $::m $seltext]; set r [measure rgyr $s]; $s delete; return $r }
set many "protein and [resid 5 60] and name N CA C"

#--- the comment, in its two forms
foreach {what c want} {
    "VMD_selection" "# VMD_selection: name CA" "name CA"
    "former keyword, quoted" "  # auto-updating selection: \"name CA\"" "name CA"
    "new keyword, quoted" "# VMD_selection: \"name CA\"" "name CA"
    "quoted regular expressions" "# VMD_selection: name \"N\" \"C.*\"" "name \"N\" \"C.*\""
    "disabled" "## VMD_selection: name CA" ""
    "another comment" "# the selection: name CA" ""
} { check "comment: $what" {[::CVDash::Config::selection_comment $c] eq $want} }

#--- lists on several lines, replaced as a whole
set t [rg sel "# VMD_selection: $many"]
lassign [::CVDash::Config::update_selections $t $m] once w
check "a long list is written on several lines" {[longest $once] < 160 && [llength [split $once \n]] > 12 && $w eq {}}
check "written again: the same text" {[lindex [::CVDash::Config::update_selections $once $m] 0] eq $once}
check "read by the module" {[cvdash config $once] eq "sel" && [near [cvdash value sel] [rgyr $many] 1e-5]}
check "the text as written" {[string match "*# VMD_selection: $many\n*" [cvdash text sel]]}
set t2 [string map {"# VMD_selection: " "# VMD_selection: \n            # another comment\n"} $t]
set t2 [string map [list "# VMD_selection: $many" "# VMD_selection: $many\n            # (a comment between)"] $t]
check "a comment in between" {[string match "*a comment between)\n            atomNumbers \{\n*" [lindex [::CVDash::Config::update_selections $t2 $m] 0]]}
set t3 "    # VMD_selection: name CA\n    atoms \{\n        atomNumbers 1\n    \}"
check "a comment above the group: the group is kept" {[string match "*atoms \{\n        atomNumbers*" [lindex [::CVDash::Config::update_selections $t3 $m] 0]]}
lassign [::CVDash::Config::update_selections [string map [list $many "resname NOSUCH"] $once] $m] none w
check "no atoms: the whole list is kept, with a warning" {[string map [list "resname NOSUCH" $many] $none] eq $once && [llength $w] == 1}
set line [::CVDash::Config::auto_atoms $m "name \"C\[AB\]\" and [resid 10]"]
check "a quoted regular expression is written" {[string match "# VMD_selection: name \"C\\\[AB\\\]\" and [resid 10]\natomNumbers*" $line]}

#--- reference positions of a frame
set ids [::CVDash::Config::atom_line $m "name CA and [resid 5 40]"]
set t "colvar \{\n    name r\n    rmsd \{\n        atoms \{\n            $ids\n        \}\n        # reference positions: frame 3\n        refPositionsFile none.xyz\n    \}\n\}"
check "reference: applied" {[cvdash config $t] eq "r"}
animate goto 3
check "reference: the RMSD is 0 in that frame" {abs([cvdash value r]) < 1e-3}
animate goto 0
check "reference: not in another" {[cvdash value r] > 0.1}
set f [file join [pwd] Colvars_ref_mol${m}_frame3.xyz]
check "reference: an absolute name, all atoms" {[string match "*refPositionsFile $f\n*" [cvdash text r]] && [exec head -n 1 $f] == [molinfo $m get numatoms]}
lassign [::CVDash::Config::update_selections "# reference positions: frame last\nrefPositionsFile a" $m] t4
check "reference: the last frame" {[string match "*_frame9.xyz" $t4]}
lassign [::CVDash::Config::update_selections "# reference positions: frame 77\nrefPositionsFile a" $m] t4 w
check "reference: no such frame: kept, with a warning" {[string match "*\nrefPositionsFile a" $t4] && [string match "*frame \"77\"*10 frames*" $w]}

#--- automatic colvars: inline when short, a file when long
set save $::CVDash::Config::max_echo
set ::CVDash::Config::max_echo 1000000
set inline [dict get [::CVDash::Config::auto_colvars $m] protein_rmsd]
set ::CVDash::Config::max_echo 100
set infile [dict get [::CVDash::Config::auto_colvars $m] protein_rmsd]
set ::CVDash::Config::max_echo $save
check "auto: short positions are inline" {[string match "*refPositions (*" $inline]}
check "auto: long ones are in a file" {[string match "*refPositionsFile *_ref.xyz*" $infile] && ![string match "*refPositions (*" $infile]}
cvdash reset
cvdash config $infile
check "auto: with the file, the RMSD is 0 in frame 0" {abs([cvdash value protein_rmsd]) < 1e-3}
cvdash reset
check "auto: every colvar of the protein is made" {[llength [cvdash auto protein]] == 5}

#--- the temperature
cvdash reset
cv targettemperature 0.0
cvdash config [rg g1 "#" $ids]
check "a default temperature is set" {[cv targettemperature] == 300.0}
cv targettemperature 310.0
cvdash config [rg g2 "#" $ids]
cvdash config [rg g2 "# again" $ids] -replace g2
check "one that was set is kept" {[cv targettemperature] == 310.0}

#--- test loads
cvdash config "harmonic \{\n    name h\n    colvars g1\n    centers 1\n\}"
set before [list [cvdash text] [cvdash list colvars] [cvdash list biases] $::CVDash::Core::serial]
check "try: a good text" {[::CVDash::Core::try_config "[rg x1 "#" $ids]\nharmonic \{\n name hx\n colvars g2 x1\n centers 1 1\n\}"] eq ""}
check "try: a bad one gives the error" {[string match "*x2*" [::CVDash::Core::try_config "[rg x1 "#" $ids]\nharmonic \{\n colvars x2\n centers 1\n\}"]]}
check "try: nothing changed" {[list [cvdash text] [cvdash list colvars] [cvdash list biases] $::CVDash::Core::serial] eq $before}
animate goto 0; set a [cvdash value g2]; animate goto 7; set b [cvdash value g2]
check "try: the colvars used by the test stay active" {$a != $b}
# selections of representations: ranges, and never too long for VMD
check "index selections: ranges" {[::CVDash::Viz::_index_selections {9 3 4 5 5 7}] eq {{index 3 to 5 7 9}}}
set ids {}; for {set i 1} {$i < [molinfo $m get numatoms]} {incr i 2} { lappend ids $i }
set sels [::CVDash::Viz::_index_selections $ids]
set n 0; foreach s $sels { set a [atomselect $m $s]; incr n [$a num]; $a delete }
check "index selections: scattered atoms ([llength $sels] parts)" {$n == [llength $ids] && [::tcl::mathfunc::max {*}[lmap s $sels {string length $s}]] < 5000}
set nrep [molinfo $m get numreps]
::CVDash::Core::apply "colvar \{\n name scattered\n gyration \{\n atoms \{\n [::CVDash::Config::ids_line [lmap i $ids {expr {$i + 1}}]]\n \}\n \}\n\}"
::CVDash::Viz::set_targets scattered {} {}
::CVDash::Viz::show atoms 1; after 300; update
check "a large group is shown without crashing VMD" {[molinfo $m get numreps] == $nrep + [llength $sels]}

done
quit
