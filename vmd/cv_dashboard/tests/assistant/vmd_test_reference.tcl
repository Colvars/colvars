# Apply each example given to the AI assistant (templates/llm_reference*.txt) on
# deca-alanine, and check the "# reference positions: frame N" comments
# Run from this directory: vmd -e vmd_test_reference.tcl   (needs a display, e.g. xvfb-run)
# OPES is skipped unless COLVARS_TEST_OPES is set: with Colvars versions that lack the fix
# for restart frequency 0, it crashes VMD.

# (vmd -e does not set [info script], hence the current directory)
set test_name vmd_test_reference
source [file join [expr { [info script] ne "" ? [file dirname [info script]] : [pwd] }] vmd_common.tcl]

# Indented blocks of a reference file
proc example_blocks { file } {
  set f [open [file join $::dashdir templates $file]]
  fconfigure $f -encoding utf-8
  set blocks [list]
  set current ""
  foreach line [split [read $f] "\n"] {
    if { [string match "    *" $line] } {
      append current [string range $line 4 end] "\n"
    } elseif { $current ne "" } {
      lappend blocks $current
      set current ""
    }
  }
  close $f
  if { $current ne "" } { lappend blocks $current }
  return $blocks
}

# Selections of the examples that do not exist in deca-alanine
# (whole selections, to the end of the line)
set selection_map {
  "VMD_selection: resname LIG and noh\n" "VMD_selection: resid 1 and noh\n"
  "VMD_selection: protein and name CA and within 8 of (resname LIG)\n" "VMD_selection: resid 6 to 10 and name CA\n"
  "VMD_selection: protein and name CA and within 10 of (resname LIG)\n" "VMD_selection: resid 6 to 10 and name CA\n"
  "VMD_selection: lipid and name P\n" "VMD_selection: resid 10 and name CA\n"
  "VMD_selection: protein and noh\n" "VMD_selection: resid 6 to 10 and noh\n"
  {segname P1} {segname BH}
  {psfSegID P1} {psfSegID BH}
}

set files [list llm_reference.txt]
if { [::CVDash::LLM::llm_lepton_available] eq "1" } {
  lappend files llm_reference_lepton.txt
} else {
  puts "Lepton not available: customFunction examples skipped"
}
set blocks [list]
foreach file $files { lappend blocks {*}[example_blocks $file] }

# Colvars first, then biases (which refer to them)
foreach pass { colvar bias } {
  foreach block $blocks {
    set is_colvar [string match "colvar *" $block]
    if { ($pass eq "colvar") != $is_colvar } { continue }
    if { [string match "opes_metad *" $block] && ![info exists env(COLVARS_TEST_OPES)] } {
      puts "skip opes_metad example"
      continue
    }
    regexp {\n\s*name\s+(\S+)} $block match name
    set ::dialogs [list]
    if { [catch { cvdash config [string map $selection_map $block] } err] } { lappend ::dialogs $err }
    set defined [expr { $is_colvar ? [cv list] : [cv list biases] }]
    check "example $pass $name" [list [expr { $name in $defined }] $::dialogs] [list 1 {}]
  }
}

set values [colvar_values]
check_close "rmsd from frame 0 in frame 0" [dict get $values rmsd_backbone] 0.0 1e-5
check_close "phi of residue 5" [dict get $values phi5] -65.12 0.01
check_close "end-to-end distance" [dict get $values d_grid] 14.77 0.01

# Reference positions comment
lassign [::CVDash::Config::update_selections "  # reference positions: frame last\n  refPositionsFile x.xyz\n" $::CVDash::Core::molid] cfg
check "frame last" [string trim [lindex [split $cfg "\n"] 1]] "refPositionsFile [file join [pwd] Colvars_ref_mol0_frame1.xyz]"
set f [open Colvars_ref_mol0_frame1.xyz]
check "XYZ file has all atoms" [gets $f] 104
close $f
lassign [::CVDash::Config::update_selections "  # reference positions: frame 7\n  refPositionsFile x.xyz\n" $::CVDash::Core::molid] cfg warnings
check "missing frame: line kept" [string trim [lindex [split $cfg "\n"] 1]] "refPositionsFile x.xyz"
check_match "missing frame: warning" "*frame \"7\"*2 frames*" $warnings

finish
