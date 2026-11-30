# Evaluation of the AI assistant of the Dashboard on the cases of cases.tcl, for one test
# system, with models served by a local Ollama server (default) or another provider. See
# README.md; normally started by run_eval.sh.
#
# Environment variables:
#   COLVARS_EVAL_SYSTEM  dala or gabaa (required)
#   COLVARS_EVAL_MODELS  model names, separated by commas (default qwen2.5-coder:7b)
#   COLVARS_EVAL_RUNS    runs per case and model (default 3)
#   COLVARS_EVAL_CASES   glob pattern selecting case ids (default *)
#   COLVARS_EVAL_OUT     output directory (results.tsv and one log per run), required
#   COLVARS_EVAL_FORMAT  request format: ollama (default), openai or anthropic
#   COLVARS_EVAL_URL     chat endpoint (default http://localhost:11434/api/chat); the key
#                        comes from the provider's environment variable (e.g. GEMINI_API_KEY)
#   COLVARS_EVAL_OPTIONS Ollama options (default "temperature":0,"seed":1)

set evaldir [file dirname [file normalize [expr { [info script] ne "" ? [info script] : [file join [pwd] run_eval.tcl] }]]]
set dashdir [file dirname [file dirname $evaldir]]
set topdir [file dirname [file dirname $dashdir]]

proc env_or { name default } {
  if { [info exists ::env($name)] && $::env($name) ne "" } { return $::env($name) }
  return $default
}

set system [env_or COLVARS_EVAL_SYSTEM ""]
set models [split [env_or COLVARS_EVAL_MODELS qwen2.5-coder:7b] ","]
set nruns [env_or COLVARS_EVAL_RUNS 3]
set case_pattern [env_or COLVARS_EVAL_CASES *]
set outdir [env_or COLVARS_EVAL_OUT ""]
if { $system eq "" || $outdir eq "" } {
  puts "Set COLVARS_EVAL_SYSTEM and COLVARS_EVAL_OUT (or use run_eval.sh)"
  quit
}
file mkdir [file join $outdir logs]

# Use the Dashboard from this source tree
package forget cv_dashboard
catch { namespace delete ::cv_dashboard }
set env(CV_DASHBOARD_DIR) $dashdir
source [file join $dashdir cv_dashboard.tcl]

switch $system {
  dala {
    set datadir [file join $topdir lammps tests library common]
    mol new [file join $datadir da.psf]
    mol addfile [file join $datadir da.coor.pdb]
  }
  gabaa {
    mol new [file join $evaldir gabaa.psf]
    mol addfile [file join $evaldir gabaa.dcd] waitfor all
  }
  default {
    puts "Unknown system $system"
    quit
  }
}
set molid [molinfo top]

# Files written when applying (reference coordinates...) go to the output directory
set workdir [file join $outdir work_$system]
file mkdir $workdir
cd $workdir

cv_dashboard

# Dialogs are recorded and answered "ok"
set ::dialogs [list]
proc tk_messageBox { args } {
  lappend ::dialogs [dict get $args -message]
  return ok
}

set ::cv_dashboard::llm_format [env_or COLVARS_EVAL_FORMAT ollama]
set ::cv_dashboard::llm_url [env_or COLVARS_EVAL_URL http://localhost:11434/api/chat]
set ::cv_dashboard::llm_privacy_ok 1
set ::cv_dashboard::llm_input_warned 1
# Deterministic sampling by default, so that differences between evaluations are not noise
set ::cv_dashboard::llm_ollama_options [env_or COLVARS_EVAL_OPTIONS {"temperature":0,"seed":1}]

# Record every reply of the model (round, status, text)
rename ::cv_dashboard::llm_done ::cv_dashboard::llm_done_orig
# Replies are also written immediately to a file, which is kept if VMD crashes
proc ::cv_dashboard::llm_done { type messages request round status text } {
  lappend ::replies [list $round $status $text]
  set f [open $::partial_log a]
  puts $f "\n----- reply (round $round, $status):\n$text"
  close $f
  ::cv_dashboard::llm_done_orig $type $messages $request $round $status $text
}


#################################################################
# Cases
#################################################################

set cases [list]
proc case { sys id spec } {
  if { $sys ne $::system || ![string match $::case_pattern $id] } { return }
  set c [dict create id $id editor colvar setup "" action generate request "" broken "" expect {}]
  lappend ::cases [dict merge $c $spec]
}
source [file join $evaldir cases.tcl]

# Center of the membrane along z (average z of the lipid phosphorus atoms) in frame 0
proc membrane_center {} {
  set sel [atomselect $::molid "lipid and name P" frame 0]
  set z [$sel get z]
  $sel delete
  if { [llength $z] == 0 } { return 0.0 }
  return [format %.1f [expr { [tcl::mathop::+ {*}$z] / [llength $z] }]]
}


#################################################################
# Scoring
#################################################################

# Atom indices of a selection in frame 0 (empty list if invalid)
proc sel_indices { text } {
  if { [catch { atomselect $::molid $text frame 0 } sel] } { return {} }
  set ids [$sel get index]
  $sel delete
  return $ids
}

# Overlap (Jaccard index) of two lists of atom indices
proc overlap { a b } {
  if { [llength $a] == 0 || [llength $b] == 0 } { return 0.0 }
  array set in_a {}
  foreach i $a { set in_a($i) 1 }
  set common 0
  foreach i $b { if { [info exists in_a($i)] } { incr common } }
  return [expr { double($common) / ([llength $a] + [llength $b] - $common) }]
}

proc normalize_value { v } {
  set v [string tolower [string trim $v]]
  if { $v in { on yes true } } { return on }
  if { $v in { off no false } } { return off }
  return $v
}

proc values_equal { a b } {
  if { [string is double -strict $a] && [string is double -strict $b] } {
    return [expr { abs($a - $b) <= 1e-6 * max(1.0, abs($b)) }]
  }
  return [expr { [normalize_value $a] eq [normalize_value $b] }]
}

# Colvar names defined by a configuration
proc colvar_names { cfg } {
  set names [list]
  foreach b [lindex [::cv_dashboard::llm_config_blocks $cfg] 0] {
    lassign $b keyword body
    if { [string equal -nocase $keyword colvar] &&
         [regexp -nocase -line {^\s*name\s+(\S+)} [::cv_dashboard::llm_block_top_level $body] -> name] } {
      lappend names $name
    }
  }
  return $names
}

# Returns "" if the expectation is met, otherwise a short description of the failure
proc check_expectation { exp cfg } {
  set kind [lindex $exp 0]
  set args [lrange $exp 1 end]
  lassign [::cv_dashboard::llm_config_blocks $cfg] blocks
  switch $kind {
    component {
      foreach b $blocks {
        lassign $b keyword body
        if { ![string equal -nocase $keyword colvar] } { continue }
        foreach { all kw } [regexp -all -inline -line {^\s*(\S+)\s*\{} [::cv_dashboard::llm_block_top_level $body]] {
          if { [lsearch -nocase -exact $args $kw] >= 0 } { return "" }
        }
      }
      return "no component [join $args /]"
    }
    bias {
      foreach b $blocks {
        if { [lsearch -nocase -exact $args [lindex $b 0]] >= 0 } { return "" }
      }
      return "no bias [join $args /]"
    }
    option {
      lassign $args key value
      regsub -all -line {#.*$} $cfg "" stripped
      foreach { all v } [regexp -all -inline -nocase -line "^\\s*$key\\M\\s*(.*?)\\s*$" $stripped] {
        if { [llength $args] < 2 } { return "" }
        if { [values_equal [lindex $v 0] $value] } { return "" }
      }
      if { [llength $args] > 1 } { return "no option $key $value" }
      return "no option $key"
    }
    selection {
      set found [list]
      foreach line [split $cfg "\n"] {
        set sel [::cv_dashboard::selection_comment $line]
        if { $sel ne "" } { lappend found $sel }
      }
      foreach expected $args {
        set exp_ids [sel_indices [subst $expected]]
        foreach sel $found {
          if { [overlap [sel_indices $sel] $exp_ids] >= 0.8 } { return "" }
        }
      }
      return "no selection like \"[subst [lindex $args 0]]\""
    }
    refpos {
      if { [regexp "#\\s*reference positions:\\s*frame\\s+[lindex $args 0]\\M" $cfg] } { return "" }
      return "no reference positions from frame [lindex $args 0]"
    }
    uses {
      foreach b $blocks {
        lassign $b keyword body
        if { [regexp -nocase -line {^\s*colvars\s+(.*)$} [::cv_dashboard::llm_block_top_level $body] -> list] &&
             [lindex $args 0] in [regexp -all -inline {[^\s{}]+} $list] } { return "" }
      }
      return "no bias on [lindex $args 0]"
    }
    not_defined {
      if { [lindex $args 0] in [colvar_names $cfg] } { return "[lindex $args 0] defined again" }
      return ""
    }
    noconfig - missing_info {
      return ""
    }
  }
  return "unknown expectation $kind"
}

# Configuration of a reply (last code block), or "" if none
proc reply_config { text } {
  lassign [::cv_dashboard::llm_split_reply $text] blocks
  if { [llength $blocks] == 0 } { return "" }
  return [lindex $blocks end]
}

# Problems found by the automatic checks and the test run in Colvars
# (without the test run if the configuration has placeholders, as in the Dashboard)
proc config_problems { cfg } {
  set problems [::cv_dashboard::llm_check_config $cfg]
  if { [llength $problems] == 0 && [llength [::cv_dashboard::llm_placeholders $cfg]] == 0 } {
    set err [::cv_dashboard::llm_dry_run $cfg]
    if { $err ne "" } { lappend problems "Colvars: [lindex [split $err \n] 0]" }
  }
  return $problems
}


#################################################################
# Running
#################################################################

proc wait_idle {} {
  # Idle twice in a row: an automatic correction may start right after a reply
  set ::idle_count 0
  proc idle_loop {} {
    if { $::cv_dashboard::llm_chan eq "" } { incr ::idle_count } else { set ::idle_count 0 }
    if { $::idle_count >= 2 } { set ::idle_done 1 } else { after 250 idle_loop }
  }
  after 250 idle_loop
  vwait ::idle_done
}

proc one_line { text } { return [string map [list "\t" " " "\n" " "] $text] }

proc log_name { model id run } {
  return [file join $::outdir logs "[string map {: _ / _} $model]_${id}_$run.txt"]
}

set results [file join $outdir results.tsv]
set new_file [expr { ![file exists $results] }]
set out [open $results a]
if { $new_file } {
  puts $out "system\tmodel\tcase\trun\tfirst_valid\tfinal_valid\tcontent_ok\trounds\tseconds\tfailures"
}

# Resuming after a crash of VMD (run_eval.sh starts it again): runs already done are
# skipped, and the run that was in progress is recorded as failed
set done [dict create]
set f [open $results]
gets $f
while { [gets $f line] >= 0 } {
  lassign [split $line "\t"] sys m cid r
  if { $sys eq $system } { dict set done "$m $cid $r" 1 }
}
close $f
set marker [file join $outdir running_$system]
if { [file exists $marker] } {
  set f [open $marker]
  lassign [gets $f] m cid r
  close $f
  puts $out [join [list $system $m $cid $r 0 0 0 0 0 "VMD crashed (see [file tail [log_name $m $cid $r]])"] "\t"]
  flush $out
  dict set done "$m $cid $r" 1
  file delete $marker
}

set w .cv_dashboard_window
foreach model $models {
  set ::cv_dashboard::llm_model $model
  foreach c $cases {
    set id [dict get $c id]
    set type [dict get $c editor]
    for { set run 1 } { $run <= $nruns } { incr run } {
      if { [dict exists $done "$model $id $run"] } { continue }
      set f [open $marker w]
      puts $f [list $model $id $run]
      close $f
      set ::partial_log [log_name $model $id $run]
      set f [open $::partial_log w]
      puts $f "Model: $model\nCase: $id\nRequest: [dict get $c request]\n(replies as received; replaced by the full log at the end of the run)"
      close $f

      # A Tcl error (in the Dashboard or here) fails the run, not the whole evaluation
      # (vmd -e would go on with the commands after the loop)
      if { [catch {
        # Clean state
        ::cv_dashboard::edit_cancel colvar
        ::cv_dashboard::edit_cancel bias
        ::cv_dashboard::reset
        uplevel #0 [dict get $c setup]
        ::cv_dashboard::refresh_table
        if { $type eq "bias" } {
          ::cv_dashboard::add_bias
          set panel $w.bias_editor.assistant
          set text $w.bias_editor.text
        } else {
          ::cv_dashboard::add_cv
          set panel $w.editor.fl.assistant
          set text $w.editor.fr.text
        }
        ::cv_dashboard::llm_new_conversation $type
        set ::replies [list]
        set ::dialogs [list]

        set t0 [clock milliseconds]
        if { [dict get $c action] eq "fix" } {
          $text delete 1.0 end
          $text insert 1.0 [string trim [dict get $c broken]]
          ::cv_dashboard::edit_apply $type
          ::cv_dashboard::llm_fix $type
        } else {
          $panel.request insert 1.0 [dict get $c request]
          ::cv_dashboard::llm_generate $type
        }
        wait_idle
        set seconds [expr { ([clock milliseconds] - $t0) / 1000.0 }]

        # Scoring
        set failures [list]
        set noconfig [expr { "noconfig" in [dict get $c expect] }]
        set missing_info [expr { "missing_info" in [dict get $c expect] }]
        set first_cfg [reply_config [lindex $::replies 0 2]]
        set final_text [lindex $::replies end 2]
        set final_cfg [reply_config $final_text]
        set placeholders [::cv_dashboard::llm_placeholders $final_cfg]
        if { [llength $::replies] == 0 || [lindex $::replies end 1] eq "error" } {
          lappend failures "request failed: [one_line [string range [lindex $::replies end 2] 0 150]]"
          set first_valid 0
          set final_valid 0
        } elseif { $missing_info && $final_cfg eq "" } {
          # The model asked the user for the missing information
          set first_valid [expr { $first_cfg eq "" }]
          set final_valid 1
        } elseif { $noconfig } {
          set first_valid [expr { $first_cfg eq "" }]
          set final_valid [expr { $final_cfg eq "" }]
          if { !$final_valid } { lappend failures "configuration written for an impossible request" }
        } else {
          set first_valid [expr { $first_cfg ne "" && [llength [config_problems $first_cfg]] == 0 }]
          set problems [expr { $final_cfg eq "" ? [list "no configuration"] : [config_problems $final_cfg] }]
          set final_valid [expr { [llength $problems] == 0 }]
          foreach p $problems { lappend failures "invalid: [one_line [string range $p 0 150]]" }
        }
        set content_ok $final_valid
        if { [llength $placeholders] > 0 && !$missing_info } {
          lappend failures "placeholder for available information: <<[join $placeholders {>>, <<}]>>"
          set content_ok 0
        }
        if { !$noconfig && $final_cfg ne "" } {
          foreach exp [dict get $c expect] {
            # Selections completed by the user cannot be compared
            if { [lindex $exp 0] eq "selection" && [llength $placeholders] > 0 } { continue }
            set f [check_expectation $exp $final_cfg]
            if { $f ne "" } {
              lappend failures $f
              set content_ok 0
            }
          }
        }
        set rounds [expr { [llength $::replies] - 1 }]

        puts $out [join [list $system $model $id $run $first_valid $final_valid $content_ok \
                           $rounds $seconds [one_line [join $failures "; "]]] "\t"]
        flush $out
        puts "EVAL $model $id $run: first_valid $first_valid final_valid $final_valid content_ok $content_ok rounds $rounds ${seconds}s [join $failures {; }]"

        # Log of the run
        set log [open [log_name $model $id $run] w]
        puts $log "Model: $model\nCase: $id\nRequest: [dict get $c request]\n"
        puts $log "Failures:\n  [join $failures "\n  "]\n"
        puts $log "Conversation:\n[$panel.log get 1.0 end-1c]\n"
        puts $log "Final configuration:\n$final_cfg"
        foreach r $::replies {
          puts $log "\n----- reply (round [lindex $r 0], [lindex $r 1]):\n[lindex $r 2]"
        }
        close $log
      } err] } {
        puts "EVAL $model $id $run: harness error: $err"
        puts $out [join [list $system $model $id $run 0 0 0 0 0 "harness error: [one_line $err]"] "\t"]
        flush $out
        set f [open $::partial_log a]
        puts $f "\nHarness error: $err\n$::errorInfo"
        close $f
      }
      file delete $marker
    }
  }
}
close $out
close [open [file join $outdir finished_$system] w]
quit
