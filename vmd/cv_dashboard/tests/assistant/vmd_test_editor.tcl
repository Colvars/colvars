# Editor with the AI assistant: replacing existing objects on Apply, restoring them
# after an error, sending the error to the assistant ("Fix error"), and the generated
# configuration replacing the editor text. The language model is mock_llm_server.py.
# Run from this directory: vmd -e vmd_test_editor.tcl   (needs a display, e.g. xvfb-run)

# (vmd -e does not set [info script], hence the current directory)
set test_name vmd_test_editor
source [file join [expr { [info script] ne "" ? [file dirname [info script]] : [pwd] }] vmd_common.tcl]

set base [start_mock_server]
set ::CVDash::LLM::llm_format anthropic
set ::CVDash::LLM::llm_url $base/vmd/v1/messages
set ::CVDash::LLM::llm_model test-model

set editor .cvdash.editor
set panel $editor.main.l.nb.ai
set text $editor.main.r.t

proc open_new { {kind colvar} } {
  ::CVDash::Editor::open new $kind [expr { $kind eq "colvar" ? [::CVDash::Config::new_colvar_text] : [::CVDash::GUI::_new_bias_text] }]
}
proc apply_editor {} { ::CVDash::Editor::apply 1 }
# (without the question about changes that were not applied)
proc close_editor {} { destroy $::editor }

# Distance between the CA atoms of residues 1 and r2
proc distance_cfg { name r2 { component distance } } {
  return "colvar {
    name $name
    $component {
        group1 {
            # VMD_selection: resid 1 and name CA
            atomNumbers 1
        }
        group2 {
            # VMD_selection: resid $r2 and name CA
            atomNumbers 1
        }
    }
}
"
}

proc set_editor_text { text } {
  $::text delete 1.0 end
  $::text insert 1.0 $text
}

proc rounded_values {} {
  return [dict map { k v } [colvar_values] { format %.2f $v }]
}

cvdash config "[distance_cfg d 5]
harmonic {
    name restr
    colvars d
    centers 5.0
    forceConstant 10.0
}
"
check "initial state" [list [rounded_values] [cv list biases]] {{d 6.38} restr}

# A new editor redefines the existing colvar d: replaced after confirmation, bias kept
open_new

# Hint in the empty request box, hidden while it has the focus or contains text
proc hint_shown {} { return [expr { [winfo manager $::panel.hint] eq "place" }] }
check "hint: empty" [hint_shown] 1
::CVDash::LLM::llm_update_hint $panel 1
check "hint: focused" [hint_shown] 0
::CVDash::LLM::llm_update_hint $panel 0
$panel.request insert 1.0 "text"
update
check "hint: text inserted" [hint_shown] 0
$panel.request delete 1.0 end
update
check "hint: emptied" [hint_shown] 1
set_editor_text "[distance_cfg d 10]\n[distance_cfg e 3]"
set ::dialogs [list]
apply_editor
check "replace: confirmation asked" [lindex $::dialogs 0] "The text defines existing objects again: d. Replace them?"
check "replace: result" [list [rounded_values] [cv list biases] [winfo exists $editor]] \
  {{d 14.77 e 5.70} restr 0}

# Cancelling the confirmation changes nothing and keeps the editor open
open_new
set_editor_text [distance_cfg d 2]
set ::dialog_answer cancel
apply_editor
set ::dialog_answer ok
check "cancel: unchanged" [list [rounded_values] [cv list biases] [winfo exists $editor]] \
  {{d 14.77 e 5.70} restr 1}
close_editor

# An invalid redefinition: d and its bias are restored, the error is kept for the assistant
open_new
set_editor_text [distance_cfg d 2 distanze]
apply_editor
check "error: objects restored" [list [dict get [rounded_values] d] [cv list biases]] {14.77 restr}
check_match "error: message kept" "*no valid components*" $::CVDash::LLM::llm_apply_error
check "error: Fix button enabled" [$panel.fix cget -state] normal

# Fix error: the error and the editor text are sent, the reply replaces the editor text
::CVDash::LLM::llm_fix
wait_request
set f [open $::mock_log]
fconfigure $f -encoding utf-8
set request [::CVDash::LLM::json_decode [lindex [split [string trim [read $f]] "\n"] end]]; list
close $f; list
set sent [dict get [lindex [dict get $request body messages] end] content]; list
check_match "fix: error sent" "*# Error*no valid components*" $sent
check_match "fix: editor text sent" "*distanze*" $sent
check_match "fix: editing context sent" "*opened to create new objects*" $sent
check_match "fix: request" "*# Request\nCorrect the configuration*" $sent
check "fix: error cleared" [list $::CVDash::LLM::llm_apply_error [$panel.fix cget -state]] {{} disabled}
check_match "fix: editor replaced" "colvar \{\n    name end_to_end*" [$text get 1.0 end]

# Conversation log: Apply error, request, reply text and a placeholder for the config
set log [$panel.log get 1.0 end-1c]
check_match "log: apply error" "*\nApply failed:\n*no valid components*" $log
check_match "log: request" "*\nYou\nCorrect the configuration so that it applies without this error.\n*" $log
check_match "log: reply" "*\nAssistant\nHere is the colvar:*Distance between the CA atoms*" $log
check_match "log: placeholder" "*\\\[configuration placed in the editor, * lines\\\]\n" $log
check "log: config not shown" [expr { [string first "name end_to_end" $log] < 0 }] 1
check "log: request box cleared" [$panel.request get 1.0 end-1c] ""

# Keys are never written: neither in a session nor in the preferences
set ::CVDash::LLM::llm_key SECRETKEY
cvdash session save s.cvdash
set f [open s.cvdash rb]; set raw [read $f]; close $f
catch { set raw [zlib gunzip $raw] }
check "key: not in the preferences nor the session" [list [string match *SECRETKEY* $raw] \
  [lsearch -regexp [dict keys $::CVDash::Prefs::keys] {llm|api|^key}]] {0 -1}
set ::CVDash::LLM::llm_key ""

# The last request can be shown in full
set shown [::CVDash::LLM::llm_format_prompt $::CVDash::LLM::llm_last_request]
check_match "prompt: header" "Request sent on * to $base/vmd/v1/messages\nModel: test-model*" $shown
check_match "prompt: system prompt" "*========== System prompt ==========\n\nYou are the configuration assistant*" $shown
check_match "prompt: message with the error" "*========== Message 1: user ==========*# Error*no valid components*" $shown
check_match "prompt: reply" "*========== Reply (ok) ==========\n\nHere is the colvar:*" $shown
::CVDash::LLM::llm_show_prompt
check "prompt: window" [string trim [.cvdash.prompt.text get 1.0 end]] [string trim $shown]
destroy .cvdash.prompt

# A failed request is logged and the request text is given back
set ::CVDash::LLM::llm_url $base/err/v1/messages
$panel.request insert 1.0 "Add a harmonic restraint"
set ::dialogs [list]
::CVDash::LLM::llm_generate
wait_request
set ::CVDash::LLM::llm_url $base/vmd/v1/messages
check_match "log: request failed" "*\nRequest failed: *\n" [$panel.log get 1.0 end-1c]
check "failure: request restored" [$panel.request get 1.0 end-1c] "Add a harmonic restraint"
check "failure: dialog" [llength $::dialogs] 1
$panel.request delete 1.0 end

# While a request runs, the status shows the elapsed time (/slow replies after 5 s)
set ::CVDash::LLM::llm_format openai
set ::CVDash::LLM::llm_url $base/slow/v1/chat/completions
$panel.request insert 1.0 "Slow request"
::CVDash::LLM::llm_generate
after 2500 { set ::waited 1 }
vwait ::waited
check_match "slow: elapsed time" "Waiting for test-model... ? s" [$panel.status cget -text]
wait_request
check "slow: timer stopped" $::CVDash::LLM::llm_tick_id ""
check "slow: status updated" [string match "Waiting*" [$panel.status cget -text]] 0
set ::CVDash::LLM::llm_format anthropic
set ::CVDash::LLM::llm_url $base/vmd/v1/messages

# Automatic check: the mistakes are sent back and the corrected configuration is used
::CVDash::LLM::llm_new_conversation
set ::CVDash::LLM::llm_url $base/fixme/v1/messages
$panel.request insert 1.0 "End-to-end distance"
::CVDash::LLM::llm_generate
wait_request
after 300 { set ::waited 1 }
vwait ::waited
wait_request
set ::CVDash::LLM::llm_url $base/vmd/v1/messages
set log [$panel.log get 1.0 end-1c]
check_match "check: problems logged" "*Automatic check: 2 problem(s) found*(1 of 2)*\"bias*resname LIG*matches no atoms*" $log
set f [open $::mock_log]
fconfigure $f -encoding utf-8
set request [::CVDash::LLM::json_decode [lindex [split [string trim [read $f]] "\n"] end]]; list
close $f; list
set sent [dict get [lindex [dict get $request body messages] end] content]; list
check_match "check: problems sent" "# Problems found by the Dashboard*bias*resname LIG*" $sent
check_match "check: corrected config used" "*resid 10 and name CA*" [$text get 1.0 end]
check "check: no bias block left" [string match "*bias \{*" [$text get 1.0 end]] 0
check "check: no remaining problems" [string match "*problems remain*" $log] 0

# Test run in Colvars: errors that only Colvars detects are sent back; existing objects
# (including end_to_end, defined again by the reply) are not affected
::CVDash::LLM::llm_new_conversation
set cvs_before [lsort [cv list]]
set biases_before [lsort [cv list biases]]
set ::CVDash::LLM::llm_url $base/dryrun/v1/messages
$panel.request insert 1.0 "End-to-end distance"
::CVDash::LLM::llm_generate
wait_request
after 300 { set ::waited 1 }
vwait ::waited
wait_request
set ::CVDash::LLM::llm_url $base/vmd/v1/messages
set log [$panel.log get 1.0 end-1c]
check_match "dry run: error logged" "*(1 of 2):\n- Colvars reported an error*no valid components*" $log
check "dry run: log shortened" [string match "*gspath*" $log] 0
check "dry run: suffix removed" [string match "*__dryrun*" $log] 0
check "dry run: corrected" [string match "*problems remain*" $log] 0
check "dry run: objects unchanged" [list [lsort [cv list]] [lsort [cv list biases]]] \
  [list $cvs_before $biases_before]
check "empty terms" [::CVDash::LLM::llm_empty_selection_terms "water and name OW or resname ALA"] {water {name OW}}
check "empty terms: not analyzed with parentheses" [::CVDash::LLM::llm_empty_selection_terms "(water)"] {}
check_match "empty selection message" "*no atoms at all matching: \"water\"*tell the user*" \
  [lindex [::CVDash::LLM::llm_check_config [string map {"resid 10 and name CA" "water and name OH2"} [distance_cfg w 10]]] 0]
# Long lists of atom numbers are written on several lines, and replaced again as a whole
proc substituted { text } { lindex [::CVDash::Config::update_selections $text $::CVDash::Core::molid] 0 }
set rg_cfg "colvar {\n    name rg_bb\n    gyration {\n        atoms {\n            # VMD_selection: name N CA C\n            atomNumbers 1\n        }\n    }\n}\n"
set once [substituted $rg_cfg]
check_match "atom list on several lines" "*atomNumbers \{\n                1 *\n            \}\n*" $once
check "no long lines" [expr { [tcl::mathfunc::max {*}[lmap l [split $once \n] { string length $l }]] < 120 }] 1
check "substituted again: same text" [string trimright [substituted $once]] [string trimright $once]
# The former keyword of the special comment is still recognized
set old_marker [string map {"# VMD_selection:" "# auto-updating selection:"} $rg_cfg]
check "former keyword: same substitution" [substituted $old_marker] \
  [string map {"# VMD_selection:" "# auto-updating selection:"} $once]
# Older form, with the selection in quotes; quoted regular expressions in selections
set quoted [string map {"# VMD_selection: name N CA C" "# VMD_selection: \"name N CA C\""} $rg_cfg]
check "quoted selection: same atoms" [substituted $quoted] \
  [string map {"# VMD_selection: name N CA C" "# VMD_selection: \"name N CA C\""} $once]
set regex_cfg [string map {"name N CA C" "name \"N\" \"C\[A\]?\""} $rg_cfg]
check "regular expression: same atoms" [substituted $regex_cfg] \
  [string map {"name N CA C" "name \"N\" \"C\[A\]?\""} $once]
check "regular expression: check passes" [::CVDash::LLM::llm_check_config $regex_cfg] {}
cvdash config $once
set bb [atomselect top "name N CA C"]
check_close "atom list read by Colvars" [cv colvar rg_bb value] [measure rgyr $bb] 1e-6
$bb delete
cvdash delete rg_bb

check "dry run: direct test" [::CVDash::LLM::llm_dry_run [distance_cfg end_to_end 10]] ""
check "dry run: objects unchanged after direct test" [lsort [cv list]] $cvs_before

::CVDash::LLM::llm_new_conversation
set log [$panel.log get 1.0 end-1c]
check "new conversation: only the introduction in the log" \
  [list [string match "Describe the colvars*" $log] [regexp {\n(You|Assistant|Apply failed:)\n} $log]] {1 0}
apply_editor
check "fix: applied" [dict get [rounded_values] end_to_end] 14.77

# Editing an existing colvar: the context says that it is replaced on Apply
::CVDash::Editor::open objects e
check_match "edit: context" "*opened on existing objects*colvar e*" [::CVDash::LLM::llm_editing_context]
check "edit: existing objects are not a template" $::CVDash::LLM::llm_template ""
close_editor

# The starting template of a new editor is not sent; once edited, the text is sent
proc sent_editor_state {} {
  $::panel.request insert 1.0 "Distance between residues 1 and 10"
  ::CVDash::LLM::llm_generate
  wait_request
  set content [lindex [dict get $::CVDash::LLM::llm_last_request messages] end 1]
  if { [string match "*The editor is currently empty.*" $content] } { return empty }
  if { [string match "*Current editor content:*" $content] } { return content }
  return unknown
}
open_new
::CVDash::LLM::llm_new_conversation
set template [$text get 1.0 end-1c]
check "template: recorded" [expr { $template ne "" && $template eq $::CVDash::LLM::llm_template }] 1
check "template: colvar template not sent" [sent_editor_state] empty
set_editor_text "$template\n# edited"
check "template: edited template sent" [sent_editor_state] content
close_editor

open_new bias
check "template: bias template not sent" [sent_editor_state] empty
close_editor

# Placeholders: shown to the user (not sent back to the model), no test run, Apply refused
open_new
::CVDash::LLM::llm_new_conversation
set ::CVDash::LLM::llm_url $base/placeholder/v1/messages
$panel.request insert 1.0 "Distance of residue 1 from a plane"
::CVDash::LLM::llm_generate
wait_request
set ::CVDash::LLM::llm_url $base/vmd/v1/messages
check "placeholder: no correction round" [dict get $::CVDash::LLM::llm_last_request round] 0
check_match "placeholder: logged" "*1 placeholder(s) to replace before Apply: <<z of the reference plane>>*" \
  [$panel.log get 1.0 end-1c]
check "placeholder: highlighted" [$text get {*}[$text tag ranges placeholder]] \
  "<<z of the reference plane>>"
check_match "placeholder: status" "*replace the highlighted placeholders*" [$panel.status cget -text]
set cvs_before [lsort [cv list]]
apply_editor
check_match "placeholder: Apply refused" "Replace the placeholders*" $::CVDash::Editor::E(msg)
check "placeholder: nothing applied" [list [lsort [cv list]] [winfo exists $editor]] [list $cvs_before 1]
close_editor

finish
