#################################################################
# AI assistant: window parts (see llm.tcl)
#################################################################

namespace eval ::CVDash::LLM {
  variable llm_f   .cvdash.editor.main.l.nb.ai   ;# assistant panel of the editor
  variable llm_text .cvdash.editor.main.r.t      ;# text of the editor
  variable llm_tab .cvdash.settings.f.ai.box     ;# settings, in the Settings dialog
  variable llm_prompt_window .cvdash.prompt
}


#################################################################
# Assistant panel in editor windows
#################################################################

# Create the assistant panel in frame f, a page of the side panel of the editor
# The conversation is shown in a scrolling log above the request box
proc ::CVDash::LLM::llm_panel { f } {
  variable llm_f $f
  tk::text $f.log -height 12 -width 34 -wrap word -font CvdUISmall -relief solid \
    -borderwidth 1 -background "#fbfbfc" -foreground "#1f2937" -state disabled -cursor arrow \
    -highlightthickness 0 -yscrollcommand [list $f.logsb set] -padx 4 -pady 2
  ttk::scrollbar $f.logsb -orient vertical -command [list $f.log yview]
  $f.log tag configure user_label -font CvdUIBold -foreground "#1d4ed8" -spacing1 6
  $f.log tag configure user -background "#dde6f5" -lmargin1 8 -lmargin2 8 -rmargin 4
  $f.log tag configure assistant_label -font CvdUIBold -foreground "#0f766e" -spacing1 6
  $f.log tag configure assistant -lmargin1 8 -lmargin2 8 -rmargin 4
  $f.log tag configure config -foreground "#0f766e" -lmargin1 8 -lmargin2 8
  $f.log tag configure system -foreground "#6b7280" -spacing1 4 -lmargin1 0 -lmargin2 8
  # Formatted replies (see llm_markdown); later tags have precedence
  $f.log tag configure md_bullet -lmargin1 12 -lmargin2 24
  $f.log tag configure md_bullet2 -lmargin1 26 -lmargin2 38
  $f.log tag configure md_heading -font CvdUISmallBold -spacing1 4
  $f.log tag configure md_bold -font CvdUISmallBold
  $f.log tag configure md_italic -font CvdUISmallItalic
  $f.log tag configure md_code -font CvdMonoSmall -background "#eceff3"
  $f.log tag raise sel
  # Allow selecting and copying text from the read-only log
  bind $f.log <1> [list focus $f.log]

  tk::text $f.request -height 4 -width 34 -wrap word -undo 1 -background white -foreground "#1f2937" \
    -insertbackground "#111827" -font CvdUI -relief solid -borderwidth 1 -highlightthickness 0
  # Enter sends, Shift+Enter starts a new line (the text widget's own binding).
  # Ctrl+Enter applies and closes in the rest of the editor: not from here,
  # where it could be meant to send. (The button is disabled while a request
  # runs: the next one stays in the box.)
  foreach k {Return KP_Enter} {
    bind $f.request <$k> "$f.generate invoke; break"
    bind $f.request <Shift-$k> { tk::TextInsert %W "\n"; %W see insert; break }
    bind $f.request <$::CVDash::GUI::mod-$k> "::CVDash::LLM::llm_key_reminder; break"
  }
  bind $f.request <Tab> "focus \[tk_focusNext %W\]; break"
  # Hint shown over the request box while it is empty and not focused
  ttk::label $f.hint -foreground "#6b7280" -background white -font CvdUI -justify left \
    -text "Describe the colvars or biases you want.\nEnter sends, Shift+Enter starts a new line."
  bind $f.hint <1> [list focus $f.request]
  bind $f.request <FocusIn> [list ::CVDash::LLM::llm_update_hint $f 1]
  bind $f.request <FocusOut> [list ::CVDash::LLM::llm_update_hint $f 0]
  bind $f.request <<Modified>> [list ::CVDash::LLM::llm_update_hint $f]
  bind $f.request <Configure> "$f.hint configure -wraplength \[expr {%w - 12}\]"

  ttk::button $f.generate -text "Send" -command ::CVDash::LLM::llm_generate
  ::CVDash::Tip::add $f.generate "Send the request (Enter in the box): the reply replaces the text of the editor.\nNothing is applied before you press Apply."
  ttk::button $f.fix -text "Fix error" -state disabled -command ::CVDash::LLM::llm_fix
  ::CVDash::Tip::add $f.fix "Ask the model to correct the error of the last Apply"
  ttk::button $f.cancel -text "Stop" -command ::CVDash::LLM::llm_cancel -state disabled
  ttk::button $f.new -text "New conversation" -command ::CVDash::LLM::llm_new_conversation
  ttk::button $f.prompt -text "Show prompt" -command ::CVDash::LLM::llm_show_prompt
  ::CVDash::Tip::add $f.prompt "The last request in full, as sent to the model"
  # (a fixed width: a long message is wrapped, and does not widen the panel)
  ttk::label $f.status -style CvdMuted.TLabel -justify left -text "" -width 20
  bind $f.status <Configure> {%W configure -wraplength %w}

  grid $f.log -row 0 -column 0 -columnspan 3 -sticky nsew
  grid $f.logsb -row 0 -column 3 -sticky ns
  grid $f.request -row 1 -column 0 -columnspan 4 -sticky ew -pady {4 0}
  grid $f.generate $f.fix $f.cancel -row 2 -sticky ew -pady {4 0}
  grid configure $f.cancel -columnspan 2
  grid $f.new -row 3 -column 0 -columnspan 2 -sticky ew -pady {4 0}
  grid $f.prompt -row 3 -column 2 -columnspan 2 -sticky ew -pady {4 0}
  ttk::button $f.settings -text "Settings…" \
    -command {::CVDash::GUI::settings_dialog $::CVDash::Editor::w}
  ::CVDash::Tip::add $f.settings "The provider, the model and the API key of the assistant"
  grid $f.status -row 4 -column 0 -columnspan 2 -sticky ew -pady {4 0}
  grid $f.settings -row 4 -column 2 -columnspan 2 -sticky new -pady {4 0}
  llm_update_hint $f
  grid columnconfigure $f {0 1 2} -weight 1 -uniform buttons
  grid rowconfigure $f 0 -weight 1
  llm_reset
}


# New conversation when the editor opens on other objects. template: the starting text of
# a new object, which is not sent to the model ("" for existing objects)
proc ::CVDash::LLM::llm_reset { { template "" } } {
  variable llm_f
  if { ![winfo exists $llm_f] } { return }
  # A reply to the request of the previous text must not replace the new one
  if { $::CVDash::LLM::llm_chan ne "" && !$::CVDash::LLM::llm_test_running } { llm_cancel }
  set ::CVDash::LLM::llm_template $template
  set ::CVDash::LLM::llm_history [list]
  set ::CVDash::LLM::llm_apply_error ""
  $llm_f.fix configure -state disabled
  llm_clear_log
  llm_idle_status
}


# Status of the panel before the first request: the model, and how to give an API key if
# one is needed (also when the settings change)
proc ::CVDash::LLM::llm_idle_status { args } {
  if { $::CVDash::LLM::llm_chan ne "" || [llength $::CVDash::LLM::llm_history] } { return }
  set model $::CVDash::LLM::llm_model
  set text "Model: [expr { $model eq "" ? "none" : $model }]"
  set hint [llm_key_hint]
  if { $hint ne "" } { append text "\n$hint" }
  llm_status $text
}


proc ::CVDash::LLM::llm_key_reminder { } {
  if { $::CVDash::LLM::llm_chan ne "" } { return }
  llm_status "Enter sends the request. $::CVDash::GUI::modlabel+Enter applies and closes, from the configuration."
}


# Show the hint in the request box of panel f only when it is empty and not focused
# focused: 1 or 0 when called on focus events, otherwise taken from the current focus
proc ::CVDash::LLM::llm_update_hint { f { focused "" } } {
  if { ![winfo exists $f.request] } { return }
  # Reset the flag so that the next change generates <<Modified>> again
  $f.request edit modified 0
  if { $focused eq "" } { set focused [expr { [focus] eq "$f.request" }] }
  if { !$focused && [$f.request get 1.0 end-1c] eq "" } {
    place $f.hint -in $f.request -x 4 -y 2
  } else {
    place forget $f.hint
  }
}


proc ::CVDash::LLM::llm_status { msg } {
  set f $::CVDash::LLM::llm_f
  if { [winfo exists $f] } { $f.status configure -text $msg }
}


# Append a message to the conversation log
# role: user, assistant, config (placeholder for a configuration placed in the editor),
# or system (status and error events)
proc ::CVDash::LLM::llm_log { role text } {
  set log $::CVDash::LLM::llm_f.log
  if { ![winfo exists $log] } { return }
  set text [string trim $text]
  $log configure -state normal
  set start [expr { [$log index end-1c] eq "1.0" ? "" : "\n" }]
  switch $role {
    user {
      $log insert end "${start}You\n" user_label "$text\n" user
    }
    assistant {
      $log insert end "${start}Assistant\n" assistant_label
      if { $text ne "" } {
        # Whatever happens with the formatting, the text must be shown
        if { [catch { llm_markdown $text } pieces] } { set pieces [list $text {}] }
        foreach { piece styles } $pieces {
          $log insert end $piece [concat assistant [lmap s $styles { string cat md_ $s }]]
        }
        $log insert end "\n" assistant
      }
    }
    config {
      $log insert end "$text\n" config
    }
    system {
      $log insert end "$start$text\n" system
    }
  }
  $log configure -state disabled
  $log see end
}


proc ::CVDash::LLM::llm_clear_log { } {
  set log $::CVDash::LLM::llm_f.log
  if { ![winfo exists $log] } { return }
  $log configure -state normal
  $log delete 1.0 end
  $log configure -state disabled
  llm_log system "Describe the colvars or biases you want in plain language, for example: \"distance between the\
centers of mass of the ligand and of residues 45 to 60\". The reply replaces the text of the editor: check it, then\
press Apply.\nEach request includes a summary of the molecule and the current configuration: they are sent to the\
provider chosen in the settings."
}


# Text of a recorded request (see llm_dispatch): everything sent to the model, and its reply
proc ::CVDash::LLM::llm_format_prompt { req } {
  set chars [string length [dict get $req system]]
  foreach m [dict get $req messages] { incr chars [string length [lindex $m 1]] }
  set text "Request sent on [dict get $req time] to [dict get $req url]\n"
  append text "Model: [dict get $req model] (API format: [dict get $req format])\n"
  if { [dict get $req round] > 0 } {
    append text "Automatic correction round [dict get $req round]\n"
  }
  append text "Size: $chars characters (about [llm_estimate_tokens $chars] tokens)\n"
  append text "The API key and HTTP headers are not shown.\n"
  append text "\n========== System prompt ==========\n\n[dict get $req system]\n"
  set i 0
  foreach m [dict get $req messages] {
    lassign $m role content
    append text "\n========== Message [incr i]: $role ==========\n\n$content\n"
  }
  if { [dict get $req status] eq "" } {
    append text "\n========== Reply: not received yet ==========\n"
  } else {
    append text "\n========== Reply ([dict get $req status]) ==========\n\n[dict get $req reply]\n"
  }
  return $text
}


# Window showing the last request of an editor's assistant, for transparency and debugging
proc ::CVDash::LLM::llm_show_prompt { } {
  set w $::CVDash::LLM::llm_prompt_window
  if { $::CVDash::LLM::llm_last_request eq "" } {
    tk_messageBox -icon info -title "Colvars Dashboard: AI assistant" \
      -parent [winfo toplevel $::CVDash::LLM::llm_f] \
      -message "No request was sent yet."
    return
  }
  set text [llm_format_prompt $::CVDash::LLM::llm_last_request]
  if { ![winfo exists $w] } {
    toplevel $w
    tk::text $w.text -width 100 -height 40 -wrap word -font TkFixedFont \
      -yscrollcommand [list $w.sb set] -background white
    ttk::scrollbar $w.sb -orient vertical -command [list $w.text yview]
    # Read-only, but text can be selected and copied
    bind $w.text <1> [list focus $w.text]
    # Ctrl+A selects all (instead of the default Emacs-style move to line start)
    foreach seq { <Control-a> <Control-A> } {
      bind $w.text $seq { %W tag add sel 1.0 end-1c; break }
    }
    ttk::button $w.copy -text "Copy" -padding "2 0 2 0" \
      -command [list ::CVDash::LLM::llm_copy_prompt]
    ttk::button $w.save -text "Save..." -padding "2 0 2 0" \
      -command [list ::CVDash::LLM::llm_save_prompt]
    ttk::button $w.close -text "Close" -padding "2 0 2 0" -command [list destroy $w]
    grid $w.text -row 0 -column 0 -columnspan 3 -sticky nsew
    grid $w.sb -row 0 -column 3 -sticky ns
    grid $w.copy -row 1 -column 0 -sticky e -pady 2 -padx 2
    grid $w.save -row 1 -column 1 -pady 2 -padx 2
    grid $w.close -row 1 -column 2 -sticky w -pady 2 -padx 2
    grid rowconfigure $w 0 -weight 1
    grid columnconfigure $w 0 -weight 1
    grid columnconfigure $w 2 -weight 1
  }
  wm title $w "Last request to the AI assistant"
  $w.text configure -state normal
  $w.text delete 1.0 end
  $w.text insert 1.0 $text
  $w.text configure -state disabled
  raise $w
  focus $w.text
}


# Copy the full text of the last request to the clipboard
proc ::CVDash::LLM::llm_copy_prompt { } {
  set w $::CVDash::LLM::llm_prompt_window
  clipboard clear -displayof $w
  clipboard append -displayof $w -- [$w.text get 1.0 end-1c]
}


proc ::CVDash::LLM::llm_save_prompt { } {
  set file [tk_getSaveFile -parent $::CVDash::LLM::llm_prompt_window \
    -title "Save the request" -initialfile "colvars_assistant_request.txt"]
  if { $file eq "" } { return }
  if { [catch {
    set f [open $file w]
    fconfigure $f -encoding utf-8
    puts -nonewline $f [llm_format_prompt $::CVDash::LLM::llm_last_request]
    close $f
  } err] } {
    tk_messageBox -icon error -title "Colvars Dashboard" -message "Could not save the file: $err"
  }
}


# Called by edit_apply when applying the editor content failed
proc ::CVDash::LLM::llm_apply_failed { message } {
  set f $::CVDash::LLM::llm_f
  if { ![winfo exists $f] } { return }
  if { [string trim $message] eq "" } { set message "(no error message)" }
  set ::CVDash::LLM::llm_apply_error $message
  $f.fix configure -state normal
  llm_status "Apply failed: the error will be sent with the next request (or press Fix error)"
  llm_log system "Apply failed:\n[llm_truncate [string trim $message] 500]"
}


# The text was applied: its last error no longer matters
proc ::CVDash::LLM::llm_applied {} {
  set f $::CVDash::LLM::llm_f
  if { ![winfo exists $f] } { return }
  set ::CVDash::LLM::llm_apply_error ""
  $f.fix configure -state disabled
}


# Ask the model to correct the configuration after a failed Apply
proc ::CVDash::LLM::llm_fix { } {
  set f $::CVDash::LLM::llm_f
  set text_widget $::CVDash::LLM::llm_text
  if { [string trim [$f.request get 1.0 end-1c]] eq "" } {
    $f.request insert 1.0 "Correct the configuration so that it applies without this error."
  }
  llm_generate
}


# Which existing objects the editor content replaces when applied, for the model
proc ::CVDash::LLM::llm_editing_context { } {
  if { $::CVDash::Editor::mode eq "all" } {
    return "This editor was opened on the whole configuration: when it is applied, its content\
replaces all existing objects and global keywords. Keep those that the request does not concern.\n"
  }
  if { [llength $::CVDash::Editor::replace] > 0 } {
    set ctx "This editor was opened on existing objects, which are replaced when it is applied:\
[join [lmap n $::CVDash::Editor::replace {
  list [expr { $n in [::CVDash::Core::colvars] ? "colvar" : "bias" }] $n }] {, }].\n"
  } else {
    set ctx "This editor was opened to create new objects.\n"
  }
  append ctx "Other existing objects that the editor content redefines (same name) are\
replaced after the user confirms; existing objects not in the editor are left unchanged.\n"
  return $ctx
}


proc ::CVDash::LLM::llm_new_conversation { } {
  set ::CVDash::LLM::llm_history [list]
  llm_clear_log
  llm_status "New conversation"
}


proc ::CVDash::LLM::llm_generate { } {
  set f $::CVDash::LLM::llm_f
  set text_widget $::CVDash::LLM::llm_text
  set request [string trim [$f.request get 1.0 end-1c]]
  if { $request eq "" } { return }
  set hint [llm_key_hint]
  if { $hint ne "" } {
    llm_status $hint
    return
  }

  # Molecule summary goes with the first message of a conversation only
  set content ""
  if { [llength $::CVDash::LLM::llm_history] == 0 } {
    append content "# Context\n[llm_molecule_context]\n"
    append content "The editor accepts colvars and biases.\n"
  }
  append content "[llm_colvars_context]\n"
  append content [llm_editing_context]
  set current [$text_widget get 1.0 end-1c]
  # The starting template of a new editor is an example for people: the model writes the
  # configuration from scratch
  if { [string trim $current] eq "" ||
       [string trim $current] eq [string trim $::CVDash::LLM::llm_template] } {
    append content "The editor is currently empty.\n"
  } else {
    append content "Current editor content:\n```colvars\n[llm_truncate $current 8000]\n```\n"
  }
  set apply_error $::CVDash::LLM::llm_apply_error
  if { $apply_error ne "" } {
    append content "\n# Error\nApplying the current editor content failed with this error from\
Colvars:\n```\n[llm_truncate [string trim $apply_error] 3000]\n```\n"
  }
  append content "\n# Request\n$request\n"

  set messages $::CVDash::LLM::llm_history
  lappend messages [list user $content]

  $f.request delete 1.0 end
  llm_log user $request
  llm_dispatch $messages $request 0
}


# Send the conversation (messages) of editor type; request is the user's request,
# round counts the automatic correction rounds
proc ::CVDash::LLM::llm_dispatch { messages request round } {
  set f $::CVDash::LLM::llm_f
  set text_widget $::CVDash::LLM::llm_text
  $f.generate configure -state disabled
  $f.cancel configure -state normal
  set system [llm_system_prompt]
  # Kept for "Show prompt"
  set ::CVDash::LLM::llm_last_request [dict create \
    time [clock format [clock seconds] -format "%Y-%m-%d %H:%M:%S"] \
    format $::CVDash::LLM::llm_format url $::CVDash::LLM::llm_url \
    model $::CVDash::LLM::llm_model round $round system $system messages $messages \
    status "" reply ""]
  llm_send $system $messages \
    [list ::CVDash::LLM::llm_done $messages $request $round]
  if { $::CVDash::LLM::llm_chan ne "" } {
    llm_tick $::CVDash::LLM::llm_model $::CVDash::LLM::llm_format [clock seconds]
  }
}



# Status while a request runs, with the time elapsed, so that a slow reply (e.g. a local
# model being loaded) is not mistaken for a frozen interface. start: in seconds
proc ::CVDash::LLM::llm_waiting_message { what model format start } {
  set elapsed [expr { [clock seconds] - $start }]
  set msg "$what $model..."
  if { $elapsed > 0 } { append msg " $elapsed s" }
  # Ollama loads models on demand
  if { $format eq "ollama" && $elapsed >= 10 } {
    append msg " (the model may be loading)"
  }
  return $msg
}


proc ::CVDash::LLM::llm_tick { model format start } {
  catch { after cancel $::CVDash::LLM::llm_tick_id }
  set ::CVDash::LLM::llm_tick_id ""
  if { $::CVDash::LLM::llm_chan eq "" } { return }
  llm_status [llm_waiting_message "Waiting for" $model $format $start]
  set ::CVDash::LLM::llm_tick_id \
    [after 1000 [list ::CVDash::LLM::llm_tick $model $format $start]]
}


# Put the configuration of a reply in the editor, and the rest of the reply in the log
# The fenced code block is the new editor content; the rest is explanation.
# When there are several, the last one is used (usually a revision of the earlier ones)
# Returns {configuration status_message}, with an empty configuration if there is none
proc ::CVDash::LLM::llm_place_reply { text } {
  set f $::CVDash::LLM::llm_f
  set text_widget $::CVDash::LLM::llm_text
  lassign [llm_split_reply $text] blocks explanation
  set nblocks [llength $blocks]
  llm_log assistant $explanation
  if { $nblocks == 0 } {
    return [list "" "No configuration in the reply"]
  }
  set cfg [lindex $blocks end]
  $text_widget configure -autoseparators 0
  $text_widget edit separator
  $text_widget delete 1.0 end
  $text_widget insert 1.0 $cfg
  $text_widget edit separator
  $text_widget configure -autoseparators 1
  ::CVDash::Editor::_message "" ""
  ::CVDash::Editor::_highlight
  ::CVDash::Editor::_gutter
  set nlines [llength [split [string trimright $cfg "\n"] "\n"]]
  set lines "$nlines line[expr {$nlines == 1 ? "" : "s"}]"
  if { $nblocks > 1 } {
    llm_log config "\[the reply contained $nblocks configurations; the last one ($lines)\
was placed in the editor\]"
  } else {
    llm_log config "\[configuration placed in the editor, $lines\]"
  }
  return [list $cfg "Editor updated: review, then Apply (Ctrl-z to undo)"]
}


# Highlight the placeholders <<...>> of the editor text
proc ::CVDash::LLM::llm_highlight_placeholders { text_widget } {
  $text_widget tag configure placeholder -background "#ffe08a"
  $text_widget tag remove placeholder 1.0 end
  set index 1.0
  while { [set start [$text_widget search -regexp -count length {<<[^<>\n]*>>} $index end]] ne "" } {
    $text_widget tag add placeholder $start "$start + $length chars"
    set index "$start + $length chars"
  }
}


# Problems found by the automatic check of a configuration: the Dashboard's own checks,
# then a test load in Colvars. Returns a list of messages for the model.
proc ::CVDash::LLM::llm_reply_problems { cfg } {
  set problems [list]
  # (an unexpected error in the checks must not leave the panel waiting)
  if { [catch {
    set problems [llm_check_config $cfg]
    # A configuration with placeholders cannot be loaded until the user completes it
    if { [llength $problems] == 0 && [llength [llm_placeholders $cfg]] == 0 } {
      set dry_error [llm_dry_run $cfg]
      if { $dry_error ne "" } {
        lappend problems "Colvars reported an error when loading the configuration as a\
test:\n[llm_truncate $dry_error 1500]"
      }
    }
  } err] } {
    puts "Colvars Dashboard: error in the automatic check of the configuration: $err"
    set problems [list]
  }
  return $problems
}


# Callback after a request completes: show the reply, and ask for corrections of the
# problems found by the automatic check (up to llm_check_rounds rounds)
proc ::CVDash::LLM::llm_done { messages request round status text } {
  catch { after cancel $::CVDash::LLM::llm_tick_id }
  set ::CVDash::LLM::llm_tick_id ""
  if { $::CVDash::LLM::llm_last_request ne "" } {
    dict set ::CVDash::LLM::llm_last_request status $status
    dict set ::CVDash::LLM::llm_last_request reply $text
  }
  set f $::CVDash::LLM::llm_f
  set text_widget $::CVDash::LLM::llm_text
  if { ![winfo exists $f] } { return }
  $f.generate configure -state normal
  $f.cancel configure -state disabled

  if { $status eq "error" } {
    llm_status "Error"
    llm_log system "Request failed: [llm_truncate [string trim $text] 300]"
    # Give the request back for editing or resending
    if { $round == 0 && [string trim [$f.request get 1.0 end-1c]] eq "" } {
      $f.request insert 1.0 $request
    }
    if { $text eq "Request cancelled." } { return }
    tk_messageBox -icon error -title "Colvars Dashboard: AI assistant" -parent [winfo toplevel $f] \
      -message "The request failed." -detail [string range $text 0 1000]
    return
  }

  # Keep the conversation for follow-up requests
  lappend messages [list assistant $text]
  set ::CVDash::LLM::llm_history $messages
  # The Apply error (if any) was sent with this request
  set ::CVDash::LLM::llm_apply_error ""
  $f.fix configure -state disabled

  lassign [llm_place_reply $text] cfg msg
  set problems [expr { $cfg eq "" ? [list] : [llm_reply_problems $cfg] }]
  if { [llength $problems] > 0 } {
    set list "- [join $problems "\n- "]"
    # Shorter version for the log (Colvars errors may list all available keywords)
    set short "- [join [lmap p $problems { llm_truncate $p 400 }] "\n- "]"
    if { $round < $::CVDash::LLM::llm_check_rounds && $status ne "truncated" } {
      incr round
      llm_log system "Automatic check: [llength $problems] problem(s) found, asking for\
a correction ($round of $::CVDash::LLM::llm_check_rounds):\n$short"
      lappend messages [list user "# Problems found by the Dashboard\nThe configuration in your\
last reply has these problems:\n$list\nCorrect them, and reply with the complete corrected\
configuration.\n"]
      llm_dispatch $messages $request $round
      return
    }
    llm_log system "Automatic check: problems remain, correct them before Apply:\n$short"
    set msg "Editor updated, but the automatic check found problems (see the conversation)"
  }

  set missing [llm_placeholders $cfg]
  if { [llength $missing] > 0 } {
    llm_log system "The configuration has [llength $missing] placeholder(s) to replace\
before Apply: <<[join $missing {>>, <<}]>>"
    if { [llength $problems] == 0 } {
      set msg "Editor updated: replace the highlighted placeholders, then Apply"
    }
    llm_highlight_placeholders $text_widget
  }

  if { $status eq "truncated" } {
    append msg " - reply was truncated"
    llm_log system "The reply was truncated (maximum output length reached)."
  }
  set warning $::CVDash::LLM::llm_input_warning
  if { $warning ne "" } {
    set msg "Warning: input was cut (context too small), see the conversation"
    llm_log system "Warning: $warning"
    llm_warn_input_once [winfo toplevel $f] $warning
  }
  llm_status $msg
}


# Show the truncated-input warning in a dialog, once per session
proc ::CVDash::LLM::llm_warn_input_once { parent warning } {
  if { $::CVDash::LLM::llm_input_warned } { return }
  set ::CVDash::LLM::llm_input_warned 1
  tk_messageBox -icon warning -title "Colvars Dashboard: AI assistant" -parent $parent \
    -message "The model could not read the whole request." -detail $warning
}


#################################################################
# List of available models
#################################################################

# Settings that determine whether the server can be reached
proc ::CVDash::LLM::llm_connection_settings {} {
  return [list $::CVDash::LLM::llm_format $::CVDash::LLM::llm_url [llm_get_key]]
}


# List the models again if the connection settings changed since the last list
# (called when leaving the URL or key fields, or pressing Return in them)
proc ::CVDash::LLM::llm_models_refresh { args } {
  if { [llm_connection_settings] ne $::CVDash::LLM::llm_models_settings } {
    llm_list_models 0
  }
}


# Query the model list from the current endpoint, asynchronously
# With interactive = 1, errors are shown in a dialog; otherwise only in the AI assistant tab
proc ::CVDash::LLM::llm_list_models { interactive } {
  set status_label $::CVDash::LLM::llm_tab.llm_models_status
  if { $::CVDash::LLM::llm_models_chan ne "" } {
    # Abandon the previous query (e.g. the preset was changed again)
    set chan $::CVDash::LLM::llm_models_chan
    set ::CVDash::LLM::llm_models_chan ""
    llm_abort $chan
  }
  set format $::CVDash::LLM::llm_format
  set ::CVDash::LLM::llm_models_settings [llm_connection_settings]
  set murl [llm_models_url $format $::CVDash::LLM::llm_url]
  set hint [llm_key_hint]
  if { $hint ne "" } {
    llm_models_done $interactive error $hint
    return
  }
  if { $murl eq "" } {
    llm_models_done $interactive error \
      "Cannot find the model list: the endpoint URL should end with /chat/completions, /messages, or /api/chat (Ollama)."
    return
  }
  if { [catch {
    set ::CVDash::LLM::llm_models_chan [llm_request_start $murl \
      [llm_auth_headers $format [llm_get_key]] "" 20 [list ::CVDash::LLM::llm_models_got $format $interactive]]
  } err] } {
    llm_models_done $interactive error $err
    return
  }
  set ::CVDash::LLM::llm_models_state ""
  catch { $status_label configure -text "Connecting..." }
}


proc ::CVDash::LLM::llm_models_got { format interactive handle code response } {
  # Ignore a query that was abandoned
  if { $handle ne $::CVDash::LLM::llm_models_chan } { return }
  set ::CVDash::LLM::llm_models_chan ""
  if { $code eq "000" || ![string is integer -strict $code] } {
    llm_models_done $interactive error "Could not reach the server\n[string trim $response]"
    return
  }
  lassign [llm_parse_models $format $response] status result
  if { $status eq "error" && $code >= 400 } {
    set result "HTTP error $code: $result"
  }
  llm_models_done $interactive $status $result
}


proc ::CVDash::LLM::llm_models_done { interactive status result } {
  set settings $::CVDash::LLM::llm_tab
  if { $status eq "ok" } {
    set ::CVDash::LLM::llm_models $result
    set ::CVDash::LLM::llm_models_state ok
    catch { $settings.llm_model configure -values $result }
    # Local servers only list models that the user installed: pick one if none is set
    if { $::CVDash::LLM::llm_model eq "" && [string match "*(local)" $::CVDash::LLM::llm_preset] } {
      set ::CVDash::LLM::llm_model [lindex $result 0]
    }
    llm_models_status_update
  } else {
    set ::CVDash::LLM::llm_models [list]
    set ::CVDash::LLM::llm_models_state error
    catch { $settings.llm_model configure -values {} }
    # First line of the error, which is often enough to tell the cause (key, address...)
    set reason [string trim [lindex [split [string trim $result] "\n"] 0]]
    if { [string length $reason] > 80 } { set reason "[string range $reason 0 76]..." }
    set text "Could not connect: $reason"
    if { $result eq [llm_key_hint] } { set text $result }
    catch { $settings.llm_models_status configure -text $text }
    if { $interactive } {
      tk_messageBox -icon error -title "Colvars Dashboard: AI assistant" -parent $::CVDash::GUI::w \
        -message "Could not list the available models." -detail [string range $result 0 1000]
    }
  }
}


# Status line after a successful model list, which shows that the server can be reached
# with this key, and whether it offers the selected model
proc ::CVDash::LLM::llm_models_summary { models model } {
  set n [llength $models]
  if { $n == 0 } {
    return "Connected, but the server lists no models"
  }
  set count "$n model[expr { $n == 1 ? "" : "s" }]"
  if { $model eq "" } {
    return "Connected: $count available"
  }
  if { $model in $models } {
    return "Connected: $model is available ($count)"
  }
  return "Connected ($count), but $model is not listed"
}


# The connection settings changed: the last model list no longer tells whether they work
proc ::CVDash::LLM::llm_models_invalidate { args } {
  llm_test_status_clear
  if { $::CVDash::LLM::llm_models_state eq "" } { return }
  set ::CVDash::LLM::llm_models_state ""
  catch { $::CVDash::LLM::llm_tab.llm_models_status configure \
            -text "Settings changed: press Return to check the connection" }
}


# Update the status line (e.g. when the model is changed), unless the list failed
proc ::CVDash::LLM::llm_models_status_update { args } {
  llm_test_status_clear
  if { $::CVDash::LLM::llm_models_state ne "ok" } { return }
  catch { $::CVDash::LLM::llm_tab.llm_models_status configure \
            -text [llm_models_summary $::CVDash::LLM::llm_models $::CVDash::LLM::llm_model] }
}


# Providers probed at startup, in order of preference: local servers first (requests stay
# on this computer), then the online providers for which a key is set in their own
# environment variable (so that no key is sent to another provider).
# If COLVARS_AI_PROVIDERS is set, only the providers listed there are probed, in that order.
# Returns a list of {preset url key}
proc ::CVDash::LLM::llm_probe_candidates {} {
  set presets [lmap p [llm_env_preferences] { lindex $p 0 }]
  if { [llength $presets] == 0 } {
    set presets { "Ollama (local)" "llama.cpp (local)" \
                  "Anthropic" "OpenAI" "Google AI Studio" "Mistral" "DeepSeek" }
  }
  set candidates [list]
  foreach preset $presets {
    set url [lindex [dict get $::CVDash::LLM::llm_presets $preset] 1]
    if { [string match "*(local)" $preset] } {
      lappend candidates [list $preset $url ""]
    } else {
      set key [llm_provider_key $url]
      if { $key ne "" } { lappend candidates [list $preset $url $key] }
    }
  }
  return $candidates
}


# Select the first provider (in the order of the candidates) that answers with at least
# one model, instead of the default preset. All candidates are queried at once in the
# background when the Dashboard is created, with short time limits; the settings are only
# changed if they still have their default values.
# candidates: list of {preset url key}, url being the chat endpoint
# (default: llm_probe_candidates)
proc ::CVDash::LLM::llm_probe_providers { { candidates "" } } {
  if { $::CVDash::LLM::llm_probed } { return }
  set ::CVDash::LLM::llm_probed 1
  if { [llength $candidates] == 0 } {
    llm_apply_env_preferences
    catch { $::CVDash::LLM::llm_tab.llm_preset set $::CVDash::LLM::llm_preset }
    set candidates [llm_probe_candidates]
  }
  set id [incr ::CVDash::LLM::llm_probe_id]
  array unset ::CVDash::LLM::llm_probe
  set ::CVDash::LLM::llm_probe(candidates) $candidates
  set i 0
  foreach c $candidates {
    lassign $c preset url key
    set format [lindex [dict get $::CVDash::LLM::llm_presets $preset] 0]
    set timeout [expr { [string match "*(local)" $preset] ? 2 : 5 }]
    set ::CVDash::LLM::llm_probe($i) pending
    if { [catch {
      set ::CVDash::LLM::llm_probe(handle,$i) [llm_request_start [llm_models_url $format $url] \
        [llm_auth_headers $format $key] "" $timeout [list ::CVDash::LLM::llm_probe_done $id $i $format]]
    }] } {
      set ::CVDash::LLM::llm_probe($i) failed
    }
    incr i
  }
  llm_probe_select $id
}


proc ::CVDash::LLM::llm_probe_done { id i format handle code response } {
  if { $id != $::CVDash::LLM::llm_probe_id } { return }
  unset -nocomplain ::CVDash::LLM::llm_probe(handle,$i)
  set ::CVDash::LLM::llm_probe($i) failed
  if { $code eq "200" } {
    lassign [llm_parse_models $format $response] status names
    if { $status eq "ok" && [llength $names] > 0 } {
      set ::CVDash::LLM::llm_probe($i) [list ok $names]
    }
  }
  llm_probe_select $id
}


# Select the first candidate that answered, once all those before it have failed
proc ::CVDash::LLM::llm_probe_select { id } {
  if { $id != $::CVDash::LLM::llm_probe_id } { return }
  set candidates $::CVDash::LLM::llm_probe(candidates)
  set chosen -1
  for { set i 0 } { $i < [llength $candidates] } { incr i } {
    # (not started yet if an answer came before all requests were sent)
    if { ![info exists ::CVDash::LLM::llm_probe($i)] } { return }
    set state $::CVDash::LLM::llm_probe($i)
    if { $state eq "pending" } { return }
    if { [lindex $state 0] eq "ok" } { set chosen $i; break }
  }
  # Stop the remaining probes
  incr ::CVDash::LLM::llm_probe_id
  foreach name [array names ::CVDash::LLM::llm_probe handle,*] {
    llm_abort $::CVDash::LLM::llm_probe($name)
  }
  if { $chosen < 0 } {
    array unset ::CVDash::LLM::llm_probe
    return
  }
  set names [lindex $::CVDash::LLM::llm_probe($chosen) 1]
  array unset ::CVDash::LLM::llm_probe
  lassign [lindex $candidates $chosen] preset url
  # Leave the settings alone if they were changed in the meantime
  lassign [dict get $::CVDash::LLM::llm_presets $::CVDash::LLM::llm_default_preset] \
    default_format default_url
  set default_model [llm_preset_model $::CVDash::LLM::llm_default_preset]
  if { $::CVDash::LLM::llm_preset ne $::CVDash::LLM::llm_default_preset || \
       $::CVDash::LLM::llm_format ne $default_format || $::CVDash::LLM::llm_url ne $default_url || \
       $::CVDash::LLM::llm_model ne $default_model || $::CVDash::LLM::llm_models_chan ne "" } {
    return
  }
  set ::CVDash::LLM::llm_preset $preset
  set ::CVDash::LLM::llm_format [lindex [dict get $::CVDash::LLM::llm_presets $preset] 0]
  set ::CVDash::LLM::llm_url $url
  set ::CVDash::LLM::llm_model [llm_preset_model $preset]
  catch { $::CVDash::LLM::llm_tab.llm_preset set $::CVDash::LLM::llm_preset }
  set ::CVDash::LLM::llm_models_settings [llm_connection_settings]
  # Fills the model list (and selects the first model of a local server)
  llm_models_done 0 ok $names
}


#################################################################
# Test of the selected model
#################################################################

# Send a minimal request to the selected model, or cancel the running test
# The progress and the result are shown below the model list; a dialog only on failure
proc ::CVDash::LLM::llm_test_model {} {
  if { $::CVDash::LLM::llm_test_running } {
    llm_cancel
    return
  }
  if { $::CVDash::LLM::llm_chan ne "" } {
    llm_test_status "A request is already running: wait for it to complete."
    return
  }
  set ::CVDash::LLM::llm_test_running 1
  set ::CVDash::LLM::llm_test_start [clock milliseconds]
  set start [clock seconds]
  catch { $::CVDash::LLM::llm_tab.llm_test configure -text "Cancel test" }
  llm_send "Reply with the single word OK." [list [list user "Test"]] \
    [list ::CVDash::LLM::llm_test_done $::CVDash::LLM::llm_model]
  # (llm_send may have failed at once, e.g. without a model name)
  if { $::CVDash::LLM::llm_test_running } {
    llm_test_tick $::CVDash::LLM::llm_model $::CVDash::LLM::llm_format $start
  }
}


proc ::CVDash::LLM::llm_test_tick { model format start } {
  catch { after cancel $::CVDash::LLM::llm_test_tick_id }
  set ::CVDash::LLM::llm_test_tick_id ""
  if { !$::CVDash::LLM::llm_test_running } { return }
  llm_test_status [llm_waiting_message "Testing" $model $format $start]
  set ::CVDash::LLM::llm_test_tick_id \
    [after 1000 [list ::CVDash::LLM::llm_test_tick $model $format $start]]
}


proc ::CVDash::LLM::llm_test_done { model status text } {
  catch { after cancel $::CVDash::LLM::llm_test_tick_id }
  set ::CVDash::LLM::llm_test_tick_id ""
  set ::CVDash::LLM::llm_test_running 0
  catch { $::CVDash::LLM::llm_tab.llm_test configure -text "Test model" }
  set seconds [format %.1f [expr { ([clock milliseconds] - $::CVDash::LLM::llm_test_start) / 1000.0 }]]
  if { $status ne "error" } {
    set reply [string trim $text]
    if { $reply eq "" } {
      llm_test_status "Test: $model replied in $seconds s (empty reply)"
    } elseif { [string length $reply] <= 20 && [string first "\n" $reply] < 0 } {
      llm_test_status "Test: $model replied \"$reply\" in $seconds s"
    } else {
      llm_test_status "Test: $model replied in $seconds s"
    }
  } elseif { $text eq "Request cancelled." } {
    llm_test_status "Test cancelled after $seconds s"
  } else {
    llm_test_status "Test failed: [string trim [lindex [split [string trim $text] "\n"] 0]]"
    tk_messageBox -icon error -title "Colvars Dashboard: AI assistant" -parent $::CVDash::GUI::w \
      -message "The test of $model failed." -detail [string range $text 0 1000]
  }
}


proc ::CVDash::LLM::llm_test_status { msg } {
  if { [string length $msg] > 100 } { set msg "[string range $msg 0 96]..." }
  catch { $::CVDash::LLM::llm_tab.llm_test_status configure -text $msg }
}


# The result of the last test no longer applies (model or settings changed)
proc ::CVDash::LLM::llm_test_status_clear {} {
  if { !$::CVDash::LLM::llm_test_running } { llm_test_status "" }
}


#################################################################
# AI assistant tab of the main window (language model settings)
#################################################################

proc ::CVDash::LLM::llm_apply_preset { combo } {
  set name [$combo get]
  lassign [dict get $::CVDash::LLM::llm_presets $name] format url
  set ::CVDash::LLM::llm_preset $name
  set ::CVDash::LLM::llm_format $format
  set ::CVDash::LLM::llm_url $url
  set ::CVDash::LLM::llm_model [llm_preset_model $name]
  llm_list_models 0
}


# P: the page of the main window
proc ::CVDash::LLM::createAssistantTab { P } {
  set tab [::CVDash::GUI::_section $P.box "AI model" -padding {6 4}]
  set ::CVDash::LLM::llm_tab $tab
  pack ${tab}_sec -side top -fill x

  ttk::combobox $tab.llm_preset -state readonly -width 20 -values [dict keys $::CVDash::LLM::llm_presets]
  $tab.llm_preset set $::CVDash::LLM::llm_preset
  bind $tab.llm_preset <<ComboboxSelected>> [list ::CVDash::LLM::llm_apply_preset $tab.llm_preset]
  ::CVDash::GUI::_row $tab 0 "Provider" $tab.llm_preset

  # Editable: the list from the server is a convenience, any name can be typed
  ttk::combobox $tab.llm_model -textvariable ::CVDash::LLM::llm_model -width 20 \
    -values $::CVDash::LLM::llm_models
  ::CVDash::GUI::_row $tab 1 "Model" $tab.llm_model "Chosen in the list of the server, or typed"

  # (not at each keystroke, which would send partial keys)
  ttk::entry $tab.llm_key -show "*" -textvariable ::CVDash::LLM::llm_key -width 20
  ::CVDash::GUI::_row $tab 2 "API key" $tab.llm_key \
    "Kept in memory only: it is never written to the preferences nor to a session.\nIt can also be set in the environment variable\n[llm_key_variables_text]"

  ttk::entry $tab.llm_url -textvariable ::CVDash::LLM::llm_url -width 20
  ::CVDash::GUI::_row $tab 3 "Endpoint" $tab.llm_url "The URL of the server. Return checks the connection."
  # The model list (which checks the connection) is updated when leaving the field
  foreach e [list $tab.llm_key $tab.llm_url] {
    bind $e <Return> ::CVDash::LLM::llm_models_refresh
    bind $e <FocusOut> ::CVDash::LLM::llm_models_refresh
  }

  ttk::combobox $tab.llm_format -state readonly -values {anthropic openai ollama} -width 20 \
    -textvariable ::CVDash::LLM::llm_format
  bind $tab.llm_format <<ComboboxSelected>> ::CVDash::LLM::llm_models_refresh
  ::CVDash::GUI::_row $tab 4 "API format" $tab.llm_format "openai: any compatible server"

  ttk::entry $tab.llm_timeout -textvariable ::CVDash::LLM::llm_timeout -width 20
  ::CVDash::GUI::_row $tab 5 "Timeout (s)" $tab.llm_timeout
  ttk::entry $tab.llm_max_context -textvariable ::CVDash::LLM::llm_max_context -width 20
  ::CVDash::GUI::_row $tab 6 "Max context" $tab.llm_max_context \
    "The largest context window requested from Ollama, in tokens"

  ttk::button $tab.llm_test -text "Test model" -command ::CVDash::LLM::llm_test_model
  grid $tab.llm_test -row 7 -column 0 -columnspan 2 -sticky w -pady {4 2}
  # Whether the server answers and offers the model; result of the test
  set r 8
  foreach l { llm_models_status llm_test_status } {
    ttk::label $tab.$l -style CvdMuted.TLabel -wraplength 270 -justify left -text ""
    grid $tab.$l -row $r -column 0 -columnspan 2 -sticky w
    incr r
  }
  grid columnconfigure $tab 1 -weight 1
  ttk::label $P.note -style CvdMuted.TLabel -wraplength 270 -justify left -text \
    "The assistant is in the editor (New, Edit): it writes colvars and biases from a description. A summary of the molecule and the configuration are sent to the provider above. Check what it writes before applying it."
  pack $P.note -side top -anchor w -pady {8 0}

  # What is known of the server, or a new query if the last one failed
  if { $::CVDash::LLM::llm_models_state eq "ok" } {
    llm_models_status_update
  } elseif { $::CVDash::LLM::llm_models_chan eq "" } {
    llm_list_models 0
  }
}


# When the Dashboard opens: choose a provider that answers
proc ::CVDash::LLM::llm_init {} {
  trace remove variable ::CVDash::LLM::llm_model write ::CVDash::LLM::llm_models_status_update
  trace add variable ::CVDash::LLM::llm_model write ::CVDash::LLM::llm_models_status_update
  foreach v { llm_url llm_key llm_model } {
    trace remove variable ::CVDash::LLM::$v write ::CVDash::LLM::llm_idle_status
    trace add variable ::CVDash::LLM::$v write ::CVDash::LLM::llm_idle_status
  }
  foreach v { llm_url llm_key llm_format } {
    trace remove variable ::CVDash::LLM::$v write ::CVDash::LLM::llm_models_invalidate
    trace add variable ::CVDash::LLM::$v write ::CVDash::LLM::llm_models_invalidate
  }
  llm_probe_providers
}


# The settings of the dialog, to restore them when it is cancelled
proc ::CVDash::LLM::llm_settings_get {} {
  set s [dict create]
  foreach v { llm_preset llm_format llm_url llm_model llm_key llm_timeout llm_max_context } {
    dict set s $v [set ::CVDash::LLM::$v]
  }
  return $s
}
proc ::CVDash::LLM::llm_settings_set { s } {
  if { $s eq [llm_settings_get] } { return }
  dict for { v x } $s { set ::CVDash::LLM::$v $x }
  llm_models_refresh
}
