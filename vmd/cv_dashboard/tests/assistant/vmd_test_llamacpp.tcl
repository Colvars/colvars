# AI assistant with a real local model served by llama.cpp (optional, slow: about a minute)
# Checks the llama.cpp preset, the model list, and that a generated configuration applies.
# The content of the reply depends on the model, so a failure of the last checks can mean
# that the model made a mistake.
# Run from this directory: vmd -e vmd_test_llamacpp.tcl   (needs a display, e.g. xvfb-run)
# Start the server first, with a context large enough for the requests, e.g.
#   llama-server -m model.gguf -c 16384
# The chat endpoint is taken from LLAMACPP_URL (default: that of the llama.cpp preset).

# (vmd -e does not set [info script], hence the current directory)
set test_name vmd_test_llamacpp
source [file join [expr { [info script] ne "" ? [file dirname [info script]] : [pwd] }] vmd_common.tcl]

set ::cv_dashboard::llm_privacy_ok 1

# Preset, then the model list from the server
set tab .cv_dashboard_window.tabs.assistant
$tab.llm_preset set "llama.cpp (local)"
event generate $tab.llm_preset <<ComboboxSelected>>
if { [info exists env(LLAMACPP_URL)] } {
  set ::cv_dashboard::llm_url $env(LLAMACPP_URL)
  ::cv_dashboard::llm_list_models 0
}
proc wait_models {} {
  if { $::cv_dashboard::llm_models_chan ne "" } { after 100 wait_models } else { set ::models_done 1 }
}
after 100 wait_models
vwait ::models_done
check "preset format" $::cv_dashboard::llm_format openai
check "model listed and selected" [expr { [llength $::cv_dashboard::llm_models] > 0 && \
  $::cv_dashboard::llm_model eq [lindex $::cv_dashboard::llm_models 0] }] 1

::cv_dashboard::add_cv
set panel .cv_dashboard_window.editor.fl.assistant
$panel.request insert 1.0 "Radius of gyration of the CA atoms"
::cv_dashboard::llm_generate colvar
wait_request
puts "Conversation:\n[$panel.log get 1.0 end]"
check "no truncated input" $::cv_dashboard::llm_input_warning ""
check_match "editor updated" "Editor updated*" [$panel.status cget -text]
set ::dialogs [list]
::cv_dashboard::edit_apply colvar
check "generated configuration applies" [list [llength [cv list]] $::dialogs] {1 {}}

finish
