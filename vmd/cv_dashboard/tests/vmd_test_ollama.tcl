# AI assistant with a real local model served by Ollama (optional, slow: about a minute)
# Checks the Ollama preset, the model list, the context window, and that a generated
# configuration applies. The content of the reply depends on the model, so a failure of
# the last checks can mean that the model made a mistake.
# Run from this directory: vmd -e vmd_test_ollama.tcl   (needs a display, e.g. xvfb-run)
# The model is taken from OLLAMA_MODEL (default qwen2.5-coder:14b); it must be pulled.

# (vmd -e does not set [info script], hence the current directory)
set test_name vmd_test_ollama
source [file join [expr { [info script] ne "" ? [file dirname [info script]] : [pwd] }] vmd_common.tcl]

set model qwen2.5-coder:14b
if { [info exists env(OLLAMA_MODEL)] } { set model $env(OLLAMA_MODEL) }
set ::cv_dashboard::llm_privacy_ok 1

# Preset, then the model list from the server
set tab .cv_dashboard_window.tabs.assistant
$tab.llm_preset set "Ollama (local)"
event generate $tab.llm_preset <<ComboboxSelected>>
proc wait_models {} {
  if { $::cv_dashboard::llm_models_chan ne "" } { after 100 wait_models } else { set ::models_done 1 }
}
after 100 wait_models
vwait ::models_done
check "preset" [list $::cv_dashboard::llm_format $::cv_dashboard::llm_url] {ollama http://localhost:11434/api/chat}
check "model $model listed" [expr { $model in $::cv_dashboard::llm_models }] 1
set ::cv_dashboard::llm_model $model

::cv_dashboard::add_cv
set panel .cv_dashboard_window.editor.fl.assistant
$panel.request insert 1.0 "Radius of gyration of the CA atoms"
::cv_dashboard::llm_generate colvar
wait_request
puts "Conversation:\n[$panel.log get 1.0 end]"
check "context window larger than the Ollama default" [expr { $::cv_dashboard::llm_num_ctx > 4096 }] 1
check "no truncated input" $::cv_dashboard::llm_input_warning ""
check_match "editor updated" "Editor updated*" [$panel.status cget -text]
set ::dialogs [list]
::cv_dashboard::edit_apply colvar
check "generated configuration applies" [list [llength [cv list]] $::dialogs] {1 {}}

finish
