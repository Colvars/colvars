# Requests to a mock server (mock_llm_server.py, needs python3), through curl and through
# the Tcl http package (used when curl is not available): replies, errors, timeout,
# cancellation, model lists, Ollama context window, truncated input, detection of local
# servers
# Run: tclsh test_llm_transport.tcl

source [file join [file dirname [info script]] common.tcl]

# Start the mock server on a free port
set log [file join [pwd] mock_llm_server_[pid].log]
set server [open "|python3 -I [list [file join $testdir mock_llm_server.py]] 0 [list $log]" r]
if { [gets $server port] <= 0 } {
  puts "Could not start the mock server"
  exit 1
}
set base http://127.0.0.1:$port

# Stop the server when the script exits, even after an error
proc stop_server { args } {
  catch { exec kill [pid $::server] }
  catch { close $::server }
  file delete $::log
}
trace add execution exit enter stop_server

# Requests logged by the mock server
proc logged_requests {} {
  set f [open $::log]
  fconfigure $f -encoding utf-8
  set requests [lmap line [split [string trim [read $f]] "\n"] { ::cv_dashboard::json_decode $line }]
  close $f
  return $requests
}
proc last_request {} { return [lindex [logged_requests] end] }

proc callback { args } { set ::result $args }

# Send a request and wait for the result
proc send { format url { timeout 30 } { system "SYSTEM \"x\"" } } {
  set ::cv_dashboard::llm_format $format
  set ::cv_dashboard::llm_url $url
  set ::cv_dashboard::llm_model test-model
  set ::cv_dashboard::llm_timeout $timeout
  unset -nocomplain ::result
  ::cv_dashboard::llm_send $system [list [list user "request é ✓ \{\}"]] callback
  if { ![info exists ::result] } { vwait ::result }
  return $::result
}

# Query a model list and wait for the result
proc ::cv_dashboard::llm_models_done { interactive status result } {
  set ::models [list $status $result]
}
proc list_models { format url } {
  set ::cv_dashboard::llm_format $format
  set ::cv_dashboard::llm_url $url
  unset -nocomplain ::models
  ::cv_dashboard::llm_list_models 0
  if { ![info exists ::models] } { vwait ::models }
  return $::models
}

set ::cv_dashboard::llm_key SECRETKEY

# Hide curl to test the Tcl http transport
rename auto_execok auto_execok_orig
proc auto_execok { name } {
  if { $name eq "curl" && $::hide_curl } { return "" }
  return [auto_execok_orig $name]
}

foreach transport { curl tcl } {
  set ::hide_curl [expr { $transport eq "tcl" }]
  if { [::cv_dashboard::llm_transport $base/] ne $transport } {
    puts "skip $transport transport (not available)"
    continue
  }
  set t "$transport:"

  set r [send anthropic $base/anth/v1/messages]
  check "$t anthropic reply" $r [list ok "ok ```colvars\ncolvar {\n    name d\n}\n``` é"]
  set req [last_request]
  check "$t anthropic headers" [list [dict get $req headers x-api-key] [dict get $req headers anthropic-version]] \
    {SECRETKEY 2026-10-21}
  check "$t request text (UTF-8)" [dict get [lindex [dict get $req body messages] end] content] "request é ✓ \{\}"
  check "$t no temporary file left" [array size ::cv_dashboard::llm_request_file] 0

  check "$t openai reply" [send openai $base/v1/chat/completions] {ok hello}
  check "$t bearer key" [dict get [last_request] headers Authorization] "Bearer SECRETKEY"

  check "$t HTTP error" [send anthropic $base/err/v1/messages] {error {HTTP error 401: invalid x-api-key}}
  lassign [send openai $base/ctx/v1/chat/completions] status text
  check_match "$t llama.cpp context too small" \
    "error HTTP error 400: request (9000 tokens) exceeds*Start llama-server with a larger context*" \
    "$status $text"
  lassign [send openai http://127.0.0.1:1/v1/chat/completions] status text
  check_match "$t unreachable server" "error Could not reach http://127.0.0.1:1/*" "$status $text"
  lassign [send openai $base/slow/v1/chat/completions 1] status text
  check_match "$t timeout" "error Could not reach*imed out*" "$status $text"

  set ::cv_dashboard::llm_url $base/slow/v1/chat/completions
  unset -nocomplain ::result
  ::cv_dashboard::llm_send S [list [list user u]] callback
  after 300 ::cv_dashboard::llm_cancel
  vwait ::result
  check "$t cancel" [list $::result $::cv_dashboard::llm_chan] {{error {Request cancelled.}} {}}

  # Native Ollama format: context window from the model's maximum (/api/show)
  set ::cv_dashboard::llm_max_context 16384
  check "$t ollama reply" [send ollama $base/ollama/api/chat] {ok OK}
  check "$t ollama num_ctx" [dict get [last_request] body options num_ctx] 8192
  check "$t ollama model maximum" [lindex [array get ::cv_dashboard::llm_model_context] 1] 32768
  array unset ::cv_dashboard::llm_model_context

  # Truncated input: the server reports fewer tokens than sent
  send openai $base/trunc/v1/chat/completions 30 [string repeat "word " 2000]
  check_match "$t truncation warning" "The model read only 10 tokens*" $::cv_dashboard::llm_input_warning
  send openai $base/v1/chat/completions
  check "$t no truncation warning" $::cv_dashboard::llm_input_warning ""

  check "$t models: openai" [list_models openai $base/v1/chat/completions] {ok {model-a model-b}}
  check "$t models: anthropic" [list_models anthropic $base/anth/v1/messages] \
    {ok {claude-opus-5-5 claude-sonnet-5-5}}
  check "$t models: ollama" [list_models ollama $base/ollama/api/chat] {ok {llama3.1:8b qwen2.5-coder:14b}}
  check "$t models: error in an array" [list_models openai $base/bad/v1/chat/completions] \
    {error {HTTP error 400: Please pass a valid API key}}
}

# Test of the selected model: status messages, cancellation, failure
proc ::cv_dashboard::llm_test_status { msg } { lappend ::test_status $msg }
proc tk_messageBox { args } { lappend ::test_dialogs [dict get $args -message]; return ok }
proc test_model { url { cancel_after 0 } } {
  set ::test_status [list]
  set ::test_dialogs [list]
  set ::cv_dashboard::llm_format openai
  set ::cv_dashboard::llm_url $url
  set ::cv_dashboard::llm_model test-model
  set ::cv_dashboard::llm_timeout 30
  ::cv_dashboard::llm_test_model
  if { $cancel_after > 0 } { after $cancel_after ::cv_dashboard::llm_test_model }
  proc wait_test {} {
    if { $::cv_dashboard::llm_test_running } { after 50 wait_test } else { set ::test_done 1 }
  }
  wait_test
  if { $::cv_dashboard::llm_test_running } { vwait ::test_done }
  return [lindex $::test_status end]
}
check_match "test: reply and time" "Test: test-model replied \"hello\" in *.* s" [test_model $base/v1/chat/completions]
check "test: no dialog on success" $::test_dialogs {}
check_match "test: progress shown" "Testing test-model...*" [lindex $::test_status 0]
check_match "test: cancelled" "Test cancelled after 0.* s" [test_model $base/slow/v1/chat/completions 300]
check "test: no dialog when cancelled" $::test_dialogs {}
check "test: failure" [test_model $base/err/v1/chat/completions] "Test failed: HTTP error 401: invalid x-api-key"
check "test: dialog on failure" $::test_dialogs {{The test of test-model failed.}}
set ::cv_dashboard::llm_chan busy
check "test: other request running" [test_model $base/v1/chat/completions] \
  "A request is already running: wait for it to complete."
set ::cv_dashboard::llm_chan ""

# The model list is only requested again when the connection settings changed
set ::cv_dashboard::llm_format openai
set ::cv_dashboard::llm_url $base/v1/chat/completions
list_models openai $base/v1/chat/completions
unset -nocomplain ::models
::cv_dashboard::llm_models_refresh
check "refresh: settings unchanged" [info exists ::models] 0
set ::cv_dashboard::llm_url $base/anth/v1/messages
set ::cv_dashboard::llm_format anthropic
::cv_dashboard::llm_models_refresh
if { ![info exists ::models] } { vwait ::models }
check "refresh: settings changed" $::models {ok {claude-opus-5-5 claude-sonnet-5-5}}

# Without curl, https:// cannot be used
set ::hide_curl 1
check "no curl: https refused" [lindex [send anthropic https://api.anthropic.com/v1/messages] 0] error
check_match "no curl: message" "*curl program was not found*http://*" [lindex $::result 1]

# Providers probed at startup: which ones, with which keys
foreach v { ANTHROPIC_API_KEY OPENAI_API_KEY GEMINI_API_KEY MISTRAL_API_KEY DEEPSEEK_API_KEY } {
  unset -nocomplain env($v)
}
set ::cv_dashboard::llm_key ""
check "probes: local servers only without provider keys" \
  [lmap c [::cv_dashboard::llm_probe_candidates] { lindex $c 0 }] {{Ollama (local)} {llama.cpp (local)}}
set env(GEMINI_API_KEY) GKEY
check "probes: provider key used for its own provider only" [lrange [::cv_dashboard::llm_probe_candidates] 2 end] \
  [list [list "Google AI Studio" https://generativelanguage.googleapis.com/v1beta/openai/chat/completions GKEY]]
unset env(GEMINI_API_KEY)

# Preferred providers and models (COLVARS_AI_PROVIDERS)
set env(COLVARS_AI_PROVIDERS) " Anthropic:claude-opus-5-5, llamacpp , ollama:qwen3:8b,bogus:x,ollama:other"
check "preferences: parsed, unknown and repeated names skipped" [::cv_dashboard::llm_env_preferences] \
  [list {Anthropic claude-opus-5-5} {{llama.cpp (local)} {}} {{Ollama (local)} qwen3:8b}]
check "preferences: listed providers probed in order, online ones with a key only" \
  [lmap c [::cv_dashboard::llm_probe_candidates] { lindex $c 0 }] {{llama.cpp (local)} {Ollama (local)}}
set env(ANTHROPIC_API_KEY) AKEY
check "preferences: online provider probed with its key" [lindex [::cv_dashboard::llm_probe_candidates] 0] \
  [list Anthropic https://api.anthropic.com/v1/messages AKEY]
unset env(ANTHROPIC_API_KEY)
set saved_defaults [list $::cv_dashboard::llm_default_preset $::cv_dashboard::llm_preset \
  $::cv_dashboard::llm_format $::cv_dashboard::llm_url $::cv_dashboard::llm_model]
::cv_dashboard::llm_apply_env_preferences
check "preferences: first provider is the default" [list $::cv_dashboard::llm_default_preset \
  $::cv_dashboard::llm_preset $::cv_dashboard::llm_format $::cv_dashboard::llm_model] \
  {Anthropic Anthropic anthropic claude-opus-5-5}
check "preferences: preferred model of a preset" [::cv_dashboard::llm_preset_model "Ollama (local)"] qwen3:8b
check "preferences: preset default model otherwise" [::cv_dashboard::llm_preset_model "Mistral"] mistral-small-latest
unset env(COLVARS_AI_PROVIDERS)
::cv_dashboard::llm_apply_env_preferences
check "preferences: none without the variable" $::cv_dashboard::llm_preferred_models {}
lassign $saved_defaults ::cv_dashboard::llm_default_preset ::cv_dashboard::llm_preset \
  ::cv_dashboard::llm_format ::cv_dashboard::llm_url ::cv_dashboard::llm_model

# Probing at startup: the first candidate that answers with models is selected
proc default_settings {} {
  set ::cv_dashboard::llm_probed 0
  lassign [dict get $::cv_dashboard::llm_presets $::cv_dashboard::llm_default_preset] \
    ::cv_dashboard::llm_format ::cv_dashboard::llm_url ::cv_dashboard::llm_model
  set ::cv_dashboard::llm_preset $::cv_dashboard::llm_default_preset
}
proc settings {} {
  return [list $::cv_dashboard::llm_preset $::cv_dashboard::llm_format \
            $::cv_dashboard::llm_url $::cv_dashboard::llm_model]
}
# Wait for the probes (no callback: poll until the settings change or time out)
# candidates: list of {preset url key}
proc probe { candidates } {
  set before [settings]
  ::cv_dashboard::llm_probe_providers $candidates
  set ::waited 0
  proc poll { before n } {
    if { [settings] ne $before || $n >= 30 } { set ::waited 1 } else {
      after 100 [list poll $before [incr n]]
    }
  }
  poll $before 0
  vwait ::waited
}
set none http://127.0.0.1:1
set ollama [list "Ollama (local)" $base/ollama/api/chat ""]
set llamacpp [list "llama.cpp (local)" $base/llamacpp/v1/chat/completions ""]
foreach transport { curl tcl } {
  set ::hide_curl [expr { $transport eq "tcl" }]
  if { [::cv_dashboard::llm_transport $base/] ne $transport } { continue }
  set t "$transport:"
  default_settings
  probe [list $ollama $llamacpp]
  # (llm_models_done, which fills the model list and picks the first model, is replaced above)
  check "$t ollama selected" [settings] [list "Ollama (local)" ollama $base/ollama/api/chat ""]
  check "$t ollama models passed on" $::models {ok {llama3.1:8b qwen2.5-coder:14b}}
  default_settings
  set expected [settings]
  set ::cv_dashboard::llm_probed 1
  probe [list $ollama]
  check "$t probed once only" [settings] $expected
  default_settings
  probe [list [list "Ollama (local)" $none/api/chat ""]]
  check "$t no server, defaults kept" [settings] $expected
  default_settings
  set ::cv_dashboard::llm_model my-model
  probe [list $ollama]
  check "$t changed settings kept" [lindex [settings] end] my-model
  default_settings
  probe [list [list "Ollama (local)" $none/api/chat ""] $llamacpp]
  check "$t llama.cpp selected" [settings] [list "llama.cpp (local)" openai $base/llamacpp/v1/chat/completions ""]
  check "$t llama.cpp models passed on" $::models {ok {model-a model-b}}
  default_settings
  probe [list [list "Ollama (local)" $base/empty/api/chat ""] $llamacpp]
  check "$t ollama without models: llama.cpp selected" [lindex [settings] 0] "llama.cpp (local)"
  # A slower candidate is still preferred to those after it
  default_settings
  probe [list [list "llama.cpp (local)" $base/slow/v1/chat/completions ""] $ollama]
  check "$t slower first candidate preferred" [lindex [settings] 0] "llama.cpp (local)"
  # Online provider, with the model of its preset, and its key
  default_settings
  probe [list [list "Ollama (local)" $none/api/chat ""] [list "Google AI Studio" $base/v1beta/openai/chat/completions GKEY]]
  check "$t online provider selected" [settings] \
    [list "Google AI Studio" openai $base/v1beta/openai/chat/completions gemini-3.1-flash-lite]
  check "$t online provider key sent" [dict get [last_request] headers Authorization] "Bearer GKEY"
  default_settings
  probe [list [list "Anthropic" $base/err/v1/messages BADKEY] [list "Ollama (local)" $none/api/chat ""]]
  check "$t provider refusing the key not selected" [settings] $expected
  # Preferred model of the selected provider
  dict set ::cv_dashboard::llm_preferred_models "Ollama (local)" qwen2.5-coder:14b
  default_settings
  probe [list $ollama]
  check "$t preferred model selected" [lindex [settings] end] qwen2.5-coder:14b
  set ::cv_dashboard::llm_preferred_models [dict create]
}

finish
