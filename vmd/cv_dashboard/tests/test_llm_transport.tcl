# Requests to a mock server (mock_llm_server.py, needs python3), through curl and through
# the Tcl http package (used when curl is not available): replies, errors, timeout,
# cancellation, model lists, Ollama context window, truncated input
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
  check "$t no temporary file left" $::cv_dashboard::llm_bodyfile ""

  check "$t openai reply" [send openai $base/v1/chat/completions] {ok hello}
  check "$t bearer key" [dict get [last_request] headers Authorization] "Bearer SECRETKEY"

  check "$t HTTP error" [send anthropic $base/err/v1/messages] {error {HTTP error 401: invalid x-api-key}}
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

# Without curl, https:// cannot be used
set ::hide_curl 1
check "no curl: https refused" [lindex [send anthropic https://api.anthropic.com/v1/messages] 0] error
check_match "no curl: message" "*curl program was not found*http://*" [lindex $::result 1]

# Detection of a local Ollama server at startup
proc default_settings {} {
  set ::cv_dashboard::llm_ollama_probed 0
  lassign [dict get $::cv_dashboard::llm_presets $::cv_dashboard::llm_default_preset] \
    ::cv_dashboard::llm_format ::cv_dashboard::llm_url ::cv_dashboard::llm_model
  set ::cv_dashboard::llm_preset $::cv_dashboard::llm_default_preset
}
proc settings {} {
  return [list $::cv_dashboard::llm_preset $::cv_dashboard::llm_format \
            $::cv_dashboard::llm_url $::cv_dashboard::llm_model]
}
# Wait for the detection query (no callback: poll until the settings change or time out)
proc detect { url } {
  set before [settings]
  ::cv_dashboard::llm_detect_ollama $url
  set ::waited 0
  proc poll { before n } {
    if { [settings] ne $before || $n >= 30 } { set ::waited 1 } else {
      after 100 [list poll $before [incr n]]
    }
  }
  poll $before 0
  vwait ::waited
}
default_settings
detect $base/ollama/api/chat
# (llm_models_done, which fills the model list and picks the first model, is replaced above)
check "ollama detected" [settings] [list "Ollama (local)" ollama $base/ollama/api/chat ""]
check "ollama models passed on" $::models {ok {llama3.1:8b qwen2.5-coder:14b}}
default_settings
set expected [settings]
set ::cv_dashboard::llm_ollama_probed 1
detect $base/ollama/api/chat
check "ollama: looked for once only" [settings] $expected
default_settings
detect http://127.0.0.1:1/api/chat
check "ollama: no server, defaults kept" [settings] $expected
default_settings
set ::cv_dashboard::llm_model my-model
detect $base/ollama/api/chat
check "ollama: changed settings kept" [lindex [settings] end] my-model

finish
