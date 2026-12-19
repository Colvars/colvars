#################################################################
# AI assistant: natural-language requests to a language model
#################################################################

# The model is reached through the "curl" executable, which avoids depending on the Tcl
# tls package (HTTPS) or on tcllib (JSON). Without curl, plain http:// servers (local
# models) are reached with Tcl's http package. Three request formats are supported:
# - "openai": OpenAI-compatible chat/completions endpoints (OpenAI, Mistral, Gemini,
#   OpenRouter, and local servers such as LM Studio, vLLM, llama.cpp)
# - "anthropic": the native Anthropic Messages API
# - "ollama": the native Ollama API, which allows setting the context window size
# The generated configuration is placed in the editor; the user reviews and applies it.
#
# This file does not use Tk; the window parts are in llm_gui.tcl. The variables of both are
# defined here.
#
# Sections (search for the title), with their main entry points:
# - JSON helpers: json_string (encoding), json_decode (decoding of responses)
# - Requests: llm_request_start (any HTTP request, with curl or Tcl http),
#   llm_build_request and llm_parse_response (formats), llm_send (chat request)
# - Prompt and context: llm_system_prompt, llm_molecule_context, llm_colvars_context;
#   automatic check of replies: llm_check_config, llm_dry_run (test load in Colvars)
# - Model lists: llm_models_url, llm_parse_models
# In llm_gui.tcl:
# - Assistant panel of the editor: llm_panel, llm_generate (user request),
#   llm_dispatch (send the conversation), llm_done (reply, check, correction rounds)
# - List of available models: llm_list_models; llm_probe_providers (choice of a
#   provider at startup, from the servers that list models)
# - Test of the selected model: llm_test_model
# - AI settings in the Settings dialog: createAssistantTab

namespace eval ::CVDash::LLM {
  # Presets: name -> {format url model}
  variable llm_presets [dict create \
    "Anthropic" [list anthropic "https://api.anthropic.com/v1/messages" "claude-sonnet-5-5"] \
    "OpenAI" [list openai "https://api.openai.com/v1/chat/completions" ""] \
    "Google AI Studio" [list openai "https://generativelanguage.googleapis.com/v1beta/openai/chat/completions" "gemini-3.1-flash-lite"] \
    "Mistral" [list openai "https://api.mistral.ai/v1/chat/completions" "mistral-small-latest"] \
    "DeepSeek" [list openai "https://api.deepseek.com/chat/completions" "deepseek-flash"] \
    "Ollama (local)" [list ollama "http://localhost:11434/api/chat" ""] \
    "llama.cpp (local)" [list openai "http://localhost:8080/v1/chat/completions" ""] \
    "Custom (OpenAI-compatible)" [list openai "" ""] ]
  variable llm_lepton     ""  ;# Lepton support of the Colvars module: 1, 0, or unknown
  variable llm_models_chan   ""
  variable llm_request_output     ;# array: output accumulated from curl, by channel
  array set llm_request_output {}
  variable llm_request_file       ;# array: temporary file of the request body, by channel
  array set llm_request_file {}
  variable llm_models        [list]
  variable llm_models_state  ""  ;# result of the last model list: ok, error, or "" (none yet)
  variable llm_models_settings "" ;# {format url key} of the last model list
  variable llm_test_running 0    ;# the running request is a model test
  variable llm_test_start 0      ;# start of the model test (ms)
  variable llm_test_tick_id ""   ;# timer updating the test status
  variable llm_default_preset "Anthropic" ;# unless another provider answers at startup
  variable llm_preset     "Anthropic"
  variable llm_probed 0          ;# providers were probed at startup
  variable llm_probe_id 0        ;# current round of probes (later answers of older ones are ignored)
  variable llm_probe            ;# array: state of each probe in the current round
  array set llm_probe {}
  variable llm_format     "anthropic"
  variable llm_url        "https://api.anthropic.com/v1/messages"
  variable llm_model      "claude-sonnet-5-5"
  variable llm_key        ""     ;# kept in memory only, never written to disk
  variable llm_timeout    300    ;# seconds
  variable llm_max_tokens 16000  ;# Anthropic format only
  variable llm_max_context 16384 ;# largest context window requested from Ollama (tokens)
  variable llm_ollama_max_output 4096 ;# longest reply from Ollama (tokens)
  variable llm_ollama_options ""  ;# extra Ollama options, JSON members (used by the evaluation)
  variable llm_model_context     ;# array: maximum context of Ollama models, by URL and name
  array set llm_model_context {}
  variable llm_sent_chars 0      ;# size of the last request, to detect truncated input
  variable llm_num_ctx 0         ;# context window requested from Ollama in the last request
  variable llm_input_warning ""  ;# warning about truncated input for the last reply
  variable llm_input_warned 0    ;# the warning dialog was shown in this session

  variable llm_chan       ""     ;# handle of the running request, if any
  variable llm_callback   ""
  variable llm_tick_id    ""     ;# timer updating the status while a request runs
  variable llm_check_rounds 2    ;# automatic correction rounds after a failed check
  variable llm_last_request ""  ;# last request sent, as a dict ("" if none)
  variable llm_history [list]   ;# conversation: list of {role content}
  variable llm_apply_error ""   ;# error of the last failed Apply
  variable llm_template ""      ;# template the editor opened with
}


#################################################################
# JSON helpers
#################################################################

# Escape a Tcl string as a JSON string literal (with quotes)
proc ::CVDash::LLM::json_string { s } {
  variable json_escape_map
  if { ![info exists json_escape_map] } {
    set json_escape_map [list \\ \\\\ \" \\\" \n \\n \r \\r \t \\t]
    for { set i 0 } { $i < 32 } { incr i } {
      if { [lsearch -exact {9 10 13} $i] < 0 } {
        lappend json_escape_map [format %c $i] [format "\\u%04x" $i]
      }
    }
  }
  return "\"[string map $json_escape_map $s]\""
}


# Minimal JSON decoder: objects -> dicts, arrays -> lists, strings and numbers -> values,
# true/false -> 1/0, null -> empty string. Raises an error on malformed input.
proc ::CVDash::LLM::json_decode { text } {
  variable json_text $text
  variable json_pos 0
  set value [json_parse_value]
  json_skip_ws
  if { $json_pos < [string length $json_text] } {
    error "JSON: unexpected text at position $json_pos"
  }
  return $value
}

proc ::CVDash::LLM::json_skip_ws {} {
  variable json_text
  variable json_pos
  if { [regexp -start $json_pos -indices {\A[ \t\r\n]+} $json_text match] } {
    set json_pos [expr { [lindex $match 1] + 1 }]
  }
}

proc ::CVDash::LLM::json_parse_value {} {
  variable json_text
  variable json_pos
  json_skip_ws
  set c [string index $json_text $json_pos]
  switch -- $c {
    "\{" {
      incr json_pos
      set result [dict create]
      json_skip_ws
      if { [string index $json_text $json_pos] eq "\}" } {
        incr json_pos
        return $result
      }
      while 1 {
        json_skip_ws
        if { [string index $json_text $json_pos] ne "\"" } {
          error "JSON: expected object key at position $json_pos"
        }
        set key [json_parse_string]
        json_skip_ws
        if { [string index $json_text $json_pos] ne ":" } {
          error "JSON: expected ':' at position $json_pos"
        }
        incr json_pos
        dict set result $key [json_parse_value]
        json_skip_ws
        set c [string index $json_text $json_pos]
        incr json_pos
        if { $c eq "\}" } { return $result }
        if { $c ne "," } { error "JSON: expected ',' or '\}' at position [expr {$json_pos-1}]" }
      }
    }
    "\[" {
      incr json_pos
      set result [list]
      json_skip_ws
      if { [string index $json_text $json_pos] eq "\]" } {
        incr json_pos
        return $result
      }
      while 1 {
        lappend result [json_parse_value]
        json_skip_ws
        set c [string index $json_text $json_pos]
        incr json_pos
        if { $c eq "\]" } { return $result }
        if { $c ne "," } { error "JSON: expected ',' or '\]' at position [expr {$json_pos-1}]" }
      }
    }
    "\"" {
      return [json_parse_string]
    }
    default {
      if { [regexp -start $json_pos -indices {\A(true|false|null)} $json_text match] } {
        set word [string range $json_text {*}$match]
        set json_pos [expr { [lindex $match 1] + 1 }]
        return [dict get {true 1 false 0 null ""} $word]
      }
      if { [regexp -start $json_pos -indices {\A-?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?} \
              $json_text match] } {
        set json_pos [expr { [lindex $match 1] + 1 }]
        return [string range $json_text {*}$match]
      }
      error "JSON: unexpected character '$c' at position $json_pos"
    }
  }
}

# Parse a string literal starting at the current position (on the opening quote)
proc ::CVDash::LLM::json_parse_string {} {
  variable json_text
  variable json_pos
  incr json_pos
  set out ""
  while 1 {
    if { ![regexp -start $json_pos -indices {["\\]} $json_text match] } {
      error "JSON: unterminated string"
    }
    set k [lindex $match 0]
    append out [string range $json_text $json_pos [expr { $k - 1 }]]
    if { [string index $json_text $k] eq "\"" } {
      set json_pos [expr { $k + 1 }]
      return $out
    }
    set c [string index $json_text [expr { $k + 1 }]]
    set next [expr { $k + 2 }]
    switch -- $c {
      n { append out "\n" }
      t { append out "\t" }
      r { append out "\r" }
      b { append out "\b" }
      f { append out "\f" }
      u {
        scan [string range $json_text $next [expr { $next + 3 }]] %x cp
        incr next 4
        # Combine UTF-16 surrogate pairs
        if { $cp >= 0xD800 && $cp <= 0xDBFF &&
             [string range $json_text $next [expr { $next + 1 }]] eq "\\u" } {
          scan [string range $json_text [expr { $next + 2 }] [expr { $next + 5 }]] %x lo
          set cp [expr { 0x10000 + (($cp - 0xD800) << 10) + ($lo - 0xDC00) }]
          incr next 6
        }
        append out [format %c $cp]
      }
      default { append out $c }
    }
    set json_pos $next
  }
}


#################################################################
# Requests
#################################################################

# How to reach this URL: curl (preferred), tcl (Tcl http package, plain http:// only,
# used when curl is missing), or none
proc ::CVDash::LLM::llm_transport { url } {
  if { [auto_execok curl] ne "" } { return curl }
  if { [string match -nocase "http://*" $url] && ![catch { package require http }] } {
    return tcl
  }
  return none
}


proc ::CVDash::LLM::llm_no_curl_message {} {
  return "The curl program was not found. It is needed for https:// addresses (online\
providers); local servers with an http:// address (such as Ollama) work without it.\
curl is included in Linux distributions, macOS and Windows 10 or later, or available\
from https://curl.se"
}


# Start an asynchronous HTTP request, with curl or with the Tcl http package: POST of a
# JSON body, or GET if body is empty. headers: list of "Name: value" strings.
# When the request completes, callback is called with three arguments appended: the
# handle, the HTTP code (000 if the server was not reached) and the response text (then
# the error message). Returns the handle (curl channel or http token), to be passed to
# llm_abort to stop the request. Errors (e.g. no way to reach this URL) are raised.
proc ::CVDash::LLM::llm_request_start { url headers body timeout callback } {
  set transport [llm_transport $url]
  if { $transport eq "none" } {
    error [llm_no_curl_message]
  }
  if { $transport eq "tcl" } {
    return [llm_http_start $url $headers $body $timeout \
              [list ::CVDash::LLM::llm_request_http_done $callback]]
  }
  set data [list]
  set bodyfile ""
  if { $body ne "" } {
    # The body goes to a temporary file (created readable only by the user)
    set fh [file tempfile bodyfile colvars_dashboard.json]
    fconfigure $fh -encoding utf-8 -translation lf
    puts -nonewline $fh $body
    close $fh
    set data [list --data-binary @$bodyfile]
  }
  # Headers (possibly including a key) are fed to curl as a config on standard input,
  # so that they do not appear in the process list
  set config ""
  foreach h $headers {
    append config "header = \"[string map {\\ \\\\ \" \\\"} $h]\"\n"
  }
  set cmd [list | {*}[auto_execok curl] -sS --max-time $timeout -w "\n%{http_code}" -K - \
             {*}$data $url << $config 2>@1]
  if { [catch { set chan [open $cmd r] } err] } {
    if { $bodyfile ne "" } { catch { file delete $bodyfile } }
    error "Could not run curl: $err"
  }
  fconfigure $chan -encoding utf-8 -translation lf -blocking 0
  set ::CVDash::LLM::llm_request_output($chan) ""
  set ::CVDash::LLM::llm_request_file($chan) $bodyfile
  fileevent $chan readable [list ::CVDash::LLM::llm_request_readable $chan $callback]
  return $chan
}


proc ::CVDash::LLM::llm_request_readable { chan callback } {
  append ::CVDash::LLM::llm_request_output($chan) [read $chan]
  if { ![eof $chan] } { return }
  # curl exits with nonzero status on errors; the messages are in the output (2>@1),
  # followed by a line with the HTTP code
  fconfigure $chan -blocking 1
  catch { close $chan }
  set output $::CVDash::LLM::llm_request_output($chan)
  llm_request_release $chan
  set nl [string last "\n" $output]
  {*}$callback $chan [string trim [string range $output [expr { $nl + 1 }] end]] \
    [string range $output 0 [expr { $nl - 1 }]]
}


proc ::CVDash::LLM::llm_request_http_done { callback token } {
  lassign [llm_http_result $token] code response
  catch { ::http::cleanup $token }
  {*}$callback $token $code $response
}


# Forget the output and delete the body file of a curl request
proc ::CVDash::LLM::llm_request_release { chan } {
  unset -nocomplain ::CVDash::LLM::llm_request_output($chan)
  if { [info exists ::CVDash::LLM::llm_request_file($chan)] } {
    if { $::CVDash::LLM::llm_request_file($chan) ne "" } {
      catch { file delete $::CVDash::LLM::llm_request_file($chan) }
    }
    unset ::CVDash::LLM::llm_request_file($chan)
  }
}


# Stop a running request: curl channel or Tcl http token
proc ::CVDash::LLM::llm_abort { handle } {
  if { [string match "::http::*" $handle] } {
    catch { ::http::reset $handle }
    catch { ::http::cleanup $handle }
  } else {
    catch { fileevent $handle readable {} }
    # Non-blocking close does not wait for the curl process
    catch { close $handle }
    llm_request_release $handle
  }
}


# Start a request with the Tcl http package (POST if body is not empty, else GET)
# headers: list of "Name: value" strings; callback: called with the token appended,
# or "" for a synchronous request. Returns the token.
proc ::CVDash::LLM::llm_http_start { url headers body timeout callback } {
  package require http
  set hdrs [list]
  foreach h $headers {
    if { [regexp {^([^:]+):\s*(.*)$} $h match name value] && ![string equal -nocase $name Content-Type] } {
      lappend hdrs $name $value
    }
  }
  set opts [list -headers $hdrs -binary 1 -timeout [expr { int($timeout * 1000) }]]
  if { $body ne "" } {
    lappend opts -type application/json -query [encoding convertto utf-8 $body]
  }
  if { $callback ne "" } {
    lappend opts -command $callback
  }
  return [::http::geturl $url {*}$opts]
}


# Result of a completed Tcl http request: {code response}, as with curl
proc ::CVDash::LLM::llm_http_result { token } {
  set status [::http::status $token]
  if { $status eq "ok" } {
    return [list [::http::ncode $token] [encoding convertfrom utf-8 [::http::data $token]]]
  }
  if { $status eq "timeout" } {
    return [list 000 "Request timed out"]
  }
  # The error is a list: message, then Tcl error information
  set err [lindex [::http::error $token] 0]
  if { $err eq "" } { set err "Connection failed ($status)" }
  return [list 000 $err]
}


# Provider-specific environment variables for API keys, by endpoint URL pattern
# A key is only used for its provider's own host, to avoid sending it to another service
namespace eval ::CVDash::LLM {
  variable llm_key_variables {
    "https://api.anthropic.com/*" ANTHROPIC_API_KEY
    "https://api.openai.com/*" OPENAI_API_KEY
    "https://generativelanguage.googleapis.com/*" GEMINI_API_KEY
    "https://api.mistral.ai/*" MISTRAL_API_KEY
    "https://api.deepseek.com/*" DEEPSEEK_API_KEY
  }
  # Short names of the presets, for the COLVARS_AI_PROVIDERS environment variable
  variable llm_preset_names {
    anthropic "Anthropic"
    openai "OpenAI"
    google "Google AI Studio"
    gemini "Google AI Studio"
    mistral "Mistral"
    deepseek "DeepSeek"
    ollama "Ollama (local)"
    llamacpp "llama.cpp (local)"
    llama.cpp "llama.cpp (local)"
  }
  variable llm_preferred_models [dict create] ;# preset -> model, from COLVARS_AI_PROVIDERS
}


# Preferred providers, from the environment variable COLVARS_AI_PROVIDERS: a list
# separated by commas, in order of preference, of provider names, each optionally followed
# by a colon and a model name, e.g. "ollama:qwen3:8b, anthropic:claude-opus-5-5"
# (the model name is everything after the first colon).
# Returns a list of {preset model}; unknown names are reported in the console and skipped
proc ::CVDash::LLM::llm_env_preferences {} {
  if { ![info exists ::env(COLVARS_AI_PROVIDERS)] } { return [list] }
  set prefs [list]
  set seen [list]
  foreach item [split $::env(COLVARS_AI_PROVIDERS) ","] {
    set item [string trim $item]
    if { $item eq "" } { continue }
    set colon [string first ":" $item]
    if { $colon < 0 } {
      set name $item
      set model ""
    } else {
      set name [string trim [string range $item 0 [expr { $colon - 1 }]]]
      set model [string trim [string range $item [expr { $colon + 1 }] end]]
    }
    set key [string tolower $name]
    if { ![dict exists $::CVDash::LLM::llm_preset_names $key] } {
      puts "Colvars Dashboard: unknown provider \"$name\" in COLVARS_AI_PROVIDERS\
        (known: [join [lsort -unique [dict keys $::CVDash::LLM::llm_preset_names]] {, }])"
      continue
    }
    set preset [dict get $::CVDash::LLM::llm_preset_names $key]
    if { $preset in $seen } { continue }
    lappend seen $preset
    lappend prefs [list $preset $model]
  }
  return $prefs
}


# Apply the preferences of COLVARS_AI_PROVIDERS: preferred models, and default provider
# (the first one listed, used if none of them answers at startup)
proc ::CVDash::LLM::llm_apply_env_preferences {} {
  set prefs [llm_env_preferences]
  set ::CVDash::LLM::llm_preferred_models [dict create]
  foreach p $prefs {
    lassign $p preset model
    if { $model ne "" } { dict set ::CVDash::LLM::llm_preferred_models $preset $model }
  }
  if { [llength $prefs] == 0 } { return }
  set preset [lindex $prefs 0 0]
  set ::CVDash::LLM::llm_default_preset $preset
  set ::CVDash::LLM::llm_preset $preset
  lassign [dict get $::CVDash::LLM::llm_presets $preset] \
    ::CVDash::LLM::llm_format ::CVDash::LLM::llm_url
  set ::CVDash::LLM::llm_model [llm_preset_model $preset]
}


# Model selected with a preset: the preferred one from COLVARS_AI_PROVIDERS, if any,
# otherwise the default model of the preset ("" for local servers: their first model)
proc ::CVDash::LLM::llm_preset_model { preset } {
  if { [dict exists $::CVDash::LLM::llm_preferred_models $preset] } {
    return [dict get $::CVDash::LLM::llm_preferred_models $preset]
  }
  return [lindex [dict get $::CVDash::LLM::llm_presets $preset] 2]
}


# Names of the key variables, for the settings tab (three per line, to keep the tab narrow)
proc ::CVDash::LLM::llm_key_variables_text {} {
  set names [dict values $::CVDash::LLM::llm_key_variables]
  set text ""
  set n [llength $names]
  for { set i 0 } { $i < $n } { incr i } {
    if { $i == $n - 1 } {
      append text " or "
    } elseif { $i > 0 } {
      append text [expr { $i % 3 == 0 ? ",\n" : ", " }]
    }
    append text [lindex $names $i]
  }
  return $text
}


# API key for the current settings
proc ::CVDash::LLM::llm_get_key {} {
  if { $::CVDash::LLM::llm_key ne "" } {
    return $::CVDash::LLM::llm_key
  }
  return [llm_provider_key $::CVDash::LLM::llm_url]
}


# Key from the provider-specific environment variable for this URL, "" if none
proc ::CVDash::LLM::llm_provider_key { url } {
  foreach { pattern var } $::CVDash::LLM::llm_key_variables {
    if { [string match $pattern $url] && [info exists ::env($var)] } {
      return $::env($var)
    }
  }
  return ""
}


# What to do when the provider needs an API key and none is set, or ""
proc ::CVDash::LLM::llm_key_hint {} {
  if { [llm_get_key] ne "" } { return "" }
  foreach { pattern var } $::CVDash::LLM::llm_key_variables {
    if { [string match $pattern $::CVDash::LLM::llm_url] } {
      return "No API key: set the environment variable $var before starting VMD, or type the key in the settings."
    }
  }
  return ""
}


# Headers identifying the client to the API (version, key), for any request
proc ::CVDash::LLM::llm_auth_headers { format key } {
  set headers [list]
  if { $format eq "anthropic" } {
    lappend headers "anthropic-version: 2026-10-21"
    if { $key ne "" } { lappend headers "x-api-key: $key" }
  } elseif { $key ne "" } {
    lappend headers "Authorization: Bearer $key"
  }
  return $headers
}


# Build the request for the given format
# format: anthropic, openai, or ollama (native Ollama API)
# messages: list of {role content} pairs (role is user or assistant)
# num_ctx: context window requested from Ollama (0: server default)
# Returns {body headers} where headers is a list of "Name: value" strings
proc ::CVDash::LLM::llm_build_request { format model key system messages {max_tokens 16000} {num_ctx 0} } {
  set msgs [list]
  if { $format ne "anthropic" } {
    lappend msgs "\{\"role\":\"system\",\"content\":[json_string $system]\}"
  }
  foreach m $messages {
    lassign $m role content
    lappend msgs "\{\"role\":[json_string $role],\"content\":[json_string $content]\}"
  }
  set headers [list "Content-Type: application/json" {*}[llm_auth_headers $format $key]]
  set body "\{\"model\":[json_string $model],\"messages\":\[[join $msgs ,]\]"

  if { $format eq "anthropic" } {
    append body ",\"max_tokens\":$max_tokens,\"system\":[json_string $system]"
    # Claude 5 models: let the API retry on another model if a request is declined
    if { [regexp {^claude-(opus-5|sonnet-5|haiku-5|fable-5|mythos-5)} $model] } {
      append body ",\"fallbacks\":\"default\""
      lappend headers "anthropic-beta: server-side-fallback-2026-07-01"
    }
  } elseif { $format eq "ollama" } {
    # The reply is limited, so that a model repeating itself does not run until the timeout
    append body ",\"stream\":false,\"options\":\{\"num_predict\":$::CVDash::LLM::llm_ollama_max_output"
    if { $num_ctx > 0 } {
      append body ",\"num_ctx\":$num_ctx"
    }
    if { $::CVDash::LLM::llm_ollama_options ne "" } {
      append body ",$::CVDash::LLM::llm_ollama_options"
    }
    append body "\}"
  }
  append body "\}"
  return [list $body $headers]
}


# Decode a JSON response, and detect the error objects of the APIs
# Returns {ok dict} or {error message}
proc ::CVDash::LLM::llm_decode_response { response } {
  if { [catch { set r [json_decode $response] } err] } {
    return [list error "Could not parse the response ($err):\n[string range $response 0 500]"]
  }
  # Some servers (e.g. Google Gemini) wrap error objects in a one-element array
  if { [string index [string trimleft $response] 0] eq "\[" && [llength $r] == 1 } {
    set r [lindex $r 0]
  }
  if { [catch {dict size $r}] } {
    return [list error "Unexpected response:\n[string range $response 0 500]"]
  }
  if { [dict exists $r error] } {
    set e [dict get $r error]
    if { ![catch {dict exists $e message}] && [dict exists $e message] } {
      return [list error [dict get $e message]]
    }
    return [list error $e]
  }
  return [list ok $r]
}


# Text of a message content in the OpenAI-compatible format: a string, or an array of
# chunks such as {"type":"thinking",...} {"type":"text","text":"..."} (Mistral reasoning
# models), of which only the text chunks are kept. Arrays and strings look alike once
# decoded: content is taken as chunks only if every element is a dict with a type.
proc ::CVDash::LLM::llm_content_text { content } {
  if { [catch {
    set chunks [expr { [llength $content] > 0 }]
    foreach c $content {
      if { [llength $c] % 2 || ![dict exists $c type] } { set chunks 0; break }
    }
  }] || !$chunks } {
    return $content
  }
  set text ""
  foreach c $content {
    if { [dict get $c type] eq "text" && [dict exists $c text] } {
      append text [dict get $c text]
    }
  }
  return $text
}


# Extract the reply text from a response
# Returns {status text prompt_tokens}: status is ok, truncated, or error (text is then the
# message); prompt_tokens is the size of the input read by the model (0 if not reported)
proc ::CVDash::LLM::llm_parse_response { format response } {
  lassign [llm_decode_response $response] status r
  if { $status eq "error" } { return [list error $r] }
  set unexpected [list error "Unexpected response:\n[string range $response 0 500]"]
  set prompt_tokens 0
  catch { set prompt_tokens [dict get $r usage prompt_tokens] }
  catch { set prompt_tokens [dict get $r prompt_eval_count] }
  # Reason for the end of the reply, and its value when the output limit was reached
  if { $format eq "anthropic" } {
    catch {
      set u [dict get $r usage]
      set prompt_tokens [dict get $u input_tokens]
      foreach k { cache_creation_input_tokens cache_read_input_tokens } {
        if { [dict exists $u $k] && [string is integer -strict [dict get $u $k]] } {
          incr prompt_tokens [dict get $u $k]
        }
      }
    }
    set text ""
    if { [dict exists $r content] } {
      foreach block [dict get $r content] {
        if { [dict exists $block type] && [dict get $block type] eq "text" } {
          append text [dict get $block text]
        }
      }
    }
    set stop ""
    catch { set stop [dict get $r stop_reason] }
    if { $stop eq "refusal" } {
      return [list error "The model declined this request."]
    }
    set truncated [expr { $stop eq "max_tokens" }]
  } elseif { $format eq "ollama" } {
    if { [catch { set text [dict get $r message content] }] } { return $unexpected }
    set done ""
    catch { set done [dict get $r done_reason] }
    set truncated [expr { $done eq "length" }]
  } else {
    if { [catch {
      set choice [lindex [dict get $r choices] 0]
      set text [llm_content_text [dict get $choice message content]]
    }] } { return $unexpected }
    set finish ""
    catch { set finish [dict get $choice finish_reason] }
    set truncated [expr { $finish eq "length" }]
  }
  return [list [expr { $truncated ? "truncated" : "ok" }] $text $prompt_tokens]
}


# Split a reply into its fenced code blocks and the remaining text (explanation)
# Fences are lines starting with ```; a block left open runs to the end of the reply.
# Within a block, any line starting with ``` closes it, whatever follows on that line.
# Rationale: no line of a Colvars configuration starts with ```, so it cannot be content;
# and some models repeat the language tag there (a reply with "```colvars" at both ends was
# seen), which would otherwise put the explanation in the editor.
# Other deviations are deliberately not guessed at.
# Returns {blocks explanation}
proc ::CVDash::LLM::llm_split_reply { text } {
  set blocks [list]
  set expl [list]
  set in_block 0
  foreach line [split $text "\n"] {
    if { !$in_block } {
      if { [regexp {^\s*```[A-Za-z0-9_+-]*\s*$} $line] } {
        set in_block 1
        set block [list]
      } else {
        lappend expl $line
      }
    } elseif { [regexp {^\s*```} $line] } {
      set in_block 0
      lappend blocks "[join $block "\n"]\n"
    } else {
      lappend block $line
    }
  }
  if { $in_block && [string trim [join $block ""]] ne "" } {
    lappend blocks "[string trimright [join $block "\n"]]\n"
  }
  # No more than one blank line in a row where blocks were removed
  regsub -all {\n\s*\n(\s*\n)+} [join $expl "\n"] "\n\n" expl
  return [list $blocks [string trim $expl]]
}


# Markdown of an explanation, for display: a flat list {text styles text styles ...}
# styles: list of bold, italic, code, heading, bullet, bullet2 (second level), or empty
# Only the common subset is recognized: headings, lists, **bold**, *italic*, `code`.
# Whatever is not clearly one of these stays as typed (_underscores_ are common in Colvars
# names, and "*" in atom selections). Each line is separate, so that an unclosed marker
# does not change the next ones.
proc ::CVDash::LLM::llm_markdown { text } {
  set out [list]
  set newline ""
  foreach line [split [string map {"\r\n" "\n"} $text] "\n"] {
    if { $newline ne "" } { lappend out $newline {} }
    set newline "\n"
    if { [regexp {^\s*([-*_])(\s*\1){2,}\s*$} $line] } {
      # A horizontal rule, not a list
      lappend out $line {}
    } elseif { [regexp {^ {0,3}#{1,6}\s+(\S.*)$} $line -> title] &&
               ![regexp {^(\w+_\w+|auto-updating selection):} $title] } {
      # (not the special comments of the configuration, "# VMD_selection: ...")
      regsub {\s+#+\s*$} $title "" title
      lappend out {*}[llm_markdown_inline $title heading]
    } elseif { [regexp {^(\s*)([-*+]|[0-9]{1,3}[.)])\s+(\S.*)$} $line -> indent mark item] } {
      set style [expr { [string length [string map {"\t" "    "} $indent]] >= 2 ? "bullet2" : "bullet" }]
      if { $mark in {- * +} } { set mark "\u2022" }
      lappend out "$mark " $style {*}[llm_markdown_inline $item $style]
    } else {
      lappend out {*}[llm_markdown_inline $line {}]
    }
  }
  return $out
}


# Bold, italic and code within a line; base: styles of the whole line
proc ::CVDash::LLM::llm_markdown_inline { line base } {
  # Code spans first (nothing is interpreted in them), and the runs of * outside of them:
  # tokens {kind first last}
  set runs [regexp -all -inline -indices {`+|\*+} $line]
  set nruns [llength $runs]
  set tokens [list]
  for { set i 0 } { $i < $nruns } { incr i } {
    lassign [lindex $runs $i] a b
    set len [expr { $b - $a + 1 }]
    if { [string index $line $a] eq "*" } {
      lappend tokens [list star$len $a $b]
      continue
    }
    # Once a run of some length has no closing one, the later ones have none either
    if { [info exists unclosed($len)] } { continue }
    set unclosed($len) 1
    for { set j [expr { $i + 1 }] } { $j < $nruns } { incr j } {
      lassign [lindex $runs $j] c d
      if { $d - $c + 1 == $len && [string index $line $c] eq "`" } {
        lappend tokens [list code $a $d $len]
        unset unclosed($len)
        set i $j
        break
      }
    }
  }

  set out [list]
  set pos 0             ;# first character not in the output yet
  set emphasis [list]   ;# bold or italic, up to the token number closing
  set closing -1
  set ntokens [llength $tokens]
  for { set i 0 } { $i < $ntokens } { incr i } {
    lassign [lindex $tokens $i] kind a b len
    set styles [concat $base $emphasis]
    if { $kind eq "code" } {
      if { $a > $pos } { lappend out [string range $line $pos [expr { $a - 1 }]] $styles }
      set code [string range $line [expr { $a + $len }] [expr { $b - $len }]]
      # (the spaces that separate the marks from a backtick in the code)
      regexp {^ (.*\S.*) $} $code -> code
      lappend out $code [concat $styles code]
      set pos [expr { $b + 1 }]
    } elseif { $i == $closing } {
      lappend out [string range $line $pos [expr { $a - 1 }]] $styles
      set pos [expr { $b + 1 }]
      set emphasis [list]
      set closing -1
    } elseif { $closing < 0 && $kind in {star1 star2} && ![info exists unclosed($kind)] } {
      set before [string index $line [expr { $a - 1 }]]
      set after [string index $line [expr { $b + 1 }]]
      # No italics after a quote: "*" in atom selections
      set opens [expr { $kind eq "star2" ? {^[\s(\["'/:,\u201c\u2018\u00ab\u2013\u2014-]?$} : {^[\s(\[]?$} }]
      if { $after eq "" || [string is space $after] || ![regexp $opens $before] } { continue }
      set unclosed($kind) 1
      for { set j [expr { $i + 1 }] } { $j < $ntokens } { incr j } {
        lassign [lindex $tokens $j] kind2 c d
        if { $kind2 eq $kind && ![string is space [string index $line [expr { $c - 1 }]]] &&
             ![regexp {^\w} [string index $line [expr { $d + 1 }]]] } {
          unset unclosed($kind)
          set closing $j
          break
        }
      }
      if { $closing < 0 } { continue }
      if { $a > $pos } { lappend out [string range $line $pos [expr { $a - 1 }]] $styles }
      set emphasis [expr { $kind eq "star2" ? "bold" : "italic" }]
      set pos [expr { $b + 1 }]
    }
  }
  if { $pos < [string length $line] } { lappend out [string range $line $pos end] $base }
  # (code just before a closing mark leaves an empty piece)
  set pieces [list]
  foreach { piece styles } $out {
    if { $piece ne "" } { lappend pieces $piece $styles }
  }
  return $pieces
}


# Send a request asynchronously with the current settings
# callback is called with two extra arguments: status (ok, truncated, error) and text
proc ::CVDash::LLM::llm_send { system messages callback } {
  if { $::CVDash::LLM::llm_chan ne "" } {
    {*}$callback error "A request is already running."
    return
  }
  set format $::CVDash::LLM::llm_format
  set url $::CVDash::LLM::llm_url
  set model $::CVDash::LLM::llm_model
  if { $url eq "" } {
    {*}$callback error "Please set the endpoint URL in the AI assistant tab of the Dashboard."
    return
  }
  if { $model eq "" } {
    {*}$callback error "Please set the model name in the AI assistant tab of the Dashboard\
      (for a local server, one of the names in the model list)."
    return
  }
  if { [llm_transport $url] eq "none" } {
    {*}$callback error [llm_no_curl_message]
    return
  }

  # Input size, to choose the Ollama context window and to detect truncated input
  set chars [string length $system]
  foreach m $messages { incr chars [string length [lindex $m 1]] }
  set ::CVDash::LLM::llm_sent_chars $chars
  set ::CVDash::LLM::llm_num_ctx 0
  if { $format eq "ollama" } {
    set ::CVDash::LLM::llm_num_ctx [llm_ollama_num_ctx $url $model $chars]
  }

  lassign [llm_build_request $format $model [llm_get_key] $system $messages \
             $::CVDash::LLM::llm_max_tokens $::CVDash::LLM::llm_num_ctx] body headers
  if { [catch {
    set ::CVDash::LLM::llm_chan [llm_request_start $url $headers $body $::CVDash::LLM::llm_timeout \
                                    [list ::CVDash::LLM::llm_send_done $format]]
  } err] } {
    {*}$callback error "Could not send the request: $err"
    return
  }
  set ::CVDash::LLM::llm_callback $callback
}


# Process the result of a request sent by llm_send
proc ::CVDash::LLM::llm_send_done { format handle code response } {
  # Ignore a cancelled request
  if { $handle ne $::CVDash::LLM::llm_chan } { return }
  set callback $::CVDash::LLM::llm_callback
  set ::CVDash::LLM::llm_chan ""
  set ::CVDash::LLM::llm_callback ""

  if { $code eq "000" || ![string is integer -strict $code] } {
    {*}$callback error "Could not reach $::CVDash::LLM::llm_url\n[string trim $response]"
    return
  }
  lassign [llm_parse_response $format $response] status text prompt_tokens
  if { $status ne "error" && $code >= 400 } {
    set status error
    set text "HTTP error $code:\n[string range $response 0 500]"
  } elseif { $status eq "error" && $code >= 400 } {
    set text "HTTP error $code: $text"
  }
  if { $status eq "error" && [string match "*exceeds the available context size*" $text] } {
    # llama.cpp server: the context size is set when the server starts
    append text "\n\nStart llama-server with a larger context (e.g. -c 16384), or start a\
New conversation to send less."
  }
  set ::CVDash::LLM::llm_input_warning ""
  if { $status ne "error" } {
    set ::CVDash::LLM::llm_input_warning [llm_check_input_size $format $prompt_tokens]
  }
  {*}$callback $status $text
}


proc ::CVDash::LLM::llm_cancel {} {
  if { $::CVDash::LLM::llm_chan eq "" } { return }
  set handle $::CVDash::LLM::llm_chan
  set callback $::CVDash::LLM::llm_callback
  set ::CVDash::LLM::llm_chan ""
  set ::CVDash::LLM::llm_callback ""
  llm_abort $handle
  {*}$callback error "Request cancelled."
}


# Estimated number of tokens for a text of this many characters
proc ::CVDash::LLM::llm_estimate_tokens { chars } {
  return [expr { int(ceil($chars / 4.0)) }]
}


# Warning if the server read clearly less input than was sent, which happens when its
# context window is too small (e.g. Ollama silently drops the start of the input,
# where the instructions are). Returns "" if no problem is detected.
proc ::CVDash::LLM::llm_check_input_size { format prompt_tokens } {
  set sent [llm_estimate_tokens $::CVDash::LLM::llm_sent_chars]
  if { ![string is integer -strict $prompt_tokens] || $prompt_tokens <= 0 } { return "" }
  if { $prompt_tokens >= 0.6 * $sent } { return "" }
  set msg "The model read only $prompt_tokens tokens of the input (about $sent were sent):\
its context window is too small, so the instructions and context were cut and the reply\
may be poor."
  if { $format eq "ollama" } {
    append msg " Increase \"Max context\" in the AI assistant tab (requested:\
$::CVDash::LLM::llm_num_ctx tokens), or start a New conversation to send less."
  } elseif { [string match "*:11434/*" $::CVDash::LLM::llm_url] } {
    append msg " With Ollama, choose the \"Ollama (local)\" preset (native API, which sets\
the context size), or start the server with a larger context,\
e.g. OLLAMA_CONTEXT_LENGTH=16384 ollama serve."
  } else {
    append msg " Increase the context length of the model on the server."
  }
  return $msg
}


# Context window to request from Ollama for an input of this many characters:
# enough for the input and the reply, in a few fixed sizes (changing the size reloads the
# model), up to the Max context setting and the model's own maximum
proc ::CVDash::LLM::llm_ollama_num_ctx { url model chars } {
  set need [expr { [llm_estimate_tokens $chars] + $::CVDash::LLM::llm_ollama_max_output }]
  set limit $::CVDash::LLM::llm_max_context
  if { ![string is integer -strict $limit] || $limit < 2048 } { set limit 16384 }
  set model_max [llm_ollama_model_context $url $model]
  if { $model_max > 0 && $model_max < $limit } { set limit $model_max }
  set num_ctx 8192
  while { $num_ctx < $need && $num_ctx < $limit } { set num_ctx [expr { 2 * $num_ctx }] }
  if { $num_ctx > $limit } { set num_ctx $limit }
  return $num_ctx
}


# Maximum context length of an Ollama model (from /api/show), 0 if unknown
# The answer is cached; the query is synchronous and short because the server is usually
# local
proc ::CVDash::LLM::llm_ollama_model_context { url model } {
  set key "$url $model"
  if { [info exists ::CVDash::LLM::llm_model_context($key)] } {
    return $::CVDash::LLM::llm_model_context($key)
  }
  set max 0
  set query "\{\"model\":[json_string $model]\}"
  set transport [llm_transport $url]
  if { [regsub {/api/chat/?$} $url /api/show show_url] && $transport ne "none" } {
    if { $transport eq "curl" } {
      set failed [catch { exec {*}[auto_execok curl] -sS --max-time 5 $show_url -d $query 2>@1 } out]
    } else {
      set failed [catch {
        set token [llm_http_start $show_url {} $query 5 ""]
        set out [lindex [llm_http_result $token] 1]
        ::http::cleanup $token
      }]
    }
    if { !$failed && ![catch { set info [dict get [json_decode $out] model_info] }] } {
      dict for { k v } $info {
        if { [string match "*.context_length" $k] && [string is integer -strict $v] } {
          set max $v
        }
      }
    }
  }
  set ::CVDash::LLM::llm_model_context($key) $max
  return $max
}


#################################################################
# Prompt and context
#################################################################

# System prompt: instructions file followed by the Dashboard templates
proc ::CVDash::LLM::llm_system_prompt {} {
  set path [file join $::CVDash::Config::template_dir llm_prompt.txt]
  if { [catch {
    set f [open $path]
    fconfigure $f -encoding utf-8
    set prompt [read $f]
    close $f
  } err] } {
    set prompt "You write configuration input for the Colvars module.\
Reply with one fenced ```colvars code block containing the complete new editor contents.\n"
    puts "Warning: could not read $path: $err"
  }
  # Features of this Colvars build
  set lepton [llm_lepton_available]
  append prompt "\n# This Colvars build\n\n"
  if { $lepton eq "1" } {
    append prompt "customFunction is available (Lepton library): use it when the user asks for\
an algebraic function of components (ratios, products, switching functions...). For\
simple sums and differences, componentCoeff is enough.\n"
  } elseif { $lepton eq "0" } {
    append prompt "customFunction is NOT available (this build lacks the Lepton library): never\
use it. For sums and differences of components, use componentCoeff; if the user needs\
another function, say that it requires a Colvars build with Lepton.\n"
  } else {
    append prompt "It is not known whether customFunction is available: use it only if the\
user asks for it, and prefer componentCoeff for sums and differences of components.\n"
  }

  # Validated examples
  set files [list llm_reference.txt]
  if { $lepton eq "1" } { lappend files llm_reference_lepton.txt }
  foreach name $files {
    set path [file join $::CVDash::Config::template_dir $name]
    if { [catch {
      set f [open $path]
      fconfigure $f -encoding utf-8
      append prompt "\n" [read $f]
      close $f
    } err] } {
      puts "Warning: could not read $path: $err"
    }
  }
  return $prompt
}


# Whether the Colvars module supports customFunction (built with Lepton)
# Returns 1, 0, or "" if unknown (no module). Uses "cv buildfeatures" if available;
# with older versions, a small colvar using customFunction is defined and deleted.
proc ::CVDash::LLM::llm_lepton_available {} {
  if { $::CVDash::LLM::llm_lepton ne "" } {
    return $::CVDash::LLM::llm_lepton
  }
  if { [catch { cv version }] } {
    return ""
  }
  if { ![catch { cv buildfeatures } features] } {
    set ::CVDash::LLM::llm_lepton [expr { "lepton" in $features }]
    return $::CVDash::LLM::llm_lepton
  }
  set probe "colvar {
    name __cv_dashboard_lepton_probe
    customFunction x
    distance {
        name x
        group1 {
            dummyAtom (0.0, 0.0, 0.0)
        }
        group2 {
            dummyAtom (1.0, 0.0, 0.0)
        }
    }
}"
  if { [catch { ::CVDash::Core::try_config $probe } err] } { return "" }
  if { $err eq "" } {
    set ::CVDash::LLM::llm_lepton 1
  } elseif { [string match -nocase "*lepton*" $err] } {
    set ::CVDash::LLM::llm_lepton 0
  }
  return $::CVDash::LLM::llm_lepton
}


proc ::CVDash::LLM::llm_truncate { text max } {
  if { [string length $text] > $max } {
    return "[string range $text 0 $max]\n... (truncated)"
  }
  return $text
}


# Short description of an atom for labels
proc ::CVDash::LLM::llm_atom_desc { molid index } {
  set sel [atomselect $molid "index $index"]
  lassign [lindex [$sel get {serial name resname resid segname chain}] 0] serial name resname resid seg chain
  $sel delete
  return "atom $serial (index $index): $name $resname $resid segname '$seg' chain '$chain'"
}


# Summary of the molecule and Dashboard state, sent with the first request
proc ::CVDash::LLM::llm_molecule_context {} {
  set molid $::CVDash::Core::molid
  set ctx ""
  if { $molid < 0 || [lsearch [molinfo list] $molid] < 0 } {
    return "No molecule is loaded.\n"
  }

  set all [atomselect $molid all]
  append ctx "Molecule: [molinfo $molid get name] ([$all num] atoms,\
[molinfo $molid get numframes] frames, current frame [molinfo $molid get frame])\n"

  # Files containing coordinates of all atoms, usable as refPositionsFile
  set coord_files [list]
  foreach file [lindex [molinfo $molid get filename] 0] type [lindex [molinfo $molid get filetype] 0] {
    if { $type eq "pdb" || $type eq "xyz" } {
      lappend coord_files $file
    }
  }
  if { [llength $coord_files] > 0 } {
    append ctx "Coordinate files with all atoms, loaded in VMD: [join $coord_files {, }]\n"
  }

  foreach cat { protein nucleic water lipid ion } {
    set sel [atomselect $molid $cat]
    set n [$sel num]
    $sel delete
    if { $n > 0 } { append ctx "  $cat: $n atoms\n" }
  }

  # Segments with residue ranges
  set segs [lsort -unique [$all get segname]]
  append ctx "Segments (segname: chain, resid range, residues):\n"
  set i 0
  foreach seg $segs {
    if { [incr i] > 30 } { append ctx "  ... ([llength $segs] segments in total)\n"; break }
    set sel [atomselect $molid "segname \"$seg\""]
    set resids [lsort -integer -unique [$sel get resid]]
    set chains [lsort -unique [$sel get chain]]
    set resnames [lsort -unique [$sel get resname]]
    if { [llength $resnames] > 12 } {
      set resnames "[lrange $resnames 0 11] ..."
    }
    append ctx "  '$seg': chain $chains, resid [lindex $resids 0] to [lindex $resids end],\
[llength $resids] residues ($resnames)\n"
    $sel delete
    foreach c $chains { lappend chain_segs($c) $seg }
  }
  $all delete
  foreach c [lsort [array names chain_segs]] {
    if { [llength $chain_segs($c)] > 1 } {
      append ctx "  (chain $c is shared by segments [join $chain_segs($c) {, }]: select one of\
them by segname)\n"
    }
  }

  # Residue types other than protein and nucleic acids (water, ions, lipids, ligands...),
  # with the atom names to use in selections
  set other [atomselect $molid "not (protein or nucleic)"]
  if { [$other num] > 0 } {
    append ctx "Residue types other than protein and nucleic acids (resname (category): copies,\
atom names of the first copy; heavy atoms only for large residues):\n"
    set resnames [lsort -unique [$other get resname]]
    set i 0
    foreach rn $resnames {
      if { [incr i] > 20 } { append ctx "  ... ([llength $resnames] residue names in total)\n"; break }
      set sel [atomselect $molid "resname \"$rn\""]
      set residues [lsort -unique [$sel get residue]]
      $sel delete
      set first [atomselect $molid "residue [lindex $residues 0]"]
      set names [$first get name]
      set category "other"
      foreach cat { water ion lipid } {
        set c [atomselect $molid "residue [lindex $residues 0] and $cat"]
        if { [$c num] > 0 } { set category $cat }
        $c delete
      }
      $first delete
      if { [llength $names] > 40 } {
        set heavy [atomselect $molid "residue [lindex $residues 0] and noh"]
        set names "[$heavy get name] (and hydrogens)"
        $heavy delete
      }
      if { [llength $names] > 80 } { set names "[lrange $names 0 79] ..." }
      append ctx "  $rn ($category): [llength $residues] ($names)\n"
    }
  }
  $other delete

  # Selection texts of representations
  set numreps [molinfo $molid get numreps]
  if { $numreps > 0 } {
    append ctx "VMD representations (selection texts):\n"
    for { set i 0 } { $i < $numreps } { incr i } {
      append ctx "  [lindex [molinfo $molid get [list [list selection $i]]] 0]\n"
    }
  }

  # Labels picked by the user
  foreach { obj n } { Atoms 1 Bonds 2 Angles 3 Dihedrals 4 } {
    set labels [list]
    foreach l [label list $obj] {
      if { [lindex $l 2] == "hide" } { continue }
      set atoms [list]
      for { set k 0 } { $k < $n } { incr k } {
        lassign [lindex $l $k] m index
        if { $m != $molid } { continue }
        lappend atoms [llm_atom_desc $m $index]
      }
      if { [llength $atoms] == $n } { lappend labels [join $atoms "; "] }
    }
    if { [llength $labels] > 0 } {
      append ctx "VMD labels ($obj):\n"
      foreach l [lrange $labels 0 19] { append ctx "  $l\n" }
    }
  }
  return $ctx
}


# Long lines (e.g. reference positions) tell the model nothing: keep their start only
proc ::CVDash::LLM::llm_shorten_lines { text { max 300 } } {
  return [join [lmap l [split $text "\n"] {
    expr { [string length $l] > $max ? "[string range $l 0 80] ... (long line not shown)" : $l }
  }] "\n"]
}


# Colvars state: units, existing colvars and biases
proc ::CVDash::LLM::llm_colvars_context {} {
  set ctx ""
  set units ""
  catch { set units [cv units] }
  if { $units eq "" } { set units real }
  append ctx "Colvars unit system: $units\n"

  # As written by the user, with its comments
  set cfg ""
  catch { set cfg [string trim [llm_shorten_lines [::CVDash::Core::whole_config]]] }
  if { $cfg eq "" } {
    append ctx "No colvars or biases are currently defined.\n"
  } else {
    append ctx "Currently defined colvars and biases:\n```colvars\n[llm_truncate $cfg 6000]\n```\n"
  }
  return $ctx
}


# Top-level blocks of a configuration, as a list of {keyword body} pairs
# Returns {blocks error}; error is "" if the braces are balanced
proc ::CVDash::LLM::llm_config_blocks { text } {
  # Comments may contain anything, including braces
  regsub -all -line {#.*$} $text "" text
  set blocks [list]
  set depth 0
  set start 0
  set len [string length $text]
  for { set i 0 } { $i < $len } { incr i } {
    set c [string index $text $i]
    if { $c eq "\{" } {
      if { $depth == 0 } {
        regexp {(\S*)\s*$} [string range $text 0 [expr { $i - 1 }]] -> keyword
        set start $i
      }
      incr depth
    } elseif { $c eq "\}" } {
      incr depth -1
      if { $depth < 0 } {
        return [list $blocks "there is a closing brace \} without a matching opening brace"]
      }
      if { $depth == 0 } {
        lappend blocks [list $keyword [string range $text [expr { $start + 1 }] [expr { $i - 1 }]]]
      }
    }
  }
  if { $depth > 0 } {
    return [list $blocks "$depth closing brace(s) \} missing"]
  }
  return [list $blocks ""]
}


# Check a generated configuration for frequent mistakes of language models.
# Returns a list of problems, as sentences for the model (empty if none found)
# Placeholders <<...>> left by the model for information that only the user can give
# (e.g. a position that is not in the context). Returns the list of their descriptions.
proc ::CVDash::LLM::llm_placeholders { text } {
  set found [list]
  foreach { match what } [regexp -all -inline {<<([^<>\n]*)>>} $text] {
    if { [string trim $what] ni $found } { lappend found [string trim $what] }
  }
  return $found
}


proc ::CVDash::LLM::llm_check_config { text } {
  set problems [list]
  set bias_keywords { abf abmd ALB harmonic harmonicWalls histogram histogramRestraint linear
    metadynamics reweightaMD opes_metad }
  lassign [llm_config_blocks $text] blocks error
  if { $error ne "" } { lappend problems "Unbalanced braces: $error." }

  set colvars [list]
  catch { set colvars [::CVDash::Core::colvars] }
  foreach b $blocks {
    lassign $b keyword body
    if { [string equal -nocase $keyword colvar] && [regexp -nocase -line {^\s*name\s+(\S+)} $body -> name] } {
      lappend colvars $name
    }
  }
  foreach b $blocks {
    lassign $b keyword body
    if { [string equal -nocase $keyword colvar] } { continue }
    if { [lsearch -nocase -exact $bias_keywords $keyword] < 0 } {
      if { [string equal -nocase $keyword bias] } {
        lappend problems "\"bias \{ ... \}\" is not valid: a bias block starts with the keyword\
of its type, for example harmonic \{ ... \}, harmonicWalls \{ ... \}, metadynamics \{ ... \} or\
opes_metad \{ ... \}."
      } else {
        lappend problems "\"$keyword \{ ... \}\" is not a valid top-level block: use colvar \{ ... \}\
or a bias keyword ([join $bias_keywords {, }])."
      }
      continue
    }
    # Colvars used by a bias must exist
    if { [regexp -nocase -line {^\s*colvars\s+(.*?)\s*$} $body -> names] } {
      if { [string first "\{" $names] >= 0 } {
        lappend problems "The \"colvars\" line of the $keyword bias must list the names of colvars\
defined in colvar \{ ... \} blocks: components cannot be defined inside a bias."
        continue
      }
      # Words, not a Tcl list: the text comes from the model
      foreach name [regexp -all -inline {\S+} $names] {
        if { $name ni $colvars } {
          lappend problems "The $keyword bias uses the colvar \"$name\", which is not defined in\
the configuration nor among the existing colvars."
        }
      }
    } else {
      lappend problems "The $keyword bias has no \"colvars\" line listing the colvars it acts on."
    }
  }

  # Wildcards instead of regular expressions (checked without VMD as well)
  set selections [list]
  foreach line [split $text "\n"] {
    set sel [::CVDash::Config::selection_comment $line]
    if { $sel eq "" || $sel in $selections } { continue }
    set wildcards [llm_selection_wildcards $sel]
    if { [llength $wildcards] > 0 } {
      set fixes [join [lmap w $wildcards { format "%s instead of %s" [lindex $w 1] [lindex $w 0] }] ", "]
      lappend problems "The selection \"$sel\" uses shell-style wildcards, which VMD does not\
have: * and ? only work inside a regular expression in double quotes, which must match the\
whole name (\".*\" is any text, \".\" any single character). Write $fixes."
      continue
    }
    lappend selections $sel
  }

  # Atom selections must be valid and match atoms of the loaded molecule
  if { [info commands atomselect] ne "" && [info exists ::CVDash::Core::molid] && \
       $::CVDash::Core::molid >= 0 } {
    foreach sel $selections {
      # (to be completed by the user)
      if { [string first "<<" $sel] >= 0 } { continue }
      if { [catch { atomselect $::CVDash::Core::molid $sel } as] } {
        lappend problems "The selection \"$sel\" is not valid VMD selection syntax\
([lindex [split $as "\n"] 0])."
        continue
      }
      set n [$as num]
      $as delete
      if { $n == 0 } {
        set msg "The selection \"$sel\" matches no atoms in the loaded molecule"
        set empty [llm_empty_selection_terms $sel]
        if { [llength $empty] > 0 } {
          append msg " (the molecule has no atoms at all matching:\
\"[join $empty {", "}]\")"
        }
        append msg ": write a selection for the atoms that the user asked for, with names from the\
molecule summary (check the atom names listed there for that residue type). Only if the\
molecule does not contain such atoms at all, do not write a configuration: tell the user."
        lappend problems $msg
      }
    }
  }
  return $problems
}


# Load the colvar and bias blocks of a configuration in the Colvars module as a test, then
# delete them: Colvars checks all keywords and values. Names get a temporary suffix, so that
# existing objects are not affected; global keywords are left out.
# Returns the error message of Colvars, or "" if the configuration loaded without error
# (or if the test cannot be done, e.g. outside of VMD).
proc ::CVDash::LLM::llm_dry_run { text } {
  if { [info commands cv] eq "" || [info commands ::CVDash::Core::try_config] eq "" } {
    return ""
  }
  set suffix "__dryrun"

  # Atom numbers and reference coordinate files, as when applying
  if { [catch {
    ::CVDash::Core::ensure
    set text [lindex [::CVDash::Config::update_selections $text $::CVDash::Core::molid] 0]
  }] } { return "" }
  lassign [llm_config_blocks $text] blocks error
  if { $error ne "" } { return "" }

  # Names defined by the configuration
  set names [list]
  foreach b $blocks {
    lassign $b keyword body
    if { [regexp -nocase -line {^\s*name\s+(\S+)} [llm_block_top_level $body] -> name] } {
      lappend names $name
    }
  }
  set map [list]
  foreach n $names { lappend map $n "$n$suffix" }

  # Rename the objects, and the colvars that the biases use (top level of each block only:
  # components may have names too)
  set dry ""
  set has_opes 0
  foreach b $blocks {
    lassign $b keyword body
    if { [string equal -nocase $keyword opes_metad] } { set has_opes 1 }
    set out ""
    set depth 0
    foreach line [split $body "\n"] {
      if { $depth == 0 } {
        if { [regexp -nocase {^(\s*name\s+)(\S+)(.*)$} $line -> pre name post] && $name in $names } {
          set line "$pre$name$suffix$post"
        } elseif { [regexp -nocase {^(\s*colvars\s+)(.*)$} $line -> pre list] } {
          set line "$pre[join [lmap c [regexp -all -inline {\S+} $list] {
            expr { $c in $names ? "$c$suffix" : $c } }] { }]"
        }
      }
      append out "$line\n"
      incr depth [expr { [regexp -all {\{} $line] - [regexp -all {\}} $line] }]
    }
    append dry "$keyword \{$out\}\n\n"
  }
  if { $dry eq "" } { return "" }

  # Colvars versions before the fix of OPES with restart frequency 0 (as in VMD) crash
  if { $has_opes } {
    catch { cv config "colvarsRestartFrequency 1000000000" }
  }
  # (an error raised here means that no test was possible, e.g. while a movie is made)
  if { [catch { ::CVDash::Core::try_config $dry } message] || $message eq "" } { return "" }
  set message [string trim [string map [list $suffix ""] $message]]
  return $message
}


# Shell-style wildcards in a selection, which models often write instead of VMD's regular
# expressions: C* without quotes (a syntax error), "C*" in double quotes (a valid regular
# expression for zero or more C, which silently selects atoms named C), or a pattern in
# single quotes (taken literally). Returns a list of {written replacement}
proc ::CVDash::LLM::llm_selection_wildcards { sel } {
  set found [list]
  # Quoted strings first; what remains is unquoted
  set unquoted $sel
  foreach { match dq sq } [regexp -all -inline {"([^"]*)"|'([^']*)'} $sel] {
    set unquoted [string map [list $match " "] $unquoted]
    if { [string index $match 0] eq "\"" } {
      # * or ? directly after a plain character (not after ., ] or ), as in .* [AB]? (CA|CB)?)
      if { [regexp {(?:^|[^.\])\\])[*?]} $dq] } {
        lappend found [list $match "\"[llm_glob_to_regex $dq]\""]
      }
    } elseif { [regexp {[*?\[\]|]} $sq] } {
      lappend found [list $match "\"[llm_glob_to_regex $sq]\""]
    }
  }
  foreach word [regexp -all -inline {\S*[*?]\S*} $unquoted] {
    lappend found [list $word "\"[llm_glob_to_regex $word]\""]
  }
  return $found
}


# Regular expression for a shell-style pattern: * and ? that are not already part of a
# regular expression (after ., ] or )) become .* and .
proc ::CVDash::LLM::llm_glob_to_regex { pattern } {
  set out ""
  set prev ""
  foreach c [split $pattern ""] {
    if { $c in {* ?} && $prev ni {. ] )} } {
      append out [expr { $c eq "*" ? ".*" : "." }]
    } else {
      append out $c
    }
    set prev $c
  }
  return $out
}


# Parts of an empty selection that match no atoms by themselves, when the selection is a
# simple combination of terms with "and" or "or" (for a more precise message)
proc ::CVDash::LLM::llm_empty_selection_terms { sel } {
  if { [regexp {[()]} $sel] || [regexp -nocase {\m(within|same|as|to)\M} $sel] } { return {} }
  # Split on the words "and" and "or"
  set terms [list]
  set term [list]
  foreach word [regexp -all -inline {\S+} $sel] {
    if { [string tolower $word] in { and or } } {
      lappend terms [join $term " "]
      set term [list]
    } else {
      lappend term $word
    }
  }
  lappend terms [join $term " "]
  set empty [list]
  foreach term $terms {
    if { $term eq "" || [string equal -nocase [lindex $term 0] not] } { continue }
    if { [catch { atomselect $::CVDash::Core::molid $term } as] } { continue }
    if { [$as num] == 0 } { lappend empty $term }
    $as delete
  }
  return $empty
}


# Lines of a block body outside of its nested blocks
proc ::CVDash::LLM::llm_block_top_level { body } {
  set out ""
  set depth 0
  foreach line [split $body "\n"] {
    if { $depth == 0 } { append out "$line\n" }
    incr depth [expr { [regexp -all {\{} $line] - [regexp -all {\}} $line] }]
  }
  return $out
}


#################################################################
# Model lists
#################################################################

# URL of the model list, derived from the chat endpoint URL
# (.../chat/completions or .../messages -> .../models)
proc ::CVDash::LLM::llm_models_url { format url } {
  if { $format eq "ollama" } {
    if { ![regsub {/api/chat/?$} $url /api/tags murl] } { return "" }
    return $murl
  }
  if { ![regsub {/(chat/completions|messages)/?$} $url /models murl] } {
    return ""
  }
  if { $format eq "anthropic" } {
    # The default page size is small
    append murl "?limit=1000"
  }
  return $murl
}


# Extract model names from a model list response
# Returns {ok names} or {error message}
proc ::CVDash::LLM::llm_parse_models { format response } {
  lassign [llm_decode_response $response] status r
  if { $status eq "error" } { return [list error $r] }
  # Ollama's native list is "models" with "name"; others are "data" with "id"
  if { $format eq "ollama" && [dict exists $r models] } {
    set list [dict get $r models]
    set field name
  } elseif { [dict exists $r data] } {
    set list [dict get $r data]
    set field id
  } else {
    return [list error "Unexpected response:\n[string range $response 0 500]"]
  }
  set names [list]
  foreach m $list {
    if { [catch { set id [dict get $m $field] }] } { continue }
    # Google lists names as models/<name>
    regsub {^models/} $id {} id
    lappend names $id
  }
  if { $format ne "anthropic" } {
    # Anthropic lists the newest models first; others have no useful order
    set names [lsort -dictionary $names]
  }
  return [list ok $names]
}
