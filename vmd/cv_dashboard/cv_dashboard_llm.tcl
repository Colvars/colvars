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
# Sections of this file (search for the title), with their main entry points:
# - JSON helpers: json_string (encoding), json_decode (decoding of responses)
# - Requests: llm_request_start (any HTTP request, with curl or Tcl http),
#   llm_build_request and llm_parse_response (formats), llm_send (chat request)
# - Prompt and context: llm_system_prompt, llm_molecule_context, llm_colvars_context;
#   automatic check of replies: llm_check_config, llm_dry_run (test load in Colvars)
# - Assistant panel in editor windows: llm_panel, llm_generate (user request),
#   llm_dispatch (send the conversation), llm_done (reply, check, correction rounds)
# - List of available models: llm_list_models; llm_probe_providers (choice of a
#   provider at startup, from the servers that list models)
# - Test of the selected model: llm_test_model
# - AI assistant tab of the main window: createAssistantTab

namespace eval ::cv_dashboard {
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

  variable llm_privacy_ok 0      ;# user acknowledged that data is sent to the endpoint
  variable llm_chan       ""     ;# handle of the running request, if any
  variable llm_callback   ""
  variable llm_tick_id    ""     ;# timer updating the status while a request runs
  variable llm_check_rounds 2    ;# automatic correction rounds after a failed check
  variable llm_last_request     ;# array indexed by editor type: last request sent, as a dict
  array set llm_last_request {}
  variable llm_history          ;# array indexed by editor type: list of {role content}
  array set llm_history {}
  variable llm_apply_error      ;# array indexed by editor type: error of the last failed Apply
  array set llm_apply_error {}
  variable llm_template         ;# array indexed by editor type: template the editor opened with
  array set llm_template { colvar "" bias "" }
}


#################################################################
# JSON helpers
#################################################################

# Escape a Tcl string as a JSON string literal (with quotes)
proc ::cv_dashboard::json_string { s } {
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
proc ::cv_dashboard::json_decode { text } {
  variable json_text $text
  variable json_pos 0
  set value [json_parse_value]
  json_skip_ws
  if { $json_pos < [string length $json_text] } {
    error "JSON: unexpected text at position $json_pos"
  }
  return $value
}

proc ::cv_dashboard::json_skip_ws {} {
  variable json_text
  variable json_pos
  if { [regexp -start $json_pos -indices {\A[ \t\r\n]+} $json_text match] } {
    set json_pos [expr { [lindex $match 1] + 1 }]
  }
}

proc ::cv_dashboard::json_parse_value {} {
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
proc ::cv_dashboard::json_parse_string {} {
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
proc ::cv_dashboard::llm_transport { url } {
  if { [auto_execok curl] ne "" } { return curl }
  if { [string match -nocase "http://*" $url] && ![catch { package require http }] } {
    return tcl
  }
  return none
}


proc ::cv_dashboard::llm_no_curl_message {} {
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
proc ::cv_dashboard::llm_request_start { url headers body timeout callback } {
  set transport [llm_transport $url]
  if { $transport eq "none" } {
    error [llm_no_curl_message]
  }
  if { $transport eq "tcl" } {
    return [llm_http_start $url $headers $body $timeout \
              [list ::cv_dashboard::llm_request_http_done $callback]]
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
  set ::cv_dashboard::llm_request_output($chan) ""
  set ::cv_dashboard::llm_request_file($chan) $bodyfile
  fileevent $chan readable [list ::cv_dashboard::llm_request_readable $chan $callback]
  return $chan
}


proc ::cv_dashboard::llm_request_readable { chan callback } {
  append ::cv_dashboard::llm_request_output($chan) [read $chan]
  if { ![eof $chan] } { return }
  # curl exits with nonzero status on errors; the messages are in the output (2>@1),
  # followed by a line with the HTTP code
  fconfigure $chan -blocking 1
  catch { close $chan }
  set output $::cv_dashboard::llm_request_output($chan)
  llm_request_release $chan
  set nl [string last "\n" $output]
  {*}$callback $chan [string trim [string range $output [expr { $nl + 1 }] end]] \
    [string range $output 0 [expr { $nl - 1 }]]
}


proc ::cv_dashboard::llm_request_http_done { callback token } {
  lassign [llm_http_result $token] code response
  catch { ::http::cleanup $token }
  {*}$callback $token $code $response
}


# Forget the output and delete the body file of a curl request
proc ::cv_dashboard::llm_request_release { chan } {
  unset -nocomplain ::cv_dashboard::llm_request_output($chan)
  if { [info exists ::cv_dashboard::llm_request_file($chan)] } {
    if { $::cv_dashboard::llm_request_file($chan) ne "" } {
      catch { file delete $::cv_dashboard::llm_request_file($chan) }
    }
    unset ::cv_dashboard::llm_request_file($chan)
  }
}


# Stop a running request: curl channel or Tcl http token
proc ::cv_dashboard::llm_abort { handle } {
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
proc ::cv_dashboard::llm_http_start { url headers body timeout callback } {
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
proc ::cv_dashboard::llm_http_result { token } {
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
namespace eval ::cv_dashboard {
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
proc ::cv_dashboard::llm_env_preferences {} {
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
    if { ![dict exists $::cv_dashboard::llm_preset_names $key] } {
      puts "Colvars Dashboard: unknown provider \"$name\" in COLVARS_AI_PROVIDERS\
        (known: [join [lsort -unique [dict keys $::cv_dashboard::llm_preset_names]] {, }])"
      continue
    }
    set preset [dict get $::cv_dashboard::llm_preset_names $key]
    if { $preset in $seen } { continue }
    lappend seen $preset
    lappend prefs [list $preset $model]
  }
  return $prefs
}


# Apply the preferences of COLVARS_AI_PROVIDERS: preferred models, and default provider
# (the first one listed, used if none of them answers at startup)
proc ::cv_dashboard::llm_apply_env_preferences {} {
  set prefs [llm_env_preferences]
  set ::cv_dashboard::llm_preferred_models [dict create]
  foreach p $prefs {
    lassign $p preset model
    if { $model ne "" } { dict set ::cv_dashboard::llm_preferred_models $preset $model }
  }
  if { [llength $prefs] == 0 } { return }
  set preset [lindex $prefs 0 0]
  set ::cv_dashboard::llm_default_preset $preset
  set ::cv_dashboard::llm_preset $preset
  lassign [dict get $::cv_dashboard::llm_presets $preset] \
    ::cv_dashboard::llm_format ::cv_dashboard::llm_url
  set ::cv_dashboard::llm_model [llm_preset_model $preset]
}


# Model selected with a preset: the preferred one from COLVARS_AI_PROVIDERS, if any,
# otherwise the default model of the preset ("" for local servers: their first model)
proc ::cv_dashboard::llm_preset_model { preset } {
  if { [dict exists $::cv_dashboard::llm_preferred_models $preset] } {
    return [dict get $::cv_dashboard::llm_preferred_models $preset]
  }
  return [lindex [dict get $::cv_dashboard::llm_presets $preset] 2]
}


# Names of the key variables, for the settings tab (three per line, to keep the tab narrow)
proc ::cv_dashboard::llm_key_variables_text {} {
  set names [dict values $::cv_dashboard::llm_key_variables]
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
proc ::cv_dashboard::llm_get_key {} {
  if { $::cv_dashboard::llm_key ne "" } {
    return $::cv_dashboard::llm_key
  }
  return [llm_provider_key $::cv_dashboard::llm_url]
}


# Key from the provider-specific environment variable for this URL, "" if none
proc ::cv_dashboard::llm_provider_key { url } {
  foreach { pattern var } $::cv_dashboard::llm_key_variables {
    if { [string match $pattern $url] && [info exists ::env($var)] } {
      return $::env($var)
    }
  }
  return ""
}


# Headers identifying the client to the API (version, key), for any request
proc ::cv_dashboard::llm_auth_headers { format key } {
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
proc ::cv_dashboard::llm_build_request { format model key system messages {max_tokens 16000} {num_ctx 0} } {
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
    append body ",\"stream\":false,\"options\":\{\"num_predict\":$::cv_dashboard::llm_ollama_max_output"
    if { $num_ctx > 0 } {
      append body ",\"num_ctx\":$num_ctx"
    }
    if { $::cv_dashboard::llm_ollama_options ne "" } {
      append body ",$::cv_dashboard::llm_ollama_options"
    }
    append body "\}"
  }
  append body "\}"
  return [list $body $headers]
}


# Decode a JSON response, and detect the error objects of the APIs
# Returns {ok dict} or {error message}
proc ::cv_dashboard::llm_decode_response { response } {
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
proc ::cv_dashboard::llm_content_text { content } {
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
proc ::cv_dashboard::llm_parse_response { format response } {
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
# Returns {blocks explanation}
proc ::cv_dashboard::llm_split_reply { text } {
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
    } elseif { [regexp {^\s*```\s*$} $line] } {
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


# Send a request asynchronously with the current settings
# callback is called with two extra arguments: status (ok, truncated, error) and text
proc ::cv_dashboard::llm_send { system messages callback } {
  if { $::cv_dashboard::llm_chan ne "" } {
    {*}$callback error "A request is already running."
    return
  }
  set format $::cv_dashboard::llm_format
  set url $::cv_dashboard::llm_url
  set model $::cv_dashboard::llm_model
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
  set ::cv_dashboard::llm_sent_chars $chars
  set ::cv_dashboard::llm_num_ctx 0
  if { $format eq "ollama" } {
    set ::cv_dashboard::llm_num_ctx [llm_ollama_num_ctx $url $model $chars]
  }

  lassign [llm_build_request $format $model [llm_get_key] $system $messages \
             $::cv_dashboard::llm_max_tokens $::cv_dashboard::llm_num_ctx] body headers
  if { [catch {
    set ::cv_dashboard::llm_chan [llm_request_start $url $headers $body $::cv_dashboard::llm_timeout \
                                    [list ::cv_dashboard::llm_send_done $format]]
  } err] } {
    {*}$callback error "Could not send the request: $err"
    return
  }
  set ::cv_dashboard::llm_callback $callback
}


# Process the result of a request sent by llm_send
proc ::cv_dashboard::llm_send_done { format handle code response } {
  # Ignore a cancelled request
  if { $handle ne $::cv_dashboard::llm_chan } { return }
  set callback $::cv_dashboard::llm_callback
  set ::cv_dashboard::llm_chan ""
  set ::cv_dashboard::llm_callback ""

  if { $code eq "000" || ![string is integer -strict $code] } {
    {*}$callback error "Could not reach $::cv_dashboard::llm_url\n[string trim $response]"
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
  set ::cv_dashboard::llm_input_warning ""
  if { $status ne "error" } {
    set ::cv_dashboard::llm_input_warning [llm_check_input_size $format $prompt_tokens]
  }
  {*}$callback $status $text
}


proc ::cv_dashboard::llm_cancel {} {
  if { $::cv_dashboard::llm_chan eq "" } { return }
  set handle $::cv_dashboard::llm_chan
  set callback $::cv_dashboard::llm_callback
  set ::cv_dashboard::llm_chan ""
  set ::cv_dashboard::llm_callback ""
  llm_abort $handle
  {*}$callback error "Request cancelled."
}


# Estimated number of tokens for a text of this many characters
proc ::cv_dashboard::llm_estimate_tokens { chars } {
  return [expr { int(ceil($chars / 4.0)) }]
}


# Warning if the server read clearly less input than was sent, which happens when its
# context window is too small (e.g. Ollama silently drops the start of the input,
# where the instructions are). Returns "" if no problem is detected.
proc ::cv_dashboard::llm_check_input_size { format prompt_tokens } {
  set sent [llm_estimate_tokens $::cv_dashboard::llm_sent_chars]
  if { ![string is integer -strict $prompt_tokens] || $prompt_tokens <= 0 } { return "" }
  if { $prompt_tokens >= 0.6 * $sent } { return "" }
  set msg "The model read only $prompt_tokens tokens of the input (about $sent were sent):\
its context window is too small, so the instructions and context were cut and the reply\
may be poor."
  if { $format eq "ollama" } {
    append msg " Increase \"Max context\" in the AI assistant tab (requested:\
$::cv_dashboard::llm_num_ctx tokens), or start a New conversation to send less."
  } elseif { [string match "*:11434/*" $::cv_dashboard::llm_url] } {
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
proc ::cv_dashboard::llm_ollama_num_ctx { url model chars } {
  set need [expr { [llm_estimate_tokens $chars] + $::cv_dashboard::llm_ollama_max_output }]
  set limit $::cv_dashboard::llm_max_context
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
proc ::cv_dashboard::llm_ollama_model_context { url model } {
  set key "$url $model"
  if { [info exists ::cv_dashboard::llm_model_context($key)] } {
    return $::cv_dashboard::llm_model_context($key)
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
  set ::cv_dashboard::llm_model_context($key) $max
  return $max
}


#################################################################
# Prompt and context
#################################################################

# System prompt: instructions file followed by the Dashboard templates
proc ::cv_dashboard::llm_system_prompt {} {
  set path [file join $::cv_dashboard::template_dir llm_prompt.txt]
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
    set path [file join $::cv_dashboard::template_dir $name]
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
proc ::cv_dashboard::llm_lepton_available {} {
  if { $::cv_dashboard::llm_lepton ne "" } {
    return $::cv_dashboard::llm_lepton
  }
  if { [catch { cv version }] } {
    return ""
  }
  if { ![catch { cv buildfeatures } features] } {
    set ::cv_dashboard::llm_lepton [expr { "lepton" in $features }]
    return $::cv_dashboard::llm_lepton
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
  if { [catch { cv config $probe } err] } {
    if { [string match -nocase "*lepton*" $err] } {
      set ::cv_dashboard::llm_lepton 0
    }
  } else {
    set ::cv_dashboard::llm_lepton 1
  }
  catch { cv colvar __cv_dashboard_lepton_probe delete }
  return $::cv_dashboard::llm_lepton
}


proc ::cv_dashboard::llm_truncate { text max } {
  if { [string length $text] > $max } {
    return "[string range $text 0 $max]\n... (truncated)"
  }
  return $text
}


# Short description of an atom for labels
proc ::cv_dashboard::llm_atom_desc { molid index } {
  set sel [atomselect $molid "index $index"]
  lassign [lindex [$sel get {serial name resname resid segname chain}] 0] serial name resname resid seg chain
  $sel delete
  return "atom $serial (index $index): $name $resname $resid segname '$seg' chain '$chain'"
}


# Summary of the molecule and Dashboard state, sent with the first request
proc ::cv_dashboard::llm_molecule_context {} {
  set molid $::cv_dashboard::mol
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


# Colvars state: units, existing colvars and biases
proc ::cv_dashboard::llm_colvars_context {} {
  set ctx ""
  set units ""
  catch { set units [cv units] }
  if { $units eq "" } { set units real }
  append ctx "Colvars unit system: $units\n"

  set cfg ""
  foreach cv [run_cv list] {
    append cfg "colvar {[get_cv_config $cv]}\n"
  }
  foreach bias [run_cv list biases] {
    lassign [get_bias_keyword_config $bias] keyword config
    if { $keyword == {} } { continue }
    append cfg "$keyword {$config}\n"
  }
  if { $cfg eq "" } {
    append ctx "No colvars or biases are currently defined.\n"
  } else {
    append ctx "Currently defined colvars and biases:\n```colvars\n[llm_truncate $cfg 6000]\n```\n"
  }
  return $ctx
}


# Top-level blocks of a configuration, as a list of {keyword body} pairs
# Returns {blocks error}; error is "" if the braces are balanced
proc ::cv_dashboard::llm_config_blocks { text } {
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
proc ::cv_dashboard::llm_placeholders { text } {
  set found [list]
  foreach { match what } [regexp -all -inline {<<([^<>\n]*)>>} $text] {
    if { [string trim $what] ni $found } { lappend found [string trim $what] }
  }
  return $found
}


# Selection text of a "# VMD_selection: <selection>" comment line (or with the former
# keyword "auto-updating selection"), or "" if the line is not such a comment ("##"
# disables the comment, as inserted by the editor helpers).
# The selection is the rest of the line; the older form, with the selection in double
# quotes, is still accepted (a selection never starts with a quote, which can only be found
# in quoted regular expressions, e.g. name "[CN].*").
# Also used when applying a configuration (substitute_atomselects)
proc ::cv_dashboard::selection_comment { line } {
  if { ![regexp {^\s*#\s*(?:VMD_selection|auto-updating selection):\s*(.*?)\s*$} $line -> sel] } {
    return ""
  }
  if { [string length $sel] >= 2 && [string index $sel 0] eq "\"" && [string index $sel end] eq "\"" } {
    set sel [string trim [string range $sel 1 end-1]]
  }
  return $sel
}


proc ::cv_dashboard::llm_check_config { text } {
  set problems [list]
  set bias_keywords { abf abmd ALB harmonic harmonicWalls histogram histogramRestraint linear
    metadynamics reweightaMD opes_metad }
  lassign [llm_config_blocks $text] blocks error
  if { $error ne "" } { lappend problems "Unbalanced braces: $error." }

  set colvars [list]
  catch { set colvars [run_cv list] }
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
    set sel [selection_comment $line]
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
  if { [info commands atomselect] ne "" && [info exists ::cv_dashboard::mol] && \
       $::cv_dashboard::mol >= 0 } {
    foreach sel $selections {
      # (to be completed by the user)
      if { [string first "<<" $sel] >= 0 } { continue }
      if { [catch { atomselect $::cv_dashboard::mol $sel } as] } {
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
proc ::cv_dashboard::llm_dry_run { text } {
  if { [info commands cv] eq "" || [info commands ::cv_dashboard::substitute_atomselects] eq "" } {
    return ""
  }
  if { [catch { cv version }] && [catch { cv molid $::cv_dashboard::mol }] } { return "" }
  set suffix "__dryrun"

  # Atom numbers and reference coordinate files, as when applying
  if { [catch { set text [substitute_atomselects $text] }] } { return "" }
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
  catch { set_default_temperature }

  set cvs_before [cv list]
  set biases_before [cv list biases]
  set failed [catch { cv config $dry } message]
  # Delete what the test created
  foreach b [cv list biases] {
    if { $b ni $biases_before } { catch { cv bias $b delete } }
  }
  foreach c [cv list] {
    if { $c ni $cvs_before } { catch { cv colvar $c delete } }
  }
  if { !$failed } { return "" }
  set message [string trim [string map [list $suffix ""] $message]]
  if { $message eq "" } { set message "(no error message)" }
  return $message
}


# Shell-style wildcards in a selection, which models often write instead of VMD's regular
# expressions: C* without quotes (a syntax error), "C*" in double quotes (a valid regular
# expression for zero or more C, which silently selects atoms named C), or a pattern in
# single quotes (taken literally). Returns a list of {written replacement}
proc ::cv_dashboard::llm_selection_wildcards { sel } {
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
proc ::cv_dashboard::llm_glob_to_regex { pattern } {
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
proc ::cv_dashboard::llm_empty_selection_terms { sel } {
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
    if { [catch { atomselect $::cv_dashboard::mol $term } as] } { continue }
    if { [$as num] == 0 } { lappend empty $term }
    $as delete
  }
  return $empty
}


# Lines of a block body outside of its nested blocks
proc ::cv_dashboard::llm_block_top_level { body } {
  set out ""
  set depth 0
  foreach line [split $body "\n"] {
    if { $depth == 0 } { append out "$line\n" }
    incr depth [expr { [regexp -all {\{} $line] - [regexp -all {\}} $line] }]
  }
  return $out
}


#################################################################
# Assistant panel in editor windows
#################################################################

# Create the assistant panel as child of parent; text_widget is the editor text
# type: colvar or bias
# The conversation is shown in a scrolling log above the request box; the caller should
# give the panel's grid row some weight so that the log expands with the window.
proc ::cv_dashboard::llm_panel { parent text_widget type } {
  set f $parent.assistant
  ttk::labelframe $f -text "AI assistant (describe what you want)" -padding 2 \
    -style cv.TLabelframe -labelanchor n

  tk::text $f.log -height 8 -width 40 -wrap word -font "Helvetica 10" -relief sunken \
    -borderwidth 1 -background "#f0f0f0" -state disabled -cursor arrow \
    -yscrollcommand [list $f.logsb set] -padx 4 -pady 2
  ttk::scrollbar $f.logsb -orient vertical -command [list $f.log yview]
  $f.log tag configure user_label -font "Helvetica 10 bold" -foreground "#1f4e9c" \
    -spacing1 6
  $f.log tag configure user -background "#dde6f5" -lmargin1 8 -lmargin2 8 -rmargin 4
  $f.log tag configure assistant_label -font "Helvetica 10 bold" -foreground "#2e6b2e" \
    -spacing1 6
  $f.log tag configure assistant -lmargin1 8 -lmargin2 8 -rmargin 4
  $f.log tag configure config -font "Helvetica 10 italic" -foreground "#2e6b2e" \
    -lmargin1 8 -lmargin2 8
  $f.log tag configure system -font "Helvetica 9 italic" -foreground "#707070" \
    -spacing1 4 -lmargin1 0 -lmargin2 8
  # Allow selecting and copying text from the read-only log
  bind $f.log <1> [list focus $f.log]

  tk::text $f.request -height 3 -width 40 -wrap word -undo 1 -background white -font "Helvetica 11"
  bind $f.request <Control-Return> "::cv_dashboard::llm_generate $type; break"
  bind $f.request <Tab> "focus \[tk_focusNext %W\]; break"
  # Hint shown over the request box while it is empty and not focused
  ttk::label $f.hint -foreground "#808080" -background white -font "Helvetica 11 italic" \
    -justify left \
    -text "Type here."
  bind $f.hint <1> [list focus $f.request]
  bind $f.request <FocusIn> [list ::cv_dashboard::llm_update_hint $f 1]
  bind $f.request <FocusOut> [list ::cv_dashboard::llm_update_hint $f 0]
  bind $f.request <<Modified>> [list ::cv_dashboard::llm_update_hint $f]
  bind $f.request <Configure> "$f.hint configure -wraplength \[expr {%w - 12}\]"

  ttk::button $f.generate -text "Send \[Ctrl-Enter\]" -padding "2 0 2 0" \
    -command [list ::cv_dashboard::llm_generate $type]
  ttk::button $f.fix -text "Fix error" -padding "2 0 2 0" -state disabled \
    -command [list ::cv_dashboard::llm_fix $type]
  ttk::button $f.cancel -text "Stop" -padding "2 0 2 0" -command ::cv_dashboard::llm_cancel \
    -state disabled
  ttk::button $f.new -text "New conversation" -padding "2 0 2 0" \
    -command [list ::cv_dashboard::llm_new_conversation $type]

  ttk::label $f.status -font $::cv_dashboard::font -text ""

  grid $f.log -row 0 -column 0 -columnspan 4 -sticky nsew -pady 2 -padx {2 0}
  grid $f.logsb -row 0 -column 4 -sticky ns -pady 2 -padx {0 2}
  grid $f.request -row 1 -column 0 -columnspan 5 -sticky nsew -pady 2 -padx 2
  grid $f.generate -row 2 -column 0 -sticky ew -pady 2 -padx 2
  grid $f.fix -row 2 -column 1 -sticky ew -pady 2 -padx 2
  grid $f.cancel -row 2 -column 2 -sticky ew -pady 2 -padx 2
  grid $f.new -row 2 -column 3 -columnspan 2 -sticky ew -pady 2 -padx 2
  grid $f.status -row 3 -column 0 -columnspan 4 -sticky w -pady 0 -padx 2
  # Debugging shortcut Ctrl-Shift-p: key events go to the focused widget, so bind on
  # the toplevel, which is reached from all its children
  bind [winfo toplevel $f] <Control-P> [list ::cv_dashboard::llm_show_prompt $type]
  llm_update_hint $f
  foreach c { 0 1 2 3 } { grid columnconfigure $f $c -weight 1 }
  grid rowconfigure $f 0 -weight 1

  set ::cv_dashboard::llm_panels($type) [list $f $text_widget]
  set ::cv_dashboard::llm_history($type) [list]
  set ::cv_dashboard::llm_apply_error($type) ""
  llm_status $type "Model: $::cv_dashboard::llm_model (change in the AI assistant tab)"
  return $f
}


# Show the hint in the request box of panel f only when it is empty and not focused
# focused: 1 or 0 when called on focus events, otherwise taken from the current focus
proc ::cv_dashboard::llm_update_hint { f { focused "" } } {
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


proc ::cv_dashboard::llm_status { type msg } {
  if { ![info exists ::cv_dashboard::llm_panels($type)] } { return }
  set f [lindex $::cv_dashboard::llm_panels($type) 0]
  if { [winfo exists $f] } { $f.status configure -text $msg }
}


# Append a message to the conversation log
# role: user, assistant, config (placeholder for a configuration placed in the editor),
# or system (status and error events)
proc ::cv_dashboard::llm_log { type role text } {
  if { ![info exists ::cv_dashboard::llm_panels($type)] } { return }
  set log [lindex $::cv_dashboard::llm_panels($type) 0].log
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
      if { $text ne "" } { $log insert end "$text\n" assistant }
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


proc ::cv_dashboard::llm_clear_log { type } {
  set log [lindex $::cv_dashboard::llm_panels($type) 0].log
  if { ![winfo exists $log] } { return }
  $log configure -state normal
  $log delete 1.0 end
  $log configure -state disabled
}


# Text of a recorded request (see llm_dispatch): everything sent to the model, and its reply
proc ::cv_dashboard::llm_format_prompt { req } {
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
proc ::cv_dashboard::llm_show_prompt { type } {
  set w .cv_dashboard_window.prompt_$type
  if { ![info exists ::cv_dashboard::llm_last_request($type)] } {
    tk_messageBox -icon info -title "Colvars Dashboard: AI assistant" \
      -parent [winfo toplevel [lindex $::cv_dashboard::llm_panels($type) 0]] \
      -message "No request was sent from this editor yet."
    return
  }
  set text [llm_format_prompt $::cv_dashboard::llm_last_request($type)]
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
      -command [list ::cv_dashboard::llm_copy_prompt $type]
    ttk::button $w.save -text "Save..." -padding "2 0 2 0" \
      -command [list ::cv_dashboard::llm_save_prompt $type]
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
  wm title $w "Last request to the AI assistant ([expr { $type eq "bias" ? "bias" : "colvar" }] editor)"
  $w.text configure -state normal
  $w.text delete 1.0 end
  $w.text insert 1.0 $text
  $w.text configure -state disabled
  raise $w
  focus $w.text
}


# Copy the full text of the last request to the clipboard
proc ::cv_dashboard::llm_copy_prompt { type } {
  set w .cv_dashboard_window.prompt_$type
  clipboard clear -displayof $w
  clipboard append -displayof $w -- [$w.text get 1.0 end-1c]
}


proc ::cv_dashboard::llm_save_prompt { type } {
  set file [tk_getSaveFile -parent .cv_dashboard_window.prompt_$type \
    -title "Save the request" -initialfile "colvars_assistant_request.txt"]
  if { $file eq "" } { return }
  if { [catch {
    set f [open $file w]
    fconfigure $f -encoding utf-8
    puts -nonewline $f [llm_format_prompt $::cv_dashboard::llm_last_request($type)]
    close $f
  } err] } {
    tk_messageBox -icon error -title "Colvars Dashboard" -message "Could not save the file: $err"
  }
}


# Called by edit_apply when applying the editor content failed
proc ::cv_dashboard::llm_apply_failed { type message } {
  if { ![info exists ::cv_dashboard::llm_panels($type)] } { return }
  set f [lindex $::cv_dashboard::llm_panels($type) 0]
  if { ![winfo exists $f] } { return }
  if { [string trim $message] eq "" } { set message "(no error message)" }
  set ::cv_dashboard::llm_apply_error($type) $message
  $f.fix configure -state normal
  llm_status $type "Apply failed: the error will be sent with the next request (or press Fix error)"
  llm_log $type system "Apply failed:\n[llm_truncate [string trim $message] 500]"
}


# Ask the model to correct the configuration after a failed Apply
proc ::cv_dashboard::llm_fix { type } {
  lassign $::cv_dashboard::llm_panels($type) f text_widget
  if { [string trim [$f.request get 1.0 end-1c]] eq "" } {
    $f.request insert 1.0 "Correct the configuration so that it applies without this error."
  }
  llm_generate $type
}


# Which existing objects the editor content replaces when applied, for the model
proc ::cv_dashboard::llm_editing_context { type } {
  set kind [expr { $type eq "bias" ? "bias" : "colvar" }]
  if { [llength $::cv_dashboard::being_edited] > 0 } {
    set ctx "This editor was opened on existing objects, which are replaced when it is applied:\
[join [lmap n $::cv_dashboard::being_edited { list $kind $n }] {, }].\n"
  } else {
    set ctx "This editor was opened to create new objects.\n"
  }
  append ctx "Other existing objects that the editor content redefines (same name) are\
replaced after the user confirms; existing objects not in the editor are left unchanged.\n"
  return $ctx
}


proc ::cv_dashboard::llm_new_conversation { type } {
  set ::cv_dashboard::llm_history($type) [list]
  llm_clear_log $type
  llm_status $type "New conversation"
}


proc ::cv_dashboard::llm_generate { type } {
  lassign $::cv_dashboard::llm_panels($type) f text_widget
  set request [string trim [$f.request get 1.0 end-1c]]
  if { $request eq "" } { return }

  if { !$::cv_dashboard::llm_privacy_ok } {
    set answer [tk_messageBox -icon info -type okcancel -parent [winfo toplevel $f] \
      -title "Colvars Dashboard: AI assistant" \
      -message "Your request will be sent to $::cv_dashboard::llm_url" \
      -detail "It includes a summary of the loaded molecule (residue and atom names, selections,\
labels), the currently defined colvars and biases, and the text of the editor.\n\n\
Generated configurations can be wrong: always check them before use."]
    if { $answer ne "ok" } { return }
    set ::cv_dashboard::llm_privacy_ok 1
  }

  # Molecule summary goes with the first message of a conversation only
  set content ""
  if { [llength $::cv_dashboard::llm_history($type)] == 0 } {
    append content "# Context\n[llm_molecule_context]\n"
    append content "This is the [expr {$type eq "bias" ? "bias" : "colvar"}] editor of the Dashboard.\n"
  }
  append content "[llm_colvars_context]\n"
  append content [llm_editing_context $type]
  set current [$text_widget get 1.0 end-1c]
  # The starting template of a new editor is an example for people: the model writes the
  # configuration from scratch
  if { [string trim $current] eq "" ||
       [string trim $current] eq [string trim $::cv_dashboard::llm_template($type)] } {
    append content "The editor is currently empty.\n"
  } else {
    append content "Current editor content:\n```colvars\n[llm_truncate $current 8000]\n```\n"
  }
  set apply_error $::cv_dashboard::llm_apply_error($type)
  if { $apply_error ne "" } {
    append content "\n# Error\nApplying the current editor content failed with this error from\
Colvars:\n```\n[llm_truncate [string trim $apply_error] 3000]\n```\n"
  }
  append content "\n# Request\n$request\n"

  set messages $::cv_dashboard::llm_history($type)
  lappend messages [list user $content]

  $f.request delete 1.0 end
  llm_log $type user $request
  llm_dispatch $type $messages $request 0
}


# Send the conversation (messages) of editor type; request is the user's request,
# round counts the automatic correction rounds
proc ::cv_dashboard::llm_dispatch { type messages request round } {
  lassign $::cv_dashboard::llm_panels($type) f text_widget
  $f.generate configure -state disabled
  $f.cancel configure -state normal
  set system [llm_system_prompt]
  # Kept for "Show prompt"
  set ::cv_dashboard::llm_last_request($type) [dict create \
    time [clock format [clock seconds] -format "%Y-%m-%d %H:%M:%S"] \
    format $::cv_dashboard::llm_format url $::cv_dashboard::llm_url \
    model $::cv_dashboard::llm_model round $round system $system messages $messages \
    status "" reply ""]
  llm_send $system $messages \
    [list ::cv_dashboard::llm_done $type $messages $request $round]
  if { $::cv_dashboard::llm_chan ne "" } {
    llm_tick $type $::cv_dashboard::llm_model $::cv_dashboard::llm_format [clock seconds]
  }
}



# Status while a request runs, with the time elapsed, so that a slow reply (e.g. a local
# model being loaded) is not mistaken for a frozen interface. start: in seconds
proc ::cv_dashboard::llm_waiting_message { what model format start } {
  set elapsed [expr { [clock seconds] - $start }]
  set msg "$what $model..."
  if { $elapsed > 0 } { append msg " $elapsed s" }
  # Ollama loads models on demand
  if { $format eq "ollama" && $elapsed >= 10 } {
    append msg " (the model may be loading)"
  }
  return $msg
}


proc ::cv_dashboard::llm_tick { type model format start } {
  catch { after cancel $::cv_dashboard::llm_tick_id }
  set ::cv_dashboard::llm_tick_id ""
  if { $::cv_dashboard::llm_chan eq "" } { return }
  llm_status $type [llm_waiting_message "Waiting for" $model $format $start]
  set ::cv_dashboard::llm_tick_id \
    [after 1000 [list ::cv_dashboard::llm_tick $type $model $format $start]]
}


# Put the configuration of a reply in the editor, and the rest of the reply in the log
# The fenced code block is the new editor content; the rest is explanation.
# When there are several, the last one is used (usually a revision of the earlier ones)
# Returns {configuration status_message}, with an empty configuration if there is none
proc ::cv_dashboard::llm_place_reply { type text } {
  lassign $::cv_dashboard::llm_panels($type) f text_widget
  lassign [llm_split_reply $text] blocks explanation
  set nblocks [llength $blocks]
  llm_log $type assistant $explanation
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
  set nlines [llength [split [string trimright $cfg "\n"] "\n"]]
  set lines "$nlines line[expr {$nlines == 1 ? "" : "s"}]"
  if { $nblocks > 1 } {
    llm_log $type config "\[the reply contained $nblocks configurations; the last one ($lines)\
was placed in the editor\]"
  } else {
    llm_log $type config "\[configuration placed in the editor, $lines\]"
  }
  return [list $cfg "Editor updated: review, then Apply (Ctrl-z to undo)"]
}


# Highlight the placeholders <<...>> of the editor text
proc ::cv_dashboard::llm_highlight_placeholders { text_widget } {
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
proc ::cv_dashboard::llm_reply_problems { cfg } {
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
proc ::cv_dashboard::llm_done { type messages request round status text } {
  catch { after cancel $::cv_dashboard::llm_tick_id }
  set ::cv_dashboard::llm_tick_id ""
  if { [info exists ::cv_dashboard::llm_last_request($type)] } {
    dict set ::cv_dashboard::llm_last_request($type) status $status
    dict set ::cv_dashboard::llm_last_request($type) reply $text
  }
  lassign $::cv_dashboard::llm_panels($type) f text_widget
  if { ![winfo exists $f] } { return }
  $f.generate configure -state normal
  $f.cancel configure -state disabled

  if { $status eq "error" } {
    llm_status $type "Error"
    llm_log $type system "Request failed: [llm_truncate [string trim $text] 300]"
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
  set ::cv_dashboard::llm_history($type) $messages
  # The Apply error (if any) was sent with this request
  set ::cv_dashboard::llm_apply_error($type) ""
  $f.fix configure -state disabled

  lassign [llm_place_reply $type $text] cfg msg
  set problems [expr { $cfg eq "" ? [list] : [llm_reply_problems $cfg] }]
  if { [llength $problems] > 0 } {
    set list "- [join $problems "\n- "]"
    # Shorter version for the log (Colvars errors may list all available keywords)
    set short "- [join [lmap p $problems { llm_truncate $p 400 }] "\n- "]"
    if { $round < $::cv_dashboard::llm_check_rounds && $status ne "truncated" } {
      incr round
      llm_log $type system "Automatic check: [llength $problems] problem(s) found, asking for\
a correction ($round of $::cv_dashboard::llm_check_rounds):\n$short"
      lappend messages [list user "# Problems found by the Dashboard\nThe configuration in your\
last reply has these problems:\n$list\nCorrect them, and reply with the complete corrected\
configuration.\n"]
      llm_dispatch $type $messages $request $round
      return
    }
    llm_log $type system "Automatic check: problems remain, correct them before Apply:\n$short"
    set msg "Editor updated, but the automatic check found problems (see the conversation)"
  }

  set missing [llm_placeholders $cfg]
  if { [llength $missing] > 0 } {
    llm_log $type system "The configuration has [llength $missing] placeholder(s) to replace\
before Apply: <<[join $missing {>>, <<}]>>"
    if { [llength $problems] == 0 } {
      set msg "Editor updated: replace the highlighted placeholders, then Apply"
    }
    llm_highlight_placeholders $text_widget
  }

  if { $status eq "truncated" } {
    append msg " - reply was truncated"
    llm_log $type system "The reply was truncated (maximum output length reached)."
  }
  set warning $::cv_dashboard::llm_input_warning
  if { $warning ne "" } {
    set msg "Warning: input was cut (context too small), see the conversation"
    llm_log $type system "Warning: $warning"
    llm_warn_input_once [winfo toplevel $f] $warning
  }
  llm_status $type $msg
}


# Show the truncated-input warning in a dialog, once per session
proc ::cv_dashboard::llm_warn_input_once { parent warning } {
  if { $::cv_dashboard::llm_input_warned } { return }
  set ::cv_dashboard::llm_input_warned 1
  tk_messageBox -icon warning -title "Colvars Dashboard: AI assistant" -parent $parent \
    -message "The model could not read the whole request." -detail $warning
}


#################################################################
# List of available models
#################################################################

# URL of the model list, derived from the chat endpoint URL
# (.../chat/completions or .../messages -> .../models)
proc ::cv_dashboard::llm_models_url { format url } {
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
proc ::cv_dashboard::llm_parse_models { format response } {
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


# Settings that determine whether the server can be reached
proc ::cv_dashboard::llm_connection_settings {} {
  return [list $::cv_dashboard::llm_format $::cv_dashboard::llm_url [llm_get_key]]
}


# List the models again if the connection settings changed since the last list
# (called when leaving the URL or key fields, or pressing Return in them)
proc ::cv_dashboard::llm_models_refresh { args } {
  if { [llm_connection_settings] ne $::cv_dashboard::llm_models_settings } {
    llm_list_models 0
  }
}


# Query the model list from the current endpoint, asynchronously
# With interactive = 1, errors are shown in a dialog; otherwise only in the AI assistant tab
proc ::cv_dashboard::llm_list_models { interactive } {
  set status_label .cv_dashboard_window.tabs.assistant.llm_models_status
  if { $::cv_dashboard::llm_models_chan ne "" } {
    # Abandon the previous query (e.g. the preset was changed again)
    set chan $::cv_dashboard::llm_models_chan
    set ::cv_dashboard::llm_models_chan ""
    llm_abort $chan
  }
  set format $::cv_dashboard::llm_format
  set ::cv_dashboard::llm_models_settings [llm_connection_settings]
  set murl [llm_models_url $format $::cv_dashboard::llm_url]
  if { $murl eq "" } {
    llm_models_done $interactive error \
      "Cannot find the model list: the endpoint URL should end with /chat/completions, /messages, or /api/chat (Ollama)."
    return
  }
  if { [catch {
    set ::cv_dashboard::llm_models_chan [llm_request_start $murl \
      [llm_auth_headers $format [llm_get_key]] "" 20 [list ::cv_dashboard::llm_models_got $format $interactive]]
  } err] } {
    llm_models_done $interactive error $err
    return
  }
  set ::cv_dashboard::llm_models_state ""
  catch { $status_label configure -text "Connecting..." }
}


proc ::cv_dashboard::llm_models_got { format interactive handle code response } {
  # Ignore a query that was abandoned
  if { $handle ne $::cv_dashboard::llm_models_chan } { return }
  set ::cv_dashboard::llm_models_chan ""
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


proc ::cv_dashboard::llm_models_done { interactive status result } {
  set settings .cv_dashboard_window.tabs.assistant
  if { $status eq "ok" } {
    set ::cv_dashboard::llm_models $result
    set ::cv_dashboard::llm_models_state ok
    catch { $settings.llm_model configure -values $result }
    # Local servers only list models that the user installed: pick one if none is set
    if { $::cv_dashboard::llm_model eq "" && [string match "*(local)" $::cv_dashboard::llm_preset] } {
      set ::cv_dashboard::llm_model [lindex $result 0]
    }
    llm_models_status_update
  } else {
    set ::cv_dashboard::llm_models [list]
    set ::cv_dashboard::llm_models_state error
    catch { $settings.llm_model configure -values {} }
    # First line of the error, which is often enough to tell the cause (key, address...)
    set reason [string trim [lindex [split [string trim $result] "\n"] 0]]
    if { [string length $reason] > 80 } { set reason "[string range $reason 0 76]..." }
    catch { $settings.llm_models_status configure -text "Could not connect: $reason" }
    if { $interactive } {
      tk_messageBox -icon error -title "Colvars Dashboard: AI assistant" -parent .cv_dashboard_window \
        -message "Could not list the available models." -detail [string range $result 0 1000]
    }
  }
}


# Status line after a successful model list, which shows that the server can be reached
# with this key, and whether it offers the selected model
proc ::cv_dashboard::llm_models_summary { models model } {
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
proc ::cv_dashboard::llm_models_invalidate { args } {
  llm_test_status_clear
  if { $::cv_dashboard::llm_models_state eq "" } { return }
  set ::cv_dashboard::llm_models_state ""
  catch { .cv_dashboard_window.tabs.assistant.llm_models_status configure \
            -text "Settings changed: press Return to check the connection" }
}


# Update the status line (e.g. when the model is changed), unless the list failed
proc ::cv_dashboard::llm_models_status_update { args } {
  llm_test_status_clear
  if { $::cv_dashboard::llm_models_state ne "ok" } { return }
  catch { .cv_dashboard_window.tabs.assistant.llm_models_status configure \
            -text [llm_models_summary $::cv_dashboard::llm_models $::cv_dashboard::llm_model] }
}


# Providers probed at startup, in order of preference: local servers first (requests stay
# on this computer), then the online providers for which a key is set in their own
# environment variable (so that no key is sent to another provider).
# If COLVARS_AI_PROVIDERS is set, only the providers listed there are probed, in that order.
# Returns a list of {preset url key}
proc ::cv_dashboard::llm_probe_candidates {} {
  set presets [lmap p [llm_env_preferences] { lindex $p 0 }]
  if { [llength $presets] == 0 } {
    set presets { "Ollama (local)" "llama.cpp (local)" \
                  "Anthropic" "OpenAI" "Google AI Studio" "Mistral" "DeepSeek" }
  }
  set candidates [list]
  foreach preset $presets {
    set url [lindex [dict get $::cv_dashboard::llm_presets $preset] 1]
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
proc ::cv_dashboard::llm_probe_providers { { candidates "" } } {
  if { $::cv_dashboard::llm_probed } { return }
  set ::cv_dashboard::llm_probed 1
  if { [llength $candidates] == 0 } {
    llm_apply_env_preferences
    catch { .cv_dashboard_window.tabs.assistant.llm_preset set $::cv_dashboard::llm_preset }
    set candidates [llm_probe_candidates]
  }
  set id [incr ::cv_dashboard::llm_probe_id]
  array unset ::cv_dashboard::llm_probe
  set ::cv_dashboard::llm_probe(candidates) $candidates
  set i 0
  foreach c $candidates {
    lassign $c preset url key
    set format [lindex [dict get $::cv_dashboard::llm_presets $preset] 0]
    set timeout [expr { [string match "*(local)" $preset] ? 2 : 5 }]
    set ::cv_dashboard::llm_probe($i) pending
    if { [catch {
      set ::cv_dashboard::llm_probe(handle,$i) [llm_request_start [llm_models_url $format $url] \
        [llm_auth_headers $format $key] "" $timeout [list ::cv_dashboard::llm_probe_done $id $i $format]]
    }] } {
      set ::cv_dashboard::llm_probe($i) failed
    }
    incr i
  }
  llm_probe_select $id
}


proc ::cv_dashboard::llm_probe_done { id i format handle code response } {
  if { $id != $::cv_dashboard::llm_probe_id } { return }
  unset -nocomplain ::cv_dashboard::llm_probe(handle,$i)
  set ::cv_dashboard::llm_probe($i) failed
  if { $code eq "200" } {
    lassign [llm_parse_models $format $response] status names
    if { $status eq "ok" && [llength $names] > 0 } {
      set ::cv_dashboard::llm_probe($i) [list ok $names]
    }
  }
  llm_probe_select $id
}


# Select the first candidate that answered, once all those before it have failed
proc ::cv_dashboard::llm_probe_select { id } {
  if { $id != $::cv_dashboard::llm_probe_id } { return }
  set candidates $::cv_dashboard::llm_probe(candidates)
  set chosen -1
  for { set i 0 } { $i < [llength $candidates] } { incr i } {
    # (not started yet if an answer came before all requests were sent)
    if { ![info exists ::cv_dashboard::llm_probe($i)] } { return }
    set state $::cv_dashboard::llm_probe($i)
    if { $state eq "pending" } { return }
    if { [lindex $state 0] eq "ok" } { set chosen $i; break }
  }
  # Stop the remaining probes
  incr ::cv_dashboard::llm_probe_id
  foreach name [array names ::cv_dashboard::llm_probe handle,*] {
    llm_abort $::cv_dashboard::llm_probe($name)
  }
  if { $chosen < 0 } {
    array unset ::cv_dashboard::llm_probe
    return
  }
  set names [lindex $::cv_dashboard::llm_probe($chosen) 1]
  array unset ::cv_dashboard::llm_probe
  lassign [lindex $candidates $chosen] preset url
  # Leave the settings alone if they were changed in the meantime
  lassign [dict get $::cv_dashboard::llm_presets $::cv_dashboard::llm_default_preset] \
    default_format default_url
  set default_model [llm_preset_model $::cv_dashboard::llm_default_preset]
  if { $::cv_dashboard::llm_preset ne $::cv_dashboard::llm_default_preset || \
       $::cv_dashboard::llm_format ne $default_format || $::cv_dashboard::llm_url ne $default_url || \
       $::cv_dashboard::llm_model ne $default_model || $::cv_dashboard::llm_models_chan ne "" } {
    return
  }
  set ::cv_dashboard::llm_preset $preset
  set ::cv_dashboard::llm_format [lindex [dict get $::cv_dashboard::llm_presets $preset] 0]
  set ::cv_dashboard::llm_url $url
  set ::cv_dashboard::llm_model [llm_preset_model $preset]
  catch { .cv_dashboard_window.tabs.assistant.llm_preset set $::cv_dashboard::llm_preset }
  set ::cv_dashboard::llm_models_settings [llm_connection_settings]
  # Fills the model list (and selects the first model of a local server)
  llm_models_done 0 ok $names
}


#################################################################
# Test of the selected model
#################################################################

# Send a minimal request to the selected model, or cancel the running test
# The progress and the result are shown below the model list; a dialog only on failure
proc ::cv_dashboard::llm_test_model {} {
  if { $::cv_dashboard::llm_test_running } {
    llm_cancel
    return
  }
  if { $::cv_dashboard::llm_chan ne "" } {
    llm_test_status "A request is already running: wait for it to complete."
    return
  }
  set ::cv_dashboard::llm_test_running 1
  set ::cv_dashboard::llm_test_start [clock milliseconds]
  set start [clock seconds]
  catch { .cv_dashboard_window.tabs.assistant.llm_test configure -text "Cancel test" }
  llm_send "Reply with the single word OK." [list [list user "Test"]] \
    [list ::cv_dashboard::llm_test_done $::cv_dashboard::llm_model]
  # (llm_send may have failed at once, e.g. without a model name)
  if { $::cv_dashboard::llm_test_running } {
    llm_test_tick $::cv_dashboard::llm_model $::cv_dashboard::llm_format $start
  }
}


proc ::cv_dashboard::llm_test_tick { model format start } {
  catch { after cancel $::cv_dashboard::llm_test_tick_id }
  set ::cv_dashboard::llm_test_tick_id ""
  if { !$::cv_dashboard::llm_test_running } { return }
  llm_test_status [llm_waiting_message "Testing" $model $format $start]
  set ::cv_dashboard::llm_test_tick_id \
    [after 1000 [list ::cv_dashboard::llm_test_tick $model $format $start]]
}


proc ::cv_dashboard::llm_test_done { model status text } {
  catch { after cancel $::cv_dashboard::llm_test_tick_id }
  set ::cv_dashboard::llm_test_tick_id ""
  set ::cv_dashboard::llm_test_running 0
  catch { .cv_dashboard_window.tabs.assistant.llm_test configure -text "Test model" }
  set seconds [format %.1f [expr { ([clock milliseconds] - $::cv_dashboard::llm_test_start) / 1000.0 }]]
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
    tk_messageBox -icon error -title "Colvars Dashboard: AI assistant" -parent .cv_dashboard_window \
      -message "The test of $model failed." -detail [string range $text 0 1000]
  }
}


proc ::cv_dashboard::llm_test_status { msg } {
  if { [string length $msg] > 100 } { set msg "[string range $msg 0 96]..." }
  catch { .cv_dashboard_window.tabs.assistant.llm_test_status configure -text $msg }
}


# The result of the last test no longer applies (model or settings changed)
proc ::cv_dashboard::llm_test_status_clear {} {
  if { !$::cv_dashboard::llm_test_running } { llm_test_status "" }
}


#################################################################
# AI assistant tab of the main window (language model settings)
#################################################################

proc ::cv_dashboard::llm_apply_preset { combo } {
  set name [$combo get]
  lassign [dict get $::cv_dashboard::llm_presets $name] format url
  set ::cv_dashboard::llm_preset $name
  set ::cv_dashboard::llm_format $format
  set ::cv_dashboard::llm_url $url
  set ::cv_dashboard::llm_model [llm_preset_model $name]
  llm_list_models 0
}


proc ::cv_dashboard::createAssistantTab { } {
  set tab .cv_dashboard_window.tabs.assistant
  grid [frame $tab] -column 0 -columnspan 3 -sticky nsew

  set gridrow 0
  incr gridrow
  grid [ttk::label $tab.llm_text -font $::cv_dashboard::font -anchor n -justify center \
    -text "Language model used by the AI assistant of the colvar and bias editors"] \
    -row $gridrow -column 0 -columnspan 3 -pady 4 -padx 2 -sticky nsew

  incr gridrow
  grid [ttk::label $tab.llm_preset_text -font $::cv_dashboard::font -text "Provider:"] -row $gridrow -column 0 -pady 2 -padx 2 -sticky nsew
  grid [ttk::combobox $tab.llm_preset -justify left -state readonly \
    -values [dict keys $::cv_dashboard::llm_presets]] -row $gridrow -column 1 -pady 2 -padx 2 -sticky nsew
  $tab.llm_preset set $::cv_dashboard::llm_preset
  bind $tab.llm_preset <<ComboboxSelected>> [list ::cv_dashboard::llm_apply_preset $tab.llm_preset]

  incr gridrow
  grid [ttk::label $tab.llm_format_text -font $::cv_dashboard::font -text "API format:"] -row $gridrow -column 0 -pady 2 -padx 2 -sticky nsew
  grid [ttk::combobox $tab.llm_format -justify left -state readonly -values {anthropic openai ollama} \
    -textvariable ::cv_dashboard::llm_format] -row $gridrow -column 1 -pady 2 -padx 2 -sticky nsew
  bind $tab.llm_format <<ComboboxSelected>> ::cv_dashboard::llm_models_refresh
  grid [ttk::label $tab.llm_format_unit -font $::cv_dashboard::font -text "(openai: any compatible server)"] -row $gridrow -column 2 -pady 2 -padx 2 -sticky nsew

  incr gridrow
  grid [ttk::label $tab.llm_url_text -font $::cv_dashboard::font -text "Endpoint URL:"] -row $gridrow -column 0 -pady 2 -padx 2 -sticky nsew
  grid [ttk::entry $tab.llm_url -textvariable ::cv_dashboard::llm_url] -row $gridrow -column 1 -columnspan 2 -pady 2 -padx 2 -sticky nsew
  # The model list (which checks the connection) is updated when leaving the field,
  # not at each keystroke
  bind $tab.llm_url <Return> ::cv_dashboard::llm_models_refresh
  bind $tab.llm_url <FocusOut> ::cv_dashboard::llm_models_refresh

  incr gridrow
  grid [ttk::label $tab.llm_model_text -font $::cv_dashboard::font -text "Model:"] -row $gridrow -column 0 -pady 2 -padx 2 -sticky nsew
  # Editable: the list from the server is a convenience, any name can be typed
  grid [ttk::combobox $tab.llm_model -textvariable ::cv_dashboard::llm_model \
    -values $::cv_dashboard::llm_models] -row $gridrow -column 1 -pady 2 -padx 2 -sticky nsew
  grid [ttk::button $tab.llm_test -text "Test model" -command ::cv_dashboard::llm_test_model \
    -padding "2 0 2 0"] -row $gridrow -column 2 -pady 2 -padx 2 -sticky nsew

  incr gridrow
  grid [ttk::label $tab.llm_models_status -font $::cv_dashboard::font -text ""] \
    -row $gridrow -column 1 -columnspan 2 -pady 0 -padx 2 -sticky nsew
  # The status says whether the model typed or selected is offered by the server
  incr gridrow
  grid [ttk::label $tab.llm_test_status -font $::cv_dashboard::font -text ""] \
    -row $gridrow -column 1 -columnspan 2 -pady 0 -padx 2 -sticky nsew
  trace remove variable ::cv_dashboard::llm_model write ::cv_dashboard::llm_models_status_update
  trace add variable ::cv_dashboard::llm_model write ::cv_dashboard::llm_models_status_update
  foreach v { llm_url llm_key llm_format } {
    trace remove variable ::cv_dashboard::$v write ::cv_dashboard::llm_models_invalidate
    trace add variable ::cv_dashboard::$v write ::cv_dashboard::llm_models_invalidate
  }

  incr gridrow
  grid [ttk::label $tab.llm_key_text -font $::cv_dashboard::font -text "API key:"] -row $gridrow -column 0 -pady 2 -padx 2 -sticky nsew
  grid [ttk::entry $tab.llm_key -show "*" -textvariable ::cv_dashboard::llm_key] -row $gridrow -column 1 -columnspan 2 -pady 2 -padx 2 -sticky nsew
  # (not at each keystroke, which would send partial keys)
  bind $tab.llm_key <Return> ::cv_dashboard::llm_models_refresh
  bind $tab.llm_key <FocusOut> ::cv_dashboard::llm_models_refresh
  # Below the entry, where it does not widen the window
  incr gridrow
  grid [ttk::label $tab.llm_key_unit -font $::cv_dashboard::font \
    -text "Not saved. Can also be set in the environment variable\n[llm_key_variables_text]"] \
    -row $gridrow -column 1 -columnspan 2 -pady 0 -padx 2 -sticky nsew

  incr gridrow
  grid [ttk::label $tab.llm_timeout_text -font $::cv_dashboard::font -text "Timeout:"] -row $gridrow -column 0 -pady 2 -padx 2 -sticky nsew
  grid [ttk::entry $tab.llm_timeout -textvariable ::cv_dashboard::llm_timeout] -row $gridrow -column 1 -pady 2 -padx 2 -sticky nsew
  grid [ttk::label $tab.llm_timeout_unit -font $::cv_dashboard::font -text "seconds"] -row $gridrow -column 2 -pady 2 -padx 2 -sticky nsew

  incr gridrow
  grid [ttk::label $tab.llm_max_context_text -font $::cv_dashboard::font -text "Max context:"] -row $gridrow -column 0 -pady 2 -padx 2 -sticky nsew
  grid [ttk::entry $tab.llm_max_context -textvariable ::cv_dashboard::llm_max_context] -row $gridrow -column 1 -pady 2 -padx 2 -sticky nsew
  grid [ttk::label $tab.llm_max_context_unit -font $::cv_dashboard::font -text "tokens (ollama format)"] -row $gridrow -column 2 -pady 2 -padx 2 -sticky nsew

  grid columnconfigure $tab 0 -weight 1
  grid columnconfigure $tab 1 -weight 1
  grid columnconfigure $tab 2 -weight 1

  grid remove $tab

  llm_probe_providers
}
