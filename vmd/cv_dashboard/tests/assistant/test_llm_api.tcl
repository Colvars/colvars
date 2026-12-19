# Request building and response parsing for the three API formats, model lists,
# Ollama context window size, detection of truncated input, and API key selection
# Run: tclsh test_llm_api.tcl

source [file join [file dirname [info script]] common.tcl]

# Requests

lassign [::CVDash::LLM::llm_build_request anthropic claude-sonnet-5-5 KEY "sys \"q\"" \
           [list [list user "hé\n"]]] body headers
set b [::CVDash::LLM::json_decode $body]
check "anthropic: messages" [dict get $b messages] [list [list role user content "hé\n"]]
check "anthropic: system" [dict get $b system] "sys \"q\""
check "anthropic: fallbacks for Claude 5" [dict get $b fallbacks] default
check "anthropic: headers" $headers [list "Content-Type: application/json" \
  "anthropic-version: 2026-10-21" "x-api-key: KEY" "anthropic-beta: server-side-fallback-2026-07-01"]

lassign [::CVDash::LLM::llm_build_request anthropic claude-haiku-4-5 "" s {}] body headers
check "anthropic: no fallbacks for older models" [dict exists [::CVDash::LLM::json_decode $body] fallbacks] 0

lassign [::CVDash::LLM::llm_build_request openai llama "" S [list [list user u]]] body headers
check "openai: system message first" [lindex [dict get [::CVDash::LLM::json_decode $body] messages] 0] \
  {role system content S}
check "openai: no key, no authorization header" $headers {{Content-Type: application/json}}
lassign [::CVDash::LLM::llm_build_request openai llama K S {}] body headers
check "openai: bearer key" [lindex $headers 1] "Authorization: Bearer K"

lassign [::CVDash::LLM::llm_build_request ollama m "" SYS [list [list user hi]] 16000 16384] body headers
check "ollama: body with num_ctx" $body \
  {{"model":"m","messages":[{"role":"system","content":"SYS"},{"role":"user","content":"hi"}],"stream":false,"options":{"num_predict":4096,"num_ctx":16384}}}
lassign [::CVDash::LLM::llm_build_request ollama m "" SYS [list [list user hi]]] body headers
check "ollama: body without num_ctx" $body \
  {{"model":"m","messages":[{"role":"system","content":"SYS"},{"role":"user","content":"hi"}],"stream":false,"options":{"num_predict":4096}}}
set ::CVDash::LLM::llm_ollama_options {"temperature":0,"seed":1}
lassign [::CVDash::LLM::llm_build_request ollama m "" SYS [list [list user hi]]] body headers
check "ollama: extra options" [dict get [::CVDash::LLM::json_decode $body] options] \
  {num_predict 4096 temperature 0 seed 1}
set ::CVDash::LLM::llm_ollama_options ""

# Responses: {status text prompt_tokens}

set anth {{"content":[{"type":"thinking","thinking":""},{"type":"text","text":"Here:\n```colvars\ncolvar {\n    name d\n}\n```"}],"stop_reason":"end_turn","usage":{"input_tokens":100,"cache_read_input_tokens":50}}}
check "anthropic: text blocks only, token count" [::CVDash::LLM::llm_parse_response anthropic $anth] \
  [list ok "Here:\n```colvars\ncolvar {\n    name d\n}\n```" 150]
check "anthropic: error" [::CVDash::LLM::llm_parse_response anthropic \
  {{"type":"error","error":{"type":"authentication_error","message":"invalid x-api-key"}}}] {error {invalid x-api-key}}
check "anthropic: refusal" [lindex [::CVDash::LLM::llm_parse_response anthropic \
  {{"content":[],"stop_reason":"refusal"}}] 0] error
check "anthropic: max_tokens" [lindex [::CVDash::LLM::llm_parse_response anthropic \
  {{"content":[{"type":"text","text":"x"}],"stop_reason":"max_tokens"}}] 0] truncated

check "openai: ok with usage" [::CVDash::LLM::llm_parse_response openai \
  {{"choices":[{"message":{"content":"hi"},"finish_reason":"stop"}],"usage":{"prompt_tokens":2050}}}] {ok hi 2050}
check "openai: length" [::CVDash::LLM::llm_parse_response openai \
  {{"choices":[{"message":{"role":"assistant","content":"hi"},"finish_reason":"length"}]}}] {truncated hi 0}
check "openai: content in chunks, thinking dropped (Mistral)" [::CVDash::LLM::llm_parse_response openai \
  {{"choices":[{"message":{"content":[{"type":"thinking","thinking":[{"type":"text","text":"hmm"}],"closed":true},{"type":"text","text":"```colvars\ncolvar {\n}\n```\nok"}]},"finish_reason":"stop"}]}}] \
  [list ok "```colvars\ncolvar {\n}\n```\nok" 0]
check "openai: text that looks like a list is kept" [::CVDash::LLM::llm_parse_response openai \
  {{"choices":[{"message":{"content":"type text text hi"},"finish_reason":"stop"}]}}] {ok {type text text hi} 0}
check "openai: error" [::CVDash::LLM::llm_parse_response openai \
  {{"error":{"message":"bad model","type":"x"}}}] {error {bad model}}
check "error wrapped in an array (Gemini)" [::CVDash::LLM::llm_parse_response openai \
  {[{"error": {"code": 400, "message": "Please pass a valid API key"}}]}] {error {Please pass a valid API key}}
check "not JSON" [lindex [::CVDash::LLM::llm_parse_response openai {<html>502</html>}] 0] error

check "ollama: ok" [::CVDash::LLM::llm_parse_response ollama \
  {{"message":{"role":"assistant","content":"OK"},"done":true,"done_reason":"stop","prompt_eval_count":7017}}] {ok OK 7017}
check "ollama: length" [::CVDash::LLM::llm_parse_response ollama \
  {{"message":{"content":"x"},"done_reason":"length","prompt_eval_count":5}}] {truncated x 5}
check "ollama: error string" [lindex [::CVDash::LLM::llm_parse_response ollama \
  {{"error":"model 'x' not found"}}] 1] {model 'x' not found}

# Model lists

check "models URL: openai" [::CVDash::LLM::llm_models_url openai https://h/v1/chat/completions] https://h/v1/models
check "models URL: anthropic" [::CVDash::LLM::llm_models_url anthropic https://h/v1/messages] \
  "https://h/v1/models?limit=1000"
check "models URL: ollama" [::CVDash::LLM::llm_models_url ollama http://localhost:11434/api/chat] \
  http://localhost:11434/api/tags
check "models URL: unknown" [::CVDash::LLM::llm_models_url openai https://h/other] ""
check "models: openai, sorted, models/ prefix removed" [::CVDash::LLM::llm_parse_models openai \
  {{"data":[{"id":"b"},{"id":"models/a"}]}}] {ok {a b}}
check "models: anthropic order kept" [::CVDash::LLM::llm_parse_models anthropic \
  {{"data":[{"id":"claude-opus-5-5"},{"id":"claude-sonnet-5-5"}]}}] {ok {claude-opus-5-5 claude-sonnet-5-5}}
check "models: ollama" [::CVDash::LLM::llm_parse_models ollama \
  {{"models":[{"name":"qwen2.5-coder:14b"},{"name":"a:1b"}]}}] {ok {a:1b qwen2.5-coder:14b}}

# Ollama context window (model maximum given in the cache, to avoid a request)

set "::CVDash::LLM::llm_model_context(U m)" 32768
set "::CVDash::LLM::llm_model_context(U small)" 4096
set ::CVDash::LLM::llm_max_context 16384
check "num_ctx: small input" [::CVDash::LLM::llm_ollama_num_ctx U m 4000] 8192
check "num_ctx: larger input" [::CVDash::LLM::llm_ollama_num_ctx U m 30000] 16384
check "num_ctx: capped by setting" [::CVDash::LLM::llm_ollama_num_ctx U m 200000] 16384
set ::CVDash::LLM::llm_max_context 65536
check "num_ctx: capped by model" [::CVDash::LLM::llm_ollama_num_ctx U m 200000] 32768
check "num_ctx: small model" [::CVDash::LLM::llm_ollama_num_ctx U small 30000] 4096

# Truncated input detection

set ::CVDash::LLM::llm_sent_chars 28000 ;# about 7000 tokens
set ::CVDash::LLM::llm_url http://localhost:11434/v1/chat/completions
check_match "truncation: Ollama OpenAI endpoint" "*OLLAMA_CONTEXT_LENGTH*" \
  [::CVDash::LLM::llm_check_input_size openai 2050]
set ::CVDash::LLM::llm_num_ctx 8192
check_match "truncation: native Ollama" "*Max context*" [::CVDash::LLM::llm_check_input_size ollama 2050]
check "no truncation" [::CVDash::LLM::llm_check_input_size openai 6500] ""
check "unknown token count" [::CVDash::LLM::llm_check_input_size openai 0] ""

# API key: provider variables are only used for their own hosts

set ::CVDash::LLM::llm_key ""
set ::env(ANTHROPIC_API_KEY) akey
set ::env(OPENAI_API_KEY) okey
set ::env(GEMINI_API_KEY) gkey
set ::env(MISTRAL_API_KEY) mkey
set ::env(DEEPSEEK_API_KEY) dkey
foreach { url expected } {
  https://api.anthropic.com/v1/messages akey
  https://api.openai.com/v1/chat/completions okey
  https://generativelanguage.googleapis.com/v1beta/openai/chat/completions gkey
  https://api.mistral.ai/v1/chat/completions mkey
  https://api.deepseek.com/chat/completions dkey
  https://example.com/v1/chat/completions ""
  http://localhost:11434/api/chat ""
} {
  set ::CVDash::LLM::llm_url $url
  check "key for $url" [::CVDash::LLM::llm_get_key] $expected
}
set ::CVDash::LLM::llm_key typed
check "typed key first" [::CVDash::LLM::llm_get_key] typed

# Status line after a model list
check "summary: no models" [::CVDash::LLM::llm_models_summary {} m] "Connected, but the server lists no models"
check "summary: no model selected" [::CVDash::LLM::llm_models_summary {a b} ""] "Connected: 2 models available"
check "summary: model listed" [::CVDash::LLM::llm_models_summary {a} a] "Connected: a is available (1 model)"
check "summary: model not listed" [::CVDash::LLM::llm_models_summary {a b} c] "Connected (2 models), but c is not listed"

# Fenced code blocks in replies
check "split: one block" [::CVDash::LLM::llm_split_reply "Here:\n```colvars\nA\n  B\n```\nDone."] \
  [list [list "A\n  B\n"] "Here:\nDone."]
check "split: no block" [::CVDash::LLM::llm_split_reply "Which atoms?"] [list {} "Which atoms?"]
# Several blocks (the last one is used); the last one is not closed
check "split: two blocks, unclosed" \
  [::CVDash::LLM::llm_split_reply "```colvars\nA\n```\n\nExpl `x`.\n\n```colvars\nB\n"] \
  [list [list "A\n" "B\n"] "Expl `x`."]
check "split: indented fence, other language tag" \
  [::CVDash::LLM::llm_split_reply "  ```tcl \nA\n  ```\nok"] [list [list "A\n"] ok]
check "split: closing fence with a language tag" \
  [::CVDash::LLM::llm_split_reply "```colvars\nA\n```colvars\nThis counts contacts."] \
  [list [list "A\n"] "This counts contacts."]
check "split: inline backticks are not fences" \
  [::CVDash::LLM::llm_split_reply "Use ```colvars``` blocks"] [list {} "Use ```colvars``` blocks"]

# Markdown in the explanations: {text styles ...}
proc md { text } { ::CVDash::LLM::llm_markdown $text }
proc md_text { text } { join [lmap { piece styles } [md $text] { set piece }] "" }
check "markdown: empty" [md ""] {}
check "markdown: bold, italic, code" [md "A **b c**, *d* and `e*f*`."] \
  {{A } {} {b c} bold {, } {} d italic { and } {} e*f* code . {}}
check "markdown: code in bold" [md "**the `k` value**: 1"] {{the } bold k {bold code} { value} bold {: 1} {}}
check "markdown: bold code only" [md "**`k`**"] {k {bold code}}
check "markdown: double backticks" [md "``a`b`` `` ` ``"] {a`b code { } {} ` code}
check "markdown: heading" [md "## Notes on `x` ##\nok"] "{Notes on } heading x {heading code} {\n} {} ok {}"
check "markdown: lists" [md "- a **b**\n  * c\n2. d"] \
  "{\u2022 } bullet {a } bullet b {bullet bold} {\n} {} {\u2022 } bullet2 c bullet2 {\n} {} {2. } bullet d bullet"
check "markdown: CRLF" [md "**a**\r\nb"] "a bold {\n} {} b {}"
check "markdown: unclosed marks stay on their line" [md "**a `b *c\n**d**"] "{**a `b *c} {} {\n} {} d bold"
check "markdown: non-ASCII" [md "\u00e9 **12 \u00c5**\u2014ok"] "{\u00e9 } {} {12 \u00c5} bold \u2014ok {}"
foreach { what text } {
  "regular expressions" {name "C.*" and name "H.*"}
  "wildcards" {name "*" or name "*" and name C* or name *}
  "products" {2*x*3 + a * b * c and x**2 + y**2}
  "special comment" {# VMD_selection: resname LIG and name "[CN].*"}
  "former special comment" {# auto-updating selection: protein}
  "indented special comment" {  # VMD_selection: protein}
  "placeholder" {Replace <<ligand residue name>> first}
  "underscores" {_a_ __b__ opes_metad and end_to_end_distance}
  "table" "| a | b |\n|---|---|\n| 1 | 2 |"
  "rules" "---\n* * *\n***"
  "link and quote" "> see \[this\](https://example.org/a_b)"
  "Tcl characters" "\[exit\] \$x \x7b\x7ba \x7d \\\x7b \x22b ; #c \\n"
  "empty marks" {** ** `` **** ***}
  "spaces" "  a\n\n   b  "
} {
  check "markdown: as typed: $what" [md_text $text] $text
  check "markdown: no style: $what" [lsort -unique [lmap { piece styles } [md $text] { set styles }]] {{}}
}
set t [clock milliseconds]
foreach s { "*a " "**a " "`a " "a* " "`a` " "**a** " "``a`" } { md [string repeat $s 20000] }
set t [expr { [clock milliseconds] - $t }]
check "markdown: long lines in linear time ($t ms)" [expr { $t < 5000 }] 1

# Automatic check of generated configurations (no VMD: selections are not checked)
set good "colvar {\n    name rg\n    gyration {\n        atoms {\n            # VMD_selection: protein and polar\n            atomNumbers 1\n        }\n    }\n}\nopes_metad {\n    name o\n    colvars rg\n    barrier 10.0\n}\n"
check "check: valid" [::CVDash::LLM::llm_check_config $good] {}
check "blocks" [lmap b [lindex [::CVDash::LLM::llm_config_blocks $good] 0] { lindex $b 0 }] {colvar opes_metad}
set bad [string map {opes_metad bias} $good]
check_match "check: bias block" "{\"bias \{ ... \}\" is not valid*}" [::CVDash::LLM::llm_check_config $bad]
check_match "check: unknown block" "{\"restraint \{*not a valid top-level block*}" \
  [::CVDash::LLM::llm_check_config [string map {opes_metad restraint} $good]]
check_match "check: unknown colvar" "*uses the colvar \"rgx\"*" \
  [::CVDash::LLM::llm_check_config [string map {"colvars rg" "colvars rgx"} $good]]
check_match "check: no colvars line" "*has no \"colvars\" line*" \
  [::CVDash::LLM::llm_check_config [string map {"colvars rg" ""} $good]]
check_match "check: missing brace" "*1 closing brace(s)*missing*" \
  [lindex [::CVDash::LLM::llm_check_config [string range $good 0 end-3]] 0]
check_match "check: extra brace" "*without a matching opening brace*" \
  [lindex [::CVDash::LLM::llm_check_config "$good\n\}"] 0]
# A component written inside a bias (seen with a small model): a problem, not a Tcl error
check_match "check: component inside a bias" "*components cannot be defined inside a bias*" \
  [::CVDash::LLM::llm_check_config "harmonic {\n    colvars {\n        distanceZ {\n            main {\n                atomNumbers 1\n            }\n        }\n    }\n    centers 5.0\n}\n"]
# Selection text of the special comments
foreach { line expected } {
  {    # VMD_selection: protein and name CA  } {protein and name CA}
  {# VMD_selection: name "[CN].*" and resid 1} {name "[CN].*" and resid 1}
  {    # VMD_selection: "protein and name CA"} {protein and name CA}
  {# VMD_selection: "name "[CN].*""} {name "[CN].*"}
  {# auto-updating selection: "backbone"} {backbone}
  {    ## VMD_selection: protein} {}
  {# VMD_selection:} {}
  {atomNumbers 1} {}
} {
  check "selection comment: $line" [::CVDash::Config::selection_comment $line] $expected
}

# Shell-style wildcards instead of regular expressions, with the regular expression to write
foreach { sel expected } {
  {name C*} {{C* {"C.*"}}}
  {name "C*"} {{{"C*"} {"C.*"}}}
  {name H?} {{H? {"H."}}}
  {name 'C.*'} {{'C.*' {"C.*"}}}
  {name 'C*'} {{'C*' {"C.*"}}}
  {resname LIG and name H*1} {{H*1 {"H.*1"}}}
  {name "C.*"} {}
  {name "[CN].*"} {}
  {name "C[AB]?"} {}
  {name "(CA|CB)?"} {}
  {name CA CB and resid 1 to 5} {}
} {
  check "wildcards: $sel" [::CVDash::LLM::llm_selection_wildcards $sel] $expected
}
check_match "check: wildcards reported with the fix" \
  {*"name C\*"*shell-style wildcards*Write "C.\*" instead of C\*.*} \
  [::CVDash::LLM::llm_check_config [string map {"protein and polar" "name C*"} $good]]

# Selections are checked with VMD's atomselect (stub here): quoted regular expressions are
# passed whole
set ::CVDash::Core::molid 0
set ::selections [list]
proc atomselect { mol sel } {
  lappend ::selections $sel
  proc ::selobj { cmd } { return 1 }
  return ::selobj
}
::CVDash::LLM::llm_check_config [string map {"protein and polar" "protein and name \"\[CN\].*\""} $good]
check "check: selection with a quoted regular expression" $::selections {{protein and name "[CN].*"}}
rename atomselect ""
unset ::CVDash::Core::molid
check "check: braces in comments ignored" \
  [::CVDash::LLM::llm_check_config "# a \{ b\n$good"] {}
check "check: keywords are case-insensitive" \
  [::CVDash::LLM::llm_check_config [string map {colvar Colvar opes_metad OPES_metad} $good]] {}

# Placeholders left for the user
check "placeholders: none" [::CVDash::LLM::llm_placeholders "colvar {\n  name d\n}"] {}
check "placeholders: listed once" [::CVDash::LLM::llm_placeholders \
  "z > <<z of the plane>> and z < << z of the plane >>\nrefPositionsFile <<reference file>>"] \
  {{z of the plane} {reference file}}
check "placeholders: not across lines" [::CVDash::LLM::llm_placeholders "<<a\nb>>"] {}

finish
