# JSON encoder and decoder of the AI assistant (cv_dashboard_llm.tcl)
# Run: tclsh test_json.tcl

source [file join [file dirname [info script]] common.tcl]

foreach s [list "plain" "quo\"te" "back\\slash" "new\nline\ttab" "brace \{ \} \[x\] \$v" \
             "unicode Å é ∑ 😀" "ctl\x01\x1f"] {
  check "round trip: [string map {\n \\n \t \\t} [string range $s 0 8]]" \
    [::cv_dashboard::json_decode [::cv_dashboard::json_string $s]] $s
}
check "surrogate pair" [::cv_dashboard::json_decode {"😀 Å"}] "😀 Å"

set d [::cv_dashboard::json_decode {{"a": [1, 2.5e3, -3], "b": {"c": true, "d": null}, "e": []}}]
check "nested values" "[dict get $d a] [dict get $d b c] <[dict get $d b d]> <[dict get $d e]>" \
  "1 2.5e3 -3 1 <> <>"
check "array at top level" [::cv_dashboard::json_decode {[{"x": 1}, 2]}] {{x 1} 2}
check "invalid JSON is an error" [catch { ::cv_dashboard::json_decode {{"a": }} }] 1
check "trailing garbage is an error" [catch { ::cv_dashboard::json_decode {{"a": 1} x} }] 1

finish
