#
# Colvars Dashboard - preferences kept between VMD sessions (no Tk
# dependency)
#

namespace eval ::CVDash::Prefs {
    variable file [file join [expr {[info exists ::env(HOME)] ? $::env(HOME) : [pwd]}] .cvdash.prefs]
    # key -> {default check}
    variable keys {
        ui_font      {12 {[string is integer -strict $v] && $v >= 8 && $v <= 24}}
        ui_window    {compact {$v in {compact medium large}}}
        show_toolbar {1 {[string is boolean -strict $v]}}
        ui_theme     {auto {$v in {auto native flat host}}}
        show_left    {1 {[string is boolean -strict $v]}}
        show_biases  {0 {[string is boolean -strict $v]}}
        show_stats   {0 {[string is boolean -strict $v]}}
        show_opts    {0 {[string is boolean -strict $v]}}
        auto_compute {1 {[string is boolean -strict $v]}}
        track_frame  {1 {[string is boolean -strict $v]}}
        series_values {1 {[string is boolean -strict $v]}}
        vmd_keys     {0 {[string is boolean -strict $v]}}
        ffmpeg_path  {"" {[string length $v] < 4096 && [string first \n $v] < 0}}
    }
}

# Stored preferences merged over the defaults. The file is data: it is
# never evaluated, and invalid or unknown entries are ignored.
proc ::CVDash::Prefs::load {} {
    variable file; variable keys
    set out {}
    foreach {k spec} $keys { dict set out $k [lindex $spec 0] }
    if {[catch {
        set fh [open $file r]
        fconfigure $fh -encoding utf-8
        set d [read $fh 65536]
        close $fh
        set d [join [lsearch -all -inline -not -regexp [split $d \n] {^\s*#}] \n]
        dict size $d
    }]} { return $out }
    foreach {k v} $d {
        if {![dict exists $keys $k]} continue
        set check [lindex [dict get $keys $k] 1]
        if {[catch {expr $check} ok] || !$ok} continue
        # yes/on/true → 1: the checkbuttons use 1 and 0
        if {[string match "*boolean*" $check]} { set v [expr {$v ? 1 : 0}] }
        dict set out $k $v
    }
    return $out
}

# Write preferences; returns "" or the reason they could not be saved.
proc ::CVDash::Prefs::save {d} {
    variable file
    # no file: preferences are not kept (tests, scripts)
    if {$file eq ""} { return "" }
    if {[catch {
        set tmp $file.tmp[pid]
        set fh [open $tmp w]
        fconfigure $fh -encoding utf-8
        puts $fh "# CVDash preferences (written by the plugin)"
        foreach {k v} $d { puts $fh [list $k $v] }
        close $fh
        file rename -force $tmp $file
    } err]} {
        catch {close $fh}
        catch {file delete $tmp}
        return $err
    }
    return ""
}
