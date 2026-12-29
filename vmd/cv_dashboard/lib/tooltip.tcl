#
# Colvars Dashboard - lightweight tooltips
#

namespace eval ::CVDash::Tip {
    variable text
    variable after ""
}

proc ::CVDash::Tip::add {w msg} {
    variable text
    set text($w) $msg
    bind $w <Enter> [list ::CVDash::Tip::_arm $w]
    bind $w <Leave> ::CVDash::Tip::_hide
    bind $w <ButtonPress> +::CVDash::Tip::_hide
}

proc ::CVDash::Tip::_arm {w} {
    variable after
    after cancel $after
    set after [after 600 [list ::CVDash::Tip::_show $w]]
}

proc ::CVDash::Tip::_show {w} {
    variable text
    if {![winfo exists $w]} return
    set t .cvdash_tip
    catch {destroy $t}
    toplevel $t -background #333a45
    wm overrideredirect $t 1
    catch {wm attributes $t -topmost 1}
    label $t.l -text $text($w) -background #333a45 -foreground white -justify left \
        -font [expr {"CvdUISmall" in [font names] ? "CvdUISmall" : "TkDefaultFont"}] -padx 8 -pady 5 -wraplength 360
    pack $t.l
    set x [expr {[winfo rootx $w] + 8}]
    set y [expr {[winfo rooty $w] + [winfo height $w] + 4}]
    wm geometry $t +$x+$y
}

proc ::CVDash::Tip::_hide {} {
    variable after
    after cancel $after
    catch {destroy .cvdash_tip}
}
