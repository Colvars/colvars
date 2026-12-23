#
# Colvars Dashboard - the configuration editor
#
# The text of colvars and biases, as written, with its comments: templates
# and atoms are inserted at the cursor. Apply is all or nothing: if the
# module refuses the text, its error is shown under it (and the line, when
# known), and the configuration stays as it was.
#

namespace eval ::CVDash::Editor {
    variable w .cvdash.editor
    variable mode ""         ;# all | objects | new | text
    variable replace {}      ;# the colvars and biases the text replaces
    variable applied ""      ;# the text as last opened or applied
    variable title ""
    variable err_text ""      ;# the text an error was marked in
    variable hl_after ""
    variable gutter_after ""
    variable E
    array set E {
        wrap none category colvar filter "" seltext "" auto 1 filetype atomsFile label_kind Bonds
        msg "" rep ""
    }
    variable categories {colvar "Colvars" component "Components" bias "Biases" other "Other"}
    variable links {
        "Colvars"            "#sec:colvar"
        "Components"         "#sec:cvc_list"
        "Atom groups"        "#sec:colvar_atom_groups"
        "Biases"             "#sec:colvarbias"
        "The dashboard"      "#sec:dashboard"
    }
}

# Open the editor on:
#   all                  the whole configuration
#   objects {names}      colvars and biases
#   new colvar|bias text a new object (from a template)
#   text text ?title?    any text (a file that was refused)
proc ::CVDash::Editor::open {what args} {
    variable w; variable mode; variable replace; variable applied; variable title
    if {[winfo exists $w] && [modified]} {
        set a [tk_messageBox -parent $w -icon question -type yesno -title "Colvars Dashboard" \
            -message "The editor has changes that were not applied. Discard them?"]
        if {$a ne "yes"} { raise $w; return }
    }
    switch -- $what {
        all {
            set text [::CVDash::Core::whole_config]
            set mode all
            set replace {}
            set title "The whole configuration"
        }
        objects {
            set names [lindex $args 0]
            set text ""
            foreach n $names {
                set kind [expr {$n in [::CVDash::Core::colvars] ? "colvar" : "bias"}]
                append text [::CVDash::Core::object_text $kind $n] \n\n
            }
            set text [string trimright $text]\n
            set mode objects
            set replace $names
            set title "Editing [join $names {, }]"
        }
        new {
            lassign $args kind text
            set mode new
            set replace {}
            set title "New [expr {$kind eq "colvar" ? "colvar" : "bias"}]"
        }
        text {
            lassign $args text t
            set mode text
            set replace {}
            set title [expr {$t eq "" ? "Configuration" : $t}]
        }
        default { error "unknown editor mode \"$what\"" }
    }
    _build
    $w.main.r.t delete 1.0 end
    $w.main.r.t insert 1.0 $text
    $w.main.r.t edit reset
    $w.main.r.t edit modified 0
    set applied [$w.main.r.t get 1.0 end-1c]
    $w.head.title configure -text $title
    wm title $w "Colvars Dashboard — $title"
    _message "" ""
    _highlight
    _gutter
    wm deiconify $w
    raise $w
    # (a starting template is not sent to the AI assistant)
    ::CVDash::LLM::llm_reset [expr {$mode eq "new" ? $applied : ""}]
    if {$mode eq "new"} { $w.main.l.nb select $w.main.l.nb.tpl }
    ::focus $w.main.r.t
    if {$mode eq "new"} { _select_name }
}

# Show the assistant's tab; ask: ready to type the request.
proc ::CVDash::Editor::show_assistant {{ask 0}} {
    variable w; variable mode
    # (not over changes that the user chose to keep)
    if {![winfo exists $w] || $mode ne "new" || [modified]} return
    $w.main.l.nb select $w.main.l.nb.ai
    if {$ask} { ::focus $w.main.l.nb.ai.request }
}

proc ::CVDash::Editor::modified {} {
    variable w; variable applied
    if {![winfo exists $w]} { return 0 }
    expr {[$w.main.r.t get 1.0 end-1c] ne $applied}
}

# In a new object, select the name after "name" so that typing replaces it.
proc ::CVDash::Editor::_select_name {} {
    variable w
    set t $w.main.r.t
    set i [$t search -regexp -nocase {^\s*name\s+\S+} 1.0 end]
    if {$i eq ""} return
    set line [$t get "$i linestart" "$i lineend"]
    if {[regexp -indices -nocase {name\s+(\S+)} $line -> r]} {
        lassign $r a b
        set ln [lindex [split $i .] 0]
        $t tag remove sel 1.0 end
        $t tag add sel $ln.$a $ln.[expr {$b + 1}]
        $t mark set insert $ln.[expr {$b + 1}]
        # the start of the line: the window may still be narrow here, and
        # would scroll to the right for the name
        $t see $ln.0
    }
}

proc ::CVDash::Editor::_build {} {
    variable w; variable E; variable categories; variable links
    if {[winfo exists $w]} return
    toplevel $w
    wm protocol $w WM_DELETE_WINDOW ::CVDash::Editor::close
    set mod $::CVDash::GUI::mod
    set ml $::CVDash::GUI::modlabel
    # head: what is edited, and the actions
    set h [ttk::frame $w.head -padding {10 8 10 4}]
    pack $h -side top -fill x
    ttk::label $h.title -style CvdTitle.TLabel
    pack $h.title -side left
    ttk::button $h.close -text "Close" -command ::CVDash::Editor::close
    ttk::button $h.ok -text "OK" -command {::CVDash::Editor::apply 1}
    ttk::button $h.apply -text "Apply" -command {::CVDash::Editor::apply 0}
    pack $h.close $h.ok $h.apply -side right -padx {6 0}
    ::CVDash::Tip::add $h.apply "Apply the text ($ml+S): all of it or nothing, the editor stays open"
    ::CVDash::Tip::add $h.ok "Apply and close ($ml+Return)"

    ttk::panedwindow $w.main -orient horizontal
    pack $w.main -side top -fill both -expand 1 -padx 8
    # the side panel: templates, atoms, help
    set L [ttk::frame $w.main.l -padding {0 0 6 0}]
    $w.main add $L -weight 0
    set nb [ttk::notebook $L.nb]
    pack $nb -fill both -expand 1
    foreach {key title} {tpl Templates atoms Atoms ai "AI assistant" help Help} {
        ttk::frame $nb.$key -padding 6
        $nb add $nb.$key -text $title
    }
    set T $nb.tpl
    ttk::combobox $T.cat -state readonly -width 14 -values [dict values $categories]
    $T.cat set [dict get $categories $E(category)]
    bind $T.cat <<ComboboxSelected>> ::CVDash::Editor::_category
    ttk::entry $T.filter -textvariable ::CVDash::Editor::E(filter) -width 14
    bind $T.filter <KeyRelease> ::CVDash::Editor::_fill_templates
    ::CVDash::Tip::add $T.filter "Filter the templates by name"
    listbox $T.list -height 9 -width 30 -exportselection 0 -activestyle none -borderwidth 1 -relief solid -highlightthickness 0
    bind $T.list <<ListboxSelect>> ::CVDash::Editor::_preview
    bind $T.list <Double-1> ::CVDash::Editor::insert_template
    bind $T.list <Return> ::CVDash::Editor::insert_template
    text $T.prev -height 11 -width 34 -font CvdMono -wrap none -relief solid -borderwidth 1 -state disabled \
        -background #fbfbfc -foreground #374151
    ttk::button $T.ins -text "Insert at the cursor" -command ::CVDash::Editor::insert_template
    grid $T.cat -row 0 -column 0 -sticky ew
    grid $T.filter -row 0 -column 1 -sticky ew -padx {4 0}
    grid $T.list -row 1 -column 0 -columnspan 2 -sticky nsew -pady {4 0}
    grid $T.prev -row 2 -column 0 -columnspan 2 -sticky nsew -pady {4 0}
    grid $T.ins -row 3 -column 0 -columnspan 2 -sticky w -pady {4 0}
    grid columnconfigure $T 0 -weight 1
    grid rowconfigure $T 1 -weight 1

    set A $nb.atoms
    ttk::label $A.l1 -text "Atoms of a VMD selection" -style CvdSection.TLabel
    ttk::entry $A.sel -textvariable ::CVDash::Editor::E(seltext) -width 26
    bind $A.sel <Return> ::CVDash::Editor::insert_selection
    ttk::checkbutton $A.auto -text "Keep up to date" -variable ::CVDash::Editor::E(auto)
    ::CVDash::Tip::add $A.auto "A comment (# VMD_selection: …) names the selection: its atoms are written again when the\nconfiguration is applied or moved to another molecule"
    ttk::button $A.ins -text "Insert" -command ::CVDash::Editor::insert_selection
    ttk::label $A.l2 -text "A representation's atoms" -style CvdSection.TLabel
    ttk::combobox $A.rep -state readonly -width 26 -textvariable ::CVDash::Editor::E(rep) -postcommand ::CVDash::Editor::_reps
    bind $A.rep <<ComboboxSelected>> {set ::CVDash::Editor::E(seltext) $::CVDash::Editor::E(rep); ::CVDash::Editor::insert_selection}
    ::CVDash::Tip::add $A.rep "The selection of one of the molecule's representations (Graphics ▸ Representations)"
    ttk::label $A.l3 -text "VMD's labels (Mouse ▸ Label)" -style CvdSection.TLabel
    set lf [ttk::frame $A.lf]
    foreach {k t} {Atoms "Atoms" Bonds "Distances" Angles "Angles" Dihedrals "Dihedrals"} {
        set b $lf.[string tolower $k]
        ttk::button $b -text $t -command [list ::CVDash::Editor::insert_labels $k]
        pack $b -side left -padx {0 3}
    }
    ::CVDash::Tip::add $lf.atoms "The labelled atoms, as an atomNumbers line"
    ::CVDash::Tip::add $lf.bonds "A distance component for each bond label"
    ttk::label $A.l4 -text "A file" -style CvdSection.TLabel
    set ff [ttk::frame $A.ff]
    ttk::radiobutton $ff.a -text "atomsFile" -value atomsFile -variable ::CVDash::Editor::E(filetype)
    ttk::radiobutton $ff.r -text "refPositionsFile" -value refPositionsFile -variable ::CVDash::Editor::E(filetype)
    ttk::button $ff.b -text "Choose…" -command ::CVDash::Editor::insert_file
    pack $ff.a $ff.r -side left -padx {0 4}
    pack $ff.b -side left
    grid $A.l1 -row 0 -column 0 -columnspan 2 -sticky w
    grid $A.sel -row 1 -column 0 -columnspan 2 -sticky ew
    grid $A.auto $A.ins -row 2 -sticky w -pady {2 0}
    grid configure $A.ins -sticky e
    grid $A.l2 -row 3 -column 0 -columnspan 2 -sticky w -pady {10 0}
    grid $A.rep -row 4 -column 0 -columnspan 2 -sticky ew
    grid $A.l3 -row 5 -column 0 -columnspan 2 -sticky w -pady {10 0}
    grid $lf -row 6 -column 0 -columnspan 2 -sticky w
    grid $A.l4 -row 7 -column 0 -columnspan 2 -sticky w -pady {10 0}
    grid $ff -row 8 -column 0 -columnspan 2 -sticky w
    ttk::label $A.note -style CvdMuted.TLabel -wraplength 260 -justify left \
        -text "Atom numbers of the Colvars module start at 1: atom index + 1 in VMD."
    grid $A.note -row 9 -column 0 -columnspan 2 -sticky w -pady {10 0}
    grid columnconfigure $A 0 -weight 1

    ::CVDash::LLM::llm_panel $nb.ai

    set H $nb.help
    ttk::label $H.l -text "The Colvars manual (web)" -style CvdSection.TLabel
    pack $H.l -side top -anchor w
    set i 0
    foreach {t a} $links {
        ttk::button $H.b[incr i] -text $t -style Toolbutton -command [list ::CVDash::GUI::browse "$::CVDash::GUI::manual$a"]
        pack $H.b$i -side top -anchor w
    }
    ttk::label $H.keys -style CvdMuted.TLabel -justify left -wraplength 260 -text \
        "$ml+S apply · $ml+Return apply and close · Tab and Shift+Tab indent · $ml+/ comment or uncomment the lines · $ml+Z undo. Lines starting with # are comments."
    pack $H.keys -side top -anchor w -pady {10 0}

    # the text, with its line numbers
    set R [ttk::frame $w.main.r]
    $w.main add $R -weight 1
    canvas $R.g -width 36 -highlightthickness 0 -background #f3f4f6
    text $R.t -undo 1 -autoseparators 1 -wrap $E(wrap) -font CvdMono -width 72 -height 30 \
        -relief flat -borderwidth 0 -padx 6 -pady 4 -background white -foreground #1f2937 \
        -insertbackground #111827 -selectbackground #cfe0fb -tabs "[expr {4 * [font measure CvdMono 0]}]"
    ttk::scrollbar $R.ys -orient vertical -command [list ::CVDash::Editor::_yview]
    ttk::scrollbar $R.xs -orient horizontal -command [list $R.t xview]
    $R.t configure -yscrollcommand [list ::CVDash::Editor::_yset] -xscrollcommand [list $R.xs set]
    grid $R.g $R.t $R.ys -row 0 -sticky nsew
    grid $R.xs -row 1 -column 1 -sticky ew
    grid columnconfigure $R 1 -weight 1
    grid rowconfigure $R 0 -weight 1
    set t $R.t
    $t tag configure comment -foreground #6b7280 -font CvdMonoItalic
    $t tag configure block -foreground #1d4ed8 -font CvdMonoBold
    $t tag configure key -foreground #7c3aed
    $t tag configure num -foreground #0f766e
    $t tag configure nameval -font CvdMonoBold -foreground #111827
    $t tag configure brace -foreground #9ca3af
    $t tag configure match -background #fde68a
    $t tag configure errline -background #fde2e2
    $t tag raise sel
    bind $t <<Modified>> ::CVDash::Editor::_modified
    bind $t <KeyRelease> +::CVDash::Editor::_match_later
    bind $t <ButtonRelease-1> +::CVDash::Editor::_match_later
    bind $t <Configure> ::CVDash::Editor::_gutter_later
    bind $t <Tab> {::CVDash::Editor::indent 1; break}
    bind $t <Shift-Tab> {::CVDash::Editor::indent -1; break}
    catch {bind $t <ISO_Left_Tab> {::CVDash::Editor::indent -1; break}}
    bind $t <$mod-slash> {::CVDash::Editor::toggle_comment; break}
    bind $t <$mod-a> {%W tag add sel 1.0 end-1c; break}
    bind $w <$mod-s> {::CVDash::Editor::apply 0; break}
    bind $w <$mod-S> {::CVDash::Editor::apply 0; break}
    # (on the text too, where the widget's own binding would first insert a new line)
    foreach k {Return KP_Enter} {
        foreach x [list $w $t] { bind $x <$mod-$k> {::CVDash::Editor::apply 1; break} }
    }
    bind $w <Escape> ::CVDash::Editor::close

    # the message bar and the options
    set B [ttk::frame $w.bar -padding {10 4 10 8}]
    # (before the panes, which would leave it no room in a small window)
    pack $B -side bottom -fill x -before $w.main
    label $B.msg -textvariable ::CVDash::Editor::E(msg) -anchor w -justify left -wraplength 760 \
        -padx 8 -pady 4 -font CvdUI
    pack $B.msg -side top -fill x
    set o [ttk::frame $B.o]
    pack $o -side top -fill x -pady {4 0}
    ttk::checkbutton $o.wrap -text "Wrap lines" -variable ::CVDash::Editor::E(wrap) -onvalue word -offvalue none \
        -command {$::CVDash::Editor::w.main.r.t configure -wrap $::CVDash::Editor::E(wrap); ::CVDash::Editor::_gutter}
    ttk::button $o.strip -text "Remove comments" -command ::CVDash::Editor::strip_comments
    ttk::button $o.revert -text "Revert" -command ::CVDash::Editor::revert
    pack $o.wrap -side left
    pack $o.revert $o.strip -side right -padx {6 0}
    ::CVDash::Tip::add $o.revert "Back to the text as it was opened or last applied"
    ::CVDash::Theme::style_tree $w
    ::CVDash::Theme::bg_widget $B.msg
    _fill_templates
    wm geometry $w 1060x680
    wm minsize $w 760 420
}

proc ::CVDash::Editor::close {} {
    variable w
    if {![winfo exists $w]} return
    if {[modified]} {
        set a [tk_messageBox -parent $w -icon question -type yesno -title "Colvars Dashboard" \
            -message "Close the editor without applying its changes?"]
        if {$a ne "yes"} return
    }
    destroy $w
}

# A message under the text: kind "" (none), ok, error.
proc ::CVDash::Editor::_message {kind msg} {
    variable w; variable E
    set E(msg) $msg
    set l $w.bar.msg
    switch -- $kind {
        error { $l configure -background #fde2e2 -foreground #7f1d1d }
        ok    { $l configure -background #dcfce7 -foreground #14532d }
        default { $l configure -background [::CVDash::Theme::bg] -foreground #374151 }
    }
}

#---------------------------------------------------------------------------
# Applying
#---------------------------------------------------------------------------

proc ::CVDash::Editor::apply {close_after} {
    variable w; variable mode; variable replace; variable applied; variable title
    if {![winfo exists $w]} return
    set t $w.main.r.t
    $t tag remove errline 1.0 end
    set text [$t get 1.0 end-1c]
    if {[string trim $text] eq "" && $mode ne "all"} {
        if {[llength $replace]} {
            set a [tk_messageBox -parent $w -icon question -type yesno -title "Colvars Dashboard" \
                -message "The text is empty: delete [join $replace {, }]?"]
            if {$a ne "yes"} return
            if {[catch {::CVDash::Core::delete $replace} err]} { _message error $err; return }
            set replace {}
            set applied $text
            ::CVDash::GUI::config_changed
            destroy $w
            return
        }
        _message error "The text is empty."
        return
    }
    # placeholders left by the AI assistant must be replaced first
    set missing [::CVDash::LLM::llm_placeholders $text]
    if {[llength $missing]} {
        _message error "Replace the placeholders before applying: <<[join $missing {>>, <<}]>>"
        return
    }
    # existing objects that the text defines again, other than those opened
    # in the editor, are replaced once confirmed
    set rep $replace
    if {$mode ne "all"} {
        set redefined [_redefined $text]
        if {[llength $redefined]} {
            set a [tk_messageBox -parent $w -icon question -type okcancel -title "Colvars Dashboard" \
                -message "The text defines existing objects again: [join $redefined {, }]. Replace them?" \
                -detail "If the module refuses the text, they stay as they are."]
            if {$a ne "ok"} return
            lappend rep {*}$redefined
        }
    }
    $w configure -cursor watch
    update idletasks
    if {$mode eq "all"} {
        set err [catch {::CVDash::Core::apply_all $text} r]
    } else {
        set err [catch {::CVDash::Core::apply $text $rep} r]
    }
    $w configure -cursor ""
    if {$err} {
        variable err_text $text
        _message error "The Colvars module refused the text; the configuration is as it was.\n$r"
        # (a line number of the dashboard's own checks is of this text; the
        # module's messages are about the whole configuration it rebuilt)
        if {[regexp {^the configuration is not valid: line (\d+)|^the colvar at line (\d+)} $r -> l1 l2]} {
            set ln [expr {$l1 ne "" ? $l1 : $l2}]
            $t tag add errline $ln.0 "$ln.0 lineend + 1c"
            $t see $ln.0
        } else {
            _mark_error $r
        }
        ::CVDash::LLM::llm_apply_failed $r
        ::CVDash::GUI::config_changed 0
        return
    }
    ::CVDash::LLM::llm_applied
    set applied $text
    if {$mode ne "all"} {
        set mode objects
        set replace $r
        set title "Editing [join $r {, }]"
        $w.head.title configure -text $title
        wm title $w "Colvars Dashboard — $title"
    }
    set msg "Applied: [join $r {, }]."
    if {[llength $::CVDash::Core::warnings]} { append msg "  Warning: [join $::CVDash::Core::warnings {; }]" }
    ::CVDash::GUI::config_changed
    ::CVDash::GUI::status $msg
    if {$close_after} {
        destroy $w
    } else {
        _message ok $msg
    }
}

# The colvars and biases that text defines and that exist already, other than
# those opened in the editor.
proc ::CVDash::Editor::_redefined {text} {
    variable replace
    # (text that cannot be split is refused, with the reason, when applied)
    if {[catch {::CVDash::Config::split_config $text} parts]} { return {} }
    ::CVDash::Core::sync
    set have [dict create colvar [::CVDash::Core::colvars] bias [::CVDash::Core::biases] other {}]
    set out {}
    foreach b [lindex $parts 1] {
        set n [dict get $b name]
        if {$n ne "" && $n in [dict get $have [dict get $b kind]] && $n ni $replace && $n ni $out} { lappend out $n }
    }
    return $out
}

# Mark the line the module's error most likely points to: a quoted word
# of the message that the text holds (a name, a keyword).
proc ::CVDash::Editor::_mark_error {msg} {
    variable w
    set t $w.main.r.t
    foreach q [regexp -all -inline {"[^"\n]{1,60}"} $msg] {
        set q [string trim $q \"]
        if {[string length $q] < 2} continue
        set i [$t search -nocase -- $q 1.0 end]
        if {$i ne ""} {
            $t tag add errline "$i linestart" "$i lineend + 1c"
            $t see $i
            return
        }
    }
}

proc ::CVDash::Editor::revert {} {
    variable w; variable applied
    set t $w.main.r.t
    $t delete 1.0 end
    $t insert 1.0 $applied
    _message "" ""
    _highlight
}

#---------------------------------------------------------------------------
# Inserting
#---------------------------------------------------------------------------

# Insert text at the cursor (replacing the selection), each of its lines
# after the first indented as the cursor's line.
proc ::CVDash::Editor::insert {text} {
    variable w
    set t $w.main.r.t
    if {[$t tag ranges sel] ne ""} { $t delete sel.first sel.last }
    set line [$t get "insert linestart" insert]
    regexp {^\s*} $line ind
    if {[string trim $line] ne ""} {
        # in the middle of a line: start a new one
        regexp {^\s*} [$t get "insert linestart" "insert lineend"] ind
        $t insert insert "\n$ind"
    }
    set lines [split [string trimright $text \n] \n]
    set out [lindex $lines 0]
    foreach l [lrange $lines 1 end] { append out \n $ind $l }
    $t edit separator
    $t insert insert "$out\n$ind"
    $t edit separator
    $t see insert
    _highlight
    ::focus $t
}

proc ::CVDash::Editor::_category {} {
    variable w; variable E; variable categories
    set lab [$w.main.l.nb.tpl.cat get]
    dict for {k v} $categories { if {$v eq $lab} { set E(category) $k } }
    _fill_templates
}

proc ::CVDash::Editor::_fill_templates {} {
    variable w; variable E
    set L $w.main.l.nb.tpl.list
    if {![winfo exists $L]} return
    $L delete 0 end
    set f [string trim $E(filter)]
    foreach name [dict keys [::CVDash::Config::templates $E(category)]] {
        if {$f eq "" || [string match -nocase *$f* $name]} { $L insert end $name }
    }
    if {[$L size]} { $L selection set 0 }
    _preview
}

proc ::CVDash::Editor::_template {} {
    variable w; variable E
    set L $w.main.l.nb.tpl.list
    set k [$L curselection]
    if {$k eq ""} { return "" }
    dict get [::CVDash::Config::templates $E(category)] [$L get $k]
}

proc ::CVDash::Editor::_preview {} {
    variable w
    set p $w.main.l.nb.tpl.prev
    $p configure -state normal
    $p delete 1.0 end
    $p insert 1.0 [_template]
    $p configure -state disabled
}

proc ::CVDash::Editor::insert_template {} {
    set t [_template]
    if {$t ne ""} { insert $t }
}

proc ::CVDash::Editor::insert_selection {} {
    variable w; variable E
    set m $::CVDash::Core::molid
    set sel [string trim $E(seltext)]
    if {$sel eq ""} { _message error "Type a VMD selection (for example: protein and resid 10 to 20 and name CA)."; return }
    if {[catch {
        if {$E(auto)} {
            set txt [::CVDash::Config::auto_atoms $m $sel]
        } else {
            set txt [::CVDash::Config::atom_line $m $sel]
        }
    } err]} {
        _message error "The selection: $err"
        return
    }
    set s [atomselect $m $sel]
    set n [$s num]
    $s delete
    insert $txt
    _message "" "$n atoms of \"$sel\"."
}

proc ::CVDash::Editor::_reps {} {
    variable w
    set m $::CVDash::Core::molid
    set out {}
    if {[::CVDash::Core::_mol_exists $m]} {
        for {set i 0} {$i < [molinfo $m get numreps]} {incr i} {
            set s [lindex [molinfo $m get [list [list selection $i]]] 0]
            if {$s ni $out} { lappend out $s }
        }
    }
    $w.main.l.nb.atoms.rep configure -values $out
}

# The atoms of VMD's labels: an atomNumbers line (Atoms), or a component
# for each label (Bonds: distance, Angles: angle, Dihedrals: dihedral).
proc ::CVDash::Editor::insert_labels {kind} {
    set m $::CVDash::Core::molid
    set ind $::CVDash::Config::indent
    set n [dict get {Atoms 1 Bonds 2 Angles 3 Dihedrals 4} $kind]
    set comp [dict get {Atoms "" Bonds distance Angles angle Dihedrals dihedral} $kind]
    set out ""
    set ids {}
    set skipped 0
    foreach l [label list $kind] {
        if {[lindex $l [expr {$n + 1}]] eq "hide"} continue
        set atoms [lrange $l 0 [expr {$n - 1}]]
        if {[llength [lsearch -all -inline -not -index 0 $atoms $m]]} { incr skipped; continue }
        if {$kind eq "Atoms"} {
            lappend ids [expr {[lindex $atoms 0 1] + 1}]
            continue
        }
        append out "$comp \{\n"
        set i 1
        foreach a $atoms { append out "${ind}group$i \{ atomNumbers [expr {[lindex $a 1] + 1}] \}\n"; incr i }
        append out "\}\n"
    }
    if {$kind eq "Atoms" && [llength $ids]} { set out "# labelled atoms\natomNumbers [join $ids]" }
    if {$out eq ""} {
        _message error "No [string tolower $kind] labels of molecule $m are shown (Mouse ▸ Label ▸ [expr {$kind eq "Bonds" ? "Bonds" : $kind}] in VMD's window).[expr {$skipped ? " $skipped labels are of other molecules." : ""}]"
        return
    }
    insert $out
}

proc ::CVDash::Editor::insert_file {} {
    variable w; variable E
    set f [tk_getOpenFile -parent $w -title $E(filetype) -filetypes {{"PDB" {.pdb}} {"XYZ" {.xyz}} {"All files" *}}]
    if {$f eq ""} return
    set col [string range $E(filetype) 0 end-4]
    insert "$E(filetype) $f\n# ${col}Col O\n# ${col}ColValue 1"
}

#---------------------------------------------------------------------------
# Editing helpers
#---------------------------------------------------------------------------

proc ::CVDash::Editor::_lines {} {
    variable w
    set t $w.main.r.t
    if {[$t tag ranges sel] ne ""} {
        set a [lindex [split [$t index sel.first] .] 0]
        set b [$t index sel.last]
        lassign [split $b .] bl bc
        if {$bc == 0 && $bl > $a} { incr bl -1 }
        return [list $a $bl]
    }
    set l [lindex [split [$t index insert] .] 0]
    list $l $l
}

proc ::CVDash::Editor::indent {d} {
    variable w
    set t $w.main.r.t
    set ind $::CVDash::Config::indent
    if {$d > 0 && [$t tag ranges sel] eq ""} {
        $t insert insert $ind
        return
    }
    lassign [_lines] a b
    $t edit separator
    for {set l $a} {$l <= $b} {incr l} {
        if {$d > 0} {
            $t insert $l.0 $ind
        } else {
            set s [$t get $l.0 "$l.0 lineend"]
            regexp {^ {0,4}} $s lead
            if {[string length $lead]} { $t delete $l.0 $l.[string length $lead] }
        }
    }
    $t edit separator
    $t tag add sel $a.0 "$b.0 lineend"
    _highlight
}

proc ::CVDash::Editor::toggle_comment {} {
    variable w
    set t $w.main.r.t
    lassign [_lines] a b
    set all 1
    for {set l $a} {$l <= $b} {incr l} {
        set s [$t get $l.0 "$l.0 lineend"]
        if {[string trim $s] ne "" && ![regexp {^\s*#} $s]} { set all 0 }
    }
    $t edit separator
    for {set l $a} {$l <= $b} {incr l} {
        set s [$t get $l.0 "$l.0 lineend"]
        if {$all} {
            if {[regexp -indices {^\s*(# ?)} $s -> r]} { $t delete $l.[lindex $r 0] $l.[expr {[lindex $r 1] + 1}] }
        } elseif {[string trim $s] ne ""} {
            regexp {^\s*} $s lead
            $t insert $l.[string length $lead] "# "
        }
    }
    $t edit separator
    _highlight
}

proc ::CVDash::Editor::strip_comments {} {
    variable w
    set t $w.main.r.t
    set out {}
    foreach line [split [$t get 1.0 end-1c] \n] {
        if {[regexp {^\s*#} $line]} continue
        set i [string first # $line]
        if {$i >= 0} { set line [string trimright [string range $line 0 [expr {$i - 1}]]] }
        lappend out $line
    }
    $t edit separator
    $t delete 1.0 end
    $t insert 1.0 [join $out \n]
    $t edit separator
    _highlight
}

#---------------------------------------------------------------------------
# Highlighting, matching braces, line numbers
#---------------------------------------------------------------------------

proc ::CVDash::Editor::_modified {} {
    variable w; variable hl_after; variable err_text
    set t $w.main.r.t
    if {![$t edit modified]} return
    $t edit modified 0
    # an error's mark stays until the text changes
    if {[$t get 1.0 end-1c] ne $err_text} { $t tag remove errline 1.0 end }
    after cancel $hl_after
    set hl_after [after 150 ::CVDash::Editor::_highlight]
    _gutter_later
}

proc ::CVDash::Editor::_highlight {} {
    variable w
    set t $w.main.r.t
    if {![winfo exists $t]} return
    foreach tag {comment block key num nameval brace} { $t tag remove $tag 1.0 end }
    set ln 0
    set depth 0
    foreach line [split [$t get 1.0 end-1c] \n] {
        incr ln
        set ci [string first # $line]
        set code [expr {$ci < 0 ? $line : [string range $line 0 [expr {$ci - 1}]]}]
        if {$ci >= 0} { $t tag add comment $ln.$ci "$ln.0 lineend" }
        if {[regexp -indices {^\s*([^\s\{\}#]+)\s*\{} $code -> r]} {
            $t tag add block $ln.[lindex $r 0] $ln.[expr {[lindex $r 1] + 1}]
        } elseif {[regexp -indices {^\s*([^\s\{\}#]+)} $code -> r]} {
            $t tag add key $ln.[lindex $r 0] $ln.[expr {[lindex $r 1] + 1}]
            if {[regexp -nocase -indices {^\s*name\s+([^\s\{\}#]+)} $code -> v]} {
                $t tag add nameval $ln.[lindex $v 0] $ln.[expr {[lindex $v 1] + 1}]
            }
        }
        if {[string length $code] < 400} {
            foreach {all r} [regexp -all -indices -inline {(?:^|[\s(,])([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)(?=[\s),]|$)} $code] {
                $t tag add num $ln.[lindex $r 0] $ln.[expr {[lindex $r 1] + 1}]
            }
        }
        foreach r [regexp -all -indices -inline {[\{\}]} $code] {
            $t tag add brace $ln.[lindex $r 0] $ln.[expr {[lindex $r 1] + 1}]
        }
    }
    _match
}

proc ::CVDash::Editor::_match_later {} {
    after cancel ::CVDash::Editor::_match
    after 60 ::CVDash::Editor::_match
}

# The brace at (or just before) the cursor and its partner, highlighted.
proc ::CVDash::Editor::_match {} {
    variable w
    set t $w.main.r.t
    if {![winfo exists $t]} return
    $t tag remove match 1.0 end
    set i [$t index insert]
    set c [$t get $i]
    if {$c ni {"\{" "\}"}} {
        set i [$t index "insert - 1c"]
        set c [$t get $i]
        if {$c ni {"\{" "\}"}} return
    }
    set text [$t get 1.0 end-1c]
    set pos [$t count -chars 1.0 $i]
    # (braces in comments do not count)
    set depth 0
    if {$c eq "\{"} {
        set n [string length $text]
        for {set k $pos} {$k < $n} {incr k} {
            set ch [string index $text $k]
            if {$ch eq "#"} { set k [expr {[string first \n $text $k] < 0 ? $n : [string first \n $text $k]}]; continue }
            if {$ch eq "\{"} { incr depth } elseif {$ch eq "\}"} { incr depth -1; if {$depth == 0} break }
        }
        if {$depth != 0} return
    } else {
        for {set k $pos} {$k >= 0} {incr k -1} {
            set ch [string index $text $k]
            if {$ch eq "\}"} { incr depth } elseif {$ch eq "\{"} { incr depth -1; if {$depth == 0} break }
        }
        if {$depth != 0} return
    }
    $t tag add match $i "$i + 1c"
    $t tag add match "1.0 + $k chars" "1.0 + [expr {$k + 1}] chars"
}

proc ::CVDash::Editor::_yset {args} {
    variable w
    $w.main.r.ys set {*}$args
    _gutter_later
}
proc ::CVDash::Editor::_yview {args} {
    variable w
    $w.main.r.t yview {*}$args
    _gutter
}
proc ::CVDash::Editor::_gutter_later {} {
    variable gutter_after
    after cancel $gutter_after
    set gutter_after [after 20 ::CVDash::Editor::_gutter]
}
proc ::CVDash::Editor::_gutter {} {
    variable w
    set g $w.main.r.g
    set t $w.main.r.t
    if {![winfo exists $g]} return
    $g delete all
    set last [lindex [split [$t index end-1c] .] 0]
    set wd [expr {[font measure CvdMono [string repeat 0 [string length $last]]] + 12}]
    if {[$g cget -width] != $wd} { $g configure -width $wd }
    # one number per line, at its first display line (or at the top, for a
    # line begun above): from line to line, not display line to display
    # line (the reference positions of a colvar can be one long line)
    set i [$t index @0,0]
    while 1 {
        set d [$t dlineinfo $i]
        if {$d eq ""} break
        set ln [lindex [split $i .] 0]
        $g create text [expr {$wd - 4}] [expr {[lindex $d 1] + [lindex $d 4]}] -anchor se -text $ln \
            -font CvdMono -fill #9ca3af
        set n [$t index "$ln.0 + 1 lines"]
        if {[$t compare $n <= $i] || [$t compare $n >= end]} break
        set i $n
    }
}
