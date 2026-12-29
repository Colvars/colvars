#
# Colvars Dashboard - sessions, configuration files, export, figures and
# movies in the window
#

namespace eval ::CVDash::GUI {
    # Window settings stored in session files, and the values each may take
    # (a session file is data: every value is checked before it is used).
    variable session_keys {
        first {int 0 1e12}  last {int -1 1e12}  step {int 1 1e12}  dt {num 0 1e12}
        auto_compute bool  track_frame bool  series_values bool  tab tab
        x_axis {one frame time}  tl_mode {one auto overlay stacked}  tl_avg {one 0 5 11 25 51 101}
        tl_restraints bool  tl_unwrap bool
        dist_show {one density counts pmf}  dist_bins {one auto 20 40 60 100}  dist_T {num 1 1e5}
        dist_cum bool  dist_mean bool  dist_restraints bool
        pair_show {one points density fe}  pair_cmap palette  pair_bins {one 20 30 40 60 80}  pair_T {num 1 1e5}
        pair_fecap optnum  pair_path bool  pair_swap bool  pair_restraints bool
        en_total bool  fo_show {one colvars atoms}  corr_show {one matrix acf}  corr_cmap palette  corr_values bool
        corr_maxlag optint  win_from optint  win_to optint
        plot_grid bool  plot_legend bool  plot_cursor bool  plot_lw {one 1 1.4 2 3}  plot_ps {one 1 1.6 2.5 4}
        pal_series palette
    }
}

#---------------------------------------------------------------------------
# Window state in sessions
#---------------------------------------------------------------------------

proc ::CVDash::GUI::_valid_setting {k v} {
    variable session_keys; variable tabs
    if {![dict exists $session_keys $k]} { return 0 }
    set spec [dict get $session_keys $k]
    if {[catch {
        switch -- [lindex $spec 0] {
            bool   { set ok [string is boolean -strict $v] }
            int    { lassign $spec - lo hi
                     set ok [expr {[string is wideinteger -strict $v] && $v >= $lo && $v <= $hi}] }
            num    { lassign $spec - lo hi
                     set ok [expr {[::CVDash::_finite $v] && $v >= $lo && $v <= $hi}] }
            one    { set ok [expr {$v in [lrange $spec 1 end]}] }
            optint { set ok [expr {$v eq "" || ([string is integer -strict $v] && $v >= 0)}] }
            optnum { set ok [expr {$v eq "" || ([::CVDash::_finite $v] && $v > 0 && $v < 1e9)}] }
            tab    { set ok [dict exists $tabs $v] }
            palette { set ok [::CVDash::Cmap::valid $v] }
            default { set ok 0 }
        }
    }]} { return 0 }
    return $ok
}

proc ::CVDash::GUI::_valid_view {v} {
    if {[catch {llength $v} n] || $n != 4} { return 0 }
    foreach m $v {
        if {[catch {llength $m} r] || $r != 4} { return 0 }
        foreach row $m {
            if {[catch {llength $row} c] || $c != 4} { return 0 }
            foreach x $row { if {![::CVDash::_finite $x]} { return 0 } }
        }
    }
    return 1
}

proc ::CVDash::GUI::session_state {} {
    variable S; variable session_keys; variable cvtree
    set settings {}
    foreach k [dict keys $session_keys] { if {[info exists S($k)]} { dict set settings $k $S($k) } }
    set view {}
    set m $::CVDash::Core::molid
    if {[::CVDash::Core::_mol_exists $m]} {
        set view [molinfo $m get {center_matrix rotate_matrix scale_matrix global_matrix}]
    }
    set items {}
    if {[winfo exists $cvtree]} { set items [$cvtree selection] }
    dict create settings $settings rows $items biases [selected_biases] view $view
}

# Apply a session's window state; returns the names of settings that were
# not valid (and were left as they were).
proc ::CVDash::GUI::apply_session_state {g} {
    variable S; variable cvtree; variable btree
    set bad {}
    if {[catch {dict size $g}]} { return {gui} }
    if {[dict exists $g settings] && ![catch {dict size [dict get $g settings]}]} {
        dict for {k v} [dict get $g settings] {
            if {[_valid_setting $k $v]} { set S($k) $v } else { lappend bad $k }
        }
    }
    populate
    if {[dict exists $g rows] && [string is list [dict get $g rows]]} {
        set items [lmap it [lrange [dict get $g rows] 0 9999] {expr {[$cvtree exists $it] ? $it : [continue]}}]
        foreach it $items { set p [$cvtree parent $it]; if {$p ne ""} { $cvtree item $p -open 1 } }
        $cvtree selection set $items
    }
    if {[dict exists $g biases] && [string is list [dict get $g biases]]} {
        set items [lmap b [dict get $g biases] {expr {[$btree exists b:$b] ? "b:$b" : [continue]}}]
        $btree selection set $items
    }
    set m $::CVDash::Core::molid
    if {[dict exists $g view] && [_valid_view [dict get $g view]] && [::CVDash::Core::_mol_exists $m]} {
        catch {foreach mm [molinfo list] { molinfo $mm set {center_matrix rotate_matrix scale_matrix global_matrix} [dict get $g view] }}
    }
    catch {::CVDash::Core::set_dt [_dt]}
    show_tab $S(tab)
    _opts_show_tab
    redraw
    return $bad
}

#---------------------------------------------------------------------------
# Sessions
#---------------------------------------------------------------------------

proc ::CVDash::GUI::_initial_dir {} {
    variable S
    foreach f [list $S(session_file) $S(out_dir) $S(config_dir)] {
        if {$f ne "" && [file isdirectory [file dirname $f]]} { return [file dirname $f] }
    }
    return [pwd]
}

proc ::CVDash::GUI::_default_prefix {} {
    set m $::CVDash::Core::molid
    if {[::CVDash::Core::_mol_exists $m]} {
        set n [file rootname [molinfo $m get name]]
        regsub -all {[^A-Za-z0-9_.-]} $n _ n
        if {$n ne ""} { return ${n}_colvars }
    }
    return cvdash
}

proc ::CVDash::GUI::save_session {{as 0}} {
    variable S; variable w
    if {![::CVDash::Core::_mol_exists $::CVDash::Core::molid]} { _error "Nothing to save: load a molecule first."; return }
    set f $S(session_file)
    if {$as || $f eq ""} {
        set f [tk_getSaveFile -parent $w -title "Save session" -initialdir [_initial_dir] \
            -initialfile [expr {$f ne "" ? [file tail $f] : "[_default_prefix].cvdash"}] \
            -defaultextension .cvdash -filetypes {{"Colvars Dashboard sessions" {.cvdash}} {"All files" *}}]
        if {$f eq ""} return
    }
    if {[catch {::CVDash::Session::save $f [session_state]} err]} {
        _error "The session was not saved:\n$err"
        return
    }
    set S(session_file) $f
    status "Session saved: $f ([format %.0f [expr {[file size $f] / 1024.0}]] kB)."
}

proc ::CVDash::GUI::open_session_dialog {{f ""}} {
    variable S; variable w
    if {$f eq ""} {
        set f [tk_getOpenFile -parent $w -title "Open session" -initialdir [_initial_dir] \
            -filetypes {{"Colvars Dashboard sessions" {.cvdash}} {"All files" *}}]
        if {$f eq ""} return
    }
    if {[catch {::CVDash::Session::read_file $f} d]} { _error $d; return }
    set trust 0
    set code [::CVDash::Config::code_keywords [dict get $d config]]
    if {[llength $code]} {
        set a [tk_messageBox -parent $w -icon warning -type yesno -title "Colvars Dashboard" \
            -message "This session's configuration makes the Colvars module run Tcl code ([join $code {, }])." \
            -detail "Open it only if you trust where it comes from. Open it?"]
        if {$a ne "yes"} return
        set trust 1
    }
    lassign [::CVDash::Session::find_molecule $d] m how
    set loaded 0
    if {$m < 0} {
        set mol [dict get $d molecule]
        set desc [expr {[dict exists $mol name] ? [dict get $mol name] : "the session's molecule"}]
        set ans [tk_messageBox -parent $w -icon question -type yesno -title "Colvars Dashboard" \
            -message "No loaded molecule matches the session ($desc). Load the files it records?"]
        if {$ans ne "yes"} return
        if {[catch {::CVDash::Session::load_molecule $d} m]} { _error $m; return }
        set loaded 1
    }
    if {[catch {::CVDash::Session::restore $d $m $trust} warnings]} {
        if {$loaded} { catch {mol delete $m} }
        config_changed 0
        _error "The session was not opened:\n$warnings"
        return
    }
    set S(session_file) $f
    config_changed 0
    series_changed
    set bad [apply_session_state [dict get $d gui]]
    set msg "Session opened on molecule $m: [::CVDash::Core::summary]"
    if {$how ne "" && $how ne "files"} { lappend warnings "molecule $m was chosen by its number of atoms[expr {$how eq "name" ? " and name" : ""}], not its files" }
    if {[llength $bad]} { lappend warnings "[llength $bad] window settings were not valid and were left as they were" }
    if {[llength $warnings]} { append msg "  Warning: [join $warnings {; }]." }
    status $msg
}

#---------------------------------------------------------------------------
# Configuration files and colvars.traj
#---------------------------------------------------------------------------

proc ::CVDash::GUI::load_config {} {
    variable S; variable w
    if {[catch {::CVDash::Core::ensure} err]} { _error $err; return }
    set dir [expr {$S(config_dir) ne "" && [file isdirectory $S(config_dir)] ? $S(config_dir) : [pwd]}]
    set f [tk_getOpenFile -parent $w -title "Load a Colvars configuration" -initialdir $dir \
        -filetypes {{"Colvars configuration" {.colvars .in .cfg .conf .dat}} {"All files" *}}]
    if {$f eq ""} return
    set S(config_dir) [file dirname $f]
    if {[catch {::CVDash::Core::load_file $f} r]} {
        set a [tk_messageBox -parent $w -icon error -type yesno -title "Colvars Dashboard" \
            -message "The configuration of [file tail $f] was not applied:" -detail "$r\n\nOpen it in the editor, to fix it?"]
        if {$a eq "yes"} {
            set fh [open $f r]; set text [read $fh]; close $fh
            ::CVDash::Editor::open text $text "[file tail $f]"
        }
        return
    }
    config_changed
    set msg "Loaded [file tail $f]: [join $r {, }]."
    if {[llength $::CVDash::Core::warnings]} { append msg "  Warning: [join $::CVDash::Core::warnings {; }]" }
    status $msg
}

proc ::CVDash::GUI::save_config {} {
    variable S; variable w
    if {![llength [::CVDash::Core::colvars]]} { _error "There is no configuration to save: define colvars first."; return }
    set dir [expr {$S(config_dir) ne "" && [file isdirectory $S(config_dir)] ? $S(config_dir) : [pwd]}]
    set f [tk_getSaveFile -parent $w -title "Save the Colvars configuration" -initialdir $dir \
        -initialfile "[_default_prefix].colvars" -defaultextension .colvars \
        -filetypes {{"Colvars configuration" {.colvars .in}} {"All files" *}}]
    if {$f eq ""} return
    set S(config_dir) [file dirname $f]
    if {[catch {::CVDash::Core::save_file $f} err]} { _error "The configuration was not saved:\n$err"; return }
    status "Configuration saved: $f ([::CVDash::Core::units] units)."
}

proc ::CVDash::GUI::import_traj {} {
    variable S; variable w
    if {[catch {::CVDash::Core::ensure} err]} { _error $err; return }
    set dir [expr {$S(traj_dir) ne "" && [file isdirectory $S(traj_dir)] ? $S(traj_dir) : [_initial_dir]}]
    set files [tk_getOpenFile -parent $w -title "colvars.traj files of the loaded trajectory (in order)" -multiple 1 \
        -initialdir $dir -filetypes {{"Colvars trajectories" {.traj}} {"All files" *}}]
    if {![llength $files]} return
    set S(traj_dir) [file dirname [lindex $files 0]]
    if {[catch {::CVDash::Core::import_traj [lsort $files]} tag]} {
        _error "The files were not imported:\n$tag\n\nThe loaded trajectory must have been written every n-th output step of the colvars.traj file (cvdash traj load … -stride n -skip k sets it by hand)."
        return
    }
    series_changed
    set e [lindex [::CVDash::Core::imports] end]
    status "Imported $tag: [join [dict get $e names] {, }] (row = [dict get $e skip] + [dict get $e stride] × frame)."
}

proc ::CVDash::GUI::remove_import {tag} {
    ::CVDash::Core::remove_import $tag
    series_changed
    status "Removed the imported series $tag."
}

#---------------------------------------------------------------------------
# Export
#---------------------------------------------------------------------------

proc ::CVDash::GUI::export_dialog {} {
    variable S; variable w
    if {![llength [::CVDash::Core::colvars]]} { _error "Nothing to export: define colvars first."; return }
    set d $w.export
    if {[winfo exists $d]} { raise $d; return }
    if {$S(out_dir) eq ""} { set S(out_dir) [pwd] }
    if {$S(out_prefix) eq ""} { set S(out_prefix) [_default_prefix] }
    toplevel $d
    wm title $d "Export results"
    wm transient $d $w
    set f [ttk::frame $d.f -padding 12]
    pack $f -fill both -expand 1
    set O [_section $f.out "Where" -padding {8 6}]
    pack ${O}_sec -side top -fill x
    set df [ttk::frame $O.df]
    ttk::entry $df.e -textvariable ::CVDash::GUI::S(out_dir) -width 34
    ttk::button $df.b -text "Browse…" -command [list apply {{d} {
        set x [tk_chooseDirectory -parent $d -initialdir $::CVDash::GUI::S(out_dir)]
        if {$x ne ""} { set ::CVDash::GUI::S(out_dir) $x }
    }} $d]
    pack $df.e -side left -fill x -expand 1
    pack $df.b -side left -padx {4 0}
    _row $O 0 "Folder" $df
    ttk::entry $O.p -textvariable ::CVDash::GUI::S(out_prefix) -width 20
    _row $O 1 "File prefix" $O.p
    grid columnconfigure $O 1 -weight 1
    set I [_section $f.items "Files" -padding {8 6}]
    pack ${I}_sec -side top -fill x -pady {10 0}
    set r 0
    foreach {k lab} $::CVDash::Export::item_names {
        ttk::checkbutton $I.c$r -text $lab -variable ::CVDash::GUI::S(exp_$k)
        if {$k in {series stats hist} && ![::CVDash::Core::has_data]} { $I.c$r state disabled; set ::CVDash::GUI::S(exp_$k) 0 }
        grid $I.c$r -row $r -column 0 -sticky w -pady 1
        incr r
    }
    set b [ttk::frame $f.b]
    pack $b -side top -fill x -pady {12 0}
    ttk::button $b.ok -text "Export" -command ::CVDash::GUI::_export_run
    ttk::button $b.cancel -text "Close" -command [list destroy $d]
    pack $b.cancel $b.ok -side right -padx {6 0}
    ::CVDash::Theme::style_tree $d
}

proc ::CVDash::GUI::_export_run {} {
    variable S; variable w
    set d $w.export
    set items {}
    foreach it $::CVDash::Export::items { if {$S(exp_$it)} { lappend items $it } }
    if {[llength $items] == 0} { _error "Tick at least one kind of file." $d; return }
    if {[string trim $S(out_dir)] eq ""} { _error "Choose a folder." $d; return }
    if {[busy]} { _error "[_busy_what]: wait for it, or cancel it." $d; return }
    if {[catch {::CVDash::Export::start [::CVDash::Export::plan $S(out_dir) $S(out_prefix) $items]} j]} {
        _error "The results were not exported:\n$j" $d
        return
    }
    destroy $d
    _export_begin $j $S(out_dir)
}

# Export in the background, 50 ms at a time (see Export::advance), with
# the progress bar and Cancel of the series.
proc ::CVDash::GUI::_export_begin {j where} {
    variable S; variable export_job; variable export_token
    set export_job $j
    set tok [incr export_token]
    _busy 1 "The results are being exported"
    set S(progress) 0
    status "Exporting to $where…"
    after 1 [list ::CVDash::GUI::_export_step $tok $where]
}

proc ::CVDash::GUI::_export_step {tok where} {
    variable S; variable export_job; variable export_token
    if {$tok != $export_token || $export_job eq ""} return
    if {[catch {::CVDash::Export::advance $export_job 50} j]} {
        set files [_export_stop]
        status "The results were not exported[expr {[llength $files] ? " (written before the error: [_file_list $files])" : ""}]."
        _error "The results were not exported:\n$j"
        return
    }
    set export_job $j
    if {![::CVDash::Export::done $j]} {
        set what [dict get {config "the configuration" series "the series" stats "the statistics"
                            hist "the histograms" traj "the colvars.traj" meta "the metadata"} [::CVDash::Export::current $j]]
        _progress [::CVDash::Export::fraction $j] "Exporting $what"
        after 1 [list ::CVDash::GUI::_export_step $tok $where]
        return
    }
    set files [_export_stop]
    status "[llength $files] [expr {[llength $files] == 1 ? "file" : "files"}] written to $where ([_file_list $files])."
}

# Stop the export (done, failed or cancelled); returns the files written.
proc ::CVDash::GUI::_export_stop {} {
    variable S; variable export_job; variable export_token
    if {$export_job eq ""} { return {} }
    set files [::CVDash::Export::abort $export_job]
    set export_job {}
    incr export_token
    _busy 0
    set S(progress) 0
    return $files
}

proc ::CVDash::GUI::_file_list {files} {
    return "[join [lmap f [lrange $files 0 3] {file tail $f}] {, }][expr {[llength $files] > 4 ? ", …" : ""}]"
}

proc ::CVDash::GUI::quick_export {what} {
    variable w
    if {$what ne "traj" && ![::CVDash::Core::has_data]} { _error "Compute the series first."; return }
    lassign [dict get {series {"Series" _series.csv .csv CSV} stats {"Statistics" _stats.csv .csv CSV}
                       traj {"colvars.traj" .colvars.traj .traj "Colvars trajectory"}} $what] title suffix ext type
    set f [tk_getSaveFile -parent $w -title $title -initialdir [_initial_dir] \
        -initialfile "[_default_prefix]$suffix" -defaultextension $ext -filetypes [list [list $type [list $ext]]]]
    if {$f eq ""} return
    if {[busy]} { _error "[_busy_what]: wait for it, or cancel it."; return }
    if {[catch {::CVDash::Export::start [list $what $f]} j]} { _error $j; return }
    _export_begin $j [file dirname $f]
}

#---------------------------------------------------------------------------
# Figures
#---------------------------------------------------------------------------

proc ::CVDash::GUI::figure_dialog {} {
    variable S; variable w; variable tabs
    if {![::CVDash::Core::has_data]} { _error "Nothing to draw: compute the series first."; return }
    set d $w.figures
    if {[winfo exists $d]} { raise $d; return }
    if {$S(out_dir) eq ""} { set S(out_dir) [pwd] }
    if {$S(out_prefix) eq ""} { set S(out_prefix) [_default_prefix] }
    toplevel $d
    wm title $d "Create figures"
    wm transient $d $w
    set f [ttk::frame $d.f -padding 12]
    pack $f -fill both -expand 1
    set P [_section $f.plots "Plots" -padding {8 6}]
    pack ${P}_sec -side top -fill x
    set r 0
    foreach {k t} $tabs {
        ttk::checkbutton $P.c$k -text $t -variable ::CVDash::GUI::S(fig_$k)
        set img [::CVDash::Icons::get tab_$k 16]
        if {$img ne ""} { $P.c$k configure -image $img -compound left }
        grid $P.c$k -row [expr {$r / 2}] -column [expr {$r % 2}] -sticky w -padx {0 12} -pady 1
        incr r
    }
    ttk::checkbutton $P.c3d -text "3D view" -variable ::CVDash::GUI::S(fig_3d)
    grid $P.c3d -row [expr {($r + 1) / 2}] -column 0 -sticky w -pady 1
    set F [_section $f.fmt "Format" -padding {8 6}]
    pack ${F}_sec -side top -fill x -pady {10 0}
    set ff [ttk::frame $F.ff]
    foreach x {pdf png tiff eps} { ttk::checkbutton $ff.$x -text [string toupper $x] -variable ::CVDash::GUI::S(fig_$x); pack $ff.$x -side left -padx {0 8} }
    _row $F 0 "Files" $ff
    set sf [ttk::frame $F.sf]
    ttk::entry $sf.w -textvariable ::CVDash::GUI::S(fig_width) -width 5
    ttk::label $sf.x -text "×"
    ttk::entry $sf.h -textvariable ::CVDash::GUI::S(fig_height) -width 5
    ttk::label $sf.u -text "pt at"
    ttk::entry $sf.d -textvariable ::CVDash::GUI::S(fig_dpi) -width 5
    ttk::label $sf.u2 -text "dpi,  text ×"
    ttk::entry $sf.s -textvariable ::CVDash::GUI::S(fig_scale) -width 4
    pack $sf.w $sf.x $sf.h $sf.u $sf.d $sf.u2 $sf.s -side left -padx {0 3}
    _row $F 1 "Size" $sf "Width and height in points (1/72 inch), the resolution of PNG and TIFF,\nand the text size (1: 10–12 pt text)"
    ttk::checkbutton $F.let -text "Panel letters (A, B, …)" -variable ::CVDash::GUI::S(fig_letters)
    grid $F.let -row 2 -column 0 -columnspan 2 -sticky w
    ttk::checkbutton $F.cur -text "Current-frame markers" -variable ::CVDash::GUI::S(fig_cursor)
    grid $F.cur -row 3 -column 0 -columnspan 2 -sticky w
    set shf [ttk::frame $F.sh]
    ttk::checkbutton $shf.c -text "Also one sheet of every panel (PNG), columns" -variable ::CVDash::GUI::S(fig_sheet)
    ttk::spinbox $shf.n -from 1 -to 8 -width 3 -textvariable ::CVDash::GUI::S(fig_cols)
    pack $shf.c $shf.n -side left -padx {0 4}
    grid $shf -row 4 -column 0 -columnspan 2 -sticky w
    set rr [::CVDash::Figures::renderers]
    if {$S(fig_renderer) ni $rr} { set S(fig_renderer) [lindex $rr end] }
    ttk::combobox $F.r -state readonly -values $rr -textvariable ::CVDash::GUI::S(fig_renderer) -width 18
    _row $F 5 "3D renderer" $F.r "snapshot: the VMD window as it is; the internal Tachyon renderers draw at its size;\nTachyon (the external program) at the figure's resolution"
    grid columnconfigure $F 1 -weight 1
    set O [_section $f.out "Where" -padding {8 6}]
    pack ${O}_sec -side top -fill x -pady {10 0}
    ttk::entry $O.d -textvariable ::CVDash::GUI::S(out_dir) -width 34
    _row $O 0 "Folder" $O.d
    ttk::entry $O.p -textvariable ::CVDash::GUI::S(out_prefix) -width 20
    _row $O 1 "File prefix" $O.p
    grid columnconfigure $O 1 -weight 1
    set gsl [expr {[::CVDash::Figures::ghostscript] eq "" ? "Ghostscript was not found: only EPS can be written." : "Ghostscript: [::CVDash::Figures::ghostscript]"}]
    ttk::label $f.gs -text $gsl -style CvdMuted.TLabel
    pack $f.gs -side top -fill x -pady {6 0}
    set b [ttk::frame $f.b]
    pack $b -side top -fill x -pady {12 0}
    ttk::button $b.ok -text "Create" -command ::CVDash::GUI::_figure_run
    ttk::button $b.cancel -text "Close" -command [list destroy $d]
    pack $b.cancel $b.ok -side right -padx {6 0}
    ::CVDash::Theme::style_tree $d
}

proc ::CVDash::GUI::_figure_run {} {
    variable S; variable w; variable tabs
    set d $w.figures
    set plots {}
    foreach {k t} $tabs { if {$S(fig_$k)} { lappend plots $k } }
    set fmts {}
    foreach x {pdf png tiff eps} { if {$S(fig_$x)} { lappend fmts $x } }
    if {[llength $plots] == 0 && !$S(fig_3d)} { _error "Tick at least one plot." $d; return }
    if {[llength $fmts] == 0 && !$S(fig_sheet)} { _error "Tick at least one format, or the sheet." $d; return }
    $w configure -cursor watch
    update idletasks
    set failed [catch {::CVDash::Figures::create [dict create dir $S(out_dir) plots $plots formats $fmts \
        width [string trim $S(fig_width)] height [string trim $S(fig_height)] dpi [string trim $S(fig_dpi)] \
        scale [string trim $S(fig_scale)] letters $S(fig_letters) cursor $S(fig_cursor) sheet $S(fig_sheet) \
        cols [string trim $S(fig_cols)] three_d $S(fig_3d) renderer $S(fig_renderer) prefix $S(out_prefix)]} r]
    $w configure -cursor ""
    redraw
    if {$failed} { _error "The figures were not made:\n$r" $d; return }
    lassign $r files warnings
    destroy $d
    status "[llength $files] figure files written to $S(out_dir).[expr {[llength $warnings] ? "  Warning: [join $warnings {; }]" : ""}]"
}

proc ::CVDash::GUI::save_current_plot {} {
    variable S; variable w
    if {![::CVDash::Core::has_data]} { _error "Compute the series first."; return }
    set key [_current_tab]
    set f [tk_getSaveFile -parent $w -title "Save the plot" -initialdir [_initial_dir] \
        -initialfile "[_default_prefix]_$key.pdf" -filetypes {{"PDF" {.pdf}} {"PNG" {.png}} {"EPS" {.eps}}}]
    if {$f eq ""} return
    set ext [string tolower [string trimleft [file extension $f] .]]
    if {$ext ni {pdf png eps}} { set ext pdf; append f .pdf }
    set c $w.pw.right.nb.$key.c
    set W [expr {max(300, [winfo width $c])}]; set H [expr {max(200, [winfo height $c])}]
    if {[catch {::CVDash::Figures::export_plot $key [file rootname $f] [list $ext] $W $H 1.0 $S(fig_dpi)} err]} {
        _error "The plot was not saved:\n$err"
    } else {
        status "Plot saved: $f."
    }
    redraw
}

proc ::CVDash::GUI::render_view_dialog {} {
    variable S; variable w
    set f [tk_getSaveFile -parent $w -title "Render the 3D view" -initialdir [_initial_dir] \
        -initialfile "[_default_prefix]_3d.png" -defaultextension .png -filetypes {{"PNG" {.png}}}]
    if {$f eq ""} return
    set r [lindex [::CVDash::Figures::renderers] end]
    if {$S(fig_renderer) in [::CVDash::Figures::renderers]} { set r $S(fig_renderer) }
    if {[catch {::CVDash::Figures::render_3d [file rootname $f] $r 1} out]} {
        _error "The 3D view was not rendered:\n$out"
    } else {
        status "3D view rendered ($r): $out."
    }
}

#---------------------------------------------------------------------------
# Movies
#---------------------------------------------------------------------------

proc ::CVDash::GUI::_movie_vars {} {
    variable tabs
    concat {mov_first mov_last mov_step mov_fps mov_width mov_height mov_fit mov_shape mov_caption mov_3d mov_renderer} \
        [lmap k [dict keys $tabs] {expr {"mov_$k"}}]
}

# The ffmpeg program, asked for only when it was not found; kept in the preferences.
proc ::CVDash::GUI::_choose_ffmpeg {d note} {
    variable S
    set f [tk_getOpenFile -parent $d -title "The ffmpeg program"]
    if {$f eq ""} return
    if {[catch {::CVDash::Movie::ffmpeg_version $f} err]} { _error "ffmpeg: $err" $d; return }
    set S(ffmpeg_path) $f
    save_prefs
    destroy $note
}

proc ::CVDash::GUI::movie_dialog {} {
    variable w; variable S; variable tabs
    if {![::CVDash::Core::has_data]} { _error "Nothing to show: compute the series first."; return }
    set d $w.movie
    if {[winfo exists $d]} { wm deiconify $d; raise $d; _movie_info; return }
    set renderers [::CVDash::Figures::renderers]
    if {$S(mov_renderer) ni $renderers} {
        set S(mov_renderer) [expr {"snapshot" in $renderers ? "snapshot" : [lindex $renderers end]}]
    }
    if {$S(mov_file) eq ""} {
        set S(mov_file) [file join [_initial_dir] "[_default_prefix]_movie[expr {$S(mov_format) eq "png" ? "_frames" : ".$S(mov_format)"}]"]
    }
    toplevel $d
    wm title $d "Export movie"
    wm transient $d $w
    set f [ttk::frame $d.f -padding 12]
    pack $f -fill both -expand 1
    set V ::CVDash::GUI::S

    set p [_section $f.plots "Panels" -padding {8 6}]
    pack ${p}_sec -side top -fill x
    set i 0
    foreach {key title} $tabs {
        set img [::CVDash::Icons::get tab_$key 16]
        ttk::checkbutton $p.$key -text $title -variable ${V}(mov_$key)
        if {$img ne ""} { $p.$key configure -image $img -compound left }
        grid $p.$key -row [expr {$i / 3}] -column [expr {$i % 3}] -sticky w -padx {0 10} -pady 1
        incr i
    }
    set r3 [expr {($i + 2) / 3}]
    set img [::CVDash::Icons::get render 16]
    ttk::checkbutton $p.v3d -text "3D view" -variable ${V}(mov_3d)
    if {$img ne ""} { $p.v3d configure -image $img -compound left }
    grid $p.v3d -row $r3 -column 0 -sticky w -pady {4 0}
    ttk::frame $p.r3d
    ttk::label $p.r3d.l -text "renderer" -style CvdMuted.TLabel
    ttk::combobox $p.r3d.c -textvariable ${V}(mov_renderer) -values $renderers -state readonly -width 20
    ttk::checkbutton $p.r3d.white -text "white background" -variable ${V}(mov_white)
    pack $p.r3d.l $p.r3d.c $p.r3d.white -side left -padx {0 6}
    grid $p.r3d -row $r3 -column 1 -columnspan 2 -sticky w -pady {4 0}
    ttk::button $p.cur -text "Current plot only" -command {
        foreach k [dict keys $::CVDash::GUI::tabs] { set ::CVDash::GUI::S(mov_$k) [expr {$k eq [::CVDash::GUI::_current_tab]}] }
    }
    grid $p.cur -row [expr {$r3 + 1}] -column 0 -columnspan 2 -sticky w -pady {4 0}

    set r [_section $f.frames "Frames" -padding {8 6}]
    pack ${r}_sec -side top -fill x -pady {8 0}
    ttk::label $r.lf -text "From frame"
    ttk::entry $r.first -width 7 -textvariable ${V}(mov_first)
    ttk::label $r.lt -text "to"
    ttk::entry $r.last -width 7 -textvariable ${V}(mov_last)
    ttk::label $r.ls -text "every"
    ttk::spinbox $r.step -from 1 -to 1000 -width 4 -textvariable ${V}(mov_step)
    ttk::label $r.lu -text "analysed frame(s),"
    ttk::combobox $r.fps -textvariable ${V}(mov_fps) -values {1 2 5 10 15 24 25 30 50 60} -width 4
    ttk::label $r.lfps -text "per second"
    grid $r.lf $r.first $r.lt $r.last $r.ls $r.step $r.lu $r.fps $r.lfps -sticky w -padx {0 4} -pady 2
    ::CVDash::Tip::add $r.first "VMD frame numbers; empty = from the first / to the last analysed frame"
    ttk::label $r.info -style CvdMuted.TLabel -wraplength 520 -justify left
    grid $r.info -row 1 -column 0 -columnspan 9 -sticky w -pady {4 0}

    set o [_section $f.out "Output" -padding {8 6}]
    pack ${o}_sec -side top -fill x -pady {8 0}
    set names {}
    foreach {k v} $::CVDash::Movie::sizes { lappend names $k [lindex $v 2] }
    lappend names custom Custom
    ttk::label $o.lsz -text "Size"
    _combo $o.size ${V}(mov_size) $names ::CVDash::GUI::_movie_size
    ttk::spinbox $o.w -from 320 -to 3840 -increment 2 -width 6 -textvariable ${V}(mov_width)
    ttk::label $o.x -text "×"
    ttk::spinbox $o.h -from 240 -to 2160 -increment 2 -width 6 -textvariable ${V}(mov_height)
    ttk::label $o.px -text "pixels"
    grid $o.lsz $o.size $o.w $o.x $o.h $o.px -sticky w -padx {0 4} -pady 2
    ttk::label $o.lfm -text "Format"
    _combo $o.fmt ${V}(mov_format) {mp4 "MP4 (H.264)" webm "WebM (VP9, open)" png "PNG frames (a folder)"} \
        ::CVDash::GUI::_movie_format
    ttk::checkbutton $o.cap -text "Caption: the frame and its time" -variable ${V}(mov_caption)
    grid $o.lfm $o.fmt -sticky w -padx {0 4} -pady 2
    grid $o.cap -row 1 -column 2 -columnspan 4 -sticky w
    ttk::label $o.lfile -text "File"
    ttk::entry $o.file -textvariable ${V}(mov_file) -width 44
    ttk::button $o.browse -text "Choose…" -command [list ::CVDash::GUI::_movie_browse $d]
    grid $o.lfile -row 2 -column 0 -sticky w -pady 2
    grid $o.file -row 2 -column 1 -columnspan 4 -sticky ew -padx {0 4} -pady 2
    grid $o.browse -row 2 -column 5 -sticky w
    ttk::checkbutton $o.shape -text "Plots keep their shape in the window" -variable ${V}(mov_shape)
    grid $o.shape -row 3 -column 1 -columnspan 5 -sticky w -pady 2
    ttk::checkbutton $o.fit -text "Fit the movie to its panels (the size is the largest)" -variable ${V}(mov_fit)
    grid $o.fit -row 4 -column 1 -columnspan 5 -sticky w -pady 2
    ttk::label $o.fsz -style CvdMuted.TLabel
    grid $o.fsz -row 5 -column 1 -columnspan 5 -sticky w
    if {[::CVDash::Movie::ffmpeg] eq ""} {
        ttk::frame $o.noff
        ttk::label $o.noff.l -style CvdMuted.TLabel -wraplength 420 -justify left -text \
            "ffmpeg was not found. Movies need it: install it (ffmpeg.org), or choose the program if it is installed."
        ttk::button $o.noff.b -text "Choose ffmpeg…" -command [list ::CVDash::GUI::_choose_ffmpeg $d $o.noff]
        pack $o.noff.l -side left
        pack $o.noff.b -side left -padx {8 0}
        grid $o.noff -row 6 -column 0 -columnspan 6 -sticky w -pady {4 0}
    }
    ttk::label $f.res -style CvdMuted.TLabel -wraplength 540 -justify left
    pack $f.res -side top -fill x -pady {8 0}
    set b [ttk::frame $f.b]
    pack $b -side top -fill x -pady {10 0}
    ttk::button $b.open -text "Show folder" -command {
        ::CVDash::GUI::_open_folder [expr {[file isdirectory $::CVDash::GUI::S(mov_file)] ?
            $::CVDash::GUI::S(mov_file) : [file dirname $::CVDash::GUI::S(mov_file)]}]
    }
    ttk::button $b.close -text "Close" -command [list destroy $d]
    ttk::button $b.stop -text "Stop" -state disabled -command ::CVDash::GUI::cancel
    ttk::button $b.go -text "Create" -default active -command ::CVDash::GUI::_movie_run
    pack $b.open -side left
    pack $b.close $b.stop $b.go -side right -padx {6 0}
    foreach v [_movie_vars] { trace add variable ${V}($v) write ::CVDash::GUI::_movie_trace }
    bind $f <Destroy> ::CVDash::GUI::_movie_untrace
    bind $d <Escape> [list destroy $d]
    ::CVDash::Theme::style_tree $d
    _movie_size
    _movie_info
}
proc ::CVDash::GUI::_movie_trace {args} { after cancel ::CVDash::GUI::_movie_info; after idle ::CVDash::GUI::_movie_info }
proc ::CVDash::GUI::_movie_untrace {} {
    foreach v [_movie_vars] { catch {trace remove variable ::CVDash::GUI::S($v) write ::CVDash::GUI::_movie_trace} }
}
proc ::CVDash::GUI::_movie_size {} {
    variable S
    if {[dict exists $::CVDash::Movie::sizes $S(mov_size)]} {
        lassign [dict get $::CVDash::Movie::sizes $S(mov_size)] S(mov_width) S(mov_height)
    }
}
proc ::CVDash::GUI::_movie_format {} {
    variable S
    set f $S(mov_file)
    set root [expr {[string tolower [file extension $f]] in {.webm .mp4 .gif} ? [file rootname $f] : $f}]
    regsub {_frames$} $root "" root
    switch -- $S(mov_format) {
        webm { set S(mov_file) $root.webm }
        mp4  { set S(mov_file) $root.mp4 }
        png  { set S(mov_file) ${root}_frames }
    }
}
proc ::CVDash::GUI::_movie_browse {parent} {
    variable S
    set dir [file dirname $S(mov_file)]
    if {![file isdirectory $dir]} { set dir [_initial_dir] }
    if {$S(mov_format) eq "png"} {
        set f [tk_chooseDirectory -parent $parent -initialdir $dir -title "Folder for the PNG frames"]
    } else {
        set ext .$S(mov_format)
        set f [tk_getSaveFile -parent $parent -initialdir $dir -initialfile [file tail $S(mov_file)] \
            -defaultextension $ext -filetypes [list [list [string toupper $S(mov_format)] $ext]] -title "Save the movie"]
    }
    if {$f ne ""} { set S(mov_file) $f }
}
proc ::CVDash::GUI::_open_folder {dir} {
    if {![file isdirectory $dir]} return
    switch -- $::tcl_platform(os) {
        Darwin  { catch {exec open $dir &} }
        "Windows NT" { catch {exec explorer [file nativename $dir] &} }
        default { catch {exec xdg-open $dir &} }
    }
}

proc ::CVDash::GUI::_movie_opts {} {
    variable S; variable tabs
    set plots {}
    foreach {key title} $tabs { if {$S(mov_$key)} { lappend plots $key } }
    set first [string trim $S(mov_first)]; set last [string trim $S(mov_last)]
    dict create file [string trim $S(mov_file)] plots $plots three_d $S(mov_3d) renderer $S(mov_renderer) \
        white $S(mov_white) first [expr {$first eq "" ? 0 : $first}] last [expr {$last eq "" ? -1 : $last}] \
        step [string trim $S(mov_step)] fps [string trim $S(mov_fps)] width [string trim $S(mov_width)] \
        height [string trim $S(mov_height)] format $S(mov_format) caption $S(mov_caption) cursor $S(plot_cursor) \
        shape [expr {$S(mov_shape) ? "screen" : "fill"}] fit $S(mov_fit)
}

proc ::CVDash::GUI::_movie_info {} {
    variable w; variable S
    set d $w.movie
    if {![winfo exists $d.f.frames.info]} return
    set o [_movie_opts]
    set txt "No series."
    if {[::CVDash::Core::has_data]} {
        set ok 1
        foreach k {first last} { if {![string is integer -strict [dict get $o $k]]} { set ok 0 } }
        foreach k {step fps} { set v [dict get $o $k]; if {![string is integer -strict $v] || $v < 1} { set ok 0 } }
        if {$ok} {
            set n [llength [::CVDash::Movie::samples [dict get $o first] [dict get $o last] [dict get $o step]]]
            set secs [expr {double($n) / [dict get $o fps]}]
            set est [::CVDash::Movie::estimate $n [dict get $o plots] [dict get $o three_d] [dict get $o renderer] [dict get $o cursor]]
            set txt [format "%d movie frames, %.1f s at %d per second; making it takes about %s." \
                $n $secs [dict get $o fps] [expr {$est < 90 ? "[expr {int(ceil($est))}] s" : "[expr {int(ceil($est / 60.0))}] min"}]]
        } else {
            set txt "Frames: whole numbers (empty = all); step and rate at least 1."
        }
    }
    $d.f.frames.info configure -text $txt
    if {[winfo exists $d.f.out.fsz]} {
        if {[catch {
            lassign [::CVDash::Movie::plan [llength [dict get $o plots]] [dict get $o three_d] [dict get $o caption] \
                [dict get $o width] [dict get $o height] [dict get $o shape] [dict get $o fit]] fw fh
            set t "The movie: $fw × $fh pixels"
            if {[dict get $o fit] && ($fw != [dict get $o width] || $fh != [dict get $o height])} { append t " (fitted to its panels)" }
        }]} { set t "" }
        $d.f.out.fsz configure -text $t
    }
}

proc ::CVDash::GUI::_movie_run {} {
    variable w; variable S
    set d $w.movie
    if {[busy]} { _error "[_busy_what]: wait for it, or cancel it." $d; return }
    set o [_movie_opts]
    $d.f.b.go state disabled
    $d.f.b.stop state !disabled
    $d.f.res configure -text ""
    _busy 1 "A movie is being made"
    set t0 [clock milliseconds]
    set failed [catch {::CVDash::Movie::make $o ::CVDash::GUI::_progress} r]
    _busy 0
    set S(progress) 0
    redraw
    if {[winfo exists $d]} {
        $d.f.b.go state !disabled
        $d.f.b.stop state disabled
    }
    if {$failed} {
        status "Movie not made."
        if {![string match "*cancelled*" $r]} { _error "The movie was not made:\n$r" $d }
        return
    }
    lassign $r file warnings
    set secs [expr {([clock milliseconds] - $t0) / 1000.0}]
    set txt [format "Written: %s (%.0f s to make" $file $secs]
    if {[file isfile $file]} {
        set sz [file size $file]
        append txt [expr {$sz < 1048576 ? [format ", %.0f kB)" [expr {$sz / 1024.0}]] : [format ", %.1f MB)" [expr {$sz / 1048576.0}]]}]
    } else {
        append txt ", [llength [glob -nocomplain -directory $file *.png]] PNG files)"
    }
    foreach m $warnings { append txt "\nwarning: $m" }
    if {[winfo exists $d]} { $d.f.res configure -text $txt }
    status "Movie written: [file tail $file]."
}
