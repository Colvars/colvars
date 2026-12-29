#
# Colvars Dashboard - main window
#
# A menubar and a toolbar on top; on the left, the table of the colvars,
# always visible, with what creates, edits and shows them in 3D, then the
# biases, folded until asked for; on the right, the plots, and a panel
# with the frames computed and the settings of the current plot. The series are
# computed in the background, a few frames at a time: the window and VMD
# stay usable, and Cancel keeps the previous series.
#

namespace eval ::CVDash::GUI {
    variable w .cvdash
    variable S
    array set S {
        molid -1 molname "" first 0 last -1 step 1 dt 0 auto_compute 1 track_frame 1 series_values 1 vmd_keys 0
        busy 0 status "Ready." readout "" progress 0 pct "" tab timeline
        summary "" series_summary "" totals "" version "" units real context ""
        x_axis frame tl_mode auto tl_avg 0 tl_restraints 1 tl_unwrap 0
        dist_show density dist_bins auto dist_T 300 dist_cum 0 dist_mean 1 dist_restraints 1
        pair_show points pair_cmap viridis pair_bins 40 pair_T 300 pair_fecap "" pair_path 0 pair_swap 0 pair_restraints 1
        en_total 1 fo_show colvars
        corr_show matrix corr_cmap bluered corr_values 1 corr_maxlag ""
        win_from "" win_to ""
        plot_grid 1 plot_legend 1 plot_cursor 1 plot_lw 1.4 plot_ps 1.6 pal_series vmd
        ui_font 12 ui_window compact ui_theme auto show_left 1 show_biases 0 show_stats 0 show_opts 0 show_toolbar 1
        session_file "" out_dir "" out_prefix "" config_dir "" traj_dir ""
        fig_3d 0 fig_renderer snapshot fig_white 1 fig_width 900 fig_height 560 fig_dpi 300
        fig_pdf 1 fig_png 1 fig_eps 0 fig_tiff 0 fig_letters 0 fig_cursor 1 fig_sheet 0 fig_cols 2 fig_scale 1.0
        mov_file "" mov_format mp4 mov_size hd mov_width 1280 mov_height 720 mov_fps 15 mov_first "" mov_last ""
        mov_step 1 mov_3d 0 mov_renderer snapshot mov_white 1 mov_caption 1 mov_shape 1 mov_fit 1 ffmpeg_path ""
    }
    variable tabs {timeline "Time series" dist "Distribution" pair "2D" corr "Correlation"
                   energy "Bias energy" forces "Forces"}
    foreach {it t} $tabs {
        set S(fig_$it) 1
        set S(mov_$it) [expr {$it eq "timeline"}]
    }
    foreach it $::CVDash::Export::items { set S(exp_$it) 1 }
    variable cvtree ""
    variable btree ""
    variable molcombo ""
    variable redraw_after ""
    variable redraw_idle ""
    variable refresh_after ""
    variable last_refresh 0
    variable refresh_interval 120  ;# ms between refreshes while VMD plays the trajectory
    variable last_progress 0
    variable compute_after ""
    variable sel_after ""
    variable stats_after ""    ;# the rest of the colvar table's statistics
    variable tau_after ""      ;# the autocorrelation time for the status line
    variable last_sel ""       ;# the selection that the plots and the 3D view show
    variable live ""           ;# {molid frame} whose values F5 recomputed
    variable job_token 0
    variable export_job {}           ;# the export running (Export::start), or {}
    variable export_token 0
    variable busy_what ""
    variable press {}
    variable last_action {}
    variable mod [expr {[tk windowingsystem] eq "aqua" ? "Command" : "Control"}]
    variable modlabel [expr {[tk windowingsystem] eq "aqua" ? "Cmd" : "Ctrl"}]
    variable window_sizes {compact {940 600} medium {1120 716} large {1320 860}}
    variable window_names {compact "Compact (940 × 600)" medium "Medium (1120 × 716)" large "Large (1320 × 860)"}
    variable units_names {real "real (Å, kcal/mol)" gromacs "gromacs (nm, kJ/mol)" metal "metal (Å, eV)" electron "electron (bohr, hartree)"}
    variable manual "https://colvars.github.io/colvars-refman-vmd/colvars-refman-vmd.html"
}

#---------------------------------------------------------------------------
# Public helpers used by the plots and dialogs
#---------------------------------------------------------------------------

proc ::CVDash::GUI::status {msg} {
    variable S
    set S(status) [string map {\n " "} $msg]
}
proc ::CVDash::GUI::busy {} { variable S; return $S(busy) }
proc ::CVDash::GUI::_busy_what {} { variable busy_what; return $busy_what }

proc ::CVDash::GUI::goto_frame {f} {
    set m $::CVDash::Core::molid
    if {![::CVDash::Core::_mol_exists $m]} return
    animate goto $f
}

proc ::CVDash::GUI::show_tab {key} {
    variable w; variable S
    if {![winfo exists $w.pw.right.nb.$key]} return
    $w.pw.right.nb select $w.pw.right.nb.$key
    set S(tab) $key
}

proc ::CVDash::GUI::_error {msg {parent ""}} {
    variable w
    if {$parent eq "" || ![winfo exists $parent]} { set parent $w }
    tk_messageBox -parent $parent -icon error -title "Colvars Dashboard" -message $msg
}

#---------------------------------------------------------------------------
# Window construction
#---------------------------------------------------------------------------

proc ::CVDash::GUI::show {} {
    variable w; variable S
    if {[winfo exists $w]} {
        wm deiconify $w
        raise $w
        _install_traces
        config_changed 0
        after idle ::CVDash::GUI::redraw
        return $w
    }
    set prefs [::CVDash::Prefs::load]
    foreach {k v} $prefs { set S($k) $v }
    set ::CVDash::Fonts::size $S(ui_font)
    ::CVDash::Plot::init_fonts
    ::CVDash::Cmap::refresh_vmd
    toplevel $w
    wm title $w "Colvars Dashboard"
    wm protocol $w WM_DELETE_WINDOW ::CVDash::GUI::close
    bind $w <Destroy> [list ::CVDash::GUI::_on_destroy %W]

    _build_menu
    _build_toolbar
    _bind_keys
    if {[tk windowingsystem] ne "aqua"} {
        set i32 [::CVDash::Icons::get app 32]; set i16 [::CVDash::Icons::get app 16]
        if {$i32 ne "" && $i16 ne ""} { catch {wm iconphoto $w $i32 $i16} }
    }
    ttk::frame $w.sb -padding {8 0}
    ttk::label $w.sb.l -textvariable ::CVDash::GUI::S(status) -style CvdMuted.TLabel
    ttk::label $w.sb.r -textvariable ::CVDash::GUI::S(context) -style CvdMuted.TLabel
    ::CVDash::Tip::add $w.sb.r "VMD's frame, and the units of the configuration (Edit ▸ Settings)"
    pack $w.sb.r -side right -fill y -padx {12 0}
    pack $w.sb.l -side left -fill y
    pack propagate $w.sb 0
    pack $w.sb -side bottom -fill x
    ttk::panedwindow $w.pw -orient horizontal
    pack $w.pw -side top -fill both -expand 1 -padx 6 -pady {2 2}
    _build_left
    _build_right
    _build_opts
    bind $w.pw <ButtonRelease-1> {after idle ::CVDash::GUI::_clamp_sash}
    ::CVDash::Theme::apply $S(ui_theme)
    bind $w <<ThemeChanged>> {+::CVDash::Theme::_rethemed}
    _tab_labels
    _show_hint $S(tab)

    # the module: the one there is, or one on the top molecule
    catch {::CVDash::Core::sync}
    if {$::CVDash::Core::molid < 0 && [::CVDash::Core::_mol_exists [molinfo top]]} {
        catch {::CVDash::Core::attach [molinfo top]}
    }
    set S(version) [::CVDash::Core::version]
    refresh_molecules
    _install_traces
    _vmd_keys
    ::CVDash::LLM::llm_init
    config_changed 0
    series_changed
    set g $::CVDash::Session::pending_gui
    set ::CVDash::Session::pending_gui {}
    if {[dict size $g] && [catch {apply_session_state $g} err]} {
        status "The session's window settings could not be applied: $err"
    }
    apply_appearance 1
    after idle ::CVDash::GUI::redraw
    _pbc_check
    # a configuration made before the window was opened: its series
    if {$S(auto_compute) && [llength [::CVDash::Core::colvars]] && (![::CVDash::Core::has_data] || [::CVDash::Core::stale])} {
        compute_later
    }
    return $w
}

# NAMD writes a box of 1 × 1 × 1 for a system without periodic boundaries:
# offer to set it to 0, so that distances are not wrapped.
proc ::CVDash::GUI::_pbc_check {} {
    variable w
    set m $::CVDash::Core::molid
    if {![::CVDash::Core::_mol_exists $m] || [molinfo $m get numframes] < 1} return
    if {[catch {molinfo $m get {a b c}} abc] || [vecdist $abc {1 1 1}] > 1e-10} return
    set a [tk_messageBox -parent $w -icon warning -type yesno -title "Colvars Dashboard" \
        -message "The periodic box of molecule $m is 1 × 1 × 1, as NAMD writes for a system without periodic boundaries." \
        -detail "Set it to 0 (no periodic boundaries) in every frame, so that distances are not wrapped? (pbc set {0 0 0} -all)"]
    if {$a eq "yes"} {
        if {[catch {package require pbctools; pbc set {0 0 0} -all -molid $m} err]} { _error $err; return }
        compute_later
    }
}

proc ::CVDash::GUI::_fit_screen {W H} {
    variable w
    set sw [winfo screenwidth $w]; set sh [winfo screenheight $w]
    list [expr {min($W, max(400, $sw - 40))}] [expr {min($H, max(300, $sh - 100))}]
}
proc ::CVDash::GUI::_minsize {rw rh} {
    variable w
    lassign [_fit_screen $rw $rh] rw rh
    wm minsize $w $rw $rh
    list $rw $rh
}

# Window size and text size (Settings). The window is never smaller than
# its widgets need, so that nothing is cut off.
proc ::CVDash::GUI::apply_appearance {{first 0}} {
    variable w; variable S; variable window_sizes
    ::CVDash::Fonts::apply $S(ui_font)
    _tree_columns
    set lh [font metrics CvdUISmall -linespace]
    $w.sb configure -height [expr {$lh + 8}]
    $w.pw.right.rf configure -height [expr {$lh + 8}]
    _panes_arrange
    lassign [_minsize {*}[needed_size]] rw rh
    lassign [dict get $window_sizes $S(ui_window)] pw ph
    lassign [_fit_screen [expr {max($pw, $rw)}] [expr {max($ph, $rh)}]] W H
    wm geometry $w ${W}x${H}
    update idletasks
    _layout_panes
    redraw_later
    return [list $W $H]
}

# The window size at which every widget gets its requested size.
proc ::CVDash::GUI::needed_size {} {
    variable w
    set panes [$w.pw panes]
    set last {}
    for {set i 0} {$i < 6} {incr i} {
        update idletasks
        set now [list [winfo reqwidth $w.tb]]
        foreach p $panes { lappend now [winfo reqwidth $p] [winfo reqheight $p] }
        if {$now eq $last} break
        set last $now
    }
    set sash 8
    set shown [expr {[winfo manager $w.tb] ne ""}]
    set pw 0; set ph 0
    foreach p $panes {
        incr pw [winfo reqwidth $p]
        set ph [expr {max($ph, [winfo reqheight $p])}]
    }
    set width [expr {max($pw + $sash * max(0, [llength $panes] - 1) + 12, $shown ? [winfo reqwidth $w.tb] : 0)}]
    set tb [expr {$shown ? [winfo reqheight $w.tb] : 0}]
    set height [expr {$tb + $ph + [$w.sb cget -height] + 4}]
    list $width $height
}

proc ::CVDash::GUI::set_appearance {font win {theme ""}} {
    variable S; variable window_sizes
    if {![string is integer -strict $font] || $font < 8 || $font > 24} { error "text size must be an integer between 8 and 24 points" }
    if {![dict exists $window_sizes $win]} { error "window size must be one of [join [dict keys $window_sizes] {, }]" }
    if {$theme eq ""} { set theme $S(ui_theme) }
    ::CVDash::Theme::resolve $theme
    set S(ui_font) $font
    set S(ui_window) $win
    set S(ui_theme) $theme
    ::CVDash::Theme::apply $theme
    set size [apply_appearance]
    save_prefs
    status "Text size $font pt, window [join $size ×], theme [::CVDash::Theme::label $theme]."
}

proc ::CVDash::GUI::save_prefs {} {
    variable S
    set err [::CVDash::Prefs::save [dict create ui_font $S(ui_font) ui_window $S(ui_window) \
        show_left $S(show_left) show_biases $S(show_biases) show_stats $S(show_stats) show_opts $S(show_opts) ui_theme $S(ui_theme) show_toolbar $S(show_toolbar) \
        auto_compute $S(auto_compute) track_frame $S(track_frame) series_values $S(series_values) vmd_keys $S(vmd_keys) ffmpeg_path $S(ffmpeg_path)]]
    if {$err ne ""} { status "Preferences not saved: $err" }
}

# Keep every divider where no panel's widgets are cut off.
proc ::CVDash::GUI::_clamp_sash {} {
    variable w
    if {![winfo exists $w.pw]} return
    set panes [$w.pw panes]
    set n [llength $panes]
    if {$n < 2} return
    set W [winfo width $w.pw]
    set sw 6
    set reqs [lmap p $panes {winfo reqwidth $p}]
    for {set i 0} {$i < $n - 1} {incr i} {
        set lo [expr {[::tcl::mathop::+ {*}[lrange $reqs 0 $i]] + $i * $sw}]
        set hi [expr {$W - [::tcl::mathop::+ 0 {*}[lrange $reqs [expr {$i + 1}] end]] - ($n - 1 - $i) * $sw}]
        set p [$w.pw sashpos $i]
        set q [expr {$hi < $lo ? $lo : min(max($p, $lo), $hi)}]
        if {$q != $p} { $w.pw sashpos $i $q }
    }
}

# (GUI::close and GUI::focus shadow Tcl's close and Tk's focus inside this
# namespace: call those as ::close and ::focus here.)
proc ::CVDash::GUI::close {} {
    variable w
    _remove_traces
    wm withdraw $w
}

proc ::CVDash::GUI::_on_destroy {win} {
    variable w
    if {$win ne $w} return
    _remove_traces
    catch {trace remove variable ::vmd_initialize_structure write ::CVDash::GUI::_mol_trace}
    catch {trace remove variable ::vmd_trajectory_read write ::CVDash::GUI::_traj_trace}
    catch {trace remove variable ::CVDash::GUI::S(progress) write ::CVDash::GUI::_draw_progress}
    ::CVDash::Core::cancel_job
    catch {::CVDash::Export::abort $::CVDash::GUI::export_job}
    set ::CVDash::GUI::export_job {}
    incr ::CVDash::GUI::export_token
}

# Run a menu or toolbar action once: on some platforms a menu accelerator
# and the matching key binding both fire for one key press.
proc ::CVDash::GUI::act {name} {
    variable last_action
    set now [clock milliseconds]
    lassign $last_action ln lt
    if {$ln eq $name && $now - $lt < 300} return
    set last_action [list $name $now]
    set cmd [dict get {
        open_session   open_session_dialog
        save_session   {save_session 0}
        save_as        {save_session 1}
        load_config    load_config
        save_config    save_config
        edit_all       {edit all}
        edit           {edit selected}
        edit_cvs       {edit selected_colvars}
        new_cv         {edit new colvar}
        new_bias       {edit new bias}
        export         export_dialog
        figures        figure_dialog
        movie          movie_dialog
        compute        compute
        cancel         cancel
        close          close
        render         render_view_dialog
        focus          focus
        settings       settings_dialog
        help           help
        plot           save_current_plot
        toggle_left    toggle_left
        toggle_opts    toggle_opts
        import_traj    import_traj
    } $name]
    ::CVDash::GUI::[lindex $cmd 0] {*}[lrange $cmd 1 end]
}

proc ::CVDash::GUI::_menu_add {m kind label args} {
    set img ""
    set opts {}
    foreach {k v} $args {
        if {$k eq "-icon"} { set img [::CVDash::Icons::get $v 16] } else { lappend opts $k $v }
    }
    if {$img ne ""} { lappend opts -image $img -compound left }
    $m add $kind -label $label {*}$opts
}

proc ::CVDash::GUI::_build_menu {} {
    variable w; variable tabs
    set M $w.menu
    menu $M -tearoff 0
    $w configure -menu $M
    set aqua [expr {[tk windowingsystem] eq "aqua"}]
    set acc [expr {$aqua ? "Command-" : "Ctrl+"}]
    set sacc [expr {$aqua ? "Command-Shift-" : "Ctrl+Shift+"}]

    menu $M.file -tearoff 0
    $M add cascade -label File -menu $M.file
    _menu_add $M.file command "Open session…" -icon open -accelerator ${acc}O -command {::CVDash::GUI::act open_session}
    _menu_add $M.file command "Save session" -icon save -accelerator ${acc}S -command {::CVDash::GUI::act save_session}
    _menu_add $M.file command "Save session as…" -accelerator ${sacc}S -command {::CVDash::GUI::act save_as}
    $M.file add separator
    _menu_add $M.file command "Load Colvars configuration…" -icon config_open -accelerator ${acc}L -command {::CVDash::GUI::act load_config}
    _menu_add $M.file command "Save Colvars configuration…" -icon config_save -command {::CVDash::GUI::act save_config}
    _menu_add $M.file command "Import colvars.traj files…" -icon traj -command {::CVDash::GUI::act import_traj}
    $M.file add separator
    _menu_add $M.file command "Export results…" -icon export -accelerator ${acc}E -command {::CVDash::GUI::act export}
    _menu_add $M.file command "Create figures…" -icon figure -accelerator ${acc}P -command {::CVDash::GUI::act figures}
    _menu_add $M.file command "Export movie…" -icon movie -command {::CVDash::GUI::act movie}
    menu $M.file.quick -tearoff 0
    $M.file add cascade -label "Quick export" -menu $M.file.quick
    $M.file.quick add command -label "Series (CSV)…" -command {::CVDash::GUI::quick_export series}
    $M.file.quick add command -label "Statistics (CSV)…" -command {::CVDash::GUI::quick_export stats}
    $M.file.quick add command -label "colvars.traj of the analysed frames…" -command {::CVDash::GUI::quick_export traj}
    $M.file.quick add command -label "Current plot (PDF, PNG, EPS)…" -command {::CVDash::GUI::act plot}
    $M.file.quick add command -label "3D view (PNG)…" -command {::CVDash::GUI::act render}
    $M.file add separator
    $M.file add command -label "Close window" -accelerator ${acc}W -command {::CVDash::GUI::act close}

    menu $M.edit -tearoff 0
    $M add cascade -label Edit -menu $M.edit
    _menu_add $M.edit command "New colvar…" -icon new_cv -accelerator ${acc}N -command {::CVDash::GUI::act new_cv}
    _menu_add $M.edit command "New bias…" -icon new_bias -command {::CVDash::GUI::act new_bias}
    $M.edit add command -label "Restrain the selected colvars here" -command ::CVDash::GUI::restrain_selected
    $M.edit add separator
    _menu_add $M.edit command "Edit the selection…" -icon edit -accelerator [expr {$aqua ? "Return" : "Enter"}] -command {::CVDash::GUI::act edit}
    $M.edit add command -label "Edit the whole configuration…" -command {::CVDash::GUI::act edit_all}
    _menu_add $M.edit command "Duplicate" -icon duplicate -accelerator ${acc}D -command ::CVDash::GUI::duplicate_selected
    _menu_add $M.edit command "Delete" -icon delete -command ::CVDash::GUI::delete_selected
    $M.edit add separator
    $M.edit add command -label "Copy the configuration of the selection" -command ::CVDash::GUI::copy_selected
    $M.edit add command -label "Paste configuration" -command ::CVDash::GUI::paste_config
    $M.edit add separator
    $M.edit add command -label "Colvars of the protein and nucleic acids" -command {::CVDash::GUI::auto protein}
    $M.edit add command -label "Colvars of VMD's labels (bonds, angles, dihedrals)" -command {::CVDash::GUI::auto labels}
    $M.edit add separator
    $M.edit add command -label "Delete every colvar and bias…" -command ::CVDash::GUI::reset_module
    $M.edit add separator
    _menu_add $M.edit command "Settings…" -icon settings -command {::CVDash::GUI::act settings}

    menu $M.view -tearoff 0
    $M add cascade -label View -menu $M.view
    set i 1
    foreach {key title} $tabs {
        _menu_add $M.view radiobutton $title -icon tab_$key -variable ::CVDash::GUI::S(tab) -value $key \
            -accelerator [expr {$i <= 9 ? "$acc$i" : ""}] -command [list ::CVDash::GUI::show_tab $key]
        incr i
    }
    $M.view add separator
    _menu_add $M.view checkbutton "Left panel" -icon panel_left -variable ::CVDash::GUI::S(show_left) \
        -command ::CVDash::GUI::panels_changed
    $M.view add checkbutton -label "Biases" -variable ::CVDash::GUI::S(show_biases) -command ::CVDash::GUI::_biases_visible
    _menu_add $M.view checkbutton "Plot options" -icon panel_right -variable ::CVDash::GUI::S(show_opts) \
        -command ::CVDash::GUI::panels_changed
    $M.view add checkbutton -label "Toolbar" -variable ::CVDash::GUI::S(show_toolbar) -command {::CVDash::GUI::_toolbar_visible; ::CVDash::GUI::save_prefs}
    $M.view add separator
    $M.view add command -label "All frames" -command {::CVDash::GUI::zoom_all}
    $M.view add command -label "Redraw" -command ::CVDash::GUI::redraw

    menu $M.ana -tearoff 0
    $M add cascade -label Series -menu $M.ana
    _menu_add $M.ana command "Compute" -icon analyze -accelerator ${acc}R -command {::CVDash::GUI::act compute}
    _menu_add $M.ana command "Cancel" -icon cancel -state disabled -command {::CVDash::GUI::act cancel}
    $M.ana add checkbutton -label "Compute when the configuration changes" -variable ::CVDash::GUI::S(auto_compute) \
        -command ::CVDash::GUI::save_prefs
    $M.ana add checkbutton -label "Follow VMD's frame" -variable ::CVDash::GUI::S(track_frame) \
        -command ::CVDash::GUI::_track_changed
    $M.ana add checkbutton -label "Table values from the series" -variable ::CVDash::GUI::S(series_values) \
        -command ::CVDash::GUI::_source_changed
    $M.ana add checkbutton -label "Mean and SD in the table" -variable ::CVDash::GUI::S(show_stats) \
        -command ::CVDash::GUI::_stats_visible
    _menu_add $M.ana command "Recompute the current frame" -accelerator F5 -command ::CVDash::GUI::refresh_all

    menu $M.v3d -tearoff 0
    $M add cascade -label 3D -menu $M.v3d
    foreach {k lab icon} {atoms "Atoms of the selected colvars" v3d_atoms grads "Gradients of the selected colvars" v3d_grads
                          forces "Forces of the selected biases" v3d_forces rot "Rotations (quaternion colvars)" v3d_rot
                          volmaps "Volumetric maps" v3d_volmap} {
        _menu_add $M.v3d checkbutton $lab -icon $icon -variable ::CVDash::Viz::O($k) -command ::CVDash::GUI::viz_changed
    }
    $M.v3d add command -label "Hide all" -command ::CVDash::GUI::viz_off
    _menu_add $M.v3d command "3D options…" -icon pane_3d -command {::CVDash::GUI::act settings}
    $M.v3d add separator
    $M.v3d add command -label "Animate the selected colvar" -accelerator A -command ::CVDash::GUI::animate_gradient
    $M.v3d add checkbutton -label "Use the dashboard's keys in VMD's 3D window (arrows, Home, End, A)" \
        -variable ::CVDash::GUI::S(vmd_keys) -command ::CVDash::GUI::_vmd_keys_changed
    _menu_add $M.v3d command "Focus on the selected colvars" -icon focus -command {::CVDash::GUI::act focus}
    _menu_add $M.v3d command "Render the 3D view (PNG)…" -icon render -command {::CVDash::GUI::act render}

    menu $M.help -tearoff 0
    $M add cascade -label Help -menu $M.help
    _menu_add $M.help command "Quick guide" -icon help -command {::CVDash::GUI::act help}
    $M.help add command -label "Colvars manual (web)" -command {::CVDash::GUI::browse $::CVDash::GUI::manual}
    $M.help add command -label "Dashboard section of the manual (web)" -command {::CVDash::GUI::browse "$::CVDash::GUI::manual#sec:dashboard"}
    $M.help add separator
    $M.help add command -label "About the Colvars Dashboard" -command ::CVDash::GUI::about
}

# Toolbar buttons: an icon with its name below.
proc ::CVDash::GUI::_tb_button {f name icon text tip cmd} {
    ttk::button $f.$name -text $text -style Toolbutton -command $cmd -takefocus 0
    set img [::CVDash::Icons::get $icon 24]
    if {$img ne ""} {
        $f.$name configure -compound top -image [list $img disabled [::CVDash::Icons::dim $icon 24]]
    }
    pack $f.$name -side left -padx 1
    ::CVDash::Tip::add $f.$name $tip
}
proc ::CVDash::GUI::_tb_toggle {f name icon text var tip} {
    ttk::checkbutton $f.$name -text $text -style Toolbutton -variable $var -takefocus 0 \
        -command ::CVDash::GUI::panels_changed
    set img [::CVDash::Icons::get $icon 24]
    if {$img ne ""} { $f.$name configure -compound top -image $img }
    pack $f.$name -side left -padx 1
    ::CVDash::Tip::add $f.$name $tip
}
proc ::CVDash::GUI::_tb_sep {f name} {
    ttk::separator $f.$name -orient vertical
    pack $f.$name -side left -fill y -padx 3 -pady 3
}

proc ::CVDash::GUI::_build_toolbar {} {
    variable w; variable modlabel
    set f [ttk::frame $w.tb -padding {6 4 6 0}]
    set k $modlabel
    _tb_toggle $f left panel_left Panel ::CVDash::GUI::S(show_left) "Show or hide the left panel ($k+Shift+L)"
    _tb_sep $f s0
    _tb_button $f cload  config_open "Load config" "Load a Colvars configuration file… ($k+L)" {::CVDash::GUI::act load_config}
    _tb_button $f csave  config_save "Save config" "Save the Colvars configuration…\nas a file NAMD, GROMACS, LAMMPS … read" {::CVDash::GUI::act save_config}
    _tb_sep $f s1
    _tb_button $f open   open    "Open session" "Open session… ($k+O)\nthe configuration, the series and the window as they were" {::CVDash::GUI::act open_session}
    _tb_button $f save   save    "Save session" "Save session ($k+S)" {::CVDash::GUI::act save_session}
    _tb_sep $f s2
    _tb_button $f export export  Export  "Export results… ($k+E)\nthe configuration, the series and statistics (CSV), colvars.traj" {::CVDash::GUI::act export}
    _tb_button $f figure figure  Figures "Create figures… ($k+P)\nPDF, PNG, TIFF or EPS of the plots and the 3D view, and a sheet of them" {::CVDash::GUI::act figures}
    _tb_button $f movie  movie   Movie   "Export movie…\nthe plots and the 3D view following the trajectory (WebM, MP4, PNG frames)" {::CVDash::GUI::act movie}
    _tb_sep $f s3
    _tb_button $f compute analyze Compute "Compute the series ($k+R)\nevery colvar and bias over the frames set in Options" {::CVDash::GUI::act compute}
    _tb_button $f cancel  cancel  Cancel  "Cancel (the previous series are kept)" {::CVDash::GUI::act cancel}
    $f.cancel state disabled
    canvas $f.prog -width 22 -height 22 -highlightthickness 0 -borderwidth 0
    ::CVDash::Theme::bg_widget $f.prog
    pack $f.prog -side left -padx {4 1}
    ::CVDash::Tip::add $f.prog "Progress of the series"
    trace add variable ::CVDash::GUI::S(progress) write ::CVDash::GUI::_draw_progress
    _draw_progress
    _tb_sep $f s5
    _tb_button $f focus  focus   Focus   "Focus the 3D view on the selected colvars' atoms" {::CVDash::GUI::act focus}
    _tb_sep $f s6
    _tb_button $f settings settings Settings "Settings…\nunits, appearance, AI model" {::CVDash::GUI::act settings}
    _tb_button $f help   help    Help    "Quick guide" {::CVDash::GUI::act help}
    _tb_toggle $f opts panel_right Options ::CVDash::GUI::S(show_opts) "Show or hide the plot options ($k+Shift+O)"
    pack $f.opts -side right
    _toolbar_visible
}

proc ::CVDash::GUI::_toolbar_visible {} {
    variable w; variable S
    if {$S(show_toolbar)} {
        if {[winfo exists $w.pw]} { pack $w.tb -side top -fill x -before $w.pw } else { pack $w.tb -side top -fill x }
    } else {
        pack forget $w.tb
    }
}

proc ::CVDash::GUI::_draw_progress {args} {
    variable w; variable S
    set c $w.tb.prog
    if {![winfo exists $c]} return
    $c delete all
    $c create oval 3 3 19 19 -outline #d5dae2 -width 3
    set p [expr {[string is double -strict $S(progress)] ? $S(progress) : 0}]
    if {$S(busy) && $p > 0} {
        $c create arc 3 3 19 19 -start 90 -extent [expr {-min(359.9, 3.6 * $p)}] -style arc -outline #1f5fae -width 3
    } elseif {$S(busy)} {
        $c create arc 3 3 19 19 -start 90 -extent -40 -style arc -outline #1f5fae -width 3
    }
}

proc ::CVDash::GUI::_bind_keys {} {
    variable w; variable mod; variable tabs
    foreach {key action} {o open_session s save_session e export p figures r compute w close l load_config n new_cv} {
        bind $w <$mod-$key> [list ::CVDash::GUI::act $action]
        bind $w <$mod-[string toupper $key]> [list ::CVDash::GUI::act $action]
    }
    bind $w <$mod-Shift-s> {::CVDash::GUI::act save_as}
    bind $w <$mod-Shift-S> {::CVDash::GUI::act save_as}
    foreach {k a} {l toggle_left L toggle_left o toggle_opts O toggle_opts} {
        bind $w <$mod-Shift-$k> [list ::CVDash::GUI::act $a]
    }
    set i 1
    foreach {key title} $tabs {
        if {$i > 9} break
        bind $w <$mod-Key-$i> [list ::CVDash::GUI::show_tab $key]
        incr i
    }
    bind $w <F5> ::CVDash::GUI::refresh_all
}

# The shape of the plots in the window: {width height} of the plot canvas.
proc ::CVDash::GUI::plot_shape {} {
    variable w
    set c $w.pw.right.nb.[_current_tab].c
    if {![winfo exists $c] || ![winfo ismapped $c] || [winfo width $c] < 50 || [winfo height $c] < 50} { return {} }
    list [winfo width $c] [winfo height $c]
}

#---------------------------------------------------------------------------
# The left panel
#---------------------------------------------------------------------------

proc ::CVDash::GUI::_build_left {} {
    variable w
    set L [ttk::frame $w.pw.left -padding {0 2 4 0}]
    $w.pw add $L -weight 0
    _build_colvars $L
    _build_show3d $L
    _build_biases $L
    # the 3D view may also be changed by the menus and by scripts (cvdash view)
    trace remove variable ::CVDash::Viz::O write ::CVDash::GUI::_relevant_later
    trace add variable ::CVDash::Viz::O write ::CVDash::GUI::_relevant_later
    _relevant
}

# A titled group: a title label above an untitled labelframe, both in the
# frame <path>_sec, which the caller places; returns the labelframe.
proc ::CVDash::GUI::_section {path title args} {
    set sec [ttk::frame ${path}_sec -style CvdHolder.TFrame]
    ttk::frame ${path}_head -style CvdHolder.TFrame
    ttk::label ${path}_title -text $title -style CvdSection.TLabel
    pack ${path}_title -in ${path}_head -side left
    ttk::frame ${path}_nolabel -width 1 -height 1
    ttk::labelframe $path -style CvdSection.TLabelframe -labelwidget ${path}_nolabel {*}$args
    pack ${path}_head -in $sec -side top -fill x
    pack $path -in $sec -side top -fill both -expand 1
    return $path
}

# label + widget in a grid row
proc ::CVDash::GUI::_row {box r label widget {tip ""}} {
    ttk::label $box.l$r -text $label
    grid $box.l$r $widget -row $r -sticky w -padx {0 6} -pady 1
    grid configure $widget -sticky ew
    if {$tip ne ""} { ::CVDash::Tip::add $box.l$r $tip; ::CVDash::Tip::add $widget $tip }
}

# A button with an icon and its name, in a row of buttons that share the width.
proc ::CVDash::GUI::_row_button {path icon text tip cmd} {
    ttk::button $path -text $text -takefocus 0 -command $cmd
    set img [expr {$icon eq "" ? "" : [::CVDash::Icons::get $icon 16]}]
    if {$img ne ""} {
        $path configure -compound left -image [list $img disabled [::CVDash::Icons::dim $icon 16]]
    }
    # no minimum width: the row's buttons share the room
    $path configure -width 0
    pack $path -side left -padx {0 4} -fill x -expand 1
    ::CVDash::Tip::add $path $tip
    return $path
}

# A small button in a section's title row.
proc ::CVDash::GUI::_head_button {path name icon text tip cmd} {
    set h ${path}_head
    ttk::button $h.$name -text $text -style Toolbutton -takefocus 0 -command $cmd
    set img [::CVDash::Icons::get $icon 16]
    if {$img ne ""} {
        $h.$name configure -compound left -image [list $img disabled [::CVDash::Icons::dim $icon 16]]
    }
    pack $h.$name -side right
    ::CVDash::Tip::add $h.$name $tip
    return $h.$name
}

# The molecule, the table of the colvars, and what creates and edits them.
proc ::CVDash::GUI::_build_colvars {P} {
    variable molcombo; variable cvtree
    set top [ttk::frame $P.top]
    pack $top -side top -fill x
    ttk::label $top.l -text "Molecule"
    ttk::combobox $top.mol -textvariable ::CVDash::GUI::S(molname) -state readonly -width 22 \
        -postcommand ::CVDash::GUI::refresh_molecules
    set molcombo $top.mol
    bind $top.mol <<ComboboxSelected>> ::CVDash::GUI::_mol_chosen
    pack $top.l -side left -padx {0 6}
    pack $top.mol -side left -fill x -expand 1
    ::CVDash::Tip::add $top.mol "The molecule the Colvars module works on. Choosing another moves the configuration to it\n(the atoms of its VMD_selection comments are written again there)."

    set C [ttk::frame $P.cvs]
    pack $C -side top -fill both -expand 1 -pady {6 0}
    set T [ttk::frame $C.tf]
    pack $T -side top -fill both -expand 1
    set cvtree [ttk::treeview $T.t -columns {now mean sd} -show {tree headings} -selectmode extended -height 4]
    $cvtree heading #0 -text "Colvar"
    foreach {c t} {now "Now" mean "Mean" sd "SD"} {
        $cvtree heading $c -text $t
        $cvtree column $c -anchor e -stretch 0
    }
    $cvtree column #0 -stretch 1
    ttk::scrollbar $T.s -orient vertical -command [list $cvtree yview]
    $cvtree configure -yscrollcommand [list $T.s set]
    pack $T.s -side right -fill y
    pack $cvtree -side left -fill both -expand 1
    bind $cvtree <a> ::CVDash::GUI::animate_gradient
    bind $cvtree <<TreeviewSelect>> ::CVDash::GUI::_on_select
    bind $cvtree <Double-1> {
        # (the empty part is also in the region "tree" or "cell")
        if {[%W identify region %x %y] ni {heading separator}} {
            ::CVDash::GUI::act [expr {[%W identify row %x %y] eq "" ? "new_cv" : "edit_cvs"}]
        }
    }
    bind $cvtree <Return> {::CVDash::GUI::act edit_cvs}
    bind $cvtree <Button-3> {::CVDash::GUI::_tree_menu colvar %W %x %y %X %Y}
    if {[tk windowingsystem] eq "aqua"} { bind $cvtree <Button-2> {::CVDash::GUI::_tree_menu colvar %W %x %y %X %Y} }
    _tree_keys $cvtree

    set b [ttk::frame $P.act]
    pack $b -side top -fill x -pady {6 0}
    _row_button $b.new new_cv "New ▾" "New colvar: in the editor (or double-click below the last colvar), from a template, or automatically" \
        [list ::CVDash::GUI::_new_menu $b.new colvar]
    _row_button $b.edit edit "Edit" "Edit the selected colvars (Return, double-click)" {::CVDash::GUI::act edit_cvs}
    _row_button $b.del delete "Delete" "Delete the selected colvars (and their biases), or imported series" ::CVDash::GUI::delete_selected
    set b [ttk::frame $P.add]
    pack $b -side top -fill x -pady {4 0}
    ttk::label $b.l -text "Add from"
    pack $b.l -side left -padx {0 6}
    _row_button $b.prot "" "Protein/NA" \
        "RMSD from frame 0, radius of gyration, orientation, rotation angle and dipole\nof the protein's Cα (the nucleic acids' P and C4') atoms" {::CVDash::GUI::auto protein}
    _row_button $b.lab "" "VMD labels" \
        "A distance, angle or dihedral colvar for each bond, angle and dihedral label\n(Mouse ▸ Label in VMD's window: keys 2, 3, 4)" {::CVDash::GUI::auto labels}
    _row_button $b.traj "" "colvars.traj…" \
        "Columns of colvars.traj files written by a simulation, matched to the frames:\nthey are listed with the colvars and shown in the plots" {::CVDash::GUI::act import_traj}
    foreach x {act.del add.traj} { pack configure $P.$x -padx 0 }
}

# What the 3D view shows of the selected colvars: the atoms and gradients;
# the rest appears where it applies (_relevant).
proc ::CVDash::GUI::_build_show3d {P} {
    set f [ttk::frame $P.show]
    pack $f -side top -fill x -pady {8 0}
    ttk::label $f.l -text "Show in 3D"
    pack $f.l -side left -padx {0 8}
    foreach {k text icon tip} {
        atoms   Atoms     v3d_atoms  "The atoms of the selected colvars"
        grads   Gradients v3d_grads  "Arrows: the gradients of the selected colvars"
        rot     Rotation  v3d_rot    "The rotation of the selected quaternion colvars"
        volmaps Volmaps   v3d_volmap "Isosurfaces of the volumetric maps of the selected colvars"
    } {
        ttk::checkbutton $f.$k -text $text -variable ::CVDash::Viz::O($k) -command ::CVDash::GUI::viz_changed
        set img [::CVDash::Icons::get $icon 16]
        if {$img ne ""} { $f.$k configure -image $img -compound left }
        ::CVDash::Tip::add $f.$k $tip
        pack $f.$k -side left -padx {0 8}
    }
    set b [ttk::frame $P.show2]
    pack $b -side top -fill x -pady {2 0}
    ttk::button $b.anim -text "Animate colvar" -command ::CVDash::GUI::animate_gradient
    ::CVDash::Tip::add $b.anim "Move the atoms of the selected colvar back and forth along its gradient for two seconds (A)"
    ttk::button $b.off -text "Hide all" -command ::CVDash::GUI::viz_off
    ::CVDash::Tip::add $b.off "Hide everything the dashboard shows in 3D"
    # the row keeps its height when it is empty: the table does not jump
    ttk::frame $b.strut -width 1 -height [winfo reqheight $b.anim]
    pack $b.strut -side right
}

proc ::CVDash::GUI::_relevant_later {args} {
    variable relevant_after
    if {[info exists relevant_after]} { after cancel $relevant_after }
    set relevant_after [after idle ::CVDash::GUI::_relevant]
}

# Show the 3D controls that apply now: rotations and volumetric maps when a
# colvar has them, the animation with one scalar selected, Hide all when
# something is shown.
proc ::CVDash::GUI::_relevant {} {
    variable w
    set L $w.pw.left
    if {![winfo exists $L.show2.off]} return
    set rot 0; set vol 0
    foreach c [::CVDash::Core::colvars] {
        if {[catch {::CVDash::Core::colvar_info $c} ci]} continue
        if {[dict get $ci quaternion]} { set rot 1 }
        if {[llength [dict get $ci volmaps]]} { set vol 1 }
    }
    set resized 0
    set D $w.settings.f.l.v3d
    foreach {k on} [list rot $rot volmaps $vol] {
        if {[winfo exists $D.${k}_f]} {
            foreach x [list $D.${k}_l $D.${k}_f] { if {$on} { grid $x } else { grid remove $x } }
        }
        if {$on == ([winfo manager $L.show.$k] ne "")} continue
        set resized 1
        if {$on} { pack $L.show.$k -side left -padx {0 8} } else { pack forget $L.show.$k }
    }
    foreach {x on} [list anim [expr {[_gradient_target] ne ""}] off [::CVDash::Viz::enabled]] {
        if {$on == ([winfo manager $L.show2.$x] ne "")} continue
        if {!$on} { pack forget $L.show2.$x; continue }
        if {$x eq "anim"} { pack $L.show2.anim -side left -padx {0 6} } else { pack $L.show2.off -side right }
    }
    if {$resized && [winfo ismapped $w]} { _minsize {*}[needed_size] }
}

# The biases, at the bottom: a title that shows or hides the list.
proc ::CVDash::GUI::_biases_title {} {
    variable S; variable btree
    if {![winfo exists $btree]} return
    set n [llength [$btree children {}]]
    set S(biases_title) "[expr {$S(show_biases) ? "▾" : "▸"}] Biases[expr {$n ? " ($n)" : ""}]"
}
proc ::CVDash::GUI::_toggle_biases {} {
    variable S
    set S(show_biases) [expr {!$S(show_biases)}]
    _biases_visible
}
proc ::CVDash::GUI::_biases_visible {} {
    variable w; variable S
    set P $w.pw.left.bias
    if {$S(show_biases)} { pack $P -side top -fill x } else { pack forget $P }
    _biases_title
    panels_changed
}

proc ::CVDash::GUI::_build_biases {L} {
    variable btree; variable S
    ttk::button $L.biast -style Toolbutton -textvariable ::CVDash::GUI::S(biases_title) -command ::CVDash::GUI::_toggle_biases
    set img [::CVDash::Icons::get v3d_forces 16]
    if {$img ne ""} { $L.biast configure -image $img -compound right }
    ::CVDash::Tip::add $L.biast "Show or hide the biases: their list and energies, and what creates and edits them"
    pack $L.biast -side top -anchor w -pady {6 0}
    set P [ttk::frame $L.bias -padding {0 4 0 0}]
    if {$S(show_biases)} { pack $P -side top -fill x }
    set T [ttk::frame $P.tf]
    pack $T -side top -fill both -expand 1
    set btree [ttk::treeview $T.t -columns {type energy cvs} -show {tree headings} -selectmode extended -height 3]
    $btree heading #0 -text "Bias"
    foreach {c t} {type "Type" energy "Energy" cvs "Colvars"} {
        $btree heading $c -text $t
        $btree column $c -anchor [expr {$c eq "energy" ? "e" : "w"}] -stretch [expr {$c eq "cvs"}]
    }
    ttk::scrollbar $T.s -orient vertical -command [list $btree yview]
    $btree configure -yscrollcommand [list $T.s set]
    pack $T.s -side right -fill y
    pack $btree -side left -fill both -expand 1
    bind $btree <<TreeviewSelect>> ::CVDash::GUI::_on_select
    bind $btree <Double-1> {if {[%W identify region %x %y] in {tree cell}} { ::CVDash::GUI::edit selected_biases }}
    bind $btree <Return> {::CVDash::GUI::edit selected_biases}
    bind $btree <Button-3> {::CVDash::GUI::_tree_menu bias %W %x %y %X %Y}
    if {[tk windowingsystem] eq "aqua"} { bind $btree <Button-2> {::CVDash::GUI::_tree_menu bias %W %x %y %X %Y} }
    _tree_keys $btree
    set b [ttk::frame $P.act]
    pack $b -side top -fill x -pady {6 0}
    _row_button $b.new new_bias "New ▾" "New bias: a restraint on the selected colvars, or a template" \
        [list ::CVDash::GUI::_new_menu $b.new bias]
    _row_button $b.edit edit "Edit" "Edit the selected biases (Return, double-click)" {::CVDash::GUI::edit selected_biases}
    _row_button $b.del delete "Delete" "Delete the selected biases" ::CVDash::GUI::delete_selected_biases
    ttk::checkbutton $b.forces -text "Show forces" -variable ::CVDash::Viz::O(forces) -command ::CVDash::GUI::viz_changed
    ::CVDash::Tip::add $b.forces "Arrows: the forces the selected biases apply to the atoms, scaled as the gradients"
    pack $b.forces -side left
    ttk::label $P.tot -textvariable ::CVDash::GUI::S(totals) -style CvdRead.TLabel -wraplength 330 -justify left
    pack $P.tot -side top -fill x -pady {4 0}
    _biases_title
}

proc ::CVDash::GUI::_tree_keys {t} {
    variable mod
    bind $t <Delete> {::CVDash::GUI::delete_selected_any %W}
    bind $t <BackSpace> {::CVDash::GUI::delete_selected_any %W}
    bind $t <$mod-d> ::CVDash::GUI::duplicate_selected
    bind $t <$mod-c> ::CVDash::GUI::copy_selected
    bind $t <$mod-v> ::CVDash::GUI::paste_config
    bind $t <$mod-a> {%W selection set [%W children {}]}
}

# Column widths of the tables, and the size they ask for: a table's frame
# asks for a fixed size (its name column stretches into any room it gets,
# and would otherwise ask for ever more).
proc ::CVDash::GUI::_tree_columns {} {
    variable cvtree; variable btree; variable S
    set n [expr {$S(show_stats) ? 3 : 1}]
    set rh [expr {[font metrics CvdUI -linespace] + 6}]
    set num [expr {[font measure CvdUI "-1.23e-05"] + 8}]
    set name [expr {[font measure CvdUI "protein_orientation_angle"] + 40}]
    if {[winfo exists $cvtree]} {
        $cvtree column #0 -width $name -minwidth [expr {$name / 2}]
        $cvtree configure -displaycolumns [lrange {now mean sd} 0 $n-1]
        foreach c {now mean sd} { $cvtree column $c -width $num -minwidth $num }
        set T [winfo parent $cvtree]
        pack propagate $T 0
        $T configure -width [expr {$name + $n * $num + 20}] -height [expr {8 * $rh + 8}]
    }
    if {[winfo exists $btree]} {
        $btree column #0 -width [expr {$name / 2}] -minwidth [expr {$name / 3}]
        $btree column type -width [expr {[font measure CvdUI "harmonicwalls"] + 12}] -minwidth [expr {$name / 3}]
        $btree column energy -width $num -minwidth $num
        $btree column cvs -width [expr {$name * 2 / 3}] -minwidth [expr {$name / 3}]
        set T [winfo parent $btree]
        pack propagate $T 0
        $T configure -width [expr {$name + $n * $num + 20}] -height [expr {4 * $rh + 8}]
    }
}

# The frames the series are computed for (Options panel, all plots).
proc ::CVDash::GUI::_build_series {P} {
    set V ::CVDash::GUI::S
    set A [_section $P.series "Frames computed" -padding {6 4}]
    pack ${A}_sec -side top -fill x
    set fr [ttk::frame $A.fr]
    ttk::spinbox $fr.first -from 0 -to 1e9 -increment 1 -width 5 -textvariable ${V}(first)
    ttk::label $fr.lt -text "to"
    ttk::spinbox $fr.last -from -1 -to 1e9 -increment 1 -width 5 -textvariable ${V}(last)
    ttk::label $fr.lst -text "step"
    ttk::spinbox $fr.step -from 1 -to 1e6 -increment 1 -width 3 -textvariable ${V}(step)
    pack $fr.first $fr.lt $fr.last $fr.lst $fr.step -side left -padx {0 4}
    foreach e [list $fr.first $fr.last $fr.step] { bind $e <Return> {::CVDash::GUI::act compute} }
    _row $A 0 "Frames" $fr "The frames of the series: first to last (-1: the last), every step-th.\nReturn computes."
    set tf [ttk::frame $A.tf]
    ttk::entry $tf.dt -textvariable ${V}(dt) -width 7
    ttk::label $tf.u -text "ps per frame (0: frames)"
    pack $tf.dt $tf.u -side left -padx {0 4}
    bind $tf.dt <Return> ::CVDash::GUI::_dt_changed
    bind $tf.dt <FocusOut> ::CVDash::GUI::_dt_changed
    _row $A 1 "Time" $tf "The time between two trajectory frames, for time axes in ps"
    ttk::checkbutton $A.auto -text "Compute after each change" -variable ${V}(auto_compute) -command ::CVDash::GUI::save_prefs
    grid $A.auto -row 2 -column 0 -columnspan 2 -sticky w -pady 1
    ttk::checkbutton $A.track -text "Follow VMD's frame" -variable ${V}(track_frame) -command ::CVDash::GUI::_track_changed
    grid $A.track -row 3 -column 0 -columnspan 2 -sticky w -pady 1
    ::CVDash::Tip::add $A.track "The values of the tables, the plots' markers and the 3D view follow the frame VMD shows"
    ttk::checkbutton $A.src -text "Table values from the series" -variable ${V}(series_values) -command ::CVDash::GUI::_source_changed
    grid $A.src -row 4 -column 0 -columnspan 2 -sticky w -pady 1
    ::CVDash::Tip::add $A.src "The tables show the values computed with the series, where there are some.\nOff: the Colvars module computes them again at each frame.\nAfter moving atoms, F5 recomputes the current frame."
    ttk::checkbutton $A.stats -text "Mean and SD in the table" -variable ${V}(show_stats) -command ::CVDash::GUI::_stats_visible
    grid $A.stats -row 5 -column 0 -columnspan 2 -sticky w -pady 1
    ::CVDash::Tip::add $A.stats "The mean and standard deviation of each colvar over the frames computed.\nOff: they are in the status line when one colvar is selected."
    ttk::label $A.sum -textvariable ${V}(series_summary) -style CvdMuted.TLabel -wraplength 230 -justify left
    grid $A.sum -row 6 -column 0 -columnspan 2 -sticky w
    grid columnconfigure $A 1 -weight 1
}

proc ::CVDash::GUI::_combo {path var mapping {cmd ""}} {
    set labels {}
    foreach {k v} $mapping { lappend labels $v }
    ttk::combobox $path -values $labels -state readonly -width [expr {max(6, [::tcl::mathfunc::max {*}[lmap l $labels {string length $l}]] + 1)}]
    foreach {k v} $mapping { if {$k eq [set $var]} { $path set $v } }
    bind $path <<ComboboxSelected>> [list ::CVDash::GUI::_combo_set $path $var $mapping $cmd]
    trace remove variable $var write [list ::CVDash::GUI::_combo_sync $path $var $mapping]
    trace add variable $var write [list ::CVDash::GUI::_combo_sync $path $var $mapping]
    return $path
}
proc ::CVDash::GUI::_combo_sync {path var mapping args} {
    if {![winfo exists $path]} {
        trace remove variable $var write [list ::CVDash::GUI::_combo_sync $path $var $mapping]
        return
    }
    foreach {k v} $mapping { if {$k eq [set $var]} { $path set $v } }
}
proc ::CVDash::GUI::_combo_set {path var mapping cmd} {
    set lab [$path get]
    foreach {k v} $mapping { if {$v eq $lab} { set $var $k } }
    if {$cmd ne ""} { uplevel #0 $cmd } else { redraw }
}

# How things are drawn in 3D (in the settings): applied at once, so that the
# effect is seen; Cancel in the settings restores them.
proc ::CVDash::GUI::_build_3d {P} {
    set V ::CVDash::Viz::O
    set changed ::CVDash::GUI::viz_changed
    set f [ttk::frame $P.st]
    _combo $f.s ${V}(atom_style) $::CVDash::Viz::styles $changed
    ttk::spinbox $f.r -from 0.1 -to 5 -increment 0.1 -width 4 -textvariable ${V}(atom_radius) -command $changed
    pack $f.s -side left -fill x -expand 1 -padx {0 4}
    pack $f.r -side left
    ::CVDash::Tip::add $f.r "Radius of the spheres (Å)"
    _row $P 0 "Atoms" $f "How the atoms are drawn, and the radius of the spheres (Å)"
    _combo $P.col ${V}(atom_colors) {group "a colour per group" colvar "the colvar's colour"} $changed
    _row $P 1 "Colours" $P.col "Each atom group its own colour, or the colvar's (as in the plots)"
    ttk::entry $P.re -textvariable ${V}(restrict) -width 16
    foreach ev {<Return> <FocusOut>} { bind $P.re $ev $changed }
    _row $P 2 "Only in" $P.re "Show only the atoms in this selection (for example: not hydrogen)"
    set f [ttk::frame $P.ar]
    ttk::radiobutton $f.n -text "longest" -value norm -variable ${V}(grad_mode) -command $changed
    ttk::entry $f.ne -textvariable ${V}(grad_norm) -width 4
    ttk::label $f.u -text "Å"
    ttk::radiobutton $f.s -text "×" -value scale -variable ${V}(grad_mode) -command $changed
    ttk::entry $f.se -textvariable ${V}(grad_scale) -width 4
    ttk::label $f.lr -text "radius"
    ttk::spinbox $f.r -from 0.05 -to 2 -increment 0.05 -width 4 -textvariable ${V}(arrow_radius) -command $changed
    pack $f.n $f.ne $f.u $f.s $f.se $f.lr $f.r -side left -padx {0 3}
    foreach e [list $f.ne $f.se] { foreach ev {<Return> <FocusOut>} { bind $e $ev $changed } }
    _row $P 3 "Arrows" $f "Gradients and forces: the longest arrow this long (Å), or every vector scaled by a factor\n(gradients: Å per width of the colvar; forces: Å per energy/Å)"
    ttk::combobox $P.mat -state readonly -width 12 -values [material list] -textvariable ${V}(material)
    bind $P.mat <<ComboboxSelected>> $changed
    _row $P 4 "Material" $P.mat
    # rows shown only when a colvar has a rotation or a map (_relevant)
    set f [ttk::frame $P.rot_f]
    ttk::spinbox $f.s -from 0.1 -to 10 -increment 0.1 -width 4 -textvariable ${V}(rot_scale) -command $changed
    ttk::combobox $f.c -state readonly -width 8 -values [colorinfo colors] -textvariable ${V}(rot_color)
    bind $f.c <<ComboboxSelected>> $changed
    _combo $f.at ${V}(rot_at) {centre "at the atoms" origin "at the origin"} $changed
    pack $f.s $f.c $f.at -side left -padx {0 4}
    ttk::label $P.rot_l -text "Rotation"
    ::CVDash::Tip::add $P.rot_l "Size, colour and place of the rotation's axis and arms"
    grid $P.rot_l $P.rot_f -row 5 -sticky w -padx {0 6} -pady 1
    set f [ttk::frame $P.volmaps_f]
    ttk::spinbox $f.l -from 0 -to 1 -increment 0.05 -width 4 -textvariable ${V}(vol_level) -command $changed
    ttk::label $f.u -text "of the range; images"
    pack $f.l $f.u -side left -padx {0 3}
    foreach a {x y z} {
        ttk::checkbutton $f.$a -text $a -variable ${V}(vol_$a) -command $changed
        pack $f.$a -side left
    }
    ttk::label $P.volmaps_l -text "Volmaps"
    ::CVDash::Tip::add $P.volmaps_l "The contour level as a fraction of the map's range, and periodic images along x, y, z"
    grid $P.volmaps_l $P.volmaps_f -row 6 -sticky w -padx {0 6} -pady 1
    grid columnconfigure $P 1 -weight 1
}

#---------------------------------------------------------------------------
# The plots
#---------------------------------------------------------------------------

proc ::CVDash::GUI::_build_right {} {
    variable w; variable tabs
    set R [ttk::frame $w.pw.right -padding {4 0 0 0}]
    $w.pw add $R -weight 1
    set nb [ttk::notebook $R.nb]
    pack $nb -side top -fill both -expand 1
    foreach {key title} $tabs {
        set f [ttk::frame $nb.$key]
        set img [::CVDash::Icons::get tab_$key 24]
        if {$img ne ""} {
            $nb add $f -text $title -image $img -compound left
        } else {
            $nb add $f -text $title
        }
        set o [ttk::frame $f.opts -padding {4 4 4 2}]
        pack $o -side top -fill x
        canvas $f.c -background white -highlightthickness 0 -width 380 -height 300 -takefocus 1
        pack $f.c -side top -fill both -expand 1
        bind $f.c <Configure> ::CVDash::GUI::redraw_later
        bind $f.c <Motion> [list ::CVDash::GUI::_hover $key %W %x %y]
        bind $f.c <Leave> {::CVDash::GUI::_show_hint [::CVDash::GUI::_current_tab]}
        bind $f.c <ButtonPress-1> [list ::CVDash::GUI::_press $key %W %x %y 0]
        bind $f.c <Shift-ButtonPress-1> [list ::CVDash::GUI::_press $key %W %x %y 1]
        bind $f.c <B1-Motion> [list ::CVDash::GUI::_motion $key %W %x %y]
        bind $f.c <ButtonRelease-1> [list ::CVDash::GUI::_release $key %W %x %y]
        bind $f.c <Double-1> ::CVDash::GUI::zoom_all
        bind $f.c <MouseWheel> [list ::CVDash::GUI::_wheel $key %W %x %y %D]
        if {[tk windowingsystem] eq "x11"} {
            bind $f.c <Button-4> [list ::CVDash::GUI::_wheel $key %W %x %y 120]
            bind $f.c <Button-5> [list ::CVDash::GUI::_wheel $key %W %x %y -120]
        }
        _frame_keys $f.c [expr {$key eq "dist" ? "step_value" : "step_frame"}]
        _build_tab_opts $key $o
    }
    bind $nb <<NotebookTabChanged>> ::CVDash::GUI::_tab_changed
    ttk::frame $R.rf
    ttk::label $R.rf.readout -textvariable ::CVDash::GUI::S(readout) -style CvdRead.TLabel -padding {6 0}
    pack $R.rf.readout -side left -fill y
    pack propagate $R.rf 0
    pack $R.rf -side top -fill x
}

# Keys that move VMD's frame (on the plots): arrows (Shift: 10, Ctrl or
# Cmd: 50), Home, End. step: step_frame, or step_value (distribution).
proc ::CVDash::GUI::_frame_keys {c {step step_frame}} {
    variable mod
    foreach {k d} {Left -1 Right 1} {
        bind $c <$k> [list ::CVDash::GUI::$step $d]
        bind $c <Shift-$k> [list ::CVDash::GUI::$step [expr {10 * $d}]]
        bind $c <$mod-$k> [list ::CVDash::GUI::$step [expr {50 * $d}]]
    }
    bind $c <Home> [list ::CVDash::GUI::$step start]
    bind $c <End> [list ::CVDash::GUI::$step end]
    bind $c <a> ::CVDash::GUI::animate_gradient
}

# The same keys in VMD's 3D window, when chosen in the 3D menu. VMD cannot
# remove a key: once added, they do nothing when the option is off or the
# window is closed.
proc ::CVDash::GUI::_vmd_keys {} {
    variable S; variable vmd_keys_added
    if {!$S(vmd_keys) || [info exists vmd_keys_added]} return
    set vmd_keys_added 1
    foreach {k cmd} {
        Left {step_frame -1} Right {step_frame 1} Home {step_frame start} End {step_frame end} a animate_gradient
    } { user add key $k [list ::CVDash::GUI::_vmd_key $cmd] }
}
proc ::CVDash::GUI::_vmd_key {cmd} {
    variable w; variable S
    if {$S(vmd_keys) && [winfo exists $w]} { namespace eval ::CVDash::GUI $cmd }
}
proc ::CVDash::GUI::_vmd_keys_changed {} {
    _vmd_keys
    save_prefs
}

proc ::CVDash::GUI::step_frame {d} {
    set m $::CVDash::Core::molid
    if {![::CVDash::Core::_mol_exists $m]} return
    set nf [molinfo $m get numframes]
    if {$nf < 1} return
    set f [molinfo $m get frame]
    switch -- $d {
        start { set f 0 }
        end   { set f [expr {$nf - 1}] }
        default { set f [expr {max(0, min($nf - 1, $f + $d))}] }
    }
    animate goto $f
}

# The same on the distribution: through the frames in the order of their
# values of the first colvar shown.
proc ::CVDash::GUI::step_value {d} {
    variable w
    set f [::CVDash::Plots::step_dist $w.pw.right.nb.dist.c $d]
    if {$f >= 0} { goto_frame $f }
}

# Only the selected plot tab shows its name; the others show their icon.
proc ::CVDash::GUI::_tab_labels {} {
    variable w; variable tabs
    set nb $w.pw.right.nb
    if {![winfo exists $nb]} return
    set cur [$nb select]
    foreach {key title} $tabs {
        if {[$nb tab $nb.$key -image] eq ""} continue
        $nb tab $nb.$key -text [expr {"$nb.$key" eq $cur ? $title : ""}]
    }
}

proc ::CVDash::GUI::_show_hint {key} {
    variable S
    set S(readout) [dict get {
        timeline "click = go to that frame · scroll = zoom · drag = move · double-click = all frames · ← → move the frame"
        dist     "click = the frame with that value · ← → = next lower or higher value · red: current values"
        pair     "click = go to the nearest frame · select two colvars (or components) in the table"
        energy   "the biases selected in their list (or all), and their total · click = go to that frame"
        forces   "the force the biases apply to the selected colvars, or to the atoms · click = go to that frame"
        corr     "click a cell = the two colvars in the 2D plot · Plot options ▸ Show: autocorrelations"
    } $key]
}

# Option row above each plot (without the Plot options panel).
proc ::CVDash::GUI::_build_tab_opts {key o} {
    set V ::CVDash::GUI::S
    switch -- $key {
        timeline {
            ttk::label $o.l1 -text "Layout"
            _combo $o.m ${V}(tl_mode) {auto "Automatic" overlay "One axis" stacked "One axis each"}
            ttk::label $o.l2 -text "Running mean"
            _combo $o.a ${V}(tl_avg) {0 Off 5 "5 frames" 11 "11 frames" 25 "25 frames" 51 "51 frames" 101 "101 frames"}
            ttk::checkbutton $o.r -text "Restraints" -variable ${V}(tl_restraints) -command ::CVDash::GUI::redraw
            pack $o.l1 $o.m $o.l2 $o.a $o.r -side left -padx {0 6}
        }
        dist {
            ttk::label $o.l1 -text "Show"
            _combo $o.s ${V}(dist_show) {density "Probability density" counts "Frames per bin" pmf "Free energy (−kT ln P)"}
            ttk::label $o.l2 -text "Bins"
            _combo $o.b ${V}(dist_bins) {auto Auto 20 20 40 40 60 60 100 100}
            pack $o.l1 $o.s $o.l2 $o.b -side left -padx {0 6}
        }
        pair {
            ttk::label $o.l1 -text "Show"
            _combo $o.s ${V}(pair_show) {points "Points (colour: time)" density "Density" fe "Free energy (−kT ln P)"}
            ttk::checkbutton $o.p -text "Path" -variable ${V}(pair_path) -command ::CVDash::GUI::redraw
            ttk::button $o.sw -text "⇄" -style Toolbutton -takefocus 0 -width 2 \
                -command {set ::CVDash::GUI::S(pair_swap) [expr {!$::CVDash::GUI::S(pair_swap)}]; ::CVDash::GUI::redraw}
            pack $o.l1 $o.s $o.p $o.sw -side left -padx {0 6}
            ::CVDash::Tip::add $o.sw "Swap the axes"
        }
        energy {
            ttk::checkbutton $o.t -text "Total" -variable ${V}(en_total) -command ::CVDash::GUI::redraw
            pack $o.t -side left -padx {0 6}
        }
        forces {
            ttk::label $o.l1 -text "Show"
            _combo $o.s ${V}(fo_show) {colvars "On the colvars" atoms "On the atoms (RMS, largest)"}
            pack $o.l1 $o.s -side left -padx {0 6}
        }
        corr {
            ttk::label $o.l1 -text "Show"
            _combo $o.s ${V}(corr_show) {matrix "Correlation matrix" acf "Autocorrelation and τ"}
            pack $o.l1 $o.s -side left -padx {0 6}
        }
    }
}

proc ::CVDash::GUI::_current_tab {} {
    variable w
    set cur [$w.pw.right.nb select]
    return [lindex [split $cur .] end]
}

proc ::CVDash::GUI::redraw_later {} {
    variable redraw_after
    after cancel $redraw_after
    set redraw_after [after 60 ::CVDash::GUI::redraw]
}

# Redraw once the waiting events are handled: a burst of them (scroll, drag)
# makes one redraw, at once when drawing is fast.
proc ::CVDash::GUI::redraw_idle {} {
    variable redraw_idle
    if {$redraw_idle eq ""} { set redraw_idle [after idle ::CVDash::GUI::redraw] }
}

proc ::CVDash::GUI::redraw {} {
    variable w; variable redraw_idle
    after cancel $redraw_idle
    set redraw_idle ""
    if {![winfo exists $w]} return
    set key [_current_tab]
    set c $w.pw.right.nb.$key.c
    if {[catch {::CVDash::Plots::draw_$key $c} err]} {
        ::CVDash::Plot::empty $c "Plot error" $err
        puts "CVDash) plot error: $::errorInfo"
    }
}

proc ::CVDash::GUI::_tab_changed {} {
    variable S
    set S(tab) [_current_tab]
    _tab_labels
    _opts_show_tab
    _show_hint $S(tab)
    redraw
}

proc ::CVDash::GUI::_hover {key c x y} {
    variable S
    if {[info commands ::CVDash::Plots::hover_$key] eq ""} return
    if {[catch {::CVDash::Plots::hover_$key $c $x $y} txt]} { set txt "" }
    if {$txt eq ""} { _show_hint $key; return }
    set S(readout) $txt
}

# Button 1 on a plot. A plot with a drag_<key> procedure can be dragged: a
# press that moves more than a few pixels is a drag, otherwise a click (on
# release). The others take the click at once.
proc ::CVDash::GUI::_press {key c x y add} {
    variable press
    set press {}
    ::focus $c
    if {[info commands ::CVDash::Plots::drag_$key] eq ""} {
        _click $key $c $x $y $add
        return
    }
    set press [list $key $c $x $y $add 0]
}
proc ::CVDash::GUI::_motion {key c x y} {
    variable press
    if {[llength $press] != 6} return
    lassign $press k pc x0 y0 add moved
    if {$k ne $key} return
    if {!$moved} {
        if {abs($x - $x0) + abs($y - $y0) < 5} return
        set moved 1
        lset press 5 1
        catch {::CVDash::Plots::drag_$key $c start $x0 $y0 $add}
    }
    if {[catch {::CVDash::Plots::drag_$key $c move $x $y $add} err]} { puts "CVDash) drag on the $key plot: $err" }
}
proc ::CVDash::GUI::_release {key c x y} {
    variable press
    set p $press
    set press {}
    if {[llength $p] != 6} return
    lassign $p k pc x0 y0 add moved
    if {$k ne $key} return
    if {$moved} {
        catch {::CVDash::Plots::drag_$key $c end $x $y $add}
    } else {
        _click $key $c $x0 $y0 $add
    }
}
proc ::CVDash::GUI::_wheel {key c x y delta} {
    if {[info commands ::CVDash::Plots::wheel_$key] eq ""} return
    if {[catch {::CVDash::Plots::wheel_$key $c $x $y $delta} err]} { puts "CVDash) scroll on the $key plot: $err" }
}
proc ::CVDash::GUI::_click {key c x y add} {
    if {[info commands ::CVDash::Plots::click_$key] eq ""} return
    if {[catch {::CVDash::Plots::click_$key $c $x $y $add} err]} { puts "CVDash) click on the $key plot: $err" }
}
proc ::CVDash::GUI::zoom_all {} {
    variable S
    set S(win_from) ""; set S(win_to) ""
    redraw
}

#---------------------------------------------------------------------------
# Molecules
#---------------------------------------------------------------------------

proc ::CVDash::GUI::refresh_molecules {} {
    variable S; variable molcombo
    set vals {}
    foreach m [molinfo list] {
        if {[molinfo $m get numatoms] == 0} continue
        lappend vals "$m: [molinfo $m get name]"
    }
    if {$molcombo ne "" && [winfo exists $molcombo]} { $molcombo configure -values $vals }
    set S(molid) $::CVDash::Core::molid
    set S(molname) [expr {[::CVDash::Core::_mol_exists $S(molid)] ? "$S(molid): [molinfo $S(molid) get name]" : ""}]
}

proc ::CVDash::GUI::_mol_chosen {} {
    variable S
    set m [lindex [split $S(molname) :] 0]
    if {$m == $::CVDash::Core::molid} return
    if {[catch {::CVDash::Core::attach $m} err]} {
        refresh_molecules
        _error $err
        return
    }
    config_changed
    series_changed
    set msg "The Colvars module works on molecule $m now: [molinfo $m get numatoms] atoms, [molinfo $m get numframes] frames."
    if {[llength $::CVDash::Core::warnings]} { append msg "  Warning: [join $::CVDash::Core::warnings {; }]" }
    status $msg
}

#---------------------------------------------------------------------------
# The tables
#---------------------------------------------------------------------------

proc ::CVDash::GUI::_fmt {v} {
    if {$v eq ""} { return "" }
    if {[llength $v] > 1} { return "([join [lmap x $v {_fmt $x}] {, }])" }
    if {![string is double -strict $v]} { return $v }
    if {$v == 0} { return 0 }
    set a [expr {abs($v)}]
    if {$a >= 1e5 || $a < 1e-3} { return [format %.3g $v] }
    if {$a >= 100} { return [format %.1f $v] }
    return [format %.4g $v]
}

# Rebuild the tables: the colvars (vectors with their components, then the
# imported columns) and the biases; the selection is kept.
proc ::CVDash::GUI::populate {} {
    variable cvtree; variable btree; variable last_sel
    if {![winfo exists $cvtree]} return
    set sel [$cvtree selection]
    set bsel [$btree selection]
    set open {}
    foreach it [$cvtree children {}] { if {[$cvtree item $it -open]} { lappend open $it } }
    $cvtree delete [$cvtree children {}]
    $btree delete [$btree children {}]
    set k 0
    foreach c [::CVDash::Core::colvars] {
        if {[catch {::CVDash::Core::colvar_info $c} ci]} continue
        set col [::CVDash::Cmap::vmd_color $k]
        $cvtree tag configure col$k -image [_swatch $col]
        $cvtree insert {} end -id c:$c -text " $c" -tags [list col$k colvar] -open [expr {"c:$c" in $open}]
        set dim [dict get $ci dim]
        if {$dim > 1} {
            for {set i 1} {$i <= $dim} {incr i} {
                $cvtree insert c:$c end -id k:$c:$i -text " $c\[$i\]" -tags comp
            }
        }
        incr k
    }
    # colvars and biases of the configuration the module could not build
    $cvtree tag configure failed -foreground #9ca3af
    $btree tag configure failed -foreground #9ca3af
    foreach f [::CVDash::Core::failed] {
        lassign $f kind name msg
        if {$kind eq "colvar" && ![$cvtree exists c:$name]} {
            $cvtree insert {} end -id c:$name -text " $name" -tags failed -values [list "not built" "" ""]
        } elseif {$kind eq "bias" && ![$btree exists b:$name]} {
            $btree insert {} end -id b:$name -text " $name" -tags failed -values [list "not built" "" ""]
        }
    }
    foreach e [::CVDash::Core::imports] {
        set tag [dict get $e tag]
        $cvtree insert {} end -id i:$tag -text " $tag (imported)" -tags imported -open [expr {"i:$tag" in $open}]
        foreach nm [dict get $e names] {
            $cvtree insert i:$tag end -id [list x:traj:$tag:$nm] -text " $nm" -tags impcol
        }
    }
    $cvtree tag configure imported -foreground #6b7280
    set k 0
    foreach b [::CVDash::Core::biases] {
        if {[catch {::CVDash::Core::bias_info $b} bi]} continue
        $btree tag configure col$k -image [_swatch [::CVDash::Cmap::vmd_color $k]]
        $btree insert {} end -id b:$b -text " $b" -tags [list col$k] \
            -values [list [dict get $bi type] "" [join [dict get $bi colvars] " "]]
        incr k
    }
    set keep [lmap it $sel {expr {[$cvtree exists $it] ? $it : [continue]}}]
    if {[llength $keep]} { $cvtree selection set $keep }
    set keep [lmap it $bsel {expr {[$btree exists $it] ? $it : [continue]}}]
    if {[llength $keep]} { $btree selection set $keep }
    _biases_title
    # (the same rows as before: _selection_changed has nothing to draw)
    if {[list [$cvtree selection] [$btree selection]] ne $last_sel} { set last_sel "" }
    _relevant
    update_stats
    update_now
}

# A small square of a colour (the rows' marks).
proc ::CVDash::GUI::_swatch {col} {
    variable swatches
    if {[info exists swatches($col)] && $swatches($col) in [image names]} { return $swatches($col) }
    set img [image create photo -width 10 -height 10]
    $img put $col -to 1 1 9 9
    set swatches($col) $img
}

# Mean and SD of the series in the colvar table: at once for 50 ms, then
# the other rows ("…") a few at a time.
proc ::CVDash::GUI::update_stats {} {
    variable cvtree; variable S; variable stats_after
    after cancel $stats_after
    if {![winfo exists $cvtree] || !$S(show_stats)} return
    _stats_step [concat [$cvtree children {}] [concat {*}[lmap p [$cvtree children {}] {$cvtree children $p}]]] 1
}
proc ::CVDash::GUI::_stats_step {items {first 0}} {
    variable cvtree; variable stats_after
    after cancel $stats_after
    if {![winfo exists $cvtree]} return
    set t0 [clock milliseconds]
    set k 0
    foreach it $items {
        if {$k && [clock milliseconds] - $t0 >= 50} {
            set items [lrange $items $k end]
            if {$first} {
                foreach x $items { if {[_column_of_item $x] ne ""} { $cvtree set $x mean "…"; $cvtree set $x sd "…" } }
            }
            set stats_after [after 5 [list ::CVDash::GUI::_stats_step $items]]
            return
        }
        incr k
        set id [_column_of_item $it]
        set mean ""; set sd ""
        if {$id ne "" && ![catch {::CVDash::Core::stats $id 0} st] && [dict get $st n] > 0} {
            set mean [_fmt [dict get $st mean]]; set sd [_fmt [dict get $st sd]]
        }
        $cvtree set $it mean $mean
        $cvtree set $it sd $sd
    }
}

proc ::CVDash::GUI::_stats_visible {} {
    _tree_columns
    panels_changed
    update_stats
}

# The series column of a table row ("" for a vector's own row).
proc ::CVDash::GUI::_column_of_item {it} {
    switch -glob -- $it {
        c:* {
            set c [string range $it 2 end]
            if {[catch {::CVDash::Core::colvar_info $c} ci] || [dict get $ci dim] != 1} { return "" }
            return $c
        }
        k:* {
            regexp {^k:(.*):(\d+)$} $it -> c i
            return "$c\[$i\]"
        }
        x:* { return [string range $it 2 end] }
    }
    return ""
}

proc ::CVDash::GUI::_mol_frame {} {
    set m $::CVDash::Core::molid
    expr {[::CVDash::Core::_mol_exists $m] ? [list $m [molinfo $m get frame]] : ""}
}

# The values at VMD's current frame, in the tables: from the series (S
# series_values), unless F5 recomputed this frame.
proc ::CVDash::GUI::update_now {} {
    variable cvtree; variable btree; variable S; variable live
    if {![winfo exists $cvtree]} return
    if {$live ne "" && $live ne [_mol_frame]} { set live "" }
    if {[catch {::CVDash::Core::now [expr {$S(series_values) && $live eq ""}]} now]} {
        set S(totals) "The module could not be updated: $now"
        status $S(totals)
        return
    }
    dict for {c v} [dict get $now colvars] {
        if {![$cvtree exists c:$c]} continue
        if {[llength $v] > 1} {
            $cvtree set c:$c now ""
            set i 1
            foreach x $v {
                if {[$cvtree exists k:$c:$i]} { $cvtree set k:$c:$i now [_fmt $x] }
                incr i
            }
        } else {
            $cvtree set c:$c now [_fmt $v]
        }
    }
    set f [dict get $now frame]
    foreach e [::CVDash::Core::imports] {
        foreach nm [dict get $e names] {
            set it [list x:traj:[dict get $e tag]:$nm]
            if {[$cvtree exists $it] && $f >= 0} { $cvtree set $it now [_fmt [lindex [dict get $e data $nm] $f]] }
        }
    }
    dict for {b e} [dict get $now biases] {
        if {[$btree exists b:$b]} { $btree set b:$b energy [_fmt $e] }
    }
    set t ""
    if {[llength [::CVDash::Core::biases]]} {
        set eu [::CVDash::Core::unit_of energy]
        set t "Bias energy [_fmt [dict get $now energy]] $eu"
        set fr [dict get $now forces]
        if {[llength $fr] == 3} {
            lassign $fr rms mx id
            append t "; atomic forces RMS [_fmt $rms], largest [_fmt $mx] (atom index $id) $eu/[::CVDash::Core::unit_of length]"
        } elseif {[llength $fr] == 2 && [lindex $fr 0] ne ""} {
            append t "; atomic forces RMS [_fmt [lindex $fr 0]], largest [_fmt [lindex $fr 1]] $eu/[::CVDash::Core::unit_of length]"
        }
    }
    set S(totals) $t
    set S(context) "[expr {$f >= 0 ? "Frame $f  ·  " : ""}][dict get $::CVDash::GUI::units_names [::CVDash::Core::units]]"
}

# The selection: colvars, series columns, biases.
proc ::CVDash::GUI::selected_colvars {} {
    variable cvtree
    if {$cvtree eq "" || ![winfo exists $cvtree]} { return {} }
    set out {}
    foreach it [$cvtree selection] {
        if {[string match c:* $it]} { set c [string range $it 2 end] } elseif {[regexp {^k:(.*):\d+$} $it -> c]} {} else continue
        if {$c ni $out} { lappend out $c }
    }
    return $out
}
proc ::CVDash::GUI::selected_columns {} {
    variable cvtree
    if {$cvtree eq "" || ![winfo exists $cvtree]} { return {} }
    set out {}
    set comps {}
    foreach it [$cvtree selection] { if {[regexp {^k:(.*):\d+$} $it -> c]} { lappend comps $c } }
    foreach it [$cvtree selection] {
        switch -glob -- $it {
            c:* {
                set c [string range $it 2 end]
                if {$c in $comps} continue
                foreach id [::CVDash::Core::columns_of [list $c]] { if {$id ni $out} { lappend out $id } }
            }
            k:* - x:* {
                set id [_column_of_item $it]
                if {$id ne "" && $id ni $out} { lappend out $id }
            }
            i:* {
                foreach ch [$cvtree children $it] { set id [_column_of_item $ch]; if {$id ni $out} { lappend out $id } }
            }
        }
    }
    return $out
}
proc ::CVDash::GUI::selected_biases {} {
    variable btree
    if {$btree eq "" || ![winfo exists $btree]} { return {} }
    lmap it [$btree selection] {string range $it 2 end}
}
# The components (from 0) chosen in vector colvars: {colvar {i ...} ...}.
proc ::CVDash::GUI::_selected_comps {} {
    variable cvtree
    set out {}
    foreach it [$cvtree selection] {
        if {[regexp {^k:(.*):(\d+)$} $it -> c i]} { dict lappend out $c [expr {$i - 1}] }
    }
    return $out
}

# Select the rows of series columns (from a plot).
proc ::CVDash::GUI::select_columns {ids} {
    variable cvtree
    set items {}
    foreach id $ids {
        if {[string match traj:* $id]} {
            lappend items [list x:$id]
        } elseif {[regexp {^(.*)\[(\d+)\]$} $id -> c i]} {
            $cvtree item c:$c -open 1
            lappend items k:$c:$i
        } else {
            lappend items c:$id
        }
    }
    set items [lmap it $items {expr {[$cvtree exists $it] ? $it : [continue]}}]
    $cvtree selection set $items
    if {[llength $items]} { $cvtree see [lindex $items 0] }
}
proc ::CVDash::GUI::select_colvars {names} {
    variable cvtree
    set items [lmap c $names {expr {[$cvtree exists c:$c] ? "c:$c" : [continue]}}]
    $cvtree selection set $items
}

proc ::CVDash::GUI::_on_select {} {
    variable sel_after
    after cancel $sel_after
    set sel_after [after 40 ::CVDash::GUI::_selection_changed]
}
proc ::CVDash::GUI::_selection_changed {} {
    variable cvtree; variable btree; variable last_sel; variable tau_after
    after cancel $tau_after
    set cvs [selected_colvars]
    set ids [selected_columns]
    set nb [lmap f [::CVDash::Core::failed] {expr {[lindex $f 1] in [concat $cvs [selected_biases]] ? $f : [continue]}}]
    if {[llength $nb]} {
        lassign [lindex $nb 0] kind name msg
        status "$name is in the configuration but was not built by the Colvars module: $msg (edit it to fix it)."
    } elseif {[llength $ids] == 1} {
        set id [lindex $ids 0]
        # (what takes time comes once the plots are drawn, if the row is
        # still selected and nothing else was said meanwhile)
        set slow [expr {![catch {::CVDash::Core::tau_slow $id} slow] && $slow}]
        status [_column_summary $id $slow]
        if {$slow} {
            set tau_after [after idle [list ::CVDash::GUI::_tau_later $id $::CVDash::GUI::S(status) $::CVDash::Core::aserial]]
        }
    } elseif {[llength $cvs] > 1} {
        status "[llength $cvs] colvars selected."
    }
    # (the tables filled again select the same rows: nothing new to draw)
    set sel [list [$cvtree selection] [$btree selection]]
    if {$sel eq $last_sel} return
    set last_sel $sel
    ::CVDash::Viz::set_targets $cvs [selected_biases] [_selected_comps]
    _relevant
    redraw
}

# The statistics of a column, for the status line; part: without the
# autocorrelation time.
proc ::CVDash::GUI::_column_summary {id part} {
    set m [::CVDash::Core::meta_or_info $id]
    set t "[dict get $m label]"
    if {![catch {::CVDash::Core::stats $id [expr {$part ? "range" : 1}]} st] && [dict get $st n] > 0} {
        set u [dict get $m unit]
        append t [format ": mean %s, SD %s, from %s to %s%s; autocorrelation time " \
            [_fmt [dict get $st mean]] [_fmt [dict get $st sd]] [_fmt [dict get $st min]] [_fmt [dict get $st max]] \
            [expr {$u ne "" ? " $u" : ""}]]
        if {$part} {
            append t "…"
        } else {
            append t [format "%s frames, %d effective samples" [_fmt [expr {[dict get $st tau] * [dict get $::CVDash::Core::analysis step]}]] \
                [expr {int([dict get $st neff])}]]
        }
        if {[dict get $st periodic]} { append t " (circular statistics)" }
    }
    return [expr {[string index $t end] eq "…" ? $t : "$t."}]
}
proc ::CVDash::GUI::_tau_later {id said aserial {now 0}} {
    variable S; variable w; variable tau_after
    if {![winfo exists $w] || $S(status) ne $said || $::CVDash::Core::aserial != $aserial} return
    if {!$now} {
        # (the display is up to date; going through the rows is not slowed)
        set tau_after [after 100 [list ::CVDash::GUI::_tau_later $id $said $aserial 1]]
        return
    }
    status [_column_summary $id 0]
}

proc ::CVDash::GUI::_tree_menu {kind t x y X Y} {
    set it [$t identify item $x $y]
    if {$it ne "" && $it ni [$t selection]} { $t selection set [list $it] }
    set m $t.menu
    destroy $m
    menu $m -tearoff 0
    if {$kind eq "colvar"} {
        set cvs [selected_colvars]
        _menu_add $m command "New colvar…" -icon new_cv -command {::CVDash::GUI::act new_cv}
        if {[llength $cvs]} {
            _menu_add $m command "Edit…" -icon edit -command {::CVDash::GUI::act edit}
            _menu_add $m command "Duplicate" -icon duplicate -command ::CVDash::GUI::duplicate_selected
            _menu_add $m command "Delete" -icon delete -command ::CVDash::GUI::delete_selected
            $m add separator
            $m add command -label "Restrain here (harmonic, at the current value)" -command ::CVDash::GUI::restrain_selected
            $m add command -label "New bias on it…" -command {::CVDash::GUI::edit new bias}
            $m add separator
            $m add command -label "Focus in 3D" -command {::CVDash::GUI::act focus}
            $m add checkbutton -label "Show its atoms" -variable ::CVDash::Viz::O(atoms) -command ::CVDash::GUI::viz_changed
            $m add checkbutton -label "Show its gradient" -variable ::CVDash::Viz::O(grads) -command ::CVDash::GUI::viz_changed
            $m add command -label "Animate it (along its gradient)" -command ::CVDash::GUI::animate_gradient
            $m add separator
            $m add command -label "Copy its configuration" -command ::CVDash::GUI::copy_selected
            $m add command -label "Print its values to the console" -command ::CVDash::GUI::print_selected
        }
        set x [lsearch -inline -glob [$t selection] i:*]
        if {$x ne ""} {
            $m add separator
            $m add command -label "Remove the imported series" -command [list ::CVDash::GUI::remove_import [string range $x 2 end]]
        }
    } else {
        _menu_add $m command "New bias…" -icon new_bias -command {::CVDash::GUI::act new_bias}
        if {[llength [selected_biases]]} {
            _menu_add $m command "Edit…" -icon edit -command {::CVDash::GUI::edit selected_biases}
            _menu_add $m command "Delete" -icon delete -command ::CVDash::GUI::delete_selected_biases
            $m add separator
            $m add checkbutton -label "Show its forces in 3D" -variable ::CVDash::Viz::O(forces) -command ::CVDash::GUI::viz_changed
            $m add command -label "Copy its configuration" -command ::CVDash::GUI::copy_selected
        }
    }
    ::CVDash::Theme::style_tree $m
    tk_popup $m $X $Y
}

# The "New" menus of the tables: templates, and automatic colvars.
proc ::CVDash::GUI::_new_menu {button kind} {
    set m $button.menu
    destroy $m
    menu $m -tearoff 0
    if {$kind eq "colvar"} {
        $m add command -label "Describe it to the AI assistant…" -command {::CVDash::GUI::edit assistant colvar}
        $m add command -label "Colvar from a template…" -command {::CVDash::GUI::edit templates colvar}
        menu $m.tpl -tearoff 0
        $m add cascade -label "Template" -menu $m.tpl
        foreach name [dict keys [::CVDash::Config::templates colvar]] {
            $m.tpl add command -label $name -command [list ::CVDash::GUI::edit template colvar $name]
        }
        $m add separator
        $m add command -label "Colvars of the protein and nucleic acids" -command {::CVDash::GUI::auto protein}
        $m add command -label "Colvars of VMD's labels" -command {::CVDash::GUI::auto labels}
        $m add command -label "Import colvars.traj files…" -command {::CVDash::GUI::act import_traj}
    } else {
        $m add command -label "Describe it to the AI assistant…" -command {::CVDash::GUI::edit assistant bias}
        $m add command -label "Harmonic restraint on the selected colvars (here)" -command ::CVDash::GUI::restrain_selected
        $m add command -label "Bias in the editor…" -command {::CVDash::GUI::edit new bias}
        menu $m.tpl -tearoff 0
        $m add cascade -label "Template" -menu $m.tpl
        foreach name [dict keys [::CVDash::Config::templates bias]] {
            $m.tpl add command -label $name -command [list ::CVDash::GUI::edit template bias $name]
        }
    }
    ::CVDash::Theme::style_tree $m
    tk_popup $m [winfo rootx $button] [expr {[winfo rooty $button] + [winfo height $button]}]
}

#---------------------------------------------------------------------------
# Changes of the configuration and of the series
#---------------------------------------------------------------------------

# After the configuration changed (from the window, the editor or a
# script): the tables, the 3D view, and the series again when asked.
proc ::CVDash::GUI::config_changed {{recompute 1}} {
    variable S; variable w
    if {![winfo exists $w]} return
    catch {::CVDash::Core::sync}
    set S(units) [::CVDash::Core::units]
    set v [::CVDash::Core::version]
    set S(version_label) [expr {$v eq "" ? "No Colvars module." : "Colvars $v in VMD [vmdinfo version]."}]
    refresh_molecules
    populate
    ::CVDash::Plots::invalidate
    ::CVDash::Viz::set_targets [selected_colvars] [selected_biases] [_selected_comps]
    set S(summary) [::CVDash::Core::summary]
    _series_summary
    if {$recompute && $S(auto_compute) && [llength [::CVDash::Core::colvars]]} {
        compute_later
    }
    redraw
}

# After new series (computed, loaded or imported).
proc ::CVDash::GUI::series_changed {} {
    variable w; variable S; variable live
    if {![winfo exists $w]} return
    set live ""
    # the frames and time per frame of the series in Options (they may come
    # from a script: cvdash -dt 2.0), so that the window keeps them
    if {[::CVDash::Core::has_data]} {
        foreach k {first last step dt} { set S($k) [dict get $::CVDash::Core::analysis $k] }
    }
    ::CVDash::Plots::invalidate
    populate
    _series_summary
    redraw
}

proc ::CVDash::GUI::_series_summary {} {
    variable S
    if {![::CVDash::Core::has_data]} {
        set S(series_summary) [expr {[llength [::CVDash::Core::colvars]] ? "No series yet: press Compute." : "No colvars yet."}]
        return
    }
    set a $::CVDash::Core::analysis
    set n [llength [dict get $a frames]]
    set t [format "%d frames (%d to %d every %d), %d columns, in %.2f s." $n [lindex [dict get $a frames] 0] \
        [lindex [dict get $a frames] end] [dict get $a step] [llength [dict get $a ids]] [dict get $a seconds]]
    if {[::CVDash::Core::stale]} { append t " The configuration has changed since: Compute." }
    if {[llength [dict get $a nonfinite]]} { append t " Missing at some frames (not a number): [join [dict get $a nonfinite] {, }]." }
    set S(series_summary) $t
}

# F5: the module computes the current frame again (atoms may have been
# moved), and the tables show its values until the frame changes.
proc ::CVDash::GUI::refresh_all {} {
    variable live
    catch {::CVDash::Core::sync}
    set ::CVDash::Core::synced {}
    set live [_mol_frame]
    config_changed 0
    set t [::CVDash::Core::summary]
    if {$live ne ""} { append t " Frame [lindex $live 1] was recomputed." }
    status $t
}

#---------------------------------------------------------------------------
# Computing the series
#---------------------------------------------------------------------------

proc ::CVDash::GUI::compute_later {} {
    variable compute_after
    after cancel $compute_after
    set compute_after [after 300 {::CVDash::GUI::compute 1}]
}

proc ::CVDash::GUI::_progress {frac msg} {
    variable S; variable last_progress
    set now [clock milliseconds]
    if {$frac < 1.0 && $now - $last_progress < 200} return
    set last_progress $now
    set S(progress) [expr {100.0 * $frac}]
    set S(status) "$msg…"
}

proc ::CVDash::GUI::_busy {on {what "The series are being computed"}} {
    variable w; variable S; variable busy_what
    set S(busy) $on
    set busy_what [expr {$on ? $what : ""}]
    set run [expr {$on ? "normal" : "disabled"}]
    if {[winfo exists $w.tb.cancel]} { $w.tb.cancel configure -state $run }
    catch {$w.menu.ana entryconfigure Cancel -state $run}
    _draw_progress
}

# Compute the series (in the background). auto: started by a change,
# quietly when there is nothing to compute.
proc ::CVDash::GUI::compute {{auto 0}} {
    variable S; variable job_token; variable export_job
    if {$export_job ne ""} {
        # (new series would stop the export anyway)
        if {$auto} { compute_later; return }
        set files [_export_stop]
        status "Export cancelled[expr {[llength $files] ? " (written: [_file_list $files])" : ""}]."
    }
    ::CVDash::Core::cancel_job
    set m $::CVDash::Core::molid
    if {![::CVDash::Core::_mol_exists $m]} { if {!$auto} { _error "Load a molecule first." }; return }
    if {![llength [::CVDash::Core::colvars]]} { if {!$auto} { _error "Define colvars first (Variables ▸ New)." }; return }
    if {[molinfo $m get numframes] < 1} { if {!$auto} { _error "Molecule $m has no frames." }; return }
    foreach k {first last step} { set S($k) [string trim $S($k)] }
    if {[catch {::CVDash::Core::prepare $S(first) $S(last) $S(step) [_dt]} job]} {
        _busy 0
        if {$auto} { status "The series were not computed: $job" } else { _error "The series were not computed:\n$job" }
        return
    }
    ::CVDash::Core::start_job $job
    set tok [incr job_token]
    _busy 1
    set S(progress) 0
    status "Computing [llength [::CVDash::Core::colvars]] colvars and [llength [::CVDash::Core::biases]] biases over [llength [dict get $job frames]] frames…"
    after 1 [list ::CVDash::GUI::_job_step $tok]
}

proc ::CVDash::GUI::_job_step {tok} {
    variable job_token; variable S
    if {$tok != $job_token} return
    set j [::CVDash::Core::current_job]
    if {$j eq ""} {
        # cancelled (by Cancel, or a change of the configuration)
        _busy 0
        set S(progress) 0
        return
    }
    if {[catch {::CVDash::Core::advance $j 50} j]} {
        ::CVDash::Core::end_job
        catch {::CVDash::Core::sync_frame}
        _busy 0
        set S(progress) 0
        status "The series were not computed; the previous ones are kept."
        _error "The series were not computed:\n$j"
        return
    }
    if {![::CVDash::Core::job_done $j]} {
        ::CVDash::Core::start_job $j
        _progress [::CVDash::Core::job_fraction $j] "Computing the series: frame [lindex [dict get $j frames] [dict get $j k]]"
        after 1 [list ::CVDash::GUI::_job_step $tok]
        return
    }
    ::CVDash::Core::end_job
    catch {::CVDash::Core::sync_frame}
    _busy 0
    set S(progress) 0
    if {[catch {::CVDash::Core::finish $j} res]} {
        status "The series were not computed; the previous ones are kept."
        _error $res
        return
    }
    ::CVDash::Core::publish $res
    series_changed
    status [format "Series of %d colvars and %d biases over %d frames, in %.2f s." [llength [::CVDash::Core::colvars]] \
        [llength [::CVDash::Core::biases]] [llength [dict get $res frames]] [dict get $res seconds]]
}

proc ::CVDash::GUI::cancel {} {
    variable S
    if {$::CVDash::Movie::running} { set ::CVDash::Movie::cancel 1; return }
    if {$::CVDash::GUI::export_job ne ""} {
        set files [_export_stop]
        status "Export cancelled[expr {[llength $files] ? "; written before: [_file_list $files]" : ""}]."
        return
    }
    if {[::CVDash::Core::current_job] ne ""} {
        ::CVDash::Core::cancel_job
        status "Cancelled; the previous series are kept."
    }
}

proc ::CVDash::GUI::_dt {} {
    variable S
    set v [string trim $S(dt)]
    if {$v eq ""} { return 0 }
    return $v
}
proc ::CVDash::GUI::_dt_changed {} {
    variable S
    set v [_dt]
    if {![::CVDash::_finite $v] || $v < 0} { set S(dt) 0; status "Time per frame: a number ≥ 0 (ps); 0 for frame numbers."; return }
    catch {::CVDash::Core::set_dt $v}
    if {$v > 0 && $S(x_axis) eq "frame"} { set S(x_axis) time }
    redraw
}

#---------------------------------------------------------------------------
# Actions on colvars and biases
#---------------------------------------------------------------------------

# The editor: selected (colvars and biases selected, or nothing: all),
# selected_biases, all, new colvar|bias, assistant colvar|bias (its tab),
# templates colvar (the list of templates), template category name.
proc ::CVDash::GUI::edit {what args} {
    if {[catch {::CVDash::Core::ensure} err]} { _error $err; return }
    switch -- $what {
        selected {
            set names [concat [selected_colvars] [selected_biases]]
            if {![llength $names]} { ::CVDash::Editor::open all; return }
            ::CVDash::Editor::open objects $names
        }
        selected_colvars {
            set names [selected_colvars]
            if {![llength $names]} { status "Select colvars in the table first (the whole configuration: Edit ▸ Edit the whole configuration)."; return }
            ::CVDash::Editor::open objects $names
        }
        selected_biases {
            set names [selected_biases]
            if {![llength $names]} { status "Select biases in the table first."; return }
            ::CVDash::Editor::open objects $names
        }
        all { ::CVDash::Editor::open all }
        new - assistant - templates {
            set kind [lindex $args 0]
            if {$kind eq "bias"} {
                ::CVDash::Editor::open new bias [_new_bias_text]
            } else {
                ::CVDash::Editor::open new colvar [::CVDash::Config::new_colvar_text "" [concat [::CVDash::Core::colvars] [::CVDash::Core::biases]]]
            }
            # the assistant beside a new colvar; asked for: ready to type in
            if {$what eq "assistant" || ($what eq "new" && $kind ne "bias")} { ::CVDash::Editor::show_assistant [expr {$what eq "assistant"}] }
        }
        template {
            lassign $args cat name
            ::CVDash::Editor::open new $cat [dict get [::CVDash::Config::templates $cat] $name]
        }
    }
}

# A harmonic restraint on the selected colvars (or the first), centred on
# their values at the current frame.
proc ::CVDash::GUI::_new_bias_text {} {
    set cvs [selected_colvars]
    if {![llength $cvs]} { set cvs [lrange [::CVDash::Core::colvars] 0 0] }
    if {![llength $cvs]} { return "harmonic \{\n    colvars myColvar\n    centers 0.0\n    forceConstant 10.0\n\}" }
    catch {::CVDash::Core::sync_frame}
    ::CVDash::Config::harmonic_text $cvs [lmap c $cvs {cv colvar $c value}]
}

proc ::CVDash::GUI::restrain_selected {} {
    set cvs [selected_colvars]
    if {![llength $cvs]} { status "Select colvars in the table first."; return }
    if {[catch {::CVDash::_api_restrain {*}$cvs} r]} { _error [string map {"cvdash restrain: " ""} $r]; return }
    status "Restraint $r on [join $cvs {, }], at their values at frame [molinfo $::CVDash::Core::molid get frame]."
}

proc ::CVDash::GUI::_confirm {msg {detail ""}} {
    variable w
    expr {[tk_messageBox -parent $w -icon question -type okcancel -title "Colvars Dashboard" -message $msg -detail $detail] eq "ok"}
}

proc ::CVDash::GUI::delete_selected {} {
    variable cvtree
    set names [selected_colvars]
    set imported [lmap it [$cvtree selection] {expr {[string match i:* $it] ? [string range $it 2 end] : [continue]}}]
    foreach tag $imported { remove_import $tag }
    if {[llength $imported] && ![llength $names]} return
    if {![llength $names]} { status "Select colvars in the table first."; return }
    set deps {}
    foreach c $names { foreach b [::CVDash::Core::biases_of $c] { if {$b ni $deps} { lappend deps $b } } }
    set detail [expr {[llength $deps] ? "Their biases go with them: [join $deps {, }]." : ""}]
    if {![_confirm "Delete [join $names {, }]?" $detail]} return
    if {[catch {::CVDash::Core::delete $names} err]} { _error $err; return }
    config_changed
    status "Deleted: [join [concat $names $deps] {, }]."
}
proc ::CVDash::GUI::delete_selected_biases {} {
    set names [selected_biases]
    if {![llength $names]} { status "Select biases in the table first."; return }
    if {![_confirm "Delete [join $names {, }]?"]} return
    if {[catch {::CVDash::Core::delete $names} err]} { _error $err; return }
    config_changed
    status "Deleted: [join $names {, }]."
}
proc ::CVDash::GUI::delete_selected_any {t} {
    variable btree
    if {$t eq $btree} { delete_selected_biases } else { delete_selected }
}

proc ::CVDash::GUI::duplicate_selected {} {
    set names [concat [selected_colvars] [selected_biases]]
    if {![llength $names]} { status "Select colvars or biases first."; return }
    if {[catch {::CVDash::Core::duplicate $names} r]} { _error $r; return }
    config_changed
    select_colvars $r
    status "Copies: [join $r {, }]."
}

# The configuration of the selection on the clipboard (as text: it can be
# pasted into a configuration file, the editor, or another VMD).
proc ::CVDash::GUI::copy_selected {} {
    variable w
    set t ""
    foreach c [selected_colvars] { append t [::CVDash::Core::object_text colvar $c] \n\n }
    foreach b [selected_biases] { append t [::CVDash::Core::object_text bias $b] \n\n }
    if {$t eq ""} { status "Select colvars or biases first."; return }
    clipboard clear -displayof $w
    clipboard append -displayof $w [string trimright $t]\n
    status "The configuration of the selection is on the clipboard."
}
# Paste configuration text from the clipboard: names that exist get ~1 ...
proc ::CVDash::GUI::paste_config {} {
    variable w
    if {[catch {clipboard get -displayof $w} t] || [string trim $t] eq ""} { status "The clipboard holds no text."; return }
    if {[catch {::CVDash::Config::split_config $t} parts]} { _error "The clipboard does not hold a Colvars configuration:\n$parts"; return }
    lassign $parts g b
    set taken [concat [::CVDash::Core::colvars] [::CVDash::Core::biases]]
    set text ""
    foreach blk $b {
        if {[dict get $blk name] ne "" && [dict get $blk name] in $taken} {
            set nn [::CVDash::Config::unique_name [dict get $blk name] $taken]
            set blk [::CVDash::Config::rename_block $blk $nn]
        }
        lappend taken [dict get $blk name]
        append text [dict get $blk text] \n\n
    }
    if {[catch {::CVDash::Core::apply $text} r]} { _error $r; return }
    config_changed
    status "Pasted: [join $r {, }]."
}

proc ::CVDash::GUI::print_selected {} {
    foreach id [selected_columns] {
        catch {puts "CVDash) $id: [::CVDash::_api_stats $id]"}
    }
}

proc ::CVDash::GUI::auto {what} {
    if {[catch {::CVDash::_api_auto $what} r]} { _error [string map {"cvdash auto: " ""} $r]; return }
    status "New colvars: [join $r {, }]."
    select_colvars $r
}

proc ::CVDash::GUI::reset_module {} {
    if {![_confirm "Delete every colvar and bias?" "The configuration is lost unless it was saved; the series are cleared."]} return
    ::CVDash::Core::reset
    config_changed
    series_changed
    status "Every colvar and bias was deleted."
}

proc ::CVDash::GUI::_units_chosen {} {
    variable S
    set u $S(units)
    if {$u eq [::CVDash::Core::units]} return
    if {[llength [::CVDash::Core::colvars]]} {
        if {![_confirm "Read the configuration in $u units?" \
            "Every length, energy and force constant of the configuration is then read in the new units: check them."]} {
            set S(units) [::CVDash::Core::units]
            return
        }
    }
    if {[catch {::CVDash::Core::units $u} err]} {
        set S(units) [::CVDash::Core::units]
        _error $err
        return
    }
    config_changed
    status "Units: $u."
}

proc ::CVDash::GUI::_track_changed {} {
    variable S
    save_prefs
    if {$S(track_frame)} { _frame_changed }
}
proc ::CVDash::GUI::_source_changed {} {
    save_prefs
    update_now
}

#---------------------------------------------------------------------------
# Frame tracking
#---------------------------------------------------------------------------

proc ::CVDash::GUI::_install_traces {} {
    _remove_traces
    catch {trace remove variable ::vmd_initialize_structure write ::CVDash::GUI::_mol_trace}
    catch {trace remove variable ::vmd_trajectory_read write ::CVDash::GUI::_traj_trace}
    trace add variable ::vmd_frame write ::CVDash::GUI::_frame_trace
    trace add variable ::vmd_initialize_structure write ::CVDash::GUI::_mol_trace
    trace add variable ::vmd_trajectory_read write ::CVDash::GUI::_traj_trace
}
proc ::CVDash::GUI::_remove_traces {} {
    catch {trace remove variable ::vmd_frame write ::CVDash::GUI::_frame_trace}
}

# Frame changes: the tables and the plots' markers are refreshed at most
# every refresh_interval ms (the 3D view follows every frame by itself).
proc ::CVDash::GUI::_frame_trace {name1 name2 op} {
    variable refresh_after; variable last_refresh; variable refresh_interval; variable S
    if {$name2 ne "" && $name2 != $::CVDash::Core::molid} return
    if {!$S(track_frame) || $refresh_after ne ""} return
    set wait [expr {max(0, $last_refresh + $refresh_interval - [clock milliseconds])}]
    set refresh_after [after $wait ::CVDash::GUI::_frame_changed]
}

proc ::CVDash::GUI::_frame_changed {} {
    variable w; variable refresh_after; variable last_refresh
    set refresh_after ""
    if {![winfo exists $w]} return
    update_now
    set key [_current_tab]
    if {$key in {timeline energy forces} && [::CVDash::Plots::follow_frame]} {
        redraw
    } elseif {[info commands ::CVDash::Plots::cursor_$key] ne ""} {
        catch {::CVDash::Plots::cursor_$key $w.pw.right.nb.$key.c}
    }
    # (from the end: slow colvars leave time for the window)
    set last_refresh [clock milliseconds]
}

proc ::CVDash::GUI::_mol_trace {name1 name2 op} {
    after cancel ::CVDash::GUI::_mol_changed
    after idle ::CVDash::GUI::_mol_changed
}
proc ::CVDash::GUI::_mol_changed {} {
    set m $::CVDash::Core::molid
    if {$m >= 0 && ![::CVDash::Core::_mol_exists $m]} {
        ::CVDash::Core::cancel_job
        set ::CVDash::Core::analysis {}
        set ::CVDash::Core::ext {}
        ::CVDash::Core::_forget_stats
        ::CVDash::Core::sync
        status "The molecule of the Colvars module was deleted. Its configuration is kept: choose a molecule to attach it to, or save it."
        config_changed 0
        series_changed
        return
    }
    if {$m < 0 && [::CVDash::Core::_mol_exists [molinfo top]]} {
        catch {::CVDash::Core::attach [molinfo top]}
        config_changed 0
    }
    refresh_molecules
}

# New frames read into the molecule: the series again (when automatic).
proc ::CVDash::GUI::_traj_trace {name1 name2 op} {
    variable S
    if {$name2 ne "" && $name2 == $::CVDash::Core::molid && $S(auto_compute) && [llength [::CVDash::Core::colvars]]} {
        compute_later
    }
}

#---------------------------------------------------------------------------
# 3D actions
#---------------------------------------------------------------------------

proc ::CVDash::GUI::viz_changed {} {
    set O [array get ::CVDash::Viz::O]
    foreach k {atom_radius arrow_radius rot_scale} def {0.5 0.3 1.0} {
        if {![::CVDash::_finite $::CVDash::Viz::O($k)] || $::CVDash::Viz::O($k) <= 0} { set ::CVDash::Viz::O($k) $def }
    }
    if {![::CVDash::_finite $::CVDash::Viz::O(grad_norm)] || $::CVDash::Viz::O(grad_norm) <= 0} { set ::CVDash::Viz::O(grad_norm) 5.0 }
    if {![::CVDash::_finite $::CVDash::Viz::O(grad_scale)] || $::CVDash::Viz::O(grad_scale) <= 0} { set ::CVDash::Viz::O(grad_scale) 1.0 }
    if {![::CVDash::_finite $::CVDash::Viz::O(vol_level)]} { set ::CVDash::Viz::O(vol_level) 0.5 }
    ::CVDash::Viz::set_targets [selected_colvars] [selected_biases] [_selected_comps]
    if {($::CVDash::Viz::O(atoms) || $::CVDash::Viz::O(grads) || $::CVDash::Viz::O(rot) || $::CVDash::Viz::O(volmaps)) && ![llength [selected_colvars]]} {
        status "Select colvars in the table: the 3D view shows the selected ones."
    } elseif {$::CVDash::Viz::O(forces) && ![llength [selected_biases]]} {
        status "Select biases in the list of biases (below the table of the colvars): their forces are shown."
    }
}

proc ::CVDash::GUI::viz_off {} {
    foreach k {atoms grads forces rot volmaps} { set ::CVDash::Viz::O($k) 0 }
    ::CVDash::Viz::clear_all
    ::CVDash::Viz::schedule
}

proc ::CVDash::GUI::focus {} {
    set cvs [selected_colvars]
    if {![llength $cvs]} { set cvs [::CVDash::Core::colvars] }
    if {[catch {::CVDash::Viz::focus $cvs} err]} { status $err }
}

# The scalar the gradient animation applies to: {colvar component}, or "" when
# the selection is not one scalar colvar or one component. why: the reason.
proc ::CVDash::GUI::_gradient_target {{why_var ""}} {
    if {$why_var ne ""} { upvar 1 $why_var why }
    set cvs [selected_colvars]
    set why "Select one colvar (or one component of a vector colvar)."
    if {[llength $cvs] != 1} { return "" }
    set c [lindex $cvs 0]
    set cs [_selected_comps]
    set comps [expr {[dict exists $cs $c] ? [dict get $cs $c] : {}}]
    if {[llength $comps] == 1} { return [list $c [lindex $comps 0]] }
    if {[catch {::CVDash::Core::colvar_info $c} ci]} { set why "$c was not built."; return "" }
    if {[llength $comps] || [dict get $ci dim] > 1} { set why "Select one component of $c."; return "" }
    list $c 0
}

proc ::CVDash::GUI::animate_gradient {} {
    set target [_gradient_target why]
    if {$target eq ""} { status $why; return }
    if {[catch {::CVDash::Viz::animate_gradient {*}$target} err]} { status "The gradient cannot be shown: $err" }
}

#---------------------------------------------------------------------------
# Dialogs
#---------------------------------------------------------------------------

# Units, appearance, 3D options, and the provider of the AI assistant. OK applies,
# Cancel leaves everything as it was.
proc ::CVDash::GUI::settings_dialog {{parent ""}} {
    variable w; variable S; variable E; variable window_names; variable units_names
    set d $w.settings
    if {[winfo exists $d]} { raise $d; return }
    array set E [list font $S(ui_font) win $S(ui_window) theme $S(ui_theme) units [::CVDash::Core::units]]
    set E(llm) [::CVDash::LLM::llm_settings_get]
    # (not what is shown: the main window and the menus change that meanwhile)
    set E(viz) [dict remove [array get ::CVDash::Viz::O] atoms grads forces rot volmaps]
    toplevel $d
    wm title $d "Colvars Dashboard settings"
    wm transient $d [expr {$parent eq "" ? $w : $parent}]
    wm protocol $d WM_DELETE_WINDOW ::CVDash::GUI::_settings_cancel
    set f [ttk::frame $d.f -padding 12]
    pack $f -fill both -expand 1
    set l [ttk::frame $f.l]
    set U [_section $l.units "Colvars units" -padding {8 6}]
    pack ${U}_sec -side top -fill x
    _combo $U.units ::CVDash::GUI::E(units) $units_names {#}
    _row $U 0 "Units" $U.units "The unit system of the configuration: lengths and energies (and so force constants).\nNAMD and VMD use real; GROMACS gromacs; LAMMPS any of them."
    ttk::label $U.ver -textvariable ::CVDash::GUI::S(version_label) -style CvdMuted.TLabel -wraplength 270 -justify left
    grid $U.ver -row 1 -column 0 -columnspan 2 -sticky w
    grid columnconfigure $U 1 -weight 1
    set A [_section $l.app "Appearance" -padding {8 6}]
    pack ${A}_sec -side top -fill x -pady {10 0}
    ttk::spinbox $A.font -from 8 -to 24 -increment 1 -width 4 -textvariable ::CVDash::GUI::E(font)
    _row $A 0 "Text size (pt)" $A.font
    grid configure $A.font -sticky w
    set wn {}
    foreach {k v} $window_names { lappend wn $k $v }
    _combo $A.win ::CVDash::GUI::E(win) $wn {#}
    _row $A 1 "Window" $A.win
    set tn {}
    foreach k [::CVDash::Theme::available] { lappend tn $k [::CVDash::Theme::label $k] }
    _combo $A.th ::CVDash::GUI::E(theme) $tn {#}
    _row $A 2 "Theme" $A.th
    grid columnconfigure $A 1 -weight 1
    set D [_section $l.v3d "3D options" -padding {8 6}]
    pack ${D}_sec -side top -fill x -pady {10 0}
    _build_3d $D
    _relevant
    set ai [ttk::frame $f.ai]
    ::CVDash::LLM::createAssistantTab $ai
    grid $l $ai -row 0 -sticky new
    grid configure $ai -padx {14 0}
    set b [ttk::frame $f.b]
    grid $b -row 1 -column 0 -columnspan 2 -sticky ew -pady {12 0}
    ttk::button $b.ok -text "OK" -command ::CVDash::GUI::_settings_apply
    ttk::button $b.cancel -text "Cancel" -command ::CVDash::GUI::_settings_cancel
    pack $b.cancel $b.ok -side right -padx {6 0}
    ::CVDash::Theme::style_tree $d
    # (Return in the fields of the AI assistant checks the connection)
    foreach x [list $A.font $A.win $A.th $U.units $b.ok] { bind $x <Return> ::CVDash::GUI::_settings_apply }
    bind $d <Escape> ::CVDash::GUI::_settings_cancel
}
proc ::CVDash::GUI::_settings_cancel {} {
    variable E; variable w
    ::CVDash::LLM::llm_settings_set $E(llm)
    destroy $w.settings
    if {$E(viz) ne [dict remove [array get ::CVDash::Viz::O] atoms grads forces rot volmaps]} {
        array set ::CVDash::Viz::O $E(viz)
        viz_changed
    }
}
proc ::CVDash::GUI::_settings_apply {} {
    variable E; variable S; variable w
    set d $w.settings
    if {[catch {set_appearance $E(font) $E(win) $E(theme)} err]} { _error $err $d; return }
    set units $E(units)
    viz_changed
    destroy $d
    if {$units ne [::CVDash::Core::units]} { set S(units) $units; _units_chosen }
}

# Open a web page in the system's browser.
proc ::CVDash::GUI::browse {url} {
    foreach b {xdg-open open start} {
        if {$b eq "start"} {
            set cmd [expr {[auto_execok start] ne "" ? [list {*}[auto_execok start] {}] : ""}]
        } else {
            set cmd [auto_execok $b]
        }
        if {$cmd ne ""} break
    }
    if {$cmd eq "" || [catch {exec {*}$cmd $url &} err]} { status "No web browser could be started: $url" }
}

proc ::CVDash::GUI::help {} {
    variable w
    set d $w.help
    if {[winfo exists $d]} { raise $d; return }
    toplevel $d
    wm title $d "Colvars Dashboard — quick guide"
    text $d.t -wrap word -width 76 -height 32 -padx 12 -pady 10 -relief flat -font CvdUI
    ttk::scrollbar $d.s -command [list $d.t yview]
    $d.t configure -yscrollcommand [list $d.s set]
    pack $d.s -side right -fill y
    pack $d.t -side left -fill both -expand 1
    $d.t tag configure h -font CvdUIHead -spacing1 8 -spacing3 3
    $d.t tag configure code -font CvdMono
    set m [expr {[tk windowingsystem] eq "aqua" ? "Cmd" : "Ctrl"}]
    foreach {tag txt} [list \
        h "What it does\n" \
        {} "The Colvars Dashboard edits the collective variables (colvars) and biases of VMD's Colvars module, and shows their values: at the current frame in the tables, over the trajectory in the plots, and on the structure in the 3D view. The module computes everything; the dashboard never interprets the configuration itself.\n" \
        h "Define colvars\n" \
        {} "New ▾ below the table of the colvars (or $m+N): a template in the editor, or the AI assistant, which writes the configuration from a description; Add from: colvars of the protein or nucleic acids, or of VMD's labels (bonds, angles and dihedrals picked with Mouse ▸ Label). The editor inserts atoms from a selection, a representation or labels, with an option to keep them up to date. Apply is all or nothing: if the module refuses the text, its error is shown and the previous configuration is kept. Files: Load config and Save config. The units are in Edit ▸ Settings.\n" \
        h "Biases\n" \
        {} "Click Biases, below the table of the colvars, to show their list. New ▾: a harmonic restraint centred on the selected colvars' current values, or any template (walls, metadynamics, ABF …). Their energies are in the table and the Bias energy plot; the forces they apply, in the Forces plot and as arrows in 3D.\n" \
        h "Series and plots\n" \
        {} "The plots show the colvars selected in the table (or all). Options ▸ Frames computed: the frames, and the time between them. The series are computed in the background whenever the configuration changes (or with Compute, $m+R). Time series: the selected colvars over time, with restraint centres (dashed) and walls (dotted); scroll to zoom, drag to move, double-click for all frames; a zoomed plot moves along with VMD's frame. Distribution: histograms, or free energy −kT ln P. 2D: two colvars against each other (points by time, density or free energy). Bias energy, Forces, and Correlation (the matrix of every pair; autocorrelations with the correlation time τ and the effective number of samples). Clicking a plot moves VMD to that frame; the arrow keys step through frames (on the distribution, in the order of the values of the first colvar).\n" \
        h "3D view\n" \
        {} "Show in 3D, below the table: the atom groups of the selected colvars, their gradients as arrows, the forces of the selected biases, the rotation of quaternion colvars, and the isosurfaces of volumetric maps. The drawing follows the trajectory. Animate colvar moves the atoms along the gradient. Sizes and colours are in Edit ▸ Settings, under 3D options. Focus centres the view on the selection.\n" \
        h "Files\n" \
        {} "Sessions (File ▸ Save session) keep the configuration, the series and the window. Export writes the configuration, the series and statistics (CSV), histograms, a colvars.traj file and metadata. Figures and movies of the plots and the 3D view need Ghostscript and ffmpeg. Import colvars.traj files shows a simulation's own output next to the colvars.\n" \
        h "Keys\n" \
        {} "In the tables: Return or double-click edit, double-click in the empty part of the colvar table: new colvar, Delete delete, $m+D duplicate, $m+C copy the configuration, $m+V paste one. On a plot: ← → one frame, with Shift 10, with $m 50, Home and End. In the editor: $m+Return applies and closes; in the AI assistant's box, Enter sends and Shift+Enter starts a new line. $m+1 … $m+6 the plots, F5 recompute the current frame (after moving atoms).\n" \
        h "Scripting\n" \
        code "cvdash config \$text   ;# or: cvdash load colvars.in\ncvdash -first 0 -last -1 -step 1\ncvdash stats d1\ncvdash view atoms on; cvdash view targets {d1}\ncvdash export results -prefix run1\ncvdash session save my.cvdash\ncvdash figures figs -sheet 1\n" \
        ] {
        $d.t insert end $txt $tag
    }
    $d.t configure -state disabled
}

proc ::CVDash::GUI::about {} {
    variable w
    set fr ""
    catch {set fr [cv featurereport]}
    set fr [join [lrange [split $fr \n] 2 end] \n]
    tk_messageBox -parent $w -title "About the Colvars Dashboard" -icon info -message "Colvars Dashboard $::CVDash::version" \
        -detail "A redesign of the Colvars Dashboard (cv_dashboard) of the Colvars library, in the style of the DihedralView and DynNetView plugins.\n\nColvars module [::CVDash::Core::version], VMD [vmdinfo version], Tcl [info patchlevel].\n\nPlease cite:\nJ. Hénin, L. J. S. Lopes, G. Fiorin, J. Chem. Theory Comput. 18, 1945 (2022), https://doi.org/10.1021/acs.jctc.1c01081\nG. Fiorin, M. L. Klein, J. Hénin, Mol. Phys. 111, 3345 (2013), https://doi.org/10.1080/00268976.2013.813594\n\n[string trim $fr]"
}
