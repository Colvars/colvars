#
# Colvars Dashboard - the Plot options panel (right) and showing or
# hiding the side panels
#
# The panel shows the frames computed, every setting of the current plot tab, and the settings
# shared by all plots. While it is shown, the short option row above the
# plots is hidden, so that each setting has one place.
#

namespace eval ::CVDash::GUI {
    # kind key label ?arg ...?  (combo: mapping; entry: tip) ?-when condition?
    variable optspec {
        timeline {
            {combo tl_mode "Layout" {auto "Automatic" overlay "One axis" stacked "One axis each"}}
            {combo x_axis "Time axis" {frame "Frames" time "Time (ps)"}}
            {combo tl_avg "Running mean" {0 Off 5 "5 frames" 11 "11 frames" 25 "25 frames" 51 "51 frames" 101 "101 frames"}}
            {check tl_restraints "Restraint centres and walls"}
            {check tl_unwrap "Unwrap periodic colvars"}
            {frames win "Frames shown"}
        }
        dist {
            {combo dist_show "Show" {density "Probability density" counts "Frames per bin" pmf "Free energy (−kT ln P)"}}
            {combo dist_bins "Bins" {auto Auto 20 20 40 40 60 60 100 100}}
            {entry dist_T "Temperature (K)" "For the free energy −kT ln P" -when {$S(dist_show) eq "pmf"}}
            {check dist_cum "Cumulative distribution"}
            {check dist_mean "Mean"}
            {check dist_restraints "Restraint centres and walls"}
            {frames win "Frames shown"}
        }
        pair {
            {combo pair_show "Show" {points "Points (colour: time)" density "Density" fe "Free energy (−kT ln P)"}}
            {palette pair_cmap "Colours"}
            {combo pair_bins "Bins" {20 20 30 30 40 40 60 60 80 80} -when {$S(pair_show) ne "points"}}
            {entry pair_T "Temperature (K)" "For the free energy −kT ln P" -when {$S(pair_show) eq "fe"}}
            {entry pair_fecap "Top of the scale" "The largest free energy of the colour scale; empty: all" -when {$S(pair_show) eq "fe"}}
            {check pair_path "Path in time"}
            {check pair_swap "Swap the axes"}
            {check pair_restraints "Restraint centres and walls"}
            {frames win "Frames shown"}
        }
        energy {
            {check en_total "Total energy"}
            {combo x_axis "Time axis" {frame "Frames" time "Time (ps)"}}
            {frames win "Frames shown"}
        }
        forces {
            {combo fo_show "Show" {colvars "On the colvars" atoms "On the atoms (RMS, largest)"}}
            {combo x_axis "Time axis" {frame "Frames" time "Time (ps)"}}
            {frames win "Frames shown"}
        }
        corr {
            {combo corr_show "Show" {matrix "Correlation matrix" acf "Autocorrelation and τ"}}
            {palette corr_cmap "Colours" -when {$S(corr_show) eq "matrix"}}
            {check corr_values "Values in the cells" -when {$S(corr_show) eq "matrix"}}
            {entry corr_maxlag "Longest lag (frames)" "The autocorrelations up to this lag; empty: automatic" -when {$S(corr_show) eq "acf"}}
            {combo x_axis "Lag axis" {frame "Frames" time "Time (ps)"} -when {$S(corr_show) eq "acf"}}
            {frames win "Frames shown"}
        }
    }
    variable optwhen {}
    variable optall {
        {check plot_grid "Grid lines"}
        {check plot_legend "Legends"}
        {check plot_cursor "Current-frame markers"}
        {combo plot_lw "Line width" {1 Thin 1.4 Normal 2 Thick 3 Heavy}}
        {combo plot_ps "Point size" {1 Small 1.6 Normal 2.5 Large 4 Huge}}
        {palette pal_series "Series"}
    }
    variable opttips {
        tl_mode "All the selected series on one axis, or each on its own; Automatic: each on its own when their units differ"
        x_axis "Frame numbers, or time: set the time per frame above"
        tl_avg "A running mean over this many analysed frames, drawn over the series"
        tl_restraints "The centres of harmonic restraints (dashed) and the walls of harmonic walls (dotted, the side beyond them shaded) on the colvars shown"
        tl_unwrap "Dihedrals and other periodic colvars without the jumps of a full turn"
        win "The frames shown (also: scroll and drag on the plots of time); empty = all"
        dist_show "The probability density of the values, the number of frames per bin, or the free energy −kT ln P (0 at the most populated bin)"
        dist_bins "Number of bins; Auto: from the spread of the values (Freedman–Diaconis)"
        dist_cum "The share of frames below each value (0 to 1, on the right axis)"
        pair_show "Every analysed frame as a point coloured by time, the density of points, or the free energy −kT ln P/Pmax"
        pair_path "A line through the points in the order of the frames"
        corr_show "The correlation of every pair (Pearson; circular for periodic colvars), or each series' autocorrelation with its integrated correlation time τ and statistical inefficiency g"
        plot_cursor "The red marks of VMD's current frame"
        pal_series "Colours of the series; VMD's colours: those of the colvars in the 3D view"
        pair_cmap "Colours of time, density or free energy, low to high"
        corr_cmap "Colours of the correlation, −1 to 1"
    }
    variable optdefaults [array get S]
}

proc ::CVDash::GUI::_build_opts {} {
    variable w; variable tabs; variable optspec; variable optall
    variable optwhen {}
    set O [ttk::frame $w.pw.opts -padding {4 0 0 0}]
    set h [ttk::frame $O.head]
    pack $h -side top -fill x -pady {2 6}
    ttk::label $h.title -style CvdSection.TLabel -text "Plot options"
    ttk::button $h.close -text "✕" -style Toolbutton -takefocus 0 -command {::CVDash::GUI::act toggle_opts}
    pack $h.close -side right
    pack $h.title -side left -fill x -expand 1
    ::CVDash::Tip::add $h.close "Hide the plot options ($::CVDash::GUI::modlabel+Shift+O)"
    _build_series $O
    pack $O.series_sec -pady {0 8}
    set B [ttk::frame $O.body -style CvdHolder.TFrame]
    pack $B -side top -fill x
    foreach {key title} $tabs {
        set box [_section $B.$key $title -padding {6 4}]
        set img [::CVDash::Icons::get tab_$key 16]
        if {$img ne ""} { $B.${key}_title configure -image $img -compound left }
        set r 0
        foreach spec [dict get $optspec $key] { incr r [_opt_row $box $r $spec] }
        grid columnconfigure $box 1 -weight 1
    }
    set box [_section $O.all "All plots" -padding {6 4}]
    pack ${box}_sec -side top -fill x -pady {8 0}
    set r 0
    foreach spec $optall { incr r [_opt_row $box $r $spec] }
    grid columnconfigure $box 1 -weight 1
    ttk::frame $O.b
    ttk::button $O.b.reset -text "Reset this plot" -command ::CVDash::GUI::reset_plot_options
    pack $O.b.reset -side left
    pack $O.b -side top -fill x -pady {8 0}
    ::CVDash::Tip::add $O.b.reset "Back to the default settings of this plot"
    _opts_show_tab
}

proc ::CVDash::GUI::_opt_row {box r spec} {
    variable opttips; variable optwhen
    set V ::CVDash::GUI::S
    set when ""
    if {[set i [lsearch -exact $spec -when]] >= 0} {
        set when [lindex $spec [expr {$i + 1}]]
        set spec [lreplace $spec $i [expr {$i + 1}]]
    }
    lassign $spec kind key label a b
    switch -- $kind {
        combo {
            ttk::label $box.l$r -text $label
            set cmd [expr {$key in {dist_show pair_show corr_show} ? "::CVDash::GUI::_rows_changed" : ""}]
            _combo $box.c$r ${V}($key) $a $cmd
            grid $box.l$r $box.c$r -row $r -sticky w -padx {0 6} -pady 1
            grid configure $box.c$r -sticky ew
        }
        palette {
            ttk::label $box.l$r -text $label
            _palette $box.c$r ${V}($key)
            grid $box.l$r $box.c$r -row $r -sticky w -padx {0 6} -pady 1
            grid configure $box.c$r -sticky ew
        }
        check {
            ttk::checkbutton $box.c$r -text $label -variable ${V}($key) -command ::CVDash::GUI::redraw
            grid $box.c$r -row $r -column 0 -columnspan 2 -sticky w -pady 1
        }
        entry {
            ttk::label $box.l$r -text $label
            ttk::entry $box.c$r -width 7 -textvariable ${V}($key)
            foreach ev {<Return> <FocusOut>} { bind $box.c$r $ev [list ::CVDash::GUI::_opt_entry $key] }
            grid $box.l$r $box.c$r -row $r -sticky w -padx {0 6} -pady 1
            if {$a ne ""} { ::CVDash::Tip::add $box.c$r $a }
        }
        frames {
            ttk::label $box.l$r -text $label
            set f [ttk::frame $box.c$r]
            ttk::entry $f.from -width 5 -textvariable ${V}(win_from)
            ttk::label $f.to -text "to"
            ttk::entry $f.last -width 5 -textvariable ${V}(win_to)
            ttk::button $f.all -text "All" -style Toolbutton -takefocus 0 -command ::CVDash::GUI::zoom_all
            pack $f.from $f.to $f.last $f.all -side left -padx {0 3}
            foreach e [list $f.from $f.last] {
                foreach ev {<Return> <FocusOut>} { bind $e $ev {::CVDash::GUI::_opt_entry win} }
            }
            grid $box.l$r $f -row $r -sticky w -padx {0 6} -pady 1
            ::CVDash::Tip::add $f.all "Show all frames"
        }
    }
    if {[dict exists $opttips $key]} {
        foreach wd [list $box.c$r $box.l$r] { if {[winfo exists $wd]} { ::CVDash::Tip::add $wd [dict get $opttips $key] } }
    }
    if {$when ne ""} {
        lappend optwhen [list [lmap wd [list $box.l$r $box.c$r] {expr {[winfo exists $wd] ? $wd : [continue]}}] $when]
    }
    return 1
}

proc ::CVDash::GUI::_opts_update_rows {} {
    variable optwhen; variable S
    foreach e $optwhen {
        lassign $e widgets cond
        set on [expr $cond]
        foreach wd $widgets {
            if {$on} { grid $wd } else { grid remove $wd }
        }
    }
}

proc ::CVDash::GUI::_rows_changed {} {
    _opts_update_rows
    _opts_show_tab
    redraw
}

# A palette chooser: the palette's swatch and name, and a menu of every
# palette by kind, with "Reversed". The setting holds the palette's name
# (with "_r" reversed).
proc ::CVDash::GUI::_palette {path var {cmd ""}} {
    set id [_palid $var]
    ttk::menubutton $path -menu $path.m -width 14 -compound left
    menu $path.m -tearoff 0
    foreach {cat title} $::CVDash::Cmap::categories {
        $path.m add command -label $title -state disabled
        foreach k [::CVDash::Cmap::names $cat] {
            $path.m add radiobutton -label [::CVDash::Cmap::label $k] -image [::CVDash::Cmap::swatch $k 48 10] \
                -compound left -variable ::CVDash::GUI::palbase($id) -value $k \
                -command [list ::CVDash::GUI::_palette_set $var $cmd]
        }
    }
    $path.m add separator
    $path.m add checkbutton -label "Reversed" -variable ::CVDash::GUI::palrev($id) \
        -command [list ::CVDash::GUI::_palette_set $var $cmd]
    trace add variable $var write [list ::CVDash::GUI::_palette_sync $path $var]
    _palette_sync $path $var
    return $path
}
proc ::CVDash::GUI::_palid {var} { string map {( _ ) _ : _} $var }
proc ::CVDash::GUI::_palette_sync {path var args} {
    variable palbase; variable palrev
    if {![winfo exists $path]} {
        trace remove variable $var write [list ::CVDash::GUI::_palette_sync $path $var]
        return
    }
    set id [_palid $var]
    set v [set $var]
    set r [::CVDash::Cmap::resolve $v]
    if {$r eq ""} { set r {viridis 0}; set v viridis }
    lassign $r palbase($id) palrev($id)
    $path configure -text [::CVDash::Cmap::label $v] -image [::CVDash::Cmap::swatch $v 36 10]
}
proc ::CVDash::GUI::_palette_set {var cmd} {
    variable palbase; variable palrev
    set id [_palid $var]
    set v $palbase($id)
    if {$palrev($id)} { append v _r }
    set $var $v
    if {$cmd ne ""} { uplevel #0 $cmd } else { redraw }
}

# Validate a typed setting; an invalid one goes back to its default.
proc ::CVDash::GUI::_opt_entry {key} {
    variable S; variable optdefaults
    switch -- $key {
        win {
            set ok 1
            foreach k {win_from win_to} {
                set v [string trim $S($k)]
                if {$v ne "" && (![string is integer -strict $v] || $v < 0)} { set S($k) ""; set ok 0 }
            }
            if {!$ok} { status "Frames shown: whole frame numbers from 0, or empty for all." }
        }
        dist_T - pair_T {
            set v [string trim $S($key)]
            if {![::CVDash::_finite $v] || $v <= 0} { set S($key) 300; status "Temperature: a number of kelvins above 0." }
        }
        pair_fecap {
            set v [string trim $S($key)]
            if {$v ne "" && (![::CVDash::_finite $v] || $v <= 0)} { set S($key) ""; status "Top of the scale: a positive energy, or empty." }
        }
        corr_maxlag {
            set v [string trim $S($key)]
            if {$v ne "" && (![string is integer -strict $v] || $v < 2)} { set S($key) ""; status "Longest lag: a whole number of frames ≥ 2, or empty." }
        }
    }
    redraw
}

proc ::CVDash::GUI::_opts_show_tab {} {
    variable w; variable tabs; variable S
    set O $w.pw.opts
    if {![winfo exists $O]} return
    set key $S(tab)
    foreach {k t} $tabs {
        if {$k eq $key} {
            if {[winfo manager $O.body.${k}_sec] eq ""} { pack $O.body.${k}_sec -side top -fill x }
        } else {
            pack forget $O.body.${k}_sec
        }
    }
    _opts_size
}

proc ::CVDash::GUI::_opts_size {} {
    variable w; variable tabs; variable S
    set B $w.pw.opts.body
    _opts_update_rows
    update idletasks
    set mw 0
    foreach {k t} $tabs { set mw [expr {max($mw, [winfo reqwidth $B.${k}_sec])}] }
    pack propagate $B 0
    $B configure -width $mw -height [winfo reqheight $B.$S(tab)_sec]
    if {$S(show_opts) && [winfo ismapped $w]} {
        _minsize {*}[needed_size]
    }
}

proc ::CVDash::GUI::reset_plot_options {} {
    variable S; variable optspec; variable optdefaults
    set keys {}
    foreach spec [dict get $optspec $S(tab)] {
        set k [lindex $spec 1]
        if {$k eq "win"} { lappend keys win_from win_to } else { lappend keys $k }
    }
    foreach k $keys { if {[dict exists $optdefaults $k]} { set S($k) [dict get $optdefaults $k] } }
    _opts_show_tab
    redraw
    status "[dict get $::CVDash::GUI::tabs $S(tab)]: default settings."
}

#---------------------------------------------------------------------------
# Side panels
#---------------------------------------------------------------------------

proc ::CVDash::GUI::toggle_left {} { variable S; set S(show_left) [expr {!$S(show_left)}]; panels_changed }
proc ::CVDash::GUI::toggle_opts {} { variable S; set S(show_opts) [expr {!$S(show_opts)}]; panels_changed }

proc ::CVDash::GUI::panels_changed {} {
    _panes
    save_prefs
}

proc ::CVDash::GUI::_panes {} {
    variable w
    if {![winfo exists $w.pw.opts]} return
    _panes_arrange
    _minsize {*}[needed_size]
    update idletasks
    _layout_panes
    redraw_later
}

proc ::CVDash::GUI::_panes_arrange {} {
    variable w; variable S; variable tabs
    set want {}
    if {$S(show_left)} { lappend want $w.pw.left }
    lappend want $w.pw.right
    if {$S(show_opts)} { lappend want $w.pw.opts }
    set have [$w.pw panes]
    if {$have ne $want} {
        foreach p $have { $w.pw forget $p }
        foreach p $want { $w.pw add $p -weight [expr {$p eq "$w.pw.right" ? 1 : 0}] }
    }
    foreach {key title} $tabs {
        set f $w.pw.right.nb.$key
        if {$S(show_opts)} {
            pack forget $f.opts
        } elseif {![winfo ismapped $f.opts] && [winfo manager $f.opts] eq ""} {
            pack $f.opts -side top -fill x -before $f.c
        }
    }
    _opts_show_tab
}

proc ::CVDash::GUI::_layout_panes {} {
    variable w
    set panes [$w.pw panes]
    set n [llength $panes]
    if {$n < 2} return
    if {[lindex $panes 0] eq "$w.pw.left"} {
        catch {$w.pw sashpos 0 [winfo reqwidth $w.pw.left]}
    }
    if {[lindex $panes end] eq "$w.pw.opts"} {
        catch {$w.pw sashpos [expr {$n - 2}] [expr {[winfo width $w.pw] - [winfo reqwidth $w.pw.opts] - 8}]}
    }
    _clamp_sash
}
