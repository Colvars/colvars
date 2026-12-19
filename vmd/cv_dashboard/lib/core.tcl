#
# Colvars Dashboard - the Colvars module and the series (no Tk dependency)
#
# The Colvars module of VMD (the "cv" command) computes everything; the
# dashboard keeps its configuration and its values over the trajectory.
#
#   * The configuration: the top-level lines and the blocks of every
#     colvar and bias, as written (config.tcl). A change is applied whole
#     or not at all: when the module refuses it, the previous configuration
#     is built again and the module's error is raised. What the console
#     changes with "cv" is adopted (sync).
#   * The series: every colvar (each component of a vector), every bias
#     energy and the forces, over the analysed frames. They are computed by
#     a job, a few frames at a time, and published whole when it ends: a
#     cancelled or failed job leaves the previous series as they were.
#   * Imported series: columns of colvars.traj files, matched to the frames.
#

namespace eval ::CVDash::Core {
    # target temperature (K) when the module has none
    variable default_temperature 300.0
    variable molid -1          ;# the molecule the module is attached to
    variable globals {}        ;# top-level lines of the configuration
    variable blocks {}         ;# colvar and bias blocks, as written
    variable serial 0          ;# increases with every change of the configuration
    variable warnings {}       ;# of the last change
    variable analysis {}       ;# the published series (see prepare)
    variable coords 0          ;# increases when VMD reads frames into a molecule
    variable aserial 0         ;# increases with every publication
    variable ext {}            ;# imported series: {file names data stride skip} ...
    variable job {}            ;# the series being computed
    variable jobid 0
    variable synced {}         ;# {molid frame serial} of the last module update
    variable info_cache
    variable units_names {real "Å, kcal/mol" gromacs "nm, kJ/mol" metal "Å, eV" electron "bohr, hartree"}
    variable default_units real
    variable frozen ""         ;# why the configuration and series cannot change now ("": they can)
}

# No change of the configuration or the series while a movie is made (it
# lets the window and the console work between its frames).
proc ::CVDash::Core::_check_free {} {
    variable frozen
    if {$frozen ne ""} { error $frozen }
}

proc ::CVDash::Core::_mol_exists {m} {
    expr {[string is integer -strict $m] && $m >= 0 && [lsearch [molinfo list] $m] >= 0}
}

proc ::CVDash::Core::version {} {
    if {[catch {cv version} v]} { return "" }
    return $v
}

# The module's molecule, or -1 when there is no module.
proc ::CVDash::Core::module_molid {} {
    if {[info commands cv] eq "" || [catch {cv molid} m] || ![string is integer -strict $m]} { return -1 }
    return $m
}

#---------------------------------------------------------------------------
# Attaching the module to a molecule
#---------------------------------------------------------------------------

# Attach the module to molecule m. The configuration moves with it (its
# the atoms of VMD_selection comments are written again for m); if it does not fit m, the
# module goes back to its molecule and the error is raised.
proc ::CVDash::Core::attach {m} {
    variable molid; variable globals; variable blocks; variable analysis; variable ext
    if {![_mol_exists $m]} { error "no molecule $m (loaded: [molinfo list])" }
    if {$m != $molid} { _check_free }
    if {[info commands cv] eq ""} { error "this VMD has no Colvars module (the \"cv\" command)" }
    sync
    set cm [module_molid]
    if {$cm == $m && $molid == $m} { return $m }
    cancel_job
    set old $molid
    set g $globals; set b $blocks
    ::CVDash::Viz::clear_all
    catch {cv delete}
    if {[catch {cv molid $m} err]} {
        if {[_mol_exists $old] && ![catch {cv molid $old}]} { set blocks [_restore $g $b] }
        _changed
        error "the Colvars module cannot be attached to molecule $m: [_msg $err]"
    }
    set molid $m
    set warn {}
    if {[llength $b]} {
        set text [::CVDash::Config::join_config $g $b]
        lassign [::CVDash::Config::update_selections $text $m] text warn
        lassign [::CVDash::Config::split_config $text] g2 b2
        # (blocks not built stay so: they are tried again after)
        set i 0
        foreach x $b {
            if {[dict exists $x failed] && $i < [llength $b2]} {
                set x2 [lindex $b2 $i]
                dict set x2 failed [dict get $x failed]
                lset b2 $i $x2
            }
            incr i
        }
        if {[catch {_rebuild $g2 $b2} err]} {
            catch {cv delete}
            set molid -1
            if {[_mol_exists $old] && ![catch {cv molid $old}]} {
                set molid $old
                set blocks [_restore $g $b]
            }
            _changed
            error "the configuration does not fit molecule $m, so the module stays on molecule $old: [_msg $err]"
        }
        set globals $g2; set blocks $b2
        _retry_failed
    }
    variable warnings $warn
    set analysis {}
    set ext {}
    _forget_stats
    _changed
    return $m
}

# Make sure there is a module, attached to our molecule (or the top one).
proc ::CVDash::Core::ensure {{m ""}} {
    variable molid
    sync
    if {$m ne ""} { return [attach $m] }
    if {[_mol_exists $molid] && [module_molid] == $molid} { return $molid }
    set top [molinfo top]
    if {![_mol_exists $top]} { error "no molecule is loaded" }
    attach $top
}

# Frames read by VMD, with or without the window: the series may not be
# those of the trajectory any more (see _now_series).
proc ::CVDash::Core::_frames_read {args} { variable coords; incr coords }
catch {trace remove variable ::vmd_trajectory_read write ::CVDash::Core::_frames_read}
trace add variable ::vmd_trajectory_read write ::CVDash::Core::_frames_read

#---------------------------------------------------------------------------
# The configuration
#---------------------------------------------------------------------------

proc ::CVDash::Core::_msg {err} {
    set m [string trim $err]
    regsub {\n?Error parsing configuration string\s*$} $m "" m
    string trim $m
}

proc ::CVDash::Core::_changed {} {
    variable serial; variable synced; variable info_cache
    incr serial
    set synced {}
    # (the statistics stay: they are those of the series, not of the
    # configuration)
    array unset info_cache cv,*
    array unset info_cache b,*
}

# Forget the statistics of the series: all, or an import's columns (another
# file can be imported under the same name).
proc ::CVDash::Core::_forget_stats {{tag ""}} {
    variable info_cache
    array unset info_cache [expr {$tag eq "" ? "stats,*" : "stats,*,traj:$tag:*"}]
    array unset ::CVDash::Plots::cache corr
}

proc ::CVDash::Core::whole_config {} {
    variable globals; variable blocks
    sync
    ::CVDash::Config::join_config $globals $blocks
}

proc ::CVDash::Core::colvars {} {
    if {[module_molid] < 0 || [catch {cv list} l]} { return {} }
    return $l
}
proc ::CVDash::Core::biases {} {
    if {[module_molid] < 0 || [catch {cv list biases} l]} { return {} }
    return $l
}

# Colvars 2025 deactivates a colvar when the last bias acting on it is
# deleted: the module stops computing it, and its value stays that of the
# last frame computed. The colvars active before a deletion are made active
# again after it.
proc ::CVDash::Core::_active_colvars {} {
    lmap c [colvars] {expr {[catch {cv colvar $c get active} a] || $a ? $c : [continue]}}
}
proc ::CVDash::Core::_reactivate {was} {
    set cvs [colvars]
    foreach c $was {
        if {$c in $cvs && ![catch {cv colvar $c get active} a] && !$a} { catch {cv colvar $c set active 1} }
    }
}

# The block of a colvar or bias ("" when the dashboard has none).
proc ::CVDash::Core::block {kind name} {
    variable blocks
    foreach b $blocks {
        if {[dict get $b kind] eq $kind && [dict get $b name] eq $name} { return $b }
    }
    return ""
}

# The text of a colvar or bias as written: "keyword { ... }".
proc ::CVDash::Core::object_text {kind name} {
    set b [block $kind $name]
    if {$b ne ""} {
        set t ""
        foreach l [dict get $b lead] { append t $l \n }
        return "$t[dict get $b text]"
    }
    if {$kind eq "colvar"} { return "colvar \{[cv colvar $name getconfig]\}" }
    return "[_bias_keyword $name] \{[cv bias $name getconfig]\}"
}

proc ::CVDash::Core::_bias_keyword {name} {
    if {[catch {cv bias $name type} t]} { return harmonic }
    # the module's type names are lower case; its keywords are not case-sensitive
    return [string map {harmonicwalls harmonicWalls histogramrestraint histogramRestraint reweightamd reweightaMD alb ALB} $t]
}

# Adopt what the console changed with "cv": colvars and biases made there
# get blocks (the module's text, without comments), those deleted there
# lose theirs, and the units follow the module. Returns 1 when anything
# changed.
proc ::CVDash::Core::sync {} {
    variable molid; variable globals; variable blocks; variable default_units
    set cm [module_molid]
    if {$cm >= 0 && ![_mol_exists $cm]} {
        # the module's molecule was deleted: the module goes, the
        # configuration stays (to save, or to attach to another molecule)
        catch {cv delete}
        set cm -1
        if {$molid >= 0 && ![_mol_exists $molid]} { set molid -1 }
        variable analysis {}
        variable ext {}
        _changed
        return 1
    }
    if {$cm < 0} {
        if {$molid >= 0 && ![_mol_exists $molid]} {
            set molid -1
            _changed
            return 1
        }
        if {$molid >= 0} {
            # the module was deleted from the console (cv delete): built
            # again (what cannot be built is kept, marked)
            if {![catch {cv molid $molid}]} {
                set blocks [_restore $globals $blocks]
            } else {
                set molid -1
            }
            _changed
            return 1
        }
        return 0
    }
    set changed 0
    if {$cm != $molid} {
        # attached elsewhere from the console: the module's configuration is adopted
        set molid $cm
        set blocks {}; set globals {}
        set changed 1
    }
    set cvs [colvars]; set bs [biases]
    set keep {}
    set orphans {}
    foreach b $blocks {
        # (a block the module could not build stays, marked, until the
        # module has an object of its name)
        if {[dict exists $b failed] && [dict get $b name] in [expr {[dict get $b kind] eq "colvar" ? $cvs : $bs}]} {
            dict unset b failed
            set changed 1
        }
        set in [expr {[dict exists $b failed] ? 1 :
                      [dict get $b kind] eq "colvar" ? [dict get $b name] in $cvs :
                      [dict get $b kind] eq "bias" ? [dict get $b name] in $bs : 1}]
        if {$in} { lappend keep $b } else { set changed 1 }
        if {!$in && [dict get $b kind] eq "bias"} {
            # (deleted in the console: its colvars stay active, see _reactivate)
            set v [::CVDash::Config::block_value [dict get $b text] colvars]
            regsub {#.*} $v "" v
            lappend orphans {*}[string map {"\{" " " "\}" " "} $v]
        }
    }
    set blocks $keep
    if {[llength $orphans]} { _reactivate [lsort -unique $orphans] }
    set have [lmap b $blocks {expr {[dict get $b kind] eq "colvar" ? [dict get $b name] : [continue]}}]
    foreach c $cvs {
        if {$c in $have} continue
        if {[catch {cv colvar $c getconfig} t]} continue
        # (file names as the module read them: from the working folder now)
        set t [lindex [::CVDash::Config::absolute_paths $t [pwd]] 0]
        lappend blocks [dict create keyword colvar kind colvar name $c lead {} text "colvar \{[string trimright $t]\n\}" line 0]
        set changed 1
    }
    set have [lmap b $blocks {expr {[dict get $b kind] eq "bias" ? [dict get $b name] : [continue]}}]
    foreach bn $bs {
        if {$bn in $have || [_implicit_bias $bn]} continue
        if {[catch {cv bias $bn getconfig} t]} continue
        set t [lindex [::CVDash::Config::absolute_paths $t [pwd]] 0]
        set kw [_bias_keyword $bn]
        set t [string trimright $t]
        if {[::CVDash::Config::block_name "$kw \{$t\n\}"] eq ""} { set t "\n    name $bn$t" }
        lappend blocks [dict create keyword $kw kind bias name $bn lead {} text "$kw \{$t\n\}" line 0]
        set changed 1
    }
    if {![catch {cv units} u]} {
        set mu [::CVDash::Config::global_value $globals units]
        if {$u eq ""} { set u $default_units }
        if {$mu eq ""} { set mu $default_units }
        if {$u ne $mu} {
            set globals [::CVDash::Config::merge_globals $globals [list [list kw units "units $u"]]]
            set changed 1
        }
    }
    if {$changed} { _changed }
    return $changed
}

# A bias the module made from a colvar's legacy lowerWall/upperWall
# keywords: it is rebuilt with the colvar.
proc ::CVDash::Core::_implicit_bias {bn} {
    if {![string match *w $bn]} { return 0 }
    set c [string range $bn 0 end-1]
    set b [block colvar $c]
    if {$b eq ""} { return 0 }
    expr {[::CVDash::Config::block_value [dict get $b text] lowerWall] ne "" ||
          [::CVDash::Config::block_value [dict get $b text] upperWall] ne ""}
}

# The blocks the module has built (not those marked as failed).
proc ::CVDash::Core::_active {b} {
    lmap x $b {expr {[dict exists $x failed] ? [continue] : $x}}
}

# Build the module again from a configuration: its top-level lines and
# its active blocks (the view of every molecule is kept: reading reference
# files can move it). An error of the module is raised.
proc ::CVDash::Core::_rebuild {g b} {
    set vp [_viewpoints]
    try {
        _reset_units $g
        set text [::CVDash::Config::join_config $g [_active $b]]
        _default_temperature
        if {[string trim $text] ne ""} { cv config $text }
    } finally {
        _set_viewpoints $vp
    }
}

# VMD gives the module no temperature, which some biases need (OPES ...).
# One that was set from the console is kept.
proc ::CVDash::Core::_default_temperature {} {
    variable default_temperature
    # (older Colvars versions do not have the command)
    catch { if {[cv targettemperature] == 0.0} { cv targettemperature $default_temperature } }
}

# Load text in the module as a test, then delete what it made. The text must
# not use the names of existing objects. Returns the module's error, "" when
# there is none. The configuration and the state of the biases stay as they
# are, and sync never sees the objects of the test.
proc ::CVDash::Core::try_config {text} {
    variable synced
    _check_free
    ensure
    set vp [_viewpoints]
    set bc [colvars]; set bb [biases]
    set was [_active_colvars]
    _default_temperature
    set err [catch {cv config $text} msg]
    foreach x [biases] { if {$x ni $bb} { catch {cv bias $x delete} } }
    foreach c [colvars] { if {$c ni $bc} { catch {cv colvar $c delete} } }
    _reactivate $was
    _set_viewpoints $vp
    set synced {}
    if {!$err} { return "" }
    set msg [string trim $msg]
    expr {$msg eq "" ? "(no error message)" : $msg}
}
proc ::CVDash::Core::_reset_units {g} {
    variable default_units
    catch {cv reset}
    set u [::CVDash::Config::global_value $g units]
    if {$u eq "" && ![catch {cv units} cu] && $cu ni [list "" $default_units]} {
        cv units $default_units
    }
}

# Build a configuration back as well as possible (after a refused change):
# the top-level lines, then each colvar, then each bias, on its own. What
# the module refuses is kept in the configuration, marked as failed with
# the module's message, and tried again after later changes. Returns the
# blocks.
proc ::CVDash::Core::_restore {g b} {
    set vp [_viewpoints]
    try {
        _reset_units $g
        set gt [::CVDash::Config::join_config $g {}]
        if {[string trim $gt] ne ""} { catch {cv config $gt} }
        set out $b
        foreach pass {colvar other} {
            set i 0
            foreach x $b {
                if {($pass eq "colvar") == ([dict get $x kind] eq "colvar")} {
                    dict unset x failed
                    if {[catch {cv config [dict get $x text]} err]} { dict set x failed [_msg $err] }
                    lset out $i $x
                }
                incr i
            }
        }
    } finally {
        _set_viewpoints $vp
    }
    return $out
}

# Try the failed blocks again (after a change: their files or their
# colvars may be there now).
proc ::CVDash::Core::_retry_failed {} {
    variable blocks
    if {![llength [lsearch -all [lmap x $blocks {dict exists $x failed}] 1]]} return
    set vp [_viewpoints]
    try {
        foreach pass {colvar other} {
            set i 0
            foreach x $blocks {
                if {[dict exists $x failed] && ($pass eq "colvar") == ([dict get $x kind] eq "colvar")} {
                    if {![catch {cv config [dict get $x text]}]} {
                        dict unset x failed
                        lset blocks $i $x
                    }
                }
                incr i
            }
        }
    } finally {
        _set_viewpoints $vp
    }
}

# Blocks the module could not build: {kind name message} ...
proc ::CVDash::Core::failed {} {
    variable blocks
    lmap x $blocks {expr {[dict exists $x failed] ? [list [dict get $x kind] [dict get $x name] [dict get $x failed]] : [continue]}}
}
proc ::CVDash::Core::failed_names {} { lmap f [failed] {lindex $f 1} }

# Undo a refused change: the previous configuration built again; returns
# the message to add to the module's error ("" when all of it was built).
proc ::CVDash::Core::_rollback {} {
    variable globals; variable blocks
    set before [failed_names]
    set blocks [_restore $globals $blocks]
    _changed
    set lost [lmap n [failed_names] {expr {$n in $before ? [continue] : $n}}]
    if {![llength $lost]} { return "" }
    return "\n\nThe previous configuration could not be built again completely: [join $lost {, }]\
        [expr {[llength $lost] > 1 ? "are" : "is"}] kept in the configuration, marked as not built (edit to fix)."
}

proc ::CVDash::Core::_viewpoints {} {
    set vp {}
    foreach m [molinfo list] {
        catch {dict set vp $m [molinfo $m get {rotate_matrix center_matrix scale_matrix global_matrix}]}
    }
    return $vp
}
proc ::CVDash::Core::_set_viewpoints {vp} {
    dict for {m v} $vp {
        if {[_mol_exists $m]} { catch {molinfo $m set {rotate_matrix center_matrix scale_matrix global_matrix} $v} }
    }
}

# Apply configuration text. replace: colvars and biases (names) it
# replaces, as the editor edits them; they are removed first, and every
# bias of theirs that the text does not replace is made again after it.
# Everything is checked, then applied; if the module refuses it, the
# configuration it had is built again and the module's error is raised.
# Returns the names of the colvars and biases of the text.
proc ::CVDash::Core::apply {text {replace {}}} {
    variable molid; variable globals; variable blocks; variable warnings; variable default_units
    _check_free
    ensure
    lassign [::CVDash::Config::update_selections $text $molid] text warn
    lassign [::CVDash::Config::absolute_paths $text [pwd]] text w2
    lappend warn {*}$w2
    if {[catch {::CVDash::Config::split_config $text} parts]} { error "the configuration is not valid: $parts" }
    lassign $parts g b
    set kept {}
    set first ""
    set k 0
    foreach ob $blocks {
        if {[dict get $ob name] in $replace && [dict get $ob kind] ne "other"} {
            if {$first eq ""} { set first $k }
            continue
        }
        lappend kept $ob
        incr k
    }
    set exist [concat [colvars] [biases] [failed_names]]
    # (what was replaced meanwhile, from the console, is added instead)
    set replace [lmap r $replace {expr {$r in $exist ? $r : [continue]}}]
    # the names: every colvar has one, and no two objects share one
    set cvnames [lmap ob $kept {expr {[dict get $ob kind] eq "colvar" ? [dict get $ob name] : [continue]}}]
    set bnames [lmap ob $kept {expr {[dict get $ob kind] eq "bias" ? [dict get $ob name] : [continue]}}]
    foreach bn [biases] { if {$bn ni $bnames && $bn ni $replace && ![_implicit_bias $bn]} { lappend bnames $bn } }
    foreach nb $b {
        set nm [dict get $nb name]
        switch -- [dict get $nb kind] {
            colvar {
                if {$nm eq ""} { error "the colvar at line [dict get $nb line] has no name" }
                if {$nm in $cvnames} { error "a colvar named \"$nm\" exists already" }
                lappend cvnames $nm
            }
            bias {
                if {$nm ne "" && $nm in $bnames} { error "a bias named \"$nm\" exists already" }
                if {$nm ne ""} { lappend bnames $nm }
            }
        }
    }
    set b [::CVDash::Config::name_biases $b $bnames]
    set g2 [::CVDash::Config::merge_globals $globals $g]
    set nb2 [expr {$first eq "" ? [concat $kept $b] : [concat [lrange $kept 0 [expr {$first - 1}]] $b [lrange $kept $first end]]}]
    set ou [::CVDash::Config::global_value $globals units]
    set nu [::CVDash::Config::global_value $g2 units]
    if {$ou eq ""} { set ou $default_units }
    if {$nu eq ""} { set nu $default_units }
    cancel_job
    # without replacements or a change of units, the module reads the new
    # text alone, and keeps the state of its biases
    set whole [expr {[llength $replace] || $ou ne $nu}]
    set bc [colvars]; set bb [biases]
    if {$whole} {
        set err [catch {_rebuild $g2 $nb2} msg]
    } else {
        set vp [_viewpoints]
        _default_temperature
        set err [catch {cv config [::CVDash::Config::join_config $g $b]} msg]
        _set_viewpoints $vp
        if {$err} {
            # what the text made before the module stopped goes, and the
            # other biases keep their state
            set was [_active_colvars]
            foreach c [colvars] { if {$c ni $bc} { catch {cv colvar $c delete} } }
            foreach x [biases] { if {$x ni $bb} { catch {cv bias $x delete} } }
            _reactivate $was
            if {[colvars] eq $bc && [biases] eq $bb} {
                _changed
                error [_msg $msg]
            }
        }
    }
    if {$err} {
        error "[_msg $msg][_rollback]"
    }
    set globals $g2
    set blocks $nb2
    set warnings $warn
    _retry_failed
    _changed
    # (legacy walls, and anything else the module made of the text)
    sync
    lmap nb $b {dict get $nb name}
}

# Replace the whole configuration by text (the editor's "whole
# configuration"): its top-level lines too. All or nothing, as apply.
proc ::CVDash::Core::apply_all {text} {
    variable molid; variable globals; variable blocks; variable warnings
    _check_free
    ensure
    lassign [::CVDash::Config::update_selections $text $molid] text warn
    lassign [::CVDash::Config::absolute_paths $text [pwd]] text w2
    lappend warn {*}$w2
    if {[catch {::CVDash::Config::split_config $text} parts]} { error "the configuration is not valid: $parts" }
    lassign $parts g b
    set names {}
    foreach nb $b {
        set nm [dict get $nb name]
        if {[dict get $nb kind] eq "colvar"} {
            if {$nm eq ""} { error "the colvar at line [dict get $nb line] has no name" }
            if {$nm in $names} { error "two colvars are named \"$nm\"" }
        }
        if {$nm ne ""} { lappend names $nm }
    }
    set b [::CVDash::Config::name_biases $b $names]
    set g [::CVDash::Config::merge_globals {} $g]
    cancel_job
    if {[catch {_rebuild $g $b} msg]} {
        error "[_msg $msg][_rollback]"
    }
    set globals $g
    set blocks $b
    set warnings $warn
    _changed
    sync
    lmap nb $b {dict get $nb name}
}

# Read a configuration file (as "cv configfile" would, keeping the text).
proc ::CVDash::Core::load_file {file} {
    if {![file readable $file] || [file isdirectory $file]} { error "cannot read \"$file\"" }
    set fh [open $file r]
    try { set text [read $fh] } finally { close $fh }
    set here [pwd]
    # relative file names in the configuration are read from its folder
    cd [file dirname [file normalize $file]]
    try {
        return [apply $text]
    } finally {
        cd $here
    }
}

# Write the configuration to a file (atomically).
proc ::CVDash::Core::save_file {file} {
    set text [whole_config]
    ::CVDash::_write_text $file "$text\n"
    return $file
}

# Delete colvars and biases (a colvar's biases go with it).
proc ::CVDash::Core::delete {names} {
    variable blocks
    _check_free
    ensure
    set fn [failed_names]
    foreach n $names {
        if {$n ni [colvars] && $n ni [biases] && $n ni $fn} { error "there is no colvar or bias named \"$n\"" }
    }
    cancel_job
    # (a block that was not built is only in the configuration)
    set blocks [lmap x $blocks {expr {[dict exists $x failed] && [dict get $x name] in $names ? [continue] : $x}}]
    set was [_active_colvars]
    foreach n $names {
        if {$n in [colvars]} {
            catch {cv colvar $n delete}
        } elseif {$n in [biases]} {
            catch {cv bias $n delete}
        }
    }
    _reactivate $was
    _changed
    sync
    return $names
}

# Copies of colvars and biases, with new names (name~1 ...).
proc ::CVDash::Core::duplicate {names} {
    set taken [concat [colvars] [biases]]
    set text ""
    foreach n $names {
        set b [block colvar $n]
        if {$b eq ""} { set b [block bias $n] }
        if {$b eq ""} { continue }
        set nn [::CVDash::Config::unique_name $n $taken]
        lappend taken $nn
        append text [dict get [::CVDash::Config::rename_block $b $nn] text] \n\n
    }
    if {$text eq ""} { error "nothing to duplicate" }
    apply $text
}

# Delete every colvar and bias (and the units: back to the default).
proc ::CVDash::Core::reset {} {
    variable molid; variable globals; variable blocks; variable analysis
    _check_free
    cancel_job
    ::CVDash::Viz::clear_all
    catch {cv delete}
    set globals {}; set blocks {}
    if {[_mol_exists $molid]} { cv molid $molid } else { set molid -1 }
    set analysis {}
    _forget_stats
    _changed
}

# The unit system: the configuration is built again in the new units.
proc ::CVDash::Core::units {{u ""}} {
    variable globals; variable default_units; variable units_names; variable blocks
    if {$u eq ""} {
        sync
        set v [::CVDash::Config::global_value $globals units]
        return [expr {$v eq "" ? $default_units : $v}]
    }
    if {![dict exists $units_names $u]} { error "unknown units \"$u\" (valid: [join [dict keys $units_names] {, }])" }
    _check_free
    ensure
    if {$u eq [units]} { return $u }
    set old $globals
    set globals [::CVDash::Config::merge_globals $globals [list [list kw units "units $u"]]]
    cancel_job
    if {[catch {_rebuild $globals $blocks} err]} {
        set globals $old
        error "the configuration cannot be read in $u units: [_msg $err][_rollback]"
    }
    _retry_failed
    _changed
    return $u
}

# Length and energy units of the unit system.
proc ::CVDash::Core::unit_of {what} {
    set u [units]
    dict get [dict get {real {length Å energy kcal/mol} gromacs {length nm energy kJ/mol}
                        metal {length Å energy eV} electron {length bohr energy Eh}} $u] $what
}

#---------------------------------------------------------------------------
# Colvars and biases: what they are
#---------------------------------------------------------------------------

# A colvar: {dim type periodic period wrap width lower upper components unit
# quaternion volmaps}.
proc ::CVDash::Core::colvar_info {name} {
    variable info_cache; variable serial
    if {[info exists info_cache(cv,$name)]} { return $info_cache(cv,$name) }
    if {[catch {cv colvar $name type} type]} { error "there is no colvar named \"$name\"" }
    set v {}
    catch {set v [cv colvar $name value]}
    set dim [expr {[regexp {^(\d+)-dimensional} $type -> d] ? $d : max(1, [llength $v])}]
    set per 0
    catch {set per [cv colvar $name get periodic]}
    set b [block colvar $name]
    set text [expr {$b eq "" ? "" : [dict get $b text]}]
    set period 360.0; set wrap 0.0
    lassign [::CVDash::Config::block_values $text {period wrapAround lowerBoundary upperBoundary}] vp vw vl vu
    set p [::CVDash::Config::numbers $vp]
    if {[llength $p]} { set period [lindex $p 0]; set per 1 }
    set wa [::CVDash::Config::numbers $vw]
    if {[llength $wa]} { set wrap [lindex $wa 0] }
    set width 1.0
    catch {set width [cv colvar $name width]}
    set lo [::CVDash::Config::numbers $vl]
    set hi [::CVDash::Config::numbers $vu]
    set comps [::CVDash::Config::components $text]
    set vm {}
    if {![catch {cv colvar $name getvolmapids} ids]} { foreach i $ids { if {$i >= 0} { lappend vm $i } } }
    set info [dict create dim $dim type $type periodic $per period $period wrap $wrap width $width \
        lower [lindex $lo 0] upper [lindex $hi 0] components $comps unit [_value_unit $comps] \
        quaternion [string match *quaternion* $type] volmaps $vm]
    set info_cache(cv,$name) $info
}

# The unit of a colvar made of one component (for axis titles), or "".
proc ::CVDash::Core::_value_unit {comps} {
    if {[llength $comps] != 1} { return "" }
    set c [string tolower [lindex $comps 0]]
    if {$c in {distance distancez distancexy rmsd gyration distancevec eigenvector polarphi_length
               dbc eulerphi_length}} { return [unit_of length] }
    if {$c in {angle dihedral dipoleangle orientationangle spinangle polartheta polarphi eulerphi eulertheta eulerpsi}} {
        return "°"
    }
    if {$c eq "inertia"} { return "[unit_of length]²" }
    return ""
}

# A bias: {type colvars centers k lower upper}.
proc ::CVDash::Core::bias_info {name} {
    variable info_cache
    if {[info exists info_cache(b,$name)]} { return $info_cache(b,$name) }
    if {[catch {cv bias $name type} type]} { error "there is no bias named \"$name\"" }
    set b [block bias $name]
    if {$b ne ""} {
        set text [dict get $b text]
    } else {
        set text "x \{[cv bias $name getconfig]\n\}"
    }
    set cvs [::CVDash::Config::bias_colvars $text]
    set info [dict create type $type colvars $cvs \
        centers [_grouped [::CVDash::Config::block_value $text centers]] \
        k [lindex [::CVDash::Config::numbers [::CVDash::Config::block_value $text forceConstant]] 0] \
        lower [_grouped [::CVDash::Config::block_value $text lowerWalls]] \
        upper [_grouped [::CVDash::Config::block_value $text upperWalls]]]
    set info_cache(b,$name) $info
}
# "10 (1, 2, 3) 5" -> {10 {1 2 3} 5}
proc ::CVDash::Core::_grouped {v} {
    set out {}
    foreach t [regexp -all -inline {\([^)]*\)|[^\s()]+} $v] {
        set nums [::CVDash::Config::numbers $t]
        if {[llength $nums]} { lappend out [expr {[llength $nums] == 1 ? [lindex $nums 0] : $nums}] }
    }
    return $out
}

# The biases acting on a colvar.
proc ::CVDash::Core::biases_of {cv} {
    set out {}
    foreach bn [biases] {
        if {![catch {bias_info $bn} bi] && $cv in [dict get $bi colvars]} { lappend out $bn }
    }
    return $out
}

#---------------------------------------------------------------------------
# Values at a frame
#---------------------------------------------------------------------------

# Bring the module to VMD's current frame of the molecule (or frame f) and
# update it; returns the frame, or -1 without one.
proc ::CVDash::Core::sync_frame {{f ""}} {
    variable molid; variable synced; variable serial
    if {![_mol_exists $molid] || [module_molid] != $molid} { return -1 }
    set nf [molinfo $molid get numframes]
    if {$nf < 1} { return -1 }
    if {$f eq ""} { set f [molinfo $molid get frame] }
    if {$f < 0 || $f >= $nf} { return -1 }
    set key [list $molid $f $serial]
    if {$synced ne $key || [catch {cv frame} cf] || $cf != $f} {
        cv frame $f
        if {[catch {cv update} err]} { set synced {}; error "the module could not be updated at frame $f: [_msg $err]" }
        set synced $key
    }
    return $f
}

# The values at VMD's current frame: {frame f colvars {name value ...}
# biases {name energy ...} energy E forces {rms max maxid}}. series 1: read
# from the series when they have this frame (then without maxid), so that
# the module is not updated.
proc ::CVDash::Core::now {{series 0}} {
    if {$series && [set r [_now_series]] ne ""} { return $r }
    set f [sync_frame]
    set cvs {}; set bs {}
    foreach c [colvars] { if {![catch {cv colvar $c value} v]} { dict set cvs $c $v } }
    foreach b [biases] { if {![catch {cv bias $b energy} e]} { dict set bs $b $e } }
    set E ""
    catch {set E [cv getenergy]}
    set fr {}
    catch {set fr [list [cv getatomappliedforcesrms] [cv getatomappliedforcesmax] [cv getatomappliedforcesmaxid]]}
    dict create frame $f colvars $cvs biases $bs energy $E forces $fr
}

# The same from the series, or "" when they are not those of this
# configuration, molecule and trajectory, or do not have this frame.
# (Atoms moved by hand are not noticed: F5 in the window updates the module.)
proc ::CVDash::Core::_now_series {} {
    variable analysis; variable molid; variable coords
    if {![has_data] || [stale] || ![dict exists $analysis nframes]} { return "" }
    if {![_mol_exists $molid] || [dict get $analysis molid] != $molid || [module_molid] != $molid} { return "" }
    if {[dict get $analysis nframes] != [molinfo $molid get numframes] || [dict get $analysis coords] != $coords} { return "" }
    set f [molinfo $molid get frame]
    set k [frame_to_sample $f]
    if {$k < 0 || [lindex [dict get $analysis frames] $k] != $f} { return "" }
    set cvs {}; set bs {}; set E ""; set rms ""; set mx ""
    foreach id [dict get $analysis ids] {
        set m [dict get $analysis meta $id]
        set v [lindex [dict get $analysis data $id] $k]
        set name [dict get $m name]
        switch -- [dict get $m kind] {
            cv    { if {[dict get $m comp]} { dict lappend cvs $name $v } else { dict set cvs $name $v } }
            bias  { dict set bs $name $v }
            total { set E $v }
            atoms { if {$name eq "rms"} { set rms $v } else { set mx $v } }
        }
    }
    dict create frame $f colvars $cvs biases $bs energy $E forces [list $rms $mx]
}

#---------------------------------------------------------------------------
# The series
#---------------------------------------------------------------------------

# Frames first..last (-1: the last) every step of molecule m.
proc ::CVDash::Core::frame_list {m first last step} {
    foreach {v what} [list $first first $last last $step step] {
        if {![string is integer -strict $v]} { error "the $what frame must be a whole number, got \"$v\"" }
    }
    if {$step < 1} { error "the step must be at least 1" }
    set nf [molinfo $m get numframes]
    if {$nf < 1} { error "molecule $m has no frames" }
    if {$last < 0 || $last >= $nf} { set last [expr {$nf - 1}] }
    if {$first < 0} { set first 0 }
    if {$first > $last} { error "no frames from $first to $last (molecule $m has $nf)" }
    set out {}
    for {set f $first} {$f <= $last} {incr f $step} { lappend out $f }
    return $out
}

# The columns of the series of the current configuration: {ids meta}.
#   kind cv:    name comp (0: a scalar colvar, else its component, from 1)
#   kind bias:  the energy of a bias
#   kind total: the total bias energy
#   kind force: the force the biases apply to a colvar (its norm for a vector)
#   kind atoms: rms or max of the forces on the atoms
proc ::CVDash::Core::_columns {} {
    set ids {}; set meta {}
    set k 0
    foreach c [colvars] {
        set ci [colvar_info $c]
        set dim [dict get $ci dim]
        set per [dict get $ci periodic]
        foreach comp [expr {$dim == 1 ? 0 : [_range 1 $dim]}] {
            set id [expr {$comp ? "$c\[$comp\]" : $c}]
            lappend ids $id
            dict set meta $id [dict create kind cv name $c comp $comp label $id unit [dict get $ci unit] \
                periodic [expr {$dim == 1 && $per}] period [dict get $ci period] wrap [dict get $ci wrap] color $k]
        }
        incr k
    }
    set kb 0
    foreach b [biases] {
        set id "E:$b"
        lappend ids $id
        dict set meta $id [dict create kind bias name $b comp 0 label "$b energy" unit [unit_of energy] periodic 0 color $kb]
        incr kb
    }
    if {[llength [biases]]} {
        lappend ids E:total
        dict set meta E:total [dict create kind total name total comp 0 label "Total bias energy" unit [unit_of energy] periodic 0 color -1]
        set k 0
        foreach c [colvars] {
            set id "F:$c"
            lappend ids $id
            set dim [dict get [colvar_info $c] dim]
            dict set meta $id [dict create kind force name $c comp 0 label [expr {$dim == 1 ? "Force on $c" : "|Force| on $c"}] \
                unit "" periodic 0 color $k]
            incr k
        }
        foreach s {rms max} {
            lappend ids atoms:$s
            dict set meta atoms:$s [dict create kind atoms name $s comp 0 label [expr {$s eq "rms" ? "RMS atomic force" : "Largest atomic force"}] \
                unit "[unit_of energy]/[unit_of length]" periodic 0 color -1]
        }
    }
    list $ids $meta
}
proc ::CVDash::Core::_range {a b} {
    set out {}
    for {set i $a} {$i <= $b} {incr i} { lappend out $i }
    return $out
}

# A job that computes the series over frames first..last every step:
# advance it with step (a few frames at a time) or run it through.
proc ::CVDash::Core::prepare {first last step {dt 0}} {
    variable molid; variable serial; variable jobid; variable coords
    _check_free
    ensure
    set frames [frame_list $molid $first $last $step]
    if {![string is double -strict $dt] || $dt < 0} { error "the time per frame must be a number ≥ 0 (0: frames)" }
    lassign [_columns] ids meta
    set data {}
    foreach id $ids { dict set data $id {} }
    dict create id [incr jobid] molid $molid frames $frames first $first last $last step $step dt $dt \
        serial $serial ids $ids meta $meta data $data k 0 t0 [clock milliseconds] \
        units [units] config [whole_config] nframes [molinfo $molid get numframes] coords $coords
}

# Compute frames of the job for about budget ms (all: -1). Returns the job,
# with k (frames done) advanced; it is done when k is the number of frames.
proc ::CVDash::Core::advance {j {budget -1}} {
    variable serial; variable synced
    if {[dict get $j serial] != $serial} { error "the configuration changed while the series were computed" }
    set m [dict get $j molid]
    if {![_mol_exists $m] || [module_molid] != $m} { error "the molecule of the series is gone" }
    set frames [dict get $j frames]
    set k [dict get $j k]
    set n [llength $frames]
    set ids [dict get $j ids]
    set meta [dict get $j meta]
    # column plan: what to read after each update
    set cvs {}; set bs {}; set fs {}
    foreach c [colvars] { lappend cvs $c }
    foreach b [biases] { lappend bs $b }
    set hasb [llength $bs]
    set data [dict get $j data]
    dict set j data {}
    # (lists grown in local variables: no copies)
    foreach id $ids { set col($id) [dict get $data $id] }
    set data {}
    # the columns of each colvar, named once: {colvar {} force-column} for
    # a scalar, {colvar {component columns} force-column} for a vector
    set plan {}
    foreach c $cvs {
        set comps {}
        if {![info exists col($c)]} {
            for {set i 1} {[info exists col($c\[$i\])]} {incr i} { lappend comps $c\[$i\] }
        }
        lappend plan $c $comps F:$c
    }
    set eplan [lmap b $bs {list $b E:$b}]
    set t0 [clock milliseconds]
    set synced {}
    while {$k < $n} {
        set f [lindex $frames $k]
        cv frame $f
        if {[catch {cv update} err]} { error "the module could not be updated at frame $f: [_msg $err]" }
        foreach {c comps fc} $plan {
            set v [cv colvar $c value]
            if {$comps eq ""} {
                lappend col($c) $v
            } else {
                if {[llength $v] != [llength $comps]} { error "colvar $c has [llength $v] components at frame $f, [llength $comps] before" }
                foreach x $v cc $comps { lappend col($cc) $x }
            }
        }
        if {$hasb} {
            foreach be $eplan { lappend col([lindex $be 1]) [cv bias [lindex $be 0] energy] }
            set E 0.0
            if {[catch {set E [cv getenergy]}]} { set E 0.0 }
            lappend col(E:total) $E
            foreach {c comps fc} $plan {
                set F [cv colvar $c getappliedforce]
                if {$comps eq ""} {
                    lappend col($fc) $F
                } else {
                    set s 0.0
                    foreach x $F { set s [expr {$s + $x * $x}] }
                    lappend col($fc) [expr {sqrt($s)}]
                }
            }
            set rms 0.0; set mx 0.0
            catch {set rms [cv getatomappliedforcesrms]}
            catch {set mx [cv getatomappliedforcesmax]}
            lappend col(atoms:rms) $rms
            lappend col(atoms:max) $mx
        }
        incr k
        if {$budget >= 0 && [clock milliseconds] - $t0 >= $budget} break
    }
    foreach id $ids { dict set data $id $col($id) }
    dict set j data $data
    dict set j k $k
    return $j
}

proc ::CVDash::Core::job_done {j} { expr {[dict get $j k] >= [llength [dict get $j frames]]} }
proc ::CVDash::Core::job_fraction {j} {
    set n [llength [dict get $j frames]]
    expr {$n ? double([dict get $j k]) / $n : 1.0}
}

# The series of a finished job, checked: every column as long as the
# frames; a value that is not a finite number (the module writes nan for an
# undefined colvar) becomes "", a missing value, which statistics and plots
# leave out.
proc ::CVDash::Core::finish {j} {
    if {![job_done $j]} { error "the series are not complete" }
    set n [llength [dict get $j frames]]
    set bad {}
    set data [dict get $j data]
    set plain [::CVDash::Stats::native_has plain]
    dict for {id v} $data {
        if {[llength $v] != $n} { error "column $id has [llength $v] values for $n frames" }
        # (a quick look first: the module writes numbers, almost always; the
        # compiled check reads the values as they are, the regexp needs the
        # column as one string)
        if {$plain ? ![::cvdash_native::plain $v] : [regexp -nocase {nan|inf|[^-+0-9.eE ]} $v]} {
            dict set data $id [lmap x $v {expr {[::CVDash::_finite $x] ? $x : ""}}]
            lappend bad $id
        }
    }
    dict create molid [dict get $j molid] frames [dict get $j frames] first [dict get $j first] \
        last [dict get $j last] step [dict get $j step] dt [dict get $j dt] serial [dict get $j serial] \
        ids [dict get $j ids] meta [dict get $j meta] data $data units [dict get $j units] \
        config [dict get $j config] nonfinite $bad nframes [dict get $j nframes] coords [dict get $j coords] \
        seconds [expr {([clock milliseconds] - [dict get $j t0]) / 1000.0}]
}

# Compute the series at once (scripts); returns them, unpublished.
proc ::CVDash::Core::run {first last step {dt 0} {progress ""}} {
    set j [prepare $first $last $step $dt]
    try {
        while {![job_done $j]} {
            set j [advance $j 200]
            if {$progress ne ""} { {*}$progress [job_fraction $j] "computing the series" }
        }
    } finally {
        catch {sync_frame}
    }
    finish $j
}

# Publish series: they replace the previous ones at once.
proc ::CVDash::Core::publish {res} {
    variable analysis; variable aserial
    _check_free
    set analysis $res
    incr aserial
    _forget_stats
    ::CVDash::Stats::clear
}

proc ::CVDash::Core::has_data {} { variable analysis; expr {[dict size $analysis] > 0} }
proc ::CVDash::Core::stale {} {
    variable analysis; variable serial
    expr {[has_data] && [dict get $analysis serial] != $serial}
}
proc ::CVDash::Core::frames {} {
    variable analysis
    expr {[has_data] ? [dict get $analysis frames] : {}}
}
proc ::CVDash::Core::dt {} {
    variable analysis
    expr {[has_data] ? [dict get $analysis dt] : 0}
}
proc ::CVDash::Core::set_dt {dt} {
    variable analysis
    if {![string is double -strict $dt] || $dt < 0} { error "the time per frame must be a number ≥ 0" }
    if {[has_data]} { dict set analysis dt $dt }
}

# The columns of the series and the imported ones.
proc ::CVDash::Core::columns {{kinds {}}} {
    variable analysis; variable ext
    set out {}
    if {[has_data]} {
        foreach id [dict get $analysis ids] {
            if {![llength $kinds] || [dict get $analysis meta $id kind] in $kinds} { lappend out $id }
        }
    }
    if {![llength $kinds] || "ext" in $kinds} {
        foreach e $ext {
            foreach nm [dict get $e names] { lappend out "traj:[dict get $e tag]:$nm" }
        }
    }
    return $out
}

proc ::CVDash::Core::meta {id} {
    variable analysis; variable ext
    if {[has_data] && [dict exists $analysis meta $id]} { return [dict get $analysis meta $id] }
    if {[regexp {^traj:([^:]+):(.*)$} $id -> tag nm]} {
        foreach e $ext {
            if {[dict get $e tag] eq $tag && $nm in [dict get $e names]} {
                return [dict create kind ext name $nm comp 0 label "$nm ([dict get $e tag])" unit "" periodic 0 \
                    color [lsearch [dict get $e names] $nm] file [dict get $e file]]
            }
        }
    }
    error "no column \"$id\""
}

# What is known of a column: its metadata in the series, or else what the
# colvar's configuration says (a colvar added since the series).
proc ::CVDash::Core::meta_or_info {id} {
    if {![catch {meta $id} m]} { return $m }
    set name $id; set comp 0
    regexp {^(.*)\[(\d+)\]$} $id -> name comp
    set u ""
    catch {set u [dict get [colvar_info $name] unit]}
    dict create kind cv name $name comp $comp label $id unit $u periodic 0
}

# The values of a column over the analysed frames (imported columns: at
# those frames, "" where the file has none).
proc ::CVDash::Core::values {id} {
    variable analysis; variable ext
    if {[has_data] && [dict exists $analysis data $id]} { return [dict get $analysis data $id] }
    if {[regexp {^traj:([^:]+):(.*)$} $id -> tag nm]} {
        foreach e $ext {
            if {[dict get $e tag] ne $tag} continue
            set d [dict get $e data $nm]
            set fr [expr {[has_data] ? [frames] : [_range 0 [expr {[llength $d] - 1}]]}]
            return [lmap f $fr {lindex $d $f}]
        }
    }
    error "no column \"$id\""
}

# The columns of colvars (their components).
proc ::CVDash::Core::columns_of {names} {
    set out {}
    foreach id [columns cv] {
        if {[dict get [meta $id] name] in $names} { lappend out $id }
    }
    return $out
}

# The index of the analysed frame nearest to VMD frame f.
proc ::CVDash::Core::frame_to_sample {f} {
    set fr [frames]
    set n [llength $fr]
    if {$n == 0} { return -1 }
    if {$f <= [lindex $fr 0]} { return 0 }
    if {$f >= [lindex $fr end]} { return [expr {$n - 1}] }
    set lo 0; set hi [expr {$n - 1}]
    while {$hi - $lo > 1} {
        set mid [expr {($lo + $hi) / 2}]
        if {[lindex $fr $mid] <= $f} { set lo $mid } else { set hi $mid }
    }
    expr {$f - [lindex $fr $lo] <= [lindex $fr $hi] - $f ? $lo : $hi}
}

# Statistics of a column (cached with the series). what: 1 all of
# Stats::describe; range: without the autocorrelation time, which costs the
# most; 0: what the table shows (Stats::mean_sd).
proc ::CVDash::Core::stats {id {what 1}} {
    variable info_cache; variable aserial
    # (what includes the less complete ones)
    foreach x [dict get {1 1 range {range 1} 0 {0 range 1}} $what] {
        if {[info exists info_cache(stats,$aserial,$x,$id)]} { return $info_cache(stats,$aserial,$x,$id) }
    }
    if {$what eq "1"} {
        set s [::CVDash::Stats::with_tau [stats $id range] [tau $id]]
    } else {
        set m [meta $id]
        set v [lsearch -all -inline -not -exact [values $id] ""]
        set per [dict get $m periodic]
        set period [expr {[dict exists $m period] ? [dict get $m period] : 360.0}]
        set s [expr {$what eq "range" ? [::CVDash::Stats::describe $v $per $period 0] : [::CVDash::Stats::mean_sd $v $per $period]}]
    }
    set info_cache(stats,$aserial,$what,$id) $s
}

# The autocorrelation time of a column takes a noticeable time to compute:
# a long series, not done yet, without the compiled backend.
proc ::CVDash::Core::tau_slow {id} {
    variable info_cache; variable aserial
    expr {!$::CVDash::Stats::native && [llength [values $id]] > 2000 && ![info exists info_cache(stats,$aserial,1,$id)]}
}

# The autocorrelation time {tau g} of a column, and its autocorrelation up
# to a lag, over its analysed frames k0..k1 (all by default). The
# autocovariances behind both are kept with the series (see Stats::_acov),
# so the table, the plot and export share them.
# {key values periodic period} of a column over k0..k1.
proc ::CVDash::Core::_acov_series {id k0 k1} {
    variable aserial
    set m [meta $id]
    set v [values $id]
    if {$k0 <= 0} { set k0 0 }
    if {$k1 eq "end" || $k1 >= [llength $v] - 1} { set k1 end }
    if {$k0 != 0 || $k1 ne "end"} { set v [lrange $v $k0 $k1] }
    list $aserial,$k0,$k1,$id $v [dict get $m periodic] [expr {[dict exists $m period] ? [dict get $m period] : 360.0}]
}
proc ::CVDash::Core::tau {id {k0 0} {k1 end}} {
    variable info_cache
    lassign [_acov_series $id $k0 $k1] key v per period
    if {![info exists info_cache(stats,tau,$key)]} {
        set info_cache(stats,tau,$key) [::CVDash::Stats::tau $v $per $period ::CVDash::Core::info_cache(stats,acov,$key)]
    }
    return $info_cache(stats,tau,$key)
}
proc ::CVDash::Core::acf {id maxlag {k0 0} {k1 end}} {
    lassign [_acov_series $id $k0 $k1] key v per period
    ::CVDash::Stats::acf $v $maxlag $per $period ::CVDash::Core::info_cache(stats,acov,$key)
}

#---------------------------------------------------------------------------
# Jobs
#---------------------------------------------------------------------------

# The running job (the window's), so that a change of the configuration
# can stop it.
proc ::CVDash::Core::start_job {j} { variable job; set job $j }
proc ::CVDash::Core::current_job {} { variable job; return $job }
proc ::CVDash::Core::cancel_job {} {
    variable job
    if {$job ne ""} {
        set job {}
        catch {sync_frame}
    }
}
proc ::CVDash::Core::end_job {} { variable job; set job {} }

#---------------------------------------------------------------------------
# Imported series (colvars.traj files)
#---------------------------------------------------------------------------

# Import colvars.traj files for molecule m: their columns, one value per
# frame. Returns the tag of the import.
proc ::CVDash::Core::import_traj {files {stride ""} {skip ""}} {
    variable molid; variable ext
    _check_free
    ensure
    set r [::CVDash::Traj::read $files]
    set nf [molinfo $molid get numframes]
    lassign [::CVDash::Traj::match [dict get $r steps] $nf $stride $skip] stride skip
    set data {}
    foreach nm [dict get $r names] {
        set col [dict get $r data $nm]
        set vals {}
        for {set f 0} {$f < $nf} {incr f} {
            set x [lindex $col [expr {$skip + $stride * $f}]]
            # a vector: its first component (the others are columns name[2] ...)
            lappend vals $x
        }
        dict set data $nm $vals
    }
    set base [file rootname [file tail [lindex $files 0]]]
    regsub -all {[^A-Za-z0-9_.-]} $base _ base
    set tag $base
    set k 1
    while {$tag in [lmap e $ext {dict get $e tag}]} { set tag $base~[incr k] }
    lappend ext [dict create tag $tag file [file normalize [lindex $files 0]] files [lmap f $files {file normalize $f}] \
        names [dict get $r names] data $data stride $stride skip $skip steps [llength [dict get $r steps]]]
    return $tag
}
proc ::CVDash::Core::remove_import {tag} {
    variable ext
    _check_free
    set ext [lmap e $ext {expr {[dict get $e tag] eq $tag ? [continue] : $e}}]
    _forget_stats $tag
}
proc ::CVDash::Core::imports {} { variable ext; return $ext }

# One line on the state of things.
proc ::CVDash::Core::summary {} {
    variable molid; variable analysis
    if {![_mol_exists $molid]} { return "No molecule." }
    set t "[llength [colvars]] colvars, [llength [biases]] biases on molecule $molid ([molinfo $molid get name]), [units] units"
    if {[has_data]} {
        append t "; series of [llength [dict get $analysis frames]] frames"
        if {[stale]} { append t " (the configuration has changed since)" }
    }
    return "$t."
}
