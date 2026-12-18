#
# Colvars Dashboard - collective variables in VMD
#
#   GUI:        Extensions > Analysis > Colvars Dashboard, or `cv_dashboard`
#   Scripting:  cvdash ?-mol m? ?-first 0 -last -1 -step 1 -dt 0?   compute the series
#               cvdash attach ?molid|top?          cvdash units ?real|gromacs|metal|electron?
#               cvdash config text ?-replace {names}?   cvdash load file   cvdash save file
#               cvdash text ?name?   cvdash list ?colvars|biases?   cvdash info
#               cvdash delete name ...   cvdash duplicate name ...   cvdash reset
#               cvdash auto protein|labels         cvdash restrain colvar ... ?-k 10?
#               cvdash value name   cvdash columns   cvdash series column   cvdash stats ?column?
#               cvdash traj load file ... ?-stride n -skip n?   cvdash traj save file ?-all 0?
#               cvdash view atoms|grads|forces|rot|volmaps on|off   cvdash view targets {cvs} ?{biases}?
#               cvdash view clear   cvdash focus colvar ...
#               cvdash export dir ?-prefix p? ?-items {...}?
#               cvdash session save|load file ?options?
#               cvdash figures dir ?-plots {...}? ...   cvdash movie file ?-plots {...}? ...
#
# The Colvars module of VMD (the "cv" command) computes every colvar and
# bias; the dashboard edits its configuration and shows its values.
#

package require Tcl 8.6

namespace eval ::CVDash {
    # The version is a date (in the file VERSION), as Tcl package versions
    # are: 2026.11.28
    variable version [apply {{} {
        set fh [open [file join [file dirname [info script]] VERSION]]
        try { string map {- .} [string trim [gets $fh]] } finally { close $fh }
    }}]
    variable libdir [file join [file dirname [file normalize [info script]]] lib]
    # Each colvar and bias has a VMD colour id, in this order (distinct
    # colours first; no white, black or silver), so that the plots show it
    # in the colour of its atoms, gradients and forces in the 3D view.
    variable color_ids {0 1 7 3 11 10 4 9 12 5 15 13 14 20 23 25 27 29 31 22 2 18 26 32 17 19 21 24 28 30}
}

package provide cv_dashboard $::CVDash::version

# The modules hold display glyphs (Å, °, Δ, ×): read them as UTF-8
# whatever the system encoding is.
foreach f {config.tcl core.tcl stats.tcl traj.tcl viz3d.tcl export.tcl session.tcl prefs.tcl llm.tcl} {
    source -encoding utf-8 [file join $::CVDash::libdir $f]
}
# Tk parts are loaded lazily: text-mode VMD has no Tk.
proc ::CVDash::_load_tk {} {
    if {[namespace exists ::CVDash::GUI]} return
    package require Tk 8.5
    foreach f {fonts.tcl theme.tcl tooltip.tcl colormaps.tcl icons.tcl plotlib.tcl plots.tcl
               figures.tcl movie.tcl llm_gui.tcl editor.tcl gui.tcl gui_io.tcl gui_opts.tcl} {
        source -encoding utf-8 [file join $::CVDash::libdir $f]
    }
}

# Open the window. VMD's menu calls this command (see loadplugins.tcl in
# VMD): it must return the toplevel.
proc cv_dashboard {} {
    ::CVDash::_load_tk
    ::CVDash::GUI::show
}

proc cvdash {args} {
    if {[llength $args] == 0} { return [cv_dashboard] }
    set sub [lindex $args 0]
    if {![string match -* $sub]} {
        set cmds {attach config load save text list info delete duplicate reset units auto restrain
                  value columns series stats traj view focus export session figures movie}
        if {$sub ni $cmds} {
            error "cvdash: unknown subcommand \"$sub\" (valid: [join $cmds {, }], or -option value pairs to compute the series)"
        }
        return [::CVDash::_api_$sub {*}[lrange $args 1 end]]
    }
    return [::CVDash::_api_compute {*}$args]
}

#---------------------------------------------------------------------------
# Helpers
#---------------------------------------------------------------------------

proc ::CVDash::color_id {k} {
    variable color_ids
    if {$k < 0} { set k 0 }
    lindex $color_ids [expr {$k % [llength $color_ids]}]
}

# Parse "-name value" pairs against a dict of defaults.
proc ::CVDash::_opts {what defaults argl} {
    if {[llength $argl] % 2} { error "$what: options must come in -name value pairs (got: $argl)" }
    foreach {k v} $argl {
        if {![dict exists $defaults $k]} {
            error "$what: unknown option $k (valid: [join [dict keys $defaults] {, }])"
        }
        dict set defaults $k $v
    }
    return $defaults
}

# A number that is neither NaN nor infinite (NaN makes expr raise an error:
# it is caught).
proc ::CVDash::_finite {v} {
    if {![string is double -strict $v]} { return 0 }
    if {[catch {expr {abs($v) < 1e300}} ok]} { return 0 }
    return $ok
}

proc ::CVDash::_bool {what v} {
    if {![string is boolean -strict $v]} { error "$what must be a boolean, got \"$v\"" }
    expr {$v ? 1 : 0}
}

# An output file must go into an existing, writable folder and not be one.
proc ::CVDash::_check_out_file {what opt f} {
    if {$f eq ""} { error "$what: no $opt name" }
    if {[file isdirectory $f]} { error "$what: \"$f\" is a folder, not a file" }
    set d [file dirname [file normalize $f]]
    if {![file isdirectory $d]} { error "$what: the folder \"$d\" does not exist" }
    if {![file writable $d]} { error "$what: the folder \"$d\" is not writable" }
}

# Write a text file atomically: a temporary file, then a rename.
proc ::CVDash::_write_text {file text} {
    _check_out_file "writing" file $file
    set tmp "$file.tmp[pid]"
    try {
        set fh [open $tmp w]
        fconfigure $fh -encoding utf-8
        try { puts -nonewline $fh $text } finally { close $fh }
        file rename -force $tmp $file
    } on error {msg opts} {
        file delete -force $tmp
        return -options $opts $msg
    }
    return $file
}

proc ::CVDash::_mol {what m} {
    if {$m eq "top"} { set m [molinfo top] }
    if {![::CVDash::Core::_mol_exists $m]} { error "$what: no molecule \"$m\" (loaded: [molinfo list])" }
    return $m
}

proc ::CVDash::_gui_open {} {
    expr {[namespace exists ::CVDash::GUI] && [winfo exists $::CVDash::GUI::w]}
}
# After a script changed the configuration or the series.
proc ::CVDash::_refresh_gui {{what config}} {
    if {![_gui_open]} return
    if {$what eq "series"} { ::CVDash::GUI::series_changed } else { ::CVDash::GUI::config_changed }
}

proc ::CVDash::_say {quiet msg} {
    if {!$quiet} { puts "CVDash) $msg" }
}

# Progress on the console, at most every 10%.
proc ::CVDash::_console_progress {frac msg} {
    variable last_pct
    set p [expr {int($frac * 10)}]
    if {![info exists last_pct] || $p != $last_pct} {
        set last_pct $p
        if {$frac < 1.0 && $frac >= 0.1} { puts "CVDash) [format %3d [expr {int(100 * $frac)}]]%  $msg" }
    }
}

# Warnings of the last change of the configuration, on the console.
proc ::CVDash::_warn {quiet} {
    foreach w $::CVDash::Core::warnings { _say $quiet "warning: $w" }
}

#---------------------------------------------------------------------------
# cvdash -option value ...: compute the series
#---------------------------------------------------------------------------

proc ::CVDash::_api_compute {args} {
    set what cvdash
    set o [_opts $what {-mol "" -first 0 -last -1 -step 1 -dt 0 -quiet 0} $args]
    set quiet [_bool "$what: -quiet" [dict get $o -quiet]]
    if {[dict get $o -mol] ne ""} {
        if {[catch {::CVDash::Core::attach [_mol $what [dict get $o -mol]]} err]} { error "$what: $err" }
    } elseif {[catch {::CVDash::Core::ensure} err]} {
        error "$what: $err"
    }
    if {![llength [::CVDash::Core::colvars]]} { error "$what: no colvars are defined (cvdash config, cvdash load, cvdash auto)" }
    ::CVDash::Core::cancel_job
    set pr [expr {$quiet ? "" : "::CVDash::_console_progress"}]
    if {[catch {::CVDash::Core::run [dict get $o -first] [dict get $o -last] [dict get $o -step] [dict get $o -dt] $pr} res]} {
        error "$what: $res"
    }
    ::CVDash::Core::publish $res
    _refresh_gui series
    set n [llength [dict get $res frames]]
    _say $quiet [format "series of %d colvars and %d biases over %d frames (%.2f s)" \
        [llength [::CVDash::Core::colvars]] [llength [::CVDash::Core::biases]] $n [dict get $res seconds]]
    if {[llength [dict get $res nonfinite]]} {
        _say $quiet "warning: not a number at some frames (left out as missing values): [join [dict get $res nonfinite] {, }]"
    }
    _api_info
}

proc ::CVDash::_api_info {args} {
    if {[llength $args]} { error "usage: cvdash info" }
    set m $::CVDash::Core::molid
    set out [dict create molid $m version [::CVDash::Core::version] units [::CVDash::Core::units] \
        colvars [::CVDash::Core::colvars] biases [::CVDash::Core::biases]]
    if {[::CVDash::Core::has_data]} {
        set fr [::CVDash::Core::frames]
        dict set out frames [llength $fr]
        dict set out first [lindex $fr 0]
        dict set out last [lindex $fr end]
        dict set out columns [llength [::CVDash::Core::columns]]
        dict set out stale [::CVDash::Core::stale]
    }
    set im [lmap e [::CVDash::Core::imports] {dict get $e tag}]
    if {[llength $im]} { dict set out imported $im }
    # the compiled backend (autocorrelation), and why not when it is not used
    dict set out native $::CVDash::Stats::native
    if {!$::CVDash::Stats::native} { dict set out native_note $::CVDash::Stats::native_note }
    return $out
}

#---------------------------------------------------------------------------
# The configuration
#---------------------------------------------------------------------------

proc ::CVDash::_api_attach {args} {
    if {[llength $args] > 1} { error "usage: cvdash attach ?molid|top?" }
    if {[llength $args] == 0} {
        ::CVDash::Core::sync
        return $::CVDash::Core::molid
    }
    set m [_mol "cvdash attach" [lindex $args 0]]
    if {[catch {::CVDash::Core::attach $m} err]} { error "cvdash attach: $err" }
    _warn 0
    _refresh_gui
    return $m
}

proc ::CVDash::_api_config {args} {
    if {[llength $args] < 1} { error "usage: cvdash config text ?-replace {names}? ?-quiet 0?" }
    set text [lindex $args 0]
    set o [_opts "cvdash config" {-replace {} -quiet 0} [lrange $args 1 end]]
    if {[catch {::CVDash::Core::apply $text [dict get $o -replace]} r]} { error "cvdash config: $r" }
    _warn [dict get $o -quiet]
    _refresh_gui
    return $r
}

proc ::CVDash::_api_load {args} {
    if {[llength $args] != 1} { error "usage: cvdash load file" }
    if {[catch {::CVDash::Core::load_file [lindex $args 0]} r]} { error "cvdash load: $r" }
    _warn 0
    _refresh_gui
    return $r
}

proc ::CVDash::_api_save {args} {
    if {[llength $args] != 1} { error "usage: cvdash save file" }
    if {[catch {::CVDash::Core::save_file [lindex $args 0]} r]} { error "cvdash save: $r" }
    return $r
}

# The configuration, or the text of one colvar or bias.
proc ::CVDash::_api_text {args} {
    if {[llength $args] > 1} { error "usage: cvdash text ?name?" }
    ::CVDash::Core::sync
    if {[llength $args] == 0} { return [::CVDash::Core::whole_config] }
    set n [lindex $args 0]
    if {$n in [::CVDash::Core::colvars]} { return [::CVDash::Core::object_text colvar $n] }
    if {$n in [::CVDash::Core::biases]} { return [::CVDash::Core::object_text bias $n] }
    error "cvdash text: no colvar or bias named \"$n\""
}

proc ::CVDash::_api_list {args} {
    if {[llength $args] > 1 || ([llength $args] == 1 && [lindex $args 0] ni {colvars biases})} {
        error "usage: cvdash list ?colvars|biases?"
    }
    ::CVDash::Core::sync
    if {[lindex $args 0] eq "biases"} { return [::CVDash::Core::biases] }
    return [::CVDash::Core::colvars]
}

proc ::CVDash::_api_delete {args} {
    if {![llength $args]} { error "usage: cvdash delete name ..." }
    if {[catch {::CVDash::Core::delete $args} r]} { error "cvdash delete: $r" }
    _refresh_gui
    return $r
}

proc ::CVDash::_api_duplicate {args} {
    if {![llength $args]} { error "usage: cvdash duplicate name ..." }
    if {[catch {::CVDash::Core::duplicate $args} r]} { error "cvdash duplicate: $r" }
    _refresh_gui
    return $r
}

proc ::CVDash::_api_reset {args} {
    if {[llength $args]} { error "usage: cvdash reset" }
    ::CVDash::Core::reset
    _refresh_gui
    return {}
}

proc ::CVDash::_api_units {args} {
    if {[llength $args] > 1} { error "usage: cvdash units ?real|gromacs|metal|electron?" }
    if {[llength $args] == 0} { return [::CVDash::Core::units] }
    if {[catch {::CVDash::Core::units [lindex $args 0]} r]} { error "cvdash units: $r" }
    _refresh_gui
    return $r
}

# Automatic colvars: of the protein and nucleic acids, or of VMD's labels.
proc ::CVDash::_api_auto {args} {
    set usage "usage: cvdash auto protein|labels"
    if {[llength $args] != 1 || [lindex $args 0] ni {protein labels}} { error $usage }
    if {[catch {::CVDash::Core::ensure} err]} { error "cvdash auto: $err" }
    set m $::CVDash::Core::molid
    set taken [concat [::CVDash::Core::colvars] [::CVDash::Core::biases]]
    if {[lindex $args 0] eq "protein"} {
        set cvs [::CVDash::Config::auto_colvars $m $taken]
        if {![llength $cvs]} { error "cvdash auto: no protein or nucleic acid (or its colvars exist already)" }
    } else {
        set cvs [::CVDash::Config::from_labels $m $taken]
        if {![llength $cvs]} { error "cvdash auto: no bond, angle or dihedral labels of molecule $m are shown" }
    }
    set text [join [dict values $cvs] \n\n]
    if {[catch {::CVDash::Core::apply $text} r]} { error "cvdash auto: $r" }
    _refresh_gui
    return $r
}

# A harmonic restraint on colvars, centred on their values at VMD's current
# frame.
proc ::CVDash::_api_restrain {args} {
    set i [lsearch -glob $args -*]
    set cvs [expr {$i < 0 ? $args : [lrange $args 0 [expr {$i - 1}]]}]
    set o [_opts "cvdash restrain" {-k 10.0 -name ""} [expr {$i < 0 ? {} : [lrange $args $i end]}]]
    if {![llength $cvs]} { error "usage: cvdash restrain colvar ... ?-k 10? ?-name n?" }
    if {![_finite [dict get $o -k]] || [dict get $o -k] < 0} { error "cvdash restrain: -k must be a number ≥ 0" }
    ::CVDash::Core::sync_frame
    set centers {}
    foreach c $cvs {
        if {$c ni [::CVDash::Core::colvars]} { error "cvdash restrain: no colvar named \"$c\"" }
        lappend centers [cv colvar $c value]
    }
    set t [::CVDash::Config::harmonic_text $cvs $centers [dict get $o -k]]
    if {[dict get $o -name] ne ""} {
        set t [dict get [::CVDash::Config::rename_block [dict create text $t name ""] [dict get $o -name]] text]
    }
    if {[catch {::CVDash::Core::apply $t} r]} { error "cvdash restrain: $r" }
    _refresh_gui
    return $r
}

#---------------------------------------------------------------------------
# Values and series
#---------------------------------------------------------------------------

proc ::CVDash::_api_value {args} {
    if {[llength $args] != 1} { error "usage: cvdash value name" }
    set n [lindex $args 0]
    if {[catch {::CVDash::Core::sync_frame} err]} { error "cvdash value: $err" }
    if {$n in [::CVDash::Core::colvars]} { return [cv colvar $n value] }
    if {$n in [::CVDash::Core::biases]} { return [cv bias $n energy] }
    error "cvdash value: no colvar or bias named \"$n\""
}

proc ::CVDash::_api_columns {args} {
    if {[llength $args]} { error "usage: cvdash columns" }
    ::CVDash::Core::columns
}

# The values of a column: {frames values}.
proc ::CVDash::_api_series {args} {
    if {[llength $args] != 1} { error "usage: cvdash series column" }
    if {![::CVDash::Core::has_data] && ![llength [::CVDash::Core::imports]]} { error "cvdash series: no series (cvdash -first 0 ...)" }
    if {[catch {::CVDash::Core::values [lindex $args 0]} v]} { error "cvdash series: $v (columns: [join [::CVDash::Core::columns] {, }])" }
    list [::CVDash::Core::frames] $v
}

# Statistics of a column, or of every column: {column {n mean sd ...} ...}.
proc ::CVDash::_api_stats {args} {
    if {[llength $args] > 1} { error "usage: cvdash stats ?column?" }
    if {![::CVDash::Core::has_data]} { error "cvdash stats: no series (cvdash -first 0 ...)" }
    set ids [expr {[llength $args] ? $args : [::CVDash::Core::columns]}]
    set out {}
    foreach id $ids {
        if {[catch {::CVDash::Core::stats $id} s]} { error "cvdash stats: $s" }
        set r {}
        dict for {k v} $s { dict set r $k [expr {[_finite $v] && ![string is integer -strict $v] ? [format %.6g $v] : $v}] }
        dict set out $id $r
    }
    expr {[llength $args] ? [dict get $out [lindex $args 0]] : $out}
}

#---------------------------------------------------------------------------
# colvars.traj files
#---------------------------------------------------------------------------

proc ::CVDash::_api_traj {args} {
    set usage "usage: cvdash traj load file ... ?-stride n? ?-skip n? | traj save file ?-all 0? | traj remove tag"
    set sub [lindex $args 0]
    switch -- $sub {
        load {
            set rest [lrange $args 1 end]
            set i [lsearch -glob $rest -*]
            set files [expr {$i < 0 ? $rest : [lrange $rest 0 [expr {$i - 1}]]}]
            set o [_opts "cvdash traj load" {-stride "" -skip ""} [expr {$i < 0 ? {} : [lrange $rest $i end]}]]
            if {![llength $files]} { error $usage }
            if {[catch {::CVDash::Core::import_traj $files [dict get $o -stride] [dict get $o -skip]} r]} {
                error "cvdash traj load: $r"
            }
            _refresh_gui series
            return $r
        }
        save {
            if {[llength $args] < 2} { error $usage }
            set o [_opts "cvdash traj save" {-all 0} [lrange $args 2 end]]
            if {[catch {::CVDash::Core::ensure} err]} { error "cvdash traj save: $err" }
            set m $::CVDash::Core::molid
            set fr [expr {[dict get $o -all] || ![::CVDash::Core::has_data] ?
                [::CVDash::Core::frame_list $m 0 -1 1] : [::CVDash::Core::frames]}]
            if {[catch {::CVDash::Traj::write_module [lindex $args 1] $fr} r]} { error "cvdash traj save: $r" }
            return $r
        }
        remove {
            if {[llength $args] != 2} { error $usage }
            ::CVDash::Core::remove_import [lindex $args 1]
            _refresh_gui series
            return {}
        }
        default { error $usage }
    }
}

#---------------------------------------------------------------------------
# The 3D view
#---------------------------------------------------------------------------

proc ::CVDash::_api_view {args} {
    set usage "usage: cvdash view atoms|grads|forces|rot|volmaps on|off | view targets {colvars} ?{biases}? | view set option value ... | view clear"
    set sub [lindex $args 0]
    switch -- $sub {
        atoms - grads - forces - rot - volmaps {
            if {[llength $args] != 2} { error $usage }
            if {[catch {::CVDash::Viz::show $sub [lindex $args 1]} err]} { error "cvdash view: $err" }
        }
        targets {
            if {[llength $args] < 2 || [llength $args] > 3} { error $usage }
            foreach c [lindex $args 1] { if {$c ni [::CVDash::Core::colvars]} { error "cvdash view: no colvar named \"$c\"" } }
            foreach b [lindex $args 2] { if {$b ni [::CVDash::Core::biases]} { error "cvdash view: no bias named \"$b\"" } }
            ::CVDash::Viz::set_targets [lindex $args 1] [lindex $args 2]
        }
        set {
            set o [lrange $args 1 end]
            if {![llength $o] || [llength $o] % 2} { error $usage }
            foreach {k v} $o {
                set k [string trimleft $k -]
                if {![info exists ::CVDash::Viz::O($k)] || $k in {atoms grads forces rot volmaps}} {
                    error "cvdash view set: unknown option \"$k\" (valid: [join [lsort [lsearch -all -inline -not -regexp [array names ::CVDash::Viz::O] {^(atoms|grads|forces|rot|volmaps)$}]] {, }])"
                }
                if {![::CVDash::Viz::valid_option $k $v]} { error "cvdash view set: \"$v\" is not a valid value of $k" }
                set ::CVDash::Viz::O($k) $v
            }
            ::CVDash::Viz::schedule
        }
        clear {
            foreach k {atoms grads forces rot volmaps} { set ::CVDash::Viz::O($k) 0 }
            ::CVDash::Viz::clear_all
            ::CVDash::Viz::schedule
            return {}
        }
        default { error $usage }
    }
    # (drawn now, so that scripts can render right after)
    ::CVDash::Viz::redraw
    set out {}
    foreach k {atoms grads forces rot volmaps} { dict set out $k $::CVDash::Viz::O($k) }
    dict set out targets $::CVDash::Viz::targets
    dict set out biases $::CVDash::Viz::btargets
    return $out
}

proc ::CVDash::_api_focus {args} {
    if {![llength $args]} { error "usage: cvdash focus colvar ..." }
    if {[catch {::CVDash::Viz::focus $args} r]} { error "cvdash focus: $r" }
    return $r
}

#---------------------------------------------------------------------------
# Files: export, sessions, figures, movies
#---------------------------------------------------------------------------

proc ::CVDash::_api_export {args} {
    if {[llength $args] < 1} { error "usage: cvdash export dir ?-prefix name? ?-items {...}?" }
    set dir [lindex $args 0]
    set o [_opts "cvdash export" {-prefix cvdash -items ""} [lrange $args 1 end]]
    if {[catch {::CVDash::Export::bundle $dir [dict get $o -prefix] [dict get $o -items]} r]} { error "cvdash export: $r" }
    return $r
}

proc ::CVDash::_api_session {args} {
    set usage "usage: cvdash session save|load file ?options?"
    if {[llength $args] < 2} { error $usage }
    lassign $args sub file
    set rest [lrange $args 2 end]
    switch -- $sub {
        save {
            _opts "cvdash session save" {} $rest
            set gui $::CVDash::Session::pending_gui
            if {[_gui_open]} { set gui [::CVDash::GUI::session_state] }
            if {[catch {::CVDash::Session::save $file $gui} r]} { error "cvdash session save: $r" }
            return $r
        }
        load {
            set o [_opts "cvdash session load" {-mol auto -trust 0} $rest]
            set trust [_bool "cvdash session load: -trust" [dict get $o -trust]]
            if {[catch {::CVDash::Session::read_file $file} d]} { error "cvdash session load: $d" }
            set m [dict get $o -mol]
            set loaded 0
            set warnings {}
            if {$m eq "auto"} {
                lassign [::CVDash::Session::find_molecule $d] m how
                if {$m < 0} {
                    if {[catch {::CVDash::Session::load_molecule $d} m]} { error "cvdash session load: $m" }
                    set loaded 1
                } elseif {$how ne "files"} {
                    lappend warnings "molecule $m was chosen because it has the same number of atoms\
                        [expr {$how eq "name" ? "and name " : ""}]as the session's molecule, not the same files"
                }
            } elseif {$m eq "load"} {
                if {[catch {::CVDash::Session::load_molecule $d} m]} { error "cvdash session load: $m" }
                set loaded 1
            } else {
                set m [_mol "cvdash session load" $m]
            }
            if {[catch {::CVDash::Session::restore $d $m $trust} w]} {
                if {$loaded} { catch {mol delete $m} }
                _refresh_gui
                error "cvdash session load: $w"
            }
            lappend warnings {*}$w
            foreach x $warnings { puts "CVDash) warning: $x" }
            set ::CVDash::Session::pending_gui {}
            if {[_gui_open]} {
                ::CVDash::GUI::config_changed 0
                ::CVDash::GUI::series_changed
                ::CVDash::GUI::apply_session_state [dict get $d gui]
            } else {
                set ::CVDash::Session::pending_gui [dict get $d gui]
            }
            return [list $m [::CVDash::Core::colvars] [::CVDash::Core::biases]]
        }
        default { error $usage }
    }
}

proc ::CVDash::_api_figures {args} {
    if {[llength $args] < 1} { error "usage: cvdash figures dir ?-option value ...?" }
    if {[catch {_load_tk} err]} { error "cvdash figures needs Tk (VMD with a graphics window): $err" }
    set o [_opts "cvdash figures" {-plots {timeline dist pair energy forces corr} -3d 0 -renderer snapshot -white 1
        -width 900 -height 560 -formats {pdf png} -dpi 300 -letters 0 -cursor 1 -sheet 0 -cols 2 -scale 1.0
        -prefix cvdash} [lrange $args 1 end]]
    set f [dict create dir [lindex $args 0]]
    foreach {k v} $o { dict set f [expr {$k eq "-3d" ? "three_d" : [string range $k 1 end]}] $v }
    if {[catch {::CVDash::Figures::create $f} r]} { error "cvdash figures: $r" }
    lassign $r files warnings
    foreach w $warnings { puts "CVDash) warning: $w" }
    return $files
}

proc ::CVDash::_api_movie {args} {
    set what "cvdash movie"
    if {[llength $args] < 1} { error "usage: $what file ?-option value ...?" }
    if {[catch {_load_tk} err]} { error "$what needs Tk (VMD with a graphics window): $err" }
    set o [_opts $what {-plots {timeline} -3d 0 -renderer snapshot -white 1 -first 0 -last -1 -step 1
        -fps 15 -width 1280 -height 720 -format auto -caption 1 -cursor 1 -shape screen -fit 1 -quiet 0} [lrange $args 1 end]]
    set quiet [_bool "$what: -quiet" [dict get $o -quiet]]
    set m [dict create file [lindex $args 0]]
    foreach {k v} $o {
        if {$k eq "-quiet"} continue
        dict set m [expr {$k eq "-3d" ? "three_d" : [string range $k 1 end]}] $v
    }
    set pr [expr {$quiet ? "" : "::CVDash::_console_progress"}]
    if {[catch {::CVDash::Movie::make $m $pr} r]} { error "$what: $r" }
    lassign $r file warnings
    foreach w $warnings { puts "CVDash) warning: $w" }
    return $file
}
