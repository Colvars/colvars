#
# Colvars Dashboard - sessions (no Tk dependency)
#
# A session file is gzip-compressed UTF-8 text:
#     CVDashSession <format>\n<Tcl dictionary>
# The dictionary is parsed as data and never evaluated. Keys:
#   format plugin created
#   molecule  {name numatoms numframes files types}
#   config    the configuration text
#   analysis  the series (Core::analysis), or {}
#   ext       the imported series
#   viz       the 3D view: {options {...} targets {...} biases {...}}
#   gui       window state (plot settings, selection, tab), optional
# Everything is checked before anything changes. A configuration that
# makes the module run Tcl code (sourceTclFile, scripted colvars) is
# refused unless the session is trusted.
#

namespace eval ::CVDash::Session {
    variable format 1
    variable magic "CVDashSession"
    variable ext .cvdash
    variable pending_gui {}   ;# window state of a session loaded before the window was opened
    variable max_bytes 400000000   ;# the largest session read, compressed or not
}

# Decompress gzip data, refusing more than cap bytes of text (a small file
# can expand a thousandfold).
proc ::CVDash::Session::_gunzip {raw cap} {
    set z [zlib stream gunzip]
    set out ""
    try {
        set n [string length $raw]
        for {set i 0} {$i <= $n && ![$z eof]} {incr i 65536} {
            if {$i < $n} {
                $z put [string range $raw $i [expr {$i + 65535}]]
            } else {
                $z put -finalize ""
            }
            # (get gives a buffer at a time: drain it)
            while {[set d [$z get 1048576]] ne ""} {
                append out $d
                if {[string length $out] > $cap} { error "it expands beyond [expr {$cap / 1000000}] MB" }
            }
        }
    } finally {
        $z close
    }
    return $out
}

proc ::CVDash::Session::_mol_record {m} {
    if {![::CVDash::Core::_mol_exists $m]} { return {} }
    dict create name [molinfo $m get name] numatoms [molinfo $m get numatoms] \
        numframes [molinfo $m get numframes] \
        files [lindex [molinfo $m get filename] 0] \
        types [lindex [molinfo $m get filetype] 0]
}

proc ::CVDash::Session::capture {{gui {}}} {
    variable format
    set a $::CVDash::Core::analysis
    if {[dict size $a]} { dict unset a molid }
    set viz [dict create options [array get ::CVDash::Viz::O] targets $::CVDash::Viz::targets \
        biases $::CVDash::Viz::btargets]
    dict create format $format plugin $::CVDash::version \
        created [clock format [clock seconds] -format "%Y-%m-%dT%H:%M:%S"] \
        molecule [_mol_record $::CVDash::Core::molid] config [::CVDash::Core::whole_config] \
        analysis $a ext $::CVDash::Core::ext viz $viz gui $gui
}

# Write a session file, atomically (a temporary file, then a rename).
proc ::CVDash::Session::save {file {gui {}}} {
    variable magic; variable format
    if {![::CVDash::Core::_mol_exists $::CVDash::Core::molid]} { error "nothing to save: no molecule" }
    if {[file isdirectory $file]} { error "\"$file\" is a folder, not a session file" }
    set d [file dirname [file normalize $file]]
    if {![file isdirectory $d]} { error "the folder \"$d\" does not exist" }
    # (the folder it is saved in: files next to it, or beside, are found
    # again when the session and its files are moved together)
    set c [capture $gui]
    dict set c saved_dir $d
    set text "$magic $format\n$c\n"
    set bytes [zlib gzip [encoding convertto utf-8 $text] -level 6]
    set tmp "$file.tmp[pid]"
    try {
        set fh [open $tmp wb]
        try { puts -nonewline $fh $bytes } finally { close $fh }
        file rename -force $tmp $file
    } on error {msg opts} {
        file delete -force $tmp
        return -options $opts $msg
    }
    return $file
}

# Read and check a session file; returns its dictionary.
proc ::CVDash::Session::read_file {file} {
    variable magic; variable format
    set t [file tail $file]
    if {![file readable $file] || [file isdirectory $file]} { error "cannot read \"$file\"" }
    variable max_bytes
    if {[file size $file] > $max_bytes} { error "\"$t\" is too large for a session" }
    set fh [open $file rb]
    try { set raw [read $fh $max_bytes] } finally { close $fh }
    if {[string range $raw 0 1] eq "\x1f\x8b"} {
        if {[catch {_gunzip $raw $max_bytes} raw]} {
            error "\"$t\" is corrupt ([expr {[string match "*expands*" $raw] ? $raw : "bad gzip data"}])"
        }
    }
    if {[catch {encoding convertfrom utf-8 $raw} text]} { error "\"$t\" is not a text file" }
    set nl [string first \n $text]
    if {$nl < 0} { error "\"$t\" is not a Colvars Dashboard session" }
    set head [string range $text 0 [expr {$nl - 1}]]
    if {[catch {lindex $head 0} word] || $word ne $magic} { error "\"$t\" is not a Colvars Dashboard session" }
    set ver [lindex $head 1]
    if {![string is integer -strict $ver] || $ver < 1} { error "\"$t\": bad session header" }
    if {$ver > $format} { error "\"$t\" uses session format $ver; this plugin reads up to $format" }
    set d [string range $text [expr {$nl + 1}] end]
    if {[catch {dict size $d}]} { error "\"$t\" is corrupt (not a dictionary)" }
    foreach k {molecule config analysis gui} {
        if {![dict exists $d $k]} { error "\"$t\" is incomplete (no \"$k\")" }
    }
    foreach k {molecule analysis gui} {
        if {[catch {dict size [dict get $d $k]}]} { error "\"$t\" is corrupt (\"$k\")" }
    }
    if {[string length [dict get $d config]] > 50000000} { error "\"$t\": the configuration is too large" }
    set mol [dict get $d molecule]
    foreach k {numatoms numframes} {
        if {[dict exists $mol $k] && (![string is integer -strict [dict get $mol $k]] || [dict get $mol $k] < 0)} {
            error "\"$t\" is corrupt (molecule $k)"
        }
    }
    foreach k {files types name} {
        if {[dict exists $mol $k] && ![string is list [dict get $mol $k]]} { error "\"$t\" is corrupt (molecule $k)" }
    }
    if {[catch {::CVDash::Config::split_config [dict get $d config]} err]} { error "\"$t\": the configuration is not valid: $err" }
    if {[dict size [dict get $d analysis]] && [catch {check_analysis [dict get $d analysis]} err]} { error "\"$t\": $err" }
    if {[dict exists $d ext] && [catch {check_ext [dict get $d ext]} err]} { error "\"$t\": $err" }
    if {[dict exists $d viz] && [catch {dict size [dict get $d viz]}]} { error "\"$t\" is corrupt (\"viz\")" }
    # (where it is read from, for the files moved with it; the folder it
    # was saved in is only ever compared with file names)
    if {[dict exists $d saved_dir] && ([catch {file pathtype [dict get $d saved_dir]} pt] || $pt ne "absolute")} {
        dict unset d saved_dir
    }
    dict set d loaded_from [file normalize $file]
    return $d
}

proc ::CVDash::Session::_int {v {lo 0}} { expr {[string is integer -strict $v] && $v >= $lo} }
# A list of n numbers ("" for a missing value).
proc ::CVDash::Session::_nums {l n} {
    if {![string is list $l] || [llength $l] != $n} { return 0 }
    # (all plain numbers, as written: the compiled check; else one by one)
    if {[::CVDash::Stats::native_has plain] && [::cvdash_native::plain $l 1]} { return 1 }
    foreach x $l { if {$x ne "" && ![::CVDash::_finite $x]} { return 0 } }
    return 1
}

# The series of a session: every value the plugin uses as a number, an
# index or a list.
proc ::CVDash::Session::check_analysis {a} {
    set bad "the series are corrupt"
    foreach k {frames ids meta data dt step first} { if {![dict exists $a $k]} { error "$bad (no $k)" } }
    set fr [dict get $a frames]
    if {![string is list $fr] || [llength $fr] == 0} { error "$bad (frames)" }
    set prev -1
    foreach f $fr { if {![_int $f] || $f <= $prev} { error "$bad (frames)" }; set prev $f }
    if {![::CVDash::_finite [dict get $a dt]] || [dict get $a dt] < 0} { error "$bad (dt)" }
    if {![_int [dict get $a step] 1] || ![_int [dict get $a first]]} { error "$bad (step)" }
    set ids [dict get $a ids]
    if {![string is list $ids]} { error "$bad (columns)" }
    if {[catch {dict size [dict get $a meta]}] || [catch {dict size [dict get $a data]}]} { error "$bad (columns)" }
    set n [llength $fr]
    foreach id $ids {
        if {![dict exists $a meta $id] || ![dict exists $a data $id]} { error "$bad (column $id)" }
        set m [dict get $a meta $id]
        if {[catch {dict size $m}]} { error "$bad (column $id)" }
        foreach k {kind name comp label unit periodic color} { if {![dict exists $m $k]} { error "$bad (column $id)" } }
        if {[dict get $m kind] ni {cv bias total force atoms}} { error "$bad (column $id)" }
        if {![_int [dict get $m comp]] || ![string is boolean -strict [dict get $m periodic]] ||
            ![string is integer -strict [dict get $m color]]} { error "$bad (column $id)" }
        foreach k {period wrap} {
            if {[dict exists $m $k] && ![::CVDash::_finite [dict get $m $k]]} { error "$bad (column $id)" }
        }
        if {[dict get $m periodic] && (![dict exists $m period] || [dict get $m period] <= 0)} { error "$bad (column $id)" }
        if {![_nums [dict get $a data $id] $n]} { error "$bad (values of $id)" }
    }
}

proc ::CVDash::Session::check_ext {ext} {
    set bad "the imported series are corrupt"
    if {![string is list $ext]} { error $bad }
    foreach e $ext {
        if {[catch {dict size $e}]} { error $bad }
        foreach k {tag file files names data stride skip} { if {![dict exists $e $k]} { error $bad } }
        if {![regexp {^[A-Za-z0-9_.~-]+$} [dict get $e tag]]} { error $bad }
        if {![_int [dict get $e stride] 1] || ![_int [dict get $e skip]]} { error $bad }
        set names [dict get $e names]
        if {![string is list $names]} { error $bad }
        set n ""
        foreach nm $names {
            if {![dict exists $e data $nm]} { error $bad }
            set v [dict get $e data $nm]
            if {$n eq ""} { set n [llength $v] }
            if {![_nums $v $n]} { error "$bad ($nm)" }
        }
    }
}

# A loaded molecule matching the session: {molid how} (how: files, name,
# atoms), or {-1 ""}.
proc ::CVDash::Session::find_molecule {d} {
    set mol [dict get $d molecule]
    if {![dict exists $mol numatoms]} { return {-1 ""} }
    set na [dict get $mol numatoms]
    set files [expr {[dict exists $mol files] ? [lmap f [dict get $mol files] {file normalize [relocate $d $f]}] : {}}]
    set name [expr {[dict exists $mol name] ? [dict get $mol name] : ""}]
    set byname -1; set byatoms -1
    foreach m [molinfo list] {
        if {[molinfo $m get numatoms] != $na} continue
        set mf [lmap f [lindex [molinfo $m get filename] 0] {file normalize $f}]
        if {[llength $files] && $mf eq $files} { return [list $m files] }
        if {$byname < 0 && $name ne "" && [molinfo $m get name] eq $name} { set byname $m }
        if {$byatoms < 0} { set byatoms $m }
    }
    if {$byname >= 0} { return [list $byname name] }
    if {$byatoms >= 0} { return [list $byatoms atoms] }
    return {-1 ""}
}

# A file of the session as it is now: the recorded name when that file
# exists; else, when the session was moved with its files (the session
# records the folder it was saved in, and read_file where it was read
# from), the same place relative to the session's new folder, if a file
# is there; else the recorded name.
proc ::CVDash::Session::relocate {d f} {
    if {[file exists $f] || [file pathtype $f] ne "absolute"} { return $f }
    if {![dict exists $d saved_dir] || ![dict exists $d loaded_from]} { return $f }
    set rel [_relative [dict get $d saved_dir] $f]
    if {$rel eq ""} { return $f }
    set g [file normalize [file join [file dirname [dict get $d loaded_from]] $rel]]
    expr {[file exists $g] ? $g : $f}
}
# The path of f from the folder dir, both absolute ("" when they share no
# root).
proc ::CVDash::Session::_relative {dir f} {
    set a [file split [file normalize $dir]]
    set b [file split [file normalize $f]]
    if {[lindex $a 0] ne [lindex $b 0]} { return "" }
    set i 0
    while {$i < [llength $a] && $i < [llength $b] && [lindex $a $i] eq [lindex $b $i]} { incr i }
    set up [lrepeat [expr {[llength $a] - $i}] ..]
    set rest [lrange $b $i end]
    if {![llength $rest]} { return "" }
    file join {*}$up {*}$rest
}

# Load the session's molecule from the files it records.
proc ::CVDash::Session::load_molecule {d} {
    set mol [dict get $d molecule]
    if {![dict exists $mol files] || ![llength [dict get $mol files]]} { error "the session does not record the molecule's files" }
    set files [lmap f [dict get $mol files] {relocate $d $f}]
    set types [expr {[dict exists $mol types] ? [dict get $mol types] : {}}]
    foreach f $files { if {![file readable $f]} { error "the molecule's file \"$f\" cannot be read" } }
    set m [mol new [lindex $files 0] type [lindex $types 0] waitfor all]
    try {
        foreach f [lrange $files 1 end] t [lrange $types 1 end] {
            mol addfile $f type $t waitfor all molid $m
        }
        if {[dict exists $mol numatoms] && [molinfo $m get numatoms] != [dict get $mol numatoms]} {
            error "the files hold [molinfo $m get numatoms] atoms, the session [dict get $mol numatoms]"
        }
    } on error {msg opts} {
        catch {mol delete $m}
        return -options $opts $msg
    }
    return $m
}

# Restore a session on molecule m: the configuration, the series, the
# imported series and the 3D view. If the configuration does not fit m,
# the module, the configuration and the series are left as they were.
# Returns warnings.
proc ::CVDash::Session::restore {d m {trust 0}} {
    set warnings {}
    set text [dict get $d config]
    set code [::CVDash::Config::code_keywords $text]
    if {[llength $code] && !$trust} {
        error "the session's configuration makes the Colvars module run Tcl code ([join $code {, }]);\
            open it only if you trust it (cvdash session load file -trust 1)"
    }
    if {[molinfo $m get numatoms] != [dict get [dict get $d molecule] numatoms]} {
        error "molecule $m has [molinfo $m get numatoms] atoms, the session's [dict get [dict get $d molecule] numatoms]"
    }
    set a [dict get $d analysis]
    set nf [molinfo $m get numframes]
    if {[dict size $a] && [lindex [dict get $a frames] end] >= $nf} {
        lappend warnings "the series reach frame [lindex [dict get $a frames] end] but molecule $m has $nf frames: they were not restored"
        set a {}
    }
    # the previous state, to go back to
    set old [list $::CVDash::Core::molid $::CVDash::Core::globals $::CVDash::Core::blocks \
        $::CVDash::Core::analysis $::CVDash::Core::ext]
    ::CVDash::Core::cancel_job
    ::CVDash::Viz::clear_all
    try {
        catch {cv delete}
        cv molid $m
        set ::CVDash::Core::molid $m
        set ::CVDash::Core::globals {}
        set ::CVDash::Core::blocks {}
        ::CVDash::Core::_changed
        if {[string trim $text] ne ""} {
            # file names of the configuration moved with the session
            set text [lindex [::CVDash::Config::map_file_paths $text [list ::CVDash::Session::relocate $d]] 0]
            set here [pwd]
            set dir [file dirname [relocate $d [lindex [dict get [dict get $d molecule] files] 0]]]
            # relative file names in the configuration: next to the molecule's files
            if {$dir ne "" && [file isdirectory $dir]} { cd $dir }
            try { ::CVDash::Core::apply $text } finally { cd $here }
        }
    } on error {msg} {
        lassign $old om og ob oa oe
        catch {cv delete}
        set ::CVDash::Core::molid -1
        if {[::CVDash::Core::_mol_exists $om] && ![catch {cv molid $om}]} {
            set ::CVDash::Core::molid $om
            set ob [::CVDash::Core::_restore $og $ob]
        }
        set ::CVDash::Core::globals $og
        set ::CVDash::Core::blocks $ob
        set ::CVDash::Core::analysis $oa
        set ::CVDash::Core::ext $oe
        ::CVDash::Core::_changed
        error "the session's configuration does not fit molecule $m: $msg"
    }
    lappend warnings {*}$::CVDash::Core::warnings
    if {[dict size $a]} {
        # the series belong to this configuration
        dict set a molid $m
        dict set a serial $::CVDash::Core::serial
        # (computed from another reading of the trajectory, perhaps another
        # one: the tables get the values from the module)
        dict set a coords -1
        set ids [::CVDash::Core::colvars]
        foreach id [dict get $a ids] {
            set mm [dict get $a meta $id]
            if {[dict get $mm kind] in {cv force} && [dict get $mm name] ni $ids} {
                lappend warnings "the series have a column $id for a colvar the configuration does not define"
                break
            }
        }
        ::CVDash::Core::publish $a
    } else {
        ::CVDash::Core::publish {}
        set ::CVDash::Core::analysis {}
    }
    set ::CVDash::Core::ext [expr {[dict exists $d ext] ? [dict get $d ext] : {}}]
    if {[dict exists $d viz]} { lappend warnings {*}[restore_viz [dict get $d viz]] }
    return $warnings
}

# The 3D view's options and targets (checked; bad ones are left as they
# were).
proc ::CVDash::Session::restore_viz {v} {
    set bad {}
    if {[dict exists $v options] && ![catch {dict size [dict get $v options]}]} {
        dict for {k x} [dict get $v options] {
            if {![dict exists $::CVDash::Viz::checks $k]} continue
            if {[::CVDash::Viz::valid_option $k $x]} { set ::CVDash::Viz::O($k) $x } else { lappend bad $k }
        }
    }
    set cvs [::CVDash::Core::colvars]; set bs [::CVDash::Core::biases]
    set t {}; set b {}
    if {[dict exists $v targets] && [string is list [dict get $v targets]]} {
        set t [lmap c [dict get $v targets] {expr {$c in $cvs ? $c : [continue]}}]
    }
    if {[dict exists $v biases] && [string is list [dict get $v biases]]} {
        set b [lmap c [dict get $v biases] {expr {$c in $bs ? $c : [continue]}}]
    }
    ::CVDash::Viz::set_targets $t $b
    expr {[llength $bad] ? [list "[llength $bad] 3D settings were not valid and were left as they were"] : {}}
}
