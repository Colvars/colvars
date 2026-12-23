#
# Colvars Dashboard - exported files (no Tk dependency)
#
# Every file is written under a temporary name and renamed when complete.
#

namespace eval ::CVDash::Export {
    variable items {config series stats hist traj meta}
    variable item_names {
        config "Configuration (.colvars)"
        series "Series: every column at every analysed frame (CSV)"
        stats  "Statistics of every column (CSV)"
        hist   "Histograms of the colvars (CSV)"
        traj   "colvars.traj of the analysed frames"
        meta   "Metadata: versions, molecule, frames (text)"
    }
}

# Write the chosen files into dir; returns their names.
proc ::CVDash::Export::bundle {dir prefix {items ""}} {
    set j [start [plan $dir $prefix $items]]
    try {
        set j [advance $j]
    } on error {msg opts} {
        abort $j
        return -options $opts $msg
    }
    dict get $j out
}

# The files of the chosen items in dir: {item file ...}.
proc ::CVDash::Export::plan {dir prefix {items ""}} {
    if {$items eq ""} { set items $::CVDash::Export::items }
    foreach it $items {
        if {$it ni $::CVDash::Export::items} { error "unknown item \"$it\" (valid: [join $::CVDash::Export::items {, }])" }
    }
    if {[regexp {[/\\:*?"<>|]} $prefix] || [string trim $prefix] eq ""} { error "the prefix must be a plain name" }
    if {[file exists $dir] && ![file isdirectory $dir]} { error "\"$dir\" is a file, not a folder" }
    set base [file join $dir $prefix]
    set suffix {config .colvars series _series.csv stats _stats.csv hist _histograms.csv traj .colvars.traj meta _metadata.txt}
    set out {}
    foreach it $items { lappend out $it $base[dict get $suffix $it] }
    return $out
}

#---------------------------------------------------------------------------
# Export as a job: the window runs it a few steps at a time (see advance)
# and stays responsive, with a progress bar and Cancel. The statistics are
# computed one column at a time (the autocorrelation costs the most) and
# the colvars.traj is written some frames at a time; the other files at
# once. A change of the configuration or of the series, the molecule gone
# or a movie started stop it with an error; abort then removes what is
# half written (the files already complete stay).
#---------------------------------------------------------------------------

# tasks: {item file ...} (see plan). Returns the job.
proc ::CVDash::Export::start {tasks} {
    set need [lmap {it f} $tasks {expr {$it in {series stats hist} ? $it : [continue]}}]
    if {[llength $need] && ![::CVDash::Core::has_data]} { error "no series to write ([join $need {, }]): compute them first" }
    ::CVDash::Core::_check_free
    ::CVDash::Core::ensure
    foreach {it f} $tasks { file mkdir [file dirname $f] }
    dict create tasks $tasks i 0 out {} sub {} molid $::CVDash::Core::molid \
        serial $::CVDash::Core::serial aserial $::CVDash::Core::aserial
}

proc ::CVDash::Export::done {j} { expr {2 * [dict get $j i] >= [llength [dict get $j tasks]]} }
proc ::CVDash::Export::fraction {j} {
    set n [expr {[llength [dict get $j tasks]] / 2}]
    set f [dict get $j i]
    set sub [dict get $j sub]
    if {[dict exists $sub total] && [dict get $sub total] > 0} {
        set f [expr {$f + double([dict get $sub done]) / [dict get $sub total]}]
    }
    expr {$n ? double($f) / $n : 1.0}
}
# The item being written.
proc ::CVDash::Export::current {j} {
    if {[done $j]} { return "" }
    lindex [dict get $j tasks] [expr {2 * [dict get $j i]}]
}

proc ::CVDash::Export::_check {j} {
    ::CVDash::Core::_check_free
    if {$::CVDash::Core::serial != [dict get $j serial]} { error "the configuration changed during the export" }
    if {$::CVDash::Core::aserial != [dict get $j aserial]} { error "the series changed during the export" }
    set m [dict get $j molid]
    if {![::CVDash::Core::_mol_exists $m] || [::CVDash::Core::module_molid] != $m} { error "the molecule is gone" }
}

# Write for about budget ms (all: -1). Returns the job. After an error,
# what is half written is removed (as by abort).
proc ::CVDash::Export::advance {j {budget -1}} {
    try {
        set t0 [clock milliseconds]
        while {![done $j]} {
            _check $j
            set i [dict get $j i]
            lassign [lrange [dict get $j tasks] [expr {2 * $i}] [expr {2 * $i + 1}]] item file
            set left [expr {$budget < 0 ? -1 : max(0, $budget - ([clock milliseconds] - $t0))}]
            set sub [dict get $j sub]
            set complete 1
            switch -- $item {
                config { ::CVDash::Core::save_file $file }
                series { write_series $file }
                meta   { write_meta $file }
                hist   {
                    # one column at a time, as the statistics
                    if {![dict exists $sub cols]} {
                        set cols [hist_columns]
                        set sub [dict create cols $cols total [llength $cols] done 0 text [hist_head]]
                    }
                    set cols [dict get $sub cols]
                    while {[llength $cols]} {
                        set tc [clock milliseconds]
                        dict append sub text [hist_rows [lindex $cols 0]]
                        set cols [lrange $cols 1 end]
                        dict incr sub done
                        set now [clock milliseconds]
                        if {$budget >= 0 && 2 * $now - $tc - $t0 >= $budget} break
                    }
                    dict set sub cols $cols
                    if {[llength $cols]} { set complete 0 } else { ::CVDash::_write_text $file [dict get $sub text] }
                }
                stats  {
                    if {![dict exists $sub cols]} {
                        set cols [::CVDash::Core::columns]
                        set sub [dict create cols $cols total [llength $cols] done 0]
                    }
                    set cols [dict get $sub cols]
                    while {[llength $cols]} {
                        set tc [clock milliseconds]
                        ::CVDash::Core::stats [lindex $cols 0]
                        set cols [lrange $cols 1 end]
                        dict incr sub done
                        # (another column only if one like the last fits in the budget)
                        set now [clock milliseconds]
                        if {$budget >= 0 && 2 * $now - $tc - $t0 >= $budget} break
                    }
                    dict set sub cols $cols
                    if {[llength $cols]} { set complete 0 } else { write_stats $file }
                }
                traj {
                    if {![dict exists $sub h]} {
                        set fr [expr {[::CVDash::Core::has_data] ? [::CVDash::Core::frames] : [::CVDash::Core::frame_list [dict get $j molid] 0 -1 1]}]
                        set sub [dict create h [::CVDash::Traj::write_open $file $fr] total [llength $fr] done 0]
                        dict set j sub $sub
                    }
                    set h [::CVDash::Traj::write_step [dict get $sub h] $left]
                    dict set sub h $h
                    dict set sub done [dict get $h k]
                    if {[::CVDash::Traj::write_done $h]} { ::CVDash::Traj::write_close $h } else { set complete 0 }
                }
            }
            if {$complete} {
                dict lappend j out $file
                dict set j i [incr i]
                dict set j sub {}
            } else {
                dict set j sub $sub
            }
            if {$budget >= 0 && [clock milliseconds] - $t0 >= $budget} break
        }
    } on error {msg opts} {
        abort $j
        return -options $opts $msg
    }
    return $j
}

# Stop a job (after an error, or to cancel): a colvars.traj half written is
# removed. Returns the files already complete.
proc ::CVDash::Export::abort {j} {
    set sub [dict get $j sub]
    if {[dict exists $sub h]} { ::CVDash::Traj::write_abort [dict get $sub h] }
    dict get $j out
}

proc ::CVDash::Export::_csv {s} {
    if {[regexp {[",\n]} $s]} { return "\"[string map {\" \"\"} $s]\"" }
    return $s
}

# frame, time (ps, when a time per frame is set), then every column.
proc ::CVDash::Export::write_series {file} {
    if {![::CVDash::Core::has_data]} { error "no series" }
    set ids [::CVDash::Core::columns]
    set fr [::CVDash::Core::frames]
    set dt [::CVDash::Core::dt]
    set cols [lmap id $ids {::CVDash::Core::values $id}]
    set head [list frame]
    if {$dt > 0} { lappend head time_ps }
    lappend head {*}$ids
    set t "[join [lmap h $head {_csv $h}] ,]\n"
    set k 0
    foreach f $fr {
        set row [list $f]
        if {$dt > 0} { lappend row [format %.6g [expr {$f * $dt}]] }
        foreach c $cols { lappend row [lindex $c $k] }
        append t [join $row ,] \n
        incr k
    }
    ::CVDash::_write_text $file $t
}

proc ::CVDash::Export::write_stats {file} {
    set t "column,kind,unit,n,mean,sd,min,max,median,periodic,tau_frames,inefficiency_g,n_effective,sem\n"
    set step [dict get $::CVDash::Core::analysis step]
    foreach id [::CVDash::Core::columns] {
        set m [::CVDash::Core::meta $id]
        set s [::CVDash::Core::stats $id]
        if {[dict get $s n] == 0} continue
        set row [list [_csv $id] [dict get $m kind] [_csv [dict get $m unit]] [dict get $s n]]
        foreach k {mean sd min max median} { lappend row [format %.6g [dict get $s $k]] }
        lappend row [dict get $s periodic]
        # tau in VMD frames: analysed frames are step frames apart
        lappend row [format %.4g [expr {[dict get $s tau] * $step}]] [format %.4g [dict get $s g]] [format %.1f [dict get $s neff]]
        lappend row [expr {[dict exists $s sem] ? [format %.4g [dict get $s sem]] : ""}]
        append t [join $row ,] \n
    }
    ::CVDash::_write_text $file $t
}

# One block of rows per scalar colvar: bin centre, count, density.
proc ::CVDash::Export::write_hist {file {nb ""}} {
    set t [hist_head]
    foreach id [hist_columns] { append t [hist_rows $id $nb] }
    ::CVDash::_write_text $file $t
}
proc ::CVDash::Export::hist_head {} { return "column,bin_center,count,density\n" }
proc ::CVDash::Export::hist_columns {} { ::CVDash::Core::columns {cv ext} }
# The rows of one column ("" when it has fewer than two values).
proc ::CVDash::Export::hist_rows {id {nb ""}} {
    set m [::CVDash::Core::meta $id]
    set v [lsearch -all -inline -not -exact [::CVDash::Core::values $id] ""]
    if {[llength $v] < 2} { return "" }
    set per [dict get $m periodic]
    set period [expr {[dict exists $m period] ? [dict get $m period] : 360.0}]
    set wrap [expr {[dict exists $m wrap] ? [dict get $m wrap] : 0.0}]
    lassign [::CVDash::Stats::range $v $per $period $wrap] lo hi
    set n [expr {$nb eq "" ? [::CVDash::Stats::auto_bins $v $lo $hi] : $nb}]
    set c [::CVDash::Stats::histogram $v $n $lo $hi $per $period]
    set w [expr {($hi - $lo) / double($n)}]
    set d [::CVDash::Stats::density $c $w]
    set t ""
    for {set i 0} {$i < $n} {incr i} {
        append t [_csv $id] , [format %.6g [expr {$lo + ($i + 0.5) * $w}]] , [lindex $c $i] , [format %.6g [lindex $d $i]] \n
    }
    return $t
}

proc ::CVDash::Export::write_meta {file} {
    set m $::CVDash::Core::molid
    set t "Colvars Dashboard $::CVDash::version\n"
    append t "Colvars module [::CVDash::Core::version]\n"
    append t "VMD [vmdinfo version]\n"
    append t "written [clock format [clock seconds] -format {%Y-%m-%d %H:%M:%S}]\n"
    if {[::CVDash::Core::_mol_exists $m]} {
        append t "molecule $m: [molinfo $m get name], [molinfo $m get numatoms] atoms, [molinfo $m get numframes] frames\n"
        append t "files: [join [lindex [molinfo $m get filename] 0] {, }]\n"
    }
    append t "units: [::CVDash::Core::units]\n"
    append t "autocorrelation: [expr {$::CVDash::Stats::native ? "compiled backend (cvdash_native)" : "Tcl ($::CVDash::Stats::native_note)"}]\n"
    append t "colvars: [join [::CVDash::Core::colvars] {, }]\n"
    append t "biases: [join [::CVDash::Core::biases] {, }]\n"
    if {[::CVDash::Core::has_data]} {
        set a $::CVDash::Core::analysis
        append t "series: frames [dict get $a first] to [lindex [dict get $a frames] end] every [dict get $a step]\
            ([llength [dict get $a frames]] frames)[expr {[dict get $a dt] > 0 ? ", [dict get $a dt] ps per frame" : ""}]\n"
        if {[::CVDash::Core::stale]} { append t "note: the configuration changed after the series were computed\n" }
    }
    foreach e [::CVDash::Core::imports] {
        append t "imported: [dict get $e tag] from [join [dict get $e files] {, }] (every [dict get $e stride] rows after [dict get $e skip])\n"
    }
    ::CVDash::_write_text $file $t
}
