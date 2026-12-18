#
# Colvars Dashboard - colvars.traj files (no Tk dependency)
#
# A colvars.traj file has title lines "# step name ..." and one line per
# output step: the step, then one value per column, vectors written
# "( x , y , z )". Several files (restarts) are joined, a step written
# twice kept once. Files are data: read, checked, never evaluated.
#

namespace eval ::CVDash::Traj {}

# Read colvars.traj files: {names {...} steps {...} data {name values ...}};
# a vector column becomes one column per component, name[1], name[2] ...
proc ::CVDash::Traj::read {files} {
    if {[llength $files] == 1 && [regexp {[*?]} [lindex $files 0]]} {
        set files [lsort [glob -nocomplain -- [lindex $files 0]]]
    }
    if {[llength $files] == 0} { error "no colvars.traj file" }
    set title ""
    set rows {}
    set step ""
    set nfile 0
    foreach file $files {
        if {![file readable $file] || [file isdirectory $file]} { error "cannot read \"$file\"" }
        set fh [open $file r]
        incr nfile
        set first 1
        set lineno 0
        try {
            while {[gets $fh line] >= 0} {
                incr lineno
                set t [string trim $line]
                if {$t eq ""} continue
                if {[string index $t 0] eq "#"} {
                    set words [regexp -all -inline {\S+} [string range $t 1 end]]
                    if {[lindex $words 0] ne "step"} continue
                    if {$title eq ""} {
                        set title $words
                    } elseif {$words ne $title} {
                        error "[file tail $file], line $lineno: the columns change ([join [lrange $words 1 end]] after [join [lrange $title 1 end]])"
                    }
                    continue
                }
                if {$title eq ""} { error "[file tail $file]: no title line (# step ...) before the data" }
                set vals [_values $t]
                if {$vals eq ""} { error "[file tail $file], line $lineno: not a line of numbers" }
                set s [lindex $vals 0]
                if {![string is wideinteger -strict $s]} { error "[file tail $file], line $lineno: the step \"$s\" is not a whole number" }
                if {$step ne "" && $s == $step} continue
                if {$first && $nfile > 1 && $step ne "" && $s <= $step} {
                    # a restart writes its first step again
                    set first 0
                    continue
                }
                set first 0
                set step $s
                lappend rows $vals
            }
        } finally {
            close $fh
        }
    }
    if {[llength $rows] == 0} { error "no data in [join [lmap f $files {file tail $f}] {, }]" }
    set names [lrange $title 1 end]
    set r0 [lindex $rows 0]
    if {[llength $r0] != [llength $names] + 1} {
        error "the data lines have [expr {[llength $r0] - 1}] values for [llength $names] columns ([join $names])"
    }
    # columns, vectors expanded
    set cols {}
    set k 1
    foreach nm $names {
        set dim [llength [lindex $r0 $k]]
        if {$dim == 1} { lappend cols [list $nm $k -1] } else {
            for {set i 0} {$i < $dim} {incr i} { lappend cols [list "$nm\[[expr {$i + 1}]\]" $k $i] }
        }
        incr k
    }
    set steps {}
    foreach c $cols { set col([lindex $c 0]) {} }
    # the columns first, their values checked afterwards, a column at a
    # time; the first error in the order of the lines (then of the columns)
    # is the one reported, as when each value was checked in turn
    set ln 0
    set badrow ""
    foreach r $rows {
        incr ln
        if {[llength $r] != [llength $names] + 1} {
            set badrow [list $ln "data line $ln has [expr {[llength $r] - 1}] values for [llength $names] columns"]
            break
        }
        lappend steps [lindex $r 0]
        foreach c $cols {
            lassign $c nm k i
            set v [lindex $r $k]
            if {$i >= 0} { set v [lindex $v $i] }
            lappend col($nm) $v
        }
    }
    set plain [::CVDash::Stats::native_has plain]
    set bad ""
    foreach c $cols {
        set nm [lindex $c 0]
        if {$plain && [::cvdash_native::plain $col($nm)]} continue
        # one by one: a value that is not a number is an error; nan, inf
        # are missing values
        set out {}
        set l 0
        foreach v $col($nm) {
            incr l
            if {![string is double -strict $v]} {
                if {$bad eq "" || $l < [lindex $bad 0]} { set bad [list $l "data line $l, column $nm: \"$v\" is not a number"] }
                break
            }
            lappend out [expr {[::CVDash::_finite $v] ? $v : ""}]
        }
        set col($nm) $out
    }
    if {$badrow ne "" && ($bad eq "" || [lindex $badrow 0] <= [lindex $bad 0])} { error [lindex $badrow 1] }
    if {$bad ne ""} { error [lindex $bad 1] }
    set data {}
    foreach c $cols { dict set data [lindex $c 0] $col([lindex $c 0]) }
    dict create names [lmap c $cols {lindex $c 0}] steps $steps data $data
}

# The values of a data line: "( a , b )" becomes the list {a b}; "" when the
# line is not made of numbers and parenthesised vectors.
proc ::CVDash::Traj::_values {t} {
    if {![regexp {^[-+0-9.eE(),\s naifNAIF]+$} $t]} { return "" }
    # (without vectors or commas the line is its own list of values)
    if {[string first ( $t] < 0 && [string first , $t] < 0} { return $t }
    set out {}
    foreach tok [regexp -all -inline {\([^)]*\)|[^\s()]+} $t] {
        if {[string index $tok 0] eq "("} {
            set v [regexp -all -inline {[^\s(),]+} $tok]
            if {[llength $v] == 0} { return "" }
            lappend out $v
        } else {
            lappend out $tok
        }
    }
    return $out
}

# How the steps of a file match the nf frames of a molecule:
# {stride skip}, file row = skip + stride × frame. Given ("" = find): as
# given, checked. Found: the trajectory was written every stride steps,
# with or without its first step (DCD files usually lack step 0).
proc ::CVDash::Traj::match {steps nf {stride ""} {skip ""}} {
    set n [llength $steps]
    if {$nf < 1} { error "the molecule has no frames" }
    if {$stride ne "" || $skip ne ""} {
        if {$stride eq ""} { set stride 1 }
        if {$skip eq ""} { set skip 0 }
        if {![string is integer -strict $stride] || $stride < 1} { error "the stride must be a whole number ≥ 1" }
        if {![string is integer -strict $skip] || $skip < 0} { error "the rows to skip must be a whole number ≥ 0" }
        if {$skip + $stride * ($nf - 1) >= $n} {
            error "$n rows do not reach $nf frames with stride $stride after skipping $skip"
        }
        return [list $stride $skip]
    }
    if {$n > 1 && ($n - 1) % $nf == 0 && ($n - 1) / $nf >= 1} {
        set stride [expr {($n - 1) / $nf}]
        return [list $stride $stride]
    }
    if {$nf > 1 && ($n - 1) % ($nf - 1) == 0} {
        return [list [expr {($n - 1) / ($nf - 1)}] 0]
    }
    if {$n == $nf} { return {1 0} }
    error "$n rows of the file cannot be matched with the $nf frames of the molecule\
        (the trajectory must be written every n-th output step of the colvars.traj file): give the stride"
}

# Write the colvars.traj of the module at frames (the module's own
# format: what "cv printframe" writes, the step being the frame).
proc ::CVDash::Traj::write_module {file frames} {
    set h [write_open $file $frames]
    try {
        set h [write_step $h]
        return [write_close $h]
    } on error {msg opts} {
        write_abort $h
        return -options $opts $msg
    }
}

# The same in steps (export from the window): write_open → a handle;
# write_step h ?budget ms? → the handle, some more frames written (all of
# them without a budget), until write_done; then write_close → the file,
# or write_abort (after an error, or to cancel), which leaves no file.
# The file is written under a temporary name and renamed when complete.
proc ::CVDash::Traj::write_open {file frames} {
    ::CVDash::_check_out_file "colvars.traj" file $file
    set tmp "$file.tmp[pid]"
    set fh [open $tmp w]
    if {[catch {puts -nonewline $fh [cv printframelabels]} msg opts]} {
        catch {close $fh}
        file delete -force $tmp
        return -options $opts $msg
    }
    dict create file $file tmp $tmp fh $fh frames $frames k 0
}
proc ::CVDash::Traj::write_step {h {budget -1}} {
    set t0 [clock milliseconds]
    set fh [dict get $h fh]
    set frames [dict get $h frames]
    set k [dict get $h k]
    set n [llength $frames]
    try {
        while {$k < $n} {
            cv frame [lindex $frames $k]
            cv update
            puts -nonewline $fh [cv printframe]
            incr k
            if {$budget >= 0 && [clock milliseconds] - $t0 >= $budget} break
        }
    } finally {
        # (VMD's frame back in the module between steps)
        catch {::CVDash::Core::sync_frame}
    }
    dict set h k $k
}
proc ::CVDash::Traj::write_done {h} { expr {[dict get $h k] >= [llength [dict get $h frames]]} }
proc ::CVDash::Traj::write_close {h} {
    try {
        close [dict get $h fh]
        file rename -force [dict get $h tmp] [dict get $h file]
    } on error {msg opts} {
        file delete -force [dict get $h tmp]
        return -options $opts $msg
    }
    return [dict get $h file]
}
proc ::CVDash::Traj::write_abort {h} {
    catch {close [dict get $h fh]}
    catch {file delete -force [dict get $h tmp]}
    catch {::CVDash::Core::sync_frame}
}
