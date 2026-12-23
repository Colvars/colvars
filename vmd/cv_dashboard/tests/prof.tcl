# A small profiler for the plugin's procedures (used by the profile_*
# scripts). Every procedure of the ::CVDash namespaces is wrapped: calls,
# inclusive time and self time (inclusive minus the time of the wrapped
# procedures it calls) are accumulated. The wrapper's own cost per call is
# measured once and subtracted from the self times it adds to.
#
#   source tests/prof.tcl
#   prof::instrument             ;# after cv_dashboard.tcl is sourced (and _load_tk)
#   prof::reset
#   ... work ...
#   prof::report ?file? ?top?
# Without prof::instrument, report prints only the title (wall-clock times:
# the scripts do this when CVDASH_PROF_WALL is set, since the wrapper's cost
# inflates procedures called once per point or per atom).

namespace eval ::prof {
    variable calls
    variable incl
    variable self
    variable stack {}
    variable overhead 0.0      ;# µs added by one wrapped call
    variable wrapped {}
    variable on 0
}

proc ::prof::_enter {} {
    variable stack
    lappend stack [list [clock microseconds] 0]
}
proc ::prof::_leave {name} {
    variable stack; variable calls; variable incl; variable self; variable overhead
    set now [clock microseconds]
    lassign [lindex $stack end] t0 child
    set stack [lrange $stack 0 end-1]
    set dt [expr {$now - $t0}]
    incr calls($name)
    set incl($name) [expr {[info exists incl($name)] ? $incl($name) + $dt : $dt}]
    set s [expr {$dt - $child - $overhead}]
    set self($name) [expr {[info exists self($name)] ? $self($name) + $s : $s}]
    if {[llength $stack]} {
        lassign [lindex $stack end] pt pc
        lset stack end [list $pt [expr {$pc + $dt + $overhead}]]
    }
}

proc ::prof::_wrap {p} {
    variable wrapped
    set orig ${p}__unprof
    if {[info commands $orig] ne ""} return
    rename $p $orig
    proc $p args [string map [list %P [list $p] %O [list $orig]] {
        ::prof::_enter
        set _c [catch {uplevel 1 [list %O {*}$args]} _r _o]
        ::prof::_leave %P
        dict incr _o -level
        return -options $_o $_r
    }]
    lappend wrapped $p
}

# Wrap every procedure of the ::CVDash namespaces (and their children).
proc ::prof::instrument {{root ::CVDash}} {
    variable on 1
    set nss [list $root]
    for {set i 0} {$i < [llength $nss]} {incr i} {
        lappend nss {*}[namespace children [lindex $nss $i]]
    }
    foreach ns $nss {
        foreach p [info procs ${ns}::*] {
            if {[string match *__unprof $p]} continue
            _wrap $p
        }
    }
    _calibrate
}

# The cost of the wrapper itself, per call.
proc ::prof::_calibrate {} {
    variable overhead
    proc ::prof::_noop {} {}
    set n 20000
    set t [clock microseconds]
    for {set i 0} {$i < $n} {incr i} { ::prof::_noop }
    set bare [expr {([clock microseconds] - $t) / double($n)}]
    _wrap ::prof::_noop
    set overhead 0.0
    set t [clock microseconds]
    for {set i 0} {$i < $n} {incr i} { ::prof::_noop }
    set wrappedcost [expr {([clock microseconds] - $t) / double($n)}]
    set overhead [expr {max(0.0, $wrappedcost - $bare)}]
    reset
}

proc ::prof::reset {} {
    variable calls; variable incl; variable self; variable stack
    array unset calls; array unset incl; array unset self
    set stack {}
}

# Time a script (not profiled per procedure): milliseconds.
proc ::prof::ms {script} {
    set t [clock microseconds]
    uplevel 1 $script
    expr {([clock microseconds] - $t) / 1000.0}
}

# The procedures by self time: name, calls, self ms, inclusive ms, µs per call.
proc ::prof::report {{chan stdout} {top 25} {title ""}} {
    variable calls; variable incl; variable self; variable overhead; variable on
    if {!$on} {
        if {$title ne ""} { puts $chan "== $title" }
        return
    }
    set rows {}
    foreach n [array names calls] {
        if {[string match ::prof::* $n]} continue
        lappend rows [list $n $calls($n) [expr {$self($n) / 1000.0}] [expr {$incl($n) / 1000.0}]]
    }
    set rows [lsort -real -decreasing -index 2 $rows]
    set tot 0.0
    foreach r $rows { set tot [expr {$tot + [lindex $r 2]}] }
    if {$title ne ""} { puts $chan "== $title" }
    puts $chan [format "   (wrapper cost %.2f µs per call, subtracted; total self %.1f ms)" $overhead $tot]
    puts $chan [format "   %-46s %8s %10s %10s %9s" procedure calls "self ms" "incl ms" "µs/call"]
    foreach r [lrange $rows 0 [expr {$top - 1}]] {
        lassign $r n c s i
        regsub {^::CVDash::} $n "" n
        puts $chan [format "   %-46s %8d %10.1f %10.1f %9.1f" $n $c $s $i [expr {1000.0 * $i / $c}]]
    }
}
