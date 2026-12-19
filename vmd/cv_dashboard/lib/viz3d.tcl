#
# Colvars Dashboard - colvars in VMD's 3D window (no Tk dependency)
#
# What is shown follows the targets: the colvars and biases selected in the
# window's tables (or given by a script).
#   * Representations: the atom groups of the colvars (spheres or sticks),
#     and the isosurfaces of the volumetric maps they use.
#   * Graphics drawn into the molecule's own graphics list at VMD's current
#     frame, and drawn again when the frame changes: the gradients of the
#     colvars and the forces of the biases as arrows on the atoms, and the
#     rotation of quaternion colvars as an axis with two "clock hands".
# The plugin deletes only its own graphics ids and representations.
#

namespace eval ::CVDash::Viz {
    variable O
    array set O {
        atoms 0 grads 0 forces 0 rot 0 volmaps 0
        atom_style vdw atom_radius 0.5 atom_colors group material Opaque restrict all
        grad_mode norm grad_norm 5.0 grad_scale 1.0 arrow_radius 0.3
        rot_scale 1.0 rot_color yellow rot_at centre
        vol_level 0.5 vol_x 0 vol_y 0 vol_z 0
    }
    variable targets {}        ;# colvars shown
    variable btargets {}       ;# biases whose forces are shown
    variable comps {}          ;# colvar -> components (from 0) whose gradients are shown
    variable gids {}           ;# {molid gid} of the graphics we drew
    variable reps {}           ;# {molid repname} of the representations we made
    variable repkey ""         ;# what the representations show
    variable pending 0
    variable cost 0            ;# ms taken by the last redraw of the graphics
    variable slow 50           ;# above it, the graphics wait for VMD to stay on a frame
    variable wait_after ""
    variable traced 0
    variable last_scale {}     ;# the arrow scale used last: {norm factor}
    variable reported {}       ;# failures already reported: {serial what name}
    variable featured {}       ;# colvars whose gradient features we switched on
    variable styles {vdw "Spheres" licorice "Sticks" cpk "Balls and sticks" points "Points"}
}

proc ::CVDash::Viz::amol {} { set ::CVDash::Core::molid }

# The values each option may take.
namespace eval ::CVDash::Viz {
    variable checks {
        atoms bool grads bool forces bool rot bool volmaps bool
        atom_style {one vdw licorice cpk points} atom_radius {num 0.01 20} atom_colors {one group colvar}
        material material restrict str grad_mode {one norm scale} grad_norm {num 0.01 1000} grad_scale {num 1e-9 1e9}
        arrow_radius {num 0.01 10} rot_scale {num 0.01 100} rot_color color rot_at {one centre origin}
        vol_level {num 0 1} vol_x bool vol_y bool vol_z bool
    }
}
proc ::CVDash::Viz::valid_option {k v} {
    variable checks
    if {![dict exists $checks $k]} { return 0 }
    set spec [dict get $checks $k]
    switch -- [lindex $spec 0] {
        bool     { return [string is boolean -strict $v] }
        one      { return [expr {$v in [lrange $spec 1 end]}] }
        num      { return [expr {[::CVDash::_finite $v] && $v >= [lindex $spec 1] && $v <= [lindex $spec 2]}] }
        str      { return [expr {[string length $v] < 1000 && [string first \n $v] < 0}] }
        material { return [expr {[info commands material] eq "" || $v in [material list]}] }
        color    { return [expr {[info commands colorinfo] eq "" || $v in [colorinfo colors]}] }
    }
    return 0
}

# Colvars (and biases) to show; comps: {colvar {component ...}} for the
# gradients of chosen components of vector colvars.
proc ::CVDash::Viz::set_targets {cvs {biases {}} {components {}}} {
    variable targets; variable btargets; variable comps
    set targets $cvs
    set btargets $biases
    set comps $components
    schedule
}

# Turn an overlay on or off: atoms grads forces rot volmaps.
proc ::CVDash::Viz::show {what on} {
    variable O
    if {$what ni {atoms grads forces rot volmaps}} { error "unknown overlay \"$what\" (valid: atoms, grads, forces, rot, volmaps)" }
    if {![string is boolean -strict $on]} { error "on must be a boolean" }
    set O($what) [expr {$on ? 1 : 0}]
    schedule
}

proc ::CVDash::Viz::enabled {} {
    variable O
    expr {$O(atoms) || $O(grads) || $O(forces) || $O(rot) || $O(volmaps)}
}
proc ::CVDash::Viz::_graphics_on {} {
    variable O
    expr {$O(grads) || $O(forces) || $O(rot)}
}

# Draw again when Tcl is idle (many changes make one redraw).
proc ::CVDash::Viz::schedule {} {
    variable pending
    if {$pending} return
    set pending 1
    after idle ::CVDash::Viz::_redraw
}
proc ::CVDash::Viz::_redraw {} {
    variable pending
    set pending 0
    if {[catch {redraw} err]} { puts "CVDash) 3D: $err" }
}

proc ::CVDash::Viz::redraw {} {
    variable cost; variable wait_after
    after cancel $wait_after
    set wait_after ""
    _traces
    set m [amol]
    if {![::CVDash::Core::_mol_exists $m] || [::CVDash::Core::module_molid] != $m} {
        clear_all
        return
    }
    _update_reps
    set t0 [clock milliseconds]
    _update_graphics
    set cost [expr {[clock milliseconds] - $t0}]
}

# Draw now what waits for VMD to stay on a frame (before rendering).
proc ::CVDash::Viz::flush {} {
    variable wait_after
    if {$wait_after ne ""} { _redraw }
}

# The frame trace: installed while graphics follow the frames.
proc ::CVDash::Viz::_traces {} {
    variable traced
    set want [expr {[_graphics_on] && [llength [info commands cv]]}]
    if {$want && !$traced} {
        trace add variable ::vmd_frame write ::CVDash::Viz::_frame_trace
        set traced 1
    } elseif {!$want && $traced} {
        trace remove variable ::vmd_frame write ::CVDash::Viz::_frame_trace
        set traced 0
    }
}
proc ::CVDash::Viz::_frame_trace {name1 name2 op} {
    variable cost; variable slow; variable wait_after
    if {$name2 ne "" && $name2 != [amol]} return
    # Thousands of arrows take longer to draw than a frame is shown: they
    # are drawn again once the frame stays, so that playback goes on.
    if {$cost > $slow} {
        after cancel $wait_after
        set wait_after [after [expr {max(250, min(1000, $cost))}] ::CVDash::Viz::_redraw]
        return
    }
    schedule
}

#---------------------------------------------------------------------------
# Representations
#---------------------------------------------------------------------------

proc ::CVDash::Viz::_style {} {
    variable O
    switch -- $O(atom_style) {
        licorice { return [list Licorice [expr {max(0.1, $O(atom_radius) * 0.6)}] 12 12] }
        cpk      { return [list CPK [expr {max(0.2, $O(atom_radius) * 2)}] [expr {max(0.1, $O(atom_radius) * 0.6)}] 12 12] }
        points   { return [list Points 6] }
        default  { return [list VDW $O(atom_radius) 16] }
    }
}

# Selection texts for atom indices, with ranges ("index 3 to 8 12"). VMD
# crashes on the text of a representation above 8 kB: the atoms of large
# scattered groups are shared between several.
proc ::CVDash::Viz::_index_selections {ids {maxlen 4000}} {
    set out {}
    set t ""
    set first ""; set last ""
    foreach i [concat [lsort -integer -unique $ids] {{}}] {
        if {$first ne "" && $i ne "" && $i == $last + 1} { set last $i; continue }
        if {$first ne ""} {
            append t " $first"
            if {$last != $first} { append t " to $last" }
            if {[string length $t] > $maxlen} { lappend out "index$t"; set t "" }
        }
        set first $i; set last $i
    }
    if {$t ne ""} { lappend out "index$t" }
    return $out
}

proc ::CVDash::Viz::_addrep {m style colorid sel material} {
    variable reps
    mol representation {*}$style
    mol color ColorID $colorid
    mol selection $sel
    mol material $material
    mol addrep $m
    set r [expr {[molinfo $m get numreps] - 1}]
    set name [mol repname $m $r]
    lappend reps [list $m $name]
    return $r
}

proc ::CVDash::Viz::remove_reps {} {
    variable reps; variable repkey
    foreach p $reps {
        lassign $p m name
        if {![::CVDash::Core::_mol_exists $m]} continue
        set r [mol repindex $m $name]
        if {$r >= 0} { mol delrep $r $m }
    }
    set reps {}
    set repkey ""
}

# The representations of the atom groups and volumetric maps of the
# targets (made again only when what they show changes).
proc ::CVDash::Viz::_update_reps {} {
    variable O; variable targets; variable repkey
    set m [amol]
    set cvs [lmap c $targets {expr {$c in [::CVDash::Core::colvars] ? $c : [continue]}}]
    set key [list $m $::CVDash::Core::serial $cvs $O(atoms) $O(volmaps) $O(atom_style) $O(atom_radius) \
        $O(atom_colors) $O(material) $O(restrict) $O(vol_level) $O(vol_x) $O(vol_y) $O(vol_z)]
    if {$key eq $repkey} return
    remove_reps
    set repkey $key
    if {$O(atoms)} {
        set restrict [string trim $O(restrict)]
        if {$restrict eq ""} { set restrict all }
        set gcount 0
        foreach c $cvs {
            set k [lsearch [::CVDash::Core::colvars] $c]
            if {[catch {cv colvar $c getatomgroups} groups]} continue
            set gi 0
            foreach g $groups {
                if {[llength $g] == 0} { incr gi; continue }
                # (dummy atoms have no index)
                set g [lmap i $g {expr {$i >= 0 ? $i : [continue]}}]
                if {![llength $g]} { incr gi; continue }
                set col [expr {$O(atom_colors) eq "colvar" ? [::CVDash::color_id $k] : [::CVDash::color_id [expr {$gcount}]]}]
                foreach sel [_index_selections $g] { _addrep $m [_style] $col "($restrict) and ($sel)" $O(material) }
                incr gi; incr gcount
            }
        }
    }
    if {$O(volmaps)} {
        set k 0
        foreach c $cvs {
            if {[catch {cv colvar $c getvolmapids} ids]} continue
            foreach id $ids {
                if {$id < 0} continue
                if {[catch {voltool info minmax -mol $m -vol $id} mm]} { set mm {0 1} }
                lassign $mm lo hi
                set level [expr {$lo + $O(vol_level) * ($hi - $lo)}]
                set r [_addrep $m [list Isosurface $level $id 2 0 0 1] [::CVDash::color_id $k] all $O(material)]
                set p ""
                foreach a {x y z} { if {$O(vol_$a)} { append p $a[string toupper $a] } }
                if {$p ne ""} { catch {mol showperiodic $m $r $p} }
                incr k
            }
        }
    }
}

#---------------------------------------------------------------------------
# Graphics: gradients, forces, rotations
#---------------------------------------------------------------------------

# (Last drawn, first deleted: VMD looks for an item from the end of its
# list, so thousands of arrows go ten times faster than in drawing order.)
proc ::CVDash::Viz::clear_graphics {} {
    variable gids
    set live {}
    foreach p [lreverse $gids] {
        lassign $p m g
        if {![dict exists $live $m]} { dict set live $m [::CVDash::Core::_mol_exists $m] }
        if {[dict get $live $m]} { catch {graphics $m delete $g} }
    }
    set gids {}
}

proc ::CVDash::Viz::clear_all {} {
    clear_graphics
    remove_reps
    catch {_release_features {}}
}

proc ::CVDash::Viz::_update_graphics {} {
    variable O; variable targets; variable btargets; variable comps; variable last_scale
    clear_graphics
    set m [amol]
    set cvs [lmap c $targets {expr {$c in [::CVDash::Core::colvars] ? $c : [continue]}}]
    # (the features of gradients no longer shown are switched off first)
    _release_features [expr {$O(grads) ? $cvs : {}}]
    if {![_graphics_on]} return
    if {[catch {::CVDash::Core::sync_frame} f] || $f < 0} return
    set k 0
    if {$O(grads)} {
        foreach c $cvs {
            set ci [lsearch [::CVDash::Core::colvars] $c]
            set dim [dict get [::CVDash::Core::colvar_info $c] dim]
            set cl [expr {[dict exists $comps $c] ? [dict get $comps $c] : [expr {$dim == 1 ? 0 : [::CVDash::Core::_range 0 [expr {$dim - 1}]]}]}]
            foreach comp $cl {
                if {[catch {gradient $c $comp} gv]} { _report gradient $c $gv; continue }
                lassign $gv ids vecs
                set width 1.0
                catch {set width [cv colvar $c width]}
                _arrows $m $ids $vecs [::CVDash::color_id [expr {$ci + $comp}]] $width
            }
        }
    }
    if {$O(forces)} {
        set bs [lmap b $btargets {expr {$b in [::CVDash::Core::biases] ? $b : [continue]}}]
        if {[catch {bias_forces $bs} all]} {
            foreach b $bs { _report forces $b $all }
            set bs {}
        }
        foreach b $bs {
            set bi [lsearch [::CVDash::Core::biases] $b]
            lassign [dict get $all $b] ids vecs
            _arrows $m $ids $vecs [::CVDash::color_id $bi] 1.0 force
        }
    }
    if {$O(rot)} {
        foreach c $cvs {
            if {[dict get [::CVDash::Core::colvar_info $c] quaternion]} { catch {_rotation $m $c} }
        }
    }
}

# A failure to draw, said once per configuration (not at every frame).
proc ::CVDash::Viz::_report {what name msg} {
    variable reported
    set key [list $::CVDash::Core::serial $what $name]
    if {$key in $reported} return
    lappend reported $key
    puts "CVDash) the $what of $name cannot be shown: [string trim $msg]"
}

# Switch off the gradient features we switched on for colvars whose
# gradients are no longer shown (they make every update of the module
# slower).
proc ::CVDash::Viz::_release_features {keep} {
    variable featured
    set still {}
    foreach c $featured {
        if {$c in $keep} { lappend still $c; continue }
        if {$c in [::CVDash::Core::colvars]} {
            catch {cv colvar $c set collect_gradient 0}
            catch {cv colvar $c set collect_atom_ids 0}
        }
    }
    set featured $still
}

# The gradient of component comp (from 0) of a colvar at the module's
# frame: {atom indices {vector ...}}. With the module's collect_gradient
# feature (scalar colvars), or from the atomic forces of a unit force on
# the component.
proc ::CVDash::Viz::gradient {c {comp 0}} {
    variable featured
    if {$c ni $featured} { lappend featured $c }
    catch {cv colvar $c set collect_atom_ids 1}
    catch {cv colvar $c set gradient 1}
    set dim [dict get [::CVDash::Core::colvar_info $c] dim]
    set scalar [expr {$dim == 1}]
    set easy 0
    if {$scalar} {
        catch {cv colvar $c set collect_gradient 1}
        if {![catch {cv colvar $c get collect_gradient} on] && $on} { set easy 1 }
    }
    cv colvar $c update
    set ids [cv colvar $c getatomids]
    if {[llength $ids] == 0} { error "no atoms (it may be computed in parallel or implicitly)" }
    if {$easy} {
        set vecs [cv colvar $c getgradients]
    } else {
        set p 0
        foreach a [cv getatomids] {
            if {![info exists pos($a)]} { set pos($a) $p }
            incr p
        }
        foreach a $ids {
            if {![info exists pos($a)]} { error "atom $a is not among the module's atoms" }
            lappend map $pos($a)
        }
        cv resetatomappliedforces
        cv colvar $c resetbiasforce
        set F {}
        for {set i 0} {$i < $dim} {incr i} { lappend F [expr {$i == $comp ? 1.0 : 0.0}] }
        cv colvar $c addforce [expr {$scalar ? 1.0 : $F}]
        # (the update adds the bias force to the colvar's total force)
        cv colvar $c update
        cv colvar $c communicateforces
        set forces [cv getatomappliedforces]
        set vecs [lmap p $map {lindex $forces $p}]
        # the module's forces are no longer those of its biases
        set ::CVDash::Core::synced {}
    }
    if {[llength $vecs] != [llength $ids]} { error "[llength $vecs] gradients for [llength $ids] atoms" }
    list $ids $vecs
}

# The forces that each of some biases applies to the atoms at the current
# frame: {bias {atom indices {vector ...}} ...}. For each one the other
# biases are switched off for one update; a last update puts back the forces
# of all. A bias that is the only one: the module's forces are its own.
proc ::CVDash::Viz::bias_forces {names} {
    set bs [::CVDash::Core::biases]
    set out {}
    if {![llength $names]} { return $out }
    ::CVDash::Core::sync_frame
    if {$names eq $bs && [llength $bs] == 1 && ![catch {cv bias [lindex $bs 0] get apply_force} on] && $on} {
        return [dict create [lindex $bs 0] [list [cv getatomids] [cv getatomappliedforces]]]
    }
    set was {}
    foreach x $bs {
        set on 1
        catch {set on [cv bias $x get apply_force]}
        dict set was $x $on
    }
    try {
        foreach b $names {
            foreach x $bs { catch {cv bias $x set apply_force [expr {$x eq $b}]} }
            cv update
            dict set out $b [list [cv getatomids] [cv getatomappliedforces]]
        }
    } finally {
        dict for {x on} $was { catch {cv bias $x set apply_force $on} }
        if {[catch {cv update}]} { set ::CVDash::Core::synced {} }
    }
    return $out
}

# Arrows on atoms: cylinders with a cone. The longest is O(grad_norm) Å, or
# every vector is scaled by O(grad_scale) (gradients: per width of the
# colvar). Vectors of the same atom are added.
proc ::CVDash::Viz::_arrows {m ids vecs colorid {width 1.0} {kind grad}} {
    variable O; variable gids; variable last_scale
    set max2 0.0
    foreach a $ids v $vecs {
        if {[info exists V($a)]} { set V($a) [vecadd $V($a) $v] } else { set V($a) $v }
    }
    foreach a [array names V] {
        lassign $V($a) vx vy vz
        set l2 [expr {$vx * $vx + $vy * $vy + $vz * $vz}]
        if {$l2 > $max2} { set max2 $l2 }
    }
    if {$max2 < 1e-24} return
    if {$O(grad_mode) eq "scale"} {
        set fact [expr {$kind eq "grad" ? $O(grad_scale) * $width : $O(grad_scale)}]
    } else {
        set fact [expr {$O(grad_norm) / sqrt($max2)}]
    }
    set last_scale [list [expr {sqrt($max2) * $fact}] [expr {$kind eq "grad" ? $fact / $width : $fact}]]
    set s [atomselect $m "index [lsort -integer -unique [array names V]]"]
    try {
        set xyz [$s get {x y z}]
        set order [$s list]
    } finally {
        $s delete
    }
    # (colour and material are items of the molecule's list too)
    lappend gids [list $m [graphics $m color $colorid]]
    lappend gids [list $m [graphics $m material $O(material)]]
    set r $O(arrow_radius)
    set r2 [expr {2.0 * $r}]
    # (the vector arithmetic inline, once per atom)
    foreach start $xyz a $order {
        lassign $V($a) vx vy vz
        set vx [expr {$fact * $vx}]; set vy [expr {$fact * $vy}]; set vz [expr {$fact * $vz}]
        set L [expr {sqrt($vx * $vx + $vy * $vy + $vz * $vz)}]
        if {$L < 0.01} continue
        lassign $start sx sy sz
        set end [list [expr {$sx + $vx}] [expr {$sy + $vy}] [expr {$sz + $vz}]]
        set f [expr {$L > 6.0 * $r ? ($L - 3.0 * $r) / $L : 0.5}]
        set mid [list [expr {$sx + $f * $vx}] [expr {$sy + $f * $vy}] [expr {$sz + $f * $vz}]]
        lappend gids [list $m [graphics $m cylinder $start $mid radius $r resolution 12 filled yes]]
        lappend gids [list $m [graphics $m cone $mid $end radius $r2 resolution 12]]
    }
}

# The rotation of a quaternion colvar: an axis (length ∝ scale) with a
# cone, and two hands at right angles to it, turned by the rotation angle.
proc ::CVDash::Viz::_rotation {m c} {
    variable O; variable gids
    lassign [cv colvar $c value] q0 q1 q2 q3
    set pos {0 0 0}
    if {$O(rot_at) eq "centre"} {
        catch {
            set ids [lsort -integer -unique [concat {*}[cv colvar $c getatomgroups]]]
            set s [atomselect $m "index $ids"]
            set pos [measure center $s]
            $s delete
        }
    }
    set sc $O(rot_scale)
    set L [expr {12.0 * $sc}]; set R [expr {0.7 * $sc}]; set l [expr {5.0 * $sc}]; set r [expr {0.5 * $sc}]
    lappend gids [list $m [graphics $m color $O(rot_color)]]
    lappend gids [list $m [graphics $m material $O(material)]]
    set q0 [expr {max(-1.0, min(1.0, $q0))}]
    set theta [expr {2.0 * 180.0 / acos(-1) * acos($q0)}]
    if {abs($theta) < 1e-6 || 1 - $q0 * $q0 < 1e-12} {
        lappend gids [list $m [graphics $m sphere $pos radius $R resolution 16]]
        return
    }
    set u [vecscale [expr {$L / sqrt(1 - $q0 * $q0) / 2.0}] [list $q1 $q2 $q3]]
    set v1 [vecnorm [veccross $u [expr {abs($q1) < 0.9 * [veclength [list $q1 $q2 $q3]] ? {1 0 0} : {0 1 0}}]]]
    set v2 [vectrans [transabout $u $theta] $v1]
    set tip [vecadd [vecadd $pos $u] [vecscale [expr {8.0 * $R / $L}] $u]]
    lappend gids [list $m [graphics $m cylinder [vecsub $pos $u] [vecadd $pos $u] radius $R resolution 16 filled yes]]
    lappend gids [list $m [graphics $m cone [vecadd $pos $u] $tip radius [expr {1.5 * $R}] resolution 16]]
    lappend gids [list $m [graphics $m cylinder $pos [vecadd $pos [vecscale $l $v1]] radius $r resolution 16 filled yes]]
    lappend gids [list $m [graphics $m cylinder $pos [vecadd $pos [vecscale $l $v2]] radius $r resolution 16 filled yes]]
}

#---------------------------------------------------------------------------
# Focus and motion
#---------------------------------------------------------------------------

# Centre and zoom VMD's view on the atoms of colvars (at the current frame).
proc ::CVDash::Viz::focus {cvs} {
    set m [amol]
    if {![::CVDash::Core::_mol_exists $m]} { error "no molecule" }
    set ids {}
    foreach c $cvs {
        if {![catch {cv colvar $c getatomgroups} groups]} { foreach g $groups { lappend ids {*}$g } }
    }
    set ids [lmap i [lsort -integer -unique $ids] {expr {$i >= 0 ? $i : [continue]}}]
    if {![llength $ids]} { error "select a colvar with atoms" }
    set s [atomselect $m "index $ids" frame [molinfo $m get frame]]
    try {
        set ctr [measure center $s]
        set r 0.0
        foreach p [$s get {x y z}] { set r [expr {max($r, [veclength [vecsub $p $ctr]])}] }
    } finally {
        $s delete
    }
    foreach mm [molinfo list] { molinfo $mm set center [list $ctr] }
    translate to 0 0 0
    scale to [expr {0.9 / ($r + 6.0)}]
    return $ctr
}

# Move the atoms of a colvar back and forth along its gradient (a few
# seconds), then put them back where they were.
proc ::CVDash::Viz::animate_gradient {c {comp 0} {amplitude 1.5} {period 1000} {cycles 2}} {
    set m [amol]
    lassign [gradient $c $comp] ids vecs
    foreach a $ids v $vecs {
        if {[info exists V($a)]} { set V($a) [vecadd $V($a) $v] } else { set V($a) $v }
    }
    set s [atomselect $m "index [lsort -integer -unique [array names V]]"]
    try {
        set order [$s list]
        set xyz0 [$s get {x y z}]
        set mx 0.0
        foreach a $order { set mx [expr {max($mx, [veclength $V($a)])}] }
        if {$mx == 0} { error "the gradient is zero" }
        set dirs [lmap a $order {vecscale [expr {1.0 / $mx}] $V($a)}]
        set t0 [clock milliseconds]
        set dur [expr {$period * $cycles}]
        # at most one image every 10 ms, the time of computing it included
        while {[set t [expr {[clock milliseconds] - $t0}]] < $dur} {
            set d [expr {$amplitude * sin(2 * acos(-1) * $t / double($period))}]
            $s set {x y z} [lmap p $xyz0 u $dirs {vecadd $p [vecscale $d $u]}]
            after [expr {max(0, 10 - ([clock milliseconds] - $t0 - $t))}]
            display update
        }
    } finally {
        catch {$s set {x y z} $xyz0}
        $s delete
        display update
        set ::CVDash::Core::synced {}
    }
}
