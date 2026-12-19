#
# Colvars Dashboard - configuration text (no Tk dependency)
#
# The Colvars module parses the configuration; the dashboard does not try
# to understand it. It only splits a configuration into its top-level
# pieces, so that each colvar and bias keeps the text it was written with
# (comments included: the module returns its objects' configuration
# without them) and can be edited, replaced or removed on its own:
#
#   globals  {{kw keyword line} {comment line} ...}   top-level lines
#   blocks   {{keyword K kind colvar|bias|other name N lead L text T} ...}
#            T is the block as written, "keyword { ... }"; L the comment
#            lines just above it.
#
# It also writes configuration: atom groups from VMD selections, colvars
# from VMD's labels, and the automatic colvars of proteins and nucleic
# acids.
#

namespace eval ::CVDash::Config {
    variable indent "    "
    # the longest reference positions written inline, in characters as the
    # module prints them: VMD's message buffer is 8 kB, and a longer line
    # crashes VMD with the Colvars versions before 2026-11-28
    variable max_echo 7000
    # the top-level blocks the module reads as biases (colvarmodule.cpp)
    variable bias_keywords {abf abmd alb harmonic harmonicwalls histogram histogramrestraint
                            linear metadynamics reweightamd opes_metad}
    # templates: category -> {name text ...}
    variable templates
    variable template_dir [file join [file dirname $::CVDash::libdir] templates]
}

#---------------------------------------------------------------------------
# Splitting and joining
#---------------------------------------------------------------------------

# The part of a line before its comment.
proc ::CVDash::Config::_code {line} {
    set i [string first # $line]
    expr {$i < 0 ? $line : [string range $line 0 [expr {$i - 1}]]}
}

# Split a configuration into {globals blocks}. Errors name the line of an
# unmatched brace.
proc ::CVDash::Config::split_config {text} {
    variable bias_keywords
    set globals {}
    set blocks {}
    set lead {}
    set lines [split [string map {"\r\n" "\n" "\r" "\n"} $text] \n]
    set n [llength $lines]
    set pending ""       ;# a lone keyword whose opening brace is on a following line
    set pending_line 0
    for {set i 0} {$i < $n} {incr i} {
        set line [lindex $lines $i]
        set code [_code $line]
        if {[string trim $code] eq ""} {
            if {$pending ne ""} {
                # a blank or comment line between a keyword and its brace
                append pending_text $line \n
                continue
            }
            if {[string trim $line] eq ""} {
                # a blank line ends the comments that lead a block
                foreach l $lead { lappend globals [list comment $l] }
                set lead {}
            } else {
                lappend lead $line
            }
            continue
        }
        set b [string first "\{" $code]
        set c [string first "\}" $code]
        if {$c >= 0 && ($b < 0 || $c < $b)} {
            error "line [expr {$i + 1}]: \"\}\" closes nothing"
        }
        if {$b < 0} {
            set words [regexp -all -inline {\S+} $code]
            if {$pending ne ""} {
                error "line $pending_line: \"$pending\" is not followed by \"\{\""
            }
            if {[llength $words] == 1 && [_brace_follows $lines [expr {$i + 1}]]} {
                set pending [lindex $words 0]
                set pending_line [expr {$i + 1}]
                set pending_text "$line\n"
                continue
            }
            # a keyword of the module
            foreach l $lead { lappend globals [list comment $l] }
            set lead {}
            lappend globals [list kw [string tolower [lindex $words 0]] $line]
            continue
        }
        # a block starts here
        set before [string trim [string range $code 0 [expr {$b - 1}]]]
        if {$before eq ""} {
            if {$pending eq ""} { error "line [expr {$i + 1}]: \"\{\" without a keyword before it" }
            set keyword $pending
            set start $pending_line
            set btext $pending_text
            set pending ""
        } else {
            if {$pending ne ""} { error "line $pending_line: \"$pending\" is not followed by \"\{\"" }
            if {[llength [regexp -all -inline {\S+} $before]] != 1} {
                error "line [expr {$i + 1}]: expected one keyword before \"\{\", found \"$before\""
            }
            set keyword $before
            set start [expr {$i + 1}]
            set btext ""
        }
        set depth 0
        set closed 0
        for {} {$i < $n} {incr i} {
            set line [lindex $lines $i]
            set code [_code $line]
            set k 0
            foreach ch [split $code ""] {
                if {$ch eq "\{"} { incr depth } elseif {$ch eq "\}"} {
                    incr depth -1
                    if {$depth == 0} {
                        set rest [string trim [string range $code [expr {$k + 1}] end]]
                        if {$rest ne ""} {
                            error "line [expr {$i + 1}]: text after the \"\}\" that closes \"$keyword\" (line $start): \"$rest\""
                        }
                        set closed 1
                        break
                    }
                }
                incr k
            }
            append btext $line \n
            if {$closed} break
        }
        if {!$closed} { error "line $start: the \"\{\" of \"$keyword\" is never closed" }
        set kw [string tolower $keyword]
        set kind [expr {$kw eq "colvar" ? "colvar" : ($kw in $bias_keywords ? "bias" : "other")}]
        set btext [string trimright $btext \n]
        lappend blocks [dict create keyword $keyword kind $kind name [block_name $btext] lead $lead text $btext line $start]
        set lead {}
    }
    if {$pending ne ""} { error "line $pending_line: \"$pending\" is not followed by \"\{\"" }
    foreach l $lead { lappend globals [list comment $l] }
    list $globals $blocks
}

proc ::CVDash::Config::_brace_follows {lines i} {
    for {} {$i < [llength $lines]} {incr i} {
        set code [string trim [_code [lindex $lines $i]]]
        if {$code eq ""} continue
        return [string match "\{*" $code]
    }
    return 0
}

# The first-level lines of a block: for each line of its text, the part of
# it that lies directly inside the block's own braces ("" elsewhere).
proc ::CVDash::Config::_level1 {btext} {
    set depth 0
    set out {}
    foreach line [split $btext \n] {
        set code [_code $line]
        set seg ""
        # from brace to brace (a line of reference positions can be long)
        set from 0
        foreach p [regexp -all -indices -inline {[{}]} $code] {
            set i [lindex $p 0]
            if {$depth == 1} { append seg [string range $code $from [expr {$i - 1}]] }
            if {[string index $code $i] eq "\{"} {
                incr depth
                if {$depth == 1} { set seg "" }
            } else {
                incr depth -1
            }
            set from [expr {$i + 1}]
        }
        if {$depth == 1} { append seg [string range $code $from end] }
        lappend out $seg
    }
    return $out
}

# The "name" of a block, at its first level ("" when it has none).
proc ::CVDash::Config::block_name {btext} {
    foreach seg [_level1 $btext] {
        if {[regexp -nocase {^\s*name\s+([^\s\{\}#]+)} $seg -> nm]} { return $nm }
    }
    return ""
}

# The value of a first-level keyword of a block ("" when absent): the rest
# of its line, without the comment. For display only (restraint centres,
# walls, boundaries): the module is what reads the configuration.
proc ::CVDash::Config::block_value {btext key} { lindex [block_values $btext [list $key]] 0 }
# The values of several keywords, read in one pass.
proc ::CVDash::Config::block_values {btext keys} {
    set segs [_level1 $btext]
    set out {}
    foreach key $keys {
        set val ""
        foreach seg $segs {
            if {[regexp -nocase "^\\s*${key}\\s+(.*)\$" $seg -> v]} { set val [string trim $v]; break }
        }
        lappend out $val
    }
    return $out
}

# The component blocks of a colvar (distance, rmsd ...): their keywords.
proc ::CVDash::Config::components {btext} {
    set out {}
    set depth 0
    foreach line [split $btext \n] {
        set code [_code $line]
        # (most lines of a long atom list have no brace)
        if {[string first "\{" $code] < 0 && [string first "\}" $code] < 0} { append pre $code " "; continue }
        foreach ch [split $code ""] {
            if {$ch eq "\{"} {
                if {$depth == 1 && [regexp {(\S+)\s*$} $pre -> kw]} { lappend out $kw }
                incr depth
                set pre ""
                continue
            } elseif {$ch eq "\}"} {
                incr depth -1
                set pre ""
                continue
            }
            append pre $ch
        }
        # (a keyword whose brace is on the next line is kept)
        append pre " "
    }
    return $out
}

# Numbers of a value such as "(1.0, 2.0)" or "10 20": a flat list.
proc ::CVDash::Config::numbers {v} {
    set out {}
    foreach x [regexp -all -inline {[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?} $v] { lappend out [expr {double($x)}] }
    return $out
}

# Globals and blocks back to text.
proc ::CVDash::Config::join_config {globals blocks} {
    set out ""
    foreach g $globals { append out [lindex $g end] \n }
    if {$out ne "" && [llength $blocks]} { append out \n }
    foreach b $blocks {
        foreach l [dict get $b lead] { append out $l \n }
        append out [dict get $b text] \n\n
    }
    string trimright $out \n
}

# The keyword -> line of the globals (the last one of each keyword).
proc ::CVDash::Config::global_value {globals key} {
    set v ""
    foreach g $globals {
        if {[lindex $g 0] eq "kw" && [lindex $g 1] eq [string tolower $key]} {
            set v [string trim [_code [lindex $g 2]]]
            set v [string trim [regsub -nocase "^\\s*$key" $v ""]]
        }
    }
    return $v
}

# Merge global lines: a keyword given again replaces the earlier line
# (indexFile lines accumulate).
proc ::CVDash::Config::merge_globals {old new} {
    set out $old
    foreach g $new {
        if {[lindex $g 0] eq "kw" && [lindex $g 1] ne "indexfile"} {
            set out [lsearch -all -inline -not -index 1 -exact $out [lindex $g 1]]
        } elseif {[lindex $g 0] eq "kw" && [lindex $g 2] in [lmap x $out {lindex $x end}]} {
            continue
        }
        lappend out $g
    }
    # the units come first: the module needs them before any colvar
    set u [lsearch -all -inline -index 1 -exact $out units]
    set rest [lsearch -all -inline -not -index 1 -exact $out units]
    concat [lrange $u end end] $rest
}

# Give every unnamed bias block a name as the module would (keyword and a
# number), so that rebuilding the configuration never renames a bias.
#   taken: names already used
proc ::CVDash::Config::name_biases {blocks taken} {
    variable indent
    set out {}
    foreach b $blocks {
        if {[dict get $b kind] eq "bias" && [dict get $b name] eq ""} {
            set kw [string tolower [dict get $b keyword]]
            set k 1
            while {"$kw$k" in $taken} { incr k }
            set nm $kw$k
            lappend taken $nm
            # the name goes on the line after the block's brace
            set t [dict get $b text]
            set i [string first "\{" $t]
            dict set b text "[string range $t 0 $i]\n${indent}name $nm[string range $t [expr {$i + 1}] end]"
            dict set b name $nm
        }
        lappend out $b
    }
    return $out
}

# Replace the name of a colvar or bias block.
proc ::CVDash::Config::rename_block {b newname} {
    variable indent
    set t [dict get $b text]
    set lines [split $t \n]
    set k 0
    set done 0
    foreach seg [_level1 $t] {
        if {[regexp -nocase {^\s*name\s+[^\s\{\}#]+} $seg]} {
            set line [lindex $lines $k]
            set code [_code $line]
            set rest [string range $line [string length $code] end]
            regsub -nocase {(\mname\s+)[^\s\{\}#]+} $code "\\1$newname" code
            lset lines $k "$code$rest"
            set done 1
            break
        }
        incr k
    }
    if {$done} {
        set t [join $lines \n]
    } else {
        set i [string first "\{" $t]
        set t "[string range $t 0 $i]\n${indent}name $newname[string range $t [expr {$i + 1}] end]"
    }
    dict set b text $t
    dict set b name $newname
    return $b
}

# The colvars a bias block acts on (its "colvars" line).
proc ::CVDash::Config::bias_colvars {btext} {
    regexp -all -inline {\S+} [block_value $btext colvars]
}

# File names of a configuration made absolute: the value of every keyword
# ending in "File" (refPositionsFile, atomsFile, indexFile …) that names an
# existing file relative to dir. The module reads them relative to the
# working folder when it builds the configuration, and it builds it again
# later (after an edit, a change of units, in a session), from wherever VMD
# is then. Returns {text notes}.
proc ::CVDash::Config::absolute_paths {text dir} {
    set out {}
    set notes {}
    foreach line [split $text \n] {
        set code [_code $line]
        if {[regexp -indices -nocase {^\s*(?:\S+\s*\{\s*)*([A-Za-z]*file)\s+(\S+)} $code -> kr vr]} {
            set v [string range $code {*}$vr]
            if {[file pathtype $v] eq "relative" && [file isfile [file join $dir $v]]} {
                set abs [file normalize [file join $dir $v]]
                if {[string first " " $abs] < 0} {
                    set line "[string range $line 0 [expr {[lindex $vr 0] - 1}]]$abs[string range $line [expr {[lindex $vr 1] + 1}] end]"
                } else {
                    lappend notes "the file \"$v\" is read from the working folder: its full name has a space, which Colvars does not read"
                }
            }
        }
        lappend out $line
    }
    list [join $out \n] $notes
}

# The file names given to keywords ending in "file" (refPositionsFile,
# indexFile ...), each replaced by what cmd returns for it (a name with a
# space is left as it is: Colvars would not read it). Returns {text
# changed}.
proc ::CVDash::Config::map_file_paths {text cmd} {
    set out {}
    set changed 0
    foreach line [split $text \n] {
        set code [_code $line]
        if {[regexp -indices -nocase {^\s*(?:\S+\s*\{\s*)*([A-Za-z]*file)\s+(\S+)} $code -> kr vr]} {
            set v [string range $code {*}$vr]
            set w [{*}$cmd $v]
            if {$w ne $v && [string first " " $w] < 0} {
                set line "[string range $line 0 [expr {[lindex $vr 0] - 1}]]$w[string range $line [expr {[lindex $vr 1] + 1}] end]"
                set changed 1
            }
        }
        lappend out $line
    }
    list [join $out \n] $changed
}

# Keywords that make the module run Tcl code (sessions refuse them).
proc ::CVDash::Config::code_keywords {text} {
    set out {}
    foreach line [split $text \n] {
        set code [_code $line]
        foreach kw {sourceTclFile scriptedColvarForces scriptedFunction scriptingAfterBiases} {
            if {[regexp -nocase "(^|\\s)${kw}(\\s|\$)" $code] && $kw ni $out} { lappend out $kw }
        }
    }
    return $out
}

# A name not in the list: name, name~1, name~2 ...
proc ::CVDash::Config::unique_name {name reserved} {
    if {$name ni $reserved} { return $name }
    if {![regexp {^(.*)~(\d+)$} $name -> base num]} { set base $name; set num 1 }
    while {"$base~$num" in $reserved} { incr num }
    return "$base~$num"
}

#---------------------------------------------------------------------------
# Atom groups from VMD selections
#---------------------------------------------------------------------------

# Colvars atom numbers of a selection: 1-based atom indices in VMD.
# ind: the indentation of the line (for lists written on several lines).
proc ::CVDash::Config::atom_line {m seltext {ind ""}} {
    set s [atomselect $m $seltext]
    try {
        set ids [lmap i [$s list] {expr {$i + 1}}]
    } finally {
        $s delete
    }
    if {[llength $ids] == 0} { error "the selection \"$seltext\" has no atoms" }
    ids_line $ids $ind
}

# Long lists are written on several lines, inside braces: very long lines
# are hard to read, and crash VMD when the module prints them (VMD's
# message buffer is 8 kB).
proc ::CVDash::Config::ids_line {ids {ind ""}} {
    variable indent
    set n [llength $ids]
    if {$n > 2 && [lindex $ids end] - [lindex $ids 0] == $n - 1} {
        return "atomNumbersRange [lindex $ids 0]-[lindex $ids end]"
    }
    set per_line 20
    if {$n <= $per_line} { return "atomNumbers $ids" }
    set out "atomNumbers \{"
    for {set i 0} {$i < $n} {incr i $per_line} {
        append out "\n$ind$indent[lrange $ids $i [expr {$i + $per_line - 1}]]"
    }
    append out "\n$ind\}"
}

# The selection named by a comment "# VMD_selection: <selection>" (or with
# the former keyword, "auto-updating selection"), "" if the line is not
# such a comment ("##" disables it). The selection is the rest of the line;
# the older form, with the whole selection in double quotes, is still read
# (a selection never starts with a quote, which is only found in regular
# expressions: name "[CN].*").
proc ::CVDash::Config::selection_comment {line} {
    if {![regexp {^\s*#\s*(?:VMD_selection|auto-updating selection):\s*(.*)$} $line -> sel]} { return "" }
    set sel [string trim $sel]
    regexp {^"(.*)"$} $sel -> sel
    return $sel
}

# An atom-group line that follows the selection: a comment names the
# selection; applying the configuration (or moving it to another
# molecule) writes the atom numbers again.
proc ::CVDash::Config::auto_atoms {m seltext {ind ""}} {
    if {[string first \n $seltext] >= 0} { error "the selection text cannot hold a line break" }
    return "${ind}# VMD_selection: $seltext\n$ind[atom_line $m $seltext $ind]"
}

# Braces opened minus braces closed on a line, without its comment.
proc ::CVDash::Config::_depth {line} {
    set line [_code $line]
    expr {[regexp -all {\{} $line] - [regexp -all {\}} $line]}
}

# What the special comments of a configuration stand for, written again for
# molecule m:
# - "# VMD_selection: <selection>": the atom numbers of the next line
#   starting with "atom" (and those after it, for a list in braces);
# - "# reference positions: frame N" (or "last"): the next refPositionsFile
#   names a file of the coordinates of all atoms in frame N.
# Returns {text warnings}; what cannot be written keeps its lines.
proc ::CVDash::Config::update_selections {text m} {
    set out {}
    set warnings {}
    set seltext ""
    set frame ""
    set depth 0
    foreach line [split $text \n] {
        if {$depth > 0} {
            # (the rest of a list that was replaced)
            incr depth [_depth $line]
            continue
        }
        if {$frame ne "" && [regexp -nocase {^(\s*)refPositionsFile\M} $line -> sp]} {
            if {[catch {write_reference $m $frame} file]} {
                lappend warnings "reference positions: $file; the refPositionsFile line is kept"
                lappend out $line
            } else {
                lappend out "${sp}refPositionsFile $file"
            }
            set frame ""
            continue
        }
        if {[regexp -nocase {^\s*#\s*reference positions:\s*frame\s+(\S+)} $line -> frame]} {
            lappend out $line
            continue
        }
        # (atomNumbers, atomNumbersRange, atomNameResidueRange ...: not the
        # opening of the group itself, "atoms")
        if {$seltext ne "" && [regexp -nocase {^(\s*)atom(?!s\M)} $line -> sp]} {
            if {[catch {atom_line $m $seltext $sp} new]} {
                lappend warnings "VMD selection \"$seltext\": [string map {"the selection " ""} $new]; its atom numbers are kept"
                lappend out $line
            } else {
                lappend out {*}[split "$sp$new" \n]
                set depth [_depth $line]
            }
            set seltext ""
            continue
        }
        lappend out $line
        set s [selection_comment $line]
        if {$s ne ""} { set seltext $s }
    }
    list [join $out \n] $warnings
}

#---------------------------------------------------------------------------
# Reference positions in files
#---------------------------------------------------------------------------

# Write an XYZ file in the working folder or, when it is not writable, in a
# temporary one. Returns its name (absolute: the configuration may be read
# again from another folder).
proc ::CVDash::Config::_write_xyz {name comment names xyz} {
    set dirs [list [pwd]]
    foreach v {TMPDIR TMP TEMP HOME} { if {[info exists ::env($v)]} { lappend dirs $::env($v) } }
    set lines [list [llength $xyz] $comment]
    foreach n $names p $xyz { lappend lines [format "%s %10.4f %10.4f %10.4f" $n {*}$p] }
    foreach d $dirs {
        set f [file join [file normalize $d] $name]
        if {![catch {::CVDash::_write_text $f "[join $lines \n]\n"}]} { return $f }
    }
    error "the file $name cannot be written in [join $dirs {, }]"
}

# The coordinates of all atoms of molecule m in a frame, usable as
# refPositionsFile by any atom group. Returns the file name.
proc ::CVDash::Config::write_reference {m frame} {
    set nf [molinfo $m get numframes]
    if {[string equal -nocase $frame last]} { set frame [expr {$nf - 1}] }
    if {![string is integer -strict $frame] || $frame < 0 || $frame >= $nf} {
        error "no frame \"$frame\" (molecule $m has $nf frames)"
    }
    set s [atomselect $m all frame $frame]
    try {
        _write_xyz "Colvars_ref_mol${m}_frame$frame.xyz" \
            "Created by the Colvars Dashboard: all atoms in frame $frame of molecule [molinfo $m get name]" \
            [$s get name] [$s get {x y z}]
    } finally {
        $s delete
    }
}

#---------------------------------------------------------------------------
# Templates
#---------------------------------------------------------------------------

# The templates of the editor: category (colvar component bias other) ->
# {name text ...}. The files are data: "#_name" starts a template.
proc ::CVDash::Config::templates {{category ""}} {
    variable templates; variable template_dir
    if {![info exists templates]} {
        set templates {}
        foreach cat {colvar component bias other} {
            set d {}
            if {![catch {open [file join $template_dir $cat.colvars]} fh]} {
                fconfigure $fh -encoding utf-8
                set name ""
                set body ""
                while {[gets $fh line] >= 0} {
                    if {[regexp {^#_(.+)$} $line -> nn]} {
                        if {$name ne ""} { dict set d $name [string trim $body \n] }
                        set name [string trim $nn]
                        set body ""
                    } else {
                        append body $line \n
                    }
                }
                if {$name ne ""} { dict set d $name [string trim $body \n] }
                close $fh
            }
            dict set templates $cat $d
        }
    }
    if {$category eq ""} { return $templates }
    dict get $templates $category
}

#---------------------------------------------------------------------------
# Writing colvars
#---------------------------------------------------------------------------

# A new colvar: the "basic colvar" template, or a distance.
proc ::CVDash::Config::new_colvar_text {{name ""} {taken {}}} {
    variable indent
    set t ""
    catch {set t [dict get [templates colvar] "basic colvar"]}
    if {$t eq ""} {
        set t "colvar \{\n${indent}name myColvar\n${indent}distance \{\n${indent}${indent}group1 \{ atomNumbers 1 \}\n${indent}${indent}group2 \{ atomNumbers 2 \}\n${indent}\}\n\}"
    }
    if {$name eq ""} { set name [unique_name myColvar $taken] }
    regsub -nocase -line {^(\s*name\s+)\S+} $t "\\1$name" t
    return $t
}

# A harmonic restraint on colvars, centred on their current values.
proc ::CVDash::Config::harmonic_text {cvs centers {k 10.0}} {
    variable indent
    set c [join [lmap v $centers {
        expr {[llength $v] > 1 ? "([join [lmap x $v {_num $x}] {, }])" : [_num $v]}
    }] " "]
    return "harmonic \{\n${indent}colvars $cvs\n${indent}centers $c\n${indent}forceConstant $k\n\}"
}
proc ::CVDash::Config::_num {x} {
    if {![string is double -strict $x]} { return $x }
    set s [format %.6g $x]
    return $s
}

# Colvars from VMD's labels (bonds, angles, dihedrals) of molecule m:
# {name text ...} for the labels shown, skipping those with atoms of other
# molecules. taken: names in use.
proc ::CVDash::Config::from_labels {m taken} {
    variable indent
    set out {}
    set i2 "$indent$indent"
    foreach {cat n comp short} {Bonds 2 distance d Angles 3 angle angle Dihedrals 4 dihedral dihed} {
        # each label: its atoms {molid index}, its value, show or hide
        foreach l [label list $cat] {
            if {[lindex $l [expr {$n + 1}]] eq "hide"} continue
            set ok 1
            set name $short
            set groups ""
            for {set i 0} {$i < $n} {incr i} {
                lassign [lindex $l $i] lm idx
                if {$lm != $m} { set ok 0; break }
                set s [atomselect $m "index $idx"]
                lassign [lindex [$s get {resname resid name}] 0] rn ri an
                $s delete
                append name [expr {$rn eq "" ? "_[expr {$idx + 1}]" : "_$rn$ri:$an"}]
                append groups "${i2}group[expr {$i + 1}] \{ atomNumbers [expr {$idx + 1}] \}\n"
            }
            if {!$ok} continue
            set name [unique_name $name $taken]
            lappend taken $name
            lappend out $name "colvar \{\n${indent}name $name\n${indent}$comp \{\n$groups${indent}\}\n\}"
        }
    }
    return $out
}

# The reference positions of a selection, as a refPositions line or, when the
# module would print them on a line too long for VMD, a refPositionsFile one.
proc ::CVDash::Config::_ref_line {m desc sel} {
    variable max_echo
    set xyz [$sel get {x y z}]
    # (the module prints "( x , y , z ), ")
    set n 0
    foreach p $xyz { incr n [string length [format "( %.4f , %.4f , %.4f ), " {*}$p]] }
    if {$n <= $max_echo} {
        return "refPositions [join [lmap p $xyz {format "(%.4f, %.4f, %.4f)" {*}$p}] { }]"
    }
    set f [_write_xyz "Colvars_${desc}_mol${m}_ref.xyz" \
        "Created by the Colvars Dashboard: [$sel text], frame 0 of molecule [molinfo $m get name]" [$sel get name] $xyz]
    return "refPositionsFile $f"
}

# The automatic colvars of a protein or a nucleic acid: RMSD from frame 0,
# radius of gyration, orientation and its angle, and the dipole (when the
# atoms have charges). Reference positions are written inline, so that the
# configuration needs no file, unless they are too long for the module to
# print on one line (see max_echo): then they go to a file.
# Returns {name text ...}.
proc ::CVDash::Config::auto_colvars {m {taken {}}} {
    variable indent
    set out {}
    set i2 "$indent$indent"; set i3 "$i2$indent"
    foreach {desc refsel allsel} {protein "protein and name CA" protein
                                  NA "nucleic and name P C4'" nucleic} {
        set ref [atomselect $m $refsel frame 0]
        set all [atomselect $m $allsel]
        try {
            if {[$ref num] < 3} continue
            set ids [ids_line [lmap i [$ref list] {expr {$i + 1}}] $i3]
            set refline ""
            set what [expr {$desc eq "protein" ? "alpha carbons" : "P and C4' atoms"}]
            set mn [molinfo $m get name]
            foreach {suffix comment comp refs} [list \
                rmsd "RMSD of the $what from frame 0 of $mn" rmsd 1 \
                rgyr "radius of gyration of the $what" gyration 0 \
                orientation "orientation (quaternion) from frame 0 of $mn" orientation 1 \
                orientation_angle "rotation angle from frame 0 of $mn" orientationAngle 1] {
                set name ${desc}_$suffix
                if {$name in $taken} continue
                set t "colvar \{\n${indent}# $comment\n${indent}name $name\n${indent}$comp \{\n${i2}atoms \{\n${i3}$ids\n${i2}\}\n"
                if {$refs} {
                    if {$refline eq ""} { set refline [_ref_line $m $desc $ref] }
                    append t "$i2$refline\n"
                }
                append t "${indent}\}\n\}"
                lappend out $name $t
                lappend taken $name
            }
            set q [$all get charge]
            set sumsq 0.0
            foreach x $q { set sumsq [expr {$sumsq + $x * $x}] }
            if {[$all num] > 0 && $sumsq > 0 && "${desc}_dipole_magnitude" ni $taken} {
                set name ${desc}_dipole_magnitude
                set t "colvar \{\n${indent}# dipole of the $desc\n${indent}name $name\n${indent}dipoleMagnitude \{\n${i2}atoms \{\n${i3}[ids_line [lmap i [$all list] {expr {$i + 1}}] $i3]\n${i2}\}\n${indent}\}\n\}"
                lappend out $name $t
            }
        } finally {
            $ref delete
            $all delete
        }
    }
    return $out
}
