#
# Colvars Dashboard - figure export
#
# Plots are drawn again into a hidden canvas and written as EPS scaled to
# the requested size in points; Ghostscript, when available, converts them
# to PDF, PNG or TIFF. The 3D view is rendered by VMD (snapshot, its
# internal Tachyon, or the external Tachyon program at the plots'
# resolution) to PPM, which Tk converts to PNG. PNGs can be assembled into
# one figure sheet.
#

namespace eval ::CVDash::Figures {
    variable gs ""
    variable formats {eps pdf png tiff}
    variable band 24           ;# px above a plot for its panel letter
}

# Ghostscript executable, or "" when none is found.
proc ::CVDash::Figures::ghostscript {} {
    variable gs
    if {$gs ne ""} { return $gs }
    set cands {}
    foreach name {gs gswin64c gswin32c} {
        set p [auto_execok $name]
        if {$p ne ""} { lappend cands [lindex $p 0] }
    }
    lappend cands /opt/homebrew/bin/gs /usr/local/bin/gs /opt/local/bin/gs /usr/bin/gs
    foreach c $cands {
        if {[file executable $c]} { set gs $c; return $gs }
    }
    return ""
}

# Renderers VMD can use for the 3D view here, best first. "Tachyon" is
# VMD's external Tachyon program, which renders at any resolution; the
# others render at the size of the VMD display.
proc ::CVDash::Figures::renderers {} {
    set have [render list]
    set out {}
    if {"Tachyon" in $have && [tachyon_bin] ne ""} { lappend out Tachyon }
    foreach r {TachyonLOptiXInternal TachyonLOSPRayInternal TachyonInternal snapshot} {
        if {$r in $have} { lappend out $r }
    }
    return $out
}

# The external Tachyon executable VMD is configured with, or "" when there
# is none or it cannot run (a binary can exist and still fail to start, for
# example when macOS refuses a library it links: it is run once to see).
proc ::CVDash::Figures::tachyon_bin {} {
    variable tachyon_ok
    set cands {}
    if {[info exists ::env(TACHYON_BIN)]} { lappend cands $::env(TACHYON_BIN) }
    catch { lappend cands [lindex [render default Tachyon] 0] }
    foreach c $cands {
        if {$c eq "" || ![file executable $c]} continue
        if {![info exists tachyon_ok($c)]} {
            # without arguments Tachyon prints its usage and exits
            catch {exec $c 2>@1} out
            set tachyon_ok($c) [string match "*Valid options*" $out]
        }
        if {$tachyon_ok($c)} { return $c }
    }
    return ""
}

proc ::CVDash::Figures::canvas_size {W H scale} {
    list [expr {int(round($W / double($scale)))}] [expr {int(round($H / double($scale)))}]
}

# Draw one plot into a hidden canvas; returns the canvas path. A panel
# letter gets its own band above the plot, so that it never covers a
# legend. cursor 0: without the current-frame markers.
proc ::CVDash::Figures::render_plot {key cw ch {letter ""} {cursor 1} {c .cvdash_figure_canvas}} {
    variable band
    if {![dict exists $::CVDash::GUI::tabs $key]} {
        error "unknown plot \"$key\" (valid: [join [dict keys $::CVDash::GUI::tabs] {, }])"
    }
    destroy $c
    array unset ::CVDash::Plot::G $c,*
    set top [expr {$letter ne "" ? $band : 0}]
    canvas $c -width $cw -height [expr {$ch - $top}] -background white -highlightthickness 0 -borderwidth 0
    ::CVDash::Plots::draw_$key $c
    if {!$cursor} { $c delete cursor }
    if {$letter ne ""} {
        $c configure -height $ch
        $c move all 0 $top
        $c create text 8 2 -anchor nw -text $letter -fill black -font CvdBig
    }
    return $c
}

# The Ghostscript command line of a job (its arguments). "%" in an output
# name is a page-number format for Ghostscript: kept as a character, unless
# the name is a pattern (escaped by the caller).
proc ::CVDash::Figures::_gs_cmd {job {pattern 0}} {
    set gs [ghostscript]
    if {$gs eq ""} { error "Ghostscript is needed for PDF, PNG and TIFF output (EPS works without it)" }
    if {!$pattern} {
        set job [lmap a $job {
            expr {[string match -sOutputFile=* $a] ? "-sOutputFile=[string map {% %%} [string range $a 13 end]]" : $a}
        }]
    }
    concat [list $gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop] $job
}
proc ::CVDash::Figures::_gs {args} { _gs_run [list $args] 1 }

# Run Ghostscript jobs, at most n at a time; raises the first error.
proc ::CVDash::Figures::_gs_run {jobs {n 4}} {
    set running {}
    set errors {}
    foreach job $jobs {
        if {[llength $running] >= $n} {
            set err [_gs_wait [lindex $running 0]]
            if {$err ne ""} { lappend errors $err }
            set running [lrange $running 1 end]
        }
        lappend running [open |[concat [_gs_cmd $job] [list 2>@1]] r]
    }
    foreach ch $running {
        set err [_gs_wait $ch]
        if {$err ne ""} { lappend errors $err }
    }
    if {[llength $errors]} { error [lindex $errors 0] }
}
proc ::CVDash::Figures::_gs_wait {ch} {
    set output [read $ch]
    if {[catch {close $ch} err]} {
        return "Ghostscript failed: [string trim [expr {$output ne "" ? $output : $err}]]"
    }
    return ""
}

# Tk pads the bounding box by a point; make it exactly the figure size so
# that cropped output (PDF, PNG at a given dpi) has the requested size.
proc ::CVDash::Figures::_set_bbox {eps W H} {
    set fh [open $eps rb]
    set t [read $fh]
    close $fh
    if {[regsub {%%BoundingBox: [-0-9. ]+\n} $t "%%BoundingBox: 0 0 $W $H\n" t] == 1} {
        set fh [open $eps wb]
        puts -nonewline $fh $t
        close $fh
    }
}

# Export one plot as W x H points; returns the files written.
proc ::CVDash::Figures::export_plot {key base formats W H {scale 1.0} {dpi 300} {letter ""} {cursor 1}} {
    foreach f $formats { if {$f ni $::CVDash::Figures::formats} { error "unknown format \"$f\" (valid: eps, pdf, png, tiff)" } }
    if {[llength $formats] == 0} { error "no format chosen" }
    if {[llength [lsearch -all -inline -not -exact $formats eps]] && [ghostscript] eq ""} {
        error "Ghostscript is needed for PDF, PNG and TIFF output (EPS works without it)"
    }
    lassign [_plot_eps $key $base $formats $W $H $scale $letter $cursor $dpi] eps out jobs
    try {
        _gs_run $jobs
    } finally {
        if {"eps" ni $formats} { file delete $eps }
    }
    return $out
}

# The EPS of a plot, and the Ghostscript jobs that make its other formats:
# {eps files jobs} (the EPS is a temporary file when EPS is not asked for).
proc ::CVDash::Figures::_plot_eps {key base formats W H scale letter cursor {dpi 300}} {
    lassign [canvas_size $W $H $scale] cw ch
    if {$cw < 240 || $ch < 160} {
        error "a $W × $H pt figure with text scale $scale leaves only $cw × $ch px for the plot\
               (at least 240 × 160): make it larger or reduce the text scale"
    }
    if {$cw > 6000 || $ch > 6000} {
        error "a $W × $H pt figure with text scale $scale needs a $cw × $ch px plot\
               (at most 6000 × 6000): make it smaller or increase the text scale"
    }
    # (under a temporary name, so that no file of the user is overwritten
    # and then deleted)
    set eps [expr {"eps" in $formats ? "$base.eps" : "$base.tmp[pid].eps"}]
    ::CVDash::Fonts::plot_reference 1
    try {
        set c [render_plot $key $cw $ch $letter $cursor]
        try {
            $c postscript -file $eps -colormode color -x 0 -y 0 -width $cw -height $ch \
                -pagewidth ${W}p -pageanchor sw -pagex 0 -pagey 0
        } finally {
            destroy $c
            ::CVDash::Plots::release_images
        }
    } finally {
        ::CVDash::Fonts::plot_reference 0
    }
    _set_bbox $eps $W $H
    set out {}
    if {"eps" in $formats} { lappend out $eps }
    set jobs {}
    if {"pdf" in $formats} { lappend jobs [list -sDEVICE=pdfwrite -sOutputFile=$base.pdf $eps]; lappend out $base.pdf }
    if {"png" in $formats} {
        lappend jobs [list -sDEVICE=png16m -r$dpi -dTextAlphaBits=4 -dGraphicsAlphaBits=4 -sOutputFile=$base.png $eps]
        lappend out $base.png
    }
    if {"tiff" in $formats} {
        lappend jobs [list -sDEVICE=tiff24nc -sCompression=lzw -r$dpi -sOutputFile=$base.tif $eps]
        lappend out $base.tif
    }
    list $eps $out $jobs
}

# Pixel size {w h} of a 3D render `width` pt wide at `dpi`, with the shape
# of VMD's display; within a cell {w h} (the plot panels of a sheet), no
# taller than the cell.
proc ::CVDash::Figures::res_3d {width dpi {cell {}}} {
    lassign [display get size] dw dh
    set rw [expr {int(round($width * $dpi / 72.0))}]
    set rh [expr {max(1, int(round($rw * double($dh) / max(1, $dw))))}]
    if {[llength $cell] == 2 && $rh > [lindex $cell 1]} {
        set rh [lindex $cell 1]
        set rw [expr {max(1, int(round($rh * double($dw) / max(1, $dh))))}]
    }
    list $rw $rh
}

# Render the VMD 3D view to PNG (via PPM, which Tk reads). res {W H} sets
# the image size for the external Tachyon; the others render at the size
# of the display.
proc ::CVDash::Figures::render_3d {base {renderer snapshot} {white 1} {res {}}} {
    if {$renderer ni [render list]} { error "VMD has no renderer \"$renderer\" (available: [join [render list] {, }])" }
    # absolute: the external Tachyon runs in the output folder
    set base [file normalize $base]
    set tmp $base.tmp[pid]
    set ppm $tmp.ppm
    set oldbg [colorinfo category Display Background]
    ::CVDash::Viz::flush
    if {$white} { color Display Background white }
    try {
        display update
        if {$renderer eq "Tachyon"} {
            set bin [tachyon_bin]
            if {$bin eq ""} { error "the Tachyon program was not found (set TACHYON_BIN)" }
            if {[llength $res] != 2} {
                lassign [display get size] dw dh
                set res [list [expr {2 * $dw}] [expr {2 * $dh}]]
            }
            lassign $res rw rh
            # Tachyon writes nothing when the output path contains a space:
            # run it in the output folder, with plain relative file names
            set here [pwd]
            set tag cvdtachyon[pid]
            cd [file dirname $base]
            try {
                render Tachyon $tag.dat "\"$bin\" -aasamples 12 -res $rw $rh $tag.dat -format PPM -o $tag.ppm"
            } finally {
                set dir [pwd]
                cd $here
                file delete [file join $dir $tag.dat]
                if {[file exists [file join $dir $tag.ppm]]} { file rename -force [file join $dir $tag.ppm] $ppm }
            }
        } else {
            render $renderer $ppm
        }
    } finally {
        if {$white} {
            color Display Background $oldbg
            display update
        }
    }
    if {![file exists $ppm] || [file size $ppm] == 0} {
        file delete $ppm
        error "VMD did not write the rendered image"
    }
    if {[catch {image create photo -file $ppm} img]} {
        file delete $ppm
        error "cannot read the image VMD rendered: $img"
    }
    try {
        $img write $base.png -format png
    } finally {
        image delete $img
        file delete $ppm
    }
    return $base.png
}

# Draw a panel letter onto a PNG (the 3D view). px: pixels per canvas
# pixel of the plots, so that the letter matches theirs in a sheet.
proc ::CVDash::Figures::stamp_letter {png letter px} {
    set c .cvdash_letter_canvas
    destroy $c
    canvas $c -width 40 -height 30 -highlightthickness 0 -borderwidth 0
    $c create text 8 2 -anchor nw -text $letter -fill black -font CvdBig
    set tmp [file rootname $png].tmp[pid]
    try {
        $c postscript -file $tmp.eps -colormode color -x 0 -y 0 -width 40 -height 30 \
            -pagewidth 40p -pageanchor sw -pagex 0 -pagey 0
        _set_bbox $tmp.eps 40 30
        _gs -sDEVICE=pngalpha -r[expr {72.0 * $px}] -dTextAlphaBits=4 -dGraphicsAlphaBits=4 \
            -sOutputFile=$tmp.png $tmp.eps
        set img [image create photo -file $png]
        set L [image create photo -file $tmp.png]
        $img copy $L -to 0 0 -compositingrule overlay
        $img write $png -format png
    } finally {
        destroy $c
        foreach i {img L} { if {[info exists $i]} { image delete [set $i] } }
        file delete $tmp.eps $tmp.png
    }
    return $png
}

# Assemble PNG files into one sheet, row-major. The cell size is `cell`
# (default: the largest panel), reduced so that the sheet stays under
# ~6000 px wide.
proc ::CVDash::Figures::sheet {pngs out {cols 2} {pad 24} {cell {}}} {
    if {[llength $pngs] == 0} { error "no PNG panels to assemble" }
    set imgs {}
    try {
        set cw 0; set ch 0
        foreach f $pngs {
            set im [image create photo -file $f]
            lappend imgs $im
            set cw [expr {max($cw, [image width $im])}]
            set ch [expr {max($ch, [image height $im])}]
        }
        if {[llength $cell] == 2} { lassign $cell cw ch }
        set cols [expr {max(1, min($cols, [llength $imgs]))}]
        set sub [expr {max(1, int(ceil(double($cols * $cw) / 6000)))}]
        set cw [expr {$cw / $sub}]; set ch [expr {$ch / $sub}]
        set rows [expr {int(ceil(double([llength $imgs]) / $cols))}]
        set W [expr {$cols * $cw + ($cols + 1) * $pad}]
        set H [expr {$rows * $ch + ($rows + 1) * $pad}]
        set big [image create photo -width $W -height $H]
        lappend imgs $big
        $big put white -to 0 0 $W $H
        set k 0
        foreach im [lrange $imgs 0 end-1] {
            set r [expr {$k / $cols}]; set q [expr {$k % $cols}]
            set iw [image width $im]; set ih [image height $im]
            # integer scaling only (Tk photos): larger panels are subsampled
            # to fit, much smaller ones (a screen-size 3D render next to
            # 300 dpi plots) enlarged
            set s [expr {max(1, int(ceil(max(double($iw) / $cw, double($ih) / $ch))))}]
            set z [expr {$s == 1 ? max(1, min($cw / $iw, $ch / $ih)) : 1}]
            if {$z > 1} {
                set w [expr {$iw * $z}]; set h [expr {$ih * $z}]
                set how [list -zoom $z $z]
            } else {
                set w [expr {$iw / $s}]; set h [expr {$ih / $s}]
                set how [list -subsample $s $s]
            }
            set x [expr {$pad + $q * ($cw + $pad) + ($cw - $w) / 2}]
            set y [expr {$pad + $r * ($ch + $pad) + ($ch - $h) / 2}]
            $big copy $im -to $x $y {*}$how
            incr k
        }
        $big write $out -format png
    } finally {
        foreach im $imgs { catch {image delete $im} }
    }
    return $out
}

# The figure set: opts as the options of `cvdash figures` without the
# dash (three_d for -3d) and dir:
#   plots {timeline ...}  three_d 0|1  renderer  white 0|1
#   width height (pt)  scale (text size factor)  formats {eps pdf png tiff}
#   dpi  letters 0|1  cursor 0|1 (current-frame markers)
#   sheet 0|1 (one PNG of every panel)  cols  prefix
# Returns {files warnings}.
proc ::CVDash::Figures::create {o} {
    if {![::CVDash::Core::has_data]} { error "nothing to draw: no series (compute them first)" }
    # (no "variable" links: "dict with" sets locals named after the keys)
    set o [dict merge {plots {timeline dist pair energy forces corr} three_d 0 renderer snapshot
        white 1 width 900 height 560 formats {pdf png} dpi 300 letters 0 cursor 1 sheet 0 cols 2
        prefix cvdash scale 1.0} $o]
    dict with o {}
    foreach {v lo hi what} [list $width 100 5000 "width (pt)" $height 80 5000 "height (pt)" \
                                 $dpi 72 2400 "resolution (dpi)" $cols 1 8 "sheet columns"] {
        if {![string is integer -strict $v] || $v < $lo || $v > $hi} { error "$what must be a whole number from $lo to $hi" }
    }
    if {![::CVDash::_finite $scale] || $scale < 0.25 || $scale > 4} { error "the text scale must be between 0.25 and 4" }
    foreach {v what} [list $three_d 3d $white white $letters letters $cursor cursor $sheet sheet] {
        if {![string is boolean -strict $v]} { error "$what must be a boolean, got \"$v\"" }
    }
    foreach f $formats { if {$f ni $::CVDash::Figures::formats} { error "unknown format \"$f\" (valid: eps, pdf, png, tiff)" } }
    if {[llength $formats] == 0 && !$sheet} { error "no format chosen" }
    # raster output (PNG, TIFF, the 3D render, the sheet) of at most 20000 px a side
    foreach {v what} [list $width width $height height] {
        set px [expr {int(round($v * $dpi / 72.0))}]
        if {$px > 20000 && ([llength [lsearch -all -inline -regexp $formats {png|tiff}]] || $three_d || $sheet)} {
            error "a $what of $v pt at $dpi dpi is $px pixels (at most 20000): lower the size or the resolution"
        }
    }
    if {[regexp {[/\\:*?"<>|%]} $prefix] || [string trim $prefix] eq ""} { error "the prefix must be a plain name" }
    foreach p $plots {
        if {![dict exists $::CVDash::GUI::tabs $p]} { error "unknown plot \"$p\" (valid: [join [dict keys $::CVDash::GUI::tabs] {, }])" }
    }
    if {[llength $plots] == 0 && !$three_d} { error "choose at least one plot or the 3D view" }
    if {[file exists $dir] && ![file isdirectory $dir]} { error "\"$dir\" is a file, not a folder" }
    set warnings {}
    if {[ghostscript] eq "" && ([llength [lsearch -all -inline -not -exact $formats eps]] || $sheet)} {
        lappend warnings "Ghostscript was not found: only EPS files were written"
        set formats {eps}
        set sheet 0
    }
    # the sheet is made of the PNG panels
    set pngs_asked [expr {"png" in $formats}]
    if {$sheet && !$pngs_asked} { lappend formats png }
    file mkdir $dir
    set files {}; set pngs {}
    set letter 65
    # every plot's EPS first; then Ghostscript makes the other formats of
    # all of them, several at a time
    set jobs {}; set tmpeps {}
    try {
        foreach p $plots {
            set l [expr {$letters ? [format %c $letter] : ""}]
            incr letter
            lassign [_plot_eps $p [file join $dir ${prefix}_$p] $formats $width $height $scale $l $cursor $dpi] eps out pj
            if {"eps" ni $formats} { lappend tmpeps $eps }
            lappend jobs {*}$pj
            lappend files {*}$out
            foreach f $out { if {[string match *.png $f]} { lappend pngs $f } }
        }
        _gs_run $jobs
    } finally {
        foreach e $tmpeps { file delete $e }
    }
    # the plots' size in pixels: the 3D panel and the sheet's cells
    set cell {}
    if {[llength $plots]} { set cell [list [expr {int(round($width * $dpi / 72.0))}] [expr {int(round($height * $dpi / 72.0))}]] }
    if {$three_d} {
        set base [file join $dir ${prefix}_3d]
        if {[catch {render_3d $base $renderer $white [res_3d $width $dpi $cell]} png]} {
            lappend warnings "3D view: $png"
        } else {
            if {$letters && [ghostscript] ne ""} {
                # the same letter size in pixels as on the plots' PNGs
                set px [expr {double($width) / [lindex [canvas_size $width $height $scale] 0] * $dpi / 72.0}]
                # a render larger than a sheet's cell (a high-resolution
                # display) is shrunk there: its letter as large as the plots'
                if {$sheet && [llength $cell] == 2} {
                    set im [image create photo -file $png]
                    set s [expr {max(1, int(ceil(max(double([image width $im]) / [lindex $cell 0], double([image height $im]) / [lindex $cell 1]))))}]
                    image delete $im
                    set px [expr {$px * $s}]
                }
                if {[catch {stamp_letter $png [format %c $letter] $px} err]} { lappend warnings "the 3D panel was not lettered: $err" }
            }
            lappend files $png
            lappend pngs $png
        }
    }
    if {$sheet && [llength $pngs] > 1} {
        set out [file join $dir ${prefix}_sheet.png]
        sheet $pngs $out $cols 24 $cell
        lappend files $out
    }
    # PNGs made only for the sheet are not kept
    if {$sheet && !$pngs_asked} {
        foreach f $pngs {
            if {[string match *_3d.png $f]} continue
            file delete $f
            set files [lsearch -all -inline -not -exact $files $f]
        }
    }
    list $files $warnings
}
