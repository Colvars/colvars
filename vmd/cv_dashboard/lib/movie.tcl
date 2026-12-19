#
# Colvars Dashboard - movies of the plots and the 3D view following the
# trajectory
#
# One movie frame per analysed trajectory frame (every n-th). The plots are
# drawn once on hidden canvases; at each frame VMD goes to it, the markers
# that follow the frame are redrawn, and each canvas is written as EPS.
# Ghostscript turns the EPS files into PNG panels, VMD renders the 3D view
# (with the atoms, gradients and forces at that frame), and ffmpeg lays the
# panels out and encodes the movie (WebM or MP4), or writes the frames as
# PNG.
#

namespace eval ::CVDash::Movie {
    # size presets: name {width height label}
    variable sizes {
        hd     {1280 720 "HD, 1280 × 720"}
        fullhd {1920 1080 "Full HD, 1920 × 1080"}
        square {1080 1080 "Square, 1080 × 1080"}
    }
    variable cancel 0          ;# set to stop the movie being made
    variable running 0
    variable jobs {}
    variable nbatch 0
}

# The ffmpeg executable, or "": the path chosen in the movie dialog (kept in the
# preferences), FFMPEG_BIN, PATH, then the usual places on macOS, Linux and
# Windows.
proc ::CVDash::Movie::ffmpeg {} {
    set cands {}
    set p ""
    if {[info exists ::CVDash::GUI::S(ffmpeg_path)]} { set p $::CVDash::GUI::S(ffmpeg_path) }
    if {$p eq "" && [namespace exists ::CVDash::Prefs]} { catch {set p [dict get [::CVDash::Prefs::load] ffmpeg_path]} }
    if {$p ne ""} { lappend cands $p }
    if {[info exists ::env(FFMPEG_BIN)]} { lappend cands $::env(FFMPEG_BIN) }
    set a [auto_execok ffmpeg]
    if {$a ne ""} { lappend cands [lindex $a 0] }
    lappend cands /opt/homebrew/bin/ffmpeg /usr/local/bin/ffmpeg /opt/local/bin/ffmpeg /usr/bin/ffmpeg /snap/bin/ffmpeg
    foreach v {ProgramFiles LOCALAPPDATA} {
        if {[info exists ::env($v)]} {
            lappend cands [file join $::env($v) ffmpeg bin ffmpeg.exe] [file join $::env($v) Microsoft WinGet Links ffmpeg.exe]
        }
    }
    lappend cands C:/ffmpeg/bin/ffmpeg.exe
    foreach c $cands {
        if {$c ne "" && [file isfile $c] && [file executable $c]} { return $c }
    }
    return ""
}

# The version of an ffmpeg program ("7.1"), or an error when it does not run.
proc ::CVDash::Movie::ffmpeg_version {path} {
    if {$path eq "" || ![file isfile $path] || ![file executable $path]} { error "not an executable file: $path" }
    set out [exec $path -hide_banner -version 2>@1]
    if {![regexp {ffmpeg version (\S+)} $out -> v]} { error "$path is not ffmpeg" }
    return $v
}

proc ::CVDash::Movie::no_ffmpeg {} {
    return "ffmpeg was not found. Movies need it: install it (https://ffmpeg.org/download.html; macOS:\
        brew install ffmpeg; Linux: your package manager; Windows: winget install ffmpeg) and choose it\
        in File ▸ Export movie, or set the FFMPEG_BIN environment variable"
}

# Indices of the analysed frames the movie shows: VMD frames first..last
# (-1 = the last analysed frame), every step-th analysed frame.
proc ::CVDash::Movie::samples {first last step} {
    set frames [::CVDash::Core::frames]
    if {$last eq "" || $last < 0} { set last [lindex $frames end] }
    if {$first eq ""} { set first 0 }
    set out {}
    set k 0; set n 0
    foreach f $frames {
        if {$f >= $first && $f <= $last} {
            if {$n % $step == 0} { lappend out $k }
            incr n
        }
        incr k
    }
    return $out
}

# Rectangles {x y w h} of the panels: the caption strip (or {}), the plots in
# order, and the 3D view (or {}). aspect: the plots' width / height (their
# shape on screen), or "" to fill the cells; aspect3: the 3D view's. The 3D
# view takes the left of the frame (as wide as its shape asks, 30-60 %); the
# plots fill a grid, chosen for the largest panels of their shape (or,
# without one, for cells closest to a 1.45 aspect ratio), each centred in
# its cell.
proc ::CVDash::Movie::layout {nplots three_d caption W H {aspect ""} {aspect3 ""}} {
    set top 0
    set cap {}
    if {$caption} {
        set top [expr {max(24, 2 * round($H * 0.03))}]
        set cap [list 0 0 $W $top]
    }
    set rh [expr {$H - $top}]
    set v3d {}
    set rx 0; set rw $W
    if {$three_d} {
        if {!$nplots} {
            set w3 $W
        } elseif {$aspect3 ne ""} {
            set w3 [expr {2 * (int(max(0.3 * $W, min(0.6 * $W, $rh * $aspect3))) / 2)}]
        } else {
            set w3 [expr {2 * (int($W * 0.5) / 2)}]
        }
        set v3d [list 0 $top $w3 $rh]
        set rx $w3; set rw [expr {$W - $w3}]
    }
    set cells {}
    if {$nplots} {
        set best ""
        for {set cols 1} {$cols <= $nplots} {incr cols} {
            set rows [expr {($nplots + $cols - 1) / $cols}]
            set cw [expr {double($rw) / $cols}]; set ch [expr {double($rh) / $rows}]
            if {$aspect ne ""} {
                # the area of a panel of that shape in the cell (larger is better)
                set pw [expr {min($cw, $ch * $aspect)}]
                set d [expr {-$pw * $pw / $aspect}]
            } else {
                set d [expr {abs(log(($cw / $ch) / 1.45))}]
            }
            if {$best eq "" || $d < [lindex $best 0]} { set best [list $d $cols $rows] }
        }
        lassign $best - cols rows
        set cw [expr {$rw / $cols}]; set ch [expr {$rh / $rows}]
        for {set i 0} {$i < $nplots} {incr i} {
            set x [expr {$rx + ($i % $cols) * $cw}]; set y [expr {$top + ($i / $cols) * $ch}]
            if {$aspect ne ""} {
                set pw [expr {int(min($cw, $ch * $aspect))}]; set ph [expr {int(min($ch, $pw / $aspect))}]
                lappend cells [list [expr {$x + ($cw - $pw) / 2}] [expr {$y + ($ch - $ph) / 2}] $pw $ph]
            } else {
                lappend cells [list $x $y $cw $ch]
            }
        }
    }
    list $cap $cells $v3d
}

# A movie fitted to its panels: within at most W x H pixels, the
# arrangement (the plots' rows and columns; the 3D view beside them or above
# them) in which the panels, each in its shape, cover the most area; the
# frame is then just large enough for them. Returns {W H caption plots 3d}
# with the frame's size (even numbers of pixels) and the rectangles as in
# layout.
proc ::CVDash::Movie::fit_layout {nplots three_d caption W H aspect {aspect3 ""}} {
    set top [expr {$caption ? max(24, 2 * round($H * 0.03)) : 0}]
    set Hc [expr {double($H - $top)}]
    set a3 [expr {$aspect3 eq "" ? 1.0 : double($aspect3)}]
    set best ""
    if {$nplots == 0} {
        set h [expr {min($Hc, $W / $a3)}]
        set best [list 0 0 alone 1 1 [expr {$a3 * $h}] $h]
    }
    for {set cols 1} {$cols <= $nplots} {incr cols} {
        set rows [expr {($nplots + $cols - 1) / $cols}]
        # the grid of plots: width / height
        set g [expr {$cols * $aspect / $rows}]
        foreach where [expr {$three_d ? {left top} : {none}}] {
            switch -- $where {
                none { set ch [expr {min($Hc, $W / $g)}]; set cw [expr {$g * $ch}]; set gh $ch; set v 0.0 }
                left { set ch [expr {min($Hc, $W / ($a3 + $g))}]; set cw [expr {($a3 + $g) * $ch}]; set gh $ch
                       set v [expr {$a3 * $ch * $ch}] }
                top  { set cw [expr {min($W, $Hc / (1.0 / $a3 + 1.0 / $g))}]; set ch [expr {$cw / $a3 + $cw / $g}]
                       set gh [expr {$cw / $g}]; set v [expr {$cw * $cw / $a3}] }
            }
            # the plots' panels are (grid height / rows) high
            set panels [expr {$v + $nplots * $aspect * pow($gh / $rows, 2)}]
            set frame [expr {$cw * $ch}]
            if {$best eq "" || $panels > 1.01 * [lindex $best 0] ||
                ($panels > 0.99 * [lindex $best 0] && $frame < [lindex $best 1])} {
                set best [list $panels $frame $where $cols $rows $cw $ch]
            }
        }
    }
    lassign $best - - where cols rows cw ch
    set FW [expr {max(64, 2 * int($cw / 2))}]
    set CH [expr {max(32, 2 * int($ch / 2))}]
    set cap [expr {$caption ? [list 0 0 $FW $top] : {}}]
    set v3d {}
    switch -- $where {
        alone { set v3d [list 0 $top $FW $CH]; set grid {} }
        none  { set grid [list 0 $top $FW $CH] }
        left  {
            set w3 [expr {min($FW, int(round($a3 * $CH)))}]
            set v3d [list 0 $top $w3 $CH]
            set grid [list $w3 $top [expr {$FW - $w3}] $CH]
        }
        top   {
            set h3 [expr {min($CH, int(round($FW / $a3)))}]
            set v3d [list 0 $top $FW $h3]
            set grid [list 0 [expr {$top + $h3}] $FW [expr {$CH - $h3}]]
        }
    }
    set cells {}
    if {$nplots} {
        lassign $grid gx gy gw gh
        set cellw [expr {double($gw) / $cols}]; set cellh [expr {double($gh) / $rows}]
        set pw [expr {int(min($cellw, $cellh * $aspect))}]; set ph [expr {int(min($cellh, $pw / $aspect))}]
        for {set i 0} {$i < $nplots} {incr i} {
            set r [expr {$i / $cols}]; set q [expr {$i % $cols}]
            # a last row that is not full is centred
            set inrow [expr {min($cols, $nplots - $r * $cols)}]
            set x0 [expr {$gx + ($cols - $inrow) * $cellw / 2.0}]
            lappend cells [list [expr {int($x0 + $q * $cellw + ($cellw - $pw) / 2.0)}] \
                [expr {int($gy + $r * $cellh + ($cellh - $ph) / 2.0)}] $pw $ph]
        }
    }
    list $FW [expr {$CH + $top}] $cap $cells $v3d
}

# The plots' shape (width / height) for a shape option: as on screen (when
# the window shows the plots), fill, or a ratio.
proc ::CVDash::Movie::_aspect {shape} {
    if {$shape eq "screen"} {
        if {[namespace exists ::CVDash::GUI] && [llength [info commands ::CVDash::GUI::plot_shape]]} {
            set sh [::CVDash::GUI::plot_shape]
            if {[llength $sh] == 2} { return [expr {double([lindex $sh 0]) / [lindex $sh 1]}] }
        }
        return ""
    }
    if {$shape eq "fill"} { return "" }
    if {[string is double -strict $shape] && $shape >= 0.2 && $shape <= 5} { return [expr {double($shape)}] }
    error "shape must be screen, fill or a width / height ratio between 0.2 and 5, got \"$shape\""
}

# The frame and panels of a movie: {W H caption plots 3d}. fit: the frame
# fitted to its panels (within width x height); otherwise exactly width x
# height, the panels centred in their places.
proc ::CVDash::Movie::plan {nplots three_d caption width height shape fit} {
    set aspect [_aspect $shape]
    set aspect3 ""
    if {$three_d} {
        lassign [display get size] dw dh
        if {$dw > 0 && $dh > 0} { set aspect3 [expr {double($dw) / $dh}] }
    }
    if {$fit && $aspect ne ""} { return [fit_layout $nplots $three_d $caption $width $height $aspect $aspect3] }
    concat [list $width $height] [layout $nplots $three_d $caption $width $height $aspect $aspect3]
}

# Canvas size and resolution for a panel of pw x ph pixels: the plot is laid
# out at a readable size (at least ~360 x 270 canvas pixels, text at the
# plots' own size) and rendered at up to 2.5 pixels per canvas pixel.
proc ::CVDash::Movie::_scale {pw ph} {
    set k [expr {max(1.0, min(2.5, min($pw / 360.0, $ph / 270.0)))}]
    list [expr {max(120, int($pw / $k))}] [expr {max(80, int($ph / $k))}] [expr {72.0 * $k}]
}

# How a plot follows the frames: layer (drawn once, with a layer of
# current-frame markers per frame) or static (one image).
proc ::CVDash::Movie::mode {key cursor} {
    expr {$cursor && [llength [info commands ::CVDash::Plots::cursor_$key]] ? "layer" : "static"}
}

# A rough duration in seconds, for the dialog.
proc ::CVDash::Movie::estimate {nframes plots three_d renderer cursor} {
    set per 0.0
    foreach k $plots {
        set per [expr {$per + [dict get {full 0.15 layer 0.05 static 0.0} [mode $k $cursor]]}]
    }
    if {$three_d} { set per [expr {$per + ($renderer eq "snapshot" ? 0.08 : 1.5)}] }
    expr {$nframes * ($per + 0.02) + 2}
}

proc ::CVDash::Movie::_tmpdir {} {
    set base [pwd]
    foreach v {TMPDIR TMP TEMP} { if {[info exists ::env($v)] && [file isdirectory $::env($v)] && [file writable $::env($v)]} { set base $::env($v); break } }
    if {$base eq [pwd] && [file isdirectory /tmp]} { set base /tmp }
    set d [file join $base cvdash_movie_[pid]_[clock milliseconds]]
    file mkdir $d
    return $d
}

proc ::CVDash::Movie::_eps {c eps cw ch} {
    $c postscript -file $eps -colormode color -x 0 -y 0 -width $cw -height $ch \
        -pagewidth ${cw}p -pageanchor sw -pagex 0 -pagey 0
    ::CVDash::Figures::_set_bbox $eps $cw $ch
}

# Queue an EPS file for conversion to PNG (same name) with a Ghostscript
# device and resolution. Batches of 40 are converted as they fill up, in the
# background (up to three at a time) while the next frames are drawn, so
# that the EPS files never pile up.
proc ::CVDash::Movie::_queue {eps device dpi tmp} {
    variable pending
    lappend pending($device|$dpi) $eps
    if {[llength $pending($device|$dpi)] >= 40} { _flush $device $dpi $tmp }
}
proc ::CVDash::Movie::_flush {device dpi tmp} {
    variable pending; variable jobs; variable nbatch
    if {![info exists pending($device|$dpi)] || [llength $pending($device|$dpi)] == 0} return
    set batch $pending($device|$dpi)
    set pending($device|$dpi) {}
    while {[llength $jobs] >= 3} {
        set job [lindex $jobs 0]
        set jobs [lrange $jobs 1 end]
        _finish $job
    }
    set prefix [file join $tmp batch[incr nbatch]]
    # one Ghostscript run per batch: starting it costs more than a page
    set cmd [::CVDash::Figures::_gs_cmd [concat [list -sDEVICE=$device -r$dpi -dTextAlphaBits=4 \
        -dGraphicsAlphaBits=4 -sOutputFile=[string map {% %%} $prefix]_%05d.png] $batch] 1]
    lappend jobs [list [open |[concat $cmd [list 2>@1]] r] $batch $prefix]
}
# Wait for a batch; its pages get the names of their EPS files.
proc ::CVDash::Movie::_finish {job} {
    lassign $job ch batch prefix
    set err [::CVDash::Figures::_gs_wait $ch]
    if {$err ne ""} { error $err }
    set n 1
    foreach e $batch {
        file rename -force [format ${prefix}_%05d.png $n] [file rootname $e].png
        file delete $e
        incr n
    }
}
proc ::CVDash::Movie::_flush_all {tmp} {
    variable pending; variable jobs
    foreach key [array names pending] {
        lassign [split $key |] device dpi
        _flush $device $dpi $tmp
    }
    while {[llength $jobs]} {
        set job [lindex $jobs 0]
        set jobs [lrange $jobs 1 end]
        _finish $job
    }
}
# Wait for any batch still running (a cancelled or failed movie), ignoring
# its result, so that the temporary folder can go.
proc ::CVDash::Movie::_abandon {} {
    variable jobs
    foreach job $jobs { catch {::CVDash::Figures::_gs_wait [lindex $job 0]} }
    set jobs {}
}

# The caption of a frame: the molecule, the frame and its time.
proc ::CVDash::Movie::caption {molname f} {
    set txt "$molname   ·   frame $f"
    set dt [::CVDash::Core::dt]
    if {$dt > 0} { append txt [format "   ·   %.6g ps" [expr {$f * $dt}]] }
    return $txt
}

# Make a movie. opts:
#   file       the movie (.webm, .mp4), or a folder for PNG frames
#   plots      plot keys (the window's tabs: timeline dist ...)
#   three_d    0|1, renderer, white   the 3D view (see Figures::renderers)
#   first last step   VMD frames first..last (-1: the last), every step-th
#                     analysed frame
#   fps width height  frames per second, pixels (even)
#   format     auto (from the file name), webm (VP9), mp4 (H.264), png
#   caption    0|1: a strip with the molecule, the frame and its time
#   cursor     0|1: the current-frame markers
#   shape      screen (the plots keep their shape in the window), fill (they
#              fill their cells) or a ratio
#   fit        1: the frame fitted to the panels, width x height at most;
#              0: exactly width x height
# progress: a command called with a fraction and a message; Movie::cancel
# set to 1 stops the movie. Returns {file warnings}.
proc ::CVDash::Movie::make {opts {progress ""}} {
    variable pending; variable jobs; variable nbatch; variable cancel; variable running
    set o [dict merge {file "" plots {timeline} three_d 0 renderer snapshot white 1 first 0 last -1 step 1
                       fps 15 width 1280 height 720 format auto caption 1 cursor 1 shape screen fit 1} $opts]
    dict with o {}
    # --- checks, before anything changes
    if {$running} { error "a movie is being made" }
    if {$file eq ""} { error "no output file" }
    if {$format eq "auto"} {
        switch -- [string tolower [file extension $file]] {
            .webm   { set format webm }
            .mp4    { set format mp4 }
            .gif    { set format gif }
            default { set format png }
        }
    }
    if {$format eq "gif"} { error "GIF movies are not made (too slow and large): use WebM (.webm) or MP4 (.mp4)" }
    if {$format ni {webm mp4 png}} { error "unknown movie format \"$format\" (webm, mp4 or png)" }
    if {![namespace exists ::CVDash::GUI]} { error "movies need Tk (VMD with a graphics window)" }
    foreach k $plots {
        if {![dict exists $::CVDash::GUI::tabs $k]} { error "unknown plot \"$k\" (valid: [join [dict keys $::CVDash::GUI::tabs] {, }])" }
    }
    foreach {v what} [list $three_d 3d $white white $caption caption $cursor cursor $fit fit] {
        if {![string is boolean -strict $v]} { error "$what must be a boolean, got \"$v\"" }
    }
    if {[llength $plots] == 0 && !$three_d} { error "choose at least one plot or the 3D view" }
    if {![::CVDash::Core::has_data]} { error "no series: a movie follows the analysed frames (compute them first)" }
    foreach {v lo hi what} [list $fps 1 60 "frames per second" $width 320 3840 width $height 240 2160 height \
                                 $step 1 1000000 step] {
        if {![string is integer -strict $v] || $v < $lo || $v > $hi} { error "$what must be a whole number from $lo to $hi" }
    }
    if {$width % 2 || $height % 2} { error "the width and height must be even numbers of pixels" }
    foreach {v what} [list $first first $last last] {
        if {$v ne "" && ![string is integer -strict $v]} { error "$what frame must be a whole number, got \"$v\"" }
    }
    # (the plots' shape: checked here, used by plan)
    _aspect $shape
    if {$three_d && $renderer ni [::CVDash::Figures::renderers]} {
        error "renderer \"$renderer\" is not available (available: [join [::CVDash::Figures::renderers] {, }])"
    }
    set ks [samples $first $last $step]
    set N [llength $ks]
    if {$N == 0} { error "no analysed frame between $first and $last" }
    if {$N > 20000} { error "$N frames is too many for a movie (at most 20000): use a larger step" }
    set m $::CVDash::Core::molid
    if {![::CVDash::Core::_mol_exists $m]} { error "the analysed molecule no longer exists" }
    set ff [ffmpeg]
    if {$ff eq ""} { error [no_ffmpeg] }
    if {$format eq "webm" && ![string match "*libvpx*" [_encoders $ff]]} {
        error "this ffmpeg ($ff) cannot write WebM (it has no libvpx encoder): choose MP4, or an ffmpeg with libvpx"
    }
    if {([llength $plots] || $caption) && [::CVDash::Figures::ghostscript] eq ""} {
        error "Ghostscript is needed to draw the plots of a movie"
    }
    set target [file normalize $file]
    if {![file isdirectory [file dirname $target]]} { error "the folder \"[file dirname $target]\" does not exist" }
    if {$format eq "png"} {
        if {[file exists $target] && ![file isdirectory $target]} { error "\"$file\" exists and is not a folder" }
    } elseif {[file isdirectory $target]} {
        error "\"$file\" is a folder"
    }

    # --- layout
    lassign [plan [llength $plots] $three_d $caption $width $height $shape $fit] width height caprect cells v3drect
    array unset pending
    set jobs {}; set nbatch 0
    set f0 [molinfo $m get frame]
    set gui [expr {[winfo exists $::CVDash::GUI::w]}]
    set oldbg [colorinfo category Display Background]
    set canvases {}
    set warnings {}
    # panels: {kind index mode pw ph px py}
    set panels {}
    # (from here on, the finally below undoes everything)
    set tmp [_tmpdir]
    set cancel 0
    set running 1
    set ::CVDash::Core::frozen "a movie is being made: wait for it, or stop it"
    try {
        if {$gui} { ::CVDash::GUI::_remove_traces }
        ::CVDash::Fonts::plot_reference 1
        # the 3D view's background: white for every frame, set once
        if {$three_d && $white} { color Display Background white }
        set i 0
        foreach key $plots rect $cells {
            lassign $rect px py pw ph
            lassign [_scale $pw $ph] cw ch dpi
            set md [mode $key $cursor]
            set plot($i) [list $key .cvdash_movie_$i $cw $ch $dpi $md]
            lappend canvases .cvdash_movie_$i
            lappend panels [list plot $i $md $pw $ph $px $py]
            incr i
        }
        if {$caption} {
            lassign $caprect px py pw ph
            set capc .cvdash_movie_caption
            destroy $capc
            # the caption's text at about the plots' size, whatever the width
            set kc [expr {max(1.0, min(2.5, $pw / 960.0))}]
            set ccw [expr {int($pw / $kc)}]; set cch [expr {int($ph / $kc)}]
            canvas $capc -width $ccw -height $cch -background white -highlightthickness 0 -borderwidth 0
            lappend canvases $capc
            lappend panels [list caption 0 full $pw $ph $px $py]
        }
        if {$three_d} {
            lassign $v3drect px py pw ph
            lappend panels [list v3d 0 full $pw $ph $px $py]
        }
        set molname [molinfo $m get name]

        # --- the frames
        set aserial $::CVDash::Core::aserial
        for {set j 0} {$j < $N} {incr j} {
            if {![::CVDash::Core::_mol_exists $m] || $::CVDash::Core::aserial != $aserial || ![::CVDash::Core::has_data]} {
                error "the molecule or its series changed while the movie was made"
            }
            set f [lindex [::CVDash::Core::frames] [lindex $ks $j]]
            animate goto $f
            foreach i [lsort -integer [array names plot]] {
                lassign $plot($i) key c cw ch dpi md
                if {$j == 0 || $md eq "full"} {
                    ::CVDash::Figures::render_plot $key $cw $ch "" [expr {$md ne "layer" && $cursor}] $c
                }
                switch -- $md {
                    full {
                        set e [file join $tmp [format p%d_%05d.eps $i $j]]
                        _eps $c $e $cw $ch
                        _queue $e png16m $dpi $tmp
                    }
                    static - layer {
                        if {$j == 0} {
                            # the plot without its markers, once
                            set e [file join $tmp p${i}_base.eps]
                            _eps $c $e $cw $ch
                            _queue $e png16m $dpi $tmp
                        }
                        if {$md eq "layer"} {
                            # the markers alone, on a transparent page
                            ::CVDash::Plots::cursor_$key $c
                            $c itemconfigure !cursor -state hidden
                            set e [file join $tmp [format p%d_%05d.eps $i $j]]
                            _eps $c $e $cw $ch
                            $c itemconfigure !cursor -state normal
                            _queue $e pngalpha $dpi $tmp
                        }
                    }
                }
            }
            if {$caption} {
                $capc delete all
                $capc create text 8 [expr {$cch / 2}] -anchor w -text [caption $molname $f] -font CvdBold -fill black
                set e [file join $tmp [format c_%05d.eps $j]]
                _eps $capc $e $ccw $cch
                _queue $e png16m [expr {72.0 * $kc}] $tmp
            }
            if {$three_d} {
                # the overlay follows the frame (the window's frame trace is
                # off while the movie is made)
                if {[::CVDash::Viz::enabled]} { catch {::CVDash::Viz::redraw} }
                ::CVDash::Figures::render_3d [file join $tmp [format v_%05d $j]] $renderer 0
            }
            if {$progress ne ""} {
                {*}$progress [expr {0.85 * ($j + 1) / $N}] "Movie: frame $f ([expr {$j + 1}]/$N)"
            }
            # (the Stop button, and the window drawn)
            if {$gui} { update }
            if {$cancel} { error "the movie was cancelled" }
        }
        _flush_all $tmp
        if {$cancel} { error "the movie was cancelled" }
        # --- ffmpeg: layout and encoding
        if {$progress ne ""} { {*}$progress 0.9 "Movie: encoding" }
        if {$gui} { update idletasks }
        _encode $ff $tmp $panels $N $fps $width $height $format $target
    } finally {
        _abandon
        if {$three_d && $white} {
            color Display Background $oldbg
            display update
        }
        array unset pending
        foreach c $canvases { destroy $c }
        ::CVDash::Plots::release_images
        ::CVDash::Fonts::plot_reference 0
        catch {animate goto $f0}
        if {$gui} {
            ::CVDash::GUI::_install_traces
            if {[::CVDash::Viz::enabled]} { catch {::CVDash::Viz::redraw} }
        }
        file delete -force $tmp
        set running 0
        set ::CVDash::Core::frozen ""
    }
    return [list $target $warnings]
}

# Lay the panel sequences out on a white frame and encode them.
proc ::CVDash::Movie::_encode {ff tmp panels N fps W H format target} {
    set args [list -hide_banner -loglevel error -y]
    # a background of exactly N frames: every stream ends with it
    set fc "color=c=white:s=${W}x${H}:r=$fps:d=[expr {double($N) / $fps}]\[bg\]"
    set n 0
    set last bg
    foreach p $panels {
        lassign $p kind i md pw ph px py
        switch -- $kind {
            plot    { set base [file join $tmp p$i] }
            caption { set base [file join $tmp c] }
            v3d     { set base [file join $tmp v] }
        }
        # fit the panel (the crop catches a rounding pixel of the scale)
        set fit "scale=$pw:$ph:force_original_aspect_ratio=decrease,crop='min(iw,$pw)':'min(ih,$ph)',pad=$pw:$ph:(ow-iw)/2:(oh-ih)/2"
        if {$md eq "full"} {
            lappend args -framerate $fps -start_number 0 -i [string map {% %%} $base]_%05d.png
            append fc ";\[$n:v\]$fit:color=white\[s$n\]"
            set s s$n
            incr n
        } else {
            lappend args -loop 1 -framerate $fps -i ${base}_base.png
            append fc ";\[$n:v\]$fit:color=white\[s$n\]"
            set s s$n
            incr n
            if {$md eq "layer"} {
                lappend args -framerate $fps -start_number 0 -i [string map {% %%} $base]_%05d.png
                append fc ";\[$n:v\]format=rgba,$fit:color=black@0\[l$n\];\[$s\]\[l$n\]overlay=0:0\[s$n\]"
                set s s$n
                incr n
            }
        }
        append fc ";\[$last\]\[$s\]overlay=$px:$py\[o$n\]"
        set last o$n
    }
    switch -- $format {
        mp4 {
            set out [file join [file dirname $target] ".[file tail $target].tmp[pid].mp4"]
            set codec [expr {[string match "*libx264*" [_encoders $ff]] ?
                {-c:v libx264 -preset medium -crf 20} : {-c:v mpeg4 -q:v 3}}]
            lappend args -filter_complex $fc -map "\[$last\]" -frames:v $N {*}$codec \
                -pix_fmt yuv420p -movflags +faststart $out
        }
        webm {
            # VP9 (VP8 where this ffmpeg has only that), constant quality
            set out [file join [file dirname $target] ".[file tail $target].tmp[pid].webm"]
            set codec [expr {[string match "*libvpx-vp9*" [_encoders $ff]] ?
                {-c:v libvpx-vp9 -b:v 0 -crf 32 -deadline good -cpu-used 4 -row-mt 1} :
                {-c:v libvpx -b:v 2M -crf 10 -deadline good -cpu-used 4}}]
            lappend args -filter_complex $fc -map "\[$last\]" -frames:v $N {*}$codec -pix_fmt yuv420p -an $out
        }
        png {
            set out [file join $tmp frames]
            file mkdir $out
            lappend args -filter_complex $fc -map "\[$last\]" -frames:v $N -start_number 0 \
                [string map {% %%} $out]/frame_%05d.png
        }
    }
    if {[catch {exec $ff {*}$args 2>@1} msg]} {
        catch {file delete $out}
        error "ffmpeg failed: [string range $msg 0 400]"
    }
    if {$format eq "png"} {
        file mkdir $target
        foreach p [glob -nocomplain -directory $out *.png] { file rename -force $p $target }
    } else {
        file rename -force $out $target
    }
}

proc ::CVDash::Movie::_encoders {ff} {
    variable encoders
    if {![info exists encoders($ff)]} {
        if {[catch {exec $ff -hide_banner -encoders 2>@1} encoders($ff)]} { set encoders($ff) "" }
    }
    return $encoders($ff)
}
