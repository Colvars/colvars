#
# Colvars Dashboard - fonts, widget styles and user preferences
#
# One family and one text size for the whole plugin: interface fonts
# (CvdUI*) and plot fonts (CvdSmall ... CvdBig) are all derived
# from the "Text size" setting. The widget styles that use them are made by
# theme.tcl.
#

namespace eval ::CVDash::Fonts {
    variable family Helvetica
    variable size 12        ;# interface text size in points (Settings)
    variable reference 12   ;# plot text size figures are laid out for
    # font name -> {offset from the text size, weight}
    variable ui {
        CvdUI      {0 normal}
        CvdUIBold  {0 bold}
        CvdUISmall {-2 normal}
        CvdUIHead  {1 bold}
        CvdUISmallBold {-2 bold}
    }
    # the configuration editor's text: a fixed-width family
    variable mono_family ""
    variable plot {
        CvdSmall {-2 normal}
        CvdText  {-1 normal}
        CvdBold  {-1 bold}
        CvdTitle {0 bold}
        CvdBig   {4 bold}
    }
}

proc ::CVDash::Fonts::init {} {
    variable ui; variable plot
    set new 0
    foreach {name spec} [concat $ui $plot] {
        if {$name ni [font names]} { font create $name; set new 1 }
    }
    foreach name {CvdMono CvdMonoBold CvdMonoItalic CvdMonoSmall CvdUISmallItalic} {
        if {$name ni [font names]} { font create $name; set new 1 }
    }
    _keep
    if {$new} { apply }
}

# Tk closes a font that no widget uses, and opens it again at each "font
# measure" (about 1.5 ms): a plot redrawn on an emptied canvas then takes
# 50 ms more. Labels that are never shown keep the plot fonts in use.
proc ::CVDash::Fonts::_keep {} {
    variable plot
    if {[winfo exists .cvdash_fonts]} return
    frame .cvdash_fonts
    foreach {name spec} $plot {
        label .cvdash_fonts.[string tolower $name] -font $name
    }
}

# A fixed-width family that this Tk has.
proc ::CVDash::Fonts::mono {} {
    variable mono_family
    if {$mono_family ne ""} { return $mono_family }
    set have [font families]
    foreach f {Menlo "SF Mono" Monaco Consolas "DejaVu Sans Mono" "Liberation Mono" Courier} {
        if {$f in $have} { set mono_family $f; return $f }
    }
    set mono_family Courier
}

proc ::CVDash::Fonts::_set {table sz} {
    variable family
    foreach {name spec} $table {
        lassign $spec off weight
        font configure $name -family $family -size [expr {max(7, $sz + $off)}] -weight $weight
    }
}

# Set the text size (points) of the interface and the plots. Named fonts
# update every widget that uses them at once.
proc ::CVDash::Fonts::apply {{sz ""}} {
    variable size; variable ui; variable plot; variable family
    if {$sz ne ""} {
        if {![string is integer -strict $sz] || $sz < 8 || $sz > 24} { error "text size must be an integer between 8 and 24 points" }
        set size $sz
    }
    _set $ui $size
    _set $plot $size
    if {"CvdMono" in [font names]} {
        font configure CvdMono -family [mono] -size $size -weight normal -slant roman
        font configure CvdMonoBold -family [mono] -size $size -weight bold -slant roman
        font configure CvdMonoItalic -family [mono] -size $size -weight normal -slant italic
        set small [expr {max(7, $size - 2)}]
        font configure CvdMonoSmall -family [mono] -size $small -weight normal -slant roman
        font configure CvdUISmallItalic -family $family -size $small -weight normal -slant italic
    }
    _styles
}

# Plot fonts at the reference size while figures are drawn (on 1), and back
# at the interface size (on 0): figure text sizes do not depend on how large
# the window's text is.
proc ::CVDash::Fonts::plot_reference {on} {
    variable size; variable reference; variable plot
    if {$size == $reference} return
    _set $plot [expr {$on ? $reference : $size}]
}

proc ::CVDash::Fonts::_styles {} {
    if {[namespace exists ::CVDash::Theme]} { ::CVDash::Theme::fonts }
}

# Give a window the plugin's look (theme.tcl).
proc ::CVDash::Fonts::style_tree {w} {
    ::CVDash::Theme::style_tree $w
}
