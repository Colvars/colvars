# Names of the objects defined in a configuration string (config_object_names),
# used by the editor to replace existing objects on Apply
# Run: tclsh test_config_names.tcl

source [file join [file dirname [info script]] common.tcl]
load_proc cv_dashboard.tcl ::cv_dashboard::config_object_names

set cfg {colvarsTrajFrequency 100
colvar {
    name d1  # a comment with a brace OPEN_BRACE
    width 0.1
    distance {
        name inner
        group1 { atomNumbers 1 }
        group2 {
            atomNumbers 2
        }
    }
}
harmonic {
    name restr
    colvars d1
    centers 3.0
    forceConstant 10
}
metadynamics {
    colvars d1
    hillWidth 2
}
Colvar {
    name   d2
}
harmonicWalls {
    colvars d1
    upperWalls 10
    name walls
}
}
# A lone brace in a comment must be ignored (written this way to keep the Tcl source balanced)
set cfg [string map [list OPEN_BRACE "\{"] $cfg]
check "colvars and named biases, not components" [::cv_dashboard::config_object_names $cfg] \
  {{colvar d1} {bias restr} {colvar d2} {bias walls}}
check "empty" [::cv_dashboard::config_object_names ""] {}

finish
