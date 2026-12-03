# Tcl procedures for the scripted-tcl library test (adapted from NAMD test 007, in plain Tcl)

# Identity function of a scalar component
proc calc_Id { x } {
  return $x
}

proc calc_Id_gradient { x } {
  return 1.
}

# Vector function of two scalar components (taken in the alphabetical order of their names)
proc calc_pair { x1 x2 } {
  return [list [expr {$x1 + $x2}] [expr {$x1 * $x2}]]
}

# Gradient of each element of the function with respect to each component
proc calc_pair_gradient { x1 x2 } {
  return [list [list 1. $x2] [list 1. $x1]]
}

# Scripted harmonic restraints on both variables
proc calc_colvar_forces { ts } {
  set k 2.
  set ds [cv colvar ds value]
  cv colvar ds addforce [expr {$k * (3.0 - $ds)}]
  foreach { s p } [cv colvar pair value] {}
  cv colvar pair addforce [list [expr {$k * (7.0 - $s)}] [expr {0.1 * $k * (10.0 - $p)}]]
  return
}
