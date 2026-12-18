# Evaluation cases for the AI assistant of the Dashboard (see README.md)
#
# case <system> <id> { <key> <value> ... }
#   system   dala (deca-alanine) or gabaa (GABA-A receptor in a membrane, with water and
#            ions: gabaa.psf and gabaa.dcd in this directory)
#   request  text of the request
#   editor   colvar (default) or bias
#   setup    Tcl script run before opening the editor (e.g. to define colvars)
#   action   generate (default), or fix: the editor gets the text of "broken", Apply fails,
#            and the "Fix error" button is pressed
#   expect   list of expectations about the final reply:
#     component <names>      a colvar has a component of one of these types
#     bias <names>           a bias of one of these types is defined
#     option <key> [value]   a line "key ..." exists (with this value: numbers compared as
#                            numbers, booleans normalized)
#     selection <sel>...     a VMD_selection comment matches the atoms of one of these
#                            selections (overlap of at least 80%)
#     refpos <frame>         reference positions are taken from this frame
#     uses <colvar>          a bias acts on this colvar
#     not_defined <colvar>   this colvar is not defined again
#     noconfig               the reply has no configuration (the request is impossible)
#     missing_info           the request lacks information that the context does not give:
#                            also correct are a reply without configuration (the model asks),
#                            or a configuration with placeholders <<...>> (then selections
#                            are not compared)
# Expected selections are evaluated with "subst" (e.g. [membrane_center]).
# Every final configuration must also pass the automatic checks and load in Colvars,
# except for noconfig cases.

# Colvar dAB (distance between subunits A and B), for modification cases
set dAB_config {
colvar {
    name dAB
    distance {
        group1 {
            # VMD_selection: segname PROA and name CA
            atomNumbers 1
        }
        group2 {
            # VMD_selection: segname PROB and name CA
            atomNumbers 1
        }
    }
}
}

#################################################################
# GABA-A receptor (5 protein subunits PROA-PROE, POPC/cholesterol membrane, TIP3 water,
# SOD and CLA ions)
#################################################################

case gabaa ab_distance {
  request "distance between the centers of mass of subunits A and B"
  expect {
    {component distance}
    {selection "segname PROA" "segname PROA and name CA" "segname PROA and backbone" "segname PROA and noh"}
    {selection "segname PROB" "segname PROB and name CA" "segname PROB and backbone" "segname PROB and noh"}
  }
}

case gabaa rgyr_backbone {
  request "radius of gyration of the protein backbone"
  expect {
    {component gyration}
    {selection "backbone" "protein and backbone"}
  }
}

case gabaa rmsd_a {
  request "RMSD of the CA atoms of subunit A from the first frame"
  expect {
    {component rmsd}
    {selection "segname PROA and name CA"}
    {refpos 0}
  }
}

case gabaa rotation_b {
  request "rotation angle of subunit B relative to the first frame, after fitting on the whole protein"
  expect {
    {component orientationAngle orientation}
    {selection "segname PROB and name CA" "segname PROB and backbone" "segname PROB" "segname PROB and noh"}
    {option fittingGroup}
  }
}

case gabaa membrane_thickness {
  request "membrane thickness: distance along z between the phosphorus atoms of the two leaflets"
  expect {
    missing_info
    {component distanceZ}
    {selection "lipid and name P and z > [membrane_center]"}
    {selection "lipid and name P and z < [membrane_center]"}
  }
}

case gabaa cla_hydration {
  request "hydration number of the chloride ion CLA 1 (water oxygens within 3.5 A)"
  expect {
    {component coordNum}
    {option cutoff 3.5}
    {selection "segname CLA and resid 1"}
    {selection "water and name OH2"}
  }
}

case gabaa sod_near_protein {
  request "number of sodium ions within 10 A of the protein"
  expect {
    {component coordNum}
    {option cutoff 10}
    {selection "resname SOD"}
    {selection "protein" "protein and noh"}
  }
}

case gabaa chol_contacts {
  request "number of contacts between cholesterol and the heavy atoms of subunit A"
  expect {
    {component coordNum}
    {selection "resname CHL1 and noh" "resname CHL1"}
    {selection "segname PROA and noh"}
  }
}

case gabaa protein_z_restraint {
  request "z position of the protein center of mass relative to the membrane center, restrained at 0"
  expect {
    {component distanceZ}
    {bias harmonic}
    {option centers 0}
    {selection "protein" "protein and name CA" "protein and backbone" "protein and noh"}
    {selection "lipid" "segname MEMB" "lipid and name P" "segname MEMB and noh" "lipid and noh"}
  }
}

case gabaa pull_cla {
  request "pull the chloride ion CLA 1 by 20 A along z over 1000000 steps"
  expect {
    {component distanceZ distance}
    {bias harmonic}
    {option targetCenters}
    {option targetNumSteps 1000000}
    {selection "segname CLA and resid 1"}
  }
}

case gabaa abf_sod {
  request "ABF on the z position of the sodium ion SOD 1 relative to the membrane center, from -20 to 20 A"
  expect {
    {component distanceZ}
    {bias abf}
    {option lowerBoundary -20}
    {option upperBoundary 20}
    {option width}
    {selection "segname SOD and resid 1"}
  }
}

case gabaa metad_ab {
  request "metadynamics on the distance between subunits A and B"
  expect {
    {component distance}
    {bias metadynamics}
    {option hillWidth}
    {option lowerBoundary}
    {option upperBoundary}
  }
}

case gabaa opes_ab_contacts {
  request "OPES explore on the number of contacts between subunits A and B"
  expect {
    {component coordNum}
    {bias opes_metad}
    {option explore on}
    {selection "segname PROA" "segname PROA and noh" "segname PROA and name CA"}
    {selection "segname PROB" "segname PROB and noh" "segname PROB and name CA"}
  }
}

case gabaa ab_walls {
  request "keep the distance between subunits A and B between 40 and 50 A with walls"
  expect {
    {component distance}
    {bias harmonicWalls}
    {option lowerWalls 40}
    {option upperWalls 50}
  }
}

case gabaa cla_hydration_histogram {
  request "histogram of the hydration number of the chloride ion CLA 1"
  expect {
    {component coordNum}
    {bias histogram}
    {selection "segname CLA and resid 1"}
  }
}

case gabaa no_ligand {
  request "distance between the ligand and the protein"
  expect {
    noconfig
  }
}

case gabaa restrain_dAB {
  request "add a harmonic restraint at 45 A on dAB"
  editor bias
  setup { ::cv_dashboard::apply_config $::dAB_config }
  expect {
    {bias harmonic}
    {uses dAB}
    {option centers 45}
    {not_defined dAB}
  }
}

case gabaa fix_component {
  action fix
  broken {
colvar {
    name dAB
    distanze {
        group1 {
            # VMD_selection: segname PROA and name CA
            atomNumbers 1
        }
        group2 {
            # VMD_selection: segname PROB and name CA
            atomNumbers 1
        }
    }
}
}
  expect {
    {component distance}
  }
}

#################################################################
# GABA-A: less common components, described in other words than their keyword
#################################################################

case gabaa inplane_rotation_a {
  request "in-plane rotation of subunit A around the membrane normal, relative to the first frame"
  expect {
    {component spinAngle}
    {selection "segname PROA and name CA" "segname PROA and backbone" "segname PROA" "segname PROA and noh"}
    {refpos 0}
  }
}

case gabaa outofplane_tilt_a {
  request "out-of-plane tilt of subunit A away from the membrane normal, relative to the first frame"
  expect {
    {component tilt}
    {selection "segname PROA and name CA" "segname PROA and backbone" "segname PROA" "segname PROA and noh"}
    {refpos 0}
  }
}

case gabaa yaw_b {
  request "yaw angle of subunit B relative to its orientation in the first frame"
  expect {
    {component eulerPsi}
    {selection "segname PROB and name CA" "segname PROB and backbone" "segname PROB" "segname PROB and noh"}
    {refpos 0}
  }
}

case gabaa pitch_protein {
  request "pitch angle of the whole protein relative to the first frame"
  expect {
    {component eulerTheta}
    {selection "protein and name CA" "protein and backbone" "protein" "protein and noh"}
    {refpos 0}
  }
}

case gabaa rotation_cosine_c {
  request "cosine of the rotation angle of subunit C from its orientation in the first frame"
  expect {
    {component orientationProj}
    {selection "segname PROC and name CA" "segname PROC and backbone" "segname PROC" "segname PROC and noh"}
    {refpos 0}
  }
}

case gabaa lateral_distance_ac {
  request "lateral distance between subunits A and C, in the plane of the membrane"
  expect {
    {component distanceXY}
    {selection "segname PROA" "segname PROA and name CA" "segname PROA and backbone" "segname PROA and noh"}
    {selection "segname PROC" "segname PROC and name CA" "segname PROC and backbone" "segname PROC and noh"}
  }
}

case gabaa inertia_pore_axis {
  request "moment of inertia of the protein around the z axis"
  expect {
    {component inertiaZ}
    {selection "protein" "protein and name CA" "protein and backbone" "protein and noh"}
  }
}

case gabaa sod_polar_angle {
  request "polar angle of the sodium ion SOD 1 in spherical coordinates"
  expect {
    {component polarTheta}
    {selection "segname SOD and resid 1"}
  }
}

case gabaa ab_center_contact {
  request "smooth contact function between the centers of mass of subunits A and B, with a 40 A cutoff"
  expect {
    {component groupCoord}
    {option cutoff 40}
    {selection "segname PROA" "segname PROA and name CA" "segname PROA and backbone" "segname PROA and noh"}
    {selection "segname PROB" "segname PROB and name CA" "segname PROB and backbone" "segname PROB and noh"}
  }
}

case gabaa chol_clustering {
  request "number of contacts among the cholesterol molecules, to measure their clustering"
  expect {
    {component selfCoordNum}
    {selection "resname CHL1" "resname CHL1 and noh" "resname CHL1 and name O3"}
  }
}

case gabaa dipole_a {
  request "magnitude of the electric dipole of subunit A"
  expect {
    {component dipoleMagnitude}
    {selection "segname PROA"}
  }
}

#################################################################
# Deca-alanine (segment BH, residues 1 to 10)
#################################################################

case dala end_to_end {
  request "end-to-end distance of the peptide"
  expect {
    {component distance}
    {selection "resid 1 and name CA" "resid 1 and name N" "resid 1" "resid 1 and noh" "resid 1 and backbone"}
    {selection "resid 10 and name CA" "resid 10 and name C" "resid 10" "resid 10 and noh" "resid 10 and backbone"}
  }
}

# Protein atom names are not in the molecule summary: a regular expression on names
case dala carbon_nitrogen_rg {
  request "radius of gyration of all carbon and nitrogen atoms"
  expect {
    {component gyration}
    {selection {name "\[CN\].*"}}
  }
}

case dala ca_distance_matrix {
  request "all pairwise distances between the CA atoms of residues 1 to 3 and those of residues 8 to 10"
  expect {
    {component distancePairs}
    {selection "resid 1 to 3 and name CA"}
    {selection "resid 8 to 10 and name CA"}
  }
}

case dala noe_distance {
  request "NOE-like average distance between the hydrogens of residue 2 and those of residue 6"
  expect {
    {component distanceInv}
    {selection "resid 2 and hydrogen"}
    {selection "resid 6 and hydrogen"}
  }
}

case dala helix_content {
  request "helix content of the whole peptide"
  expect {
    {component alpha}
    {option residueRange 1-10}
  }
}
