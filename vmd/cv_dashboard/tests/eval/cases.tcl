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
#     selection <sel>...     an auto-updating selection matches the atoms of one of these
#                            selections (overlap of at least 80%)
#     refpos <frame>         reference positions are taken from this frame
#     uses <colvar>          a bias acts on this colvar
#     not_defined <colvar>   this colvar is not defined again
#     noconfig               the reply has no configuration (the request is impossible)
# Expected selections are evaluated with "subst" (e.g. [membrane_center]).
# Every final configuration must also pass the automatic checks and load in Colvars,
# except for noconfig cases.

# Colvar dAB (distance between subunits A and B), for modification cases
set dAB_config {
colvar {
    name dAB
    distance {
        group1 {
            # auto-updating selection: "segname PROA and name CA"
            atomNumbers 1
        }
        group2 {
            # auto-updating selection: "segname PROB and name CA"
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
            # auto-updating selection: "segname PROA and name CA"
            atomNumbers 1
        }
        group2 {
            # auto-updating selection: "segname PROB and name CA"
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

case dala helix_content {
  request "helix content of the whole peptide"
  expect {
    {component alpha}
    {option residueRange 1-10}
  }
}
