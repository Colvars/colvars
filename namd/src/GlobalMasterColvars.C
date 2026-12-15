// -*- c++ -*-

#include "GlobalMaster.h"
#include "GlobalMasterColvars.h"
#include "colvarproxy_namd.h"
#include "Molecule.h"
#include "Node.h"


GlobalMasterColvars::GlobalMasterColvars()
{
  proxy.reset(new colvarproxy_namd());
  proxy->set_gm_object(this);
  proxy->init();
  proxy->init_module();
}


GlobalMasterColvars::~GlobalMasterColvars() { reset(); }


void GlobalMasterColvars::calculate() { proxy->calculate(); }


void GlobalMasterColvars::reset()
{
  // Unrequest all positions, total forces, etc from NAMD
  modifyRequestedAtoms().clear();
  modifyForcedAtoms().clear();
  modifyAppliedForces().clear();

  modifyRequestedGroups().clear();
  modifyGroupForces().clear();

  modifyRequestedGridObjects().clear();
  modifyGridObjForces().clear();

  requestTotalForce(false);
}

Molecule* GlobalMasterColvars::get_molecule() const {
  return Node::Object()->molecule;
}
