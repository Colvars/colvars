// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#include <errno.h>

#include "ConfigList.h"
#include "Controller.h"
#include "DataExchanger.h"
#include "Debug.h"
#include "GlobalMaster.h"
#include "GlobalMasterColvars.h"
#include "GridForceGrid.h"
#include "GridForceGrid.inl"
#include "InfoStream.h"
#include "Lattice.h"
#include "MGridforceParams.h"
#include "Molecule.h"
#include "NamdState.h"
#include "NamdTypes.h"
#include "Node.h"
#include "PDB.h"
#include "Random.h"
#include "ReductionMgr.h"
#include "ResizeArray.h"
#include "ScriptTcl.h"
#include "SimParameters.h"
#include "Vector.h"
#include "common.h"
#include "fstream_namd.h"

#ifdef NAMD_TCL
#include <tcl.h>
#endif

#include <algorithm>

#include "colvarmodule.h"
#include "colvar.h"
#include "colvarbias.h"
#include "colvaratoms.h"
#include "colvarproxy.h"
#include "colvarproxy_namd.h"
#include "colvarproxy_namd_version.h"


colvarproxy_namd::colvarproxy_namd()
  : colvarproxy()
{
  if (cvm::debug())
    iout << "colvars: initializing colvarproxy_namd object.\n" << endi;

  engine_name_ = "NAMD";

  version_int = get_version_from_string(COLVARPROXY_VERSION);

  boltzmann_ = 0.001987191;

  angstrom_value_ = 1.0;

  // In NAMD, masses and charges are already available when initializing Colvars
  updated_masses_ = updated_charges_ = true;
}


void colvarproxy_namd::set_gm_object(GlobalMasterColvars *gm)
{
  globalmaster = gm;
}


int colvarproxy_namd::init()
{
#if CMK_SMP && USE_CKLOOP
  charm_lock_state = CmiCreateLock();
#endif

#if CMK_TRACE_ENABLED
  if ( 0 == CkMyPe() ) {
    traceRegisterUserEvent("GM COLVAR item", GLOBAL_MASTER_CKLOOP_CALC_ITEM);
    traceRegisterUserEvent("GM COLVAR bias", GLOBAL_MASTER_CKLOOP_CALC_BIASES );
    traceRegisterUserEvent("GM COLVAR scripted bias", GLOBAL_MASTER_CKLOOP_CALC_SCRIPTED_BIASES );
  }
#endif

  simparams = Node::Object()->simParameters;

  update_target_temperature();
  set_integration_timestep(simparams->dt);

  if (simparams->accelMDOn) {
    accelMDOn = true;
  } else {
    accelMDOn = false;
  }
  amd_weight_factor = 1.0;

  random.reset(new Random(simparams->randomSeed));

#if !defined (NAMD_UNIFIED_REDUCTION)
  reduction = ReductionMgr::Object()->willSubmit(REDUCTIONS_BASIC);
#endif

#if defined(NODEGROUP_FORCE_REGISTER) && !defined(NAMD_UNIFIED_REDUCTION)
  CProxy_PatchData cpdata(CkpvAccess(BOCclass_group).patchData);
  PatchData *patchData = cpdata.ckLocalBranch();
  nodeReduction = patchData->reduction;
#endif

  // If an input state file was provided for Colvars via NAMD script, record its name
  auto *input_state_from_namd = Node::Object()->configList->find("colvarsInput");
  if (input_state_from_namd) {
    colvarproxy::set_input_prefix(input_state_from_namd->data);
  }

  // Take the default output prefixes from the NAMD script
  colvarproxy::set_output_prefix(std::string(simparams->outputFilename));
  colvarproxy::set_restart_output_prefix(std::string(simparams->restartFilename));
  colvarproxy::set_default_restart_frequency(simparams->restartFrequency);

  // check if it is possible to save output configuration
  if ((!output_prefix_str.size()) && (!restart_output_prefix_str.size())) {
    error("Error: neither the final output state file or the output restart file could be defined, "
          "exiting.\n");
    return COLVARS_INPUT_ERROR;
  }

  if (globalmaster) {
    set_time_step_factor(simparams->globalMasterFrequency);
    init_gm_atoms_map();
  }

  return COLVARS_OK;
}


int colvarproxy_namd::init_module()
{
  int error_code = COLVARS_OK;

  if (! cvmodule) {
    // initialize module: this object will be the communication proxy
    cvmodule = new colvarmodule(this);

    cvmodule->log("Using NAMD interface, version " + cvm::to_str(COLVARPROXY_VERSION) + ".\n");
    cvmodule->cite_feature("NAMD engine");
    cvmodule->cite_feature("Colvars-NAMD interface");

    // save to Node for Tcl script access
    Node::Object()->colvars = cvmodule;

    if (simparams->firstTimestep != 0) {
      cvmodule->set_initial_step(static_cast<cvm::step_number>(simparams->firstTimestep));
    }

  } else {
    error("Error: trying to allocate the Colvars module twice");
    return COLVARS_BUG_ERROR;
  }

  // find the configuration file, if provided
  StringList *config = Node::Object()->configList->find("colvarsConfig");
  errno = 0;
  for ( ; config; config = config->next ) {
    add_config("configfile", config->data);
  }

  // Trigger immediate initialization of the module
  error_code |= colvarproxy::parse_module_config();
  error_code |= colvarproxy_namd::setup();
  error_code |= cvmodule->update_engine_parameters();
  error_code |= cvmodule->setup_input();
  error_code |= cvmodule->setup_output();

  return error_code;
}


colvarproxy_namd::~colvarproxy_namd()
{
#if CMK_SMP && USE_CKLOOP
  CmiDestroyLock(charm_lock_state);
#endif
#if !defined (NAMD_UNIFIED_REDUCTION)
  delete reduction;
#endif
}


int colvarproxy_namd::update_target_temperature()
{
  int error_code = COLVARS_OK;
  if (simparams->rescaleFreq > 0) {
    error_code |= set_target_temperature(simparams->rescaleTemp);
  } else if (simparams->reassignFreq > 0) {
    error_code |= set_target_temperature(simparams->reassignTemp);
  } else if (simparams->langevinOn) {
    error_code |= set_target_temperature(simparams->langevinTemp);
  } else if (simparams->tCoupleOn) {
    error_code |= set_target_temperature(simparams->tCoupleTemp);
  } else if (simparams->loweAndersenOn) {
    error_code |= set_target_temperature(simparams->loweAndersenTemp);
  } else if (simparams->stochRescaleOn) {
    error_code |= set_target_temperature(simparams->stochRescaleTemp);
  } else {
    error_code |= set_target_temperature(0.0);
  }
  return error_code;
}



void colvarproxy_namd::init_gm_atoms_map()
{
  size_t const n_all_atoms = Node::Object()->molecule->numAtoms;
  gm_atoms_map.assign(n_all_atoms, -1);
}


void colvarproxy_namd::request_gm_atom_by_id(int aid, int index)
{
  globalmaster->modifyRequestedAtomsPublic().add(aid);
  if (gm_atoms_map.empty() || (gm_atoms_map.size() <= aid)) {
    cvmodule->error(
        "Bug: gm_atoms_map is empty or insufficiently sized in colvarproxy_namd::init_atom",
        COLVARS_BUG_ERROR);
  }
  gm_atoms_map[aid] = index;
}


int colvarproxy_namd::update_gm_atoms_map(AtomIDList::const_iterator begin,
                                          AtomIDList::const_iterator end)
{
  if (gm_atoms_map.size() != Node::Object()->molecule->numAtoms) {
    init_gm_atoms_map();
  }

  for (AtomIDList::const_iterator a_i = begin; a_i != end; a_i++) {

    if (gm_atoms_map[*a_i] >= 0) continue;

    for (size_t i = 0; i < atoms_ids.size(); i++) {
      if (atoms_ids[i] == *a_i) {
        gm_atoms_map[*a_i] = i;
        break;
      }
    }

    if (gm_atoms_map[*a_i] < 0) {
      // this atom is probably managed by another GlobalMaster:
      // add it here anyway to avoid having to test for array boundaries at each step
      int const index = add_atom_slot(*a_i);
      request_gm_atom_by_id(*a_i, index);
      update_atom_properties(index);
    }
  }

  if (cvm::debug()) {
    cvmodule->log("gm_atoms_map = "+cvm::to_str(gm_atoms_map)+".\n");
  }

  return COLVARS_OK;
}


int colvarproxy_namd::setup()
{
  if (cvmodule->size() == 0) {
    // Module is empty, nothing to do
    return COLVARS_OK;
  }

  int error_code = colvarproxy::setup();

  log("Updating NAMD interface:\n");

  errno = 0;

  if (simparams->wrapAll) {
    log("Warning: enabling wrapAll can lead to inconsistent results "
        "for Colvars calculations: please disable wrapAll, "
        "as is the default option in NAMD.\n");
  }

  if (globalmaster) {
    error_code |= setup_gm_atom_buffers();
    error_code |= setup_gm_atom_group_buffers();
    error_code |= setup_gm_volmap_buffers();
  }

  if (total_force_requested && modified_atom_list()) {
    if (cvm::debug()) {
      log("zeroing out total forces on atoms and groups.\n");
    }
    set_total_forces_invalid();
  }

  size_t const new_features_hash = std::hash<std::string>{}(cvmodule->feature_report(0));
  if (new_features_hash != features_hash) {
    // Nag only once, there may be many run commands with the same configuration
    log(std::string("\n") + cvmodule->feature_report(0) + std::string("\n"));
    features_hash = new_features_hash;
  }

  update_target_temperature();
  log("updating target temperature (T = " + cvm::to_str(target_temperature()) + " K).\n");

  // Note: not needed currently, but may be in the future if NAMD allows
  // redefining the timestep
  set_integration_timestep(simparams->dt);

  return error_code;
}


int colvarproxy_namd::setup_gm_atom_buffers()
{
  log("updating atomic data ("+cvm::to_str(atoms_ids.size())+" atoms).\n");

  size_t i;
  for (i = 0; i < atoms_ids.size(); i++) {
    update_atom_properties(i);

    // zero out mutable arrays
    atoms_positions[i] = cvm::rvector(0.0, 0.0, 0.0);
    atoms_new_colvar_forces[i] = cvm::rvector(0.0, 0.0, 0.0);
  }

  return COLVARS_OK;
}


int colvarproxy_namd::setup_gm_atom_group_buffers()
{
  size_t n_group_atoms = 0;
  for (int ig = 0; ig < globalmaster->getRequestedGroups().size(); ig++) {
    n_group_atoms += globalmaster->getRequestedGroups()[ig].size();
  }

  log("updating group data ("+cvm::to_str(atom_groups_ids.size())+
      " scalable groups, "+
      cvm::to_str(n_group_atoms)+" atoms in total).\n");

  // Note: groupMassBegin, groupMassEnd may be used here, but they won't work for charges
  for (int ig = 0; ig < globalmaster->getRequestedGroups().size(); ig++) {

    // update mass and charge
    update_group_properties(ig);

    atom_groups_coms[ig] = cvm::rvector(0.0, 0.0, 0.0);
    atom_groups_new_colvar_forces[ig] = cvm::rvector(0.0, 0.0, 0.0);
  }
  return COLVARS_OK;
}


int colvarproxy_namd::setup_gm_volmap_buffers()
{
  int error_code = COLVARS_OK;

  log("updating grid object data ("+cvm::to_str(volmaps_ids.size())+
      " grid objects in total).\n");
  for (int imap = 0; imap < globalmaster->getRequestedGridObjects().size(); imap++) {
    volmaps_new_colvar_forces[imap] = 0.0;
  }

  return error_code;
}


int colvarproxy_namd::reset()
{
  if (cvm::debug()) {
    cvmodule->log("colvarproxy_namd::reset()\n");
  }

  int error_code = COLVARS_OK;

  if (globalmaster) {
    globalmaster->reset();

    // TODO: There's no other way to re-initialize gm_atoms_map after
    // clearing and then reloading a new configuration file, so we just
    // assume that the number of atoms is unchanged, and reset gm_atoms_map
    // to -1. However, this might be problematic if NAMD supports
    // reloading a new system with different number of atoms in the future.
    std::fill(gm_atoms_map.begin(), gm_atoms_map.end(), -1);
  }

  // Clear internal atomic data (atoms, groups and volmaps)
  error_code |= colvarproxy::reset();
  internal_gridforce_grids_.clear();

  // Lambdas driven by deleted colvars follow the main lambda again
#if defined(NAMD_SUPPORT_ALCH_LAMBDA_TYPES)
  for (int driven_id : driven_external_params_) {
    int const t = alch_lambda_type_index(driven_id);
    if (t >= 0) simparams->alchLambdaDrivenOn[t] = FALSE;
  }
#endif
  driven_external_params_.clear();

  return error_code;
}


void colvarproxy_namd::calculate()
{
  errno = 0;

  if (globalmaster) NAMD_step = globalmaster->step;

  if (first_timestep) {

    // First run after the proxy is constructed

    colvarproxy_namd::setup();
    cvmodule->update_engine_parameters();
    cvmodule->setup_input();
    cvmodule->setup_output();
    // Controller is only available after full startup phase, so now
    controller = &Node::Object()->state->getController();

    first_timestep = false;

  } else {

    // Use the time step number inherited from GlobalMaster
    if (NAMD_step - previous_NAMD_step == time_step_factor()) {

      cvmodule->it += time_step_factor();
      b_simulation_continuing = false;

    } else {

      // Cases covered by this condition:
      // - run 0
      // - beginning of a new run statement
      // The internal counter is not incremented, and the objects are made
      // aware of this via the following flag
      b_simulation_continuing = true;

      // Update NAMD output and restart prefixes
      colvarproxy::set_output_prefix(std::string(simparams->outputFilename));
      colvarproxy::set_restart_output_prefix(std::string(simparams->restartFilename));
      colvarproxy::set_default_restart_frequency(simparams->restartFrequency);
      cvmodule->setup_output();
    }
  }

  previous_NAMD_step = NAMD_step;

  if (accelMDOn) update_accelMD_info();

  if (globalmaster) {
    auto *lattice = globalmaster->get_lattice();
    boundaries_.set_boundaries(lattice->a_p(), lattice->b_p(), lattice->c_p(),
                               cvm::rvector{lattice->a().x, lattice->a().y, lattice->a().z},
                               cvm::rvector{lattice->b().x, lattice->b().y, lattice->b().z},
                               cvm::rvector{lattice->c().x, lattice->c().y, lattice->c().z});
    read_gm_atom_buffers();
  }

  if (cvm::debug()) {
    print_input_atomic_data();
  }
  // call the collective variable module
  if (cvmodule->calc() != COLVARS_OK) {
    error("Error in the collective variables module.\n");
  }

  if (total_force_requested) {
    // Total forces will be valid at the next step (this function is only called once)
    set_total_forces_valid();
  }

  if (cvm::debug()) {
    print_output_atomic_data();
  }

  if (globalmaster) {
    send_gm_atom_forces();
  }

  // send MISC energy
  #if defined(NODEGROUP_FORCE_REGISTER) && !defined(NAMD_UNIFIED_REDUCTION)
  if(!simparams->CUDASOAintegrate) {
    reduction->submit();
  }
  #else
  #if !defined(NAMD_UNIFIED_REDUCTION)
  reduction->submit();
  #else
  // submitReduction();
  #endif
  #endif

  // NAMD does not destruct GlobalMaster objects, so we must remember
  // to write all output files at the end of a run
  if (NAMD_step == simparams->N) {
    post_run();
  }

}


void colvarproxy_namd::read_gm_atom_buffers()
{
  if (cvm::debug()) {
    cvmodule->log(std::string(cvm::line_marker) + "colvarproxy_namd, step no. " +
             cvm::to_str(cvmodule->it) + "\n" + "Updating atomic data arrays from GlobalMaster.\n");
  }

  // must delete the forces applied at the previous step: we can do
  // that because they have already been used and copied to other
  // memory locations
  globalmaster->modifyForcedAtomsPublic().clear();
  globalmaster->modifyAppliedForcesPublic().clear();

  // If new atomic positions or forces have been requested by other
  // GlobalMaster objects, add these to the atom map as well
  size_t const n_all_atoms = Node::Object()->molecule->numAtoms;
  if (modified_atom_list() ||               /* Colvars just requested new atoms */
      (gm_atoms_map.size() != n_all_atoms) ||  /* The system topology has changed */
      (int(atoms_ids.size()) <              /* Another GlobalMaster requested new atoms */
       (globalmaster->getAtomIdEndPublic() - globalmaster->getAtomIdBeginPublic())) ||
      (int(atoms_ids.size()) <              /* Another GlobalMaster requested new total forces */
       (globalmaster->getForceIdEndPublic() - globalmaster->getForceIdBeginPublic()))) {
    update_gm_atoms_map(globalmaster->getAtomIdBeginPublic(), globalmaster->getAtomIdEndPublic());
    update_gm_atoms_map(globalmaster->getForceIdBeginPublic(), globalmaster->getForceIdEndPublic());
    reset_modified_atom_list(); // reset the flag as needed
  }

  // prepare local arrays
  for (size_t i = 0; i < atoms_ids.size(); i++) {
    atoms_positions[i] = cvm::rvector(0.0, 0.0, 0.0);
    atoms_total_forces[i] = cvm::rvector(0.0, 0.0, 0.0);
    atoms_new_colvar_forces[i] = cvm::rvector(0.0, 0.0, 0.0);
  }

  for (size_t i = 0; i < atom_groups_ids.size(); i++) {
    atom_groups_total_forces[i] = cvm::rvector(0.0, 0.0, 0.0);
    atom_groups_new_colvar_forces[i] = cvm::rvector(0.0, 0.0, 0.0);
  }

  for (int imap = 0; imap < volmaps_ids.size(); imap++) {
    volmaps_new_colvar_forces[imap] = 0.0;
  }

  {
    if (cvm::debug()) {
      cvmodule->log("Updating positions arrays.\n");
    }
    size_t n_positions = 0;
    AtomIDList::const_iterator a_i = globalmaster->getAtomIdBeginPublic();
    AtomIDList::const_iterator a_e = globalmaster->getAtomIdEndPublic();
    PositionList::const_iterator p_i = globalmaster->getAtomPositionBeginPublic();

    for ( ; a_i != a_e; ++a_i, ++p_i ) {
      atoms_positions[gm_atoms_map[*a_i]] = cvm::rvector((*p_i).x, (*p_i).y, (*p_i).z);
      n_positions++;
    }

    // The following had to be relaxed because some atoms may be forced without their position being requested
    // if (n_positions < atoms_ids.size()) {
    //   cvmodule->error("Error: did not receive the positions of all atoms.\n", COLVARS_BUG_ERROR);
    // }
  }

  if (total_force_requested && cvmodule->step_relative() > 0) {

    // sort the force arrays the previous step
    // (but only do so if there *is* a previous step!)

    {
      if (cvm::debug()) {
        cvmodule->log("Updating total forces arrays.\n");
      }
      size_t n_total_forces = 0;
      AtomIDList::const_iterator a_i = globalmaster->getForceIdBeginPublic();
      AtomIDList::const_iterator a_e = globalmaster->getForceIdEndPublic();
      ForceList::const_iterator f_i = globalmaster->getTotalForcePublic();

      for ( ; a_i != a_e; ++a_i, ++f_i ) {
        if (gm_atoms_map[*a_i] < 0) {
          cvmodule->error("Bug: gm_atoms_map at " + cvm::to_str(*a_i) + " is less than zero!\n",
                     COLVARS_BUG_ERROR);
        }
        atoms_total_forces[gm_atoms_map[*a_i]] = cvm::rvector((*f_i).x, (*f_i).y, (*f_i).z);
        n_total_forces++;
      }

      if ( (! b_simulation_continuing) &&
           (n_total_forces < atoms_ids.size()) ) {
        cvmodule->error("Error: total forces were requested, but total forces "
                   "were not received for all atoms.\n"
                   "The most probable cause is combination of energy "
                   "minimization with a biasing method that requires MD (e.g. ABF).\n"
                   "Always run minimization and ABF separately.", COLVARS_INPUT_ERROR);
      }
    }

    {
      if (cvm::debug()) {
        cvmodule->log("Updating group total forces arrays.\n");
      }
      ForceList::const_iterator f_i = globalmaster->getGroupTotalForceBeginPublic();
      ForceList::const_iterator f_e = globalmaster->getGroupTotalForceEndPublic();
      size_t i = 0;
      if ( (! b_simulation_continuing) &&
           ((f_e - f_i) != ((int) atom_groups_ids.size())) ) {
        cvmodule->error("Error: total forces were requested for scalable groups, "
                   "but they are not in the same number from the number of groups.\n"
                   "The most probable cause is combination of energy "
                   "minimization with a biasing method that requires MD (e.g. ABF).\n"
                   "Always run minimization and ABF separately.", COLVARS_INPUT_ERROR);
      }
      for ( ; f_i != f_e; f_i++, i++) {
        atom_groups_total_forces[i] = cvm::rvector((*f_i).x, (*f_i).y, (*f_i).z);
      }
    }
  }

  {
    if (cvm::debug()) {
      cvmodule->log("Updating group positions arrays.\n");
    }
    // update group data (only coms available so far)
    size_t ig;
    // note: getGroupMassBegin() could be used here, but masses and charges
    // have already been calculated from the last call to setup()
    PositionList::const_iterator gp_i = globalmaster->getGroupPositionBeginPublic();
    for (ig = 0; gp_i != globalmaster->getGroupPositionEndPublic(); gp_i++, ig++) {
      atom_groups_coms[ig] = cvm::rvector(gp_i->x, gp_i->y, gp_i->z);
    }
  }

  {
    if (cvm::debug()) {
      log("Updating grid objects.\n");
    }
    // Using a simple nested loop: there probably won't be so many maps that
    // this becomes performance-limiting
    IntList::const_iterator goi_i = globalmaster->getGridObjIndexBeginPublic();
    BigRealList::const_iterator gov_i = globalmaster->getGridObjValueBeginPublic();
    for ( ; gov_i != globalmaster->getGridObjValueEndPublic(); goi_i++, gov_i++) {
      if (cvm::debug()) {
        log("  ID = " + cvm::to_str(*goi_i) + ", value = " + cvm::to_str(*gov_i) + ".\n");
      }
      for (size_t imap = 0; imap < volmaps_ids.size(); imap++) {
        if (volmaps_ids[imap] == *goi_i) {
          volmaps_values[imap] = *gov_i;
          break;
        }
      }
    }
  }
}


void colvarproxy_namd::send_gm_atom_forces()
{
  // communicate all forces to the MD integrator
  for (size_t i = 0; i < atoms_ids.size(); i++) {
    cvm::rvector const &f = atoms_new_colvar_forces[i];
    globalmaster->modifyForcedAtomsPublic().add(atoms_ids[i]);
    globalmaster->modifyAppliedForcesPublic().add(Vector(f.x, f.y, f.z));
  }

  if (atom_groups_new_colvar_forces.size() > 0) {
    globalmaster->modifyGroupForcesPublic().resize(globalmaster->requestedGroups().size());
    ForceList::iterator gf_i = globalmaster->modifyGroupForcesPublic().begin();
    for (int ig = 0; gf_i != globalmaster->modifyGroupForcesPublic().end(); gf_i++, ig++) {
      cvm::rvector const &f = atom_groups_new_colvar_forces[ig];
      *gf_i = Vector(f.x, f.y, f.z);
    }
  }

  if (volmaps_new_colvar_forces.size() > 0) {
    globalmaster->modifyGridObjForcesPublic().resize(globalmaster->requestedGridObjs().size());
    globalmaster->modifyGridObjForcesPublic().setall(0.0);
    IntList::const_iterator goi_i = globalmaster->getGridObjIndexBeginPublic();
    BigRealList::iterator gof_i = globalmaster->modifyGridObjForcesPublic().begin();
    for ( ; goi_i != globalmaster->getGridObjIndexEndPublic(); goi_i++, gof_i++) {
      for (size_t imap = 0; imap < volmaps_ids.size(); imap++) {
        if (volmaps_ids[imap] == *goi_i) {
          *gof_i = volmaps_new_colvar_forces[imap];
          break;
        }
      }
    }
  }
}


cvm::real colvarproxy_namd::rand_gaussian() { return random->gaussian(); }


void colvarproxy_namd::update_accelMD_info() {
  // This aMD factor is from previous step!
  amd_weight_factor = std::exp(controller->accelMDdV / (target_temperature() * boltzmann()));
}

cvm::real colvarproxy_namd::get_accelMD_factor() const { return amd_weight_factor; }

bool colvarproxy_namd::accelMD_enabled() const { return accelMDOn; }


// Callback functions

void colvarproxy_namd::init_tcl_pointers()
{
#ifdef NAMD_TCL
  // Store pointer to NAMD's Tcl interpreter
  set_tcl_interp(Node::Object()->getScript()->interp);
#else
  colvarproxy::init_tcl_pointers(); // Create dedicated interpreter
#endif
}

int colvarproxy_namd::run_force_callback()
{
  return colvarproxy::tcl_run_force_callback();
}

int colvarproxy_namd::run_colvar_callback(
                          std::string const &name,
                          std::vector<const colvarvalue *> const &cvc_values,
                          colvarvalue &value)
{
  return colvarproxy::tcl_run_colvar_callback(name, cvc_values, value);
}

int colvarproxy_namd::run_colvar_gradient_callback(
                          std::string const &name,
                          std::vector<const colvarvalue *> const &cvc_values,
                          std::vector<cvm::matrix2d<cvm::real> > &gradient)
{
  return colvarproxy::tcl_run_colvar_gradient_callback(name, cvc_values,
                                                       gradient);
}


void colvarproxy_namd::add_energy(cvm::real energy)
{
  #if defined(NODEGROUP_FORCE_REGISTER) && !defined(NAMD_UNIFIED_REDUCTION)
  if (simparams->CUDASOAintegrate) {
    nodeReduction->item(REDUCTION_MISC_ENERGY) += energy;
  } else {
    reduction->item(REDUCTION_MISC_ENERGY) += energy;
  }
  #else
  #if !defined(NAMD_UNIFIED_REDUCTION)
  reduction->item(REDUCTION_MISC_ENERGY) += energy;
  #else
  if (globalmaster) {
    globalmaster->addReductionEnergyPublic(REDUCTION_MISC_ENERGY, energy);
  }
#endif
#endif
}

void colvarproxy_namd::request_total_force(bool yesno)
{
  if (cvm::debug()) {
    cvmodule->log("colvarproxy_namd::request_total_force()\n");
  }
  total_force_requested = yesno;
  if (globalmaster) globalmaster->requestTotalForcePublic(total_force_requested);
  if (cvm::debug()) {
    cvmodule->log("colvarproxy_namd::request_total_force() end\n");
  }
}


void colvarproxy_namd::log(std::string const &message)
{
  std::istringstream is(message);
  std::string line;
  while (std::getline(is, line))
    iout << "colvars: " << line << "\n";
  iout << endi;
}


void colvarproxy_namd::error(std::string const &message)
{
  log(message);
  switch (cvmodule->get_error()) {
  case COLVARS_FILE_ERROR:
    errno = EIO; break;
  case COLVARS_NOT_IMPLEMENTED:
    errno = ENOSYS; break;
  case COLVARS_MEMORY_ERROR:
    errno = ENOMEM; break;
  }
  std::string const errmsg("Errors in the Colvars module (check the full output for details)\n\n" +
                           message);
  if (errno) {
    NAMD_err(errmsg.c_str());
  } else {
    NAMD_die(errmsg.c_str());
  }
}


int colvarproxy_namd::check_atom_id(int atom_number)
{
  // NAMD's internal numbering starts from zero
  int const aid = (atom_number-1);

  if (cvm::debug())
    cvmodule->log("Adding atom "+cvm::to_str(atom_number)+
        " for collective variables calculation.\n");

  if ( (aid < 0) || (aid >= Node::Object()->molecule->numAtoms) ) {
    cvmodule->error("Error: invalid atom number specified, "+
               cvm::to_str(atom_number)+"\n", COLVARS_INPUT_ERROR);
    return COLVARS_INPUT_ERROR;
  }

  return aid;
}


int colvarproxy_namd::check_atom_name_selections_available()
{
  return COLVARS_OK;
}


int colvarproxy_namd::init_atom(int atom_number)
{
  int aid = check_atom_id(atom_number);

  if (aid < 0) {
    return COLVARS_INPUT_ERROR;
  }

  int index = find_atom_by_id(aid);

  if (index >= 0) {
    increase_refcount(index);
    return index;
  }

  index = add_atom_slot(aid);
  if (globalmaster) request_gm_atom_by_id(aid, index);
  update_atom_properties(index);
  return index;
}


int colvarproxy_namd::check_atom_id(cvm::residue_id const &residue,
                                    std::string const     &atom_name,
                                    std::string const     &segment_id)
{
  int const aid =
    (segment_id.size() ?
     Node::Object()->molecule->get_atom_from_name(segment_id.c_str(),
                                                  residue,
                                                  atom_name.c_str()) :
     Node::Object()->molecule->get_atom_from_name("MAIN",
                                                  residue,
                                                  atom_name.c_str()));

  if (aid < 0) {
    // get_atom_from_name() has returned an error value
    cvmodule->error("Error: could not find atom \""+
               atom_name+"\" in residue "+
               cvm::to_str(residue)+
               ( (segment_id != "MAIN") ?
                 (", segment \""+segment_id+"\"") :
                 ("") )+
               "\n", COLVARS_INPUT_ERROR);
    return COLVARS_INPUT_ERROR;
  }

  return aid;
}



/// For AMBER topologies, the segment id is automatically set to
/// "MAIN" (the segment id assigned by NAMD's AMBER topology parser),
/// and is therefore optional when an AMBER topology is used
int colvarproxy_namd::init_atom(cvm::residue_id const &residue,
                                std::string const     &atom_name,
                                std::string const     &segment_id)
{
  int const aid = check_atom_id(residue, atom_name, segment_id);

  if (aid < 0) {
    return COLVARS_INPUT_ERROR;
  }

  int index = find_atom_by_id(aid);
  if (index >= 0) {
    increase_refcount(index);
    return index;
  }

  if (cvm::debug())
    cvmodule->log("Adding atom \""+
        atom_name+"\" in residue "+
        cvm::to_str(residue)+
        " (index "+cvm::to_str(aid)+
        ") for collective variables calculation.\n");

  index = add_atom_slot(aid);
  if (globalmaster) request_gm_atom_by_id(aid, index);
  update_atom_properties(index);
  return index;
}


void colvarproxy_namd::clear_atom(int index)
{
  colvarproxy::clear_atom(index);
  // TODO remove it from GlobalMaster arrays?
}


void colvarproxy_namd::update_atom_properties(int index)
{
  Molecule *mol = Node::Object()->molecule;
  // update mass
  double const mass = mol->atommass(atoms_ids[index]);
  if (mass <= 0.001) {
    this->log("Warning: near-zero mass for atom "+
              cvm::to_str(atoms_ids[index]+1)+
              "; expect unstable dynamics if you apply forces to it.\n");
  }
  atoms_masses[index] = mass;
  // update charge
  atoms_charges[index] = mol->atomcharge(atoms_ids[index]);
}


colvarproxy_namd::e_pdb_field colvarproxy_namd::pdb_field_str2enum(std::string const &pdb_field_str)
{
  auto pdb_field = e_pdb_field::none;

  if (colvarparse::to_lower_cppstr(pdb_field_str) == colvarparse::to_lower_cppstr("O")) {
    pdb_field = e_pdb_field::occ;
  }
  if (colvarparse::to_lower_cppstr(pdb_field_str) == colvarparse::to_lower_cppstr("B")) {
    pdb_field = e_pdb_field::beta;
  }
  if (colvarparse::to_lower_cppstr(pdb_field_str) == colvarparse::to_lower_cppstr("X")) {
    pdb_field = e_pdb_field::x;
  }
  if (colvarparse::to_lower_cppstr(pdb_field_str) == colvarparse::to_lower_cppstr("Y")) {
    pdb_field = e_pdb_field::y;
  }
  if (colvarparse::to_lower_cppstr(pdb_field_str) == colvarparse::to_lower_cppstr("Z")) {
    pdb_field = e_pdb_field::z;
  }

  if (pdb_field == e_pdb_field::none) {
    cvmodule->error("Error: unsupported PDB field, \"" + pdb_field_str + "\".\n",
                    COLVARS_INPUT_ERROR);
  }

  return pdb_field;
}


int colvarproxy_namd::load_coords_pdb(char const *pdb_filename,
                                      std::vector<cvm::atom_pos> &pos,
                                      const std::vector<int> &indices,
                                      std::string const &pdb_field_str,
                                      double const pdb_field_value)
{
  if (pdb_field_str.size() == 0 && indices.size() == 0) {
    cvmodule->error("Bug alert: either PDB field should be defined or list of "
               "atom IDs should be available when loading atom coordinates!\n", COLVARS_BUG_ERROR);
  }

  e_pdb_field pdb_field_index;
  bool const use_pdb_field = (pdb_field_str.size() > 0);
  if (use_pdb_field) {
    pdb_field_index = pdb_field_str2enum(pdb_field_str);
  }

  // next index to be looked up in PDB file (if list is supplied)
  std::vector<int>::const_iterator current_index = indices.begin();

  PDB *pdb = new PDB(pdb_filename);
  size_t const pdb_natoms = pdb->num_atoms();

  if (pos.size() != pdb_natoms) {

    bool const pos_allocated = (pos.size() > 0);

    size_t ipos = 0, ipdb = 0;
    for ( ; ipdb < pdb_natoms; ipdb++) {

      if (use_pdb_field) {
        // PDB field mode: skip atoms with wrong value in PDB field
        double atom_pdb_field_value = 0.0;

        switch (pdb_field_index) {
        case e_pdb_field::occ:
          atom_pdb_field_value = (pdb->atom(ipdb))->occupancy();
          break;
        case e_pdb_field::beta:
          atom_pdb_field_value = (pdb->atom(ipdb))->temperaturefactor();
          break;
        case e_pdb_field::x:
          atom_pdb_field_value = (pdb->atom(ipdb))->xcoor();
          break;
        case e_pdb_field::y:
          atom_pdb_field_value = (pdb->atom(ipdb))->ycoor();
          break;
        case e_pdb_field::z:
          atom_pdb_field_value = (pdb->atom(ipdb))->zcoor();
          break;
        default:
          break;
        }

        if ( (pdb_field_value) &&
             (atom_pdb_field_value != pdb_field_value) ) {
          continue;
        } else if (atom_pdb_field_value == 0.0) {
          continue;
        }

      } else {
        // Atom ID mode: use predefined atom IDs from the atom group
        if (((int) ipdb) != *current_index) {
          // Skip atoms not in the list
          continue;
        } else {
          current_index++;
        }
      }

      if (!pos_allocated) {
        pos.push_back(cvm::atom_pos(0.0, 0.0, 0.0));
      } else if (ipos >= pos.size()) {
        cvmodule->error("Error: the PDB file \""+
                   std::string(pdb_filename)+
                   "\" contains coordinates for "
                   "more atoms than needed.\n", COLVARS_BUG_ERROR);
      }

      pos[ipos] = cvm::atom_pos((pdb->atom(ipdb))->xcoor(),
                                (pdb->atom(ipdb))->ycoor(),
                                (pdb->atom(ipdb))->zcoor());
      ipos++;
      if (!use_pdb_field && current_index == indices.end())
        break;
    }

    if (ipos < pos.size() || (!use_pdb_field && current_index != indices.end())) {
      size_t n_requested = use_pdb_field ? pos.size() : indices.size();
      cvmodule->error("Error: number of matching records in the PDB file \""+
                 std::string(pdb_filename)+"\" ("+cvm::to_str(ipos)+
                 ") does not match the number of requested coordinates ("+
                 cvm::to_str(n_requested)+").\n", COLVARS_INPUT_ERROR);
      return COLVARS_ERROR;
    }
  } else {

    // when the PDB contains exactly the number of atoms of the array,
    // ignore the fields and just read coordinates
    for (size_t ia = 0; ia < pos.size(); ia++) {
      pos[ia] = cvm::atom_pos((pdb->atom(ia))->xcoor(),
                              (pdb->atom(ia))->ycoor(),
                              (pdb->atom(ia))->zcoor());
    }
  }

  delete pdb;
  return COLVARS_OK;
}

int colvarproxy_namd::load_atoms_pdb(char const *pdb_filename,
                                     cvm::atom_group& atoms,
                                     std::string const &pdb_field_str,
                                     double const pdb_field_value)
{
  if (pdb_field_str.size() == 0)
    cvmodule->error("Error: must define which PDB field to use "
               "in order to define atoms from a PDB file.\n", COLVARS_INPUT_ERROR);

  PDB *pdb = new PDB(pdb_filename);
  size_t const pdb_natoms = pdb->num_atoms();

  e_pdb_field pdb_field_index = pdb_field_str2enum(pdb_field_str);
  auto modify_atoms = atoms.get_atom_modifier();
  for (size_t ipdb = 0; ipdb < pdb_natoms; ipdb++) {

    double atom_pdb_field_value = 0.0;

    switch (pdb_field_index) {
    case e_pdb_field::occ:
      atom_pdb_field_value = (pdb->atom(ipdb))->occupancy();
      break;
    case e_pdb_field::beta:
      atom_pdb_field_value = (pdb->atom(ipdb))->temperaturefactor();
      break;
    case e_pdb_field::x:
      atom_pdb_field_value = (pdb->atom(ipdb))->xcoor();
      break;
    case e_pdb_field::y:
      atom_pdb_field_value = (pdb->atom(ipdb))->ycoor();
      break;
    case e_pdb_field::z:
      atom_pdb_field_value = (pdb->atom(ipdb))->zcoor();
      break;
    default:
      break;
    }

    if ( (pdb_field_value) &&
         (atom_pdb_field_value != pdb_field_value) ) {
      continue;
    } else if (atom_pdb_field_value == 0.0) {
      continue;
    }

    if (atoms.is_enabled(colvardeps::f_ag_scalable)) {
      modify_atoms.add_atom_id(ipdb);
    } else {
      modify_atoms.add_atom(cvm::atom_group::init_atom_from_proxy(this, ipdb+1));
    }
  }

  delete pdb;
  return (cvmodule->get_error() ? COLVARS_ERROR : COLVARS_OK);
}


std::ostream & colvarproxy_namd::output_stream(std::string const &output_name,
                                               std::string const description)
{
  if (cvm::debug()) {
    cvmodule->log("Using colvarproxy_namd::output_stream()\n");
  }

  if (!io_available()) {
    cvmodule->error("Error: trying to access an output file/channel "
               "from the wrong thread.\n", COLVARS_BUG_ERROR);
    return *output_stream_error_;
  }

  if (output_streams_.count(output_name) > 0) {
    return *(output_streams_[output_name]);
  }

  backup_file(output_name.c_str());

  output_streams_[output_name] = new ofstream_namd(output_name.c_str(), std::ios::binary);
  if (! output_streams_[output_name]->good()) {
    cvmodule->error("Error: cannot write to "+description+" \""+output_name+"\".\n",
               COLVARS_FILE_ERROR);
  }

  return *(output_streams_[output_name]);
}


int colvarproxy_namd::flush_output_stream(std::string const &output_name)
{
  if (!io_available()) {
    return COLVARS_OK;
  }

  if (output_streams_.count(output_name) > 0) {
    (reinterpret_cast<ofstream_namd *>(output_streams_[output_name]))->flush();
    return COLVARS_OK;
  }

  return cvmodule->error("Error: trying to flush an output file/channel "
                    "that wasn't open.\n", COLVARS_BUG_ERROR);
}


int colvarproxy_namd::flush_output_streams()
{
  if (!io_available()) {
    return COLVARS_OK;
  }

  for (std::map<std::string, std::ostream *>::iterator osi = output_streams_.begin();
       osi != output_streams_.end();
       osi++) {
    (reinterpret_cast<ofstream_namd *>(osi->second))->flush();
  }

  return COLVARS_OK;
}


int colvarproxy_namd::close_output_stream(std::string const &output_name)
{
  if (!io_available()) {
    return cvmodule->error("Error: trying to access an output file/channel "
                      "from the wrong thread.\n", COLVARS_BUG_ERROR);
  }

  if (output_streams_.count(output_name) > 0) {
    (reinterpret_cast<ofstream_namd *>(output_streams_[output_name]))->close();
    delete output_streams_[output_name];
    output_streams_.erase(output_name);
  }

  return COLVARS_OK;
}


int colvarproxy_namd::close_output_streams()
{
  if (! io_available()) {
    return COLVARS_OK;
  }

  for (std::map<std::string, std::ostream *>::iterator osi = output_streams_.begin();
       osi != output_streams_.end();
       osi++) {
    (reinterpret_cast<ofstream_namd *>(osi->second))->close();
  }
  output_streams_.clear();

  return COLVARS_OK;
}


int colvarproxy_namd::backup_file(char const *filename)
{
  if (std::string(filename).rfind(std::string(".colvars.state")) != std::string::npos) {
    NAMD_backup_file(filename, ".old");
  } else {
    NAMD_backup_file(filename, ".BAK");
  }
  return COLVARS_OK;
}


int colvarproxy_namd::check_scalable_group_coms()
{
  if (globalmaster)
    return COLVARS_OK;
  return COLVARS_NOT_IMPLEMENTED;
}


int colvarproxy_namd::init_atom_group(std::vector<int> const &atoms_ids)
{
  if (cvm::debug())
    cvmodule->log("Requesting from NAMD a group of size "+cvm::to_str(atoms_ids.size())+
        " for collective variables calculation.\n");

  cvmodule->cite_feature("Scalable center-of-mass computation (NAMD)");

  // Note: modifyRequestedGroups is supposed to be in sync with the colvarproxy arrays,
  // and to stay that way during a simulation

  // compare this new group to those already allocated inside GlobalMaster
  int ig;
  for (ig = 0; ig < globalmaster->modifyRequestedGroupsPublic().size(); ig++) {
    AtomIDList const &namd_group = globalmaster->modifyRequestedGroupsPublic()[ig];
    bool b_match = true;

    if (namd_group.size() != ((int) atoms_ids.size())) {
      b_match = false;
    } else {
      int ia;
      for (ia = 0; ia < namd_group.size(); ia++) {
        int const aid = atoms_ids[ia];
        if (namd_group[ia] != aid) {
          b_match = false;
          break;
        }
      }
    }

    if (b_match) {
      if (cvm::debug())
        cvmodule->log("Group was already added.\n");
      // this group already exists
      atom_groups_refcount[ig] += 1;
      return ig;
    }
  }

  // add this group (note: the argument of add_atom_group_slot() is redundant for NAMD, and provided only for consistency)
  size_t const index = add_atom_group_slot(atom_groups_ids.size());
  globalmaster->modifyRequestedGroupsPublic().resize(atom_groups_ids.size());
  // the following is done in calculate()
  // globalmaster->modifyGroupForces().resize(atom_groups_ids.size());
  AtomIDList &namd_group = globalmaster->modifyRequestedGroupsPublic()[index];
  namd_group.resize(atoms_ids.size());
  int const n_all_atoms = Node::Object()->molecule->numAtoms;
  for (size_t ia = 0; ia < atoms_ids.size(); ia++) {
    int const aid = atoms_ids[ia];
    if (cvm::debug())
      cvmodule->log("Adding atom "+cvm::to_str(aid+1)+
          " for collective variables calculation.\n");
    if ( (aid < 0) || (aid >= n_all_atoms) ) {
      cvmodule->error("Error: invalid atom number specified, "+
                 cvm::to_str(aid+1)+"\n", COLVARS_INPUT_ERROR);
      return -1;
    }
    namd_group[ia] = aid;
  }

  update_group_properties(index);

  if (cvm::debug()) {
    cvmodule->log("Group has index "+cvm::to_str(index)+"\n");
    cvmodule->log("modifyRequestedGroups length = "+cvm::to_str(globalmaster->modifyRequestedGroupsPublic().size())+
        ", modifyGroupForces length = "+cvm::to_str(globalmaster->modifyGroupForcesPublic().size())+"\n");
  }

  return index;
}


void colvarproxy_namd::clear_atom_group(int index)
{
  // do nothing, keep the NAMD arrays in sync with the colvarproxy ones
  colvarproxy::clear_atom_group(index);
}


int colvarproxy_namd::update_group_properties(int index)
{
  AtomIDList const &namd_group = globalmaster->modifyRequestedGroupsPublic()[index];
  if (cvm::debug()) {
    cvmodule->log("Re-calculating total mass and charge for scalable group no. "+cvm::to_str(index+1)+" ("+
             cvm::to_str(namd_group.size())+" atoms).\n");
  }

  cvm::real total_mass = 0.0;
  cvm::real total_charge = 0.0;
  for (int i = 0; i < namd_group.size(); i++) {
    total_mass += Node::Object()->molecule->atommass(namd_group[i]);
    total_charge += Node::Object()->molecule->atomcharge(namd_group[i]);
  }
  atom_groups_masses[index] = total_mass;
  atom_groups_charges[index] = total_charge;

  if (cvm::debug()) {
    cvmodule->log("total mass = "+cvm::to_str(total_mass)+
             ", total charge = "+cvm::to_str(total_charge)+"\n");
  }

  return COLVARS_OK;
}



int colvarproxy_namd::set_unit_system(std::string const &units_in, bool /*check_only*/)
{
  if (units_in != "real") {
    cvmodule->error("Error: Specified unit system \"" + units_in + "\" is unsupported in NAMD. Supported units are \"real\" (A, kcal/mol).\n");
    return COLVARS_ERROR;
  }
  return COLVARS_OK;
}


int colvarproxy_namd::check_volmaps_available()
{
  return COLVARS_OK;
}


int colvarproxy_namd::check_engine_volmaps_available()
{
  // Only GlobalMaster supports offloaded computation of volumetric maps
  if (globalmaster) return COLVARS_OK;
  return COLVARS_NOT_IMPLEMENTED;
}


int colvarproxy_namd::request_engine_volmap_by_id(int volmap_id)
{
  int const index = init_internal_volmap_by_id(volmap_id);

  if (index >= 0) {
    // Request the map from GlobalMaster
    // may have been already flagged for internal use without being requested
    if (globalmaster) {
      request_globalmaster_volmap(volmap_id);
    } else {
      cvmodule->error(
          "Offloading computation of volumetric maps to NAMD is currently not available.",
          COLVARS_INPUT_ERROR);
    }
    cvmodule->cite_feature("GridForces volumetric map implementation for NAMD");
  }

  return index;
}


int colvarproxy_namd::request_engine_volmap_by_name(std::string const &volmap_name)
{
  if (volmap_name.empty()) {
    return cvmodule->error("Error: no map name provided.", COLVARS_INPUT_ERROR);
  }

  int index = init_internal_volmap_by_name(volmap_name);

  if (index >= 0) {
    if (globalmaster) {
      request_globalmaster_volmap(volmaps_ids[index]);
    } else {
      cvmodule->error(
          "Offloading computation of volumetric maps to NAMD is currently not available.",
          COLVARS_INPUT_ERROR);
    }
    cvmodule->cite_feature("GridForces volumetric map implementation for NAMD");
  }

  return index;
}


void colvarproxy_namd::request_globalmaster_volmap(int volmap_id)
{
  for (auto goi_i = globalmaster->getGridObjIndexBeginPublic();
       goi_i != globalmaster->getGridObjIndexEndPublic(); goi_i++) {
    if (*goi_i == volmap_id) {
      // Map was already added to GlobalMaster
      return;
    }
  }

  // Check that the scale factor is correctly set to zero (ComputeGlobal relies on that)x
  Molecule *mol = Node::Object()->molecule;
  Vector const gfScale = mol->get_gridfrc_grid(volmap_id)->get_scale();
  if ((gfScale.x != 0.0) || (gfScale.y != 0.0) || (gfScale.z != 0.0)) {
    cvmodule->error("Error: GridForce map with numeric ID "+cvm::to_str(volmap_id)+
                    " has non-zero scale factors.\n", COLVARS_INPUT_ERROR);
  }

  globalmaster->modifyRequestedGridObjectsPublic().add(volmap_id);
}


int colvarproxy_namd::init_internal_volmap_by_id(int volmap_id)
{
  Molecule *mol = Node::Object()->molecule;
  int index = -1;
  if ((volmap_id < 0) || (volmap_id >= mol->numGridforceGrids)) {
    cvmodule->error("Error: invalid numeric ID ("+cvm::to_str(volmap_id)+") for MGridForces map.\n",
                    COLVARS_INPUT_ERROR);
    return -1;
  } else {
    for (size_t i = 0; i < volmaps_ids.size(); i++) {
      if (volmaps_ids[i] == volmap_id) {
        // this map has already been requested
        volmaps_refcount[i] += 1;
        index = i;
        break;
      }
    }
  }

  if (index < 0) {
    index = add_volmap_slot(volmap_id);
    internal_gridforce_grids_.push_back(nullptr); // Not loading this map internally in Colvars
    cvmodule->cite_feature("GridForces volumetric map implementation for NAMD");
  }

  return index;
}


int colvarproxy_namd::init_internal_volmap_by_name(std::string const &volmap_name)
{
  if (volmap_name.empty()) {
    return cvmodule->error("Error: no grid object name provided.", COLVARS_INPUT_ERROR);
  }

  int volmap_id = simparams->mgridforcelist.index_for_key(volmap_name.c_str());
  int index = -1;
  if (volmap_id < 0) {
    cvmodule->error("Error: cannot find a MGridForces map with the name \""+volmap_name+"\".\n",
                    COLVARS_INPUT_ERROR);
  } else {
    index = init_internal_volmap_by_id(volmap_id);
  }

  return index;
}


int colvarproxy_namd::load_internal_volmap_from_file(std::string const &filename)
{
  // Maps loaded internally in Colvars have their filename recorded
  for (size_t i = 0; i < volmaps_ids.size(); i++) {
    if (volmaps_filenames[i] == filename) {
      // this map has already been loaded
      volmaps_refcount[i] += 1;
      return i;
    }
  }

  auto *grid = new GridforceFullMainGrid(-1);

  // Parameter set suitable for current Colvars use cases (single mapTotal CVs and Multi-Map)
  MGridforceParams mgridParams;
  mgridParams.gridforceCheckSize = FALSE;
  mgridParams.gridforceCont[0] = mgridParams.gridforceCont[1] = mgridParams.gridforceCont[2] = TRUE;

  grid->initialize(const_cast<char *>(filename.c_str()), simparams, &mgridParams, -1);

  int index = add_volmap_slot(-1);
  volmaps_filenames[index] = filename;
  internal_gridforce_grids_.push_back(std::unique_ptr<GridforceFullMainGrid>(grid));

  return index;
}


int colvarproxy_namd::clear_volmap(int index)
{
  int error_code = colvarproxy::clear_volmap(index);
  if (volmaps_refcount[index] == 0) {
    int const volmap_id = volmaps_ids[index];
    if (volmap_id >= 0 && globalmaster) {
      // Remove map from GlobalMaster
      int const id_index_in_gm = globalmaster->modifyRequestedGridObjectsPublic().find(volmap_id);
      if (id_index_in_gm >= 0) {
        globalmaster->modifyRequestedGridObjectsPublic().del(id_index_in_gm, 1);
      }
    } else {
      // Delete internal map
      internal_gridforce_grids_[index].reset(nullptr);
    }
  }

  return error_code;
}


template<class T, int flags>
void colvarproxy_namd::GridForceGridLoop(T const *g,
                                         cvm::atom_group* ag,
                                         cvm::real *value,
                                         cvm::real *atom_field)
{
  float V = 0.0f;
  Vector dV(0.0);
  for (size_t i = 0; i < ag->size(); ++i) {
    if (g->compute_VdV(Position(ag->pos_x(i), ag->pos_y(i), ag->pos_z(i)), V, dV)) {
      // out-of-bounds atom
      V = 0.0f;
      dV = 0.0;
    } else {
      if (flags & volmap_flag_use_atom_field) {
        *value += V * atom_field[i];
        if (flags & volmap_flag_gradients) {
          const cvm::rvector grad = atom_field[i] * cvm::rvector(dV.x, dV.y, dV.z);
          ag->grad_x(i) += grad.x;
          ag->grad_y(i) += grad.y;
          ag->grad_z(i) += grad.z;
        }
      } else {
        *value += V;
        if (flags & volmap_flag_gradients) {
          ag->grad_x(i) += dV.x;
          ag->grad_y(i) += dV.y;
          ag->grad_z(i) += dV.z;
        }
      }
    }
  }
}


template<class T>
void colvarproxy_namd::getGridForceGridValue(int flags,
                                             T const *g,
                                             cvm::atom_group* ag,
                                             cvm::real *value,
                                             cvm::real *atom_field)
{
  if (flags & volmap_flag_use_atom_field) {
    int const new_flags = volmap_flag_use_atom_field | volmap_flag_gradients;
    GridForceGridLoop<T, new_flags>(g, ag, value, atom_field);
  } else {
    int const new_flags = volmap_flag_gradients;
    GridForceGridLoop<T, new_flags>(g, ag, value, atom_field);
  }
}

int colvarproxy_namd::compute_volmap(int flags,
                                     int index,
                                     cvm::atom_group* ag,
                                     cvm::real *value,
                                     cvm::real *atom_field)
{
  Molecule *mol = Node::Object()->molecule;
  // Pointer to NAMD_managed object if volmap_id >= 0, internal object otherwise
  GridforceGrid *grid = volmaps_ids[index] >= 0 ?
    mol->get_gridfrc_grid(volmaps_ids[index]) :
    internal_gridforce_grids_[index].get();
  // Inheritance is not possible with GridForceGrid's design
  if (grid->get_grid_type() == GridforceGrid::GridforceGridTypeFull) {
    GridforceFullMainGrid *g = dynamic_cast<GridforceFullMainGrid *>(grid);
    getGridForceGridValue<GridforceFullMainGrid>(flags, g, ag,
                                                 value, atom_field);
  } else if (grid->get_grid_type() == GridforceGrid::GridforceGridTypeLite) {
    GridforceLiteGrid *g = dynamic_cast<GridforceLiteGrid *>(grid);
    getGridForceGridValue<GridforceLiteGrid>(flags, g, ag,
                                             value, atom_field);
  }
  return COLVARS_OK;
}

#if CMK_SMP && USE_CKLOOP // SMP only

int colvarproxy_namd::smp_loop(int n_items, std::function<int (int)> const &worker)
{
  auto cmkWorker = [&](int start, int end, void * /* result */) {
#if CMK_TRACE_ENABLED
    double before = CmiWallTimer();
#endif
    for (int i = start; i <= end; i++) {
      worker(i);
    }
#if CMK_TRACE_ENABLED
    traceUserBracketEvent(GLOBAL_MASTER_CKLOOP_CALC_ITEM, before, CmiWallTimer());
#endif
  };
  const int numChunks = smp_num_threads() > n_items ?
                        n_items :
                        smp_num_threads();
  cvmodule->increase_depth();
  CkLoop_Parallelize(numChunks, 0, n_items - 1, cmkWorker, nullptr, CKLOOP_NONE, nullptr);
  cvmodule->decrease_depth();
  // CkLoop does not support bitwise-OR reduction, so we just return the global error flag
  return cvmodule->get_error();
}


void calc_cv_biases_smp(int first, int last, void *result, int paramNum, void *param)
{
  colvarproxy_namd *proxy = (colvarproxy_namd *) param;
  colvarmodule *cvmodule = proxy->cvmodule;
#if CMK_TRACE_ENABLED
  double before = CmiWallTimer();
#endif
  cvmodule->increase_depth();
  for (int i = first; i <= last; i++) {
    colvarbias *b = (*(cvmodule->biases_active()))[i];
    if (cvm::debug()) {
      cvmodule->log("["+cvm::to_str(proxy->smp_thread_id())+"/"+cvm::to_str(proxy->smp_num_threads())+
               "]: calc_cv_biases_smp(), first = "+cvm::to_str(first)+
               ", last = "+cvm::to_str(last)+", bias = "+
               b->name+"\n");
    }
    b->update();
  }
  cvmodule->decrease_depth();
#if CMK_TRACE_ENABLED
  traceUserBracketEvent(GLOBAL_MASTER_CKLOOP_CALC_BIASES,before,CmiWallTimer());
#endif
}


int colvarproxy_namd::smp_biases_loop()
{
  const int numChunks = smp_num_threads() > cvmodule->variables_active_smp()->size() ?
                        cvmodule->variables_active_smp()->size() :
                        smp_num_threads();
  CkLoop_Parallelize(calc_cv_biases_smp, 1, this,
                     numChunks, 0, cvmodule->biases_active()->size()-1);
  return cvmodule->get_error();
}


void calc_cv_scripted_forces(int paramNum, void *param)
{
  colvarproxy_namd *proxy = (colvarproxy_namd *) param;
  colvarmodule *cvmodule = proxy->cvmodule;
#if CMK_TRACE_ENABLED
  double before = CmiWallTimer();
#endif
  if (cvm::debug()) {
    cvmodule->log("["+cvm::to_str(proxy->smp_thread_id())+"/"+cvm::to_str(proxy->smp_num_threads())+
             "]: calc_cv_scripted_forces()\n");
  }
  cvmodule->calc_scripted_forces();
#if CMK_TRACE_ENABLED
  traceUserBracketEvent(GLOBAL_MASTER_CKLOOP_CALC_SCRIPTED_BIASES,before,CmiWallTimer());
#endif
}


int colvarproxy_namd::smp_biases_script_loop()
{
  CkLoop_Parallelize(calc_cv_biases_smp, 1, this,
                     cvmodule->biases_active()->size(), 0, cvmodule->biases_active()->size()-1,
                     1, NULL, CKLOOP_NONE,
                     calc_cv_scripted_forces, 1, this);
  return cvmodule->get_error();
}

#endif  // #if CMK_SMP && USE_CKLOOP


int colvarproxy_namd::check_replicas_enabled() {
#if CMK_HAS_PARTITION
  return COLVARS_OK;
#else
  return COLVARS_NOT_IMPLEMENTED;
#endif
}


int colvarproxy_namd::replica_index() {
  return CmiMyPartition();
}


int colvarproxy_namd::num_replicas() {
  return CmiNumPartitions();
}


void colvarproxy_namd::replica_comm_barrier() {
  replica_barrier();
}


int colvarproxy_namd::replica_comm_recv(char* msg_data, int buf_len,
                                        int src_rep) {
  DataMessage *recvMsg = NULL;
  replica_recv(&recvMsg, src_rep, CkMyPe());
  CmiAssert(recvMsg != NULL);
  int retval = recvMsg->size;
  if (buf_len >= retval) {
    memcpy(msg_data,recvMsg->data,retval);
  } else {
    retval = 0;
  }
  CmiFree(recvMsg);
  return retval;
}


int colvarproxy_namd::replica_comm_send(char* msg_data, int msg_len,
                                        int dest_rep) {
  replica_send(msg_data, msg_len, dest_rep, CkMyPe());
  return msg_len;
}


/// Request alchemical energy computation every freq steps
int colvarproxy_namd::request_alch_energy_freq(int const freq) {
  if (!simparams->alchOn) {
    cvmodule->error("alchOn must be enabled for lambda-dynamics.\n");
    return COLVARS_INPUT_ERROR;
  }
  if (!simparams->alchThermIntOn) {
    cvmodule->error("alchType must be set to TI for lambda-dynamics.\n");
    return COLVARS_INPUT_ERROR;
  }
  if (CkNumNodes() > 1) {
    // Only this process's SimParameters see the flag below and the lambda
    // set by send_alch_lambda(): other processes would miss both.
    // CkNumNodes() counts the processes of this replica only, so
    // multiple-replica runs with one process per replica are allowed.
    cvmodule->error("Lambda-dynamics needs each simulation (each replica, in "
                    "multiple-replica runs) to run in a single process.\n");
    return COLVARS_NOT_IMPLEMENTED;
  }
  if (freq % simparams->computeEnergies) {
    // dU/dlambda is needed on steps without energy evaluation:
    // have the Sequencer request it on those steps
    if (!simparams->alchComputeTIDerivative) {
      iout << iINFO << "LAMBDA-DYNAMICS NEEDS dU/dLAMBDA EVERY " << freq
           << " STEPS, MORE OFTEN THAN computeEnergies (" << simparams->computeEnergies
           << "): ON STEPS WITHOUT ENERGY EVALUATION, ONLY THE TI DERIVATIVE IS COMPUTED"
           << " IN GPU-RESIDENT CUDA RUNS, ALL ENERGIES OTHERWISE\n" << endi;
    }
    simparams->alchComputeTIDerivative = TRUE;
  }
  return COLVARS_OK;
}


/// Get value of alchemical lambda parameter from NAMD
int colvarproxy_namd::get_alch_lambda(cvm::real *lambda)
{
  *lambda = simparams->getCurrentLambda(NAMD_step);
  return COLVARS_OK;
}


/// Set value of alchemical lambda parameter in back-end
int colvarproxy_namd::send_alch_lambda(void) {
  if (CkNumNodes() > 1) {
    // alchLambda would be changed only in this process's SimParameters
    // (CkNumNodes() counts the processes of this replica only)
    cvmodule->error("Setting lambda from Colvars needs each simulation (each replica, in "
                    "multiple-replica runs) to run in a single process.\n");
    return COLVARS_NOT_IMPLEMENTED;
  } else if (simparams->alchLambdaFreq > 0) {
    cvmodule->error("Cannot set lambda from Colvars because alchLambdaFreq is enabled. "
                "Either remove biasing forces and extended Lagrangian dynamics on the alchemical coordinate, "
                "or disable alchLambdaFreq.\n");
    return COLVARS_INPUT_ERROR;
  } else {
    simparams->alchLambda = cached_alch_lambda;
  }
  return COLVARS_OK;
}


/// Get energy derivative with respect to lambda
int colvarproxy_namd::get_dE_dlambda(cvm::real* dE_dlambda) {
  // Force data at step zero is garbage in NAMD3, zero in NAMD2
  if (cvmodule->step_relative() > 0) {
    *dE_dlambda = controller->getTIderivative();
  } else {
    *dE_dlambda = 0.0;
  }
  return COLVARS_OK;
}


int colvarproxy_namd::alch_lambda_type_index(int engine_id) const
{
  if (engine_id >= namd_param_alch_lambda_type_first &&
      engine_id <= namd_param_alch_lambda_type_last) {
    return engine_id - namd_param_alch_lambda_type_first;
  }
  return -1;
}


#if defined(NAMD_SUPPORT_ALCH_LAMBDA_TYPES)
namespace {
/// Name of the Colvars parameter for the lambda type t, e.g. alchLambdaElec
std::string alch_lambda_type_param_name(int t)
{
  std::string type_name(SimParameters::alchLambdaTypeName(t));
  type_name[0] = ::toupper(type_name[0]);
  return "alchLambda" + type_name;
}
}
#endif


std::vector<std::string> colvarproxy_namd::get_available_external_params() const
{
  std::vector<std::string> names = colvarproxy::get_available_external_params();
#if defined(NAMD_SUPPORT_ALCH_LAMBDA_TYPES)
  for (int t = 0; t < SimParameters::ALCH_LAMBDA_NUM_TYPES &&
         t + namd_param_alch_lambda_type_first <= namd_param_alch_lambda_type_last; t++) {
    names.push_back(alch_lambda_type_param_name(t));
  }
#endif
#if defined(NAMD_SUPPORT_TABF)
  names.push_back("temperatureScaling");
#endif
  return names;
}


int colvarproxy_namd::request_engine_external_param(std::string const &name,
                                                    std::string *canonical_name, int *engine_id,
                                                    bool query_only)
{
  // Raise an error only if not just querying
  auto const fail = [&](std::string const &message, int code) {
    return query_only ? code : cvmodule->error(message, code);
  };

  std::string const prefix("alchLambda");
  if (name.size() > prefix.size() && name.compare(0, prefix.size(), prefix) == 0) {
    // Lambda of a specific type, e.g. alchLambdaElec -> "elec"
    std::string type = name.substr(prefix.size());
    std::transform(type.begin(), type.end(), type.begin(), ::tolower);
#if defined(NAMD_SUPPORT_ALCH_LAMBDA_TYPES)
    int const t = SimParameters::alchLambdaTypeFromName(type.c_str());
    if (t < 0 || t + namd_param_alch_lambda_type_first > namd_param_alch_lambda_type_last) {
      return fail("Error: unknown parameter \"" + name + "\".\n", COLVARS_INPUT_ERROR);
    }
    if (simparams->alchLambdaFreq > 0) {
      return fail("Error: " + name + " cannot be used with alchLambdaFreq.\n",
                  COLVARS_INPUT_ERROR);
    }
    if (t == SimParameters::ALCH_LAMBDA_VDW && simparams->alchWCAOn) {
      return fail("Error: " + name + " is not supported with alchWCA.\n", COLVARS_INPUT_ERROR);
    }
    *canonical_name = alch_lambda_type_param_name(t);
    *engine_id = t + namd_param_alch_lambda_type_first;
    return COLVARS_OK;
#else
    return fail("Error: the parameter \"" + name + "\" requires a NAMD build "
                "supporting independently driven alchemical lambdas.\n",
                COLVARS_NOT_IMPLEMENTED);
#endif
  }
  if (name == "temperatureScaling") {
#if defined(NAMD_SUPPORT_TABF)
    *canonical_name = name;
    *engine_id = namd_param_temperature_scaling;
    return COLVARS_OK;
#else
    return fail("Error: the parameter \"" + name + "\" requires a NAMD build "
                "supporting temperature scaling.\n", COLVARS_NOT_IMPLEMENTED);
#endif
  }
  return colvarproxy::request_engine_external_param(name, canonical_name, engine_id, query_only);
}


int colvarproxy_namd::get_external_param_value(int index, cvm::real *value)
{
#if defined(NAMD_SUPPORT_ALCH_LAMBDA_TYPES)
  int const t = alch_lambda_type_index(external_params_ids[index]);
  if (t >= 0) {
    // Scaling factor of partition 1 (appearing atoms): the driven value if any,
    // otherwise its value along the schedule of the main lambda
    BigReal const l = simparams->getCurrentLambda(NAMD_step);
    switch (t) {
      case SimParameters::ALCH_LAMBDA_ELEC: *value = simparams->getElecLambdaUp(l); break;
      case SimParameters::ALCH_LAMBDA_VDW:  *value = simparams->getVdwLambdaUp(l); break;
      case SimParameters::ALCH_LAMBDA_BOND: *value = simparams->getBondLambdaUp(l); break;
    }
    return COLVARS_OK;
  }
#endif
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    *value = simparams->tabfAlpha;
    return COLVARS_OK;
  }
#endif
  return colvarproxy::get_external_param_value(index, value);
}


int colvarproxy_namd::get_external_param_boundaries(int index, cvm::real *lower,
                                                    cvm::real *upper)
{
  if (alch_lambda_type_index(external_params_ids[index]) >= 0) {
    *lower = 0.0;
    *upper = 1.0;
    return COLVARS_OK;
  }
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    *lower = simparams->tabfAlphaMin;
    *upper = simparams->tabfAlphaMax;
    return COLVARS_OK;
  }
#endif
  return colvarproxy::get_external_param_boundaries(index, lower, upper);
}


bool colvarproxy_namd::external_param_clamped(int index) const
{
#if defined(NAMD_SUPPORT_TABF)
  // NAMD clamps the temperature scaling factor to [tabfAlphaMin, tabfAlphaMax]
  if (external_params_ids[index] == namd_param_temperature_scaling) return true;
#endif
  return colvarproxy::external_param_clamped(index);
}


int colvarproxy_namd::request_driven_external_param(int index, int freq)
{
  int const id = external_params_ids[index];
  std::string const &name = external_params_names[index];
  int const t = alch_lambda_type_index(id);
  if (t >= 0 || id == external_param_alch_lambda) {
    if (t >= 0 && driven_external_params_.count(id)) {
      return cvmodule->error("Error: " + name + " is used by more than one colvar.\n",
                             COLVARS_INPUT_ERROR);
    }
    driven_external_params_.insert(id);
    // The main lambda has no meaning once other lambdas are driven independently
    bool any_typed = false;
    for (int driven_id : driven_external_params_) {
      if (alch_lambda_type_index(driven_id) >= 0) any_typed = true;
    }
    if (any_typed && driven_external_params_.count(external_param_alch_lambda)) {
      return cvmodule->error("Error: alchLambda and lambdas of a specific type (e.g. "
                             "alchLambdaElec) cannot be used together.\n", COLVARS_INPUT_ERROR);
    }
  }
#if defined(NAMD_SUPPORT_ALCH_LAMBDA_TYPES)
  if (t >= 0) {
    int error_code = request_alch_energy_freq(freq);
    if (error_code != COLVARS_OK) return error_code;
    // Drive this lambda from now on, starting from its current scaling factor,
    // so that dE/dlambda refers to it from the first step
    cvm::real lambda = 0.0;
    error_code = get_external_param_value(index, &lambda);
    if (error_code != COLVARS_OK) return error_code;
    simparams->alchLambdaDriven[t] = lambda;
    simparams->alchLambdaDrivenOn[t] = TRUE;
    cvmodule->log("Driving alchemical lambda \"" + name +
                  "\" independently of alchLambda, starting from " + cvm::to_str(lambda) + "\n");
    return COLVARS_OK;
  }
#endif
#if defined(NAMD_SUPPORT_TABF)
  if (id == namd_param_temperature_scaling) {
    if (freq != 1) {
      return cvmodule->error("Error: temperatureScaling currently requires timeStepFactor 1.\n",
                             COLVARS_INPUT_ERROR);
    }
    if (!simparams->tabfOn) {
      return cvmodule->error("Error: driving temperatureScaling requires \"temperatureScaling on\" "
                             "in the NAMD configuration.\n",
                             COLVARS_INPUT_ERROR);
    }
    if (simparams->nonbondedFrequency != 1) {
      return cvmodule->error("Error: driving temperatureScaling requires nonbondedFrequency 1.\n",
                             COLVARS_INPUT_ERROR);
    }
    // NAMD uses zero when the full-electrostatics schedule is inactive.
    // An active schedule must run every step.
    if (simparams->fullElectFrequency != 0 && simparams->fullElectFrequency != 1) {
      return cvmodule->error("Error: driving temperatureScaling requires fullElectFrequency 1 "
                             "when the full-electrostatics schedule is active.\n",
                             COLVARS_INPUT_ERROR);
    }
    if (simparams->globalMasterFrequency != 1) {
      return cvmodule->error("Error: driving temperatureScaling requires "
                             "globalMasterFrequency 1.\n", COLVARS_INPUT_ERROR);
    }
    driven_external_params_.insert(id);
    return COLVARS_OK;
  }
#endif
  return colvarproxy::request_driven_external_param(index, freq);
}


int colvarproxy_namd::send_external_param_value(int index, cvm::real value)
{
#if defined(NAMD_SUPPORT_ALCH_LAMBDA_TYPES)
  int const t = alch_lambda_type_index(external_params_ids[index]);
  if (t >= 0) {
    if (value < 0.0 || value > 1.0) {
      return cvmodule->error("Error: " + external_params_names[index] +
                             " is out of range [0, 1]: " + cvm::to_str(value) +
                             ". Use reflecting boundaries or walls on the extended coordinate.\n",
                             COLVARS_INPUT_ERROR);
    }
    simparams->alchLambdaDrivenOn[t] = TRUE;
    simparams->alchLambdaDriven[t] = value;
    return COLVARS_OK;
  }
#endif
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    // Values outside the range are clamped (also done by NAMD at each step)
    if (value < simparams->tabfAlphaMin) value = simparams->tabfAlphaMin;
    if (value > simparams->tabfAlphaMax) value = simparams->tabfAlphaMax;
    simparams->tabfAlpha = value;
    return COLVARS_OK;
  }
#endif
  return colvarproxy::send_external_param_value(index, value);
}


int colvarproxy_namd::get_external_param_dE(int index, cvm::real *dE_dparam)
{
#if defined(NAMD_SUPPORT_ALCH_LAMBDA_TYPES)
  int const t = alch_lambda_type_index(external_params_ids[index]);
  if (t >= 0) {
    // Force data at step zero is garbage in NAMD3, zero in NAMD2
    if (cvmodule->step_relative() > 0) {
      *dE_dparam = controller->getTIderivative(t);
    } else {
      *dE_dparam = 0.0;
    }
    return COLVARS_OK;
  }
#endif
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    // dE/dalpha = -U/alpha^2; force data at step zero is not available
    if (cvmodule->step_relative() > 0) {
      *dE_dparam = controller->tabfDEdAlpha;
    } else {
      *dE_dparam = 0.0;
    }
    return COLVARS_OK;
  }
#endif
  return colvarproxy::get_external_param_dE(index, dE_dparam);
}
