// clang-format off
// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#include "colvarproxy_lammps.h"
#include "colvarproxy_lammps_version.h"

#include "domain.h"
#include "error.h"
#include "force.h"
#include "random_park.h"
#include "update.h"

#include "colvar.h"
#include "colvarbias.h"
#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarscript.h"
#include "colvartypes.h"

#define HASH_FAIL  -1

/* ---------------------------------------------------------------------- */

colvarproxy_lammps::colvarproxy_lammps(LAMMPS_NS::LAMMPS *lmp)  : _lmp(lmp), _random(nullptr)
{
  engine_name_ = "LAMMPS";

  first_timestep = true;
  previous_step = -1;
  do_exit = false;

  bias_energy = 0.0;

  engine_ready_ = false;
}

/* ---------------------------------------------------------------------- */

void colvarproxy_lammps::init()
{
  version_int = get_version_from_string(COLVARPROXY_VERSION);

  // create the colvarmodule instance
  cvmodule = new colvarmodule(this);

  // Create instance of scripting interface
  script = new colvarscript(this, cvmodule);

  cvmodule->log("Using LAMMPS interface, version " + cvm::to_str(COLVARPROXY_VERSION) + ".\n");

  cvmodule->cite_feature("LAMMPS engine");
  cvmodule->cite_feature("Colvars-LAMMPS interface");

  angstrom_value_ = _lmp->force->angstrom;
  boltzmann_ = _lmp->force->boltz;
  set_integration_timestep(_lmp->update->dt * _lmp->force->femtosecond);

  if (_lmp->update->ntimestep != 0) {
    cvmodule->set_initial_step(static_cast<cvm::step_number>(_lmp->update->ntimestep));
  }
}

/* ---------------------------------------------------------------------- */

colvarproxy_lammps::~colvarproxy_lammps()
{
  if (_random) delete _random;
}

/* ---------------------------------------------------------------------- */

void colvarproxy_lammps::set_random_seed(int seed)
{
  if (_random) delete _random;

  _random = new LAMMPS_NS::RanPark(_lmp, seed);
}

cvm::real colvarproxy_lammps::rand_gaussian()
{
  return _random->gaussian();
}

/* ----------------------------------------------------------------------
   re-initialize data where needed
------------------------------------------------------------------------- */

int colvarproxy_lammps::setup()
{
  int error_code = colvarproxy::setup();
  set_integration_timestep(_lmp->update->dt * _lmp->force->femtosecond);
  error_code |= cvmodule->update_engine_parameters();
  error_code |= cvmodule->setup_input();
  error_code |= cvmodule->setup_output();
  return error_code;
}

/* ----------------------------------------------------------------------
   trigger colvars computation
------------------------------------------------------------------------- */

double colvarproxy_lammps::compute(bool trial)
{
  if (cvmodule->debug()) {
    cvmodule->log(std::string(cvm::line_marker) +
        "colvarproxy_lammps step no. " +
        cvm::to_str(_lmp->update->ntimestep) + " [first - last = " +
        cvm::to_str(_lmp->update->beginstep) + " - " +
        cvm::to_str(_lmp->update->endstep) + "]\n");
  }

  cvmodule->set_trial_evaluation(trial);

  if (trial) {
    // Monte Carlo moves come before the actual step of the same number: keep the
    // number of the last step, so that the actual one is recognized as new
  } else if (first_timestep) {
    first_timestep = false;
  } else {
    // Use the time step number from LAMMPS Update object
    if (_lmp->update->ntimestep - previous_step == 1) {
      cvmodule->it++;
      b_simulation_continuing = false;
    } else {
      // Cases covered by this condition:
      // - run 0
      // - beginning of a new run statement
      // The internal counter is not incremented, and the objects are made
      // aware of this via the following flag
      b_simulation_continuing = true;
    }

  }
  if (!trial) previous_step = _lmp->update->ntimestep;

  boundaries_.set_boundaries(_lmp->domain->xperiodic,
                             _lmp->domain->yperiodic,
                             _lmp->domain->zperiodic,
                             cvm::rvector{_lmp->domain->xprd, 0.0, 0.0},
                             cvm::rvector{_lmp->domain->xy, _lmp->domain->yprd, 0.0},
                             cvm::rvector{_lmp->domain->xz, _lmp->domain->yz, _lmp->domain->zprd});

  if (cvmodule->debug()) {
    cvmodule->log(std::string(cvm::line_marker) +
             "colvarproxy_lammps, step no. " + cvm::to_str(cvmodule->it) + "\n" +
             "Updating internal data.\n");
  }

  // zero the forces on the atoms, so that they can be accumulated by the colvars
  for (size_t i = 0; i < atoms_new_colvar_forces.size(); i++)
    atoms_new_colvar_forces[i].reset();

  bias_energy = 0.0;

  if (cvmodule->debug()) {
    cvmodule->log("atoms_ids = " + cvm::to_str(atoms_ids) + "\n");
    cvmodule->log("atoms_refcount = " + cvm::to_str(atoms_refcount) + "\n");
    cvmodule->log("atoms_positions = " + cvm::to_str(atoms_positions) + "\n");
    cvmodule->log("atoms_new_colvar_forces = " + cvm::to_str(atoms_new_colvar_forces) + "\n");
  }

  // Call the collective variable module
  if (cvmodule->calc() != COLVARS_OK)
    cvmodule->error("Error in the collective variables module.\n", COLVARS_ERROR);

  cvmodule->set_trial_evaluation(false);

  if (cvmodule->debug()) {
    cvmodule->log("atoms_ids = " + cvm::to_str(atoms_ids) + "\n");
    cvmodule->log("atoms_refcount = " + cvm::to_str(atoms_refcount) + "\n");
    cvmodule->log("atoms_positions = " + cvm::to_str(atoms_positions) + "\n");
    cvmodule->log("atoms_new_colvar_forces = " + cvm::to_str(atoms_new_colvar_forces) + "\n");
  }

  return bias_energy;
}

/* ----------------------------------------------------------------------
   can the biasing energy be used to accept Monte Carlo moves?
------------------------------------------------------------------------- */

int colvarproxy_lammps::check_trial_energy()
{
  std::string const suffix = " cannot be used with Monte Carlo moves that include the energy of "
    "Colvars (\"fix_modify energy yes\")";

  bool multiple_ts = false;
  for (colvar const *cv : *(cvmodule->variables())) {
    multiple_ts = multiple_ts || (cv->get_time_step_factor() > 1);
  }
  for (colvarbias const *bias : cvmodule->biases) {
    multiple_ts = multiple_ts || (bias->get_time_step_factor() > 1);
  }
  if (multiple_ts) {
    return cvmodule->error("Error: timeStepFactor > 1" + suffix +
                           ", because energies would be missing on some steps.\n", COLVARS_INPUT_ERROR);
  }

  for (colvarbias *bias : cvmodule->biases) {
    if (bias->bias_type != "abf" || bias->num_variables() < 2 ||
        !bias->is_enabled(colvardeps::f_cvb_apply_force)) {
      continue;
    }
    for (size_t i = 0; i < bias->num_variables(); i++) {
      // ABF on two or more variables does not report its energy, but moves can still be accepted
      // correctly if all variables are extended (eABF). Acceptance depends only on the difference
      // between two energies computed in the same step, with the same extended coordinates, which trials do not change:
      // - the bias is a function of the extended coordinates only, so its unknown energy is the same
      //   before and after the move, and cancels out;
      // - the move changes only the energy of the springs that couple the variables to the extended
      //   coordinates, which is reported.
      // Without extended coordinates, or when bypassing them, the bias is a function of the atomic
      // coordinates: its energy changes in the move, and that change would be missing.
      // Note that the total energy reported for eABF still lacks the energy of the bias.
      if (!bias->variables(i)->is_enabled(colvardeps::f_cv_extended_Lagrangian) ||
          bias->is_enabled(colvardeps::f_cvb_bypass_ext_lagrangian)) {
        return cvmodule->error("Error: ABF on two or more variables" + suffix +
                               ", because its energy is not well defined. Use extended-Lagrangian "
                               "variables (eABF) instead.\n", COLVARS_INPUT_ERROR);
      }
    }
  }
  return COLVARS_OK;
}

/* ---------------------------------------------------------------------- */

void colvarproxy_lammps::log(std::string const &message)
{
  LAMMPS_NS::utils::logmesg(_lmp, message);
}

/* ---------------------------------------------------------------------- */

void colvarproxy_lammps::error(std::string const &message)
{
  log(message);
  _lmp->error->one(FLERR, "Fatal error in the collective variables module");
}

/* ---------------------------------------------------------------------- */

char const *colvarproxy_lammps::script_obj_to_str(unsigned char *obj)
{
  // For now we assume that all objects passed by FixColvars are strings
  return reinterpret_cast<char *>(obj);
}

/* ---------------------------------------------------------------------- */

std::vector<std::string> colvarproxy_lammps::script_obj_to_str_vector(unsigned char *obj)
{
  if (cvmodule->debug()) {
    cvmodule->log("Called colvarproxy_lammps::script_obj_to_str_vector().\n");
  }
  std::string const input(reinterpret_cast<char *>(obj));
  return LAMMPS_NS::utils::split_words(input); // :-)))
}

/* ---------------------------------------------------------------------- */

int colvarproxy_lammps::set_unit_system(std::string const &units_in, bool /*check_only*/)
{
  std::string lmp_units = _lmp->update->unit_style;
  if (units_in != lmp_units) {
    cvmodule->error("Error: Specified unit system for Colvars \"" + units_in  +
               "\" is incompatible with LAMMPS internal units (" + lmp_units + ").\n");
    return COLVARS_ERROR;
  }
  return COLVARS_OK;
}



int colvarproxy_lammps::check_atom_id(int atom_number)
{
  int const aid = atom_number;

  if (cvmodule->debug())
    log("Adding atom " + cvm::to_str(atom_number) + " for collective variables calculation.\n");

  // TODO add upper boundary check?
  if ((aid < 0)) {
    cvmodule->error("Error: invalid atom number specified, "  +
               cvm::to_str(atom_number) + "\n", COLVARS_INPUT_ERROR);
    return COLVARS_INPUT_ERROR;
  }

  return aid;
}

/* ---------------------------------------------------------------------- */

int colvarproxy_lammps::init_atom(int atom_number)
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
  atoms_types.push_back(0);
  // Atom properties will be updated later, as part of the setup() function

  return index;
}
