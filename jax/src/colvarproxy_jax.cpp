// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#include <algorithm>
#include <cmath>
#include <iostream>

#include "colvarmodule.h"
#include "colvar.h"
#include "colvarcomp.h"
#include "colvaratoms.h"
#include "colvarproxy.h"
#include "colvarscript.h"
#include "colvars_version.h"

#include "colvarproxy_jax.h"


colvarproxy_jax::colvarproxy_jax(size_t num_atoms, double const *masses, double const *charges,
                                 double temperature, double timestep, std::uint64_t seed,
                                 std::string const &log_file)
  : all_masses(masses, masses + num_atoms), all_charges(num_atoms, 0.0),
    charges_defined(charges != nullptr), random_engine(seed)
{
  engine_name_ = "JAX";
  version_int = get_version_from_string(COLVARS_VERSION);

  if (charges) all_charges.assign(charges, charges + num_atoms);

  if (log_file.size()) log_stream.open(log_file);

  use_internal_pbc_ = true;
  boundaries_.reset();

  // Same constants as in jax_md.units (CODATA 2014); 1 cal = 4.184 J
  angstrom_value_ = 1.0;
  kcal_mol_value_ = 0.0433641039;
  boltzmann_ = 1.38064852e-23 / 1.6021766208e-19;
  units = "metal";

  set_target_temperature(temperature);
  set_integration_timestep(timestep);

  cvmodule = new colvarmodule(this);
  script = new colvarscript(this, cvmodule);
  cvmodule->log("Using JAX interface.\n");

  setup();
}


colvarproxy_jax::~colvarproxy_jax()
{
  // The destructor of colvarmodule deletes the lists of features shared by all modules of the
  // process, which would break other simulations: delete the contents of this one only
  if (cvmodule) {
    cvmodule->reset();
    cvmodule = nullptr;
  }
}


int colvarproxy_jax::setup()
{
  int error_code = colvarproxy::setup();
  if (cvmodule) error_code |= cvmodule->update_engine_parameters();
  return error_code;
}


int colvarproxy_jax::set_unit_system(std::string const &units_in, bool /* check_only */)
{
  if (units_in != "metal") {
    return cvmodule->error("Error: unit system \"" + units_in + "\" is not supported by the JAX "
                           "interface, which uses \"metal\" units.\n", COLVARS_INPUT_ERROR);
  }
  return COLVARS_OK;
}


void colvarproxy_jax::log(std::string const &message)
{
  std::ostream &os = log_stream.is_open() ? static_cast<std::ostream &>(log_stream) : std::cout;
  std::istringstream is(message);
  std::string line;
  while (std::getline(is, line)) {
    os << "colvars: " << line << "\n";
  }
  os.flush();
}


void colvarproxy_jax::error(std::string const &message)
{
  add_error_msg(message);
  if (first_error.empty()) first_error = message;
  log(message);
}


void colvarproxy_jax::clear_error()
{
  first_error.clear();
  clear_error_msgs();
  cvmodule->clear_error();
}


void colvarproxy_jax::set_restarted()
{
  first_step = restarted = true;
  previous_step = cvmodule->it - 1;
}


int colvarproxy_jax::check_atom_id(int atom_number)
{
  if (atom_number < 1 || static_cast<size_t>(atom_number) > all_masses.size()) {
    cvmodule->error("Error: invalid atom number " + cvm::to_str(atom_number) + "; the system has " +
                    cvm::to_str(all_masses.size()) + " atoms.\n", COLVARS_INPUT_ERROR);
    return COLVARS_INPUT_ERROR;
  }
  return atom_number - 1;
}


int colvarproxy_jax::init_atom(int atom_number)
{
  int const aid = atom_number - 1;
  for (size_t i = 0; i < atoms_ids.size(); i++) {
    if (atoms_ids[i] == aid) {
      atoms_refcount[i] += 1;
      return i;
    }
  }
  if (check_atom_id(atom_number) < 0) return COLVARS_INPUT_ERROR;
  if (atoms_frozen) {
    cvmodule->error("Error: cannot request new atoms after the MD loop was set up with the JAX "
                    "interface.\n", COLVARS_INPUT_ERROR);
    return COLVARS_INPUT_ERROR;
  }
  int const index = add_atom_slot(aid);
  atoms_masses[index] = all_masses[aid];
  atoms_charges[index] = all_charges[aid];
  updated_masses_ = updated_charges_ = true;
  return index;
}


int colvarproxy_jax::check_charges()
{
  if (charges_defined) return COLVARS_OK;
  for (colvar const *cv : *cvmodule->variables()) {
    for (auto const &component : cv->get_cvcs()) {
      // Includes the groups of components used by this one, e.g. in linearCombination
      for (colvardeps const *child : component->get_children()) {
        auto const *group = dynamic_cast<cvm::atom_group const *>(child);
        if (group && group->is_enabled(colvardeps::f_ag_charges)) {
          return cvmodule->error("Error: variable \"" + cv->name + "\" uses the charges of its "
                                 "atoms, but no charges were given to the JAX interface.\n",
                                 COLVARS_INPUT_ERROR);
        }
      }
    }
  }
  return COLVARS_OK;
}


int colvarproxy_jax::step_impl(std::int64_t step_number, double const *box, double const *data)
{
  size_t const n = atoms_ids.size();

  // Variables may have been added by a script since the last step
  if (int const code = check_charges(); code != COLVARS_OK) return code;

  if (step_number < 0) step_number = previous_step + 1;

  if (first_step) {
    if (!restarted) {
      cvmodule->set_initial_step(step_number);
    } else if (step_number != cvmodule->it) {
      return cvmodule->error("Error: the first step after a restart is " + cvm::to_str(step_number) +
                             ", but the state was saved at step " + cvm::to_str(cvmodule->it) +
                             ".\n", COLVARS_INPUT_ERROR);
    }
    b_simulation_continuing = false;
  } else if (step_number == previous_step + 1) {
    cvmodule->it++;
    b_simulation_continuing = false;
  } else if (step_number == previous_step) {
    if (std::equal(previous_input.begin(), previous_input.end(), data)) {
      return COLVARS_OK; // Same step and same positions: the last results are still valid
    }
    b_simulation_continuing = true;
  } else {
    return cvmodule->error("Error: the MD loop went from step " + cvm::to_str(previous_step) +
                           " to step " + cvm::to_str(step_number) + "; Colvars must be called once "
                           "at every step.\n", COLVARS_ERROR);
  }
  first_step = false;
  previous_step = step_number;
  previous_input.assign(data, data + 3 * n);

  if (std::any_of(box, box + 9, [](double b) { return b != 0.0; })) {
    boundaries_.set_boundaries(true, true, true, cvm::rvector(box[0], box[3], box[6]),
                               cvm::rvector(box[1], box[4], box[7]),
                               cvm::rvector(box[2], box[5], box[8]));
  } else {
    boundaries_.reset();
  }

  bool const unwrap = previous_positions.size() == n;
  previous_positions.resize(n);
  for (size_t i = 0; i < n; i++) {
    cvm::rvector const x(data[3*i], data[3*i+1], data[3*i+2]);
    if (!std::isfinite(x.norm2())) {
      return cvmodule->error("Error: non-finite coordinates for atom " +
                             cvm::to_str(atoms_ids[i] + 1) + " at step " +
                             cvm::to_str(step_number) + ".\n", COLVARS_ERROR);
    }
    // The MD engine may wrap each atom separately: follow its motion across the boundaries,
    // so that groups of atoms that are whole initially remain so
    previous_positions[i] = unwrap ?
      previous_positions[i] + boundaries_.position_distance(previous_positions[i], x) : x;
    atoms_positions[i] = previous_positions[i];
    double const *f = data + 3*n + 3*i;
    atoms_total_forces[i] = cvm::rvector(f[0], f[1], f[2]);
    atoms_new_colvar_forces[i].reset();
  }
  set_total_forces_valid();
  bias_energy = 0.0;

  return cvmodule->calc();
}


template <typename T> int colvarproxy_jax::step(T const *in, T *out)
{
  std::lock_guard<std::mutex> lock(mutex);
  size_t const n = atoms_ids.size();

  if (in[0] == T(-2)) {
    std::fill(out, out + output_size(), T(0));
    return COLVARS_OK;
  }

  // After an error, the simulation should stop at the first opportunity
  int error_code = first_error.size() ? COLVARS_ERROR : COLVARS_OK;
  if (error_code == COLVARS_OK) {
    input.assign(in, in + input_size());
    std::int64_t const step_number =
      (static_cast<std::int64_t>(input[0]) << 20) + static_cast<std::int64_t>(input[1]);
    error_code = step_impl(input[0] < 0.0 ? -1 : step_number, input.data() + 2,
                           input.data() + input_header);
    error_code |= cvmodule->get_error();
    if (error_code != COLVARS_OK && first_error.empty()) first_error = "Error in Colvars.\n";
  }

  if (error_code != COLVARS_OK) {
    std::fill(out, out + output_size(), std::nan(""));
    return error_code;
  }

  // Same formula as in the GROMACS interface. It uses unwrapped positions, and is exact only if
  // these give the distances used by the variables: not if two groups are closest through a
  // periodic boundary, where the minimum-image distance differs by a multiple of the cell vectors
  cvm::rvector strain(0.0, 0.0, 0.0);
  for (size_t i = 0; i < n; i++) {
    cvm::rvector const &f = atoms_new_colvar_forces[i];
    cvm::rvector const &x = atoms_positions[i];
    out[3*i  ] = f.x;
    out[3*i+1] = f.y;
    out[3*i+2] = f.z;
    strain -= cvm::rvector(f.x * x.x, f.y * x.y, f.z * x.z);
  }
  out[3*n] = bias_energy;
  out[3*n+1] = strain.x;
  out[3*n+2] = strain.y;
  out[3*n+3] = strain.z;
  return COLVARS_OK;
}

template int colvarproxy_jax::step<float>(float const *in, float *out);
template int colvarproxy_jax::step<double>(double const *in, double *out);
