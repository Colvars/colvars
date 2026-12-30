// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.


#include <iostream>
#include <fstream>
// #include <string>
#include <iomanip>

#include "colvar_gpu_support.h"
#include "colvarmodule.h"
#include "colvarscript.h"
#include "colvarproxy.h"
#include "colvarproxy_stub_gpu.h"

#define COLVARPROXY_VERSION COLVARS_VERSION

#if defined (COLVARS_CUDA) || defined (COLVARS_HIP)

colvarproxy_stub_gpu::colvarproxy_stub_gpu():
  stream(0), d_mPositions(nullptr), d_mAppliedForces(nullptr),
  d_mTotalForces(nullptr), mAtomsChanged(false) {
  smp_mode = smp_mode_t::none;
  support_gpu = true;
  version_int = get_version_from_string(COLVARPROXY_VERSION);
  b_simulation_running = false;

  // both fields are taken from data structures already available
  updated_masses_ = updated_charges_ = true;

  checkGPUError(cudaStreamCreate(&stream));
}

colvarproxy_stub_gpu::~colvarproxy_stub_gpu() {
  checkGPUError(cudaStreamSynchronize(stream));
  checkGPUError(cudaStreamDestroy(stream));
  deallocateDeviceArrays();
}

int colvarproxy_stub_gpu::setup() {
  int error_code = colvarproxy::setup();
  // Set system boundaries as the default (non-periodic)
  boundaries_.reset();
  if (cvmodule) {
    cvmodule->it = cvmodule->it_restart = 0;
    return cvmodule->update_engine_parameters();
  }
  return error_code;
}

void colvarproxy_stub_gpu::request_total_force(bool yesno)
{
  total_force_requested = yesno;
}

bool colvarproxy_stub_gpu::total_forces_enabled() const
{
  return total_force_requested;
}

bool colvarproxy_stub_gpu::total_forces_same_step() const
{
  return total_force_requested;
}


int colvarproxy_stub_gpu::set_unit_system(std::string const &units_in,
                                            bool check_only)
{
  // if check_only is specified, just test for compatibility
  // colvarmodule sets this flag if new units are requested while colvars are already defined
  if (check_only) {
    if ((units != "" && units_in != units) || (units == "" && units_in != "real")) {
      cvmodule->error("Specified unit system \"" + units_in + "\" is incompatible with previous setting \""
                  + units + "\".\nReset the Colvars Module or delete all variables to change the unit.\n");
      return COLVARS_ERROR;
    } else {
      return COLVARS_OK;
    }
  }

  if (units_in == "real") {
    angstrom_value_ = 1.;
    kcal_mol_value_ = 1.;
  } else if (units_in == "metal") {
    angstrom_value_ = 1.;
    kcal_mol_value_ = 0.0433641017; // eV
    // inverse of LAMMPS value is 1/23.060549 = .043364102
  } else if (units_in == "electron") {
    angstrom_value_ = 1.88972612;    // Bohr
    kcal_mol_value_ = 0.00159360144; // Hartree
  } else if (units_in == "gromacs") {
    angstrom_value_ = 0.1;    // nm
    kcal_mol_value_ = 4.184;  // kJ/mol
  } else {
    cvmodule->error("Unknown unit system specified: \"" + units_in + "\". Supported are real, metal, electron, and gromacs.\n");
    return COLVARS_ERROR;
  }

  units = units_in;
  return COLVARS_OK;
}


void colvarproxy_stub_gpu::log(std::string const &message)
{
  std::cout << "colvars: " << message;
}


void colvarproxy_stub_gpu::error(std::string const &message)
{
  add_error_msg(message);
  std::cerr << "colvars: " << message;
  throw;
}


int colvarproxy_stub_gpu::check_atom_id(int atom_number)
{
  return atom_number-1;
}


int colvarproxy_stub_gpu::init_atom(int atom_number)
{
  // save time by checking first whether this atom has been requested before
  // (this is more common than a non-valid atom number)
  int aid = (atom_number-1);

  for (size_t i = 0; i < atoms_ids.size(); i++) {
    if (atoms_ids[i] == aid) {
      // this atom id was already recorded
      atoms_refcount[i] += 1;
      return i;
    }
  }

  aid = check_atom_id(atom_number);

  if (aid < 0) {
    return COLVARS_INPUT_ERROR;
  }

  int const index = add_atom_slot(aid);
  mAtomsChanged = true;
  return index;
}

void colvarproxy_stub_gpu::clear_atom(int index) {
  colvarproxy::clear_atom(index);
  mAtomsChanged = true;
}

int colvarproxy_stub_gpu::read_frame_xyz(const char *filename, const bool write_force_file)
{
  // The XYZ file lists atoms by increasing ID, but atom slots follow the order in which the
  // atoms were requested: read all positions first, then copy them into their slots
  const size_t numAtoms = atoms_ids.size();
  // xyz_positions is empty on the first call, and resized to the total number of atoms on
  // subsequent calls - this will read all positions in both cases
  int error_code = cvmodule->load_coords_xyz(filename, &xyz_positions, nullptr, true);

  if (mAtomsChanged) {
    this->reallocate();
    error_code |= cvmodule->proxy_gpu_buffers_reallocated_done();
  }
  // The XYZ file lists atoms by increasing ID, but atom slots follow the order
  // in which the atoms were requested
  m_positions_soa.resize(3 * numAtoms);
  bool atom_id_invalid = false;
  for (size_t i = 0; i < numAtoms; ++i) {
    atom_id_invalid = atom_id_invalid || !(static_cast<size_t>(atoms_ids[i]) < xyz_positions.size());
    m_positions_soa[i] = !atom_id_invalid ? xyz_positions[atoms_ids[i]].x : 0;
    m_positions_soa[i+numAtoms] = !atom_id_invalid ? xyz_positions[atoms_ids[i]].y : 0;
    m_positions_soa[i+2*numAtoms] = !atom_id_invalid ? xyz_positions[atoms_ids[i]].z : 0;
  }
  if (atom_id_invalid) {
    return cvmodule->error("Invalid atom ID.\n", COLVARS_INPUT_ERROR);
  }
  auto const copy_positions_to_device = [&](colvarproxy::atom_buffer_real_t const &positions) {
    int err = copy_HtoD_async(positions.data(), d_mPositions, 3 * numAtoms, stream);
    err |= clear_device_array_async(d_mAppliedForces, 3 * numAtoms, stream);
    err |= clear_device_array_async(d_mTotalForces, 3 * numAtoms, stream);
    err |= checkGPUError(cudaEventRecord(get_event(colvarproxy::event_type::copy_atoms), stream));
    return err;
  };
  auto const run_trial_evaluations = [&]() {
    // These should not change any result: scale coordinates like a barostat would
    int err = COLVARS_OK;
    auto trial_positions = m_positions_soa;
    cvmodule->set_trial_evaluation(true);
    for (int k = 1; k <= num_trial_evaluations; k++) {
      for (size_t i = 0; i < 3 * numAtoms; ++i) {
        trial_positions[i] = (1.0 + 0.01 * k) * m_positions_soa[i];
      }
      err |= copy_positions_to_device(trial_positions);
      err |= cvmodule->calc();
      err |= checkGPUError(cudaStreamSynchronize(stream));
    }
    cvmodule->set_trial_evaluation(false);
    return err;
  };
  std::string force_filename;
  if (write_force_file) {
    force_filename = cvmodule->output_prefix() + ".forces.xyz";
  }
  if ( !error_code ) {
    // Trials before the step is computed, e.g. barostat moves
    error_code |= run_trial_evaluations();
    error_code |= copy_positions_to_device(m_positions_soa);
    error_code |= cvmodule->calc();
    m_applied_forces_soa.resize(3 * numAtoms);
    error_code |= copy_DtoH_async(d_mAppliedForces, m_applied_forces_soa.data(), 3 * numAtoms, stream);
    error_code |= checkGPUError(cudaStreamSynchronize(stream));
    // Trials after the step was computed, e.g. energy queries
    error_code |= run_trial_evaluations();
    cvmodule->it++;
    if (write_force_file) {
      // Write the forces in XYZ trajectory format
      // forces_by_id is indexed by atom ID, so we need to cover all atoms
      size_t const numAtoms_total = xyz_positions.size();
      forces_by_id.resize(numAtoms_total);
      // Initialize all forces to zero, then fill in the relevant ones by atom ID
      std::fill(forces_by_id.begin(), forces_by_id.end(), cvm::rvector{0, 0, 0});
      for (size_t i = 0; i < numAtoms; ++i) {
        forces_by_id[atoms_ids[i]] = cvm::rvector(m_applied_forces_soa[i],
                                                    m_applied_forces_soa[i + numAtoms],
                                                    m_applied_forces_soa[i + 2 * numAtoms]);
      }
      // Create XYZ trajectory: overwrite on first frame, append on subsequent frames
      std::ios::openmode mode = (cvmodule->it == 1) ? std::ios::out : std::ios::app;
      std::ofstream ofs(force_filename, mode);
      ofs << numAtoms_total << std::endl;
      ofs << std::endl;
      for (size_t i = 0; i < numAtoms_total; ++i) {
        ofs << std::setw(7) << (i+1) << " "  // Atom ID (1-based)
            << std::scientific << std::setprecision(8) << std::setw(16) << forces_by_id[i].x << std::setw(0) << " "
            << std::scientific << std::setprecision(8) << std::setw(16) << forces_by_id[i].y << std::setw(0) << " "
            << std::scientific << std::setprecision(8) << std::setw(16) << forces_by_id[i].z << std::endl;
      }
    }
  }
  mAtomsChanged = false;
  return error_code;
}
#endif

