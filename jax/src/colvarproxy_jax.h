// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#ifndef COLVARPROXY_JAX_H
#define COLVARPROXY_JAX_H

#include <cstdint>
#include <fstream>
#include <mutex>
#include <random>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"


/// Colvars proxy for MD loops compiled by JAX (e.g. jax-md)
///
/// All quantities are in "metal" units: Angstrom, eV, amu, K, and fs for the time step.
/// The simulation loop calls step() once per MD step with the data of the atoms requested by
/// Colvars, in the order given by atom_ids(). The calling thread is chosen by XLA or CUDA, hence
/// the mutex, which must be held for any access to the object outside of step().
class colvarproxy_jax : public colvarproxy {

public:

  /// Number of elements preceding the coordinates in the input array: step number (2) and box (9)
  static constexpr size_t input_header = 11;

  colvarproxy_jax(size_t num_atoms, double const *masses, double const *charges,
                  double temperature, double timestep, std::uint64_t seed,
                  std::string const &log_file);
  ~colvarproxy_jax() override;

  /// Compute one step, and report errors as a return code and through error_message()
  /// \param in (step / 2^20, step % 2^20), box (lattice vectors as columns, zero if not periodic),
  /// positions (x1, y1, z1, x2...) and total forces (same order)
  /// \param out Colvars forces (same order), followed by the energy and by its derivatives with
  /// respect to the strain along x, y and z (the opposite of the virial)
  /// A negative step number means "one after the previous one". A repeated step number is not
  /// counted as a new step. With in[0] = -2 the call is ignored, and gives zero forces.
  template <typename T> int step(T const *in, T *out);

  /// Number of elements of the input array of step()
  size_t input_size() const { return input_header + 6 * atoms_ids.size(); }

  /// Number of elements of the output array of step()
  size_t output_size() const { return 3 * atoms_ids.size() + 4; }

  std::vector<int> const &atom_ids() const { return atoms_ids; }

  /// Forbid changes to the list of requested atoms, which is compiled into the MD loop
  void freeze_atoms() { atoms_frozen = true; }

  /// Error if a variable uses the charges of its atoms and none were given
  int check_charges();

  /// Last positions, made continuous across periodic boundaries (empty before the first step,
  /// unless reference positions were given)
  std::vector<cvm::rvector> &unwrapped_positions() { return previous_positions; }

  double energy() const { return bias_energy; }

  /// First error since the last call to clear_error(); empty if there is none
  std::string const &error_message() const { return first_error; }

  void clear_error();

  /// To be called after reading a state file: the next call must repeat the saved
  /// step, as with all engines: Colvars compares its variables with their saved values
  void set_restarted();

  std::mutex mutex;

  int setup() override;
  int set_unit_system(std::string const &units_in, bool check_only) override;
  void request_total_force(bool yesno) override { total_force_requested = yesno; }
  bool total_forces_enabled() const override { return total_force_requested; }
  bool total_forces_same_step() const override { return true; }
  void add_energy(cvm::real energy) override { bias_energy += energy; }
  cvm::real rand_gaussian() override { return normal(random_engine); }
  /// Serial by default: steps are run by threads of XLA or CUDA, and an OpenMP team per calling
  /// thread competes with them (the "smp" keyword can still enable it)
  smp_mode_t get_preferred_smp_mode() const override { return smp_mode_t::none; }
  void log(std::string const &message) override;
  void error(std::string const &message) override;
  int check_atom_id(int atom_number) override;
  int init_atom(int atom_number) override;

protected:

  int step_impl(std::int64_t step_number, double const *box, double const *data);

  std::vector<double> all_masses, all_charges;
  /// Whether charges were given; all_charges is zero otherwise
  bool const charges_defined;
  bool atoms_frozen = false;

  std::int64_t previous_step = -1;
  bool first_step = true;
  bool restarted = false;

  double bias_energy = 0.0;

  std::vector<cvm::rvector> previous_positions;

  /// Copy of the input of step(), in double precision
  std::vector<double> input;

  /// Input positions of the previous step, to recognize a repeated evaluation
  std::vector<double> previous_input;

  std::string first_error;

  std::mt19937_64 random_engine;
  std::normal_distribution<double> normal;

  std::ofstream log_stream;
};

#endif
