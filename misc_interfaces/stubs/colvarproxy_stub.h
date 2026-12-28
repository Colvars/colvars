// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#ifndef COLVARPROXY_STUBS_H
#define COLVARPROXY_STUBS_H


class colvarproxy_stub : public colvarproxy {

public:

  colvarproxy_stub();
  ~colvarproxy_stub() override;
  int setup() override;
  void request_total_force(bool yesno) override;
  bool total_forces_enabled() const override;
  bool total_forces_same_step() const override;
  void log(std::string const &message) override;
  void error(std::string const &message) override;
  int set_unit_system(std::string const &units_in, bool check_only) override;
  int init_atom(int atom_number) override;
  int check_atom_id(int atom_number) override;
  int run_force_callback() override;
  int run_colvar_callback(std::string const &name,
                          std::vector<const colvarvalue *> const &cvcs,
                          colvarvalue &value) override;
  int run_colvar_gradient_callback(std::string const &name,
                                   std::vector<const colvarvalue *> const &cvcs,
                                   std::vector<cvm::matrix2d<cvm::real> > &gradient) override;

  /// @brief Read next frame from XYZ file and call cvmodule->calc()
  /// @param filename Input XYZ file
  /// @param write_force_file Write the applied forces to files
  /// @return Error code
  int read_frame_xyz(const char *filename, const bool write_force_file = false);

  /// Number of trial evaluations at perturbed coordinates before and after each call to calc() (for testing)
  int num_trial_evaluations = 0;

protected:

  /// Positions of the current XYZ frame, ordered by atom ID
  std::vector<cvm::rvector> xyz_positions;

  /// Applied forces of the current frame, ordered by atom ID
  std::vector<cvm::rvector> forces_by_id;

  /// Name of the force file written so far (overwritten when first written, appended to later)
  std::string force_filename_written;
};


#endif
