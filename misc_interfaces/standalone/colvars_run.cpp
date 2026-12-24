// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// colvars-run: evaluate a Colvars configuration over a pre-recorded trajectory
// (XYZ format), without an MD engine.  Built on the minimal "stub" proxy.

#include <iostream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarscript.h"
#include "colvars_version.h"
#include "colvarproxy_stub.h"

#include "CLI11.hpp"


namespace {

/// Return the file name without directory and last extension
std::string file_stem(std::string const &path)
{
  size_t const slash = path.find_last_of("/\\");
  std::string name = (slash == std::string::npos) ? path : path.substr(slash + 1);
  size_t const dot = name.find_last_of('.');
  return (dot == std::string::npos || dot == 0) ? name : name.substr(0, dot);
}

std::string version_string()
{
  std::string v = std::string("Colvars version ") + COLVARS_VERSION;
#if defined(COLVARS_PATCH_VERSION)
  if (COLVARS_PATCH_VERSION > 0) v += " (patch " + std::to_string(COLVARS_PATCH_VERSION) + ")";
#endif
  v += "\nFeatures:";
#if defined(LEPTON)
  v += " Lepton";
#endif
#if defined(_OPENMP)
  v += " OpenMP";
#endif
#if defined(COLVARS_TCL)
  v += " Tcl";
#endif
#if defined(COLVARS_TORCH)
  v += " Torch";
#endif
  return v;
}

} // namespace


int main(int argc, char *argv[])
{
  CLI::App app{"Evaluate Colvars collective variables and biases over a trajectory in XYZ format.\n"
               "Atom numbers in the configuration refer to the order of atoms in the XYZ file "
               "(starting from 1).\nOutput files are written only when colvarsTrajFrequency, "
               "outputFreq, etc. request them in the configuration."};
  argv = app.ensure_utf8(argv);
  app.set_version_flag("-V,--version", version_string());

  std::vector<std::string> config_files;
  std::string trajectory_file;
  std::string output_prefix;
  std::string input_state;
  std::string units = "real";
  double timestep = 1.0;
  double temperature = -1.0;
  bool write_forces = false;

  app.add_option("-c,--config", config_files, "Colvars configuration file(s), read in order")
      ->required()
      ->check(CLI::ExistingFile);
  app.add_option("-t,--trajectory", trajectory_file,
                 "Trajectory in XYZ format (without it, the configuration is only parsed)")
      ->check(CLI::ExistingFile);
  app.add_option("-o,--output-prefix", output_prefix,
                 "Prefix for output files (default: name of the first configuration file)");
  app.add_option("-i,--input-state", input_state,
                 "Colvars state file to load after the configuration")
      ->check(CLI::ExistingFile);
  app.add_option("-u,--units", units, "Unit system")
      ->check(CLI::IsMember({"real", "metal", "electron", "gromacs"}))
      ->capture_default_str();
  app.add_option("--dt", timestep, "Time step between frames, in fs")->capture_default_str();
  app.add_option("--temperature", temperature, "Target temperature in K (used by some biases)");
  app.add_flag("--write-forces", write_forces,
               "Write the forces applied by Colvars to <prefix>.forces.xyz");

  CLI11_PARSE(app, argc, argv);

  if (output_prefix.empty()) {
    output_prefix = file_stem(config_files.front());
  }

  colvarproxy_stub *proxy = new colvarproxy_stub();
  colvarmodule *cvmodule = proxy->cvmodule;

  int err = COLVARS_OK;
  err |= proxy->set_unit_system(units, false);
  err |= proxy->set_integration_timestep(timestep);
  if (temperature >= 0.0) {
    err |= proxy->set_target_temperature(temperature);
  }
  err |= proxy->set_output_prefix(output_prefix);
  err |= cvmodule->update_engine_parameters();

  for (auto const &config_file : config_files) {
    if (err != COLVARS_OK) break;
    err |= cvmodule->read_config_file(config_file.c_str());
  }

  if (err == COLVARS_OK && !input_state.empty()) {
    err |= proxy->set_input_prefix(input_state);
    err |= cvmodule->setup_input();
  }

  if (err == COLVARS_OK) {
    err |= cvmodule->setup_output();
  }

  if (err == COLVARS_OK && !trajectory_file.empty()) {
    size_t num_frames = 0;
    while (true) {
      int const io_err = proxy->read_frame_xyz(trajectory_file.c_str(), write_forces);
      if (io_err == COLVARS_NO_SUCH_FRAME) break; // End of the trajectory
      if (io_err != COLVARS_OK || cvmodule->get_error() != COLVARS_OK) {
        err |= (io_err | cvmodule->get_error());
        break;
      }
      num_frames++;
    }
    if (err == COLVARS_OK) {
      cvmodule->log("Processed " + cvm::to_str(num_frames) + " frames from \"" +
                    trajectory_file + "\".\n");
    }
    err |= proxy->post_run();
  }

  err |= cvmodule->get_error();
  delete proxy;

  if (err != COLVARS_OK) {
    std::cerr << "colvars-run: terminated with errors." << std::endl;
    return 1;
  }
  return 0;
}
