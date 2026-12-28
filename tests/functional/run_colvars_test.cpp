#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarscript.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"

#include "CLI11.hpp"

#if defined(COLVARS_TRAP_FPE)
#include <cfenv>
// Enable common floating-point exceptions on Linux/glibc
void enable_fp_traps() {
    std::feclearexcept(FE_ALL_EXCEPT);
#ifdef __GLIBC__
    feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
    std::cout << "Floating-point traps enabled (glibc)\n";
#else
    std::cout << "feenableexcept() not available on this platform\n";
#endif
}
#endif


/// Run the scripting commands found in a file, one per line (blank lines and lines starting
/// with # are skipped); arguments are separated by whitespace, and quoting is not supported
int run_commands_file(colvarproxy_stub *proxy, std::string const &filename)
{
  colvarmodule *cvmodule = proxy->cvmodule;
  std::ifstream is(filename);
  if (!is) {
    cvmodule->error("Error: cannot open commands file \"" + filename + "\".\n",
                    COLVARS_FILE_ERROR);
    return COLVARS_FILE_ERROR;
  }
  std::string line;
  while (std::getline(is, line)) {
    std::istringstream ls(line);
    std::vector<std::string> words;
    std::string word;
    while (ls >> word) {
      words.push_back(word);
    }
    if (words.empty() || words[0][0] == '#') {
      continue;
    }
    std::vector<unsigned char *> args;
    for (auto &w : words) {
      args.push_back(reinterpret_cast<unsigned char *>(&w[0]));
    }
    cvmodule->log("Running command: " + line);
    int const err = run_colvarscript_command(proxy, static_cast<int>(args.size()), args.data());
    std::string const result(get_colvarscript_result(proxy));
    if (result.size()) {
      cvmodule->log("  " + result);
    }
    if (err != COLVARS_OK) {
      cvmodule->error("Error: command \"" + line + "\" failed.\n", COLVARS_INPUT_ERROR);
      return err;
    }
  }
  return COLVARS_OK;
}


int main(int argc, char *argv[]) {

  #if defined(COLVARS_TRAP_FPE)
  // Trap floating-point exceptions
  enable_fp_traps();
  #endif

  CLI::App app{"Colvars stub interface for testing"};
  argv = app.ensure_utf8(argv);
  std::string configuration_file;
  std::string output_prefix;
  std::string trajectory_file;
  std::string setup_commands_file;
  std::string input_state_prefix;
  bool output_force = false;
  app.add_option("-c,--configuration_file", configuration_file, "Input Colvars configuration file")->required(true);
  app.add_option("-t,--trajectory_file", trajectory_file, "Input trajectory file")->required(true);
  const auto output_prefix_option =
    app.add_option("-o,--output_prefix", output_prefix, "Output file prefix")->required(false);
  app.add_flag("--force,!--no-force", output_force, "Write the force files")->needs(output_prefix_option);
  app.add_option("-s,--setup_commands", setup_commands_file,
                 "File of scripting commands (e.g. \"cv targettemperature 300\") to run before "
                 "reading the configuration")->required(false);
  app.add_option("-i,--input_state", input_state_prefix,
                 "Prefix of a state file to continue from (loaded after the configuration, as "
                 "the MD engines do with their input prefix)")->required(false);
  int trial_evaluations = 0;
  app.add_option("--trial_evaluations", trial_evaluations, "Number of trial evaluations before and after each frame")->required(false);
  CLI11_PARSE(app, argc, argv);

  int err = 0;

  colvarproxy_stub *proxy = new colvarproxy_stub();
  colvarmodule *cvmodule = proxy->cvmodule;
  fprintf(stderr, "proxy = %p, cvmodule = %p\n", (void*)proxy, (void*)cvmodule);
  proxy->num_trial_evaluations = trial_evaluations;
  // Initialize simple unit system to test file input
  err |= proxy->set_unit_system("real", false);

  if (argc > 3) {
    err |= proxy->set_output_prefix(output_prefix);
  }
  if (setup_commands_file.size()) {
    err |= run_commands_file(proxy, setup_commands_file);
  }
  err |= cvmodule->read_config_file(configuration_file.c_str());
  if (input_state_prefix.size()) {
    err |= proxy->set_input_prefix(input_state_prefix);
  }
  // As the MD engines do, set up input and output after the variables and biases are defined
  // (biases set up their own output files only when the output prefix changes)
  err |= cvmodule->setup_input();
  err |= cvmodule->setup_output();

  if (trajectory_file.size() > 0) {
    int io_err = 0;
    while (!io_err) {
      io_err = proxy->read_frame_xyz(trajectory_file.c_str(), output_force);
      err = cvmodule->get_error();
      if (err != COLVARS_OK) {
        cvmodule->log("Error occurred!\n");
      }
      if (!io_err) cvmodule->log("Frame " + cvm::to_str(cvmodule->step_absolute()));
    }
    proxy->post_run();
    cvmodule->log("Done");
    err = cvmodule->get_error();
    if (err != COLVARS_OK) {
      cvmodule->log("Error occurred!\n");
    }
  }

  cvmodule->log("Input files read during this test:");
  unsigned char * args[2] = {
    (unsigned char *) "cv",
    (unsigned char *) "listinputfiles" };
  err |= run_colvarscript_command(proxy, 2, args);
  cvmodule->log("  " + std::string(get_colvarscript_result(proxy)));

  double const max_gradient_error = proxy->cvmodule->get_max_gradient_error();
  if (max_gradient_error > 0.) {
    cvmodule->log("Max gradient error (debugGradients): " + cvm::to_str(max_gradient_error));

    double threshold = 1e-3;
    // Fail test if error is above threshold
    if (max_gradient_error > threshold) {
      cvmodule->log("Error: gradient inaccuracy is above threshold (" + cvm::to_str(threshold) + ")");
      err = 1;
    }
  }

  delete proxy;

  return err;
}
