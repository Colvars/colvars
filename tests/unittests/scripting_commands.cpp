// Exercise the scripting interface (module, colvar and bias commands) through the same entry
// point used by the MD engines, checking the return code of each command

#include <iostream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"
#include "colvarscript.h"
#include "colvarscript_commands.h"

namespace {

enum class expect { success, failure, any };

int n_failures = 0;

colvarproxy_stub *proxy = nullptr;


/// Run one command given as a list of arguments (the first one being "cv") and check its outcome
std::string run(std::vector<std::string> args, expect outcome = expect::success)
{
  std::vector<unsigned char *> argv;
  std::string cmdline;
  for (auto &arg : args) {
    argv.push_back(reinterpret_cast<unsigned char *>(&arg[0]));
    cmdline += (cmdline.size() ? " " : "") + arg;
  }
  int const error_code = run_colvarscript_command(proxy, static_cast<int>(argv.size()), argv.data());
  std::string const result(get_colvarscript_result(proxy));
  // Clear the module's error state, so that an expected failure does not affect the next command
  proxy->cvmodule->clear_error();

  bool const ok = (error_code == COLVARS_OK);
  if (((outcome == expect::success) && !ok) || ((outcome == expect::failure) && ok)) {
    std::cerr << "FAILED: \"" << cmdline << "\" returned " << error_code << ", result:\n"
              << result << "\n";
    n_failures++;
  } else {
    std::cout << "OK: \"" << cmdline << "\"" << (ok ? "" : " (failed as expected)") << "\n";
  }
  return result;
}


/// Check that a result is not empty
void check_not_empty(std::string const &result, std::string const &what)
{
  if (result.empty()) {
    std::cerr << "FAILED: empty result for " << what << "\n";
    n_failures++;
  }
}

} // namespace


int main(int argc, char *argv[])
{
  proxy = new colvarproxy_stub();
  proxy->set_unit_system("real", false);
  proxy->set_output_prefix("scripting_commands.out");
  colvarmodule *cvmodule = proxy->cvmodule;

  // Hard-coded for the decaalanine system
  const int natoms = 104;
  for (int ai = 0; ai < natoms; ai++) {
    proxy->init_atom(ai+1);
  }

  run({"cv", "configfile", "test.in"});
  cvmodule->setup_input();
  cvmodule->setup_output();
  for (int frame = 0; frame < 2; frame++) {
    if (proxy->read_frame_xyz("da-traj.xyz")) {
      std::cerr << "FAILED: cannot read trajectory frame " << frame << "\n";
      delete proxy;
      return 1;
    }
  }

  // Help for every command, and the overall help screens
  check_not_empty(run({"cv", "help"}), "cv help");
  run({"cv", "help", "colvar"});
  run({"cv", "help", "bias"});
  int const n_commands = cvscript_n_commands();
  char const **command_names = cvscript_command_names(proxy);
  for (int i = 0; i < n_commands; i++) {
    std::string const name(command_names[i]);
    check_not_empty(std::string(cvscript_command_help(proxy, name.c_str())), name + " help");
    // Empty for commands that return nothing
    std::string const rethelp(cvscript_command_rethelp(proxy, name.c_str()));
    if (name.compare(0, 3, "cv_") == 0) {
      run({"cv", "help", name.substr(3)});
    } else if (name.compare(0, 7, "colvar_") == 0) {
      run({"cv", "colvar", "one", "help", name.substr(7)});
    } else if (name.compare(0, 5, "bias_") == 0) {
      run({"cv", "bias", "harmonic1", "help", name.substr(5)});
    }
  }
  check_not_empty(run({"cv", "listcommands"}), "cv listcommands");
  run({"cv", "help", "nonexistent_command"}, expect::failure);
  run({"cv", "nonexistent_command"}, expect::failure);

  // Module-level commands
  check_not_empty(run({"cv", "version"}), "cv version");
  run({"cv", "patchversion"});
  run({"cv", "languageversion"});
  check_not_empty(run({"cv", "units"}), "cv units");
  run({"cv", "units", "real"});
  run({"cv", "timestep"});
  run({"cv", "targettemperature"});
  run({"cv", "targettemperature", "300.0"});
  run({"cv", "getstepabsolute"});
  run({"cv", "getsteprelative"});
  check_not_empty(run({"cv", "list"}), "cv list");
  check_not_empty(run({"cv", "list", "biases"}), "cv list biases");
  run({"cv", "list", "nonsense"}, expect::failure);
  run({"cv", "listindexfiles"});
  run({"cv", "listinputfiles"});
  check_not_empty(run({"cv", "getconfig"}), "cv getconfig");
  run({"cv", "getenergy"});
  run({"cv", "addenergy", "1.0"});
  run({"cv", "getnumatoms"});
  run({"cv", "getnumactiveatoms"});
  run({"cv", "getnumactiveatomgroups"});
  check_not_empty(run({"cv", "getatomids"}), "cv getatomids");
  run({"cv", "getatommasses"});
  run({"cv", "getatomcharges"});
  run({"cv", "getatompositions"});
  run({"cv", "getatomtotalforces"});
  run({"cv", "getatomappliedforces"});
  run({"cv", "getatomappliedforcesrms"});
  run({"cv", "getatomappliedforcesmax"});
  run({"cv", "getatomappliedforcesmaxid"});
  run({"cv", "resetatomappliedforces"});
  run({"cv", "featurereport"});
  run({"cv", "printframelabels"});
  run({"cv", "printframe"});
  run({"cv", "frame"}, expect::any);
  run({"cv", "molid"}, expect::any);
  run({"cv", "update"});

  // Save the state to a string and file, then load it back
  std::string const state = run({"cv", "savetostring"});
  check_not_empty(state, "cv savetostring");
  run({"cv", "loadfromstring", state});
  run({"cv", "save", "scripting_commands.saved"});
  run({"cv", "load", "scripting_commands.saved.colvars.state"});
  run({"cv", "load", "nonexistent.colvars.state"}, expect::failure);

  // Define a new variable and bias from a string
  run({"cv", "config",
       "colvar { name two\n width 0.2\n distance { group1 { indexGroup group3 }\n"
       "group2 { indexGroup group4 } } }\n"
       "harmonicWalls { name walls\n colvars two\n upperWalls 2.0\n forceConstant 1.0 }\n"});
  run({"cv", "update"});

  // Colvar commands
  check_not_empty(run({"cv", "colvar", "one", "value"}), "colvar value");
  run({"cv", "colvar", "one", "width"});
  check_not_empty(run({"cv", "colvar", "one", "type"}), "colvar type");
  run({"cv", "colvar", "one", "update"});
  run({"cv", "colvar", "one", "getgradients"});
  run({"cv", "colvar", "one", "getappliedforce"});
  run({"cv", "colvar", "one", "gettotalforce"}, expect::any);
  run({"cv", "colvar", "one", "getatomgroups"});
  run({"cv", "colvar", "one", "getatomids"});
  check_not_empty(run({"cv", "colvar", "one", "getconfig"}), "colvar getconfig");
  run({"cv", "colvar", "one", "getvolmapids"});
  run({"cv", "colvar", "one", "state"});
  run({"cv", "colvar", "one", "get", "output_applied_force"});
  run({"cv", "colvar", "one", "set", "collect_gradient", "1"}, expect::any);
  run({"cv", "colvar", "one", "addforce", "0.5"});
  run({"cv", "colvar", "one", "communicateforces"});
  run({"cv", "colvar", "one", "resetbiasforce"});
  run({"cv", "colvar", "one", "cvcflags", "1"});
  run({"cv", "colvar", "one", "run_ave"}, expect::any);
  run({"cv", "colvar", "two", "modifycvcs", "{}"}, expect::any);
  run({"cv", "colvar", "nonexistent", "value"}, expect::failure);
  run({"cv", "colvar", "one", "nonexistent_subcommand"}, expect::failure);

  // Bias commands
  run({"cv", "bias", "harmonic1", "energy"});
  check_not_empty(run({"cv", "bias", "harmonic1", "type"}), "bias type");
  run({"cv", "bias", "harmonic1", "update"});
  run({"cv", "bias", "harmonic1", "state"});
  check_not_empty(run({"cv", "bias", "harmonic1", "getconfig"}), "bias getconfig");
  run({"cv", "bias", "harmonic1", "get", "apply_force"});
  run({"cv", "bias", "harmonic1", "set", "outputEnergy", "1"}, expect::any);
  run({"cv", "bias", "harmonic1", "bin"}, expect::any);
  run({"cv", "bias", "harmonic1", "binnum"}, expect::any);
  run({"cv", "bias", "harmonic1", "bincount"}, expect::any);
  run({"cv", "bias", "harmonic1", "local_sample_count"}, expect::any);
  run({"cv", "bias", "harmonic1", "share"}, expect::any);
  std::string const bias_state = run({"cv", "bias", "harmonic1", "savetostring"});
  run({"cv", "bias", "harmonic1", "loadfromstring", bias_state});
  run({"cv", "bias", "harmonic1", "save", "scripting_commands.harmonic1"});
  run({"cv", "bias", "harmonic1", "load", "scripting_commands.harmonic1.colvars.state"}, expect::any);
  run({"cv", "bias", "nonexistent", "energy"}, expect::failure);

  // Delete objects, then the whole module, and start again from the configuration file
  run({"cv", "bias", "walls", "delete"});
  run({"cv", "colvar", "two", "delete"});
  run({"cv", "resetindexgroups"});
  run({"cv", "reset"});
  run({"cv", "configfile", "test.in"});
  // Only implemented in VMD
  run({"cv", "delete"}, expect::failure);

  std::cout << (n_failures ? "Some commands did not behave as expected: " +
                                 std::to_string(n_failures) + " failure(s).\n"
                           : "All commands behaved as expected.\n");
  delete proxy;
  return n_failures ? 1 : 0;
}
