// -*- c++ -*-

// After a restart, step zero repeats the last step of the previous run: biases with stepZeroData
// must not count its data a second time, nor those of a step repeated within a run (e.g. at the
// start of a new "run" command in NAMD). Also checks the time_dependent feature of moving
// restraints, which tells other objects that the energy is not conserved, and that TI estimators
// are checked against all time-dependent biases, in any order of initialization.

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"
#include "colvarscript.h"

namespace {

int failures = 0;

void report(bool ok, std::string const &name)
{
  std::cout << (ok ? "PASS " : "FAIL ") << name << '\n';
  failures += !ok;
}

std::string const variable = R"(
colvar {
  name d
  width 0.1
  lowerBoundary 0.0
  upperBoundary 10.0
  distance {
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
  }
}
)";

// ABF is history-dependent: TI samples of another bias need subtractAppliedForce
std::string const abf_histogram = variable + R"(
abf {
  name abf1
  colvars d
  fullSamples 1
  stepZeroData on
}
histogram {
  name hist
  colvars d
  stepZeroData on
}
)";

std::string const ti = variable + R"(
harmonic {
  name ti
  colvars d
  centers 1.0
  forceConstant 0.0
  writeTISamples on
  stepZeroData on
}
)";

std::string const moving = variable + R"(
harmonic {
  name moving
  colvars d
  centers 1.0
  forceConstant 1.0
  targetCenters 2.0
  targetNumSteps 100
}
)";

std::string const metadynamics = R"(
metadynamics {
  name meta
  colvars d
  hillWeight 0.1
  hillWidth 2.0
}
)";

std::string const opes = R"(
opes_metad {
  name opes
  colvars d
  barrier 5.0
  gaussianSigma 0.2
  newHillFrequency 10
}
)";

/// Stub proxy that can mark a step as a repetition of the previous one
class repeating_proxy : public colvarproxy_stub {
public:
  void set_continuing(bool flag) { b_simulation_continuing = flag; }
};

/// Run steps first to last (included), at positions that depend only on the step
void run(colvarproxy_stub &proxy, int first, int last)
{
  for (int step = first; step <= last; step++) {
    proxy.cvmodule->it = step;
    auto &x = *proxy.modify_atom_positions();
    x[0] = cvm::rvector(0.0, 0.0, 0.0);
    x[1] = cvm::rvector(1.0 + 0.05 * step, 0.2, 0.0);
    proxy.cvmodule->calc();
  }
}

/// Sum of the second column of a grid file (sample counts)
double total_count(std::string const &file)
{
  std::ifstream is(file);
  double total = 0.0, x = 0.0, n = 0.0;
  std::string line;
  while (std::getline(is, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ls(line);
    if (ls >> x >> n) total += n;
  }
  return total;
}

/// Total counts in the given files (suffixes of the output prefix, which ABF reads at each step)
std::vector<double> write_counts(colvarproxy_stub &proxy, std::vector<std::string> const &files)
{
  proxy.cvmodule->write_output_files();
  std::vector<double> counts;
  for (auto const &file : files) counts.push_back(total_count(proxy.output_prefix() + file));
  return counts;
}

std::string script(colvarproxy_stub &proxy, std::string const &object, std::string const &name,
                   std::string const &cmd, std::string const &arg)
{
  unsigned char *args[5] = {(unsigned char *)"cv", (unsigned char *)object.c_str(),
                            (unsigned char *)name.c_str(), (unsigned char *)cmd.c_str(),
                            (unsigned char *)arg.c_str()};
  run_colvarscript_command(&proxy, 5, args);
  return get_colvarscript_result(&proxy);
}

/// Steps 0-40 in one run, and in two runs (0-20, then 20-40 from the state saved at step 20):
/// the counts must be the same, and include step zero of the first run (stepZeroData)
void check_restart(std::string const &name, std::string const &config,
                   std::vector<std::string> const &files)
{
  std::vector<double> full, first, restarted;
  std::string state;
  std::string const prefix = "step_zero_restart_" + name;
  {
    colvarproxy_stub proxy;
    proxy.set_unit_system("real", false);
    proxy.set_output_prefix(prefix + "_full");
    proxy.cvmodule->setup_output();
    report(proxy.cvmodule->read_config_string(config) == COLVARS_OK, name + ": configuration");
    run(proxy, 0, 40);
    full = write_counts(proxy, files);
  }
  {
    colvarproxy_stub proxy;
    proxy.set_unit_system("real", false);
    proxy.set_output_prefix(prefix + "_first");
    proxy.cvmodule->setup_output();
    proxy.cvmodule->read_config_string(config);
    run(proxy, 0, 20);
    first = write_counts(proxy, files);
    std::ostringstream os;
    proxy.cvmodule->write_state(os);
    state = os.str();
  }
  {
    colvarproxy_stub proxy;
    proxy.set_unit_system("real", false);
    proxy.set_output_prefix(prefix + "_restarted");
    proxy.cvmodule->setup_output();
    proxy.cvmodule->read_config_string(config);
    std::istringstream is(state);
    proxy.cvmodule->read_state(is);
    report(proxy.cvmodule->step_relative() == 0 && proxy.cvmodule->step_absolute() == 20,
           name + ": the state is loaded at step 20");
    run(proxy, 20, 40);   // step 20 again, as engines do after a restart
    restarted = write_counts(proxy, files);
  }
  for (size_t i = 0; i < files.size(); i++) {
    std::cout << "  " << files[i] << " (one run, first half, restarted): " << full[i] << " "
              << first[i] << " " << restarted[i] << '\n';
    report(full[i] == 41.0 && first[i] == 21.0, name + ": " + files[i] + " counts step zero");
    report(restarted[i] == full[i], name + ": " + files[i] + " counts the repeated step once");
  }
}

/// Steps 0-20, with step 10 computed twice as a continuation (as NAMD does at the start of a new
/// "run" command): the counts must be those of a single pass
void check_repeated_step(std::string const &name, std::string const &config,
                         std::vector<std::string> const &files)
{
  repeating_proxy proxy;
  proxy.set_unit_system("real", false);
  proxy.set_output_prefix("step_zero_restart_" + name + "_repeated");
  proxy.cvmodule->setup_output();
  report(proxy.cvmodule->read_config_string(config) == COLVARS_OK, name + ": configuration");
  run(proxy, 0, 10);
  report(proxy.cvmodule->evaluating_new_step(), name + ": a normal step is new");
  proxy.set_continuing(true);
  report(!proxy.cvmodule->evaluating_new_step(), name + ": a continuing step is not new");
  run(proxy, 10, 10);
  proxy.set_continuing(false);
  run(proxy, 11, 20);
  std::vector<double> const counts = write_counts(proxy, files);
  for (size_t i = 0; i < files.size(); i++) {
    std::cout << "  " << files[i] << " (step 10 computed twice): " << counts[i] << '\n';
    report(counts[i] == 21.0, name + ": " + files[i] + " counts a repeated step once");
  }
}

/// Stub proxy with total forces of the previous step, required by "subtractAppliedForce off"
class previous_step_proxy : public colvarproxy_stub {
public:
  bool total_forces_same_step() const override { return false; }
};

/// A TI estimator needs subtractAppliedForce (on by default) when there are other time-dependent
/// biases, even if these are initialized after it, or in a separate configuration
void check_ti_compatibility(std::string const &name, std::string const &other)
{
  auto const configure = [](std::string const &first, std::string const &second) {
    previous_step_proxy proxy;
    proxy.set_unit_system("real", false);
    proxy.set_target_temperature(300.0);
    int const error_code = proxy.cvmodule->read_config_string(first);
    if (second.empty()) return error_code;
    report(error_code == COLVARS_OK, "  (first configuration)");
    return proxy.cvmodule->read_config_string(second);
  };
  // stepZeroData requires total forces of the current step
  std::string const step_zero = "  stepZeroData on\n";
  std::string ti_system = ti;
  ti_system.erase(ti.find(step_zero), step_zero.size());
  std::string ti_total = ti_system;
  ti_total.insert(ti_total.find("  width"), "  subtractAppliedForce off\n");
  report(configure(ti_total + other, "") != COLVARS_OK,
         "TI with " + name + " and subtractAppliedForce off: error");
  report(configure(ti_total, other) != COLVARS_OK,
         "TI, then " + name + " added later, and subtractAppliedForce off: error");
  report(configure(ti_system + other, "") == COLVARS_OK, "TI with " + name + ": accepted");
  report(configure(ti_system, other) == COLVARS_OK, "TI, then " + name + " added later: accepted");
}

} // namespace


int main()
{
  check_restart("abf", abf_histogram, {".count", ".hist.dat"});
  check_restart("ti", ti, {".ti.ti.count"});
  check_repeated_step("abf", abf_histogram, {".count", ".hist.dat"});
  check_repeated_step("ti", ti, {".ti.ti.count"});

  {
    colvarproxy_stub proxy;
    proxy.set_unit_system("real", false);
    proxy.cvmodule->read_config_string(abf_histogram + ti.substr(variable.size()));
    report(script(proxy, "bias", "abf1", "get", "history_dependent") == "1",
           "ABF is history-dependent");
  }
  {
    colvarproxy_stub proxy;
    proxy.set_unit_system("real", false);
    proxy.cvmodule->read_config_string(ti);
    report(script(proxy, "bias", "ti", "get", "time_dependent") == "0",
           "a fixed restraint is not time-dependent");
  }
  {
    colvarproxy_stub proxy;
    proxy.set_unit_system("real", false);
    report(proxy.cvmodule->read_config_string(moving) == COLVARS_OK &&
           script(proxy, "bias", "moving", "get", "time_dependent") == "1",
           "a moving restraint is time-dependent");
    report(proxy.cvmodule->time_dependent_biases().size() == 1,
           "the module lists it among time-dependent biases");
  }
  {
    // The forces of the estimator's own bias are known
    colvarproxy_stub proxy;
    proxy.set_unit_system("real", false);
    std::string config = moving;
    config.insert(config.find("  targetCenters"), "  writeTISamples on\n");
    report(proxy.cvmodule->read_config_string(config) == COLVARS_OK,
           "TI samples of a moving restraint alone: accepted");
  }
  check_ti_compatibility("a moving restraint", moving.substr(variable.size()));
  check_ti_compatibility("metadynamics", metadynamics);
  check_ti_compatibility("OPES", opes);
  {
    // Feature names are case-insensitive, also those written with capitals
    colvarproxy_stub proxy;
    proxy.set_unit_system("real", false);
    proxy.cvmodule->read_config_string(variable);
    report(script(proxy, "colvar", "d", "get", "Langevin_dynamics") == "0" &&
           script(proxy, "colvar", "d", "get", "langevin_dynamics") == "0",
           "features with capitals in their names can be queried");
  }

  return failures ? 1 : 0;
}
