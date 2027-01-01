// -*- c++ -*-

// Trial evaluations (e.g. barostat moves, energy queries), before or after the evaluation of each
// step, must not change the forces applied at each step or the state of Colvars. The functional
// tests check this for many biases, but without a running simulation: extended coordinates are
// integrated only here.

#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"

namespace {

int failures = 0;

void report(bool ok, std::string const &name)
{
  std::cout << (ok ? "PASS " : "FAIL ") << name << '\n';
  failures += !ok;
}

std::string variable(std::string const &options)
{
  return R"(
colvar {
  name d
  width 0.1
  lowerBoundary 0.0
  upperBoundary 10.0
  )" + options + R"(
  distance {
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
  }
}
)";
}

std::string const extended = R"(
  extendedLagrangian on
  extendedFluctuation 0.1
  extendedTimeConstant 20.0
  extendedLangevinDamping 0.0
)";

std::string const metadynamics = R"(
metadynamics {
  name meta
  colvars d
  hillWeight 0.1
  hillWidth 2.0
  newHillFrequency 2
}
)";

std::string const abf = R"(
abf {
  name abf1
  colvars d
  fullSamples 2
}
)";

std::string const ti = R"(
harmonic {
  name ti
  colvars d
  centers 1.0
  forceConstant 0.1
  writeTISamples on
}
)";

/// Stub proxy with a running simulation, that can repeat a step
class running_proxy : public colvarproxy_stub {
public:
  explicit running_proxy(bool same_step) : same_step_(same_step) { b_simulation_running = true; }
  bool total_forces_same_step() const override { return same_step_; }
  void set_continuing(bool flag) { b_simulation_continuing = flag; }

  void calc_at(double distance)
  {
    auto &x = *modify_atom_positions();
    x[0] = cvm::rvector(0.0, 0.0, 0.0);
    x[1] = cvm::rvector(distance, 0.2, 0.0);
    auto &f = *modify_atom_applied_forces();
    std::fill(f.begin(), f.end(), cvm::rvector(0.0, 0.0, 0.0));
    cvmodule->calc();
  }

  void trials(double distance)
  {
    cvmodule->set_trial_evaluation(true);
    calc_at(distance + 0.3);
    calc_at(distance - 0.2);
    cvmodule->set_trial_evaluation(false);
  }

  /// Provide the total forces of the last step, as engines do at the end of a step
  void update_total_forces(double distance)
  {
    if (same_step_) return;
    auto &f = *modify_atom_total_forces();
    f[0] = cvm::rvector(-3.0 * distance, 1.0, 0.5);
    f[1] = cvm::rvector(3.0 * distance, 2.0, -0.5);
    set_total_forces_valid();
  }

  std::string state()
  {
    std::ostringstream os;
    cvmodule->write_state(os);
    return os.str();
  }

private:
  bool same_step_;
};

struct result {
  std::vector<double> forces;
  std::vector<std::string> states;
  bool operator==(result const &other) const
  {
    return forces == other.forces && states == other.states;
  }
};

/// Are total forces those of the current step, or of the previous one (as in e.g. LAMMPS)?
bool forces_same_step = true;

/// Steps 0 to 20 with step 10 repeated, as two "run" commands, optionally from a state
result run(std::string const &config, bool before, bool after, std::string const &initial = "")
{
  running_proxy proxy(forces_same_step);
  proxy.set_unit_system("real", false);
  proxy.set_target_temperature(300.0);
  proxy.set_integration_timestep(1.0);
  report(proxy.cvmodule->read_config_string(config) == COLVARS_OK, "  (configuration)");
  int const first = initial.empty() ? 0 : 20;
  if (!initial.empty()) {
    std::istringstream is(initial);
    proxy.cvmodule->read_state(is);
  }
  result res;
  auto const step = [&](int i) {
    double const distance = 1.0 + 0.02 * i;
    proxy.cvmodule->it = first + i;
    if (before) proxy.trials(distance);
    proxy.calc_at(distance + 0.02 * first);
    res.forces.push_back((*proxy.modify_atom_applied_forces())[1].x);
    proxy.update_total_forces(distance);
    if (after) proxy.trials(distance);
    res.states.push_back(proxy.state());
  };
  for (int i = 0; i <= 10; i++) step(i);
  proxy.set_continuing(true);
  step(10);
  proxy.set_continuing(false);
  for (int i = 11; i <= 20; i++) step(i);
  report(proxy.cvmodule->get_error() == COLVARS_OK, "  (run)");
  return res;
}

void check(std::string const &name, std::string const &config)
{
  result const reference = run(config, false, false);
  std::string const &state = reference.states.back();
  result const restarted = run(config, false, false, state);
  for (bool before : {false, true}) {
    for (bool after : {false, true}) {
      if (!before && !after) continue;
      std::string const when = std::string(before ? " before" : "") + (after ? " after" : "") + " each step" +
        (forces_same_step ? "" : ", forces of the previous step");
      report(run(config, before, after) == reference, name + ": trials" + when);
      report(run(config, before, after, state) == restarted, name + ": trials" + when + ", restarted");
    }
  }
}

} // namespace


int main()
{
  // With total forces of the previous step, the bias force subtracted from them must not be that of a trial
  for (bool same_step : {true, false}) {
    forces_same_step = same_step;
    check("velocity", variable("outputVelocity on") + metadynamics);
    check("metadynamics", variable("") + metadynamics);
    check("ABF", variable("") + abf);
    check("ABF, subtractAppliedForce", variable("subtractAppliedForce on") + abf + metadynamics);
    check("TI", variable("") + ti);
    check("extended metadynamics", variable(extended) + metadynamics);
    check("extended ABF", variable(extended + "outputVelocity on\n") + abf);
    check("extended ABF and metadynamics", variable(extended) + abf + metadynamics);
    check("extended TI", variable(extended) + ti);
  }
  return failures ? 1 : 0;
}
