// -*- c++ -*-

// Coordinates may change abruptly during a simulation, e.g. in replica exchange, either on a step
// that is repeated at the start of a new "run" command, or on a new step for which the engine calls
// notify_coordinate_jump(). Pair lists, extended coordinates and finite-difference velocities must
// not carry over information from the previous structure.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvar.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"

namespace {

int failures = 0;

void report(bool ok, std::string const &name)
{
  std::cout << (ok ? "PASS " : "FAIL ") << name << '\n';
  failures += !ok;
}

void report_close(double value, double expected, std::string const &name, double tol = 1.0e-10)
{
  bool const ok = std::fabs(value - expected) < tol;
  if (!ok) std::cout << "  value " << value << ", expected " << expected << '\n';
  report(ok, name);
}

enum class jump { none, repeated_step, new_step, new_step_silent };

/// Stub proxy that can mark a step as a repetition of the previous one
class jumping_proxy : public colvarproxy_stub {
public:
  jumping_proxy() { b_simulation_running = true; }
  void set_continuing(bool flag) { b_simulation_continuing = flag; }
};

constexpr int num_atoms = 20;

/// Two rows of atoms; the second one is shuffled in the second structure, so that other pairs are close
std::vector<cvm::atom_pos> structure(int index)
{
  std::vector<cvm::atom_pos> pos;
  for (int i = 0; i < num_atoms; i++) {
    int const half = num_atoms / 2;
    int const k = i % half;
    int const place = (index == 0 || i < half) ? k : (k * 3 + 5) % half;
    pos.push_back(cvm::atom_pos(7.0 * place, (i < half) ? 0.0 : 3.0 + 0.1 * k, 0.05 * i * index));
  }
  return pos;
}

std::string coordnum_config(std::string const &function, std::string const &options, int factor)
{
  std::string const groups = (function == "coordNum") ?
    "group1 { atomNumbersRange 1-10 }\n group2 { atomNumbersRange 11-20 }\n" :
    "group1 { atomNumbersRange 1-20 }\n";
  return "colvar {\n name c\n timeStepFactor " + std::to_string(factor) + "\n " + function +
    " {\n cutoff 4.0\n " + groups + options + "}\n}\n";
}

void compute(jumping_proxy &proxy, int step, std::vector<cvm::atom_pos> const &pos)
{
  proxy.cvmodule->it = step;
  *proxy.modify_atom_positions() = pos;
  proxy.cvmodule->calc();
}

double colvar_value(jumping_proxy &proxy, std::string const &name = "c")
{
  return proxy.cvmodule->colvar_by_name(name)->value().real_value;
}

/// Value of the colvar after a jump from one structure to the other
double value_after_jump(std::string const &config, jump type, int factor)
{
  jumping_proxy proxy;
  proxy.set_unit_system("real", false);
  report(proxy.cvmodule->read_config_string(config) == COLVARS_OK, "  (configuration)");
  int step = 0;
  for ( ; step <= 4; step++) compute(proxy, step, structure(0));
  // With timeStepFactor 4, the variable was computed at step 4, sleeps at 5-7 and wakes up at step 8
  switch (type) {
  case jump::repeated_step:
    proxy.set_continuing(true);
    compute(proxy, --step, structure(1));
    proxy.set_continuing(false);
    step++;
    break;
  case jump::new_step:
    if (factor > 1) compute(proxy, step++, structure(0));
    proxy.cvmodule->notify_coordinate_jump();
    compute(proxy, step++, structure(1));
    break;
  case jump::new_step_silent:
    compute(proxy, step++, structure(1));
    break;
  default:
    break;
  }
  for ( ; factor > 1 && step <= 8; step++) {
    compute(proxy, step, structure(type == jump::none ? 0 : 1));
  }
  return colvar_value(proxy);
}

double fresh_value(std::string const &config, int index)
{
  jumping_proxy proxy;
  proxy.set_unit_system("real", false);
  proxy.cvmodule->read_config_string(config);
  compute(proxy, 0, structure(index));
  return colvar_value(proxy);
}

void check_pairlists(std::string const &function)
{
  for (int factor : {1, 4}) {
    std::string const name = function + ", timeStepFactor " + std::to_string(factor) + ": ";
    std::string const config = coordnum_config(function, "tolerance 0.001\n pairListFrequency 100\n", factor);
    double const before = fresh_value(config, 0), after = fresh_value(config, 1);
    report_close(value_after_jump(config, jump::none, factor), before, name + "no jump");
    report_close(value_after_jump(config, jump::repeated_step, factor), after, name + "jump on a repeated step");
    report_close(value_after_jump(config, jump::new_step, factor), after, name + "jump on a new step");
    // Otherwise, the tests above would prove nothing
    report(std::fabs(value_after_jump(config, jump::new_step_silent, factor) - after) > 0.1,
           name + "the pair list matters in this test");
  }
}

struct extended_result {
  double x_ext, velocity;
  double x_ext_before;
};

/// Extended coordinate and velocity of a distance that changes by dx from one step to the next
extended_result run_extended(jump type, double dx)
{
  jumping_proxy proxy;
  proxy.set_unit_system("real", false);
  proxy.set_target_temperature(300.0);
  proxy.set_integration_timestep(1.0);
  report(proxy.cvmodule->read_config_string(R"(
colvar {
  name c
  width 1.0
  extendedLagrangian on
  extendedLangevinDamping 0
  extendedFluctuation 0.5
  extendedTimeConstant 200
  distance {
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
  }
}
colvar {
  name v
  width 1.0
  outputVelocity on
  distance {
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
  }
}
harmonic {
  colvars c
  centers 3.0
  forceConstant 1.0
}
)") == COLVARS_OK, "  (configuration)");
  auto const positions = [](double d) {
    return std::vector<cvm::atom_pos>{cvm::atom_pos(0.0, 0.0, 0.0), cvm::atom_pos(d, 0.0, 0.0)};
  };
  for (int step = 0; step <= 10; step++) compute(proxy, step, positions(5.0));
  extended_result result;
  result.x_ext_before = colvar_value(proxy);
  if (type == jump::repeated_step) proxy.set_continuing(true);
  if (type == jump::new_step) proxy.cvmodule->notify_coordinate_jump();
  compute(proxy, (type == jump::repeated_step) ? 10 : 11, positions(5.0 + dx));
  result.x_ext = colvar_value(proxy);
  result.velocity = proxy.cvmodule->colvar_by_name("v")->velocity().real_value;
  return result;
}

void check_extended()
{
  extended_result const reference = run_extended(jump::none, 0.0);
  report(std::fabs(reference.x_ext - reference.x_ext_before) > 1.0e-6, "the extended coordinate moves");

  extended_result r = run_extended(jump::repeated_step, 4.0);
  report_close(r.x_ext, 9.0, "extended coordinate reset on a repeated step");
  report_close(r.velocity, 0.0, "no velocity from a jump on a repeated step");

  r = run_extended(jump::new_step, 4.0);
  report_close(r.x_ext, 9.0, "extended coordinate reset on a new step");
  report_close(r.velocity, 0.0, "no velocity from a jump on a new step");

  r = run_extended(jump::new_step, 0.2);
  report_close(r.x_ext, reference.x_ext, "small change on a new step: extended coordinate as integrated");
  report(std::fabs(r.velocity) > 0.1, "small change on a new step: velocity is computed");

  r = run_extended(jump::repeated_step, 0.2);
  report_close(r.x_ext, r.x_ext_before, "small change on a repeated step: extended coordinate restored");

  r = run_extended(jump::new_step_silent, 4.0);
  report_close(r.x_ext, reference.x_ext, "without a signal, the extended coordinate is not reset");
}

} // namespace


int main()
{
  check_pairlists("coordNum");
  check_pairlists("selfCoordNum");
  check_extended();
  return failures ? 1 : 0;
}
