// -*- c++ -*-

// Coordinates may change abruptly during a simulation, e.g. in replica exchange, either on a step
// that is repeated at the start of a new "run" command, or on a new step for which the engine calls
// notify_coordinate_jump(). Pair lists must not carry over
// information from the previous structure.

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

double colvar_value(jumping_proxy &proxy)
{
  return proxy.cvmodule->colvar_by_name("c")->value().real_value;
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

} // namespace


int main()
{
  check_pairlists("coordNum");
  check_pairlists("selfCoordNum");
  return failures ? 1 : 0;
}
