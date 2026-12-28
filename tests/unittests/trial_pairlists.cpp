// Trial evaluations of coordNum must include all pairs, and leave the pair list unchanged.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"
#include "colvarbias.h"
#include "colvar.h"

namespace {

int failures = 0;

void report(bool ok, std::string const &name)
{
  std::cout << (ok ? "PASS " : "FAIL ") << name << '\n';
  failures += !ok;
}

struct sample {
  double value;
  double energy;
  double force;
};

class pairlist_proxy : public colvarproxy_stub {
public:
  pairlist_proxy() { b_simulation_running = true; }

  sample calc_at(int step, bool close, bool trial)
  {
    cvmodule->it = step;
    auto &x = *modify_atom_positions();
    x[0] = cvm::rvector(0.0, 0.0, 0.0);
    x[1] = cvm::rvector(0.0, 10.0, 0.0);
    x[2] = cvm::rvector(close ? 1.0 : 20.0, 0.0, 0.0);
    x[3] = cvm::rvector(20.0, 10.0, 0.0);
    auto &f = *modify_atom_applied_forces();
    std::fill(f.begin(), f.end(), cvm::rvector(0.0, 0.0, 0.0));
    cvmodule->set_trial_evaluation(trial);
    int const err = cvmodule->calc();
    cvmodule->set_trial_evaluation(false);
    report(err == COLVARS_OK, "calculation");
    colvar *cv = cvmodule->colvar_by_name("c");
    colvarbias *bias = cvmodule->bias_by_name("h");
    return {cv->value().real_value, bias->get_energy(), f[2].x};
  }
};

std::string config(std::string const &component, std::string const &groups)
{
  return R"(
colvarsTrajFrequency 0
colvar {
  name c
  width 1.0
  )" + component + R"( {
    )" + groups + R"(
    cutoff 3.0
    tolerance 0.1
    pairListFrequency 100
  }
}
harmonic {
  name h
  colvars c
  centers 0.0
  forceConstant 1.0
}
)";
}

bool close(sample const &a, sample const &b)
{
  return std::abs(a.value - b.value) < 1.0e-12 &&
         std::abs(a.energy - b.energy) < 1.0e-12 &&
         std::abs(a.force - b.force) < 1.0e-12;
}

void check(std::string const &name, std::string const &component, std::string const &groups)
{
  pairlist_proxy proxy;
  proxy.set_unit_system("real", false);
  proxy.set_target_temperature(300.0);
  proxy.set_integration_timestep(1.0);
  report(proxy.cvmodule->read_config_string(config(component, groups)) == COLVARS_OK,
         name + ": configuration");

  sample const first = proxy.calc_at(0, true, true);
  sample const far = proxy.calc_at(0, false, false);
  sample const trial = proxy.calc_at(1, true, true);
  sample const unchanged = proxy.calc_at(3, true, false);
  sample const rebuilt = proxy.calc_at(100, true, false);
  sample const trial_far = proxy.calc_at(101, false, true);
  sample const next = proxy.calc_at(103, true, false);
  report(close(far, {0.0, 0.0, 0.0}), name + ": initial real list is empty");
  report(trial.value > 0.0 && trial.energy > 0.0 && trial.force != 0.0,
         name + ": trial includes pairs missing from the list");
  report(close(first, trial), name + ": trial before the first step");
  report(close(unchanged, far), name + ": trial leaves the list unchanged");
  report(close(trial, rebuilt), name + ": scheduled rebuild matches trial");
  report(close(trial_far, far), name + ": trial with distant atoms");
  report(close(next, rebuilt), name + ": trial with distant atoms leaves the list unchanged");
}

} // namespace


int main()
{
  check("coordNum", "coordNum", "group1 { atomNumbers 1 2 }\n group2 { atomNumbers 3 4 }");
  check("coordNum with group2CenterOnly", "coordNum",
        "group1 { atomNumbers 1 2 }\n group2 { atomNumbers 3 }\n group2CenterOnly on");
  check("selfCoordNum", "selfCoordNum", "group1 { atomNumbers 1 2 3 4 }");
  return failures ? 1 : 0;
}
