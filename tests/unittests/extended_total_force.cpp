// Forces measured on variables and sampled by ABF and TI, with MD engines that provide atomic total
// forces for the current step or for the previous one, with and without subtractAppliedForce.
//
// - System forces (subtractAppliedForce on) do not include the force applied to the variable.
//   They must be the same with all engines, for all types of variables.
// - Total forces (subtractAppliedForce off) include it, and are those of the previous step.
// - A bias must use values and forces from the same step for all its variables.

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvars_memstream.h"
#include "colvarbias.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"
#include "colvar.h"

namespace {

int failures = 0;

void check(std::string const &name, bool ok)
{
  std::cout << (ok ? "PASS " : "FAIL ") << name << '\n';
  failures += !ok;
}

bool close(double a, double b) { return std::fabs(a - b) < 1.e-9 * (1.0 + std::fabs(b)); }

class test_proxy : public colvarproxy_stub {
public:
  /// The first total forces are normally those of step 0
  test_proxy(bool same_step, int first_force = 0) : same_step_(same_step), first_force_(first_force)
  {
    b_simulation_running = true;
    set_target_temperature(300.0);
    set_integration_timestep(1.0);
    cvmodule->update_engine_parameters();
  }

  bool total_forces_same_step() const override { return same_step_; }

  int send_parameters() { return send_cached_external_params(); }

  static double distance(int step) { return 3.0 + 0.4 * std::sin(0.7 * step); }
  /// Atomic force along the distance
  static double force(int step) { return 5.0 + 0.3 * step; }

  /// Distance between atoms 3 and 4: outside of the grids at step 0
  static double distance_2(int step) { return step ? 3.0 + 0.6 * std::cos(0.9 * step) : 10.0; }

  /// Two pairs of atoms along x, with opposite forces within each pair
  int run_step(int step)
  {
    auto &x = *(modify_atom_positions());
    auto &ft = *(modify_atom_total_forces());
    auto &fa = *(modify_atom_applied_forces());
    for (size_t i = 0; i < x.size(); i++) {
      bool const second = (atoms_ids[i] % 2 == 1);
      bool const pair_2 = (atoms_ids[i] >= 2);
      int const force_step = same_step_ ? step : step - 1;
      x[i] = cvm::rvector(second ? (pair_2 ? distance_2(step) : distance(step)) : 0.0, 0.0, 0.0);
      ft[i] = cvm::rvector((second ? 1.0 : -1.0) * (pair_2 ? -2.0 : 1.0) * force(force_step), 0.0, 0.0);
      if (!same_step_) {
        // Total forces of the previous step include those applied by Colvars
        ft[i] += fa[i];
      }
      fa[i] = cvm::rvector(0.0, 0.0, 0.0);
    }
    if (total_force_requested && (same_step_ || step > first_force_)) {
      set_total_forces_valid();
    }
    cvmodule->it = step;
    return cvmodule->calc();
  }

  /// A parameter of the engine, whose energy derivative is known at the current step
  enum { parameter_id = 10 };
  double parameter = 0.5;
  static double parameter_force(double value) { return 3.0 - value; }

  std::vector<std::string> get_available_external_params() const override
  {
    auto names = colvarproxy_stub::get_available_external_params();
    names.push_back("testParameter");
    return names;
  }

  int request_engine_external_param(std::string const &name, std::string *canonical_name,
                                    int *engine_id, bool query_only) override
  {
    if (name == "testParameter") {
      *canonical_name = name;
      *engine_id = parameter_id;
      return COLVARS_OK;
    }
    return colvarproxy_stub::request_engine_external_param(name, canonical_name, engine_id,
                                                           query_only);
  }

  int get_external_param_value(int index, cvm::real *value) override
  {
    if (get_external_param_id(index) == parameter_id) {
      *value = parameter;
      return COLVARS_OK;
    }
    return colvarproxy_stub::get_external_param_value(index, value);
  }

  int get_external_param_dE(int index, cvm::real *dE) override
  {
    if (get_external_param_id(index) == parameter_id) {
      *dE = -1.0 * parameter_force(parameter);
      return COLVARS_OK;
    }
    return colvarproxy_stub::get_external_param_dE(index, dE);
  }

  int send_external_param_value(int index, cvm::real value) override
  {
    if (get_external_param_id(index) == parameter_id) {
      parameter = value;
      return COLVARS_OK;
    }
    return colvarproxy_stub::send_external_param_value(index, value);
  }

private:
  bool same_step_;
  int first_force_;
};

/// Configuration of a variable; "subtract" is the value of subtractAppliedForce
std::string variable(std::string const &name, bool extended, std::string const &subtract,
                     bool pair_2 = false)
{
  return "colvar {\n name " + name + "\n width 0.1\n lowerBoundary 2.0\n upperBoundary 4.0\n" +
         " subtractAppliedForce " + subtract + "\n" +
         (extended ? " extendedLagrangian on\n extendedFluctuation 0.1\n"
                     " extendedTimeConstant 50.0\n extendedLangevinDamping 0.0\n" : "") +
         " distance {\n  group1 { atomNumbers " + (pair_2 ? "3" : "1") + " }\n  group2 { atomNumbers " +
         (pair_2 ? "4" : "2") + " }\n }\n}\n";
}

/// Standard variable, using a distance that is out of the grid at step 0
std::string standard(std::string const &subtract)
{
  return variable("s", false, subtract, true);
}

/// Parameter of the engine, driven by extended dynamics or not
std::string parameter(bool driven, std::string const &options = "")
{
  return "colvar {\n name d\n width 0.1\n lowerBoundary 0.0\n upperBoundary 1.0\n" + options +
    (driven ? " extendedLagrangian on\n extendedMass 1.0e5\n extendedLangevinDamping 0.0\n" : "") +
    " externalParameter {\n  parameter testParameter\n }\n}\n";
}

struct result {
  int error = COLVARS_OK;
  /// Forces measured at each step on the first variable
  std::vector<double> measured;
  /// Coupling force at each step, if the first variable is extended
  std::vector<double> coupling;
  /// Forces applied to the first variable at each step
  std::vector<double> applied;
  /// Value of the engine parameter at the beginning of each step
  std::vector<double> parameter;
  std::string bias_state;
};

result run(bool same_step, std::string const &config, int num_steps = 30, int first_force = 0)
{
  result r;
  test_proxy proxy(same_step, first_force);
  r.error |= proxy.cvmodule->read_config_string(config);
  r.error |= proxy.cvmodule->get_error();
  if (r.error != COLVARS_OK) return r;
  colvar *cv = (*(proxy.cvmodule->variables()))[0];
  double const sigma = 0.1;
  double const k = proxy.boltzmann() * proxy.target_temperature() / (sigma * sigma);
  for (int step = 0; step < num_steps; step++) {
    r.parameter.push_back(proxy.parameter);
    r.error |= proxy.run_step(step);
    r.error |= proxy.send_parameters();
    r.measured.push_back(cv->measured_force().real_value);
    r.coupling.push_back(k * (test_proxy::distance(step) - cv->value().real_value));
    r.applied.push_back(cv->applied_force().real_value);
  }
  std::ostringstream os;
  for (colvarbias *bias : proxy.cvmodule->biases) {
    bias->write_state(os);
  }
  r.bias_state = os.str();
  return r;
}

/// Compare the data of biases, up to rounding errors and to the step number
bool same_data(result const &a, result const &b)
{
  if (a.error != COLVARS_OK || b.error != COLVARS_OK || a.bias_state.empty()) return false;
  std::istringstream is_a(a.bias_state), is_b(b.bias_state);
  std::string word_a, word_b, last;
  size_t words = 0;
  while (is_a >> word_a) {
    if (!(is_b >> word_b)) return false;
    char *end = nullptr;
    double const x = std::strtod(word_a.c_str(), &end);
    bool const number = (*end == '\0');
    if (last != "step" &&
        !(number ? close(std::strtod(word_b.c_str(), nullptr), x) : word_a == word_b)) return false;
    last = word_a;
    words++;
  }
  return words > 10 && !(is_b >> word_b);
}

/// Total number of samples in the first bias
int num_samples(result const &r)
{
  std::istringstream is(r.bias_state);
  std::string word;
  while (is >> word) {
    if (word == "samples" || word == "histogram") break;
  }
  int sum = 0, n = 0;
  while (is >> n) sum += n;
  return sum;
}

/// Data from engines providing previous forces, over one more step to collect the same samples
/// (the first step, which only they can sample, must be out of the grid)
bool same_data_all_engines(std::string const &config)
{
  return same_data(run(true, config, 30), run(false, config, 31));
}

} // namespace


int main()
{
  std::string const walls =
    "harmonicWalls {\n name w\n colvars CV\n lowerWalls 3.0\n upperWalls 3.1\n forceConstant 5.0\n}\n";
  auto on = [](std::string bias, std::string const &cv) {
    size_t i;
    while ((i = bias.find("CV")) != std::string::npos) bias.replace(i, 2, cv);
    return bias;
  };

  struct { std::string name, bias; } const methods[] = {
    { "ABF", "abf {\n name b\n colvars CV\n fullSamples 4\n}\n" },
    { "TI", "harmonic {\n name b\n colvars CV\n centers 3.1\n forceConstant 0.1\n writeTISamples on\n}\n" }
  };

  for (auto const &method : methods) {
    std::string const extended_bias = on(method.bias, "d"), extended_walls = on(walls, "d");
    std::string const standard_bias = on(method.bias, "s"), standard_walls = on(walls, "s");

    // *** Extended variables: same results with all engines, at all steps

    for (std::string const &biases : {extended_bias, extended_bias + extended_walls}) {
      std::string const name = method.name + (biases == extended_bias ? "" : " with walls") +
        ", extended variable";
      for (bool same_step : {true, false}) {
        std::string const engine = same_step ? ", same-step engine" : ", previous-step engine";
        result const sys = run(same_step, variable("d", true, "on") + biases);
        result const tot = run(same_step, variable("d", true, "off") + biases);
        bool ok_sys = sys.error == COLVARS_OK && !sys.measured.empty(), ok_tot = tot.error == COLVARS_OK;
        double largest = 0.0;
        for (size_t i = 1; i < sys.measured.size(); i++) {
          ok_sys = ok_sys && close(sys.measured[i], sys.coupling[i]);
          largest = std::fmax(largest, std::fabs(sys.measured[i]));
        }
        // The value at the last step was updated after the bias, so use the next one
        for (size_t i = 1; i + 1 < tot.measured.size(); i++) {
          ok_tot = ok_tot && close(tot.measured[i], tot.coupling[i] + tot.applied[i]);
        }
        check(name + ": system force is the coupling force" + engine, ok_sys && largest > 1.0);
        check(name + ": total force includes applied forces" + engine, ok_tot);
      }
      for (std::string const &subtract : {"on", "off"}) {
        std::string const config = variable("d", true, subtract) + biases;
        check(name + ": same data with both engines, subtractAppliedForce " + subtract,
              same_data(run(true, config), run(false, config)));
      }
    }

    // *** Standard variables

    check(method.name + ", standard variable: same data with both engines",
          same_data_all_engines(standard("on") + standard_bias));
    check(method.name + " with walls, standard variable: same data with both engines",
          same_data_all_engines(standard("on") + standard_bias + standard_walls));
    // Without other biases, system and total forces give the same data
    check(method.name + ", standard variable: same data from system and total forces",
          same_data(run(false, standard("on") + standard_bias), run(false, standard("off") + standard_bias)));
    check(method.name + " with walls, standard variable: total force includes walls",
          !same_data(run(false, standard("on") + standard_bias + standard_walls),
                     run(false, standard("off") + standard_bias + standard_walls)) &&
          run(false, standard("off") + standard_bias + standard_walls).error == COLVARS_OK);
    check(method.name + ", standard variable: total force not available from same-step engines",
          run(true, standard("off") + standard_bias).error != COLVARS_OK);

    // *** Parameters of the engine

    std::string param_bias = extended_bias;
    if (method.name == "TI") param_bias.replace(param_bias.find("3.1"), 3, "0.8");
    for (bool driven : {true, false}) {
      std::string const name = method.name + (driven ? ", driven parameter" : ", parameter not driven");
      std::string const config = parameter(driven) + param_bias;
      for (bool same_step : {true, false}) {
        result const r = run(same_step, config);
        bool ok = r.error == COLVARS_OK && !r.measured.empty();
        for (size_t i = 1; i < r.measured.size(); i++) {
          ok = ok && close(r.measured[i], test_proxy::parameter_force(r.parameter[i]));
        }
        check(name + ": force given by the engine" +
              (same_step ? ", same-step engine" : ", previous-step engine"),
              ok && (driven == (std::fabs(r.parameter.back() - r.parameter.front()) > 1.e-6)));
      }
      check(name + ": same data with both engines", same_data(run(true, config), run(false, config)));
      check(name + ": total force not available",
            run(false, parameter(driven, " subtractAppliedForce off\n") + param_bias).error != COLVARS_OK);
    }

    // *** Biases on both types of variables, whose forces may be known at different steps
    // (without a bias on the extended variable, as its trajectory would depend on the delay)

    for (bool standard_first : {true, false}) {
      std::string const order = standard_first ? ", standard variable first" : ", extended variable first";
      std::string bias = on(method.bias, standard_first ? "s d" : "d s");
      if (method.name == "TI") {
        bias.replace(bias.find("3.1"), 3, "3.1 3.1");
        bias.replace(bias.find("Constant 0.1"), 12, "Constant 0.0");
      } else {
        bias.replace(bias.find("fullSamples 4"), 13, "applyBias off\n integrate off");
      }
      for (std::string const &subtract : {"on", "off"}) {
        std::string const extended = variable("d", true, subtract);
        std::string const both = standard_first ? standard("on") + extended : extended + standard("on");
        check("mixed " + method.name + order + ", subtractAppliedForce " + subtract +
              " for the extended one",
              // With a total force, the bias samples the previous step with both engines
              subtract == "on" ? same_data_all_engines(both + bias) :
              same_data(run(true, both + bias), run(false, both + bias)));
      }
      // The extended variable is also used by another bias, which samples the current step
      std::string const pure = "abf {\n name pure\n colvars d\n applyBias off\n}\n";
      result const alone = run(false, variable("d", true, "on") + pure);
      result const shared = run(false, variable("d", true, "on") + standard("on") + pure + bias);
      check("variable used by two biases, ABF and mixed " + method.name + order,
            !alone.bias_state.empty() && shared.error == COLVARS_OK &&
            shared.bias_state.find(alone.bias_state) == 0);
    }
  }

  std::string const abf = on(methods[0].bias, "d"), abf_standard = on(methods[0].bias, "s");
  auto with = [](std::string conf, std::string const &option) {
    return conf.insert(conf.find('\n') + 1, " " + option + "\n");
  };

  {
    // The Jacobian term is excluded from measured forces, for all engines and types of force
    std::string const hidden = with(abf_standard, "hideJacobian on");
    check("hideJacobian: same data with both engines", same_data_all_engines(standard("on") + hidden));
    check("hideJacobian: same data from system and total forces",
          same_data(run(false, standard("on") + hidden), run(false, standard("off") + hidden)));
    result const r = run(true, standard("on") + hidden);
    bool ok = r.error == COLVARS_OK && !r.measured.empty();
    for (size_t i = 0; i < r.measured.size(); i++) {
      ok = ok && close(r.measured[i], -2.0 * test_proxy::force(i));
    }
    check("hideJacobian: no Jacobian term in the measured force", ok);
  }

  {
    // The choice of force type does not require its calculation
    std::string const coordnum = "colvar {\n name d\n subtractAppliedForce on\n coordNum {\n"
      "  group1 { atomNumbers 1 }\n  group2 { atomNumbers 2 }\n  cutoff 4.0\n }\n}\n";
    std::string const harmonic = "harmonic {\n colvars d\n centers 0.5\n forceConstant 1.0\n}\n";
    check("variable without support for total forces: usable by other biases",
          run(false, coordnum + harmonic).error == COLVARS_OK);
    check("variable without support for total forces: error with ABF",
          run(false, coordnum + abf).error != COLVARS_OK);
  }

  {
    // The force on extended coordinates is always zero at step zero
    for (auto const &method : methods) {
      std::string const bias = on(method.bias, "d");
      result const r = run(true, variable("d", true, "on") + with(bias, "stepZeroData on"));
      check(method.name + " on an extended variable rejects or ignores stepZeroData",
            r.error != COLVARS_OK || same_data(r, run(true, variable("d", true, "on") + bias)));
    }
  }

  {
    // Multiple time steps, for an extended variable, then for a standard one with current forces
    std::string const mts = with(abf, "timeStepFactor 2");
    std::string const extended = variable("d", true, "on");
    check("extended variable with timeStepFactor: same data with both engines",
          same_data(run(true, extended + mts), run(false, extended + mts)));
    result const r = run(true, with(variable("d", false, "on"), "timeStepFactor 2") +
                         with(mts, "applyBias off") + variable("e", true, "off"));
    bool ok = r.error == COLVARS_OK && !r.measured.empty();
    double const kT = 0.001987191 * 300.0;
    for (size_t step = 0; step < r.measured.size(); step += 2) {
      // Includes the geometric contribution
      double const expected = test_proxy::force(step) + 2.0 * kT / test_proxy::distance(step);
      ok = ok && std::fabs(r.measured[step] - expected) < 1.e-3;
    }
    check("standard variable with timeStepFactor: current force", ok);
  }

  // *** Choice of the measured force through the dependency system

  {
    std::string const mts = with(abf, "timeStepFactor 2");
    std::string const total = with(variable("d", true, "off"), "timeStepFactor 2");
    std::string const standard_mts = with(standard("on"), "timeStepFactor 2");
    std::string const standard_bias = with(abf_standard, "timeStepFactor 2");
    for (bool same_step : {true, false}) {
      std::string const engine = same_step ? ", same-step engine" : ", previous-step engine";
      check("extended variable with multiple time steps: system force sampled" + engine,
            num_samples(run(same_step, with(variable("d", true, "on"), "timeStepFactor 2") + mts)) > 0);
      check("extended variable with multiple time steps: error if total force is sampled" + engine,
            run(same_step, total + mts).error != COLVARS_OK);
      check("extended variable with multiple time steps: total force usable if not sampled" + engine,
            run(same_step, total + "harmonic {\n colvars d\n centers 3.1\n forceConstant 0.1\n"
                " timeStepFactor 2\n}\n").error == COLVARS_OK);
      check("standard variable with multiple time steps: only with current forces" + engine,
            (run(same_step, standard_mts + standard_bias).error == COLVARS_OK) == same_step);
    }
  }

  // The force driving a parameter is needed whether biases use it or not
  // The bias is active at even steps: delete it before step 6 (asleep) or 7 (awake)
  for (bool same_step : {true, false}) for (int last_step : {6, 7}) {
    test_proxy proxy(same_step);
    proxy.cvmodule->read_config_string(parameter(true) + with(abf, "timeStepFactor 2"));
    colvar *cv = (*(proxy.cvmodule->variables()))[0];
    bool ok = proxy.cvmodule->get_error() == COLVARS_OK;
    for (int step = 0; ok && step < 12; step++) {
      if (step == last_step) {
        delete proxy.cvmodule->bias_by_name("b");
        ok = proxy.cvmodule->biases.empty();
      }
      double const value = proxy.parameter;
      ok = ok && proxy.run_step(step) == COLVARS_OK && proxy.send_parameters() == COLVARS_OK &&
        cv->is_enabled(colvardeps::f_cv_total_force_calc) &&
        (step == 0 || close(cv->measured_force().real_value, test_proxy::parameter_force(value)));
    }
    check(std::string("driven parameter: force kept when the bias sleeps, then is deleted while ") +
          (last_step == 6 ? "asleep" : "awake") +
          (same_step ? ", same-step engine" : ", previous-step engine"), ok);
  }

  // The force on an extended coordinate is known even if no bias samples it
  for (bool same_step : {true, false}) {
    for (std::string const &subtract : {"on", "off"}) {
      result const r = run(same_step, variable("d", true, subtract) +
                           "harmonic {\n colvars d\n centers 3.1\n forceConstant 5.0\n}\n");
      bool ok = r.error == COLVARS_OK && r.measured.size() > 2;
      double largest_applied = 0.0;
      for (size_t i = 1; i + 1 < r.measured.size(); i++) {
        ok = ok && close(r.measured[i], r.coupling[i] + (subtract == "on" ? 0.0 : r.applied[i]));
        largest_applied = std::fmax(largest_applied, std::fabs(r.applied[i]));
      }
      check("extended variable without sampling, subtractAppliedForce " + subtract +
            (same_step ? ", same-step engine" : ", previous-step engine"), ok && largest_applied > 0.0);
    }
  }

  {
    // Nested components: gradients only, i.e. extended variables are supported, but not total forces
    auto nested = [](bool extended) {
      return std::string("colvar {\n name d\n width 0.05\n lowerBoundary 0.0\n upperBoundary 1.0\n") +
        (extended ? " extendedLagrangian on\n extendedFluctuation 0.05\n" : "") +
        " linearCombination {\n  coordNum {\n   group1 { atomNumbers 1 }\n   group2 { atomNumbers 2 }\n"
        "   cutoff 3.0\n  }\n }\n}\n";
    };
    for (bool same_step : {true, false}) {
      std::string const engine = same_step ? ", same-step engine" : ", previous-step engine";
      check("nested component, standard variable: error with ABF" + engine,
            run(same_step, nested(false) + abf).error != COLVARS_OK);
      test_proxy proxy(same_step);
      proxy.cvmodule->read_config_string(nested(true) + abf);
      bool ok = proxy.cvmodule->get_error() == COLVARS_OK;
      double largest = 0.0;
      for (int step = 0; ok && step < 10; step++) {
        ok = proxy.run_step(step) == COLVARS_OK;
        for (auto const &f : *(proxy.modify_atom_applied_forces())) largest = std::fmax(largest, f.norm());
      }
      std::ostringstream os;
      if (ok) proxy.cvmodule->bias_by_name("b")->write_state(os);
      result r;
      r.bias_state = os.str();
      check("nested component, extended variable: sampled and biased" + engine,
            ok && largest > 0.0 && num_samples(r) == 9);
    }
  }

  {
    // The bias first tries to sample the current step, which fails: this must not alter the log
    struct : public test_proxy {
      using test_proxy::test_proxy;
      std::string last;
      void log(std::string const &message) override { last = message; }
    } proxy(false);
    proxy.cvmodule->read_config_string(standard("on") + abf_standard);
    proxy.cvmodule->log("message");
    check("log indentation restored after a failed dependency",
          proxy.cvmodule->get_error() == COLVARS_OK && proxy.last.find("message") == 0);
  }

  // Engines that do not provide total forces for step 0 (e.g. LAMMPS)
  for (auto const &method : methods) {
    for (std::string const &subtract : {"on", "off"}) {
      std::string const name = "no total force for step 0, " + method.name + ", subtractAppliedForce " +
        subtract + ": ";
      std::string const config = variable("d", false, subtract) + on(method.bias, "d");
      check(name + "step 0 is sampled if available", num_samples(run(false, config, 30, 0)) == 29);
      check(name + "step 0 is not sampled", num_samples(run(false, config, 30, 1)) == 28);
      std::string const other = standard(subtract) + on(method.bias, "s");
      check(name + "same data if step 0 is out of the grid",
            same_data(run(false, other, 30, 1), run(false, other, 30, 0)));
      std::string const extended = variable("d", true, subtract) + on(method.bias, "d");
      check(name + "same data for an extended variable",
            same_data(run(false, extended, 30, 1), run(false, extended, 30, 0)));
    }
  }

  // Keywords replaced by outputMeasuredForce
  for (std::string const keyword : {"outputTotalForce", "outputSystemForce"}) {
    check(keyword + ": error",
          run(false, with(variable("d", false, "on"), keyword + " on")).error != COLVARS_OK);
  }
  check("outputMeasuredForce: no error",
        run(false, with(variable("d", false, "on"), "outputMeasuredForce on")).error == COLVARS_OK);

  {
    // State files written before subtractAppliedForce was on by default. Write a state with one
    // configuration, change its version stamp, and read it with another one
    // Returns 0 if accepted, 1 if rejected, -1 if the test itself failed
    auto restart = [](bool same_step, std::string const &first, std::string const &second,
                      std::string const &version, bool unformatted = false) {
      std::string state;
      {
        test_proxy proxy(same_step);
        proxy.cvmodule->read_config_string(first);
        for (int step = 0; step < 5; step++) proxy.run_step(step);
        if (unformatted) {
          std::vector<unsigned char> buffer;
          proxy.cvmodule->write_state_buffer(buffer);
          state.assign(buffer.begin(), buffer.end());
        } else {
          std::ostringstream os;
          proxy.cvmodule->write_state(os);
          state = os.str();
        }
        size_t const pos = state.find(proxy.cvmodule->version());
        if (proxy.cvmodule->get_error() || pos == std::string::npos) return -1;
        if (version.size()) state.replace(pos, version.size(), version);
      }
      test_proxy proxy(same_step);
      proxy.cvmodule->read_config_string(second);
      if (proxy.cvmodule->get_error()) return -1;
      if (unformatted) {
        cvm::memory_stream is(state.size(), reinterpret_cast<unsigned char *>(&state[0]));
        proxy.cvmodule->read_state(is);
      } else {
        std::istringstream is(state);
        proxy.cvmodule->read_state(is);
      }
      return proxy.cvmodule->get_error() ? 1 : 0;
    };
    std::string const old = "2026-12-23", current = "";

    for (bool extended : {false, true}) {
      std::string const type = extended ? "extended variable" : "standard variable";
      std::string const set_on = variable("d", extended, "on"), set_off = variable("d", extended, "off");
      std::string not_set = set_on;
      std::string const line = " subtractAppliedForce on\n";
      not_set.erase(not_set.find(line), line.size());
      std::string const walls_d = on(walls, "d");

      for (auto const &method : methods) {
        std::string const bias = on(method.bias, "d"), both = bias + walls_d;
        std::string const other_cv = not_set + standard("on") + bias + on(walls, "s");
        std::string const name = "restart, " + method.name + ", " + type + ": ";
        for (bool unformatted : {false, true}) {
          std::string const format = unformatted ? " (binary)" : "";
          check(name + "old state with another bias rejected" + format,
                restart(false, not_set + both, not_set + both, old, unformatted) == 1);
          check(name + "new state accepted" + format,
                restart(false, not_set + both, not_set + both, current, unformatted) == 0);
          check(name + "old state accepted with subtractAppliedForce off" + format,
                restart(false, set_off + both, set_off + both, old, unformatted) == 0);
        }
        check(name + "old state accepted with subtractAppliedForce on",
              restart(false, set_on + both, set_on + both, old) == 0);
        check(name + "old state accepted without other biases",
              restart(false, not_set + bias, not_set + bias, old) == 0);
        check(name + "old state accepted with a bias on another variable",
              restart(false, other_cv, other_cv, old) == 0);
        check(name + "old state from a same-step engine",
              restart(true, not_set + both, not_set + both, old) == (extended ? 1 : 0));
      }
      check("restart, " + type + ": old state accepted if ABF is a new bias",
            restart(false, not_set + walls_d, not_set + abf + walls_d, old) == 0);
    }
    std::string const driven = parameter(true) + abf + on(walls, "d");
    check("restart, driven parameter: old state accepted", restart(false, driven, driven, old) == 0);
  }

  return failures ? 1 : 0;
}
