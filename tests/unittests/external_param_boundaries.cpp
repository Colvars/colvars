// Tests of the parameters controlled by the engine (externalParameter and derived
// components), using a stub proxy that exposes a temperatureScaling parameter
// (a temperature scaling factor) with boundaries [0.97, 2.03]

#include <algorithm>
#include <iostream>
#include <string>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"
#include "colvarscript.h"
#include "colvar.h"
#include "colvarcomp.h"

namespace {

class param_proxy : public colvarproxy_stub {
public:
  enum { temperature_scaling_id = 10 };
  bool fail_boundaries = false;
  bool no_boundaries = false;
  bool reject_send = false;
  bool reject_frequency = false;
  bool provide_dE = false;
  bool disable_in_this_run = false;
  int boundary_queries = 0;
  int sends = 0;
  /// Current value of the parameter in the "engine"
  cvm::real alpha = 1.0;
  /// Constant energy derivative, pushing alpha towards its upper boundary
  cvm::real const dE_dalpha = -0.005;
  void start_simulation() { b_simulation_running = true; }

  std::vector<std::string> get_available_external_params() const override
  {
    auto names = colvarproxy_stub::get_available_external_params();
    names.push_back("temperatureScaling");
    return names;
  }
  int request_engine_external_param(std::string const &name, std::string *canonical_name,
                                    int *engine_id, bool query_only) override
  {
    // Accept any capitalization, as an engine might
    std::string lower(name);
    std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
    if (lower == "temperaturescaling") {
      if (disable_in_this_run) {
        return query_only ? COLVARS_INPUT_ERROR :
          cvmodule->error("Error: temperature scaling is disabled in this run.",
                          COLVARS_INPUT_ERROR);
      }
      *canonical_name = "temperatureScaling";
      *engine_id = temperature_scaling_id;
      return COLVARS_OK;
    }
    return colvarproxy_stub::request_engine_external_param(name, canonical_name, engine_id,
                                                           query_only);
  }
  int get_external_param_value(int index, cvm::real *value) override
  {
    if (get_external_param_id(index) == temperature_scaling_id) {
      *value = alpha;
      return COLVARS_OK;
    }
    return colvarproxy_stub::get_external_param_value(index, value);
  }
  int get_external_param_boundaries(int index, cvm::real *lower, cvm::real *upper) override
  {
    if (get_external_param_id(index) == temperature_scaling_id) {
      ++boundary_queries;
      if (no_boundaries) return COLVARS_NOT_IMPLEMENTED;
      if (fail_boundaries) {
        return cvmodule->error("Error: cannot query the boundaries.", COLVARS_INPUT_ERROR);
      }
      *lower = 0.97;
      *upper = 2.03;
      return COLVARS_OK;
    }
    return colvarproxy_stub::get_external_param_boundaries(index, lower, upper);
  }
  bool external_param_clamped(int index) const override
  {
    return !no_boundaries && get_external_param_id(index) == temperature_scaling_id;
  }
  int request_driven_external_param(int index, int freq) override
  {
    if (reject_frequency) {
      return cvmodule->error("Error: temperature scaling requires a different energy schedule.",
                             COLVARS_INPUT_ERROR);
    }
    return colvarproxy_stub::request_driven_external_param(index, freq);
  }
  int send_external_param_value(int index, cvm::real value) override
  {
    if (get_external_param_id(index) == temperature_scaling_id) {
      ++sends;
      if (reject_send) {
        return cvmodule->error("Error: the engine rejected the new value.",
                               COLVARS_NOT_IMPLEMENTED);
      }
      alpha = value;
      return COLVARS_OK;
    }
    return colvarproxy_stub::send_external_param_value(index, value);
  }
  int get_external_param_dE(int index, cvm::real *dE) override
  {
    if (provide_dE && get_external_param_id(index) == temperature_scaling_id) {
      *dE = dE_dalpha;
      return COLVARS_OK;
    }
    return colvarproxy_stub::get_external_param_dE(index, dE);
  }
};

bool reported_once(colvarproxy &proxy, std::string const &message)
{
  auto const &errors = proxy.get_error_msgs();
  auto const first = errors.find(message);
  return first != std::string::npos && errors.find(message, first + 1) == std::string::npos;
}

int failures = 0;

void report(bool ok, std::string const &name)
{
  std::cout << (ok ? "PASS " : "FAIL ") << name << '\n';
  failures += !ok;
}

std::string const driven_alpha =
  "colvar {\n name a\n width 0.01\n temperatureScaling {}\n"
  " extendedLagrangian on\n extendedMass 1\n}\n";

std::string const static_alpha =
  "colvar {\n name a\n width 0.01\n temperatureScaling {}\n}\n";

void check_estimators(std::string const &name, std::string const &alpha, bool mixed,
                      std::string const &options, std::string const &error = "")
{
  param_proxy proxy;
  proxy.set_unit_system("real", false);
  std::string conf = alpha;
  if (mixed) {
    conf += "colvar {\n name d\n distance {\n group1 { atomNumbers 1 }\n group2 { atomNumbers 2 }\n }\n"
            " upperBoundary 10\n extendedLagrangian on\n extendedTemp 300\n extendedFluctuation 1\n}\n";
  }
  conf += std::string("abf {\n colvars a") + (mixed ? " d" : "") +
    "\n applyBias off\n updateBias off\n" + options + "\n}\n";
  int const rc = proxy.cvmodule->read_config_string(conf);
  report(error.empty() ? rc == COLVARS_OK : ((rc & COLVARS_INPUT_ERROR) && reported_once(proxy, error)),
         name);
}

void check_case(std::string const &name, std::string const &options,
                std::string const &expected_error = "", bool hard = true,
                std::string const &components = "temperatureScaling {}",
                bool intrinsic = true, cvm::real lower = 0.97,
                cvm::real upper = 2.03)
{
  param_proxy proxy;
  proxy.set_unit_system("real", false);
  int const result = proxy.cvmodule->read_config_string(
    "colvar {\n name alpha\n width 0.01\n" + options + "\n" + components + "\n}\n");
  bool const success = expected_error.empty();
  bool ok = (result == COLVARS_OK) == success;
  if (!success) {
    ok = ok && (result & COLVARS_INPUT_ERROR) &&
      proxy.get_error_msgs().find(expected_error) != std::string::npos;
  }
  if (success && result == COLVARS_OK) {
    colvar *cv = proxy.cvmodule->colvar_by_name("alpha");
    ok = ok && cv &&
      cv->is_enabled(colvardeps::f_cv_lower_boundary) == intrinsic &&
      cv->is_enabled(colvardeps::f_cv_upper_boundary) == intrinsic &&
      cv->is_enabled(colvardeps::f_cv_hard_lower_boundary) == hard &&
      cv->is_enabled(colvardeps::f_cv_hard_upper_boundary) == hard;
    if (cv && intrinsic) {
      ok = ok && cv->lower_boundary.real_value == lower && cv->upper_boundary.real_value == upper;
      if (components == "temperatureScaling {}") ok = ok && proxy.boundary_queries == 1;
    }
  }
  report(ok, name);
}

} // namespace


int main()
{
  std::string const on = "hardLowerBoundary on\nhardUpperBoundary on\n";
  check_case("both omitted, hard on", on);
  check_case("lower omitted", on + "upperBoundary 2.03\n");
  check_case("upper omitted", on + "lowerBoundary 0.97\n");
  check_case("intrinsic hard defaults", "");
  check_case("explicit matching", "lowerBoundary 0.97\nupperBoundary 2.03\n");
  check_case("within tolerance uses exact limits", "lowerBoundary 0.9700000000005\n");
  check_case("conflicting lower", "lowerBoundary 0.98\n",
             "lowerBoundary 0.98 for temperatureScaling differs from the minimum value "
             "allowed by the engine, 0.97");
  check_case("conflicting upper", "upperBoundary 2.02\n",
             "upperBoundary 2.02 for temperatureScaling differs from the maximum value "
             "allowed by the engine, 2.03");
  check_case("explicit soft boundaries", "hardLowerBoundary off\nhardUpperBoundary off\n", "", false);
  check_case("generic keyword", "", "", true, "externalParameter {\n parameter temperatureScaling\n}");
  check_case("scaled component has no intrinsic boundaries", "", "", false,
             "temperatureScaling {\n componentCoeff 2\n}", false);
  check_case("nonlinear component has no intrinsic boundaries", "", "", false,
             "temperatureScaling {\n componentExp 2\n}", false);
  check_case("multiple components have no intrinsic boundaries", "", "", false,
             "temperatureScaling {}\ntemperatureScaling {}", false);
  check_case("other bounded component", "", "", true,
             "angle {\n group1 { atomNumbers 1 }\n group2 { atomNumbers 2 }\n group3 { atomNumbers 3 }\n}",
             true, 0.0, 180.0);
  check_case("generic keyword without parameter", "",
             "the name of the parameter must be given", true, "externalParameter {}");
  check_case("unknown parameter", "", "\"foo\" is not available in this build", true,
             "externalParameter {\n parameter foo\n}");
  check_case("unknown parameter lists available ones", "",
             "\"foo\" is not available in this build; supported parameters: alchLambda, temperatureScaling.", true,
             "externalParameter {\n parameter foo\n}");

  // Different spellings of the same parameter share one index
  {
    param_proxy proxy;
    int const i1 = proxy.request_external_param("temperatureScaling");
    int const i2 = proxy.request_external_param("TemperatureScaling");
    report(i1 >= 0 && i1 == i2 && proxy.num_external_params() == 1 &&
           proxy.get_external_param_name(i2) == "temperatureScaling",
           "canonical parameter names");
  }

  // List of supported parameters, and queries that raise no error
  {
    param_proxy proxy;
    auto const names = proxy.get_available_external_params();
    bool ok = names.size() == 2 && names[0] == "alchLambda" && names[1] == "temperatureScaling";
    ok = ok && proxy.is_external_param_usable("temperatureScaling") &&
      !proxy.is_external_param_usable("foo");
    proxy.disable_in_this_run = true;
    ok = ok && !proxy.is_external_param_usable("temperatureScaling");
    ok = ok && proxy.cvmodule->get_error() == COLVARS_OK && proxy.get_error_msgs().empty() &&
      proxy.num_external_params() == 0;
    unsigned char cmd[] = "cv", sub[] = "listexternalparams";
    unsigned char *args[] = {cmd, sub};
    ok = ok && proxy.script->run(2, args) == COLVARS_OK &&
      proxy.script->str_result() == "alchLambda temperatureScaling";
    report(ok, "list and query parameters");
  }
  {
    param_proxy proxy;
    proxy.disable_in_this_run = true;
    int const rc = proxy.cvmodule->read_config_string(static_alpha);
    report((rc & COLVARS_INPUT_ERROR) && reported_once(proxy, "disabled in this run") &&
           proxy.get_error_msgs().find("supported parameters") == std::string::npos,
           "known parameter unusable in this run");
  }

  // Reflecting boundaries are required when driving temperatureScaling
  {
    param_proxy proxy;
    int rc = proxy.cvmodule->read_config_string(driven_alpha);
    colvar *cv = proxy.cvmodule->colvar_by_name("a");
    report(rc == COLVARS_OK && cv &&
           cv->is_enabled(colvardeps::f_cv_reflecting_lower_boundary) &&
           cv->is_enabled(colvardeps::f_cv_reflecting_upper_boundary),
           "reflecting boundaries by default");
    report(cv && cv->is_enabled(colvardeps::f_cv_total_force_calc) && !proxy.total_forces_enabled(),
           "no request for atomic total forces");
  }
  {
    param_proxy proxy;
    int rc = proxy.cvmodule->read_config_string(
      "colvar {\n name a\n width 0.01\n externalParameter {\n parameter temperatureScaling\n }\n"
      " extendedLagrangian on\n extendedMass 1\n}\n");
    colvar *cv = proxy.cvmodule->colvar_by_name("a");
    report(rc == COLVARS_OK && cv &&
           cv->is_enabled(colvardeps::f_cv_reflecting_lower_boundary) &&
           cv->is_enabled(colvardeps::f_cv_reflecting_upper_boundary),
           "reflecting boundaries by default, generic keyword");
  }
  {
    param_proxy proxy;
    int rc = proxy.cvmodule->read_config_string(
      "colvar {\n name a\n width 0.01\n temperatureScaling {}\n"
      " extendedLagrangian on\n extendedMass 1\n reflectingUpperBoundary off\n}\n");
    report((rc & COLVARS_INPUT_ERROR) &&
           reported_once(proxy, "requires reflectingLowerBoundary and reflectingUpperBoundary"),
           "reflecting boundaries required");
  }

  // If the engine has no range for temperatureScaling, the user must define it to drive the parameter
  {
    std::string const both = "lowerBoundary 1\nupperBoundary 2\n";
    struct { char const *name, *options, *error; } const cases[] = {
      {"user boundaries", both.c_str(), ""},
      {"no boundaries", "", "requires lowerBoundary and upperBoundary, both positive"},
      {"no upper boundary", "lowerBoundary 1\n", "requires lowerBoundary and upperBoundary, both positive"},
      {"zero lower boundary", "lowerBoundary 0\nupperBoundary 2\n",
       "requires lowerBoundary and upperBoundary, both positive"},
      {"reflection disabled", "lowerBoundary 1\nupperBoundary 2\nreflectingLowerBoundary off\n",
       "requires reflectingLowerBoundary and reflectingUpperBoundary"},
    };
    for (auto const &c : cases) {
      param_proxy proxy;
      proxy.no_boundaries = true;
      int const rc = proxy.cvmodule->read_config_string(
        std::string("colvar {\n name a\n width 0.01\n temperatureScaling {}\n extendedLagrangian on\n"
                    " extendedMass 1\n") + c.options + "}\n");
      std::string const error(c.error);
      bool ok = false;
      if (error.empty()) {
        colvar *cv = proxy.cvmodule->colvar_by_name("a");
        ok = rc == COLVARS_OK && cv &&
          cv->is_enabled(colvardeps::f_cv_reflecting_lower_boundary) &&
          cv->is_enabled(colvardeps::f_cv_reflecting_upper_boundary) &&
          cv->lower_boundary.real_value == 1.0 && cv->upper_boundary.real_value == 2.0;
      } else {
        ok = (rc & COLVARS_INPUT_ERROR) && reported_once(proxy, error);
      }
      report(ok, std::string("no engine range: ") + c.name);
    }
    param_proxy proxy;
    proxy.no_boundaries = true;
    report(proxy.cvmodule->read_config_string(static_alpha) == COLVARS_OK,
           "no engine range: following needs no boundaries");
  }

  // UI and CZAR estimators assume a constant temperature
  check_estimators("estimators: default", driven_alpha, false, "");
  check_estimators("estimators: UI with driven alpha", driven_alpha, false, "UIestimator on",
                   "the UIestimator assumes a constant temperature");
  check_estimators("estimators: CZAR with driven alpha", driven_alpha, false, "CZARestimator on",
                   "the CZARestimator assumes a constant temperature");
  check_estimators("estimators: eABF with driven alpha (CZAR on by default)", driven_alpha, true, "",
                   "the CZARestimator assumes a constant temperature");
  check_estimators("estimators: eABF with driven alpha, estimators off", driven_alpha, true,
                   "CZARestimator off\nUIestimator off");
  check_estimators("estimators: eABF with constant alpha", static_alpha, true, "");

  // Engine without the parameter
  {
    colvarproxy_stub proxy;
    int const rc = proxy.cvmodule->read_config_string(static_alpha);
    report((rc & COLVARS_INPUT_ERROR) &&
           reported_once(proxy, "\"temperatureScaling\" is not available in this build"),
           "unsupported proxy");
  }

  // Errors at run time, restart and deferred sending of new values
  {
    param_proxy proxy;
    int rc = proxy.cvmodule->read_config_string(driven_alpha);
    colvar *cv = proxy.cvmodule->colvar_by_name("a");
    bool ok = rc == COLVARS_OK && cv;
    if (ok) {
      std::string const dE_error = "cannot get the energy derivative with respect to parameter";
      rc = proxy.cvmodule->calc(); // proxy supplies the value, but not the energy derivative
      ok = (rc & COLVARS_NOT_IMPLEMENTED) && reported_once(proxy, dE_error);
      proxy.cvmodule->clear_error();
      proxy.clear_error_msgs();
      proxy.start_simulation();
      unsigned char cmd[] = "cv", sub[] = "colvar", name[] = "a", update[] = "update";
      unsigned char *args[] = {cmd, sub, name, update};
      cvm::real const before = cv->value().real_value;
      rc = proxy.script->run(4, args);
      ok = ok && rc != COLVARS_OK && reported_once(proxy, dE_error) &&
        cv->value().real_value == before && proxy.end_of_step() == COLVARS_OK && proxy.sends == 0;
      proxy.cvmodule->clear_error();
      proxy.clear_error_msgs();
      proxy.reject_send = true;
      rc = cv->set_state_params("x 1\nextended_x 2.5\nextended_v 1\n");
      ok = ok && (rc & COLVARS_NOT_IMPLEMENTED) && reported_once(proxy, "rejected the new value");
      // The restart value was reflected into the boundaries
      ok = ok && cvm::fabs(cv->value().real_value - (2.03 - (2.5 - 2.03))) < 1.0e-12;
      proxy.cvmodule->clear_error();
      proxy.clear_error_msgs();
      proxy.reject_send = false;
      ok = ok && proxy.end_of_step() == COLVARS_OK && proxy.sends == 2; // retry
      ok = ok && proxy.end_of_step() == COLVARS_OK && proxy.sends == 2; // nothing left to send
      proxy.set_external_param_value(0, 1.2);
      proxy.reject_send = true;
      ok = ok && (proxy.end_of_step() & COLVARS_NOT_IMPLEMENTED) &&
        reported_once(proxy, "rejected the new value");
    }
    report(ok, "runtime read, restart and deferred send");
  }

  // Extended dynamics of the parameter under a constant force (without friction):
  // it bounces on the upper boundary, and the engine follows it
  {
    param_proxy proxy;
    proxy.provide_dE = true;
    int rc = proxy.cvmodule->read_config_string(
      "colvar {\n name a\n width 0.01\n temperatureScaling {}\n"
      " extendedLagrangian on\n extendedMass 1\n extendedLangevinDamping 0\n}\n");
    colvar *cv = proxy.cvmodule->colvar_by_name("a");
    bool ok = rc == COLVARS_OK && cv;
    proxy.start_simulation();
    int n_reflections = 0;
    cvm::real prev_alpha = proxy.alpha, prev_delta = 0.0;
    for (int step = 0; ok && step < 500; step++) {
      ok = ok && proxy.cvmodule->calc() == COLVARS_OK; // includes proxy.end_of_step()
      // The colvar reads the value sent to the engine at the end of the previous step
      ok = ok && cvm::fabs(cv->value().real_value - prev_alpha) < 1.0e-12;
      ok = ok && proxy.alpha >= 0.97 && proxy.alpha <= 2.03;
      cvm::real const delta = proxy.alpha - prev_alpha;
      if (prev_delta > 0.0 && delta < 0.0) n_reflections++;
      prev_delta = delta;
      prev_alpha = proxy.alpha;
      proxy.cvmodule->it++;
    }
    report(ok && n_reflections > 2, "extended dynamics with reflections (" +
           cvm::to_str(n_reflections) + " reflections)");
  }

  // Keep the engine's diagnostic about its settings
  {
    param_proxy proxy;
    proxy.reject_frequency = true;
    int const rc = proxy.cvmodule->read_config_string(static_alpha);
    report((rc & COLVARS_INPUT_ERROR) && reported_once(proxy, "different energy schedule"),
           "engine settings error");
  }

  // A failed query of the boundaries must not leave intrinsic boundaries behind
  {
    param_proxy proxy;
    proxy.fail_boundaries = true;
    colvar::external_parameter component(proxy.cvmodule, "temperatureScaling");
    int const result = component.init("");
    report(result != COLVARS_OK && proxy.boundary_queries == 1 &&
           reported_once(proxy, "cannot query the boundaries") &&
           !component.is_enabled(colvardeps::f_cvc_lower_boundary) &&
           !component.is_enabled(colvardeps::f_cvc_upper_boundary),
           "engine query failure");
  }

  return failures ? 1 : 0;
}
