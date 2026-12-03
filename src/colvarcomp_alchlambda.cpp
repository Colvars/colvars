// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.


#include <algorithm>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarvalue.h"
#include "colvar.h"
#include "colvarcomp.h"


colvar::external_parameter::external_parameter(colvarmodule *cvmodule_in)
  : colvar::cvc(cvmodule_in)
{
  set_function_type("externalParameter");

  provide(f_cvc_explicit_gradient, false);
  provide(f_cvc_gradient, false); // Cannot apply forces on this CVC
  provide(f_cvc_collect_atom_ids, false);

  provide(f_cvc_inv_gradient); // Projected force is the energy derivative
  provide(f_cvc_Jacobian);     // Zero

  x.type(colvarvalue::type_scalar);
}


int colvar::external_parameter::init(std::string const &conf)
{
  int error_code = cvc::init(conf);
  if (error_code != COLVARS_OK) return error_code;

  if (param_name.empty()) {
    // Generic component: the parameter is chosen by the user
    if (!get_keyval(conf, "parameter", param_name, param_name)) {
      return cvmodule->error("Error: the name of the parameter must be given with the "
                             "\"parameter\" keyword.\n", COLVARS_INPUT_ERROR);
    }
  }

  colvarproxy *proxy = cvmodule->proxy;
  param_index = proxy->request_external_param(param_name);
  if (param_index < 0) {
    return COLVARS_INPUT_ERROR | cvmodule->get_error();
  }

  // Query initial value from back-end; will be overwritten if restarting from a state file
  error_code |= proxy->get_external_param_value(param_index, &x.real_value);
  if (error_code != COLVARS_OK) return error_code;

  cvm::real lower = 0.0, upper = 0.0;
  int const bounds_code = proxy->get_external_param_boundaries(param_index, &lower, &upper);
  if (bounds_code == COLVARS_OK) {
    has_engine_boundaries = true;
    // Intrinsic boundaries, inherited by the parent colvar unless overridden
    init_scalar_boundaries(lower, upper);
  } else if (bounds_code != COLVARS_NOT_IMPLEMENTED) {
    return bounds_code;
  }

  return COLVARS_OK;
}


int colvar::external_parameter::init_driven(colvar &cv)
{
  int error_code = COLVARS_OK;

  if (has_engine_boundaries) {
    cvm::real const tol = colvar_boundaries_tol * cv.width;
    if (require_reflecting_engine_boundaries) {
      // The engine clamps the parameter to its range: the extended coordinate must
      // be reflected at exactly the same boundaries
      if (cv.is_enabled(f_cv_lower_boundary) &&
          cvm::fabs(cv.lower_boundary.real_value - lower_boundary.real_value) > tol) {
        error_code |= cvmodule->error("Error: lowerBoundary " + cvm::to_str(cv.lower_boundary) +
                                      " for " + function_type() +
                                      " differs from the minimum value allowed by the engine, " +
                                      cvm::to_str(lower_boundary) + ".\n",
                                      COLVARS_INPUT_ERROR);
      }
      if (cv.is_enabled(f_cv_upper_boundary) &&
          cvm::fabs(cv.upper_boundary.real_value - upper_boundary.real_value) > tol) {
        error_code |= cvmodule->error("Error: upperBoundary " + cvm::to_str(cv.upper_boundary) +
                                      " for " + function_type() +
                                      " differs from the maximum value allowed by the engine, " +
                                      cvm::to_str(upper_boundary) + ".\n",
                                      COLVARS_INPUT_ERROR);
      }
      if (error_code != COLVARS_OK) return error_code;
      // Use the exact values from the engine, even if the user's were within tolerance
      cv.lower_boundary = lower_boundary;
      cv.upper_boundary = upper_boundary;
      cv.enable(f_cv_lower_boundary);
      cv.enable(f_cv_upper_boundary);
    } else if (check_boundaries_in_range) {
      if (cv.is_enabled(f_cv_lower_boundary) &&
          cv.lower_boundary.real_value < lower_boundary.real_value - tol) {
        error_code |= cvmodule->error("Error: lowerBoundary " + cvm::to_str(cv.lower_boundary) +
                                      " for " + function_type() +
                                      " is below the minimum value allowed by the engine, " +
                                      cvm::to_str(lower_boundary) + ".\n",
                                      COLVARS_INPUT_ERROR);
      }
      if (cv.is_enabled(f_cv_upper_boundary) &&
          cv.upper_boundary.real_value > upper_boundary.real_value + tol) {
        error_code |= cvmodule->error("Error: upperBoundary " + cvm::to_str(cv.upper_boundary) +
                                      " for " + function_type() +
                                      " is above the maximum value allowed by the engine, " +
                                      cvm::to_str(upper_boundary) + ".\n",
                                      COLVARS_INPUT_ERROR);
      }
      if (error_code != COLVARS_OK) return error_code;
    }
  }

  // We need calculation every time step
  // default in Tinker-HP and NAMD2, must be enforced in NAMD3
  // Also checks back-end settings, ie. that alchemy is enabled
  // (in NAMD3: alchType TI, computeEnergies at the right frequency)

  // Forbid MTS until fully implemented
  int const factor = cv.get_time_step_factor();
  if (factor != 1) {
    return cvmodule->error("Error: timeStepFactor > 1 is not yet supported for variables "
                           "based on " + function_type() + ".\n", COLVARS_INPUT_ERROR);
  }
  return cvmodule->proxy->request_driven_external_param(param_index, factor);
}


void colvar::external_parameter::calc_value()
{
  // By default, follow external parameter
  // This might get overwritten by driving extended dynamics
  // (through set_value())
  colvarproxy *proxy = cvmodule->proxy;
  if (proxy->get_external_param_value(param_index, &x.real_value) != COLVARS_OK) return;
  if (proxy->get_external_param_dE(param_index, &ft.real_value) != COLVARS_OK) return;
  ft.real_value *= -1.0; // Convert energy derivative to force
}


void colvar::external_parameter::calc_force_invgrads()
{
  // All the work is done in calc_value()
}


void colvar::external_parameter::calc_Jacobian_derivative()
{
  jd = 0.0;
}


void colvar::external_parameter::apply_force(colvarvalue const & /* force */)
{
  // Forces, if any, are applied in colvar::update_extended_Lagrangian()
}


int colvar::external_parameter::set_value(colvarvalue const &new_value, bool now)
{
  x = new_value;
  colvarproxy *proxy = cvmodule->proxy;
  // Cache value to be communicated to back-end between time steps
  proxy->set_external_param_value(param_index, x.real_value);
  if (now) {
    // If requested (e.g. upon restarting), sync to back-end
    return proxy->send_external_param_value(param_index, x.real_value);
  }
  return COLVARS_OK;
}


colvar::alch_lambda::alch_lambda(colvarmodule *cvmodule_in)
  : colvar::external_parameter(cvmodule_in)
{
  set_function_type("alchLambda");
  param_name = "alchLambda";
  // Backward compatibility: boundaries were never checked against [0:1]
  check_boundaries_in_range = false;
}


void colvar::alch_lambda::calc_value()
{
  external_parameter::calc_value();

  // Include any force due to bias on Flambda
  ft.real_value += cvmodule->proxy->indirect_lambda_biasing_force;
  cvmodule->proxy->indirect_lambda_biasing_force = 0.0;
}


colvar::alch_lambda_elec::alch_lambda_elec(colvarmodule *cvmodule_in)
  : colvar::external_parameter(cvmodule_in)
{
  set_function_type("alchLambdaElec");
  param_name = "alchLambdaElec";
}


colvar::alch_lambda_vdw::alch_lambda_vdw(colvarmodule *cvmodule_in)
  : colvar::external_parameter(cvmodule_in)
{
  set_function_type("alchLambdaVdw");
  param_name = "alchLambdaVdw";
}


colvar::alch_lambda_bond::alch_lambda_bond(colvarmodule *cvmodule_in)
  : colvar::external_parameter(cvmodule_in)
{
  set_function_type("alchLambdaBond");
  param_name = "alchLambdaBond";
}


colvar::temperature_scaling::temperature_scaling(colvarmodule *cvmodule_in)
  : colvar::external_parameter(cvmodule_in)
{
  set_function_type("temperatureScaling");
  param_name = "temperatureScaling";
  // The engine clamps the scaling factor to its allowed range
  require_reflecting_engine_boundaries = true;
}


colvar::tabf_alpha::tabf_alpha(colvarmodule *cvmodule_in)
  : colvar::temperature_scaling(cvmodule_in)
{
}


int colvar::tabf_alpha::init(std::string const &conf)
{
  cvmodule->log("Warning: the tabfAlpha keyword is deprecated, please use temperatureScaling "
                "instead.\n");
  return temperature_scaling::init(conf);
}


colvar::alch_Flambda::alch_Flambda(colvarmodule *cvmodule_in)
  : colvar::cvc(cvmodule_in)
{
  set_function_type("alch_Flambda");

  disable(f_cvc_explicit_gradient);
  disable(f_cvc_gradient);

  x.type(colvarvalue::type_scalar);
}


int colvar::alch_Flambda::init(std::string const &conf)
{
  int error_code = cvc::init(conf);
  if (error_code != COLVARS_OK) return error_code;
  // Lambda whose energy derivative is computed (default: main lambda)
  get_keyval(conf, "parameter", param_name, param_name);
  param_index = cvmodule->proxy->request_external_param(param_name);
  if (param_index < 0) {
    return COLVARS_INPUT_ERROR | cvmodule->get_error();
  }
  return COLVARS_OK;
}


void colvar::alch_Flambda::calc_value()
{
  // Special workflow:
  // at the beginning of the timestep we get a force instead of calculating the value

  // Query initial value from back-end
  if (cvmodule->proxy->get_external_param_dE(param_index, &x.real_value) != COLVARS_OK) return;
  x.real_value *= -1.0; // Energy derivative to force
}


void colvar::alch_Flambda::calc_gradients()
{
}


void colvar::alch_Flambda::apply_force(colvarvalue const &force)
{
  colvarproxy *proxy = cvmodule->proxy;

  if (proxy->get_external_param_id(param_index) != colvarproxy::external_param_alch_lambda) {
    cvmodule->error("Error: biasing forces on alchFLambda are only implemented for the main "
                    "lambda (alchLambda), not for \"" + param_name + "\".\n",
                    COLVARS_NOT_IMPLEMENTED);
    return;
  }

  // Convert force on Flambda to force on dE/dlambda
  cvm::real f = -1.0 * force.real_value;
  // Send scalar force to back-end, which will distribute it onto atoms
  proxy->apply_external_param_dE_force(param_index, f);

  // Propagate force on Flambda to lambda internally
  cvm::real d2E_dlambda2 = 0.0;
  proxy->get_external_param_d2E(param_index, &d2E_dlambda2);

  // This accumulates a force, it needs to be zeroed when taken into account by lambda
  proxy->indirect_lambda_biasing_force += d2E_dlambda2 * f;
}
