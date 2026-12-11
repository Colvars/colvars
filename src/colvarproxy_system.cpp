// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#include <algorithm>
#include <cctype>

#include "colvarmodule.h"
#include "colvartypes.h"
#include "colvarproxy.h"


int colvarproxy::set_unit_system(std::string const & /* units */,
                                        bool /* check_only */)
{
  return COLVARS_NOT_IMPLEMENTED;
}


int colvarproxy::set_target_temperature(cvm::real T)
{
  target_temperature_ = T;
  return COLVARS_OK;
}


int colvarproxy::set_integration_timestep(cvm::real dt)
{
  timestep_ = dt;
  return COLVARS_OK;
}

int colvarproxy::set_time_step_factor(int fact)
{
  time_step_factor_ = fact;
  return COLVARS_OK;
}

cvm::real colvarproxy::rand_gaussian()
{
  // TODO define, document and implement a user method to set the value of this
  return 0.0;
}


void colvarproxy::add_energy(cvm::real /* energy */) {}


void colvarproxy::request_total_force(bool yesno)
{
  if (yesno == true)
    cvm::error_static(cvmodule, "Error: total forces are currently not implemented.\n",
               COLVARS_NOT_IMPLEMENTED);
}


bool colvarproxy::total_forces_enabled() const
{
  return false;
}


bool colvarproxy::total_forces_same_step() const
{
  return false;
}


cvm::rvector colvarproxy::position_distance(cvm::atom_pos const &pos1,
                                                   cvm::atom_pos const &pos2) const
{
  return boundaries_.position_distance(pos1, pos2);
}


int colvarproxy::get_molid(int &)
{
  cvm::error_static(cvmodule, "Error: only VMD allows the use of multiple \"molecules\", "
             "i.e. multiple molecular systems.", COLVARS_NOT_IMPLEMENTED);
  return -1;
}


int colvarproxy::get_alch_lambda(cvm::real * /* lambda */)
{
  return cvm::error_static(cvmodule, "Error in get_alch_lambda: alchemical lambda dynamics is not supported by this build.",
    COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::request_external_param(std::string const &name)
{
  for (size_t i = 0; i < external_params_names.size(); i++) {
    if (external_params_names[i] == name) {
      external_params_refcount[i] += 1;
      return static_cast<int>(i);
    }
  }
  std::string canonical_name(name);
  int engine_id = -1;

  // If the name is unknown, report it with the list of supported names (in a single
  // message, because some engines stop at the first error); otherwise, let the
  // engine explain why the parameter is not usable
  if (request_engine_external_param(name, &canonical_name, &engine_id, true) != COLVARS_OK) {
    auto const lowercase = [](std::string str) {
      std::transform(str.begin(), str.end(), str.begin(),
                     [](unsigned char c) { return std::tolower(c); });
      return str;
    };
    auto const available = get_available_external_params();
    bool known = false;
    std::string list;
    for (auto const &a : available) {
      if (lowercase(a) == lowercase(name)) known = true;
      list += (list.empty() ? "" : ", ") + a;
    }
    if (!known) {
      cvmodule->error("Error: the parameter \"" + name + "\" is not available in this build; "
                      "supported parameters: " + (list.empty() ? std::string("none") : list) +
                      ".\n", COLVARS_INPUT_ERROR);
      return -1;
    }
  }

  if (request_engine_external_param(name, &canonical_name, &engine_id) != COLVARS_OK) {
    return -1;
  }
  for (size_t i = 0; i < external_params_names.size(); i++) {
    if (external_params_names[i] == canonical_name) {
      // Same parameter, spelled differently
      external_params_refcount[i] += 1;
      return static_cast<int>(i);
    }
  }
  external_params_names.push_back(canonical_name);
  external_params_ids.push_back(engine_id);
  external_params_refcount.push_back(1);
  external_params_new_values.push_back(0.0);
  external_params_changed.push_back(false);
  return static_cast<int>(external_params_names.size() - 1);
}


std::vector<std::string> colvarproxy::get_available_external_params() const
{
  return { "alchLambda" };
}


bool colvarproxy::is_external_param_usable(std::string const &name)
{
  std::string canonical_name(name);
  int engine_id = -1;
  return request_engine_external_param(name, &canonical_name, &engine_id, true) == COLVARS_OK;
}


int colvarproxy::request_engine_external_param(std::string const &name,
                                               std::string *canonical_name, int *engine_id,
                                               bool query_only)
{
  if (name == "alchLambda") {
    *canonical_name = name;
    *engine_id = external_param_alch_lambda;
    return COLVARS_OK;
  }
  if (query_only) return COLVARS_NOT_IMPLEMENTED;
  return cvmodule->error("Error: the parameter \"" + name +
                         "\" is not available in this build.\n", COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::clear_external_param(int index)
{
  if (index < 0 || static_cast<size_t>(index) >= external_params_names.size()) {
    return COLVARS_BUG_ERROR;
  }
  if (external_params_refcount[index] > 0) {
    external_params_refcount[index] -= 1;
  }
  return COLVARS_OK;
}


int colvarproxy::reset_external_params()
{
  external_params_names.clear();
  external_params_ids.clear();
  external_params_refcount.clear();
  external_params_new_values.clear();
  external_params_changed.clear();
  return COLVARS_OK;
}


int colvarproxy::get_external_param_value(int index, cvm::real *value)
{
  if (external_params_ids[index] == external_param_alch_lambda) {
    return get_alch_lambda(value);
  }
  return cvmodule->error("Error: cannot get the value of parameter \"" +
                         external_params_names[index] + "\".\n", COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::get_external_param_boundaries(int index, cvm::real *lower, cvm::real *upper)
{
  if (external_params_ids[index] == external_param_alch_lambda) {
    *lower = 0.0;
    *upper = 1.0;
    return COLVARS_OK;
  }
  return COLVARS_NOT_IMPLEMENTED;
}


int colvarproxy::request_driven_external_param(int index, int freq)
{
  if (external_params_ids[index] == external_param_alch_lambda) {
    return request_alch_energy_freq(freq);
  }
  return COLVARS_OK;
}


void colvarproxy::set_external_param_value(int index, cvm::real value)
{
  external_params_new_values[index] = value;
  external_params_changed[index] = true;
}


int colvarproxy::send_external_param_value(int index, cvm::real value)
{
  if (external_params_ids[index] == external_param_alch_lambda) {
    cached_alch_lambda = value;
    return send_alch_lambda();
  }
  return cvmodule->error("Error: cannot set the value of parameter \"" +
                         external_params_names[index] + "\".\n", COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::send_cached_external_params()
{
  int error_code = COLVARS_OK;
  for (size_t i = 0; i < external_params_names.size(); i++) {
    if (external_params_changed[i]) {
      error_code |= send_external_param_value(i, external_params_new_values[i]);
      external_params_changed[i] = false;
    }
  }
  return error_code;
}


int colvarproxy::get_external_param_dE(int index, cvm::real *dE_dparam)
{
  if (external_params_ids[index] == external_param_alch_lambda) {
    return get_dE_dlambda(dE_dparam);
  }
  return cvmodule->error("Error: cannot get the energy derivative with respect to parameter \"" +
                         external_params_names[index] + "\".\n", COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::apply_external_param_dE_force(int index, cvm::real force)
{
  if (external_params_ids[index] == external_param_alch_lambda) {
    return apply_force_dE_dlambda(&force);
  }
  return cvmodule->error("Error: cannot apply a force on the energy derivative with respect to "
                         "parameter \"" + external_params_names[index] + "\".\n",
                         COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::get_external_param_d2E(int index, cvm::real *d2E_dparam2)
{
  if (external_params_ids[index] == external_param_alch_lambda) {
    return get_d2E_dlambda2(d2E_dparam2);
  }
  return cvmodule->error("Error: cannot get the second energy derivative with respect to "
                         "parameter \"" + external_params_names[index] + "\".\n",
                         COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::send_alch_lambda()
{
  return cvm::error_static(cvmodule, "Error in send_alch_lambda: alchemical lambda dynamics is not supported by this build.",
    COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::get_dE_dlambda(cvm::real * /* force */)
{
  return cvm::error_static(cvmodule, "Error in get_dE_dlambda: alchemical lambda dynamics is not supported by this build.",
    COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::apply_force_dE_dlambda(cvm::real* /* force */)
{
  return cvm::error_static(cvmodule, "Error in apply_force_dE_dlambda: function is not implemented by this build.",
    COLVARS_NOT_IMPLEMENTED);
}


int colvarproxy::get_d2E_dlambda2(cvm::real*)
{
  return cvm::error_static(cvmodule, "Error in get_d2E_dlambda2: function is not implemented by this build.",
    COLVARS_NOT_IMPLEMENTED);
}
