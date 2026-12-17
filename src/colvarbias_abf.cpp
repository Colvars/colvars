// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#include <iostream>

#include "colvarmodule.h"
#include "colvar.h"
#include "colvarcomp.h"
#include "colvarbias_abf.h"
#include "colvars_memstream.h"

colvarbias_abf::colvarbias_abf(colvarmodule *cvmodule_in, char const *key)
  : colvardeps(colvardeps::object_t::colvarbias, cvmodule_in), colvarbias(cvmodule_in, key),
    b_UI_estimator(false),
    b_CZAR_estimator(false),
    pabf_freq(0),
    system_force(NULL)
{
}


int colvarbias_abf::init(std::string const &conf)
{
  colvarproxy *proxy = cvmodule->proxy;

  int err = colvarbias::init(conf);
  if (err != COLVARS_OK) {
    return err;
  }
  cvmodule->cite_feature("ABF colvar bias implementation");

  enable(f_cvb_scalar_variables);
  enable(f_cvb_calc_pmf);

  if ((proxy->target_temperature() == 0.0) && proxy->simulation_running()) {
    cvmodule->log("WARNING: ABF should not be run without a thermostat or at 0 Kelvin!\n");
  }

  // ************* parsing general ABF options ***********************

  get_keyval_feature(this, conf, "applyBias", f_cvb_apply_force, true);
  if (!is_enabled(f_cvb_apply_force)){
    cvmodule->log("WARNING: ABF biases will *not* be applied!\n");
  }

  get_keyval(conf, "hideJacobian", hide_Jacobian, false);
  if (hide_Jacobian) {
    cvmodule->log("Jacobian (geometric) forces will be handled internally.\n");
  } else {
    cvmodule->log("Jacobian (geometric) forces will be included in reported free energy gradients.\n");
  }

  get_keyval(conf, "DXhistory", history_saved_as_dx,false);
  full_samples = 200;
  get_keyval(conf, "fullSamples", full_samples, full_samples);
  get_keyval(conf, "minSamples", min_samples, full_samples / 2);

  if (full_samples <= 1 ) {
    full_samples = 1;
    min_samples = 0;
  }
  if (min_samples >= full_samples) {
    return cvmodule->error("Error: minSamples must be lower than fullSamples\n");
  }

  get_keyval(conf, "inputPrefix",  input_prefix, std::vector<std::string>());

  history_last_step = -1;
  get_keyval(conf, "historyFreq", history_freq, 0);
  if (history_freq != 0) {
    if (output_freq == 0) {
      cvmodule->error("Error: historyFreq cannot be non-zero when outputFreq is zero.\n",
                 COLVARS_INPUT_ERROR);
    } else {
      if ((history_freq % output_freq) != 0) {
        cvmodule->error("Error: historyFreq must be a multiple of outputFreq.\n",
                   COLVARS_INPUT_ERROR);
      }
    }
  }

  // shared ABF
  get_keyval(conf, "shared", shared_on, false);
  if (shared_on) {
    cvmodule->cite_feature("Multiple-walker ABF implementation");
    cvmodule->cite_feature("Updated multiple-walker ABF implementation");

    // If shared_freq is not set, we default to output_freq
    get_keyval(conf, "sharedFreq", shared_freq, output_freq);
    if ( shared_freq && output_freq % shared_freq ) {
      return cvmodule->error("Error: outputFreq must be a multiple of sharedFreq.\n");
    }
    if ( shared_freq && shared_freq % time_step_factor ) {
      return cvmodule->error("Error: sharedFreq must be a multiple of timeStepFactor.\n");
    }
  }

  // ************* checking the associated colvars *******************

  if (num_variables() == 0) {
    return cvmodule->error("Error: no collective variables specified for the ABF bias.\n");
  }

  size_t i;
  // Name of a variable driving temperatureScaling, if any
  std::string temperature_scaling_cv;
  for (i = 0; i < num_variables(); i++) {

    if (colvars[i]->value().type() != colvarvalue::type_scalar) {
      return cvmodule->error("Error: ABF bias can only use scalar-type variables.\n");
    }
    colvars[i]->enable(f_cv_grid); // Could be a child dependency of a f_cvb_use_grids feature
    if (hide_Jacobian) {
      colvars[i]->enable(f_cv_hide_Jacobian);
    }

    if (colvars[i]->is_enabled(f_cv_external) &&
        colvars[i]->is_enabled(f_cv_extended_Lagrangian)) {
      auto const *param =
        dynamic_cast<colvar::external_parameter const *>(colvars[i]->get_cvcs()[0].get());
      if (param && param->get_param_name() == "temperatureScaling") {
        temperature_scaling_cv = colvars[i]->name;
      }
    }

    // If any colvar is extended-system (restrained, not driven external param), we are running eABF
    if (colvars[i]->is_enabled(f_cv_extended_Lagrangian)
        && !colvars[i]->is_enabled(f_cv_external)) {
      enable(f_cvb_extended);
    }

    if (!colvars[i]->is_enabled(f_cv_total_force_current_step)) {
      // If any colvar does not have current-step total force, then
      // we can't do step 0 data
      provide(f_cvb_step_zero_data, false);
      // This ABF implementation assumes that the total force available at one time step (where ABF
      // runs) is that from the previous timestep where ABF ran So we cannot do MTS with a different
      // factor than the global proxy MTS factor (That would require the colvar to update its total
      // force at a time step where it doesn't run or to remember its value from the timestep when
      // the total force is collected)
      if (time_step_factor != cvmodule->proxy->time_step_factor()) {
        return cvmodule->error(
            "ABF cannot use timeStepFactor == " + cvm::to_str(time_step_factor) +
            " because the MD engine is sharing total forces every " +
            cvm::to_str(cvmodule->proxy->time_step_factor()) + " steps; therefore, the colvar " +
            colvars[i]->description +
            " cannot provide total-force estimates for the timestep when ABF runs");
      }
    }

    // Here we could check for orthogonality of the Cartesian coordinates
    // and make it just a warning if some parameter is set?
  }

  if (is_enabled(f_cvb_extended) || !temperature_scaling_cv.empty()) {
    get_keyval(conf, "UIestimator", b_UI_estimator, false);
    get_keyval(conf, "CZARestimator", b_CZAR_estimator, is_enabled(f_cvb_extended));
    if (!temperature_scaling_cv.empty() && (b_UI_estimator || b_CZAR_estimator)) {
      // Rejected even if no variable is extended-system, to catch explicit requests
      return cvmodule->error("Error: the " +
                             std::string(b_UI_estimator ? "UIestimator" : "CZARestimator") +
                             " assumes a constant temperature, and cannot be used while "
                             "the variable \"" + temperature_scaling_cv +
                             "\" drives temperatureScaling dynamically.\n",
                             COLVARS_INPUT_ERROR);
    }
  }

  get_keyval(conf, "updateBias",  update_bias, true);
  if (update_bias) {
    enable(f_cvb_history_dependent);
    enable(f_cvb_get_total_force);
  } else {
    cvmodule->log("WARNING: ABF biases will *not* be updated!\n");
  }

  if (is_enabled(f_cvb_extended)) {
    cvmodule->cite_feature("eABF implementation");
  } else {
    cvmodule->cite_feature("Internal-forces free energy estimator");
  }

  if (get_keyval(conf, "maxForce", max_force)) {
    if (max_force.size() != num_variables()) {
      cvmodule->error("Error: Number of parameters to maxForce does not match number of colvars.");
    }
    for (i = 0; i < num_variables(); i++) {
      if (max_force[i] < 0.0) {
        cvmodule->error("Error: maxForce should be non-negative.");
        return COLVARS_ERROR;
      }
    }
    cap_force = true;
  } else {
    cap_force = false;
  }

  bin.assign(num_variables(), 0);
  position.assign(num_variables(), 0);
  force_bin.assign(num_variables(), 0);
  force_position.assign(num_variables(), 0);
  system_force = new cvm::real [num_variables()];

  // Construct empty grids based on the colvars
  if (cvm::debug()) {
    cvmodule->log("Allocating count and free energy gradient grids.\n");
  }

  {
    /// Optional custom configuration string for grid parameters
    std::string grid_conf;
    key_lookup(conf, "grid", &grid_conf);
    get_keyval(conf, "KernelReductionSpeed", kernel_reduction_speed, 1.);
    if (get_keyval(conf, "smoothing", smoothing) && smoothing > 0.0) {
      // Doing smoothed ABF
      weights.reset(new colvar_grid_scalar(cvmodule, colvars, grid_conf));
      gradients.reset(new colvar_grid_gradient(cvmodule, colvars, weights));
      weights->has_parent_data = true;
    } else {
      smoothing = 0;
      // Doing standard discretized ABF
      samples.reset(new colvar_grid_count(cvmodule, colvars, grid_conf));
      gradients.reset(new colvar_grid_gradient(cvmodule, colvars, samples)); // Also use samples as template for sizes
      samples->has_parent_data = true;
    }

  }

  gradients->full_samples = full_samples;
  gradients->min_samples = min_samples;

  if (shared_on) {
    if (!smoothing) {
      local_samples.reset(new colvar_grid_count(cvmodule, colvars, samples));
      local_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, local_samples));
    }
    else {
      local_weights.reset(new colvar_grid_scalar(cvmodule, colvars, weights));
      local_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, local_weights));
    }

  }

  // Data for eABF z-based estimator
  if (is_enabled(f_cvb_extended)) {
    if ( b_CZAR_estimator ) {
      cvmodule->cite_feature("CZAR eABF estimator");
    }
    // CZAR output files for stratified eABF
    get_keyval(conf, "writeCZARwindowFile", b_czar_window_file, false,
               colvarparse::parse_silent);

    z_bin.assign(num_variables(), 0);
    z_position.assign(num_variables(), 0);
    if (smoothing) {
      z_weights.reset(new colvar_grid_scalar(cvmodule, colvars, weights));
      z_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, z_weights));
      z_weights->request_actual_value();
    } else {
      z_samples.reset(new colvar_grid_count(cvmodule, colvars, samples));
      z_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, z_samples));
      z_samples->request_actual_value();
    }

    z_gradients->request_actual_value();
    if (smoothing) {
      czar_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, z_weights));
    } else {
      czar_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, z_samples));
    }
    z_gradients->full_samples = full_samples;
    z_gradients->min_samples = min_samples;
  }

  get_keyval(conf, "integrate", b_integrate, num_variables() <= 3); // Integrate for output if d<=3
  if (b_integrate) {
    // For now, we integrate on-the-fly iff the grid is < 3D
    if ( num_variables() > 3 ) {
      cvmodule->error("Error: cannot integrate free energy in dimension > 3.\n");
      return COLVARS_ERROR;
    }
    // Parameters for integrating initial (and final) gradient data
    get_keyval(conf, "integrateMaxIterations", integrate_iterations, 10000, colvarparse::parse_silent);
    get_keyval(conf, "integrateTol", integrate_tol, 1e-6, colvarparse::parse_silent);
    get_keyval(conf, "integrateWeighted", integrate_weighted, false, colvarparse::parse_silent);
    // Projected ABF, updating the integrated PMF on the fly
    get_keyval(conf, "pABFintegrateFreq", pabf_freq, 0, colvarparse::parse_silent);
    if (pabf_freq && smoothing) {
      return cvmodule->error("Error: pABFintegrateFreq is incompatible with smoothing.\n",
                             COLVARS_INPUT_ERROR);
    }
    get_keyval(conf, "pABFintegrateMaxIterations", pabf_integrate_iterations, 100, colvarparse::parse_silent);
    get_keyval(conf, "pABFintegrateTol", pabf_integrate_tol, 1e-4, colvarparse::parse_silent);

    pmf.reset(new colvargrid_integrate(cvmodule, colvars, gradients, integrate_weighted, full_samples * 2., min_samples / 2.));
    if (b_CZAR_estimator) {
      czar_pmf.reset(new colvargrid_integrate(cvmodule, colvars, czar_gradients, integrate_weighted, full_samples * 2., min_samples / 2.));
    }
    if (shared_on) {
      local_pmf.reset(new colvargrid_integrate(cvmodule, colvars, local_gradients, integrate_weighted, full_samples * 2., min_samples / 2.));
    }
  }

  if (b_CZAR_estimator && shared_on && cvmodule->proxy->replica_index() == 0) {
    // The pointers below are used for outputting CZAR data
    // Allocate grids for collected global data, on replica 0 only
    if (smoothing) {
      global_z_weights.reset(new colvar_grid_scalar(cvmodule, colvars, weights));
      global_z_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, global_z_weights));
      global_czar_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, global_z_weights));
    } else {
      global_z_samples.reset(new colvar_grid_count(cvmodule, colvars, samples));
      global_z_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, global_z_samples));
      global_czar_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, global_z_samples, samples));
    }
    global_czar_pmf.reset(new colvargrid_integrate(cvmodule, colvars, global_czar_gradients, integrate_weighted, full_samples * 2., min_samples / 2.));
  } else {
    // otherwise they are just aliases for the local CZAR grids
    global_z_samples = z_samples;
    global_z_gradients = z_gradients;
    global_z_weights = z_weights;
    global_czar_gradients = czar_gradients;
    global_czar_pmf = czar_pmf;
  }

  // For shared ABF, we store a second set of grids.
  // This used to be only if "shared" was defined,
  // but now we allow calling share externally (e.g. from Tcl).
  if (b_CZAR_estimator) {
    if (smoothing) {
      z_weights_in.reset(new colvar_grid_scalar(cvmodule, colvars, weights));
      z_gradients_in.reset(new colvar_grid_gradient(cvmodule, colvars, z_weights_in));
    }
    else {
      z_samples_in.reset(new colvar_grid_count(cvmodule, colvars, samples));
      z_gradients_in.reset(new colvar_grid_gradient(cvmodule, colvars, z_samples_in));
    }

  }
  if (smoothing) {
    last_weights.reset(new colvar_grid_scalar(cvmodule, colvars, weights));
    last_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, last_weights));
  }
  else {
    last_samples.reset(new colvar_grid_count(cvmodule, colvars, samples));
    last_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, last_samples));
  }
  // Any data collected after now is new for shared ABF purposes
  shared_last_step = cvmodule->step_absolute();

  // Read any custom input ABF data
  if ( input_prefix.size() > 0 ) {
    read_gradients_samples();
    // Update divergence to account for input data
    pmf->set_div();
  }

  // if extendedLangrangian is on, then call UI estimator
  if (is_enabled(f_cvb_extended)) {

    if (b_UI_estimator) {
      if (shared_on) {
        cvmodule->error("Error: UI estimator is not available for multiple-walker (shared) ABF.\n");
        b_UI_estimator = false;
        return COLVARS_ERROR;
      }
      cvmodule->cite_feature("Umbrella-integration eABF estimator");
      std::vector<double> UI_lowerboundary;
      std::vector<double> UI_upperboundary;
      std::vector<double> UI_width;
      std::vector<double> UI_krestr;

      bool UI_restart = (input_prefix.size() > 0);

      for (i = 0; i < num_variables(); i++) {
        UI_lowerboundary.push_back(colvars[i]->lower_boundary);
        UI_upperboundary.push_back(colvars[i]->upper_boundary);
        UI_width.push_back(colvars[i]->width);
        UI_krestr.push_back(colvars[i]->force_constant());
      }
      eabf_UI = UIestimator::UIestimator(cvmodule,
                                         UI_lowerboundary,
                                         UI_upperboundary,
                                         UI_width,
                                         UI_krestr,                // force constant in eABF
                                         output_prefix,              // the prefix of output files
                                         UI_restart,                    // whether restart from a .count and a .grad file
                                         input_prefix,   // the prefixes of input files
                                         proxy->target_temperature());
    }
  }

  cvmodule->log("Finished ABF setup.\n");
  return COLVARS_OK;
}

/// Destructor
colvarbias_abf::~colvarbias_abf()
{
  if (system_force) delete[] system_force;
}


/// Update the FE gradient, compute and apply biasing force

int colvarbias_abf::update()
{
  if (cvm::debug()) cvmodule->log("Updating ABF bias " + this->name);

  size_t i;
  // Name of a variable driving temperatureScaling, if any
  std::string temperature_scaling_cv;
  for (i = 0; i < num_variables(); i++) {
    if (!smoothing) {
      bin[i] = samples->current_bin_scalar(i);
    }
    else {
      bin[i] = weights->current_bin_scalar(i);
      position[i] = ((weights->use_actual_value[i] ? weights->cv[i] -> actual_value() : weights->cv[i]->value()).real_value - weights->lower_boundaries[i].real_value)/(weights->widths[i]);
    }
    if (colvars[i]->is_enabled(f_cv_total_force_current_step)) {
      force_bin[i] = bin[i];
      force_position[i] = position[i];
    }
  }

  // ***********************************************************
  // ******  ABF Part I: update the FE gradient estimate  ******
  // ***********************************************************


  // Share data first, so that 2d/3d PMF is refreshed using new data for mw-pABF.
  // shared_on can be true with shared_freq 0 if we are sharing via script
  if (shared_freq &&
      shared_last_step >= 0 &&                    // we have already collected some data
      cvmodule->step_absolute() > shared_last_step &&  // time has passed since the last sharing timestep
                                                  // (avoid re-sharing at last and first ts of successive run statements)
      cvmodule->step_absolute() % shared_freq == 0) {
    // Share gradients and samples for shared ABF.
    replica_share();
  }

  if (can_accumulate_data() && is_enabled(f_cvb_history_dependent)) {

    if (cvmodule->step_relative() > 0 || cvmodule->proxy->total_forces_same_step()) {
      // Note: this will skip step 0 data when available in some cases (extended system),
      // but not doing so would make the code more complex
      bool is_ok = (samples ? samples->index_ok(force_bin) : false) ||
             (weights ? weights->index_ok(force_bin) : false);
      // Be careful if this test is removed acc_force for smoothed abf might not work !!
      if (is_ok) {
        // Only if requested and within bounds of the grid...
        // get total force and subtract previous ABF force if necessary
        update_system_force();
        gradients->acc_force(force_position, force_bin, system_force, smoothing, kernel_reduction_speed);
        // With smoothing, the force is spread over the kernel window, beyond the
        // neighbors updated here; integrate() recomputes the full divergence anyway
        if ( b_integrate && !smoothing ) {
          pmf->update_div_neighbors(force_bin);
        }
      }

      if ( z_gradients ) {
        for (i = 0; i < num_variables(); i++) {
          if (smoothing) {
            z_bin[i] = z_weights->current_bin_scalar(i);
            z_position[i] = ((z_weights->use_actual_value[i] ? z_weights->cv[i] -> actual_value().real_value : z_weights->cv[i]->value().real_value) - z_weights->lower_boundaries[i].real_value)/ z_weights->widths[i];
          }
          else {
            z_bin[i] = z_samples->current_bin_scalar(i);
            z_position[i] = ((z_samples->use_actual_value[i] ? z_samples->cv[i] -> actual_value().real_value : z_samples->cv[i]->value().real_value) - z_samples->lower_boundaries[i].real_value)/z_samples->widths[i];
          }
        }
        bool is_ok = (z_samples ? z_samples->index_ok(z_bin) : false) ||
             (z_weights ? z_weights->index_ok(z_bin) : false);
        // Be careful if this test is removed acc_force for smoothed abf might not work !!
        if (is_ok) {
          // If we are outside the range of z, the force has not been obtained above
          // the function is just an accessor, so cheap to call again anyway
          update_system_force();
          z_gradients->acc_force(z_position, z_bin, system_force, smoothing, kernel_reduction_speed);
        }
      }

      if ( pabf_freq && cvmodule->step_relative() % pabf_freq == 0 ) {
        cvm::real err;
        int iter = pmf->integrate(integrate_iterations, integrate_tol, err);
        if ( iter == integrate_iterations ) {
          cvmodule->log("Warning: PMF integration did not converge to " + cvm::to_str(integrate_tol)
            + " in " + cvm::to_str(integrate_iterations)
            + " steps. Residual error: " +  cvm::to_str(err));
        }
      }
    }
  }

  // In some cases, total forces are stored for next timestep
  // hence we store the current colvar bin - this is overwritten on a per-colvar basis
  // at the top of update()
  force_bin = bin;
  force_position = position;


  // ******************************************************************
  // ******  ABF Part II: calculate and apply the biasing force  ******
  // ******************************************************************


  // Reset biasing forces from previous timestep
  for (i = 0; i < num_variables(); i++) {
    colvar_forces[i].reset();
  }

  // Compute and apply the new bias, if applicable
  bool is_ok = (samples ? samples->index_ok(bin) : false) ||
             (weights ? weights->index_ok(bin) : false);
  if (is_enabled(f_cvb_apply_force) && is_ok) {
    std::vector<cvm::real>  force(num_variables());
    calc_biasing_force(force);

    for (size_t i = 0; i < num_variables(); i++) {
      colvar_forces[i].real_value = force[i];
    }
  }


  // *********************************
  // ******  End of ABF proper  ******
  // *********************************


  // update the output prefix; TODO: move later to setup_output() function
  if (cvmodule->num_biases_feature(colvardeps::f_cvb_calc_pmf) == 1) {
    // This is the only bias computing PMFs
    output_prefix = cvmodule->output_prefix();
  } else {
    output_prefix = cvmodule->output_prefix() + "." + this->name;
  }


  // update UI estimator every step
  if (b_UI_estimator)
  {
    std::vector<double> x(num_variables(),0);
    std::vector<double> y(num_variables(),0);
    for (i = 0; i < num_variables(); i++)
    {
      x[i] = colvars[i]->actual_value();
      y[i] = colvars[i]->value();
    }
    eabf_UI.update_output_filename(output_prefix);
    eabf_UI.update(cvmodule->step_absolute(), x, y);
  }

  /// Compute the bias energy
  int error_code = calc_energy(NULL);

  return error_code;
}


  // ****************************************
  // ******  Helper functions for ABF  ******
  // ****************************************


int colvarbias_abf::update_system_force()
{
  size_t i;
  // System force from atomic forces (or extended Lagrangian if applicable)

  for (i = 0; i < num_variables(); i++) {
    if (colvars[i]->is_enabled(f_cv_subtract_applied_force)
      || colvars[i]->is_enabled(f_cv_total_force_current_step)) {
      // this colvar is already subtracting the ABF force
      // or the "total force" is from current step and cannot possibly contain Colvars biases
      system_force[i] = colvars[i]->total_force().real_value;
    } else {
      // Subtract previous step's bias force from previous step's total force
      system_force[i] = colvars[i]->total_force().real_value
        - colvar_forces[i].real_value;
    }
  }
  return COLVARS_OK;
}


cvm::real colvarbias_abf::smoothing_factor(cvm::real weight)
{
  cvm::real fact = 1.0;
  if ( weight < full_samples ) {
    if ( weight < min_samples) {
      fact = 0.0;
    } else {
      fact = (weight - min_samples) / cvm::real(full_samples - min_samples);
    }
  }
  return fact;
}


int colvarbias_abf::calc_biasing_force(std::vector<cvm::real> &force)
{
  size_t i;

  // Pick between different types of biasing force
  if ( pabf_freq ) {
    // In projected ABF, the force is the PMF gradient estimate
    pmf->vector_gradient_finite_diff(bin, force);
    // Calculate ramp factor that ensures smooth introduction of the force
    cvm::real coeff;
    if (!smoothing) {
       coeff = static_cast<cvm::real>(samples->value(bin));
    }
    else {
      coeff = weights->value(bin);
    }
    const cvm::real fact = smoothing_factor(coeff);
    for (i = 0; i < num_variables(); i++) {
      force[i] *= fact;
    }
  } else {
    // Normal ABF or eABF: use accumulated gradient average
    gradients->vector_value_smoothed(bin, &force[0], true);
    if ( (num_variables() == 1) && gradients->periodic[0] ) {
      // Enforce a zero-mean bias on periodic, 1D coordinates
      // in other words: boundary condition is that the biasing potential is periodic
      // Only plain ABF needs this
      force[0] = force[0] - gradients->average();
    }
  }

  if (cap_force) {
    for (i = 0; i < num_variables(); i++) {
      if ( force[i] * force[i] > max_force[i] * max_force[i] ) {
        force[i] = (force[i] > 0 ? max_force[i] : -1.0 * max_force[i]);
      }
    }
  }
  return COLVARS_OK;
}


  // ************************************
  // ******  Shared ABF functions  ******
  // ************************************


int colvarbias_abf::replica_share() {

  colvarproxy *proxy = cvmodule->proxy;

  // This check has to be deferred here rather than at init time, because the
  // replica communicator is not available at init time in Gromacs
  if (proxy->check_replicas_enabled() != COLVARS_OK) {
    cvmodule->error("Error: shared ABF: No replicas.\n");
    return COLVARS_ERROR;
  }
  // We must have stored the last_gradients and last_samples.
  if (shared_last_step < 0 ) {
    cvmodule->error("Error: shared ABF: Tried to apply shared ABF before any sampling had occurred.\n");
    return COLVARS_ERROR;
  }
  shared_on = true; // If called by a script, inform the rest of the code that we're sharing, eg. CZAR

  // Share gradients for shared ABF.
  cvmodule->log("shared ABF: Sharing gradient and samples among replicas at step "+cvm::to_str(cvmodule->step_absolute()));
  bool no_local_coeffs = static_cast<bool>(smoothing)? !local_weights : !local_samples;
  if (no_local_coeffs) {
    // We arrive here if sharing has just been enabled by a script
    // in which case local arrays have not been initialized yet
    if (smoothing) {
      local_weights.reset(new colvar_grid_scalar(cvmodule, colvars, weights));
      local_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, local_weights));
      local_pmf.reset(new colvargrid_integrate(cvmodule, colvars, local_gradients, integrate_weighted, full_samples * 2., min_samples / 2.));
    }
    else {
      local_samples.reset(new colvar_grid_count(cvmodule, colvars, samples));
      local_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, local_samples));
      local_pmf.reset(new colvargrid_integrate(cvmodule, colvars, local_gradients, integrate_weighted, full_samples * 2., min_samples / 2.));
    }
  }
  // Calculate the delta gradient and count for the local replica
  last_gradients->delta_grid(*gradients);
  // Add the delta gradient and count to the accumulated local data
  local_gradients->add_grid(*last_gradients);
  if (smoothing) {
    last_weights->delta_grid(*weights);
    local_weights->add_grid(*last_weights);
  } else {
    last_samples->delta_grid(*samples);
    local_samples->add_grid(*last_samples);
  }


  // Count of data items.
  size_t samples_n = smoothing? weights -> raw_data_num() : samples->raw_data_num();
  size_t gradients_n = gradients->raw_data_num();

  size_t samp_start = gradients_n * sizeof(cvm::real);
  int msg_total = samples_n * sizeof(size_t) + samp_start;
  char* msg_data = new char[msg_total];

  if (cvmodule->proxy->replica_index() == 0) {
    int p;
    // Replica 0 collects the delta gradient and count from the others.
    for (p = 1; p < proxy->num_replicas(); p++) {
      // Receive the deltas.
      if (proxy->replica_comm_recv(msg_data, msg_total, p) != msg_total) {
        cvmodule->error("Error getting shared ABF data from replica.");
        return COLVARS_ERROR;
      }

      // Map the deltas from the others into the grids.
      // Re-use last_gradients as temp array, erasing its contents each time
      last_gradients->raw_data_in((cvm::real*)(&msg_data[0]));
      // Combine the delta gradient and count of the other replicas
      // with Replica 0's current state (including its delta).
      gradients->add_grid(*last_gradients);
      if (smoothing) {
        last_weights->raw_data_in((cvm::real*)(&msg_data[samp_start]));
        weights->add_grid(*last_weights);
      }else {
        last_samples->raw_data_in((size_t*)(&msg_data[samp_start]));
        samples->add_grid(*last_samples);
      }
    }

    // Now we must send the combined gradient to the other replicas.
    gradients->raw_data_out((cvm::real*)(&msg_data[0]));
    if (smoothing)
      weights->raw_data_out((cvm::real*)(&msg_data[samp_start]));
    else
      samples->raw_data_out((size_t*)(&msg_data[samp_start]));


    for (p = 1; p < proxy->num_replicas(); p++) {
      if (proxy->replica_comm_send(msg_data, msg_total, p) != msg_total) {
        cvmodule->error("Error sending shared ABF data to replica.");
        return COLVARS_ERROR;
      }
    }

  } else {
    // All other replicas send their delta gradient and count.
    // Cast the raw char data to the gradient and samples.
    last_gradients->raw_data_out((cvm::real*)(&msg_data[0]));
    if (smoothing) last_weights->raw_data_out((cvm::real*)(&msg_data[samp_start]));
    else last_samples->raw_data_out((size_t*)(&msg_data[samp_start]));

    if (proxy->replica_comm_send(msg_data, msg_total, 0) != msg_total) {
      cvmodule->error("Error sending shared ABF data to replica.");
      return COLVARS_ERROR;
    }
    // We now receive the combined gradient from Replica 0.
    if (proxy->replica_comm_recv(msg_data, msg_total, 0) != msg_total) {
      cvmodule->error("Error getting shared ABF data from replica 0.");
      return COLVARS_ERROR;
    }
    // We sync to the combined gradient computed by Replica 0.
    gradients->raw_data_in((cvm::real*)(&msg_data[0]));
    if (smoothing)
      weights->raw_data_in((cvm::real*)(&msg_data[samp_start]));
    else
      samples->raw_data_in((size_t*)(&msg_data[samp_start]));
  }

  // Without a barrier it's possible that one replica starts
  // share 2 when other replicas haven't finished share 1.
  proxy->replica_comm_barrier();
  // Done syncing the replicas.
  delete[] msg_data;

  // Copy the current gradient and count values into last.
  last_gradients->copy_grid(*gradients);
  if (smoothing)
    last_weights->copy_grid(*weights);
  else
    last_samples->copy_grid(*samples);
  shared_last_step = cvmodule->step_absolute();

  cvmodule->log("RMSD btw. local and global ABF gradients: " + cvm::to_str(gradients->grid_rmsd(*local_gradients)));

  if (b_integrate) {
    cvm::real err;

    // Update whole divergence field to account for newly shared gradients
    pmf->integrate(integrate_iterations, integrate_tol, err);
    pmf->set_zero_minimum();
    local_pmf->integrate(integrate_iterations, integrate_tol, err);
    local_pmf->set_zero_minimum();
    cvmodule->log("RMSD btw. local and global ABF FES: " + cvm::to_str(pmf->grid_rmsd(*local_pmf)));
  }
  return COLVARS_OK;
}

int colvarbias_abf::replica_share_CZAR() {
  colvarproxy *proxy = cvmodule->proxy;

  cvmodule->log("shared eABF: Gathering CZAR gradient and samples from replicas at step "+cvm::to_str(cvmodule->step_absolute()) );

  // Count of data items.
  size_t samples_n;
  if (smoothing)
    samples_n = z_weights->raw_data_num();
  else
    samples_n = z_samples->raw_data_num();
  size_t gradients_n = z_gradients->raw_data_num();

  size_t samp_start = gradients_n*sizeof(cvm::real);
  int msg_total = samples_n*sizeof(size_t) + samp_start;
  char* msg_data = new char[msg_total];

  if (cvmodule->proxy->replica_index() == 0) {
    if (!global_z_samples && !global_z_weights) {
      // We arrive here if sharing has just been enabled by a script
      // Allocate grids for collective data, on replica 0 only
      // overriding CZAR grids that are equal to local ones by default

      // since colvar_grid is derived from colvar_grid params using samples as a colvar_grid_param allows to have access
      // to all of samples' parameters
      if (smoothing) {
        global_z_weights.reset(new colvar_grid_scalar(cvmodule, colvars, weights));
        global_z_gradients = std::make_shared<colvar_grid_gradient>(cvmodule, colvars, global_z_weights);
        global_czar_gradients.reset(new colvar_grid_gradient(cvmodule, colvars,global_z_weights));
        //TODO: ask Jérôme if this is the right way, also show that czar_gradients have a weight if needed that is
        // updated later on
      } else {
        global_z_samples.reset(new colvar_grid_count(cvmodule, colvars, samples));
        global_z_gradients = std::make_shared<colvar_grid_gradient>(cvmodule, colvars, global_z_samples);
        global_czar_gradients.reset(new colvar_grid_gradient(cvmodule, colvars, global_z_samples));
      }
      global_czar_pmf.reset(new colvargrid_integrate(cvmodule, colvars, global_czar_gradients, integrate_weighted, full_samples * 2., min_samples / 2.));
    }

    // Start with data from replica 0
    global_z_gradients->copy_grid(*z_gradients);
    if (smoothing)
      global_z_weights->copy_grid(*z_weights);
    else
      global_z_samples->copy_grid(*z_samples);

    int p;
    // Replica 0 collects the gradient and count from the others.
    for (p = 1; p < proxy->num_replicas(); p++) {
      if (proxy->replica_comm_recv(msg_data, msg_total, p) != msg_total) {
        cvmodule->error("Error getting shared ABF data from replica.");
        return COLVARS_ERROR;
      }

      // Map the deltas from the others into the grids.
      // Re-use z_gradients_in, erasing its contents each time
      z_gradients_in->raw_data_in((cvm::real*)(&msg_data[0]));
      if (smoothing) {
        z_weights_in->raw_data_in((cvm::real*)(&msg_data[samp_start]));
        global_z_weights ->add_grid(*z_weights_in);
      } else {
        z_samples_in->raw_data_in((size_t*)(&msg_data[samp_start]));
        global_z_samples->add_grid(*z_samples_in);
      }
      // Combine the new gradient and count of the other replicas
      // with Replica 0's current state
      global_z_gradients->add_grid(*z_gradients_in);
    }
  } else {
    // All other replicas send their current z gradient and z count.
    z_gradients->raw_data_out((cvm::real*)(&msg_data[0]));
    if (smoothing)
      z_weights->raw_data_out((cvm::real*)(&msg_data[samp_start]));
    else
      z_samples->raw_data_out((size_t*)(&msg_data[samp_start]));
    if (proxy->replica_comm_send(msg_data, msg_total, 0) != msg_total) {
      cvmodule->error("Error sending shared ABF data to replica.");
      return COLVARS_ERROR;
    }
  }

  // Without a barrier it's possible that one replica starts
  // share 2 when other replicas haven't finished share 1.
  proxy->replica_comm_barrier();
  // Done syncing the replicas.
  delete[] msg_data;

  return COLVARS_OK;
}


  // *****************************
  // ******  I/O functions  ******
  // *****************************


size_t colvarbias_abf::replica_share_freq() const
{
  return shared_freq;
}


template <class T> int colvarbias_abf::write_grid_to_file(T const *grid,
                                                          std::string const &filename,
                                                          bool close, bool write_dx) {
  std::ostream &os = cvmodule->proxy->output_stream(filename, "multicolumn grid file");
  if (!os) {
    return cvmodule->error("Error opening file " + filename + " for writing.\n", COLVARS_ERROR | COLVARS_FILE_ERROR);
  }
  if (write_dx)
    grid->write_opendx(os);
  else
    grid->write_multicol(os);
  if (close) {
    cvmodule->proxy->close_output_stream(filename);
  } else {
    // Insert empty line between frames in history files
    os << std::endl;
    cvmodule->proxy->flush_output_stream(filename);
  }

  // In dimension higher than 2, dx is easier to handle and visualize
  // but we cannot write multiple frames in a dx file now
  // (could be implemented as multiple dx files)
  if (num_variables() > 2 && close) {
    std::string  dx = filename + ".dx";
    std::ostream &dx_os = cvmodule->proxy->output_stream(dx, "OpenDX grid file");
    if (!dx_os)  {
      return cvmodule->error("Error opening file " + dx + " for writing.\n", COLVARS_ERROR | COLVARS_FILE_ERROR);
    }
    grid->write_opendx(dx_os);
    // if (close) {
      cvmodule->proxy->close_output_stream(dx);
    // }
    // else {
    //   // TODO, decide convention for multiple datasets in dx file
    //   *dx_os << std::endl;
    //   dx_os->flush();
    // }
  }
  return COLVARS_OK;
}


void colvarbias_abf::write_gradients_samples(const std::string &prefix, bool close, bool local, bool write_dx)
{
  colvarproxy *proxy = cvmodule->proxy;

  // The following are local aliases for the class' unique pointers
  colvar_grid_count *samples_out =nullptr, *z_samples_out = nullptr;
  colvar_grid_scalar *weights_out = nullptr, *z_weights_out = nullptr;
  colvar_grid_gradient *gradients_out, *z_gradients_out, *czar_gradients_out;
  colvargrid_integrate *pmf_out, *czar_pmf_out;

  // In shared ABF, write grids containing local data only if requested
  if (local) {
    gradients_out = local_gradients.get();
    pmf_out = local_pmf.get();
    // Update the divergence before integrating the local PMF below
    // only needs to happen here, just before output
    local_pmf->set_div();
    if (smoothing) {
      weights_out = local_weights.get();
      z_weights_out = z_weights.get();
    }
    else {
      samples_out = local_samples.get();
      z_samples_out = z_samples.get();
    }
    z_gradients_out = z_gradients.get();
    czar_gradients_out = czar_gradients.get();
    czar_pmf_out = czar_pmf.get();
  } else {
    gradients_out = gradients.get();
    pmf_out = pmf.get();
    // Note: outside of shared ABF, "global" CZAR grids are just the local ones
    if (smoothing) {
      weights_out = weights.get();
      z_weights_out = global_z_weights.get();
    }
    else {
      samples_out = samples.get();
      z_samples_out = global_z_samples.get();
    }
    z_gradients_out = global_z_gradients.get();
    czar_gradients_out = global_czar_gradients.get();
    czar_pmf_out = global_czar_pmf.get();
  }
  if (smoothing && weights_out != nullptr)
    write_grid_to_file<colvar_grid_scalar>(weights_out, prefix + ".count", close, write_dx);
  else if (!smoothing && samples_out != nullptr)
    write_grid_to_file<colvar_grid_count>(samples_out, prefix + ".count", close, write_dx);
  write_grid_to_file<colvar_grid_gradient>(gradients_out, prefix + ".grad", close, write_dx);

  if (b_integrate) {
    // Do numerical integration (to high precision) and output a PMF
    cvm::real err;
    // integrate() recomputes the full divergence from the current gradients
    pmf_out->integrate(integrate_iterations, integrate_tol, err);
    pmf_out->set_zero_minimum();
    write_grid_to_file<colvar_grid_scalar>(pmf_out, prefix + ".pmf", close, write_dx);
  }

  if (b_CZAR_estimator) {
    // Write eABF CZAR-related quantities
    if (smoothing && z_weights_out != nullptr)
      write_grid_to_file<colvar_grid_scalar>(z_weights_out, prefix + ".zcount", close, write_dx);
    else
      write_grid_to_file<colvar_grid_count>(z_samples_out, prefix + ".zcount", close, write_dx);
    if (b_czar_window_file) {
      write_grid_to_file<colvar_grid_gradient>(z_gradients_out, prefix + ".zgrad", close, write_dx);
    }
    // Update the CZAR estimator of gradients, except at step 0
    // in which case we preserve any existing data (e.g. read via inputPrefix, used to join strata in stratified eABF)
    if (cvmodule->step_relative() > 0) {
      for (std::vector<int> iz_bin = czar_gradients_out->new_index();
            czar_gradients_out->index_ok(iz_bin); czar_gradients_out->incr(iz_bin)) {
        if (smoothing && z_weights_out != nullptr) {
          // TODO: ask Jérôme about this update
          cvm::real weight = z_weights_out->value_output(iz_bin);
          for (size_t n = 0; n < czar_gradients_out->multiplicity(); n++) {
            czar_gradients_out->set_value(iz_bin,(z_gradients_out->value_output(iz_bin, n)
            - proxy->target_temperature() * proxy->boltzmann() * z_weights_out->log_gradient_finite_diff(iz_bin, n)) *
            weight, n);
          }
        }
        else {
          unsigned long count = z_samples_out->value_output(iz_bin);
          for (size_t n = 0; n < czar_gradients_out->multiplicity(); n++) {
            czar_gradients_out->set_value(iz_bin, (z_gradients_out->value_output(iz_bin, n)
              - proxy->target_temperature() * proxy->boltzmann() * z_samples_out->log_gradient_finite_diff(iz_bin, n)) *
              static_cast<cvm::real>(count), n);
          }
        }
      }
    }
    write_grid_to_file<colvar_grid_gradient>(czar_gradients_out, prefix + ".czar.grad", close, write_dx);

    if (b_integrate) {
      // Do numerical integration (to high precision) and output a PMF
      cvm::real err;
      czar_pmf_out->integrate(integrate_iterations, integrate_tol, err);
      czar_pmf_out->set_zero_minimum();
      write_grid_to_file<colvar_grid_scalar>(czar_pmf_out, prefix + ".czar.pmf", close, write_dx);
    }
  }
  return;
}


// For Tcl implementation of selection rules.
/// Give the total number of bins for a given bias.
int colvarbias_abf::bin_num() {
  if (samples)
    return samples->number_of_points();
  return weights->number_of_points();
}

/// Calculate the bin index for a given bias.
int colvarbias_abf::current_bin() {
  if (samples)
    return samples->current_bin_flat_bound();
  else
    return weights->current_bin_flat_bound();
}

/// Give the count at a given bin index.
int colvarbias_abf::bin_count(int bin_index) {
  if (bin_index < 0 || bin_index >= bin_num()) {
    cvmodule->error("Error: Tried to get bin count from invalid bin index "+cvm::to_str(bin_index));
    return -1;
  }
  if (samples)
    return int(samples->get_value(bin_index));
  else
    return weights->get_value(bin_index);
}

// Return the average number of samples in a given "radius" around current bin
int colvarbias_abf::colvarbias_abf::local_sample_count(int radius) {
  if (samples)
    return samples->local_sample_count(radius);
  else
    return weights->local_sample_count(radius);
}

int colvarbias_abf::read_gradients_samples()
{
  int err = COLVARS_OK;

  for ( size_t i = 0; i < input_prefix.size(); i++ ) {
    std::string prefix = input_prefix[i];

    // For user-provided files, the per-bias naming scheme may not apply
    if (smoothing)
      err |= weights->read_multicol(prefix + ".count", "ABF samples file", true);
    else
      err |= samples->read_multicol(prefix + ".count", "ABF samples file", true);
    err |= gradients->read_multicol(prefix + ".grad", "ABF gradient file", true);

    if (shared_on) {
      last_gradients->copy_grid(*gradients);
      if (smoothing)
        last_weights->copy_grid(*weights);
      else
        last_samples->copy_grid(*samples);
    }
    if (b_CZAR_estimator) {
      // Read eABF z-averaged data for CZAR
      if (smoothing)
        err |= z_weights->read_multicol(prefix + ".zcount", "eABF z-histogram file", true);
      else
        err |= z_samples->read_multicol(prefix + ".zcount", "eABF z-histogram file", true);
      err |= z_gradients->read_multicol(prefix + ".zgrad", "eABF z-gradient file", true);
      err |= czar_gradients->read_multicol(prefix + ".czar.grad", "eABF CZAR gradient file", true);
    }
  }
  return err;
}


template <typename OST> OST & colvarbias_abf::write_state_data_template_(OST &os)
{
  auto flags = os.flags();

  os.unsetf(std::ios::floatfield); // default floating-point format

  write_state_data_key(os, "samples");
  if (smoothing)
    weights->write_raw(os, 8);
  else
    samples->write_raw(os, 8);

  write_state_data_key(os, "gradient");
  gradients->write_raw(os, 8);

  if (shared_on) {
    write_state_data_key(os, "local_samples");
    if (smoothing)
      local_weights->write_raw(os, 8);
    else
      local_samples->write_raw(os, 8);
    write_state_data_key(os, "local_gradient");
    local_gradients->write_raw(os, 8);
  }

  if (b_CZAR_estimator) {
    os.unsetf(std::ios::floatfield); // default floating-point format
    write_state_data_key(os, "z_samples");
    if (smoothing)
      z_weights->write_raw(os, 8);
    else
      z_samples->write_raw(os, 8);

    write_state_data_key(os, "z_gradient");
    z_gradients->write_raw(os, 8);
  }

  os.flags(flags);
  return os;
}


std::ostream & colvarbias_abf::write_state_data(std::ostream& os)
{
  return write_state_data_template_<std::ostream>(os);
}


cvm::memory_stream & colvarbias_abf::write_state_data(cvm::memory_stream& os)
{
  return write_state_data_template_<cvm::memory_stream>(os);
}


template <typename IST> IST &colvarbias_abf::read_state_data_template_(IST &is)
{
  if ( input_prefix.size() > 0 ) {
    cvmodule->error("Error: cannot provide both inputPrefix and a colvars state file.\n", COLVARS_INPUT_ERROR);
  }

  if (! read_state_data_key(is, "samples")) {
    return is;
  }
  if (smoothing) {
    if (! weights->read_raw(is)) {
      return is;
    }
  }
  else {
    if (! samples->read_raw(is)) {
      return is;
    }
  }

  if (! read_state_data_key(is, "gradient")) {
    return is;
  }
  if (! gradients->read_raw(is)) {
    return is;
  }
  if (b_integrate) {
    // Update divergence to account for restart data
    pmf->set_div();
  }

  if (shared_on) {
    if (! read_state_data_key(is, "local_samples")) {
      return is;
    }
    if (smoothing){
      if (! local_weights->read_raw(is)) {
        return is;
      }
    }
    else {
      if (! local_samples->read_raw(is)) {
        return is;
      }
    }
    if (! read_state_data_key(is, "local_gradient")) {
      return is;
    }
    if (! local_gradients->read_raw(is)) {
      return is;
    }
  }

  if (b_CZAR_estimator) {

    if (! read_state_data_key(is, "z_samples")) {
      return is;
    }
    if (smoothing) {
      if (! z_weights->read_raw(is)) {
        return is;
      }
    }
    else{
      if (! z_samples->read_raw(is)) {
        return is;
      }
    }
    if (! read_state_data_key(is, "z_gradient")) {
      return is;
    }
    if (! z_gradients->read_raw(is)) {
      return is;
    }
  }

  // Last samples / gradients must be updated after restart
  // reproducing the state after the last sharing step of previous run
  if (shared_on) {
    last_gradients->copy_grid(*gradients);
    if (smoothing)
      last_weights->copy_grid(*weights);
    else
      last_samples->copy_grid(*samples);
    shared_last_step = cvmodule->step_absolute();
  }

  return is;
}


std::istream & colvarbias_abf::read_state_data(std::istream& is)
{
  return read_state_data_template_<std::istream>(is);
}


cvm::memory_stream & colvarbias_abf::read_state_data(cvm::memory_stream& is)
{
  return read_state_data_template_<cvm::memory_stream>(is);
}


int colvarbias_abf::write_output_files()
{
  if (cvm::debug()) {
    cvmodule->log("ABF bias trying to write gradients and samples to disk");
  }

  // In shared eABF/CZAR, the communication routine needs to run on all ranks
  if (shared_on) {
    if (b_CZAR_estimator) replica_share_CZAR();
  }

  // In shared setting, output local data for all replicas
  if (shared_on) {
    // Write local data on all replicas
    write_gradients_samples(output_prefix, true, true);

    if (cvmodule->proxy->replica_index() > 0) {
      // No need to report the same data as replica 0, let it do the I/O job
      return COLVARS_OK;
    }
  }
  // In shared ABF, only replica 0 reaches this
  // filename prefix for master replica
  // used in mwABF to distinguish local from complete data
  std::string master_prefix = (shared_on ? output_prefix + ".all" : output_prefix);
  write_gradients_samples(master_prefix);

  if ((history_freq > 0) &&
      (!shared_on || cvmodule->proxy->replica_index() == 0) && // if shared, only on replica 0
      (cvmodule->step_absolute() % history_freq == 0) &&               // at requested frequency
      (cvmodule->step_absolute() != history_last_step)) {              // not twice the same timestep
    write_gradients_samples(master_prefix + ".hist", false, false, history_saved_as_dx);
    history_last_step = cvmodule->step_absolute();
  }
  if (b_UI_estimator) {
    eabf_UI.calc_pmf();
    eabf_UI.write_files();
  }

  return COLVARS_OK;
}


int colvarbias_abf::calc_energy(std::vector<colvarvalue> const *values)
{
  bias_energy = 0.0; // default value, overridden if a value can be calculated

  if (num_variables() > 1 || values != NULL) {
    // Use simple estimate: neglect effect of fullSamples,
    // return value at center of bin
    if (pmf) {
      std::vector<int> curr_bin = values ?
        pmf->get_colvars_index(*values) :
        pmf->get_colvars_index();
      pmf->set_zero_minimum();
      pmf->wrap_to_edge(curr_bin, curr_bin); // Closest edge if outside of grid
      bias_energy = pmf->value(curr_bin);
    }
    return COLVARS_OK;
  }

  // Get the home bin.
  int home0 = gradients->current_bin_scalar(0);
  if (home0 < 0) return COLVARS_OK;
  int gradient_len = (int)(gradients->number_of_points(0));
  int home = (home0 < gradient_len) ? home0 : (gradient_len-1);

  // Integrate the gradient up to the home bin.
  cvm::real sum = 0.0;
  for (int i = 0; i < home; i++) {
    std::vector<int> ix(1,i);
    // Include the smoothing factor if necessary.
    sum += gradients->value_output_smoothed(ix, true) * gradients->widths[0];
  }

  // Integrate the gradient up to the current position in the home interval, a fractional portion of a bin.
  std::vector<int> ix(1,home);
  cvm::real frac = gradients->current_bin_scalar_fraction(0);
  sum += gradients->value_output_smoothed(ix, true) * gradients->widths[0] * frac;

  // The applied potential is the negative integral of force samples.
  bias_energy = -sum;
  return COLVARS_OK;
}
