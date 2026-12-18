// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#include <ctime>

#include "colvarmodule.h"
#include "colvarvalue.h"
#include "colvarparse.h"
#include "colvar.h"
#include "colvargrid.h"
#include "colvargrid_def.h"

// Explicit instantiations of the grid templates (declared extern in colvargrid.h)
template class colvar_grid<cvm::real>;
template class colvar_grid<size_t>;
template class colvar_grid_scalar_function<cvm::real>;
template class colvar_grid_scalar_function<size_t>;

colvar_grid_gradient::colvar_grid_gradient(colvarmodule* cvmodule_in)
  : colvar_grid<cvm::real>(cvmodule_in), samples(NULL), weights(NULL)
{}


colvar_grid_gradient::colvar_grid_gradient(colvarmodule* cvmodule_in,
                                           std::vector<colvar *> &colvars,
                                           std::shared_ptr<colvar_grid_count> samples_in,
                                           std::shared_ptr<const colvar_grid_params> params,
                                           std::string config)
  : colvar_grid<cvm::real>(cvmodule_in, colvars, 0.0, colvars.size(), false, params ? params : samples_in, config), samples(samples_in), weights(NULL)
{
  if (samples_in)
    samples_in->has_parent_data = true;
}

colvar_grid_gradient::colvar_grid_gradient(colvarmodule* cvmodule_in,
                                           std::vector<colvar *> &colvars,
                                           std::shared_ptr<colvar_grid_scalar> weights_in,
                                           std::shared_ptr<const colvar_grid_params> params,
                                           std::string config)
  : colvar_grid<cvm::real>(cvmodule_in, colvars, 0.0, colvars.size(), false, params ? params : weights_in, config), samples(NULL), weights(weights_in)
{
  if (weights_in)
    weights_in->has_parent_data = true;
}


colvar_grid_gradient::colvar_grid_gradient(colvarmodule* cvmodule_in, std::string const &filename, std::shared_ptr<colvar_grid_count> samples_in)
  : colvar_grid<cvm::real>(cvmodule_in, filename, 0),
    samples(samples_in), weights(NULL)
{
  // The colvar_grid constructor stored the values as read (averages) without calling
  // value_input(), and doesn't know about samples: convert the averages to sums here
  if (samples && has_data) {
    if (samples->data.size() * nd != data.size()) {
      cvmodule->error("Error: the grid of sample counts (" + cvm::to_str(samples->data.size()) +
                      " points) does not match the gradient grid read from \"" + filename +
                      "\" (" + cvm::to_str(data.size() / nd) + " points).\n",
                      COLVARS_INPUT_ERROR);
      return;
    }
    // Need to multiply by weights
    for (size_t i = 0; i < samples->data.size(); i++) {
      for (size_t a = 0; a < nd; a++) {
        data[i*nd+a] *= samples->data[i];
      }
    }
  }
}

colvar_grid_gradient::colvar_grid_gradient(colvarmodule* cvmodule_in, std::string const &filename, std::shared_ptr<colvar_grid_scalar> weights_in)
  : colvar_grid<cvm::real>(cvmodule_in, filename, 0),
    samples(NULL), weights(weights_in)
{
  // The colvar_grid constructor stored the values as read (averages) without calling
  // value_input(), and doesn't know about weights: convert the averages to sums here
  if (weights && has_data) {
    if (weights->data.size() * nd != data.size()) {
      cvmodule->error("Error: the grid of weights (" + cvm::to_str(weights->data.size()) +
                      " points) does not match the gradient grid read from \"" + filename +
                      "\" (" + cvm::to_str(data.size() / nd) + " points).\n",
                      COLVARS_INPUT_ERROR);
      return;
    }
    for (size_t i = 0; i < weights->data.size(); i++) {
      for (size_t a = 0; a < nd; a++) {
        data[i*nd+a] *= weights->data[i];
      }
    }
  }
}

void colvar_grid_gradient::write_1D_integral(std::ostream &os)
{
  cvm::real bin, min, integral;
  std::vector<cvm::real> int_vals;

  os << "#       xi            A(xi)\n";

  if (cv.size() != 1) {
    cvmodule->error("Cannot write integral for multi-dimensional gradient grids.");
    return;
  }

  integral = 0.0;
  int_vals.push_back(0.0);
  min = 0.0;

  // correction for periodic colvars, so that the PMF is periodic
  cvm::real corr;
  if (periodic[0]) {
    corr = average();
  } else {
    corr = 0.0;
  }

  for (std::vector<int> ix = new_index(); index_ok(ix); incr(ix)) {

    if (samples) {
      size_t const samples_here = samples->value(ix);
      if (samples_here)
        integral += (value(ix) / cvm::real(samples_here) - corr) * cv[0]->width;
    } else if (weights) {
      cvm::real const weights_here = weights->value(ix);
      if (weights_here > 0.0)
        integral += (value(ix) / weights_here - corr) * cv[0]->width;
    } else {
      integral += (value(ix) - corr) * cv[0]->width;
    }

    if ( integral < min ) min = integral;
    int_vals.push_back(integral);
  }

  bin = 0.0;
  for ( int i = 0; i < nx[0]; i++, bin += 1.0 ) {
    os << std::setw(10) << cv[0]->lower_boundary.real_value + cv[0]->width * bin << " "
       << std::setw(cvm::cv_width) << std::setprecision(cvm::cv_prec) << int_vals[i] - min << "\n";
  }

  os << std::setw(10) << cv[0]->lower_boundary.real_value + cv[0]->width * bin << " "
     << std::setw(cvm::cv_width) << std::setprecision(cvm::cv_prec) << int_vals[nx[0]] - min
     << "\n";

  return;
}


/// \brief Return the RMSD between this grid's data and another one
/// Grids must have the same dimensions.
cvm::real colvar_grid_gradient::grid_rmsd(colvar_grid_gradient const &other_grid) const
{
  if (other_grid.multiplicity() != this->multiplicity()) {
    cvmodule->error("Error: trying to subtract two grids with "
               "different multiplicity.\n");
    return -1.;
  }

  if (other_grid.data.size() != this->data.size()) {
    cvmodule->error("Error: trying to subtract two grids with "
               "different size.\n");
    return -1.;
  }

  cvm::real sum2 = 0.0;
  std::vector<int> ix;
  size_t imult;
  for (ix = new_index(); index_ok(ix); incr(ix)) {
    for (imult = 0; imult < this->multiplicity(); imult++) {
      cvm::real d = this->value_output(ix, imult) - other_grid.value_output(ix, imult);
      sum2 += d*d;
    }
  }
  return sqrt(sum2/this->data.size());
}

