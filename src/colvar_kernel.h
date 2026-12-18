// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

#ifndef COLVAR_KERNEL_H
#define COLVAR_KERNEL_H

// The merging of kernels is adapted from the PLUMED opes module, which uses the
// LGPLv3 license as shown below:
/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2020-2021 of Michele Invernizzi.

   This file is part of the OPES plumed module.

   The OPES plumed module is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   The OPES plumed module is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */

#include <vector>

#include "colvarmodule.h"


/// \brief Gaussian kernel with a diagonal covariance, over scalar variables
///
/// Distances depend on the variables, so the functions below take a "metric", any
/// object with these const member functions (i is the index of the variable):
///   - cvm::real dist2(size_t i, cvm::real a, cvm::real b): squared distance
///   - cvm::real image(size_t i, cvm::real x, cvm::real ref): periodic image of x
///     closest to ref (x itself if the variable is not periodic)
///   - cvm::real wrap(size_t i, cvm::real x): x in the domain of the variable
///
/// There are no virtual functions, because kernels are stored by value and summed over
/// in inner loops.  How a kernel is cut off and normalized is up to each bias.
struct colvar_kernel {

  /// Weight of this kernel when it is merged with another
  cvm::real weight = 0.0;
  std::vector<cvm::real> center;
  std::vector<cvm::real> sigma;

  colvar_kernel() = default;

  colvar_kernel(cvm::real weight_in, std::vector<cvm::real> const &center_in,
                std::vector<cvm::real> const &sigma_in)
    : weight(weight_in), center(center_in), sigma(sigma_in)
  {}

  /// \brief Squared distance between two points, in units of the given widths
  ///
  /// The sum stops once it exceeds max: the result is then only known to be above max.
  template <typename Metric>
  static cvm::real norm2(Metric const &metric, std::vector<cvm::real> const &a,
                         std::vector<cvm::real> const &b, std::vector<cvm::real> const &widths,
                         cvm::real max)
  {
    cvm::real sum = 0.0;
    for (size_t i = 0; i < widths.size(); ++i) {
      sum += metric.dist2(i, a[i], b[i]) / (widths[i] * widths[i]);
      if (sum > max) break;
    }
    return sum;
  }

  /// Merge another kernel into this one: add the weights and average the centers, but
  /// keep the widths
  template <typename Metric> void merge_center(Metric const &metric, colvar_kernel const &other)
  {
    merge_<false>(metric, other);
  }

  /// Merge another kernel into this one: add the weights and combine the first two
  /// moments, so that the widths include the distance between the centers
  template <typename Metric> void merge_moments(Metric const &metric, colvar_kernel const &other)
  {
    merge_<true>(metric, other);
  }

private:

  template <bool merge_widths, typename Metric>
  void merge_(Metric const &metric, colvar_kernel const &other)
  {
    cvm::real const sum = weight + other.weight;
    cvm::real const w1 = weight / sum;
    cvm::real const w2 = other.weight / sum;
    for (size_t i = 0; i < center.size(); ++i) {
      cvm::real const c = metric.image(i, center[i], other.center[i]);
      cvm::real const delta = other.center[i] - c;
      if (merge_widths) {
        // Merge centered second moments. Subtracting E[x]^2 from E[x^2]
        // loses the width for narrow kernels far from the CV origin and can
        // produce zero or negative variance from entirely finite input.
        sigma[i] = cvm::sqrt(w1 * sigma[i] * sigma[i] + w2 * other.sigma[i] * other.sigma[i] +
                             w1 * w2 * delta * delta);
      }
      center[i] = metric.wrap(i, c + w2 * delta);
    }
    weight = sum;
  }
};


/// \brief Gaussian kernel that also carries a mean force
///
/// The weight is the number of samples; the height of the kernel is weight * alpha.
struct colvar_force_kernel : public colvar_kernel {

  /// Mean force of the samples
  std::vector<cvm::real> mu;
  /// Normalization: product over the variables of reference width / kernel width
  cvm::real alpha = 1.0;
  /// Identifier kept when the kernels are reordered
  unsigned long long id = 0;

  /// As colvar_kernel::merge_center(), also averaging the mean forces
  template <typename Metric>
  void merge_center(Metric const &metric, colvar_force_kernel const &other)
  {
    merge_mean_force_(other);
    colvar_kernel::merge_center(metric, other);
  }

  /// As colvar_kernel::merge_moments(), also averaging the mean forces; alpha must be
  /// updated afterwards
  template <typename Metric>
  void merge_moments(Metric const &metric, colvar_force_kernel const &other)
  {
    merge_mean_force_(other);
    colvar_kernel::merge_moments(metric, other);
  }

  /// Update alpha after a change of the widths
  void set_alpha(std::vector<cvm::real> const &reference_widths)
  {
    alpha = 1.0;
    for (size_t i = 0; i < sigma.size(); ++i) {
      if (sigma[i] > 0.0) alpha *= reference_widths[i] / sigma[i];
    }
  }

private:

  /// Uses the weights before the merge
  void merge_mean_force_(colvar_force_kernel const &other)
  {
    cvm::real const w2 = other.weight / (weight + other.weight);
    for (size_t i = 0; i < mu.size(); ++i) mu[i] += w2 * (other.mu[i] - mu[i]);
  }
};

#endif
