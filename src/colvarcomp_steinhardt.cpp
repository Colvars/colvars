// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// Colvars component "steinhardtQ" (see colvarcomp_steinhardt.h).
//
//   steinhardtQ {
//     atoms {
//       atomNumbersRange 1-38
//     }
//     degree   4        # l, 1..16 (required)
//     cutoff   4.736    # d0, in the engine's length unit (A in NAMD) (required)
//     exponent 12       # n, even: w = 1/(1+(r/d0)^n), same as coordNum with expDenom = 2n
//   }
//
// All N(N-1)/2 pairs of the group are summed (no pair list): intended for clusters and
// other small groups.  Value in [0, 1]; explicit gradients, no inverse gradients (so no
// total-force output); use with extended-Lagrangian biases (eABF, FK-eABF, metadynamics...).

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarcomp_steinhardt.h"
#include "colvarcomp_steinhardt_kernel.h"


colvar::steinhardtQ::steinhardtQ(colvarmodule *cvmodule_in) : colvar::cvc(cvmodule_in)
{
  set_function_type("steinhardtQ");
  x.type(colvarvalue::type_scalar);
}


int colvar::steinhardtQ::init(std::string const &conf)
{
  int error_code = cvc::init(conf);

  atoms = parse_group(conf, "atoms");
  if (!atoms) return error_code | COLVARS_INPUT_ERROR;
  if (atoms->size() < 2) {
    error_code |= cvmodule->error("Error: steinhardtQ needs at least two atoms.\n", COLVARS_INPUT_ERROR);
  }
  if (atoms->b_user_defined_fit || atoms->is_enabled(f_ag_center) || atoms->is_enabled(f_ag_rotate)) {
    error_code |= cvmodule->error("Error: steinhardtQ is translation- and rotation-invariant; "
                                  "do not use centerToReference/rotateToReference on its group.\n",
                                  COLVARS_INPUT_ERROR);
  }

  get_keyval(conf, "degree", degree, degree, parse_required);
  if (degree < 1 || degree > 16) {
    error_code |= cvmodule->error("Error: steinhardtQ degree must be between 1 and 16.\n", COLVARS_INPUT_ERROR);
  }
  // No defaults for degree and cutoff: a mis-parsed block must fail, not run silently
  get_keyval(conf, "cutoff", r0, r0, parse_required);
  if (r0 <= 0.0) {
    error_code |= cvmodule->error("Error: steinhardtQ cutoff must be positive.\n", COLVARS_INPUT_ERROR);
  }
  get_keyval(conf, "exponent", exponent, exponent);
  if (exponent < 2 || (exponent % 2)) {
    error_code |= cvmodule->error("Error: steinhardtQ exponent must be even and >= 2.\n", COLVARS_INPUT_ERROR);
  }

  init_scalar_boundaries(0.0, 1.0);
  size_t const n = atoms->size();
  gx_.assign(n, 0.0);
  gy_.assign(n, 0.0);
  gz_.assign(n, 0.0);
  cvmodule->log("steinhardtQ: Q_" + cvm::to_str(degree) + " over " + cvm::to_str(n) + " atoms (" +
                cvm::to_str(n * (n - 1) / 2) + " pairs), w(r) = 1/(1+(r/" + cvm::to_str(r0) + ")^" +
                cvm::to_str(exponent) + ").\n");
  return error_code;
}


void colvar::steinhardtQ::calc_value()
{
  size_t const n = atoms->size();
  auto pair_vec = [this](size_t i, size_t j, double *d) {
    cvm::atom_pos const pi(atoms->pos_x(i), atoms->pos_y(i), atoms->pos_z(i));
    cvm::atom_pos const pj(atoms->pos_x(j), atoms->pos_y(j), atoms->pos_z(j));
    cvm::rvector const v = boundary_conditions.position_distance(pi, pj);   // r_j - r_i
    d[0] = v.x; d[1] = v.y; d[2] = v.z;
  };
  bool const grad = is_enabled(f_cvc_gradient);
  x.real_value = steinhardt::compute_ql(degree, r0, exponent, n, pair_vec,
                                        grad ? gx_.data() : nullptr,
                                        grad ? gy_.data() : nullptr,
                                        grad ? gz_.data() : nullptr);
  if (grad) {
    for (size_t i = 0; i < n; i++) {
      atoms->grad_x(i) = gx_[i];
      atoms->grad_y(i) = gy_[i];
      atoms->grad_z(i) = gz_[i];
    }
  }
}


void colvar::steinhardtQ::calc_gradients()
{
  // Computed together with the value in calc_value()
}
