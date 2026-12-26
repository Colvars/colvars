// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// Global Steinhardt bond-order parameter Q_l and its exact Cartesian gradient.
// Dependency-free so that it can be unit-tested outside Colvars.
//
//   Q_l = sqrt( sum_{m=-l..l} |S_m|^2 ) / W,
//   S_m = sum_{i<j} w(r_ij) C_lm(r_ij) / r_ij^l,     W = sum_{i<j} w(r_ij)
//
// C_lm are Racah-normalised regular solid harmonics, C_lm = sqrt(4 pi/(2l+1)) r^l Y_lm,
// so that sum_m C_lm(a) C_lm(b)^* = |a|^l |b|^l P_l(cos theta_ab) and Q_l coincides with
// the usual definition sqrt(4 pi/(2l+1) sum_m |q_lm|^2), q_lm = sum_b w_b Y_lm(b) / W.
// Because C_{l,-m} = (-1)^m C_lm^*, only m >= 0 is evaluated: sum_m |S_m|^2 =
// |S_0|^2 + 2 sum_{m>0} |S_m|^2.
//
// Switching weight: w(r) = 1 / (1 + (r/d0)^n), n even; identical to the Colvars
// coordination-number function (1-(r/d0)^n)/(1-(r/d0)^(2n)) but without the removable
// singularity at r = d0.
//
// Gradients are exact: the solid-harmonic recurrences are evaluated on forward-mode
// dual numbers carrying d/d(dx,dy,dz).

#ifndef COLVARCOMP_STEINHARDT_KERNEL_H
#define COLVARCOMP_STEINHARDT_KERNEL_H

#include <cmath>
#include <cstddef>
#include <vector>

namespace steinhardt {

/// Real number with its gradient with respect to the three components of a pair vector
struct dual {
  double v = 0.0, g[3] = {0.0, 0.0, 0.0};
  dual() {}
  explicit dual(double v_) : v(v_) {}
};
inline dual operator+(dual const &a, dual const &b) { dual r(a.v + b.v); for (int k = 0; k < 3; k++) r.g[k] = a.g[k] + b.g[k]; return r; }
inline dual operator-(dual const &a, dual const &b) { dual r(a.v - b.v); for (int k = 0; k < 3; k++) r.g[k] = a.g[k] - b.g[k]; return r; }
inline dual operator*(dual const &a, dual const &b) { dual r(a.v * b.v); for (int k = 0; k < 3; k++) r.g[k] = a.g[k] * b.v + a.v * b.g[k]; return r; }
inline dual operator*(double s, dual const &a) { dual r(s * a.v); for (int k = 0; k < 3; k++) r.g[k] = s * a.g[k]; return r; }

/// Complex dual number
struct cdual { dual re, im; };
inline cdual operator*(cdual const &a, cdual const &b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
inline cdual operator*(double s, cdual const &a) { return {s * a.re, s * a.im}; }
inline cdual operator*(dual const &s, cdual const &a) { return {s * a.re, s * a.im}; }
inline cdual operator-(cdual const &a, cdual const &b) { return {a.re - b.re, a.im - b.im}; }

/// Racah-normalised regular solid harmonics C_lm(d), m = 0..l, with gradients wrt d
inline void solid_harmonics(int l, double dx, double dy, double dz, std::vector<cdual> &C)
{
  dual x(dx), y(dy), z(dz);
  x.g[0] = 1.0; y.g[1] = 1.0; z.g[2] = 1.0;
  dual const r2 = x * x + y * y + z * z;
  cdual const xpiy{x, y};
  C.assign(l + 1, cdual{});
  cdual cmm{dual(1.0), dual(0.0)};                       // C_00
  for (int m = 0; m <= l; m++) {
    if (m > 0) {                                          // C_mm from C_{m-1,m-1}
      cmm = (-std::sqrt((2.0 * m - 1.0) / (2.0 * m))) * (xpiy * cmm);
    }
    cdual prev{dual(0.0), dual(0.0)}, cur = cmm;           // C_{l'-1,m}, C_{l',m} at l' = m
    for (int lp = m; lp < l; lp++) {                       // raise the degree to l
      double const a = 2.0 * lp + 1.0;
      double const b = std::sqrt(double((lp + m) * (lp - m)));
      double const c = 1.0 / std::sqrt(double((lp + m + 1) * (lp - m + 1)));
      cdual next = c * ((a * z) * cur - (b * r2) * prev);
      prev = cur;
      cur = next;
    }
    C[m] = cur;
  }
}

/// Q_l of n_atoms positions; pair_vec(i, j, d) must return d = r_j - r_i (minimum image).
/// If gx/gy/gz are non-null, dQ_l/dr_i is written there (overwritten, not accumulated).
template <typename PairVec>
double compute_ql(int l, double d0, int n_exp, size_t n_atoms, PairVec pair_vec,
                  double *gx, double *gy, double *gz)
{
  size_t const n_pairs = n_atoms * (n_atoms - 1) / 2;
  bool const want_grad = (gx != nullptr);
  int const half_n = n_exp / 2;
  double const inv_d02 = 1.0 / (d0 * d0);

  // Per-pair data kept for the gradient pass
  std::vector<cdual> terms(want_grad ? n_pairs * (l + 1) : 0);
  std::vector<dual> weights(want_grad ? n_pairs : 0);
  std::vector<double> S_re(l + 1, 0.0), S_im(l + 1, 0.0);
  std::vector<cdual> C;
  double W = 0.0;

  size_t p = 0;
  for (size_t i = 0; i < n_atoms; i++) {
    for (size_t j = i + 1; j < n_atoms; j++, p++) {
      double d[3];
      pair_vec(i, j, d);
      double const r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
      // w = 1/(1+u^(n/2)), u = r2/d0^2
      double const u = r2 * inv_d02;
      double const uh = std::pow(u, half_n);
      double const w = 1.0 / (1.0 + uh);
      dual wd(w);
      double const dw_dr2 = -half_n * (uh / u) * inv_d02 * w * w;
      for (int k = 0; k < 3; k++) wd.g[k] = dw_dr2 * 2.0 * d[k];
      // r^-l as a dual
      double const rml = std::pow(r2, -0.5 * l);
      dual sd(rml);
      for (int k = 0; k < 3; k++) sd.g[k] = -l * rml / r2 * d[k];
      solid_harmonics(l, d[0], d[1], d[2], C);
      dual const ws = wd * sd;
      for (int m = 0; m <= l; m++) {
        cdual const t = ws * C[m];
        S_re[m] += t.re.v;
        S_im[m] += t.im.v;
        if (want_grad) terms[p * (l + 1) + m] = t;
      }
      W += w;
      if (want_grad) weights[p] = wd;
    }
  }

  double A2 = S_re[0] * S_re[0] + S_im[0] * S_im[0];
  for (int m = 1; m <= l; m++) A2 += 2.0 * (S_re[m] * S_re[m] + S_im[m] * S_im[m]);
  double const A = std::sqrt(A2);
  double const Q = (W > 0.0) ? A / W : 0.0;

  if (want_grad) {
    for (size_t i = 0; i < n_atoms; i++) gx[i] = gy[i] = gz[i] = 0.0;
    if (W > 0.0) {
      double const fa = (A > 0.0) ? 1.0 / (W * A) : 0.0;   // d(A/W)/dS_m prefactor
      double const fw = Q / W;                               // d(A/W)/dW = -Q/W
      p = 0;
      for (size_t i = 0; i < n_atoms; i++) {
        for (size_t j = i + 1; j < n_atoms; j++, p++) {
          double g[3];
          for (int k = 0; k < 3; k++) g[k] = -fw * weights[p].g[k];
          for (int m = 0; m <= l; m++) {
            cdual const &t = terms[p * (l + 1) + m];
            double const cm = (m == 0) ? 1.0 : 2.0;
            for (int k = 0; k < 3; k++)
              g[k] += fa * cm * (S_re[m] * t.re.g[k] + S_im[m] * t.im.g[k]);
          }
          // d = r_j - r_i
          gx[j] += g[0]; gy[j] += g[1]; gz[j] += g[2];
          gx[i] -= g[0]; gy[i] -= g[1]; gz[i] -= g[2];
        }
      }
    }
  }
  return Q;
}

} // namespace steinhardt

#endif
