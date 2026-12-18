// One copy of the FK bias for the fk_kdtree test.  This file is compiled twice, with
// different values of FK_KDTREE_MIN_KERNELS and a different name for the class and for
// FK_RUN, so that both copies can be linked into the same program.

#include "colvarbias_fk.cpp"

#include <random>

#include "colvarproxy_stub.h"
#include "fk_kdtree_run.h"


namespace {

class fk_bias : public colvarbias_fk {
public:
  explicit fk_bias(colvarmodule *cvmodule_in)
    : colvardeps(colvardeps::object_t::colvarbias, cvmodule_in), colvarbias_fk(cvmodule_in, "fk")
  {}

  void run(fk_kdtree_case const &c, fk_kdtree_result &r)
  {
    size_t const d = num_variables();
    // Raw engine output only: the standard distributions differ between libraries
    std::mt19937_64 gen(20261218);
    auto uniform = [&]() { return static_cast<double>(gen() >> 11) * (1.0 / 9007199254740992.0); };
    size_t const n_angles = static_cast<size_t>(c.n_periodic + c.n_window);
    std::vector<cvm::real> x(d), z(d), f(d);
    auto jump = [&]() {
      for (size_t i = 0; i < d; ++i)
        x[i] = (i < static_cast<size_t>(c.n_periodic)) ? -180.0 + 360.0 * uniform()
               : (i < n_angles)                       ? -180.0 + 180.0 * uniform()
                                                      : 2.0 + 4.0 * uniform();
    };
    jump();
    for (int s = 0; s < c.n_samples; ++s) {
      // Short walks from random points: both new kernels and merges, across the period
      if (s % 10 == 0) jump();
      for (size_t i = 0; i < d; ++i) {
        cvm::real const w = (i < n_angles) ? 10.0 : 0.2;
        x[i] = wrap_val_(i, x[i] + w * (uniform() - 0.5));
        z[i] = wrap_val_(i, x[i] + 0.5 * w * (uniform() - 0.5));
        f[i] = 10.0 * (uniform() - 0.5);
      }
      deposit_aligned_sample_(x, z, f, s + 1);
      if (fk_mindex_.valid) {
        ++r.merge_tree;
        if (!fk_mindex_.loose.empty()) ++r.merge_tree_kept;
      }
      if ((s + 1) % 50 == 0) {
        snapshot_sigma_merge_();
        snapshot_z_sigma_merge_();
        refresh_all_kernel_sigmas_();
        freeze_applied_field_();
        refresh_z0_();
        r.data.push_back(fk_z0_);
        if (!fk_frozen_tree_.empty()) {
          ++r.frozen_tree;
          if (!fk_frozen_loose_.empty()) ++r.frozen_tree_kept;
        }
      }
      // The force of the MD step, from the neighbor list
      for (size_t i = 0; i < d; ++i) colvar_values[i] = colvarvalue(x[i]);
      if (calc_forces(nullptr) != COLVARS_OK) { r.error = "calc_forces failed"; return; }
      for (size_t i = 0; i < d; ++i) r.data.push_back(colvar_forces[i].real_value);
    }
    for (auto const *pool : {&kernels_, &z_kernels_}) {
      for (fk_kernel const &K : *pool) {
        r.data.push_back(static_cast<double>(K.id));
        r.data.push_back(K.weight);
        r.data.push_back(K.alpha);
        for (size_t i = 0; i < d; ++i) {
          r.data.push_back(K.center[i]);
          r.data.push_back(K.mu[i]);
          r.data.push_back(K.sigma[i]);
        }
      }
    }
    r.lambda_kernels = kernels_.size();
    r.estimator_kernels = z_kernels_.size();
    r.cascades = fk_cascade_absorbs_ + fk_z_cascade_absorbs_;
  }
};


class fk_test_proxy : public colvarproxy_stub {
public:
  fk_test_proxy() { set_target_temperature(300.0); }
};

}


fk_kdtree_result FK_RUN(fk_kdtree_case const &c)
{
  fk_kdtree_result r;
  fk_test_proxy proxy;
  proxy.set_unit_system("real", false);
  colvarmodule *cvmodule = proxy.cvmodule;

  std::string config, names;
  int const n_angles = c.n_periodic + c.n_window;
  for (int i = 0; i < n_angles + c.n_distance; ++i) {
    bool const angle = i < n_angles;
    std::string const name = "x" + std::to_string(i);
    names += " " + name;
    config += "colvar {\n  name " + name + "\n  extendedLagrangian on\n  extendedTemp 300.0\n"
              "  extendedFluctuation " + std::string(angle ? "5.0" : "0.1") + "\n";
    if (angle && i >= c.n_periodic) config += "  lowerBoundary -180.0\n  upperBoundary 0.0\n";
    config += angle ? "  dihedral {\n" : "  distance {\n";
    for (int g = 1; g <= (angle ? 4 : 2); ++g)
      config += "    group" + std::to_string(g) + " { atomNumbers " + std::to_string(g) + " }\n";
    config += "  }\n}\n";
  }
  if (cvmodule->read_config_string(config) != COLVARS_OK) {
    r.error = "invalid colvar configuration";
    return r;
  }
  {
    fk_bias bias(cvmodule);
    if (bias.init("colvars" + names + "\nCZARestimator on\nbiasFactor 5.0\n" + c.keywords + "\n") !=
        COLVARS_OK)
      r.error = "invalid fk configuration";
    else
      bias.run(c, r);
  }
  return r;
}
