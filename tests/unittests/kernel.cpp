// Gaussian kernels shared by the OPES and FK biases: distances, and merging of centers,
// widths and mean forces.

#include <cmath>
#include <iostream>
#include <limits>
#include <string>

#include "colvar_kernel.h"


/// First variable with period 360 centered at 0, the others not periodic
struct test_metric {
  double diff(size_t i, double a, double b) const
  {
    double const d = a - b;
    return (i == 0) ? d - 360.0 * std::floor(d / 360.0 + 0.5) : d;
  }
  double dist2(size_t i, double a, double b) const { return diff(i, a, b) * diff(i, a, b); }
  double image(size_t i, double x, double ref) const { return (i == 0) ? ref + diff(i, x, ref) : x; }
  double wrap(size_t i, double x) const { return (i == 0) ? diff(i, x, 0.0) : x; }
};


static int retval = 0;

static void check(std::string const &what, double value, double expected, double tol = 1e-12)
{
  if (!(std::fabs(value - expected) <= tol * std::max(1.0, std::fabs(expected)))) {
    std::cerr << "Error: " << what << " is " << value << " instead of " << expected << "\n";
    retval = 1;
  }
}


int main()
{
  test_metric const metric;
  double const inf = std::numeric_limits<double>::infinity();

  // Distances: across the period, and stopping above the maximum but not at it
  check("distance", colvar_kernel::norm2(metric, {175.0, 1.0}, {-175.0, 3.0}, {5.0, 0.5}, inf), 20.0);
  check("distance at max", colvar_kernel::norm2(metric, {175.0, 1.0}, {-175.0, 3.0}, {5.0, 0.5}, 4.0), 20.0);
  check("distance above max", colvar_kernel::norm2(metric, {175.0, 1.0}, {-175.0, 3.0}, {5.0, 0.5}, 3.0), 4.0);

  // Merging across the period, in both directions: weights 3 and 1 at 179 and -177
  colvar_kernel const a(3.0, {179.0, 1.0}, {2.0, 0.5}), b(1.0, {-177.0, 3.0}, {4.0, 0.1});
  for (bool swap : {false, true}) {
    colvar_kernel k = swap ? b : a;
    k.merge_moments(metric, swap ? a : b);
    check("merged weight", k.weight, 4.0);
    check("merged periodic center", k.center[0], 180.0 - 360.0 * (k.center[0] < 0.0));
    check("merged center", k.center[1], 1.5);
    check("merged periodic width", k.sigma[0] * k.sigma[0], (3.0 * 4.0 + 16.0) / 4.0 + 3.0);
    check("merged width", k.sigma[1] * k.sigma[1], (3.0 * 0.25 + 0.01) / 4.0 + 0.75);

    colvar_kernel c = swap ? b : a;
    c.merge_center(metric, swap ? a : b);
    check("weight with fixed widths", c.weight, 4.0);
    check("center with fixed widths", c.center[1], 1.5);
    check("fixed width", c.sigma[1], swap ? 0.1 : 0.5);
  }

  // Narrow kernels far from the origin keep their width
  colvar_kernel far1(1.0, {0.0, 1.0e6}, {1.0, 1.0e-4});
  far1.merge_moments(metric, colvar_kernel(1.0, {0.0, 1.0e6}, {1.0, 1.0e-4}));
  check("width far from the origin", far1.sigma[1] * 1.0e4, 1.0);

  // Force kernels: mean forces are averaged with the weights before the merge
  auto force_kernel = [](colvar_kernel const &k, std::vector<double> const &mu) {
    colvar_force_kernel f;
    static_cast<colvar_kernel &>(f) = k;
    f.mu = mu;
    f.id = static_cast<unsigned long long>(k.weight);
    return f;
  };
  colvar_force_kernel m = force_kernel(a, {4.0, -8.0});
  m.merge_moments(metric, force_kernel(b, {0.0, 8.0}));
  check("mean force 1", m.mu[0], 3.0);
  check("mean force 2", m.mu[1], -4.0);
  check("force kernel weight", m.weight, 4.0);
  check("force kernel center", m.center[1], 1.5);
  check("force kernel ID", static_cast<double>(m.id), 3.0);
  m.set_alpha({1.0, 1.0});
  check("force kernel alpha", m.alpha, 1.0 / (m.sigma[0] * m.sigma[1]));

  colvar_force_kernel n = force_kernel(a, {4.0, -8.0});
  n.merge_center(metric, force_kernel(b, {0.0, 8.0}));
  check("mean force with fixed widths", n.mu[1], -4.0);
  check("force kernel fixed width", n.sigma[0], 2.0);

  return retval;
}
