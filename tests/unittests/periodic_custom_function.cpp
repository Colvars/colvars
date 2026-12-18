// Distances between values of a periodic custom function must not depend on wrapAround,
// which only sets the interval where the values are reported.

#include <cmath>
#include <iostream>
#include <string>

#include "colvar.h"
#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"


int main(int argc, char *argv[])
{
  int retval = 0;
  colvarproxy_stub *proxy = new colvarproxy_stub();
  proxy->set_unit_system("real", false);
  colvarmodule *cvmodule = proxy->cvmodule;

  struct { double x1, x2, diff; } const cases[] = {
    {172.0, 180.0, -8.0}, {180.0, 172.0, 8.0}, {-170.0, 170.0, 20.0}, {170.0, -170.0, -20.0},
    {350.0, 10.0, -20.0}, {10.0, 350.0, 20.0}, {30.0, 30.0, 0.0}
  };

  for (std::string const wrap_around : {"0.0", "180.0", "-90.0"}) {
    cvmodule->reset();
    if (cvmodule->read_config_string(R"(
colvar {
  name phi
  customFunction x
  period 360.0
  wrapAround )" + wrap_around + R"(
  dihedral {
    name x
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
    group3 { atomNumbers 3 }
    group4 { atomNumbers 4 }
  }
}
)") != COLVARS_OK) {
      std::cerr << "Error: the configuration was refused.\n";
      retval = 1;
      break;
    }
    colvar const *phi = cvmodule->colvar_by_name("phi");
    for (auto const &c : cases) {
      colvarvalue const x1(c.x1), x2(c.x2);
      double const dist2 = phi->dist2(x1, x2);
      double const lgrad = phi->dist2_lgrad(x1, x2).real_value;
      double const rgrad = phi->dist2_rgrad(x1, x2).real_value;
      if (std::fabs(dist2 - c.diff * c.diff) > 1e-9 || std::fabs(lgrad - 2.0 * c.diff) > 1e-9 ||
          std::fabs(rgrad + 2.0 * c.diff) > 1e-9) {
        std::cerr << "Error: with wrapAround " << wrap_around << ", between " << c.x1 << " and "
                  << c.x2 << ": dist2 = " << dist2 << ", gradients = " << lgrad << ", " << rgrad
                  << "; the difference should be " << c.diff << "\n";
        retval = 1;
      }
    }
  }

  delete proxy;
  return retval;
}
