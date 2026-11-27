// Invalid moving restraints must give an input error, not a crash: the initialization of
// a restraint stops at the first error, since later steps use what earlier ones defined

#include <iostream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"

int main(int argc, char *argv[]) {

  std::string const colvar =
    "colvar {\n"
    "  name d\n"
    "  distance {\n"
    "    group1 {\n"
    "      atomNumbers 1\n"
    "    }\n"
    "    group2 {\n"
    "      atomNumbers 10\n"
    "    }\n"
    "  }\n"
    "}\n";

  std::vector<std::string> const biases = {
    // targetCenters without centers
    "harmonic {\n"
    "  colvars d\n"
    "  forceConstant 10.0\n"
    "  targetCenters 5.0\n"
    "  targetNumSteps 1000\n"
    "}\n",
    // More target centers than colvars
    "harmonic {\n"
    "  colvars d\n"
    "  centers 1.0\n"
    "  forceConstant 10.0\n"
    "  targetCenters 5.0 6.0\n"
    "  targetNumSteps 1000\n"
    "}\n",
    // Same for a linear restraint
    "linear {\n"
    "  colvars d\n"
    "  forceConstant 10.0\n"
    "  targetCenters 5.0\n"
    "  targetNumSteps 1000\n"
    "}\n"
  };

  int failures = 0;
  for (auto const &bias : biases) {
    colvarproxy_stub *proxy = new colvarproxy_stub();
    proxy->set_unit_system("real", false);
    proxy->cvmodule->setup_input();
    proxy->cvmodule->setup_output();
    // Hard-coded for decaalanine system
    const int natoms = 104;
    for (int ai = 0; ai < natoms; ai++) {
      proxy->init_atom(ai+1);
    }
    int err = proxy->cvmodule->read_config_string(colvar + bias);
    delete proxy;
    if (err & COLVARS_INPUT_ERROR) {
      std::cout << "Input error, as expected" << std::endl;
    } else {
      std::cerr << "Expected an input error, got code " << err << std::endl;
      failures++;
    }
  }
  return failures ? 1 : 0;
}
