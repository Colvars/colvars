// Atom groups without atoms (e.g. after a mistake in their definition) must give an input
// error, not a crash: in components that use their group during initialization, and when
// reference positions are read from a file

#include <iostream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"

int main(int argc, char *argv[]) {

  std::vector<std::string> const configs = {
    // Component using its atom group in init()
    "colvar {\n"
    "  name rg\n"
    "  gyration {\n"
    "    atoms {\n"
    "    }\n"
    "  }\n"
    "}\n",
    // Reference positions read for an empty group
    "colvar {\n"
    "  name r\n"
    "  rmsd {\n"
    "    atoms {\n"
    "      centerToReference yes\n"
    "      rotateToReference yes\n"
    "      refPositionsFile da-traj.xyz\n"
    "    }\n"
    "    refPositionsFile da-traj.xyz\n"
    "  }\n"
    "}\n"
  };

  int failures = 0;
  for (auto const &config : configs) {
    colvarproxy_stub *proxy = new colvarproxy_stub();
    proxy->set_unit_system("real", false);
    proxy->cvmodule->setup_input();
    proxy->cvmodule->setup_output();
    // Hard-coded for decaalanine system
    const int natoms = 104;
    for (int ai = 0; ai < natoms; ai++) {
      proxy->init_atom(ai+1);
    }
    int err = proxy->cvmodule->read_config_string(config);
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
