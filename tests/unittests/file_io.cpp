#include <iostream>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarscript.h"


int main(int argc, char *argv[]) {

  colvarproxy *proxy = new colvarproxy();
  proxy->cvmodule = new colvarmodule(proxy);

  int error_code = COLVARS_OK;

  // Missing files are not an error
  error_code |= proxy->backup_file("nonexistent.txt");
  error_code |= proxy->remove_file("nonexistent.txt");

  // Produce an (almost) empty state file, twice (uses proxy->backup_file())
  error_code |= proxy->cvmodule->write_restart_file("test.colvars.state");
  error_code |= proxy->cvmodule->write_restart_file("test.colvars.state");

  error_code |= proxy->backup_file("test.colvars.state.old");

  error_code |= proxy->remove_file("test.colvars.state");
  error_code |= proxy->remove_file("test.colvars.state.old");
  error_code |= proxy->remove_file("test.colvars.state.old.old");

  return (error_code == COLVARS_OK) ? 0 : 1;
}
