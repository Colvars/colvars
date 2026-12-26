// -*- c++ -*-

// Writing files on request to another prefix ("cv save", "cv bias writeoutput") must not have side
// effects: later output keeps the prefix set by the engine, and files that are appended during the
// run (trajectory, metadynamics hills, history files) have no gaps.

#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"
#include "colvarscript.h"

namespace {

int failures = 0;

void report(bool ok, std::string const &name)
{
  std::cout << (ok ? "PASS " : "FAIL ") << name << '\n';
  failures += !ok;
}

std::string const variable = R"(
colvarsTrajFrequency 1
colvar {
  name d
  width 0.1
  lowerBoundary 0.0
  upperBoundary 10.0
  distance {
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
  }
}
)";

std::string const abf = R"(
abf {
  name abf1
  colvars d
  fullSamples 1
  historyFreq 10
  outputFreq 10
}
)";

std::string const metadynamics = R"(
metadynamics {
  name meta
  colvars d
  hillWeight 0.1
  hillWidth 2.0
  newHillFrequency 5
  writeHillsTrajectory on
}
)";

std::string const histograms = R"(
histogram {
  name hist
  colvars d
}
histogram {
  name named
  colvars d
  outputFile output_prefix_named.dat
}
)";

bool exists(std::string const &file)
{
  return std::ifstream(file).good();
}

void remove_files(std::vector<std::string> const &files)
{
  for (auto const &file : files) {
    std::remove(file.c_str());
    std::remove((file + ".BAK").c_str());
  }
}

/// Number of lines other than comments and empty ones
int count_lines(std::string const &file)
{
  std::ifstream is(file);
  std::string line;
  int n = 0;
  while (std::getline(is, line)) n += (!line.empty() && line[0] != '#');
  return n;
}

/// Run a "cv ..." command; returns true on success
bool script(colvarproxy_stub &proxy, std::vector<std::string> words)
{
  words.insert(words.begin(), "cv");
  std::vector<unsigned char *> args;
  for (auto &word : words) args.push_back(reinterpret_cast<unsigned char *>(&word[0]));
  return run_colvarscript_command(&proxy, static_cast<int>(args.size()), args.data()) ==
         COLVARS_OK;
}

/// Run steps first to last (included)
void run(colvarproxy_stub &proxy, int first, int last)
{
  for (int step = first; step <= last; step++) {
    proxy.cvmodule->it = step;
    auto &x = *proxy.modify_atom_positions();
    x[0] = cvm::rvector(0.0, 0.0, 0.0);
    x[1] = cvm::rvector(1.0 + 0.05 * step, 0.2, 0.0);
    proxy.cvmodule->calc();
  }
}

void init(colvarproxy_stub &proxy, std::string const &prefix, std::string const &config)
{
  proxy.set_unit_system("real", false);
  proxy.set_output_prefix(prefix);
  proxy.cvmodule->setup_output();
  report(proxy.cvmodule->read_config_string(config) == COLVARS_OK, prefix + ": configuration");
}

/// What an engine does at the start of a new "run" command, then at its end
void new_run(colvarproxy_stub &proxy, std::string const &prefix, int first, int last)
{
  proxy.set_output_prefix(prefix);
  proxy.cvmodule->setup_output();
  run(proxy, first, last);
  proxy.post_run();
}

void check_save()
{
  std::string const main = "output_prefix_main", snap = "output_prefix_snap";
  std::vector<std::string> const outputs = {".abf1.count", ".abf1.grad", ".abf1.pmf", ".meta.pmf",
                                            ".hist.dat"};
  std::string const traj = main + ".colvars.traj";
  std::string const hills = main + ".colvars.meta.hills.traj";
  std::string const history = main + ".abf1.hist.count";
  std::string const state = ".colvars.state";
  std::string const named = "output_prefix_named.dat";

  std::vector<std::string> files = {traj, hills, history, named, main + state, snap + state,
                                    snap + "2" + state, snap + ".colvars.traj",
                                    snap + ".colvars.meta.hills.traj", snap + ".abf1.hist.count"};
  for (auto const &suffix : outputs) {
    files.push_back(main + suffix);
    files.push_back(snap + suffix);
    files.push_back(snap + "2" + suffix);
  }
  remove_files(files);

  {
    colvarproxy_stub proxy;
    init(proxy, main, variable + abf + metadynamics + histograms);

    // Step 10 is a multiple of the ABF outputFreq and historyFreq
    new_run(proxy, main, 0, 10);
    remove_files({named});
    report(script(proxy, {"save", snap}), "save: command");
    report(proxy.output_prefix() == main, "save: the prefix does not change");
    report(exists(snap + state), "save: state file");
    for (auto const &suffix : outputs) {
      report(exists(snap + suffix), "save: " + snap + suffix);
    }
    report(exists(named), "save: explicit file name of a histogram");
    report(!exists(snap + named), "save: explicit file name without prefix");
    report(!exists(snap + ".abf1.hist.count"), "save: no history file");
    report(!exists(snap + ".colvars.meta.hills.traj"), "save: no hills trajectory");

    // Hills added at steps 15 and 20 are still in the buffer when the state is saved
    new_run(proxy, main, 11, 13);
    run(proxy, 14, 23);
    for (auto const &suffix : outputs) std::remove((main + suffix).c_str());
    report(script(proxy, {"save", snap + "2.colvars.state"}), "second save: command");
    report(exists(snap + "2" + state), "second save: state file");
    for (auto const &suffix : outputs) {
      report(exists(snap + "2" + suffix), "second save: " + snap + "2" + suffix);
      report(!exists(main + suffix), "second save: " + main + suffix + " is not written");
    }

    new_run(proxy, main, 24, 30);
    for (auto const &suffix : outputs) {
      report(exists(main + suffix), "after saving: " + main + suffix);
    }
  }

  report(!exists(snap + ".colvars.traj"), "no trajectory with the prefix of the saved state");
  report(!exists(traj + ".BAK"), "the trajectory was not reopened");
  report(count_lines(traj) == 31, "the trajectory has all steps");
  report(!exists(hills + ".BAK"), "the hills trajectory was not reopened");
  std::cout << "  hills: " << count_lines(hills) << '\n';
  report(count_lines(hills) == 6, "the hills trajectory has all hills");
}

void check_bias_writeoutput()
{
  std::string const main = "output_prefix_bias", snap = "output_prefix_bias_snap";
  std::vector<std::string> const outputs = {".abf1.count", ".abf1.grad", ".abf1.pmf", ".meta.pmf",
                                            ".hist.dat"};
  std::vector<std::string> files = {snap + ".colvars.state"};
  for (auto const &suffix : outputs) {
    files.push_back(main + suffix);
    files.push_back(snap + suffix);
  }
  remove_files(files);

  colvarproxy_stub proxy;
  init(proxy, main, variable + abf + metadynamics + histograms);
  run(proxy, 0, 7);
  report(script(proxy, {"bias", "abf1", "writeoutput", snap}), "writeoutput: command for ABF");
  report(proxy.output_prefix() == main, "writeoutput: the prefix does not change");
  for (auto const &suffix : outputs) {
    bool const is_abf = suffix.find(".abf1") == 0;
    report(exists(snap + suffix) == is_abf,
           "writeoutput: " + snap + suffix + (is_abf ? "" : " is not written"));
    report(!exists(main + suffix), "writeoutput: " + main + suffix + " is not written");
  }
  report(!exists(snap + ".colvars.state"), "writeoutput: no state file");
  report(script(proxy, {"bias", "hist", "writeoutput", snap}), "writeoutput: command for histogram");
  report(exists(snap + ".hist.dat"), "writeoutput: histogram file");
}

/// The names of PMF files depend on the number of biases that compute PMFs, at any time
void check_added_bias()
{
  std::string const main = "output_prefix_added";
  std::vector<std::string> const files = {main + ".pmf", main + ".abf1.pmf", main + ".meta.pmf"};
  remove_files(files);

  colvarproxy_stub proxy;
  init(proxy, main, variable + abf);
  run(proxy, 0, 5);
  proxy.cvmodule->write_output_files();
  report(exists(main + ".pmf"), "a single PMF bias uses the prefix alone");
  remove_files(files);

  report(proxy.cvmodule->read_config_string(metadynamics) == COLVARS_OK, "second PMF bias added");
  run(proxy, 6, 9);
  proxy.cvmodule->write_output_files();
  report(exists(main + ".abf1.pmf") && exists(main + ".meta.pmf") && !exists(main + ".pmf"),
         "two PMF biases use distinct file names");
}

} // namespace


int main()
{
  check_save();
  check_bias_writeoutput();
  check_added_bias();

  std::cout << failures << " failure(s)\n";
  return failures ? 1 : 0;
}
