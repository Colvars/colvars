// -*- c++ -*-

#ifndef RUN_COMMANDS_FILE_H
#define RUN_COMMANDS_FILE_H

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarscript.h"


/// Run the scripting commands found in a file, one per line (blank lines and lines starting
/// with # are skipped); arguments are separated by whitespace, and quoting is not supported
inline int run_commands_file(colvarproxy *proxy, std::string const &filename)
{
  colvarmodule *cvmodule = proxy->cvmodule;
  std::ifstream is(filename);
  if (!is) {
    cvmodule->error("Error: cannot open commands file \"" + filename + "\".\n",
                    COLVARS_FILE_ERROR);
    return COLVARS_FILE_ERROR;
  }
  std::string line;
  while (std::getline(is, line)) {
    std::istringstream ls(line);
    std::vector<std::string> words;
    std::string word;
    while (ls >> word) {
      words.push_back(word);
    }
    if (words.empty() || words[0][0] == '#') {
      continue;
    }
    std::vector<unsigned char *> args;
    for (auto &w : words) {
      args.push_back(reinterpret_cast<unsigned char *>(&w[0]));
    }
    cvmodule->log("Running command: " + line);
    int const err = run_colvarscript_command(proxy, static_cast<int>(args.size()), args.data());
    std::string const result(get_colvarscript_result(proxy));
    if (result.size()) {
      cvmodule->log("  " + result);
    }
    if (err != COLVARS_OK) {
      cvmodule->error("Error: command \"" + line + "\" failed.\n", COLVARS_INPUT_ERROR);
      return err;
    }
  }
  return COLVARS_OK;
}

#endif
