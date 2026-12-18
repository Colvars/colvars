// The k-d trees of the FK bias must give exactly the kernels and forces of the searches
// they replace.  They only start at thousands of kernels, beyond the regression tests, so
// this test runs two copies of the bias (see fk_kdtree_run.cpp) with and without them.

#include <iostream>

#include "fk_kdtree_run.h"


int main()
{
  std::vector<fk_kdtree_case> const cases = {
    // The frozen pool has a tree only from four colvars up; merge searches in any dimension
    {"2 colvars", 1, 0, 1, "sigma0 4.0 0.1\nsigmaMin 2.0 0.05", 4000},
    {"4 colvars", 2, 0, 2, "sigma0 10.0 10.0 0.2 0.2\nsigmaMin 8.0 8.0 0.15 0.15", 3000},
    {"4 colvars, window", 2, 1, 1, "sigma0 10.0 10.0 10.0 0.2\nsigmaMin 8.0 8.0 8.0 0.15", 3000},
    {"4 distances", 0, 0, 4, "sigma0 0.2 0.2 0.2 0.2\nsigmaMin 0.15 0.15 0.15 0.15", 3000},
  };

  int retval = 0;
  for (auto const &c : cases) {
    fk_kdtree_result const t = fk_run_tree(c), s = fk_run_scan(c);
    auto fail = [&](std::string const &msg) {
      std::cerr << "Error: case \"" << c.name << "\": " << msg << "\n";
      retval = 1;
    };
    if (!t.error.empty() || !s.error.empty()) {
      fail(t.error + " / " + s.error);
      continue;
    }
    std::cout << c.name << ": " << t.lambda_kernels << " and " << t.estimator_kernels << " kernels, "
              << t.cascades << " cascade merges; frozen tree after " << t.frozen_tree
              << " refreshes (" << t.frozen_tree_kept << " kept), merge tree after " << t.merge_tree
              << " deposits (" << t.merge_tree_kept << " kept)\n";

    if (t.data.size() != s.data.size()) {
      fail("the trees change the number of kernels");
    } else {
      for (size_t i = 0; i < t.data.size(); ++i) {
        if (!(t.data[i] == s.data[i])) {
          fail("the trees change value " + std::to_string(i) + " of " + std::to_string(t.data.size()));
          break;
        }
      }
    }
    // Otherwise the comparison above proves nothing
    if (s.frozen_tree || s.merge_tree) fail("the reference uses trees");
    if (!t.merge_tree_kept) fail("the merge tree was not used with moved kernels");
    if (c.n_periodic + c.n_window + c.n_distance >= 4 && !t.frozen_tree_kept)
      fail("the tree of the frozen pool was not kept with moved kernels");
    if (!t.cascades) fail("no cascade merges");
  }
  return retval;
}
