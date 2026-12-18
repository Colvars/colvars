// Interface between the two copies of the FK bias compared by the fk_kdtree test.

#ifndef FK_KDTREE_RUN_H
#define FK_KDTREE_RUN_H

#include <cstddef>
#include <string>
#include <vector>

struct fk_kdtree_case {
  std::string name;
  /// Variables: dihedrals (periodic), then half-period windows of dihedrals, then distances
  int n_periodic, n_window, n_distance;
  std::string keywords;
  int n_samples;
};

struct fk_kdtree_result {
  std::string error;
  /// Every kernel and every force, in order
  std::vector<double> data;
  size_t lambda_kernels = 0, estimator_kernels = 0;
  /// Refreshes after which the frozen pool had a tree, and kept it with moved kernels
  size_t frozen_tree = 0, frozen_tree_kept = 0;
  /// Deposits after which the merge index was in use, and in use with moved kernels
  size_t merge_tree = 0, merge_tree_kept = 0;
  size_t cascades = 0;
};

/// FK bias that uses the k-d trees from a few kernels up
fk_kdtree_result fk_run_tree(fk_kdtree_case const &c);
/// FK bias that never uses them
fk_kdtree_result fk_run_scan(fk_kdtree_case const &c);

#endif
