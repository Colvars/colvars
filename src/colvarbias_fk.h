// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// This code is adapted from the FK-eABF module for PLUMED, which is distributed
// under the following license:
//
// Copyright (C) 2026 The FK-eABF authors
//
// FK-eABF is free software: you can redistribute it and/or modify it under the
// terms of the GNU Lesser General Public License as published by the Free
// Software Foundation, either version 3 of the License, or (at your option)
// any later version.
//
// FK-eABF is distributed in the hope that it will be useful, but WITHOUT ANY
// WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
// FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for
// more details.
//
// You should have received a copy of the GNU Lesser General Public License
// along with FK-eABF.  If not, see <https://www.gnu.org/licenses/>.

#ifndef COLVARBIAS_FK_H
#define COLVARBIAS_FK_H

#include <unordered_map>
#include <cstdint>

#include "colvarbias.h"
#include "colvar_kernel.h"


/// FK-eABF: extended-system ABF whose mean force is a Nadaraya-Watson average over
/// a pool of Gaussian force kernels, applied from a copy of the pool refreshed every
/// refreshStride steps.  Port of the PLUMED FKERNELABF action; see Kang et al.,
/// J. Chem. Theory Comput. 22, 7313 (2026), doi 10.1021/acs.jctc.6c00879.
class colvarbias_fk : public colvarbias {

public:

  colvarbias_fk(colvarmodule *cvmodule_in, char const *key);
  ~colvarbias_fk() override = default;

  int init(std::string const &conf) override;
  int update() override;
  int calc_forces(std::vector<colvarvalue> const *values) override;

  /// Text and binary state I/O (binary restarts and engine checkpoints)
  std::ostream &       write_state_data(std::ostream &os) override;
  std::istream &       read_state_data(std::istream &is) override;
  cvm::memory_stream & write_state_data(cvm::memory_stream &os) override;
  cvm::memory_stream & read_state_data(cvm::memory_stream &is) override;

  /// Write the .czar snapshot and history
  int write_output_files() override;

protected:

  /// Gaussian kernel with one entry per colvar in each vector; its weight is the number of
  /// samples absorbed, and alpha is relative to the anchor widths
  using fk_kernel = colvar_force_kernel;

  /// Spring constant of each geometric extended colvar (zero elsewhere)
  std::vector<cvm::real> fk_kappa_;
  /// Period for kernel distances; zero if non-periodic or a partial window
  std::vector<cvm::real> fk_period_;

  /// Partial window of a periodic colvar: period and window center.  Values are
  /// mapped onto the period centered on the window (no jump at the native seam).
  std::vector<cvm::real> fk_chart_period_;
  std::vector<cvm::real> fk_chart_center_;

  /// Minimum-image difference a - b along colvar i
  cvm::real wrap_diff_(size_t i, cvm::real a, cvm::real b) const;
  /// Fold x into the periodic domain of colvar i, or into its window chart
  cvm::real wrap_val_(size_t i, cvm::real x) const;
  /// Map x into the chart of a partial window (identity on other axes)
  cvm::real chart_val_(size_t i, cvm::real x) const;
  /// The three functions above, as used by colvar_kernel
  struct fk_metric {
    colvarbias_fk const &fk;
    cvm::real dist2(size_t i, cvm::real a, cvm::real b) const
    {
      cvm::real const d = fk.wrap_diff_(i, a, b);
      return d * d;
    }
    cvm::real image(size_t i, cvm::real x, cvm::real ref) const
    {
      return (fk.fk_period_[i] > 0.0) ? ref + fk.wrap_diff_(i, x, ref) : x;
    }
    cvm::real wrap(size_t i, cvm::real x) const { return fk.wrap_val_(i, x); }
  };
  /// pace, refreshStride and biasFactor (1 means plain ABF)
  int                    fk_pace_ = 5;
  int                    fk_refresh_ = 500;
  cvm::real              fk_biasfactor_ = 1.0;

  /// thresh: merge radius in merge widths
  cvm::real              fk_thresh_ = 1.0;
  /// maxForce: bound on the applied bias force, per colvar
  std::vector<cvm::real> fk_max_force_v_;
  /// muxClamp: bound on each force sample and lambda-pool mean force, per colvar
  std::vector<cvm::real> fk_muxclamp_v_;
  /// Axis type: geometric extended (CZAR); external, which in Colvars is alchLambda
  /// (TI, force used on the step it is read); ordinary with a delayed force
  std::vector<bool>      fk_axis_czar_;
  std::vector<bool>      fk_axis_external_;
  std::vector<bool>      fk_axis_delayed_;
  /// updateBias; when off, a field read from a state is applied unchanged
  bool                   fk_deposit_ = false;
  /// Clipped and checked force components, for the one-time warning above 1%
  unsigned long long     fk_mux_clip_hits_ = 0;
  unsigned long long     fk_mux_clip_total_ = 0;
  bool                   fk_mux_warned_ = false;
  /// Axis-steps capped by maxForce in this run segment (not saved)
  unsigned long long     fk_maxforce_hits_ = 0;
  unsigned long long     fk_maxforce_total_ = 0;
  bool                   fk_maxforce_warned_ = false;

  /// Clamp a lambda-pool mean force to muxClamp (the estimator pool is never clamped)
  cvm::real mu_clamp_(size_t i, cvm::real v) const {
    cvm::real const mc = fk_muxclamp_v_[i];
    return (v > mc) ? mc : ((v < -mc) ? -mc : v);
  }

  /// noSilverman: no Silverman shrinkage of the merge width
  bool                   fk_no_silverman_ = false;
  /// sigmaMin of each colvar, the smallest kernel width (0, no floor, when not given)
  std::vector<cvm::real> fk_sigma_min_v_;
  bool                   fk_sigma_min_given_ = false;
  /// Lambda-pool sample count and sum of squared kernel counts (effective count)
  cvm::real              fk_total_n_ = 0.0;
  cvm::real              fk_sum_nk2_ = 0.0;
  /// Lambda-pool merge width, constant between refreshes
  std::vector<cvm::real> sigma_merge_;
  /// Step of the last merge-width snapshot; also stops a second refresh of a step
  cvm::step_number       fk_last_snap_step_ = -1;
  /// Kernels absorbed by merge cascades, and merge-width snapshots taken
  unsigned long long     fk_cascade_absorbs_ = 0;
  unsigned long long     fk_silverman_snaps_ = 0;

  /// CZARestimator: keep the estimator pool (default on with a geometric extended axis)
  bool                   fk_czar_ = false;
  /// historyFreq: steps between .czar.hist frames (0 for none)
  int                    fk_czar_out_freq_ = 0;
  /// Estimator pool at z (the colvar value on non-geometric axes), unclipped forces;
  /// kernel widths follow the spread of their samples (Chan's update)
  std::vector<fk_kernel> z_kernels_;
  /// Estimator-pool totals, merge width, snapshot step and counters
  cvm::real              fk_z_total_n_ = 0.0;
  cvm::real              fk_z_sum_nk2_ = 0.0;
  std::vector<cvm::real> sigma_z_merge_;
  cvm::step_number       fk_z_last_snap_step_ = -1;
  unsigned long long     fk_z_deposits_ = 0;
  unsigned long long     fk_z_deposits_new_ = 0;
  unsigned long long     fk_z_deposits_merge_ = 0;
  unsigned long long     fk_z_cascade_absorbs_ = 0;
  unsigned long long     fk_z_silverman_snaps_ = 0;
  /// .czar output event index (write_index), advanced in update() before the state
  /// is written, so a restart continues it
  unsigned long long     fk_czar_writes_ = 0;
  /// Step of its last advance, so a repeated step counts once
  cvm::step_number       fk_czar_index_step_ = -1;
  /// Step of the last history frame written, so no step is appended twice
  cvm::step_number       fk_history_last_step_ = -1;
  /// A history frame failed; no further frames are written in this run
  bool                   fk_history_failed_ = false;

  /// Lambda pool: kernels at the biased coordinate, updated by every deposit
  std::vector<fk_kernel> kernels_;
  /// Base width: sigma0, or the spread measured over the adaptive warmup
  std::vector<cvm::real> sigma0_;
  /// Anchor width, fixed at the end of the warmup; sets alpha and the width cap
  std::vector<cvm::real> fk_sigma0_anchor_;
  /// Anchor widths (the base widths until the anchor is set)
  std::vector<cvm::real> const &anchor_widths_() const {
    return fk_sigma0_anchor_.empty() ? sigma0_ : fk_sigma0_anchor_;
  }
  /// nsigmaCut: kernel cutoff in kernel widths
  cvm::real              fk_nsigmacut_ = 4.0;
  /// Gaussian value at the cutoff, subtracted so that each kernel ends at zero
  cvm::real              fk_val_at_cutoff_ = 0.0;

  /// Applied field: copy of the lambda pool taken at each refresh (not curl-free)
  std::vector<fk_kernel> frozen_;
  /// Flat copies of frozen_ for the per-step loop; f_sig2_ has a tiny constant added
  std::vector<cvm::real> f_center_;
  std::vector<cvm::real> f_sig2_;
  std::vector<cvm::real> f_mu_;
  std::vector<cvm::real> f_alpha_;
  std::vector<cvm::real> f_Nk_;
  /// Smallest f_sig2_ on each colvar
  std::vector<cvm::real> f_min_sig2_;
  /// Number of frozen kernels
  size_t                 f_count_ = 0;
  /// Rebuild the flat copies from frozen_
  void                   pack_frozen_soa_();
  /// Number of refreshes
  unsigned long long     fk_freeze_count_ = 0;
  /// Width cap: sigmaMaxFactor times the anchor, at most periodic_width_cap_()
  std::vector<cvm::real> sigma_max_eff_;
  /// Widest periodic kernel, min(period/6, period/(2 nsigmaCut)): kernels must end
  /// before the antipode of their center, where their slope would jump
  cvm::real              periodic_width_cap_(size_t i) const;
  /// sigmaMaxFactor (default 4)
  cvm::real              fk_sigma_max_factor_ = 4.0;
  /// Set every lambda-pool width to the merge width and recompute alpha
  void                   refresh_all_kernel_sigmas_();
  /// Copy the lambda pool into the applied field and rebuild what derives from it
  void                   freeze_applied_field_();

  /// Frozen kernels within nsigmaCut + nlistSkin widths of lambda
  std::vector<size_t>    fk_nlist_;
  /// Lambda at the last build, and whether the list is valid
  std::vector<cvm::real> fk_nlist_center_;
  bool                   fk_nlist_valid_ = false;
  /// nlistSkin: distance in kernel widths the query may move before a rebuild
  cvm::real              fk_nlist_skin_ = 1.0;
  /// z0SampleCap: kernel centers sampled for Z0 (0 for all)
  int                    fk_z0_sample_cap_ = 256;
  void                   rebuild_frozen_nlist_(std::vector<cvm::real> const &lambda);
  /// True when invalid, or lambda moved more than nlistSkin smallest frozen widths
  bool                   frozen_nlist_needs_rebuild_(std::vector<cvm::real> const &lambda) const;

  /// Cell list over frozen_, cells at least one cutoff wide: dense bins up to three
  /// colvars, a map of occupied cells above; a full scan when that is cheaper
  std::vector<std::vector<unsigned> > fk_frozen_cell_bins_;
  std::vector<cvm::real>              fk_frozen_cell_width_;
  std::vector<int>                    fk_frozen_cell_count_;
  /// Domain of each colvar: bounds and length (the period on periodic axes)
  std::vector<cvm::real>              fk_dom_lo_;
  std::vector<cvm::real>              fk_dom_hi_;
  std::vector<cvm::real>              fk_dom_len_;
  bool                                fk_frozen_cell_list_valid_ = false;
  std::unordered_map<uint64_t, std::vector<unsigned> > fk_frozen_cell_map_hd_;
  bool                                fk_frozen_cell_sparse_ = false;
  /// Flat cell index, axis 0 fastest (callers check for 64-bit overflow)
  uint64_t                            frozen_cell_flat_(std::vector<int> const &b) const;
  /// False when the product of the cell counts overflows 64 bits
  bool                                frozen_cell_strides_ok_() const;
  void                                rebuild_frozen_cell_list_();
  /// Cell index b wrapped on a periodic axis; -1 outside a non-periodic one
  int                                 normalize_frozen_cell_index_(size_t axis, long long b) const;
  /// Kernels of the cells within reach of cell qb; false if not cheaper than a full scan
  bool                                collect_frozen_stencil_(std::vector<int> const &qb,
                                                              int reach,
                                                              std::vector<unsigned> &out) const;
  /// Density Z of the frozen field at lambda, from nearby cells only
  cvm::real                           evaluate_frozen_density_cell_list_(
      std::vector<cvm::real> const &lambda) const;

  /// Merge-search neighbor lists, by kernel ID (the ID maps give each position)
  unsigned long long     fk_next_id_ = 1;
  unsigned long long     fk_z_next_id_ = 1;
  std::unordered_map<unsigned long long, size_t> fk_idmap_;
  std::unordered_map<unsigned long long, size_t> fk_z_idmap_;
  std::vector<unsigned long long> fk_mnlist_;
  std::vector<unsigned long long> fk_z_mnlist_;
  std::vector<cvm::real> fk_mnlist_center_;
  std::vector<cvm::real> fk_z_mnlist_center_;
  bool                   fk_mnlist_valid_ = false;
  bool                   fk_z_mnlist_valid_ = false;
  /// Scratch of calc_forces() and of the deposit, so that neither allocates
  std::vector<cvm::real> fk_cf_lambda_, fk_cf_ghat_, fk_cf_dz_;
  std::vector<cvm::real> fk_dep_lambda_, fk_dep_estimator_, fk_dep_force_;
  std::vector<cvm::real> fk_dep_q_, fk_dep_q_est_, fk_dep_f_;

  /// Static k-d tree over kernel centers scaled by reference widths, minimum-image on
  /// periodic axes.  A query may return extra points; callers filter them exactly in
  /// pool order, so results match a full scan bit for bit.
  struct fk_kdtree {
    size_t d = 0;
    /// Per axis: inverse reference width, and scaled period (0 if none)
    std::vector<cvm::real> inv_scale, period;
    /// Scaled coordinates and keys of the points, in tree order
    std::vector<cvm::real> pts;
    std::vector<unsigned long long> keys;
    /// Per node: children (-1 for a leaf), range of points, bounding box
    std::vector<int> left, right;
    std::vector<size_t> begin, end;
    std::vector<cvm::real> lo, hi;
    /// All points lie in [win0, win0 + period) on each periodic axis
    bool windowed = false;
    std::vector<cvm::real> win0, half_period;
    void clear();
    bool empty() const { return keys.empty(); }
    /// Build from points with unscaled coordinates centers[k*dim+i]
    void build(size_t dim, std::vector<cvm::real> const &centers,
               std::vector<unsigned long long> const &keys_in,
               std::vector<cvm::real> const &scale,
               std::vector<cvm::real> const &period_in);
    /// Append the keys of points within radius (scaled) of q (unscaled)
    void query(cvm::real const *q, cvm::real radius,
               std::vector<unsigned long long> &out) const;
  };
  /// Tree over the frozen pool (keys are pool indices), used above three colvars
  fk_kdtree              fk_frozen_tree_;
  /// Reuse of the tree across freezes: build widths, radius scale rho, rows not
  /// covered (moved or new) with their flags, and a small tree over those rows
  std::vector<cvm::real> fk_frozen_tree_scale_;
  cvm::real              fk_frozen_tree_rho_ = 1.0;
  std::vector<unsigned>  fk_frozen_loose_;
  std::vector<unsigned char> fk_frozen_loose_flag_;
  fk_kdtree              fk_frozen_loose_tree_;
  /// Mark row k of the frozen pool as not covered by the tree
  void frozen_loose_add_(size_t k) {
    if (k >= fk_frozen_loose_flag_.size()) fk_frozen_loose_flag_.resize(k + 1, 0);
    if (!fk_frozen_loose_flag_[k]) {
      fk_frozen_loose_flag_[k] = 1;
      fk_frozen_loose_.push_back(static_cast<unsigned>(k));
    }
  }
  /// Build the frozen tree, or keep it and index the rows that moved
  void                   rebuild_frozen_tree_();
  /// Frozen kernels within radius of their own widths of lambda, in pool order
  void                   frozen_tree_query_(std::vector<cvm::real> const &lambda,
                                            cvm::real radius,
                                            std::vector<unsigned> &out) const;

  /// Merge-search index over a live pool: a tree over a snapshot, by kernel ID, plus
  /// the kernels created or moved since, which are checked directly
  struct fk_merge_index {
    fk_kdtree tree;
    /// Merge width at the build (with the 1e-300 floor)
    std::vector<cvm::real> scale;
    /// Tree slot by kernel ID (FK_KD_NONE if not indexed)
    std::vector<unsigned> slot_of_id;
    /// IDs of kernels created or moved too far since the build
    std::vector<unsigned long long> loose;
    bool valid = false;
    void clear();
  };
  fk_merge_index         fk_mindex_;
  fk_merge_index         fk_z_mindex_;
  /// Sorted pool indices within radius merge widths of q; false: scan the whole pool
  bool merge_index_candidates_(std::vector<fk_kernel> const &pool,
                               std::unordered_map<unsigned long long, size_t> const &idmap,
                               fk_merge_index &mi,
                               std::vector<cvm::real> const &q,
                               std::vector<cvm::real> const &sig,
                               cvm::real radius,
                               std::vector<size_t> &out) const;
  /// Record that a kernel moved to center, or was created (fresh)
  void merge_index_note_(fk_merge_index &mi, unsigned long long id,
                         std::vector<cvm::real> const &center, bool fresh) const;

  /// List the kernels within 2 thresh + nlistSkin merge widths of q
  void rebuild_merge_nlist_(std::vector<fk_kernel> const &pool,
                            std::unordered_map<unsigned long long, size_t> const &idmap,
                            fk_merge_index &mi,
                            std::vector<unsigned long long> &nlist,
                            std::vector<cvm::real> &center,
                            std::vector<cvm::real> const &q,
                            std::vector<cvm::real> const &sig) const;
  /// True when q is more than nlistSkin merge widths from the list center
  bool merge_nlist_needs_rebuild_(std::vector<cvm::real> const &center,
                                  std::vector<cvm::real> const &q,
                                  std::vector<cvm::real> const &sig) const;
  /// Clamp a width between sigmaMin and the cap
  cvm::real              clamp_sigma_(size_t i, cvm::real s) const;

  /// Adaptive sigma0: an unbiased warmup of adaptiveSigmaStride samples (one per bias
  /// step) measures the spread of each colvar (Welford): sigma0_ and the anchor
  bool                   fk_adaptive_sigma_ = false;
  /// The warmup is over (always true with an explicit sigma0)
  bool                   fk_adaptive_done_ = true;
  int                    fk_adaptive_stride_ = 500;
  /// Welford count, mean and sum of squared deviations
  cvm::real              fk_adaptive_n_ = 0.0;
  std::vector<cvm::real> fk_av_mean_;
  std::vector<cvm::real> fk_av_M2_;
  /// Set the width caps, raising a cap to sigmaMin where it is lower
  int                    compute_sigma_max_eff_(bool verbose);
  /// End the warmup: set sigma0_ and the anchor, then the caps
  int                    finalize_adaptive_sigma_();
  /// Limit sigma0 to a quarter of the period on periodic colvars
  void                   clamp_periodic_sigma0_();

  /// Number of calc_forces calls, kept in the state
  unsigned long long     fk_calls_ = 0;
  /// Step of the last deposited sample, so no step is deposited twice
  cvm::step_number       fk_last_accum_step_ = -1;

  /// At least one geometric extended axis
  bool                   fk_extended_mode_ = false;
  /// At least one delayed ordinary axis
  bool                   fk_has_delayed_axes_ = false;
  /// Sample awaiting a delayed total force; the system force is that total force minus
  /// fk_pending_applied_, the bias of the sample step (unless subtractAppliedForce)
  bool                   fk_pending_valid_ = false;
  /// The sample step could accumulate data
  bool                   fk_pending_eligible_ = false;
  cvm::step_number       fk_pending_step_ = -1;
  std::vector<cvm::real> fk_pending_lambda_;
  std::vector<cvm::real> fk_pending_estimator_;
  std::vector<cvm::real> fk_pending_force_;
  /// Collect this step's sample; delayed axes are completed on the next step
  int collect_force_sample_(std::vector<cvm::real> &lambda, std::vector<cvm::real> &estimator, std::vector<cvm::real> &force) const;
  /// Whether an ordinary axis with both boundaries is outside them: as ABF outside its
  /// grid, FK then applies no force and deposits nothing
  bool outside_ordinary_domain_(std::vector<cvm::real> const &x) const;
  std::vector<cvm::real> fk_pending_applied_;
  /// Deposit a complete sample once, clipped to muxClamp for the lambda pool only
  int deposit_aligned_sample_(std::vector<cvm::real> const &lambda, std::vector<cvm::real> const &estimator, std::vector<cvm::real> const &force, cvm::step_number sample_step);

  /// Nadaraya-Watson mean force ghat at lambda over the frozen field, with the
  /// weight Z and optionally its gradient; nlist limits the sum to those kernels
  void                   evaluate_nw_force_(std::vector<cvm::real> const &lambda,
                                            std::vector<cvm::real>       &ghat,
                                            cvm::real                    &Z_out,
                                            std::vector<cvm::real>       *dZ_out = nullptr,
                                            std::vector<size_t>    const *nlist = nullptr) const;

  /// Closest kernel within thresh merge widths of point, or -1; exclude skips one
  /// index, and nlist with idmap, or cand, limits the search
  int                    find_mergeable_in_(std::vector<fk_kernel> const &pool,
                                             std::vector<cvm::real> const &sig,
                                             std::vector<cvm::real> const &point,
                                             int exclude,
                                             std::vector<unsigned long long> const *nlist,
                                             std::unordered_map<unsigned long long, size_t> const *idmap,
                                             std::vector<size_t> const *cand) const;
  /// What a deposit changes in the lambda pool (est false) or the estimator pool (est true)
  struct fk_live_pool {
    std::vector<fk_kernel> &kernels;
    std::unordered_map<unsigned long long, size_t> &idmap;
    std::vector<unsigned long long> &mnlist;
    std::vector<cvm::real> &mnlist_center;
    bool &mnlist_valid;
    fk_merge_index &mindex;
    std::vector<cvm::real> &sigma_merge;
    cvm::real &total_n, &sum_nk2;
    unsigned long long &next_id, &deposits, &deposits_new, &deposits_merge, &cascade_absorbs;
  };
  fk_live_pool           live_pool_(bool est);
  /// Merge a sample into the closest kernel within thresh or start one, then cascade.  The lambda
  /// pool keeps the merge width and clamps its mean forces to muxClamp; the estimator pool keeps
  /// the raw force and widens its kernels by the spread of their samples (Chan's update).
  void                   add_sample_(bool est, std::vector<cvm::real> const &q,
                                     std::vector<cvm::real> const &f);

  /// Merge width: base width with Silverman shrinkage (unless noSilverman or fewer
  /// than two kernels), kept between floor and cap
  void                   compute_sigma_merge_(std::vector<cvm::real> &out,
                                                cvm::real total_n,
                                                cvm::real sum_nk2,
                                                size_t   pool_size) const;

  /// Zero-mean gauge (zeroMeanPeriodic): on each slice of the other colvars, the mean
  /// c of ghat along a periodic axis is subtracted, so the applied force is
  /// -(ghat - c) and lambda does not circulate around the loop.  It does not make the
  /// field curl-free.  On by default for up to two colvars.
  bool                                 fk_zero_mean_periodic_ = true;
  /// Slice means of each periodic axis (by gauge_slice_key_), and slice validity
  std::vector<std::vector<cvm::real> > fk_slice_gauge_;
  std::vector<std::vector<char> >      fk_slice_ok_;
  /// Gauge grid: points along axis i, and slice positions along the other axes
  std::vector<std::vector<size_t> >    fk_gauge_n_;
  std::vector<cvm::real>               fk_gauge_lo_;
  std::vector<cvm::real>               fk_gauge_len_;
  void                                 refresh_gauge_();
  /// Gauge of axis i at lambda, interpolated between slices
  cvm::real                            slice_gauge_at_(size_t i,
                                                       std::vector<cvm::real> const &lambda) const;
  /// Flat slice index from the indices of the axes other than i
  size_t                               gauge_slice_key_(size_t i,
                                                        std::vector<size_t> const &idx) const;
  /// Scratch space for slice_gauge_at_, so the per-step path does not allocate
  mutable std::vector<size_t>          fk_gs_other_, fk_gs_b0_, fk_gs_idx_;
  mutable std::vector<char>            fk_gs_virt_lo_, fk_gs_virt_hi_;
  mutable std::vector<cvm::real>       fk_gs_fr_;

  /// Density reference Z0 of the exploration force, and whether it is set
  cvm::real              fk_z0_ = 1.0;
  bool                   fk_z0_ready_ = false;
  /// Z0: median frozen-field density over (a sample of) the kernel centers
  void                   refresh_z0_();
  /// Hash that picks the Z0 sample independently of the pool order
  static inline unsigned long long splitmix64_(unsigned long long x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }
  /// New merge-width snapshot for the lambda and the estimator pool
  void                   snapshot_sigma_merge_();
  void                   snapshot_z_sigma_merge_();
  /// Set kernel k to the merge width and recompute its alpha
  void                   recompute_sigma_for_kernel_(size_t k);
  /// Merge G into T, a kernel of the lambda pool (est false) or the estimator pool (est true)
  void                   merge_kernel_(bool est, fk_kernel &T, fk_kernel const &G) const;
  /// Keep merging giver with its closest kernel within thresh, as add_sample_ does
  void                   cascade_merge_(bool est, size_t giver);
  /// Write the estimator pool: the .czar snapshot is replaced, the .czar.hist history
  /// gains a frame.  On a stream error the file is closed and reopened next time.
  int                    write_z_pool_(std::string const &suffix,
                                        bool close_stream);

  /// Write or read one pool as a named block of the version 4 state (text or binary)
  template <typename OST>
  void write_pool_state_(OST &os, char const *key, std::vector<fk_kernel> const &pool,
                         cvm::real total_n, cvm::real sum_nk2,
                         std::vector<cvm::real> const &sigma_snap,
                         cvm::step_number last_snap, unsigned long long deposits_total,
                         unsigned long long deposits_new, unsigned long long deposits_merge,
                         unsigned long long cascade_absorbs,
                         unsigned long long silverman_snaps);
  template <typename IST>
  IST &read_pool_state_(IST &is, char const *key, std::vector<fk_kernel> &pool,
                        cvm::real &total_n, cvm::real &sum_nk2,
                        std::vector<cvm::real> &sigma_snap, cvm::step_number &last_snap,
                        unsigned long long &deposits_total, unsigned long long &deposits_new,
                        unsigned long long &deposits_merge,
                        unsigned long long &cascade_absorbs,
                        unsigned long long &silverman_snaps);
  /// Version 4 state body, shared by text and binary; the reader rebuilds derived data
  template <typename OST> void write_state_body_(OST &os);
  template <typename IST> bool read_state_body_(IST &is);

  /// Fingerprint of the settings a state depends on: colvars, FK parameters, kBT and
  /// zeroMeanPeriodic, but not the bias name, updateBias, outputFreq, historyFreq,
  /// maxForce, muxClamp, nlistSkin or smp.
  /// flip_zero_mean is for error messages.
  unsigned long long compute_configuration_fingerprint_(bool flip_zero_mean = false) const;
  unsigned long long fk_config_fingerprint_ = 0;
  /// kBT at init (0 if the engine reports none): part of the fingerprint, and
  /// update() refuses a later change of the target temperature
  cvm::real fk_kbt_init_ = 0.0;
  /// True if the fingerprint matches; raises an error otherwise
  bool accept_state_fingerprint_(unsigned long long fingerprint, char const *what);
  /// Validate a state just read and rebuild derived data; step_output_done: the state's step
  /// has its .czar event numbered and its history frame written
  int rebuild_after_read_(bool step_output_done);

  /// Unit and estimator labels for the .czar file (values are not converted)
  std::string unit_system_() const;
  std::string native_energy_unit_() const;
  std::string native_cv_unit_(size_t i) const;
  std::string axis_estimator_(size_t i) const;

  /// Deposits, and how many started a new kernel or merged into one
  unsigned long long     fk_deposits_ = 0;
  unsigned long long     fk_deposits_new_ = 0;
  unsigned long long     fk_deposits_merge_ = 0;
  /// Bias force of the last evaluation, for the system force of delayed axes
  std::vector<cvm::real> fk_prev_applied_;
};

#endif
