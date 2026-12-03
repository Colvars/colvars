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

// FK-eABF (see colvarbias_fk.h): Gaussian force kernels, a Nadaraya-Watson bias from a
// periodically frozen copy of the pool, and CZAR kernels for offline integration.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <unordered_set>
#include <utility>
// Floating-point std::to_chars formats the text kernel rows (see fk_text_row).
#if defined(__has_include)
#if __has_include(<charconv>) && __cplusplus >= 201703L
#include <charconv>
#if defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
#define FK_TEXT_TO_CHARS 1
#endif
#endif
#endif

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarbias.h"
#include "colvarcomp.h"
#include "colvarbias_fk.h"
#include "colvars_memstream.h"   // binary state files


namespace {

// Cell index of an offset along one axis, clamped to the valid range of cells.
int fk_clamped_cell_index(cvm::real offset, cvm::real width, int count)
{
  if (count <= 1) return 0;
  cvm::real const scaled = offset / width;
  if (!(scaled > 0.0)) return 0;
  if (scaled >= static_cast<cvm::real>(count)) return count - 1;
  return static_cast<int>(std::floor(scaled));
}

// std::isfinite replacement that -ffast-math (used by most NAMD arch files) cannot
// remove: it tests the exponent bits.
inline bool fk_finite(cvm::real x)
{
  static_assert(sizeof(cvm::real) == 8,
                "fk_finite() assumes cvm::real is IEEE-754 binary64");
  uint64_t u;
  std::memcpy(&u, &x, sizeof(u));
  return ((u >> 52) & 0x7FFULL) != 0x7FFULL;   // all exponent bits set means Inf or NaN
}

#if defined(FK_TEXT_TO_CHARS)

// One row of a large text table, built with the same << calls as the stream and written
// at once; std::to_chars gives the same characters as operator<<.  fast() is false for
// stream formats it does not reproduce.
class fk_text_row {
public:
  explicit fk_text_row(std::ostream &os) : os_(os)
  {
    std::ios::fmtflags const flags = os.flags();
    std::ios::fmtflags const field = flags & std::ios::floatfield;
    std::ios::fmtflags const base = flags & std::ios::basefield;
    if (field == std::ios::scientific) format_ = std::chars_format::scientific;
    else if (field == std::ios::fixed) format_ = std::chars_format::fixed;
    else if (field != std::ios::fmtflags(0)) return;   // hexfloat
    std::streamsize const precision = os.precision();
    fast_ = precision >= 0 && precision <= max_precision && os.width() == 0 &&
            (base == std::ios::dec || base == std::ios::fmtflags(0)) &&
            !(flags & (std::ios::showpos | std::ios::showpoint | std::ios::uppercase)) &&
            os.getloc() == std::locale::classic();
    precision_ = static_cast<int>(precision);
  }
  bool fast() const { return fast_; }
  fk_text_row &operator<<(char const *s)
  {
    row_.append(s);
    return *this;
  }
  fk_text_row &operator<<(unsigned long long n)
  {
    char buf[24];
    row_.append(buf, std::to_chars(buf, buf + sizeof(buf), n).ptr);
    return *this;
  }
  fk_text_row &operator<<(cvm::real x)
  {
    uint64_t u;
    std::memcpy(&u, &x, sizeof(u));
    uint64_t const exponent = (u >> 52) & 0x7FFULL;
    if ((exponent != 0 && exponent != 0x7FFULL) || (u << 1) == 0) {   // normal or zero
      char buf[max_chars];
      std::to_chars_result const r =
        std::to_chars(buf, buf + max_chars, x, format_, precision_);
      if (r.ec == std::errc()) {
        row_.append(buf, r.ptr);
        return *this;
      }
    }
    // Inf, NaN and subnormals use the stream (to_chars prints 0 under -ffast-math).
    std::ostringstream s;
    s.flags(os_.flags());
    s.precision(os_.precision());
    s.imbue(os_.getloc());
    s << x;
    row_ += s.str();
    return *this;
  }
  void write()
  {
    os_.write(row_.data(), static_cast<std::streamsize>(row_.size()));
    row_.clear();
  }
private:
  // Fixed notation needs a sign, up to 309 integer digits, a point and the decimals
  static constexpr int max_precision = 100;
  static constexpr size_t max_chars = 320 + max_precision;
  std::ostream &os_;
  std::string row_;
  std::chars_format format_ = std::chars_format::general;
  int precision_ = 6;
  bool fast_ = false;
};

#else

// Without floating-point std::to_chars the rows always go through the stream.
class fk_text_row {
public:
  explicit fk_text_row(std::ostream &) {}
  bool fast() const { return false; }
  template <typename T> fk_text_row &operator<<(T const &) { return *this; }
  void write() {}
};

#endif

// One kernel of a text state pool block; OS is the stream or an fk_text_row.
template <typename OS, typename Kernel>
void fk_write_pool_row(OS &os, Kernel const &K, size_t d, bool write_ids)
{
  if (write_ids) os << K.id << " ";
  for (size_t i = 0; i < d; ++i) os << (i ? " " : "") << K.center[i];
  for (size_t i = 0; i < d; ++i) os << " " << K.mu[i];
  for (size_t i = 0; i < d; ++i) os << " " << K.sigma[i];
  os << " " << K.Nk << " " << K.alpha << "\n";
}

// One kernel of a .czar file; OS is the stream or an fk_text_row.
template <typename OS, typename Kernel>
void fk_write_czar_row(OS &os, Kernel const &K, size_t d)
{
  os << K.Nk;
  for (size_t i = 0; i < d; ++i) os << " " << K.center[i];
  for (size_t i = 0; i < d; ++i) os << " " << K.mu[i];
  for (size_t i = 0; i < d; ++i) os << " " << K.sigma[i];
  os << "\n";
}

// The version 4 state has a text and a binary format with the same fields in the same
// order.  The overloads below carry the differences: keys, braces and decimal integers
// in text; flags as uint32, counts and IDs as uint64 in binary.

// A text-only literal (key, separator or brace); nothing in binary
inline void fk_txt(std::ostream &os, char const *s) { os << s; }
inline void fk_txt(cvm::memory_stream &, char const *) {}

// A 0/1 flag and a count or ID, as written and read in each format
struct fk_flag { bool v; };
struct fk_u64 { unsigned long long v; };
inline std::ostream &operator<<(std::ostream &os, fk_flag f) { return os << (f.v ? 1 : 0); }
inline cvm::memory_stream &operator<<(cvm::memory_stream &os, fk_flag f)
{
  return os << static_cast<uint32_t>(f.v ? 1U : 0U);
}
inline std::ostream &operator<<(std::ostream &os, fk_u64 n) { return os << n.v; }
inline cvm::memory_stream &operator<<(cvm::memory_stream &os, fk_u64 n)
{
  return os << static_cast<uint64_t>(n.v);
}
// A flag is read into an int that must then be 0 or 1 (2 for an invalid binary value)
inline void fk_get_flag(std::istream &is, int &f) { is >> f; }
inline void fk_get_flag(cvm::memory_stream &is, int &f)
{
  uint32_t u = 0;
  is >> u;
  f = (u > 1U) ? 2 : static_cast<int>(u);
}
inline void fk_get_u64(std::istream &is, unsigned long long &n) { is >> n; }
inline void fk_get_u64(cvm::memory_stream &is, unsigned long long &n)
{
  uint64_t u = 0;
  is >> u;
  n = static_cast<unsigned long long>(u);
}

// One line: the key and space-separated values in text, the values alone in binary.
template <typename OS> void fk_line_values(OS &, bool) {}
template <typename OS, typename T, typename... R>
void fk_line_values(OS &os, bool space, T const &v, R const &... rest)
{
  if (space) fk_txt(os, " ");
  os << v;
  fk_line_values(os, true, rest...);
}
template <typename OS, typename... T>
void fk_line(OS &os, char const *key, T const &... v)
{
  if (key) fk_txt(os, key);
  fk_line_values(os, key != nullptr, v...);
  fk_txt(os, "\n");
}
// A line of d values, laid out as fk_line
template <typename OS>
void fk_vec_line(OS &os, char const *key, std::vector<cvm::real> const &v, size_t d)
{
  if (key) fk_txt(os, key);
  for (size_t i = 0; i < d; ++i) {
    if (key || i) fk_txt(os, " ");
    os << v[i];
  }
  fk_txt(os, "\n");
}

// The kernel records of a pool (binary IDs as uint64).
template <typename Pool>
void fk_put_pool_rows(std::ostream &os, Pool const &pool, size_t d)
{
  fk_text_row row(os);
  for (auto const &K : pool) {
    if (row.fast()) {
      fk_write_pool_row(row, K, d, true);
      row.write();
    } else {
      fk_write_pool_row(os, K, d, true);
    }
  }
}
template <typename Pool>
void fk_put_pool_rows(cvm::memory_stream &os, Pool const &pool, size_t d)
{
  for (auto const &K : pool) {
    os << static_cast<uint64_t>(K.id);
    for (size_t i = 0; i < d; ++i) os << K.center[i];
    for (size_t i = 0; i < d; ++i) os << K.mu[i];
    for (size_t i = 0; i < d; ++i) os << K.sigma[i];
    os << K.Nk << K.alpha;
  }
}

// Text keys and braces: read and compare a token; binary has none.
inline bool fk_token_is(std::istream &is, char const *wanted)
{
  std::string got;
  return (is >> got) && got == wanted;
}
inline bool fk_token_is(cvm::memory_stream &, char const *) { return true; }

// Reserve a binary pool of M kernels only if the bytes left can hold them; returns an
// error or null.  Text pools are not reserved ahead.
template <typename Pool>
char const *fk_reserve_pool(std::istream &, Pool &, size_t, size_t) { return nullptr; }
template <typename Pool>
char const *fk_reserve_pool(cvm::memory_stream &is, Pool &pool, size_t M, size_t d)
{
  size_t const per_kernel = sizeof(uint64_t) + (3 * d + 2) * sizeof(cvm::real);
  size_t const remaining = (is.tellg() <= is.length()) ? is.length() - is.tellg() : 0;
  if (M > 0 && M > remaining / per_kernel) return "truncated v4 pool";
  pool.reserve(M);
  return nullptr;
}

}


// k-d tree for large pools (see fk_kdtree in colvarbias_fk.h); smaller pools are scanned
// linearly.  Both find the same kernels in the same order.
#ifndef FK_KDTREE_MIN_KERNELS
#define FK_KDTREE_MIN_KERNELS 4096
#endif
#define FK_KD_NONE 0xFFFFFFFFu

namespace {

// Fewest frozen kernel centers (and positive densities among them) to take Z0 from.
constexpr size_t fk_z0_min_centers = 8;

// Points per leaf of the k-d tree.
constexpr size_t fk_kd_leaf = 16;
// Distance, in merge widths, an indexed kernel may move before it is checked directly.
constexpr cvm::real fk_kd_slack = 0.25;
// Relative margin on every tree query radius, far above rounding error.
constexpr cvm::real fk_kd_margin = 1.0e-9;

// Distance from x to [lo, hi] on one scaled axis; for P > 0 an arc, with x any image.
inline cvm::real fk_kd_gap(cvm::real x, cvm::real lo, cvm::real hi, cvm::real P)
{
  if (P > 0.0) {
    const cvm::real ext = hi - lo;
    if (ext >= P) return 0.0;
    cvm::real y = x - lo;
    y -= P * std::floor(y / P);          // offset past lo, in [0, P]
    if (y <= ext) return 0.0;
    return std::min(y - ext, P - y);
  }
  if (x < lo) return lo - x;
  if (x > hi) return x - hi;
  return 0.0;
}

// Sort pool indices and drop duplicates; large sets go through a linear-time bitmap.
template <typename T>
void fk_sort_unique(std::vector<T> &v, size_t pool_size)
{
  if (pool_size > 0 && v.size() * 64 > pool_size) {
    std::vector<uint64_t> bits((pool_size + 63) / 64, 0);
    for (T k : v) {
      const size_t u = static_cast<size_t>(k);
      if (u < pool_size) bits[u >> 6] |= (uint64_t(1) << (u & 63));
    }
    v.clear();
    for (size_t w = 0; w < bits.size(); ++w) {
      const uint64_t b = bits[w];
      if (b == 0) continue;
      for (size_t byte = 0; byte < 8; ++byte) {
        const unsigned bb = static_cast<unsigned>((b >> (8 * byte)) & 0xFFu);
        if (bb == 0) continue;
        for (size_t t = 0; t < 8; ++t)
          if (bb & (1u << t)) v.push_back(static_cast<T>(w * 64 + byte * 8 + t));
      }
    }
  } else {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
  }
}

}


void colvarbias_fk::fk_kdtree::clear()
{
  d = 0;
  inv_scale.clear(); period.clear(); pts.clear(); keys.clear();
  left.clear(); right.clear(); begin.clear(); end.clear(); lo.clear(); hi.clear();
  windowed = false; win0.clear(); half_period.clear();
}


// Median splits on the widest axis, down to leaves of fk_kd_leaf points.  The tree is
// left empty (callers then scan the pool) if a width or a coordinate is unusable.
void colvarbias_fk::fk_kdtree::build(size_t dim, std::vector<cvm::real> const &centers,
                                     std::vector<unsigned long long> const &keys_in,
                                     std::vector<cvm::real> const &scale,
                                     std::vector<cvm::real> const &period_in)
{
  clear();
  const size_t n = keys_in.size();
  if (dim == 0 || n == 0 || centers.size() != n * dim || scale.size() != dim) return;
  for (size_t i = 0; i < dim; ++i)
    if (!fk_finite(scale[i]) || !(scale[i] > 0.0)) return;
  for (size_t j = 0; j < centers.size(); ++j)
    if (!fk_finite(centers[j])) return;
  d = dim;
  inv_scale.assign(d, 0.0);
  period.assign(d, 0.0);
  win0.assign(d, 0.0);
  half_period.assign(d, 0.0);
  for (size_t i = 0; i < d; ++i) {
    inv_scale[i] = 1.0 / scale[i];
    if (i < period_in.size() && period_in[i] > 0.0) {
      period[i] = period_in[i] * inv_scale[i];
      half_period[i] = 0.5 * period[i];
    }
  }
  std::vector<cvm::real> sc(n * d);
  for (size_t k = 0; k < n; ++k)
    for (size_t i = 0; i < d; ++i) sc[k * d + i] = centers[k * d + i] * inv_scale[i];
  // If the points of each periodic axis fit in one period, a query is folded into that
  // window once and distances need a single periodic correction.
  windowed = true;
  for (size_t i = 0; i < d; ++i) {
    if (!(period[i] > 0.0)) continue;
    cvm::real mn = sc[i], mx = sc[i];
    for (size_t k = 1; k < n; ++k) {
      const cvm::real v = sc[k * d + i];
      if (v < mn) mn = v;
      if (v > mx) mx = v;
    }
    win0[i] = mn;
    if (!(mx - mn < period[i])) windowed = false;
  }
  std::vector<size_t> perm(n);
  for (size_t k = 0; k < n; ++k) perm[k] = k;

  auto new_node = [&](size_t b, size_t e) -> int {
    const int id = static_cast<int>(left.size());
    left.push_back(-1); right.push_back(-1);
    begin.push_back(b); end.push_back(e);
    lo.resize(lo.size() + d, 0.0); hi.resize(hi.size() + d, 0.0);
    return id;
  };
  std::vector<std::pair<cvm::real, size_t> > kv;
  std::vector<int> work(1, new_node(0, n));
  while (!work.empty()) {
    const int nd = work.back();
    work.pop_back();
    const size_t b = begin[nd], e = end[nd], off = static_cast<size_t>(nd) * d;
    for (size_t i = 0; i < d; ++i) {
      cvm::real mn = sc[perm[b] * d + i], mx = mn;
      for (size_t p = b + 1; p < e; ++p) {
        const cvm::real v = sc[perm[p] * d + i];
        if (v < mn) mn = v;
        if (v > mx) mx = v;
      }
      lo[off + i] = mn; hi[off + i] = mx;
    }
    if (e - b <= fk_kd_leaf) continue;
    size_t axis = 0;
    for (size_t i = 1; i < d; ++i)
      if (hi[off + i] - lo[off + i] > hi[off + axis] - lo[off + axis]) axis = i;
    const size_t m = e - b, half = m / 2;
    kv.resize(m);
    for (size_t p = 0; p < m; ++p) kv[p] = std::make_pair(sc[perm[b + p] * d + axis], perm[b + p]);
    std::nth_element(kv.begin(), kv.begin() + half, kv.end(),
                     [](std::pair<cvm::real, size_t> const &x,
                        std::pair<cvm::real, size_t> const &y) { return x.first < y.first; });
    for (size_t p = 0; p < m; ++p) perm[b + p] = kv[p].second;
    const size_t mid = b + half;
    const int l = new_node(b, mid);
    const int r = new_node(mid, e);
    left[nd] = l; right[nd] = r;
    work.push_back(r);
    work.push_back(l);
  }
  pts.resize(n * d);
  keys.resize(n);
  for (size_t j = 0; j < n; ++j) {
    for (size_t i = 0; i < d; ++i) pts[j * d + i] = sc[perm[j] * d + i];
    keys[j] = keys_in[perm[j]];
  }
}


void colvarbias_fk::fk_kdtree::query(cvm::real const *q, cvm::real radius,
                                     std::vector<unsigned long long> &out) const
{
  if (keys.empty()) return;
  // Scaled query point (on the stack up to 16 colvars), folded into the window if any.
  cvm::real x[16];
  std::vector<cvm::real> xv;
  cvm::real *xp = x;
  if (d > 16) { xv.resize(d); xp = xv.data(); }
  for (size_t i = 0; i < d; ++i) {
    xp[i] = q[i] * inv_scale[i];
    if (windowed && period[i] > 0.0) {
      cvm::real y = xp[i] - win0[i];
      y -= period[i] * std::floor(y / period[i]);
      if (!(y < period[i])) y = 0.0;
      xp[i] = win0[i] + y;
    }
  }
  const cvm::real r2 = radius * radius;
  // Depth-first walk; fewer than 2^32 points give fewer than 32 levels.
  int stack[128];
  int sp = 0;
  stack[sp++] = 0;
  while (sp > 0) {
    const int nd = stack[--sp];
    cvm::real const *L = &lo[static_cast<size_t>(nd) * d];
    cvm::real const *H = &hi[static_cast<size_t>(nd) * d];
    cvm::real g2 = 0.0;
    for (size_t i = 0; i < d && g2 <= r2; ++i) {
      const cvm::real xi = xp[i];
      cvm::real g;
      if (period[i] > 0.0) {
        if (!windowed)      g = fk_kd_gap(xi, L[i], H[i], period[i]);
        else if (xi < L[i]) g = std::min(L[i] - xi, xi + period[i] - H[i]);
        else if (xi > H[i]) g = std::min(xi - H[i], L[i] + period[i] - xi);
        else                g = 0.0;
      } else {
        g = (xi < L[i]) ? L[i] - xi : ((xi > H[i]) ? xi - H[i] : 0.0);
      }
      g2 += g * g;
    }
    if (g2 > r2) continue;
    if (left[nd] < 0) {
      for (size_t p = begin[nd]; p < end[nd]; ++p) {
        cvm::real const *c = &pts[p * d];
        cvm::real s = 0.0;
        for (size_t i = 0; i < d; ++i) {
          cvm::real dd = xp[i] - c[i];
          if (period[i] > 0.0) {
            if (windowed) { if (dd > half_period[i]) dd -= period[i]; else if (dd < -half_period[i]) dd += period[i]; }
            else dd -= period[i] * std::floor(dd / period[i] + 0.5);
          }
          s += dd * dd;
          if (s > r2) break;
        }
        if (s <= r2) out.push_back(keys[p]);
      }
    } else {
      stack[sp++] = right[nd];
      stack[sp++] = left[nd];
    }
  }
}


void colvarbias_fk::fk_merge_index::clear()
{
  tree.clear();
  scale.clear();
  slot_of_id.clear();
  loose.clear();
  valid = false;
}


colvarbias_fk::colvarbias_fk(colvarmodule *cvmodule_in, char const *key)
  : colvardeps(colvardeps::object_t::colvarbias, cvmodule_in),
    colvarbias(cvmodule_in, key)
{
  // As in colvarbias_opes, threading is on by default only in inner_loop SMP mode.
  provide(f_cvb_smp,
          cvmodule->proxy->get_smp_mode() == colvarproxy::smp_mode_t::inner_loop);
  if (is_available(f_cvb_smp)) {
    enable(f_cvb_smp);
  }
}


int colvarbias_fk::init(std::string const &conf)
{
  int err = colvarbias::init(conf);
  if (err != COLVARS_OK) return err;
  cvmodule->cite_feature("Force-Kernel eABF (FK-eABF)");

  enable(f_cvb_scalar_variables);
  enable(f_cvb_apply_force);
  const size_t d = num_variables();

  // A keyword with one value for every colvar or one per colvar, each finite and > 0.
  auto per_cv = [&](char const *key, std::vector<cvm::real> &v, bool &given) -> int {
    std::vector<cvm::real> in;
    given = get_keyval(conf, key, in, v);
    if (!given) return COLVARS_OK;
    if (in.size() != 1 && in.size() != d)
      return cvmodule->error(std::string("FK: ") + key + " must be 1 value or 1 per CV.", COLVARS_INPUT_ERROR);
    v.assign(d, in[0]);
    if (in.size() == d) v = in;
    for (size_t i = 0; i < d; ++i)
      if (!fk_finite(v[i]) || v[i] <= 0.0)
        return cvmodule->error(std::string("FK: ") + key + " must be finite and > 0 for every CV.",
                               COLVARS_INPUT_ERROR);
    return COLVARS_OK;
  };

  get_keyval(conf, "pace",          fk_pace_,        fk_pace_);
  get_keyval(conf, "refreshStride", fk_refresh_,     fk_refresh_);
  get_keyval(conf, "biasFactor",    fk_biasfactor_,  fk_biasfactor_);

  // maxForce caps the applied bias and muxClamp each force sample, in energy per colvar unit.
  // sigmaMin: smallest kernel width; without it no lower bound, as in OPES.
  fk_max_force_v_.assign(d, 500.0);
  fk_muxclamp_v_.assign(d, 500.0);
  bool given = false;
  if ((err = per_cv("maxForce", fk_max_force_v_, given)) != COLVARS_OK) return err;
  if ((err = per_cv("muxClamp", fk_muxclamp_v_, given)) != COLVARS_OK) return err;
  if ((err = per_cv("sigmaMin", fk_sigma_min_v_, fk_sigma_min_given_)) != COLVARS_OK) return err;
  if (!fk_sigma_min_given_) fk_sigma_min_v_.assign(d, 0.0);

  // Kernel cutoff, in units of the kernel width.
  get_keyval(conf, "nsigmaCut", fk_nsigmacut_, fk_nsigmacut_);
  if (!fk_finite(fk_nsigmacut_) || fk_nsigmacut_ <= 0.0)
    return cvmodule->error("FK: nsigmaCut must be finite and > 0.", COLVARS_INPUT_ERROR);
  // Gaussian weight at the cutoff, used to shift the kernel smoothly to zero there.
  fk_val_at_cutoff_ = std::exp(-0.5 * fk_nsigmacut_ * fk_nsigmacut_);

  get_keyval(conf, "thresh",     fk_thresh_,   fk_thresh_);
  // updateBias off: nothing is deposited and the restored field is applied unchanged.
  get_keyval(conf, "updateBias", fk_deposit_,  true);
  if (!fk_deposit_)
    cvmodule->log("FK WARNING: updateBias is off: nothing is deposited, and a field read from a state is "
                  "applied unchanged.");


  get_keyval(conf, "noSilverman", fk_no_silverman_, fk_no_silverman_);
  if (!fk_sigma_min_given_ && !fk_no_silverman_ && d >= 3)
    cvmodule->log("FK WARNING: no sigmaMin with " + cvm::to_str(d) + " colvars: the kernel widths keep shrinking, "
                  "so the kernel pools keep growing and the run slows down; set sigmaMin.");

  // CZARestimator: a second, unclipped pool for czar_integrate (force at z on geometric
  // extended axes, at the colvar elsewhere); default on with a geometric extended axis.
  bool const fk_czar_given =
    get_keyval(conf, "CZARestimator", fk_czar_, fk_czar_);
  get_keyval(conf, "historyFreq",   fk_czar_out_freq_, fk_czar_out_freq_);
  if (!fk_finite(fk_thresh_) || fk_thresh_ <= 0.0)
    return cvmodule->error("FK: thresh must be finite and > 0.", COLVARS_INPUT_ERROR);
  // Bias force of the last calc_forces(); a delayed sample keeps a copy to recover its
  // system force from the total force.
  fk_prev_applied_.assign(num_variables(), 0.0);

  // sigma0: base kernel width per colvar (normalization and merge radius), measured in
  // an unbiased warmup when not given.
  bool sigma0_given = false;
  if ((err = per_cv("sigma0", sigma0_, sigma0_given)) != COLVARS_OK) return err;
  if (!sigma0_given) sigma0_.assign(num_variables(), 0.3);   // placeholder until the warmup ends
  fk_adaptive_sigma_ = !sigma0_given;
  fk_adaptive_done_  = sigma0_given;    // an explicit sigma0 needs no warmup
  // Warmup length in samples (steps on which the bias runs).
  get_keyval(conf, "adaptiveSigmaStride", fk_adaptive_stride_, fk_adaptive_stride_);
  if (fk_adaptive_stride_ <= 0)
    return cvmodule->error("FK: adaptiveSigmaStride must be > 0.", COLVARS_INPUT_ERROR);
  fk_av_mean_.assign(num_variables(), 0.0);
  fk_av_M2_.assign(num_variables(), 0.0);

  if (fk_pace_ <= 0)
    return cvmodule->error("FK: pace must be > 0.", COLVARS_INPUT_ERROR);
  if (fk_refresh_ <= 0)
    return cvmodule->error("FK: refreshStride must be > 0.", COLVARS_INPUT_ERROR);
  // pace and refreshStride must be multiples of timeStepFactor, or events are skipped.
  if (time_step_factor > 0 &&
      ((fk_pace_ % time_step_factor) != 0 || (fk_refresh_ % time_step_factor) != 0))
    return cvmodule->error("FK: pace (" + cvm::to_str(fk_pace_) + ") and refreshStride (" +
      cvm::to_str(fk_refresh_) + ") must be multiples of timeStepFactor (" +
      cvm::to_str(time_step_factor) + ").", COLVARS_INPUT_ERROR);
  if (!fk_finite(fk_biasfactor_) || fk_biasfactor_ < 1.0)
    return cvmodule->error("FK: biasFactor must be >= 1.0 (1.0 = pure ABF).",
                      COLVARS_INPUT_ERROR);

  // Without a positive target temperature (NAMD without a recognized thermostat, GROMACS
  // without an ensemble temperature) there is no kT for the exploration term or the .czar
  // files: warn, and stop if biasFactor > 1.
  if (cvmodule->proxy->target_temperature() <= 0.0 && cvmodule->proxy->simulation_running()) {
    if (fk_biasfactor_ > 1.0)
      return cvmodule->error("FK: biasFactor > 1 requires a thermostat: the engine reports no positive target "
                             "temperature.  Configure a thermostat, or set biasFactor 1.", COLVARS_INPUT_ERROR);
    cvmodule->log("FK WARNING: the engine reports no positive temperature, so the .czar files have no usable kT; "
                  "give czar_integrate -t kT in the energy unit of the file.\n");
  }


  fk_axis_czar_.assign(d, false);
  fk_axis_external_.assign(d, false);
  fk_axis_delayed_.assign(d, false);
  fk_kappa_.assign(d, 0.0);
  fk_extended_mode_ = false;
  fk_has_delayed_axes_ = false;

  // Axis types: external (driven by the engine: Colvars' alchLambda, with a current-step
  // force), geometric extended (spring, feeds CZAR), ordinary, and ordinary delayed (total
  // force one step late).
  for (size_t i = 0; i < d; ++i) {
    colvar *cv = colvars[i];
    const bool external = cv->is_enabled(f_cv_external);
    const bool extended = cv->is_enabled(f_cv_extended_Lagrangian);
    if (external) {
      if (!extended)
        return cvmodule->error("FK: external colvar \"" + cv->name + "\" must use extendedLagrangian so FK "
                               "can drive it.", COLVARS_INPUT_ERROR);
      if (i > 0 && std::find(fk_axis_external_.begin(), fk_axis_external_.begin() + i, true) !=
                   fk_axis_external_.begin() + i)
        return cvmodule->error("FK: the engine has one alchemical derivative, so only one alchLambda colvar "
                               "can be used.", COLVARS_INPUT_ERROR);
      fk_axis_external_[i] = true;
    } else if (extended) {
      fk_axis_czar_[i] = true;
      fk_kappa_[i] = cv->force_constant();
      if (!fk_finite(fk_kappa_[i]) || fk_kappa_[i] <= 0.0) {
        return cvmodule->error("FK: geometric extended colvar \"" + cv->name + "\" must have a finite positive spring constant.", COLVARS_INPUT_ERROR);
      }
      fk_extended_mode_ = true;
    } else if (!cv->is_enabled(f_cv_total_force_current_step)) {
      fk_axis_delayed_[i] = true;
      fk_has_delayed_axes_ = true;
    }
  }

  if (!fk_czar_given) fk_czar_ = fk_extended_mode_;
  if (!fk_czar_ && !fk_czar_given)
    cvmodule->log("FK NOTE: no geometric extended-Lagrangian axis, so CZARestimator is off and no .czar "
                  "file is written; set it on for the TI/ABF kernel estimator.");
  if (fk_extended_mode_) cvmodule->cite_feature("eABF implementation");
  for (size_t i = 0; i < d; ++i)
    if (!fk_axis_czar_[i] && !fk_axis_external_[i]) {
      cvmodule->cite_feature("Internal-forces free energy estimator");   // as in ABF
      break;
    }
  if (fk_czar_ && fk_extended_mode_) cvmodule->cite_feature("CZAR eABF estimator");
  // As in ABF, historyFreq must be a multiple of outputFreq.
  if (fk_czar_out_freq_ != 0) {
    if (fk_czar_out_freq_ < 0)
      return cvmodule->error("FK: historyFreq must be >= 0.", COLVARS_INPUT_ERROR);
    if (!fk_czar_)
      return cvmodule->error("FK: historyFreq requires CZARestimator on.",
                                COLVARS_INPUT_ERROR);
    if (output_freq == 0)
      return cvmodule->error("FK: historyFreq requires outputFreq > 0.", COLVARS_INPUT_ERROR);
    if ((static_cast<size_t>(fk_czar_out_freq_) % output_freq) != 0)
      return cvmodule->error("FK: historyFreq (" + cvm::to_str(fk_czar_out_freq_) +
        ") must be a multiple of outputFreq (" + cvm::to_str(output_freq) +
        "); the .czar.hist append is gated by both.", COLVARS_INPUT_ERROR);
  }

  if (fk_has_delayed_axes_ && time_step_factor != cvmodule->proxy->time_step_factor()) {
    return cvmodule->error("FK: delayed ordinary axes require the bias timeStepFactor to equal the MD proxy factor.", COLVARS_INPUT_ERROR);
  }
  if (fk_has_delayed_axes_ && is_enabled(f_cvb_scale_biasing_force)) {
    // The scaled force is not recorded, so the delayed system force is unrecoverable.
    return cvmodule->error("FK: scaledBiasingForce cannot be combined with ordinary "
                           "colvars whose total force is delayed by one step.",
                           COLVARS_INPUT_ERROR);
  }
  // No first-step sample where the force of the first step is not available: a delayed total force,
  // or the alchemical force of the back-end.
  bool any_external = false, any_ordinary = false;
  for (size_t i = 0; i < d; ++i) {
    any_external = any_external || fk_axis_external_[i];
    any_ordinary = any_ordinary || (!fk_axis_czar_[i] && !fk_axis_external_[i]);
  }
  if (fk_has_delayed_axes_ || any_external) provide(f_cvb_step_zero_data, false);
  if (fk_adaptive_sigma_ && is_enabled(f_cvb_step_zero_data))
    return cvmodule->error("FK: stepZeroData requires sigma0: the warmup that measures it "
                           "would count the first step of a continued run twice.",
                           COLVARS_INPUT_ERROR);
  if (fk_extended_mode_) enable(f_cvb_extended);
  if (fk_deposit_) {
    enable(f_cvb_history_dependent);
    // A geometric extended axis gets its spring force from the coordinates, and an external one from
    // the back-end: only ordinary axes take the projected total force.
    if (any_ordinary) enable(f_cvb_get_total_force);
  }
  fk_pending_lambda_.assign(d, 0.0);
  fk_pending_estimator_.assign(d, 0.0);
  fk_pending_force_.assign(d, 0.0);
  fk_pending_applied_.assign(d, 0.0);

  // Kernels wrap when the colvar has no boundaries or they span one period; a partial
  // window is treated as non-periodic.
  fk_period_.assign(d, 0.0);
  fk_chart_period_.assign(d, 0.0);
  fk_chart_center_.assign(d, 0.0);
  for (size_t i = 0; i < d; ++i) {
    if (colvars[i]->periodic_boundaries()) {
      const cvm::real intrinsic = colvars[i]->period;
      const cvm::real span = colvars[i]->upper_boundary.real_value - colvars[i]->lower_boundary.real_value;
      const cvm::real tol = 1.0e-8 * std::max(cvm::real(1.0), std::fabs(intrinsic));
      if (!fk_finite(intrinsic) || intrinsic <= 0.0 || std::fabs(span - intrinsic) > tol)
        return cvmodule->error("FK: periodic colvar \"" + colvars[i]->name +
          "\" must span exactly one intrinsic period.", COLVARS_INPUT_ERROR);
      fk_period_[i] = intrinsic;
    } else if (colvars[i]->is_enabled(f_cv_periodic) &&
               !(colvars[i]->is_enabled(f_cv_lower_boundary) &&
                 colvars[i]->is_enabled(f_cv_upper_boundary))) {
      const cvm::real intrinsic = colvars[i]->period;
      if (!fk_finite(intrinsic) || intrinsic <= 0.0)
        return cvmodule->error("FK: periodic colvar \"" + colvars[i]->name +
          "\" has an invalid intrinsic period.", COLVARS_INPUT_ERROR);
      fk_period_[i] = intrinsic;
    } else if (colvars[i]->is_enabled(f_cv_periodic)) {
      // Partial window: the kernels treat it as flat but the spring wraps by the full
      // period; the two agree only up to half a period.
      const cvm::real intrinsic = colvars[i]->period;
      const cvm::real span = colvars[i]->upper_boundary.real_value
                           - colvars[i]->lower_boundary.real_value;
      const cvm::real tol = 1.0e-8 * std::max(cvm::real(1.0), std::fabs(intrinsic));
      if (fk_finite(intrinsic) && intrinsic > 0.0 && span > 0.5 * intrinsic + tol)
        return cvmodule->error("FK: the window of periodic colvar \"" + colvars[i]->name + "\" spans " +
          cvm::to_str(span) + ", more than half its period " + cvm::to_str(intrinsic) + ": the kernels "
          "treat a window as flat and the spring wraps by the period.  Use one full period or at most "
          "half.", COLVARS_INPUT_ERROR);
      // The colvar still wraps at its native seam, which may lie at the window's edge,
      // so values are mapped to the chart of one period centered on the window.  A seam
      // inside the window is refused: reflecting boundaries cannot confine a coordinate
      // that wraps there.
      if (!(fk_finite(intrinsic) && intrinsic > 0.0)) continue;
      cvm::real const lo = colvars[i]->lower_boundary.real_value;
      cvm::real const seam = colvars[i]->wrap_center + 0.5 * intrinsic +
        intrinsic * (std::floor((lo - colvars[i]->wrap_center - 0.5 * intrinsic) / intrinsic) + 1.0);
      if (seam > lo + tol && seam < colvars[i]->upper_boundary.real_value - tol)
        return cvmodule->error("FK: the window [" + cvm::to_str(lo) + ", " +
          cvm::to_str(colvars[i]->upper_boundary.real_value) + "] of periodic colvar \"" +
          colvars[i]->name + "\" contains its wrapping point " + cvm::to_str(seam) +
          ".  Move that point out of the window with the component's wrapAround.",
          COLVARS_INPUT_ERROR);
      fk_chart_period_[i] = intrinsic;
      fk_chart_center_[i] = 0.5 * (colvars[i]->lower_boundary.real_value +
                                   colvars[i]->upper_boundary.real_value);
      cvmodule->log("FK NOTE: colvar \"" + colvars[i]->name + "\" is a window of a periodic colvar; FK "
                    "takes its values on [" + cvm::to_str(fk_chart_center_[i] - 0.5 * intrinsic) + ", " +
                    cvm::to_str(fk_chart_center_[i] + 0.5 * intrinsic) + ").");
    }
  }

  // Axis domain: the colvar boundaries, or one period around wrap_center.
  fk_dom_lo_.assign(d, 0.0);
  fk_dom_hi_.assign(d, 0.0);
  fk_dom_len_.assign(d, 0.0);
  for (size_t i = 0; i < d; ++i) {
    if (fk_period_[i] > 0.0 &&
        !(colvars[i]->is_enabled(f_cv_lower_boundary) && colvars[i]->is_enabled(f_cv_upper_boundary))) {
      fk_dom_lo_[i] = colvars[i]->wrap_center - 0.5 * fk_period_[i];
      fk_dom_hi_[i] = fk_dom_lo_[i] + fk_period_[i];
    } else {
      fk_dom_lo_[i] = colvars[i]->lower_boundary.real_value;
      fk_dom_hi_[i] = colvars[i]->upper_boundary.real_value;
    }
    // Without both boundaries the values above are placeholders: no domain, so no cell list.
    bool const bounded = colvars[i]->is_enabled(f_cv_lower_boundary) &&
                         colvars[i]->is_enabled(f_cv_upper_boundary);
    fk_dom_len_[i] = (fk_period_[i] > 0.0) ? fk_period_[i]
                                            : (bounded ? fk_dom_hi_[i] - fk_dom_lo_[i] : 0.0);
  }
  fk_frozen_cell_list_valid_ = false;

  // Advice: lambda (or an external axis, which has no spring) of a non-periodic axis is
  // confined only by reflecting boundaries.
  for (size_t i = 0; i < d; ++i) {
    std::string const cv = "colvar \"" + colvars[i]->name + "\"";
    if ((fk_axis_czar_[i] || fk_axis_external_[i]) && !(fk_period_[i] > 0.0) &&
        !(colvars[i]->is_enabled(f_cv_lower_boundary) && colvars[i]->is_enabled(f_cv_upper_boundary) &&
          colvars[i]->is_enabled(f_cv_reflecting_lower_boundary) &&
          colvars[i]->is_enabled(f_cv_reflecting_upper_boundary)))
      cvmodule->log("FK WARNING: nothing confines the extended coordinate of " + cv + ": set lowerBoundary, "
                    "upperBoundary and both reflecting boundaries (walls act on the colvar, not on lambda, "
                    "unless bypassExtendedLagrangian is off).");
    // A delayed total force holds the forces of all biases; FK removes only its own, and on
    // a bounded axis samples only inside the boundaries.
    if (fk_axis_delayed_[i] && !colvars[i]->is_enabled(f_cv_subtract_applied_force)) {
      bool const bounded = !(fk_period_[i] > 0.0) && colvars[i]->is_enabled(f_cv_lower_boundary) &&
                           colvars[i]->is_enabled(f_cv_upper_boundary);
      cvmodule->log(bounded
        ? "FK NOTE: the total force on " + cv + " includes the force of any other bias on it, which FK would "
          "learn and cancel where it acts inside lowerBoundary and upperBoundary (walls at the boundaries are "
          "harmless): if one is used there, set subtractAppliedForce on in that colvar."
        : "FK NOTE: the total force on " + cv + " includes the force of any other bias on it (e.g. "
          "harmonicWalls), which FK would learn and cancel: if one is used, set subtractAppliedForce on in that "
          "colvar.");
    }
  }

  // Width cap = sigmaMaxFactor x anchor width (final cap in compute_sigma_max_eff_).
  get_keyval(conf, "sigmaMaxFactor", fk_sigma_max_factor_, fk_sigma_max_factor_);
  if (!fk_finite(fk_sigma_max_factor_) || fk_sigma_max_factor_ < 1.0)
    return cvmodule->error("FK: sigmaMaxFactor must be finite and >= 1.", COLVARS_INPUT_ERROR);
  // nlistSkin only affects speed; z0SampleCap changes Z0 on large pools and is part of
  // the restart fingerprint.
  get_keyval(conf, "nlistSkin",   fk_nlist_skin_,     fk_nlist_skin_);
  if (!fk_finite(fk_nlist_skin_) || fk_nlist_skin_ <= 0.0)
    return cvmodule->error("FK: nlistSkin must be finite and > 0.", COLVARS_INPUT_ERROR);
  get_keyval(conf, "z0SampleCap", fk_z0_sample_cap_,  fk_z0_sample_cap_);
  // Z0 needs at least fk_z0_min_centers densities, so a smaller cap would never arm it.
  if (fk_z0_sample_cap_ < 0 ||
      (fk_z0_sample_cap_ > 0 &&
       static_cast<size_t>(fk_z0_sample_cap_) < fk_z0_min_centers))
    return cvmodule->error("FK: z0SampleCap must be 0 (all kernel centers) or at least " +
                           cvm::to_str(fk_z0_min_centers) + "; Z0 is taken from at least " +
                           cvm::to_str(fk_z0_min_centers) + " kernel densities, so a smaller "
                           "cap would never arm the exploration term.", COLVARS_INPUT_ERROR);
  // Zero-mean gauge on periodic axes (see colvarbias_fk.h): on by default up to 2D;
  // above, its cost per refresh grows quickly, so it must be requested.
  bool const zm_given =
    get_keyval(conf, "zeroMeanPeriodic", fk_zero_mean_periodic_, (d <= 2));

  // smp threads the Z0 median; Z0 does not depend on the thread count.
  get_keyval_feature(this, conf, "smp", f_cvb_smp, is_enabled(f_cvb_smp));

  sigma_max_eff_.assign(num_variables(), 0.0);
  for (size_t i = 0; i < num_variables(); ++i)
    if (fk_period_[i] > 0.0 && fk_sigma_min_v_[i] > periodic_width_cap_(i))
      return cvmodule->error("FK: sigmaMin[" + cvm::to_str(i) + "]=" +
                                cvm::to_str(fk_sigma_min_v_[i]) + " exceeds the periodic "
                                "width limit min(period/6, period/(2 nsigmaCut)) = " +
                                cvm::to_str(periodic_width_cap_(i)) + " of periodic colvar \"" +
                                colvars[i]->name + "\"; no kernel may be wider.  Lower sigmaMin "
                                "(or nsigmaCut).", COLVARS_INPUT_ERROR);
  // An explicit sigma0 is the anchor; an adaptive one is set when the warmup ends.
  if (!fk_adaptive_sigma_) {
    for (size_t i = 0; i < num_variables(); ++i) {
      if (fk_period_[i] > 0.0 && sigma0_[i] > 0.25 * fk_period_[i])
        return cvmodule->error("FK: sigma0[" + cvm::to_str(i) + "]=" +
                          cvm::to_str(sigma0_[i]) + " exceeds 0.25*period (" +
                          cvm::to_str(0.25 * fk_period_[i]) + ").",
                          COLVARS_INPUT_ERROR);
    }
    fk_sigma0_anchor_ = sigma0_;
    int const cap_err = compute_sigma_max_eff_(true);
    if (cap_err != COLVARS_OK) return cap_err;
  }

  if (fk_extended_mode_) {
    std::ostringstream s;
    s << "FK: spring constants";
    for (size_t i = 0; i < d; ++i) s << " " << fk_kappa_[i];
    cvmodule->log(s.str());
  }
  bool any_periodic = false;
  for (size_t i = 0; i < d; ++i) any_periodic = any_periodic || (fk_period_[i] > 0.0);
  if (any_periodic && !fk_zero_mean_periodic_ && !zm_given)
    cvmodule->log("FK NOTE: zeroMeanPeriodic is off by default above two colvars (its cost per refresh "
                  "grows fast); set it on to remove the mean of the force around each periodic colvar.");

  // The fingerprint checked on restart.
  fk_kbt_init_ = cvmodule->proxy->boltzmann() * cvmodule->proxy->target_temperature();
  fk_config_fingerprint_ = compute_configuration_fingerprint_();

  return COLVARS_OK;
}


// Signed minimum-image difference a - b on axis i (half of colvar::dist2_lgrad for a
// periodic scalar colvar); a partial window is flat.
cvm::real colvarbias_fk::wrap_diff_(size_t i, cvm::real a, cvm::real b) const
{
  cvm::real d = a - b;
  const cvm::real P = (i < fk_period_.size()) ? fk_period_[i] : 0.0;
  if (P > 0.0) d -= P * std::floor(d / P + 0.5);   // nearest periodic image
  return d;
}

cvm::real colvarbias_fk::wrap_val_(size_t i, cvm::real x) const
{
  const cvm::real P = (i < fk_period_.size()) ? fk_period_[i] : 0.0;
  if (P > 0.0) {
    const cvm::real lo = (i < fk_dom_lo_.size()) ? fk_dom_lo_[i] : 0.0;
    cvm::real y = std::fmod(x - lo, P);
    if (y < 0.0) y += P;
    return lo + y;
  }
  return chart_val_(i, x);
}

// On a partial window, the image of x nearest the window center; a value already on the
// chart is returned bit for bit.
cvm::real colvarbias_fk::chart_val_(size_t i, cvm::real x) const
{
  const cvm::real P = (i < fk_chart_period_.size()) ? fk_chart_period_[i] : 0.0;
  if (!(P > 0.0)) return x;
  const cvm::real k = std::floor((x - fk_chart_center_[i]) / P + 0.5);
  return (k == 0.0) ? x : x - k * P;
}

// Clamp a kernel width for axis i between sigmaMin and its cap.
cvm::real colvarbias_fk::clamp_sigma_(size_t i, cvm::real s) const
{
  if (s < fk_sigma_min_v_[i]) s = fk_sigma_min_v_[i];
  if (i < sigma_max_eff_.size() && sigma_max_eff_[i] > 0.0 && s > sigma_max_eff_[i])
    s = sigma_max_eff_[i];
  return s;
}


// Widest periodic kernel: nsigmaCut widths within half a period, and at most period/6.
cvm::real colvarbias_fk::periodic_width_cap_(size_t i) const
{
  return std::min(fk_period_[i] / 6.0, fk_period_[i] / (2.0 * fk_nsigmacut_));
}


// Width cap: sigmaMaxFactor x anchor, at most periodic_width_cap_() on periodic axes; a
// larger sigmaMin raises it (init keeps sigmaMin within the periodic limit).
int colvarbias_fk::compute_sigma_max_eff_(bool verbose)
{
  sigma_max_eff_.assign(num_variables(), 0.0);
  for (size_t i = 0; i < num_variables(); ++i) {
    cvm::real const anchor = anchor_(i);
    cvm::real cap = fk_sigma_max_factor_ * anchor;   // fixed anchor, not the live base width
    bool const periodic = fk_period_[i] > 0.0;
    cvm::real const dom_cap = periodic ? periodic_width_cap_(i) : 0.0;
    if (periodic && dom_cap < cap) cap = dom_cap;
    if (!fk_finite(cap) || cap <= 0.0) {
      return cvmodule->error("FK: invalid effective sigma cap for axis " +
                                cvm::to_str(i) + ".", COLVARS_INPUT_ERROR);
    }
    std::string const axis = "axis " + cvm::to_str(i) + " (" + colvars[i]->name + "): ";
    if (verbose && periodic && anchor > dom_cap)
      cvmodule->log("FK NOTE: " + axis + "base width " + cvm::to_str(anchor) +
                    " exceeds the periodic width limit min(period/6, period/(2 nsigmaCut)) = " +
                    cvm::to_str(dom_cap) + "; kernel widths stay capped there, so that their "
                    "support ends before the antipode.");
    cvm::real const user_floor = fk_sigma_min_v_[i];
    if (user_floor > cap) {
      if (verbose)
        cvmodule->log("FK NOTE: " + axis + "sigmaMin " + cvm::to_str(user_floor) +
                      " exceeds the width cap " + cvm::to_str(cap) + " (sigmaMaxFactor x "
                      "base width" + std::string(periodic ? ", at most the periodic width limit" : "") +
                      "); the cap is raised to sigmaMin.");
      cap = user_floor;
    }
    sigma_max_eff_[i] = cap;
  }
  return COLVARS_OK;
}


// Warmup end: sigma0_ becomes each axis's spread, then the anchor and caps are fixed.
int colvarbias_fk::finalize_adaptive_sigma_()
{
  const cvm::real n = fk_adaptive_n_;
  std::ostringstream s;
  s << "FK: adaptiveSigma warmup complete after " << fk_adaptive_n_
    << " samples; measured sigma0 (CV units):";
  for (size_t i = 0; i < num_variables(); ++i) {
    cvm::real std_i = (n > 1.0) ? std::sqrt(std::max(cvm::real(0), fk_av_M2_[i]) / (n - 1.0)) : 0.0;
    // Spread < 1% of sigmaMin (without it, < 1e-6 of the colvar's width): use sigmaMin or the width.
    cvm::real const floor = fk_sigma_min_v_[i];
    cvm::real const width = (fk_finite(colvars[i]->width) && colvars[i]->width > 0.0)
                              ? colvars[i]->width : 1.0;
    cvm::real const ref = (floor > 0.0) ? floor : width;
    bool const degenerate = !fk_finite(std_i) ||
                            ((floor > 0.0) ? (std_i < 0.01 * floor) : !(std_i > 1e-6 * width));
    if (degenerate) {
      cvmodule->log("FK WARNING: adaptive warmup of axis " + cvm::to_str(i) + " (" +
                    colvars[i]->name + ") measured a degenerate width " +
                    cvm::to_str(std_i) + "; using " + cvm::to_str(ref) +
                    ((floor > 0.0) ? " (sigmaMin)" : " (the colvar width)") + " instead.");
      std_i = ref;
    }
    sigma0_[i] = std_i;
    s << " " << std_i;
  }
  // Clamp to a quarter period, then fix the anchor (alpha, width cap, merge limit).
  clamp_periodic_sigma0_();
  fk_sigma0_anchor_ = sigma0_;
  int const cap_err = compute_sigma_max_eff_(true);
  if (cap_err != COLVARS_OK) return cap_err;
  fk_adaptive_done_ = true;
  s << "  (kept as the base width for the rest of the run)";
  cvmodule->log(s.str());
  return COLVARS_OK;
}


// Keep periodic base widths within a quarter period; a wrapped spread can be huge.
void colvarbias_fk::clamp_periodic_sigma0_()
{
  for (size_t i = 0; i < num_variables(); ++i) {
    if (fk_period_[i] > 0.0) {
      const cvm::real cap = 0.25 * fk_period_[i];
      if (sigma0_[i] > cap) sigma0_[i] = cap;
    }
  }
}


// NW mean force at lambda over the frozen field; weights are Gaussians shifted to zero
// value and slope at the cutoff.  Also gives the density Z and, if asked, its gradient.
void colvarbias_fk::evaluate_nw_force_(std::vector<cvm::real> const &lambda,
                                       std::vector<cvm::real>       &ghat,
                                       cvm::real                    &Z_out,
                                       std::vector<cvm::real>       *dZ_out,
                                       std::vector<size_t>    const *nlist) const
{
  const size_t d = num_variables();
  ghat.assign(d, 0.0);
  Z_out = 0.0;
  if (dZ_out) dZ_out->assign(d, 0.0);
  if (f_count_ == 0) return;

  const cvm::real cutoff2 = fk_nsigmacut_ * fk_nsigmacut_;
  cvm::real Z_nw = 0.0;

  // With a neighbor list only its kernels can be within the cutoff.
  const size_t niter = nlist ? nlist->size() : f_count_;
  for (size_t jj = 0; jj < niter; ++jj) {
    const size_t k = nlist ? (*nlist)[jj] : jj;
    if (k >= f_count_) continue;
    cvm::real const *c   = &f_center_[k * d];
    cvm::real const *s2  = &f_sig2_[k * d];
    cvm::real d2 = 0.0;
    for (size_t i = 0; i < d; ++i) {
      const cvm::real dd = wrap_diff_(i, lambda[i], c[i]);
      d2 += dd * dd / s2[i];
    }
    if (d2 > cutoff2) continue;
    // phi = (w - vc) - vc (cut2 - d2) / 2 has zero value and slope at the cutoff.
    const cvm::real w_raw = std::exp(-0.5 * d2);
    const cvm::real vc  = fk_val_at_cutoff_;
    const cvm::real phi = (w_raw - vc) - vc * 0.5 * (cutoff2 - d2);
    if (phi <= 1e-300) continue;
    const cvm::real wPhi  = phi * f_Nk_[k] * f_alpha_[k];
    Z_nw += wPhi;
    cvm::real const *mu = &f_mu_[k * d];
    for (size_t i = 0; i < d; ++i) ghat[i] += wPhi * mu[i];
    // d phi / d lambda: the plain Gaussian gradient with w replaced by w - vc.
    if (dZ_out) {
      const cvm::real coef = f_Nk_[k] * f_alpha_[k] * (w_raw - vc);
      for (size_t i = 0; i < d; ++i) {
        const cvm::real dd = wrap_diff_(i, lambda[i], c[i]);
        (*dZ_out)[i] -= coef * dd / s2[i];
      }
    }
  }
  Z_out = Z_nw;
  if (Z_nw <= 1e-300) {
    ghat.assign(d, 0.0);
    return;
  }
  for (size_t i = 0; i < d; ++i) ghat[i] = ghat[i] / Z_nw;
}


// Zero-mean gauge (see colvarbias_fk.h).  fk_gauge_n_[i]: points along periodic axis i
// and slice positions along the other axes.

// Index of a slice of periodic axis i, flattened over the other axes in order.
size_t colvarbias_fk::gauge_slice_key_(size_t i, std::vector<size_t> const &idx) const
{
  size_t k = 0;
  for (size_t j = 0; j < num_variables(); ++j) {
    if (j == i) continue;
    k = k * fk_gauge_n_[i][j] + idx[j];
  }
  return k;
}


// Gauge correction for periodic axis i at lam, interpolated linearly between slice means
// so the force does not jump; incompletely covered slices count as zero.
cvm::real colvarbias_fk::slice_gauge_at_(size_t i, std::vector<cvm::real> const &lam) const
{
  if (i >= fk_slice_gauge_.size() || fk_slice_gauge_[i].empty()) return 0.0;
  size_t const d = num_variables();
  if (d == 1) return fk_slice_ok_[i][0] ? fk_slice_gauge_[i][0] : 0.0;
  std::vector<size_t> const &n = fk_gauge_n_[i];
  // Scratch vectors are members, so this per-step call does not allocate.
  std::vector<size_t> &other = fk_gs_other_, &b0 = fk_gs_b0_, &idx = fk_gs_idx_;
  std::vector<char> &virt_lo = fk_gs_virt_lo_, &virt_hi = fk_gs_virt_hi_;
  std::vector<cvm::real> &fr = fk_gs_fr_;
  other.clear(); b0.clear(); fr.clear(); virt_lo.clear(); virt_hi.clear();
  idx.assign(d, 0);
  for (size_t j = 0; j < d; ++j) {
    if (j == i) continue;
    cvm::real const nj = static_cast<cvm::real>(n[j]);
    cvm::real t = (lam[j] - fk_gauge_lo_[j]) / fk_gauge_len_[j] * nj - 0.5;
    char lo_virtual = 0, hi_virtual = 0;
    size_t bj = 0;
    cvm::real f = 0.0;
    if (fk_period_[j] > 0.0) {
      t -= nj * std::floor(t / nj);                 // wrap into the slice range
      cvm::real const fl = std::floor(t);
      bj = static_cast<size_t>(fl);
      f = t - fl;
      if (bj >= n[j]) { bj = 0; f = 0.0; }          // rounded up to the end, so slice 0
    } else {
      // Past the edge slices, ramp to zero over one spacing; do not extend the edge.
      if (t <= -1.0 || t >= nj) return 0.0;
      if (t < 0.0) {
        lo_virtual = 1; bj = 0; f = t + 1.0;        // between the virtual slice and slice 0
      } else if (t > nj - 1.0) {
        hi_virtual = 1; bj = n[j] - 1; f = t - (nj - 1.0);   // between the last and virtual slices
      } else {
        cvm::real const fl = std::floor(t);
        bj = static_cast<size_t>(fl);
        f = t - fl;
        if (bj >= n[j] - 1) { bj = n[j] - 1; f = 0.0; }
      }
    }
    other.push_back(j);
    b0.push_back(bj);
    fr.push_back(f);
    virt_lo.push_back(lo_virtual);
    virt_hi.push_back(hi_virtual);
  }
  cvm::real acc = 0.0, wsum = 0.0;
  size_t const corners = static_cast<size_t>(1) << other.size();
  for (size_t c = 0; c < corners; ++c) {
    cvm::real w = 1.0;
    bool valid = true;
    for (size_t m = 0; m < other.size(); ++m) {
      bool const hi = ((c >> m) & 1u) != 0;
      w *= hi ? fr[m] : (1.0 - fr[m]);
      size_t bj = b0[m];
      if (virt_lo[m]) {
        if (!hi) valid = false;                     // virtual slice below the first
      } else if (hi) {
        if (virt_hi[m]) valid = false;              // virtual slice above the last
        else ++bj;
      }
      size_t const nj = n[other[m]];
      if (bj >= nj) bj = (fk_period_[other[m]] > 0.0) ? bj - nj : nj - 1;
      idx[other[m]] = bj;
    }
    if (w == 0.0) continue;
    wsum += w;
    if (!valid) continue;
    size_t const k = gauge_slice_key_(i, idx);
    if (fk_slice_ok_[i][k]) acc += w * fk_slice_gauge_[i][k];
  }
  return (wsum > 0.0) ? acc / wsum : 0.0;
}


// Gauge slice means.  The circulation around each periodic loop must vanish, so each
// mean is a plain average over 1.5 x length / merge width points (8 to 256); only fully
// covered loops count.
void colvarbias_fk::refresh_gauge_()
{
  size_t const d = num_variables();
  fk_slice_gauge_.assign(d, std::vector<cvm::real>());
  fk_slice_ok_.assign(d, std::vector<char>());
  fk_gauge_n_.assign(d, std::vector<size_t>(d, 1));
  if (!fk_zero_mean_periodic_ || f_count_ == 0) return;
  bool any_periodic = false;
  for (size_t i = 0; i < d; ++i) any_periodic = any_periodic || (fk_period_[i] > 0.0);
  if (!any_periodic) return;

  // Extent: one period, or the frozen kernels out to their cutoff (non-periodic).
  cvm::real const cut2 = fk_nsigmacut_ * fk_nsigmacut_;
  cvm::real const vc = fk_val_at_cutoff_;
  std::vector<cvm::real> const &sig = (sigma_merge_.size() == d) ? sigma_merge_ : sigma0_;
  fk_gauge_lo_.assign(d, 0.0);
  fk_gauge_len_.assign(d, 0.0);
  std::vector<cvm::real> fine(d, 0.0);    // resolvable points per axis
  for (size_t j = 0; j < d; ++j) {
    cvm::real lo = 0.0, len = 0.0;
    if (fk_period_[j] > 0.0) {
      lo = fk_dom_lo_[j];
      len = fk_period_[j];
    } else {
      cvm::real hi = 0.0;
      for (size_t k = 0; k < f_count_; ++k) {
        cvm::real const r = fk_nsigmacut_ * std::sqrt(f_sig2_[k * d + j]);
        cvm::real const a = f_center_[k * d + j] - r, b = f_center_[k * d + j] + r;
        if (k == 0 || a < lo) lo = a;
        if (k == 0 || b > hi) hi = b;
      }
      len = hi - lo;
    }
    if (!fk_finite(lo) || !fk_finite(len) || !(len > 0.0)) return;
    fk_gauge_lo_[j] = lo;
    fk_gauge_len_[j] = len;
    cvm::real const sj = (j < sig.size() && sig[j] > 0.0) ? sig[j] : len;
    fine[j] = std::ceil(1.5 * len / sj);
  }

  size_t const slice_cap = 256, slice_budget = 4096;
  for (size_t i = 0; i < d; ++i) {
    if (!(fk_period_[i] > 0.0)) continue;
    std::vector<size_t> &n = fk_gauge_n_[i];
    n[i] = static_cast<size_t>(std::max(cvm::real(8.0), std::min(cvm::real(256.0), fine[i])));
    size_t nslices = 1;
    for (size_t j = 0; j < d; ++j) {
      if (j == i) continue;
      n[j] = static_cast<size_t>(std::max(cvm::real(1.0),
                                          std::min(static_cast<cvm::real>(slice_cap), fine[j])));
    }
    while (true) {
      nslices = 1;
      for (size_t j = 0; j < d; ++j) {
        if (j == i) continue;
        if (nslices > slice_budget) break;          // already over budget; avoid overflow
        nslices *= n[j];
      }
      if (nslices <= slice_budget) break;
      size_t big = (i == 0) ? 1 : 0;
      for (size_t j = 0; j < d; ++j) if (j != i && n[j] > n[big]) big = j;
      n[big] = std::max(static_cast<size_t>(1), (n[big] * 3) / 4);
    }
    size_t const ni = n[i];
    std::vector<cvm::real> acc_z(nslices * ni, 0.0), acc_g(nslices * ni, 0.0);

    // Scatter each kernel onto the grid points within its cutoff (the Gaussian
    // factorizes over axes); this equals evaluating the field at every point.
    struct hit { size_t index; cvm::real d2; cvm::real e; };
    std::vector<std::vector<hit> > hits(d);
    std::vector<size_t> pos(d, 0);
    for (size_t k = 0; k < f_count_; ++k) {
      bool empty = false;
      for (size_t j = 0; j < d && !empty; ++j) {
        std::vector<hit> &h = hits[j];
        h.clear();
        size_t const nj = n[j];
        cvm::real const dj = fk_gauge_len_[j] / static_cast<cvm::real>(nj);
        cvm::real const s2 = f_sig2_[k * d + j];
        cvm::real const c = f_center_[k * d + j];
        cvm::real const reach = fk_nsigmacut_ * std::sqrt(s2) / dj;
        cvm::real const t = (c - fk_gauge_lo_[j]) / dj - 0.5;
        if (fk_period_[j] > 0.0 && 2.0 * reach + 1.0 >= static_cast<cvm::real>(nj)) {
          for (size_t p = 0; p < nj; ++p) {
            cvm::real const q = fk_gauge_lo_[j] + dj * (static_cast<cvm::real>(p) + 0.5);
            cvm::real const dd = wrap_diff_(j, q, c);
            cvm::real const d2 = dd * dd / s2;
            if (d2 <= cut2) h.push_back(hit{p, d2, std::exp(-0.5 * d2)});
          }
        } else {
          long long p0 = static_cast<long long>(std::ceil(t - reach));
          long long p1 = static_cast<long long>(std::floor(t + reach));
          if (!(fk_period_[j] > 0.0)) {
            p0 = std::max(p0, 0LL);
            p1 = std::min(p1, static_cast<long long>(nj) - 1);
          }
          for (long long pp = p0; pp <= p1; ++pp) {
            long long const nn = static_cast<long long>(nj);
            size_t const p = static_cast<size_t>(((pp % nn) + nn) % nn);
            cvm::real const q = fk_gauge_lo_[j] + dj * (static_cast<cvm::real>(p) + 0.5);
            cvm::real const dd = wrap_diff_(j, q, c);
            cvm::real const d2 = dd * dd / s2;
            if (d2 <= cut2) h.push_back(hit{p, d2, std::exp(-0.5 * d2)});
          }
        }
        empty = h.empty();
      }
      if (empty) continue;
      cvm::real const wk = f_Nk_[k] * f_alpha_[k];
      cvm::real const mui = f_mu_[k * d + i];
      std::fill(pos.begin(), pos.end(), 0);
      while (true) {
        cvm::real d2o = 0.0, eo = 1.0;
        size_t line = 0;
        for (size_t j = 0; j < d; ++j) {
          if (j == i) continue;
          hit const &hj = hits[j][pos[j]];
          d2o += hj.d2;
          eo *= hj.e;
          line = line * n[j] + hj.index;
        }
        if (d2o <= cut2) {
          for (hit const &hp : hits[i]) {
            cvm::real const d2 = d2o + hp.d2;
            if (d2 > cut2) continue;
            cvm::real const phi = (eo * hp.e - vc) - vc * 0.5 * (cut2 - d2);
            if (phi <= 1e-300) continue;
            cvm::real const wp = phi * wk;
            acc_z[line * ni + hp.index] += wp;
            acc_g[line * ni + hp.index] += wp * mui;
          }
        }
        size_t j = 0;
        for (; j < d; ++j) {
          if (j == i) continue;
          if (++pos[j] < hits[j].size()) break;
          pos[j] = 0;
        }
        if (j == d) break;
      }
    }

    fk_slice_gauge_[i].assign(nslices, 0.0);
    fk_slice_ok_[i].assign(nslices, 0);
    for (size_t l = 0; l < nslices; ++l) {
      cvm::real g = 0.0;
      bool complete = true;
      for (size_t p = 0; p < ni; ++p) {
        cvm::real const z = acc_z[l * ni + p];
        if (z > 1e-300 && fk_finite(z)) {
          g += acc_g[l * ni + p] / z;
        } else {
          complete = false;
        }
      }
      if (!complete) continue;
      cvm::real const v = g / static_cast<cvm::real>(ni);
      if (!fk_finite(v)) continue;
      fk_slice_gauge_[i][l] = v;
      fk_slice_ok_[i][l] = 1;
    }
  }
}


// Z0, the exploration reference density: median frozen density at kernel centers.
void colvarbias_fk::refresh_z0_()
{
  // Arm the exploration term only after 64 samples and fk_z0_min_centers kernels.
  if (fk_biasfactor_ <= 1.0)        { fk_z0_ = 1.0; return; }
  if (frozen_.empty())              return;        // keep the previous Z0
  if (fk_total_n_ < 64.0 || frozen_.size() < fk_z0_min_centers)  return;
  // At most fk_z0_sample_cap_ centers, so the cost stays linear in the pool size.
  const size_t M = frozen_.size();
  const size_t cap = (fk_z0_sample_cap_ > 0) ? static_cast<size_t>(fk_z0_sample_cap_) : M;
  const bool exact = (M <= cap);
  // Densities are computed serially and the median ignores order: thread-independent.
  std::vector<size_t> sample_idx;
  if (exact) {
    sample_idx.reserve(M);
    for (size_t k = 0; k < M; ++k) sample_idx.push_back(k);
  } else {
    // Smallest hashed IDs, stable across removals and restarts (unlike storage order).
    std::vector<std::pair<unsigned long long, size_t> > h;
    h.reserve(M);
    for (size_t k = 0; k < M; ++k)
      h.push_back(std::make_pair(splitmix64_(frozen_[k].id), k));
    std::nth_element(h.begin(), h.begin() + cap, h.end());
    sample_idx.reserve(cap);
    for (size_t j = 0; j < cap; ++j) sample_idx.push_back(h[j].second);
  }

  // One density per sampled center, each written to its own entry; the proxy's parallel loop is
  // used for enough centers, and the median below does not depend on the threads.
  std::vector<cvm::real> z_buf(sample_idx.size(), 0.0);
  std::function<int(int)> const density = [&](int jj) {
    z_buf[jj] = evaluate_frozen_density_cell_list_(frozen_[sample_idx[jj]].center);
    return COLVARS_OK;
  };
  int const n_centers = static_cast<int>(sample_idx.size());
  int const n_threads = is_enabled(f_cvb_smp) ? cvmodule->proxy->smp_num_threads() : 1;
  if (n_threads < 2 || n_centers < 2 * n_threads ||
      cvmodule->proxy->smp_loop(n_centers, density) != COLVARS_OK) {
    for (int jj = 0; jj < n_centers; ++jj) density(jj);
  }
  std::vector<cvm::real> centers_Z;
  centers_Z.reserve(sample_idx.size());
  for (cvm::real z : z_buf)
    if (z > 0.0 && fk_finite(z)) centers_Z.push_back(z);
  if (centers_Z.size() < fk_z0_min_centers) return;   // too few nonzero densities
  std::sort(centers_Z.begin(), centers_Z.end());
  cvm::real med = centers_Z[centers_Z.size() / 2];
  if ((centers_Z.size() % 2) == 0)
    med = 0.5 * centers_Z[centers_Z.size()/2 - 1] + 0.5 * med;
  // Floor relative to the peak, not a fixed value depending on units and dimension.
  const cvm::real zc_max = centers_Z.back();
  const cvm::real z_floor = std::max(zc_max * 1.0e-18, cvm::real(1.0e-300));
  fk_z0_ = (med < z_floor) ? z_floor : med;
  fk_z0_ready_ = true;
}


int colvarbias_fk::collect_force_sample_(std::vector<cvm::real> &lambda,
                                         std::vector<cvm::real> &estimator,
                                         std::vector<cvm::real> &force) const
{
  const size_t d = num_variables();
  lambda.assign(d, 0.0);
  estimator.assign(d, 0.0);
  force.assign(d, 0.0);

  for (size_t i = 0; i < d; ++i) {
    // Partial periodic windows go on their chart (see chart_val_).
    lambda[i] = chart_val_(i, colvar_values[i].real_value);
    if (fk_axis_czar_[i]) {
      // Spring force on lambda, as Colvars computes it (periodic distance included).
      colvarvalue const &z = colvars[i]->actual_value();
      estimator[i] = chart_val_(i, z.real_value);
      force[i] = (-0.5 * fk_kappa_[i]) *
                 colvars[i]->dist2_lgrad(colvar_values[i], z).real_value;
    } else {
      estimator[i] = lambda[i];
      if (fk_axis_external_[i]) {
        // alchLambda: -dE/dlambda only, without indirect alchemical bias terms.  NAMD
        // reports the value of an earlier step, paired with the current lambda as in ABF.
        cvm::real dE_dlambda = 0.0;
        int const err = cvmodule->proxy->get_dE_dlambda(&dE_dlambda);
        if (err != COLVARS_OK) return err;
        force[i] = -dE_dlambda;
      } else if (!fk_axis_delayed_[i]) {
        force[i] = colvars[i]->total_force().real_value;
      }
      // A delayed axis gets its force on the next step this bias runs.
    }
    if (!fk_axis_delayed_[i] && !fk_finite(force[i]))
      return cvmodule->error("FK: the force on colvar \"" + colvars[i]->name + "\" is not finite at step " +
                             cvm::to_str(cvmodule->step_absolute()) + ".", COLVARS_ERROR);
  }
  return COLVARS_OK;
}


bool colvarbias_fk::outside_ordinary_domain_(std::vector<cvm::real> const &x) const
{
  // The total force beyond the boundaries holds the force of whatever keeps the colvar
  // inside them (walls), which FK must neither learn nor cancel.
  for (size_t i = 0; i < num_variables(); ++i) {
    if (fk_axis_czar_[i] || fk_axis_external_[i] || fk_period_[i] > 0.0) continue;
    if (!(colvars[i]->is_enabled(f_cv_lower_boundary) && colvars[i]->is_enabled(f_cv_upper_boundary))) continue;
    if (x[i] < fk_dom_lo_[i] || x[i] > fk_dom_hi_[i]) return true;
  }
  return false;
}


int colvarbias_fk::deposit_aligned_sample_(
    std::vector<cvm::real> const &lambda,
    std::vector<cvm::real> const &estimator,
    std::vector<cvm::real> const &force,
    cvm::step_number sample_step)
{
  const size_t d = num_variables();
  // A step that is processed twice deposits only once.
  if (sample_step == fk_last_accum_step_) return COLVARS_OK;

  std::vector<cvm::real> &q = fk_dep_q_, &q_est = fk_dep_q_est_, &f_lambda = fk_dep_f_;
  q.assign(lambda.begin(), lambda.end());
  q_est.assign(estimator.begin(), estimator.end());
  f_lambda.assign(force.begin(), force.end());
  for (size_t i = 0; i < d; ++i) {
    q[i] = wrap_val_(i, q[i]);
    q_est[i] = wrap_val_(i, q_est[i]);
    cvm::real const mc = fk_muxclamp_v_[i];
    ++fk_mux_clip_total_;
    if (f_lambda[i] > mc) {
      f_lambda[i] = mc;
      ++fk_mux_clip_hits_;
    } else if (f_lambda[i] < -mc) {
      f_lambda[i] = -mc;
      ++fk_mux_clip_hits_;
    }
  }

  add_sample_(false, q, f_lambda);
  if (fk_czar_) add_sample_(true, q_est, force);
  fk_last_accum_step_ = sample_step;

  if (!fk_mux_warned_ && fk_mux_clip_total_ > 1000 &&
      static_cast<cvm::real>(fk_mux_clip_hits_) >
        0.01 * static_cast<cvm::real>(fk_mux_clip_total_)) {
    std::ostringstream w;
    w << "FK WARNING: muxClamp clipped " << fk_mux_clip_hits_ << "/"
      << fk_mux_clip_total_ << " force components (>1%); the lambda-pool "
         "mean force may be biased -- consider raising muxClamp or checking "
         "the CV force channel.";
    cvmodule->log(w.str());
    fk_mux_warned_ = true;
  }

  return COLVARS_OK;
}


int colvarbias_fk::update()
{
  // As colvarbias::update().  All FK state changes happen here, before Colvars writes
  // the restart and output files of this step.
  has_data = true;
  for (size_t i = 0; i < num_variables(); ++i)
    colvar_values[i] = colvars[i]->value();

  // A non-finite colvar stops the run: its samples would poison the unclamped CZAR means,
  // and Colvars would move an extended coordinate on with it.
  for (size_t i = 0; i < num_variables(); ++i) {
    if (!fk_finite(colvar_values[i].real_value) ||
        (fk_axis_czar_[i] && !fk_finite(colvars[i]->actual_value().real_value)))
      return cvmodule->error("FK: colvar \"" + colvars[i]->name + "\" or its extended "
                             "coordinate is not finite at step " +
                             cvm::to_str(cvmodule->step_absolute()) + ".", COLVARS_ERROR);
  }

  // The pools hold statistics of one temperature, so a change during the run is refused.
  if (fk_kbt_init_ > 0.0) {
    cvm::real const kBT = cvmodule->proxy->boltzmann() * cvmodule->proxy->target_temperature();
    if (!(std::fabs(kBT - fk_kbt_init_) <= 1.0e-9 * fk_kbt_init_))
      return cvmodule->error("FK: the target temperature changed during the run (kBT " +
                             cvm::to_str(fk_kbt_init_) + " -> " + cvm::to_str(kBT) +
                             "); the kernel pools hold statistics of the first temperature.  "
                             "Start a new FK bias, without its state, for the new temperature.",
                             COLVARS_INPUT_ERROR);
  }

  // Number this step's .czar event here, before the state is written, so restarts
  // continue the numbering; a repeated step keeps its index.
  if (fk_czar_ && output_freq > 0 && cvmodule->step_relative() > 0 &&
      (cvmodule->step_absolute() % output_freq) == 0 &&
      cvmodule->step_absolute() != fk_czar_index_step_) {
    ++fk_czar_writes_;
    fk_czar_index_step_ = cvmodule->step_absolute();
  }

  int error_code = COLVARS_OK;
  if (!fk_deposit_ || !is_enabled(f_cvb_history_dependent)) {
    // updateBias off, or history_dependent switched off by script: apply the frozen field; nothing
    // is deposited or refreshed.
    error_code |= calc_energy(nullptr);
    error_code |= calc_forces(nullptr);
    if (error_code != COLVARS_OK) return error_code;
    // A restored pending sample cannot be completed without deposition; keeping it would
    // also fail the pending check of every state this run writes.
    if (fk_pending_valid_)
      cvmodule->log("FK: deposition is off; releasing the pending delayed-axis sample "
                       "(it cannot be completed without deposition).");
    fk_pending_valid_ = false;
    fk_pending_eligible_ = false;
    fk_pending_step_ = -1;    // no pending step, as rebuild_after_read_() expects
    return COLVARS_OK;
  }

  // Six parts:
  //   1. complete a delayed sample from an earlier step
  //   2. adaptive width statistics
  //   3. refresh the frozen field, at most once per step
  //   4. apply the force of the frozen field
  //   5. keep or drop a delayed sample of this same step
  //   6. deposit this step's sample, or stage it when an axis is delayed
  // NAMD evaluates the first step of a run twice; the repeat applies the same force.
  cvm::step_number const step = cvmodule->step_absolute();
  bool const eligible = can_accumulate_data();
  // Read before part 1, so a snapshot taken during this evaluation does not mark the
  // step as already processed.
  bool const step_already_processed = (fk_last_snap_step_ == step);

  // 1. Complete the sample of the previous step this bias ran (the total force reported
  // now belongs to it), minus the applied force stored with the sample.
  if (fk_has_delayed_axes_ && fk_pending_valid_ && fk_pending_step_ != step) {
    cvm::step_number const expected = fk_pending_step_ + time_step_factor;
    if (eligible && fk_pending_eligible_ && step == expected &&
        cvmodule->proxy->total_forces_valid()) {
      for (size_t i = 0; i < num_variables(); ++i) {
        if (!fk_axis_delayed_[i]) continue;
        cvm::real const total = colvars[i]->total_force().real_value;
        // The total force holds time_step_factor x the FK force (always 1 with delayed
        // axes), unless subtractAppliedForce already removed it.
        fk_pending_force_[i] =
          colvars[i]->is_enabled(f_cv_subtract_applied_force)
            ? total
            : (total - static_cast<cvm::real>(time_step_factor) * fk_pending_applied_[i]);
        if (!fk_finite(fk_pending_force_[i]))
          return cvmodule->error("FK: the total force on colvar \"" + colvars[i]->name + "\" is not finite "
                                 "at step " + cvm::to_str(step) + ".", COLVARS_ERROR);
      }
      error_code |= deposit_aligned_sample_(fk_pending_lambda_,
                                            fk_pending_estimator_,
                                            fk_pending_force_,
                                            fk_pending_step_);
    } else if (fk_pending_eligible_) {
      cvmodule->log("FK: dropping the pending delayed sample of step " +
                       cvm::to_str(fk_pending_step_) + " because its matching total "
                       "force is unavailable on this step.");
    }
    fk_pending_valid_ = false;
    fk_pending_eligible_ = false;
    fk_pending_step_ = -1;
    if (error_code != COLVARS_OK) return error_code;
  }

  // 2. Warmup statistics of the estimator coordinate (z on geometric extended axes),
  // used once: a spread under bias measures travel, not width.
  if (fk_adaptive_sigma_ && !fk_adaptive_done_) {
    if (eligible) {
      fk_adaptive_n_ += 1.0;
      for (size_t i = 0; i < num_variables(); ++i) {
        cvm::real const qi = chart_val_(i, fk_axis_czar_[i]
          ? colvars[i]->actual_value().real_value
          : colvar_values[i].real_value);
        cvm::real const delta = wrap_diff_(i, qi, fk_av_mean_[i]);
        fk_av_mean_[i] = wrap_val_(i, fk_av_mean_[i] +
                                   delta / fk_adaptive_n_);
        cvm::real const delta2 = wrap_diff_(i, qi, fk_av_mean_[i]);
        fk_av_M2_[i] += delta * delta2;
      }
      if (fk_adaptive_n_ >= static_cast<cvm::real>(fk_adaptive_stride_)) {
        error_code |= finalize_adaptive_sigma_();
        if (error_code != COLVARS_OK) return error_code;
      }
    }
  }

  // 3. Refresh before the force, so the new field biases this step.  Not on a repeated
  // step (fk_last_snap_step_ is saved): that would freeze its deposit a window early.
  if (fk_adaptive_done_ && (step % fk_refresh_) == 0 && !kernels_.empty() &&
      !step_already_processed) {
    snapshot_sigma_merge_();
    if (fk_czar_) snapshot_z_sigma_merge_();
    refresh_all_kernel_sigmas_();
    freeze_applied_field_();
    if (fk_biasfactor_ > 1.0) refresh_z0_();
    if (fk_freeze_count_ == 1 || (fk_freeze_count_ % 200) == 0) {
      std::ostringstream fs;
      fs << "FK: freeze #" << fk_freeze_count_ << " at step " << step << ": " << frozen_.size()
         << " kernels frozen";
      if (fk_biasfactor_ > 1.0) fs << ", Z0 " << fk_z0_ << (fk_z0_ready_ ? "" : " (not armed)");
      cvmodule->log(fs.str());
    }
  }

  // 4. Compute and apply the force from the frozen field.
  error_code |= calc_energy(nullptr);
  error_code |= calc_forces(nullptr);
  if (error_code != COLVARS_OK) return error_code;

  // 5. A sample staged on this step means a re-evaluation: keep it if lambda and the
  // estimator reproduce (relative 1e-9), with the force applied now; else drop it.
  if (fk_has_delayed_axes_ && fk_pending_valid_ && fk_pending_step_ == step) {
    bool same = !eligible;
    for (size_t i = 0; same && i < num_variables(); ++i) {
      cvm::real const lam = chart_val_(i, colvar_values[i].real_value);
      cvm::real const est = fk_axis_czar_[i]
        ? chart_val_(i, colvars[i]->actual_value().real_value) : lam;
      cvm::real const tol_l = 1.0e-9 * std::max(cvm::real(1.0), std::fabs(fk_pending_lambda_[i]));
      cvm::real const tol_e = 1.0e-9 * std::max(cvm::real(1.0), std::fabs(fk_pending_estimator_[i]));
      if (!(std::fabs(wrap_diff_(i, lam, fk_pending_lambda_[i])) <= tol_l) ||
          !(std::fabs(wrap_diff_(i, est, fk_pending_estimator_[i])) <= tol_e))
        same = false;
    }
    if (same) {
      fk_pending_applied_ = fk_prev_applied_;
    } else {
      cvmodule->log("FK: dropping the pending delayed sample of step " +
                       cvm::to_str(fk_pending_step_) + ": the re-evaluated step does "
                       "not reproduce its configuration, so its total force cannot be "
                       "paired reliably.");
      fk_pending_valid_ = false;
      fk_pending_eligible_ = false;
      fk_pending_step_ = -1;
    }
  }

  // Nothing is deposited before the adaptive widths are set.
  if (!fk_adaptive_done_) return COLVARS_OK;

  // 6. Deposit, or stage when an axis has a delayed total force.
  if ((step % fk_pace_) != 0 || !eligible) return COLVARS_OK;
  // An ordinary axis with a total force of this step needs one from the engine.
  if (!cvmodule->proxy->total_forces_valid())
    for (size_t i = 0; i < num_variables(); ++i)
      if (!fk_axis_czar_[i] && !fk_axis_external_[i] && !fk_axis_delayed_[i]) return COLVARS_OK;

  std::vector<cvm::real> &lambda = fk_dep_lambda_, &estimator = fk_dep_estimator_, &force = fk_dep_force_;
  error_code |= collect_force_sample_(lambda, estimator, force);
  if (error_code != COLVARS_OK) return error_code;
  if (outside_ordinary_domain_(lambda)) return COLVARS_OK;
  if (fk_has_delayed_axes_) {
    fk_pending_lambda_ = lambda;
    fk_pending_estimator_ = estimator;
    fk_pending_force_ = force;
    fk_pending_applied_ = fk_prev_applied_;
    fk_pending_step_ = step;
    fk_pending_eligible_ = true;
    fk_pending_valid_ = true;
    return COLVARS_OK;
  }
  return deposit_aligned_sample_(lambda, estimator, force, step);
}


int colvarbias_fk::calc_forces(std::vector<colvarvalue> const *values)
{
  // On extended axes colvar_values is lambda (z is actual_value()); the bias acts there.
  // Given values are a probe at other coordinates: they are evaluated over the whole frozen
  // field and leave the records of the MD step as they are.
  const size_t d = num_variables();
  bool const probe = (values != nullptr);
  std::vector<colvarvalue> const &x = probe ? *values : colvar_values;
  std::vector<cvm::real> &lambda = fk_cf_lambda_, &ghat = fk_cf_ghat_, &dZ = fk_cf_dz_;
  lambda.resize(d);
  for (size_t i = 0; i < d; ++i) lambda[i] = chart_val_(i, x[i].real_value);

  // F = -(ghat - gauge) - c_ex dZ / (Z0 + Z), c_ex = kT (biasFactor - 1); exploration is
  // off for biasFactor 1 and until Z0 is armed, and the density gradient is then not needed.
  cvm::real const kBT =
    cvmodule->proxy->boltzmann() * cvmodule->proxy->target_temperature();
  cvm::real const c_ex = (fk_biasfactor_ > 1.0) ? kBT * (fk_biasfactor_ - 1.0) : 0.0;
  const bool exploring = (c_ex > 0.0) && fk_z0_ready_;

  // NW estimate over the frozen field (empty until the first freeze): ghat, density Z
  // and gradient dZ; not guaranteed conservative above one dimension.
  cvm::real Z = 0.0;
  if (!probe && frozen_nlist_needs_rebuild_(lambda)) rebuild_frozen_nlist_(lambda);
  evaluate_nw_force_(lambda, ghat, Z, exploring ? &dZ : nullptr, probe ? nullptr : &fk_nlist_);
  bool const outside = outside_ordinary_domain_(lambda);

  for (size_t i = 0; i < d; ++i) {
    colvar_forces[i].type(colvars[i]->value());
    colvar_forces[i].reset();
    // Zero-mean gauge: mean of ghat over one period of axis i, other coordinates fixed.
    cvm::real const gauge = (fk_zero_mean_periodic_ && fk_period_[i] > 0.0)
                              ? slice_gauge_at_(i, lambda) : 0.0;
    cvm::real const F_abf     = -(ghat[i] - gauge);
    cvm::real const F_explore = exploring
        ? (-c_ex * dZ[i] / (fk_z0_ + Z + 1e-300))
        : 0.0;
    cvm::real F = F_abf + F_explore;
    cvm::real const mf = fk_max_force_v_[i];
    if (!fk_finite(F) || !fk_finite(Z))
      return cvmodule->error("FK: the bias force on colvar \"" + colvars[i]->name + "\" is not finite at "
                             "step " + cvm::to_str(cvmodule->step_absolute()) + ".", COLVARS_ERROR);
    if (outside) {
      F = 0.0;
    } else {
      if (!probe) {
        ++fk_maxforce_total_;
        if (F > mf || F < -mf) ++fk_maxforce_hits_;
      }
      if      (F >  mf) F =  mf;
      else if (F < -mf) F = -mf;
    }
    // With apply_force off nothing reaches the colvar, so nothing is taken off its delayed total force.
    if (!is_enabled(f_cvb_apply_force)) F = 0.0;
    colvar_forces[i].real_value = F;
    if (!probe) fk_prev_applied_[i] = F;
  }

  bias_energy = 0.0;
  if (probe) return COLVARS_OK;

  // One warning when maxForce caps more than 1% of the forces.
  if (!fk_maxforce_warned_ && fk_maxforce_total_ > 1000 &&
      static_cast<cvm::real>(fk_maxforce_hits_) >
        0.01 * static_cast<cvm::real>(fk_maxforce_total_)) {
    std::ostringstream w;
    w << "FK WARNING: maxForce capped the applied force on " << fk_maxforce_hits_ << "/"
      << fk_maxforce_total_ << " axis-steps (>1%).  CZAR records the unclamped forces, so "
         "the free energy it estimates is unchanged, but the bias is weaker than its estimate "
         "where the cap holds, which changes the sampling and so the finite-time estimate; "
         "raise maxForce unless the cap is intended.";
    cvmodule->log(w.str());
    fk_maxforce_warned_ = true;
  }

  ++fk_calls_;
  return COLVARS_OK;
}


// Closest kernel within thresh of point (in merge widths sig), or -1, skipping exclude.
// nlist/idmap or cand restrict the search, in pool order as in a full scan.
int colvarbias_fk::find_mergeable_in_(std::vector<fk_kernel> const &pool,
                                      std::vector<cvm::real> const &sig,
                                      std::vector<cvm::real> const &point,
                                      int exclude,
                                      std::vector<unsigned long long> const *nlist,
                                      std::unordered_map<unsigned long long, size_t> const *idmap,
                                      std::vector<size_t> const *cand) const
{
  const size_t d = num_variables();
  int best = -1;
  cvm::real best_d2 = fk_thresh_ * fk_thresh_;
  auto consider = [&](size_t k) {
    if (static_cast<int>(k) == exclude) return;
    if (k >= pool.size()) return;
    fk_kernel const &K = pool[k];
    cvm::real d2 = 0.0;
    for (size_t i = 0; i < d; ++i) {
      const cvm::real delta = wrap_diff_(i, point[i], K.center[i]);
      d2 += delta * delta / (sig[i] * sig[i] + 1.0e-300);
      if (d2 >= best_d2) break;
    }
    if (d2 < best_d2) { best_d2 = d2; best = static_cast<int>(k); }
  };
  if (cand) {
    for (size_t k : *cand) consider(k);
  } else if (nlist != nullptr && idmap != nullptr) {
    for (unsigned long long id : *nlist) {
      auto it = idmap->find(id);
      if (it == idmap->end()) continue;        // removed since the list was built
      consider(it->second);
    }
  } else {
    for (size_t k = 0; k < pool.size(); ++k) consider(k);
  }
  return best;
}



// Silverman merge width sigma0 x (neff (d + 2) / 4)^(-1/(d + 4)), neff = N^2 / sum Nk^2
// (sigma0 with noSilverman or fewer than two kernels), then clamped to floor and cap.
void colvarbias_fk::compute_sigma_merge_(std::vector<cvm::real> &out,
                                          cvm::real total_n,
                                          cvm::real sum_nk2,
                                          size_t   pool_size) const
{
  out = sigma0_;
  if (!fk_no_silverman_ && pool_size >= 2 && sum_nk2 > 0.0) {
    const cvm::real neff = (total_n * total_n) / sum_nk2;
    const cvm::real d    = static_cast<cvm::real>(num_variables());
    const cvm::real rescale =
      std::pow(neff * (d + 2.0) / 4.0, -1.0 / (4.0 + d));
    for (size_t i = 0; i < out.size(); ++i) out[i] *= rescale;
  }
  for (size_t i = 0; i < out.size(); ++i) {
    if (out[i] < fk_sigma_min_v_[i]) out[i] = fk_sigma_min_v_[i];
    if (i < sigma_max_eff_.size() && sigma_max_eff_[i] > 0.0 &&
        out[i] > sigma_max_eff_[i])
      out[i] = sigma_max_eff_[i];
  }
}


void colvarbias_fk::snapshot_sigma_merge_()
{
  std::vector<cvm::real> snap;
  compute_sigma_merge_(snap, fk_total_n_, fk_sum_nk2_, kernels_.size());
  sigma_merge_       = snap;
  fk_last_snap_step_ = cvmodule->step_absolute();
  ++fk_silverman_snaps_;
  fk_mnlist_valid_ = false;
}


void colvarbias_fk::snapshot_z_sigma_merge_()
{
  std::vector<cvm::real> snap;
  compute_sigma_merge_(snap, fk_z_total_n_, fk_z_sum_nk2_, z_kernels_.size());
  sigma_z_merge_       = snap;
  fk_z_last_snap_step_ = cvmodule->step_absolute();
  ++fk_z_silverman_snaps_;
  fk_z_mnlist_valid_ = false;
}


void colvarbias_fk::recompute_sigma_for_kernel_(size_t k)
{
  if (k >= kernels_.size())     return;
  if (sigma_merge_.empty())     return;
  fk_kernel &K = kernels_[k];
  K.sigma = sigma_merge_;       // already clamped by compute_sigma_merge_()
  // alpha = prod_i anchor_i / sigma_i.
  K.alpha = 1.0;
  for (size_t j = 0; j < K.sigma.size(); ++j) {
    if (K.sigma[j] > 0.0) K.alpha *= anchor_(j) / K.sigma[j];
  }
}


// At each refresh, set every live lambda kernel to the merge width.
void colvarbias_fk::refresh_all_kernel_sigmas_()
{
  // Same width for all; alpha once, in the order of recompute_sigma_for_kernel_.
  if (!sigma_merge_.empty() && !kernels_.empty()) {
    cvm::real alpha = 1.0;
    for (size_t j = 0; j < sigma_merge_.size(); ++j)
      if (sigma_merge_[j] > 0.0) alpha *= anchor_(j) / sigma_merge_[j];
    for (fk_kernel &K : kernels_) { K.sigma = sigma_merge_; K.alpha = alpha; }
  }
  fk_mnlist_valid_ = false;
}


// Freeze: copy the live pool into the field that calc_forces() reads, so the bias is
// fixed in time between refreshes.
void colvarbias_fk::freeze_applied_field_()
{
  frozen_ = kernels_;
  pack_frozen_soa_();           // flat arrays used by the per-step force evaluation
  ++fk_freeze_count_;
  fk_nlist_valid_ = false;      // the pool changed, so rebuild the neighbor list
  // Index the field (the k-d tree replaces the cell list when built), then its gauge.
  rebuild_frozen_tree_();
  if (fk_frozen_tree_.empty()) {
    rebuild_frozen_cell_list_();
  } else {
    fk_frozen_cell_list_valid_ = false;
    fk_frozen_cell_sparse_ = false;
    fk_frozen_cell_map_hd_.clear();
    fk_frozen_cell_bins_.clear();
  }
  refresh_gauge_();
}


// Flat arrays of the frozen pool for the per-step force (f_sig2_ = sigma^2 + 1e-300, a
// safe divisor).  Changed rows join the loose rows of a kept k-d tree.
void colvarbias_fk::pack_frozen_soa_()
{
  const size_t M = frozen_.size();
  const size_t d = num_variables();
  if (d != 0 && M > std::numeric_limits<size_t>::max() / d) {
    cvmodule->error("FK: frozen pool is too large to pack safely.",
                       COLVARS_ERROR);
    f_count_ = 0;
    f_center_.clear();
    f_sig2_.clear();
    f_mu_.clear();
    f_alpha_.clear();
    f_Nk_.clear();
    return;
  }
  const size_t M_old = (f_center_.size() == f_count_ * d) ? f_count_ : 0;
  const bool track = !fk_frozen_tree_.empty();
  f_count_ = M;
  f_min_sig2_.assign(d, 0.0);
  f_center_.resize(M * d, 0.0);
  f_sig2_.assign(M * d, 0.0);
  f_mu_.assign(M * d, 0.0);
  f_alpha_.assign(M, 0.0);
  f_Nk_.assign(M, 0.0);
  for (size_t k = 0; k < M; ++k) {
    fk_kernel const &K = frozen_[k];
    f_alpha_[k] = K.alpha;
    f_Nk_[k]    = K.Nk;
    if (track) {
      bool moved = (k >= M_old);
      for (size_t i = 0; i < d && !moved; ++i)
        if (f_center_[k * d + i] != K.center[i]) moved = true;
      if (moved) frozen_loose_add_(k);
    }
    for (size_t i = 0; i < d; ++i) {
      f_center_[k * d + i] = K.center[i];
      f_mu_[k * d + i]     = K.mu[i];
      f_sig2_[k * d + i]   = K.sigma[i] * K.sigma[i] + 1.0e-300;
      if (k == 0 || f_sig2_[k * d + i] < f_min_sig2_[i]) f_min_sig2_[i] = f_sig2_[k * d + i];
    }
  }
}


// Flat cell index, axis 0 fastest; callers ensure it fits in 64 bits.
uint64_t colvarbias_fk::frozen_cell_flat_(std::vector<int> const &b) const
{
  const size_t d = num_variables();
  uint64_t flat = 0;
  for (int i = (int)d - 1; i >= 0; --i)
    flat = flat * (uint64_t)fk_frozen_cell_count_[i] + (uint64_t)b[i];
  return flat;
}


// True when the cell count fits in 64 bits (unique keys); otherwise use the full scan.
bool colvarbias_fk::frozen_cell_strides_ok_() const
{
  const size_t d = num_variables();
  uint64_t total = 1;
  for (size_t i = 0; i < d; ++i) {
    const uint64_t c = (uint64_t)std::max(1, fk_frozen_cell_count_[i]);
    if (total > UINT64_MAX / c) return false;
    total *= c;
  }
  return true;
}


// Frozen kernels in the cells within reach of qb, each cell once, in a qb-independent
// order (restart-exact sums); false unless clearly cheaper than a full scan.
bool colvarbias_fk::collect_frozen_stencil_(std::vector<int> const &qb, int reach,
                                            std::vector<unsigned> &out) const
{
  out.clear();
  const size_t d = num_variables();
  if (reach < 0) return false;
  const size_t r = static_cast<size_t>(reach);
  if (r > (std::numeric_limits<size_t>::max() - 1U) / 2U) return false;
  const size_t span = 2U * r + 1U;
  size_t stencil = 1U;
  for (size_t i = 0; i < d; ++i) {
    if (stencil > std::numeric_limits<size_t>::max() / span) return false;
    stencil *= span;
    // Require more than four kernels per stencil cell on average.
    if (stencil > std::numeric_limits<size_t>::max() / 4U ||
        stencil * 4U >= frozen_.size()) return false;
  }
  std::unordered_set<uint64_t> seen;
  std::vector<int> off(d, -reach), nb(d, 0);
  while (true) {
    bool oob = false;
    for (size_t i = 0; i < d; ++i) {
      const long long raw = static_cast<long long>(qb[i]) +
                            static_cast<long long>(off[i]);
      const int v = normalize_frozen_cell_index_(i, raw);
      if (v < 0) { oob = true; break; }
      nb[i] = v;
    }
    if (!oob) {
      const uint64_t flat = frozen_cell_flat_(nb);
      if (seen.insert(flat).second) {
        if (fk_frozen_cell_sparse_) {
          std::unordered_map<uint64_t, std::vector<unsigned> >::const_iterator it =
              fk_frozen_cell_map_hd_.find(flat);
          if (it != fk_frozen_cell_map_hd_.end())
            for (unsigned ki : it->second) out.push_back(ki);
        } else if (flat < (uint64_t)fk_frozen_cell_bins_.size()) {
          for (unsigned ki : fk_frozen_cell_bins_[(size_t)flat]) out.push_back(ki);
        }
      }
    }
    size_t i = 0;
    for (; i < d; ++i) { off[i] += 1; if (off[i] <= reach) break; off[i] = -reach; }
    if (i == d) break;
  }
  bool aliased = false;
  for (size_t i = 0; i < d && !aliased; ++i)
    aliased = fk_period_[i] > 0.0 && fk_frozen_cell_count_[i] <= reach * 2;
  if (fk_frozen_cell_sparse_ || aliased) std::sort(out.begin(), out.end());
  return true;
}


// Cell list over the frozen pool; cells are at least one kernel cutoff wide, so kernels
// reaching lambda lie in its cell or a neighbor.  None during the warmup, for an
// unbounded colvar, or on overflow.
void colvarbias_fk::rebuild_frozen_cell_list_()
{
  fk_frozen_cell_list_valid_ = false;
  fk_frozen_cell_sparse_ = false;
  fk_frozen_cell_map_hd_.clear();
  fk_frozen_cell_bins_.clear();
  fk_frozen_cell_width_.clear();
  fk_frozen_cell_count_.clear();
  const size_t d = num_variables();
  if (frozen_.empty())                       return;
  if (d == 0)                                return;
  if (fk_sigma0_anchor_.size() != d)         return;      // anchor widths not set yet
  for (size_t i = 0; i < d; ++i)
    if (fk_dom_len_[i] <= 0.0)               return;      // unbounded colvar

  fk_frozen_cell_width_.assign(d, 0.0);
  fk_frozen_cell_count_.assign(d, 1);
  for (size_t i = 0; i < d; ++i) {
    cvm::real max_sigma = 0.0;
    for (size_t k = 0; k < frozen_.size(); ++k) {
      if (frozen_[k].sigma.size() != d ||
          !fk_finite(frozen_[k].sigma[i]) || frozen_[k].sigma[i] <= 0.0)
        return;
      max_sigma = std::max(max_sigma, frozen_[k].sigma[i]);
    }
    const cvm::real cutR = fk_nsigmacut_ * max_sigma;
    const cvm::real minW = 0.01 * std::max(fk_dom_len_[i], cvm::real(1.0));
    fk_frozen_cell_width_[i] = std::max(cutR, minW);
    cvm::real const ratio = fk_dom_len_[i] / fk_frozen_cell_width_[i];
    if (!fk_finite(ratio) ||
        ratio > static_cast<cvm::real>(std::numeric_limits<int>::max()))
      return;
    if (fk_period_[i] > 0.0) {
      // Cells tile the period; rounding down keeps each at least a cutoff wide.
      fk_frozen_cell_count_[i] = std::max(
          1, (int)std::floor(fk_dom_len_[i] / fk_frozen_cell_width_[i]));
      fk_frozen_cell_width_[i] = fk_dom_len_[i] / fk_frozen_cell_count_[i];
    } else {
      // The last cell may extend past the end of the domain.
      fk_frozen_cell_count_[i] = std::max(
          1, (int)std::ceil(fk_dom_len_[i] / fk_frozen_cell_width_[i]));
    }
  }
  // Dense array up to 3D, hash map of the occupied cells above.
  if (d <= 3) {
    size_t totalBins = 1;
    for (size_t i = 0; i < d; ++i) {
      size_t const count = static_cast<size_t>(fk_frozen_cell_count_[i]);
      if (totalBins > std::numeric_limits<size_t>::max() / count) return;
      totalBins *= count;
    }
    fk_frozen_cell_bins_.assign(totalBins, std::vector<unsigned>());
  } else {
    if (!frozen_cell_strides_ok_()) return;   // too many cells, use the full scan
    fk_frozen_cell_bins_.clear();
    fk_frozen_cell_sparse_ = true;
  }

  std::vector<int> b(d, 0);
  for (size_t k = 0; k < frozen_.size(); ++k) {
    fk_kernel const &K = frozen_[k];
    for (size_t i = 0; i < d; ++i) {
      cvm::real v = K.center[i] - fk_dom_lo_[i];
      if (fk_period_[i] > 0.0)
        v -= fk_dom_len_[i] * std::floor(v / fk_dom_len_[i]);
      b[i] = fk_clamped_cell_index(v, fk_frozen_cell_width_[i],
                                   fk_frozen_cell_count_[i]);
    }
    const uint64_t flat = frozen_cell_flat_(b);
    if (fk_frozen_cell_sparse_) fk_frozen_cell_map_hd_[flat].push_back((unsigned)k);
    else                        fk_frozen_cell_bins_[(size_t)flat].push_back((unsigned)k);
  }
  fk_frozen_cell_list_valid_ = true;
}


// k-d tree of the frozen pool above three colvars, kept across freezes: moved or new
// rows go to a small loose tree, and the main tree is queried with rho (largest width
// ratio) times the radius.  Rebuilt when rho > 1.25, the change is uneven, or the loose
// rows exceed max(256, min(2048, pool / 64)); results never depend on the build.
void colvarbias_fk::rebuild_frozen_tree_()
{
  const size_t d = num_variables();
  auto drop = [&]() {
    fk_frozen_tree_.clear();
    fk_frozen_tree_scale_.clear();
    fk_frozen_tree_rho_ = 1.0;
    fk_frozen_loose_.clear();
    fk_frozen_loose_flag_.clear();
    fk_frozen_loose_tree_.clear();
  };
  if (d < 4 || f_count_ < FK_KDTREE_MIN_KERNELS ||
      f_count_ > static_cast<size_t>(std::numeric_limits<unsigned>::max())) {
    drop();
    return;
  }
  // Scale by the largest width, so scaled distances never exceed kernel distances.
  std::vector<cvm::real> scale(d, 0.0);
  for (size_t k = 0; k < f_count_; ++k)
    for (size_t i = 0; i < d; ++i) {
      const cvm::real s2 = f_sig2_[k * d + i];
      if (!fk_finite(s2) || !(s2 > 0.0)) { drop(); return; }
      if (s2 > scale[i]) scale[i] = s2;
    }
  for (size_t i = 0; i < d; ++i) scale[i] = std::sqrt(scale[i]);

  if (!fk_frozen_tree_.empty() && fk_frozen_tree_scale_.size() == d) {
    cvm::real rho = 0.0, rho_min = 0.0;
    for (size_t i = 0; i < d; ++i) {
      const cvm::real r = scale[i] / fk_frozen_tree_scale_[i];
      rho = (i == 0) ? r : std::max(rho, r);
      rho_min = (i == 0) ? r : std::min(rho_min, r);
    }
    const size_t loose_cap = std::max<size_t>(256, std::min<size_t>(2048, f_count_ / 64));
    if (rho <= 1.25 && rho <= 1.25 * rho_min && fk_frozen_loose_.size() <= loose_cap) {
      // Keep the tree; drop loose rows past a shrunk pool and index the rest.
      size_t w = 0;
      for (size_t r = 0; r < fk_frozen_loose_.size(); ++r) {
        if (fk_frozen_loose_[r] < f_count_) fk_frozen_loose_[w++] = fk_frozen_loose_[r];
        else fk_frozen_loose_flag_[fk_frozen_loose_[r]] = 0;
      }
      fk_frozen_loose_.resize(w);
      fk_frozen_tree_rho_ = rho;
      fk_frozen_loose_tree_.clear();
      if (fk_frozen_loose_.empty()) return;
      std::vector<cvm::real> lc(fk_frozen_loose_.size() * d);
      std::vector<unsigned long long> lk(fk_frozen_loose_.size());
      for (size_t r = 0; r < fk_frozen_loose_.size(); ++r) {
        lk[r] = fk_frozen_loose_[r];
        for (size_t i = 0; i < d; ++i)
          lc[r * d + i] = f_center_[static_cast<size_t>(fk_frozen_loose_[r]) * d + i];
      }
      fk_frozen_loose_tree_.build(d, lc, lk, scale, fk_period_);
      if (!fk_frozen_loose_tree_.empty()) return;
      // The loose rows could not be indexed; build the whole tree again.
    }
  }
  drop();
  std::vector<unsigned long long> keys(f_count_);
  for (size_t k = 0; k < f_count_; ++k) keys[k] = k;
  fk_frozen_tree_.build(d, f_center_, keys, scale, fk_period_);
  if (fk_frozen_tree_.empty()) return;
  fk_frozen_tree_scale_ = scale;
  fk_frozen_loose_flag_.assign(f_count_, 0);
}


void colvarbias_fk::frozen_tree_query_(std::vector<cvm::real> const &lambda,
                                       cvm::real radius,
                                       std::vector<unsigned> &out) const
{
  out.clear();
  // Main tree (radius x rho) plus loose tree, in pool order: all kernels within radius.
  std::vector<unsigned long long> keys;
  fk_frozen_tree_.query(lambda.data(), radius * fk_frozen_tree_rho_ * (1.0 + fk_kd_margin),
                        keys);
  if (!fk_frozen_loose_tree_.empty())
    fk_frozen_loose_tree_.query(lambda.data(), radius * (1.0 + fk_kd_margin), keys);
  out.reserve(keys.size());
  for (unsigned long long k : keys)
    if (k < f_count_) out.push_back(static_cast<unsigned>(k));
  fk_sort_unique(out, f_count_);
}


bool colvarbias_fk::merge_index_candidates_(std::vector<fk_kernel> const &pool,
                                            std::unordered_map<unsigned long long, size_t> const &idmap,
                                            fk_merge_index &mi,
                                            std::vector<cvm::real> const &q,
                                            std::vector<cvm::real> const &sig,
                                            cvm::real radius,
                                            std::vector<size_t> &out) const
{
  out.clear();
  const size_t d = num_variables();
  if (pool.size() < FK_KDTREE_MIN_KERNELS || d == 0 ||
      sig.size() != d || q.size() != d) return false;
  // Widths as in the merge distance: squared width plus 1e-300.
  std::vector<cvm::real> w(d);
  for (size_t i = 0; i < d; ++i) {
    w[i] = std::sqrt(sig[i] * sig[i] + 1.0e-300);
    if (!fk_finite(w[i]) || !(w[i] > 0.0)) return false;
  }
  // Query with rho times the radius when the widths grew since the build.
  cvm::real rho = 0.0;
  if (mi.valid && mi.scale.size() == d)
    for (size_t i = 0; i < d; ++i) rho = std::max(rho, w[i] / mi.scale[i]);
  const size_t loose_cap = std::max<size_t>(256, std::min<size_t>(2048, pool.size() / 64));
  if (!mi.valid || mi.scale.size() != d || rho > 1.25 || mi.loose.size() > loose_cap) {
    mi.clear();
    std::vector<cvm::real> centers(pool.size() * d);
    std::vector<unsigned long long> ids(pool.size());
    unsigned long long max_id = 0;
    for (size_t k = 0; k < pool.size(); ++k) {
      if (pool[k].center.size() != d) return false;
      for (size_t i = 0; i < d; ++i) centers[k * d + i] = pool[k].center[i];
      ids[k] = pool[k].id;
      max_id = std::max(max_id, ids[k]);
    }
    // The slot table is indexed by ID; keep it bounded.
    if (max_id >= 0xFFFFFFF0ULL ||
        max_id > 64ULL * pool.size() + (1ULL << 24)) return false;
    mi.tree.build(d, centers, ids, w, fk_period_);
    if (mi.tree.empty()) return false;
    mi.slot_of_id.assign(static_cast<size_t>(max_id) + 1, FK_KD_NONE);
    for (size_t j = 0; j < mi.tree.keys.size(); ++j)
      mi.slot_of_id[static_cast<size_t>(mi.tree.keys[j])] = static_cast<unsigned>(j);
    mi.scale = w;
    mi.valid = true;
    rho = 1.0;
  }
  // Indexed kernels lie within fk_kd_slack of their tree position; moved ones are loose.
  std::vector<unsigned long long> ids;
  mi.tree.query(q.data(), (rho * radius + fk_kd_slack) * (1.0 + fk_kd_margin), ids);
  ids.insert(ids.end(), mi.loose.begin(), mi.loose.end());
  out.reserve(ids.size());
  for (unsigned long long id : ids) {
    auto it = idmap.find(id);
    if (it != idmap.end() && it->second < pool.size()) out.push_back(it->second);
  }
  fk_sort_unique(out, pool.size());
  return true;
}


void colvarbias_fk::merge_index_note_(fk_merge_index &mi, unsigned long long id,
                                      std::vector<cvm::real> const &center,
                                      bool fresh) const
{
  if (!mi.valid) return;
  if (fresh) { mi.loose.push_back(id); return; }
  if (id >= mi.slot_of_id.size()) return;            // created after the build: loose
  const unsigned slot = mi.slot_of_id[static_cast<size_t>(id)];
  if (slot == FK_KD_NONE) return;                     // already loose
  fk_kdtree const &t = mi.tree;
  if (center.size() != t.d) { mi.slot_of_id[static_cast<size_t>(id)] = FK_KD_NONE; mi.loose.push_back(id); return; }
  cvm::real s = 0.0;
  for (size_t i = 0; i < t.d; ++i) {
    cvm::real dd = center[i] * t.inv_scale[i] - t.pts[static_cast<size_t>(slot) * t.d + i];
    if (t.period[i] > 0.0) dd -= t.period[i] * std::floor(dd / t.period[i] + 0.5);
    s += dd * dd;
  }
  if (!(s <= fk_kd_slack * fk_kd_slack)) {
    mi.slot_of_id[static_cast<size_t>(id)] = FK_KD_NONE;
    mi.loose.push_back(id);
  }
}


int colvarbias_fk::normalize_frozen_cell_index_(size_t axis, long long b) const
{
  const int n = fk_frozen_cell_count_[axis];
  if (n <= 0) return -1;
  if (fk_period_[axis] > 0.0)
    return static_cast<int>(((b % n) + n) % n);
  if (b < 0 || b >= n) return -1;
  return static_cast<int>(b);
}


// Density Z at lambda (for Z0) from the cells around lambda, or from a full scan.
cvm::real colvarbias_fk::evaluate_frozen_density_cell_list_(
    std::vector<cvm::real> const &lambda) const
{
  std::vector<cvm::real> ghat;   // the full scan also returns the mean force, unused here
  cvm::real Z = 0.0;
  if (!fk_frozen_cell_list_valid_ && fk_frozen_tree_.empty()) {
    evaluate_nw_force_(lambda, ghat, Z, nullptr, nullptr);
    return Z;
  }
  const size_t d = num_variables();
  if (frozen_.empty()) return 0.0;

  const cvm::real cutoff2 = fk_nsigmacut_ * fk_nsigmacut_;
  cvm::real Z_nw = 0.0;

  std::vector<unsigned> idx;
  if (!fk_frozen_tree_.empty()) {
    frozen_tree_query_(lambda, fk_nsigmacut_, idx);
  } else {
    std::vector<int> qb(d, 0);
    for (size_t i = 0; i < d; ++i) {
      cvm::real v = lambda[i] - fk_dom_lo_[i];
      if (fk_period_[i] > 0.0)
        v -= fk_dom_len_[i] * std::floor(v / fk_dom_len_[i]);
      qb[i] = fk_clamped_cell_index(v, fk_frozen_cell_width_[i],
                                    fk_frozen_cell_count_[i]);
    }

    if (!collect_frozen_stencil_(qb, 1, idx)) {
      evaluate_nw_force_(lambda, ghat, Z, nullptr, nullptr);
      return Z;
    }
  }
  for (unsigned ki : idx) {
    cvm::real const *c  = &f_center_[ki * d];   // flat arrays, see pack_frozen_soa_()
    cvm::real const *s2 = &f_sig2_[ki * d];
    cvm::real d2 = 0.0; bool over = false;
    for (size_t i = 0; i < d; ++i) {
      const cvm::real dd = wrap_diff_(i, lambda[i], c[i]);
      d2 += dd * dd / s2[i];
      if (d2 > cutoff2) { over = true; break; }
    }
    if (over) continue;
    const cvm::real w_raw = std::exp(-0.5 * d2);
    const cvm::real vc    = fk_val_at_cutoff_;
    const cvm::real phi   = (w_raw - vc) - vc * 0.5 * (cutoff2 - d2);
    if (phi <= 1e-300) continue;
    Z_nw += phi * f_Nk_[ki] * f_alpha_[ki];
  }
  return Z_nw;
}


// Frozen neighbor list at lambda: kernels within nsigmaCut + nlistSkin of their widths.
// Drift is measured in the smallest widths, so the list matches a full scan.
void colvarbias_fk::rebuild_frozen_nlist_(std::vector<cvm::real> const &lambda)
{
  const size_t d = num_variables();
  fk_nlist_.clear();
  fk_nlist_center_ = lambda;
  const cvm::real broad = (fk_nsigmacut_ + fk_nlist_skin_) * (1.0 + 1.0e-9);
  const cvm::real broad2 = broad * broad;

  // Candidates from the k-d tree or ceil(broad / nsigmaCut) cells on each side (cells
  // are a cutoff wide), else the full scan; the range check guards the int cast.
  const cvm::real reach_real = std::ceil(broad / fk_nsigmacut_);
  const bool use_tree = !fk_frozen_tree_.empty();
  if (use_tree || (fk_frozen_cell_list_valid_ && fk_finite(reach_real) &&
      reach_real >= 0.0 &&
      reach_real <= static_cast<cvm::real>(std::numeric_limits<int>::max()))) {
    std::vector<unsigned> idx;
    bool have_idx = false;
    if (use_tree) {
      frozen_tree_query_(lambda, broad, idx);
      have_idx = true;
    } else {
      const int reach = static_cast<int>(reach_real);
      std::vector<int> qb(d, 0);
      for (size_t i = 0; i < d; ++i) {
        cvm::real v = lambda[i] - fk_dom_lo_[i];
        if (fk_period_[i] > 0.0)
          v -= fk_dom_len_[i] * std::floor(v / fk_dom_len_[i]);
        qb[i] = fk_clamped_cell_index(v, fk_frozen_cell_width_[i],
                                      fk_frozen_cell_count_[i]);
      }
      have_idx = collect_frozen_stencil_(qb, reach, idx);
    }
    if (have_idx) {
      for (unsigned ki : idx) {
        cvm::real const *c  = &f_center_[ki * d];
        cvm::real const *s2 = &f_sig2_[ki * d];
        cvm::real d2 = 0.0; bool over = false;
        for (size_t i = 0; i < d; ++i) {
          const cvm::real dd = wrap_diff_(i, lambda[i], c[i]);
          d2 += dd * dd / s2[i];
          if (d2 > broad2) { over = true; break; }
        }
        if (!over) fk_nlist_.push_back(ki);
      }
      fk_nlist_valid_ = true;
      return;
    }
  }

  for (size_t k = 0; k < f_count_; ++k) {
    cvm::real const *c  = &f_center_[k * d];
    cvm::real const *s2 = &f_sig2_[k * d];
    cvm::real d2 = 0.0;
    for (size_t i = 0; i < d; ++i) {
      const cvm::real dd = wrap_diff_(i, lambda[i], c[i]);
      d2 += dd * dd / s2[i];
      if (d2 > broad2) break;
    }
    if (d2 <= broad2) fk_nlist_.push_back(k);
  }
  fk_nlist_valid_ = true;
}


// Rebuild after a freeze, or once lambda has moved nlistSkin smallest frozen widths.
bool colvarbias_fk::frozen_nlist_needs_rebuild_(std::vector<cvm::real> const &lambda) const
{
  if (!fk_nlist_valid_ || fk_nlist_center_.size() != num_variables()) return true;
  if (f_min_sig2_.size() != num_variables()) return true;
  // Nothing to visit; the next freeze invalidates the list.
  if (f_count_ == 0) return false;
  cvm::real d2 = 0.0;
  const cvm::real skin2 = fk_nlist_skin_ * fk_nlist_skin_;
  for (size_t i = 0; i < num_variables(); ++i) {
    const cvm::real dd = wrap_diff_(i, lambda[i], fk_nlist_center_[i]);
    d2 += dd * dd / f_min_sig2_[i];
    if (d2 > skin2) return true;
  }
  return false;
}


// Merge neighbor list around q (IDs within 2 thresh + nlistSkin merge widths): covers
// the deposit search near q and the first cascade search, so both match a full scan.
void colvarbias_fk::rebuild_merge_nlist_(std::vector<fk_kernel> const &pool,
                                         std::unordered_map<unsigned long long, size_t> const &idmap,
                                         fk_merge_index &mi,
                                         std::vector<unsigned long long> &nlist,
                                         std::vector<cvm::real> &center,
                                         std::vector<cvm::real> const &q,
                                         std::vector<cvm::real> const &sig) const
{
  const size_t d = num_variables();
  nlist.clear();
  center = q;
  const cvm::real broad = (2.0 * fk_thresh_ + fk_nlist_skin_) * (1.0 + 1.0e-9);
  const cvm::real broad2 = broad * broad;
  // The k-d tree gives candidates in pool order, as the full scan below.
  std::vector<size_t> cand;
  if (merge_index_candidates_(pool, idmap, mi, q, sig, broad, cand)) {
    for (size_t k : cand) {
      fk_kernel const &K = pool[k];
      cvm::real d2 = 0.0;
      for (size_t i = 0; i < d; ++i) {
        const cvm::real dd = wrap_diff_(i, q[i], K.center[i]);
        d2 += dd * dd / (sig[i] * sig[i] + 1.0e-300);
        if (d2 > broad2) break;
      }
      if (d2 <= broad2) nlist.push_back(K.id);
    }
    return;
  }
  for (size_t k = 0; k < pool.size(); ++k) {
    fk_kernel const &K = pool[k];
    cvm::real d2 = 0.0;
    for (size_t i = 0; i < d; ++i) {
      const cvm::real dd = wrap_diff_(i, q[i], K.center[i]);
      d2 += dd * dd / (sig[i] * sig[i] + 1.0e-300);
      if (d2 > broad2) break;
    }
    if (d2 <= broad2) nlist.push_back(K.id);
  }
}

// True once q is more than nlistSkin merge widths from where the list was built.
bool colvarbias_fk::merge_nlist_needs_rebuild_(std::vector<cvm::real> const &center,
                                               std::vector<cvm::real> const &q,
                                               std::vector<cvm::real> const &sig) const
{
  if (center.size() != num_variables()) return true;
  cvm::real d2 = 0.0;
  const cvm::real skin2 = fk_nlist_skin_ * fk_nlist_skin_;
  for (size_t i = 0; i < num_variables(); ++i) {
    const cvm::real dd = wrap_diff_(i, q[i], center[i]);
    d2 += dd * dd / (sig[i] * sig[i] + 1.0e-300);
    if (d2 > skin2) return true;
  }
  return false;
}


// Merge cascade: the giver goes into the closest kernel within thresh (count-weighted
// center and mean force, current merge width), repeating until none is near.
colvarbias_fk::fk_live_pool colvarbias_fk::live_pool_(bool est)
{
  if (est)
    return {z_kernels_, fk_z_idmap_, fk_z_mnlist_, fk_z_mnlist_center_, fk_z_mnlist_valid_, fk_z_mindex_,
            sigma_z_merge_, fk_z_total_n_, fk_z_sum_nk2_, fk_z_next_id_, fk_z_deposits_, fk_z_deposits_new_,
            fk_z_deposits_merge_, fk_z_cascade_absorbs_};
  return {kernels_, fk_idmap_, fk_mnlist_, fk_mnlist_center_, fk_mnlist_valid_, fk_mindex_, sigma_merge_,
          fk_total_n_, fk_sum_nk2_, fk_next_id_, fk_deposits_, fk_deposits_new_, fk_deposits_merge_,
          fk_cascade_absorbs_};
}


void colvarbias_fk::cascade_merge_(bool est, size_t giver)
{
  fk_live_pool P = live_pool_(est);
  // The merge list covers only the first search (see rebuild_merge_nlist_).
  bool use_nlist = P.mnlist_valid;
  while (giver < P.kernels.size()) {
    std::vector<cvm::real> const &sig = P.sigma_merge.empty() ? sigma0_ : P.sigma_merge;
    std::vector<cvm::real> const &c = P.kernels[giver].center;
    int const self = static_cast<int>(giver);
    int taker = -1;
    if (use_nlist) {
      taker = find_mergeable_in_(P.kernels, sig, c, self, &P.mnlist, &P.idmap, nullptr);
    } else {
      // Later searches use the k-d tree for a large pool, else the full scan.
      std::vector<size_t> cand;
      taker = merge_index_candidates_(P.kernels, P.idmap, P.mindex, c, sig, fk_thresh_, cand)
        ? find_mergeable_in_(P.kernels, sig, c, self, nullptr, nullptr, &cand)
        : find_mergeable_in_(P.kernels, sig, c, self, nullptr, nullptr, nullptr);
    }
    if (taker < 0) return;
    use_nlist = false;
    P.mnlist_valid = false;
    const size_t t = static_cast<size_t>(taker);
    fk_kernel       &T = P.kernels[t];
    fk_kernel const &G = P.kernels[giver];
    const cvm::real Nt = T.Nk;
    const cvm::real Ng = G.Nk;
    const cvm::real Ntot = Nt + Ng;
    if (Ntot <= 0.0) return;   // counts are always positive; guards against bad state
    const cvm::real inv = 1.0 / Ntot;
    // Keep sum Nk^2 current.
    P.sum_nk2 -= Nt * Nt + Ng * Ng;
    if (!est) {
      for (size_t i = 0; i < T.center.size(); ++i) {
        // Count-weighted center, using the giver's image nearest the taker.
        const cvm::real cg = T.center[i] + wrap_diff_(i, G.center[i], T.center[i]);
        T.center[i] = wrap_val_(i, (Nt * T.center[i] + Ng * cg) * inv);
        T.mu[i]     = mu_clamp_(i, (Nt * T.mu[i] + Ng * G.mu[i]) * inv);
      }
      merge_index_note_(P.mindex, T.id, T.center, false);
    } else {
      // Chan's rule: sigma^2 = count-weighted mean of (sigma_k^2 + (c_k - c)^2); the mean force is unclamped.
      std::vector<cvm::real> new_sigma(T.sigma.size(), 0.0);
      for (size_t i = 0; i < T.center.size(); ++i) {
        const cvm::real ct  = T.center[i];
        const cvm::real cg  = ct + wrap_diff_(i, G.center[i], ct);  // nearest image of the giver
        const cvm::real cn  = (Nt * ct + Ng * cg) * inv;
        const cvm::real d_t = cn - ct;
        const cvm::real d_g = cn - cg;
        const cvm::real var = (Nt * (T.sigma[i] * T.sigma[i] + d_t * d_t) +
                                Ng * (G.sigma[i] * G.sigma[i] + d_g * d_g)) * inv;
        new_sigma[i] = clamp_sigma_(i, std::sqrt(std::max(var, 0.0)));
        T.center[i] = wrap_val_(i, cn);
        T.mu[i]     = (Nt * T.mu[i] + Ng * G.mu[i]) * inv;
      }
      merge_index_note_(P.mindex, T.id, T.center, false);
      T.sigma = new_sigma;
      T.alpha = 1.0;
      for (size_t i = 0; i < T.sigma.size(); ++i) {
        if (T.sigma[i] > 0.0) T.alpha *= anchor_(i) / T.sigma[i];
      }
    }
    T.Nk = Ntot;
    P.sum_nk2 += Ntot * Ntot;
    // Remove the giver (last kernel into its slot); follow the survivor if it moved.
    const size_t last = P.kernels.size() - 1;
    const unsigned long long g_id = P.kernels[giver].id;
    size_t new_giver = t;
    if (giver != last && t == last) new_giver = giver;
    if (giver != last) {
      P.kernels[giver] = std::move(P.kernels[last]);
      P.idmap[P.kernels[giver].id] = giver;   // new index of the moved kernel
    }
    P.kernels.pop_back();
    P.idmap.erase(g_id);
    giver = new_giver;
    if (!est) recompute_sigma_for_kernel_(giver);
    ++P.cascade_absorbs;
  }
}


void colvarbias_fk::add_sample_(bool est, std::vector<cvm::real> const &q,
                                 std::vector<cvm::real> const &f)
{
  fk_live_pool P = live_pool_(est);
  ++P.deposits;
  const size_t d = num_variables();

  // The merge width is set on the first deposit, then only at refreshes.
  if (P.sigma_merge.empty()) {
    if (est) snapshot_z_sigma_merge_();
    else     snapshot_sigma_merge_();
  }

  // Merge list, rebuilt when the sample drifts; it also serves the first cascade search.
  std::vector<cvm::real> const &sig = P.sigma_merge.empty() ? sigma0_ : P.sigma_merge;
  if (!P.mnlist_valid || merge_nlist_needs_rebuild_(P.mnlist_center, q, sig)) {
    rebuild_merge_nlist_(P.kernels, P.idmap, P.mindex, P.mnlist, P.mnlist_center, q, sig);
    P.mnlist_valid = true;
  }
  int const k = find_mergeable_in_(P.kernels, sig, q, -1, &P.mnlist, &P.idmap, nullptr);

  if (k < 0) {
    // A new kernel at the merge width; nothing is within thresh of it, so there is no cascade.
    fk_kernel K;
    K.center = q;
    K.mu     = f;
    K.sigma  = sig;
    K.Nk     = 1.0;
    K.alpha  = 1.0;
    for (size_t i = 0; i < d; ++i) {
      if (K.sigma[i] > 0.0) K.alpha *= anchor_(i) / K.sigma[i];
    }
    P.total_n += 1.0;
    P.sum_nk2 += 1.0;
    P.kernels.push_back(std::move(K));
    fk_kernel &N = P.kernels.back();
    N.id = P.next_id++;                        // stable ID for the merge list
    P.idmap[N.id] = P.kernels.size() - 1;
    merge_index_note_(P.mindex, N.id, N.center, true);
    P.mnlist.push_back(N.id);                  // it sits at the sample, so it is in range
    ++P.deposits_new;
    return;
  }

  fk_kernel &K = P.kernels[static_cast<size_t>(k)];
  const cvm::real N_old = K.Nk;
  const cvm::real N_new = N_old + 1.0;
  P.sum_nk2 -= N_old * N_old;
  K.Nk = N_new;
  P.sum_nk2 += N_new * N_new;
  P.total_n += 1.0;
  if (!est) {
    // A running (Welford) mean, with the sample's nearest image; the width stays the merge width.
    for (size_t i = 0; i < d; ++i) {
      const cvm::real cs = K.center[i] + wrap_diff_(i, q[i], K.center[i]);
      K.center[i] = wrap_val_(i, (N_old * K.center[i] + cs) / N_new);
      K.mu[i]     = mu_clamp_(i, (N_old * K.mu[i] + f[i]) / N_new);
    }
    merge_index_note_(P.mindex, K.id, K.center, false);
    recompute_sigma_for_kernel_(static_cast<size_t>(k));
  } else {
    // The sample counts as a kernel of the merge width (Chan's rule).
    const cvm::real inv = 1.0 / N_new;
    for (size_t i = 0; i < d; ++i) {
      const cvm::real ct      = K.center[i];
      const cvm::real cs      = ct + wrap_diff_(i, q[i], ct);  // nearest image of the sample
      const cvm::real cn      = (N_old * ct + cs) * inv;
      const cvm::real d_old   = cn - ct;
      const cvm::real d_new   = cn - cs;
      const cvm::real var     = (N_old * (K.sigma[i] * K.sigma[i] + d_old * d_old) +
                                  1.0   * (sig[i]     * sig[i]     + d_new * d_new)) * inv;
      K.sigma[i]  = clamp_sigma_(i, std::sqrt(std::max(var, 0.0)));
      K.center[i] = wrap_val_(i, cn);
      K.mu[i]     = (N_old * K.mu[i] + f[i]) * inv;
    }
    merge_index_note_(P.mindex, K.id, K.center, false);
    K.alpha = 1.0;
    for (size_t i = 0; i < d; ++i) {
      if (K.sigma[i] > 0.0) K.alpha *= anchor_(i) / K.sigma[i];
    }
  }
  ++P.deposits_merge;
  cascade_merge_(est, static_cast<size_t>(k));
}


// One kernel pool as a block of the version 4 state; kernel IDs are kept for restarts.
template <typename OST>
void colvarbias_fk::write_pool_state_(OST &os, char const *key,
                                      std::vector<fk_kernel> const &pool,
                                      cvm::real total_n, cvm::real sum_nk2,
                                      std::vector<cvm::real> const &sigma_snap,
                                      cvm::step_number last_snap,
                                      unsigned long long deposits_total,
                                      unsigned long long deposits_new,
                                      unsigned long long deposits_merge,
                                      unsigned long long cascade_absorbs,
                                      unsigned long long silverman_snaps)
{
  const size_t d = num_variables();
  bool const snapshot_present = (sigma_snap.size() == d);
  fk_txt(os, key);
  fk_txt(os, " {\n");
  fk_line(os, nullptr, fk_u64{pool.size()}, total_n, sum_nk2, last_snap,
          fk_flag{snapshot_present});
  if (snapshot_present) fk_vec_line(os, nullptr, sigma_snap, d);
  fk_line(os, nullptr, deposits_total, deposits_new, deposits_merge, cascade_absorbs,
          silverman_snaps);
  fk_put_pool_rows(os, pool, d);
  fk_txt(os, "}\n");
}


// Read a pool block.  The bias data are replaced only once the whole block is read.
template <typename IST>
IST & colvarbias_fk::read_pool_state_(IST &is, char const *key,
                                       std::vector<fk_kernel> &pool,
                                       cvm::real &total_n, cvm::real &sum_nk2,
                                       std::vector<cvm::real> &sigma_snap,
                                       cvm::step_number &last_snap,
                                       unsigned long long &deposits_total,
                                       unsigned long long &deposits_new,
                                       unsigned long long &deposits_merge,
                                       unsigned long long &cascade_absorbs,
                                       unsigned long long &silverman_snaps)
{
  const size_t d = num_variables();
  std::string const block = std::string("'") + key + "'";
  auto fail = [&](std::string const &msg) -> IST & {
    cvmodule->error("FK state I/O: " + msg + ".", COLVARS_INPUT_ERROR);
    is.setstate(std::ios::failbit);
    return is;
  };
  auto const start_pos = is.tellg();
  if (!fk_token_is(is, key) || !fk_token_is(is, "{")) {
    is.clear();
    is.seekg(start_pos);
    return fail("expected " + block + " {");
  }
  unsigned long long M = 0;
  int snapshot_present = 1;
  cvm::real parsed_total_n = 0.0, parsed_sum_nk2 = 0.0;
  cvm::step_number parsed_last_snap = -1;
  unsigned long long parsed_deposits_total = 0, parsed_deposits_new = 0;
  unsigned long long parsed_deposits_merge = 0, parsed_cascade_absorbs = 0;
  unsigned long long parsed_silverman_snaps = 0;
  fk_get_u64(is, M);
  if (!(is >> parsed_total_n >> parsed_sum_nk2 >> parsed_last_snap)) return fail("malformed " + block + " block");
  fk_get_flag(is, snapshot_present);
  if (!is) return fail("malformed " + block + " block");
  if ((d != 0 && M > std::numeric_limits<size_t>::max() / d) ||
      (snapshot_present != 0 && snapshot_present != 1))
    return fail("invalid pool size or snapshot flag in " + block);
  std::vector<cvm::real> parsed_sigma_snap;
  if (snapshot_present) {
    parsed_sigma_snap.assign(d, 0.0);
    for (size_t i = 0; i < d; ++i)
      if (!(is >> parsed_sigma_snap[i])) return fail("malformed " + block + " block");
  }
  if (!(is >> parsed_deposits_total >> parsed_deposits_new >> parsed_deposits_merge
           >> parsed_cascade_absorbs >> parsed_silverman_snaps))
    return fail("malformed " + block + " block");
  std::vector<fk_kernel> parsed_pool;
  if (char const *why = fk_reserve_pool(is, parsed_pool, static_cast<size_t>(M), d))
    return fail(std::string(why) + " in " + block);
  for (size_t k = 0; k < M; ++k) {
    fk_kernel K;
    K.center.assign(d, 0.0);
    K.mu.assign    (d, 0.0);
    K.sigma.assign (d, 0.0);
    fk_get_u64(is, K.id);
    if (!is) return fail("malformed " + block + " block");
    for (size_t i = 0; i < d; ++i)
      if (!(is >> K.center[i])) return fail("malformed " + block + " block");
    for (size_t i = 0; i < d; ++i)
      if (!(is >> K.mu[i])) return fail("malformed " + block + " block");
    for (size_t i = 0; i < d; ++i)
      if (!(is >> K.sigma[i])) return fail("malformed " + block + " block");
    if (!(is >> K.Nk >> K.alpha)) return fail("malformed " + block + " block");
    parsed_pool.push_back(std::move(K));
  }
  if (!fk_token_is(is, "}")) return fail("expected '}' to close " + block);
  pool.swap(parsed_pool);
  sigma_snap.swap(parsed_sigma_snap);
  total_n = parsed_total_n;
  sum_nk2 = parsed_sum_nk2;
  last_snap = parsed_last_snap;
  deposits_total = parsed_deposits_total;
  deposits_new = parsed_deposits_new;
  deposits_merge = parsed_deposits_merge;
  cascade_absorbs = parsed_cascade_absorbs;
  silverman_snaps = parsed_silverman_snaps;
  return is;
}


// Version 4 body, either format: the lambda, estimator and frozen pools, then fk_extras.
template <typename OST>
void colvarbias_fk::write_state_body_(OST &os)
{
  const size_t d = num_variables();
  write_pool_state_(os, "fk_lambda_pool", kernels_, fk_total_n_, fk_sum_nk2_,
                    sigma_merge_, fk_last_snap_step_, fk_deposits_, fk_deposits_new_,
                    fk_deposits_merge_, fk_cascade_absorbs_, fk_silverman_snaps_);
  write_pool_state_(os, "fk_estimator_pool", z_kernels_, fk_z_total_n_, fk_z_sum_nk2_,
                    sigma_z_merge_, fk_z_last_snap_step_, fk_z_deposits_,
                    fk_z_deposits_new_, fk_z_deposits_merge_, fk_z_cascade_absorbs_,
                    fk_z_silverman_snaps_);
  // The frozen pool has no totals, snapshot or counters; its header holds constants.
  write_pool_state_(os, "fk_frozen_pool", frozen_, 0.0, 0.0, std::vector<cvm::real>(),
                    -1, 0, 0, 0, 0, 0);

  bool const anchor_present = (fk_sigma0_anchor_.size() == d);
  fk_txt(os, "fk_extras {\n");
  fk_line(os, "next_ids", fk_next_id_, fk_z_next_id_);
  fk_line(os, "last_accum", fk_last_accum_step_);
  // The flag after the counters: this step's .czar event is numbered (and its history frame
  // written), so a bias loaded at this step does not repeat them.
  fk_line(os, "diagnostics", fk_czar_writes_, fk_freeze_count_, fk_calls_,
          fk_flag{fk_czar_index_step_ == cvmodule->step_absolute()}, fk_mux_clip_hits_,
          fk_mux_clip_total_, fk_flag{fk_mux_warned_});
  fk_line(os, "adaptive", fk_flag{fk_adaptive_done_}, fk_adaptive_n_);
  fk_vec_line(os, "sigma0", sigma0_, d);
  fk_txt(os, "anchor_present ");
  os << fk_flag{anchor_present};
  if (anchor_present)
    for (size_t i = 0; i < d; ++i) {
      fk_txt(os, " ");
      os << fk_sigma0_anchor_[i];
    }
  fk_txt(os, "\n");
  fk_vec_line(os, "adaptive_mean", fk_av_mean_, d);
  fk_vec_line(os, "adaptive_M2", fk_av_M2_, d);
  fk_line(os, "z0", fk_z0_, fk_flag{fk_z0_ready_});
  fk_vec_line(os, "previous_applied", fk_prev_applied_, d);
  fk_line(os, "pending", fk_flag{fk_pending_valid_}, fk_flag{fk_pending_eligible_},
          fk_pending_step_);
  fk_vec_line(os, "pending_lambda", fk_pending_lambda_, d);
  fk_vec_line(os, "pending_estimator", fk_pending_estimator_, d);
  fk_vec_line(os, "pending_force", fk_pending_force_, d);
  fk_vec_line(os, "pending_applied", fk_pending_applied_, d);
  fk_txt(os, "}\n");
}


// Read what write_state_body_ wrote, then rebuild the derived data.  False on error.
template <typename IST>
bool colvarbias_fk::read_state_body_(IST &is)
{
  const size_t d = num_variables();
  if (!read_pool_state_(is, "fk_lambda_pool", kernels_, fk_total_n_, fk_sum_nk2_,
                        sigma_merge_, fk_last_snap_step_, fk_deposits_, fk_deposits_new_,
                        fk_deposits_merge_, fk_cascade_absorbs_, fk_silverman_snaps_))
    return false;
  if (!read_pool_state_(is, "fk_estimator_pool", z_kernels_, fk_z_total_n_,
                        fk_z_sum_nk2_, sigma_z_merge_, fk_z_last_snap_step_,
                        fk_z_deposits_, fk_z_deposits_new_, fk_z_deposits_merge_,
                        fk_z_cascade_absorbs_, fk_z_silverman_snaps_))
    return false;
  cvm::real frozen_total = 0.0, frozen_sum2 = 0.0;
  std::vector<cvm::real> frozen_snapshot;
  cvm::step_number frozen_last = -1;
  unsigned long long frozen_counters[5] = {0, 0, 0, 0, 0};
  if (!read_pool_state_(is, "fk_frozen_pool", frozen_, frozen_total, frozen_sum2,
                        frozen_snapshot, frozen_last, frozen_counters[0],
                        frozen_counters[1], frozen_counters[2], frozen_counters[3],
                        frozen_counters[4]))
    return false;

  auto expect = [&](char const *wanted) -> bool {
    if (fk_token_is(is, wanted)) return true;
    cvmodule->error("FK restart: expected v4 key '" + std::string(wanted) + "'.",
                    COLVARS_INPUT_ERROR);
    is.setstate(std::ios::failbit);
    return false;
  };
  auto read_vec = [&](char const *key, std::vector<cvm::real> &v) -> bool {
    if (!expect(key)) return false;
    v.assign(d, 0.0);
    for (size_t i = 0; i < d; ++i) is >> v[i];
    return true;
  };
  int step_output_done = 0, mux_warned = 0, adaptive_done = 0;
  int anchor_present = 0, z0_ready = 0;
  int pending_valid = 0, pending_eligible = 0;
  if (!expect("fk_extras") || !expect("{")) return false;
  if (!expect("next_ids")) return false;
  is >> fk_next_id_ >> fk_z_next_id_;
  if (!expect("last_accum")) return false;
  is >> fk_last_accum_step_;
  if (!expect("diagnostics")) return false;
  is >> fk_czar_writes_ >> fk_freeze_count_ >> fk_calls_;
  fk_get_flag(is, step_output_done);
  is >> fk_mux_clip_hits_ >> fk_mux_clip_total_;
  fk_get_flag(is, mux_warned);
  if (!expect("adaptive")) return false;
  fk_get_flag(is, adaptive_done);
  is >> fk_adaptive_n_;
  if (!read_vec("sigma0", sigma0_)) return false;
  if (!expect("anchor_present")) return false;
  fk_get_flag(is, anchor_present);
  fk_sigma0_anchor_.clear();
  if (anchor_present == 1) {
    fk_sigma0_anchor_.assign(d, 0.0);
    for (size_t i = 0; i < d; ++i) is >> fk_sigma0_anchor_[i];
  }
  if (!read_vec("adaptive_mean", fk_av_mean_) || !read_vec("adaptive_M2", fk_av_M2_))
    return false;
  if (!expect("z0")) return false;
  is >> fk_z0_;
  fk_get_flag(is, z0_ready);
  if (!read_vec("previous_applied", fk_prev_applied_)) return false;
  if (!expect("pending")) return false;
  fk_get_flag(is, pending_valid);
  fk_get_flag(is, pending_eligible);
  is >> fk_pending_step_;
  if (!read_vec("pending_lambda", fk_pending_lambda_) ||
      !read_vec("pending_estimator", fk_pending_estimator_) ||
      !read_vec("pending_force", fk_pending_force_) ||
      !read_vec("pending_applied", fk_pending_applied_))
    return false;
  int const flags[] = {step_output_done, mux_warned, adaptive_done, anchor_present, z0_ready,
                       pending_valid, pending_eligible};
  bool flags_ok = true;
  for (int f : flags) flags_ok = flags_ok && (f == 0 || f == 1);
  if (!is || !fk_token_is(is, "}") || !flags_ok) {
    cvmodule->error("FK restart: malformed v4 extras block.", COLVARS_INPUT_ERROR);
    is.setstate(std::ios::failbit);
    return false;
  }
  fk_mux_warned_ = (mux_warned != 0);
  fk_adaptive_done_ = (adaptive_done != 0);
  fk_z0_ready_ = (z0_ready != 0);
  fk_pending_valid_ = (pending_valid != 0);
  fk_pending_eligible_ = (pending_eligible != 0);
  if (rebuild_after_read_(step_output_done != 0) != COLVARS_OK) {
    is.setstate(std::ios::failbit);
    return false;
  }
  return true;
}


// Rewrites the .czar snapshot and, on historyFreq steps, appends to .czar.hist.
int colvarbias_fk::write_output_files()
{
  if (!fk_czar_) return COLVARS_OK;
  // The write index was assigned in update(); a history frame of the same step and an
  // unscheduled write (end of run) reuse the latest index.
  int error_code = write_z_pool_(".czar", /*close_stream=*/true);
  // At most one history frame per step, none before a run has made a step (run 0), and
  // none after a failed one: reopening the file would move the frames written so far to
  // a backup.
  cvm::step_number const step = cvmodule->step_absolute();
  if (fk_czar_out_freq_ > 0 && !fk_history_failed_ && step != fk_history_last_step_ &&
      cvmodule->step_relative() > 0 && (step % fk_czar_out_freq_) == 0) {
    int const history_error = write_z_pool_(".czar.hist", /*close_stream=*/false);
    if (history_error == COLVARS_OK) fk_history_last_step_ = step;
    else fk_history_failed_ = true;
    error_code |= history_error;
  }
  return error_code;
}


// Text state, version 4: header (dimension, fingerprint), then write_state_body_.
std::ostream & colvarbias_fk::write_state_data(std::ostream &os)
{
  const size_t d = num_variables();
  std::streamsize const old_precision = os.precision();
  std::ios::fmtflags const old_flags = os.flags();
  os << std::setprecision(std::numeric_limits<cvm::real>::max_digits10);
  os << "fk_state_version" << " " << 4 << "\n"
     << "fk_state_dimension " << d << "\n"
     << "fk_state_fingerprint " << fk_config_fingerprint_ << "\n";
  write_state_body_(os);
  os.flags(old_flags);
  os.precision(old_precision);
  return os;
}


// Read a version 4 text state.
std::istream & colvarbias_fk::read_state_data(std::istream &is)
{
  const size_t d = num_variables();
  std::string key;
  int version = 0;
  size_t state_d = 0;
  unsigned long long fingerprint = 0;
  if (!(is >> key)) return is;
  if (key != "fk_state_version" || !(is >> version) || version != 4 || !(is >> key) ||
      key != "fk_state_dimension" || !(is >> state_d) || state_d != d || !(is >> key) ||
      key != "fk_state_fingerprint" || !(is >> fingerprint)) {
    cvmodule->error("FK restart: not a version 4 FK state of this dimension (states of FK builds before "
                    "version 4 are not read).", COLVARS_INPUT_ERROR);
    is.setstate(std::ios::failbit);
    return is;
  }
  if (!accept_state_fingerprint_(fingerprint, "FK restart")) {
    is.setstate(std::ios::failbit);
    return is;
  }
  read_state_body_(is);
  return is;
}


// Restart helpers shared by the text and binary state formats.

// Hash of the settings the saved pools depend on (11 significant digits, so last-bit
// differences pass).  maxForce and muxClamp may change, as in ABF; kBT may not (unlike
// ABF), nor zeroMeanPeriodic.
unsigned long long colvarbias_fk::compute_configuration_fingerprint_(bool flip_zero_mean) const
{
  std::ostringstream canonical;
  canonical << std::scientific << std::setprecision(10)
            << "fk_state=4;d=" << num_variables()
            << ";units=" << cvmodule->proxy->units;
  canonical << ";bias_dt=" << time_step_factor
            << ";proxy_dt=" << cvmodule->proxy->time_step_factor()
            << ";step_zero_data=" <<
                 (is_enabled(f_cvb_step_zero_data) ? 1 : 0)
            << ";pace=" << fk_pace_ << ";refresh=" << fk_refresh_
            << ";biasfactor=" << fk_biasfactor_
            << ";thresh=" << fk_thresh_ << ";nsigma=" << fk_nsigmacut_
            << ";sigmamaxfactor=" << fk_sigma_max_factor_
            << ";z0cap=" << fk_z0_sample_cap_
            << ";nosilverman=" << (fk_no_silverman_ ? 1 : 0)
            << ";czar=" << (fk_czar_ ? 1 : 0)
            << ";adaptive=" << (fk_adaptive_sigma_ ? 1 : 0)
            << ";adaptive_stride=" << fk_adaptive_stride_;
  for (size_t i = 0; i < num_variables(); ++i) {
    canonical << ";axis=" << i
              << ",cv_name_size=" << colvars[i]->name.size()
              << ",cv_name=" << colvars[i]->name
              << ",G=" << (fk_axis_czar_[i] ? 1 : 0)
              << ",X=" << (fk_axis_external_[i] ? 1 : 0)
              << ",Odelay=" << (fk_axis_delayed_[i] ? 1 : 0)
              << ",current=" <<
                 (colvars[i]->is_enabled(f_cv_total_force_current_step) ? 1 : 0)
              << ",subtract=" <<
                 (colvars[i]->is_enabled(f_cv_subtract_applied_force) ? 1 : 0)
              << ",cv_dt=" << colvars[i]->get_time_step_factor()
              << ",kappa=" << fk_kappa_[i]
              << ",period=" << fk_period_[i]
              << ",domlo=" << fk_dom_lo_[i] << ",domhi=" << fk_dom_hi_[i]
              << ",sigmaMin=" << fk_sigma_min_v_[i];
    if (!fk_adaptive_sigma_) canonical << ",sigma0=" << sigma0_[i];
    std::vector<std::shared_ptr<colvar::cvc> > const &components =
      colvars[i]->get_cvcs();
    canonical << ",components=" << components.size();
    for (size_t j = 0; j < components.size(); ++j)
      canonical << ":" << components[j]->function_type();
  }
  canonical << ";kBT=" << fk_kbt_init_
            << ";zeroMeanPeriodic=" << ((fk_zero_mean_periodic_ != flip_zero_mean) ? 1 : 0);

  std::string const bytes = canonical.str();
  unsigned long long hash = 1469598103934665603ULL;
  for (size_t i = 0; i < bytes.size(); ++i) {
    hash ^= static_cast<unsigned char>(bytes[i]);
    hash *= 1099511628211ULL;
  }
  return hash;
}


// Accept the fingerprint of this run; otherwise refuse, naming zeroMeanPeriodic when it is
// the only difference.
bool colvarbias_fk::accept_state_fingerprint_(unsigned long long fingerprint, char const *what)
{
  if (fingerprint == fk_config_fingerprint_) return true;
  // Without a periodic axis zeroMeanPeriodic does nothing, so either setting matches.
  bool any_periodic = false;
  for (size_t i = 0; i < num_variables(); ++i) any_periodic = any_periodic || fk_period_[i] > 0.0;
  if (!any_periodic && fingerprint == compute_configuration_fingerprint_(true))
    return true;
  std::string const zm = fk_zero_mean_periodic_ ? "on" : "off";
  std::string why = "the configuration fingerprint of the state does not match this run "
                    "(it covers the names, component types and boundaries of the colvars, "
                    "the FK parameters, the temperature and "
                    "zeroMeanPeriodic)";
  if (any_periodic && fingerprint == compute_configuration_fingerprint_(true))
    why = "the state was written with zeroMeanPeriodic " +
          std::string(fk_zero_mean_periodic_ ? "off" : "on") + " and this run has it " + zm +
          "; the applied field would change";
  cvmodule->error(std::string(what) + ": " + why + ".  Restore the matching "
                  "configuration and temperature, or start fresh without this state.",
                  COLVARS_INPUT_ERROR);
  return false;
}


// Validate the state and rebuild derived data; kernels keep their stored order, so sums
// match an uninterrupted run.
int colvarbias_fk::rebuild_after_read_(bool step_output_done)
{
  const size_t d = num_variables();
  auto fail = [&](std::string const &why) -> int {
    return cvmodule->error("FK restart: " + why, COLVARS_INPUT_ERROR);
  };
  auto finite_vector = [&](std::vector<cvm::real> const &v) -> bool {
    if (v.size() != d) return false;
    for (size_t i = 0; i < d; ++i)
      if (!fk_finite(v[i])) return false;
    return true;
  };

  if (!finite_vector(sigma0_)) return fail("invalid sigma0 vector.");
  for (size_t i = 0; i < d; ++i)
    if (sigma0_[i] <= 0.0) return fail("sigma0 must be positive.");
  if (!fk_finite(fk_adaptive_n_) || fk_adaptive_n_ < 0.0 ||
      !finite_vector(fk_av_mean_) || !finite_vector(fk_av_M2_))
    return fail("invalid adaptive-sigma state.");
  // Wrapping the mean can introduce a small negative roundoff term in a periodic second moment.
  for (size_t i = 0; i < d; ++i) {
    if (fk_av_M2_[i] >= 0.0) continue;
    const cvm::real scale = std::max(std::fabs(fk_av_mean_[i]),
                                     std::max(fk_period_[i], fk_chart_period_[i]));
    const cvm::real slack = 64.0 * std::numeric_limits<cvm::real>::epsilon() *
                            std::max(cvm::real(1), fk_adaptive_n_);
    if (std::sqrt(-fk_av_M2_[i]) / std::sqrt(slack) > scale)
      return fail("negative adaptive-sigma second moment.");
  }

  bool const pre_warmup = fk_adaptive_sigma_ && !fk_adaptive_done_;
  if ((kernels_.empty() && !sigma_merge_.empty()) ||
      (z_kernels_.empty() && !sigma_z_merge_.empty()))
    return fail("a sigma snapshot exists without its kernel pool.");
  if (pre_warmup) {
    if (!kernels_.empty() || !z_kernels_.empty() || !frozen_.empty() ||
        !fk_sigma0_anchor_.empty() || !sigma_merge_.empty() ||
        !sigma_z_merge_.empty())
      return fail("pre-warmup state contains kernels, snapshots, or a locked anchor.");
    sigma_max_eff_.assign(d, 0.0);
  } else {
    if (!finite_vector(fk_sigma0_anchor_)) return fail("invalid sigma0 anchor.");
    for (size_t i = 0; i < d; ++i)
      if (fk_sigma0_anchor_[i] <= 0.0) return fail("sigma0 anchor must be positive.");
    int const cap_err = compute_sigma_max_eff_(false);
    if (cap_err != COLVARS_OK) return cap_err;
  }

  // Widths of a snapshot or a pool lie between the floor and the cap (any positive width
  // before the warmup ends).
  auto width_ok = [&](size_t i, cvm::real s) -> bool {
    if (!fk_finite(s) || s <= 0.0) return false;
    if (pre_warmup) return true;
    cvm::real const tol = 1.0e-10 * std::max(cvm::real(1.0), sigma_max_eff_[i]);
    return s >= fk_sigma_min_v_[i] - tol && s <= sigma_max_eff_[i] + tol;
  };
  auto validate_snapshot = [&](std::vector<cvm::real> const &snap, bool required, char const *label) -> bool {
    if (snap.empty() && !required) return true;
    bool ok = snap.size() == d;
    for (size_t i = 0; ok && i < d; ++i) ok = width_ok(i, snap[i]);
    if (!ok) fail(std::string(label) + " sigma snapshot is missing or holds an invalid bandwidth.");
    return ok;
  };
  if (!pre_warmup &&
      (!validate_snapshot(sigma_merge_, !kernels_.empty(), "lambda") ||
       !validate_snapshot(sigma_z_merge_, !z_kernels_.empty(), "estimator")))
    return COLVARS_INPUT_ERROR;

  // One pass over a pool: finite values, positive counts and widths in range, nonzero IDs,
  // the largest ID and the totals (uniqueness of the IDs is checked below).
  auto validate_pool = [&](std::vector<fk_kernel> const &pool, cvm::real total_n, cvm::real sum_nk2,
                           bool check_totals, char const *label, unsigned long long &max_id) -> bool {
    cvm::real sum = 0.0, sum2 = 0.0;
    max_id = 0;
    for (fk_kernel const &K : pool) {
      bool ok = finite_vector(K.center) && finite_vector(K.mu) && K.sigma.size() == d &&
                fk_finite(K.Nk) && K.Nk > 0.0 && fk_finite(K.alpha) && K.alpha > 0.0 && K.id != 0;
      for (size_t i = 0; ok && i < d; ++i) ok = width_ok(i, K.sigma[i]);
      if (!ok) {
        fail(std::string(label) + " pool has invalid values, bandwidths or IDs.");
        return false;
      }
      max_id = std::max(max_id, K.id);
      sum += K.Nk;
      sum2 += K.Nk * K.Nk;
    }
    if (check_totals) {
      cvm::real const tol_n = 1.0e-9 * std::max(cvm::real(1.0), std::fabs(sum));
      cvm::real const tol_2 = 1.0e-9 * std::max(cvm::real(1.0), std::fabs(sum2));
      if (!fk_finite(total_n) || !fk_finite(sum_nk2) ||
          total_n < 0.0 || sum_nk2 < 0.0 ||
          std::fabs(total_n - sum) > tol_n || std::fabs(sum_nk2 - sum2) > tol_2) {
        fail(std::string(label) + " cumulative weights are inconsistent.");
        return false;
      }
    }
    return true;
  };

  unsigned long long live_max = 0, z_max = 0, frozen_max = 0;
  if (!validate_pool(kernels_, fk_total_n_, fk_sum_nk2_, true,
                     "lambda", live_max) ||
      !validate_pool(z_kernels_, fk_z_total_n_, fk_z_sum_nk2_, true,
                     "estimator", z_max) ||
      !validate_pool(frozen_, 0.0, 0.0, false, "frozen", frozen_max))
    return COLVARS_INPUT_ERROR;
  if (frozen_.size() && kernels_.empty())
    return fail("a frozen applied field exists without a live pool.");
  if (fk_next_id_ <= std::max(live_max, frozen_max) || fk_z_next_id_ <= z_max)
    return fail("next stable-kernel ID is not monotonic.");
  fk_idmap_.clear();
  for (size_t k = 0; k < kernels_.size(); ++k) fk_idmap_[kernels_[k].id] = k;
  fk_z_idmap_.clear();
  for (size_t k = 0; k < z_kernels_.size(); ++k) fk_z_idmap_[z_kernels_[k].id] = k;
  std::vector<unsigned long long> frozen_ids;
  frozen_ids.reserve(frozen_.size());
  for (fk_kernel const &K : frozen_) frozen_ids.push_back(K.id);
  std::sort(frozen_ids.begin(), frozen_ids.end());
  if (fk_idmap_.size() != kernels_.size() || fk_z_idmap_.size() != z_kernels_.size() ||
      std::adjacent_find(frozen_ids.begin(), frozen_ids.end()) != frozen_ids.end())
    return fail("a pool has duplicate kernel IDs.");

  if (!fk_finite(fk_z0_) || fk_z0_ <= 0.0 ||
      (fk_z0_ready_ && frozen_.empty()))
    return fail("invalid Z0/frozen-field state.");
  if (!finite_vector(fk_prev_applied_) || !finite_vector(fk_pending_lambda_) ||
      !finite_vector(fk_pending_estimator_) || !finite_vector(fk_pending_force_) ||
      !finite_vector(fk_pending_applied_))
    return fail("invalid applied-force or pending vectors.");
  // Stored applied forces are not checked against maxForce, which may have changed.
  if (fk_pending_eligible_ != fk_pending_valid_)
    return fail("pending validity and eligibility flags disagree.");
  if (fk_pending_valid_ && (!fk_has_delayed_axes_ || fk_pending_step_ < 0))
    return fail("pending sample is incompatible with the current axes.");
  if (fk_pending_valid_ && (fk_pending_step_ % fk_pace_) != 0)
    return fail("pending sample step is not on the deposition cadence.");
  if (fk_pending_valid_) {
    for (size_t i = 0; i < d; ++i) {
      cvm::real const tol = 1.0e-12 *
        std::max(cvm::real(1.0), std::fabs(fk_prev_applied_[i]));
      if (std::fabs(fk_pending_applied_[i] - fk_prev_applied_[i]) > tol)
        return fail("pending applied force does not match the sampled-step force.");
    }
  }
  if (!fk_pending_valid_ && fk_pending_step_ != -1)
    return fail("inactive pending sample has a non-sentinel step.");

  fk_mnlist_.clear();
  fk_z_mnlist_.clear();
  fk_mnlist_center_.clear();
  fk_z_mnlist_center_.clear();
  fk_mnlist_valid_ = false;
  fk_z_mnlist_valid_ = false;
  fk_mindex_.clear();
  fk_z_mindex_.clear();
  fk_nlist_.clear();
  fk_nlist_center_.clear();
  fk_nlist_valid_ = false;
  fk_frozen_cell_bins_.clear();
  fk_frozen_cell_map_hd_.clear();
  fk_frozen_cell_width_.clear();
  fk_frozen_cell_count_.clear();
  fk_frozen_cell_list_valid_ = false;
  fk_frozen_cell_sparse_ = false;
  // Index the restored field from scratch (the incremental tree state is not saved).
  fk_frozen_tree_.clear();
  fk_frozen_tree_scale_.clear();
  fk_frozen_tree_rho_ = 1.0;
  fk_frozen_loose_.clear();
  fk_frozen_loose_flag_.clear();
  fk_frozen_loose_tree_.clear();
  pack_frozen_soa_();
  rebuild_frozen_tree_();
  if (fk_frozen_tree_.empty()) rebuild_frozen_cell_list_();
  // The gauge follows from restored data, so it is recomputed, not stored.
  refresh_gauge_();
  // The outputs of the state's step are not produced again: the state records them, and a
  // bias reloaded in place also keeps its own record.
  fk_czar_index_step_ =
    (step_output_done || fk_czar_index_step_ == state_file_step) ? state_file_step : -1;
  fk_history_last_step_ =
    (step_output_done || fk_history_last_step_ == state_file_step) ? state_file_step : -1;

  return COLVARS_OK;
}


// Binary state (COLVARS_BINARY_RESTART, or engine checkpoints such as GROMACS): version
// 4 as in the text format.
cvm::memory_stream & colvarbias_fk::write_state_data(cvm::memory_stream &os)
{
  const size_t d = num_variables();
  const uint64_t magic = 0x464b434f4c563034ULL;  // the ASCII characters FKCOLV04
  const uint32_t version = 4;
  os << magic << version << static_cast<uint64_t>(d) <<
        static_cast<uint64_t>(fk_config_fingerprint_);
  write_state_body_(os);
  return os;
}

// Read a version 4 binary state.
cvm::memory_stream & colvarbias_fk::read_state_data(cvm::memory_stream &is)
{
  const size_t d = num_variables();
  uint64_t magic = 0, state_d = 0, fingerprint = 0;
  uint32_t version = 0;
  is >> magic >> version >> state_d >> fingerprint;
  if (!is || magic != 0x464b434f4c563034ULL || version != 4 || state_d != static_cast<uint64_t>(d)) {
    cvmodule->error("FK binary restart: not a version 4 FK state of this dimension (states of FK builds "
                    "before version 4 are not read).", COLVARS_INPUT_ERROR);
    is.setstate(std::ios::failbit);
    return is;
  }
  if (!accept_state_fingerprint_(static_cast<unsigned long long>(fingerprint), "FK binary restart")) {
    is.setstate(std::ios::failbit);
    return is;
  }
  read_state_body_(is);
  return is;
}


// The Colvars unit system; NAMD sets none and works in kcal/mol and angstrom ("real").
std::string colvarbias_fk::unit_system_() const
{
  std::string const &units = cvmodule->proxy->units;
  return (units.empty() && cvmodule->proxy->engine_name() == "NAMD") ? "real" : units;
}


// Energy unit label for the .czar header, from the Colvars unit system.
std::string colvarbias_fk::native_energy_unit_() const
{
  std::string const units = unit_system_();
  if (units == "real") return "kcal/mol";
  if (units == "gromacs") return "kJ/mol";
  if (units == "metal") return "eV";
  return units.empty() ? "native" : (units + "_energy");
}


// Infer units only for a linear combination whose components agree.
std::string colvarbias_fk::native_cv_unit_(size_t i) const
{
  if (i >= num_variables() || !colvars[i]->is_enabled(f_cv_linear)) return "native";
  std::vector<std::shared_ptr<colvar::cvc> > const &components =
    colvars[i]->get_cvcs();
  if (components.empty()) return "native";
  bool all_angle = true, all_length = true, all_dimensionless = true;
  for (size_t j = 0; j < components.size(); ++j) {
    std::string const t = components[j]->function_type();
    bool const angle =
      t == "angle" || t == "dipoleAngle" || t == "dihedral" ||
      t == "orientationAngle" || t == "spinAngle" ||
      t == "eulerPhi" || t == "eulerPsi" || t == "eulerTheta" ||
      t == "polarPhi" || t == "polarTheta";
    bool const length =
      t == "distance" || t == "distanceZ" || t == "distanceXY" ||
      t == "distancePairs" || t == "gyration" || t == "rmsd";
    all_angle = all_angle && angle;
    all_length = all_length && length;
    all_dimensionless = all_dimensionless && (t == "alchLambda" || t == "tilt");
  }
  if (all_angle) return "degree";
  if (all_dimensionless) return "dimensionless";
  if (all_length && (unit_system_() == "real" || unit_system_() == "metal")) return "angstrom";
  if (all_length) return "native_length";
  return "native";
}


// .czar estimator label: czar (geometric extended), ti (external) or abf (ordinary).
std::string colvarbias_fk::axis_estimator_(size_t i) const
{
  if (i < fk_axis_czar_.size() && fk_axis_czar_[i]) return "czar";
  if (i < fk_axis_external_.size() && fk_axis_external_[i]) return "ti";
  return "abf";
}


// Write the estimator pool for czar_integrate: a snapshot (close_stream) or one frame
// appended to the history.
int colvarbias_fk::write_z_pool_(std::string const &suffix, bool close_stream)
{
  // Build the path when writing, because output_prefix() is still empty in init().
  std::string const op = cvmodule->output_prefix();
  std::string const prefix = op.empty() ? name : (op + "." + name);
  std::string const path = prefix + suffix;
  std::ostream &os = cvmodule->proxy->output_stream(path, "CZAR z-pool dump");
  if (!os.good()) {
    // Close a stream left in an error state, so the next attempt opens the file again.
    cvmodule->proxy->close_output_stream(path);
    return cvmodule->error("Error: FK cannot write \"" + path + "\".\n",
                           COLVARS_FILE_ERROR);
  }
  const size_t d = num_variables();

  // kT in the module's energy units (czar_integrate -t overrides it).
  cvm::real const kBT =
    cvmodule->proxy->boltzmann() * cvmodule->proxy->target_temperature();

  std::streamsize const old_precision = os.precision();
  std::ios::fmtflags const old_flags = os.flags();
  os << std::setprecision(std::numeric_limits<cvm::real>::max_digits10);
  cvm::step_number const step = cvmodule->step_absolute();
  if (!close_stream)
    os << "# snapshot_begin " << step << " " << fk_czar_writes_ << "\n";
  os << "# CZAR z-kernel file -- FK-eABF (Colvars)\n"
     << "# Generated at step " << step << "\n"
     << "# write_index " << fk_czar_writes_ << "\n"
     << "#\n# KEY METADATA\n"
     << "format fk_czar 2\n"
     << "snapshot_mode cumulative\n"
     << "kernel_form standard_gauss\n"
     << "dim " << d << "\n"
     << "kT " << kBT << "\n"
     << "energy_unit " << native_energy_unit_() << "\n"
     << "cv_name";
  for (size_t i = 0; i < d; ++i) {
    std::string cv_name = colvars[i]->name;
    std::replace(cv_name.begin(), cv_name.end(), ' ', '_');
    os << " " << cv_name;
  }
  os << "\ncv_type";
  for (size_t i = 0; i < d; ++i) {
    std::vector<std::shared_ptr<colvar::cvc> > const &components =
      colvars[i]->get_cvcs();
    os << " ";
    if (components.empty()) {
      os << "unknown";
    } else {
      for (size_t j = 0; j < components.size(); ++j)
        os << (j ? "+" : "") << components[j]->function_type();
    }
  }
  os << "\n" << "cv_unit";
  for (size_t i = 0; i < d; ++i) os << " " << native_cv_unit_(i);
  os << "\n" << "axis_estimator";
  for (size_t i = 0; i < d; ++i) os << " " << axis_estimator_(i);
  os << "\nkappa";
  for (size_t i = 0; i < d; ++i) os << " " << fk_kappa_[i];
  os << "\nperiodic";
  for (size_t i = 0; i < d; ++i)
    os << " " << (fk_period_[i] > 0.0 ? 1 : 0);
  os << "\n" << "period";
  for (size_t i = 0; i < d; ++i) os << " " << fk_period_[i];
  // czar_integrate's grid domain; a non-periodic colvar without both boundaries gets the
  // extent of the kernels (center +- nsigmaCut widths).
  std::vector<cvm::real> dom_min(fk_dom_lo_), dom_max(fk_dom_hi_);
  for (size_t i = 0; i < d; ++i) {
    bool const bounded = colvars[i]->is_enabled(f_cv_lower_boundary) &&
                         colvars[i]->is_enabled(f_cv_upper_boundary);
    if (fk_period_[i] > 0.0 || bounded || z_kernels_.empty()) continue;
    for (size_t k = 0; k < z_kernels_.size(); ++k) {
      cvm::real const r = fk_nsigmacut_ * z_kernels_[k].sigma[i];
      cvm::real const a = z_kernels_[k].center[i] - r, b = z_kernels_[k].center[i] + r;
      if (k == 0 || a < dom_min[i]) dom_min[i] = a;
      if (k == 0 || b > dom_max[i]) dom_max[i] = b;
    }
  }
  os << "\ndomMin";
  for (size_t i = 0; i < d; ++i) os << " " << dom_min[i];
  os << "\ndomMax";
  for (size_t i = 0; i < d; ++i) os << " " << dom_max[i];
  os << "\nsigma0";
  for (size_t i = 0; i < d; ++i) os << " " << anchor_(i);  // the base width anchor
  // sigma_min: sigmaMin, else the narrowest z kernel; czar_integrate sizes its grid from it.
  os << "\nsigma_min_mode " << (fk_sigma_min_given_ ? "manual" : "none") << "\nsigma_min";
  for (size_t i = 0; i < d; ++i) {
    cvm::real w = fk_sigma_min_v_[i];
    if (!fk_sigma_min_given_) {
      w = anchor_(i);
      for (size_t k = 0; k < z_kernels_.size(); ++k) w = std::min(w, z_kernels_[k].sigma[i]);
    }
    os << " " << w;
  }
  os << "\nnkernels " << z_kernels_.size() << "\n#\n"
     << "# COLUMNS: Nk";
  for (size_t i = 0; i < d; ++i) os << " center_" << i;
  for (size_t i = 0; i < d; ++i) os << " mu_" << i;
  for (size_t i = 0; i < d; ++i) os << " sigma_k_" << i;
  os << "\n# NOTE: each mu is an unclamped native generalized force.\n"
     << "# domMin/domMax: colvar boundaries, a full period, or (non-periodic colvar\n"
     << "# without boundaries) the extent of these kernels +- nsigmaCut widths.\n"
     << "# axis_estimator=czar: dA/dq=-mu_NW-kT*d(ln rho)/dq.\n"
     << "# axis_estimator=ti or abf: dA/dq=-mu_NW (no density term).\n"
     << "# Gaussian convention: kernel = (prod sigma0_i/sigma_k_i) * "
        "exp(-0.5*sum (d_i/sigma_k_i)^2).\n"
     << "#\n";
  fk_text_row row(os);
  for (fk_kernel const &K : z_kernels_) {
    if (row.fast()) {
      fk_write_czar_row(row, K, d);
      row.write();
    } else {
      fk_write_czar_row(os, K, d);
    }
  }
  if (!close_stream)
    os << "# snapshot_end " << step << " " << fk_czar_writes_ << "\n";
  os.flags(old_flags);
  os.precision(old_precision);
  // Check the stream after flushing and before closing (the proxy reports no flush or
  // close errors).  The snapshot is closed, the history kept open; after a failure the
  // stream is closed.
  cvmodule->proxy->flush_output_stream(path);
  bool const written = os.good();
  if (close_stream || !written) cvmodule->proxy->close_output_stream(path);
  if (!written)
    return cvmodule->error("Error: FK could not write " +
                           std::string(close_stream ? "the snapshot " : "a history frame to ") +
                           "\"" + path + "\" at step " + cvm::to_str(step) +
                           " (disk full?); the file may hold an incomplete frame.  " +
                           std::string(close_stream ? "The next output step writes it again."
                                                    : "No further history frames are written "
                                                      "in this run.") + "\n",
                           COLVARS_FILE_ERROR);

  return COLVARS_OK;
}
