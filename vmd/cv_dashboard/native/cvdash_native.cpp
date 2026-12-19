// Colvars Dashboard - optional compiled backend (a Tcl extension, built
// against the Tcl stubs library, so one build serves every VMD of a
// platform with Tcl 8.6; or with VMD's plugins, see ../Makefile).
//
//   ::cvdash_native::acov values maxlag ?periodic? ?period?
//   ::cvdash_native::dot a b
//   ::cvdash_native::polyline xs ys x0 xmin dx w y1 ymin dy h
//   ::cvdash_native::wrapped_runs xs ys period x0 xmin dx w y1 ymin dy h
//   ::cvdash_native::running_mean ys w
//   ::cvdash_native::plain values ?allowempty?
//
// The autocovariances of a series at lags 0..maxlag:
//   cov(t) = sum over i of d(i) d(i+t), divided by n - t,
// d being the deviations from the mean (a periodic series: of its unit
// vectors cos, sin, the sums of both parts), by FFT: the same sums as
// Stats::_acov of the dashboard, to rounding. The dashboard works without
// it (its Tcl FFT); with it, the autocorrelation time of 10,000 frames
// takes about a millisecond instead of about 90.
//
// dot: the sum of the products of two lists, in order, as VMD's vecdot
// (a Tcl procedure) computes it (built without contraction into fused
// multiply-adds, so the same rounding): correlations 30 times faster.
//
// polyline, wrapped_runs, running_mean: the plots' lines (Plots::_line,
// Plot::wrapped_runs) and running means (Stats::running_mean), the same
// arithmetic in the same order, so the same numbers.
//
// plain: 1 when every value is a plain decimal number (digits, sign,
// point, exponent), finite, of magnitude below 1e300 (or "", allowed);
// else 0, and the dashboard checks the values one by one as before (so
// that what is accepted never differs from the Tcl checks).

// The version is that of this set of commands, not of the dashboard, which
// asks for exactly the one it knows (Stats::native_version): files of two
// versions never work together, and may be installed side by side. Increase
// it when a command changes what it takes or gives (a new command needs no
// new version: the dashboard looks for each one), here and in pkgIndex.tcl,
// ../Makefile and ../lib/stats.tcl (tests/test_fast.tcl compares them).
#define CVDASH_NATIVE_VERSION "1.0"

#include <tcl.h>

// (Tcl 8.6 counts list elements with int; Tcl 9 with Tcl_Size)
#ifndef TCL_SIZE_MAX
typedef int Tcl_Size;
#endif

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

const double pi = 3.14159265358979323846;

// Missing values are NaN. Told by their bits: std::isnan is always false
// when VMD's plugins are compiled with -ffast-math.
inline uint64_t bits(double x) {
    uint64_t b;
    std::memcpy(&b, &x, sizeof b);
    return b & 0x7fffffffffffffffULL;
}
inline bool missing(double x) { return bits(x) > 0x7ff0000000000000ULL; }
inline bool finite_value(double x) { return bits(x) < 0x7ff0000000000000ULL; }
inline double no_value() {
    const uint64_t b = 0x7ff8000000000000ULL;
    double x;
    std::memcpy(&x, &b, sizeof x);
    return x;
}

typedef std::complex<double> cplx;

// In-place radix-2 FFT of a power-of-2 length; inverse: e^{+i}, without 1/n.
void fft(std::vector<cplx>& a, bool inverse) {
    const size_t n = a.size();
    if (n < 2) return;
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    // twiddles of the whole length, computed directly (no recurrence)
    std::vector<cplx> w(n / 2);
    const double sign = inverse ? 1.0 : -1.0;
    for (size_t k = 0; k < n / 2; ++k) {
        const double ang = sign * 2.0 * pi * static_cast<double>(k) / static_cast<double>(n);
        w[k] = cplx(std::cos(ang), std::sin(ang));
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        const size_t h = len / 2, step = n / len;
        for (size_t i = 0; i < n; i += len) {
            for (size_t k = 0; k < h; ++k) {
                const cplx u = a[i + k];
                const cplx v = a[i + k + h] * w[k * step];
                a[i + k] = u + v;
                a[i + k + h] = u - v;
            }
        }
    }
}

int AcovCmd(ClientData, Tcl_Interp* interp, int objc, Tcl_Obj* const objv[]) {
    if (objc < 3 || objc > 5) {
        Tcl_WrongNumArgs(interp, 1, objv, "values maxlag ?periodic? ?period?");
        return TCL_ERROR;
    }
    Tcl_Size n = 0;
    Tcl_Obj** elems = nullptr;
    if (Tcl_ListObjGetElements(interp, objv[1], &n, &elems) != TCL_OK) return TCL_ERROR;
    int maxlag = 0, periodic = 0;
    double period = 360.0;
    if (Tcl_GetIntFromObj(interp, objv[2], &maxlag) != TCL_OK) return TCL_ERROR;
    if (objc > 3 && Tcl_GetBooleanFromObj(interp, objv[3], &periodic) != TCL_OK) return TCL_ERROR;
    if (objc > 4 && Tcl_GetDoubleFromObj(interp, objv[4], &period) != TCL_OK) return TCL_ERROR;
    if (periodic && !(period > 0.0)) {
        Tcl_SetObjResult(interp, Tcl_NewStringObj("the period must be > 0", -1));
        return TCL_ERROR;
    }
    Tcl_Obj* out = Tcl_NewListObj(0, nullptr);
    if (n == 0 || maxlag < 0) {
        Tcl_SetObjResult(interp, out);
        return TCL_OK;
    }
    if (maxlag > n - 1) maxlag = static_cast<int>(n - 1);

    // the deviations from the mean, as a complex series (periodic: cos + i sin)
    std::vector<double> re(n), im(n, 0.0);
    const double k = periodic ? 2.0 * pi / period : 0.0;
    for (Tcl_Size i = 0; i < n; ++i) {
        double x;
        if (Tcl_GetDoubleFromObj(interp, elems[i], &x) != TCL_OK) {
            Tcl_DecrRefCount(out);
            return TCL_ERROR;
        }
        if (periodic) {
            re[i] = std::cos(k * x);
            im[i] = std::sin(k * x);
        } else {
            re[i] = x;
        }
    }
    double mr = 0.0, mi = 0.0;
    for (Tcl_Size i = 0; i < n; ++i) { mr += re[i]; mi += im[i]; }
    mr /= static_cast<double>(n);
    mi /= static_cast<double>(n);

    // padded with zeros to N >= n + maxlag (a power of 2): no sum wraps around
    size_t N = 2;
    while (N < static_cast<size_t>(n) + static_cast<size_t>(maxlag)) N <<= 1;
    std::vector<cplx> z(N, cplx(0.0, 0.0));
    for (Tcl_Size i = 0; i < n; ++i) z[i] = cplx(re[i] - mr, periodic ? im[i] - mi : 0.0);
    fft(z, false);
    // the power spectrum, back: sum over i of conj(z(i)) z(i+t); its real
    // part is the sum of the products of both parts
    for (size_t j = 0; j < N; ++j) z[j] = cplx(std::norm(z[j]), 0.0);
    fft(z, true);
    for (int t = 0; t <= maxlag; ++t) {
        const double c = z[t].real() / static_cast<double>(N) / static_cast<double>(n - t);
        Tcl_ListObjAppendElement(interp, out, Tcl_NewDoubleObj(c));
    }
    Tcl_SetObjResult(interp, out);
    return TCL_OK;
}

int DotCmd(ClientData, Tcl_Interp* interp, int objc, Tcl_Obj* const objv[]) {
    if (objc != 3) {
        Tcl_WrongNumArgs(interp, 1, objv, "a b");
        return TCL_ERROR;
    }
    Tcl_Size na = 0, nb = 0;
    Tcl_Obj **ea = nullptr, **eb = nullptr;
    if (Tcl_ListObjGetElements(interp, objv[1], &na, &ea) != TCL_OK) return TCL_ERROR;
    if (Tcl_ListObjGetElements(interp, objv[2], &nb, &eb) != TCL_OK) return TCL_ERROR;
    if (na != nb) {
        Tcl_SetObjResult(interp, Tcl_NewStringObj("the lists have different lengths", -1));
        return TCL_ERROR;
    }
    double s = 0.0;
    for (Tcl_Size i = 0; i < na; ++i) {
        double x, y;
        if (Tcl_GetDoubleFromObj(interp, ea[i], &x) != TCL_OK) return TCL_ERROR;
        if (Tcl_GetDoubleFromObj(interp, eb[i], &y) != TCL_OK) return TCL_ERROR;
        const double p = x * y;
        s = s + p;
    }
    Tcl_SetObjResult(interp, Tcl_NewDoubleObj(s));
    return TCL_OK;
}

// A list of doubles (elements "" are missing: nan in out, when allowed).
bool get_doubles(Tcl_Interp* interp, Tcl_Obj* list, std::vector<double>& out, bool allow_empty) {
    Tcl_Size n = 0;
    Tcl_Obj** e = nullptr;
    if (Tcl_ListObjGetElements(interp, list, &n, &e) != TCL_OK) return false;
    out.resize(n);
    for (Tcl_Size i = 0; i < n; ++i) {
        Tcl_Size len = 0;
        Tcl_GetStringFromObj(e[i], &len);
        if (len == 0 && allow_empty) { out[i] = no_value(); continue; }
        if (Tcl_GetDoubleFromObj(interp, e[i], &out[i]) != TCL_OK) return false;
    }
    return true;
}

bool get_transform(Tcl_Interp* interp, Tcl_Obj* const objv[], double t[8]) {
    for (int i = 0; i < 8; ++i)
        if (Tcl_GetDoubleFromObj(interp, objv[i], &t[i]) != TCL_OK) return false;
    return true;
}

inline Tcl_Obj* dbl(double v) { return Tcl_NewDoubleObj(v); }

// Plots::_line: the pixels of a series, every point when there are at most
// twice as many as pixel columns, else the first, lowest, highest and last
// value of each pixel column (x ints).
int PolylineCmd(ClientData, Tcl_Interp* interp, int objc, Tcl_Obj* const objv[]) {
    if (objc != 11) {
        Tcl_WrongNumArgs(interp, 1, objv, "xs ys x0 xmin dx w y1 ymin dy h");
        return TCL_ERROR;
    }
    std::vector<double> xs, ys;
    if (!get_doubles(interp, objv[1], xs, false) || !get_doubles(interp, objv[2], ys, true)) return TCL_ERROR;
    double t[8];
    if (!get_transform(interp, objv + 3, t)) return TCL_ERROR;
    const double x0 = t[0], xmin = t[1], dx = t[2], w = t[3], y1 = t[4], ymin = t[5], dy = t[6], h = t[7];
    const size_t n = xs.size();
    Tcl_Obj* out = Tcl_NewListObj(0, nullptr);
    long px = static_cast<long>(w);
    if (px < 10) px = 10;
    // (foreach x $xs y $ys: the shorter list padded with "")
    const size_t m = std::max(xs.size(), ys.size());
    auto yat = [&](size_t i) { return i < ys.size() ? ys[i] : no_value(); };
    auto Y = [&](double y) { return y1 - (y - ymin) / dy * h; };
    if (n <= static_cast<size_t>(2 * px)) {
        for (size_t i = 0; i < m; ++i) {
            const double y = yat(i);
            if (missing(y)) continue;
            const double x = i < xs.size() ? xs[i] : 0.0;
            Tcl_ListObjAppendElement(interp, out, dbl(x0 + (x - xmin) / dx * w));
            Tcl_ListObjAppendElement(interp, out, dbl(Y(y)));
        }
        Tcl_SetObjResult(interp, out);
        return TCL_OK;
    }
    bool have = false;
    Tcl_WideInt cur = 0;
    double first = 0, lo = 0, hi = 0, last = 0;
    auto emit = [&](Tcl_WideInt X, double y) {
        Tcl_ListObjAppendElement(interp, out, Tcl_NewWideIntObj(X));
        Tcl_ListObjAppendElement(interp, out, dbl(Y(y)));
    };
    for (size_t i = 0; i < m; ++i) {
        const double y = yat(i);
        if (missing(y)) continue;
        const double x = i < xs.size() ? xs[i] : 0.0;
        const Tcl_WideInt X = static_cast<Tcl_WideInt>(x0 + (x - xmin) / dx * w);
        if (!have || X != cur) {
            if (have) {
                emit(cur, first);
                if (lo != first) emit(cur, lo);
                if (hi != first && hi != lo) emit(cur, hi);
                if (last != hi && last != lo) emit(cur, last);
            }
            have = true;
            cur = X; first = y; lo = y; hi = y;
        } else {
            if (y < lo) lo = y;
            if (y > hi) hi = y;
        }
        last = y;
    }
    if (have) { emit(cur, first); emit(cur, last); }
    Tcl_SetObjResult(interp, out);
    return TCL_OK;
}

// Plot::wrapped_runs: the runs of a periodic series between its jumps of
// more than half a period (and its missing values), in pixels.
int WrappedRunsCmd(ClientData, Tcl_Interp* interp, int objc, Tcl_Obj* const objv[]) {
    if (objc != 12) {
        Tcl_WrongNumArgs(interp, 1, objv, "xs ys period x0 xmin dx w y1 ymin dy h");
        return TCL_ERROR;
    }
    std::vector<double> xs, ys;
    if (!get_doubles(interp, objv[1], xs, false) || !get_doubles(interp, objv[2], ys, true)) return TCL_ERROR;
    double period, t[8];
    if (Tcl_GetDoubleFromObj(interp, objv[3], &period) != TCL_OK || !get_transform(interp, objv + 4, t)) return TCL_ERROR;
    const double x0 = t[0], xmin = t[1], dx = t[2], w = t[3], y1 = t[4], ymin = t[5], dy = t[6], h = t[7];
    const double half = period / 2.0;
    Tcl_Obj* runs = Tcl_NewListObj(0, nullptr);
    // (the run being built holds a reference of ours, dropped when it ends)
    Tcl_Obj* cur = Tcl_NewListObj(0, nullptr);
    Tcl_IncrRefCount(cur);
    Tcl_Size curlen = 0;
    bool have_prev = false;
    double prev = 0;
    const size_t m = std::max(xs.size(), ys.size());
    for (size_t i = 0; i < m; ++i) {
        const double y = i < ys.size() ? ys[i] : no_value();
        if (missing(y)) {
            if (curlen >= 4) Tcl_ListObjAppendElement(interp, runs, cur);
            Tcl_DecrRefCount(cur);
            cur = Tcl_NewListObj(0, nullptr); Tcl_IncrRefCount(cur); curlen = 0;
            have_prev = false;
            continue;
        }
        if (have_prev && std::fabs(y - prev) > half) {
            if (curlen >= 4) Tcl_ListObjAppendElement(interp, runs, cur);
            Tcl_DecrRefCount(cur);
            cur = Tcl_NewListObj(0, nullptr); Tcl_IncrRefCount(cur); curlen = 0;
        }
        const double x = i < xs.size() ? xs[i] : 0.0;
        Tcl_ListObjAppendElement(interp, cur, dbl(x0 + (x - xmin) / dx * w));
        Tcl_ListObjAppendElement(interp, cur, dbl(y1 - (y - ymin) / dy * h));
        curlen += 2;
        prev = y;
        have_prev = true;
    }
    if (curlen >= 4) Tcl_ListObjAppendElement(interp, runs, cur);
    Tcl_DecrRefCount(cur);
    Tcl_SetObjResult(interp, runs);
    return TCL_OK;
}

// Stats::running_mean: the mean over w values centred on each value (of
// those present), "" where a value is missing.
int RunningMeanCmd(ClientData, Tcl_Interp* interp, int objc, Tcl_Obj* const objv[]) {
    if (objc != 3) {
        Tcl_WrongNumArgs(interp, 1, objv, "ys w");
        return TCL_ERROR;
    }
    int w = 0;
    if (Tcl_GetIntFromObj(interp, objv[2], &w) != TCL_OK) return TCL_ERROR;
    Tcl_Size n = 0;
    Tcl_Obj** e = nullptr;
    if (Tcl_ListObjGetElements(interp, objv[1], &n, &e) != TCL_OK) return TCL_ERROR;
    if (w < 2 || n < 3) { Tcl_SetObjResult(interp, objv[1]); return TCL_OK; }
    std::vector<double> ys;
    if (!get_doubles(interp, objv[1], ys, true)) return TCL_ERROR;
    // (Tcl's integer division of w by 2, w >= 2)
    const Tcl_Size hw = w / 2;
    std::vector<double> pre(n + 1), cnt(n + 1);
    double sum = 0.0;
    long k = 0;
    pre[0] = 0.0; cnt[0] = 0.0;
    for (Tcl_Size i = 0; i < n; ++i) {
        if (!missing(ys[i])) { sum = sum + ys[i]; ++k; }
        pre[i + 1] = sum; cnt[i + 1] = static_cast<double>(k);
    }
    Tcl_Obj* out = Tcl_NewListObj(0, nullptr);
    for (Tcl_Size i = 0; i < n; ++i) {
        if (missing(ys[i])) { Tcl_ListObjAppendElement(interp, out, Tcl_NewObj()); continue; }
        const Tcl_Size a = i - hw < 0 ? 0 : i - hw;
        const Tcl_Size b = i + hw > n - 1 ? n - 1 : i + hw;
        const double s = pre[b + 1] - pre[a];
        const double c = cnt[b + 1] - cnt[a];
        Tcl_ListObjAppendElement(interp, out, dbl(s / c));
    }
    Tcl_SetObjResult(interp, out);
    return TCL_OK;
}

// A plain decimal number: [+-] digits [. digits] [(e|E) [+-] digits], no
// integer part with a leading zero unless it has a point or an exponent
// (Tcl reads those as octal), finite, below 1e300 in magnitude.
bool plain_number(const char* p, Tcl_Size len) {
    Tcl_Size i = 0;
    if (i < len && (p[i] == '+' || p[i] == '-')) ++i;
    const Tcl_Size ds = i;
    while (i < len && p[i] >= '0' && p[i] <= '9') ++i;
    const Tcl_Size nint = i - ds;
    bool point = false, expo = false;
    Tcl_Size nfrac = 0;
    if (i < len && p[i] == '.') {
        point = true; ++i;
        const Tcl_Size fs = i;
        while (i < len && p[i] >= '0' && p[i] <= '9') ++i;
        nfrac = i - fs;
    }
    if (nint + nfrac == 0) return false;
    if (i < len && (p[i] == 'e' || p[i] == 'E')) {
        expo = true; ++i;
        if (i < len && (p[i] == '+' || p[i] == '-')) ++i;
        const Tcl_Size es = i;
        while (i < len && p[i] >= '0' && p[i] <= '9') ++i;
        if (i == es) return false;
    }
    if (i != len) return false;
    if (!point && !expo && nint > 1 && p[ds] == '0') return false;
    const std::string str(p, static_cast<size_t>(len));
    const double v = std::strtod(str.c_str(), nullptr);
    return finite_value(v) && std::fabs(v) < 1e300;
}

int PlainCmd(ClientData, Tcl_Interp* interp, int objc, Tcl_Obj* const objv[]) {
    if (objc < 2 || objc > 3) {
        Tcl_WrongNumArgs(interp, 1, objv, "values ?allowempty?");
        return TCL_ERROR;
    }
    int allow = 0;
    if (objc == 3 && Tcl_GetBooleanFromObj(interp, objv[2], &allow) != TCL_OK) return TCL_ERROR;
    Tcl_Size n = 0;
    Tcl_Obj** e = nullptr;
    if (Tcl_ListObjGetElements(nullptr, objv[1], &n, &e) != TCL_OK) {
        Tcl_SetObjResult(interp, Tcl_NewIntObj(0));
        return TCL_OK;
    }
    int ok = 1;
    for (Tcl_Size i = 0; i < n && ok; ++i) {
        Tcl_Size len = 0;
        const char* p = Tcl_GetStringFromObj(e[i], &len);
        if (len == 0) { if (!allow) ok = 0; continue; }
        if (!plain_number(p, len)) ok = 0;
    }
    Tcl_SetObjResult(interp, Tcl_NewIntObj(ok));
    return TCL_OK;
}

}  // namespace

extern "C" DLLEXPORT int Cvdash_native_Init(Tcl_Interp* interp) {
    if (Tcl_InitStubs(interp, "8.6", 0) == nullptr) return TCL_ERROR;
    if (Tcl_CreateObjCommand(interp, "::cvdash_native::acov", AcovCmd, nullptr, nullptr) == nullptr) return TCL_ERROR;
    if (Tcl_CreateObjCommand(interp, "::cvdash_native::dot", DotCmd, nullptr, nullptr) == nullptr) return TCL_ERROR;
    if (Tcl_CreateObjCommand(interp, "::cvdash_native::polyline", PolylineCmd, nullptr, nullptr) == nullptr) return TCL_ERROR;
    if (Tcl_CreateObjCommand(interp, "::cvdash_native::wrapped_runs", WrappedRunsCmd, nullptr, nullptr) == nullptr) return TCL_ERROR;
    if (Tcl_CreateObjCommand(interp, "::cvdash_native::running_mean", RunningMeanCmd, nullptr, nullptr) == nullptr) return TCL_ERROR;
    if (Tcl_CreateObjCommand(interp, "::cvdash_native::plain", PlainCmd, nullptr, nullptr) == nullptr) return TCL_ERROR;
    return Tcl_PkgProvide(interp, "cvdash_native", CVDASH_NATIVE_VERSION);
}
