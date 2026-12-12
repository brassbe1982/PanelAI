// ---------------------------------------------------------------------------
// Model B compiled code: forward-mode dual numbers.
//
// Every kernel, margin and period function is a template on its scalar type
// T. With T = double it computes the value only; with T = Dual<N> it carries
// the first derivatives with respect to N local seeds of one period
// contribution (indices, ancillary parameters, copula parameters, nu), so
// that the analytic gradient of the likelihood is obtained by forward
// accumulation through every formula, branch and quadrature sum.
//
// Tangents are multiplied by "safe" products: a zero tangent times an
// infinite partial derivative is zero (boundary values such as log 0 carry
// zero tangents).
// ---------------------------------------------------------------------------
#ifndef PANELAI_DUAL_H
#define PANELAI_DUAL_H

#include <Rcpp.h>
#include <cmath>
#include <limits>
#include "mathfn.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace mcop {

static const double INF = std::numeric_limits<double>::infinity();
static const double NaN = std::numeric_limits<double>::quiet_NaN();
static const double LN_SQRT_2PI = 0.918938533204672741780329736406;
static const double LOG_HALF = -0.69314718055994529;
static const double LOG2 = 0.69314718055994529;

inline double sm(double f, double t) { return t == 0.0 ? 0.0 : f * t; }

// Internal errors of the kernel. Outside a parallel region they stop with an
// R error; inside one (no R API allowed) the message is recorded, the kernel
// returns NaN, and the caller stops after the region (src/loglik.cpp).
inline const char*& kernel_error_msg() {
  static const char* msg = 0;
  return msg;
}
inline bool in_parallel();
inline void kernel_error(const char* msg) {
  if (!in_parallel()) Rcpp::stop(msg);
#ifdef _OPENMP
#pragma omp critical(mcop_kernel_error)
#endif
  kernel_error_msg() = msg;
}

template <int N>
struct Dual {
  double v;
  double d[N];
  Dual() : v(0.0) { for (int i = 0; i < N; ++i) d[i] = 0.0; }
  Dual(double x) : v(x) { for (int i = 0; i < N; ++i) d[i] = 0.0; }
};

inline bool in_parallel() {
#ifdef _OPENMP
  return omp_in_parallel() != 0;
#else
  return false;
#endif
}

// ---- value access and construction -----------------------------------------

inline double val(double x) { return x; }
template <int N> inline double val(const Dual<N>& x) { return x.v; }

template <class T> inline T cst(double x) { return T(x); }

template <class T> struct Traits { static const int n = 0; };
template <int N> struct Traits<Dual<N> > { static const int n = N; };

// seed: value x with unit tangent in direction i
template <class T> inline T seed(double x, int i) {
  T r(x);
  if (i >= 0) r.d[i] = 1.0;
  return r;
}
template <> inline double seed<double>(double x, int) { return x; }

inline bool has_tangent(double) { return false; }
template <int N> inline bool has_tangent(const Dual<N>& x) {
  for (int i = 0; i < N; ++i) if (x.d[i] != 0.0) return true;
  return false;
}

// chain rule for a scalar function: value f, derivative fp
inline double chain(double, double f, double) { return f; }
template <int N> inline Dual<N> chain(const Dual<N>& a, double f, double fp) {
  Dual<N> r(f);
  for (int i = 0; i < N; ++i) r.d[i] = sm(fp, a.d[i]);
  return r;
}

// ---- arithmetic -------------------------------------------------------------

template <int N> inline Dual<N> operator+(const Dual<N>& a, const Dual<N>& b) {
  Dual<N> r(a.v + b.v);
  for (int i = 0; i < N; ++i) r.d[i] = a.d[i] + b.d[i];
  return r;
}
template <int N> inline Dual<N> operator+(const Dual<N>& a, double b) {
  Dual<N> r(a); r.v += b; return r;
}
template <int N> inline Dual<N> operator+(double a, const Dual<N>& b) { return b + a; }
template <int N> inline Dual<N> operator-(const Dual<N>& a, const Dual<N>& b) {
  Dual<N> r(a.v - b.v);
  for (int i = 0; i < N; ++i) r.d[i] = a.d[i] - b.d[i];
  return r;
}
template <int N> inline Dual<N> operator-(const Dual<N>& a, double b) {
  Dual<N> r(a); r.v -= b; return r;
}
template <int N> inline Dual<N> operator-(double a, const Dual<N>& b) {
  Dual<N> r(a - b.v);
  for (int i = 0; i < N; ++i) r.d[i] = -b.d[i];
  return r;
}
template <int N> inline Dual<N> operator-(const Dual<N>& a) {
  Dual<N> r(-a.v);
  for (int i = 0; i < N; ++i) r.d[i] = -a.d[i];
  return r;
}
template <int N> inline Dual<N> operator*(const Dual<N>& a, const Dual<N>& b) {
  Dual<N> r(a.v * b.v);
  for (int i = 0; i < N; ++i) r.d[i] = sm(b.v, a.d[i]) + sm(a.v, b.d[i]);
  return r;
}
template <int N> inline Dual<N> operator*(const Dual<N>& a, double b) {
  Dual<N> r(a.v * b);
  for (int i = 0; i < N; ++i) r.d[i] = sm(b, a.d[i]);
  return r;
}
template <int N> inline Dual<N> operator*(double a, const Dual<N>& b) { return b * a; }
template <int N> inline Dual<N> operator/(const Dual<N>& a, const Dual<N>& b) {
  double q = a.v / b.v;
  Dual<N> r(q);
  double ib = 1.0 / b.v, qb = q / b.v;
  for (int i = 0; i < N; ++i) r.d[i] = sm(ib, a.d[i]) - sm(qb, b.d[i]);
  return r;
}
template <int N> inline Dual<N> operator/(const Dual<N>& a, double b) {
  Dual<N> r(a.v / b);
  double ib = 1.0 / b;
  for (int i = 0; i < N; ++i) r.d[i] = sm(ib, a.d[i]);
  return r;
}
template <int N> inline Dual<N> operator/(double a, const Dual<N>& b) {
  double q = a / b.v;
  Dual<N> r(q);
  double qb = q / b.v;
  for (int i = 0; i < N; ++i) r.d[i] = -sm(qb, b.d[i]);
  return r;
}
template <int N> inline Dual<N>& operator+=(Dual<N>& a, const Dual<N>& b) { a = a + b; return a; }
template <int N> inline Dual<N>& operator-=(Dual<N>& a, const Dual<N>& b) { a = a - b; return a; }
template <int N> inline Dual<N>& operator*=(Dual<N>& a, double b) { a = a * b; return a; }

// ---- elementary functions ----------------------------------------------------

inline double Exp(double x) { return fm::fexp(x); }
inline double Log(double x) { return fm::flog(x); }
inline double Log1p(double x) { return fm::flog1p(x); }
inline double Expm1(double x) { return fm::fexpm1(x); }
inline double Sqrt(double x) { return std::sqrt(x); }
inline double Abs(double x) { return std::fabs(x); }
inline double Sq(double x) { return x * x; }

// exp of the C library (boundary values that must reproduce R exactly)
inline double ExpStd(double x) { return std::exp(x); }
template <int N> inline Dual<N> ExpStd(const Dual<N>& a) {
  double e = std::exp(a.v); return chain(a, e, e);
}
template <int N> inline Dual<N> Exp(const Dual<N>& a) {
  double e = fm::fexp(a.v); return chain(a, e, e);
}
template <int N> inline Dual<N> Log(const Dual<N>& a) {
  return chain(a, fm::flog(a.v), 1.0 / a.v);
}
template <int N> inline Dual<N> Log1p(const Dual<N>& a) {
  return chain(a, fm::flog1p(a.v), 1.0 / (1.0 + a.v));
}
template <int N> inline Dual<N> Expm1(const Dual<N>& a) {
  return chain(a, fm::fexpm1(a.v), fm::fexp(a.v));
}
template <int N> inline Dual<N> Sqrt(const Dual<N>& a) {
  double s = std::sqrt(a.v); return chain(a, s, 0.5 / s);
}
template <int N> inline Dual<N> Abs(const Dual<N>& a) { return a.v < 0 ? -a : a; }
template <int N> inline Dual<N> Sq(const Dual<N>& a) { return a * a; }

// lgamma, with digamma as derivative (positive arguments; mathfn.h)
inline double Lgamma(double x) { return fm::lgamma_pos(x); }
template <int N> inline Dual<N> Lgamma(const Dual<N>& a) {
  return chain(a, fm::lgamma_pos(a.v), fm::digamma_pos(a.v));
}

// lgamma((nu + 2) / 2) + lgamma(nu / 2) - 2 lgamma((nu + 1) / 2), the
// constant of the t copula density, as a difference of two log gamma ratios
// (no cancellation for large nu); derivative by digamma
inline double tlgc(double nu) {
  double a = 0.5 * nu;
  return fm::lgamma_half_diff(a + 0.5) - fm::lgamma_half_diff(a);
}
template <int N> inline Dual<N> tlgc(const Dual<N>& nu) {
  double a = 0.5 * nu.v;
  double d = 0.5 * (fm::digamma_pos(a + 1) - 2 * fm::digamma_pos(a + 0.5) + fm::digamma_pos(a));
  return chain(nu, tlgc(nu.v), d);
}

// max/min with a constant: the constant carries no tangent
template <class T> inline T MaxC(const T& x, double c) { return val(x) < c ? T(c) : x; }
template <class T> inline T MinC(const T& x, double c) { return val(x) > c ? T(c) : x; }

// ---- helpers of the copula kernel ---------------------------------------------

template <class T> inline T softplus(const T& x) {
  return val(x) > 30 ? x : Log1p(Exp(x));
}
template <class T> inline T logexpm1(const T& t) {
  return val(t) <= 30 ? Log(Expm1(t)) : t + Log1p(-Exp(-t));
}
template <class T> inline T log1mexp(const T& a) {
  return val(a) > -LOG2 ? Log(-Expm1(a)) : Log1p(-Exp(a));
}


// ---- normal distribution ------------------------------------------------------

inline double dnorm_log(double x) { return -0.5 * x * x - LN_SQRT_2PI; }
template <int N> inline Dual<N> dnorm_log(const Dual<N>& a) {
  return chain(a, dnorm_log(a.v), -a.v);
}

// log Phi(x) (lower = true) or log(1 - Phi(x)) (lower = false)
inline double Pnorm(double x, bool lower) { return fm::pnorm_log(lower ? x : -x); }
template <int N> inline Dual<N> Pnorm(const Dual<N>& a, bool lower) {
  double p = fm::pnorm_log(lower ? a.v : -a.v);
  double r = fm::fexp(dnorm_log(a.v) - p);
  return chain(a, p, lower ? r : -r);
}

// qnorm of a log probability (lower tail)
inline double Qnorm(double lp) { return fm::qnorm_log(lp); }
template <int N> inline Dual<N> Qnorm(const Dual<N>& a) {
  double z = fm::qnorm_log(a.v);
  return chain(a, z, fm::fexp(a.v - dnorm_log(z)));
}

// ---- Student t distribution ---------------------------------------------------
// d/d(df) log F_t(t; df) for t <= 0, by the series of the incomplete beta
// function I_w(a, 1/2), w = df / (df + t^2), a = df / 2 (F = I / 2):
//   w <= 1/2: I = w^a / B(a, 1/2) sum_n c_n w^n / (a + n), c_n = (1/2)_n / n!
//   w >  1/2: 1 - I = (1 - w)^(1/2) / B(1/2, a) sum_n d_n (1 - w)^n / (1/2 + n),
//             d_n = (1 - a)_n / n!
// differentiated term by term in a. The derivatives in nu are analytic here
// (no numerical differencing in production code; checked against numDeriv
// in tests/testthat/test-modelB-cpp.R).
// log B(a, 1/2) and its derivative in a (a = df / 2) come from fm::tconst(),
// a per-thread cache of the few df values of one likelihood call (mathfn.h).
// logF_t = log F_t(t; df), t <= 0
inline double dlogpt_ddf_neg(double t, double df, double logF_t) {
  if (t == 0.0) return 0.0;
  double a = 0.5 * df, t2 = t * t;
  double w = df / (df + t2), wc = t2 / (df + t2);
  double logI = LOG2 + logF_t;
  const fm::TConst& bh = fm::tconst(df);
  double lbeta = bh.lbeta;
  double dlb = bh.dlb;  // d/da log B(a, 1/2)
  double dlogI_da;
  if (w <= 0.5) {
    double cn = 1.0, wn = 1.0, S = 0.0, Sa = 0.0;
    for (int n = 0; n < 2000; ++n) {
      double tS = cn * wn / (a + n);
      S += tS;
      Sa -= tS / (a + n);
      if (n > 2 && std::fabs(tS) < 1e-17 * std::fabs(S)) break;
      cn *= (n + 0.5) / (n + 1.0);
      wn *= w;
    }
    dlogI_da = fm::flog(w) - dlb + Sa / S;
  } else {
    double dn = 1.0, ddn = 0.0, wn = 1.0, Tv = 0.0, Ta = 0.0;
    for (int n = 0; n < 2000; ++n) {
      Tv += dn * wn / (0.5 + n);
      Ta += ddn * wn / (0.5 + n);
      if (n > 2 && std::fabs(dn * wn) < 1e-18 && std::fabs(ddn * wn) < 1e-18) break;
      double f = (n + 1.0 - a) / (n + 1.0);
      ddn = ddn * f - dn / (n + 1.0);
      dn *= f;
      wn *= wc;
    }
    double pre = fm::fexp(0.5 * fm::flog(wc) - lbeta);
    double J = pre * Tv;
    double dI_da = J * dlb - pre * Ta;
    dlogI_da = dI_da / fm::fexp(logI);
  }
  // d log I / dw * dw/ddf, dw/ddf = t^2 / (df + t^2)^2
  double dlogI_dw = fm::fexp((a - 1.0) * fm::flog(w) - 0.5 * fm::flog(wc) - lbeta - logI);
  return 0.5 * dlogI_da + dlogI_dw * t2 / ((df + t2) * (df + t2));
}

// d/d(df) log F_t(y; df), any y, with logF_y = log F_t(y; df)
inline double dlogpt_ddf(double y, double df, double logF_y) {
  if (y <= 0.0) return dlogpt_ddf_neg(y, df, logF_y);
  double lFm = log1mexp(logF_y);  // log F_t(-y; df)
  return -dlogpt_ddf_neg(-y, df, lFm) * fm::fexp(lFm - logF_y);
}

inline double dt_log(double x, double df) { return fm::dt_log(x, df); }

// log F_t(x; df) (lower) or log(1 - F_t(x; df)) (upper)
inline double Pt(double x, double df, bool lower) { return fm::pt_log(x, df, lower); }
template <int N> inline Dual<N> Pt(const Dual<N>& x, const Dual<N>& df, bool lower) {
  double p = fm::pt_log(x.v, df.v, lower);
  double r = fm::fexp(dt_log(x.v, df.v) - p);
  double gx = lower ? r : -r;
  double y = lower ? x.v : -x.v;
  bool need = false;
  for (int i = 0; i < N; ++i) if (df.d[i] != 0.0) { need = true; break; }
  double gdf = need ? dlogpt_ddf(y, df.v, p) : 0.0;
  Dual<N> out(p);
  for (int i = 0; i < N; ++i) out.d[i] = sm(gx, x.d[i]) + sm(gdf, df.d[i]);
  return out;
}

// t score from a log probability: lower = true, x = qt(lp, df, log.p = TRUE);
// lower = false, x = -qt(lp, df, log.p = TRUE) (lp = log(1 - F(x))).
inline double Qt(double lp, double df, bool lower) {
  double q = fm::qt_log(lp, df, true);
  return lower ? q : -q;
}
template <int N> inline Dual<N> Qt(const Dual<N>& lp, const Dual<N>& df, bool lower) {
  double q = fm::qt_log(lp.v, df.v, true);       // q <= 0 in use
  double x = lower ? q : -q;
  double ef = fm::fexp(lp.v - dt_log(q, df.v));  // F(q) / f(q)
  bool need = false;
  for (int i = 0; i < N; ++i) if (df.d[i] != 0.0) { need = true; break; }
  // F(q; df) = exp(lp): f dq + dF/ddf ddf = exp(lp) dlp
  double gdf = need ? -dlogpt_ddf(q, df.v, lp.v) * ef : 0.0;
  double glp = ef;
  if (!lower) { gdf = -gdf; glp = -glp; }
  Dual<N> out(x);
  for (int i = 0; i < N; ++i) out.d[i] = sm(glp, lp.d[i]) + sm(gdf, df.d[i]);
  return out;
}

}  // namespace mcop

#endif
