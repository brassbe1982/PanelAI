// ---------------------------------------------------------------------------
// Model B compiled code: bivariate copula kernel. A line-by-line port of
// R/mcop_kernel.R and the two-tailed uniforms of R/mcop_utils.R, templated
// on the scalar type (dual.h), so that the first derivatives come out of
// forward accumulation.
// ---------------------------------------------------------------------------
#ifndef PANELAI_COP_KERNEL_H
#define PANELAI_COP_KERNEL_H

#include "dual.h"
#include <algorithm>
#include <vector>

namespace mcop {

static const double L1M700 = -9.8596765437597708e-305;  // log1mexp(-700)

// ---- Gauss-Legendre rules (.mcop_gauss_legendre(), printed to 17 digits) ----
static const double GL6_X[6] = {-0.93246951420315205, -0.66120938646626448, -0.23861918608319696, 0.23861918608319696, 0.66120938646626448, 0.93246951420315205};
static const double GL6_W[6] = {0.17132449237917025, 0.36076157304813866, 0.46791393457269093, 0.46791393457269093, 0.36076157304813866, 0.17132449237917025};
static const double GL12_X[12] = {-0.98156063424671924, -0.90411725637047491, -0.76990267419430469, -0.58731795428661748, -0.36783149899818018, -0.12523340851146894, 0.12523340851146894, 0.36783149899818018, 0.58731795428661748, 0.76990267419430469, 0.90411725637047491, 0.98156063424671924};
static const double GL12_W[12] = {0.047175336386511849, 0.10693932599531857, 0.16007832854334614, 0.20316742672306595, 0.23349253653835478, 0.24914704581340266, 0.24914704581340266, 0.23349253653835478, 0.20316742672306595, 0.16007832854334614, 0.10693932599531857, 0.047175336386511849};
static const double GL16_X[16] = {-0.98940093499164994, -0.9445750230732326, -0.86563120238783176, -0.75540440835500311, -0.61787624440264377, -0.45801677765722737, -0.28160355077925892, -0.095012509837637441, 0.095012509837637441, 0.28160355077925892, 0.45801677765722737, 0.61787624440264377, 0.75540440835500311, 0.86563120238783176, 0.9445750230732326, 0.98940093499164994};
static const double GL16_W[16] = {0.027152459411754051, 0.062253523938647887, 0.095158511682492786, 0.12462897125553375, 0.14959598881657674, 0.16915651939500254, 0.18260341504492356, 0.18945061045506836, 0.18945061045506836, 0.18260341504492356, 0.16915651939500254, 0.14959598881657674, 0.12462897125553375, 0.095158511682492786, 0.062253523938647887, 0.027152459411754051};
static const double GL20_X[20] = {-0.99312859918509488, -0.96397192727791381, -0.91223442825132595, -0.83911697182221889, -0.7463319064601508, -0.63605368072651502, -0.51086700195082713, -0.37370608871541955, -0.2277858511416451, -0.076526521133497311, 0.076526521133497311, 0.2277858511416451, 0.37370608871541955, 0.51086700195082713, 0.63605368072651502, 0.7463319064601508, 0.83911697182221889, 0.91223442825132595, 0.96397192727791381, 0.99312859918509488};
static const double GL20_W[20] = {0.017614007139152236, 0.040601429800386918, 0.062672048334109054, 0.083276741576704699, 0.10193011981724044, 0.1181945319615185, 0.13168863844917658, 0.14209610931838212, 0.14917298647260371, 0.1527533871307257, 0.1527533871307257, 0.14917298647260371, 0.14209610931838212, 0.13168863844917658, 0.1181945319615185, 0.10193011981724044, 0.083276741576704699, 0.062672048334109054, 0.040601429800386918, 0.017614007139152236};

// ---- two-tailed uniforms (.mcop_ua) ----------------------------------------------

template <class T>
struct UA {
  T lu, ls, z, tsc;
  double tdf;
  int flag;   // 0 interior, 1 "zero", 2 "one"
  bool hz, ht;  // normal score / t score present
};

template <class T>
inline UA<T> mk_ua(const T& lu0, const T& ls0, int flag = 0) {
  UA<T> a;
  a.flag = flag; a.hz = false; a.ht = false; a.tdf = NaN;
  a.z = T(0.0); a.tsc = T(0.0);
  if (flag == 1) { a.lu = T(-INF); a.ls = T(0.0); return a; }
  if (flag == 2) { a.lu = T(0.0); a.ls = T(-INF); return a; }
  a.lu = lu0; a.ls = ls0;
  if (val(a.lu) < -700) { a.lu = T(-700.0); a.ls = T(L1M700); }
  if (val(a.ls) < -700) { a.ls = T(-700.0); a.lu = T(L1M700); }
  return a;
}

template <class T>
inline void set_z(UA<T>& a, const T& z) {
  a.hz = true;
  if (a.flag == 1) a.z = T(-INF);
  else if (a.flag == 2) a.z = T(INF);
  else a.z = MinC(MaxC(z, -37.5), 37.5);
}

template <class T>
inline void set_tsc(UA<T>& a, const T& t, double tdf) {
  a.ht = true; a.tdf = tdf;
  if (a.flag == 1) a.tsc = T(-INF);
  else if (a.flag == 2) a.tsc = T(INF);
  else a.tsc = t;
}

// log Phi(m) and log(1 - Phi(m)): the smaller tail by pnorm, the other by
// log1mexp (both keep full relative accuracy; one pnorm call instead of two).
// The R reference calls pnorm(m) and pnorm(-m) (pt for
// the t copula); the results agree to rounding (1e-16 relative), and the
// pivot nodes, Gaussian and t h-functions need half the calls.
template <class T>
inline void pnorm2(const T& m, T& lo, T& hi) {
  if (val(m) <= 0) { lo = Pnorm(m, true); hi = log1mexp(lo); }
  else { hi = Pnorm(-m, true); lo = log1mexp(hi); }
}

// from a normal score (.mcop_ua_z)
template <class T>
inline UA<T> ua_z(const T& z) {
  T l, h;
  pnorm2(z, l, h);
  UA<T> a = mk_ua(l, h);
  set_z(a, z);
  return a;
}

// reflection u -> 1 - u
template <class T>
inline UA<T> flip(const UA<T>& a) {
  UA<T> b = a;
  b.lu = a.ls; b.ls = a.lu;
  b.z = -a.z; b.tsc = -a.tsc;
  b.flag = a.flag == 1 ? 2 : (a.flag == 2 ? 1 : 0);
  return b;
}

// normal score (.mcop_zs)
template <class T>
inline T zs(const UA<T>& a) {
  if (a.hz) return a.z;
  if (a.flag == 1) return T(-INF);
  if (a.flag == 2) return T(INF);
  T z = val(a.lu) < val(a.ls) ? Qnorm(a.lu) : -Qnorm(a.ls);
  return MinC(MaxC(z, -37.5), 37.5);
}

// Student-t score with nu degrees of freedom (.mcop_tsc)
template <class T>
inline T tscore(const UA<T>& a, const T& nu) {
  if (a.ht && a.tdf == val(nu)) return a.tsc;
  if (a.flag == 1) return T(-INF);
  if (a.flag == 2) return T(INF);
  return val(a.lu) < val(a.ls) ? Qt(a.lu, nu, true) : Qt(a.ls, nu, false);
}

template <class T>
inline UA<T> ua_value(const UA<T>& a) { return a; }

// value part of a dual uniform
template <int N>
inline UA<double> ua_value(const UA<Dual<N> >& a) {
  UA<double> b;
  b.lu = a.lu.v; b.ls = a.ls.v; b.z = a.z.v; b.tsc = a.tsc.v;
  b.tdf = a.tdf; b.flag = a.flag; b.hz = a.hz; b.ht = a.ht;
  return b;
}

// a constant uniform (no tangents) as a uniform of scalar type T
template <class T>
inline UA<T> ua_const(const UA<double>& a) {
  UA<T> b;
  b.lu = T(a.lu); b.ls = T(a.ls); b.z = T(a.z); b.tsc = T(a.tsc);
  b.tdf = a.tdf; b.flag = a.flag; b.hz = a.hz; b.ht = a.ht;
  return b;
}

// ---- pair copulas -------------------------------------------------------------------

enum { F_INDEP = 0, F_GAUSS = 1, F_T = 2, F_CLAYTON = 3, F_GUMBEL = 4, F_FRANK = 5 };

template <class T>
struct Cop {
  int fam, rot;
  T par, nu;
};

template <class T>
inline Cop<T> cop_t(const Cop<T>& c) {  // copula of (U2, U1)
  Cop<T> r = c;
  if (c.rot == 90) r.rot = 270;
  else if (c.rot == 270) r.rot = 90;
  return r;
}

template <class T>
inline Cop<double> cop_value(const Cop<T>& c) {
  Cop<double> r;
  r.fam = c.fam; r.rot = c.rot; r.par = val(c.par); r.nu = val(c.nu);
  return r;
}

// ---- Clayton (first-order expansion below 1e-10) ---------------------------------
static const double CLA_SMALL = 1e-10;

template <class T>
inline T cla_logA(const T& lu1, const T& lu2, const T& th) {
  T e1 = -th * lu1, e2 = -th * lu2;
  if (std::max(val(e1), val(e2)) < 1) return Log1p(Expm1(e1) + Expm1(e2));
  const T& m = val(e1) >= val(e2) ? e1 : e2;
  return m + Log(Exp(e1 - m) + Exp(e2 - m) - Exp(-m));
}

template <class T>
inline T cla_C(const UA<T>& a1, const UA<T>& a2, const T& th) {
  if (val(th) < CLA_SMALL) return Exp(a1.lu + a2.lu) * (1.0 + th * a1.lu * a2.lu);
  return Exp(-cla_logA(a1.lu, a2.lu, th) / th);
}

template <class T>
inline UA<T> cla_h12(const UA<T>& a1, const UA<T>& a2, const T& th) {
  T lh;
  if (val(th) < CLA_SMALL) lh = a1.lu + Log1p(th * a1.lu * (1.0 + a2.lu));
  else lh = -(1.0 + 1.0 / th) * softplus(th * a2.lu + logexpm1(-th * a1.lu));
  return mk_ua(lh, log1mexp(lh));
}

template <class T>
inline T cla_logc(const UA<T>& a1, const UA<T>& a2, const T& th) {
  if (val(th) < CLA_SMALL) return Log1p(th * (1.0 + a1.lu) * (1.0 + a2.lu));
  return Log1p(th) - (th + 1.0) * (a1.lu + a2.lu) -
    (2.0 + 1.0 / th) * cla_logA(a1.lu, a2.lu, th);
}

// ---- Gumbel (floor at theta = 1) -------------------------------------------------
template <class T>
struct GumParts { T th, x, y, lx, ly, L, logA, S; };

template <class T>
inline GumParts<T> gum_parts(const UA<T>& a1, const UA<T>& a2, const T& th0) {
  GumParts<T> p;
  p.th = MaxC(th0, 1.0);
  p.x = -a1.lu; p.y = -a2.lu;
  p.lx = Log(p.x); p.ly = Log(p.y);
  T lr = p.th * (p.lx - p.ly);
  p.L = softplus(lr);
  p.logA = p.th * p.ly + p.L;
  p.S = Exp(p.logA / p.th);
  return p;
}

template <class T>
inline T gum_C(const UA<T>& a1, const UA<T>& a2, const T& th) {
  return Exp(-gum_parts(a1, a2, th).S);
}

template <class T>
inline UA<T> gum_h12(const UA<T>& a1, const UA<T>& a2, const T& th) {
  GumParts<T> p = gum_parts(a1, a2, th);
  T lh = -p.y * Expm1(p.L / p.th) + (1.0 / p.th - 1.0) * p.L;
  return mk_ua(lh, log1mexp(lh));
}

template <class T>
inline T gum_logc(const UA<T>& a1, const UA<T>& a2, const T& th) {
  GumParts<T> p = gum_parts(a1, a2, th);
  return -p.S + p.x + p.y + (p.th - 1.0) * (p.lx + p.ly) + (1.0 / p.th - 2.0) * p.logA +
    Log(p.S + p.th - 1.0);
}

// ---- Frank (cancellation-free form; log h from the complementary tail) -----------
static const double FRA_SMALL = 1e-8;

template <class T>
struct FraParts { T u1, u2, sv1, sv2, p, q, g, E1, E2, t1, M; };

template <class T>
inline FraParts<T> fra_parts(const UA<T>& a1, const UA<T>& a2, const T& th) {
  FraParts<T> f;
  f.u1 = Exp(a1.lu); f.u2 = Exp(a2.lu);
  f.sv1 = Exp(a1.ls); f.sv2 = Exp(a2.ls);
  f.p = -Expm1(-th * f.u1);
  f.q = -Expm1(-th * f.u2);
  f.g = -Expm1(-th);
  f.E1 = Exp(-th * f.u1);
  f.E2 = Exp(-th * f.u2);
  f.t1 = -f.E1 * Expm1(-th * f.sv1);
  f.M = f.t1 + f.p * f.E2;
  return f;
}

template <class T>
inline T fra_C(const UA<T>& a1, const UA<T>& a2, const T& th) {
  if (std::fabs(val(th)) < FRA_SMALL)
    return Exp(a1.lu + a2.lu) * (1.0 + (th / 2.0) * Exp(a1.ls) * Exp(a2.ls));
  // the parts of fra_parts(), evaluated only as far as the branch needs them
  T u1 = Exp(a1.lu), u2 = Exp(a2.lu);
  T p = -Expm1(-th * u1), q = -Expm1(-th * u2), g = -Expm1(-th);
  T r = p * q / g;
  if (val(r) < 0.5) return -Log1p(-r) / th;
  T E1 = Exp(-th * u1), E2 = Exp(-th * u2);
  T t1 = -E1 * Expm1(-th * Exp(a1.ls));
  T M = t1 + p * E2;
  return -Log(M / g) / th;
}

template <class T>
inline UA<T> fra_h12(const UA<T>& a1, const UA<T>& a2, const T& th) {
  T lh, lhc;
  if (std::fabs(val(th)) < FRA_SMALL) {
    T u1 = Exp(a1.lu), u2 = Exp(a2.lu), sv1 = Exp(a1.ls), sv2 = Exp(a2.ls);
    T d = (th / 2.0) * (sv2 - u2);
    lh = a1.lu + Log1p(d * sv1);
    lhc = a1.ls + Log1p(-d * u1);
  } else {
    FraParts<T> f = fra_parts(a1, a2, th);
    lh = -th * f.u2 + Log(f.p / f.M);
    lhc = Log(f.t1 / f.M);
  }
  bool hi = val(lhc) < LOG_HALF, lo = val(lh) < LOG_HALF;
  if (hi) lh = log1mexp(lhc);
  if (lo) lhc = log1mexp(lh);
  return mk_ua(lh, lhc);
}

template <class T>
inline T fra_logc(const UA<T>& a1, const UA<T>& a2, const T& th) {
  if (std::fabs(val(th)) < FRA_SMALL) {
    T d1 = Exp(a1.ls) - Exp(a1.lu), d2 = Exp(a2.ls) - Exp(a2.lu);
    return Log1p((th / 2.0) * d1 * d2);
  }
  FraParts<T> f = fra_parts(a1, a2, th);
  return Log(th * f.g) - th * (f.u1 + f.u2) - 2.0 * Log(Abs(f.M));
}

// ---- bivariate normal distribution function (accurate in the joint tail) --------

inline double pnorm_(double x) { return fm::pnorm_lo(x); }

inline double bvnu_lo(double h, double k, double r, const double* x, const double* w, int nx) {
  double hk = h * k, hs = (h * h + k * k) / 2, asr = std::asin(r) / 2, bvn = 0;
  for (int j = 0; j < nx; ++j) {
    double xs[2] = {1 - x[j], 1 + x[j]};
    for (int m = 0; m < 2; ++m) {
      double sn = std::sin(asr * xs[m]);
      bvn = bvn + w[j] * fm::fexp((sn * hk - hs) / (1 - sn * sn));
    }
  }
  return bvn * asr / (2 * M_PI) + pnorm_(-h) * pnorm_(-k);
}

inline double bvnu_hi(double h, double k, double r, const double* x, const double* w, int nx) {
  double tp = 2 * M_PI;
  if (r < 0) k = -k;
  double hk = h * k, bvn = 0;
  if (std::fabs(r) < 1) {
    double as = (1 - r) * (1 + r), a = std::sqrt(as), bs = (h - k) * (h - k);
    double asr = -(bs / as + hk) / 2, cc = (4 - hk) / 8, dd = (12 - hk) / 80;
    double b0 = asr > -100 ? a * fm::fexp(asr) * (1 - cc * (bs - as) * (1 - dd * bs) / 3 +
                                                  cc * dd * as * as) : 0.0;
    double b = std::sqrt(bs);
    double sp = std::sqrt(tp) * pnorm_(-b / a);
    b0 = b0 - (hk > -100 ? fm::fexp(-hk / 2) * sp * b * (1 - cc * bs * (1 - dd * bs) / 3) : 0.0);
    double a2 = a / 2, acc = 0;
    for (int j = 0; j < nx; ++j) {
      double xs[2] = {1 - x[j], 1 + x[j]};
      for (int m = 0; m < 2; ++m) {
        double xx = (a2 * xs[m]) * (a2 * xs[m]);
        double asr2 = -(bs / xx + hk) / 2;
        double rs = std::sqrt(1 - xx);
        double sp2 = 1 + cc * xx * (1 + 5 * dd * xx);
        double ep = fm::fexp(-(hk / 2) * xx / ((1 + rs) * (1 + rs))) / rs;
        acc = acc + w[j] * (asr2 > -100 ? fm::fexp(asr2) * (sp2 - ep) : 0.0);
      }
    }
    bvn = (a2 * acc - b0) / tp;
  }
  if (r > 0) return bvn + pnorm_(-std::max(h, k));
  if (h >= k) return -bvn;
  double L = h < 0 ? pnorm_(k) - pnorm_(h) : pnorm_(-h) - pnorm_(-k);
  return L - bvn;
}

// P(X > h, Y > k) (Genz's bvnu, as .mcop_bvnu)
inline double bvnu(double h, double k, double r) {
  double p;
  if (h == INF || k == INF) p = 0;
  else if (h == -INF && k == -INF) p = 1;
  else if (h == -INF) p = pnorm_(-k);
  else if (k == -INF) p = pnorm_(-h);
  else if (r == 0) p = pnorm_(-h) * pnorm_(-k);
  else {
    double ar = std::fabs(r);
    const double *x, *w;
    int nx;
    if (ar < 0.3) { x = GL6_X + 3; w = GL6_W + 3; nx = 3; }
    else if (ar < 0.75) { x = GL12_X + 6; w = GL12_W + 6; nx = 6; }
    else { x = GL20_X + 10; w = GL20_W + 10; nx = 10; }
    p = ar < 0.925 ? bvnu_lo(h, k, r, x, w, nx) : bvnu_hi(h, k, r, x, w, nx);
  }
  return std::max(0.0, std::min(1.0, p));
}

inline double lam_(double w) { return fm::fexp(dnorm_log(w) - fm::pnorm_log(w)); }

// log Phi2 by the one-dimensional integral (.mcop_logphi2_tail)
inline double logphi2_tail(double h, double k, double r) {
  double m = std::min(h, k), o = std::max(h, k), s = std::sqrt((1 - r) * (1 + r));
  double rs = r / s;
  double d0 = (m - 0) + rs * lam_((o - r * (m - 0)) / s);
  double ts = 0;
  if (d0 > 0) {
    double lo = 0, hi = std::max(0.0, m) + std::max(0.0, rs * lam_((o - r * (m - 0)) / s)) + 1;
    for (int it = 0; it < 80; ++it) {
      double mid = (lo + hi) / 2;
      bool pos = ((m - mid) + rs * lam_((o - r * (m - mid)) / s)) > 0;
      if (pos) lo = mid; else hi = mid;
    }
    ts = (lo + hi) / 2;
  }
  double ws = (o - r * (m - ts)) / s, lsv = lam_(ws);
  double kap = 1 + rs * rs * lsv * (ws + lsv);
  double sc = 1 / std::sqrt(kap);
  if (ts == 0) sc = std::min(sc, 1 / std::max(-d0, 1e-300));
  sc = sc / 4;
  double tmax = ts + std::sqrt(160.0);
  std::vector<double> E;
  E.reserve(130);
  E.push_back(0.0);
  for (int j = 62; j >= 0; --j) {
    double e = sc * (-std::ldexp(1.0, j)) + ts;
    if (e > 0 && e < tmax) E.push_back(e);
  }
  { double e = sc * 0.0 + ts; if (e > 0 && e < tmax) E.push_back(e); }
  for (int j = 0; j <= 62; ++j) {
    double e = sc * std::ldexp(1.0, j) + ts;
    if (e > 0 && e < tmax) E.push_back(e);
  }
  E.push_back(tmax);
  std::sort(E.begin(), E.end());
  double mx = -INF;
  std::vector<double> lf;
  lf.reserve(16 * E.size());
  for (size_t p = 0; p + 1 < E.size(); ++p) {
    double a = E[p], b = E[p + 1], half = (b - a) / 2, c = (a + b) / 2;
    for (int g = 0; g < 16; ++g) {
      double t = c + half * GL16_X[g];
      double x = m - t;
      double l = dnorm_log(x) + fm::pnorm_log((o - r * x) / s) +
        fm::flog(half * GL16_W[g]);
      lf.push_back(l);
      if (l > mx) mx = l;
    }
  }
  if (mx == -INF) return -INF;
  double acc = 0;
  for (size_t i = 0; i < lf.size(); ++i) acc += fm::fexp(lf[i] - mx);
  return mx + fm::flog(acc);
}

static const double PHI2_TAIL_THR = 1e-6;

inline double phi2_val(double h, double k, double r) {
  double p = bvnu(-h, -k, r);
  if (p < PHI2_TAIL_THR && std::isfinite(h) && std::isfinite(k) && std::fabs(r) < 1 && r != 0)
    p = fm::fexp(logphi2_tail(h, k, r));
  return p;
}

inline double phi2(double h, double k, double r) { return phi2_val(h, k, r); }
template <int N>
inline Dual<N> phi2(const Dual<N>& h, const Dual<N>& k, const Dual<N>& r) {
  double p = phi2_val(h.v, k.v, r.v);
  double s = std::sqrt((1 - r.v) * (1 + r.v));
  double gh = fm::fexp(dnorm_log(h.v) + fm::pnorm_log((k.v - r.v * h.v) / s));
  double gk = fm::fexp(dnorm_log(k.v) + fm::pnorm_log((h.v - r.v * k.v) / s));
  double gr = fm::fexp(-(h.v * h.v - 2 * r.v * h.v * k.v + k.v * k.v) / (2 * s * s)) /
    (2 * M_PI * s);
  Dual<N> out(p);
  for (int i = 0; i < N; ++i) out.d[i] = sm(gh, h.d[i]) + sm(gk, k.d[i]) + sm(gr, r.d[i]);
  return out;
}

// ---- Gaussian and Student-t ------------------------------------------------------

template <class T>
inline UA<T> gau_h12(const UA<T>& a1, const UA<T>& a2, const T& rho) {
  T x1 = zs(a1), x2 = zs(a2);
  T s = Sqrt((1.0 - rho) * (1.0 + rho));
  T m = (x1 - rho * x2) / s;
  T l, c;
  pnorm2(m, l, c);
  UA<T> h = mk_ua(l, c);
  set_z(h, m);
  return h;
}

template <class T>
inline T gau_logc(const UA<T>& a1, const UA<T>& a2, const T& rho) {
  T x1 = zs(a1), x2 = zs(a2);
  T om = (1.0 - rho) * (1.0 + rho);
  return -0.5 * Log(om) - (rho * rho * (x1 * x1 + x2 * x2) - 2.0 * rho * x1 * x2) / (2.0 * om);
}

template <class T>
inline UA<T> t_h12(const UA<T>& a1, const UA<T>& a2, const T& rho, const T& nu) {
  T x1 = tscore(a1, nu), x2 = tscore(a2, nu);
  T m = (x1 - rho * x2) / Sqrt((nu + x2 * x2) * (1.0 - rho) * (1.0 + rho) / (nu + 1.0));
  T df = nu + 1.0;
  T l, c;  // smaller tail by pt, the other by log1mexp
  if (val(m) <= 0) { l = Pt(m, df, true); c = log1mexp(l); }
  else { c = Pt(-m, df, true); l = log1mexp(c); }
  UA<T> h = mk_ua(l, c);
  set_tsc(h, m, val(nu) + 1.0);
  return h;
}

template <class T>
inline T t_logc(const UA<T>& a1, const UA<T>& a2, const T& rho, const T& nu) {
  T x1 = tscore(a1, nu), x2 = tscore(a2, nu);
  T om = (1.0 - rho) * (1.0 + rho);
  return tlgc(nu) - 0.5 * Log(om) -
    ((nu + 2.0) / 2.0) * Log1p((x1 * x1 + x2 * x2 - 2.0 * rho * x1 * x2) / (nu * om)) +
    ((nu + 1.0) / 2.0) * (Log1p(x1 * x1 / nu) + Log1p(x2 * x2 / nu));
}

// ---- dispatch to the unrotated family ---------------------------------------------

template <class T>
inline T base_C(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  switch (c.fam) {
  case F_INDEP: return Exp(a1.lu + a2.lu);
  case F_GAUSS: return phi2(zs(a1), zs(a2), c.par);
  case F_CLAYTON: return cla_C(a1, a2, c.par);
  case F_GUMBEL: return gum_C(a1, a2, c.par);
  case F_FRANK: return fra_C(a1, a2, c.par);
  default: kernel_error("internal error: C of the t copula has no closed form.");
  }
  return T(NaN);
}

template <class T>
inline UA<T> base_h12(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  switch (c.fam) {
  case F_INDEP: {
    UA<T> h = mk_ua(a1.lu, a1.ls);
    if (a1.hz) set_z(h, a1.z);
    return h;
  }
  case F_GAUSS: return gau_h12(a1, a2, c.par);
  case F_T: return t_h12(a1, a2, c.par, c.nu);
  case F_CLAYTON: return cla_h12(a1, a2, c.par);
  case F_GUMBEL: return gum_h12(a1, a2, c.par);
  default: return fra_h12(a1, a2, c.par);
  }
}

template <class T>
inline T base_logc(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  switch (c.fam) {
  case F_INDEP: return T(0.0);
  case F_GAUSS: return gau_logc(a1, a2, c.par);
  case F_T: return t_logc(a1, a2, c.par, c.nu);
  case F_CLAYTON: return cla_logc(a1, a2, c.par);
  case F_GUMBEL: return gum_logc(a1, a2, c.par);
  default: return fra_logc(a1, a2, c.par);
  }
}

// ---- rotations and boundary rules -------------------------------------------------

template <class T>
inline T C_int(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  switch (c.rot) {
  case 90: return Exp(a2.lu) - base_C(c, flip(a1), a2);
  case 180: return Exp(a1.lu) - Exp(a2.ls) + base_C(c, flip(a1), flip(a2));
  case 270: return Exp(a1.lu) - base_C(c, a1, flip(a2));
  default: return base_C(c, a1, a2);
  }
}

template <class T>
inline UA<T> h12_int(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  switch (c.rot) {
  case 90: return flip(base_h12(c, flip(a1), a2));
  case 180: return flip(base_h12(c, flip(a1), flip(a2)));
  case 270: return base_h12(c, a1, flip(a2));
  default: return base_h12(c, a1, a2);
  }
}

// distribution function C(u1, u2)
template <class T>
inline T cop_C(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  if (a1.flag == 1 || a2.flag == 1) return T(0.0);
  if (a1.flag == 2) return ExpStd(a2.lu);  // C(1, u2) = u2 as exp(log u2) of the
  if (a2.flag == 2) return ExpStd(a1.lu);  // C library, exactly as the R reference
  return C_int(c, a1, a2);
}

// h12(u1, u2) = P(U1 <= u1 | U2 = u2)
template <class T>
inline UA<T> cop_h12(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  if (a1.flag != 0) return mk_ua(T(0.0), T(0.0), a1.flag);
  if (a2.flag != 0) {
    kernel_error("internal error: h-function with a boundary conditioning argument.");
    return mk_ua(T(NaN), T(NaN));
  }
  return h12_int(c, a1, a2);
}

// h21(u1, u2) = P(U2 <= u2 | U1 = u1)
template <class T>
inline UA<T> cop_h21(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  return cop_h12(cop_t(c), a2, a1);
}

// log density (interior arguments)
template <class T>
inline T cop_logc(const Cop<T>& c, const UA<T>& a1, const UA<T>& a2) {
  switch (c.rot) {
  case 90: return base_logc(c, flip(a1), a2);
  case 180: return base_logc(c, flip(a1), flip(a2));
  case 270: return base_logc(c, a1, flip(a2));
  default: return base_logc(c, a1, a2);
  }
}

}  // namespace mcop

#endif
