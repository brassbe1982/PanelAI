// ---------------------------------------------------------------------------
// Model B compiled code: period contributions log l_it(b), a port of
// R/mcop_period.R:
//   K = 2: rectangle probabilities of the copula, with the reflection of
//          upper-tail cells
//   K = 3: D-vine on the latent scale with a pivot, pivot integral by
//          the composite Gauss-Legendre rules S and D
// Pivot integrals: the integrand is differentiated at fixed nodes, and the
// integration limits contribute G(limit) dnorm(z) dz/dpsi (the
// gradient of the exact integral evaluated by quadrature; the motion of the
// break points is ignored).
// ---------------------------------------------------------------------------
#ifndef PANELAI_PERIOD_H
#define PANELAI_PERIOD_H

#include "margins.h"
#include <unordered_map>
#include <cstring>

namespace mcop {

static const double LFLOOR = -690.77552789821368;  // log(1e-300)
// A floored piece at a quadrature node is counted only when the node carries
// more than 1e-12 of the quadrature sum of its entity (the same rule for
// Models B, C and D).
static const double LOG_FLOOR_SHARE = -27.631021115928547;  // log(1e-12)
static const double RECT_GUARD = 1e-5;              // small-rectangle guard

struct Rule {
  double maxw;
  bool tail_one, cross;
  int dense;  // -1: by row type (rule "standard"), 0 or 1
  int split;  // equal sub-panels per panel (2: the accuracy check)
  bool reflect3;  // K = 3 upper-tail reflection (Model C only)
  Rule() : maxw(1), tail_one(true), cross(true), dense(1), split(1), reflect3(false) {}
};

// ---- log-sum-exp accumulator with tangents ---------------------------------------
template <class T>
struct LSE {
  double m, s;
  T acc;
  bool nan;
  LSE() : m(-INF), s(0.0), acc(0.0), nan(false) {}
  void add(const T& x, double lw) {
    double v = val(x) + lw;
    if (std::isnan(v)) { nan = true; return; }
    if (v == -INF) return;
    if (v > m) {
      double f = fm::fexp(m - v);
      s = s * f + 1.0;
      acc = acc * f + x;
      m = v;
    } else {
      double e = fm::fexp(v - m);
      s += e;
      acc = acc + x * e;
    }
  }
  T result() const {
    if (nan) return T(NaN);
    if (m == -INF) return T(-INF);
    double r = m + fm::flog(s);
    return chain_lse(acc, r, s);
  }
  static double chain_lse(double, double r, double) { return r; }
  template <int N>
  static Dual<N> chain_lse(const Dual<N>& a, double r, double s) {
    Dual<N> o(r);
    for (int i = 0; i < N; ++i) o.d[i] = a.d[i] / s;
    return o;
  }
};

template <class T>
inline T apply_floor(const T& ll, int& nfloor) {
  double v = val(ll);
  if (!std::isnan(v) && v < LFLOOR) { ++nfloor; return T(LFLOOR); }
  return ll;
}

// log(h(upper) - h(lower)) on the smaller tail (.mcop_loghdiff)
template <class T>
inline T loghdiff(const UA<T>& hu, const UA<T>& hl) {
  if (val(hu.lu) > LOG_HALF && val(hl.lu) > LOG_HALF)
    return hl.ls + log1mexp(MinC(hu.ls - hl.ls, 0.0));
  return hu.lu + log1mexp(MinC(hl.lu - hu.lu, 0.0));
}

// ---- composite Gauss-Legendre rule (.mcop_pi_nodes) -------------------------------
// panels per piece max(1, ceiling(w / maxw - 1e-9)), as the R reference.
inline void pi_nodes(double zlo, double zhi, const std::vector<double>& bp, double maxw,
                     bool tail_one, int split, std::vector<double>& z, std::vector<double>& lw) {
  z.clear(); lw.clear();
  if (!(zhi > zlo)) return;
  std::vector<double> p;
  p.reserve(bp.size() + 2);
  p.push_back(zlo); p.push_back(zhi);
  for (size_t i = 0; i < bp.size(); ++i)
    if (!std::isnan(bp[i]) && bp[i] > zlo && bp[i] < zhi) p.push_back(bp[i]);
  std::sort(p.begin(), p.end());
  for (size_t i = 0; i + 1 < p.size(); ++i) {
    double a = p[i], b = p[i + 1], w = b - a;
    if (!(w > 0)) continue;
    double np = std::max(1.0, std::ceil(w / maxw - 1e-9));
    if (tail_one && (a >= 4 || b <= -4)) np = 1;
    np *= (split > 1 ? split : 1);
    double hw = w / np;
    int npi = (int) np;
    for (int k = 0; k < npi; ++k) {
      double pa = a + k * hw, half = hw / 2, c = pa + hw / 2;
      for (int g = 0; g < 16; ++g) {
        double zz = c + half * GL16_X[g];
        z.push_back(zz);
        lw.push_back(fm::flog(half * GL16_W[g]) + dnorm_log(zz));
      }
    }
  }
}

// t score stored once (it is reused at every node of a pivot integral; the
// reference recomputes the same qt() value each time)
template <class T>
inline void prep_t(UA<T>& a, const T& nu) {
  if (a.flag != 0 || (a.ht && a.tdf == val(nu))) return;
  T x = tscore(a, nu);
  set_tsc(a, x, val(nu));
}

// ---- compact tangents (speed) ---------------------------------------------------------
// The integrand of a pivot integral depends on a few of the local seeds of a
// period contribution only (K = 3: the indices and ancillary parameters of
// outcomes A and B, the copula parameters and nu, not the pivot's seeds;
// K = 2 t rectangle: outcome 1 and the copula). The active seeds (non-zero
// tangent in an input) are gathered into a narrower dual number Dual<M>, the
// integral is computed in it, and the result is scattered back. Every
// operation of dual.h acts on each tangent component separately and maps
// zero tangents to zero, so the active components are computed by exactly
// the same arithmetic as before and the inactive ones stay 0: the result is
// identical, at a cost proportional to M instead of N.
struct SeedMap {
  int n;
  int idx[16];
};

template <int N> inline void mark(const Dual<N>& x, bool* act) {
  for (int i = 0; i < N; ++i) if (x.d[i] != 0.0) act[i] = true;
}
template <int N> inline void mark(const UA<Dual<N> >& a, bool* act) {
  mark(a.lu, act); mark(a.ls, act); mark(a.z, act); mark(a.tsc, act);
}
template <int N> inline void mark(const Margin<Dual<N> >& m, bool* act) {
  mark(m.lo, act); mark(m.up, act); mark(m.logf, act); mark(m.logp, act);
}
template <int N> inline void mark(const Cop<Dual<N> >& c, bool* act) {
  mark(c.par, act); mark(c.nu, act);
}
template <int N> inline SeedMap seed_map(const bool* act) {
  SeedMap m;
  m.n = 0;
  for (int i = 0; i < N; ++i) if (act[i]) m.idx[m.n++] = i;
  return m;
}

template <int M, int N> inline Dual<M> gat(const Dual<N>& x, const SeedMap& m) {
  Dual<M> r(x.v);
  for (int k = 0; k < m.n; ++k) r.d[k] = x.d[m.idx[k]];
  return r;
}
template <int M, int N> inline UA<Dual<M> > gat(const UA<Dual<N> >& a, const SeedMap& m) {
  UA<Dual<M> > b;
  b.lu = gat<M>(a.lu, m); b.ls = gat<M>(a.ls, m); b.z = gat<M>(a.z, m);
  b.tsc = gat<M>(a.tsc, m);
  b.tdf = a.tdf; b.flag = a.flag; b.hz = a.hz; b.ht = a.ht;
  return b;
}
template <int M, int N> inline Margin<Dual<M> > gat(const Margin<Dual<N> >& a,
                                                    const SeedMap& m) {
  Margin<Dual<M> > b;
  b.cont = a.cont; b.lo = gat<M>(a.lo, m); b.up = gat<M>(a.up, m);
  b.logf = gat<M>(a.logf, m); b.logp = gat<M>(a.logp, m);
  return b;
}
template <int M, int N> inline Cop<Dual<M> > gat(const Cop<Dual<N> >& c, const SeedMap& m) {
  Cop<Dual<M> > r;
  r.fam = c.fam; r.rot = c.rot; r.par = gat<M>(c.par, m); r.nu = gat<M>(c.nu, m);
  return r;
}
template <int N, int M> inline Dual<N> sca(const Dual<M>& x, const SeedMap& m) {
  Dual<N> r(x.v);
  for (int k = 0; k < m.n; ++k) r.d[m.idx[k]] = x.d[k];
  return r;
}

// f(Dual<M>()) with the smallest compact width M in {3, 5, 7, 10} that holds
// the active seeds, or with Dual<N> itself. C++14: the widths
// M >= N are not instantiated, by the specialisation of CompactTry (this
// replaced `if constexpr`, which is C++17).
template <int N, int M, bool Use = (N > M)> struct CompactTry {
  template <class F> static bool run(const SeedMap& m, F& f) {
    if (m.n <= M) { f(Dual<M>()); return true; }
    return false;
  }
};
template <int N, int M> struct CompactTry<N, M, false> {
  template <class F> static bool run(const SeedMap&, F&) { return false; }
};
template <int N, class F> inline void compact_call(const SeedMap& m, F&& f) {
  if (CompactTry<N, 3>::run(m, f)) return;
  if (CompactTry<N, 5>::run(m, f)) return;
  if (CompactTry<N, 7>::run(m, f)) return;
  if (CompactTry<N, 10>::run(m, f)) return;
  f(Dual<N>());
}

// ---- rectangles ---------------------------------------------------------------------

// Integrand values of a K = 2 t rectangle at pivot nodes, shared by the
// rectangles of one row whose outcome-1 cell and copula are the same: the nq
// nodes q2 of the second random effect at a fixed node q1 (the first
// coordinate of b depends on q1 only, the Cholesky factors being lower
// triangular). Their composite rules have the same panels between the
// break points of outcome 1, so most nodes z coincide exactly and the
// integrand (t quantile of the node and two h-functions) is computed once.
// A cached value is the value computed by the same code at the same
// arguments, so the result does not change.
struct RectCache {
  std::unordered_map<uint64_t, size_t> pos;
  std::vector<double> store;  // value and tangents of each cached node
  int width;
  RectCache() : width(-1) {}
  void clear() { pos.clear(); store.clear(); width = -1; }
};

inline uint64_t zkey(double z) {
  uint64_t k;
  std::memcpy(&k, &z, sizeof k);
  return k;
}

template <class T> inline void put_tan(const T&, double*) {}
template <int N> inline void put_tan(const Dual<N>& x, double* o) {
  for (int i = 0; i < N; ++i) o[i] = x.d[i];
}
template <int N> inline Dual<N> get_dual(const double* o) {
  Dual<N> r(o[0]);
  for (int i = 0; i < N; ++i) r.d[i] = o[1 + i];
  return r;
}
template <class T> struct Getter { static T get(const double* o) { return T(o[0]); } };
template <int N> struct Getter<Dual<N> > {
  static Dual<N> get(const double* o) { return get_dual<N>(o); }
};

// LSE over the nodes z (log weights lw) of v -> h12(up1, v) - h12(lo1, v)
template <class T>
T rect_integrand_sum(const Cop<T>& c, const UA<T>& lo1, const UA<T>& up1,
                     const std::vector<double>& z, const std::vector<double>& lw,
                     RectCache* cache) {
  const int W = 1 + Traits<T>::n;
  if (cache && cache->width != W) { cache->clear(); cache->width = W; }
  LSE<T> acc;
  for (size_t j = 0; j < z.size(); ++j) {
    T f;
    bool hit = false;
    if (cache) {
      auto it = cache->pos.find(zkey(z[j]));
      if (it != cache->pos.end()) { f = Getter<T>::get(&cache->store[it->second]); hit = true; }
    }
    if (!hit) {
      UA<T> v = ua_const<T>(ua_z(z[j]));
      if (c.fam == F_T) prep_t(v, c.nu);
      f = loghdiff(cop_h12(c, up1, v), cop_h12(c, lo1, v));
      if (cache) {
        size_t at = cache->store.size();
        cache->store.resize(at + W);
        cache->store[at] = val(f);
        put_tan(f, &cache->store[at + 1]);
        cache->pos[zkey(z[j])] = at;
      }
    }
    acc.add(f, lw[j]);
  }
  return acc.result();
}

inline double rect_sum(const Cop<double>& c, const UA<double>& lo1, const UA<double>& up1,
                       const std::vector<double>& z, const std::vector<double>& lw,
                       RectCache* cache) {
  return rect_integrand_sum(c, lo1, up1, z, lw, cache);
}
template <int N>
Dual<N> rect_sum(const Cop<Dual<N> >& c, const UA<Dual<N> >& lo1, const UA<Dual<N> >& up1,
                 const std::vector<double>& z, const std::vector<double>& lw,
                 RectCache* cache) {
  bool act[N] = {false};
  mark(c, act); mark(lo1, act); mark(up1, act);
  SeedMap m = seed_map<N>(act);
  Dual<N> out;
  compact_call<N>(m, [&](auto tag) {
    constexpr int M = Traits<decltype(tag)>::n;
    out = sca<N>(rect_integrand_sum(gat<M>(c, m), gat<M>(lo1, m), gat<M>(up1, m), z, lw,
                                    cache), m);
  });
  return out;
}

// PI(lo2, up2; v -> h12(up1, v) - h12(lo1, v)) (.mcop_logrect_pi)
template <class T>
T logrect_pi(const Cop<T>& c, const UA<T>& lo1_, const UA<T>& up1_, const UA<T>& lo2,
             const UA<T>& up2, const Rule& rule, RectCache* cache = 0) {
  UA<T> lo1 = lo1_, up1 = up1_;
  if (c.fam == F_T) { prep_t(lo1, c.nu); prep_t(up1, c.nu); }
  T zl = zs(lo2), zu = zs(up2);
  double zlo = std::max(val(zl), -8.3), zhi = std::min(val(zu), 8.3);
  std::vector<double> bp(6);
  double z1 = lo1.flag == 0 ? val(zs(lo1)) : NaN, z2 = up1.flag == 0 ? val(zs(up1)) : NaN;
  bp[0] = z1; bp[1] = -z1; bp[2] = z2; bp[3] = -z2; bp[4] = -4; bp[5] = 4;
  std::vector<double> z, lw;
  pi_nodes(zlo, zhi, bp, rule.maxw, rule.tail_one, rule.split, z, lw);
  if (z.empty()) return T(-INF);
  T res = rect_sum(c, lo1, up1, z, lw, cache);
  if (Traits<T>::n > 0 && std::isfinite(val(res))) {
    Cop<double> cv = cop_value(c);
    UA<double> u1 = ua_value(up1), l1 = ua_value(lo1);
    if (up2.flag == 0 && val(zu) < 8.3) {
      UA<double> v = ua_z(zhi);
      double e = loghdiff(cop_h12(cv, u1, v), cop_h12(cv, l1, v)) + dnorm_log(zhi);
      res = res + chain(zu, 0.0, fm::fexp(e - val(res)));
    }
    if (lo2.flag == 0 && val(zl) > -8.3) {
      UA<double> v = ua_z(zlo);
      double e = loghdiff(cop_h12(cv, u1, v), cop_h12(cv, l1, v)) + dnorm_log(zlo);
      res = res - chain(zl, 0.0, fm::fexp(e - val(res)));
    }
  }
  return res;
}

// log r of a rectangle probability r >= 0, the last step of logrect().
// The tangent of log r is dr / r. Log() of dual.h forms it as (1 / r) * dr,
// and 1 / r overflows when r is below 1 / DBL_MAX = 5.6e-309 (a subnormal r:
// the cell of a far-tail node of a pivot integral, reached e.g. by the
// wave-1 index of Model C under `heckman` with a loading near its bound), so
// that the tangent was Inf * dr = +-Inf and the score NaN. dr is of the
// size of r (dr = r dlog r), so for such r the
// tangent is taken as the quotient dr / r itself, which is finite. The value,
// and the tangent wherever 1 / r is finite, are those of Log().
inline double log_rect(double r) { return Log(r); }
template <int N> inline Dual<N> log_rect(const Dual<N>& r) {
  if (!(r.v > 0.0) || std::isfinite(1.0 / r.v)) return Log(r);
  Dual<N> o(fm::flog(r.v));
  for (int i = 0; i < N; ++i) o.d[i] = r.d[i] == 0.0 ? 0.0 : r.d[i] / r.v;
  return o;
}

// log P(U1 in (lo1, up1], U2 in (lo2, up2]) (.mcop_logrect), with the guard of
// small-rectangle guard (see R/mcop_period.R)
template <class T>
T logrect(const Cop<T>& c, const UA<T>& lo1, const UA<T>& up1, const UA<T>& lo2,
          const UA<T>& up2, const Rule& rule, RectCache* cache = 0) {
  if (c.fam == F_T) return logrect_pi(c, lo1, up1, lo2, up2, rule, cache);
  T C11 = cop_C(c, up1, up2), C01 = cop_C(c, lo1, up2);
  T C10 = cop_C(c, up1, lo2), C00 = cop_C(c, lo1, lo2);
  T r = C11 - C01 - C10 + C00;
  double big = std::max(std::max(val(C11), val(C01)), std::max(val(C10), val(C00)));
  if (val(r) < RECT_GUARD * big) {
    Rule rd = rule;  // panels of rule D whatever the rule (see R/mcop_period.R)
    rd.maxw = 1; rd.tail_one = true; rd.split = 1;
    if (val(logcell(lo1, up1)) < val(logcell(lo2, up2)))
      return logrect_pi(cop_t(c), lo2, up2, lo1, up1, rd);
    return logrect_pi(c, lo1, up1, lo2, up2, rd);
  }
  return log_rect(MaxC(r, 0.0));
}

// ---- K = 1 and K = 2 -------------------------------------------------------------------

// `caches` (two, or none): the rectangle caches of the row for the two signs
// of the dependence parameter after the reflections of upper-tail cells.
template <class T>
T logl2(Cop<T> c, Margin<T> m1, Margin<T> m2, const Rule& rule, int& nfloor,
        RectCache* caches = 0) {
  if (c.fam == F_INDEP) return apply_floor(logdens(m1) + logdens(m2), nfloor);
  bool flipped = false;
  if (c.fam == F_GAUSS || c.fam == F_T || c.fam == F_FRANK) {
    bool r1 = !m1.cont && val(m1.lo.lu) >= LOG_HALF;
    bool r2 = !m2.cont && val(m2.lo.lu) >= LOG_HALF;
    if (r1) margin_reflect(m1);
    if (r2) margin_reflect(m2);
    if (r1 != r2) c.par = -c.par;
    flipped = r1 != r2;
  }
  T out;
  if (m1.cont && m2.cont) {
    out = m1.logf + m2.logf + cop_logc(c, m1.up, m2.up);
  } else if (m1.cont) {
    out = m1.logf + loghdiff(cop_h21(c, m1.up, m2.up), cop_h21(c, m1.up, m2.lo));
  } else if (m2.cont) {
    out = m2.logf + loghdiff(cop_h12(c, m1.up, m2.up), cop_h12(c, m1.lo, m2.up));
  } else {
    RectCache* rc = caches ? &caches[flipped ? 1 : 0] : 0;
    out = logrect(c, m1.lo, m1.up, m2.lo, m2.up, rule, rc);
  }
  return apply_floor(out, nfloor);
}

// ---- K = 3: the pivot integrand G of the D-vine -----------------------------------------

template <class T>
struct Vine { Cop<T> c12, c23, c13; };

template <class T>
inline Vine<double> vine_value(const Vine<T>& v) {
  Vine<double> r;
  r.c12 = cop_value(v.c12); r.c23 = cop_value(v.c23); r.c13 = cop_value(v.c13);
  return r;
}

template <class T>
T logG(const Vine<T>& vn, const UA<T>& v_, const Margin<T>& mA, const Margin<T>& mB,
       const Rule& rule) {
  UA<T> v = v_;
  if (vn.c12.fam == F_T) prep_t(v, vn.c12.nu);
  else if (vn.c23.fam == F_T) prep_t(v, vn.c23.nu);
  UA<T> a1 = cop_h12(vn.c12, mA.up, v);
  UA<T> a3 = cop_h21(vn.c23, v, mB.up);
  if (mA.cont && mB.cont)
    return mA.logf + mB.logf + cop_logc(vn.c12, mA.up, v) + cop_logc(vn.c23, v, mB.up) +
      cop_logc(vn.c13, a1, a3);
  if (mA.cont) {
    UA<T> a3m = cop_h21(vn.c23, v, mB.lo);
    return mA.logf + cop_logc(vn.c12, mA.up, v) +
      loghdiff(cop_h21(vn.c13, a1, a3), cop_h21(vn.c13, a1, a3m));
  }
  if (mB.cont) {
    UA<T> a1m = cop_h12(vn.c12, mA.lo, v);
    return mB.logf + cop_logc(vn.c23, v, mB.up) +
      loghdiff(cop_h12(vn.c13, a1, a3), cop_h12(vn.c13, a1m, a3));
  }
  UA<T> a1m = cop_h12(vn.c12, mA.lo, v);
  UA<T> a3m = cop_h21(vn.c23, v, mB.lo);
  return logrect(vn.c13, a1m, a1, a3m, a3, rule);
}

// ---- crossing break points (.mcop_illinois) -------------------------------------------

struct CrossF {
  const Vine<double>* vn;
  const UA<double>* uA;
  const UA<double>* uB;
  double s;
  double operator()(double z) const {
    UA<double> v = ua_z(z);
    UA<double> a1 = cop_h12(vn->c12, *uA, v);
    UA<double> a3 = cop_h21(vn->c23, v, *uB);
    return (a1.lu - a1.ls) - s * (a3.lu - a3.ls);
  }
};

inline double illinois(const CrossF& f, double a, double b, double tol = 1e-10, int maxit = 200) {
  double fa = f(a), fb = f(b);
  if (!(std::isfinite(fa) && std::isfinite(fb) && fa * fb < 0)) return NaN;
  double A = a, B = b, FA = fa, FB = fb;
  for (int it = 0; it < maxit; ++it) {
    double lo = std::min(A, B), hi = std::max(A, B);
    double cc = B - FB * (B - A) / (FB - FA);
    if (!std::isfinite(cc) || cc <= lo || cc >= hi) cc = (lo + hi) / 2;
    double fc = f(cc);
    if (!std::isfinite(fc)) fc = 0;
    if (fc * FB < 0) { A = B; FA = FB; } else { FA = FA / 2; }
    B = cc; FB = fc;
    if (std::fabs(B - A) < tol || fc == 0) return B;
  }
  return B;
}

// break points of a pivot row (.mcop_pivot_breaks)
inline void pivot_breaks(const Vine<double>& vn, const Margin<double>& mA,
                         const Margin<double>& mB, double zlo, double zhi, bool dense_row,
                         const Rule& rule, std::vector<double>& bp) {
  bp.clear();
  bp.push_back(-4); bp.push_back(4);
  const Margin<double>* ms[2] = {&mA, &mB};
  static const double dd[4] = {-0.5, -0.125, 0.125, 0.5};
  static const double dc[4] = {-0.3, -0.05, 0.05, 0.3};
  for (int o = 0; o < 2; ++o) {
    const Margin<double>& m = *ms[o];
    const UA<double>* lims[2] = {&m.lo, &m.up};
    bool ok[2] = {!m.cont && m.lo.flag == 0, m.up.flag == 0};
    for (int l = 0; l < 2; ++l) {
      if (!ok[l]) continue;
      double z = zs(*lims[l]);
      bp.push_back(z); bp.push_back(-z);
      if (dense_row && m.cont)
        for (int d = 0; d < 4; ++d) { bp.push_back(z + dd[d]); bp.push_back(-z + dd[d]); }
    }
  }
  if (!rule.cross) return;
  const UA<double>* lA[2] = {&mA.lo, &mA.up};
  const UA<double>* lB[2] = {&mB.lo, &mB.up};
  bool okA[2] = {!mA.cont && mA.lo.flag == 0, mA.up.flag == 0};
  bool okB[2] = {!mB.cont && mB.lo.flag == 0, mB.up.flag == 0};
  for (int ia = 0; ia < 2; ++ia) for (int ib = 0; ib < 2; ++ib) for (int is = 0; is < 2; ++is) {
    if (!(okA[ia] && okB[ib] && zhi > zlo)) continue;
    CrossF f;
    f.vn = &vn; f.uA = lA[ia]; f.uB = lB[ib]; f.s = is == 0 ? 1.0 : -1.0;
    double cz = illinois(f, zlo, zhi);
    if (std::isnan(cz)) continue;
    bp.push_back(cz);
    if (dense_row) for (int d = 0; d < 4; ++d) bp.push_back(cz + dc[d]);
  }
}

template <int M, int N> inline Vine<Dual<M> > gat(const Vine<Dual<N> >& v, const SeedMap& m) {
  Vine<Dual<M> > r;
  r.c12 = gat<M>(v.c12, m); r.c23 = gat<M>(v.c23, m); r.c13 = gat<M>(v.c13, m);
  return r;
}

// G at the nodes z and its LSE over the nodes inside each cell (zlo[q], zhi[q])
template <class T>
void cell_sums_t(const Vine<T>& vn, const Margin<T>& a, const Margin<T>& b,
                 const std::vector<double>& z, const std::vector<double>& lw,
                 const double* zlo, const double* zhi, int nq, const Rule& rule, T* cell) {
  std::vector<T> G(z.size());
  for (size_t j = 0; j < z.size(); ++j) G[j] = logG(vn, ua_const<T>(ua_z(z[j])), a, b, rule);
  for (int q = 0; q < nq; ++q) {
    LSE<T> acc;
    for (size_t j = 0; j < z.size(); ++j)
      if (z[j] > zlo[q] && z[j] < zhi[q]) acc.add(G[j], lw[j]);
    cell[q] = acc.result();
  }
}

inline void cell_sums(const Vine<double>& vn, const Margin<double>& a, const Margin<double>& b,
                      const std::vector<double>& z, const std::vector<double>& lw,
                      const double* zlo, const double* zhi, int nq, const Rule& rule,
                      double* cell) {
  cell_sums_t(vn, a, b, z, lw, zlo, zhi, nq, rule, cell);
}
template <int N>
void cell_sums(const Vine<Dual<N> >& vn, const Margin<Dual<N> >& a, const Margin<Dual<N> >& b,
               const std::vector<double>& z, const std::vector<double>& lw,
               const double* zlo, const double* zhi, int nq, const Rule& rule, Dual<N>* cell) {
  bool act[N] = {false};
  mark(vn.c12, act); mark(vn.c23, act); mark(vn.c13, act); mark(a, act); mark(b, act);
  SeedMap m = seed_map<N>(act);
  compact_call<N>(m, [&](auto tag) {
    typedef decltype(tag) S;
    constexpr int M = Traits<S>::n;
    std::vector<S> c(nq);
    cell_sums_t(gat<M>(vn, m), gat<M>(a, m), gat<M>(b, m), z, lw, zlo, zhi, nq, rule, &c[0]);
    for (int q = 0; q < nq; ++q) cell[q] = sca<N>(c[q], m);
  });
}

// K = 3 row with a discrete-type pivot: log PI(um_P, u_P; G) (.mcop_logl3_dpivot)
template <class T>
T logl3_dpivot(const Vine<T>& vn, const Margin<T>& a_, const Margin<T>& b_, const Margin<T>& p,
               const Rule& rule) {
  Margin<T> a = a_, b = b_;
  if (vn.c12.fam == F_T) { prep_t(a.lo, vn.c12.nu); prep_t(a.up, vn.c12.nu); }
  if (vn.c23.fam == F_T) { prep_t(b.lo, vn.c23.nu); prep_t(b.up, vn.c23.nu); }
  T zl = zs(p.lo), zu = zs(p.up);
  double zlo = std::max(val(zl), -8.3), zhi = std::min(val(zu), 8.3);
  bool dense_row = rule.dense < 0 ? (a.cont || b.cont) : rule.dense == 1;
  Vine<double> vv = vine_value(vn);
  Margin<double> av = margin_value(a), bv = margin_value(b);
  std::vector<double> bp, z, lw;
  pivot_breaks(vv, av, bv, zlo, zhi, dense_row, rule, bp);
  pi_nodes(zlo, zhi, bp, rule.maxw, rule.tail_one, rule.split, z, lw);
  if (z.empty()) return T(-INF);
  T res;
  cell_sums(vn, a, b, z, lw, &zlo, &zhi, 1, rule, &res);
  if (Traits<T>::n > 0 && std::isfinite(val(res))) {
    if (p.up.flag == 0 && val(zu) < 8.3) {
      double e = logG(vv, ua_z(zhi), av, bv, rule) + dnorm_log(zhi);
      res = res + chain(zu, 0.0, fm::fexp(e - val(res)));
    }
    if (p.lo.flag == 0 && val(zl) > -8.3) {
      double e = logG(vv, ua_z(zlo), av, bv, rule) + dnorm_log(zlo);
      res = res - chain(zl, 0.0, fm::fexp(e - val(res)));
    }
  }
  return res;
}

// The same for the nq pivot cells p[0..nq-1] of one node pair (q1, q2) with
// G shared (share_pivot = TRUE): one panel set on the union of the
// cells, with all their limits as break points and the crossing points
// searched once on the union; each cell sums the panels inside it.
template <class T>
void logl3_dpivot_shared(const Vine<T>& vn, const Margin<T>& a_, const Margin<T>& b_,
                         const Margin<T>* p, int nq, const Rule& rule, T* out) {
  Margin<T> a = a_, b = b_;
  if (vn.c12.fam == F_T) { prep_t(a.lo, vn.c12.nu); prep_t(a.up, vn.c12.nu); }
  if (vn.c23.fam == F_T) { prep_t(b.lo, vn.c23.nu); prep_t(b.up, vn.c23.nu); }
  std::vector<T> zl(nq), zu(nq);
  std::vector<double> zlo(nq), zhi(nq);
  double ulo = INF, uhi = -INF;
  for (int q = 0; q < nq; ++q) {
    zl[q] = zs(p[q].lo); zu[q] = zs(p[q].up);
    zlo[q] = std::max(val(zl[q]), -8.3);
    zhi[q] = std::min(val(zu[q]), 8.3);
    if (zhi[q] > zlo[q]) { ulo = std::min(ulo, zlo[q]); uhi = std::max(uhi, zhi[q]); }
  }
  if (!(uhi > ulo)) {
    for (int q = 0; q < nq; ++q) out[q] = T(-INF);
    return;
  }
  bool dense_row = rule.dense < 0 ? (a.cont || b.cont) : rule.dense == 1;
  Vine<double> vv = vine_value(vn);
  Margin<double> av = margin_value(a), bv = margin_value(b);
  std::vector<double> bp, z, lw;
  pivot_breaks(vv, av, bv, ulo, uhi, dense_row, rule, bp);
  for (int q = 0; q < nq; ++q) { bp.push_back(zlo[q]); bp.push_back(zhi[q]); }
  pi_nodes(ulo, uhi, bp, rule.maxw, rule.tail_one, rule.split, z, lw);
  std::vector<T> cell(nq);
  cell_sums(vn, a, b, z, lw, &zlo[0], &zhi[0], nq, rule, &cell[0]);
  for (int q = 0; q < nq; ++q) {
    if (!(zhi[q] > zlo[q])) { out[q] = T(-INF); continue; }
    T res = cell[q];
    if (Traits<T>::n > 0 && std::isfinite(val(res))) {
      if (p[q].up.flag == 0 && val(zu[q]) < 8.3) {
        double e = logG(vv, ua_z(zhi[q]), av, bv, rule) + dnorm_log(zhi[q]);
        res = res + chain(zu[q], 0.0, fm::fexp(e - val(res)));
      }
      if (p[q].lo.flag == 0 && val(zl[q]) > -8.3) {
        double e = logG(vv, ua_z(zlo[q]), av, bv, rule) + dnorm_log(zlo[q]);
        res = res - chain(zl[q], 0.0, fm::fexp(e - val(res)));
      }
    }
    out[q] = res;
  }
}

// Reflection of upper-tail cells for K = 3 rows with a discrete pivot (the
// analogue of the K = 2 reflection): when every copula of the
// vine is radially symmetric (Gaussian, t, Frank, independence), reflecting a
// subset of the margins (u -> 1 - u) leaves the probability unchanged with
// the sign of a pair parameter flipped when exactly one member of the pair is
// reflected (c12: A, P; c23: P, B; c13: A, B given P). Discrete margins whose
// cell lies in the upper half are reflected. It is applied only to rows whose
// unreflected value is below exp(REFLECT3_GATE), where the upper-tail
// h-functions lose their relative precision; other rows are unchanged.
static const double REFLECT3_GATE = -46.0;   // log(1e-20)

inline bool sym_fam(int f) { return f == F_GAUSS || f == F_T || f == F_FRANK || f == F_INDEP; }

template <class T>
bool logl3_reflected(const Vine<T>& vn, const Margin<T>& a_, const Margin<T>& b_,
                     const Margin<T>& p_, const Rule& rule, T& res) {
  if (!(sym_fam(vn.c12.fam) && sym_fam(vn.c23.fam) && sym_fam(vn.c13.fam))) return false;
  bool ra = !a_.cont && val(a_.lo.lu) >= LOG_HALF;
  bool rb = !b_.cont && val(b_.lo.lu) >= LOG_HALF;
  bool rp = !p_.cont && val(p_.lo.lu) >= LOG_HALF;
  if (!(ra || rb || rp)) return false;
  Margin<T> a = a_, b = b_, p = p_;
  if (ra) margin_reflect(a);
  if (rb) margin_reflect(b);
  if (rp) margin_reflect(p);
  Vine<T> v = vn;
  if (ra != rp && v.c12.fam != F_INDEP) v.c12.par = -v.c12.par;
  if (rp != rb && v.c23.fam != F_INDEP) v.c23.par = -v.c23.par;
  if (ra != rb && v.c13.fam != F_INDEP) v.c13.par = -v.c13.par;
  res = logl3_dpivot(v, a, b, p, rule);
  return true;
}

// K = 3 period contribution (D-vine with a pivot)
template <class T>
T logl3(const Vine<T>& vn, const Margin<T>& a, const Margin<T>& b, const Margin<T>& p,
        const Rule& rule, int& nfloor) {
  if (vn.c12.fam == F_INDEP && vn.c23.fam == F_INDEP && vn.c13.fam == F_INDEP)
    return apply_floor(logdens(a) + logdens(b) + logdens(p), nfloor);
  T out;
  if (p.cont) out = p.logf + logG(vn, p.up, a, b, rule);
  else {
    out = logl3_dpivot(vn, a, b, p, rule);
    if (rule.reflect3 && !(val(out) >= REFLECT3_GATE)) {
      T r;
      if (logl3_reflected(vn, a, b, p, rule, r) &&
          (std::isfinite(val(r)) || !std::isfinite(val(out)))) out = r;
    }
  }
  return apply_floor(out, nfloor);
}

}  // namespace mcop

#endif
