// ---------------------------------------------------------------------------
// Model B compiled code: entity likelihood, Gauss-Hermite quadrature
// (non-adaptive and adaptive with frozen nodes), analytic entity scores
// and the adaptive mode search.
//
// Local seeds of one period contribution (forward accumulation, dual.h), in
// the internal order of the outcomes (slot s = 0, 1, 2 for A, B, P; formula
// order for K <= 2):
//   3 s     eta_s
//   3 s + 1 log_sigma (gaussian, tobit), log_alpha (negbin), kappa_{y-1} (oprobit)
//   3 s + 2 kappa_y (oprobit)
//   3 K + j copula parameter j on the natural scale (K = 2: one; K = 3: tree1a,
//           tree1b, tree2), then nu.
// The chain rule to the link-scale parameters is applied per entity
// with the posterior weights of the nodes.
//
// Threads: the R math library (pnorm, qt, pt, ppois,
// pnbinom, ...) may call the R API (warnings), which is not allowed inside a
// parallel region. Each entity is therefore computed in three phases: (A) the
// margins of every row and node, serially (they use R's count distributions);
// (B) the period contributions from the margins, in parallel over rows and
// nodes (OpenMP, the `threads` setting); the kernel of phase B uses only the
// package's own numerics (mathfn.h) and records internal errors instead of
// calling R; (C) the quadrature sum and the scores, serially. The result does
// not depend on the number of threads.
// The mode search starts at z = 0 on every call (as the R reference), not
// at a cached mode; the cache belongs to the estimator.
// A random effect fixed at the boundary
// (sd_b_k = 0, its correlations 0) is removed from the quadrature. The
// quadrature runs over the D <= K active slots (internal order): Lambda is
// K x D, the nodes zhat and R_i are D-dimensional, and Q = nq^D.
// ---------------------------------------------------------------------------
#include <Rcpp.h>
#include <cstring>
#include <string>
#include "period.h"
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace mcop;

namespace {

struct Model {
  int K, D, N, n, Q, nq, ncop, nseed, p;
  bool re_none, want_grad, share_pivot;
  int threads;
  int nu_seed;                               // -1: nu carries no tangent
  std::vector<int> cop_seed;
  std::vector<int> start, mtype, J, order;  // order[s] = formula index of slot s
  NumericMatrix y, xb;                       // n x K, formula order
  std::vector<std::vector<double> > kappa;   // per outcome (formula order)
  std::vector<double> lanc;                  // log sigma / log alpha (formula order)
  std::vector<int> fam, rot;                 // per copula (K = 2: 1; K = 3: 3)
  std::vector<double> cpar;
  double nu;
  std::vector<double> Lam;                   // K x D (rows: internal slots), row-major
  std::vector<double> gx, glw;               // GH nodes, log weights
  NumericMatrix zhat;                        // N x D
  std::vector<double> Rarr;                  // D x D x N (column-major as in R)
  std::vector<double> logdet;
  Rule rule;
  // gradient
  std::vector<std::vector<int> > gidx;       // per outcome: par index of the coefficients
  std::vector<NumericMatrix> W;              // per outcome: n x p_k
  std::vector<int> aidx;                     // per outcome: log_sigma / log_alpha index
  std::vector<std::vector<int> > kidx;       // oprobit: par index of cut1, log_dcut...
  std::vector<NumericMatrix> kjac;           // oprobit: dkappa_j / dlink_m
  std::vector<int> reidx;
  std::vector<std::vector<double> > dLam;    // per RE parameter: K x D internal, row-major
  std::vector<int> copidx;
  std::vector<double> copfac;
  int nuidx;
  double nufac;
};

std::vector<int> ivec(SEXP x) { IntegerVector v(x); return std::vector<int>(v.begin(), v.end()); }
std::vector<double> dvec(SEXP x) { NumericVector v(x); return std::vector<double>(v.begin(), v.end()); }

Model read_model(List s, bool want_grad) {
  Model m;
  m.K = as<int>(s["K"]); m.N = as<int>(s["N"]); m.n = as<int>(s["n"]);
  m.start = ivec(s["start"]);
  m.mtype = ivec(s["mtype"]);
  m.J = ivec(s["J"]);
  m.order = ivec(s["order"]);
  m.y = as<NumericMatrix>(s["y"]);
  m.xb = as<NumericMatrix>(s["xb"]);
  List kap = s["kappa"];
  for (int k = 0; k < m.K; ++k) m.kappa.push_back(dvec(kap[k]));
  m.lanc = dvec(s["lanc"]);
  m.fam = ivec(s["fam"]); m.rot = ivec(s["rot"]); m.cpar = dvec(s["cpar"]);
  m.nu = as<double>(s["nu"]);
  m.ncop = m.K == 2 ? 1 : (m.K == 3 ? 3 : 0);
  m.nseed = 3 * m.K + (m.K >= 2 ? m.ncop + 1 : 0);
  m.Lam = dvec(s["Lambda"]);
  m.re_none = as<bool>(s["re_none"]);
  m.D = s.containsElementNamed("D") ? as<int>(s["D"]) : m.K;
  if (m.re_none) m.D = 0;
  if (m.D < 0 || m.D > m.K || (!m.re_none && (int) m.Lam.size() != m.K * m.D))
    stop("internal error: random-effect dimension and Lambda do not match.");
  m.gx = dvec(s["gh_x"]);
  m.glw = dvec(s["gh_logw"]);
  m.nq = (int) m.gx.size();
  m.Q = 1;
  if (!m.re_none) for (int k = 0; k < m.D; ++k) m.Q *= m.nq;
  m.zhat = as<NumericMatrix>(s["zhat"]);
  m.Rarr = dvec(s["R"]);
  m.logdet = dvec(s["logdet"]);
  if (!m.re_none && (m.zhat.ncol() != m.D || (int) m.Rarr.size() != m.D * m.D * m.N))
    stop("internal error: the adaptive nodes do not match the random-effect dimension.");
  // dimension checks: every array read below is indexed by
  // these sizes, so a stale or malformed object stops here
  if (!m.re_none && (m.zhat.nrow() != m.N || (int) m.logdet.size() != m.N))
    stop("internal error: the adaptive nodes do not match the number of entities.");
  if ((int) m.start.size() != m.N + 1 || m.start[0] != 0 || m.start[m.N] != m.n)
    stop("internal error: the entity row starts do not match the number of rows.");
  for (int i = 0; i < m.N; ++i)
    if (m.start[i + 1] < m.start[i]) stop("internal error: the entity row starts decrease.");
  if (m.y.nrow() != m.n || m.y.ncol() != m.K || m.xb.nrow() != m.n || m.xb.ncol() != m.K)
    stop("internal error: y and the fixed parts must be n x K.");
  if ((int) m.mtype.size() != m.K || (int) m.J.size() != m.K || (int) m.order.size() != m.K ||
      (int) m.lanc.size() != m.K || (int) m.kappa.size() != m.K)
    stop("internal error: the margin descriptions must have length K.");
  if ((int) m.fam.size() != m.ncop || (int) m.rot.size() != m.ncop ||
      (int) m.cpar.size() != m.ncop)
    stop("internal error: the copula descriptions do not match K.");
  if (m.glw.size() != m.gx.size() || m.gx.empty())
    stop("internal error: Gauss-Hermite nodes and weights differ in length.");
  List ru = s["rule"];
  m.rule.maxw = as<double>(ru["maxw"]);
  m.rule.tail_one = as<bool>(ru["tail_one"]);
  m.rule.cross = as<bool>(ru["cross"]);
  m.rule.dense = as<int>(ru["dense"]);
  m.rule.split = ru.containsElementNamed("split") ? as<int>(ru["split"]) : 1;
  m.want_grad = want_grad;
  m.share_pivot = as<bool>(s["share_pivot"]);
  m.threads = s.containsElementNamed("threads") ? as<int>(s["threads"]) : 1;
  if (m.threads < 1) m.threads = 1;
  m.p = 0;
  if (want_grad) {
    List g = s["grad"];
    m.p = as<int>(g["p"]);
    List gi = g["gidx"], Wl = g["W"], ki = g["kidx"], kj = g["kjac"], dl = g["dLam"];
    for (int k = 0; k < m.K; ++k) {
      m.gidx.push_back(ivec(gi[k]));
      m.W.push_back(as<NumericMatrix>(Wl[k]));
      m.kidx.push_back(ivec(ki[k]));
      m.kjac.push_back(as<NumericMatrix>(kj[k]));
    }
    m.aidx = ivec(g["aidx"]);
    m.reidx = ivec(g["reidx"]);
    for (int r = 0; r < dl.size(); ++r) m.dLam.push_back(dvec(dl[r]));
    m.copidx = ivec(g["copidx"]);
    m.copfac = dvec(g["copfac"]);
    m.nuidx = as<int>(g["nuidx"]);
    m.nufac = as<double>(g["nufac"]);
  }
  // seeds: during the mode search (no gradient) only the indices carry
  // tangents; nu and fixed copula parameters never need one
  m.nu_seed = (want_grad && m.nuidx >= 0) ? 3 * m.K + m.ncop : -1;
  for (int j = 0; j < m.ncop; ++j)
    m.cop_seed.push_back((want_grad && m.copidx[j] >= 0) ? 3 * m.K + j : -1);
  return m;
}

// margin of slot s in row t at index eta_k (k = formula index of the slot)
template <class T>
Margin<T> slot_margin(const Model& m, int t, int s, double eta_k) {
  int k = m.order[s];
  double y = m.y(t, k);
  T e = seed<T>(eta_k, 3 * s);
  T la(0.0), kl(0.0), ku(0.0);
  int ty = m.mtype[k];
  int sa = m.want_grad ? 3 * s + 1 : -1, sb = m.want_grad ? 3 * s + 2 : -1;
  if (ty == M_GAUSS || ty == M_TOBIT || ty == M_NEGBIN) la = seed<T>(m.lanc[k], sa);
  if (ty == M_OPROBIT) {
    int yi = (int) y;
    const std::vector<double>& kp = m.kappa[k];
    if (yi > 1) kl = seed<T>(kp[yi - 2], sa);
    if (yi < m.J[k]) ku = seed<T>(kp[yi - 1], sb);
  }
  return margin(ty, y, e, la, kl, ku, m.J[k]);
}

template <class T>
Vine<T> make_vine(const Model& m) {
  Vine<T> vn;
  T nu = seed<T>(m.nu, m.nu_seed);
  Cop<T>* cs[3] = {&vn.c12, &vn.c23, &vn.c13};
  for (int j = 0; j < 3; ++j) {
    cs[j]->fam = m.fam[j]; cs[j]->rot = m.rot[j];
    cs[j]->par = seed<T>(m.cpar[j], m.cop_seed[j]);
    cs[j]->nu = nu;
  }
  vn.c13.nu = nu + 1.0;
  return vn;
}

// margins of row t given the indices eta (formula order), in slot order
template <class T>
void row_margins(const Model& m, int t, const double* eta, Margin<T>* mg) {
  for (int s = 0; s < m.K; ++s) mg[s] = slot_margin<T>(m, t, s, eta[m.order[s]]);
}

// log l of a row from its margins: copula kernel only (no R API; runs on
// the threads of phase B)
template <class T>
T row_kernel(const Model& m, const Margin<T>* mg, int& nfloor, RectCache* caches = 0) {
  const int K = m.K;
  if (K == 1) return apply_floor(logdens(mg[0]), nfloor);
  if (K == 2) {
    Cop<T> c;
    c.fam = m.fam[0]; c.rot = m.rot[0];
    c.par = seed<T>(m.cpar[0], m.cop_seed[0]);
    c.nu = seed<T>(m.nu, m.nu_seed);
    return logl2(c, mg[0], mg[1], m.rule, nfloor, caches);
  }
  return logl3(make_vine<T>(m), mg[0], mg[1], mg[2], m.rule, nfloor);
}

// log l of row t given the indices eta (formula order)
template <class T>
T row_logl(const Model& m, int t, const double* eta, int& nfloor) {
  Margin<T> mg[3];
  row_margins(m, t, eta, mg);
  return row_kernel(m, mg, nfloor);
}

// K = 3: is the pivot of row t of discrete type?
bool pivot_discrete(const Model& m, int t) {
  int k = m.order[2], ty = m.mtype[k];
  if (ty == M_GAUSS) return false;
  if (ty == M_TOBIT) return m.y(t, k) <= 0;
  return true;
}

template <class T> inline void tangent(const T&, double*, int) {}
template <int N> inline void tangent(const Dual<N>& x, double* out, int n) {
  for (int i = 0; i < n; ++i) out[i] = x.d[i];
}

// node q of entity i: z (the D active coordinates) and the formula-order
// effects b
void node(const Model& m, int i, int q, double* x, double* z, double* b) {
  const int K = m.K, D = m.D;
  int r = q;
  for (int k = 0; k < D; ++k) { x[k] = m.gx[r % m.nq]; r /= m.nq; }
  for (int a = 0; a < D; ++a) {
    double rx = 0;
    for (int c = 0; c <= a; ++c) rx += m.Rarr[a + D * c + D * D * i] * x[c];
    z[a] = m.zhat(i, a) + M_SQRT2 * rx;
  }
  for (int s = 0; s < K; ++s) {
    double bi = 0;
    for (int c = 0; c < D; ++c) bi += z[c] * m.Lam[s * D + c];
    b[m.order[s]] = bi;
  }
}

double node_logw(const Model& m, int q) {
  double lw = 0;
  int r = q;
  for (int k = 0; k < m.D; ++k) { lw += m.glw[r % m.nq]; r /= m.nq; }
  return lw;
}

// Work arrays of one entity, reused across entities.
template <class T>
struct Work {
  std::vector<Margin<T> > ma, mb, pm, mg;
  std::vector<T> shared, ll;
  std::vector<double> sxz;
};

// Run f(k) for k = 0..n-1 on `threads` threads (phase B). f must not call
// the R API; an exception or a kernel error is recorded and raised after
// the region.
// The message of an exception raised in a task (for example Rcpp::stop()
// from kernel_error() when the region runs on one thread) is kept: the first
// one is copied under a critical section and raised after the region.
inline void record_task_error(bool& exc, char* buf, size_t len, const char* what) {
#ifdef _OPENMP
#pragma omp critical(mcop_task_error)
#endif
  {
    if (!exc) {
      std::strncpy(buf, what, len - 1);
      buf[len - 1] = 0;
      exc = true;
    }
  }
}

template <class F>
void run_tasks(int n, int threads, F&& f) {
  kernel_error_msg() = 0;
  char exc_buf[512];
  exc_buf[0] = 0;
  bool exc = false;
#ifdef _OPENMP
  int nth = std::min(threads, std::max(n, 1));
#pragma omp parallel for schedule(dynamic, 1) num_threads(nth) if (nth > 1)
#endif
  for (int k = 0; k < n; ++k) {
    try {
      f(k);
    } catch (std::exception& e) {
      record_task_error(exc, exc_buf, sizeof(exc_buf), e.what());
    } catch (...) {
      record_task_error(exc, exc_buf, sizeof(exc_buf),
                        "internal error in a parallel task of the likelihood.");
    }
  }
  const char* msg = kernel_error_msg();
  kernel_error_msg() = 0;
  if (msg) stop(msg);
  if (exc) stop(std::string(exc_buf));
}

// log L_i and (optionally) the score row of entity i
template <class T>
double entity(const Model& m, int i, int& nfloor, double* score, Work<T>& w) {
  const int K = m.K, D = m.D, ns = m.nseed;
  const int t0 = m.start[i], t1 = m.start[i + 1], Ti = t1 - t0;
  const int Q = m.Q;
  const bool grad = Traits<T>::n > 0;
  std::vector<double> term(Q), tang, zq(grad ? Q * D : 0);
  if (grad) tang.assign((size_t) Q * Ti * ns, 0.0);
  double x[3], z[3], b[3], eta[3];
  // K = 3, discrete pivot: one shared pivot integral per row and node pair
  // (q1, q2) for the nq nodes of the pivot's random effect; it
  // needs all three random effects in the quadrature (D = 3)
  const bool share = m.share_pivot && K == 3 && D == 3 && !m.re_none &&
    !(m.fam[0] == F_INDEP && m.fam[1] == F_INDEP && m.fam[2] == F_INDEP);
  std::vector<char> disc(Ti, 0);
  bool any = false;
  if (share) {
    for (int tt = 0; tt < Ti; ++tt) {
      disc[tt] = pivot_discrete(m, t0 + tt);
      any = any || disc[tt];
    }
  }
  const int nq = m.nq, nq2 = nq * nq;
  const int n1 = (share && any) ? nq2 * Ti : 0;
  // ---- phase A: margins (serial) ----
  if (n1 > 0) {
    w.shared.assign((size_t) Ti * Q, T(0.0));
    w.ma.resize(n1); w.mb.resize(n1); w.pm.resize((size_t) n1 * nq);
    std::vector<double> bP(nq);
    for (int q12 = 0; q12 < nq2; ++q12) {
      double bA = 0, bB = 0;
      for (int q3 = 0; q3 < nq; ++q3) {
        node(m, i, q12 + nq2 * q3, x, z, b);
        bA = b[m.order[0]]; bB = b[m.order[1]]; bP[q3] = b[m.order[2]];
      }
      for (int tt = 0; tt < Ti; ++tt) {
        if (!disc[tt]) continue;
        int t = t0 + tt, k = q12 * Ti + tt;
        w.ma[k] = slot_margin<T>(m, t, 0, m.xb(t, m.order[0]) + bA);
        w.mb[k] = slot_margin<T>(m, t, 1, m.xb(t, m.order[1]) + bB);
        for (int q3 = 0; q3 < nq; ++q3)
          w.pm[(size_t) k * nq + q3] = slot_margin<T>(m, t, 2, m.xb(t, m.order[2]) + bP[q3]);
      }
    }
  }
  w.mg.resize((size_t) Q * Ti * K);
  w.ll.assign((size_t) Q * Ti, T(0.0));
  w.sxz.assign((size_t) 2 * Q, 0.0);
  for (int q = 0; q < Q; ++q) {
    double sx2 = 0, sz2 = 0;
    if (m.re_none) {
      for (int k = 0; k < K; ++k) { x[k] = 0; z[k] = 0; b[k] = 0; }
    } else {
      node(m, i, q, x, z, b);
      for (int k = 0; k < D; ++k) { sx2 += x[k] * x[k]; sz2 += z[k] * z[k]; }
    }
    w.sxz[2 * q] = sx2; w.sxz[2 * q + 1] = sz2;
    if (grad) for (int k = 0; k < D; ++k) zq[q * D + k] = z[k];
    for (int t = t0; t < t1; ++t) {
      if (n1 > 0 && disc[t - t0]) continue;
      for (int k = 0; k < K; ++k) eta[k] = m.xb(t, k) + b[k];
      row_margins<T>(m, t, eta, &w.mg[((size_t) q * Ti + (t - t0)) * K]);
    }
  }
  // ---- phase B: period contributions from the margins (threads) ----
  // K = 2 t copula: the rows at the nq nodes q = q1 + nq q2 of one q1 form
  // one task and share their rectangle caches (RectCache, src/period.h)
  const bool grp = K == 2 && D == 2 && m.fam[0] == F_T && !m.re_none && Q > 1;
  const int n2 = grp ? nq * Ti : Q * Ti;
  // floored pieces per node row (q, t): counted below only for the nodes that
  // carry weight (every task writes its own elements)
  std::vector<int> nf_row((size_t) Q * Ti, 0);
  Vine<T> vn;
  if (n1 > 0) vn = make_vine<T>(m);
  run_tasks(n1 + n2, m.threads, [&](int k) {
    if (k < n1) {
      int tt = k % Ti, q12 = k / Ti;
      if (disc[tt]) {
        std::vector<T> res(nq);
        logl3_dpivot_shared(vn, w.ma[k], w.mb[k], &w.pm[(size_t) k * nq], nq, m.rule, &res[0]);
        for (int q3 = 0; q3 < nq; ++q3) {
          int f = 0;
          w.shared[(size_t) tt * Q + q12 + nq2 * q3] = apply_floor(res[q3], f);
          nf_row[(size_t) (q12 + nq2 * q3) * Ti + tt] = f;
        }
      }
    } else if (grp) {
      int r = k - n1, tt = r % Ti, q1 = r / Ti;
      RectCache rc[2];
      for (int q2 = 0; q2 < nq; ++q2) {
        size_t rq = (size_t) (q1 + nq * q2) * Ti + tt;
        int f = 0;
        w.ll[rq] = row_kernel<T>(m, &w.mg[rq * K], f, rc);
        nf_row[rq] = f;
      }
    } else {
      int r = k - n1, tt = r % Ti;
      if (!(n1 > 0 && disc[tt])) {
        int f = 0;
        w.ll[r] = row_kernel<T>(m, &w.mg[(size_t) r * K], f);
        nf_row[r] = f;
      }
    }
  });
  // ---- phase C: quadrature sum (serial) ----
  for (int q = 0; q < Q; ++q) {
    double S = 0;
    for (int t = t0; t < t1; ++t) {
      const T& ll = (n1 > 0 && disc[t - t0]) ? w.shared[(size_t) (t - t0) * Q + q] :
        w.ll[(size_t) q * Ti + (t - t0)];
      if (std::isnan(val(ll))) stop("NaN in a period contribution.");
      S += val(ll);
      if (grad) tangent(ll, &tang[((size_t) q * Ti + (t - t0)) * ns], ns);
    }
    term[q] = m.re_none ? S : node_logw(m, q) + w.sxz[2 * q] + S - w.sxz[2 * q + 1] / 2;
  }
  double mx = -INF;
  for (int q = 0; q < Q; ++q) if (term[q] > mx) mx = term[q];
  double lse;
  if (m.re_none) lse = term[0];
  else {
    double mf = std::isfinite(mx) ? mx : 0.0, acc = 0;
    for (int q = 0; q < Q; ++q) acc += fm::fexp(term[q] - mf);
    lse = mf + fm::flog(acc);
  }
  double out = m.re_none ? lse : -(D / 2.0) * fm::flog(M_PI) + m.logdet[i] + lse;
  // the count of floored contributions: a node below the share 1e-12 of the
  // entity's quadrature sum cannot move log L_i by more than about 1e-12
  // (a floored value is an upper bound of the true one), so its floored
  // pieces are not counted; without the rule the count grew with nq
  for (int q = 0; q < Q; ++q) {
    int nfq = 0;
    for (int tt = 0; tt < Ti; ++tt) nfq += nf_row[(size_t) q * Ti + tt];
    if (nfq > 0 && (m.re_none || !std::isfinite(lse) || term[q] - lse > LOG_FLOOR_SHARE))
      nfloor += nfq;
  }
  if (!grad) return out;
  // ---- scores ----
  std::vector<double> Ebar((size_t) Ti * K, 0.0);
  for (int q = 0; q < Q; ++q) {
    double wq = m.re_none ? 1.0 : fm::fexp(term[q] - lse);
    if (wq == 0 || !std::isfinite(lse)) continue;
    double Esum[3] = {0, 0, 0};
    for (int tt = 0; tt < Ti; ++tt) {
      const double* d = &tang[((size_t) q * Ti + tt) * ns];
      int t = t0 + tt;
      for (int s = 0; s < K; ++s) {
        int k = m.order[s];
        Ebar[tt * K + s] += wq * d[3 * s];
        Esum[s] += d[3 * s];
        int ty = m.mtype[k];
        if (ty == M_GAUSS || ty == M_TOBIT || ty == M_NEGBIN) {
          if (m.aidx[k] >= 0) score[m.aidx[k]] += wq * d[3 * s + 1];
        } else if (ty == M_OPROBIT) {
          int yi = (int) m.y(t, k);
          const NumericMatrix& Jk = m.kjac[k];
          const std::vector<int>& ix = m.kidx[k];
          for (size_t c = 0; c < ix.size(); ++c) {
            double g = 0;
            if (yi > 1) g += d[3 * s + 1] * Jk(yi - 2, c);
            if (yi < m.J[k]) g += d[3 * s + 2] * Jk(yi - 1, c);
            score[ix[c]] += wq * g;
          }
        }
      }
      if (K >= 2) {
        for (int j = 0; j < m.ncop; ++j)
          if (m.copidx[j] >= 0) score[m.copidx[j]] += wq * d[3 * K + j] * m.copfac[j];
        if (m.nuidx >= 0) score[m.nuidx] += wq * d[3 * K + m.ncop] * m.nufac;
      }
    }
    // random-effect parameters: d eta_s / d lambda = (dLambda z)_s
    for (size_t r = 0; r < m.reidx.size(); ++r) {
      const std::vector<double>& dL = m.dLam[r];
      double g = 0;
      for (int s = 0; s < K; ++s) {
        double db = 0;
        for (int c = 0; c < D; ++c) db += dL[s * D + c] * zq[q * D + c];
        g += db * Esum[s];
      }
      score[m.reidx[r]] += wq * g;
    }
  }
  for (int s = 0; s < K; ++s) {
    int k = m.order[s];
    const NumericMatrix& Wk = m.W[k];
    const std::vector<int>& gi = m.gidx[k];
    for (size_t j = 0; j < gi.size(); ++j) {
      double g = 0;
      for (int tt = 0; tt < Ti; ++tt) g += Ebar[tt * K + s] * Wk(t0 + tt, j);
      score[gi[j]] += g;
    }
  }
  return out;
}

template <class T>
List loglik_run(const Model& m) {
  NumericVector ll(m.N);
  NumericMatrix sc(m.want_grad ? m.N : 0, m.want_grad ? m.p : 0);
  std::vector<double> srow(m.p);
  int nfloor = 0;
  Work<T> w;
  for (int i = 0; i < m.N; ++i) {
    if (i % 16 == 0) checkUserInterrupt();
    std::fill(srow.begin(), srow.end(), 0.0);
    ll[i] = entity<T>(m, i, nfloor, m.want_grad ? &srow[0] : (double*) 0, w);
    if (m.want_grad) for (int j = 0; j < m.p; ++j) sc(i, j) = srow[j];
  }
  return List::create(_["ll_i"] = ll, _["n_floor"] = nfloor, _["scores"] = sc);
}

// ---- adaptive quadrature: mode search ------------------------------------------------------

// g_i(z) = sum_t log l_it(Lambda z) - z'z/2 and its gradient in z
template <class T>
double gfun(const Model& m, int i, const double* z, double* grad, int* nfl = 0) {
  const int K = m.K, D = m.D;
  double b[3], eta[3];
  for (int s = 0; s < K; ++s) {
    double bi = 0;
    for (int c = 0; c < D; ++c) bi += z[c] * m.Lam[s * D + c];
    b[m.order[s]] = bi;
  }
  double S = 0, E[3] = {0, 0, 0};
  int nf = 0;
  std::vector<double> d(m.nseed);
  for (int t = m.start[i]; t < m.start[i + 1]; ++t) {
    for (int k = 0; k < K; ++k) eta[k] = m.xb(t, k) + b[k];
    T ll = row_logl<T>(m, t, eta, nf);
    S += val(ll);
    if (grad) {
      tangent(ll, &d[0], m.nseed);
      for (int s = 0; s < K; ++s) E[s] += d[3 * s];
    }
  }
  double zz = 0;
  for (int k = 0; k < D; ++k) zz += z[k] * z[k];
  if (grad) {
    for (int c = 0; c < D; ++c) {
      double g = 0;
      for (int s = 0; s < K; ++s) g += m.Lam[s * D + c] * E[s];
      grad[c] = g - z[c];
    }
  }
  if (nfl) *nfl = nf;
  return S - zz / 2;
}

// Floored start of the mode search (seen with large counts): a period
// contribution at the floor 1e-300 is a constant, so that at a start z = 0
// inside the floored region the gradient of g_i is exactly -z = 0 and the
// mode search stopped there, with R_i = I, while the mass of the integrand
// was in a narrow peak elsewhere (a firm with counts in the thousands in a
// panel with median 20: the nodes missed the peak, the log-likelihood moved
// by 12 with the number of nodes and no start converged). When a period
// contribution of the entity is floored at z = 0, the search starts at the
// best point of a grid search instead: one coordinate at a time, over
// [-37, 37] in steps of 0.5 (beyond |z| = 37.2 the normal density of z is
// itself below the floor), the others held at their best values, for at
// most three rounds over the coordinates; then the same with steps of 0.05
// over +/- 0.5 around the best point, two rounds. A point replaces the best
// one only if its value is strictly higher. Entities without a floored
// contribution at z = 0 are not touched (the start is z = 0, as before).
inline void floored_start(const Model& m, int i, std::vector<double>& z) {
  const int D = m.D;
  int nf0 = 0;
  std::vector<double> zb(D, 0.0), zc(D, 0.0);
  double v0 = gfun<double>(m, i, &zb[0], (double*) 0, &nf0);
  if (nf0 <= 0) return;
  double vb = std::isfinite(v0) ? v0 : -INF;
  for (int level = 0; level < 2; ++level) {
    const double st = level == 0 ? 0.5 : 0.05;
    const int hf = level == 0 ? 74 : 10;
    const int rounds = level == 0 ? 3 : 2;
    for (int r = 0; r < rounds; ++r) {
      bool moved = false;
      for (int d = 0; d < D; ++d) {
        const double ctr = level == 0 ? 0.0 : zb[d];
        zc = zb;
        double best = zb[d];
        for (int k = -hf; k <= hf; ++k) {
          zc[d] = ctr + st * k;
          double vc = gfun<double>(m, i, &zc[0], (double*) 0);
          if (std::isfinite(vc) && vc > vb) { vb = vc; best = zc[d]; moved = true; }
        }
        zb[d] = best;
      }
      if (!moved) break;
    }
  }
  z = zb;
}

// Cholesky of a K x K symmetric matrix (row-major); false if not positive definite
bool chol(const double* A, double* L, int K) {
  for (int i = 0; i < K * K; ++i) L[i] = 0;
  for (int j = 0; j < K; ++j) {
    double s = A[j * K + j];
    for (int k = 0; k < j; ++k) s -= L[j * K + k] * L[j * K + k];
    if (!(s > 0) || !std::isfinite(s)) return false;
    L[j * K + j] = std::sqrt(s);
    for (int i = j + 1; i < K; ++i) {
      double t = A[i * K + j];
      for (int k = 0; k < j; ++k) t -= L[i * K + k] * L[j * K + k];
      L[i * K + j] = t / L[j * K + j];
    }
  }
  return true;
}

// solve A x = b with A = L L'
void chol_solve(const double* L, const double* b, double* x, int K) {
  double y[3];
  for (int i = 0; i < K; ++i) {
    double s = b[i];
    for (int k = 0; k < i; ++k) s -= L[i * K + k] * y[k];
    y[i] = s / L[i * K + i];
  }
  for (int i = K - 1; i >= 0; --i) {
    double s = y[i];
    for (int k = i + 1; k < K; ++k) s -= L[k * K + i] * x[k];
    x[i] = s / L[i * K + i];
  }
}

template <class T>
List adapt_run(const Model& m, double hstep, int maxit, double tol) {
  const int K = m.D, N = m.N;  // the search runs over the D active coordinates
  NumericMatrix Z(N, K);
  NumericVector Rout(K * K * N), logdet(N);
  if (K == 0) {  // every random effect at the boundary: nothing to adapt
    Rout.attr("dim") = IntegerVector::create(0, 0, N);
    return List::create(_["zhat"] = Z, _["R"] = Rout, _["logdet"] = logdet,
                        _["n_fallback"] = 0, _["iterations"] = 0);
  }
  int nfb = 0, itmax = 0;
  std::vector<double> g(K), gp(K), gm(K), H(K * K), Hn(K * K), L(K * K), st(K), zc(K), zp(K);
  for (int i = 0; i < N; ++i) {
    if (i % 16 == 0) checkUserInterrupt();
    std::vector<double> z(K, 0.0);
    floored_start(m, i, z);  // z = 0 unless a contribution is floored there
    bool final = false;
    int it = 0;
    while (true) {
      double g0 = gfun<T>(m, i, &z[0], &g[0]);
      // Hessian: central differences of the analytic gradient
      for (int j = 0; j < K; ++j) {
        zp = z; zp[j] += hstep; gfun<T>(m, i, &zp[0], &gp[0]);
        zp = z; zp[j] -= hstep; gfun<T>(m, i, &zp[0], &gm[0]);
        for (int k = 0; k < K; ++k) H[k * K + j] = (gp[k] - gm[k]) / (2 * hstep);
      }
      for (int a = 0; a < K; ++a) for (int c = 0; c < a; ++c) {
        double v = (H[a * K + c] + H[c * K + a]) / 2;
        H[a * K + c] = v; H[c * K + a] = v;
      }
      for (int a = 0; a < K * K; ++a) Hn[a] = -H[a];
      double gmax = 0;
      for (int k = 0; k < K; ++k) gmax = std::max(gmax, std::fabs(g[k]));
      if (gmax < tol || final || it >= maxit) break;
      ++it;
      bool ok = chol(&Hn[0], &L[0], K);
      if (ok) {
        chol_solve(&L[0], &g[0], &st[0], K);
        for (int k = 0; k < K; ++k) if (!std::isfinite(st[k])) ok = false;
      }
      if (!ok) for (int k = 0; k < K; ++k) st[k] = g[k] * 0.1;
      double lam = 1;
      bool acc = false;
      for (int hv = 0; hv <= 10; ++hv) {
        for (int k = 0; k < K; ++k) zc[k] = z[k] + lam * st[k];
        double gc = gfun<double>(m, i, &zc[0], (double*) 0);
        if (std::isfinite(gc) && gc >= g0 - 1e-12) { z = zc; acc = true; break; }
        lam /= 2;
      }
      if (!acc) final = true;
      double smax = 0;
      for (int k = 0; k < K; ++k) smax = std::max(smax, std::fabs(st[k]));
      if (smax < 1e-10) final = true;
    }
    itmax = std::max(itmax, it);
    // R_i R_i' = Hn^{-1}
    bool ok = chol(&Hn[0], &L[0], K);
    std::vector<double> Hi(K * K), Ri(K * K, 0.0);
    if (ok) {
      double e[3], col[3];
      for (int c = 0; c < K; ++c) {
        for (int k = 0; k < K; ++k) e[k] = k == c ? 1.0 : 0.0;
        chol_solve(&L[0], e, col, K);
        for (int k = 0; k < K; ++k) Hi[k * K + c] = col[k];
      }
      for (int a = 0; a < K; ++a) for (int c = 0; c < a; ++c) {
        double v = (Hi[a * K + c] + Hi[c * K + a]) / 2;
        Hi[a * K + c] = v; Hi[c * K + a] = v;
      }
      ok = chol(&Hi[0], &Ri[0], K);
      for (int k = 0; k < K; ++k) if (!std::isfinite(z[k])) ok = false;
    }
    if (!ok) {
      for (int k = 0; k < K; ++k) z[k] = 0;
      for (int a = 0; a < K * K; ++a) Ri[a] = 0;
      for (int k = 0; k < K; ++k) Ri[k * K + k] = 1;
      ++nfb;
    }
    double ld = 0;
    for (int k = 0; k < K; ++k) {
      Z(i, k) = z[k];
      ld += fm::flog(std::fabs(Ri[k * K + k]));
      for (int c = 0; c < K; ++c) Rout[k + K * c + K * K * i] = Ri[k * K + c];
    }
    logdet[i] = ld;
  }
  Rout.attr("dim") = IntegerVector::create(K, K, N);
  return List::create(_["zhat"] = Z, _["R"] = Rout, _["logdet"] = logdet,
                      _["n_fallback"] = nfb, _["iterations"] = itmax);
}

}  // namespace

// [[Rcpp::export(.mcop_loglik_cpp)]]
List mcop_loglik_cpp(List spec, bool gradient) {
  Model m = read_model(spec, gradient);
  if (!gradient) return loglik_run<double>(m);
  switch (m.K) {
  case 1: return loglik_run<Dual<3> >(m);
  case 2: return loglik_run<Dual<8> >(m);
  default: return loglik_run<Dual<13> >(m);
  }
}

// [[Rcpp::export(.mcop_adapt_cpp)]]
List mcop_adapt_cpp(List spec, double h, int maxit, double tol) {
  Model m = read_model(spec, false);
  switch (m.K) {
  case 1: return adapt_run<Dual<3> >(m, h, maxit, tol);
  case 2: return adapt_run<Dual<8> >(m, h, maxit, tol);
  default: return adapt_run<Dual<13> >(m, h, maxit, tol);
  }
}

// Kernel test hook: values of C, h12, h21 and log c at interior or boundary
// arguments given as (lu, ls, flag) (as .mcop_kernel() in R).
// [[Rcpp::export(.mcop_kernel_cpp)]]
NumericMatrix mcop_kernel_cpp(int fam, int rot, NumericVector par, double nu,
                              NumericVector lu1, NumericVector ls1, IntegerVector f1,
                              NumericVector lu2, NumericVector ls2, IntegerVector f2) {
  int n = lu1.size();
  NumericMatrix out(n, 6);
  for (int i = 0; i < n; ++i) {
    Cop<double> c;
    c.fam = fam; c.rot = rot; c.par = par[par.size() == 1 ? 0 : i]; c.nu = nu;
    UA<double> a1 = mk_ua(lu1[i], ls1[i], f1[i]), a2 = mk_ua(lu2[i], ls2[i], f2[i]);
    out(i, 0) = fam == F_T ? NA_REAL : cop_C(c, a1, a2);
    if (a2.flag == 0) {
      UA<double> h = cop_h12(c, a1, a2);
      out(i, 1) = h.lu; out(i, 2) = h.ls;
    } else { out(i, 1) = NA_REAL; out(i, 2) = NA_REAL; }
    if (a1.flag == 0) {
      UA<double> h = cop_h21(c, a1, a2);
      out(i, 3) = h.lu; out(i, 4) = h.ls;
    } else { out(i, 3) = NA_REAL; out(i, 4) = NA_REAL; }
    out(i, 5) = (a1.flag == 0 && a2.flag == 0) ? cop_logc(c, a1, a2) : NA_REAL;
  }
  return out;
}

// Rectangle test hook: log P(U1 in (lo1, up1], U2 in (lo2, up2]) with the
// small-rectangle guard (value only); limits as (lu, ls, flag) columns.
// [[Rcpp::export(.mcop_rect_cpp)]]
NumericVector mcop_rect_cpp(int fam, int rot, NumericVector par, double nu,
                            NumericMatrix lo1, NumericMatrix up1, NumericMatrix lo2,
                            NumericMatrix up2, double maxw, bool tail_one) {
  int n = lo1.nrow();
  NumericVector out(n);
  Rule rule;
  rule.maxw = maxw; rule.tail_one = tail_one; rule.cross = true; rule.dense = 1;
  for (int i = 0; i < n; ++i) {
    Cop<double> c;
    c.fam = fam; c.rot = rot; c.par = par[par.size() == 1 ? 0 : i]; c.nu = nu;
    UA<double> a[4];
    NumericMatrix* M[4] = {&lo1, &up1, &lo2, &up2};
    for (int j = 0; j < 4; ++j)
      a[j] = mk_ua((*M[j])(i, 0), (*M[j])(i, 1), (int) (*M[j])(i, 2));
    out[i] = logrect(c, a[0], a[1], a[2], a[3], rule);
  }
  return out;
}

// K = 3 period contributions of rows whose three margins are all of discrete
// type (cells (lo, up] given as (lu, ls, flag, z) columns, in slot order A, B,
// P), value only: logl3() of the likelihood, used by joint_prob() for events
// on all three outcomes (.mcop_jp_rows). fam, rot, par, nu: tree1a, tree1b,
// tree2 (natural scale; nu of the tree-2 pair as given). Rows run on
// `threads` threads (the kernel calls no R API).
// [[Rcpp::export(.mcop_logl3_rows_cpp)]]
NumericVector mcop_logl3_rows_cpp(IntegerVector fam, IntegerVector rot, NumericVector par,
                                  NumericVector nu, NumericMatrix loA, NumericMatrix upA,
                                  NumericMatrix loB, NumericMatrix upB, NumericMatrix loP,
                                  NumericMatrix upP, List rule, int threads) {
  int n = loA.nrow();
  NumericVector out(n);
  Rule ru;
  ru.maxw = as<double>(rule["maxw"]);
  ru.tail_one = as<bool>(rule["tail_one"]);
  ru.cross = as<bool>(rule["cross"]);
  ru.dense = as<int>(rule["dense"]);
  ru.split = rule.containsElementNamed("split") ? as<int>(rule["split"]) : 1;
  // every cell matrix has n rows and the columns (lu, ls, flag, z): checked
  // before the parallel region, which must not call the R API
  const NumericMatrix* chk[6] = {&loA, &upA, &loB, &upB, &loP, &upP};
  for (int j = 0; j < 6; ++j)
    if (chk[j]->nrow() != n || chk[j]->ncol() < 4)
      stop("internal error: the cell matrices must be n x 4.");
  if (fam.size() < 3 || rot.size() < 3 || par.size() < 3 || nu.size() < 3)
    stop("internal error: three pair copulas are needed.");
  Vine<double> vn;
  Cop<double>* cs[3] = {&vn.c12, &vn.c23, &vn.c13};
  for (int j = 0; j < 3; ++j) {
    cs[j]->fam = fam[j]; cs[j]->rot = rot[j]; cs[j]->par = par[j]; cs[j]->nu = nu[j];
  }
  const NumericMatrix* M[6] = {&loA, &upA, &loB, &upB, &loP, &upP};
  std::vector<double> res(n);
  run_tasks(n, threads, [&](int i) {
    UA<double> a[6];
    for (int j = 0; j < 6; ++j) {
      const NumericMatrix& X = *M[j];
      a[j] = mk_ua(X(i, 0), X(i, 1), (int) X(i, 2));
      set_z(a[j], X(i, 3));
    }
    Margin<double> mg[3];
    for (int s = 0; s < 3; ++s) {
      mg[s].cont = false;
      mg[s].lo = a[2 * s];
      mg[s].up = a[2 * s + 1];
      mg[s].logf = NaN;
      mg[s].logp = logcell(mg[s].lo, mg[s].up);
    }
    int nf = 0;
    res[i] = logl3(vn, mg[0], mg[1], mg[2], ru, nf);
  });
  for (int i = 0; i < n; ++i) out[i] = res[i];
  return out;
}

// Test hook of the package's own numerics (src/mathfn.h) next to R's:
// columns (own, R) for x; which = 0 exp, 1 log, 2 log1p, 3 expm1,
// 4 log pnorm, 5 pnorm, 6 qnorm (log p), 7 lgamma, 8 digamma, 9 log pt
// (lower), 10 qt (log p, lower), 11 log dt.
// [[Rcpp::export(.mcop_mathfn_cpp)]]
NumericMatrix mcop_mathfn_cpp(int which, NumericVector x, double df) {
  int n = x.size();
  NumericMatrix out(n, 2);
  for (int i = 0; i < n; ++i) {
    double v = x[i], a = NA_REAL, b = NA_REAL;
    switch (which) {
    case 0: a = fm::fexp(v); b = std::exp(v); break;
    case 1: a = fm::flog(v); b = std::log(v); break;
    case 2: a = fm::flog1p(v); b = std::log1p(v); break;
    case 3: a = fm::fexpm1(v); b = std::expm1(v); break;
    case 4: a = fm::pnorm_log(v); b = R::pnorm(v, 0, 1, 1, 1); break;
    case 5: a = fm::pnorm_lo(v); b = R::pnorm(v, 0, 1, 1, 0); break;
    case 6: a = fm::qnorm_log(v); b = R::qnorm(v, 0, 1, 1, 1); break;
    case 7: a = fm::lgamma_pos(v); b = R::lgammafn(v); break;
    case 8: a = fm::digamma_pos(v); b = R::digamma(v); break;
    case 9: a = fm::pt_log(v, df, true); b = R::pt(v, df, 1, 1); break;
    case 10: a = fm::qt_log(v, df, true); b = R::qt(v, df, 1, 1); break;
    case 11: a = fm::dt_log(v, df); b = R::dt(v, df, 1); break;
    default: stop("unknown function");
    }
    out(i, 0) = a; out(i, 1) = b;
  }
  return out;
}
