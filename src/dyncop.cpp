// ---------------------------------------------------------------------------
// Model C compiled code: entity likelihood of the dynamic copula panel,
// a port of the pure-R reference likelihood of R/dyncop_loglik.R.
//
// The modelled periods of an entity form a first-order Markov chain of
// latent uniforms (D-vine in time order, tree 2 and higher = independence).
// The sequence log-likelihood at a random-effect value b is the sum of
// "pieces" (the block decomposition of the Markov chain), computed with Model B's period kernels
// (src/period.h) unchanged:
//   K = 1  log f of a continuous-type period, or log p of a discrete block
//          of one period;
//   K = 2  a block of two periods (at least one discrete) or a pair of
//          adjacent continuous periods (B's K = 2 row), with the log f of
//          its continuous members set to 0;
//   K = 3  a block of three periods (B's K = 3 row with pivot = the middle
//          period, C12 = C(theta of the pivot's pair), C23 = C(theta of the
//          last period's pair), C13|2 = independence), with the log f of
//          its continuous members set to 0.
// The pieces are built in R (.dyncop_pieces) and passed in, so that the
// reference and this code use the same decomposition.
//
// Everything that depends on the parametrisation is done in R: this code
// receives, per modelled row, the fixed part of the index xb, the loading lb
// of the random effect (1, or kappa for wave 1 under `heckman`) and the
// natural copula parameter of the pair that ends at the row; per entity the
// random-effect standard deviation sdb, the log ancillary parameter (log
// sigma, log alpha) and the ordered-probit thresholds. With gradient = TRUE
// it returns the posterior-weighted derivatives of log L_i with respect to
// these quantities (forward accumulation with the dual numbers of
// src/dual.h inside each piece, chain rule in R):
//   E[r]  = sum_q w_q d log ell_q / d eta_r
//   F[r]  = sum_q w_q z_q d log ell_q / d eta_r     (b_q = sdb z_q)
//   C[r]  = sum_q w_q d log ell_q / d theta_r
//   A[i,] = sum_q w_q d log ell_q / d (log sigma | log alpha | kappa_j)
//   NU[i] = sum_q w_q d log ell_q / d nu
// Quadrature: one-dimensional adaptive Gauss-Hermite (Model B's mode search
// with K = 1) with frozen nodes z_q = zhat_i + sqrt(2) R_i x_q; sdb_i = 0
// drops the quadrature (a random effect fixed at the boundary).
//
// Threads: the latent-normal margins and the copula kernels use only the
// package's own numerics (src/mathfn.h), so entities run in an OpenMP region
// for those margins; count margins use the R math library and run serially
// (PLUGIN_CONTRACT: no R API inside a parallel region).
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

struct Piece { int K; int r[3]; };

struct DModel {
  int N, n, nq, mtype, J, fam, rot, na, threads;
  double nu;
  bool cop_seed, nu_seed;
  std::vector<int> start, pstart;
  std::vector<Piece> pieces;
  std::vector<double> y, xb, lb, cpar, sdb, lanc, kap, zhat, Rq, logdet, gx, glw;
  Rule rule;
};

std::vector<int> ivec(SEXP x) { IntegerVector v(x); return std::vector<int>(v.begin(), v.end()); }
std::vector<double> dvec(SEXP x) { NumericVector v(x); return std::vector<double>(v.begin(), v.end()); }

DModel read_dmodel(List s, bool grad) {
  DModel m;
  m.N = as<int>(s["N"]); m.n = as<int>(s["n"]);
  m.mtype = as<int>(s["mtype"]); m.J = as<int>(s["J"]);
  m.fam = as<int>(s["fam"]); m.rot = as<int>(s["rot"]);
  m.nu = as<double>(s["nu"]);
  m.start = ivec(s["start"]);
  m.y = dvec(s["y"]); m.xb = dvec(s["xb"]); m.lb = dvec(s["lb"]); m.cpar = dvec(s["cpar"]);
  m.sdb = dvec(s["sdb"]); m.lanc = dvec(s["lanc"]);
  NumericMatrix K = as<NumericMatrix>(s["kap"]);
  m.na = (m.mtype == M_OPROBIT) ? m.J - 1 :
    ((m.mtype == M_GAUSS || m.mtype == M_TOBIT || m.mtype == M_NEGBIN) ? 1 : 0);
  if (m.mtype == M_OPROBIT && (K.nrow() != m.N || K.ncol() != m.J - 1))
    stop("internal error: the thresholds must be an N x (J - 1) matrix.");
  m.kap.assign((size_t) m.N * std::max(m.J - 1, 0), 0.0);
  if (m.mtype == M_OPROBIT)
    for (int i = 0; i < m.N; ++i) for (int j = 0; j < m.J - 1; ++j)
      m.kap[(size_t) i * (m.J - 1) + j] = K(i, j);
  m.zhat = dvec(s["zhat"]); m.Rq = dvec(s["R"]); m.logdet = dvec(s["logdet"]);
  m.gx = dvec(s["gh_x"]); m.glw = dvec(s["gh_logw"]);
  m.nq = (int) m.gx.size();
  m.cop_seed = grad && as<bool>(s["cop_free"]);
  m.nu_seed = grad && as<bool>(s["nu_free"]);
  m.threads = s.containsElementNamed("threads") ? as<int>(s["threads"]) : 1;
  if (m.threads < 1) m.threads = 1;
  IntegerMatrix P = as<IntegerMatrix>(s["pieces"]);
  m.pstart = ivec(s["pstart"]);
  for (int k = 0; k < P.nrow(); ++k) {
    Piece p;
    p.K = P(k, 0);
    for (int j = 0; j < 3; ++j) p.r[j] = P(k, j + 1);
    m.pieces.push_back(p);
  }
  List ru = s["rule"];
  m.rule.maxw = as<double>(ru["maxw"]);
  m.rule.tail_one = as<bool>(ru["tail_one"]);
  m.rule.cross = as<bool>(ru["cross"]);
  m.rule.dense = as<int>(ru["dense"]);
  m.rule.split = ru.containsElementNamed("split") ? as<int>(ru["split"]) : 1;
  m.rule.reflect3 = true;   // Model C: K = 3 upper-tail reflection
  // dimension checks: every array below is indexed by these sizes
  if ((int) m.start.size() != m.N + 1 || m.start[0] != 0 || m.start[m.N] != m.n)
    stop("internal error: the entity row starts do not match the number of rows.");
  if ((int) m.pstart.size() != m.N + 1 || m.pstart[m.N] != (int) m.pieces.size())
    stop("internal error: the piece starts do not match the pieces.");
  if ((int) m.y.size() != m.n || (int) m.xb.size() != m.n || (int) m.lb.size() != m.n ||
      (int) m.cpar.size() != m.n)
    stop("internal error: the row vectors must have one value per modelled row.");
  if ((int) m.sdb.size() != m.N || (int) m.lanc.size() != m.N || (int) m.zhat.size() != m.N ||
      (int) m.Rq.size() != m.N || (int) m.logdet.size() != m.N)
    stop("internal error: the entity vectors must have one value per entity.");
  if (m.gx.empty() || m.gx.size() != m.glw.size())
    stop("internal error: Gauss-Hermite nodes and weights differ in length.");
  for (size_t k = 0; k < m.pieces.size(); ++k) {
    const Piece& p = m.pieces[k];
    if (p.K < 1 || p.K > 3) stop("internal error: a piece has K outside 1..3.");
    for (int j = 0; j < p.K; ++j)
      if (p.r[j] < 0 || p.r[j] >= m.n) stop("internal error: a piece row is out of range.");
  }
  return m;
}

// margin of row r (entity i) in slot s at the random-effect value b
template <class T>
Margin<T> row_margin(const DModel& m, int i, int r, int s, double b) {
  double y = m.y[r];
  T e = seed<T>(m.xb[r] + m.lb[r] * b, 3 * s);
  T la(0.0), kl(0.0), ku(0.0);
  int ty = m.mtype;
  if (ty == M_GAUSS || ty == M_TOBIT || ty == M_NEGBIN) la = seed<T>(m.lanc[i], 3 * s + 1);
  if (ty == M_OPROBIT) {
    int yi = (int) y;
    const double* kp = &m.kap[(size_t) i * (m.J - 1)];
    if (yi > 1) kl = seed<T>(kp[yi - 2], 3 * s + 1);
    if (yi < m.J) ku = seed<T>(kp[yi - 1], 3 * s + 2);
  }
  return margin(ty, y, e, la, kl, ku, m.J);
}

// tangent buffers of one node
struct Tan {
  double* dE;   // Ti
  double* dC;   // Ti
  double* dA;   // na
  double* dNU;  // 1
};

inline void scatter(const DModel&, int, int, const Piece&, const double&, Tan*) {}

template <int N>
inline void scatter(const DModel& m, int i, int t0, const Piece& p, const Dual<N>& v, Tan* tg) {
  if (!tg) return;
  const double* d = v.d;
  for (int s = 0; s < p.K; ++s) {
    int r = p.r[s];
    tg->dE[r - t0] += d[3 * s];
    int ty = m.mtype;
    if (ty == M_GAUSS || ty == M_TOBIT || ty == M_NEGBIN) {
      tg->dA[0] += d[3 * s + 1];
    } else if (ty == M_OPROBIT) {
      int yi = (int) m.y[r];
      if (yi > 1) tg->dA[yi - 2] += d[3 * s + 1];
      if (yi < m.J) tg->dA[yi - 1] += d[3 * s + 2];
    }
  }
  if (p.K == 2) {
    tg->dC[p.r[1] - t0] += d[6];
    tg->dNU[0] += d[7];
  } else if (p.K == 3) {
    tg->dC[p.r[2] - t0] += d[9];   // C12: pair (A, P), ends at the pivot
    tg->dC[p.r[1] - t0] += d[10];  // C23: pair (P, B), ends at B
    tg->dNU[0] += d[12];
  }
}

// value of one piece (with the log f of its continuous members removed for K >= 2)
template <class T>
T piece_value(const DModel& m, int i, const Piece& p, double b, int& nf) {
  Margin<T> mg[3];
  for (int s = 0; s < p.K; ++s) mg[s] = row_margin<T>(m, i, p.r[s], s, b);
  if (p.K == 1) return apply_floor(logdens(mg[0]), nf);
  // the f factors of continuous members are counted by their own K = 1
  // pieces: they are set to 1 here (log f = 0), so that the floor of B's
  // period routines applies to this piece alone (the block probability is
  // taken with the f factors of its continuous neighbours set to 1)
  for (int s = 0; s < p.K; ++s) if (mg[s].cont) mg[s].logf = T(0.0);
  T out;
  if (p.K == 2) {
    Cop<T> c;
    c.fam = m.fam; c.rot = m.rot;
    c.par = seed<T>(m.cpar[p.r[1]], m.cop_seed ? 6 : -1);
    c.nu = seed<T>(m.nu, m.nu_seed ? 7 : -1);
    out = logl2(c, mg[0], mg[1], m.rule, nf);
  } else {
    Vine<T> vn;
    vn.c12.fam = m.fam; vn.c12.rot = m.rot;
    vn.c12.par = seed<T>(m.cpar[p.r[2]], m.cop_seed ? 9 : -1);
    vn.c23.fam = m.fam; vn.c23.rot = m.rot;
    vn.c23.par = seed<T>(m.cpar[p.r[1]], m.cop_seed ? 10 : -1);
    T nu = seed<T>(m.nu, m.nu_seed ? 12 : -1);
    vn.c12.nu = nu; vn.c23.nu = nu;
    vn.c13.fam = F_INDEP; vn.c13.rot = 0; vn.c13.par = T(0.0); vn.c13.nu = nu + 1.0;
    out = logl3(vn, mg[0], mg[1], mg[2], m.rule, nf);
  }
  return out;
}

// log ell_i(b) and its tangents (T1, T2, T3: scalar types of the K = 1, 2, 3 pieces)
template <class T1, class T2, class T3>
double seq_node(const DModel& m, int i, double b, int& nf, Tan* tg) {
  const int t0 = m.start[i];
  double S = 0;
  for (int k = m.pstart[i]; k < m.pstart[i + 1]; ++k) {
    const Piece& p = m.pieces[k];
    double v;
    if (p.K == 1) {
      T1 x = piece_value<T1>(m, i, p, b, nf);
      v = val(x);
      scatter(m, i, t0, p, x, tg);
    } else if (p.K == 2) {
      T2 x = piece_value<T2>(m, i, p, b, nf);
      v = val(x);
      scatter(m, i, t0, p, x, tg);
    } else {
      T3 x = piece_value<T3>(m, i, p, b, nf);
      v = val(x);
      scatter(m, i, t0, p, x, tg);
    }
    if (std::isnan(v)) kernel_error("NaN in a Model C sequence contribution.");
    S += v;
  }
  return S;
}

struct Out {
  double* ll;
  int* nfloor;
  double *E, *F, *C, *A, *NU;  // NULL without gradient
};

template <class T1, class T2, class T3>
void entity(const DModel& m, int i, Out& o) {
  const bool grad = Traits<T1>::n > 0;
  const int t0 = m.start[i], Ti = m.start[i + 1] - t0, na = m.na;
  const bool re = m.sdb[i] > 0;
  const int Q = re ? m.nq : 1;
  std::vector<double> term(Q), zq(Q);
  std::vector<double> tE, tC, tA, tNU;
  if (grad) {
    tE.assign((size_t) Q * Ti, 0.0); tC.assign((size_t) Q * Ti, 0.0);
    tA.assign((size_t) Q * std::max(na, 1), 0.0); tNU.assign(Q, 0.0);
  }
  // the count of floored contributions: a floored piece
  // at a node is counted only when that node carries more than 1e-12 of the
  // likelihood of the entity. A node below that share cannot move the
  // log-likelihood by more than 1e-12 (the floor is an upper bound of the
  // true value there), and counting it made the count grow with the number
  // of nodes without any loss of accuracy (the outer nodes of an entity
  // with very large counts: 0, 228 and 2293 "contributions at the floor"
  // with 11, 25 and 41 nodes in a panel with a Poisson margin and a Clayton copula,
  // at the same log-likelihood).
  std::vector<int> nfq(Q, 0);
  for (int q = 0; q < Q; ++q) {
    double z = re ? m.zhat[i] + M_SQRT2 * m.Rq[i] * m.gx[q] : 0.0;
    zq[q] = z;
    int nf = 0;
    Tan tg;
    Tan* tp = 0;
    if (grad) {
      tg.dE = &tE[(size_t) q * Ti]; tg.dC = &tC[(size_t) q * Ti];
      tg.dA = &tA[(size_t) q * std::max(na, 1)]; tg.dNU = &tNU[q];
      tp = &tg;
    }
    double S = seq_node<T1, T2, T3>(m, i, m.sdb[i] * z, nf, tp);
    nfq[q] = nf;
    term[q] = re ? m.glw[q] + m.gx[q] * m.gx[q] + S - z * z / 2 : S;
  }
  double mx = -INF;
  for (int q = 0; q < Q; ++q) if (term[q] > mx) mx = term[q];
  double lse;
  if (!re) lse = term[0];
  else {
    double mf = std::isfinite(mx) ? mx : 0.0, acc = 0;
    for (int q = 0; q < Q; ++q) acc += fm::fexp(term[q] - mf);
    lse = mf + fm::flog(acc);
  }
  o.ll[i] = re ? -0.5 * fm::flog(M_PI) + m.logdet[i] + lse : lse;
  int nf = 0;
  for (int q = 0; q < Q; ++q)
    if (nfq[q] > 0 && (!re || !std::isfinite(lse) || term[q] - lse > LOG_FLOOR_SHARE)) nf += nfq[q];
  o.nfloor[i] = nf;
  if (!grad) return;
  for (int q = 0; q < Q; ++q) {
    double wq = re ? fm::fexp(term[q] - lse) : 1.0;
    if (wq == 0 || !std::isfinite(lse)) continue;
    for (int tt = 0; tt < Ti; ++tt) {
      double e = tE[(size_t) q * Ti + tt];
      o.E[t0 + tt] += wq * e;
      o.F[t0 + tt] += wq * zq[q] * e;
      o.C[t0 + tt] += wq * tC[(size_t) q * Ti + tt];
    }
    for (int j = 0; j < na; ++j) o.A[i + (size_t) m.N * j] += wq * tA[(size_t) q * std::max(na, 1) + j];
    o.NU[i] += wq * tNU[q];
  }
}

inline void record_error(bool& exc, char* buf, size_t len, const char* what) {
#ifdef _OPENMP
#pragma omp critical(dyncop_task_error)
#endif
  {
    if (!exc) {
      std::strncpy(buf, what, len - 1);
      buf[len - 1] = 0;
      exc = true;
    }
  }
}

// f(i) for every entity, on `threads` threads when the margin allows it
template <class F>
void run_entities(const DModel& m, F&& f) {
  const bool par = m.threads > 1 && m.mtype != M_POISSON && m.mtype != M_NEGBIN;
  if (!par) {
    for (int i = 0; i < m.N; ++i) {
      if (i % 16 == 0) checkUserInterrupt();
      f(i);
    }
    return;
  }
  kernel_error_msg() = 0;
  char buf[512];
  buf[0] = 0;
  bool exc = false;
#ifdef _OPENMP
  int nth = std::min(m.threads, std::max(m.N, 1));
#pragma omp parallel for schedule(dynamic, 1) num_threads(nth) if (nth > 1)
#endif
  for (int i = 0; i < m.N; ++i) {
    try {
      f(i);
    } catch (std::exception& e) {
      record_error(exc, buf, sizeof(buf), e.what());
    } catch (...) {
      record_error(exc, buf, sizeof(buf), "internal error in a parallel task of Model C.");
    }
  }
  const char* msg = kernel_error_msg();
  kernel_error_msg() = 0;
  if (msg) stop(msg);
  if (exc) stop(std::string(buf));
}

// d log ell / d z at z (standardised node), from the index tangents
template <class T1, class T2, class T3>
double gz(const DModel& m, int i, double z, double* grad, std::vector<double>& work,
          int* nfl = 0) {
  const int t0 = m.start[i], Ti = m.start[i + 1] - t0;
  int nf = 0;
  if (!grad) {
    double v = seq_node<double, double, double>(m, i, m.sdb[i] * z, nf, 0) - z * z / 2;
    if (nfl) *nfl = nf;
    return v;
  }
  work.assign((size_t) 2 * Ti + std::max(m.na, 1) + 1, 0.0);
  Tan tg;
  tg.dE = &work[0]; tg.dC = &work[Ti]; tg.dA = &work[2 * Ti]; tg.dNU = &work[2 * Ti + std::max(m.na, 1)];
  double S = seq_node<T1, T2, T3>(m, i, m.sdb[i] * z, nf, &tg);
  double g = 0;
  for (int tt = 0; tt < Ti; ++tt) g += tg.dE[tt] * m.lb[t0 + tt];
  *grad = m.sdb[i] * g - z;
  return S - z * z / 2;
}

// mode search of Model B with K = 1
void adapt_entity(const DModel& m, int i, double h, int maxit, double tol, double* zh,
                  double* Rr, double* ld, int* fb, int* its) {
  if (!(m.sdb[i] > 0)) { zh[i] = 0; Rr[i] = 1; ld[i] = 0; fb[i] = 0; its[i] = 0; return; }
  std::vector<double> work;
  double z = 0, g = 0, gp = 0, gm = 0, H = 0;
  bool final = false;
  int it = 0;
  // floored start of the mode search (seen with a Poisson margin and a
  // Clayton serial copula, and with large counts): a piece at the floor 1e-300 is a
  // constant, so that at a start z = 0 inside the floored region the
  // gradient of g_i is exactly -z = 0 and the search stopped there, with
  // R_i = 1, while the mass of the integrand was in a narrow peak elsewhere
  // (an entity with the counts 9, 100, 76, 215 in a panel with mean 2: its
  // contribution moved by 3 with the number of nodes). When a piece is
  // floored at z = 0 the search starts at the best point of a grid on
  // [-37, 37] (step 0.5, refined once with step 0.05 around its best point;
  // beyond |z| = 37.2 the normal density of z is itself below the floor).
  // Entities without a floored piece at z = 0 are not touched.
  {
    int nf0 = 0;
    double v0 = gz<double, double, double>(m, i, 0.0, (double*) 0, work, &nf0);
    if (nf0 > 0) {
      double zb = 0, vb = std::isfinite(v0) ? v0 : -INF;
      for (int k = -74; k <= 74; ++k) {
        double zc = 0.5 * k;
        double vc = gz<double, double, double>(m, i, zc, (double*) 0, work);
        if (std::isfinite(vc) && vc > vb) { vb = vc; zb = zc; }
      }
      double zr = zb;
      for (int k = -10; k <= 10; ++k) {
        double zc = zr + 0.05 * k;
        double vc = gz<double, double, double>(m, i, zc, (double*) 0, work);
        if (std::isfinite(vc) && vc > vb) { vb = vc; zb = zc; }
      }
      z = zb;
    }
  }
  while (true) {
    double g0 = gz<Dual<3>, Dual<8>, Dual<13> >(m, i, z, &g, work);
    gz<Dual<3>, Dual<8>, Dual<13> >(m, i, z + h, &gp, work);
    gz<Dual<3>, Dual<8>, Dual<13> >(m, i, z - h, &gm, work);
    H = (gp - gm) / (2 * h);
    if (std::fabs(g) < tol || final || it >= maxit) break;
    ++it;
    double st = (-H > 0 && std::isfinite(H)) ? g / (-H) : g * 0.1;
    if (!std::isfinite(st)) st = 0;
    double lam = 1;
    bool acc = false;
    for (int hv = 0; hv <= 10; ++hv) {
      double zc = z + lam * st;
      double gc = gz<double, double, double>(m, i, zc, (double*) 0, work);
      if (std::isfinite(gc) && gc >= g0 - 1e-12) { z = zc; acc = true; break; }
      lam /= 2;
    }
    if (!acc) final = true;
    if (std::fabs(st) < 1e-10) final = true;
  }
  its[i] = it;
  if (!(-H > 0) || !std::isfinite(H) || !std::isfinite(z)) {
    zh[i] = 0; Rr[i] = 1; ld[i] = 0; fb[i] = 1;
    return;
  }
  zh[i] = z;
  Rr[i] = 1 / std::sqrt(-H);
  ld[i] = fm::flog(Rr[i]);
  fb[i] = 0;
}

}  // namespace

// [[Rcpp::export(.dyncop_loglik_cpp)]]
List dyncop_loglik_cpp(List spec, bool gradient) {
  DModel m = read_dmodel(spec, gradient);
  NumericVector ll(m.N);
  IntegerVector nfl(m.N);
  NumericVector E(gradient ? m.n : 0), F(gradient ? m.n : 0), C(gradient ? m.n : 0);
  NumericMatrix A(gradient ? m.N : 0, gradient ? m.na : 0);
  NumericVector NU(gradient ? m.N : 0);
  Out o;
  o.ll = &ll[0]; o.nfloor = &nfl[0];
  o.E = gradient ? &E[0] : 0; o.F = gradient ? &F[0] : 0; o.C = gradient ? &C[0] : 0;
  o.A = (gradient && m.na > 0) ? &A[0] : 0; o.NU = gradient ? &NU[0] : 0;
  if (m.N == 0) return List::create(_["ll_i"] = ll, _["n_floor"] = 0);
  if (gradient) {
    double dummyA = 0;
    if (!o.A) o.A = &dummyA;
    run_entities(m, [&](int i) { entity<Dual<3>, Dual<8>, Dual<13> >(m, i, o); });
  } else {
    run_entities(m, [&](int i) { entity<double, double, double>(m, i, o); });
  }
  int nf = 0;
  for (int i = 0; i < m.N; ++i) nf += nfl[i];
  List out = List::create(_["ll_i"] = ll, _["n_floor"] = nf);
  if (gradient) {
    out["E"] = E; out["F"] = F; out["C"] = C; out["A"] = A; out["NU"] = NU;
  }
  return out;
}

// [[Rcpp::export(.dyncop_adapt_cpp)]]
List dyncop_adapt_cpp(List spec, double h, int maxit, double tol) {
  DModel m = read_dmodel(spec, false);
  // the mode search needs the index tangents only
  NumericVector zh(m.N), Rr(m.N), ld(m.N);
  IntegerVector fb(m.N), its(m.N);
  if (m.N > 0)
    run_entities(m, [&](int i) {
      adapt_entity(m, i, h, maxit, tol, &zh[0], &Rr[0], &ld[0], &fb[0], &its[0]);
    });
  int nfb = 0, itmax = 0;
  for (int i = 0; i < m.N; ++i) { nfb += fb[i]; itmax = std::max(itmax, (int) its[i]); }
  return List::create(_["zhat"] = zh, _["R"] = Rr, _["logdet"] = ld,
                      _["n_fallback"] = nfb, _["iterations"] = itmax);
}
