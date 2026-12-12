// ---------------------------------------------------------------------------
// Model B: period layer of the outcome-scale covariance decomposition
// (Hoeffding's covariance formula, conditional on the random effects).
//
// Given the random effects b, the outcomes of one period are monotone
// transforms y_k = g_k(Z_k; eta_k) of the normal scores Z_k = qnorm(U_k) of
// the period copula. Hoeffding's covariance formula then gives
//   Cov(y_k, y_l | x, b) = int int D(z1, z2) dg_k(z1) dg_l(z2),
//   D(z1, z2) = C(pnorm(z1), pnorm(z2)) - pnorm(z1) pnorm(z2),
// where dg is the Stieltjes measure of the transform: sigma dz on the real
// line (Gaussian), sigma dz on (-eta/sigma, Inf) (Tobit), unit masses at the
// jump points qnorm(F(a)) (probit, counts) and masses equal to the gaps of
// the category values (ordered probit). D depends on the copula only; the
// R side tabulates D and its one- and two-sided tail integrals
//   R1(z1, c) = int_c^L D(z1, s) ds,  R2(c, z2) = int_c^L D(s, z2) ds,
//   T(c1, c2) = int_c1^L int_c2^L D
// on a uniform grid of [-L, L]; here they are interpolated (Catmull-Rom in
// each coordinate) and summed over the measures, at every random-effect
// node, and averaged with the node weights. Serial code; R math is allowed.
//
// Speed. The values are those of the
// first implementation; three things changed in how they are computed.
// (1) A measure is stored as interpolation stencils (cell index and the four
//     Catmull-Rom weights of each point), computed once per point.
// (2) The measure of k is the same for all nodes that share b_k, so the
//     interpolation in the first coordinate is done once per column of the
//     table and run of such nodes, when a column is first needed
//     (`Columns`). With one point on the k side (probit, Gaussian, Tobit)
//     the arithmetic and its order are those of the direct double loop, so
//     the result is bitwise the same; with several points (ordered probit,
//     counts) the sum over the k side is taken first, which changes the
//     result by rounding only.
// (3) The upper tail of a count distribution below 1e-6 was taken from R at
//     every support point (the incomplete beta or gamma function: three
//     quarters of the run time with a negative binomial margin, whose tail
//     is long). It is now taken from R at the first such point, again after
//     at most kTailAnchor updates (so at every (kTailAnchor + 1)-th point),
//     and whenever the updated value is at or below kTailExact = 1.1e-10; in
//     between it is updated by S(a) = S(a - 1) - p(a). The update has two
//     errors: the rounding of at most kTailAnchor subtractions of numbers
//     below 1e-6 (below 1e-20), and the relative error of the recursion for
//     p, which the subtraction amplifies by S(anchor) / S(a) (up to about
//     1e4). Measured on 140 parameter sets with a tail (Poisson means 1e-8
//     to 1e7, negative binomial alpha 1e-10 to 1e3 with
//     means 1e-6 to 1e6): the relative error of the updated tail against R's
//     tail is at most 1.2e-10 for alpha in [1e-4, 1e3], 2.5e-10 at alpha =
//     1e-6 and 1.1e-6 at alpha = 1e-10 (where the recursion for p is off by
//     4e-10); the largest error of a normal score is 1.7e-7. That is more
//     than five orders below the 10% margin between kTailExact and the
//     truncation value 1e-10, so the truncation (S < 1e-10) is always decided
//     on a value from R and the support is the same as before (the same
//     truncation point in all 140 sets; a test pins this rule).
//     Against the first implementation the results differ by the order of
//     summation only: bitwise equal when the k side has one point, up to
//     6e-13 on the test fixtures otherwise, and up to 3e-10 absolute (1e-11
//     relative) on extreme designs (Poisson-negative binomial, alpha = 1e3);
//     a variant with the tail from R at every point is bitwise equal to
//     this code there.
// ---------------------------------------------------------------------------
#include <Rcpp.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

struct Table {
  const double* F;  // padded (G + 4) x (G + 4), column-major
  int Gp;
};

struct Grid {
  double lo, hi, h;  // grid limits (-L, L) and spacing
  double plo;        // 0.99 pnorm(-L): a distribution function value below it has a score below -L
  int G;
};

enum { M_GAUSS = 0, M_PROBIT = 1, M_OPROBIT = 2, M_POISSON = 3, M_NEGBIN = 4, M_TOBIT = 5 };

struct MarginPar {
  int type;
  double sigma, alpha;
  std::vector<double> kappa, gaps;  // oprobit: thresholds and gaps of the values
};

// Measure dg of one margin at one index, as interpolation stencils: point p
// sits in grid cell i[p] (grid point i at padded index i + 2) with the
// Catmull-Rom weights w[4 p .. 4 p + 3] and the factor m[p] (a point mass,
// or the scale of a Lebesgue part, whose only "point" is its lower limit).
struct Measure {
  std::vector<int> i;
  std::vector<double> w, m;
  size_t size() const { return m.size(); }
  void clear() { i.clear(); w.clear(); m.clear(); }
  // x inside [lo, hi]
  void add(const Grid& g, double x, double mass) {
    double u = (x - g.lo) / g.h;
    int ix = (int) std::floor(u);
    if (ix > g.G - 2) ix = g.G - 2;
    if (ix < 0) ix = 0;
    double t = u - ix, t2 = t * t, t3 = t2 * t;
    i.push_back(ix);
    w.push_back(0.5 * (-t + 2 * t2 - t3));
    w.push_back(0.5 * (2 - 5 * t2 + 3 * t3));
    w.push_back(0.5 * (t + 4 * t2 - 3 * t3));
    w.push_back(0.5 * (-t2 + t3));
    m.push_back(mass);
  }
};

inline double zscore(double F, double S) {
  if (F <= 0) return -INFINITY;
  if (S <= 0) return INFINITY;
  return F < 0.5 ? R::qnorm(F, 0.0, 1.0, 1, 0) : -R::qnorm(S, 0.0, 1.0, 1, 0);
}

// count masses: jump points of the distribution function for a = a0, a0 + 1,
// ..., until the upper tail is below 1e-10. Guards: a non-finite or
// negative mean stops with an error, and at most
// kMaxCountPoints support points are used per node (the measure is then
// truncated and the R caller warns once). The support point is
// a0 + it with an integer counter `it` (a double `a += 1` stops changing at
// 2^53), a mean above kMaxCountMean (where a0 + it is no longer exact in
// double precision) stops with the error of a non-finite mean, and the
// serial loop checks for a user interrupt every 1e5 points.
// Points with |z| >= L are outside the tables and carry no mass.
// Underflow at the start: the recursion for p starts at a0 = max(0, mu - 12 sd). With
// a negative binomial margin of size r <= 144 that is a0 = 0, where
// p = (r / (r + mu))^r underflows for a large mean (r = 144, mu = 5e4:
// exp(-842)); the recursion then stayed at 0, no point was added and the loop
// ran to kMaxCountPoints. When the probability at the start is below
// kMinStartMass (zero or too small for the recursion to keep its relative
// accuracy), the start moves to the quantile of level kStartLevel * plo:
// the points before it have a distribution function below plo, hence a
// normal score below -L, and never carried mass. F and p are taken from R
// there. Starts with p >= kMinStartMass are untouched (the same values as
// before).
// Wide support: the same move is made when the support is wide, that is,
// when kWideSupport standard deviations exceed the budget of kMaxCountPoints
// (sd > 25,000). From mu - 12 sd the walk then spends up to 12 sd of the
// budget on points with a score below -L, and a support that fits from the
// quantile was truncated (alpha = 1e-4, mean 5.6e6: 1.04e6 points from
// mu - 12 sd, 8.1e5 from the quantile). The move is accepted only if R's
// distribution function just before the new start is below plo, so no point
// with mass can be skipped whatever the quantile function returns. A margin
// with sd <= 25,000 at a node and no underflow is walked exactly as before
// (bitwise the same values): there the walk from mu - 12 sd fits the budget
// whenever the walk from the quantile does (a start above 0 needs a size
// above 144, hence a near-normal law whose support spans about 20 sd).
const long kMaxCountPoints = 1000000L;
const double kMaxCountMean = 1e15;
const int kTailAnchor = 64;        // upper tail from R again after at most kTailAnchor updates
const double kTailExact = 1.1e-10; // and whenever the updated tail is at or below this
const double kMinStartMass = 1e-290;
const double kStartLevel = 1e-3;
const double kWideSupport = 40.0;
int& n_truncated() {
  static int n = 0;
  return n;
}

inline double upper_tail(int type, double a, double mu, double r) {
  return type == M_POISSON ? R::ppois(a, mu, 0, 0) : R::pnbinom_mu(a, r, mu, 0, 0);
}

// What count_points() did, for the tests (.mcop_count_support_cpp()).
struct CountInfo {
  double a0;        // first support point visited
  double a_stop;    // point at which the upper tail fell below 1e-10 (NA: not reached)
  double tail_stop; // the tail value the truncation was decided on
  int since_stop;   // updates since that value was taken from R (0: it is from R)
  long tail_points; // points visited with a tail below 1e-6
  long tail_calls;  // calls of R's upper-tail function
  bool moved;       // the start was moved (underflow at the start, or a wide support)
  bool done;        // the truncation was reached within kMaxCountPoints
};

void count_points(int type, double mu, double r, const Grid& g, double L, Measure& M,
                  CountInfo* info = 0) {
  if (!std::isfinite(mu) || mu < 0 || mu > kMaxCountMean ||
      (type != M_POISSON && !(std::isfinite(r) && r > 0)))
    stop("Covariance decomposition: the count mean exp(eta) is not finite or above 1e15 (eta too large); "
         "the decomposition is not available at these parameter values.");
  double sd = type == M_POISSON ? std::sqrt(mu) : std::sqrt(mu + mu * mu / r);
  double a0 = std::max(0.0, std::floor(mu - 12 * sd));
  double F, p;
  if (type == M_POISSON) {
    F = a0 > 0 ? R::ppois(a0 - 1, mu, 1, 0) : 0.0;
    p = R::dpois(a0, mu, 0);
  } else {
    F = a0 > 0 ? R::pnbinom_mu(a0 - 1, r, mu, 1, 0) : 0.0;
    p = R::dnbinom_mu(a0, r, mu, 0);
  }
  bool moved = false;
  // move the start on underflow at the start, or for a wide support
  const bool underflow = !(p >= kMinStartMass);
  const bool wide = kWideSupport * sd > (double) kMaxCountPoints;
  if ((underflow || wide) && mu > 0) {
    const double lev = kStartLevel * g.plo;
    const double aq = type == M_POISSON ? R::qpois(lev, mu, 1, 0) : R::qnbinom_mu(lev, r, mu, 1, 0);
    if (std::isfinite(aq) && aq > a0) {
      const double pq = type == M_POISSON ? R::dpois(aq, mu, 0) : R::dnbinom_mu(aq, r, mu, 0);
      const double Fq = type == M_POISSON ? R::ppois(aq - 1, mu, 1, 0) :
        R::pnbinom_mu(aq - 1, r, mu, 1, 0);
      // nothing with mass before the new start (F below plo: score below -L)
      if (pq >= kMinStartMass && Fq < g.plo) {
        a0 = aq;
        p = pq;
        F = Fq;
        moved = true;
      }
    }
  }
  double q = mu / (r + mu);
  bool done = false;
  double St = 0;      // upper tail P(Y > a) once it is below 1e-6
  int since = -1;     // updates since St was last taken from R (-1: never)
  long tail_points = 0, tail_calls = 0;
  double a_stop = NA_REAL, tail_stop = NA_REAL;
  for (long it = 0; it < kMaxCountPoints; ++it) {
    if (it > 0 && it % 100000L == 0) checkUserInterrupt();
    double a = a0 + (double) it;
    F += p;
    double S = 1 - F;
    if (F > 0.5 && S < 1e-6) {  // the upper tail from R when it is small (no cancellation)
      ++tail_points;
      if (since < 0 || since >= kTailAnchor) {
        St = upper_tail(type, a, mu, r);
        since = 0;
        ++tail_calls;
      } else {
        St -= p;
        ++since;
        if (!(St > kTailExact)) {
          St = upper_tail(type, a, mu, r);
          since = 0;
          ++tail_calls;
        }
      }
      S = St;
    }
    if (S < 1e-10) {
      done = true;
      a_stop = a;
      tail_stop = S;
      break;
    }
    if (F >= g.plo) {  // below: z < -L, outside the tables (no normal score needed)
      double z = zscore(F, S);
      if (std::fabs(z) < L) M.add(g, z, 1.0);
    }
    p = type == M_POISSON ? p * mu / (a + 1) : p * (a + r) / (a + 1) * q;
  }
  if (!done) ++n_truncated();
  if (info) {
    info->a0 = a0; info->a_stop = a_stop; info->tail_stop = tail_stop;
    info->since_stop = since; info->tail_points = tail_points; info->tail_calls = tail_calls;
    info->moved = moved; info->done = done;
  }
}

inline double clampc(double c, double L) { return c < -L ? -L : c; }

void measure(const MarginPar& mp, double eta, const Grid& g, double L, Measure& M) {
  M.clear();
  switch (mp.type) {
  case M_GAUSS:   // sigma dz on (-L, L)
    M.add(g, -L, mp.sigma);
    break;
  case M_TOBIT: { // sigma dz on (c, L), c = -eta / sigma
    double c = -eta / mp.sigma;
    if (c < L) M.add(g, clampc(c, L), mp.sigma);
    break;
  }
  case M_PROBIT:
    if (std::fabs(-eta) < L) M.add(g, -eta, 1.0);
    break;
  case M_OPROBIT:
    for (size_t j = 0; j < mp.kappa.size(); ++j)
      if (std::fabs(mp.kappa[j] - eta) < L) M.add(g, mp.kappa[j] - eta, mp.gaps[j]);
    break;
  case M_POISSON:
    count_points(M_POISSON, std::exp(eta), 1.0, g, L, M);
    break;
  default:
    count_points(M_NEGBIN, std::exp(eta), 1.0 / mp.alpha, g, L, M);
    break;
  }
}

inline bool lebesgue(const MarginPar& mp) { return mp.type == M_GAUSS || mp.type == M_TOBIT; }

MarginPar read_margin(List x) {
  MarginPar mp;
  mp.type = as<int>(x["type"]);
  mp.sigma = as<double>(x["sigma"]);
  mp.alpha = as<double>(x["alpha"]);
  NumericVector k = x["kappa"], g = x["gaps"];
  mp.kappa.assign(k.begin(), k.end());
  mp.gaps.assign(g.begin(), g.end());
  return mp;
}

// Interpolation in the first coordinate against the measure of k, one value
// per padded column j of the table: H(j) = sum_a f_a sum_s w_s(a) F[i_a + 1 + s, j].
// A column is computed when it is first asked for and kept until the
// measure of k changes (reset()). With one point the factor f_a is left to
// the caller, so that the products are formed in the order of the direct
// double loop (bitwise the same result).
struct Columns {
  const Table* t;
  const Measure* Mk;
  std::vector<double> H;
  std::vector<int> stamp;
  int cur;
  explicit Columns(const Table* t_) : t(t_), Mk(0), H(t_->Gp, 0.0), stamp(t_->Gp, 0), cur(0) {}
  void reset(const Measure* M) {
    Mk = M;
    if (cur == INT_MAX) {
      std::fill(stamp.begin(), stamp.end(), 0);
      cur = 0;
    }
    ++cur;
  }
  inline double get(int j) {
    if (stamp[j] != cur) {
      const double* col = t->F + (size_t) j * t->Gp + 1;
      const size_t na = Mk->size();
      double h;
      if (na == 1) {
        const double* c = col + Mk->i[0];
        const double* w = &Mk->w[0];
        h = w[0] * c[0] + w[1] * c[1] + w[2] * c[2] + w[3] * c[3];
      } else {
        h = 0;
        for (size_t a = 0; a < na; ++a) {
          const double* c = col + Mk->i[a];
          const double* w = &Mk->w[4 * a];
          h += Mk->m[a] * (w[0] * c[0] + w[1] * c[1] + w[2] * c[2] + w[3] * c[3]);
        }
      }
      H[j] = h;
      stamp[j] = cur;
    }
    return H[j];
  }
};

}  // namespace

// Period layer E_b Cov(y_k, y_l | x, b) per row: rows with fixed parts
// (etak, etal), random-effect nodes (bk, bl) with weights w (summing to 1),
// tables D, R1, R2, T (padded) on the grid of [-L, L] with spacing h.
// [[Rcpp::export(.mcop_covdec_cpp)]]
NumericVector mcop_covdec_cpp(List tab, NumericVector etak, NumericVector etal,
                              NumericVector bk, NumericVector bl, NumericVector w,
                              List mk, List ml) {
  Grid g;
  g.lo = as<double>(tab["lo"]); g.h = as<double>(tab["h"]); g.G = as<int>(tab["G"]);
  g.hi = g.lo + (g.G - 1) * g.h;
  const double L = g.hi;
  g.plo = 0.99 * R::pnorm(-L, 0.0, 1.0, 1, 0);
  NumericMatrix D = tab["D"], R1 = tab["R1"], R2 = tab["R2"], TT = tab["T"];
  Table tD = {&D[0], D.nrow()}, tR1 = {&R1[0], R1.nrow()}, tR2 = {&R2[0], R2.nrow()},
    tT = {&TT[0], TT.nrow()};
  MarginPar pk = read_margin(mk), pl = read_margin(ml);
  // the table of the pair: T (both Lebesgue), R2 (k Lebesgue, l point
  // masses), R1 (k point masses, l Lebesgue), D (both point masses)
  const bool lk = lebesgue(pk), ll = lebesgue(pl);
  const Table* tb = lk ? (ll ? &tT : &tR2) : (ll ? &tR1 : &tD);
  Columns cols(tb);
  const int n = etak.size(), Q = w.size();
  NumericVector out(n);
  Measure Mk, Ml;
  n_truncated() = 0;
  for (int i = 0; i < n; ++i) {
    if (i % 64 == 0) checkUserInterrupt();
    double acc = 0, last_bk = NAN;
    for (int q = 0; q < Q; ++q) {
      if (!(bk[q] == last_bk)) {  // the measure of k depends on b_k only
        measure(pk, etak[i] + bk[q], g, L, Mk);
        cols.reset(&Mk);
        last_bk = bk[q];
      }
      measure(pl, etal[i] + bl[q], g, L, Ml);
      double cv = 0;
      const size_t na = Mk.size(), nb = Ml.size();
      if (na > 0) {
        const double fk = na == 1 ? Mk.m[0] : 1.0;
        for (size_t b = 0; b < nb; ++b) {
          const int j = Ml.i[b] + 1;
          const double* wy = &Ml.w[4 * b];
          double v = 0;
          for (int s = 0; s < 4; ++s) v += wy[s] * cols.get(j + s);
          cv += fk * Ml.m[b] * v;
        }
      }
      acc += w[q] * cv;
    }
    out[i] = acc;
  }
  // the truncation count is returned to R, which warns (a warning raised
  // here would longjmp through C++ frames under warn = 2)
  out.attr("n_truncated") = n_truncated();
  return out;
}

// The support of a count margin as the period layer walks it (tests only):
// type 3 (Poisson) or 4 (negative binomial with size r), mean mu, tables on
// [-L, L]. Returns the first point, the truncation point and how the
// truncation was decided, the numbers of tail points and of calls of R's
// upper-tail function, and the number of points that carry mass.
// [[Rcpp::export(.mcop_count_support_cpp)]]
List mcop_count_support_cpp(int type, double mu, double r, double L) {
  if (type != M_POISSON && type != M_NEGBIN) stop("`type` must be 3 (Poisson) or 4 (negative binomial).");
  Grid g;
  g.lo = -L; g.hi = L; g.G = 3; g.h = L;
  g.plo = 0.99 * R::pnorm(-L, 0.0, 1.0, 1, 0);
  Measure M;
  CountInfo info;
  n_truncated() = 0;
  count_points(type, mu, r, g, L, M, &info);
  return List::create(_["a0"] = info.a0, _["a_stop"] = info.a_stop,
                      _["tail_stop"] = info.tail_stop, _["since_stop"] = info.since_stop,
                      _["tail_points"] = (double) info.tail_points,
                      _["tail_calls"] = (double) info.tail_calls,
                      _["moved"] = info.moved, _["done"] = info.done,
                      _["n_mass"] = (double) M.size());
}
