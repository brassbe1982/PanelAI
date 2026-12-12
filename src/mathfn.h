// ---------------------------------------------------------------------------
// Model B compiled code: elementary and distribution
// functions of the copula kernel, written for this package.
//
// Why. (1) Speed: measured on a Windows machine with the UCRT runtime, exp,
// log, log1p and expm1 take 80-170 ns per call, R's pnorm 550 ns, pt 1.8 us and qt
// 6.6 us; the kernel of a K = 3 discrete-pivot model makes about 35
// elementary calls per pivot node, so they dominate the run time. (2) Thread
// safety: R's math library may call the R API (warnings), which is not
// allowed inside an OpenMP parallel region. Every
// function here is pure C++ (no R API, no global state except the
// thread-local cache of tconst()), so the kernel can run on several threads.
//
// Accuracy (checked against R in tests/testthat/test-modelB-cpp-speed.R):
//   fexp, flog, flog1p: at most about 1 ulp; fexpm1: about 2.5 ulp;
//   pnorm_log, pnorm_lo: Cody's algorithm as in R (agreement about 1e-15);
//   qnorm_log: Wichura's AS 241 as in R (agreement about 1e-15);
//   lgamma_pos, digamma_pos: absolute error below 1e-14 for x > 0;
//   pt_log: incomplete beta by its continued fraction (relative 1e-14);
//   qt_log: safeguarded Newton iteration on pt_log (relative 1e-14).
// Arguments outside the fast ranges (NaN, infinities, subnormal results)
// fall back to the C library, which is thread-safe.
// ---------------------------------------------------------------------------
#ifndef PANELAI_MATHFN_H
#define PANELAI_MATHFN_H

#include <cmath>
#include <cstring>
#include <cstdint>
#include <limits>

namespace mcop {
namespace fm {

static const double M_INF = std::numeric_limits<double>::infinity();

// ---- exp: x = (64 m + j) ln2/64 + r, |r| <= ln2/128 -------------------------------
static const double EXP_T[64] = {
  1.0, 1.0108892860517005, 1.0218971486541166, 1.0330248790212284,
  1.0442737824274138, 1.0556451783605572, 1.0671404006768237, 1.0787607977571199,
  1.0905077326652577, 1.102382583307841, 1.1143867425958924, 1.1265216186082418,
  1.1387886347566916, 1.1511892299529827, 1.1637248587775775, 1.1763969916502812,
  1.189207115002721, 1.202156731452703, 1.215247359980469, 1.22848053610687,
  1.241857812073484, 1.255380757024691, 1.2690509571917332, 1.2828700160787783,
  1.2968395546510096, 1.3109612115247644, 1.3252366431597413, 1.339667524053303,
  1.3542555469368927, 1.3690024229745905, 1.383909881963832, 1.3989796725383112,
  1.4142135623730951, 1.42961333839197, 1.4451808069770467, 1.460917794180647,
  1.4768261459394993, 1.4929077282912648, 1.5091644275934228, 1.5255981507445384,
  1.5422108254079407, 1.559004400237837, 1.5759808451078865, 1.593142151342267,
  1.6104903319492543, 1.6280274218573478, 1.645755478153965, 1.6636765803267364,
  1.681792830507429, 1.7001063537185235, 1.718619298122478, 1.7373338352737062,
  1.7562521603732995, 1.7753764925265212, 1.7947090750031072, 1.8142521755003989,
  1.8340080864093424, 1.8539791250833855, 1.8741676341103, 1.8945759815869656,
  1.9152065613971474, 1.9360617934922943, 1.9571441241754002, 1.978456026387951};
static const double LN2_64_HI = 0.010830424696223417;   // 36 significant bits
static const double LN2_64_LO = 2.572804622327669e-14;
static const double INV_LN2_64 = 92.33248261689366;
static const double LN2_HI = 0.6931471803691238;        // 32 significant bits
static const double LN2_LO = 1.9082149292705877e-10;
static const double SQRT2 = 1.4142135623730951;
static const double ROUND_SHIFT = 6755399441055744.0;   // 1.5 * 2^52

inline double pow2i(int m) {  // 2^m, -1022 <= m <= 1023
  uint64_t b = (uint64_t) (m + 1023) << 52;
  double r;
  std::memcpy(&r, &b, sizeof r);
  return r;
}

inline double fexp(double x) {
  if (!(x > -708.0 && x < 709.0)) return std::exp(x);
  double kd = (x * INV_LN2_64 + ROUND_SHIFT) - ROUND_SHIFT;
  int k = (int) kd;
  double r = (x - kd * LN2_64_HI) - kd * LN2_64_LO;
  double p = r + r * r * (0.5 + r * (1.0 / 6 + r * (1.0 / 24 + r * (1.0 / 120 +
                                                                     r * (1.0 / 720)))));
  int j = k & 63, m = (k - j) / 64;
  double t = EXP_T[j];
  return (t + t * p) * pow2i(m);
}

// log(1 + f) for 1 + f in [sqrt(1/2), sqrt(2)) (f exact), as e ln2 + ..., with
// the series 2 atanh(s), s = f / (2 + f); c is a correction added to the low part
inline double log_core(double f, int e, double c) {
  double s = f / (2.0 + f), z = s * s;
  double R = z * (2.0 / 3 + z * (2.0 / 5 + z * (2.0 / 7 + z * (2.0 / 9 + z * (2.0 / 11 +
             z * (2.0 / 13 + z * (2.0 / 15 + z * (2.0 / 17 + z * (2.0 / 19 + z * (2.0 / 21 +
             z * (2.0 / 23)))))))))));
  double hfsq = 0.5 * f * f;
  return e * LN2_HI - ((hfsq - (s * (hfsq + R) + (e * LN2_LO + c))) - f);
}

inline double flog(double x) {
  if (!(x >= 2.2250738585072014e-308 && x < M_INF)) return std::log(x);
  uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  int e = (int) ((b >> 52) & 0x7ff) - 1023;
  b = (b & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL;
  double m;
  std::memcpy(&m, &b, sizeof m);
  if (m > SQRT2) { m *= 0.5; ++e; }
  return log_core(m - 1.0, e, 0.0);
}

inline double flog1p(double x) {
  if (!(x > -1.0 && x < 1e300)) return std::log1p(x);
  double ax = std::fabs(x);
  if (ax < 1e-18) return x;
  if (x > -0.2928932188134524 && x < 0.41421356237309503) return log_core(x, 0, 0.0);
  double u = 1.0 + x;
  uint64_t b;
  std::memcpy(&b, &u, sizeof b);
  int e = (int) ((b >> 52) & 0x7ff) - 1023;
  b = (b & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL;
  double m;
  std::memcpy(&m, &b, sizeof m);
  if (m > SQRT2) { m *= 0.5; ++e; }
  // correction for the rounding of u = 1 + x (fdlibm)
  double c = (e > 0 ? 1.0 - (u - x) : x - (u - 1.0)) / u;
  return log_core(m - 1.0, e, c);
}

inline double fexpm1(double x) {
  double ax = std::fabs(x);
  if (!(ax < 700.0)) return std::expm1(x);
  if (ax < 1e-18) return x;
  if (ax < 0.34657359027997264) {
    double q = x * x * (1.0 / 2 + x * (1.0 / 6 + x * (1.0 / 24 + x * (1.0 / 120 +
               x * (1.0 / 720 + x * (1.0 / 5040 + x * (1.0 / 40320 + x * (1.0 / 362880 +
               x * (1.0 / 3628800 + x * (1.0 / 39916800 + x * (1.0 / 479001600 +
               x * (1.0 / 6227020800.0 + x * (1.0 / 87178291200.0)))))))))))));
    return x + q;
  }
  return fexp(x) - 1.0;
}

// ---- normal distribution (Cody 1969, as R's pnorm_both) ---------------------------
static const double M_1_SQRT_2PI_ = 0.398942280401432677939946059934;
static const double M_SQRT_32_ = 5.656854249492380195206754896838;

// lower tail: log Phi(x) (log_p) or Phi(x)
inline double pnorm_cody(double x, bool log_p) {
  static const double a[5] = {2.2352520354606839287, 161.02823106855587881,
                              1067.6894854603709582, 18154.981253343561249,
                              0.065682337918207449113};
  static const double b[4] = {47.20258190468824187, 976.09855173777669322,
                              10260.932208618978205, 45507.789335026729956};
  static const double c[9] = {0.39894151208813466764, 8.8831497943883759412,
                              93.506656132177855979, 597.27027639480026226,
                              2494.5375852903726711, 6848.1904505362823326,
                              11602.651437647350124, 9842.7148383839780218,
                              1.0765576773720192317e-8};
  static const double d[8] = {22.266688044328115691, 235.38790178262499861,
                              1519.377599407554805, 6485.558298266760755,
                              18615.571640885098091, 34900.952721145977266,
                              38912.003286093271411, 19685.429676859990727};
  static const double p[6] = {0.21589853405795699, 0.1274011611602473639,
                              0.022235277870649807, 0.001421619193227893466,
                              2.9112874951168792e-5, 0.02307344176494017303};
  static const double q[5] = {1.28426009614491121, 0.468238212480865118,
                              0.0659881378689285515, 0.00378239633202758244,
                              7.29751555083966205e-5};
  if (std::isnan(x)) return x;
  double xden, xnum, temp, del, xsq, y = std::fabs(x), cum, ccum;
  const double eps = 1.1102230246251565e-16;
  if (y <= 0.67448975) {
    if (y > eps) {
      xsq = x * x;
      xnum = a[4] * xsq;
      xden = xsq;
      for (int i = 0; i < 3; ++i) {
        xnum = (xnum + a[i]) * xsq;
        xden = (xden + b[i]) * xsq;
      }
    } else {
      xnum = xden = 0.0;
    }
    temp = x * (xnum + a[3]) / (xden + b[3]);
    cum = 0.5 + temp;
    return log_p ? flog(cum) : cum;
  }
  bool tail;
  if (y <= M_SQRT_32_) {
    xnum = c[8] * y;
    xden = y;
    for (int i = 0; i < 7; ++i) {
      xnum = (xnum + c[i]) * y;
      xden = (xden + d[i]) * y;
    }
    temp = (xnum + c[7]) / (xden + d[7]);
    tail = true;
  } else if ((log_p && y < 1e170) || (-38.4674 < x && x < 8.2924)) {
    xsq = 1.0 / (x * x);
    xnum = p[5] * xsq;
    xden = xsq;
    for (int i = 0; i < 4; ++i) {
      xnum = (xnum + p[i]) * xsq;
      xden = (xden + q[i]) * xsq;
    }
    temp = xsq * (xnum + p[4]) / (xden + q[4]);
    temp = (M_1_SQRT_2PI_ - temp) / y;
    tail = true;
  } else {
    tail = false;
    temp = 0;
  }
  if (!tail) {
    if (x > 0) return log_p ? 0.0 : 1.0;
    return log_p ? -M_INF : 0.0;
  }
  // do_del(y) for the middle range, do_del(x) for the outer range (x*x = y*y
  // up to the sign, and trunc(-v) = -trunc(v), so both give the same xsq^2)
  double X = y <= M_SQRT_32_ ? y : x;
  xsq = std::trunc(X * 16) / 16;
  del = (X - xsq) * (X + xsq);
  if (log_p) {
    cum = (-xsq * (xsq * 0.5)) - del * 0.5 + flog(temp);
    if (x > 0) ccum = flog1p(-fexp(-xsq * (xsq * 0.5)) * fexp(-del * 0.5) * temp);
    else ccum = 0;
  } else {
    cum = fexp(-xsq * (xsq * 0.5)) * fexp(-del * 0.5) * temp;
    ccum = 1.0 - cum;
  }
  // swap_tail: cum holds the upper tail for x > 0
  return x > 0 ? ccum : cum;
}

inline double pnorm_log(double x) { return pnorm_cody(x, true); }
inline double pnorm_lo(double x) { return pnorm_cody(x, false); }

// qnorm of a log probability lp <= 0, lower tail (Wichura AS 241, as R).
// It uses exp, log and expm1 of the C library, as R does, so that it returns
// R's value: the limits of a narrow cell are ill-conditioned in z (relative
// 1e-16 |z| / dz), so an ulp in z shows in small rectangles. qnorm
// is not on the hot paths of the kernel (it serves the count margins and the
// h-functions of mixed vines).
inline double qnorm_log(double lp) {
  if (std::isnan(lp)) return lp;
  if (lp > 0) return std::numeric_limits<double>::quiet_NaN();
  if (lp == 0) return M_INF;
  if (lp == -M_INF) return -M_INF;
  double p_ = std::exp(lp), q = p_ - 0.5, r, val;
  if (std::fabs(q) <= 0.425) {
    r = 0.180625 - q * q;
    val = q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r +
                    67265.770927008700853) * r + 45921.953931549871457) * r +
                  13731.693765509461125) * r + 1971.5909503065514427) * r +
                133.14166789178437745) * r + 3.387132872796366608) /
      (((((((r * 5226.495278852545925 + 28729.085735721942674) * r +
            39307.89580009271061) * r + 21213.794301586595867) * r +
          5394.1960214247511077) * r + 687.1870074920579083) * r +
        42.313330701600911252) * r + 1.0);
    return val;
  }
  double lpp = q <= 0 ? lp : std::log(-std::expm1(lp));  // log of the smaller tail
  r = std::sqrt(-lpp);
  if (r <= 5.0) {
    r += -1.6;
    val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r +
                0.24178072517745061177) * r + 1.27045825245236838258) * r +
              3.64784832476320460504) * r + 5.7694972214606914055) * r +
            4.6303378461565452959) * r + 1.42343711074968357734) /
      (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r +
            0.0151986665636164571966) * r + 0.14810397642748007459) * r +
          0.68976733498510000455) * r + 1.6763848301838038494) * r +
        2.05319162663775882187) * r + 1.0);
  } else if (r <= 27) {
    r += -5.0;
    val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r +
                0.0012426609473880784386) * r + 0.026532189526576123093) * r +
              0.29656057182850489123) * r + 1.7848265399172913358) * r +
            5.4637849111641143699) * r + 6.6579046435011037772) /
      (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r +
            1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r +
          0.0148753612908506148525) * r + 0.13692988092273580531) * r +
        0.59983220655588793769) * r + 1.0);
  } else {
    // r > 27 (p below exp(-729)): asymptotic expansion with Newton-like
    // corrections, as R >= 4.3; not reached by the kernel (log u >= -700)
    double s2 = -2.0 * lpp, x2 = s2 - std::log(2 * M_PI * s2);
    if (r < 36000.0) {
      x2 = s2 - std::log(2 * M_PI * x2) - 2.0 / (2.0 + x2);
      if (r < 840.0) {
        x2 = s2 - std::log(2 * M_PI * x2) + 2 * std::log1p(-(1 - 1 / (4 + x2)) / (2.0 + x2));
        if (r < 109.0) {
          x2 = s2 - std::log(2 * M_PI * x2) +
            2 * std::log1p(-(1 - (1 - 5 / (6 + x2)) / (4.0 + x2)) / (2.0 + x2));
          if (r < 55.0)
            x2 = s2 - std::log(2 * M_PI * x2) +
              2 * std::log1p(-(1 - (1 - (5 - 9 / (8.0 + x2)) / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2));
        }
      }
    }
    val = std::sqrt(x2);
  }
  return q < 0 ? -val : val;
}

// ---- gamma function (x > 0) ---------------------------------------------------------
static const double LN_SQRT_2PI_ = 0.9189385332046728;

inline double lgamma_pos(double x) {
  if (!(x > 0) || !(x < M_INF)) return std::lgamma(x);
  double shift = 0;
  if (x < 12) {
    double prod = 1;
    while (x < 12) { prod *= x; x += 1; }
    shift = flog(prod);
  }
  double ix = 1 / x, ix2 = ix * ix;
  double ser = ix * (1.0 / 12 + ix2 * (-1.0 / 360 + ix2 * (1.0 / 1260 + ix2 * (-1.0 / 1680 +
               ix2 * (1.0 / 1188 + ix2 * (-691.0 / 360360 + ix2 * (1.0 / 156 +
               ix2 * (-3617.0 / 122400))))))));
  return (x - 0.5) * flog(x) - x + LN_SQRT_2PI_ + ser - shift;
}

inline double digamma_pos(double x) {
  if (!(x > 0) || !(x < M_INF)) return std::numeric_limits<double>::quiet_NaN();
  double acc = 0;
  while (x < 12) { acc -= 1 / x; x += 1; }
  double ix2 = 1 / (x * x);
  double ser = ix2 * (-1.0 / 12 + ix2 * (1.0 / 120 + ix2 * (-1.0 / 252 + ix2 * (1.0 / 240 +
               ix2 * (-1.0 / 132 + ix2 * (691.0 / 32760 + ix2 * (-1.0 / 12)))))));
  return acc + flog(x) - 0.5 / x + ser;
}

// lgamma(a + 1/2) - lgamma(a), a > 0, without the cancellation of the two
// terms for large a (absolute error about 1e-16): recursion to a >= 12, then
// 0.5 log a + a log1p(1 / (2a)) - 1/2 + S(a + 1/2) - S(a), S the Stirling sum.
inline double stirling_sum(double x) {
  double ix = 1 / x, ix2 = ix * ix;
  return ix * (1.0 / 12 + ix2 * (-1.0 / 360 + ix2 * (1.0 / 1260 + ix2 * (-1.0 / 1680 +
         ix2 * (1.0 / 1188 + ix2 * (-691.0 / 360360 + ix2 * (1.0 / 156 +
         ix2 * (-3617.0 / 122400))))))));
}

inline double lgamma_half_diff(double a) {
  double acc = 0;
  if (a < 12) {
    double prod = 1;
    while (a < 12) { prod *= a / (a + 0.5); a += 1; }
    acc = flog(prod);
  }
  double h = 0.5 / a;
  return acc + 0.5 * flog(a) + 0.5 * (flog1p(h) / h - 1) + stirling_sum(a + 0.5) -
    stirling_sum(a);
}

// ---- Student t distribution -----------------------------------------------------------
// Constants of one degrees-of-freedom value: log B(a, 1/2) and its derivative
// in a (a = df / 2), and the log normalising constant of the density.
struct TConst {
  double df, lbeta, dlb, ldt;
};

inline TConst tconst_make(double df) {
  TConst c;
  double a = 0.5 * df;
  c.df = df;
  double D = lgamma_half_diff(a);
  c.lbeta = 0.5723649429247001 - D;  // lgamma(1/2) = log sqrt(pi)
  c.dlb = digamma_pos(a) - digamma_pos(a + 0.5);
  c.ldt = D - 0.5 * flog(df * M_PI);
  return c;
}

// The few df values of one likelihood call (nu, nu + 1, nu + 2) are cached
// per thread.
inline const TConst& tconst(double df) {
  static thread_local TConst cache[4] = {{-1, 0, 0, 0}, {-1, 0, 0, 0}, {-1, 0, 0, 0},
                                         {-1, 0, 0, 0}};
  static thread_local int next = 0;
  for (int i = 0; i < 4; ++i) if (cache[i].df == df) return cache[i];
  int i = next;
  next = (next + 1) & 3;
  cache[i] = tconst_make(df);
  return cache[i];
}

// continued fraction of the incomplete beta function (modified Lentz)
inline double betacf(double a, double b, double x) {
  const double FPMIN = 1e-300;
  double qab = a + b, qap = a + 1, qam = a - 1;
  double c = 1, d = 1 - qab * x / qap;
  if (std::fabs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  double h = d;
  for (int m = 1; m <= 5000; ++m) {
    int m2 = 2 * m;
    double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d;
    if (std::fabs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (std::fabs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d;
    if (std::fabs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (std::fabs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    double del = d * c;
    h *= del;
    if (std::fabs(del - 1) < 2e-16) break;
  }
  return h;
}

// log F_t(x; df) for x <= 0: F = I_w(df/2, 1/2) / 2, w = df / (df + x^2)
inline double pt_log_neg(double x, double df) {
  if (std::isnan(x) || std::isnan(df)) return x + df;
  if (x == 0) return -0.69314718055994531;
  if (x == -M_INF) return -M_INF;
  const TConst& tc = tconst(df);
  double a = 0.5 * df, x2 = x * x, den = df + x2;
  double w = df / den, wc = x2 / den;
  double lw = -flog1p(x2 / df), lwc = flog(wc);
  if (!(x2 < M_INF) || !(den < M_INF)) {  // |x| huge: w -> df / x^2
    lw = flog(df) - 2 * flog(-x);
    lwc = 0;
  }
  if (w < (a + 1) / (a + 2.5)) {
    double lI = a * lw + 0.5 * lwc - flog(a) - tc.lbeta + flog(betacf(a, 0.5, w));
    return lI - 0.69314718055994531;
  }
  double J = fexp(0.5 * lwc + a * lw - flog(0.5) - tc.lbeta) * betacf(0.5, a, wc);
  return flog1p(-J) - 0.69314718055994531;
}

// log F_t(x; df) (lower) or log(1 - F_t(x; df)) (upper)
inline double pt_log(double x, double df, bool lower) {
  double y = lower ? x : -x;  // log F_t(y)
  if (y <= 0) return pt_log_neg(y, df);
  double l = pt_log_neg(-y, df);
  return l > -0.69314718055994531 ? std::log(-std::expm1(l)) : flog1p(-fexp(l));
}

inline double dt_log(double x, double df) {
  return tconst(df).ldt - 0.5 * (df + 1) * flog1p(x * x / df);
}

// x <= 0 with log F_t(x; df) = lp (lp <= log 1/2): Newton steps on log F,
// in x near the centre and in log(-x) in the tail, safeguarded by bisection
inline double qt_log_neg(double lp, double df) {
  if (std::isnan(lp) || std::isnan(df)) return lp + df;
  if (lp >= -0.69314718055994531) return 0.0;
  if (lp == -M_INF) return -M_INF;
  // starting values: Cornish-Fisher from the normal quantile, and the tail
  // approximation log F = ldt + ((df - 1) / 2) log(df) - df log(-x) - log(df)
  double z = qnorm_log(lp), z2 = z * z;
  double x0 = z + z * (z2 + 1) / (4 * df) + z * ((5 * z2 + 16) * z2 + 3) / (96 * df * df);
  const TConst& tc = tconst(df);
  double xt = -fexp((tc.ldt + 0.5 * (df - 1) * flog(df) - flog(df) - lp) / df);
  double g0 = pt_log_neg(x0, df) - lp, gt = pt_log_neg(xt, df) - lp;
  double x = std::fabs(gt) < std::fabs(g0) ? xt : x0, g = std::fabs(gt) < std::fabs(g0) ? gt : g0;
  if (!(x < 0) || !std::isfinite(x)) { x = -1; g = pt_log_neg(x, df) - lp; }
  // bracket [lo, hi] in x: g(lo) < 0 < g(hi), g increasing. Halley steps
  // (cubic convergence): once a step is below 1e-6 relative, the error of the
  // new point is below 1e-17 and the iteration stops without a further pt.
  double lo = -M_INF, hi = 0;
  if (g < 0) lo = x; else hi = x;
  for (int it = 0; it < 200; ++it) {
    double r = fexp(dt_log(x, df) - (g + lp));  // d log F / dx
    double sf = -(df + 1) * x / (df + x * x);    // f' / f
    double xn, rel;
    if (x < -1) {  // in y = log(-x)
      double gy = r * x, gyy = gy * (x * (sf - r) + 1);
      double dy = -2 * g * gy / (2 * gy * gy - g * gyy);
      if (!std::isfinite(dy)) dy = -g / gy;
      xn = x * fexp(dy);
      rel = std::fabs(dy);
    } else {
      double gxx = r * (sf - r);
      double dx = -2 * g * r / (2 * r * r - g * gxx);
      if (!std::isfinite(dx)) dx = -g / r;
      xn = x + dx;
      rel = std::fabs(dx) / std::max(std::fabs(xn), 1e-300);
    }
    if (!(xn > lo && xn < hi) || !std::isfinite(xn)) {  // bisection
      if (lo == -M_INF) xn = std::min(2 * hi, -1.0) * 2;
      else xn = lo < -1 && hi < -1 ? -std::sqrt(lo * hi) : 0.5 * (lo + hi);
      if (!(xn > lo && xn < hi)) xn = 0.5 * (lo + hi);
      rel = 1;
    }
    if (rel < 1e-6) return xn;
    double gn = pt_log_neg(xn, df) - lp;
    x = xn;
    g = gn;
    if (g == 0) return x;
    if (g < 0) lo = x; else hi = x;
    if (hi - lo <= 4e-16 * std::fabs(x)) return x;
  }
  return x;
}

// qt of a log probability: lower = true, x = qt(lp, df, log.p = TRUE) for
// lp <= log 1/2 (x <= 0); lower = false, x = -qt(lp, df, log.p = TRUE)
inline double qt_log(double lp, double df, bool lower) {
  double q;
  if (lp > -0.69314718055994531) {  // upper half: by symmetry
    double lc = lp > -0.69314718055994531 ? flog(-fexpm1(lp)) : flog1p(-fexp(lp));
    q = -qt_log_neg(lc, df);
  } else {
    q = qt_log_neg(lp, df);
  }
  return lower ? q : -q;
}

}  // namespace fm
}  // namespace mcop

#endif
