# Model B reference implementation: quadrature nodes and the bivariate copula
# kernel.

test_that("Golub-Welsch Gauss-Hermite and Gauss-Legendre rules are exact", {
  # Small rules with known nodes and weights.
  g2 <- .mcop_gauss_hermite(2)
  expect_equal(g2$x, c(-1, 1) / sqrt(2), tolerance = 1e-15)
  expect_equal(g2$w, rep(sqrt(pi) / 2, 2), tolerance = 1e-15)
  l3 <- .mcop_gauss_legendre(3)
  expect_equal(l3$x, c(-sqrt(3 / 5), 0, sqrt(3 / 5)), tolerance = 1e-15)
  expect_equal(l3$w, c(5, 8, 5) / 9, tolerance = 1e-15)
  # Exactness up to degree 2n - 1; the top moment depends on the smallest
  # weights, so it also checks their relative accuracy.
  for (n in c(1, 3, 7, 11, 20, 40, 61)) {
    gh <- .mcop_gauss_hermite(n)
    expect_equal(length(gh$x), n)
    expect_equal(gh$x, -rev(gh$x))
    j <- 0:(n - 1)
    ev <- colSums(gh$w * outer(gh$x, 2 * j, `^`))
    od <- colSums(gh$w * outer(gh$x, 2 * j + 1, `^`))
    expect_lt(max(abs(ev / gamma(j + 0.5) - 1)), 1e-13)
    expect_lt(max(abs(od) / gamma(j + 1)), 1e-12)
    gl <- .mcop_gauss_legendre(n)
    ev <- colSums(gl$w * outer(gl$x, 2 * j, `^`))
    expect_lt(max(abs(ev * (2 * j + 1) / 2 - 1)), 1e-14)
  }
  # Not exact beyond degree 2n - 1 (the rule has exactly n nodes).
  gh <- .mcop_gauss_hermite(3)
  expect_gt(abs(sum(gh$w * gh$x^6) - gamma(3.5)), 1e-3)
})

test_that("Phi2 (BVND port) agrees with a one-dimensional integral and mvtnorm", {
  set.seed(11)
  h <- rnorm(40, sd = 2)
  k <- rnorm(40, sd = 2)
  for (r in c(-0.999, -0.97, -0.5, -0.1, 0, 0.2, 0.8, 0.93, 0.999)) {
    p <- .mcop_phi2(h, k, r)
    s <- sqrt(1 - r^2)
    ref <- vapply(seq_along(h), function(i)
      stats::integrate(function(x) stats::dnorm(x) * stats::pnorm((k[i] - r * x) / s),
                       -Inf, h[i], rel.tol = 1e-13, abs.tol = 1e-16)$value, 0)
    expect_lt(maxabs(p, ref), 1e-12)
  }
  expect_equal(.mcop_phi2(c(-Inf, Inf, 1), c(1, Inf, -Inf), 0.3),
               c(0, 1, 0))
  expect_equal(.mcop_phi2(0.3, Inf, 0.5), pnorm(0.3))
  skip_if_not_installed("mvtnorm")
  for (r in c(-0.97, -0.5, 0.2, 0.8, 0.95, 0.999)) {
    ref <- vapply(seq_along(h), function(i)
      mvtnorm::pmvnorm(upper = c(h[i], k[i]), corr = matrix(c(1, r, r, 1), 2),
                       algorithm = mvtnorm::TVPACK(abseps = 1e-14))[1], 0)
    expect_lt(maxabs(.mcop_phi2(h, k, r), ref), 1e-14)
  }
})

test_that("h-functions are derivatives of C, the density of h (all families, rotations)", {
  set.seed(1)
  fg <- fam_grid()
  u1 <- runif(200, 0.02, 0.98)
  u2 <- runif(200, 0.02, 0.98)
  st <- 1e-5
  for (j in seq_len(nrow(fg))) {
    cp <- cop_(fg$family[j], fg$par[j], fg$rotation[j], nu = 4)
    np <- if (cp$family == "t") 40 else 200       # t: C by the pivot device
    i <- seq_len(np)
    a1 <- ua_(u1[i]); a2 <- ua_(u2[i])
    C <- function(x1, x2) .mcop_C(cp, ua_(x1), ua_(x2))
    h12 <- exp(.mcop_h12(cp, a1, a2)$lu)
    h21 <- exp(.mcop_h21(cp, a1, a2)$lu)
    fd2 <- (C(u1[i], u2[i] + st) - C(u1[i], u2[i] - st)) / (2 * st)
    fd1 <- (C(u1[i] + st, u2[i]) - C(u1[i] - st, u2[i])) / (2 * st)
    expect_lt(maxabs(h12, fd2), 1e-6)
    expect_lt(maxabs(h21, fd1), 1e-6)
    dens <- exp(.mcop_logc(cp, a1, a2))
    fdc <- (exp(.mcop_h12(cp, ua_(u1[i] + st), a2)$lu) -
              exp(.mcop_h12(cp, ua_(u1[i] - st), a2)$lu)) / (2 * st)
    # Note: relative to max(c, 1e-3); where the density is
    # tiny (1e-12 off the diagonal of Clayton 8) the difference quotient of
    # h has absolute rounding noise of about 1e-11.
    expect_lt(max(abs(dens - fdc) / pmax(dens, 1e-3)), 1e-5)
  }
})

test_that("boundary rules, symmetry, inverse h-functions, two tails", {
  fg <- fam_grid()
  set.seed(2)
  u <- runif(100, 0.001, 0.999)
  w <- runif(100, 0.001, 0.999)
  z0 <- ua_(rep(0, 100))
  o1 <- ua_(rep(1, 100))
  a <- ua_(u)
  for (j in seq_len(nrow(fg))) {
    cp <- cop_(fg$family[j], fg$par[j], fg$rotation[j], nu = 4)
    expect_identical(.mcop_C(cp, z0, a), rep(0, 100))
    expect_identical(.mcop_C(cp, a, z0), rep(0, 100))
    expect_identical(.mcop_C(cp, o1, a), exp(a$lu))
    expect_identical(.mcop_C(cp, a, o1), exp(a$lu))
    expect_identical(exp(.mcop_h12(cp, z0, a)$lu), rep(0, 100))
    expect_identical(exp(.mcop_h12(cp, o1, a)$lu), rep(1, 100))
    expect_identical(exp(.mcop_h21(cp, a, z0)$lu), rep(0, 100))
    expect_identical(exp(.mcop_h21(cp, a, o1)$lu), rep(1, 100))
    h <- .mcop_h12(cp, a, ua_(rev(u)))
    expect_lt(max(abs(exp(h$lu) + exp(h$ls) - 1)), 1e-14)
    # inverse h-functions (simulator)
    x <- .mcop_hinv12(cp, w, u)
    expect_lt(maxabs(exp(.mcop_h12(cp, ua_(x), a)$lu), w), 1e-10)
    x <- .mcop_hinv21(cp, w, u)
    expect_lt(maxabs(exp(.mcop_h21(cp, a, ua_(x))$lu), w), 1e-10)
    if (cp$rotation == 0 && cp$family != "t") {
      expect_lt(maxabs(.mcop_C(cp, a, ua_(rev(u))), .mcop_C(cp, ua_(rev(u)), a)), 1e-14)
    }
  }
  cp <- cop_("t", 0.4, nu = 5)
  expect_lt(maxabs(.mcop_C(cp, ua_(u[1:10]), ua_(rev(u)[1:10])),
                   .mcop_C(cp, ua_(rev(u)[1:10]), ua_(u[1:10]))), 1e-12)
})

test_that("Kendall's tau formulas equal 1 - 4 int h12 h21; rotations 90/270 change the sign", {
  skip_on_cran()   # about 15 s
  # tau = 4 int C dC - 1 = 1 - 4 int int h12 h21 du1 du2, on the normal scale.
  gl <- .mcop_gauss_legendre(16)
  br <- seq(-8.3, 8.3, length.out = 67)
  z <- as.vector(outer(gl$x, diff(br) / 2) + rep((br[-1] + br[-67]) / 2, each = 16))
  w <- as.vector(outer(gl$w, diff(br) / 2)) * dnorm(z)
  zz <- expand.grid(z1 = z, z2 = z)
  ww <- as.vector(outer(w, w))
  a1 <- .mcop_ua_z(zz$z1)
  a2 <- .mcop_ua_z(zz$z2)
  cases <- list(cop_("gaussian", 0.5), cop_("t", -0.4, nu = 5), cop_("clayton", 1.5),
                cop_("gumbel", 1.6), cop_("frank", 4), cop_("frank", -3),
                cop_("clayton", 1.5, 90), cop_("gumbel", 1.6, 270),
                cop_("clayton", 1.5, 180))
  for (cp in cases) {
    tau_int <- 1 - 4 * sum(ww * exp(.mcop_h12(cp, a1, a2)$lu + .mcop_h21(cp, a1, a2)$lu))
    expect_lt(abs(tau_int - .mcop_tau(cp)), 1e-6)
  }
  expect_equal(.mcop_tau(cop_("clayton", 2, 90)), -.mcop_tau(cop_("clayton", 2)))
  expect_equal(.mcop_tau(cop_("gumbel", 2, 270)), -.mcop_tau(cop_("gumbel", 2)))
  expect_equal(.mcop_tau(cop_("gumbel", 2, 180)), .mcop_tau(cop_("gumbel", 2)))
})

test_that("limits of the families", {
  set.seed(4)
  u1 <- runif(200, 0.001, 0.999)
  u2 <- runif(200, 0.001, 0.999)
  a1 <- ua_(u1); a2 <- ua_(u2)
  l1 <- log(u1); l2 <- log(u2)
  ind <- cop_("independence")
  vals <- function(cp) list(C = .mcop_C(cp, a1, a2), h = exp(.mcop_h12(cp, a1, a2)$lu),
                            c = exp(.mcop_logc(cp, a1, a2)))
  I <- vals(ind)
  th <- 1e-9
  # Clayton and Frank at theta = 1e-9: independence to 1e-8, and the
  # theta-derivatives equal the coefficients of the first-order expansions.
  cl <- vals(cop_("clayton", th))
  fr <- vals(cop_("frank", th))
  for (nm in c("C", "h", "c")) {
    expect_lt(maxabs(cl[[nm]], I[[nm]]), 1e-8)
    expect_lt(maxabs(fr[[nm]], I[[nm]]), 1e-8)
  }
  coef_cl <- list(C = u1 * u2 * l1 * l2, h = u1 * l1 * (1 + l2), c = (1 + l1) * (1 + l2))
  coef_fr <- list(C = u1 * u2 * (1 - u1) * (1 - u2) / 2,
                  h = u1 * (1 - u1) * (1 - 2 * u2) / 2,
                  c = (1 - 2 * u1) * (1 - 2 * u2) / 2)
  # Note: the theta-derivative check concerns the analytic
  # derivatives of the compiled code. Here it is checked by difference quotients at
  # theta = 1e-9, which rounding limits to about 2e-6 for the Clayton
  # density (log c carries an absolute rounding error of about 1e-15).
  for (nm in c("C", "h", "c")) {
    tol <- c(C = 1e-6, h = 5e-6, c = 1e-5)[[nm]]
    expect_lt(maxabs((cl[[nm]] - I[[nm]]) / th, coef_cl[[nm]]), tol)
    expect_lt(maxabs((fr[[nm]] - I[[nm]]) / th, coef_fr[[nm]]), tol)
  }
  # below the switch points (first-order expansions)
  for (cp in list(cop_("clayton", 1e-12), cop_("frank", 1e-12), cop_("frank", -1e-12))) {
    v <- vals(cp)
    for (nm in c("C", "h", "c")) expect_lt(maxabs(v[[nm]], I[[nm]]), 1e-10)
  }
  # Gumbel theta = 1 and Gaussian rho = 0: 1e-13
  for (cp in list(cop_("gumbel", 1), cop_("gaussian", 0))) {
    v <- vals(cp)
    for (nm in c("C", "h", "c")) expect_lt(maxabs(v[[nm]], I[[nm]]), 1e-13)
  }
  # t with nu = 1e6 against the Gaussian: 1e-5 (C on a subset: pivot device)
  g <- cop_("gaussian", 0.6)
  t6 <- cop_("t", 0.6, nu = 1e6)
  expect_lt(maxabs(exp(.mcop_h12(t6, a1, a2)$lu), exp(.mcop_h12(g, a1, a2)$lu)), 1e-5)
  expect_lt(maxabs(exp(.mcop_logc(t6, a1, a2)), exp(.mcop_logc(g, a1, a2))), 1e-5)
  i <- 1:20
  expect_lt(maxabs(.mcop_C(t6, .mcop_ua_sub(a1, i), .mcop_ua_sub(a2, i)),
                   .mcop_C(g, .mcop_ua_sub(a1, i), .mcop_ua_sub(a2, i))), 1e-5)
})

test_that("stable forms against 1300-digit values (arguments down to 1e-40)", {
  # Reference: tests/testthat/fixtures/modelB_kernel_mp.csv, written by
  # inst/validation/mp_kernel_reference.py (textbook formulas, mpmath).
  # The values are read as text and converted as mantissa times a power of
  # ten. R's own conversion of the whole string scales the 20-digit integer
  # mantissa by 10^(e - 19), which is subnormal for e below -289 where long
  # double is double (arm64): it reads -8.4308949234692080583e-300 with a
  # relative error of 1.1e-5 there. Here both factors are normal numbers.
  ref <- utils::read.csv(test_path("fixtures", "modelB_kernel_mp.csv"),
                         colClasses = c("character", "numeric", "integer", "integer",
                                        rep("character", 4)))
  mp_num <- function(s) {
    e <- as.numeric(ifelse(grepl("e", s, fixed = TRUE), sub("^.*e", "", s), "0"))
    h <- trunc(e / 2)
    as.numeric(sub("e.*$", "", s)) * 10^h * 10^(e - h)
  }
  for (q in c("C", "lh", "lhc", "logc")) {
    x <- mp_num(ref[[q]])
    # a check of the conversion: the values of R's own conversion where its
    # scaling stays in the normal range
    big <- abs(x) > 1e-280
    expect_lt(max(abs(x[big] / as.numeric(ref[[q]][big]) - 1)), 1e-13)
    ref[[q]] <- x
  }
  d <- c(1e-40, 1e-20, 1e-8, 1e-3)
  lu <- c(log(c(d, 0.3, 0.5)), log1p(-rev(d)))
  ls <- c(log1p(-c(d, 0.3, 0.5)), log(rev(d)))
  a1 <- .mcop_ua(lu[ref$i1], ls[ref$i1])
  a2 <- .mcop_ua(lu[ref$i2], ls[ref$i2])
  for (key in unique(paste(ref$family, ref$theta))) {
    s <- which(paste(ref$family, ref$theta) == key)
    cp <- cop_(ref$family[s[1]], ref$theta[s[1]])
    b1 <- .mcop_ua_sub(a1, s); b2 <- .mcop_ua_sub(a2, s)
    C <- .mcop_C(cp, b1, b2)
    h <- .mcop_h12(cp, b1, b2)
    lc <- .mcop_logc(cp, b1, b2)
    expect_lt(max(abs(C / ref$C[s] - 1)), 1e-11, label = paste(key, "C"))
    # log h and log(1 - h): relative error, where the value is inside the
    # clamp range of the boundary rules (|log| <= 700, |log| > 1e-300).
    for (q in c("lh", "lhc")) {
      r <- ref[[q]][s]
      v <- if (q == "lh") h$lu else h$ls
      ok <- r > -700 & abs(r) > 1e-300
      expect_lt(max(abs(v[ok] / r[ok] - 1)), 1e-11, label = paste(key, q))
      expect_true(all(v[!ok] <= -700 + 1e-9 | abs(v[!ok]) < 1e-300))
    }
    # log c: relative error of c where |log c| < 1, of log c otherwise
    # Note: a relative error of log c is meaningless where
    # log c is near 0 (theta = 1e-7); there the error of c itself is used.
    expect_lt(max(abs(lc - ref$logc[s]) / pmax(1, abs(ref$logc[s]))), 1e-11,
              label = paste(key, "logc"))
  }
})
