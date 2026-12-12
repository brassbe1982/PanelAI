# Model D: first stage, rank control, skewness and kurtosis factors of the
# within residual, the reference kappa table and the rank-step influence
# term, with analytic oracles.

# Within residuals of N x T iid innovations from `gen`, ranked over all rows.
within_draw <- function(N, T, gen) {
  e <- matrix(gen(N * T), N, T)
  xdd <- as.vector(t(e - rowMeans(e)))
  g <- rep(seq_len(N), each = T)
  list(xdd = xdd, g = g, nu = .cfcop_rank_control(xdd, rep(T, N * T))$nu)
}

# Standardised innovation laws of the reference kappa table.
gens <- list(
  exponential = function(n) stats::rexp(n) - 1,
  chi2_3 = function(n) (stats::rchisq(n, 3) - 3) / sqrt(6),
  gamma_3 = function(n) (stats::rgamma(n, 3) - 3) / sqrt(3),
  lognormal = function(n) stats::rlnorm(n, 0, 0.5),
  t5 = function(n) stats::rt(n, 5),
  laplace = function(n) stats::rexp(n) * sample(c(-1, 1), n, TRUE),
  uniform = function(n) stats::runif(n),
  normal = function(n) stats::rnorm(n))

# Raw kappa = 1 - corr^2(e, qnorm(F(e))) by quadrature over the quantile
# function, u in (0, 1).
kappa_raw <- function(qf) {
  f <- function(h) stats::integrate(h, 0, 1, rel.tol = 1e-12, subdivisions = 2000L)$value
  m <- f(function(u) qf(u))
  v <- f(function(u) (qf(u) - m)^2)
  cz <- f(function(u) (qf(u) - m) * stats::qnorm(u))
  1 - cz^2 / v
}

test_that("Model D raw kappa column of the reference table by quadrature", {
  k <- c(
    exponential = kappa_raw(stats::qexp),
    chi2_3 = kappa_raw(function(u) stats::qchisq(u, 3)),
    gamma_3 = kappa_raw(function(u) stats::qgamma(u, 3)),
    lognormal = kappa_raw(function(u) stats::qlnorm(u, 0, 0.5)),
    t5 = kappa_raw(function(u) stats::qt(u, 5)),
    laplace = kappa_raw(function(u) ifelse(u < 0.5, log(2 * u), -log(2 * (1 - u)))),
    uniform = kappa_raw(function(u) u))
  # reference values (4 decimals)
  ref <- c(exponential = 0.1842, chi2_3 = 0.1310, gamma_3 = 0.0698, lognormal = 0.1198,
           t5 = 0.0330, laplace = 0.0370, uniform = 0.0451)
  expect_lt(max(abs(k[names(ref)] - ref)), 6e-4)
  # 1/kappa against Breitung et al. (2024, Table 1): 5.43 and 14.3
  expect_equal(unname(1 / k[c("exponential", "gamma_3")]), c(5.43, 14.3), tolerance = 0.01)
})

test_that("Model D kappa_hat at T = 3, N = 1e5 (normal and exponential innovations)", {
  skip_on_cran()
  set.seed(606)
  w <- within_draw(1e5, 3, gens$normal)
  kn <- .cfcop_kappa(w$xdd, w$nu, w$g, rep(3L, length(w$g)))[["3"]]
  expect_lt(kn, 1e-3)
  w <- within_draw(1e5, 3, gens$exponential)
  ke <- .cfcop_kappa(w$xdd, w$nu, w$g, rep(3L, length(w$g)))[["3"]]
  expect_lt(abs(ke - 0.024), 0.003)
})

test_that("Model D kappa_hat against the T columns of the reference table (2e5 entities)", {
  skip_on_cran()
  tab <- rbind(exponential = c(0.037, 0.024, 0.045), chi2_3 = c(0.020, 0.014, 0.034),
               gamma_3 = c(0.007, 0.006, 0.020), lognormal = c(0.028, 0.020, 0.037),
               t5 = c(0.016, 0.012, 0.016), laplace = c(0.014, 0.010, 0.014),
               uniform = c(0.007, 0.004, 0.008), normal = c(0, 0, 0))
  colnames(tab) <- c("2", "3", "5")
  set.seed(1717)
  for (dn in rownames(tab)) for (TT in c(2L, 3L, 5L)) {
    w <- within_draw(2e5, TT, gens[[dn]])
    k <- .cfcop_kappa(w$xdd, w$nu, w$g, rep(TT, length(w$g)))[[as.character(TT)]]
    tol <- if (dn == "t5") 0.01 else 0.005
    expect_lt(abs(k - tab[dn, as.character(TT)]), tol)
  }
  # exponential at T = 2: equal to the raw Laplace value
  w <- within_draw(2e5, 2L, gens$exponential)
  k2 <- .cfcop_kappa(w$xdd, w$nu, w$g, rep(2L, length(w$g)))[["2"]]
  expect_lt(abs(k2 - 0.0370), 0.003)
})

test_that("Model D skewness and kurtosis factors of the within residual", {
  skip_on_cran()
  set.seed(77)
  fac <- function(T) c(skew = (T - 2) / sqrt(T * (T - 1)), kurt = (T^2 - 3 * T + 3) / (T * (T - 1)))
  # exact factors
  expect_equal(unname(fac(2)), c(0, 0.5))
  expect_equal(unname(round(fac(3), 3)), c(0.408, 0.5))
  expect_equal(unname(round(fac(4), 3)), c(0.577, 0.583))
  laws <- list(exponential = c(2, 6), chi2_3 = c(sqrt(8 / 3), 4))
  for (dn in names(laws)) for (TT in c(2L, 3L, 4L, 10L)) {
    Ne <- 2e5
    e <- matrix(gens[[dn]](Ne * TT), Ne, TT)
    xdd <- e - rowMeans(e)
    # batch means over 20 groups of entities for the Monte Carlo standard error
    bm <- t(vapply(split(seq_len(Ne), rep(1:20, length.out = Ne)), function(i)
      .cfcop_moments(as.vector(xdd[i, ])), c(skew = 0, exkurt = 0)))
    est <- .cfcop_moments(as.vector(xdd))
    se <- apply(bm, 2, sd) / sqrt(20)
    pred <- laws[[dn]] * fac(TT)
    expect_lt(abs(est[["skew"]] - pred[["skew"]]), 3 * se[["skew"]] + 1e-3)
    expect_lt(abs(est[["exkurt"]] - pred[["kurt"]]), 3 * se[["exkurt"]] + 1e-3)
  }
})

test_that("Model D: T = 2 antisymmetry of the all-rows ranks", {
  set.seed(72)
  w <- within_draw(5e4, 2L, gens$exponential)
  nu <- matrix(w$nu, ncol = 2L, byrow = TRUE)
  expect_lt(max(abs(nu[, 1L] + nu[, 2L])), 1e-10)
  expect_lt(max(abs(as.vector(gmean(w$nu, w$g)))), 1e-10)
})

test_that("Model D ranks by T_i group are standard normal scores within each group", {
  set.seed(10)
  Ti <- sample(2:4, 6000, TRUE)
  g <- rep(seq_along(Ti), Ti)
  xdd <- unlist(lapply(Ti, function(t) { e <- rexp(t); e - mean(e) }))
  grp <- Ti[g]
  ctl <- .cfcop_rank_control(xdd, grp)
  for (tv in 2:4) {
    r <- grp == tv
    expect_lt(abs(mean(ctl$nu[r])), 1e-12)
    expect_lt(abs(var(ctl$nu[r]) - 1), 1e-2)
    expect_equal(sort(ctl$V[r]), seq_len(sum(r)) / (sum(r) + 1))
  }
})

test_that("Model D phiF by sorting equals the O(n^2) double sum", {
  set.seed(18)
  mk <- function(Ti) {
    g <- rep(seq_along(Ti), Ti)
    xdd <- unlist(lapply(Ti, function(t) { e <- rexp(t); e - mean(e) }))
    list(g = g, xdd = xdd, grp = Ti[g], A = matrix(rnorm(length(g) * 3), ncol = 3))
  }
  for (Ti in list(rep(2L, 40), rep(3L, 30), sample(2:3, 40, TRUE))) {
    f <- mk(Ti)
    a <- .cfcop_phiF(f$A, f$xdd, f$grp, f$g, length(Ti))
    b <- .cfcop_phiF_slow(f$A, f$xdd, f$grp, f$g, length(Ti))
    expect_lt(max(abs(a - b)), 1e-12)
    # centred: the influence terms sum to zero
    expect_lt(max(abs(colSums(a))), 1e-12)
  }
  # ties (allow_ties): the sorted and the double sum agree
  f <- mk(rep(3L, 20))
  f$xdd <- round(f$xdd, 1)
  expect_lt(max(abs(.cfcop_phiF(f$A, f$xdd, f$grp, f$g, 20) -
                      .cfcop_phiF_slow(f$A, f$xdd, f$grp, f$g, 20))), 1e-12)
})

test_that("Shapiro-Francia reference p-value is in range", {
  set.seed(3)
  r <- .cfcop_sf_test(rnorm(200))
  expect_true(r[["W"]] > 0.95 && r[["W"]] <= 1)
  expect_true(r[["p.value"]] > 0 && r[["p.value"]] <= 1)
  expect_lt(.cfcop_sf_test(rexp(2000))[["p.value"]], 1e-6)
})

test_that("Model D: the bootstrap p-value of the diagnostic is uniform under normal innovations", {
  skip_on_cran()
  set.seed(1170)
  N <- 60
  T <- 3
  g <- rep(seq_len(N), each = T)
  Ti <- rep(T, N)
  pv <- vapply(seq_len(200), function(r) {
    z <- rnorm(N * T)
    x <- 0.5 * z + rnorm(N)[g] + rnorm(N * T)
    Zt <- within_tf(matrix(z, ncol = 1, dimnames = list(NULL, "z")), g, Ti)
    xt <- as.vector(within_tf(x, g, Ti))
    xdd <- .cfcop_within_ols(xt, Zt)$resid
    grp <- rep(T, N * T)
    prep <- list(g = g, grp = grp, xdd = xdd, nu = .cfcop_rank_control(xdd, grp)$nu, Ti = Ti,
                 pos = rep(seq_len(T), N), n = N * T, Zt = Zt, tie_share = 0)
    .cfcop_diagnostics(prep, R = 99L, seed = r)$table$p.value[1L]
  }, 0)
  expect_gt(suppressWarnings(stats::ks.test(pv, "punif"))$p.value, 0.01)
})
