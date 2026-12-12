# Model D: (a) the tail of the simulator's F_T, (b) the weak-identification warning,
# (c) both versions of T0 and the argument `default` of exog_test().

test_that("Model D simulator (F_T tail): the two-wave simulator gives finite outcomes at known seeds", {
  # Monte Carlo design (Gaussian, chi2_3, rho_x = 0.6, N = 2000, T = 2),
  # replications 132 and 151: seed 100000 * 452 + r. Up to 0.2.0 one row of each sample had a
  # within residual beyond the tabulated F_T (6.18 and 5.47), whose linear extrapolation gave
  # the control scores 45.4 and 13.5, V = 1 and an infinite outcome.
  for (r in c(132L, 151L)) {
    d <- panel_cfcop_sim(N = 2000, T = 2, margins = "gaussian", rho_x = 0.6, e_dist = "chi2_3",
                         instrument = FALSE, seed = 452L * 100000L + r)
    lat <- attr(d, "latent")
    expect_true(all(is.finite(d$y1)), label = paste("replication", r))
    expect_lt(max(abs(lat$nu)), 5)
    expect_true(all(lat$V > 0 & lat$V < 1))
  }
})

test_that("Model D simulator: F_T tail is continuous, monotone and close to the exact law", {
  invisible(.cfcop_FT_score(0, "chi2_3", 2L))
  tab <- .cfcop_cache[["chi2_3_2"]]
  x <- tab$x
  m <- length(x)
  # inside the table: the interpolation of 0.2.0, unchanged
  u <- seq(x[1L], x[m], length.out = 101L)
  expect_identical(.cfcop_FT_score(u, "chi2_3", 2L),
                   stats::approx(x, tab$z, xout = u, rule = 2, ties = mean)$y)
  # continuous at both ends, monotone and finite far beyond them
  expect_equal(.cfcop_FT_score(x[m] * (1 + 1e-12), "chi2_3", 2L), 4.4, tolerance = 1e-9)
  expect_equal(.cfcop_FT_score(x[1L] * (1 + 1e-12), "chi2_3", 2L), -4.4, tolerance = 1e-9)
  g <- c(seq(x[m], x[m] + 50, length.out = 200L), 1e3, 1e6)
  s <- .cfcop_FT_score(g, "chi2_3", 2L)
  expect_true(all(is.finite(s)) && all(diff(s) > 0))
  expect_equal(.cfcop_FT_score(-g, "chi2_3", 2L), -s)
  # the exact normal score of xdd = (X1 - X2) / (2 sqrt 6), X1, X2 iid chi2_3
  exact <- function(a) {
    p <- stats::integrate(function(v) stats::dchisq(v, 3) *
                            stats::pchisq(v + 2 * sqrt(6) * a, 3, lower.tail = FALSE),
                          0, Inf, rel.tol = 1e-10)$value
    stats::qnorm(p, lower.tail = FALSE)
  }
  for (a in c(6.18, 8, 10)) expect_lt(abs(.cfcop_FT_score(a, "chi2_3", 2L) - exact(a)), 0.3)
})

test_that("Model D simulator: Pareto tail for t5 (exact law at T = 2)", {
  invisible(.cfcop_FT_score(0, "t5", 2L))
  x <- .cfcop_cache[["t5_2"]]$x
  m <- length(x)
  g <- c(seq(x[m], x[m] + 200, length.out = 400L), 1e4, 1e8)
  s <- .cfcop_FT_score(g, "t5", 2L)
  expect_true(all(is.finite(s)) && all(diff(s) > 0))
  expect_equal(.cfcop_FT_score(x[m] * (1 + 1e-12), "t5", 2L), 4.4, tolerance = 1e-9)
  # exact normal score of xdd = (e1 - e2) / 2, e = t5 / sqrt(5 / 3)
  k <- sqrt(5 / 3)
  exact <- function(a) {
    p <- stats::integrate(function(e) stats::dt(e * k, 5) * k *
                            stats::pt((e + 2 * a) * k, 5, lower.tail = FALSE),
                          -Inf, Inf, rel.tol = 1e-10)$value
    stats::qnorm(p, lower.tail = FALSE)
  }
  # exact scores about 5, 5.5 and 6; an exponential tail gave 5.69, 7.26 and 9.61 here
  for (a in c(14.23, 24.45, 44.16)) expect_lt(abs(.cfcop_FT_score(a, "t5", 2L) - exact(a)), 0.3)
})

test_that("Model D simulator: outcomes stay finite where the outcome uniform rounds to 1", {
  # a control score far in the tail (stand-in for the old extrapolation) makes U = 1
  local_mocked_bindings(.cfcop_FT_score = function(u, dist, T) 60 * u)
  d <- panel_cfcop_sim(N = 300, T = 3, margins = c("gaussian", "poisson"), rho_x = 0.9,
                       e_dist = "chi2_3", seed = 11)
  lat <- attr(d, "latent")
  expect_true(any(lat$U >= 1))
  expect_true(all(is.finite(d$y1)) && all(is.finite(d$y2)))
  # the Gaussian outcome at those rows is eta + sigma times the score of the link itself,
  # far in the tail (the score is 0.9 nu + sqrt(0.19) qnorm(W) with nu > 7)
  top <- which(lat$U[, 1L] >= 1)
  expect_true(all(d$y1[top] > 3))
  expect_true(all(d$y1[lat$U[, 1L] <= 0] < -3))
  dt <- panel_cfcop_sim(N = 300, T = 3, margins = "tobit", rho_x = 0.9, e_dist = "chi2_3",
                        seed = 12)
  expect_true(all(is.finite(dt$y1)))
})

test_that("Model D weak identification: warning on the effective rows n_eff", {
  expect_identical(.cfcop_weak_neff("gaussian"), 100)
  expect_identical(.cfcop_weak_neff(c("probit", "gaussian")), 200)
  expect_identical(.cfcop_weak_neff("oprobit"), 200)
  expect_identical(.cfcop_weak_neff(c("poisson", "tobit")), 100)
  d <- panel_cfcop_sim(N = 150, T = 3, margins = "gaussian", e_dist = "exponential", seed = 21)
  fit <- cf_fit(d, "gaussian", vcov = "naive", n_starts = c(margin = 1),
                control = list(diag_R = 0L))
  tab <- fit$diagnostics$table
  expect_true("n_eff" %in% names(tab))
  expect_equal(tab$n_eff, tab$rows * tab$kappa)
  expect_equal(tab$n_eff, tab$rows / tab$VIF)
  ne <- tab$n_eff[nrow(tab)]
  # VIF far above the old convention 10
  expect_gt(tab$VIF[nrow(tab)], 10)
  below <- cf_diagnostics(fit, R = 0L, min_neff = ne + 1)
  above <- cf_diagnostics(fit, R = 0L, min_neff = ne - 1)
  expect_true(below$weak)
  expect_false(above$weak)
  expect_true(any(grepl("weakly identified: effective rows", below$warnings)))
  expect_false(any(grepl("weakly identified", above$warnings)))
  expect_identical(cf_diagnostics(fit, R = 0L)$min_neff, 100)
  expect_output(print(below), "weak-identification warning below")
  expect_error(cf_diagnostics(fit, R = 0L, min_neff = -1), "min_neff")
  expect_error(cf_diagnostics(fit, R = 0L, min_neff = c(1, 2)), "min_neff")
  # the fit's own warning follows the default threshold
  w <- fit$warnings
  expect_identical(any(grepl("weakly identified", w)), ne < 100)
  # E3 does not carry the warning (the instrument identifies the coefficient of x)
  f3 <- cf_fit(d, "gaussian", instruments = "q", vcov = "naive", n_starts = c(margin = 1),
               control = list(diag_R = 0L))
  expect_false(any(grepl("weakly identified", f3$warnings)))
})

test_that("Model D weak identification: a large panel with skewed innovations is not flagged; normal innovations are", {
  skip_on_cran()
  # VIF about 29 (> 10, the old rule fired) but n_eff about 340 (> 100)
  d <- panel_cfcop_sim(N = 2000, T = 5, margins = "gaussian", e_dist = "chi2_3", rho_x = 0.6,
                       instrument = FALSE, seed = 22)
  f <- cf_fit(d, "gaussian", vcov = "naive", n_starts = c(margin = 1), control = list(diag_R = 0L))
  tab <- f$diagnostics$table
  expect_gt(tab$VIF[nrow(tab)], 10)
  expect_gt(tab$n_eff[nrow(tab)], 200)
  expect_false(any(grepl("weakly identified", f$warnings)))
  dn <- panel_cfcop_sim(N = 500, T = 3, margins = "gaussian", e_dist = "normal", rho_x = 0.6,
                        instrument = FALSE, seed = 23)
  fn <- cf_fit(dn, "gaussian", vcov = "naive", n_starts = c(margin = 1), control = list(diag_R = 0L))
  expect_lt(fn$diagnostics$table$n_eff[1L], 20)
  expect_true(any(grepl("weakly identified", fn$warnings)))
})

test_that("Model D T0: exog_test() returns the Wald and the LR version; `default` picks the reported one", {
  d <- panel_cfcop_sim(N = 120, T = 3, margins = "gaussian", rho_x = 0.3, e_dist = "exponential",
                       seed = 31)
  fit <- cf_fit(d, "gaussian", vcov = "naive", n_starts = c(margin = 1),
                control = list(diag_R = 0L))
  t0 <- exog_test(fit)
  expect_identical(t0$table$test, c("Wald", "LR"))
  expect_identical(t0$reported, "Wald")
  expect_identical(t0$default, "wald")
  expect_identical(t0$wald$test, "Wald")
  expect_identical(t0$lr$test, "LR")
  expect_output(print(t0), "Reported test \\(first row\\): Wald")
  tl <- exog_test(fit, default = "lr")
  expect_identical(tl$table$test, c("LR", "Wald"))
  expect_identical(tl$reported, "LR")
  expect_equal(tl$lr, t0$lr)
  expect_equal(tl$wald, t0$wald)
  # without the LR test the Wald test is reported, with a note
  tn <- exog_test(fit, lr = FALSE, default = "lr")
  expect_identical(tn$reported, "Wald")
  expect_null(tn$lr)
  expect_true(any(grepl("lr = FALSE", tn$notes)))
  expect_error(exog_test(fit, default = "score"), "should be one of")
})

test_that("Model D T0: with the mean.nu column, the naive LR is computed for comparison", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 250, T = 3, margins = "probit", rho_x = 0, xi_nu = 1,
                       e_dist = "exponential", instrument = FALSE, seed = 32)
  f <- cf_fit(d, "probit", vcov = "naive", n_starts = c(margin = 1),
              control = list(diag_R = 0L, quad_check = FALSE))
  expect_true(f$has_meannu)
  t0 <- exog_test(f)
  expect_identical(t0$table$test, c("Wald", "Wald (naive)", "LR (naive)"))
  expect_identical(t0$table$variance[1L], "analytic two-step")
  expect_true(is.finite(t0$lr$statistic) && t0$lr$statistic >= 0)
  f0 <- cf_fit(d, "probit", vcov = "naive", n_starts = c(margin = 1),
               control = list(diag_R = 0L, quad_check = FALSE), fixed = c("cfx1:z_rho" = 0))
  expect_equal(t0$lr$statistic, max(2 * (f$loglik - f0$loglik), 0), tolerance = 1e-4)
  tl <- exog_test(f, default = "lr")
  expect_identical(tl$reported, "Wald")
  expect_true(any(grepl("naive variance is not valid", tl$notes)))
})

test_that("Model D T0: a failed refit of the row LR (naive) keeps the Wald rows", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 200, T = 3, margins = "probit", rho_x = 0, xi_nu = 1,
                       e_dist = "exponential", instrument = FALSE, seed = 33)
  f <- cf_fit(d, "probit", vcov = "naive", n_starts = c(margin = 1),
              control = list(diag_R = 0L, quad_check = FALSE))
  ref <- exog_test(f, lr = FALSE)
  local_mocked_bindings(.cfcop_refit_indep = function(fit) stop("refit failed in a test"))
  t0 <- exog_test(f)
  expect_identical(t0$table, ref$table)
  expect_null(t0$lr)
  expect_true(any(grepl("LR (naive) not available", t0$notes, fixed = TRUE)))
  expect_true(any(grepl("refit failed in a test", t0$notes, fixed = TRUE)))
})

test_that("Model D weak identification: a probit fit takes the threshold 200", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 150, T = 3, margins = "probit", rho_x = 0.3,
                       e_dist = "exponential", instrument = FALSE, seed = 34)
  f <- cf_fit(d, "probit", vcov = "naive", n_starts = c(margin = 1),
              control = list(diag_R = 0L, quad_check = FALSE))
  dg <- f$diagnostics
  expect_identical(dg$min_neff, 200)
  ne <- dg$table$n_eff[nrow(dg$table)]
  expect_true(dg$weak)
  expect_true(any(grepl(sprintf("n_eff = rows x kappa = %.0f, below 200", ne), f$warnings,
                        fixed = TRUE)))
  # the same diagnostic with the threshold of continuous outcomes
  expect_identical(cf_diagnostics(f, R = 0L, min_neff = 100)$weak, ne < 100)
})

test_that("Model D T0: two outcomes by ML give an LR test with two degrees of freedom", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 250, T = 3, margins = c("gaussian", "gaussian"), rho_x = 0.3,
                       e_dist = "chi2_3", instrument = FALSE, seed = 105)
  f <- cf_fit(d, c("gaussian", "gaussian"), method = "ml", vcov = "naive",
              n_starts = c(margin = 1), control = list(diag_R = 0L, quad_check = FALSE))
  t0 <- exog_test(f)
  expect_identical(t0$lr$df, 2L)
  expect_identical(t0$wald$df, 2L)
  f0 <- cf_fit(d, c("gaussian", "gaussian"), method = "ml", vcov = "naive",
               n_starts = c(margin = 1), control = list(diag_R = 0L, quad_check = FALSE),
               fixed = c("cfx1:z_rho" = 0, "cfx2:z_rho" = 0))
  expect_equal(t0$lr$statistic, max(2 * (f$loglik - f0$loglik), 0), tolerance = 1e-4)
  expect_equal(t0$lr$p.value, stats::pchisq(t0$lr$statistic, 2, lower.tail = FALSE))
  fi <- cf_fit(d, c("gaussian", "gaussian"), method = "ifm", vcov = "naive",
               n_starts = c(margin = 1), control = list(diag_R = 0L, quad_check = FALSE))
  ti <- exog_test(fi, default = "lr")
  expect_null(ti$lr)
  expect_identical(ti$reported, "Wald")
  expect_true(any(grepl("pseudo-likelihood", ti$notes)))
})
