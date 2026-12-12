# Model D: Monte Carlo checks in reduced form. The full-size study of the
# two-step variance is inst/validation/modelD_twostep_variance.R; its stored result
# decides the default variance for K = 2 (the release gate).

test_that("Model D: the stored Monte Carlo result and the release gate agree", {
  # fixture written from inst/validation/modelD_twostep_variance.R: `k1` (and `k2`) are
  # the results for one (two) outcome(s); the gate needs both, with a T = 2
  # group and the unbalanced T_i in {2, 3} design, at the full study size
  fx <- readRDS(test_path("fixtures", "modelD_twostep_variance.rds"))
  expect_true(all(c("T3", "T2", "U23") %in% names(fx$k1$tables)))
  for (tb in fx$k1$tables) expect_true(all(is.finite(tb$analytic)))
  expect_identical(.cfcop_tpd19_passed, isTRUE(fx$gate_passed))
  expect_identical(.cfcop_default_vcov(2L), if (isTRUE(fx$gate_passed)) "analytic" else "bootstrap")
})

test_that("Model D (reduced): analytic two-step SE against the Monte Carlo SD, T = 2", {
  skip_on_cran()
  R <- 15
  est <- sea <- sen <- NULL
  for (r in seq_len(R)) {
    d <- panel_cfcop_sim(N = 250, T = 2, margins = "gaussian", rho_x = 0.5,
                         e_dist = "exponential", instrument = FALSE, seed = 1900 + r)
    f <- cf_fit(d, "gaussian", vcov = "analytic", n_starts = c(margin = 1),
                control = list(diag_R = 0L, quad_check = FALSE))
    est <- rbind(est, coef(f)[c("y1:x", "cfx1:z_rho")])
    sea <- rbind(sea, sqrt(diag(f$vcov_all$analytic))[c("y1:x", "cfx1:z_rho")])
    sen <- rbind(sen, sqrt(diag(f$vcov_all$naive))[c("y1:x", "cfx1:z_rho")])
  }
  ra <- colMeans(sea) / apply(est, 2, sd)
  rn <- colMeans(sen) / apply(est, 2, sd)
  message(sprintf("Summary: Model D two-step variance (reduced, T = 2, N = 250, R = %d): SE/SD analytic %.2f, %.2f; naive %.2f, %.2f",
                  R, ra[1], ra[2], rn[1], rn[2]))
  # loose bounds for R = 15 (the SD of a ratio estimate is about 0.18)
  expect_true(all(ra > 0.55 & ra < 1.7))
  # the correction adds variance (the naive ratio is about 0.87 at T = 2)
  expect_true(all(colMeans(sea) >= colMeans(sen)))
})

test_that("Model D (reduced): size of T0 with xi_nu != 0, probit, analytic variance", {
  skip_on_cran()
  R <- 15
  rej <- rejn <- 0
  for (r in seq_len(R)) {
    d <- panel_cfcop_sim(N = 250, T = 3, margins = "probit", rho_x = 0, xi_nu = 2,
                         e_dist = "exponential", instrument = FALSE, seed = 1200 + r)
    f <- cf_fit(d, "probit", vcov = "naive", n_starts = c(margin = 1),
                control = list(diag_R = 0L, quad_check = FALSE))
    t0 <- exog_test(f, lr = FALSE)$table
    rej <- rej + (t0$p.value[t0$test == "Wald"] < 0.05)
    rejn <- rejn + (t0$p.value[t0$test == "Wald (naive)"] < 0.05)
  }
  message(sprintf("Summary: Model D exogeneity test size (reduced, xi_nu = 2, N = 250, R = %d): rejections at 5%%: analytic %d, naive %d",
                  R, rej, rejn))
  # Binomial(15, 0.05): P(X >= 4) = 0.005
  expect_lte(rej, 3)
})
