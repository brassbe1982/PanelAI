# Model B: a small Monte Carlo of the IFM standard errors and the information
# identity at the truth. The full-size Monte Carlo is
# inst/validation/modelB_recovery.R.

test_that("reduced Monte Carlo: IFM standard errors against the Monte Carlo SD", {
  skip_on_cran()
  R <- 30
  tr <- panel_mcopula_truth(c("gaussian", "probit"), "gaussian")
  est <- se <- NULL
  naive <- god <- NULL
  t0 <- proc.time()[[3]]
  for (r in seq_len(R)) {
    d <- panel_mcopula_sim(150, 3, truth = tr, seed = 2300 + r)
    f <- fit_sim(d, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1),
                 control = list(quad_check = FALSE))
    est <- rbind(est, coef(f))
    se <- rbind(se, sqrt(diag(vcov(f))))
    j <- c("re:z_12", "cop12:z_rho")
    naive <- rbind(naive, diag(f$ifm$V_naive)[j])
    god <- rbind(god, diag(vcov(f))[j])
  }
  tt <- proc.time()[[3]] - t0
  truth <- tr$link[colnames(est)]
  mcsd <- apply(est, 2, sd)
  ratio <- colMeans(se) / mcsd
  cover <- colMeans(abs(est - rep(truth, each = R)) <= 1.96 * se)
  bias_z <- (colMeans(est) - truth) / (mcsd / sqrt(R))
  message(sprintf("Summary: Model B Monte Carlo (reduced): R = %d, N = 150, T = 3, IFM, %.0f s; SE/SD in [%.2f, %.2f], coverage in [%.2f, %.2f], max |bias|/MCSE = %.2f",
                  R, tt, min(ratio), max(ratio), min(cover), max(cover), max(abs(bias_z))))
  # loose bounds for R = 30 (the SD of a ratio estimate is about 0.13)
  expect_true(all(ratio > 0.65 & ratio < 1.5))
  # (the probit coefficient of the mean of the binary regressor has the
  # lowest coverage at N = 150, 0.77; the binomial SD at R = 30 is 0.04)
  expect_true(all(cover >= 0.75))
  expect_true(all(abs(bias_z) < 3.5))
  # the naive variance of omega does not exceed the Godambe variance on average
  expect_true(all(colMeans(naive) <= colMeans(god) * 1.02))
})

test_that("information identity at the truth", {
  skip_on_cran()
  # Note: the identity holds on average over Monte Carlo replications;
  # here one large sample at the truth (N = 3000) plays that role (at
  # N = 800 the sampling error of the diagonal of crossprod(scores) is
  # about 10%, measured 0.78 to 1.14).
  tr <- panel_mcopula_truth(c("probit", "poisson"), "frank")
  d <- panel_mcopula_sim(3000, 3, truth = tr, seed = 26)
  m <- .mcop_model_df(d, "id", "time", c("y1", "y2"), c("x1", "x2"), c("probit", "poisson"),
                      copula = "frank")
  psi <- tr$link[m$layout$name]
  ad <- .mcop_adapt(psi, m)
  S <- .mcop_eval(psi, m, ad)$scores
  H <- .mcop_hessian(psi, m, ad, seq_along(psi))
  ratio <- diag(crossprod(S)) / diag(-H)
  message(sprintf("Summary: Model B information identity: diag(crossprod(scores)) / diag(-H) at the truth (N = 3000) in [%.3f, %.3f]",
                  min(ratio), max(ratio)))
  expect_true(all(abs(ratio - 1) < 0.15))
})
