# Model D: analytic oracles and an independent E2 basis check in the linear
# header design: the identity of the wrong-link design, the within-residual
# link and the link to the raw innovation.
# Header design: T = 3, N = 133,334 (about 4e5 rows), Exp(1) - 1
# innovations, pi_q = 0.8, beta = 1, gamma_z = 0.5, a_i = 0.4 xbar_i +
# N(0, 0.5^2).
#
# Note: at 4e5 rows the estimates are computed with
# the package's own first stage, rank control and E2 basis
# (.cfcop_prepare()) and the within least-squares fit of the outcome
# equation, which equals the Model D maximum-likelihood estimate for the
# Gaussian margin and link (checked to 1e-6 by the Model D fit tests and
# below on a subsample with the full estimator). Nine ML fits at 4e5 rows
# do not fit in the time budget of the tests.

hdr_N <- 133334L

# Within least squares of the outcome on the time-varying columns of the
# Model D design (and the control for the linked estimators).
hdr_est <- function(d, instruments = NULL, include = FALSE, flexible = FALSE) {
  fs <- panel_frame(y1 ~ x + z, d, "id", "time", multivariate = TRUE)
  spec <- .cfcop_spec(fs$formula, NULL, "id", "time", "x", instruments, include, flexible,
                      "gaussian", "gaussian", "independence", 0, "within", "Ti", "none",
                      "correlated", "ifm", NULL, TRUE, NULL, 1L, NULL, 5L, list(), 1L)
  prep <- suppressMessages(.cfcop_prepare(fs$data, spec))
  W <- prep$W[[1L]]
  cols <- setdiff(colnames(W), c("(Intercept)", grep("^mean\\.", colnames(W), value = TRUE)))
  X <- W[, cols, drop = FALSE]
  if (spec$linked) X <- cbind(X, nu = prep$nu)
  Xw <- within_tf(X, prep$g, prep$Ti)
  b <- qr.coef(qr(Xw), as.vector(within_tf(prep$Y[, 1L], prep$g, prep$Ti)))
  c(b, pi_q = if (length(instruments)) prep$pi[["q"]] else NA_real_)
}

test_that("Model D header design: E2 and the identity in the wrong-link design", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = hdr_N, T = 3, preset = "header", design = "wrong_link", seed = 13)
  e4 <- hdr_est(d, "q", include = TRUE)
  e2 <- hdr_est(d, "q", flexible = TRUE)
  piq <- e4[["pi_q"]]
  b4 <- e4[["x"]]
  b2 <- e2[["x"]]
  bq <- e4[["q"]]
  message(sprintf(paste0("Summary: Model D header design, wrong link: pi_q %.4f; E4 beta %.4f, beta_q %.4f; E2 beta %.4f; ",
                         "beta_q + pi_q (bE4 - bE2) = %.4f (independent computation: 0.7978, 4.5364, ",
                         "-2.8204, 1.0012, -0.0002)"), piq, b4, bq, b2, bq + piq * (b4 - b2)))
  expect_lt(abs(bq + piq * (b4 - b2)), 0.01)
  expect_lt(abs(b2 - 1), 0.01)
  # population values of the projection prediction: beta_E4 = 4.520, beta_q =
  # -2.816 (the sample values vary with the heavy tails of xdd^2: 4.536 and
  # -2.820 in the reference sample, here about 4.46 and -2.77)
  expect_lt(abs(b4 - 4.52), 0.15)
  expect_lt(abs(bq + 2.816), 0.15)
})

test_that("Model D header design: correct link, within-residual link", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = hdr_N, T = 3, preset = "header", design = "within_exact",
                       rho_x = 0.5, seed = 16)
  e4 <- hdr_est(d, "q", include = TRUE)
  b <- c(E1 = hdr_est(d)[["x"]], E2 = hdr_est(d, "q", flexible = TRUE)[["x"]],
         E3 = hdr_est(d, "q")[["x"]], E4 = e4[["x"]], bq = e4[["q"]])
  message(sprintf(paste0("Summary: Model D header design, within link rho = 0.5: E1 (q omitted) %.4f, E2 %.4f, E3 %.4f, ",
                         "E4 %.4f, beta_q %.4f (independent computation: 1.919, 0.999, 0.999, 1.001, -0.0015)"),
                  b[1], b[2], b[3], b[4], b[5]))
  expect_lt(abs(b[["bq"]]), 0.02)
  expect_lt(abs(b[["E2"]] - 1), 0.01)
  expect_lt(abs(b[["E1"]] - 1.92), 0.05)
  expect_lt(abs(b[["E3"]] - 1), 0.02)
  expect_lt(abs(b[["E4"]] - 1), 0.02)
  # the Model D estimator itself on a subsample (ML equals within least squares here)
  ds <- d[d$id <= 1500, ]
  for (a in list(list(instruments = "q", flexible_control = TRUE),
                 list(instruments = "q", include_instruments = TRUE))) {
    f <- do.call(cf_fit, c(list(ds, "gaussian", vcov = "naive", n_starts = c(margin = 1),
                                control = list(diag_R = 0L, quad_check = FALSE)), a))
    e <- hdr_est(ds, "q", include = isTRUE(a$include_instruments),
                 flexible = isTRUE(a$flexible_control))
    expect_lt(abs(coef(f)[["y1:x"]] - e[["x"]]), 1e-6)
  }
})

test_that("Model D header design: link to the raw innovation", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = hdr_N, T = 3, preset = "header", design = "innovation",
                       rho_x = 0.5, seed = 160)
  b <- c(E1 = hdr_est(d)[["x"]], E3 = hdr_est(d, "q")[["x"]],
         E4 = hdr_est(d, "q", include = TRUE)[["x"]])
  message(sprintf("Summary: Model D header design, innovation link: E1 %.4f, E3 %.4f, E4 %.4f (independent computation: 1.290, 0.983, 0.536)",
                  b[1], b[2], b[3]))
  expect_lt(abs(b[["E1"]] - 1.29), 0.05)
  expect_lt(abs(b[["E4"]] - 0.54), 0.05)
  expect_lt(abs(b[["E3"]] - 1), 0.03)
})
