# Model D: truth recovery (reduced sizes): estimates
# within 4 standard errors (analytic two-step variance) of the truth.

zs <- function(fit, d) {
  tr <- attr(d, "truth")$link
  nm <- intersect(names(coef(fit))[fit$free], names(tr))
  (coef(fit)[nm] - tr[nm]) / sqrt(diag(vcov(fit))[nm])
}

test_that("Model D recovery: K = 1 probit (chi2_3, T = 4), E1, E3 and E4", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 1500, T = 4, margins = "probit", rho_x = 0.5, e_dist = "chi2_3",
                       seed = 2001)
  # E1 needs every shifter of x in the first stage: its data
  # have no instrument
  d0 <- panel_cfcop_sim(N = 1500, T = 4, margins = "probit", rho_x = 0.5, e_dist = "chi2_3",
                        instrument = FALSE, seed = 2011)
  for (a in list(list(), list(instruments = "q"),
                 list(instruments = "q", include_instruments = TRUE))) {
    dd <- if (length(a)) d else d0
    f <- do.call(cf_fit, c(list(dd, "probit", vcov = "analytic", n_starts = c(margin = 1),
                                control = list(diag_R = 0L)), a))
    z <- zs(f, dd)
    expect_true(isTRUE(f$regular))
    expect_true(all(abs(z) < 4), info = paste(f$estimator, paste(round(z, 2), collapse = " ")))
  }
})

test_that("Model D recovery: K = 1 Poisson (gamma_3) and Gaussian (exponential, against within OLS)", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 1200, T = 4, margins = "poisson", rho_x = 0.4, e_dist = "gamma_3",
                       seed = 2002)
  f <- cf_fit(d, "poisson", instruments = "q", vcov = "analytic", n_starts = c(margin = 1),
              control = list(diag_R = 0L))
  expect_true(all(abs(zs(f, d)) < 4))
  d <- panel_cfcop_sim(N = 1200, T = 4, margins = "gaussian", rho_x = 0.4,
                       e_dist = "exponential", seed = 2003)
  f <- cf_fit(d, "gaussian", instruments = "q", vcov = "analytic", n_starts = c(margin = 1),
              control = list(diag_R = 0L))
  expect_true(all(abs(zs(f, d)) < 4))
  # within OLS with the control (equal to ML for the Gaussian margin and link)
  X <- cbind(wtf(d$x, d$id), wtf(d$z, d$id), wtf(f$first_stage$nu, d$id))
  ols <- qr.coef(qr(X), wtf(d$y1, d$id))
  expect_lt(abs(coef(f)[["y1:x"]] - ols[1]), 1e-5)
})

test_that("Model D recovery: K = 2 (probit, gaussian) with a Clayton period copula given the control", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 600, T = 4, margins = c("probit", "gaussian"), rho_x = c(0.5, 0.4),
                       copula = "clayton", e_dist = "chi2_3", seed = 2004)
  f <- cf_fit(d, c("probit", "gaussian"), instruments = "q", copula = "clayton",
              vcov = "analytic", n_starts = c(margin = 1, dep = 2),
              control = list(diag_R = 0L))
  z <- zs(f, d)
  expect_true(all(c("cfx1:z_rho", "cfx2:z_rho", "cop12:log_theta", "re:z_12") %in% names(z)))
  expect_true(all(abs(z) < 4), info = paste(names(z), round(z, 2), collapse = " "))
})
