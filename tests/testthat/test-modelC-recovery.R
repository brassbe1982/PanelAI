# Model C truth recovery on simulated data (slow; not run on CRAN).
# One sample per design; every free parameter within 4 standard errors.
#
# Designs with T = 5 under split = 'full' (probit/Gaussian copula and Tobit/Gaussian)
# give sequences of four modelled periods whose discrete runs span four periods
# ((d, d, d, d), or (c, d, d, c) for the Tobit), which the package refuses.
# They are run with T = 4 (three modelled periods); the Tobit design is fitted
# with split = "total" (at N = 300 the full fit of the seed puts sd_b on its
# boundary, LR = 0.15, so the full-model z-scores of sigma and rho do not test
# recovery; the total coordinates do). The sample sizes are
# small so that the suite runs on a busy machine; the 4-SE criterion is
# the same. Full-size recovery belongs to the Monte Carlo study.

dc_recover <- function(d, ..., truth_link) {
  fit <- suppressWarnings(suppressMessages(panel_dyncop(y ~ x, d, id = "id", time = "time",
                                                         ...)))
  cf <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  nm <- intersect(names(truth_link), names(cf)[fit$free])
  z <- (cf[nm] - truth_link[nm]) / se[nm]
  list(fit = fit, z = z)
}

test_that("Model C truth recovery: latent-normal margins (total and full)", {
  skip_on_cran()
  # probit, T = 3, split = "total": lambda/s and r1
  d <- panel_dyncop_sim(N = 1000, T = 3, margin = "probit", seed = 211)
  tr <- attr(d, "truth")
  r <- dc_recover(d, margin = "probit", n_starts = 1, truth_link = tr$total$link)
  expect_identical(r$fit$split, "total")
  expect_true(r$fit$regular)
  expect_lt(max(abs(r$z)), 4)
  # unbalanced probit, T_i in {3, 4}: lambda/s, r1, r2
  d <- panel_dyncop_sim(N = 600, T = 4, margin = "probit", seed = 212,
                        T_dist = c("3" = 0.5, "4" = 0.5))
  r <- dc_recover(d, margin = "probit", split = "total", n_starts = 1, nq = 7L,
                  truth_link = tr$total$link)
  expect_true("cop:z_r2" %in% r$fit$layout$name)
  expect_lt(max(abs(r$z)), 4)
  # r2 - r1^2 = 0.086 in the truth: a sample can put r2 on its boundary
  # r2 = r1^2 (sigma_b = 0), which the boundary rule keeps only when the LR test
  # does not reject it; r2 is then fixed and has no z-score
  if (!isTRUE(r$fit$boundary$kept)) expect_true("cop:z_r2" %in% names(r$z)) else
    expect_lte(r$fit$boundary$LR, stats::qchisq(0.9, 1))
  # probit, T = 4, split = "full" (threshold met)
  d <- panel_dyncop_sim(N = 400, T = 4, margin = "probit", seed = 213)
  r <- dc_recover(d, margin = "probit", split = "full", n_starts = 1, nq = 7L,
                  truth_link = tr$link)
  expect_identical(r$fit$split, "full")
  expect_lt(max(abs(r$z)), 4)
  message(sprintf("Summary: Model C recovery, probit full (N = 400, T = 4): max |z| = %.2f, %.0f s",
                  max(abs(r$z)), r$fit$timing$total_seconds))
})

test_that("Model C truth recovery: other margins and families", {
  skip_on_cran()
  cases <- list(
    list(margin = "oprobit", copula = "clayton", N = 300, T = 4),
    list(margin = "poisson", copula = "frank", N = 300, T = 4),
    list(margin = "tobit", copula = "gaussian", N = 300, T = 4, split = "total"))
  for (cs in cases) {
    d <- panel_dyncop_sim(N = cs$N, T = cs$T, margin = cs$margin, copula = cs$copula,
                          seed = 214)
    sp <- if (is.null(cs$split)) "full" else cs$split
    tl <- if (sp == "total") attr(d, "truth")$total$link else attr(d, "truth")$link
    r <- dc_recover(d, margin = cs$margin, copula = cs$copula, split = sp, n_starts = 1,
                    nq = 7L, truth_link = tl)
    expect_lt(max(abs(r$z)), 4, label = paste(cs$margin, cs$copula))
    message(sprintf("Summary: Model C recovery, %s/%s: max |z| = %.2f, %.0f s", cs$margin, cs$copula,
                    max(abs(r$z)), r$fit$timing$total_seconds))
  }
})

test_that("Model C truth recovery: Gaussian margin with GAS, T = 20", {
  skip_on_cran()
  d <- panel_dyncop_sim(N = 200, T = 20, margin = "gaussian", gas = TRUE, seed = 215)
  r <- dc_recover(d, margin = "gaussian", gas = TRUE, n_starts = 1, nq = 7L,
                  truth_link = attr(d, "truth")$link)
  expect_lt(max(abs(r$z)), 4)
  expect_true(is.finite(r$fit$gas_info))
  message(sprintf("Summary: Model C recovery, GAS (N = 200, T = 20): max |z| = %.2f, gas_info = %.3g",
                  max(abs(r$z)), r$fit$gas_info))
})
