# Model C, initial = "heckman": slow fitter tests (NOT_CRAN): no equivalent-point
# restarts from a free fit at the lower end of sd_b (sd_b/s below 0.02), the
# unreliable flag of safeguard (a), and a heckman boundary refit kept through the
# second trigger (Gaussian margin).

test_that("Model C heckman: no equivalent-point restarts from a free fit at sd_b = 0; unreliable", {
  skip_if(!dc_full())
  # sample N = 300, seed 7002: trigger 1 fires, the refit is
  # withheld (safeguard (a)), and the free fit has sd_b/s below 0.02
  tr <- panel_dyncop_truth("probit", design = "heckman_exact")
  d <- panel_dyncop_sim(N = 300, T = 3, truth = tr, seed = 7002)
  w <- dc_warnings(f <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit", initial = "heckman",
                 control = list(allow_heckman_probit = TRUE))))
  b <- f$boundary
  expect_false(is.null(b))
  expect_identical(b$trigger, "estimate at the boundary")
  expect_true(b$withheld)
  expect_false(any(startsWith(f$runs$run, "equivalent")))
  expect_false(f$regular)
  expect_true(f$unreliable)
  expect_true(any(grepl("point estimates are not reliable", w, fixed = TRUE) |
                    grepl("not reliable either", w, fixed = TRUE)))
  expect_true(all(is.na(sqrt(diag(vcov(f))))))
})

test_that("Model C heckman: a Gaussian boundary refit kept through the second trigger", {
  skip_if(!dc_full())
  # T = 3, true sd_b = 0, seed 903: the best run
  # fails R3c on log_sd_b only; the refit (kappa held at 1) is kept with LR 2.5
  tr <- panel_dyncop_truth("gaussian", design = "heckman_exact", natural = list(sd_b = 0))
  d <- panel_dyncop_sim(N = 300, T = 3, truth = tr, design = "heckman_exact", seed = 903)
  f <- suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", initial = "heckman")))
  b <- f$boundary
  expect_false(is.null(b))
  expect_identical(b$trigger, "irregular only through this coordinate")
  expect_true(b$kept)
  expect_false(b$withheld)
  expect_true(b$kappa_fixed)
  expect_lte(b$LR, stats::qchisq(0.90, 1))
  expect_true(f$regular)
  expect_false(f$unreliable)
  expect_false(f$free[["w1:kappa"]])
})
