# Model B: degrees of freedom of the t copula and delta_pivot for K = 2 (d, d)
# rows of a t copula.

test_that("all-discrete margins with a t copula fix nu = 8 with a message", {
  skip_on_cran()
  d <- sim_panel(c("probit", "probit"), "t", N = 100, T = 3, seed = 40)
  expect_message(f <- fit_sim(d, c("probit", "probit"), copula = "t",
                              n_starts = c(margin = 1, dep = 1), quiet = FALSE),
                 "fixed at nu = 8")
  expect_identical(f$nu$mode, "fixed")
  expect_equal(f$nu$value, 8)
  expect_false(f$free[["cop:log_nu_m2"]])
  expect_equal(coef(f)[["cop:log_nu_m2"]], log(6))
  # (d, d) rows of a t copula have a pivot integral; delta_pivot reported
  expect_true(is.finite(f$quad$delta_pivot))
  expect_lt(abs(f$quad$delta_pivot), 1e-4)
  # nu = "estimate" frees it; a number fixes it
  f5 <- fit_sim(d, c("probit", "probit"), copula = "t", nu = 5,
                n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  expect_equal(f5$nu$value, 5)
  expect_error(fit_sim(d, c("probit", "probit"), copula = "t", nu = 1.5), "greater than 2")
})

test_that("profile_nu() on a small t-copula fit (two grid points)", {
  skip_on_cran()   # 1.7 s in CRAN mode
  # runs on CRAN too (1.5 s: N = 40, one start, two refits with nu held)
  d <- sim_panel(c("gaussian", "gaussian"), "t", N = 40, T = 3, seed = 42)
  f <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = "t",
                                n_starts = c(margin = 1, dep = 1),
                                control = list(quad_check = FALSE)))
  expect_identical(f$nu$mode, "estimated")
  pr <- profile_nu(f, grid = c(4, 30))
  expect_s3_class(pr, "mcop_profile")
  expect_identical(pr$nu, c(4, 30))
  expect_true(all(is.finite(pr$loglik)))
  expect_true(all(pr$loglik <= attr(pr, "loglik_max") + 1e-6))
  expect_equal(pr$lr, 2 * (attr(pr, "loglik_max") - pr$loglik))
  expect_identical(pr$in_set, pr$lr <= qchisq(0.95, 1))
  expect_error(profile_nu(f, grid = c(2, 4)), "exceed 2")
})

test_that("estimated nu has no Wald interval; profile_nu() returns a likelihood-ratio set", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "gaussian"), "t", N = 100, T = 3, seed = 41)
  f <- fit_sim(d, c("gaussian", "gaussian"), copula = "t", n_starts = c(margin = 1, dep = 1),
               control = list(quad_check = FALSE))
  expect_identical(f$nu$mode, "estimated")
  expect_true(f$free[["cop:log_nu_m2"]])
  s <- summary(f)
  expect_true(is.na(s$coefficients["cop:log_nu_m2", "Std. Error"]))
  expect_true(is.na(s$natural["cop:nu", "Std. Error"]))
  expect_true(any(grepl("profile_nu", capture.output(print(s)))))
  pr <- profile_nu(f, grid = c(3, 6, 30))
  expect_s3_class(pr, "mcop_profile")
  expect_equal(nrow(pr), 3L)
  expect_true(all(pr$loglik <= f$loglik + 1e-6))
  expect_equal(pr$lr, 2 * (attr(pr, "loglik_max") - pr$loglik))
  expect_true(any(pr$in_set))
  expect_identical(pr$in_set, pr$lr <= qchisq(0.95, 1))
  expect_output(print(pr), "likelihood-ratio set")
  expect_error(profile_nu(fit_gp()$fit), "no t copula")
})
