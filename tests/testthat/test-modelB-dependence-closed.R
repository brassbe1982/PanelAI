# Confidence intervals of dependence(). Kendall's tau, tail dependence and rho_eps of a
# pair copula are monotone functions of one link-scale copula parameter; their
# interval is the image of the Wald interval of that parameter (end points
# mapped and ordered, "transformed"). Measures of several parameters keep the
# delta method. Estimates and standard errors are not changed.
# The Model C and Model D parts are in test-modelC-fit.R, test-modelC-estimator-checks.R,
# test-modelC-split-and-blocks.R and test-modelD-reference-checks.R.
# The default of dependence() is the one-sided union (`interval = "onesided"`,
# test-modelB-dependence-onesided.R); the union interval is tested in
# test-modelB-dependence-union.R. The tests of this file ask for `interval = "closed"`:
# the transformed interval with the closure at independence.

ci_tr_cols <- c("measure", "pair", "estimate", "std.error", "conf.low", "conf.high", "ci.method")
ci_tr_q <- stats::qnorm(0.975)

# link-scale Wald end points of one coefficient
ci_tr_link_ends <- function(fit, name, level = 0.95) {
  q <- stats::qnorm(1 - (1 - level) / 2)
  unname(coef(fit)[[name]] + c(-1, 1) * q * sqrt(diag(vcov(fit))[[name]]))
}
ci_tr_row <- function(dep, measure, pair = NULL) {
  r <- dep[dep$measure == measure & (if (is.null(pair)) TRUE else dep$pair == pair), ]
  stopifnot(nrow(r) == 1L)
  r
}
ci_tr_ci <- function(r) c(r$conf.low, r$conf.high)

test_that("transformed interval: the rule of .mcop_dep_ci()", {
  par <- c(a = 0.3, b = -0.2, c = 1)
  V <- diag(c(0.04, 0.09, 0.01))
  free <- c(TRUE, TRUE, TRUE)
  q <- ci_tr_q
  ci <- function(f, g, se = sqrt(drop(g %*% V %*% g)), ...)
    .mcop_dep_ci(f, par, f(par), se, g, V, free, q, ...)
  # an increasing map of one parameter: the mapped end points
  f1 <- function(p) tanh(p[[1L]])
  g1 <- c(1 - tanh(0.3)^2, 0, 0)
  r <- ci(f1, g1, mono = TRUE, range = c(-1, 1))
  expect_identical(r$method, "transformed")
  expect_equal(r$ci, tanh(0.3 + c(-1, 1) * q * 0.2), tolerance = 1e-14)
  # not symmetric around the estimate, and not the delta interval
  expect_gt(abs((r$ci[2L] - f1(par)) - (f1(par) - r$ci[1L])), 1e-3)
  # a decreasing map (a copula rotated by 90 degrees): the end points are ordered
  f2 <- function(p) -exp(p[[2L]]) / (exp(p[[2L]]) + 2)
  g2 <- c(0, -2 * exp(-0.2) / (exp(-0.2) + 2)^2, 0)
  r2 <- ci(f2, g2, mono = TRUE, range = c(-1, 1))
  expect_identical(r2$method, "transformed")
  expect_equal(r2$ci, rev(f2(c(0, -0.2 + q * 0.3)) |> c(f2(c(0, -0.2 - q * 0.3)))) |> sort(),
               tolerance = 1e-14)
  expect_lt(r2$ci[1L], r2$ci[2L])
  # a map that is not declared monotone keeps the delta method
  r3 <- ci(f1, g1)
  expect_identical(r3$method, "delta")
  expect_equal(r3$ci, f1(par) + c(-1, 1) * q * g1[1L] * 0.2, tolerance = 1e-14)
  # two free parameters move the measure: delta method, also when declared monotone
  f4 <- function(p) tanh(p[[1L]] + p[[2L]])
  g4 <- rep(1 - tanh(0.1)^2, 2L) * c(1, 1)
  r4 <- ci(f4, c(g4, 0), mono = TRUE, range = c(-1, 1))
  expect_identical(r4$method, "delta")
  # ... unless one of the two is fixed: one free parameter is left
  r5 <- .mcop_dep_ci(f4, par, f4(par), g4[1L] * 0.2, c(g4, 0), V, c(TRUE, FALSE, TRUE), q,
                     mono = TRUE, range = c(-1, 1))
  expect_identical(r5$method, "transformed")
  expect_equal(r5$ci, tanh(0.1 + c(-1, 1) * q * 0.2), tolerance = 1e-14)
  # a structural zero
  r6 <- .mcop_dep_ci(function(p) 0, par, 0, 0, c(0, 0, 0), V, free, q, mono = TRUE)
  expect_identical(r6, list(ci = c(0, 0), method = "constant"))
  # no standard error: no interval
  r7 <- .mcop_dep_ci(f1, par, f1(par), NA_real_, g1, V, free, q, mono = TRUE)
  expect_identical(r7, list(ci = c(NA_real_, NA_real_), method = NA_character_))
  # an end point outside the parameter space (quadrature error) is clamped
  f8 <- function(p) 1.002 * tanh(3 * p[[3L]])
  g8 <- c(0, 0, 1.002 * 3 * (1 - tanh(3)^2))
  r8 <- ci(f8, g8, mono = TRUE, range = c(-1, 1))
  expect_identical(r8$method, "transformed")
  expect_identical(r8$ci[2L], 1)
  expect_equal(r8$ci[1L], f8(c(0, 0, 1 - q * 0.1)), tolerance = 1e-14)
  # an end point that cannot be evaluated is the bound on that side
  f9 <- function(p) if (p[[1L]] > 0.5) stop("overflow") else tanh(p[[1L]])
  r9 <- ci(f9, g1, se = g1[1L] * 0.2, mono = TRUE, range = c(-1, 1))
  expect_identical(r9$method, "transformed")
  expect_equal(r9$ci, c(tanh(0.3 - q * 0.2), 1), tolerance = 1e-14)
  f9b <- function(p) if (p[[1L]] < 0) NaN else -tanh(p[[1L]])
  r9b <- ci(f9b, -g1, se = g1[1L] * 0.2, mono = TRUE, range = c(-1, 1))
  expect_equal(r9b$ci, c(-tanh(0.3 + q * 0.2), 1), tolerance = 1e-14)
  # ... and without a finite bound the delta method is used
  expect_identical(ci(f9, g1, se = g1[1L] * 0.2, mono = TRUE)$method, "delta")
  # a map that is not monotone on the interval (the estimate is not between
  # the mapped end points) goes to the delta method
  f10 <- function(p) p[[1L]]^2
  r10 <- .mcop_dep_ci(f10, c(0.01, 0, 0), 1e-4, 0.02 * 0.2, c(0.02, 0, 0), V, free, q, mono = TRUE)
  expect_identical(r10$method, "delta")
  # an estimate just outside the parameter space (quadrature error of rho_eps
  # near perfect dependence) is compared after the clamp: still transformed
  f11 <- function(p) 1.002 * tanh(3 * p[[3L]])
  par11 <- c(0, 0, 1.5)
  r11 <- .mcop_dep_ci(f11, par11, f11(par11), 1e-3, c(0, 0, 1e-2), V, free, q, mono = TRUE,
                      range = c(-1, 1))
  expect_gt(f11(par11), 1)
  expect_identical(r11$method, "transformed")
  expect_identical(r11$ci[2L], 1)
  # a measure that underflows at the estimate (gradient exactly 0, standard
  # error 0) but moves over the link-scale interval of its own parameter:
  # lambda_L = 2^(-1 / theta) of a Clayton copula with theta = exp(-8)
  par12 <- c(-8, 0, 0)
  V12 <- diag(c(16, 1, 1))
  f12 <- function(p) 2^(-1 / exp(p[[1L]]))
  expect_identical(f12(par12), 0)
  r12 <- .mcop_dep_ci(f12, par12, 0, 0, c(0, 0, 0), V12, free, q, mono = TRUE, range = c(0, 1),
                      cand = 1L)
  expect_identical(r12$method, "transformed")
  expect_equal(r12$ci, c(0, 2^(-1 / exp(-8 + q * 4))), tolerance = 1e-14)
  expect_gt(r12$ci[2L], 0.1)
  # ... while a structural zero stays constant with the same candidate, and so
  # does the underflow case when two free parameters could move the measure
  expect_identical(.mcop_dep_ci(function(p) 0, par12, 0, 0, c(0, 0, 0), V12, free, q,
                                mono = TRUE, range = c(0, 1), cand = 1L)$method, "constant")
  expect_identical(.mcop_dep_ci(f12, par12, 0, 0, c(0, 0, 0), V12, free, q, mono = TRUE,
                                range = c(0, 1), cand = 1:2)$method, "constant")
  expect_identical(.mcop_dep_ci(f12, par12, 0, 0, c(0, 0, 0), V12, c(FALSE, TRUE, TRUE), q,
                                mono = TRUE, range = c(0, 1), cand = 1L)$method, "constant")
  expect_error(.mcop_ci_level(1), "in \\(0, 1\\)")
  expect_error(.mcop_ci_level(c(0.9, 0.95)), "one number")
  expect_equal(.mcop_ci_level(0.95), q)
})

test_that("closed interval: dependence() of a Gaussian-copula fit (tau, rho_eps mapped; the rest delta)", {
  fit <- fit_gp()$fit
  dep <- dependence(fit, covariance = FALSE, interval = "closed")
  expect_identical(names(dep), ci_tr_cols)
  expect_identical(attr(dep, "level"), 0.95)
  expect_match(attr(dep, "ci_note"), "mapped through it", fixed = TRUE)
  z <- ci_tr_link_ends(fit, "cop12:z_rho")
  tau <- ci_tr_row(dep, "tau")
  reps <- ci_tr_row(dep, "rho_eps")
  expect_identical(c(tau$ci.method, reps$ci.method), rep("transformed", 2L))
  # the interval is the mapped link-scale interval
  expect_equal(ci_tr_ci(tau), (2 / pi) * asin(tanh(z)), tolerance = 1e-12)
  expect_equal(ci_tr_ci(reps), tanh(z), tolerance = 1e-12)
  # it covers a value exactly when the link-scale interval covers its link value
  # (both end points of one are end points of the other), stays in the
  # parameter space and contains the estimate
  for (r in list(tau, reps)) {
    expect_true(r$conf.low > -1 && r$conf.high < 1)
    expect_true(r$conf.low < r$estimate && r$estimate < r$conf.high)
  }
  # the estimate and the standard error are those of the delta method
  rho <- tanh(coef(fit)[["cop12:z_rho"]])
  sz <- sqrt(diag(vcov(fit))[["cop12:z_rho"]])
  expect_equal(tau$estimate, (2 / pi) * asin(rho), tolerance = 1e-12)
  expect_equal(tau$std.error, (2 / pi) * sqrt(1 - rho^2) * sz, tolerance = 1e-6)
  expect_equal(reps$std.error, (1 - rho^2) * sz, tolerance = 1e-6)
  # the transformed interval is not the delta interval at this N ...
  expect_gt(max(abs(ci_tr_ci(reps) - (reps$estimate + c(-1, 1) * ci_tr_q * reps$std.error))), 1e-4)
  # one rule for every row: the random-effect standard
  # deviations (exp of one parameter) and, for two outcomes, their correlation
  # (tanh of one parameter) are transformed too
  sdb <- dep[dep$measure == "sd_b", ]
  expect_identical(sdb$ci.method, rep("transformed", 2L))
  for (k in 1:2)
    expect_equal(c(sdb$conf.low[k], sdb$conf.high[k]),
                 exp(ci_tr_link_ends(fit, paste0("y", k, ":log_sd_b"))), tolerance = 1e-12)
  expect_true(all(sdb$conf.low > 0))
  rc <- ci_tr_row(dep, "re_corr")
  expect_identical(rc$ci.method, "transformed")
  expect_equal(ci_tr_ci(rc), tanh(ci_tr_link_ends(fit, "re:z_12")), tolerance = 1e-12)
  expect_equal(rc$std.error, (1 - rc$estimate^2) * sqrt(diag(vcov(fit))[["re:z_12"]]),
               tolerance = 1e-8)
  # ... and the measures of several parameters keep the delta interval
  dl <- dep[!dep$measure %in% c("tau", "rho_eps", "lambda_L", "lambda_U", "sd_b", "re_corr"), ]
  expect_setequal(dl$measure, c("rho_W", "rho_A", "rho_A/rho_W"))
  expect_true(all(dl$ci.method == "delta"))
  expect_equal(dl$conf.low, dl$estimate - ci_tr_q * dl$std.error, tolerance = 1e-14)
  expect_equal(dl$conf.high, dl$estimate + ci_tr_q * dl$std.error, tolerance = 1e-14)
  # structural zeros: the tail dependence of a Gaussian copula
  lam <- dep[dep$measure %in% c("lambda_L", "lambda_U"), ]
  expect_identical(lam$ci.method, rep("constant", 2L))
  expect_identical(c(lam$conf.low, lam$conf.high), rep(0, 4L))
  # level: only the interval columns change
  d80 <- dependence(fit, covariance = FALSE, interval = "closed", level = 0.8)
  expect_identical(d80[1:4], dep[1:4], ignore_attr = TRUE)
  expect_identical(attr(d80, "level"), 0.8)
  expect_equal(ci_tr_ci(ci_tr_row(d80, "tau")),
               (2 / pi) * asin(tanh(ci_tr_link_ends(fit, "cop12:z_rho", 0.8))), tolerance = 1e-12)
  expect_lt(ci_tr_row(d80, "tau")$conf.high, tau$conf.high)
  expect_error(dependence(fit, level = 95), "level")
  # se = FALSE: no interval; the columns stay
  d0 <- dependence(fit, se = FALSE, covariance = FALSE)
  expect_identical(names(d0), ci_tr_cols)
  expect_identical(d0$estimate, dep$estimate)
  expect_true(all(is.na(d0$conf.low)) && all(is.na(d0$conf.high)) && all(is.na(d0$ci.method)))
})

test_that("the transformed and the delta interval agree as the variance shrinks", {
  # First-order agreement: with the variance divided by k (a panel k times
  # larger) the two intervals differ by O(1 / k) and the standard error is
  # O(1 / sqrt(k)), so the difference in standard errors falls like
  # 1 / sqrt(k). Measured at k = 1, 100, 1e4: 0.34, 0.035, 0.0035 (rho_eps;
  # tau 0.18, 0.018, 0.0017).
  fit <- fit_gp()$fit
  gap <- function(k) {
    f <- fit
    f$vcov <- fit$vcov / k
    d <- dependence(f, covariance = FALSE, interval = "closed")
    d <- d[d$measure %in% c("tau", "rho_eps"), ]
    expect_identical(d$ci.method, rep("transformed", 2L))
    dl <- cbind(d$estimate - ci_tr_q * d$std.error, d$estimate + ci_tr_q * d$std.error)
    max(abs(cbind(d$conf.low, d$conf.high) - dl) / d$std.error)
  }
  g <- vapply(c(1, 100, 1e4), gap, 0)
  expect_gt(g[1L], 0.05)
  expect_lt(g[2L], 0.05)
  expect_lt(g[3L], 0.005)
  expect_equal(g[1L] / g[2L], 10, tolerance = 0.2)
  expect_equal(g[2L] / g[3L], 10, tolerance = 0.05)
})

test_that("Clayton fit, tau, lambda_L and rho_eps are the mapped link-scale interval", {
  skip_on_cran()   # 2.1 s in CRAN mode
  # a small panel with strong dependence (1.2 s): tau 0.62, lambda_L 0.81, the
  # link-scale standard error of log(theta) is 0.70 (the fit is shared with
  # test-modelB-dependence-union.R)
  fit <- fit_gc()$fit
  expect_true(fit$regular)
  dep <- dependence(fit, covariance = FALSE, interval = "closed")
  th <- exp(ci_tr_link_ends(fit, "cop12:log_theta"))
  expect_gt(sqrt(diag(vcov(fit))[["cop12:log_theta"]]), 0.5)
  ref <- list(tau = th / (th + 2), lambda_L = 2^(-1 / th),
              rho_eps = vapply(th, function(t) .mcop_rho_eps(.mcop_pairC(cop_("clayton", t))), 0))
  rng <- list(tau = c(-1, 1), lambda_L = c(0, 1), rho_eps = c(-1, 1))
  for (m in names(ref)) {
    r <- ci_tr_row(dep, m)
    expect_identical(r$ci.method, "transformed", label = m)
    expect_equal(ci_tr_ci(r), ref[[m]], tolerance = 1e-10, label = m)
    expect_true(r$conf.low >= rng[[m]][1L] && r$conf.high <= rng[[m]][2L], label = m)
    expect_true(r$conf.low < r$estimate && r$estimate < r$conf.high, label = m)
  }
  # the delta interval of lambda_L leaves the parameter space here (upper end
  # 1.04); the transformed one cannot (upper end 0.95)
  r <- ci_tr_row(dep, "lambda_L")
  expect_gt(r$estimate + ci_tr_q * r$std.error, 1)
  expect_lt(r$conf.high, 0.96)
  # no upper tail dependence: a structural zero
  expect_identical(ci_tr_row(dep, "lambda_U")[c("conf.low", "conf.high", "ci.method")],
                   data.frame(conf.low = 0, conf.high = 0, ci.method = "constant"),
                   ignore_attr = TRUE)
  # `interval = "closed"`: the Wald test of tau = 0 rejects
  # here (tau is several standard errors from 0), so the intervals above are not closed at
  # independence. With the copula parameter moved towards independence
  # (theta = exp(-3), link-scale standard error 2; the fit with the parameter
  # set by hand stands for a fit of nearly independent data) the test does not
  # reject and the three intervals are extended to 0, with the mapped upper
  # end points
  r <- ci_tr_row(dep, "tau")
  expect_gt(abs(r$estimate) / r$std.error, ci_tr_q)
  fw <- fit
  fw$par[["cop12:log_theta"]] <- -3
  fw$coefficients <- fw$par
  fw$vcov["cop12:log_theta", ] <- 0
  fw$vcov[, "cop12:log_theta"] <- 0
  fw$vcov["cop12:log_theta", "cop12:log_theta"] <- 4
  dw <- dependence(fw, covariance = FALSE, interval = "closed")
  tw <- ci_tr_row(dw, "tau")
  expect_equal(tw$estimate, exp(-3) / (exp(-3) + 2), tolerance = 1e-12)
  expect_lt(abs(tw$estimate) / tw$std.error, ci_tr_q)
  thw <- exp(-3 + ci_tr_q * 2)
  refw <- list(tau = thw / (thw + 2), lambda_L = 2^(-1 / thw),
               rho_eps = .mcop_rho_eps(.mcop_pairC(cop_("clayton", thw))))
  for (m in names(refw)) {
    r <- ci_tr_row(dw, m)
    expect_identical(r$ci.method, "transformed, closed at independence", label = m)
    expect_identical(r$conf.low, 0, label = m)
    expect_equal(r$conf.high, refw[[m]], tolerance = 1e-10, label = m)
    expect_gt(r$estimate, 0, label = m)
  }
  expect_identical(ci_tr_row(dw, "lambda_U")$ci.method, "constant")
  # the rows of the other parameters are not touched, and the note names the method
  expect_identical(dw[!dw$measure %in% c("tau", "lambda_L", "rho_eps", "rho_W", "rho_A/rho_W"), ],
                   dep[!dep$measure %in% c("tau", "lambda_L", "rho_eps", "rho_W", "rho_A/rho_W"), ],
                   ignore_attr = TRUE)
  expect_match(attr(dw, "ci_note"), "closed at independence")
  # (to save CRAN time: the two other levels and the covariance decomposition
  # under NOT_CRAN only; the closure at the default level is tested above)
  skip_on_cran()
  # at a level whose test rejects (50%: z = 0.67, tau / se = 1 / (2 (1 - tau)) =
  # 0.51 does not exceed it; 30%: z = 0.39 does), the transformed interval is kept
  expect_identical(ci_tr_row(dependence(fw, covariance = FALSE, interval = "closed", level = 0.5),
                            "tau")$ci.method, "transformed, closed at independence")
  d30 <- ci_tr_row(dependence(fw, covariance = FALSE, interval = "closed", level = 0.3), "tau")
  expect_identical(d30$ci.method, "transformed")
  expect_gt(d30$conf.low, 0)
  # covariance decomposition: delta method
  dc <- dependence(fit, nq = 9L, nq_se = 5L, interval = "closed")
  cv <- dc[grepl("^cov_", dc$measure), ]
  expect_identical(cv$ci.method, rep("delta", 3L))
  expect_equal(cv$conf.low, cv$estimate - ci_tr_q * cv$std.error, tolerance = 1e-14)
  expect_equal(cv$conf.high, cv$estimate + ci_tr_q * cv$std.error, tolerance = 1e-14)
  expect_identical(dc[!grepl("^cov_", dc$measure), ], dep, ignore_attr = TRUE)
})

test_that("transformed interval: rotations, Gumbel, Frank and t copulas", {
  skip_on_cran()
  fitc <- function(copula, rotation = 0, seed = 21, mg = c("gaussian", "gaussian"), ...) {
    d <- sim_panel(mg, copula, rotation = rotation, N = 80, T = 3, seed = seed)
    fit_sim(d, mg, copula = copula, rotation = rotation, n_starts = c(margin = 1, dep = 1),
            control = list(quad_check = FALSE), ...)
  }
  inside <- function(dep) {
    r <- dep[dep$measure %in% c("tau", "rho_eps", "lambda_L", "lambda_U") &
               !is.na(dep$ci.method) & dep$ci.method == "transformed", ]
    lo <- ifelse(grepl("^lambda", r$measure), 0, -1)
    expect_true(all(r$conf.low >= lo & r$conf.high <= 1))
    expect_true(all(r$conf.low <= r$estimate & r$estimate <= r$conf.high))
  }
  # Clayton rotated by 90 degrees: tau and rho_eps decrease with theta
  f <- fitc("clayton", 90)
  dep <- dependence(f, covariance = FALSE, interval = "closed")
  th <- exp(ci_tr_link_ends(f, "cop12:log_theta"))
  r <- ci_tr_row(dep, "tau")
  expect_identical(r$ci.method, "transformed")
  expect_lt(r$estimate, 0)
  expect_equal(ci_tr_ci(r), rev(-th / (th + 2)), tolerance = 1e-10)
  expect_equal(ci_tr_ci(ci_tr_row(dep, "rho_eps")),
               rev(vapply(th, function(t) .mcop_rho_eps(.mcop_pairC(cop_("clayton", t, 90))), 0)),
               tolerance = 1e-10)
  # no tail dependence in the lower-left and upper-right corners
  expect_identical(dep$ci.method[dep$measure %in% c("lambda_L", "lambda_U")],
                   rep("constant", 2L))
  inside(dep)
  # survival Gumbel: lower tail dependence 2 - 2^(1 / theta)
  f <- fitc("gumbel", 180)
  dep <- dependence(f, covariance = FALSE, interval = "closed")
  th <- 1 + exp(ci_tr_link_ends(f, "cop12:log_theta_m1"))
  expect_equal(ci_tr_ci(ci_tr_row(dep, "tau")), 1 - 1 / th, tolerance = 1e-10)
  expect_equal(ci_tr_ci(ci_tr_row(dep, "lambda_L")), 2 - 2^(1 / th), tolerance = 1e-10)
  expect_identical(ci_tr_row(dep, "lambda_L")$ci.method, "transformed")
  expect_identical(ci_tr_row(dep, "lambda_U")$ci.method, "constant")
  inside(dep)
  # Frank: identity link
  f <- fitc("frank")
  dep <- dependence(f, covariance = FALSE, interval = "closed")
  th <- ci_tr_link_ends(f, "cop12:theta")
  expect_equal(ci_tr_ci(ci_tr_row(dep, "tau")),
               vapply(th, function(t) .mcop_tau(cop_("frank", t)), 0), tolerance = 1e-10)
  expect_identical(ci_tr_row(dep, "rho_eps")$ci.method, "transformed")
  inside(dep)
  # t copula with nu fixed (a count margin: no rho_eps, whose Hoeffding grid
  # takes 4 s per evaluation for the t copula): one free copula parameter,
  # every measure is transformed
  f <- fitc("t", mg = c("gaussian", "poisson"), fixed = c("cop:log_nu_m2" = log(3)))
  expect_true(f$regular)
  dep <- dependence(f, covariance = FALSE, interval = "closed")
  z <- ci_tr_link_ends(f, "cop12:z_rho")
  for (m in c("tau", "lambda_L", "lambda_U"))
    expect_identical(ci_tr_row(dep, m)$ci.method, "transformed", label = m)
  expect_equal(ci_tr_ci(ci_tr_row(dep, "tau")), (2 / pi) * asin(tanh(z)), tolerance = 1e-10)
  lam <- 2 * stats::pt(-sqrt(6 * (1 - tanh(z)) / (1 + tanh(z))), 6)
  expect_equal(ci_tr_ci(ci_tr_row(dep, "lambda_L")), lam, tolerance = 1e-10)
  expect_equal(ci_tr_ci(ci_tr_row(dep, "lambda_U")), lam, tolerance = 1e-10)
  inside(dep)
  # nu estimated: tau moves with rho alone and stays transformed; the tail
  # dependence moves with rho and nu and keeps the delta method. The fit above
  # with nu declared free and given a variance stands for such a fit (a
  # regular t fit with a free nu needs a much larger panel).
  f2 <- f
  f2$free[["cop:log_nu_m2"]] <- TRUE
  f2$vcov["cop:log_nu_m2", "cop:log_nu_m2"] <- 0.09
  dep2 <- dependence(f2, covariance = FALSE, interval = "closed")
  r <- ci_tr_row(dep2, "tau")
  expect_identical(r$ci.method, "transformed")
  expect_identical(r[3:6], ci_tr_row(dep, "tau")[3:6], ignore_attr = TRUE)
  for (m in c("lambda_L", "lambda_U")) {
    r <- ci_tr_row(dep2, m)
    expect_identical(r$ci.method, "delta", label = m)
    expect_gt(r$std.error, ci_tr_row(dep, m)$std.error)
    expect_equal(ci_tr_ci(r), r$estimate + c(-1, 1) * ci_tr_q * r$std.error, tolerance = 1e-12)
  }
})

test_that("transformed interval, three outcomes: pair copulas transformed, the non-pivot pair delta; re_corr", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "gaussian", "gaussian"), "gaussian", pivot = 2, N = 80, T = 3,
                 seed = 31)
  f <- fit_sim(d, c("gaussian", "gaussian", "gaussian"), copula = "gaussian",
               n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  dep <- dependence(f, covariance = FALSE, interval = "closed")
  tp <- dep[dep$measure == "tau", ]
  expect_identical(nrow(tp), 3L)
  expect_identical(tp$ci.method, rep("transformed", 3L))
  expect_true(all(tp$conf.low > -1 & tp$conf.high < 1 & tp$conf.low < tp$estimate &
                    tp$estimate < tp$conf.high))
  # the unconditional tau of the non-pivot pair moves with the three parameters
  tu <- ci_tr_row(dep, "tau_unconditional")
  expect_identical(tu$ci.method, "delta")
  expect_equal(ci_tr_ci(tu), tu$estimate + c(-1, 1) * ci_tr_q * tu$std.error, tolerance = 1e-12)
  re <- dep[dep$measure == "rho_eps", ]
  expect_identical(c(sum(re$ci.method == "transformed"), sum(re$ci.method == "delta")),
                   c(2L, 1L))
  # three outcomes: in the internal order (A, B, P) = (y1,
  # y3, y2) of the Cholesky factor, the correlations of A with B and of A with
  # the pivot are tanh of one parameter each and are transformed; the one of
  # B with the pivot moves with the three parameters and keeps the delta
  # method. The standard deviations are transformed
  expect_identical(unname(f$mcop$order[c("A", "B", "P")]), c(1L, 3L, 2L))
  for (pr in list(c("y1-y3", "re:z_13"), c("y1-y2", "re:z_12"))) {
    r <- ci_tr_row(dep, "re_corr", pr[1L])
    expect_identical(r$ci.method, "transformed", label = pr[1L])
    expect_equal(r$estimate, tanh(coef(f)[[pr[2L]]]), tolerance = 1e-12, label = pr[1L])
    expect_equal(ci_tr_ci(r), tanh(ci_tr_link_ends(f, pr[2L])), tolerance = 1e-12, label = pr[1L])
    expect_equal(r$std.error, (1 - r$estimate^2) * sqrt(diag(vcov(f))[[pr[2L]]]),
                 tolerance = 1e-8, label = pr[1L])
  }
  r <- ci_tr_row(dep, "re_corr", "y2-y3")
  expect_identical(r$ci.method, "delta")
  expect_equal(ci_tr_ci(r), r$estimate + c(-1, 1) * ci_tr_q * r$std.error, tolerance = 1e-12)
  expect_identical(dep$ci.method[dep$measure == "sd_b"], rep("transformed", 3L))
  # with the first two correlation parameters fixed (not estimated), the third
  # correlation is an increasing function of its one free parameter,
  # R_BP = R_AB R_AP + tanh(z) sqrt((1 - R_AB^2)(1 - R_AP^2)): transformed. The
  # fit with two parameters marked fixed stands for a fit with `fixed =`
  g <- f
  fx <- c("re:z_13", "re:z_12")
  g$free[fx] <- FALSE
  g$vcov[fx, ] <- 0
  g$vcov[, fx] <- 0
  dg <- dependence(g, covariance = FALSE, interval = "closed")
  rg <- ci_tr_row(dg, "re_corr", "y2-y3")
  expect_identical(rg$ci.method, "transformed")
  rr <- tanh(coef(f)[fx])
  expect_equal(ci_tr_ci(rg), prod(rr) + tanh(ci_tr_link_ends(f, "re:z_32.1")) *
                 sqrt(prod(1 - rr^2)), tolerance = 1e-10)
  expect_true(all(is.na(dg$ci.method[dg$measure == "re_corr" & dg$pair != "y2-y3"])))
})

test_that("rho_eps of the non-pivot pair keeps the delta method when two vine parameters are fixed", {
  skip_on_cran()
  # Gaussian vine with pivot y2. With r_23 and r_13|2 fixed, R_13 is a function
  # of r_12 alone, R_13 = r_12 r_23 + r_13|2 sqrt((1 - r_12^2)(1 - r_23^2)),
  # with a maximum at r_12 = r_23 / sqrt(r_23^2 + r_13|2^2 (1 - r_23^2)). The
  # fixed values put that maximum inside the link-scale interval of r_12, so
  # the image of the interval is not spanned by the mapped end points. The fit
  # with two parameters marked fixed stands for a fit with `fixed =`.
  d <- sim_panel(c("gaussian", "gaussian", "gaussian"), "gaussian", pivot = 2, N = 60, T = 3,
                 seed = 31)
  f <- fit_sim(d, c("gaussian", "gaussian", "gaussian"), copula = "gaussian",
               n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  nm <- names(coef(f))
  n12 <- grep("^cop12:", nm, value = TRUE)
  n23 <- grep("^cop23:", nm, value = TRUE)
  n13 <- nm[startsWith(nm, "cop13.2:")]
  expect_identical(lengths(list(n12, n23, n13)), c(1L, 1L, 1L))
  zr <- coef(f)[[n12]]
  s <- sqrt(vcov(f)[n12, n12])
  turn <- tanh(zr + 1.5 * s)                       # inside (estimate, upper end)
  r23 <- 0.5
  r132 <- r23 * sqrt(1 - turn^2) / turn / sqrt(1 - r23^2)
  g <- f
  g$par[[n23]] <- atanh(r23)
  g$par[[n13]] <- atanh(r132)
  g$coefficients <- g$par
  g$free[c(n23, n13)] <- FALSE
  g$vcov[c(n23, n13), ] <- 0
  g$vcov[, c(n23, n13)] <- 0
  dg <- dependence(g, covariance = FALSE, interval = "closed")
  rAB <- function(r12) r12 * r23 + r132 * sqrt((1 - r12^2) * (1 - r23^2))
  ends <- tanh(zr + c(-1, 1) * ci_tr_q * s)
  # the map is not monotone on the interval: its maximum exceeds both end points
  expect_gt(rAB(turn), max(rAB(ends)) + 1e-4)
  r <- ci_tr_row(dg, "rho_eps", "y1-y3")
  expect_equal(r$estimate, rAB(tanh(zr)), tolerance = 1e-10)
  expect_identical(r$ci.method, "delta")
  expect_equal(ci_tr_ci(r), r$estimate + c(-1, 1) * ci_tr_q * r$std.error, tolerance = 1e-12)
  expect_identical(ci_tr_row(dg, "tau_unconditional")$ci.method, "delta")
  # the pair copula that is still estimated keeps its transformed intervals;
  # the fixed ones have no standard error and no interval
  expect_identical(ci_tr_row(dg, "rho_eps", "y1-y2")$ci.method, "transformed")
  expect_identical(ci_tr_row(dg, "tau", "y1-y2")$ci.method, "transformed")
  expect_true(is.na(ci_tr_row(dg, "rho_eps", "y2-y3")$ci.method))
  expect_true(is.na(ci_tr_row(dg, "tau", "y2-y3")$std.error))
})

test_that("dependence() interval: level near 1, the note, arguments caught by `...`", {
  fit <- fit_gp()$fit
  # a level whose normal quantile is infinite in double precision is refused
  expect_error(.mcop_ci_level(1 - 1e-16), "too close to 1")
  expect_error(dependence(fit, covariance = FALSE, level = 1 - 1e-16), "too close to 1")
  expect_true(is.finite(.mcop_ci_level(1 - 1e-15)))
  expect_true(is.finite(.mcop_ci_level(1e-300)))
  # "constant" is described as constant over the interval, not only as a
  # structural zero
  nt <- attr(dependence(fit, se = FALSE, covariance = FALSE), "ci_note")
  expect_match(nt, "constant over the interval")
  expect_match(nt, "double precision")
  # tau saturated at 1 in double precision at the estimate and at both end
  # points is "constant" without being a structural zero
  f73 <- function(p) exp(p[[1L]]) / (exp(p[[1L]]) + 2)
  r <- .mcop_dep_ci(f73, c(73, 0), f73(c(73, 0)), 0, c(0, 0), diag(c(4, 1)), c(TRUE, TRUE),
                    ci_tr_q, mono = TRUE, range = c(-1, 1), cand = 1L)
  expect_identical(r, list(ci = c(1, 1), method = "constant"))
  # a misspelt or abbreviated `level` is not dropped
  expect_error(dependence(fit, covariance = FALSE, lev = 0.9), "Unused argument.*lev")
  expect_error(dependence(fit, covariance = FALSE, conf.level = 0.9), "conf.level")
  expect_error(dependence(fit, TRUE, FALSE, NULL, NULL, 0.9), "<unnamed>")
  expect_no_error(dependence(fit, se = FALSE, covariance = FALSE, level = 0.9))
})

test_that("at large N the transformed interval is the delta interval within tolerance", {
  skip_on_cran()
  # Continuous margins, Clayton, N = 1000 against N = 60: the distance between
  # the two intervals in standard errors falls about like 1 / sqrt(N)
  # (measured, tau, lambda_L, rho_eps: 0.094, 0.202, 0.092 at N = 60 and
  # 0.014, 0.050, 0.021 at N = 1000).
  gap <- function(N, seed) {
    d <- sim_panel(c("gaussian", "gaussian"), "clayton", N = N, T = 3, seed = seed)
    f <- fit_sim(d, c("gaussian", "gaussian"), copula = "clayton",
                 n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
    dep <- dependence(f, covariance = FALSE, interval = "closed")
    r <- dep[dep$measure %in% c("tau", "lambda_L", "rho_eps"), ]
    expect_identical(r$ci.method, rep("transformed", 3L))
    dl <- cbind(r$estimate - ci_tr_q * r$std.error, r$estimate + ci_tr_q * r$std.error)
    stats::setNames(apply(abs(cbind(r$conf.low, r$conf.high) - dl) / r$std.error, 1L, max),
                    r$measure)
  }
  g_small <- gap(60, 41)
  g_large <- gap(1000, 42)
  expect_true(all(g_large < 0.08))
  expect_true(all(g_large < g_small))
  expect_lt(max(g_large), max(g_small) / 2.5)
})

# ---- independence-closed interval -------------------------------------------------
# `interval = "closed"`. For a Clayton or Gumbel copula independence is the
# limit of the link scale at minus infinity, so the transformed interval never
# contains it. When the Wald test of tau = 0 (|tau| > z se(tau)) does not
# reject at the level of the interval, the
# transformed intervals of the measures of that copula are extended to their
# independence value.

test_that("independence closure: the rule of .mcop_ci_close()", {
  q <- ci_tr_q
  tab <- data.frame(measure = c("tau", "lambda_L", "lambda_U", "rho_eps", "sd_b"),
                    estimate = c(0.03, 2e-5, 0, 0.05, 0.7),
                    std.error = c(0.03, 3e-4, 0, 0.05, 0.1),
                    conf.low = c(0.005, 1e-30, 0, 0.008, 0.5),
                    conf.high = c(0.18, 0.21, 0, 0.29, 0.9),
                    ci.method = c("transformed", "transformed", "constant", "transformed",
                                  "transformed"), stringsAsFactors = FALSE)
  # the test does not reject (0.03 / 0.03 = 1 < 1.96): the transformed rows of
  # the pair copula are extended to 0, the upper ends stay
  r <- .mcop_ci_close(tab, 1L, 1:4, rep(0, 4L), q)
  expect_identical(r$conf.low, c(0, 0, 0, 0, 0.5))
  expect_identical(r$conf.high, tab$conf.high)
  expect_identical(r$ci.method, c(rep("transformed, closed at independence", 2L), "constant",
                                  "transformed, closed at independence", "transformed"))
  expect_identical(r[c("measure", "estimate", "std.error")], tab[c("measure", "estimate",
                                                                   "std.error")])
  # the reported interval contains independence exactly when the test does
  # not reject: it rejects at a level with z below the ratio 1
  expect_identical(.mcop_ci_close(tab, 1L, 1:4, rep(0, 4L), 0.99), tab)
  expect_identical(.mcop_ci_close(tab, 1L, 1:4, rep(0, 4L), 1)$conf.low[1L], 0)
  # a significant tau: nothing changes
  tb2 <- tab
  tb2$std.error[1L] <- 0.01
  expect_identical(.mcop_ci_close(tb2, 1L, 1:4, rep(0, 4L), q), tb2)
  # negative dependence (a copula rotated by 90 or 270 degrees): the upper end
  # goes to 0
  tb3 <- data.frame(estimate = c(-0.03, -0.05), std.error = c(0.03, 0.05),
                    conf.low = c(-0.18, -0.29), conf.high = c(-0.005, -0.008),
                    ci.method = "transformed", stringsAsFactors = FALSE)
  r3 <- .mcop_ci_close(tb3, 1L, 1:2, c(0, 0), q)
  expect_identical(r3$conf.high, c(0, 0))
  expect_identical(r3$conf.low, tb3$conf.low)
  # an independence value other than 0 (the Gumbel parameter of Model C: 1)
  tb4 <- data.frame(estimate = c(1.05, 0.047), std.error = c(0.1, 0.09),
                    conf.low = c(1.001, 0.001), conf.high = c(3.5, 0.71),
                    ci.method = "transformed", stringsAsFactors = FALSE)
  r4 <- .mcop_ci_close(tb4, 2L, 1:2, c(1, 0), q)
  expect_identical(r4$conf.low, c(1, 0))
  expect_identical(r4$conf.high, tb4$conf.high)
  # no closure without a transformed tau row with a positive standard error
  for (bad in list(list("ci.method", "delta"), list("ci.method", NA_character_),
                   list("std.error", 0), list("std.error", NA_real_),
                   list("estimate", NA_real_))) {
    tb5 <- tab
    tb5[[bad[[1L]]]][1L] <- bad[[2L]]
    expect_identical(.mcop_ci_close(tb5, 1L, 1:4, rep(0, 4L), q), tb5)
  }
  expect_identical(.mcop_ci_close(tab, integer(0), 1:4, rep(0, 4L), q), tab)
  expect_identical(.mcop_indep_boundary, c("clayton", "gumbel"))
})

test_that("independence closure: a Clayton copula fitted to independent data (Model B)", {
  skip_on_cran()
  # two Gaussian outcomes, independence copula, N = 150, T = 3 (seed 301): the
  # Clayton fit is regular with tau = 0.035 (standard error 0.036)
  d <- sim_panel(c("gaussian", "gaussian"), "independence", N = 150, T = 3, seed = 301)
  f <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = "clayton",
                                n_starts = c(margin = 1, dep = 1),
                                control = list(quad_check = FALSE)))
  expect_true(f$regular)
  dep <- dependence(f, covariance = FALSE, interval = "closed")
  tau <- ci_tr_row(dep, "tau")
  expect_lt(abs(tau$estimate) / tau$std.error, ci_tr_q)
  # without the closure the interval is the image of the link-scale interval,
  # whose lower end is above 0 whatever the data
  th <- exp(ci_tr_link_ends(f, "cop12:log_theta"))
  expect_gt(th[1L] / (th[1L] + 2), 0)
  # with it, the intervals of the three measures contain independence
  ref <- list(tau = th[2L] / (th[2L] + 2), lambda_L = 2^(-1 / th[2L]),
              rho_eps = .mcop_rho_eps(.mcop_pairC(cop_("clayton", th[2L]))))
  for (m in names(ref)) {
    r <- ci_tr_row(dep, m)
    expect_identical(r$ci.method, "transformed, closed at independence", label = m)
    expect_identical(r$conf.low, 0, label = m)
    expect_equal(r$conf.high, ref[[m]], tolerance = 1e-10, label = m)
  }
  # the delta interval of tau contains 0 too: the closure follows the same test
  expect_lt(tau$estimate - ci_tr_q * tau$std.error, 0)
  expect_identical(ci_tr_row(dep, "lambda_U")$ci.method, "constant")
  expect_identical(dep$ci.method[dep$measure %in% c("sd_b", "re_corr")], rep("transformed", 3L))
  # at a level at which the test rejects, the transformed interval is reported
  lv <- 2 * stats::pnorm(0.9 * abs(tau$estimate) / tau$std.error) - 1
  dl <- ci_tr_row(dependence(f, covariance = FALSE, interval = "closed", level = lv), "tau")
  expect_identical(dl$ci.method, "transformed")
  expect_gt(dl$conf.low, 0)
  # a family with independence inside the link scale needs no closure: the
  # Gaussian fit of the same data has a transformed interval around 0
  fg <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = "gaussian",
                                 n_starts = c(margin = 1, dep = 1),
                                 control = list(quad_check = FALSE)))
  tg <- ci_tr_row(dependence(fg, covariance = FALSE, interval = "closed"), "tau")
  expect_identical(tg$ci.method, "transformed")
  expect_true(tg$conf.low < 0 && tg$conf.high > 0)
})
