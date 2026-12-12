# The "union interval", an option of dependence(), `interval = "union"`. The
# default is the one-sided union (test-modelB-dependence-onesided.R), so every call of
# this file names the interval.
# Every row with a "transformed" interval reports the union of the
# transformed interval and the delta interval, cut to the parameter space of
# the quantity: ci.method "transformed U delta", with ", truncated" when an end
# point of the delta interval lay outside that space. For tau of a Clayton or
# Gumbel copula this reproduces the closure at independence of
# `interval = "closed"`; the closure is kept for the tail dependence and
# rho_eps of such a copula (", closed at independence").
# `interval = "closed"` and `interval = "transformed"` (the plain transformed
# interval) are tested in test-modelB-dependence-closed.R. The Model C and Model D parts
# are in test-modelC-estimator-checks.R and test-modelD-fit.R.
# Only the rule and the Gaussian-copula fit run on CRAN: the default of
# dependence() is tested there by test-modelB-dependence-onesided.R.

ci_un_q <- stats::qnorm(0.975)
ci_un_row <- function(dep, measure) {
  r <- dep[dep$measure == measure, ]
  stopifnot(nrow(r) == 1L)
  r
}
ci_un_u <- "transformed U delta"
ci_un_ut <- "transformed U delta, truncated"

test_that("union interval: the rule of the union", {
  q <- ci_un_q
  # the delta interval inside the transformed one: the transformed interval
  r <- .mcop_ci_unite(c(0.1, 0.5), 0.2, 0.05, q, c(-1, 1))
  expect_identical(r, list(ci = c(0.1, 0.5), method = ci_un_u))
  # the delta interval reaches lower, the transformed one higher
  r <- .mcop_ci_unite(c(0.1, 0.5), 0.2, 0.1, q, c(-1, 1))
  expect_identical(r$method, ci_un_u)
  expect_equal(r$ci, c(0.2 - q * 0.1, 0.5), tolerance = 1e-14)
  # a delta end point outside the parameter space is cut, and the method says so
  r <- .mcop_ci_unite(c(0.005, 0.2), 0.03, 0.03, q, c(0, 1))
  expect_identical(r, list(ci = c(0, 0.2), method = ci_un_ut))
  r <- .mcop_ci_unite(c(0.5, 0.95), 0.9, 0.1, q, c(0, 1))
  expect_identical(r, list(ci = c(0.5, 1), method = ci_un_ut))
  # negative dependence (a copula rotated by 90 or 270 degrees): space [-1, 0]
  r <- .mcop_ci_unite(c(-0.2, -0.005), -0.03, 0.03, q, c(-1, 0))
  expect_identical(r, list(ci = c(-0.2, 0), method = ci_un_ut))
  # standard error 0 (a measure that underflows at the estimate): the
  # transformed interval
  expect_identical(.mcop_ci_unite(c(0, 0.3), 0, 0, q, c(0, 1)),
                   list(ci = c(0, 0.3), method = ci_un_u))
  # the lower end is at the bound 0 exactly when the Wald test does not reject
  for (se in c(0.01, 0.0153, 0.0154, 0.05)) {
    r <- .mcop_ci_unite(c(0.004, 0.2), 0.03, se, q, c(0, 1))
    expect_identical(r$ci[1L] == 0, 0.03 <= q * se)
    expect_identical(r$method == ci_un_ut, 0.03 < q * se)
  }

  # .mcop_dep_ci(union = TRUE): the rows that would be "transformed"
  par <- c(a = 0.3, b = -0.2, c = 1)
  V <- diag(c(0.04, 0.09, 0.01))
  free <- c(TRUE, TRUE, TRUE)
  f1 <- function(p) tanh(p[[1L]])
  g1 <- c(1 - tanh(0.3)^2, 0, 0)
  s1 <- g1[1L] * 0.2
  rt <- .mcop_dep_ci(f1, par, f1(par), s1, g1, V, free, q, mono = TRUE, range = c(-1, 1))
  ru <- .mcop_dep_ci(f1, par, f1(par), s1, g1, V, free, q, mono = TRUE, range = c(-1, 1),
                     union = TRUE)
  expect_identical(rt$method, "transformed")
  expect_identical(ru$method, ci_un_u)
  d <- f1(par) + c(-1, 1) * q * s1
  expect_equal(ru$ci, c(min(rt$ci[1L], d[1L]), max(rt$ci[2L], d[2L])), tolerance = 1e-14)
  # here the transformed interval reaches lower and the delta interval higher
  expect_lt(rt$ci[1L], d[1L])
  expect_gt(d[2L], rt$ci[2L])
  # `space` cuts the union; `range` only clamps the mapped end points
  f2 <- function(p) exp(p[[1L]]) / (exp(p[[1L]]) + 2)
  p2 <- c(-3, 0, 0)
  g2 <- c(2 * exp(-3) / (exp(-3) + 2)^2, 0, 0)
  V2 <- diag(c(4, 1, 1))
  r2 <- .mcop_dep_ci(f2, p2, f2(p2), g2[1L] * 2, g2, V2, free, q, mono = TRUE, range = c(-1, 1),
                     union = TRUE, space = c(0, 1))
  thw <- exp(-3 + q * 2)
  expect_identical(r2$method, ci_un_ut)
  expect_equal(r2$ci, c(0, thw / (thw + 2)), tolerance = 1e-14)
  r2b <- .mcop_dep_ci(f2, p2, f2(p2), g2[1L] * 2, g2, V2, free, q, mono = TRUE,
                      range = c(-1, 1), union = TRUE)
  expect_identical(r2b$method, ci_un_u)
  expect_equal(r2b$ci[1L], f2(p2) - q * g2[1L] * 2, tolerance = 1e-14)
  expect_lt(r2b$ci[1L], 0)
  # rows that are not transformed are not changed by `union`
  same <- function(...) expect_identical(.mcop_dep_ci(..., union = TRUE), .mcop_dep_ci(...))
  same(f1, par, f1(par), s1, g1, V, free, q)                                    # delta
  same(function(p) 0, par, 0, 0, c(0, 0, 0), V, free, q, mono = TRUE)           # constant
  same(f1, par, f1(par), NA_real_, g1, V, free, q, mono = TRUE)                 # no SE
  f4 <- function(p) tanh(p[[1L]] + p[[2L]])
  g4 <- c(rep(1 - tanh(0.1)^2, 2L), 0)
  same(f4, par, f4(par), sqrt(drop(g4 %*% V %*% g4)), g4, V, free, q, mono = TRUE,
       range = c(-1, 1))                                                        # two parameters
  # a measure that underflows at the estimate: the mapped end points
  par12 <- c(-8, 0, 0)
  f12 <- function(p) 2^(-1 / exp(p[[1L]]))
  r12 <- .mcop_dep_ci(f12, par12, 0, 0, c(0, 0, 0), diag(c(16, 1, 1)), free, q, mono = TRUE,
                      range = c(0, 1), cand = 1L, union = TRUE)
  expect_identical(r12$method, ci_un_u)
  expect_equal(r12$ci, c(0, 2^(-1 / exp(-8 + q * 4))), tolerance = 1e-14)

  # parameter space of tau and rho_eps by family and rotation
  expect_identical(.mcop_tau_space("clayton", 0), c(0, 1))
  expect_identical(.mcop_tau_space("gumbel", 180), c(0, 1))
  expect_identical(.mcop_tau_space("clayton", 90), c(-1, 0))
  expect_identical(.mcop_tau_space("gumbel", 270), c(-1, 0))
  for (fam in c("gaussian", "t", "frank", "independence"))
    expect_identical(.mcop_tau_space(fam, 0), c(-1, 1))

  # `interval`
  expect_identical(.mcop_ci_interval("union"), "union")
  expect_identical(.mcop_ci_interval("closed"), "closed")
  expect_error(.mcop_ci_interval("delta"), "must be one of")
  expect_error(.mcop_ci_interval(c("closed", "union")), "must be one of")
  expect_error(.mcop_ci_interval(1), "must be one of")
  expect_identical(.mcop_ci_note_of("union"), .mcop_ci_note_union)
  expect_identical(.mcop_ci_note_of("closed"), .mcop_ci_note)
  expect_identical(.mcop_ci_note_of("transformed"), .mcop_ci_note)
})

test_that("union interval: what is kept of the closure (.mcop_ci_close_union())", {
  # rows of one Clayton or Gumbel copula: tau, lambda_L, lambda_U, rho_eps; a
  # row of another parameter
  tab <- data.frame(measure = c("tau", "lambda_L", "lambda_U", "rho_eps", "sd_b"),
                    estimate = c(0.03, 0.06, 0, 0.05, 0.7),
                    std.error = c(0.03, 0.025, 0, 0.024, 0.1),
                    conf.low = c(0, 0.011, 0, 0.003, 0.5),
                    conf.high = c(0.18, 0.21, 0, 0.29, 0.9),
                    ci.method = c(ci_un_ut, ci_un_u, "constant", ci_un_u, ci_un_u),
                    stringsAsFactors = FALSE)
  # the interval of tau contains 0; those of lambda_L and rho_eps do not (their
  # own delta intervals end above 0): they are extended to 0 and marked
  r <- .mcop_ci_close_union(tab, 1L, 1:4, rep(0, 4L))
  expect_identical(r$conf.low, c(0, 0, 0, 0, 0.5))
  expect_identical(r$conf.high, tab$conf.high)
  expect_identical(r$ci.method, c(ci_un_ut, "transformed U delta, closed at independence",
                                  "constant", "transformed U delta, closed at independence",
                                  ci_un_u))
  expect_identical(r[1:3], tab[1:3])
  # a row that contains its independence value already is not touched
  tb2 <- tab
  tb2$conf.low[2L] <- 0
  tb2$ci.method[2L] <- ci_un_ut
  r2 <- .mcop_ci_close_union(tb2, 1L, 1:4, rep(0, 4L))
  expect_identical(r2[2L, ], tb2[2L, ])
  expect_identical(r2$ci.method[4L], "transformed U delta, closed at independence")
  # the interval of tau excludes 0: nothing changes
  tb3 <- tab
  tb3$conf.low[1L] <- 0.004
  tb3$ci.method[1L] <- ci_un_u
  expect_identical(.mcop_ci_close_union(tb3, 1L, 1:4, rep(0, 4L)), tb3)
  # negative dependence: the upper end goes to 0
  tb4 <- data.frame(estimate = c(-0.03, -0.05), std.error = c(0.03, 0.02),
                    conf.low = c(-0.18, -0.29), conf.high = c(0, -0.008),
                    ci.method = c(ci_un_ut, ci_un_u), stringsAsFactors = FALSE)
  r4 <- .mcop_ci_close_union(tb4, 1L, 1:2, c(0, 0))
  expect_identical(r4$conf.high, c(0, 0))
  expect_identical(r4$conf.low, tb4$conf.low)
  # rows that are not union rows are not touched; no tau row, no closure
  tb5 <- tab
  tb5$ci.method[c(2L, 4L)] <- c("delta", NA)
  expect_identical(.mcop_ci_close_union(tb5, 1L, 1:4, rep(0, 4L)), tb5)
  tb6 <- tab
  tb6$ci.method[1L] <- "delta"
  expect_identical(.mcop_ci_close_union(tb6, 1L, 1:4, rep(0, 4L)), tb6)
  expect_identical(.mcop_ci_close_union(tab, integer(0), 1:4, rep(0, 4L)), tab)
})

test_that("union interval: dependence() of a Gaussian-copula fit, `interval = \"union\"`", {
  fit <- fit_gp()$fit
  q <- ci_un_q
  du <- dependence(fit, covariance = FALSE, interval = "union")
  dt <- dependence(fit, covariance = FALSE, interval = "transformed")
  dc <- dependence(fit, covariance = FALSE, interval = "closed")
  # the union is not the default (the one-sided union is)
  expect_false(identical(du$ci.method, dependence(fit, covariance = FALSE)$ci.method))
  # no Clayton or Gumbel copula: "closed" is the transformed interval
  expect_identical(dc, dt)
  # estimates and standard errors do not depend on `interval`
  expect_identical(du[1:4], dt[1:4])
  tr <- dt$ci.method %in% "transformed"
  expect_setequal(dt$measure[tr], c("sd_b", "re_corr", "tau", "rho_eps"))
  expect_true(all(startsWith(du$ci.method[tr], ci_un_u)))
  expect_identical(du[!tr, ], dt[!tr, ], ignore_attr = TRUE)
  # the union of the two intervals, cut to the parameter space
  lo <- ifelse(du$measure == "sd_b", 0, -1)
  hi <- ifelse(du$measure == "sd_b", Inf, 1)
  dlo <- du$estimate - q * du$std.error
  dhi <- du$estimate + q * du$std.error
  expect_equal(du$conf.low[tr], pmax(pmin(dt$conf.low, dlo), lo)[tr], tolerance = 1e-14)
  expect_equal(du$conf.high[tr], pmin(pmax(dt$conf.high, dhi), hi)[tr], tolerance = 1e-14)
  expect_identical(du$ci.method[tr], ifelse(dlo < lo | dhi > hi, ci_un_ut, ci_un_u)[tr])
  # it contains the transformed interval and the estimate, and is wider than
  # the transformed interval in at least one row
  expect_true(all(du$conf.low[tr] <= dt$conf.low[tr] & du$conf.high[tr] >= dt$conf.high[tr]))
  expect_true(all(du$conf.low[tr] < du$estimate[tr] & du$estimate[tr] < du$conf.high[tr]))
  expect_gt(max((du$conf.high - du$conf.low)[tr] - (dt$conf.high - dt$conf.low)[tr]), 1e-4)
  # the note describes the methods of the result
  expect_match(attr(du, "ci_note"), "union of the transformed interval")
  expect_match(attr(du, "ci_note"), "mapped through it", fixed = TRUE)
  expect_match(attr(du, "ci_note"), "constant over the interval")
  expect_false(grepl("union", attr(dt, "ci_note")))
  # nested in the level
  d80 <- dependence(fit, covariance = FALSE, level = 0.8, interval = "union")
  expect_true(all(d80$conf.low[tr] >= du$conf.low[tr] & d80$conf.high[tr] <= du$conf.high[tr]))
  # `interval` is checked, and must be named in full
  expect_error(dependence(fit, covariance = FALSE, interval = "delta"), "must be one of")
  expect_error(dependence(fit, covariance = FALSE, int = "closed"), "Unused argument.*int")
})

test_that("union interval: Clayton fit; for tau the union reproduces the closure at independence", {
  # each call evaluates rho_eps on its Hoeffding grid, about 1 s: not on CRAN
  skip_on_cran()
  fit <- fit_gc()$fit
  q <- ci_un_q
  du <- dependence(fit, covariance = FALSE, interval = "union")
  dt <- dependence(fit, covariance = FALSE, interval = "transformed")
  expect_identical(du[1:4], dt[1:4])
  for (m in c("tau", "lambda_L", "rho_eps")) {
    u <- ci_un_row(du, m)
    t <- ci_un_row(dt, m)
    sp <- c(0, 1)             # Clayton: tau and rho_eps are in [0, 1], as lambda_L
    d <- u$estimate + c(-1, 1) * q * u$std.error
    expect_identical(t$ci.method, "transformed", label = m)
    expect_equal(c(u$conf.low, u$conf.high),
                 c(max(min(t$conf.low, d[1L]), sp[1L]), min(max(t$conf.high, d[2L]), sp[2L])),
                 tolerance = 1e-14, label = m)
    expect_identical(u$ci.method, if (d[1L] < sp[1L] || d[2L] > sp[2L]) ci_un_ut else ci_un_u,
                     label = m)
  }
  # strong dependence in a small panel: the delta interval of lambda_L leaves
  # [0, 1] at the top (1.04); the union is cut at 1 and says so
  u <- ci_un_row(du, "lambda_L")
  expect_gt(u$estimate + q * u$std.error, 1)
  expect_identical(u$conf.high, 1)
  expect_identical(u$ci.method, ci_un_ut)
  expect_identical(ci_un_row(du, "lambda_U")$ci.method, "constant")
  # the Wald test of tau = 0 rejects: the interval of tau starts above 0
  expect_gt(ci_un_row(du, "tau")$conf.low, 0)

  # the copula parameter moved towards independence (theta = exp(-3),
  # link-scale standard error 2; the stand-in of test-modelB-dependence-closed.R): the Wald
  # test of tau = 0 does not reject, the delta interval reaches below 0, and
  # the union is cut at 0, the independence value: the interval of "closed"
  fw <- fit
  fw$par[["cop12:log_theta"]] <- -3
  fw$coefficients <- fw$par
  fw$vcov["cop12:log_theta", ] <- 0
  fw$vcov[, "cop12:log_theta"] <- 0
  fw$vcov["cop12:log_theta", "cop12:log_theta"] <- 4
  dw <- dependence(fw, covariance = FALSE, interval = "union")
  tw <- ci_un_row(dw, "tau")
  expect_lt(tw$estimate / tw$std.error, q)
  thw <- exp(-3 + q * 2)
  expect_identical(tw$ci.method, ci_un_ut)
  expect_identical(tw$conf.low, 0)
  expect_equal(tw$conf.high, max(thw / (thw + 2), tw$estimate + q * tw$std.error),
               tolerance = 1e-10)
  # the tail dependence and rho_eps contain independence too
  for (m in c("lambda_L", "rho_eps")) {
    u <- ci_un_row(dw, m)
    expect_identical(u$conf.low, 0, label = m)
    expect_true(startsWith(u$ci.method, ci_un_u), label = m)
  }
  expect_gte(ci_un_row(dw, "lambda_L")$conf.high, 2^(-1 / thw) - 1e-10)
  # the rows of the other parameters do not depend on the copula parameter
  keep <- !dw$measure %in% c("tau", "lambda_L", "rho_eps", "rho_W", "rho_A/rho_W")
  expect_identical(dw[keep, ], du[keep, ], ignore_attr = TRUE)

  # against "closed", and at other levels
  db <- dependence(fw, covariance = FALSE, interval = "closed")
  tb <- ci_un_row(db, "tau")
  expect_identical(tb$ci.method, "transformed, closed at independence")
  expect_identical(tb$conf.low, 0)
  expect_equal(tw$conf.high, max(tb$conf.high, tw$estimate + q * tw$std.error), tolerance = 1e-14)
  for (m in c("lambda_L", "rho_eps"))
    expect_gte(ci_un_row(dw, m)$conf.high, ci_un_row(db, m)$conf.high, label = m)
  # the lower end of tau is 0 exactly when the Wald test does not reject, at
  # every level (tau / se = 0.51: z = 0.67 at 50%, z = 0.39 at 30%); when it
  # rejects, the lower end is the smaller of the two lower ends, above 0
  for (lv in c(0.99, 0.95, 0.8, 0.5, 0.3, 0.1)) {
    z <- stats::qnorm(1 - (1 - lv) / 2)
    r <- ci_un_row(dependence(fw, covariance = FALSE, level = lv, interval = "union"), "tau")
    b <- ci_un_row(dependence(fw, covariance = FALSE, level = lv, interval = "closed"), "tau")
    rej <- tw$estimate > z * tw$std.error
    expect_identical(r$conf.low == 0, !rej, label = paste("level", lv))
    expect_identical(b$conf.low == 0, !rej, label = paste("level", lv))
    expect_true(r$conf.low <= b$conf.low && r$conf.high >= b$conf.high,
                label = paste("level", lv))
    if (rej) expect_equal(r$conf.low, min(b$conf.low, tw$estimate - z * tw$std.error),
                          tolerance = 1e-14)
  }
})

test_that("union interval: Clayton and Gumbel copulas fitted to independent data", {
  skip_on_cran()
  q <- ci_un_q
  # two Gaussian outcomes, independence copula, N = 150, T = 3 (seed 301; the
  # data of test-modelB-dependence-closed.R)
  d <- sim_panel(c("gaussian", "gaussian"), "independence", N = 150, T = 3, seed = 301)
  for (cs in list(list("clayton", 0, "cop12:log_theta", "lambda_L"),
                  list("gumbel", 180, "cop12:log_theta_m1", "lambda_L"))) {
    f <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = cs[[1L]],
                                  rotation = cs[[2L]], n_starts = c(margin = 1, dep = 1),
                                  control = list(quad_check = FALSE)))
    expect_true(f$regular, label = cs[[1L]])
    du <- dependence(f, covariance = FALSE, interval = "union")
    db <- dependence(f, covariance = FALSE, interval = "closed")
    dt <- dependence(f, covariance = FALSE, interval = "transformed")
    tau <- ci_un_row(du, "tau")
    expect_lt(tau$estimate / tau$std.error, q, label = cs[[1L]])
    # the plain transformed interval of tau excludes independence
    expect_gt(ci_un_row(dt, "tau")$conf.low, 0, label = cs[[1L]])
    for (m in c("tau", cs[[4L]], "rho_eps")) {
      u <- ci_un_row(du, m)
      b <- ci_un_row(db, m)
      lab <- paste(cs[[1L]], m)
      expect_identical(b$ci.method, "transformed, closed at independence", label = lab)
      expect_true(startsWith(u$ci.method, ci_un_u), label = lab)
      expect_identical(c(u$conf.low, b$conf.low), c(0, 0), label = lab)
      expect_equal(u$conf.high, max(b$conf.high, u$estimate + q * u$std.error),
                   tolerance = 1e-12, label = lab)
    }
    expect_identical(tau$ci.method, ci_un_ut, label = cs[[1L]])
    # sd_b and re_corr: the union with their delta intervals, inside their spaces
    oth <- du[du$measure %in% c("sd_b", "re_corr"), ]
    expect_true(all(startsWith(oth$ci.method, ci_un_u)), label = cs[[1L]])
    expect_true(all(oth$conf.low >= c(0, 0, -1) & oth$conf.high[3L] <= 1), label = cs[[1L]])
  }
  # a family with independence inside its link scale: an interval around 0,
  # not cut
  fg <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = "gaussian",
                                 n_starts = c(margin = 1, dep = 1),
                                 control = list(quad_check = FALSE)))
  tg <- ci_un_row(dependence(fg, covariance = FALSE, interval = "union"), "tau")
  expect_identical(tg$ci.method, ci_un_u)
  expect_true(tg$conf.low < 0 && tg$conf.high > 0)
})

test_that("union interval: three outcomes", {
  skip_on_cran()
  q <- ci_un_q
  d <- sim_panel(c("gaussian", "gaussian", "gaussian"), "gaussian", pivot = 2, N = 80, T = 3,
                 seed = 31)
  f <- fit_sim(d, c("gaussian", "gaussian", "gaussian"), copula = "gaussian",
               n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  du <- dependence(f, covariance = FALSE, interval = "union")
  dt <- dependence(f, covariance = FALSE, interval = "transformed")
  tr <- dt$ci.method %in% "transformed"
  # the rows with a plain transformed interval are the union rows; the others
  # (the non-pivot pair, the third random-effect correlation, rho_W, rho_A)
  # keep the delta method
  expect_true(all(startsWith(du$ci.method[tr], ci_un_u)))
  expect_identical(du[!tr, ], dt[!tr, ], ignore_attr = TRUE)
  expect_identical(sum(tr & du$measure == "re_corr"), 2L)
  expect_true(all(du$conf.low[tr] <= pmin(dt$conf.low, du$estimate - q * du$std.error)[tr] +
                    1e-12 | du$conf.low[tr] %in% c(-1, 0)))
  expect_true(all(du$conf.low[tr] <= dt$conf.low[tr] & du$conf.high[tr] >= dt$conf.high[tr]))
})
