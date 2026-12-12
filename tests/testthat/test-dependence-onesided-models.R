# Tests of the default interval rule of dependence(), the "one-sided union"
# (interval = "onesided"), in cases not covered elsewhere:
#   - the Gaussian serial copula of Model C with the gap-power link:
#     independence is the lower bound 0 of theta and tau, reached only as
#     z_rho1 -> -Inf, so the two rows are extended towards 0;
#   - the share and r1 of the latent table of Model C when one free parameter
#     alone moves them;
#   - the truncation on the upper side (a copula rotated by 90 or 270
#     degrees), through dependence();
#   - further rows: a Gumbel serial copula rotated by 90 and 270 degrees
#     (Model C); a three-outcome vine with a rotated Clayton, a Gumbel and a
#     Clayton pair copula (Model B); a Gumbel link, rotated links and a
#     Clayton or Gumbel period copula given the control (Model D);
#   - r1 of the latent table of Model C when the copula parameter is fixed by
#     the user: an affine function of the share, with the space [rho, 1] and
#     the interval of the share mapped through it;
#   - r2 of that table in the same case: an affine function of the share,
#     with the space [rho^2, 1]; a delta row when the copula parameter is
#     free;
#   - the standard errors of r1 and r2 in that case: that of the share times
#     the slope (no numerical derivative of their own).
# The rule and its other tests: test-modelB-dependence-onesided.R, test-modelC-estimator-checks.R
# and test-modelD-fit.R. Four blocks run on CRAN: the gap-power link, the
# first part of the rotated Gumbel block, r1 and r2/standard errors (small
# Model C fits).

dpr_q <- stats::qnorm(0.975)
dpr_on <- "transformed U delta, one-sided"
dpr_ont <- "transformed U delta, one-sided, truncated"
dpr_onc <- "transformed U delta, one-sided, closed at independence"
dpr_un <- "transformed U delta"
dpr_cl <- "transformed, closed at independence"
# a fit with one link-scale parameter set to `value` and its standard error to
# `se` (no covariance with the other parameters): a stand-in for a fit near a
# bound, as in the other tests of the interval rules
dpr_move <- function(fit, nm, value = -3, se = 2) {
  stopifnot(nm %in% names(fit$par))
  fit$par[[nm]] <- value
  fit$coefficients <- fit$par
  fit$vcov[nm, ] <- 0
  fit$vcov[, nm] <- 0
  fit$vcov[nm, nm] <- se^2
  fit
}
dpr_fitc <- function(d, ...) suppressWarnings(suppressMessages(
  panel_dyncop(y ~ x, d, id = "id", time = "time", split = "full", n_starts = 1, ...)))
# one row of a table of dependence() of Model B or D
dpr_row <- function(dep, measure, pair) {
  r <- dep[dep$measure == measure & grepl(pair, dep$pair, fixed = TRUE), ]
  stopifnot(nrow(r) == 1L)
  r
}
# the one-sided union of a row from its transformed row, written here:
# `side` -1 (null value 0 = lower bound) or 1 (null value 0 = upper bound)
dpr_expect_onesided <- function(p, t, side, label, q = dpr_q) {
  d <- p$estimate + c(-1, 1) * q * p$std.error
  expect_identical(t$ci.method, "transformed", label = label)
  expect_true(startsWith(p$ci.method, dpr_on), label = label)
  closed <- grepl("closed at independence", p$ci.method, fixed = TRUE)
  if (side < 0) {
    expect_identical(p$conf.high, t$conf.high, label = label)
    expect_equal(p$conf.low, if (closed) 0 else max(0, min(t$conf.low, d[1L])),
                 tolerance = 1e-14, label = label)
    if (!closed) expect_identical(p$ci.method, if (d[1L] < 0) dpr_ont else dpr_on, label = label)
    expect_true(p$conf.low >= 0 && p$conf.high <= 1, label = label)
  } else {
    expect_identical(p$conf.low, t$conf.low, label = label)
    expect_equal(p$conf.high, if (closed) 0 else min(0, max(t$conf.high, d[2L])),
                 tolerance = 1e-14, label = label)
    if (!closed) expect_identical(p$ci.method, if (d[2L] > 0) dpr_ont else dpr_on, label = label)
    expect_true(p$conf.low >= -1 && p$conf.high <= 0, label = label)
  }
  invisible(p)
}

test_that("gap-power link of Model C; theta and tau are extended towards independence", {
  q <- dpr_q
  tr <- panel_dyncop_truth("gaussian", "gaussian", gap_power = TRUE)
  d <- panel_dyncop_sim(N = 80, T = 4, truth = tr, gap = c(1, 2, 3), seed = 3)
  f <- dpr_fitc(d, margin = "gaussian", gap = "gap", gap_link = "power",
                control = list(allow_functional_form = TRUE, quad_check = FALSE))
  expect_true(f$regular)
  expect_identical(f$dyn$link_type, "power")
  expect_identical(f$dyn$family, "gaussian")
  nm <- "cop:z_rho1"
  # the maps, written here: rho_it = rho1^gap_it with rho1 = (1 + tanh(z)) / 2
  # in (0, 1); theta is the average over pairs and tau = (2 / pi) asin(theta).
  # Both are increasing in z, lie in (0, 1) and go to 0 only as z -> -Inf
  gp <- f$dyn$gapv[f$dyn$pair]
  expect_true(all(gp %in% c(1, 2, 3)) && length(unique(gp)) == 3L)
  maps <- function(z) {
    th <- mean(((1 + tanh(z)) / 2)^gp)
    c(th, (2 / pi) * asin(th))
  }
  expect_true(all(maps(-15) > 0 & maps(-15) < 1e-12))
  expect_true(all(maps(0) > 0.1 & maps(0) < 0.5))
  expect_true(all(maps(15) > 1 - 1e-6 & maps(15) <= 1))
  cop <- function(ff, ...) dependence(ff, ...)$copula
  # the four intervals of one fit against the rules, written here
  check <- function(ff, label) {
    D <- expect_nested_intervals(function(iv) cop(ff, interval = iv), label)
    z <- ff$par[[nm]]
    s <- sqrt(ff$vcov[nm, nm])
    te <- rbind(maps(z - q * s), maps(z + q * s))
    expect_identical(D$t$quantity, c("theta (average over pairs)", "tau", "lambda_L", "lambda_U"),
                     label = label)
    expect_equal(D$t$estimate[1:2], maps(z), tolerance = 1e-12, label = label)
    # transformed: the mapped end points of the link-scale interval
    expect_identical(D$t$ci.method, c("transformed", "transformed", "constant", "constant"),
                     label = label)
    expect_equal(D$t$conf.low[1:2], te[1L, ], tolerance = 1e-10, label = label)
    expect_equal(D$t$conf.high[1:2], te[2L, ], tolerance = 1e-10, label = label)
    # a Gaussian copula has no tail dependence: structural zeros in every
    # option; and every interval of every option is inside [0, 1]
    tails <- vapply(D, function(x) identical(x$ci.method[3:4], c("constant", "constant")) &&
                      identical(x$conf.high[3:4], c(0, 0)), NA)
    expect_true(all(tails), label = paste(label, "structural zeros"))
    inside <- vapply(D, function(x) all(x$conf.low >= 0 & x$conf.high <= 1 &
                                          x$estimate >= x$conf.low & x$estimate <= x$conf.high), NA)
    expect_true(all(inside), label = paste(label, "inside [0, 1], estimate inside"))
    est <- D$t$estimate[1:2]
    se <- D$t$std.error[1:2]
    dl <- est - q * se
    dh <- est + q * se
    notrej <- est[2L] <= q * se[2L]              # the Wald test of tau = 0
    # "onesided", the default: extended towards 0 by the delta end point, on that
    # side only; the upper end is the transformed one
    expect_identical(D$p$conf.high, D$t$conf.high, label = label)
    expect_equal(D$p$conf.low[2L], max(0, min(te[1L, 2L], dl[2L])), tolerance = 1e-12,
                 label = label)
    expect_identical(D$p$ci.method[2L], if (dl[2L] < 0) dpr_ont else dpr_on, label = label)
    # the interval of tau contains independence exactly when the test does not
    # reject
    expect_identical(D$p$conf.low[2L] == 0, notrej, label = label)
    # theta: its own delta end point; or the closure, when the interval of tau
    # contains 0 and its own would not
    closure <- notrej && min(te[1L, 1L], dl[1L]) > 0
    expect_equal(D$p$conf.low[1L], if (closure) 0 else max(0, min(te[1L, 1L], dl[1L])),
                 tolerance = 1e-12, label = label)
    expect_identical(D$p$ci.method[1L], if (closure) dpr_onc else if (dl[1L] < 0) dpr_ont else
      dpr_on, label = label)
    expect_identical(D$p$conf.low[1L] == 0, notrej, label = label)
    # "union": the same lower ends; the upper end follows the delta end
    # point, cut at 1. The parameter space is [0, 1], not [-1, 1]
    expect_identical(D$u$conf.low, D$p$conf.low, label = label)
    expect_equal(D$u$conf.high[1:2], pmin(1, pmax(te[2L, ], dh)), tolerance = 1e-12,
                 label = label)
    expect_true(all(startsWith(D$u$ci.method[1:2], dpr_un)), label = label)
    expect_false(any(grepl("one-sided", D$u$ci.method)), label = label)
    # "closed": closed at independence when the test does not reject
    expect_identical(D$b$ci.method[1:2], rep(if (notrej) dpr_cl else "transformed", 2L),
                     label = label)
    expect_identical(D$b$conf.low[1:2], if (notrej) c(0, 0) else D$t$conf.low[1:2], label = label)
    expect_identical(D$b$conf.high, D$t$conf.high, label = label)
    D
  }
  # the fit: the test of tau = 0 rejects, both rows start above 0
  D <- check(f, "gap-power")
  expect_identical(D$p, cop(f))
  expect_identical(D$p$ci.method[1:2], rep(dpr_on, 2L))
  expect_true(all(D$p$conf.low[1:2] > 0))
  expect_true(all(D$p$conf.low[1:2] <= D$t$conf.low[1:2]))
  expect_identical(D$b, D$t)
  expect_match(attr(dependence(f), "ci_note"), "gap-power link")

  # near independence (z_rho1 = -3, standard error 2). The plain transformed
  # interval excludes independence whatever the data; the delta end points
  # are below 0
  fw <- dpr_move(f, nm)
  Dw <- check(fw, "gap-power near independence")
  expect_true(all(Dw$t$conf.low[1:2] > 0 & Dw$t$conf.low[1:2] < 1e-5))
  expect_true(all((Dw$t$estimate - q * Dw$t$std.error)[1:2] < 0))
  expect_identical(Dw$p$ci.method[1:2], rep(dpr_ont, 2L))
  expect_identical(Dw$p$conf.low[1:2], c(0, 0))
  expect_identical(Dw$b$ci.method[1:2], rep(dpr_cl, 2L))
  # the union is cut at 0 (uncut it would end below 0, outside the parameter
  # space of this link)
  expect_identical(Dw$u$ci.method[1:2], rep("transformed U delta, truncated", 2L))
  expect_identical(Dw$u$conf.low[1:2], c(0, 0))

  # the closure of theta. For this link the Wald ratio of theta is larger than
  # that of tau: tau / se(tau) = asin(theta) sqrt(1 - theta^2) / se(theta). (For
  # a Clayton or Gumbel parameter it is the other way round, and no closure is
  # needed.) With a standard error between the two critical values the test of
  # tau = 0 does not reject while the delta end point of theta is above 0
  c1 <- cop(dpr_move(f, nm, 0, 1), interval = "transformed")
  r1 <- c1$estimate[1:2] / c1$std.error[1:2]
  th <- c1$estimate[1L]
  expect_gt(r1[1L], r1[2L])
  expect_equal(r1[2L] / r1[1L], asin(th) * sqrt(1 - th^2) / th, tolerance = 1e-6)
  fc <- dpr_move(f, nm, 0, sqrt(r1[1L] * r1[2L]) / q)
  Dc <- check(fc, "gap-power, closure of theta")
  expect_gt(Dc$t$estimate[1L], q * Dc$t$std.error[1L])
  expect_lt(Dc$t$estimate[2L], q * Dc$t$std.error[2L])
  expect_gt(Dc$t$conf.low[1L], 0)
  expect_identical(Dc$p$ci.method[1:2], c(dpr_onc, dpr_ont))
  expect_identical(Dc$p$conf.low[1:2], c(0, 0))
  expect_identical(Dc$u$ci.method[1:2], c("transformed U delta, closed at independence",
                                          "transformed U delta, truncated"))
  expect_identical(Dc$b$ci.method[1:2], rep(dpr_cl, 2L))

  # the rest repeats the rules at other levels and at the far bound: off CRAN
  skip_on_cran()
  # at every level: independence is inside exactly when the test does not
  # reject, under "onesided" and under "closed"
  r <- Dw$t$estimate[2L] / Dw$t$std.error[2L]
  for (k in c(0.5, 0.9, 1.1, 3)) {
    lv <- 2 * stats::pnorm(k * r) - 1
    cl <- cop(fw, level = lv)
    cb <- cop(fw, level = lv, interval = "closed")
    expect_identical(cl$conf.low[1:2] == 0, rep(k > 1, 2L), label = paste("k =", k))
    expect_identical(cl$ci.method[2L], if (k > 1) dpr_ont else dpr_on, label = paste("k =", k))
    expect_identical(cb$ci.method[1:2], rep(if (k > 1) dpr_cl else "transformed", 2L),
                     label = paste("k =", k))
  }
  # the far bound 1 (z_rho1 = 2.5, standard error 1.5): the delta end points
  # are above 1; the union ends at 1, the one-sided union at the transformed
  # end, below 1
  Dh <- check(dpr_move(f, nm, 2.5, 1.5), "gap-power, far bound")
  expect_true(all((Dh$t$estimate + q * Dh$t$std.error)[1:2] > 1))
  expect_identical(Dh$u$conf.high[1:2], c(1, 1))
  expect_true(all(Dh$p$conf.high[1:2] < 1))
  expect_identical(Dh$p$ci.method[1:2], rep(dpr_on, 2L))
})

test_that("Gumbel serial copula rotated by 90 or 270 degrees (Model C), one-sided union", {
  q <- dpr_q
  nm <- "cop:log_theta_m1"
  # On CRAN: one fit (90 degrees) and its stand-in near independence, which is
  # the path of the truncation on the upper side. Off CRAN also the fit itself
  # and the rotation by 270 degrees
  for (rot in if (dc_full()) c(90, 270) else 90) {
    d <- panel_dyncop_sim(N = if (rot == 90) 60 else 100, T = 4, margin = "gaussian",
                          copula = "gumbel", rotation = rot, seed = if (rot == 90) 1 else 278)
    f <- dpr_fitc(d, margin = "gaussian", copula = "gumbel", rotation = rot)
    expect_true(f$regular, label = paste("rotation", rot))
    for (ff in c(if (dc_full()) list(f), list(dpr_move(f, nm)))) {
      weak <- ff$par[[nm]] == -3
      lab <- paste("Gumbel", rot, if (weak) "near independence" else "")
      D <- expect_nested_intervals(function(iv) dependence(ff, interval = iv)$copula, lab)
      expect_identical(D$p, dependence(ff)$copula, label = lab)
      # the maps, written here: theta = 1 + exp(link); tau = -(1 - 1 / theta)
      # after a rotation by 90 or 270 degrees, in [-1, 0], decreasing in theta
      th <- 1 + exp(ff$par[[nm]] + c(-1, 1) * q * sqrt(ff$vcov[nm, nm]))
      expect_identical(D$t$ci.method, c("transformed", "transformed", "constant", "constant"),
                       label = lab)
      expect_equal(c(D$t$conf.low[1L], D$t$conf.high[1L]), th, tolerance = 1e-10, label = lab)
      expect_equal(c(D$t$conf.low[2L], D$t$conf.high[2L]), -(1 - 1 / rev(th)), tolerance = 1e-10,
                   label = lab)
      # the transformed interval of tau never contains independence
      expect_lt(D$t$conf.high[2L], 0, label = lab)
      est <- D$t$estimate
      se <- D$t$std.error
      expect_lt(est[2L], 0, label = lab)
      # "onesided". theta: its independence value 1 is the lower bound at every
      # rotation, and the lower end is extended. tau: independence is the UPPER
      # bound 0 of [-1, 0]; the upper end is extended and the lower end is the
      # transformed one
      p <- D$p
      expect_identical(p$ci.method[3:4], c("constant", "constant"), label = lab)
      expect_identical(p$conf.high[1L], D$t$conf.high[1L], label = lab)
      expect_equal(p$conf.low[1L], max(1, min(th[1L], est[1L] - q * se[1L])), tolerance = 1e-10,
                   label = lab)
      expect_identical(p$conf.low[2L], D$t$conf.low[2L], label = lab)
      expect_equal(p$conf.high[2L], min(0, max(D$t$conf.high[2L], est[2L] + q * se[2L])),
                   tolerance = 1e-12, label = lab)
      expect_true(p$conf.low[2L] > -1 && p$conf.high[2L] <= 0, label = lab)
      # truncated on the upper side exactly when the delta end point is above 0
      expect_identical(p$ci.method[2L], if (est[2L] + q * se[2L] > 0) dpr_ont else dpr_on,
                       label = lab)
      expect_identical(p$ci.method[1L], if (est[1L] - q * se[1L] < 1) dpr_ont else dpr_on,
                       label = lab)
      notrej <- abs(est[2L]) <= q * se[2L]
      expect_identical(p$conf.high[2L] == 0, notrej, label = lab)
      if (weak) {
        # the delta end point of tau is above 0: the interval ends at 0 from
        # below and says so; theta ends at 1
        expect_true(notrej, label = lab)
        expect_identical(p$ci.method[1:2], rep(dpr_ont, 2L), label = lab)
        expect_identical(c(p$conf.low[1L], p$conf.high[2L]), c(1, 0), label = lab)
        expect_identical(D$b$ci.method[1:2], rep(dpr_cl, 2L), label = lab)
        expect_identical(c(D$b$conf.low[1L], D$b$conf.high[2L]), c(1, 0), label = lab)
        expect_identical(D$u$ci.method[1:2], rep("transformed U delta, truncated", 2L), label = lab)
        expect_identical(D$u$conf.high[2L], 0, label = lab)
        expect_identical(D$u$conf.low[2L], D$t$conf.low[2L], label = lab)
      } else if (!notrej) {
        expect_lt(p$conf.high[2L], 0, label = lab)
        expect_gt(p$conf.low[1L], 1, label = lab)
      }
    }
  }
})

test_that("share and r1 of the latent table of Model C with one free parameter", {
  skip_on_cran()
  q <- dpr_q
  share <- function(lsb, ls) exp(2 * lsb) / (exp(2 * lsb) + exp(2 * ls))
  lat <- function(ff) function(iv) dependence(ff, interval = iv)$latent
  d <- panel_dyncop_sim(N = 200, T = 4, margin = "gaussian", seed = 5)
  # (1) log_sd_b fixed by the user at log(0.8), Gaussian margin: the share
  # moves with log_sigma alone and decreases in it. It is 0 only in the limit
  # log_sigma -> Inf (the lower bound, side -1) and 1 only as log_sigma ->
  # -Inf (the far bound)
  expect_true(share(log(0.8), 40) > 0 && share(log(0.8), 40) < 1e-30)
  expect_identical(share(log(0.8), -40), 1)
  f1 <- dpr_fitc(d, margin = "gaussian", fixed = c(log_sd_b = log(0.8)),
                 control = list(quad_check = FALSE))
  expect_false(f1$free[["log_sd_b"]])
  L <- expect_nested_intervals(lat(f1), "sd_b fixed")
  expect_identical(L$p, dependence(f1)$latent)
  ls <- f1$par[["log_sigma"]] + c(-1, 1) * q * sqrt(f1$vcov["log_sigma", "log_sigma"])
  expect_equal(L$t$estimate[3L], share(log(0.8), f1$par[["log_sigma"]]), tolerance = 1e-12)
  expect_equal(c(L$t$conf.low[3L], L$t$conf.high[3L]), share(log(0.8), rev(ls)), tolerance = 1e-10)
  expect_identical(L$t$ci.method[3L], "transformed")
  expect_identical(L$p$ci.method[3L], dpr_on)
  expect_equal(L$p$conf.low[3L],
               max(0, min(L$t$conf.low[3L], L$t$estimate[3L] - q * L$t$std.error[3L])),
               tolerance = 1e-14)
  expect_lt(L$p$conf.low[3L], L$t$conf.low[3L])
  expect_identical(L$p$conf.high[3L], L$t$conf.high[3L])
  # r1 and r2 move with log_sigma and rho: delta rows, the same under the
  # four options
  expect_identical(L$p$ci.method[1:2], c("delta", "delta"))
  expect_identical(L$p[1:2, ], L$t[1:2, ])
  # the standard error of log_sigma raised to 2: the delta end point is below
  # 0 and the interval ends at 0; the upper end is the transformed one, below
  # 1, where the union ends at the far bound 1
  f1w <- dpr_move(f1, "log_sigma", f1$par[["log_sigma"]], 2)
  Lw <- expect_nested_intervals(lat(f1w), "sd_b fixed, wide")
  expect_identical(Lw$p$ci.method[3L], dpr_ont)
  expect_identical(Lw$p$conf.low[3L], 0)
  expect_identical(Lw$p$conf.high[3L], Lw$t$conf.high[3L])
  expect_lt(Lw$p$conf.high[3L], 1)
  expect_gt(Lw$t$conf.low[3L], 0)
  expect_identical(Lw$u$conf.high[3L], 1)
  # (2) log_sigma fixed by the user: the share is a function of log_sd_b alone,
  # as with a probit margin, and is 0 only as log_sd_b -> -Inf
  f2 <- dpr_fitc(d, margin = "gaussian", fixed = c(log_sigma = 0),
                 control = list(quad_check = FALSE))
  L2 <- expect_nested_intervals(lat(f2), "sigma fixed")
  lb <- f2$par[["log_sd_b"]] + c(-1, 1) * q * sqrt(f2$vcov["log_sd_b", "log_sd_b"])
  expect_equal(c(L2$t$conf.low[3L], L2$t$conf.high[3L]), share(lb, 0), tolerance = 1e-10)
  expect_identical(L2$p$ci.method[3L], dpr_on)
  expect_equal(L2$p$conf.low[3L],
               max(0, min(L2$t$conf.low[3L], L2$t$estimate[3L] - q * L2$t$std.error[3L])),
               tolerance = 1e-14)
  expect_identical(L2$p$conf.high[3L], L2$t$conf.high[3L])
  # (3) probit margin, log_sd_b fixed: the share is a fixed quantity (no
  # interval), and r1 = (sd_b^2 + rho) / (sd_b^2 + 1) moves with the copula
  # parameter alone. Its null value is not a bound that the link scale reaches
  # only in the limit, so r1 is not extended: the transformed interval under
  # the default
  dp <- panel_dyncop_sim(N = 200, T = 4, margin = "probit", seed = 7)
  f3 <- dpr_fitc(dp, margin = "probit", fixed = c(log_sd_b = log(0.8)),
                 control = list(quad_check = FALSE))
  L3 <- expect_nested_intervals(lat(f3), "probit, sd_b fixed")
  expect_identical(L3$p$ci.method, c("transformed", "delta", NA))
  expect_identical(L3$p, L3$t)
  expect_identical(L3$b, L3$t)
  zr <- f3$par[["cop:z_rho"]] + c(-1, 1) * q * sqrt(f3$vcov["cop:z_rho", "cop:z_rho"])
  expect_equal(c(L3$p$conf.low[1L], L3$p$conf.high[1L]), (0.64 + tanh(zr)) / 1.64,
               tolerance = 1e-10)
  expect_true(L3$p$conf.low[1L] > -1 && L3$p$conf.high[1L] < 1)
  expect_true(startsWith(L3$u$ci.method[1L], dpr_un))
})

# r1 of the latent table with the copula parameter fixed. With
# w the share and rho the copula parameter, r1 = w + (1 - w) rho. When the
# copula parameter is fixed by the user, r1 = rho + (1 - rho) w is an
# increasing affine function of the share and moves with the one parameter
# that moves the share: its space is [rho, 1], its null value rho is the lower
# bound, reached only in the limit of that parameter, and its interval is the
# image of that of the share (side -1). Three small Gaussian-margin fits; the
# block runs on CRAN.
test_that("r1 of the latent table of Model C is treated as the share it moves with", {
  skip_on_cran()   # 2.4 s in CRAN mode
  q <- dpr_q
  share <- function(lsb, ls) exp(2 * lsb) / (exp(2 * lsb) + exp(2 * ls))
  lat <- function(ff) function(iv) dependence(ff, interval = iv)$latent
  refix <- function(ff, r0) {
    # a stand-in for the fit with the copula parameter fixed at another value
    ff$par[["cop:z_rho"]] <- atanh(r0)
    ff$coefficients <- ff$par
    ff
  }
  # rows 1 (r1) and 3 (the share) of each of the four tables: r1 is the image
  # of the share under x -> rho + (1 - rho) x, with the same method. r2,
  # row 2, is its image under x -> rho^2 + (1 - rho^2) x, and the two
  # standard errors are that of the share times the slope, not numerical
  # derivatives of their own (tolerance 1e-13)
  expect_r1_image <- function(D, rho, label) {
    for (nm in names(D)) {
      s <- D[[nm]][3L, ]
      for (i in 1:2) {
        a <- D[[nm]][i, ]
        r0 <- rho^i
        lab <- paste(label, nm, c("r1", "r2")[i])
        expect_identical(a$ci.method, s$ci.method, label = lab)
        expect_equal(c(a$estimate, a$conf.low, a$conf.high),
                     r0 + (1 - r0) * c(s$estimate, s$conf.low, s$conf.high), tolerance = 1e-10,
                     label = lab)
        expect_equal(a$std.error, (1 - r0) * s$std.error, tolerance = 1e-13, label = lab)
        expect_true(a$conf.low >= r0 && a$conf.high <= 1, label = lab)
      }
    }
    invisible(D)
  }
  d <- panel_dyncop_sim(N = 80, T = 4, margin = "gaussian", seed = 5)

  # (1) log_sigma and the copula parameter fixed (rho = 0): log_sd_b alone
  # moves r1 and the share, and the two are the same number
  f0 <- dpr_fitc(d, margin = "gaussian", fixed = c(log_sigma = 0, "cop:z_rho" = 0),
                 control = list(quad_check = FALSE))
  expect_true(f0$regular)
  expect_identical(unname(f0$free[c("log_sd_b", "log_sigma", "cop:z_rho")]), c(TRUE, FALSE, FALSE))
  L <- expect_r1_image(expect_nested_intervals(lat(f0), "rho fixed at 0"), 0, "rho fixed at 0")
  expect_identical(L$p, dependence(f0)$latent)
  for (nm in names(L)) for (i in 1:2)
    expect_identical(L[[nm]][i, -1L], L[[nm]][3L, -1L], ignore_attr = TRUE, label = paste(nm, i))
  lb <- f0$par[["log_sd_b"]] + c(-1, 1) * q * sqrt(f0$vcov["log_sd_b", "log_sd_b"])
  expect_equal(c(L$t$conf.low[1L], L$t$conf.high[1L]), share(lb, 0), tolerance = 1e-10)
  expect_identical(L$t$ci.method[1L], "transformed")
  expect_identical(L$b, L$t)
  expect_true(startsWith(L$p$ci.method[1L], dpr_on))
  expect_equal(L$p$conf.low[1L],
               max(0, min(L$t$conf.low[1L], L$t$estimate[1L] - q * L$t$std.error[1L])),
               tolerance = 1e-14)
  expect_identical(L$p$conf.high[1L], L$t$conf.high[1L])
  # near no heterogeneity (log_sd_b = -3, standard error 2): the transformed
  # interval excludes 0 whatever the data; the default ends at 0, and so does
  # the union, whose uncut lower end would be negative
  f0w <- dpr_move(f0, "log_sd_b", -3, 2)
  Lw <- expect_r1_image(expect_nested_intervals(lat(f0w), "rho fixed at 0, sd_b small"), 0,
                        "rho fixed at 0, sd_b small")
  expect_gt(Lw$t$conf.low[1L], 0)
  expect_identical(Lw$b, Lw$t)
  expect_identical(Lw$p$ci.method[c(1L, 3L)], rep(dpr_ont, 2L))
  expect_identical(Lw$p$conf.low[c(1L, 3L)], c(0, 0))
  expect_identical(Lw$p$conf.high[1L], Lw$t$conf.high[1L])
  expect_lt(Lw$p$conf.high[1L], 1)
  expect_identical(Lw$u$ci.method[c(1L, 3L)], rep("transformed U delta, truncated", 2L))
  expect_identical(Lw$u$conf.low[c(1L, 3L)], c(0, 0))

  # (2) the copula parameter fixed at 0.3 and at -0.4: the space of r1 is
  # [rho, 1], and rho, its value where the heterogeneity has no share, is the
  # lower bound. The share does not depend on rho
  for (r0 in c(0.3, -0.4)) {
    rho <- tanh(atanh(r0))
    lab <- paste("rho fixed at", r0)
    G <- expect_r1_image(expect_nested_intervals(lat(refix(f0, r0)), lab), rho, lab)
    expect_identical(G$p[3L, ], L$p[3L, ])
    expect_equal(c(G$t$conf.low[1L], G$t$conf.high[1L]), rho + (1 - rho) * share(lb, 0),
                 tolerance = 1e-10)
    expect_equal(G$p$conf.low[1L],
                 max(rho, min(G$t$conf.low[1L], G$t$estimate[1L] - q * G$t$std.error[1L])),
                 tolerance = 1e-14)
    expect_identical(G$p$conf.high[1L], G$t$conf.high[1L])
    lab <- paste(lab, "sd_b small")
    Gw <- expect_r1_image(expect_nested_intervals(lat(refix(f0w, r0)), lab), rho, lab)
    expect_gt(Gw$t$conf.low[1L], rho)
    expect_identical(Gw$p$ci.method[1L], dpr_ont)
    expect_equal(Gw$p$conf.low[1L], rho, tolerance = 1e-15)
    expect_identical(Gw$p$conf.high[1L], Gw$t$conf.high[1L])
    expect_identical(Gw$u$ci.method[1L], "transformed U delta, truncated")
    expect_equal(Gw$u$conf.low[1L], rho, tolerance = 1e-15)
    expect_identical(Gw$b[1L, ], Gw$t[1L, ])
  }
  # the interval of r1 contains rho exactly when the delta end point reaches
  # it, at every level (share 0.12, Wald ratio 1.6)
  g <- refix(dpr_move(f0, "log_sd_b", -1, 0.35), 0.3)
  rho <- tanh(atanh(0.3))
  hit <- vapply(c(0.5, 0.8, 0.95, 0.99), function(lv) {
    z <- stats::qnorm(1 - (1 - lv) / 2)
    r <- dependence(g, level = lv)$latent[1L, ]
    notrej <- r$estimate - z * r$std.error <= rho
    expect_identical(r$conf.low <= rho, notrej, label = paste("level", lv))
    expect_identical(r$ci.method, if (notrej) dpr_ont else dpr_on, label = paste("level", lv))
    notrej
  }, NA)
  expect_identical(hit, c(FALSE, FALSE, TRUE, TRUE))

  # (3) log_sd_b and the copula parameter fixed: log_sigma alone moves r1 and
  # the share, both decreasing in it; the null values rho and 0 are reached
  # only as log_sigma -> Inf
  f1 <- dpr_fitc(d, margin = "gaussian",
                 fixed = c(log_sd_b = log(0.8), "cop:z_rho" = atanh(0.2)),
                 control = list(quad_check = FALSE))
  expect_true(f1$regular)
  rho <- tanh(atanh(0.2))
  L1 <- expect_r1_image(expect_nested_intervals(lat(f1), "sd_b and rho fixed"), rho,
                        "sd_b and rho fixed")
  ls <- f1$par[["log_sigma"]] + c(-1, 1) * q * sqrt(f1$vcov["log_sigma", "log_sigma"])
  expect_equal(c(L1$t$conf.low[1L], L1$t$conf.high[1L]),
               rho + (1 - rho) * share(log(0.8), rev(ls)), tolerance = 1e-10)
  expect_identical(L1$p$ci.method[c(1L, 3L)], rep(dpr_on, 2L))
  expect_equal(L1$p$conf.low[1L],
               max(rho, min(L1$t$conf.low[1L], L1$t$estimate[1L] - q * L1$t$std.error[1L])),
               tolerance = 1e-14)
  expect_identical(L1$p$conf.high[1L], L1$t$conf.high[1L])
  f1w <- dpr_move(f1, "log_sigma", f1$par[["log_sigma"]], 2)
  L1w <- expect_r1_image(expect_nested_intervals(lat(f1w), "sd_b and rho fixed, wide"), rho,
                         "sd_b and rho fixed, wide")
  expect_identical(L1w$p$ci.method[c(1L, 3L)], rep(dpr_ont, 2L))
  expect_equal(L1w$p$conf.low[1L], rho, tolerance = 1e-15)
  expect_gt(L1w$t$conf.low[1L], rho)
  expect_lt(L1w$p$conf.high[1L], 1)
  expect_equal(c(L1w$u$conf.low[1L], L1w$u$conf.high[1L]), c(rho, 1), tolerance = 1e-15)

  # (4) log_sd_b and log_sigma fixed: the copula parameter alone moves r1 =
  # w + (1 - w) tanh(z), in [2 w - 1, 1]. Its null value w (no serial
  # dependence) is at the link value 0, so the default is the transformed
  # interval; the union is cut to that space (not to [-1, 1])
  f2 <- dpr_fitc(d, margin = "gaussian", fixed = c(log_sd_b = log(0.8), log_sigma = 0),
                 control = list(quad_check = FALSE))
  expect_true(f2$regular)
  w <- 0.64 / 1.64
  L2 <- expect_nested_intervals(lat(f2), "share fixed")
  expect_identical(L2$p$ci.method, c("transformed", "delta", NA))
  expect_identical(L2$p, L2$t)
  zr <- f2$par[["cop:z_rho"]] + c(-1, 1) * q * sqrt(f2$vcov["cop:z_rho", "cop:z_rho"])
  expect_equal(c(L2$t$conf.low[1L], L2$t$conf.high[1L]), w + (1 - w) * tanh(zr),
               tolerance = 1e-10)
  # T contains the null value w exactly when the link interval contains 0
  for (z0 in c(0.3, 1.5)) {
    r <- lat(dpr_move(f2, "cop:z_rho", z0, 0.5))("onesided")[1L, ]
    expect_identical(r$ci.method, "transformed")
    expect_identical(r$conf.low <= w && r$conf.high >= w, abs(z0) <= q * 0.5)
  }
  f2w <- dpr_move(f2, "cop:z_rho", -1.5, 1.5)
  L2w <- expect_nested_intervals(lat(f2w), "share fixed, rho low")
  expect_identical(L2w$p[1L, ], L2w$t[1L, ])
  expect_gt(L2w$t$conf.low[1L], 2 * w - 1)
  expect_lt(L2w$t$estimate[1L] - q * L2w$t$std.error[1L], 2 * w - 1)
  expect_identical(L2w$u$ci.method[1L], "transformed U delta, truncated")
  expect_equal(L2w$u$conf.low[1L], 2 * w - 1, tolerance = 1e-14)
  expect_identical(L2w$u$conf.high[1L], L2w$t$conf.high[1L])
})

# r2 of the latent table treated as r1. r2 = w + (1 - w) rho^2 of the
# latent table. When the copula parameter is fixed by the user and log_sd_b
# or log_sigma alone is free, r2 = rho^2 + (1 - rho^2) w is an increasing
# affine function of the share: space [rho^2, 1], null value rho^2 (the lower
# bound, reached only in the limit), side -1, and its interval is the image
# of that of the share under each of the four options. A delta interval
# could end below rho^2 (below 0 with rho = 0) and above 1.
# With the copula parameter free r2 is a delta row (it is even in rho).
# In the first case the standard errors of r1 and r2 are that of the share
# times 1 - rho and 1 - rho^2: a numerical derivative of r1 itself
# loses its digits where the share is at the rounding level of rho. Two small
# Gaussian-margin fits; the block runs on CRAN, with smaller grids there.
test_that("r2 of the latent table of Model C as r1; standard errors from the share", {
  skip_on_cran()   # 3.1 s in CRAN mode
  share <- function(lsb, ls) exp(2 * lsb) / (exp(2 * lsb) + exp(2 * ls))
  ivs <- c("transformed", "closed", "onesided", "union")
  full <- identical(Sys.getenv("NOT_CRAN"), "true")
  refix <- function(ff, r0) {
    ff$par[["cop:z_rho"]] <- atanh(r0)
    ff$coefficients <- ff$par
    ff
  }
  d <- panel_dyncop_sim(N = 80, T = 4, margin = "gaussian", seed = 5)
  f0 <- dpr_fitc(d, margin = "gaussian", fixed = c(log_sigma = 0, "cop:z_rho" = 0),
                 control = list(quad_check = FALSE))
  expect_identical(unname(f0$free[c("log_sd_b", "log_sigma", "cop:z_rho")]), c(TRUE, FALSE, FALSE))

  # (1) the four rules for r1 (i = 1) and r2 (i = 2), written here in closed
  # form: the map a + (1 - a) w with a = rho^i, the analytic standard error of
  # the share 2 w (1 - w) se(log_sd_b), and the rule text. log_sd_b and its
  # standard error are set; the fixed copula parameter is replaced
  rule <- function(est, se, tl, th, lo, z) {
    dl <- est - z * se
    dh <- est + z * se
    list(transformed = list(c(tl, th), "transformed"), closed = list(c(tl, th), "transformed"),
         onesided = list(c(max(lo, min(tl, dl)), th), if (dl < lo) dpr_ont else dpr_on),
         union = list(c(max(lo, min(tl, dl)), min(1, max(th, dh))),
                      paste0(dpr_un, if (dl < lo || dh > 1) ", truncated" else "")))
  }
  below <- 0L
  g1 <- if (full) list(r0 = c(0, 0.5, -0.4, 0.9), lv = c(0.95, 0.6),
                       ls = list(c(-3, 2), c(-2, 1), c(-1, 0.35), c(1, 0.5), c(2.5, 1.5))) else
    list(r0 = c(0, 0.5, -0.4), lv = 0.95, ls = list(c(-3, 2), c(-1, 0.35), c(2.5, 1.5)))
  for (r0 in g1$r0) for (ls in g1$ls) for (lv in g1$lv) {
    z <- stats::qnorm(1 - (1 - lv) / 2)
    rho <- tanh(atanh(r0))
    g <- refix(dpr_move(f0, "log_sd_b", ls[1L], ls[2L]), r0)
    w <- share(ls[1L], 0)
    sw <- 2 * w * (1 - w) * ls[2L]
    tw <- share(ls[1L] + c(-1, 1) * z * ls[2L], 0)
    for (iv in ivs) {
      tb <- dependence(g, interval = iv, level = lv)$latent
      for (i in 1:2) {
        a <- rho^i
        want <- rule(a + (1 - a) * w, (1 - a) * sw, a + (1 - a) * tw[1L], a + (1 - a) * tw[2L], a,
                     z)[[iv]]
        lab <- paste("rho", r0, "log_sd_b", ls[1L], "se", ls[2L], "level", lv, iv, c("r1", "r2")[i])
        expect_equal(tb$estimate[i], a + (1 - a) * w, tolerance = 1e-12, label = lab)
        expect_equal(tb$std.error[i], (1 - a) * sw, tolerance = 1e-7, label = lab)
        expect_equal(c(tb$conf.low[i], tb$conf.high[i]), want[[1L]], tolerance = 1e-7, label = lab)
        expect_identical(tb$ci.method[i], want[[2L]], label = lab)
        expect_true(tb$conf.low[i] >= a && tb$conf.high[i] <= 1, label = lab)
        expect_true(tb$estimate[i] >= tb$conf.low[i] && tb$estimate[i] <= tb$conf.high[i],
                    label = lab)
        # the same label as the share, and its standard error times the slope
        expect_identical(tb$ci.method[i], tb$ci.method[3L], label = lab)
        expect_equal(tb$std.error[i], (1 - a) * tb$std.error[3L], tolerance = 1e-13, label = lab)
      }
      # the plain delta interval of r2 ends below rho^2 here
      if (iv == "onesided" && tb$estimate[2L] - z * tb$std.error[2L] < rho^2) below <- below + 1L
    }
  }
  expect_gte(below, if (full) 20L else 6L)

  # (2) the copula parameter fixed at 0.5, log_sd_b = -2 with standard
  # error 1. The delta interval of r2 is [0.2116, 0.3154], below
  # rho^2 = 0.25; the row ends at 0.25
  g <- refix(dpr_move(f0, "log_sd_b", -2, 1), 0.5)
  L <- expect_nested_intervals(function(iv) dependence(g, interval = iv)$latent, "rho 0.5")
  r2 <- L$p[2L, ]
  expect_equal(r2$estimate - dpr_q * r2$std.error, 0.2116, tolerance = 1e-3)
  expect_equal(r2$conf.low, 0.25, tolerance = 1e-15)
  expect_identical(r2$ci.method, dpr_ont)
  expect_identical(r2$conf.high, L$t$conf.high[2L])
  expect_gt(L$t$conf.low[2L], 0.25)
  expect_identical(L$t$ci.method[1:3], rep("transformed", 3L))
  expect_identical(L$b, L$t)
  expect_equal(L$u$conf.low[2L], 0.25, tolerance = 1e-15)
  # the interval of r2 contains rho^2 exactly when its delta end point reaches
  # it, at every level (share 0.12, Wald ratio 1.6)
  g <- refix(dpr_move(f0, "log_sd_b", -1, 0.35), 0.3)
  a <- tanh(atanh(0.3))^2
  hit <- vapply(c(0.5, 0.8, 0.95, 0.99), function(lv) {
    z <- stats::qnorm(1 - (1 - lv) / 2)
    r <- dependence(g, level = lv)$latent[2L, ]
    notrej <- r$estimate - z * r$std.error <= a
    expect_identical(r$conf.low <= a, notrej, label = paste("level", lv))
    expect_identical(r$ci.method, if (notrej) dpr_ont else dpr_on, label = paste("level", lv))
    notrej
  }, NA)
  expect_identical(hit, c(FALSE, FALSE, TRUE, TRUE))

  # (3) with the copula parameter free r2 is a delta row, the same under the
  # four options, whatever else is fixed or free (it is even in rho). The fits
  # with one more parameter marked free stand for fits that estimate it
  free_too <- function(ff, nm, se) {
    ff <- dpr_move(ff, nm, ff$par[[nm]], se)
    ff$free[[nm]] <- TRUE
    ff
  }
  f03 <- refix(f0, 0.3)
  for (g in list(free_too(f03, "cop:z_rho", 0.2),                            # sd_b and rho
                 free_too(free_too(f03, "cop:z_rho", 0.2), "log_sigma", 0.1))) { # all three
    T4 <- lapply(stats::setNames(ivs, ivs), function(iv) dependence(g, interval = iv)$latent)
    for (iv in ivs) {
      expect_identical(T4[[iv]]$ci.method[1:2], c("delta", "delta"), label = iv)
      expect_identical(T4[[iv]][1:2, ], T4$transformed[1:2, ], label = iv)
    }
    r <- T4$onesided[2L, ]
    expect_equal(c(r$conf.low, r$conf.high), r$estimate + c(-1, 1) * dpr_q * r$std.error,
                 tolerance = 1e-14)
  }
  # the copula parameter fixed, log_sd_b and log_sigma both free: two
  # parameters move the three rows, which are delta rows; r1 and r2 keep
  # their own numerical derivative there
  g <- free_too(f03, "log_sigma", 0.1)
  tb <- dependence(g)$latent
  expect_identical(tb$ci.method, rep("delta", 3L))
  expect_equal(tb$std.error[1:2], (1 - 0.3^(1:2)) * tb$std.error[3L], tolerance = 1e-6)

  # (4) a share at the rounding level of rho. log_sd_b = -12 (share 3.8e-11)
  # with the copula parameter fixed at 0.9: a numerical derivative of r1 is
  # 39% off there, and its label would differ from that of the share. The
  # standard errors are exact multiples of that of the share, which agrees
  # with its analytic value, and the labels are those of the share
  g4 <- if (full) expand.grid(r0 = c(0.9, 0.999), l = c(-12, -10), s = c(0.3, 1, 3)) else
    data.frame(r0 = c(0.9, 0.9, 0.999), l = c(-12, -12, -10), s = c(1, 3, 1))
  for (k in seq_len(nrow(g4))) {
    r0 <- g4$r0[k]
    l <- g4$l[k]
    s <- g4$s[k]
    g <- refix(dpr_move(f0, "log_sd_b", l, s), r0)
    rho <- tanh(atanh(r0))
    w <- share(l, 0)
    for (iv in ivs) {
      tb <- dependence(g, interval = iv)$latent
      lab <- paste("rho", r0, "log_sd_b", l, "se", s, iv)
      expect_equal(tb$std.error[3L], 2 * w * (1 - w) * s, tolerance = 1e-6, label = lab)
      expect_equal(tb$std.error[1:2], (1 - rho^(1:2)) * tb$std.error[3L], tolerance = 1e-13,
                   label = lab)
      expect_false(anyNA(tb$ci.method), label = lab)
      expect_identical(tb$ci.method[1:2], rep(tb$ci.method[3L], 2L), label = lab)
      # (the mapped end point of T can lie one unit of the last place below
      # rho; under the default and the union the end is cut at the bound)
      expect_true(all(tb$conf.low[1:2] >= rho^(1:2) - (if (iv %in% ivs[1:2]) 1e-15 else 0) &
                        tb$conf.high[1:2] <= 1), label = lab)
    }
  }
  # the case that a regular fit can reach: log_sd_b fixed by the user at a
  # tiny value and log_sigma estimated (the boundary rule is not applied to a
  # user-fixed sd_b)
  f1 <- dpr_fitc(d, margin = "gaussian",
                 fixed = c(log_sd_b = log(0.8), "cop:z_rho" = atanh(0.2)),
                 control = list(quad_check = FALSE))
  g <- refix(f1, 0.9)
  g$par[["log_sd_b"]] <- -10
  g$coefficients <- g$par
  w <- share(-10, g$par[["log_sigma"]])
  expect_lt(w, 1e-8)
  tb <- dependence(g)$latent
  expect_equal(tb$std.error[3L],
               2 * w * (1 - w) * sqrt(g$vcov["log_sigma", "log_sigma"]), tolerance = 1e-6)
  expect_equal(tb$std.error[1:2], (1 - tanh(atanh(0.9))^(1:2)) * tb$std.error[3L],
               tolerance = 1e-13)
  expect_identical(tb$ci.method[1:2], rep(tb$ci.method[3L], 2L))
})

test_that("one-sided union, Model B: three outcomes, a vine with a rotated Clayton, a Gumbel and a Clayton pair", {
  skip_on_cran()
  q <- dpr_q
  # a Poisson third outcome: no rho_eps row for its pairs, so that the slow
  # Hoeffding grid of the non-pivot pair is not evaluated. Pivot y2; tree 1:
  # (y1, y2) Clayton rotated by 90 degrees, (y2, y3) Gumbel; tree 2:
  # (y1, y3 | y2) Clayton
  mg <- c("gaussian", "gaussian", "poisson")
  cop <- list(tree1a = "clayton", tree1b = "gumbel", tree2 = "clayton")
  rot <- c(tree1a = 90, tree1b = 0, tree2 = 0)
  d <- panel_mcopula_sim(120, 3, truth = panel_mcopula_truth(mg, cop, rot), seed = 11)
  f <- suppressWarnings(fit_sim(d, mg, copula = cop, rotation = rot, pivot = 2,
                                n_starts = c(margin = 1, dep = 1),
                                control = list(quad_check = FALSE)))
  expect_true(f$regular)
  expect_true(all(c("cop12:log_theta", "cop23:log_theta_m1", "cop13.2:log_theta") %in%
                    names(coef(f))))
  dep <- function(ff) function(iv) dependence(ff, covariance = FALSE, interval = iv)
  dp <- dep(f)("onesided")
  dt <- dep(f)("transformed")
  expect_identical(dp[1:4], dt[1:4])
  # the rows of the three pair copulas: side and space of each
  ext <- list(list("tau", "y1-y2", 1), list("rho_eps", "y1-y2", 1),
              list("tau", "y2-y3", -1), list("lambda_U", "y2-y3", -1),
              list("tau", "y1-y3 | y2", -1), list("lambda_L", "y1-y3 | y2", -1))
  isx <- rep(FALSE, nrow(dp))
  for (e in ext) {
    lab <- paste(e[[1L]], e[[2L]])
    p <- dpr_expect_onesided(dpr_row(dp, e[[1L]], e[[2L]]), dpr_row(dt, e[[1L]], e[[2L]]), e[[3L]],
                             lab)
    # the fit rejects independence in every pair: no interval reaches 0
    expect_identical(p$ci.method, dpr_on, label = lab)
    expect_false(p$conf.low <= 0 && p$conf.high >= 0, label = lab)
    isx <- isx | (dp$measure == e[[1L]] & dp$pair == e[[2L]])
  }
  expect_identical(sum(isx), 6L)
  # tails without tail dependence: both corners of the rotated Clayton pair,
  # the lower tail of the Gumbel pair, the upper tail of the Clayton pair
  for (e in list(list("lambda_L", "y1-y2"), list("lambda_U", "y1-y2"), list("lambda_L", "y2-y3"),
                 list("lambda_U", "y1-y3 | y2")))
    expect_identical(dpr_row(dp, e[[1L]], e[[2L]])$ci.method, "constant",
                     label = paste(e[[1L]], e[[2L]]))
  # sd_b is extended towards 0; every other row is that of the transformed
  # option: re_corr (two transformed, one delta), the unconditional tau of the
  # non-pivot pair (delta), rho_W and rho_A
  sb <- dp$measure == "sd_b"
  expect_identical(sum(sb), 3L)
  expect_true(all(startsWith(dp$ci.method[sb], dpr_on)))
  expect_identical(dp$conf.high[sb], dt$conf.high[sb])
  expect_identical(dp[!isx & !sb, ], dt[!isx & !sb, ], ignore_attr = TRUE)
  expect_identical(dp$ci.method[dp$measure == "re_corr"], c("transformed", "transformed", "delta"))
  expect_identical(dp$ci.method[dp$measure == "tau_unconditional"], "delta")

  # the rotated Clayton pair of tree 1 and the Clayton copula of tree 2 moved
  # towards independence (theta = exp(-3), link-scale standard error 2)
  fw <- dpr_move(dpr_move(f, "cop12:log_theta"), "cop13.2:log_theta")
  Dw <- expect_nested_intervals(dep(fw), "vine near independence")
  thw <- exp(-3 + q * 2)
  # (y1, y2), rotated: tau and rho_eps are in [-1, 0]; the delta end point is
  # above 0, the interval ends at 0 from below; the lower end is the
  # transformed one
  for (m in c("tau", "rho_eps")) {
    lab <- paste(m, "y1-y2, near independence")
    p <- dpr_expect_onesided(dpr_row(Dw$p, m, "y1-y2"), dpr_row(Dw$t, m, "y1-y2"), 1, lab)
    b <- dpr_row(Dw$b, m, "y1-y2")
    expect_identical(p$conf.high, 0, label = lab)
    expect_lt(dpr_row(Dw$t, m, "y1-y2")$conf.high, 0, label = lab)
    expect_identical(b$ci.method, dpr_cl, label = lab)
    expect_identical(c(p$conf.low, p$conf.high), c(b$conf.low, b$conf.high), label = lab)
    expect_identical(dpr_row(Dw$u, m, "y1-y2")$conf.high, 0, label = lab)
  }
  expect_identical(dpr_row(Dw$p, "tau", "y1-y2")$ci.method, dpr_ont)
  expect_equal(dpr_row(Dw$p, "tau", "y1-y2")$conf.low, -thw / (thw + 2), tolerance = 1e-10)
  # (y1, y3 | y2), tree 2: tau and the lower tail dependence end at 0
  for (m in c("tau", "lambda_L")) {
    lab <- paste(m, "tree 2, near independence")
    p <- dpr_expect_onesided(dpr_row(Dw$p, m, "y1-y3 | y2"), dpr_row(Dw$t, m, "y1-y3 | y2"), -1, lab)
    b <- dpr_row(Dw$b, m, "y1-y3 | y2")
    expect_identical(p$conf.low, 0, label = lab)
    expect_identical(b$ci.method, dpr_cl, label = lab)
    expect_identical(c(p$conf.low, p$conf.high), c(b$conf.low, b$conf.high), label = lab)
  }
  expect_identical(dpr_row(Dw$p, "tau", "y1-y3 | y2")$ci.method, dpr_ont)
  expect_equal(dpr_row(Dw$p, "tau", "y1-y3 | y2")$conf.high, thw / (thw + 2), tolerance = 1e-10)
  expect_equal(dpr_row(Dw$p, "lambda_L", "y1-y3 | y2")$conf.high, 2^(-1 / thw), tolerance = 1e-10)
  # the Gumbel pair (y2, y3) and sd_b do not depend on the two moved
  # parameters: their rows are those of the fit (the tables need not have the
  # same rows: rho_A / rho_W is reported when rho_A and rho_W have one sign)
  keep <- function(x)
    x[(x$pair == "y2-y3" & x$measure %in% c("tau", "lambda_L", "lambda_U")) | x$measure == "sd_b", ]
  expect_identical(nrow(keep(dp)), 6L)
  expect_identical(keep(Dw$p), keep(dp), ignore_attr = TRUE)
  # every estimate is inside its interval
  ok <- is.finite(Dw$p$conf.low)
  expect_true(all((Dw$p$estimate >= Dw$p$conf.low - 1e-12 &
                     Dw$p$estimate <= Dw$p$conf.high + 1e-12)[ok]))
})

test_that("one-sided union, Model D: a Gumbel link and links rotated by 90 and 270 degrees", {
  skip_on_cran()
  q <- dpr_q
  dpos <- panel_cfcop_sim(N = 200, T = 3, margins = "gaussian", link = "gumbel", rho_x = 0.4,
                          e_dist = "chi2_3", seed = 902)
  dneg <- panel_cfcop_sim(N = 200, T = 3, margins = "gaussian", link = "gaussian", rho_x = -0.4,
                          e_dist = "chi2_3", seed = 903)
  for (cs in list(list("gumbel", 0), list("gumbel", 90), list("clayton", 270))) {
    neg <- cs[[2L]] != 0
    f <- cf_fit(if (neg) dneg else dpos, "gaussian", instruments = "q", link = cs[[1L]],
                vcov = "analytic", n_starts = c(margin = 1),
                control = list(diag_R = 0L, link_rotation = cs[[2L]]))
    expect_true(f$regular, label = paste(cs[[1L]], cs[[2L]]))
    # the link parameter of the internal Model B object, moved towards
    # exogeneity for the stand-in
    nm <- grep("^cop.*log_theta", names(f$internal$par), value = TRUE)
    expect_length(nm, 1L)
    fw <- f
    fw$internal <- dpr_move(f$internal, nm)
    for (ff in list(f, fw)) {
      weak <- ff$internal$par[[nm]] == -3
      lab <- paste("Model D,", cs[[1L]], "link,", cs[[2L]], if (weak) "near exogeneity" else "")
      D <- expect_nested_intervals(function(iv) dependence(ff, interval = iv), lab)
      expect_identical(D$p, dependence(ff), label = lab)
      link <- "endogeneity link"
      tau <- dpr_row(D$p, "tau", link)
      expect_identical(sign(tau$estimate), if (neg) -1 else 1, label = lab)
      # tau and rho_eps of the link: extended towards exogeneity, which is the
      # upper bound 0 after a rotation by 90 or 270 degrees
      for (m in c("tau", "rho_eps")) {
        p <- dpr_expect_onesided(dpr_row(D$p, m, link), dpr_row(D$t, m, link),
                                 if (neg) 1 else -1, paste(lab, m))
        # exogeneity is inside exactly when the Wald test of tau = 0 does not
        # reject, as under "closed"
        notrej <- abs(tau$estimate) <= q * tau$std.error
        expect_identical(notrej, weak, label = paste(lab, m))
        expect_identical(p$conf.low <= 0 && p$conf.high >= 0, notrej, label = paste(lab, m))
        b <- dpr_row(D$b, m, link)
        expect_identical(b$ci.method, if (weak) dpr_cl else "transformed", label = paste(lab, m))
        if (weak) expect_identical(c(p$conf.low, p$conf.high), c(b$conf.low, b$conf.high),
                                   label = paste(lab, m))
      }
      expect_identical(tau$ci.method, if (weak) dpr_ont else dpr_on, label = lab)
      # tail dependence: a rotated link has none in the two reported corners;
      # a Gumbel link has it in the upper tail, with the null value 0 at the
      # lower bound
      lam <- D$p[D$p$measure %in% c("lambda_L", "lambda_U"), ]
      if (neg) {
        expect_identical(lam$ci.method, c("constant", "constant"), label = lab)
      } else {
        expect_identical(dpr_row(D$p, "lambda_L", link)$ci.method, "constant", label = lab)
        lu <- dpr_expect_onesided(dpr_row(D$p, "lambda_U", link), dpr_row(D$t, "lambda_U", link),
                                  -1, paste(lab, "lambda_U"))
        expect_identical(lu$conf.low == 0, weak, label = lab)
      }
      # sd_b is extended towards 0
      sb <- D$p[D$p$measure == "sd_b", ]
      expect_true(startsWith(sb$ci.method, dpr_on), label = lab)
      expect_identical(sb$conf.high, D$t$conf.high[D$t$measure == "sd_b"], label = lab)
    }
  }
})

test_that("one-sided union, Model D: a Clayton and a Gumbel period copula given the control", {
  skip_on_cran()
  q <- dpr_q
  # two outcomes, the second a count: no rho_eps row for the pair of outcomes
  # (the Hoeffding grid of the structural period copula takes minutes)
  mg <- c("gaussian", "poisson")
  gc <- "given the control"
  for (cs in list(list("clayton", 17, "lambda_L", "lambda_U"),
                  list("gumbel", 18, "lambda_U", "lambda_L"))) {
    fam <- cs[[1L]]
    d <- panel_cfcop_sim(N = 120, T = 3, margins = mg, rho_x = c(0.4, 0.3), copula = fam,
                         e_dist = "chi2_3", seed = cs[[2L]])
    f <- cf_fit(d, mg, instruments = "q", copula = fam, vcov = "analytic",
                n_starts = c(margin = 1, dep = 1), control = list(diag_R = 0L))
    expect_true(f$regular, label = fam)
    pn <- if (fam == "clayton") "cop12:log_theta" else "cop12:log_theta_m1"
    # the maps of the period copula given the control, written here
    maps <- function(l) {
      th <- if (fam == "clayton") exp(l) else 1 + exp(l)
      if (fam == "clayton") c(th / (th + 2), 2^(-1 / th)) else c(1 - 1 / th, 2 - 2^(1 / th))
    }
    zz <- coef(f)[[pn]]
    ss <- sqrt(diag(vcov(f))[[pn]])
    dp <- dependence(f)
    rows <- list(dpr_row(dp, "tau", gc), dpr_row(dp, cs[[3L]], gc))
    expect_setequal(dp$measure[grepl(gc, dp$pair, fixed = TRUE)], c("tau", "lambda_L", "lambda_U"))
    for (k in 1:2) {
      p <- rows[[k]]
      lab <- paste("Model D,", fam, "period copula,", p$measure)
      # the fit rejects independence: extended towards 0 by the delta end
      # point, the upper end is the transformed one
      expect_equal(p$estimate, maps(zz)[k], tolerance = 1e-8, label = lab)
      expect_equal(p$conf.high, maps(zz + q * ss)[k], tolerance = 1e-8, label = lab)
      expect_equal(p$conf.low, max(0, min(maps(zz - q * ss)[k], p$estimate - q * p$std.error)),
                   tolerance = 1e-8, label = lab)
      expect_identical(p$ci.method, if (p$estimate - q * p$std.error < 0) dpr_ont else dpr_on,
                       label = lab)
      expect_lt(p$conf.high, 1, label = lab)
    }
    expect_gt(rows[[1L]]$conf.low, 0)
    expect_identical(dpr_row(dp, cs[[4L]], gc)$ci.method, "constant", label = fam)
    # the Gaussian links keep the transformed interval; the structural period
    # copula moves with three parameters (delta); sd_b is extended, re_corr is
    # not
    el <- dp[grepl("endogeneity link", dp$pair, fixed = TRUE) & dp$measure %in% c("tau", "rho_eps"), ]
    expect_identical(el$ci.method, rep("transformed", nrow(el)), label = fam)
    expect_gte(nrow(el), 3L)
    expect_identical(dp$ci.method[grepl("structural period copula", dp$pair, fixed = TRUE)],
                     "delta", label = fam)
    expect_true(all(startsWith(dp$ci.method[dp$measure == "sd_b"], dpr_on)), label = fam)
    expect_identical(dp$ci.method[dp$measure == "re_corr"], "transformed", label = fam)

    # the period copula moved towards independence (the parameter of the
    # internal Model B object; link -3, standard error 2)
    nm <- grep("^cop.*log_theta", names(f$internal$par), value = TRUE)
    expect_length(nm, 1L)
    fw <- f
    fw$internal <- dpr_move(f$internal, nm)
    if (fam == "clayton") {
      # the four intervals (each call integrates the structural period copula,
      # about 15 s): once
      Dw <- expect_nested_intervals(function(iv) dependence(fw, interval = iv),
                                    "Model D, period copula near independence")
      pw <- Dw$p
      for (m in c("tau", cs[[3L]])) {
        dpr_expect_onesided(dpr_row(pw, m, gc), dpr_row(Dw$t, m, gc), -1, paste("Model D,", m))
        b <- dpr_row(Dw$b, m, gc)
        expect_identical(b$ci.method, dpr_cl, label = m)
        expect_identical(c(b$conf.low, b$conf.high),
                         c(dpr_row(pw, m, gc)$conf.low, dpr_row(pw, m, gc)$conf.high), label = m)
        expect_gt(dpr_row(Dw$t, m, gc)$conf.low, 0, label = m)
      }
    } else {
      pw <- dependence(fw)
    }
    tw <- dpr_row(pw, "tau", gc)
    lw <- dpr_row(pw, cs[[3L]], gc)
    expect_lt(tw$estimate, q * tw$std.error, label = fam)
    expect_identical(tw$ci.method, dpr_ont, label = fam)
    expect_identical(c(tw$conf.low, lw$conf.low), c(0, 0), label = fam)
    expect_true(startsWith(lw$ci.method, dpr_on), label = fam)
    expect_equal(c(tw$conf.high, lw$conf.high), maps(-3 + q * 2), tolerance = 1e-8, label = fam)
    # the rows of the links do not depend on that parameter
    il <- function(x)
      x[grepl("endogeneity link", x$pair, fixed = TRUE) | x$measure %in% c("sd_b", "re_corr"), ]
    expect_gte(nrow(il(dp)), 9L)
    expect_identical(il(pw), il(dp), ignore_attr = TRUE, label = fam)
  }
})
