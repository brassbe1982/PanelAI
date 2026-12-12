# The "one-sided union", the default of dependence(), `interval = "onesided"`.
# A row with a "transformed" interval (a monotone function of one free
# link-scale parameter) whose null value is a bound of its parameter space
# that the link scale reaches only in the limit reports the transformed
# interval T, extended towards that value by the delta end point D on that
# side only:
#   null value = lower bound L:  [max(L, min(T_lo, D_lo)), T_hi]
#   null value = upper bound U:  [T_lo, min(U, max(T_hi, D_hi))]
# ci.method "transformed U delta, one-sided", with ", truncated" when the
# delta end point lay beyond the bound. These are the measures of a Clayton or
# Gumbel copula (independence at link -> -Inf; the upper-bound case is tau and
# rho_eps at rotation 90 or 270) and sd_b. Every other transformed row (the
# measures of a Gaussian, Frank or t copula, re_corr) reports T, "transformed".
# The closure of the union interval for the tail dependence and rho_eps is
# kept. By construction "closed" is inside "onesided" and "onesided" inside
# "union" in every row. The other values of `interval`: test-modelB-dependence-union.R
# ("union") and test-modelB-dependence-closed.R ("closed"). The Model C and Model D parts
# are in test-modelC-estimator-checks.R and test-modelD-fit.R; further cases of the
# one-sided union are in test-dependence-onesided-models.R.

ci_os_q <- stats::qnorm(0.975)
ci_os_row <- function(dep, measure) {
  r <- dep[dep$measure == measure, ]
  stopifnot(nrow(r) == 1L)
  r
}
ci_os_o <- "transformed U delta, one-sided"
ci_os_ot <- "transformed U delta, one-sided, truncated"
ci_os_oc <- "transformed U delta, one-sided, closed at independence"
# a fit with its copula parameter moved towards independence (link -3,
# link-scale standard error 2), as in test-modelB-dependence-closed.R
ci_os_weak <- function(fit, nm) {
  fit$par[[nm]] <- -3
  fit$coefficients <- fit$par
  fit$vcov[nm, ] <- 0
  fit$vcov[, nm] <- 0
  fit$vcov[nm, nm] <- 4
  fit
}

test_that("the rule of the one-sided union", {
  q <- ci_os_q
  one <- .mcop_ci_onesided
  # ---- null value at the lower bound (side -1) ----
  # the delta interval inside the transformed one: the transformed interval
  expect_identical(one(c(0.1, 0.5), 0.2, 0.05, q, c(0, 1), -1L),
                   list(ci = c(0.1, 0.5), method = ci_os_o))
  # the delta interval reaches lower: its lower end; the upper end stays the
  # transformed one although the delta upper end (0.59) is above it
  r <- one(c(0.1, 0.5), 0.2, 0.2, q, c(0, 1), -1L)
  expect_identical(r$method, ci_os_ot)
  r <- one(c(0.1, 0.5), 0.3, 0.12, q, c(0, 1), -1L)
  expect_identical(r$method, ci_os_o)
  expect_equal(r$ci, c(0.3 - q * 0.12, 0.5), tolerance = 1e-14)
  expect_gt(0.3 + q * 0.12, 0.5)
  expect_identical(r$ci[2L], 0.5)
  # a delta end point beyond the null value is cut there, and the method says
  # so
  expect_identical(one(c(0.005, 0.2), 0.03, 0.03, q, c(0, 1), -1L),
                   list(ci = c(0, 0.2), method = ci_os_ot))
  # the far bound is not reached: the delta upper end is 1.096, the union of
  # "union" ends at 1, the one-sided union at the transformed end
  expect_identical(one(c(0.5, 0.95), 0.9, 0.1, q, c(0, 1), -1L),
                   list(ci = c(0.5, 0.95), method = ci_os_o))
  expect_identical(.mcop_ci_unite(c(0.5, 0.95), 0.9, 0.1, q, c(0, 1))$ci, c(0.5, 1))
  # the lower end is at the bound 0 exactly when the Wald test does not reject
  for (se in c(0.01, 0.0153, 0.0154, 0.05)) {
    r <- one(c(0.004, 0.2), 0.03, se, q, c(0, 1), -1L)
    expect_identical(r$ci[1L] == 0, 0.03 <= q * se)
    expect_identical(r$method == ci_os_ot, 0.03 < q * se)
    expect_identical(r$ci[2L], 0.2)
  }
  # a lower bound other than 0 (the Gumbel parameter of Model C: 1), and a
  # space without an upper bound
  expect_identical(one(c(1.002, 1.8), 1.1, 0.1, q, c(1, Inf), -1L),
                   list(ci = c(1, 1.8), method = ci_os_ot))
  expect_identical(one(c(0.3, 2.5), 0.9, 2, q, c(0, Inf), -1L),
                   list(ci = c(0, 2.5), method = ci_os_ot))
  # ---- null value at the upper bound (side 1): a copula rotated by 90 or 270
  # degrees, space [-1, 0]. The mirror image of the above ----
  expect_identical(one(c(-0.5, -0.1), -0.2, 0.05, q, c(-1, 0), 1L),
                   list(ci = c(-0.5, -0.1), method = ci_os_o))
  r <- one(c(-0.5, -0.1), -0.3, 0.12, q, c(-1, 0), 1L)
  expect_identical(r$method, ci_os_o)
  expect_equal(r$ci, c(-0.5, -0.3 + q * 0.12), tolerance = 1e-14)
  expect_lt(-0.3 - q * 0.12, -0.5)
  expect_identical(one(c(-0.2, -0.005), -0.03, 0.03, q, c(-1, 0), 1L),
                   list(ci = c(-0.2, 0), method = ci_os_ot))
  expect_identical(one(c(-0.95, -0.5), -0.9, 0.1, q, c(-1, 0), 1L),
                   list(ci = c(-0.95, -0.5), method = ci_os_o))
  expect_identical(.mcop_ci_unite(c(-0.95, -0.5), -0.9, 0.1, q, c(-1, 0))$ci, c(-1, -0.5))
  for (se in c(0.01, 0.0153, 0.0154, 0.05)) {
    r <- one(c(-0.2, -0.004), -0.03, se, q, c(-1, 0), 1L)
    expect_identical(r$ci[2L] == 0, 0.03 <= q * se)
    expect_identical(r$ci[1L], -0.2)
  }
  # the two sides are mirror images
  a <- one(c(0.02, 0.4), 0.1, 0.07, q, c(0, 1), -1L)
  b <- one(c(-0.4, -0.02), -0.1, 0.07, q, c(-1, 0), 1L)
  expect_equal(b$ci, -rev(a$ci), tolerance = 1e-15)
  expect_identical(b$method, a$method)
  # standard error 0 (a measure that underflows at the estimate): the
  # transformed interval
  expect_identical(one(c(0, 0.3), 0, 0, q, c(0, 1), -1L), list(ci = c(0, 0.3), method = ci_os_o))
  # it contains the transformed interval and lies inside the union of
  # "union", whatever the estimate and its standard error
  set.seed(1)
  ok <- vapply(1:200, function(i) {
    e <- sort(stats::runif(2))
    est <- stats::runif(1, e[1L], e[2L])
    se <- stats::rexp(1, 4)
    u <- .mcop_ci_unite(e, est, se, q, c(0, 1))$ci
    all(vapply(c(-1L, 1L), function(s) {
      p <- one(e, est, se, q, c(0, 1), s)$ci
      far <- if (s < 0) 2L else 1L
      p[1L] <= e[1L] && p[2L] >= e[2L] && p[1L] >= u[1L] && p[2L] <= u[2L] &&
        identical(p[far], e[far])
    }, NA))
  }, NA)
  expect_true(all(ok))

  # ---- which rows: the side of the null value by family and rotation ----
  for (fam in c("clayton", "gumbel")) {
    for (rot in c(0, 180)) {
      expect_identical(.mcop_null_side(fam, rot, "tau"), -1L, label = paste(fam, rot))
      expect_identical(.mcop_tau_space(fam, rot), c(0, 1), label = paste(fam, rot))
    }
    for (rot in c(90, 270)) {
      expect_identical(.mcop_null_side(fam, rot, "tau"), 1L, label = paste(fam, rot))
      expect_identical(.mcop_tau_space(fam, rot), c(-1, 0), label = paste(fam, rot))
    }
    # the tail dependence and the copula parameter of Model C have their
    # independence value at the lower bound at every rotation
    for (rot in c(0, 90, 180, 270)) for (w in c("tail", "theta"))
      expect_identical(.mcop_null_side(fam, rot, w), -1L, label = paste(fam, rot, w))
    expect_identical(.mcop_null_side(fam, 0), -1L)
  }
  # Gaussian, Frank and t: no independence at a bound of the link scale; the
  # independence copula has no parameter
  for (fam in c("gaussian", "frank", "t", "independence")) for (rot in c(0, 90, 180, 270))
    for (w in c("tau", "tail", "theta")) {
      expect_identical(.mcop_null_side(fam, rot, w), 0L, label = paste(fam, rot, w))
      expect_identical(.mcop_tau_space(fam, rot), c(-1, 1), label = paste(fam, rot))
    }
  # the null value is the independence value of the family: the map of the
  # package goes to it as the link goes to minus infinity, on the side given
  for (cs in list(list("clayton", function(l) exp(l)), list("gumbel", function(l) 1 + exp(l))))
    for (rot in c(0, 90, 180, 270)) {
      cp <- function(l) list(family = cs[[1L]], rotation = rot, par = cs[[2L]](l))
      tl <- vapply(c(-30, -2, 1), function(l) .mcop_tau(cp(l)), 0)
      sp <- .mcop_tau_space(cs[[1L]], rot)
      sd <- .mcop_null_side(cs[[1L]], rot, "tau")
      expect_lt(abs(tl[1L]), 1e-9)
      expect_identical(sp[if (sd < 0) 1L else 2L], 0)
      expect_true(all(tl >= sp[1L] & tl <= sp[2L]))
      # tau moves away from 0 as the link grows: down at 90 and 270 degrees
      expect_true(all(diff(tl) * (if (rot %in% c(90, 270)) -1 else 1) > 0))
      td <- vapply(c(-30, 1), function(l) max(unlist(.mcop_taildep(cp(l)))), 0)
      expect_lt(td[1L], 1e-9)
      expect_identical(td[2L] > 0, !rot %in% c(90, 270))
    }

  # ---- .mcop_dep_ci(side = ) ----
  free <- c(TRUE, TRUE, TRUE)
  f2 <- function(p) exp(p[[1L]]) / (exp(p[[1L]]) + 2)       # tau of a Clayton copula
  p2 <- c(-3, 0, 0)
  g2 <- c(2 * exp(-3) / (exp(-3) + 2)^2, 0, 0)
  V2 <- diag(c(4, 1, 1))
  thw <- exp(-3 + c(-1, 1) * q * 2)
  ci <- function(...) .mcop_dep_ci(f2, p2, f2(p2), g2[1L] * 2, g2, V2, free, q, mono = TRUE,
                                   range = c(-1, 1), ...)
  expect_identical(ci()$method, "transformed")
  expect_equal(ci()$ci, thw / (thw + 2), tolerance = 1e-14)
  expect_identical(ci(space = c(0, 1), side = 0L), ci())
  r <- ci(space = c(0, 1), side = -1L)
  expect_identical(r$method, ci_os_ot)
  expect_equal(r$ci, c(0, thw[2L] / (thw[2L] + 2)), tolerance = 1e-14)
  # `union = TRUE` is the union interval, whatever `side`
  expect_identical(ci(space = c(0, 1), side = -1L, union = TRUE), ci(space = c(0, 1), union = TRUE))
  expect_identical(ci(space = c(0, 1), union = TRUE)$method, "transformed U delta, truncated")
  # the mirror image: tau of a copula rotated by 90 degrees
  f3 <- function(p) -f2(p)
  r3 <- .mcop_dep_ci(f3, p2, f3(p2), g2[1L] * 2, -g2, V2, free, q, mono = TRUE,
                     range = c(-1, 1), space = c(-1, 0), side = 1L)
  expect_identical(r3$method, ci_os_ot)
  expect_equal(r3$ci, c(-thw[2L] / (thw[2L] + 2), 0), tolerance = 1e-14)
  # rows that are not transformed are not changed by `side`
  par <- c(a = 0.3, b = -0.2, c = 1)
  V <- diag(c(0.04, 0.09, 0.01))
  f1 <- function(p) tanh(p[[1L]])
  g1 <- c(1 - tanh(0.3)^2, 0, 0)
  s1 <- g1[1L] * 0.2
  same <- function(...) for (s in c(-1L, 1L))
    expect_identical(.mcop_dep_ci(..., side = s), .mcop_dep_ci(...))
  same(f1, par, f1(par), s1, g1, V, free, q)                                    # delta
  same(function(p) 0, par, 0, 0, c(0, 0, 0), V, free, q, mono = TRUE)           # constant
  same(f1, par, f1(par), NA_real_, g1, V, free, q, mono = TRUE)                 # no SE
  f4 <- function(p) tanh(p[[1L]] + p[[2L]])
  g4 <- c(rep(1 - tanh(0.1)^2, 2L), 0)
  same(f4, par, f4(par), sqrt(drop(g4 %*% V %*% g4)), g4, V, free, q, mono = TRUE,
       range = c(-1, 1))                                                        # two parameters
  # a measure that underflows at the estimate: the mapped end points
  f12 <- function(p) 2^(-1 / exp(p[[1L]]))
  r12 <- .mcop_dep_ci(f12, c(-8, 0, 0), 0, 0, c(0, 0, 0), diag(c(16, 1, 1)), free, q,
                      mono = TRUE, range = c(0, 1), cand = 1L, side = -1L)
  expect_identical(r12$method, ci_os_o)
  expect_equal(r12$ci, c(0, 2^(-1 / exp(-8 + q * 4))), tolerance = 1e-14)

  # ---- the closure for the tail dependence and rho_eps (kept from "union") ----
  tab <- data.frame(measure = c("tau", "lambda_L", "lambda_U", "rho_eps", "sd_b"),
                    estimate = c(0.03, 0.06, 0, 0.05, 0.7),
                    std.error = c(0.03, 0.025, 0, 0.024, 0.1),
                    conf.low = c(0, 0.011, 0, 0.003, 0.5),
                    conf.high = c(0.18, 0.21, 0, 0.29, 0.9),
                    ci.method = c(ci_os_ot, ci_os_o, "constant", ci_os_o, ci_os_o),
                    stringsAsFactors = FALSE)
  r <- .mcop_ci_close_union(tab, 1L, 1:4, rep(0, 4L))
  expect_identical(r$conf.low, c(0, 0, 0, 0, 0.5))
  expect_identical(r$conf.high, tab$conf.high)
  expect_identical(r$ci.method, c(ci_os_ot, ci_os_oc, "constant", ci_os_oc, ci_os_o))
  # the interval of tau excludes 0: nothing changes
  tb3 <- tab
  tb3$conf.low[1L] <- 0.004
  tb3$ci.method[1L] <- ci_os_o
  expect_identical(.mcop_ci_close_union(tb3, 1L, 1:4, rep(0, 4L)), tb3)
  # rotated by 90 or 270 degrees: the upper end of rho_eps goes to 0
  tb4 <- data.frame(estimate = c(-0.03, -0.05), std.error = c(0.03, 0.02),
                    conf.low = c(-0.18, -0.29), conf.high = c(0, -0.008),
                    ci.method = c(ci_os_ot, ci_os_o), stringsAsFactors = FALSE)
  r4 <- .mcop_ci_close_union(tb4, 1L, 1:2, c(0, 0))
  expect_identical(r4$conf.high, c(0, 0))
  expect_identical(r4$conf.low, tb4$conf.low)
  expect_identical(r4$ci.method[2L], ci_os_oc)
})

test_that("one-sided union: `interval` is validated, and \"onesided\" is the default", {
  expect_identical(.mcop_ci_intervals, c("onesided", "union", "closed", "transformed"))
  expect_identical(eval(formals(dependence)$interval), .mcop_ci_intervals)
  # the default vector of the argument means the first value
  expect_identical(.mcop_ci_interval(.mcop_ci_intervals), "onesided")
  for (iv in .mcop_ci_intervals) expect_identical(.mcop_ci_interval(iv), iv)
  # anything else is refused: another word, an abbreviation, several values,
  # another order of the four, a value that is not one string
  for (bad in list("delta", "one-sided", "one", "Onesided", "", c("closed", "union"),
                   rev(.mcop_ci_intervals), c("union", "closed", "transformed"),
                   NA_character_, character(0), 1, TRUE, NULL, list("onesided")))
    expect_error(.mcop_ci_interval(bad), "`interval` must be one of \"onesided\", \"union\"")
  expect_identical(.mcop_ci_note_of("onesided"), .mcop_ci_note_onesided)
  expect_identical(.mcop_ci_note_of("union"), .mcop_ci_note_union)
  expect_identical(.mcop_ci_note_of("closed"), .mcop_ci_note)
  expect_identical(.mcop_ci_note_of("transformed"), .mcop_ci_note)
  # the labels and the notes are plain ASCII
  for (s in c(.mcop_ci_one, .mcop_ci_union, .mcop_ci_truncated, .mcop_ci_at_indep,
              .mcop_ci_closed, .mcop_ci_note_onesided, .mcop_ci_note_union, .mcop_ci_note))
    expect_false(grepl("[^ -~]", s))
  expect_identical(.mcop_ci_one, "transformed U delta, one-sided")
  # through dependence(), for the three models (the check comes first)
  fit <- fit_gp()$fit
  expect_error(dependence(fit, covariance = FALSE, interval = "delta"), "must be one of")
  expect_error(dependence(fit, covariance = FALSE, interval = c("closed", "union")),
               "must be one of")
  expect_error(dependence(fit, covariance = FALSE, interval = NA), "must be one of")
  expect_error(dependence(fit, covariance = FALSE, interval = "one"), "must be one of")
  expect_error(dependence(fit, covariance = FALSE, int = "onesided"), "Unused argument.*int")
  expect_error(dependence(structure(list(), class = "panelai_dyncopula"), interval = "both"),
               "must be one of")
  expect_error(dependence(structure(list(), class = "panelai_cfcopula"), interval = "both"),
               "must be one of")
})

test_that("one-sided union: Gaussian-copula fit; only sd_b is extended", {
  fit <- fit_gp()$fit
  q <- ci_os_q
  D <- expect_nested_intervals(function(iv) dependence(fit, covariance = FALSE, interval = iv),
                               "Gaussian")
  dp <- dependence(fit, covariance = FALSE)
  expect_identical(dp, D$p)
  dt <- D$t
  tr <- dt$ci.method %in% "transformed"
  expect_setequal(dt$measure[tr], c("sd_b", "re_corr", "tau", "rho_eps"))
  # the rows of the Gaussian copula and re_corr: the transformed interval,
  # with its label; the union interval differs in these rows
  kp <- tr & dp$measure != "sd_b"
  expect_identical(dp[kp, ], dt[kp, ], ignore_attr = TRUE)
  expect_identical(dp[!tr, ], dt[!tr, ], ignore_attr = TRUE)
  expect_true(all(startsWith(D$u$ci.method[kp], "transformed U delta")))
  expect_gt(max((D$u$conf.high - dp$conf.high)[kp]), 1e-4)
  # sd_b: extended towards 0 by the delta lower end; the upper end is the
  # transformed one
  sb <- dp$measure == "sd_b"
  dlo <- dp$estimate - q * dp$std.error
  expect_identical(sum(sb), 2L)
  expect_equal(dp$conf.low[sb], pmax(pmin(dt$conf.low, dlo), 0)[sb], tolerance = 1e-14)
  expect_identical(dp$conf.high[sb], dt$conf.high[sb])
  expect_identical(dp$ci.method[sb], ifelse(dlo < 0, ci_os_ot, ci_os_o)[sb])
  expect_true(all(dp$conf.low[sb] < dt$conf.low[sb]))
  expect_true(all(dp$conf.low[sb] >= 0))
  # the note describes the methods of the result
  expect_match(attr(dp, "ci_note"), "transformed U delta, one-sided")
  expect_match(attr(dp, "ci_note"), "on that side only")
  expect_match(attr(dp, "ci_note"), "mapped through it", fixed = TRUE)
  expect_identical(attr(dp, "level"), 0.95)
  # nested in the level
  d80 <- dependence(fit, covariance = FALSE, level = 0.8)
  expect_true(all(d80$conf.low[tr] >= dp$conf.low[tr] & d80$conf.high[tr] <= dp$conf.high[tr]))
  # sd_b near the boundary (log_sd_b = -3 with standard error 2): the delta
  # lower end is below 0, the interval ends at 0 and says so; the far end is
  # the transformed one, where the union follows the delta upper end
  fw <- ci_os_weak(fit, "y1:log_sd_b")
  Dw <- expect_nested_intervals(function(iv) dependence(fw, covariance = FALSE, interval = iv),
                                "sd_b at the boundary")
  rw <- Dw$p[Dw$p$measure == "sd_b" & Dw$p$pair == "y1", ]
  tw <- Dw$t[Dw$t$measure == "sd_b" & Dw$t$pair == "y1", ]
  expect_identical(rw$ci.method, ci_os_ot)
  expect_identical(rw$conf.low, 0)
  expect_identical(rw$conf.high, tw$conf.high)
  expect_equal(rw$conf.high, exp(-3 + q * 2), tolerance = 1e-10)
  expect_gt(tw$conf.low, 0)
})

test_that("one-sided union: Clayton fit; extended towards independence, the far bound is not reached", {
  skip_on_cran()   # 2.3 s in CRAN mode
  fit <- fit_gc()$fit
  q <- ci_os_q
  dp <- dependence(fit, covariance = FALSE)
  dt <- dependence(fit, covariance = FALSE, interval = "transformed")
  expect_identical(dp[1:4], dt[1:4])
  for (m in c("tau", "lambda_L", "rho_eps")) {
    p <- ci_os_row(dp, m)
    t <- ci_os_row(dt, m)
    expect_identical(t$ci.method, "transformed", label = m)
    # Clayton at rotation 0: the null value 0 is the lower bound of [0, 1]
    expect_identical(p$ci.method, ci_os_o, label = m)
    expect_equal(p$conf.low, max(0, min(t$conf.low, p$estimate - q * p$std.error)),
                 tolerance = 1e-14, label = m)
    expect_identical(p$conf.high, t$conf.high, label = m)
    expect_lt(p$conf.high, 1, label = m)
  }
  # strong dependence in a small panel: the delta interval of lambda_L leaves
  # [0, 1] at the top (1.04). The one-sided union does not follow it
  p <- ci_os_row(dp, "lambda_L")
  expect_gt(p$estimate + q * p$std.error, 1)
  expect_equal(p$conf.high,
               2^(-1 / exp(coef(fit)[["cop12:log_theta"]] +
                             q * sqrt(vcov(fit)["cop12:log_theta", "cop12:log_theta"]))),
               tolerance = 1e-10)
  expect_identical(ci_os_row(dp, "lambda_U")$ci.method, "constant")
  # the Wald test of tau = 0 rejects: the interval of tau starts above 0
  expect_gt(ci_os_row(dp, "tau")$conf.low, 0)
  expect_identical(dp$ci.method[dp$measure == "re_corr"], "transformed")
  expect_true(all(startsWith(dp$ci.method[dp$measure == "sd_b"], ci_os_o)))

  # the copula parameter moved towards independence (theta = exp(-3),
  # link-scale standard error 2): the Wald test of tau = 0 does not reject, the
  # delta lower end is below 0 and the interval is cut at 0, the independence
  # value; its upper end is the transformed one
  fw <- ci_os_weak(fit, "cop12:log_theta")
  dw <- dependence(fw, covariance = FALSE)
  tw <- ci_os_row(dw, "tau")
  expect_lt(tw$estimate / tw$std.error, q)
  thw <- exp(-3 + q * 2)
  expect_identical(tw$ci.method, ci_os_ot)
  expect_identical(tw$conf.low, 0)
  expect_equal(tw$conf.high, thw / (thw + 2), tolerance = 1e-10)
  # the tail dependence and rho_eps contain independence too
  for (m in c("lambda_L", "rho_eps")) {
    p <- ci_os_row(dw, m)
    expect_identical(p$conf.low, 0, label = m)
    expect_true(startsWith(p$ci.method, ci_os_o), label = m)
  }
  expect_equal(ci_os_row(dw, "lambda_L")$conf.high, 2^(-1 / thw), tolerance = 1e-10)
  # the rows of the other parameters do not depend on the copula parameter
  keep <- !dw$measure %in% c("tau", "lambda_L", "rho_eps", "rho_W", "rho_A/rho_W")
  expect_identical(dw[keep, ], dp[keep, ], ignore_attr = TRUE)

  # the other three intervals of the two fits (each call evaluates rho_eps on
  # its Hoeffding grid, about 1 s: not on CRAN)
  skip_on_cran()
  D <- expect_nested_intervals(function(iv) dependence(fit, covariance = FALSE, interval = iv),
                               "Clayton")
  expect_identical(D$p, dp)
  # the union ends at the far bound 1 for lambda_L and rho_eps; "onesided" does not
  for (m in c("lambda_L", "rho_eps")) {
    expect_identical(ci_os_row(D$u, m)$conf.high, 1, label = m)
    expect_identical(ci_os_row(D$p, m)$conf.high, ci_os_row(D$t, m)$conf.high, label = m)
    expect_identical(ci_os_row(D$p, m)$conf.low, ci_os_row(D$u, m)$conf.low, label = m)
  }
  Dw <- expect_nested_intervals(function(iv) dependence(fw, covariance = FALSE, interval = iv),
                                "Clayton near independence")
  for (m in c("tau", "lambda_L", "rho_eps")) {
    expect_identical(ci_os_row(Dw$b, m)$ci.method, "transformed, closed at independence",
                     label = m)
    # near independence "onesided" is the interval of "closed" and of "union"
    expect_identical(c(ci_os_row(Dw$p, m)$conf.low, ci_os_row(Dw$p, m)$conf.high),
                     c(ci_os_row(Dw$b, m)$conf.low, ci_os_row(Dw$b, m)$conf.high), label = m)
    expect_equal(ci_os_row(Dw$u, m)$conf.high, ci_os_row(Dw$p, m)$conf.high, tolerance = 1e-12,
                 label = m)
  }
  # the lower end of tau is 0 exactly when the Wald test does not reject, at
  # every level (tau / se = 0.51: z = 0.67 at 50%, z = 0.39 at 30%); when it
  # rejects, it is the smaller of the two lower ends, above 0, as under "union";
  # the upper end is the transformed one at every level
  for (lv in c(0.99, 0.8, 0.5, 0.3, 0.1)) {
    z <- stats::qnorm(1 - (1 - lv) / 2)
    r <- ci_os_row(dependence(fw, covariance = FALSE, level = lv), "tau")
    b <- ci_os_row(dependence(fw, covariance = FALSE, level = lv, interval = "closed"), "tau")
    rej <- tw$estimate > z * tw$std.error
    expect_identical(r$conf.low == 0, !rej, label = paste("level", lv))
    expect_identical(r$ci.method, if (rej) ci_os_o else ci_os_ot, label = paste("level", lv))
    expect_identical(r$conf.high, b$conf.high, label = paste("level", lv))
    expect_lte(r$conf.low, b$conf.low, label = paste("level", lv))
    if (rej) expect_equal(r$conf.low, min(b$conf.low, tw$estimate - z * tw$std.error),
                          tolerance = 1e-14)
  }
})

test_that("one-sided union: the mapping and the direction for each family and rotation", {
  skip_on_cran()
  q <- ci_os_q
  mg <- c("gaussian", "gaussian")
  fitc <- function(copula, rotation = 0, seed = 21, margins = mg, ...) {
    d <- sim_panel(margins, copula, rotation = rotation, N = 80, T = 3, seed = seed)
    suppressWarnings(fit_sim(d, margins, copula = copula, rotation = rotation,
                             n_starts = c(margin = 1, dep = 1),
                             control = list(quad_check = FALSE), ...))
  }
  dep <- function(f) function(iv) dependence(f, covariance = FALSE, interval = iv)
  # Clayton and Gumbel, the four rotations: the fit, and the same fit with the
  # copula parameter moved towards independence
  for (fam in c("clayton", "gumbel")) for (rot in c(0, 90, 180, 270)) {
    lab <- paste(fam, rot)
    nm <- if (fam == "clayton") "cop12:log_theta" else "cop12:log_theta_m1"
    f <- fitc(fam, rot)
    neg <- rot %in% c(90, 270)
    for (ff in list(f, ci_os_weak(f, nm))) {
      weak <- ff$par[[nm]] == -3
      D <- expect_nested_intervals(dep(ff), lab)
      expect_identical(D$p, dependence(ff, covariance = FALSE), label = lab)
      tau <- ci_os_row(D$p, "tau")
      expect_identical(sign(tau$estimate), if (neg) -1 else 1, label = lab)
      for (m in c("tau", "rho_eps")) {
        p <- ci_os_row(D$p, m)
        t <- ci_os_row(D$t, m)
        u <- ci_os_row(D$u, m)
        b <- ci_os_row(D$b, m)
        d <- p$estimate + c(-1, 1) * q * p$std.error
        expect_true(startsWith(p$ci.method, ci_os_o), label = paste(lab, m))
        # the end on the far side is the transformed one; the end on the side
        # of independence is that of the union interval; and the
        # extension goes towards 0, from below at 0 and 180 degrees and from
        # above at 90 and 270 degrees
        if (neg) {
          expect_identical(p$conf.low, t$conf.low, label = paste(lab, m))
          expect_identical(p$conf.high, u$conf.high, label = paste(lab, m))
          expect_true(p$conf.high <= 0 && p$conf.low > -1, label = paste(lab, m))
          if (!grepl("closed", p$ci.method))
            expect_equal(p$conf.high, min(0, max(t$conf.high, d[2L])), tolerance = 1e-14,
                         label = paste(lab, m))
        } else {
          expect_identical(p$conf.high, t$conf.high, label = paste(lab, m))
          expect_identical(p$conf.low, u$conf.low, label = paste(lab, m))
          expect_true(p$conf.low >= 0 && p$conf.high < 1, label = paste(lab, m))
          if (!grepl("closed", p$ci.method))
            expect_equal(p$conf.low, max(0, min(t$conf.low, d[1L])), tolerance = 1e-14,
                         label = paste(lab, m))
        }
        # independence is inside exactly when the Wald test of tau = 0 does
        # not reject, as under "closed"
        notrej <- abs(tau$estimate) <= q * tau$std.error
        expect_identical(notrej, weak, label = paste(lab, m))
        expect_identical(p$conf.low <= 0 && p$conf.high >= 0, notrej, label = paste(lab, m))
        expect_identical(b$conf.low <= 0 && b$conf.high >= 0, notrej, label = paste(lab, m))
      }
      # tail dependence: at 0 and 180 degrees one corner has it, with the null
      # value 0 at the lower bound; at 90 and 270 degrees both are structural
      # zeros
      lam <- D$p[D$p$measure %in% c("lambda_L", "lambda_U"), ]
      if (neg) {
        expect_identical(lam$ci.method, rep("constant", 2L), label = lab)
      } else {
        up <- (fam == "gumbel") == (rot == 0)        # the corner with tail dependence
        one <- lam[if (up) 2L else 1L, ]
        tl <- ci_os_row(D$t, one$measure)
        expect_identical(lam$ci.method[if (up) 1L else 2L], "constant", label = lab)
        expect_true(startsWith(one$ci.method, ci_os_o), label = lab)
        expect_identical(one$conf.high, tl$conf.high, label = lab)
        expect_lt(one$conf.high, 1, label = lab)
        expect_identical(one$conf.low == 0, weak, label = lab)
      }
      # the far bound: where the transformed interval does not reach it, "onesided"
      # does not either, whatever the delta interval does
      cm <- D$p$measure %in% c("tau", "rho_eps", "lambda_L", "lambda_U") &
        startsWith(D$p$ci.method, ci_os_o)
      far <- if (neg) -1 else 1
      tfar <- if (neg) D$t$conf.low[cm] else D$t$conf.high[cm]
      pfar <- if (neg) D$p$conf.low[cm] else D$p$conf.high[cm]
      expect_identical(pfar, tfar, label = lab)
      expect_true(all(pfar != far), label = lab)
      # sd_b is extended towards 0; re_corr is not extended
      expect_true(all(startsWith(D$p$ci.method[D$p$measure == "sd_b"], ci_os_o)), label = lab)
      expect_identical(D$p$ci.method[D$p$measure == "re_corr"], "transformed", label = lab)
    }
  }
  # Gaussian and Frank: independence is the link value 0, nothing to extend
  # towards. The default is the transformed interval for every copula row
  for (fam in c("gaussian", "frank")) {
    f <- fitc(fam)
    D <- expect_nested_intervals(dep(f), fam)
    cm <- D$p$measure %in% c("tau", "rho_eps", "re_corr")
    expect_identical(D$p$ci.method[cm], rep("transformed", sum(cm)), label = fam)
    expect_identical(D$p[cm, ], D$t[cm, ], ignore_attr = TRUE, label = fam)
    expect_identical(D$b, D$t, label = fam)
    expect_true(all(startsWith(D$u$ci.method[cm], "transformed U delta")), label = fam)
    expect_true(all(startsWith(D$p$ci.method[D$p$measure == "sd_b"], ci_os_o)), label = fam)
  }
  # t copula with nu fixed (a count margin: no rho_eps, whose Hoeffding grid
  # takes 4 s per evaluation for the t copula). It is never the independence
  # copula: tau = 0 is at the link value 0, and its tail dependence reaches 0
  # only at rho = -1, the far bound. Every measure keeps the transformed
  # interval, also with the correlation moved to 0 with a large standard error
  f <- fitc("t", margins = c("gaussian", "poisson"), fixed = c("cop:log_nu_m2" = log(3)))
  ft <- f
  ft$par[["cop12:z_rho"]] <- 0.02
  ft$coefficients <- ft$par
  ft$vcov["cop12:z_rho", ] <- 0
  ft$vcov[, "cop12:z_rho"] <- 0
  ft$vcov["cop12:z_rho", "cop12:z_rho"] <- 1
  for (ff in list(f, ft)) {
    D <- expect_nested_intervals(dep(ff), "t")
    cm <- D$p$measure %in% c("tau", "lambda_L", "lambda_U")
    expect_identical(D$p$ci.method[cm], rep("transformed", 3L))
    expect_identical(D$p[cm, ], D$t[cm, ], ignore_attr = TRUE)
    expect_true(all(D$p$conf.low[D$p$measure %in% c("lambda_L", "lambda_U")] > 0))
  }
  tt <- ci_os_row(dependence(ft, covariance = FALSE), "tau")
  expect_true(tt$conf.low < 0 && tt$conf.high > 0)
})

test_that("one-sided union: Clayton and Gumbel copulas fitted to independent data", {
  skip_on_cran()
  q <- ci_os_q
  # two Gaussian outcomes, independence copula, N = 150, T = 3 (seed 301; the
  # data of test-modelB-dependence-closed.R)
  d <- sim_panel(c("gaussian", "gaussian"), "independence", N = 150, T = 3, seed = 301)
  for (cs in list(list("clayton", 0, "lambda_L"), list("gumbel", 180, "lambda_L"),
                  list("clayton", 90, NA), list("gumbel", 270, NA))) {
    lab <- paste(cs[[1L]], cs[[2L]])
    f <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = cs[[1L]],
                                  rotation = cs[[2L]], n_starts = c(margin = 1, dep = 1),
                                  control = list(quad_check = FALSE)))
    D <- expect_nested_intervals(function(iv) dependence(f, covariance = FALSE, interval = iv),
                                 lab)
    if (!isTRUE(f$regular)) next
    tau <- ci_os_row(D$p, "tau")
    expect_lt(abs(tau$estimate) / tau$std.error, q, label = lab)
    # the plain transformed interval of tau excludes independence
    tt <- ci_os_row(D$t, "tau")
    expect_false(tt$conf.low <= 0 && tt$conf.high >= 0, label = lab)
    for (m in stats::na.omit(c("tau", cs[[3L]], "rho_eps"))) {
      p <- ci_os_row(D$p, m)
      b <- ci_os_row(D$b, m)
      expect_identical(b$ci.method, "transformed, closed at independence", label = paste(lab, m))
      expect_true(startsWith(p$ci.method, ci_os_o), label = paste(lab, m))
      # at independence "onesided" is the interval of "closed"
      expect_identical(c(p$conf.low, p$conf.high), c(b$conf.low, b$conf.high),
                       label = paste(lab, m))
      expect_true(p$conf.low <= 0 && p$conf.high >= 0, label = paste(lab, m))
    }
    expect_identical(tau$ci.method, ci_os_ot, label = lab)
  }
  # a family with independence inside its link scale: the transformed interval
  # around 0
  fg <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = "gaussian",
                                 n_starts = c(margin = 1, dep = 1),
                                 control = list(quad_check = FALSE)))
  tg <- ci_os_row(dependence(fg, covariance = FALSE), "tau")
  expect_identical(tg$ci.method, "transformed")
  expect_true(tg$conf.low < 0 && tg$conf.high > 0)
})

test_that("one-sided union: three outcomes", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "gaussian", "gaussian"), "gaussian", pivot = 2, N = 80, T = 3,
                 seed = 31)
  f <- fit_sim(d, c("gaussian", "gaussian", "gaussian"), copula = "gaussian",
               n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  D <- expect_nested_intervals(function(iv) dependence(f, covariance = FALSE, interval = iv),
                               "Gaussian vine")
  tr <- D$t$ci.method %in% "transformed"
  # a Gaussian vine: only the three sd_b rows are extended; the copula rows
  # and the two transformed re_corr rows keep the transformed interval; the
  # delta rows are those of every other interval
  sb <- D$p$measure == "sd_b"
  expect_identical(sum(sb), 3L)
  expect_true(all(startsWith(D$p$ci.method[sb], ci_os_o)))
  expect_identical(D$p[tr & !sb, ], D$t[tr & !sb, ], ignore_attr = TRUE)
  expect_identical(D$p[!tr, ], D$t[!tr, ], ignore_attr = TRUE)
  expect_identical(sum(tr & D$p$measure == "re_corr"), 2L)
  expect_identical(D$p$conf.high[sb], D$t$conf.high[sb])
})
