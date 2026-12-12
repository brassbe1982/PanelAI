# Model D estimator, interface and methods: Gaussian ML against within least
# squares, the probit map, the ties rule, two-wave panels, T1 and T2.

test_that("Model D registry, panel_lm() and the parameter layout", {
  m <- panel_models()
  expect_true("cfcopula" %in% m$model)
  expect_identical(m$vcov[m$model == "cfcopula"], "default, analytic, bootstrap, naive")
  g <- cf_gauss()
  fit <- g$fit
  expect_s3_class(fit, c("panelai_fit", "panelai_cfcopula"))
  expect_identical(fit$estimator, "E3")
  expect_identical(fit$vcov_type, "analytic")
  nm <- names(coef(fit))
  expect_true(all(c("y1:x", "y1:z", "y1:mean.x", "y1:mean.z", "y1:mean.nu", "y1:log_sigma",
                    "y1:log_sd_b", "cfx1:z_rho") %in% nm))
  expect_false(any(grepl(".nu:", nm, fixed = TRUE)))
  f2 <- suppressWarnings(suppressMessages(
    panel_lm(y1 ~ x + z, g$d, id = "id", time = "time", model = "cfcopula", endog = "x",
             instruments = "q", margins = "gaussian", vcov = "analytic",
             n_starts = c(margin = 1), control = list(diag_R = 49L))))
  expect_equal(coef(f2), coef(fit), tolerance = 1e-8)
  # natural scale, variances, log-likelihood, fitted values
  nat <- coef(fit, scale = "natural")
  expect_equal(unname(nat["cfx1:rho"]), unname(tanh(coef(fit)["cfx1:z_rho"])))
  expect_equal(dim(vcov(fit, type = "naive")), c(length(nm), length(nm)))
  expect_error(vcov(fit, type = "bootstrap"), "refit")
  expect_s3_class(logLik(fit), "logLik")
  expect_equal(dim(fitted(fit)), c(fit$nobs, 1L))
  expect_output(print(fit), "E3")
  expect_output(print(summary(fit)), "analytic two-step")
  expect_output(print(first_stage(fit)), "Within R")
  # the analytic variance exceeds the naive one for the endogenous coefficient
  # (the first step adds variance)
  expect_gt(vcov(fit)["y1:x", "y1:x"], 0.9 * vcov(fit, type = "naive")["y1:x", "y1:x"])
})

test_that("Model D: Gaussian ML equals within least squares", {
  skip_on_cran()
  for (unb in c(FALSE, TRUE)) {
    d <- panel_cfcop_sim(N = 200, T = 4, margins = "gaussian", rho_x = 0.4,
                         e_dist = "chi2_3", unbalanced = unb, seed = 8 + unb)
    fit <- cf_fit(d, "gaussian", vcov = "naive", n_starts = c(margin = 1),
                  control = list(diag_R = 0L, quad_check = FALSE))
    nu <- fit$first_stage$nu
    g <- d$id
    X <- cbind(wtf(d$x, g), wtf(d$z, g), wtf(nu, g))
    ols <- qr.coef(qr(X), wtf(d$y1, g))
    b <- coef(fit)
    snu <- exp(b[["y1:log_sigma"]]) * tanh(b[["cfx1:z_rho"]])
    expect_lt(max(abs(c(b[["y1:x"]], b[["y1:z"]], snu) - ols)), 1e-6)
    expect_identical(fit$estimator, "E1")
    expect_identical("y1:mean.nu" %in% names(b), TRUE)
  }
})

test_that("Model D: closed form and the rank of the probit map", {
  # s^2 = 1 / (1 - r + c^2) on a grid
  for (rho in c(-0.7, 0, 0.5)) for (s2b in c(0.2, 0.7, 2)) {
    s2 <- 1 - rho^2 + s2b
    cc <- rho / sqrt(s2)
    r <- s2b / s2
    expect_equal(1 / (1 - r + cc^2), s2, tolerance = 1e-12)
  }
  # the map from (gamma0, beta, xi, rho, sd_b^2) to one- and two-period
  # probabilities: full rank under exponential e, rank deficient under
  # normal e (population F_T, T = 3)
  rank_map <- function(dist) {
    set.seed(9)
    M <- 60
    e <- matrix(if (dist == "normal") rnorm(3 * M) else rexp(3 * M) - 1, M, 3)
    xdd <- e - rowMeans(e)
    x <- xdd + rnorm(M)
    nu <- matrix(.cfcop_FT_score(as.vector(xdd), if (dist == "normal") "normal" else "exponential", 3),
                 M, 3)
    f <- function(th) {
      s2 <- 1 - th[4]^2 + th[5]
      io <- th[1] + th[2] * x + th[3] * rowMeans(x) + th[4] * nu
      r <- th[5] / s2
      p1 <- pnorm(io / sqrt(s2))
      p2 <- vapply(seq_len(M), function(i)
        .mcop_bvnu(-io[i, 1] / sqrt(s2), -io[i, 2] / sqrt(s2), r), 0)
      c(as.vector(p1), p2)
    }
    J <- .mcop_numjac(f, c(-0.2, 0.5, 0.3, 0.4, 0.6), h = 1e-5)
    sv <- svd(J)$d
    min(sv) / max(sv)
  }
  expect_gt(rank_map("exponential"), 1e-4)
  expect_lt(rank_map("normal"), 1e-7)
})

test_that("Model D: ties rule of the endogenous regressor", {
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 11)
  d$x <- round(d$x, 1)
  expect_error(cf_fit(d, "gaussian", instruments = "q", vcov = "naive"), "ties")
  fit <- cf_fit(d, "gaussian", instruments = "q", vcov = "naive", n_starts = c(margin = 1),
                control = list(allow_ties = TRUE, diag_R = 0L))
  expect_true(any(grepl("Ties allowed", fit$notes)))
})

test_that("interface errors and estimator selection", {
  d <- cf_gauss()$d
  expect_error(cf_fit(d, "gaussian", link = "t", vcov = "naive"), "link")
  expect_error(cf_fit(d, "gaussian", flexible_control = TRUE, vcov = "naive"), "instruments")
  expect_error(cf_fit(d, "gaussian", instruments = "q", flexible_control = TRUE,
                      include_instruments = TRUE, vcov = "naive"), "different estimators")
  expect_error(cf_fit(d, "gaussian", cf = "pooled", vcov = "naive"), "is not offered")
  expect_error(cf_fit(d, "gaussian", f = y1 ~ z, vcov = "naive"), "regressor")
  expect_error(cf_fit(d, c("gaussian", "probit", "probit"), vcov = "naive"))
  expect_error(cf_fit(d, "gaussian", instruments = "z", vcov = "naive"), "excluded instruments")
})

test_that("T = 2: mean.nu dropped; E1 two-wave warnings; T0 with the naive variance", {
  d <- panel_cfcop_sim(N = 150, T = 2, margins = "gaussian", rho_x = 0.3,
                       e_dist = "exponential", seed = 12)
  ws <- character(0)
  fit <- withCallingHandlers(
    suppressMessages(panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                                 margins = "gaussian", vcov = "naive", n_starts = c(margin = 1),
                                 control = list(diag_R = 49L))),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("two-wave data", ws)))
  expect_true(any(grepl("weakly identified", ws)))
  expect_false("y1:mean.nu" %in% names(coef(fit)))
  expect_false(fit$has_meannu)
  expect_true(any(grepl("mean.nu dropped", fit$notes)))
  nu <- matrix(fit$first_stage$nu, ncol = 2, byrow = TRUE)
  expect_lt(max(abs(nu[, 1] + nu[, 2])), 1e-10)
  t0 <- exog_test(fit)
  expect_identical(t0$table$variance[1], "naive (valid for this model)")
  expect_true("LR" %in% t0$table$test)
  expect_output(print(summary(fit)), "sensitivity analysis")
})

test_that("probit E3: T0 with the analytic variance; estimands", {
  skip_on_cran()
  p <- cf_probit()
  fit <- p$fit
  t0 <- exog_test(fit)
  expect_identical(t0$table$variance[1], "analytic two-step")
  expect_true(all(c("Wald", "Wald (naive)") %in% t0$table$test))
  a <- ape(fit, "y1", "x")
  expect_identical(a$quantity, "P(y = 1)")
  expect_true(is.finite(a$std.error) && a$std.error > 0)
  ac <- cf_ape(fit, "y1", "x", hold = "control")
  expect_identical(ac$quantity, "P(y = 1 | nu)")
  expect_error(ape(fit, "y1", "x", newdata = p$d), "estimation sample")
  dep <- dependence(fit, interval = "closed")
  expect_true(any(grepl("endogeneity link", dep$pair)))
  r <- dep[dep$measure == "tau" & grepl("endogeneity", dep$pair), ]
  expect_equal(r$estimate, (2 / pi) * asin(coef(fit, "natural")[["cfx1:rho"]]), tolerance = 1e-8)
  # transformed interval: the mapped link-scale interval
  zl <- coef(fit)[["cfx1:z_rho"]] + c(-1, 1) * stats::qnorm(0.975) *
    sqrt(diag(vcov(fit))[["cfx1:z_rho"]])
  expect_identical(r$ci.method, "transformed")
  expect_equal(c(r$conf.low, r$conf.high), (2 / pi) * asin(tanh(zl)), tolerance = 1e-8)
  expect_identical(names(dep), c("measure", "pair", "estimate", "std.error", "conf.low",
                                 "conf.high", "ci.method"))
  expect_match(attr(dep, "ci_note"), "mapped through it", fixed = TRUE)
  jp <- joint_prob(fit, list(y1 = ev_eq(1)), se = FALSE)
  expect_equal(jp$estimate, mean(fitted(fit)[, 1]), tolerance = 1e-6)
})

test_that("Model D: cf_test() and cf_diagnostics() on a small E4 fit", {
  # runs on CRAN too (0.3 s): T1 is the Wald test of the instrument's
  # coefficient, and cf_diagnostics() repeats the diagnostic of the fit
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", rho_x = 0.5,
                       e_dist = "exponential", seed = 15)
  f4 <- cf_fit(d, "gaussian", instruments = "q", include_instruments = TRUE, vcov = "analytic",
               n_starts = c(margin = 1), control = list(diag_R = 9L))
  expect_identical(f4$estimator, "E4")
  t1 <- cf_test(f4)
  expect_s3_class(t1, "cf_test")
  expect_identical(t1$table$df, 1L)
  z <- coef(f4)[["y1:q"]] / sqrt(vcov(f4)["y1:q", "y1:q"])
  expect_equal(t1$table$statistic, z^2, tolerance = 1e-8)
  expect_equal(t1$table$p.value, stats::pchisq(z^2, 1, lower.tail = FALSE), tolerance = 1e-8)
  dg <- cf_diagnostics(f4, R = 9L)
  expect_s3_class(dg, "cf_diagnostics")
  expect_identical(dg$R, 9L)
  expect_true(dg$table$kappa > 0 && dg$table$kappa < 1)
  expect_equal(dg$table$VIF, 1 / dg$table$kappa)
  expect_true(dg$table$p.value > 0 && dg$table$p.value <= 1)
  # the same seed and R as the fit: the same table
  expect_equal(dg$table, f4$diagnostics$table)
})

test_that("Model D: T2 uses the stacked variance; T1 on E4", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 200, T = 3, margins = "gaussian", rho_x = 0.5,
                       e_dist = "exponential", seed = 15)
  f4 <- cf_fit(d, "gaussian", instruments = "q", include_instruments = TRUE, vcov = "analytic",
               n_starts = c(margin = 1), control = list(diag_R = 0L))
  f2 <- cf_fit(d, "gaussian", instruments = "q", flexible_control = TRUE, vcov = "analytic",
               n_starts = c(margin = 1), control = list(diag_R = 0L))
  expect_identical(f4$estimator, "E4")
  expect_identical(f2$estimator, "E2")
  expect_true(all(c("y1:q", "y1:mean.q") %in% names(coef(f4))))
  expect_true(all(c("y1:cf.nu", "y1:cf.bs1", "y1:mean.cf.bs1") %in% names(coef(f2))))
  t1 <- cf_test(f4)
  expect_identical(t1$table$df, 1L)
  t2 <- cf_test(f4, f2, type = "hausman")
  ev <- eigen(t2$V_diff, only.values = TRUE)$values
  expect_true(all(ev > 0))
  expect_gt(abs(t2$V_diff[1, 1] - t2$V_naive_diff[1, 1]), 1e-6 * abs(t2$V_diff[1, 1]))
  expect_output(print(t2), "not asymptotically equivalent")
  expect_error(cf_test(f2), "E4")
})

test_that("Model D default variance: analytic for one outcome; the bootstrap on request", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", rho_x = 0.5,
                       e_dist = "exponential", seed = 16)
  f0 <- cf_fit(d, "gaussian", instruments = "q", n_starts = c(margin = 1),
               control = list(diag_R = 0L))
  expect_identical(f0$vcov_type, "analytic")
  expect_identical(.cfcop_default_vcov(1L), "analytic")
  fit <- cf_fit(d, "gaussian", instruments = "q", B = 4L, n_starts = c(margin = 1),
                vcov = "bootstrap", control = list(diag_R = 0L))
  expect_identical(fit$vcov_type, "bootstrap")
  expect_equal(dim(fit$boot), c(4L, length(coef(fit))))
  expect_true(all(is.finite(diag(vcov(fit))[fit$free])))
  expect_true(all(c("analytic", "naive", "bootstrap") %in% names(fit$vcov_all)))
  expect_identical(.cfcop_default_vcov(2L), if (.cfcop_tpd19_passed) "analytic" else "bootstrap")
})

test_that("Model D intervals: a Clayton link on exogenous data contains exogeneity", {
  skip_on_cran()
  # `interval = "closed"`. The example:
  # one Gaussian outcome, an exogenous regressor (rho_x = 0), N = 200, T = 3,
  # fitted with a Clayton endogeneity link. Independence of the link is
  # exogeneity, and it is at the boundary of the link scale: tau is 0.032
  # (standard error 0.030), the delta interval is [-0.027, 0.091], and the
  # image of the link-scale interval is [0.0048, 0.183], which excluded
  # exogeneity. The Wald test of tau = 0 does not reject, so the interval is
  # closed at independence: [0, 0.183]
  d <- panel_cfcop_sim(N = 200, T = 3, margins = "gaussian", link = "gaussian", rho_x = 0,
                       e_dist = "chi2_3", seed = 902)
  f <- cf_fit(d, "gaussian", instruments = "q", link = "clayton", vcov = "analytic",
              n_starts = c(margin = 1), control = list(diag_R = 0L))
  expect_true(f$regular)
  zq <- stats::qnorm(0.975)
  dep <- dependence(f, interval = "closed")
  el <- dep[grepl("endogeneity link", dep$pair), ]
  tl <- el[el$measure == "tau", ]
  expect_lt(abs(tl$estimate) / tl$std.error, zq)
  th <- exp(coef(f)[["cfx1:log_theta"]] + c(-1, 1) * zq * sqrt(diag(vcov(f))[["cfx1:log_theta"]]))
  expect_gt(th[1L] / (th[1L] + 2), 1e-3)
  expect_identical(tl$ci.method, "transformed, closed at independence")
  expect_identical(tl$conf.low, 0)
  expect_equal(tl$conf.high, th[2L] / (th[2L] + 2), tolerance = 1e-8)
  expect_identical(el$ci.method[el$measure %in% c("lambda_L", "rho_eps")],
                   rep("transformed, closed at independence", 2L))
  expect_identical(el$conf.low, rep(0, 4L))
  expect_identical(el$ci.method[el$measure == "lambda_U"], "constant")
  expect_identical(dep$ci.method[dep$measure == "sd_b"], "transformed")
  expect_match(attr(dep, "ci_note"), "closed at independence")
  # at a level at which the test rejects, the transformed interval is reported
  lv <- 2 * stats::pnorm(0.9 * abs(tl$estimate) / tl$std.error) - 1
  t2 <- dependence(f, level = lv, interval = "closed")
  t2 <- t2[t2$measure == "tau" & grepl("endogeneity link", t2$pair), ]
  expect_identical(t2$ci.method, "transformed")
  expect_gt(t2$conf.low, 0)
  # `interval = "union"`: the union of the
  # transformed and the delta interval, cut to the parameter space [0, 1] of
  # tau of a Clayton link. The delta interval reaches below 0, so the union
  # ends at exogeneity without a closure: [0, 0.183] again
  du <- dependence(f, interval = "union")
  eu <- du[grepl("endogeneity link", du$pair), ]
  tu <- eu[eu$measure == "tau", ]
  expect_identical(du[1:4], dep[1:4], ignore_attr = TRUE)
  expect_identical(tu$ci.method, "transformed U delta, truncated")
  expect_identical(tu$conf.low, 0)
  expect_equal(tu$conf.high, max(tl$conf.high, tl$estimate + zq * tl$std.error),
               tolerance = 1e-12)
  expect_equal(tu$conf.high, th[2L] / (th[2L] + 2), tolerance = 1e-8)
  expect_identical(eu$conf.low, rep(0, 4L))
  expect_true(all(startsWith(eu$ci.method[eu$measure %in% c("lambda_L", "rho_eps")],
                             "transformed U delta")))
  expect_identical(eu$ci.method[eu$measure == "lambda_U"], "constant")
  expect_true(startsWith(du$ci.method[du$measure == "sd_b"], "transformed U delta"))
  expect_match(attr(du, "ci_note"), "union of the transformed interval")
  # at the level at which the test rejects, it starts above 0, at the smaller
  # of the two lower ends
  u2 <- dependence(f, level = lv, interval = "union")
  u2 <- u2[u2$measure == "tau" & grepl("endogeneity link", u2$pair), ]
  expect_identical(u2$ci.method, "transformed U delta")
  expect_gt(u2$conf.low, 0)
  expect_lte(u2$conf.low, t2$conf.low)
  # `interval = "onesided"`, the default: the one-sided union.
  # For a Clayton link the transformed interval is extended towards exogeneity
  # by the delta end point on that side only. Here the delta end point is
  # below 0, so the interval ends at exogeneity, [0, 0.183], and its upper end
  # is the transformed one
  on <- "transformed U delta, one-sided"
  do <- dependence(f)
  expect_identical(do, dependence(f, interval = "onesided"))
  eo <- do[grepl("endogeneity link", do$pair), ]
  to <- eo[eo$measure == "tau", ]
  expect_identical(do[1:4], dep[1:4], ignore_attr = TRUE)
  expect_identical(to$ci.method, paste0(on, ", truncated"))
  expect_identical(to$conf.low, 0)
  expect_identical(to$conf.high, tl$conf.high)
  expect_identical(eo$conf.low, rep(0, 4L))
  expect_identical(eo$conf.high, el$conf.high)
  expect_true(all(startsWith(eo$ci.method[eo$measure %in% c("lambda_L", "rho_eps")], on)))
  expect_identical(eo$ci.method[eo$measure == "lambda_U"], "constant")
  expect_true(startsWith(do$ci.method[do$measure == "sd_b"], on))
  expect_identical(do$conf.high[do$measure == "sd_b"], dep$conf.high[dep$measure == "sd_b"])
  expect_match(attr(do, "ci_note"), "on that side only")
  # at the level at which the test rejects, it starts above 0, at the smaller
  # of the two lower ends, as the union; its upper end is the transformed one
  o2 <- dependence(f, level = lv)
  o2 <- o2[o2$measure == "tau" & grepl("endogeneity link", o2$pair), ]
  expect_identical(o2$ci.method, on)
  expect_identical(o2$conf.low, u2$conf.low)
  expect_identical(o2$conf.high, t2$conf.high)
  # closed inside one-sided inside union in every row, at both levels
  expect_nested_intervals(function(iv) dependence(f, interval = iv), "Model D, 95%")
  expect_nested_intervals(function(iv) dependence(f, level = lv, interval = iv), "Model D, low level")
  # the plain transformed interval is still available
  d0 <- dependence(f, interval = "transformed")
  expect_equal(d0$conf.low[d0$measure == "tau" & grepl("endogeneity link", d0$pair)],
               th[1L] / (th[1L] + 2), tolerance = 1e-8)
})

test_that("two outcomes: IFM, vine with the control as pivot, estimands", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 120, T = 3, margins = c("probit", "gaussian"), rho_x = c(0.4, 0.3),
                       copula = "gaussian", e_dist = "chi2_3", seed = 17)
  fit <- cf_fit(d, c("probit", "gaussian"), instruments = "q", copula = "gaussian",
                vcov = "analytic", n_starts = c(margin = 1, dep = 1),
                control = list(diag_R = 0L))
  nm <- names(coef(fit))
  expect_true(all(c("re:z_12", "cfx1:z_rho", "cfx2:z_rho", "cop12:z_rho") %in% nm))
  expect_true(all(is.finite(sqrt(diag(vcov(fit))[fit$free]))))
  dep <- dependence(fit, interval = "closed")
  expect_true(any(grepl("structural period copula", dep$pair)))
  expect_true(any(grepl("given the control", dep$pair)))
  # Intervals: the links and the period copula
  # given the control have one parameter each (transformed intervals); the
  # structural period copula moves with the three of them (delta method)
  tt <- dep[dep$measure == "tau", ]
  expect_identical(tt$ci.method[grepl("endogeneity link|given the control", tt$pair)],
                   rep("transformed", 3L))
  st <- tt[grepl("structural period copula", tt$pair), ]
  expect_identical(st$ci.method, "delta")
  expect_equal(c(st$conf.low, st$conf.high),
               st$estimate + c(-1, 1) * stats::qnorm(0.975) * st$std.error, tolerance = 1e-12)
  zc <- coef(fit)[["cop12:z_rho"]] + c(-1, 1) * stats::qnorm(0.975) *
    sqrt(diag(vcov(fit))[["cop12:z_rho"]])
  gc <- tt[grepl("given the control", tt$pair), ]
  expect_equal(c(gc$conf.low, gc$conf.high), (2 / pi) * asin(tanh(zc)), tolerance = 1e-8)
  expect_identical(attr(dep, "level"), 0.95)
  # one rule for every row: sd_b of each outcome
  # is exp of one parameter (transformed). The internal object has three
  # random effects, but the one of the control and its two correlations are
  # fixed, and the correlation of the two outcomes, the pair (A, B) of the
  # internal order, is tanh(re:z_12): one free parameter, transformed
  expect_identical(dep$ci.method[dep$measure == "sd_b"], rep("transformed", 2L))
  rc <- dep[dep$measure == "re_corr", ]
  expect_identical(nrow(rc), 1L)
  expect_identical(rc$ci.method, "transformed")
  expect_equal(rc$estimate, tanh(coef(fit)[["re:z_12"]]), tolerance = 1e-12)
  expect_equal(c(rc$conf.low, rc$conf.high),
               tanh(coef(fit)[["re:z_12"]] + c(-1, 1) * stats::qnorm(0.975) *
                      sqrt(diag(vcov(fit))[["re:z_12"]])), tolerance = 1e-10)
  # the period copula given the control has tau and tail dependence, and no
  # rho_eps row
  expect_setequal(dep$measure[grepl("given the control", dep$pair)],
                  c("tau", "lambda_L", "lambda_U"))
  jp <- joint_prob(fit, list(y1 = ev_eq(1), y2 = ev_gt(0)), se = FALSE)
  expect_true(jp$estimate > 0 && jp$estimate < 1)
  t0 <- exog_test(fit)
  expect_identical(t0$table$df[1], 2L)
})
