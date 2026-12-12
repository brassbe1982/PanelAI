# Model C estimator, interface, estimands and simulator: the simulator, the
# estimands ASD and Shapley shares, and the registry.

.dc_cache <- new.env(parent = emptyenv())
dc_cached <- function(key, expr) {
  if (!exists(key, envir = .dc_cache, inherits = FALSE))
    assign(key, suppressWarnings(suppressMessages(force(expr))), envir = .dc_cache)
  get(key, envir = .dc_cache, inherits = FALSE)
}
dc_fit_total <- function() dc_cached("total", {
  d <- panel_dyncop_sim(N = 200, T = 3, margin = "probit", seed = 101)
  list(d = d, fit = panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                                 n_starts = 1))
})

test_that("registry, panel_lm() and the methods", {
  skip_on_cran()   # 1.5 s in CRAN mode
  expect_true("dyncopula" %in% panel_models()$model)
  x <- dc_fit_total()
  fit <- x$fit
  d <- x$d
  f2 <- suppressMessages(panel_lm(y ~ x, d, id = "id", time = "time", model = "dyncopula",
                                  margin = "probit", n_starts = 1))
  expect_equal(coef(f2), coef(fit), tolerance = 1e-8)
  expect_s3_class(fit, c("panelai_fit", "panelai_dyncopula"))
  expect_error(panel_lm(y ~ x, d, id = "id", time = "time", model = "dyncopula",
                        margin = "probit", bogus = 1), "Unknown option")
  expect_identical(fit$split, "total")
  expect_true(fit$regular)
  expect_output(print(fit), "Dynamic copula panel")
  expect_output(print(summary(fit)), "total residual persistence")
  expect_output(print(summary(fit, type = "hessian")), "inverse Hessian")
  expect_equal(nobs(fit), sum(table(d$id) - 1L))
  expect_length(residuals(fit), nobs(fit))
  expect_equal(fitted(fit) + residuals(fit), fit$dyn$y)
  expect_length(predict(fit, type = "link"), nobs(fit))
  expect_error(predict(fit, newdata = d), "not available")
  expect_s3_class(logLik(fit), "logLik")
  expect_identical(dim(vcov(fit)), rep(length(coef(fit)), 2L))
  V <- vcov(fit, type = "hessian")
  expect_false(isTRUE(all.equal(V, vcov(fit))))
  expect_true(all(is.finite(vcov(fit, scale = "natural"))))
  nat <- coef(fit, scale = "natural")
  expect_equal(nat[["r1"]], tanh(coef(fit)[["cop:z_r1"]]))
  expect_identical(names(fit$resid_index), c("id", "time"))
  expect_true(all(fit$resid_index$time >= 2))
  expect_identical(as.vector(fit$counts), 200L)
  # fixed parameters
  f3 <- suppressMessages(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                                      n_starts = 1, fixed = c("init.x" = 0)))
  expect_identical(coef(f3)[["init.x"]], 0)
  expect_false(f3$free[["init.x"]])
  # data rules: missing waves truncate the sequence; one-wave entities dropped
  dd <- d[!(d$id == 1 & d$time == 2), ]
  expect_message(f4 <- panel_dyncop(y ~ x, dd, id = "id", time = "time", margin = "probit",
                                    n_starts = 1), "one wave dropped|after the first missing")
  expect_identical(f4$N, 199L)
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "logit"), "margin")
})

test_that("Model C: ASD = finite difference of mbar; equal at observationally equivalent points", {
  x <- dc_fit_total()
  fit <- x$fit
  m <- fit$dyn
  cf <- coef(fit)
  rows <- seq_len(m$n)
  xb <- predict(fit, type = "link")
  etat <- xb - cf[["lag.y"]] * m$ylag
  ref <- mean(stats::pnorm(etat + cf[["lag.y"]]) - stats::pnorm(etat))
  a <- asd(fit)
  expect_lt(abs(a$estimate - ref), 1e-8)
  expect_true(is.finite(a$std.error) && a$std.error > 0)
  ap <- asd(fit, population = TRUE)
  expect_gt(ap$std.error, 0)
  # the ASD of two observationally equivalent full-model points agree
  d <- x$d
  fs <- panel_frame(y ~ x, d, "id", "time")
  mf <- .dyncop_prepare(.dyncop_model(fs, "probit", quiet = TRUE), "full")
  ff <- fit
  ff$dyn <- mf
  ff$layout <- mf$layout
  ff$scale <- stats::setNames(mf$layout$scale, mf$layout$name)
  for (sb in c(0.3, 1.1)) {
    s <- sqrt(1 + sb^2)
    p <- stats::setNames(numeric(nrow(mf$layout)), mf$layout$name)
    p[names(cf)[names(cf) %in% names(p)]] <- cf[names(cf) %in% names(p)] * s
    p["log_sd_b"] <- log(sb)
    p["cop:z_rho"] <- atanh(tanh(cf[["cop:z_r1"]]) * s^2 - sb^2)
    ff$par <- p
    ff$free <- stats::setNames(rep(TRUE, length(p)), names(p))
    ff$vcov <- matrix(0, length(p), length(p))
    expect_lt(abs(asd(ff)$estimate - a$estimate), 1e-8)
  }
  # APE of x
  ap <- ape(fit, "x")
  ref <- mean(stats::dnorm(xb)) * cf[["x"]]
  expect_lt(abs(ap$estimate - ref), 1e-8)
  expect_error(ape(fit, "lag.y"), "regressor column")
  # transition probabilities and dependence
  tr <- transition(fit)
  expect_equal(nrow(tr), 4L)
  expect_lt(max(abs(stats::aggregate(structural ~ from, tr, sum)$structural - 1)), 1e-12)
  expect_lt(max(abs(stats::aggregate(observed ~ from, tr, sum)$observed - 1)), 1e-12)
  dp <- dependence(fit, interval = "closed")
  expect_equal(dp$total$estimate[1L], tanh(cf[["cop:z_r1"]]))
  # r1 = tanh(z_r1) is a monotone function
  # of one link-scale parameter; its interval is the mapped Wald interval of
  # z_r1, inside (-1, 1); estimate and standard error as before
  expect_identical(names(dp$total), c("quantity", "estimate", "std.error", "conf.low",
                                      "conf.high", "ci.method"))
  expect_identical(attr(dp, "level"), 0.95)
  expect_match(attr(dp, "ci_note"), "mapped through it", fixed = TRUE)
  r1 <- dp$total[1L, ]
  sz <- sqrt(diag(vcov(fit))[["cop:z_r1"]])
  expect_identical(r1$ci.method, "transformed")
  expect_equal(c(r1$conf.low, r1$conf.high),
               tanh(cf[["cop:z_r1"]] + c(-1, 1) * stats::qnorm(0.975) * sz), tolerance = 1e-10)
  expect_equal(r1$std.error, (1 - tanh(cf[["cop:z_r1"]])^2) * sz, tolerance = 1e-6)
  expect_true(r1$conf.low > -1 && r1$conf.high < 1 && r1$conf.low < r1$estimate &&
                r1$estimate < r1$conf.high)
  d90 <- dependence(fit, level = 0.9, interval = "closed")$total
  expect_identical(d90[1:3], dp$total[1:3])
  expect_gt(d90$conf.low[1L], r1$conf.low)
  expect_true(all(is.na(dependence(fit, se = FALSE)$total[c("conf.low", "conf.high",
                                                             "ci.method")])))
  expect_error(dependence(fit, implied_split = TRUE), "four or more waves")
  # `...` takes `implied_split` only, named in full, TRUE or
  # FALSE. A positional sixth argument (a confidence level) would be matched to
  # `implied_split` and the 95% intervals reported; it is refused, as for
  # Models B and D
  expect_error(dependence(fit, TRUE, FALSE, NULL, NULL, 0.9), "<unnamed>")
  expect_error(dependence(fit, TRUE, FALSE, NULL, NULL, implied_split = TRUE, 0.9), "<unnamed>")
  expect_error(dependence(fit, implied_split = 0.9), "TRUE or FALSE")
  expect_error(dependence(fit, implied_split = NA), "TRUE or FALSE")
  expect_error(dependence(fit, implied_split = c(TRUE, FALSE)), "TRUE or FALSE")
  expect_error(dependence(fit, lev = 0.9), "Unused argument.*lev")
  expect_error(dependence(fit, conf.level = 0.9), "conf.level")
  expect_error(dependence(fit, implied = TRUE), "Unused argument.*implied")
  expect_identical(dependence(fit, implied_split = FALSE, se = FALSE),
                   dependence(fit, se = FALSE))
  qc <- quad_check(fit, nq = 21)
  expect_lt(abs(qc$delta[2L]), 1e-6)
})

test_that("Model C: Shapley shares sum to OP, v(empty) = 0, closed form = numerical path", {
  x <- dc_fit_total()
  pr <- persistence(x$fit, se = FALSE)
  expect_lt(abs(sum(pr$shapley$share) - pr$OP), 1e-12)
  expect_lt(abs(pr$v_empty), 1e-14)
  expect_identical(pr$players, c("SD", "R"))
  # full split, three players: Gaussian copula closed form of the shares =
  # numerical integration
  d <- panel_dyncop_sim(N = 60, T = 4, margin = "probit", seed = 102)
  fs <- panel_frame(y ~ x, d, "id", "time")
  m <- .dyncop_prepare(.dyncop_model(fs, "probit", quiet = TRUE), "full")
  p <- stats::setNames(attr(d, "truth")$link[m$layout$name] * m$layout$scale, m$layout$name)
  for (keep in list(c(sd = TRUE, h = TRUE, s = TRUE), c(sd = FALSE, h = TRUE, s = FALSE),
                    c(sd = TRUE, h = FALSE, s = TRUE), c(sd = FALSE, h = FALSE, s = FALSE))) {
    v1 <- .dyncop_vS(p, m, keep, 1, 21L, "auto")
    v2 <- .dyncop_vS(p, m, keep, 1, 21L, "numeric")
    expect_lt(abs(v1 - v2), 1e-6, label = paste(keep, collapse = ","))
    if (!any(keep)) expect_lt(abs(v1), 1e-14)
  }
  # v(S) against simulation for one entity (Clayton copula, all components)
  m$family <- "clayton"
  m <- .dyncop_prepare(m, "full")
  p2 <- p[setdiff(names(p), "cop:z_rho")]
  p2 <- c(p2, "cop:log_theta" = log(0.8))[m$layout$name]
  P <- .dyncop_pair_probs(p2, m, c(sd = TRUE, h = TRUE, s = TRUE), 31L)[1L, , ]
  op1 <- P[2, 2] / sum(P[2, ]) - P[1, 2] / sum(P[1, ])
  skip_if(!dc_full())
  pp <- .dyncop_unpack(p2, m)
  xb <- .dyncop_xb_int(p2, m)
  r2 <- m$start[1L] + 1L
  r3 <- r2 + 1L
  e3 <- xb[r3] - .dyncop_lag_term(m$y[r2], pp$gamma, m)
  lam <- .dyncop_lag_term(1, pp$gamma, m)
  n <- 1e6
  sims <- .mcop_with_seed(5, {
    b <- stats::rnorm(n, 0, pp$sd_b)
    u2 <- stats::runif(n)
    u3 <- .mcop_hinv21(list(family = "clayton", rotation = 0, par = 0.8), stats::runif(n), u2)
    y2 <- as.numeric(u2 > stats::pnorm(-(xb[r2] + b)))
    y3 <- as.numeric(u3 > stats::pnorm(-(e3 + lam * y2 + b)))
    c(mean(y3[y2 == 1]), mean(y3[y2 == 0]), sum(y2 == 1), sum(y2 == 0))
  })
  op_sim <- sims[1] - sims[2]
  se <- sqrt(sims[1] * (1 - sims[1]) / sims[3] + sims[2] * (1 - sims[2]) / sims[4])
  expect_lt(abs(op_sim - op1) / se, 3)
})

# Simulator check: 1e5 chains (2e4 on CRAN); Kendall's tau on 1e4
# of them (within 0.02), normal-score correlations on all (within 0.01).
test_that("Model C simulator: Markov chain taus, lag-2 Markov product, shares", {
  skip_on_cran()   # 2.2 s in CRAN mode
  N <- if (dc_full()) 1e5 else 2e4
  for (cp in c("gaussian", "clayton")) {
    tr <- panel_dyncop_truth("gaussian", cp,
                             natural = list(sd_b = 0, lambda = 0, xi1 = 0, xi2 = 0, xi3 = 0))
    d <- panel_dyncop_sim(N = N, T = 7, truth = tr, seed = 120)
    z <- matrix(d$y - (-0.3 + 0.5 * d$x), ncol = 7, byrow = TRUE)[, -1]
    k <- seq_len(min(N, 1e4))
    tau1 <- stats::cor(z[k, 2], z[k, 3], method = "kendall")
    tau_th <- .mcop_tau(list(family = cp, rotation = 0, par = tr$cop[[1L]]))
    expect_lt(abs(tau1 - tau_th), 0.02)
    if (cp == "gaussian") {
      tol <- if (dc_full()) 0.01 else 0.025          # SE about 0.007 at N = 2e4
      expect_lt(abs(stats::cor(z[, 2], z[, 3]) - 0.4), tol)
      expect_lt(abs(stats::cor(z[, 2], z[, 4]) - 0.16), tol)   # Markov product
    }
  }
  # y_1 shares and transition frequencies of the probit design
  d <- panel_dyncop_sim(N = N, T = 4, margin = "probit", seed = 121)
  Y <- matrix(d$y, ncol = 4, byrow = TRUE)
  X <- matrix(d$x, ncol = 4, byrow = TRUE)
  # y_1 = 1{U > Phi(-(0.5 x_1 + 0.5 c))}: with x = 0.5 c + sqrt(0.75) e the
  # share is P(0.5 x + 0.5 c + e' > 0) = 0.5 by symmetry
  expect_lt(abs(mean(Y[, 1]) - 0.5), 0.01)
  expect_true(all(Y %in% c(0, 1)))
  expect_true(mean(Y[Y[, 2] == 1, 3]) > mean(Y[Y[, 2] == 0, 3]))
  # the oprobit and count designs produce valid outcomes
  d <- panel_dyncop_sim(N = 500, T = 4, margin = "oprobit", copula = "frank", seed = 122)
  expect_true(all(d$y %in% 1:3))
  d <- panel_dyncop_sim(N = 500, T = 4, margin = "negbin", copula = "gumbel", rotation = 90,
                        seed = 123)
  expect_true(all(d$y >= 0 & d$y == round(d$y)))
  d <- panel_dyncop_sim(N = 300, T = 5, margin = "probit", design = "stationary", seed = 124)
  expect_identical(nrow(d), 1500L)
  d <- panel_dyncop_sim(N = 300, T = 4, margin = "probit", T_dist = c("3" = 0.9, "4" = 0.1),
                        seed = 125)
  expect_true(all(table(d$id) %in% 3:4))
  expect_error(panel_dyncop_sim(N = 10, T = 3, theta_link = ~ x), "not supported")
})
