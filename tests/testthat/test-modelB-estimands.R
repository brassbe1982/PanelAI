# Model B estimands: partial effects, joint probabilities, delta-method
# standard errors, the covariance decomposition and population variance, and
# the dependence measures of dependence().

test_that("APE formulas equal the derivative of mbar by 61-node Gauss-Hermite", {
  x <- fit_gp()
  fit <- x$fit
  pp <- .mcop_parts(fit$par, fit)
  gh <- .mcop_gauss_hermite(61L)
  # mbar_k(eta) = E_b[m_k(eta + b)], b ~ N(0, sd_b^2), by quadrature
  mbar_gh <- function(margin, eta, k, j = NULL) {
    sdb <- pp$sd_b[k]
    vapply(eta, function(e) {
      b <- sqrt(2) * sdb * gh$x
      m <- switch(margin,
                  probit = stats::pnorm(e + b),
                  poisson = exp(e + b),
                  tobit = {
                    s <- pp$sigma[k]
                    (e + b) * stats::pnorm((e + b) / s) + s * stats::dnorm((e + b) / s)
                  },
                  oprobit = {
                    kap <- c(-Inf, pp$kappa[[k]], Inf)
                    stats::pnorm(kap[j + 1L] - e - b) - stats::pnorm(kap[j] - e - b)
                  })
      sum(gh$w * m) / sqrt(pi)
    }, 0)
  }
  eta <- c(-1.3, -0.2, 0.4, 1.7)
  h <- 1e-4
  num <- (mbar_gh("probit", eta + h, 2) - mbar_gh("probit", eta - h, 2)) / (2 * h)
  expect_lt(maxabs(.mcop_mbar_d("probit", eta, pp, 2), num), 1e-6)
  # the same check for the other margins with made-up parts
  pq <- pp
  pq$sigma <- c(1.3, 1.3)
  pq$sd_b <- c(0.7, 0.7)
  pq$kappa <- list(c(-0.8, 0.2, 1.1), c(-0.8, 0.2, 1.1))
  pp <- pq
  for (mg in c("poisson", "tobit")) {
    num <- (mbar_gh(mg, eta + h, 1) - mbar_gh(mg, eta - h, 1)) / (2 * h)
    expect_lt(max(abs(.mcop_mbar_d(mg, eta, pq, 1) - num) / pmax(1, abs(num))), 1e-6,
              label = mg)
  }
  for (j in 1:4) {
    num <- (mbar_gh("oprobit", eta + h, 1, j) - mbar_gh("oprobit", eta - h, 1, j)) / (2 * h)
    expect_lt(maxabs(.mcop_mbar_d("oprobit", eta, pq, 1)[, j], num), 1e-6)
  }
  # ape(): continuous and discrete regressors; Gaussian APE = beta
  a <- ape(fit, "y1", "x1")
  expect_equal(a$estimate, coef(fit)[["y1:x1"]])
  expect_equal(a$std.error, sqrt(vcov(fit)["y1:x1", "y1:x1"]), tolerance = 1e-6)
  a2 <- ape(fit, "y2", "x1")
  pp <- .mcop_parts(fit$par, fit)
  eta2 <- predict(fit, type = "link")[, 2]
  expect_equal(a2$estimate, mean(coef(fit)[["y2:x1"]] * .mcop_mbar_d("probit", eta2, pp, 2)))
  ad <- ape(fit, "y2", "x2")
  expect_identical(attr(ad, "type"), "discrete")
  b <- coef(fit)[["y2:x2"]]
  x2 <- x$d$x2
  s2 <- sqrt(1 + pp$sd_b[2]^2)
  expect_equal(ad$estimate, mean(stats::pnorm((eta2 + b * (1 - x2)) / s2) -
                                   stats::pnorm((eta2 - b * x2) / s2)))
  expect_error(ape(fit, "y2", "mean.x1"), "not a regressor")
  expect_error(ape(fit, "y3", "x1"), "Unknown outcome")
  # population = TRUE: larger variance than with fixed regressors here
  ap <- ape(fit, "y2", "x1", population = TRUE)
  expect_equal(ap$estimate, a2$estimate)
  expect_true(is.finite(ap$std.error) && ap$std.error > 0)
})

test_that("joint probabilities: closed form, partition, joint partial effect", {
  skip_on_cran()   # 1.5 s in CRAN mode
  # nq = 11 nodes per dimension keeps this test fast; the closed form is
  # still reproduced to 1e-6 (the default for K = 2 is 31)
  x <- fit_pp()
  fit <- x$fit
  pp <- .mcop_parts(fit$par, fit)
  xb <- predict(fit, type = "link")
  s <- sqrt(1 + pp$sd_b^2)
  r <- (pp$Sigma_b[1, 2] + pp$cop$par) / (s[1] * s[2])
  cf <- mean(.mcop_phi2(xb[, 1] / s[1], xb[, 2] / s[2], rep(r, nrow(xb))))
  jp <- joint_prob(fit, list(y1 = ev_eq(1), y2 = ev_eq(1)), se = FALSE, nq = 11, by_row = TRUE)
  expect_lt(abs(jp$estimate - cf), 1e-6)
  cells <- expand.grid(a = 0:1, b = 0:1)
  tot <- sum(vapply(seq_len(4), function(i)
    joint_prob(fit, list(y1 = ev_eq(cells$a[i]), y2 = ev_eq(cells$b[i])),
               se = FALSE, nq = 11)$estimate, 0))
  expect_lt(abs(tot - 1), 1e-8)
  # marginal event = mbar
  m1 <- joint_prob(fit, list(y1 = ev_eq(1)), se = FALSE, nq = 11)$estimate
  expect_lt(abs(m1 - mean(stats::pnorm(xb[, 1] / s[1]))), 1e-6)
  # conditional probability
  cp <- joint_prob(fit, list(y1 = ev_eq(1)), given = list(y2 = ev_eq(1)), se = FALSE, nq = 11,
                   by_row = TRUE)
  p2 <- stats::pnorm(xb[, 2] / s[2])
  expect_equal(attr(cp, "rows"), attr(jp, "rows") / p2, tolerance = 1e-5)
  # joint_pe = finite difference of joint_prob in the fixed parts (x1 shifted,
  # Mundlak means held fixed): shift each intercept by beta_k(x1) h
  ev <- list(y1 = ev_eq(1), y2 = ev_eq(1))
  pe <- joint_pe(fit, ev, "x1", se = FALSE, nq = 11)$estimate
  h <- 1e-3
  sh <- function(sg) {
    f2 <- fit
    for (k in 1:2) {
      nm <- paste0("y", k, ":(Intercept)")
      f2$par[[nm]] <- f2$par[[nm]] + sg * h * fit$par[[paste0("y", k, ":x1")]]
    }
    joint_prob(f2, ev, se = FALSE, nq = 11)$estimate
  }
  expect_lt(abs(pe - (sh(1) - sh(-1)) / (2 * h)), 1e-5)
  expect_error(joint_prob(fit, list(y1 = ev_eq(2))), "not in the support")
  expect_error(joint_prob(fit, list(y1 = ev_eq(1)), given = list(y1 = ev_eq(0))),
               "different outcomes")
})

test_that("interval events ev_le(), ev_between(), ev_gt() partition a continuous outcome", {
  # runs on CRAN too (0.6 s): the three constructors and the interval path of
  # joint_prob() on the cached Gaussian-probit fit
  fit <- fit_gp()$fit
  jp <- function(e1) joint_prob(fit, list(y1 = e1, y2 = ev_eq(1)), se = FALSE, nq = 11)$estimate
  p <- c(jp(ev_le(0)), jp(ev_between(0, 1)), jp(ev_gt(1)))
  expect_true(all(p > 0 & p < 1))
  expect_lt(abs(sum(p) - joint_prob(fit, list(y2 = ev_eq(1)), se = FALSE, nq = 11)$estimate), 1e-6)
  # the marginal events of the Gaussian outcome have a closed form
  m <- vapply(list(ev_le(0), ev_between(0, 1), ev_gt(1)), function(e)
    joint_prob(fit, list(y1 = e), se = FALSE, nq = 11)$estimate, 0)
  expect_lt(abs(sum(m) - 1), 1e-8)
  pp <- .mcop_parts(fit$par, fit)
  xb <- predict(fit, type = "link")[, 1L]
  s <- sqrt(pp$sigma[1L]^2 + pp$sd_b[1L]^2)
  expect_lt(abs(m[1L] - mean(stats::pnorm((0 - xb) / s))), 1e-6)
  expect_lt(abs(m[3L] - mean(stats::pnorm((1 - xb) / s, lower.tail = FALSE))), 1e-6)
  expect_output(print(ev_between(0, 1)), "0 < y <= 1")
})

test_that("joint_prob() and joint_pe() standard errors (default nodes)", {
  skip_on_cran()
  fit <- fit_pp()$fit
  ev <- list(y1 = ev_eq(1), y2 = ev_eq(1))
  jse <- joint_prob(fit, ev)
  expect_true(is.finite(jse$std.error) && jse$std.error > 0)
  # the same estimate with 31 and 11 nodes (smooth integrand)
  expect_lt(abs(jse$estimate - joint_prob(fit, ev, nq = 11, se = FALSE)$estimate), 1e-5)
  pse <- joint_pe(fit, ev, "x1")
  expect_true(is.finite(pse$std.error) && pse$std.error > 0)
  cse <- joint_prob(fit, list(y1 = ev_eq(1)), given = list(y2 = ev_eq(1)), nq_se = 9)
  expect_true(is.finite(cse$std.error) && cse$std.error > 0)
})

test_that("joint probabilities with continuous, censored, count and ordered events", {
  skip_on_cran()
  d <- sim_panel(c("tobit", "oprobit"), "frank", N = 80, T = 3, seed = 31)
  f <- fit_sim(d, c("tobit", "oprobit"), copula = "frank", n_starts = c(margin = 1, dep = 1),
               control = list(quad_check = FALSE))
  ev1 <- list(ev_eq(0), ev_between(0, 1.5), ev_gt(1.5))
  tot <- 0
  for (a in ev1) for (j in 1:4)
    tot <- tot + joint_prob(f, list(y1 = a, y2 = ev_eq(j)), se = FALSE, nq = 21)$estimate
  expect_lt(abs(tot - 1), 1e-8)
  expect_error(joint_prob(f, list(y1 = ev_eq(1))), "censoring point")
  d2 <- sim_panel(c("gaussian", "poisson"), "clayton", N = 80, T = 3, seed = 32)
  f2 <- fit_sim(d2, c("gaussian", "poisson"), copula = "clayton",
                n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  a <- joint_prob(f2, list(y1 = ev_le(1), y2 = ev_le(2)), se = FALSE)$estimate
  b <- joint_prob(f2, list(y1 = ev_le(1), y2 = ev_gt(2)), se = FALSE)$estimate
  m <- joint_prob(f2, list(y1 = ev_le(1)), se = FALSE)$estimate
  expect_lt(abs(a + b - m), 1e-8)
  expect_error(joint_prob(f2, list(y1 = ev_eq(1))), "probability zero")
  expect_output(print(ev_between(0, 2)), "0 < y <= 2")
})

test_that("delta-method standard errors agree with simulation from N(par, V)", {
  x <- fit_gp()
  fit <- x$fit
  dep <- dependence(fit, covariance = FALSE)
  V <- vcov(fit)
  set.seed(30)
  R <- 2e5
  # Note: simulation from N(par, V) agrees with the delta
  # method only to first order; at N = 120 the curvature of exp() on
  # log_sd_b (SE about 0.1) alone gives a 1.5-2% difference, so the check
  # uses tau, the RE correlation and sigma (natural scale, summary table).
  j <- c("cop12:z_rho", "y1:log_sigma", "y2:log_sd_b", "re:z_12")
  L <- t(chol(V[j, j]))
  Z <- matrix(stats::rnorm(R * 4), 4)
  D <- fit$par[j] + L %*% Z
  tau <- (2 / pi) * asin(tanh(D[1, ]))
  expect_lt(abs(sd(tau) / dep$std.error[dep$measure == "tau"] - 1), 0.02)
  sig <- exp(D[2, ])
  expect_lt(abs(sd(sig) / summary(fit)$natural["y1:sigma", "Std. Error"] - 1), 0.02)
  rr <- tanh(D[4, ])
  expect_lt(abs(sd(rr) / dep$std.error[dep$measure == "re_corr"] - 1), 0.02)
})

test_that("dependence(): measures, labels and closed forms", {
  x <- fit_gp()
  fit <- x$fit
  dep <- dependence(fit, nq = 15L, nq_se = 7L)
  expect_setequal(unique(dep$measure), c("sd_b", "re_corr", "tau", "lambda_L", "lambda_U",
                                         "rho_eps", "rho_W", "rho_A", "rho_A/rho_W",
                                         "cov_persistent", "cov_period", "cov_total"))
  expect_false(any(grepl("^cov_", dependence(fit, se = FALSE, covariance = FALSE)$measure)))
  pp <- .mcop_parts(fit$par, fit)
  rho <- pp$cop$par
  expect_equal(dep$estimate[dep$measure == "tau"], (2 / pi) * asin(rho))
  expect_equal(dep$estimate[dep$measure == "rho_eps"], rho)
  S <- pp$Sigma_b
  s1 <- sqrt(pp$sigma[1]^2 + S[1, 1])
  s2 <- sqrt(1 + S[2, 2])
  expect_equal(dep$estimate[dep$measure == "rho_W"], (S[1, 2] + pp$sigma[1] * rho) / (s1 * s2))
  expect_equal(dep$estimate[dep$measure == "rho_A"], S[1, 2] / (s1 * s2))
  expect_equal(dep$estimate[dep$measure == "re_corr"], unname(tanh(coef(fit)[["re:z_12"]])))
  expect_true(all(dep$estimate[dep$measure %in% c("lambda_L", "lambda_U")] == 0))
  expect_true(all(is.finite(dep$std.error)))
  expect_match(attr(dep, "note"), "latent copula")
})

test_that("dependence(): an independence copula gives exact zeros with standard error 0", {
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 60, T = 3, seed = 4)
  fit <- fit_sim(d, c("gaussian", "probit"), copula = "independence", re = "diagonal",
                 n_starts = c(margin = 1, dep = 1))
  dep <- dependence(fit, covariance = FALSE)
  z <- dep[dep$measure %in% c("tau", "lambda_L", "lambda_U", "rho_eps"), ]
  expect_identical(z$measure, c("tau", "lambda_L", "lambda_U", "rho_eps"))
  expect_identical(z$pair, rep("y1-y2", 4L))
  expect_identical(z$estimate, rep(0, 4L))
  expect_identical(z$std.error, rep(0, 4L))
  expect_true(all(is.na(dependence(fit, se = FALSE, covariance = FALSE)$std.error)))
  # K = 3: every pair copula of the vine, and the unconditional tau of (A, B)
  skip_on_cran()
  d3 <-sim_panel(c("probit", "gaussian", "poisson"), "gaussian", N = 40, T = 2, seed = 5)
  f3 <- fit_sim(d3, c("probit", "gaussian", "poisson"), copula = "independence",
                re = "diagonal", n_starts = c(margin = 1, dep = 1),
                control = list(quad_check = FALSE))
  dep3 <- dependence(f3, covariance = FALSE)
  z3 <- dep3[dep3$measure %in% c("tau", "lambda_L", "lambda_U", "tau_unconditional"), ]
  expect_identical(sum(z3$measure == "tau"), 3L)
  expect_identical(sum(z3$measure == "tau_unconditional"), 1L)
  expect_identical(nrow(z3), 10L)
  expect_true(all(z3$estimate == 0 & z3$std.error == 0))
})

test_that("joint_prob(): K = 3 events on all three outcomes use the compiled kernel", {
  skip_on_cran()
  d <- sim_panel(c("probit", "gaussian", "poisson"), "gaussian", N = 80, T = 3, seed = 7)
  fit <- fit_sim(d, c("probit", "gaussian", "poisson"), copula = "gaussian",
                 n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  rows <- .mcop_rows(fit, d[1:6, ])
  xb <- .mcop_xb_rows(fit$par, fit, rows)
  for (events in list(list(y1 = ev_eq(1), y2 = ev_le(0), y3 = ev_eq(1)),
                      list(y1 = ev_eq(0), y3 = ev_gt(1)))) {
    ev <- .mcop_events_norm(fit, events)
    pc <- .mcop_jp_rows(fit$par, fit, ev, xb, 3L)
    pr <- .mcop_jp_rows(fit$par, fit, ev, xb, 3L, engine = "R")
    expect_lt(max(abs(pc / pr - 1)), 1e-10)
  }
  # the cells of the three outcomes partition the probability space
  tot <- 0
  for (a in 0:1) for (b in list(ev_le(0), ev_gt(0))) for (c in list(ev_le(1), ev_gt(1)))
    tot <- tot + joint_prob(fit, list(y1 = ev_eq(a), y2 = b, y3 = c), newdata = d[1:6, ],
                            nq = 3, se = FALSE)$estimate
  expect_lt(abs(tot - 1), 1e-8)
})

test_that("rho_eps by Hoeffding's formula; tau of (A, B) by integration; population variance", {
  re <- function(fam, th) .mcop_rho_eps(.mcop_pairC(list(family = fam, rotation = 0, par = th)))
  expect_lt(abs(re("clayton", 8) - 0.9162), 1e-3)
  expect_lt(abs(re("gumbel", 5) - 0.9457), 1e-3)
  expect_lte(re("clayton", 18), 1)
  expect_lt(abs(re("gaussian", 0.6) - 0.6), 1e-6)
  expect_lt(abs(re("frank", -5) - re("frank", 5) * -1), 1e-8)
  # Gaussian vine: exact tau of (A, B) from the implied correlation
  gv <- list(c12 = list(family = "gaussian", rotation = 0, par = 0.5),
             c23 = list(family = "gaussian", rotation = 0, par = 0.4),
             c13 = list(family = "gaussian", rotation = 0, par = 0.2))
  rAB <- 0.5 * 0.4 + 0.2 * sqrt((1 - 0.25) * (1 - 0.16))
  skip_on_cran()   # the two vine integrals take about 7 s
  expect_lt(abs(.mcop_tau_AB(gv) - (2 / pi) * asin(rAB)), 5e-4)
  # Clayton 1.5 / Clayton 1.0 / Frank 1.5 against simulation (5e5 pairs)
  cv <- list(c12 = list(family = "clayton", rotation = 0, par = 1.5),
             c23 = list(family = "clayton", rotation = 0, par = 1.0),
             c13 = list(family = "frank", rotation = 0, par = 1.5))
  t_int <- .mcop_tau_AB(cv)
  expect_lt(abs(t_int - 0.33310), 1e-3)
  skip_on_cran()
  sim <- function(n) {
    v1 <- stats::runif(n); v2 <- stats::runif(n); v3 <- stats::runif(n)
    uA <- .mcop_hinv12(cv$c12, v1, v2)
    q3 <- .mcop_hinv21(cv$c13, v3, v1)
    uB <- .mcop_hinv21(cv$c23, q3, v2)
    cbind(uA, uB)
  }
  set.seed(41)
  n <- 5e5
  a <- sim(n)
  b <- sim(n)
  t_sim <- mean(sign((a[, 1] - b[, 1]) * (a[, 2] - b[, 2])))
  expect_lt(abs(t_int - t_sim), 0.005)
})

test_that("the population variance is the delta method of a ratio of means", {
  # population variance = delta method of a ratio of two means
  set.seed(5)
  N <- 40
  Ti <- sample(1:4, N, replace = TRUE)
  gsum <- rnorm(N, 2 * Ti)
  ghat <- sum(gsum) / sum(Ti)
  v1 <- .mcop_pop_var(gsum, Ti, ghat)
  Z <- cbind(gsum, Ti)
  Sm <- crossprod(sweep(Z, 2, colMeans(Z))) / N^2
  G <- c(1 / mean(Ti), -mean(gsum) / mean(Ti)^2)
  expect_lt(abs(drop(v1) - drop(t(G) %*% Sm %*% G)), 1e-10)
})
