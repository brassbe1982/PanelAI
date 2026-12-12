# Model C rules and identification: the split rules and their threshold, two-wave
# and three-wave identification, GAS with short sequences, and the heckman rules.

# A synthetic model description for the rule function.
dc_rule_model <- function(N, n4, margin = "probit", family = "gaussian",
                          link_type = "constant", uses_gap = FALSE, gas = FALSE,
                          initial = "wooldridge", Mi = NULL) {
  if (is.null(Mi)) Mi <- c(rep(3L, n4), rep(2L, N - n4))
  list(N = N, n4 = n4, margin = margin, family = family, link_type = link_type,
       uses_gap = uses_gap, gas = gas, initial = initial, Mi = Mi,
       Ti = Mi + if (initial == "wooldridge") 1L else 0L)
}
ctl <- .dyncop_control(list())
ctl_ff <- .dyncop_control(list(allow_functional_form = TRUE))

test_that("Model C split rules: decisions (four-wave threshold, F1-F4)", {
  r <- function(...) .dyncop_rules(..., quiet = TRUE)
  # the count of the default threshold is 200; the share is 10%
  expect_identical(.dyncop_control(list())$split_threshold, c(share = 0.10, n = 200))
  expect_identical(r(dc_rule_model(1000, 199), "auto", ctl)$split, "total")
  expect_identical(r(dc_rule_model(1000, 200), "auto", ctl)$split, "full")
  expect_identical(r(dc_rule_model(1000, 100), "auto", ctl)$split, "total")
  expect_identical(r(dc_rule_model(1600, 150), "auto", ctl)$split, "total")   # 9.4%, and below 200
  expect_identical(r(dc_rule_model(2600, 250), "auto", ctl)$split, "total")   # 9.6%: the share
  expect_identical(r(dc_rule_model(2500, 250), "auto", ctl)$split, "full")    # 10%
  expect_match(r(dc_rule_model(1000, 199), "auto", ctl)$rule,
               "auto -> total: 199 of 1000 entities have four or more waves (threshold: at least 200 and 10%)",
               fixed = TRUE)
  # the same threshold in rule F4, in the heckman notes and in the
  # warning of the implied split
  expect_match(r(dc_rule_model(1000, 199), "full", ctl)$warn, "weakly identified, from 199 entities")
  expect_length(r(dc_rule_model(1000, 200), "full", ctl)$warn, 0L)
  hk <- function(n4) r(dc_rule_model(1000, n4, margin = "gaussian", initial = "heckman"), "auto",
                       ctl)$note
  expect_match(hk(199), "with 199 entities of four or more waves", fixed = TRUE)
  expect_match(hk(200), "globally identified with four or more waves", fixed = TRUE)
  # case (c) of the heckman identification rule (another family): a warning at 199,
  # a note at 200
  hc <- function(n4) r(dc_rule_model(1000, n4, margin = "gaussian", family = "clayton",
                                     initial = "heckman"), "auto", ctl)
  expect_match(hc(199)$warn, "has not been established (199 of 1000",
               fixed = TRUE)
  expect_length(hc(199)$note, 0L)
  expect_length(hc(200)$warn, 0L)
  expect_match(hc(200)$note, "has not been established", fixed = TRUE)
  # a user-supplied threshold is applied as before: a count of 100 and 10%
  c100 <- .dyncop_control(list(split_threshold = dc_thr100))
  expect_identical(r(dc_rule_model(1000, 99), "auto", c100)$split, "total")
  expect_identical(r(dc_rule_model(1000, 100), "auto", c100)$split, "full")
  expect_identical(r(dc_rule_model(1600, 150), "auto", c100)$split, "total")  # 9.4%
  expect_length(r(dc_rule_model(1000, 100), "full", c100)$warn, 0L)
  expect_match(r(dc_rule_model(1000, 100, margin = "gaussian", initial = "heckman"), "auto",
                 c100)$note, "globally identified", fixed = TRUE)
  expect_error(r(dc_rule_model(1000, 0), "full", ctl), "F2")
  # gap link with "total" refused; with "full" below the threshold F4
  gm <- dc_rule_model(1000, 50, link_type = "power", uses_gap = TRUE)
  expect_error(r(gm, "total", ctl), "time-invariant")
  expect_error(r(gm, "auto", ctl), "time-invariant")
  expect_error(r(gm, "full", ctl), "F4")
  out <- r(gm, "full", ctl_ff)
  expect_identical(out$split, "full")
  expect_match(out$warn, "functional form of the gap link")
  # F4 without a link: weak identification warning
  out <- r(dc_rule_model(1000, 50), "full", ctl)
  expect_match(out$warn, "weakly identified, from 50 entities")
  # threshold met, gap link: summary note
  out <- r(dc_rule_model(1000, 200, link_type = "power", uses_gap = TRUE), "full", ctl)
  expect_length(out$warn, 0L)
  expect_match(out$note, "functional form of the gap link")
  # F1, F3
  expect_error(r(dc_rule_model(100, 0, Mi = rep(1L, 100)), "full", ctl), "F1")
  expect_error(r(dc_rule_model(1000, 0, family = "clayton"), "full", ctl), "F3")
  out <- r(dc_rule_model(1000, 0, family = "clayton"), "full", ctl_ff)
  expect_match(out$warn, "functional form \\(of the copula family\\)")
  out <- r(dc_rule_model(1000, 0, margin = "poisson"), "full", ctl_ff)
  expect_match(out$warn, "count variance function")
  # count margin with "total": independence, split assumed
  out <- r(dc_rule_model(1000, 0, margin = "poisson", family = "clayton"), "total", ctl)
  expect_identical(out$family, "independence")
  expect_match(out$note, "split is assumed")
  # latent-normal margin with "total" and another family: Gaussian
  out <- r(dc_rule_model(1000, 0, family = "clayton"), "total", ctl)
  expect_identical(out$family, "gaussian")
  # custom threshold
  c2 <- .dyncop_control(list(split_threshold = c(share = 0.05, n = 50)))
  expect_identical(r(dc_rule_model(1000, 60), "auto", c2)$split, "full")
})

test_that("Model C split rules: fitted decisions (auto -> total, count margin with total)", {
  d <- panel_dyncop_sim(N = 120, T = 3, margin = "poisson", seed = 28)
  fit <- suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "poisson", copula = "clayton",
                 split = "total", n_starts = 1)))
  expect_identical(fit$family, "independence")
  expect_identical(fit$split, "total")
  expect_output(print(summary(fit)), "split is assumed")
  expect_false(any(fit$layout$block == "cop"))
})

test_that("Model C: two waves (M_i = 1): lambda and xi_1 enter as a sum; F1 refusal", {
  skip_on_cran()   # 1.4 s in CRAN mode
  d <- panel_dyncop_sim(N = 40, T = 2, margin = "probit", seed = 16)
  fs <- panel_frame(y ~ x, d, "id", "time")
  m <- .dyncop_model(fs, "probit", check_rank = FALSE, quiet = TRUE)
  m <- .dyncop_prepare(m, "full")
  p <- stats::setNames(rep(0.2, nrow(m$layout)), m$layout$name)
  p["cop:z_rho"] <- 0.3
  l0 <- .dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m))
  q <- p
  q["lag.y"] <- p[["lag.y"]] + 0.7 * m$scale[["lag.y"]]
  q["ic.y"] <- p[["ic.y"]] - 0.7 * m$scale[["ic.y"]]
  q["cop:z_rho"] <- -1.1
  expect_lt(max(abs(.dyncop_loglik(q, m, adapt = .dyncop_adapt(q, m)) - l0)), 1e-12)
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                            split = "full"), "F1")
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit"),
               "two waves per entity only lambda + xi_1 is identified", fixed = TRUE)
  # M_i <= 2, probit: Gaussian copula refused (F2); Clayton F3 / functional form
  d3 <- panel_dyncop_sim(N = 120, T = 3, margin = "probit", seed = 17)
  expect_error(panel_dyncop(y ~ x, d3, id = "id", time = "time", margin = "probit",
                            split = "full"), "F2")
  expect_error(panel_dyncop(y ~ x, d3, id = "id", time = "time", margin = "probit",
                            copula = "clayton", split = "full"), "F3")
  w <- dc_warnings(f <- suppressMessages(
    panel_dyncop(y ~ x, d3, id = "id", time = "time", margin = "probit", copula = "clayton",
                 split = "full", n_starts = 1,
                 control = list(allow_functional_form = TRUE))))
  expect_true(any(grepl("functional form (of the copula family)", w, fixed = TRUE)))
  expect_identical(f$split, "full")
})

test_that("Model C: observational equivalence and identification of the probit with M = 2", {
  skip_on_cran()   # 2.3 s in CRAN mode
  # (a) two full-model points with equal coef/s and r give the same likelihood
  d <- panel_dyncop_sim(N = 30, T = 3, margin = "probit", seed = 18)
  fs <- panel_frame(y ~ x, d, "id", "time")
  m <- .dyncop_prepare(.dyncop_model(fs, "probit", nq = 41L, quiet = TRUE), "full")
  lay <- m$layout
  p <- stats::setNames(attr(d, "truth")$link[lay$name] * lay$scale, lay$name)
  sb <- exp(p[["log_sd_b"]])
  rho <- tanh(p[["cop:z_rho"]])
  s <- sqrt(1 + sb^2)
  r <- (sb^2 + rho) / s^2
  sb2 <- 0.3
  s2 <- sqrt(1 + sb2^2)
  rho2 <- r * s2^2 - sb2^2
  q <- p
  q[lay$type == "coef"] <- p[lay$type == "coef"] * s2 / s
  q["log_sd_b"] <- log(sb2)
  q["cop:z_rho"] <- atanh(rho2)
  l1 <- .dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m))
  l2 <- .dyncop_loglik(q, m, adapt = .dyncop_adapt(q, m))
  expect_lt(max(abs(l1 - l2)), 1e-10)
  # (d) the cell-probability map of the probit with a Gaussian copula,
  # intercepts only (a parametrisation by cell intercepts), through the package's
  # bivariate normal kernel
  cell <- function(a2, a3, lam, xi, r, y1, cells) {
    out <- NULL
    for (y2 in 0:1) for (y3 in 0:1) {
      e2 <- a2 + (lam + xi) * y1
      e3 <- a3 + lam * y2 + xi * y1
      m2 <- .mcop_margin("probit", y2, e2)
      m3 <- .mcop_margin("probit", y3, e3)
      cp <- list(family = "gaussian", rotation = 0, par = r)
      out <- c(out, exp(.mcop_logrect_values_cpp(cp, m2$lo, m2$up, m3$lo, m3$up)))
    }
    out[-4L]
  }
  map_i <- function(th) c(cell(th[1], th[2], th[3], th[4], th[5], 0),
                          cell(th[1], th[2], th[3], th[4], th[5], 1))
  map_ii <- function(th) cell(th[1], th[2], th[3], 0, th[4], 0)
  map_iii <- function(th) cell(th[1], th[1], th[2], 0, th[3], 0)
  rel <- function(f, x) {
    J <- .dyncop_numjac(f, x, rep(1, length(x)))
    s <- svd(J)$d
    c(rank = sum(s > 1e-6 * s[1L]), rel = min(s) / max(s))
  }
  set.seed(170)
  for (k in 1:5) {
    th <- c(stats::runif(2, -1, 1), stats::runif(1, -1, 1), stats::runif(1, -1, 1),
            stats::runif(1, -0.7, 0.8))
    expect_equal(rel(map_i, th)[["rank"]], 5)
    expect_equal(rel(map_ii, th[c(1, 2, 3, 5)])[["rank"]], 3)
    expect_equal(rel(map_iii, th[c(1, 3, 5)])[["rank"]], 3)
  }
  # global identification: a multistart least-squares inversion finds the truth
  # the first four of the ten starts on CRAN (0.4 s per start; the
  # starts are drawn in sequence from one seed, so they are the same four)
  nst <- if (dc_full()) 10L else 4L
  for (tr in list(c(-0.4342, -0.9921, 0.9752, -0.8787, -0.4747),
                  c(0.0245, -0.7309, -0.5896, -0.05, 0.6958))) {
    tgt <- map_i(tr)
    sols <- .mcop_with_seed(17, lapply(seq_len(nst), function(k) {
      x0 <- c(stats::runif(4, -1.5, 1.5), atanh(stats::runif(1, -0.9, 0.9)))
      f <- function(x) sum((map_i(c(x[1:4], tanh(x[5]))) - tgt)^2)
      o <- stats::nlminb(x0, f, control = list(rel.tol = 1e-15, x.tol = 1e-12,
                                               iter.max = 2000, eval.max = 4000))
      c(o$par[1:4], tanh(o$par[5]), o$objective)
    }))
    S <- do.call(rbind, sols)
    exact <- S[S[, 6] < 1e-20, 1:5, drop = FALSE]
    expect_equal(nrow(exact), nrow(S))     # every start reaches an exact solution
    expect_gt(nrow(exact), 0)
    expect_lt(max(abs(sweep(exact, 2L, tr))), 1e-8)
  }
})

test_that("Model C: (r1, r2) closed form; M = 3 probit Jacobian; ordered probit monotonicity", {
  # (r1, r2) -> (sigma_b^2, rho) inverts exactly on a grid
  for (sb2 in c(0, 0.3, 1.2)) for (rho in c(-0.5, 0, 0.4, 0.9)) {
    r <- .dyncop_r12(sb2, 1, rho)
    sp <- .dyncop_split_from_r(r[["r1"]], r[["r2"]], r[["s2"]])
    expect_lt(abs(sp[["sigma_b2"]] - sb2), 1e-12)
    expect_lt(abs(sp[["rho"]] - rho), 1e-12)
  }
  # M = 3 probit, natural parametrisation (a2, a3, a4, lambda, xi1, sd_b, rho),
  # period intercepts, two cells of y1: full rank 7
  gh <- .mcop_gauss_hermite(21L)
  seqs <- as.matrix(expand.grid(0:1, 0:1, 0:1))
  probs <- function(th) {
    out <- NULL
    for (y1 in 0:1) {
      Nn <- nrow(seqs)
      y <- as.vector(t(seqs))
      ylag <- as.vector(t(cbind(y1, seqs[, -3])))
      a <- rep(th[1:3], Nn)
      xb <- a + th[4] * ylag + th[5] * y1
      start <- as.integer(c(0L, cumsum(rep(3L, Nn))))
      pc <- .dyncop_pieces(rep(FALSE, length(y)), start)
      sp <- list(N = Nn, n = length(y), mtype = 1L, J = 0L, fam = 1L, rot = 0L, nu = 0,
                 start = start, pieces = pc$pieces, pstart = pc$pstart, y = y, xb = xb,
                 lb = rep(1, length(y)), cpar = rep(th[7], length(y)), sdb = rep(th[6], Nn),
                 lanc = rep(0, Nn), kap = matrix(0, Nn, 0L), zhat = rep(0, Nn),
                 R = rep(1, Nn), logdet = rep(0, Nn), gh_x = gh$x, gh_logw = log(gh$w),
                 rule = list(maxw = 1, tail_one = TRUE, cross = TRUE, dense = 1L, split = 1L),
                 pivot_rule = "dense", cop_free = FALSE, nu_free = FALSE, threads = 1L)
      out <- c(out, exp(.dyncop_loglik_cpp(sp, FALSE)$ll_i))
    }
    out
  }
  set.seed(180)
  npts <- if (dc_full()) 6L else 2L
  for (k in seq_len(npts)) {
    th <- c(stats::runif(3, -0.8, 0.8), stats::runif(1, -0.8, 1.2), stats::runif(1, -0.8, 0.8),
            stats::runif(1, 0.4, 1.2), stats::runif(1, -0.5, 0.7))
    J <- .dyncop_numjac(probs, th, rep(1, 7), h = 1e-5)
    s <- svd(J)$d
    expect_equal(sum(s > 1e-6 * s[1L]), 7L)
  }
  # ordered probit, extreme outer categories: P(V1 <= c1, V2 in (l, u],
  # V3 <= c3) with Toeplitz correlations (1, r1, r2); d P / d r2 from Plackett's
  # identity equals the finite difference and has a constant sign
  c1 <- -0.3
  c3 <- 0.2
  l <- -0.4
  u <- 0.6
  r1 <- 0.45
  P3 <- function(r2) {
    # through the package's "total" path: an M = 3 ordered probit entity
    tm_z2 <- stats::qlogis((r2 - r1^2) / (1 - r1^2))
    tm <- .dyncop_total_map(atanh(r1), tm_z2)
    cf <- tm$phi^(-1 / 2)
    gh41 <- .mcop_gauss_hermite(41L)
    pc <- .dyncop_pieces(rep(FALSE, 3), c(0L, 3L))
    # categories: y1 = 1 (below kappa1), y2 = 2 (between), y3 = 1
    # with xb chosen so that the cell limits are c1, (l, u], c3
    kap <- c(l, u)
    xb <- c(l - c1, 0, l - c3)
    sp <- list(N = 1L, n = 3L, mtype = 2L, J = 3L, fam = 1L, rot = 0L, nu = 0,
               start = c(0L, 3L), pieces = pc$pieces, pstart = pc$pstart, y = c(1, 2, 1),
               xb = cf * xb, lb = rep(1, 3), cpar = rep(tm$rho, 3),
               sdb = sqrt((1 - tm$phi) / tm$phi), lanc = 0, kap = matrix(cf * kap, 1L),
               zhat = 0, R = 1, logdet = 0, gh_x = gh41$x, gh_logw = log(gh41$w),
               rule = list(maxw = 1, tail_one = TRUE, cross = TRUE, dense = 1L, split = 1L),
               pivot_rule = "dense", cop_free = FALSE, nu_free = FALSE, threads = 1L)
    a <- .dyncop_adapt_cpp(sp, 1e-4, 25L, 1e-10)
    sp$zhat <- a$zhat
    sp$R <- a$R
    sp$logdet <- a$logdet
    exp(.dyncop_loglik_cpp(sp, FALSE)$ll_i)
  }
  plackett <- function(r2) {
    # d/d r13 of P(V1 <= c1, V2 in (l, u], V3 <= c3) = phi2(c1, c3; r2) *
    # P(V2 in (l, u] | V1 = c1, V3 = c3)
    S13 <- matrix(c(1, r2, r2, 1), 2)
    dens <- exp(-0.5 * drop(t(c(c1, c3)) %*% solve(S13) %*% c(c1, c3))) /
      (2 * pi * sqrt(1 - r2^2))
    b <- solve(S13, c(r1, r1))
    mu <- sum(b * c(c1, c3))
    sd <- sqrt(1 - sum(b * c(r1, r1)))
    dens * (stats::pnorm((u - mu) / sd) - stats::pnorm((l - mu) / sd))
  }
  grid <- seq(r1^2 + 0.02, 0.85, length.out = 6)
  dd <- vapply(grid, function(r2) (P3(r2 + 1e-5) - P3(r2 - 1e-5)) / 2e-5, 0)
  pl <- vapply(grid, plackett, 0)
  expect_lt(max(abs(dd - pl)), 1e-6)
  expect_true(all(sign(pl) == sign(pl[1L])))
})

test_that("Model C: GAS with M_i <= 3 depends on (omega, A, B) only through the curves", {
  for (T in 3:4) {
    fx <- dc_fix("gaussian", "gaussian", T = T, N = 10, seed = 190 + T, gas = TRUE)
    p <- fx$par$truth
    ad <- .dyncop_adapt(p, fx$m)
    l0 <- .dyncop_loglik(p, fx$m, adapt = ad)
    B <- tanh(p[["gas:atanh_B"]])
    f2 <- p[["gas:omega"]] / (1 - B)
    q <- p
    B2 <- 0.3
    q["gas:atanh_B"] <- atanh(B2)
    q["gas:omega"] <- f2 * (1 - B2)
    if (T == 3L) q["gas:A"] <- -0.4          # M = 2: A does not enter
    expect_lt(max(abs(.dyncop_loglik(q, fx$m, adapt = ad) - l0)), 1e-10)
    if (T == 4L) {                           # M = 3: A enters
      q["gas:A"] <- 0.3
      expect_gt(max(abs(.dyncop_loglik(q, fx$m, adapt = ad) - l0)), 1e-6)
    }
  }
  # refused unless half of the entities have M_i >= 10
  d <- panel_dyncop_sim(N = 40, T = 6, margin = "gaussian", gas = TRUE, seed = 191)
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                            gas = TRUE), "half of the entities")
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                            copula = "clayton", gas = TRUE), "Gaussian margin")
  # the information diagnostic at M = 8, (0.1, 0.1, 0.8): an independent reference
  # value (smallest eigenvalue of the correlation-form information 4.9e-3)
  skip_if(!dc_full())
  N <- 2e5
  tr <- panel_dyncop_truth("gaussian", "gaussian", gas = TRUE,
                           natural = list(sd_b = 0, lambda = 0, xi1 = 0, xi2 = 0, xi3 = 0))
  d <- panel_dyncop_sim(N = N, T = 9, truth = tr, seed = 192)
  fs <- panel_frame(y ~ x, d, "id", "time")
  m <- .dyncop_prepare(.dyncop_model(fs, "gaussian", gas = TRUE, quiet = TRUE), "full")
  lay <- m$layout
  p <- stats::setNames(numeric(nrow(lay)), lay$name)
  p[names(tr$link)[names(tr$link) %in% lay$name]] <- tr$link[names(tr$link) %in% lay$name]
  p["log_sd_b"] <- -Inf
  p <- p * lay$scale
  S <- attr(.dyncop_loglik(p, m, gradient = TRUE), "scores")
  Sg <- S[, c("gas:omega", "gas:A", "gas:atanh_B")]
  info <- .dyncop_gas_info(crossprod(Sg) / N)
  expect_lt(abs(info / 4.9e-3 - 1), 0.2)
  message(sprintf("Summary: Model C GAS information at M = 8, (0.1, 0.1, 0.8): %.3g (reference value 4.9e-3)",
                  info))
})

test_that("Model C: heckman identification rules and equivalent maxima", {
  # (i) two waves: refused; the likelihood is flat along the ridge
  d2 <- panel_dyncop_sim(N = 30, T = 2, margin = "probit", design = "heckman_exact",
                         seed = 31)
  expect_error(panel_dyncop(y ~ x, d2, id = "id", time = "time", margin = "probit",
                            initial = "heckman"), "is not identified with two waves", fixed = TRUE)
  fs <- panel_frame(y ~ x, d2, "id", "time")
  m <- .dyncop_prepare(.dyncop_model(fs, "probit", initial = "heckman", nq = 61L,
                                     quiet = TRUE), "full")
  lay <- m$layout
  p <- stats::setNames(numeric(nrow(lay)), lay$name)
  tl <- attr(d2, "truth")$link
  p[intersect(names(tl), lay$name)] <- tl[intersect(names(tl), lay$name)]
  p["cop:z_rho"] <- atanh(0.4)
  p <- p * lay$scale
  r12 <- function(k, a, rho) (k * a + rho) / sqrt((k^2 * a + 1) * (a + 1))
  k1 <- 1
  a1 <- exp(2 * p[["log_sd_b"]])
  rho1 <- 0.4
  tgt <- r12(k1, a1, rho1)
  k2 <- 0.3
  a2 <- 0.9
  rho2 <- tgt * sqrt((k2^2 * a2 + 1) * (a2 + 1)) - k2 * a2
  q <- p
  q["w1:kappa"] <- .dyncop_kappa_link(k2)
  q["log_sd_b"] <- 0.5 * log(a2)
  q["cop:z_rho"] <- atanh(rho2)
  q[lay$type == "w1coef"] <- p[lay$type == "w1coef"] * sqrt(k2^2 * a2 + 1) / sqrt(k1^2 * a1 + 1)
  q[lay$type == "coef"] <- p[lay$type == "coef"] * sqrt(a2 + 1) / sqrt(a1 + 1)
  l1 <- .dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m))
  l2 <- .dyncop_loglik(q, m, adapt = .dyncop_adapt(q, m))
  expect_lt(max(abs(l1 - l2)), 1e-10)
  # (ii) three waves: two exact solutions of the correlation system
  tgt3 <- .dyncop_heck_corr(2.3391, 0.3634, 0.7481)
  S <- .dyncop_heck_solutions(tgt3, 30L, 1L)
  expect_equal(nrow(S), 2L)
  S <- S[order(S[, "kappa"]), ]
  expect_lt(max(abs(S[1L, ] - c(0.8463, 1.947, 0.4555))), 1e-3)   # reference value, 4 digits
  expect_lt(max(abs(S[2L, ] - c(2.3391, 0.3634, 0.7481))), 1e-9)
  d3 <- panel_dyncop_sim(N = 40, T = 3, margin = "probit", design = "heckman_exact",
                         truth = panel_dyncop_truth("probit", design = "heckman_exact",
                                                    natural = list(kappa = 2.3391,
                                                                   sd_b = sqrt(0.3634),
                                                                   rho = 0.7481)),
                         seed = 32)
  fs <- panel_frame(y ~ x, d3, "id", "time")
  m <- .dyncop_prepare(.dyncop_model(fs, "probit", initial = "heckman", nq = 61L,
                                     quiet = TRUE), "full")
  lay <- m$layout
  tl <- attr(d3, "truth")$link
  p <- stats::setNames(tl[lay$name] * lay$scale, lay$name)
  pts <- .dyncop_heck_points(p, m, seed = 1L)
  expect_length(pts, 1L)
  q <- pts[[1L]]
  expect_lt(abs(.dyncop_kappa_nat(q[["w1:kappa"]]) - S[1L, "kappa"]), 1e-6)
  l1 <- .dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m))
  l2 <- .dyncop_loglik(q, m, adapt = .dyncop_adapt(q, m))
  expect_lt(max(abs(l1 - l2)), 1e-10)
  # (iii) split = "total" with heckman refused
  expect_error(panel_dyncop(y ~ x, d3, id = "id", time = "time", margin = "probit",
                            initial = "heckman", split = "total"),
               "is not available with initial = 'heckman'", fixed = TRUE)
  # the equivalent-point restarts at the estimator level (case (ii)) are not
  # tested at run level. An earlier run-level check (an ML run from the truth on N = 80,
  # T = 3, then a Newton run from its equivalent point) passed on seed 33 only
  # because NaN scores (at extreme loadings) stopped the first run early. With finite
  # scores the runs on seeds 33 to 46 end either unconverged on the ridge or
  # at sd_b below the lower end of its regular range, where the "equivalent" pair is
  # degenerate (log-likelihood difference exactly 0; the fitter skips the
  # restarts there), and the solver of the correlation system can miss exact solutions
  # with a large sd_b. The population-level identity above
  # (equal entity log-likelihoods at a point and its equivalent point, to
  # 1e-10) is what is tested; the fitter's equivalent-point restarts are exercised
  # by larger fits (N = 1000, seed 7002: a regular equivalent-point run) and the
  # Monte Carlo study.
})

test_that("Model C split threshold: the default on a fitted panel of 150 four-wave entities", {
  skip_on_cran()   # 2.9 s in CRAN mode
  # a Gaussian panel with n4 = N = 150, one start.
  # The former default threshold of 100 gave the full form at -682.737128
  d <- panel_dyncop_sim(N = 150, T = 4, margin = "gaussian", seed = 11)
  ctl <- list(mirror_start = FALSE, quad_check = FALSE)
  fit <- function(...) panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                                    n_starts = 1, seed = 1, ...)
  w <- dc_warnings(fa <- suppressMessages(fit(control = ctl)))
  expect_length(w, 0L)
  expect_identical(fa$split, "total")
  expect_identical(fa$family, "gaussian")
  expect_identical(fa$n4, 150L)
  expect_identical(fa$control$split_threshold, c(share = 0.10, n = 200))
  expect_identical(fa$split_rule, paste0("auto -> total: 150 of 150 entities have four or more ",
                                         "waves (threshold: at least 200 and 10%)"))
  expect_true(all(c("log_sigma", "cop:z_r1", "cop:z_r2") %in% names(coef(fa))))
  expect_false(any(c("log_sd_b", "cop:z_rho") %in% names(coef(fa))))
  expect_true(fa$regular)
  expect_equal(fa$loglik, -682.737128, tolerance = 1e-8)
  expect_warning(dependence(fa, implied_split = TRUE), "weakly identified, from 150 entities")
  # split = "full" on the same panel: the full-form fit with the warning
  # of rule F4; the same maximum in the other coordinates
  w <- dc_warnings(ff <- suppressMessages(fit(split = "full", control = ctl)))
  expect_true(any(grepl("weakly identified, from 150 entities", w, fixed = TRUE)))
  expect_identical(ff$split, "full")
  expect_true(all(c("log_sd_b", "cop:z_rho") %in% names(coef(ff))))
  expect_lt(abs(ff$loglik - fa$loglik), 1e-6)
  expect_equal(unname(coef(ff)[c("lag.y", "x")]), unname(coef(fa)[c("lag.y", "x")]),
               tolerance = 1e-4)
  # a user threshold of 100 four-wave entities: the full form without the warning
  w <- dc_warnings(f100 <- suppressMessages(
    fit(control = c(ctl, list(split_threshold = dc_thr100)))))
  expect_length(w, 0L)
  expect_identical(f100$split, "full")
  expect_identical(coef(f100), coef(ff))
  # a fixed parameter of the full form under "auto" -> "total" stops
  # with the cause and the way out; with split = "full" it is accepted
  e <- tryCatch(fit(fixed = c("cop:z_rho" = 0.3), control = ctl), error = conditionMessage)
  expect_match(e, "names among", fixed = TRUE)
  expect_match(e, "split = 'auto' resolved to 'total' (auto -> total: 150 of 150", fixed = TRUE)
  expect_match(e, "Pass split = 'full' to fix a parameter of the full form (cop:z_rho).",
               fixed = TRUE)
  expect_false(grepl("Not a parameter of either form", e, fixed = TRUE))
  # a name that no form has is
  # not called a parameter of the full form
  e <- tryCatch(fit(fixed = c(log_sd_b = 0, nonsense = 1), control = ctl),
                error = conditionMessage)
  expect_match(e, "to fix a parameter of the full form (log_sd_b).", fixed = TRUE)
  expect_match(e, "Not a parameter of either form: nonsense.", fixed = TRUE)
  e <- tryCatch(fit(fixed = c(nonsense = 1), control = ctl), error = conditionMessage)
  expect_match(e, "split = 'auto' resolved to 'total' (auto -> total: 150 of 150", fixed = TRUE)
  expect_false(grepl("full form", e, fixed = TRUE))
  expect_match(e, "Not a parameter of either form: nonsense.", fixed = TRUE)
  # the full form is that of the model asked for: the parameter of a Clayton
  # copula is one of its names, cop:z_rho is not
  e <- tryCatch(fit(copula = "clayton", fixed = c(log_sd_b = 0, "cop:z_rho" = 0.3),
                    control = ctl), error = conditionMessage)
  expect_match(e, "to fix a parameter of the full form (log_sd_b).", fixed = TRUE)
  expect_match(e, "Not a parameter of either form: cop:z_rho.", fixed = TRUE)
  # no such sentence when the user asked for "total", or for a name that no form has
  e <- tryCatch(fit(split = "total", fixed = c("cop:z_rho" = 0.3), control = ctl),
                error = conditionMessage)
  expect_false(grepl("resolved to", e, fixed = TRUE))
  e <- tryCatch(fit(split = "full", fixed = c(nonsense = 1), control = ctl),
                error = conditionMessage)
  expect_false(grepl("resolved to", e, fixed = TRUE))
})

test_that("Model C 'auto' with a requested copula family: rule decisions", {
  r <- function(...) .dyncop_rules(..., quiet = TRUE)
  wtxt <- "split = 'auto' resolved to 'total' (150 of 1000 entities have four or more waves"
  # (a) the independence copula is fitted in the full form whatever the
  # threshold, for every margin, when some entity has three waves
  for (mg in c("probit", "gaussian", "poisson")) for (n4 in c(0L, 150L, 200L)) {
    out <- r(dc_rule_model(1000, n4, margin = mg, family = "independence"), "auto", ctl)
    expect_identical(out$split, "full", label = paste(mg, n4))
    expect_identical(out$family, "independence", label = paste(mg, n4))
    expect_length(out$warn, 0L)
    # with no four-wave entity
    # the fit has a note that rho = 0 is assumed and cannot be tested; for a
    # count margin the note also says that the split is assumed
    expect_length(out$note, if (n4 == 0L) 1L else 0L)
    if (n4 == 0L) {
      expect_match(out$note, "rho = 0 is assumed and cannot be tested on this panel",
                   fixed = TRUE, label = paste(mg, n4))
      expect_identical(grepl("the split is assumed, not estimated", out$note, fixed = TRUE),
                       mg == "poisson")
      expect_identical(grepl("r1 is not negative", out$note, fixed = TRUE), mg != "poisson")
    }
    expect_match(out$rule, if (n4 == 200L) "auto -> full: 200 of 1000" else
      "auto -> full (independence copula: no split to identify)", fixed = TRUE)
    # the rule text names the copula once
    expect_identical(out$rule, paste0(
      if (n4 == 200L) "auto -> full: " else
        "auto -> full (independence copula: no split to identify): ",
      n4, " of 1000 entities have four or more waves (threshold: at least 200 and 10%)",
      if (n4 == 200L) "; independence copula"))
    expect_identical(out$ident, "no serial parameter")
  }
  # the note belongs to "auto" with n4 = 0 only. An explicit "full"
  # has none; neither has a user threshold that n4 = 1 meets, while n4 = 0
  # under a threshold of zero has it (rule "auto -> full: ...")
  expect_length(r(dc_rule_model(1000, 0, family = "independence"), "full", ctl)$note, 0L)
  c0 <- .dyncop_control(list(split_threshold = c(share = 0, n = 0)))
  expect_length(r(dc_rule_model(1000, 1, family = "independence"), "auto", c0)$note, 0L)
  out <- r(dc_rule_model(1000, 0, family = "independence"), "auto", c0)
  expect_identical(out$rule, paste0("auto -> full: 0 of 1000 entities have four or more waves ",
                                    "(threshold: at least 0 and 0%); independence copula"))
  expect_match(out$note, "rho = 0 is assumed and cannot be tested on this panel", fixed = TRUE)
  # a note, not a message
  expect_no_message(.dyncop_rules(dc_rule_model(1000, 0, family = "independence"), "auto", ctl))
  # initial = "heckman" returns before rule (a): the full form by the
  # heckman rules, the heckman note (case (i)) alone, no warning, with and
  # without four-wave entities and under "auto" as under "full"
  for (mg in c("gaussian", "tobit")) for (n4 in c(0L, 150L, 200L)) {
    hm <- dc_rule_model(1000, n4, margin = mg, family = "independence", initial = "heckman",
                        Mi = c(rep(4L, n4), rep(3L, 1000L - n4)))
    out <- r(hm, "auto", ctl)
    expect_identical(c(out$split, out$family, out$ident), c("full", "independence", "heckman"),
                     label = paste(mg, n4))
    expect_match(out$rule, "heckman; ", fixed = TRUE)
    expect_length(out$warn, 0L)
    expect_length(out$note, 1L)
    expect_match(out$note, "initial = 'heckman' with the independence copula", fixed = TRUE)
    expect_false(grepl("cannot be tested", out$note, fixed = TRUE))
    expect_identical(out, r(hm, "full", ctl))
  }
  # a count margin under heckman with the independence copula: case (c) of
  # the heckman rule, as before (a warning below the threshold), and no note of n4 = 0
  out <- r(dc_rule_model(1000, 0, margin = "poisson", family = "independence",
                         initial = "heckman", Mi = rep(3L, 1000L)), "auto", ctl)
  expect_identical(c(out$split, out$family), c("full", "independence"))
  expect_false(any(grepl("cannot be tested", c(out$note, out$warn), fixed = TRUE)))
  # no entity with three waves: rule F1 would refuse "full"; "auto" is "total" as before
  out <- r(dc_rule_model(100, 0, family = "independence", Mi = rep(1L, 100)), "auto", ctl)
  expect_identical(out$split, "total")
  # an explicit "total" is what the user asked for: as before
  out <- r(dc_rule_model(1000, 150, family = "independence"), "total", ctl)
  expect_identical(c(out$split, out$family), c("total", "gaussian"))
  expect_length(out$warn, 0L)
  # (b) another family under "auto" -> "total" with four-wave entities: a warning
  out <- r(dc_rule_model(1000, 150, family = "clayton"), "auto", ctl)
  expect_identical(c(out$split, out$family), c("total", "gaussian"))
  expect_length(out$warn, 1L)
  expect_match(out$warn, wtxt, fixed = TRUE)
  expect_match(out$warn, "uses the Gaussian serial copula: the requested clayton copula was replaced",
               fixed = TRUE)
  expect_match(out$warn, "Pass split = 'full'", fixed = TRUE)
  expect_match(out$warn, "control$split_threshold", fixed = TRUE)
  # a count margin: the requested serial copula is dropped, with a warning
  out <- r(dc_rule_model(1000, 150, margin = "poisson", family = "gaussian"), "auto", ctl)
  expect_identical(c(out$split, out$family), c("total", "independence"))
  expect_length(out$warn, 1L)
  expect_match(out$warn, wtxt, fixed = TRUE)
  expect_match(out$warn, "the requested gaussian serial copula was dropped", fixed = TRUE)
  expect_match(out$note, "split is assumed")
  # no warning: the Gaussian copula with a latent-normal margin (a
  # reparametrisation), no four-wave entity (the message of 10.4, rule F3),
  # an explicit "total", the threshold met, a user-supplied threshold
  expect_length(r(dc_rule_model(1000, 150), "auto", ctl)$warn, 0L)
  expect_length(r(dc_rule_model(1000, 0, family = "clayton"), "auto", ctl)$warn, 0L)
  expect_length(r(dc_rule_model(1000, 0, margin = "poisson", family = "clayton"), "auto",
                  ctl)$warn, 0L)
  expect_length(r(dc_rule_model(1000, 150, family = "clayton"), "total", ctl)$warn, 0L)
  expect_length(r(dc_rule_model(1000, 150, margin = "poisson", family = "clayton"), "total",
                  ctl)$warn, 0L)
  out <- r(dc_rule_model(1000, 200, family = "clayton"), "auto", ctl)
  expect_identical(c(out$split, out$family), c("full", "clayton"))
  expect_length(out$warn, 0L)
  c100 <- .dyncop_control(list(split_threshold = dc_thr100))
  expect_identical(r(dc_rule_model(1000, 150, family = "clayton"), "auto", c100)$family, "clayton")
  # the message of an explicit "total" (and of n4 = 0) is still a message
  expect_message(.dyncop_rules(dc_rule_model(1000, 150, family = "clayton"), "total", ctl),
                 "uses the Gaussian serial copula")
  expect_message(.dyncop_rules(dc_rule_model(1000, 0, family = "clayton"), "auto", ctl),
                 "uses the Gaussian serial copula")
  expect_no_message(.dyncop_rules(dc_rule_model(1000, 150, family = "clayton"), "auto", ctl))
})

test_that("Model C 'auto' with a requested copula family: fitted panels of 150 x 4", {
  skip_on_cran()   # 4.4 s in CRAN mode
  # n4 = N = 150, one start.
  ctl1 <- list(mirror_start = FALSE, quad_check = FALSE)
  fitw <- function(d, ...) {
    w <- dc_warnings(f <- suppressMessages(
      panel_dyncop(y ~ x, d, id = "id", time = "time", n_starts = 1, seed = 1, ...)))
    list(f = f, w = w)
  }
  d <- panel_dyncop_sim(N = 150, T = 4, margin = "gaussian", seed = 11)
  # (a) the independence copula under the default: the model asked for
  # (-686.452485), and the likelihood-ratio test of serial
  # dependence against the default Gaussian fit (7.43; it was 0 by
  # construction when "auto" replaced the independence copula)
  qi <- fitw(d, margin = "gaussian", copula = "independence", control = ctl1)
  expect_length(qi$w, 0L)
  expect_identical(c(qi$f$split, qi$f$family), c("full", "independence"))
  expect_match(qi$f$split_rule, "auto -> full (independence copula: no split to identify): 150 of 150",
               fixed = TRUE)
  expect_true("log_sd_b" %in% names(coef(qi$f)))
  expect_false(any(grepl("^cop:", names(coef(qi$f)))))
  expect_equal(qi$f$loglik, -686.452485, tolerance = 1e-8)
  qg <- fitw(d, margin = "gaussian", control = ctl1)
  expect_identical(qg$f$split, "total")
  expect_equal(2 * (qg$f$loglik - qi$f$loglik), 7.43, tolerance = 1e-3)
  # the same fit as split = "full", which carries no warning for this copula
  qf <- fitw(d, margin = "gaussian", copula = "independence", split = "full", control = ctl1)
  expect_length(qf$w, 0L)
  expect_identical(coef(qf$f), coef(qi$f))
  # (b) another family: the Gaussian total form, with a warning (not a
  # message); split = "full" gives the Clayton fit
  # (-660.701186) with the warning of rule F4
  dcl <- panel_dyncop_sim(N = 150, T = 4, margin = "gaussian", copula = "clayton", seed = 12)
  qc <- fitw(dcl, margin = "gaussian", copula = "clayton", control = ctl1)
  expect_identical(c(qc$f$split, qc$f$family), c("total", "gaussian"))
  expect_equal(qc$f$loglik, -669.128205, tolerance = 1e-8)
  expect_length(qc$w, 1L)
  expect_match(qc$w, "the requested clayton copula was replaced", fixed = TRUE)
  expect_identical(qc$f$warnings, qc$w)
  expect_true(any(grepl("clayton copula was replaced by the Gaussian", qc$f$notes, fixed = TRUE)))
  qcf <- fitw(dcl, margin = "gaussian", copula = "clayton", split = "full", control = ctl1)
  expect_identical(qcf$f$family, "clayton")
  expect_equal(qcf$f$loglik, -660.701186, tolerance = 1e-8)
  expect_true(any(grepl("weakly identified, from 150 entities", qcf$w, fixed = TRUE)))
  expect_false(any(grepl("was replaced", qcf$w, fixed = TRUE)))
  skip_on_cran()   # the count margin: three fits of about five seconds each
  dp <- panel_dyncop_sim(N = 150, T = 4, margin = "poisson", seed = 21)
  qp <- fitw(dp, margin = "poisson", copula = "gaussian", control = ctl1)
  expect_identical(c(qp$f$split, qp$f$family), c("total", "independence"))
  expect_equal(qp$f$loglik, -706.1282, tolerance = 1e-6)
  expect_length(qp$w, 1L)
  expect_match(qp$w, "the requested gaussian serial copula was dropped", fixed = TRUE)
  qpf <- fitw(dp, margin = "poisson", copula = "gaussian", split = "full", control = ctl1)
  expect_identical(c(qpf$f$split, qpf$f$family), c("full", "gaussian"))
  expect_equal(qpf$f$loglik, -691.1905, tolerance = 1e-6)
  expect_true(any(grepl("weakly identified, from 150 entities", qpf$w, fixed = TRUE)))
  expect_equal(2 * (qpf$f$loglik - qp$f$loglik), 29.9, tolerance = 5e-3)
  # the independence copula with a count margin: the same model as the
  # total form, without a warning
  qpi <- fitw(dp, margin = "poisson", copula = "independence", control = ctl1)
  expect_length(qpi$w, 0L)
  expect_identical(c(qpi$f$split, qpi$f$family), c("full", "independence"))
  expect_equal(qpi$f$loglik, qp$f$loglik, tolerance = 1e-8)
  # four-wave entities: no note of n4 = 0
  expect_false(any(grepl("cannot be tested", qpi$f$notes, fixed = TRUE)))
})

test_that("Model C 'auto': fitted, three waves and the independence copula", {
  skip_on_cran()   # 1.5 s in CRAN mode
  # a Gaussian panel of
  # 150 entities with three waves (n4 = 0), one start. The independence fit
  # under "auto" is the fit of split = "full" and has the log-likelihood of
  # the default Gaussian total fit (-465.583548: the total and full forms are
  # equivalent when r1 >= 0),
  # so the likelihood ratio of the two default calls is 0 by identification.
  # The fit says so in a note: no warning, no message
  ctl1 <- list(mirror_start = FALSE, quad_check = FALSE)
  d <- panel_dyncop_sim(N = 150, T = 3, margin = "gaussian", seed = 31)
  fit3 <- function(...) panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                                     n_starts = 1, seed = 1, control = ctl1, ...)
  expect_no_message(w <- dc_warnings(fi <- fit3(copula = "independence")))
  expect_length(w, 0L)
  expect_length(fi$warnings, 0L)
  expect_identical(c(fi$split, fi$family), c("full", "independence"))
  expect_identical(fi$n4, 0L)
  expect_identical(fi$split_rule, paste0(
    "auto -> full (independence copula: no split to identify): 0 of 150 entities have four ",
    "or more waves (threshold: at least 200 and 10%)"))
  nt <- grep("rho = 0 is assumed and cannot be tested on this panel", fi$notes, fixed = TRUE,
             value = TRUE)
  expect_length(nt, 1L)
  expect_match(nt, "split = 'auto' with the independence copula and no entity of four or more waves",
               fixed = TRUE)
  expect_match(nt, "r1 is not negative", fixed = TRUE)
  expect_output(print(summary(fi)), "rho = 0 is assumed and cannot be tested")
  expect_true(fi$regular)
  expect_equal(fi$loglik, -465.583548, tolerance = 1e-8)
  # the default Gaussian fit: the total form, the same log-likelihood
  fg <- suppressMessages(fit3())
  expect_identical(c(fg$split, fg$family), c("total", "gaussian"))
  expect_lt(abs(fg$loglik - fi$loglik), 1e-5)
  expect_false(any(grepl("cannot be tested", fg$notes, fixed = TRUE)))
  # split = "full": the same fit, without the note (the note is of "auto")
  w <- dc_warnings(ff <- fit3(copula = "independence", split = "full"))
  expect_length(w, 0L)
  expect_identical(coef(ff), coef(fi))
  expect_identical(ff$loglik, fi$loglik)
  expect_identical(vcov(ff), vcov(fi))
  expect_false(any(grepl("cannot be tested", ff$notes, fixed = TRUE)))
  expect_identical(setdiff(fi$notes, ff$notes), nt)
  skip_on_cran()   # the count margin: two fits
  # a count margin: the same model as split = "total"; both say that the
  # split is assumed, the "auto" fit in its note for n4 = 0
  dp <- panel_dyncop_sim(N = 150, T = 3, margin = "poisson", seed = 51)
  fitp <- function(...) panel_dyncop(y ~ x, dp, id = "id", time = "time", margin = "poisson",
                                     copula = "independence", n_starts = 1, seed = 1,
                                     control = ctl1, ...)
  w <- dc_warnings(pa <- suppressMessages(fitp()))
  expect_length(w, 0L)
  expect_identical(c(pa$split, pa$family), c("full", "independence"))
  np <- grep("the split is assumed, not estimated", pa$notes, fixed = TRUE, value = TRUE)
  expect_length(np, 1L)
  expect_match(np, "rho = 0 is assumed and cannot be tested on this panel", fixed = TRUE)
  pt <- suppressMessages(fitp(split = "total"))
  expect_identical(pt$split, "total")
  expect_equal(pa$loglik, pt$loglik, tolerance = 1e-10)
  expect_true(any(grepl("the split is assumed, not estimated", pt$notes, fixed = TRUE)))
})
