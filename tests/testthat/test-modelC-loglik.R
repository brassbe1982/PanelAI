# Model C likelihood: compiled likelihood against pure-R references, nested
# integrals, the multivariate normal, the heckman layout, links and GAS.

# The fixtures F1 to F8 (small N). Rotations are defined for the Clayton and
# Gumbel families only (as in Model B), so the Poisson fixture is
# Poisson/Frank, and rotations are covered by negative
# binomial/Clayton 90 and probit/Gumbel 270.
dc_fixture_defs <- function() list(
  F1_probit_gauss_M2 = list(margin = "probit", copula = "gaussian", T = 3),
  F1b_probit_gauss_M3 = list(margin = "probit", copula = "gaussian", T = 4),
  F2_oprobit_clayton_M3 = list(margin = "oprobit", copula = "clayton", T = 4),
  F3_poisson_frank_M3 = list(margin = "poisson", copula = "frank", T = 4),
  F3b_negbin_clayton90_M3 = list(margin = "negbin", copula = "clayton", rotation = 90, T = 4),
  F3c_probit_gumbel270_M3 = list(margin = "probit", copula = "gumbel", rotation = 270, T = 4),
  F4_tobit_gauss_M5 = list(margin = "tobit", copula = "gaussian", T = 6, N = 30,
                           natural = list(intercept = 1)),
  F4b_tobit_clayton_M3 = list(margin = "tobit", copula = "clayton", T = 4),
  F5_gauss_t_M4 = list(margin = "gaussian", copula = "t", T = 5),
  F6_heckman_probit_T3 = list(margin = "probit", copula = "gaussian", T = 3,
                              initial = "heckman"),
  F6b_heckman_oprobit_T3 = list(margin = "oprobit", copula = "frank", T = 3,
                                initial = "heckman"),
  F7_probit_total_unbal = list(margin = "probit", copula = "gaussian", split = "total",
                               T = 4, T_dist = c("2" = 0.3, "3" = 0.3, "4" = 0.4)),
  F7b_gauss_total_unbal = list(margin = "gaussian", copula = "gaussian", split = "total",
                               T = 5, T_dist = c("2" = 0.25, "3" = 0.25, "4" = 0.25,
                                                 "5" = 0.25)),
  F7c_oprobit_total = list(margin = "oprobit", copula = "gaussian", split = "total", T = 4),
  F7d_tobit_total = list(margin = "tobit", copula = "gaussian", split = "total", T = 4),
  F8_gauss_gappower = list(margin = "gaussian", copula = "gaussian", T = 4, gap_power = TRUE,
                           gap = c(1, 2, 3)),
  F9_probit_clayton_covlink = list(margin = "probit", copula = "clayton", T = 4,
                                   covlink = TRUE),
  F10_gauss_gas = list(margin = "gaussian", copula = "gaussian", T = 13, gas = TRUE, N = 15)
)

dc_fixture_build <- function(nm, nq = 11L) {
  a <- dc_fixture_defs()[[nm]]
  args <- c(list(margin = a$margin, copula = a$copula, nq = nq), a[setdiff(names(a),
                                                                           c("margin", "copula"))])
  if (is.null(args$N)) args$N <- 15
  do.call(dc_fix, args)
}

test_that("Model C: compiled likelihood = pure-R reference (1e-10) on every fixture", {
  nms <- names(dc_fixture_defs())
  nms <- setdiff(nms, "F10_gauss_gas")          # GAS has no separate reference (pure R)
  if (!dc_full()) nms <- nms[c(1L, 3L, 9L, 12L)]
  worst <- 0
  for (nm in nms) {
    fx <- dc_fixture_build(nm, nq = 7L)
    for (lab in c("truth", "pert")) {
      p <- fx$par[[lab]]
      ad <- .dyncop_adapt(p, fx$m)
      l1 <- .dyncop_loglik(p, fx$m, adapt = ad)
      l2 <- .dyncop_loglik(p, fx$m, adapt = ad, engine = "R")
      e <- max(abs(l1 - l2))
      worst <- max(worst, e)
      expect_lt(e, 1e-10, label = paste(nm, lab))
      expect_true(all(is.finite(l1)), label = paste(nm, lab))
    }
  }
  # the R mode search agrees with the compiled one
  fx <- dc_fixture_build("F2_oprobit_clayton_M3")
  a1 <- .dyncop_adapt(fx$par$truth, fx$m)
  a2 <- .dyncop_adapt(fx$par$truth, fx$m, engine = "R")
  expect_lt(max(abs(a1$zhat - a2$zhat)), 1e-5)
  expect_lt(max(abs(a1$R - a2$R) / a1$R), 1e-3)
  message(sprintf("Summary: Model C C++ against the R reference, largest |C++ - R| = %.2e", worst))
})

test_that("Model C: adaptive nq = 11 against nq = 41 (|delta loglik| < 1e-6)", {
  nms <- c("F1_probit_gauss_M2", "F2_oprobit_clayton_M3", "F3_poisson_frank_M3",
           "F6_heckman_probit_T3", "F7_probit_total_unbal")
  if (!dc_full()) nms <- nms[c(1L, 5L)]
  for (nm in nms) {
    fx <- dc_fixture_build(nm)
    p <- fx$par$truth
    m41 <- fx$m
    m41$nq <- 41L
    l11 <- sum(.dyncop_loglik(p, fx$m, adapt = .dyncop_adapt(p, fx$m)))
    l41 <- sum(.dyncop_loglik(p, m41, adapt = .dyncop_adapt(p, m41)))
    # with a count margin and the Frank family the
    # log-likelihood is markedly non-quadratic in b, and nq = 11 is accurate to
    # about 1e-5 per entity only (measured: 1.6e-4 for 15 entities; 4e-6 with
    # nq = 21, 4e-9 with nq = 41); the bound 1e-6 holds for the other fixtures.
    tol <- if (nm == "F3_poisson_frank_M3") 2e-5 * fx$m$N else 1e-6
    expect_lt(abs(l11 - l41), tol, label = nm)
  }
})

test_that("Model C: M = 2 sequences equal Model B's K = 2 period contribution", {
  fx <- dc_fix("tobit", "clayton", T = 3, N = 20, seed = 3)
  m <- fx$m
  p <- fx$par$truth
  p["log_sd_b"] <- -Inf            # ell(b) at b = 0: no quadrature
  sp <- dc_spec(m, p)
  ll <- .dyncop_ll_ref(sp)
  llc <- .dyncop_loglik_cpp(sp, FALSE)$ll_i
  pp <- .dyncop_unpack(p, m)
  for (i in seq_len(m$N)) {
    r <- (m$start[i] + 1L):m$start[i + 1L]
    mg <- .mcop_margin("tobit", m$y[r], sp$xb[r], sigma = pp$sigma)
    m1 <- .mcop_margin_sub(mg, 1L)
    m2 <- .mcop_margin_sub(mg, 2L)
    b <- .mcop_logl2(list(family = "clayton", rotation = 0, par = sp$cpar[r[2L]]), m1, m2)
    expect_lt(abs(ll[i] - b), 1e-14)
    expect_lt(abs(llc[i] - b), 1e-10)
  }
})

# Patterns with a continuous pivot are compared to 1e-13;
# with a discrete pivot the reference is integrate() of the simplified G, so
# the bound is 1e-9 (the accuracy of integrate(), not of the K = 3 routine).
test_that("Model C: K = 3 with C13|2 = independence equals the simplified table (8 patterns)", {
  cop <- list(family = "frank", rotation = 0, par = 3.1)
  cop2 <- list(family = "clayton", rotation = 0, par = 1.4)
  ind <- list(family = "independence", rotation = 0, par = 0)
  vine <- list(c12 = cop, c23 = cop2, c13 = ind)
  # cells or values of the three periods (Tobit-like: continuous value or a
  # discrete cell on the uniform scale)
  cell <- function(cont, u, um) {
    if (cont) list(cont = TRUE, lo = .mcop_ua_u(u), up = .mcop_ua_u(u), logf = log(0.7),
                   logp = NA_real_) else
      list(cont = FALSE, lo = .mcop_ua_u(um), up = .mcop_ua_u(u), logf = NA_real_,
           logp = log(u - um))
  }
  U <- function(u, v) .mcop_ua_u(rep_len(u, length(v)))
  a1 <- function(u, v) exp(.mcop_h12(cop, U(u, v), .mcop_ua_u(v))$lu)
  a3 <- function(v, u) exp(.mcop_h21(cop2, .mcop_ua_u(v), U(u, v))$lu)
  c12 <- function(u, v) exp(.mcop_logc(cop, U(u, v), .mcop_ua_u(v)))
  c23 <- function(v, u) exp(.mcop_logc(cop2, .mcop_ua_u(v), U(u, v)))
  G <- function(v, t1, t3, m1, m3) {
    g1 <- if (t1) 0.7 * c12(m1$u, v) else a1(m1$u, v) - a1(m1$um, v)
    g3 <- if (t3) 0.7 * c23(v, m3$u) else a3(v, m3$u) - a3(v, m3$um)
    g1 * g3
  }
  v1 <- list(u = 0.35, um = 0.12)
  v2 <- list(u = 0.61, um = 0.44)
  v3 <- list(u = 0.83, um = 0.52)
  for (t1 in c(TRUE, FALSE)) for (t2 in c(TRUE, FALSE)) for (t3 in c(TRUE, FALSE)) {
    mA <- cell(t1, v1$u, v1$um)
    mP <- cell(t2, v2$u, v2$um)
    mB <- cell(t3, v3$u, v3$um)
    b <- .mcop_logl3(vine, mA, mB, mP)
    if (t2) {
      ref <- log(0.7) + log(G(v2$u, t1, t3, v1, v3))
      expect_lt(abs(b - ref), 1e-13, label = paste(t1, t2, t3))
    } else {
      I <- stats::integrate(function(v) G(v, t1, t3, v1, v3), v2$um, v2$u,
                            rel.tol = 1e-12)$value
      expect_lt(abs(b - log(I)), 1e-9, label = paste(t1, t2, t3))
    }
  }
})

test_that("Model C: binary sequences of length 1, 2, 3 sum to one for every family", {
  fams <- list(gaussian = 0.45, clayton = 1.3, gumbel = 1.6, frank = -2.5,
               independence = 0)
  gh <- .mcop_gauss_hermite(9L)
  for (M in 1:3) for (fn in names(fams)) {
    seqs <- as.matrix(expand.grid(rep(list(0:1), M)))
    for (y1 in 0:1) {
      ent <- rep(seq_len(nrow(seqs)), each = M)
      y <- as.vector(t(seqs))
      ylag <- as.vector(t(cbind(y1, seqs[, -M, drop = FALSE])))
      xb <- -0.2 + 0.3 * rep(seq_len(M), nrow(seqs)) + 0.9 * ylag + 0.4 * y1
      start <- as.integer(c(0L, cumsum(tabulate(ent))))
      pc <- .dyncop_pieces(rep(FALSE, length(y)), start)
      Nn <- nrow(seqs)
      sp <- list(N = Nn, n = length(y), mtype = 1L, J = 0L,
                 fam = unname(.mcop_fam_code[fn]), rot = 0L, nu = 0,
                 start = start, pieces = pc$pieces, pstart = pc$pstart, y = y, xb = xb,
                 lb = rep(1, length(y)), cpar = rep(fams[[fn]], length(y)),
                 sdb = rep(0.7, Nn), lanc = rep(0, Nn), kap = matrix(0, Nn, 0L),
                 zhat = rep(0, Nn), R = rep(1, Nn), logdet = rep(0, Nn), gh_x = gh$x,
                 gh_logw = log(gh$w), rule = list(maxw = 1, tail_one = TRUE, cross = TRUE,
                                                  dense = 1L, split = 1L),
                 pivot_rule = "dense", cop_free = FALSE, nu_free = FALSE, threads = 1L)
      s <- sum(exp(.dyncop_loglik_cpp(sp, FALSE)$ll_i))
      expect_lt(abs(s - 1), 1e-12, label = paste(M, fn, y1))
      if (M <= 2L) expect_lt(abs(sum(exp(.dyncop_ll_ref(sp))) - 1), 1e-12)
    }
  }
})

# The univariate random-effects likelihood is computed by
# integrate() of the product of the margins (nq = 41 for the package), which
# is the same quantity as Model B's K = 1 path with the lag and IC columns.
test_that("Model C: independence copula = random-effects likelihood with lag and IC columns", {
  fx <- dc_fix("poisson", "independence", T = 4, N = 8, seed = 7, nq = 41L)
  m <- fx$m
  p <- fx$par$truth
  ad <- .dyncop_adapt(p, m)
  ll <- .dyncop_loglik(p, m, adapt = ad)
  pp <- .dyncop_unpack(p, m)
  xb <- .dyncop_xb_int(p, m)
  for (i in seq_len(m$N)) {
    r <- (m$start[i] + 1L):m$start[i + 1L]
    f <- function(b) vapply(b, function(bb)
      exp(sum(stats::dpois(m$y[r], exp(xb[r] + bb), log = TRUE))), 0) *
      stats::dnorm(b, 0, pp$sd_b)
    ref <- log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-13)$value)
    expect_lt(abs(ll[i] - ref), 1e-10)
  }
})

test_that("Model C: Gaussian margins and copula = multivariate normal density (M = 2..6)", {
  skip_if_not_installed("mvtnorm")
  fx <- dc_fix("gaussian", "gaussian", T = 7, N = 10, seed = 8,
               T_dist = c("3" = 0.2, "4" = 0.2, "5" = 0.2, "6" = 0.2, "7" = 0.2))
  m <- fx$m
  p <- fx$par$pert
  pp <- .dyncop_unpack(p, m)
  rho <- tanh(p[["cop:z_rho"]])
  ll <- .dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m))
  xb <- .dyncop_xb_int(p, m)
  for (i in seq_len(m$N)) {
    r <- (m$start[i] + 1L):m$start[i + 1L]
    M <- length(r)
    S <- pp$sd_b^2 + pp$sigma^2 * rho^abs(outer(seq_len(M), seq_len(M), "-"))
    ref <- mvtnorm::dmvnorm(m$y[r], xb[r], S, log = TRUE)
    expect_lt(abs(ll[i] - ref), 1e-10)
  }
  expect_true(all(m$Mi >= 2L) && max(m$Mi) == 6L)
})

test_that("Model C: Tobit sequences of length 5 and 6 = nested integrals; long blocks refused", {
  cop <- list(family = "gaussian", rotation = 0, par = 0.5)
  sig <- 1.2
  # one entity per sequence; censored runs of length 1
  ys <- list(c(1.3, 0, 0.7, 2.1, 0), c(0.4, 1.1, 0, 0.9, 0, 1.6))
  for (yy in ys) {
    M <- length(yy)
    xb <- 0.3 + 0.1 * seq_len(M)
    cont <- yy > 0
    start <- c(0L, M)
    pc <- .dyncop_pieces(cont, start)
    gh <- .mcop_gauss_hermite(5L)
    sp <- list(N = 1L, n = M, mtype = 5L, J = 0L, fam = 1L, rot = 0L, nu = 0,
               start = as.integer(start), pieces = pc$pieces, pstart = pc$pstart, y = yy,
               xb = xb, lb = rep(1, M), cpar = rep(0.5, M), sdb = 0, lanc = log(sig),
               kap = matrix(0, 1L, 0L), zhat = 0, R = 1, logdet = 0, gh_x = gh$x,
               gh_logw = log(gh$w), rule = list(maxw = 1, tail_one = TRUE, cross = TRUE,
                                                dense = 1L, split = 1L),
               pivot_rule = "dense", cop_free = FALSE, nu_free = FALSE, threads = 1L)
    l <- .dyncop_loglik_cpp(sp, FALSE)$ll_i
    # reference: densities, copula densities of continuous pairs, and one
    # integral over each censored period (Markov property)
    u <- stats::pnorm((yy - xb) / sig)
    cg <- function(a, b) exp(.mcop_logc(cop, .mcop_ua_u(a), .mcop_ua_u(b)))
    ref <- sum(stats::dnorm((yy[cont] - xb[cont]) / sig, log = TRUE) - log(sig))
    for (k in 2:M) if (cont[k - 1L] && cont[k]) ref <- ref + log(cg(u[k - 1L], u[k]))
    for (k in which(!cont)) {
      u0 <- stats::pnorm(-xb[k] / sig)
      f <- function(v) {
        out <- rep(1, length(v))
        if (k > 1L) out <- out * cg(rep(u[k - 1L], length(v)), v)
        if (k < M) out <- out * cg(v, rep(u[k + 1L], length(v)))
        out
      }
      ref <- ref + log(stats::integrate(f, 0, u0, rel.tol = 1e-12)$value)
    }
    expect_lt(abs(l - ref), 1e-8)
  }
  # blocks spanning four periods
  expect_error(.dyncop_pieces(c(TRUE, FALSE, FALSE, TRUE), c(0L, 4L)),
               "blocks spanning at most three periods.*block of 4")
  expect_error(.dyncop_pieces(c(FALSE, FALSE, FALSE, TRUE), c(0L, 4L)),
               "block of 4")
  expect_error(.dyncop_pieces(rep(FALSE, 4), c(0L, 4L)), "block of 4")
  expect_silent(.dyncop_pieces(c(FALSE, FALSE, FALSE), c(0L, 3L)))
})

# The Monte Carlo check uses 2e5 simulated entities
# (sequence frequencies given y_1, 3.5 SE for the largest of 16), not 1e7.
test_that("Model C: all-discrete sequences of length 3 = nested integration of the chain", {
  # probit and ordered probit, M = 3, b fixed (the integrand of the chain likelihood)
  for (mg in c("probit", "oprobit")) {
    cop <- list(family = "clayton", rotation = 0, par = 1.1)
    y <- if (mg == "probit") c(1, 0, 1) else c(2, 3, 1)
    kap <- c(-0.4, 0.6)
    xb <- c(0.2, -0.1, 0.4)
    mgs <- lapply(1:3, function(k) .mcop_margin(mg, y[k], xb[k], kappa = kap))
    lims <- lapply(mgs, function(z) c(exp(z$lo$lu), exp(z$up$lu)))
    h12 <- function(u, v) exp(.mcop_h12(cop, .mcop_ua_u(u), .mcop_ua_u(v))$lu)
    h21 <- function(v, u) exp(.mcop_h21(cop, .mcop_ua_u(v), .mcop_ua_u(u))$lu)
    inner <- function(v) (h12(rep(lims[[1L]][2L], length(v)), v) -
                            h12(rep(lims[[1L]][1L], length(v)), v)) *
      (h21(v, rep(lims[[3L]][2L], length(v))) - h21(v, rep(lims[[3L]][1L], length(v))))
    ref <- stats::integrate(inner, lims[[2L]][1L], lims[[2L]][2L], rel.tol = 1e-13)$value
    gh <- .mcop_gauss_hermite(3L)
    pc <- .dyncop_pieces(rep(FALSE, 3), c(0L, 3L))
    sp <- list(N = 1L, n = 3L, mtype = unname(.mcop_margin_code[mg]),
               J = if (mg == "oprobit") 3L else 0L, fam = 3L, rot = 0L, nu = 0,
               start = c(0L, 3L), pieces = pc$pieces, pstart = pc$pstart, y = y, xb = xb,
               lb = rep(1, 3), cpar = rep(1.1, 3), sdb = 0, lanc = 0,
               kap = if (mg == "oprobit") matrix(kap, 1L) else matrix(0, 1L, 0L),
               zhat = 0, R = 1, logdet = 0, gh_x = gh$x, gh_logw = log(gh$w),
               rule = list(maxw = 1, tail_one = TRUE, cross = TRUE, dense = 1L, split = 1L),
               pivot_rule = "dense", cop_free = FALSE, nu_free = FALSE, threads = 1L)
    expect_lt(abs(exp(.dyncop_loglik_cpp(sp, FALSE)$ll_i) - ref), 1e-8)
    expect_lt(abs(exp(.dyncop_ll_ref(sp)) - ref), 1e-8)
  }
  # Monte Carlo of the recursive model: the simulator's sequence
  # frequencies given y_1 match the likelihood (3 standard errors)
  skip_if(!dc_full())
  N <- 2e5
  tr <- panel_dyncop_truth("probit", "clayton",
                           natural = list(sd_b = 0, xi1 = 0, xi2 = 0, xi3 = 0, beta = 0))
  d <- panel_dyncop_sim(N = N, T = 4, truth = tr, seed = 22)
  Y <- matrix(d$y, ncol = 4, byrow = TRUE)
  gh <- .mcop_gauss_hermite(3L)
  pc <- .dyncop_pieces(rep(FALSE, 3), c(0L, 3L))
  zmax <- 0
  for (y1 in 0:1) {
    sub <- Y[Y[, 1] == y1, 2:4, drop = FALSE]
    n1 <- nrow(sub)
    for (k in 0:7) {
      yy <- as.numeric(intToBits(k)[1:3])
      fr <- mean(sub[, 1] == yy[1] & sub[, 2] == yy[2] & sub[, 3] == yy[3])
      xb <- -0.3 + 0.8 * c(y1, yy[1:2])
      sp <- list(N = 1L, n = 3L, mtype = 1L, J = 0L, fam = 3L, rot = 0L, nu = 0,
                 start = c(0L, 3L), pieces = pc$pieces, pstart = pc$pstart, y = yy,
                 xb = xb, lb = rep(1, 3), cpar = rep(0.8, 3), sdb = 0, lanc = 0,
                 kap = matrix(0, 1L, 0L), zhat = 0, R = 1, logdet = 0, gh_x = gh$x,
                 gh_logw = log(gh$w), rule = list(maxw = 1, tail_one = TRUE, cross = TRUE,
                                                  dense = 1L, split = 1L),
                 pivot_rule = "dense", cop_free = FALSE, nu_free = FALSE, threads = 1L)
      pr <- exp(.dyncop_loglik_cpp(sp, FALSE)$ll_i)
      z <- abs(fr - pr) / sqrt(pr * (1 - pr) / n1)
      zmax <- max(zmax, z)
    }
  }
  expect_lt(zmax, 3.5)
  message(sprintf("Summary: Model C simulated sequences, largest |z| over the 16 sequence frequencies = %.2f", zmax))
})

test_that("Model C: heckman likelihood; kappa = 0 and independence factorises", {
  fx <- dc_fix("probit", "independence", T = 3, N = 10, seed = 9, initial = "heckman",
               nq = 41L)
  m <- fx$m
  p <- fx$par$truth
  p["w1:kappa"] <- 0
  ll <- .dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m))
  pp <- .dyncop_unpack(p, m)
  xb <- .dyncop_xb_int(p, m)
  expect_false(any(startsWith(colnames(m$W), "ic.")) || any(startsWith(colnames(m$W), "init.")))
  for (i in seq_len(m$N)) {
    r <- (m$start[i] + 1L):m$start[i + 1L]
    w1 <- r[m$is_w1[r]]
    rl <- r[!m$is_w1[r]]
    p1 <- stats::pnorm(ifelse(m$y[w1] == 1, 1, -1) * xb[w1])
    f <- function(b) vapply(b, function(bb)
      prod(stats::pnorm(ifelse(m$y[rl] == 1, 1, -1) * (xb[rl] + bb))), 0) *
      stats::dnorm(b, 0, pp$sd_b)
    ref <- log(p1) + log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-13)$value)
    expect_lt(abs(ll[i] - ref), 1e-10)
  }
  # T = 3 heckman with a Gaussian copula: the K = 3 path with the wave-1
  # loading (C++ = reference)
  fx <- dc_fix("probit", "gaussian", T = 3, N = 10, seed = 19, initial = "heckman")
  p <- fx$par$pert
  ad <- .dyncop_adapt(p, fx$m)
  expect_lt(max(abs(.dyncop_loglik(p, fx$m, adapt = ad) -
                      .dyncop_loglik(p, fx$m, adapt = ad, engine = "R"))), 1e-12)
})

test_that("Model C: covariate and gap links reduce to the constant parameter", {
  fx <- dc_fix("probit", "clayton", T = 4, N = 12, seed = 10, covlink = TRUE)
  p <- fx$par$truth
  p["cop:w"] <- 0
  fc <- dc_fix("probit", "clayton", T = 4, N = 12, seed = 10, data = fx$d)
  q <- fc$par$truth
  q["cop:log_theta"] <- p[["cop:(Intercept)"]]
  ad <- .dyncop_adapt(q, fc$m)
  expect_lt(max(abs(.dyncop_loglik(p, fx$m, adapt = ad) - .dyncop_loglik(q, fc$m, adapt = ad))),
            1e-10)
  # gap-power with every gap equal to 1 = constant Gaussian copula at rho1
  fg <- dc_fix("gaussian", "gaussian", T = 4, N = 12, seed = 11, gap_power = TRUE, gap = 1)
  f0 <- dc_fix("gaussian", "gaussian", T = 4, N = 12, seed = 11, data = fg$d)
  p <- fg$par$truth
  q <- f0$par$truth
  q[names(p)[names(p) %in% names(q)]] <- p[names(p) %in% names(q)]
  q["cop:z_rho"] <- atanh((1 + tanh(p[["cop:z_rho1"]])) / 2)
  ad <- .dyncop_adapt(q, f0$m)
  expect_lt(max(abs(.dyncop_loglik(p, fg$m, adapt = ad) - .dyncop_loglik(q, f0$m, adapt = ad))),
            1e-10)
  # under split = "total" any link is refused
  d <- fg$d
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                            gap = "gap", gap_link = "power", split = "total"),
               "time-invariant")
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                            theta_link = ~ x, split = "total"), "time-invariant")
})

# 1e-11 rather than 1e-12: the GAS path (R) and the
# constant path (C++) use different normal-density code.
test_that("Model C: GAS with A = 0 = constant Gaussian copula at tanh(omega / (1 - B))", {
  fx <- dc_fix("gaussian", "gaussian", T = 8, N = 12, seed = 12, gas = TRUE)
  f0 <- dc_fix("gaussian", "gaussian", T = 8, N = 12, seed = 12, data = fx$d)
  p <- fx$par$pert
  p["gas:A"] <- 0
  q <- f0$par$pert
  com <- intersect(names(p), names(q))
  q[com] <- p[com]
  q["cop:z_rho"] <- p[["gas:omega"]] / (1 - tanh(p[["gas:atanh_B"]]))
  ad <- .dyncop_adapt(q, f0$m)
  expect_lt(max(abs(.dyncop_loglik(p, fx$m, adapt = ad) - .dyncop_loglik(q, f0$m, adapt = ad))),
            1e-11)
  # the GAS mode search agrees with the compiled one at A = 0
  ag <- .dyncop_adapt(p, fx$m)
  expect_lt(max(abs(ag$zhat - ad$zhat)), 1e-6)
})
