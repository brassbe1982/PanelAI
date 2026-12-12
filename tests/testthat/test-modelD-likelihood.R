# Model D likelihood: the control enters Model B's likelihood as a
# continuous outcome of density one.

link_fams <- function() rbind(
  data.frame(family = "gaussian", par = c(-0.6, 0.5), rotation = 0),
  data.frame(family = "frank", par = c(-4, 6), rotation = 0),
  data.frame(family = "clayton", par = c(0.8, 3), rotation = c(0, 90)),
  data.frame(family = "gumbel", par = c(1.4, 2.5), rotation = c(0, 270)))

test_that("Model D: K = 1 rows equal Model B's (outcome, control) rows with density 1", {
  set.seed(1)
  n <- 40
  nu <- rnorm(n)
  eta <- rnorm(n)
  mc <- .mcop_margin("gaussian", nu, 0, sigma = 1)
  for (mg in c("probit", "poisson", "gaussian", "tobit")) {
    y <- switch(mg, probit = rbinom(n, 1, 0.5), poisson = rpois(n, 2),
                gaussian = rnorm(n), tobit = pmax(0, rnorm(n)))
    m <- .mcop_margin(mg, y, eta, sigma = 1.3)
    fg <- link_fams()
    for (i in seq_len(nrow(fg))) {
      cop <- .mcop_pair(fg$family[i], fg$par[i], fg$rotation[i])
      ref <- .cfcop_ref_ell1(m, nu, cop)
      b <- .mcop_logl2(cop, m, mc) - stats::dnorm(nu, log = TRUE)
      # tolerance: 1e-12 on the log scale for the h-function
      # differences of the general families (two code paths, each accurate to
      # a few ulps of the log); 1e-14 for the closed form below
      expect_lt(max(abs(ref - b)), 1e-12)
    }
  }
  # Gaussian link + probit: Phi(q (eta + rho nu) / sqrt(1 - rho^2))
  y <- rbinom(n, 1, 0.5)
  m <- .mcop_margin("probit", y, eta)
  rho <- 0.45
  ref <- .cfcop_ref_ell1(m, nu, .mcop_pair("gaussian", rho, 0))
  q <- 2 * y - 1
  cf <- stats::pnorm(q * (eta + rho * nu) / sqrt(1 - rho^2), log.p = TRUE)
  expect_lt(max(abs(ref - cf)), 1e-14)
})

test_that("Model D: K = 2 contributions, density factor and the trivariate normal closed form", {
  skip_if_not_installed("mvtnorm")
  set.seed(2)
  n <- 30
  nu <- rnorm(n)
  eta1 <- rnorm(n)
  eta2 <- rnorm(n)
  r1 <- 0.5
  r2 <- -0.3
  rt <- 0.35
  vine <- list(c12 = .mcop_pair("gaussian", r1, 0), c23 = .mcop_pair("gaussian", r2, 0),
               c13 = .mcop_pair("gaussian", rt, 0))
  mP <- .mcop_margin("gaussian", nu, 0, sigma = 1)
  mP1 <- mP
  mP1$logf <- rep(0, n)
  for (pat in list(c("probit", "probit"), c("gaussian", "probit"), c("probit", "gaussian"),
                   c("gaussian", "gaussian"))) {
    y1 <- if (pat[1] == "probit") rbinom(n, 1, 0.5) else rnorm(n)
    y2 <- if (pat[2] == "probit") rbinom(n, 1, 0.5) else rnorm(n)
    mA <- .mcop_margin(pat[1], y1, eta1, sigma = 1)
    mB <- .mcop_margin(pat[2], y2, eta2, sigma = 1)
    l3 <- .mcop_logl3(vine, mA, mB, mP)
    # density factor: B's continuous-pivot contribution with f_P = 1
    expect_lt(max(abs((l3 - stats::dnorm(nu, log = TRUE)) - .mcop_logl3(vine, mA, mB, mP1))),
              1e-12)
    # closed form: (eps1, eps2) | nu bivariate normal
    s1 <- sqrt(1 - r1^2)
    s2 <- sqrt(1 - r2^2)
    cf <- vapply(seq_len(n), function(i) {
      m1 <- r1 * nu[i]
      m2 <- r2 * nu[i]
      if (all(pat == "probit")) {
        q1 <- 2 * y1[i] - 1
        q2 <- 2 * y2[i] - 1
        a <- q1 * (eta1[i] + m1) / s1
        b <- q2 * (eta2[i] + m2) / s2
        log(mvtnorm::pmvnorm(upper = c(a, b), corr = matrix(c(1, q1 * q2 * rt, q1 * q2 * rt, 1), 2),
                             algorithm = mvtnorm::TVPACK(abseps = 1e-15))[1])
      } else if (all(pat == "gaussian")) {
        e1 <- y1[i] - eta1[i]
        e2 <- y2[i] - eta2[i]
        S <- matrix(c(s1^2, rt * s1 * s2, rt * s1 * s2, s2^2), 2)
        mvtnorm::dmvnorm(c(e1, e2), c(m1, m2), S, log = TRUE)
      } else {
        # one continuous (c), one discrete (d)
        ic <- if (pat[1] == "gaussian") 1 else 2
        ec <- if (ic == 1) y1[i] - eta1[i] else y2[i] - eta2[i]
        mc_ <- if (ic == 1) m1 else m2
        sc_ <- if (ic == 1) s1 else s2
        zc <- (ec - mc_) / sc_
        etd <- if (ic == 1) eta2[i] else eta1[i]
        md <- if (ic == 1) m2 else m1
        sd_ <- if (ic == 1) s2 else s1
        yd <- if (ic == 1) y2[i] else y1[i]
        p1 <- stats::pnorm((etd + md + sd_ * rt * zc) / (sd_ * sqrt(1 - rt^2)))
        stats::dnorm(ec, mc_, sc_, log = TRUE) + log(if (yd == 1) p1 else 1 - p1)
      }
    }, 0)
    expect_lt(max(abs(l3 - stats::dnorm(nu, log = TRUE) - cf)), 1e-10)
  }
})

test_that("Model D: the control integrates out to the margin", {
  gl <- .mcop_gauss_legendre(64L)
  v <- (gl$x + 1) / 2
  w <- gl$w / 2
  # Quadrature: the 64-node Gauss-Legendre rule on (0, 1) reaches
  # only about 1e-6 for these integrands (h(u | v) has unbounded derivatives
  # at v = 0, 1), so the 1e-12 check uses the composite rule of Model B's
  # pivot integrals on the normal-score scale, nu = qnorm(v) (16 nodes on
  # panels of width 0.25 on [-6, 6], tails to 8.3; .mcop_vgrid()); the plain
  # 64-node rule is checked at 1e-6 below.
  vg <- .mcop_vgrid(0.25, 6)
  set.seed(3)
  n <- 6
  eta <- rnorm(n)
  for (mg in c("probit", "poisson", "oprobit", "gaussian")) {
    y <- switch(mg, probit = rbinom(n, 1, 0.5), poisson = rpois(n, 2),
                oprobit = sample(1:4, n, TRUE), gaussian = rnorm(n))
    m <- .mcop_margin(mg, y, eta, sigma = 1.1, kappa = c(-0.5, 0.2, 1))
    target <- exp(.mcop_margin_logdens(m))
    fg <- link_fams()
    for (i in seq_len(nrow(fg))) {
      cop <- .mcop_pair(fg$family[i], fg$par[i], fg$rotation[i])
      val <- vapply(seq_len(n), function(r) {
        mr <- .mcop_margin_sub(m, rep(r, length(vg$z)))
        sum(exp(.cfcop_ref_ell1(mr, vg$z, cop)) * vg$w)
      }, 0)
      expect_lt(max(abs(val - target) / pmax(target, 1e-3)), 1e-10)
    }
  }
  # the plain 64-node rule on (0, 1), Gaussian link (smooth integrand)
  m <- .mcop_margin("probit", c(0, 1), c(0.2, -0.4))
  cop <- .mcop_pair("gaussian", 0.5, 0)
  val <- vapply(1:2, function(r) sum(exp(.cfcop_ref_ell1(.mcop_margin_sub(m, rep(r, 64)),
                                                          stats::qnorm(v), cop)) * w), 0)
  expect_lt(max(abs(val - exp(m$logp))), 1e-5)
  # K = 2: the integral of G equals the structural joint probability (the
  # vine with the pivot cell (0, 1], rule D)
  vine <- list(c12 = .mcop_pair("clayton", 1.2, 0), c23 = .mcop_pair("gumbel", 1.5, 0),
               c13 = .mcop_pair("frank", 3, 0))
  mA <- .mcop_margin("probit", c(1, 0, 1), c(0.3, -0.2, 0.1))
  mB <- .mcop_margin("poisson", c(0, 2, 1), c(0.1, 0.5, -0.3))
  anyP <- .mcop_margin("gaussian", rep(0, 3), 0, sigma = 1)
  lo <- .mcop_ua(rep(-Inf, 3), rep(0, 3), z = rep(-Inf, 3), flag = rep(1L, 3))
  up <- .mcop_ua(rep(0, 3), rep(-Inf, 3), z = rep(Inf, 3), flag = rep(2L, 3))
  mPany <- list(cont = rep(FALSE, 3), lo = lo, up = up, logf = rep(NA_real_, 3), logp = rep(0, 3))
  str <- exp(.mcop_logl3(vine, mA, mB, mPany))
  intG <- vapply(1:3, function(r) {
    rr <- rep(r, length(vg$z))
    mP1 <- .mcop_margin("gaussian", vg$z, 0, sigma = 1)
    mP1$logf <- rep(0, length(vg$z))
    sum(exp(.mcop_logl3(vine, .mcop_margin_sub(mA, rr), .mcop_margin_sub(mB, rr), mP1)) * vg$w)
  }, 0)
  expect_lt(max(abs(intG - str)), 1e-10)
})

test_that("Model D: an independence link gives Model B's likelihood", {
  d <- panel_cfcop_sim(N = 30, T = 3, margins = "probit", seed = 4)
  s <- cf_setup(d, "probit")
  jm <- s$mods$jm
  p <- cf_par(jm)
  p["cop12:z_rho"] <- 0
  l1 <- .mcop_loglik(p, jm) - as.vector(rowsum(dnorm(s$prep$nu, log = TRUE), s$prep$g))
  uni <- s$mods$uni[[1L]]
  pu <- p[uni$layout$name]
  l0 <- .mcop_loglik(pu, uni)
  expect_lt(max(abs(l1 - l0)), 1e-10)
  # K = 2: the vine with independent links is Model B's K = 2 model with the
  # period copula C_theta
  d2 <- panel_cfcop_sim(N = 25, T = 3, margins = c("probit", "gaussian"), seed = 5)
  s2 <- cf_setup(d2, c("probit", "gaussian"), copula = "frank")
  jm2 <- s2$mods$jm
  p2 <- cf_par(jm2, rho = 0.2, cop = 0.4)
  p2[jm2$layout$pair %in% c("tree1a", "tree1b") & jm2$layout$block == "cop"] <- 0
  # Gaussian links at rho = 0 are the independence copula
  l1 <- .mcop_loglik(p2, jm2) - as.vector(rowsum(dnorm(s2$prep$nu, log = TRUE), s2$prep$g))
  b2 <- .mcop_model(s2$prep$Y, .cfcop_Wsc(s2$prep), s2$prep$g, c("probit", "gaussian"),
                    copula = "frank", re = "correlated")
  pb <- setNames(numeric(nrow(b2$layout)), b2$layout$name)
  pb[intersect(names(pb), names(p2))] <- p2[intersect(names(pb), names(p2))]
  pb["cop12:theta"] <- p2["cop12.3:theta"]
  l0 <- .mcop_loglik(pb, b2)
  expect_lt(max(abs(l1 - l0)), 1e-8)
})

test_that("Model D: compiled likelihood against the R reference; analytic gradient", {
  for (mg in c("probit", "poisson", "gaussian", "oprobit")) {
    d <- panel_cfcop_sim(N = 25, T = 3, margins = mg, seed = 6)
    s <- cf_setup(d, mg)
    jm <- s$mods$jm
    p <- cf_par(jm)
    ll <- .mcop_loglik(p, jm, gradient = TRUE)
    ad <- attr(ll, "adapt")
    lphi <- as.vector(rowsum(dnorm(s$prep$nu, log = TRUE), s$prep$g))
    ref <- .cfcop_ref_loglik1(p, jm, ad)
    expect_lt(max(abs((ll - lphi) - ref)), 1e-10)
    lr <- .mcop_loglik(p, jm, adapt = ad, engine = "R")
    expect_lt(max(abs(ll - lr)), 1e-10)
    skip_if_not_installed("numDeriv")
    free <- !(names(p) %in% names(.cfcop_fixed_ctrl(jm)))
    f <- function(q) { pp <- p; pp[free] <- q; sum(.mcop_loglik(pp, jm, adapt = ad)) }
    num <- numDeriv::grad(f, p[free])
    ana <- attr(ll, "gradient")[free]
    expect_lt(max(abs(ana - num) / pmax(1, abs(ana))), 1e-6)
  }
})
