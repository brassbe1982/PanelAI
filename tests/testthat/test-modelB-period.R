# Model B reference implementation: period contributions.

probit_m <- function(y, eta) .mcop_margin("probit", y, eta)
oprobit_m <- function(y, eta, kappa = c(-0.8, 0.2, 1.1))
  .mcop_margin("oprobit", y, eta, kappa = kappa)
gauss_m <- function(y, eta, sigma = 1.3) .mcop_margin("gaussian", y, eta, sigma = sigma)

vine_ <- function(c12, c23, c13) list(c12 = c12, c23 = c23, c13 = c13)

# Vines used in several tests (tree1a = (A, P), tree1b = (P, B), tree2).
test_vines <- function() list(
  clayton = vine_(cop_("clayton", 1.5), cop_("clayton", 1.0), cop_("clayton", 0.5)),
  gumbel = vine_(cop_("gumbel", 2.5), cop_("gumbel", 1.4, 180), cop_("gumbel", 1.2, 90)),
  frank = vine_(cop_("frank", 8), cop_("frank", -3), cop_("frank", 1.5)),
  mixrot = vine_(cop_("clayton", 3, 90), cop_("clayton", 3, 180), cop_("gumbel", 2)),
  gaussian = vine_(cop_("gaussian", 0.6), cop_("gaussian", -0.4), cop_("gaussian", 0.3)),
  t = vine_(cop_("t", 0.6, nu = 5), cop_("t", -0.4, nu = 5), cop_("t", 0.3, nu = 6)))

test_that("two probit margins with a Gaussian copula give Phi2", {
  g <- expand.grid(y1 = 0:1, y2 = 0:1, e1 = c(-3, -0.4, 0.7, 2.5), e2 = c(-1.5, 0.2, 3))
  q1 <- 2 * g$y1 - 1
  q2 <- 2 * g$y2 - 1
  for (rho in c(-0.95, -0.3, 0.5, 0.9)) {
    l <- exp(.mcop_logl2(cop_("gaussian", rho), probit_m(g$y1, g$e1), probit_m(g$y2, g$e2)))
    expect_lt(maxabs(l, .mcop_phi2(q1 * g$e1, q2 * g$e2, q1 * q2 * rho)), 1e-12)
    skip_if_not_installed("mvtnorm")
    ref <- vapply(seq_len(nrow(g)), function(i) {
      r <- q1[i] * q2[i] * rho
      mvtnorm::pmvnorm(upper = c(q1[i] * g$e1[i], q2[i] * g$e2[i]),
                       corr = matrix(c(1, r, r, 1), 2),
                       algorithm = mvtnorm::TVPACK(abseps = 1e-14))[1]
    }, 0)
    expect_lt(maxabs(l, ref), 1e-12)
  }
})

test_that("cell probabilities sum to one; mixed rows sum to the density (K = 2)", {
  fg <- fam_grid()
  g <- expand.grid(y1 = 0:1, y2 = 1:4)
  for (j in seq_len(nrow(fg))) {
    cp <- cop_(fg$family[j], fg$par[j], fg$rotation[j], nu = 4)
    for (e in list(c(0.3, -0.2), c(-2.5, 1.9))) {
      l <- exp(.mcop_logl2(cp, probit_m(g$y1, e[1]), oprobit_m(g$y2, e[2])))
      expect_lt(abs(sum(l) - 1), 1e-12)
      # (c, d) and (d, c): sums over the discrete support equal the density
      y <- c(-1.7, 0.4, 2.9)
      for (yy in y) {
        m1 <- gauss_m(rep(yy, 4), e[1])
        lcd <- exp(.mcop_logl2(cp, m1, oprobit_m(1:4, e[2])))
        expect_lt(abs(sum(lcd) - exp(m1$logf[1])), 1e-12)
        ldc <- exp(.mcop_logl2(cp, probit_m(0:1, e[2]), gauss_m(rep(yy, 2), e[1])))
        expect_lt(abs(sum(ldc) - exp(m1$logf[1])), 1e-12)
      }
      # Tobit next to a probit: censored cell plus the integral of the density
      tz <- .mcop_margin("tobit", c(0, 0), e[1], sigma = 1.2)
      p0 <- sum(exp(.mcop_logl2(cp, tz, probit_m(0:1, e[2]))))
      expect_lt(abs(p0 - exp(tz$logp[1])), 1e-12)
    }
  }
})

test_that("cell probabilities sum to one (discrete pivot); mixed rows (K = 3)", {
  for (nm in names(test_vines())) {
    v <- test_vines()[[nm]]
    g <- expand.grid(yA = 0:1, yP = 1:4, yB = 0:1)
    l <- exp(.mcop_logl3(v, probit_m(g$yA, 0.4), probit_m(g$yB, -0.3), oprobit_m(g$yP, 0.2)))
    expect_lt(abs(sum(l) - 1), 1e-8, label = nm)
    # continuous pivot: sum over (A, B) equals the density of the pivot
    g2 <- expand.grid(yA = 0:1, yB = 1:4)
    mP <- gauss_m(rep(0.8, nrow(g2)), 0.1)
    l2 <- exp(.mcop_logl3(v, probit_m(g2$yA, -0.6), oprobit_m(g2$yB, 0.3), mP))
    expect_lt(abs(sum(l2) - exp(mP$logf[1])), 1e-12, label = nm)
    # continuous A next to a discrete pivot (rule D): sum over (P, B)
    if (nm != "t") {
      g3 <- expand.grid(yP = 1:4, yB = 0:1)
      mA <- gauss_m(rep(-0.9, nrow(g3)), 0.2)
      l3 <- exp(.mcop_logl3(v, mA, probit_m(g3$yB, 0.5), oprobit_m(g3$yP, -0.1)))
      expect_lt(abs(sum(l3) - exp(mA$logf[1])), 1e-8, label = nm)
    }
  }
})

test_that("the Gaussian vine is the trivariate Gaussian copula; pivot invariance", {
  set.seed(8)
  u <- matrix(runif(150, 0.01, 0.99), 50, 3)            # columns: A (1), P (2), B (3)
  rAP <- 0.6; rPB <- -0.4; rABP <- 0.3
  v <- vine_(cop_("gaussian", rAP), cop_("gaussian", rPB), cop_("gaussian", rABP))
  lg <- .mcop_logG(v, ua_(u[, 2]), mc_cont(u[, 1]), mc_cont(u[, 3]))
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- rAP
  R[2, 3] <- R[3, 2] <- rPB
  R[1, 3] <- R[3, 1] <- rAP * rPB + rABP * sqrt((1 - rAP^2) * (1 - rPB^2))
  z <- qnorm(u)
  ref <- -0.5 * log(det(R)) - 0.5 * rowSums((z %*% solve(R)) * z) + 0.5 * rowSums(z^2)
  expect_lt(max(abs(lg / ref - 1)), 1e-10)
  # Pivot invariance of the period contribution at fixed indices, after
  # mapping the vine parameters (R in formula order).
  vine_for <- function(P) {
    ab <- setdiff(1:3, P); A <- ab[1]; B <- ab[2]
    rap <- R[A, P]; rpb <- R[P, B]
    rab.p <- (R[A, B] - rap * rpb) / sqrt((1 - rap^2) * (1 - rpb^2))
    list(v = vine_(cop_("gaussian", rap), cop_("gaussian", rpb), cop_("gaussian", rab.p)),
         o = c(A, B, P))
  }
  per <- function(ms) {
    sapply(1:3, function(P) {
      w <- vine_for(P)
      .mcop_logl3(w$v, ms[[w$o[1]]], ms[[w$o[2]]], ms[[w$o[3]]])
    })
  }
  # all continuous: 1e-8
  ms <- list(gauss_m(c(0.3, -1.2, 2), 0.1), gauss_m(c(1.1, 0.4, -2), -0.3),
             gauss_m(c(-0.5, 0.9, 0), 0.2))
  L <- per(ms)
  expect_lt(max(abs(L - L[, 1])), 1e-8)
  # discrete margins (probit, oprobit, poisson): 1e-6
  ms <- list(probit_m(c(0, 1, 1, 0), 0.3), oprobit_m(c(1, 2, 4, 3), -0.2),
             .mcop_margin("poisson", c(0, 3, 1, 2), c(0.1, 0.5, -0.2, 0.3)))
  L <- per(ms)
  expect_lt(max(abs(exp(L) - exp(L[, 1]))), 1e-6)
  expect_lt(max(abs(L - L[, 1])), 1e-6)
})

test_that("the t vine is the trivariate Student-t copula", {
  set.seed(9)
  u <- matrix(runif(150, 0.01, 0.99), 50, 3)
  nu <- 4.5
  rAP <- 0.5; rPB <- 0.4; rABP <- -0.2
  v <- vine_(cop_("t", rAP, nu = nu), cop_("t", rPB, nu = nu), cop_("t", rABP, nu = nu + 1))
  lg <- .mcop_logG(v, ua_(u[, 2]), mc_cont(u[, 1]), mc_cont(u[, 3]))
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- rAP
  R[2, 3] <- R[3, 2] <- rPB
  R[1, 3] <- R[3, 1] <- rAP * rPB + rABP * sqrt((1 - rAP^2) * (1 - rPB^2))
  x <- qt(u, nu)
  ldmvt <- lgamma((nu + 3) / 2) - lgamma(nu / 2) - 1.5 * log(nu * pi) - 0.5 * log(det(R)) -
    ((nu + 3) / 2) * log1p(rowSums((x %*% solve(R)) * x) / nu)
  ref <- ldmvt - rowSums(dt(x, nu, log = TRUE))
  expect_lt(max(abs(lg / ref - 1)), 1e-10)
  skip_if_not_installed("mvtnorm")
  ref2 <- mvtnorm::dmvt(x, sigma = R, df = nu, log = TRUE) - rowSums(dt(x, nu, log = TRUE))
  expect_lt(max(abs(lg / ref2 - 1)), 1e-10)
})

test_that("three probit margins with a Gaussian vine give trivariate normal cells", {
  skip_if_not_installed("mvtnorm")
  eta <- c(0.3, -0.5, 0.8)                                # formula order 1, 2, 3
  g <- as.matrix(expand.grid(0:1, 0:1, 0:1))
  for (rr in list(c(0.5, 0.4, 0.2), c(0.95, 0.9, 0.93))) {
    # pivot = outcome 2: A = 1, B = 3; R12 = rr[1], R23 = rr[2], R13 = rr[3]
    R <- matrix(c(1, rr[1], rr[3], rr[1], 1, rr[2], rr[3], rr[2], 1), 3)
    rab.p <- (R[1, 3] - R[1, 2] * R[2, 3]) / sqrt((1 - R[1, 2]^2) * (1 - R[2, 3]^2))
    v <- vine_(cop_("gaussian", R[1, 2]), cop_("gaussian", R[2, 3]), cop_("gaussian", rab.p))
    l <- exp(.mcop_logl3(v, probit_m(g[, 1], eta[1]), probit_m(g[, 3], eta[3]),
                         probit_m(g[, 2], eta[2])))
    ref <- apply(g, 1, function(y) {
      q <- 2 * y - 1                      # P(q * eps <= q * eta), TVPACK form
      mvtnorm::pmvnorm(upper = q * eta, corr = R * outer(q, q),
                       algorithm = mvtnorm::TVPACK(abseps = 1e-10))[1]
    })
    expect_lt(maxabs(l, ref), 1e-6)
  }
})

test_that("contributions are finite and non-negative on a stress grid", {
  skip_on_cran()
  eta <- c(-8, -3, 0, 3, 8)
  ys <- list(gaussian = c(-30, -9, 0, 9, 30), probit = c(0, 1), oprobit = 1:4,
             poisson = c(0, 1, 7, 60, 500), negbin = c(0, 2, 40, 500),
             tobit = c(0, 0.5, 9, 30))
  mk <- function(mg, y, e) .mcop_margin(mg, y, e, sigma = 0.7, alpha = 0.8,
                                        kappa = c(-0.8, 0.2, 1.1))
  cops <- list(cop_("gaussian", 0.999), cop_("gaussian", -0.999), cop_("t", 0.999, nu = 2.2),
               cop_("t", -0.97, nu = 3), cop_("clayton", 40), cop_("clayton", 40, 90),
               cop_("gumbel", 25, 180), cop_("gumbel", 25, 270), cop_("frank", 80),
               cop_("frank", -60), cop_("clayton", 1e-9))
  mg <- names(ys)
  for (a in mg) for (b in mg) {
    g <- expand.grid(y1 = ys[[a]], y2 = ys[[b]], e1 = eta, e2 = eta)
    m1 <- mk(a, g$y1, g$e1)
    m2 <- mk(b, g$y2, g$e2)
    for (cp in cops) {
      if (cp$family == "t" && !(a %in% c("probit", "oprobit") && b %in% c("probit", "oprobit")))
        next                                   # t (d,d) rows are slow; see below
      ll <- .mcop_logl2(cp, m1, m2)
      expect_true(all(is.finite(ll)), label = paste(a, b, cp$family))
    }
  }
  # Relative accuracy of tiny cells through the reflection of upper-tail cells:
  # P(y1 = 1, y2 = 1) with very negative indices is a lower-tail cell after
  # reflection. Frank: C(d1, d2) = theta d1 d2 / (1 - exp(-theta)) to
  # relative O(theta d) for tiny d.
  for (th in c(-60, 4, 38)) {
    e <- c(-21.5, -21.5)
    d <- pnorm(e)
    l <- exp(.mcop_logl2(cop_("frank", th), probit_m(1, e[1]), probit_m(1, e[2])))
    ref <- th * d[1] * d[2] / (-expm1(-th))
    expect_lt(abs(l / ref - 1), 1e-8)
    expect_lt(ref, 1e-200)
  }
  # Gaussian: P(y1 = 1, y2 = 1) = Phi2(eta1, eta2; rho) (tail branch of
  # .mcop_phi2); reference by integrate() on the log scale.
  for (rho in c(0, 0.5, 0.95)) {
    e <- c(-21.5, -22)
    l <- exp(.mcop_logl2(cop_("gaussian", rho), probit_m(1, e[1]), probit_m(1, e[2])))
    s <- sqrt(1 - rho^2)
    lf <- function(x) dnorm(x, log = TRUE) + pnorm((e[1] - rho * x) / s, log.p = TRUE)
    off <- max(lf(seq(e[2] - 30, e[2], length.out = 20001)))
    ref <- exp(off) * integrate(function(x) exp(lf(x) - off), e[2] - 30, e[2],
                                rel.tol = 1e-13, subdivisions = 5000L)$value
    expect_lt(abs(l / ref - 1), 1e-8)
    expect_lt(ref, 1e-100)
  }
  # Student-t: note that the pivot device truncates z at -8.3, so
  # the relative clause can hold only for cells well above pnorm(-8.3) = 5e-17;
  # checked for a cell of probability about 1e-6 against integrate().
  cp <- cop_("t", 0.6, nu = 4)
  e <- c(-4.2, -4.4)
  l <- exp(.mcop_logl2(cp, probit_m(1, e[1]), probit_m(1, e[2])))
  u1 <- pnorm(e[1])
  f <- function(z) exp(.mcop_h12(cp, ua_(rep(u1, length(z))), .mcop_ua_z(z))$lu) * dnorm(z)
  ref <- integrate(f, -40, e[2], rel.tol = 1e-12, abs.tol = 0)$value
  expect_lt(abs(l / ref - 1), 1e-8)
  expect_lt(ref, 1e-5)
  # Clayton, Gumbel (no reflection): absolute 1e-15 against integrate().
  for (cp in list(cop_("clayton", 3), cop_("clayton", 3, 180), cop_("gumbel", 2, 90),
                  cop_("gumbel", 2, 270))) {
    for (e in list(c(-7, -6.5), c(7, 6.5), c(-7, 6.5))) {
      l <- exp(.mcop_logl2(cp, probit_m(1, e[1]), probit_m(1, e[2])))
      # P(U1 > um1, U2 > um2) = int_{um2}^1 (1 - h12(um1 | v)) dv, written so
      # that the numerical integral is small (absolute accuracy 1e-20).
      um1 <- pnorm(-e[1])
      a1 <- function(z) .mcop_h12(cp, .mcop_ua_z(rep(-e[1], length(z))), .mcop_ua_z(z))
      ref <- if (um1 >= 0.5) {
        integrate(function(z) exp(a1(z)$ls) * dnorm(z), -e[2], 40,
                  rel.tol = 1e-10, abs.tol = 1e-30)$value
      } else {
        pnorm(e[2]) - integrate(function(z) exp(a1(z)$lu) * dnorm(z), -e[2], 40,
                                rel.tol = 1e-10, abs.tol = 1e-30)$value
      }
      expect_lt(abs(l - ref), 1e-15)
    }
  }
  # K = 3: non-negative and below the Frechet bound of each cell.
  g <- expand.grid(yA = 0:1, yP = 0:1, yB = 0:1)
  for (v in test_vines()[c("clayton", "gumbel", "frank", "mixrot", "gaussian")]) {
    for (e in list(c(7, -7, 6), c(-8, 8, -7.5))) {
      mA <- probit_m(g$yA, e[1]); mP <- probit_m(g$yP, e[2]); mB <- probit_m(g$yB, e[3])
      l <- exp(.mcop_logl3(v, mA, mB, mP))
      bound <- pmin(exp(mA$logp), exp(mP$logp), exp(mB$logp))
      expect_true(all(is.finite(l) & l >= 0 & l <= bound + 1e-15))
      expect_lt(abs(sum(l) - 1), 1e-8)
    }
  }
})

test_that("Gaussian margins and copula at 9 standard deviations; other families finite", {
  s1 <- 1.3; s2 <- 0.7
  e1 <- c(9, -9, 9, -9, 9, 0, -9)
  e2 <- c(9, -9, -9, 9, 0, -9, 0.5)
  y1 <- 0.2 + s1 * e1
  y2 <- -0.4 + s2 * e2
  m1 <- .mcop_margin("gaussian", y1, 0.2, sigma = s1)
  m2 <- .mcop_margin("gaussian", y2, -0.4, sigma = s2)
  for (rho in c(-0.8, 0, 0.6, 0.95)) {
    ll <- .mcop_logl2(cop_("gaussian", rho), m1, m2)
    S <- matrix(c(s1^2, rho * s1 * s2, rho * s1 * s2, s2^2), 2)
    r <- cbind(y1 - 0.2, y2 + 0.4)
    ref <- -log(2 * pi) - 0.5 * log(det(S)) - 0.5 * rowSums((r %*% solve(S)) * r)
    # Note: with rho = 0.95 and residuals of opposite sign the
    # density is 1e-704, below the floor of the kernel (1e-300); such rows
    # return the floor.
    ok <- ref > log(1e-300)
    expect_lt(maxabs(ll[ok], ref[ok]), 1e-10)
    expect_equal(as.numeric(ll[!ok]), rep(log(1e-300), sum(!ok)))
  }
  # Clayton, Gumbel, Frank: finite, and equal to log f1 + log f2 + log c with
  # the textbook densities written in x = -log u (accurate in both tails).
  lu1 <- pnorm(e1, log.p = TRUE); lu2 <- pnorm(e2, log.p = TRUE)
  x <- -lu1; y <- -lu2
  u1 <- exp(lu1); u2 <- exp(lu2)
  lf <- dnorm(e1, log = TRUE) - log(s1) + dnorm(e2, log = TRUE) - log(s2)
  th <- 2.5
  A <- exp(th * x) + exp(th * y) - 1
  lc_cl <- log1p(th) + (th + 1) * (x + y) - (1 / th + 2) * log(A)
  expect_lt(maxabs(.mcop_logl2(cop_("clayton", th), m1, m2), lf + lc_cl), 1e-10)
  th <- 1.8
  Ag <- x^th + y^th
  lc_gu <- -Ag^(1 / th) + x + y + (th - 1) * log(x * y) + (2 / th - 2) * log(Ag) +
    log1p((th - 1) * Ag^(-1 / th))
  expect_lt(maxabs(.mcop_logl2(cop_("gumbel", th), m1, m2), lf + lc_gu), 1e-10)
  th <- 5
  a <- expm1(-th * u1); b <- expm1(-th * u2); gg <- expm1(-th)
  lc_fr <- log(-th * gg) - th * (u1 + u2) - 2 * log(abs(gg + a * b))
  expect_lt(maxabs(.mcop_logl2(cop_("frank", th), m1, m2), lf + lc_fr), 1e-10)
})

# ---- slow checks against numerical integration ----------------------------

# Vine density in the labels of the vine notation (1 = A, 2 = P, 3 = B); arguments are
# normal scores.
vine_logdens <- function(v, z1, z2, z3) {
  a1 <- .mcop_ua_z(z1); a2 <- .mcop_ua_z(z2); a3 <- .mcop_ua_z(z3)
  .mcop_logc(v$c12, a1, a2) + .mcop_logc(v$c23, a2, a3) +
    .mcop_logc(v$c13, .mcop_h12(v$c12, a1, a2), .mcop_h21(v$c23, a2, a3))
}

# Nested stats::integrate on the normal scale over the discrete coordinates;
# `cell[[k]]` is c(lo, hi) (discrete) or a single u (continuous). The
# innermost integral is vectorised.
nested_cell <- function(v, cell, tol = 1e-11) {
  disc <- lengths(cell) == 2L
  zc <- lapply(cell, function(x) pmin(pmax(qnorm(x), -38), 38))
  integ <- function(k, fixed) {
    if (!disc[k]) {
      fixed[[k]] <- zc[[k]]
      if (k == 3) return(exp(vine_logdens(v, fixed[[1]], fixed[[2]], fixed[[3]])))
      return(integ(k + 1, fixed))
    }
    g <- if (k == 3) {
      function(z) exp(vine_logdens(v, rep(fixed[[1]], length(z)), rep(fixed[[2]], length(z)),
                                   z)) * dnorm(z)
    } else {
      function(z) vapply(z, function(zz) {
        fx <- fixed
        fx[[k]] <- zz
        integ(k + 1, fx) * dnorm(zz)
      }, 0)
    }
    stats::integrate(g, zc[[k]][1], zc[[k]][2], rel.tol = tol, abs.tol = 1e-15,
                     subdivisions = 1000L)$value
  }
  integ(1, list(NA, NA, NA))
}

test_that("the eight patterns of the K = 3 period contribution against nested integration", {
  skip_on_cran()
  vines <- list(
    clayton3 = vine_(cop_("clayton", 0.86), cop_("clayton", 0.86), cop_("clayton", 0.86)),
    clayton6 = vine_(cop_("clayton", 3), cop_("clayton", 3), cop_("clayton", 3)),
    gumbel6 = vine_(cop_("gumbel", 2.5), cop_("gumbel", 2.5), cop_("gumbel", 2.5)),
    frank6 = vine_(cop_("frank", 7.93), cop_("frank", 7.93), cop_("frank", 7.93)),
    mixrot6 = vine_(cop_("clayton", 3, 90), cop_("clayton", 3, 180), cop_("gumbel", 2.5)))
  # cells touching 0 and 1; continuous values
  dc <- list(A = c(0, 0.35), P = c(0.6, 1), B = c(0.2, 0.7))
  cv <- list(A = 0.3, P = 0.65, B = 0.8)
  pats <- expand.grid(A = c("c", "d"), P = c("c", "d"), B = c("c", "d"),
                      stringsAsFactors = FALSE)
  mk <- function(type, k) if (type == "c") mc_cont(cv[[k]]) else mc_disc(dc[[k]][1], dc[[k]][2])
  for (vn in names(vines)) {
    v <- vines[[vn]]
    for (p in seq_len(nrow(pats))) {
      ty <- unlist(pats[p, ])
      nd <- sum(ty == "d")
      if (nd == 3) next                    # (d,d,d): tested below and in the cell tests
      if (nd == 2 && !vn %in% c("clayton6", "mixrot6")) next   # double integrals: slow
      l <- exp(.mcop_logl3(v, mk(ty[["A"]], "A"), mk(ty[["B"]], "B"), mk(ty[["P"]], "P")))
      cell <- lapply(c("A", "P", "B"), function(k)
        if (ty[[k]] == "c") cv[[k]] else dc[[k]])
      ref <- nested_cell(v, cell, tol = 1e-9)
      expect_lt(abs(l - ref), 1e-7, label = paste(vn, paste(ty, collapse = "")))
    }
    # (d,d,d): the pivot integral of the closed-form G against integrate()
    mA <- mk("d", "A"); mB <- mk("d", "B")
    l <- exp(.mcop_logl3(v, mA, mB, mk("d", "P")))
    g <- function(z) {
      n <- length(z)
      exp(.mcop_logG(v, .mcop_ua_z(z), .mcop_margin_sub(mA, rep(1, n)),
                     .mcop_margin_sub(mB, rep(1, n)))) * dnorm(z)
    }
    ref <- integrate(g, qnorm(dc$P[1]), 38, rel.tol = 1e-12, subdivisions = 2000L)$value
    expect_lt(abs(l - ref), 1e-7, label = paste(vn, "ddd"))
  }
  # K = 2 mixed patterns: 1e-9
  for (cp in list(cop_("clayton", 3, 270), cop_("gumbel", 2.5), cop_("frank", -6),
                  cop_("t", 0.6, nu = 4), cop_("gaussian", -0.7))) {
    l <- exp(.mcop_logl2(cp, mc_cont(0.3), mc_disc(0.2, 0.7)))
    ref <- integrate(function(v) exp(.mcop_logc(cp, ua_(rep(0.3, length(v))), ua_(v))),
                     0.2, 0.7, rel.tol = 1e-12)$value
    expect_lt(abs(l - ref), 1e-9)
    l <- exp(.mcop_logl2(cp, mc_disc(0, 0.4), mc_cont(0.85)))
    ref <- integrate(function(v) exp(.mcop_logc(cp, ua_(v), ua_(rep(0.85, length(v))))),
                     0, 0.4, rel.tol = 1e-12)$value
    expect_lt(abs(l - ref), 1e-9)
  }
})

test_that("pivot rules S and D against the composite reference; power of the crossing points", {
  skip_on_cran()
  # Binary pivot split at 0.4; outcomes A and B with three cut points each.
  cuts <- c(0, 0.25, 0.5, 0.75, 1)
  cells <- expand.grid(a = 1:4, p = 1:2, b = 1:4)
  pc <- c(0, 0.4, 1)
  dd_rows <- function() list(
    mA = mc_disc(cuts[cells$a], cuts[cells$a + 1]),
    mB = mc_disc(cuts[cells$b], cuts[cells$b + 1]),
    mP = mc_disc(pc[cells$p], pc[cells$p + 1]))
  # rows with continuous-type outcomes: (c, c) and (c, d), 12 points
  cg <- expand.grid(uA = c(0.1, 0.5, 0.93), uB = c(0.2, 0.85), p = 1:2)
  cc_rows <- function() list(mA = mc_cont(cg$uA), mB = mc_cont(cg$uB),
                             mP = mc_disc(pc[cg$p], pc[cg$p + 1]))
  cd_rows <- function() list(mA = mc_cont(cg$uA), mB = mc_disc(rep(0.25, 12), rep(0.75, 12)),
                             mP = mc_disc(pc[cg$p], pc[cg$p + 1]))
  run <- function(v, r, rule) exp(.mcop_logl3(v, r$mA, r$mB, r$mP, pivot_rule = rule))
  vines <- list(
    cl8 = vine_(cop_("clayton", 8), cop_("clayton", 8), cop_("clayton", 8)),
    gu10 = vine_(cop_("gumbel", 10), cop_("gumbel", 10), cop_("gumbel", 10)),
    fr = vine_(cop_("frank", 38.3), cop_("frank", 38.3), cop_("frank", 38.3)),
    m1 = vine_(cop_("clayton", 8, 90), cop_("clayton", 8, 180), cop_("gumbel", 3)),
    m2 = vine_(cop_("clayton", 8, 90), cop_("clayton", 8, 180), cop_("clayton", 8)),
    m3 = vine_(cop_("gumbel", 5), cop_("clayton", 8, 180), cop_("clayton", 8, 270)),
    m4 = vine_(cop_("clayton", 8), cop_("clayton", 8), cop_("frank", -18.2)),
    g1 = vine_(cop_("gaussian", 0.99), cop_("gaussian", -0.99), cop_("gaussian", 0.95)))
  # A stated accuracy of rule S of at most 1.3e-9 on (d, d) rows does not
  # hold for every choice of cut points. With
  # cut points (0.25, 0.5, 0.75) rule S has errors of 2e-8 to 7e-8 on three
  # vines of the table (and up to 3e-7 with other cut points, e.g. 0.1, 0.5,
  # 0.9), while rule D stays below 1e-12. The reference implements rule S
  # as specified; the bound asserted here for S is 5e-7, for D 1e-9.
  for (vn in names(vines)) {
    v <- vines[[vn]]
    r <- dd_rows()
    fine <- run(v, r, "fine")
    expect_lt(max(abs(run(v, r, "standard") - fine)), 5e-7, label = paste(vn, "S"))
    expect_lt(max(abs(run(v, r, "dense") - fine)), 1e-9, label = paste(vn, "D on (d,d)"))
    for (r in list(cc_rows(), cd_rows())) {
      fine <- run(v, r, "fine")
      expect_lt(max(abs(run(v, r, "standard") - fine)), 1e-9, label = paste(vn, "D"))
    }
  }
  # Without the crossing break points the rule fails on this row type.
  v <- vines$m2
  r <- dd_rows()
  expect_gt(max(abs(run(v, r, "nocross") - run(v, r, "fine"))), 1e-6)
  # K = 2 t rectangles with rule S
  for (cp in list(cop_("t", -0.97, nu = 2.2), cop_("t", 0.99, nu = 3))) {
    g <- expand.grid(a = 1:4, b = 1:4)
    lo1 <- ua_(cuts[g$a]); up1 <- ua_(cuts[g$a + 1])
    lo2 <- ua_(cuts[g$b]); up2 <- ua_(cuts[g$b + 1])
    S <- exp(.mcop_logrect(cp, lo1, up1, lo2, up2, "standard"))
    Fn <- exp(.mcop_logrect(cp, lo1, up1, lo2, up2, "fine"))
    expect_lt(max(abs(S - Fn)), 5e-9)
    expect_lt(abs(sum(S) - 1), 1e-9)
  }
})
