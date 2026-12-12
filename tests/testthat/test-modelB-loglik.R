# Model B reference implementation: parameter layout, entity likelihood and
# quadrature.
#
# The estimator-layer tests are in test-modelB-fit.R (data rules, the
# regular-maximum rule, reproducibility, run-time gradient check, timing
# rule), test-modelB-recovery.R (independence fits, K = 1 coefficients
# against other packages, within estimates, reduced truth recovery,
# delta_pivot), test-modelB-montecarlo.R (reduced Monte Carlo, information
# identity), test-modelB-estimands.R, test-modelB-nu.R and
# test-modelB-ident.R. The full-size recovery and Monte Carlo study is
# inst/validation/modelB_recovery.R. Thread invariance: test-modelB-cpp-speed.R.

test_that("parameter layout and links of Model B", {
  # K = 2 example: 15 parameters
  n <- 4
  W <- matrix(1, n, 5, dimnames = list(NULL, c("(Intercept)", "x1", "x2", "mean.x1", "mean.x2")))
  Y <- cbind(innov = c(0, 1, 1, 0), lsales = c(1, 2, 3, 4))
  m <- .mcop_model(Y, list(W, W), c(1, 1, 2, 2), c("probit", "gaussian"), copula = "gaussian")
  expect_identical(m$layout$name, c(
    "innov:(Intercept)", "innov:x1", "innov:x2", "innov:mean.x1", "innov:mean.x2",
    "innov:log_sd_b", "lsales:(Intercept)", "lsales:x1", "lsales:x2", "lsales:mean.x1",
    "lsales:mean.x2", "lsales:log_sigma", "lsales:log_sd_b", "re:z_12", "cop12:z_rho"))
  # K = 3 example: (probit, gaussian, poisson), pivot y2 -> A = 1, B = 3, P = 2
  tr <- panel_mcopula_truth(c("probit", "gaussian", "poisson"), copula = "clayton", pivot = 2)
  nm <- names(tr$link)
  expect_identical(nm[grepl("^re|^cop", nm)],
                   c("re:z_13", "re:z_12", "re:z_32.1", "cop12:log_theta", "cop23:log_theta",
                     "cop13.2:log_theta"))
  expect_equal(unname(tr$order), c(1, 3, 2))
  # links and their inverse; R_b in formula order is the documented matrix
  sk <- .mcop_model_skeleton(c("oprobit", "negbin", "tobit"), "t", 0, 3)
  expect_true("cop:log_nu_m2" %in% sk$layout$name)
  tr <- panel_mcopula_truth(c("oprobit", "negbin", "tobit"), "t", pivot = 3)
  expect_equal(tr$R_b, matrix(c(1, 0.5, 0.3, 0.5, 1, 0.4, 0.3, 0.4, 1), 3), tolerance = 1e-14)
  expect_equal(.mcop_natural(tr$link, sk), tr$natural, tolerance = 1e-14)
  expect_equal(.mcop_link(tr$natural, sk), tr$link, tolerance = 1e-14)
  expect_equal(unname(tr$natural[c("y1:kappa1", "y1:kappa2", "y1:kappa3", "cop:nu")]),
               c(-0.8, 0.2, 1.1, 5))
  expect_equal(tr$Lambda %*% t(tr$Lambda), tr$Sigma_b[tr$order, tr$order], tolerance = 1e-14)
  tr2 <- panel_mcopula_truth(c("gaussian", "probit"), "gumbel", rotation = 90)
  expect_equal(unname(tr2$link["cop12:log_theta_m1"]), log(0.6))
  expect_error(panel_mcopula_truth(c("gaussian", "probit"), "frank", rotation = 90),
               "Rotations")
  expect_error(.mcop_model(Y, list(W, W), c(1, 1, 2, 2), c("probit", "gaussian"),
                           copula = list(tree1a = "t")), "one family")
})

test_that("Gaussian margins and copula: adaptive rule = closed form = stacked normal", {
  stacked <- function(par, m) {
    pp <- .mcop_unpack(par, m)
    R <- .mcop_cop_corr(pp, m)
    Se <- diag(pp$sigma, m$K) %*% R %*% diag(pp$sigma, m$K)
    vapply(seq_len(m$N), function(i) {
      r <- as.vector(t(m$Y[m$g == i, , drop = FALSE] - pp$xb[m$g == i, , drop = FALSE]))
      Ti <- sum(m$g == i)
      S <- kronecker(diag(Ti), Se) + kronecker(matrix(1, Ti, Ti), pp$Sigma_b)
      U <- chol(S)
      -0.5 * length(r) * log(2 * pi) - sum(log(diag(U))) - 0.5 * sum(backsolve(U, r, transpose = TRUE)^2)
    }, 0)
  }
  for (K in 2:3) for (unb in c(FALSE, TRUE)) {
    x <- sim_model(rep("gaussian", K), "gaussian", N = 15, T = 4, unbalanced = unb, seed = K)
    cf <- .mcop_closed_gauss(x$par, x$m)
    expect_lt(maxabs(cf, stacked(x$par, x$m)), 1e-10)
    for (nq in c(3, 7)) {
      if (K == 3 && nq == 7) next
      expect_lt(maxabs(.mcop_loglik(x$par, x$m, nq = nq, adaptive = TRUE), cf), 1e-8)
    }
    # perturbed parameters (also the copula block)
    p2 <- x$par + 0.1
    expect_lt(maxabs(.mcop_loglik(p2, x$m, nq = 3, adaptive = TRUE),
                     .mcop_closed_gauss(p2, x$m)), 1e-8)
  }
})

test_that("non-adaptive rule with 25 nodes is within 1e-4 of the closed form", {
  x <- sim_model(c("gaussian", "gaussian"), "gaussian", N = 15, T = 3, seed = 14)
  ll <- .mcop_loglik(x$par, x$m, nq = 25, adaptive = FALSE)
  expect_lt(maxabs(ll, .mcop_closed_gauss(x$par, x$m)), 1e-4)
})

test_that("independence copula + diagonal Sigma_b = sum of the univariate CRE likelihoods", {
  cases <- list(c("probit", "poisson"), c("tobit", "oprobit"), c("negbin", "gaussian"),
                c("probit", "gaussian", "oprobit"))
  for (mg in cases) {
    K <- length(mg)
    x <- sim_model(mg, "gaussian", N = 12, T = 3, unbalanced = TRUE, seed = K)
    m <- .mcop_model_df(x$d, "id", "time", paste0("y", 1:K), c("x1", "x2"), mg,
                        copula = "independence", re = "diagonal", pivot = if (K == 3) 2)
    lay <- m$layout
    par <- x$par[lay$name]
    uni <- lapply(1:K, function(k) uni_model(x$d, k, mg[k]))
    for (ad in c(FALSE, TRUE)) {
      nq <- if (ad) 5 else 9
      tol <- if (ad) 1e-8 else 1e-10
      lj <- .mcop_loglik(par, m, nq = nq, adaptive = ad)
      lu <- Reduce(`+`, lapply(1:K, function(k)
        .mcop_loglik(par[lay$k == k], uni[[k]], nq = nq, adaptive = ad)))
      expect_lt(maxabs(lj, lu), tol, label = paste(paste(mg, collapse = "/"), ad))
    }
  }
})

test_that("invariance to the row order and to the outcome order", {
  x <- sim_model(c("probit", "negbin"), "clayton", rotation = 90, N = 12, T = 3,
                 unbalanced = TRUE, seed = 16)
  set.seed(1)
  d2 <- x$d[sample(nrow(x$d)), ]
  m2 <- .mcop_model_df(d2, "id", "time", c("y1", "y2"), c("x1", "x2"), c("probit", "negbin"),
                       copula = "clayton", rotation = 90)
  expect_lt(maxabs(.mcop_loglik(x$par, x$m, nq = 5, adaptive = FALSE),
                   .mcop_loglik(x$par, m2, nq = 5, adaptive = FALSE)), 1e-10)
  # outcome order with diagonal Sigma_b: (y2, y1) with rotation 270
  md <- .mcop_model_df(x$d, "id", "time", c("y1", "y2"), c("x1", "x2"), c("probit", "negbin"),
                       copula = "clayton", rotation = 90, re = "diagonal")
  ms <- .mcop_model_df(x$d, "id", "time", c("y2", "y1"), c("x1", "x2"), c("negbin", "probit"),
                       copula = "clayton", rotation = 270, re = "diagonal")
  pd <- x$par[md$layout$name]
  ps <- x$par[ms$layout$name]
  expect_lt(maxabs(.mcop_loglik(pd, md, nq = 5, adaptive = FALSE),
                   .mcop_loglik(ps, ms, nq = 5, adaptive = FALSE)), 1e-10)
  # Note: the adaptive rule uses the Cholesky factor of the
  # inverse curvature, whose triangular form depends on the coordinate order
  # (the period copula couples the coordinates); so even with diagonal
  # Sigma_b the two orders agree only to the quadrature error. The same holds
  # for the product rule with correlated random effects. Exact invariance
  # holds for Gaussian margins (the adaptive rule is then exact), checked below.
  expect_lt(maxabs(.mcop_loglik(pd, md, nq = 7, adaptive = TRUE),
                   .mcop_loglik(ps, ms, nq = 7, adaptive = TRUE)), 1e-3)
  # Note: with correlated random effects and non-Gaussian
  # margins the product Gauss-Hermite rule depends on the Cholesky order, so
  # outcome-order invariance holds only up to the quadrature error; it is
  # exact for Gaussian margins (adaptive rule), checked here for K = 2 and
  # for a K = 3 Gaussian vine.
  g <- sim_model(c("gaussian", "gaussian", "gaussian"), "gaussian", N = 10, T = 3, seed = 3)
  perm <- c(3, 1, 2)
  m3 <- .mcop_model_df(g$d, "id", "time", paste0("y", perm), c("x1", "x2"),
                       rep("gaussian", 3), copula = "gaussian", pivot = 3)
  # map: same Sigma_b and copula correlation matrix in the new formula order
  ppo <- .mcop_unpack(g$par, g$m)
  Rc <- .mcop_cop_corr(ppo, g$m)[perm, perm]
  Rb <- cov2cor(ppo$Sigma_b)[perm, perm]
  nat <- ppo$nat
  lay <- m3$layout
  newnat <- setNames(numeric(nrow(lay)), lay$natural)
  for (j in seq_len(nrow(lay))) {
    nm <- lay$natural[j]
    if (lay$block[j] %in% c("coef", "anc", "sd_b")) newnat[j] <- nat[[nm]]
  }
  o <- m3$order
  newnat[lay$type == "re_z"] <- {
    rAB <- Rb[o[1], o[2]]; rAP <- Rb[o[1], o[3]]; rBP <- Rb[o[2], o[3]]
    c(rAB, rAP, (rBP - rAB * rAP) / sqrt((1 - rAB^2) * (1 - rAP^2)))
  }
  rap <- Rc[o[1], o[3]]; rpb <- Rc[o[3], o[2]]
  newnat[lay$block == "cop"] <- c(rap, rpb, (Rc[o[1], o[2]] - rap * rpb) /
                                    sqrt((1 - rap^2) * (1 - rpb^2)))
  # outcome names follow the permuted columns
  l1 <- .mcop_loglik(g$par, g$m, nq = 3, adaptive = TRUE)
  l2 <- .mcop_loglik(.mcop_link(newnat, m3), m3, nq = 3, adaptive = TRUE)
  expect_lt(maxabs(l1, l2), 1e-8)
})

test_that("one-period closed forms through the internal likelihood", {
  set.seed(32)
  N <- 20
  d <- data.frame(id = 1:N, time = 1, x1 = rnorm(N), x2 = rbinom(N, 1, 0.5))
  d$y1 <- 0.5 + 0.7 * d$x1 + rnorm(N)
  d$y2 <- rbinom(N, 1, 0.4)
  d$y3 <- rbinom(N, 1, 0.6)
  sig <- 1.2; sb <- c(0.7, 0.6); rb <- 0.4; rho <- -0.3
  g1 <- c(0.5, 0.7, -0.2); g2 <- c(-0.1, 0.3, 0.4)
  for (case in 1:2) {
    mg <- if (case == 1) c("gaussian", "probit") else c("probit", "probit")
    ys <- if (case == 1) c("y1", "y2") else c("y3", "y2")
    m <- .mcop_model_df(d, "id", "time", ys, c("x1", "x2"), mg, copula = "gaussian",
                        cre = FALSE)
    nat <- c(g1, if (case == 1) sig, sb[1], g2, sb[2], rb, rho)
    par <- .mcop_link(setNames(nat, m$layout$natural), m)
    ll <- .mcop_loglik(par, m, nq = 40, adaptive = FALSE)
    e1 <- drop(cbind(1, d$x1, d$x2) %*% g1)
    e2 <- drop(cbind(1, d$x1, d$x2) %*% g2)
    s12 <- rb * sb[1] * sb[2]
    q2 <- 2 * d$y2 - 1
    if (case == 1) {
      v11 <- sig^2 + sb[1]^2; v22 <- 1 + sb[2]^2; v12 <- s12 + rho * sig
      mm <- e2 + (v12 / v11) * (d$y1 - e1)
      s <- sqrt(v22 - v12^2 / v11)
      ref <- dnorm(d$y1, e1, sqrt(v11), log = TRUE) + pnorm(q2 * mm / s, log.p = TRUE)
    } else {
      q1 <- 2 * d$y3 - 1
      s1 <- sqrt(1 + sb[1]^2); s2 <- sqrt(1 + sb[2]^2)
      ref <- log(.mcop_phi2(q1 * e1 / s1, q2 * e2 / s2, q1 * q2 * (s12 + rho) / (s1 * s2)))
    }
    expect_lt(maxabs(ll, ref), 1e-10)
  }
})

test_that("with T = 1 the closed form depends on Sigma_b + D R D only", {
  set.seed(19)
  N <- 20
  d <- data.frame(id = 1:N, time = 1, x1 = rnorm(N), x2 = 0)
  d$y1 <- rnorm(N); d$y2 <- rnorm(N)
  m <- .mcop_model_df(d, "id", "time", c("y1", "y2"), "x1", c("gaussian", "gaussian"),
                      copula = "gaussian", cre = FALSE)
  V <- function(s, sb, rb, rho) {
    c(s[1]^2 + sb[1]^2, s[2]^2 + sb[2]^2, rb * sb[1] * sb[2] + rho * s[1] * s[2])
  }
  s <- c(1, 1.2); sb <- c(0.8, 0.5); rb <- 0.3; rho <- 0.4
  v <- V(s, sb, rb, rho)
  s2 <- c(0.9, 1.1)
  sb2 <- sqrt(v[1:2] - s2^2)
  rho2 <- 0.2
  rb2 <- (v[3] - rho2 * s2[1] * s2[2]) / (sb2[1] * sb2[2])
  expect_lt(abs(rb2), 1)
  mk <- function(s, sb, rb, rho) .mcop_link(setNames(
    c(0.1, 0.5, s[1], sb[1], -0.2, 0.3, s[2], sb[2], rb, rho), m$layout$natural), m)
  p1 <- mk(s, sb, rb, rho)
  p2 <- mk(s2, sb2, rb2, rho2)
  expect_lt(maxabs(.mcop_closed_gauss(p1, m), .mcop_closed_gauss(p2, m)), 1e-10)
  expect_lt(maxabs(.mcop_loglik(p1, m, nq = 3), .mcop_loglik(p2, m, nq = 3)), 1e-8)
  expect_gt(maxabs(.mcop_closed_gauss(p1, m), .mcop_closed_gauss(mk(s, sb, rb, 0.1), m)), 1e-3)
})

test_that("cross-period probabilities do not depend on the copula and increase in r", {
  skip_on_cran()
  # Two periods, every outcome combination one entity, same indices;
  # non-adaptive rule (the same nodes for every entity).
  mk_data <- function(J1, J2) {
    sup <- expand.grid(a1 = J1, b1 = J2, a2 = J1, b2 = J2)
    data.frame(id = rep(seq_len(nrow(sup)), each = 2), time = rep(1:2, nrow(sup)),
               y1 = as.vector(rbind(sup$a1, sup$a2)), y2 = as.vector(rbind(sup$b1, sup$b2)),
               x1 = rep(c(0.3, -0.4), nrow(sup)))
  }
  pairs <- list(c("probit", "oprobit"), c("probit", "probit"), c("oprobit", "oprobit"))
  sup <- list(probit = 0:1, oprobit = 1:4)
  for (pr in pairs) {
    d <- mk_data(sup[[pr[1]]], sup[[pr[2]]])
    for (fam in c("gaussian", "clayton", "frank")) {
      m <- .mcop_model_df(d, "id", "time", c("y1", "y2"), "x1", pr, copula = fam, cre = FALSE)
      lay <- m$layout
      prob <- function(cop, r) {
        nat <- setNames(numeric(nrow(lay)), lay$natural)
        nat[lay$type == "coef"] <- rep_len(c(0.2, 0.5, 0.4, -0.3), sum(lay$type == "coef"))
        nat[lay$type == "cut1"] <- -0.5
        nat[lay$type == "log_dcut"] <- c(0.2, 1.0)
        nat[lay$type == "log_sd_b"] <- c(0.8, 0.6)
        nat[lay$type == "re_z"] <- r
        nat[lay$block == "cop"] <- cop
        ll <- .mcop_loglik(.mcop_link(nat, m), m, nq = 12, adaptive = FALSE)
        # P(y_1,1 <= c, y_2,2 <= c'): first-period outcome 1, second-period outcome 2
        y11 <- m$Y[m$data$time == 1, 1]
        y22 <- m$Y[m$data$time == 2, 2]
        s1 <- sup[[pr[1]]]; s2 <- sup[[pr[2]]]
        sum(exp(ll)[y11 <= s1[length(s1) %/% 2] & y22 <= s2[length(s2) %/% 2]])
      }
      cps <- switch(fam, gaussian = c(-0.6, 0, 0.7), clayton = c(0.3, 2, 6), frank = c(-5, 1, 9))
      p <- vapply(cps, prob, 0, r = 0.4)
      expect_lt(max(abs(p - p[1])), 1e-10)
      pr_r <- vapply(c(-0.6, -0.2, 0.2, 0.6), function(r) prob(cps[2], r), 0)
      expect_true(all(diff(pr_r) > 0))
    }
  }
})

test_that("within-period probabilities are strictly monotone in the copula parameter", {
  grids <- list(gaussian = c(-0.9, -0.5, 0, 0.5, 0.9), t = c(-0.6, 0, 0.6),
                clayton = c(0.2, 1, 3, 8), gumbel = c(1.1, 1.5, 3, 6),
                frank = c(-10, -2, 0.5, 4, 12))
  mk <- function(mg, y, e) .mcop_margin(mg, y, e, sigma = 1.1, alpha = 0.7,
                                        kappa = c(-0.8, 0.2, 1.1))
  # discrete-type pairs: P(y1 <= c1, y2 <= c2) as a sum of period contributions
  cells <- list(probit = 0, oprobit = 1:2, poisson = 0:2, negbin = 0:1, tobit = 0)
  for (a in names(cells)) for (b in c("probit", "oprobit", "poisson", "tobit")) {
    g <- expand.grid(y1 = cells[[a]], y2 = cells[[b]])
    m1 <- mk(a, g$y1, 0.3)
    m2 <- mk(b, g$y2, -0.2)
    for (fam in names(grids)) for (rot in if (fam %in% c("clayton", "gumbel")) c(0, 90) else 0) {
      if (fam == "t" && nrow(g) > 2) next
      p <- vapply(grids[[fam]], function(th)
        sum(exp(.mcop_logl2(cop_(fam, th, rot, nu = 5), m1, m2))), 0)
      d <- diff(p)
      if (rot == 90) d <- -d
      expect_true(all(d > 0), label = paste(a, b, fam, rot))
    }
  }
  # a continuous-type margin: P(y1 <= c, y2 = 0) by integrating the (c, d) row
  for (fam in c("gaussian", "clayton", "frank")) {
    p <- vapply(grids[[fam]], function(th) {
      f <- function(y) exp(.mcop_logl2(cop_(fam, th), mk("gaussian", y, 0.1),
                                        mk("probit", rep(0, length(y)), 0.2)))
      integrate(f, -Inf, 0.4, rel.tol = 1e-10)$value
    }, 0)
    expect_true(all(diff(p) > 0))
  }
})

test_that("numDeriv gradient helper with frozen adaptation", {
  skip_if_not_installed("numDeriv")
  x <- sim_model(c("probit", "gaussian"), "frank", N = 8, T = 3, seed = 5)
  ll <- .mcop_loglik(x$par, x$m, nq = 3)
  ad <- attr(ll, "adapt")
  gr <- .mcop_grad_numderiv(x$par, x$m, adapt = ad, nq = 3)
  expect_identical(names(gr), x$m$layout$name)
  j <- c(1, 6, length(x$par))
  fd <- vapply(j, function(i) {
    e <- replace(numeric(length(x$par)), i, 1e-5)
    (sum(.mcop_loglik(x$par + e, x$m, nq = 3, adapt = ad)) -
       sum(.mcop_loglik(x$par - e, x$m, nq = 3, adapt = ad))) / 2e-5
  }, 0)
  expect_lt(max(abs(gr[j] - fd) / pmax(1, abs(fd))), 1e-6)
  S <- .mcop_scores_numderiv(x$par, x$m, adapt = ad, nq = 3)
  expect_equal(dim(S), c(x$m$N, length(x$par)))
  expect_lt(max(abs(colSums(S) - gr)), 1e-6)
})

test_that("K = 1 likelihood against lme4 (probit, Poisson) and the closed form", {
  x <- sim_model(c("gaussian", "probit"), "gaussian", N = 25, T = 3, seed = 15)
  g <- uni_model(x$d, 1, "gaussian")
  p1 <- x$par[g$layout$name]
  expect_lt(maxabs(.mcop_loglik(p1, g, nq = 11), .mcop_closed_gauss(p1, g)), 1e-8)
  skip_on_cran()
  skip_if_not_installed("lme4")
  for (k in 1:2) {
    mg <- c("probit", "poisson")[k]
    s <- sim_model(c(mg, "gaussian"), "gaussian", N = 300, T = 4, seed = 150 + k)
    d <- s$d
    d$mean.x1 <- ave(d$x1, d$id)
    d$mean.x2 <- ave(d$x2, d$id)
    fam <- if (mg == "probit") binomial(link = "probit") else poisson()
    fit <- suppressMessages(lme4::glmer(y1 ~ x1 + x2 + mean.x1 + mean.x2 + (1 | id),
                                        data = d, family = fam, nAGQ = 25))
    um <- uni_model(d, 1, mg)
    nat <- c(lme4::fixef(fit), sqrt(unlist(lme4::VarCorr(fit))))
    par <- .mcop_link(setNames(nat, um$layout$natural), um)
    expect_lt(abs(sum(.mcop_loglik(par, um, nq = 11)) - as.numeric(logLik(fit))), 1e-4)
  }
})
