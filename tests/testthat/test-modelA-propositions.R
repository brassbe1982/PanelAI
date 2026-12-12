# Testable propositions of Model A: algebraic identities, limits and Monte
# Carlo checks of the panel estimators and tests.

entity_theta <- function(fit, fs) {
  th <- fit$theta
  if (length(th) == 1L) rep(unname(th), fs$N) else unname(th[!duplicated(fs$g)])
}

test_that("within = LSDV (coef, residuals, fixef) on B and U", {
  for (d in list(panel_B(), panel_U())) {
    d <- srt(d)
    fe <- panel_fe(f0, d, "id", "t")
    l <- stats::lm(y ~ x1 + x2 + factor(id), data = d)
    expect_lt(md(coef(fe), coef(l)[c("x1", "x2")]), 1e-10)
    expect_lt(md(residuals(fe), residuals(l)), 1e-10)
    l0 <- stats::lm(y ~ 0 + factor(id) + x1 + x2, data = d)
    expect_lt(md(fe$fixef, coef(l0)[grep("factor", names(coef(l0)))]), 1e-10)
  }
})

test_that("df.residual = n - N - p, including a singleton entity", {
  U1 <- panel_U()
  U1 <- rbind(U1, data.frame(t = 1, id = 31, w = 0.1, x1 = 0.3, x2 = -0.2, y = 1.4))
  for (d in list(panel_B(), panel_U(), U1)) {
    fe <- panel_fe(f0, d, "id", "t")
    expect_equal(df.residual(fe), nrow(d) - length(unique(d$id)) - 2)
  }
  fe <- panel_fe(f0, U1, "id", "t")
  expect_equal(fe$N, 31)
  expect_equal(unname(fe$Ti["31"]), 1)
})

test_that("residual maker A is symmetric idempotent with trace n - N - p", {
  d <- srt(mk_panel(6, 4, seed = 4))
  D <- stats::model.matrix(~ 0 + factor(id), d)
  Q <- diag(nrow(d)) - D %*% solve(crossprod(D), t(D))
  X <- cbind(d$x1, d$x2)
  QX <- Q %*% X
  A <- Q - QX %*% solve(crossprod(X, QX), t(QX))
  expect_lt(max(abs(A - t(A))), 1e-10)
  expect_lt(max(abs(A %*% A - A)), 1e-10)
  expect_lt(abs(sum(diag(A)) - (24 - 6 - 2)), 1e-10)
  expect_equal(df.residual(panel_fe(f0, d, "id", "t")), 16)
})

test_that("sigma2_eps is unbiased (Monte Carlo)", {
  skip_on_cran()
  fs <- frame_of(mk_panel(6, 4, seed = 4))
  set.seed(21)
  a <- rnorm(fs$N)[fs$g]
  base <- drop(fs$Z %*% c(1, 0.5, -0.8)) + a
  s2 <- vapply(seq_len(2000), function(r) {
    fs$y <- base + rnorm(fs$n, sd = 1.5)
    fit_within(fs)$sigma2[["idios"]]
  }, 0)
  expect_lt(abs(mean(s2) - 2.25), 4 * stats::sd(s2) / sqrt(length(s2)))
})

test_that("with T = 2, FD = within and FD with intercept = two-way within", {
  S <- panel_S()
  expect_lt(md(coef(panel_fd(y ~ x1 + x2 - 1, S, "id", "t")),
               coef(panel_fe(f0, S, "id", "t"))), 1e-10)
  fd <- panel_fd(f0, S, "id", "t")
  expect_lt(md(coef(fd)[c("x1", "x2")],
               coef(panel_fe(f0, S, "id", "t", effect = "twoways"))), 1e-10)
})

test_that("balanced two-way closed form equals dummy regression residuals", {
  p <- panel_data(panel_B(), "id", "t")
  tw <- panel_transform(p, c("y", "x1", "x2"), "twoway")
  for (v in c("y", "x1", "x2")) {
    r <- stats::residuals(stats::lm(p[[v]] ~ factor(p$id) + factor(p$t)))
    expect_lt(md(tw[, v], r), 1e-10)
    expect_lt(max(abs(tapply(tw[, v], p$id, mean))), 1e-12)
    expect_lt(max(abs(tapply(tw[, v], p$t, mean))), 1e-12)
  }
})

test_that("alternating projections converge to M12 on U; closed form does not", {
  p <- panel_data(panel_U(), "id", "t")
  expect_equal(n_components(match(p$id, unique(p$id)), p$t), 1L)
  vars <- c("y", "x1", "x2")
  tw <- panel_transform(p, vars, "twoway", tol = 1e-12)
  q <- unclass_panel(p)
  for (v in vars) {
    r <- stats::residuals(stats::lm(q[[v]] ~ factor(q$id) + factor(q$t)))
    expect_lt(md(tw[, v], r), 1e-8)
    cf <- q[[v]] - stats::ave(q[[v]], q$id) - stats::ave(q[[v]], q$t) + mean(q[[v]])
    expect_gt(md(cf, r), 1e-4)
  }
  q2 <- q
  q2[vars] <- as.data.frame(tw)
  tw2 <- panel_transform(panel_data(q2, "id", "t"), vars, "twoway", tol = 1e-12)
  expect_lt(md(tw2, tw), 1e-8)
})

test_that("quasi-demeaning equals GLS with Omega_i", {
  for (d in list(panel_B(), panel_U())) {
    re <- panel_re(f0, d, "id", "t")
    fs <- frame_of(d)
    s2e <- re$sigma2[["idios"]]
    s2a <- re$sigma2[["id"]]
    A <- 0
    b <- 0
    for (i in seq_len(fs$N)) {
      r <- fs$g == i
      Zi <- fs$Z[r, , drop = FALSE]
      Oi <- s2e * diag(sum(r)) + s2a
      Oinv <- solve(Oi)
      A <- A + crossprod(Zi, Oinv %*% Zi)
      b <- b + crossprod(Zi, Oinv %*% fs$y[r])
    }
    expect_lt(md(coef(re), solve(A, b)), 1e-10)
    Ti <- fs$Ti[1]
    th <- 1 - sqrt(s2e / (Ti * s2a + s2e))
    expect_lt(abs(th - unname(re$theta[1])), 1e-12)
    M <- diag(Ti) - th * matrix(1 / Ti, Ti, Ti)
    Om <- s2e * diag(Ti) + s2a
    expect_lt(max(abs(crossprod(M) - s2e * solve(Om))), 1e-10)
  }
})

test_that("RE is a matrix-weighted average of between and within; limits", {
  d <- panel_B()
  fs <- frame_of(d)
  re <- panel_re(f0, d, "id", "t")
  fe <- panel_fe(f0, d, "id", "t")
  be <- panel_between(f0, d, "id", "t")
  X <- fs$Z[, c("x1", "x2")]
  Xbar <- gmean(X, fs$g, fs$Ti)
  Wxx <- crossprod(X - Xbar)
  xb <- rowsum(X, fs$g) / fs$Ti
  xc <- sweep(xb, 2L, colMeans(X))
  Bxx <- crossprod(xc)
  TT <- fs$Tn
  psi <- (1 - unname(re$theta))^2
  rhs <- Wxx %*% coef(fe) + psi * TT * Bxx %*% coef(be)[c("x1", "x2")]
  expect_lt(md(solve(Wxx + psi * TT * Bxx, rhs), coef(re)[c("x1", "x2")]), 1e-10)
  p0 <- fit_random_theta(fs, rep(0, fs$N))
  expect_lt(md(coef(p0), coef(panel_pooled(f0, d, "id", "t"))), 1e-10)
  p1 <- fit_random_theta(fs, rep(0.9999, fs$N))
  expect_lt(md(coef(p1)[c("x1", "x2")], coef(fe)), 1e-6)
})

test_that("balanced tau = T k and the original Swamy-Arora form", {
  d <- panel_B()
  re <- panel_re(f0, d, "id", "t")
  be <- panel_between(f0, d, "id", "t")
  expect_lt(abs(re$ercomp$tau - 12 * 3), 1e-10)
  s2B <- sum(residuals(be)^2) / df.residual(be)
  expect_lt(abs(re$sigma2[["id"]] - max(0, s2B - re$sigma2[["idios"]] / 12)), 1e-10)
})

test_that("traces of R and R D D' in an unbalanced panel", {
  d <- srt(mk_panel(8, 5, unbal = TRUE, seed = 11))
  fs <- frame_of(d)
  expect_false(fs$balanced)
  D <- stats::model.matrix(~ 0 + factor(id), d)
  P <- D %*% solve(crossprod(D), t(D))
  Z <- fs$Z
  PZ <- P %*% Z
  R <- P - PZ %*% solve(crossprod(Z, PZ), t(PZ))
  comp <- swar_components(fs)
  expect_lt(abs(sum(diag(R)) - (fs$N - 3)), 1e-10)
  expect_lt(abs(sum(diag(R %*% D %*% t(D))) - (fs$n - comp$tau)), 1e-10)
})

test_that("truncation at zero gives pooled OLS (D, DU)", {
  for (d in list(panel_D(), panel_DU())) {
    re <- panel_re(f0, d, "id", "t")
    expect_lt(re$ercomp$sigma2_alpha_raw, 0)
    expect_equal(re$sigma2[["id"]], 0)
    expect_true(all(re$theta == 0))
    po <- panel_pooled(f0, d, "id", "t")
    expect_lt(md(coef(re), coef(po)), 1e-10)
    expect_lt(md(vcov(re), vcov(po)), 1e-10)
    expect_match(re$notes, "sigma2_alpha estimated as 0")
    h <- muffle_pd(panel_hausman(panel_fe(f0, d, "id", "t"), re))
    expect_true(is.finite(h$statistic))
    if (requireNamespace("plm", quietly = TRUE)) {
      pd <- plm::pdata.frame(d, index = c("id", "t"))
      ph <- plm::phtest(plm::plm(f0, pd, model = "within"),
                        plm::plm(f0, pd, model = "random"))
      expect_lt(abs(h$statistic - ph$statistic), 1e-8)
    }
  }
  expect_lt(abs(panel_re(f0, panel_D(), "id", "t")$ercomp$sigma2_alpha_raw + 0.049), 1e-3)
})

test_that("untruncated sigma2_alpha is unbiased (Monte Carlo, unbalanced)", {
  skip_on_cran()
  fs <- frame_of(panel_U())
  base <- drop(fs$Z %*% c(1, 0.5, -0.8))
  set.seed(22)
  s2a <- vapply(seq_len(1000), function(r) {
    fs$y <- base + rnorm(fs$N, sd = sqrt(0.5))[fs$g] + rnorm(fs$n)
    swar_components(fs)$sigma2_alpha_raw
  }, 0)
  expect_lt(abs(mean(s2a) - 0.5), 4 * stats::sd(s2a) / sqrt(length(s2a)))
})

test_that("Mundlak slopes equal within for any theta (B, U; with w)", {
  for (f in list(f0, y ~ x1 + x2 + w)) {
    for (d in list(panel_B(), panel_U())) {
      fe <- suppressMessages(panel_fe(f, d, "id", "t"))
      for (th in c("swar", "pooled")) {
        mu <- panel_mundlak(f, d, "id", "t", theta = th)
        expect_lt(md(coef(mu)[c("x1", "x2")], coef(fe)), 1e-10)
      }
      fs <- frame_of(d, f)
      set.seed(9)
      mu <- fit_mundlak_theta(fs, stats::runif(fs$N, 0, 0.95))
      expect_lt(md(coef(mu)[c("x1", "x2")], coef(fe)), 1e-10)
    }
  }
})

test_that("Mundlak negative control: means from the full data break the identity", {
  d <- srt(panel_U())
  set.seed(10)
  d$x1[sample(nrow(d), 25)] <- NA
  fe <- panel_fe(f0, d, "id", "t")
  mu <- panel_mundlak(f0, d, "id", "t")
  expect_lt(md(coef(mu)[c("x1", "x2")], coef(fe)), 1e-10)
  expect_equal(nobs(mu), nrow(d) - 25)
  d$m1 <- stats::ave(d$x1, d$id, FUN = function(v) mean(v, na.rm = TRUE))
  d$m2 <- stats::ave(d$x2, d$id)
  bad <- panel_re(y ~ x1 + x2 + m1 + m2, d, "id", "t")
  expect_gt(md(coef(bad)[c("x1", "x2")], coef(fe)), 1e-6)
})

test_that("xi = between - within (B); weighted between on U", {
  d <- panel_B()
  mu <- panel_mundlak(f0, d, "id", "t")
  be <- panel_between(f0, d, "id", "t")
  fe <- panel_fe(f0, d, "id", "t")
  expect_lt(md(coef(mu)[c("x1.mean", "x2.mean")],
               coef(be)[c("x1", "x2")] - coef(fe)), 1e-10)
  d <- panel_U()
  fs <- frame_of(d)
  mu <- panel_mundlak(f0, d, "id", "t")
  th <- entity_theta(mu, fs)
  yb <- as.vector(rowsum(fs$y, fs$g)) / fs$Ti
  xb <- rowsum(fs$Z[, c("x1", "x2")], fs$g) / fs$Ti
  wl <- stats::lm(yb ~ xb, weights = fs$Ti * (1 - th)^2)
  cm <- coef(mu)
  expect_lt(md(c(cm[1], cm[c("x1", "x2")] + cm[c("x1.mean", "x2.mean")]), coef(wl)),
            1e-10)
})

test_that("Mundlak variance blocks and residual decomposition (B, U)", {
  for (d in list(panel_B(), panel_U())) {
    fs <- frame_of(d)
    mu <- panel_mundlak(f0, d, "id", "t", vcov = "cluster")
    fe <- panel_fe(f0, d, "id", "t", vcov = "cluster")
    b <- c("x1", "x2")
    expect_lt(md(vcov(mu)[b, b], vcov(fe)), 1e-10)
    X <- fs$Z[, b]
    Xw <- X - gmean(X, fs$g, fs$Ti)
    s2 <- sum(residuals(mu)^2) / df.residual(mu)
    expect_lt(md(vcov(mu, type = "conventional")[b, b], s2 * solve(crossprod(Xw))), 1e-10)
    th <- entity_theta(mu, fs)
    yb <- as.vector(rowsum(fs$y, fs$g)) / fs$Ti
    xb <- rowsum(X, fs$g) / fs$Ti
    r <- residuals(stats::lm(yb ~ xb, weights = fs$Ti * (1 - th)^2))
    expect_lt(md(residuals(mu), residuals(fe) + ((1 - th) * r)[fs$g]), 1e-10)
  }
})

test_that("Mundlak with period means reproduces two-way within", {
  d <- srt(panel_U())
  m <- panel_mundlak(f0, d, "id", "t", time_effects = TRUE)
  fe2 <- panel_fe(f0, d, "id", "t", effect = "twoways")
  expect_lt(md(coef(m)[c("x1", "x2")], coef(fe2)), 1e-8)
  d$x1m <- stats::ave(d$x1, d$id)
  d$x2m <- stats::ave(d$x2, d$id)
  nomeans <- panel_re(y ~ x1 + x2 + x1m + x2m + factor(t), d, "id", "t")
  expect_gt(md(coef(nomeans)[c("x1", "x2")], coef(fe2)), 1e-4)
  B <- panel_B()
  mb <- panel_mundlak(f0, B, "id", "t", time_effects = TRUE)
  expect_true(all(paste0(".period", 2:12, ".mean") %in% mb$aliased))
  expect_lt(md(coef(mb)[c("x1", "x2")],
               coef(panel_fe(f0, B, "id", "t", effect = "twoways"))), 1e-8)
})

test_that("forms of the regression-based Hausman test", {
  for (d in list(panel_B(), panel_U())) {
    fs <- frame_of(d)
    th <- swar_components(fs)$theta_i
    for (vt in c("conventional", "cluster")) {
      aux <- hausman_aux(fs, th, "quasi", vt)
      mu <- fit_mundlak_theta(fs, th, vt)
      expect_lt(md(aux$gamma, -coef(mu)[c("x1.mean", "x2.mean")]), 1e-8)
      h <- panel_hausman(f0, d, "id", "t", method = "regression", vcov = vt)
      expect_lt(abs(aux$statistic - h$statistic), 1e-8)
    }
  }
  # (b) balanced: b_W - b_RE = -Lambda xi
  d <- panel_B()
  fs <- frame_of(d)
  re <- panel_re(f0, d, "id", "t")
  fe <- panel_fe(f0, d, "id", "t")
  mu <- panel_mundlak(f0, d, "id", "t")
  X <- fs$Z[, c("x1", "x2")]
  Wxx <- crossprod(X - gmean(X, fs$g, fs$Ti))
  Bxx <- crossprod(sweep(rowsum(X, fs$g) / fs$Ti, 2L, colMeans(X)))
  psi <- (1 - unname(re$theta))^2
  Lam <- solve(Wxx + psi * 12 * Bxx, psi * 12 * Bxx)
  expect_lt(md(coef(fe) - coef(re)[c("x1", "x2")],
               -Lam %*% coef(mu)[c("x1.mean", "x2.mean")]), 1e-10)
  # (c) unbalanced: the two intercept conventions differ
  U <- panel_U()
  hq <- panel_hausman(f0, U, "id", "t", method = "regression")
  hc <- panel_hausman(f0, U, "id", "t", method = "regression", aux_intercept = "constant")
  expect_gt(abs(hq$statistic - hc$statistic), 1e-6)
  if (requireNamespace("plm", quietly = TRUE)) {
    ph <- plm::phtest(f0, data = plm::pdata.frame(U, index = c("id", "t")), method = "aux")
    expect_lt(abs(hc$statistic - ph$statistic), 1e-8)
  }
})

test_that("mean group variance identity (L, LU)", {
  for (d in list(panel_L(), panel_LU())) {
    m <- panel_mg(f0, d, "id", "t")
    expect_lt(md(vcov(m), stats::var(t(m$indcoef)) / m$N), 1e-12)
    expect_lt(md(coef(m), rowMeans(m$indcoef)), 1e-12)
  }
})

test_that("mean group variance is unbiased (slow Monte Carlo)", {
  skip_on_cran()
  fs <- frame_of(mk_panel(20, 8, seed = 12))
  set.seed(23)
  sdi <- stats::runif(fs$N, 0.5, 2)             # heteroskedastic entities
  R <- 600
  out <- vapply(seq_len(R), function(r) {
    b1 <- 0.5 + rnorm(fs$N, sd = 0.3)            # random coefficients
    fs$y <- 1 + b1[fs$g] * fs$Z[, "x1"] - 0.8 * fs$Z[, "x2"] +
      rnorm(fs$n, sd = sdi[fs$g])
    m <- fit_mg(fs)
    c(m$coefficients[["x1"]], m$vcov["x1", "x1"])
  }, c(0, 0))
  v_mc <- stats::var(out[1, ])
  se <- sqrt(stats::var(out[2, ]) / R + 2 * v_mc^2 / (R - 1))
  expect_lt(abs(mean(out[2, ]) - v_mc), 4 * se)
})

test_that("incidental parameters, E(q_W / n) = (n - N - p) / n (Monte Carlo)", {
  skip_on_cran()
  d <- srt(mk_panel(400, 2, seed = 5))
  set.seed(24)
  a <- rnorm(400)[d$id]
  base <- 1 + 0.5 * d$x1 - 0.8 * d$x2 + a
  n <- nrow(d)
  ml <- vapply(seq_len(500), function(r) {
    d$y <- base + rnorm(n)
    fe <- panel_fe(f0, d, "id", "t")
    fe$sigma2[["idios"]] * df.residual(fe) / n
  }, 0)
  se <- stats::sd(ml) / sqrt(length(ml))
  expect_lt(abs(mean(ml) - (n - 400 - 2) / n), 4 * se)
  expect_gt((1 - mean(ml)) / se, 20)
})

test_that("CD statistic, balanced closed form and pairwise form", {
  L <- srt(panel_L())
  cd_wide <- function(res) {
    rho <- stats::cor(matrix(res, nrow = 20))
    sqrt(2 * 20 / (25 * 24)) * sum(rho[lower.tri(rho)])
  }
  mg <- panel_mg(f0, L, "id", "t")
  expect_lt(abs(panel_cd(f0, L, "id", "t")$statistic - cd_wide(residuals(mg))), 1e-10)
  fe <- panel_fe(f0, L, "id", "t")
  expect_lt(abs(panel_cd(fe)$statistic - cd_wide(residuals(fe))), 1e-10)
  # LU: pairwise formula over common periods
  LU <- srt(panel_LU())
  e <- residuals(panel_mg(f0, LU, "id", "t"))
  ids <- unique(LU$id)
  S <- 0
  P <- 0
  for (a in 1:(length(ids) - 1)) for (b in (a + 1):length(ids)) {
    ia <- LU$id == ids[a]
    ib <- LU$id == ids[b]
    cm <- intersect(LU$t[ia], LU$t[ib])
    if (length(cm) >= 2) {
      S <- S + sqrt(length(cm)) * stats::cor(e[ia][match(cm, LU$t[ia])],
                                             e[ib][match(cm, LU$t[ib])])
      P <- P + 1
    }
  }
  expect_lt(abs(panel_cd(f0, LU, "id", "t")$statistic - S / sqrt(P)), 1e-10)
  # a pair with a single common period is omitted with a warning
  set.seed(13)
  d <- data.frame(id = rep(1:4, c(6, 6, 5, 2)),
                  t = c(1:6, 1:6, 2:6, 1:2))
  d$x <- rnorm(nrow(d))
  d$y <- d$x + rnorm(nrow(d))
  po <- panel_pooled(y ~ x, d, "id", "t")
  expect_warning(cd <- panel_cd(po), "fewer than 2 common periods")
  expect_equal(cd$pairs, 5)
  expect_equal(cd$pairs_omitted, 1)
  e <- residuals(po)
  S <- 0
  for (pr in list(c(1, 2), c(1, 3), c(1, 4), c(2, 3), c(2, 4))) {
    ia <- d$id == pr[1]
    ib <- d$id == pr[2]
    cm <- intersect(d$t[ia], d$t[ib])
    S <- S + sqrt(length(cm)) * stats::cor(e[ia][match(cm, d$t[ia])],
                                           e[ib][match(cm, d$t[ib])])
  }
  expect_lt(abs(cd$statistic - S / sqrt(5)), 1e-10)
})

test_that("Hausman bookkeeping (time-invariant regressor, order, scale)", {
  for (d in list(panel_B(), panel_U())) {
    h0 <- muffle_pd(panel_hausman(y ~ x1 + x2, d, "id", "t"))
    hw <- muffle_pd(panel_hausman(y ~ x1 + x2 + w, d, "id", "t"))
    expect_equal(unname(hw$parameter), 2)
    r0 <- panel_hausman(y ~ x1 + x2, d, "id", "t", method = "regression", vcov = "cluster")
    rw <- panel_hausman(y ~ x1 + x2 + w, d, "id", "t", method = "regression", vcov = "cluster")
    expect_equal(unname(rw$parameter), 2)
    ho <- muffle_pd(panel_hausman(y ~ x2 + x1, d, "id", "t"))
    ro <- panel_hausman(y ~ x2 + x1, d, "id", "t", method = "regression", vcov = "cluster")
    d$x1 <- 10 * d$x1
    hs <- muffle_pd(panel_hausman(y ~ x1 + x2, d, "id", "t"))
    rs <- panel_hausman(y ~ x1 + x2, d, "id", "t", method = "regression", vcov = "cluster")
    expect_lt(abs(ho$statistic - h0$statistic), 1e-8)
    expect_lt(abs(hs$statistic - h0$statistic), 1e-8)
    expect_lt(abs(ro$statistic - r0$statistic), 1e-8)
    expect_lt(abs(rs$statistic - r0$statistic), 1e-8)
  }
})

test_that("results do not depend on the input row order", {
  U <- panel_U()
  set.seed(14)
  Up <- U[sample(nrow(U)), ]
  LU <- panel_LU()
  LUp <- LU[sample(nrow(LU)), ]
  fits <- list(
    function(d) panel_pooled(f0, d, "id", "t"),
    function(d) panel_fe(f0, d, "id", "t"),
    function(d) panel_fe(f0, d, "id", "t", effect = "twoways"),
    function(d) panel_between(f0, d, "id", "t", vcov = "cluster"),
    function(d) panel_fd(f0, d, "id", "t"),
    function(d) panel_re(f0, d, "id", "t", vcov = "cluster_ss"),
    function(d) panel_mundlak(f0, d, "id", "t", time_effects = TRUE))
  for (fn in fits) {
    a <- fn(U)
    b <- fn(Up)
    expect_lt(md(coef(a), coef(b)), 1e-12)
    expect_lt(md(vcov(a), vcov(b)), 1e-12)
    expect_lt(md(residuals(a), residuals(b)), 1e-12)
  }
  for (fn in list(panel_mg, panel_ccemg)) {
    a <- fn(f0, LU, "id", "t")
    b <- fn(f0, LUp, "id", "t")
    expect_lt(md(coef(a), coef(b)), 1e-12)
    expect_lt(md(vcov(a), vcov(b)), 1e-12)
  }
  expect_lt(abs(muffle_pd(panel_hausman(f0, U, "id", "t"))$statistic -
                  muffle_pd(panel_hausman(f0, Up, "id", "t"))$statistic), 1e-12)
  expect_lt(abs(panel_hausman(f0, U, "id", "t", method = "regression")$statistic -
                  panel_hausman(f0, Up, "id", "t", method = "regression")$statistic), 1e-12)
  expect_lt(abs(panel_cd(f0, LU, "id", "t")$statistic -
                  panel_cd(f0, LUp, "id", "t")$statistic), 1e-12)
})

test_that("robust between variance is HC0 / HC1 of the entity-mean regression", {
  for (d in list(panel_B(), panel_U())) {
    fs <- frame_of(d)
    Wm <- rowsum(fs$Z, fs$g) / fs$Ti
    yb <- as.vector(rowsum(fs$y, fs$g)) / fs$Ti
    b1 <- panel_between(f0, d, "id", "t", vcov = "cluster")
    b2 <- panel_between(f0, d, "id", "t", vcov = "cluster_ss")
    A <- solve(crossprod(Wm))
    e <- drop(yb - Wm %*% (A %*% crossprod(Wm, yb)))
    V0 <- A %*% crossprod(Wm * e) %*% A
    expect_lt(md(vcov(b1), V0), 1e-10)
    expect_lt(md(vcov(b2), V0 * fs$N / (fs$N - 3)), 1e-10)
  }
})

test_that("robust between variance against sandwich::vcovHC (B, U)", {
  skip_if_not_installed("sandwich")
  for (d in list(panel_B(), panel_U())) {
    fs <- frame_of(d)
    Wm <- rowsum(fs$Z, fs$g) / fs$Ti
    yb <- as.vector(rowsum(fs$y, fs$g)) / fs$Ti
    m <- stats::lm(yb ~ Wm[, -1])
    expect_lt(md(vcov(panel_between(f0, d, "id", "t", vcov = "cluster")),
                 sandwich::vcovHC(m, type = "HC0")), 1e-10)
    expect_lt(md(vcov(panel_between(f0, d, "id", "t", vcov = "cluster_ss")),
                 sandwich::vcovHC(m, type = "HC1")), 1e-10)
  }
})
