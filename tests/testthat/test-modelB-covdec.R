# Outcome-scale covariance decomposition of dependence(): closed forms,
# independence limits and a check against large simulated samples from
# panel_mcopula_sim().

# A fit object with the structure of the model and the parameters set to the
# true values of panel_mcopula_truth(): all parameters fixed at the truth
# (fast), or estimated and then replaced by the truth (keeps a variance).
fit_at_truth <- function(margins, copula = "gaussian", rotation = 0, pivot = 2,
                         natural = NULL, N = 40, seed = 1, fix = TRUE) {
  K <- length(margins)
  tr <- panel_mcopula_truth(margins, copula, rotation, pivot, natural = natural)
  d <- panel_mcopula_sim(N, 3, truth = tr, seed = seed)
  fit <- fit_sim(d, margins, copula = copula, rotation = rotation,
                 pivot = if (K == 3L) pivot, method = "ifm",
                 fixed = if (fix) tr$link, n_starts = c(margin = 1, dep = 1),
                 control = list(quad_check = FALSE))
  fit$par[] <- tr$link[names(fit$par)]
  fit
}

cov_est <- function(dep, pair) {
  e <- dep[dep$pair == pair & grepl("^cov_", dep$measure), ]
  stats::setNames(e$estimate, e$measure)
}

test_that("covariance decomposition: Gaussian-Gaussian closed form", {
  fit <- fit_at_truth(c("gaussian", "gaussian"), N = 20)
  dep <- dependence(fit, se = FALSE)
  e <- cov_est(dep, "y1-y2")
  pp <- .mcop_parts(fit$par, fit)
  # persistent layer Sigma_b[1, 2]; period layer sigma_1 sigma_2 rho
  expect_equal(e[["cov_persistent"]], pp$Sigma_b[1, 2], tolerance = 1e-10)
  expect_equal(e[["cov_period"]], pp$sigma[1] * pp$sigma[2] * pp$cop$par, tolerance = 1e-7)
  expect_equal(e[["cov_total"]], e[["cov_persistent"]] + e[["cov_period"]])
  # (standard errors: test-modelB-estimands.R, dependence() measures)
})

test_that("covariance decomposition: Gaussian margins, Clayton copula (rho_eps)", {
  skip_on_cran()
  fc <- fit_at_truth(c("gaussian", "gaussian"), "clayton")
  pc <- .mcop_parts(fc$par, fc)
  ec <- colMeans(.mcop_cov_rows(fc$par, fc, 1L, 2L, .mcop_rows(fc), 31L))
  re <- .mcop_rho_eps(.mcop_pairC(pc$cop))
  expect_lt(abs(ec[["period"]] - pc$sigma[1] * pc$sigma[2] * re), 1e-5)
  expect_equal(ec[["persistent"]], pc$Sigma_b[1, 2], tolerance = 1e-10)
})

test_that("covariance decomposition: probit-probit closed form and independence limits", {
  skip_on_cran()   # 1.4 s in CRAN mode
  fit <- fit_pp()$fit
  rows <- .mcop_rows(fit)
  cd <- function(p) colMeans(.mcop_cov_rows(p, fit, 1L, 2L, rows, 21L))
  e <- cd(fit$par)
  pp <- .mcop_parts(fit$par, fit)
  xb <- .mcop_xb_rows(fit$par, fit, rows)
  S <- pp$Sigma_b
  s1 <- sqrt(1 + S[1, 1]); s2 <- sqrt(1 + S[2, 2])
  pr <- stats::pnorm(xb[, 1] / s1) * stats::pnorm(xb[, 2] / s2)
  tot <- mean(.mcop_phi2(xb[, 1] / s1, xb[, 2] / s2, (S[1, 2] + pp$cop$par) / (s1 * s2)) - pr)
  pers <- mean(.mcop_phi2(xb[, 1] / s1, xb[, 2] / s2, S[1, 2] / (s1 * s2)) - pr)
  expect_lt(abs(e[["total"]] - tot), 2e-6)
  expect_lt(abs(e[["persistent"]] - pers), 1e-9)
  # independence limits: copula correlation 0 -> no period layer; random
  # effects uncorrelated -> no persistent layer; both -> no covariance
  p0 <- fit$par
  p0[["cop12:z_rho"]] <- 0
  e0 <- cd(p0)
  expect_identical(e0[["period"]], 0)
  expect_equal(e0[["persistent"]], e[["persistent"]])
  p1 <- fit$par
  p1[["re:z_12"]] <- 0
  e1 <- cd(p1)
  expect_lt(abs(e1[["persistent"]]), 1e-13)
  expect_gt(e1[["period"]], 0)
  p2 <- p0
  p2[["re:z_12"]] <- 0
  expect_lt(max(abs(cd(p2))), 1e-13)
})

test_that("covariance decomposition: the persistent layer of two counts", {
  skip_on_cran()
  fit <- fit_at_truth(c("poisson", "negbin"), "frank")
  rows <- .mcop_rows(fit)
  e <- colMeans(.mcop_cov_rows(fit$par, fit, 1L, 2L, rows, 31L))
  pp <- .mcop_parts(fit$par, fit)
  xb <- .mcop_xb_rows(fit$par, fit, rows)
  S <- pp$Sigma_b
  mu1 <- exp(xb[, 1] + S[1, 1] / 2); mu2 <- exp(xb[, 2] + S[2, 2] / 2)
  # two log-normal factors: mu_k mu_l (exp(sigma_b,kl) - 1)
  expect_lt(abs(e[["persistent"]] / mean(mu1 * mu2 * (exp(S[1, 2]) - 1)) - 1), 1e-9)
  # independence copula: no period layer
  fi <- fit_at_truth(c("poisson", "negbin"), "independence")
  ei <- colMeans(.mcop_cov_rows(fi$par, fi, 1L, 2L, .mcop_rows(fi), 15L))
  expect_identical(ei[["period"]], 0)
})

# Reference in R of the compiled period layer (src/covdec.cpp), written as the
# direct double loop over the two measures of the first implementation: every
# point is interpolated on its own (Catmull-Rom in each coordinate), and the
# upper tail of a count distribution below 1e-6 is taken from R at every
# support point. The compiled code interpolates once per table column and run
# of nodes, and takes the tail from R again after at most 64 updates; the
# two must agree.
# accumulate = TRUE (large means): the distribution function
# is the sum of the probabilities from the first support point, as in the
# compiled code, instead of R's distribution function at every point (the two
# differ by up to 4e-10 in the period layer when the mean is in the
# thousands); the support is then built from vectors, and it starts where the
# compiled code starts when the probability at 0 underflows.
# zmin (with accumulate = TRUE): count points with a normal score below zmin
# are dropped, to measure what the scores between -L and zmin contribute.
ref_covdec <- function(tab, etak, etal, bk, bl, w, mk, ml, accumulate = FALSE, zmin = -Inf) {
  G <- tab$G; lo <- tab$lo; h <- tab$h; L <- lo + (G - 1) * h
  cr <- function(x) {
    u <- (x - lo) / h
    i <- max(min(floor(u), G - 2), 0)
    t <- u - i
    list(i = i, w = 0.5 * c(-t + 2 * t^2 - t^3, 2 - 5 * t^2 + 3 * t^3, t + 4 * t^2 - 3 * t^3,
                            -t^2 + t^3))
  }
  interp <- function(Fm, x, y) {
    a <- cr(x); b <- cr(y)
    sum(outer(a$w, b$w) * Fm[a$i + 2:5, b$i + 2:5])
  }
  # sum_a sum_b mx[a] my[b] interp(Fm, x[a], y[b]) with vectors (accumulate =
  # TRUE: a count support with a large mean has 1e3 to 1e6 points)
  interp_sum <- function(Fm, x, mx, y, my) {
    st <- function(v) {
      u <- (v - lo) / h
      i <- pmax(pmin(floor(u), G - 2), 0)
      t <- u - i
      list(i = i, w = 0.5 * cbind(-t + 2 * t^2 - t^3, 2 - 5 * t^2 + 3 * t^3,
                                  t + 4 * t^2 - 3 * t^3, -t^2 + t^3))
    }
    if (!length(x) || !length(y)) return(0)
    a <- st(x); b <- st(y)
    tot <- 0
    for (s in 1:4) for (t in 1:4)
      tot <- tot + sum((mx * a$w[, s]) *
                         (Fm[a$i + 1 + s, b$i + 1 + t, drop = FALSE] %*% (my * b$w[, t])))
    tot
  }
  counts_acc <- function(type, mu, r) {
    dfun <- function(a) if (type == 3L) stats::dpois(a, mu) else stats::dnbinom(a, size = r, mu = mu)
    pfun <- function(a, lower = TRUE) if (type == 3L) stats::ppois(a, mu, lower.tail = lower) else
      stats::pnbinom(a, size = r, mu = mu, lower.tail = lower)
    qfun <- function(p, lower = TRUE) if (type == 3L) stats::qpois(p, mu, lower.tail = lower) else
      stats::qnbinom(p, size = r, mu = mu, lower.tail = lower)
    sd <- if (type == 3L) sqrt(mu) else sqrt(mu + mu^2 / r)
    a0 <- max(0, floor(mu - 12 * sd))
    # the start of the compiled code: moved to a quantile below the tables
    # when the probability at a0 underflows or the support is wide
    if (dfun(a0) < 1e-290 || 40 * sd > 1e6) a0 <- max(a0, qfun(1e-3 * 0.99 * stats::pnorm(-L)))
    a <- seq(a0, qfun(1e-11, lower = FALSE) + 5)
    Fa <- (if (a0 > 0) pfun(a0 - 1) else 0) + cumsum(dfun(a))
    Sa <- 1 - Fa
    tl <- Fa > 0.5 & Sa < 1e-6
    Sa[tl] <- pfun(a[tl], lower = FALSE)       # the upper tail from R at every tail point
    keep <- seq_len(which(Sa < 1e-10)[1L] - 1L)
    Fa <- Fa[keep]; Sa <- Sa[keep]
    z <- ifelse(Fa < 0.5, stats::qnorm(Fa), -stats::qnorm(Sa))
    z <- z[z >= zmin]
    list(leb = FALSE, z = z, m = rep(1, length(z)))
  }
  counts <- function(type, mu, r) {
    if (accumulate) return(counts_acc(type, mu, r))
    sd <- if (type == 3L) sqrt(mu) else sqrt(mu + mu^2 / r)
    a0 <- max(0, floor(mu - 12 * sd))
    z <- numeric(0)
    a <- a0
    repeat {
      Fa <- if (type == 3L) stats::ppois(a, mu) else stats::pnbinom(a, size = r, mu = mu)
      Sa <- if (type == 3L) stats::ppois(a, mu, lower.tail = FALSE) else
        stats::pnbinom(a, size = r, mu = mu, lower.tail = FALSE)
      if (Sa < 1e-10) break
      if (Fa > 0) z <- c(z, if (Fa < 0.5) stats::qnorm(Fa) else -stats::qnorm(Sa))
      a <- a + 1
    }
    list(leb = FALSE, z = z, m = rep(1, length(z)))
  }
  meas <- function(mp, eta) switch(as.character(mp$type),
    "0" = list(leb = TRUE, c = -L, scale = mp$sigma),
    "5" = list(leb = TRUE, c = -eta / mp$sigma, scale = mp$sigma),
    "1" = list(leb = FALSE, z = -eta, m = 1),
    "2" = list(leb = FALSE, z = mp$kappa - eta, m = mp$gaps),
    "3" = counts(3L, exp(eta), 1),
    "4" = counts(4L, exp(eta), 1 / mp$alpha))
  vapply(seq_along(etak), function(i) {
    acc <- 0
    for (q in seq_along(w)) {
      Mk <- meas(mk, etak[i] + bk[q]); Ml <- meas(ml, etal[i] + bl[q])
      cv <- 0
      if (accumulate && !(Mk$leb && Ml$leb)) {
        if (Mk$leb) {
          kb <- abs(Ml$z) < L
          if (Mk$c < L) cv <- Mk$scale * interp_sum(tab$R2, max(Mk$c, -L), 1, Ml$z[kb], Ml$m[kb])
        } else if (Ml$leb) {
          ka <- abs(Mk$z) < L
          if (Ml$c < L) cv <- Ml$scale * interp_sum(tab$R1, Mk$z[ka], Mk$m[ka], max(Ml$c, -L), 1)
        } else {
          ka <- abs(Mk$z) < L; kb <- abs(Ml$z) < L
          cv <- interp_sum(tab$D, Mk$z[ka], Mk$m[ka], Ml$z[kb], Ml$m[kb])
        }
      } else if (Mk$leb && Ml$leb) {
        if (Mk$c < L && Ml$c < L)
          cv <- Mk$scale * Ml$scale * interp(tab$T, max(Mk$c, -L), max(Ml$c, -L))
      } else if (Mk$leb) {
        if (Mk$c < L) for (b in which(abs(Ml$z) < L))
          cv <- cv + Ml$m[b] * Mk$scale * interp(tab$R2, max(Mk$c, -L), Ml$z[b])
      } else if (Ml$leb) {
        if (Ml$c < L) for (a in which(abs(Mk$z) < L))
          cv <- cv + Mk$m[a] * Ml$scale * interp(tab$R1, Mk$z[a], max(Ml$c, -L))
      } else {
        for (a in which(abs(Mk$z) < L)) for (b in which(abs(Ml$z) < L))
          cv <- cv + Mk$m[a] * Ml$m[b] * interp(tab$D, Mk$z[a], Ml$z[b])
      }
      acc <- acc + w[q] * cv
    }
    acc
  }, 0)
}

test_that("compiled period layer equals the direct double loop (count margins, long tails)", {
  skip_on_cran()
  chk <- function(margins, copula, rotation = 0, natural = NULL, n = 3L, nq = 3L, k = 1L, l = 2L) {
    fit <- fit_at_truth(margins, copula, rotation, natural = natural, N = 8)
    pp <- .mcop_parts(fit$par, fit)
    xb <- .mcop_xb_rows(fit$par, fit, .mcop_rows(fit))[seq_len(n), , drop = FALSE]
    nd <- .mcop_cov_nodes(pp$Sigma_b[c(k, l), c(k, l)], nq)
    tb <- .mcop_cov_table(fit, pp, k, l)
    mk <- .mcop_cov_margin(fit, pp, k); ml <- .mcop_cov_margin(fit, pp, l)
    cpp <- .mcop_covdec_call(tb, xb[, k], xb[, l], nd$B[, 1L], nd$B[, 2L], nd$w, mk, ml)
    ref <- ref_covdec(tb, xb[, k], xb[, l], nd$B[, 1L], nd$B[, 2L], nd$w, mk, ml)
    expect_true(all(ref != 0), label = paste(c(margins, copula, "reference is not zero"), collapse = " "))
    expect_lt(max(abs(cpp - ref) / abs(ref)), 1e-12,
              label = paste(c(margins, copula, "relative difference"), collapse = " "))
    expect_lt(max(abs(cpp - ref)), 1e-12,
              label = paste(c(margins, copula, "absolute difference"), collapse = " "))
  }
  # one point on the k side (probit), a count on the l side
  chk(c("probit", "negbin"), "clayton")
  chk(c("probit", "poisson"), "frank")
  # a negative binomial with a long upper tail (alpha = 3: several hundred
  # support points between the 1 - 1e-6 and 1 - 1e-10 quantiles)
  chk(c("probit", "negbin"), "gaussian", natural = c("y2:alpha" = 3, "y2:(Intercept)" = 1.5), n = 2L)
  # several points on the k side: count-count, ordered-count
  chk(c("poisson", "negbin"), "gumbel", rotation = 180, n = 2L)
  chk(c("negbin", "probit"), "frank")
  chk(c("oprobit", "negbin"), "clayton", n = 2L)
  # Lebesgue parts with a count
  chk(c("gaussian", "negbin"), "clayton")
  chk(c("negbin", "tobit"), "gumbel")
  # the pairs without counts are untouched by the tail rule
  chk(c("tobit", "oprobit"), "frank")
  chk(c("gaussian", "tobit"), "clayton")
})

# The pieces of one period-layer evaluation at the truth of a design.
covdec_case <- function(margins, copula, rotation = 0, natural = NULL, n = 2L, nq = 3L) {
  fit <- suppressWarnings(fit_at_truth(margins, copula, rotation, natural = natural, N = 8))
  pp <- .mcop_parts(fit$par, fit)
  xb <- .mcop_xb_rows(fit$par, fit, .mcop_rows(fit))[seq_len(n), , drop = FALSE]
  nd <- .mcop_cov_nodes(pp$Sigma_b[1:2, 1:2], nq)
  list(tb = .mcop_cov_table(fit, pp, 1L, 2L), xb = xb, nd = nd,
       mk = .mcop_cov_margin(fit, pp, 1L), ml = .mcop_cov_margin(fit, pp, 2L))
}

test_that("large count means, normal scores between -8 and -4.5", {
  skip_on_cran()
  # With a mean in the hundreds or thousands the support has many points in
  # the lower tail whose normal score lies in (-8, -4.5): inside the tables,
  # so they carry mass. A rule that skipped them would move the period layer
  # by 1e-6 to 1e-3 (relative: 9e-7, 2e-6, 1e-6 in the three designs below);
  # the fixtures above, with means of 1 to 10, have no such point. The
  # reference accumulates the distribution function as the compiled code does
  # (measured relative difference: at most 1.5e-12).
  chk <- function(margins, copula, natural, lowtail, rotation = 0, n = 2L) {
    x <- covdec_case(margins, copula, rotation, natural, n = n)
    lab <- paste(c(margins, copula), collapse = " ")
    args <- list(x$tb, x$xb[, 1L], x$xb[, 2L], x$nd$B[, 1L], x$nd$B[, 2L], x$nd$w, x$mk, x$ml)
    cpp <- do.call(.mcop_covdec_call, args)
    ref <- do.call(ref_covdec, c(args, list(accumulate = TRUE)))
    expect_true(all(ref != 0), label = paste(lab, "reference is not zero"))
    expect_lt(max(abs(cpp - ref) / abs(ref)), 1e-11, label = paste(lab, "relative difference"))
    # the design reaches the scores the fixture is for: support points of the
    # count with a distribution function between pnorm(-8) and pnorm(-4.5)
    mu <- exp(x$xb[1L, lowtail])
    a <- 0:ceiling(mu)
    Fa <- if (margins[lowtail] == "poisson") stats::ppois(a, mu) else
      stats::pnbinom(a, size = 1 / (if (lowtail == 1L) x$mk else x$ml)$alpha, mu = mu)
    expect_gt(sum(Fa > stats::pnorm(-8) & Fa < stats::pnorm(-4.5)), 5L, label = paste(lab, "low scores"))
    # dropping them changes the reference by far more than the tolerance
    drop_low <- do.call(ref_covdec, c(args, list(accumulate = TRUE, zmin = -4.5)))
    expect_gt(max(abs(drop_low - ref) / abs(ref)), 1e-7, label = paste(lab, "effect of the low scores"))
  }
  chk(c("probit", "poisson"), "frank", c("y2:(Intercept)" = 5), lowtail = 2L)
  chk(c("probit", "negbin"), "gaussian",
      c("cop12:rho" = 0.9, "y2:alpha" = 1e-3, "y2:(Intercept)" = 7.5), lowtail = 2L)
  # negative dependence with a count mean of 2.6e3 and a Lebesgue part
  # (absolute effect of the low scores 1.1e-3)
  chk(c("negbin", "tobit"), "gaussian",
      c("cop12:rho" = -0.97, "y1:(Intercept)" = 8, "y1:alpha" = 0.05), lowtail = 1L, n = 1L)
})

test_that("the truncation of a count support is decided on R's upper tail", {
  # Between two values from R the upper tail is updated by subtraction. The
  # support must end exactly where R's upper tail first falls below 1e-10,
  # and the value compared with 1e-10 at that point must be one taken from R
  # (since_stop = 0), never an updated one.
  cases <- list(c(3, 0.5, 1), c(3, 30, 1), c(3, 2e3, 1), c(3, 1e-3, 1),
                c(4, 5, 1 / 3), c(4, 400, 1 / 0.05), c(4, 3e3, 1e4), c(4, 0.2, 1 / 50),
                c(4, 50, 1e-3), c(4, 2e3, 1e6), c(4, 200, 0.5), c(4, 1000, 2))
  sharp <- logical(0)
  for (cs in cases) {
    type <- as.integer(cs[1L]); mu <- cs[2L]; r <- cs[3L]
    lab <- sprintf("type %d, mean %g, size %g", type, mu, r)
    s <- .mcop_count_support_cpp(type, mu, r, 8)
    expect_true(s$done, label = lab)
    expect_identical(s$since_stop, 0L, label = paste(lab, "decided on a value from R"))
    up <- function(a) if (type == 3L) stats::ppois(a, mu, lower.tail = FALSE) else
      stats::pnbinom(a, size = r, mu = mu, lower.tail = FALSE)
    a <- as.numeric(seq(s$a0, s$a_stop + 5))
    expect_identical(s$a_stop, a[which(up(a) < 1e-10)[1L]], label = paste(lab, "truncation point"))
    expect_identical(s$tail_stop, up(s$a_stop), label = paste(lab, "tail at the truncation"))
    # the update is used: R's tail function is called at one tail point in 65,
    # and at every point whose tail is at or below 1.1e-10
    n_exact <- sum(up(a) <= 1.1e-10 * (1 + 1e-6) & a <= s$a_stop)
    expect_lte(s$tail_calls, ceiling(s$tail_points / 65) + n_exact + 2,
               label = paste(lab, "tail calls"))
    expect_gte(s$tail_calls, 1, label = lab)
    if (s$tail_points > 200) expect_lt(s$tail_calls, s$tail_points / 2, label = paste(lab, "tail calls"))
    # and it is called again after at most 64 updates, so at least once
    # per 65 tail points (without that anchor the error of the update is not
    # bounded). `sharp` is TRUE when this bound exceeds what a code without
    # the anchor would do (one call, then the points at or below 1.1e-10).
    expect_gte(s$tail_calls, floor(s$tail_points / 65), label = paste(lab, "periodic anchor"))
    sharp <- c(sharp, floor(s$tail_points / 65) > n_exact + 1)
  }
  expect_gte(sum(sharp), 3L)
  expect_error(.mcop_count_support_cpp(1L, 1, 1, 8), "type")
})

test_that("a negative binomial whose probability at 0 underflows", {
  # size 1 / alpha <= 144 puts the start of the recursion at 0, where the
  # probability (r / (r + mu))^r is 0 in double precision for a large mean;
  # the recursion stayed at 0, no support point was used and the loop ran to
  # the cap of 1e6 points ("truncated ... very large means"). The start is now
  # the quantile of a level below the table range.
  alpha <- 0.007; mu <- 5e4; r <- 1 / alpha
  expect_identical(stats::dnbinom(0, size = r, mu = mu), 0)
  s <- .mcop_count_support_cpp(4L, mu, r, 8)
  expect_true(s$moved)
  expect_true(s$done)
  expect_gt(s$a0, 0)
  # nothing with mass is left out before the start
  expect_lt(stats::pnbinom(s$a0 - 1, size = r, mu = mu), 0.99 * stats::pnorm(-8))
  expect_gt(stats::dnbinom(s$a0, size = r, mu = mu), 1e-290)
  a <- as.numeric(seq(s$a0, s$a_stop + 5))
  up <- stats::pnbinom(a, size = r, mu = mu, lower.tail = FALSE)
  expect_identical(s$a_stop, a[which(up < 1e-10)[1L]])
  Fa <- stats::pnbinom(seq(s$a0, s$a_stop - 1), size = r, mu = mu)
  expect_lt(abs(s$n_mass - sum(Fa > stats::pnorm(-8))), 3)
  # a start that does not underflow is not moved
  expect_false(.mcop_count_support_cpp(4L, 500, r, 8)$moved)
  expect_false(.mcop_count_support_cpp(3L, 5e4, 1, 8)$moved)
  expect_identical(.mcop_count_support_cpp(4L, 500, r, 8)$a0, 0)
  skip_on_cran()
  # the period layer of a probit-negative binomial pair at such a mean: no
  # truncation warning, and the value of the reference
  x <- covdec_case(c("probit", "negbin"), "gaussian",
                   natural = c("cop12:rho" = 0.6, "y2:alpha" = alpha, "y2:(Intercept)" = log(mu)),
                   n = 1L)
  expect_gt(min(exp(x$xb[, 2L])), 1e4)
  args <- list(x$tb, x$xb[, 1L], x$xb[, 2L], x$nd$B[, 1L], x$nd$B[, 2L], x$nd$w, x$mk, x$ml)
  cpp <- expect_no_warning(do.call(.mcop_covdec_call, args))
  ref <- do.call(ref_covdec, c(args, list(accumulate = TRUE)))
  expect_true(all(ref != 0))
  expect_lt(max(abs(cpp - ref) / abs(ref)), 1e-9)
  # a mean beyond the cap of 1e6 support points still warns, with the cause
  big <- args
  big[[3L]] <- big[[3L]] + log(1e5)
  expect_warning(do.call(.mcop_covdec_call, big), "truncated at 1e6 points")
})

# Large simulated panels with regressors that have no effect, so that every
# row has the same conditional covariance: the within-period sample
# covariance estimates cov_total and the across-period covariance of y_k in
# one period and y_l in another estimates cov_persistent.
sim_cov_check <- function(margins, copula, rotation = 0, pivot = 2, Nbig = 4e4) {
  K <- length(margins)
  nat <- unlist(lapply(seq_len(K), function(k)
    stats::setNames(rep(0, 4), paste0("y", k, ":", c("x1", "x2", "mean.x1", "mean.x2")))))
  fit <- fit_at_truth(margins, copula, rotation, pivot, natural = nat)
  dep <- dependence(fit, se = FALSE)
  tr <- panel_mcopula_truth(margins, copula, rotation, pivot, natural = nat)
  big <- panel_mcopula_sim(Nbig, 2, truth = tr, seed = 99)
  b1 <- big[big$time == 1, ]
  b2 <- big[big$time == 2, ]
  out <- NULL
  for (a in 1:(K - 1L)) for (b in (a + 1L):K) {
    ya <- paste0("y", a); yb <- paste0("y", b)
    ca <- function(u, v) (u - mean(u)) * (v - mean(v))
    pt <- (ca(b1[[ya]], b1[[yb]]) + ca(b2[[ya]], b2[[yb]])) / 2
    pa <- (ca(b1[[ya]], b2[[yb]]) + ca(b2[[ya]], b1[[yb]])) / 2
    e <- cov_est(dep, paste0(ya, "-", yb))
    out <- rbind(out, data.frame(
      pair = paste0(ya, "-", yb),
      z_total = (e[["cov_total"]] - mean(pt)) / (stats::sd(pt) / sqrt(Nbig)),
      z_persistent = (e[["cov_persistent"]] - mean(pa)) / (stats::sd(pa) / sqrt(Nbig)),
      period = e[["cov_period"]]))
  }
  out
}

test_that("covariance decomposition agrees with large simulated samples", {
  skip_on_cran()
  set.seed(1)
  r <- rbind(sim_cov_check(c("poisson", "oprobit"), "clayton"),
             sim_cov_check(c("tobit", "negbin"), "gumbel", rotation = 180),
             sim_cov_check(c("probit", "tobit"), "t"),
             sim_cov_check(c("probit", "oprobit", "poisson"),
                           list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank")))
  expect_true(all(abs(r$z_total) < 4.5), label = paste(format(r$z_total, digits = 3), collapse = " "))
  expect_true(all(abs(r$z_persistent) < 4.5),
              label = paste(format(r$z_persistent, digits = 3), collapse = " "))
  expect_true(all(r$period != 0))
})
test_that("a wide count support starts at the quantile, not at mu - 12 sd", {
  # Exact number of support points with mass, from R: from the first point
  # whose distribution function exceeds pnorm(-8) to the last point whose
  # upper tail is at least 1e-10.
  exact <- function(type, mu, r) {
    pf <- function(a, lower = TRUE) if (type == 3L) stats::ppois(a, mu, lower.tail = lower) else
      stats::pnbinom(a, size = r, mu = mu, lower.tail = lower)
    qf <- function(p, lower = TRUE) if (type == 3L) stats::qpois(p, mu, lower.tail = lower) else
      stats::qnbinom(p, size = r, mu = mu, lower.tail = lower)
    lo <- qf(stats::pnorm(-8))
    while (lo > 0 && pf(lo - 1) > stats::pnorm(-8)) lo <- lo - 1
    while (pf(lo) <= stats::pnorm(-8)) lo <- lo + 1
    hi <- qf(1e-10, lower = FALSE)
    while (pf(hi, lower = FALSE) >= 1e-10) hi <- hi + 1
    while (hi > 0 && pf(hi - 1, lower = FALSE) < 1e-10) hi <- hi - 1
    list(first = lo, stop = hi, n = hi - lo)
  }
  chk <- function(type, mu, r, moved, done = TRUE) {
    lab <- sprintf("type %d, mean %g, size %g", type, mu, r)
    s <- .mcop_count_support_cpp(type, mu, r, 8)
    expect_identical(s$moved, moved, label = paste(lab, "moved"))
    expect_identical(s$done, done, label = paste(lab, "done"))
    pf <- function(a) if (type == 3L) stats::ppois(a, mu) else stats::pnbinom(a, size = r, mu = mu)
    # no point with mass before the start
    if (s$a0 > 0) expect_lt(pf(s$a0 - 1), 0.99 * stats::pnorm(-8), label = paste(lab, "start"))
    if (done) {
      e <- exact(type, mu, r)
      expect_identical(s$a_stop, as.numeric(e$stop), label = paste(lab, "truncation point"))
      expect_lte(s$a0, e$first, label = paste(lab, "start before the first mass point"))
      expect_lte(abs(s$n_mass - e$n), 2, label = paste(lab, "mass points"))
    }
    invisible(s)
  }
  # below the rule (sd <= 25,000): the start of the first implementation
  s <- chk(4L, 2e6, 1e4, moved = FALSE)                  # sd 2.0e4
  expect_identical(s$a0, floor(2e6 - 12 * sqrt(2e6 + 2e6^2 / 1e4)))
  chk(3L, 4e8, 1, moved = FALSE)                         # sd 2.0e4
  skip_on_cran()
  # alpha = 1e-4, mean 5.6e6 (sd 5.6e4). From
  # mu - 12 sd the support would need 1.04e6 points and be truncated at 1e6;
  # from the quantile it fits.
  mu <- 5.6e6; r <- 1e4
  sd <- sqrt(mu + mu^2 / r)
  e <- exact(4L, mu, r)
  expect_gt(e$stop - floor(mu - 12 * sd), 1e6)
  expect_lt(e$n, 1e6)
  s <- chk(4L, mu, r, moved = TRUE)
  expect_gt(s$a0, floor(mu - 12 * sd))
  # just above the rule, and a Poisson margin
  chk(4L, 2.6e6, 1e4, moved = TRUE)                      # sd 2.6e4
  chk(3L, 9e8, 1, moved = TRUE)                          # sd 3.0e4
  chk(3L, 2.5e9, 1, moved = TRUE)                        # sd 5.0e4: 7.2e5 mass points
  # a support that does not fit from the quantile either is still reported
  s <- chk(4L, 1e8, 1e4, moved = TRUE, done = FALSE)     # sd 1.0e6
  expect_gt(s$n_mass, 0)
  # the period layer of a probit-negative binomial pair with such means at
  # every node (5.5e6 to 6.3e6: truncated from mu - 12 sd, complete from the
  # quantile): no truncation warning, and the value of the reference
  x <- covdec_case(c("probit", "negbin"), "gaussian",
                   natural = c("cop12:rho" = 0.6, "y2:alpha" = 1e-4, "y2:sd_b" = 0.03), n = 1L)
  args <- list(x$tb, x$xb[, 1L], log(5.9e6), x$nd$B[, 1L], x$nd$B[, 2L], x$nd$w, x$mk, x$ml)
  mu_nodes <- exp(args[[3L]] + x$nd$B[, 2L])
  expect_gt(min(mu_nodes), 5.4e6)
  expect_lt(max(mu_nodes), 6.5e6)
  for (m in range(mu_nodes)) {
    e <- exact(4L, m, 1e4)
    expect_gt(e$stop - floor(m - 12 * sqrt(m + m^2 / 1e4)), 1e6)
    expect_lt(e$n, 1e6)
  }
  cpp <- expect_no_warning(do.call(.mcop_covdec_call, args))
  ref <- do.call(ref_covdec, c(args, list(accumulate = TRUE)))
  expect_true(all(ref != 0))
  expect_lt(max(abs(cpp - ref) / abs(ref)), 1e-9)
})
