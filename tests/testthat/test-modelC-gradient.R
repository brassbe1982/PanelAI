# Model C gradient: block-level derivatives and the full analytic gradient.

test_that("Model C: block-level derivatives (b = 0) = numDeriv, entity by entity", {
  skip_if_not_installed("numDeriv")
  cases <- list(list("tobit", "clayton", T = 6, natural = list(intercept = 0.6)),
                list("oprobit", "gumbel", T = 4), list("negbin", "frank", T = 4),
                list("probit", "gaussian", T = 4), list("gaussian", "t", T = 5))
  if (!dc_full()) cases <- cases[c(1L, 4L)]
  worst <- 0
  for (cs in cases) {
    fx <- do.call(dc_fix, c(list(margin = cs[[1L]], copula = cs[[2L]], N = 12, seed = 41),
                            cs[-(1:2)]))
    m <- fx$m
    p <- fx$par$pert
    p["log_sd_b"] <- -Inf
    idx <- which(is.finite(p))
    ll <- .dyncop_loglik(p, m, gradient = TRUE)
    J <- numDeriv::jacobian(function(q) {
      pp <- p
      pp[idx] <- q
      as.numeric(.dyncop_loglik(pp, m))
    }, p[idx])
    S <- attr(ll, "scores")[, idx, drop = FALSE]
    e <- max(abs(S - J) / pmax(1, abs(J)))
    worst <- max(worst, e)
    expect_lt(e, 1e-6, label = paste(cs[[1L]], cs[[2L]]))
  }
  message(sprintf("Summary: Model C block derivatives against numDeriv, largest relative block-derivative error = %.2e", worst))
})

test_that("Model C: full analytic gradient = numDeriv (frozen adaptation), all fixtures", {
  skip_if_not_installed("numDeriv")
  defs <- list(
    list("probit", "gaussian", T = 4),
    list("oprobit", "clayton", T = 4),
    list("poisson", "frank", T = 4),
    list("negbin", "clayton", rotation = 90, T = 4),
    list("tobit", "gaussian", T = 6, natural = list(intercept = 1)),
    list("gaussian", "t", T = 5),
    list("probit", "gaussian", T = 3, initial = "heckman"),
    list("oprobit", "frank", T = 3, initial = "heckman"),
    list("probit", "gaussian", split = "total", T = 5,
         T_dist = c("2" = 0.3, "3" = 0.3, "4" = 0.4)),
    list("gaussian", "gaussian", split = "total", T = 5,
         T_dist = c("2" = 0.25, "3" = 0.25, "4" = 0.25, "5" = 0.25)),
    list("oprobit", "gaussian", split = "total", T = 4),
    list("tobit", "gaussian", split = "total", T = 4),
    list("gaussian", "gaussian", T = 4, gap_power = TRUE, gap = c(1, 2, 3)),
    list("probit", "clayton", T = 4, covlink = TRUE),
    list("gaussian", "gaussian", T = 12, gas = TRUE))
  if (!dc_full()) defs <- defs[c(1L, 9L, 15L)]
  worst <- 0
  for (k in seq_along(defs)) {
    cs <- defs[[k]]
    fx <- do.call(dc_fix, c(list(margin = cs[[1L]], copula = cs[[2L]], N = 10, seed = 50 + k,
                                 nq = 5L), cs[-(1:2)]))
    for (lab in c("truth", "pert")) {
      p <- fx$par[[lab]]
      # GAS: a smaller perturbation keeps the recursion away from its clamp
      if (isTRUE(fx$m$gas) && lab == "pert") p <- fx$par$truth + (p - fx$par$truth) / 5
      ad <- .dyncop_adapt(p, fx$m)
      e <- dc_grad_err(p, fx$m, ad)
      worst <- max(worst, e)
      expect_lt(max(e), 1e-6, label = paste(k, cs[[1L]], cs[[2L]], lab,
                                            names(e)[which.max(e)]))
    }
  }
  message(sprintf("Summary: Model C analytic gradient against numDeriv, largest relative gradient error = %.2e", worst))
})

test_that("Model C: the total map and its derivatives", {
  skip_if_not_installed("numDeriv")
  for (z in list(c(0.3, -0.4), c(-0.7, 1.2), c(1.5, -3))) {
    tm <- .dyncop_total_map(z[1L], z[2L])
    f <- function(v) {
      t2 <- .dyncop_total_map(v[1L], v[2L])
      c(log(t2$phi), t2$rho)
    }
    J <- numDeriv::jacobian(f, z)
    expect_lt(max(abs(J[1L, ] - tm$du)), 1e-8)
    expect_lt(max(abs(J[2L, ] - tm$drho)), 1e-8)
    # the map inverts the (s, r1, r2) coordinates
    r <- .dyncop_r12(1 - tm$phi, tm$phi, tm$rho)
    expect_lt(abs(r[["r1"]] - tm$r1), 1e-12)
    expect_lt(abs(r[["r2"]] - tm$r2), 1e-12)
  }
})
