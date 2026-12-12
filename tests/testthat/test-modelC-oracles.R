# Model C: exact pseudo-true values of misspecified linear Gaussian dynamic
# panels (oracles), and the split = "total" equivalence.
#
# The reference values are exact expected log-likelihoods of linear Gaussian
# dynamic panels. Here they are computed with the package's own likelihood
# on "sigma-point" pseudo-entities: 2d points that reproduce the first two
# moments of the d jointly normal primitives exactly, so that the average of
# the Gaussian log-likelihood (a quadratic function of them) over the points
# is its exact expectation; with Gaussian margins the adaptive Gauss-Hermite
# rule is exact. The pseudo-true values are therefore the maximisers of the
# package's likelihood on the pseudo-entities.

dc_entropy <- function(S) {
  M <- nrow(S)
  0.5 * (M * log(2 * pi) + as.numeric(determinant(S)$modulus) + M)
}

dc_fit_q <- function(...) suppressWarnings(suppressMessages(panel_dyncop(...)))

test_that("Model C oracle: M = 3 pseudo-true values (lambda* 0.3489, beta* 1.0103, KL 0.0475)", {
  skip_on_cran()   # 1.6 s in CRAN mode
  rho <- 0.5
  out <- list()
  for (M in 2:3) {
    Sv <- rho^abs(outer(seq_len(M), seq_len(M), "-"))
    d <- dc_c2_data(M, lam = 0.3, beta = 1, xi = 0.2, c0 = 0.1, Sv, rep = 30L)
    fit <- dc_fit_q(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                    copula = "independence", split = "full", n_starts = 1,
                    fixed = c(mean.x = 0, init.x = 0), control = list(quad_check = FALSE))
    cf <- coef(fit)
    nat <- coef(fit, scale = "natural")
    kl <- -dc_entropy(Sv) - fit$loglik / fit$N
    out[[M - 1L]] <- c(lambda = cf[["lag.y"]], beta = cf[["x"]], xi1 = cf[["ic.y"]],
                       c = cf[["(Intercept)"]], sd_b = nat[["sd_b"]],
                       sigma = nat[["sigma"]], KL = kl)
  }
  m2 <- out[[1L]]
  m3 <- out[[2L]]
  # M = 2 (the model is correctly specified): the truth is reproduced exactly
  expect_lt(abs(m2[["lambda"]] - 0.3), 1e-5)
  expect_lt(abs(m2[["beta"]] - 1), 1e-5)
  expect_lt(abs(m2[["sd_b"]] - 0.7071), 1e-4)
  expect_lt(abs(m2[["KL"]]), 1e-8)
  # M = 3: the reference values of the oracle (four decimals)
  ref <- c(lambda = 0.3489, beta = 1.0103, xi1 = 0.1698, c = 0.0963, sd_b = 0.6047,
           sigma = 0.7766, KL = 0.04746)
  expect_lt(max(abs(m3[names(ref)] - ref)[1:6]), 6e-5)
  expect_lt(abs(m3[["KL"]] - ref[["KL"]]), 6e-6)
  message(sprintf(paste0("Summary: Model C, M = 3 pseudo-true lambda = %.4f, beta = %.4f, xi1 = %.4f, ",
                         "c = %.4f, sd_b = %.4f, sigma = %.4f, KL = %.5f"),
                  m3[["lambda"]], m3[["beta"]], m3[["xi1"]], m3[["c"]], m3[["sd_b"]],
                  m3[["sigma"]], m3[["KL"]]))
})

test_that("Model C: 'total' is pseudo-true at the truth; the rule without r2 is not", {
  skip_on_cran()   # 1.2 s in CRAN mode
  # truth: sigma_b^2 = 0.5, sigma = 1, rho = 0.3; shares 0, 0.10, 0.50 of
  # entities with M = 3 (the rest M = 2)
  sb2 <- 0.5
  rho <- 0.3
  S <- function(M) sb2 + rho^abs(outer(seq_len(M), seq_len(M), "-"))
  # 2d = 12 (M = 2) and 16 (M = 3) sigma points per copy: copies (60, 5) and
  # (8, 6) give entity shares of exactly 0.10 and 0.50
  reps <- list("0" = c(10L, 0L), "0.1" = c(60L, 5L), "0.5" = c(8L, 6L))
  ref_no_r2 <- c("0" = 0.3000, "0.1" = 0.2976, "0.5" = 0.2902)
  res <- NULL
  # CRAN time: the shares 0 and 0.50 on CRAN; the
  # share 0.10 needs 65 copies of the sigma points (the largest panel of the
  # three) and runs under NOT_CRAN
  for (sh in if (dc_full()) names(reps) else c("0", "0.5")) {
    r <- reps[[sh]]
    d <- dc_c2_data(2L, 0.3, 1, 0.2, 0.1, S(2L), rep = r[1L])
    if (r[2L] > 0L) d <- rbind(d, dc_c2_data(3L, 0.3, 1, 0.2, 0.1, S(3L), rep = r[2L],
                                             id0 = max(d$id)))
    fx <- c(mean.x = 0, init.x = 0)
    f2 <- dc_fit_q(y ~ x, d, id = "id", time = "time", margin = "gaussian", split = "total",
                   n_starts = 1, fixed = fx, control = list(quad_check = FALSE))
    f1 <- if (r[2L] > 0L) dc_fit_q(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                                   split = "total", n_starts = 1,
                                   fixed = c(fx, "cop:z_r2" = -Inf),
                                   control = list(quad_check = FALSE)) else f2
    l2 <- coef(f2)[["lag.y"]]
    l1 <- coef(f1)[["lag.y"]]
    res <- rbind(res, c(share = as.numeric(sh), total = l2, no_r2 = l1))
    n3 <- sum(f2$dyn$Mi == 3L)
    expect_equal(n3 / f2$N, as.numeric(sh))
    expect_lt(abs(l2 - 0.3), 1e-5, label = paste("split = 'total', share", sh))
    expect_lt(abs(l1 - ref_no_r2[[sh]]), 6e-5, label = paste("rule without r2, share", sh))
  }
  message("Summary: Model C pseudo-true lambda (split = 'total', rule without r2): ",
          paste(sprintf("share %.2f: %.4f, %.4f", res[, 1], res[, 2], res[, 3]),
                collapse = "; "))
})

# The probit sequences of length 4 (T_i = 5) under "total" would take the
# likelihood path of the full model, where an all-discrete sequence of four
# modelled periods is a block spanning four periods and is refused. The probit
# panel therefore has T_i in {2, 3, 4} (M_i = 1..3; the length-3 sequences are
# checked against the trivariate normal rectangle); the Gaussian panel has
# T_i in {2, ..., 5}.
test_that("Model C: 'total' = 'full' entity by entity on unbalanced panels (1e-10, nq = 41)", {
  for (mg in c("gaussian", "probit")) {
    Td <- if (mg == "gaussian") c("2" = 0.25, "3" = 0.25, "4" = 0.25, "5" = 0.25) else
      c("2" = 0.3, "3" = 0.3, "4" = 0.4)
    ft <- dc_fix(mg, "gaussian", split = "total", T = 5, N = 24, seed = 29, T_dist = Td,
                 nq = 41L)
    ff <- dc_fix(mg, "gaussian", split = "full", T = 5, N = 24, seed = 29, nq = 41L,
                 data = ft$d)
    expect_true(all(1:max(ft$m$Mi) %in% ft$m$Mi))
    for (lab in c("truth", "pert")) {
      p <- ft$par[[lab]]
      pp <- .dyncop_unpack(p, ft$m)
      tm <- .dyncop_total_map(p[["cop:z_r1"]], p[["cop:z_r2"]])
      ln <- mg == "gaussian"
      cf <- if (ln) 1 else tm$phi^(-1 / 2)
      q <- ff$par$truth
      q[ff$m$layout$type == "coef"] <- p[ft$m$layout$type == "coef"] * cf
      if (ln) q["log_sigma"] <- p[["log_sigma"]] + log(tm$phi) / 2
      q["log_sd_b"] <- if (ln) p[["log_sigma"]] + log(1 - tm$phi) / 2 else
        0.5 * log((1 - tm$phi) / tm$phi)
      q["cop:z_rho"] <- atanh(tm$rho)
      lt <- .dyncop_loglik(p, ft$m, adapt = .dyncop_adapt(p, ft$m))
      lf <- .dyncop_loglik(q, ff$m, adapt = .dyncop_adapt(q, ff$m))
      expect_lt(max(abs(lt - lf)), 1e-10, label = paste(mg, lab))
      # M_i <= 2 entities: the bivariate normal closed form, no quadrature
      if (mg == "probit") {
        skip_if_not_installed("mvtnorm")
        xb <- .dyncop_xb_int(p, ft$m)
        for (i in which(ft$m$Mi %in% c(2L, 3L))) {
          r <- (ft$m$start[i] + 1L):ft$m$start[i + 1L]
          M <- length(r)
          Rm <- matrix(0, M, M)
          for (a in 1:M) for (b in 1:M) Rm[a, b] <- if (a == b) 1 else
            if (abs(a - b) == 1) tm$r1 else tm$r2
          lo <- ifelse(ft$m$y[r] == 1, -xb[r], -40)
          up <- ifelse(ft$m$y[r] == 1, 40, -xb[r])
          pr <- mvtnorm::pmvnorm(lo, up, sigma = Rm, algorithm = mvtnorm::Miwa(steps = 512))
          expect_lt(abs(exp(lt[i]) - as.numeric(pr)), 1e-8, label = paste("MVN", M))
        }
      }
    }
  }
  # with every M_i <= 2 there is no r2
  ft <- dc_fix("probit", "gaussian", split = "total", T = 3, N = 15, seed = 30)
  expect_false("cop:z_r2" %in% ft$m$layout$name)
})

test_that("Model C: maximised 'total' and 'full' log-likelihoods and ASDs agree", {
  skip_on_cran()   # 2.0 s in CRAN mode
  d <- panel_dyncop_sim(N = 150, T = 4, margin = "gaussian", seed = 31)
  # (one start on CRAN, two under NOT_CRAN; each fit
  # also has its mirror run)
  ns <- if (dc_full()) 2 else 1
  ft <- dc_fit_q(y ~ x, d, id = "id", time = "time", margin = "gaussian", split = "total",
                 n_starts = ns, control = list(split_threshold = dc_thr100))
  ff <- dc_fit_q(y ~ x, d, id = "id", time = "time", margin = "gaussian", split = "full",
                 n_starts = ns, control = list(split_threshold = dc_thr100))
  expect_true(ft$regular && ff$regular)
  expect_lt(abs(ft$loglik - ff$loglik), 1e-6)
  expect_lt(abs(asd(ft)$estimate - asd(ff)$estimate), 1e-6)
  # the implied split of "total" is the "full" estimate
  # (150 four-wave entities: no warning under the threshold of 100 that the
  # fits carry, the warning under the default threshold of 200)
  expect_no_warning(dependence(ft, implied_split = TRUE))
  f200 <- ft
  f200$control$split_threshold <- .dyncop_control(list())$split_threshold
  expect_warning(dependence(f200, implied_split = TRUE),
                 "weakly identified, from 150 entities")
  sp <- dependence(ft, implied_split = TRUE)$implied_split
  nat <- coef(ff, scale = "natural")
  expect_lt(abs(sp$estimate[1L] - nat[["sd_b"]]^2), 1e-4)
  expect_lt(abs(sp$estimate[2L] - nat[["cop:rho"]]), 1e-4)
})

test_that("Model C oracle: the gap-power 'full' model recovers sigma_b^2 = 0.5, rho1 = 0.7", {
  skip_on_cran()   # 1.0 s in CRAN mode
  sb2 <- 0.5
  rho1 <- 0.7
  d <- NULL
  for (gp in c(3, 4, 5)) {
    Sv <- matrix(c(sb2 + 1, sb2 + rho1^gp, sb2 + rho1^gp, sb2 + 1), 2L)
    dd <- dc_c2_data(2L, 0.3, 1, 0.2, 0.1, Sv, rep = 10L,
                     id0 = if (is.null(d)) 0L else max(d$id), gap = gp)
    d <- rbind(d, dd)
  }
  ent <- -mean(vapply(c(3, 4, 5), function(gp)
    dc_entropy(matrix(c(sb2 + 1, sb2 + rho1^gp, sb2 + rho1^gp, sb2 + 1), 2L)), 0))
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                            gap = "gap", gap_link = "power", split = "full"), "F3")
  w <- dc_warnings(fit <- suppressMessages(panel_dyncop(
    y ~ x, d, id = "id", time = "time", margin = "gaussian", gap = "gap",
    gap_link = "power", split = "full", n_starts = 1, fixed = c(mean.x = 0, init.x = 0),
    control = list(allow_functional_form = TRUE, quad_check = FALSE))))
  expect_true(any(grepl("functional form", w)))
  nat <- coef(fit, scale = "natural")
  expect_lt(abs(nat[["sd_b"]]^2 - sb2), 1e-5)
  expect_lt(abs(nat[["cop:rho1"]] - rho1), 1e-5)
  expect_lt(abs(coef(fit)[["lag.y"]] - 0.3), 1e-5)
  kl <- ent - fit$loglik / fit$N
  expect_lt(abs(kl), 1e-10)
  expect_true(any(grepl("only by the functional form of the gap link", fit$notes)))
  expect_output(print(summary(fit)), "functional form of the gap link")
})
