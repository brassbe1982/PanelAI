# Model C, initial = "heckman": identification with three and with four or
# more waves. The identification rule by margin (notes and warnings), and the
# uniqueness of the four-wave probit correlation system.

# A synthetic heckman model description for the rule function (M_i = T_i).
hk_model <- function(N, n4, margin = "gaussian", family = "gaussian",
                       link_type = "constant", uses_gap = FALSE, J = NA_integer_) {
  Ti <- c(rep(4L, n4), rep(3L, N - n4))
  list(N = N, n4 = n4, margin = margin, family = family, link_type = link_type,
       uses_gap = uses_gap, gas = FALSE, initial = "heckman", Mi = Ti, Ti = Ti, J = J)
}

# Composite errors of the heckman layout: u_1 = kappa b + sigma e_1,
# u_t = b + sigma e_t, Corr(e_s, e_t) = rho^|s - t|.
hk_sigma_u <- function(kappa, sb2, rho, sig2, T) {
  l <- c(kappa, rep(1, T - 1L))
  sb2 * tcrossprod(l) + sig2 * rho^abs(outer(seq_len(T), seq_len(T), "-"))
}
hk_R <- function(kappa, a, rho, T) stats::cov2cor(hk_sigma_u(kappa, a, rho, 1, T))

# Closed-form inverse of the probit correlations with four or more waves:
# the AR(1)-plus-random-effect correlations of waves 2..T, then kappa from wave 1.
hk_inv_probit <- function(R) {
  rho <- (R[2, 3] - R[2, 4]) / (1 - R[2, 3])
  a <- (1 - rho) / (1 - R[2, 3]) - 1
  if (abs(rho) > 1e-12) {
    D1 <- rho * (1 - rho) / (R[1, 2] - R[1, 3])
    kappa <- (R[1, 2] * D1 - rho) / a
  } else {
    cc <- R[1, 2] * sqrt(a + 1)
    kappa <- sign(cc) * sqrt(cc^2 / (a * (a - cc^2)))
  }
  c(kappa = kappa, a = a, rho = rho)
}

test_that("Model C heckman rule: Gaussian, Tobit and ordered probit carry notes, no warning", {
  ctl <- .dyncop_control(list())
  r <- function(...) .dyncop_rules(..., quiet = TRUE)
  for (mg in c("gaussian", "tobit")) {
    # three waves only: identified through the wave-1 restriction; a note
    out <- r(hk_model(1000, 0, mg), "auto", ctl)
    expect_length(out$warn, 0L)
    expect_length(out$note, 1L)
    expect_match(out$note, "with 0 entities of four or more waves", fixed = TRUE)
    expect_match(out$note, paste0("kappa, sd_b and rho are identified through the restriction ",
                                  "that wave 1 shares sigma (the thresholds) with the later ",
                                  "waves, and may be weakly identified."), fixed = TRUE)
    expect_false(grepl("locally identified", out$note))
    expect_identical(out$split, "full")
    # some four-wave entities, below the threshold: the same note with the count
    out <- r(hk_model(1000, 50, mg), "auto", ctl)
    expect_length(out$warn, 0L)
    expect_match(out$note, "with 50 entities of four or more waves", fixed = TRUE)
    # the threshold holds: globally identified
    out <- r(hk_model(1000, 200, mg), "auto", ctl)
    expect_length(out$warn, 0L)
    # (the note is stated on sd_b > 0)
    expect_identical(out$note, paste0("initial = 'heckman': on sd_b > 0, globally identified ",
                                      "with four or more waves; kappa is weakly ",
                                      "identified when sd_b is small relative to sigma."))
  }
  # the four-wave statement needs four-wave entities, also with a zero threshold
  c0 <- .dyncop_control(list(split_threshold = c(share = 0, n = 0)))
  out <- r(hk_model(1000, 0), "auto", c0)
  expect_match(out$note, "may be weakly identified.", fixed = TRUE)
  expect_false(grepl("globally identified", out$note))
  # ordered probit with three or more categories (a three-wave model)
  out <- r(hk_model(1000, 0, "oprobit", J = 3L), "auto", ctl)
  expect_length(out$warn, 0L)
  expect_match(out$note, "may be weakly identified.", fixed = TRUE)
  # no message of the old wording is left
  expect_false(any(grepl("about half of the parameter values", c(out$warn, out$note))))
})

test_that("Model C heckman rule: the probit keeps its warning", {
  ctl <- .dyncop_control(list())
  ctl_p <- .dyncop_control(list(allow_heckman_probit = TRUE))
  r <- function(...) .dyncop_rules(..., quiet = TRUE)
  expect_error(r(hk_model(1000, 0, "probit"), "auto", ctl), "is refused by default")
  out <- r(hk_model(1000, 0, "probit"), "auto", ctl_p)
  expect_length(out$note, 0L)
  expect_length(out$warn, 1L)
  expect_match(out$warn, "only locally identified with three waves", fixed = TRUE)
  expect_match(out$warn, "whenever the serial correlation is positive", fixed = TRUE)
  expect_match(out$warn, "not globally identified", fixed = TRUE)
  expect_false(grepl("about half", out$warn))
  # an ordered probit with two categories is a probit: its scale ratio is not
  # identified by the single threshold. It is refused as the probit is and has
  # the probit warning with the opt-in
  expect_error(r(hk_model(1000, 0, "oprobit", J = 2L), "auto", ctl), "is refused by default")
  out <- r(hk_model(1000, 0, "oprobit", J = 2L), "auto", ctl_p)
  expect_identical(out$warn, .dyncop_msg_H3)
  expect_identical(.dyncop_heck_case(hk_model(10, 0, "oprobit", J = 2L)), "a")
  expect_identical(.dyncop_heck_case(hk_model(10, 0, "oprobit", J = 4L)), "b")
  expect_identical(.dyncop_heck_case(hk_model(10, 0, "probit")), "a")
})

test_that("Model C heckman rule: other families, links and count margins are not established", {
  ctl <- .dyncop_control(list())
  ctl_p <- .dyncop_control(list(allow_heckman_probit = TRUE))
  r <- function(...) .dyncop_rules(..., quiet = TRUE)
  open <- "global identification of kappa, sd_b and theta under initial = 'heckman' has not been established"
  cases <- list(hk_model(1000, 0, family = "clayton"),
                hk_model(1000, 0, "tobit", family = "frank"),
                hk_model(1000, 0, link_type = "covariate"),
                hk_model(1000, 0, link_type = "power", uses_gap = TRUE),
                hk_model(1000, 0, "poisson"),
                hk_model(1000, 0, "negbin", family = "gumbel"),
                hk_model(1000, 0, "oprobit", family = "t", J = 4L))
  for (m in cases) {
    expect_identical(.dyncop_heck_case(m), "c")
    out <- r(m, "auto", ctl)                      # threshold fails: a warning
    expect_length(out$note, 0L)
    expect_length(out$warn, 1L)
    expect_match(out$warn, open, fixed = TRUE)
    expect_match(out$warn, "0 of 1000 entities have four or more waves", fixed = TRUE)
    m$n4 <- 200L                                  # threshold holds: a note
    m$Ti[1:200] <- 4L
    m$Mi <- m$Ti
    out <- r(m, "auto", ctl)
    expect_length(out$warn, 0L)
    expect_match(tolower(out$note), open, fixed = TRUE)
    expect_false(grepl("globally identified", out$note))
  }
  # the probit with another family: case (c), not the three-wave statement of
  # the Gaussian copula
  out <- r(hk_model(1000, 0, "probit", family = "clayton"), "auto", ctl_p)
  expect_match(out$warn, open, fixed = TRUE)
  expect_false(grepl("locally identified", out$warn))
  # the independence copula has no theta; with a latent-normal margin it is
  # the restriction rho = 0 of the Gaussian copula and identified (a note),
  # with a count margin it is in this case
  out <- r(hk_model(1000, 0, family = "independence"), "auto", ctl)
  expect_length(out$warn, 0L)
  expect_match(out$note, "kappa and sd_b are globally identified", fixed = TRUE)
  out <- r(hk_model(1000, 0, "poisson", family = "independence"), "auto", ctl)
  expect_match(out$warn, "global identification of kappa and sd_b under", fixed = TRUE)
})

test_that("Model C heckman: probit correlations with four waves have one solution", {
  # closed-form inverse at three random points, T = 4 and T = 5, to 1e-10
  pts <- .mcop_with_seed(3117, lapply(1:3, function(k)
    c(kappa = stats::runif(1, -1.5, 2.5), a = stats::runif(1, 0.1, 2),
      rho = stats::runif(1, -0.7, 0.8))))
  for (th in pts) for (T in 4:5) {
    R <- hk_R(th[["kappa"]], th[["a"]], th[["rho"]], T)
    expect_lt(max(abs(hk_inv_probit(R) - th)), 1e-10)
  }
  # rho = 0: r12 is strictly increasing in kappa
  th0 <- c(kappa = -0.7, a = 0.6, rho = 0)
  expect_lt(max(abs(hk_inv_probit(hk_R(-0.7, 0.6, 0, 4L)) - th0)), 1e-10)
  # a 30-start least-squares inversion of the six correlations finds the truth only
  ut <- function(M) M[upper.tri(M)]
  solve4 <- function(tgt, nstart = 30L, seed = 1L) {
    f <- function(p) {
      v <- sum((ut(hk_R(p[1L], exp(p[2L]), tanh(p[3L]), 4L)) - tgt)^2)
      if (is.finite(v)) v else 1e10
    }
    sols <- list()
    .mcop_with_seed(seed, for (k in seq_len(nstart)) {
      x0 <- c(stats::runif(1, -3, 3), log(stats::runif(1, 0.05, 3)),
              atanh(stats::runif(1, -0.9, 0.9)))
      o <- stats::nlminb(x0, f, control = list(rel.tol = 1e-15, x.tol = 1e-12,
                                               iter.max = 2000, eval.max = 4000))
      s <- c(o$par[1L], exp(o$par[2L]), tanh(o$par[3L]))
      if (max(abs(ut(hk_R(s[1L], s[2L], s[3L], 4L)) - tgt)) < 1e-9)
        sols[[length(sols) + 1L]] <- s
    })
    if (!length(sols)) return(matrix(0, 0L, 3L))
    out <- list(sols[[1L]])
    for (s in sols[-1L])
      if (all(vapply(out, function(o) max(abs(o - s)), 0) > 1e-6)) out[[length(out) + 1L]] <- s
    structure(do.call(rbind, out), n_exact = length(sols))
  }
  for (th in pts) {
    S <- solve4(ut(hk_R(th[["kappa"]], th[["a"]], th[["rho"]], 4L)))
    expect_gte(attr(S, "n_exact"), 10L)          # most starts reach an exact solution
    expect_equal(nrow(S), 1L)
    expect_lt(max(abs(S[1L, ] - th)), 1e-6)
  }
  # the two solutions of the three-wave system at a known two-solution point
  # have different four-wave correlations: r14 and r24
  S3 <- .dyncop_heck_solutions(.dyncop_heck_corr(2.3391, 0.3634, 0.7481), 30L, 1L)
  expect_equal(nrow(S3), 2L)
  S3 <- S3[order(S3[, "kappa"]), ]
  Ra <- hk_R(S3[2L, 1L], S3[2L, 2L], S3[2L, 3L], 4L)
  Rb <- hk_R(S3[1L, 1L], S3[1L, 2L], S3[1L, 3L], 4L)
  expect_lt(max(abs(Ra[1:3, 1:3] - Rb[1:3, 1:3])), 1e-8)
  expect_equal(c(Ra[1, 4], Rb[1, 4]), c(0.629, 0.656), tolerance = 1e-3)
  expect_equal(c(Ra[2, 4], Rb[2, 4]), c(0.677, 0.731), tolerance = 1e-3)
  S4 <- solve4(ut(Ra))
  expect_equal(nrow(S4), 1L)
  expect_lt(max(abs(S4[1L, ] - S3[2L, ])), 1e-6)
})

test_that("Model C heckman: Gaussian margin, closed forms of the covariances (T = 3, T >= 4)", {
  pts <- .mcop_with_seed(3118, lapply(1:5, function(k)
    c(kappa = stats::runif(1, -3, 3), sb2 = exp(stats::runif(1, log(0.05), log(4))),
      rho = stats::runif(1, -0.9, 0.9), sig2 = exp(stats::runif(1, log(0.25), log(4))))))
  for (th in pts) {
    # three waves: wave 1 shares sigma, so Cov(u1, u2) - Cov(u1, u3) gives rho
    S <- hk_sigma_u(th[["kappa"]], th[["sb2"]], th[["rho"]], th[["sig2"]], 3L)
    rho <- (S[1, 2] - S[1, 3]) / (S[2, 2] - S[2, 3])
    sig2 <- (S[2, 2] - S[2, 3]) / (1 - rho)
    sb2 <- S[2, 2] - sig2
    kappa <- (S[1, 2] - sig2 * rho) / sb2
    expect_lt(max(abs(c(kappa, sb2, rho, sig2) / th - 1)), 1e-10)
    # four or more waves: (sigma_b^2, sigma^2, rho) from waves 2..T alone
    for (T in 4:5) {
      S <- hk_sigma_u(th[["kappa"]], th[["sb2"]], th[["rho"]], th[["sig2"]], T)
      rho <- (S[2, 2] - S[2, 4]) / (S[2, 2] - S[2, 3]) - 1
      sig2 <- (S[2, 2] - S[2, 3]) / (1 - rho)
      sb2 <- S[2, 2] - sig2
      kappa <- (S[1, 2] - sig2 * rho) / sb2
      expect_lt(max(abs(c(kappa, sb2, rho, sig2) / th - 1)), 1e-9)
    }
  }
})

test_that("Model C heckman: the Gaussian likelihood tells a probit-equivalent pair apart (T = 3)", {
  # a pair of solutions of the three-wave probit correlation system
  S3 <- .dyncop_heck_solutions(.dyncop_heck_corr(2.3391, 0.3634, 0.7481), 30L, 1L)
  S3 <- S3[order(S3[, "kappa"]), ]
  tw <- S3[1L, ]                                   # (0.846, 1.947, 0.456)
  fx <- dc_fix("gaussian", initial = "heckman", T = 3, N = 40, seed = 3119, nq = 41L,
               natural = list(kappa = 2.3391, sd_b = sqrt(0.3634), rho = 0.7481))
  m <- fx$m
  lay <- m$layout
  p <- fx$par$truth
  sc <- stats::setNames(lay$scale, lay$name)
  sig2 <- exp(2 * p[["log_sigma"]] / sc[["log_sigma"]])
  sb2 <- exp(2 * p[["log_sd_b"]] / sc[["log_sd_b"]])
  expect_lt(abs(sb2 / sig2 - 0.3634), 1e-10)
  # the twin, with sigma' chosen so that the later waves keep their variance
  sig2t <- (sb2 + sig2) / (1 + tw[["a"]])
  sb2t <- tw[["a"]] * sig2t
  q <- p
  q["w1:kappa"] <- .dyncop_kappa_link(tw[["kappa"]]) * sc[["w1:kappa"]]
  q["log_sd_b"] <- 0.5 * log(sb2t) * sc[["log_sd_b"]]
  q["log_sigma"] <- 0.5 * log(sig2t) * sc[["log_sigma"]]
  q["cop:z_rho"] <- atanh(tw[["rho"]]) * sc[["cop:z_rho"]]
  # same correlations and later-wave variances, another wave-1 variance
  Sa <- hk_sigma_u(2.3391, sb2, 0.7481, sig2, 3L)
  Sb <- hk_sigma_u(tw[["kappa"]], sb2t, tw[["rho"]], sig2t, 3L)
  expect_lt(max(abs(stats::cov2cor(Sa) - stats::cov2cor(Sb))), 1e-8)
  expect_lt(max(abs(diag(Sa)[2:3] - diag(Sb)[2:3])), 1e-10)
  expect_gt(abs(Sa[1, 1] - Sb[1, 1]), 0.5)
  l1 <- .dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m))
  l2 <- .dyncop_loglik(q, m, adapt = .dyncop_adapt(q, m))
  expect_true(all(is.finite(c(l1, l2))))
  # not equivalent: the truth has the higher likelihood, by more than one unit
  # per ten entities (Kullback-Leibler divergence 0.71 per entity)
  expect_gt(sum(l1) - sum(l2), 4)
  expect_gt(max(abs(l1 - l2)), 1e-2)
})

test_that("Model C heckman: a Gaussian fit with four waves is regular and on target", {
  skip_if(!dc_full())
  # one sample of the four-wave design (T = 4, N = 300; default heckman truth)
  tr <- panel_dyncop_truth("gaussian", design = "heckman_exact")
  d <- panel_dyncop_sim(N = 300, T = 4, truth = tr, seed = 1041)
  w <- dc_warnings(fit <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                 initial = "heckman")))
  expect_true(fit$regular)
  expect_null(fit$boundary)
  expect_false(any(grepl("identif", w)))
  expect_identical(fit$n4, 300L)
  cf <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  z <- (cf - tr$link[names(cf)]) / se
  expect_true(all(is.finite(z)))
  expect_lt(max(abs(z)), 4)
  expect_true(any(fit$notes == .dyncop_msg_H3_global))
  expect_output(print(summary(fit)),
                "globally identified with four or more waves; kappa is weakly",
                fixed = TRUE)
  message(sprintf("Summary: Model C recovery, Gaussian heckman, T = 4, N = 300: max |z| %.2f over %d parameters",
                  max(abs(z)), length(z)))
})

test_that("Model C heckman: three-wave Gaussian fit, the note and no local-identification warning", {
  skip_if(!dc_full())
  tr <- panel_dyncop_truth("gaussian", design = "heckman_exact")
  d <- panel_dyncop_sim(N = 300, T = 3, truth = tr, seed = 1031)
  w <- dc_warnings(fit <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                 initial = "heckman")))
  expect_false(any(grepl("locally identified", w)))
  expect_false(any(grepl("locally identified", fit$warnings)))
  expect_true(any(grepl("with 0 entities of four or more waves", fit$notes, fixed = TRUE)))
  expect_output(print(summary(fit)), "wave 1 shares sigma (the thresholds)", fixed = TRUE)
  # a Clayton serial copula: not established, a warning below the threshold
  w <- dc_warnings(fit <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                 initial = "heckman", copula = "clayton")))
  expect_true(any(grepl("has not been established", w, fixed = TRUE)))
})
