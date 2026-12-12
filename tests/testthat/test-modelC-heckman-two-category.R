# Model C, initial = "heckman": the ordered probit with two observed categories and
# the independence copula.
# - An ordered probit with two observed categories is the probit in every probit
#   rule of heckman: the refusal without the opt-in, the equivalent-point restarts,
#   the withheld boundary refit and fit$unreliable.
# - The independence copula with a latent-normal margin has a note.
# - The notes of case (b) say "on sd_b > 0".

# The probit sample at a point where the three-wave probit correlation system has
# two solutions, and the same sample coded as an ordered outcome.
ecfix_data <- function(N = 40, seed = 32, shift = 1) {
  tr <- panel_dyncop_truth("probit", design = "heckman_exact",
                           natural = list(kappa = 2.3391, sd_b = sqrt(0.3634), rho = 0.7481))
  d <- panel_dyncop_sim(N = N, T = 3, margin = "probit", design = "heckman_exact", truth = tr,
                        seed = seed)
  d2 <- d
  d2$y <- if (identical(shift, "gap")) 1 + 2 * d$y else d$y + shift
  list(probit = d, oprobit = d2, truth = tr)
}
# (an outcome coded 1, 3 needs lag = "linear": the indicator of the empty
# category is a column of zeros)
ecfix_model <- function(d, margin, nq = 61L, lag = "default") {
  .dyncop_prepare(.dyncop_model(panel_frame(y ~ x, d, "id", "time"), margin, lag = lag,
                                initial = "heckman", nq = nq, quiet = TRUE), "full")
}
# Probit parameters (internal link scale) in the layout of the ordered probit
# with two categories: cut1 = -intercept, and the wave-1 constant is shifted
# by the threshold.
ecfix_map <- function(pP, mO) {
  lay <- mO$layout
  pO <- stats::setNames(numeric(nrow(lay)), lay$name)
  com <- intersect(names(pP), names(pO))
  pO[com] <- pP[com]
  pO[["lag.y2"]] <- pP[["lag.y"]]
  pO[["cut1"]] <- -pP[["(Intercept)"]]
  pO[["w1:(Intercept)"]] <- pP[["w1:(Intercept)"]] + pO[["cut1"]]
  pO
}

test_that("Model C heckman: the helper counts the observed categories", {
  mk <- function(margin, J = NA_integer_, J_obs = NULL)
    c(list(margin = margin, J = J), if (!is.null(J_obs)) list(J_obs = J_obs))
  expect_true(.dyncop_is_probit_like(mk("probit")))
  expect_true(.dyncop_is_probit_like(mk("oprobit", 2L)))
  expect_true(.dyncop_is_probit_like(mk("oprobit", 2L, 2L)))
  expect_false(.dyncop_is_probit_like(mk("oprobit", 3L)))
  expect_false(.dyncop_is_probit_like(mk("oprobit", 3L, 3L)))
  expect_true(.dyncop_is_probit_like(mk("oprobit", 3L, 2L)))      # coded 1, 3
  expect_true(.dyncop_is_probit_like(mk("oprobit", 5L, 2L)))
  expect_false(.dyncop_is_probit_like(mk("oprobit", 5L, 4L)))
  for (mg in c("gaussian", "tobit", "poisson", "negbin"))
    expect_false(.dyncop_is_probit_like(mk(mg)))
  # the model object carries the count
  x <- ecfix_data(N = 12)
  m <- ecfix_model(x$oprobit, "oprobit", nq = 5L)
  expect_identical(c(m$J, m$J_obs), c(2L, 2L))
  expect_true(.dyncop_is_probit_like(m))
  m13 <- ecfix_model(ecfix_data(N = 12, shift = "gap")$oprobit, "oprobit", nq = 5L,
                     lag = "linear")
  expect_identical(c(m13$J, m13$J_obs), c(3L, 2L))
  expect_true(.dyncop_is_probit_like(m13))
  expect_identical(.dyncop_heck_case(m13), "a")
  expect_true(any(grepl("not observed", m13$notes)))
  d3 <- panel_dyncop_sim(N = 30, T = 3, margin = "oprobit", design = "heckman_exact", seed = 5)
  m3 <- ecfix_model(d3, "oprobit", nq = 5L)
  expect_identical(c(m3$J, m3$J_obs), c(3L, 3L))
  expect_false(.dyncop_is_probit_like(m3))
  expect_identical(.dyncop_heck_case(m3), "b")
  expect_true(is.na(ecfix_model(x$probit, "probit", nq = 5L)$J_obs))
})

test_that("Model C heckman: the two-category ordered probit is refused unless opted in", {
  x <- ecfix_data(N = 12)
  ctl <- .dyncop_control(list())
  ctl_p <- .dyncop_control(list(allow_heckman_probit = TRUE))
  dl <- list(list(d = x$oprobit, lag = "default"),
             list(d = ecfix_data(N = 12, shift = "gap")$oprobit, lag = "linear"))
  for (k in dl) {
    d <- k$d
    m <- ecfix_model(d, "oprobit", nq = 5L, lag = k$lag)
    expect_error(.dyncop_rules(m, "auto", ctl, quiet = TRUE), "is refused by default")
    expect_error(.dyncop_rules(m, "auto", ctl, quiet = TRUE),
                 "ordered probit margin with two observed categories", fixed = TRUE)
    out <- .dyncop_rules(m, "auto", ctl_p, quiet = TRUE)
    expect_identical(out$warn, .dyncop_msg_H3)
    expect_length(out$note, 0L)
    # the user-level call is refused before any fit
    expect_error(suppressMessages(
      panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "oprobit", lag = k$lag,
                   initial = "heckman")), "allow_heckman_probit")
  }
  # the probit message is unchanged
  expect_error(.dyncop_rules(ecfix_model(x$probit, "probit", nq = 5L), "auto", ctl,
                             quiet = TRUE),
               "initial = 'heckman' with a probit margin is refused by default: with three waves",
               fixed = TRUE)
  # three observed categories: not refused, a note
  d3 <- panel_dyncop_sim(N = 30, T = 3, margin = "oprobit", design = "heckman_exact", seed = 5)
  out <- .dyncop_rules(ecfix_model(d3, "oprobit", nq = 5L), "auto", ctl, quiet = TRUE)
  expect_length(out$warn, 0L)
  expect_match(out$note, "may be weakly identified.", fixed = TRUE)
  # under wooldridge the two-category ordered probit is not touched
  expect_no_error(.dyncop_rules(
    .dyncop_prepare(.dyncop_model(panel_frame(y ~ x, x$oprobit, "id", "time"), "oprobit",
                                  initial = "wooldridge", nq = 5L, quiet = TRUE), "total"),
    "auto", ctl, quiet = TRUE))
})

test_that("Model C heckman: the two-category ordered probit is the probit: one equivalent point", {
  skip_on_cran()   # 1.1 s in CRAN mode
  x <- ecfix_data(N = 20)
  mP <- ecfix_model(x$probit, "probit")
  mO <- ecfix_model(x$oprobit, "oprobit")
  tl <- x$truth$link
  pP <- stats::setNames(tl[mP$layout$name] * mP$layout$scale, mP$layout$name)
  pO <- ecfix_map(pP, mO)
  ll <- function(p, m) .dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m))
  lP <- ll(pP, mP)
  # the same likelihood, entity by entity
  expect_lt(max(abs(lP - ll(pO, mO))), 1e-10)
  # one equivalent point, as for the probit, and it is the probit's
  qP <- .dyncop_heck_points(pP, mP, seed = 1L)
  qO <- .dyncop_heck_points(pO, mO, seed = 1L)
  expect_length(qP, 1L)
  expect_length(qO, 1L)
  qP <- qP[[1L]]
  qO <- qO[[1L]]
  expect_lt(max(abs(qO - ecfix_map(qP, mO))), 1e-8)
  expect_lt(abs(.dyncop_kappa_nat(qO[["w1:kappa"]]) - 0.8463), 1e-3)     # reference value
  expect_gt(abs(qO[["w1:(Intercept)"]] - pO[["w1:(Intercept)"]]), 1e-3)
  # observationally equivalent: equal entity log-likelihoods
  expect_lt(max(abs(ll(qO, mO) - lP)), 1e-10)
  # the wave-1 constant matters: scaled like the other wave-1 coefficients (the
  # probit rule), the point is not equivalent
  f1 <- qO[["w1:x"]] / pO[["w1:x"]]
  bad <- qO
  bad[["w1:(Intercept)"]] <- pO[["w1:(Intercept)"]] * f1
  expect_gt(max(abs(ll(bad, mO) - lP)), 1e-3)
  # coded 1, 3 (an empty middle category; linear lag, 1 + 2 y of the probit):
  # the same model once the two thresholds coincide
  m13 <- ecfix_model(ecfix_data(N = 20, shift = "gap")$oprobit, "oprobit", lag = "linear")
  l13 <- m13$layout
  p13 <- stats::setNames(numeric(nrow(l13)), l13$name)
  com <- intersect(names(pP), names(p13))
  p13[com] <- pP[com]
  lam <- pP[["lag.y"]] / mP$layout$scale[mP$layout$name == "lag.y"]
  p13[["lag.y"]] <- lam / 2 * l13$scale[l13$name == "lag.y"]
  p13[["cut1"]] <- lam / 2 - pP[["(Intercept)"]]
  p13[["w1:(Intercept)"]] <- pP[["w1:(Intercept)"]] + p13[["cut1"]]
  p13[["log_dcut2"]] <- -30
  expect_lt(max(abs(ll(p13, m13) - lP)), 1e-8)
  q13 <- .dyncop_heck_points(p13, m13, seed = 1L)
  expect_length(q13, 1L)
  expect_lt(max(abs(ll(q13[[1L]], m13) - lP)), 1e-8)
  # coded 2, 3 (an empty BOTTOM category; linear lag, 2 + y of the probit, the
  # first threshold far below the second): the threshold between the two
  # observed categories is the second one, not the first, so the equivalent
  # point must scale the wave-1 constant around the second
  m23 <- ecfix_model(ecfix_data(N = 20, shift = 2)$oprobit, "oprobit", lag = "linear")
  expect_identical(c(m23$J, m23$J_obs), c(3L, 2L))
  l23 <- m23$layout
  p23 <- stats::setNames(numeric(nrow(l23)), l23$name)
  com <- intersect(names(pP), names(p23))
  p23[com] <- pP[com]
  p23[["lag.y"]] <- lam * l23$scale[l23$name == "lag.y"]
  cut2 <- 2 * lam - pP[["(Intercept)"]]
  p23[["cut1"]] <- cut2 - 40
  p23[["log_dcut2"]] <- log(40)
  p23[["w1:(Intercept)"]] <- pP[["w1:(Intercept)"]] + cut2
  expect_lt(max(abs(ll(p23, m23) - lP)), 1e-8)
  q23 <- .dyncop_heck_points(p23, m23, seed = 1L)
  expect_length(q23, 1L)
  expect_lt(max(abs(ll(q23[[1L]], m23) - lP)), 1e-8)
  # with the first threshold in place of the one between the observed
  # categories the point is far from equivalent (a deliberately wrong version: 318)
  f1 <- q23[[1L]][["w1:x"]] / p23[["w1:x"]]
  f2 <- q23[[1L]][["x"]] / p23[["x"]]
  bad23 <- q23[[1L]]
  c1 <- p23[["cut1"]]
  bad23[["w1:(Intercept)"]] <- (p23[["w1:(Intercept)"]] - c1) * f1 + c1 * f2
  expect_gt(max(abs(ll(bad23, m23) - lP)), 1)
  # three categories: no equivalent point
  fx <- dc_fix("oprobit", "gaussian", T = 3, N = 20, seed = 12, initial = "heckman")
  expect_length(.dyncop_heck_points(fx$par$truth, fx$m), 0L)
})

test_that("Model C heckman: an irregular two-category ordered-probit fit is flagged unreliable", {
  # as the probit (test 'Model C ridge policy'): one cheap run
  cheap <- list(allow_heckman_probit = TRUE, maxit = 1L, outer_max = 1L, polish_max = 1L,
                heckman_restarts = FALSE, quad_check = FALSE)
  # (on CRAN N = 12 and three fixed nodes, 1.2 s against 6 s; the state of the
  # fit is the same: irregular, no withheld refit)
  full <- dc_full()
  d <- panel_dyncop_sim(N = if (full) 20 else 12, T = 3, margin = "probit",
                        design = "heckman_exact", seed = 151)
  d$y <- d$y + 1
  w <- dc_warnings(fo <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "oprobit", initial = "heckman",
                 n_starts = 1L, nq = if (full) 5L else 3L, adaptive = full, control = cheap)))
  expect_false(fo$regular)
  expect_false(isTRUE(fo$boundary$withheld))
  expect_true(fo$unreliable)
  expect_true(any(w == .dyncop_msg_H3))
  expect_identical(fo$dyn$J_obs, 2L)
  expect_true(any(grepl("point estimates are not reliable", utils::capture.output(print(fo)))))
})

test_that("Model C heckman: the boundary refit is withheld for the two-category ordered probit", {
  skip_if(!dc_full())
  # the sample of the withheld-refit probit test (N = 120, w1:kappa fixed), coded 1, 2
  tr <- panel_dyncop_truth("probit", design = "heckman_exact")
  d <- panel_dyncop_sim(N = 120, T = 3, truth = tr, seed = 401)
  d$y <- d$y + 1
  expect_error(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "oprobit", initial = "heckman",
                 nq = 7L)), "is refused by default")
  w <- dc_warnings(f <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "oprobit", initial = "heckman",
                 nq = 7L, fixed = c("w1:kappa" = unname(tr$link[["w1:kappa"]])),
                 control = list(allow_heckman_probit = TRUE))))
  b <- f$boundary
  expect_false(is.null(b))
  expect_true(b$withheld)
  expect_false(b$kept)
  expect_true(f$free[["log_sd_b"]])
  expect_true(any(grepl("is not adopted (a safeguard)", w, fixed = TRUE)))
  expect_true(any(grepl("ordered probit margin with two observed categories", w, fixed = TRUE)))
  expect_identical(f$unreliable, !isTRUE(f$regular))
  expect_true(any(grepl("not adopted", utils::capture.output(print(f)))))
  message(sprintf(paste0("Summary: Model C, N = 120 two-category ordered-probit heckman (kappa fixed): ",
                         "loglik %.3f, regular %s, boundary refit (LR %.2f) withheld %s, ",
                         "unreliable %s"), f$loglik, f$regular, b$LR, b$withheld, f$unreliable))
})

test_that("Model C heckman: latent-normal margin, independence copula: a note, no warning", {
  ctl <- .dyncop_control(list())
  ctl_p <- .dyncop_control(list(allow_heckman_probit = TRUE))
  r <- function(...) .dyncop_rules(..., quiet = TRUE)
  mk <- function(margin, n4 = 0L, N = 1000L, J = NA_integer_) {
    Ti <- c(rep(4L, n4), rep(3L, N - n4))
    list(N = N, n4 = n4, margin = margin, family = "independence", link_type = "constant",
         uses_gap = FALSE, gas = FALSE, initial = "heckman", Mi = Ti, Ti = Ti, J = J)
  }
  for (mg in c("gaussian", "tobit")) for (n4 in c(0L, 200L)) {
    m <- mk(mg, n4)
    expect_identical(.dyncop_heck_case(m), "i")
    out <- r(m, "auto", ctl)
    expect_length(out$warn, 0L)
    expect_length(out$note, 1L)
    expect_match(out$note, paste0("with the independence copula: on sd_b > 0, kappa and sd_b ",
                                  "are globally identified with three or more waves (the ",
                                  "model is the restriction rho = 0 of the Gaussian copula",
                                  "); kappa is weakly identified when sd_b is small ",
                                  "relative to sigma."), fixed = TRUE)
    expect_false(grepl("not been established", out$note))
    expect_identical(out$family, "independence")
  }
  # probit (opt-in) and ordered probit: at the level of the correlations
  expect_error(r(mk("probit"), "auto", ctl), "is refused by default")
  expect_error(r(mk("oprobit", J = 2L), "auto", ctl), "is refused by default")
  for (m in list(mk("probit"), mk("oprobit", J = 2L), mk("oprobit", J = 4L))) {
    out <- r(m, "auto", ctl_p)
    expect_length(out$warn, 0L)
    expect_match(out$note, "at the level of the correlations of the composite errors (the model",
                 fixed = TRUE)
    expect_match(out$note, "weakly identified when sd_b is small.", fixed = TRUE)
    expect_false(grepl("locally identified", out$note))
  }
  # a count margin stays in case (c)
  for (mg in c("poisson", "negbin")) {
    expect_identical(.dyncop_heck_case(mk(mg)), "c")
    out <- r(mk(mg), "auto", ctl)
    expect_match(out$warn, "global identification of kappa and sd_b under initial = 'heckman' has not been established",
                 fixed = TRUE)
  }
  # the identity behind the note (Gaussian margin, rho = 0): Cov(u2, u3) is
  # sigma_b^2, Var(u2) gives sigma^2 and Cov(u1, u2) = kappa sigma_b^2
  S <- 0.49 * tcrossprod(c(-1.3, 1, 1)) + 1.7 * diag(3)
  expect_equal(c(S[2, 3], S[2, 2] - S[2, 3], S[1, 2] / S[2, 3]), c(0.49, 1.7, -1.3))
  # no equivalent-point restart with this copula
  fx <- dc_fix("probit", "independence", T = 3, N = 12, seed = 12, initial = "heckman", nq = 5L)
  expect_length(.dyncop_heck_points(fx$par$truth, fx$m), 0L)
})

test_that("Model C heckman: Gaussian fit, independence copula: no identification warning", {
  # one cheap run: the rule is applied by the fitter (note in fit$notes)
  d <- panel_dyncop_sim(N = 60, T = 3, margin = "gaussian", design = "heckman_exact", seed = 152)
  w <- dc_warnings(f <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", initial = "heckman",
                 copula = "independence", nq = 5L, n_starts = 1L,
                 control = list(quad_check = FALSE, heckman_restarts = FALSE, maxit = 1L,
                                outer_max = 1L, polish_max = 1L))))
  expect_false(any(grepl("not been established", w)))
  expect_false(any(grepl("identif", f$warnings)))
  expect_true(any(grepl("with the independence copula: on sd_b > 0, kappa and sd_b are globally",
                        f$notes, fixed = TRUE)))
})

test_that("Model C heckman: the notes of case (b) are stated on sd_b > 0", {
  expect_match(.dyncop_msg_H3_global, "on sd_b > 0, globally identified", fixed = TRUE)
  expect_match(.dyncop_msg_H3_weak, "on sd_b > 0, kappa, sd_b and rho are identified",
               fixed = TRUE)
  expect_match(.dyncop_msg_H3_indep, "on sd_b > 0", fixed = TRUE)
  # the texts that the help page and the plugin contract quote are kept
  expect_match(.dyncop_msg_H3_global,
               "globally identified with four or more waves; kappa is weakly identified when sd_b is small relative to sigma",
               fixed = TRUE)
  expect_match(sprintf(.dyncop_msg_H3_weak, 0L), "with 0 entities of four or more waves",
               fixed = TRUE)
})
