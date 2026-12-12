# Model B: units invariance and factor levels of the estimands, population
# standard errors, cre_ti fits, threads, guards of the count measures, stage
# flags, and the step-1 boundary refit of a random effect.
# Helpers: helper-mcop-fit.R, helper-mcop.R.

# ---- units invariance of the estimand standard errors --------------------------

test_that("APE and joint_prob standard errors do not depend on regressor units", {
  skip_on_cran()
  x <- fit_gp()
  f1 <- x$fit
  sc <- 1e7
  d2 <- x$d
  d2$x1 <- d2$x1 * sc
  f2 <- fit_sim(d2, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1))
  # the fit itself is invariant (internal scaling of the regressors)
  expect_equal(unname(coef(f2)[["y2:x1"]] * sc), unname(coef(f1)[["y2:x1"]]),
               tolerance = 1e-6)
  # APE of the rescaled regressor: estimate and SE scale by 1/sc
  a1 <- ape(f1, "y2", "x1")
  a2 <- ape(f2, "y2", "x1")
  expect_equal(a2$estimate * sc, a1$estimate, tolerance = 1e-6)
  expect_equal(a2$std.error * sc, a1$std.error, tolerance = 1e-6)
  # the other regressor and the joint probability are unchanged
  b1 <- ape(f1, "y2", "x2")
  b2 <- ape(f2, "y2", "x2")
  expect_equal(b2$std.error, b1$std.error, tolerance = 1e-6)
  ev <- list(y1 = ev_gt(1), y2 = ev_eq(1))
  j1 <- joint_prob(f1, ev, nq = 15, nq_se = 9)
  j2 <- joint_prob(f2, ev, nq = 15, nq_se = 9)
  expect_equal(j2$estimate, j1$estimate, tolerance = 1e-6)
  expect_equal(j2$std.error, j1$std.error, tolerance = 1e-6)
  # the numerical Jacobian steps on the internal scale
  g <- function(p) p[2] * 3
  J1 <- .mcop_numjac(g, c(0, 2e-7), idx = 2, scale = c(1, 1e7))
  expect_equal(J1[1, 2], 3)
  expect_identical(.mcop_numjac(function(p) p[1], c(-Inf, 1))[1, 1], 0)
})

# ---- factor levels and interacted binaries in ape() ------------------------------

ape_factor_data <- function() {
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 80, T = 3, seed = 21)
  # x2 is 0/1. Its internal scale s = sd(x2) must not give (1 / s) * s == 1,
  # so that the scaled column times s is not exactly 0/1. With 240 rows and
  # 135 ones (mean 9/16) every sum in var() is exact, so s = sqrt(S / 239) is
  # the same number on every platform, and (1 / s) * s != 1. For other counts
  # the last bit of s depends on the platform (sums in long double, which is
  # double on arm64), so the count is set, not searched for: the first zeros
  # (or ones) are flipped until x2 has 135 ones.
  stopifnot(nrow(d) == 240L, all(d$x2 %in% c(0, 1)))
  k <- 135L - sum(d$x2)
  if (k > 0) d$x2[which(d$x2 == 0)[seq_len(k)]] <- 1
  if (k < 0) d$x2[which(d$x2 == 1)[seq_len(-k)]] <- 0
  s <- sd(d$x2)
  stopifnot(sum(d$x2) == 135, (1 / s) * s != 1)
  set.seed(9)
  d$f3 <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  d
}

test_that("ape() of a factor level is the contrast against the base level", {
  skip_on_cran()
  d <- ape_factor_data()
  fit3 <- suppressMessages(panel_mcopula(cbind(y1, y2) ~ x1 + f3, d, id = "id",
                                         time = "time", margins = c("gaussian", "probit"),
                                         n_starts = c(margin = 1, dep = 1),
                                         control = list(quad_check = FALSE)))
  # an example with coefficients b = 0.8, c = 1.5
  fit3$par["y2:f3c"] <- fit3$coefficients["y2:f3c"] <- 1.5
  fit3$par["y2:f3b"] <- fit3$coefficients["y2:f3b"] <- 0.8
  a3 <- ape(fit3, "y2", "f3b")
  expect_identical(attr(a3, "type"), "discrete")
  expect_identical(attr(a3, "contrast"), c(level = "b", base = "a"))
  pp <- .mcop_parts(fit3$par, fit3)
  rows <- .mcop_rows(fit3)
  eta <- .mcop_xb_rows(fit3$par, fit3, rows)[, 2]
  sc <- fit3$design[[2]]$scale
  fb <- rows$W[[2]][, "f3b"] * sc[["f3b"]]
  fc <- rows$W[[2]][, "f3c"] * sc[["f3c"]]
  eta0 <- eta - 0.8 * fb - 1.5 * fc                 # Mundlak means kept
  s2 <- sqrt(1 + pp$sd_b[2]^2)
  ref <- mean(pnorm((eta0 + 0.8) / s2) - pnorm(eta0 / s2))
  expect_equal(a3$estimate, ref, tolerance = 1e-12)
  expect_equal(round(a3$estimate, 4), 0.1842)
  expect_true(is.finite(a3$std.error) && a3$std.error > 0)
  # level c against the base; a factor level has no derivative
  ac <- ape(fit3, "y2", "f3c")
  expect_equal(ac$estimate, mean(pnorm((eta0 + 1.5) / s2) - pnorm(eta0 / s2)),
               tolerance = 1e-12)
  expect_error(ape(fit3, "y2", "f3b", type = "continuous"), "level of the factor")
  expect_error(ape(fit3, "y2", "f3"), "is a factor")
  expect_error(joint_pe(fit3, list(y2 = ev_eq(1)), "f3b", se = FALSE), "derivative")
  # a level column of a character variable gives the same contrast
  dch <- d
  dch$f3 <- as.character(dch$f3)
  fch <- suppressMessages(panel_mcopula(cbind(y1, y2) ~ x1 + f3, dch, id = "id",
                                        time = "time", margins = c("gaussian", "probit"),
                                        fixed = coef(fit3), n_starts = c(margin = 1, dep = 1),
                                        control = list(quad_check = FALSE)))
  expect_equal(ape(fch, "y2", "f3b")$estimate, a3$estimate, tolerance = 1e-10)
})

test_that("a regressor in interaction or transformed columns", {
  skip_on_cran()
  d <- ape_factor_data()
  fi <- suppressMessages(panel_mcopula(cbind(y1, y2) ~ x1 + x2 + x2:x1, d, id = "id",
                                       time = "time", margins = c("gaussian", "probit"),
                                       n_starts = c(margin = 1, dep = 1),
                                       control = list(quad_check = FALSE)))
  b <- coef(fi)
  pp <- .mcop_parts(fi$par, fi)
  s2 <- sqrt(1 + pp$sd_b[2]^2)
  eta <- predict(fi, type = "link")[, 2]
  x1 <- d$x1
  x2 <- d$x2
  # binary x2: both x2 and x2:x1 are switched; means kept
  eta0 <- eta - b[["y2:x2"]] * x2 - b[["y2:x1:x2"]] * x2 * x1
  eta1 <- eta0 + b[["y2:x2"]] + b[["y2:x1:x2"]] * x1
  a2 <- ape(fi, "y2", "x2")
  expect_identical(attr(a2, "type"), "discrete")
  expect_equal(a2$estimate, mean(pnorm(eta1 / s2) - pnorm(eta0 / s2)), tolerance = 1e-12)
  expect_true(is.finite(a2$std.error))
  # continuous x1: derivative through x1 and x2:x1
  a1 <- ape(fi, "y2", "x1")
  expect_equal(a1$estimate, mean(dnorm(eta / s2) / s2 * (b[["y2:x1"]] + b[["y2:x1:x2"]] * x2)),
               tolerance = 1e-7)
  # Gaussian outcome: APE of x1 = beta_x1 + beta_x2x1 mean(x2)
  expect_equal(ape(fi, "y1", "x1")$estimate, b[["y1:x1"]] + b[["y1:x1:x2"]] * mean(x2),
               tolerance = 1e-7)
  # an interaction column is not a variable
  expect_error(ape(fi, "y2", "x1:x2"), "not a variable")
  # joint_pe uses the same derivative
  ev <- list(y2 = ev_eq(1))
  expect_equal(joint_pe(fi, ev, "x1", se = FALSE, nq = 31)$estimate, a1$estimate,
               tolerance = 1e-6)
  # transformed column, variable given by name; per-equation poly() is refused
  dl <- d
  dl$z <- exp(d$x1 / 2)
  fl <- suppressMessages(panel_mcopula(list(y1 ~ log(z) + x2, y2 ~ log(z) + x2), dl, id = "id",
                                       time = "time", margins = c("gaussian", "probit"),
                                       n_starts = c(margin = 1, dep = 1),
                                       control = list(quad_check = FALSE)))
  expect_equal(ape(fl, "y1", "z")$estimate, coef(fl)[["y1:log(z)"]] * mean(1 / dl$z),
               tolerance = 1e-6)
  expect_error(ape(fl, "y1", "log(z)"), "not a variable")
  fp <- suppressMessages(panel_mcopula(list(y1 ~ poly(x1, 2) + x2, y2 ~ x1 + x2), d,
                                       id = "id", time = "time",
                                       margins = c("gaussian", "probit"),
                                       n_starts = c(margin = 1, dep = 1),
                                       control = list(quad_check = FALSE)))
  expect_error(ape(fp, "y1", "x1"), "cannot be recomputed")
})

# ---- robust 0/1 detection ---------------------------------------------------------

test_that("a 0/1 regressor is detected whatever its standard deviation", {
  skip_on_cran()
  d <- ape_factor_data()
  expect_false((1 / sd(d$x2)) * sd(d$x2) == 1)
  fit <- fit_sim(d, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1),
                 control = list(quad_check = FALSE))
  a <- ape(fit, "y2", "x2")
  expect_identical(attr(a, "type"), "discrete")
  expect_equal(a$estimate, ape(fit, "y2", "x2", type = "discrete")$estimate)
  expect_true(.mcop_is_binary(c(0, 1, 1 - 1e-15)))
  expect_false(.mcop_is_binary(c(0, 1, 2)))
})

# ---- population standard errors ------------------------------------------------------

test_that("population standard errors are NA when those of the fit are", {
  fit <- fit_gp()$fit
  f <- fit
  f$vcov[] <- NA_real_
  expect_true(is.na(ape(f, "y2", "x1", population = TRUE)$std.error))
  expect_true(is.na(ape(f, "y2", "x1")$std.error))
  skip_on_cran()
  # an irregular fit (Gumbel copula on negatively dependent data)
  d <- sim_panel(c("gaussian", "gaussian"), "gaussian", N = 150, T = 3, seed = 27,
                 natural = c("cop12:rho" = -0.4))
  fi <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = "gumbel",
                                 n_starts = c(margin = 1, dep = 1),
                                 control = list(quad_check = FALSE)))
  expect_false(fi$regular)
  expect_true(all(is.na(fi$influence)))
  expect_true(is.na(ape(fi, "y1", "x1", population = TRUE)$std.error))
})

# ---- cre_ti fits on an unbalanced panel ----------------------------------------------

fit_cre <- function(ct) cached_fit(paste0("cre_", ct), {
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 120, T = 3, seed = 2,
                 unbalanced = TRUE)
  list(d = d, fit = fit_sim(d, c("gaussian", "probit"), cre_ti = ct,
                            n_starts = c(margin = 1, dep = 1),
                            control = list(quad_check = FALSE)))
})

test_that("cre_ti fits; predict(newdata) and unseen Ti", {
  skip_on_cran()
  for (ct in c("intercept", "interact")) {
    x <- fit_cre(ct)
    f <- x$fit
    d <- x$d
    expect_false(f$balanced)
    expect_true(f$regular, label = ct)
    expect_true(any(startsWith(f$design[[2]]$columns, "Ti.")), label = ct)
    if (ct == "interact")
      expect_true(any(grepl(":Ti.", f$design[[2]]$columns, fixed = TRUE)))
    expect_true(all(is.finite(sqrt(diag(vcov(f))))))
    expect_lt(max(abs(predict(f, newdata = d) - fitted(f))), 1e-10)
    # an entity whose Ti was not in the estimation sample
    nd <- d[d$id == d$id[1], ][1, ]
    nd <- nd[rep(1, 6), ]
    nd$time <- 1:6
    expect_error(predict(f, newdata = nd), "Ti = 6")
  }
  # rows dropped by the listwise rule do not enter the newdata means
  x <- fit_cre("intercept")
  d <- x$d
  ids <- unique(d$id[duplicated(d$id)])[1:3]
  dn <- d
  dn$y1[match(ids, dn$id)] <- NA
  fn <- fit_sim(dn, c("gaussian", "probit"), cre_ti = "intercept",
                n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  pn <- predict(fn, newdata = dn)
  ok <- stats::complete.cases(dn[, c("y1", "y2", "x1", "x2")])
  expect_lt(max(abs(pn[ok, ] - fitted(fn))), 1e-10)
})

test_that("population SE of ape() on an unbalanced panel is the ratio-of-means delta method", {
  skip_on_cran()
  f <- fit_cre("intercept")$fit
  ap <- ape(f, "y2", "x1", population = TRUE)
  # explicit delta method of E[sum_t g_it] / E[Ti] with the parameter term
  rows <- .mcop_rows(f)
  gfun <- function(p) {
    eta <- .mcop_xb_rows(p, f, rows)[, 2]
    p[["y2:x1"]] * .mcop_mbar_d("probit", eta, .mcop_parts(p, f), 2)
  }
  g <- gfun(f$par)
  S <- as.vector(rowsum(g, rows$g, reorder = TRUE))
  Ti <- as.vector(table(rows$g))
  G <- .mcop_numjac(function(p) mean(gfun(p)), f$par, idx = which(f$layout$k %in% 2),
                    scale = f$scale)
  Z <- cbind(S, Ti, drop(f$influence %*% t(G)))
  N <- nrow(Z)
  grad <- c(1 / mean(Ti), -mean(S) / mean(Ti)^2, 1)
  # the parameter term G iota_i is not centred, as in the code
  # (its mean is the mean score at the estimate, about 0), so the two agree
  # to rounding (1e-10)
  v <- drop(t(grad) %*% (crossprod(sweep(Z, 2, c(mean(S), mean(Ti), 0))) / N^2) %*% grad)
  expect_equal(ap$estimate, mean(g))
  expect_equal(ap$std.error, sqrt(v), tolerance = 1e-10)
  # centring it as well changes the SE by about (mean G iota)^2 only
  vc <- drop(t(grad) %*% (crossprod(sweep(Z, 2, colMeans(Z))) / N^2) %*% grad)
  expect_equal(ap$std.error, sqrt(vc), tolerance = 1e-4)
  # Ti varies, so the balanced-panel centring would differ
  expect_gt(stats::sd(Ti), 0)
})

# ---- joint_pe() refuses given on the outcome of events --------------------------------

test_that("joint_pe() and joint_prob() refuse given on the same outcome", {
  fit <- fit_gp()$fit
  expect_error(joint_pe(fit, list(y2 = ev_eq(1)), "x1", given = list(y2 = ev_eq(0)),
                        se = FALSE), "different outcomes")
  expect_error(joint_prob(fit, list(y2 = ev_eq(1)), given = list(y2 = ev_eq(0)),
                          se = FALSE), "different outcomes")
})

# ---- Godambe cross-stage block against direct perturbation ----------------------------

test_that("Godambe D_w. equals a direct derivative of the omega scores", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 80, T = 3, seed = 1)
  f <- fit_sim(d, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1),
               control = list(quad_check = FALSE))
  jm <- f$mcop
  psi <- f$par_internal
  ad <- f$adapt
  lay <- jm$layout
  idx <- f$ifm$free_index
  wc <- which(lay$block[idx] %in% c("re", "cop"))
  Dw <- matrix(0, length(wc), length(idx))
  for (a in seq_along(idx)) {
    j <- idx[a]
    h <- 1e-5 * max(1, abs(psi[j]))
    pp <- psi
    pp[j] <- psi[j] + h
    gp <- .mcop_eval(pp, jm, ad)$grad[idx[wc]]
    pp[j] <- psi[j] - h
    gm <- .mcop_eval(pp, jm, ad)$grad[idx[wc]]
    Dw[, a] <- -(gp - gm) / (2 * h) / jm$N
  }
  D <- f$ifm$D
  expect_lt(max(abs(D[wc, ] - Dw)), 1e-7)
  # the upper cross block is zero (step 1 does not depend on omega)
  expect_identical(max(abs(D[-wc, wc])), 0)
  D2 <- D
  D2[wc, ] <- Dw
  D2i <- solve(D2)
  V2 <- (jm$N / (jm$N - 1)) * D2i %*% f$ifm$M %*% t(D2i) / jm$N
  se <- sqrt(diag(vcov(f)))[idx] * f$scale[idx]
  expect_lt(max(abs(sqrt(diag(V2)) / se - 1)), 1e-6)
})

# ---- threads under check, one-thread timing ------------------------------------------

test_that("the thread count is at most 2 under R CMD check, even when given", {
  old <- Sys.getenv("_R_CHECK_PACKAGE_NAME_", NA)
  Sys.setenv("_R_CHECK_PACKAGE_NAME_" = "PanelAI")
  on.exit(if (is.na(old)) Sys.unsetenv("_R_CHECK_PACKAGE_NAME_") else
    Sys.setenv("_R_CHECK_PACKAGE_NAME_" = old))
  expect_lte(.mcop_threads(8L), 2L)
  op <- options(PanelAI.threads = 6L)
  expect_lte(.mcop_threads(NULL), 2L)
  options(op)
})

test_that("the factor-2 rule uses the one-thread time", {
  r <- .mcop_factor2(5, 0.5, n = 300, nq = 5, method = "ml", ndep = 3, nml = 2,
                     threads = 4L, call_seconds_1thread = 20)
  expect_equal(r$projected, 200)
  expect_true(r$stop)
  expect_match(r$message, "with one thread")
  expect_match(r$message, "with 4 threads")
  # the projected run time uses the time with the fit's threads
  expect_equal(r$run_seconds, 5 * (40 * 3 + 150 * 2) + 0.5 * 10 * 5)
})

# ---- guards of the count measure in the covariance decomposition --------------------

test_that("count measures with non-finite or huge means", {
  G <- 3L
  tab <- list(lo = -1, h = 1, G = G, D = matrix(0, G + 4, G + 4),
              R1 = matrix(0, G + 4, G + 4), R2 = matrix(0, G + 4, G + 4),
              T = matrix(0, G + 4, G + 4))
  pois <- list(type = 3L, sigma = 1, alpha = 1, kappa = numeric(0), gaps = numeric(0))
  gau <- list(type = 0L, sigma = 1, alpha = 1, kappa = numeric(0), gaps = numeric(0))
  expect_error(.mcop_covdec_cpp(tab, 800, 0, 0, 0, 1, pois, gau), "not finite")
  nb <- list(type = 4L, sigma = 1, alpha = 50, kappa = numeric(0), gaps = numeric(0))
  expect_warning(.mcop_covdec_call(tab, log(1e7), 0, 0, 0, 1, nb, gau), "truncated")
})

# ---- stage flags, seeds of extra starts, final Hessian -------------------------------

test_that("fit$flags$stages holds the flags of every stage", {
  fit <- fit_gp()$fit
  st <- fit$flags$stages
  expect_named(st, c("step1", "step2"))
  expect_length(st$step1, 2L)
  expect_true(all(c("no_regular", "top_irregular", "multiple_maxima") %in% names(st$step2)))
  expect_identical(fit$flags$re_boundary, c(y1 = FALSE, y2 = FALSE))
  expect_identical(fit$re_boundary, character(0))
})

test_that("extra step-1 starts depend on the seed", {
  x <- sim_model(c("gaussian", "probit"), N = 20, T = 3)
  um <- uni_model(x$d, 1, "gaussian")
  um0 <- uni_model(x$d, 1, "gaussian", re = "none")
  starts <- list()
  local_mocked_bindings(.mcop_run = function(model, start, free, control, label = "") {
    starts[[label]] <<- start
    list(par = start, loglik = -1, label = label, free = free, code = 0L, outer_ok = TRUE,
         aborted = FALSE, grad = NULL, H = NULL)
  }, .mcop_reg_of = function(...) list(regular = TRUE, boundary = ""))
  ctl <- .mcop_control(list())
  .mcop_step1_one(um, um0, numeric(0), 3L, ctl, seed = 1L, k = 1L)
  s1 <- starts
  starts <- list()
  .mcop_step1_one(um, um0, numeric(0), 3L, ctl, seed = 2L, k = 1L)
  expect_identical(s1$s1, starts$s1)
  expect_false(identical(s1$s3, starts$s3))
})

test_that("the reported Hessian uses the final adaptive nodes", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 80, T = 3, seed = 2)
  d1 <- data.frame(id = d$id, time = d$time, y1 = d$y2, x1 = d$x1, x2 = d$x2)
  f <- fit_sim(d1, "probit", n_starts = c(margin = 1), control = list(quad_check = FALSE))
  idx <- which(f$free)
  H <- .mcop_hessian(f$par_internal, f$mcop, f$adapt, idx)
  expect_lt(max(abs(f$hessian - H)), 1e-8 * max(abs(H)))
})

# ---- step-1 boundary refit: random effect at the boundary ----------------------------

fit_bnd <- function() cached_fit("bnd", {
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 150, T = 3, seed = 1,
                 natural = c("y1:sd_b" = 0))
  list(d = d, fit = suppressWarnings(fit_sim(d, c("gaussian", "probit"),
                                             n_starts = c(margin = 1, dep = 1))))
})

test_that("boundary refit: sd_b at the boundary is fixed at 0, the fit is regular with finite SEs", {
  skip_on_cran()
  x <- fit_bnd()
  f <- x$fit
  expect_identical(f$re_boundary, "y1")
  expect_identical(f$flags$re_boundary, c(y1 = TRUE, y2 = FALSE))
  expect_true(any(grepl("at the boundary", f$warnings)))
  expect_true(any(grepl("Self and Liang 1987", f$warnings)))
  expect_true(f$regular)
  expect_identical(coef(f)[["y1:log_sd_b"]], -Inf)
  expect_false(f$free[["y1:log_sd_b"]])
  expect_false(f$free[["re:z_12"]])
  expect_identical(coef(f)[["re:z_12"]], 0)
  expect_identical(coef(f, scale = "natural")[["y1:sd_b"]], 0)
  se <- sqrt(diag(vcov(f)))
  expect_true(all(is.finite(se[f$free]) & se[f$free] > 0))
  # the random effect of y1 is not in the quadrature (D = 1 active slot)
  expect_identical(f$adapt$dims, 2L)
  expect_identical(ncol(f$adapt$zhat), 1L)
  # the reduced quadrature equals the full-dimension pure-R reference
  lc <- .mcop_loglik(f$par_internal, f$mcop, adapt = f$adapt)
  lr <- .mcop_loglik(f$par_internal, f$mcop, adapt = f$adapt, engine = "R")
  expect_lt(max(abs(lc - lr)), 1e-10)
  # step 1 of y1: the initial runs and the boundary refit are both reported
  r1 <- f$runs[f$runs$stage == "margin" & f$runs$outcome == 1, ]
  expect_true(any(startsWith(r1$run, "b")) && any(startsWith(r1$run, "s")))
  expect_true(all(r1$regular[startsWith(r1$run, "b")]))
  # methods and estimands
  s <- summary(f)
  expect_true(is.na(s$natural["y1:sd_b", "Std. Error"]))
  expect_output(print(s), "Random effect at the boundary: y1")
  dp <- dependence(f, covariance = FALSE)
  expect_identical(dp$estimate[dp$measure == "sd_b" & dp$pair == "y1"], 0)
  expect_true(is.na(dp$std.error[dp$measure == "sd_b" & dp$pair == "y1"]))
  expect_identical(dp$estimate[dp$measure == "re_corr"], 0)
  expect_true(is.finite(ape(f, "y2", "x1")$std.error))
  expect_true(is.finite(joint_prob(f, list(y1 = ev_gt(1), y2 = ev_eq(1)), nq = 15,
                                   nq_se = 9)$std.error))
})

test_that("boundary refit: full ML keeps sd_b at the boundary; K = 1 and K = 3", {
  skip_on_cran()
  x <- fit_bnd()
  fm <- suppressWarnings(fit_sim(x$d, c("gaussian", "probit"), method = "ml",
                                 n_starts = c(margin = 1, dep = 1, ml = 1),
                                 control = list(quad_check = FALSE)))
  expect_identical(fm$re_boundary, "y1")
  expect_true(fm$regular)
  expect_false(fm$free[["y1:log_sd_b"]])
  expect_true(all(is.finite(sqrt(diag(vcov(fm)))[fm$free])))
  # K = 1
  f1 <- suppressWarnings(fit_sim(x$d[, c("id", "time", "y1", "x1", "x2")], "gaussian",
                                 n_starts = c(margin = 1), control = list(quad_check = FALSE)))
  expect_identical(f1$re_boundary, "y1")
  expect_true(f1$regular)
  expect_true(all(is.finite(sqrt(diag(vcov(f1)))[f1$free])))
  # K = 3: the boundary outcome is a non-pivot outcome; two correlations fixed
  d3 <- sim_panel(c("gaussian", "gaussian", "probit"), "gaussian", N = 150, T = 3, seed = 1,
                  pivot = 2, natural = c("y1:sd_b" = 0))
  f3 <- suppressWarnings(fit_sim(d3, c("gaussian", "gaussian", "probit"), pivot = 2,
                                 n_starts = c(margin = 1, dep = 1),
                                 control = list(quad_check = FALSE)))
  expect_identical(f3$re_boundary, "y1")
  expect_true(f3$regular)
  expect_identical(sum(!f3$free[f3$layout$type == "re_z"]), 2L)
  expect_identical(length(f3$adapt$dims), 2L)
  expect_true(all(is.finite(sqrt(diag(vcov(f3)))[f3$free])))
  nt <- summary(f3)$natural
  expect_true(is.na(nt["y1:sd_b", "Std. Error"]))
  expect_true(is.finite(nt["re:r_32", "Std. Error"]))
})
