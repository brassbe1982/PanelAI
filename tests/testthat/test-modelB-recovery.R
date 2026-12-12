# Model B estimators on simulated data: truth recovery (reduced form),
# independence fits, K = 1 coefficients against other packages, within
# estimates, IFM against ML, K = 3. The full-size truth recovery and Monte
# Carlo are run by inst/validation/modelB_recovery.R.

test_that("truth recovery, K = 2, IFM (CRAN-light): every parameter within 4 SE", {
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 200, T = 3, seed = 221)
  f <- fit_sim(d, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1),
               control = list(quad_check = FALSE))
  expect_true(f$regular)
  z <- zscores(d, f)
  expect_lt(max(abs(z)), 4)
  # function level: D block lower triangular, M symmetric psd, V symmetric
  D <- f$ifm$D
  lay <- f$layout
  isw <- lay$block[f$ifm$free_index] %in% c("re", "cop")
  k_of <- lay$k[f$ifm$free_index]
  for (a in which(!isw)) for (b in seq_along(isw))
    if (b != a && (isw[b] || k_of[b] != k_of[a])) expect_identical(D[a, b], 0)
  M <- f$ifm$M
  expect_true(isSymmetric(M))
  expect_gte(min(eigen(M, symmetric = TRUE, only.values = TRUE)$values), -1e-10)
  expect_true(isSymmetric(unname(vcov(f)), tol = 1e-10))
  # the naive variance of omega is stored
  j <- c("re:z_12", "cop12:z_rho")
  expect_true(all(diag(f$ifm$V_naive[j, j]) > 0))
})

test_that("truth recovery, K = 2, full ML and IFM, three designs", {
  skip_on_cran()
  # nq = 9 for the count design: with nq = 7 the quadrature check
  # (2 nq + 1 nodes) moves the log-likelihood by 0.015 > 0.01 and warns.
  des <- list(list(m = c("probit", "poisson"), c = "frank", r = 0, N = 300, nq = 7),
              list(m = c("tobit", "negbin"), c = "clayton", r = 180, N = 300, nq = 9),
              list(m = c("oprobit", "gaussian"), c = "gumbel", r = 0, N = 300, nq = 7))
  for (i in seq_along(des)) {
    ds <- des[[i]]
    d <- sim_panel(ds$m, ds$c, ds$r, N = ds$N, T = 3, seed = 2220 + i)
    lab <- paste(paste(ds$m, collapse = "/"), ds$c)
    t0 <- proc.time()[[3]]
    f <- fit_sim(d, ds$m, copula = ds$c, rotation = ds$r, method = "ml", nq = ds$nq,
                 n_starts = c(margin = 1, dep = 2, ml = 2))
    message(sprintf("Summary: Model B recovery (reduced) %s, N = %d, T = 3, ML: %.1f s, max |z| = %.2f (ML), %.2f (IFM)",
                    lab, ds$N, proc.time()[[3]] - t0, max(abs(zscores(d, f))),
                    max(abs((f$ifm$par - truth_of(d, f)) / sqrt(diag(f$ifm$V))))))
    expect_true(f$regular, label = lab)
    expect_lt(max(abs(zscores(d, f))), 4, label = lab)
    expect_lt(max(abs((f$ifm$par - truth_of(d, f)) / sqrt(diag(f$ifm$V)))), 4, label = lab)
    # IFM and ML agree to a fraction of a standard error
    expect_lt(max(abs(coef(f) - f$ifm$par) / sqrt(diag(vcov(f)))), 1, label = lab)
    # the two ML variances are close under correct specification
    rs <- sqrt(diag(vcov(f))) / sqrt(diag(vcov(f, type = "hessian")))
    expect_true(all(rs > 0.7 & rs < 1.4), label = lab)
    expect_equal(nrow(f$runs[f$runs$stage == "ml", ]), 2L)
  }
})

test_that("independence copula and diagonal Sigma_b give the separate CRE fits (full ML)", {
  skip_on_cran()
  d <- sim_panel(c("probit", "poisson"), "independence", N = 150, T = 3, seed = 55)
  f <- fit_sim(d, c("probit", "poisson"), copula = "independence", re = "diagonal",
               method = "ml", n_starts = c(margin = 1, dep = 1, ml = 3))
  expect_false(any(grepl("^re:|^cop", names(coef(f)))))
  for (k in 1:2) {
    dk <- d
    dk$y1 <- d[[paste0("y", k)]]
    u <- fit_sim(dk, c("probit", "poisson")[k], n_starts = c(margin = 2))
    j <- grep(paste0("^y", k, ":"), names(coef(f)))
    expect_lt(maxabs(coef(f)[j], coef(u)), 1e-5)
  }
  expect_true(f$regular)
})

test_that("K = 1 probit and Poisson coefficients against lme4::glmer(nAGQ = 25)", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  for (k in 1:2) {
    mg <- c("probit", "poisson")[k]
    d <- sim_panel(c(mg, "gaussian"), "gaussian", N = 300, T = 4, seed = 150 + k)
    f <- fit_sim(d, mg, nq = 11, n_starts = c(margin = 2))
    d$mean.x1 <- ave(d$x1, d$id)
    d$mean.x2 <- ave(d$x2, d$id)
    fam <- if (mg == "probit") binomial(link = "probit") else poisson()
    g <- suppressMessages(lme4::glmer(y1 ~ x1 + x2 + mean.x1 + mean.x2 + (1 | id), data = d,
                                      family = fam, nAGQ = 25,
                                      control = lme4::glmerControl(optimizer = "bobyqa",
                                                                   optCtrl = list(maxfun = 1e5))))
    expect_lt(abs(f$loglik - as.numeric(logLik(g))), 1e-3, label = mg)
    b <- coef(f)[paste0("y1:", c("(Intercept)", "x1", "x2", "mean.x1", "mean.x2"))]
    expect_lt(maxabs(b, lme4::fixef(g)), 1e-3, label = mg)
    expect_lt(abs(exp(coef(f)[["y1:log_sd_b"]]) - sqrt(unlist(lme4::VarCorr(g)))), 1e-3,
              label = mg)
  }
})

test_that("K = 1 Tobit coefficients against censReg, ordered probit against ordinal::clmm", {
  skip_on_cran()
  skip_if_not_installed("censReg")
  skip_if_not_installed("ordinal")
  skip_if_not_installed("plm")
  # Note: parametrisations checked here:
  # censReg's random-effects Tobit has y* = x'b + mu_i + nu_it with
  # logSigmaMu = log sd_b and logSigmaNu = log sigma; clmm has
  # P(y <= j) = pnorm(theta_j - x'b - b_i), i.e. our kappa_j and gamma.
  d <- sim_panel(c("tobit", "gaussian"), "gaussian", N = 250, T = 4, seed = 153)
  d$mean.x1 <- ave(d$x1, d$id)
  d$mean.x2 <- ave(d$x2, d$id)
  f <- fit_sim(d, "tobit", nq = 11, n_starts = c(margin = 2))
  pd <- plm::pdata.frame(d, index = c("id", "time"))
  cr <- suppressWarnings(censReg::censReg(y1 ~ x1 + x2 + mean.x1 + mean.x2, left = 0,
                                          data = pd, method = "BHHH", nGHQ = 40,
                                          iterlim = 500))
  cc <- coef(cr)
  expect_lt(abs(f$loglik - as.numeric(logLik(cr))), 1e-3)
  b <- coef(f)[paste0("y1:", c("(Intercept)", "x1", "x2", "mean.x1", "mean.x2"))]
  expect_lt(maxabs(b, cc[1:5]), 1e-3)
  expect_lt(abs(coef(f)[["y1:log_sd_b"]] - cc[["logSigmaMu"]]), 1e-3)
  expect_lt(abs(coef(f)[["y1:log_sigma"]] - cc[["logSigmaNu"]]), 1e-3)
  d2 <- sim_panel(c("oprobit", "gaussian"), "gaussian", N = 250, T = 4, seed = 154)
  d2$mean.x1 <- ave(d2$x1, d2$id)
  d2$mean.x2 <- ave(d2$x2, d2$id)
  f2 <- fit_sim(d2, "oprobit", nq = 11, n_starts = c(margin = 2))
  d2$yo <- ordered(d2$y1)
  d2$idf <- factor(d2$id)
  cm <- ordinal::clmm(yo ~ x1 + x2 + mean.x1 + mean.x2 + (1 | idf), data = d2,
                      link = "probit", nAGQ = 25)
  expect_lt(abs(f2$loglik - as.numeric(logLik(cm))), 1e-3)
  expect_lt(maxabs(coef(f2)[paste0("y1:", c("x1", "x2", "mean.x1", "mean.x2"))],
                   cm$beta), 1e-3)
  kap <- coef(f2, scale = "natural")[paste0("y1:kappa", 1:3)]
  expect_lt(maxabs(kap, cm$alpha), 1e-3)
  expect_lt(abs(exp(coef(f2)[["y1:log_sd_b"]]) - unname(cm$ST$idf[1, 1])), 1e-3)
})

test_that("Gaussian margins and copula: slopes equal the within estimates", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  skip_if_not_installed("plm")
  # balanced
  d <- sim_panel(c("gaussian", "gaussian"), "gaussian", N = 120, T = 4, seed = 21)
  fi <- fit_sim(d, c("gaussian", "gaussian"), n_starts = c(margin = 1, dep = 1))
  fm <- fit_sim(d, c("gaussian", "gaussian"), method = "ml",
                n_starts = c(margin = 1, dep = 1, ml = 1))
  for (k in 1:2) {
    fe <- coef(panel_fe(stats::as.formula(paste0("y", k, " ~ x1 + x2")), d, "id", "time"))
    for (f in list(fi, fm)) {
      expect_lt(maxabs(coef(f)[paste0("y", k, ":", c("x1", "x2"))], fe), 1e-5)
      expect_lt(maxabs(f$ifm$par[paste0("y", k, ":", c("x1", "x2"))], fe), 1e-5)
    }
    if (requireNamespace("plm", quietly = TRUE)) {
      pl <- plm::plm(stats::as.formula(paste0("y", k, " ~ x1 + x2")), d,
                     index = c("id", "time"), model = "within")
      expect_lt(maxabs(coef(fm)[paste0("y", k, ":", c("x1", "x2"))], coef(pl)), 1e-5)
    }
  }
  # variance components and rho: the ML estimate maximises the closed form
  m <- fm$mcop
  psi <- fm$par_internal
  cf <- function(p) sum(.mcop_closed_gauss(p, m))
  g <- numDeriv::grad(cf, psi)
  H <- numDeriv::hessian(cf, psi)
  step <- solve(-H, g)
  expect_lt(max(abs(step / fm$scale)), 1e-5)
  expect_lt(abs(cf(psi) - fm$loglik), 1e-6)
  # balanced, same regressors: IFM = ML for every parameter (multivariate normal
  # with unrestricted within and between covariances)
  expect_lt(maxabs(coef(fi), coef(fm)), 1e-4)
  # unbalanced, with time dummies and their means
  du <- sim_panel(c("gaussian", "gaussian"), "gaussian", N = 150, T = 4, seed = 22,
                  unbalanced = TRUE)
  fu <- suppressMessages(panel_mcopula(cbind(y1, y2) ~ x1 + x2 + factor(time), du, "id",
                                       "time", margins = c("gaussian", "gaussian"),
                                       method = "ml", n_starts = c(margin = 1, dep = 1, ml = 1)))
  expect_true(any(grepl("mean.factor\\(time\\)", names(coef(fu)))))
  for (k in 1:2) {
    fe <- coef(panel_fe(stats::as.formula(paste0("y", k, " ~ x1 + x2 + factor(time)")), du,
                        "id", "time"))
    nm <- c("x1", "x2")
    expect_lt(maxabs(coef(fu)[paste0("y", k, ":", nm)], fe[nm]), 1e-5)
    expect_lt(maxabs(fu$ifm$par[paste0("y", k, ":", nm)], fe[nm]), 1e-5)
  }
  m <- fu$mcop
  psi <- fu$par_internal
  cf <- function(p) sum(.mcop_closed_gauss(p, m))
  step <- solve(-numDeriv::hessian(cf, psi), numDeriv::grad(cf, psi))
  expect_lt(max(abs(step / fu$scale)), 1e-5)
})

test_that("truth recovery, K = 3, continuous pivot, IFM (Gaussian vine and a mixed vine)", {
  skip_on_cran()
  d <- sim_panel(c("probit", "gaussian", "poisson"), "gaussian", pivot = 2, N = 200, T = 3,
                 seed = 223)
  t0 <- proc.time()[[3]]
  # Note: with the default nq = 5 for K = 3 the
  # check with 11 nodes moves the log-likelihood by 0.05-0.07 at N = 300,
  # about 2e-4 per entity. That is above the default threshold
  # max(1e-2, 1e-4 N) = 0.02 to 0.03 at N = 200 to 300, so the absolute
  # tolerance is raised to 0.2 in these tests (through its alias
  # tol_delta_loglik).
  ctl3 <- list(tol_delta_loglik = 0.2)
  f <- fit_sim(d, c("probit", "gaussian", "poisson"), copula = "gaussian",
               n_starts = c(margin = 1, dep = 1), control = ctl3)
  tt <- proc.time()[[3]] - t0
  expect_identical(unname(f$pivot), 2L)                 # pivot rule: the Gaussian margin
  expect_identical(unname(f$order), c(1L, 3L, 2L))
  expect_true(f$regular)
  z <- zscores(d, f)
  message(sprintf("K = 3 (probit, gaussian, poisson; Gaussian vine), N = 200, T = 3, IFM: %.1f s, max |z| = %.2f",
                  tt, max(abs(z))))
  expect_lt(max(abs(z)), 4)
  nat <- coef(f, scale = "natural")
  expect_true(all(c("re:r_32", "cop13:rho") %in% names(nat)))
  dep <- dependence(f)
  expect_true("tau_unconditional" %in% dep$measure)
  expect_equal(dep$estimate[dep$measure == "tau_unconditional"],
               (2 / pi) * asin(nat[["cop13:rho"]]))
  # mixed vine with a Gaussian pivot chosen by the pivot rule
  cop <- list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank")
  d2 <- sim_panel(c("gaussian", "gaussian", "tobit"), cop, pivot = 1, N = 200, T = 3,
                  seed = 224)
  t0 <- proc.time()[[3]]
  f2 <- fit_sim(d2, c("gaussian", "gaussian", "tobit"), copula = cop, pivot = 1,
                n_starts = c(margin = 1, dep = 1), control = ctl3)
  tt2 <- proc.time()[[3]] - t0
  z2 <- zscores(d2, f2)
  message(sprintf("K = 3 (gaussian, gaussian, tobit; Clayton-Gumbel-Frank vine), N = 200, T = 3, IFM: %.1f s, max |z| = %.2f",
                  tt2, max(abs(z2))))
  expect_true(f2$regular)
  expect_lt(max(abs(z2)), 4)
  dep2 <- dependence(f2, se = FALSE)
  tu <- dep2$estimate[dep2$measure == "tau_unconditional"]
  expect_true(tu > 0 && tu < 1)
})

test_that("K = 3 with a discrete pivot: IFM runs, delta_pivot is reported", {
  skip_on_cran()
  # A discrete-type pivot is slow: about 4 s per likelihood call
  # at N = 50, T = 3, nq = 4; the node check is left out here. (With nq = 3
  # the outer adaptation loop of the adaptive quadrature does not settle.)
  d <- sim_panel(c("probit", "oprobit", "poisson"), "gaussian", pivot = 2, N = 50, T = 3,
                 seed = 225)
  expect_message(
    f <- fit_sim(d, c("probit", "oprobit", "poisson"), copula = "gaussian", pivot = 2,
                 nq = 4, n_starts = c(margin = 1, dep = 1), quiet = FALSE,
                 control = list(quad_check = FALSE)),
    "Discrete-type pivot")
  expect_true(f$regular)
  expect_true(is.finite(f$quad$delta_pivot))
  expect_lt(abs(f$quad$delta_pivot), 1e-4)
  expect_true(is.finite(f$timing$call_seconds_projected))
  expect_equal(nrow(f$runs[f$runs$stage == "dependence", ]), 1L)
  # the warning: a rule without the crossing break points on a strong
  # mixed-rotation vine
  cop <- list(tree1a = "clayton", tree1b = "clayton", tree2 = "clayton")
  rot <- c(tree1a = 90, tree1b = 180, tree2 = 0)
  tr <- panel_mcopula_truth(c("probit", "probit", "probit"), cop, rot, pivot = 2,
                            natural = c("cop12:theta" = 8, "cop23:theta" = 8, "cop13.2:theta" = 8))
  d3 <- panel_mcopula_sim(15, 2, truth = tr, seed = 39)
  m <- .mcop_model_df(d3, "id", "time", c("y1", "y2", "y3"), c("x1", "x2"),
                      c("probit", "probit", "probit"), copula = cop, rotation = rot,
                      pivot = 2, nq = 3, pivot_rule = "nocross")
  par <- tr$link[m$layout$name]
  ad <- .mcop_adapt(par, m)
  ll <- .mcop_eval(par, m, ad, gradient = FALSE)$value
  # Note: on 15 entities the error of the rule without the
  # crossing points is 2e-5 in the log-likelihood, so the warning threshold
  # is lowered to 1e-7 here (the default 1e-4 is for a full data set).
  qc <- .mcop_quad_checks(par, m, ad, ll, modifyList(.mcop_control_default,
                                                     list(tol_delta_pivot = 1e-7,
                                                          quad_check = FALSE)))
  expect_gt(abs(qc$delta_pivot), 1e-7)
  expect_match(attr(qc, "warnings"), "Pivot-integral check")
})
