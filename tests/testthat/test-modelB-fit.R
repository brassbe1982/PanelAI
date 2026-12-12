# Model B estimator: interface, registry, methods, data rules, IFM, the
# regular-maximum rule, reproducibility, the run-time gradient check and the
# timing rule.
# Helpers: helper-mcop-fit.R.

test_that("panel_mcopula: registry, panel_lm route, methods (CRAN-light)", {
  x <- fit_gp()
  fit <- x$fit
  d <- x$d
  expect_s3_class(fit, c("panelai_fit", "panelai_mcopula"))
  expect_identical(class(fit), c("panelai_fit", "panelai_mcopula"))
  pm <- panel_models()
  expect_true("mcopula" %in% pm$model)
  expect_true(pm$multivariate[pm$model == "mcopula"])
  expect_identical(pm$family[pm$model == "mcopula"], "B")
  expect_identical(names(coef(fit))[c(1, 6, 7, 14, 15)],
                   c("y1:(Intercept)", "y1:log_sigma", "y1:log_sd_b", "re:z_12",
                     "cop12:z_rho"))
  expect_length(coef(fit), 15L)                 # 6 + 7 + 2
  nat <- coef(fit, scale = "natural")
  expect_equal(nat[["y1:sigma"]], exp(coef(fit)[["y1:log_sigma"]]))
  expect_equal(nat[["cop12:rho"]], tanh(coef(fit)[["cop12:z_rho"]]))
  expect_equal(nat[["y1:x1"]], coef(fit)[["y1:x1"]])
  expect_true(fit$regular)
  V <- vcov(fit)
  expect_equal(dim(V), c(15L, 15L))
  expect_true(isSymmetric(unname(V)))
  expect_identical(V, vcov(fit, type = "sandwich"))
  expect_error(vcov(fit, type = "hessian"), "not available")
  expect_error(vcov(fit, type = "nope"), "not available")
  Vn <- vcov(fit, scale = "natural")
  expect_equal(sqrt(Vn["y1:sigma", "y1:sigma"]),
               nat[["y1:sigma"]] * sqrt(V["y1:log_sigma", "y1:log_sigma"]))
  ll <- logLik(fit)
  expect_equal(as.numeric(ll), fit$loglik)
  expect_equal(attr(ll, "df"), 15L)
  expect_equal(AIC(fit), -2 * fit$loglik + 30)
  expect_equal(BIC(fit), -2 * fit$loglik + 15 * log(fit$N))
  expect_identical(nobs(fit), nrow(d))
  expect_equal(dim(fitted(fit)), c(nrow(d), 2L))
  expect_equal(residuals(fit), as.matrix(d[, c("y1", "y2")]) - fitted(fit),
               ignore_attr = TRUE)
  pr <- predict(fit, newdata = d[d$id <= 5, ])
  expect_equal(pr, fitted(fit)[d$id <= 5, ], ignore_attr = TRUE)
  expect_equal(predict(fit, type = "link")[, 1], fitted(fit)[, 1])   # Gaussian: mean = index
  out <- capture.output(print(fit))
  expect_true(any(grepl("regular maximum: yes", out)))
  s <- summary(fit)
  expect_s3_class(s, "summary.panelai_mcopula")
  expect_equal(unname(s$coefficients[, 2]), unname(sqrt(diag(V))))
  so <- capture.output(print(s))
  expect_true(any(grepl("Godambe", so)))
  expect_true(any(grepl("Natural scale", so)))
  expect_true(any(grepl("latent copula", so)))
  expect_error(panel_cd(fit), "single residual vector")
  # stored elements of the fit object
  for (el in c("par", "par_natural", "vcov", "loglik", "ll_i", "scores", "hessian", "runs",
               "regular", "flags", "quad", "ifm", "timing", "call", "layout"))
    expect_false(is.null(fit[[el]]), label = el)
  expect_equal(dim(fit$scores), c(fit$N, 15L))
  expect_equal(sum(fit$ll_i), fit$loglik)
  # timing is stored
  expect_true(all(c("call_seconds", "adapt_seconds", "total_seconds") %in% names(fit$timing)))
  expect_true(is.finite(fit$quad$delta_loglik))
  expect_lt(abs(fit$quad$delta_loglik), fit$quad$tol_delta)
  expect_true(is.finite(fit$quad$delta_entity_max))
  expect_lte(abs(fit$quad$delta_entity_max), sum(abs(fit$ll_i)))
})

test_that("relative node check, tolerances and the alias", {
  ctl <- .mcop_control(list())
  # the default tol_per_entity is 1e-4
  expect_identical(c(ctl$tol_abs, ctl$tol_per_entity), c(1e-2, 1e-4))
  expect_identical(ctl$tol_delta_loglik, ctl$tol_abs)
  expect_identical(.mcop_control(list(tol_delta_loglik = 0.3))$tol_abs, 0.3)
  expect_identical(.mcop_control(list(tol_abs = 0.3))$tol_delta_loglik, 0.3)
  expect_error(.mcop_control(list(tol_abs = 0.1, tol_delta_loglik = 0.3)), "alias")
  expect_error(.mcop_control(list(tol_per_entity = -1)), "non-negative")
  # threshold max(tol_abs, tol_per_entity * N)
  # tol_abs binds up to N = 100 at the defaults
  expect_identical(.mcop_quad_tol(ctl, 50), 1e-2)
  expect_identical(.mcop_quad_tol(ctl, 100), 1e-2)
  expect_equal(.mcop_quad_tol(ctl, 200), 0.02)
  expect_equal(.mcop_quad_tol(ctl, 500), 0.05)
  expect_equal(.mcop_quad_tol(.mcop_control(list(tol_per_entity = 3e-4)), 500), 0.15)
  expect_equal(.mcop_quad_tol(.mcop_control(list(tol_per_entity = 0)), 5000), 1e-2)
  # one rule for Models B, C and D: Model D has no entry of its own (it takes
  # Model B's control), and Model C's own defaults are the same two values
  expect_false(any(c("tol_abs", "tol_per_entity") %in% names(.cfcop_control_default)))
  expect_identical(.dyncop_control(list())[c("tol_abs", "tol_per_entity")],
                   ctl[c("tol_abs", "tol_per_entity")])
  expect_identical(.dyncop_control_default$tol_per_entity, .mcop_control_default$tol_per_entity)
  # the check flags against the threshold and reports the largest entity change
  fit <- fit_gp()$fit
  qc <- function(ctl) .mcop_quad_checks(fit$par_internal, fit$mcop, fit$adapt, fit$loglik,
                                        .mcop_control(ctl), fit$ll_i)
  q0 <- qc(list())
  expect_equal(q0$delta_loglik, fit$quad$delta_loglik)
  expect_equal(q0$delta_entity_max, fit$quad$delta_entity_max)
  expect_length(attr(q0, "warnings"), 0L)
  q1 <- qc(list(tol_abs = 0, tol_per_entity = 0))
  expect_match(attr(q1, "warnings"), "largest change for one entity")
  q2 <- qc(list(tol_abs = 0, tol_per_entity = 1))
  expect_identical(q2$tol_delta, fit$N * 1)
  expect_length(attr(q2, "warnings"), 0L)
})

test_that("the registry route panel_lm(model = \"mcopula\") gives the same fit", {
  skip_on_cran()
  x <- fit_gp()
  f2 <- suppressMessages(panel_lm(cbind(y1, y2) ~ x1 + x2, x$d, "id", "time",
                                  model = "mcopula", margins = c("gaussian", "probit"),
                                  n_starts = c(margin = 1, dep = 1)))
  expect_equal(coef(f2), coef(x$fit), tolerance = 1e-10)
})

test_that("list of formulas: equation-specific regressors and Mundlak means", {
  skip_on_cran()
  x <- fit_gp()
  d <- x$d
  fit <- suppressMessages(panel_mcopula(list(y1 ~ x1 + x2, y2 ~ x1), d, "id", "time",
                                        margins = c("gaussian", "probit"),
                                        n_starts = c(margin = 1, dep = 1),
                                        control = list(quad_check = FALSE)))
  expect_true(all(c("y2:x1", "y2:mean.x1") %in% names(coef(fit))))
  expect_false(any(c("y2:x2", "y2:mean.x2") %in% names(coef(fit))))
  fa <- suppressMessages(panel_mcopula(list(y1 ~ x1 + x2, y2 ~ x1), d, "id", "time",
                                       margins = c("gaussian", "probit"), cre_means = "all",
                                       n_starts = c(margin = 1, dep = 1),
                                       control = list(quad_check = FALSE)))
  expect_true("y2:mean.x2" %in% names(coef(fa)))
  expect_false("y2:x2" %in% names(coef(fa)))
  # equation 1 is the same model in both fits: identical step-1 estimates
  j <- grep("^y1:", names(coef(fit)))
  expect_equal(fit$ifm$par[j], fa$ifm$par[j], tolerance = 1e-6)
})

test_that("results do not depend on the input row order (estimator)", {
  skip_on_cran()
  x <- fit_gp()
  d <- x$d
  set.seed(3)
  ds <- d[sample(nrow(d)), ]
  f2 <- fit_sim(ds, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1),
                control = list(quad_check = FALSE))
  expect_equal(coef(f2), coef(x$fit), tolerance = 1e-8)
})

test_that("panel_mcopula() stops when every Ti = 1 (at least two periods needed)", {
  d <- panel_mcopula_sim(N = 80, T = 1, margins = c("gaussian", "probit"), seed = 19)
  expect_error(fit_sim(d, c("gaussian", "probit")),
               "at least two periods for some entities", fixed = TRUE)
  expect_error(fit_sim(d, c("gaussian", "probit")), "re = \"none\"", fixed = TRUE)
  # re = "none" is allowed (no random effects, no Mundlak means)
  f <- fit_sim(d, c("gaussian", "probit"), re = "none", n_starts = c(margin = 1, dep = 1))
  expect_false(any(grepl("sd_b|re:|mean\\.", names(coef(f)))))
  expect_true(f$regular)
})

test_that("input validation", {
  d <- fit_gp()$d
  expect_error(panel_mcopula(cbind(y1, y2) ~ x1, d, "id", "time", margins = "gaussian"),
               "has length 1")
  expect_error(fit_sim(d, c("gaussian", "logit")), "Unknown margin")
  expect_error(fit_sim(d, c("gaussian", "probit"), control = list(bogus = 1)),
               "Unknown `control`")
  expect_error(fit_sim(d, c("gaussian", "probit"), adaptive = FALSE), "allow_nonadaptive")
  expect_error(fit_sim(d, c("gaussian", "probit"), vcov = "hessian"), "method = \"ml\"")
  expect_error(fit_sim(d, c("gaussian", "probit"), fixed = c(nope = 1),
                       n_starts = c(margin = 1, dep = 1)), "Unknown names in `fixed`")
  expect_error(fit_sim(d, c("probit", "probit")), "must be 0/1")
  expect_error(fit_sim(d, c("poisson", "probit")), "non-negative integers")
  expect_error(fit_sim(d, c("gaussian", "oprobit")), "at least 3 observed categories")
  expect_error(fit_sim(d, c("tobit", "probit")), "must be non-negative")
  expect_error(fit_sim(d, c("gaussian", "probit"), n_starts = c(foo = 2)), "n_starts")
  expect_error(panel_mcopula(list(y1 ~ x1, log(y2) ~ x1), d, "id", "time",
                             margins = c("gaussian", "gaussian")), "single variable")
  expect_error(panel_lm(cbind(y1, y2) ~ x1, d, "id", "time", model = "mcopula",
                        margins = c("gaussian", "probit"), bogus = 1), "Unknown option")
})

test_that("fixed parameters and K = 1", {
  skip_on_cran()
  d <- fit_gp()$d
  f <- fit_sim(d, c("gaussian", "probit"), fixed = c(`cop12:z_rho` = 0.3, `y1:x2` = -0.5),
               n_starts = c(margin = 1, dep = 1), control = list(quad_check = FALSE))
  expect_equal(coef(f)[["cop12:z_rho"]], 0.3)
  expect_equal(coef(f)[["y1:x2"]], -0.5)
  expect_true(is.na(summary(f)$coefficients["cop12:z_rho", 2]))
  expect_equal(unname(vcov(f)["y1:x2", ]), rep(0, 15))
  expect_equal(attr(logLik(f), "df"), 13L)
  # K = 1: the univariate CRE model (step 1 alone), with both variances
  d1 <- d
  d1$y1 <- d1$y2
  u <- fit_sim(d1, "probit", n_starts = c(margin = 1))
  expect_identical(u$K, 1L)
  expect_true(u$regular)
  expect_equal(dim(vcov(u, type = "hessian")), c(6L, 6L))
  j <- grep("^y2:", names(coef(fit_gp()$fit)))
  expect_equal(unname(coef(u)), unname(fit_gp()$fit$ifm$par[j]), tolerance = 1e-5)
})

test_that("the regular-maximum rule on synthetic (S, H, par)", {
  sk <- .mcop_model_df(sim_panel(c("gaussian", "probit"), N = 10, T = 2), "id", "time",
                       c("y1", "y2"), c("x1", "x2"),
                       c("gaussian", "probit"), copula = "gumbel")
  lay <- sk$layout
  p <- nrow(lay)
  par <- stats::setNames(rep(0.1, p), lay$name)
  par[lay$type == "log_sigma"] <- 0
  par[lay$type == "log_sd_b"] <- log(0.8)
  par[["cop12:log_theta_m1"]] <- log(0.5)
  H <- -diag(p) * 50
  S <- rep(1e-8, p)
  r <- .mcop_regular(par, S, H, sk, N = 10)
  expect_true(r$regular)
  # R1
  expect_false(.mcop_regular(par, S, H, sk, N = 10, R1 = FALSE)$regular)
  # R2a: score too large
  r <- .mcop_regular(par, replace(S, 1, 1), H, sk, N = 10)
  expect_false(r$R2a)
  expect_false(r$regular)
  # R3a: not negative definite
  r <- .mcop_regular(par, S, replace(H, cbind(2, 2), 1), sk, N = 10)
  expect_false(r$R3a)
  # R3b: two collinear coordinates
  H2 <- H
  H2[1, 2] <- H2[2, 1] <- -50 * (1 - 1e-10)   # scaled min eigenvalue 1e-10 < R3b (default 1e-8)
  r <- .mcop_regular(par, S, H2, sk, N = 10)
  expect_true(r$R3a)
  expect_false(r$R3b)
  # one flat coordinate: passes R3b (scale invariant) and fails R3c
  js <- which(lay$type == "log_sd_b")[1L]
  H3 <- H
  H3[js, js] <- -1e-3
  r <- .mcop_regular(par, S, H3, sk, N = 10)
  expect_true(r$R3b)
  expect_false(r$R3c)
  expect_false(r$regular)
  expect_match(r$boundary, "R3c")
  # the same flat coordinate on a regression coefficient is not checked by R3c
  H4 <- H
  H4[2, 2] <- -1e-3
  expect_true(.mcop_regular(par, S, H4, sk, N = 10)$R3c)
  # R4c: Gumbel at the independence boundary; exempt when fixed
  pb <- replace(par, "cop12:log_theta_m1", log(0.005))
  r <- .mcop_regular(pb, S, H, sk, N = 10)
  expect_false(r$R4c)
  expect_match(r$boundary, "Gumbel")
  fr <- lay$name != "cop12:log_theta_m1"
  expect_true(.mcop_regular(pb, S[fr], H[fr, fr], sk, free = fr, N = 10)$R4)
  # R4b: |tau| > 0.9 ; R4e: sd_b / sigma too small
  expect_false(.mcop_regular(replace(par, "cop12:log_theta_m1", log(15)), S, H, sk,
                             N = 10)$R4b)
  expect_false(.mcop_regular(replace(par, js, log(0.001)), S, H, sk, N = 10)$R4e)
  # multistart bookkeeping
  mk <- function(ll, reg, pr, b = "") list(loglik = ll, par = pr, free = rep(TRUE, 2),
                                           reg = list(regular = reg, boundary = b))
  s1 <- .mcop_select(list(mk(-10, TRUE, c(0, 0)), mk(-10 + 5e-5, TRUE, c(1, 0)),
                          mk(-12, TRUE, c(2, 2))), "test", c("a", "b"))
  expect_true(s1$flags$multiple_maxima)
  expect_match(s1$warnings, "several regular maxima")
  expect_identical(s1$flags$n_best_repeat, 2L)
  s2 <- .mcop_select(list(mk(-10, TRUE, c(0, 0)), mk(-9, FALSE, c(1, 0), "R3c")),
                     "test", c("a", "b"))
  expect_identical(s2$best, 1L)
  expect_true(s2$flags$top_irregular)
  expect_match(s2$warnings, "is irregular \\(R3c\\)")
  s3 <- .mcop_select(list(mk(-10, FALSE, c(0, 0)), mk(-9, FALSE, c(1, 0))), "test",
                     c("a", "b"))
  expect_identical(s3$best, 2L)
  expect_true(s3$flags$no_regular)
  expect_match(s3$warnings, "no regular maximum found")
})

test_that("control$regular: thresholds of the rule and of the polish", {
  # defaults: the calibrated values, by stage; validation of names and values
  ctl <- .mcop_control(list())
  expect_identical(ctl$regular, list())
  reg <- ctl$regular_used$joint
  expect_identical(reg, .mcop_regular_default)
  expect_identical(unlist(reg[c("R2a", "R2b", "R3b", "R3c", "R3c_scaled", "R4a", "R4b",
                                "R4c_clayton", "R4c_gumbel", "R4f_sigma", "R4f_gap")]),
                   c(R2a = 3.162278e-7, R2b = 1e-10, R3b = 1e-8, R3c = 1, R3c_scaled = 30,
                     R4a = 0.995, R4b = 0.90, R4c_clayton = 0.01, R4c_gumbel = 1.01,
                     R4f_sigma = 1e-4, R4f_gap = 1e-6))
  regm <- ctl$regular_used$margin
  expect_identical(unlist(regm[c("R2a", "R2b", "R3b", "R3c")]),
                   c(R2a = 1e-6, R2b = 1e-10, R3b = 1e-8, R3c = 10))
  expect_identical(regm[setdiff(names(regm), c("R2a", "R2b", "R3b", "R3c", "R3c_smallN"))],
                   reg[setdiff(names(reg), c("R2a", "R2b", "R3b", "R3c", "R3c_smallN"))])
  # the small-panel scaling of R3c is on in the joint stage only
  expect_true(reg$R3c_smallN)
  expect_false(regm$R3c_smallN)
  expect_identical(reg$R3c_Nref, 200)
  expect_identical(.mcop_regular_control(NULL, 1L), regm)
  expect_identical(reg$R3c_form, "absolute")
  expect_identical(reg$R3c_scaled, 3 * sqrt(100))   # equals the absolute bound 3 at N = 100
  # a user entry overrides both stages; the others keep their stage defaults
  pc <- .mcop_control(list(regular = list(R3c = 2)))
  expect_identical(pc$regular, list(R3c = 2))
  expect_identical(pc$regular_used$joint$R3c, 2)
  expect_identical(pc$regular_used$margin$R3c, 2)
  expect_identical(pc$regular_used$margin$R2a, 1e-6)
  part <- pc$regular_used$joint
  expect_identical(part[names(part) != "R3c"], reg[names(reg) != "R3c"])
  expect_error(.mcop_control(list(regular = list(R3x = 1))),
               "Unknown `control\\$regular` entries: R3x")
  expect_error(.mcop_control(list(regular = 3)), "named list")
  expect_error(.mcop_control(list(regular = list(R2a = -1))), "R2a")
  expect_error(.mcop_control(list(regular = list(R4a = 2))), "R4a")
  expect_error(.mcop_control(list(regular = list(R4e = c(1, 0.5)))), "increasing")
  expect_error(.mcop_control(list(regular = list(R4d = 3))), "R4d")
  expect_error(.mcop_control(list(regular = list(R3c_form = "relative"))), "R3c_form")
  thr <- function(...) .mcop_regular_control(list(...))
  # the rule uses the thresholds given
  sk <- .mcop_model_df(sim_panel(c("gaussian", "probit"), N = 10, T = 2), "id", "time",
                       c("y1", "y2"), c("x1", "x2"),
                       c("gaussian", "probit"), copula = "gumbel")
  lay <- sk$layout
  p <- nrow(lay)
  par <- stats::setNames(rep(0.1, p), lay$name)
  par[lay$type == "log_sigma"] <- 0
  par[lay$type == "log_sd_b"] <- log(0.8)
  par[["cop12:log_theta_m1"]] <- log(0.5)
  H <- -diag(p) * 50
  S <- rep(1e-8, p)
  expect_true(.mcop_regular(par, S, H, sk, N = 10, thr = thr())$regular)
  expect_false(.mcop_regular(par, S, H, sk, N = 10, thr = thr(R2a = 1e-10))$R2a)
  expect_false(.mcop_regular(par, S, H, sk, N = 10, thr = thr(R2b = 1e-20))$R2b)
  expect_false(.mcop_regular(par, S, H, sk, N = 10, thr = thr(R3b = 1.1))$R3b)
  # R3c: one coordinate with link-scale SE 2
  js <- which(lay$type == "log_sd_b")[1L]
  H3 <- H
  H3[js, js] <- -1 / 4
  r <- function(N, R3c = 3, ...) .mcop_regular(par, S, H3, sk, N = N, thr = thr(R3c = R3c, ...))
  expect_equal(r(10)$max_se_link, 2)
  expect_true(r(10)$R3c)
  # N >= 200: the bound is R3c itself (the small-panel scaling changes nothing there)
  expect_false(.mcop_regular(par, S, H3, sk, N = 200, thr = thr())$R3c)   # joint default 1
  expect_false(r(200, R3c = 1.5)$R3c)
  expect_match(r(200, R3c = 1.5)$boundary, "R3c: link-scale SE > 1.5", fixed = TRUE)
  expect_false(r(10, R3c = 1.5, R3c_smallN = FALSE)$R3c)
  # the scaled form bounds SE * sqrt(N): stricter as N grows
  expect_true(r(100, R3c_form = "scaled")$R3c)                  # 20 <= 30
  expect_false(r(400, R3c_form = "scaled")$R3c)                 # 40 > 30
  expect_true(r(400)$R3c)                                       # absolute: 2 <= 3
  expect_match(r(400, R3c_form = "scaled")$boundary, "SE x sqrt(N) > 30", fixed = TRUE)
  expect_true(r(400, R3c_form = "scaled", R3c_scaled = 45)$R3c)
  # at N = 100 the default scaled bound is the absolute bound 3
  for (se in c(2.9, 3.1)) {
    H5 <- replace(H, cbind(js, js), -1 / se^2)
    expect_identical(.mcop_regular(par, S, H5, sk, N = 100,
                                   thr = thr(R3c = 3, R3c_smallN = FALSE))$R3c,
                     .mcop_regular(par, S, H5, sk, N = 100, thr = thr(R3c_form = "scaled"))$R3c)
  }
  # R4
  pb <- replace(par, "cop12:log_theta_m1", log(0.005))          # Gumbel theta 1.005
  expect_false(.mcop_regular(pb, S, H, sk, N = 10, thr = thr())$R4c)
  expect_true(.mcop_regular(pb, S, H, sk, N = 10, thr = thr(R4c_gumbel = 1.001))$R4c)
  expect_match(.mcop_regular(pb, S, H, sk, N = 10, thr = thr(R4c_gumbel = 1.2))$boundary,
               "Gumbel theta < 1.2", fixed = TRUE)
  pt <- replace(par, "cop12:log_theta_m1", log(15))             # tau 0.9375
  expect_false(.mcop_regular(pt, S, H, sk, N = 10, thr = thr())$R4b)
  expect_true(.mcop_regular(pt, S, H, sk, N = 10, thr = thr(R4b = 0.95))$R4b)
  ps <- replace(par, js, log(0.001))
  expect_false(.mcop_regular(ps, S, H, sk, N = 10, thr = thr())$R4e)
  expect_true(.mcop_regular(ps, S, H, sk, N = 10, thr = thr(R4e = c(1e-4, 1e3)))$R4e)
  # the run and its polish use control$regular: unattainable R2 thresholds make
  # the polish run to polish_max and the run irregular
  fit <- fit_gp()$fit
  expect_identical(fit$control$regular, list())
  expect_identical(fit$control$regular_used$joint, .mcop_regular_default)
  r0 <- .mcop_refit_run(fit, fit$mcop)
  f1 <- fit
  f1$control$regular <- thr(R2a = 1e-30, R2b = 1e-30)
  r1 <- .mcop_refit_run(f1, fit$mcop)
  expect_true(r0$reg$regular)
  expect_gt(r1$iterations, r0$iterations)
  expect_false(r1$reg$R2a)
  expect_false(r1$reg$regular)
})

test_that("no spurious warning when a stage has no free parameters (independence, diagonal RE)", {
  mk0 <- function(ll) list(loglik = ll, par = c(a = 0.1, b = 0.2), free = c(FALSE, FALSE),
                           reg = list(regular = TRUE, boundary = ""))
  expect_no_warning(s <- .mcop_select(list(mk0(-10), mk0(-10)), "IFM step 2", character(0)))
  expect_identical(s$best, 1L)
  expect_false(s$flags$multiple_maxima)
  expect_identical(s$flags$n_best_repeat, 2L)
  skip_on_cran()
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 80, T = 3, seed = 3)
  expect_no_warning(f <- fit_sim(d, c("gaussian", "probit"), copula = "independence",
                                 re = "diagonal", n_starts = c(margin = 1, dep = 2)))
  expect_true(f$regular)
  expect_identical(sum(f$runs$stage == "dependence"), 2L)
})

test_that("a boundary fit (Gumbel copula, data without positive dependence) is flagged", {
  skip_on_cran()
  # Note: with independent data the Gumbel estimate is at the
  # boundary only in about half of the samples; data with a negative Gaussian
  # copula (rho = -0.4) push it to the boundary always.
  d <- sim_panel(c("gaussian", "gaussian"), "gaussian", N = 150, T = 3, seed = 27,
                 natural = c("cop12:rho" = -0.4))
  expect_warning(f <- fit_sim(d, c("gaussian", "gaussian"), copula = "gumbel",
                              n_starts = c(margin = 1, dep = 2),
                              control = list(quad_check = FALSE)),
                 "regular")
  rr <- f$runs[f$runs$stage == "dependence", ]
  expect_equal(nrow(rr), 2L)
  expect_true(any(grepl("Gumbel theta < 1.01|R3c", rr$boundary)))
  expect_false(f$regular)
  expect_true(all(is.na(vcov(f))))
  # force_vcov returns the variance of the irregular point
  f2 <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = "gumbel",
                                 n_starts = c(margin = 1, dep = 1),
                                 control = list(quad_check = FALSE, force_vcov = TRUE)))
  expect_false(all(is.na(vcov(f2))))
})

test_that("same seed, identical estimates and runs; the session RNG is untouched", {
  skip_on_cran()
  d <- fit_gp()$d
  set.seed(99)
  before <- .Random.seed
  args <- list(n_starts = c(margin = 1, dep = 5), seed = 7L,
               control = list(quad_check = FALSE))
  f1 <- do.call(fit_sim, c(list(d, c("gaussian", "probit")), args))
  expect_identical(.Random.seed, before)
  f2 <- do.call(fit_sim, c(list(d, c("gaussian", "probit")), args))
  expect_identical(f1$par, f2$par)
  cols <- setdiff(names(f1$runs), "seconds")
  expect_identical(f1$runs[, cols], f2$runs[, cols])
  expect_identical(f1$runs_par, f2$runs_par)
  expect_identical(nrow(f1$runs[f1$runs$stage == "dependence", ]), 5L)
  # a different seed changes the noisy start d5 only
  f3 <- do.call(fit_sim, c(list(d, c("gaussian", "probit")),
                           modifyList(args, list(seed = 8L))))
  expect_false(identical(f1$runs_par[f1$runs$run == "d5", ],
                         f3$runs_par[f3$runs$run == "d5", ]))
  expect_equal(coef(f3), coef(f1), tolerance = 1e-5)
})

test_that("control$check_gradient passes at run time, and stops on a wrong gradient", {
  skip_on_cran()
  d <- fit_gp()$d
  expect_no_error(fit_sim(d, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1),
                          control = list(check_gradient = TRUE, quad_check = FALSE)))
  m <- fit_gp()$fit$mcop
  par <- fit_gp()$fit$par_internal
  expect_lt(.mcop_check_gradient(par, m, rep(TRUE, length(par))), 1e-6)
  orig <- .mcop_eval
  local_mocked_bindings(.mcop_eval = function(...) {
    r <- orig(...)
    if (!is.null(r$grad)) r$grad <- r$grad * 1.001 + 0.01
    r
  })
  expect_error(.mcop_check_gradient(par, m, rep(TRUE, length(par))), "Gradient check failed")
})

test_that("the factor-2 rule for a discrete-type pivot", {
  ok <- .mcop_factor2(1, 0.5, n = 300, nq = 5, method = "ml", ndep = 3, nml = 2)
  expect_equal(ok$projected, 10)
  expect_false(ok$stop)
  expect_match(ok$message, "projected run time")
  slow <- .mcop_factor2(20, 1, n = 300, nq = 5, method = "ml", ndep = 3, nml = 2)
  expect_equal(slow$projected, 200)
  expect_true(slow$stop)
  expect_match(slow$stop_message, "Full ML is disabled")
  expect_false(.mcop_factor2(20, 1, 300, 5, "ifm", 3, 2)$stop)
  expect_false(.mcop_factor2(20, 1, 300, 5, "ml", 3, 2, allow = TRUE)$stop)
  # cost scales with n nq^2 (shared pivot integral)
  expect_equal(.mcop_factor2(1, 0, n = 3000, nq = 3, "ml", 1, 1)$projected, 25 / 9)
})

test_that("quad_check() refits with more nodes; estimates move by a fraction of an SE", {
  skip_on_cran()
  fit <- fit_gp()$fit
  q <- quad_check(fit, nq = 11)
  expect_identical(q$parameter, names(coef(fit)))
  expect_identical(attr(q, "nq"), 11)
  expect_lt(attr(q, "max_change"), 0.2)
  ml <- fit_sim(fit_gp()$d, c("gaussian", "probit"), method = "ml",
                n_starts = c(margin = 1, dep = 1, ml = 1), control = list(quad_check = FALSE))
  expect_lt(attr(quad_check(ml, nq = 9), "max_change"), 0.2)
})
