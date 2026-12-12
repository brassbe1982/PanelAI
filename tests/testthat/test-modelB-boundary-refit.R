# Model B: the R3c bound of the regular-maximum rule, the second trigger of the
# step-1 boundary refit, derivative steps of partial effects, count support
# guards of the compiled code, step-1 failures and the pivot-integral check rule.
# Helpers: helper-mcop-fit.R, helper-mcop.R.

# ---- the R3c bound ----------------------------------------------------------------

rule_model <- function(margins, copula) {
  .mcop_model_df(sim_panel(margins, copula, N = 10, T = 2), "id", "time",
                 paste0("y", seq_along(margins)), c("x1", "x2"), margins, copula = copula)
}

rule_par <- function(sk) {
  lay <- sk$layout
  par <- stats::setNames(rep(0.1, nrow(lay)), lay$name)
  par[lay$type == "log_sigma"] <- 0
  par[lay$type == "log_sd_b"] <- log(0.8)
  par
}

test_that("R3c bound: the joint-stage R3c bound scales like 1/sqrt(N) below N = 200", {
  thr <- .mcop_regular_control(NULL, 2L)
  expect_equal(vapply(c(50, 100, 150, 200, 500), function(N) .mcop_R3c_bound(thr, N), 0),
               c(2, sqrt(2), sqrt(200 / 150), 1, 1))
  # the margin stage keeps its bound 10; R3c_smallN = FALSE switches the scaling off
  expect_identical(.mcop_R3c_bound(.mcop_regular_control(NULL, 1L), 50), 10)
  expect_identical(.mcop_R3c_bound(.mcop_regular_control(list(R3c_smallN = FALSE)), 50), 1)
  # a user R3c is scaled the same way and unchanged from R3c_Nref on
  thr3 <- .mcop_regular_control(list(R3c = 3, R3c_Nref = 400))
  expect_equal(.mcop_R3c_bound(thr3, 100), 6)
  expect_identical(.mcop_R3c_bound(thr3, 400), 3)
  expect_error(.mcop_control(list(regular = list(R3c_smallN = NA))), "R3c_smallN")
  expect_error(.mcop_control(list(regular = list(R3c_Nref = 0))), "R3c_Nref")
  # on synthetic (S, H): a coordinate with link SE 1.3 passes at N = 100, fails at 200
  sk <- rule_model(c("gaussian", "probit"), "gaussian")
  par <- rule_par(sk)
  p <- length(par)
  H <- -diag(p) * 50
  S <- rep(1e-8, p)
  js <- which(sk$layout$type == "re_z")
  H[js, js] <- -1 / 1.3^2
  r100 <- .mcop_regular(par, S, H, sk, N = 100, thr = thr)
  expect_true(r100$R3c)
  expect_equal(r100$R3c_bound, sqrt(2))
  expect_equal(r100$max_se_link, 1.3)
  r200 <- .mcop_regular(par, S, H, sk, N = 200, thr = thr)
  expect_false(r200$R3c)
  expect_match(r200$boundary, "R3c: link-scale SE > 1", fixed = TRUE)
})

test_that("R3c bound: the t-copula degrees of freedom are exempt from R3c", {
  sk <- rule_model(c("gaussian", "gaussian"), "t")
  lay <- sk$layout
  par <- rule_par(sk)
  par[["cop:log_nu_m2"]] <- log(20)
  p <- length(par)
  jn <- which(lay$type == "log_nu_m2")
  H <- -diag(p) * 50
  H[jn, jn] <- -1 / 4.2^2      # link SE 4.2 (nu_hat = 55, N = 150)
  r <- .mcop_regular(par, rep(1e-8, p), H, sk, N = 150, thr = .mcop_regular_control(NULL, 2L))
  expect_true(r$R3c)
  expect_true(r$regular)
  expect_false("cop:log_nu_m2" %in% names(r$se_r3c))
  expect_lt(r$max_se_link, 1)
  # R4d still guards nu
  par[["cop:log_nu_m2"]] <- log(200)
  expect_false(.mcop_regular(par, rep(1e-8, p), H, sk, N = 150)$R4d)
})

test_that("R3c bound: a t-copula fit with a flat nu direction is regular", {
  skip_on_cran()
  # N = 150, nu = 5, replication 1: nu_hat = 55 with link SE 4.2 of
  # log(nu - 2); without the exemption the fit has no standard errors
  tr <- panel_mcopula_truth(c("gaussian", "gaussian"), "t", natural = c("cop:nu" = 5))
  d <- panel_mcopula_sim(N = 150, T = 3, margins = c("gaussian", "gaussian"), copula = "t",
                         truth = tr, seed = 15051)
  f <- suppressWarnings(fit_sim(d, c("gaussian", "gaussian"), copula = "t",
                                n_starts = c(margin = 1, dep = 1),
                                control = list(quad_check = FALSE)))
  expect_identical(f$nu$mode, "estimated")
  expect_gt(sqrt(f$ifm$V_naive["cop:log_nu_m2", "cop:log_nu_m2"]), 2)
  expect_true(f$regular)
  rd <- f$runs[f$runs$stage == "dependence", ]
  expect_lt(rd$max_se_link, rd$R3c_bound)
  se <- summary(f)$coefficients[, "Std. Error"]
  expect_true(is.na(se[["cop:log_nu_m2"]]))      # no Wald inference on nu
  expect_true(all(is.finite(se[setdiff(names(se)[f$free], "cop:log_nu_m2")])))
})

test_that("R3c bound: a Frank theta is checked on the atanh(tau) scale", {
  # tau'(theta) against a numerical derivative of tau, including the series near 0
  tf <- function(t) .mcop_tau(list(family = "frank", rotation = 0, par = t))
  for (th in c(-20, -3, -0.5, -0.005, 0.009, 0.011, 0.3, 4, 15, 40)) {
    h <- 1e-5 * max(1, abs(th))
    expect_equal(.mcop_frank_dtau(th), (tf(th + h) - tf(th - h)) / (2 * h), tolerance = 1e-6,
                 label = paste("dtau at", th))
  }
  expect_identical(.mcop_frank_dtau(0), 1 / 9)
  sk <- rule_model(c("probit", "poisson"), "frank")
  lay <- sk$layout
  par <- rule_par(sk)
  jt <- which(lay$type == "theta")
  expect_length(jt, 1L)
  p <- length(par)
  H <- -diag(p) * 50
  H[jt, jt] <- -1 / 1.7^2       # link SE 1.7 of theta = 4 (N = 100)
  for (th in c(4, 0, -2)) {
    par[jt] <- th
    tau <- tf(th)
    r <- .mcop_regular(par, rep(1e-8, p), H, sk, N = 500)
    expect_equal(unname(r$se_r3c[lay$name[jt]]), 1.7 * abs(.mcop_frank_dtau(th)) / (1 - tau^2),
                 tolerance = 1e-12)
    expect_true(r$R3c)
  }
  # the identity-link SE alone would have failed the bound 1
  expect_gt(1.7, .mcop_R3c_bound(.mcop_regular_control(NULL, 2L), 500))
  # a Clayton theta (log link) is not transformed
  sc <- rule_model(c("probit", "poisson"), "clayton")
  pc <- rule_par(sc)
  jc <- which(sc$layout$block == "cop")
  Hc <- -diag(length(pc)) * 50
  Hc[jc, jc] <- -1 / 1.7^2
  rc <- .mcop_regular(pc, rep(1e-8, length(pc)), Hc, sc, N = 500)
  expect_equal(unname(rc$se_r3c[sc$layout$name[jc]]), 1.7)
  expect_false(rc$R3c)
})

test_that("R3c bound: a small-N probit-Poisson Frank fit is regular", {
  skip_on_cran()
  # N = 100, replication 17: irregular through R3c (joint link SE 1.68) with
  # the unscaled bound
  d <- panel_mcopula_sim(N = 100, T = 3, margins = c("probit", "poisson"), copula = "frank",
                         seed = 3017)
  f <- suppressWarnings(panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                                      margins = c("probit", "poisson"), copula = "frank",
                                      n_starts = c(margin = 1, dep = 1),
                                      control = list(quad_check = FALSE)))
  expect_true(f$regular)
  rd <- f$runs[f$runs$stage == "dependence", ]
  expect_equal(rd$R3c_bound, sqrt(2))
  expect_true(all(is.finite(sqrt(diag(vcov(f)))[f$free])))
  # the margin stage of a real fit uses the margin-stage bound
  rm <- f$runs[f$runs$stage == "margin", ]
  expect_true(all(rm$R3c_bound == 10))
  expect_identical(f$control$regular_used$margin$R3c, 10)
})

# ---- second trigger of the step-1 boundary refit ----------------------------------------

test_that("boundary refit, second trigger: a step-1 run irregular only through log_sd_b", {
  reg <- list(regular = FALSE, R1 = TRUE, R2 = TRUE, R3a = TRUE, R3b = TRUE, R3c = FALSE,
              R4a = TRUE, R4b = TRUE, R4c = TRUE, R4d = TRUE, R4e = TRUE, R4f = TRUE,
              R3c_bound = 10, se_r3c = c("y1:log_sd_b" = 11.8, "y1:log_sigma" = 0.05))
  expect_true(.mcop_irregular_only_sdb(reg, "y1:log_sd_b", 0.05))
  expect_true(.mcop_irregular_only_sdb(replace(reg, "R4e", FALSE), "y1:log_sd_b", 0.01))
  expect_false(.mcop_irregular_only_sdb(replace(reg, "R4e", FALSE), "y1:log_sd_b", 2e3))
  expect_false(.mcop_irregular_only_sdb(replace(reg, "R2", FALSE), "y1:log_sd_b", 0.05))
  expect_false(.mcop_irregular_only_sdb(replace(reg, "R4f", FALSE), "y1:log_sd_b", 0.05))
  reg2 <- reg
  reg2$se_r3c[["y1:log_sigma"]] <- 12
  expect_false(.mcop_irregular_only_sdb(reg2, "y1:log_sd_b", 0.05))
  expect_false(.mcop_irregular_only_sdb(replace(reg, "regular", TRUE), "y1:log_sd_b", 0.05))
  # the boundary fit is kept only if the LR test does not reject sd_b = 0
  x <- sim_model(c("gaussian", "probit"), N = 20, T = 3)
  um <- uni_model(x$d, 1, "gaussian")
  um0 <- uni_model(x$d, 1, "gaussian", re = "none")
  par <- x$par[um$layout$name]
  par[["y1:log_sd_b"]] <- log(0.05)
  step1 <- list(list(run = list(par = par, loglik = -100, reg = reg), runs = list(),
                     sel = list(), free = rep(TRUE, length(par))))
  for (drop in c(1, 5)) {
    local_mocked_bindings(.mcop_step1_one = function(...) list(
      run = list(par = replace(par, "y1:log_sd_b", -Inf), loglik = -100 - drop,
                 reg = list(regular = TRUE)), runs = list(), sel = list(),
      free = rep(TRUE, length(par)), boundary = FALSE))
    br <- .mcop_boundary_refit(step1, list(um), list(um0), numeric(0), "y1", "gaussian", 1L,
                               .mcop_control(list()), 1L, "correlated")
    if (drop == 1) {
      expect_true(br$bnd)                         # LR = 2 <= 2.71
      expect_equal(br$step1[[1]]$boundary_test$lr, 2)
      expect_true(br$step1[[1]]$boundary_test$accepted)
    } else {
      expect_false(br$bnd)                        # LR = 10 > 2.71: the irregular run is kept
      expect_false(br$step1[[1]]$boundary_test$accepted)
      expect_equal(br$step1[[1]]$run$loglik, -100)
    }
  }
})

test_that("boundary refit, second trigger: a K = 1 Gaussian fit with sd_b stalled above 0.02", {
  skip_on_cran()
  # Gaussian margin, N = 100, replication 10: step-1
  # sd_b/s = 0.0496 with SE(log_sd_b) 11.8, irregular through R3c alone
  tr <- panel_mcopula_truth(c("gaussian", "gaussian"), "gaussian",
                            natural = stats::setNames(0, "y1:sd_b"))
  d <- panel_mcopula_sim(N = 100, T = 3, margins = c("gaussian", "gaussian"), truth = tr,
                         seed = 8010)
  f <- suppressWarnings(fit_sim(d[, c("id", "time", "y1", "x1", "x2")], "gaussian",
                                control = list(quad_check = FALSE)))
  expect_true(f$regular)
  expect_identical(f$re_boundary, "y1")
  bt <- f$re_boundary_test$y1
  expect_identical(bt$trigger, "irregular through log_sd_b")
  expect_true(bt$accepted)
  expect_lt(bt$lr, qchisq(0.9, 1))
  expect_gt(bt$sd_initial, 0.02)
  expect_true(all(is.finite(sqrt(diag(vcov(f)))[f$free])))
  ri <- f$runs[startsWith(f$runs$run, "s"), ]
  expect_true(all(!ri$regular) && all(grepl("R3c", ri$boundary)))
})

# ---- boundary refit: further roles of the outcome ------------------------------------

test_that("boundary refit: reduced quadrature, discrete pivot with D = 2 and K = 2 t with D = 1", {
  skip_on_cran()   # the pure-R reference of a discrete pivot
  skip_if_not_installed("numDeriv")
  chk <- function(x, par, nq = 3L) {
    ad <- .mcop_adapt(par, x$m)
    lc <- .mcop_loglik(par, x$m, nq = nq, adapt = ad, gradient = TRUE)
    lr <- .mcop_loglik(par, x$m, nq = nq, adapt = ad, engine = "R")
    expect_lt(max(abs(lc - lr)), 1e-10)
    fin <- which(is.finite(par))
    f <- function(p) sum(.mcop_loglik(replace(par, fin, p), x$m, nq = nq, adapt = ad))
    ng <- numDeriv::grad(f, par[fin])
    ag <- attr(lc, "gradient")[fin]
    expect_lt(max(abs(ng - ag) / pmax(1, abs(ag))), 1e-6)
    expect_true(all(attr(lc, "gradient")[!is.finite(par)] == 0))
    length(ad$dims)
  }
  x3 <- sim_model(c("probit", "oprobit", "poisson"),
                  list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank"), pivot = 2,
                  N = 5, T = 2, seed = 3)
  p <- x3$par
  pP <- replace(p, c("y2:log_sd_b", "re:z_12", "re:z_32.1"), c(-Inf, 0, 0))   # P at 0
  expect_identical(chk(x3, pP), 2L)
  pB <- replace(p, c("y3:log_sd_b", "re:z_13", "re:z_32.1"), c(-Inf, 0, 0))   # B at 0
  expect_identical(chk(x3, pB), 2L)
  xt <- sim_model(c("probit", "poisson"), "t", N = 8, T = 3, seed = 3)
  pt <- replace(xt$par, c("y2:log_sd_b", "re:z_12"), c(-Inf, 0))
  expect_identical(chk(xt, pt), 1L)
})

test_that("boundary refit on the fit path for K = 3 with the boundary at P and at B; full ML", {
  skip_on_cran()
  cases <- list(list(margins = c("probit", "gaussian", "gaussian"), zero = "y2:sd_b",
                     fixed = c("y2:log_sd_b", "re:z_12", "re:z_32.1"), dims = c(1L, 2L)),
                list(margins = c("gaussian", "gaussian", "probit"), zero = "y3:sd_b",
                     fixed = c("y3:log_sd_b", "re:z_13", "re:z_32.1"), dims = c(1L, 3L)))
  for (cs in cases) {
    tr <- panel_mcopula_truth(cs$margins, "gaussian", pivot = 2,
                              natural = stats::setNames(0, cs$zero))
    d <- panel_mcopula_sim(N = 120, T = 3, truth = tr, seed = 11)
    f <- suppressWarnings(fit_sim(d, cs$margins, pivot = 2, n_starts = c(margin = 1, dep = 1),
                                  control = list(quad_check = FALSE)))
    expect_identical(f$re_boundary, sub(":sd_b", "", cs$zero))
    expect_true(f$regular)
    expect_setequal(names(f$free)[!f$free], cs$fixed)
    expect_identical(f$adapt$dims, cs$dims)
    lc <- .mcop_loglik(f$par_internal, f$mcop, adapt = f$adapt)
    lr <- .mcop_loglik(f$par_internal, f$mcop, adapt = f$adapt, engine = "R")
    expect_lt(max(abs(lc - lr)), 1e-10)
    se <- sqrt(diag(vcov(f)))
    expect_true(all(is.finite(se[f$free]) & se[f$free] > 0))
    expect_true(is.finite(ape(f, "y1", "x1")$std.error))
  }
  # full ML with K = 3 keeps the boundary (outcome A at 0)
  d3 <- sim_panel(c("gaussian", "gaussian", "probit"), "gaussian", N = 150, T = 3, seed = 1,
                  pivot = 2, natural = c("y1:sd_b" = 0))
  fm <- suppressWarnings(fit_sim(d3, c("gaussian", "gaussian", "probit"), pivot = 2,
                                 method = "ml", n_starts = c(margin = 1, dep = 1, ml = 1),
                                 control = list(quad_check = FALSE)))
  expect_identical(fm$re_boundary, "y1")
  expect_true(fm$regular)
  expect_false(fm$free[["y1:log_sd_b"]])
  expect_identical(sum(!fm$free[fm$layout$type == "re_z"]), 2L)
  expect_true(all(is.finite(sqrt(diag(vcov(fm)))[fm$free])))
})

# ---- derivative step for transformed columns ----------------------------------------

test_that("APE through log(), sqrt() and 1/x of a log-normal regressor", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 60, T = 3, seed = 31)
  set.seed(31)
  d$z <- exp(stats::rnorm(nrow(d), 0, 2))     # sdlog 2, as firm size
  d$z[1] <- 1e-9                              # far below the former step 1e-4 sd(z)
  d$w <- 0.5 + exp(stats::rnorm(nrow(d), 0, 1))
  d$w[2] <- 0.5 + 1e-7                        # log(w - 0.5): a domain boundary at 0.5
  f <- suppressMessages(panel_mcopula(list(y1 ~ log(z) + sqrt(z) + I(1/z) + x2,
                                           y2 ~ log(z) + log(w - 0.5) + x2), d, id = "id",
                                      time = "time", margins = c("gaussian", "probit"),
                                      n_starts = c(margin = 1, dep = 1),
                                      control = list(quad_check = FALSE)))
  b <- coef(f)
  # per-column derivatives against the analytic ones
  rows <- .mcop_rows(f)
  dW <- .mcop_design_deriv(f, 1, rows, "z")
  sc <- f$design[[1]]$scale
  an <- list("log(z)" = 1 / d$z, "sqrt(z)" = 0.5 / sqrt(d$z), "I(1/z)" = -1 / d$z^2)
  for (cn in names(an))
    expect_lt(max(abs(dW[, cn] * sc[[cn]] / an[[cn]] - 1)), 1e-7, label = cn)
  expect_identical(max(abs(dW[, "x2"])), 0)
  dW2 <- .mcop_design_deriv(f, 2, rows, "w")
  cw <- "log(w - 0.5)"
  expect_lt(max(abs(dW2[, cw] * f$design[[2]]$scale[[cw]] * (d$w - 0.5) - 1)), 1e-3)
  # APEs against the analytic values
  a1 <- ape(f, "y1", "z")
  ref1 <- mean(b[["y1:log(z)"]] / d$z + b[["y1:sqrt(z)"]] * 0.5 / sqrt(d$z) -
                 b[["y1:I(1/z)"]] / d$z^2)
  expect_equal(a1$estimate, ref1, tolerance = 1e-7)
  expect_true(is.finite(a1$std.error))
  pp <- .mcop_parts(f$par, f)
  s2 <- sqrt(1 + pp$sd_b[2]^2)
  eta <- predict(f, type = "link")[, 2]
  expect_equal(ape(f, "y2", "z")$estimate,
               mean(stats::dnorm(eta / s2) / s2 * b[["y2:log(z)"]] / d$z), tolerance = 1e-7)
  # joint_pe() uses the same derivative
  expect_equal(joint_pe(f, list(y2 = ev_eq(1)), "z", se = FALSE, nq = 31)$estimate,
               ape(f, "y2", "z")$estimate, tolerance = 1e-5)
})

# ---- discrete partial effects, newdata, factor terms -------------------------------------

test_that("type = 'discrete' on a non-integer regressor is the difference at 1 and 0", {
  x <- fit_gp()
  f <- x$fit
  d <- x$d
  a <- ape(f, "y2", "x1", type = "discrete")
  pp <- .mcop_parts(f$par, f)
  eta <- predict(f, type = "link")[, 2]
  b <- coef(f)[["y2:x1"]]
  s <- sqrt(1 + pp$sd_b[2]^2)
  expect_equal(a$estimate, mean(pnorm((eta + b * (1 - d$x1)) / s) - pnorm((eta - b * d$x1) / s)),
               tolerance = 1e-12)
})

test_that("newdata with cre_means = 'all' and equation-specific formulas", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 80, T = 3, seed = 3)
  f <- suppressMessages(panel_mcopula(list(y1 ~ x1 + x2, y2 ~ x1), d, id = "id", time = "time",
                                      margins = c("gaussian", "probit"), cre_means = "all",
                                      n_starts = c(margin = 1, dep = 1),
                                      control = list(quad_check = FALSE)))
  expect_true("mean.x2" %in% f$design[[2]]$columns)
  expect_lt(max(abs(predict(f, newdata = d) - fitted(f))), 1e-10)
  ev <- list(y2 = ev_eq(1))
  expect_equal(joint_prob(f, ev, newdata = d, se = FALSE)$estimate,
               joint_prob(f, ev, se = FALSE)$estimate, tolerance = 1e-10)
  expect_equal(ape(f, "y2", "x1", newdata = d)$estimate, ape(f, "y2", "x1")$estimate,
               tolerance = 1e-10)
  expect_true(is.finite(joint_pe(f, ev, "x1", newdata = d[1:30, ], se = FALSE)$estimate))
})

test_that("ape() of a level of factor(x) written in the formula", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 80, T = 3, seed = 3)
  set.seed(4)
  d$x3 <- sample(1:3, nrow(d), TRUE)
  ff <- suppressMessages(panel_mcopula(cbind(y1, y2) ~ x1 + factor(x3), d, id = "id",
                                       time = "time", margins = c("gaussian", "probit"),
                                       n_starts = c(margin = 1, dep = 1),
                                       control = list(quad_check = FALSE)))
  a <- ape(ff, "y2", "factor(x3)2")
  expect_identical(attr(a, "contrast"), c(level = "2", base = "1"))
  expect_true(is.finite(a$std.error))
  # the same contrast as a factor column of the data, at the same coefficients
  d$f3 <- factor(d$x3)
  cf <- coef(ff)
  names(cf) <- sub("factor(x3)", "f3", names(cf), fixed = TRUE)
  ff2 <- suppressMessages(panel_mcopula(cbind(y1, y2) ~ x1 + f3, d, id = "id", time = "time",
                                        margins = c("gaussian", "probit"), fixed = cf,
                                        n_starts = c(margin = 1, dep = 1),
                                        control = list(quad_check = FALSE)))
  expect_equal(a$estimate, ape(ff2, "y2", "f32")$estimate, tolerance = 1e-12)
  # the underlying numeric variable is refused with a message naming the term
  expect_error(ape(ff, "y2", "x3"), "factor in the formula \\(term `factor\\(x3\\)`\\)")
  # a factor term that is not factor(variable) is refused with its cause
  expect_null(.mcop_factor_source("relevel(f, 'b')", d))
  expect_identical(.mcop_factor_source("as.factor(x3)", d), "x3")
  expect_identical(.mcop_factor_source("f3", d), "f3")
})

# ---- compiled code: guards and scores -------------------------------------------------

test_that("count support guards; the truncation warning is given in R", {
  G <- 3L
  tab <- list(lo = -1, h = 1, G = G, D = matrix(0, G + 4, G + 4),
              R1 = matrix(0, G + 4, G + 4), R2 = matrix(0, G + 4, G + 4),
              T = matrix(0, G + 4, G + 4))
  pois <- list(type = 3L, sigma = 1, alpha = 1, kappa = numeric(0), gaps = numeric(0))
  gau <- list(type = 0L, sigma = 1, alpha = 1, kappa = numeric(0), gaps = numeric(0))
  # a finite mean above 2^53 (eta = 37) no longer loops for ever
  t0 <- proc.time()[[3L]]
  expect_error(.mcop_covdec_call(tab, 37, 0, 0, 0, 1, pois, gau), "above 1e15")
  expect_lt(proc.time()[[3L]] - t0, 5)
  nb <- list(type = 4L, sigma = 1, alpha = 50, kappa = numeric(0), gaps = numeric(0))
  r <- .mcop_covdec_cpp(tab, log(1e7), 0, 0, 0, 1, nb, gau)
  expect_identical(attr(r, "n_truncated"), 1L)
  op <- options(warn = 2)
  on.exit(options(op))
  expect_error(.mcop_covdec_call(tab, log(1e7), 0, 0, 0, 1, nb, gau), "truncated")
  options(op)
  expect_null(attr(suppressWarnings(.mcop_covdec_call(tab, log(1e7), 0, 0, 0, 1, nb, gau)),
                   "n_truncated"))
  # .mcop_no_longjmp lowers warn = 2 for the call only
  options(warn = 2)
  expect_equal(.mcop_no_longjmp(getOption("warn")), 1)
  expect_equal(getOption("warn"), 2)
})

test_that("negative binomial log_alpha score meets the 1e-6 tolerance for large alpha mu", {
  skip_if_not_installed("numDeriv")
  x <- sim_model(c("negbin", "probit"), "frank", N = 6, T = 2, seed = 5)
  j <- which(names(x$par) == "y1:log_alpha")
  for (cs in list(c(50, 7), c(1000, 7), c(1000, 0.2))) {
    p <- x$par
    p[["y1:log_alpha"]] <- log(cs[1])
    p[["y1:(Intercept)"]] <- cs[2]
    ad <- .mcop_adapt(p, x$m)
    g <- attr(.mcop_loglik(p, x$m, nq = 3L, adapt = ad, gradient = TRUE), "gradient")[j]
    f <- function(v) sum(.mcop_loglik(replace(p, j, v), x$m, nq = 3L, adapt = ad))
    ng <- numDeriv::grad(f, p[j])
    expect_lt(abs(g - ng) / max(1, abs(ng)), 1e-6, label = paste("alpha", cs[1], "b0", cs[2]))
  }
  # huge counts: the gradient call stays fast (the series is capped at 1e4 terms)
  m <- x$m
  m$Y[, 1] <- 1e6
  p <- x$par
  p[["y1:(Intercept)"]] <- log(1.3e6)
  p[["y1:log_sd_b"]] <- log(0.05)
  ad <- .mcop_adapt(p, m)
  t0 <- proc.time()[[3L]]
  g <- .mcop_loglik(p, m, nq = 3L, adapt = ad, gradient = TRUE)
  expect_lt(proc.time()[[3L]] - t0, 1.5)
  expect_true(all(is.finite(attr(g, "gradient"))))
})

test_that("stale adaptive nodes and malformed cell matrices stop", {
  x <- sim_model(c("gaussian", "probit"), "clayton", N = 10, T = 3, seed = 2)
  pb <- x$par
  pb[["y1:log_sd_b"]] <- -Inf
  pb[["re:z_12"]] <- 0
  ad <- .mcop_adapt(pb, x$m)
  bad <- ad
  bad$zhat <- cbind(ad$zhat, ad$zhat)
  expect_error(.mcop_loglik(pb, x$m, nq = 5L, adapt = bad), "do not match")
  bad2 <- ad
  bad2$logdet <- ad$logdet[1:3]
  expect_error(.mcop_loglik(pb, x$m, nq = 5L, adapt = bad2), "do not match")
  M <- matrix(0, 3, 4)
  rule <- list(maxw = 1, tail_one = TRUE, cross = TRUE, dense = 1L, split = 1L)
  expect_error(.mcop_logl3_rows_cpp(c(1L, 1L, 1L), c(0L, 0L, 0L), c(0.5, 0.5, 0.5), c(0, 0, 0),
                                    M, M, M, M, M[1:2, ], M, rule, 1L), "n x 4")
})

# ---- step-1 failures and quad_check() ------------------------------------------------------

test_that("a failed step 1 names the outcome", {
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 20, T = 3, seed = 1)
  local_mocked_bindings(.mcop_run = function(model, start, free, control, label = "")
    list(par = start, loglik = -Inf, H = NULL, grad = NULL, code = 99L, outer_ok = FALSE,
         aborted = TRUE, message = "optim and nlminb failed", label = label, free = free),
    .mcop_reg_of = function(...) list(regular = FALSE, boundary = "R1: no convergence",
                                      R1 = FALSE))
  expect_error(fit_sim(d, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1)),
               "IFM step 1 failed for outcome `y1` \\(optim and nlminb failed\\)")
})

test_that("quad_check() on a fit without standard errors", {
  skip_on_cran()
  f <- fit_gp()$fit
  f$vcov[] <- NA_real_
  expect_message(q <- quad_check(f, nq = 9), "no standard errors")
  expect_true(is.na(attr(q, "max_change")))
  expect_true(all(is.finite(q$refit)))
})

# ---- the pivot-integral check is a different rule ----------------------------------

test_that("pivot-integral check: the check rule halves every panel and differs from rule D", {
  skip_on_cran()   # 1.7 s in CRAN mode
  nd1 <- .mcop_pi_nodes(-1, 6, cbind(0.3, 4), maxw = 1, tail_one = TRUE)
  nd2 <- .mcop_pi_nodes(-1, 6, cbind(0.3, 4), maxw = 1, tail_one = TRUE, split = 2L)
  expect_identical(length(nd2$z), 2L * length(nd1$z))
  expect_equal(sum(exp(nd2$lw)), stats::pnorm(6) - stats::pnorm(-1), tolerance = 1e-12)
  expect_identical(.mcop_rule_set("check")$split, 2L)
  # K = 3 with a discrete pivot: rule "check" is not the default node set
  mg <- c("gaussian", "probit", "gaussian")
  tr <- panel_mcopula_truth(mg, "clayton", pivot = 2)
  d <- panel_mcopula_sim(N = 12, T = 2, truth = tr, seed = 3)
  m <- .mcop_model_df(d, "id", "time", c("y1", "y2", "y3"), c("x1", "x2"), mg,
                      copula = "clayton", pivot = 2, nq = 3)
  par <- tr$link[m$layout$name]
  ad <- .mcop_adapt(par, m)
  ld <- .mcop_loglik(par, m, adapt = ad, pivot_rule = "dense")
  lc <- .mcop_loglik(par, m, adapt = ad, pivot_rule = "check")
  expect_false(identical(as.numeric(lc), as.numeric(ld)))
  expect_lt(max(abs(lc - ld)), 1e-10)
  # the compiled check rule equals the pure-R reference
  lr <- .mcop_loglik(par, m, adapt = ad, pivot_rule = "check", engine = "R")
  expect_lt(max(abs(lc - lr)), 1e-12)
  qc <- .mcop_quad_checks(par, m, ad, sum(ld), modifyList(.mcop_control_default,
                                                           list(quad_check = FALSE)))
  expect_true(is.finite(qc$delta_pivot))
  expect_lt(abs(qc$delta_pivot), 1e-10)
  expect_length(attr(qc, "warnings"), 0L)
})
