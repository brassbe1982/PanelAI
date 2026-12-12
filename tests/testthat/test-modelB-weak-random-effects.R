# Model B: the rule for weak random effects beyond the step-1 boundary refit: (a) a
# step-2 refit with a random-effect correlation fixed at 0, (b) full ML that removes a
# random effect, (c) sd_b fixed at 0 by the user. Simulated design of wre_data()
# (gaussian-probit, Gaussian copula tau 0.5, true sd_b = 0.1, N = 500, T = 3; seeds
# 26300000 + replication).
# Helpers: helper-mcop-fit.R, helper-mcop.R.

wre_model <- function(margins = c("gaussian", "probit"), copula = "gaussian") {
  .mcop_model_df(sim_panel(margins, copula, N = 10, T = 2), "id", "time",
                 paste0("y", seq_along(margins)), c("x1", "x2"), margins, copula = copula)
}

wre_par <- function(sk) {
  lay <- sk$layout
  par <- stats::setNames(rep(0.1, nrow(lay)), lay$name)
  par[lay$type == "log_sigma"] <- 0
  par[lay$type == "log_sd_b"] <- log(0.1)
  par
}

wre_reg <- function(...) {
  reg <- list(regular = FALSE, R1 = TRUE, R2 = TRUE, R3a = TRUE, R3b = TRUE, R3c = TRUE,
              R4a = TRUE, R4b = TRUE, R4c = TRUE, R4d = TRUE, R4e = TRUE, R4f = TRUE,
              R3c_bound = 1, se_r3c = c("re:z_12" = 0.3, "cop12:z_rho" = 0.05))
  utils::modifyList(reg, list(...))
}

wre_truth <- function() panel_mcopula_truth(c("gaussian", "probit"), "gaussian",
                                           natural = c("y1:sd_b" = 0.1, "y2:sd_b" = 0.1,
                                                       "cop12:rho" = sin(pi / 4)))
wre_data <- function(rep) panel_mcopula_sim(500, 3, truth = wre_truth(), seed = 26300000L + rep)
wre_fit <- function(d, method = "ifm", fixed = NULL, ...)
  panel_mcopula(cbind(y1, y2) ~ x1 + x2, data = d, id = "id", time = "time",
                margins = c("gaussian", "probit"), copula = "gaussian", method = method,
                fixed = fixed, control = list(threads = 1L), ...)

# ---- (a), (b): the trigger of the rule ----------------------------------------------------

test_that("weak random effects: irregular only through RE correlations and/or sd_b at the lower end", {
  sk <- wre_model()
  par <- wre_par(sk)
  lay <- sk$layout
  om <- lay$block %in% c("re", "cop")          # IFM step 2: sd_b not free
  ctl <- .mcop_control(list())
  # regular: nothing to do
  expect_null(.mcop_eb14_pattern(wre_reg(regular = TRUE), sk, par, om, ctl))
  # R4a: the correlation at +-1
  p1 <- replace(par, "re:z_12", atanh(0.999))
  expect_identical(.mcop_eb14_pattern(wre_reg(R4a = FALSE), sk, p1, om, ctl),
                   list(z = "re:z_12", sdb = character(0)))
  # R3c through the correlation only; R3b and R1 failures are attributed to it
  r3 <- wre_reg(R3c = FALSE, R3b = FALSE, R1 = FALSE, se_r3c = c("re:z_12" = 8e4, "cop12:z_rho" = 0.05))
  expect_identical(.mcop_eb14_pattern(r3, sk, par, om, ctl)$z, "re:z_12")
  # R3c through the copula parameter: not this rule
  r3c <- wre_reg(R3c = FALSE, se_r3c = c("re:z_12" = 2, "cop12:z_rho" = 3))
  expect_null(.mcop_eb14_pattern(r3c, sk, par, om, ctl))
  # a copula boundary (R4b, R4c): not this rule
  expect_null(.mcop_eb14_pattern(wre_reg(R4a = FALSE, R4b = FALSE), sk, p1, om, ctl))
  expect_null(.mcop_eb14_pattern(wre_reg(R4a = FALSE, R4c = FALSE), sk, p1, om, ctl))
  # R3a failed and nothing points at a correlation: no rule
  expect_null(.mcop_eb14_pattern(wre_reg(R3a = FALSE, R3c = FALSE), sk, par, om, ctl))
  # full ML (all free): sd_b of y1 below 0.02 is flagged, sd_b above 1e3 refuses
  allf <- rep(TRUE, nrow(lay))
  p2 <- replace(par, "y1:log_sd_b", log(1e-6))
  expect_identical(.mcop_eb14_pattern(wre_reg(R4e = FALSE), sk, p2, allf, ctl),
                   list(z = character(0), sdb = "y1:log_sd_b"))
  p3 <- replace(par, "y1:log_sd_b", log(1e4))
  expect_null(.mcop_eb14_pattern(wre_reg(R4e = FALSE), sk, p3, allf, ctl))
  # R3c through log_sd_b and the correlation together
  r4 <- wre_reg(R3c = FALSE, se_r3c = c("y2:log_sd_b" = 40, "re:z_12" = 5e3, "cop12:z_rho" = 0.05))
  expect_identical(.mcop_eb14_pattern(r4, sk, par, allf, ctl),
                   list(z = "re:z_12", sdb = "y2:log_sd_b"))
  # correlations involving an outcome (K = 2)
  expect_identical(.mcop_zpairs(1L, sk, lay), "re:z_12")
  expect_identical(.mcop_zoutcomes("re:z_12", sk), 1:2)
  # exclusions: R4d (t nu) and the scaled R3c form with a copula parameter
  expect_null(.mcop_eb14_pattern(wre_reg(R4a = FALSE, R4d = FALSE), sk, p1, om, ctl))
})

test_that("weak random effects, K = 3: role mapping and the implied-correlation branch", {
  s3 <- wre_model(c("gaussian", "gaussian", "probit"))
  l3 <- s3$layout
  zn <- l3$name[l3$type == "re_z"]
  o <- s3$order
  # every correlation involves its two outcomes, and .mcop_zpairs() is the inverse map
  for (z in zn) {
    ks <- .mcop_zoutcomes(z, s3)
    expect_length(ks, 2L)
    for (k in ks) expect_true(z %in% .mcop_zpairs(k, s3, l3))
  }
  for (k in 1:3) expect_length(.mcop_zpairs(k, s3, l3), 2L)
  # pairwise correlations 0.98, 0.98 and partial 0.9: implied r_BP = 0.996 > 0.995
  p3 <- wre_par(s3)
  p3[zn] <- atanh(c(0.98, 0.98, 0.9))
  om3 <- l3$block %in% c("re", "cop")
  ctl <- .mcop_control(list())
  rg <- .mcop_regular(p3, NULL, NULL, s3, om3, thr = .mcop_regular_control(NULL, 3L))
  expect_false(rg$R4a)
  pt <- .mcop_eb14_pattern(wre_reg(R4a = FALSE), s3, p3, om3, ctl)
  expect_identical(pt$z, l3$name[l3$type == "re_z" & l3$pair == "BP.A"])   # the partial only
  # no free partial correlation: no rule
  om3b <- om3 & !(l3$pair %in% "BP.A")
  expect_null(.mcop_eb14_pattern(wre_reg(R4a = FALSE), s3, p3, om3b, ctl))
})

test_that("weak random effects: critical values and the weak-RE measure", {
  expect_equal(.mcop_mix_crit(0), qchisq(0.90, 1), tolerance = 1e-8)
  expect_equal(.mcop_mix_crit(1), 5.1384, tolerance = 1e-4)
  expect_equal(.mcop_mix_crit(2), 7.0451, tolerance = 1e-4)
  sk <- wre_model()
  par <- wre_par(sk)                      # sd_b = 0.1, sigma = 1
  rel <- .mcop_sdb_rel(par, sk)
  expect_equal(unname(rel), c(0.1, 0.1))
  expect_identical(unname(.mcop_sdb_rel(replace(par, "y2:log_sd_b", -Inf), sk)[2]), 0)
  expect_identical(.mcop_eb14_band, 0.5)
})

test_that("weak random effects passes: an accepted pass is reverted when a later pass is rejected", {
  sk <- wre_model()
  par <- wre_par(sk)                      # sd_b/s = 0.1 for both: weak
  lay <- sk$layout
  allf <- rep(TRUE, nrow(lay))
  ctl <- .mcop_control(list())
  # pass 1: the correlation (weak, LR 1, kept); pass 2: sd_b of y1 with LR 99 > 2.71 (rejected)
  local_mocked_bindings(
    .mcop_eb14_pattern = function(reg, model, par, free, control) {
      if (isTRUE(reg$regular)) return(NULL)
      if (free[match("re:z_12", lay$name)]) list(z = "re:z_12", sdb = character(0)) else
        list(z = character(0), sdb = "y1:log_sd_b")
    },
    .mcop_run = function(model, start, free, control, label = "")
      list(par = start, loglik = if (startsWith(label, "mb1")) -100.5 else -150, label = label,
           free = free),
    .mcop_reg_of = function(r, model, free, control) list(regular = startsWith(r$label, "mb2")),
    .mcop_select = function(runs, stage_label, free_names)
      list(best = 1L, warnings = character(0), flags = list())
  )
  best <- list(par = par, loglik = -100, reg = list(regular = FALSE), label = "m1")
  er <- .mcop_eb14_refits("Full ML", sk, best, list(par), allf, ctl, allow_sdb = TRUE,
                          prefix = "mb", ynames = c("y1", "y2"))
  expect_length(er$recs, 2L)
  expect_true(er$recs[[1]]$weak)
  expect_true(er$recs[[1]]$restriction_ok)
  expect_equal(er$recs[[1]]$lr, 1)
  expect_identical(er$recs[[2]]$kind, "sd_b")
  expect_equal(er$recs[[2]]$crit, qchisq(0.90, 1), tolerance = 1e-8)   # q = 0: re:z_12 already fixed
  expect_false(er$recs[[2]]$restriction_ok)
  expect_equal(er$recs[[2]]$lr_total, 100)
  expect_false(er$accepted)                                           # the whole sequence reverts
  expect_false(any(vapply(er$recs, `[[`, NA, "accepted")))
})

test_that("Model D refuses non-finite `fixed` values too", {
  expect_error(.mcop_check_fixed(c("y1:x" = -Inf)), "must be finite")
  expect_null(.mcop_check_fixed(c("y1:log_sd_b" = -Inf, "y1:x" = 1)))
  dd <- panel_cfcop_sim(N = 60, T = 3, margins = "probit", seed = 5)
  expect_error(panel_cfcop(y1 ~ x + z, dd, id = "id", time = "time", endog = "x",
                           margins = "probit", fixed = c("y1:(Intercept)" = Inf)),
               "must be finite")
})

# ---- (c): fixed log_sd_b = -Inf --------------------------------------------------------------

test_that("non-finite values of `fixed` other than log_sd_b = -Inf are refused", {
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 30, T = 3, seed = 1)
  for (bad in list(c("y2:log_sd_b" = Inf), c("re:z_12" = -Inf), c("y1:x1" = NA_real_),
                   c("y1:log_sd_b" = NaN)))
    expect_error(wre_fit(d, fixed = bad), "must be finite, except -Inf")
})

test_that("sd_b fixed at 0 by the user equals the step-1 boundary refit", {
  skip_on_cran()
  # replication 2: the boundary refit removes the random effect of y2 in step 1
  d <- wre_data(2L)
  f0 <- suppressWarnings(wre_fit(d))
  expect_identical(f0$re_boundary, "y2")
  f1 <- suppressMessages(suppressWarnings(wre_fit(d, fixed = c("y2:log_sd_b" = -Inf))))
  expect_true(f1$regular)
  expect_lt(abs(f1$loglik - f0$loglik), 1e-8)
  cf <- is.finite(coef(f0))
  expect_lt(max(abs(coef(f1)[cf] - coef(f0)[cf])), 1e-5)
  expect_false(f1$free[["re:z_12"]])
  expect_true(any(grepl("the random effect is removed from the quadrature", f1$notes, fixed = TRUE)))
  fm <- suppressMessages(suppressWarnings(wre_fit(d, method = "ml", fixed = c("y2:log_sd_b" = -Inf))))
  expect_true(fm$regular)
  expect_true(all(is.finite(sqrt(diag(vcov(fm)))[fm$free])))
})

# ---- (a), (b) on the fit path: replications irregular without the rule --------------------

test_that("weak random effects: IFM step 2 with the RE correlation at the boundary (replications 1, 3)", {
  skip_on_cran()
  for (rep in c(1L, 3L)) {
    f <- suppressWarnings(wre_fit(wre_data(rep)))
    expect_true(f$regular)
    expect_identical(f$re_corr_fixed, "re:z_12")
    expect_true(f$flags$re_corr_fixed)
    expect_identical(f$re_boundary, character(0))     # no step-1 boundary refit here
    br <- f$boundary_refits[[1]]
    expect_identical(br$stage, "IFM step 2")
    expect_true(br$accepted)
    expect_gt(abs(br$r_initial), 0.995)               # R4a: |r| -> 1 before the refit
    expect_true(is.finite(br$lr) && br$lr >= -1e-6)
    expect_identical(unname(coef(f)[["re:z_12"]]), 0)
    expect_false(f$free[["re:z_12"]])
    se <- sqrt(diag(vcov(f)))
    expect_true(all(is.finite(se[f$free]) & se[f$free] > 0))
    expect_true(is.finite(ape(f, "y2", "x1")$std.error))
    # the irregular step-2 runs stay in the run table; the refit runs are labelled z*
    rd <- f$runs[f$runs$stage == "dependence", ]
    expect_true(any(startsWith(rd$run, "z") & rd$regular))
    expect_true(any(startsWith(rd$run, "d") & !rd$regular))
    expect_true(any(grepl("The standard errors treat the fixed values as known", f$warnings, fixed = TRUE)))
  }
  expect_output(print(f), "Random-effect correlation fixed at 0: re:z_12", fixed = TRUE)
  expect_output(print(summary(f)), "they ignore the data-driven boundary decision", fixed = TRUE)
})

test_that("weak random effects: full ML drives the other sd_b to 0 after a step-1 boundary refit (replication 2)", {
  skip_on_cran()
  f <- suppressWarnings(wre_fit(wre_data(2L), method = "ml"))
  expect_true(f$regular)
  expect_setequal(f$re_boundary, c("y1", "y2"))
  br <- f$boundary_refits[[length(f$boundary_refits)]]
  expect_identical(br$stage, "Full ML")
  expect_true(br$accepted)
  expect_lte(br$lr, qchisq(0.9, 1))
  expect_false(f$free[["y1:log_sd_b"]] || f$free[["y2:log_sd_b"]])
  expect_identical(length(f$adapt$dims), 0L)         # no random effect left in the quadrature
  se <- sqrt(diag(vcov(f)))
  expect_true(all(is.finite(se[f$free]) & se[f$free] > 0))
  expect_true(any(f$runs$stage == "ml" & startsWith(f$runs$run, "mb") & f$runs$regular))
  # the outcome added by (b) has a boundary test record
  added <- br$outcomes
  expect_identical(f$re_boundary_test[[added]]$trigger, "Full ML")
  expect_identical(f$reported_run$stage, "ml")
  # the reported run is the accepted refit (here as good as the free run: sd_b ~ 1e-6)
  expect_true(startsWith(f$reported_run$run, "mb"))
  rr <- f$runs[f$runs$stage == "ml" & f$runs$run == f$reported_run$run, ]
  expect_true(rr$regular)
  expect_lt(abs(rr$loglik - f$loglik), 1e-6)
})

test_that("the step-2 refit never sets a supported correlation of strong random effects to 0", {
  skip_on_cran()
  # sd_b = (0.8, 0.9), RE correlation 0.999 (seed 1): the free
  # step-2 maximum fails R3c through re:z_12; sd_b/s about 0.9 is outside the weak band and
  # LR = 294 > qchisq(0.95, 1), so the refit is rejected and the irregular fit kept
  tr <- panel_mcopula_truth(c("gaussian", "probit"), "gaussian", natural = c("re:r_12" = 0.999))
  f <- suppressWarnings(wre_fit(panel_mcopula_sim(500, 3, truth = tr, seed = 55001L)))
  expect_false(f$regular)
  expect_identical(f$re_corr_fixed, character(0))
  expect_true(f$free[["re:z_12"]])
  br <- f$boundary_refits[[1]]
  expect_identical(br$kind, "corr")
  expect_false(br$weak)
  expect_gt(br$sdb_rel, .mcop_eb14_band)
  expect_gt(br$lr, qchisq(0.95, 1))
  expect_false(br$restriction_ok)
  expect_false(br$accepted)
  expect_gt(abs(tanh(coef(f)[["re:z_12"]])), 0.9)
  # summary() describes the reported (free) run, not the rejected refit
  expect_identical(f$reported_run$stage, "dependence")
  expect_true(startsWith(f$reported_run$run, "d"))
  s <- summary(f)
  expect_false(s$regular)
  expect_true(all(startsWith(f$runs$run[f$runs$stage == "dependence"][
    seq_len(s$diagnostics$n_runs)], "d")))
})

test_that("step-2 refit: inside the band an overwhelming LR rejects the refit", {
  skip_on_cran()
  # sd_b (0.40, 0.40), r = 0.95, seed 1: in the band (larger sd_b/s
  # about 0.43) but LR = 34.6 > qchisq(1 - 1e-5, 1) = 19.5, so the refit is rejected
  tr <- panel_mcopula_truth(c("gaussian", "probit"), "gaussian",
                            natural = c("y1:sd_b" = 0.4, "y2:sd_b" = 0.4, "re:r_12" = 0.95))
  d <- panel_mcopula_sim(500, 3, truth = tr, seed = 57001L)
  f <- suppressWarnings(wre_fit(d, n_starts = c(margin = 1, dep = 3)))
  br <- f$boundary_refits[[1]]
  expect_identical(br$kind, "corr")
  expect_true(br$weak)
  expect_equal(br$crit, qchisq(1 - 1e-5, 1))
  expect_gt(br$lr, br$crit)
  expect_false(br$restriction_ok)
  expect_false(br$accepted)
  expect_identical(f$re_corr_fixed, character(0))
  expect_true(f$free[["re:z_12"]])
})

test_that("a user correlation of a random effect removed in full ML becomes 0", {
  skip_on_cran()
  # replication 63: full ML removes y1's random effect (rule (b)); the user's 0.3 for
  # re:z_12 is replaced by 0, with a note
  expect_message(f <- suppressWarnings(wre_fit(wre_data(63L), method = "ml",
                                              fixed = c("re:z_12" = atanh(0.3)))),
                 "removed at the boundary in full ML")
  expect_true(f$regular)
  expect_true("y1" %in% f$re_boundary)
  expect_identical(unname(coef(f)[["re:z_12"]]), 0)
  expect_identical(unname(f$fixed[["re:z_12"]]), 0)
  dp <- dependence(f)
  expect_true(is.na(dp$std.error[dp$measure == "cov_persistent"]))
  # the refit itself used 0: run table and quadrature agree
  rr <- f$runs$run == f$reported_run$run & f$runs$stage == "ml"
  expect_identical(unname(f$runs_par[rr, "re:z_12"]), 0)
  expect_identical(f$adapt$dims, 2L)
  expect_identical(f$boundary_refits[[length(f$boundary_refits)]]$z_user, "re:z_12")
})

test_that(".mcop_fixed_only(): fixed-only, free-varying and identically zero quantities", {
  free <- c(a = TRUE, b = TRUE, z = FALSE)
  expect_true(.mcop_fixed_only(matrix(c(1e-14, 0, 0.8), 1), free))    # varies with z only
  expect_false(.mcop_fixed_only(matrix(c(0.3, 0, 0.8), 1), free))     # varies with a too
  expect_false(.mcop_fixed_only(matrix(0, 1, 3), free))               # identically zero
  expect_false(.mcop_fixed_only(matrix(c(0, 0, 0.8), 1), c(a = TRUE, b = TRUE, z = TRUE)))
})

test_that("step-2 refit: one weak and one strong random effect is not in the band", {
  skip_on_cran()
  # sd_b (0.25, 0.9), r = 0.95, seed 1: the free step-2 maximum
  # fails R3c; the smaller sd_b/s (0.19) is weak but the larger (0.9) is not, so the refit
  # needs LR <= 3.84; LR = 35 rejects it
  tr <- panel_mcopula_truth(c("gaussian", "probit"), "gaussian",
                            natural = c("y1:sd_b" = 0.25, "y2:sd_b" = 0.9, "re:r_12" = 0.95))
  d <- panel_mcopula_sim(500, 3, truth = tr, seed = 57001L)
  f <- suppressWarnings(wre_fit(d, n_starts = c(margin = 1, dep = 3)))
  br <- f$boundary_refits[[1]]
  expect_identical(br$kind, "corr")
  expect_gt(br$sdb_rel, .mcop_eb14_band)
  expect_false(br$weak)
  expect_gt(br$lr, qchisq(0.95, 1))
  expect_false(br$accepted)
  expect_identical(f$re_corr_fixed, character(0))
  expect_true(f$free[["re:z_12"]])
})

test_that("step-2 refit with K = 3 on the fit path", {
  skip_on_cran()
  # seed 1: weak random effects (0.2, 0.2, 0.25), N = 300; the boundary refit removes y2,
  # then step 2 fails R3c through one remaining correlation, which is fixed at 0
  mg <- c("gaussian", "gaussian", "probit")
  tr <- panel_mcopula_truth(mg, "gaussian",
                            natural = c("y1:sd_b" = 0.2, "y2:sd_b" = 0.2, "y3:sd_b" = 0.25))
  d <- panel_mcopula_sim(300, 3, truth = tr, seed = 31001L)
  fit3 <- function(fixed = NULL) suppressWarnings(panel_mcopula(cbind(y1, y2, y3) ~ x1 + x2, d,
    id = "id", time = "time", margins = mg, fixed = fixed,
    n_starts = c(margin = 1, dep = 2, ml = 2), control = list(threads = 1L)))
  f <- fit3()
  expect_true(f$regular)
  expect_length(f$re_corr_fixed, 1L)
  br <- f$boundary_refits[[1]]
  expect_true(br$weak && br$accepted)
  expect_length(.mcop_zoutcomes(f$re_corr_fixed, f$mcop), 2L)
  u <- fit3(fixed = c(stats::setNames(-Inf, paste0(f$re_boundary, ":log_sd_b")),
                      stats::setNames(0, f$re_corr_fixed)))
  expect_lt(abs(f$loglik - u$loglik), 1e-6)
})

test_that("removed random effect: note with diagonal random effects; dependence() SE of a fixed correlation", {
  skip_on_cran()
  d <- wre_data(2L)
  expect_message(fd <- suppressWarnings(panel_mcopula(cbind(y1, y2) ~ x1 + x2, data = d,
    id = "id", time = "time", margins = c("gaussian", "probit"), re = "diagonal",
    fixed = c("y2:log_sd_b" = -Inf), control = list(threads = 1L))), "is removed from the quadrature", fixed = TRUE)
  expect_true(fd$regular)
  # a correlation fixed by the user at a non-zero value has no standard error
  ds <- sim_panel(c("gaussian", "probit"), "gaussian", N = 200, T = 3, seed = 2)
  f4 <- suppressWarnings(wre_fit(ds, fixed = c("re:z_12" = atanh(0.4))))
  expect_true(f4$regular)
  dp <- dependence(f4, covariance = FALSE)
  expect_true(is.na(dp$std.error[dp$measure == "re_corr"]))
  expect_equal(dp$estimate[dp$measure == "re_corr"], 0.4)
  expect_true(is.finite(dp$std.error[dp$measure == "tau"]))
  # a user correlation of a random effect that the boundary refit removes is replaced by 0
  # (replication 2: y2)
  expect_message(f5 <- suppressWarnings(wre_fit(d, fixed = c("re:z_12" = atanh(0.4)))),
                 "replaced by 0")
  expect_identical(f5$re_boundary, "y2")
  expect_identical(unname(f5$fixed[["re:z_12"]]), 0)
})

test_that("the step-2 refit equals a user fit with the correlation fixed at 0", {
  skip_on_cran()
  d <- wre_data(1L)
  f <- suppressWarnings(wre_fit(d))
  expect_identical(f$re_corr_fixed, "re:z_12")
  expect_true(f$boundary_refits[[1]]$weak)
  u <- suppressWarnings(wre_fit(d, fixed = c("re:z_12" = 0)))
  expect_true(u$regular)
  expect_lt(abs(f$loglik - u$loglik), 1e-8)
  expect_lt(max(abs(coef(f) - coef(u))), 1e-5)
  expect_lt(max(abs(vcov(f) - vcov(u))), 1e-7)
  dp <- dependence(f, covariance = FALSE)
  expect_true(is.na(dp$std.error[dp$measure == "re_corr"]))   # fixed: no standard error
  dc <- dependence(f)                                          # cov_persistent too
  expect_true(is.na(dc$std.error[dc$measure == "cov_persistent"]))
  expect_true(all(is.finite(dc$std.error[dc$measure %in% c("cov_period", "cov_total")])))
  expect_output(print(f), "(at the boundary; details in fit$boundary_refits)", fixed = TRUE)
})

test_that("full-ML removal with a free correlation uses the chi2(1)/chi2(2) mixture; passes", {
  skip_on_cran()
  # replication 63: ML removes y1's random effect and its free correlation (q = 1)
  f63 <- suppressWarnings(wre_fit(wre_data(63L), method = "ml"))
  expect_true(f63$regular)
  b <- f63$boundary_refits[[1]]
  expect_identical(c(b$kind, b$sd_b, b$z), c("sd_b", "y1:log_sd_b", "re:z_12"))
  expect_identical(b$df, 2L)
  expect_equal(b$crit, .mcop_mix_crit(1))
  expect_lte(b$lr, b$crit)
  # replication 189: one pass fixes the correlation, a second removes sd_b of y1
  f189 <- suppressWarnings(wre_fit(wre_data(189L), method = "ml"))
  expect_true(f189$regular)
  kinds <- vapply(f189$boundary_refits, `[[`, "", "kind")
  expect_identical(kinds, c("corr", "sd_b"))
  expect_identical(vapply(f189$boundary_refits, `[[`, 0L, "pass"), 1:2)
  expect_true(all(vapply(f189$boundary_refits, `[[`, NA, "accepted")))
  expect_identical(f189$re_boundary, "y1")
  expect_true(any(startsWith(f189$runs$run, "mb2.")))
})

test_that("K = 1, the note, and a user correlation of a removed random effect", {
  skip_on_cran()
  d <- wre_data(2L)
  d1 <- d[, c("id", "time", "y1", "x1", "x2")]
  k1 <- function(fixed) suppressWarnings(panel_mcopula(y1 ~ x1 + x2, data = d1, id = "id",
    time = "time", margins = "gaussian", fixed = fixed, control = list(threads = 1L)))
  expect_message(fk <- k1(c("y1:log_sd_b" = -Inf)), "is removed from the quadrature", fixed = TRUE)
  expect_true(fk$regular)
  expect_error(k1(c("y9:log_sd_b" = -Inf)), "Unknown names in `fixed`")
  expect_message(f3 <- suppressWarnings(wre_fit(d, fixed = c("y2:log_sd_b" = -Inf, "re:z_12" = 0.3))),
                 "replaced by 0")
  expect_identical(unname(f3$fixed[["re:z_12"]]), 0)
  expect_identical(unname(coef(f3)[["re:z_12"]]), 0)
})

test_that("the weak random effects rule does not touch a fit that is regular without it", {
  skip_on_cran()
  d <- sim_panel(c("gaussian", "probit"), "clayton", N = 300, T = 3, seed = 2)
  f <- suppressWarnings(fit_sim(d, c("gaussian", "probit"), copula = "clayton", method = "ml",
                                control = list(quad_check = FALSE)))
  expect_true(f$regular)
  expect_identical(f$boundary_refits, list())
  expect_identical(f$re_corr_fixed, character(0))
  expect_false(any(startsWith(f$runs$run, "z") | startsWith(f$runs$run, "b")))
})
