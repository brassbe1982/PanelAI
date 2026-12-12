# Model D: tests of the boundary handling of the random effects, the
# bootstrap, exog_test(), the E2 nuisance rows, the simulator rules and the
# analytic influence functions.

test_that("Model D: the stored two-step variance gate passed; analytic default for K = 2", {
  fx <- readRDS(test_path("fixtures", "modelD_twostep_variance.rds"))
  expect_true(isTRUE(fx$gate_passed))
  for (tb in fx$k2$tables) {
    expect_true(all(tb$R == 200))
    expect_true(all(tb$analytic >= 0.85 & tb$analytic <= 1.15))
  }
  expect_true(all(vapply(fx$k2$replications, nrow, 0L) >= 190L))
  expect_identical(.cfcop_default_vcov(1L), "analytic")  # analytic for one outcome as well
  expect_identical(.cfcop_default_vcov(2L), "analytic")
})

test_that("Model D: sd_b fixed at 0 with K = 2; the boundary warning with K = 1", {
  skip_on_cran()   # 3.3 s in CRAN mode
  d2 <- panel_cfcop_sim(N = 120, T = 3, margins = c("probit", "gaussian"), rho_x = 0.4,
                        seed = 83)
  # CRAN time: IFM on CRAN, full ML under NOT_CRAN
  # (the removal of the random effect and of its correlation is the same code)
  for (meth in if (dc_full()) c("ifm", "ml") else "ifm") for (y in c("y1", "y2")) {
    fx <- stats::setNames(-Inf, paste0(y, ":log_sd_b"))
    f <- cf_fit(d2, c("probit", "gaussian"), instruments = "q", method = meth, vcov = "naive",
                n_starts = c(margin = 1, dep = 1, ml = 1),
                control = list(diag_R = 0L, quad_check = FALSE), fixed = fx)
    expect_true(is.finite(f$loglik), label = paste(meth, y))
    expect_false(f$free[["re:z_12"]])
    expect_equal(unname(coef(f)[["re:z_12"]]), 0)
  }
  # a user value for the correlation of a removed random effect is replaced by 0
  expect_message(fu <- cf_fit(d2, c("probit", "gaussian"), instruments = "q", vcov = "naive",
                              n_starts = c(margin = 1, dep = 1), quiet = FALSE,
                              control = list(diag_R = 0L, quad_check = FALSE),
                              fixed = c("y1:log_sd_b" = -Inf, "re:z_12" = 0.3)), "replaced by 0")
  # the note reaches fit$notes and summary()
  expect_true(any(grepl("replaced by 0", fu$notes)))
  expect_true(any(grepl("replaced by 0", utils::capture.output(print(summary(fu))))))
  # K = 1: a boundary refit warns (true sd_b = 0)
  tr <- panel_cfcop_truth("gaussian", rho_x = 0.4, n_ape = 0)
  tr$natural["y1:sd_b"] <- 0
  found <- FALSE
  for (s in 1:4) {
    d <- panel_cfcop_sim(N = 150, T = 3, margins = "gaussian", rho_x = 0.4, truth = tr,
                         seed = 300 + s)
    w <- dc_warnings(f <- suppressMessages(
      panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x", instruments = "q",
                  margins = "gaussian", vcov = "naive", n_starts = c(margin = 1),
                  control = list(diag_R = 0L))))
    if (length(f$re_boundary)) {
      found <- TRUE
      expect_true(any(grepl("refitted with sd_b = 0 fixed", w, fixed = TRUE)))
      out <- utils::capture.output(print(summary(f)))
      expect_true(any(grepl("fixed by the user) as known", out, fixed = TRUE)))
      break
    }
  }
  expect_true(found)
})

test_that("Model D: two weak random effects at the step-2 and full-ML stages", {
  skip_on_cran()
  tr <- panel_cfcop_truth(c("gaussian", "probit"), rho_x = c(0.4, 0.4), copula = "gaussian",
                          e_dist = "chi2_3", n_ape = 0)
  tr$natural[c("y1:sd_b", "y2:sd_b")] <- 0.1
  # seed 4 of a reference run: step 2 irregular through re:z_12
  d <- panel_cfcop_sim(N = 500, T = 3, margins = c("gaussian", "probit"), rho_x = 0.4,
                       copula = "gaussian", e_dist = "chi2_3", truth = tr, seed = 904)
  f <- cf_fit(d, c("gaussian", "probit"), instruments = "q", copula = "gaussian",
              vcov = "analytic", n_starts = c(margin = 1, dep = 2, ml = 1),
              control = list(diag_R = 0L, quad_check = FALSE))
  expect_true(f$regular)
  expect_true(length(f$boundary_refits) >= 1L)
  expect_true("re:z_12" %in% f$re_corr_fixed)
  expect_true(all(is.finite(sqrt(diag(vcov(f)))[f$free])))
  out <- utils::capture.output(print(f))
  expect_true(any(grepl("fixed at 0 at the boundary", out)))
})

test_that("Model D: bootstrap counts and percentile intervals", {
  skip_on_cran()   # 1.5 s in CRAN mode
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", rho_x = 0.4,
                       e_dist = "exponential", seed = 61)
  f <- cf_fit(d, "gaussian", instruments = "q", vcov = "bootstrap", B = 6L,
              n_starts = c(margin = 1), control = list(diag_R = 0L))
  expect_false(is.null(attr(f$boot, "n_irregular")))
  ci <- confint(f, method = "percentile")
  expect_identical(dim(ci), c(length(coef(f)), 2L))
  expect_true(all(ci[f$free, 1L] <= ci[f$free, 2L]))
  cw <- confint(f)
  expect_true(all(cw[f$free, 1L] < coef(f)[f$free]))
  fa <- cf_fit(d, "gaussian", instruments = "q", vcov = "naive", n_starts = c(margin = 1),
               control = list(diag_R = 0L))
  expect_error(confint(fa, method = "percentile"), "bootstrap")
})

test_that("Model D: exog_test, pooled ranks, p-value, labels, ape(hold)", {
  skip_on_cran()   # 3.5 s in CRAN mode
  # CRAN time: the expectations of this block are
  # about messages, labels and identities, not about estimates, so the panels
  # have 60 entities on CRAN (150 and 120 under NOT_CRAN)
  n_ <- function(N) if (dc_full()) N else 60L
  d <- panel_cfcop_sim(N = n_(150), T = 3, margins = "probit", rho_x = 0.4, seed = 71)
  f <- cf_fit(d, "probit", instruments = "q", vcov = "naive", n_starts = c(margin = 1),
              control = list(diag_R = 19L))
  # the bootstrap p-value is never 0
  expect_true(all(f$diagnostics$table$p.value > 0, na.rm = TRUE))
  # ape(hold = "control") on a Model D fit
  a1 <- ape(f, "y1", "x", hold = "control")
  a2 <- cf_ape(f, "y1", "x", hold = "control")
  expect_equal(a1$estimate, a2$estimate)
  expect_error(ape(f, "y1", "x", lag_value = 1), "Model C")
  # a fixed link has no T0
  ff <- cf_fit(d, "probit", instruments = "q", vcov = "naive", n_starts = c(margin = 1),
               control = list(diag_R = 0L), fixed = c("cfx1:z_rho" = 0))
  expect_error(exog_test(ff), "fixed")
  # pooled ranks in an unbalanced panel warn
  du <- panel_cfcop_sim(N = n_(120), T = 3, margins = "gaussian", unbalanced = TRUE, seed = 72)
  expect_warning(suppressMessages(panel_cfcop(y1 ~ x + z, du, id = "id", time = "time",
                                              endog = "x", instruments = "q",
                                              margins = "gaussian", rank_by = "pooled",
                                              vcov = "naive", n_starts = c(margin = 1),
                                              control = list(diag_R = 0L))), "pooled")
  # both links of a K = 2 fit are relabelled
  d2 <- panel_cfcop_sim(N = n_(150), T = 3, margins = c("gaussian", "gaussian"), rho_x = 0.4,
                        seed = 73)
  f2 <- cf_fit(d2, c("gaussian", "gaussian"), instruments = "q", vcov = "naive",
               n_starts = c(margin = 1, dep = 1), control = list(diag_R = 0L))
  # se = FALSE on CRAN (1.7 s against 9.3 s): the rows and labels are the
  # same (the delta-method Jacobians of the K = 3 internal vine are not needed).
  # The full suite keeps the standard-error path of a K = 2 fit with an
  # independence period copula and asserts it (finite everywhere, positive for
  # the two links).
  dp <- dependence(f2, se = dc_full(), interval = "closed")
  expect_false(any(grepl(".nu", dp$pair, fixed = TRUE)))
  jl <- grepl("endogeneity link", dp$pair) & dp$measure == "tau"
  expect_identical(sum(jl), 2L)
  if (dc_full()) {
    expect_true(all(is.finite(dp$std.error)))
    expect_true(all(dp$std.error[jl] > 0))
  }
})

test_that("Model D: E2 nuisance coefficients; spline basis beyond the knots", {
  d <- panel_cfcop_sim(N = 120, T = 3, margins = "gaussian", rho_x = 0.4,
                       e_dist = "exponential", seed = 74)
  f <- cf_fit(d, "gaussian", instruments = "q", flexible_control = TRUE, vcov = "naive",
              n_starts = c(margin = 1), control = list(diag_R = 0L))
  tab <- summary(f)$coefficients
  cf <- grepl("cf\\.", rownames(tab))
  expect_true(any(cf))
  expect_true(all(is.na(tab[cf, "z value"])))
  # the entity mean of the control is a nuisance too
  mn <- grepl("(^|:)mean\\.nu$", rownames(tab))
  expect_true(any(mn))
  expect_true(all(is.na(tab[mn, "z value"])))
  expect_false(is.na(tab["y1:x", "z value"]))
  # linear extension: the central difference at the boundary is two-sided
  x <- sort(stats::rnorm(50))
  kn <- stats::quantile(x, 1:5 / 6)
  bk <- range(x)
  h <- 1e-5
  dc <- (.cfcop_bs(bk[2] + h, kn, bk) - .cfcop_bs(bk[2] - h, kn, bk)) / (2 * h)
  dl <- (.cfcop_bs(bk[2], kn, bk) - .cfcop_bs(bk[2] - h, kn, bk)) / h
  expect_lt(max(abs(dc - dl)), 1e-3)
})

test_that("Model D simulator rules (link sign, arguments)", {
  expect_error(panel_cfcop_sim(N = 20, T = 3, margins = "gaussian", link = "clayton",
                               rho_x = -0.4, seed = 1), "positive dependence")
  tr <- panel_cfcop_truth("poisson", n_ape = 0)
  expect_equal(unname(tr$link["y1:x"]), 0.2)
  expect_equal(unname(tr$link["y1:mean.x"]), 0.2)
  tg <- panel_cfcop_truth("gaussian", n_ape = 0)
  expect_equal(unname(tg$link["y1:x"]), 0.5)
})

test_that("Model D: the analytic influence functions against the jackknife (K = 1, E3)", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", rho_x = 0.5,
                       e_dist = "exponential", seed = 75)
  ctl <- list(diag_R = 0L, quad_check = FALSE)
  f <- cf_fit(d, "gaussian", instruments = "q", vcov = "analytic", n_starts = c(margin = 1),
              control = ctl)
  nm <- c("y1:x", "y1:z", "cfx1:z_rho")
  ids <- unique(d$id)
  jk <- t(vapply(ids, function(i) {
    g <- cf_fit(d[d$id != i, ], "gaussian", instruments = "q", vcov = "naive",
                n_starts = c(margin = 1), control = ctl)
    coef(g)[nm]
  }, numeric(length(nm))))
  N <- length(ids)
  inf_j <- (N - 1) * sweep(-jk, 2L, colMeans(jk), "+")
  se_j <- sqrt((N - 1) / N * colSums(sweep(jk, 2L, colMeans(jk))^2))
  se_a <- sqrt(diag(f$vcov_all$analytic))[nm]
  ratio <- se_a / se_j
  cr <- vapply(nm, function(p) stats::cor(f$influence[, p], inf_j[, p]), 0)
  message("Summary: Model D K = 1 E3: analytic / jackknife SE ", paste(sprintf("%s %.2f", nm, ratio), collapse = ", "),
          "; influence correlation ", paste(sprintf("%.2f", cr), collapse = ", "))
  expect_true(all(ratio > 0.75 & ratio < 1.3))
  expect_true(all(cr > 0.8))
})
