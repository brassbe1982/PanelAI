# Model C: boundary refit and the split, long blocks, Tobit and heckman drops, the t copula
# tail dependence and the probit heckman opt-in.

test_that("Model C: a kept boundary refit under split = 'full' warns that the split is open", {
  skip_on_cran()   # 2.9 s in CRAN mode
  # Gaussian margin, T = 4, N = 200, true sd_b = 0.8 (seed 1010): a Monte Carlo replication in
  # which the boundary refit is kept
  tr <- panel_dyncop_truth("gaussian")
  d <- panel_dyncop_sim(N = 200, T = 4, truth = tr, seed = 1010)
  w <- dc_warnings(f <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", split = "full")))
  expect_true(isTRUE(f$boundary$kept))
  expect_true(any(grepl("do not determine the split", w, fixed = TRUE)))
  expect_true(any(grepl("r1 in dependence()", w, fixed = TRUE)))
  dpf <- dependence(f, interval = "closed")
  dep <- dpf$latent
  expect_true(all(is.finite(dep$std.error[dep$quantity %in% c("r1", "r2")])))
  # The tails of a Gaussian serial copula have no tail dependence. That is a structural zero,
  # reported as in Models B and D: standard error 0 and the interval "constant"
  lam <- dpf$copula[dpf$copula$quantity %in% c("lambda_L", "lambda_U"), ]
  expect_identical(lam$estimate, c(0, 0))
  expect_identical(lam$std.error, c(0, 0))
  expect_identical(lam$ci.method, rep("constant", 2L))
  expect_identical(c(lam$conf.low, lam$conf.high), rep(0, 4L))
  # ... while the share of a random effect fixed at the boundary is a fixed
  # quantity and keeps the standard error NA
  expect_identical(dep$estimate[3L], 0)
  expect_true(is.na(dep$std.error[3L]) && is.na(dep$ci.method[3L]))
})

test_that("Model C: an entity with a block of more than three periods is dropped", {
  d <- panel_dyncop_sim(N = 100, T = 3, margin = "probit", seed = 191)
  e <- panel_dyncop_sim(N = 1, T = 5, margin = "probit", seed = 192)
  e$id <- 9999L
  dd <- rbind(d, e[, names(d)])
  expect_message(f <- suppressWarnings(
    panel_dyncop(y ~ x, dd, id = "id", time = "time", margin = "probit", n_starts = 1)),
    "block of more than three periods dropped")
  expect_identical(f$N, 100L)
  expect_true(any(grepl("block of more than three periods dropped", f$notes)))
  # every entity with such a block: refused
  e5 <- panel_dyncop_sim(N = 30, T = 5, margin = "probit", seed = 193)
  expect_error(suppressMessages(
    panel_dyncop(y ~ x, e5, id = "id", time = "time", margin = "probit", n_starts = 1)),
    "every entity has a longer block")
})

test_that("Model C: Tobit long-block panel refused; heckman drop; outcome checked first", {
  # Tobit: an entity with a run of censored values joining four modelled
  # periods is not dropped (selection on y); the panel is refused
  d <- panel_dyncop_sim(N = 60, T = 3, margin = "tobit", seed = 194)
  e <- d[d$id == d$id[1L], ][c(1, 2, 2, 2, 3), ]
  e$id <- 9999L
  e$time <- 1:5
  e$y <- c(1, 1.2, 0, 0, 0.7)
  dt <- rbind(dc_drop_long(d, "tobit"), e)
  expect_error(suppressMessages(
    panel_dyncop(y ~ x, dt, id = "id", time = "time", margin = "tobit", n_starts = 1)),
    "would bias the estimates")
  # heckman, probit: an entity with four waves is dropped
  dh <- panel_dyncop_sim(N = 100, T = 3, margin = "probit", design = "heckman_exact", seed = 195)
  eh <- panel_dyncop_sim(N = 1, T = 4, margin = "probit", design = "heckman_exact", seed = 196)
  eh$id <- 9999L
  fs <- panel_frame(y ~ x, rbind(dh, eh[, names(dh)]), "id", "time")
  expect_message(m <- .dyncop_model(fs, "probit", initial = "heckman", nq = 7L),
                 "block of more than three periods dropped")
  expect_identical(m$N, 100L)
  # an invalid outcome inside an entity that would be dropped is still an error
  d2 <- panel_dyncop_sim(N = 50, T = 3, margin = "probit", seed = 197)
  e2 <- panel_dyncop_sim(N = 1, T = 5, margin = "probit", seed = 198)
  e2$id <- 9999L
  e2$y[3] <- 2
  expect_error(suppressMessages(
    panel_dyncop(y ~ x, rbind(d2, e2[, names(d2)]), id = "id", time = "time",
                 margin = "probit", n_starts = 1)), "must be 0 or 1")
})

test_that("Model C: the open-split warning stays silent with fixed = c(log_sd_b = -Inf)", {
  tr <- panel_dyncop_truth("gaussian")
  d <- panel_dyncop_sim(N = 200, T = 4, truth = tr, seed = 1010)
  w <- dc_warnings(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", split = "full",
                 fixed = c(log_sd_b = -Inf), n_starts = 1)))
  expect_false(any(grepl("do not determine the split", w, fixed = TRUE)))
})

test_that("Model C: no open-split warning under independence; dependence() with the t copula", {
  skip_on_cran()   # 4.5 s in CRAN mode
  # independence copula, true sd_b = 0 (seed 5001):
  # the refit is kept, and there is no split to determine
  tr <- panel_dyncop_truth("gaussian", "independence", design = "wooldridge_exact",
                           natural = list(sd_b = 0))
  d <- panel_dyncop_sim(N = 200, T = 4, truth = tr, seed = 5001)
  # one start on CRAN (3.4 s against 8.8 s with four starts); both end at the same
  # maximum (log-likelihood -859.0815) with the refit kept, which the first
  # expectation requires
  w <- dc_warnings(f <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                 copula = "independence", split = "full",
                 n_starts = if (dc_full()) 4L else 1L)))
  expect_true(isTRUE(f$boundary$kept))
  expect_true(any(grepl("fixed at the boundary (sd_b = 0): inference on it is non-standard", w, fixed = TRUE)))
  expect_false(any(grepl("do not determine the split", w, fixed = TRUE)))
  # t serial copula (all-continuous sequences), nu fixed at 5: dependence()
  # gives the t tail dependence 2 t_{nu+1}(-sqrt((nu+1)(1-rho)/(1+rho)))
  dg <- panel_dyncop_sim(N = 120, T = 4, margin = "gaussian", seed = 62)
  ft <- suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, dg, id = "id", time = "time", margin = "gaussian", copula = "t",
                 fixed = c("cop:log_nu_m2" = log(3)), n_starts = 1,
                 control = list(split_threshold = dc_thr100))))
  dep <- dependence(ft, interval = "closed")
  expect_true(is.list(dep))
  rho <- unname(coef(ft, scale = "natural")[["cop:rho"]])
  lam <- 2 * stats::pt(-sqrt(6 * (1 - rho) / (1 + rho)), df = 6)
  # with nu fixed the tail dependence is a monotone function of cop:z_rho alone;
  # its interval is the mapped link-scale interval and stays in [0, 1]
  zr <- tanh(coef(ft)[["cop:z_rho"]] + c(-1, 1) * stats::qnorm(0.975) *
               sqrt(diag(vcov(ft))[["cop:z_rho"]]))
  cpt <- dep$copula
  expect_identical(cpt$quantity, c("theta", "tau", "lambda_L", "lambda_U"))
  expect_identical(cpt$ci.method, rep("transformed", 4L))
  expect_equal(c(cpt$conf.low[3L], cpt$conf.high[3L]),
               2 * stats::pt(-sqrt(6 * (1 - zr) / (1 + zr)), df = 6), tolerance = 1e-10)
  expect_equal(c(cpt$conf.low[2L], cpt$conf.high[2L]), (2 / pi) * asin(zr), tolerance = 1e-10)
  expect_true(all(cpt$conf.low[3:4] >= 0 & cpt$conf.high[3:4] <= 1))
  expect_true(all(cpt$conf.low < cpt$estimate & cpt$estimate < cpt$conf.high))
  txt <- paste(utils::capture.output(print(dep)), collapse = " ")
  # the result has a class whose print method shows the
  # tables and one line on the intervals, not the attributes
  expect_s3_class(dep, "panelai_dependence")
  out <- utils::capture.output(print(dep))
  expect_true(any(out == "$copula"))
  expect_false(any(grepl("attr(,\"", out, fixed = TRUE)))
  expect_false(any(grepl("mapped through it", out, fixed = TRUE)))
  expect_true(any(grepl("Confidence level 0.95", out, fixed = TRUE)))
  expect_identical(attr(dep, "level"), 0.95)
  expect_match(attr(dep, "ci_note"), "mapped through it", fixed = TRUE)
  hit <- vapply(dep, function(x) is.data.frame(x) && any(abs(x$estimate - lam) < 1e-8), NA)
  expect_true(any(hit))
})

test_that("Model C ridge policy: probit heckman refused unless opted in", {
  skip_on_cran()   # 3.2 s in CRAN mode
  d <- panel_dyncop_sim(N = 60, T = 3, margin = "probit", design = "heckman_exact", seed = 151)
  expect_error(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit", initial = "heckman")),
    "allow_heckman_probit")
  # the Gaussian and ordered-probit heckman paths are not refused
  dg <- panel_dyncop_sim(N = 60, T = 3, margin = "gaussian", design = "heckman_exact", seed = 152)
  fg <- suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, dg, id = "id", time = "time", margin = "gaussian", initial = "heckman",
                 n_starts = 1)))
  expect_s3_class(fg, "panelai_dyncopula")
  expect_false(isTRUE(fg$unreliable))
  do <- panel_dyncop_sim(N = 60, T = 3, margin = "oprobit", design = "heckman_exact", seed = 153)
  expect_no_error(suppressWarnings(suppressMessages(
    .dyncop_rules(.dyncop_prepare(.dyncop_model(panel_frame(y ~ x, do, "id", "time"), "oprobit",
                                                initial = "heckman", quiet = TRUE), "full"),
                  "full", .dyncop_control(list())))))
  # with the opt-in, an irregular fit is flagged even without a withheld
  # refit (one start, optimiser stopped after one iteration)
  cheap <- list(allow_heckman_probit = TRUE, maxit = 1L, outer_max = 1L, polish_max = 1L,
                heckman_restarts = FALSE, quad_check = FALSE)
  # a smaller panel on CRAN (the cost is the Hessian of the all-discrete three-wave
  # likelihood): N = 12 and three fixed nodes, the setting of the same test for the
  # two-category ordered probit (test-modelC-heckman-two-category.R; 1 s against 4.8 s at N = 20 and
  # 12.6 s at N = 60); the fit is in the same state there: irregular, no
  # withheld refit
  full <- dc_full()
  dp <- if (full) d else
    panel_dyncop_sim(N = 12, T = 3, margin = "probit", design = "heckman_exact", seed = 151)
  fp <- suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, dp, id = "id", time = "time", margin = "probit", initial = "heckman",
                 n_starts = 1L, nq = if (full) 5L else 3L, adaptive = full, control = cheap)))
  expect_false(fp$regular)
  expect_false(isTRUE(fp$boundary$withheld))
  expect_true(fp$unreliable)
})
