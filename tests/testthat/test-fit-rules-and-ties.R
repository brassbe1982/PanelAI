# Tests of:
#   the mirror start of the multistart of panel_dyncop() (a local maximum of
#   a bimodal likelihood had been certified: plm::Males, log wage,
#   initial = "heckman");
#   regressors constant in wave 1; quad_check() of a Model C fit; the
#   continuation of a run that fails R1 only; the reason of a rank refusal;
#   the mode search of the adaptive quadrature at a start inside the floored
#   region (a negative binomial count margin, a Poisson and Clayton example);
#   the warning on contributions at the floor in Models B, C and D;
#   an outcome among the regressors of another equation (recursive systems
#   under the opt-in of panel_mcopula(), cyclic systems refused, an outcome on
#   a right-hand side of panel_cfcop() refused);
#   the tie rule of Model D: the diagnostic of the tie override, the near-tie
#   rule, a regressor that is discrete or discrete within entities (the count
#   of the within variation does not depend on T_i), a deterministic within
#   variation without ties, the guard on ties in place of the sample size,
#   the refusal decided on the estimation sample and in the bootstrap;
#   delta intervals cut to the parameter space; dependence() of a fit with
#   the independence copula;
#   cases found by mutation testing.

pf_quiet <- function(expr) {
  w <- character(0)
  m <- character(0)
  v <- withCallingHandlers(expr,
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
    message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
  list(value = v, warnings = w, messages = m)
}
pf_free <- function(m) stats::setNames(rep(TRUE, nrow(m$layout)), m$layout$name)
pf_msg <- function(expr) tryCatch({
  force(expr)
  "no error"
}, error = function(e) conditionMessage(e))

# Eleven unequally spaced values (a regressor with eleven values whose
# differences within entities are many more than eleven)
pf_vals11 <- cumsum(c(0, 1, 1.3, 0.7, 1.9, 0.4, 1.1, 2.3, 0.9, 1.7, 0.6))

# Model D panels with an endogenous regressor that is discrete within
# entities; `Tv`: the number of periods of each entity.
# An entity level plus a switch of common size `cc` (a price common to a
# market plus a promotion)
pf_switch <- function(Tv, seed, cc = 1, L = 0) .mcop_with_seed(seed, {
  N <- length(Tv)
  dd <- data.frame(id = rep(seq_len(N), Tv), time = sequence(Tv))
  n <- nrow(dd)
  dd$z <- stats::rnorm(n)
  dd$q <- stats::rnorm(n)
  dd$x <- L + (stats::rnorm(N)[dd$id] + cc * as.numeric(stats::runif(n) < 0.5))
  dd$y1 <- 0.5 * dd$x + dd$z + stats::rnorm(n)
  dd
})
# An entity level plus the calendar (age, experience); gap = TRUE: each
# entity is observed in `Tv[i]` of eight waves
pf_trend <- function(Tv, seed, gap = FALSE) .mcop_with_seed(seed, {
  N <- length(Tv)
  tt <- unlist(lapply(Tv, function(k) if (gap) sort(sample.int(8L, k)) else seq_len(k)))
  dd <- data.frame(id = rep(seq_len(N), Tv), time = tt)
  n <- nrow(dd)
  dd$z <- stats::rnorm(n)
  dd$q <- stats::rnorm(n)
  dd$x <- stats::runif(N, 20, 60)[dd$id] + dd$time
  dd$y1 <- 0.05 * dd$x + dd$z + stats::rnorm(n)
  dd
})


# ---- the mirror start --------------------------------------------------------------------

test_that("Mirror start: the mirror point swaps the lag coefficient and the serial correlation", {
  fx <- dc_fix("gaussian", T = 5, N = 30, initial = "heckman",
               natural = list(lambda = 0.6, rho = -0.3, kappa = 1.5))
  m <- fx$m
  lay <- m$layout
  p <- fx$par$truth
  free <- pf_free(m)
  mp <- .dyncop_mirror_point(p, m, free)
  a <- .dyncop_natural(p, lay)
  b <- .dyncop_natural(mp, lay)
  f <- (1 + 0.3) / (1 - 0.6)
  expect_equal(b[["lag.y"]], -0.3)
  expect_equal(b[["cop:rho"]], 0.6)
  # (1 - rho) (c_i + b_i) and the variance of the innovation are kept
  expect_equal(b[["sd_b"]], a[["sd_b"]] * f)
  expect_equal(b[["(Intercept)"]], a[["(Intercept)"]] * f)
  expect_equal(b[["mean.x"]], a[["mean.x"]] * f)
  expect_equal(b[["sigma"]]^2 * (1 - 0.6^2), a[["sigma"]]^2 * (1 - 0.3^2))
  # the loading of wave 1 on the random effect, kappa sd_b, and the rest
  expect_equal(b[["w1:kappa"]] * b[["sd_b"]], a[["w1:kappa"]] * a[["sd_b"]])
  same <- c("x", grep("^w1:", lay$natural, value = TRUE))
  same <- setdiff(same, "w1:kappa")
  expect_equal(b[same], a[same])
  # the mirror of the mirror is the point
  expect_equal(.dyncop_mirror_point(mp, m, free), p, tolerance = 1e-10)
  # a fixed lag coefficient or copula parameter: no mirror start
  fr <- free
  fr[["lag.y"]] <- FALSE
  expect_null(.dyncop_mirror_point(p, m, fr))
  fr <- free
  fr[["cop:z_rho"]] <- FALSE
  expect_null(.dyncop_mirror_point(p, m, fr))
  # fixed coordinates are not moved
  fr <- free
  fr[["log_sd_b"]] <- FALSE
  expect_identical(.dyncop_mirror_point(p, m, fr)[["log_sd_b"]], p[["log_sd_b"]])
  # a point that is its own mirror
  q <- p
  q[["cop:z_rho"]] <- atanh(a[["lag.y"]])
  expect_null(.dyncop_mirror_point(q, m, free))
  # under initial = "wooldridge" the initial-condition coefficient is scaled too
  fw <- dc_fix("gaussian", T = 5, N = 30, natural = list(lambda = 0.5, rho = 0.2))
  mw <- .dyncop_mirror_point(fw$par$truth, fw$m, pf_free(fw$m))
  bw <- .dyncop_natural(mw, fw$m$layout)
  aw <- .dyncop_natural(fw$par$truth, fw$m$layout)
  expect_equal(c(bw[["lag.y"]], bw[["cop:rho"]]), c(0.2, 0.5))
  expect_equal(bw[["ic.y"]], aw[["ic.y"]] * (1 - 0.2) / (1 - 0.5))
})

test_that("Mirror start: where there is no mirror start", {
  # no closed form: other margins, the independence copula, a gap link, GAS
  for (mg in c("probit", "oprobit", "poisson")) {
    fx <- dc_fix(mg, T = 4, N = 20)
    expect_null(.dyncop_mirror_point(fx$par$truth, fx$m, pf_free(fx$m)), label = mg)
  }
  fx <- dc_fix("gaussian", "independence", T = 4, N = 20)
  expect_null(.dyncop_mirror_point(fx$par$truth, fx$m, pf_free(fx$m)))
  fx <- dc_fix("gaussian", T = 4, N = 20, gap_power = TRUE, gap = c(1, 2))
  expect_null(.dyncop_mirror_point(fx$par$truth, fx$m, pf_free(fx$m)))
  # a Clayton copula cannot take a negative dependence: no mirror of a
  # negative lag coefficient; a positive one has its mirror, with the theta
  # of the same normal-scores correlation
  fx <- dc_fix("gaussian", "clayton", T = 5, N = 20, natural = list(lambda = -0.3))
  expect_null(.dyncop_mirror_point(fx$par$truth, fx$m, pf_free(fx$m)))
  fx <- dc_fix("gaussian", "clayton", T = 5, N = 20, natural = list(lambda = 0.5, theta = 0.8))
  mp <- .dyncop_mirror_point(fx$par$truth, fx$m, pf_free(fx$m))
  b <- .dyncop_natural(mp, fx$m$layout)
  expect_equal(b[["lag.y"]], .dyncop_rho_ns("clayton", 0, 0.8))
  expect_equal(.dyncop_rho_ns("clayton", 0, b[["cop:theta"]]), 0.5, tolerance = 1e-8)
  # the Tobit margin: the coefficient of the level of the lagged outcome
  fx <- dc_fix("tobit", T = 4, N = 30, natural = list(rho = 0.4))
  mp <- .dyncop_mirror_point(fx$par$truth, fx$m, pf_free(fx$m))
  b <- .dyncop_natural(mp, fx$m$layout)
  a <- .dyncop_natural(fx$par$truth, fx$m$layout)
  expect_equal(c(b[["lag.y"]], b[["cop:rho"]]), c(0.4, a[["lag.y"]]))
  expect_identical(mp[["lag.I(y>0)"]], fx$par$truth[["lag.I(y>0)"]])
})

test_that("Mirror start: the mirror point under split = 'total'", {
  # with r2: the swap in the coordinates (sd_b, sigma, rho) implied by the total form
  # (closed-form map of .dyncop_total_map())
  ff <- dc_fix("gaussian", T = 5, N = 30, natural = list(lambda = 0.6, rho = -0.3))
  ft <- dc_fix("gaussian", T = 5, N = 30, split = "total",
               natural = list(lambda = 0.6, rho = -0.3))
  expect_true("cop:z_r2" %in% ft$m$layout$name)
  mt <- .dyncop_mirror_point(ft$par$truth, ft$m, pf_free(ft$m))
  mf <- .dyncop_mirror_point(ff$par$truth, ff$m, pf_free(ff$m))
  bt <- .dyncop_natural(mt, ft$m$layout)
  bf <- .dyncop_natural(mf, ff$m$layout)
  sp <- .dyncop_split_from_r(bt[["r1"]], bt[["r2"]], bt[["s"]]^2)
  expect_equal(unname(sp[["rho"]]), bf[["cop:rho"]], tolerance = 1e-8)
  expect_equal(sqrt(unname(sp[["sigma_b2"]])), bf[["sd_b"]], tolerance = 1e-8)
  expect_equal(sqrt(unname(sp[["sigma2"]])), bf[["sigma"]], tolerance = 1e-8)
  expect_equal(bt[["lag.y"]], bf[["lag.y"]])
  # without r2 (three waves): (lambda + 2 r1, -r1)
  f3 <- dc_fix("gaussian", T = 3, N = 30, split = "total")
  expect_false("cop:z_r2" %in% f3$m$layout$name)
  a <- .dyncop_natural(f3$par$truth, f3$m$layout)
  b <- .dyncop_natural(.dyncop_mirror_point(f3$par$truth, f3$m, pf_free(f3$m)), f3$m$layout)
  expect_equal(b[["r1"]], -a[["r1"]])
  expect_equal(b[["lag.y"]], a[["lag.y"]] + 2 * a[["r1"]])
  expect_equal(b[["s"]], a[["s"]])
})

test_that("Mirror start: the table of the distinct regular maxima", {
  fx <- dc_fix("gaussian", T = 4, N = 20)
  m <- fx$m
  free <- pf_free(m)
  p <- fx$par$truth
  run <- function(par, ll, reg = TRUE, label = "r")
    list(par = par, loglik = ll, reg = list(regular = reg), label = label)
  p2 <- p
  p2[["cop:z_rho"]] <- p[["cop:z_rho"]] + 0.5
  p3 <- p
  p3[["cop:z_rho"]] <- p[["cop:z_rho"]] + 1e-4
  mx <- .dyncop_maxima(list(run(p, -100, label = "a"), run(p2, -103, label = "b"),
                            run(p3, -100 - 1e-7, label = "c"), run(p2, -90, FALSE, "d")),
                       m, free)
  # an irregular run is no maximum; runs at the same point are one maximum
  expect_identical(mx$run, c("a", "b"))
  expect_identical(mx$n_runs, c(2L, 1L))
  expect_equal(mx$below, c(0, 3))
  expect_true(all(c("loglik", "lag.y", "sigma", "sd_b", "cop:rho") %in% names(mx)))
  expect_equal(mx[["cop:rho"]], tanh(c(p[["cop:z_rho"]], p2[["cop:z_rho"]])))
  expect_null(.dyncop_maxima(list(run(p, -100, FALSE)), m, free))
  expect_identical(nrow(.dyncop_maxima(list(run(p, -100)), m, free)), 1L)
  # either condition makes two runs the same maximum. The same
  # log-likelihood at distant points is one row (maxima with equal
  # likelihood are the business of .mcop_select()), ...
  m1 <- .dyncop_maxima(list(run(p, -100, label = "a"), run(p2, -100 - 5e-4, label = "b")), m, free)
  expect_identical(m1$run, "a")
  expect_identical(m1$n_runs, 2L)
  # ... and so are log-likelihoods apart at the same point (two quadrature
  # states of one maximum)
  m2 <- .dyncop_maxima(list(run(p, -100, label = "a"), run(p3, -100.5, label = "c")), m, free)
  expect_identical(m2$run, "a")
  expect_identical(m2$n_runs, 2L)
  # both apart: two maxima, at any order of the runs
  m3 <- .dyncop_maxima(list(run(p2, -100.5, label = "b"), run(p, -100, label = "a")), m, free)
  expect_identical(m3$run, c("a", "b"))
  expect_equal(m3$below, c(0, 0.5))
})

# A small panel whose Heckman-type likelihood has two regular maxima: one
# stationary chain (the wave-1 equation is then a reduced form), a weak
# regressor and a small random effect, so that little but wave 1 tells the
# lag coefficient from the serial correlation.
pf_two_modes <- function(seed) {
  tr <- panel_dyncop_truth("gaussian", "gaussian", design = "stationary",
                           natural = list(lambda = 0.6, rho = -0.3, beta = 0.05, sd_b = 0.3))
  panel_dyncop_sim(N = 60, T = 6, truth = tr, seed = seed)
}

test_that("Mirror start: a simulated panel with two regular maxima (fast)", {
  skip_on_cran()   # 4.4 s in CRAN mode
  # the two maxima are a property of the data, but which run ends at
  # which one depends on the path of the optimiser (BLAS, compiler). The test
  # therefore asks for at least two maxima and reads them from fit$maxima,
  # never from the label or the position of a run; the property that matters,
  # a run from the mirror point of a lower maximum reaches the higher one, is
  # tested from whichever run ended at the lower one.
  d <- pf_two_modes(3)
  q <- pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                             initial = "heckman", nq = 7,
                             control = list(quad_check = FALSE)))
  fit <- q$value
  expect_true(fit$regular)
  expect_true("mirror" %in% fit$runs$run)
  expect_gte(fit$flags$n_maxima, 2L)
  expect_true(fit$flags$multiple_maxima)
  mx <- fit$maxima
  expect_identical(nrow(mx), fit$flags$n_maxima)
  expect_equal(mx$loglik[1L], fit$loglik, tolerance = 1e-8)
  expect_identical(mx$loglik, sort(mx$loglik, decreasing = TRUE))
  expect_equal(mx$below, mx$loglik[1L] - mx$loglik)
  expect_gt(mx$below[2L], 1e-3)
  # the first two maxima have the lag coefficient and the serial correlation
  # in opposite order, as the common-factor structure says
  expect_lt((mx[["lag.y"]][1L] - mx[["cop:rho"]][1L]) * (mx[["lag.y"]][2L] - mx[["cop:rho"]][2L]), 0)
  expect_true(any(grepl("regular local maxima of the likelihood were found", fit$notes,
                        fixed = TRUE)))
  expect_true(any(grepl("the multistart selected the highest", fit$notes, fixed = TRUE)))
  # the warning follows the distance of the second maximum (here 2.1, within
  # the 95% likelihood region; the value is not asserted)
  close <- mx$below[2L] <= 0.5 * stats::qchisq(0.95, 2)
  expect_identical(any(grepl("hardly choose between them", q$warnings, fixed = TRUE)), close)
  expect_output(print(fit), "Local maxima: [0-9]+ regular maxima")
  # the point of the fix: from the mirror point of the LOWER maximum a run
  # reaches the higher one (the multistart of plm::Males ended in the lower)
  m <- fit$dyn
  lay <- m$layout
  runs <- fit$runs
  lower <- which(runs$regular & abs(runs$loglik - mx$loglik[2L]) < 1e-3)[1L]
  p_low <- stats::setNames(fit$runs_par[lower, ] * fit$scale, lay$name)
  mp <- .dyncop_mirror_point(p_low, m, fit$free)
  expect_false(is.null(mp))
  r <- .dyncop_run(m, mp, fit$free, fit$control, "from the mirror of the lower maximum")
  expect_true(isTRUE(.dyncop_regular(r$par, r$grad[fit$free], r$H, m, fit$free, .mcop_R1(r),
                                     fit$control$thr)$regular))
  expect_gt(r$loglik, mx$loglik[2L] + 1e-3)
  expect_equal(r$loglik, fit$loglik, tolerance = 1e-5)
  expect_lt(max(abs(r$par - fit$par_internal)), 1e-2)
  # control$mirror_start = FALSE: the runs of the starts only, as before
  expect_true(.dyncop_control(list())$mirror_start)
  expect_false(.dyncop_control(list(mirror_start = FALSE))$mirror_start)
})

test_that("Mirror start: two maxima far apart give a note and no warning; mirror_start = FALSE", {
  skip_on_cran()
  d <- pf_two_modes(5)
  ctl <- list(quad_check = FALSE)
  q <- pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                             initial = "heckman", nq = 7, control = ctl))
  fit <- q$value
  expect_identical(fit$flags$n_maxima, 2L)
  expect_gt(fit$maxima$below[2L], 0.5 * stats::qchisq(0.95, 2))
  expect_true(any(grepl("2 regular local maxima", fit$notes, fixed = TRUE)))
  expect_false(any(grepl("local maxima", q$warnings, fixed = TRUE)))
  q0 <- pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                              initial = "heckman", nq = 7,
                              control = c(ctl, list(mirror_start = FALSE))))
  f0 <- q0$value
  expect_false("mirror" %in% f0$runs$run)
  expect_lte(f0$loglik, fit$loglik + 1e-6)
  # a well-specified panel has one maximum: the mirror run comes back to it
  dw <- panel_dyncop_sim(N = 150, T = 5, margin = "gaussian", seed = 3)
  fw <- pf_quiet(panel_dyncop(y ~ x, dw, id = "id", time = "time", margin = "gaussian",
                              control = c(ctl, list(split_threshold = dc_thr100))))$value
  expect_true("mirror" %in% fw$runs$run)
  expect_identical(fw$flags$n_maxima, 1L)
  expect_false(fw$flags$multiple_maxima)
  expect_identical(nrow(fw$maxima), 1L)
  expect_false(any(grepl("local maxima", fw$notes, fixed = TRUE)))
})

test_that("Mirror start: plm::Males, log wage, initial = 'heckman': the global maximum is found", {
  skip_on_cran()
  skip_if_not_installed("plm")
  # the data as in the reference computation: eight waves,
  # the time-varying variables in deviation from their year means
  e <- new.env()
  utils::data("Males", package = "plm", envir = e)
  d <- e$Males
  d <- d[order(d$nr, d$year), ]
  d$id <- d$nr
  d$wave <- d$year - 1979L
  d$union_b <- as.integer(d$union == "yes")
  d$lwage <- d$wage
  d$married_b <- as.integer(d$married == "yes")
  d$black <- as.integer(d$ethn == "black")
  d$hisp <- as.integer(d$ethn == "hisp")
  d$exper2 <- d$exper^2 / 100
  for (v in c("lwage", "union_b", "married_b", "exper2")) d[[v]] <- d[[v]] - stats::ave(d[[v]], d$year)
  f <- lwage ~ union_b + married_b + exper2 + school + black + hisp
  q <- pf_quiet(panel_dyncop(f, d, id = "id", time = "wave", margin = "gaussian",
                             copula = "gaussian", initial = "heckman", seed = 20261206L))
  fit <- q$value
  nt <- coef(fit, scale = "natural")
  # the global maximum of the reference computation, -2019.6999 at lag -0.325, rho 0.658
  expect_true(fit$regular)
  expect_equal(fit$loglik, -2019.6999, tolerance = 1e-6)
  expect_equal(coef(fit)[["lag.lwage"]], -0.3250, tolerance = 2e-3)
  expect_equal(nt[["cop:rho"]], 0.6579, tolerance = 2e-3)
  # the eight default starts end at the local maximum that
  # an earlier version reported, -2052.8504 at lag 0.560, rho -0.308
  st <- fit$runs[grepl("^start", fit$runs$run), ]
  expect_identical(nrow(st), 8L)
  expect_true(all(abs(st$loglik + 2052.8504) < 1e-3))
  expect_equal(fit$runs$loglik[fit$runs$run == "mirror"], -2019.6999, tolerance = 1e-6)
  expect_true(fit$flags$multiple_maxima)
  expect_identical(fit$flags$n_maxima, 2L)
  expect_equal(fit$maxima$loglik, c(-2019.6999, -2052.8504), tolerance = 1e-6)
  expect_equal(fit$maxima[["lag.lwage"]], c(-0.3250, 0.5599), tolerance = 2e-3)
  expect_equal(fit$maxima[["cop:rho"]], c(0.6579, -0.3078), tolerance = 2e-3)
  expect_identical(fit$maxima$n_runs, c(1L, 8L))
  expect_true(any(grepl("2 regular local maxima", fit$notes, fixed = TRUE)))
  expect_false(any(grepl("local maxima", q$warnings, fixed = TRUE)))   # 33 apart
  message(sprintf(paste0("Summary: panel_dyncop(), plm::Males heckman: loglik %.4f, lag %.4f, rho %.4f; second ",
                         "maximum %.4f (lag %.4f, rho %.4f)"), fit$loglik,
                  coef(fit)[["lag.lwage"]], nt[["cop:rho"]], fit$maxima$loglik[2L],
                  fit$maxima[["lag.lwage"]][2L], fit$maxima[["cop:rho"]][2L]))
  # the Wooldridge likelihood of the same data has one maximum
  fw <- pf_quiet(panel_dyncop(f, d, id = "id", time = "wave", margin = "gaussian",
                              copula = "gaussian", seed = 20261206L))$value
  expect_equal(fw$loglik, -1604.0772, tolerance = 1e-6)
  expect_equal(coef(fw)[["lag.lwage"]], 0.2386, tolerance = 2e-3)
  expect_identical(fw$flags$n_maxima, 1L)
  expect_false(fw$flags$multiple_maxima)
})

# ---- regressors that do not vary in wave 1 ----------------------------------------------

test_that("Wave-1 index: a regressor constant in wave 1 is left out of the wave-1 index (heckman)", {
  d <- panel_dyncop_sim(N = 60, T = 4, margin = "gaussian", design = "heckman_exact", seed = 1)
  d$t2 <- as.integer(d$time == 2)
  d$t3 <- as.integer(d$time == 3)
  d$t4 <- as.integer(d$time == 4)
  d$trend <- d$time
  mk <- function(f, initial = "heckman", ...)
    .dyncop_model(panel_frame(f, d, "id", "time"), "gaussian", initial = initial, nq = 5L, ...)
  # a period dummy, two of them, a trend: accepted, with a note and a message
  for (v in list("t3", "t2", c("t3", "t4"), "trend")) {
    f <- stats::reformulate(c("x", v), "y")
    expect_message(m <- mk(f), "left out of the wave-1 index", label = paste(v, collapse = "+"))
    expect_false(any(v %in% colnames(m$W1)))
    expect_true(all(c("(Intercept)", "x") %in% colnames(m$W1)))
    expect_true(all(v %in% colnames(m$W)))
    expect_true(any(grepl("^Wave-1 index: .*the index of the later waves keeps", m$notes)))
    expect_null(m$rank_error)
    # the wave-1 index has full rank
    w1 <- m$W1raw[m$is_w1, , drop = FALSE]
    expect_identical(qr(w1)$rank, ncol(w1))
  }
  # without such a regressor nothing changes (no note, the same columns)
  m0 <- mk(y ~ x, quiet = TRUE)
  expect_identical(colnames(m0$W1), c("(Intercept)", "x", "mean.x"))
  expect_false(any(grepl("Wave-1 index", m0$notes)))
  # the full set of later-wave dummies next to the intercept is a genuine
  # collinearity in the modelled periods: refused under both treatments
  expect_error(mk(y ~ x + t2 + t3 + t4, quiet = TRUE), "collinear in the modelled periods")
  expect_error(mk(y ~ x + t2 + t3 + t4, initial = "wooldridge", quiet = TRUE),
               "collinear in the modelled periods")
  # a regressor collinear with another in wave 1 only (x and its interaction
  # with the trend) is dropped there too
  d$xt <- d$x * d$time
  expect_message(mx <- mk(y ~ x + xt), "xt does not vary in wave 1 \\(or is collinear")
  expect_false("xt" %in% colnames(mx$W1))
  # the ordered probit keeps its own wave-1 constant
  do <- panel_dyncop_sim(N = 60, T = 3, margin = "oprobit", design = "heckman_exact", seed = 2)
  do$t3 <- as.integer(do$time == 3)
  mo <- suppressMessages(.dyncop_model(panel_frame(y ~ x + t3, do, "id", "time"), "oprobit",
                                       initial = "heckman", nq = 5L))
  expect_identical(colnames(mo$W1)[1:2], c("(Intercept)", "x"))
  expect_false("t3" %in% colnames(mo$W1))
})

test_that("Wave-1 index: the fit with a period dummy; the wave-1 value of the dummy does not matter", {
  # CRAN time: two fits, 8 s; the test of the model above checks the rule on CRAN
  skip_on_cran()
  d <- panel_dyncop_sim(N = 80, T = 4, margin = "gaussian", design = "heckman_exact", seed = 1)
  d$t3 <- as.integer(d$time == 3)
  # the same regressor with another constant value in wave 1: the wave-1
  # constant absorbs it, so the model, the maximum and the later index are
  # the same
  d$t3b <- d$t3 + 5 * (d$time == 1)
  ctl <- list(quad_check = FALSE, mirror_start = FALSE)
  fa <- pf_quiet(panel_dyncop(y ~ x + t3, d, id = "id", time = "time", margin = "gaussian",
                              initial = "heckman", nq = 7, control = ctl))
  fb <- pf_quiet(panel_dyncop(y ~ x + t3b, d, id = "id", time = "time", margin = "gaussian",
                              initial = "heckman", nq = 7, control = ctl))
  expect_true(any(grepl("t3 does not vary in wave 1", fa$messages, fixed = TRUE)))
  a <- fa$value
  b <- fb$value
  expect_true(a$regular)
  expect_true("t3" %in% names(coef(a)))
  expect_false("w1:t3" %in% names(coef(a)))
  expect_true(any(grepl("Wave-1 index: t3 does not vary", a$notes, fixed = TRUE)))
  expect_equal(b$loglik, a$loglik, tolerance = 1e-7)
  ca <- coef(a)
  cb <- coef(b)
  names(cb) <- sub("t3b", "t3", names(cb), fixed = TRUE)
  expect_equal(cb[names(ca)], ca, tolerance = 1e-4)
  # the Wooldridge fit of the same formula was always accepted
  expect_no_error(suppressMessages(.dyncop_model(panel_frame(y ~ x + t3, d, "id", "time"),
                                                 "gaussian", nq = 5L)))
})

# ---- the reason of a rank refusal --------------------------------------------------------

test_that("Rank refusal: an outcome coded 1, 3 with the default lag names the empty category", {
  d <- panel_dyncop_sim(N = 40, T = 3, margin = "probit", seed = 3)
  d$y <- 1 + 2 * d$y
  for (ini in c("wooldridge", "heckman")) {
    e <- tryCatch(.dyncop_model(panel_frame(y ~ x, d, "id", "time"), "oprobit", initial = ini,
                                nq = 5L, quiet = TRUE), error = function(e) conditionMessage(e))
    expect_match(e, "zero in every modelled period", fixed = TRUE, label = ini)
    expect_match(e, "lag.y2", fixed = TRUE, label = ini)
    expect_match(e, "lag = \"linear\"", fixed = TRUE, label = ini)
    expect_false(grepl("two waves per entity", e, fixed = TRUE), label = ini)
  }
  # the two-wave message is kept for its case
  d2 <- panel_dyncop_sim(N = 40, T = 2, margin = "probit", seed = 3)
  expect_error(.dyncop_model(panel_frame(y ~ x, d2, "id", "time"), "probit", nq = 5L,
                             quiet = TRUE), "two waves per entity only lambda + xi_1 is identified", fixed = TRUE)
  # and the linear lag fits the coding 1, 3
  expect_no_error(.dyncop_model(panel_frame(y ~ x, d, "id", "time"), "oprobit", lag = "linear",
                                nq = 5L, quiet = TRUE))
})

# ---- quad_check() of a Model C fit -------------------------------------------------------

pf_p2_fit <- function() {
  d <- panel_dyncop_sim(N = 100, T = 4, margin = "gaussian", seed = 4)
  pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                        n_starts = 1L, control = list(mirror_start = FALSE,
                                       split_threshold = dc_thr100)))$value
}

test_that("quad_check() of a Model C fit without a refit", {
  fit <- pf_p2_fit()
  expect_true(fit$regular)
  q <- quad_check(fit)
  expect_identical(names(q), c("nq", "loglik", "delta"))
  expect_identical(q$nq, c(11L, 23L))
  expect_equal(q$loglik[1L], fit$loglik)
  expect_equal(abs(q$delta[2L]), fit$quad$delta_loglik, tolerance = 1e-6)
  expect_null(attr(q, "max_change"))
  expect_identical(quad_check(fit, refit = FALSE), q)
  expect_identical(quad_check(fit, nq = 15L)$nq, c(11L, 15L))
  expect_error(quad_check(fit, refit = NA), "NULL, TRUE or FALSE")
  expect_error(quad_check(fit, refit = "yes"), "NULL, TRUE or FALSE")
  expect_error(quad_check(fit, nq = 0L), "positive integer")
  # Model B is always refitted
  expect_error(quad_check(fit_gp()$fit, refit = FALSE), "Model C fit")
})

test_that("quad_check(refit = TRUE) of a Model C fit", {
  skip_on_cran()   # the refits
  fit <- pf_p2_fit()
  q <- quad_check(fit)
  r <- quad_check(fit, refit = TRUE)
  expect_identical(names(r), c("parameter", "estimate", "refit", "change_se"))
  expect_identical(r$parameter, names(coef(fit)))
  expect_equal(r$estimate, unname(coef(fit)))
  expect_identical(attr(r, "nq"), 23L)
  expect_true(is.finite(attr(r, "max_change")))
  expect_lt(attr(r, "max_change"), 0.05)
  expect_equal(attr(r, "max_change"), max(abs(r$change_se[fit$free])))
  expect_equal(unname(attr(r, "loglik")[["refit"]]), q$loglik[2L], tolerance = 1e-5)
  expect_identical(attr(quad_check(fit, nq = 15L, refit = TRUE), "nq"), 15L)
  # mutation test: the refit is made with the NEW number of nodes. In the
  # fit above the two rules agree to 1e-6, so a refit with the nodes of the
  # fit could not be told from the right one. A Poisson fit with three nodes:
  # the log-likelihood moves by 0.31 with seven nodes (measured), and the
  # refit, which starts at the estimate, cannot end below the seven-node
  # log-likelihood there, nor far above it (measured: 0.003 above)
  dc <- panel_dyncop_sim(N = 80, T = 3, margin = "poisson", copula = "independence", seed = 2)
  f3 <- pf_quiet(panel_dyncop(y ~ x, dc, id = "id", time = "time", margin = "poisson",
                              copula = "independence", n_starts = 1L, nq = 3L,
                              control = list(quad_check = FALSE)))$value
  q3 <- quad_check(f3)
  expect_identical(q3$nq, c(3L, 7L))
  expect_gt(abs(q3$delta[2L]), 0.05)
  r3 <- pf_quiet(quad_check(f3, refit = TRUE))$value
  expect_identical(attr(r3, "nq"), 7L)
  l3 <- attr(r3, "loglik")
  expect_equal(l3[["fit"]], f3$loglik)
  expect_gte(l3[["refit"]], q3$loglik[2L] - 1e-6)
  expect_lt(l3[["refit"]] - q3$loglik[2L], 0.5 * abs(q3$delta[2L]))
  expect_gt(abs(l3[["refit"]] - f3$loglik), 0.5 * abs(q3$delta[2L]))
})

# ---- a run that fails R1 only is continued -----------------------------------------------

test_that("Continued run: a run that ends at its iteration limit near the maximum is continued", {
  skip_on_cran()   # 3.0 s in CRAN mode
  d <- panel_dyncop_sim(N = 120, T = 4, margin = "gaussian", seed = 6)
  ref <- pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                               n_starts = 1L, control = list(mirror_start = FALSE,
                                            split_threshold = dc_thr100)))$value
  expect_true(ref$regular)
  # two BFGS iterations: the optimiser reports no convergence; the Newton
  # polish reaches the maximum, and the run is continued from there
  q <- pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                             n_starts = 1L, control = list(maxit = 2L, mirror_start = FALSE,
                                            split_threshold = dc_thr100)))
  fit <- q$value
  r <- fit$runs
  expect_identical(r$run, c("start1", "start1+"))
  expect_false(r$R1[1L])
  expect_true(all(c(r$R2[1L], r$R3[1L], r$R4[1L])))
  expect_match(r$boundary[1L], "R1: no convergence", fixed = TRUE)
  expect_true(r$regular[2L])
  expect_true(fit$regular)
  expect_false(fit$flags$no_regular)
  expect_false(any(grepl("no regular maximum", q$warnings, fixed = TRUE)))
  expect_true(any(grepl("continued from there (run start1+)", fit$notes, fixed = TRUE)))
  expect_equal(fit$loglik, ref$loglik, tolerance = 1e-6)
  expect_equal(coef(fit), coef(ref), tolerance = 1e-4)
  expect_true(all(is.finite(sqrt(diag(vcov(fit))))))
  # mutation test: a run that fails R1 AND another condition is not
  # continued. Two BFGS iterations without the Newton polish end far from the
  # maximum (R2: the score is not small); the fit has that one run and no
  # regular maximum
  q0 <- pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                              n_starts = 1L,
                              control = list(maxit = 2L, polish_max = 0L, mirror_start = FALSE,
                                            split_threshold = dc_thr100)))
  r0 <- q0$value$runs
  expect_identical(r0$run, "start1")
  expect_false(r0$R1)
  expect_false(r0$R2)
  expect_false(q0$value$regular)
  expect_true(q0$value$flags$no_regular)
  expect_false(any(grepl("continued from there", q0$value$notes, fixed = TRUE)))
  expect_true(any(grepl("no regular maximum", q0$warnings, fixed = TRUE)))
})

test_that("Continued run: plm::Males, union membership 1984-87 without a serial copula, two starts", {
  skip_on_cran()
  skip_if_not_installed("plm")
  e <- new.env()
  utils::data("Males", package = "plm", envir = e)
  m <- e$Males
  m <- m[order(m$nr, m$year), ]
  m$union_b <- as.integer(m$union == "yes")
  m$married_b <- as.integer(m$married == "yes")
  m$black <- as.integer(m$ethn == "black")
  m$hisp <- as.integer(m$ethn == "hisp")
  m$exper2 <- m$exper^2 / 100
  m$y1986 <- as.integer(m$year == 1986)
  m$y1987 <- as.integer(m$year == 1987)
  dw <- m[m$year %in% 1984:1987, ]
  dw$wave <- dw$year - 1983L
  q <- pf_quiet(panel_dyncop(union_b ~ married_b + exper2 + y1986 + y1987 + school + black + hisp,
                             dw, id = "nr", time = "wave", margin = "probit",
                             copula = "independence", n_starts = 2L, seed = 20261206L))
  fit <- q$value
  # an earlier version: "no regular maximum found (R1: no convergence)" at this point
  expect_true(fit$regular)
  expect_equal(fit$loglik, -500.3926, tolerance = 1e-6)
  expect_equal(coef(fit)[["lag.union_b"]], 0.8063, tolerance = 1e-3)
  expect_false(any(grepl("no regular maximum", q$warnings, fixed = TRUE)))
})

# ---- an outcome among the regressors of another equation ---------------------------------

test_that("Recursive systems: an outcome as a regressor of another equation is detected", {
  d <- panel_mcopula_sim(N = 40, T = 3, margins = c("probit", "gaussian"), seed = 6)
  fs <- function(f) panel_frame(f, d, "id", "time", multivariate = TRUE)
  fl <- list(y1 ~ x1 + x2, y2 ~ y1 + x1 + x2)
  r <- .mcop_recursive(fs(cbind(y1, y2) ~ x1 + x2 + y1), fl, 2L)
  expect_identical(r$pairs, "`y1` in the equation of `y2`")
  expect_length(r$own, 0L)
  r0 <- .mcop_recursive(fs(cbind(y1, y2) ~ x1 + x2), NULL, 2L)
  expect_length(r0$pairs, 0L)
  expect_length(r0$own, 0L)
  expect_length(.mcop_recursive(fs(cbind(y1, y2) ~ x1 + x2), list(y1 ~ x1, y2 ~ x2), 2L)$pairs, 0L)
  # one formula for the two outcomes with an outcome on the right
  r2 <- .mcop_recursive(fs(cbind(y1, y2) ~ x1 + y1), NULL, 2L)
  expect_identical(r2$own, "y1")
  expect_identical(r2$pairs, "`y1` in the equation of `y2`")
  # a transformation of an outcome counts
  r3 <- .mcop_recursive(fs(cbind(y1, y2) ~ x1 + x2), list(y1 ~ x1, y2 ~ I(y1^2) + x1), 2L)
  expect_identical(r3$pairs, "`y1` in the equation of `y2`")
  # the refusal: under IFM or
  # the Mundlak device always; under method = "ml" with cre = "none" unless
  # control$allow_recursive = TRUE
  w <- .mcop_recursive_refusal(r$pairs, "ifm", "mundlak", FALSE)
  expect_match(w, "recursive (triangular) system", fixed = TRUE)
  expect_match(w, "It is refused here", fixed = TRUE)
  expect_match(w, "method = \"ifm\" estimates the margin", fixed = TRUE)
  expect_match(w, "cre = \"mundlak\" adds the entity mean", fixed = TRUE)
  expect_match(w, "allow_recursive = TRUE", fixed = TRUE)
  # the opt-in does not lift the refusal of IFM or of the Mundlak device
  for (a in list(c("ifm", "mundlak"), c("ifm", "none"), c("ml", "mundlak")))
    expect_false(is.null(.mcop_recursive_refusal(r$pairs, a[1L], a[2L], TRUE)),
                 label = paste(a, collapse = ", "))
  expect_false(grepl("mundlak\" adds", .mcop_recursive_refusal(r$pairs, "ifm", "none", TRUE)))
  expect_false(grepl("ifm\" estimates", .mcop_recursive_refusal(r$pairs, "ml", "mundlak", TRUE)))
  w2 <- .mcop_recursive_refusal(r$pairs, "ml", "none", FALSE)
  expect_match(w2, "allow_recursive = TRUE", fixed = TRUE)
  expect_false(grepl("It is refused here", w2, fixed = TRUE))
  expect_null(.mcop_recursive_refusal(r$pairs, "ml", "none", TRUE))
  expect_false(.mcop_control(list())$allow_recursive)
  ww <- .mcop_recursive_warning(r$pairs)
  expect_match(ww, "recursive (triangular) system", fixed = TRUE)
  expect_match(ww, "`y1` in the equation of `y2`", fixed = TRUE)
  expect_match(ww, "control$allow_recursive = TRUE", fixed = TRUE)
  # the warning says what the fit is (the full-information likelihood
  # of the triangular system, with that outcome endogenous), what identifies
  # it, and that it is not validated; it does not say not to read the fit as a
  # model with an endogenous regressor
  expect_match(ww, "full-information maximum likelihood of this recursive (triangular) system",
               fixed = TRUE)
  expect_match(ww, "that outcome is endogenous in the equation it enters", fixed = TRUE)
  expect_match(ww, "identified by an exclusion restriction", fixed = TRUE)
  # the functional form identifies when the outcome on the right-hand
  # side is discrete, not when only the other outcome is
  expect_match(ww, paste0("(when that outcome is discrete, the functional form can stand in ",
                          "for it, not when only the other outcome is discrete; with ",
                          "neither, the model is not identified)"), fixed = TRUE)
  expect_false(grepl("with discrete margins", ww, fixed = TRUE))
  expect_match(ww, "standard errors and estimands have not been validated", fixed = TRUE)
  expect_match(ww, "ape(), joint_prob() and dependence() ignore the recursion", fixed = TRUE)
  expect_false(grepl("Do not read the fit", ww, fixed = TRUE))
  # the fitter stops before any estimation: by default (IFM, Mundlak), ...
  fl2 <- list(y1 ~ x1 + x2, y2 ~ y1 + x1 + x2)
  rf <- function(...) panel_mcopula(fl2, d, id = "id", time = "time",
                                    margins = c("probit", "gaussian"), ...)
  expect_error(rf(), "It is refused here: method = \"ifm\"")
  expect_error(rf(control = list(allow_recursive = TRUE)), "recursive (triangular) system",
               fixed = TRUE)
  expect_error(rf(method = "ml", control = list(allow_recursive = TRUE)), "cre = \"mundlak\" adds")
  expect_error(rf(cre = "none", control = list(allow_recursive = TRUE)), "method = \"ifm\" estimates")
  # ... and under ML without the Mundlak device unless the user opts in
  e <- tryCatch(rf(method = "ml", cre = "none"), error = function(e) conditionMessage(e))
  expect_match(e, "control = list(allow_recursive = TRUE)", fixed = TRUE)
  expect_false(grepl("It is refused here", e, fixed = TRUE))
  # an outcome among its own regressors is refused before any fit
  expect_error(panel_mcopula(cbind(y1, y2) ~ x1 + y2, d, id = "id", time = "time",
                             margins = c("probit", "gaussian")), "its own equation")
})

test_that("Recursive systems: a cyclic (simultaneous) system is refused, with or without the opt-in", {
  # The opt-in is for triangular systems. With y1 in the equation of y2 and
  # y2 in that of y1 the product of the copula density and the margins is
  # not a likelihood (the Jacobian is missing); the opt-in fitted it and
  # called it triangular (Gaussian margins: "log-likelihood" +9001.6, both
  # correlations at -1)
  d <- panel_mcopula_sim(N = 40, T = 3, margins = c("gaussian", "gaussian", "gaussian"), seed = 6)
  fs <- function(f) panel_frame(f, d, "id", "time", multivariate = TRUE)
  f2 <- fs(cbind(y1, y2) ~ x1 + x2)
  f3 <- fs(cbind(y1, y2, y3) ~ x1 + x2)
  cyc <- function(fr, fl) .mcop_recursive(fr, fl, length(fl))$cycle
  # a cycle of two, and of three (no pair of equations is mutual there)
  c2 <- list(y1 ~ y2 + x1, y2 ~ y1 + x2)
  expect_identical(cyc(f2, c2), c("y1", "y2"))
  c3 <- list(y1 ~ y3 + x1, y2 ~ y1 + x2, y3 ~ y2 + x1)
  expect_identical(cyc(f3, c3), c("y1", "y2", "y3"))
  # triangular systems have none: one outcome, a chain, the full triangle
  expect_length(cyc(f2, list(y1 ~ x1, y2 ~ y1 + x2)), 0L)
  expect_length(cyc(f3, list(y1 ~ x1, y2 ~ y1 + x2, y3 ~ y2 + x1)), 0L)
  expect_length(cyc(f3, list(y1 ~ x1, y2 ~ y1 + x2, y3 ~ y2 + y1 + x1)), 0L)
  expect_length(cyc(f3, list(y1 ~ y2 + y3 + x1, y2 ~ x2, y3 ~ y2 + x1)), 0L)
  expect_length(cyc(f2, NULL), 0L)
  # the outcomes of the cycle only: y3 depends on the cycle, or feeds it
  expect_identical(cyc(f3, list(y1 ~ y2 + x1, y2 ~ y1 + x2, y3 ~ y2 + y1 + x1)), c("y1", "y2"))
  expect_identical(cyc(f3, list(y1 ~ y3 + x1, y2 ~ y1 + x2, y3 ~ y1 + x1)), c("y1", "y3"))
  expect_identical(cyc(f3, list(y1 ~ x1, y2 ~ y3 + y1 + x2, y3 ~ y2 + x1)), c("y2", "y3"))
  # the pairs are still listed, and the message names the cycle and the cause
  r <- .mcop_recursive(f2, c2, 2L)
  expect_length(r$own, 0L)
  expect_identical(r$pairs, c("`y2` in the equation of `y1`", "`y1` in the equation of `y2`"))
  m <- .mcop_cyclic_refusal(r)
  expect_match(m, "the outcomes `y1`, `y2` are regressors of each other's equations", fixed = TRUE)
  expect_match(m, "simultaneous (cyclic) system, not a triangular one", fixed = TRUE)
  expect_match(m, "Jacobian of the system is missing", fixed = TRUE)
  expect_match(m, "refused under every method", fixed = TRUE)
  expect_false(grepl("recursive (triangular) system", m, fixed = TRUE))
  # the fitter stops before any estimation, under every method, and the
  # opt-in under ML without the Mundlak device does not lift the refusal
  g2 <- c("gaussian", "gaussian")
  rf <- function(fl, mg = g2, ...) panel_mcopula(fl, d, id = "id", time = "time", margins = mg, ...)
  opt <- list(allow_recursive = TRUE)
  expect_error(rf(c2), "simultaneous (cyclic) system", fixed = TRUE)
  expect_error(rf(c2, method = "ml", cre = "none"), "simultaneous (cyclic) system", fixed = TRUE)
  expect_error(rf(c2, method = "ml", cre = "none", control = opt),
               "control$allow_recursive is for triangular systems only", fixed = TRUE)
  expect_error(rf(c3, rep("gaussian", 3L), method = "ml", cre = "none", control = opt),
               "the outcomes `y1`, `y2`, `y3` are regressors of each other's equations",
               fixed = TRUE)
  # a triangular system keeps the message of the detection
  expect_error(rf(list(y1 ~ x1, y2 ~ y1 + x2), method = "ml", cre = "none"),
               "control = list(allow_recursive = TRUE)", fixed = TRUE)
})

test_that("Recursive systems: the fit of a recursive system under the opt-in warns and carries a note", {
  skip_on_cran()
  d <- panel_mcopula_sim(N = 60, T = 3, margins = c("probit", "gaussian"), seed = 6)
  q <- pf_quiet(panel_mcopula(list(y1 ~ x1 + x2, y2 ~ y1 + x1 + x2), d, id = "id", time = "time",
                              margins = c("probit", "gaussian"), cre = "none", method = "ml",
                              n_starts = c(margin = 1, dep = 1, ml = 1),
                              control = list(allow_recursive = TRUE)))
  expect_true(any(grepl("recursive (triangular) system", q$warnings, fixed = TRUE)))
  expect_true(any(grepl("`y1` in the equation of `y2`", q$warnings, fixed = TRUE)))
  expect_true(any(grepl("identified by an exclusion restriction", q$warnings, fixed = TRUE)))
  expect_true(any(grepl("Recursive system", q$value$notes, fixed = TRUE)))
  expect_true(q$value$control$allow_recursive)
  # the usual system has neither, with or without the opt-in
  q0 <- pf_quiet(panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                               margins = c("probit", "gaussian"), cre = "none", method = "ml",
                               n_starts = c(margin = 1, dep = 1, ml = 1),
                               control = list(allow_recursive = TRUE)))
  expect_false(any(grepl("recursive", c(q0$warnings, q0$value$notes), ignore.case = TRUE)))
})

# ---- the tie rule of Model D -------------------------------------------------------------

test_that("Model D tie rule: the tie share of what is ranked", {
  expect_identical(.cfcop_tie_share(c(1, 1, 2, 3)), 0.5)
  expect_identical(.cfcop_tie_share(c(1, 2, 3, 4)), 0)
  expect_identical(.cfcop_tie_share(numeric(0)), 0)
  # ties count within the rank groups only
  expect_identical(.cfcop_tie_share(c(1, 1, 2, 3), c(1L, 2L, 1L, 1L)), 0)
  expect_identical(.cfcop_tie_share(c(1, 1, 2, 2), c(1L, 1L, 2L, 3L)), 0.5)
  # equal up to rounding error is tied; a constant is all tied
  expect_identical(.cfcop_tie_share(c(0.3, 0.1 + 0.2, 1, -1e-17, 1e-17, 2)), 4 / 6)
  expect_identical(.cfcop_tie_share(c(0, 0, 0)), 1)
})

test_that("Model D tie rule: the near-tie rule is relative to the values compared", {
  # "Equal up to rounding error" is a relative difference of at most 1e-10
  # (mutation test: the digits of the rule)
  expect_identical(.cfcop_tie_share(c(1, 1 + 1e-12, 2, 3)), 0.5)
  expect_identical(.cfcop_tie_share(c(1, 1 + 1e-8, 2, 3)), 0)
  expect_identical(.cfcop_tie_share(c(-1, -1 - 1e-12, 2, 3)), 0.5)
  # a chain of equal values is one tie; the groups are sorted one by one
  expect_identical(.cfcop_tie_share(c(5, 1, 1 + 1e-13, 3, 1 - 1e-13, 4)), 0.5)
  expect_identical(.cfcop_tie_share(c(2, 1, 1 + 1e-13, 2 + 1e-13), c(1L, 1L, 2L, 2L)), 0)
  expect_identical(.cfcop_tie_share(c(2, 1, 1 + 1e-13, 2 + 1e-13), c(1L, 2L, 2L, 1L)), 1)
  # one extreme value does not make the others collide. Before, the values
  # were rounded to ten decimals of the largest absolute value: with 1e7 in
  # the vector, values 1e-5 apart were all "tied" (in a panel of
  # N = 5000: 0.4% to 0.9% of spurious ties of the first-stage residual)
  v <- c(seq_len(1000L) * 1e-5, 1e7)
  old <- round(v / max(abs(v)), 10)
  expect_gt(mean(duplicated(old) | duplicated(old, fromLast = TRUE)), 0.99)
  expect_identical(.cfcop_tie_share(v), 0)
  expect_identical(.cfcop_tie_share(c(v, 3e-5)), 2 / 1002)
  # relative to the two values, so that large values equal up to rounding
  # error are tied ...
  expect_identical(.cfcop_tie_share(c(1e8, 1e8 + 1e-4, 1, 2, 3, 4)), 2 / 6)
  # ... with a robust scale of the vector as the floor for values near zero
  expect_identical(.cfcop_tie_share(c(-1e-17, 1e-17, 0.5, 1, 2, 3)), 2 / 6)
  expect_identical(.cfcop_tie_share(c(-1e-17, 1e-17, 0.5, 1, 2, 3), scale = 0), 0)
  expect_equal(.cfcop_scale(c(1, 2, 3, 1e9)), stats::mad(c(1, 2, 3, 4)))
  expect_identical(.cfcop_scale(c(0, 0, 0, 1)), 0.25)
  expect_identical(.cfcop_scale(c(0, 0, 0)), 0)
  # the count of distinct values uses the same rule
  expect_identical(.cfcop_n_distinct(c(3, 1, 2)), 3L)
  expect_identical(.cfcop_n_distinct(c(1, 2, 1 + 1e-12)), 2L)
  expect_identical(.cfcop_n_distinct(c(1, 2, 1 + 1e-8)), 3L)
  expect_identical(.cfcop_n_distinct(numeric(0)), 0L)
  expect_identical(.cfcop_n_distinct(5), 1L)
  expect_identical(.cfcop_n_distinct(c(0, 0, 0)), 1L)
})

test_that("Model D tie rule: the ties of the residual are counted within the rank groups", {
  # Mutant X11 (the call without the groups) survived because every test
  # panel was balanced. An unbalanced panel in which a within deviation of an
  # entity with two periods is also one of an entity with three: with no
  # first-stage regressor the residual is the within deviation, tied across
  # the two T_i groups and nowhere inside one
  d <- panel_cfcop_sim(N = 40, T = 3, margins = "gaussian", seed = 5)
  d <- d[!(d$id %in% 1:20 & d$time == 3), ]
  a <- .mcop_with_seed(2, stats::rnorm(40))
  u <- .mcop_with_seed(3, stats::runif(20, 0.5, 1.5))
  w <- .mcop_with_seed(4, stats::runif(20, 2, 3))
  for (i in 1:20) {
    d$x[d$id == i] <- a[i] + c(-u[i], u[i])
    d$x[d$id == 20 + i] <- a[20 + i] + c(-u[i], -w[i], u[i] + w[i])
  }
  s <- cf_setup(d, "gaussian", f = y1 ~ x, instruments = NULL)
  p <- s$prep
  expect_identical(as.integer(table(p$grp)), c(40L, 60L))
  expect_equal(p$xdd, as.vector(within_tf(p$x, p$g, p$Ti)))
  expect_identical(p$tie_share_resid, 0)
  expect_identical(.cfcop_tie_share(p$xdd, p$grp), 0)
  # pooled, 40 of the 100 residuals are tied, some up to rounding error only
  expect_identical(.cfcop_tie_share(p$xdd), 0.4)
  expect_lt(mean(duplicated(p$xdd) | duplicated(p$xdd, fromLast = TRUE)), 0.4)
  expect_identical(anyDuplicated(p$V[p$grp == 2L]), 0L)
  expect_identical(anyDuplicated(p$V[p$grp == 3L]), 0L)
  # with ranks over the whole sample the same residuals are tied
  sp <- s$spec
  sp$rank_by <- "pooled"
  pq <- suppressWarnings(suppressMessages(.cfcop_prepare(p$data, sp)))
  expect_identical(pq$tie_share_resid, 0.4)
})

test_that("Model D tie rule: the tie rule, and the warning of the override by its two cases", {
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 11)
  # the rule: ties of the regressor itself. A regressor
  # rounded to one decimal is refused, and the message gives both shares
  d1 <- d
  d1$x <- round(d$x, 1)
  e <- tryCatch(cf_fit(d1, "gaussian", instruments = "q", vcov = "naive"),
                error = function(e) conditionMessage(e))
  expect_match(e, "% of rows share a value; ", fixed = TRUE)
  # (the message names the base of each quantity, the entity mean
  # here and the smallest value of the entity for the count of the refusal)
  expect_match(e, "% of the deviations of the regressor from its entity mean do", fixed = TRUE)
  expect_match(e, "control$allow_ties = TRUE", fixed = TRUE)
  prep <- function(dd, ...) cf_setup(dd, "gaussian", allow_ties = TRUE, ...)$prep
  one <- function(p, pattern, not = character(0)) {
    expect_length(p$warns, 1L)
    expect_match(p$warns, "Ties allowed (control$allow_ties)", fixed = TRUE)
    expect_match(p$warns, pattern, fixed = TRUE)
    for (x in not) expect_false(grepl(x, p$warns, fixed = TRUE), label = x)
    expect_true(any(grepl("Ties allowed", p$notes, fixed = TRUE)))
  }
  # (1) entities 21 to 40 repeat the regressor of
  # entities 1 to 20 (a price common to a group). The regressor and its
  # within deviations are tied (2 rows of 3), the first-stage residual is
  # not, since the instrument and the exogenous regressor separate the rows:
  # the ranks of the control are not tied and the regressor is not discrete
  d2 <- d
  d2$x[d2$id %in% 21:40] <- d2$x[d2$id %in% 1:20]
  p2 <- prep(d2)
  expect_equal(p2$tie_share, 2 / 3)
  expect_equal(p2$tie_share_within, 2 / 3)
  expect_identical(p2$tie_share_resid, 0)
  expect_identical(p2$n_distinct_x, 120L)
  expect_identical(p2$n_distinct_within, 81L)
  one(p2, "The first-stage within residuals, which are ranked, are not tied",
      c("discrete", "the ranks of the control are tied"))
  expect_match(p2$warns, paste0("the regressor takes 120 distinct values in 180 rows, its ",
                                "deviations from the smallest value of its entity 81)"),
               fixed = TRUE)
  expect_match(p2$warns, "still an assumption", fixed = TRUE)
  # (2) the same with the first-stage regressors repeated as well: the
  # residuals, hence the ranks, are tied
  d4 <- d2
  for (v in c("z", "q")) d4[[v]][d4$id %in% 21:40] <- d4[[v]][d4$id %in% 1:20]
  p4 <- prep(d4)
  expect_equal(p4$tie_share_resid, 2 / 3)
  one(p4, "66.7% of the first-stage within residuals, which are ranked, share their value",
      c("discrete", "are not tied"))
  expect_match(p4$warns, "the ranks of the control are tied", fixed = TRUE)
  # the residual is what .cfcop_rank_control() ranks, within the rank groups
  expect_identical(p4$tie_share_resid, .cfcop_tie_share(p4$xdd, p4$grp))
  expect_gt(mean(duplicated(p4$V) | duplicated(p4$V, fromLast = TRUE)), 0.6)
  expect_identical(anyDuplicated(p2$V), 0L)
  # a rounded regressor (65 values) and one heaped in the first period only
  # (no tied within deviation): case (1)
  one(prep(d1), "are not tied", "discrete")
  d3 <- d
  d3$x[d3$time == 1] <- round(d3$x[d3$time == 1], 0)
  p3 <- prep(d3)
  expect_gt(p3$tie_share, 0.01)
  expect_lt(p3$tie_share_within, 0.01)
  one(p3, "are not tied", "discrete")
  # without ties: no warning, no note
  p0 <- prep(d)
  expect_identical(p0$tie_share, 0)
  expect_identical(p0$tie_share_resid, 0)
  expect_length(p0$warns, 0L)
  expect_false(any(grepl("Ties", p0$notes, fixed = TRUE)))
  expect_identical(c(p0$n_distinct_x, p0$n_distinct_within), c(180L, 121L))
})

test_that("Model D tie rule: a discrete endogenous regressor is refused, with or without the override", {
  # The threshold of the refusal is
  # that of the word "discrete", ten or fewer distinct values of the
  # regressor (before: two values were refused, and three to ten were
  # fitted under the override with a warning that called the copula control
  # "not valid"). The condition that some of the values are shared
  # is an implementation detail of the rule
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 11)
  prep <- function(dd, ...) cf_setup(dd, "gaussian", allow_ties = TRUE, ...)$prep
  cutx <- function(k) {
    dk <- d
    dk$x <- as.numeric(cut(d$x, k))
    dk
  }
  expect_identical(.cfcop_discrete_max, 10L)
  # a binary regressor
  db <- d
  db$x <- as.numeric(db$x > stats::median(db$x))
  expect_error(prep(db), "is binary (two distinct values)", fixed = TRUE)
  expect_error(cf_setup(db, "gaussian"), "control$allow_ties does not apply", fixed = TRUE)
  expect_error(panel_cfcop(y1 ~ x + z, db, id = "id", time = "time", endog = "x",
                           margins = "gaussian", control = list(allow_ties = TRUE)),
               "discrete endogenous regressor is not implemented")
  # three, five and ten values: refused with and without the override, and
  # the message does not offer the override (the residuals of these
  # regressors all differ, since the exogenous regressor is in the first
  # stage: the ranks say nothing about discreteness)
  for (k in c(3L, 5L, 10L)) {
    dk <- cutx(k)
    expect_identical(length(unique(dk$x)), k)
    for (e in list(pf_msg(prep(dk)), pf_msg(cf_setup(dk, "gaussian")))) {
      expect_match(e, sprintf("`x` is discrete (%d distinct values in 180 rows)", k), fixed = TRUE)
      expect_match(e, "when it takes 10 or fewer distinct values", fixed = TRUE)
      expect_match(e, "control$allow_ties does not apply to such a regressor", fixed = TRUE)
      expect_false(grepl("Override", e, fixed = TRUE))
    }
  }
  # the boundary (mutation test): eleven values are not called discrete.
  # The tie rule refuses them, and the override fits them with its warning.
  # (The values are unequally spaced: eleven values on a grid would have few
  # differences within entities, which is the other rule, below)
  d11 <- d
  d11$x <- pf_vals11[as.integer(cut(d$x, 11))]
  expect_identical(length(unique(d11$x)), 11L)
  expect_match(pf_msg(cf_setup(d11, "gaussian")), "Override: control$allow_ties = TRUE",
               fixed = TRUE)
  p11 <- prep(d11)
  expect_identical(c(p11$n_distinct_x, p11$n_distinct_within), c(11L, 23L))
  expect_length(p11$warns, 1L)
  expect_match(p11$warns, paste0("the regressor takes 11 distinct values in 180 rows, its ",
                                 "deviations from the smallest value of its entity 23)"),
               fixed = TRUE)
  expect_false(grepl("discrete", p11$warns, fixed = TRUE))
  # few values say something when some of them are shared,
  # whatever the size of the sample. A tied binary regressor in ten rows is
  # refused (an exemption of samples of ten rows or fewer let it through,
  # and the fit was "regular" with a coefficient of 16.5); so is one in
  # twelve rows; ten different values in ten rows are not discrete
  for (N in 5:6) {
    ds <- panel_cfcop_sim(N = N, T = 2, margins = "gaussian", seed = 3)
    ps <- cf_setup(ds, "gaussian")$prep
    expect_identical(c(ps$n_distinct_x, ps$n_distinct_within), c(2L * N, N + 1L))
    ds$x <- as.numeric(ds$x > stats::median(ds$x))
    expect_identical(sort(unique(ds$x)), c(0, 1))
    for (e in list(pf_msg(prep(ds)), pf_msg(cf_setup(ds, "gaussian"))))
      expect_match(e, "is binary (two distinct values)", fixed = TRUE)
  }
  # the count is compared with the number of rows: one value shared by two
  # entities is enough (nine values in ten rows)
  ds <- panel_cfcop_sim(N = 5, T = 2, margins = "gaussian", seed = 3)
  ds$x[ds$id == 2 & ds$time == 1] <- ds$x[ds$id == 1 & ds$time == 1]
  expect_match(pf_msg(prep(ds)), "`x` is discrete (9 distinct values in 10 rows)", fixed = TRUE)
})

test_that("Model D tie rule: discrete within entities, whatever the T_i", {
  # The first stage is a within regression. An entity level plus a binary
  # switch (a price common to a market plus a promotion) has many values and
  # a binary within variation; it was fitted under the override with
  # "the ranks of the control are hardly affected". The count is that of
  # the deviations from the smallest value of the entity: two values for a
  # switch, in a balanced panel of any length and in an unbalanced one. (The
  # first version counted the deviations from the entity mean, j / T_i:
  # 2 T - 1 values, so that six periods, or T_i in {3, 4}, {2, 3, 4} or
  # {2, 5}, gave eleven and the regressor was fitted)
  prep <- function(dd, ...) cf_setup(dd, "gaussian", allow_ties = TRUE, ...)$prep
  # (CRAN: six waves and three unbalanced shapes)
  shapes <- c(list(6L, 3:4, 2:4, c(2L, 5L)), if (dc_full()) list(3L, 8L, 2:3))
  for (sh in shapes) {
    lab <- paste0("T_i in {", paste(sh, collapse = ", "), "}")
    dd <- pf_switch(rep_len(sh, 40L), 20L + length(sh) + sum(sh))
    expect_identical(sort(unique(as.integer(table(dd$id)))), as.integer(sh), label = lab)
    expect_gt(length(unique(dd$x)), 40L, label = lab)
    want <- sprintf(paste0("`x` is discrete within entities (its deviations from the smallest ",
                           "value of its entity take 2 distinct values; the regressor takes %d ",
                           "in %d rows)"), length(unique(dd$x)), nrow(dd))
    for (e in list(pf_msg(prep(dd)), pf_msg(cf_setup(dd, "gaussian")))) {
      expect_match(e, want, fixed = TRUE, label = lab)
      expect_match(e, "or when its deviations from the smallest value of its entity do",
                   fixed = TRUE, label = lab)
      # the switch has ties, so the tie rule would have fired: the override
      # is named as not applying
      expect_match(e, "control$allow_ties does not apply to such a regressor", fixed = TRUE,
                   label = lab)
    }
  }
  # The deviations are counted up to the rounding error of the data, a few
  # units in the last place of the level of x: with a switch of 0.1 on a
  # level of 1e6 the deviations of two entities differ in their tenth digit
  # (a + 0.1 - a is not 0.1), and they are two values all the same
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 11)
  lev <- rep(.mcop_with_seed(1, stats::rnorm(60)), each = 3L)
  g <- as.integer(d$id)
  Ti <- rep(3L, 60L)
  sw <- as.numeric(d$x > 0)
  for (L in c(0, 1e3, 1e6)) for (cc in c(1, 0.1, 0.3))
    expect_identical(.cfcop_n_distinct_within(L + (lev + cc * sw), g, Ti), 2L,
                     label = paste("level", L, "switch", cc))
  xs <- 1e6 + (lev + 0.1 * sw)
  ws <- xs - stats::ave(xs, g, FUN = min)
  expect_identical(.cfcop_n_distinct(ws), 3L)              # the relative tolerance alone
  expect_identical(length(unique(signif(ws, 10))), 3L)     # ten significant digits
  # That floor never makes a continuous regressor discrete: where the level
  # is so large that the floor is not small against the within variation, it
  # is dropped, and the count can then only be too high. A regressor without
  # a tie in its within variation has n - N + 1 values (the minimum of each
  # entity gives 0)
  expect_identical(.cfcop_n_distinct_within(d$x, g, Ti), 121L)
  for (L in c(1e6, 1e9, 1e12))
    expect_identical(.cfcop_n_distinct_within(d$x + L, g, Ti), 121L, label = paste("level", L))
  expect_gt(.cfcop_n_distinct_within(d$x + 1e14, g, Ti), 50L)
  expect_lte(.cfcop_n_distinct_within(1e9 + (lev + 0.1 * sw), g, Ti), 3L)
  # the statistic by hand: the entities (0, 1, 3) and (10, 11) have the
  # deviations 0, 1, 3 from their smallest values (from their largest values
  # there would be four, and from their means five)
  expect_identical(.cfcop_n_distinct_within(c(0, 1, 3, 10, 11), c(1L, 1L, 1L, 2L, 2L),
                                            c(3L, 2L)), 3L)
  expect_identical(.cfcop_n_distinct_within(c(3, 0, 1, 11, 10), c(1L, 1L, 1L, 2L, 2L),
                                            c(3L, 2L)), 3L)
  # the boundary for the deviations: ten values are refused, eleven are not
  mk <- function(np) {
    dd <- d
    dd$x <- lev + unlist(lapply(seq_len(60L), function(i) c(0, (i - 1L) %% np + 1L, 0)))
    dd
  }
  expect_match(pf_msg(prep(mk(9L))), "of its entity take 10 distinct values; the regressor",
               fixed = TRUE)
  expect_match(pf_msg(cf_setup(mk(10L), "gaussian")), "Override: control$allow_ties = TRUE",
               fixed = TRUE)
  p10 <- prep(mk(10L))
  expect_identical(p10$n_distinct_within, 11L)
  expect_gt(p10$n_distinct_x, 100L)
  expect_match(p10$warns, "its deviations from the smallest value of its entity 11)",
               fixed = TRUE)
  # a regressor on a grid: eleven, twelve or fifteen integer values, and at
  # most ten values of the differences within entities
  for (k in c(11L, 12L, 15L)) {
    dk <- d
    dk$x <- as.numeric(cut(d$x, k))
    e <- pf_msg(prep(dk))
    expect_match(e, "is discrete within entities", fixed = TRUE, label = paste(k, "values"))
    expect_match(e, sprintf("the regressor takes %d in 180 rows", k), fixed = TRUE)
  }
  # a regressor without within variation has its own message
  dt <- d
  dt$x <- lev
  expect_error(prep(dt), "does not vary within entities", fixed = TRUE)
  # the guard is on ties, not on the size of the sample. Ten values
  # of the deviations with no tie among them (12 rows of 3 entities, 18 rows
  # of 9) are not discrete; with one tie they are
  for (nt in list(c(3L, 4L), c(9L, 2L))) {
    ds <- panel_cfcop_sim(N = nt[1L], T = nt[2L], margins = "gaussian", seed = 3)
    ps <- cf_setup(ds, "gaussian")$prep
    expect_identical(c(ps$n_distinct_x, ps$n_distinct_within), c(nrow(ds), 10L))
  }
  ds <- panel_cfcop_sim(N = 3, T = 4, margins = "gaussian", seed = 3)
  o <- order(ds$x[ds$id == 1])
  r1 <- which(ds$id == 1)[o]
  r2 <- which(ds$id == 2)[order(ds$x[ds$id == 2])]
  ds$x[r2[2L]] <- ds$x[r2[1L]] + (ds$x[r1[2L]] - ds$x[r1[1L]])
  expect_identical(anyDuplicated(ds$x), 0L)
  e <- pf_msg(cf_setup(ds, "gaussian"))
  expect_match(e, "of its entity take 9 distinct values; the regressor takes 12 in 12 rows",
               fixed = TRUE)
  expect_false(grepl("allow_ties", e, fixed = TRUE))
})

test_that("Model D tie rule: a deterministic within variation is refused without any tie of the regressor", {
  # An entity level plus the calendar (age, experience: a_i + t) has no two
  # rows with the same value, so the tie rule is silent, and it was fitted
  # it without a warning. Its within variation is deterministic and the
  # control would be a function of time. It is refused whenever there are at
  # most ten waves, balanced or not, on the default path; the message does
  # not name the tie override, which nobody asked for
  trend <- "plus a trend (age, experience)"
  for (cs in list(list(rep(3L, 40L), FALSE, 3L), list(rep(8L, 40L), FALSE, 8L),
                  list(rep_len(3:5, 40L), TRUE, 8L))) {
    dd <- pf_trend(cs[[1L]], 31L, gap = cs[[2L]])
    expect_identical(anyDuplicated(dd$x), 0L)
    # as many values as there are distances to the first wave of an entity
    expect_identical(length(unique(dd$time - stats::ave(dd$time, dd$id, FUN = min))), cs[[3L]])
    for (e in list(pf_msg(cf_setup(dd, "gaussian")),
                   pf_msg(cf_setup(dd, "gaussian", allow_ties = TRUE)))) {
      expect_match(e, sprintf(paste0("is discrete within entities (its deviations from the ",
                                     "smallest value of its entity take %d distinct values; the ",
                                     "regressor takes %d in %d rows)"), cs[[3L]], nrow(dd),
                              nrow(dd)), fixed = TRUE)
      expect_match(e, trend, fixed = TRUE)
      expect_false(grepl("allow_ties", e, fixed = TRUE))
      expect_false(grepl("Override", e, fixed = TRUE))
    }
  }
  # the fitter stops with the same message
  dd <- pf_trend(rep(3L, 40L), 31L)
  expect_error(panel_cfcop(y1 ~ x + z, dd, id = "id", time = "time", endog = "x",
                           instruments = "q", margins = "gaussian"),
               "is discrete within entities", fixed = TRUE)
  # with more than ten waves the count is above the threshold: fitted as
  # before, without a warning (the reach of the rule, stated in the help)
  p12 <- cf_setup(pf_trend(rep(12L, 30L), 32L), "gaussian")$prep
  expect_identical(c(p12$n_distinct_x, p12$n_distinct_within), c(360L, 12L))
  expect_length(p12$warns, 0L)
  # mutation test: exactly two values of the deviations. A level plus a
  # step that is common to all entities in a two-wave panel
  ds <- pf_trend(rep(2L, 40L), 33L)
  ds$x <- ds$x - ds$time + (ds$time == 2L)
  expect_identical(anyDuplicated(ds$x), 0L)
  e <- pf_msg(cf_setup(ds, "gaussian"))
  expect_match(e, "of its entity take 2 distinct values; the regressor takes 80 in 80 rows",
               fixed = TRUE)
  expect_false(grepl("allow_ties", e, fixed = TRUE))
  # with a little noise the within variation is continuous again
  dn <- pf_trend(rep(3L, 40L), 31L)
  dn$x <- dn$x + .mcop_with_seed(34L, stats::rnorm(nrow(dn), 0, 0.01))
  pn <- cf_setup(dn, "gaussian")$prep
  expect_identical(pn$n_distinct_within, 81L)
  expect_length(pn$warns, 0L)
})

test_that("Model D tie rule: plm::Males, experience would be refused as an endogenous regressor", {
  skip_on_cran()
  skip_if_not_installed("plm")
  utils::data("Males", package = "plm", envir = environment())
  M <- get("Males", inherits = FALSE)
  g <- as.integer(factor(M$nr))
  Ti <- as.integer(table(g))
  expect_identical(c(nrow(M), length(Ti)), c(4360L, 545L))
  # experience is a level plus the calendar: eight waves, eight values
  expect_identical(.cfcop_n_distinct_within(as.numeric(M$exper), g, Ti), 8L)
  # the log wage, the regressor of the applications, is far from the rule
  expect_gt(.cfcop_n_distinct_within(as.numeric(M$wage), g, Ti), 3000L)
})

test_that("Model D tie rule: the refusal of a discrete regressor is decided on the estimation sample", {
  # A bootstrap sample can lose the entities that carry some of the values:
  # an eleven-valued regressor whose extreme values belong to one and to two
  # entities has ten values or fewer in about half of the resamples. Such a
  # replication must not fail (the omitted ones would be a selected subset)
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 11)
  d$x <- pf_vals11[as.integer(cut(d$x, 11))]
  s <- cf_setup(d, "gaussian", allow_ties = TRUE)
  expect_null(s$spec$resample)
  ext <- unique(d$id[d$x == pf_vals11[1L] | d$x == pf_vals11[11L]])
  expect_lte(length(ext), 3L)
  db <- s$prep$data[!s$prep$data$id %in% ext, , drop = FALSE]
  expect_identical(length(unique(db$x)), 9L)
  expect_error(suppressMessages(.cfcop_prepare(db, s$spec)), "`x` is discrete (9 distinct values",
               fixed = TRUE)
  sp <- s$spec
  sp$resample <- TRUE
  pb <- suppressMessages(.cfcop_prepare(db, sp))
  expect_identical(pb$n_distinct_x, 9L)
  expect_identical(length(pb$nu), nrow(db))
  # .cfcop_bootstrap() prepares its samples with that setting and with the
  # tie override (recorded here; the stand-in stops before any estimation)
  seen <- list()
  testthat::local_mocked_bindings(.cfcop_prepare = function(data, spec) {
    seen[[length(seen) + 1L]] <<- list(resample = spec$resample, ties = spec$dctl$allow_ties,
                                       n = length(unique(data$x)))
    stop("recorded")
  }, .package = "PanelAI")
  sp0 <- s$spec
  sp0$dctl$allow_ties <- FALSE
  cr <- c(a = 0)
  b <- .cfcop_bootstrap(sp0, s$prep$data, cr, cr[0L], 6L, 1L)
  expect_identical(attr(b, "n_failed"), 6L)
  expect_length(seen, 6L)
  expect_true(all(vapply(seen, function(z) isTRUE(z$resample), NA)))
  expect_true(all(vapply(seen, function(z) isTRUE(z$ties), NA)))
  # some of these six samples have ten values or fewer
  expect_gt(sum(vapply(seen, function(z) z$n, 1L) <= 10L), 0L)
})

test_that("Model D tie rule: no bootstrap replication is lost to the refusal (fit)", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 11)
  d$x <- pf_vals11[as.integer(cut(d$x, 11))]
  B <- 2L
  # the second sample of the fit (seed 1) has ten values: it would be refused
  draws <- .mcop_with_seed(1L, lapply(seq_len(B), function(b) sample.int(60L, 60L, replace = TRUE)))
  nd <- vapply(draws, function(p) length(unique(d$x[d$id %in% p])), 1L)
  expect_identical(nd, c(11L, 10L))
  q <- pf_quiet(panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                            instruments = "q", margins = "gaussian", vcov = "bootstrap", B = B,
                            n_starts = c(margin = 1),
                            control = list(allow_ties = TRUE, diag_R = 0L, quad_check = FALSE)))
  expect_identical(attr(q$value$boot, "n_failed"), 0L)
  expect_false(anyNA(q$value$boot))
  expect_false(any(grepl("replications failed", q$warnings, fixed = TRUE)))
  expect_identical(q$value$first_stage$n_distinct_x, 11L)
  expect_identical(q$value$first_stage$n_distinct_within, 23L)
})

# ---- an outcome on a right-hand side of panel_cfcop() ------------------------------------

test_that("Model D: panel_cfcop() refuses an outcome among the regressors or the instruments", {
  # Model D takes every regressor other than `endog` as exogenous: an outcome
  # there entered the first stage of the endogenous regressor (coefficient
  # 0.567 in a reference run) and its entity mean every equation, its own
  # included, and the default IFM fit was returned as regular without a word.
  # There is no opt-in
  d <- panel_cfcop_sim(N = 40, T = 3, margins = c("gaussian", "gaussian"), seed = 3)
  g2 <- c("gaussian", "gaussian")
  cf <- function(f, mg = g2, inst = "q", ...) tryCatch({
    panel_cfcop(f, d, id = "id", time = "time", endog = "x", instruments = inst, margins = mg, ...)
    "no error"
  }, error = function(e) conditionMessage(e))
  rhs <- "`y1` among the regressors of an outcome equation"
  # the list form: the other equation, and its own
  e <- cf(list(y1 ~ x + z, y2 ~ y1 + x + z))
  expect_match(e, "panel_cfcop(): an outcome is on the right-hand side", fixed = TRUE)
  expect_match(e, rhs, fixed = TRUE)
  expect_match(e, "would enter the first stage of the endogenous regressor", fixed = TRUE)
  expect_match(e, "there is no opt-in", fixed = TRUE)
  expect_match(cf(list(y1 ~ x + z + y1, y2 ~ x + z)), rhs, fixed = TRUE)
  expect_match(cf(list(y1 ~ y2 + x + z, y2 ~ y1 + x + z)),
               "`y1`, `y2` among the regressors of an outcome equation", fixed = TRUE)
  # the cbind() form (the outcome is then in both equations), one outcome
  expect_match(cf(cbind(y1, y2) ~ x + z + y1), rhs, fixed = TRUE)
  expect_match(suppressWarnings(cf(y1 ~ x + z + y1, "gaussian")), rhs, fixed = TRUE)
  # a transformation of an outcome counts, on either side
  expect_match(cf(list(y1 ~ x + z, y2 ~ I(y1^2) + x + z)), rhs, fixed = TRUE)
  expect_match(cf(list(y1 ~ x + z, y2 ~ x + z + x:y1)), rhs, fixed = TRUE)
  # an outcome as an instrument, or as the endogenous regressor
  ei <- cf(cbind(y1, y2) ~ x + z, inst = c("q", "y2"))
  expect_match(ei, "`y2` among the instruments", fixed = TRUE)
  expect_false(grepl("among the regressors", ei, fixed = TRUE))
  expect_match(cf(list(y1 ~ x + z, y2 ~ y1 + x + z), inst = c("q", "y1")),
               paste0(rhs, "; `y1` among the instruments"), fixed = TRUE)
  expect_match(tryCatch(panel_cfcop(list(y1 ~ x + z, y2 ~ y1 + z), d, id = "id", time = "time",
                                    endog = "y1", instruments = "q", margins = g2),
                        error = function(e) conditionMessage(e)), rhs, fixed = TRUE)
  # no method, no estimator and no control entry lifts the refusal
  fl <- list(y1 ~ x + z, y2 ~ y1 + x + z)
  expect_match(cf(fl, method = "ml"), rhs, fixed = TRUE)
  expect_match(cf(fl, inst = NULL), rhs, fixed = TRUE)
  expect_match(cf(fl, flexible_control = TRUE), rhs, fixed = TRUE)
  expect_match(cf(fl, include_instruments = TRUE), rhs, fixed = TRUE)
  expect_match(cf(fl, control = list(allow_recursive = TRUE, allow_ties = TRUE)), rhs, fixed = TRUE)
  # the check itself: by variable name, and silent for a usual formula
  expect_null(.cfcop_no_outcome_rhs(cbind(y1, y2) ~ x + z, NULL, "q"))
  expect_null(.cfcop_no_outcome_rhs(cbind(y1, y2) ~ x + z, list(y1 ~ x, y2 ~ x + z), NULL))
  expect_null(.cfcop_no_outcome_rhs(y1 ~ x + z + y2, NULL, "q"))
  expect_error(.cfcop_no_outcome_rhs(y1 ~ x + z, NULL, "y1"), "`y1` among the instruments",
               fixed = TRUE)
  # a column that is an outcome of another call is a regressor like any
  # other when it is not an outcome of this one: the preparation runs
  expect_true("y2" %in% colnames(cf_setup(d, "gaussian", f = y1 ~ x + z + y2)$prep$Zt))
})

test_that("Model D tie rule: a fit under the override warns and stores the tie shares", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 11)
  d$x <- round(d$x, 1)
  q <- pf_quiet(panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                            instruments = "q", margins = "gaussian", vcov = "naive",
                            n_starts = c(margin = 1), control = list(allow_ties = TRUE, diag_R = 0L)))
  expect_identical(sum(grepl("Ties allowed (control$allow_ties)", q$warnings, fixed = TRUE)), 1L)
  expect_true(any(grepl("Ties allowed", q$value$notes, fixed = TRUE)))
  fs <- q$value$first_stage
  expect_gt(fs$tie_share, 0.5)
  expect_gt(fs$tie_share_within, 0.5)
  expect_identical(fs$tie_share_resid, 0)
  expect_identical(fs$n_distinct_x, length(unique(d$x)))
  # a fit without ties has the shares, all zero, and no such warning
  d0 <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 11)
  q0 <- pf_quiet(panel_cfcop(y1 ~ x + z, d0, id = "id", time = "time", endog = "x",
                             instruments = "q", margins = "gaussian", vcov = "naive",
                             n_starts = c(margin = 1), control = list(diag_R = 0L)))
  expect_false(any(grepl("Ties", q0$warnings, fixed = TRUE)))
  expect_identical(c(q0$value$first_stage$tie_share, q0$value$first_stage$tie_share_resid), c(0, 0))
})

# ---- delta intervals cut to the parameter space ------------------------------------------

test_that("Interval cut: a delta interval is cut to the parameter space of the quantity", {
  f <- function(p) p[1L] * p[2L]
  V <- diag(c(0.04, 0.04))
  free <- c(TRUE, TRUE)
  ci <- function(est, se, space, ...)
    .mcop_dep_ci(f, c(est, 1), est, se, c(1, est), V, free, stats::qnorm(0.975), space = space, ...)
  # inside the space: the delta interval, as before
  a <- ci(0.5, 0.1, c(0, 1))
  expect_identical(a$method, "delta")
  expect_equal(a$ci, 0.5 + c(-1, 1) * stats::qnorm(0.975) * 0.1)
  # one end outside: cut, and labelled
  b <- ci(0.0019, 0.0102, c(0, 1))
  expect_identical(b$method, "delta, truncated")
  expect_equal(b$ci, c(0, 0.0019 + stats::qnorm(0.975) * 0.0102))
  d <- ci(0.95, 0.1, c(0, 1))
  expect_identical(d$method, "delta, truncated")
  expect_equal(d$ci, c(0.95 - stats::qnorm(0.975) * 0.1, 1))
  # both ends outside
  expect_equal(ci(0.5, 1, c(0, 1))$ci, c(0, 1))
  # no declared space, or an estimate outside it (quadrature error of a
  # grid): not cut
  expect_identical(ci(0.0019, 0.0102, c(-Inf, Inf))$method, "delta")
  expect_identical(ci(1.001, 0.1, c(0, 1))$method, "delta")
  expect_equal(ci(1.001, 0.1, c(0, 1))$ci, 1.001 + c(-1, 1) * stats::qnorm(0.975) * 0.1)
  # the notes of the three interval options name the label
  for (iv in c("onesided", "union", "closed", "transformed"))
    expect_match(.mcop_ci_note_of(iv), "delta, truncated", fixed = TRUE, label = iv)
})

test_that("Interval cut: the rows of dependence() that the cut reaches (Models B and C)", {
  # Model B: tail dependence of a t copula with estimated degrees of freedom
  # is a delta row in [0, 1]; rho_W and rho_A are in [-1, 1] and their ratio
  # in [0, Inf)
  fit <- fit_gp()$fit
  dp <- dependence(fit, covariance = FALSE)
  rw <- dp[dp$measure %in% c("rho_W", "rho_A", "rho_A/rho_W"), ]
  expect_true(all(rw$ci.method %in% c("delta", "delta, truncated")))
  ok <- function(tab, lo, hi) all(is.na(tab$conf.low) | (tab$conf.low >= lo & tab$conf.high <= hi))
  expect_true(ok(dp[dp$measure %in% c("rho_W", "rho_A"), ], -1, 1))
  expect_true(ok(dp[dp$measure == "rho_A/rho_W", ], 0, Inf))
  expect_true(ok(dp[dp$measure %in% c("lambda_L", "lambda_U"), ], 0, 1))
  # a very wide interval leaves the space by the delta method and is cut
  lev <- 1 - 1e-14
  z <- stats::qnorm(1 - (1 - lev) / 2)
  dw <- dependence(fit, covariance = FALSE, level = lev)
  rww <- dw[dw$measure %in% c("rho_W", "rho_A", "rho_A/rho_W"), ]
  lo <- ifelse(rww$measure == "rho_A/rho_W", 0, -1)
  hi <- ifelse(rww$measure == "rho_A/rho_W", Inf, 1)
  expect_true(all(rww$conf.low >= lo & rww$conf.high <= hi))
  out <- rww$estimate - z * rww$std.error < lo | rww$estimate + z * rww$std.error > hi
  expect_true(any(out))
  expect_identical(rww$ci.method, ifelse(out, "delta, truncated", "delta"))
  expect_equal(rww$conf.low, pmax(lo, rww$estimate - z * rww$std.error))
  expect_equal(rww$conf.high, pmin(hi, rww$estimate + z * rww$std.error))
  # the estimates and standard errors do not depend on the cut
  expect_equal(dw$estimate, dp$estimate)
  expect_equal(dw$std.error, dp$std.error)
})

# ---- dependence() of a fit with the independence copula ----------------------------------

test_that("Independence copula: dependence() of a Model C fit has its tables", {
  d <- panel_dyncop_sim(N = 100, T = 3, margin = "probit", copula = "independence", seed = 4)
  fit <- pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
                               copula = "independence", split = "full", n_starts = 1L))$value
  dp <- dependence(fit)
  expect_s3_class(dp, "panelai_dependence")
  expect_identical(names(dp), c("random_effect", "latent"))
  cols <- c("quantity", "estimate", "std.error", "conf.low", "conf.high", "ci.method")
  expect_identical(names(dp$random_effect), cols)
  expect_identical(names(dp$latent), cols)
  nt <- coef(fit, scale = "natural")
  re <- dp$random_effect
  expect_identical(re$quantity, "sd_b")
  expect_equal(re$estimate, nt[["sd_b"]])
  expect_true(is.finite(re$std.error) && re$std.error > 0)
  expect_true(re$conf.low >= 0 && re$conf.low < re$estimate && re$conf.high > re$estimate)
  # mutation test: the interval of sd_b is that of Models B and D, the
  # one-sided union rule with the null value 0 as the lower bound (side -1): the
  # transformed interval exp(log_sd_b -+ z se), extended downwards to the
  # delta end point, cut at 0. With side 0 it would be the plain transformed
  # interval, which the option "transformed" returns
  z <- stats::qnorm(0.975)
  lse <- sqrt(diag(vcov(fit)))[["log_sd_b"]]
  tr <- exp(coef(fit)[["log_sd_b"]] + c(-1, 1) * z * lse)
  dl <- re$estimate - z * re$std.error
  expect_lt(dl, tr[1L])                      # the union differs from T here
  expect_true(startsWith(re$ci.method, "transformed U delta, one-sided"))
  expect_identical(grepl("truncated", re$ci.method, fixed = TRUE), dl < 0)
  expect_equal(c(re$conf.low, re$conf.high), c(max(0, dl), tr[2L]), tolerance = 1e-8)
  rt <- dependence(fit, interval = "transformed")$random_effect
  expect_identical(rt$ci.method, "transformed")
  expect_equal(c(rt$conf.low, rt$conf.high), tr, tolerance = 1e-8)
  # the latent table: no serial dependence, so r1 = r2 = the share, with one
  # interval (the rows of a Gaussian copula with its parameter fixed at 0)
  lt <- dp$latent
  expect_identical(lt$quantity, c("r1", "r2", "sigma_b^2 / (sigma_b^2 + sigma^2)"))
  w <- nt[["sd_b"]]^2 / (1 + nt[["sd_b"]]^2)
  expect_equal(lt$estimate, rep(w, 3L))
  expect_equal(lt$std.error, rep(lt$std.error[3L], 3L))
  expect_equal(lt$conf.low, rep(lt$conf.low[3L], 3L))
  expect_equal(lt$conf.high, rep(lt$conf.high[3L], 3L))
  expect_true(all(lt$conf.low >= 0 & lt$conf.high <= 1))
  # se = FALSE and the other interval options keep the form
  d0 <- dependence(fit, se = FALSE)
  expect_identical(names(d0), c("random_effect", "latent"))
  expect_true(all(is.na(d0$random_effect$std.error)))
  expect_equal(d0$latent$estimate, lt$estimate)
  for (iv in c("union", "closed", "transformed"))
    expect_identical(names(dependence(fit, interval = iv)), c("random_effect", "latent"), label = iv)
  expect_output(print(dp), "random_effect")
})

test_that("Independence copula: count and Gaussian margins; a fit with a serial copula is unchanged", {
  skip_on_cran()   # three fits; the probit fit above is the CRAN test
  # a count margin: the random effect only (no latent table)
  dc <- panel_dyncop_sim(N = 80, T = 3, margin = "poisson", copula = "independence", seed = 2)
  fc <- pf_quiet(panel_dyncop(y ~ x, dc, id = "id", time = "time", margin = "poisson",
                              copula = "independence", n_starts = 1L))$value
  dpc <- dependence(fc)
  expect_identical(names(dpc), "random_effect")
  expect_equal(dpc$random_effect$estimate, coef(fc, scale = "natural")[["sd_b"]])
  expect_true(startsWith(dpc$random_effect$ci.method, "transformed U delta, one-sided"))
  # a fit with a serial copula has no random_effect table (unchanged)
  dg <- panel_dyncop_sim(N = 100, T = 4, margin = "gaussian", seed = 4)
  fg <- pf_quiet(panel_dyncop(y ~ x, dg, id = "id", time = "time", margin = "gaussian",
                              split = "full", n_starts = 1L,
                              control = list(mirror_start = FALSE,
                                             split_threshold = dc_thr100)))$value
  expect_identical(names(dependence(fg, se = FALSE)), c("copula", "latent"))
  # Gaussian margin and independence copula: sd_b and sigma both estimated,
  # so the share (= r1 = r2) is a delta row, inside [0, 1]
  fi <- pf_quiet(panel_dyncop(y ~ x, dg, id = "id", time = "time", margin = "gaussian",
                              copula = "independence", n_starts = 1L))$value
  # (100 four-wave entities, below the entity threshold of split = "auto":
  # "auto" fits the independence copula in the full form whatever the
  # threshold)
  expect_identical(c(fi$split, fi$family), c("full", "independence"))
  di <- dependence(fi)
  expect_identical(names(di), c("random_effect", "latent"))
  expect_equal(di$latent$estimate, rep(di$latent$estimate[3L], 3L))
  expect_true(all(di$latent$ci.method %in% c("delta", "delta, truncated")))
  expect_true(all(di$latent$conf.low >= 0 & di$latent$conf.high <= 1))
})

test_that("Interval cut: the r2 row of the table of split = 'total' is cut to [0, 1]", {
  # mutation test (the space of r2 taken as [-1, 1]): no test had a truncated r2
  # row. r2 = r1^2 + (1 - r1^2) p with p in (0, 1) is a delta row in [0, 1];
  # a very wide interval leaves the space on both sides and is cut
  dg <- panel_dyncop_sim(N = 60, T = 4, margin = "gaussian", seed = 4)
  ft <- pf_quiet(panel_dyncop(y ~ x, dg, id = "id", time = "time", margin = "gaussian",
                              split = "total", n_starts = 1L, nq = 7L,
                              control = list(mirror_start = FALSE, quad_check = FALSE)))$value
  expect_true(ft$regular)
  expect_identical(ft$dyn$path, "total")
  t0 <- dependence(ft)$total
  expect_identical(t0$ci.method, c("transformed", "delta"))
  expect_true(t0$conf.low[2L] > 0 && t0$conf.high[2L] < 1)
  lev <- 1 - 1e-14
  z <- stats::qnorm(1 - (1 - lev) / 2)
  tw <- dependence(ft, level = lev)$total
  expect_lt(tw$estimate[2L] - z * tw$std.error[2L], 0)
  expect_gt(tw$estimate[2L] + z * tw$std.error[2L], 1)
  expect_identical(tw$ci.method[2L], "delta, truncated")
  expect_identical(c(tw$conf.low[2L], tw$conf.high[2L]), c(0, 1))
  # r1 = tanh(z_r1) keeps its transformed interval, inside (-1, 1)
  expect_identical(tw$ci.method[1L], "transformed")
  expect_true(tw$conf.low[1L] > -1 && tw$conf.high[1L] < 1)
  expect_equal(tw$estimate, t0$estimate)
})

# ---- the mode search at a floored start --------------------------------------------------

test_that("Floored start: an entity with a piece at the floor at z = 0 gets its mode (Model C)", {
  # entity 478 of a Poisson and Clayton example of Model C (N = 800, T = 4,
  # seed 2028; counts 9, 100, 76, 215, far above every index at b = 0), with
  # eleven ordinary entities of the same panel; it is the last entity here
  tr <- panel_dyncop_truth("poisson", "clayton")
  d <- panel_dyncop_sim(N = 800, T = 4, truth = tr, seed = 2028)
  d <- d[d$id %in% c(1:11, 478), ]
  expect_identical(d$y[d$id == 478], c(9, 100, 76, 215))
  fx <- dc_fix("poisson", "clayton", T = 4, data = d)
  m <- fx$m
  p <- fx$par$truth
  pp <- .dyncop_unpack(p, m)
  sp <- .dyncop_spec(m, .dyncop_inputs(p, m, pp)[[1L]], NULL, 11L, pp)
  # at z = 0 a piece is at the floor: the gradient of the integrand is 0 there
  expect_gt(.dyncop_seq_ref(sp, 12L, 0, count_floor = TRUE), 0)
  expect_identical(.dyncop_seq_ref(sp, 1L, 0, count_floor = TRUE), 0L)
  ad <- .dyncop_adapt(p, m)
  ar <- .dyncop_adapt(p, m, engine = "R")
  # before: zhat = 0, R = 1 for this entity
  expect_gt(ad$zhat[12L], 1)
  expect_lt(ad$R[12L], 0.5)
  expect_identical(ad$n_fallback, 0L)
  expect_equal(ar$zhat, ad$zhat, tolerance = 1e-4)
  expect_equal(ar$R, ad$R, tolerance = 1e-3)
  # the other entities start at z = 0, as before (their modes are interior)
  expect_true(all(abs(ad$zhat[-12L]) < 3))
  # the contribution no longer moves with the number of nodes, and equals
  # the integral computed by brute force
  ll <- function(nq) {
    m2 <- m
    m2$nq <- nq
    .dyncop_loglik(p, m2, adapt = .dyncop_adapt(p, m2))
  }
  l11 <- ll(11L)
  l41 <- ll(41L)
  expect_lt(max(abs(l11 - l41)), 1e-3)
  g <- function(z) .dyncop_seq_ref(sp, 12L, sp$sdb[12L] * z) + stats::dnorm(z, log = TRUE)
  zz <- seq(-8, 8, by = 0.01)
  v <- g(zz)
  zm <- zz[which.max(v)]
  fI <- function(z) exp(g(z) - max(v))
  I <- stats::integrate(fI, -8, zm, rel.tol = 1e-10, subdivisions = 2000L)$value +
    stats::integrate(fI, zm, 8, rel.tol = 1e-10, subdivisions = 2000L)$value
  expect_equal(l41[12L], log(I) + max(v), tolerance = 1e-5)
  expect_equal(l11[12L], log(I) + max(v), tolerance = 1e-3)
  # no node of the adapted rule is at the floor
  expect_identical(.dyncop_eval(p, m, ad)$n_floor, 0L)
  # the count of floored contributions: with 41 nodes the outer nodes of this
  # entity reach the floored region, where they carry no weight; they are not
  # counted (before: every floored node was, and the fit warned)
  m41 <- m
  m41$nq <- 41L
  a41 <- .dyncop_adapt(p, m41)
  z41 <- a41$zhat[12L] + sqrt(2) * a41$R[12L] * .mcop_gauss_hermite(41L)$x
  expect_gt(sum(.dyncop_seq_ref(sp, 12L, sp$sdb[12L] * z41, count_floor = TRUE)), 0)
  expect_identical(.dyncop_eval(p, m41, a41)$n_floor, 0L)
  # an entity that is floored where its mass is, is counted: the same counts
  # with regressors under which the cells are in the far upper tail of the
  # Clayton chain for every value of the random effect
  d2 <- panel_dyncop_sim(N = 12, T = 4, truth = tr, seed = 7)
  d2$y[d2$id == 3] <- c(9, 100, 76, 215)
  f2 <- dc_fix("poisson", "clayton", T = 4, data = d2)
  a2 <- .dyncop_adapt(f2$par$truth, f2$m)
  expect_identical(c(a2$zhat[3L], a2$R[3L]), c(0, 1))     # floored on the whole grid
  expect_gt(.dyncop_eval(f2$par$truth, f2$m, a2)$n_floor, 0L)
})

test_that("Floored start: an entity with a period contribution at the floor at z = 0 (Model B)", {
  fx <- sim_model(c("negbin", "gaussian"), N = 12, T = 2, seed = 3)
  d <- fx$d
  # a firm with counts in the thousands in a panel of small counts (the
  # employment count of a firm panel); a small alpha makes the tails thin
  d$y1[d$id == 5] <- c(3006, 4242)
  m <- uni_model(d, 1, "negbin")
  p <- stats::setNames(fx$par[m$layout$name], m$layout$name)
  expect_false(anyNA(p))
  p[["y1:log_alpha"]] <- log(0.04)
  pp <- .mcop_unpack(p, m)
  l0 <- .mcop_logl_rows(m, pp, seq_len(m$n), matrix(0, m$n, 1L))
  expect_true(any(l0[m$g == 5L] <= .mcop_floor))
  expect_false(any(l0[m$g != 5L] <= .mcop_floor))
  ad <- pf_quiet(.mcop_adapt(p, m))$value
  ar <- pf_quiet(.mcop_adapt(p, m, engine = "R"))$value
  # before: zhat = 0, R = 1 for this entity
  expect_gt(abs(ad$zhat[5L, 1L]), 1)
  expect_lt(ad$R[1L, 1L, 5L], 0.5)
  expect_equal(ar$zhat, ad$zhat, tolerance = 1e-4)
  expect_equal(as.vector(ar$R), as.vector(ad$R), tolerance = 1e-3)
  ll <- function(nq) as.vector(pf_quiet(.mcop_loglik(p, m, nq = nq, adapt = ad))$value)
  expect_lt(max(abs(ll(7L) - ll(31L))), 1e-3)
  # the warnings of R's pnbinom() on underflow are muffled, others pass
  q <- pf_quiet(.mcop_loglik(p, m, nq = 7L, adapt = .mcop_adapt_identity(m), adaptive = FALSE))
  expect_false(any(grepl("underflow", q$warnings, fixed = TRUE)))
  expect_warning(.mcop_no_longjmp(warning("another warning")), "another warning")
  expect_no_warning(.mcop_no_longjmp(warning("pbeta(*, log.p=TRUE) -> bpser(a=1, b=2, x=0.5,...) underflow to -Inf")))
})

test_that("Floored start: the grid start in two dimensions (cpp = R reference)", {
  fx <- sim_model(c("negbin", "gaussian"), N = 10, T = 2, seed = 4)
  d <- fx$d
  d$y1[d$id == 2] <- c(2500, 3100)
  m <- .mcop_model_df(d, "id", "time", c("y1", "y2"), c("x1", "x2"), c("negbin", "gaussian"))
  p <- fx$par[m$layout$name]
  p[["y1:log_alpha"]] <- log(0.04)
  ad <- pf_quiet(.mcop_adapt(p, m))$value
  ar <- pf_quiet(.mcop_adapt(p, m, engine = "R"))$value
  expect_gt(max(abs(ad$zhat[2L, ])), 1)
  expect_equal(ar$zhat, ad$zhat, tolerance = 1e-3)
  expect_identical(ad$n_fallback, 0L)
  ll <- function(nq) as.vector(pf_quiet(.mcop_loglik(p, m, nq = nq, adapt = ad))$value)
  expect_lt(max(abs(ll(9L) - ll(25L))), 1e-3)
})

test_that("Floored start: a Poisson and Clayton example of Model C passes its node check", {
  skip_on_cran()
  tr <- panel_dyncop_truth("poisson", "clayton")
  d <- panel_dyncop_sim(N = 800, T = 4, truth = tr, seed = 2028)
  expect_identical(max(d$y), 215)
  # at the truth the log-likelihood moved by 3.1 between 11 and 23 nodes
  # (-3564.035, -3567.132; 47 nodes -3565.544; 95 nodes -3564.662)
  fs <- panel_frame(y ~ x, d, "id", "time")
  m <- .dyncop_prepare(.dyncop_model(fs, "poisson", copula = "clayton", nq = 11L, quiet = TRUE),
                       "full")
  p <- stats::setNames(tr$link[m$layout$name] * m$layout$scale, m$layout$name)
  ll <- vapply(c(11L, 23L, 47L), function(nq) {
    m2 <- m
    m2$nq <- nq
    sum(.dyncop_loglik(p, m2, adapt = .dyncop_adapt(p, m2)))
  }, 0)
  expect_lt(diff(range(ll)), 1e-3)
  expect_equal(ll[3L], -3564.674, tolerance = 1e-6)
  # no floored contribution with weight, also with 47 nodes
  m47 <- m
  m47$nq <- 47L
  a47 <- .dyncop_adapt(p, m47)
  expect_identical(.dyncop_eval(p, m47, a47)$n_floor, 0L)
  message(sprintf("Summary: Model C Poisson/Clayton at the truth, 11, 23, 47 nodes: %s",
                  paste(format(ll, digits = 10), collapse = ", ")))
})

# ---- contributions at the floor at the estimate, Models B and D --------------------------

test_that("Floor count: the count of floored contributions of Model B follows the rule of Model C", {
  # the number of floored node rows of a K = 1 model, every node counted (the
  # count of earlier versions)
  raw_count <- function(p, m, nq, ad) {
    pp <- .mcop_unpack(p, m)
    gh <- .mcop_gauss_hermite(nq)
    n <- 0L
    for (q in seq_len(nq)) {
      Z <- ad$zhat + sqrt(2) * ad$R[1L, 1L, ] * gh$x[q]
      ll <- pf_quiet(.mcop_logl_rows(m, pp, seq_len(m$n), (Z %*% t(pp$Lambda))[m$g, , drop = FALSE]))
      n <- n + sum(ll$value <= .mcop_floor)
    }
    n
  }
  both <- function(p, m, nq, ad, ...) {
    a <- pf_quiet(.mcop_loglik(p, m, nq = nq, adapt = ad, ...))$value
    b <- pf_quiet(.mcop_loglik(p, m, nq = nq, adapt = ad, engine = "R", ...))$value
    expect_equal(as.vector(a), as.vector(b), tolerance = 1e-10)
    expect_identical(as.integer(attr(a, "n_floor")), as.integer(attr(b, "n_floor")))
    as.integer(attr(a, "n_floor"))
  }
  fx <- sim_model(c("poisson", "gaussian"), N = 12, T = 2, seed = 3)
  # (a) an entity with counts in the thousands: its mode is found, and
  # with 61 nodes the outer nodes reach the floored region, where they carry
  # no weight: not counted (before: 11)
  d <- fx$d
  d$y1[d$id == 5] <- c(3006, 4242)
  m <- uni_model(d, 1, "poisson")
  p <- stats::setNames(fx$par[m$layout$name], m$layout$name)
  ad <- pf_quiet(.mcop_adapt(p, m))$value
  expect_gt(raw_count(p, m, 61L, ad), 0L)
  expect_identical(both(p, m, 61L, ad), 0L)
  expect_identical(both(p, m, 7L, ad), 0L)
  # (b) an entity with the counts 0 and 5000: for every value of its random
  # effect one of the two is below the floor, so it is floored where its
  # mass is. Its nodes carry weight and are counted, by both engines
  d2 <- fx$d
  d2$y1[d2$id == 5] <- c(0, 5000)
  m2 <- uni_model(d2, 1, "poisson")
  ad2 <- pf_quiet(.mcop_adapt(p, m2))$value
  n7 <- both(p, m2, 7L, ad2)
  expect_identical(n7, 7L)                    # one floored piece at each node
  expect_identical(raw_count(p, m2, 7L, ad2), 7L)
  n31 <- both(p, m2, 31L, ad2)
  expect_gt(n31, 0L)
  expect_lt(n31, raw_count(p, m2, 31L, ad2))  # the far nodes carry no weight
  # the non-adaptive rule at an entity floored on the whole grid: every node
  mi <- .mcop_adapt_identity(m)
  expect_identical(both(p, m, 7L, mi, adaptive = FALSE), 14L)
  # without a floored piece the count is 0
  m0 <- uni_model(fx$d, 1, "poisson")
  expect_identical(both(p, m0, 7L, pf_quiet(.mcop_adapt(p, m0))$value), 0L)
  expect_identical(.mcop_floor_warning(0L), character(0))
  expect_identical(.mcop_floor_warning(NA_integer_), character(0))
  # the number counts values at quadrature nodes, not periods (the 7
  # above are one period of one entity), and the messages say so
  w3 <- .mcop_floor_warning(3L)
  expect_true(startsWith(w3, paste0("3 value(s) of period contributions at quadrature nodes are ",
                                    "at the floor 1e-300 at the estimate (")))
  expect_match(w3, "a period at the floor counts once for each node of its entity that carries",
               fixed = TRUE)
  expect_match(w3, "fit$quad$n_floor", fixed = TRUE)
  expect_false(grepl("period contribution(s)", w3, fixed = TRUE))
  wc <- .dyncop_floor_warning(12L)
  expect_true(startsWith(wc, paste0("12 value(s) of pieces of sequence contributions at ",
                                    "quadrature nodes are at the floor 1e-300 at the estimate (")))
  expect_match(wc, "a piece at the floor counts once for each node", fixed = TRUE)
  expect_match(wc, "fit$quad$n_floor", fixed = TRUE)
  expect_identical(.dyncop_floor_warning(0L), character(0))
  expect_identical(.dyncop_floor_warning(NULL), character(0))
})

test_that("Floor count: a panel_dyncop() fit takes its floor warning from .dyncop_floor_warning()", {
  # No small panel has a floored piece at its estimate (the lag of a very
  # large count is a regressor of the next period, so the fit adapts). The
  # stand-in shows that the fit hands its count to the function and reports
  # what the function returns
  testthat::local_mocked_bindings(.dyncop_floor_warning = function(n_floor)
    sprintf("stand-in: n_floor = %d", n_floor), .package = "PanelAI")
  d <- panel_dyncop_sim(N = 30, T = 3, margin = "gaussian", copula = "independence", seed = 2)
  q <- pf_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                             copula = "independence", n_starts = 1L))
  expect_identical(q$value$quad$n_floor, 0L)
  expect_true("stand-in: n_floor = 0" %in% q$value$warnings)
  expect_true("stand-in: n_floor = 0" %in% q$warnings)
})

test_that("Floor count: panel_mcopula() and panel_cfcop() warn on contributions at the floor", {
  skip_on_cran()   # 1.9 s in CRAN mode
  # Model B, one outcome: a firm with the counts 0 and 5000 in a panel of
  # small counts. Its contribution is a constant where its mass is, so the
  # node check cannot see it; the count and the warning do
  d <- panel_mcopula_sim(N = 40, T = 2, margins = c("poisson", "gaussian"), seed = 3)
  fitB <- function(dd) pf_quiet(panel_mcopula(y1 ~ x1 + x2, dd, id = "id", time = "time",
                                              margins = "poisson", n_starts = c(margin = 1)))
  q0 <- fitB(d)
  expect_identical(q0$value$quad$n_floor, 0L)
  expect_false(any(grepl("at the floor", q0$warnings, fixed = TRUE)))
  expect_false(any(grepl("at the floor", utils::capture.output(print(summary(q0$value))))))
  d$y1[d$id == 5] <- c(0, 5000)
  q <- fitB(d)
  nf <- q$value$quad$n_floor
  expect_gt(nf, 0L)
  expect_identical(sum(grepl("at quadrature nodes are at the floor 1e-300 at the estimate",
                             q$warnings, fixed = TRUE)), 1L)
  expect_true(any(startsWith(q$warnings, paste0(nf, " value(s) of period contributions at "))))
  # one period of one firm is at the floor: the count is that of the nodes
  expect_identical(nf, as.integer(q$value$quad$nq))
  expect_true(any(grepl("fit$quad$n_floor", q$value$warnings, fixed = TRUE)))
  expect_output(print(summary(q$value)),
                paste0("Note: ", nf, " value(s) of period contributions at quadrature nodes at ",
                       "the floor 1e-300 at the estimate."), fixed = TRUE)
  # summary() of a fit with one outcome reads the runs of its stage (before:
  # an empty run table, and print() stopped when the fit was not regular)
  sm <- summary(q$value)
  expect_false(q$value$regular)
  expect_gte(sm$diagnostics$n_runs, 1L)
  expect_true(nzchar(sm$diagnostics$boundary))
  expect_output(print(sm), "WARNING: no regular maximum (", fixed = TRUE)
  s0 <- summary(q0$value)
  expect_gte(s0$diagnostics$n_runs, 1L)
  expect_identical(s0$diagnostics$n_regular, sum(q0$value$runs$regular))
  expect_output(print(s0), "Diagnostics of the reported run: code 0")
  # the reported run is recorded, and the diagnostics are its own
  rr <- q0$value$reported_run
  expect_identical(rr$stage, "margin")
  expect_true(rr$run %in% q0$value$runs$run)
  expect_equal(q0$value$runs$loglik[q0$value$runs$run == rr$run], q0$value$loglik)
  expect_identical(s0$diagnostics$max_score,
                   q0$value$runs$max_score[q0$value$runs$run == rr$run])
  # after an adopted boundary refit (true sd_b = 0) it is a refit run "b<i>",
  # not the interior run with the higher log-likelihood
  db <- panel_mcopula_sim(N = 60, T = 2, margins = c("gaussian", "gaussian"), seed = 1)
  fb <- NULL
  for (sd in 2:8) {
    # an outcome without an entity effect (seed 2 ends at the boundary)
    db$y1 <- 1 + 0.8 * db$x1 - 0.5 * db$x2 + .mcop_with_seed(sd, stats::rnorm(nrow(db)))
    fb <- pf_quiet(panel_mcopula(y1 ~ x1 + x2, db, id = "id", time = "time",
                                 margins = "gaussian", n_starts = c(margin = 1)))$value
    if (length(fb$re_boundary)) break
  }
  expect_identical(fb$re_boundary, "y1")
  expect_true(all(c("s1", "b1") %in% fb$runs$run))
  expect_match(fb$reported_run$run, "^b[0-9]+$")
  sb <- summary(fb)
  rb <- fb$runs[fb$runs$run == fb$reported_run$run, ]
  expect_equal(rb$loglik, fb$loglik)
  expect_identical(sb$diagnostics$max_score, rb$max_score)
  expect_identical(sb$diagnostics$n_runs, sum(grepl("^b[0-9]+$", fb$runs$run)))
  # the underflow warnings of R's ppois() stay muffled: this warning is the
  # symptom that is left
  expect_false(any(grepl("underflow", q$warnings, fixed = TRUE)))
  # Model D stores the count (new) and warns as well
  dd <- panel_cfcop_sim(N = 60, T = 3, margins = "poisson", seed = 11)
  fitD <- function(x) pf_quiet(panel_cfcop(y1 ~ x + z, x, id = "id", time = "time", endog = "x",
                                           instruments = "q", margins = "poisson", vcov = "naive",
                                           n_starts = c(margin = 1), control = list(diag_R = 0L)))
  qd0 <- fitD(dd)
  expect_identical(qd0$value$quad$n_floor, 0L)
  expect_false(any(grepl("at the floor", qd0$warnings, fixed = TRUE)))
  dd$y1[dd$id == 7] <- c(0, 0, 5000)
  qd <- fitD(dd)
  expect_gt(qd$value$quad$n_floor, 0L)
  expect_identical(sum(grepl("at quadrature nodes are at the floor 1e-300 at the estimate",
                             qd$warnings, fixed = TRUE)), 1L)
  expect_output(print(summary(qd$value)),
                "of period contributions at quadrature nodes at the floor 1e-300", fixed = TRUE)
})

test_that("Floor count: the joint fit (K = 2) of panel_mcopula() warns too", {
  skip_on_cran()
  d <- panel_mcopula_sim(N = 40, T = 2, margins = c("poisson", "gaussian"), seed = 3)
  d$y1[d$id == 5] <- c(0, 5000)
  q <- pf_quiet(panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
                              margins = c("poisson", "gaussian"),
                              n_starts = c(margin = 1, dep = 1)))
  expect_gt(q$value$quad$n_floor, 0L)
  expect_identical(sum(grepl("at quadrature nodes are at the floor 1e-300 at the estimate",
                             q$warnings, fixed = TRUE)), 1L)
  expect_output(print(summary(q$value)),
                "of period contributions at quadrature nodes at the floor 1e-300", fixed = TRUE)
  # one period of one firm at the floor, two random effects: nq^2 values
  expect_lte(q$value$quad$n_floor, q$value$quad$nq^2)
  # full ML, K = 2 of Model D
  dd <- panel_cfcop_sim(N = 60, T = 3, margins = c("poisson", "gaussian"), copula = "gaussian",
                        seed = 11)
  dd$y1[dd$id == 7] <- c(0, 0, 5000)
  for (mt in c("ifm", "ml")) {
    qd <- pf_quiet(panel_cfcop(cbind(y1, y2) ~ x + z, dd, id = "id", time = "time", endog = "x",
                               instruments = "q", margins = c("poisson", "gaussian"),
                               copula = "gaussian", method = mt, vcov = "naive",
                               n_starts = c(margin = 1, dep = 1, ml = 1),
                               control = list(diag_R = 0L)))
    expect_gt(qd$value$quad$n_floor, 0L, label = mt)
    expect_true(any(grepl("are at the floor 1e-300", qd$warnings, fixed = TRUE)), label = mt)
  }
})
