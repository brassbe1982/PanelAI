# Timing: times of one call of the compiled likelihood with value and
# analytic gradient, recorded with message(), at N = 200, T = 3, nq = 7. The
# timing targets are 10 s per call for K = 2 at N = 2000, T = 4 and 90 s for
# K = 3 with a discrete pivot at N = 1000, T = 3, nq = 5 (one thread). The
# assertions are loose bounds (machine-dependent).

time_call <- function(expr) as.numeric(system.time(expr)[["elapsed"]])

test_that("timing of value + gradient (K = 2; K = 3 with a discrete pivot)", {
  skip_on_cran()
  for (d in list(list(c("gaussian", "probit"), "gaussian", 0),
                 list(c("tobit", "negbin"), "clayton", 180),
                 list(c("poisson", "oprobit"), "frank", 0))) {
    x <- sim_model(d[[1]], d[[2]], d[[3]], N = 200, T = 3, seed = 7)
    ad <- .mcop_adapt(x$par, x$m)
    t1 <- time_call(g1 <- .mcop_gradient(x$par, x$m, nq = 7, adaptive = FALSE))
    t2 <- time_call(g2 <- .mcop_gradient(x$par, x$m, nq = 7, adapt = ad))
    expect_true(all(is.finite(c(g1, g2))))
    expect_lt(max(t1, t2), 30)
    message(sprintf("Summary: Model B timing, K = 2 %s/%s %s, N = 200, T = 3, nq = 7: value + gradient %.2f s (non-adaptive), %.2f s (adaptive)",
                    d[[1]][1], d[[1]][2], d[[2]], t1, t2))
  }
  x <- sim_model(c("probit", "oprobit", "poisson"),
                 list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank"), pivot = 2,
                 N = 200, T = 3, seed = 7)
  ta <- time_call(ad <- .mcop_adapt(x$par, x$m))
  t1 <- time_call(g1 <- .mcop_gradient(x$par, x$m, nq = 7, adaptive = FALSE))
  t2 <- time_call(g2 <- .mcop_gradient(x$par, x$m, nq = 7, adapt = ad))
  expect_true(all(is.finite(c(g1, g2))))
  expect_lt(max(t1, t2), 900)
  message(sprintf("Summary: Model B timing, K = 3 discrete pivot (probit/oprobit/poisson, Clayton-Gumbel-Frank vine), N = 200, T = 3, nq = 7: value + gradient %.1f s (non-adaptive), %.1f s (adaptive; mode search %.1f s)",
                  t1, t2, ta))
})

test_that("the kernel's own numerics agree with R's (src/mathfn.h)", {
  set.seed(42)
  rel <- function(m, floor = 1e-300) {
    ok <- is.finite(m[, 2])
    expect_identical(is.finite(m[, 1]), ok)
    max(abs(m[ok, 1] - m[ok, 2]) / pmax(abs(m[ok, 2]), floor))
  }
  x <- c(runif(2e4, -745, 709), rnorm(2e4), 0, -1e-20, 708.9)
  expect_lt(rel(.mcop_mathfn_cpp(0L, x, 0)), 5e-16)
  y <- c(exp(runif(2e4, -700, 700)), runif(2e4, 0.5, 2), 1)
  expect_lt(rel(.mcop_mathfn_cpp(1L, y, 0)), 5e-16)
  z <- c(runif(2e4, -0.999, 5), rnorm(2e4) * 1e-6, -0.2929, 0.4142, 1e-20)
  expect_lt(rel(.mcop_mathfn_cpp(2L, z, 0)), 5e-16)
  w <- c(runif(2e4, -50, 50), rnorm(2e4) * 1e-4, 0.3466, -0.3466)
  expect_lt(rel(.mcop_mathfn_cpp(3L, w, 0)), 1e-15)
  v <- c(runif(2e4, -38, 9), rnorm(2e4))
  expect_lt(rel(.mcop_mathfn_cpp(4L, v, 0)), 2e-15)
  expect_lt(rel(.mcop_mathfn_cpp(5L, v, 0)), 2e-15)
  lp <- c(-exp(runif(2e4, -40, log(700))), log(runif(2e4)))
  m <- .mcop_mathfn_cpp(6L, lp, 0)
  expect_lt(max(abs(m[, 1] - m[, 2]) / pmax(abs(m[, 2]), 1)), 1e-14)
  g <- c(exp(runif(2e4, -10, 6)), runif(2e4, 1, 30))
  m <- .mcop_mathfn_cpp(7L, g, 0)
  expect_lt(max(abs(m[, 1] - m[, 2]) / pmax(abs(m[, 2]), 1)), 1e-14)
  m <- .mcop_mathfn_cpp(8L, g, 0)
  expect_lt(max(abs(m[, 1] - m[, 2]) / pmax(abs(m[, 2]), 1)), 1e-14)
  for (df in c(2.01, 3, 5.3, 9.7, 30, 200)) {
    t <- c(-exp(runif(5e3, -10, log(1e6))), runif(5e3, -3, 3), 0)
    expect_lt(rel(.mcop_mathfn_cpp(9L, t, df)), 1e-13)
    expect_lt(rel(.mcop_mathfn_cpp(11L, t, df)), 1e-14)
    # quantiles over the range of the pivot nodes (|z| <= 8.3); R's qt is
    # itself accurate to about 1e-12 relative there
    lq <- c(-exp(runif(5e3, -30, log(40))), log(runif(5e3, 1e-6, 0.5)))
    m <- .mcop_mathfn_cpp(10L, lq, df)
    expect_lt(max(abs(m[, 1] - m[, 2]) / pmax(abs(m[, 2]), 1)), 1e-11)
  }
})

test_that("results do not depend on the number of threads", {
  skip_if_not(isTRUE(.mcop_omp_info()$openmp), "no OpenMP")
  run <- function(x, th, nq) {
    op <- options(PanelAI.threads = th)
    on.exit(options(op))
    .mcop_loglik(x$par, x$m, nq = nq, engine = "cpp", gradient = TRUE)
  }
  x <- sim_model(c("probit", "oprobit", "poisson"),
                 list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank"), pivot = 2,
                 N = 6, T = 3, seed = 3)
  a <- run(x, 1L, 3L)
  b <- run(x, 2L, 3L)
  expect_identical(as.numeric(a), as.numeric(b))
  expect_identical(attr(a, "scores"), attr(b, "scores"))
  x2 <- sim_model(c("probit", "poisson"), "t", N = 10, T = 3, seed = 3)
  a <- run(x2, 1L, 5L)
  b <- run(x2, 2L, 5L)
  expect_identical(as.numeric(a), as.numeric(b))
  expect_identical(attr(a, "scores"), attr(b, "scores"))
  # the thread count: 1 under R CMD check, never more than OMP_THREAD_LIMIT
  expect_identical(.mcop_threads(3L) <= max(1L, .mcop_omp_info()$thread_limit), TRUE)
  old <- Sys.getenv("OMP_THREAD_LIMIT", NA)
  Sys.setenv(OMP_THREAD_LIMIT = "1")
  expect_identical(.mcop_threads(4L), 1L)
  if (is.na(old)) Sys.unsetenv("OMP_THREAD_LIMIT") else Sys.setenv(OMP_THREAD_LIMIT = old)
  withr_env <- Sys.getenv("_R_CHECK_PACKAGE_NAME_", NA)
  Sys.setenv("_R_CHECK_PACKAGE_NAME_" = "PanelAI")
  op <- options(PanelAI.threads = NULL)
  expect_identical(.mcop_threads(NULL), 1L)
  options(op)
  if (is.na(withr_env)) Sys.unsetenv("_R_CHECK_PACKAGE_NAME_") else
    Sys.setenv("_R_CHECK_PACKAGE_NAME_" = withr_env)
  expect_error(.mcop_threads(0L), "positive integer")
})

test_that("the default is 2 threads outside R CMD check, for Models B, C and D", {
  # outside R CMD check: the variables that mark a check are cleared for the test
  vars <- c("_R_CHECK_PACKAGE_NAME_", "_R_CHECK_LIMIT_CORES_", "OMP_THREAD_LIMIT")
  old <- Sys.getenv(vars, NA, names = TRUE)
  on.exit(for (v in vars) if (is.na(old[[v]])) Sys.unsetenv(v) else
    do.call(Sys.setenv, stats::setNames(list(old[[v]]), v)), add = TRUE)
  Sys.unsetenv(vars)
  op <- options(PanelAI.threads = NULL)
  on.exit(options(op), add = TRUE)
  info <- .mcop_omp_info()
  expected <- if (isTRUE(info$openmp))
    min(2L, max(1L, as.integer(info$procs)), max(1L, as.integer(info$thread_limit))) else 1L
  expect_identical(.mcop_threads(NULL), as.integer(expected))
  expect_identical(.mcop_control(list())$threads, as.integer(expected))
  # an explicit value and the option are kept (up to the limits of OpenMP)
  if (isTRUE(info$openmp) && info$procs >= 3L && info$thread_limit >= 3L) {
    expect_identical(.mcop_threads(3L), 3L)
    options(PanelAI.threads = 3L)
    expect_identical(.mcop_threads(NULL), 3L)
    expect_identical(.mcop_control(list())$threads, 3L)
    expect_identical(.mcop_control(list(threads = 1L))$threads, 1L)
    options(PanelAI.threads = NULL)
  }
  # Models C and D resolve their default through the same rule: the argument
  # `threads` exists and its default is NULL (`$` alone would also give NULL
  # for a missing argument)
  for (f in list(panel_dyncop, panel_cfcop, fit_dyncop, fit_cfcop)) {
    expect_true("threads" %in% names(formals(f)))
    expect_null(formals(f)$threads)
  }
})

test_that("Model C and D fits use the default of 2 threads outside R CMD check", {
  skip_on_cran()   # runs compiled code on two threads
  vars <- c("_R_CHECK_PACKAGE_NAME_", "_R_CHECK_LIMIT_CORES_", "OMP_THREAD_LIMIT")
  old <- Sys.getenv(vars, NA, names = TRUE)
  on.exit(for (v in vars) if (is.na(old[[v]])) Sys.unsetenv(v) else
    do.call(Sys.setenv, stats::setNames(list(old[[v]]), v)), add = TRUE)
  Sys.unsetenv(vars)
  withr::local_options(list(PanelAI.threads = NULL))
  info <- .mcop_omp_info()
  expected <- as.integer(if (isTRUE(info$openmp))
    min(2L, max(1L, as.integer(info$procs)), max(1L, as.integer(info$thread_limit))) else 1L)
  # Model D (about 1.5 s): the thread count used is stored in fit$control
  d <- panel_cfcop_sim(N = 150, T = 3, margins = "gaussian", seed = 1)
  fd <- suppressWarnings(suppressMessages(panel_cfcop(
    y1 ~ x + z, d, id = "id", time = "time", endog = "x", instruments = "q",
    margins = "gaussian", vcov = "naive")))
  expect_identical(fd$control$threads, expected)
  # Model C (about 0.5 s): the thread count is stored in the model, fit$dyn
  dc <- panel_dyncop_sim(N = 100, T = 4, truth = panel_dyncop_truth("gaussian"), seed = 1)
  fc <- suppressWarnings(suppressMessages(panel_dyncop(
    y ~ x, dc, id = "id", time = "time", margin = "gaussian", n_starts = 1)))
  expect_identical(fc$dyn$threads, expected)
  # the option is unchanged by the fits
  expect_null(getOption("PanelAI.threads"))
})
