# Helpers for the Model B estimator tests.

# Small fits shared by several test files, computed once per test run.
.mcop_fit_cache <- new.env(parent = emptyenv())

cached_fit <- function(key, expr) {
  if (!exists(key, envir = .mcop_fit_cache, inherits = FALSE))
    assign(key, suppressMessages(force(expr)), envir = .mcop_fit_cache)
  get(key, envir = .mcop_fit_cache, inherits = FALSE)
}

# Simulated panel with true values from panel_mcopula_truth().
sim_panel <- function(margins, copula = "gaussian", rotation = 0, pivot = 2, N = 100,
                      T = 3, seed = 1, natural = NULL, unbalanced = FALSE) {
  tr <- panel_mcopula_truth(margins, copula, rotation, pivot, natural = natural)
  panel_mcopula_sim(N, T, truth = tr, unbalanced = unbalanced, seed = seed)
}

# Fit of the simulated panel with the formula cbind(y1, ..., yK) ~ x1 + x2.
fit_sim <- function(d, margins, ..., quiet = TRUE) {
  K <- length(margins)
  f <- stats::as.formula(paste0(if (K == 1L) "y1" else
    paste0("cbind(", paste0("y", seq_len(K), collapse = ", "), ")"), " ~ x1 + x2"))
  run <- function() panel_mcopula(f, d, id = "id", time = "time", margins = margins, ...)
  if (quiet) suppressMessages(run()) else run()
}

# Truth on the reported link scale, in the order of coef(fit).
truth_of <- function(d, fit) {
  tr <- attr(d, "truth")$link
  tr[names(coef(fit))]
}

# z-scores of the estimates against the truth.
zscores <- function(d, fit) {
  (coef(fit) - truth_of(d, fit)) / sqrt(diag(vcov(fit)))
}

# The fits used by the CRAN-light tests.
fit_gp <- function() cached_fit("gp", {
  d <- sim_panel(c("gaussian", "probit"), "gaussian", N = 120, T = 3, seed = 11)
  list(d = d, fit = fit_sim(d, c("gaussian", "probit"), n_starts = c(margin = 1, dep = 1)))
})

# Clayton, a small panel with strong dependence (1.2 s): tau 0.62, lambda_L
# 0.81, link-scale standard error of log(theta) 0.70 (tests of the interval rules)
fit_gc <- function() cached_fit("gc", {
  d <- sim_panel(c("gaussian", "probit"), "clayton", N = 40, T = 2, seed = 5)
  list(d = d, fit = fit_sim(d, c("gaussian", "probit"), copula = "clayton",
                            n_starts = c(margin = 1, dep = 1),
                            control = list(quad_check = FALSE)))
})

fit_pp <- function() cached_fit("pp", {
  d <- sim_panel(c("probit", "probit"), "gaussian", N = 120, T = 3, seed = 12)
  list(d = d, fit = fit_sim(d, c("probit", "probit"), n_starts = c(margin = 1, dep = 1)))
})

# The four intervals of dependence() are nested in every row of a fit,
# "transformed" inside "closed" inside "onesided" (the default) inside "union",
# and the same rows have an interval under the four. `dep`: a function of
# `interval` that returns one table of dependence(). Returns the four tables.
expect_nested_intervals <- function(dep, label = "") {
  D <- lapply(c(t = "transformed", b = "closed", p = "onesided", u = "union"), dep)
  ok <- is.finite(D$t$conf.low) & is.finite(D$t$conf.high)
  inside <- function(a, b)
    all((a$conf.low >= b$conf.low - 1e-12 & a$conf.high <= b$conf.high + 1e-12)[ok])
  for (nm in c("b", "p", "u")) {
    testthat::expect_identical(is.finite(D[[nm]]$conf.low) & is.finite(D[[nm]]$conf.high), ok,
                               label = paste(label, "rows with an interval,", nm))
    testthat::expect_identical(D[[nm]]$estimate, D$t$estimate, label = paste(label, "estimate,", nm))
    testthat::expect_identical(D[[nm]]$std.error, D$t$std.error,
                               label = paste(label, "std.error,", nm))
  }
  testthat::expect_true(inside(D$t, D$b), label = paste(label, "transformed inside (b)"))
  testthat::expect_true(inside(D$b, D$p), label = paste(label, "(b) inside (d')"))
  testthat::expect_true(inside(D$p, D$u), label = paste(label, "(d') inside (d)"))
  invisible(D)
}
