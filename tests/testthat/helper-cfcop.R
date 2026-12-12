# Helpers for the Model D tests.

.cfcop_fit_cache <- new.env(parent = emptyenv())

cf_cached <- function(key, expr) {
  if (!exists(key, envir = .cfcop_fit_cache, inherits = FALSE))
    assign(key, suppressWarnings(suppressMessages(force(expr))), envir = .cfcop_fit_cache)
  get(key, envir = .cfcop_fit_cache, inherits = FALSE)
}

# Fit of a simulated Model D panel; quiet by default.
cf_fit <- function(d, margins, ..., f = NULL, quiet = TRUE) {
  K <- length(margins)
  if (is.null(f)) f <- stats::as.formula(paste0(if (K == 1L) "y1" else "cbind(y1, y2)",
                                                " ~ x + z"))
  run <- function() panel_cfcop(f, d, id = "id", time = "time", endog = "x",
                                margins = margins, ...)
  if (quiet) suppressWarnings(suppressMessages(run())) else run()
}

# Prepared data and internal Model B objects of a simulated panel (no fit).
cf_setup <- function(d, margins, link = "gaussian", copula = "independence",
                     instruments = "q", f = NULL, re = "correlated", ...) {
  K <- length(margins)
  if (is.null(f)) f <- stats::as.formula(paste0(if (K == 1L) "y1" else "cbind(y1, y2)",
                                                " ~ x + z"))
  fs <- panel_frame(f, d, "id", "time", multivariate = TRUE)
  spec <- .cfcop_spec(fs$formula, NULL, "id", "time", "x", instruments, FALSE, FALSE,
                      margins, link, copula, 0, "within", "Ti", "none", re, "ifm", NULL,
                      TRUE, NULL, 1L, NULL, 5L, list(...), K)
  prep <- suppressMessages(.cfcop_prepare(fs$data, spec))
  list(spec = spec, prep = prep, mods = .cfcop_models(prep, spec))
}

# A parameter vector of the internal joint model: truth-like values.
cf_par <- function(model, rho = 0.4, cop = 0.3) {
  lay <- model$layout
  p <- stats::setNames(numeric(nrow(lay)), lay$name)
  set.seed(5)
  jc <- lay$type == "coef"
  p[jc] <- round(stats::rnorm(sum(jc), 0, 0.3), 2)
  p[lay$type == "log_sd_b"] <- log(0.7)
  p[lay$type == "log_sigma"] <- log(1.2)
  p[lay$type == "log_alpha"] <- log(0.5)
  p[lay$type == "cut1"] <- -0.5
  p[lay$type == "log_dcut"] <- log(0.8)
  p[lay$type == "re_z"] <- atanh(0.3)
  for (j in which(lay$block == "cop")) {
    fam <- .mcop_pair_family(model, lay$pair[j])$family
    v <- if (lay$pair[j] %in% c("tree2")) cop else rho
    p[j] <- .mcop_cop_link1(fam, if (fam == "gaussian") v else
      .mcop_tau_inverse(fam, (2 / pi) * asin(v)))
  }
  fx <- .cfcop_fixed_ctrl(model)
  p[names(fx)] <- fx
  p
}

# Within transform by entity.
wtf <- function(v, g) v - stats::ave(v, g)

# Small fits shared by the CRAN-light tests.
cf_gauss <- function() cf_cached("gauss", {
  d <- panel_cfcop_sim(N = 150, T = 3, margins = "gaussian", rho_x = 0.5,
                       e_dist = "exponential", seed = 101)
  list(d = d, fit = cf_fit(d, "gaussian", instruments = "q", vcov = "analytic",
                           n_starts = c(margin = 1), control = list(diag_R = 49L)))
})

cf_probit <- function() cf_cached("probit", {
  d <- panel_cfcop_sim(N = 150, T = 3, margins = "probit", rho_x = 0.5,
                       e_dist = "chi2_3", seed = 102)
  list(d = d, fit = cf_fit(d, "probit", instruments = "q", vcov = "analytic",
                           n_starts = c(margin = 1), control = list(diag_R = 49L)))
})
