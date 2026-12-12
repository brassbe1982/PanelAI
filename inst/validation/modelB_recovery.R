# Model B estimator validation: recovery of the true values in one large
# sample per design ("b22") and a Monte Carlo study with two outcomes ("b23").
#
# Run from the package source directory with the package loaded, e.g.
#   Rscript -e 'devtools::load_all(); source("inst/validation/modelB_recovery.R")'
# Environment variables:
#   PANELAI_VAL = "b22" (truth recovery, one sample per design, full size),
#                 "b23" (Monte Carlo, K = 2), or "both" (default "b22")
#   PANELAI_VAL_R  Monte Carlo replications (default 200)
#   PANELAI_VAL_OUT output directory (default: tempdir())
# Results are written as CSV files; nothing is read from outside the package.
# These runs take hours; they are not part of the test suite.

val <- Sys.getenv("PANELAI_VAL", "b22")
out <- Sys.getenv("PANELAI_VAL_OUT", tempdir())
R <- as.integer(Sys.getenv("PANELAI_VAL_R", "200"))

fit_design <- function(d, margins, copula, rotation = 0, pivot = NULL, method = "ml",
                       n_starts = NULL) {
  K <- length(margins)
  f <- stats::as.formula(paste0("cbind(", paste0("y", seq_len(K), collapse = ", "),
                                ") ~ x1 + x2"))
  suppressMessages(panel_mcopula(f, d, id = "id", time = "time", margins = margins,
                                 copula = copula, rotation = rotation, pivot = pivot,
                                 method = method, n_starts = n_starts))
}

designs22 <- list(
  list(m = c("gaussian", "probit"), c = "gaussian", r = 0, N = 2000, T = 4, ml = TRUE),
  list(m = c("probit", "poisson"), c = "frank", r = 0, N = 2000, T = 4, ml = TRUE),
  list(m = c("tobit", "negbin"), c = "clayton", r = 180, N = 2000, T = 4, ml = TRUE),
  list(m = c("oprobit", "gaussian"), c = "gumbel", r = 0, N = 2000, T = 4, ml = TRUE),
  list(m = c("probit", "gaussian", "poisson"), c = "gaussian", r = 0, p = 2, N = 1000,
       T = 3, ml = TRUE),
  list(m = c("gaussian", "gaussian", "tobit"),
       c = list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank"), r = 0, p = 1,
       N = 1000, T = 3, ml = TRUE),
  list(m = c("probit", "oprobit", "poisson"), c = "gaussian", r = 0, p = 2, N = 500,
       T = 3, ml = FALSE))

if (val %in% c("b22", "both")) {
  res <- list()
  for (i in seq_along(designs22)) {
    ds <- designs22[[i]]
    piv <- if (is.null(ds$p)) 2 else ds$p
    tr <- panel_mcopula_truth(ds$m, ds$c, ds$r, piv)
    d <- panel_mcopula_sim(ds$N, ds$T, truth = tr, seed = 22000 + i)
    for (meth in if (ds$ml) c("ifm", "ml") else "ifm") {
      t0 <- proc.time()[[3]]
      f <- fit_design(d, ds$m, ds$c, ds$r, if (length(ds$m) == 3L) piv, meth)
      z <- (coef(f) - tr$link[names(coef(f))]) / sqrt(diag(vcov(f)))
      res[[length(res) + 1L]] <- data.frame(
        design = i, margins = paste(ds$m, collapse = "/"),
        copula = paste(unlist(ds$c), collapse = "/"), method = meth, N = ds$N, T = ds$T,
        parameter = names(coef(f)), truth = tr$link[names(coef(f))], estimate = coef(f),
        se = sqrt(diag(vcov(f))), z = z, regular = f$regular,
        seconds = proc.time()[[3]] - t0, row.names = NULL)
      cat(sprintf("design %d %s %s: max |z| = %.2f, regular = %s, %.0f s\n", i,
                  paste(ds$m, collapse = "/"), meth, max(abs(z)), f$regular,
                  proc.time()[[3]] - t0))
    }
  }
  utils::write.csv(do.call(rbind, res), file.path(out, "modelB_TPB22.csv"), row.names = FALSE)
}

if (val %in% c("b23", "both")) {
  designs23 <- list(list(m = c("gaussian", "probit"), c = "gaussian", r = 0),
                    list(m = c("probit", "poisson"), c = "frank", r = 0))
  res <- list()
  for (i in seq_along(designs23)) {
    ds <- designs23[[i]]
    tr <- panel_mcopula_truth(ds$m, ds$c, ds$r)
    for (r in seq_len(R)) {
      d <- panel_mcopula_sim(500, 3, truth = tr, seed = 23000 + 1000 * i + r)
      t0 <- proc.time()[[3]]
      f <- fit_design(d, ds$m, ds$c, ds$r, method = "ifm",
                      n_starts = c(margin = 1, dep = 2))
      res[[length(res) + 1L]] <- data.frame(
        design = i, rep = r, parameter = names(coef(f)), truth = tr$link[names(coef(f))],
        estimate = coef(f), se = sqrt(diag(vcov(f))), regular = f$regular,
        seconds = proc.time()[[3]] - t0, row.names = NULL)
    }
  }
  mc <- do.call(rbind, res)
  utils::write.csv(mc, file.path(out, "modelB_TPB23.csv"), row.names = FALSE)
  agg <- do.call(rbind, lapply(split(mc, list(mc$design, mc$parameter), drop = TRUE),
                               function(x) data.frame(
                                 design = x$design[1], parameter = x$parameter[1],
                                 bias = mean(x$estimate - x$truth),
                                 rmse = sqrt(mean((x$estimate - x$truth)^2)),
                                 mcsd = stats::sd(x$estimate), mean_se = mean(x$se),
                                 coverage = mean(abs(x$estimate - x$truth) <= 1.96 * x$se))))
  print(agg, digits = 3)
}
