# Model D: the analytic two-step variance of panel_cfcop() (which accounts
# for the first stage and the rank step) against the Monte Carlo SD and the
# entity bootstrap, for T = 3, T = 2 (all-rows ranks) and an unbalanced
# T_i in {2, 3} design.
#
# Design (within_exact): one Gaussian outcome with the
# Gaussian link rho = 0.5, exponential innovations, E1 (no instrument);
# optionally K = 2 (Gaussian, Gaussian; IFM).
#
# Run from the package root (development copy) with
#   Rscript inst/validation/modelD_twostep_variance.R <R> <N> <Rboot> <B> <K> <out.rds> [designs]
# defaults 200, 1000, 30, 99, 1, tests/testthat/fixtures/modelD_twostep_variance.rds, and
# all designs (a comma-separated subset of T2, U23, T3 otherwise).
# The result is a list with one table per design (ratios of the mean
# standard error to the Monte Carlo SD for beta and the link parameter, and
# of the mean analytic to the mean bootstrap standard error) and `passed`
# (all ratios in [0.85, 1.15]).

args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 200L
N <- if (length(args) >= 2) as.integer(args[2]) else 1000L
Rb <- if (length(args) >= 3) as.integer(args[3]) else 30L
B <- if (length(args) >= 4) as.integer(args[4]) else 99L
K <- if (length(args) >= 5) as.integer(args[5]) else 1L
out <- if (length(args) >= 6) args[6] else "tests/testthat/fixtures/modelD_twostep_variance.rds"
only <- if (length(args) >= 7) strsplit(args[7], ",")[[1]] else NULL
options(PanelAI.threads = 1L)
if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) {
  suppressMessages(pkgload::load_all(quiet = TRUE))
} else library(PanelAI)
ns <- asNamespace("PanelAI")

designs <- list(T2 = list(T = 2L, unbalanced = FALSE), U23 = list(T = 3L, unbalanced = TRUE),
                T3 = list(T = 3L, unbalanced = FALSE))
if (!is.null(only)) designs <- designs[intersect(names(designs), only)]
margins <- if (K == 1L) "gaussian" else c("gaussian", "gaussian")
form <- if (K == 1L) y1 ~ x + z else cbind(y1, y2) ~ x + z
keys <- if (K == 1L) c("y1:x", "cfx1:z_rho") else c("y1:x", "y2:x", "cfx1:z_rho", "cfx2:z_rho")
res <- list()
t_all <- proc.time()[[3]]
for (dn in names(designs)) {
  ds <- designs[[dn]]
  est <- sea <- sen <- seb <- NULL
  for (r in seq_len(R)) {
    d <- panel_cfcop_sim(N = N, T = ds$T, margins = margins, rho_x = 0.5,
                         e_dist = "exponential", instrument = FALSE,
                         unbalanced = ds$unbalanced, seed = 19000L + r)
    fit <- tryCatch(suppressWarnings(suppressMessages(
      panel_cfcop(form, d, id = "id", time = "time", endog = "x", margins = margins,
                  vcov = "analytic", n_starts = c(margin = 1, dep = 1),
                  control = list(diag_R = 0L, quad_check = FALSE)))),
      error = function(e) NULL)
    if (is.null(fit) || !isTRUE(fit$regular)) next
    est <- rbind(est, coef(fit)[keys])
    sea <- rbind(sea, sqrt(diag(fit$vcov_all$analytic))[keys])
    sen <- rbind(sen, sqrt(diag(fit$vcov_all$naive))[keys])
    if (r <= Rb) {
      bt <- ns$.cfcop_bootstrap(fit$spec, fit$prep$data, coef(fit), fit$fixed, B, 7L + r)
      seb <- rbind(seb, apply(bt[, keys, drop = FALSE], 2, stats::sd, na.rm = TRUE))
    }
    if (r %% 10 == 0)
      cat(sprintf("%s: %d replications, %.0f s\n", dn, r, proc.time()[[3]] - t_all))
  }
  mcsd <- apply(est, 2, stats::sd)
  tab <- data.frame(parameter = keys, R = nrow(est), mc_sd = mcsd,
                    analytic = colMeans(sea) / mcsd, naive = colMeans(sen) / mcsd,
                    bootstrap = if (!is.null(seb)) colMeans(seb) / mcsd else NA_real_,
                    analytic_vs_boot = if (!is.null(seb))
                      colMeans(sea[seq_len(nrow(seb)), , drop = FALSE]) / colMeans(seb) else NA_real_,
                    row.names = NULL)
  res[[dn]] <- tab
  print(dn)
  print(tab, digits = 3)
  saveRDS(list(tables = res, partial = TRUE), paste0(out, ".partial"))
}
ok <- vapply(res, function(tb) all(tb$analytic >= 0.85 & tb$analytic <= 1.15) &&
               all(is.na(tb$analytic_vs_boot) | (tb$analytic_vs_boot >= 0.85 &
                                                 tb$analytic_vs_boot <= 1.15)), NA)
result <- list(tables = res, passed = all(ok) && all(c("T2", "U23") %in% names(res)),
               passed_by_design = ok,
               settings = list(R = R, N = N, Rboot = Rb, B = B, K = K, design = "within_exact",
                               margins = margins, rho_x = 0.5, e_dist = "exponential",
                               estimator = "E1"),
               seconds = proc.time()[[3]] - t_all, date = Sys.time())
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
saveRDS(result, out)
cat("passed:", result$passed, "\n")
