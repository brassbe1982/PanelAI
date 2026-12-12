# Model D: size of the exogeneity test T0 and size and power of the test T1,
# at full size.
#
# (a) Size of T0 at 5% (500 replications, N = 1000, T = 3, probit,
#   rho = 0, exponential innovations, no instrument): xi_nu = 0 (where the
#   naive variance, which treats the control as data, is valid), xi_nu = 1
#   and 2 (the variance rule of exog_test(): analytic two-step); the naive
#   size is reported for all three (an earlier simulation with a pooled
#   correlated-random-effects probit and the naive clustered variance,
#   N = 1000, 2000 replications, gave 0.0585, 0.0465, 0.0645).
# (b) Size of T1 under within_exact with an instrument (500
#   replications), and its power under wrong_link (Gaussian margin).
#
# Result of (a), accepted with the finite-sample note of ?exog_test:
#   at xi_nu = 0 the naive test rejects in 0.0760 of these 500 replications
#   and in 0.0725 of 2000 (1500 more, seeds 12501 to 14000; Monte Carlo
#   s.e. 0.0058), just outside the window [0.03, 0.07]; the test of the
#   variance rule (the first row of exog_test()) rejects in 0.0680 of the
#   2000 (s.e. 0.0056), inside the window and 3.2 s.e. above 0.05. Both
#   tests over-reject a little in this design, so most of the excess is
#   common to the two tests and is not an effect of the naive variance; its
#   cause was not established (a single sample size was simulated). The
#   naive test rejects in 9 more of the 2000 samples and
#   never in fewer (0.45 of the 2.25 points); that part is consistent with
#   its ignoring the estimated control, which is valid only
#   asymptotically. Accepted with a finite-sample note; users should prefer
#   the first row (?exog_test).
#
# Run from the package root with
#   Rscript inst/validation/modelD_exogeneity_tests.R <R> <N> <out.rds>
# (defaults 500, 1000, modelD_exogeneity_tests.rds). Each replication is one
# Model D fit; the run takes many hours on one thread.

args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 500L
N <- if (length(args) >= 2) as.integer(args[2]) else 1000L
out <- if (length(args) >= 3) args[3] else "modelD_exogeneity_tests.rds"
options(PanelAI.threads = 1L)
if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) {
  suppressMessages(pkgload::load_all(quiet = TRUE))
} else library(PanelAI)
q <- function(expr) suppressWarnings(suppressMessages(expr))
ctl <- list(diag_R = 0L, quad_check = FALSE)
res <- list()
for (xi in c(0, 1, 2)) {
  rej <- matrix(NA, R, 2, dimnames = list(NULL, c("rule", "naive")))
  for (r in seq_len(R)) {
    d <- panel_cfcop_sim(N = N, T = 3, margins = "probit", rho_x = 0, xi_nu = xi,
                         e_dist = "exponential", instrument = FALSE, seed = 12000L + r)
    f <- tryCatch(q(panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                                margins = "probit", vcov = "naive", n_starts = c(margin = 1),
                                control = ctl)), error = function(e) NULL)
    if (is.null(f)) next
    t0 <- exog_test(f, lr = FALSE)$table
    rej[r, "rule"] <- t0$p.value[1L] < 0.05
    jn <- if (any(t0$test == "Wald (naive)")) which(t0$test == "Wald (naive)") else 1L
    rej[r, "naive"] <- t0$p.value[jn] < 0.05
  }
  res[[paste0("T0_size_xi", xi)]] <- colMeans(rej, na.rm = TRUE)
  print(res[[paste0("T0_size_xi", xi)]])
}
for (des in c("within_exact", "wrong_link")) {
  rj <- rep(NA, R)
  for (r in seq_len(R)) {
    d <- panel_cfcop_sim(N = N, T = 3, margins = "gaussian", rho_x = 0.5, design = des,
                         e_dist = "exponential", seed = 14000L + r)
    f <- tryCatch(q(panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
                                instruments = "q", include_instruments = TRUE,
                                margins = "gaussian", vcov = "analytic",
                                n_starts = c(margin = 1), control = ctl)),
                  error = function(e) NULL)
    if (!is.null(f)) rj[r] <- cf_test(f)$table$p.value < 0.05
  }
  res[[paste0("T1_", des)]] <- mean(rj, na.rm = TRUE)
  print(res[[paste0("T1_", des)]])
}
saveRDS(list(results = res, R = R, N = N, date = Sys.time()), out)
