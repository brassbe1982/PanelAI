# ---------------------------------------------------------------------------
# Model D: non-normality diagnostic, tests T0, T1, T2 and the first stage.
# ---------------------------------------------------------------------------

# kappa = 1 - cor(xdd, nu - nubar)^2 over the rows of each T group and over
# all rows.
.cfcop_kappa <- function(xdd, nu, g, grp) {
  nut <- nu - as.vector(gmean(nu, g))
  one <- function(r) {
    cc <- stats::cor(xdd[r], nut[r])
    if (!is.finite(cc)) NA_real_ else 1 - cc^2
  }
  gs <- sort(unique(grp))
  c(stats::setNames(vapply(gs, function(gv) one(which(grp == gv)), 0), as.character(gs)),
    pooled = one(seq_along(xdd)))
}

.cfcop_moments <- function(x) {
  x <- x - mean(x)
  m2 <- mean(x^2)
  c(skew = mean(x^3) / m2^1.5, exkurt = mean(x^4) / m2^2 - 3)
}

# Shapiro-Francia W' with Blom scores and Royston's (1993) normal
# approximation of log(1 - W'), 5 <= n <= 5000 (reference only).
.cfcop_sf_test <- function(x) {
  n <- length(x)
  if (n < 5L || n > 5000L) return(c(W = NA_real_, p.value = NA_real_))
  m <- stats::qnorm(stats::ppoints(n, a = 3 / 8))
  W <- stats::cor(sort(x), m)^2
  u <- log(n)
  v <- log(u)
  mu <- -1.2725 + 1.0521 * (v - u)
  s <- 1.0308 - 0.26758 * (v + 2 / u)
  c(W = W, p.value = stats::pnorm((log(1 - W) - mu) / s, lower.tail = FALSE))
}

# Non-normality diagnostic from the prepared data (first stage stored).
# The p-value of H0: e normal is a parametric bootstrap of kappa (R
# replications): iid normal innovations with the observed T_i pattern,
# within transform, the within first stage rerun on the observed ztil
# (residuals M_z e*), ranks by group.
#
# Weak identification: the effective number of rows n_eff = rows x kappa =
# rows / VIF is the number
# of rows of a regression without endogeneity that carry the information of the
# copula correction. The warning fires when n_eff of the last row of the table
# is below 100, or below 200 when an outcome is binary or ordered (probit,
# oprobit); the thresholds were calibrated by simulation. A rule VIF > 10
# would fire in 99.6% to 100% of the samples of every design of the
# package's Monte Carlo study of Model D.
.cfcop_weak_neff <- function(margins) {
  if (any(margins %in% c("probit", "oprobit"))) 200 else 100
}

.cfcop_diagnostics <- function(prep, R = 199L, seed = 1L, margins = NULL, min_neff = NULL) {
  if (is.null(min_neff)) min_neff <- .cfcop_weak_neff(margins)
  g <- prep$g
  grp <- prep$grp
  xdd <- prep$xdd
  kap <- .cfcop_kappa(xdd, prep$nu, g, grp)
  gs <- names(kap)
  Tg <- suppressWarnings(as.integer(gs))
  mom <- t(vapply(gs, function(gv) {
    r <- if (gv == "pooled") seq_along(xdd) else which(grp == as.integer(gv))
    .cfcop_moments(xdd[r])
  }, c(skew = 0, exkurt = 0)))
  Tf <- ifelse(!is.na(Tg) & Tg >= 2L, Tg, NA_integer_)
  skew_raw <- ifelse(!is.na(Tf) & Tf >= 3, mom[, "skew"] * sqrt(Tf * (Tf - 1)) / (Tf - 2), NA_real_)
  kurt_raw <- ifelse(!is.na(Tf) & Tf >= 2, mom[, "exkurt"] * Tf * (Tf - 1) / (Tf^2 - 3 * Tf + 3),
                     NA_real_)
  pv <- rep(NA_real_, length(kap))
  kb <- NULL
  R <- as.integer(R)
  if (length(R) == 1L && !is.na(R) && R >= 1L) {
    Zt <- prep$Zt
    qz <- if (ncol(Zt)) qr(Zt, tol = 1e-9) else NULL
    Ti <- prep$Ti
    kb <- .mcop_with_seed(seed + 7919L, t(vapply(seq_len(R), function(b) {
      e <- stats::rnorm(prep$n)
      ew <- as.vector(within_tf(e, g, Ti))
      if (!is.null(qz)) ew <- as.vector(qr.resid(qz, ew))
      nub <- .cfcop_rank_control(ew, grp)$nu
      .cfcop_kappa(ew, nub, g, grp)
    }, kap)))
    if (length(kap) == 1L) kb <- matrix(kb, ncol = 1L, dimnames = list(NULL, names(kap)))
    # the bootstrap p-value (1 + #{kb >= kappa}) / (R + 1), never 0
    pv <- vapply(seq_along(kap), function(j) (1 + sum(kb[, j] >= kap[j])) / (nrow(kb) + 1), 0)
  }
  sf <- c(W = NA_real_, p.value = NA_real_)
  r2 <- which(prep$Ti[g] == 2L & prep$pos == 1L)
  if (length(r2)) sf <- .cfcop_sf_test(xdd[r2])
  tab <- data.frame(group = ifelse(gs == "pooled", "all rows",
                                   ifelse(gs == "0", "pooled ranks", paste0("T = ", gs))),
                    rows = vapply(gs, function(gv) if (gv == "pooled") length(xdd) else
                      sum(grp == as.integer(gv)), 0L),
                    kappa = unname(kap), VIF = 1 / unname(kap), n_eff = NA_real_,
                    skew = unname(mom[, "skew"]), exkurt = unname(mom[, "exkurt"]),
                    skew_raw = unname(skew_raw), exkurt_raw = unname(kurt_raw),
                    p.value = pv, stringsAsFactors = FALSE)
  tab$n_eff <- tab$rows * tab$kappa
  # one rank group: the group row and the all-rows row coincide
  if (length(unique(grp)) == 1L) tab <- tab[1L, , drop = FALSE]
  rownames(tab) <- NULL
  main <- tab[nrow(tab), ]
  w <- character(0)
  weak <- !is.finite(main$n_eff) || main$n_eff < min_neff
  if (weak)
    w <- c(w, sprintf(paste0("the copula correction is weakly identified: effective rows ",
                             "n_eff = rows x kappa = %.0f, below %.0f (kappa = %.3g, variance ",
                             "inflation %.0f relative to OLS without endogeneity)"),
                      main$n_eff, min_neff, main$kappa, main$VIF))
  if (is.finite(main$p.value) && main$p.value > 0.05)
    w <- c(w, sprintf(paste0("normality of the within residual is not rejected (bootstrap ",
                             "p = %.3f); the copula-only estimator is not identified under ",
                             "normality"), main$p.value))
  structure(list(table = tab, tie_share = prep$tie_share, shapiro_francia_T2 = sf, R = R,
                 boot = kb, min_neff = min_neff, weak = weak, warnings = w),
            class = "cf_diagnostics")
}

#' Non-normality diagnostic of the within residual (Model D)
#'
#' For each group of entities with the
#' same number of periods `T_i` and over all rows,
#' `kappa = 1 - cor(xdd, nu - nubar)^2` (the share of the variance of the
#' demeaned control that the within residual does not explain linearly; 0
#' under normality) and the variance inflation `VIF = 1/kappa` of the
#' copula-only estimator relative to least squares without endogeneity;
#' the skewness and excess kurtosis of the within residual, with the values
#' for the innovation that they imply if the
#' innovations are iid (`skew_raw`, `T >= 3`; `exkurt_raw`); the share of
#' tied values of `x`; and a p-value of `H0: e normal` from a parametric
#' bootstrap of `kappa` (`R` replications: normal innovations with the
#' observed `T_i` pattern, within transform, the first-stage regression
#' rerun, ranks by group). `1 - kappa` is a Shapiro-Francia-type statistic
#' (scores `qnorm(rank/(n + 1))`, not expected normal order statistics);
#' for `T = 2` the Shapiro-Francia test on one row per entity is given for
#' reference.
#'
#' Weak identification. The column `n_eff = rows x kappa = rows / VIF` is
#' the effective number of rows: the number of rows of a regression without
#' endogeneity that would carry the information on the coefficient of `x`
#' that the copula correction leaves. The warning "the copula correction is
#' weakly identified" is given when `n_eff` of the last row of the table is
#' below `min_neff`: by default 100, and 200 when an outcome is binary or
#' ordered (probit, ordered probit). The thresholds were calibrated in a
#' simulation study of Model D (balanced panels, `N = 500` to 8000, `T = 2`
#' to 5, six innovation laws, Gaussian, probit, Poisson and Tobit outcomes).
#' In every design of that study in which the copula assumption holds and
#' the copula-only estimators E1 and E4 failed (coverage below the Monte
#' Carlo window, a significant bias larger than 5% of the effect, standard
#' errors off by more than the Monte Carlo window, or no identification
#' under normal innovations) the median `n_eff` was below the threshold and
#' the warning fired in at least 71% of the samples; in every design in
#' which the copula assumption holds and the median `n_eff` was above the
#' threshold they performed as designed by that definition and the warning
#' fired in at most 19% of the samples. The rule
#' is conservative: some designs below the threshold also performed well. A
#' rule on the variance inflation alone (`VIF > 10`) fired in nearly every
#' simulated sample. A second warning is
#' given when `p > 0.05` (normality of the within residual not rejected).
#' Both are printed by `summary()` of E1 and E4 fits. The rule does not see
#' a failure of the copula assumption itself (a link to the raw innovation,
#' an omitted shifter of `x`): use [cf_test()] for that.
#'
#' @param fit A `panelai_cfcopula` fit.
#' @param R Bootstrap replications of the p-value.
#' @param seed Seed of the bootstrap.
#' @param min_neff Threshold of the weak-identification warning on `n_eff`;
#'   `NULL` (default): 100, or 200 with a probit or ordered-probit outcome.
#' @return An object of class `cf_diagnostics`: `table` (one row per group;
#'   columns `group`, `rows`, `kappa`, `VIF`, `n_eff`, `skew`, `exkurt`,
#'   `skew_raw`, `exkurt_raw`, `p.value`), `tie_share`,
#'   `shapiro_francia_T2`, `R`, `boot`, `min_neff`, `weak` (logical: the
#'   weak-identification warning fires) and `warnings`.
#' @seealso [panel_cfcop()]
#' @examples
#' d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian",
#'                      e_dist = "exponential", seed = 2)
#' fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
#'                    instruments = "q", margins = "gaussian",
#'                    vcov = "naive", n_starts = c(margin = 1),
#'                    control = list(diag_R = 0))
#' cf_diagnostics(fit, R = 19)
#' @export
cf_diagnostics <- function(fit, R = 999L, seed = 1L, min_neff = NULL) {
  .cfcop_check_fit(fit)
  if (!is.null(min_neff) && (length(min_neff) != 1L || !is.numeric(min_neff) ||
                             !is.finite(min_neff) || min_neff < 0))
    stop("`min_neff` must be NULL or one non-negative number.", call. = FALSE)
  .cfcop_diagnostics(fit$prep, R = R, seed = seed, margins = fit$margins, min_neff = min_neff)
}

#' @export
print.cf_diagnostics <- function(x, digits = 3L, ...) {
  cat("Non-normality diagnostic of the within residual\n")
  print(x$table, digits = digits, row.names = FALSE)
  cat(sprintf("p.value: parametric bootstrap of kappa under normal innovations (R = %d).\n",
              x$R))
  cat("skew_raw, exkurt_raw: implied by iid innovations.\n")
  if (!is.null(x$min_neff))
    cat(sprintf("n_eff = rows x kappa; weak-identification warning below %.0f.\n", x$min_neff))
  cat(sprintf("Share of tied values of x: %.3g\n", x$tie_share))
  if (is.finite(x$shapiro_francia_T2[["W"]]))
    cat(sprintf("Shapiro-Francia (T = 2, one row per entity; reference only): W' = %.4f, p = %.3g\n",
                x$shapiro_francia_T2[["W"]], x$shapiro_francia_T2[["p.value"]]))
  for (w in x$warnings) cat("Warning: ", w, "\n", sep = "")
  invisible(x)
}

.cfcop_check_fit <- function(fit) {
  if (!inherits(fit, "panelai_cfcopula"))
    stop("`fit` must be a Model D fit from panel_cfcop().", call. = FALSE)
  invisible(fit)
}

# Wald statistic b' V^{-1} b.
.cfcop_wald <- function(b, V) {
  Vi <- tryCatch(solve(V), error = function(e) NULL)
  if (is.null(Vi) || anyNA(V)) return(NA_real_)
  drop(t(b) %*% Vi %*% b)
}

.cfcop_test_obj <- function(tab, title, notes = character(0)) {
  rownames(tab) <- NULL
  structure(list(table = tab, title = title, notes = notes), class = "cf_test")
}

#' @export
print.cf_test <- function(x, digits = 4L, ...) {
  cat(x$title, "\n")
  print(x$table, digits = digits, row.names = FALSE)
  if (!is.null(x$reported))
    cat(sprintf("Reported test (first row): %s (default = \"%s\").\n", x$reported, x$default))
  for (nt in x$notes) cat("Note: ", nt, "\n", sep = "")
  invisible(x)
}

#' Exogeneity test T0 (Model D)
#'
#' Tests `H0`: every endogeneity link is the independence copula (`rho_k =
#' 0` for the Gaussian link), with `K` degrees of freedom. Under `H0` the
#' estimated control does not affect the asymptotic null distribution of
#' the test when the model has no `mean.nu` column (as in a balanced
#' two-wave panel) or has one Gaussian outcome with the Gaussian link; the
#' naive variance, which treats the control as data, is then valid. The
#' Wald statistic uses the naive variance in these cases, and otherwise the
#' analytic two-step variance. The naive
#' Wald statistic is printed in every case, labelled. The likelihood-ratio
#' test (refit with the links at independence) is computed whenever the
#' likelihood is the full likelihood (one outcome, or `method = "ml"`) and
#' `lr = TRUE`: as the row "LR" when the naive variance is valid, and
#' otherwise as the row "LR (naive)", which treats the estimated control as
#' data like the naive Wald test and is printed for comparison. With two
#' outcomes and `method = "ifm"` there is no likelihood-ratio test.
#'
#' Reported test. The first row of the table is the reported test
#' (`$reported`): with `default = "wald"` (the default) the Wald test of the
#' variance rule above; with `default = "lr"` the likelihood-ratio test
#' where it is valid (row "LR"), and the Wald test of the rule otherwise,
#' with a note. Both versions are returned (`$wald`, `$lr`) whatever the
#' default. The likelihood-ratio rows cost one refit of the model with the
#' links at independence; `lr = FALSE` skips them. If the refit of the row
#' "LR (naive)" fails, the row is left out with a note and the Wald rows are
#' returned. In a simulation study of Model D (balanced panels, `N = 500` to
#' 8000, `T = 2` to 5) the LR version was the better sized of the two for
#' the copula-only estimators with one Gaussian outcome (for example 0.040
#' against 0.110 at the 5% level with t5 innovations, `N = 500`, `T = 3`;
#' 0.055 to 0.080 against 0.160 to 0.215 under normal innovations), and the
#' two agreed within 0.01 for E3. The default is `"wald"`.
#'
#' For Clayton and Gumbel links independence
#' is on the boundary: only the likelihood-ratio test is given, with the
#' 50:50 chi-bar-square null of Self and Liang (1987) for one outcome.
#' Consequently a fit with a Clayton or Gumbel link has no exogeneity test
#' whenever the `mean.nu` column is present, which is the typical case
#' (`T >= 3`, or unbalanced panels); `exog_test()` then stops. A link fixed
#' by the user has no test either.
#'
#' Finite-sample note on the Wald statistics. In
#' a simulation with a probit outcome, `N = 1000` entities, `T = 3`,
#' exponential first-stage errors and a true `xi_nu = 0` (so that the
#' naive variance is valid in the population), both Wald tests rejected a
#' true `H0` a little too often at the nominal 5%. In 2000 replications the
#' naive test rejected in 7.25% (Monte Carlo standard error 0.58 points; 3.9
#' standard errors above 5%). The test of the rule above, which is the first
#' row of the table and uses the analytic two-step variance in that design,
#' rejected in 6.8% (0.56; 3.2 standard errors above 5%). Most of the excess
#' is therefore common to the two tests and is not an effect of the naive
#' variance; its cause was not established (a single sample size was
#' simulated). The
#' naive test rejected in 9 more of the 2000 samples and never in fewer.
#' That part, 0.45 points, is consistent with the naive variance treating
#' the estimated control as data, which is valid only
#' asymptotically; the simulation does not show more than that. Of the Wald
#' tests use the row "Wald" (the first row with `default = "wald"`); the row
#' "Wald (naive)" is printed for comparison only. Where
#' that row is itself the naive test (the naive variance is valid by the
#' form of the model), its validity is asymptotic too; that case was not
#' simulated.
#'
#' @param fit A `panelai_cfcopula` fit of E1, E3 or E4.
#' @param lr Logical: compute the likelihood-ratio test when it applies.
#' @param default The reported version of T0, the first row of the table:
#'   `"wald"` (default) or `"lr"` (see Reported test).
#' @return An object of class `cf_test`: `table` (columns `test`,
#'   `statistic`, `df`, `p.value`, `variance`; the reported test first),
#'   `title`, `notes`, `reported` (the name of the reported row),
#'   `default`, `wald` (the row of the Wald test of the rule, or `NULL`) and
#'   `lr` (the row "LR" or "LR (naive)", or `NULL`).
#' @seealso [cf_test()], [panel_cfcop()]
#' @examples
#' d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", rho_x = 0,
#'                      e_dist = "exponential", seed = 3)
#' fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
#'                    instruments = "q", margins = "gaussian",
#'                    vcov = "naive", n_starts = c(margin = 1),
#'                    control = list(diag_R = 0))
#' exog_test(fit, lr = FALSE)
#' @export
exog_test <- function(fit, lr = TRUE, default = c("wald", "lr")) {
  .cfcop_check_fit(fit)
  default <- match.arg(default)
  if (fit$estimator == "E2")
    stop("E2 has no endogeneity link; T0 is defined for E1, E3 and E4.", call. = FALSE)
  lay <- fit$layout
  jl <- lay$name[lay$block == "link"]
  # a link fixed by the user is not estimated
  if (any(!fit$free[jl]))
    stop("The endogeneity link (", paste(jl[!fit$free[jl]], collapse = ", "), ") is fixed; ",
         "T0 is not defined.", call. = FALSE)
  b <- fit$coefficients[jl]
  K <- length(jl)
  p410 <- !isTRUE(fit$has_meannu) ||
    (fit$K == 1L && fit$margins[1L] == "gaussian" && fit$link == "gaussian")
  rows <- list()
  notes <- character(0)
  interior <- fit$link %in% c("gaussian", "frank")
  if (interior) {
    Vn <- fit$vcov_all$naive[jl, jl, drop = FALSE]
    Va <- fit$vcov_all$analytic[jl, jl, drop = FALSE]
    wn <- .cfcop_wald(b, Vn)
    wa <- .cfcop_wald(b, Va)
    if (p410) {
      rows[[1L]] <- data.frame(test = "Wald", statistic = wn, df = K,
                               p.value = stats::pchisq(wn, K, lower.tail = FALSE),
                               variance = "naive (valid for this model)")
    } else {
      rows[[1L]] <- data.frame(test = "Wald", statistic = wa, df = K,
                               p.value = stats::pchisq(wa, K, lower.tail = FALSE),
                               variance = "analytic two-step")
      rows[[2L]] <- data.frame(test = "Wald (naive)", statistic = wn, df = K,
                               p.value = stats::pchisq(wn, K, lower.tail = FALSE),
                               variance = "naive")
      notes <- c(notes, paste0("naive: valid only when xi_nu = 0 or the margin ",
                               "is Gaussian; no size distortion detected in simulation ",
                               "otherwise."))
    }
  }
  full_lik <- fit$K == 1L || fit$method == "ml"
  # the likelihood-ratio version is computed wherever the likelihood
  # is the full likelihood and the link is interior, also when the naive
  # variance is not valid for the model (row "LR (naive)", for comparison), so
  # that the Wald and LR versions of T0 can be compared on the same samples
  if (lr && full_lik && (p410 || interior)) {
    # the comparison row "LR (naive)" must never cost the Wald result: its refit
    # is protected; the LR row of the rule is not
    l0 <- if (p410) .cfcop_refit_indep(fit) else
      tryCatch(.cfcop_refit_indep(fit), error = function(e) e)
    if (inherits(l0, "error")) {
      notes <- c(notes, paste0("LR (naive) not available: the refit with independent links ",
                               "failed (", conditionMessage(l0), ")."))
    } else {
      st <- max(2 * (fit$loglik - l0), 0)
      pv <- if (interior) stats::pchisq(st, K, lower.tail = FALSE) else
        if (K == 1L) 0.5 * stats::pchisq(st, 1L, lower.tail = FALSE) else NA_real_
      rows[[length(rows) + 1L]] <- data.frame(
        test = if (p410) "LR" else "LR (naive)", statistic = st, df = K, p.value = pv,
        variance = if (!interior) "chi-bar-square (boundary)" else if (p410) "chi-square" else
          "chi-square, control treated as data (naive)")
      if (!p410)
        notes <- c(notes, paste0("LR (naive): the likelihood ratio treats the estimated control ",
                                 "as data, as the naive Wald test does; printed for comparison."))
    }
  } else if (!interior) {
    notes <- c(notes, paste0("Independence is on the boundary of the ", fit$link,
                             " family: no Wald test; the LR test needs a model without ",
                             "the mean.nu column and the full likelihood."))
  }
  if (!length(rows)) stop("No exogeneity test is available for this fit.", call. = FALSE)
  tab <- do.call(rbind, rows)
  # the reported test (first row): the Wald test of the variance rule, or with
  # default = "lr" the LR test where it is valid
  rep_i <- 1L
  if (default == "lr") {
    if (any(tab$test == "LR")) {
      rep_i <- which(tab$test == "LR")[1L]
    } else {
      why <- if (!lr) "lr = FALSE" else if (!full_lik)
        "two outcomes fitted by IFM maximise a pseudo-likelihood" else
        "the mean.nu column is present, so the naive variance is not valid"
      notes <- c(notes, paste0("default = \"lr\": no valid likelihood-ratio test for this fit (",
                               why, "); the Wald test of the variance rule is reported."))
    }
  }
  tab <- tab[c(rep_i, setdiff(seq_len(nrow(tab)), rep_i)), , drop = FALSE]
  out <- .cfcop_test_obj(tab, sprintf("T0: exogeneity test, H0: independent link(s) (%s)",
                                      paste(jl, collapse = ", ")), notes)
  out$reported <- tab$test[1L]
  out$default <- default
  pick <- function(r) if (any(r)) `rownames<-`(tab[r, , drop = FALSE], NULL) else NULL
  out$wald <- pick(tab$test == "Wald")
  out$lr <- pick(startsWith(tab$test, "LR"))
  out
}

# Log-likelihood with the links fixed at independence (start: the fit).
.cfcop_refit_indep <- function(fit) {
  lay <- fit$layout
  jl <- lay$name[lay$block == "link"]
  v0 <- switch(fit$link, gaussian = 0, frank = 0, clayton = log(1e-6), gumbel = log(1e-6))
  fx <- c(fit$fixed, stats::setNames(rep(v0, length(jl)), jl))
  st <- fit$coefficients
  st[jl] <- v0
  sp <- fit$spec
  sp$control$quad_check <- FALSE
  est <- suppressWarnings(.cfcop_estimate(fit$prep, fit$mods, sp, start = st, fixed_rep = fx,
                                          boundary = FALSE))
  lphi <- sum(stats::dnorm(fit$prep$nu, log = TRUE))
  est$loglik_int - lphi
}

#' Over-identification tests T1 and T2 (Model D)
#'
#' T1 (`type = "wald"`): Wald test of `beta_q = 0` (every instrument in
#' every outcome) in an E4 fit, `K m` degrees of freedom, with the variance
#' of the fit (`vcov`, default the analytic two-step variance). T2
#' (`type = "hausman"`): contrast of the coefficients of the endogenous
#' regressor between an E4 and an E2 fit on the same data, with the
#' variance of the difference from the stacked influence functions of the
#' two fits (same first stage and entities), never `V_E4 - V_E2`;
#' `K` degrees of freedom.
#'
#' Interpretation: T1 and T2 test the same
#' null (in the linear model, `a = 0`); they are not asymptotically
#' equivalent statistics. Rejection means that the exclusion restriction or
#' the copula link (or E2's flexible control) fails; maintaining the
#' exclusion restriction, the copula estimator with every shifter of `x` in
#' the first stage (E4, the copula part of E3) is inconsistent.
#'
#' @param fit An E4 fit (`include_instruments = TRUE`).
#' @param fit2 For `type = "hausman"`: an E2 fit (`flexible_control = TRUE`)
#'   of the same data.
#' @param type `"wald"` (T1) or `"hausman"` (T2).
#' @param vcov Variance of T1: `"analytic"` (default) or `"bootstrap"` (if
#'   computed).
#' @return An object of class `cf_test`; for T2 also `V_diff` (stacked) and
#'   `V_naive_diff` (`V_E4 - V_E2`, for comparison).
#' @seealso [exog_test()], [panel_cfcop()]
#' @examples
#' \donttest{
#' d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian",
#'                      e_dist = "exponential", seed = 4)
#' f4 <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
#'                   instruments = "q", include_instruments = TRUE,
#'                   margins = "gaussian", vcov = "analytic",
#'                   n_starts = c(margin = 1))
#' f2 <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
#'                   instruments = "q", flexible_control = TRUE,
#'                   margins = "gaussian", vcov = "analytic",
#'                   n_starts = c(margin = 1))
#' cf_test(f4)
#' cf_test(f4, f2, type = "hausman")
#' }
#' @export
cf_test <- function(fit, fit2 = NULL, type = c("wald", "hausman"), vcov = "analytic") {
  .cfcop_check_fit(fit)
  type <- match.arg(type)
  if (!is.null(fit2) && type == "wald") type <- "hausman"
  interp <- paste0("T1 and T2 test the same null (in the linear model, a = 0); they are not ",
                   "asymptotically equivalent statistics. Rejection means that the exclusion ",
                   "restriction or the copula link (or E2's flexible control) fails; ",
                   "maintaining the exclusion restriction, the copula estimator with every ",
                   "shifter of x in the first stage (E4, the copula part of E3) is ",
                   "inconsistent.")
  if (fit$estimator != "E4")
    stop("`fit` must be an E4 fit (include_instruments = TRUE).", call. = FALSE)
  if (type == "wald") {
    nm <- as.vector(outer(fit$ynames, fit$instruments, paste, sep = ":"))
    nm <- intersect(nm, names(fit$coefficients))
    V <- fit$vcov_all[[vcov]]
    if (is.null(V)) stop("Variance `", vcov, "` is not available for this fit.", call. = FALSE)
    st <- .cfcop_wald(fit$coefficients[nm], V[nm, nm, drop = FALSE])
    tab <- data.frame(test = "T1 Wald (beta_q = 0)", statistic = st, df = length(nm),
                      p.value = stats::pchisq(st, length(nm), lower.tail = FALSE),
                      variance = vcov)
    return(.cfcop_test_obj(tab, paste0("T1: over-identification, H0: beta_q = 0 (",
                                       paste(nm, collapse = ", "), ")"), interp))
  }
  if (is.null(fit2)) stop("T2 needs the E2 fit `fit2`.", call. = FALSE)
  .cfcop_check_fit(fit2)
  if (fit2$estimator != "E2") stop("`fit2` must be an E2 fit (flexible_control = TRUE).",
                                   call. = FALSE)
  if (!identical(fit$entity_ids, fit2$entity_ids) || fit$nobs != fit2$nobs)
    stop("The two fits must use the same entities and rows.", call. = FALSE)
  if (!isTRUE(all.equal(fit$first_stage$xdd, fit2$first_stage$xdd)))
    stop("The two fits must share the first stage (same instruments and regressors).",
         call. = FALSE)
  nm <- intersect(paste0(fit$ynames, ":", fit$endog), names(fit2$coefficients))
  nm <- intersect(nm, names(fit$coefficients))
  d <- fit$coefficients[nm] - fit2$coefficients[nm]
  ID <- fit$influence[, nm, drop = FALSE] - fit2$influence[, nm, drop = FALSE]
  Vd <- .cfcop_V_of(ID)
  st <- .cfcop_wald(d, Vd)
  Vnd <- fit$vcov_all$analytic[nm, nm, drop = FALSE] - fit2$vcov_all$analytic[nm, nm, drop = FALSE]
  tab <- data.frame(test = "T2 Hausman (E4 - E2)", statistic = st, df = length(nm),
                    p.value = stats::pchisq(st, length(nm), lower.tail = FALSE),
                    variance = "stacked influence functions")
  out <- .cfcop_test_obj(tab, paste0("T2: Hausman contrast of ", paste(nm, collapse = ", "),
                                     " between E4 and E2"), interp)
  out$difference <- d
  out$V_diff <- Vd
  out$V_naive_diff <- Vnd
  out
}

#' First stage of a Model D fit
#'
#' The within regression of the endogenous regressor on the time-varying
#' exogenous regressors (and the excluded instruments) and the rank
#' control.
#'
#' @param fit A `panelai_cfcopula` fit.
#' @return A list of class `cf_first_stage`: `coef` (within coefficients
#'   `pi`), `r2_within`, `xdd` (within residuals), `V`, `nu` (the control),
#'   `group` (the rank group of each row), `regressors`, `instruments`,
#'   `tie_share`.
#' @examples
#' d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 5)
#' fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
#'                    instruments = "q", margins = "gaussian",
#'                    vcov = "naive", n_starts = c(margin = 1),
#'                    control = list(diag_R = 0))
#' first_stage(fit)
#' @export
first_stage <- function(fit) {
  .cfcop_check_fit(fit)
  structure(fit$first_stage, class = "cf_first_stage")
}

#' @export
print.cf_first_stage <- function(x, digits = 4L, ...) {
  cat("Model D first stage: within regression of the endogenous regressor\n")
  print(x$coef, digits = digits)
  cat(sprintf("Within R^2 = %.4f; rows = %d; rank groups: %s\n", x$r2_within, length(x$xdd),
              paste(sort(unique(x$group)), collapse = ", ")))
  invisible(x)
}
