# ---------------------------------------------------------------------------
# Model B: S3 methods for class "panelai_mcopula". The fit has class
# c("panelai_fit", "panelai_mcopula"); the
# panelai_fit methods hand over to the methods below (R/methods.R).
# ---------------------------------------------------------------------------

# Analytic Jacobian of the links (link -> natural) at `par`.
.mcop_link_jac <- function(par, lay) {
  p <- length(par)
  J <- diag(p)
  par <- unname(par)
  for (j in seq_len(p)) {
    J[j, j] <- switch(lay$type[j],
                      log_sigma = , log_alpha = , log_sd_b = , log_theta = ,
                      log_theta_m1 = , log_nu_m2 = exp(par[j]),
                      re_z = , z_rho = 1 - tanh(par[j])^2,
                      1)
    if (lay$type[j] == "log_dcut") {
      J[j, ] <- J[j - 1L, ]
      J[j, j] <- exp(par[j])
    }
  }
  J
}

# Correlation matrix of a covariance matrix; a variable with zero variance (a
# random effect at the boundary sd_b = 0) has correlation 0 with the
# others (stats::cov2cor() would give NaN with a warning).
.mcop_cov2cor <- function(S) {
  d <- sqrt(pmax(diag(S), 0))
  inv <- ifelse(d > 0, 1 / d, 0)
  R <- S * outer(inv, inv)
  diag(R) <- 1
  R
}

# Natural scale from the reported link scale (coefficients are reported
# on the original scale of the regressors).
.mcop_nat_rep <- function(par, scale, model) {
  nat <- .mcop_natural(par * scale, model)
  jc <- model$layout$type == "coef"
  nat[jc] <- par[jc]
  nat
}

# Derived natural-scale quantities not in the layout: K = 3 implied RE
# correlation of (B, P) and, for Gaussian and t vines, the implied copula
# correlation of (A, B). `par` is the reported link-scale vector.
.mcop_extras <- function(par, fit) {
  if (!identical(fit$K, 3L)) return(numeric(0))
  jm <- fit$mcop
  pp <- .mcop_unpack(par * fit$scale, jm)
  o <- jm$order
  out <- numeric(0)
  if (any(jm$layout$type == "re_z")) {
    Rb <- .mcop_cov2cor(pp$Sigma_b)
    out[paste0("re:r_", o[["B"]], o[["P"]])] <- Rb[o[["B"]], o[["P"]]]
  }
  if (jm$copula$type %in% c("gaussian", "t")) {
    R <- .mcop_cop_corr(pp, jm)
    out[paste0("cop", o[["A"]], o[["B"]], ":rho")] <- R[o[["A"]], o[["B"]]]
  }
  out
}

# Numerical Jacobian (central differences) of a vector function of `par`.
# `scale` (the internal scale factors of `par`, fit$scale) puts the step on
# the internal scaled parameter (regressor scaling): the step of
# coordinate j is h max(1, |par_j s_j|) / s_j, so the Jacobian, and every
# delta-method standard error built from it, does not depend on the units of
# the regressors. Coordinates with a non-finite value (a random-effect
# standard deviation fixed at the boundary, log_sd_b = -Inf)
# get a zero column.
.mcop_numjac <- function(f, par, idx = seq_along(par), h = 1e-6, scale = NULL) {
  f0 <- f(par)
  J <- matrix(0, length(f0), length(par))
  if (is.null(scale)) scale <- rep(1, length(par))
  scale <- unname(as.numeric(scale))
  for (j in idx) {
    if (!is.finite(par[j])) next
    e <- h * max(1, abs(par[j] * scale[j])) / scale[j]
    p1 <- par
    p1[j] <- par[j] + e
    p2 <- par
    p2[j] <- par[j] - e
    J[, j] <- (f(p1) - f(p2)) / (2 * e)
  }
  J
}

# Natural-scale estimates with delta-method variance.
.mcop_natural_table <- function(fit, V) {
  lay <- fit$layout
  par <- fit$par
  nat <- .mcop_nat_rep(par, fit$scale, fit$mcop)
  J <- .mcop_link_jac(par, lay)
  est <- unname(nat)
  nm <- lay$natural
  Vn <- J %*% V %*% t(J)
  ex <- .mcop_extras(par, fit)
  if (length(ex)) {
    Je <- .mcop_numjac(function(p) .mcop_extras(p, fit), par,
                       idx = which(lay$block %in% c("re", "cop", "sd_b")), scale = fit$scale)
    est <- c(est, unname(ex))
    nm <- c(nm, names(ex))
    JJ <- rbind(J, Je)
    Vn <- JJ %*% V %*% t(JJ)
  }
  se <- sqrt(pmax(diag(Vn), 0))
  se[!is.finite(diag(Vn))] <- NA
  isnu <- nm == "cop:nu"
  se[isnu] <- NA
  fx <- c(!fit$free, rep(FALSE, length(ex)))
  # the implied correlation of a random effect at the boundary (sd_b = 0,
  # sd_b = 0) is fixed at 0
  if (length(ex)) {
    sdb <- .mcop_parts(par, fit)$sd_b
    jr <- grep("^re:r_[0-9][0-9]$", names(ex))
    for (j in jr) {
      kk <- as.integer(strsplit(sub("^re:r_", "", names(ex)[j]), "")[[1L]])
      if (any(sdb[kk] == 0)) fx[nrow(lay) + j] <- TRUE
    }
  }
  se[fx] <- NA
  dimnames(Vn) <- list(nm, nm)
  list(est = stats::setNames(est, nm), se = stats::setNames(se, nm), V = Vn, fixed = fx)
}

#' Methods for Model B fits
#'
#' Printing, summaries and extractors for objects returned by
#' [panel_mcopula()] (class `c("panelai_fit", "panelai_mcopula")`).
#'
#' `coef(scale = "link")` returns the estimates on the unconstrained scale
#' of the optimisation; `scale = "natural"`
#' returns standard deviations, the dispersion, thresholds, correlations,
#' copula parameters and, for three outcomes, the implied random-effect
#' correlation of the second pair and (Gaussian and t vines) the implied
#' copula correlation of the non-pivot pair. Natural-scale standard errors
#' are delta-method standard errors from the analytic Jacobian of the links.
#' No Wald standard error is reported for the degrees of freedom `nu` of a
#' t copula; use [profile_nu()].
#'
#' `logLik()` has `df` equal to the number of free parameters and `nobs`
#' equal to the number of entities `N` (the independent units), so `BIC()`
#' uses `log(N)`. `nobs()` returns the number of rows `n`. `fitted()`
#' returns the `n x K` matrix of marginal means `E[y_k | x]` (integrated over
#' the random effect; expected category code for ordered outcomes),
#' `residuals()` the response minus that matrix, and `predict()` the
#' marginal means or the fixed parts of the indices, also for new data
#' (which must contain the entity column when Mundlak means are used; the
#' means and `Ti` are computed within `newdata`, from the rows that the
#' listwise rule of the fit would keep: every regressor observed, and every
#' outcome that `newdata` contains observed, so that
#' `predict(fit, newdata = data)` equals `fitted(fit)` on the estimation
#' sample; with `cre_ti`, every entity must have a value of `Ti` that the
#' estimation sample had).
#'
#' @param x,object A `panelai_mcopula` fit.
#' @param scale `"link"` or `"natural"`.
#' @param type Variance type for `vcov()` and `summary()`: `NULL` (the type
#'   chosen when fitting), `"sandwich"` or `"hessian"` (ML only). For
#'   `predict()`: `"response"` (marginal means) or `"link"` (fixed parts
#'   `w'gamma` of the indices).
#' @param newdata Optional data frame for `predict()`.
#' @param digits Digits to print.
#' @param ... Not used.
#' @return `coef()`: named vector. `vcov()`: matrix. `logLik()`: a `logLik`
#'   object. `summary()`: an object of class `summary.panelai_mcopula`.
#'   `predict()`: `n x K` matrix. `print()` methods return their argument
#'   invisibly.
#' @examples
#' d <- panel_mcopula_sim(N = 50, T = 3, margins = c("gaussian", "poisson"),
#'                        copula = "frank", seed = 3)
#' fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
#'                      margins = c("gaussian", "poisson"), copula = "frank",
#'                      n_starts = c(margin = 1, dep = 1))
#' coef(fit)
#' coef(fit, scale = "natural")
#' logLik(fit)
#' AIC(fit)
#' BIC(fit)
#' nobs(fit)
#' head(fitted(fit))
#' \donttest{
#' summary(fit)
#' vcov(fit)[1:3, 1:3]
#' predict(fit, newdata = d[d$id <= 3, ])
#' }
#' @name panelai_mcopula-methods
NULL

#' @rdname panelai_mcopula-methods
#' @export
print.panelai_mcopula <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat(x$label, "\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  .mcop_print_header(x)
  cat("\nCoefficients (link scale):\n")
  print(x$coefficients, digits = digits)
  invisible(x)
}

.mcop_print_header <- function(x) {
  cat("Outcomes: ", paste0(x$ynames, " (", x$margins, ")", collapse = ", "), "\n", sep = "")
  if (x$K >= 2L) {
    if (x$K == 2L) {
      cf <- x$copula
      cat("Copula: ", cf$family, if (cf$rotation != 0) paste0(" rotated ", cf$rotation),
          "\n", sep = "")
    } else {
      o <- x$order
      yn <- x$ynames
      tr <- function(t) paste0(x$copula[[t]]$family,
                               if (x$copula[[t]]$rotation != 0) paste0(" ", x$copula[[t]]$rotation))
      cat("D-vine (latent scale), pivot ", yn[o[["P"]]], ": tree 1 (", yn[o[["A"]]], ", ",
          yn[o[["P"]]], ") ", tr("tree1a"), "; (", yn[o[["P"]]], ", ", yn[o[["B"]]], ") ",
          tr("tree1b"), "; tree 2 (", yn[o[["A"]]], ", ", yn[o[["B"]]], " | ",
          yn[o[["P"]]], ") ", tr("tree2"), "\n", sep = "")
    }
  }
  cat("Random effects: ", x$re, "; CRE: ", x$cre, if (x$cre_ti != "none")
    paste0(" (Ti terms: ", x$cre_ti, ")"), "\n", sep = "")
  cat("Method: ", if (x$method == "ifm") "IFM (two-step)" else "full ML",
      "; N = ", x$N, ", n = ", x$nobs, ", ",
      if (x$balanced) paste0("balanced, T = ", x$Tn) else
        paste0("unbalanced, Ti from ", min(x$Ti), " to ", max(x$Ti)), "\n", sep = "")
  cat("Log-likelihood: ", format(x$loglik, digits = 8), "; regular maximum: ",
      if (isTRUE(x$regular)) "yes" else "NO", "\n", sep = "")
  if (length(x$re_boundary))
    cat("Random effect at the boundary: ", paste(x$re_boundary, collapse = ", "),
        " (sd_b fixed at 0; inference on sd_b is non-standard, ",
        "Self and Liang 1987)\n", sep = "")
  if (length(x$re_corr_fixed))
    cat("Random-effect correlation fixed at 0: ", paste(x$re_corr_fixed, collapse = ", "),
        " (at the boundary; details in fit$boundary_refits)\n", sep = "")
  invisible(NULL)
}

#' @rdname panelai_mcopula-methods
#' @export
coef.panelai_mcopula <- function(object, scale = c("link", "natural"), ...) {
  scale <- match.arg(scale)
  if (scale == "link") return(object$coefficients)
  .mcop_natural_table(object, object$vcov_all[[1L]] * 0)$est
}

#' @rdname panelai_mcopula-methods
#' @export
vcov.panelai_mcopula <- function(object, type = NULL, scale = c("link", "natural"), ...) {
  scale <- match.arg(scale)
  V <- if (is.null(type) || identical(type, object$vcov_type)) object$vcov else {
    entry <- get_panel_model("mcopula")
    if (!is.character(type) || length(type) != 1L || !type %in% entry$vcov)
      stop("Variance type `", paste(type, collapse = " "),
           "` is not available for model `mcopula`.", call. = FALSE)
    .mcop_vcov_fun(object, type)
  }
  if (scale == "link") return(V)
  .mcop_natural_table(object, V)$V
}

#' @rdname panelai_mcopula-methods
#' @export
logLik.panelai_mcopula <- function(object, ...) {
  structure(object$loglik, df = sum(object$free), nobs = object$N, class = "logLik")
}

#' @rdname panelai_mcopula-methods
#' @export
summary.panelai_mcopula <- function(object, type = NULL, ...) {
  V <- vcov.panelai_mcopula(object, type = type)
  b <- object$coefficients
  se <- sqrt(pmax(diag(V), 0))
  se[!is.finite(diag(V))] <- NA
  se[!object$free] <- NA
  se[names(b) == "cop:log_nu_m2"] <- NA
  zz <- b / se
  tab <- cbind(Estimate = b, `Std. Error` = se, `z value` = zz,
               `Pr(>|z|)` = 2 * stats::pnorm(-abs(zz)))
  nt <- .mcop_natural_table(object, V)
  ntab <- cbind(Estimate = nt$est, `Std. Error` = nt$se)
  ll <- logLik.panelai_mcopula(object)
  runs <- object$runs
  # With one outcome the method is "ml" by convention and the runs are those
  # of the stage "margin": K = 1 is tested first. (Before, the run table of
  # the summary was empty for K = 1: "Runs: 0", no diagnostics line, and
  # print() stopped with "argument is of length zero" when the fit had no
  # regular maximum.) The
  # fit records its reported run (fit$reported_run), so that after an adopted
  # boundary refit the diagnostics are those of the refit run.
  rep_stage <- if (object$K == 1L) "margin" else if (object$method == "ml") "ml" else "dependence"
  rs <- runs[runs$stage == rep_stage, , drop = FALSE]
  # the reported run and the runs of its model (the run table
  # also holds boundary refit runs, accepted or not)
  rr <- object$reported_run
  if (!is.null(rr$run) && rr$stage == rep_stage && rr$run %in% rs$run) {
    grp <- function(l) ifelse(grepl(".", l, fixed = TRUE), sub("\\..*$", "", l),
                              sub("[0-9]+$", "", l))
    rs <- rs[grp(rs$run) == grp(rr$run), , drop = FALSE]
    best <- rs[match(rr$run, rs$run), , drop = FALSE]
  } else
    best <- if (any(rs$regular)) rs[which.max(ifelse(rs$regular, rs$loglik, -Inf)), ,
                                    drop = FALSE] else rs[which.max(rs$loglik), , drop = FALSE]
  diag_ <- list(code = best$code, optimizer = best$optimizer,
                max_score = best$max_score, decrement = best$decrement,
                min_eig_scaled = best$min_eig_scaled, max_se_link = best$max_se_link,
                n_runs = nrow(rs), n_regular = sum(rs$regular),
                n_best_repeat = object$flags$n_best_repeat,
                boundary = best$boundary)
  out <- list(call = object$call, label = object$label, x = object,
              coefficients = tab, natural = ntab,
              vcov_type = if (is.null(type)) object$vcov_type else type,
              loglik = object$loglik, aic = stats::AIC(ll), bic = stats::BIC(ll),
              df = attr(ll, "df"), regular = object$regular, diagnostics = diag_,
              quad = object$quad, notes = object$notes, nu = object$nu,
              discrete = any(object$margins != "gaussian") && object$K >= 2L,
              fixed = names(object$free)[!object$free])
  class(out) <- "summary.panelai_mcopula"
  out
}

#' @rdname panelai_mcopula-methods
#' @export
print.summary.panelai_mcopula <- function(x, digits = max(3L, getOption("digits") - 3L),
                                          ...) {
  cat(x$label, "\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  .mcop_print_header(x$x)
  vt <- switch(x$vcov_type,
               sandwich = if (x$x$method == "ifm") "Godambe (IFM sandwich, stacked entity scores)"
               else "sandwich clustered by entity",
               hessian = "inverse Hessian", x$vcov_type)
  cat("Variance: ", vt, "\n", sep = "")
  cat("AIC = ", format(x$aic, digits = 8), ", BIC = ", format(x$bic, digits = 8),
      " (", x$df, " free parameters; BIC with N entities)\n", sep = "")
  d <- x$diagnostics
  cat(sprintf(paste0("Diagnostics of the reported run: code %d (%s), max|score|/N = %.2g, ",
                     "Newton decrement = %.2g, min eigenvalue (scaled -H) = %.2g, ",
                     "max link SE = %.2g\n"),
              d$code, d$optimizer, d$max_score, d$decrement, d$min_eig_scaled,
              d$max_se_link))
  cat(sprintf("Runs: %d, regular: %d; runs reaching the best value (within 1e-4): %d\n",
              d$n_runs, d$n_regular, d$n_best_repeat))
  if (!isTRUE(x$regular))
    cat("WARNING: no regular maximum", if (nzchar(d$boundary)) paste0(" (", d$boundary, ")"),
        "; standard errors are not valid.\n", sep = "")
  q <- x$quad
  cat(sprintf(paste0("Quadrature: nq = %d (%s); delta_loglik = %s (threshold %s; largest ",
                     "entity change %s); delta_pivot = %s; fallbacks = %d\n"),
              q$nq, if (isTRUE(q$adaptive)) "adaptive" else "non-adaptive",
              format(q$delta_loglik, digits = 3),
              format(if (is.null(q$tol_delta)) NA_real_ else q$tol_delta, digits = 3),
              format(if (is.null(q$delta_entity_max)) NA_real_ else q$delta_entity_max,
                     digits = 3),
              format(q$delta_pivot, digits = 3), as.integer(q$n_fallback)))
  if (isTRUE(q$n_floor > 0))
    cat("Note: ", q$n_floor, " value(s) of period contributions at quadrature nodes at the ",
        "floor 1e-300 at the estimate.\n", sep = "")
  cat("\nLink scale:\n")
  stats::printCoefmat(x$coefficients, digits = digits, na.print = "")
  cat("\nNatural scale (delta-method standard errors):\n")
  print(x$natural, digits = digits, na.print = "")
  if (length(x$fixed))
    cat("Fixed parameters: ", paste(x$fixed, collapse = ", "), "\n", sep = "")
  if (length(x$x$re_boundary) || length(x$x$re_corr_fixed))
    cat("Note: the standard errors treat the parameters fixed at the boundary as known; ",
        "they ignore the data-driven boundary decision and, when the true sd_b is small but ",
        "not zero, the error of fixing it at 0. With discrete margins they can understate ",
        "the sampling variability (coverage 0.88 to 0.93 in a Monte Carlo design).\n",
        sep = "")
  if (!is.null(x$nu)) {
    if (x$nu$mode == "fixed") cat("nu fixed at ", format(x$nu$value), ".\n", sep = "")
    else cat("nu has no Wald interval (weakly identified); use profile_nu(fit) for a ",
             "profile-likelihood set.\n", sep = "")
  }
  if (x$discrete)
    cat("Note: tau and tail dependence describe the latent copula; they are not the ",
        "Kendall's tau of the observed outcomes.\n", sep = "")
  for (nt in x$notes) cat("Note: ", nt, "\n", sep = "")
  invisible(x)
}

#' @rdname panelai_mcopula-methods
#' @export
predict.panelai_mcopula <- function(object, newdata = NULL, type = c("response", "link"),
                                    ...) {
  type_pred <- match.arg(type)
  rows <- .mcop_rows(object, newdata)
  xb <- .mcop_xb_rows(object$par, object, rows)
  if (type_pred == "link") return(xb)
  .mcop_fitted(object, xb)
}

# Marginal means E[y_k | x] (integrated over b_k) at the fixed parts xb.
.mcop_fitted <- function(fit, xb = NULL) {
  if (is.null(xb)) xb <- .mcop_xb_rows(fit$par, fit, .mcop_rows(fit, NULL))
  pp <- .mcop_unpack(fit$par * fit$scale, fit$mcop)
  out <- xb
  for (k in seq_len(fit$K)) {
    mb <- .mcop_mbar(fit$margins[k], xb[, k], pp, k)
    out[, k] <- if (fit$margins[k] == "oprobit") drop(mb %*% fit$levels[[k]]) else mb
  }
  colnames(out) <- fit$ynames
  out
}
