# ---------------------------------------------------------------------------
# Model C: S3 methods for class "panelai_dyncopula". The
# panelai_fit methods hand over to these (R/methods.R, .has_model_method).
# ---------------------------------------------------------------------------

# Numerical Jacobian of f at the reported vector `par` with steps on the
# internal scale (regressor scaling of the data checks); non-finite coordinates get a
# zero column.
.dyncop_numjac <- function(f, par, scale, idx = seq_along(par), h = 1e-6) {
  f0 <- as.vector(f(par))
  J <- matrix(0, length(f0), length(par))
  for (j in idx) {
    if (!is.finite(par[j])) next
    hj <- h * max(1, abs(par[j] * scale[j])) / scale[j]
    pp <- par
    pp[j] <- par[j] + hj
    fp <- as.vector(f(pp))
    pp[j] <- par[j] - hj
    fm <- as.vector(f(pp))
    J[, j] <- (fp - fm) / (2 * hj)
  }
  J
}

# vcov() reports NA for the rows and columns of fixed
# parameters; the delta-method computations use the variance with zeros
# there (fixed values treated as known).
.dyncop_V0 <- function(fit, V = fit$vcov) {
  fr <- fit$free
  if (all(fr)) return(V)
  V[!fr, ] <- 0
  V[, !fr] <- 0
  V
}

.dyncop_fixed_note <- paste0("The standard errors treat the fixed parameters (`fixed`, or set ",
                             "at the boundary by the boundary refit) as known.")

# Natural-scale table: estimates and delta-method standard errors.
.dyncop_natural_table <- function(fit, V = fit$vcov) {
  lay <- fit$layout
  sc <- fit$scale
  f <- function(p) .dyncop_natural(p * sc, lay)
  est <- f(fit$par)
  J <- .dyncop_numjac(f, fit$par, sc, which(fit$free))
  Vn <- J %*% .dyncop_V0(fit, V) %*% t(J)
  se <- sqrt(pmax(diag(Vn), 0))
  se[!is.finite(diag(Vn))] <- NA
  # a natural coordinate that depends on no free
  # coordinate (a fixed one) is NA; one that is a function of free ones (r2 =
  # r1^2 at the "total" boundary, cut_k with a fixed gap) keeps its SE
  nofree <- rowSums(abs(J)) == 0
  se[nofree] <- NA
  Vn[nofree, ] <- NA
  Vn[, nofree] <- NA
  dimnames(Vn) <- list(names(est), names(est))
  list(est = est, se = se, V = Vn)
}

#' Methods for Model C fits
#'
#' `print`, `summary`, `coef`, `vcov`, `logLik` and `predict` for fits of
#' [panel_dyncop()]. `coef(fit)` and `vcov(fit)` are on the link scale
#' (coefficients in the units of the regressors); `scale = "natural"` gives
#' `sigma`, `sd_b`, `rho`, `theta`, `r1`, `r2`, `kappa` and the copula
#' parameters on their natural scale with delta-method variances.
#' `residuals()` are response residuals `y - E[y | w]` of the modelled rows
#' (`fit$resid_index` gives their entity and wave), and `predict()` returns
#' `E[y | w]` (`type = "response"`) or the fixed part of the index
#' (`type = "link"`) at the observed lag.
#'
#' @param x,object A `panelai_dyncopula` fit.
#' @param scale `"link"` or `"natural"`.
#' @param type For `vcov()` and `summary()`: `NULL` (the fitted type),
#'   `"sandwich"` or `"hessian"`. For `predict()`: `"response"` or `"link"`.
#' @param newdata Not supported for Model C (the lag and initial-condition
#'   columns need the whole sequence); must be `NULL`.
#' @param digits Number of significant digits.
#' @param ... Not used.
#' @return See the description; `summary()` returns an object of class
#'   `summary.panelai_dyncopula`.
#' @examples
#' d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 5)
#' fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
#'                     n_starts = 1)
#' summary(fit)
#' coef(fit, scale = "natural")
#' logLik(fit)
#' @name panelai_dyncopula-methods
NULL

#' @rdname panelai_dyncopula-methods
#' @export
print.panelai_dyncopula <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat(x$label, "\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  .dyncop_print_header(x)
  cat("\nCoefficients (link scale):\n")
  print(x$coefficients, digits = digits)
  invisible(x)
}

.dyncop_print_header <- function(x) {
  cat("Outcome: ", x$dyn$ycol, " (", x$margin, "); lag function: ",
      paste(x$dyn$lag$names, collapse = ", "), "\n", sep = "")
  fam <- x$family
  cat("Serial copula: ", fam, if (x$rotation != 0) paste0(" rotated ", x$rotation),
      if (x$dyn$link_type != "constant") paste0(" (", x$dyn$link_type, " link)"),
      if (isTRUE(x$dyn$gas)) " (score-driven, GAS)", "; initial conditions: ", x$initial,
      "\n", sep = "")
  cat("split: ", x$split, " (rule: ", x$split_rule, ")\n", sep = "")
  cat("Entities by modelled periods M_i: ",
      paste0(names(x$counts), ": ", as.vector(x$counts), collapse = ", "),
      "; n4 = ", x$n4, "\n", sep = "")
  if (nzchar(x$identification))
    cat("Source of identification of the split: ", x$identification, "\n", sep = "")
  cat("N = ", x$N, ", modelled rows = ", x$nobs, "; log-likelihood: ",
      format(x$loglik, digits = 8), "; regular maximum: ",
      if (isTRUE(x$regular)) "yes" else "NO",
      # regular in the coordinates left free by the refit
      if (isTRUE(x$regular) && isTRUE(x$flags$boundary_only))
        " (the boundary refit; no run of the multistart was regular)", "\n", sep = "")
  if (!is.null(x$boundary) && isTRUE(x$boundary$kept))
    cat("Boundary: ", x$boundary$name, " fixed (", if (x$boundary$name == "log_sd_b")
      "sd_b = 0" else "r2 = r1^2",
      if (isTRUE(x$boundary$kappa_fixed)) "; w1:kappa not identified, held at 1",
      "; non-standard inference)\n", sep = "")
  if (!is.null(x$boundary) && isTRUE(x$boundary$withheld))
    cat("Boundary: the refit sd_b = 0 (LR ", format(round(x$boundary$LR, 2), nsmall = 2),
        ") was not adopted under probit-type heckman (a probit, or an ordered probit with ",
        "two observed categories; a safeguard)\n",
        sep = "")
  if (isTRUE(x$unreliable))
    cat("WARNING: probit-type heckman (a probit, or an ordered probit with two observed ",
        "categories) without a regular maximum: the point estimates are not ",
        "reliable (the data hardly determine sd_b and kappa at T = 3); do not interpret ",
        "them or the estimands computed from them.\n", sep = "")
  # a boundary refit that is not a maximum is not adopted
  if (!is.null(x$boundary) && identical(x$boundary$maximum, FALSE))
    cat("Boundary: the refit ", if (x$boundary$name == "log_sd_b") "sd_b = 0" else "r2 = r1^2",
        " (log-likelihood ", format(round(x$boundary$loglik, 2), nsmall = 2),
        ") is not a maximum (the log-likelihood rises as ",
        if (x$boundary$name == "log_sd_b") "sd_b" else "r2",
        " leaves the boundary) and was not adopted (fit$boundary)\n", sep = "")
  # the outcome of the run from the mirror point
  if (isTRUE(x$mirror$attempted))
    cat("Mirror run: ", switch(x$mirror$outcome,
                               failed = paste0("FAILED (no regular maximum from the mirror ",
                                               "point: the basin of the opposite sign was not ",
                                               "explored; fit$mirror)"),
                               `same maximum` = "returned to the maximum of the starts",
                               # a run that ended at a non-regular point the starts had found
                               `returned to a point of the starts` =
                                 paste0("returned to a point that the starts had found (not a ",
                                        "regular maximum; fit$mirror)"),
                               x$mirror$outcome), "\n", sep = "")
  # several regular local maxima
  if (!is.null(x$maxima) && nrow(x$maxima) >= 2L)
    cat("Local maxima: ", nrow(x$maxima), " regular maxima were found (fit$maxima); the next ",
        "one is ", format(round(x$maxima$below[2L], 2), nsmall = 2), " below the highest\n",
        sep = "")
  if (!all(x$free)) cat("Note: ", .dyncop_fixed_note, "\n", sep = "")
  if (isTRUE(x$quad$n_floor > 0))
    cat("Note: ", x$quad$n_floor, " value(s) of pieces of sequence contributions at ",
        "quadrature nodes at the floor 1e-300 at the estimate.\n", sep = "")
  invisible(NULL)
}

#' @rdname panelai_dyncopula-methods
#' @export
coef.panelai_dyncopula <- function(object, scale = c("link", "natural"), ...) {
  scale <- match.arg(scale)
  if (scale == "link") return(object$coefficients)
  .dyncop_natural(object$par * object$scale, object$layout)
}

#' @rdname panelai_dyncopula-methods
#' @export
vcov.panelai_dyncopula <- function(object, type = NULL, scale = c("link", "natural"), ...) {
  scale <- match.arg(scale)
  V <- if (is.null(type) || identical(type, object$vcov_type)) object$vcov else {
    if (!is.character(type) || length(type) != 1L || !type %in% c("sandwich", "hessian"))
      stop("Variance type `", paste(type, collapse = " "),
           "` is not available for model `dyncopula`.", call. = FALSE)
    .dyncop_vcov_fun(object, type)
  }
  if (scale == "link") return(V)
  .dyncop_natural_table(object, V)$V
}

#' @rdname panelai_dyncopula-methods
#' @export
logLik.panelai_dyncopula <- function(object, ...) {
  structure(object$loglik, df = sum(object$free), nobs = object$N, class = "logLik")
}

#' @rdname panelai_dyncopula-methods
#' @export
summary.panelai_dyncopula <- function(object, type = NULL, ...) {
  V <- vcov.panelai_dyncopula(object, type = type)
  b <- object$coefficients
  se <- sqrt(pmax(diag(V), 0))
  se[!is.finite(diag(V))] <- NA
  se[!object$free] <- NA
  se[names(b) == "cop:log_nu_m2"] <- NA
  zz <- b / se
  tab <- cbind(Estimate = b, `Std. Error` = se, `z value` = zz,
               `Pr(>|z|)` = 2 * stats::pnorm(-abs(zz)))
  nt <- .dyncop_natural_table(object, V)
  keep <- object$layout$type != "coef"
  ntab <- cbind(Estimate = nt$est, `Std. Error` = nt$se)[keep, , drop = FALSE]
  ll <- logLik.panelai_dyncopula(object)
  out <- list(call = object$call, label = object$label, x = object, coefficients = tab,
              natural = ntab, vcov_type = if (is.null(type)) object$vcov_type else type,
              loglik = object$loglik, aic = stats::AIC(ll), bic = stats::BIC(ll),
              df = attr(ll, "df"), regular = object$regular, quad = object$quad,
              notes = object$notes, warnings = object$warnings,
              fixed = names(object$free)[!object$free])
  class(out) <- "summary.panelai_dyncopula"
  out
}

#' @rdname panelai_dyncopula-methods
#' @export
print.summary.panelai_dyncopula <- function(x, digits = max(3L, getOption("digits") - 3L),
                                            ...) {
  cat(x$label, "\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  .dyncop_print_header(x$x)
  cat("Variance: ", switch(x$vcov_type, sandwich = "sandwich clustered by entity",
                           hessian = "inverse Hessian", x$vcov_type), "\n", sep = "")
  cat("AIC = ", format(x$aic, digits = 8), ", BIC = ", format(x$bic, digits = 8),
      " (", x$df, " free parameters; BIC with N entities)\n", sep = "")
  if (!isTRUE(x$regular))
    cat("WARNING: no regular maximum; standard errors are not valid.\n")
  q <- x$quad
  cat(sprintf("Quadrature: nq = %d; delta_loglik with 2 nq + 1 nodes = %s\n",
              as.integer(q$nq), format(q$delta_loglik, digits = 3)))
  if (!is.null(x$x$gas_info))
    cat(sprintf("GAS information (smallest eigenvalue, correlation form): %.3g\n",
                x$x$gas_info))
  cat("\nLink scale:\n")
  stats::printCoefmat(x$coefficients, digits = digits, na.print = "")
  if (nrow(x$natural)) {
    cat("\nNatural scale (delta-method standard errors):\n")
    print(x$natural, digits = digits, na.print = "")
  }
  if (length(x$fixed)) cat("Fixed parameters: ", paste(x$fixed, collapse = ", "), "\n",
                           sep = "")
  if (x$x$margin != "gaussian" && x$x$family != "independence")
    cat("Note: tau and tail dependence describe the latent serial copula, not the observed ",
        "outcomes.\n", sep = "")
  for (nt in x$notes) cat("Note: ", nt, "\n", sep = "")
  invisible(x)
}

#' @rdname panelai_dyncopula-methods
#' @export
predict.panelai_dyncopula <- function(object, newdata = NULL, type = c("response", "link"),
                                      ...) {
  type <- match.arg(type)
  if (!is.null(newdata))
    stop("predict() with `newdata` is not available for Model C (the lag and ",
         "initial-condition columns need the whole sequence of an entity).", call. = FALSE)
  if (type == "link") return(.dyncop_xb(object))
  object$fitted.values
}
