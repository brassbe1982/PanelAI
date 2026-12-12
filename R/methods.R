# ---------------------------------------------------------------------------
# S3 methods for panelai_fit
# ---------------------------------------------------------------------------

# A fit has class c("panelai_fit", "panelai_<model>") (the plugin contract).
# A model that writes its own method for "panelai_<model>" (Model B) gets it
# through NextMethod() from the panelai_fit method.
.has_model_method <- function(generic, x) {
  cl <- class(x)
  length(cl) >= 2L && cl[1L] == "panelai_fit" &&
    !is.null(utils::getS3method(generic, cl[2L], optional = TRUE))
}

#' Methods for fitted panel models
#'
#' Extractors and printing for objects returned by [panel_lm()] and its
#' wrappers.
#'
#' `residuals()` returns the residuals of the transformed regression (entity
#' demeaned for within fits, quasi-demeaned for random effects and Mundlak
#' fits, differenced rows for first differences, one per entity for between
#' fits, stacked entity residuals for mean group fits). `fitted()` returns
#' fitted values on the scale of the response: `y - residuals` for pooled,
#' within (including the estimated effects) and mean group fits, the
#' linear predictor `z'delta` for random effects and Mundlak fits, the
#' fitted differences for first differences and the fitted entity means for
#' between fits. `nobs()` is the number of rows `n` of the estimation sample.
#'
#' @param x,object A `panelai_fit`.
#' @param type Variance type for `vcov()` and `summary()`: `NULL` (the type
#'   chosen when fitting) or one of the types the model accepts
#'   (`"conventional"`, `"cluster"`, `"cluster_ss"` for the least squares
#'   models; see [panel_models()]). Mean group fits have only `"mg"`.
#' @param newdata Optional data frame for `predict()`. Supported for pooled,
#'   between, random effects and one-way within fits (the latter needs the
#'   entity column and returns `NA` for entities not in the estimation
#'   sample).
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#' @return `coef()`: named numeric vector. `vcov()`: matrix. `nobs()`:
#'   integer. `residuals()`, `fitted()`, `predict()`: numeric vectors.
#'   `summary()`: an object of class `summary.panelai_fit` holding the
#'   coefficient table. `print()` methods return their argument invisibly.
#' @examples
#' set.seed(1)
#' d <- expand.grid(t = 1:5, id = 1:15)
#' d$x <- rnorm(nrow(d))
#' d$y <- 2 + d$x + rnorm(15)[d$id] + rnorm(nrow(d))
#' m <- panel_re(y ~ x, d, id = "id", time = "t")
#' m
#' summary(m, type = "cluster")
#' coef(m)
#' vcov(m, type = "cluster_ss")
#' nobs(m)
#' head(residuals(m))
#' head(fitted(m))
#' predict(m, newdata = data.frame(x = c(0, 1)))
#' @name panelai_fit
NULL

#' @rdname panelai_fit
#' @export
print.panelai_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  if (.has_model_method("print", x)) return(NextMethod())
  cat(x$label, if (identical(x$effect, "twoways")) "(two-way)", "\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  cat("N = ", x$N, ", n = ", x$nobs, ", ",
      if (x$balanced) paste0("balanced, T = ", x$Tn) else
        paste0("unbalanced, Ti from ", min(x$Ti), " to ", max(x$Ti)), "\n", sep = "")
  if (!is.null(x$sigma2)) {
    cat("Variance components: ",
        paste(names(x$sigma2), format(x$sigma2, digits = digits), sep = " = ",
              collapse = ", "), "\n", sep = "")
  }
  cat("\nCoefficients:\n")
  print(x$coefficients, digits = digits)
  if (length(x$aliased))
    cat("Aliased (dropped): ", paste(x$aliased, collapse = ", "), "\n", sep = "")
  for (nt in x$notes) cat("Note: ", nt, "\n", sep = "")
  invisible(x)
}

#' @rdname panelai_fit
#' @export
summary.panelai_fit <- function(object, type = NULL, ...) {
  if (.has_model_method("summary", object)) return(NextMethod())
  V <- stats::vcov(object, type = type)
  b <- object$coefficients
  se <- sqrt(diag(V))
  st <- b / se
  if (object$inference == "t") {
    p <- 2 * stats::pt(-abs(st), object$df.residual)
    cn <- c("Estimate", "Std. Error", "t value", "Pr(>|t|)")
  } else {
    p <- 2 * stats::pnorm(-abs(st))
    cn <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  }
  tab <- cbind(b, se, st, p)
  dimnames(tab) <- list(names(b), cn)
  out <- list(call = object$call, label = object$label, effect = object$effect,
              coefficients = tab,
              vcov_type = if (is.null(type)) object$vcov_type else type,
              df.residual = object$df.residual, N = object$N, nobs = object$nobs,
              balanced = object$balanced, Ti = object$Ti, sigma2 = object$sigma2,
              aliased = object$aliased, notes = object$notes)
  class(out) <- "summary.panelai_fit"
  out
}

#' @rdname panelai_fit
#' @export
print.summary.panelai_fit <- function(x, digits = max(3L, getOption("digits") - 3L),
                                      ...) {
  cat(x$label, if (identical(x$effect, "twoways")) "(two-way)", "\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  cat("N = ", x$N, ", n = ", x$nobs, ", ",
      if (x$balanced) "balanced" else
        paste0("unbalanced, Ti from ", min(x$Ti), " to ", max(x$Ti)),
      "; residual df = ", x$df.residual, "\n", sep = "")
  vt <- switch(x$vcov_type, conventional = "conventional",
               cluster = "cluster-robust by entity (c = 1)",
               cluster_ss = "cluster-robust by entity, small-sample factor",
               mg = "mean group (dispersion of entity estimates)", x$vcov_type)
  cat("Variance: ", vt, "\n", sep = "")
  if (!is.null(x$sigma2))
    cat("Variance components: ",
        paste(names(x$sigma2), format(x$sigma2, digits = digits), sep = " = ",
              collapse = ", "), "\n", sep = "")
  cat("\n")
  stats::printCoefmat(x$coefficients, digits = digits)
  if (length(x$aliased))
    cat("Aliased (dropped): ", paste(x$aliased, collapse = ", "), "\n", sep = "")
  for (nt in x$notes) cat("Note: ", nt, "\n", sep = "")
  invisible(x)
}

#' @rdname panelai_fit
#' @export
coef.panelai_fit <- function(object, ...) {
  if (.has_model_method("coef", object)) return(NextMethod())
  object$coefficients
}

#' @rdname panelai_fit
#' @export
vcov.panelai_fit <- function(object, type = NULL, ...) {
  if (.has_model_method("vcov", object)) return(NextMethod())
  if (is.null(type) || identical(type, object$vcov_type)) return(object$vcov)
  entry <- get_panel_model(object$model)
  if (!is.character(type) || length(type) != 1L || !type %in% entry$vcov)
    stop("Variance type `", paste(type, collapse = " "),
         "` is not available for model `", object$model, "`.", call. = FALSE)
  if (!is.null(entry$vcov_fun)) return(entry$vcov_fun(object, type))
  if (is.null(object$ls))
    stop("Variance type `", type, "` cannot be recomputed for this fit.",
         call. = FALSE)
  ls_vcov(object$ls, type, object$df.residual)
}

#' @rdname panelai_fit
#' @export
nobs.panelai_fit <- function(object, ...) object$nobs

#' @rdname panelai_fit
#' @export
residuals.panelai_fit <- function(object, ...) object$residuals

#' @rdname panelai_fit
#' @export
fitted.panelai_fit <- function(object, ...) object$fitted.values

#' @rdname panelai_fit
#' @export
predict.panelai_fit <- function(object, newdata = NULL, ...) {
  if (.has_model_method("predict", object)) return(NextMethod())
  if (is.null(newdata)) return(object$fitted.values)
  ok <- object$model %in% c("pooling", "between", "random") ||
    (object$model == "within" && identical(object$effect, "individual"))
  if (!ok)
    stop("predict() with `newdata` is not available for model `", object$model,
         if (!is.null(object$effect)) paste0(" (", object$effect, ")"), "`.",
         call. = FALSE)
  tt <- stats::delete.response(object$terms)
  mf <- stats::model.frame(tt, newdata, xlev = object$xlevels,
                           na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mf, contrasts.arg = object$contrasts)
  b <- object$coefficients
  out <- drop(X[, names(b), drop = FALSE] %*% b)
  if (object$model == "within") {
    if (!object$id %in% names(newdata))
      stop("`newdata` needs the entity column `", object$id, "`.", call. = FALSE)
    # Match entities by value: numeric ids of either storage
    # type match; other ids are compared as character.
    nid <- newdata[[object$id]]
    eid <- object$entity_ids
    pos <- if (is.numeric(nid) && is.numeric(eid)) match(nid, eid) else
      match(as.character(nid), as.character(eid))
    out <- out + unname(object$fixef[pos])
  }
  unname(out)
}
