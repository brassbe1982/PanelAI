# ---------------------------------------------------------------------------
# Model D: S3 methods for class "panelai_cfcopula" and the estimands.
# ---------------------------------------------------------------------------

# Natural-scale table of a Model D fit with delta-method variance (link
# Jacobian of the internal layout).
.cfcop_natural_table <- function(fit, V) {
  jm <- fit$mods$jm
  map <- fit$mods$map_j
  keep <- !is.na(map)
  sc <- fit$est$sc
  par_int <- fit$est$psi / sc
  nat <- .mcop_nat_rep(par_int, sc, jm)[keep]
  J <- .mcop_link_jac(par_int, jm$layout)[keep, keep, drop = FALSE]
  Vn <- J %*% V %*% t(J)
  nm <- fit$layout$natural
  se <- sqrt(pmax(diag(Vn), 0))
  se[!is.finite(diag(Vn)) | !fit$free] <- NA
  dimnames(Vn) <- list(nm, nm)
  list(est = stats::setNames(unname(nat), nm), se = stats::setNames(se, nm), V = Vn)
}

#' Methods for Model D fits
#'
#' Printing, summaries and extractors for objects returned by
#' [panel_cfcop()] (class `c("panelai_fit", "panelai_cfcopula")`). The
#' coefficients are on the link scale (names as in [panel_cfcop()]);
#' `coef(scale = "natural")` gives standard deviations, correlations and
#' copula parameters. `vcov(type = )` returns the analytic two-step, the
#' naive or the bootstrap variance. `summary()` prints both scales, the
#' estimator, the first-stage summary and, for the copula-only estimators
#' (E1, E4), the non-normality diagnostic with its warnings. For E2 the
#' coefficients of the flexible control (`cf.*`, their means) and the
#' intercept are nuisance coefficients of a series approximation: their
#' standard errors hold the knots fixed, so `summary()` prints them without
#' z and p values. `logLik()` is the log-likelihood at the estimate: for one
#' outcome the maximised likelihood, for two outcomes the joint
#' log-likelihood at the IFM estimate (`method = "ifm"`) or its maximum
#' (`"ml"`), always with the control's density factor 1.
#' `fitted()` returns the marginal
#' means of the outcomes (structural: the control integrated out),
#' `residuals()` the outcomes minus these.
#'
#' @param x,object A `panelai_cfcopula` fit.
#' @param scale `"link"` or `"natural"`.
#' @param type Variance type: `NULL` (that of the fit), `"analytic"`,
#'   `"naive"` or `"bootstrap"` (if computed).
#' @param newdata Not supported (the control needs the first stage of the
#'   estimation sample); `NULL` only.
#' @param digits Digits to print.
#' @param ... Not used.
#' @return `coef()`: named vector; `vcov()`: matrix; `logLik()`: `logLik`
#'   object; `summary()`: object of class `summary.panelai_cfcopula`;
#'   `predict()`: `n x K` matrix of marginal means.
#' @examples
#' d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", seed = 6)
#' fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
#'                    instruments = "q", margins = "gaussian",
#'                    vcov = "naive", n_starts = c(margin = 1),
#'                    control = list(diag_R = 0))
#' coef(fit)
#' coef(fit, scale = "natural")
#' logLik(fit)
#' \donttest{
#' summary(fit)
#' }
#' @name panelai_cfcopula-methods
NULL

#' @rdname panelai_cfcopula-methods
#' @export
print.panelai_cfcopula <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat(x$label, "\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  .cfcop_print_header(x)
  cat("\nCoefficients (link scale):\n")
  print(x$coefficients, digits = digits)
  invisible(x)
}

.cfcop_print_header <- function(x) {
  cat("Estimator: ", .cfcop_est_label[[x$estimator]], "\n", sep = "")
  cat("Outcomes: ", paste0(x$ynames, " (", x$margins, ")", collapse = ", "),
      "; endogenous regressor: ", x$endog,
      if (length(x$instruments)) paste0("; instruments: ", paste(x$instruments, collapse = ", ")),
      "\n", sep = "")
  if (x$estimator != "E2")
    cat("Endogeneity link: ", x$link, if (x$link_rotation != 0) paste0(" rotated ", x$link_rotation),
        if (x$K == 2L) paste0("; period copula given the control: ", x$copula), "\n", sep = "")
  else cat("Flexible control: nu plus a cubic B-spline in the within residual",
           if (x$K == 2L) paste0("; period copula: ", x$copula), "\n", sep = "")
  cat("Control: within residual ranked by ", if (x$rank_by == "Ti") "T_i group" else "pooled",
      if (!isTRUE(x$has_meannu)) "; mean.nu dropped (identically zero)", "\n", sep = "")
  cat("Method: ", if (x$method == "ifm") "IFM (two-step)" else "maximum likelihood",
      "; N = ", x$N, ", n = ", x$nobs, ", ",
      if (x$balanced) paste0("balanced, T = ", x$Tn) else
        paste0("unbalanced, Ti from ", min(x$Ti), " to ", max(x$Ti)), "\n", sep = "")
  cat("Log-likelihood: ", format(x$loglik, digits = 8), "; regular maximum: ",
      if (isTRUE(x$regular)) "yes" else "NO", "\n", sep = "")
  if (length(x$re_boundary))
    cat("Random effect at the boundary: ", paste(x$re_boundary, collapse = ", "),
        " (sd_b fixed at 0)\n", sep = "")
  if (length(x$re_corr_fixed))
    cat("Random-effect correlation(s) fixed at 0 at the boundary: ",
        paste(x$re_corr_fixed, collapse = ", "), "\n", sep = "")
  invisible(NULL)
}

#' @rdname panelai_cfcopula-methods
#' @export
coef.panelai_cfcopula <- function(object, scale = c("link", "natural"), ...) {
  scale <- match.arg(scale)
  if (scale == "link") return(object$coefficients)
  .cfcop_natural_table(object, object$vcov_all$naive * 0)$est
}

#' @rdname panelai_cfcopula-methods
#' @export
vcov.panelai_cfcopula <- function(object, type = NULL, scale = c("link", "natural"), ...) {
  scale <- match.arg(scale)
  V <- if (is.null(type) || identical(type, object$vcov_type)) object$vcov else {
    if (!is.character(type) || length(type) != 1L ||
        !type %in% c("default", "analytic", "naive", "bootstrap"))
      stop("Variance type `", paste(type, collapse = " "),
           "` is not available for model `cfcopula`.", call. = FALSE)
    .cfcop_vcov_fun(object, type)
  }
  if (scale == "link") return(V)
  .cfcop_natural_table(object, V)$V
}

#' @rdname panelai_cfcopula-methods
#' @export
logLik.panelai_cfcopula <- function(object, ...) {
  structure(object$loglik, df = sum(object$free), nobs = object$N, class = "logLik")
}

#' @rdname panelai_cfcopula-methods
#' @export
summary.panelai_cfcopula <- function(object, type = NULL, ...) {
  V <- vcov.panelai_cfcopula(object, type = type)
  b <- object$coefficients
  se <- sqrt(pmax(diag(V), 0))
  se[!is.finite(diag(V)) | !object$free] <- NA
  zz <- b / se
  # no tests on the nuisance coefficients of E2's series
  # (the flexible control, its means, the intercept)
  if (identical(object$estimator, "E2")) {
    # mean.nu, the entity mean of the control, is one of them
    nui <- grepl("(^|:)(mean\\.)?cf\\.", names(b)) | grepl(":\\(Intercept\\)$", names(b)) |
      grepl("(^|:)mean\\.nu$", names(b))
    zz[nui] <- NA
  }
  tab <- cbind(Estimate = b, `Std. Error` = se, `z value` = zz,
               `Pr(>|z|)` = 2 * stats::pnorm(-abs(zz)))
  nt <- .cfcop_natural_table(object, V)
  out <- list(call = object$call, label = object$label, x = object, coefficients = tab,
              natural = cbind(Estimate = nt$est, `Std. Error` = nt$se),
              vcov_type = if (is.null(type)) object$vcov_type else type,
              diagnostics = object$diagnostics, notes = object$notes,
              first_stage = object$first_stage)
  class(out) <- "summary.panelai_cfcopula"
  out
}

#' @rdname panelai_cfcopula-methods
#' @export
print.summary.panelai_cfcopula <- function(x, digits = max(3L, getOption("digits") - 3L),
                                           ...) {
  o <- x$x
  cat(x$label, "\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  .cfcop_print_header(o)
  vt <- switch(x$vcov_type,
               analytic = "analytic two-step (accounts for the first stage and the rank step)",
               bootstrap = paste0("entity bootstrap of the whole procedure (B = ", o$B, ")"),
               naive = "naive (control treated as data; valid only for T0, and only in the cases of ?exog_test)",
               x$vcov_type)
  cat("Variance: ", vt, "\n", sep = "")
  if (identical(x$vcov_type, "bootstrap") && !is.null(o$boot)) {
    nirr <- attr(o$boot, "n_irregular")
    nfl <- attr(o$boot, "n_failed")
    cat("Bootstrap: conditional on the full-sample refit decisions; ",
        if (is.null(nfl)) 0L else nfl, " failed and ", if (is.null(nirr)) 0L else nirr,
        " irregular replication(s) of ", o$B, "\n", sep = "")
  }
  # standard errors with fixed values
  if (!all(o$free) || length(o$re_boundary) || length(o$re_corr_fixed))
    cat("Note: the standard errors treat the parameters fixed at the boundary (and those ",
        "fixed by the user) as known.\n", sep = "")
  fs <- x$first_stage
  cat(sprintf("First stage: within R^2 = %.4f%s\n", fs$r2_within,
              if (length(fs$instruments)) paste0("; instrument coefficient(s): ",
                paste(sprintf("%s = %.4g", fs$instruments, fs$coef[fs$instruments]),
                      collapse = ", ")) else ""))
  if (!isTRUE(o$regular))
    cat("WARNING: no regular maximum; standard errors are not valid.\n")
  if (isTRUE(o$quad$n_floor > 0))
    cat("Note: ", o$quad$n_floor, " value(s) of period contributions at quadrature nodes at ",
        "the floor 1e-300 at the estimate.\n", sep = "")
  cat("\nLink scale:\n")
  stats::printCoefmat(x$coefficients, digits = digits, na.print = "")
  cat("\nNatural scale (delta-method standard errors):\n")
  print(x$natural, digits = digits, na.print = "")
  if (o$estimator %in% c("E1", "E4")) {
    cat("\nNon-normality diagnostic:\n")
    print(x$diagnostics$table, digits = 3L, row.names = FALSE)
    for (w in x$diagnostics$warnings) cat("Warning: ", w, "\n", sep = "")
  }
  if (o$estimator == "E1")
    cat("Note: E1 (copula only) is a sensitivity analysis: identified by the non-normality of ",
        "the within innovation only, and possibly badly biased when the endogeneity runs ",
        "through the raw innovation.\n", sep = "")
  for (nt in x$notes) cat("Note: ", nt, "\n", sep = "")
  invisible(x)
}

#' @rdname panelai_cfcopula-methods
#' @param parm Parameters (names or positions); default all.
#' @param level Confidence level.
#' @param method `"wald"` (estimate +- quantile x standard error of the fit's
#'   variance) or `"percentile"` (percentiles of the bootstrap estimates; fits
#'   with `vcov = "bootstrap"` only).
#' @export
confint.panelai_cfcopula <- function(object, parm, level = 0.95,
                                     method = c("wald", "percentile"), ...) {
  method <- match.arg(method)
  b <- object$coefficients
  if (missing(parm)) parm <- names(b)
  if (is.numeric(parm)) parm <- names(b)[parm]
  a <- (1 - level) / 2
  lab <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 3), "%")
  out <- matrix(NA_real_, length(parm), 2L, dimnames = list(parm, lab))
  if (method == "wald") {
    se <- sqrt(pmax(diag(object$vcov), 0))[parm]
    out[, 1L] <- b[parm] - stats::qnorm(1 - a) * se
    out[, 2L] <- b[parm] + stats::qnorm(1 - a) * se
  } else {
    if (is.null(object$boot))
      stop("Percentile intervals need the bootstrap: refit with vcov = \"bootstrap\".",
           call. = FALSE)
    bt <- object$boot[stats::complete.cases(object$boot), parm, drop = FALSE]
    out[] <- t(apply(bt, 2L, stats::quantile, probs = c(a, 1 - a), names = FALSE))
  }
  out[!object$free[parm], ] <- NA_real_
  out
}

#' @rdname panelai_cfcopula-methods
#' @export
predict.panelai_cfcopula <- function(object, newdata = NULL, ...) {
  if (!is.null(newdata))
    stop("predict() for Model D works on the estimation sample only (newdata = NULL): the ",
         "control needs the first stage.", call. = FALSE)
  object$fitted.values
}

# ---- estimands ----------------------------------------------------------------------

#' Average partial effects of a Model D fit
#'
#' Structural average partial effects: Model
#' B's formulas ([ape()]) at the parameters of Model D, with the control
#' integrated out (the latent uniform at its marginal law), for the
#' endogenous regressor and the exogenous regressors. `ape(fit, ...)` on a
#' Model D fit calls `cf_ape(fit, ..., hold = "none")`. `hold = "control"`
#' gives the conditional effect at the observed control (labelled "not
#' structural"), for the Gaussian link and latent-normal margins
#' (Gaussian, probit, ordered probit, Tobit) and a regressor entering its
#' own column only: the conditional index is `eta + sigma rho nu` with the
#' disturbance scale `sigma sqrt(1 - rho^2)`. For E2 the flexible control
#' columns are held at their observed values. Standard errors: delta method
#' with the variance of the fit (two-step, bootstrap or naive as chosen);
#' `population = TRUE` uses the two-step influence functions.
#'
#' @param fit A `panelai_cfcopula` fit.
#' @param outcome Outcome name or position.
#' @param variable Regressor (as in [ape()]).
#' @param hold `"none"` (structural) or `"control"`.
#' @param population,type As in [ape()].
#' @return A data frame as [ape()].
#' @examples
#' d <- panel_cfcop_sim(N = 60, T = 3, margins = "probit", seed = 7)
#' fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
#'                    instruments = "q", margins = "probit",
#'                    vcov = "naive", n_starts = c(margin = 1),
#'                    control = list(diag_R = 0))
#' cf_ape(fit, "y1", "x")
#' \donttest{
#' cf_ape(fit, "y1", "x", hold = "control")
#' }
#' @export
cf_ape <- function(fit, outcome, variable, hold = c("none", "control"), population = FALSE,
                   type = c("auto", "continuous", "discrete")) {
  .cfcop_check_fit(fit)
  hold <- match.arg(hold)
  type <- match.arg(type)
  ib <- fit$internal
  k <- .mcop_outcome_index(fit, outcome)
  y <- fit$ynames[k]
  if (hold == "none") {
    out <- ape(ib, y, variable, population = population, type = type)
    attr(out, "note") <- "structural: the control integrated out"
    return(out)
  }
  if (fit$estimator == "E2" || fit$link != "gaussian" ||
      !fit$margins[k] %in% c("gaussian", "probit", "oprobit", "tobit"))
    stop("hold = \"control\" is implemented for the Gaussian link with Gaussian, probit, ",
         "ordered probit and Tobit margins.", call. = FALSE)
  rows <- .mcop_rows(ib, NULL, complete = TRUE)
  rg <- .mcop_regressor(ib, k, variable, rows)
  if (is.null(rg) || rg$kind != "simple")
    stop("hold = \"control\" needs a regressor that enters its own column only.", call. = FALSE)
  if (type == "auto") type <- if (rg$binary) "discrete" else "continuous"
  lay <- ib$layout
  jl <- which(lay$block == "cop" & lay$pair %in% (if (ib$K == 2L) "12" else
    if (k == 1L) "tree1a" else "tree1b"))
  nu <- fit$prep$nu
  mg <- fit$margins[k]
  whats <- if (mg == "tobit") c("mean", "pos") else "mean"
  res <- list()
  for (wh in whats) {
    gfun <- function(p) {
      pp <- .mcop_parts(p, ib)
      rho <- tanh(p[[jl]])
      sig <- if (mg %in% c("gaussian", "tobit")) pp$sigma[k] else 1
      eta <- .mcop_xb_rows(p, ib, rows)[, k] + sig * rho * nu
      # conditional scale s^2 = sigma^2 (1 - rho^2) + sd_b^2 (Gaussian link)
      s <- sqrt(sig^2 * (1 - rho^2) + pp$sd_b[k]^2)
      beta <- p[[paste0(y, ":", rg$col)]]
      if (type == "continuous") beta * .cfcop_cmean(mg, eta, s, pp$kappa[[k]], wh, TRUE) else
        .cfcop_cmean(mg, eta + beta * (1 - rg$x), s, pp$kappa[[k]], wh) -
          .cfcop_cmean(mg, eta - beta * rg$x, s, pp$kappa[[k]], wh)
    }
    r <- .mcop_estimand_var(ib, gfun, rows, which(lay$k %in% k | seq_len(nrow(lay)) %in% jl),
                            population)
    q <- switch(mg, gaussian = "E[y | nu]", probit = "P(y = 1 | nu)",
                oprobit = paste0("P(y = ", fit$prep$oc$levels[[k]], " | nu)"),
                tobit = if (wh == "mean") "E[y | nu]" else "P(y > 0 | nu)")
    res[[wh]] <- data.frame(outcome = y, variable = variable, quantity = q,
                            estimate = unname(r$est), std.error = unname(r$se),
                            stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, res)
  rownames(out) <- NULL
  attr(out, "type") <- type
  attr(out, "note") <- "conditional on the observed control: not structural"
  out
}

# ape(), joint_prob() and joint_pe() on a Model D fit: Model B's estimands
# of the internal object (the structural estimands are Model B's at Model D's
# parameters, the control integrated out; for K = 2 joint probabilities use the
# vine with the pivot cell (0, 1] for the control).
# `newdata` is not supported for Model D (the control of new
# rows would need the first stage and the ranks of the estimation sample).
.cfcop_dispatch <- function(fit, what, newdata, ...) {
  if (!is.null(newdata))
    stop(what, "() on a Model D fit works on the estimation sample only (newdata = NULL).",
         call. = FALSE)
  a <- list(...)
  switch(what,
    ape = cf_ape(fit, a$outcome, a$variable, hold = if (is.null(a$hold)) "none" else a$hold,
                 population = a$population,
                 type = a$type),
    joint_prob = do.call(joint_prob, c(list(fit$internal), a)),
    joint_pe = do.call(joint_pe, c(list(fit$internal), a)))
}

# Mean (or derivative in eta) of a latent-normal outcome with index eta and
# total latent scale s (random effect included): E[y], P(y = 1), category
# probabilities, Tobit E[y] or P(y > 0).
.cfcop_cmean <- function(mg, eta, s, kap = NULL, what = "mean", deriv = FALSE) {
  z <- eta / s
  switch(mg,
    gaussian = if (deriv) rep(1, length(eta)) else eta,
    probit = if (deriv) stats::dnorm(z) / s else stats::pnorm(z),
    oprobit = {
      kk <- c(-Inf, kap, Inf)
      J <- length(kk) - 1L
      vapply(seq_len(J), function(j) {
        a <- (kk[j + 1L] - eta) / s
        b <- (kk[j] - eta) / s
        if (deriv) -(stats::dnorm(a) - stats::dnorm(b)) / s else stats::pnorm(a) - stats::pnorm(b)
      }, numeric(length(eta)))
    },
    tobit = if (what == "pos") {
      if (deriv) stats::dnorm(z) / s else stats::pnorm(z)
    } else {
      if (deriv) stats::pnorm(z) else eta * stats::pnorm(z) + s * stats::dnorm(z)
    })
}

# dependence() of a Model D fit: Model B's measures of the internal
# object, relabelled: the endogeneity links, the period copula given the
# control (tree 2) and the structural period copula (the vine's (A, B)
# margin: the structural estimands are Model B's at Model D's parameters);
# measures of the control's own (fixed) parameters are dropped.
# The outcome-scale covariance decomposition of Model B is
# not computed for Model D (covariance = FALSE).
# Intervals: those of Model B's
# dependence() on the internal object: transformed for tau, tail dependence
# and rho_eps of each endogeneity link, for tau and tail dependence of the
# period copula given the control (one copula parameter each; that
# conditional copula has no rho_eps row), for sd_b and for
# re_corr of two outcomes (tanh of the one free correlation parameter of the
# internal object, the pair (A, B)); delta method for the
# structural period copula (the vine's (A, B) margin moves with three
# parameters and is not monotone in one) and for rho_eps, rho_W, rho_A and
# their ratio of the pair of outcomes. (Not monotone in the parameter of an
# endogeneity link in general; it is monotone in the parameter of the period
# copula given the control alone, and keeps the delta method also when both
# links are fixed by the user: the known exception stated in dependence(),
# R/mcop_estimands.R. A second configuration of that exception: when the
# period copula given the control is the independence copula, the default
# of panel_cfcop(), the margin is monotone in the parameter of each link,
# and it keeps the delta method also when one link is fixed by the user and
# the other is estimated; this is a documented exception.)
# One-sided rule (the default, `interval = "onesided"`): the transformed rows
# of a Clayton or Gumbel endogeneity link
# or period copula given the control, and sd_b, are extended towards
# independence (for a link: exogeneity), respectively 0, by the delta end
# point on that side only; those of a Gaussian or Frank copula (Model D has
# no t link) and re_corr stay transformed. The rule is that of Model B
# (.mcop_ci_onesided()).
.cfcop_dependence <- function(fit, se = TRUE, level = 0.95, interval = "onesided") {
  ib <- fit$internal
  ctrl <- .cfcop_ctrl
  dep <- dependence(ib, se = se, covariance = FALSE, level = level, interval = interval)
  if (fit$estimator == "E2") return(dep)
  lab <- dep$pair
  isc <- grepl(ctrl, lab, fixed = TRUE)
  keep <- !isc | dep$measure %in% c("tau", "lambda_L", "lambda_U", "rho_eps")
  keep <- keep & !(dep$measure == "sd_b" & lab == ctrl)
  keep <- keep & !(dep$measure == "re_corr" & isc)
  dep <- dep[keep, , drop = FALSE]
  yn <- fit$ynames
  rel <- function(p) {
    if (p == paste0(yn[1L], "-", ctrl)) return(paste0("endogeneity link (", yn[1L], ")"))
    # Model B labels some measures of the second link
    # "<y2>-.nu" (formula order), others ".nu-<y2>"
    if (fit$K == 2L && p %in% c(paste0(ctrl, "-", yn[2L]), paste0(yn[2L], "-", ctrl)))
      return(paste0("endogeneity link (", yn[2L], ")"))
    if (fit$K == 2L && p == paste0(yn[1L], "-", yn[2L], " | ", ctrl))
      return(paste0("period copula given the control (", yn[1L], "-", yn[2L], ")"))
    p
  }
  dep$pair <- vapply(dep$pair, rel, "")
  st <- dep$measure == "tau_unconditional"
  dep$pair[st] <- paste0("structural period copula (", dep$pair[st], ")")
  dep$measure[st] <- "tau"
  rownames(dep) <- NULL
  attr(dep, "level") <- level
  attr(dep, "ci_note") <- .mcop_ci_note_of(interval)
  attr(dep, "note") <- paste0("tau and tail dependence describe latent copulas; the structural ",
                              "period copula is the vine's margin with the control integrated ",
                              "out")
  dep
}
