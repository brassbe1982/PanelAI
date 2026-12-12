# ---------------------------------------------------------------------------
# Hausman test and Pesaran CD test.
# ---------------------------------------------------------------------------

#' Hausman test: contrast and regression (Mundlak) forms
#'
#' The contrast form compares a within fit and a random effects fit,
#' `H = |d' (V_W - V_RE)^-1 d|` with `d` the difference of the coefficients
#' on the time-varying regressors and the conventional variances of both fits
#' (as `plm::phtest()`). The regression form is the Wald statistic for
#' `xi = 0` in the Mundlak regression, `H_M = xi' V(xi)^-1 xi`, with the
#' conventional or a cluster-robust variance; with `vcov = "cluster"` it is
#' valid under heteroskedasticity and serial correlation.
#'
#' In unbalanced panels `plm::phtest(method = "aux")` replaces the
#' quasi-demeaned intercept `1 - theta_i` by an ordinary constant. That
#' auxiliary regression is available with `aux_intercept = "constant"`; the
#' default `"quasi"` is the Mundlak regression itself. Both give the same
#' statistic in balanced panels.
#'
#' @param x Either a within fit from [panel_fe()] (then `y` is the random
#'   effects fit from [panel_re()]), or a formula.
#' @param y A `panelai_fit` of the random effects model.
#' @param data,id,time Data and panel identifiers, as in [panel_lm()].
#' @param method `"contrast"` (classical) or `"regression"` (Mundlak form).
#' @param vcov Variance type for the regression form: `"conventional"`,
#'   `"cluster"` or `"cluster_ss"`. The contrast form always uses the
#'   conventional variances.
#' @param aux_intercept `"quasi"` (default; the Mundlak regression) or
#'   `"constant"` (the auxiliary regression of `plm`).
#' @param ... Not used.
#' @return An object of class `htest` with `statistic` (chi-square),
#'   `parameter` (degrees of freedom, the number of time-varying regressors),
#'   `p.value`, `method`, `data.name` and `alternative`. The contrast form
#'   also returns `pd`, a logical saying whether `V_W - V_RE` is positive
#'   definite (a warning is given if not); the regression form returns
#'   `estimate` (the tested coefficients) and `vcov_type`.
#' @references Hausman, J. A. (1978). Specification tests in econometrics.
#'   Econometrica, 46, 1251-1271. \doi{10.2307/1913827}
#' @examples
#' set.seed(2)
#' d <- expand.grid(t = 1:5, id = 1:30)
#' a <- rnorm(30)[d$id]
#' d$x <- 0.7 * a + rnorm(nrow(d))
#' d$y <- 1 + d$x + a + rnorm(nrow(d))
#' fe <- panel_fe(y ~ x, d, id = "id", time = "t")
#' re <- panel_re(y ~ x, d, id = "id", time = "t")
#' panel_hausman(fe, re)
#' panel_hausman(y ~ x, d, id = "id", time = "t", method = "regression",
#'               vcov = "cluster")
#' @export
panel_hausman <- function(x, ...) UseMethod("panel_hausman")

#' @rdname panel_hausman
#' @export
panel_hausman.panelai_fit <- function(x, y, ...) {
  if (!inherits(y, "panelai_fit"))
    stop("`y` must be a panelai_fit (the random effects model).", call. = FALSE)
  if (identical(x$model, "random") && identical(y$model, "within")) {
    message("Arguments swapped: `x` is taken as the within fit and `y` as the ",
            "random effects fit.")
    tmp <- x
    x <- y
    y <- tmp
  }
  if (!identical(x$model, "within") || !identical(x$effect, "individual") ||
      !identical(y$model, "random"))
    stop("The contrast form compares a one-way within fit (panel_fe) with a ",
         "random effects fit (panel_re).", call. = FALSE)
  # Common coefficients = the time-varying regressors of the within fit.
  nm <- names(x$coefficients)
  if (!all(nm %in% names(y$coefficients)))
    stop("The within and random effects fits do not have the same time-varying ",
         "regressors.", call. = FALSE)
  if (!length(nm)) stop("The two fits have no common slope coefficients.",
                        call. = FALSE)
  d <- x$coefficients[nm] - y$coefficients[nm]
  V <- stats::vcov(x, type = "conventional")[nm, nm, drop = FALSE] -
    stats::vcov(y, type = "conventional")[nm, nm, drop = FALSE]
  sv <- sqrt(abs(diag(V)))
  sv[sv == 0] <- 1
  ev <- eigen(V / tcrossprod(sv), symmetric = TRUE, only.values = TRUE)$values
  pd <- all(ev > 0)
  if (!pd)
    warning("V_W - V_RE is not positive definite; the statistic is |H|.",
            call. = FALSE)
  stat <- abs(wald_form(d, V))
  structure(list(
    statistic = c(chisq = stat), parameter = c(df = length(nm)),
    p.value = stats::pchisq(stat, length(nm), lower.tail = FALSE),
    method = "Hausman test (contrast form)",
    data.name = paste(deparse(x$formula), collapse = " "),
    alternative = "one model is inconsistent", pd = pd, estimate = d),
    class = "htest")
}

#' @rdname panel_hausman
#' @export
panel_hausman.formula <- function(x, data, id = NULL, time = NULL,
                                  method = c("contrast", "regression"),
                                  vcov = "conventional",
                                  aux_intercept = c("quasi", "constant"), ...) {
  # The default `method` of the formula interface is "contrast", as in
  # plm::phtest().
  method <- match.arg(method)
  aux_intercept <- match.arg(aux_intercept)
  vcov <- check_vcov_type(vcov)
  if (method == "contrast") {
    if (vcov != "conventional")
      stop("The contrast form uses conventional variances; for a robust test use ",
           "method = \"regression\".", call. = FALSE)
    fe <- suppressMessages(panel_fe(x, data, id, time))
    re <- panel_re(x, data, id, time)
    return(panel_hausman.panelai_fit(fe, re))
  }
  fs <- panel_frame(x, data, id, time)
  need_intercept(fs, "regression-based Hausman")
  comp <- swar_components(fs, fs$Z)
  if (aux_intercept == "quasi") {
    m <- fit_mundlak_theta(fs, comp$theta_i, vcov)
    est <- m$coefficients[m$xi_names]
    V <- m$vcov[m$xi_names, m$xi_names, drop = FALSE]
    stat <- wald_form(est, V)
    lab <- "Regression-based Hausman test (Mundlak form)"
  } else {
    a <- hausman_aux(fs, comp$theta_i, "constant", vcov)
    est <- a$gamma
    stat <- a$statistic
    lab <- "Regression-based Hausman test (auxiliary regression with constant)"
  }
  structure(list(
    statistic = c(chisq = stat), parameter = c(df = length(est)),
    p.value = stats::pchisq(stat, length(est), lower.tail = FALSE),
    method = paste0(lab, ", vcov = ", vcov),
    data.name = paste(deparse(x), collapse = " "),
    alternative = "one model is inconsistent", estimate = est,
    vcov_type = vcov, aux_intercept = aux_intercept),
    class = "htest")
}

# Quadratic form b' V^-1 b, computed after scaling by sqrt|diag(V)| so that
# it does not depend on the units of the regressors.
wald_form <- function(b, V) {
  s <- sqrt(abs(diag(V)))
  s[s == 0] <- 1
  bs <- b / s
  drop(crossprod(bs, solve(V / tcrossprod(s), bs)))
}

# Auxiliary regression of y - theta_i ybar_i on (c_i, X - theta_i Xbar,
# X0 - theta_i X0, QX); c_i = 1 - theta_i ("quasi") or 1 ("constant").
# Wald test on the QX block (plm's phtest "aux").
hausman_aux <- function(fs, theta_i, intercept = c("quasi", "constant"),
                        vcov = "conventional") {
  intercept <- match.arg(intercept)
  th <- theta_i[fs$g]
  X <- fs$Z[, fs$tv_cols, drop = FALSE]
  QX <- within_tf(X, fs$g, fs$Ti)
  colnames(QX) <- paste0(colnames(X), ".within")
  Zt <- fs$Z - th * gmean(fs$Z, fs$g, fs$Ti)
  if (intercept == "constant") Zt[, fs$int_col] <- 1
  ys <- fs$y - th * gmean(fs$y, fs$g, fs$Ti)[, 1L]
  f <- ls_fit(ys, cbind(Zt, QX), fs$g)
  V <- ls_vcov(f, vcov, fs$n - length(f$coef))
  gn <- intersect(colnames(QX), names(f$coef))
  gam <- f$coef[gn]
  list(coef = f$coef, gamma = gam, vcov = V,
       statistic = wald_form(gam, V[gn, gn, drop = FALSE]))
}

#' Pesaran CD test for cross-sectional dependence
#'
#' `CD = sum_pairs sqrt(T_ij) rho_ij / sqrt(P)`, where `rho_ij` is the
#' correlation of the residuals of entities `i` and `j` over their common
#' periods (each series centred over those periods), `T_ij` the number of
#' common periods and `P` the number of pairs used. Pairs with fewer than two
#' common periods, or with an undefined correlation, are omitted with a
#' warning. The statistic is compared with the standard normal, two-sided.
#'
#' @param x A `panelai_fit` (its residuals are used; for first differences the
#'   indices are those of the differenced rows; between fits are not
#'   allowed), or a formula. With a formula the residuals are those of the
#'   entity-by-entity least squares regressions, as in `plm::pcdtest()`; if
#'   some entity has `Ti < k + 1` (`k` coefficients) the within residuals are
#'   used instead, with a warning.
#' @param data,id,time Data and panel identifiers, as in [panel_lm()].
#' @param ... Not used.
#' @return An object of class `htest` with `statistic` (`z`), `p.value`,
#'   `method`, `data.name`, `alternative`, and `pairs` (number of pairs used)
#'   and `pairs_omitted`.
#' @references Pesaran, M. H. (2015). Testing weak cross-sectional dependence
#'   in large panels. Econometric Reviews, 34, 1089-1117.
#'   \doi{10.1080/07474938.2014.956623}
#' @examples
#' set.seed(3)
#' d <- expand.grid(t = 1:15, id = 1:10)
#' f <- rnorm(15)[d$t]
#' d$x <- rnorm(nrow(d))
#' d$y <- 1 + d$x + f + rnorm(nrow(d))
#' panel_cd(y ~ x, d, id = "id", time = "t")
#' panel_cd(panel_fe(y ~ x, d, id = "id", time = "t"))
#' @export
panel_cd <- function(x, ...) UseMethod("panel_cd")

#' @rdname panel_cd
#' @export
panel_cd.panelai_fit <- function(x, ...) {
  if (is.matrix(x$residuals))
    stop("panel_cd() needs a single residual vector; for a multivariate fit apply ",
         "it to one outcome's residuals.", call. = FALSE)
  if (is.null(x$resid_index))
    stop("The residuals of this model have no period index (between model).",
         call. = FALSE)
  cd_stat(x$residuals, x$resid_index[[1L]], x$resid_index[[2L]],
          paste(deparse(x$formula), collapse = " "))
}

#' @rdname panel_cd
#' @export
panel_cd.formula <- function(x, data, id = NULL, time = NULL, ...) {
  fs <- panel_frame(x, data, id, time)
  k <- ncol(fs$Z)
  # The formula default is the entity OLS
  # residuals; when some Ti < k + 1 those have no residual degree of freedom,
  # and plm::pcdtest() then falls back to within residuals with a warning.
  # PanelAI does the same.
  if (min(fs$Ti) < k + 1L) {
    warning("Some entities have Ti < k + 1 = ", k + 1L,
            ": using within residuals.", call. = FALSE)
    e <- suppressMessages(fit_within(fs))$residuals
  } else {
    e <- numeric(fs$n)
    for (r in split(seq_len(fs$n), fs$g))
      e[r] <- qr.resid(qr(fs$Z[r, , drop = FALSE]), fs$y[r])
  }
  cd_stat(e, fs$ids, fs$times, paste(deparse(x), collapse = " "))
}

cd_stat <- function(e, ids, times, dname) {
  ent <- unique(ids)
  gi <- match(ids, ent)
  tl <- sort(unique(times))
  ti <- match(times, tl)
  N <- length(ent)
  if (N < 2L) stop("The CD test needs at least two entities.", call. = FALSE)
  wide <- matrix(NA_real_, length(tl), N)
  wide[cbind(ti, gi)] <- e
  Tij <- crossprod(!is.na(wide))
  rho <- suppressWarnings(stats::cor(wide, use = "pairwise.complete.obs"))
  low <- lower.tri(Tij)
  short <- low & Tij < 2
  undef <- low & Tij >= 2 & is.na(rho)
  npairs <- N * (N - 1) / 2
  if (any(short))
    warning(sum(short), " pairs of entities (", signif(100 * sum(short) / npairs, 2),
            " percent) have fewer than 2 common periods and are omitted.",
            call. = FALSE)
  if (any(undef))
    warning(sum(undef), " pairs have an undefined correlation (zero variance ",
            "over the common periods) and are omitted.", call. = FALSE)
  use <- low & !short & !undef
  P <- sum(use)
  if (!P) stop("No pair of entities can be used.", call. = FALSE)
  CD <- sum(sqrt(Tij[use]) * rho[use]) / sqrt(P)
  structure(list(
    statistic = c(z = CD), p.value = 2 * stats::pnorm(-abs(CD)),
    method = "Pesaran CD test for cross-sectional dependence",
    data.name = dname, alternative = "cross-sectional dependence",
    pairs = P, pairs_omitted = npairs - P),
    class = "htest")
}
