# ---------------------------------------------------------------------------
# Model B estimands:
# average partial effects, joint probabilities and joint partial effects,
# dependence measures, with delta-method standard errors; quad_check() and
# profile_nu().
# ---------------------------------------------------------------------------

# ---- rows and fixed parts ------------------------------------------------------

# Designs (internal scale) of the rows of the estimation sample or of newdata.
# `data` holds the regressor variables of the rows (fit$frame for the
# estimation sample), used by ape() and joint_pe() to rebuild design columns.
# With newdata, the Mundlak means and Ti are computed from the rows that the
# listwise rule of the fit would keep: rows with every regressor
# observed and every outcome that newdata contains observed; predictions are
# returned for all rows (NA where a regressor is missing). `complete = TRUE`
# (estimands) keeps only the rows whose regressors are all observed.
.mcop_rows <- function(fit, newdata = NULL, complete = FALSE) {
  jm <- fit$mcop
  K <- fit$K
  if (is.null(newdata)) {
    return(list(W = jm$W, g = jm$g, Ti = jm$Ti, n = jm$n, N = jm$N, sample = TRUE,
                data = fit$frame))
  }
  newdata <- as.data.frame(newdata)
  need_id <- any(vapply(fit$design, function(r) length(setdiff(r$columns, r$base)) > 0L, NA))
  if (need_id) {
    if (!fit$id %in% names(newdata))
      stop("`newdata` needs the entity column `", fit$id, "` (Mundlak means are ",
           "computed within newdata).", call. = FALSE)
    ids <- newdata[[fit$id]]
    g <- match(ids, unique(ids))
  } else g <- seq_len(nrow(newdata))
  xv <- unique(unlist(lapply(fit$design, function(r) all.vars(r$rhs))))
  xv <- intersect(xv, names(newdata))
  yv <- intersect(fit$ynames, names(newdata))
  okx <- if (length(xv)) stats::complete.cases(newdata[, xv, drop = FALSE]) else
    rep(TRUE, nrow(newdata))
  use <- okx & (if (length(yv)) stats::complete.cases(newdata[, yv, drop = FALSE]) else TRUE)
  G <- max(g)
  Ti <- tabulate(g[use], G)
  W <- lapply(seq_len(K), function(k) {
    Wk <- .mcop_design_new(fit$design[[k]], newdata, g, Ti, use = use)
    sweep(Wk, 2L, fit$design[[k]]$scale, "/")
  })
  rows <- list(W = W, g = g, Ti = Ti, n = nrow(newdata), N = G, sample = FALSE,
               data = newdata)
  if (complete) {
    keep <- Reduce(`&`, lapply(W, function(Wk) apply(is.finite(Wk), 1L, all)))
    if (!any(keep)) stop("`newdata` has no row with all regressors observed.", call. = FALSE)
    rows$W <- lapply(W, function(Wk) Wk[keep, , drop = FALSE])
    rows$data <- newdata[keep, , drop = FALSE]
    rows$g <- g[keep]
    rows$n <- sum(keep)
  }
  rows
}

# n x K matrix of the fixed parts w'gamma at the reported link-scale `par`.
.mcop_xb_rows <- function(par, fit, rows) {
  lay <- fit$layout
  pint <- par * fit$scale
  xb <- matrix(0, rows$n, fit$K, dimnames = list(NULL, fit$ynames))
  for (k in seq_len(fit$K)) {
    gk <- unname(pint[lay$k %in% k & lay$type == "coef"])
    xb[, k] <- drop(rows$W[[k]] %*% gk)
  }
  xb
}

.mcop_parts <- function(par, fit) .mcop_unpack(par * fit$scale, fit$mcop)

.mcop_outcome_index <- function(fit, outcome) {
  if (is.character(outcome)) {
    k <- match(outcome, fit$ynames)
    if (is.na(k)) stop("Unknown outcome `", outcome, "`.", call. = FALSE)
  } else {
    k <- as.integer(outcome)
    if (length(k) != 1L || is.na(k) || k < 1L || k > fit$K)
      stop("`outcome` must be an outcome name or position.", call. = FALSE)
  }
  k
}

# ---- marginal means --------------------------------------------------------------

.mcop_s <- function(margin, pp, k) {
  sig <- if (margin %in% c("gaussian", "tobit")) pp$sigma[k] else 1
  sqrt(sig^2 + pp$sd_b[k]^2)
}

# mbar_k(eta): vector, or n x J matrix of category probabilities (oprobit).
.mcop_mbar <- function(margin, eta, pp, k, what = "mean") {
  s <- .mcop_s(margin, pp, k)
  switch(margin,
    gaussian = eta,
    probit = stats::pnorm(eta / s),
    oprobit = {
      kap <- c(-Inf, pp$kappa[[k]], Inf)
      J <- length(kap) - 1L
      vapply(seq_len(J), function(j) stats::pnorm((kap[j + 1L] - eta) / s) -
               stats::pnorm((kap[j] - eta) / s), numeric(length(eta)))
    },
    poisson = , negbin = exp(eta + pp$sd_b[k]^2 / 2),
    tobit = if (what == "pos") stats::pnorm(eta / s) else
      eta * stats::pnorm(eta / s) + s * stats::dnorm(eta / s))
}

# mbar_k'(eta), same shapes.
.mcop_mbar_d <- function(margin, eta, pp, k, what = "mean") {
  s <- .mcop_s(margin, pp, k)
  switch(margin,
    gaussian = rep(1, length(eta)),
    probit = stats::dnorm(eta / s) / s,
    oprobit = {
      kap <- c(-Inf, pp$kappa[[k]], Inf)
      J <- length(kap) - 1L
      vapply(seq_len(J), function(j) -(stats::dnorm((kap[j + 1L] - eta) / s) -
                                         stats::dnorm((kap[j] - eta) / s)) / s,
             numeric(length(eta)))
    },
    poisson = , negbin = exp(eta + pp$sd_b[k]^2 / 2),
    tobit = if (what == "pos") stats::dnorm(eta / s) / s else stats::pnorm(eta / s))
}

# Delta-method variance of ghat (fixed regressors), and with population =
# TRUE the influence-function variance (population estimand). gfun(par) returns the
# per-row values (n-vector or n x m matrix) on `rows`.
# The gradient G is taken with steps on the internal scaled parameters
# (.mcop_numjac(scale = fit$scale)), so that the
# standard errors do not depend on the units of the regressors.
# population = TRUE uses .mcop_pop_var(); when the variance of
# the fit is NA (irregular fit without control$force_vcov) the influence
# function is NA too and so is the standard error.
.mcop_estimand_var <- function(fit, gfun, rows, idx, population = FALSE, V = NULL) {
  par <- fit$par
  gm <- function(p) colMeans(as.matrix(gfun(p)))
  g0 <- as.matrix(gfun(par))
  est <- colMeans(g0)
  G <- .mcop_numjac(gm, par, idx = idx, scale = fit$scale)
  if (is.null(V)) V <- fit$vcov
  if (!population) {
    Vg <- G %*% V %*% t(G)
  } else {
    if (!isTRUE(rows$sample))
      stop("`population = TRUE` is available for the estimation sample only.", call. = FALSE)
    infl <- fit$influence
    if (anyNA(V)) infl <- infl * NA
    gs <- rowsum(g0, rows$g, reorder = TRUE)
    Vg <- .mcop_pop_var(gs, rows$Ti, est, infl %*% t(G))
  }
  se <- sqrt(pmax(diag(as.matrix(Vg)), 0))
  se[is.na(diag(as.matrix(Vg)))] <- NA_real_
  list(est = est, se = se, V = Vg, G = G)
}

# Variance of a population-ratio estimand from per-entity sums:
# gsum (N x m), Ti, ghat (m), Giota (N x m, the parameter term G iota_i).
.mcop_pop_var <- function(gsum, Ti, ghat, Giota = 0) {
  gsum <- as.matrix(gsum)
  N <- nrow(gsum)
  Tbar <- sum(Ti) / N
  E <- (gsum - outer(Ti, ghat)) / Tbar + Giota
  crossprod(E) / N^2
}

# ---- design columns of a regressor ---------------------------------------------

# Rebuild the base columns of equation k on `data` (the rows of `rows`, with a
# counterfactual value of some variable) and return the full internal-scale
# design: the Mundlak means and Ti terms keep their values in `rows` (other
# columns, including the Mundlak means, at their observed values).
.mcop_rebuild_W <- function(fit, k, rows, data) {
  rk <- fit$design[[k]]
  bm <- .mcop_base_matrix(rk$rhs, data, xlev = rk$xlevels, contrasts = rk$contrasts)
  miss <- setdiff(rk$base, colnames(bm$Z))
  if (length(miss)) stop("Cannot rebuild the columns ", paste(miss, collapse = ", "), ".",
                         call. = FALSE)
  W <- rows$W[[k]]
  W[, rk$base] <- sweep(bm$Z[, rk$base, drop = FALSE], 2L, rk$scale[rk$base], "/")
  W
}

# Can the base columns of equation k be recomputed from the data, row by row?
# The rebuild must reproduce the design on all rows and on subsets of rows (a
# data-dependent transformation without stored parameters, e.g. poly() or
# scale() in a per-equation formula, fails the subset check).
.mcop_rebuild_ok <- function(fit, k, rows) {
  rk <- fit$design[[k]]
  if (is.null(rows$data)) return(FALSE)
  W0 <- sweep(rows$W[[k]][, rk$base, drop = FALSE], 2L, rk$scale[rk$base], "*")
  n <- nrow(rows$W[[k]])
  bm_ok <- function(sub) {
    bm <- tryCatch(.mcop_base_matrix(rk$rhs, rows$data[sub, , drop = FALSE],
                                     xlev = rk$xlevels, contrasts = rk$contrasts),
                   error = function(e) NULL)
    if (is.null(bm) || !all(rk$base %in% colnames(bm$Z))) return(FALSE)
    Z <- bm$Z[, rk$base, drop = FALSE]
    ref <- W0[sub, , drop = FALSE]
    ok <- is.finite(ref)
    all(is.finite(Z) == ok) && all(abs(Z[ok] - ref[ok]) <= 1e-8 * pmax(1, abs(ref[ok])))
  }
  subs <- list(seq_len(n), 1L, seq(1L, n, by = 2L))
  all(vapply(subs, bm_ok, NA))
}

.mcop_rebuild_error <- function(fit, k, variable) {
  stop("The design columns of `", fit$ynames[k], "` that depend on `", variable,
       "` cannot be recomputed from the data (a data-dependent transformation such as ",
       "poly() or scale() without stored parameters, or the data are not stored in the ",
       "fit). Add the transformed variable to the data as a column and refit.",
       call. = FALSE)
}

# Data values of a regressor variable on the rows (NULL if not available).
.mcop_var_values <- function(rows, v) {
  if (is.null(rows$data) || !v %in% names(rows$data)) return(NULL)
  rows$data[[v]]
}

.mcop_is_binary <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  length(x) > 0L && all(abs(x - round(x)) <= 1e-8) && all(round(x) %in% c(0, 1))
}

# How a regressor enters the index of equation k.
# Returns NULL if `variable` does not enter equation k, otherwise a list with
#   kind "simple": a numeric variable that enters only its own column, linearly
#                  (col = column name, x = its values on the rows, binary);
#   kind "factor": the level column `variable` of the main effect of the
#                  factor (or character, logical) variable `var`: the
#                  counterfactual designs W1 (var at the level of the column)
#                  and W0 (var at the base level), every column of the
#                  variable rebuilt;
#   kind "rebuild": a numeric variable `var` that enters other columns too
#                  (interactions, I(), log(), ...), or is not a column itself:
#                  binary, and the designs are rebuilt on demand.
# Columns that are interactions or transformations, Mundlak means and Ti terms
# are refused.
.mcop_regressor <- function(fit, k, variable, rows) {
  rk <- fit$design[[k]]
  y <- fit$ynames[k]
  notreg <- function()
    stop("`", variable, "` is not a regressor of the equation of `", y, "`.", call. = FALSE)
  if (startsWith(variable, "mean.") || variable == "(Intercept)" ||
      grepl("^Ti\\.", variable) || grepl(":Ti\\.", variable)) notreg()
  is_col <- variable %in% rk$base
  info <- rk$colinfo
  if (is.null(info)) {
    # fit without column information: the column alone
    if (!is_col) return(NULL)
    x <- rows$W[[k]][, variable] * rk$scale[[variable]]
    return(list(kind = "simple", col = variable, x = x, binary = .mcop_is_binary(x)))
  }
  base_cols <- setdiff(rk$base, "(Intercept)")
  uses <- function(v) base_cols[vapply(base_cols, function(cn) v %in% info[[cn]]$data, NA)]
  if (is_col) {
    ci <- info[[variable]]
    single <- length(ci$mf) == 1L && identical(ci$term, ci$mf)
    v <- if (single) ci$mf else NA_character_
    vals <- if (single) .mcop_var_values(rows, v) else NULL
    is_fac <- single && (v %in% names(rk$xlevels) || is.logical(vals) || is.factor(vals) ||
                           is.character(vals))
    if (is_fac) {
      src <- .mcop_factor_source(v, rows$data)
      if (is.null(src))
        stop("`", variable, "` is a level column of the factor term `", v, "`, which is ",
             "computed in the formula", if (length(ci$data))
               paste0(" from ", paste0("`", ci$data, "`", collapse = ", ")),
             "; ape() can set a factor, character or logical variable of the data, or x ",
             "in factor(x) or as.factor(x), but not this term. Add the factor to the data ",
             "as a column and refit.", call. = FALSE)
      if (!.mcop_rebuild_ok(fit, k, rows)) .mcop_rebuild_error(fit, k, src)
      return(c(list(kind = "factor", var = v, col = variable),
               .mcop_factor_designs(fit, k, rows, v, variable, src)))
    }
    if (single && identical(ci$data, v) && is.numeric(vals %||% 0)) {
      dep <- setdiff(uses(v), variable)
      x <- if (!is.null(vals)) as.numeric(vals) else
        rows$W[[k]][, variable] * rk$scale[[variable]]
      if (!length(dep))
        return(list(kind = "simple", col = variable, x = x, binary = .mcop_is_binary(x)))
      if (!.mcop_rebuild_ok(fit, k, rows)) .mcop_rebuild_error(fit, k, v)
      return(list(kind = "rebuild", var = v, col = variable, x = x,
                  binary = .mcop_is_binary(x)))
    }
    stop("`", variable, "` is a column built from ", paste0("`", ci$data, "`", collapse = ", "),
         " (an interaction or a transformation), not a variable. Give the variable: its ",
         "effect includes every column it enters.", call. = FALSE)
  }
  dep <- uses(variable)
  if (!length(dep)) return(NULL)
  vals <- .mcop_var_values(rows, variable)
  if (is.null(vals)) .mcop_rebuild_error(fit, k, variable)
  # a numeric variable inside a factor term, e.g. factor(x3)
  in_fac <- vapply(dep, function(cn) any(info[[cn]]$mf %in% names(rk$xlevels)), NA)
  if (!is.numeric(vals) || any(in_fac))
    stop("`", variable, "` is a factor", if (is.numeric(vals))
           paste0(" in the formula (term `", info[[dep[in_fac][1L]]]$term, "`)"),
         "; give one of its level columns (e.g. `", dep[if (any(in_fac)) which(in_fac)[1L] else 1L],
         "`) for the contrast of that level against the base level.", call. = FALSE)
  if (!.mcop_rebuild_ok(fit, k, rows)) .mcop_rebuild_error(fit, k, variable)
  list(kind = "rebuild", var = variable, col = NA_character_, x = as.numeric(vals),
       binary = .mcop_is_binary(vals))
}

# The data variable behind the model-frame variable `mf` of a factor term:
# `mf` itself when it is a column of the data, or the single
# variable x of factor(x), as.factor(x), ordered(x) or as.ordered(x) written in
# the formula (the model frame evaluates these from x, so the counterfactual
# must set x). NULL otherwise.
.mcop_factor_source <- function(mf, data) {
  if (!is.null(data) && mf %in% names(data)) return(mf)
  e <- tryCatch(str2lang(mf), error = function(e) NULL)
  if (is.call(e) && length(e) == 2L && is.name(e[[1L]]) && is.name(e[[2L]]) &&
      as.character(e[[1L]]) %in% c("factor", "as.factor", "ordered", "as.ordered")) {
    v <- as.character(e[[2L]])
    if (!is.null(data) && v %in% names(data)) return(v)
  }
  NULL
}

# Counterfactual designs of a level column of a factor: the
# level L whose column is 1 (other columns of the term 0) and the base level B
# (every column of the term 0), found from the contrasts on one row. `v` is
# the model-frame variable of the term (e.g. `f3` or `factor(x3)`) and `src`
# the data variable that is set (`f3`, or `x3` for factor(x3)).
.mcop_factor_designs <- function(fit, k, rows, v, col, src = v) {
  rk <- fit$design[[k]]
  vals <- rows$data[[src]]
  term <- rk$colinfo[[col]]$term
  sib <- names(rk$colinfo)[vapply(rk$colinfo, function(ci) identical(ci$term, term), NA)]
  lev <- if (!is.null(rk$xlevels[[v]])) rk$xlevels[[v]] else
    if (is.logical(vals)) c("FALSE", "TRUE") else levels(as.factor(vals))
  setv <- function(d, l) {
    d[[src]] <- if (is.logical(vals)) rep(as.logical(l), nrow(d)) else
      if (is.factor(vals)) factor(rep(l, nrow(d)), levels = levels(vals)) else
        if (is.numeric(vals)) rep(as.numeric(l), nrow(d)) else rep(l, nrow(d))
    d
  }
  one <- rows$data[1L, , drop = FALSE]
  M <- t(vapply(lev, function(l) {
    bm <- .mcop_base_matrix(rk$rhs, setv(one, l), xlev = rk$xlevels, contrasts = rk$contrasts)
    bm$Z[1L, sib]
  }, numeric(length(sib))))
  M <- matrix(M, length(lev), length(sib), dimnames = list(lev, sib))
  jc <- match(col, sib)
  isL <- apply(M, 1L, function(r) r[jc] == 1 && all(r[-jc] == 0))
  isB <- apply(M, 1L, function(r) all(r == 0))
  if (sum(isL) != 1L || sum(isB) != 1L)
    stop("The columns of `", v, "` are not treatment (dummy) contrasts; ape() needs a ",
         "level column against a base level.", call. = FALSE)
  L <- lev[isL]
  B <- lev[isB]
  list(level = L, base = B,
       W1 = .mcop_rebuild_W(fit, k, rows, setv(rows$data, L)),
       W0 = .mcop_rebuild_W(fit, k, rows, setv(rows$data, B)))
}

# Derivative of the design of equation k in a numeric variable (internal
# scale, n x p_k): differences of the rebuilt columns; columns that do not
# depend on the variable have exact zeros.
# The step is relative and per row,
#   h_i = min(eps * max(|x_i|, s), 1e-4 |x_i|)   (x_i != 0),
#   h_i = eps * s                                 (x_i == 0),
# with eps = 1e-5 and the typical scale s = 1e-3 sd(x) (1e-3 max(1, |x|)
# when sd(x) is 0 or not finite). For x_i != 0, h_i <= 1e-4 |x_i|, so x_i +- h_i
# keeps the sign of x_i and log(), sqrt() and 1/x of a positive variable stay
# in their domain, with a relative truncation error of order (h_i/x_i)^2 <=
# 1e-8 (the former absolute step 1e-4 sd(x) gave NaN for rows with x < h and
# errors of several percent for rows with x a few times h). The floor s keeps
# the rounding error small for transformations that are not scale-free (e.g.
# I(x + 100)) at small |x_i|. Rows where a central step still leaves the
# domain of a rebuilt column (a non-finite value at x + h or x - h while the
# column is finite at x, e.g. log(x - 1) near 1 or sqrt(x) at 0) have h_i
# divided by 10 until both sides are inside the domain (at most 15 times)
# and then by another 100, so that the step is well inside the domain;
# rows where one side stays outside (x at the boundary of the domain) take
# the one-sided difference on the other side.
.mcop_design_deriv <- function(fit, k, rows, v) {
  rk <- fit$design[[k]]
  x <- as.numeric(rows$data[[v]])
  n <- length(x)
  sdx <- if (n > 1L) stats::sd(x, na.rm = TRUE) else NA_real_
  s <- 1e-3 * (if (is.finite(sdx) && sdx > 0) sdx else max(1, abs(x), na.rm = TRUE))
  eps <- 1e-5
  ax <- abs(x)
  h <- ifelse(ax > 0, pmin(eps * pmax(ax, s), 1e-4 * ax), eps * s)
  h[!is.finite(h)] <- eps * s
  ci <- rk$colinfo
  W0 <- rows$W[[k]]
  dep <- vapply(colnames(W0), function(cn) !is.null(ci[[cn]]) && v %in% ci[[cn]]$data, NA)
  Wat <- function(xx) {
    d <- rows$data
    d[[v]] <- xx
    # a step outside the domain of a transformation gives NaN with a warning;
    # such rows are detected below and get a smaller or one-sided step
    suppressWarnings(.mcop_rebuild_W(fit, k, rows, d))
  }
  okrow <- function(W) apply(is.finite(W[, dep, drop = FALSE]), 1L, all)
  ok0 <- okrow(W0)
  Wp <- Wat(x + h)
  Wm <- Wat(x - h)
  okp <- okrow(Wp)
  okm <- okrow(Wm)
  bad <- ok0 & !(okp & okm)
  bad0 <- bad
  h0 <- h
  Wp0 <- Wp
  Wm0 <- Wm
  okp0 <- okp
  okm0 <- okm
  for (it in seq_len(15L)) {
    if (!any(bad)) break
    h[bad] <- h[bad] / 10
    Wp2 <- Wat(x + h)
    Wm2 <- Wat(x - h)
    Wp[bad, ] <- Wp2[bad, ]
    Wm[bad, ] <- Wm2[bad, ]
    okp[bad] <- okrow(Wp2)[bad]
    okm[bad] <- okrow(Wm2)[bad]
    bad <- ok0 & !(okp & okm)
  }
  # rows that reached the domain: a step 100 times inside it, so that the
  # central difference is accurate to about 1e-4 relative near the boundary
  fix <- bad0 & !bad
  if (any(fix)) {
    h[fix] <- h[fix] / 100
    Wp2 <- Wat(x + h)
    Wm2 <- Wat(x - h)
    Wp[fix, ] <- Wp2[fix, ]
    Wm[fix, ] <- Wm2[fix, ]
  }
  dW <- (Wp - Wm) / (2 * h)
  # rows at the boundary of a domain: one-sided difference on the side that
  # is inside it, with the first step that is valid there (the original step
  # if possible, which limits the rounding error)
  if (any(bad)) {
    fwd0 <- bad & okp0
    bwd0 <- bad & !okp0 & okm0
    fwd <- bad & !fwd0 & !bwd0 & okp
    bwd <- bad & !fwd0 & !bwd0 & !okp & okm
    if (any(fwd0)) dW[fwd0, ] <- (Wp0[fwd0, , drop = FALSE] - W0[fwd0, , drop = FALSE]) / h0[fwd0]
    if (any(bwd0)) dW[bwd0, ] <- (W0[bwd0, , drop = FALSE] - Wm0[bwd0, , drop = FALSE]) / h0[bwd0]
    if (any(fwd)) dW[fwd, ] <- (Wp[fwd, , drop = FALSE] - W0[fwd, , drop = FALSE]) / h[fwd]
    if (any(bwd)) dW[bwd, ] <- (W0[bwd, , drop = FALSE] - Wm[bwd, , drop = FALSE]) / h[bwd]
  }
  dW[, !dep] <- 0
  dW
}

# Fixed part w'gamma of equation k on an internal-scale design W.
.mcop_xb_W <- function(par, fit, k, W) {
  lay <- fit$layout
  gk <- unname((par * fit$scale)[lay$k %in% k & lay$type == "coef"])
  drop(W %*% gk)
}

#' Average partial effects (Model B)
#'
#' Average partial effect of a regressor on the marginal mean of one outcome
#' of a [panel_mcopula()] fit: the
#' sample average over rows of the derivative of `mbar(w'gamma)` in the
#' regressor, where `mbar` is the conditional mean integrated over the
#' random effect (closed forms: Gaussian `eta`; probit `pnorm(eta/s)`;
#' ordered probit category probabilities; counts `exp(eta + sd_b^2/2)`;
#' Tobit `E[y]` and `P(y > 0)`), with `s^2 = sigma^2 + sd_b^2`. For a
#' regressor that enters only its own column this is `beta * mbar'(eta)`;
#' for a regressor that also enters interactions or transformed columns
#' (`x1:x2`, `I(x1^2)`, `log(x1)`) every such column is differentiated
#' numerically, by central differences with a relative step for each row
#' (at most `1e-4 |x|`, so that `log()`, `sqrt()` and `1/x` of a positive
#' regressor stay in their domain; a one-sided difference where a central
#' one cannot). The derivative holds the Mundlak means fixed.
#'
#' Discrete effects: for a 0/1 regressor (`type = "auto"` detects the values
#' 0 and 1 in the data) the effect is the difference of `mbar` at the two
#' values; for a level column of a factor (e.g. `f3b`) it is the contrast of
#' that level against the base level, with every other level column of the
#' factor at 0 in both counterfactuals. In both cases every design column
#' that depends on the variable (interactions, transformations) is
#' recomputed from the counterfactual value, and the other columns,
#' including the Mundlak means, keep their observed values. A column that
#' is itself an interaction or a
#' transformation is not a variable and is refused; so are variables whose
#' columns cannot be recomputed from the data (e.g. `poly()` in a
#' per-equation formula).
#'
#' Identification status: the model value of an
#' average partial effect is a parametric estimate of a quantity that is
#' identified without the margin family, normality or the copula family,
#' under strict exogeneity and the restriction that the heterogeneity
#' depends on the regressors only through their entity means.
#'
#' Standard errors: delta method with the variance of the fit, regressors
#' fixed, with a numerical gradient whose steps are taken on the internal
#' scaled parameters (so the standard errors do not depend on the units of
#' the regressors); `population = TRUE` adds the sampling variation of the
#' regressors and of `Ti` through the influence function, for
#' the ratio estimand `E[sum_t g_it]/E[Ti]`. Standard errors are `NA` when
#' those of the fit are.
#'
#' @param fit A `panelai_mcopula` fit, or a Model C fit ([panel_dyncop()]), for
#'   which the call is `ape(fit, variable, population)`: the average partial
#'   effect over the modelled rows with the observed lag.
#' @param outcome Outcome name or position.
#' @param variable Name of a regressor of that outcome's equation: a column
#'   (as in `coef(fit)` without the outcome prefix; for a factor, a level
#'   column such as `f3b`) or a numeric variable that enters columns of the
#'   equation (e.g. `x1` when the formula has `log(x1)`).
#' @param population Logical; see Details.
#' @param newdata Optional data frame of rows to average over (must contain
#'   the entity column when the equation has Mundlak means); rows with a
#'   missing regressor are dropped.
#' @param type `"auto"` (difference for 0/1 regressors and factor levels,
#'   derivative otherwise), `"continuous"` or `"discrete"` (difference of
#'   the values 1 and 0). Model C fits refuse `newdata` and any `type` other
#'   than `"auto"`.
#' @param lag_value Model C only: the APE with the lagged outcome set to this
#'   value in every modelled row, instead of the observed lag.
#' @param hold Model D only: `"none"` (structural APE, default) or
#'   `"control"` (conditional on the control; see [cf_ape()]).
#' @return A data frame with columns `outcome`, `variable`, `quantity`,
#'   `estimate`, `std.error`, with attribute `type`.
#' @seealso [joint_prob()], [dependence()]
#' @examples
#' d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "probit"),
#'                        seed = 2)
#' fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
#'                      margins = c("gaussian", "probit"),
#'                      n_starts = c(margin = 1, dep = 1))
#' ape(fit, "y2", "x1")
#' ape(fit, "y2", "x2")
#' @export
ape <- function(fit, outcome, variable, population = FALSE, newdata = NULL,
                type = c("auto", "continuous", "discrete"), lag_value = NULL, hold = NULL) {
  if (inherits(fit, "panelai_dyncopula")) {  # Model C (R/dyncop_estimands.R)
    # newdata and type are not available for Model C
    if (!is.null(newdata))
      stop("ape() with `newdata` is not available for Model C (the lag and ",
           "initial-condition columns need the whole sequence of an entity).", call. = FALSE)
    if (!identical(type, c("auto", "continuous", "discrete")) && !identical(type, "auto"))
      stop("`type` is chosen from the regressor for Model C (binary: discrete); leave it ",
           "at \"auto\".", call. = FALSE)
    if (!is.null(hold)) stop("`hold` applies to Model D fits only.", call. = FALSE)
    return(.dyncop_ape(fit, if (missing(variable)) outcome else variable,
                       lag_value = lag_value, population = population))
  }
  type <- match.arg(type)
  if (!is.null(lag_value)) stop("`lag_value` applies to Model C fits only.", call. = FALSE)
  if (inherits(fit, "panelai_cfcopula")) return(.cfcop_dispatch(fit, "ape", newdata,
    outcome = outcome, variable = variable, population = population, type = type,
    hold = hold))
  if (!is.null(hold)) stop("`hold` applies to Model D fits only.", call. = FALSE)
  .mcop_check_fit(fit)
  k <- .mcop_outcome_index(fit, outcome)
  lay <- fit$layout
  y <- fit$ynames[k]
  rows <- .mcop_rows(fit, newdata, complete = TRUE)
  rg <- .mcop_regressor(fit, k, variable, rows)
  if (is.null(rg))
    stop("`", variable, "` is not a regressor of the equation of `", y, "`.", call. = FALSE)
  if (rg$kind == "factor") {
    if (type == "continuous")
      stop("`", variable, "` is a level of the factor `", rg$var, "`; its effect is the ",
           "discrete contrast against the base level `", rg$base, "`.", call. = FALSE)
    type <- "discrete"
  } else if (type == "auto") type <- if (rg$binary) "discrete" else "continuous"
  mg <- fit$margins[k]
  whats <- if (mg == "tobit") c("mean", "pos") else "mean"
  idx <- which(lay$k %in% k)
  # designs that do not depend on the parameters
  if (rg$kind == "rebuild") {
    if (type == "continuous") {
      dW <- .mcop_design_deriv(fit, k, rows, rg$var)
    } else {
      d1 <- rows$data
      d0 <- rows$data
      d1[[rg$var]] <- 1
      d0[[rg$var]] <- 0
      W1 <- .mcop_rebuild_W(fit, k, rows, d1)
      W0 <- .mcop_rebuild_W(fit, k, rows, d0)
    }
  } else if (rg$kind == "factor") {
    W1 <- rg$W1
    W0 <- rg$W0
  } else x01 <- rg$x   # the observed values (not round(x))
  out <- list()
  for (wh in whats) {
    gfun <- function(p) {
      pp <- .mcop_parts(p, fit)
      if (rg$kind == "simple") {
        eta <- .mcop_xb_rows(p, fit, rows)[, k]
        beta <- p[[paste0(y, ":", rg$col)]]
        if (type == "continuous") beta * .mcop_mbar_d(mg, eta, pp, k, wh) else
          .mcop_mbar(mg, eta + beta * (1 - x01), pp, k, wh) -
            .mcop_mbar(mg, eta - beta * x01, pp, k, wh)
      } else if (type == "continuous") {
        eta <- .mcop_xb_rows(p, fit, rows)[, k]
        .mcop_mbar_d(mg, eta, pp, k, wh) * .mcop_xb_W(p, fit, k, dW)
      } else {
        .mcop_mbar(mg, .mcop_xb_W(p, fit, k, W1), pp, k, wh) -
          .mcop_mbar(mg, .mcop_xb_W(p, fit, k, W0), pp, k, wh)
      }
    }
    r <- .mcop_estimand_var(fit, gfun, rows, idx, population)
    q <- switch(mg, gaussian = "E[y]", probit = "P(y = 1)",
                oprobit = paste0("P(y = ", fit$levels[[k]], ")"),
                poisson = , negbin = "E[y]",
                tobit = if (wh == "mean") "E[y]" else "P(y > 0)")
    out[[wh]] <- data.frame(outcome = y, variable = variable, quantity = q,
                            estimate = unname(r$est), std.error = unname(r$se),
                            stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  attr(res, "type") <- type
  if (rg$kind == "factor") attr(res, "contrast") <- c(level = rg$level, base = rg$base)
  res
}

.mcop_check_fit <- function(fit) {
  if (!inherits(fit, "panelai_mcopula"))
    stop("`fit` must be a Model B fit from panel_mcopula().", call. = FALSE)
  invisible(fit)
}

# ---- events ----------------------------------------------------------------------

#' Events for joint probabilities
#'
#' Constructors of the events of [joint_prob()] and [joint_pe()]: `ev_eq(v)`
#' (`y = v`, discrete outcomes and the censoring point 0 of a Tobit outcome),
#' `ev_le(c)` (`y <= c`), `ev_gt(c)` (`y > c`), `ev_between(lo, hi)`
#' (`lo < y <= hi`) and `ev_any()` (no restriction). Values of ordered
#' outcomes are given in their original coding.
#' @param v,c,lo,hi Numeric values.
#' @return An object of class `mcop_event`.
#' @examples
#' list(y1 = ev_eq(1), y2 = ev_gt(0))
#' @name mcop_events
NULL

.mcop_event <- function(type, a = NA_real_, b = NA_real_)
  structure(list(type = type, a = a, b = b), class = "mcop_event")

#' @rdname mcop_events
#' @export
ev_eq <- function(v) .mcop_event("eq", as.numeric(v))
#' @rdname mcop_events
#' @export
ev_le <- function(c) .mcop_event("le", NA_real_, as.numeric(c))
#' @rdname mcop_events
#' @export
ev_gt <- function(c) .mcop_event("gt", as.numeric(c), NA_real_)
#' @rdname mcop_events
#' @export
ev_between <- function(lo, hi) .mcop_event("between", as.numeric(lo), as.numeric(hi))
#' @rdname mcop_events
#' @export
ev_any <- function() .mcop_event("any")

#' @export
print.mcop_event <- function(x, ...) {
  cat(switch(x$type, eq = paste0("y = ", x$a), le = paste0("y <= ", x$b),
             gt = paste0("y > ", x$a), between = paste0(x$a, " < y <= ", x$b),
             any = "any y"), "\n")
  invisible(x)
}

# Upper limit F(c) as a two-tailed uniform (with normal score) for margin k
# at indices eta (b included); c a scalar (may be -Inf or Inf).
.mcop_cdf_ua <- function(fit, k, c, eta, pp) {
  n <- length(eta)
  mg <- fit$margins[k]
  zero <- function() .mcop_ua(rep(-Inf, n), rep(0, n), z = rep(-Inf, n), flag = rep(1L, n))
  one <- function() .mcop_ua(rep(0, n), rep(-Inf, n), z = rep(Inf, n), flag = rep(2L, n))
  fromz <- function(z) .mcop_ua(stats::pnorm(z, log.p = TRUE), stats::pnorm(-z, log.p = TRUE),
                                z = z)
  if (c == -Inf) return(zero())
  if (c == Inf) return(one())
  switch(mg,
    gaussian = fromz((c - eta) / pp$sigma[k]),
    tobit = if (c < 0) zero() else fromz((c - eta) / pp$sigma[k]),
    probit = if (c < 0) zero() else if (c >= 1) one() else fromz(-eta),
    oprobit = {
      lv <- fit$levels[[k]]
      j <- sum(lv <= c)
      if (j == 0L) zero() else if (j >= length(lv)) one() else
        fromz(pp$kappa[[k]][j] - eta)
    },
    poisson = , negbin = {
      if (c < 0) return(zero())
      q <- floor(c)
      mu <- exp(eta)
      f <- if (mg == "poisson") function(lw) stats::ppois(q, mu, lower.tail = lw, log.p = TRUE)
        else function(lw) stats::pnbinom(q, size = 1 / pp$alpha[k], mu = mu,
                                         lower.tail = lw, log.p = TRUE)
      a <- .mcop_ua(f(TRUE), f(FALSE))
      a$z <- .mcop_zs(a)
      a
    })
}

# Previous support point of a discrete margin (for F(v-)).
.mcop_prev_support <- function(fit, k, v) {
  mg <- fit$margins[k]
  if (mg == "oprobit") {
    lv <- fit$levels[[k]]
    if (!v %in% lv) stop("Value ", v, " is not a category of `", fit$ynames[k], "`.",
                         call. = FALSE)
    j <- match(v, lv)
    return(if (j == 1L) -Inf else lv[j - 1L])
  }
  if (mg %in% c("probit", "poisson", "negbin")) {
    if (v != round(v) || v < 0 || (mg == "probit" && v > 1))
      stop("Value ", v, " is not in the support of `", fit$ynames[k], "`.", call. = FALSE)
    return(v - 1)
  }
  if (mg == "tobit") {
    if (v != 0) stop("ev_eq() on a Tobit outcome is allowed only at the censoring point 0.",
                     call. = FALSE)
    return(-Inf)
  }
  stop("ev_eq() on the continuous outcome `", fit$ynames[k], "` has probability zero.",
       call. = FALSE)
}

# Margin object (all rows of discrete type) of event `ev` for outcome k.
.mcop_event_margin <- function(fit, k, ev, eta, pp) {
  lims <- switch(ev$type,
                 eq = c(.mcop_prev_support(fit, k, ev$a), ev$a),
                 le = c(-Inf, ev$b), gt = c(ev$a, Inf), between = c(ev$a, ev$b),
                 any = c(-Inf, Inf))
  lo <- .mcop_cdf_ua(fit, k, lims[1L], eta, pp)
  up <- .mcop_cdf_ua(fit, k, lims[2L], eta, pp)
  n <- length(eta)
  list(cont = rep(FALSE, n), lo = lo, up = up, logf = rep(NA_real_, n),
       logp = .mcop_logcell(lo, up), empty = lims[2L] <= lims[1L])
}

.mcop_events_norm <- function(fit, events) {
  if (!is.list(events) || inherits(events, "mcop_event"))
    stop("`events` must be a named list of events (ev_eq(), ev_le(), ...).", call. = FALSE)
  nm <- names(events)
  if (is.null(nm) || any(nm == ""))
    stop("`events` must be named by outcome.", call. = FALSE)
  k <- vapply(nm, function(x) .mcop_outcome_index(fit, if (grepl("^[0-9]+$", x)) as.integer(x) else x), 0L)
  ev <- rep(list(ev_any()), fit$K)
  for (j in seq_along(k)) {
    if (!inherits(events[[j]], "mcop_event")) stop("Invalid event for `", nm[j], "`.", call. = FALSE)
    ev[[k[j]]] <- events[[j]]
  }
  ev
}

# Per-row joint probabilities P(A | x) at `par` (reported link scale),
# integrated over the random effects by the non-adaptive product rule.
# K = 3 events that need the whole vine (restrictions on all three outcomes,
# or on the non-pivot pair) go through the compiled kernel (engine = "cpp",
# .mcop_logl3_values_cpp(), the code of the likelihood); engine = "R" keeps
# the reference R code (.mcop_logl3(), tests).
.mcop_jp_rows <- function(par, fit, ev, xb, nq, shift = NULL, engine = c("cpp", "R")) {
  engine <- match.arg(engine)
  pp <- .mcop_parts(par, fit)
  jm <- fit$mcop
  K <- fit$K
  n <- nrow(xb)
  if (!is.null(shift)) xb <- xb + shift
  act <- which(vapply(ev, function(e) e$type != "any", NA))
  if (!length(act)) return(rep(1, n))
  # reduction of K = 3 to a tree-1 pair or a single margin
  mode <- if (length(act) == 1L) "uni" else if (K == 2L) "pair" else {
    o <- jm$order
    if (length(act) == 2L && setequal(act, c(o[["A"]], o[["P"]]))) "pairAP"
    else if (length(act) == 2L && setequal(act, c(o[["P"]], o[["B"]]))) "pairPB"
    else "vine"
  }
  dims <- if (mode == "vine") seq_len(K) else act
  if (mode == "pairAP") dims <- c(jm$order[["A"]], jm$order[["P"]])
  if (mode == "pairPB") dims <- c(jm$order[["P"]], jm$order[["B"]])
  if (mode == "pair") dims <- c(1L, 2L)
  Sb <- pp$Sigma_b[dims, dims, drop = FALSE]
  d <- length(dims)
  gh <- .mcop_gauss_hermite(nq)
  # random effects with zero variance (at the boundary sd_b = 0) are
  # not integrated over
  pos <- which(diag(Sb) > 0)
  dq <- length(pos)
  if (!dq) {
    X <- matrix(0, 1L, 0L)
    lw <- 0
  } else {
    ix <- as.matrix(expand.grid(rep(list(seq_len(nq)), dq)))
    X <- matrix(gh$x[ix], ncol = dq)
    lw <- rowSums(matrix(log(gh$w[ix]), ncol = dq)) - (dq / 2) * log(pi)
    # product nodes whose weight is below 1e-14 are
    # dropped (their total weight is below 1e-12 for the default rules;
    # the integrand is a probability, so the error is below that).
    keep <- lw > log(1e-14)
    X <- X[keep, , drop = FALSE]
    lw <- lw[keep]
  }
  Sp <- Sb[pos, pos, drop = FALSE]
  L <- if (!dq) matrix(0, 0L, 0L) else tryCatch(t(chol(Sp)), error = function(e) {
    ee <- eigen(Sp, symmetric = TRUE)
    ee$vectors %*% diag(sqrt(pmax(ee$values, 0)), dq)
  })
  Q <- nrow(X)
  B <- matrix(0, Q, d)                          # Q x d, in the order of dims
  if (dq) B[, pos] <- sqrt(2) * X %*% t(L)
  threads <- if (mode == "vine" && engine == "cpp") .mcop_threads(fit$control$threads)
  P <- numeric(n)
  chunk <- max(1L, floor(2e5 / n))
  for (q0 in seq(1L, Q, by = chunk)) {
    qs <- q0:min(Q, q0 + chunk - 1L)
    rr <- rep(seq_len(n), length(qs))
    mlist <- vector("list", K)
    for (a in seq_along(dims)) {
      k <- dims[a]
      eta <- xb[rr, k] + rep(B[qs, a], each = n)
      mlist[[k]] <- .mcop_event_margin(fit, k, ev[[k]], eta, pp)
    }
    if (any(vapply(mlist[dims], function(m) isTRUE(m$empty), NA))) return(rep(0, n))
    ll <- switch(mode,
      uni = mlist[[dims]]$logp,
      pair = .mcop_jp_rect(pp$cop, mlist[[1L]], mlist[[2L]]),
      pairAP = .mcop_jp_rect(pp$vine$c12, mlist[[jm$order[["A"]]]], mlist[[jm$order[["P"]]]]),
      pairPB = .mcop_jp_rect(pp$vine$c23, mlist[[jm$order[["P"]]]], mlist[[jm$order[["B"]]]]),
      vine = if (engine == "cpp")
        .mcop_logl3_values_cpp(pp$vine, mlist[[jm$order[["A"]]]], mlist[[jm$order[["B"]]]],
                               mlist[[jm$order[["P"]]]], threads = threads)
      else .mcop_logl3(pp$vine, mlist[[jm$order[["A"]]]], mlist[[jm$order[["B"]]]],
                       mlist[[jm$order[["P"]]]]))
    ll <- as.vector(ll)
    ll[ll <= .mcop_floor] <- -Inf
    Pq <- matrix(exp(ll), n, length(qs))
    P <- P + drop(Pq %*% exp(lw[qs]))
  }
  P
}

# log rectangle probability of a pair copula with the compiled kernel
# (rule D panels, with the small-rectangle guard).
.mcop_jp_rect <- function(cop, m1, m2) {
  if (cop$family == "independence") return(m1$logp + m2$logp)
  .mcop_logrect_values_cpp(cop, m1$lo, m1$up, m2$lo, m2$up, "dense")
}

.mcop_nq_pred <- function(fit, nq) if (!is.null(nq)) as.integer(nq) else
  if (fit$K <= 2L) 31L else 15L

#' Joint probabilities and joint partial effects (Model B)
#'
#' `joint_prob()` returns the sample average over rows of the model-implied
#' probability of a joint event given the regressors, integrating the
#' random effects with a non-adaptive
#' Gauss-Hermite product rule (`nq` nodes per dimension; defaults 31 for two
#' outcomes and 15 for three). With `given`, the average of the conditional
#' probabilities `P(events, given) / P(given)` is returned. `joint_pe()`
#' returns the joint partial effect of a regressor: the average
#' over rows of `sum_k beta_k dP/d(w_k'gamma_k)`, with central differences
#' (step `1e-4`) in each fixed part; a regressor absent from equation `k`
#' has `beta_k = 0`.
#'
#' Identification status: a joint probability given
#' the regressors is a feature of the observable distribution; a joint
#' partial effect is identified under the conditions stated for [ape()].
#'
#' A regressor that also enters interaction or transformed columns has the
#' derivative of every such column in each index (as in [ape()]); a level
#' column of a factor is refused (compare `joint_prob()` at the two levels
#' with `newdata`). With `newdata`, rows with a missing regressor are
#' dropped.
#'
#' Standard errors are delta-method standard errors with a numerical
#' gradient (steps on the internal scaled parameters, so they do not depend
#' on the units of the regressors); to save time the gradient uses `nq_se`
#' nodes per dimension
#' (defaults: 15 for two outcomes and 7 for three in `joint_prob()`; 11 and
#' 5 in `joint_pe()`). Product nodes with weight below `1e-14` are dropped.
#' For three outcomes with restrictions on all three (or on the two
#' outcomes other than the pivot), every row needs a pivot integral at every
#' node; these are computed by the compiled kernel of the likelihood (with
#' the thread count of the fit, `control$threads`), but remain much slower
#' than events on one or two outcomes. Restrict the rows with `newdata` or
#' lower `nq` if needed.
#'
#' @param fit A `panelai_mcopula` fit.
#' @param events Named list of events ([ev_eq()], [ev_le()], [ev_gt()],
#'   [ev_between()], [ev_any()]); outcomes not named are unrestricted.
#' @param newdata Optional data frame of rows to average over.
#' @param given Optional named list of conditioning events on other
#'   outcomes.
#' @param nq,nq_se Quadrature nodes for the estimate and for the gradient.
#' @param se Logical: compute standard errors.
#' @param by_row Logical: also return the per-row probabilities.
#' @param variable Regressor name (`joint_pe()`).
#' @return A data frame with `estimate` and `std.error` (and attribute
#'   `rows` with per-row values if `by_row = TRUE`).
#' @seealso [ape()], [dependence()]
#' @examples
#' d <- panel_mcopula_sim(N = 60, T = 3, margins = c("probit", "probit"),
#'                        seed = 4)
#' fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
#'                      margins = c("probit", "probit"),
#'                      n_starts = c(margin = 1, dep = 1))
#' joint_prob(fit, list(y1 = ev_eq(1), y2 = ev_eq(1)), se = FALSE)
#' \donttest{
#' joint_prob(fit, list(y1 = ev_eq(1)), given = list(y2 = ev_eq(1)))
#' joint_pe(fit, list(y1 = ev_eq(1), y2 = ev_eq(1)), variable = "x1")
#' }
#' @export
joint_prob <- function(fit, events, newdata = NULL, given = NULL, nq = NULL,
                       nq_se = NULL, se = TRUE, by_row = FALSE) {
  if (inherits(fit, "panelai_cfcopula")) return(.cfcop_dispatch(fit, "joint_prob", newdata,
    events = events, given = given, nq = nq, nq_se = nq_se, se = se, by_row = by_row))
  .mcop_check_fit(fit)
  ev <- .mcop_events_norm(fit, events)
  rows <- .mcop_rows(fit, newdata, complete = TRUE)
  nq <- .mcop_nq_pred(fit, nq)
  if (is.null(nq_se)) nq_se <- if (fit$K <= 2L) 15L else 7L
  evg <- NULL
  if (!is.null(given)) {
    evg <- .mcop_events_norm(fit, given)
    both <- which(vapply(seq_len(fit$K), function(k)
      ev[[k]]$type != "any" && evg[[k]]$type != "any", NA))
    if (length(both))
      stop("`events` and `given` must restrict different outcomes.", call. = FALSE)
    for (k in seq_len(fit$K)) if (evg[[k]]$type != "any") ev[[k]] <- evg[[k]]
  }
  gfun <- function(p, nqq) {
    xb <- .mcop_xb_rows(p, fit, rows)
    pa <- .mcop_jp_rows(p, fit, ev, xb, nqq)
    if (is.null(evg)) pa else pa / .mcop_jp_rows(p, fit, evg, xb, nqq)
  }
  vals <- gfun(fit$par, nq)
  est <- mean(vals)
  sev <- NA_real_
  if (se) {
    r <- .mcop_estimand_var(fit, function(p) gfun(p, nq_se), rows, .mcop_idx_events(fit, ev))
    sev <- r$se
  }
  out <- data.frame(estimate = est, std.error = sev)
  if (by_row) attr(out, "rows") <- vals
  out
}

# Parameters that a joint probability depends on.
.mcop_idx_events <- function(fit, ev) {
  lay <- fit$layout
  act <- which(vapply(ev, function(e) e$type != "any", NA))
  which((lay$k %in% act) | lay$block %in% c("re", "cop"))
}

#' @rdname joint_prob
#' @export
joint_pe <- function(fit, events, variable, newdata = NULL, given = NULL, nq = NULL,
                     nq_se = NULL, se = TRUE) {
  if (inherits(fit, "panelai_cfcopula")) return(.cfcop_dispatch(fit, "joint_pe", newdata,
    events = events, variable = variable, given = given, nq = nq, nq_se = nq_se, se = se))
  .mcop_check_fit(fit)
  ev <- .mcop_events_norm(fit, events)
  rows <- .mcop_rows(fit, newdata, complete = TRUE)
  nq <- .mcop_nq_pred(fit, nq)
  if (is.null(nq_se)) nq_se <- if (fit$K <= 2L) 11L else 5L
  evg <- NULL
  if (!is.null(given)) {
    evg <- .mcop_events_norm(fit, given)
    both <- which(vapply(seq_len(fit$K), function(k)
      ev[[k]]$type != "any" && evg[[k]]$type != "any", NA))
    if (length(both))
      stop("`events` and `given` must restrict different outcomes.", call. = FALSE)
    for (k in seq_len(fit$K)) if (evg[[k]]$type != "any") ev[[k]] <- evg[[k]]
  }
  # derivative of each index in the regressor: the
  # coefficient for a variable that enters only its own column, otherwise the
  # per-row derivative of every column it enters
  slope <- vector("list", fit$K)
  for (k in seq_len(fit$K)) {
    rg <- .mcop_regressor(fit, k, variable, rows)
    if (is.null(rg)) next
    if (rg$kind == "factor")
      stop("`", variable, "` is a level of the factor `", rg$var, "`; joint_pe() is a ",
           "derivative. Compare joint_prob() with `newdata` at the two levels instead.",
           call. = FALSE)
    slope[[k]] <- if (rg$kind == "simple") list(col = paste0(fit$ynames[k], ":", rg$col)) else
      list(dW = .mcop_design_deriv(fit, k, rows, rg$var))
  }
  if (all(vapply(slope, is.null, NA)))
    stop("`", variable, "` is not a regressor of any equation.", call. = FALSE)
  h <- 1e-4
  gfun <- function(p, nqq) {
    xb <- .mcop_xb_rows(p, fit, rows)
    pr <- function(sh) {
      pa <- .mcop_jp_rows(p, fit, ev, xb, nqq, shift = sh)
      if (is.null(evg)) pa else pa / .mcop_jp_rows(p, fit, evg, xb, nqq, shift = sh)
    }
    tot <- numeric(rows$n)
    for (k in seq_len(fit$K)) {
      if (is.null(slope[[k]])) next
      bk <- if (!is.null(slope[[k]]$col)) p[[slope[[k]]$col]] else
        .mcop_xb_W(p, fit, k, slope[[k]]$dW)
      S <- matrix(0, rows$n, fit$K)
      S[, k] <- h
      tot <- tot + bk * (pr(S) - pr(-S)) / (2 * h)
    }
    tot
  }
  est <- mean(gfun(fit$par, nq))
  sev <- NA_real_
  if (se) sev <- .mcop_estimand_var(fit, function(p) gfun(p, nq_se), rows,
                                    .mcop_idx_events(fit, ev))$se
  data.frame(estimate = est, std.error = sev)
}

# ---- dependence measures ---------------------------------------------------------

.mcop_gl_grid <- function(a, b, n) {
  gl <- .mcop_gauss_legendre(n)
  list(x = (a + b) / 2 + (b - a) / 2 * gl$x, w = (b - a) / 2 * gl$w)
}

# Composite Gauss-Legendre nodes on the normal-score scale for integrals
# over v in (0, 1): v = pnorm(z), weight dnorm(z) dz.
.mcop_vgrid <- function(width = 0.25, inner = 5) {
  key <- paste0("vgrid", width, "_", inner)
  if (!is.null(.mcop_cache[[key]])) return(.mcop_cache[[key]])
  br <- c(-8.3, seq(-inner, inner, by = width), 8.3)
  gl <- .mcop_gauss_legendre(16L)
  z <- unlist(lapply(seq_len(length(br) - 1L), function(i)
    (br[i] + br[i + 1L]) / 2 + (br[i + 1L] - br[i]) / 2 * gl$x))
  w <- unlist(lapply(seq_len(length(br) - 1L), function(i)
    (br[i + 1L] - br[i]) / 2 * gl$w))
  out <- list(z = z, w = w * stats::dnorm(z))
  assign(key, out, envir = .mcop_cache)
  out
}

# Normal-scores correlation by Hoeffding's formula on the distribution
# function: int int [C(Phi(z1), Phi(z2)) -
# Phi(z1) Phi(z2)] dz1 dz2 over [-8, 8]^2, n x n Gauss-Legendre. `Cfun`
# takes two two-tailed uniforms.
.mcop_rho_eps <- function(Cfun, n = 128L) {
  gr <- .mcop_gl_grid(-8, 8, n)
  ij <- expand.grid(i = seq_len(n), j = seq_len(n))
  z1 <- gr$x[ij$i]
  z2 <- gr$x[ij$j]
  Cv <- Cfun(.mcop_ua_z(z1), .mcop_ua_z(z2))
  sum((Cv - stats::pnorm(z1) * stats::pnorm(z2)) * gr$w[ij$i] * gr$w[ij$j])
}

.mcop_pairC <- function(cop) function(a1, a2) .mcop_C(cop, a1, a2)

# Distribution function of the pair (A, B) of a D-vine: int C13_2(a1, a3) dv.
.mcop_vineC_AB <- function(vine, width = 0.5) {
  vg <- .mcop_vgrid(width, 5)
  function(a1, a3) {
    m <- length(a1$lu)
    nv <- length(vg$z)
    rr <- rep(seq_len(m), each = nv)
    v <- .mcop_ua_z(rep(vg$z, m))
    h1 <- .mcop_h12(vine$c12, .mcop_ua_sub(a1, rr), v)
    h3 <- .mcop_h21(vine$c23, v, .mcop_ua_sub(a3, rr))
    Cv <- .mcop_C(vine$c13, h1, h3)
    as.vector(rowsum(Cv * rep(vg$w, m), rr, reorder = TRUE))
  }
}

# Unconditional Kendall's tau of (A, B) of a D-vine by integration:
# 1 - 4 int int H31(u3|u1) H13(u1|u3) du1 du3, outer
# 32 x 32 Gauss-Legendre on the unit square.
.mcop_tau_AB <- function(vine, nout = 32L) {
  gr <- .mcop_gl_grid(0, 1, nout)
  vg <- .mcop_vgrid(0.25, 5)
  ij <- expand.grid(i = seq_len(nout), j = seq_len(nout))
  u1 <- gr$x[ij$i]
  u3 <- gr$x[ij$j]
  m <- length(u1)
  nv <- length(vg$z)
  rr <- rep(seq_len(m), each = nv)
  v <- .mcop_ua_z(rep(vg$z, m))
  a1u <- .mcop_ua_u(u1[rr])
  a3u <- .mcop_ua_u(u3[rr])
  a1 <- .mcop_h12(vine$c12, a1u, v)
  a3 <- .mcop_h21(vine$c23, v, a3u)
  H31 <- rowsum(exp(.mcop_logc(vine$c12, a1u, v) + .mcop_h21(vine$c13, a1, a3)$lu) *
                  rep(vg$w, m), rr, reorder = TRUE)
  H13 <- rowsum(exp(.mcop_logc(vine$c23, v, a3u) + .mcop_h12(vine$c13, a1, a3)$lu) *
                  rep(vg$w, m), rr, reorder = TRUE)
  1 - 4 * sum(as.vector(H31) * as.vector(H13) * gr$w[ij$i] * gr$w[ij$j])
}

.mcop_latent_normal <- c("gaussian", "probit", "oprobit", "tobit")

# Does a quantity with Jacobian G (rows: components, columns: every parameter)
# vary with fixed parameters only? Relative tolerance: central differences leave
# noise of about 1e-13 on the free coordinates; a quantity that is identically
# 0 (G = 0) is not "fixed only" and keeps its standard error 0 (one rule for
# dependence() and the covariance decomposition).
.mcop_fixed_only <- function(G, free, tol = 1e-8) {
  if (ncol(G) != length(free) || !any(!free)) return(FALSE)
  gx <- max(abs(G[, !free]), 0)
  gf <- max(abs(G[, free]), 0)
  is.finite(gx) && gx > 0 && gf <= tol * gx
}

# The interval rule of dependence(): confidence interval
# of one dependence measure.
# * "transformed": the measure is a monotone function of ONE free link-scale
#   parameter (`mono = TRUE` declares the monotonicity; the single parameter is
#   read off the gradient `g`). The interval is the image of the Wald interval
#   of that parameter, par_j -/+ z sqrt(V_jj): both end points are mapped
#   through `f` and ordered. It lies in the parameter space of the measure and
#   covers exactly when the link-scale interval covers.
# * "delta": estimate -/+ z std.error, for measures of several free parameters
#   and for maps not declared monotone.
# * "constant": the measure has standard error 0 and does not move over the
#   interval: a structural zero, or a measure that is saturated or underflows
#   in double precision at the estimate and at both mapped end points (tau = 1
#   at log(theta) = 73; a Clayton lambda_L below 1e-300). The interval is the
#   point.
# * NA: no standard error (se = FALSE, a fixed quantity, no variance).
# Scope: one rule for every row of dependence() in the three
# models. A row is declared `mono` when it is a monotone function of each
# link-scale parameter it depends on, taken alone; it is transformed when
# exactly one free parameter moves it. The copula measures of a pair copula,
# sd_b = exp(log_sd_b), re_corr where it is tanh of one parameter (two
# outcomes; the pairs (A, B) and (A, P) of three outcomes),
# and in Model C theta, r1, B and the share of the heterogeneity are declared
# so.
# `f` takes the reported link-scale vector and returns a scalar; `g` is its
# gradient (every parameter), `V` the variance of the fit, `free` the free
# parameters. `range` is the parameter space of the measure: an end point is
# clamped to it, which matters only for the quadrature error of the
# Hoeffding grid of rho_eps (up to 3e-3 above 1 for |tau| > 0.99; the estimate
# is compared with the end points after the same clamp). Where the
# measure cannot be evaluated at an end point (the Frank distribution function
# overflows for |theta| above about 745, far outside regular fits), the end
# point is the bound of `range` on that side, which is the wider choice for a
# monotone map; without a finite bound the delta method is used. The guard
# "the estimate lies between the mapped end points" sends a map that is not
# monotone on the interval to the delta method.
# `cand`: the parameters that can move the measure (the parameters of its pair
# copula). They are used when the gradient is exactly zero with standard error
# 0. That is a structural zero (no tail dependence in that corner), or a
# measure that underflows at the estimate: for a Clayton copula with theta
# below 1e-3, 2^(-1/theta) is 0 in double precision, and so is its numerical
# derivative, while the link-scale interval of log(theta) may reach values
# with visible tail dependence. With one free candidate the end points are
# mapped as above; the result is "constant" when both equal the estimate.
# `union`, `side`, `space` (the options "union" and "onesided" of
# `interval`, below): what a row that would be "transformed" reports instead.
# * `side` = -1 or 1 (`interval = "onesided"`, the default of dependence()):
#   the one-sided union, .mcop_ci_onesided(). The transformed
#   interval is extended by the delta end point on the lower (-1) or the upper
#   (1) side only, cut to the parameter space `space` of the quantity on that
#   side. `side` = 0: the transformed interval.
# * `union = TRUE` (`interval = "union"`): the union of the
#   transformed and the delta interval, cut to `space`, .mcop_ci_unite();
#   `side` is not used.
# `range` only clamps the mapped end points, as before.
.mcop_dep_ci <- function(f, par, est, se, g, V, free, z, mono = FALSE, range = c(-Inf, Inf),
                         cand = integer(0), union = FALSE, space = range, side = 0L) {
  none <- list(ci = c(NA_real_, NA_real_), method = NA_character_)
  const <- list(ci = c(est, est), method = "constant")
  if (length(est) != 1L || !is.finite(est) || !is.finite(se)) return(none)
  g <- as.numeric(g)
  gf <- max(abs(g[free]), 0)
  act <- if (is.finite(gf) && gf > 0) which(free & abs(g) > 1e-8 * gf) else integer(0)
  flat <- !length(act) && se == 0
  if (flat) {
    act <- cand[free[cand] & is.finite(par[cand])]
    if (!isTRUE(mono) || length(act) != 1L) return(const)
  }
  clamp <- function(v) pmin(pmax(v, range[1L]), range[2L])
  if (isTRUE(mono) && length(act) == 1L) {
    sj <- sqrt(V[act, act])
    if (is.finite(sj) && is.finite(par[act])) {
      ends <- vapply(c(-1, 1), function(s) {
        p <- par
        p[act] <- par[act] + s * z * sj
        v <- tryCatch(suppressWarnings(as.numeric(f(p))), error = function(e) NA_real_)
        if (length(v) != 1L || !is.finite(v))
          v <- if (flat) est else range[if (s * g[act] > 0) 2L else 1L]
        v
      }, 0)
      if (all(is.finite(ends))) {
        ends <- sort(clamp(ends))
        tol <- 1e-8 * max(1, abs(est))
        if (flat && all(abs(ends - est) <= tol)) return(const)
        if (clamp(est) >= ends[1L] - tol && clamp(est) <= ends[2L] + tol)
          return(if (isTRUE(union)) .mcop_ci_unite(ends, est, se, z, space) else
            if (side != 0L) .mcop_ci_onesided(ends, est, se, z, space, side) else
              list(ci = ends, method = "transformed"))
      }
    }
  }
  if (flat) return(const)
  # An end point of the delta interval outside the parameter
  # space of the quantity is cut to it (tail dependence of a t copula whose
  # degrees of freedom are estimated: [-0.018, 0.022] became [0, 0.022]).
  # The coverage of every value in the space is unchanged. Only where the
  # estimate itself is in the space (it can leave it by the quadrature error
  # of a numerical grid).
  ci <- est + c(-1, 1) * z * se
  if (all(is.finite(ci)) && est >= space[1L] && est <= space[2L] &&
      (ci[1L] < space[1L] || ci[2L] > space[2L]))
    return(list(ci = c(max(ci[1L], space[1L]), min(ci[2L], space[2L])),
                method = .mcop_ci_delta_cut))
  list(ci = ci, method = "delta")
}
.mcop_ci_delta_cut <- "delta, truncated"

# Normal quantile of a confidence level. A level so close to 1 that the
# quantile is infinite in double precision (1 - 1e-16) is refused: the
# intervals would be the whole line, and NaN for a standard error of 0.
.mcop_ci_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("`level` must be one number in (0, 1).", call. = FALSE)
  z <- stats::qnorm(1 - (1 - level) / 2)
  if (!is.finite(z))
    stop("`level` is too close to 1: the normal quantile is infinite in double precision.",
         call. = FALSE)
  z
}

.mcop_ci_note <- paste0("conf.low, conf.high: \"transformed\" = end points of the link-scale ",
                        "Wald interval of the one free parameter that moves the quantity, ",
                        "mapped through it; \"delta\" = estimate -/+ z * ",
                        "std.error (\"delta, truncated\": cut to the parameter space of the ",
                        "quantity); \"constant\" = constant over the interval (a structural ",
                        "zero, or a measure that does not move in double precision); ",
                        "\"transformed, closed at independence\" = the transformed interval of a ",
                        "Clayton or Gumbel copula (or of the gap-power link of panel_dyncop()), ",
                        "extended to the independence value because the Wald test of tau = 0 ",
                        "does not reject at this level; NA = no standard error")

# The "independence-closed interval", `interval = "closed"`, an option of
# dependence(); the default is `interval = "onesided"` below.
# For a Clayton or Gumbel copula (any rotation) independence is the limit
# link -> -Inf of the link scale. The image of a link-scale Wald interval
# therefore never contains the independence value of a measure: with one of
# these families fitted to independent data the transformed interval of tau
# covers 0 in no fit (Monte Carlo design with independence), where the delta interval covers
# 0.94 and 0.92.
# The interval is closed at that one point by inverting the test of
# independence. When the Wald test of tau = 0 does not reject at the level of
# the interval, the transformed interval of every measure of that pair copula
# is extended to its independence value (0 for tau, the tail dependence and
# rho_eps; in Model C 0 or 1 for the Clayton or Gumbel parameter on its
# natural scale), and ci.method is "transformed, closed at independence".
# When the test rejects, the transformed interval is kept. So the reported
# interval contains independence exactly when the test does not reject, and
# its coverage of independence is one minus the size of the test.
# The test is the one the Monte Carlo study reports ("Rej. tau =
# 0") report: |tau| > z * se(tau), two-sided, with the delta-method standard
# error of the tau row of the same table. The package has no other test of
# independence for these families: exog_test() of Model D gives no Wald test
# for a Clayton or Gumbel link. One test per pair copula is used for
# all its measures, so that they agree on whether independence is inside.
# The Gaussian serial copula of Model C with the gap-power link has the same
# property (independence is the limit z_rho1 -> -Inf, never inside the
# transformed interval) and gets the same closure, for theta and tau
# (R/dyncop_estimands.R).
# `tab`: a table with the columns estimate, std.error, conf.low, conf.high and
# ci.method; `itau`: the row of tau of the pair copula; `rows`: the rows of its
# measures; `v0`: their independence values; `z`: the normal quantile.
.mcop_ci_closed <- "transformed, closed at independence"
.mcop_indep_boundary <- c("clayton", "gumbel")
.mcop_ci_close <- function(tab, itau, rows, v0, z) {
  if (length(itau) != 1L || !identical(tab$ci.method[itau], "transformed")) return(tab)
  t0 <- tab$estimate[itau]
  s0 <- tab$std.error[itau]
  if (!is.finite(t0) || !is.finite(s0) || s0 <= 0 || abs(t0) > z * s0) return(tab)
  for (k in seq_along(rows)) {
    i <- rows[k]
    if (!identical(tab$ci.method[i], "transformed")) next
    tab$conf.low[i] <- min(tab$conf.low[i], v0[k])
    tab$conf.high[i] <- max(tab$conf.high[i], v0[k])
    tab$ci.method[i] <- .mcop_ci_closed
  }
  tab
}

# The "union interval", `interval = "union"`, an option of dependence();
# the default is `interval = "onesided"` below.
# `interval = "closed"` gives the intervals of the option above,
# `interval = "transformed"` the plain transformed intervals.
# The transformed interval T maps a Wald interval of the link scale. Near a
# boundary of the family that scale is singular, and T is valid pointwise but
# not uniformly: for a Clayton or Gumbel copula with a true tau of about one
# standard error, every fit whose Wald test of tau = 0 rejects has a lower end
# above the truth, and the closure at the single point tau = 0 does not reach
# these fits (asymptotic coverage 0.86 at the 95% level; 0.81 in a Monte Carlo
# at tau 0.02, where the delta interval D covers 0.95). The same mechanism,
# further from the boundary, is the loss under weak dependence. D in
# turn is too short where the estimate is near the other bound (the reason
# for the transformed interval). Neither dominates.
# The rule: every row that would be reported as "transformed" reports instead
#   [max(L, min(T_lo, D_lo)), min(U, max(T_hi, D_hi))],
# the union of T and D = estimate -/+ z std.error, cut to the parameter space
# [L, U] of the quantity. It contains T and the part of D inside the
# parameter space, so it covers a value of the parameter space whenever T or
# D does, at every true value; it stays in the parameter space and contains
# the estimate. ci.method is "transformed U delta", with ", truncated" when
# an end point of D lay outside [L, U] and was cut.
# The parameter space is that of the fitted family: for a Clayton or Gumbel
# copula tau and rho_eps are in [0, 1] (rotation 0 or 180) or [-1, 0] (90 or
# 270), with independence at the bound 0; for the Gaussian serial copula of
# Model C with the gap-power link theta and tau are in [0, 1] (the space
# its link implies). So the interval of tau ends at 0
# exactly when D reaches 0, i.e. when the Wald test of tau = 0 does not reject
# (|tau| <= z se(tau)): for tau the union reproduces the closure of the
# option "closed" without a separate rule, and no closure is applied to it.
# What is kept of the closure (.mcop_ci_close_union()): the intervals of the
# tail dependence and of rho_eps of a Clayton or Gumbel copula are extended to
# 0 when the interval of tau of that copula contains 0 and theirs does not.
# Their own delta intervals decide differently from tau's in some fits (the
# Wald ratios of lambda and rho_eps are not that of tau: in the saved fits of
# the study up to 9% for rho_eps, 1 of 64 Gumbel fits at independence), and
# the measures of one copula should agree with tau that independence is not
# excluded; such a row gets ", closed at independence". It is not kept for
# the Clayton or Gumbel parameter of Model C: its delta interval reaches its
# independence value (0 or 1) whenever the test on tau does not reject,
# because |tau| / se(tau) = theta (theta + 2) / (2 se(theta)) >= theta /
# se(theta) for Clayton and (theta - 1) theta / se(theta) >= (theta - 1) /
# se(theta) for Gumbel. For the gap-power link of Model C (Gaussian family)
# the inequality is reversed and the closure IS kept for theta
# (R/dyncop_estimands.R).
.mcop_ci_union <- "transformed U delta"
.mcop_ci_truncated <- ", truncated"
.mcop_ci_at_indep <- ", closed at independence"
.mcop_ci_unite <- function(ends, est, se, z, space) {
  d <- est + c(-1, 1) * z * se
  cut <- d[1L] < space[1L] || d[2L] > space[2L]
  list(ci = c(max(min(ends[1L], d[1L]), space[1L]), min(max(ends[2L], d[2L]), space[2L])),
       method = paste0(.mcop_ci_union, if (cut) .mcop_ci_truncated else ""))
}
# Parameter space of tau and rho_eps of a pair copula (see above)
.mcop_tau_space <- function(family, rotation) {
  if (!family %in% .mcop_indep_boundary) return(c(-1, 1))
  if (rotation %in% c(90, 270)) c(-1, 0) else c(0, 1)
}
# The "one-sided union", `interval = "onesided"`: the default of
# dependence().
# The union of `interval = "union"` gains its coverage over the transformed interval
# T on the side of independence only (every fit of the study that it covers
# and T does not, for tau of a Clayton or Gumbel copula), and costs on the far
# side: where the delta interval D overshoots the far bound, the union ends
# exactly at that bound (14% of the tau intervals at tau 0.5, N = 50). The
# one-sided union keeps the first and drops the second.
# THE RULE. A row that would be reported as "transformed" is a monotone function
# q = f(eta) of one free link-scale parameter eta, with parameter space
# [L, U]. Its NULL VALUE q0 is its value when the dependence or the
# heterogeneity it measures is absent, and it is defined RELATIVE TO THE
# FITTED FAMILY AND LINK: for a measure of a pair copula,
# its value at the member of the family, or at the limit of its link scale,
# that stands for no dependence. That is the independence copula where the
# family contains it (Gaussian, Frank: link value 0) or tends to it (Clayton,
# Gumbel: link -> -Inf; the gap-power link of Model C: z_rho1 -> -Inf). The
# t copula with nu fixed never is and never tends to the independence
# copula; its member without correlation is rho = 0, at the link value 0,
# where tau = rho_eps = 0 and the tail dependence is 2 pt(-sqrt(nu + 1),
# nu + 1) > 0. For a standard deviation the null value is 0, for a variance
# share 0 (no share of the heterogeneity in the variance), for a correlation
# that is the hyperbolic tangent of its parameter 0 (re_corr; r1 of the total
# table of Model C). r1 of the latent table of Model C is a composite, r1 =
# w + (1 - w) rho with w the share of the heterogeneity and rho the copula
# parameter: where one free parameter alone moves it, its null value is its
# value when the component that this parameter measures is absent, the other
# being held (R/dyncop_estimands.R):
# w, at the link value 0, when the copula parameter is the free one (0 when
# sd_b is at the boundary, where r1 is the copula parameter), and rho when
# log_sd_b or log_sigma is the free one (the copula parameter is fixed by
# the user). r2 of that table, r2 = w + (1 - w) rho^2, has a null value in
# the second case only, rho^2: with
# the copula parameter free it is not monotone in it (even in rho) and is a
# delta row.
# * When q0 is a bound of [L, U] that f reaches only in the limit of the link
#   scale (eta -> -Inf or Inf), T cannot contain q0, and the row reports T
#   extended towards q0 by the delta end point on that side, cut at q0:
#     q0 = L:  [max(L, min(T_lo, D_lo)), T_hi]        (`side` = -1)
#     q0 = U:  [T_lo, min(U, max(T_hi, D_hi))]        (`side` =  1)
#   ci.method is "transformed U delta, one-sided", with ", truncated" when the
#   delta end point lay beyond q0, so that the interval ends at q0. The end on
#   the other side is the transformed one in every fit.
# * Otherwise (q0 is attained at a finite value of the link scale, or it is
#   not a bound of [L, U]) the row reports T, ci.method "transformed".
# WHICH ROWS (the whole list; .mcop_null_side() for the copula measures):
# * side -1 or 1:
#   - tau and rho_eps of a Clayton or Gumbel pair copula: q0 = 0 = L at
#     rotation 0 or 180 (space [0, 1]), q0 = 0 = U at rotation 90 or 270
#     (space [-1, 0]); the tail dependence of such a copula: q0 = 0 = L. This
#     covers the period copulas of Model B, the serial copula of Model C and
#     the endogeneity links and the period copula given the control of Model D;
#   - the copula parameter of a Clayton or Gumbel serial copula of Model C on
#     its natural scale: q0 = 0 (Clayton) or 1 (Gumbel) = L, at every rotation;
#   - theta (the average over pairs) and tau of the Gaussian serial copula of
#     Model C with the gap-power link (the only family that has this link):
#     rho_it = rho1^gap_it with rho1 = (1 + tanh(z_rho1)) / 2 in (0, 1), so
#     both are in [0, 1] and q0 = 0 = L, at z_rho1 -> -Inf (a bound reached
#     only in the limit, so the interval is extended; the plain transformed
#     interval of a Gaussian copula rests on independence at the link value
#     0, which holds for the constant link atanh(rho) only);
#   - sd_b = exp(log_sd_b): q0 = 0 = L of [0, Inf);
#   - the heterogeneity share sigma_b^2 / (sigma_b^2 + sigma^2) of Model C
#     where one free parameter alone moves it: q0 = 0 = L of [0, 1], at
#     log_sd_b -> -Inf (a probit or ordered probit margin, or log_sigma
#     fixed), or at log_sigma -> Inf (log_sd_b fixed by the user at a positive
#     value; the share is then 0 where the heterogeneity has no share in the
#     variance, not where sd_b is 0);
#   - r1 of the latent table of Model C where log_sd_b or log_sigma alone
#     moves it (the copula parameter is fixed by the user, at rho): r1 = rho +
#     (1 - rho) w is an increasing affine function of the share w, its space
#     is [rho, 1], the one its link implies, and q0 =
#     rho = L, reached only in the same limits as the 0 of the share. Its
#     interval is the image of that of the share; with rho fixed at 0 the two
#     rows are the same number with the same interval;
#   - r2 of the latent table of Model C in the same case, as r1:
#     r2 = rho^2 + (1 - rho^2) w, space
#     [rho^2, 1], q0 = rho^2 = L, reached only in the same limits. Its
#     interval is the image of that of the share; with rho fixed at 0 the
#     rows r1, r2 and the share are one number with one interval. With the
#     copula parameter free r2 is a delta row, whatever else is fixed.
# * side 0, the transformed interval:
#   - the measures of a Gaussian copula with the link atanh(rho) and of a
#     Frank copula (independence at the finite link value 0);
#   - the measures of a t copula (the null value of this family, above). tau =
#     0 and rho_eps = 0 are at the link value 0. Its tail dependence (nu
#     fixed) is 2 pt(-sqrt(nu + 1), nu + 1) there, inside the link scale; it
#     is 0 only in the limit rho -> -1, which is the far bound of the family
#     and not its null value, so there is nothing to extend towards. An
#     implementation choice;
#   - re_corr, and r1 (total table) and B of Model C (hyperbolic tangents: 0
#     at the link value 0; the bounds -1 and 1 are far bounds); the copula
#     parameter of a t or Frank serial copula of Model C, and of a Gaussian
#     one with a constant link; r1 of the latent table of Model C where the
#     copula parameter alone moves it: r1 = w + (1 - w) tanh(z) with w fixed,
#     in [2 w - 1, 1], and its null value w is at the link value 0 (with sd_b
#     at the boundary w = 0 and r1 = tanh(z), in [-1, 1]); the bounds are far
#     bounds.
# The closure of `interval = "union"` for the tail dependence and rho_eps of a
# Clayton or Gumbel copula is kept (.mcop_ci_close_union()): for tau the end
# on the side of independence is 0 exactly when the Wald test of tau = 0 does
# not reject, as under "closed" and "union". With the gap-power link of Model C the
# closure also covers theta (R/dyncop_estimands.R).
# By construction, in every row of every fit the interval of "closed" is inside
# that of "onesided" and that of "onesided" inside that of "union". Limit, from
# the scoring: for Frank fits "onesided" has the coverage of T, below that of
# "union" in some designs.
.mcop_ci_one <- "transformed U delta, one-sided"
.mcop_ci_onesided <- function(ends, est, se, z, space, side) {
  d <- est + c(-1, 1) * z * se
  if (side < 0) {
    cut <- d[1L] < space[1L]
    ci <- c(max(min(ends[1L], d[1L]), space[1L]), ends[2L])
  } else {
    cut <- d[2L] > space[2L]
    ci <- c(ends[1L], min(max(ends[2L], d[2L]), space[2L]))
  }
  list(ci = ci, method = paste0(.mcop_ci_one, if (cut) .mcop_ci_truncated else ""))
}
# Side of the null value of a measure of a pair copula (`interval = "onesided"`):
# `what` = "tau" (tau and rho_eps), "tail" (tail dependence) or "theta" (the
# copula parameter of Model C on its natural scale)
.mcop_null_side <- function(family, rotation, what = "tau") {
  if (!family %in% .mcop_indep_boundary) return(0L)
  if (what == "tau" && rotation %in% c(90, 270)) 1L else -1L
}
# `tab`, `itau`, `rows`, `v0` as in .mcop_ci_close(); `rows` are the rows of
# the tail dependence and rho_eps of the pair copula. Used under "union" and
# "onesided": the labels of both start with "transformed U delta"
.mcop_ci_close_union <- function(tab, itau, rows, v0) {
  isu <- function(i) isTRUE(startsWith(tab$ci.method[i], .mcop_ci_union))
  if (length(itau) != 1L || !isu(itau)) return(tab)
  if (!isTRUE(tab$conf.low[itau] <= 0 && tab$conf.high[itau] >= 0)) return(tab)
  for (k in seq_along(rows)) {
    i <- rows[k]
    if (i == itau || !isu(i)) next
    if (tab$conf.low[i] <= v0[k] && tab$conf.high[i] >= v0[k]) next
    tab$conf.low[i] <- min(tab$conf.low[i], v0[k])
    tab$conf.high[i] <- max(tab$conf.high[i], v0[k])
    tab$ci.method[i] <- paste0(tab$ci.method[i], .mcop_ci_at_indep)
  }
  tab
}
.mcop_ci_note_union <- paste0("conf.low, conf.high: \"transformed U delta\" = union of the ",
                              "transformed interval (end points of the link-scale Wald ",
                              "interval of the one free parameter that moves the quantity, ",
                              "mapped through it) and the delta interval, cut ",
                              "to the parameter space of the quantity; \", truncated\" = an ",
                              "end point of the delta interval lay outside that space; ",
                              "\", closed at independence\" = tail dependence or rho_eps of a ",
                              "Clayton or Gumbel copula (or theta of the gap-power link of ",
                              "panel_dyncop()), extended to 0 because the interval of tau of ",
                              "that copula contains 0; \"delta\" = estimate -/+ z * ",
                              "std.error (\"delta, truncated\": cut to the parameter space ",
                              "of the quantity); \"constant\" = constant over the interval (a ",
                              "structural zero, or a measure that does not move in double ",
                              "precision); NA = no standard error")
.mcop_ci_note_onesided <- paste0("conf.low, conf.high: \"transformed\" = end points of the ",
                                 "link-scale Wald interval of the one free parameter that moves ",
                                 "the quantity, mapped through it; \"transformed U ",
                                 "delta, one-sided\" = the transformed interval, extended towards ",
                                 "the null value of the quantity (independence; 0 for sd_b or a ",
                                 "variance share; for r1 and r2 of panel_dyncop() with its copula ",
                                 "parameter fixed, that parameter and its square) by the delta ",
                                 "end point on that side only, where that value is a bound that ",
                                 "the link scale reaches only in the limit (Clayton and Gumbel ",
                                 "copulas, the gap-power link of panel_dyncop(), sd_b, the ",
                                 "variance share and those r1 and r2); \", truncated\" = that ",
                                 "delta end point lay beyond the bound, so the interval ends at ",
                                 "the null value; \", closed at independence\" = tail dependence ",
                                 "or rho_eps of a Clayton or Gumbel copula (or theta of the ",
                                 "gap-power link), extended to 0 because ",
                                 "the interval of tau of that copula contains 0; \"delta\" = ",
                                 "estimate -/+ z * std.error (\"delta, truncated\": cut to the ",
                                 "parameter space of the quantity); \"constant\" = constant over the ",
                                 "interval (a structural zero, or a measure that does not move in ",
                                 "double precision); NA = no standard error")
# the note of a result, and the check of `interval`
.mcop_ci_note_of <- function(interval)
  switch(interval, onesided = .mcop_ci_note_onesided, union = .mcop_ci_note_union, .mcop_ci_note)
.mcop_ci_intervals <- c("onesided", "union", "closed", "transformed")
.mcop_ci_interval <- function(interval) {
  ok <- .mcop_ci_intervals
  if (identical(interval, ok)) return(ok[1L])
  if (!is.character(interval) || length(interval) != 1L || is.na(interval) || !interval %in% ok)
    stop("`interval` must be one of ", paste0("\"", ok, "\"", collapse = ", "), ".",
         call. = FALSE)
  interval
}

# `...` of dependence() is for Model C fits only (implied_split; see
# .dyncop_dots()). For the other models an argument caught by `...` is
# refused: `level` comes after `...`, so that a misspelt or abbreviated name
# (lev = 0.9, conf.level = 0.9) would otherwise be dropped and the 95%
# intervals reported.
.mcop_no_dots <- function(...) {
  if (!...length()) return(invisible())
  nm <- names(list(...))
  if (is.null(nm)) nm <- rep("", ...length())
  nm[!nzchar(nm)] <- "<unnamed>"
  stop("Unused argument(s) of dependence(): ", paste(nm, collapse = ", "),
       ". `...` is for Model C fits only (`implied_split`); the confidence level is `level`, ",
       "to be named in full.", call. = FALSE)
}

# Model C: `...` takes `implied_split` only, named in full, TRUE or FALSE.
# Anything else is refused, as for Models B and D: an unnamed sixth argument
# (a positional `level`) would otherwise be matched to `implied_split` and the
# 95% intervals reported.
.dyncop_dots <- function(...) {
  if (!...length()) return(FALSE)
  a <- list(...)
  nm <- names(a)
  if (is.null(nm)) nm <- rep("", length(a))
  bad <- nm != "implied_split"
  if (any(bad) || length(a) > 1L) {
    nm[!nzchar(nm)] <- "<unnamed>"
    stop("Unused argument(s) of dependence(): ",
         paste(if (any(bad)) nm[bad] else nm[-1L], collapse = ", "),
         ". For a Model C fit `...` takes `implied_split` only, named in full; the ",
         "confidence level is `level`, to be named in full.", call. = FALSE)
  }
  v <- a[[1L]]
  if (!is.logical(v) || length(v) != 1L || is.na(v))
    stop("`implied_split` must be TRUE or FALSE.", call. = FALSE)
  v
}

#' Dependence measures (Model B)
#'
#' Dependence measures of a [panel_mcopula()] fit, with delta-method
#' standard errors (numerical
#' gradients, variance of the fit) and confidence intervals:
#' * random-effect standard deviations and correlations (all pairs);
#' * for each pair copula of the period ("latent period copula"): Kendall's
#'   tau and the lower and upper tail-dependence coefficients; for three
#'   outcomes the tree-2 copula is conditional on the pivot, and the
#'   unconditional Kendall's tau of the non-pivot pair is added
#'   (`(2/pi) asin(R)` for Gaussian and t vines, otherwise by numerical
#'   integration); for an independence pair copula these measures are
#'   exact zeros with standard error 0. `lambda_L` and `lambda_U` are the
#'   coefficients of the lower-left and upper-right corners: a Clayton or
#'   Gumbel copula rotated by 90 or 270 degrees has both equal to 0, its
#'   tail dependence being in an off-diagonal corner (`2^(-1/theta)` for
#'   Clayton, `2 - 2^(1/theta)` for Gumbel), which is not reported;
#' * for pairs of outcomes whose margins are Gaussian, probit, ordered
#'   probit or Tobit: the normal-scores correlation `rho_eps` of the copula
#'   (Hoeffding's formula on the distribution function), the within-period
#'   correlation of the composite errors `rho_W`, the across-period
#'   correlation `rho_A` and, when they have the same sign, the persistent
#'   share `rho_A/rho_W`;
#' * for all pairs of outcomes (`covariance = TRUE`): the covariance
#'   decomposition on the outcome scale,
#'   `Cov(y_k, y_l | x) = Cov(m_k, m_l | x) + E[Cov(y_k, y_l | x, b) | x]`,
#'   with `m_k = E[y_k | x, b]`, averaged over the rows of the estimation
#'   sample: `cov_persistent` (the random-effect layer), `cov_period` (the
#'   period-copula layer) and `cov_total`. The persistent layer depends on
#'   `Sigma_b` and the margins only and is zero when the two random effects
#'   are uncorrelated; the period layer is zero for the independence copula.
#'   Ordered outcomes enter with their original integer codes. Both layers
#'   integrate the random effects with the non-adaptive Gauss-Hermite rule
#'   (`nq` nodes per dimension, defaults 31 for two outcomes and 15 for
#'   three; `nq_se` for the numerical gradient of the standard errors,
#'   defaults 15 and 7). Given the random effects, the period covariance is
#'   Hoeffding's integral of `C(u, v) - u v` against the margins, with the
#'   copula tabulated on a grid of normal scores (spacing 1/8; 1/4 for the
#'   non-pivot pair of a non-elliptical vine) and counts truncated at the
#'   `1 - 1e-10` quantile.
#'
#' Identification status: Kendall's tau, tail
#' dependence and `rho_W`, `rho_A` for non-Gaussian margins are identified
#' only under the parametric model. When a margin is discrete, tau and tail
#' dependence describe the latent copula; they are not the Kendall's tau of
#' the observed outcomes. The total covariance is identified without the
#' model; its split into the two layers is identified under strict
#' exogeneity alone when the regressors are constant over time, and
#' otherwise only through the parametric index.
#'
#' @section Confidence intervals:
#' The columns `conf.low` and `conf.high` hold a confidence interval of
#' level `level`, and `ci.method` says how each one was computed. One rule
#' is used for every row and for the
#' three copula models. A quantity that is a monotone function of one
#' estimated parameter has two intervals, and `interval` says what is
#' reported for it. Every other quantity gets the delta-method interval.
#' * `T`, the transformed interval, is the image of the Wald interval of
#'   that one parameter on the scale on which it is estimated (the link
#'   scale): the two end points, `estimate -/+ z * std.error` of the
#'   parameter, are mapped through the quantity and ordered. It lies inside
#'   the parameter space, is not symmetric around the estimate, and covers
#'   exactly when the link-scale interval of `summary()` covers.
#' * `D`, the delta interval, is `estimate -/+ z * std.error` of the
#'   quantity itself. It can leave the parameter space.
#'
#' **The rule of the default, `interval = "onesided"`** (the one-sided
#' union). Let
#' `[L, U]` be the parameter space of the quantity. Its *null value* is its
#' value when the dependence or the heterogeneity that it measures is
#' absent. It is defined relative to the fitted family and its link scale:
#' * for a measure of a pair copula, the value at the member of the family,
#'   or at the limit of its link scale, that stands for no dependence. For
#'   the Gaussian (link `atanh(rho)`) and Frank families that is the
#'   independence copula, at the link value 0. For the Clayton and Gumbel
#'   families, and for the gap-power link of [panel_dyncop()], it is the
#'   independence copula too, but as a limit of the link scale only (minus
#'   infinity). In all these cases the null value is 0 for tau, the tail
#'   dependence and `rho_eps`. The t copula never is and never tends to the
#'   independence copula; its member without correlation is `rho = 0`, at
#'   the link value 0, where tau and `rho_eps` are 0 and the tail
#'   dependence is `2 * pt(-sqrt(nu + 1), nu + 1)`, above 0;
#' * 0 for a standard deviation, 0 for a variance share (the heterogeneity
#'   has no share in the variance), 0 for a correlation that is the
#'   hyperbolic tangent of its parameter (`re_corr`; `r1` under
#'   `split = "total"`);
#' * for `r1` of the latent table of a [panel_dyncop()] fit, which is a
#'   composite, `r1 = w + (1 - w) * rho` with `w` the share of the
#'   heterogeneity and `rho` the correlation of the Gaussian serial copula
#'   (the latent table exists for this family with a constant link only;
#'   see `fit`): where one estimated parameter alone moves it, its value
#'   when the component that this parameter measures is absent, the other
#'   being held. That is `w` when the copula parameter is the estimated one
#'   (no serial dependence; 0 when `sd_b` is at the boundary, where `r1` is
#'   the copula parameter), and `rho` when `log_sd_b` or `log_sigma` is the
#'   estimated one (the heterogeneity has no share in the variance; the
#'   copula parameter is then fixed by the user);
#' * for `r2` of that table, `r2 = w + (1 - w) * rho^2`, in the second of
#'   these cases only: `rho^2`, its value where the heterogeneity has no
#'   share in the variance. When the copula parameter is estimated `r2` is
#'   not a monotone function of it (it is even in `rho`), and it gets the
#'   delta interval.
#'
#' The rule:
#' * If the null value is a bound of `[L, U]` that the link scale reaches
#'   only in the limit, at minus or plus infinity, `T` can never contain it.
#'   The interval is then `T`, extended towards the null value by the end
#'   point of `D` on that side only, and cut at the null value:
#'   `[max(L, min(T_lo, D_lo)), T_hi]` when the null value is `L`, and
#'   `[T_lo, min(U, max(T_hi, D_hi))]` when it is `U`. The end point on the
#'   other side is that of `T` in every fit. `ci.method` is
#'   `"transformed U delta, one-sided"`.
#' * Otherwise the interval is `T`, and `ci.method` is `"transformed"`. This
#'   is the case when the null value is taken at a finite value of the link
#'   scale, so that `T` can contain it, and when it is not a bound of
#'   `[L, U]`.
#'
#' The values of `ci.method` under the default, and the rows that get them:
#' * `"transformed U delta, one-sided"`:
#'   - Kendall's tau, the tail-dependence coefficients and `rho_eps` of a
#'     Clayton or Gumbel pair copula (link scales `log(theta)` and
#'     `log(theta - 1)`; independence is the limit at minus infinity). For
#'     tau and `rho_eps` the space is `[0, 1]`, with the null value 0 as
#'     its lower bound; when the copula is rotated by 90 or 270 degrees the
#'     space is `[-1, 0]`, the null value 0 is its upper bound, and the
#'     rule is mirrored, so that the extension is always towards
#'     independence. For the tail dependence the space is `[0, 1]` and the
#'     null value its lower bound. This holds for the period copulas of
#'     [panel_mcopula()], for the serial copula of [panel_dyncop()] with a
#'     constant link, and for each endogeneity link and the period copula
#'     given the control of [panel_cfcop()];
#'   - the copula parameter of a Clayton or Gumbel serial copula of
#'     [panel_dyncop()] on its natural scale (space `[0, Inf)` or
#'     `[1, Inf)`; the null value 0 or 1 is the lower bound at every
#'     rotation);
#'   - `theta` (the average over pairs) and tau of the Gaussian serial
#'     copula of [panel_dyncop()] with the gap-power link
#'     (`gap_link = "power"`, which only this family has). The correlation
#'     of a pair is `rho1^gap` with `rho1 = (1 + tanh(z)) / 2` in `(0, 1)`,
#'     so both quantities are in `[0, 1]` and independence is their lower
#'     bound 0, reached only in the limit of `z` at minus infinity. This
#'     differs from the Gaussian copula with a constant link, below, whose
#'     independence is the link value 0; for the gap-power link
#'     independence is not a link value, so the principle of the rule
#'     applies;
#'   - the random-effect standard deviation `sd_b` (the exponential of its
#'     parameter; space `[0, Inf)`, null value 0), for [panel_mcopula()] and
#'     [panel_cfcop()] fits;
#'   - for a [panel_dyncop()] fit, the share
#'     `sigma_b^2 / (sigma_b^2 + sigma^2)` of the latent table when one
#'     estimated parameter alone moves it (space `[0, 1]`, null value 0).
#'     With a probit or ordered probit margin (`sigma = 1`), or with
#'     `log_sigma` fixed, that parameter is `log_sd_b`, and the share is 0
#'     only in its limit at minus infinity. With `log_sd_b` fixed by the
#'     user at a positive value it is `log_sigma`, and the share is 0 only
#'     in its limit at plus infinity; 0 is then the value at which the
#'     heterogeneity has no share in the variance, not the value at
#'     `sd_b = 0`;
#'   - for a [panel_dyncop()] fit whose copula parameter is fixed by the
#'     user (`fixed = c("cop:z_rho" = )`, at the correlation `rho`), `r1`
#'     of the latent table when `log_sd_b` or `log_sigma` alone moves it.
#'     Then `r1 = rho + (1 - rho) * w` is an increasing function of the
#'     share `w` and of nothing else, its space is `[rho, 1]`, and its
#'     null value `rho` is the lower bound, reached only in the same limit
#'     as the 0 of the share. Its interval is the image of that of the
#'     share under this map; with the copula parameter fixed at 0 the two
#'     rows are the same number and have the same interval. As for the
#'     gap-power link, the space is the one that the link implies, not
#'     `[-1, 1]`;
#'   - `r2` of the latent table in the same case (the copula parameter
#'     fixed by the user, `log_sd_b` or `log_sigma` alone estimated). Then
#'     `r2 = rho^2 + (1 - rho^2) * w` is an increasing function of the
#'     share and of nothing else, its space is `[rho^2, 1]`, and its null
#'     value `rho^2` is the lower bound, reached only in the same limit.
#'     Its interval is the image of that of the share under this map, under
#'     each value of `interval`; with the copula parameter fixed at 0 the
#'     rows `r1`, `r2` and the share are the same number and have the same
#'     interval. In this case the standard errors of `r1` and `r2` are
#'     that of the share times `1 - rho` and `1 - rho^2` (the chain rule,
#'     exact for these maps).
#' * `"transformed U delta, one-sided, truncated"`: the same, where the end
#'   point of `D` lay beyond the null value and the interval ends at it.
#'   For tau of a Clayton or Gumbel copula this happens exactly when the
#'   Wald test of tau = 0 does not reject at level `level` (two-sided:
#'   `|estimate| <= z * std.error` in the `tau` row). So the interval of tau
#'   contains independence (for a [panel_cfcop()] link: exogeneity) exactly
#'   when that test does not reject. The same holds for tau of the gap-power
#'   link, and for the copula parameter of a [panel_dyncop()] fit and its
#'   independence value: its interval contains it whenever that of tau
#'   contains 0.
#' * `", closed at independence"` after the first label: the tail
#'   dependence or `rho_eps` of a Clayton or Gumbel copula, whose interval
#'   was extended to 0 because the interval of tau of the same copula
#'   contains 0 and its own did not. The Wald ratios of these measures are
#'   not that of tau, so their own delta end points decide differently in
#'   some fits (up to 9% of the fits for `rho_eps` in the Monte Carlo
#'   study). With this rule the measures of one copula agree that
#'   independence is not excluded whenever tau says so. The same is done
#'   for `theta` of the gap-power link, whose Wald ratio is larger than
#'   that of tau.
#' * `"transformed"`: `T`, for the quantities whose null value is taken at
#'   a finite value of the link scale, or is not a bound of `[L, U]`:
#'   - tau and `rho_eps` of a Gaussian or Frank copula (link scales
#'     `atanh(rho)` and `theta`; independence is the link value 0, and the
#'     two measures are in `[-1, 1]`; these copulas have no tail dependence,
#'     a structural zero). The Gaussian serial copula of [panel_dyncop()]
#'     with the gap-power link is not in this case (above);
#'   - the measures of a t copula. Its null value is taken at `rho = 0`
#'     (the definition above): `tau = 0` and `rho_eps = 0` are at the link
#'     value 0 of `atanh(rho)`, as for the Gaussian copula, and so is its
#'     tail dependence at `rho = 0`, which is positive. The tail
#'     dependence, a function of the correlation alone when `nu` is fixed,
#'     is 0 only in the limit `rho = -1`; that is the far bound of the
#'     family and not its null value, because the t copula at `rho = -1` is
#'     not the independence copula. So no row of a t copula is extended.
#'     This is a choice of the implementation; the intervals of the t
#'     copula were not scored by Monte Carlo;
#'   - a random-effect correlation `re_corr` that is the hyperbolic tangent
#'     of one parameter (the correlation of two outcomes, and for three
#'     outcomes those of the first outcome of the internal order
#'     `(A, B, P)` with the other two; `P` is the pivot of the vine): the
#'     null value 0 is the link value 0, and -1 and 1 are far bounds;
#'   - for a [panel_dyncop()] fit: the copula parameter of a t or Frank
#'     serial copula and of a Gaussian one with a constant link, `r1` under
#'     `split = "total"`, `B` of the score-driven recursion, and `r1` of the
#'     latent table when the copula parameter alone moves it. That `r1` is
#'     `w + (1 - w) * tanh(z)` with the share `w` fixed (by the user, or at
#'     0 when `sd_b` is at the boundary, where `r1` is the copula
#'     parameter itself). Its space is `[2 * w - 1, 1]`, and its null value
#'     `w` is taken at the link value 0, so that `T` can contain it; the
#'     two bounds are far bounds.
#' * `"delta"`: `D`; `"delta, truncated"`: `D` cut to the parameter space of
#'   the quantity, where one of its end points lay outside it (`[0, 1]` for a
#'   tail dependence coefficient and a variance share, `[-1, 1]` for a
#'   correlation and a tau, `[0, Inf)` for `rho_A/rho_W` and a variance; the
#'   cut changes the coverage of no value in the space). `rho_A/rho_W` is
#'   positive where it is reported and is not bounded by 1: it exceeds 1
#'   when the period dependence has the sign opposite to the persistent
#'   one. Used for the quantities that move with several
#'   estimated parameters or are not monotone in one: the third
#'   random-effect correlation of three outcomes (the pair of `B` and the
#'   pivot, which moves with the three correlation parameters), `rho_W`,
#'   `rho_A` and their ratio, the covariance decomposition, the
#'   unconditional tau and the `rho_eps` of the non-pivot pair of a vine
#'   (and the structural period copula of [panel_cfcop()]), the tail
#'   dependence and `rho_eps` of a t copula whose degrees of freedom are
#'   estimated, the measures of a [panel_dyncop()] fit with a covariate
#'   link, its `r2` and implied split, and `omega` and `A` of its recursion
#'   (estimated on their own scale). A parameter fixed by the user does not
#'   count, so that the tail dependence of a t copula with `nu` fixed is
#'   not a delta row, and neither is `r2` of a [panel_dyncop()] fit whose
#'   copula parameter is fixed and that estimates one of `log_sd_b`,
#'   `log_sigma` alone (above). `r2` is a delta row whenever the copula
#'   parameter is estimated, alone or not, because it is not monotone in it
#'   (it is even in `rho`). One exception to "does not count": the two
#'   measures of the non-pivot pair of a vine keep the delta method
#'   whatever is fixed (a documented exception).
#'   In general they are not monotone in a tree-1 parameter (for a Gaussian
#'   vine the correlation of that pair has an interior maximum in it). In
#'   two cases they are monotone functions of one estimated parameter and
#'   still get `D`, which can then leave the range that the fixed copulas
#'   allow. First, in the tree-2 parameter alone they are monotone, so this
#'   is the case when neither tree-1 copula has an estimated parameter
#'   (both fixed by the user, or both independence copulas). Their null
#'   value there, the value under conditional independence given the
#'   pivot, is not 0 in general and has no closed form outside the Gaussian
#'   and t types (where the correlation of the pair is then the product of
#'   the two tree-1 correlations). With independence copulas in tree 1 the
#'   unconditional tau is the tau of the tree-2 copula, whose own row
#'   follows the rule. Second, in a truncated vine (the tree-2 copula is
#'   the independence copula, `tree2 = "independence"`, or its parameter is
#'   fixed at independence) they are monotone in each tree-1 parameter, so
#'   this is the case when one tree-1 parameter is fixed by the user and
#'   the other is estimated. Their null value there is 0 (an outcome that
#'   is independent of the pivot is then independent of the third outcome),
#'   at the link value 0 or in the limit of the link scale of the estimated
#'   copula, as for its own rows. The same two cases exist for the
#'   structural period copula of a [panel_cfcop()] fit and the `rho_eps` of
#'   its pair of outcomes: both endogeneity links fixed by the user, and
#'   the period copula given the control at independence with one link
#'   fixed.
#' * `"constant"`: the quantity is constant over the interval, which is the
#'   point. This is a structural zero (independence copula, a tail without
#'   tail dependence), or a measure that does not move in double precision
#'   at the estimate and at the two mapped end points (for example a tau
#'   equal to 1). `NA`: no standard error (`se = FALSE`, a fixed quantity,
#'   a fit without a variance).
#'
#' The other values of `interval` report, for the rows that are
#' `"transformed"` or `"transformed U delta, one-sided"` under the default:
#' * `interval = "union"`: the two-sided union,
#'   `[max(L, min(T_lo, D_lo)), min(U, max(T_hi, D_hi))]`, for every such
#'   row, whatever its family. `ci.method` is `"transformed U delta"`, with
#'   `", truncated"` when an end point of `D` lay outside `[L, U]`, and
#'   with `", closed at independence"` as above. Here the parameter space
#'   of `sd_b` is `[0, Inf)`, that of a correlation and of tau and
#'   `rho_eps` of a Gaussian, t or Frank copula `[-1, 1]`, that of
#'   `theta` and tau of the gap-power link `[0, 1]`, and that of `r1` of
#'   the latent table the one given above (`[rho, 1]` with the copula
#'   parameter fixed, `[2 * w - 1, 1]` with the share fixed); that of `r2`
#'   with the copula parameter fixed is `[rho^2, 1]`.
#' * `interval = "closed"`: `T`, closed at independence.
#'   When the Wald test of tau = 0 of a Clayton or Gumbel copula, or of the
#'   Gaussian serial copula with the gap-power link, does not reject at
#'   level `level`, the transformed interval of every measure of that
#'   copula is extended to its independence value (0 for tau, the tail
#'   dependence and `rho_eps`; 0 or 1 for the Clayton or Gumbel parameter of
#'   a [panel_dyncop()] fit; 0 for `theta` of the gap-power link) and
#'   `ci.method` is `"transformed, closed at independence"`; when it
#'   rejects, `"transformed"`.
#' * `interval = "transformed"`: `T` alone, `ci.method` `"transformed"`.
#'   For a Clayton or Gumbel copula, and
#'   for the gap-power link, it never contains independence.
#'
#' The four are nested: in every row of every fit the interval of
#' `"transformed"` is inside that of `"closed"`, that one inside that of
#' `"onesided"`, and that one inside that of `"union"`.
#'
#' The intervals, like the standard errors, use the variance stored in the
#' fit, which is the one `vcov(fit)` and `summary(fit)` use by default.
#' "Covers when the link-scale interval of `summary()` covers" refers to
#' that default; another variance asked of `summary()` through `type` is
#' not used here.
#'
#' The columns `estimate` and `std.error` do not depend on `interval`; the
#' standard error is the delta-method one.
#'
#' Why the one-sided union (Monte Carlo study; coverage of 95% intervals
#' over the fits that report standard errors, `T = 3`). Neither `T` nor `D`
#' is adequate alone, and they fail in different places:
#' * Near the far bound, `D` is too short. Probit-probit, Clayton, tau 0.5,
#'   `N = 50`: `D` covered 0.90 for tau over the regular fits and 0.63 in
#'   the fits with the largest link-scale standard errors, `T` 0.96 and
#'   0.93. The one-sided union: 0.96 and 0.93, its upper end being that of
#'   `T`.
#' * Under weak dependence `T` covers less than `D` for tau, and this is
#'   systematic, not chance: the map from the link scale to tau is convex
#'   below tau = 1/2 for the Clayton copula, so the lower end point of `T`
#'   lies above that of `D`, and the fits kept as regular in a small panel
#'   err upwards. Clayton, tau 0.2: `T` 0.86, 0.92, 0.945 at `N` = 50, 100,
#'   150 against 0.91, 0.95, 0.97 for `D`; 16, 13 and 10 fits were covered
#'   by `D` alone and none by `T` alone. All of them are missed by `T` on
#'   the side of independence. The one-sided union: 0.91, 0.95, 0.97.
#' * At independence `T` of a Clayton or Gumbel copula covers tau = 0 in no
#'   fit (independent data, Gaussian and probit outcomes, `N = 500`; 70 and
#'   64 regular fits); `D`, the closed interval, the union and the
#'   one-sided union cover it in 0.94 and 0.92, one minus the rejection
#'   rate of the Wald test.
#' * Near independence the closed interval repairs the point tau = 0 only.
#'   For a true tau between 0 and about one standard error of its estimate,
#'   every fit whose test rejects has a lower end point of `T` above the
#'   truth. Two Gaussian outcomes, Clayton, tau 0.02, `N = 300`
#'   (172 regular fits of 400): `T` and the closed interval covered
#'   0.814, `D` 0.948, the one-sided union 0.948. For a [panel_cfcop()] fit
#'   with a Clayton link on exogenous data (`N = 200`; 167 regular fits of
#'   400) the one-sided union covers exogeneity in 0.928, as `D` and the
#'   closed interval.
#' * Against the two-sided union. For tau of a Clayton or Gumbel copula the
#'   one-sided union had the coverage of the union in every cell of the
#'   study, with no fit covered by one and not by the other: what the
#'   union gains over `T` it gains on the side of independence. On the far
#'   side the union costs: where `D` reaches beyond the far bound it ends
#'   exactly at that bound. With tau 0.5 at `N = 50` the union of tau ended
#'   at 1 in 14% of the fits, that of `rho_eps` in 47% and that of the
#'   lower tail dependence in 58%. The one-sided union ends at the far
#'   bound only where `T` does (in these cells in no fit for tau and the
#'   tail dependence; for `rho_eps` in 0.2% to 2.7% of the fits, where its
#'   numerical grid is clamped at 1).
#' * Length. The one-sided union is never longer than the union and never
#'   shorter than the closed interval. In median it is 0% to 11% shorter
#'   than the union away from independence and 0% to 14% longer than `T`
#'   (9% to 12% for tau at tau 0.2, 2% to 6% at tau 0.5); at and near
#'   independence it is the interval of the union, 1.7 times as long as
#'   `D` at independence, because its upper end is that of `T`.
#'
#' Limits (from the same Monte Carlo study):
#' * The one-sided union is not an exact interval. It contains `T`, so it
#'   covers whenever `T` does, and it covers a value between the null
#'   value and `T` whenever `D` does. Where both fail it fails: with a
#'   Gaussian copula fitted to Clayton data at tau 0.5 it covers tau in
#'   0.575.
#' * Where it covers less than the two-sided union. The lower tail
#'   dependence at tau 0.5 (0 to 7 fits per cell of 200 to 500; coverage
#'   0.95 to 0.975, that of `T`), `rho_eps` at tau 0.5 and `N = 150` (1 or 2
#'   fits), and the families that keep `T`: for Frank fits at tau 0.5 `T`
#'   covered 0.967, 0.946, 0.975 and 0.935 at `N` = 50 to 200 where the
#'   union covered 0.986, 0.966, 0.980 and 0.955; all these fits have the
#'   truth above the upper end of `T`. `interval = "union"` gives that
#'   interval.
#' * What was scored. The study scored tau, the lower tail dependence and
#'   `rho_eps` of Clayton, Gumbel, Gaussian and Frank fits at the 95% level.
#'   The rows of a t copula, `sd_b`, `re_corr` and the rows of
#'   [panel_dyncop()] follow the same rule without a Monte Carlo of their
#'   own.
#' * Coverage of independence. The Wald test of tau = 0 is not exact at the
#'   boundary, and its size among the fits that report an interval is above
#'   the level by construction. The regularity rule R3c discards the fits
#'   whose link-scale standard error exceeds its bound (3 by default), and
#'   under independence none of these would reject. For the Clayton copula
#'   the size among the fits kept is `(1 - pnorm(z)) / (1 - pnorm(1/3))`
#'   asymptotically, 0.068 at the 5% level. The study gave 0.057 (Clayton)
#'   and 0.078 (Gumbel), and 0.072 for a Clayton link of [panel_cfcop()].
#'   So the coverage of independence is about 0.93 at the 95% level by
#'   design, not 0.95 up to simulation noise; this holds for `D`, for the
#'   closed interval, for the union and for the one-sided union alike.
#' * Gumbel. The Fisher information of the Gumbel parameter is infinite at
#'   independence, so the Wald ratio has no standard null distribution
#'   there. The Clayton family is regular at independence.
#' * `sd_b`. An interval of `sd_b` that ends at 0 says that its delta end
#'   point reached 0. It is not a test of "no random effect", whose null
#'   value is on the boundary of the parameter space.
#' * Fits without an interval. At independence about two thirds of the
#'   Clayton and Gumbel fits are not regular and report no standard error
#'   and no interval (65% and 68% in the study; 58% of the
#'   [panel_cfcop()] fits with a Clayton link). The figures above are over
#'   the other third.
#' * `interval = "closed"` near independence. Its asymptotic coverage falls
#'   to 0.86 at the 95% level (0.835 among the fits R3c keeps) where the
#'   true parameter is 0.72 of its standard error; `D`, and so the union
#'   and the one-sided union, keep 0.96 there. The closure cannot change
#'   the coverage of a true `|tau|` of `1 / (1 + exp(2))` = 0.119 or more,
#'   for both families, at any level and any `N`, so the cells of the study
#'   at tau 0.2 and 0.5 could not show a change; the one-sided union does
#'   change them.
#'
#' @param fit A `panelai_mcopula` fit, or a Model C fit ([panel_dyncop()]): the
#'   latent serial copula (tau, tail dependence) and, for latent-normal
#'   margins with a Gaussian serial copula and a constant link (no
#'   gap-power or covariate link, no score-driven recursion), the latent
#'   table: `r1`, `r2` and the heterogeneity share. Only then are the
#'   lag-one and lag-two correlations of the composite error
#'   `w + (1 - w) * rho` and `w + (1 - w) * rho^2`, with `w` the share and
#'   `rho` the correlation of the copula; for another family or link the
#'   table is not reported. Or a Model D fit ([panel_cfcop()]).
#' @param se Logical: compute standard errors and confidence intervals.
#' @param covariance Logical: add the outcome-scale covariance
#'   decomposition.
#' @param nq,nq_se Gauss-Hermite nodes per dimension for the covariance
#'   decomposition and for the gradient of its standard errors.
#' @param ... Model C only: `implied_split = TRUE` adds the split
#'   `(sigma_b^2, rho)` implied by `(r1, r2)` under `split = "total"`; it
#'   must be named in full and be `TRUE` or `FALSE`. Any other argument that
#'   ends up here is an error for the three models, so that a misspelt or
#'   positional `level` is not dropped.
#' @param level Confidence level of the intervals (default 0.95). It comes
#'   after `...` and must be named in full.
#' @param interval What is reported for a quantity that is a monotone
#'   function of one estimated parameter: `"onesided"` (default; the
#'   transformed interval, extended towards independence, or towards 0 for
#'   `sd_b`, by the delta end point on that side only, where that value is
#'   a bound that the link scale reaches only in the limit; otherwise the
#'   transformed interval), `"union"` (the union of the transformed and the
#'   delta interval, cut to the parameter space), `"closed"` (the
#'   transformed interval, closed at independence for a Clayton or Gumbel
#'   copula) or `"transformed"` (the transformed interval). See the section
#'   "Confidence intervals". It must be named in full.
#' @return A data frame with columns `measure`, `pair`, `estimate`,
#'   `std.error`, `conf.low`, `conf.high` and `ci.method` (section
#'   "Confidence intervals"); the attribute `level` holds the confidence
#'   level and the attribute `ci_note` a one-line description of the methods.
#'   For a Model C fit, a list of such tables (first column `quantity`) with
#'   the same two attributes and the class `panelai_dependence`, whose print
#'   method shows the tables without the attributes.
#' @seealso [ape()], [joint_prob()]
#' @examples
#' d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "probit"),
#'                        copula = "clayton", seed = 5)
#' fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
#'                      margins = c("gaussian", "probit"), copula = "clayton",
#'                      n_starts = c(margin = 1, dep = 1))
#' dependence(fit)
#' @export
dependence <- function(fit, se = TRUE, covariance = TRUE, nq = NULL, nq_se = NULL, ...,
                       level = 0.95,
                       interval = c("onesided", "union", "closed", "transformed")) {
  zq <- .mcop_ci_level(level)
  interval <- .mcop_ci_interval(interval)
  if (inherits(fit, "panelai_dyncopula"))  # Model C (R/dyncop_estimands.R)
    return(.dyncop_dependence(fit, implied_split = .dyncop_dots(...), se = se, level = level,
                              interval = interval))
  .mcop_no_dots(...)
  if (inherits(fit, "panelai_cfcopula")) return(.cfcop_dependence(fit, se, level, interval))
  .mcop_check_fit(fit)
  K <- fit$K
  lay <- fit$layout
  yn <- fit$ynames
  jm <- fit$mcop
  items <- list()
  # mono, range: the measure is a monotone function of the
  # parameter of one pair copula, with parameter space `range`; its interval is
  # the transformed link-scale interval when one free parameter moves it
  # cand: the parameters of that pair copula (and nu of a t copula), used when
  # the measure underflows at the estimate (.mcop_dep_ci())
  # grp (interval options "closed", "union", "onesided"): the label of the pair copula of
  # the measure when that copula is a Clayton or Gumbel copula, whose intervals
  # are closed at independence (.mcop_ci_close(), .mcop_ci_close_union()); NA
  # otherwise
  # space ("union" and "onesided"): the parameter space of the measure, to
  # which the union and the one-sided union are cut; `range` when not given
  # side ("onesided", the default): -1 or 1 when the null value of the
  # measure is the lower or the upper bound of `space` and the link scale
  # reaches it only in the limit; 0 otherwise (the rule and the list of rows
  # are stated at .mcop_ci_onesided())
  add <- function(measure, pair, f, idx, const = FALSE, fixed = FALSE, mono = FALSE,
                  range = c(-Inf, Inf), cand = integer(0), grp = NA_character_,
                  space = range, side = 0L) {
    items[[length(items) + 1L]] <<- list(measure = measure, pair = pair, f = f, idx = idx,
                                         const = const, fixed = fixed, mono = mono,
                                         range = range, cand = cand, grp = grp, space = space,
                                         side = side)
  }
  # random effects at the boundary (sd_b fixed at 0): their
  # standard deviation and correlations are fixed (standard error NA)
  sd0 <- .mcop_parts(fit$par, fit)$sd_b == 0 & fit$re != "none" &
    vapply(seq_len(K), function(k) any(lay$k %in% k & lay$type == "log_sd_b"), NA)
  # structural zeros (independence pair copula): estimate 0, standard error 0
  add0 <- function(measure, pair) add(measure, pair, function(p) 0, integer(0), const = TRUE)
  ire <- which(lay$block %in% c("sd_b", "re"))
  # local() gives every closure its own copy of the loop variables
  for (k in seq_len(K)) if (any(lay$k %in% k & lay$type == "log_sd_b")) local({
    kk <- k
    js <- which(lay$k %in% kk & lay$type == "log_sd_b")
    # sd_b = exp(log_sd_b): monotone in its one parameter;
    # its null value 0 is the lower bound, at log_sd_b -> -Inf (side -1)
    add("sd_b", yn[kk], function(p) .mcop_parts(p, fit)$sd_b[kk], js,
        fixed = !any(fit$free[js]), mono = TRUE, range = c(0, Inf), side = -1L)
  })
  if (K >= 2L && any(lay$type == "re_z")) {
    # A correlation that is tanh of one
    # parameter gets the transformed interval when that parameter is free.
    # The standard deviations cancel exactly, so the gradient is taken in the
    # correlation parameters alone.
    # * Two outcomes: R_12 = tanh(z_12).
    # * Three outcomes, internal order (A, B, P) of the Cholesky factor of R_b
    #   R_AB = tanh(z_AB) and R_AP = tanh(z_AP), one parameter
    #   each. R_BP = R_AB R_AP + p sqrt((1 - R_AB^2)(1 - R_AP^2)) with
    #   p = tanh(z_BP.A) moves with the three and is not monotone in z_AB or
    #   z_AP alone: delta method. When neither z_AB nor z_AP is estimated it
    #   is an increasing function of z_BP.A alone (tanh(z_BP.A) when both are
    #   0) and is declared monotone.
    # This is also the rule of a Model D fit, whose internal object has three
    # random effects, the one of the control and its correlations being fixed.
    irz <- which(lay$type == "re_z")
    rz_of <- function(pr) which(lay$type == "re_z" & lay$pair %in% pr)
    for (a in 1:(K - 1L)) for (b in (a + 1L):K) local({
      aa <- a
      bb <- b
      idx <- irz
      mono <- TRUE
      if (K == 3L) {
        o <- jm$order
        sab <- sort(c(aa, bb))
        if (identical(sab, sort(c(o[["A"]], o[["B"]])))) {
          idx <- rz_of("AB")
        } else if (identical(sab, sort(c(o[["A"]], o[["P"]])))) {
          idx <- rz_of("AP")
        } else {
          idx <- ire
          mono <- !any(fit$free[rz_of(c("AB", "AP"))])
        }
      }
      add("re_corr", paste0(yn[aa], "-", yn[bb]), function(p) {
        S <- .mcop_parts(p, fit)$Sigma_b
        den <- sqrt(S[aa, aa] * S[bb, bb])
        if (den > 0) S[aa, bb] / den else 0
      }, idx, fixed = sd0[aa] || sd0[bb], mono = mono, range = c(-1, 1))
    })
  }
  icop <- which(lay$block == "cop")
  pairs <- list()
  # parameters of one pair copula: its own parameter and nu of a t copula
  pcand <- function(tr) which(lay$block == "cop" & (lay$pair %in% tr | lay$type == "log_nu_m2"))
  if (K == 2L) pairs <- list(list(get = function(pp) pp$cop, label = paste0(yn[1L], "-", yn[2L]),
                                  cand = pcand("12")))
  if (K == 3L) {
    o <- jm$order
    pairs <- list(list(get = function(pp) pp$vine$c12, label = paste0(yn[o[["A"]]], "-", yn[o[["P"]]]),
                       cand = pcand("tree1a")),
                  list(get = function(pp) pp$vine$c23, label = paste0(yn[o[["P"]]], "-", yn[o[["B"]]]),
                       cand = pcand("tree1b")),
                  list(get = function(pp) pp$vine$c13,
                       label = paste0(yn[o[["A"]]], "-", yn[o[["B"]]], " | ", yn[o[["P"]]]),
                       cand = pcand("tree2")))
  }
  # pair copulas whose independence point is on the boundary of the link scale
  pp0 <- .mcop_parts(fit$par, fit)
  for (i in seq_along(pairs)) {
    cpi <- pairs[[i]]$get(pp0)
    pairs[[i]]$grp <- if (cpi$family %in% .mcop_indep_boundary) pairs[[i]]$label else NA_character_
    # parameter space of tau and rho_eps of this pair copula ("union"),
    # and the side of their null value and of that of the tail dependence
    # ("onesided")
    pairs[[i]]$space <- .mcop_tau_space(cpi$family, cpi$rotation)
    pairs[[i]]$side <- .mcop_null_side(cpi$family, cpi$rotation, "tau")
    pairs[[i]]$side_tail <- .mcop_null_side(cpi$family, cpi$rotation, "tail")
  }
  for (pr in pairs) local({
    gp <- pr$get
    lab <- pr$label
    pc <- pr$cand
    gr <- pr$grp
    sp <- pr$space
    sid <- pr$side
    sidt <- pr$side_tail
    cp0 <- gp(.mcop_parts(fit$par, fit))
    if (cp0$family != "independence") {
      # monotone in the parameter of the pair copula (every family is ordered
      # in concordance by its parameter; for the t copula at given nu)
      add("tau", lab, function(p) .mcop_tau(gp(.mcop_parts(p, fit))), icop,
          mono = TRUE, range = c(-1, 1), cand = pc, grp = gr, space = sp, side = sid)
      add("lambda_L", lab, function(p) .mcop_taildep(gp(.mcop_parts(p, fit)))[[1L]], icop,
          mono = TRUE, range = c(0, 1), cand = pc, grp = gr, side = sidt)
      add("lambda_U", lab, function(p) .mcop_taildep(gp(.mcop_parts(p, fit)))[[2L]], icop,
          mono = TRUE, range = c(0, 1), cand = pc, grp = gr, side = sidt)
    } else {
      for (m in c("tau", "lambda_L", "lambda_U")) add0(m, lab)
    }
  })
  if (K == 3L) {
    o <- jm$order
    lab <- paste0(yn[o[["A"]]], "-", yn[o[["B"]]])
    if (jm$copula$type %in% c("gaussian", "t")) {
      add("tau_unconditional", lab, function(p) {
        R <- .mcop_cop_corr(.mcop_parts(p, fit), jm)
        (2 / pi) * asin(R[o[["A"]], o[["B"]]])
      }, icop, space = c(-1, 1))
    } else if (!all(vapply(.mcop_parts(fit$par, fit)$vine, function(cp)
      cp$family == "independence", NA))) {
      add("tau_unconditional", lab, function(p) .mcop_tau_AB(.mcop_parts(p, fit)$vine), icop,
          space = c(-1, 1))
    } else {
      add0("tau_unconditional", lab)
    }
  }
  # rho_eps, rho_W, rho_A for latent-normal margins
  if (K >= 2L) for (a in 1:(K - 1L)) for (b in (a + 1L):K) local({
    if (!all(fit$margins[c(a, b)] %in% .mcop_latent_normal)) return(invisible())
    aa <- a
    bb <- b
    reps <- function(p) {
      pp <- .mcop_parts(p, fit)
      if (K == 2L) {
        cp <- pp$cop
        if (cp$family == "independence") return(0)
        if (cp$family == "gaussian") return(cp$par)
        return(.mcop_rho_eps(.mcop_pairC(cp)))
      }
      o <- jm$order
      if (jm$copula$type %in% c("gaussian", "independence") ||
          (jm$copula$type == "mixed" && all(vapply(pp$vine, function(cp)
            cp$family %in% c("gaussian", "independence"), NA))))
        return(.mcop_cop_corr(pp, jm)[aa, bb])
      sab <- sort(c(aa, bb))
      if (identical(sab, sort(c(o[["A"]], o[["P"]])))) {
        cp <- pp$vine$c12
        if (cp$family == "gaussian") return(cp$par)
        if (cp$family == "independence") return(0)
        return(.mcop_rho_eps(.mcop_pairC(cp)))
      }
      if (identical(sab, sort(c(o[["P"]], o[["B"]])))) {
        cp <- pp$vine$c23
        if (cp$family == "gaussian") return(cp$par)
        if (cp$family == "independence") return(0)
        return(.mcop_rho_eps(.mcop_pairC(cp)))
      }
      # The (A, B) pair of a non-elliptical vine uses a
      # 64 x 64 Hoeffding grid with the inner integral over the pivot on
      # panels of width 0.5 (the 128 x 128 grid with the inner integral is
      # several times slower); a t vine's (A, B) margin is the bivariate t.
      if (jm$copula$type == "t") {
        R <- .mcop_cop_corr(pp, jm)
        cp <- list(family = "t", rotation = 0, par = R[o[["A"]], o[["B"]]], nu = pp$vine$c12$nu)
        return(.mcop_rho_eps(.mcop_pairC(cp)))
      }
      .mcop_rho_eps(.mcop_vineC_AB(pp$vine), n = 64L)
    }
    lab <- paste0(yn[a], "-", yn[b])
    sig <- function(pp, k) if (fit$margins[k] %in% c("gaussian", "tobit")) pp$sigma[k] else 1
    rw <- function(p) {
      pp <- .mcop_parts(p, fit)
      S <- pp$Sigma_b
      sa <- sqrt(sig(pp, aa)^2 + S[aa, aa])
      sb <- sqrt(sig(pp, bb)^2 + S[bb, bb])
      c((S[aa, bb] + sig(pp, aa) * sig(pp, bb) * reps(p)) / (sa * sb), S[aa, bb] / (sa * sb))
    }
    idx_ab <- which(lay$k %in% c(a, b) & lay$type %in% c("log_sigma", "log_sd_b") |
                      lay$block %in% c("re", "cop"))
    # rho_eps of a pair copula is monotone in its parameter. The
    # non-pivot pair (A, B) of a vine moves with three parameters and is not
    # monotone in a tree-1 parameter alone (for a Gaussian vine R_AB has an
    # interior maximum in r_AP), so it is not declared monotone and keeps the
    # delta method also when two of the three are fixed.
    # A KNOWN EXCEPTION to the rule (kept as a documented exception, the
    # rule is not extended to these rows). It has two configurations, in
    # which rho_eps and tau_unconditional of that pair ARE monotone functions
    # of one free parameter and still get the delta interval:
    # (1) in the tree-2 parameter alone they are monotone (the family of the
    # conditional copula is ordered in concordance by its parameter, and
    # C_AB(u, v) = int C_AB|P(h(u | w), h(v | w)) dw inherits the order;
    # checked numerically). So when no
    # tree-1 parameter is free (both fixed by the user, or independence
    # copulas in tree 1) they are functions of one free parameter. Their null
    # value would be the value under conditional independence given the
    # pivot, which is not 0 in general (it is 0 with independence in tree 1,
    # where tau_unconditional is the tau of the tree-2 copula) and has no
    # closed form outside the Gaussian and t vines (there R_AB = r_AP r_PB);
    # (2) in a truncated vine (the
    # tree-2 copula is the independence copula, tree2 = "independence", or
    # its parameter is fixed at independence) C_AB(u, v) = int h_A|P(u | w)
    # h_B|P(v | w) dw, and the two measures are monotone in each tree-1
    # parameter (for a Gaussian vine R_AB = r_AP r_PB). So with one tree-1
    # parameter fixed by the user and the other free they are functions of
    # one free parameter. Their null value would be 0 (A independent of P,
    # and of B given P, is independent of B), at the link value 0 (Gaussian,
    # Frank) or in the limit of the link scale (Clayton, Gumbel) of the free
    # copula. The interior maximum above needs a tree-2 copula that is not
    # the independence copula
    nonpivot <- K == 3L && identical(sort(c(aa, bb)),
                                     sort(c(jm$order[["A"]], jm$order[["B"]])))
    # the pair copula of this rho_eps (interval rule): the copula of K = 2,
    # or the tree-1 copula of the pair; none for the non-pivot pair
    sab <- sort(c(aa, bb))
    ipr <- if (K == 2L) 1L else
      if (identical(sab, sort(c(jm$order[["A"]], jm$order[["P"]])))) 1L else
        if (identical(sab, sort(c(jm$order[["P"]], jm$order[["B"]])))) 2L else NA_integer_
    rgrp <- if (is.na(ipr)) NA_character_ else pairs[[ipr]]$grp
    add("rho_eps", lab, reps, icop, mono = !nonpivot, range = c(-1, 1),
        cand = if (K == 2L) pcand("12") else integer(0), grp = rgrp,
        space = if (is.na(ipr)) c(-1, 1) else pairs[[ipr]]$space,
        side = if (is.na(ipr)) 0L else pairs[[ipr]]$side)
    # the delta intervals of these rows are cut
    # to their parameter spaces, [-1, 1] for the two correlations and
    # [0, Inf) for their ratio. The ratio is reported when the two have the
    # same sign and is then positive; it is not bounded by 1: it exceeds 1
    # when the period dependence has the sign opposite to the persistent one
    # (rho_W is then smaller in absolute value than rho_A).
    add("rho_W", lab, function(p) rw(p)[1L], idx_ab, space = c(-1, 1))
    add("rho_A", lab, function(p) rw(p)[2L], idx_ab, space = c(-1, 1))
    v0 <- rw(fit$par)
    if (sign(v0[1L]) == sign(v0[2L]) && v0[1L] != 0)
      add("rho_A/rho_W", lab, function(p) {
        r <- rw(p)
        r[2L] / r[1L]
      }, idx_ab, space = c(0, Inf))
  })
  V <- fit$vcov
  res <- lapply(items, function(it) {
    est <- it$f(fit$par)
    s <- NA_real_
    ci <- list(ci = c(NA_real_, NA_real_), method = NA_character_)
    if (se && isTRUE(it$const)) {
      s <- 0
      ci <- list(ci = c(est, est), method = "constant")
    } else if (se && !isTRUE(it$fixed)) {
      G <- .mcop_numjac(function(p) it$f(p), fit$par, idx = it$idx, h = 1e-5,
                        scale = fit$scale)
      s <- sqrt(max(drop(G %*% V %*% t(G)), 0))
      # a quantity that varies with fixed parameters only (e.g. a random-effect
      # correlation fixed at 0 by a weak-random-effect refit) has no standard
      # error, as in summary(); quantities that are identically 0 (tail
      # dependence of a Gaussian copula, an independence pair) keep SE 0
      # (relative tolerance: central differences leave noise of about 1e-13 on
      # the free coordinates)
      if (.mcop_fixed_only(G, fit$free)) s <- NA_real_
      # transformed interval for a monotone function of
      # one free parameter (with its one-sided or two-sided union with the
      # delta interval, by `interval`), delta method otherwise
      ci <- .mcop_dep_ci(it$f, fit$par, est, s, G, V, fit$free, zq, mono = it$mono,
                         range = it$range, cand = it$cand, union = interval == "union",
                         space = it$space,
                         side = if (interval == "onesided") it$side else 0L)
    }
    data.frame(measure = it$measure, pair = it$pair, estimate = est, std.error = s,
               conf.low = ci$ci[1L], conf.high = ci$ci[2L], ci.method = ci$method,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, res)
  # `interval = "closed"`: the transformed
  # intervals of a Clayton or Gumbel pair copula are closed at independence
  # when the Wald test of tau = 0 of that copula does not reject
  # `interval = "onesided"` (default) and "union":
  # the interval of tau needs no closure; the tail dependence and rho_eps
  # follow it (.mcop_ci_close_union()). `interval = "transformed"`: no closure
  grp <- vapply(items, function(it) it$grp, "")
  if (interval != "transformed") for (g in unique(grp[!is.na(grp)])) {
    rows <- which(grp == g)
    itau <- rows[out$measure[rows] == "tau"]
    out <- if (interval == "closed") .mcop_ci_close(out, itau, rows, rep(0, length(rows)), zq) else
      .mcop_ci_close_union(out, itau, rows, rep(0, length(rows)))
  }
  # outcome-scale covariance decomposition
  if (covariance && K >= 2L) {
    rows <- .mcop_rows(fit)
    nq <- .mcop_nq_pred(fit, nq)
    if (is.null(nq_se)) nq_se <- if (K <= 2L) 15L else 7L
    cache <- new.env(parent = emptyenv())
    for (a in 1:(K - 1L)) for (b in (a + 1L):K) {
      gfun <- function(p, nqq) .mcop_cov_rows(p, fit, a, b, rows, nqq, cache)
      est <- colMeans(gfun(fit$par, nq))
      sev <- rep(NA_real_, 3L)
      if (se) {
        idx <- which(lay$k %in% c(a, b) | lay$block %in% c("re", "cop"))
        sev <- .mcop_estimand_var(fit, function(p) gfun(p, nq_se), rows, idx)$se
        # the persistent covariance has no standard error when the random-effect
        # covariance of the pair is fixed, not estimated: a correlation fixed by
        # the user or by the boundary or weak-random-effect refits, or a random
        # effect removed at the boundary; a structural zero
        # (re = "diagonal") keeps its standard error
        if (fit$re == "correlated" && any(!fit$free)) {
          sab <- function(p) .mcop_parts(p, fit)$Sigma_b[a, b]
          Gs <- .mcop_numjac(sab, fit$par, h = 1e-5, scale = fit$scale)
          sdn <- paste0(yn[c(a, b)], ":log_sd_b")
          removed <- any(sdn %in% names(fit$par) & !is.finite(fit$par[sdn]))
          if (.mcop_fixed_only(Gs, fit$free) || removed) sev[1L] <- NA_real_
        }
      }
      # averages over rows that move with every parameter: delta method
      sev <- unname(sev)
      out <- rbind(out, data.frame(measure = c("cov_persistent", "cov_period", "cov_total"),
                                   pair = paste0(yn[a], "-", yn[b]), estimate = unname(est),
                                   std.error = sev, conf.low = unname(est) - zq * sev,
                                   conf.high = unname(est) + zq * sev,
                                   ci.method = ifelse(is.finite(sev), "delta", NA_character_),
                                   stringsAsFactors = FALSE))
    }
  }
  rownames(out) <- NULL
  attr(out, "level") <- level
  attr(out, "ci_note") <- .mcop_ci_note_of(interval)
  if (any(fit$margins != "gaussian") && K >= 2L)
    attr(out, "note") <- paste0("tau and tail dependence describe the latent copula; ",
                                "they are not the Kendall's tau of the observed outcomes")
  out
}

#' @rdname dependence
#' @param x The result of `dependence()` for a Model C fit (a list of tables
#'   of class `panelai_dependence`).
#' @param digits Significant digits.
#' @export
print.panelai_dependence <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  # the tables and their notes, then one line on the
  # intervals; the attributes `level` and `ci_note` stay on the object
  for (nm in names(x)) {
    cat("$", nm, "\n", sep = "")
    print(x[[nm]], digits = digits, ...)
    nt <- attr(x[[nm]], "note")
    if (!is.null(nt)) cat("Note: ", nt, "\n", sep = "")
    cat("\n")
  }
  lv <- attr(x, "level")
  if (!is.null(lv))
    cat("Confidence level ", format(lv), "; for `ci.method` see ?dependence and ",
        "attr(, \"ci_note\").\n", sep = "")
  invisible(x)
}

# ---- refits: quad_check() and profile_nu() ----------------------------------------

# One optimisation run from the fit's estimate with a modified model and
# free set; IFM fits keep the margins at the step-1 values (the run is over
# the dependence parameters) unless `margins = TRUE`.
.mcop_refit_run <- function(fit, jm, fixed_int = NULL, margins = FALSE) {
  lay <- jm$layout
  psi <- fit$par_internal
  free <- fit$free
  if (fit$method == "ifm" && !margins) free <- free & lay$block %in% c("re", "cop")
  if (length(fixed_int)) {
    psi[names(fixed_int)] <- fixed_int
    free[names(fixed_int)] <- FALSE
  }
  r <- .mcop_run(jm, psi, free, fit$control, label = "refit")
  r$reg <- .mcop_reg_of(r, jm, free, fit$control)
  r
}

#' Quadrature check (Models B and C)
#'
#' For a [panel_mcopula()] fit: refits the model from its estimate with `nq`
#' quadrature nodes per dimension and reports the change of every
#' estimate in units of its standard error. For IFM fits each margin and the
#' dependence stage are refitted.
#'
#' For a [panel_dyncop()] fit the default is a check without a refit: the
#' log-likelihood at the estimate is computed again with `nq` nodes (the
#' check that the fit itself makes with `2 nq + 1` nodes and reports in
#' `fit$quad` and in a warning), and the result is a data frame with one row
#' for the nodes of the fit and one for `nq`. `refit = TRUE` runs the
#' optimiser once from the estimate with `nq` nodes and returns the table
#' described under Value, as for [panel_mcopula()]; it takes about as long
#' as one start of the fit.
#'
#' Memory: the margins of every node and period of one entity are held at
#' once, about `nq^D * Ti * K` margin objects with their derivatives; for
#' `K = 3` and `Ti = 10` this is about 120 MB at `nq = 15` and 330 MB at
#' `nq = 21`, so very large `nq` should be avoided with three outcomes.
#'
#' @param fit A `panelai_mcopula` fit, or a Model C fit ([panel_dyncop()]).
#' @param nq Nodes per dimension (default `2 nq + 1`).
#' @param refit Model C only: `FALSE` (default) evaluates the log-likelihood
#'   at the estimate with `nq` nodes; `TRUE` refits. A [panel_mcopula()] fit
#'   is always refitted (`refit` must be `NULL` or `TRUE`).
#' @return With a refit (every [panel_mcopula()] fit; a [panel_dyncop()] fit
#'   with `refit = TRUE`): a data frame with the columns `parameter`,
#'   `estimate`, `refit` and `change_se` (the change in standard errors of
#'   the fit), with the attributes `max_change` (the largest absolute change
#'   among the free parameters; `NA`, with a message, when the fit has no
#'   standard errors) and `nq` (for a [panel_dyncop()] fit also `loglik`, the
#'   two log-likelihoods). Without a refit (a [panel_dyncop()] fit, default):
#'   a data frame with two rows and the columns `nq`, `loglik` and `delta`
#'   (the log-likelihood with `nq` nodes less that of the fit), and no
#'   attribute `max_change`.
#' @examples
#' \donttest{
#' d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "poisson"),
#'                        seed = 6)
#' fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
#'                      margins = c("gaussian", "poisson"),
#'                      n_starts = c(margin = 1, dep = 1))
#' quad_check(fit, nq = 9)
#' }
#' @export
quad_check <- function(fit, nq = NULL, refit = NULL) {
  if (!is.null(refit) && (!is.logical(refit) || length(refit) != 1L || is.na(refit)))
    stop("`refit` must be NULL, TRUE or FALSE.", call. = FALSE)
  if (inherits(fit, "panelai_dyncopula"))  # Model C (R/dyncop_estimands.R)
    return(.dyncop_quad_check_fit(fit, nq, isTRUE(refit)))
  if (isFALSE(refit))
    stop("`refit = FALSE` is available for a Model C fit (panel_dyncop()) only; a ",
         "panel_mcopula() fit is always refitted.", call. = FALSE)
  .mcop_check_fit(fit)
  jm <- fit$mcop
  if (is.null(nq)) nq <- 2L * jm$nq + 1L
  jm$nq <- as.integer(nq)
  lay <- jm$layout
  psi <- fit$par_internal
  if (fit$method == "ifm" && fit$K > 1L) {
    for (k in seq_len(fit$K)) {
      jk <- which(lay$k %in% k & fit$free)
      if (!length(jk)) next
      fr <- rep(FALSE, nrow(lay))
      fr[jk] <- TRUE
      # the univariate likelihood of outcome k with nq nodes
      um <- .mcop_model(jm$Y[, k, drop = FALSE], list(jm$W[[k]]), jm$g, jm$margins[k],
                        re = if (jm$re == "none") "none" else "correlated", nq = nq,
                        adaptive = jm$adaptive, pivot_rule = jm$pivot_rule, J = jm$J[k])
      st <- psi[um$layout$name]
      r <- .mcop_run(um, st, fit$free[um$layout$name], fit$control, label = "refit")
      psi[um$layout$name] <- r$par
    }
    free <- fit$free & lay$block %in% c("re", "cop")
  } else free <- fit$free
  r <- .mcop_run(jm, psi, free, fit$control, label = "refit")
  new <- r$par / fit$scale
  se <- sqrt(pmax(diag(fit$vcov), 0))
  ch <- (new - fit$par) / se
  out <- data.frame(parameter = names(fit$par), estimate = unname(fit$par),
                    refit = unname(new), change_se = unname(ch), stringsAsFactors = FALSE)
  # an irregular fit has no standard errors
  chf <- ch[fit$free]
  if (!any(is.finite(chf))) {
    message("quad_check(): the fit has no standard errors (irregular fit), so the change ",
            "cannot be expressed in standard errors; compare `estimate` and `refit`.")
    attr(out, "max_change") <- NA_real_
  } else attr(out, "max_change") <- max(abs(chf[is.finite(chf)]))
  attr(out, "nq") <- nq
  out
}

#' Profile likelihood of the t-copula degrees of freedom (Model B)
#'
#' For a [panel_mcopula()] fit with a t copula, refits the other
#' parameters (for IFM fits the dependence parameters) with `nu` fixed at
#' each value of `grid` and returns the profile log-likelihood and the
#' likelihood-ratio confidence set `{nu: 2 (max - loglik(nu)) <=
#' qchisq(level, 1)}`. No Wald interval is reported
#' for `nu` because it is weakly identified.
#'
#' @param fit A `panelai_mcopula` fit with a t copula.
#' @param grid Values of `nu` (greater than 2).
#' @param level Confidence level.
#' @return A data frame with columns `nu`, `loglik`, `lr`, `in_set`, of
#'   class `mcop_profile`, with attributes `set` (range of the grid values
#'   in the set) and `loglik_max`.
#' @examples
#' \donttest{
#' d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "gaussian"),
#'                        copula = "t", seed = 7)
#' fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
#'                      margins = c("gaussian", "gaussian"), copula = "t",
#'                      n_starts = c(margin = 1, dep = 1))
#' profile_nu(fit, grid = c(3, 5, 10, 30))
#' }
#' @export
profile_nu <- function(fit, grid = c(2.5, 3, 4, 6, 8, 12, 20, 50, 100), level = 0.95) {
  .mcop_check_fit(fit)
  lay <- fit$layout
  if (!any(lay$type == "log_nu_m2"))
    stop("The fit has no t copula.", call. = FALSE)
  if (any(grid <= 2)) stop("`grid` values must exceed 2.", call. = FALSE)
  ll <- vapply(grid, function(nu) {
    r <- .mcop_refit_run(fit, fit$mcop, c(`cop:log_nu_m2` = log(nu - 2)))
    r$loglik
  }, 0)
  lmax <- max(c(ll, if (fit$free[["cop:log_nu_m2"]]) fit$loglik), na.rm = TRUE)
  lr <- 2 * (lmax - ll)
  ins <- lr <= stats::qchisq(level, 1)
  out <- data.frame(nu = grid, loglik = ll, lr = lr, in_set = ins)
  attr(out, "set") <- if (any(ins)) range(grid[ins]) else c(NA_real_, NA_real_)
  attr(out, "loglik_max") <- lmax
  attr(out, "level") <- level
  class(out) <- c("mcop_profile", "data.frame")
  out
}

#' @export
print.mcop_profile <- function(x, ...) {
  cat("Profile log-likelihood of nu (", format(100 * attr(x, "level")),
      "% likelihood-ratio set):\n", sep = "")
  print(as.data.frame(unclass(x))[, c("nu", "loglik", "lr", "in_set")], row.names = FALSE)
  s <- attr(x, "set")
  cat("Set over the grid: [", format(s[1L]), ", ", format(s[2L]), "]\n", sep = "")
  invisible(x)
}
