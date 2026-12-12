# ---------------------------------------------------------------------------
# Model C estimands: asd(), persistence(),
# transition(), and the Model C methods of ape(), dependence() and
# quad_check(). Standard errors by the delta method with numerical
# derivatives on the internal scale; population = TRUE adds
# the sampling variation of the regressors (influence-function variance).
# ---------------------------------------------------------------------------

# Fixed part of the index of every modelled row (internal parameters).
.dyncop_xb_int <- function(par_int, model) {
  pp <- .dyncop_unpack(par_int, model)
  xb <- drop(model$W %*% pp$gamma)
  if (!is.null(model$W1)) xb <- xb + drop(model$W1 %*% pp$pi)
  xb
}

.dyncop_xb <- function(fit, par = fit$par) .dyncop_xb_int(par * fit$scale, fit$dyn)

# The quantities of .mcop_mbar() with K = 1. Under
# split = "total" the composite scale is used with no random effect
# (s = 1 for the probit and ordered probit, s = exp(log_sigma) for the
# Gaussian and Tobit margins).
.dyncop_pp_mbar <- function(pp, model, loading = 1) {
  list(sigma = pp$sigma, sd_b = abs(loading) * pp$sd_b, kappa = list(pp$kappa),
       alpha = pp$alpha)
}

# E[y | w] of the modelled rows (integrated over b).
.dyncop_fitted <- function(fit, par = fit$par) {
  m <- fit$dyn
  pi <- par * fit$scale
  pp <- .dyncop_unpack(pi, m)
  xb <- .dyncop_xb_int(pi, m)
  out <- numeric(m$n)
  for (w1 in unique(m$is_w1)) {
    r <- which(m$is_w1 == w1)
    pm <- .dyncop_pp_mbar(pp, m, if (w1) pp$kappa_h else 1)
    mu <- .mcop_mbar(m$margin, xb[r], pm, 1L)
    out[r] <- if (is.matrix(mu)) drop(mu %*% seq_len(ncol(mu))) else mu
  }
  out
}

# Delta-method (or population) variance of the row average of gfun(par).
.dyncop_estimand_var <- function(fit, gfun, ent_rows, population = FALSE) {
  g0 <- as.matrix(gfun(fit$par))
  est <- colMeans(g0)
  G <- .dyncop_numjac(function(p) colMeans(as.matrix(gfun(p))), fit$par, fit$scale,
                      which(fit$free))
  V <- .dyncop_V0(fit)
  if (!population) {
    Vg <- G %*% V %*% t(G)
  } else {
    N <- fit$N
    gs <- matrix(0, N, ncol(g0))
    r <- rowsum(g0, ent_rows, reorder = TRUE)
    gs[as.integer(rownames(r)), ] <- r
    infl <- fit$influence
    Vg <- .mcop_pop_var(gs, tabulate(ent_rows, N), est, infl %*% t(G))
  }
  dv <- diag(as.matrix(Vg))
  se <- sqrt(pmax(dv, 0))
  se[is.na(dv)] <- NA_real_
  # one convention with dependence(): an estimand that
  # depends on no free parameter has SE NA (not 0) under the delta method
  # (with population = TRUE only when the row values are constant as well)
  nofree <- rowSums(abs(G)) == 0
  if (population) nofree <- nofree & apply(g0, 2L, function(v)
    diff(range(v)) <= 1e-12 * max(1, abs(v)))  # constant within rounding
  se[nofree] <- NA_real_
  list(est = est, se = se, V = Vg)
}

.dyncop_check_fit <- function(fit, warn_unreliable = TRUE) {
  if (!inherits(fit, "panelai_dyncopula"))
    stop("`fit` must be a Model C fit (panel_dyncop()).", call. = FALSE)
  if (warn_unreliable && isTRUE(fit$unreliable))
    warning("The fit is flagged as unreliable (probit-type heckman, i.e. a probit or an ",
            "ordered probit with two observed categories, without a regular maximum, ",
            "fit$unreliable): the estimand is computed from point estimates that the data ",
            "do not determine.", call. = FALSE)
  invisible(TRUE)
}

# Columns of the lag function and the index contribution g(v)' lambda.
.dyncop_lag_cols <- function(model) match(paste0("lag.", model$lag$names), colnames(model$W))
.dyncop_lag_term <- function(v, gamma, model) {
  jl <- .dyncop_lag_cols(model)
  G <- model$lag$f(v)
  drop(sweep(G, 2L, model$scale[jl], "/") %*% gamma[jl])
}

#' Average state dependence (Model C)
#'
#' `ASD(from, to)`: the average over the modelled rows (`t >= 2`) of
#' `mbar(etat_it + g(to)' lambda) - mbar(etat_it + g(from)' lambda)`, where
#' `etat_it` is the fixed part of the index without the lag term and `mbar`
#' the conditional mean integrated over the random effect. For a binary
#' outcome this is the average partial effect
#' of the lag of Wooldridge (2005). Under `split = "total"` the composite
#' scale is used with no random effect; the value is the same as under the
#' full model, of which the total form is a reparametrisation. The ASD is
#' identified with three waves.
#'
#' @param fit A [panel_dyncop()] fit.
#' @param from,to Values of the previous outcome. Defaults: 0 and 1
#'   (probit, Gaussian), the first and last category (ordered probit, one
#'   value per category probability), 0 and the median positive outcome
#'   (counts, Tobit).
#' @param population Logical: add the sampling variation of the regressors
#'   (the influence-function variance of the population estimand, as for
#'   `ape()` of Model B).
#' @return A data frame with `quantity`, `from`, `to`, `estimate`,
#'   `std.error`.
#' @examples
#' d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 4)
#' fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
#'                     n_starts = 1)
#' asd(fit)
#' @export
asd <- function(fit, from = NULL, to = NULL, population = FALSE) {
  .dyncop_check_fit(fit)
  m <- fit$dyn
  mg <- fit$margin
  yv <- m$y
  if (is.null(from)) from <- switch(mg, oprobit = 1, 0)
  if (is.null(to)) to <- switch(mg, probit = , gaussian = 1, oprobit = m$J,
                                stats::median(yv[yv > 0]))
  rows <- which(!m$is_w1)
  gfun <- function(p) {
    pi <- p * fit$scale
    pp <- .dyncop_unpack(pi, m)
    xb <- .dyncop_xb_int(pi, m)[rows]
    etat <- xb - .dyncop_lag_term(m$ylag[rows], pp$gamma, m)
    pm <- .dyncop_pp_mbar(pp, m)
    .mcop_mbar(mg, etat + .dyncop_lag_term(to, pp$gamma, m), pm, 1L) -
      .mcop_mbar(mg, etat + .dyncop_lag_term(from, pp$gamma, m), pm, 1L)
  }
  r <- .dyncop_estimand_var(fit, gfun, m$ent[rows], population)
  q <- switch(mg, probit = "P(y = 1)", oprobit = paste0("P(y = ", seq_len(m$J), ")"),
              "E[y]")
  data.frame(quantity = q, from = from, to = to, estimate = unname(r$est),
             std.error = unname(r$se), stringsAsFactors = FALSE)
}

# ---- persistence decomposition --------------------------------------------------------

# P(y2 = a, y3 = k) for the entities with M_i >= 2 at the first pair of
# modelled periods, in the counterfactual model with components
# (sd, h, s) kept. Returns an array [entity, a, k].
.dyncop_pair_probs <- function(par_int, model, keep, nq = 21L, method = "auto") {
  pp <- .dyncop_unpack(par_int, model)
  mg <- model$margin
  ents <- which(model$Mi >= 2L)
  r2 <- model$start[ents] + 1L
  r3 <- model$start[ents] + 2L
  xb <- .dyncop_xb_int(par_int, model)
  cats <- if (mg == "probit") c(0, 1) else seq_len(model$J)
  lt_obs <- .dyncop_lag_term(model$y[r2], pp$gamma, model)
  eta3_base <- xb[r3] - lt_obs
  total <- model$path == "total"
  if (total) {
    sdb <- 0
    sig <- 1
    th <- pp$r1
    fam <- "gaussian"
  } else {
    sdb <- pp$sd_b
    sig <- 1
    th <- .dyncop_theta_rows(pp, model)$theta[r3]
    fam <- model$family
  }
  ne <- length(ents)
  nc <- length(cats)
  P <- array(0, c(ne, nc, nc))
  closed <- method != "numeric" && fam %in% c("gaussian", "independence")
  rect <- function(cop_fam, par, eta2, eta3, a, k, scale = 1) {
    m2 <- .mcop_margin(mg, rep(a, length(eta2)), eta2 / scale,
                       kappa = if (mg == "oprobit") pp$kappa / scale)
    m3 <- .mcop_margin(mg, rep(k, length(eta3)), eta3 / scale,
                       kappa = if (mg == "oprobit") pp$kappa / scale)
    if (cop_fam == "independence") return(exp(m2$logp + m3$logp))
    cp <- list(family = cop_fam, rotation = model$rotation, par = par)
    exp(.mcop_logrect_values_cpp(cp, m2$lo, m2$up, m3$lo, m3$up))
  }
  for (ia in seq_len(nc)) {
    a <- cats[ia]
    eta3 <- eta3_base + if (keep[["sd"]]) .dyncop_lag_term(rep(a, ne), pp$gamma, model) else 0
    for (ik in seq_len(nc)) {
      k <- cats[ik]
      if (closed) {
        s <- sqrt(sig^2 + sdb^2)
        rS <- (sdb^2 * keep[["h"]] + sig^2 * (if (fam == "gaussian") th else 0) *
                 keep[["s"]]) / s^2
        rS <- rep_len(rS, ne)
        P[, ia, ik] <- if (all(rS == 0)) rect("independence", 0, xb[r2], eta3, a, k, s) else
          rect("gaussian", rS, xb[r2], eta3, a, k, s)
      } else {
        gh <- .mcop_gauss_hermite(nq)
        bq <- sdb * sqrt(2) * gh$x
        wq <- gh$w / sqrt(pi)
        cf <- if (keep[["s"]]) fam else "independence"
        thv <- rep_len(th, ne)
        if (keep[["h"]] || sdb == 0) {
          E <- rep(seq_len(ne), each = length(bq))
          v <- rect(cf, thv[E], xb[r2][E] + rep(bq, ne), eta3[E] + rep(bq, ne), a, k)
          P[, ia, ik] <- colSums(matrix(v * rep(wq, ne), length(bq)))
        } else {
          G <- expand.grid(q = seq_along(bq), r = seq_along(bq))
          L <- nrow(G)
          E <- rep(seq_len(ne), each = L)
          v <- rect(cf, thv[E], xb[r2][E] + rep(bq[G$q], ne), eta3[E] + rep(bq[G$r], ne), a, k)
          P[, ia, ik] <- colSums(matrix(v * rep(wq[G$q] * wq[G$r], ne), L))
        }
      }
    }
  }
  P
}

# Average observed persistence v(S).
.dyncop_vS <- function(par_int, model, keep, Aset, nq, method) {
  P <- .dyncop_pair_probs(par_int, model, keep, nq, method)
  cats <- if (model$margin == "probit") c(0, 1) else seq_len(model$J)
  inA <- cats %in% Aset
  pA <- apply(P[, inA, , drop = FALSE], c(1L, 3L), sum)
  pN <- apply(P[, !inA, , drop = FALSE], c(1L, 3L), sum)
  op <- rowSums(pA[, inA, drop = FALSE]) / rowSums(pA) -
    rowSums(pN[, inA, drop = FALSE]) / rowSums(pN)
  mean(op)
}

#' Persistence decomposition (Model C)
#'
#' Observed persistence at the second modelled period (wave 3),
#' `OP_i = P(y_i3 in A | y_i2 in A, y_i1, x_i) - P(y_i3 in A | y_i2
#' not in A, y_i1, x_i)`, averaged over the entities with at least three
#' waves, and its Shapley decomposition into state dependence (`SD`: the lag
#' term of the period-3 index deleted, `lambda = 0`), heterogeneity (`H`:
#' `b_i` replaced by independent per-period draws) and serial dependence
#' (`S`: the chain replaced by independent uniforms). Under
#' `split = "total"` `H` and `S` are merged into one
#' player `R` (residual persistence), whose share is identified; the
#' three-component decomposition is identified only through entities with
#' four or more waves or by functional form.
#'
#' For latent-normal margins with a Gaussian serial copula each `v(S)` is a
#' bivariate normal probability with correlation `r_S`;
#' otherwise the probabilities are integrated by Gauss-Hermite
#' quadrature with `nq` nodes per random effect.
#'
#' @param fit A [panel_dyncop()] fit with a probit or ordered probit margin
#'   and `initial = "wooldridge"`.
#' @param event Ordered probit: the event is `y >= event` (default `J`).
#' @param nq Quadrature nodes for the numerical path.
#' @param se Logical: delta-method standard errors (central differences).
#' @param method `"auto"` (closed form where available) or `"numeric"`.
#' @return A list of class `dyncop_persistence` with `values` (the game
#'   `v(S)` for every subset), `shapley` (data frame of shares with standard
#'   errors), `OP` and `players`.
#' @examples
#' d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 5)
#' fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
#'                     n_starts = 1)
#' persistence(fit, se = FALSE)
#' @export
persistence <- function(fit, event = NULL, nq = 21L, se = TRUE,
                        method = c("auto", "numeric")) {
  # a flagged fit is always heckman, which persistence() refuses below
  .dyncop_check_fit(fit, warn_unreliable = FALSE)
  method <- match.arg(method)
  m <- fit$dyn
  if (!m$margin %in% c("probit", "oprobit"))
    stop("persistence() is implemented for probit and ordered probit outcomes.",
         call. = FALSE)
  if (m$initial != "wooldridge")
    stop("persistence() is defined for initial = 'wooldridge'.",
         call. = FALSE)
  if (isTRUE(m$gas)) stop("persistence() is not available with gas = TRUE.", call. = FALSE)
  if (!any(m$Mi >= 2L))
    stop("persistence() needs entities with three or more waves.", call. = FALSE)
  Aset <- if (m$margin == "probit") 1 else {
    if (is.null(event)) event <- m$J
    seq.int(as.integer(event), m$J)
  }
  total <- m$path == "total"
  players <- if (total) c("SD", "R") else c("SD", "H", "S")
  subsets <- unlist(lapply(0:length(players), function(k)
    utils::combn(players, k, simplify = FALSE)), recursive = FALSE)
  key <- function(S) if (length(S)) paste(S, collapse = "+") else "(none)"
  vfun <- function(p) {
    pi <- p * fit$scale
    vapply(subsets, function(S) {
      keep <- if (total) c(sd = "SD" %in% S, h = "R" %in% S, s = "R" %in% S) else
        c(sd = "SD" %in% S, h = "H" %in% S, s = "S" %in% S)
      if (!any(keep)) return(0)
      .dyncop_vS(pi, m, keep, Aset, nq, method)
    }, 0)
  }
  shap <- function(v) {
    names(v) <- vapply(subsets, key, "")
    k <- length(players)
    vapply(players, function(j) {
      tot <- 0
      for (S in subsets) {
        if (j %in% S) next
        Sj <- sort(c(S, j))
        Sj <- players[players %in% Sj]
        w <- factorial(length(S)) * factorial(k - length(S) - 1L) / factorial(k)
        tot <- tot + w * (v[[key(Sj)]] - v[[key(S)]])
      }
      tot
    }, 0)
  }
  v0 <- vfun(fit$par)
  # v(empty) computed rather than set, as a check that v(empty) = 0 (with no
  # component kept there is no persistence)
  keep0 <- c(sd = FALSE, h = FALSE, s = FALSE)
  v_empty <- .dyncop_vS(fit$par * fit$scale, m, keep0, Aset, nq, method)
  phi <- shap(v0)
  se_phi <- se_op <- rep(NA_real_, length(phi))
  if (se) {
    f <- function(p) {
      v <- vfun(p)
      c(shap(v), v[length(v)])
    }
    J <- .dyncop_numjac(f, fit$par, fit$scale, which(fit$free), h = 1e-5)
    Vv <- J %*% .dyncop_V0(fit) %*% t(J)
    sd <- sqrt(pmax(diag(Vv), 0))
    # a quantity that does not move with the free
    # parameters (numerical derivative at rounding level) has SE NA
    sd[rowSums(abs(J)) < 1e-8] <- NA_real_
    se_phi <- sd[seq_along(phi)]
    se_op <- sd[length(sd)]
  }
  vals <- stats::setNames(v0, vapply(subsets, key, ""))
  OP <- vals[[length(vals)]]
  out <- list(values = vals, v_empty = v_empty, OP = OP, se_OP = se_op[1L],
              shapley = data.frame(component = players, share = unname(phi),
                                   std.error = unname(se_phi),
                                   fraction = unname(phi) / OP, stringsAsFactors = FALSE),
              players = players, event = Aset, n_entities = sum(m$Mi >= 2L),
              split = m$split)
  class(out) <- "dyncop_persistence"
  out
}

#' @rdname persistence
#' @param x A `dyncop_persistence` object.
#' @param digits Significant digits.
#' @param ... Not used.
#' @export
print.dyncop_persistence <- function(x, digits = 4, ...) {
  cat("Observed persistence at wave 3 (", x$n_entities, " entities): OP = ",
      format(x$OP, digits = digits),
      if (is.finite(x$se_OP)) paste0(" (SE ", format(x$se_OP, digits = digits), ")"), "\n",
      sep = "")
  cat("Shapley decomposition (", paste(x$players, collapse = ", "), "):\n", sep = "")
  print(x$shapley, digits = digits, row.names = FALSE)
  if (identical(x$split, "total"))
    cat("R = heterogeneity and serial dependence merged (split = 'total').\n")
  invisible(x)
}

#' Transition probabilities (Model C)
#'
#' `P(y_t = j | y_{t-1} = k, x)` averaged over the random effect given
#' `(y_i1, x_i)`, for discrete outcomes (probit, ordered probit). The
#' structural version holds the disturbance at its marginal (uniform)
#' distribution, averaged over the modelled rows; the observed version
#' conditions on the event of the previous period, so it includes the
#' heterogeneity and the serial dependence; it is computed at the second
#' modelled period (wave 3) for the entities with three or more waves.
#'
#' Under `initial = "heckman"` the random effect is not independent of
#' `y_i1`, and the structural version averages over its marginal distribution
#' `N(0, sd_b^2)` (the average structural transition probability over the
#' rows of waves `t >= 2`), not over its distribution given `(y_i1, x_i)`;
#' the observed version is `NA` because the pair probabilities it needs are
#' computed for the Wooldridge model only.
#'
#' @param fit A [panel_dyncop()] fit.
#' @param newdata Not supported (must be `NULL`).
#' @return A data frame with `from`, `to`, `structural`, `observed`.
#' @examples
#' d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 6)
#' fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
#'                     n_starts = 1)
#' transition(fit)
#' @export
transition <- function(fit, newdata = NULL) {
  .dyncop_check_fit(fit)
  if (!is.null(newdata)) stop("`newdata` is not supported for Model C.", call. = FALSE)
  m <- fit$dyn
  if (!m$margin %in% c("probit", "oprobit"))
    stop("transition() is implemented for probit and ordered probit outcomes.", call. = FALSE)
  cats <- if (m$margin == "probit") c(0, 1) else seq_len(m$J)
  pi <- fit$par * fit$scale
  pp <- .dyncop_unpack(pi, m)
  rows <- which(!m$is_w1)
  xb <- .dyncop_xb_int(pi, m)[rows]
  etat <- xb - .dyncop_lag_term(m$ylag[rows], pp$gamma, m)
  pm <- .dyncop_pp_mbar(pp, m)
  out <- list()
  obsP <- if (m$initial == "wooldridge" && any(m$Mi >= 2L) && !isTRUE(m$gas))
    .dyncop_pair_probs(pi, m, c(sd = TRUE, h = TRUE, s = TRUE)) else NULL
  for (ik in seq_along(cats)) {
    mu <- .mcop_mbar(m$margin, etat + .dyncop_lag_term(cats[ik], pp$gamma, m), pm, 1L)
    pr <- if (m$margin == "probit") cbind(1 - mu, mu) else mu
    st <- colMeans(pr)
    ob <- if (is.null(obsP)) rep(NA_real_, length(cats)) else {
      pk <- obsP[, ik, , drop = FALSE]
      colMeans(matrix(pk, dim(obsP)[1L]) / rowSums(matrix(pk, dim(obsP)[1L])))
    }
    out[[ik]] <- data.frame(from = cats[ik], to = cats, structural = st, observed = ob)
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

# ---- Model C versions of ape(), dependence(), quad_check() -----------------------------

.dyncop_ape <- function(fit, variable, lag_value = NULL, population = FALSE) {
  .dyncop_check_fit(fit)
  m <- fit$dyn
  mg <- fit$margin
  if (!is.character(variable) || length(variable) != 1L || !variable %in% colnames(m$W) ||
      variable %in% c("(Intercept)", paste0("lag.", m$lag$names), paste0("ic.", m$lag$names)) ||
      startsWith(variable, "mean.") || startsWith(variable, "init.") ||
      startsWith(variable, "Ti."))
    stop("`variable` must be a regressor column of the formula (one of: ",
         paste(c(m$xv, m$hv), collapse = ", "), ").", call. = FALSE)
  rows <- which(!m$is_w1)
  j <- match(variable, colnames(m$W))
  xr <- m$Wraw[rows, j]
  binary <- all(xr %in% c(0, 1))
  gfun <- function(p) {
    pi <- p * fit$scale
    pp <- .dyncop_unpack(pi, m)
    xb <- .dyncop_xb_int(pi, m)[rows]
    if (!is.null(lag_value))
      xb <- xb - .dyncop_lag_term(m$ylag[rows], pp$gamma, m) +
        .dyncop_lag_term(rep(lag_value, length(rows)), pp$gamma, m)
    pm <- .dyncop_pp_mbar(pp, m)
    beta <- pp$gamma[j] / m$scale[j]
    if (!binary) beta * .mcop_mbar_d(mg, xb, pm, 1L) else
      .mcop_mbar(mg, xb + beta * (1 - xr), pm, 1L) - .mcop_mbar(mg, xb - beta * xr, pm, 1L)
  }
  r <- .dyncop_estimand_var(fit, gfun, m$ent[rows], population)
  q <- switch(mg, probit = "P(y = 1)", oprobit = paste0("P(y = ", seq_len(m$J), ")"), "E[y]")
  res <- data.frame(variable = variable, quantity = q, estimate = unname(r$est),
                    std.error = unname(r$se), stringsAsFactors = FALSE)
  attr(res, "type") <- if (binary) "discrete" else "continuous"
  attr(res, "lag_value") <- lag_value
  res
}

.dyncop_dependence <- function(fit, implied_split = FALSE, se = TRUE, level = 0.95,
                               interval = "onesided") {
  .dyncop_check_fit(fit)
  zq <- .mcop_ci_level(level)
  interval <- .mcop_ci_interval(interval)
  m <- fit$dyn
  pi <- fit$par * fit$scale
  pp <- .dyncop_unpack(pi, m)
  out <- list()
  latent <- m$margin %in% .dyncop_latent_normal
  # delta-method standard errors of f at the estimate (NA when se = FALSE),
  # with NA where f does not depend on any free parameter
  # (a quantity fixed at the boundary), and the confidence intervals
  # of the dependence measures: `mono` marks the components of f
  # that are monotone functions of one link-scale parameter of the dependence
  # block, `range` (two rows) their parameter space. Such a component gets the
  # mapped end points of the link-scale Wald interval when exactly one free
  # parameter moves it (.mcop_dep_ci()); every other one the delta method.
  # Returns the columns std.error, conf.low, conf.high, ci.method.
  # One-sided and union rules. With
  # `interval = "onesided"` (default) a transformed row whose null value is a
  # bound of its parameter space `space` (two rows, default `range`) that the
  # link scale reaches only in the limit reports the transformed interval
  # extended towards that bound by the delta end point; `side` is -1 (lower
  # bound), 1 (upper bound) or 0 (no such bound: the transformed interval).
  # With `interval = "union"` every transformed row reports the union of the
  # transformed and the delta interval, cut to `space`. The rule and the list
  # of rows are stated at .mcop_ci_onesided() (R/mcop_estimands.R).
  # `zero` marks the components that can be structural
  # constants (a tail without tail dependence). Such a component with a zero
  # gradient in every finite parameter of the copula, free or fixed, has
  # standard error 0 and the interval of Models B and D: "constant", or the
  # mapped end points when the measure underflows at the estimate and one
  # free copula parameter (`cand`) moves it. A zero gradient in the free
  # parameters alone still means a fixed quantity: standard error NA.
  # `chain`:
  # components that are exact increasing affine functions of another
  # component of f whose space is [0, 1], list(rows, from, const, slope) with
  # f[rows] = const + slope * f[from] in the free parameters, slope > 0 and
  # const + slope = 1. Such a row is computed from the row `from`: its
  # standard error is that of f[from] times the slope (the chain rule,
  # exact), its end points are those of f[from] mapped through the affine
  # map (an end point at the bound 0 or 1 goes to const or 1 exactly), and
  # its ci.method is that of f[from]. This is the interval that the rule
  # gives for the row with the space [const, 1] in place of [0, 1] and the
  # same side (an increasing affine map commutes with min, max and the cut
  # at the bound), without a numerical derivative and a comparison of its
  # own, which lose their digits where slope * f[from] is at the rounding
  # level of const (r1 = rho + (1 - rho) w of the latent table with a share
  # w below about 1e-9: the standard error can be up to 39% off, and the label
  # could differ from that of the share). A row with slope 0 (a constant) is
  # left to the general rule.
  # Up to rounding (documented):
  # `est` of a chain row is f itself, not the map
  # of est[from], so where slope * f[from] is at the rounding level of const
  # (a share of about 1e-12 or less, or |rho| within 1e-15 of 1, where f
  # itself is 2 ulps off) the estimate can lie 1 or 2 ulps outside the mapped
  # interval. The end points are not moved to the estimate: that would take
  # them out of [const, 1] where the estimate itself is below const by
  # rounding, and they would no longer be the exact image of the share row.
  icop <- which(fit$layout$block == "cop")
  sefun <- function(f, est, mono = rep(FALSE, length(est)),
                    range = rbind(rep(-Inf, length(est)), rep(Inf, length(est))),
                    zero = rep(FALSE, length(est)), space = range,
                    side = rep(0L, length(est)), chain = NULL) {
    k <- length(est)
    res <- data.frame(std.error = rep(NA_real_, k), conf.low = NA_real_, conf.high = NA_real_,
                      ci.method = NA_character_, stringsAsFactors = FALSE)
    if (!isTRUE(se)) return(res)
    J <- .dyncop_numjac(f, fit$par, fit$scale, which(fit$free))
    ch <- if (is.null(chain)) integer(0) else which(chain$slope > 0)
    for (j in ch) J[chain$rows[j], ] <- chain$slope[j] * J[chain$from, ]
    V <- .dyncop_V0(fit)
    s <- sqrt(pmax(diag(J %*% V %*% t(J)), 0))
    flat <- rowSums(abs(J)) == 0
    s[flat] <- NA_real_
    cand <- rep(list(integer(0)), k)
    if (any(flat & zero) && length(icop)) {
      Jc <- .dyncop_numjac(function(p) f(p)[flat & zero], fit$par, fit$scale, icop)
      st <- which(flat & zero)[rowSums(abs(Jc)) == 0]
      s[st] <- 0
      cand[st] <- list(icop)
    }
    if (length(ch)) s[chain$rows[ch]] <- chain$slope[ch] * s[chain$from]
    res$std.error <- s
    for (i in seq_len(k)) {
      if (length(ch) && i %in% chain$rows[ch]) next
      ci <- .mcop_dep_ci(function(p) f(p)[[i]], fit$par, est[[i]], s[i], J[i, ], V, fit$free,
                         zq, mono = mono[i], range = range[, i], cand = cand[[i]],
                         union = interval == "union", space = space[, i],
                         side = if (interval == "onesided") side[i] else 0L)
      res$conf.low[i] <- ci$ci[1L]
      res$conf.high[i] <- ci$ci[2L]
      res$ci.method[i] <- ci$method
    }
    for (j in ch) {
      i <- chain$rows[j]
      hi <- res$conf.high[chain$from]
      res$conf.low[i] <- chain$const[j] + chain$slope[j] * res$conf.low[chain$from]
      res$conf.high[i] <- if (isTRUE(hi == 1)) 1 else min(1, chain$const[j] + chain$slope[j] * hi)
      res$ci.method[i] <- res$ci.method[chain$from]
    }
    res
  }
  tab <- function(quantity, est, ci)
    cbind(data.frame(quantity = quantity, estimate = est, stringsAsFactors = FALSE), ci)
  # class: the print method shows the tables without the two attributes
  done <- function(out) {
    attr(out, "level") <- level
    attr(out, "ci_note") <- .mcop_ci_note_of(interval)
    class(out) <- c("panelai_dependence", "list")
    out
  }
  if (m$path == "total") {
    f <- function(p) {
      q <- .dyncop_unpack(p * fit$scale, m)
      c(r1 = q$r1, r2 = if (is.finite(q$r2)) q$r2 else NA_real_)
    }
    est <- f(fit$par)
    # r1 = tanh(z_r1) is a monotone function of one parameter; r2 moves
    # with z_r1 and z_r2 (and is not monotone in z_r1): delta method
    out$total <- tab(c("r1 (total residual persistence)", "r2 (lag-2 composite correlation)"),
                     est, sefun(f, est, mono = c(TRUE, FALSE),
                                range = rbind(c(-1, -1), c(1, 1)),
                                # r2 = r1^2 + (1 - r1^2) p is in [0, 1]
                                space = rbind(c(-1, 0), c(1, 1))))
    out$total <- out$total[is.finite(out$total$estimate), , drop = FALSE]
    if (implied_split) {
      if (!is.finite(est[["r2"]]))
        stop("The implied split needs r2, i.e. entities with four or more waves.",
             call. = FALSE)
      st <- fit$control$split_threshold
      if (!(m$n4 >= st[["n"]] && m$n4 >= st[["share"]] * m$N))
        warning(sprintf(paste0("the split between heterogeneity and serial dependence is ",
                               "weakly identified, from %d entities with four or more waves"),
                        m$n4), call. = FALSE)
      # for the probit and ordered probit the composite
      # scale is s = 1; sigma_b^2 is reported on the scale of the "full" fit
      # (sigma = 1), (1 - phi) / phi, so that it has one meaning
      ln <- m$margin %in% c("gaussian", "tobit")
      g <- function(p) {
        q <- .dyncop_unpack(p * fit$scale, m)
        s2 <- if (ln) q$sigma^2 else 1
        sp <- .dyncop_split_from_r(q$r1, q$r2, s2)
        sb2 <- if (ln) sp[["sigma_b2"]] else (1 - sp[["phi"]]) / sp[["phi"]]
        c(sigma_b2 = sb2, rho = sp[["rho"]], share_b = 1 - sp[["phi"]])
      }
      e2 <- g(fit$par)
      # functions of (r1, r2) and the scale: delta method
      out$implied_split <- tab(
        c(if (ln) "sigma_b^2" else "sigma_b^2 (scale sigma = 1, as split = 'full')",
          "rho", "sigma_b^2 / (sigma_b^2 + sigma^2)"), e2,
        # delta rows, cut to their parameter spaces
        sefun(g, e2, space = cbind(c(0, Inf), c(-1, 1), c(0, 1))))
      rownames(out$implied_split) <- NULL
    }
    rownames(out$total) <- NULL
    return(done(out))
  }
  if (isTRUE(m$gas)) {
    # the score-driven parameters, with a note
    f <- function(p) .dyncop_unpack(p * fit$scale, m)$gas
    est <- f(fit$par)
    # B = tanh(gas:atanh_B) is bounded and monotone in its parameter;
    # omega and A are estimated on their own scale (delta = Wald)
    out$gas <- tab(c("omega", "A", "B"), unname(est),
                   sefun(f, est, mono = c(FALSE, FALSE, TRUE),
                         range = rbind(c(-Inf, -Inf, -1), c(Inf, Inf, 1))))
    attr(out$gas, "note") <- paste0("atanh(rho_t) follows the score-driven recursion ",
                                    "f_t = omega + A s_(t-1) + B f_(t-1); no test of ",
                                    "A = 0 is offered.")
  }
  if (m$family != "independence" && !isTRUE(m$gas)) {
    f <- function(p) {
      q <- .dyncop_unpack(p * fit$scale, m)
      th <- .dyncop_theta_rows(q, m)$theta[m$pair]
      # the t copula needs its degrees of freedom
      cp <- list(family = m$family, rotation = m$rotation, par = mean(th), nu = q$nu)
      td <- .mcop_taildep(cp)
      c(mean(th), .mcop_tau(cp), td[[1L]], td[[2L]])
    }
    est <- f(fit$par)
    # with a constant link (or the gap-power link) the four quantities
    # are monotone functions of the one copula parameter; with a covariate
    # link, or a t copula whose nu is estimated (tail dependence), several
    # parameters move them and .mcop_dep_ci() keeps the delta method
    # Gap-power link (Gaussian serial copula only):
    # rho_it = rho1^gap_it with rho1 = (1 + tanh(z_rho1)) / 2 in (0, 1),
    # so theta (the average over pairs) and tau = (2 / pi) asin(theta) are in
    # [0, 1], and independence (theta = 0, tau = 0) is the lower bound, reached
    # only as z_rho1 -> -Inf. This is not the constant Gaussian link, whose
    # independence is the link value atanh(rho) = 0
    power <- m$link_type == "power"
    th_range <- if (power) c(0, 1) else
      switch(m$family, gaussian = , t = c(-1, 1), clayton = c(0, Inf), gumbel = c(1, Inf),
             c(-Inf, Inf))
    tau_space <- if (power) c(0, 1) else .mcop_tau_space(m$family, m$rotation)
    out$copula <- tab(c("theta", "tau", "lambda_L", "lambda_U"), est,
                      sefun(f, est, mono = rep(TRUE, 4L),
                            range = cbind(th_range, if (power) c(0, 1) else c(-1, 1), c(0, 1),
                                          c(0, 1)),
                            zero = c(FALSE, FALSE, TRUE, TRUE),
                            space = cbind(th_range, tau_space, c(0, 1), c(0, 1)),
                            # one-sided rule: independence is theta = 0 or 1, tau = 0 and no
                            # tail dependence, at log(theta) or log(theta - 1) -> -Inf
                            # (Clayton, Gumbel); theta = 0 and tau = 0 at z_rho1 ->
                            # -Inf (gap-power link)
                            side = if (power) c(-1L, -1L, 0L, 0L) else
                              c(.mcop_null_side(m$family, m$rotation, "theta"),
                                .mcop_null_side(m$family, m$rotation, "tau"),
                                rep(.mcop_null_side(m$family, m$rotation, "tail"), 2L))))
    # `interval = "closed"`: for a
    # Clayton or Gumbel serial copula independence (theta = 0 or 1, tau = 0, no
    # tail dependence) is at the boundary of the link scale; the transformed
    # intervals are closed there when the Wald test of tau = 0 does not reject
    # `interval = "onesided"` (default) and "union":
    # the intervals of tau and of theta reach independence by their delta end
    # point exactly when, respectively whenever, the test does not reject, and
    # need no closure; the tail dependence follows the interval of tau
    if (m$family %in% .mcop_indep_boundary && interval == "closed")
      out$copula <- .mcop_ci_close(out$copula, 2L, 1:4,
                                   c(if (m$family == "clayton") 0 else 1, 0, 0, 0), zq)
    if (m$family %in% .mcop_indep_boundary && interval %in% c("onesided", "union"))
      out$copula <- .mcop_ci_close_union(out$copula, 2L, 3:4, c(0, 0))
    # Gap-power link: the same rules, with the independence values 0
    # (theta) and 0 (tau); the tail rows are structural zeros. Here theta does
    # need the closure under the one-sided and union rules: tau / se(tau) = asin(theta)
    # sqrt(1 - theta^2) / se(theta) < theta / se(theta), so the delta end point
    # of theta can stay above 0 in a fit whose Wald test of tau = 0 does not
    # reject. Its interval is then extended to 0 (", closed at independence"),
    # so that theta and tau agree and the closed rule stays inside the one-sided one
    if (power && interval == "closed")
      out$copula <- .mcop_ci_close(out$copula, 2L, 1:2, c(0, 0), zq)
    if (power && interval %in% c("onesided", "union"))
      out$copula <- .mcop_ci_close_union(out$copula, 2L, 1L, 0)
    rownames(out$copula) <- NULL
    if (m$link_type != "constant")
      out$copula$quantity[1L] <- "theta (average over pairs)"
  }
  # A fit with the
  # independence copula (the Wooldridge (2005) model; split = "total" with a
  # count margin) has no serial copula, but it has
  # a random effect: the table `random_effect` gives sd_b, with the interval
  # of sd_b of Models B and D (monotone in log_sd_b; the null value 0 is the
  # lower bound, reached only in the limit: side -1), and for latent-normal
  # margins the latent table follows, as for a Gaussian copula with its
  # parameter fixed at 0 (r1 = r2 = the share of the heterogeneity).
  indep <- m$family == "independence" && !isTRUE(m$gas)
  if (indep && any(fit$layout$type == "log_sd_b")) {
    fs <- function(p) .dyncop_unpack(p * fit$scale, m)$sd_b
    es <- fs(fit$par)
    out$random_effect <- tab("sd_b", es, sefun(fs, es, mono = TRUE, range = cbind(c(0, Inf)),
                                               side = -1L))
    rownames(out$random_effect) <- NULL
  }
  if (latent && ((m$family == "gaussian" && m$link_type == "constant") || indep) &&
      !isTRUE(m$gas)) {
    f <- function(p) {
      q <- .dyncop_unpack(p * fit$scale, m)
      sig2 <- if (m$margin %in% c("gaussian", "tobit")) q$sigma^2 else 1
      rho <- if (indep) 0 else .dyncop_theta_rows(q, m)$theta[m$pair][1L]
      r <- .dyncop_r12(q$sd_b^2, sig2, rho)
      c(r1 = r[["r1"]], r2 = r[["r2"]], share_b = q$sd_b^2 / (q$sd_b^2 + sig2))
    }
    est <- f(fit$par)
    # functions of sd_b, sigma and rho: delta method. r1 is monotone
    # in each of the three, so that it gets the transformed interval when one
    # of them alone is free (sd_b at the boundary and a probit margin: r1 is
    # then the copula parameter and has its interval); r2 is even in rho, and
    # monotone in sd_b and in sigma (below).
    # The share is increasing in sd_b and decreasing in sigma: with a probit
    # or ordered probit margin (sigma = 1) it is a function of log_sd_b alone
    # and gets the transformed interval, inside [0, 1]. The
    # same holds with a Gaussian or Tobit margin when the user fixes log_sigma
    # (log_sd_b alone moves it) or log_sd_b (log_sigma alone moves it).
    # One-sided rule: the null value 0 of the share (the heterogeneity has no share in
    # the variance) is its lower bound, and the one free parameter reaches it
    # only in the limit, log_sd_b -> -Inf or log_sigma -> Inf, in each of
    # these cases (side -1). The bound 1 is the far bound.
    # r1 (the principle of the gap-power link: the parameter space is the one
    # that the link implies). With w
    # the share and rho the copula parameter,
    #   r1 = (sd_b^2 + rho sigma^2) / (sd_b^2 + sigma^2) = w + (1 - w) rho,
    # the total persistence of the composite error: the part of the
    # heterogeneity plus the serial dependence of the rest. When one free
    # parameter alone moves r1, the row measures one of the two components,
    # the other being held, and its NULL VALUE is its value when the component
    # that this parameter measures is absent:
    # * the copula parameter alone is free (sd_b at the boundary or fixed,
    #   sigma absent or fixed): w is fixed, r1 = w + (1 - w) tanh(z_rho) is
    #   in [2 w - 1, 1], and the null value (no serial dependence) is w, at
    #   the finite link value z_rho = 0: T can contain it, side 0. With sd_b
    #   at the boundary w = 0 and r1 is the copula parameter itself, in
    #   [-1, 1], null value 0;
    # * log_sd_b or log_sigma alone is free (the copula parameter is fixed by
    #   the user, at rho): r1 = rho + (1 - rho) w is an increasing affine
    #   function of the share, in [rho, 1], and the null value (the
    #   heterogeneity has no share in the variance) is rho, the lower bound,
    #   reached only in the limit log_sd_b -> -Inf or log_sigma -> Inf: T
    #   never contains it. Side -1 with the space [rho, 1], exactly as for
    #   the share, so that the interval of r1 is the image of that of the
    #   share under the same affine map; with rho fixed at 0 the two rows
    #   are the same number and have the same interval. (With side 0 and the
    #   space [-1, 1] its interval would exclude rho whatever the
    #   data, and the union could end below rho.)
    # With two or three of the parameters free r1 is a delta row;
    # side and space are then not used. `range`, which only clamps the mapped
    # end points, stays [-1, 1], so that `interval = "transformed"` and
    # "closed" are not affected by the one-sided rule.
    # r2 (the same treatment as r1):
    #   r2 = (sd_b^2 + rho^2 sigma^2) / (sd_b^2 + sigma^2) = w + (1 - w) rho^2
    # is even in rho, so it is not monotone in the copula parameter and is a
    # delta row whenever that parameter is free (alone or not).
    # When the copula parameter is fixed by the user and log_sd_b or log_sigma
    # alone is free, r2 = rho^2 + (1 - rho^2) w is, like r1, an increasing
    # affine function of the share and of nothing else: it is in [rho^2, 1],
    # and its null value (the heterogeneity has no share in the variance) is
    # rho^2, the lower bound, reached only in the limit log_sd_b -> -Inf or
    # log_sigma -> Inf. It is then declared monotone, with the space [rho^2, 1]
    # and side -1: its interval is the image of that of the share under this
    # map under each of the four options (T under "transformed" and "closed",
    # rather than the delta interval), and with rho fixed at 0 the rows r1,
    # r2 and the share are one number with one interval. (A delta interval
    # could end below rho^2, below 0 with rho = 0, and above 1.)
    # How the two rows are computed in that case: r1 and r2
    # are exact increasing affine functions of the share, so their standard
    # errors are that of the share times 1 - rho and 1 - rho^2, and their end
    # points and labels those of the share row, mapped (`chain` of sefun()).
    # That is the rule with the spaces and the side declared below, evaluated
    # without the rounding error of r1 - rho: a numerical derivative of r1 =
    # rho + (1 - rho) w itself loses its digits where (1 - rho) w is at the
    # rounding level of rho (a share below about 1e-9; log_sd_b fixed by the
    # user at a tiny value, or rho near 1), and the label of r1 could then
    # differ from that of the share.
    ty <- fit$layout$type
    mv <- which(fit$free & ty %in% c("log_sd_b", "log_sigma", "z_rho"))
    r1_space <- c(-1, 1)
    r1_side <- 0L
    r2_mono <- FALSE
    r2_range <- c(-Inf, Inf)
    # as a delta row r2 = w + (1 - w) rho^2 is cut to [0, 1]
    r2_space <- c(0, 1)
    r2_side <- 0L
    chain <- NULL
    if (length(mv) == 1L) {
      if (ty[mv] == "z_rho") {
        r1_space <- c(2 * est[["share_b"]] - 1, 1)
      } else {
        rho0 <- if (indep) 0 else .dyncop_theta_rows(pp, m)$theta[m$pair][1L]
        r1_space <- c(rho0, 1)
        r1_side <- -1L
        r2_mono <- TRUE
        r2_range <- c(0, 1)
        r2_space <- c(rho0^2, 1)
        r2_side <- -1L
        chain <- list(rows = 1:2, from = 3L, const = c(rho0, rho0^2),
                      slope = c(1 - rho0, 1 - rho0^2))
      }
    }
    out$latent <- tab(c("r1", "r2", "sigma_b^2 / (sigma_b^2 + sigma^2)"), est,
                      sefun(f, est, mono = c(TRUE, r2_mono, TRUE),
                            range = cbind(c(-1, 1), r2_range, c(0, 1)),
                            space = cbind(r1_space, r2_space, c(0, 1)),
                            side = c(r1_side, r2_side, -1L), chain = chain))
    rownames(out$latent) <- NULL
  }
  done(out)
}

# print.panelai_dependence() is in R/mcop_estimands.R, after
# dependence(), so that the help topic keeps the name `dependence`.

# quad_check() of a Model C fit (Model C has its own method; the refit of
# Model B is not the default here).
# refit = FALSE (default for Model C): the log-likelihood at the estimate with
# `nq` nodes, no refit: the node check of the fit, with another `nq` if
# wanted. refit = TRUE: one optimisation run from the estimate with `nq` nodes
# and the change of every estimate in standard errors, as for Model B.
.dyncop_quad_check_fit <- function(fit, nq = NULL, refit = FALSE) {
  m <- fit$dyn
  if (is.null(nq)) nq <- 2L * m$nq + 1L
  nq <- as.integer(nq)
  if (length(nq) != 1L || is.na(nq) || nq < 1L)
    stop("`nq` must be a positive integer.", call. = FALSE)
  m2 <- m
  m2$nq <- nq
  pi <- fit$par_internal
  if (!isTRUE(refit)) {
    ad <- if (isTRUE(m$adaptive)) .dyncop_adapt(pi, m2) else NULL
    l2 <- .dyncop_loglik(pi, m2, adapt = ad)
    return(data.frame(nq = c(m$nq, nq), loglik = c(fit$loglik, sum(l2)),
                      delta = c(0, sum(l2) - fit$loglik)))
  }
  .dyncop_check_fit(fit, warn_unreliable = FALSE)
  r <- .dyncop_run(m2, pi, fit$free, fit$control, "refit")
  new <- r$par / fit$scale
  se <- sqrt(pmax(diag(fit$vcov), 0))
  ch <- (new - fit$par) / se
  out <- data.frame(parameter = names(fit$par), estimate = unname(fit$par),
                    refit = unname(new), change_se = unname(ch), stringsAsFactors = FALSE)
  chf <- ch[fit$free]
  if (!any(is.finite(chf))) {
    message("quad_check(): the fit has no standard errors (irregular fit), so the change ",
            "cannot be expressed in standard errors; compare `estimate` and `refit`.")
    attr(out, "max_change") <- NA_real_
  } else attr(out, "max_change") <- max(abs(chf[is.finite(chf)]))
  attr(out, "nq") <- nq
  attr(out, "loglik") <- c(fit = fit$loglik, refit = r$loglik)
  out
}
