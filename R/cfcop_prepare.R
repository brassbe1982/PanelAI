# ---------------------------------------------------------------------------
# Model D (copula control function inside Model B): settings, first stage,
# rank control, designs and the internal Model B objects. Nothing here is
# exported.
#
# Architecture. The control nu_hat enters Model B's likelihood as an
# extra outcome of Gaussian margin with known parameters (mean 0, sigma = 1
# fixed, no random effect: log_sd_b fixed at -Inf, which removes it
# from the quadrature), so that
#   K = 1: B's K = 2 model (outcome, control) with the endogeneity link as the
#          pair copula; discrete rows are h(u | V) - h(um | V), continuous
#          rows f(y) c(u, V);
#   K = 2: B's K = 3 D-vine with the control as the continuous pivot (tree 1:
#          C^x_1(U_1, V), C^x_2(V, U_2); tree 2: C_theta).
# The compiled likelihood and its analytic gradient are B's. B's period
# contribution then carries the control's density phi(nu) as a factor; the
# Model D contribution has density factor 1, so log phi(nu), a
# constant, is subtracted from the log-likelihood (scores are unchanged).
# E2 (flexible control) is B's model with the control columns as
# regressors (no link copula).
# ---------------------------------------------------------------------------

# Name of the control in the internal Model B objects.
.cfcop_ctrl <- ".nu"

# Model D entries of `control` (the others are Model B's, .mcop_control()).
.cfcop_control_default <- list(allow_ties = FALSE, link_rotation = 0, diag_R = 199L,
                               h_nu = 1e-5, boot_seed = NULL)

.cfcop_links <- c("gaussian", "frank", "clayton", "gumbel")

.cfcop_est_label <- c(E1 = "E1 (copula only; sensitivity analysis)",
                      E2 = "E2 (instruments with a flexible control)",
                      E3 = "E3 (joint: instruments and copula)",
                      E4 = "E4 (augmented copula: instruments in the outcome)")

# Validated settings of a fit (also used by the bootstrap to rerun the whole
# procedure on resampled data).
.cfcop_spec <- function(formula, formulas, id, time, endog, instruments, include_instruments,
                        flexible_control, margins, link, copula, rotation, cf, rank_by,
                        cre_ti, re, method, nq, adaptive, n_starts, seed, fixed, e2_knots,
                        control, K) {
  if (is.null(endog) || !is.character(endog) || length(endog) != 1L)
    stop("`endog` must name one endogenous regressor (a column of the data).", call. = FALSE)
  if (!is.null(instruments) && (!is.character(instruments) || !length(instruments)))
    stop("`instruments` must be a character vector of variable names.", call. = FALSE)
  if (endog %in% instruments)
    stop("The endogenous regressor cannot be an instrument.", call. = FALSE)
  if (!identical(cf, "within"))
    stop("Only cf = \"within\" is implemented: the pooled control (first-stage residual ",
         "with the regressor's entity effect) is not offered.",
         call. = FALSE)
  rank_by <- match.arg(rank_by, c("Ti", "pooled"))
  cre_ti <- match.arg(cre_ti, c("none", "intercept", "interact"))
  re <- match.arg(re, c("correlated", "diagonal"))
  method <- match.arg(method, c("ifm", "ml"))
  if (is.null(margins)) stop("`margins` is required for model \"cfcopula\".", call. = FALSE)
  if (length(margins) != K)
    stop("`margins` has length ", length(margins), " but there are ", K, " outcome(s).",
         call. = FALSE)
  bad <- setdiff(margins, .mcop_margins)
  if (length(bad)) stop("Unknown margin(s): ", paste(bad, collapse = ", "), ".", call. = FALSE)
  if (K > 2L)
    stop("Model D is implemented for one or two outcomes (K = 3 is not implemented).",
         call. = FALSE)
  if (!is.character(link) || length(link) != 1L || !link %in% .cfcop_links)
    stop("`link` must be one of ", paste0("\"", .cfcop_links, "\"", collapse = ", "),
         " (the t family is not available for the link).", call. = FALSE)
  if (!is.character(copula) || length(copula) != 1L ||
      !copula %in% c("independence", "gaussian", "frank", "clayton", "gumbel"))
    stop("`copula` (the period copula given the control, K = 2) must be one of ",
         "\"independence\", \"gaussian\", \"frank\", \"clayton\", \"gumbel\".", call. = FALSE)
  if (isTRUE(include_instruments) && isTRUE(flexible_control))
    stop("`include_instruments = TRUE` (E4) and `flexible_control = TRUE` (E2) are ",
         "different estimators; choose one.", call. = FALSE)
  estimator <- if (is.null(instruments)) "E1" else if (isTRUE(flexible_control)) "E2" else
    if (isTRUE(include_instruments)) "E4" else "E3"
  if (is.null(instruments) && (isTRUE(flexible_control) || isTRUE(include_instruments)))
    stop(if (isTRUE(flexible_control)) "E2 (flexible control) is identified by the exclusion of the instruments only and needs `instruments`."
         else "E4 (`include_instruments = TRUE`) needs `instruments`.", call. = FALSE)
  if (!isTRUE(adaptive) && !isTRUE(control$allow_nonadaptive))
    stop("`adaptive = FALSE` is allowed only with control$allow_nonadaptive = TRUE (tests).",
         call. = FALSE)
  .mcop_check_fixed(fixed)   # finite values; -Inf only for a log_sd_b
  e2_knots <- as.integer(e2_knots)
  if (length(e2_knots) != 1L || is.na(e2_knots) || e2_knots < 1L)
    stop("`e2_knots` must be a positive integer.", call. = FALSE)
  if (!is.list(control)) stop("`control` must be a list.", call. = FALSE)
  dctl <- .cfcop_control_default
  mine <- intersect(names(control), names(dctl))
  dctl[mine] <- control[mine]
  bctl <- .mcop_control(control[setdiff(names(control), names(dctl))])
  .cfcop_no_outcome_rhs(formula, formulas, instruments)
  lrot <- dctl$link_rotation
  if (!lrot %in% c(0, 90, 180, 270) || (lrot != 0 && !link %in% c("clayton", "gumbel")))
    stop("`control$link_rotation` must be 0, 90, 180 or 270 (Clayton and Gumbel links only).",
         call. = FALSE)
  list(formula = formula, formulas = formulas, id = id, time = time, endog = endog,
       instruments = instruments, estimator = estimator, linked = estimator != "E2",
       margins = margins, K = K, link = link, link_rotation = lrot, copula = copula,
       rotation = rotation, rank_by = rank_by, cre_ti = cre_ti, re = re,
       method = if (K == 1L) "ml" else method, method_arg = method,
       nq = if (is.null(nq)) 7L else as.integer(nq), adaptive = adaptive,
       n_starts = .mcop_nstarts(n_starts, FALSE), seed = seed, fixed = fixed,
       e2_knots = e2_knots, dctl = dctl, control = bctl)
}

# An outcome among the regressors of an outcome equation, or among the
# instruments, is
# refused, and there is no opt-in. Model D takes every regressor other than
# `endog` as exogenous: the outcome would enter the first stage of the
# endogenous regressor (so that the control is built from a residual that
# contains the outcome), and its entity mean would enter every equation,
# its own included (that equation then degenerates into a within
# transformation). No method makes such a fit coherent, so it is refused
# rather than returned as regular. The comparison is by
# variable name (all.vars()), as in .mcop_recursive(): a transformation of an
# outcome on either side counts, a lag stored in another column does not.
# `formula`: the cbind() or one-outcome formula; `formulas`: the list form.
.cfcop_no_outcome_rhs <- function(formula, formulas, instruments) {
  if (!inherits(formula, "formula") || length(formula) != 3L) return(invisible(NULL))
  yv <- unique(all.vars(formula[[2L]]))
  fl <- if (is.null(formulas)) list(formula) else formulas
  rv <- unique(unlist(lapply(fl, function(f)
    if (inherits(f, "formula")) all.vars(f[[length(f)]]) else character(0))))
  in_rhs <- intersect(yv, rv)
  in_inst <- intersect(yv, instruments)
  if (!length(in_rhs) && !length(in_inst)) return(invisible(NULL))
  bq <- function(v) paste0("`", v, "`", collapse = ", ")
  where <- c(if (length(in_rhs)) paste0(bq(in_rhs), " among the regressors of an outcome equation"),
             if (length(in_inst)) paste0(bq(in_inst), " among the instruments"))
  stop("panel_cfcop(): an outcome is on the right-hand side (", paste(where, collapse = "; "),
       "). Model D takes every regressor other than `endog`, and every instrument, as ",
       "exogenous: an outcome there would enter the first stage of the endogenous regressor, ",
       "and its entity mean would enter every equation. No method of panel_cfcop() makes such ",
       "a fit coherent, so the formula is refused (there is no opt-in). A triangular system ",
       "of outcomes is the case of `formula` in ?panel_mcopula.", call. = FALSE)
}

# Union of per-outcome formulas into one cbind() formula (as panel_mcopula()).
.cfcop_union_formula <- function(formulas) {
  ok <- vapply(formulas, function(f) inherits(f, "formula") && length(f) == 3L, NA)
  if (!length(formulas) || !all(ok))
    stop("`formula` must be a formula or a list of two-sided formulas.", call. = FALSE)
  yn <- vapply(formulas, function(f) {
    v <- all.vars(f[[2L]])
    if (length(v) != 1L || !is.name(f[[2L]]))
      stop("Each formula of the list must have a single variable as response.", call. = FALSE)
    v
  }, "")
  if (anyDuplicated(yn)) stop("The responses of the formulas must differ.", call. = FALSE)
  rhs <- unique(unlist(lapply(formulas, function(f) attr(stats::terms(f), "term.labels"))))
  resp <- if (length(yn) == 1L) as.name(yn) else as.call(c(as.name("cbind"), lapply(yn, as.name)))
  rhs_expr <- if (length(rhs)) paste(rhs, collapse = " + ") else "1"
  stats::as.formula(paste(deparse(resp), "~", rhs_expr), env = environment(formulas[[1L]]))
}

# ---- first stage and control --------------------------------------------------

# Ranks within groups (average ranks for ties) over all rows of each group:
# V = rank / (n_G + 1), nu = qnorm(V) (Breitung et al. 2024,
# eq. 2.3).
.cfcop_rank_control <- function(xdd, grp) {
  V <- numeric(length(xdd))
  for (gv in unique(grp)) {
    r <- which(grp == gv)
    V[r] <- rank(xdd[r], ties.method = "average") / (length(r) + 1)
  }
  list(V = V, nu = stats::qnorm(V))
}

# Two values `a <= b` are the same value when they differ by at most
# .cfcop_tie_tol times the largest of |a|, |b| and `scale`: equal up to
# rounding error. rank() ties exact equality only, and the first-stage
# residuals of two rows with the same data are equal up to rounding error,
# not bit for bit, so the diagnostics need a tolerance; it is relative to
# the two values compared, so that one extreme value does not make the
# resolution coarse (rounding to a fixed number of decimals of the largest
# absolute value would let distinct residuals of a large panel collide:
# 0.4% to 0.9% of spurious ties with N = 5000 and one value 1e4 to 1e7
# times the others).
.cfcop_tie_tol <- 1e-10
.cfcop_same <- function(a, b, scale) (b - a) <= .cfcop_tie_tol * pmax(abs(a), abs(b), scale)

# A robust scale of `v` (the floor of the tolerance for values near zero):
# the median absolute deviation, which one extreme value does not move; the
# mean absolute deviation when more than half of the values are equal.
.cfcop_scale <- function(v) {
  s <- stats::mad(v)
  if (!is.finite(s) || s <= 0) s <- mean(abs(v - stats::median(v)))
  if (is.finite(s)) s else 0
}

# Share of the rows whose value of `v` is shared with another row of the
# same rank group: the ties of the quantity that is
# ranked, up to rounding error (.cfcop_same(); a row is tied when its
# neighbour below or above in the sorted group is the same value). Values
# that rank() sees as different by rounding error only get adjacent ranks in
# place of their average, which moves the control by 1 / (n_G + 1) at most.
.cfcop_tie_share <- function(v, grp = NULL, scale = .cfcop_scale(v)) {
  if (!length(v)) return(0)
  if (is.null(grp)) grp <- rep(0L, length(v))
  tied <- logical(length(v))
  for (gv in unique(grp)) {
    i <- which(grp == gv)
    if (length(i) < 2L) next
    o <- i[order(v[i])]
    lo <- o[-length(o)]
    hi <- o[-1L]
    eq <- .cfcop_same(v[lo], v[hi], scale)
    tied[lo[eq]] <- TRUE
    tied[hi[eq]] <- TRUE
  }
  mean(tied)
}

# Number of distinct values of `v` up to rounding error (.cfcop_same()).
.cfcop_n_distinct <- function(v, scale = .cfcop_scale(v)) {
  if (length(v) < 2L) return(length(v))
  o <- sort(v)
  1L + sum(!.cfcop_same(o[-length(o)], o[-1L], scale))
}

# A discrete regressor is refused, with or without
# control$allow_ties, and a regressor is discrete when it takes at most this
# many distinct values, or when its within-entity variation does, counted
# independently of the length of the panel.
# Implementation details: the
# statistic that makes the count independent of the length of the panel
# (below), its tolerance, and the condition that some of the values are
# shared. The number is a convention (atoms of the
# conditional law of the regressor); heaping in a large panel is the
# business of the 1% rule, so the number does not grow with the sample.
.cfcop_discrete_max <- 10L

# The count for the within-entity variation: the distinct values,
# over all rows, of the deviation of x from the smallest value of its
# entity, x_it - min_s x_is. The first stage is a within regression, so the
# variation of the regressor that matters is its within variation: an entity
# level plus a binary switch (a price common to a market plus a promotion)
# has about as many values as rows and a binary within variation, and a
# level plus a trend (age, experience) has as many values as rows and a
# within variation that is the calendar. The deviations from the entity
# mean would not do: their values depend
# on the number of periods (j / T_i for a switch), so that the count of a
# switch would be 2 T - 1 in a balanced panel and already 11 with T_i in {3, 4}.
# The deviations from the entity minimum do not depend on T_i or on the
# balance: 2 values for a switch of common size, as many as there are waves
# for a level plus a trend, and n - N + 1 for a regressor without a tie in
# its within variation (the minimum of each entity gives 0).
# Deviations that are equal in exact arithmetic differ by the rounding
# errors of the data, a few units in the last place of the level of x
# (a + 0.1 - a is not 0.1): the tolerance is therefore the larger of the
# relative one of .cfcop_same() and .cfcop_ulps units in the last place of
# max |x|. That floor is used only while it is small against the variation
# of the deviations (at most 1e-3 of their robust scale, that is, a level up
# to about 4e9 times the within variation). Beyond that the data cannot
# tell a deviation from a rounding error, and the count falls back on the
# relative tolerance, which can only raise it: the count never calls a
# continuous regressor discrete because of its level.
.cfcop_ulps <- 1e3
.cfcop_n_distinct_within <- function(x, g, Ti) {
  w <- x - stats::ave(x, g, FUN = min)
  s <- .cfcop_scale(w)
  floor_abs <- .cfcop_ulps * .Machine$double.eps * max(abs(x))
  .cfcop_n_distinct(w, if (floor_abs <= 1e-3 * s) max(s, floor_abs / .cfcop_tie_tol) else s)
}

# Group of each row for the ranks: T_i (rank_by = "Ti") or one group.
.cfcop_groups <- function(Ti_row, rank_by) {
  if (rank_by == "Ti") as.integer(Ti_row) else rep(0L, length(Ti_row))
}

# Within least squares of x on the within-transformed first-stage regressors.
.cfcop_within_ols <- function(xt, Zt) {
  if (!ncol(Zt)) return(list(coef = numeric(0), resid = xt))
  q <- qr(Zt, tol = 1e-9)
  b <- qr.coef(q, xt)
  b[is.na(b)] <- 0
  list(coef = b, resid = as.vector(qr.resid(q, xt)))
}

# Cubic B-spline basis of the within residual: five
# interior knots (e2_knots) at quantiles, boundary knots at the range, one
# column dropped (splines::bs without intercept). Values outside the
# boundary (bootstrap and derivative steps only) are extended linearly with
# the derivative of the basis at the boundary knot (clipping would make the
# central difference of Bx one-sided and halved at the two boundary
# rows).
.cfcop_bs <- function(x, knots, bknots) {
  xc <- pmin(pmax(x, bknots[1L]), bknots[2L])
  B <- splines::bs(xc, knots = knots, degree = 3L, Boundary.knots = bknots, intercept = FALSE)
  B <- unclass(B)[, , drop = FALSE]
  attributes(B) <- list(dim = dim(B))
  out <- which(x != xc)
  if (length(out)) {
    ak <- sort(c(rep(bknots, 4L), knots))
    D <- splines::splineDesign(ak, xc[out], ord = 4L, derivs = rep(1L, length(out)),
                               outer.ok = TRUE)[, -1L, drop = FALSE]
    B[out, ] <- B[out, , drop = FALSE] + D * (x[out] - xc[out])
  }
  colnames(B) <- paste0("cf.bs", seq_len(ncol(B)))
  B
}

# ---- the estimation sample, first stage, control and designs ----------------

.cfcop_prepare <- function(data, spec) {
  notes <- character(0)
  K <- spec$K
  inst <- spec$instruments
  f0 <- spec$formula
  rhs0 <- attr(stats::terms(f0), "term.labels")
  f_aug <- if (length(inst)) stats::as.formula(
    paste(deparse(f0[[2L]], width.cutoff = 500L), "~",
          paste(c(if (length(rhs0)) rhs0 else "1", inst), collapse = " + ")),
    env = environment(f0)) else f0
  fs <- panel_frame(f_aug, data, spec$id, spec$time, multivariate = TRUE)
  # entities with one period have no within residual
  if (any(fs$Ti == 1L)) {
    nd <- sum(fs$Ti == 1L)
    keep <- fs$entity_ids[fs$Ti >= 2L]
    if (!length(keep))
      stop("Every entity has one period: Model D needs T_i >= 2 (no within residual).",
           call. = FALSE)
    d2 <- fs$data[fs$data[[fs$id]] %in% keep, , drop = FALSE]
    fs <- panel_frame(f_aug, d2, fs$id, fs$time, multivariate = TRUE)
    notes <- c(notes, sprintf(paste0("%d entit%s with one period dropped (no within ",
                                     "residual)."), nd,
                              if (nd == 1L) "y" else "ies"))
  }
  if (fs$N < 2L) stop("Model D needs at least two entities.", call. = FALSE)
  g <- fs$g
  Ti <- fs$Ti
  Ti_row <- Ti[g]
  Y0 <- fs$Y
  ynames <- colnames(Y0)
  if (is.null(ynames) || anyDuplicated(ynames)) {
    ynames <- paste0("y", seq_len(K))
    colnames(Y0) <- ynames
  }
  if (.cfcop_ctrl %in% ynames) stop("An outcome may not be named `.nu`.", call. = FALSE)
  oc <- .mcop_check_outcomes(Y0, spec$margins)
  # per-outcome formulas (E4: the instruments enter the outcome)
  fl <- if (is.null(spec$formulas)) rep(list(f0), K) else spec$formulas
  # (one-sided: .mcop_designs() uses the right-hand side only)
  fk <- lapply(seq_len(K), function(k) {
    f1 <- stats::formula(stats::delete.response(stats::terms(fl[[k]])))
    if (spec$estimator == "E4")
      f1 <- stats::update(f1, stats::as.formula(paste("~ . +", paste(inst, collapse = " + "))))
    environment(f1) <- environment(fl[[k]])
    f1
  })
  if (length(inst)) {
    vin <- unique(unlist(lapply(fl, function(f) all.vars(stats::delete.response(stats::terms(f))))))
    if (any(inst %in% vin))
      stop("Instrument(s) ", paste(intersect(inst, vin), collapse = ", "), " are regressors ",
           "of the outcome equation; excluded instruments must not enter the formula (use ",
           "include_instruments = TRUE for E4).", call. = FALSE)
  }
  ds <- .mcop_designs(fs, fk, spec$margins, "mundlak", "all", spec$cre_ti, spec$re)
  notes <- c(notes, ds$notes)
  x_name <- spec$endog
  # the endogenous regressor: a plain numeric column of at least one equation
  inx <- vapply(ds$recipe, function(r) x_name %in% r$base, NA)
  if (!any(inx))
    stop("The endogenous regressor `", x_name, "` must be a regressor (a column) of at least ",
         "one outcome equation.", call. = FALSE)
  for (k in seq_len(K)) {
    ci <- ds$recipe[[k]]$colinfo
    if (is.null(ci)) next
    for (cn in setdiff(names(ci), x_name)) if (x_name %in% ci[[cn]]$data)
      stop("`", x_name, "` enters the column `", cn, "` (an interaction or a transformation); ",
           "Model D needs the endogenous regressor to enter linearly in its own column.",
           call. = FALSE)
  }
  x <- fs$data[[x_name]]
  if (is.null(x) || !is.numeric(x))
    stop("The endogenous regressor `", x_name, "` must be a numeric column of the data.",
         call. = FALSE)
  # ties of the regressor
  tie_share <- mean(duplicated(x) | duplicated(x, fromLast = TRUE))
  # Ties of the regressor itself (a continuous regressor is needed for the
  # control, and values shared by many rows are evidence against that also
  # where the residuals differ).
  # The control is built from the ranks of the first-stage within residual,
  # so the diagnostic of the override is the tie share of that residual,
  # computed after the first stage (below): it says whether the ranks of
  # the control are tied. The tie share of the deviations of the regressor
  # from its entity mean (within_tf(); not the deviations from the entity
  # minimum, which are counted for the refusal) is
  # given as information; it is a proxy for the ties of the
  # residual only when the first-stage regressors do not separate the rows
  # (a regressor shared by two entities has tied deviations and, with
  # an instrument, no tied residual). Under the override a warning is given.
  xw <- within_tf(x, g, Ti)
  xw <- signif(xw, 10)
  tie_within <- mean(duplicated(xw) | duplicated(xw, fromLast = TRUE))
  n_distinct <- length(unique(x))
  n_distinct_w <- .cfcop_n_distinct_within(x, g, Ti)
  # A discrete regressor is refused also under the override. The
  # first-stage residual of a regressor with few values is a step function
  # of the first stage, and the model (a continuous endogenous regressor)
  # does not hold; discrete endogenous regressors are not implemented and
  # get an informative error. The threshold is that of the word "discrete"
  # (.cfcop_discrete_max values of the regressor, or of its deviations from
  # the smallest value of its entity; one value of these deviations is a
  # regressor without within variation, which has its own message below).
  # Few values say something only when some of them
  # are shared, so each count is compared with the count of a regressor
  # without ties: the number of rows for the values, and n - N + 1 for the
  # deviations (one zero for each entity), so that a tied binary regressor
  # is refused also in a small sample.
  # The refusal does not depend on the tie rule, and
  # the within rule stops regressors without any tie of their values (a
  # level plus a trend, a level plus a common step); this is meant (their
  # within variation is deterministic, as for a_i + t), and the message
  # names the override only where the tie rule would have fired. The
  # refusal comes before the tie rule, whose message offers an override
  # that does not apply here.
  # The decision is made on the estimation sample, not on a
  # bootstrap sample (spec$resample), which can lose the entities that
  # carry some of the values; a replication must not fail for a regressor
  # that the estimation sample accepted.
  dmax <- .cfcop_discrete_max
  disc_x <- n_distinct <= dmax && n_distinct < length(x)
  disc_w <- n_distinct_w >= 2L && n_distinct_w <= dmax &&
    n_distinct_w < length(x) - length(Ti) + 1L
  if ((disc_x || disc_w) && !isTRUE(spec$resample))
    stop("The endogenous regressor `", x_name, "` ",
         if (disc_x && n_distinct == 2L) "is binary (two distinct values)"
         else if (disc_x) sprintf("is discrete (%d distinct values in %d rows)", n_distinct,
                                  length(x))
         else sprintf(paste0("is discrete within entities (its deviations from the smallest ",
                             "value of its entity take %d distinct values; the regressor takes ",
                             "%d in %d rows)"), n_distinct_w, n_distinct, length(x)),
         ". The copula control needs a continuous endogenous regressor; a ",
         "discrete endogenous regressor is not implemented. A regressor is refused as discrete ",
         "when it takes ", dmax, " or fewer distinct values, or when its deviations from the ",
         "smallest value of its entity do, as those of a level plus a switch or of a level ",
         "plus a trend (age, experience)",
         if (tie_share > 0.01) "; control$allow_ties does not apply to such a regressor",
         ".", call. = FALSE)
  warns <- character(0)
  tie_msg <- NULL
  if (tie_share > 0.01) {
    msg <- sprintf(paste0("the copula control needs a continuous endogenous regressor (ties: ",
                          "%.1f%% of rows share a value; %.1f%% of the deviations of ",
                          "the regressor from its entity mean do)"),
                   100 * tie_share, 100 * tie_within)
    if (!isTRUE(spec$dctl$allow_ties)) stop(msg, ". Override: control$allow_ties = TRUE.",
                                            call. = FALSE)
    notes <- c(notes, paste0("Ties allowed (control$allow_ties): ", msg,
                             "; ties broken by average ranks."))
    tie_msg <- msg
  }
  if (max(abs(within_tf(x, g, Ti))) <= sqrt(.Machine$double.eps) * max(abs(x - mean(x))))
    stop("The endogenous regressor does not vary within entities.", call. = FALSE)
  # first-stage regressors: the time-varying exogenous columns of the
  # outcome equations (union) and the instruments
  zc <- list()
  for (k in seq_len(K)) {
    tv <- setdiff(ds$recipe[[k]]$tv, c(x_name, if (spec$estimator == "E4") inst))
    for (cn in setdiff(tv, names(zc))) zc[[cn]] <- ds$W[[k]][, cn]
  }
  Zx <- if (length(zc)) do.call(cbind, zc) else matrix(0, fs$n, 0L)
  if (length(zc)) colnames(Zx) <- names(zc)
  Q <- matrix(0, fs$n, 0L)
  if (length(inst)) {
    Q <- vapply(inst, function(v) {
      q <- fs$data[[v]]
      if (!is.numeric(q)) stop("Instrument `", v, "` must be numeric.", call. = FALSE)
      as.numeric(q)
    }, numeric(fs$n))
    Q <- matrix(Q, fs$n, length(inst), dimnames = list(NULL, inst))
    tq <- time_invariant(Q, g, Ti)
    if (any(tq))
      stop("Instrument(s) ", paste(inst[tq], collapse = ", "), " do not vary within ",
           "entities (the excluded instruments must be time-varying).", call. = FALSE)
  }
  Zfs <- if (spec$estimator == "E1") Zx else cbind(Zx, Q)
  Zt <- within_tf(Zfs, g, Ti)
  if (ncol(Zt)) {
    keep <- apply(abs(Zt), 2L, max) > 1e-10 * pmax(1, apply(abs(Zfs), 2L, max))
    Zt <- Zt[, keep, drop = FALSE]
    if (ncol(Zt)) {
      qz <- qr(Zt, tol = 1e-9)
      if (qz$rank < ncol(Zt)) {
        kk <- sort(qz$pivot[seq_len(qz$rank)])
        notes <- c(notes, paste0("First stage: collinear column(s) dropped: ",
                                 paste(colnames(Zt)[-kk], collapse = ", "), "."))
        Zt <- Zt[, kk, drop = FALSE]
      }
    }
  }
  if (length(inst) && !all(inst %in% colnames(Zt)))
    stop("Instrument(s) ", paste(setdiff(inst, colnames(Zt)), collapse = ", "),
         " are collinear with the exogenous regressors in the first stage.", call. = FALSE)
  xt <- as.vector(within_tf(x, g, Ti))
  fsr <- .cfcop_within_ols(xt, Zt)
  xdd <- fsr$resid
  grp <- .cfcop_groups(Ti_row, spec$rank_by)
  # The ties of what is ranked (within the rank groups). A discrete
  # regressor (few distinct values of x or of its within deviations) is
  # refused above, whatever the ranks: an exogenous regressor or an
  # instrument in the first stage makes the residuals of a five-valued
  # regressor all different. The warning of the override has two cases.
  # (1) Tied residuals: the ranks of the control are tied. (2) Otherwise:
  # the ranks are hardly affected, and continuity remains an assumption.
  tie_resid <- .cfcop_tie_share(xdd, grp)
  if (!is.null(tie_msg)) {
    cnt <- sprintf(paste0("the regressor takes %d distinct values in %d rows, its ",
                          "deviations from the smallest value of its entity %d"),
                   n_distinct, length(x), n_distinct_w)
    warns <- c(warns, paste0(
      "Ties allowed (control$allow_ties): ", tie_msg, "; ties broken by average ranks. ",
      if (tie_resid > 0.01) sprintf(paste0(
        "%.1f%% of the first-stage within residuals, which are ranked, share their value ",
        "with another row of their rank group: the ranks of the control are tied (%s), and ",
        "the control is not the rank transform of a continuous variable."),
        100 * tie_resid, cnt)
      else sprintf(paste0(
        "The first-stage within residuals, which are ranked, are not tied (%.1f%% of them ",
        "share a value; %s), so the ranks of the control are hardly affected; the continuity ",
        "of the regressor that identification needs is still an assumption, and values ",
        "shared by many rows speak against it."), 100 * tie_resid, cnt)))
  }
  # a warning for this case
  if (spec$rank_by == "pooled" && length(unique(Ti)) > 1L)
    warning(paste0("rank_by = \"pooled\" in an unbalanced panel: the distribution ",
                   "of the within residual depends on T_i; ranks ",
                   "by T_i group are the default."), call. = FALSE)
  ctl <- .cfcop_rank_control(xdd, grp)
  nu <- ctl$nu
  nubar <- as.vector(gmean(nu, g, Ti))
  has_meannu <- max(abs(nubar)) > 1e-10
  if (!has_meannu)
    notes <- c(notes, paste0("The Mundlak mean of the control is identically zero (every ",
                             "entity has T_i = 2): column mean.nu dropped."))
  # E2 basis
  knots <- bknots <- NULL
  Bs <- NULL
  if (spec$estimator == "E2") {
    m <- spec$e2_knots
    knots <- unname(stats::quantile(xdd, probs = seq_len(m) / (m + 1), type = 7))
    bknots <- range(xdd)
    Bs <- .cfcop_bs(xdd, knots, bknots)
  }
  # control columns of every outcome design
  # E2's design also carries the Mundlak
  # means of its control columns (mean.nu and mean.cf.bs<j>, besides
  # cf.nu and cf.bs<j>). Reason: they are time-varying regressors, and
  # with every Mundlak mean the Gaussian ML estimate equals the within
  # least-squares estimate, the estimator of the header
  # checks; without them the flexible control is
  # not purged of the entity effect.
  W <- ds$W
  rec <- ds$recipe
  for (k in seq_len(K)) {
    reserved <- c("mean.nu", "cf.nu", grep("^(mean\\.)?cf\\.bs[0-9]+$", colnames(W[[k]]),
                                           value = TRUE))
    if (any(colnames(W[[k]]) %in% c("mean.nu", "cf.nu")) || length(reserved) > 2L)
      stop("Column names mean.nu, cf.nu and cf.bs<j> are reserved for the control; rename ",
           "the regressor.", call. = FALSE)
    add <- list()
    if (spec$estimator == "E2") {
      add[["cf.nu"]] <- nu
      if (has_meannu) add[["mean.nu"]] <- nubar
      for (j in seq_len(ncol(Bs))) add[[colnames(Bs)[j]]] <- Bs[, j]
      Mb <- gmean(Bs, g, Ti)
      for (j in seq_len(ncol(Bs))) add[[paste0("mean.", colnames(Bs)[j])]] <- Mb[, j]
    } else if (has_meannu) add[["mean.nu"]] <- nubar
    Wk <- W[[k]]
    intc <- rec[[k]]$intercept
    chk <- function(M) qr(if (intc) M else cbind(1, M), tol = 1e-7)$rank
    need <- chk(Wk)
    dropped <- character(0)
    for (nm in names(add)) {
      M2 <- cbind(Wk, add[[nm]])
      if (chk(M2) == need + 1L) {
        Wk <- M2
        colnames(Wk)[ncol(Wk)] <- nm
        need <- need + 1L
      } else dropped <- c(dropped, nm)
    }
    if (length(dropped))
      notes <- c(notes, paste0("Equation ", k, ": collinear control column(s) dropped: ",
                               paste(dropped, collapse = ", "), "."))
    newc <- setdiff(colnames(Wk), colnames(W[[k]]))
    s <- apply(Wk[, newc, drop = FALSE], 2L, stats::sd)
    s[!is.finite(s) | s == 0] <- 1
    rec[[k]]$scale <- c(rec[[k]]$scale, s)
    rec[[k]]$columns <- colnames(Wk)
    rec[[k]]$control_cols <- newc
    W[[k]] <- Wk
  }
  r2 <- 1 - sum(xdd^2) / sum(xt^2)
  pos <- stats::ave(seq_len(fs$n), g, FUN = seq_along)
  list(fs = fs, data = fs$data, K = K, Y = oc$Y, Y0 = Y0, oc = oc, ynames = ynames,
       margins = spec$margins, W = W, recipe = rec, g = g, Ti = Ti, N = fs$N, n = fs$n,
       pos = as.integer(pos), x = x, xt = xt, Zt = Zt, pi = fsr$coef, xdd = xdd,
       r2_within = r2, grp = grp, V = ctl$V, nu = nu, nubar = nubar,
       has_meannu = has_meannu, knots = knots, bknots = bknots, tie_share = tie_share,
       tie_share_within = tie_within, tie_share_resid = tie_resid,
       n_distinct_x = n_distinct, n_distinct_within = n_distinct_w, warns = warns,
       estimator = spec$estimator, notes = notes, formulas_k = fk, inst = inst)
}

# Internal-scale designs of the outcomes.
.cfcop_Wsc <- function(prep) {
  lapply(seq_len(prep$K), function(k) sweep(prep$W[[k]], 2L, prep$recipe[[k]]$scale, "/"))
}

# ---- internal Model B objects ---------------------------------------------------
#
# jm: the joint model; um[[k]]: the model of IFM step 1 for outcome k (K = 1:
# um[[1]] is jm); uni / uni0: univariate random-effects / pooled models of
# outcome k (start values). For the linked estimators the step-1
# model of outcome 2 has the order (control, outcome), so that its pair
# copula is C^x_2(V, U_2), the tree-1b copula of the joint vine.
.cfcop_models <- function(prep, spec) {
  K <- prep$K
  n <- prep$n
  g <- prep$g
  Wsc <- .cfcop_Wsc(prep)
  Y <- prep$Y
  mg <- spec$margins
  J <- prep$oc$J
  nq <- spec$nq
  ad <- spec$adaptive
  ctrl <- .cfcop_ctrl
  Z0 <- matrix(0, n, 0L)
  lf <- spec$link
  lr <- spec$link_rotation
  if (spec$linked) {
    mk2 <- function(Yk, Wk, mk, Jk) .mcop_model(Yk, Wk, g, mk, copula = lf, rotation = lr,
                                                re = "diagonal", nq = nq, adaptive = ad, J = Jk)
    if (K == 1L) {
      Y1 <- cbind(Y[, 1L], prep$nu)
      colnames(Y1) <- c(prep$ynames, ctrl)
      jm <- mk2(Y1, list(Wsc[[1L]], Z0), c(mg, "gaussian"), c(J, NA_integer_))
      um <- list(jm)
    } else {
      Yj <- cbind(Y, prep$nu)
      colnames(Yj) <- c(prep$ynames, ctrl)
      cop <- if (lf == "gaussian" && spec$copula == "gaussian" && lr == 0 &&
                 all(spec$rotation == 0)) "gaussian" else
        list(tree1a = lf, tree1b = lf, tree2 = spec$copula)
      rot <- c(tree1a = lr, tree1b = lr, tree2 = spec$rotation[1L])
      jm <- .mcop_model(Yj, list(Wsc[[1L]], Wsc[[2L]], Z0), g, c(mg, "gaussian"),
                        copula = cop, rotation = rot, pivot = 3L, re = spec$re, nq = nq,
                        adaptive = ad, J = c(J, NA_integer_))
      Y1 <- cbind(Y[, 1L], prep$nu)
      colnames(Y1) <- c(prep$ynames[1L], ctrl)
      Y2 <- cbind(prep$nu, Y[, 2L])
      colnames(Y2) <- c(ctrl, prep$ynames[2L])
      um <- list(mk2(Y1, list(Wsc[[1L]], Z0), c(mg[1L], "gaussian"), c(J[1L], NA_integer_)),
                 mk2(Y2, list(Z0, Wsc[[2L]]), c("gaussian", mg[2L]), c(NA_integer_, J[2L])))
    }
  } else {
    jm <- .mcop_model(Y, Wsc, g, mg, copula = if (K == 2L) spec$copula else "gaussian",
                      rotation = spec$rotation, re = if (K == 1L) "correlated" else spec$re,
                      nq = nq, adaptive = ad, J = J)
    um <- if (K == 1L) list(jm) else lapply(seq_len(K), function(k)
      .mcop_model(Y[, k, drop = FALSE], list(Wsc[[k]]), g, mg[k], re = "correlated",
                  nq = max(7L, nq), adaptive = ad, J = J[k]))
  }
  uni <- lapply(seq_len(K), function(k)
    .mcop_model(Y[, k, drop = FALSE], list(Wsc[[k]]), g, mg[k], re = "correlated",
                nq = max(7L, nq), adaptive = ad, J = J[k]))
  uni0 <- lapply(seq_len(K), function(k)
    .mcop_model(Y[, k, drop = FALSE], list(Wsc[[k]]), g, mg[k], re = "none", J = J[k]))
  out <- list(jm = jm, um = um, uni = uni, uni0 = uni0)
  out$map_j <- .cfcop_name_map(jm, spec, "joint")
  out$map_u <- lapply(seq_len(K), function(k) .cfcop_name_map(um[[k]], spec, "step1", k))
  out$fixed_j <- .cfcop_fixed_ctrl(jm)
  out$fixed_u <- lapply(um, .cfcop_fixed_ctrl)
  out
}

# Internal parameters fixed by the construction: the control's
# sigma (1) and random effect (none), and random-effect correlations with it.
.cfcop_fixed_ctrl <- function(model) {
  lay <- model$layout
  ctrl <- .cfcop_ctrl
  out <- numeric(0)
  j <- which(lay$name == paste0(ctrl, ":log_sigma"))
  if (length(j)) out[lay$name[j]] <- 0
  j <- which(lay$name == paste0(ctrl, ":log_sd_b"))
  if (length(j)) out[lay$name[j]] <- -Inf
  if (model$K == 3L) {
    j <- which(lay$type == "re_z" & lay$pair %in% c("AP", "BP.A"))
    if (length(j)) out[lay$name[j]] <- 0
  }
  out
}

# Map internal layout names -> Model D names (NA: a parameter of the control
# that is not part of the Model D vector). The link copula of
# outcome k is `cfx<k>:<par>`, the period copula given the control (K = 2)
# `cop12:<par>`.
.cfcop_name_map <- function(model, spec, role, k = 1L) {
  lay <- model$layout
  nm <- lay$name
  out <- stats::setNames(nm, nm)
  ctrl <- .cfcop_ctrl
  out[startsWith(nm, paste0(ctrl, ":"))] <- NA_character_
  if (!spec$linked) return(out)
  cp <- lay$block == "cop"
  sub_par <- function(x) sub("^[^:]*:", "", x)
  if (model$K == 2L) {
    kk <- if (role == "joint") 1L else k
    out[cp] <- paste0("cfx", kk, ":", sub_par(nm[cp]))
    out[lay$type == "re_z"] <- NA_character_
  } else {
    out[cp & lay$pair %in% "tree1a"] <- paste0("cfx1:", sub_par(nm[cp & lay$pair %in% "tree1a"]))
    out[cp & lay$pair %in% "tree1b"] <- paste0("cfx2:", sub_par(nm[cp & lay$pair %in% "tree1b"]))
    out[cp & lay$pair %in% "tree2"] <- paste0("cop12:", sub_par(nm[cp & lay$pair %in% "tree2"]))
    out[lay$type == "re_z" & lay$pair %in% c("AP", "BP.A")] <- NA_character_
    out[lay$type == "re_z" & lay$pair %in% "AB"] <- "re:z_12"
  }
  out
}

# Natural-scale names of the Model D layout.
.cfcop_natural_names <- function(model, map) {
  lay <- model$layout
  keep <- !is.na(map)
  nat <- lay$natural[keep]
  dn <- unname(map[keep])
  cp <- lay$block[keep] == "cop"
  nat[cp] <- paste0(sub(":.*$", "", dn[cp]), ":", sub("^[^:]*:", "", nat[cp]))
  nat[lay$type[keep] == "re_z"] <- sub("^re:z_", "re:r_", dn[lay$type[keep] == "re_z"])
  nat
}

# Scale factors of the internal parameters of a model (regressor scaling,
# rule of the data checks): coefficients carry the sd of their column, others 1.
.cfcop_scale_of <- function(model, prep) {
  lay <- model$layout
  s <- rep(1, nrow(lay))
  for (j in which(lay$type == "coef")) {
    y <- model$ynames[lay$k[j]]
    k <- match(y, prep$ynames)
    cn <- substring(lay$name[j], nchar(y) + 2L)
    s[j] <- prep$recipe[[k]]$scale[[cn]]
  }
  s
}

# The model with the control (and, for E2, the within residual of the
# spline columns) replaced by new values: the control outcome, the column
# mean.nu (recomputed: total derivative) and the E2 columns.
.cfcop_with_control <- function(model, prep, nu, xdd = NULL) {
  ctrl <- .cfcop_ctrl
  if (ctrl %in% model$ynames) model$Y[, ctrl] <- nu
  g <- prep$g
  Ti <- prep$Ti
  nubar <- NULL
  Bs <- NULL
  for (kk in seq_len(model$K)) {
    y <- model$ynames[kk]
    if (y == ctrl) next
    k <- match(y, prep$ynames)
    sc <- prep$recipe[[k]]$scale
    cn <- colnames(model$W[[kk]])
    if ("mean.nu" %in% cn) {
      if (is.null(nubar)) nubar <- as.vector(gmean(nu, g, Ti))
      model$W[[kk]][, "mean.nu"] <- nubar / sc[["mean.nu"]]
    }
    if ("cf.nu" %in% cn) model$W[[kk]][, "cf.nu"] <- nu / sc[["cf.nu"]]
    if (!is.null(xdd) && any(startsWith(cn, "cf.bs"))) {
      if (is.null(Bs)) {
        Bs <- .cfcop_bs(xdd, prep$knots, prep$bknots)
        Mb <- gmean(Bs, g, Ti)
        colnames(Mb) <- paste0("mean.", colnames(Bs))
      }
      for (c2 in intersect(cn, colnames(Bs))) model$W[[kk]][, c2] <- Bs[, c2] / sc[[c2]]
      for (c2 in intersect(cn, colnames(Mb))) model$W[[kk]][, c2] <- Mb[, c2] / sc[[c2]]
    }
  }
  model
}
