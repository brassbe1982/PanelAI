# ---------------------------------------------------------------------------
# panel_frame: estimation sample, design matrices and least squares helpers
# shared by all Model A estimators (internal, not exported).
# ---------------------------------------------------------------------------

# Entity (or period) means of the columns of M, returned at the row level.
# `g` is an integer index 1..G and `cnt` the group sizes.
gmean <- function(M, g, cnt = tabulate(g)) {
  M <- as.matrix(M)
  (rowsum(M, g, reorder = TRUE) / cnt)[g, , drop = FALSE]
}

# Within (entity-demeaned) transform. Each entity is first centred on its
# first row, so that an exactly time-invariant column gives exact zeros (no
# rounding noise, whatever its level), then demeaned.
within_tf <- function(M, g, cnt = tabulate(g)) {
  M <- as.matrix(M)
  first <- match(seq_along(cnt), g)
  D <- M - M[first[g], , drop = FALSE]
  D - gmean(D, g, cnt)
}

# Time-invariant columns: the usual rule calls a
# column time-invariant when its within transform is below sqrt(eps) in
# absolute value. That rule depends on the units of the column: a varying
# regressor in small units (x * 1e-9) would be dropped, and an invariant one
# with a large level (1e9 * w + 5e9) kept because of rounding noise. The rule
# used here is scale-invariant: the within transform is computed exactly for
# invariant columns (within_tf), and a column is time-invariant when
#   max |Q z| <= tol * max |z - mean(z)|,   tol = sqrt(.Machine$double.eps),
# i.e. its within variation is negligible relative to its total variation.
# On the test panels of Model A the classification is unchanged.
time_invariant <- function(M, g, cnt = tabulate(g),
                           tol = sqrt(.Machine$double.eps)) {
  M <- as.matrix(M)
  if (!ncol(M)) return(logical(0))
  wmax <- apply(abs(within_tf(M, g, cnt)), 2L, max)
  tot <- apply(abs(sweep(M, 2L, colMeans(M))), 2L, max)
  stats::setNames(wmax <= tol * tot, colnames(M))
}

# Build the estimation sample and the design (data rules).
# multivariate = TRUE (declared by a registered model) accepts a cbind()
# response: Y is then n x K, and the estimation sample is listwise, i.e. a
# row is used only if all K outcomes and all regressors are observed.
panel_frame <- function(formula, data, id = NULL, time = NULL,
                        multivariate = FALSE) {
  if (!inherits(formula, "formula") || length(formula) != 3L)
    stop("`formula` must be a two-sided formula, e.g. y ~ x1 + x2.", call. = FALSE)
  if (is_panel_data(data)) {
    pa <- attr(data, "panel")
    if (is.null(id)) id <- pa$id
    if (is.null(time)) time <- pa$time
    df <- unclass_panel(data)
  } else {
    if (!is.data.frame(data))
      stop("`data` must be a data frame or a panel_data object.", call. = FALSE)
    if (is.null(id) || is.null(time))
      stop("`id` and `time` are required when `data` is not a panel_data object.",
           call. = FALSE)
    df <- as.data.frame(data)
  }
  vars <- all.vars(formula)
  if ("." %in% vars)
    stop("`.` is not supported in panel formulas; list the regressors.",
         call. = FALSE)
  miss <- setdiff(vars, names(df))
  if (length(miss))
    stop("Variables not found in `data`: ", paste(miss, collapse = ", "),
         ". All model variables must be columns of `data`.", call. = FALSE)
  # Sort by id then time (panel_data() also checks duplicates).
  df <- unclass_panel(panel_data(df, id, time))
  # Estimation sample = complete cases of response(s) and regressors
  # (listwise over all outcomes of a multivariate response).
  mf0 <- stats::model.frame(formula, df, na.action = stats::na.pass)
  cc <- stats::complete.cases(mf0)
  if (!any(cc)) stop("No complete observations.", call. = FALSE)
  if (!all(cc)) {
    df <- df[cc, , drop = FALSE]
    rownames(df) <- NULL
  }
  mf <- stats::model.frame(formula, df, drop.unused.levels = TRUE,
                           na.action = stats::na.fail)
  mt <- attr(mf, "terms")
  if (!is.null(stats::model.offset(mf)))
    stop("offset() terms are not supported.", call. = FALSE)
  resp <- stats::model.response(mf)
  if (is.null(resp) || is.factor(resp) || !is.numeric(resp))
    stop("The response must be numeric.", call. = FALSE)
  Y <- NULL
  if (is.matrix(resp) && ncol(resp) > 1L) {
    if (!multivariate)
      stop("The response must be a numeric vector; this model does not accept ",
           "a multivariate (cbind) response.", call. = FALSE)
    Y <- resp
    storage.mode(Y) <- "double"
    y <- NULL
  } else {
    y <- as.vector(resp)
    if (multivariate) Y <- matrix(y, ncol = 1L,
                                  dimnames = list(NULL, deparse(formula[[2L]])))
  }
  Z <- stats::model.matrix(mt, mf)
  ctr <- attr(Z, "contrasts")
  attr(Z, "assign") <- NULL
  attr(Z, "contrasts") <- NULL
  if (!all(is.finite(if (is.null(Y)) y else Y)))
    stop("The response contains infinite values.", call. = FALSE)
  if (!all(is.finite(Z))) {
    bad <- colnames(Z)[!apply(is.finite(Z), 2L, all)]
    stop("Infinite values in regressor(s): ", paste(bad, collapse = ", "), ".",
         call. = FALSE)
  }
  ids <- df[[id]]
  tms <- df[[time]]
  g <- match(ids, unique(ids))            # 1..N in sorted order
  tlev <- sort(unique(tms))
  tix <- match(tms, tlev)                 # 1..Tn
  N <- max(g)
  Tn <- length(tlev)
  Ti <- tabulate(g, N)
  has_int <- attr(mt, "intercept") == 1L
  int_col <- if (has_int) which(colnames(Z) == "(Intercept)") else integer(0)
  # Time-invariant columns (scale-invariant rule above).
  tinv <- time_invariant(Z, g, Ti)
  nonint <- setdiff(seq_len(ncol(Z)), int_col)
  tv_cols <- nonint[!tinv[nonint]]
  ti_cols <- nonint[tinv[nonint]]
  structure(list(
    formula = formula, terms = mt, xlevels = stats::.getXlevels(mt, mf),
    contrasts = ctr,
    y = y, Y = Y, K = if (is.null(Y)) 1L else ncol(Y),
    Z = Z, g = g, tix = tix, ids = ids, times = tms,
    entity_ids = unique(ids), time_levels = tlev,
    id = id, time = time, N = N, Tn = Tn, Ti = Ti, n = nrow(Z),
    balanced = all(Ti == Tn), has_int = has_int, int_col = int_col,
    tv_cols = tv_cols, ti_cols = ti_cols,
    n_dropped_na = sum(!cc),
    # sorted estimation sample (all columns), used by multivariate models
    # with one formula per outcome (Model B)
    data = df
  ), class = "panelai_frame")
}

# Least squares with a pivoted QR. Aliased columns are dropped.
ls_fit <- function(ys, W, g = NULL, tol = 1e-7) {
  W <- as.matrix(W)
  if (ncol(W) == 0L) {
    return(list(coef = numeric(0), e = ys, W = W, XtXi = matrix(0, 0, 0),
                aliased = character(0), g = g, ys = ys))
  }
  q <- qr(W, tol = tol, LAPACK = FALSE)
  keep <- sort(q$pivot[seq_len(q$rank)])
  aliased <- colnames(W)[setdiff(seq_len(ncol(W)), keep)]
  if (length(aliased)) {
    W <- W[, keep, drop = FALSE]
    q <- qr(W, tol = tol, LAPACK = FALSE)
  }
  b <- qr.coef(q, ys)
  e <- as.vector(qr.resid(q, ys))
  XtXi <- chol2inv(qr.R(q))
  piv <- q$pivot
  XtXi[piv, piv] <- XtXi
  b <- as.vector(b)
  names(b) <- colnames(W)
  dimnames(XtXi) <- list(colnames(W), colnames(W))
  list(coef = b, e = e, W = W, XtXi = XtXi, aliased = aliased, g = g, ys = ys)
}

# Variance of a least squares fit (conventional and cluster-robust forms).
# type: "conventional", "cluster" (c = 1) or "cluster_ss" (Stata factor).
ls_vcov <- function(fit, type = "conventional", df) {
  XtXi <- fit$XtXi
  if (!length(XtXi)) return(XtXi)
  switch(type,
    conventional = sum(fit$e^2) / df * XtXi,
    cluster = ,
    cluster_ss = {
      W <- fit$W
      S <- rowsum(W * fit$e, fit$g, reorder = TRUE)
      G <- nrow(S)
      cc <- 1
      if (type == "cluster_ss") {
        if (G < 2L) stop("`cluster_ss` needs at least 2 clusters.", call. = FALSE)
        nW <- nrow(W)
        kW <- ncol(W)
        cc <- G / (G - 1) * (nW - 1) / (nW - kW)
      }
      V <- cc * XtXi %*% crossprod(S) %*% XtXi
      dimnames(V) <- dimnames(XtXi)
      V
    },
    stop("Unknown variance type `", type, "`.", call. = FALSE))
}

vcov_types <- c("conventional", "cluster", "cluster_ss")

check_vcov_type <- function(vcov) {
  if (!is.character(vcov) || length(vcov) != 1L || !vcov %in% vcov_types)
    stop("`vcov` must be one of \"conventional\", \"cluster\", \"cluster_ss\".",
         call. = FALSE)
  vcov
}

# Number of connected components of the bipartite entity-period graph.
n_components <- function(g, tix) {
  N <- max(g)
  lab <- seq_len(N)
  repeat {
    lt <- as.vector(tapply(lab[g], tix, min))
    new <- pmin(lab, as.vector(tapply(lt[tix], g, min)))
    if (identical(new, lab)) break
    lab <- new
  }
  length(unique(lab))
}

# Two-way within transform (exact if balanced, alternating projections
# otherwise). M12 = M12 Q, so the exact one-way within transform is applied
# first (this removes levels and offsets, which are absorbed by the entity
# effects); each column is then scaled to unit maximum so that the absolute
# tolerance is meaningful whatever the units of the data.
twoway_demean <- function(M, g, tix, balanced, tol = 1e-12, maxit = 100000L) {
  M <- as.matrix(M)
  if (!ncol(M)) return(M)
  Mw <- within_tf(M, g)
  sc <- apply(abs(Mw), 2L, max)
  sc[sc == 0] <- 1
  Ms <- sweep(Mw, 2L, sc, "/")
  out <- .twoway_core(Ms, g, tix, balanced, tol, maxit)
  # Post-check: entity and period means below 1e-10 (unit scale).
  chk <- max(abs(rowsum(out, g)) / tabulate(g), abs(rowsum(out, tix)) / tabulate(tix))
  if (chk > 1e-10)
    stop("Two-way within transform did not converge (max mean ", format(chk),
         "); the panel may be very sparse.", call. = FALSE)
  out <- sweep(out, 2L, sc, "*")
  dimnames(out) <- dimnames(M)
  out
}

.twoway_core <- function(X, g, tt, balanced, tol, maxit = 100000L) {
  emean <- function(M, f) {
    matrix(apply(M, 2L, function(col) stats::ave(col, f)), nrow = nrow(M))
  }
  if (balanced) {
    return(X - emean(X, g) - emean(X, tt) +
             matrix(colMeans(X), nrow(X), ncol(X), byrow = TRUE))
  }
  Z <- X
  it <- 0L
  repeat {
    Znew <- Z - emean(Z, g)
    Znew <- Znew - emean(Znew, tt)
    it <- it + 1L
    if (max(abs(Znew - Z)) < tol) break
    if (it >= maxit)
      stop("Alternating projections did not converge in ", maxit,
           " iterations.", call. = FALSE)
    Z <- Znew
  }
  Znew
}
