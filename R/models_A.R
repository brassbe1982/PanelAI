# ---------------------------------------------------------------------------
# Model A fitters (internal). Each takes a `panelai_frame` built by
# panel_frame() and returns the list that panel_lm() turns into a
# `panelai_fit`.
# ---------------------------------------------------------------------------

finish_fit <- function(fs, model, lsf, df, vcov_type, inference, fitted,
                       resid_index = NULL, coefficients = lsf$coef, V = NULL,
                       effect = NULL, extra = list()) {
  if (is.null(V)) V <- ls_vcov(lsf, vcov_type, df)
  out <- list(
    coefficients = coefficients, vcov = V, vcov_type = vcov_type,
    residuals = if (!is.null(lsf)) lsf$e else NULL,
    fitted.values = fitted, df.residual = df, nobs = fs$n, N = fs$N,
    Ti = stats::setNames(fs$Ti, fs$entity_ids), entity_ids = fs$entity_ids,
    Tn = fs$Tn,
    balanced = fs$balanced, model = model, effect = effect,
    formula = fs$formula, terms = fs$terms, xlevels = fs$xlevels,
    contrasts = fs$contrasts, id = fs$id, time = fs$time,
    inference = inference,
    aliased = if (!is.null(lsf)) lsf$aliased else character(0),
    ls = lsf, resid_index = resid_index, notes = character(0))
  out[names(extra)] <- extra
  out
}

row_index <- function(fs, rows = seq_len(fs$n)) {
  stats::setNames(data.frame(fs$ids[rows], fs$times[rows]), c(fs$id, fs$time))
}

ti_message <- function(fs, what) {
  if (length(fs$ti_cols))
    message("Time-invariant regressors dropped from the ", what, " model: ",
            paste(colnames(fs$Z)[fs$ti_cols], collapse = ", "), ".")
}

need_intercept <- function(fs, what) {
  if (!fs$has_int)
    stop("The ", what, " model requires an intercept in the formula.", call. = FALSE)
}

# Pooled OLS -----------------------------------------------------------------
fit_pooling <- function(fs, vcov = "conventional", ...) {
  f <- ls_fit(fs$y, fs$Z, fs$g)
  finish_fit(fs, "pooling", f, fs$n - length(f$coef), vcov, "t",
             fitted = fs$y - f$e, resid_index = row_index(fs))
}

# Within, one-way and two-way ------------------------------------------------
fit_within <- function(fs, vcov = "conventional",
                       effect = c("individual", "twoways"), ...) {
  effect <- match.arg(effect)
  ti_message(fs, "within")
  X <- fs$Z[, fs$tv_cols, drop = FALSE]
  if (!ncol(X)) stop("The within model needs at least one time-varying regressor.",
                     call. = FALSE)
  g <- fs$g
  n <- fs$n
  N <- fs$N
  extra <- list()
  if (effect == "individual") {
    yw <- within_tf(fs$y, g, fs$Ti)[, 1L]
    Xw <- within_tf(X, g, fs$Ti)
    f <- ls_fit(yw, Xw, g)
    df <- n - N - length(f$coef)
    xb <- drop(X[, names(f$coef), drop = FALSE] %*% f$coef)
    fe <- as.vector(rowsum(fs$y - xb, g, reorder = TRUE)) / fs$Ti
    extra$fixef <- stats::setNames(fe, fs$entity_ids)
  } else {
    M <- twoway_demean(cbind(.y = fs$y, X), g, fs$tix, fs$balanced, tol = 1e-12)
    yw <- M[, 1L]
    Xw <- M[, -1L, drop = FALSE]
    # The alternating projections run on the one-way
    # within transform of each column (M12 = M12 Q), scaled to unit maximum,
    # so that levels and offsets play no role, the post-check threshold 1e-10
    # is relative to the column's within scale and the absolute tolerance
    # 1e-12 is meaningful in any units; an iteration cap stops
    # non-convergence with an error.
    # Columns annihilated by the two-way transform (period-only variables)
    # are exactly collinear with the absorbed effects (aliased). A pivoted
    # QR does not flag them, because the transform leaves rounding noise
    # rather than exact zeros; they are dropped as aliased when their maximum
    # is below 1e-8 times the maximum of the column's one-way within
    # transform (not of the column itself, so that an
    # additive offset cannot make a valid regressor look null).
    Xq <- within_tf(X, g, fs$Ti)
    nul <- apply(abs(Xw), 2L, max) <= 1e-8 * pmax(apply(abs(Xq), 2L, max), 1e-300)
    f <- ls_fit(yw, Xw[, !nul, drop = FALSE], g)
    f$aliased <- c(colnames(Xw)[nul], f$aliased)
    cc <- n_components(g, fs$tix)
    if (cc > 1L)
      warning("The entity-period graph has ", cc, " connected components; ",
              "df.residual uses N + T - c (plm assumes c = 1).", call. = FALSE)
    df <- n - (N + fs$Tn - cc) - length(f$coef)
    extra$components <- cc
  }
  if (df <= 0) stop("No residual degrees of freedom.", call. = FALSE)
  extra$sigma2 <- c(idios = sum(f$e^2) / df)
  finish_fit(fs, "within", f, df, vcov, "t", fitted = fs$y - f$e,
             resid_index = row_index(fs), effect = effect, extra = extra)
}

# Between --------------------------------------------------------------------
fit_between <- function(fs, vcov = "conventional", ...) {
  need_intercept(fs, "between")
  Zb <- rowsum(fs$Z, fs$g, reorder = TRUE) / fs$Ti
  yb <- as.vector(rowsum(fs$y, fs$g, reorder = TRUE)) / fs$Ti
  rownames(Zb) <- NULL
  f <- ls_fit(yb, Zb, seq_len(fs$N))
  df <- fs$N - length(f$coef)
  if (df <= 0) stop("No residual degrees of freedom.", call. = FALSE)
  names(f$e) <- fs$entity_ids
  out <- finish_fit(fs, "between", f, df, vcov, "t", fitted = yb - f$e)
  names(out$residuals) <- fs$entity_ids
  out
}

# First difference -----------------------------------------------------------
fit_fd <- function(fs, vcov = "conventional", ...) {
  ti_message(fs, "first-difference")
  idx <- which(duplicated(fs$g))          # all rows but the first of each entity
  if (!length(idx)) stop("No entity has two or more observations.", call. = FALSE)
  X <- fs$Z[, fs$tv_cols, drop = FALSE]
  dX <- X[idx, , drop = FALSE] - X[idx - 1L, , drop = FALSE]
  dy <- fs$y[idx] - fs$y[idx - 1L]
  W <- if (fs$has_int) cbind(`(Intercept)` = 1, dX) else dX
  if (!ncol(W)) stop("No regressors left after differencing.", call. = FALSE)
  f <- ls_fit(dy, W, fs$g[idx])
  df <- length(idx) - length(f$coef)
  if (df <= 0) stop("No residual degrees of freedom.", call. = FALSE)
  finish_fit(fs, "fd", f, df, vcov, "t", fitted = dy - f$e,
             resid_index = row_index(fs, idx),
             extra = list(sigma2 = c(idios = sum(f$e^2) / df)))
}

# Swamy-Arora variance components (Baltagi-Chang form) -----------------------
swar_components <- function(fs, Zv = fs$Z) {
  y <- fs$y
  g <- fs$g
  Ti <- fs$Ti
  n <- fs$n
  N <- fs$N
  PZ <- gmean(Zv, g, Ti)
  Py <- gmean(y, g, Ti)[, 1L]
  Zw <- within_tf(Zv, g, Ti)
  # Time-invariant columns by the scale-invariant rule (see R/panel_frame.R).
  tv <- which(!time_invariant(Zv, g, Ti))
  # Step 1: within regression on the time-varying columns.
  fw <- ls_fit(within_tf(y, g, Ti)[, 1L], Zw[, tv, drop = FALSE])
  qW <- sum(fw$e^2)
  p <- length(fw$coef)
  if (n - N - p <= 0) stop("No within degrees of freedom for sigma2_eps.", call. = FALSE)
  s2e <- qW / (n - N - p)
  # Step 2: Ti-weighted between regression (n rows).
  fb <- ls_fit(Py, PZ)
  qB <- sum(fb$e^2)
  kB <- length(fb$coef)
  # Step 3: tau = tr[(sum Ti zbar zbar')^-1 (sum Ti^2 zbar zbar')].
  B2 <- crossprod(fb$W * Ti[g], Zv[, names(fb$coef), drop = FALSE])
  tau <- sum(fb$XtXi * t(B2))
  if (n - tau <= 0) stop("n - tau is not positive; sigma2_alpha is not identified.",
                         call. = FALSE)
  s2a_raw <- (qB - (N - kB) * s2e) / (n - tau)
  s2a <- max(0, s2a_raw)
  # Step 4.
  theta_i <- 1 - sqrt(s2e / (Ti * s2a + s2e))
  list(sigma2 = c(idios = s2e, id = s2a), sigma2_alpha_raw = s2a_raw,
       tau = tau, qW = qW, qB = qB, p = p, kB = kB, theta_i = theta_i)
}

# Least squares of y - theta_i ybar_i on Zd - theta_i Zdbar (step 5).
quasi_ls <- function(fs, Zd, theta_row) {
  ys <- fs$y - theta_row * gmean(fs$y, fs$g, fs$Ti)[, 1L]
  W <- Zd - theta_row * gmean(Zd, fs$g, fs$Ti)
  ls_fit(ys, W, fs$g)
}

theta_out <- function(fs, theta_i) {
  if (fs$balanced) c(id = theta_i[1L]) else
    stats::setNames(theta_i[fs$g], fs$ids)
}

# Random effects with given theta_i (internal interface used by the tests).
fit_random_theta <- function(fs, theta_i, vcov = "conventional") {
  f <- quasi_ls(fs, fs$Z, theta_i[fs$g])
  df <- fs$n - length(f$coef)
  fitted <- drop(fs$Z[, names(f$coef), drop = FALSE] %*% f$coef)
  finish_fit(fs, "random", f, df, vcov, "z", fitted = fitted,
             resid_index = row_index(fs))
}

fit_random <- function(fs, vcov = "conventional", ...) {
  need_intercept(fs, "random effects")
  comp <- swar_components(fs, fs$Z)
  out <- fit_random_theta(fs, comp$theta_i, vcov)
  out$sigma2 <- comp$sigma2
  out$theta <- theta_out(fs, comp$theta_i)
  out$ercomp <- comp[c("sigma2", "sigma2_alpha_raw", "tau", "qW", "qB")]
  # "Return with a note" is implemented as a note stored in
  # `notes` and shown by print() and summary(), not as a message.
  if (comp$sigma2[["id"]] == 0)
    out$notes <- c(out$notes, paste0(
      "sigma2_alpha estimated as 0 (unrestricted value ",
      format(signif(comp$sigma2_alpha_raw, 4)), "): theta = 0, equal to pooled OLS."))
  out
}

# Mundlak correlated random effects ------------------------------------------
period_dummies <- function(fs) {
  D <- outer(fs$tix, seq_len(fs$Tn), "==") * 1
  colnames(D) <- paste0(".period", fs$time_levels)
  D[, -1L, drop = FALSE]
}

mundlak_design <- function(fs, time_effects = FALSE) {
  Zv <- fs$Z
  X <- fs$Z[, fs$tv_cols, drop = FALSE]
  if (time_effects) {
    D <- period_dummies(fs)
    Zv <- cbind(Zv, D)
    X <- cbind(X, D)
  }
  if (!ncol(X)) stop("The Mundlak model needs at least one time-varying regressor.",
                     call. = FALSE)
  Xbar <- gmean(X, fs$g, fs$Ti)
  colnames(Xbar) <- paste0(colnames(X), ".mean")
  list(Zv = Zv, Zm = cbind(Zv, Xbar), xi_names = colnames(Xbar))
}

# Mundlak least squares with given theta_i (internal interface, tests).
fit_mundlak_theta <- function(fs, theta_i, vcov = "conventional",
                              time_effects = FALSE, design = NULL) {
  if (is.null(design)) design <- mundlak_design(fs, time_effects)
  f <- quasi_ls(fs, design$Zm, theta_i[fs$g])
  df <- fs$n - length(f$coef)
  fitted <- drop(design$Zm[, names(f$coef), drop = FALSE] %*% f$coef)
  out <- finish_fit(fs, "mundlak", f, df, vcov, "z", fitted = fitted,
                    resid_index = row_index(fs))
  out$xi_names <- intersect(design$xi_names, names(f$coef))
  out
}

fit_mundlak <- function(fs, vcov = "conventional", theta = c("swar", "pooled"),
                        time_effects = FALSE, ...) {
  need_intercept(fs, "Mundlak")
  theta <- match.arg(theta)
  design <- mundlak_design(fs, time_effects)
  # With time_effects = TRUE the period indicators are part of
  # X, so the Swamy-Arora components are computed on (1, X, period indicators,
  # X0), i.e. the original design of the model with period effects; the
  # entity means are never used in the components.
  comp <- swar_components(fs, design$Zv)
  th <- if (theta == "swar") comp$theta_i else rep(0, fs$N)
  out <- fit_mundlak_theta(fs, th, vcov, design = design)
  out$sigma2 <- comp$sigma2
  out$theta <- theta_out(fs, th)
  out$theta_method <- theta
  out$time_effects <- time_effects
  out$ercomp <- comp[c("sigma2", "sigma2_alpha_raw", "tau", "qW", "qB")]
  out
}

# Mean group and CCE mean group ----------------------------------------------
fit_mg_core <- function(fs, cce = FALSE) {
  Z <- fs$Z
  if (cce) {
    cnt <- tabulate(fs$tix, fs$Tn)
    Xn <- Z[, setdiff(seq_len(ncol(Z)), fs$int_col), drop = FALSE]
    ybar <- gmean(fs$y, fs$tix, cnt)
    colnames(ybar) <- "y.bar"
    xbar <- gmean(Xn, fs$tix, cnt)
    colnames(xbar) <- paste0(colnames(Xn), ".bar")
    Z <- cbind(Z, ybar, xbar)
  }
  k <- ncol(Z)
  minT <- min(fs$Ti)
  # The rules Ti >= p + 2 (MG) and Ti >= 2p + 2 (CCE-MG)
  # assume an intercept; they are applied as Ti >= k + 1 and Ti >= k, with k
  # the number of columns of the entity design, so that a formula with - 1 is
  # also covered.
  kd <- paste0("k = ", k, " coefficients per entity",
               if (fs$has_int) paste0(", p = ", if (cce) (k - 2L) / 2L else k - 1L,
                                      " regressors"))
  if (!cce && minT < k + 1L)
    stop("Mean group needs Ti >= k + 1 = ", k + 1L, " in every entity (", kd,
         if (fs$has_int) "; this is Ti >= p + 2", "; estimates exist for Ti >= k); ",
         "min Ti is ", minT, ".", call. = FALSE)
  if (cce && minT < k)
    stop("CCE mean group needs Ti >= k = ", k, " in every entity (", kd,
         if (fs$has_int) "; this is Ti >= 2p + 2", "); min Ti is ", minT, ".",
         call. = FALSE)
  if (cce && minT == k)
    warning("Some entities have Ti = k = ", k, " (", kd,
            "): no residual degrees of freedom in their regressions.", call. = FALSE)
  if (fs$N < 2L) stop("Mean group estimators need N >= 2.", call. = FALSE)
  rows <- split(seq_len(fs$n), fs$g)
  B <- matrix(NA_real_, k, fs$N, dimnames = list(colnames(Z), fs$entity_ids))
  e <- numeric(fs$n)
  for (i in seq_len(fs$N)) {
    r <- rows[[i]]
    q <- qr(Z[r, , drop = FALSE])
    if (q$rank < k)
      stop("The design of entity ", fs$entity_ids[i], " is rank deficient.",
           call. = FALSE)
    B[, i] <- qr.coef(q, fs$y[r])
    e[r] <- qr.resid(q, fs$y[r])
  }
  b <- rowMeans(B)
  V <- tcrossprod(B - b) / (fs$N * (fs$N - 1))
  model <- if (cce) "ccemg" else "mg"
  finish_fit(fs, model, NULL, fs$n - k, "mg", "z", fitted = fs$y - e,
             resid_index = row_index(fs), coefficients = b, V = V,
             extra = list(indcoef = B, residuals = e))
}

fit_mg <- function(fs, ...) fit_mg_core(fs, cce = FALSE)
fit_ccemg <- function(fs, ...) fit_mg_core(fs, cce = TRUE)
