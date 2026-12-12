# ---------------------------------------------------------------------------
# Model C: score-driven (GAS) serial copula parameter (Gaussian margins and
# Gaussian copula only).
#
# For the modelled periods m = 1..M of an entity, with normal scores
# x_m = (y_m - eta_m - b) / sigma,
#   log ell(b) = sum_m [log phi(x_m) - log sigma] + sum_{m >= 2} log c(x_{m-1}, x_m; tanh f_m),
#   f_2 = omega / (1 - B),  f_{m+1} = omega + A s_m + B f_m,
#   s_m = d log c / d f at f_m = (1 - rho^2) d log c / d rho  (unit scaling),
# the prediction decomposition of the sequence likelihood.
#
# The recursion is implemented here in R rather than in C++ with the dual
# numbers of src/dual.h, vectorised over
# entities and quadrature nodes, with the same forward-mode derivatives typed
# by hand (tangents of f_m with respect to the scores x_1..x_M and to
# (omega, A, B)): the path has only Gaussian margins and one closed-form
# copula, so a compiled kernel buys little (N = 500, T = 20, nq = 11: one
# value-and-gradient call takes well under 1 s).
# The tests check the derivatives against numDeriv.
# ---------------------------------------------------------------------------

# Gaussian copula in normal scores: log c and its partial derivatives, and
# the score s = d log c / d f with its partial derivatives (f = atanh(rho)).
.dyncop_gauss_parts <- function(x, y, rho) {
  D <- 1 - rho^2
  q <- x^2 + y^2
  logc <- -0.5 * log(D) - (rho^2 * q - 2 * rho * x * y) / (2 * D)
  Nn <- rho * q - (1 + rho^2) * x * y
  s <- rho - Nn / D
  dNr <- q - 2 * rho * x * y
  ds_rho <- 1 - (dNr * D + 2 * rho * Nn) / D^2
  list(logc = logc, s = s,
       dl_x = -(rho^2 * x - rho * y) / D, dl_y = -(rho^2 * y - rho * x) / D,
       ds_x = -(2 * rho * x - (1 + rho^2) * y) / D,
       ds_y = -(2 * rho * y - (1 + rho^2) * x) / D,
       ds_f = ds_rho * D)
}

# The recursion is explosive for some (omega, A, B) (the
# unit-scaled score is unbounded as |rho| -> 1); f is clamped to
# [-7, 7] (|rho| <= 1 - 1.7e-6), with a zero tangent where the clamp is
# active, so that the likelihood stays finite during the optimisation.
.dyncop_gas_fmax <- 7

# Core recursion. X: L x Mmax matrix of normal scores (NA beyond M of the
# row), M: periods per row. Returns the copula part of log ell (L) and, with
# grad = TRUE, its derivatives in X (L x Mmax) and in (omega, A, B) (L x 3).
.dyncop_gas_core <- function(X, M, gas, grad = TRUE) {
  L <- nrow(X)
  Mmax <- ncol(X)
  om <- gas[["omega"]]
  A <- gas[["A"]]
  B <- gas[["B"]]
  ll <- numeric(L)
  f <- rep(om / (1 - B), L)
  nt <- Mmax + 3L
  if (grad) {
    ft <- matrix(0, L, nt)
    ft[, Mmax + 1L] <- 1 / (1 - B)
    ft[, Mmax + 3L] <- om / (1 - B)^2
    dll <- matrix(0, L, nt)
  }
  if (Mmax >= 2L) for (m in 2:Mmax) {
    act <- which(M >= m)
    if (!length(act)) break
    x <- X[act, m - 1L]
    yv <- X[act, m]
    fa <- f[act]
    gp <- .dyncop_gauss_parts(x, yv, tanh(fa))
    ll[act] <- ll[act] + gp$logc
    if (grad) {
      Ta <- ft[act, , drop = FALSE]
      dll[act, ] <- dll[act, ] + gp$s * Ta
      dll[act, m - 1L] <- dll[act, m - 1L] + gp$dl_x
      dll[act, m] <- dll[act, m] + gp$dl_y
      # tangent of the next f
      dsT <- gp$ds_f * Ta
      dsT[, m - 1L] <- dsT[, m - 1L] + gp$ds_x
      dsT[, m] <- dsT[, m] + gp$ds_y
      Tn <- A * dsT + B * Ta
      Tn[, Mmax + 1L] <- Tn[, Mmax + 1L] + 1
      Tn[, Mmax + 2L] <- Tn[, Mmax + 2L] + gp$s
      Tn[, Mmax + 3L] <- Tn[, Mmax + 3L] + fa
      Tn[abs(om + A * gp$s + B * fa) > .dyncop_gas_fmax, ] <- 0
      ft[act, ] <- Tn
    }
    f[act] <- pmin(pmax(om + A * gp$s + B * fa, -.dyncop_gas_fmax), .dyncop_gas_fmax)
  }
  if (!grad) return(list(ll = ll))
  list(ll = ll, dX = dll[, seq_len(Mmax), drop = FALSE],
       dgas = dll[, Mmax + 1:3, drop = FALSE])
}

# Score matrix of the rows (entity x node) of the modelled rows: L x Mmax.
.dyncop_gas_X <- function(model, xb, sigma, ents, b_by_ent) {
  # b_by_ent: list over nodes? here: L = length(ents) values of b (one per row
  # of the result), ents: entity of each result row
  Mmax <- max(model$Mi)
  L <- length(ents)
  X <- matrix(NA_real_, L, Mmax)
  st <- model$start
  for (m in seq_len(Mmax)) {
    ok <- model$Mi[ents] >= m
    r <- st[ents[ok]] + m
    X[ok, m] <- (model$y[r] - xb[r] - b_by_ent[ok]) / sigma
  }
  X
}

# log ell at b for each (entity, b) row, and d/deta_m (L x Mmax), d/dlog
# sigma and d/d(omega, A, B).
.dyncop_gas_seq <- function(model, xb, pp, ents, b, grad = TRUE) {
  sig <- pp$sigma
  X <- .dyncop_gas_X(model, xb, sig, ents, b)
  M <- model$Mi[ents]
  co <- .dyncop_gas_core(X, M, pp$gas, grad)
  lf <- rowSums(stats::dnorm(X, log = TRUE), na.rm = TRUE) - M * log(sig)
  out <- list(ll = co$ll + lf)
  if (!grad) return(out)
  dX <- co$dX - ifelse(is.na(X), 0, X)
  dX[is.na(X)] <- 0
  out$deta <- -dX / sig
  out$dlsig <- -rowSums(dX * ifelse(is.na(X), 0, X)) - M
  out$dgas <- co$dgas
  out
}

.dyncop_gas_xb <- function(model, pp) drop(model$W %*% pp$gamma)

# Adaptive nodes for the GAS path (vectorised Newton over entities).
.dyncop_gas_adapt <- function(par, model, pp = .dyncop_unpack(par, model), h = 1e-4,
                              maxit = 25L, tol = 1e-8) {
  N <- model$N
  ad <- .dyncop_no_adapt(N)
  if (!isTRUE(model$adaptive) || !(pp$sd_b > 0)) return(ad)
  xb <- .dyncop_gas_xb(model, pp)
  ents <- seq_len(N)
  gf <- function(z, e, grad = TRUE) {
    r <- .dyncop_gas_seq(model, xb, pp, e, pp$sd_b * z, grad)
    v <- r$ll - z^2 / 2
    if (!grad) return(v)
    list(v = v, g = pp$sd_b * rowSums(r$deta) - z)
  }
  z <- rep(0, N)
  H <- rep(-1, N)
  act <- ents
  for (it in seq_len(maxit + 1L)) {
    if (!length(act)) break
    g0 <- gf(z[act], act)
    gp <- gf(z[act] + h, act)$g
    gm <- gf(z[act] - h, act)$g
    H[act] <- (gp - gm) / (2 * h)
    conv <- abs(g0$g) < tol | it > maxit
    conv[is.na(conv)] <- TRUE
    act2 <- act[!conv]
    if (!length(act2)) break
    k <- match(act2, act)
    st <- ifelse(is.finite(H[act2]) & H[act2] < 0, g0$g[k] / (-H[act2]), 0.1 * g0$g[k])
    st[!is.finite(st)] <- 0
    lam <- rep(1, length(act2))
    pend <- seq_along(act2)
    for (hv in 0:10) {
      zc <- z[act2[pend]] + lam[pend] * st[pend]
      vc <- gf(zc, act2[pend], grad = FALSE)
      ok <- is.finite(vc) & vc >= g0$v[k[pend]] - 1e-12
      ok[is.na(ok)] <- FALSE
      z[act2[pend[ok]]] <- zc[ok]
      pend <- pend[!ok]
      if (!length(pend)) break
      lam[pend] <- lam[pend] / 2
    }
    act <- act2[abs(st) >= 1e-10 & !(seq_along(act2) %in% pend)]
  }
  # curvature at the final point
  H <- (gf(z + h, ents)$g - gf(z - h, ents)$g) / (2 * h)
  okH <- H < 0 & is.finite(H) & is.finite(z)
  ad$zhat[okH] <- z[okH]
  ad$R[okH] <- 1 / sqrt(-H[okH])
  ad$logdet <- log(ad$R)
  ad$n_fallback <- sum(!okH)
  ad
}

.dyncop_gas_loglik <- function(par, model, adapt, gradient, nq, pp) {
  lay <- model$layout
  ty <- lay$type
  N <- model$N
  xb <- .dyncop_gas_xb(model, pp)
  re <- pp$sd_b > 0
  gh <- .mcop_gauss_hermite(if (re) nq else 1L)
  Q <- length(gh$x)
  if (is.null(adapt)) adapt <- .dyncop_no_adapt(N)
  ents <- rep(seq_len(N), each = Q)
  qq <- rep(seq_len(Q), N)
  z <- if (re) adapt$zhat[ents] + sqrt(2) * adapt$R[ents] * gh$x[qq] else rep(0, N * Q)
  r <- .dyncop_gas_seq(model, xb, pp, ents, pp$sd_b * z, gradient)
  term <- if (re) log(gh$w[qq]) + gh$x[qq]^2 + r$ll - z^2 / 2 else r$ll
  Tm <- matrix(term, Q, N)
  mx <- apply(Tm, 2L, max)
  mx[!is.finite(mx)] <- 0
  lse <- mx + log(colSums(exp(Tm - rep(mx, each = Q))))
  ll <- if (re) -0.5 * log(pi) + adapt$logdet + lse else lse
  attr(ll, "n_floor") <- 0L
  if (!gradient) return(ll)
  w <- exp(term - lse[ents])
  sc <- matrix(0, N, nrow(lay))
  # d/deta of each modelled row
  Mmax <- ncol(r$deta)
  E <- Fz <- numeric(model$n)
  st <- model$start
  for (m in seq_len(Mmax)) {
    ok <- model$Mi[ents] >= m
    rr <- st[ents[ok]] + m
    E <- E + .dyncop_tabsum(rr, w[ok] * r$deta[ok, m], model$n)
    Fz <- Fz + .dyncop_tabsum(rr, w[ok] * z[ok] * r$deta[ok, m], model$n)
  }
  rsum <- function(v) as.vector(rowsum(v, ents, reorder = TRUE))
  sc[, ty == "coef"] <- rowsum(E * model$W, model$ent, reorder = TRUE)
  sc[, ty == "log_sigma"] <- rsum(w * r$dlsig)
  if (any(ty == "log_sd_b")) sc[, ty == "log_sd_b"] <- pp$sd_b * as.vector(rowsum(Fz, model$ent,
                                                                                  reorder = TRUE))
  dg <- r$dgas
  sc[, ty == "gas_omega"] <- rsum(w * dg[, 1L])
  sc[, ty == "gas_A"] <- rsum(w * dg[, 2L])
  sc[, ty == "gas_atanh_B"] <- rsum(w * dg[, 3L]) * (1 - pp$gas[["B"]]^2)
  colnames(sc) <- lay$name
  attr(ll, "scores") <- sc
  attr(ll, "gradient") <- colSums(sc)
  ll
}

.dyncop_tabsum <- function(idx, v, n) {
  out <- numeric(n)
  s <- rowsum(v, idx)
  out[as.integer(rownames(s))] <- s
  out
}

# GAS information diagnostic: smallest eigenvalue of an
# information matrix of (gas:omega, gas:A, gas:atanh_B) in correlation form.
.dyncop_gas_info <- function(I) {
  d <- sqrt(diag(I))
  if (any(!is.finite(d)) || any(d <= 0)) return(NA_real_)
  min(eigen(I / outer(d, d), symmetric = TRUE, only.values = TRUE)$values)
}
