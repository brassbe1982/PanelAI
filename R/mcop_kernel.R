# ---------------------------------------------------------------------------
# Model B reference: bivariate copula kernel.
#
# A pair copula is the list
#   list(family, rotation, par, nu)
# with `family` one of .mcop_families, `rotation` 0/90/180/270 (Clayton and
# Gumbel only), `par` the natural-scale parameter (rho or theta; a scalar or
# one value per evaluation point) and `nu` the degrees of freedom of a
# Student-t pair. Arguments are two-tailed uniforms (.mcop_ua, R/mcop_utils.R)
# and h-functions are returned as two-tailed uniforms (lh = lu, lhc = ls), so
# they can be passed on to a tree-2 copula without loss. Naming:
# h12(u1, u2) = dC/du2 = P(U1 <= u1 | U2 = u2), h21(u1, u2) = dC/du1.
# ---------------------------------------------------------------------------

.mcop_families <- c("independence", "gaussian", "t", "clayton", "gumbel", "frank")

# Constructor with checks.
.mcop_pair <- function(family, par = NULL, rotation = 0, nu = NULL) {
  family <- match.arg(family, .mcop_families)
  rotation <- as.numeric(rotation)
  if (!rotation %in% c(0, 90, 180, 270))
    stop("`rotation` must be 0, 90, 180 or 270.", call. = FALSE)
  if (rotation != 0 && !family %in% c("clayton", "gumbel"))
    stop("Rotations are implemented for the Clayton and Gumbel families only.",
         call. = FALSE)
  if (family == "t" && (is.null(nu) || !(nu > 2)))
    stop("The Student-t pair copula needs `nu` > 2.", call. = FALSE)
  list(family = family, rotation = rotation, par = par, nu = nu)
}

.mcop_cop_sub <- function(cop, i) {
  if (length(cop$par) > 1L) cop$par <- cop$par[i]
  cop
}

# The copula of (U2, U1): exchangeable bases, rotations 90 and 270 swap.
.mcop_cop_t <- function(cop) {
  cop$rotation <- switch(as.character(cop$rotation),
                         "90" = 270, "270" = 90, cop$rotation)
  cop
}

# ---- unrotated families, interior arguments --------------------------------

# Clayton. theta > 0; first-order expansion below 1e-10.
# A switch to the first-order expansion at theta = 1e-8 would leave an
# error of theta^2 (lu1 lu2)^2 / 2 in C, which is 3.6e-11 relative at
# theta = 1e-9, u1 = u2 = 1e-40, so a relative accuracy of 1e-11 there
# (theta = 1e-9, arguments down to 1e-40) could not hold. The
# stable form is accurate down to theta = 1e-10, so
# the reference switches at 1e-10, where the expansion error is below 4e-13
# for arguments down to 1e-40. The score in theta stays non-zero.
.mcop_cla_small <- 1e-10

.mcop_cla_logA <- function(lu1, lu2, th) {
  e1 <- -th * lu1
  e2 <- -th * lu2
  m <- pmax(e1, e2)
  out <- numeric(length(e1))
  i <- which(m < 1)
  out[i] <- log1p(expm1(e1[i]) + expm1(e2[i]))
  j <- which(m >= 1)
  out[j] <- m[j] + log(exp(e1[j] - m[j]) + exp(e2[j] - m[j]) - exp(-m[j]))
  out
}

.mcop_cla_C <- function(a1, a2, th) {
  lu1 <- a1$lu
  lu2 <- a2$lu
  th <- rep_len(th, length(lu1))
  out <- numeric(length(lu1))
  s <- th < .mcop_cla_small
  out[s] <- exp(lu1[s] + lu2[s]) * (1 + th[s] * lu1[s] * lu2[s])
  b <- !s
  out[b] <- exp(-.mcop_cla_logA(lu1[b], lu2[b], th[b]) / th[b])
  out
}

.mcop_cla_h12 <- function(a1, a2, th) {
  lu1 <- a1$lu
  lu2 <- a2$lu
  th <- rep_len(th, length(lu1))
  lh <- numeric(length(lu1))
  s <- th < .mcop_cla_small
  lh[s] <- lu1[s] + log1p(th[s] * lu1[s] * (1 + lu2[s]))
  b <- !s
  lh[b] <- -(1 + 1 / th[b]) *
    .mcop_softplus(th[b] * lu2[b] + .mcop_logexpm1(-th[b] * lu1[b]))
  .mcop_ua(lh, .mcop_log1mexp(lh))
}

.mcop_cla_logc <- function(a1, a2, th) {
  lu1 <- a1$lu
  lu2 <- a2$lu
  th <- rep_len(th, length(lu1))
  out <- numeric(length(lu1))
  s <- th < .mcop_cla_small
  out[s] <- log1p(th[s] * (1 + lu1[s]) * (1 + lu2[s]))
  b <- !s
  out[b] <- log1p(th[b]) - (th[b] + 1) * (lu1[b] + lu2[b]) -
    (2 + 1 / th[b]) * .mcop_cla_logA(lu1[b], lu2[b], th[b])
  out
}

# Gumbel. theta >= 1.
# A floor at theta = 1 + 1e-10 cannot give agreement with the independence
# copula to 1e-13 at theta = 1 (dC/dtheta is of order 0.2 at theta = 1, so
# that floor alone gives errors of about 2e-11). The stable formulas are exact at
# theta = 1 (L = log(1 + x/y), S = x + y, lh12 = -x = lu1, logc = 0), and
# the link 1 + exp(.) never produces theta < 1, so the reference floors at 1.
.mcop_gum_parts <- function(a1, a2, th) {
  th <- pmax(rep_len(th, length(a1$lu)), 1)
  x <- -a1$lu
  y <- -a2$lu
  lx <- log(x)
  ly <- log(y)
  lr <- th * (lx - ly)
  L <- .mcop_softplus(lr)
  logA <- th * ly + L
  S <- exp(logA / th)
  list(th = th, x = x, y = y, lx = lx, ly = ly, L = L, logA = logA, S = S)
}

.mcop_gum_C <- function(a1, a2, th) exp(-.mcop_gum_parts(a1, a2, th)$S)

.mcop_gum_h12 <- function(a1, a2, th) {
  p <- .mcop_gum_parts(a1, a2, th)
  lh <- -p$y * expm1(p$L / p$th) + (1 / p$th - 1) * p$L
  .mcop_ua(lh, .mcop_log1mexp(lh))
}

.mcop_gum_logc <- function(a1, a2, th) {
  p <- .mcop_gum_parts(a1, a2, th)
  -p$S + p$x + p$y + (p$th - 1) * (p$lx + p$ly) + (1 / p$th - 2) * p$logA +
    log(p$S + p$th - 1)
}

# Frank (cancellation-free form). theta != 0;
# first-order expansion for abs(theta) < 1e-8.
.mcop_fra_small <- 1e-8

.mcop_fra_parts <- function(a1, a2, th) {
  th <- rep_len(th, length(a1$lu))
  u1 <- exp(a1$lu)
  u2 <- exp(a2$lu)
  sv1 <- exp(a1$ls)
  sv2 <- exp(a2$ls)
  p <- -expm1(-th * u1)
  q <- -expm1(-th * u2)
  g <- -expm1(-th)
  E1 <- exp(-th * u1)
  E2 <- exp(-th * u2)
  t1 <- -E1 * expm1(-th * sv1)
  M <- t1 + p * E2
  list(th = th, u1 = u1, u2 = u2, sv1 = sv1, sv2 = sv2, p = p, q = q, g = g,
       E1 = E1, E2 = E2, t1 = t1, M = M)
}

.mcop_fra_C <- function(a1, a2, th) {
  th <- rep_len(th, length(a1$lu))
  out <- numeric(length(th))
  s <- abs(th) < .mcop_fra_small
  if (any(s)) {
    out[s] <- exp(a1$lu[s] + a2$lu[s]) *
      (1 + (th[s] / 2) * exp(a1$ls[s]) * exp(a2$ls[s]))
  }
  b <- which(!s)
  if (length(b)) {
    f <- .mcop_fra_parts(.mcop_ua_sub(a1, b), .mcop_ua_sub(a2, b), th[b])
    r <- f$p * f$q / f$g
    v <- numeric(length(b))
    k <- r < 0.5
    v[k] <- -log1p(-r[k]) / f$th[k]
    v[!k] <- -log(f$M[!k] / f$g[!k]) / f$th[!k]
    out[b] <- v
  }
  out
}

.mcop_fra_h12 <- function(a1, a2, th) {
  th <- rep_len(th, length(a1$lu))
  lh <- lhc <- numeric(length(th))
  s <- which(abs(th) < .mcop_fra_small)
  if (length(s)) {
    u1 <- exp(a1$lu[s])
    u2 <- exp(a2$lu[s])
    sv1 <- exp(a1$ls[s])
    sv2 <- exp(a2$ls[s])
    d <- (th[s] / 2) * (sv2 - u2)                 # (theta/2)(1 - 2 u2)
    lh[s] <- a1$lu[s] + log1p(d * sv1)
    lhc[s] <- a1$ls[s] + log1p(-d * u1)
  }
  b <- which(abs(th) >= .mcop_fra_small)
  if (length(b)) {
    f <- .mcop_fra_parts(.mcop_ua_sub(a1, b), .mcop_ua_sub(a2, b), th[b])
    lh[b] <- -f$th * f$u2 + log(f$p / f$M)        # log(E2 p / M)
    lhc[b] <- log(f$t1 / f$M)
  }
  # Accuracy in the tails: E2 p / M and t1 / M are accurate relative to h and to
  # 1 - h respectively, but the logarithm of the larger of the two loses all
  # accuracy when the other is tiny (lh = -1.2e-55 is returned as -1.2e-16
  # at theta = 38, u1 = 1 - 1e-40; lhc = -3.8e-39 as 0 at u1 = 1e-40). The
  # reference takes the logarithm of the larger one from the other:
  # lh = log1mexp(lhc) where h > 1/2, lhc = log1mexp(lh) where h < 1/2.
  hi <- which(lhc < log(0.5))
  lo <- which(lh < log(0.5))
  lh[hi] <- .mcop_log1mexp(lhc[hi])
  lhc[lo] <- .mcop_log1mexp(lh[lo])
  .mcop_ua(lh, lhc)
}

.mcop_fra_logc <- function(a1, a2, th) {
  th <- rep_len(th, length(a1$lu))
  out <- numeric(length(th))
  s <- which(abs(th) < .mcop_fra_small)
  if (length(s)) {
    d1 <- exp(a1$ls[s]) - exp(a1$lu[s])
    d2 <- exp(a2$ls[s]) - exp(a2$lu[s])
    out[s] <- log1p((th[s] / 2) * d1 * d2)
  }
  b <- which(abs(th) >= .mcop_fra_small)
  if (length(b)) {
    f <- .mcop_fra_parts(.mcop_ua_sub(a1, b), .mcop_ua_sub(a2, b), th[b])
    out[b] <- log(f$th * f$g) - f$th * (f$u1 + f$u2) - 2 * log(abs(f$M))
  }
  out
}

# Gaussian: arguments are normal scores.
.mcop_gau_h12 <- function(a1, a2, rho) {
  x1 <- .mcop_zs(a1)
  x2 <- .mcop_zs(a2)
  s <- sqrt((1 - rho) * (1 + rho))
  m <- (x1 - rho * x2) / s
  .mcop_ua(stats::pnorm(m, log.p = TRUE), stats::pnorm(-m, log.p = TRUE), z = m)
}

.mcop_gau_logc <- function(a1, a2, rho) {
  x1 <- .mcop_zs(a1)
  x2 <- .mcop_zs(a2)
  om <- (1 - rho) * (1 + rho)
  -0.5 * log(om) - (rho^2 * (x1^2 + x2^2) - 2 * rho * x1 * x2) / (2 * om)
}

.mcop_gau_C <- function(a1, a2, rho) .mcop_phi2(.mcop_zs(a1), .mcop_zs(a2), rho)

# Student-t: arguments are t scores with nu degrees of freedom;
# h12 is returned with its t score (nu + 1 degrees of freedom) for tree 2.
.mcop_t_h12 <- function(a1, a2, rho, nu) {
  x1 <- .mcop_tsc(a1, nu)
  x2 <- .mcop_tsc(a2, nu)
  m <- (x1 - rho * x2) / sqrt((nu + x2^2) * (1 - rho) * (1 + rho) / (nu + 1))
  .mcop_ua(stats::pt(m, nu + 1, log.p = TRUE), stats::pt(-m, nu + 1, log.p = TRUE),
           tsc = m, tdf = nu + 1)
}

.mcop_t_logc <- function(a1, a2, rho, nu) {
  x1 <- .mcop_tsc(a1, nu)
  x2 <- .mcop_tsc(a2, nu)
  om <- (1 - rho) * (1 + rho)
  lgamma((nu + 2) / 2) + lgamma(nu / 2) - 2 * lgamma((nu + 1) / 2) - 0.5 * log(om) -
    ((nu + 2) / 2) * log1p((x1^2 + x2^2 - 2 * rho * x1 * x2) / (nu * om)) +
    ((nu + 1) / 2) * (log1p(x1^2 / nu) + log1p(x2^2 / nu))
}

# C has no closed form: C(u1, u2) = PI(0, u2; v -> h12(u1, v)), computed as
# the rectangle (0, u1] x (0, u2].
.mcop_t_C <- function(a1, a2, rho, nu) {
  n <- length(a1$lu)
  zero <- .mcop_ua(rep(-Inf, n), rep(0, n), flag = rep(1L, n))
  cop <- list(family = "t", rotation = 0, par = rho, nu = nu)
  exp(.mcop_logrect(cop, zero, a1, zero, a2))
}

# ---- dispatch to the unrotated family --------------------------------------

.mcop_base_C <- function(cop, a1, a2) {
  switch(cop$family,
         independence = exp(a1$lu + a2$lu),
         gaussian = .mcop_gau_C(a1, a2, cop$par),
         t = .mcop_t_C(a1, a2, cop$par, cop$nu),
         clayton = .mcop_cla_C(a1, a2, cop$par),
         gumbel = .mcop_gum_C(a1, a2, cop$par),
         frank = .mcop_fra_C(a1, a2, cop$par))
}

.mcop_base_h12 <- function(cop, a1, a2) {
  switch(cop$family,
         independence = .mcop_ua(a1$lu, a1$ls, z = a1$z),
         gaussian = .mcop_gau_h12(a1, a2, cop$par),
         t = .mcop_t_h12(a1, a2, cop$par, cop$nu),
         clayton = .mcop_cla_h12(a1, a2, cop$par),
         gumbel = .mcop_gum_h12(a1, a2, cop$par),
         frank = .mcop_fra_h12(a1, a2, cop$par))
}

.mcop_base_logc <- function(cop, a1, a2) {
  switch(cop$family,
         independence = numeric(length(a1$lu)),
         gaussian = .mcop_gau_logc(a1, a2, cop$par),
         t = .mcop_t_logc(a1, a2, cop$par, cop$nu),
         clayton = .mcop_cla_logc(a1, a2, cop$par),
         gumbel = .mcop_gum_logc(a1, a2, cop$par),
         frank = .mcop_fra_logc(a1, a2, cop$par))
}

# ---- rotations --------------------------------------------------------------
# A rotation exchanges lu and ls in the arguments and lh and lhc in the
# results:  90: base(1-u1, u2); 180: base(1-u1, 1-u2); 270: base(u1, 1-u2).

.mcop_rot_args <- function(rot, a1, a2) {
  switch(as.character(rot),
         "0" = list(a1, a2),
         "90" = list(.mcop_ua_flip(a1), a2),
         "180" = list(.mcop_ua_flip(a1), .mcop_ua_flip(a2)),
         "270" = list(a1, .mcop_ua_flip(a2)))
}

.mcop_C_int <- function(cop, a1, a2) {
  aa <- .mcop_rot_args(cop$rotation, a1, a2)
  Cb <- .mcop_base_C(cop, aa[[1L]], aa[[2L]])
  switch(as.character(cop$rotation),
         "0" = Cb,
         "90" = exp(a2$lu) - Cb,
         "180" = exp(a1$lu) - exp(a2$ls) + Cb,      # u1 + u2 - 1 + C
         "270" = exp(a1$lu) - Cb)
}

.mcop_h12_int <- function(cop, a1, a2) {
  aa <- .mcop_rot_args(cop$rotation, a1, a2)
  h <- .mcop_base_h12(cop, aa[[1L]], aa[[2L]])
  if (cop$rotation %in% c(90, 180)) .mcop_ua_flip(h) else h
}

# ---- public kernel functions with the boundary rules -----------------------

# Distribution function C(u1, u2).
.mcop_C <- function(cop, a1, a2) {
  n <- length(a1$lu)
  out <- numeric(n)
  z <- a1$flag == 1L | a2$flag == 1L
  o1 <- !z & a1$flag == 2L
  o2 <- !z & !o1 & a2$flag == 2L
  out[o1] <- exp(a2$lu[o1])
  out[o2] <- exp(a1$lu[o2])
  i <- which(!z & !o1 & !o2)
  if (length(i))
    out[i] <- .mcop_C_int(.mcop_cop_sub(cop, i), .mcop_ua_sub(a1, i),
                          .mcop_ua_sub(a2, i))
  out
}

# h12(u1, u2) = P(U1 <= u1 | U2 = u2), as a two-tailed uniform.
.mcop_h12 <- function(cop, a1, a2) {
  n <- length(a1$lu)
  i <- which(a1$flag == 0L)
  if (any(a2$flag[i] != 0L))
    stop("internal error: h-function with a boundary conditioning argument.",
         call. = FALSE)
  if (length(i) == n) return(.mcop_h12_int(cop, a1, a2))
  out <- .mcop_ua(numeric(n), numeric(n), flag = a1$flag)
  if (!length(i)) return(out)
  h <- .mcop_h12_int(.mcop_cop_sub(cop, i), .mcop_ua_sub(a1, i),
                     .mcop_ua_sub(a2, i))
  out$lu[i] <- h$lu
  out$ls[i] <- h$ls
  if (!is.null(h$z)) {
    out$z <- .mcop_zs(out)
    out$z[i] <- h$z
  }
  if (!is.null(h$tsc)) {
    out$tsc <- ifelse(out$flag == 1L, -Inf, Inf)
    out$tsc[i] <- h$tsc
    out$tdf <- h$tdf
  }
  out
}

# h21(u1, u2) = P(U2 <= u2 | U1 = u1) = h12 of the transposed copula.
.mcop_h21 <- function(cop, a1, a2) .mcop_h12(.mcop_cop_t(cop), a2, a1)

# log density (interior arguments only).
.mcop_logc <- function(cop, a1, a2) {
  aa <- .mcop_rot_args(cop$rotation, a1, a2)
  .mcop_base_logc(cop, aa[[1L]], aa[[2L]])
}

# ---- bivariate normal distribution function --------------------------------
# Port of the Drezner-Wesolowsky / Genz algorithm BVND (Genz 2004, as in his
# MATLAB function bvnu): P(X > h, Y > k) for a standard bivariate normal with
# correlation r. The Gauss-Legendre rules (6, 12, 20 points) come from
# .mcop_gauss_legendre() instead of typed constants.

# Joint-tail accuracy: BVND has an absolute error of about 1e-16 but no
# relative accuracy in the joint tail: Phi2(-21, -22; 0.5) is returned
# 1% too small and Phi2(-21, -22; 0.95) as 1.6e-102 instead of 6.2e-108,
# because its 6- to 20-point rules cannot resolve the integrand
# exp(-(h^2 + k^2 - 2 h k sin a) / (2 cos^2 a)) when h k is large. A
# relative accuracy of 1e-8 for Gaussian cells down to 1e-200 (after the
# reflection of upper-tail cells) is therefore out of reach of BVND alone.
# The reference recomputes every
# value below 1e-6 (where BVND is still accurate to 1e-10 relative) from
#   Phi2(h, k; r) = int_0^Inf dnorm(m - t) pnorm((o - r (m - t)) / s) dt,
# m = min(h, k), o = max(h, k), s = sqrt(1 - r^2), on the log scale with a
# composite 16-point Gauss-Legendre rule (.mcop_logphi2_tail). The C++ code
# uses the same branch to reproduce the reference in the tails.
.mcop_phi2_tail_thr <- 1e-6

.mcop_phi2 <- function(h, k, r) {
  n <- max(length(h), length(k), length(r))
  h <- rep_len(h, n)
  k <- rep_len(k, n)
  r <- rep_len(r, n)
  p <- .mcop_bvnu(-h, -k, r)
  i <- which(p < .mcop_phi2_tail_thr & is.finite(h) & is.finite(k) & abs(r) < 1 & r != 0)
  if (length(i)) p[i] <- exp(.mcop_logphi2_tail(h[i], k[i], r[i]))
  p
}

# log Phi2 by the one-dimensional integral above. The log integrand
# l(t) = log dnorm(m - t) + log pnorm(w(t)), w(t) = (o - r (m - t)) / s, is
# concave with -l'' >= 1. Its maximiser t* >= 0 is found by bisection on
# l'(t) = (m - t) + (r / s) lambda(w(t)), lambda = dnorm / pnorm; the panel
# edges are t* +- sc 2^j (j = 0, 1, ...), clipped to [0, t* + sqrt(160)]
# (beyond which l has dropped by more than 80), with sc a quarter of the
# local scale: 1 / sqrt(-l''(t*)), or 1 / |l'(0)| if smaller when t* = 0.
.mcop_logphi2_tail <- function(h, k, r) {
  n <- length(h)
  m <- pmin(h, k)
  o <- pmax(h, k)
  s <- sqrt((1 - r) * (1 + r))
  lam <- function(w) exp(stats::dnorm(w, log = TRUE) - stats::pnorm(w, log.p = TRUE))
  wt <- function(t) (o - r * (m - t)) / s
  dl <- function(t) (m - t) + (r / s) * lam(wt(t))
  d0 <- dl(0)
  ts <- numeric(n)
  up <- which(d0 > 0)
  if (length(up)) {
    lo <- numeric(length(up))
    hi <- pmax(0, m[up]) + pmax(0, (r[up] / s[up]) * lam(wt(0)[up])) + 1
    for (it in 1:80) {
      mid <- (lo + hi) / 2
      pos <- ((m[up] - mid) + (r[up] / s[up]) * lam((o[up] - r[up] * (m[up] - mid)) / s[up])) > 0
      lo[pos] <- mid[pos]
      hi[!pos] <- mid[!pos]
    }
    ts[up] <- (lo + hi) / 2
  }
  ws <- wt(ts)
  ls <- lam(ws)
  kap <- 1 + (r / s)^2 * ls * (ws + ls)
  sc <- 1 / sqrt(kap)
  at0 <- ts == 0
  sc[at0] <- pmin(sc[at0], 1 / pmax(-d0[at0], 1e-300))
  sc <- sc / 4
  tmax <- ts + sqrt(160)
  J <- 0:62
  off <- c(-rev(2^J), 0, 2^J)
  E <- outer(sc, off) + ts                           # n x 127 candidate edges
  E[E <= 0 | E >= tmax] <- NA
  E <- cbind(0, E, tmax)
  # panels between consecutive edges of each entry
  ee <- rep(seq_len(n), ncol(E))
  pts <- as.vector(E)
  keep <- !is.na(pts)
  pts <- pts[keep]
  ee <- ee[keep]
  oo <- order(ee, pts)
  pts <- pts[oo]
  ee <- ee[oo]
  L <- length(pts)
  same <- ee[-1L] == ee[-L]
  a <- pts[-L][same]
  b <- pts[-1L][same]
  pe <- ee[-L][same]
  gl <- .mcop_gauss_legendre(16L)
  ng <- length(gl$x)
  half <- rep((b - a) / 2, each = ng)
  t <- rep((a + b) / 2, each = ng) + half * gl$x
  e2 <- rep(pe, each = ng)
  x <- m[e2] - t
  lf <- stats::dnorm(x, log = TRUE) +
    stats::pnorm((o[e2] - r[e2] * x) / s[e2], log.p = TRUE) + log(half * gl$w)
  .mcop_lse_group(lf, e2, n)
}

.mcop_bvnu <- function(h, k, r) {
  n <- length(h)
  p <- rep(NA_real_, n)
  d1 <- h == Inf | k == Inf
  p[d1] <- 0
  d2 <- !d1 & h == -Inf & k == -Inf
  p[d2] <- 1
  d3 <- !d1 & !d2 & h == -Inf
  p[d3] <- stats::pnorm(-k[d3])
  d4 <- !d1 & !d2 & !d3 & k == -Inf
  p[d4] <- stats::pnorm(-h[d4])
  d5 <- !d1 & !d2 & !d3 & !d4 & r == 0
  p[d5] <- stats::pnorm(-h[d5]) * stats::pnorm(-k[d5])
  i <- which(!(d1 | d2 | d3 | d4 | d5))
  if (length(i)) p[i] <- .mcop_bvnu_core(h[i], k[i], r[i])
  pmax(0, pmin(1, p))
}

.mcop_bvnu_core <- function(h, k, r) {
  out <- numeric(length(h))
  ar <- abs(r)
  ng <- ifelse(ar < 0.3, 6L, ifelse(ar < 0.75, 12L, 20L))
  for (m in c(6L, 12L, 20L)) {
    idx <- which(ng == m)
    if (!length(idx)) next
    gl <- .mcop_gauss_legendre(m)
    pos <- gl$x > 0
    x <- gl$x[pos]
    w <- gl$w[pos]
    lo <- idx[ar[idx] < 0.925]
    hi <- idx[ar[idx] >= 0.925]
    if (length(lo)) out[lo] <- .mcop_bvnu_lo(h[lo], k[lo], r[lo], x, w)
    if (length(hi)) out[hi] <- .mcop_bvnu_hi(h[hi], k[hi], r[hi], x, w)
  }
  out
}

.mcop_bvnu_lo <- function(h, k, r, x, w) {
  hk <- h * k
  hs <- (h * h + k * k) / 2
  asr <- asin(r) / 2
  bvn <- 0
  for (j in seq_along(x)) {
    for (xx in c(1 - x[j], 1 + x[j])) {
      sn <- sin(asr * xx)
      bvn <- bvn + w[j] * exp((sn * hk - hs) / (1 - sn^2))
    }
  }
  bvn * asr / (2 * pi) + stats::pnorm(-h) * stats::pnorm(-k)
}

.mcop_bvnu_hi <- function(h, k, r, x, w) {
  tp <- 2 * pi
  neg <- r < 0
  k[neg] <- -k[neg]
  hk <- h * k
  bvn <- numeric(length(h))
  i <- which(abs(r) < 1)
  if (length(i)) {
    hh <- h[i]
    kk <- k[i]
    hki <- hk[i]
    rr <- r[i]
    as <- (1 - rr) * (1 + rr)
    a <- sqrt(as)
    bs <- (hh - kk)^2
    asr <- -(bs / as + hki) / 2
    cc <- (4 - hki) / 8
    dd <- (12 - hki) / 80
    b0 <- ifelse(asr > -100,
                 a * exp(asr) * (1 - cc * (bs - as) * (1 - dd * bs) / 3 +
                                   cc * dd * as^2), 0)
    b <- sqrt(bs)
    sp <- sqrt(tp) * stats::pnorm(-b / a)
    b0 <- b0 - ifelse(hki > -100,
                      exp(-hki / 2) * sp * b * (1 - cc * bs * (1 - dd * bs) / 3), 0)
    a2 <- a / 2
    acc <- 0
    for (j in seq_along(x)) {
      for (xx in c(1 - x[j], 1 + x[j])) {
        xs <- (a2 * xx)^2
        asr2 <- -(bs / xs + hki) / 2
        rs <- sqrt(1 - xs)
        sp2 <- 1 + cc * xs * (1 + 5 * dd * xs)
        ep <- exp(-(hki / 2) * xs / (1 + rs)^2) / rs
        acc <- acc + w[j] * ifelse(asr2 > -100, exp(asr2) * (sp2 - ep), 0)
      }
    }
    bvn[i] <- (a2 * acc - b0) / tp
  }
  out <- bvn
  pos <- r > 0
  out[pos] <- bvn[pos] + stats::pnorm(-pmax(h[pos], k[pos]))
  hgk <- !pos & h >= k
  out[hgk] <- -bvn[hgk]
  hlk <- which(!pos & h < k)
  L <- ifelse(h[hlk] < 0, stats::pnorm(k[hlk]) - stats::pnorm(h[hlk]),
              stats::pnorm(-h[hlk]) - stats::pnorm(-k[hlk]))
  out[hlk] <- L - bvn[hlk]
  out
}

# ---- inverse h-functions for the simulator ---------------------------------
# Plain-scale arguments; hinv12(w, u2) solves h12(u1, u2) = w for u1.

.mcop_base_hinv12 <- function(cop, w, u2) {
  th <- cop$par
  switch(cop$family,
    independence = w,
    gaussian = {
      s <- sqrt((1 - th) * (1 + th))
      stats::pnorm(stats::qnorm(w) * s + th * stats::qnorm(u2))
    },
    t = {
      nu <- cop$nu
      x2 <- stats::qt(u2, nu)
      stats::pt(stats::qt(w, nu + 1) * sqrt((nu + x2^2) * (1 - th^2) / (nu + 1)) +
                  th * x2, nu)
    },
    clayton = {
      if (th < .mcop_cla_small) return(w)
      # ((w^(-th/(1+th)) - 1) u2^(-th) + 1)^(-1/th), written with expm1/log1p
      a <- expm1(-th / (1 + th) * log(w)) * exp(-th * log(u2))
      exp(-log1p(a) / th)
    },
    gumbel = {
      # bisection on (0, 1) (tolerance 1e-12 required; run to 1e-15)
      lo <- rep(0, length(w))
      hi <- rep(1, length(w))
      a2 <- .mcop_ua_u(rep_len(u2, length(w)))
      for (it in 1:55) {
        mid <- (lo + hi) / 2
        hm <- exp(.mcop_gum_h12(.mcop_ua_u(mid), a2, th)$lu)
        up <- hm > w
        hi[up] <- mid[up]
        lo[!up] <- mid[!up]
      }
      (lo + hi) / 2
    },
    frank = {
      if (abs(th) < 1e-12) return(w)
      g <- -expm1(-th)
      E2 <- exp(-th * u2)
      -log1p(-w * g / (E2 * (1 - w) + w)) / th
    })
}

.mcop_hinv12 <- function(cop, w, u2) {
  b <- function(w, u2) .mcop_base_hinv12(cop, w, u2)
  switch(as.character(cop$rotation),
         "0" = b(w, u2),
         "90" = 1 - b(1 - w, u2),
         "180" = 1 - b(1 - w, 1 - u2),
         "270" = b(w, 1 - u2))
}

# hinv21(w, u1) solves h21(u1, u2) = w for u2.
.mcop_hinv21 <- function(cop, w, u1) {
  b <- function(w, u1) .mcop_base_hinv12(cop, w, u1)
  switch(as.character(cop$rotation),
         "0" = b(w, u1),
         "90" = b(w, 1 - u1),
         "180" = 1 - b(1 - w, 1 - u1),
         "270" = 1 - b(1 - w, u1))
}

# ---- Kendall's tau and tail dependence --------------------------------------

.mcop_debye1 <- function(th) {
  if (th == 0) return(1)
  f <- function(s) ifelse(s == 0, 1, s / expm1(s))
  stats::integrate(f, 0, th, rel.tol = 1e-12)$value / th
}

.mcop_tau <- function(cop) {
  th <- cop$par
  tau <- switch(cop$family,
                independence = 0,
                gaussian = ,
                t = (2 / pi) * asin(th),
                clayton = th / (th + 2),
                gumbel = 1 - 1 / th,
                frank = if (th == 0) 0 else 1 - (4 / th) * (1 - .mcop_debye1(th)))
  if (cop$rotation %in% c(90, 270)) -tau else tau
}

.mcop_taildep <- function(cop) {
  th <- cop$par
  lam <- switch(cop$family,
                independence = , gaussian = , frank = c(0, 0),
                t = rep(2 * stats::pt(-sqrt((cop$nu + 1) * (1 - th) / (1 + th)),
                                      cop$nu + 1), 2),
                clayton = c(2^(-1 / th), 0),
                gumbel = c(0, 2 - 2^(1 / th)))
  if (cop$rotation == 180) lam <- rev(lam)
  if (cop$rotation %in% c(90, 270)) lam <- c(0, 0)
  stats::setNames(lam, c("lower", "upper"))
}
