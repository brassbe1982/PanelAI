# ---------------------------------------------------------------------------
# Model B: outcome-scale covariance decomposition, used by dependence():
#   Cov(y_k, y_l | x) = Cov(m_k(eta_k), m_l(eta_l) | x)      persistent layer
#                     + E[Cov(y_k, y_l | x, b) | x]           period layer
# with m_k(eta) = E[y_k | x, b] and eta = w'gamma + b, averaged over rows.
#
# Computation: the indirect route takes the period layer as the total
# covariance (from joint cell probabilities, counts truncated at the
# 1 - 1e-10 quantile) minus the persistent layer. Here the period layer is
# computed directly and the total is the sum of the two layers; the two
# routes are the same identity (law of total covariance), but the direct one
# avoids the cancellation and also covers continuous (Gaussian, Tobit)
# margins, which have no cells. Given b, Hoeffding's formula on the normal
# scores of the copula gives Cov(y_k, y_l | x, b) as an integral of
# D(z1, z2) = C(pnorm(z1), pnorm(z2)) - pnorm(z1) pnorm(z2) against the
# Stieltjes measures of the margin transforms (src/covdec.cpp). D and its
# tail integrals are tabulated once per copula on a uniform grid of [-8, 8]
# (spacing 1/8; 1/4 for the non-pivot pair of a non-elliptical vine, whose
# distribution function is itself an integral over the pivot) and
# interpolated; the persistent layer and the period layer use the
# non-adaptive Gauss-Hermite rule over (b_k, b_l) with `nq` nodes per
# dimension (the period layer over b_l only when outcome k is Gaussian, whose
# measure does not depend on b). Counts are truncated at the 1 - 1e-10
# quantile; ordered outcomes use their original integer codes.
# ---------------------------------------------------------------------------

.mcop_cov_L <- 8

# Cumulative integration operator on a uniform grid: (A %*% f)[j] is the
# integral of the interpolating cubic of f from g[j] to g[G] (f = 0 outside
# the grid; fourth-order panel rule h/24 (-f[j-1] + 13 f[j] + 13 f[j+1] - f[j+2])).
.mcop_cov_cumop <- function(G, h) {
  P <- matrix(0, G - 1L, G)
  for (m in seq_len(G - 1L)) {
    cols <- c(m - 1L, m, m + 1L, m + 2L)
    wts <- h / 24 * c(-1, 13, 13, -1)
    ok <- cols >= 1L & cols <= G
    P[m, cols[ok]] <- wts[ok]
  }
  A <- matrix(0, G, G)
  for (j in seq_len(G - 1L)) A[j, ] <- colSums(P[j:(G - 1L), , drop = FALSE])
  A
}

# Pad a table by two rows and columns on each side (constant extension).
.mcop_cov_pad <- function(M) {
  G <- nrow(M)
  ri <- c(1L, 1L, seq_len(G), G, G)
  M[ri, ri]
}

# Tables of D and its tail integrals from the matrix of copula distribution
# function values Cm[i, j] = C(pnorm(g[i]), pnorm(g[j])).
.mcop_cov_tables <- function(Cm, g, h) {
  G <- length(g)
  P <- stats::pnorm(g)
  D <- Cm - outer(P, P)
  A <- .mcop_cov_cumop(G, h)
  R1 <- D %*% t(A)        # R1[i, j] = int_{g_j}^L D(g_i, s) ds
  R2 <- A %*% D           # R2[i, j] = int_{g_i}^L D(s, g_j) ds
  TT <- A %*% R1          # TT[i, j] = int_{g_i}^L int_{g_j}^L D
  list(lo = g[1L], h = h, G = G, D = .mcop_cov_pad(D), R1 = .mcop_cov_pad(R1),
       R2 = .mcop_cov_pad(R2), T = .mcop_cov_pad(TT), zero = all(D == 0))
}

.mcop_cov_tables_t <- function(tb) {
  list(lo = tb$lo, h = tb$h, G = tb$G, D = t(tb$D), R1 = t(tb$R2), R2 = t(tb$R1),
       T = t(tb$T), zero = tb$zero)
}

# Distribution function of a pair copula on the grid. Closed forms by the
# compiled kernel; the t copula by C(u1, u2) = int_0^u2 h12(u1, v) dv
# (16-point Gauss-Legendre on each grid panel, cumulated).
.mcop_cov_Cgrid_pair <- function(cop, g) {
  G <- length(g)
  if (cop$family != "t") {
    a1 <- .mcop_ua_z(rep(g, G))
    a2 <- .mcop_ua_z(rep(g, each = G))
    return(matrix(.mcop_kernel_values_cpp(cop, a1, a2)[, "C"], G, G))
  }
  gl <- .mcop_gauss_legendre(16L)
  hw <- diff(g) / 2
  s <- as.vector(outer(gl$x, hw) + rep(g[-G] + hw, each = 16L))
  ws <- as.vector(outer(gl$w, hw)) * stats::dnorm(s)
  ns <- length(s)
  # t scores computed once per grid point and node, not once per pair
  ag <- .mcop_ua_z(g)
  ag$tsc <- .mcop_tsc(ag, cop$nu)
  ag$tdf <- cop$nu
  av <- .mcop_ua_z(s)
  av$tsc <- .mcop_tsc(av, cop$nu)
  av$tdf <- cop$nu
  hv <- exp(.mcop_h12(cop, .mcop_ua_sub(ag, rep(seq_len(G), times = ns)),
                      .mcop_ua_sub(av, rep(seq_len(ns), each = G)))$lu)
  Hm <- matrix(hv * rep(ws, each = G), G, ns)              # column per node
  panel <- Hm %*% kronecker(diag(G - 1L), matrix(1, 16L, 1L))   # G x (G - 1)
  # C(u1, pnorm(-8)) is below 1e-15 and set to 0
  cbind(0, t(apply(panel, 1L, cumsum)))
}

# Distribution function of the pair (A, B) of a D-vine on the grid:
# C_AB(u1, u3) = int C13_2(h12(u1, v), h21(v, u3)) dv (pivot nodes of
# .mcop_vgrid(0.5)).
.mcop_cov_Cgrid_vine <- function(vine, g) {
  G <- length(g)
  vg <- .mcop_vgrid(0.5, 5)
  au <- .mcop_ua_z(g)
  out <- matrix(0, G, G)
  ii <- rep(seq_len(G), G)
  jj <- rep(seq_len(G), each = G)
  for (q in seq_along(vg$z)) {
    v <- .mcop_ua_z(rep(vg$z[q], G))
    a1 <- .mcop_h12(vine$c12, au, v)
    a3 <- .mcop_h21(vine$c23, v, au)
    out <- out + vg$w[q] * matrix(.mcop_C(vine$c13, .mcop_ua_sub(a1, ii),
                                          .mcop_ua_sub(a3, jj)), G, G)
  }
  out
}

# Tables of the copula of the pair (k, l) (formula order, first argument k),
# memoised in `cache` by the copula parameters.
.mcop_cov_table <- function(fit, pp, k, l, cache = NULL) {
  K <- fit$K
  jm <- fit$mcop
  L <- .mcop_cov_L
  key <- NULL
  build <- function(kind, obj, h) {
    key <<- paste(kind, h, paste(format(unlist(obj), digits = 17), collapse = "|"))
    if (!is.null(cache) && !is.null(cache[[key]])) return(cache[[key]])
    g <- seq(-L, L, by = h)
    # the independence copula, or a Gaussian pair with correlation 0
    indep <- function(cp) cp$family == "independence" ||
      (cp$family == "gaussian" && isTRUE(cp$par == 0))
    allind <- if (kind == "pair") indep(obj) else all(vapply(obj, indep, NA))
    tb <- if (allind) {
      .mcop_cov_tables(outer(stats::pnorm(g), stats::pnorm(g)), g, h)
    } else if (kind == "pair") {
      .mcop_cov_tables(.mcop_cov_Cgrid_pair(obj, g), g, h)
    } else {
      .mcop_cov_tables(.mcop_cov_Cgrid_vine(obj, g), g, h)
    }
    if (!is.null(cache)) assign(key, tb, envir = cache)
    tb
  }
  if (K == 2L) {
    tb <- build("pair", pp$cop, 1 / 8)
    return(if (k == 1L) tb else .mcop_cov_tables_t(tb))
  }
  o <- jm$order
  A <- o[["A"]]; B <- o[["B"]]; P <- o[["P"]]
  if (setequal(c(k, l), c(A, P))) {
    tb <- build("pair", pp$vine$c12, 1 / 8)          # arguments (u_A, u_P)
    return(if (k == A) tb else .mcop_cov_tables_t(tb))
  }
  if (setequal(c(k, l), c(P, B))) {
    tb <- build("pair", pp$vine$c23, 1 / 8)          # arguments (u_P, u_B)
    return(if (k == P) tb else .mcop_cov_tables_t(tb))
  }
  # (A, B): bivariate margin of the vine
  ty <- jm$copula$type
  allg <- ty %in% c("gaussian", "independence") ||
    (ty == "mixed" && all(vapply(pp$vine, function(cp)
      cp$family %in% c("gaussian", "independence"), NA)))
  if (allg || ty == "t") {
    R <- .mcop_cop_corr(pp, jm)
    cp <- if (ty == "t") list(family = "t", rotation = 0, par = R[A, B], nu = pp$vine$c12$nu)
      else if (R[A, B] == 0) list(family = "independence", rotation = 0, par = NA)
      else list(family = "gaussian", rotation = 0, par = R[A, B])
    tb <- build("pair", cp, 1 / 8)
  } else {
    tb <- build("vine", pp$vine, 1 / 4)
  }
  if (k == A) tb else .mcop_cov_tables_t(tb)
}

# Margin description for src/covdec.cpp.
.mcop_cov_margin <- function(fit, pp, k) {
  mg <- fit$margins[k]
  kap <- numeric(0)
  gaps <- numeric(0)
  if (mg == "oprobit") {
    kap <- as.numeric(pp$kappa[[k]])
    lv <- as.numeric(fit$levels[[k]])
    gaps <- diff(lv)
  }
  list(type = unname(.mcop_margin_code[mg]),
       sigma = if (mg %in% c("gaussian", "tobit")) pp$sigma[k] else 1,
       alpha = if (mg == "negbin") pp$alpha[k] else 1,
       kappa = kap, gaps = gaps)
}

# Conditional mean m_k(eta) = E[y_k | x, b] (eta includes b).
.mcop_cov_m <- function(fit, pp, k, eta) {
  switch(fit$margins[k],
    gaussian = eta,
    probit = stats::pnorm(eta),
    oprobit = {
      lv <- as.numeric(fit$levels[[k]])
      kap <- pp$kappa[[k]]
      out <- lv[length(lv)]
      for (j in seq_along(kap)) out <- out - (lv[j + 1L] - lv[j]) * stats::pnorm(kap[j] - eta)
      out
    },
    poisson = , negbin = exp(eta),
    tobit = {
      s <- pp$sigma[k]
      eta * stats::pnorm(eta / s) + s * stats::dnorm(eta / s)
    })
}

# Gauss-Hermite nodes of N(0, S) (2 x 2 or 1 x 1), with normalised weights;
# product nodes with weight below 1e-14 are dropped (as in joint_prob()).
.mcop_cov_nodes <- function(S, nq) {
  d <- nrow(S)
  if (all(S == 0)) return(list(B = matrix(0, 1L, d), w = 1))
  # a random effect with zero variance (at the boundary sd_b = 0) is
  # not integrated over
  pos <- which(diag(S) > 0)
  if (length(pos) < d) {
    n1 <- .mcop_cov_nodes(S[pos, pos, drop = FALSE], nq)
    B <- matrix(0, nrow(n1$B), d)
    B[, pos] <- n1$B
    return(list(B = B, w = n1$w))
  }
  gh <- .mcop_gauss_hermite(nq)
  ix <- as.matrix(expand.grid(rep(list(seq_len(nq)), d)))
  X <- matrix(gh$x[ix], ncol = d)
  lw <- rowSums(matrix(log(gh$w[ix]), ncol = d)) - (d / 2) * log(pi)
  keep <- lw > log(1e-14)
  X <- X[keep, , drop = FALSE]
  w <- exp(lw[keep])
  # nodes ordered by the first coordinate, so that b_k (= L[1, 1] x_1) is
  # constant over runs of nodes (src/covdec.cpp reuses the measure of k)
  o <- do.call(order, as.data.frame(X))
  X <- X[o, , drop = FALSE]
  w <- w[o]
  L <- tryCatch(t(chol(S)), error = function(e) {
    ee <- eigen(S, symmetric = TRUE)
    ee$vectors %*% diag(sqrt(pmax(ee$values, 0)), d)
  })
  list(B = sqrt(2) * X %*% t(L), w = w / sum(w))
}

# Per-row persistent and period layers of the pair (k, l) at `par` (reported
# link scale): an n x 3 matrix (persistent, period, total).
.mcop_cov_rows <- function(par, fit, k, l, rows, nq, cache = NULL) {
  pp <- .mcop_parts(par, fit)
  xb <- .mcop_xb_rows(par, fit, rows)
  S <- pp$Sigma_b[c(k, l), c(k, l)]
  n <- nrow(xb)
  # persistent layer: Cov over b of the conditional means
  nd <- .mcop_cov_nodes(S, nq)
  Q <- length(nd$w)
  ek <- xb[, k] + rep(nd$B[, 1L], each = n)
  el <- xb[, l] + rep(nd$B[, 2L], each = n)
  mk <- matrix(.mcop_cov_m(fit, pp, k, ek), n, Q)
  ml <- matrix(.mcop_cov_m(fit, pp, l, el), n, Q)
  pers <- drop((mk * ml) %*% nd$w) - drop(mk %*% nd$w) * drop(ml %*% nd$w)
  # period layer
  gk <- fit$margins[k] == "gaussian"
  gl <- fit$margins[l] == "gaussian"
  tb <- .mcop_cov_table(fit, pp, k, l, cache)
  if (tb$zero) {
    per <- numeric(n)
  } else {
    if (gk && gl) {
      np <- list(B = matrix(0, 1L, 2L), w = 1)
    } else if (gk || gl) {
      j <- if (gk) 2L else 1L
      n1 <- .mcop_cov_nodes(S[j, j, drop = FALSE], nq)
      B <- matrix(0, length(n1$w), 2L)
      B[, j] <- n1$B[, 1L]
      np <- list(B = B, w = n1$w)
    } else {
      np <- nd
    }
    per <- .mcop_covdec_call(tb, xb[, k], xb[, l], np$B[, 1L], np$B[, 2L], np$w,
                             .mcop_cov_margin(fit, pp, k), .mcop_cov_margin(fit, pp, l))
  }
  cbind(persistent = pers, period = per, total = pers + per)
}
