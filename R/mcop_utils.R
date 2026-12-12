# ---------------------------------------------------------------------------
# Model B pure-R reference implementation: numerical helpers,
# two-tailed uniform arguments and Gauss quadrature nodes.
#
# The reference is the yardstick for the compiled code: every
# formula of the model is typed literally, in vectorised base R,
# for clarity and accuracy rather than speed. Nothing here is exported.
# ---------------------------------------------------------------------------

# ---- elementary helpers -----------------------------------------------------

# softplus(x) = log(1 + exp(x)); x itself for x > 30.
.mcop_softplus <- function(x) {
  out <- x
  i <- which(x <= 30)
  out[i] <- log1p(exp(x[i]))
  out
}

# logexpm1(t) = log(exp(t) - 1) for t > 0; t + log1p(-exp(-t)) for t > 30.
.mcop_logexpm1 <- function(t) {
  out <- t
  i <- which(t <= 30)
  out[i] <- log(expm1(t[i]))
  j <- which(t > 30)
  out[j] <- t[j] + log1p(-exp(-t[j]))
  out
}

# log1mexp(a) = log(1 - exp(a)) for a <= 0, accurate on both sides of -log 2.
.mcop_log1mexp <- function(a) {
  out <- a
  i <- which(a > -log(2))
  out[i] <- log(-expm1(a[i]))
  j <- which(a <= -log(2))
  out[j] <- log1p(-exp(a[j]))
  out
}

# log(sum(exp(x))) of a vector.
.mcop_lse <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

# Row-wise log-sum-exp of a matrix.
.mcop_lse_rows <- function(M) {
  m <- apply(M, 1L, max)
  m[!is.finite(m)] <- 0
  out <- m + log(rowSums(exp(M - m)))
  out
}

# Grouped log-sum-exp: x values, g group index in 1..G (any order).
.mcop_lse_group <- function(x, g, G) {
  f <- factor(g, levels = seq_len(G))
  m <- vapply(split(x, f), function(v) if (length(v)) max(v) else -Inf, 0)
  mf <- m
  mf[!is.finite(mf)] <- 0
  s <- vapply(split(exp(x - mf[g]), f), sum, 0)
  out <- mf + log(s)
  out[m == -Inf] <- -Inf
  unname(out)
}

# ---- two-tailed uniform arguments -------------------------------------------
#
# A uniform value u in [0, 1] is carried as the list
#   lu = log u, ls = log(1 - u), flag (0 interior, 1 = "zero", 2 = "one"),
#   z (optional normal score qnorm(u)), tsc (optional Student-t score) with
#   its degrees of freedom tdf.
# The boundary values u = 0 and u = 1 are flags, never rounded numbers
# (boundary rules). Interior values are clamped on the log scale only: lu, ls >=
# -700 and scores in [-37.5, 37.5].
#
# Clamping: when lu (or ls) is clamped to -700, the complement is
# reset to log1mexp(-700) so that the pair stays consistent; without this,
# lu = pnorm(40, log.p = TRUE) underflows to exactly 0 and log(-lu) in the
# Gumbel formulas is -Inf.
.mcop_ua <- function(lu, ls, z = NULL, flag = NULL, tsc = NULL, tdf = NA_real_) {
  n <- length(lu)
  if (is.null(flag)) flag <- integer(n)
  int <- flag == 0L
  lo <- which(int & lu < -700)
  lu[lo] <- -700
  ls[lo] <- .mcop_log1mexp(-700)
  hi <- which(int & ls < -700)
  ls[hi] <- -700
  lu[hi] <- .mcop_log1mexp(-700)
  f1 <- which(flag == 1L)
  f2 <- which(flag == 2L)
  lu[f1] <- -Inf
  ls[f1] <- 0
  lu[f2] <- 0
  ls[f2] <- -Inf
  if (!is.null(z)) {
    z <- pmin(pmax(z, -37.5), 37.5)
    z[f1] <- -Inf
    z[f2] <- Inf
  }
  if (!is.null(tsc)) {
    tsc[f1] <- -Inf
    tsc[f2] <- Inf
  }
  list(lu = lu, ls = ls, z = z, flag = as.integer(flag), tsc = tsc, tdf = tdf)
}

# From plain u in [0, 1] (tests and simulator only).
.mcop_ua_u <- function(u) {
  flag <- integer(length(u))
  flag[u <= 0] <- 1L
  flag[u >= 1] <- 2L
  .mcop_ua(log(u), log1p(-u), flag = flag)
}

# From a normal score z (accurate in both tails).
.mcop_ua_z <- function(z) {
  .mcop_ua(stats::pnorm(z, log.p = TRUE), stats::pnorm(-z, log.p = TRUE), z = z)
}

.mcop_ua_len <- function(a) length(a$lu)

.mcop_ua_sub <- function(a, i) {
  list(lu = a$lu[i], ls = a$ls[i], z = if (!is.null(a$z)) a$z[i],
       flag = a$flag[i], tsc = if (!is.null(a$tsc)) a$tsc[i], tdf = a$tdf)
}

.mcop_ua_rep <- function(a, i) .mcop_ua_sub(a, i)

# Concatenate two arguments (scores kept only if present in both).
.mcop_ua_c <- function(a, b) {
  list(lu = c(a$lu, b$lu), ls = c(a$ls, b$ls),
       z = if (!is.null(a$z) && !is.null(b$z)) c(a$z, b$z),
       flag = c(a$flag, b$flag),
       tsc = if (!is.null(a$tsc) && !is.null(b$tsc) && identical(a$tdf, b$tdf))
         c(a$tsc, b$tsc),
       tdf = if (identical(a$tdf, b$tdf)) a$tdf else NA_real_)
}

# Replace the elements i of a by b (same fields).
.mcop_ua_set <- function(a, i, b) {
  a$lu[i] <- b$lu
  a$ls[i] <- b$ls
  a$flag[i] <- b$flag
  if (!is.null(a$z)) {
    if (is.null(b$z)) a$z <- NULL else a$z[i] <- b$z
  }
  if (!is.null(a$tsc)) {
    if (is.null(b$tsc) || !identical(a$tdf, b$tdf)) a$tsc <- NULL
    else a$tsc[i] <- b$tsc
  }
  a
}

# Reflection u -> 1 - u: exchanges lu and ls, flips scores and flags.
.mcop_ua_flip <- function(a) {
  list(lu = a$ls, ls = a$lu, z = if (!is.null(a$z)) -a$z,
       flag = c(0L, 2L, 1L)[a$flag + 1L], tsc = if (!is.null(a$tsc)) -a$tsc,
       tdf = a$tdf)
}

# Normal score qnorm(u) without a pnorm/qnorm round trip.
.mcop_zs <- function(a) {
  if (!is.null(a$z)) return(a$z)
  z <- numeric(length(a$lu))
  i <- which(a$flag == 0L & a$lu < a$ls)
  z[i] <- stats::qnorm(a$lu[i], log.p = TRUE)
  j <- which(a$flag == 0L & a$lu >= a$ls)
  z[j] <- -stats::qnorm(a$ls[j], log.p = TRUE)
  z <- pmin(pmax(z, -37.5), 37.5)
  z[a$flag == 1L] <- -Inf
  z[a$flag == 2L] <- Inf
  z
}

# Student-t score with nu degrees of freedom.
.mcop_tsc <- function(a, nu) {
  if (!is.null(a$tsc) && isTRUE(all.equal(a$tdf, nu, tolerance = 0)))
    return(a$tsc)
  x <- numeric(length(a$lu))
  i <- which(a$flag == 0L & a$lu < a$ls)
  x[i] <- stats::qt(a$lu[i], nu, log.p = TRUE)
  j <- which(a$flag == 0L & a$lu >= a$ls)
  x[j] <- -stats::qt(a$ls[j], nu, log.p = TRUE)
  x[a$flag == 1L] <- -Inf
  x[a$flag == 2L] <- Inf
  x
}

# u itself (plain scale).
.mcop_u <- function(a) exp(a$lu)

# ---- Gauss quadrature nodes by Golub-Welsch ---------------------------------
#
# The nodes are the eigenvalues of the symmetric tridiagonal Jacobi matrix of
# the orthonormal polynomials. Each node is then polished by Newton steps on
# the orthonormal polynomial of degree n, and the weight is recomputed from
# the Christoffel function w_i = 1 / sum_k p_k(x_i)^2, which keeps relative
# accuracy for the tiny weights of the outer Hermite nodes. Rules are
# symmetrised exactly.

# Orthonormal polynomials p_0..p_n at x by their three-term recurrence
# x p_k = b_{k+1} p_{k+1} + b_k p_{k-1}; returns an length(x) x (n+1) matrix.
.mcop_orthopoly <- function(x, n, b, p0) {
  P <- matrix(0, length(x), n + 1L)
  P[, 1L] <- p0
  if (n >= 1L) P[, 2L] <- x * p0 / b[1L]
  if (n >= 2L) for (k in 2L:n) {
    P[, k + 1L] <- (x * P[, k] - b[k - 1L] * P[, k - 1L]) / b[k]
  }
  P
}

.mcop_golub_welsch <- function(n, b, p0, mu0) {
  if (n == 1L) return(list(x = 0, w = mu0))
  J <- matrix(0, n, n)
  J[cbind(1:(n - 1L), 2:n)] <- b[seq_len(n - 1L)]
  J[cbind(2:n, 1:(n - 1L))] <- b[seq_len(n - 1L)]
  e <- eigen(J, symmetric = TRUE)
  x <- sort(e$values)
  # Newton polish on p_n, with p_n' from the derivative recurrence.
  for (it in 1:3) {
    P <- .mcop_orthopoly(x, n, b, p0)
    D <- matrix(0, length(x), n + 1L)
    D[, 2L] <- p0 / b[1L]
    if (n >= 2L) for (k in 2L:n) {
      D[, k + 1L] <- (P[, k] + x * D[, k] - b[k - 1L] * D[, k - 1L]) / b[k]
    }
    x <- x - P[, n + 1L] / D[, n + 1L]
  }
  x <- (x - rev(x)) / 2
  P <- .mcop_orthopoly(x, n - 1L, b, p0)
  w <- 1 / rowSums(P^2)
  w <- (w + rev(w)) / 2
  list(x = x, w = w)
}

# Gauss-Hermite rule for the weight exp(-x^2) on the real line
# (the convention of statmod::gauss.quad(n, "hermite")).
.mcop_gauss_hermite <- function(n) {
  n <- as.integer(n)
  stopifnot(n >= 1L)
  key <- paste0("gh", n)
  if (!is.null(.mcop_cache[[key]])) return(.mcop_cache[[key]])
  b <- sqrt(seq_len(max(n, 1L)) / 2)
  out <- .mcop_golub_welsch(n, b, pi^(-1 / 4), sqrt(pi))
  assign(key, out, envir = .mcop_cache)
  out
}

# Gauss-Legendre rule on [-1, 1].
.mcop_gauss_legendre <- function(n) {
  n <- as.integer(n)
  stopifnot(n >= 1L)
  key <- paste0("gl", n)
  if (!is.null(.mcop_cache[[key]])) return(.mcop_cache[[key]])
  k <- seq_len(max(n, 1L))
  b <- k / sqrt(4 * k^2 - 1)
  out <- .mcop_golub_welsch(n, b, sqrt(1 / 2), 2)
  assign(key, out, envir = .mcop_cache)
  out
}

.mcop_cache <- new.env(parent = emptyenv())
