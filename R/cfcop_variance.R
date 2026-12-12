# ---------------------------------------------------------------------------
# Model D two-step variance:
#   iota_i  = D^{-1} [ g_i + phiF_i + phiPi_i ]
#   A_js    = (d g_j / d nu_js) / dnorm(nu_js)   (total derivative: nubar_j
#             recomputed; central difference of the analytic score, 1e-5)
#   phiF_i  = sum_t (1/n_G) sum_{(j,s) in G} A_js [1{xdd_it <= xdd_js} - F_G(xdd_js)]
#   phiPi_i = - G_pi Q^{-1} sum_t ztil_it xdd_it,
#   G_pi    = (1/N) sum_{j,s} A_js f_G(xdd_js) ztil_js',  Q = (1/N) sum ztil ztil'
#   V       = (N / (N - 1)) (1/N^2) sum_i iota_i iota_i'
# and the entity bootstrap of the whole procedure. Internal scale.
# ---------------------------------------------------------------------------

# Components of the stacked estimating function: for each, the model, its
# parameter vector, the frozen adaptive nodes, and the positions of its free
# parameters among the columns of G (`cols`) and in its own layout (`own`).
.cfcop_components <- function(est, mods, spec) {
  jm <- mods$jm
  lay <- jm$layout
  idx <- est$idx
  if (length(est$step1) == 1L || spec$method == "ml" && !is.null(est$ml)) {
    return(list(list(model = jm, par = est$psi, adapt = est$adapt,
                     cols = seq_along(idx), own = idx)))
  }
  comps <- list()
  for (k in seq_along(est$step1)) {
    s1 <- est$step1[[k]]
    cols <- which(vapply(lay$name[idx], function(nm)
      !is.null(est$s1map[[nm]]) && est$s1map[[nm]][["k"]] == k, NA))
    if (!length(cols)) next
    own <- vapply(lay$name[idx][cols], function(nm) est$s1map[[nm]][["j"]], 0)
    comps[[length(comps) + 1L]] <- list(model = mods$um[[k]], par = s1$run$par,
                                        adapt = s1$run$adapt, cols = cols, own = own)
  }
  wc <- which(est$om_free[idx])
  if (length(wc))
    comps[[length(comps) + 1L]] <- list(model = jm, par = est$psi, adapt = est$adapt,
                                        cols = wc, own = idx[wc])
  comps
}

# Derivatives of the entity estimating functions in the control of each row:
# A (n x q) = (d g_j / d nu_js) / dnorm(nu_js); for E2 also Bx (n x q) =
# d g_j / d xdd_js through the spline columns, nu held fixed (spline
# correction below). The rows of period position s are perturbed together: g_j depends
# only on the rows of entity j.
.cfcop_A <- function(est, mods, prep, spec, h = spec$dctl$h_nu) {
  comps <- .cfcop_components(est, mods, spec)
  q <- length(est$idx)
  n <- prep$n
  A <- matrix(0, n, q)
  Bx <- if (prep$estimator == "E2") matrix(0, n, q) else NULL
  nu <- prep$nu
  xdd <- prep$xdd
  hx <- h * stats::sd(xdd)
  g <- prep$g
  for (s in seq_len(max(prep$Ti))) {
    rs <- which(prep$pos == s)
    ent <- g[rs]
    for (cp in comps) {
      sc_at <- function(nu_new, xdd_new = NULL) {
        m <- .cfcop_with_control(cp$model, prep, nu_new, xdd_new)
        .mcop_eval(cp$par, m, cp$adapt)$scores[, cp$own, drop = FALSE]
      }
      np <- nu
      nm <- nu
      np[rs] <- nu[rs] + h
      nm[rs] <- nu[rs] - h
      dS <- (sc_at(np) - sc_at(nm)) / (2 * h)
      A[rs, cp$cols] <- dS[ent, , drop = FALSE] / stats::dnorm(nu[rs])
      if (!is.null(Bx)) {
        xp <- xdd
        xm <- xdd
        xp[rs] <- xdd[rs] + hx
        xm[rs] <- xdd[rs] - hx
        dX <- (sc_at(nu, xp) - sc_at(nu, xm)) / (2 * hx)
        Bx[rs, cp$cols] <- dX[ent, , drop = FALSE]
      }
    }
  }
  list(A = A, Bx = Bx)
}

# phiF by sorting, O(n log n) per group: for each row (i, t) of
# group G, (1/n_G) [ sum_{(j,s): xdd_js >= xdd_it} A_js - sum_{(j,s)} A_js
# F_G(xdd_js) ], F_G the empirical distribution function of the group;
# summed over the rows of each entity. Returns N x q.
.cfcop_phiF <- function(A, xdd, grp, g, N) {
  A <- as.matrix(A)
  out <- matrix(0, length(xdd), ncol(A))
  for (gv in unique(grp)) {
    r <- which(grp == gv)
    nG <- length(r)
    x <- xdd[r]
    o <- order(x)
    xs <- x[o]
    As <- A[r[o], , drop = FALSE]
    cs <- rbind(0, apply(As, 2L, cumsum))
    tot <- cs[nG + 1L, ]
    below <- findInterval(x, xs, left.open = TRUE)    # rows with xdd_js < xdd_it
    S <- matrix(tot, nG, ncol(A), byrow = TRUE) - cs[below + 1L, , drop = FALSE]
    Fh <- findInterval(xs, xs) / nG                     # F_G(xdd_js), sorted rows
    cG <- colSums(As * Fh)
    out[r, ] <- (S - matrix(cG, nG, ncol(A), byrow = TRUE)) / nG
  }
  rowsum(out, g, reorder = TRUE)[seq_len(N), , drop = FALSE]
}

# The O(n^2) double sum (reference for the tests).
.cfcop_phiF_slow <- function(A, xdd, grp, g, N) {
  A <- as.matrix(A)
  out <- matrix(0, length(xdd), ncol(A))
  for (gv in unique(grp)) {
    r <- which(grp == gv)
    nG <- length(r)
    x <- xdd[r]
    Fh <- vapply(x, function(u) sum(x <= u), 0) / nG
    for (a in seq_len(nG)) {
      w <- (x[a] <= x) - Fh
      out[r[a], ] <- colSums(A[r, , drop = FALSE] * w) / nG
    }
  }
  rowsum(out, g, reorder = TRUE)[seq_len(N), , drop = FALSE]
}

# Gaussian kernel density of the within residual in each group, Silverman's
# bandwidth (bw.nrd0), evaluated at the rows (binned FFT estimate,
# stats::density with 2^13 points, linear interpolation).
.cfcop_fT <- function(xdd, grp) {
  f <- numeric(length(xdd))
  for (gv in unique(grp)) {
    r <- which(grp == gv)
    x <- xdd[r]
    bw <- stats::bw.nrd0(x)
    de <- stats::density(x, bw = bw, n = 8192L, cut = 3)
    f[r] <- stats::approx(de$x, de$y, xout = x, rule = 2)$y
  }
  f
}

# phiPi (N x q): -G_pi Q^{-1} sum_t ztil_it xdd_it. With E2 the direct
# dependence of the spline columns on the within residual adds
# (1/N) sum Bx_js ztil_js' to G_pi.
# Spline correction of E2: the correction for the control nu alone is not
# enough; E2's spline columns B_j(xdd_hat) also depend on pi_hat through xdd_hat =
# xdd - ztil'(pi_hat - pi), which adds the term above (knots held at their
# estimated values, as usual for series estimators). E2 needs it for the
# stacked variance of T2.
.cfcop_phiPi <- function(A, Bx, prep) {
  Zt <- prep$Zt
  N <- prep$N
  q <- ncol(A)
  if (!ncol(Zt)) return(matrix(0, N, q))
  fT <- .cfcop_fT(prep$xdd, prep$grp)
  Gpi <- crossprod(A * fT, Zt) / N
  if (!is.null(Bx)) Gpi <- Gpi + crossprod(Bx, Zt) / N
  Q <- crossprod(Zt) / N
  Hz <- rowsum(Zt * prep$xdd, prep$g, reorder = TRUE)
  -Hz %*% solve(Q, t(Gpi))
}

# Influence functions (internal scale, free coordinates) and variances.
.cfcop_influence <- function(est, mods, prep, spec) {
  N <- prep$N
  Dinv <- tryCatch(solve(est$D), error = function(e) NULL)
  q <- length(est$idx)
  if (is.null(Dinv)) {
    na <- matrix(NA_real_, N, q)
    return(list(naive = na, analytic = na, A = NULL, phiF = NULL, phiPi = NULL))
  }
  AB <- .cfcop_A(est, mods, prep, spec)
  phiF <- .cfcop_phiF(AB$A, prep$xdd, prep$grp, prep$g, N)
  phiPi <- .cfcop_phiPi(AB$A, AB$Bx, prep)
  list(naive = est$G %*% t(Dinv), analytic = (est$G + phiF + phiPi) %*% t(Dinv),
       A = AB$A, Bx = AB$Bx, phiF = phiF, phiPi = phiPi, Dinv = Dinv)
}

.cfcop_V_of <- function(iota) {
  N <- nrow(iota)
  V <- (N / (N - 1)) * crossprod(iota) / N^2
  (V + t(V)) / 2
}

# ---- entity bootstrap of the whole procedure ------------------------------------

# Resample entities with replacement (new ids 1..N), rerun the first stage,
# the ranks and the estimation from the full-sample estimate (one start per
# stage). Returns the B x p matrix of Model D estimates (reported link
# scale), NA rows for failed replications.
.cfcop_bootstrap <- function(spec, data, coef_rep, fixed_rep, B, seed) {
  id <- spec$id
  ids <- unique(data[[id]])
  N <- length(ids)
  rows_of <- split(seq_len(nrow(data)), match(data[[id]], ids))
  out <- matrix(NA_real_, B, length(coef_rep), dimnames = list(NULL, names(coef_rep)))
  nfail <- 0L
  nirr <- 0L
  sp <- spec
  sp$control$quad_check <- FALSE
  # resampled entities repeat their values of x: the ties rule applies to
  # the estimation sample, not to the bootstrap samples
  sp$dctl$allow_ties <- TRUE
  # so does the refusal of a discrete regressor. It was decided on the
  # estimation sample; a bootstrap
  # sample that has lost the entities carrying some of the values would be
  # refused, and the replications omitted would be a selected subset
  sp$resample <- TRUE
  draws <- .mcop_with_seed(seed, lapply(seq_len(B), function(b) sample.int(N, N, replace = TRUE)))
  for (b in seq_len(B)) {
    pick <- draws[[b]]
    rr <- unlist(rows_of[pick], use.names = FALSE)
    db <- data[rr, , drop = FALSE]
    db[[id]] <- rep(seq_len(N), lengths(rows_of[pick]))
    rownames(db) <- NULL
    r <- tryCatch(suppressWarnings(suppressMessages({
      pb <- .cfcop_prepare(db, sp)
      mb <- .cfcop_models(pb, sp)
      eb <- .cfcop_estimate(pb, mb, sp, start = coef_rep, fixed_rep = fixed_rep,
                            boundary = FALSE)
      list(coef = .cfcop_rep_coef(eb, mb), regular = eb$regular)
    })), error = function(e) NULL)
    if (is.null(r) || !all(names(coef_rep) %in% names(r$coef))) {
      nfail <- nfail + 1L
      next
    }
    if (!isTRUE(r$regular)) nirr <- nirr + 1L
    out[b, ] <- r$coef[names(coef_rep)]
  }
  attr(out, "n_failed") <- nfail
  attr(out, "n_irregular") <- nirr
  out
}

# Model D coefficient vector (reported link scale) of an estimate.
.cfcop_rep_coef <- function(est, mods) {
  map <- mods$map_j
  keep <- !is.na(map)
  stats::setNames((est$psi / est$sc)[keep], unname(map[keep]))
}
