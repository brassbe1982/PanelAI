# Helpers for the Model C tests.

dc_full <- function() identical(Sys.getenv("NOT_CRAN"), "true")

# The four-wave threshold of the default is 200 entities and 10%. Tests
# written for a panel with 100 to 199 four-wave entities under a threshold of
# 100 pass that threshold in `control`, so that they fit the form they were
# written for (split = "auto" -> "full", no warning of rule F4, the notes of a
# panel above the threshold); a user-supplied threshold is applied as given.
dc_thr100 <- c(share = 0.10, n = 100)

# Drop entities whose modelled sequence has a block of more than three
# periods (tobit fixtures with long censored runs).
dc_drop_long <- function(d, margin) {
  if (margin != "tobit") return(d)
  keep <- vapply(split(d$y, d$id), function(y) {
    p <- .dyncop_entity_pieces(y[-1L] > 0)
    is.null(attr(p, "too_long"))
  }, NA)
  d[d$id %in% as.integer(names(keep)[keep]), , drop = FALSE]
}

# A fixture: data, prepared model and parameter points (internal scale).
dc_fix <- function(margin, copula = "gaussian", T = 3, N = 20, seed = 1, split = "full",
                   initial = "wooldridge", rotation = 0, gas = FALSE, gap_power = FALSE,
                   gap = NULL, covlink = FALSE, T_dist = NULL, natural = NULL, nq = 11L,
                   adaptive = TRUE, data = NULL) {
  tr <- panel_dyncop_truth(margin, copula, rotation,
                           design = if (initial == "heckman") "heckman_exact" else
                             "wooldridge_exact", natural = natural, gas = gas,
                           gap_power = gap_power)
  d <- if (is.null(data)) panel_dyncop_sim(N, T, truth = tr, design = tr$design, gap = gap,
                                            T_dist = T_dist,
                                            seed = seed) else data
  d <- dc_drop_long(d, margin)
  d$w <- as.numeric(d$time %% 2 == 0)
  fs <- panel_frame(y ~ x, d, "id", "time")
  m <- .dyncop_model(fs, margin, initial = initial, copula = copula, rotation = rotation,
                     theta_link = if (covlink) ~ w else ~1,
                     gap = if (!is.null(gap)) "gap", gap_link = if (gap_power) "power" else "none",
                     gas = gas, nq = nq, adaptive = adaptive, threads = 1L, quiet = TRUE)
  if (split == "total" && margin %in% .dyncop_latent_normal) m$family <- "gaussian"
  m <- .dyncop_prepare(m, split)
  lay <- m$layout
  base <- if (split == "total" && !is.null(tr$total)) tr$total$link else tr$link
  p <- stats::setNames(numeric(nrow(lay)), lay$name)
  com <- intersect(names(base), lay$name)
  p[com] <- base[com]
  if (covlink) p["cop:w"] <- 0.3
  if (split == "total" && !"cop:z_r2" %in% lay$name) p <- p[lay$name]
  pint <- p * lay$scale
  set.seed(seed + 100)
  pert <- pint + stats::rnorm(length(pint), 0, 0.1)
  list(d = d, m = m, truth = tr, par = list(truth = pint, pert = pert))
}

# Relative gradient error of the analytic gradient against numDeriv
# (adaptation frozen).
dc_grad_err <- function(p, m, adapt, nq = m$nq) {
  g <- attr(.dyncop_loglik(p, m, adapt = adapt, gradient = TRUE, nq = nq), "gradient")
  gn <- numDeriv::grad(function(q) sum(.dyncop_loglik(q, m, adapt = adapt, nq = nq)), p)
  stats::setNames(abs(g - gn) / pmax(1, abs(gn)), m$layout$name)
}

# Engine spec of one part for direct function-level tests.
dc_spec <- function(m, p, adapt = NULL, nq = m$nq, k = 1L) {
  pp <- .dyncop_unpack(p, m)
  inp <- .dyncop_inputs(p, m, pp)[[k]]
  .dyncop_spec(m, inp, adapt, nq, pp)
}

# Sigma points of a normal vector z ~ N(0, S): 2d points with equal weights
# that reproduce the first two moments exactly (so the average of a
# quadratic function over them is its exact expectation).
# The axis points are rotated by a fixed random orthogonal matrix, so that no
# point has a single non-zero primitive (such points can be fitted exactly
# within an entity, which makes the floored likelihood unbounded as sigma -> 0).
dc_sigma_points <- function(S) {
  d <- nrow(S)
  L <- t(chol(S))
  Q <- .mcop_with_seed(77, qr.Q(qr(matrix(stats::rnorm(d * d), d))))
  LQ <- L %*% Q
  P <- cbind(sqrt(d) * LQ, -sqrt(d) * LQ)
  t(P)
}

# Linear Gaussian dynamic panel with a closed-form likelihood: y_1 ~ N(0, 1),
# x_2..x_{M+1} ~ N(0, 1) (x_1 ~ N(0, 1) added for the package's init.x
# column), composite errors v ~ N(0, Sv). Returns a data frame of 2d
# pseudo-entities (sigma points), `rep` copies each.
dc_c2_data <- function(M, lam, beta, xi, c0, Sv, rep = 1L, id0 = 0L, gap = NULL) {
  d <- 2L + 2L * M
  S <- diag(d)
  S[(M + 3L):d, (M + 3L):d] <- Sv
  Z <- dc_sigma_points(S)
  # columns: y1, x1, x_2..x_{M+1}, v_2..v_{M+1}
  n <- nrow(Z)
  Y <- matrix(0, n, M + 1L)
  X <- matrix(0, n, M + 1L)
  Y[, 1L] <- Z[, 1L]
  X[, 1L] <- Z[, 2L]
  for (t in 2:(M + 1L)) {
    X[, t] <- Z[, 1L + t]
    Y[, t] <- c0 + beta * X[, t] + lam * Y[, t - 1L] + xi * Y[, 1L] + Z[, M + 1L + t]
  }
  ids <- rep(seq_len(n * rep), each = M + 1L) + id0
  Yr <- Y[rep(seq_len(n), rep), , drop = FALSE]
  Xr <- X[rep(seq_len(n), rep), , drop = FALSE]
  out <- data.frame(id = ids, time = rep(seq_len(M + 1L), n * rep),
                    y = as.vector(t(Yr)), x = as.vector(t(Xr)))
  if (!is.null(gap)) out$gap <- gap
  out
}

# Evaluate expr, muffling and returning its warnings (character vector).
dc_warnings <- function(expr) {
  w <- character(0)
  withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  w
}
