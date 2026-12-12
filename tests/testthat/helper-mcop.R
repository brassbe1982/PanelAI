# Helpers for the Model B reference tests.

# A pair copula.
cop_ <- function(family, par = NA, rotation = 0, nu = NULL) {
  list(family = family, rotation = rotation, par = par, nu = nu)
}

ua_ <- function(u) .mcop_ua_u(u)

# Margin objects on the copula scale: a continuous coordinate with density 1
# at u, or a discrete cell (um, u].
mc_cont <- function(u) {
  a <- .mcop_ua_u(u)
  list(cont = rep(TRUE, length(u)), lo = a, up = a, logf = rep(0, length(u)),
       logp = rep(NA_real_, length(u)))
}
mc_disc <- function(um, u) {
  lo <- .mcop_ua_u(um)
  up <- .mcop_ua_u(u)
  list(cont = rep(FALSE, length(u)), lo = lo, up = up, logf = rep(NA_real_, length(u)),
       logp = log(u - um))
}

# Copula families with three parameter values and their rotations.
fam_grid <- function() {
  rbind(
    data.frame(family = "gaussian", par = c(-0.7, 0.3, 0.9), rotation = 0),
    data.frame(family = "t", par = c(-0.5, 0.3, 0.8), rotation = 0),
    data.frame(family = "frank", par = c(-8, 2, 15), rotation = 0),
    do.call(rbind, lapply(c(0, 90, 180, 270), function(r)
      rbind(data.frame(family = "clayton", par = c(0.5, 2, 8), rotation = r),
            data.frame(family = "gumbel", par = c(1.3, 2, 5), rotation = r)))))
}

# Simulated data set and reference model with the true parameters.
sim_model <- function(margins, copula = "gaussian", rotation = 0, pivot = 2,
                      N = 20, T = 3, unbalanced = FALSE, seed = 1, natural = NULL,
                      ...) {
  tr <- panel_mcopula_truth(margins, copula, rotation, pivot, natural = natural)
  d <- panel_mcopula_sim(N, T, truth = tr, unbalanced = unbalanced, seed = seed)
  m <- .mcop_model_df(d, "id", "time", paste0("y", seq_along(margins)),
                      c("x1", "x2"), margins, copula = copula, rotation = rotation,
                      pivot = if (length(margins) == 3L) pivot, ...)
  list(d = d, m = m, par = tr$link, truth = tr)
}

# Univariate (K = 1) model of outcome k of a data set.
uni_model <- function(d, k, margin, ...) {
  .mcop_model_df(d, "id", "time", paste0("y", k), c("x1", "x2"), margin, ...)
}

maxabs <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)))

# Largest difference relative to max(1, |b|).
maxrel <- function(a, b) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  max(abs(a - b) / pmax(1, abs(b)))
}
