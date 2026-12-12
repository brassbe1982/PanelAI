# ---------------------------------------------------------------------------
# Model B reference: margins.
#
# For one outcome, a vector of rows y and indices eta (random effect
# included), a margin returns
#   cont  logical: row of continuous type (density) or discrete type (atom)
#   up    upper cell limit u = F(y), two-tailed uniform with normal score
#   lo    lower cell limit um = F(y-) (equal to up for continuous rows)
#   logf  log density (continuous rows; NA otherwise)
#   logp  log probability of the cell (discrete rows; NA otherwise)
# Ancillary parameters: sigma (gaussian, tobit), alpha (negbin), kappa
# (oprobit thresholds, increasing, length J - 1).
# ---------------------------------------------------------------------------

.mcop_margins <- c("gaussian", "probit", "oprobit", "poisson", "negbin", "tobit")

.mcop_margin_types <- c(gaussian = "c", probit = "d", oprobit = "d",
                        poisson = "d", negbin = "d", tobit = "mixed")

# log(u - um) of a cell taken on the smaller tail.
.mcop_logcell <- function(lo, up) {
  n <- length(lo$lu)
  out <- numeric(n)
  hi <- lo$lu > log(0.5)                       # um > 1/2: use complements
  lw <- up$lu <= log(0.5) & !hi                # u <= 1/2: lower tails
  mid <- !hi & !lw
  d <- pmin(up$ls[hi] - lo$ls[hi], 0)
  out[hi] <- lo$ls[hi] + .mcop_log1mexp(d)
  d <- pmin(lo$lu[lw] - up$lu[lw], 0)
  out[lw] <- up$lu[lw] + .mcop_log1mexp(d)
  out[mid] <- log1p(-(exp(lo$lu[mid]) + exp(up$ls[mid])))
  out
}

# Cell limits given as normal scores (probit, oprobit, tobit zero):
# flag_lo = TRUE marks um = 0, flag_up = TRUE marks u = 1.
.mcop_cell_z <- function(zlo, zup, zero_lo, one_up) {
  n <- length(zlo)
  flo <- ifelse(zero_lo, 1L, 0L)
  fup <- ifelse(one_up, 2L, 0L)
  zlo[zero_lo] <- -Inf
  zup[one_up] <- Inf
  lo <- .mcop_ua(stats::pnorm(zlo, log.p = TRUE), stats::pnorm(-zlo, log.p = TRUE),
                 z = zlo, flag = flo)
  up <- .mcop_ua(stats::pnorm(zup, log.p = TRUE), stats::pnorm(-zup, log.p = TRUE),
                 z = zup, flag = fup)
  list(lo = lo, up = up)
}

.mcop_margin <- function(margin, y, eta, sigma = NULL, alpha = NULL, kappa = NULL) {
  n <- length(y)
  eta <- rep_len(eta, n)
  na <- rep(NA_real_, n)
  switch(margin,
    gaussian = {
      e <- (y - eta) / sigma
      up <- .mcop_ua(stats::pnorm(e, log.p = TRUE), stats::pnorm(-e, log.p = TRUE),
                     z = e)
      list(cont = rep(TRUE, n), lo = up, up = up,
           logf = stats::dnorm(e, log = TRUE) - log(sigma), logp = na)
    },
    probit = {
      z <- -eta
      cl <- .mcop_cell_z(z, z, zero_lo = y == 0, one_up = y == 1)
      list(cont = rep(FALSE, n), lo = cl$lo, up = cl$up, logf = na,
           logp = .mcop_logcell(cl$lo, cl$up))
    },
    oprobit = {
      J <- length(kappa) + 1L
      kap <- c(-Inf, kappa, Inf)
      cl <- .mcop_cell_z(kap[y] - eta, kap[y + 1L] - eta,
                         zero_lo = y == 1, one_up = y == J)
      list(cont = rep(FALSE, n), lo = cl$lo, up = cl$up, logf = na,
           logp = .mcop_logcell(cl$lo, cl$up))
    },
    poisson = ,
    negbin = {
      mu <- exp(eta)
      cdf <- if (margin == "poisson") {
        function(q, lower) stats::ppois(q, mu, lower.tail = lower, log.p = TRUE)
      } else {
        function(q, lower) stats::pnbinom(q, size = 1 / alpha, mu = mu,
                                          lower.tail = lower, log.p = TRUE)
      }
      up <- .mcop_ua(cdf(y, TRUE), cdf(y, FALSE))
      lo <- .mcop_ua(cdf(y - 1, TRUE), cdf(y - 1, FALSE),
                     flag = ifelse(y == 0, 1L, 0L))
      up$z <- .mcop_zs(up)
      lo$z <- .mcop_zs(lo)
      logp <- if (margin == "poisson") stats::dpois(y, mu, log = TRUE) else
        stats::dnbinom(y, size = 1 / alpha, mu = mu, log = TRUE)
      list(cont = rep(FALSE, n), lo = lo, up = up, logf = na, logp = logp)
    },
    tobit = {
      cens <- y <= 0
      e <- (y - eta) / sigma
      z0 <- -eta / sigma
      zz <- ifelse(cens, z0, e)
      up <- .mcop_ua(stats::pnorm(zz, log.p = TRUE), stats::pnorm(-zz, log.p = TRUE),
                     z = zz)
      lo <- .mcop_ua(stats::pnorm(zz, log.p = TRUE), stats::pnorm(-zz, log.p = TRUE),
                     z = zz, flag = ifelse(cens, 1L, 0L))
      logf <- ifelse(cens, NA_real_, stats::dnorm(e, log = TRUE) - log(sigma))
      logp <- ifelse(cens, up$lu, NA_real_)
      list(cont = !cens, lo = lo, up = up, logf = logf, logp = logp)
    },
    stop("Unknown margin `", margin, "`.", call. = FALSE))
}

.mcop_margin_sub <- function(m, i) {
  list(cont = m$cont[i], lo = .mcop_ua_sub(m$lo, i), up = .mcop_ua_sub(m$up, i),
       logf = m$logf[i], logp = m$logp[i])
}

# log f for continuous rows, log p for discrete rows.
.mcop_margin_logdens <- function(m) ifelse(m$cont, m$logf, m$logp)

# Reflect the cell of the rows i: (um, u] -> (1 - u, 1 - um].
.mcop_margin_reflect <- function(m, i) {
  if (!length(i)) return(m)
  lo <- .mcop_ua_flip(.mcop_ua_sub(m$up, i))
  up <- .mcop_ua_flip(.mcop_ua_sub(m$lo, i))
  m$lo <- .mcop_ua_set(m$lo, i, lo)
  m$up <- .mcop_ua_set(m$up, i, up)
  m
}
