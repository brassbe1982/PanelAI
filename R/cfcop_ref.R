# ---------------------------------------------------------------------------
# Model D pure-R reference (an internal implementation for tests with
# N <= 50): the period contributions written directly from the copula
# kernel (h-functions and densities), and the entity log-likelihood with the
# adaptive Gauss-Hermite rule of the compiled code. Not exported; the tests
# compare it with the compiled likelihood.
# ---------------------------------------------------------------------------

# log ell_it (K = 1) for outcome margin `m` (from .mcop_margin()) and the
# control nu, link pair copula `cop`:
#   continuous rows: log f(y; eta) + log c^x(u, V);
#   discrete rows:   log( h^x(u | V) - h^x(um | V) ),  h^x = dC^x(u, v)/dv.
.cfcop_ref_ell1 <- function(m, nu, cop) {
  a2 <- .mcop_ua(stats::pnorm(nu, log.p = TRUE), stats::pnorm(-nu, log.p = TRUE), z = nu)
  out <- numeric(length(nu))
  ic <- which(m$cont)
  id <- which(!m$cont)
  if (length(ic))
    out[ic] <- m$logf[ic] + .mcop_logc(cop, .mcop_ua_sub(m$up, ic), .mcop_ua_sub(a2, ic))
  if (length(id)) {
    # log(h(u | V) - h(um | V)) on the smaller tail
    out[id] <- .mcop_loghdiff(.mcop_h12(cop, .mcop_ua_sub(m$up, id), .mcop_ua_sub(a2, id)),
                              .mcop_h12(cop, .mcop_ua_sub(m$lo, id), .mcop_ua_sub(a2, id)))
  }
  .mcop_apply_floor(out)
}

# Entity log-likelihood of a one-outcome Model D model (the internal model
# `model`, K = 2 with the control) at internal parameters `par`, with the
# adaptive nodes `adapt` (one active random effect), nq Gauss-Hermite nodes.
# The control has density factor 1: no log phi(nu) term.
.cfcop_ref_loglik1 <- function(par, model, adapt, nq = model$nq) {
  stopifnot(model$K == 2L, model$ynames[2L] == .cfcop_ctrl)
  pp <- .mcop_unpack(par, model)
  N <- model$N
  g <- model$g
  y <- model$Y[, 1L]
  nu <- model$Y[, 2L]
  cop <- pp$cop
  sdb <- pp$sd_b[1L]
  gh <- .mcop_gauss_hermite(nq)
  zh <- as.vector(adapt$zhat[, 1L])
  Rr <- as.vector(adapt$R)
  term <- matrix(NA_real_, N, nq)
  for (q in seq_len(nq)) {
    z <- zh + sqrt(2) * Rr * gh$x[q]
    eta <- pp$xb[, 1L] + sdb * z[g]
    m <- .mcop_margin(model$margins[1L], y, eta, sigma = pp$sigma[1L], alpha = pp$alpha[1L],
                      kappa = pp$kappa[[1L]])
    S <- as.vector(rowsum(.cfcop_ref_ell1(m, nu, cop), g, reorder = TRUE))
    term[, q] <- log(gh$w[q]) + gh$x[q]^2 + S - z^2 / 2
  }
  -0.5 * log(pi) + adapt$logdet + .mcop_lse_rows(term)
}
