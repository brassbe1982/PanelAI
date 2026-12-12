# ---------------------------------------------------------------------------
# Model D simulator and true values.
# ---------------------------------------------------------------------------

.cfcop_edists <- c("chi2_3", "gamma_3", "exponential", "lognormal", "t5", "normal")

# Standardised innovations (mean 0, variance 1).
.cfcop_reps <- function(n, dist) {
  switch(dist,
    chi2_3 = (stats::rchisq(n, 3) - 3) / sqrt(6),
    gamma_3 = (stats::rgamma(n, shape = 3) - 3) / sqrt(3),
    exponential = stats::rexp(n) - 1,
    lognormal = {
      m <- exp(0.125)
      s <- sqrt((exp(0.25) - 1) * exp(0.25))
      (stats::rlnorm(n, 0, 0.5) - m) / s
    },
    t5 = stats::rt(n, 5) / sqrt(5 / 3),
    normal = stats::rnorm(n),
    stop("Unknown `e_dist`.", call. = FALSE))
}

# Distribution function of a standardised innovation (the raw link of the
# `innovation` design).
.cfcop_Fe <- function(e, dist) {
  switch(dist,
    chi2_3 = stats::pchisq(e * sqrt(6) + 3, 3),
    gamma_3 = stats::pgamma(e * sqrt(3) + 3, shape = 3),
    exponential = stats::pexp(e + 1),
    lognormal = {
      m <- exp(0.125)
      s <- sqrt((exp(0.25) - 1) * exp(0.25))
      stats::plnorm(e * s + m, 0, 0.5)
    },
    t5 = stats::pt(e * sqrt(5 / 3), 5),
    normal = stats::pnorm(e))
}

.cfcop_cache <- new.env(parent = emptyenv())

# Normal score qnorm(F_T(u)) of the within residual of T iid standardised
# innovations.
# Instead of tables of 1e7 simulated within
# residuals in R/sysdata.rda (80 MB per table), F_T is exact where known
# (normal: N(0, (T-1)/T); exponential at T = 2: Laplace with scale 1/2) and
# otherwise tabulated on demand from 2e6 simulated within residuals (fixed
# seed; cached for the session): quantiles at 2001 normal scores in
# [-4.4, 4.4], linear interpolation of the normal score inside the table and
# a parametric tail beyond it (below). The Monte Carlo error of
# F_T is below 1e-3 (sd sqrt(F (1 - F) / 2e6) <= 3.5e-4); the simulator's
# control is exactly qnorm(V) of this F_T, and the estimator ranks the within
# residuals, so the tabulation error enters only as a negligible difference
# between the design's control and the population control.
# Tail: beyond the last tabulated
# quantile x_m (normal score 4.4) the survival function is continued as
# S(x_m) exp(-lambda (u - x_m)) (exponential tail; chi2_3, gamma_3,
# exponential) or S(x_m) (u / x_m)^(-lambda) (Pareto tail; t5 and lognormal,
# whose tails are heavier than exponential),
# lambda the secant of log S (against u, or log u) between the quantiles at
# the normal scores 3.498 and 4.4 (205 grid steps), and the score is
# qnorm(log S, lower.tail = FALSE, log.p = TRUE); the lower tail likewise.
# A linear extrapolation with the slope of the last two tabulated points
# (0.0044 apart in score) would be noisy: the slope can be 44.8 instead of
# about 0.5 for chi2_3 at T = 2, so that a within residual of 6.18 would
# get the score 45.4, V = 1 and an infinite Gaussian outcome. Scores inside
# the table are those of the linear interpolation.
.cfcop_FT_score <- function(u, dist, T) {
  T <- as.integer(T)
  if (dist == "normal") return(u / sqrt((T - 1) / T))
  if (dist == "exponential" && T == 2L)
    return(sign(u) * -stats::qnorm(log(0.5) - 2 * abs(u), log.p = TRUE))
  key <- paste(dist, T, sep = "_")
  tab <- .cfcop_cache[[key]]
  if (is.null(tab)) {
    M <- ceiling(2e6 / T)
    tab <- .mcop_with_seed(20261130L + T, {
      e <- matrix(.cfcop_reps(M * T, dist), M, T)
      xdd <- as.vector(e - rowMeans(e))
      if (T == 2L) xdd <- c(xdd, -xdd)
      z <- seq(-4.4, 4.4, length.out = 2001L)
      list(z = z, x = unname(stats::quantile(xdd, stats::pnorm(z), type = 8)))
    })
    assign(key, tab, envir = .cfcop_cache)
  }
  x <- tab$x
  z <- tab$z
  out <- stats::approx(x, z, xout = u, rule = 2, ties = mean)$y
  m <- length(x)
  lo <- u < x[1L]
  hi <- u > x[m]
  w <- 205L
  # heavy-tailed laws (t5: power tail; lognormal: subexponential): Pareto tail,
  # log S linear in log|u|; the others: exponential tail, log S linear in u
  pareto <- dist %in% c("t5", "lognormal")
  tr <- function(v, s) if (pareto) log(s * v) else s * v
  if (any(lo)) {
    l1 <- stats::pnorm(z[1L], log.p = TRUE)
    lam <- (stats::pnorm(z[1L + w], log.p = TRUE) - l1) / (tr(x[1L], -1) - tr(x[1L + w], -1))
    out[lo] <- stats::qnorm(l1 - lam * (tr(u[lo], -1) - tr(x[1L], -1)), log.p = TRUE)
  }
  if (any(hi)) {
    lm <- stats::pnorm(z[m], lower.tail = FALSE, log.p = TRUE)
    lam <- (stats::pnorm(z[m - w], lower.tail = FALSE, log.p = TRUE) - lm) / (tr(x[m], 1) - tr(x[m - w], 1))
    out[hi] <- stats::qnorm(lm - lam * (tr(u[hi], 1) - tr(x[m], 1)), lower.tail = FALSE, log.p = TRUE)
  }
  out
}

# True coefficient values per margin (B's index with beta = 0.5 and
# xi_x = 0.4; B's other defaults: intercept, the continuous regressor's
# coefficient and the coefficient of its mean).
.cfcop_truth_margin <- function(margin) {
  d <- .mcop_truth_margin(margin)
  cf <- d$coef
  if (margin == "oprobit") cf <- c(NA, cf)
  list(int = if (margin == "oprobit") NA_real_ else cf[1L], z = cf[2L], mz = cf[4L],
       anc = d$anc, sd_b = d$sd_b)
}

#' True values of the Model D simulator
#'
#' True parameters of [panel_cfcop_sim()] in the layout of Model D
#' (link scale and natural scale) and the structural average
#' partial effects of `x` and `z` by simulation (Model B's
#' formulas at the parameters of Model D, the control integrated out).
#'
#' @inheritParams panel_cfcop_sim
#' @param n_ape Entities of the simulation of the average partial effects
#'   (`0`: none).
#' @return A list: `natural` and `link` (named vectors, names as in
#'   `coef()` of a Model D fit; coefficients of the instruments and their
#'   means are 0, the value under the exclusion restriction), `ape` (data
#'   frame), `margins`, `link_family`, `copula`, `design`, `preset`.
#' @seealso [panel_cfcop_sim()]
#' @examples
#' panel_cfcop_truth("probit", rho_x = 0.5, n_ape = 2e4)$link
#' @export
panel_cfcop_truth <- function(margins = "probit", link = "gaussian", rho_x = 0.5,
                              e_dist = "chi2_3", T = 3, pi_q = 0.8, instrument = TRUE,
                              design = "within_exact", copula = "independence", xi_nu = 0,
                              unbalanced = FALSE, preset = c("default", "header"),
                              n_ape = 1e6, seed = 1L) {
  preset <- match.arg(preset)
  K <- length(margins)
  if (preset == "header") {
    margins <- "gaussian"
    K <- 1L
  }
  if (!K %in% 1:2) stop("`margins` must have length 1 or 2.", call. = FALSE)
  bad <- setdiff(margins, .mcop_margins)
  if (length(bad)) stop("Unknown margin(s): ", paste(bad, collapse = ", "), ".", call. = FALSE)
  rho_x <- rep_len(rho_x, K)
  nat <- numeric(0)
  lnk <- numeric(0)
  for (k in seq_len(K)) {
    y <- paste0("y", k)
    if (preset == "header") {
      tm <- list(int = 0, z = 0.5, mz = 0, anc = c(sigma = 1), sd_b = 0.5)
      beta <- 1
    } else {
      tm <- .cfcop_truth_margin(margins[k])
      beta <- 0.5
    }
    # x has heavy right tails (chi-square, lognormal,
    # exponential innovations); with beta = 0.5 the count designs produced
    # counts in the thousands. Count margins use 0.2 on x and mean.x.
    cnt <- margins[k] %in% c("poisson", "negbin") && preset != "header"
    if (cnt) beta <- 0.2
    cf <- c(`(Intercept)` = tm$int, x = beta, z = tm$z, q = 0,
            mean.x = if (cnt) 0.2 else 0.4, mean.z = tm$mz, mean.q = 0, mean.nu = xi_nu)
    cf <- cf[!is.na(cf)]
    nat[paste0(y, ":", names(cf))] <- cf
    lnk[paste0(y, ":", names(cf))] <- cf
    if (length(tm$anc)) {
      for (a in names(tm$anc)) {
        nat[paste0(y, ":", a)] <- tm$anc[[a]]
        if (a %in% c("sigma", "alpha")) lnk[paste0(y, ":log_", a)] <- log(tm$anc[[a]])
      }
      if (margins[k] == "oprobit") {
        kap <- tm$anc
        lnk[paste0(y, ":cut1")] <- kap[[1L]]
        for (j in 2:length(kap)) lnk[paste0(y, ":log_dcut", j)] <- log(kap[[j]] - kap[[j - 1L]])
      }
    }
    nat[paste0(y, ":sd_b")] <- tm$sd_b
    lnk[paste0(y, ":log_sd_b")] <- log(tm$sd_b)
  }
  if (K == 2L) {
    nat["re:r_12"] <- 0.5
    lnk["re:z_12"] <- atanh(0.5)
  }
  for (k in seq_len(K)) {
    if (link == "gaussian") {
      nat[paste0("cfx", k, ":rho")] <- rho_x[k]
      lnk[paste0("cfx", k, ":z_rho")] <- atanh(rho_x[k])
    } else if (rho_x[k] != 0) {
      th <- .mcop_tau_inverse(link, (2 / pi) * asin(rho_x[k]))
      nat[paste0("cfx", k, ":theta")] <- th
      lnk[paste0("cfx", k, ":", .mcop_cop_parname(link))] <- .mcop_cop_link1(link, th)
    }
  }
  if (K == 2L && copula != "independence") {
    th <- .mcop_truth_cop(copula, "k2")
    nat[paste0("cop12:", .mcop_cop_natname(copula))] <- th
    lnk[paste0("cop12:", .mcop_cop_parname(copula))] <- .mcop_cop_link1(copula, th)
  }
  ape <- NULL
  if (n_ape > 0) {
    d <- panel_cfcop_sim(N = n_ape, T = T, margins = margins, link = link, rho_x = rho_x,
                         e_dist = e_dist, pi_q = pi_q, instrument = instrument,
                         design = if (design == "wrong_link") "within_exact" else design,
                         copula = copula, xi_nu = xi_nu, unbalanced = unbalanced,
                         preset = preset, seed = seed, .truth_only = TRUE)
    lat <- attr(d, "latent")
    rows <- list()
    for (k in seq_len(K)) {
      y <- paste0("y", k)
      eta <- lat$eta_fixed[, k]
      sig <- if (margins[k] %in% c("gaussian", "tobit")) nat[[paste0(y, ":sigma")]] else 1
      pp <- list(sigma = rep(sig, K), sd_b = rep(nat[[paste0(y, ":sd_b")]], K),
                 kappa = rep(list(if (margins[k] == "oprobit")
                   unname(nat[paste0(y, ":kappa", 1:3)]) else NULL), K))
      whats <- if (margins[k] == "tobit") c("mean", "pos") else "mean"
      for (wh in whats) {
        md <- as.matrix(.mcop_mbar_d(margins[k], eta, pp, k, wh))
        for (v in c("x", "z")) {
          b <- nat[[paste0(y, ":", v)]]
          est <- colMeans(b * md)
          q <- switch(margins[k], gaussian = "E[y]", probit = "P(y = 1)",
                      oprobit = paste0("P(y = ", seq_along(est), ")"),
                      poisson = , negbin = "E[y]",
                      tobit = if (wh == "mean") "E[y]" else "P(y > 0)")
          rows[[length(rows) + 1L]] <- data.frame(outcome = y, variable = v, quantity = q,
                                                  ape = unname(est), stringsAsFactors = FALSE)
        }
      }
    }
    ape <- do.call(rbind, rows)
  }
  list(natural = nat, link = lnk, ape = ape, margins = margins, link_family = link,
       copula = copula, design = design, preset = preset, e_dist = e_dist, T = T)
}

#' Simulate panel data from Model D
#'
#' Simulates a panel with one or two outcomes and one endogenous regressor
#' from the data-generating processes described below.
#'
#' Design `"within_exact"`: `c_i ~ N(0, 1)`, `z = 0.5 c_i + sqrt(0.75)
#' N(0, 1)`, `q ~ N(0, 1)`, iid standardised innovations `e` from
#' `e_dist`, `x = 0.5 z + pi_q q + c_i + e`; the control is
#' `V = F_T(xdd)` with `xdd = e - ebar_i` (the within residual of the true
#' first stage); outcome uniforms `U_k = hinv_k(W_k | V)` through the
#' endogeneity link (Gaussian: `rho_x`; other families with the same
#' Kendall's tau), `(W_1, W_2)` from the period copula given the control;
#' Model B's index with `beta = 0.5` on `x`, `0.4` on `xbar` (count margins:
#' `0.2` and `0.2`, so that the heavy-tailed `x` does not give huge counts), `xi_nu` on
#' `nubar` and B's other defaults; `y = F^{-1}(U; eta + b)`.
#' `"innovation"`: the link is to the raw innovation, `V = F_e(e)`.
#' `"wrong_link"`: Gaussian margin with disturbance `0.7 (xdd^2 - E xdd^2) +
#' N(0, 1)`. `"omitted_shifter"`: `"within_exact"` without the column `q`.
#' `unbalanced = TRUE`: `T_i` drawn uniformly from `2..T`.
#' `preset = "header"`: a linear design
#' (Gaussian margin, `beta = 1`, `gamma_z = 0.5`, `a_i = 0.4 xbar_i + N(0,
#' 0.5^2)`, `Exp(1) - 1` innovations, `pi_q = 0.8`, unit error variance).
#'
#' @param N Entities.
#' @param T Periods (at least 2).
#' @param margins One or two margins (as [panel_mcopula()]).
#' @param link Endogeneity link family.
#' @param rho_x Gaussian link correlation (other families: the same
#'   Kendall's tau; Clayton and Gumbel: non-negative only); length 1 or `K`.
#' @param e_dist Innovation law: `"chi2_3"`, `"gamma_3"`, `"exponential"`,
#'   `"lognormal"` (0, 0.5), `"t5"`, `"normal"` (standardised).
#' @param pi_q First-stage coefficient of the instrument.
#' @param instrument Logical: generate the instrument `q`.
#' @param design `"within_exact"`, `"innovation"`, `"wrong_link"` or
#'   `"omitted_shifter"`.
#' @param copula Two outcomes: the period copula given the control.
#' @param truth Optional list from [panel_cfcop_truth()].
#' @param xi_nu Coefficient of the Mundlak mean of the control.
#' @param unbalanced Logical (see Details).
#' @param preset `"default"` or `"header"`.
#' @param seed Optional seed (the session's random number generator state is
#'   restored).
#' @param .truth_only Internal.
#' @return A data frame with columns `id`, `time`, `y1` (`y2`), `x`, `z` and
#'   `q` (unless omitted), attributes `truth` and `latent` (`xdd`, `V`, `nu`,
#'   `U`, `b`).
#' @seealso [panel_cfcop()], [panel_cfcop_truth()]
#' @examples
#' d <- panel_cfcop_sim(N = 50, T = 3, margins = c("probit", "gaussian"),
#'                      copula = "clayton", seed = 1)
#' head(d)
#' @export
panel_cfcop_sim <- function(N = 1000, T = 3, margins = "probit", link = "gaussian",
                            rho_x = 0.5, e_dist = c("chi2_3", "gamma_3", "exponential",
                                                    "lognormal", "t5", "normal"),
                            pi_q = 0.8, instrument = TRUE,
                            design = c("within_exact", "innovation", "wrong_link",
                                       "omitted_shifter"),
                            copula = "independence", truth = NULL, xi_nu = 0,
                            unbalanced = FALSE, preset = c("default", "header"), seed = NULL,
                            .truth_only = FALSE) {
  e_dist <- match.arg(e_dist)
  design <- match.arg(design)
  preset <- match.arg(preset)
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit({
      if (is.null(old)) {
        if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
          rm(".Random.seed", envir = globalenv())
      } else assign(".Random.seed", old, envir = globalenv())
    }, add = TRUE)
    set.seed(seed)
  }
  if (preset == "header") {
    margins <- "gaussian"
    e_dist <- "exponential"
    pi_q <- 0.8
  }
  K <- length(margins)
  if (!K %in% 1:2) stop("`margins` must have length 1 or 2.", call. = FALSE)
  if (design == "wrong_link" && (K != 1L || margins != "gaussian"))
    stop("The wrong_link design has one Gaussian outcome.", call. = FALSE)
  if (!link %in% .cfcop_links) stop("Unknown `link`.", call. = FALSE)
  rho_x <- rep_len(rho_x, K)
  # the simulator has no link rotation, so Clayton and Gumbel
  # links give positive dependence only
  if (link %in% c("clayton", "gumbel") && any(rho_x < 0))
    stop("A ", link, " link has positive dependence only in the simulator (no rotation): ",
         "`rho_x` must be >= 0.", call. = FALSE)
  if (is.null(truth))
    truth <- panel_cfcop_truth(margins, link, rho_x, e_dist, T, pi_q, instrument, design,
                               copula, xi_nu, unbalanced, preset, n_ape = 0)
  nat <- truth$natural
  N <- as.integer(N)
  TT <- as.integer(T)
  if (N < 1L || TT < 2L) stop("`N` must be positive and `T` at least 2.", call. = FALSE)
  # 1. regressors and innovations
  ci <- stats::rnorm(N)
  z <- 0.5 * ci + sqrt(0.75) * matrix(stats::rnorm(N * TT), N, TT)
  q <- matrix(stats::rnorm(N * TT), N, TT)
  e <- matrix(.cfcop_reps(N * TT, e_dist), N, TT)
  if (!instrument) pi_q <- 0
  x <- 0.5 * z + pi_q * q + ci + e
  Ti <- if (unbalanced) sample.int(TT - 1L, N, replace = TRUE) + 1L else rep(TT, N)
  keep <- outer(Ti, seq_len(TT), ">=")
  grid <- which(t(keep), arr.ind = TRUE)
  grid <- grid[order(grid[, 2L], grid[, 1L]), , drop = FALSE]
  id <- grid[, 2L]
  time <- grid[, 1L]
  n <- length(id)
  ix <- cbind(id, time)
  X <- x[ix]
  Z <- z[ix]
  Qv <- q[ix]
  E <- e[ix]
  gm <- function(v) (as.vector(rowsum(v, id, reorder = TRUE)) / Ti)[id]
  xdd <- E - gm(E)
  Tr <- Ti[id]
  # 2. control
  nu <- numeric(n)
  if (design == "innovation") {
    nu <- stats::qnorm(pmin(pmax(.cfcop_Fe(E, e_dist), 1e-15), 1 - 1e-15))
  } else for (tv in unique(Tr)) {
    r <- which(Tr == tv)
    nu[r] <- .cfcop_FT_score(xdd[r], e_dist, tv)
  }
  V <- stats::pnorm(nu)
  nubar <- gm(nu)
  xbar <- gm(X)
  zbar <- gm(Z)
  # 3. random effects
  sdb <- vapply(seq_len(K), function(k) nat[[paste0("y", k, ":sd_b")]], 0)
  if (K == 2L) {
    r12 <- nat[["re:r_12"]]
    Zr <- matrix(stats::rnorm(N * 2L), N, 2L)
    b <- cbind(Zr[, 1L], r12 * Zr[, 1L] + sqrt(1 - r12^2) * Zr[, 2L]) %*% diag(sdb)
  } else b <- matrix(stats::rnorm(N) * sdb, N, 1L)
  # 4. outcome uniforms through the links
  W <- matrix(stats::runif(n * K), n, K)
  if (K == 2L && copula != "independence") {
    cth <- .mcop_pair(copula, nat[[paste0("cop12:", .mcop_cop_natname(copula))]], 0)
    W[, 2L] <- .mcop_hinv21(cth, W[, 2L], W[, 1L])
  }
  U <- W
  # normal score of U where the link gives it exactly (Gaussian link); used
  # only where U rounds to 0 or 1
  Sc <- matrix(NA_real_, n, K)
  Vc <- pmin(pmax(V, 1e-15), 1 - 1e-15)
  for (k in seq_len(K)) {
    if (rho_x[k] == 0) next
    if (link == "gaussian") {
      Sc[, k] <- rho_x[k] * nu + sqrt(1 - rho_x[k]^2) * stats::qnorm(W[, k])
      U[, k] <- stats::pnorm(Sc[, k])
    } else {
      cp <- .mcop_pair(link, nat[[paste0("cfx", k, ":theta")]], 0)
      U[, k] <- if (k == 1L) .mcop_hinv12(cp, W[, k], Vc) else .mcop_hinv21(cp, W[, k], Vc)
    }
  }
  # 5. indices and outcomes
  Y <- matrix(0, n, K)
  eta_f <- matrix(0, n, K)
  for (k in seq_len(K)) {
    y <- paste0("y", k)
    cfv <- function(nm) if (paste0(y, ":", nm) %in% names(nat)) nat[[paste0(y, ":", nm)]] else 0
    eta <- cfv("(Intercept)") + cfv("x") * X + cfv("z") * Z + cfv("mean.x") * xbar +
      cfv("mean.z") * zbar + cfv("mean.nu") * nubar
    eta_f[, k] <- eta
    eta <- eta + b[id, k]
    u <- U[, k]
    # where U rounds to 0 or 1 the quantile functions of the
    # Gaussian, Tobit and count margins are infinite. There the normal score
    # of the Gaussian link is used directly (and its upper tail for counts);
    # under the other links U is moved to the nearest representable value
    # inside (0, 1). Rows with 0 < U < 1 are untouched.
    edge <- u <= 0 | u >= 1
    sc <- Sc[, k]
    qn <- function(u) {
      s <- stats::qnorm(u)
      if (any(edge)) s[edge] <- if (!anyNA(sc[edge])) sc[edge] else
        stats::qnorm(pmin(pmax(u[edge], .Machine$double.xmin), 1 - .Machine$double.neg.eps))
      s
    }
    qc <- function(qf, ...) {
      out <- qf(u, ...)
      top <- u >= 1
      if (any(top)) {
        args <- lapply(list(...), function(a) if (length(a) == n) a[top] else a)
        p <- if (!anyNA(sc[top])) pmax(stats::pnorm(sc[top], lower.tail = FALSE),
                                       .Machine$double.xmin) else .Machine$double.neg.eps
        out[top] <- do.call(qf, c(list(p), args, list(lower.tail = FALSE)))
      }
      out
    }
    Y[, k] <- if (design == "wrong_link") {
      Ex2 <- (Tr - 1) / Tr
      eta + 0.7 * (xdd^2 - Ex2) + stats::rnorm(n)
    } else switch(margins[k],
      gaussian = eta + nat[[paste0(y, ":sigma")]] * qn(u),
      probit = as.numeric(u > stats::pnorm(-eta)),
      oprobit = {
        kap <- nat[paste0(y, ":kappa", 1:3)]
        1 + rowSums(outer(u, rep(1, 3)) > stats::pnorm(outer(-eta, kap, "+")))
      },
      poisson = qc(stats::qpois, exp(eta)),
      negbin = qc(stats::qnbinom, size = 1 / nat[[paste0(y, ":alpha")]], mu = exp(eta)),
      tobit = pmax(0, eta + nat[[paste0(y, ":sigma")]] * qn(u)))
  }
  colnames(Y) <- paste0("y", seq_len(K))
  out <- data.frame(id = id, time = time, Y, x = X, z = Z)
  if (instrument && design != "omitted_shifter") out$q <- Qv
  attr(out, "truth") <- truth
  attr(out, "latent") <- list(xdd = xdd, V = V, nu = nu, U = U, b = b, e = E,
                              eta_fixed = if (.truth_only) eta_f else NULL)
  out
}
