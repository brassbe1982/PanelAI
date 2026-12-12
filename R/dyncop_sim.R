# ---------------------------------------------------------------------------
# Model C simulator: panel_dyncop_truth() and
# panel_dyncop_sim().
# ---------------------------------------------------------------------------

#' True parameter values and simulation of Model C panels
#'
#' `panel_dyncop_truth()` returns default true values for a
#' margin and serial copula, on the natural scale and on the link scale of
#' the default fit (`ic_means = "modelled+initial"`, one regressor `x`), and
#' for latent-normal margins the `(s, r1, r2)` coordinates of `split =
#' "total"`. `panel_dyncop_sim()` simulates a panel from them.
#'
#' Designs: `"wooldridge_exact"` (the model of [panel_dyncop()] holds
#' exactly: `y_i1` is drawn first, the random effect is
#' `a_i = g(y_i1)' xi_1 + xbar_i xi_2 + x_i1 xi_3 + b_i` with `xbar_i` the
#' mean of `x` over waves `2..T_i`, and the latent uniforms of waves
#' `2..T_i` form a Markov chain); `"stationary"` (one chain from `t =
#' -burnin` with `a_i = 0.6 c_i + b_i` and the same index in every period;
#' the Wooldridge model is then an approximation); `"heckman_exact"` (the
#' wave-1 index `pi0 + 0.5 x_i1 + 0.3 xbar_i + kappa b_i` with `xbar_i` over
#' all waves, the chain starting at wave 1). The regressor is
#' `x_it = 0.5 c_i + sqrt(0.75) e_it`.
#'
#' Default truth (probit): intercept -0.3, `beta = 0.5`, `lambda = 0.8`,
#' `xi_1 = 0.5`, `xi_2 = 0.3`, `xi_3 = 0.1`, `sd_b = 0.8`; Gaussian copula
#' `rho = 0.4`, Clayton `theta = 0.8`, Gumbel `theta = 1.35`, Frank
#' `theta = 2.6`; Gaussian margin `sigma = 1`, `lambda = 0.5`; counts
#' `lambda = 0.3` on `log1p(y)`, intercept -0.2, `xi_1 = 0.2`, `sd_b = 0.5`; ordered probit with three categories,
#' thresholds -0.2 and 1.3, `lambda = (0.4, 0.8)`, `xi_1 = (0.2, 0.4)`; Tobit `lambda = (0.3, 0.2)` on `(1{y > 0}, y)`.
#' GAS (Gaussian margin and copula): `omega = 0.1`, `A = 0.1`, `B = 0.8`.
#'
#' @param margin,copula,rotation As in [panel_dyncop()]. A rotation other
#'   than 0 is refused for every family but Clayton and Gumbel, as the
#'   estimator refuses it; this also holds for the `rotation` of a `truth`
#'   passed to `panel_dyncop_sim()`.
#' @param design `"wooldridge_exact"`, `"stationary"` or `"heckman_exact"`.
#' @param natural Optional named natural-scale values replacing defaults
#'   (names as in the `natural` element of the result, e.g. `"lambda"`,
#'   `"sd_b"`, `"rho"`, `"theta"`, `"rho1"`, `"kappa"`).
#' @param gas Logical: score-driven copula parameter.
#' @param gap_power Logical: the Gaussian copula parameter of a pair is
#'   `rho1^gap` (needs `gap` in the simulation).
#' @param N,T Entities and waves (maximum number of waves with `T_dist`).
#' @param truth A truth from `panel_dyncop_truth()` (default: built from the
#'   other arguments).
#' @param theta_link Not used in 0.2.0 (must be `NULL`); see `gap_power`.
#' @param gap `NULL` or a vector of gap values (years); each pair gets one
#'   value drawn at random, stored in the column `gap`.
#' @param burnin Pre-sample periods of the `"stationary"` design.
#' @param unbalanced Logical: `T_i` uniform on `2..T`.
#' @param T_dist Optional probability vector over `T_i` values, e.g.
#'   `c("3" = 0.9, "4" = 0.1)`.
#' @param seed Optional seed (the session RNG is restored).
#' @return `panel_dyncop_truth()`: a list with `natural`, `link` (layout of the
#'   default fit), `total` (latent-normal margins: `s`, `r1`, `r2` and the
#'   link vector of `split = "total"`), and the settings.
#'   `panel_dyncop_sim()`: a data frame with columns `id`, `time`, `y`, `x`
#'   (and `gap`), with the truth as attribute `"truth"`.
#' @examples
#' tr <- panel_dyncop_truth("probit")
#' tr$link
#' d <- panel_dyncop_sim(N = 50, T = 4, margin = "probit", seed = 1)
#' head(d)
#' @export
panel_dyncop_truth <- function(margin = "probit", copula = "gaussian", rotation = 0,
                               design = c("wooldridge_exact", "stationary", "heckman_exact"),
                               natural = NULL, gas = FALSE, gap_power = FALSE) {
  design <- match.arg(design)
  if (!margin %in% .mcop_margins) stop("Unknown margin `", margin, "`.", call. = FALSE)
  nat <- list(intercept = -0.3, beta = 0.5, lambda = 0.8, xi1 = 0.5, xi2 = 0.3, xi3 = 0.1,
              sd_b = 0.8, pi0 = 0, sigma = 1, alpha = 0.5, kappa = 1,
              w1_x = 0.5, w1_mean = 0.3)
  if (margin == "gaussian") nat$lambda <- 0.5
  if (margin %in% c("poisson", "negbin")) {
    nat$lambda <- 0.3
    nat$xi1 <- 0.2
    nat$intercept <- -0.2
    nat$sd_b <- 0.5
  }
  if (margin == "tobit") {
    nat$lambda <- c(0.3, 0.2)
    nat$xi1 <- c(0.3, 0.1)
    nat$intercept <- 0.2
  }
  if (margin == "oprobit") {
    nat$lambda <- c(0.4, 0.8)
    nat$xi1 <- c(0.2, 0.4)
    nat$cuts <- c(-0.2, 1.3)
  }
  cop <- switch(copula, gaussian = c(rho = 0.4), t = c(rho = 0.4, nu = 8),
                clayton = c(theta = 0.8), gumbel = c(theta = 1.35), frank = c(theta = 2.6),
                independence = numeric(0), stop("Unknown copula.", call. = FALSE))
  .dyncop_check_rotation(copula, rotation)
  if (gas) {
    if (margin != "gaussian" || copula != "gaussian")
      stop("GAS needs the Gaussian margin and copula.", call. = FALSE)
    cop <- c(omega = 0.1, A = 0.1, B = 0.8)
  }
  if (gap_power) {
    if (copula != "gaussian") stop("The gap-power link needs the Gaussian copula.",
                                   call. = FALSE)
    cop <- c(rho1 = 0.7)
  }
  if (!is.null(natural)) {
    for (nm in names(natural)) {
      if (nm %in% names(cop)) cop[[nm]] <- natural[[nm]] else if (nm %in% names(nat))
        nat[[nm]] <- natural[[nm]] else stop("Unknown natural value `", nm, "`.", call. = FALSE)
    }
  }
  heck <- design == "heckman_exact"
  # link vector of the default fit (y ~ x; scale 1 = reported scale)
  gnames <- switch(margin, probit = , gaussian = "y", oprobit = c("y2", "y3"),
                   poisson = , negbin = "log1p(y)", tobit = c("I(y>0)", "y"))
  lk <- c()
  if (margin != "oprobit") lk["(Intercept)"] <- nat$intercept
  lk["x"] <- nat$beta
  lk[paste0("lag.", gnames)] <- nat$lambda
  if (!heck) {
    lk[paste0("ic.", gnames)] <- nat$xi1
    lk["mean.x"] <- nat$xi2
    lk["init.x"] <- nat$xi3
  } else lk["mean.x"] <- nat$xi2
  if (margin %in% c("gaussian", "tobit")) lk["log_sigma"] <- log(nat$sigma)
  if (margin == "negbin") lk["log_alpha"] <- log(nat$alpha)
  if (margin == "oprobit") {
    lk["cut1"] <- nat$cuts[1L]
    lk["log_dcut2"] <- log(diff(nat$cuts))
  }
  lk["log_sd_b"] <- log(nat$sd_b)
  if (heck) {
    lk["w1:(Intercept)"] <- nat$pi0   # also for the ordered probit
    lk["w1:x"] <- nat$w1_x
    lk["w1:mean.x"] <- nat$w1_mean
    lk["w1:kappa"] <- .dyncop_kappa_link(nat$kappa)   # bounded link
  }
  if (gas) {
    lk[c("gas:omega", "gas:A", "gas:atanh_B")] <- c(cop[["omega"]], cop[["A"]],
                                                    atanh(cop[["B"]]))
  } else if (gap_power) {
    lk["cop:z_rho1"] <- atanh(2 * cop[["rho1"]] - 1)
  } else if (copula != "independence") {
    pn <- .mcop_cop_parname(copula)
    lk[paste0("cop:", pn)] <- .mcop_cop_link1(copula, cop[[1L]])
    if (copula == "t") lk["cop:log_nu_m2"] <- log(cop[["nu"]] - 2)
  }
  out <- list(natural = c(unlist(nat), cop), link = lk, margin = margin, copula = copula,
              rotation = rotation, design = design, gas = gas, gap_power = gap_power,
              cop = cop, nat = nat, gnames = gnames)
  if (margin %in% .dyncop_latent_normal && copula == "gaussian" && !gas && !gap_power) {
    sig2 <- if (margin %in% c("gaussian", "tobit")) nat$sigma^2 else 1
    r <- .dyncop_r12(nat$sd_b^2, sig2, cop[["rho"]])
    s <- sqrt(r[["s2"]])
    tl <- lk[!names(lk) %in% c("log_sd_b", "cop:z_rho", "log_sigma")]
    ln <- margin %in% c("gaussian", "tobit")
    jc <- !names(tl) %in% c("cut1", "log_dcut2")
    if (!ln) tl[jc] <- tl[jc] / s
    if (margin == "oprobit") {
      kp <- nat$cuts / s
      tl["cut1"] <- kp[1L]
      tl["log_dcut2"] <- log(diff(kp))
    }
    if (ln) tl["log_sigma"] <- log(s)
    tl["cop:z_r1"] <- atanh(r[["r1"]])
    tl["cop:z_r2"] <- stats::qlogis((r[["r2"]] - r[["r1"]]^2) / (1 - r[["r1"]]^2))
    out$total <- list(s = s, r1 = r[["r1"]], r2 = r[["r2"]], link = tl)
  }
  out
}

# The simulator accepts the rotations panel_dyncop() accepts: 0, 90, 180
# or 270, and other than 0 for the Clayton and Gumbel families only, so
# that a rotation given with another family is refused here as in the fit
# (rather than applied by the h-function inverse to a Gaussian or Frank
# copula of the reflected pair).
.dyncop_check_rotation <- function(copula, rotation) {
  if (length(copula) != 1L || !is.character(copula) || !copula %in% .mcop_families)
    stop("Unknown copula.", call. = FALSE)
  if (length(rotation) != 1L || is.na(rotation))
    stop("`rotation` must be 0, 90, 180 or 270.", call. = FALSE)
  .mcop_pair(copula, rotation = rotation, nu = if (copula == "t") 8)
  invisible(TRUE)
}

# Inverse margin: y = F^{-1}(u; eta).
.dyncop_qmargin <- function(margin, u, eta, nat) {
  switch(margin,
    gaussian = eta + nat$sigma * stats::qnorm(u),
    probit = as.numeric(u > stats::pnorm(-eta)),
    oprobit = 1 + (u > stats::pnorm(nat$cuts[1L] - eta)) + (u > stats::pnorm(nat$cuts[2L] - eta)),
    poisson = stats::qpois(u, exp(eta)),
    negbin = stats::qnbinom(u, size = 1 / nat$alpha, mu = exp(eta)),
    tobit = pmax(eta + nat$sigma * stats::qnorm(u), 0))
}

.dyncop_g_sim <- function(margin, y) {
  switch(margin, probit = , gaussian = cbind(y), oprobit = cbind(y == 2, y == 3) * 1,
         poisson = , negbin = cbind(log1p(y)), tobit = cbind(as.numeric(y > 0), y))
}

#' @rdname panel_dyncop_truth
#' @export
panel_dyncop_sim <- function(N = 1000, T = 4, margin = "probit", copula = "gaussian",
                             rotation = 0, truth = NULL,
                             design = c("wooldridge_exact", "stationary", "heckman_exact"),
                             theta_link = NULL, gap = NULL, gas = FALSE, burnin = 50,
                             unbalanced = FALSE, T_dist = NULL, seed = NULL) {
  design_given <- !missing(design)
  design <- match.arg(design)
  if (!is.null(theta_link))
    stop("`theta_link` is not supported by the simulator in 0.2.0; use the gap-power ",
         "truth (panel_dyncop_truth(gap_power = TRUE)) with `gap`.", call. = FALSE)
  if (is.null(truth)) truth <- panel_dyncop_truth(margin, copula, rotation, design, gas = gas)
  # the design of a `truth` is the design simulated (as its
  # margin and copula are); a conflicting explicit `design` is refused.
  if (!is.null(truth$design)) {
    if (design_given && !identical(design, truth$design))
      stop("`design = \"", design, "\"` conflicts with the design of `truth` (\"",
           truth$design, "\"); give one of them.", call. = FALSE)
    design <- truth$design
  }
  margin <- truth$margin
  copula <- truth$copula
  rotation <- truth$rotation %||% 0
  # a truth edited by hand is checked as well
  .dyncop_check_rotation(copula, rotation)
  gas <- truth$gas
  run <- function() {
    nat <- truth$nat
    cp <- truth$cop
    Ti <- if (!is.null(T_dist)) {
      v <- as.integer(names(T_dist))
      v[sample.int(length(v), N, replace = TRUE, prob = T_dist)]
    } else if (unbalanced) sample(2:T, N, replace = TRUE) else rep(as.integer(T), N)
    Tm <- max(Ti)
    if (truth$gap_power && is.null(gap)) stop("The gap-power truth needs `gap`.", call. = FALSE)
    G <- if (!is.null(gap)) matrix(if (length(gap) == 1L) gap else
      sample(gap, N * Tm, replace = TRUE), N, Tm) else NULL
    ci <- stats::rnorm(N)
    X <- 0.5 * ci + sqrt(0.75) * matrix(stats::rnorm(N * Tm), N, Tm)
    Y <- matrix(NA_real_, N, Tm)
    mask <- outer(seq_len(N), seq_len(Tm), function(i, t) t <= Ti[i])
    lam <- nat$lambda
    pair_cop <- function(t) {
      if (truth$gap_power) return(list(family = "gaussian", rotation = 0,
                                       par = cp[["rho1"]]^G[, t]))
      list(family = copula, rotation = rotation, par = cp[[1L]],
           nu = if (copula == "t") cp[["nu"]])
    }
    draw_next <- function(uprev, t) {
      w <- stats::runif(N)
      if (copula == "independence" && !truth$gap_power) return(w)
      cop <- pair_cop(t)
      pmin(pmax(.mcop_hinv21(cop, w, uprev), 1e-300), 1 - 1e-16)
    }
    b <- stats::rnorm(N, 0, nat$sd_b)
    if (design == "wooldridge_exact") {
      Y[, 1L] <- .dyncop_qmargin(margin, stats::runif(N), nat$pi0 + 0.5 * X[, 1L] + 0.5 * ci,
                                 nat)
      xbar <- vapply(seq_len(N), function(i) if (Ti[i] >= 2) mean(X[i, 2:Ti[i]]) else X[i, 1L],
                     0)
      G1 <- .dyncop_g_sim(margin, Y[, 1L])
      a <- drop(G1 %*% nat$xi1) + nat$xi2 * xbar + nat$xi3 * X[, 1L] + b
      eta_fixed <- function(t) (if (margin == "oprobit") 0 else nat$intercept) +
        nat$beta * X[, t] + a
      u <- stats::runif(N)
      f <- if (gas) rep(cp[["omega"]] / (1 - cp[["B"]]), N) else NULL
      xprev <- NULL
      for (t in 2:Tm) {
        if (gas) {
          if (t == 2L) {
            xs <- stats::rnorm(N)
          } else {
            rho <- tanh(f)
            xs <- rho * xprev + sqrt(1 - rho^2) * stats::rnorm(N)
            s <- .dyncop_gauss_parts(xprev, xs, rho)$s
            f <- cp[["omega"]] + cp[["A"]] * s + cp[["B"]] * f
          }
          xprev <- xs
          u <- stats::pnorm(xs)
        } else if (t > 2L) u <- draw_next(u, t)
        eta <- eta_fixed(t) + drop(.dyncop_g_sim(margin, Y[, t - 1L]) %*% lam)
        Y[, t] <- .dyncop_qmargin(margin, u, eta, nat)
      }
    } else if (design == "heckman_exact") {
      xbar <- vapply(seq_len(N), function(i) mean(X[i, seq_len(Ti[i])]), 0)
      u <- stats::runif(N)
      eta1 <- nat$pi0 + nat$w1_x * X[, 1L] + nat$w1_mean * xbar + nat$kappa * b
      Y[, 1L] <- .dyncop_qmargin(margin, u, eta1, nat)
      for (t in 2:Tm) {
        u <- draw_next(u, t)
        eta <- (if (margin == "oprobit") 0 else nat$intercept) + nat$beta * X[, t] +
          nat$xi2 * xbar + b + drop(.dyncop_g_sim(margin, Y[, t - 1L]) %*% lam)
        Y[, t] <- .dyncop_qmargin(margin, u, eta, nat)
      }
    } else {
      a <- 0.6 * ci + b
      B0 <- as.integer(burnin)
      u <- stats::runif(N)
      xpre <- 0.5 * ci + sqrt(0.75) * stats::rnorm(N)
      ylag <- .dyncop_qmargin(margin, u, (if (margin == "oprobit") 0 else nat$intercept) +
                                nat$beta * xpre + a, nat)
      for (t in seq(-B0 + 1L, Tm)) {
        u <- draw_next(u, max(t, 1L))
        xt <- if (t >= 1L) X[, t] else 0.5 * ci + sqrt(0.75) * stats::rnorm(N)
        eta <- (if (margin == "oprobit") 0 else nat$intercept) + nat$beta * xt + a +
          drop(.dyncop_g_sim(margin, ylag) %*% lam)
        ylag <- .dyncop_qmargin(margin, u, eta, nat)
        if (t >= 1L) Y[, t] <- ylag
      }
    }
    d <- data.frame(id = rep(seq_len(N), each = Tm), time = rep(seq_len(Tm), N),
                    y = as.vector(t(Y)), x = as.vector(t(X)))
    if (!is.null(G)) d$gap <- as.vector(t(G))
    d <- d[as.vector(t(mask)), , drop = FALSE]
    rownames(d) <- NULL
    d
  }
  d <- if (is.null(seed)) run() else .mcop_with_seed(seed, run())
  attr(d, "truth") <- truth
  d
}
