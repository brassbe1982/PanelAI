# ---------------------------------------------------------------------------
# Model B estimator: start values. Internal scale.
# ---------------------------------------------------------------------------

# Run `expr` with the RNG seeded at `seed`; the session RNG state is restored.
.mcop_with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (is.null(old)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
    } else assign(".Random.seed", old, envir = globalenv())
  }, add = TRUE)
  set.seed(seed)
  expr
}

# Pooled fit of one margin without random effects.
# The pooled ordered probit, negative binomial and Tobit
# fits (as MASS::polr, MASS::glm.nb and an ML Tobit would give) are computed by
# maximising the package's own likelihood with re = "none" (same estimators,
# no new dependency); probit and Poisson use stats::glm.fit, Gaussian OLS.
# Returns the link-scale vector of the re = "none" univariate layout.
.mcop_pooled <- function(um0, control) {
  mg <- um0$margins
  y <- um0$Y[, 1L]
  W <- um0$W[[1L]]
  lay <- um0$layout
  par <- stats::setNames(numeric(nrow(lay)), lay$name)
  jc <- which(lay$type == "coef")
  ols <- function() {
    f <- stats::lm.fit(W, y)
    list(coef = ifelse(is.na(f$coefficients), 0, f$coefficients),
         s2 = sum(f$residuals^2) / max(1, length(y) - ncol(W)))
  }
  if (mg == "gaussian") {
    o <- ols()
    par[jc] <- o$coef
    par[lay$type == "log_sigma"] <- 0.5 * log(o$s2)
    return(par)
  }
  if (mg %in% c("probit", "poisson", "negbin")) {
    fam <- if (mg == "probit") stats::binomial(link = "probit") else stats::poisson()
    f <- suppressWarnings(stats::glm.fit(W, y, family = fam))
    cf <- f$coefficients
    cf[is.na(cf)] <- 0
    par[jc] <- cf
    if (mg != "negbin") return(par)
    par[lay$type == "log_alpha"] <- log(0.5)
  }
  if (mg == "tobit") {
    o <- ols()
    par[jc] <- o$coef
    par[lay$type == "log_sigma"] <- 0.5 * log(o$s2)
  }
  if (mg == "oprobit") {
    J <- um0$J[1L]
    cp <- cumsum(tabulate(y, J))[-J] / length(y)
    kap <- stats::qnorm(pmin(pmax(cp, 1e-4), 1 - 1e-4))
    kap <- cummax(kap + seq_along(kap) * 1e-3)
    par[lay$type == "cut1"] <- kap[1L]
    par[lay$type == "log_dcut"] <- log(pmax(diff(kap), 1e-3))
  }
  r <- .mcop_run(um0, par, rep(TRUE, length(par)), control, label = "pooled")
  if (is.finite(r$loglik)) r$par else par
}

# Step-1 start values of one margin: two starts on the
# univariate random-effects layout.
.mcop_margin_starts <- function(um, um0, control) {
  mg <- um$margins
  lay <- um$layout
  p0 <- .mcop_pooled(um0, control)
  base <- stats::setNames(numeric(nrow(lay)), lay$name)
  base[names(p0)] <- p0
  y <- um$Y[, 1L]
  W <- um$W[[1L]]
  g <- um$g
  jc <- which(lay$type == "coef")
  js <- which(lay$type == "log_sd_b")
  if (!length(js)) return(list(base))
  Tbar <- um$n / um$N
  out <- list()
  if (mg %in% c("gaussian", "tobit")) {
    s2 <- exp(2 * unname(p0[lay$type == "log_sigma"][1L]))
    e <- y - drop(W %*% p0[jc])
    use <- if (mg == "tobit") y > 0 else rep(TRUE, length(y))
    em <- tapply(e[use], g[use], mean)
    vm <- if (length(em) > 2L) stats::var(em) else 0
    s2b <- max(vm - s2 / Tbar, 0.05 * s2)
    sig2 <- max(s2 - s2b, 0.05 * s2)
    st <- base
    st[lay$type == "log_sigma"] <- 0.5 * log(sig2)
    st[js] <- 0.5 * log(s2b)
    st2 <- st
    st2[js] <- st[js] - log(2)
    out <- list(st, st2)
  } else {
    sdb <- if (mg %in% c("probit", "oprobit")) 1 else 0.5
    mk <- function(sdb) {
      st <- base
      if (mg %in% c("probit", "oprobit")) {
        f <- sqrt(1 + sdb^2)
        st[jc] <- base[jc] * f
        jk <- which(lay$type %in% c("cut1", "log_dcut"))
        if (length(jk)) {
          kap <- cumsum(c(base[jk[1L]], exp(base[jk[-1L]]))) * f
          st[jk] <- c(kap[1L], log(diff(kap)))
        }
      } else {
        ji <- which(lay$name == paste0(um$ynames, ":(Intercept)"))
        if (length(ji)) st[ji] <- base[ji] - sdb^2 / 2
        if (mg == "negbin") {
          ja <- which(lay$type == "log_alpha")
          st[ja] <- log(max(exp(base[ja]) / 2, 0.05))
        }
      }
      st[js] <- log(sdb)
      st
    }
    out <- list(mk(sdb), mk(2 * sdb))
  }
  out
}

# Inverse of Kendall's tau for a family; tau signed, returns the natural
# parameter (positive for rotated Clayton and Gumbel).
.mcop_tau_inverse <- function(family, tau) {
  at <- abs(tau)
  switch(family,
    independence = NA_real_,
    gaussian = ,
    t = sin(pi * tau / 2),
    clayton = 2 * at / (1 - at),
    gumbel = 1 / (1 - at),
    frank = {
      if (at < 1e-8) return(0)
      f <- function(th) .mcop_tau(list(family = "frank", rotation = 0, par = th)) - at
      sign(tau) * stats::uniroot(f, c(1e-6, 300), tol = 1e-10)$root
    })
}

# Sign of Kendall's tau that a family and rotation can produce
# (0 = either sign).
.mcop_tau_sign <- function(family, rotation) {
  if (family %in% c("clayton", "gumbel")) return(if (rotation %in% c(90, 270)) -1 else 1)
  0
}

# Natural -> link value of one copula parameter.
.mcop_cop_link1 <- function(family, val) {
  switch(family, gaussian = , t = atanh(val), clayton = log(val),
         gumbel = log(val - 1), frank = val)
}

# Rough uniform residuals: (um + u)/2 at eta = w gamma + bhat.
.mcop_uhat <- function(um, par, bhat) {
  pp <- .mcop_unpack(par, um)
  eta <- pp$xb[, 1L] + bhat[um$g]
  m <- .mcop_margin(um$margins, um$Y[, 1L], eta, sigma = pp$sigma[1L],
                    alpha = pp$alpha[1L], kappa = pp$kappa[[1L]])
  u <- exp(m$up$lu)
  lo <- exp(m$lo$lu)
  pmin(pmax((u + lo) / 2, 1e-10), 1 - 1e-10)
}

# Rough Kendall's tau; at most `nmax` evenly spaced rows.
# The sample Kendall's tau is O(n^2); with more than
# control$kendall_max rows it is computed on evenly spaced rows.
.mcop_kendall <- function(a, b, nmax) {
  n <- length(a)
  i <- if (n > nmax) unique(round(seq(1, n, length.out = nmax))) else seq_len(n)
  r <- suppressWarnings(stats::cor(a[i], b[i], method = "kendall"))
  if (!is.finite(r)) 0 else r
}

# Copula start of one pair: tau level `lev` (NULL = the data tau) with the
# sign of the data tau. Returns list(link, natural, note).
.mcop_pair_start <- function(family, rotation, tau_data, lev = NULL) {
  if (family == "independence") return(list(link = numeric(0), natural = NA_real_,
                                            note = NULL))
  sg <- .mcop_tau_sign(family, rotation)
  s0 <- if (tau_data == 0) 1 else sign(tau_data)
  at <- if (is.null(lev)) min(max(abs(tau_data), 0.02), 0.8) else lev
  note <- NULL
  if (sg != 0 && s0 != sg) {
    if (is.null(lev)) {
      at <- 0.02
      note <- paste0("the sign of the rough Kendall's tau (", format(tau_data, digits = 3),
                     ") conflicts with the rotation of the ", family,
                     " copula; start at |tau| = 0.02")
    }
    s0 <- sg
  }
  if (sg != 0) s0 <- sg
  nat <- .mcop_tau_inverse(family, s0 * at)
  list(link = .mcop_cop_link1(family, nat), natural = nat, note = note)
}

# Step-2 starting set d1 and the data taus.
# uh: n x K rough uniforms; bhat: N x K posterior modes (formula order).
.mcop_dep_base <- function(model, uh, bhat, nmax) {
  K <- model$K
  lay <- model$layout
  notes <- character(0)
  # 10.2 random-effect correlations
  Rb <- diag(K)
  if (K >= 2L) for (a in 1:(K - 1L)) for (b in (a + 1L):K) {
    r <- if (stats::sd(bhat[, a]) > 0 && stats::sd(bhat[, b]) > 0)
      0.8 * stats::cor(bhat[, a], bhat[, b]) else 0
    Rb[a, b] <- Rb[b, a] <- min(max(r, -0.9), 0.9)
  }
  re <- numeric(0)
  if (any(lay$type == "re_z")) {
    if (K == 2L) re <- atanh(Rb[1L, 2L]) else {
      o <- model$order
      rAB <- Rb[o[["A"]], o[["B"]]]
      rAP <- Rb[o[["A"]], o[["P"]]]
      rBP <- Rb[o[["B"]], o[["P"]]]
      p <- (rBP - rAB * rAP) / sqrt((1 - rAB^2) * (1 - rAP^2))
      p <- min(max(p, -0.9), 0.9)
      re <- atanh(c(rAB, rAP, p))
    }
  }
  # 10.3 copula taus
  taus <- list()
  if (K == 2L) {
    taus[["12"]] <- .mcop_kendall(uh[, 1L], uh[, 2L], nmax)
  } else if (K == 3L) {
    o <- model$order
    taus[["tree1a"]] <- .mcop_kendall(uh[, o[["A"]]], uh[, o[["P"]]], nmax)
    taus[["tree1b"]] <- .mcop_kendall(uh[, o[["P"]]], uh[, o[["B"]]], nmax)
    # tree 2: tau of (a1, a3) from the tree-1 starts
    c12 <- .mcop_pair_start(model$copula$tree1a$family, model$copula$tree1a$rotation,
                            taus$tree1a)
    c23 <- .mcop_pair_start(model$copula$tree1b$family, model$copula$tree1b$rotation,
                            taus$tree1b)
    nu0 <- if (model$copula$type == "t") 8 else NULL
    mkp <- function(tr, nat) .mcop_pair_from(model$copula[[tr]]$family,
                                             model$copula[[tr]]$rotation,
                                             if (is.na(nat)) NA else nat, nu0)
    uA <- .mcop_ua_u(uh[, o[["A"]]])
    uP <- .mcop_ua_u(uh[, o[["P"]]])
    uB <- .mcop_ua_u(uh[, o[["B"]]])
    a1 <- tryCatch(exp(.mcop_h12(mkp("tree1a", c12$natural), uA, uP)$lu),
                   error = function(e) uh[, o[["A"]]])
    a3 <- tryCatch(exp(.mcop_h21(mkp("tree1b", c23$natural), uP, uB)$lu),
                   error = function(e) uh[, o[["B"]]])
    taus[["tree2"]] <- .mcop_kendall(a1, a3, nmax)
  }
  list(re = re, taus = taus, notes = notes)
}

# The omega part of the layout (re_z and cop) for a tau level and an RE
# multiplier. Returns a named link-scale vector (free and fixed entries).
.mcop_omega <- function(model, base, lev = NULL, re_mult = 1, nu = NULL) {
  lay <- model$layout
  jw <- which(lay$block %in% c("re", "cop"))
  om <- stats::setNames(numeric(length(jw)), lay$name[jw])
  notes <- character(0)
  jr <- which(lay$type == "re_z")
  if (length(jr)) om[lay$name[jr]] <- atanh(tanh(base$re) * re_mult)
  for (j in which(lay$block == "cop" & lay$type != "log_nu_m2")) {
    fam <- .mcop_pair_family(model, lay$pair[j])
    st <- .mcop_pair_start(fam$family, fam$rotation, base$taus[[lay$pair[j]]], lev)
    om[lay$name[j]] <- st$link
    if (!is.null(st$note)) notes <- c(notes, paste0(lay$name[j], ": ", st$note))
  }
  jn <- which(lay$type == "log_nu_m2")
  if (length(jn)) om[lay$name[jn]] <- log((if (is.null(nu)) 8 else nu) - 2)
  attr(om, "notes") <- notes
  om
}
