# ---------------------------------------------------------------------------
# Model C likelihood: engine inputs,
# the pure-R reference, the compiled engine (src/dyncop.cpp), adaptive
# quadrature, and the chain rule from the engine's derivatives to the
# link-scale parameters. GAS is in R/dyncop_gas.R.
# ---------------------------------------------------------------------------

# Parts of the likelihood: sets of entities evaluated with the same mapping
# from the parameter vector to the engine inputs. "full": one part. "total"
# (latent-normal margins): entities with M_i <= 2 ("g1", composite
# scale, no quadrature) and M_i >= 3 ("g2", the full model at the mapped
# point).
.dyncop_make_parts <- function(model) {
  mk <- function(name, ents) {
    if (!length(ents)) return(NULL)
    rows <- which(model$ent %in% ents)
    el <- match(model$ent[rows], ents)
    start <- as.integer(c(0L, cumsum(tabulate(el, length(ents)))))
    pc <- .dyncop_pieces(model$cont[rows], start, model$ids[ents])
    list(name = name, ents = ents, rows = rows, el = el, start = start,
         pieces = pc$pieces, pstart = pc$pstart)
  }
  if (identical(model$path, "total")) {
    out <- list(mk("g1", which(model$Mi <= 2L)), mk("g2", which(model$Mi >= 3L)))
    out[!vapply(out, is.null, NA)]
  } else list(mk("all", seq_len(model$N)))
}

# Set the layout, the evaluation path and the parts.
# split_used: "full" or "total". Under "total" with a latent-normal margin
# the path is "total"; with a count margin it is the full model
# with the independence copula (a restriction).
.dyncop_prepare <- function(model, split_used) {
  model$split <- split_used
  model$path <- if (split_used == "total" && model$margin %in% .dyncop_latent_normal)
    "total" else if (model$gas) "gas" else "full"
  model$layout <- .dyncop_layout(model, split_used)
  model$parts <- .dyncop_make_parts(model)
  model
}

# ---- engine inputs ----------------------------------------------------------------
# For each part: per-row xb, lb, cpar; per-entity sdb, lanc, kap (part
# order), plus what the chain rule needs.
.dyncop_inputs <- function(par, model, pp = .dyncop_unpack(par, model)) {
  N <- model$N
  xb0 <- drop(model$W %*% pp$gamma)
  if (!is.null(model$W1)) xb0 <- xb0 + drop(model$W1 %*% pp$pi)
  lb <- ifelse(model$is_w1, pp$kappa_h, 1)
  Jm1 <- if (model$margin == "oprobit") model$J - 1L else 0L
  kapm <- function(k, n) matrix(rep(k, each = n), n, Jm1)
  lapply(model$parts, function(pt) {
    np <- length(pt$ents)
    rows <- pt$rows
    if (model$path == "total") {
      fam <- "gaussian"
      if (pt$name == "g1") {
        th <- ifelse(model$pair[rows], pp$r1, 0)
        list(part = pt, xb = xb0[rows], lb = lb[rows], cpar = th, sdb = rep(0, np),
             lanc = rep(pp$lanc, np), kap = kapm(pp$kappa, np), fam = fam, cfac = 1)
      } else {
        z2 <- if (any(model$layout$type == "z_r2")) par[model$layout$type == "z_r2"] else -Inf
        tm <- .dyncop_total_map(par[model$layout$type == "z_r1"], z2)
        ln <- model$margin %in% c("gaussian", "tobit")
        cf <- if (ln) 1 else tm$phi^(-1 / 2)
        s <- if (ln) pp$sigma else 1
        sdb <- if (ln) sqrt(max(1 - tm$phi, 0)) * s else sqrt(max(1 - tm$phi, 0) / tm$phi)
        th <- ifelse(model$pair[rows], tm$rho, 0)
        list(part = pt, xb = cf * xb0[rows], lb = lb[rows], cpar = th, sdb = rep(sdb, np),
             lanc = rep(if (ln) pp$lanc + log(tm$phi) / 2 else pp$lanc, np),
             kap = kapm(cf * pp$kappa, np), fam = fam, cfac = cf, tmap = tm)
      }
    } else {
      th <- .dyncop_theta_rows(pp, model)$theta
      list(part = pt, xb = xb0[rows], lb = lb[rows], cpar = th[rows],
           sdb = rep(pp$sd_b, np), lanc = rep(pp$lanc, np), kap = kapm(pp$kappa, np),
           fam = model$family, cfac = 1)
    }
  })
}

# Everything the C++ entry points read (src/dyncop.cpp, read_dmodel()).
.dyncop_spec <- function(model, inp, adapt, nq, pp, pivot_rule = model$pivot_rule,
                         cop_free = TRUE, nu_free = FALSE) {
  pt <- inp$part
  ents <- pt$ents
  rs <- .mcop_rule_set(pivot_rule)
  gh <- .mcop_gauss_hermite(nq)
  Jm1 <- if (model$margin == "oprobit") model$J - 1L else 0L
  list(N = length(ents), n = length(pt$rows),
       mtype = unname(.mcop_margin_code[model$margin]),
       J = as.integer(if (is.na(model$J)) 0L else model$J),
       fam = unname(.mcop_fam_code[inp$fam]), rot = as.integer(model$rotation),
       nu = as.numeric(pp$nu),
       start = pt$start, pieces = pt$pieces, pstart = pt$pstart,
       y = as.numeric(model$y[pt$rows]), xb = as.numeric(inp$xb), lb = as.numeric(inp$lb),
       cpar = as.numeric(inp$cpar), sdb = as.numeric(inp$sdb),
       lanc = as.numeric(inp$lanc),
       kap = matrix(as.numeric(inp$kap), length(ents), Jm1),
       zhat = if (is.null(adapt)) rep(0, length(ents)) else as.numeric(adapt$zhat[ents]),
       R = if (is.null(adapt)) rep(1, length(ents)) else as.numeric(adapt$R[ents]),
       logdet = if (is.null(adapt)) rep(0, length(ents)) else as.numeric(adapt$logdet[ents]),
       gh_x = gh$x, gh_logw = log(gh$w),
       rule = list(maxw = rs$maxw, tail_one = rs$tail_one, cross = rs$cross,
                   dense = if (is.na(rs$dense)) -1L else as.integer(rs$dense),
                   split = as.integer(rs$split)),
       pivot_rule = pivot_rule,
       cop_free = isTRUE(cop_free), nu_free = isTRUE(nu_free),
       threads = .mcop_threads(model$threads))
}

# ---- the pure-R reference ----------------------------------------------------------------
# Typed from the model's definition with Model B's R kernels; values only. `sp`
# is the list passed to the C++ code.
.dyncop_margin_ref <- function(sp, mg, i, r, b) {
  eta <- sp$xb[r] + sp$lb[r] * b
  yr <- rep(sp$y[r], length(eta))
  .mcop_margin(mg, yr, eta, sigma = exp(sp$lanc[i]), alpha = exp(sp$lanc[i]),
               kappa = if (sp$J > 1L) sp$kap[i, ] else NULL)
}

.dyncop_fam_name <- function(code) names(.mcop_fam_code)[match(code, .mcop_fam_code)]

# log ell_i(b) for the vector b (one entity). count_floor = TRUE: the number
# of pieces at the floor 1e-300 instead (per element of b).
.dyncop_seq_ref <- function(sp, i, b, pivot_rule = sp$pivot_rule, count_floor = FALSE) {
  mg <- names(.mcop_margin_code)[match(sp$mtype, .mcop_margin_code)]
  fam <- .dyncop_fam_name(sp$fam)
  S <- numeric(length(b))
  nfl <- integer(length(b))
  if (sp$pstart[i + 1L] <= sp$pstart[i]) return(if (count_floor) nfl else S)
  for (k in (sp$pstart[i] + 1L):sp$pstart[i + 1L]) {
    P <- sp$pieces[k, ]
    K <- P[1L]
    r <- P[2:(1L + K)] + 1L
    ms <- lapply(r, function(rw) .dyncop_margin_ref(sp, mg, i, rw, b))
    # f factors of continuous members are set to 1 in blocks and pairs (their
    # own K = 1 pieces count them), so that the floor applies to the piece
    if (K >= 2L) ms <- lapply(ms, function(z) {
      z$logf[z$cont] <- 0
      z
    })
    cp <- function(rw) list(family = fam, rotation = sp$rot, par = sp$cpar[rw], nu = sp$nu)
    v <- if (K == 1L) {
      .mcop_apply_floor(.mcop_margin_logdens(ms[[1L]]))
    } else if (K == 2L) {
      .mcop_logl2(cp(r[2L]), ms[[1L]], ms[[2L]], pivot_rule)
    } else {
      vine <- list(c12 = cp(r[3L]), c23 = cp(r[2L]),
                   c13 = list(family = "independence", rotation = 0, par = 0, nu = sp$nu + 1))
      .mcop_logl3(vine, ms[[1L]], ms[[2L]], ms[[3L]], pivot_rule, reflect3 = TRUE)
    }
    S <- S + as.vector(v)
    nfl <- nfl + (as.vector(v) <= .mcop_floor)
  }
  if (count_floor) nfl else S
}

# log L_i of every entity of `sp` (the sequence likelihood with the adaptive rule).
.dyncop_ll_ref <- function(sp) {
  out <- numeric(sp$N)
  for (i in seq_len(sp$N)) {
    re <- sp$sdb[i] > 0
    z <- if (re) sp$zhat[i] + sqrt(2) * sp$R[i] * sp$gh_x else 0
    S <- .dyncop_seq_ref(sp, i, sp$sdb[i] * z)
    if (re) {
      term <- sp$gh_logw + sp$gh_x^2 + S - z^2 / 2
      out[i] <- -0.5 * log(pi) + sp$logdet[i] + .mcop_lse(term)
    } else out[i] <- S
  }
  out
}

# Mode search in R (as Model B's, with K = 1; numerical derivatives).
.dyncop_adapt_ref <- function(sp, h = 1e-3, maxit = 25L, tol = 1e-8) {
  N <- sp$N
  zh <- numeric(N)
  Rr <- rep(1, N)
  for (i in seq_len(N)) {
    if (!(sp$sdb[i] > 0)) next
    gf <- function(z) .dyncop_seq_ref(sp, i, sp$sdb[i] * z) - z^2 / 2
    z <- 0
    # a piece at the floor at z = 0 makes the gradient
    # exactly zero there; the search then starts at the best point of a grid
    # (the rule of adapt_entity() in src/dyncop.cpp)
    if (.dyncop_seq_ref(sp, i, 0, count_floor = TRUE) > 0) {
      v0 <- gf(0)
      zb <- 0
      vb <- if (is.finite(v0)) v0 else -Inf
      for (lev in 1:2) {
        zg <- if (lev == 1L) 0.5 * (-74:74) else zb + 0.05 * (-10:10)
        vg <- gf(zg)
        vg[!is.finite(vg)] <- -Inf
        k <- which.max(vg)
        if (vg[k] > vb) {
          vb <- vg[k]
          zb <- zg[k]
        }
      }
      z <- zb
    }
    for (it in seq_len(maxit + 1L)) {
      v <- gf(z + c(-2, -1, 0, 1, 2) * h)
      g1 <- (v[1L] - 8 * v[2L] + 8 * v[4L] - v[5L]) / (12 * h)
      H <- (v[2L] - 2 * v[3L] + v[4L]) / h^2
      if (abs(g1) < tol || it > maxit) break
      st <- if (H < 0) -g1 / H else 0.1 * g1
      lam <- 1
      ok <- FALSE
      for (hv in 0:10) {
        if (gf(z + lam * st) >= v[3L] - 1e-12) { z <- z + lam * st; ok <- TRUE; break }
        lam <- lam / 2
      }
      if (!ok || abs(st) < 1e-10) {
        v <- gf(z + c(-1, 0, 1) * h)
        H <- (v[1L] - 2 * v[2L] + v[3L]) / h^2
        break
      }
    }
    if (H < 0 && is.finite(z)) {
      zh[i] <- z
      Rr[i] <- 1 / sqrt(-H)
    }
  }
  list(zhat = zh, R = Rr, logdet = log(Rr))
}

# ---- adaptation and evaluation -------------------------------------------------------
.dyncop_no_adapt <- function(N) list(zhat = rep(0, N), R = rep(1, N), logdet = rep(0, N),
                                     n_fallback = 0L)

# Adaptive nodes (mode and curvature per entity) at par; entities without
# quadrature (sd_b = 0) get the identity.
.dyncop_adapt <- function(par, model, engine = c("cpp", "R"), pp = .dyncop_unpack(par, model)) {
  engine <- match.arg(engine)
  if (model$path == "gas") return(.dyncop_gas_adapt(par, model, pp))
  ad <- .dyncop_no_adapt(model$N)
  if (!isTRUE(model$adaptive)) return(ad)
  for (inp in .dyncop_inputs(par, model, pp)) {
    if (!any(inp$sdb > 0)) next
    sp <- .dyncop_spec(model, inp, NULL, 1L, pp)
    a <- if (engine == "cpp")
      .mcop_no_longjmp(.dyncop_adapt_cpp(sp, 1e-4, 25L, 1e-8)) else .dyncop_adapt_ref(sp)
    e <- inp$part$ents
    ad$zhat[e] <- a$zhat
    ad$R[e] <- a$R
    ad$logdet[e] <- a$logdet
    ad$n_fallback <- ad$n_fallback + (if (is.null(a$n_fallback)) 0L else a$n_fallback)
  }
  ad
}

# Jacobian of the ordered-probit thresholds in (cut1, log_dcut...).
.dyncop_kjac <- function(par, layout) {
  j <- which(layout$type %in% c("cut1", "log_dcut"))
  m <- length(j)
  Jm <- matrix(0, m, m)
  if (!m) return(Jm)
  Jm[, 1L] <- 1
  if (m >= 2L) for (c in 2:m) Jm[c:m, c] <- exp(par[j[c]])
  Jm
}

# log L_i (N-vector) with attributes "scores" (N x p), "gradient" and
# "n_floor". adapt = NULL: non-adaptive rule (or computed when
# model$adaptive and compute_adapt = TRUE).
.dyncop_loglik <- function(par, model, adapt = NULL, gradient = FALSE, nq = model$nq,
                           engine = c("cpp", "R"), pivot_rule = model$pivot_rule) {
  engine <- match.arg(engine)
  par <- unname(par)
  pp <- .dyncop_unpack(par, model)
  if (model$path == "gas") return(.dyncop_gas_loglik(par, model, adapt, gradient, nq, pp))
  lay <- model$layout
  p <- nrow(lay)
  N <- model$N
  ll <- numeric(N)
  sc <- if (gradient) matrix(0, N, p) else NULL
  nfl <- 0L
  fixed_cop <- !any(lay$block == "cop" & lay$type != "log_nu_m2")
  for (inp in .dyncop_inputs(par, model, pp)) {
    pt <- inp$part
    sp <- .dyncop_spec(model, inp, adapt, nq, pp, pivot_rule,
                       cop_free = gradient && !fixed_cop,
                       nu_free = gradient && any(lay$type == "log_nu_m2"))
    if (engine == "R") {
      if (gradient) stop("The R reference returns values only.", call. = FALSE)
      ll[pt$ents] <- .dyncop_ll_ref(sp)
      next
    }
    out <- .mcop_no_longjmp(.dyncop_loglik_cpp(sp, gradient))
    ll[pt$ents] <- out$ll_i
    nfl <- nfl + out$n_floor
    if (gradient) sc[pt$ents, ] <- .dyncop_chain(out, inp, par, pp, model)
  }
  attr(ll, "n_floor") <- nfl
  if (gradient) {
    colnames(sc) <- lay$name
    attr(ll, "scores") <- sc
    attr(ll, "gradient") <- colSums(sc)
  }
  ll
}

# Chain rule from the engine's derivatives to the link scale.
.dyncop_chain <- function(out, inp, par, pp, model) {
  pt <- inp$part
  lay <- model$layout
  ty <- lay$type
  np <- length(pt$ents)
  rows <- pt$rows
  S <- matrix(0, np, nrow(lay))
  rs <- function(v) {
    v <- as.matrix(v)
    r <- rowsum(v, pt$el, reorder = TRUE)
    out <- matrix(0, np, ncol(v))
    out[as.integer(rownames(r)), ] <- r
    out
  }
  E <- out$E
  Fz <- out$F
  C <- out$C
  A <- out$A
  jc <- which(ty == "coef")
  Sg <- rs(E * model$W[rows, , drop = FALSE])
  Slsdb <- inp$sdb * as.vector(rs(Fz * inp$lb))
  if (model$initial == "heckman") {
    S[, ty == "w1coef"] <- rs(E * model$W1[rows, , drop = FALSE]) * inp$cfac
    S[, ty == "kappa_h"] <- inp$sdb * as.vector(rs(Fz * model$is_w1[rows])) * pp$dkappa_h
  }
  jt <- which(ty %in% c("cut1", "log_dcut"))
  Jk <- .dyncop_kjac(par, lay)
  if (model$path == "total") {
    S[, jc] <- Sg * inp$cfac
    if (length(jt)) S[, jt] <- (A * inp$cfac) %*% Jk
    jz1 <- which(ty == "z_r1")
    Srho <- as.vector(rs(C))
    if (pt$name == "g1") {
      if (any(ty == "log_sigma")) S[, ty == "log_sigma"] <- A[, 1L]
      S[, jz1] <- Srho * (1 - pp$r1^2)
    } else {
      tm <- inp$tmap
      phi <- tm$phi
      dsd <- if (phi < 1) -0.5 * phi / (1 - phi) else 0
      ln <- model$margin %in% c("gaussian", "tobit")
      if (ln) {
        S[, ty == "log_sigma"] <- A[, 1L] + Slsdb
        dU <- 0.5 * A[, 1L] + Slsdb * dsd
      } else {
        gf <- inp$cfac * pp$gamma
        dU <- -0.5 * drop(Sg %*% gf) + Slsdb * (dsd - 0.5)
        if (length(jt)) dU <- dU - 0.5 * drop(A %*% (inp$cfac * pp$kappa))
      }
      S[, jz1] <- dU * tm$du[["z1"]] + Srho * tm$drho[["z1"]]
      jz2 <- which(ty == "z_r2")
      if (length(jz2)) S[, jz2] <- dU * tm$du[["z2"]] + Srho * tm$drho[["z2"]]
    }
    return(S)
  }
  S[, jc] <- Sg
  if (any(ty == "log_sd_b")) S[, ty == "log_sd_b"] <- Slsdb
  ja <- which(ty %in% c("log_sigma", "log_alpha"))
  if (length(ja)) S[, ja] <- A[, 1L]
  if (length(jt)) S[, jt] <- A %*% Jk
  jcop <- which(lay$block == "cop" & ty != "log_nu_m2")
  if (length(jcop)) {
    D <- .dyncop_theta_rows(pp, model, deriv = TRUE)$D
    S[, jcop] <- rs(C * D[rows, , drop = FALSE])
  }
  jn <- which(ty == "log_nu_m2")
  if (length(jn)) S[, jn] <- out$NU * (pp$nu - 2)
  S
}

# Value, gradient and scores at par with the adaptation frozen at `adapt`.
.dyncop_eval <- function(par, model, adapt, gradient = TRUE, nq = model$nq) {
  ll <- .dyncop_loglik(par, model, adapt = adapt, gradient = gradient, nq = nq)
  list(value = sum(ll), ll_i = as.vector(ll), grad = attr(ll, "gradient"),
       scores = attr(ll, "scores"), n_floor = attr(ll, "n_floor"))
}
