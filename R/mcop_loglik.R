# ---------------------------------------------------------------------------
# Model B reference: model object, parameter layout and links, random
# effects and Gauss-Hermite quadrature, total log-likelihood, closed form
# (Gaussian margins and copula) and numerical gradients.
# ---------------------------------------------------------------------------

# ---- model object -------------------------------------------------------------
#
# .mcop_model() takes the estimation sample in matrix form:
#   Y       n x K numeric matrix of outcomes (column names = outcome names),
#           rows sorted by entity (and time within entity)
#   W       list of K numeric design matrices (n x p_k, named columns):
#           constant (not for oprobit), regressors, Mundlak means, Ti terms
#   id      entity of each row (rows of an entity contiguous)
#   margins character(K), copula/rotation/pivot as in panel_mcopula()
#   re      "correlated", "diagonal" (no re:z_* parameters) or "none"
#           (Sigma_b = 0, no log_sd_b parameters, no quadrature)
# The reference layout lists free parameters only; under
# re = "diagonal" the re:z_* entries are absent rather than fixed at 0 (the
# estimator handles `fixed`).
.mcop_model <- function(Y, W, id, margins, copula = "gaussian", rotation = 0,
                        pivot = NULL, re = c("correlated", "diagonal", "none"),
                        nq = NULL, adaptive = TRUE, pivot_rule = "dense",
                        offset = NULL, J = NULL) {
  re <- match.arg(re)
  Y <- as.matrix(Y)
  K <- ncol(Y)
  if (K > 3L) stop("Model B is implemented for K <= 3 outcomes.", call. = FALSE)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("y", seq_len(K))
  if (!is.list(W)) W <- list(W)
  stopifnot(length(W) == K, length(margins) == K, all(margins %in% .mcop_margins))
  n <- nrow(Y)
  g <- match(id, unique(id))
  if (is.unsorted(g)) stop("Rows must be sorted by entity.", call. = FALSE)
  N <- max(g)
  if (is.null(offset)) offset <- matrix(0, n, K)
  if (is.null(J)) J <- vapply(seq_len(K), function(k)
    if (margins[k] == "oprobit") as.integer(max(Y[, k])) else NA_integer_, 0L)
  for (k in seq_len(K)) {
    W[[k]] <- as.matrix(W[[k]])
    if (margins[k] == "oprobit" && "(Intercept)" %in% colnames(W[[k]]))
      stop("The ordered probit index has no constant.", call. = FALSE)
  }
  cop <- .mcop_copula_spec(K, copula, rotation)
  if (K == 3L) {
    if (is.null(pivot)) {
      # the tie-break by rough Kendall's taus needs the
      # step-1 estimates (estimator); the reference takes the first candidate.
      cand <- which(margins == "gaussian")
      if (!length(cand)) cand <- which(margins == "tobit")
      if (!length(cand)) cand <- seq_len(K)
      pivot <- cand[1L]
    }
    if (is.character(pivot)) pivot <- match(pivot, colnames(Y))
    pivot <- as.integer(pivot)
    if (is.na(pivot) || !pivot %in% 1:3) stop("Invalid `pivot`.", call. = FALSE)
    ab <- setdiff(1:3, pivot)
    ord <- c(A = ab[1L], B = ab[2L], P = pivot)
  } else {
    ord <- seq_len(K)
    pivot <- NA_integer_
  }
  if (is.null(nq)) nq <- if (K <= 2L) 7L else 5L
  model <- list(K = K, margins = margins, ynames = colnames(Y), Y = Y, W = W,
                offset = offset, g = g, N = N, n = n, Ti = tabulate(g, N),
                J = J, copula = cop, pivot = pivot, order = ord, re = re,
                nq = as.integer(nq), adaptive = adaptive, pivot_rule = pivot_rule)
  model$layout <- .mcop_layout(model)
  model
}

# Normalised copula specification: K = 2 list(family, rotation); K = 3
# list(tree1a =, tree1b =, tree2 =, type), type "gaussian", "t" or "mixed".
.mcop_copula_spec <- function(K, copula, rotation) {
  if (K == 1L) return(NULL)
  if (K == 2L) {
    if (!is.character(copula) || length(copula) != 1L)
      stop("For K = 2, `copula` is one family name.", call. = FALSE)
    p <- .mcop_pair(copula, rotation = rotation, nu = if (copula == "t") 8)
    return(list(family = p$family, rotation = p$rotation))
  }
  trees <- c("tree1a", "tree1b", "tree2")
  if (is.character(copula) && length(copula) == 1L) {
    type <- if (copula %in% c("gaussian", "t")) copula else "mixed"
    fam <- stats::setNames(rep(copula, 3L), trees)
  } else {
    fam <- unlist(copula)[trees]
    if (anyNA(fam)) stop("`copula` must name tree1a, tree1b and tree2.", call. = FALSE)
    if (any(fam == "t"))
      stop("A t pair inside a mixed vine is not implemented; use copula = \"t\".",
           call. = FALSE)
    type <- "mixed"
  }
  rot <- if (is.null(names(rotation))) stats::setNames(rep_len(rotation, 3L), trees)
         else rotation[trees]
  rot[is.na(rot)] <- 0
  out <- lapply(trees, function(tr) {
    p <- .mcop_pair(fam[[tr]], rotation = rot[[tr]], nu = if (fam[[tr]] == "t") 8)
    list(family = p$family, rotation = p$rotation)
  })
  names(out) <- trees
  out$type <- type
  out
}

.mcop_cop_parname <- function(family) {
  switch(family, gaussian = "z_rho", t = "z_rho", clayton = "log_theta",
         gumbel = "log_theta_m1", frank = "theta", independence = character(0))
}

.mcop_cop_natname <- function(family) {
  switch(family, gaussian = "rho", t = "rho", clayton = "theta",
         gumbel = "theta", frank = "theta", independence = character(0))
}

# ---- parameter layout -----------------------------------------------------------
# Data frame with one row per free parameter: link-scale name,
# natural-scale name, block, type, outcome (formula position) and pair.
.mcop_layout <- function(model) {
  K <- model$K
  yn <- model$ynames
  rows <- list()
  add <- function(name, natural, block, type, k = NA_integer_, pair = NA_character_)
    rows[[length(rows) + 1L]] <<- data.frame(name = name, natural = natural,
                                            block = block, type = type, k = k,
                                            pair = pair, stringsAsFactors = FALSE)
  for (k in seq_len(K)) {
    y <- yn[k]
    for (cn in colnames(model$W[[k]]))
      add(paste0(y, ":", cn), paste0(y, ":", cn), "coef", "coef", k)
    mg <- model$margins[k]
    if (mg %in% c("gaussian", "tobit"))
      add(paste0(y, ":log_sigma"), paste0(y, ":sigma"), "anc", "log_sigma", k)
    if (mg == "negbin")
      add(paste0(y, ":log_alpha"), paste0(y, ":alpha"), "anc", "log_alpha", k)
    if (mg == "oprobit") {
      Jk <- model$J[k]
      if (is.na(Jk) || Jk < 3L) stop("oprobit needs J >= 3 categories.", call. = FALSE)
      add(paste0(y, ":cut1"), paste0(y, ":kappa1"), "anc", "cut1", k)
      for (j in seq_len(Jk - 2L) + 1L)
        add(paste0(y, ":log_dcut", j), paste0(y, ":kappa", j), "anc", "log_dcut", k)
    }
    if (model$re != "none")
      add(paste0(y, ":log_sd_b"), paste0(y, ":sd_b"), "sd_b", "log_sd_b", k)
  }
  if (model$re == "correlated" && K >= 2L) {
    if (K == 2L) {
      add("re:z_12", "re:r_12", "re", "re_z")
    } else {
      o <- model$order
      add(paste0("re:z_", o[["A"]], o[["B"]]), paste0("re:r_", o[["A"]], o[["B"]]),
          "re", "re_z", pair = "AB")
      add(paste0("re:z_", o[["A"]], o[["P"]]), paste0("re:r_", o[["A"]], o[["P"]]),
          "re", "re_z", pair = "AP")
      add(paste0("re:z_", o[["B"]], o[["P"]], ".", o[["A"]]),
          paste0("re:r_", o[["B"]], o[["P"]], ".", o[["A"]]), "re", "re_z", pair = "BP.A")
    }
  }
  if (K == 2L) {
    fam <- model$copula$family
    pn <- .mcop_cop_parname(fam)
    if (length(pn)) add(paste0("cop12:", pn), paste0("cop12:", .mcop_cop_natname(fam)),
                        "cop", pn, pair = "12")
    if (fam == "t") add("cop:log_nu_m2", "cop:nu", "cop", "log_nu_m2")
  }
  if (K == 3L) {
    o <- model$order
    pre <- c(tree1a = paste0("cop", o[["A"]], o[["P"]], ":"),
             tree1b = paste0("cop", o[["P"]], o[["B"]], ":"),
             tree2 = paste0("cop", o[["A"]], o[["B"]], ".", o[["P"]], ":"))
    for (tr in names(pre)) {
      fam <- model$copula[[tr]]$family
      pn <- .mcop_cop_parname(fam)
      if (length(pn)) add(paste0(pre[[tr]], pn), paste0(pre[[tr]], .mcop_cop_natname(fam)),
                          "cop", pn, pair = tr)
    }
    if (model$copula$type == "t") add("cop:log_nu_m2", "cop:nu", "cop", "log_nu_m2")
  }
  # one `cop:log_nu_m2` parameter, placed last in the cop block.
  do.call(rbind, rows)
}

# ---- links -----------------------------------------------------------------------

# Link scale (layout names) -> natural scale (named by layout$natural).
.mcop_natural <- function(par, model) {
  lay <- model$layout
  stopifnot(length(par) == nrow(lay))
  par <- unname(par)
  nat <- numeric(length(par))
  for (j in seq_along(par)) {
    nat[j] <- switch(lay$type[j],
                     coef = par[j], theta = par[j],
                     log_sigma = , log_alpha = , log_sd_b = , log_theta = exp(par[j]),
                     log_theta_m1 = 1 + exp(par[j]),
                     log_nu_m2 = 2 + exp(par[j]),
                     re_z = , z_rho = tanh(par[j]),
                     cut1 = par[j],
                     log_dcut = nat[j - 1L] + exp(par[j]))
  }
  stats::setNames(nat, lay$natural)
}

# Natural scale -> link scale (names of layout$natural, any order).
.mcop_link <- function(nat, model) {
  lay <- model$layout
  if (!is.null(names(nat))) {
    miss <- setdiff(lay$natural, names(nat))
    if (length(miss)) stop("Missing natural-scale values: ",
                           paste(miss, collapse = ", "), call. = FALSE)
    nat <- nat[lay$natural]
  }
  nat <- unname(nat)
  par <- numeric(length(nat))
  for (j in seq_along(nat)) {
    par[j] <- switch(lay$type[j],
                     coef = nat[j], theta = nat[j],
                     log_sigma = , log_alpha = , log_sd_b = , log_theta = log(nat[j]),
                     log_theta_m1 = log(nat[j] - 1),
                     log_nu_m2 = log(nat[j] - 2),
                     re_z = , z_rho = atanh(nat[j]),
                     cut1 = nat[j],
                     log_dcut = log(nat[j] - nat[j - 1L]))
  }
  stats::setNames(par, lay$name)
}

# ---- unpacking ------------------------------------------------------------------

.mcop_pair_from <- function(family, rotation, val, nu) {
  list(family = family, rotation = rotation, par = val, nu = nu)
}

.mcop_unpack <- function(par, model) {
  lay <- model$layout
  if (length(par) != nrow(lay))
    stop("`par` has length ", length(par), "; the layout has ", nrow(lay), ".",
         call. = FALSE)
  nat <- unname(.mcop_natural(par, model))
  K <- model$K
  n <- model$n
  out <- list(gamma = vector("list", K), sigma = rep(NA_real_, K),
              alpha = rep(NA_real_, K), kappa = vector("list", K),
              sd_b = rep(0, K), xb = matrix(0, n, K))
  for (k in seq_len(K)) {
    sel <- lay$k == k & !is.na(lay$k)
    gk <- nat[sel & lay$type == "coef"]
    out$gamma[[k]] <- gk
    out$xb[, k] <- drop(model$W[[k]] %*% gk) + model$offset[, k]
    if (any(sel & lay$type == "log_sigma")) out$sigma[k] <- nat[sel & lay$type == "log_sigma"]
    if (any(sel & lay$type == "log_alpha")) out$alpha[k] <- nat[sel & lay$type == "log_alpha"]
    if (any(sel & lay$type %in% c("cut1", "log_dcut")))
      out$kappa[[k]] <- nat[sel & lay$type %in% c("cut1", "log_dcut")]
    if (any(sel & lay$type == "log_sd_b")) out$sd_b[k] <- nat[sel & lay$type == "log_sd_b"]
  }
  # Random effects: Sigma_b = D_b R_b D_b = Lambda Lambda' in the internal
  # order (1, 2) for K = 2 and (A, B, P) for K = 3.
  ord <- model$order
  rz <- nat[lay$type == "re_z"]
  LR <- diag(K)
  if (length(rz)) {
    if (K == 2L) {
      LR <- matrix(c(1, rz[1L], 0, sqrt(1 - rz[1L]^2)), 2L, 2L)
    } else {
      rAB <- rz[1L]; rAP <- rz[2L]; p <- rz[3L]
      LR <- rbind(c(1, 0, 0),
                  c(rAB, sqrt(1 - rAB^2), 0),
                  c(rAP, p * sqrt(1 - rAP^2), sqrt((1 - rAP^2) * (1 - p^2))))
    }
  }
  out$Lambda <- diag(out$sd_b[ord], K) %*% LR
  # Sigma_b in formula order.
  Si <- out$Lambda %*% t(out$Lambda)
  Sb <- matrix(0, K, K)
  Sb[ord, ord] <- Si
  out$Sigma_b <- Sb
  # Copula.
  nu <- if (any(lay$type == "log_nu_m2")) nat[lay$type == "log_nu_m2"] else NULL
  cv <- function(pair) {
    j <- which(lay$block == "cop" & lay$pair == pair)
    if (length(j)) nat[j] else NA_real_
  }
  if (K == 2L) {
    cp <- model$copula
    out$cop <- .mcop_pair_from(cp$family, cp$rotation, cv("12"), nu)
  }
  if (K == 3L) {
    cp <- model$copula
    mk <- function(tr, nu_tr) .mcop_pair_from(cp[[tr]]$family, cp[[tr]]$rotation,
                                              cv(tr), nu_tr)
    out$vine <- list(c12 = mk("tree1a", nu), c23 = mk("tree1b", nu),
                     c13 = mk("tree2", if (!is.null(nu)) nu + 1))
  }
  out$nat <- stats::setNames(nat, lay$natural)
  out
}

# ---- period contributions for given random effects ------------------------------
# rows: row indices (may repeat); B: length(rows) x K random effects in
# formula order. Returns log l_it (floored at 1e-300).
.mcop_logl_rows <- function(model, pp, rows, B, pivot_rule = model$pivot_rule) {
  K <- model$K
  m <- vector("list", K)
  for (k in seq_len(K)) {
    eta <- pp$xb[rows, k] + B[, k]
    m[[k]] <- .mcop_margin(model$margins[k], model$Y[rows, k], eta,
                           sigma = pp$sigma[k], alpha = pp$alpha[k],
                           kappa = pp$kappa[[k]])
  }
  if (K == 1L) return(.mcop_apply_floor(.mcop_margin_logdens(m[[1L]])))
  if (K == 2L) return(.mcop_logl2(pp$cop, m[[1L]], m[[2L]], pivot_rule))
  o <- model$order
  .mcop_logl3(pp$vine, m[[o[["A"]]]], m[[o[["B"]]]], m[[o[["P"]]]], pivot_rule)
}

# Map internal-order random effects (A, B, P) to formula order.
.mcop_b_formula <- function(Bint, model) {
  Bf <- Bint
  Bf[, model$order] <- Bint
  Bf
}

# g_i(z) = sum_t log l_it(Lambda z) - z'z/2 for entities `ent` at points Z
# (one row of Z per element of ent; z in the internal order).
.mcop_gfun <- function(model, pp, ent, Z, pivot_rule = model$pivot_rule) {
  Z <- matrix(Z, ncol = model$K)
  rows_of <- split(seq_len(model$n), model$g)
  rl <- rows_of[ent]
  len <- lengths(rl)
  rows <- unlist(rl, use.names = FALSE)
  loc <- rep(seq_along(ent), len)
  Bint <- Z %*% t(pp$Lambda)
  Bf <- .mcop_b_formula(Bint, model)
  ll <- .mcop_logl_rows(model, pp, rows, Bf[loc, , drop = FALSE], pivot_rule)
  if (anyNA(ll)) stop("NaN in a period contribution.", call. = FALSE)
  as.vector(rowsum(ll, factor(loc, levels = seq_along(ent)), reorder = TRUE)) -
    rowSums(Z^2) / 2
}

# ---- adaptive quadrature: modes and curvature -----------------------------------
# Newton on g_i with finite-difference derivatives (vectorised over
# entities): gradient by fourth-order central differences and Hessian by
# second differences, step h = 1e-3; start at 0; at most 25 iterations with
# step halving.
# The C++ code uses the analytic gradient and a central
# difference Hessian (step 1e-4). The reference has no analytic gradient,
# and finite-difference noise can keep max|grad| above 1e-8 when the pivot
# integral is involved, so a Newton step below 1e-10 also stops the search.
# Returns zhat (N x K), R (K x K x N, lower triangular, R R' = H^-1),
# logdet = log|det R_i|, n_fallback, iterations.
# engine = "cpp" (default) runs the C++ search (analytic gradient
# in z, Hessian by central differences of it with step h = 1e-4);
# engine = "R" the reference search above (step h = 1e-3).
.mcop_adapt <- function(par, model, pp = .mcop_unpack(par, model), h = NULL,
                        maxit = 25L, tol = 1e-8, pivot_rule = model$pivot_rule,
                        engine = c("cpp", "R")) {
  engine <- match.arg(engine)
  if (engine == "cpp") {
    sp <- .mcop_cpp_spec(par, model, pp, 1L, NULL, pivot_rule, FALSE)
    out <- .mcop_no_longjmp(.mcop_adapt_cpp(sp, if (is.null(h)) 1e-4 else h, as.integer(maxit), tol))
    out$dims <- sp$dims
    return(out)
  }
  if (is.null(h)) h <- 1e-3
  N <- model$N
  K <- model$K
  Z <- matrix(0, N, K)
  Hn <- array(0, c(K, K, N))
  done <- rep(FALSE, N)
  final <- rep(FALSE, N)
  # stencil offsets
  E <- diag(K)
  offs <- list(rep(0, K))
  for (j in seq_len(K)) offs <- c(offs, list(h * E[j, ], -h * E[j, ],
                                              2 * h * E[j, ], -2 * h * E[j, ]))
  pairs <- if (K >= 2L) utils::combn(K, 2L) else matrix(0L, 2L, 0L)
  for (pr in seq_len(ncol(pairs))) {
    j <- pairs[1L, pr]; k <- pairs[2L, pr]
    offs <- c(offs, list(h * (E[j, ] + E[k, ]), h * (E[j, ] - E[k, ]),
                         h * (-E[j, ] + E[k, ]), -h * (E[j, ] + E[k, ])))
  }
  O <- do.call(rbind, offs)
  nO <- nrow(O)
  gval <- function(ent, Zp) .mcop_gfun(model, pp, ent, Zp, pivot_rule)
  # Floored start: an entity with a period contribution at the
  # floor 1e-300 at z = 0 (where the gradient of g_i is then exactly zero)
  # starts at the best point of a grid search, one coordinate at a time; the
  # rule of floored_start() in src/loglik.cpp (the same points, in the same
  # order).
  ll0 <- as.vector(.mcop_logl_rows(model, pp, seq_len(model$n),
                                   matrix(0, model$n, K), pivot_rule))
  fl <- unique(model$g[!is.nan(ll0) & ll0 <= .mcop_floor])
  if (length(fl)) {
    for (e in fl) {
      zb <- rep(0, K)
      v0 <- gval(e, matrix(zb, 1L))
      vb <- if (is.finite(v0)) v0 else -Inf
      for (lev in 1:2) {
        st <- if (lev == 1L) 0.5 else 0.05
        hf <- if (lev == 1L) 74L else 10L
        for (r in seq_len(if (lev == 1L) 3L else 2L)) {
          moved <- FALSE
          for (dd in seq_len(K)) {
            ctr <- if (lev == 1L) 0 else zb[dd]
            G <- matrix(zb, 2L * hf + 1L, K, byrow = TRUE)
            G[, dd] <- ctr + st * (-hf:hf)
            vg <- gval(rep(e, nrow(G)), G)
            vg[!is.finite(vg)] <- -Inf
            k <- which.max(vg)
            if (vg[k] > vb) {
              vb <- vg[k]
              zb[dd] <- G[k, dd]
              moved <- TRUE
            }
          }
          if (!moved) break
        }
      }
      Z[e, ] <- zb
    }
  }
  it <- 0L
  repeat {
    act <- which(!done)
    if (!length(act)) break
    na <- length(act)
    Zs <- Z[rep(act, each = nO), , drop = FALSE] + O[rep(seq_len(nO), na), , drop = FALSE]
    G <- matrix(gval(rep(act, each = nO), Zs), nO, na)
    g0 <- G[1L, ]
    grad <- matrix(0, na, K)
    H <- array(0, c(K, K, na))
    for (j in seq_len(K)) {
      b <- 1L + 4L * (j - 1L)
      gp <- G[b + 1L, ]; gm <- G[b + 2L, ]; gp2 <- G[b + 3L, ]; gm2 <- G[b + 4L, ]
      grad[, j] <- (-gp2 + 8 * gp - 8 * gm + gm2) / (12 * h)
      H[j, j, ] <- (gp - 2 * g0 + gm) / h^2
    }
    for (pr in seq_len(ncol(pairs))) {
      j <- pairs[1L, pr]; k <- pairs[2L, pr]
      b <- 1L + 4L * K + 4L * (pr - 1L)
      v <- (G[b + 1L, ] - G[b + 2L, ] - G[b + 3L, ] + G[b + 4L, ]) / (4 * h^2)
      H[j, k, ] <- v
      H[k, j, ] <- v
    }
    for (a in seq_len(na)) Hn[, , act[a]] <- -H[, , a]
    conv <- apply(abs(grad), 1L, max) < tol | final[act] | it >= maxit
    done[act[conv]] <- TRUE
    if (all(conv)) break
    it <- it + 1L
    # Newton step for the others, with step halving.
    mv <- which(!conv)
    ent <- act[mv]
    step <- matrix(0, length(mv), K)
    for (a in seq_along(mv)) {
      Ha <- -H[, , mv[a]]
      st <- tryCatch(solve(Ha, grad[mv[a], ]), error = function(e) NULL)
      ok <- !is.null(st) && all(is.finite(st)) &&
        !inherits(try(chol(Ha), silent = TRUE), "try-error")
      if (!ok) st <- grad[mv[a], ] * 0.1          # not concave: gradient step
      step[a, ] <- st
    }
    gold <- g0[mv]
    lam <- rep(1, length(mv))
    pend <- seq_along(mv)
    for (hv in 0:10) {
      Zc <- Z[ent[pend], , drop = FALSE] + lam[pend] * step[pend, , drop = FALSE]
      gc <- gval(ent[pend], Zc)
      okp <- is.finite(gc) & gc >= gold[pend] - 1e-12
      Z[ent[pend[okp]], ] <- Zc[okp, , drop = FALSE]
      pend <- pend[!okp]
      if (!length(pend)) break
      lam[pend] <- lam[pend] / 2
    }
    final[ent[pend]] <- TRUE                     # no ascent found: stop there
    small <- apply(abs(step), 1L, max) < 1e-10
    final[ent[small]] <- TRUE
  }
  R <- array(0, c(K, K, N))
  logdet <- numeric(N)
  nfb <- 0L
  for (i in seq_len(N)) {
    Ri <- tryCatch({
      U <- chol(solve(Hn[, , i]))
      t(U)
    }, error = function(e) NULL)
    if (is.null(Ri) || any(!is.finite(Ri)) || !all(is.finite(Z[i, ]))) {
      Z[i, ] <- 0
      Ri <- diag(K)
      nfb <- nfb + 1L
    }
    R[, , i] <- Ri
    logdet[i] <- sum(log(abs(diag(Ri))))
  }
  list(zhat = Z, R = R, logdet = logdet, n_fallback = nfb, iterations = it)
}

# Non-adaptive rule (identity nodes) over the random-effect slots `dims`
# (internal order; default all K).
.mcop_adapt_identity <- function(model, dims = seq_len(model$K)) {
  D <- length(dims)
  N <- model$N
  list(zhat = matrix(0, N, D), R = array(diag(D), c(D, D, N)), logdet = rep(0, N),
       n_fallback = 0L, iterations = 0L, dims = as.integer(dims))
}

# Adaptive nodes over D < K active slots (C++ code, boundary rule) expanded
# to all K slots for the pure-R reference: an inactive slot has mode 0 and
# unit curvature (its coordinate does not enter the integrand).
.mcop_adapt_full <- function(adapt, K) {
  if (is.null(adapt$dims) || length(adapt$dims) == K) return(adapt)
  N <- nrow(adapt$zhat)
  D <- length(adapt$dims)
  Z <- matrix(0, N, K)
  Z[, adapt$dims] <- adapt$zhat
  R <- array(0, c(K, K, N))
  for (k in seq_len(K)) R[k, k, ] <- 1
  if (D) R[adapt$dims, adapt$dims, ] <- array(adapt$R, c(D, D, N))
  adapt$zhat <- Z
  adapt$R <- R
  adapt$dims <- seq_len(K)
  adapt
}

# ---- total log-likelihood --------------------------------------------------------
# Returns the N-vector log L_i with attributes "adapt" (the frozen nodes
# used) and "n_floor". adaptive = FALSE is the non-adaptive rule;
# adaptive = TRUE uses `adapt` if given (frozen adaptation), else computes it.
# engine = "cpp" (default): the compiled code (src/, R/mcop_cpp.R); with
# gradient = TRUE it also returns the analytic entity scores (attribute
# "scores", N x p) and their sum (attribute "gradient").
# engine = "R": the pure-R reference below (the oracle of the tests).
# share_pivot (C++ only): K = 3 rows with a discrete-type pivot use
# one pivot integral for the nq nodes of the pivot's random effect; FALSE
# evaluates the rule per node, as the reference does.
.mcop_loglik <- function(par, model, nq = model$nq, adaptive = model$adaptive,
                         adapt = NULL, pivot_rule = model$pivot_rule,
                         chunk_rows = 2e5, engine = c("cpp", "R"), gradient = FALSE,
                         share_pivot = TRUE) {
  engine <- match.arg(engine)
  if (engine == "cpp")
    return(.mcop_loglik_engine_cpp(par, model, nq, adaptive, adapt, pivot_rule, gradient,
                                   share_pivot))
  if (gradient) stop("Analytic gradients need engine = \"cpp\".", call. = FALSE)
  pp <- .mcop_unpack(par, model)
  N <- model$N
  K <- model$K
  n <- model$n
  if (model$re == "none") {
    ll <- .mcop_logl_rows(model, pp, seq_len(n), matrix(0, n, K), pivot_rule)
    if (anyNA(ll)) stop("NaN in a period contribution.", call. = FALSE)
    out <- as.vector(rowsum(ll, model$g, reorder = TRUE))
    attr(out, "n_floor") <- attr(ll, "n_floor")
    return(out)
  }
  if (!adaptive) adapt <- .mcop_adapt_identity(model)
  if (is.null(adapt)) adapt <- .mcop_adapt(par, model, pp, pivot_rule = pivot_rule,
                                           engine = "R")
  adapt <- .mcop_adapt_full(adapt, K)
  gh <- .mcop_gauss_hermite(nq)
  idx <- as.matrix(expand.grid(rep(list(seq_len(nq)), K)))
  X <- matrix(gh$x[idx], ncol = K)
  logW <- rowSums(matrix(log(gh$w[idx]), ncol = K))
  Q <- nrow(X)
  term <- matrix(NA_real_, N, Q)
  per <- max(1L, floor(chunk_rows / n))
  # floored period contributions per entity and node
  nfm <- matrix(0L, N, Q)
  for (q0 in seq(1L, Q, by = per)) {
    qs <- q0:min(Q, q0 + per - 1L)
    Zl <- vector("list", length(qs))
    Bl <- vector("list", length(qs))
    for (j in seq_along(qs)) {
      x <- X[qs[j], ]
      RX <- matrix(0, N, K)
      for (a in seq_len(K)) for (b in seq_len(a))
        RX[, a] <- RX[, a] + adapt$R[a, b, ] * x[b]
      Zq <- adapt$zhat + sqrt(2) * RX
      Zl[[j]] <- Zq
      Bf <- .mcop_b_formula(Zq %*% t(pp$Lambda), model)
      Bl[[j]] <- Bf[model$g, , drop = FALSE]
    }
    rows <- rep(seq_len(n), length(qs))
    ll <- .mcop_logl_rows(model, pp, rows, do.call(rbind, Bl), pivot_rule)
    if (anyNA(ll)) stop("NaN in a period contribution.", call. = FALSE)
    grp <- rep(model$g, length(qs)) + N * rep(seq_along(qs) - 1L, each = n)
    S <- matrix(as.vector(rowsum(ll, grp, reorder = TRUE)), N, length(qs))
    nfm[, qs] <- as.integer(rowsum(as.integer(as.vector(ll) <= .mcop_floor), grp,
                                   reorder = TRUE))
    for (j in seq_along(qs)) {
      Zq <- Zl[[j]]
      term[, qs[j]] <- logW[qs[j]] + sum(X[qs[j], ]^2) + S[, j] - rowSums(Zq^2) / 2
    }
  }
  lse <- .mcop_lse_rows(term)
  out <- -(K / 2) * log(pi) + adapt$logdet + lse
  # the count of floored contributions (the same rule as in
  # src/loglik.cpp): a floored piece counts only where its node carries
  # more than 1e-12 of the quadrature sum of its entity
  nfl <- sum(nfm[!is.finite(lse) | term - lse > log(1e-12)])
  attr(out, "adapt") <- adapt
  attr(out, "n_floor") <- nfl
  out
}

# ---- numerical gradient helpers (comparison with the compiled code) -------------
# With adaptive quadrature the adaptation is frozen at `par`.

.mcop_need_numderiv <- function() {
  if (!requireNamespace("numDeriv", quietly = TRUE))
    stop("Package `numDeriv` is needed for the numerical gradient.", call. = FALSE)
}

.mcop_grad_numderiv <- function(par, model, adapt = NULL, method = "Richardson", ...) {
  .mcop_need_numderiv()
  if (isTRUE(model$adaptive) && is.null(adapt))
    adapt <- attr(.mcop_loglik(par, model, ...), "adapt")
  f <- function(p) sum(.mcop_loglik(p, model, adapt = adapt, ...))
  stats::setNames(numDeriv::grad(f, par, method = method), model$layout$name)
}

# N x p matrix of entity scores d log L_i / d psi.
.mcop_scores_numderiv <- function(par, model, adapt = NULL, method = "Richardson", ...) {
  .mcop_need_numderiv()
  if (isTRUE(model$adaptive) && is.null(adapt))
    adapt <- attr(.mcop_loglik(par, model, ...), "adapt")
  f <- function(p) as.vector(.mcop_loglik(p, model, adapt = adapt, ...))
  J <- numDeriv::jacobian(f, par, method = method)
  colnames(J) <- model$layout$name
  J
}

# ---- closed form for Gaussian margins and copula --------------------------------

# Copula correlation matrix in formula order (Gaussian, t or independence).
.mcop_cop_corr <- function(pp, model) {
  K <- model$K
  if (K == 1L) return(matrix(1))
  if (K == 2L) {
    r <- if (pp$cop$family == "independence") 0 else pp$cop$par
    return(matrix(c(1, r, r, 1), 2L, 2L))
  }
  v <- pp$vine
  rr <- function(cp) if (cp$family == "independence") 0 else cp$par
  rAP <- rr(v$c12); rPB <- rr(v$c23); rAB.P <- rr(v$c13)
  rAB <- rAP * rPB + rAB.P * sqrt((1 - rAP^2) * (1 - rPB^2))
  o <- model$order
  R <- diag(3)
  R[o[["A"]], o[["P"]]] <- R[o[["P"]], o[["A"]]] <- rAP
  R[o[["P"]], o[["B"]]] <- R[o[["B"]], o[["P"]]] <- rPB
  R[o[["A"]], o[["B"]]] <- R[o[["B"]], o[["A"]]] <- rAB
  R
}

.mcop_closed_gauss <- function(par, model) {
  stopifnot(all(model$margins == "gaussian"))
  pp <- .mcop_unpack(par, model)
  K <- model$K
  R <- .mcop_cop_corr(pp, model)
  Se <- diag(pp$sigma, K) %*% R %*% diag(pp$sigma, K)
  Sb <- pp$Sigma_b
  Sei <- solve(Se)
  ldSe <- as.numeric(determinant(Se)$modulus)
  res <- model$Y - pp$xb
  out <- numeric(model$N)
  for (i in seq_len(model$N)) {
    r <- res[model$g == i, , drop = FALSE]
    Ti <- nrow(r)
    rb <- colMeans(r)
    S1 <- Se + Ti * Sb
    d <- sweep(r, 2L, rb)
    out[i] <- -(Ti * K / 2) * log(2 * pi) - ((Ti - 1) / 2) * ldSe -
      0.5 * as.numeric(determinant(S1)$modulus) -
      0.5 * sum((d %*% Sei) * d) - (Ti / 2) * drop(rb %*% solve(S1, rb))
  }
  out
}

# ---- convenience: model from a long data frame (tests, fixtures) -------------
# W_k = (constant unless oprobit, regressors, Mundlak means of the regressors
# that vary within some entity); a mean column collinear with the others is
# dropped. cre = FALSE omits the means.
.mcop_model_df <- function(data, id, time, ynames, xnames, margins,
                           cre = TRUE, ...) {
  data <- as.data.frame(data)
  data <- data[order(data[[id]], data[[time]]), , drop = FALSE]
  g <- match(data[[id]], unique(data[[id]]))
  X <- as.matrix(data[, xnames, drop = FALSE])
  Wbase <- X
  if (cre) {
    Mn <- gmean(X, g)
    colnames(Mn) <- paste0("mean.", xnames)
    varies <- apply(abs(within_tf(X, g)), 2L, max) > 0
    for (j in which(varies)) {
      cand <- cbind(Wbase, Mn[, j, drop = FALSE])
      if (qr(cbind(1, cand))$rank == ncol(cand) + 1L) Wbase <- cand
    }
  }
  W <- lapply(margins, function(m) {
    if (m == "oprobit") Wbase else cbind(`(Intercept)` = 1, Wbase)
  })
  Y <- as.matrix(data[, ynames, drop = FALSE])
  m <- .mcop_model(Y, W, data[[id]], margins, ...)
  m$data <- data
  m
}
