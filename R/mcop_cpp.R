# ---------------------------------------------------------------------------
# Model B: interface to the compiled likelihood. The C++ code (src/)
# computes log L_i, the analytic N x p matrix of entity scores
# d log L_i / d psi (link scale) and the adaptive
# nodes. Everything it needs is assembled here from the model object and the
# unpacked parameters; the pure-R reference (R/mcop_*.R) stays the oracle and
# is selected with engine = "R". Nothing here is exported.
# ---------------------------------------------------------------------------

.mcop_fam_code <- c(independence = 0L, gaussian = 1L, t = 2L, clayton = 3L,
                    gumbel = 4L, frank = 5L)
.mcop_margin_code <- c(gaussian = 0L, probit = 1L, oprobit = 2L, poisson = 3L,
                       negbin = 4L, tobit = 5L)

# d L_R / d r for each free random-effect correlation (internal order),
# premultiplied by D_b and by dr/dzeta = 1 - r^2.
.mcop_dlambda <- function(pp, model) {
  lay <- model$layout
  K <- model$K
  ord <- model$order
  sd <- pp$sd_b[ord]
  out <- list()
  idx <- integer(0)
  # log_sd_b of outcome k (formula order): row of slot k in Lambda
  for (k in seq_len(K)) {
    j <- which(lay$k == k & lay$type == "log_sd_b")
    if (!length(j)) next
    s <- match(k, ord)
    D <- matrix(0, K, K)
    D[s, ] <- pp$Lambda[s, ]
    out[[length(out) + 1L]] <- D
    idx <- c(idx, j)
  }
  jz <- which(lay$type == "re_z")
  if (length(jz)) {
    rz <- unname(pp$nat[jz])
    dL <- list()
    if (K == 2L) {
      r <- rz[1L]
      M <- matrix(0, 2L, 2L)
      M[2L, ] <- c(1, -r / sqrt(1 - r^2))
      dL <- list(M)
    } else {
      rAB <- rz[1L]; rAP <- rz[2L]; p <- rz[3L]
      M1 <- matrix(0, 3L, 3L)
      M1[2L, ] <- c(1, -rAB / sqrt(1 - rAB^2), 0)
      M2 <- matrix(0, 3L, 3L)
      M2[3L, ] <- c(1, -p * rAP / sqrt(1 - rAP^2), -rAP * sqrt(1 - p^2) / sqrt(1 - rAP^2))
      M3 <- matrix(0, 3L, 3L)
      M3[3L, ] <- c(0, sqrt(1 - rAP^2), -p * sqrt(1 - rAP^2) / sqrt(1 - p^2))
      dL <- list(M1, M2, M3)
    }
    for (a in seq_along(jz)) {
      out[[length(out) + 1L]] <- (1 - rz[a]^2) * (diag(sd, K) %*% dL[[a]])
      idx <- c(idx, jz[a])
    }
  }
  list(idx = idx, dLam = out)
}

# Active random-effect slots (internal order, 1-based): the slots whose row
# or column of Lambda is not zero. Boundary rule: a random
# effect fixed at the boundary (sd_b_k = 0, log_sd_b = -Inf, and its
# correlations fixed at 0) has a zero row and column and is removed from the
# quadrature, which then runs over the active slots only.
.mcop_re_active <- function(pp, model) {
  if (model$re == "none") return(integer(0))
  L <- pp$Lambda
  which(rowSums(L != 0) > 0 | colSums(L != 0) > 0)
}

# Adaptive nodes restricted to the active slots `act` (internal order). Nodes
# computed over more slots (the pure-R reference, or a non-adaptive identity
# rule) are reduced to the rows and columns of `act`: the coordinates of an
# inactive slot are decoupled from the integrand (mode 0, unit curvature).
# A slot of `act` that the nodes lack (only off the estimator's path, e.g. a
# numerical derivative in a correlation of a random effect whose sd_b is
# fixed at 0) gets the non-adaptive rule (mode 0, unit curvature).
.mcop_adapt_dims <- function(adapt, act, K) {
  Da <- ncol(adapt$zhat)
  dims <- if (!is.null(adapt$dims)) adapt$dims else seq_len(Da)
  if (identical(as.integer(dims), as.integer(act))) return(adapt)
  N <- nrow(adapt$zhat)
  if (!all(act %in% dims)) {
    adapt <- .mcop_adapt_full(c(adapt[setdiff(names(adapt), "dims")],
                                list(dims = as.integer(dims))), K)
    Da <- K
    dims <- seq_len(K)
  }
  j <- match(act, dims)
  R <- array(adapt$R, c(Da, Da, N))[j, j, , drop = FALSE]
  adapt$zhat <- adapt$zhat[, j, drop = FALSE]
  adapt$R <- R
  d <- length(j)
  adapt$logdet <- vapply(seq_len(N), function(i)
    sum(log(abs(diag(matrix(R[, , i], d, d))))), 0)
  adapt$dims <- as.integer(act)
  adapt
}

# Everything the C++ entry points read (see src/loglik.cpp, read_model()).
.mcop_cpp_spec <- function(par, model, pp, nq, adapt, pivot_rule, gradient,
                           share_pivot = FALSE) {
  lay <- model$layout
  K <- model$K
  N <- model$N
  par <- unname(par)
  ord <- if (K == 3L) unname(model$order) else seq_len(K)
  rs <- .mcop_rule_set(pivot_rule)
  lanc <- numeric(K)
  for (k in seq_len(K)) {
    j <- which(lay$k == k & lay$type %in% c("log_sigma", "log_alpha"))
    if (length(j)) lanc[k] <- par[j]
  }
  if (K == 2L) {
    cps <- list(list(family = model$copula$family, rotation = model$copula$rotation,
                     par = pp$cop$par))
    nu <- pp$cop$nu
  } else if (K == 3L) {
    cps <- lapply(c("tree1a", "tree1b", "tree2"), function(tr)
      list(family = model$copula[[tr]]$family, rotation = model$copula[[tr]]$rotation,
           par = switch(tr, tree1a = pp$vine$c12$par, tree1b = pp$vine$c23$par,
                        tree2 = pp$vine$c13$par)))
    nu <- pp$vine$c12$nu
  } else {
    cps <- list()
    nu <- NULL
  }
  for (k in which(model$margins == "oprobit")) {
    yk <- model$Y[, k]
    if (any(yk != round(yk) | yk < 1 | yk > model$J[k]))
      stop("Ordered probit outcomes must be integers 1..J.", call. = FALSE)
  }
  num0 <- function(x) if (is.null(x) || is.na(x)) 0 else as.numeric(x)
  act <- if (model$re == "none") seq_len(K) else .mcop_re_active(pp, model)
  if (model$re == "none" || is.null(adapt)) adapt <- .mcop_adapt_identity(model, act)
  else adapt <- .mcop_adapt_dims(adapt, act, K)
  D <- length(act)
  # dimensions of the adaptive nodes: matrix() below would
  # recycle a stale object silently
  zh <- adapt$zhat
  if (is.null(dim(zh)) || nrow(zh) != N || ncol(zh) != D || length(adapt$logdet) != N ||
      length(adapt$R) != D * D * N)
    stop("Internal error: the adaptive nodes (", paste(dim(zh), collapse = " x "),
         ") do not match N = ", N, " entities and D = ", D, " random effect(s).",
         call. = FALSE)
  gh <- .mcop_gauss_hermite(if (model$re == "none") 1L else nq)
  sp <- list(
    K = K, N = N, n = model$n,
    start = as.integer(c(0L, cumsum(model$Ti))),
    mtype = unname(.mcop_margin_code[model$margins]),
    J = as.integer(model$J),
    order = as.integer(ord - 1L),
    y = matrix(as.numeric(model$Y), model$n, K),
    xb = pp$xb,
    kappa = lapply(seq_len(K), function(k)
      if (is.null(pp$kappa[[k]])) numeric(0) else as.numeric(pp$kappa[[k]])),
    lanc = lanc,
    fam = vapply(cps, function(cp) unname(.mcop_fam_code[cp$family]), 0L),
    rot = vapply(cps, function(cp) as.integer(cp$rotation), 0L),
    cpar = vapply(cps, function(cp) num0(cp$par), 0),
    nu = num0(nu),
    Lambda = as.vector(t(pp$Lambda[, act, drop = FALSE])),
    D = D, dims = as.integer(act),
    re_none = model$re == "none",
    gh_x = gh$x, gh_logw = log(gh$w),
    zhat = matrix(as.numeric(adapt$zhat), N, D),
    R = as.numeric(adapt$R),
    logdet = as.numeric(adapt$logdet),
    rule = list(maxw = rs$maxw, tail_one = rs$tail_one, cross = rs$cross,
                dense = if (is.na(rs$dense)) -1L else as.integer(rs$dense),
                split = as.integer(rs$split)),
    share_pivot = isTRUE(share_pivot),
    threads = .mcop_threads(model$threads))
  if (gradient) {
    kj <- lapply(seq_len(K), function(k) {
      j <- which(lay$k == k & lay$type %in% c("cut1", "log_dcut"))
      if (!length(j)) return(list(idx = integer(0), jac = matrix(0, 0L, 0L)))
      m <- length(j)
      Jm <- matrix(0, m, m)
      Jm[, 1L] <- 1
      if (m >= 2L) for (c in 2:m) Jm[c:m, c] <- exp(par[j[c]])
      list(idx = j - 1L, jac = Jm)
    })
    dl <- .mcop_dlambda(pp, model)
    copidx <- integer(0)
    copfac <- numeric(0)
    pairs <- if (K == 2L) "12" else if (K == 3L) c("tree1a", "tree1b", "tree2") else character(0)
    for (pr in pairs) {
      j <- which(lay$block == "cop" & lay$pair == pr & !is.na(lay$pair))
      if (!length(j)) {
        copidx <- c(copidx, -1L)
        copfac <- c(copfac, 0)
        next
      }
      copidx <- c(copidx, j - 1L)
      copfac <- c(copfac, switch(lay$type[j], z_rho = 1 - tanh(par[j])^2,
                                 log_theta = exp(par[j]), log_theta_m1 = exp(par[j]),
                                 theta = 1))
    }
    jn <- which(lay$type == "log_nu_m2")
    sp$grad <- list(
      p = nrow(lay),
      gidx = lapply(seq_len(K), function(k) which(lay$k == k & lay$type == "coef") - 1L),
      W = lapply(seq_len(K), function(k) {
        W <- model$W[[k]]
        storage.mode(W) <- "double"
        W
      }),
      aidx = vapply(seq_len(K), function(k) {
        j <- which(lay$k == k & lay$type %in% c("log_sigma", "log_alpha"))
        if (length(j)) j - 1L else -1L
      }, 0L),
      kidx = lapply(kj, `[[`, "idx"),
      kjac = lapply(kj, `[[`, "jac"),
      reidx = as.integer(dl$idx - 1L),
      dLam = lapply(dl$dLam, function(M) as.vector(t(M[, act, drop = FALSE]))),
      copidx = as.integer(copidx), copfac = copfac,
      nuidx = if (length(jn)) jn - 1L else -1L,
      nufac = if (length(jn)) exp(par[jn]) else 0)
  }
  sp
}

# log L_i (and the entity scores) from the C++ code; called by .mcop_loglik().
.mcop_loglik_engine_cpp <- function(par, model, nq, adaptive, adapt, pivot_rule,
                                    gradient = FALSE, share_pivot = TRUE) {
  pp <- .mcop_unpack(par, model)
  if (model$re == "none") {
    adapt <- NULL
  } else {
    if (!adaptive) adapt <- .mcop_adapt_identity(model)
    if (is.null(adapt)) adapt <- .mcop_adapt(par, model, pp, pivot_rule = pivot_rule,
                                             engine = "cpp")
  }
  sp <- .mcop_cpp_spec(par, model, pp, nq, adapt, pivot_rule, gradient, share_pivot)
  if (!is.null(adapt)) adapt <- .mcop_adapt_dims(adapt, sp$dims, model$K)
  r <- .mcop_no_longjmp(.mcop_loglik_cpp(sp, gradient))
  out <- r$ll_i
  if (!is.null(adapt)) attr(out, "adapt") <- adapt
  attr(out, "n_floor") <- r$n_floor
  if (gradient) {
    S <- r$scores
    colnames(S) <- model$layout$name
    attr(out, "scores") <- S
    attr(out, "gradient") <- colSums(S)
  }
  out
}

# Analytic gradient of sum_i log L_i (link scale) with the adaptation frozen
# at `adapt` (computed at `par` if NULL and the rule is adaptive).
.mcop_gradient <- function(par, model, ...) {
  attr(.mcop_loglik(par, model, ..., engine = "cpp", gradient = TRUE), "gradient")
}

# Kernel test hook: C, (lh12, lhc12), (lh21, lhc21), log c of a pair copula at
# two-tailed arguments (C++ code, value only).
.mcop_kernel_values_cpp <- function(cop, a1, a2) {
  M <- .mcop_kernel_cpp(unname(.mcop_fam_code[cop$family]), as.integer(cop$rotation),
                        as.numeric(cop$par), if (is.null(cop$nu)) 0 else cop$nu,
                        a1$lu, a1$ls, a1$flag, a2$lu, a2$ls, a2$flag)
  colnames(M) <- c("C", "lh12", "lhc12", "lh21", "lhc21", "logc")
  M
}

# Rectangle test hook (C++, value only), same arguments as .mcop_logrect().
.mcop_logrect_values_cpp <- function(cop, lo1, up1, lo2, up2, pivot_rule = "dense") {
  rs <- .mcop_rule_set(pivot_rule)
  mat <- function(a) cbind(a$lu, a$ls, a$flag)
  .mcop_rect_cpp(unname(.mcop_fam_code[cop$family]), as.integer(cop$rotation),
                 as.numeric(cop$par), if (is.null(cop$nu)) 0 else cop$nu,
                 mat(lo1), mat(up1), mat(lo2), mat(up2), rs$maxw, rs$tail_one)
}

# K = 3 period contributions (log, floored as .mcop_logl3()) of rows whose
# three margins are of discrete type, with the compiled kernel (value only).
# mA, mB, mP: margin objects of the outcomes A, B and the pivot P (as from
# .mcop_event_margin()); vine: pp$vine.
.mcop_logl3_values_cpp <- function(vine, mA, mB, mP, pivot_rule = "dense",
                                   threads = .mcop_threads()) {
  rs <- .mcop_rule_set(pivot_rule)
  mat <- function(a) {
    flag <- if (is.null(a$flag)) integer(length(a$lu)) else a$flag
    cbind(a$lu, a$ls, flag, .mcop_zs(list(lu = a$lu, ls = a$ls, z = a$z, flag = flag)))
  }
  cps <- vine[c("c12", "c23", "c13")]
  .mcop_logl3_rows_cpp(
    vapply(cps, function(cp) unname(.mcop_fam_code[cp$family]), 0L),
    vapply(cps, function(cp) as.integer(cp$rotation), 0L),
    vapply(cps, function(cp) if (is.null(cp$par)) 0 else as.numeric(cp$par), 0),
    vapply(cps, function(cp) if (is.null(cp$nu)) 0 else as.numeric(cp$nu), 0),
    mat(mA$lo), mat(mA$up), mat(mB$lo), mat(mB$up), mat(mP$lo), mat(mP$up),
    list(maxw = rs$maxw, tail_one = rs$tail_one, cross = rs$cross,
         dense = if (is.na(rs$dense)) -1L else as.integer(rs$dense),
         split = as.integer(rs$split)),
    as.integer(threads))
}

# Evaluate a call of the compiled code with warnings that do not longjmp:
# under options(warn = 2) a warning of the R math library
# (count margins in the serial phase of src/loglik.cpp) would become an error
# that unwinds through C++ frames and skips their destructors. The warning
# level is lowered to 1 for the call only, so such a warning is printed when
# it occurs; nothing changes for warn < 2.
# Count margins with large counts (e.g. in the thousands): R's
# pnbinom() and ppois() warn "pbeta(*, log.p=TRUE) -> bpser(...) underflow to
# -Inf" (or "pgamma ... underflow") when a log-probability underflows. The
# compiled code handles the value -Inf (the cell probability goes to the
# floor 1e-300, which the fit counts, n_floor, and warns on when the count
# is positive at the estimate, in Models B, C and D), so these warnings,
# hundreds per fit, carry no
# information and are muffled here; every other warning passes.
.mcop_no_longjmp <- function(expr) {
  w <- getOption("warn")
  if (is.numeric(w) && length(w) == 1L && !is.na(w) && w >= 2) {
    op <- options(warn = 1)
    on.exit(options(op), add = TRUE)
  }
  withCallingHandlers(expr, warning = function(c) {
    if (grepl("underflow to -Inf", conditionMessage(c), fixed = TRUE))
      invokeRestart("muffleWarning")
  })
}

# The period layer of the covariance decomposition (src/covdec.cpp); the
# truncation count of a count support is returned by the C++ code and the
# warning is given here (not from inside the C++ frames).
.mcop_covdec_call <- function(...) {
  out <- .mcop_no_longjmp(.mcop_covdec_cpp(...))
  nt <- attr(out, "n_truncated")
  attr(out, "n_truncated") <- NULL
  if (isTRUE(nt > 0))
    warning(sprintf(paste0("Covariance decomposition: the support of a count margin was ",
                           "truncated at 1e6 points for %d random-effect node(s) (very ",
                           "large means)."), as.integer(nt)), call. = FALSE)
  out
}

# ---- threads of the compiled likelihood ------------------------------------------

# Under R CMD check (and its tests and examples)?
.mcop_checking <- function() {
  nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_")) ||
    tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_")) %in% c("true", "warn", "1", "yes")
}

# Thread count of the compiled likelihood. NULL gives the default:
# getOption("PanelAI.threads"), otherwise 2 (at most the number of logical
# processors), and 1 under R CMD check. Under R CMD check an explicit value is
# capped at 2 (the CRAN limit on cores). Never more than OMP_THREAD_LIMIT; 1
# without OpenMP. The same default for Models B, C and D.
.mcop_threads <- function(threads = NULL) {
  info <- .mcop_omp_info()
  if (is.null(threads)) threads <- getOption("PanelAI.threads")
  if (is.null(threads))
    threads <- if (.mcop_checking()) 1L else min(2L, max(1L, as.integer(info$procs)))
  threads <- suppressWarnings(as.integer(threads))
  if (length(threads) != 1L || is.na(threads) || threads < 1L)
    stop("`threads` must be a positive integer.", call. = FALSE)
  if (.mcop_checking()) threads <- min(threads, 2L)
  if (!isTRUE(info$openmp)) return(1L)
  lim <- suppressWarnings(as.integer(Sys.getenv("OMP_THREAD_LIMIT")))
  if (!is.na(lim) && lim >= 1L) threads <- min(threads, lim)
  if (is.finite(info$thread_limit) && info$thread_limit >= 1L)
    threads <- min(threads, as.integer(info$thread_limit))
  as.integer(threads)
}
