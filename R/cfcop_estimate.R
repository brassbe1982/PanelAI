# ---------------------------------------------------------------------------
# Model D estimation: IFM step 1 per outcome (the
# outcome with its endogeneity link; E2: the univariate model with the
# flexible control), step 2 (random-effect correlation and the period copula
# given the control, K = 2) and full ML, with Model B's optimiser, start
# values, regular-maximum rule and boundary rule. All parameters are on the
# internal scale here.
# ---------------------------------------------------------------------------

# Regular-maximum rule of a run with explicit stage thresholds.
# IFM step 1 of Model D (one outcome with its link copula; K = 1: the whole
# fit) uses the margin-stage thresholds of the regular-maximum rule, the
# dependence step and full ML (K = 2) the joint-stage thresholds; the link
# parameter is a parameter of the outcome's step.
.cfcop_reg <- function(run, model, free, control, stage = c("margin", "joint")) {
  stage <- match.arg(stage)
  thr <- .mcop_regular_control(control$regular, if (stage == "margin") 1L else 2L)
  idx <- which(free)
  S <- if (is.null(run$grad)) NULL else run$grad[idx]
  .mcop_regular(run$par, S, run$H, model, free, R1 = .mcop_R1(run), thr = thr)
}

# Rough uniform residuals of the outcome in slot `kk` of
# a model at `par`, with random effects `bhat` (N-vector).
.cfcop_uhat <- function(model, par, kk, bhat) {
  pp <- .mcop_unpack(par, model)
  eta <- pp$xb[, kk] + bhat[model$g]
  m <- .mcop_margin(model$margins[kk], model$Y[, kk], eta, sigma = pp$sigma[kk],
                    alpha = pp$alpha[kk], kappa = pp$kappa[[kk]])
  pmin(pmax((exp(m$up$lu) + exp(m$lo$lu)) / 2, 1e-10), 1 - 1e-10)
}

# Link-scale start of the endogeneity link from the correlation of nu_hat
# with rough residual scores qnorm((um + u)/2) at the start values of the
# margin, truncated to [-0.8, 0.8]; `lev` a tau level instead.
.cfcop_link_start <- function(spec, prep, unik, par_uni, lev = NULL) {
  uh <- .cfcop_uhat(unik, par_uni, 1L, rep(0, prep$N))
  r <- suppressWarnings(stats::cor(prep$nu, stats::qnorm(uh)))
  if (!is.finite(r)) r <- 0
  r <- min(max(r, -0.8), 0.8)
  tau <- (2 / pi) * asin(r)
  .mcop_pair_start(spec$link, spec$link_rotation, tau, lev)$link
}

# Start values of IFM step 1 for outcome k (internal layout of um[[k]]).
.cfcop_starts1 <- function(mods, k, prep, spec, control) {
  umk <- mods$um[[k]]
  lay <- umk$layout
  ms <- .mcop_margin_starts(mods$uni[[k]], mods$uni0[[k]], control)
  base <- stats::setNames(numeric(nrow(lay)), lay$name)
  fx <- mods$fixed_u[[k]]
  jl <- which(lay$block == "cop")
  out <- lapply(seq_along(ms), function(i) {
    s <- base
    m <- ms[[i]]
    s[intersect(names(m), names(s))] <- m[intersect(names(m), names(s))]
    if (length(jl)) s[jl] <- .cfcop_link_start(spec, prep, mods$uni[[k]], m)
    s[names(fx)] <- fx
    s
  })
  if (length(jl)) {
    # a start near independence (tau level 0.05)
    s <- out[[1L]]
    s[jl] <- .cfcop_link_start(spec, prep, mods$uni[[k]], ms[[1L]], lev = 0.05)
    out <- c(out, list(s))
  }
  out
}

# One step-1 fit (as .mcop_step1_one()) from given starts.
.cfcop_step1_one <- function(umk, starts, fixed_int, n_start, control, seed, k,
                             prefix = "s", stage = paste0("IFM step 1, outcome ", k)) {
  lay <- umk$layout
  free <- !(lay$name %in% names(fixed_int))
  if (n_start > length(starts)) {
    extra <- lapply(seq_len(n_start - length(starts)), function(i)
      .mcop_with_seed(seed + 1000L + i, {
        s <- starts[[1L]]
        jf <- which(free & is.finite(s))
        s[jf] <- s[jf] + stats::rnorm(length(jf), 0, 0.1)
        s
      }))
    starts <- c(starts, extra)
  }
  starts <- starts[seq_len(max(1L, n_start))]
  runs <- lapply(seq_along(starts), function(i) {
    st <- starts[[i]]
    st[names(fixed_int)] <- fixed_int
    if (isTRUE(control$check_gradient) && i == 1L) .mcop_check_gradient(st, umk, free)
    r <- .mcop_run(umk, st, free, control, label = paste0(prefix, i))
    r$reg <- .cfcop_reg(r, umk, free, control, "margin")
    r
  })
  sel <- .mcop_select(runs, stage, lay$name[free])
  list(run = runs[[sel$best]], runs = runs, sel = sel, free = free, boundary = FALSE)
}

# Slot of outcome k in a model (formula order).
.cfcop_slot <- function(model, y) match(y, model$ynames)

# Boundary refit of Model D step 1 (as .mcop_boundary_refit()): a small
# relative random-effect standard deviation, or a maximum irregular only
# through log_sd_b, refits outcome k with sd_b = 0 (log_sd_b = -Inf).
.cfcop_boundary <- function(step1, mods, prep, spec, control, starts) {
  K <- prep$K
  bnd <- rep(FALSE, K)
  crit <- stats::qchisq(1 - 2 * .mcop_eb11_lr_level, 1)
  regfun <- function(r, m, fr) .cfcop_reg(r, m, fr, control, "margin")
  for (k in seq_len(K)) {
    umk <- mods$um[[k]]
    y <- prep$ynames[k]
    sdn <- paste0(y, ":log_sd_b")
    fu <- step1[[k]]$fixed
    if (sdn %in% names(fu)) next
    for (pass in 1:3) {
      run <- step1[[k]]$run
      if (!is.finite(run$loglik)) break
      pk <- .mcop_unpack(run$par, umk)
      kk <- .cfcop_slot(umk, y)
      sk <- if (prep$margins[k] %in% c("gaussian", "tobit")) pk$sigma[kk] else 1
      rel <- pk$sd_b[kk] / sk
      small <- isTRUE(rel < 0.02)
      flat <- !small && .mcop_irregular_only_sdb(run$reg, sdn, rel)
      if (!small && !flat) break
      fk <- c(fu, stats::setNames(-Inf, sdn))
      st <- lapply(starts[[k]], function(s) {
        s[sdn] <- -Inf
        s
      })
      s1 <- .cfcop_step1_one(umk, st, fk, length(st), control, spec$seed, k,
                             prefix = if (pass == 1L) "b" else paste0("b", pass, "."),
                             stage = paste0("IFM step 1, outcome ", k, " (sd_b fixed at 0)"))
      lr <- 2 * (run$loglik - s1$run$loglik)
      test <- list(trigger = if (small) "sd_b/s < 0.02" else "irregular through log_sd_b",
                   lr = lr, crit = crit, sd_initial = rel)
      if (flat) {
        test$accepted <- isTRUE(s1$run$reg$regular) && is.finite(lr) && lr <= crit
        if (!test$accepted) {
          step1[[k]]$boundary_test <- test
          break
        }
      } else test$accepted <- TRUE
      # boundary refit (as .mcop_boundary_refit()): adopted only if the
      # boundary is a maximum
      ck <- .mcop_boundary_check(step1[[k]], s1, test, umk, sdn, control, regfun,
                                 if (K == 1L) "Model D fit" else
                                   paste0("IFM step 1, outcome ", k), pass,
                                 restart = pass < 3L)
      test <- ck$test
      if (ck$not_max) {
        fx <- step1[[k]]$fixed
        step1[[k]] <- ck$s
        step1[[k]]$fixed <- fx
        step1[[k]]$boundary_test <- test
        if (pass == 3L || isTRUE(ck$stalled)) break
        next
      }
      if (isTRUE(ck$confirmed)) {
        fx <- step1[[k]]$fixed
        step1[[k]] <- ck$s
        step1[[k]]$fixed <- fx
      }
      bnd[k] <- TRUE
      s1$boundary <- TRUE
      s1$boundary_test <- test
      s1$runs_initial <- step1[[k]]$runs
      s1$fixed <- fk
      step1[[k]] <- s1
      break
    }
  }
  list(step1 = step1, bnd = bnd)
}

# User `fixed` (Model D names, reported link scale) -> internal values of a
# model.
.cfcop_fixed_user <- function(fixed, model, map, sc) {
  if (!length(fixed)) return(numeric(0))
  dn <- map[!is.na(map)]
  j <- match(names(fixed), dn)
  ok <- !is.na(j)
  if (!any(ok)) return(numeric(0))
  inn <- names(dn)[j[ok]]
  stats::setNames(unname(fixed[ok]) * sc[match(inn, model$layout$name)], inn)
}

# Internal start of a model from a Model D vector (reported scale).
.cfcop_start_from <- function(rep, model, map, sc, fixed) {
  lay <- model$layout
  s <- stats::setNames(numeric(nrow(lay)), lay$name)
  dn <- unname(map)
  ok <- !is.na(dn) & dn %in% names(rep)
  s[ok] <- rep[dn[ok]] * sc[ok]
  s[names(fixed)] <- fixed
  s
}

# The estimation. `start`: a Model D vector (reported scale) used as
# the only start of every stage (bootstrap); `fixed_rep`: Model D values held
# fixed (reported scale, including -Inf for a random effect at the boundary).
.cfcop_estimate <- function(prep, mods, spec, start = NULL, fixed_rep = spec$fixed,
                            boundary = TRUE) {
  control <- spec$control
  K <- prep$K
  N <- prep$N
  ns <- spec$n_starts
  warns <- character(0)
  notes <- character(0)
  jm <- mods$jm
  sc_j <- .cfcop_scale_of(jm, prep)
  sc_u <- lapply(mods$um, .cfcop_scale_of, prep = prep)
  if (length(fixed_rep)) {
    alln <- unique(c(unlist(mods$map_u), mods$map_j))
    unk <- setdiff(names(fixed_rep), alln[!is.na(alln)])
    if (length(unk)) stop("Unknown names in `fixed`: ", paste(unk, collapse = ", "), ".",
                          call. = FALSE)
  }
  # ---- step 1 (K = 1: the fit)
  step1 <- vector("list", K)
  starts1 <- vector("list", K)
  for (k in seq_len(K)) {
    umk <- mods$um[[k]]
    fk <- c(mods$fixed_u[[k]], .cfcop_fixed_user(fixed_rep, umk, mods$map_u[[k]], sc_u[[k]]))
    if (is.null(start)) {
      st <- .cfcop_starts1(mods, k, prep, spec, control)
      nst <- ns[["margin"]]
    } else {
      st <- list(.cfcop_start_from(start, umk, mods$map_u[[k]], sc_u[[k]], fk))
      nst <- 1L
    }
    starts1[[k]] <- st
    s1 <- .cfcop_step1_one(umk, st, fk, nst, control, spec$seed, k,
                           stage = if (K == 1L) "Model D fit" else paste0("IFM step 1, outcome ", k))
    s1$fixed <- fk
    step1[[k]] <- s1
  }
  bnd <- rep(FALSE, K)
  if (boundary && is.null(start)) {
    br <- .cfcop_boundary(step1, mods, prep, spec, control, starts1)
    step1 <- br$step1
    bnd <- br$bnd
  }
  for (k in seq_len(K)) {
    r1 <- step1[[k]]$run
    if (!is.finite(r1$loglik) || is.null(r1$H))
      stop("Model D step 1 failed for outcome `", prep$ynames[k], "` (",
           if (nzchar(r1$message %||% "")) r1$message else "no finite maximum", ").",
           call. = FALSE)
    warns <- c(warns, step1[[k]]$sel$warnings)
  }
  # the boundary warning for one outcome too
  if (any(bnd)) warns <- c(warns, .mcop_boundary_warning(prep$ynames, bnd))
  if (K == 1L) {
    r <- step1[[1L]]$run
    free <- step1[[1L]]$free
    idx <- which(free)
    G <- r$scores[, idx, drop = FALSE]
    D <- -r$H / N
    return(list(psi = r$par, free = free, adapt = r$adapt, step1 = step1, step2 = NULL,
                ml = NULL, best = r, G = G, D = D, idx = idx, bnd = bnd, warns = warns,
                notes = notes, regular = isTRUE(r$reg$regular), sc = sc_j, sc_u = sc_u,
                fixed = step1[[1L]]$fixed, flags = step1[[1L]]$sel$flags,
                loglik_int = r$loglik, ll_i_int = r$ll_i, n_floor = r$n_floor))
  }
  # ---- step 2 (K = 2)
  lay <- jm$layout
  p <- nrow(lay)
  fixed_j <- c(mods$fixed_j, .cfcop_fixed_user(fixed_rep, jm, mods$map_j, sc_j))
  for (k in which(bnd)) fixed_j[[paste0(prep$ynames[k], ":log_sd_b")]] <- -Inf
  # an outcome whose sd_b is fixed at 0 by the user is treated as a
  # boundary outcome
  ufix <- vapply(seq_len(K), function(k) {
    v <- fixed_j[paste0(prep$ynames[k], ":log_sd_b")]
    !bnd[k] && length(v) == 1L && !is.na(v) && v == -Inf
  }, NA)
  # small random-effect standard deviations: correlation fixed at 0
  small <- bnd | ufix
  for (k in seq_len(K)) {
    umk <- mods$um[[k]]
    pk <- .mcop_unpack(step1[[k]]$run$par, umk)
    kk <- .cfcop_slot(umk, prep$ynames[k])
    sk <- if (prep$margins[k] %in% c("gaussian", "tobit")) pk$sigma[kk] else 1
    small[k] <- small[k] || isTRUE(pk$sd_b[kk] / sk < 0.02)
  }
  jz <- which(lay$type == "re_z" & (if (jm$K == 3L) lay$pair %in% "AB" else TRUE))
  if (any(small) && length(jz)) {
    zf <- setdiff(lay$name[jz], names(fixed_j))
    # a value the user gave for a correlation of a removed random
    # effect is replaced by 0, with a note
    zu <- intersect(lay$name[jz], names(fixed_j))
    zu <- zu[is.finite(fixed_j[zu]) & fixed_j[zu] != 0]
    if (any(bnd | ufix) && length(zu)) {
      msg <- paste0("The value given in `fixed` for ", paste(zu, collapse = ", "),
                    " is replaced by 0: the random effect of ",
                    paste(prep$ynames[bnd | ufix], collapse = ", "),
                    " is removed (sd_b = 0).")
      notes <- c(notes, msg)
      if (is.null(start)) message(msg)
      for (z in zu) fixed_j[[z]] <- 0
    }
    for (z in zf) fixed_j[[z]] <- 0
    if (any(small & !bnd & !ufix) && length(zf))
      warns <- c(warns, paste0("Step-1 random-effect standard deviation below 0.02 ",
                               "(relative) for ", paste(prep$ynames[small & !bnd & !ufix],
                                                        collapse = ", "),
                               ": the random-effect correlation re:z_12 is fixed at 0."))
  }
  free <- !(lay$name %in% names(fixed_j))
  # margin and link part of the joint vector from step 1
  psi_m <- stats::setNames(numeric(p), lay$name)
  s1map <- list()
  for (k in seq_len(K)) {
    umk <- mods$um[[k]]
    dn1 <- mods$map_u[[k]]
    pk <- step1[[k]]$run$par
    for (j in which(!is.na(dn1))) {
      jj <- which(mods$map_j == dn1[[j]])
      if (length(jj)) {
        psi_m[jj] <- pk[j]
        s1map[[lay$name[jj]]] <- c(k = k, j = j)
      }
    }
  }
  psi_m[names(fixed_j)] <- fixed_j
  is_link <- !is.na(mods$map_j) & startsWith(mods$map_j, "cfx")
  om_free <- free & lay$block %in% c("re", "cop") & !is_link
  if (is.null(start)) {
    bhat <- matrix(0, N, jm$K)
    uh <- matrix(0.5, prep$n, jm$K)
    for (k in seq_len(K)) {
      umk <- mods$um[[k]]
      kk <- .cfcop_slot(umk, prep$ynames[k])
      r1 <- step1[[k]]$run
      # no random effect in step 1 (boundary refit, or sd_b fixed at 0 by
      # the user): no adaptive column
      if (!bnd[k] && !ufix[k] && !is.null(r1$adapt) && NCOL(r1$adapt$zhat) >= 1L) {
        bhat[, k] <- r1$adapt$zhat[, 1L] * .mcop_unpack(r1$par, umk)$sd_b[kk]
      }
      uh[, k] <- .cfcop_uhat(umk, r1$par, kk, bhat[, k])
    }
    if (spec$linked) uh[, 3L] <- prep$V
    base <- .mcop_dep_base(jm, uh, bhat, control$kendall_max)
    mk_start <- function(om) {
      s <- psi_m
      w <- names(om)[om_free[match(names(om), lay$name)]]
      s[w] <- om[w]
      s
    }
    d1 <- .mcop_omega(jm, base, NULL, 1, NULL)
    dsets <- list(d1 = d1, d2 = .mcop_omega(jm, base, 0.05, 0, NULL),
                  d3 = .mcop_omega(jm, base, 0.5, 1, NULL),
                  d4 = .mcop_omega(jm, base, 0.25, 0.5, NULL))
    ndep <- ns[["dep"]]
    if (ndep > 4L) for (r in 5:ndep) {
      dsets[[paste0("d", r)]] <- .mcop_with_seed(spec$seed + r, {
        om <- d1
        jw <- which(om_free[match(names(om), lay$name)])
        om[jw] <- om[jw] + stats::rnorm(length(jw), 0, 0.5)
        om
      })
    }
    dsets <- dsets[seq_len(max(1L, ndep))]
    starts2 <- lapply(dsets, mk_start)
  } else {
    s <- .cfcop_start_from(start, jm, mods$map_j, sc_j, fixed_j)
    s[!om_free] <- psi_m[!om_free]
    starts2 <- list(b1 = s)
  }
  runs2 <- lapply(names(starts2), function(nm) {
    r <- .mcop_run(jm, starts2[[nm]], om_free, control, label = nm)
    r$reg <- .cfcop_reg(r, jm, om_free, control, "joint")
    r
  })
  sel2 <- .mcop_select(runs2, "IFM step 2", lay$name[om_free])
  best2 <- runs2[[sel2$best]]
  # Weak random effects in Model D's own step 2 and full ML: the refits of
  # Model B apply, with the same weak-RE band, in-band cap and mixture
  # critical values (.mcop_eb14_refits() on the joint model; the control's
  # random effect is not free, so only the outcomes' sd_b and their
  # correlation can be fixed). The bootstrap holds the full-sample decisions
  # and does not refit.
  eb14 <- list()
  zfix14 <- character(0)
  runs2_extra <- list()
  if (is.null(start) && !isTRUE(best2$reg$regular) && any(lay$type == "re_z" & om_free)) {
    er <- .mcop_eb14_refits("IFM step 2", jm, best2, unname(starts2), om_free, control,
                            allow_sdb = FALSE, prefix = "z", ynames = jm$ynames)
    eb14 <- c(eb14, er$recs)
    runs2_extra <- er$runs
    if (er$accepted) {
      sel2 <- er$sel
      best2 <- er$best
      om_free <- er$free
      for (nm in names(er$fx)) fixed_j[[nm]] <- er$fx[[nm]]
      free <- !(lay$name %in% names(fixed_j))
      zfix14 <- unique(c(zfix14, names(er$fx)))
      for (r in er$recs) warns <- c(warns, .mcop_eb14_warning(r, jm$ynames))
    }
  }
  runs2 <- c(runs2, runs2_extra)
  warns <- c(warns, sel2$warnings)
  psi_ifm <- best2$par
  ifm_regular <- all(vapply(step1, function(s) isTRUE(s$run$reg$regular), NA)) &&
    isTRUE(best2$reg$regular)
  out <- list(step1 = step1, step2 = list(runs = runs2, sel = sel2, best = best2),
              bnd = bnd, sc = sc_j, sc_u = sc_u, fixed = fixed_j, s1map = s1map,
              om_free = om_free, ifm_psi = psi_ifm, ifm_regular = ifm_regular,
              re_corr_fixed = zfix14, boundary_refits = eb14)
  if (spec$method == "ifm") {
    gd <- .cfcop_godambe(jm, psi_ifm, best2$adapt, step1, mods, free, om_free, s1map)
    flags <- sel2$flags
    flags$no_regular <- flags$no_regular ||
      any(vapply(step1, function(s) s$sel$flags$no_regular, NA))
    return(c(out, list(psi = psi_ifm, free = free, adapt = best2$adapt, ml = NULL,
                       best = best2, G = gd$G, D = gd$D, idx = gd$idx, warns = warns,
                       notes = notes, regular = ifm_regular, flags = flags,
                       loglik_int = gd$ev$value, ll_i_int = gd$ev$ll_i,
                       n_floor = gd$ev$n_floor)))
  }
  # ---- full ML (K = 2)
  if (is.null(start)) {
    nml <- ns[["ml"]]
    noise <- function(r) .mcop_with_seed(spec$seed + r, {
      s <- psi_ifm
      jw <- which(free & lay$block %in% c("re", "cop"))
      jm_ <- which(free & !lay$block %in% c("re", "cop"))
      s[jw] <- s[jw] + stats::rnorm(length(jw), 0, 0.25)
      s[jm_] <- s[jm_] + stats::rnorm(length(jm_), 0, 0.05)
      s
    })
    sm <- list(m1 = psi_ifm)
    if (nml >= 2L) for (r in 2:nml) sm[[paste0("m", r)]] <- noise(r)
  } else sm <- list(m1 = psi_ifm)
  runs3 <- lapply(names(sm), function(nm) {
    r <- .mcop_run(jm, sm[[nm]], free, control, label = nm)
    r$reg <- .cfcop_reg(r, jm, free, control, "joint")
    r
  })
  sel3 <- .mcop_select(runs3, "Full ML", lay$name[free])
  best <- runs3[[sel3$best]]
  # weak-random-effect refits at the full-ML stage
  if (is.null(start) && !isTRUE(best$reg$regular)) {
    er <- .mcop_eb14_refits("Full ML", jm, best, list(best$par, psi_ifm), free, control,
                            allow_sdb = TRUE, prefix = "mb", ynames = jm$ynames)
    out$boundary_refits <- c(out$boundary_refits, er$recs)
    runs3 <- c(runs3, er$runs)
    if (er$accepted) {
      sel3 <- er$sel
      best <- er$best
      free <- er$free
      for (nm in names(er$fx)) out$fixed[[nm]] <- er$fx[[nm]]
      for (r in er$recs) {
        if (r$kind == "sd_b") {
          kb <- match(r$outcomes, prep$ynames)
          if (!is.na(kb)) out$bnd[kb] <- TRUE
          if (length(r$z_user)) {
            msg <- paste0("The value given in `fixed` for ", paste(r$z_user, collapse = ", "),
                          " is replaced by 0: the random effect of ", r$outcomes,
                          " is removed at the boundary in full ML.")
            message(msg)
            notes <- c(notes, msg)
          }
        } else out$re_corr_fixed <- unique(c(out$re_corr_fixed, r$z))
        warns <- c(warns, .mcop_eb14_warning(r, jm$ynames))
      }
    }
  }
  warns <- c(warns, sel3$warnings)
  idx <- which(free)
  c(out, list(psi = best$par, free = free, adapt = best$adapt,
              ml = list(runs = runs3, sel = sel3), best = best,
              G = best$scores[, idx, drop = FALSE], D = -best$H / N, idx = idx,
              warns = warns, notes = notes, regular = isTRUE(best$reg$regular),
              flags = sel3$flags, loglik_int = best$loglik, ll_i_int = best$ll_i,
              n_floor = best$n_floor))
}

# Stacked estimating functions of IFM (Godambe): G (N x q) and the
# block lower-triangular D (q x q) over the free joint coordinates; the
# step-1 blocks (outcome k with its link) come from the step-1 models, the
# step-2 rows from the joint Hessian columns (by symmetry).
.cfcop_godambe <- function(jm, psi, adapt, step1, mods, free, om_free, s1map) {
  lay <- jm$layout
  N <- jm$N
  idx <- which(free)
  q <- length(idx)
  ev <- .mcop_eval(psi, jm, adapt)
  isw <- om_free[idx]
  Hc <- if (any(isw)) .mcop_hessian(psi, jm, adapt, idx, cols = idx[isw]) else
    matrix(0, q, 0L)
  G <- matrix(0, N, q)
  D <- matrix(0, q, q)
  K <- length(step1)
  for (k in seq_len(K)) {
    cols <- which(vapply(lay$name[idx], function(nm)
      !is.null(s1map[[nm]]) && s1map[[nm]][["k"]] == k, NA))
    if (!length(cols)) next
    s1 <- step1[[k]]
    j1 <- vapply(lay$name[idx][cols], function(nm) s1map[[nm]][["j"]], 0)
    G[, cols] <- s1$run$scores[, j1, drop = FALSE]
    uf <- which(s1$free)
    Hk <- s1$run$H
    D[cols, cols] <- -Hk[match(j1, uf), match(j1, uf), drop = FALSE] / N
  }
  wc <- which(isw)
  if (length(wc)) {
    G[, wc] <- ev$scores[, idx[wc], drop = FALSE]
    Dw <- -t(Hc) / N
    Dw[, wc] <- (Dw[, wc] + t(Dw[, wc])) / 2
    D[wc, ] <- Dw
  }
  list(G = G, D = D, idx = idx, ev = ev)
}
