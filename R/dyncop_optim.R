# ---------------------------------------------------------------------------
# Model C estimator: optimiser plan, Hessian, regular-maximum rule
# (Model B's rule with additional R4 items).
# A port of R/mcop_optim.R to the Model C likelihood; internal scale.
# ---------------------------------------------------------------------------

.dyncop_uses_adapt <- function(model) {
  isTRUE(model$adaptive) && (model$path != "total" || any(model$Mi >= 3L))
}

.dyncop_safe_eval <- function(par, model, adapt) {
  r <- tryCatch(suppressWarnings(.dyncop_eval(par, model, adapt)), error = function(e) NULL)
  if (is.null(r) || !is.finite(r$value) || any(!is.finite(r$grad))) return(NULL)
  r
}

# Hessian: central differences of the analytic gradient in the free
# coordinates, symmetrised.
.dyncop_hessian <- function(par, model, adapt, idx) {
  p <- length(idx)
  H <- matrix(0, p, p)
  for (a in seq_len(p)) {
    j <- idx[a]
    h <- 1e-5 * max(1, abs(par[j]))
    pp <- par
    pp[j] <- par[j] + h
    gp <- .dyncop_eval(pp, model, adapt)$grad[idx]
    pp[j] <- par[j] - h
    gm <- .dyncop_eval(pp, model, adapt)$grad[idx]
    H[, a] <- (gp - gm) / (2 * h)
  }
  (H + t(H)) / 2
}

.dyncop_newton <- function(psi, ev, model, adapt, idx, N, maxit, H = NULL, Hpar = NULL,
                           thr) {
  aborted <- FALSE
  recomputed <- FALSE
  ncall <- 0L
  for (it in 0:maxit) {
    if (is.null(H) || is.null(Hpar) || max(abs(Hpar - psi[idx])) > 1e-6) {
      H <- .dyncop_hessian(psi, model, adapt, idx)
      Hpar <- psi[idx]
      recomputed <- TRUE
      ncall <- ncall + 2L * length(idx)
    }
    S <- ev$grad[idx]
    negH <- -H
    ch <- if (all(is.finite(negH)) && all(diag(negH) > 0))
      tryCatch(chol(negH), error = function(e) NULL) else NULL
    if (is.null(ch)) {
      aborted <- TRUE
      break
    }
    step <- backsolve(ch, forwardsolve(t(ch), S))
    dec <- sum(S * step)
    if (max(abs(S)) / N <= thr$R2a && dec <= thr$R2b) {
      if (dec > 1e-10) {
        p2 <- psi
        p2[idx] <- psi[idx] + step
        ev2 <- .dyncop_safe_eval(p2, model, adapt)
        ncall <- ncall + 1L
        if (!is.null(ev2) && ev2$value >= ev$value - 1e-12 &&
            max(abs(ev2$grad[idx])) <= max(abs(S))) {
          psi <- p2
          ev <- ev2
        }
      }
      break
    }
    if (it == maxit) break
    lam <- 1
    moved <- FALSE
    for (hv in 0:10) {
      p2 <- psi
      p2[idx] <- psi[idx] + lam * step
      ev2 <- .dyncop_safe_eval(p2, model, adapt)
      ncall <- ncall + 1L
      if (!is.null(ev2) && ev2$value >= ev$value - 1e-10) {
        moved <- TRUE
        break
      }
      lam <- lam / 2
    }
    if (!moved) {
      aborted <- TRUE
      break
    }
    psi <- p2
    ev <- ev2
  }
  list(psi = psi, ev = ev, H = H, Hpar = Hpar, aborted = aborted, ncall = ncall,
       recomputed = recomputed)
}

# One optimisation run (with an outer adaptation loop of the quadrature nodes).
# depth: number of damped restarts already made (see the note below).
# newton_only = TRUE skips BFGS (a start that is already an approximate
# maximum, e.g. an equivalent point of rule H4): Newton polish and the outer
# adaptation loop only.
.dyncop_run <- function(model, start, free, control, label = "", depth = 0L,
                        newton_only = FALSE) {
  t0 <- proc.time()[[3L]]
  N <- model$N
  idx <- which(free)
  psi <- start
  ada <- .dyncop_uses_adapt(model)
  adapt <- if (ada) tryCatch(.dyncop_adapt(psi, model), error = function(e) NULL) else NULL
  ncall <- 0L
  optimizer <- "optim"
  code <- 0L
  outer_ok <- !ada
  thr <- control$thr
  fail <- function(msg) {
    list(par = psi, loglik = -Inf, ll_i = NULL, scores = NULL, grad = NULL, H = NULL,
         adapt = adapt, optimizer = optimizer, code = 99L, iterations = ncall,
         seconds = proc.time()[[3L]] - t0, outer = 0L, outer_ok = FALSE, aborted = TRUE,
         message = msg, label = label, free = free, n_floor = NA)
  }
  if (ada && is.null(adapt)) return(fail("the adaptive nodes cannot be computed at the start"))
  ev <- .dyncop_safe_eval(psi, model, adapt)
  ncall <- ncall + 1L
  if (is.null(ev)) return(fail("the log-likelihood cannot be evaluated at the start"))
  if (!length(idx))
    return(list(par = psi, loglik = ev$value, ll_i = ev$ll_i, scores = ev$scores,
                grad = ev$grad, H = matrix(0, 0L, 0L), adapt = adapt, optimizer = "none",
                code = 0L, iterations = 1L, seconds = proc.time()[[3L]] - t0, outer = 0L,
                outer_ok = TRUE, aborted = FALSE, message = "", label = label, free = free,
                n_floor = ev$n_floor))
  H <- NULL
  Hpar <- NULL
  H_current <- FALSE
  aborted <- FALSE
  n_outer <- 0L
  for (outer in seq_len(if (ada) control$outer_max else 1L)) {
    n_outer <- outer
    psi_prev <- psi
    if (outer == 1L && !newton_only) {
      cache <- new.env(parent = emptyenv())
      f_eval <- function(x) {
        if (!is.null(cache$x) && identical(x, cache$x)) return(cache$r)
        p <- psi
        p[idx] <- x
        r <- .dyncop_safe_eval(p, model, adapt)
        ncall <<- ncall + 1L
        cache$x <- x
        cache$r <- r
        r
      }
      fn <- function(x) {
        r <- f_eval(x)
        if (is.null(r)) Inf else -r$value
      }
      gr <- function(x) {
        r <- f_eval(x)
        if (is.null(r)) rep(0, length(x)) else -r$grad[idx]
      }
      opt <- tryCatch(stats::optim(psi[idx], fn, gr, method = "BFGS",
                                   control = list(maxit = control$maxit,
                                                  reltol = control$reltol, fnscale = N)),
                      error = function(e) NULL)
      if (is.null(opt) || opt$convergence != 0L || !is.finite(opt$value)) {
        optimizer <- "nlminb"
        opt2 <- tryCatch(stats::nlminb(psi[idx], fn, gr,
                                       control = list(iter.max = control$maxit,
                                                      eval.max = 2L * control$maxit,
                                                      rel.tol = 1e-12)),
                         error = function(e) NULL)
        if (is.null(opt2) || !is.finite(opt2$objective)) {
          if (!is.null(opt) && is.finite(opt$value)) {
            x <- opt$par
            code <- as.integer(opt$convergence)
          } else return(fail("optim and nlminb failed"))
        } else {
          x <- opt2$par
          code <- as.integer(opt2$convergence)
        }
      } else {
        x <- opt$par
        code <- 0L
      }
      psi[idx] <- x
      ev <- .dyncop_safe_eval(psi, model, adapt)
      ncall <- ncall + 1L
      if (is.null(ev)) return(fail("the log-likelihood cannot be evaluated at the optimum"))
      # BFGS runs with the nodes adapted at the start;
      # a long move (e.g. to a large sd_b) can reach a point that is good only
      # for those nodes. If the value with re-adapted nodes is below the start
      # value, the move is halved back towards the start until it is not
      # (at most 12 halvings), and BFGS is run again from there (at most twice).
      if (ada) {
        start_val <- .dyncop_safe_eval(start, model, .dyncop_adapt(start, model))
        start_val <- if (is.null(start_val)) -Inf else start_val$value
        for (hv in 0:12) {
          pc <- start
          pc[idx] <- start[idx] + 0.5^hv * (psi[idx] - start[idx])
          ad_c <- tryCatch(.dyncop_adapt(pc, model), error = function(e) NULL)
          ev_c <- if (is.null(ad_c)) NULL else .dyncop_safe_eval(pc, model, ad_c)
          ncall <- ncall + 1L
          if (!is.null(ev_c) && ev_c$value >= start_val - 1e-8) break
        }
        if (!is.null(ev_c) && ev_c$value >= start_val - 1e-8) {
          if (hv > 0L && depth < 2L) {
            # a damped move: BFGS again from there with the new nodes
            r <- .dyncop_run(model, pc, free, control, label, depth + 1L)
            r$iterations <- r$iterations + ncall
            r$seconds <- proc.time()[[3L]] - t0
            return(r)
          }
          psi <- pc
          adapt <- ad_c
          ev <- ev_c
        } else {
          # no halving recovers the start value, so the
          # move is not kept: the run goes on from the start (re-adapted
          # nodes) and fails R1 (code 98), instead of returning a point below
          # its start.
          ad_s <- tryCatch(.dyncop_adapt(start, model), error = function(e) NULL)
          ev_s <- if (is.null(ad_s)) NULL else .dyncop_safe_eval(start, model, ad_s)
          ncall <- ncall + 1L
          if (is.null(ev_s)) return(fail("the start cannot be re-evaluated after a failed move"))
          psi <- start
          adapt <- ad_s
          ev <- ev_s
          code <- 98L
        }
      }
    }
    nt <- .dyncop_newton(psi, ev, model, adapt, idx, N, control$polish_max, H, Hpar, thr)
    ncall <- ncall + nt$ncall
    psi <- nt$psi
    ev <- nt$ev
    H <- nt$H
    Hpar <- nt$Hpar
    if (isTRUE(nt$recomputed)) H_current <- TRUE
    aborted <- nt$aborted
    if (aborted && outer > 1L) break
    if (!ada) break
    adapt_new <- tryCatch(.dyncop_adapt(psi, model), error = function(e) NULL)
    ev_new <- if (is.null(adapt_new)) NULL else .dyncop_safe_eval(psi, model, adapt_new)
    ncall <- ncall + 1L
    if (is.null(ev_new)) {
      aborted <- TRUE
      break
    }
    done <- abs(ev_new$value - ev$value) < 1e-6 && max(abs(psi[idx] - psi_prev[idx])) < 1e-5
    adapt <- adapt_new
    H_current <- FALSE
    ev <- ev_new
    if (done) {
      outer_ok <- TRUE
      break
    }
    if (aborted) break
  }
  if (is.null(H) || !H_current || (!is.null(Hpar) && max(abs(Hpar - psi[idx])) > 1e-6)) {
    H <- .dyncop_hessian(psi, model, adapt, idx)
    ncall <- ncall + 2L * length(idx)
  }
  list(par = psi, loglik = ev$value, ll_i = ev$ll_i, scores = ev$scores, grad = ev$grad,
       H = H, adapt = adapt, optimizer = optimizer, code = code, iterations = ncall,
       seconds = proc.time()[[3L]] - t0, outer = n_outer, outer_ok = outer_ok,
       aborted = aborted, message = "", label = label, free = free, n_floor = ev$n_floor)
}

# ---- regular-maximum rule -------------------------------------------------------------
# Additional R4 items of Model C: |lambda_j| <= 20 on the internal scale,
# GAS |B| <= 0.995, |z_r2| <= 15 under "total" (conventions).
.dyncop_regular <- function(par, S, H, model, free, R1 = TRUE, thr) {
  fmt <- function(x) format(x, digits = 6)
  lay <- model$layout
  N <- model$N
  idx <- which(free)
  out <- list(R1 = isTRUE(R1), R2a = FALSE, R2b = FALSE, R3a = FALSE, R3b = FALSE,
              R3c = FALSE, R4 = TRUE, R4e = TRUE, R4z = TRUE, R4kap = TRUE,
              max_score = NA_real_,
              decrement = NA_real_, min_eig_scaled = NA_real_, max_se_link = NA_real_,
              R3c_bound = NA_real_, se_r3c = NULL, r3c_fail = character(0), boundary = "")
  reasons <- character(0)
  if (!length(idx)) {
    out[c("R2a", "R2b", "R3a", "R3b", "R3c")] <- TRUE
  } else if (!is.null(S) && !is.null(H) && all(is.finite(S))) {
    out$max_score <- max(abs(S)) / N
    out$R2a <- out$max_score <= thr$R2a
    negH <- -H
    ch <- if (all(is.finite(negH)) && all(diag(negH) > 0))
      tryCatch(chol(negH), error = function(e) NULL) else NULL
    out$R3a <- !is.null(ch)
    if (out$R3a) {
      Vi <- chol2inv(ch)
      out$decrement <- sum(S * (Vi %*% S))
      out$R2b <- out$decrement <= thr$R2b
      d <- 1 / sqrt(diag(negH))
      out$min_eig_scaled <- min(eigen(negH * outer(d, d), symmetric = TRUE,
                                      only.values = TRUE)$values)
      out$R3b <- out$min_eig_scaled >= thr$R3b
      se <- sqrt(pmax(diag(Vi), 0))
      typ <- lay$type[idx]
      # R3c is a boundary detector for bounded parameters on an unbounded link, so
      # it is not applied to the heckman loading w1:kappa, to the GAS
      # parameters omega and A, or to the coefficients of a covariate copula
      # link (Frank's included), which have no boundary; R1-R3b still detect
      # flat directions in them.
      chk <- typ %in% c("log_sd_b", "log_sigma", "log_alpha", "z_r1", "z_r2") |
        lay$block[idx] %in% c("cop", "gas")
      chk <- chk & !typ %in% c("log_nu_m2", "cop_link", "gas_omega", "gas_A")
      for (a in which(chk & typ == "theta")) {
        th <- unname(par[idx[a]])
        tau <- .mcop_tau(list(family = "frank", rotation = 0, par = th))
        se[a] <- se[a] * abs(.mcop_frank_dtau(th)) / max(1 - tau^2, 1e-300)
      }
      out$se_r3c <- stats::setNames(se[chk], lay$name[idx][chk])
      out$max_se_link <- if (any(chk)) max(se[chk]) else 0
      out$R3c_bound <- if (identical(thr$R3c_form, "scaled")) thr$R3c_scaled / sqrt(N) else
        .mcop_R3c_bound(thr, N)
      if (identical(thr$R3c_form, "scaled")) {
        out$r3c_fail <- names(out$se_r3c)[out$se_r3c * sqrt(N) > thr$R3c_scaled]
      } else out$r3c_fail <- names(out$se_r3c)[out$se_r3c > out$R3c_bound]
      out$R3c <- !length(out$r3c_fail)
    }
  }
  pp <- .dyncop_unpack(par, model)
  fr <- free
  ty <- lay$type
  # R4b, R4c: tau of the serial copula(s)
  if (model$path == "full" && model$family != "independence" &&
      any(lay$block == "cop" & fr & ty != "log_nu_m2")) {
    th <- .dyncop_theta_rows(pp, model)$theta[model$pair]
    th <- range(th)
    tau <- vapply(th, function(v) abs(.mcop_tau(list(family = model$family,
                                                     rotation = model$rotation, par = v))), 0)
    if (any(!is.finite(tau)) || any(tau > thr$R4b)) {
      out$R4 <- FALSE
      reasons <- c(reasons, paste0("|tau| > ", fmt(thr$R4b), " (serial copula)"))
    }
    if (model$link_type == "constant") {
      if (model$family == "clayton" && th[1L] < thr$R4c_clayton) {
        out$R4 <- FALSE
        reasons <- c(reasons, paste0("Clayton theta < ", fmt(thr$R4c_clayton)))
      }
      if (model$family == "gumbel" && th[1L] < thr$R4c_gumbel) {
        out$R4 <- FALSE
        reasons <- c(reasons, paste0("Gumbel theta < ", fmt(thr$R4c_gumbel)))
      }
    }
  }
  if (model$path == "total" && any(ty == "z_r1" & fr) && abs(pp$r1) > thr$R4a) {
    out$R4 <- FALSE
    reasons <- c(reasons, paste0("|r1| > ", fmt(thr$R4a)))
  }
  jn <- which(ty == "log_nu_m2" & fr)
  if (length(jn) && (pp$nu < thr$R4d[1L] || pp$nu > thr$R4d[2L])) {
    out$R4 <- FALSE
    reasons <- c(reasons, "nu outside its range")
  }
  js <- which(ty == "log_sd_b" & fr)
  if (length(js)) {
    sk <- if (model$margin %in% c("gaussian", "tobit")) pp$sigma else 1
    r <- pp$sd_b / sk
    if (r < thr$R4e[1L] || r > thr$R4e[2L]) {
      out$R4e <- FALSE
      out$R4e_low <- r < thr$R4e[1L]
      reasons <- c(reasons, paste0("sd_b/s outside [", fmt(thr$R4e[1L]), ", ",
                                   fmt(thr$R4e[2L]), "]"))
    }
  }
  jg <- which(ty == "log_sigma" & fr)
  if (length(jg)) {
    sy <- stats::sd(model$y)
    if (is.finite(sy) && sy > 0 && pp$sigma / sy < thr$R4f_sigma) {
      out$R4 <- FALSE
      reasons <- c(reasons, "sigma/sd(y) too small")
    }
  }
  ja <- which(ty == "log_alpha" & fr)
  if (length(ja) && (pp$alpha < thr$R4f_alpha[1L] || pp$alpha > thr$R4f_alpha[2L])) {
    out$R4 <- FALSE
    reasons <- c(reasons, "alpha outside its range")
  }
  jd <- which(ty == "log_dcut" & fr)
  if (length(jd) && any(exp(par[jd]) < thr$R4f_gap)) {
    out$R4 <- FALSE
    reasons <- c(reasons, "threshold gap too small")
  }
  jl <- which(startsWith(lay$name, "lag.") & ty == "coef" & fr)
  if (length(jl) && any(abs(par[jl]) > 20)) {
    out$R4 <- FALSE
    reasons <- c(reasons, "|lambda| > 20 (internal scale)")
  }
  # the heckman loading at its bound (the T = 3 ridge)
  if (any(ty == "kappa_h" & fr) && abs(pp$kappa_h) > 0.95 * .dyncop_kappa_max) {
    out$R4kap <- FALSE
    reasons <- c(reasons, paste0("|kappa| > ", 0.95 * .dyncop_kappa_max,
                                 " (heckman loading at its bound)"))
  }
  if (model$gas && any(ty == "gas_atanh_B" & fr) && abs(pp$gas[["B"]]) > 0.995) {
    out$R4 <- FALSE
    reasons <- c(reasons, "|B| > 0.995 (GAS)")
  }
  jz <- which(ty == "z_r2" & fr)
  if (length(jz) && abs(par[jz]) > 15) {
    out$R4z <- FALSE
    out$R4z_low <- par[jz] < -15
    reasons <- c(reasons, "|z_r2| > 15")
  }
  if (!out$R1) reasons <- c("R1: no convergence", reasons)
  if (!out$R2a) reasons <- c(reasons, "R2a: score not small")
  if (out$R3a && !out$R2b) reasons <- c(reasons, "R2b: Newton decrement")
  if (!out$R3a) reasons <- c(reasons, "R3a: Hessian not negative definite")
  if (out$R3a && !out$R3b) reasons <- c(reasons, "R3b: near-singular scaled Hessian")
  if (out$R3a && !out$R3c)
    reasons <- c(reasons, paste0("R3c: link-scale SE > ", fmt(out$R3c_bound), " (",
                                 paste(out$r3c_fail, collapse = ", "), ")"))
  out$R2 <- out$R2a && (out$R2b || !out$R3a)
  out$R3 <- out$R3a && out$R3b && out$R3c
  out$R4all <- out$R4 && out$R4e && out$R4z && out$R4kap
  out$regular <- out$R1 && out$R2 && out$R3 && out$R4all
  out$boundary <- paste(unique(reasons), collapse = "; ")
  out
}

# Is the run irregular only through the coordinate `nm` (log_sd_b or
# cop:z_r2)? (The second trigger of the boundary refit, with Model C's coordinates.)
.dyncop_irregular_only <- function(reg, nm) {
  if (isTRUE(reg$regular)) return(FALSE)
  if (!(reg$R1 && reg$R2 && reg$R3a && reg$R3b && reg$R4)) return(FALSE)
  c3 <- reg$R3c || all(reg$r3c_fail == nm)
  e <- if (nm == "log_sd_b") reg$R4e || isTRUE(reg$R4e_low) else reg$R4e
  z <- if (nm == "cop:z_r2") reg$R4z || isTRUE(reg$R4z_low) else reg$R4z
  c3 && e && z && isTRUE(reg$R4kap)
}

# Under heckman (the pattern of Model B's weak-random-effect rule), is the run
# irregular only through the flat directions log_sd_b and w1:kappa? Failures
# of R1, R2, R3a and R3b are attributed to them when R3c, R4e (lower end) or
# the kappa bound point at them; every other R4 item must hold.
.dyncop_irregular_heckman <- function(reg) {
  if (isTRUE(reg$regular)) return(FALSE)
  if (!isTRUE(reg$R4) || !isTRUE(reg$R4z)) return(FALSE)
  if (!isTRUE(reg$R4e) && !isTRUE(reg$R4e_low)) return(FALSE)
  if (isTRUE(reg$R3a) && !isTRUE(reg$R3c) && !all(reg$r3c_fail == "log_sd_b")) return(FALSE)
  if (isTRUE(reg$R1 && reg$R2 && reg$R3a && reg$R3b)) return(TRUE)
  isTRUE(reg$R4e_low) || !isTRUE(reg$R4kap) ||
    (isTRUE(reg$R3a) && !isTRUE(reg$R3c) && all(reg$r3c_fail == "log_sd_b"))
}

.dyncop_run_row <- function(run, reg, stage) {
  data.frame(stage = stage, run = run$label, loglik = run$loglik,
             optimizer = run$optimizer, code = run$code, iterations = run$iterations,
             seconds = round(run$seconds, 3), outer = run$outer,
             max_score = reg$max_score, decrement = reg$decrement,
             min_eig_scaled = reg$min_eig_scaled, max_se_link = reg$max_se_link,
             R3c_bound = reg$R3c_bound, R1 = reg$R1, R2 = reg$R2, R3 = reg$R3,
             R4 = reg$R4all, boundary = reg$boundary, regular = reg$regular,
             stringsAsFactors = FALSE)
}
