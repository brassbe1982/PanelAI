# ---------------------------------------------------------------------------
# Model B estimator: evaluation, optimiser plan with the outer adaptation
# loop, Newton polish, Hessian, and the regular-maximum rule. All
# quantities are on the internal scale (link scale with scaled regressors).
# ---------------------------------------------------------------------------

# Value, analytic gradient and entity scores at the full parameter vector
# with the adaptation frozen at `adapt` (NULL: non-adaptive or re = "none").
.mcop_eval <- function(par, model, adapt, gradient = TRUE, nq = model$nq,
                       pivot_rule = model$pivot_rule) {
  ll <- .mcop_loglik(par, model, nq = nq, adaptive = isTRUE(model$adaptive),
                     adapt = adapt, pivot_rule = pivot_rule, gradient = gradient)
  list(value = sum(ll), ll_i = as.vector(ll), grad = attr(ll, "gradient"),
       scores = attr(ll, "scores"), n_floor = attr(ll, "n_floor"))
}

.mcop_uses_adapt <- function(model) isTRUE(model$adaptive) && model$re != "none"

.mcop_get_adapt <- function(par, model) {
  if (!.mcop_uses_adapt(model)) return(NULL)
  .mcop_adapt(par, model)
}

# Hessian of the log-likelihood in the free coordinates `idx`: central
# differences of the analytic gradient, step 1e-5 max(1, |psi_j|),
# symmetrised.
# `cols` (a subset of idx) returns only those columns (length(idx) x
# length(cols)), not symmetrised.
.mcop_hessian <- function(par, model, adapt, idx, cols = NULL) {
  p <- length(idx)
  if (!is.null(cols)) {
    H <- matrix(0, p, length(cols))
    for (a in seq_along(cols)) {
      j <- cols[a]
      h <- 1e-5 * max(1, abs(par[j]))
      pp <- par
      pp[j] <- par[j] + h
      gp <- .mcop_eval(pp, model, adapt)$grad[idx]
      pp[j] <- par[j] - h
      gm <- .mcop_eval(pp, model, adapt)$grad[idx]
      H[, a] <- (gp - gm) / (2 * h)
    }
    return(H)
  }
  H <- matrix(0, p, p)
  for (a in seq_len(p)) {
    j <- idx[a]
    h <- 1e-5 * max(1, abs(par[j]))
    pp <- par
    pp[j] <- par[j] + h
    gp <- .mcop_eval(pp, model, adapt)$grad[idx]
    pp[j] <- par[j] - h
    gm <- .mcop_eval(pp, model, adapt)$grad[idx]
    H[, a] <- (gp - gm) / (2 * h)
  }
  (H + t(H)) / 2
}

.mcop_safe_eval <- function(par, model, adapt) {
  r <- tryCatch(suppressWarnings(.mcop_eval(par, model, adapt)), error = function(e) NULL)
  if (is.null(r) || !is.finite(r$value) || any(!is.finite(r$grad))) return(NULL)
  r
}

# Newton polish with the adaptation frozen. H is
# recomputed whenever the point has moved by more than `reuse` since the last
# computation. The polish stops when R2 holds, with the thresholds R2a and
# R2b of the regular-maximum rule (control$regular). Returns the point, its
# evaluation, the Hessian and flags.
.mcop_newton <- function(psi, ev, model, adapt, idx, N, maxit = 5L, H = NULL,
                         Hpar = NULL, reuse = 1e-6, R2a = .mcop_regular_default$R2a,
                         R2b = .mcop_regular_default$R2b) {
  aborted <- FALSE
  converged <- FALSE
  recomputed <- FALSE
  ncall <- 0L
  for (it in 0:maxit) {
    if (is.null(H) || is.null(Hpar) || max(abs(Hpar - psi[idx])) > reuse) {
      H <- .mcop_hessian(psi, model, adapt, idx)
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
    if (max(abs(S)) / N <= R2a && dec <= R2b) {
      converged <- TRUE
      # One more Newton step (Hessian reused, one gradient
      # call) when the decrement is above 1e-10; it costs little and brings
      # the estimate to about 1e-6 of the maximum instead of 1e-3 standard
      # errors (the R2 thresholds of the rule are unchanged).
      if (dec > 1e-10) {
        p2 <- psi
        p2[idx] <- psi[idx] + step
        ev2 <- .mcop_safe_eval(p2, model, adapt)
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
      ev2 <- .mcop_safe_eval(p2, model, adapt)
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
  list(psi = psi, ev = ev, H = H, Hpar = Hpar, aborted = aborted,
       converged = converged, ncall = ncall, recomputed = recomputed)
}

# One optimisation run (with the outer adaptation loop).
# start: full internal parameter vector; free: logical mask.
# The first outer iteration runs BFGS (nlminb as the
# fallback) from the start; later outer iterations, where the nodes move
# little, replace the BFGS re-run by the Newton polish (it
# converges in one or two steps there), and the polish is part of every
# outer iteration. The stopping rule of the outer loop is unchanged.
.mcop_run <- function(model, start, free, control, label = "") {
  t0 <- proc.time()[[3L]]
  N <- model$N
  idx <- which(free)
  psi <- start
  ada <- .mcop_uses_adapt(model)
  adapt <- if (ada) .mcop_get_adapt(psi, model) else NULL
  ncall <- 0L
  optimizer <- "optim"
  code <- 0L
  outer_ok <- !ada
  aborted <- FALSE
  H <- NULL
  Hpar <- NULL
  H_current <- FALSE   # H computed with the current adaptation
  ev <- .mcop_safe_eval(psi, model, adapt)
  ncall <- ncall + 1L
  fail <- function(msg) {
    list(par = psi, loglik = -Inf, ll_i = NULL, scores = NULL, grad = NULL, H = NULL,
         adapt = adapt, optimizer = optimizer, code = 99L, iterations = ncall,
         seconds = proc.time()[[3L]] - t0, outer = 0L, outer_ok = FALSE,
         aborted = TRUE, message = msg, label = label, free = free)
  }
  if (is.null(ev)) return(fail("the log-likelihood cannot be evaluated at the start"))
  thr <- .mcop_regular_control(control$regular, model$K)
  if (!length(idx)) {
    return(list(par = psi, loglik = ev$value, ll_i = ev$ll_i, scores = ev$scores,
                grad = ev$grad, H = matrix(0, 0L, 0L), adapt = adapt,
                optimizer = "none", code = 0L, iterations = 1L,
                seconds = proc.time()[[3L]] - t0, outer = 0L, outer_ok = TRUE,
                aborted = FALSE, message = "", label = label, free = free,
                n_floor = ev$n_floor))
  }
  n_outer <- 0L
  for (outer in seq_len(if (ada) control$outer_max else 1L)) {
    n_outer <- outer
    psi_prev <- psi
    if (outer == 1L) {
      cache <- new.env(parent = emptyenv())
      f_eval <- function(x) {
        if (!is.null(cache$x) && identical(x, cache$x)) return(cache$r)
        p <- psi
        p[idx] <- x
        r <- .mcop_safe_eval(p, model, adapt)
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
      # fnscale = N makes the first BFGS step of order one
      # in the link-scale parameters (with the identity as the initial
      # inverse Hessian the step is the raw gradient, of order N); without
      # it the line search visits absurd points, where some margins
      # (negative binomial with a huge alpha) are very slow to evaluate.
      # reltol is relative, so the stopping rule is unchanged.
      opt <- tryCatch(stats::optim(psi[idx], fn, gr, method = "BFGS",
                                   control = list(maxit = control$maxit,
                                                  reltol = control$reltol,
                                                  fnscale = N)),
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
      ev <- .mcop_safe_eval(psi, model, adapt)
      ncall <- ncall + 1L
      if (is.null(ev)) return(fail("the log-likelihood cannot be evaluated at the optimum"))
    }
    nt <- .mcop_newton(psi, ev, model, adapt, idx, N, maxit = control$polish_max,
                       H = H, Hpar = Hpar, R2a = thr$R2a, R2b = thr$R2b)
    ncall <- ncall + nt$ncall
    psi <- nt$psi
    ev <- nt$ev
    H <- nt$H
    Hpar <- nt$Hpar
    if (isTRUE(nt$recomputed)) H_current <- TRUE
    aborted <- nt$aborted
    if (aborted && outer > 1L) break
    if (!ada) break
    adapt_new <- .mcop_get_adapt(psi, model)
    ev_new <- .mcop_safe_eval(psi, model, adapt_new)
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
  # final Hessian at the final point and with the final adaptation (the
  # adaptation is refreshed after the last polish, so the Hessian
  # of the polish used the previous nodes; fit$hessian, V_H and R3 now use the
  # nodes of the reported log-likelihood)
  if (is.null(H) || !H_current || (!is.null(Hpar) && max(abs(Hpar - psi[idx])) > 1e-6)) {
    H <- .mcop_hessian(psi, model, adapt, idx)
    ncall <- ncall + 2L * length(idx)
  }
  list(par = psi, loglik = ev$value, ll_i = ev$ll_i, scores = ev$scores, grad = ev$grad,
       H = H, adapt = adapt, optimizer = optimizer, code = code, iterations = ncall,
       seconds = proc.time()[[3L]] - t0, outer = n_outer, outer_ok = outer_ok,
       aborted = aborted, message = "", label = label, free = free,
       n_floor = ev$n_floor)
}

# ---- the regular-maximum rule -------------------------------------------------
# par: full internal vector; S: gradient in the free coordinates; H: Hessian
# of the log-likelihood in the free coordinates; free: mask. R1 is passed in.
# thr: thresholds (control$regular, from .mcop_regular_control()).
# Fixed parameters are exempt from R3c and R4.
# With thr$R3c_form = "scaled", R3c bounds SE * sqrt(N)
# by thr$R3c_scaled instead of SE by thr$R3c (see .mcop_regular_default).
# The absolute bound is .mcop_R3c_bound(thr, N)
# (R3c * max(1, sqrt(R3c_Nref / N)) in the joint stage), nu is exempt and a
# Frank theta is measured on the atanh(tau) scale.
# fit$runs$max_se_link is the unscaled SE in both forms (for a Frank theta,
# on the atanh(tau) scale); out$se_r3c holds the SE of every checked
# coordinate and out$R3c_bound the bound used.
.mcop_regular <- function(par, S, H, model, free = rep(TRUE, length(par)),
                          N = model$N, R1 = TRUE, ysd = NULL,
                          thr = .mcop_regular_default) {
  fmt <- function(x) format(x, digits = 6)
  lay <- model$layout
  idx <- which(free)
  out <- list(R1 = isTRUE(R1), R2a = FALSE, R2b = FALSE, R3a = FALSE, R3b = FALSE,
              R3c = FALSE, R4a = TRUE, R4b = TRUE, R4c = TRUE, R4d = TRUE, R4e = TRUE,
              R4f = TRUE, max_score = NA_real_, decrement = NA_real_,
              min_eig_scaled = NA_real_, max_se_link = NA_real_, R3c_bound = NA_real_,
              se_r3c = NULL, boundary = "")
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
      # nu is exempt; a Frank theta is measured
      # on the atanh(tau) scale (see .mcop_regular_default)
      typ <- lay$type[idx]
      chk <- (typ %in% c("log_sd_b", "log_sigma", "log_alpha", "re_z") |
                lay$block[idx] == "cop") & typ != "log_nu_m2"
      for (a in which(chk & typ == "theta")) {
        fam <- .mcop_pair_family(model, lay$pair[idx[a]])
        if (fam$family != "frank") next
        th <- unname(par[idx[a]])
        tau <- .mcop_tau(list(family = "frank", rotation = 0, par = th))
        se[a] <- se[a] * abs(.mcop_frank_dtau(th)) / max(1 - tau^2, 1e-300)
      }
      out$se_r3c <- stats::setNames(se[chk], lay$name[idx][chk])
      out$max_se_link <- if (any(chk)) max(se[chk]) else 0
      out$R3c_bound <- if (identical(thr$R3c_form, "scaled")) thr$R3c_scaled / sqrt(N) else
        .mcop_R3c_bound(thr, N)
      out$R3c <- if (identical(thr$R3c_form, "scaled"))
        out$max_se_link * sqrt(N) <= thr$R3c_scaled else out$max_se_link <= out$R3c_bound
    }
  }
  # R4 on the free parameters only
  nat <- .mcop_natural(par, model)
  natu <- unname(nat)
  fr <- free
  pp <- .mcop_unpack(par, model)
  jr <- which(lay$type == "re_z" & fr)
  if (length(jr)) {
    rr <- abs(natu[jr])
    if (model$K == 3L && any(lay$type == "re_z")) {
      Rb <- stats::cov2cor(pp$Sigma_b + diag(1e-300, model$K))
      rr <- c(rr, abs(Rb[upper.tri(Rb)]))
    }
    if (any(rr > thr$R4a)) {
      out$R4a <- FALSE
      reasons <- c(reasons, "RE correlation at the boundary")
    }
  }
  for (j in which(lay$block == "cop" & fr & lay$type != "log_nu_m2")) {
    fam <- .mcop_pair_family(model, lay$pair[j])
    cp <- list(family = fam$family, rotation = fam$rotation, par = natu[j])
    tau <- abs(.mcop_tau(cp))
    if (!is.finite(tau) || tau > thr$R4b) {
      out$R4b <- FALSE
      reasons <- c(reasons, paste0("|tau| > ", fmt(thr$R4b), " (", lay$name[j], ")"))
    }
    if (fam$family == "clayton" && natu[j] < thr$R4c_clayton) {
      out$R4c <- FALSE
      reasons <- c(reasons, paste0("Clayton theta < ", fmt(thr$R4c_clayton), " (",
                                   lay$name[j], ")"))
    }
    if (fam$family == "gumbel" && natu[j] < thr$R4c_gumbel) {
      out$R4c <- FALSE
      reasons <- c(reasons, paste0("Gumbel theta < ", fmt(thr$R4c_gumbel), " (",
                                   lay$name[j], ")"))
    }
  }
  jn <- which(lay$type == "log_nu_m2" & fr)
  if (length(jn) && (natu[jn] < thr$R4d[1L] || natu[jn] > thr$R4d[2L])) {
    out$R4d <- FALSE
    reasons <- c(reasons, paste0("nu outside [", fmt(thr$R4d[1L]), ", ", fmt(thr$R4d[2L]), "]"))
  }
  for (k in seq_len(model$K)) {
    js <- which(lay$k == k & lay$type == "log_sd_b" & fr)
    if (length(js)) {
      sk <- if (model$margins[k] %in% c("gaussian", "tobit")) pp$sigma[k] else 1
      r <- natu[js] / sk
      if (r < thr$R4e[1L] || r > thr$R4e[2L]) {
        out$R4e <- FALSE
        reasons <- c(reasons, paste0("sd_b/s outside [", fmt(thr$R4e[1L]), ", ",
                                     fmt(thr$R4e[2L]), "] (", lay$name[js], ")"))
      }
    }
    jg <- which(lay$k == k & lay$type == "log_sigma" & fr)
    if (length(jg)) {
      sy <- if (!is.null(ysd)) ysd[k] else stats::sd(model$Y[, k])
      if (is.finite(sy) && sy > 0 && natu[jg] / sy < thr$R4f_sigma) {
        out$R4f <- FALSE
        reasons <- c(reasons, paste0("sigma/sd(y) < ", fmt(thr$R4f_sigma), " (",
                                     lay$name[jg], ")"))
      }
    }
    ja <- which(lay$k == k & lay$type == "log_alpha" & fr)
    if (length(ja) && (natu[ja] < thr$R4f_alpha[1L] || natu[ja] > thr$R4f_alpha[2L])) {
      out$R4f <- FALSE
      reasons <- c(reasons, paste0("alpha outside [", fmt(thr$R4f_alpha[1L]), ", ",
                                   fmt(thr$R4f_alpha[2L]), "] (", lay$name[ja], ")"))
    }
    jd <- which(lay$k == k & lay$type == "log_dcut" & fr)
    if (length(jd) && any(exp(unname(par[jd])) < thr$R4f_gap)) {
      out$R4f <- FALSE
      reasons <- c(reasons, paste0("threshold gap < ", fmt(thr$R4f_gap), " (outcome ", k, ")"))
    }
  }
  if (!out$R1) reasons <- c("R1: no convergence", reasons)
  if (!out$R2a) reasons <- c(reasons, "R2a: score not small")
  if (out$R3a && !out$R2b) reasons <- c(reasons, "R2b: Newton decrement")
  if (!out$R3a) reasons <- c(reasons, "R3a: Hessian not negative definite")
  if (out$R3a && !out$R3b) reasons <- c(reasons, "R3b: near-singular scaled Hessian")
  if (out$R3a && !out$R3c)
    reasons <- c(reasons, if (identical(thr$R3c_form, "scaled"))
      paste0("R3c: link-scale SE x sqrt(N) > ", fmt(thr$R3c_scaled)) else
        paste0("R3c: link-scale SE > ", fmt(out$R3c_bound)))
  out$R2 <- out$R2a && (out$R2b || !out$R3a)
  out$R3 <- out$R3a && out$R3b && out$R3c
  out$R4 <- out$R4a && out$R4b && out$R4c && out$R4d && out$R4e && out$R4f
  out$regular <- out$R1 && out$R2 && out$R3 && out$R4
  out$boundary <- paste(unique(reasons), collapse = "; ")
  out
}

# Family and rotation of the pair copula of layout pair `pair`.
.mcop_pair_family <- function(model, pair) {
  if (model$K == 2L) return(model$copula[c("family", "rotation")])
  model$copula[[pair]][c("family", "rotation")]
}

# One row of fit$runs.
.mcop_run_row <- function(run, reg, stage, k = NA_integer_) {
  data.frame(stage = stage, outcome = k, run = run$label, loglik = run$loglik,
             optimizer = run$optimizer, code = run$code, iterations = run$iterations,
             seconds = round(run$seconds, 3), outer = run$outer,
             max_score = reg$max_score, decrement = reg$decrement,
             min_eig_scaled = reg$min_eig_scaled, max_se_link = reg$max_se_link,
             R3c_bound = if (is.null(reg$R3c_bound)) NA_real_ else reg$R3c_bound,
             R1 = reg$R1, R2 = reg$R2, R3 = reg$R3, R4 = reg$R4,
             boundary = reg$boundary, regular = reg$regular,
             stringsAsFactors = FALSE)
}

# Selection among runs. runs: list of run results with $reg.
# Returns the index of the reported run, warnings and flags.
.mcop_select <- function(runs, stage_label, free_names) {
  ll <- vapply(runs, function(r) r$loglik, 0)
  reg <- vapply(runs, function(r) isTRUE(r$reg$regular), NA)
  warn <- character(0)
  flags <- list(no_regular = FALSE, top_irregular = FALSE, multiple_maxima = FALSE)
  if (!any(reg)) {
    best <- which.max(ll)
    flags$no_regular <- TRUE
    warn <- c(warn, paste0(stage_label, ": no regular maximum found",
                           if (nzchar(runs[[best]]$reg$boundary))
                             paste0(" (", runs[[best]]$reg$boundary, ")"), "."))
  } else {
    cand <- which(reg)
    best <- cand[which.max(ll[cand])]
    top <- which.max(ll)
    if (!reg[top] && ll[top] - ll[best] > 1e-3) {
      flags$top_irregular <- TRUE
      warn <- c(warn, paste0(stage_label, ": the run with the highest log-likelihood ",
                             "is irregular (", runs[[top]]$reg$boundary, ")."))
    }
    for (j in setdiff(cand, best)) {
      if (abs(ll[j] - ll[best]) < 1e-4) {
        # no free parameters (step 2 of an independence copula with diagonal
        # random effects): the runs coincide
        dj <- abs(runs[[j]]$par[runs[[j]]$free] - runs[[best]]$par[runs[[best]]$free])
        if (length(dj) && max(dj) > 1e-2) {
          flags$multiple_maxima <- TRUE
          warn <- c(warn, paste0(stage_label, ": several regular maxima with the same ",
                                 "log-likelihood."))
          break
        }
      }
    }
  }
  flags$n_best_repeat <- sum(is.finite(ll) & abs(ll - ll[best]) < 1e-4)
  list(best = best, warnings = unique(warn), flags = flags)
}
