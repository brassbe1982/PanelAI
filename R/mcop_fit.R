# ---------------------------------------------------------------------------
# Model B estimator: panel_mcopula(), the registry fitter
# fit_mcopula(), IFM with the Godambe variance, full ML with multistart and
# the regular-maximum rule, variances, quadrature checks and timing.
# ---------------------------------------------------------------------------

.mcop_control_default <- list(maxit = 500L, reltol = 1e-10, outer_max = 10L,
                              polish_max = 5L, check_gradient = FALSE,
                              force_vcov = FALSE, allow_nonadaptive = FALSE,
                              allow_slow_ml = FALSE, allow_recursive = FALSE,
                              quad_check = TRUE,
                              tol_abs = 1e-2, tol_per_entity = 1e-4,
                              tol_delta_pivot = 1e-4, kendall_max = 2000L,
                              trace = FALSE, threads = NULL, regular = list())

# Thresholds of the regular-maximum rule (control$regular). The Newton
# polish stops on R2a and R2b.
# R3c may also be applied to the
# per-entity scale, SE * sqrt(N) <= R3c_scaled (R3c_form = "scaled"; default
# 30, which equals the absolute bound 3 at N = 100). Reason: link-scale
# standard errors shrink like 1/sqrt(N T), so an absolute bound
# is weaker the larger the panel (in a pilot study interior fits had SEs of
# 0.07-0.31 at N = 500, boundary fits from 0.5 upwards). The absolute form
# is the default.
#
# Defaults of R2a, R2b, R3b and R3c: the values calibrated by a Monte Carlo
# study (5992 units, 54800 optimisation runs). Each is the strictest value
# that keeps >= 99% of good runs
# (converged to the best log-likelihood of their group) in every N stratum,
# separately for the margin stage (one-outcome models, K = 1) and the joint
# stage (dependence step of IFM and full ML, K >= 2):
#   margin: R2a 1e-6, R2b 1e-10, R3b 1e-8, R3c 10;
#   joint:  R2a 3.2e-7, R2b 1e-10, R3b 1e-8, R3c 1 (R3c = 1 flags 72% of
#           boundary runs against 34% at the earlier value 3, and passes 98.4% of
#           good runs).
# The earlier values were R2a 1e-5, R2b 1e-6, R3b 1e-6, R3c 3 for both stages.
# Values given in control$regular override both stages.
#
# Refinements of R3c. The joint-stage R3c = 1 above was
# calibrated on N >= 200 with Gaussian and probit margins only, and it is an
# absolute bound on link-scale standard errors, which shrink like 1/sqrt(N).
# (a) Small panels: with R3c_smallN = TRUE (joint-stage default) the bound
#     is R3c * max(1, sqrt(R3c_Nref / N)), R3c_Nref = 200, i.e.
#     SE * sqrt(N) <= R3c * sqrt(R3c_Nref) below N = 200 (the scaled form
#     with its constant fixed by the calibrated value at N = 200). With the
#     calibrated R3c = 1 this is max(1, sqrt(200 / N)), so nothing changes
#     for N >= 200. The product form (rather than max(R3c, sqrt(200 / N)))
#     keeps "nothing changes for N >= R3c_Nref" for every user value of R3c
#     and scales a user bound with N in the same way. The margin stage keeps
#     its bound 10 (R3c_smallN = FALSE there); no problem was found in
#     that stage. Not applied with R3c_form = "scaled", which already scales.
# (b) The t-copula degrees of freedom (cop:log_nu_m2) are exempt from R3c:
#     nu is outside Wald inference (profile likelihood only),
#     and R4d (2.1 <= nu <= 100) still guards its range.
# (c) Frank copulas: theta has the identity link and no boundary for R3c to
#     detect, so its R3c standard error is taken on the atanh(tau(theta))
#     scale by the delta method, SE * |dtau/dtheta| / (1 - tau^2) (see
#     .mcop_frank_dtau()). This scale is well defined near tau = 0 (the
#     derivative of tau is 1/9 at theta = 0), so no exemption is needed, and
#     it gives Frank the boundary semantics of the other families (the SE
#     grows as |tau| -> 1, the domain of R4b).
.mcop_regular_default <- list(R2a = 3.162278e-7, R2b = 1e-10, R3b = 1e-8, R3c = 1,
                              R3c_form = "absolute", R3c_scaled = 30,
                              R3c_smallN = TRUE, R3c_Nref = 200,
                              R4a = 0.995, R4b = 0.90, R4c_clayton = 0.01,
                              R4c_gumbel = 1.01, R4d = c(2.1, 100),
                              R4e = c(0.02, 1e3), R4f_sigma = 1e-4,
                              R4f_alpha = c(1e-4, 1e3), R4f_gap = 1e-6)
.mcop_regular_margin <- list(R2a = 1e-6, R2b = 1e-10, R3b = 1e-8, R3c = 10,
                             R3c_smallN = FALSE)

# The R3c bound of a run with N entities: absolute form.
.mcop_R3c_bound <- function(thr, N) {
  if (isTRUE(thr$R3c_smallN) && is.finite(N) && N < thr$R3c_Nref)
    thr$R3c * sqrt(thr$R3c_Nref / N) else thr$R3c
}

# d tau / d theta of the Frank copula (R3c on the atanh(tau) scale): series below
# |theta| = 0.01 (tau = theta/9 - theta^3/900 + theta^5/52920 - ...),
# closed form above, tau' = 4 (1 - D1) / theta^2 + 4 D1' / theta with
# D1' = 1 / (exp(theta) - 1) - D1 / theta (D1 the Debye function).
.mcop_frank_dtau <- function(th) {
  if (!is.finite(th)) return(0)
  if (abs(th) < 1e-2) return(1 / 9 - th^2 / 300 + th^4 * 5 / 52920)
  D1 <- .mcop_debye1(th)
  dD1 <- 1 / expm1(th) - D1 / th
  4 * (1 - D1) / th^2 + 4 * dD1 / th
}

# Validate control$regular and fill in the defaults (NULL gives the defaults).
# K = 1 (margin stage) uses the margin-stage defaults.
.mcop_regular_control <- function(regular = NULL, K = 2L) {
  if (is.null(regular)) regular <- list()
  if (!is.list(regular) || (length(regular) && is.null(names(regular))))
    stop("`control$regular` must be a named list.", call. = FALSE)
  bad <- setdiff(names(regular), names(.mcop_regular_default))
  if (length(bad) || any(names(regular) == ""))
    stop("Unknown `control$regular` entries: ", paste(bad, collapse = ", "),
         ". Available: ", paste(names(.mcop_regular_default), collapse = ", "), ".",
         call. = FALSE)
  out <- .mcop_regular_default
  if (identical(as.integer(K), 1L)) out[names(.mcop_regular_margin)] <- .mcop_regular_margin
  out[names(regular)] <- regular
  num <- function(nm, len = 1L, lo = 0, hi = Inf) {
    v <- out[[nm]]
    if (!is.numeric(v) || length(v) != len || anyNA(v) || any(v < lo) || any(v > hi) ||
        (len == 2L && v[1L] >= v[2L]))
      stop("`control$regular$", nm, "` must be ",
           if (len == 2L) "an increasing pair of numbers" else "a number",
           " in [", lo, ", ", hi, "].", call. = FALSE)
    out[[nm]] <<- as.numeric(v)
  }
  for (nm in c("R2a", "R2b", "R3b", "R3c", "R3c_scaled", "R4c_clayton", "R4f_sigma",
               "R4f_gap")) num(nm)
  num("R4a", hi = 1)
  num("R4b", hi = 1)
  num("R4c_gumbel", lo = 1)
  num("R4d", 2L, lo = 2)
  for (nm in c("R4e", "R4f_alpha")) num(nm, 2L)
  if (!is.character(out$R3c_form) || length(out$R3c_form) != 1L ||
      !out$R3c_form %in% c("absolute", "scaled"))
    stop("`control$regular$R3c_form` must be \"absolute\" or \"scaled\".", call. = FALSE)
  if (!is.logical(out$R3c_smallN) || length(out$R3c_smallN) != 1L || is.na(out$R3c_smallN))
    stop("`control$regular$R3c_smallN` must be TRUE or FALSE.", call. = FALSE)
  num("R3c_Nref", lo = 1)
  out
}

# `tol_delta_loglik` (the name used in earlier versions) is an alias of
# `tol_abs`; both are kept in the result.
.mcop_control <- function(control) {
  if (!is.list(control)) stop("`control` must be a list.", call. = FALSE)
  bad <- setdiff(names(control), c(names(.mcop_control_default), "tol_delta_loglik"))
  if (length(bad))
    stop("Unknown `control` entries: ", paste(bad, collapse = ", "), ". Available: ",
         paste(c(names(.mcop_control_default), "tol_delta_loglik"), collapse = ", "), ".",
         call. = FALSE)
  if (!is.null(control$tol_delta_loglik)) {
    if (!is.null(control$tol_abs) && !identical(control$tol_abs, control$tol_delta_loglik))
      stop("`control$tol_delta_loglik` is an alias of `control$tol_abs`; give one of them.",
           call. = FALSE)
    control$tol_abs <- control$tol_delta_loglik
  }
  out <- .mcop_control_default
  out[names(control)] <- control
  for (nm in c("tol_abs", "tol_per_entity"))
    if (!is.numeric(out[[nm]]) || length(out[[nm]]) != 1L || is.na(out[[nm]]) || out[[nm]] < 0)
      stop("`control$", nm, "` must be a non-negative number.", call. = FALSE)
  out$tol_delta_loglik <- out$tol_abs
  out$threads <- .mcop_threads(out$threads)
  # control$regular keeps the user's own (validated) entries, so that the
  # stage-specific defaults apply to everything not given;
  # regular_used records the thresholds of each stage.
  user <- if (is.null(out$regular)) list() else out$regular
  .mcop_regular_control(user)
  out$regular <- if (length(user)) .mcop_regular_control(user)[names(user)] else list()
  out$regular_used <- list(margin = .mcop_regular_control(out$regular, 1L),
                           joint = .mcop_regular_control(out$regular, 2L))
  out
}

# Models B and D warn when
# period contributions are at the floor at the estimate, as Model C does.
# The count is that of the compiled likelihood
# (src/loglik.cpp): floored pieces at nodes that carry more than 1e-12 of the
# quadrature sum of their entity. The
# number is a count of values at nodes, not of periods. One period of one
# entity that is at the floor where the mass of the entity is counts once
# for each node with weight (49 for two outcomes at the default nq = 7), and
# the message says so.
.mcop_floor_warning <- function(n_floor) {
  if (!isTRUE(n_floor > 0)) return(character(0))
  sprintf(paste0("%d value(s) of period contributions at quadrature nodes are at the floor ",
                 "1e-300 at the estimate (a period at the floor counts once for each node of ",
                 "its entity that carries weight; once without random effects): the ",
                 "log-likelihood is inaccurate there (fit$quad$n_floor)."), as.integer(n_floor))
}

.mcop_rule7 <- paste0("Model B needs at least two periods for some entities to separate ",
                      "the random-effect covariance from the period copula ",
                      "(with one period they are not identified separately). Fit a ",
                      "cross-sectional copula model, or set `re = \"none\"`.")

# Timing targets (seconds per value-and-gradient call at the
# reference size N = 1000, T = 3, nq = 5) for K = 3 with a discrete pivot.
.mcop_target_dpivot <- 90

# The factor-2 rule for a discrete-type pivot: the measured time
# of one value-and-gradient call is projected to the reference size
# (N = 1000, T = 3, nq = 5; the cost is of order n nq^2 with the shared
# pivot integral) and compared with the target; full ML stops if
# the target is missed by more than a factor of 2.
# The target is stated for one
# thread, so the rule uses `call_seconds_1thread`, a second (warm) call timed
# with one thread; `call_seconds` is the first call with the thread count of
# the fit (`threads`), which gives the projected run time. Both are stored in
# fit$timing (call_seconds, call_seconds_1thread, threads).
.mcop_factor2 <- function(call_seconds, adapt_seconds, n, nq, method, ndep, nml,
                          allow = FALSE, threads = 1L, call_seconds_1thread = call_seconds) {
  tnorm <- call_seconds_1thread * (3000 / n) * (25 / nq^2)
  ml <- method == "ml"
  proj <- call_seconds * (40 * ndep + if (ml) 150 * nml else 0) +
    adapt_seconds * 10 * (ndep + if (ml) nml else 0)
  msg <- sprintf(paste0("Discrete-type pivot: one likelihood call with gradient takes ",
                        "%.2f s with one thread (%.0f s projected to N = 1000, T = 3, ",
                        "nq = 5; target %d s) and %.2f s with %d thread%s; projected run ",
                        "time about %.1f min."),
                 call_seconds_1thread, tnorm, .mcop_target_dpivot, call_seconds,
                 as.integer(threads), if (threads == 1L) "" else "s", proj / 60)
  st <- ml && tnorm > 2 * .mcop_target_dpivot && !allow
  list(projected = tnorm, run_seconds = proj, message = msg, stop = st,
       stop_message = sprintf(paste0(
         "Full ML is disabled for a discrete-type pivot on this machine: one likelihood ",
         "call with one thread, projected to N = 1000, T = 3, nq = 5, takes %.0f s, more ",
         "than twice the ",
         "target of %d s. Use method = \"ifm\", or control$allow_slow_ml = TRUE."),
         tnorm, .mcop_target_dpivot))
}

# Does the model have rows with a pivot integral?
.mcop_has_pivot_rows <- function(model) {
  if (model$K == 3L) return(model$margins[model$pivot] != "gaussian" &&
                              model$copula$type != "independence")
  if (model$K == 2L && model$copula$family == "t")
    return(all(model$margins != "gaussian"))
  FALSE
}

.mcop_discrete_pivot <- function(model) {
  model$K == 3L && model$margins[model$pivot] != "gaussian"
}

# R1 of a run.
.mcop_R1 <- function(run) run$code == 0L && isTRUE(run$outer_ok) && !isTRUE(run$aborted)

.mcop_reg_of <- function(run, model, free, control = NULL) {
  idx <- which(free)
  S <- if (is.null(run$grad)) NULL else run$grad[idx]
  .mcop_regular(run$par, S, run$H, model, free, R1 = .mcop_R1(run),
                thr = .mcop_regular_control(control$regular, model$K))
}

# Run-time gradient check (control$check_gradient).
.mcop_check_gradient <- function(par, model, free) {
  adapt <- .mcop_get_adapt(par, model)
  ev <- .mcop_eval(par, model, adapt)
  f <- function(p) {
    q <- par
    q[free] <- p
    .mcop_eval(q, model, adapt, gradient = FALSE)$value
  }
  num <- if (requireNamespace("numDeriv", quietly = TRUE))
    numDeriv::grad(f, par[free]) else vapply(which(free), function(j) {
      h <- 1e-5 * max(1, abs(par[j]))
      q1 <- par; q1[j] <- par[j] + h
      q2 <- par; q2[j] <- par[j] - h
      (.mcop_eval(q1, model, adapt, gradient = FALSE)$value -
         .mcop_eval(q2, model, adapt, gradient = FALSE)$value) / (2 * h)
    }, 0)
  ana <- ev$grad[free]
  err <- max(abs(ana - num) / pmax(1, abs(ana)))
  tol <- if (.mcop_discrete_pivot(model) || any(model$layout$type[free] == "log_nu_m2"))
    1e-5 else 1e-6
  if (!is.finite(err) || err > tol)
    stop("Gradient check failed at the start values (largest relative error ",
         format(err, digits = 3), ").", call. = FALSE)
  err
}

# Fit the K univariate random-effects models (IFM step 1).
# Extra perturbed starts (n_start > 2) use the seed `seed + 1000 + i`.
.mcop_step1 <- function(um, um0, fixed_int, n_start, control, seed = 1L) {
  lapply(seq_along(um), function(k)
    .mcop_step1_one(um[[k]], um0[[k]], fixed_int, n_start, control, seed, k))
}

.mcop_step1_one <- function(umk, um0k, fixed_int, n_start, control, seed, k,
                            prefix = "s", stage = paste0("IFM step 1, outcome ", k)) {
  lay <- umk$layout
  free <- !(lay$name %in% names(fixed_int))
  starts <- .mcop_margin_starts(umk, um0k, control)
  if (n_start > length(starts)) {
    extra <- lapply(seq_len(n_start - length(starts)), function(i)
      .mcop_with_seed(seed + 1000L + i,
                      starts[[1L]] + stats::rnorm(length(starts[[1L]]), 0, 0.1)))
    starts <- c(starts, extra)
  }
  starts <- starts[seq_len(max(1L, n_start))]
  runs <- lapply(seq_along(starts), function(i) {
    st <- starts[[i]]
    jf <- intersect(names(fixed_int), names(st))
    st[jf] <- fixed_int[jf]
    if (isTRUE(control$check_gradient) && i == 1L) .mcop_check_gradient(st, umk, free)
    r <- .mcop_run(umk, st, free, control, label = paste0(prefix, i))
    r$reg <- .mcop_reg_of(r, umk, free, control)
    r
  })
  sel <- .mcop_select(runs, stage, lay$name[free])
  list(run = runs[[sel$best]], runs = runs, sel = sel, free = free, boundary = FALSE)
}

# Boundary rule. The random-effect correlations of outcome k are fixed at 0
# when the step-1 estimate has sd_b_k / s_k < 0.02, but R4e (0.02 <= sd_b/s)
# then marks that step-1 run irregular, so the fit would have no standard
# errors. When the rule
# fires, outcome k is refitted with its random effect fixed at the boundary,
# sd_b_k = 0 (log_sd_b = -Inf), so that b_k is removed from the quadrature
# (src/loglik.cpp: the quadrature runs over the active random effects), and
# every random-effect correlation involving k is fixed at 0. Fixed parameters
# are exempt from R3c and R4, so the fit can be regular with standard errors
# for every other parameter; full ML keeps the same parameters fixed. The fit
# reports the outcomes in fit$re_boundary and fit$flags$re_boundary, with a
# warning: inference on sd_b_k at the boundary is non-standard (Self and
# Liang 1987). A log_sd_b fixed by the user is left alone. The rule applies
# to the univariate model (K = 1, step 1 alone) as well.
#
# Boundary rule, second trigger. With a true sd_b of 0 the log-link optimiser can stop on the
# flat ridge just above sd_b/s = 0.02; the step-1 run then fails R3c through
# the standard error of log_sd_b alone, and the first trigger (a point
# estimate below 0.02) does not fire. The boundary refit is therefore also
# made when the selected step-1 run is irregular only through log_sd_b:
# R1, R2, R3a, R3b and R4 other than R4e hold, R3c fails (if it fails) on
# log_sd_b only, and R4e fails (if it fails) at its lower end. The boundary
# fit (sd_b = 0) is kept when it is regular and the likelihood-ratio
# statistic LR = 2 (loglik(free) - loglik(sd_b = 0)) does not reject
# sd_b = 0 at the 5% level of its null distribution at the boundary, the
# 50:50 mixture of chi2(0) and chi2(1) (Self and Liang 1987): LR <= 2.71 =
# qchisq(0.90, 1). Otherwise the original (irregular) run is kept: the data
# then support sd_b > 0 and the flat direction is a genuine problem.
.mcop_eb11_lr_level <- 0.05

# Is the step-1 run irregular only through log_sd_b `sdn` (second trigger
# of the boundary rule)? `rel` is sd_b/s of the run.
.mcop_irregular_only_sdb <- function(reg, sdn, rel) {
  if (is.null(reg) || isTRUE(reg$regular)) return(FALSE)
  if (!isTRUE(reg$R1 && reg$R2 && reg$R3a && reg$R3b)) return(FALSE)
  if (!isTRUE(reg$R4a && reg$R4b && reg$R4c && reg$R4d && reg$R4f)) return(FALSE)
  if (!isTRUE(reg$R4e) && !isTRUE(rel < 1)) return(FALSE)   # R4e failed at its upper end
  if (!isTRUE(reg$R3c)) {
    se <- reg$se_r3c
    if (is.null(se) || !sdn %in% names(se) || !is.finite(reg$R3c_bound)) return(FALSE)
    oth <- se[names(se) != sdn]
    if (length(oth) && any(!is.finite(oth) | oth > reg$R3c_bound)) return(FALSE)
  }
  TRUE
}

# Boundary maximum check: is the boundary a
# maximum? Without it the first trigger would adopt the refit sd_b = 0
# whatever its log-likelihood, and neither trigger asks whether the
# log-likelihood rises as sd_b leaves 0. On the log scale the score of
# log_sd_b vanishes as sd_b -> 0 whatever the data (the log-likelihood is
# even in sd_b), so a run that did not converge can stop there. A refit that
# would be adopted is
# adopted only if no point of a probe that leaves the boundary point is above
# every step-1 run made so far by more than .mcop_boundary_tol: the probe
# sets sd_b = c s for c in .mcop_probe_ratios (s the boundary sigma, 1 for
# the margins without a scale; for the Gaussian and Tobit margins sigma^2 is
# reduced by sd_b^2). Otherwise a run with sd_b free starts from the best
# point of the probe (label "i<pass>"), the selection of step 1 is made
# again and the triggers are applied to it (three passes at most; a refit
# that is still not a maximum is not adopted and the outcome keeps its
# selected run, with a warning). The record of the test has `maximum`,
# `slope` (forward difference of the log-likelihood in sd_b^2 at the first
# point of the probe) and `probe_gain`. Model D uses the same functions
# (.cfcop_boundary()); Model C has its own (.dyncop_boundary_probe()).
# A sigma that the
# user holds fixed is not moved (`free`: sd_b then leaves 0 alone, at the
# fixed sigma), and the run made from the best point of the probe is a run of
# the restricted model. Under the first trigger the probe is
# compared with the refit alone (the selected run is at the boundary, and its
# log-likelihood can be wrong there); under the second trigger the reference
# is the higher of the selected free run and the refit, the two terms of the
# likelihood-ratio rule of the boundary refit, so `maximum` then says that no
# point of the probe is above every step-1 run made so far. When the run made
# from the probe does not change the selection, the next pass would repeat this
# one; the rule stops there (`stalled`), with the warning of the last pass.
# The band of the boundary rule: the first trigger treats sd_b/s < 0.02 as the boundary,
# and the maximum can lie inside that band, above the refit. The selected run
# is not taken as evidence of that; the run made from the best point
# of the probe is: when it ends at sd_b/s < 0.02 with a log-likelihood not
# below the point it started from, the reference becomes that run and the
# refit is adopted, as the boundary rule prescribes (`confirmed`; `returned`
# in the record). The run has to end with a small score (R2) and without a
# piece at the
# floor (n_floor = 0); optimiser convergence (R1) is not asked, as in Model
# C. What the run shows is that the rise leads back into the band.
.mcop_probe_ratios <- c(0.02, 0.05, 0.1, 0.25, 0.5, 0.75)
.mcop_boundary_tol <- 1e-2
.mcop_boundary_probe <- function(par, loglik0, umk, sdn, free = NULL) {
  lay <- umk$layout
  js <- match(sdn, lay$name)
  jg <- match(sub("log_sd_b$", "log_sigma", sdn), lay$name)
  s0 <- if (is.na(jg)) 1 else exp(unname(par[jg]))
  mv <- !is.na(jg) && (is.null(free) || isTRUE(unname(free)[jg]))
  best <- list(value = -Inf, par = NULL, at = NA_real_)
  slope <- NA_real_
  for (j in seq_along(.mcop_probe_ratios)) {
    cj <- .mcop_probe_ratios[j]
    st <- par
    st[js] <- log(cj * s0)
    if (mv) st[jg] <- log(s0) + 0.5 * log1p(-cj^2)
    v <- tryCatch(.mcop_eval(st, umk, .mcop_get_adapt(st, umk), gradient = FALSE)$value,
                  error = function(e) -Inf)
    if (!length(v) || !is.finite(v)) next
    if (j == 1L) slope <- (v - loglik0) / (cj * s0)^2
    if (v > best$value) best <- list(value = v, par = st, at = cj * s0)
  }
  c(best, list(gain = best$value - loglik0, slope = slope))
}

# The boundary maximum probe for the refit `s1` of the step-1 element `s` (selected
# run `s$run`); `test` is the record of the boundary rule. Returns the record with the
# fields of the probe and, when the boundary is not a maximum and
# `restart`, the element with one more run and its selection made again.
.mcop_boundary_check <- function(s, s1, test, umk, sdn, control, regfun, stage, pass,
                                 restart = TRUE) {
  out <- list(s = s, test = test, not_max = FALSE)
  if (!is.finite(s1$run$loglik)) return(out)
  pr <- .mcop_boundary_probe(s1$run$par, s1$run$loglik, umk, sdn, s$free)
  first <- identical(test$trigger, "sd_b/s < 0.02")
  ref <- if (first) s1$run$loglik else max(s$run$loglik, s1$run$loglik)
  not_max <- is.finite(pr$value) && pr$value > ref + .mcop_boundary_tol
  out$test$maximum <- !not_max
  out$test$slope <- pr$slope
  out$test$probe_gain <- pr$gain
  out$test$probe_reference <- ref
  out$test$passes <- pass
  out$not_max <- not_max
  if (!not_max) return(out)
  out$test$accepted <- FALSE
  out$test$loglik_boundary <- s1$run$loglik
  if (restart) {
    b_old <- s$sel$best
    ri <- .mcop_run(umk, pr$par, s$free, control, label = paste0("i", pass))
    ri$reg <- regfun(ri, umk, s$free)
    s$runs <- c(s$runs, list(ri))
    s$sel <- .mcop_select(s$runs, stage, umk$layout$name[s$free])
    s$run <- s$runs[[s$sel$best]]
    js <- match(sdn, umk$layout$name)
    jg <- match(sub("log_sd_b$", "log_sigma", sdn), umk$layout$name)
    rel <- exp(unname(ri$par[js])) / (if (is.na(jg)) 1 else exp(unname(ri$par[jg])))
    if (first && is.finite(ri$loglik) && ri$loglik >= pr$value - 1e-6 && isTRUE(rel < 0.02) &&
        isTRUE(ri$reg$R2) && isTRUE(ri$n_floor == 0)) {
      out$test$maximum <- TRUE
      out$test$accepted <- TRUE
      out$test$probe_reference <- ri$loglik
      out$test$returned <- ri$label
      out$not_max <- FALSE
      out$confirmed <- TRUE
      out$s <- s
      return(out)
    }
    out$stalled <- identical(s$sel$best, b_old)
  }
  if (!restart || isTRUE(out$stalled)) {
    s$sel$warnings <- c(s$sel$warnings, paste0(
      stage, ": the boundary refit sd_b = 0 is not a maximum (the log-likelihood rises as ",
      "sd_b leaves 0, by ", format(round(pr$gain, 2), nsmall = 2), " at sd_b = ",
      format(signif(pr$at, 3)), ") and is not adopted; the runs made from ",
      "the points above it did not end at a regular maximum."))
  }
  out$s <- s
  out
}

.mcop_boundary_refit <- function(step1, um, um0, fixed_uni, ynames, margins, n_start,
                                 control, seed, re) {
  K <- length(um)
  bnd <- rep(FALSE, K)
  if (re == "none") return(list(step1 = step1, bnd = bnd))
  crit <- stats::qchisq(1 - 2 * .mcop_eb11_lr_level, 1)
  regfun <- function(r, m, fr) .mcop_reg_of(r, m, fr, control)
  for (k in seq_len(K)) {
    sdn <- paste0(ynames[k], ":log_sd_b")
    if (sdn %in% names(fixed_uni)) next
    for (pass in 1:3) {
      run <- step1[[k]]$run
      pk <- .mcop_unpack(run$par, um[[k]])
      sk <- if (margins[k] %in% c("gaussian", "tobit")) pk$sigma[1L] else 1
      rel <- pk$sd_b[1L] / sk
      small <- isTRUE(rel < 0.02)
      flat <- !small && .mcop_irregular_only_sdb(run$reg, sdn, rel)
      if (!small && !flat) break
      fk <- c(fixed_uni[intersect(names(fixed_uni), um[[k]]$layout$name)],
              stats::setNames(-Inf, sdn))
      s1 <- .mcop_step1_one(um[[k]], um0[[k]], fk, n_start, control, seed, k,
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
      # adopted only if the boundary is a maximum
      ck <- .mcop_boundary_check(step1[[k]], s1, test, um[[k]], sdn, control, regfun,
                                 paste0("IFM step 1, outcome ", k), pass, restart = pass < 3L)
      test <- ck$test
      if (ck$not_max) {
        step1[[k]] <- ck$s
        step1[[k]]$boundary_test <- test
        if (pass == 3L || isTRUE(ck$stalled)) break
        next
      }
      if (isTRUE(ck$confirmed)) step1[[k]] <- ck$s
      bnd[k] <- TRUE
      s1$boundary <- TRUE
      s1$boundary_test <- test
      s1$runs_initial <- step1[[k]]$runs
      s1$sel_initial <- step1[[k]]$sel
      s1$sd_initial <- rel
      step1[[k]] <- s1
      break
    }
  }
  list(step1 = step1, bnd = bnd)
}

.mcop_boundary_warning <- function(ynames, bnd, zf = character(0)) {
  paste0("Random-effect standard deviation of ", paste(ynames[bnd], collapse = ", "),
         " at the boundary (step-1 sd_b/s < 0.02, or a step-1 maximum irregular only through ",
         "sd_b where the likelihood-ratio test does not reject sd_b = 0): ",
         "refitted with sd_b = 0 fixed ",
         "and the random effect removed from the quadrature",
         if (length(zf)) paste0("; the random-effect correlation(s) ",
                                paste(zf, collapse = ", "), " are fixed at 0"),
         " (full ML keeps them fixed). Inference on sd_b at the boundary is ",
         "non-standard (Self and Liang 1987); the standard errors of the other parameters ",
         "treat sd_b = 0 as known.")
}

# Weak random effects (beyond the boundary rule). In a Monte Carlo design
# with true sd_b = 0.1, 23% of IFM and 43% of ML fits were irregular after the
# boundary rule alone:
# (a) with both sd_b small but above the boundary triggers, the correlation of the
# two random effects is weakly identified and step 2 (or full ML) drives it to
# +-1 (R4a) or to a link-scale SE above the R3c bound; (b) after a boundary
# step-1 refit, full ML drove another sd_b to about 1e-6 (R4e at its lower
# end), and the boundary rule applies its triggers to step 1 only.
# (a) When the selected run of IFM step 2 or of full ML is irregular only
# through random-effect correlations (and, for ML, sd_b at its lower end;
# see .mcop_eb14_pattern()), the stage is refitted with the offending
# correlations fixed at 0. Weak-RE band:
# when, for every correlation fixed, BOTH random
# effects of its pair are weak, i.e. the larger sd_b/s of the pair is at most
# .mcop_eb14_band (0.5; the refits of that design reach 0.374), the refit is
# kept whatever the likelihood-ratio statistic against r = 0 (the
# correlation of weak random effects is not identified and the other
# parameters' inference stays valid), subject to the in-band cap
# LR <= qchisq(1 - 1e-5, q) (.mcop_eb14_cap_level). With one weak and one strong random
# effect the correlation is identified (LR 10-35 in that case), so the band
# uses the larger value, not the smaller one. Otherwise the refit is kept only when
# LR <= qchisq(0.95, number of correlations fixed), so that a strongly
# supported correlation of strong random effects is never replaced by 0 (the
# irregular fit is then kept). In IFM step 2 the LR compares
# pseudo-likelihoods with the margins plugged in: its chi2 calibration is
# approximate. A K = 3 run that fails R4a only through the implied
# correlation fixes the partial correlation BP.A.
# (b) Full ML: an outcome whose sd_b is flagged is refitted with sd_b = 0
# (reduced quadrature, as in the boundary rule) and its free correlations fixed at 0; the
# refit is kept when LR <= the 5% point of the 50:50 chi2(q)/chi2(q + 1)
# mixture, q = number of free correlations fixed with it (Self and Liang
# 1987; Stram and Lee 1994; q = 0 gives the 2.71 of the boundary rule).
# Several outcomes are removed one at a time, smallest sd_b/s first.
# Passes: the pattern is re-evaluated on each refit, up to
# K + 1 passes, each LR against the model of the previous pass; the passes
# are kept when every restriction passes its rule and the final run is
# regular; otherwise the original irregular run is kept.
# (c) `fixed` accepts -Inf for a log_sd_b (sd_b = 0): the outcome is treated as
# a boundary outcome (its correlations fixed at 0); every other
# non-finite value is refused.
# (d) The standard errors treat the fixed values as known (print() and
# summary() say so); in the design with true sd_b = 0.1 the coverage was
# 0.88-0.93 for probit-margin quantities after a boundary refit.
.mcop_eb14_band <- 0.5
# In-band cap: inside the band
# the refit is kept only when LR <= qchisq(1 - 1e-5, q) (19.5 for q = 1), so
# that a correlation the data support overwhelmingly (moderate random effects,
# LR 20-54 in a check) is not set to 0; the refits of the design above reach LR 17.2.
.mcop_eb14_cap_level <- 1e-5

# The argument `fixed` of Models B and D: a named numeric
# vector of finite link-scale values; -Inf only for a log_sd_b (sd_b = 0,
# the boundary rule for a user-fixed sd_b).
.mcop_check_fixed <- function(fixed) {
  if (is.null(fixed)) return(invisible(NULL))
  if (is.null(names(fixed)) || !is.numeric(fixed))
    stop("`fixed` must be a named numeric vector (link scale).", call. = FALSE)
  nf <- !is.finite(fixed)
  okinf <- !is.na(fixed) & fixed == -Inf & grepl(":log_sd_b$", names(fixed))
  if (any(nf & !okinf))
    stop("`fixed` must be finite, except -Inf for a `<outcome>:log_sd_b` (sd_b = 0): ",
         paste(names(fixed)[nf & !okinf], collapse = ", "), ".", call. = FALSE)
  invisible(NULL)
}

# 5% point of the 50:50 mixture of chi2(q) and chi2(q + 1) (chi2(0) = point
# mass at 0).
.mcop_mix_crit <- function(q, level = 0.05) {
  f <- function(x) 0.5 * (if (q == 0) 0 else stats::pchisq(x, q, lower.tail = FALSE)) +
    0.5 * stats::pchisq(x, q + 1, lower.tail = FALSE) - level
  stats::uniroot(f, c(1e-8, 100), tol = 1e-10)$root
}

# sd_b/s of every outcome at `par` (0 for sd_b fixed at 0), by log_sd_b name.
.mcop_sdb_rel <- function(par, model) {
  lay <- model$layout
  nat <- unname(.mcop_natural(par, model))
  pp <- .mcop_unpack(par, model)
  out <- numeric(0)
  for (k in seq_len(model$K)) {
    js <- which(lay$k %in% k & lay$type == "log_sd_b")
    if (!length(js)) next
    sk <- if (model$margins[k] %in% c("gaussian", "tobit")) pp$sigma[k] else 1
    out[[lay$name[js]]] <- if (is.finite(par[js])) nat[js] / sk else 0
  }
  out
}

# Outcomes of a random-effect correlation (layout name).
.mcop_zoutcomes <- function(z, model) {
  lay <- model$layout
  if (model$K == 2L) return(1:2)
  pr <- lay$pair[match(z, lay$name)]
  o <- model$order
  unname(o[strsplit(substr(pr, 1L, 2L), "")[[1L]]])
}

# Random-effect correlations involving outcome k (layout names of re_z rows).
.mcop_zpairs <- function(k, jm, lay) {
  if (!any(lay$type == "re_z")) return(character(0))
  if (jm$K == 2L) return(lay$name[lay$type == "re_z"])
  o <- jm$order
  role <- names(o)[o == k]
  pr <- switch(role, A = c("AB", "AP"), B = c("AB", "BP.A"), P = c("AP", "BP.A"))
  lay$name[lay$type == "re_z" & lay$pair %in% pr]
}

# Is the irregular run `reg` (at `par`, free parameters `free`) irregular only
# through random-effect correlations and, among free parameters, sd_b at the
# lower end of R4e? Returns NULL, or list(z = re_z names, sdb = log_sd_b names)
# to fix. Failures of R1, R2, R3a and R3b are attributed to these flat
# directions only when R3c or R4 point at them; the refit must then be regular
# to be kept (and pass the LR rule for sd_b).
.mcop_eb14_pattern <- function(reg, model, par, free, control) {
  if (is.null(reg) || isTRUE(reg$regular)) return(NULL)
  if (!isTRUE(reg$R4b && reg$R4c && reg$R4d && reg$R4f)) return(NULL)
  thr <- .mcop_regular_control(control$regular, model$K)
  lay <- model$layout
  nat <- unname(.mcop_natural(par, model))
  pp <- .mcop_unpack(par, model)
  z <- character(0)
  sdb <- character(0)
  for (k in seq_len(model$K)) {
    js <- which(lay$k %in% k & lay$type == "log_sd_b" & free)
    if (!length(js)) next
    sk <- if (model$margins[k] %in% c("gaussian", "tobit")) pp$sigma[k] else 1
    r <- nat[js] / sk
    if (!is.finite(r) || r > thr$R4e[2L]) return(NULL)
    if (r < thr$R4e[1L]) sdb <- c(sdb, lay$name[js])
  }
  jr <- which(lay$type == "re_z" & free)
  if (!isTRUE(reg$R4a) && length(jr)) {
    zz <- lay$name[jr][abs(nat[jr]) > thr$R4a]
    # K = 3: the bound can fail through the implied correlation only; then the
    # partial correlation BP.A is fixed, or nothing if it is
    # not free
    if (!length(zz)) zz <- lay$name[jr][lay$pair[jr] %in% "BP.A"]
    # no free partial correlation: nothing for R4a; R3c below may still name
    # one
    z <- c(z, zz)
  }
  if (isTRUE(reg$R3a) && !isTRUE(reg$R3c)) {
    se <- reg$se_r3c
    if (is.null(se) || !is.finite(reg$R3c_bound)) return(NULL)
    bad <- names(se)[!is.finite(se) | se > reg$R3c_bound]
    typ <- lay$type[match(bad, lay$name)]
    if (any(!typ %in% c("re_z", "log_sd_b"))) return(NULL)
    z <- c(z, bad[typ == "re_z"])
    sdb <- c(sdb, bad[typ == "log_sd_b"])
  }
  z <- unique(z)
  sdb <- unique(sdb)
  if (!length(z) && !length(sdb)) return(NULL)
  list(z = z, sdb = sdb)
}

.mcop_eb14_warning <- function(rec, ynames) {
  f3 <- function(x) format(x, digits = 3)
  body <- if (rec$kind == "sd_b") {
    paste0("random-effect standard deviation of ", paste(rec$outcomes, collapse = ", "),
           " (sd_b/s = ", f3(rec$sdb_rel), ") refitted at sd_b = 0 with the random effect ",
           "removed from the quadrature",
           if (length(rec$z)) paste0(" and its correlation(s) ", paste(rec$z, collapse = ", "),
                                     " fixed at 0"),
           " (LR = ", f3(rec$lr), " <= ", f3(rec$crit), ", 5% point of the 50:50 chi2(",
           rec$df - 1L, ")/chi2(", rec$df, ") mixture)")
  } else {
    paste0("random-effect correlation(s) ", paste(rec$z, collapse = ", "),
           " at the boundary (|r| -> 1, or a link-scale standard error above the R3c bound) ",
           "fixed at 0; larger sd_b/s of the pair(s) ", f3(rec$sdb_rel),
           if (rec$weak) paste0(" <= ", .mcop_eb14_band, " (both random effects weak; LR <= ",
                                f3(rec$crit), ", the 1 - 1e-5 quantile)") else
             paste0(" > ", .mcop_eb14_band, " (not weak), kept because LR <= ", f3(rec$crit)),
           " (LR = ", f3(rec$lr), " against chi2(", rec$df, "), p = ", f3(rec$p_value),
           if (rec$approx) ", approximate: pseudo-likelihood of IFM step 2", ")")
  }
  paste0(rec$stage, ", boundary refit ", rec$pass, ": ", body,
         if (isTRUE(rec$lr_negative))
           ". The restricted fit is better than every free run (LR < 0): the free optimisation did not reach its maximum",
         ". The standard errors treat the fixed values as known.")
}

# Weak-random-effect refits (a), (b) of one stage (IFM step 2 or full ML). `best`
# is the selected run, `starts` the start vectors of the stage, `free` its free
# set, `allow_sdb` whether sd_b may be fixed (full ML). Returns list(accepted,
# best, sel, runs (refit runs, for the run table), fx (values fixed), recs).
.mcop_eb14_refits <- function(stage, jm, best, starts, free, control, allow_sdb, prefix,
                              ynames) {
  lay <- jm$layout
  K <- jm$K
  recs <- list()
  runs_all <- list()
  fx_all <- numeric(0)
  cur <- best
  cur_free <- free
  sel <- NULL
  ok_all <- TRUE
  pass <- 0L
  while (pass < K + 1L) {
    pt <- .mcop_eb14_pattern(cur$reg, jm, cur$par, cur_free, control)
    if (is.null(pt) || (!allow_sdb && !length(pt$z))) break
    if (!allow_sdb) pt$sdb <- character(0)
    pass <- pass + 1L
    rel <- .mcop_sdb_rel(cur$par, jm)
    if (length(pt$sdb)) {
      sdn <- pt$sdb[which.min(rel[pt$sdb])]
      k <- lay$k[match(sdn, lay$name)]
      zk <- .mcop_zpairs(k, jm, lay)
      zz <- intersect(zk, lay$name[cur_free])
      # correlations of the removed random effect that are already fixed at
      # another value (by the user) are set to 0 in the refit itself, so that
      # the run table and the quadrature dimensions agree with coef(); they do
      # not count in q
      zu <- setdiff(zk, zz)
      zu <- zu[is.finite(cur$par[zu]) & cur$par[zu] != 0]
      fx <- c(stats::setNames(-Inf, sdn), stats::setNames(rep(0, length(zz) + length(zu)),
                                                          c(zz, zu)))
      rec <- list(stage = stage, pass = pass, kind = "sd_b", z = zz, z_user = zu, sd_b = sdn,
                  outcomes = ynames[k], sdb_rel = unname(rel[[sdn]]), weak = NA,
                  r_initial = tanh(cur$par[zz]), df = length(zz) + 1L,
                  crit = .mcop_mix_crit(length(zz)), approx = FALSE)
    } else {
      z <- pt$z
      # both random effects of the pair weak: the LARGER sd_b/s
      wr <- vapply(z, function(zn) max(rel[paste0(ynames[.mcop_zoutcomes(zn, jm)], ":log_sd_b")]), 0)
      weak <- all(is.finite(wr) & wr <= .mcop_eb14_band)
      fx <- stats::setNames(rep(0, length(z)), z)
      rec <- list(stage = stage, pass = pass, kind = "corr", z = z, z_user = character(0),
                  sd_b = character(0),
                  outcomes = character(0), sdb_rel = max(wr), weak = weak,
                  r_initial = tanh(cur$par[z]), df = length(z),
                  crit = if (weak) stats::qchisq(1 - .mcop_eb14_cap_level, length(z)) else
                    stats::qchisq(0.95, length(z)), approx = !allow_sdb)
    }
    free2 <- cur_free & !(lay$name %in% names(fx))
    st <- c(if (pass > 1L) list(cur$par), starts)
    rr <- lapply(seq_along(st), function(i) {
      s <- st[[i]]
      s[names(fx_all)] <- fx_all
      s[names(fx)] <- fx
      r <- .mcop_run(jm, s, free2, control, label = paste0(prefix, pass, ".", i))
      r$reg <- .mcop_reg_of(r, jm, free2, control)
      r
    })
    runs_all <- c(runs_all, rr)
    sel_p <- .mcop_select(rr, paste0(stage, " (boundary refit ", pass, ")"), lay$name[free2])
    b <- rr[[sel_p$best]]
    rec$lr <- 2 * (cur$loglik - b$loglik)
    rec$lr_total <- 2 * (best$loglik - b$loglik)   # against the original free run
    rec$p_value <- if (rec$kind == "corr")
      stats::pchisq(max(rec$lr, 0), rec$df, lower.tail = FALSE) else NA_real_
    rec$lr_negative <- isTRUE(rec$lr < -1e-3)
    rec$restriction_ok <- is.finite(rec$lr) && rec$lr <= rec$crit
    recs[[length(recs) + 1L]] <- rec
    if (!rec$restriction_ok) { ok_all <- FALSE; break }
    fx_all <- c(fx_all, fx)
    cur <- b
    cur_free <- free2
    sel <- sel_p
    if (isTRUE(b$reg$regular)) break
  }
  accepted <- length(recs) > 0L && ok_all && isTRUE(cur$reg$regular)
  recs <- lapply(recs, function(r) { r$accepted <- accepted; r })
  list(accepted = accepted, best = cur, sel = sel, runs = runs_all, fx = fx_all,
       free = cur_free, recs = recs)
}

# Godambe variance of the IFM estimator; internal scale, over
# the free parameters `free` of the joint layout.
.mcop_godambe <- function(jm, psi, adapt, step1, free) {
  lay <- jm$layout
  N <- jm$N
  K <- jm$K
  idx <- which(free)
  q <- length(idx)
  ev <- .mcop_eval(psi, jm, adapt)
  isw <- lay$block[idx] %in% c("re", "cop")
  # The rows D_w. are the omega columns of the joint
  # Hessian (by symmetry, d S_w / d psi_k' = (d S_k / d omega')'), so only
  # the omega coordinates are perturbed: 2 p_omega gradient calls instead
  # of 2 p.
  Hc <- if (any(isw)) .mcop_hessian(psi, jm, adapt, idx, cols = idx[isw]) else
    matrix(0, q, 0L)
  G <- matrix(0, N, q)
  D <- matrix(0, q, q)
  for (k in seq_len(K)) {
    s1 <- step1[[k]]
    cols <- which(lay$k[idx] %in% k & !isw)
    if (!length(cols)) next
    un <- lay$name[idx][cols]
    uf <- which(s1$free)
    G[, cols] <- s1$run$scores[, match(un, colnames(s1$run$scores)), drop = FALSE]
    Hk <- s1$run$H
    dimnames(Hk) <- list(colnames(s1$run$scores)[uf], colnames(s1$run$scores)[uf])
    D[cols, cols] <- -Hk[un, un, drop = FALSE] / N
  }
  wc <- which(isw)
  if (length(wc)) {
    G[, wc] <- ev$scores[, idx[wc], drop = FALSE]
    Dw <- -t(Hc) / N
    Dw[, wc] <- (Dw[, wc] + t(Dw[, wc])) / 2
    D[wc, ] <- Dw
  }
  Hf <- Hc
  M <- crossprod(G) / N
  Dinv <- tryCatch(solve(D), error = function(e) NULL)
  if (is.null(Dinv)) {
    V <- matrix(NA_real_, q, q)
    infl <- matrix(NA_real_, N, q)
  } else {
    V <- (N / (N - 1)) * Dinv %*% M %*% t(Dinv) / N
    V <- (V + t(V)) / 2
    infl <- G %*% t(Dinv)
  }
  Vn <- if (length(wc)) tryCatch(solve(-(Hc[wc, , drop = FALSE] + t(Hc[wc, , drop = FALSE])) / 2),
                                 error = function(e) matrix(NA_real_, length(wc), length(wc)))
  else matrix(0, 0L, 0L)
  list(V = V, D = D, M = M, G = G, infl = infl, H = Hf, V_naive = Vn, ev = ev,
       idx = idx, omega = idx[wc])
}

# Full-length matrix (fixed parameters as zero rows/columns), reported scale.
.mcop_expand_V <- function(Vf, idx, p, sc, nm) {
  V <- matrix(0, p, p, dimnames = list(nm, nm))
  V[idx, idx] <- Vf
  V / outer(sc, sc)
}

#' Multivariate copula panel regression (Model B)
#'
#' Fits Model B of PanelAI: a frequentist correlated-random-effects copula
#' model for two or three panel outcomes of mixed type (Gaussian, probit,
#' ordered probit, Poisson, negative binomial, Tobit). Each outcome has its
#' own index with Mundlak means of its time-varying regressors; the entity
#' random effects are jointly normal across outcomes; the outcomes of one
#' period are linked by a copula (for three outcomes a D-vine on the latent
#' scale with a pivot outcome). For two outcomes this two-layer structure is
#' that of the Bayesian model of Gunawan, Carter, Fiebig and Kohn (2017);
#' PanelAI adds frequentist IFM and full maximum likelihood estimation with
#' Godambe and sandwich inference, three outcomes, and the estimands
#' [ape()], [joint_prob()], [joint_pe()] and [dependence()].
#'
#' @section Estimation:
#' `method = "ifm"` (default) is the two-step estimator of inference
#' functions for margins: each margin is fitted alone (step 1, `n_starts["margin"]` starts),
#' then the random-effect correlations and copula parameters are estimated
#' with the margins held fixed (step 2, `n_starts["dep"]` starts). Its
#' variance is the Godambe (sandwich) matrix of the stacked estimating
#' equations built from the entity scores. `method = "ml"` maximises the
#' joint likelihood from `n_starts["ml"]` starts, the first being the IFM
#' estimate; its variance is the entity-clustered sandwich (default) or the
#' inverse Hessian (`vcov = "hessian"`).
#'
#' The likelihood and its analytic gradient are computed in C++. Random
#' effects are integrated out by adaptive Gauss-Hermite quadrature (`nq`
#' nodes per dimension, default 7 for two outcomes and 5 for three); the
#' modes are refreshed between optimiser calls until the log-likelihood
#' changes by less than `1e-6`. The mode search of an entity starts at zero
#' random effects; where a period contribution is at the numerical floor
#' `1e-300` there (a count in the thousands in a panel of small counts), it
#' starts at the best point of a grid search instead (from zero the nodes
#' would miss the mode, so that a
#' negative binomial margin of such data had no regular maximum and failed
#' the quadrature check by a wide margin). The warnings of R's `pnbinom()`
#' and `ppois()` about a log-probability that underflows to `-Inf` are not
#' passed on: such a cell goes to the floor, and the fit counts the
#' values at the floor at the estimate (`fit$quad$n_floor`) and warns
#' when there are any. Each run is BFGS with the analytic gradient
#' (nlminb as fallback) followed by Newton steps with a Hessian from central
#' differences of the gradient. Regressors are scaled to unit standard
#' deviation internally; results are reported on the original scale.
#'
#' Every run is checked against the regular-maximum rule:
#' convergence (R1), small score (R2), a negative definite and
#' well-conditioned Hessian with link-scale standard errors of variance and
#' dependence parameters at most 10 in the margin stage and 1 in the joint
#' stage (`max(1, sqrt(200 / N))` below 200 entities) (R3),
#' and dependence and variance parameters inside their ranges
#' (R4); the thresholds are set by `control$regular` (section
#' "Regular-maximum rule"). The Hessian of a run is computed at its final
#' point with the final adaptive nodes.
#' The reported estimate is the regular run with the largest
#' log-likelihood; `fit$runs` records every run, and warnings are given
#' when no run is regular, when the best run is irregular, or when regular
#' maxima with equal likelihood differ. Without a regular maximum the
#' standard errors are `NA` unless `control$force_vcov = TRUE`.
#'
#' After estimation the log-likelihood is re-evaluated with `2 nq + 1`
#' nodes. `fit$quad$delta_loglik` is the change of the log-likelihood and
#' `fit$quad$delta_entity_max` the largest change of one entity's
#' contribution; a warning is given when the absolute change exceeds
#' `max(tol_abs, tol_per_entity * N)` (`fit$quad$tol_delta`; defaults
#' `1e-2` and `1e-4`, so the threshold is `0.05` at `N = 500`; the absolute
#' tolerance binds up to `N = 100`). The
#' quadrature error of the log-likelihood is a sum over entities, so an
#' absolute threshold alone warns routinely for large panels.
#' The same rule and the same defaults apply to [panel_dyncop()] and
#' [panel_cfcop()].
#' The per-entity tolerance was examined on the two stages of the Monte Carlo
#' study (fits of this model with `N` from 200 to 2000). A fit counts as
#' affected when its estimates move by more than 0.1 standard errors with
#' `2 nq + 1` nodes. Over both stages, of the 171 affected fits at the
#' default `nq`, the default `1e-4` warned for 97%, and for 9.5% of the
#' 17,841 unaffected fits; in the first stage alone (96 affected fits, 83 of
#' them in correctly specified designs) it warned for all of them. A larger
#' tolerance was evaluated and not adopted: `3e-4`
#' warned for 1.2% of the unaffected fits but for 39% of the affected ones
#' only, and `2e-4` for 3.2% and 65%; the fits they miss move by 0.1 to 0.2
#' standard errors. Every fit that moved by more than 0.5 standard errors was
#' caught by all three values. So about one warning in ten at the default is
#' a false alarm in these designs: compare estimates across `nq`
#' ([quad_check()]) when the check warns. `control = list(tol_per_entity = )`
#' sets another value. Where the
#' model has pivot integrals the log-likelihood is also re-evaluated with
#' rule D and every panel of the composite rule halved
#' (`fit$quad$delta_pivot`, warning above `1e-4`).
#'
#' Contributions at the floor. A period contribution below `1e-300` is set
#' to that value. `fit$quad$n_floor` counts the values of period
#' contributions at the floor at the estimate, over the quadrature nodes
#' that carry more than `1e-12` of the likelihood of their entity (the rule
#' of [panel_dyncop()]). It is a count of values at nodes, not of periods: one period
#' that is at the floor where the mass of its entity is counts once for
#' each node with weight, up to `nq` per random-effect dimension (49 for
#' two outcomes at the default `nq = 7`). The fit warns when the count
#' is positive: the log-likelihood is then inaccurate for those entities,
#' and an entity floored for every value of its random effects passes the
#' node check, because a constant does not move with the nodes. Causes
#' other than the start of the mode search (see above) remain, among them
#' the cells in the far upper tail of a margin under a Clayton or Gumbel
#' copula, whose probability is computed by differences that lose all
#' digits (the limit stated in [panel_dyncop()]). The same count and
#' warning apply to [panel_cfcop()].
#'
#' Timing: for three outcomes with a discrete-type pivot one
#' likelihood call is timed before step 2 with the thread count of the fit
#' (the projected run time is reported), and a second call with one thread;
#' if the one-thread call, projected to `N = 1000`, `T = 3`, `nq = 5`, takes
#' more than twice the target of 90 seconds (stated for one thread),
#' `method = "ml"` stops (IFM remains available;
#' `control$allow_slow_ml = TRUE` overrides). Both times are in
#' `fit$timing` (`call_seconds`, `call_seconds_1thread`, `threads`).
#'
#' @section Random effects at the boundary:
#' If the first IFM step gives `sd_b_k / s_k < 0.02` for an outcome `k`
#' (`s_k = sigma_k` for Gaussian and Tobit margins, 1 otherwise), the
#' outcome is refitted with its random effect fixed at the
#' boundary, `sd_b_k = 0` (link value `-Inf`): the random effect is removed
#' from the quadrature and every random-effect correlation involving `k` is
#' fixed at 0. Fixed parameters are exempt from R3c and R4,
#' so the fit can be regular, with standard errors for every other
#' parameter; full ML keeps the same parameters fixed. The outcomes are
#' listed in `fit$re_boundary` (and `fit$flags$re_boundary`) and a warning
#' is given. Inference on `sd_b_k` itself is non-standard at the boundary
#' of the parameter space (Self and Liang 1987): the standard errors of the
#' other parameters treat `sd_b_k = 0` as known, and a test of
#' `sd_b_k = 0` has a mixture null distribution. A `log_sd_b` given in
#' `fixed` is left as given. The rule also applies to a single outcome
#' (`K = 1`).
#'
#' The same refit is made when the step-1 maximum is irregular only
#' through `log_sd_b_k` (its link-scale standard error fails R3c, or
#' `sd_b_k / s_k` is below the lower end of R4e, while every other
#' condition holds), which happens when the optimiser stops on the flat
#' ridge just above `0.02`. The boundary fit is then kept if it is regular
#' and the likelihood-ratio statistic `2 (loglik - loglik(sd_b_k = 0))`
#' does not reject `sd_b_k = 0` at the 5% level of the 50:50 mixture of
#' `chi2(0)` and `chi2(1)`, i.e. is at most `qchisq(0.90, 1) = 2.71`;
#' otherwise the irregular fit is kept. `fit$re_boundary_test` records the
#' trigger and the statistic for each outcome.
#'
#' Under either trigger the refit is adopted only if the boundary is a
#' maximum. On the log scale the score of `log_sd_b_k`
#' vanishes as `sd_b_k` goes to 0 whatever the data, so a run that did not
#' converge can stop there. The step-1 log-likelihood is evaluated on a
#' line that leaves the refit (`sd_b_k` from 0.02 to 0.75 times `s_k`, at a
#' constant variance of `b + e` when the scale is free; parameters in
#' `fixed` keep their values on the line and in the run made from it). Its
#' best point is compared with a reference: under the first trigger the
#' refit itself; under the second the higher of the selected step-1 run and
#' the refit (the two terms of the likelihood-ratio rule; `maximum` then
#' says that no point of the line is above every step-1 run made so far,
#' and the log-likelihood can rise along the line by up to 1.35). When the
#' best point is more than 0.01 above the reference, the refit is not
#' adopted, a run with `sd_b_k` free starts from that
#' point (run `i<pass>`), and the selection and the two triggers are applied
#' again (three passes at most; the rule stops earlier, with a warning,
#' when the run does not change the selection). Under the first trigger,
#' when that run comes back to `sd_b_k/s_k < 0.02`, the band that the rule
#' treats as the boundary, with a small score (rule R2), without a
#' contribution at the numerical floor and at a log-likelihood not below
#' the point it started from, the rise seen on the line leads back into
#' the band: the reference becomes that run and the
#' refit is adopted, with `maximum` `TRUE` (`returned` in the record). The
#' run need not have converged, and this does not say that the likelihood
#' has a maximum inside the band. `fit$re_boundary_test` then
#' has `maximum`
#' (`FALSE` when the refit is not adopted for this reason), `slope` (the
#' forward difference of the log-likelihood in
#' `sd_b_k^2` at the boundary), `probe_gain` and `probe_reference`.
#' [panel_cfcop()] applies
#' the same rule to its step 1. The refits of (b) below, which
#' can also fix an `sd_b` at 0 in the joint stages, are not probed.
#'
#' The rule is extended to the joint stages. (a) When the selected
#' maximum of IFM step 2 or of full ML is irregular only through
#' random-effect correlations (`|r|` above the R4a bound, or a link-scale
#' standard error above the R3c bound), the stage is refitted with those
#' correlations fixed at 0. If both random effects of each pair are weak (the
#' larger `sd_b/s` of the pair at most 0.5; their correlation is then not
#' identified) the refit
#' is kept unless the likelihood-ratio statistic exceeds
#' `qchisq(1 - 1e-5, q)` (19.5 for one correlation; a correlation the data
#' support overwhelmingly is not set to 0); otherwise only when the
#' statistic is at most `qchisq(0.95, q)` (`q` correlations), so that a
#' well-supported correlation of strong random effects is not replaced by 0
#' (the irregular fit is then kept). (b) Full ML repeats the step-1 checks: an
#' outcome whose `sd_b/s` falls below the lower end of R4e, or whose
#' `log_sd_b` fails R3c while every other condition holds, is refitted at
#' `sd_b = 0` (with its free correlations at 0), down to no random effect at
#' all; the refit is kept when the statistic is at most the 5% point of the
#' 50:50 `chi2(q)/chi2(q + 1)` mixture, `q` the number of free correlations
#' fixed with it (2.71, 5.14, 7.05 for `q = 0, 1, 2`). Outcomes are removed one
#' at a time, and the check is repeated on each refit (at most `K + 1`
#' passes); the passes are kept only if every restriction passes its rule and
#' the final maximum is regular. `fit$re_corr_fixed` lists the correlations
#' fixed by (a), `fit$boundary_refits` records every pass (stage, kind,
#' parameters, `sd_b/s`, statistic, degrees of freedom, critical value,
#' accepted), the outcomes of (b) are added to `fit$re_boundary` and
#' `fit$re_boundary_test`, and the refit runs are labelled `z<pass>.<i>`
#' (step 2) and `mb<pass>.<i>` (ML) in `fit$runs`. As for step 1, the standard
#' errors treat the fixed values as known; with discrete margins and a small
#' but non-zero `sd_b` they can understate the sampling variability.
#'
#' @section Data rules:
#' Rows are sorted by entity and period; the estimation sample is listwise
#' over all outcomes and regressors; entity means are computed on it. A
#' Mundlak mean collinear with the other columns is dropped with a message.
#' `cre_ti = "intercept"` adds indicators of the number of periods `Ti`,
#' `"interact"` also interacts the means with them (Wooldridge 2019); a
#' random-effect variance that depends on `Ti` is not implemented. Entities
#' with one period are kept. If no entity has two periods the function
#' stops unless `re = "none"`, because with one period the random-effect
#' covariance and the period copula are not identified separately. Ordered outcomes are
#' recoded to `1..J` (at least three observed categories).
#'
#' @param formula Either a formula with a `cbind()` response, e.g.
#'   `cbind(y1, y2) ~ x1 + x2` (the same regressors in every equation), or a
#'   list of `K` two-sided formulas (one per outcome, regressors may
#'   differ). A single response gives the univariate correlated random
#'   effects model (`K = 1`). An outcome must not be a regressor of another
#'   equation: such a recursive (triangular) system is not the model of this
#'   function, and the formula is refused. Under `method = "ifm"` the margin
#'   of that equation would be estimated as if the regressor were exogenous,
#'   and `cre = "mundlak"` would add the entity mean of the outcome, which
#'   is endogenous, to it: neither is a coherent estimator of a recursive
#'   model. The likelihood of `method = "ml"` with `cre = "none"` is that of
#'   a triangular system (full-information maximum likelihood: the outcome
#'   on the right-hand side is endogenous in that equation through the
#'   period copula and the random effects), and this one combination is
#'   fitted for research use with `control = list(allow_recursive = TRUE)`
#'   and a warning. It is identified by an exclusion restriction, a
#'   regressor of the equation of that outcome that is left out of the
#'   equation it enters (when the outcome on the right-hand side is
#'   discrete, the functional form can stand in for it; not when only the
#'   other outcome is discrete); the case is outside the documented scope of
#'   Model B, its standard errors and estimands have not been validated, and [ape()],
#'   [joint_prob()] and [dependence()] ignore the recursion. Only a
#'   triangular system is fitted: outcomes that are regressors of each
#'   other's equations, directly or through a third equation, form a
#'   simultaneous system, of which this likelihood is not the likelihood,
#'   and are refused under every method. An outcome among the regressors of
#'   its own equation is refused. For one continuous endogenous regressor
#'   see [panel_cfcop()], which accepts no outcome on a right-hand side.
#' @param data A data frame or [panel_data()] object.
#' @param id,time Entity and period columns (optional for `panel_data`).
#' @param margins Character vector of length `K`: `"gaussian"`, `"probit"`,
#'   `"oprobit"`, `"poisson"`, `"negbin"` (NB2) or `"tobit"` (left-censored
#'   at zero).
#' @param copula Period copula. `K = 2`: `"independence"`, `"gaussian"`,
#'   `"t"`, `"clayton"`, `"gumbel"`, `"frank"`. `K = 3`: `"gaussian"`, `"t"`,
#'   one family name for all pair copulas, or
#'   `list(tree1a = , tree1b = , tree2 = )` (no `"t"` inside a mixed list).
#' @param rotation 0, 90, 180 or 270 (Clayton and Gumbel); for `K = 3` a
#'   scalar or a vector named `tree1a`, `tree1b`, `tree2`.
#' @param pivot `K = 3`: name or position of the pivot outcome; `NULL`
#'   chooses among the Gaussian (else Tobit, else all) outcomes the one most
#'   dependent on the other two.
#' @param nu Student-t degrees of freedom: `"auto"` (estimated if some
#'   margin is Gaussian or Tobit, else fixed at 8 with a message),
#'   `"estimate"`, or a number greater than 2 (fixed).
#' @param cre `"mundlak"` (entity means of the time-varying regressors of
#'   each equation) or `"none"`.
#' @param cre_means `"own"` (means of the equation's own regressors) or
#'   `"all"` (of the union over equations).
#' @param cre_ti `"none"`, `"intercept"` or `"interact"`.
#' @param re Random effects: `"correlated"`, `"diagonal"` (uncorrelated
#'   across outcomes) or `"none"` (no random effects, no Mundlak means).
#' @param method `"ifm"` or `"ml"`.
#' @param nq Gauss-Hermite nodes per dimension (default 7 for `K <= 2`, 5
#'   for `K = 3`). The univariate models of IFM step 1 use at least 7.
#'   Memory grows like `nq^D`: the margins of all nodes and periods of one
#'   entity are held at once (about 120 MB for `K = 3`, 10 periods and
#'   `nq = 15`; see [quad_check()]).
#' @param adaptive Adaptive quadrature (`TRUE`); `FALSE` needs
#'   `control$allow_nonadaptive = TRUE` (tests only).
#' @param pivot_rule Composite rule of the pivot integrals: `"dense"`
#'   (default, rule D on every row) or `"standard"` (rules S and D by row
#'   type).
#' @param n_starts Named integer vector with elements `margin`, `dep`, `ml`
#'   (defaults 2, 6, 4; 2, 3, 2 with a discrete-type pivot). Missing
#'   elements take their default.
#' @param seed Integer seed of the perturbed starts. The session's random
#'   number generator state is restored.
#' @param vcov `"sandwich"` (default; Godambe for IFM, entity-clustered
#'   sandwich for ML) or `"hessian"` (inverse Hessian; ML only).
#' @param fixed Named numeric vector of link-scale values (names as in
#'   `coef(fit)`) held fixed. Values must be finite, except `-Inf` for a
#'   `<outcome>:log_sd_b`, which fixes `sd_b = 0`: the random effect is removed
#'   from the quadrature and its correlations are fixed at 0.
#' @param control List of tuning options: `maxit` (500), `reltol` (1e-10),
#'   `outer_max` (10), `polish_max` (5), `check_gradient` (`FALSE`),
#'   `force_vcov` (`FALSE`), `allow_nonadaptive` (`FALSE`), `allow_slow_ml`
#'   (`FALSE`), `allow_recursive` (`FALSE`; see `formula`), `quad_check`
#'   (`TRUE`; the check with `2 nq + 1` nodes; the
#'   pivot-integral check always runs), `tol_abs` (1e-2; alias
#'   `tol_delta_loglik`) and `tol_per_entity` (1e-4; the same default in
#'   [panel_dyncop()] and [panel_cfcop()]): the node check flags
#'   `abs(delta_loglik) > max(tol_abs, tol_per_entity * N)`;
#'   `tol_delta_pivot` (1e-4), `kendall_max` (2000), `trace` (`FALSE`),
#'   `threads` (threads of the compiled likelihood; default
#'   `getOption("PanelAI.threads")`, otherwise 2;
#'   under `R CMD check` 1 by default and at most 2, and never more than
#'   `OMP_THREAD_LIMIT`),
#'   and `regular`, a named list of thresholds of the regular-maximum rule
#'   (section "Regular-maximum rule"); entries not given keep their
#'   defaults.
#' @section Regular-maximum rule:
#' The thresholds of the rule are entries of `control$regular` (defaults
#' in parentheses); all conditions are evaluated on the internal (scaled
#' link) parameters, and fixed parameters are exempt from R3c and R4.
#' The defaults of R2a, R2b, R3b and R3c were calibrated by Monte Carlo
#' and differ between the margin stage (one-outcome fits,
#' the first step of IFM) and the joint stage (the dependence step of IFM
#' and full ML); they are given as margin / joint. A value given in
#' `control$regular` applies to both stages.
#' * `R2a` (`1e-6` / `3.16e-7`): largest absolute score divided by `N`.
#' * `R2b` (`1e-10` / `1e-10`): Newton decrement `S' (-H)^{-1} S`. The
#'   Newton polish after BFGS stops when R2a and R2b hold, with the same
#'   values.
#' * `R3b` (`1e-8` / `1e-8`): smallest eigenvalue of the Hessian scaled to
#'   unit diagonal (lower bound).
#' * `R3c` (`10` / `1`): link-scale standard error of every random-effect,
#'   variance, dispersion and copula parameter (upper bound). The
#'   degrees of freedom of the t copula are exempt (they get no
#'   Wald inference; R4d guards their range), and the Frank parameter, whose
#'   link is the identity, is measured on the `atanh(tau)` scale by the
#'   delta method.
#' * `R3c_smallN` (`FALSE` / `TRUE`) and `R3c_Nref` (`200`): with
#'   `R3c_smallN = TRUE` the bound is `R3c * max(1, sqrt(R3c_Nref / N))`,
#'   i.e. `max(1, sqrt(200 / N))` for the joint stage, so that it is
#'   unchanged for `N >= 200` and scales like the standard errors below
#'   200 entities. The joint bound `1` was calibrated for `N >= 200` with
#'   Gaussian and probit margins; the small-panel scaling and the Frank and
#'   `nu` rules are still to be validated on count, ordered and Tobit
#'   margins.
#' * `R3c_form` (`"absolute"`) and `R3c_scaled` (`30`): with
#'   `R3c_form = "scaled"`, R3c bounds the standard error times `sqrt(N)`
#'   (the per-entity scale) by `R3c_scaled` instead; standard errors shrink
#'   like `1/sqrt(N T)`, so the absolute bound is weaker in larger panels.
#'   The default `30` equals the absolute bound `3` at `N = 100`.
#'   `R3c_smallN` does not apply to this form.
#' * `R4a` (`0.995`): absolute random-effect correlations (pairwise and
#'   partial).
#' * `R4b` (`0.90`): absolute Kendall's tau of every pair copula.
#' * `R4c_clayton` (`0.01`), `R4c_gumbel` (`1.01`): lower bounds of the
#'   Clayton and Gumbel parameters (independence boundary).
#' * `R4d` (`c(2.1, 100)`): range of the t degrees of freedom, when
#'   estimated.
#' * `R4e` (`c(0.02, 1e3)`): range of `sd_b / s` (`s = sigma` for Gaussian
#'   and Tobit margins, 1 otherwise).
#' * `R4f_sigma` (`1e-4`): lower bound of `sigma / sd(y)`; `R4f_alpha`
#'   (`c(1e-4, 1e3)`): range of the negative binomial `alpha`; `R4f_gap`
#'   (`1e-6`): lower bound of the gaps between ordered-probit thresholds.
#'
#' The R4 values are conventions. `fit$runs` reports the
#' diagnostics of every run (`max_score`, `decrement`, `min_eig_scaled`,
#' `max_se_link`, the largest unscaled standard error checked by R3c, and
#' `R3c_bound`, the bound it was compared with), `fit$control$regular` the
#' entries given by the user and `fit$control$regular_used` the thresholds
#' used in each stage (`margin`, `joint`).
#' @return An object of class `c("panelai_fit", "panelai_mcopula")`. Besides
#'   the elements common to `panelai_fit` objects it holds `par` (link
#'   scale, equal to `coefficients`), `par_natural`, `loglik`, `ll_i`,
#'   `scores` (`N x p` entity scores of the joint log-likelihood, link
#'   scale; for IFM these are the joint scores at the IFM estimate, whose
#'   margin columns are not the IFM estimating functions: the estimating
#'   functions of IFM enter through `influence` and `ifm`), `hessian`
#'   (internal scale, free parameters; for IFM its columns for the
#'   dependence parameters), `vcov_all`,
#'   `runs` (one row per optimisation run) and `runs_par`, `regular`,
#'   `flags` (selection flags of the reported stage; `flags$stages` holds
#'   those of every stage: `step1` per outcome, `step2`, `ml`;
#'   `flags$re_boundary` marks random effects at the boundary),
#'   `re_boundary` (outcomes whose `sd_b` is fixed at 0, section "Random
#'   effects at the boundary"), `re_boundary_test` (per outcome, `NULL` or
#'   the trigger of the boundary refit, the likelihood-ratio statistic
#'   `lr`, its critical value `crit` and whether the boundary fit was
#'   `accepted`), `re_corr_fixed` (random-effect correlations fixed at 0 by
#'   rule (a) of section "Random effects at the boundary";
#'   `flags$re_corr_fixed`), `boundary_refits` (one record per refit pass of
#'   that section), `reported_run` (stage and label of the reported
#'   run in `runs`), `pivot`, `order`, `quad`, `ifm`, `timing`,
#'   `layout`, `influence` (`N x p`, the influence function of the
#'   estimator, link scale; `NA` when the standard errors are), `frame` (the
#'   regressor variables of the estimation sample) and the internal model
#'   object.
#' @references Gunawan, D., Carter, C. K., Fiebig, D. G. and Kohn, R.
#'   (2017). Efficient Bayesian estimation for flexible panel models for
#'   multivariate outcomes: impact of life events on mental health and
#'   excessive alcohol consumption. arXiv:1706.03953.
#'
#'   Joe, H. (2005). Asymptotic efficiency of the two-stage estimation
#'   method for copula-based models. Journal of Multivariate Analysis, 94,
#'   401-419. \doi{10.1016/j.jmva.2004.06.003}
#'
#'   Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
#'   likelihood estimators and likelihood ratio tests under nonstandard
#'   conditions. Journal of the American Statistical Association, 82,
#'   605-610. \doi{10.1080/01621459.1987.10478472}
#'
#'   Wooldridge, J. M. (2019). Correlated random effects models with
#'   unbalanced panels. Journal of Econometrics, 211, 137-150.
#'   \doi{10.1016/j.jeconom.2018.12.010}
#' @seealso [panel_mcopula_sim()], [ape()], [joint_prob()],
#'   [dependence()], [panelai_mcopula-methods], [quad_check()],
#'   [profile_nu()].
#' @examples
#' d <- panel_mcopula_sim(N = 60, T = 3, margins = c("gaussian", "probit"),
#'                        copula = "gaussian", seed = 1)
#' fit <- panel_mcopula(cbind(y1, y2) ~ x1 + x2, d, id = "id", time = "time",
#'                      margins = c("gaussian", "probit"),
#'                      n_starts = c(margin = 1, dep = 1))
#' fit
#' coef(fit, scale = "natural")
#' \donttest{
#' summary(fit)
#' dependence(fit)
#' ape(fit, outcome = "y2", variable = "x1")
#' fit_ml <- panel_mcopula(list(y1 ~ x1 + x2, y2 ~ x1), d, id = "id",
#'                         time = "time", margins = c("gaussian", "probit"),
#'                         method = "ml", n_starts = c(margin = 1, dep = 2, ml = 2))
#' summary(fit_ml)
#' }
#' @export
panel_mcopula <- function(formula, data, id = NULL, time = NULL, margins,
                          copula = "gaussian", rotation = 0, pivot = NULL,
                          nu = "auto", cre = c("mundlak", "none"),
                          cre_means = c("own", "all"),
                          cre_ti = c("none", "intercept", "interact"),
                          re = c("correlated", "diagonal", "none"),
                          method = c("ifm", "ml"), nq = NULL, adaptive = TRUE,
                          pivot_rule = c("dense", "standard"), n_starts = NULL,
                          seed = 1L, vcov = c("sandwich", "hessian"), fixed = NULL,
                          control = list()) {
  cre <- match.arg(cre)
  cre_means <- match.arg(cre_means)
  cre_ti <- match.arg(cre_ti)
  re <- match.arg(re)
  method <- match.arg(method)
  pivot_rule <- match.arg(pivot_rule)
  vcov <- match.arg(vcov)
  formulas <- NULL
  if (is.list(formula) && !inherits(formula, "formula")) {
    formulas <- formula
    ok <- vapply(formulas, function(f) inherits(f, "formula") && length(f) == 3L, NA)
    if (!length(formulas) || !all(ok))
      stop("`formula` must be a formula or a list of two-sided formulas.", call. = FALSE)
    yn <- vapply(formulas, function(f) {
      v <- all.vars(f[[2L]])
      if (length(v) != 1L || !is.name(f[[2L]]))
        stop("Each formula of the list must have a single variable as response.",
             call. = FALSE)
      v
    }, "")
    if (anyDuplicated(yn)) stop("The responses of the formulas must differ.", call. = FALSE)
    rhs <- unique(unlist(lapply(formulas, function(f) attr(stats::terms(f), "term.labels"))))
    resp <- if (length(yn) == 1L) as.name(yn) else as.call(c(as.name("cbind"), lapply(yn, as.name)))
    rhs_expr <- if (length(rhs)) paste(rhs, collapse = " + ") else "1"
    formula <- stats::as.formula(paste(deparse(resp), "~", rhs_expr), env = environment(formulas[[1L]]))
  }
  panel_engine(formula, data, id, time, "mcopula", vcov,
               list(margins = margins, formulas = formulas, copula = copula,
                    rotation = rotation, pivot = pivot, nu = nu, cre = cre,
                    cre_means = cre_means, cre_ti = cre_ti, re = re, method = method,
                    nq = nq, adaptive = adaptive, pivot_rule = pivot_rule,
                    n_starts = n_starts, seed = seed, fixed = fixed, control = control),
               match.call())
}

# Interface notes.
# * `formula` (not `formulas`): a cbind() formula or a list of formulas, so
#   that panel_lm(model = "mcopula") and panel_mcopula() share the formula
#   argument of the registry.
# * `threads` is not an argument but control$threads: the period
#   contributions of each entity (the parallel phase of src/loglik.cpp) run on
#   OpenMP threads with the package's own thread-safe numerics, while the
#   margins (R math library) and the quadrature sums stay serial.
# * `pivot_rule` defaults to "dense" (rule D on every row; see .mcop_rule_set()).
# * `vcov = "hessian"` is refused for IFM (the IFM variance is the Godambe
#   matrix; the naive inverse Hessian of step 2 is stored as ifm$V_naive).
# * fit$runs is a data frame without the parameter vectors, which are in the
#   matrix fit$runs_par (one row per run, reported link scale).
# * Fixed parameters keep zero rows and columns in vcov() and NA standard
#   errors in summary().
# * Node check: the check (2 nq + 1 nodes) flags
#   |delta log L| > max(tol_abs, tol_per_entity * N), defaults 1e-2 and
#   1e-4, rather than an absolute threshold of 1e-2 alone, and reports the
#   largest change of one entity's contribution. Reason: log L is a sum of N
#   entity terms whose quadrature errors add up, so the absolute threshold
#   warns routinely for large panels at the default nq (measured: K = 2,
#   N = 500, nq = 7: 0.05; K = 3, N = 300, nq = 5: 0.05-0.07), i.e. about
#   1e-4 per entity. control$tol_delta_loglik is kept as an alias of
#   control$tol_abs.
#   The default tol_per_entity is 1e-4, one rule for Models B, C and D; a
#   larger value, 3e-4, was evaluated and not adopted. Evidence from a Monte
#   Carlo study in two stages (N = 200-2000; a fit is affected when an
#   estimate moves by more than 0.1 SE with 2 nq + 1 nodes):
#   - second stage (9,885 regular fits with a Newton shift, 278 affected): 1e-4
#     flags 9.3% of the unaffected and 98.2% of the affected fits, 3e-4 flags
#     1.8% and 88.8%. The 88.8% is carried by the 199 affected fits of the
#     nq = 3 arm, which both values flag; of the 75 affected fits at the
#     default nq = 7 (74 in one serially dependent design), 3e-4 flags
#     45 (60%) and 1e-4 flags 70 (93%);
#   - first stage (8,726 fits with a shift, all at the default nq, 96 affected,
#     83 of them in the correctly specified designs): 3e-4
#     flags 22 of the 96 (22.9%; none of the 40 at N = 2000) and 0.8% of the
#     unaffected; 1e-4 flags all 96 and 11.1%; 2e-4 flags 54 (56%) and 2.5%;
#   - both stages at the default nq (171 affected, 17,841 unaffected): 1e-4
#     flags 166 (97%), 2e-4 flags 111 (65%), 3e-4 flags 67 (39%); false
#     alarms 9.5%, 3.2%, 1.2%.
#   The smallest grid value with at most 5% false
#   alarms would be 3e-4 on the false-alarm criterion alone; at the default nq
#   that value leaves about six in ten of the moves of 0.1-0.2 SE unflagged,
#   which is why 1e-4 is kept (false alarms of about 10% are the price).
#   Not calibrated for N < 200 (tol_abs binds up to N = 100). Model C has the
#   same value in .dyncop_control_default and Model D takes this default
#   through Model B's control (R/cfcop_prepare.R); the study has no Model C
#   or Model D fit, so for them the value is the common rule, not a
#   calibration (stated in ?panel_dyncop and ?panel_cfcop).
# * The thresholds of the regular-maximum rule are entries of
#   control$regular with the calibrated values as defaults; the Newton polish
#   stops on control$regular$R2a and R2b.
# * Optional per-entity form of R3c:
#   SE * sqrt(N) <= R3c_scaled (control$regular$R3c_form = "scaled", default
#   30 = 3 * sqrt(100)); reason and status at .mcop_regular_default.

# Outcomes among the regressors. `pairs`: "y1 in the equation of y2" for an outcome that is
# a variable of the right-hand side of another equation; `own`: outcomes
# among their own regressors. The comparison is by variable name
# (all.vars()), so a transformation of an outcome on either side counts and a
# lag stored in another column does not. `cycle`: the outcomes of a cycle of
# the directed graph "outcome -> equation in which it is a regressor"
# e.g. y1 in the equation of y2 and y2 in that of y1,
# or a cycle through three equations. Such a system is simultaneous, not
# triangular. The nodes of the cycles are what is left when the equations
# without an outcome of the rest on their right-hand side, and then the
# outcomes that enter no equation of the rest, are removed in turn.
.mcop_recursive <- function(fs, formulas, K) {
  lhs <- fs$formula[[2L]]
  yv <- if (is.call(lhs) && identical(lhs[[1L]], as.name("cbind")))
    lapply(as.list(lhs)[-1L], all.vars) else list(all.vars(lhs))
  if (length(yv) != K)
    return(list(pairs = character(0), own = character(0), cycle = character(0)))
  rv <- lapply(seq_len(K), function(k) all.vars(stats::delete.response(
    if (is.null(formulas)) fs$terms else stats::terms(formulas[[k]]))))
  pairs <- character(0)
  own <- character(0)
  A <- matrix(FALSE, K, K)   # A[l, k]: outcome l is a regressor of equation k
  for (k in seq_len(K)) for (l in seq_len(K)) {
    hit <- intersect(yv[[l]], rv[[k]])
    if (!length(hit)) next
    if (k == l) own <- c(own, hit) else {
      A[l, k] <- TRUE
      pairs <- c(pairs, paste0("`", hit, "` in the equation of `",
                               paste(yv[[k]], collapse = ", "), "`"))
    }
  }
  left <- seq_len(K)
  repeat {
    B <- A[left, left, drop = FALSE]
    out <- colSums(B) == 0L | rowSums(B) == 0L
    if (!any(out)) break
    left <- left[!out]
  }
  list(pairs = unique(pairs), own = unique(own),
       cycle = vapply(yv[left], paste, "", collapse = ", "))
}
# The refusal of a simultaneous system, under every
# method and with or without the opt-in: the product of the copula density
# and the margins is the likelihood of a triangular system only. With a
# cycle the Jacobian of the system, |1 - g12 g21| for two continuous
# outcomes, is missing, so the function is not a density and is unbounded
# (the opt-in fitted list(y1 ~ y2 + x1, y2 ~ y1 + x2) to a "log-likelihood"
# of +9001.6 with both correlations at -1); for discrete outcomes a
# simultaneous system has no coherent likelihood without restrictions.
.mcop_cyclic_refusal <- function(rec) {
  paste0("panel_mcopula(): the outcomes ", paste0("`", rec$cycle, "`", collapse = ", "),
         " are regressors of each other's equations (", paste(rec$pairs, collapse = "; "),
         "). This is a simultaneous (cyclic) system, not a triangular one, and the ",
         "likelihood of panel_mcopula() is not its likelihood: for continuous outcomes the ",
         "Jacobian of the system is missing, and for discrete outcomes a simultaneous system ",
         "has no coherent likelihood without restrictions. It is refused under every method; ",
         "control$allow_recursive is for triangular systems only.")
}
# The warning of a recursive system fitted under the opt-in (method = "ml",
# cre = "none", control$allow_recursive = TRUE), given after the cycle
# check, so that the system is triangular. The fit
# is the full-information maximum likelihood of that system, a model in
# which the outcome on the right-hand side is an endogenous regressor, and
# what the user has to know
# is what identifies it: an exclusion restriction. Without one a Gaussian
# system is not identified (no regular maximum, R3b).
# The functional form identifies without an
# exclusion when the outcome on the right-hand side is discrete, as in the
# classical triangular probit, not when only the other outcome is. Without
# an exclusion (N = 400, T = 4, Gaussian copula) a probit outcome in a
# Gaussian equation gave a regular fit, and a Gaussian outcome in a probit
# equation none: with a continuous outcome on the right and Gaussian
# dependence its coefficient and the correlation enter the conditional model
# through one combination.
.mcop_recursive_warning <- function(pairs) {
  paste0("panel_mcopula(): an outcome is a regressor of another equation (",
         paste(pairs, collapse = "; "), "). The fit is the full-information maximum ",
         "likelihood of this recursive (triangular) system, in which that outcome is ",
         "endogenous in the equation it enters, through the period copula and the random ",
         "effects. It is identified by an exclusion restriction: a regressor of the equation ",
         "of that outcome that is left out of the equation it enters (when that outcome is ",
         "discrete, the functional form can stand in for it, not when only the other outcome ",
         "is discrete; with neither, the model is not identified). The case is not in the ",
         "documented scope of Model B, and its standard errors and estimands have not been ",
         "validated (fitted because control$allow_recursive = TRUE); ape(), joint_prob() and ",
         "dependence() ignore the recursion.")
}
# The refusal: the default
# path is not a coherent estimator of any recursive model. IFM fits the
# margin of the equation as if the outcome on its right-hand side were
# exogenous, and the Mundlak mean of that outcome is endogenous. Only the
# likelihood of method = "ml" with cre = "none" is that of the triangular
# system, and it needs the opt-in until the recursive case is specified and
# its estimands are validated.
.mcop_recursive_refusal <- function(pairs, method, cre, allow) {
  why <- c(if (identical(method, "ifm"))
    "method = \"ifm\" estimates the margin of that equation as if the regressor were exogenous",
    if (identical(cre, "mundlak"))
      "cre = \"mundlak\" adds the entity mean of the outcome, which is endogenous, to that equation")
  if (!length(why) && isTRUE(allow)) return(NULL)
  paste0("panel_mcopula(): an outcome is a regressor of another equation (",
         paste(pairs, collapse = "; "), "). This is a recursive (triangular) system, which ",
         "Model B does not cover. ",
         if (length(why)) paste0("It is refused here: ", paste(why, collapse = ", and "), ". "),
         "Only method = \"ml\" with cre = \"none\" has the likelihood of a recursive system; ",
         "that fit is made for research use with control = list(allow_recursive = TRUE) and ",
         "a warning (the case is outside the documented scope of Model B and has not been ",
         "validated). For one ",
         "continuous endogenous regressor see panel_cfcop().")
}

# The registry fitter (the plugin contract): fit(fs, vcov, ...).
fit_mcopula <- function(fs, vcov = "sandwich", margins = NULL, formulas = NULL,
                        copula = "gaussian", rotation = 0, pivot = NULL, nu = "auto",
                        cre = "mundlak", cre_means = "own", cre_ti = "none",
                        re = "correlated", method = "ifm", nq = NULL, adaptive = TRUE,
                        pivot_rule = "dense", n_starts = NULL, seed = 1L, fixed = NULL,
                        control = list(), ...) {
  t_all <- proc.time()[[3L]]
  cre <- match.arg(cre, c("mundlak", "none"))
  cre_means <- match.arg(cre_means, c("own", "all"))
  cre_ti <- match.arg(cre_ti, c("none", "intercept", "interact"))
  re <- match.arg(re, c("correlated", "diagonal", "none"))
  method <- match.arg(method, c("ifm", "ml"))
  pivot_rule <- match.arg(pivot_rule, c("dense", "standard"))
  control <- .mcop_control(control)
  # thread count of every compiled likelihood call of this fit
  op_threads <- options(PanelAI.threads = control$threads)
  on.exit(options(op_threads), add = TRUE)
  K <- fs$K
  if (is.null(margins)) stop("`margins` is required for model \"mcopula\".", call. = FALSE)
  if (length(margins) != K)
    stop("`margins` has length ", length(margins), " but there are ", K, " outcome(s).",
         call. = FALSE)
  bad <- setdiff(margins, .mcop_margins)
  if (length(bad)) stop("Unknown margin(s): ", paste(bad, collapse = ", "), ".", call. = FALSE)
  if (K > 3L)
    stop("Model B is implemented for at most K = 3 outcomes.", call. = FALSE)
  if (!is.null(formulas) && length(formulas) != K)
    stop("The number of formulas must equal the number of outcomes.", call. = FALSE)
  if (!isTRUE(adaptive) && !isTRUE(control$allow_nonadaptive))
    stop("`adaptive = FALSE` is far less accurate and is allowed only with ",
         "control$allow_nonadaptive = TRUE (tests).", call. = FALSE)
  if (vcov == "hessian" && method == "ifm" && K > 1L)
    stop("vcov = \"hessian\" is available for method = \"ml\" only; the IFM ",
         "variance is the Godambe (sandwich) matrix.", call. = FALSE)
  if (K == 1L) {
    copula <- "independence"
    method <- "ml"
  }
  .mcop_check_fixed(fixed)
  notes <- character(0)
  warns <- character(0)
  # 1. outcomes and their checks
  Y0 <- fs$Y
  ynames <- colnames(Y0)
  if (is.null(ynames) || anyDuplicated(ynames)) {
    ynames <- paste0("y", seq_len(K))
    colnames(Y0) <- ynames
  }
  oc <- .mcop_check_outcomes(Y0, margins)
  Y <- oc$Y
  if (re != "none" && all(fs$Ti == 1L)) stop(.mcop_rule7, call. = FALSE)
  # Outcomes among the regressors: an outcome used
  # as a regressor of another equation is not accepted silently. It is
  # refused under method = "ifm" or cre = "mundlak", and fitted with a
  # warning under method = "ml" with cre = "none" and the opt-in
  # control$allow_recursive = TRUE. A cyclic
  # (simultaneous) system is refused under every method.
  rec <- .mcop_recursive(fs, formulas, K)
  if (length(rec$own))
    stop("The outcome ", paste0("`", rec$own, "`", collapse = ", "), " is among the regressors ",
         "of its own equation.", call. = FALSE)
  if (length(rec$cycle)) stop(.mcop_cyclic_refusal(rec), call. = FALSE)
  if (length(rec$pairs)) {
    refusal <- .mcop_recursive_refusal(rec$pairs, method, cre, control$allow_recursive)
    if (!is.null(refusal)) stop(refusal, call. = FALSE)
    warns <- c(warns, .mcop_recursive_warning(rec$pairs))
    notes <- c(notes, paste0("Recursive system (", paste(rec$pairs, collapse = "; "),
                             "): outside the model of panel_mcopula(); see the warning."))
  }
  # 2. designs and internal scaling
  ds <- .mcop_designs(fs, formulas, margins, cre, cre_means, cre_ti, re)
  for (nt in ds$notes) message(nt)
  notes <- c(notes, ds$notes)
  Wsc <- lapply(seq_len(K), function(k) sweep(ds$W[[k]], 2L, ds$recipe[[k]]$scale, "/"))
  # The univariate step-1 models use at least 7
  # nodes (their cost is negligible); with fewer nodes the outer adaptation
  # loop may not settle within 10 iterations (measured: Poisson,
  # N = 60, nq = 3).
  nq_uni <- if (is.null(nq)) 7L else if (K == 1L) as.integer(nq) else
    max(7L, as.integer(nq))
  um <- lapply(seq_len(K), function(k) {
    Yk <- Y[, k, drop = FALSE]
    .mcop_model(Yk, list(Wsc[[k]]), fs$g, margins[k], re = if (re == "none") "none" else "correlated",
                nq = nq_uni, adaptive = adaptive, pivot_rule = pivot_rule, J = oc$J[k])
  })
  um0 <- lapply(seq_len(K), function(k)
    .mcop_model(Y[, k, drop = FALSE], list(Wsc[[k]]), fs$g, margins[k], re = "none",
                pivot_rule = pivot_rule, J = oc$J[k]))
  # outcome of a layout row from its name (univariate layouts have k = 1)
  scale_of <- function(lay) {
    s <- rep(1, nrow(lay))
    for (j in which(lay$type == "coef")) {
      kk <- which(startsWith(lay$name[j], paste0(ynames, ":")))[1L]
      cn <- substring(lay$name[j], nchar(ynames[kk]) + 2L)
      s[j] <- ds$recipe[[kk]]$scale[[cn]]
    }
    s
  }
  to_int <- function(v, lay) {
    if (!length(v)) return(numeric(0))
    sc <- scale_of(lay)
    v * sc[match(names(v), lay$name)]
  }
  # 3. defaults of n_starts
  # 4. step 1
  t1 <- proc.time()[[3L]]
  fixed_uni <- if (length(fixed)) {
    allu <- do.call(rbind, lapply(um, `[[`, "layout"))
    # K = 1: the univariate layout is the whole model
    if (K == 1L && length(unk <- setdiff(names(fixed), allu$name)))
      stop("Unknown names in `fixed`: ", paste(unk, collapse = ", "), ".", call. = FALSE)
    fu <- fixed[names(fixed) %in% allu$name]
    to_int(fu, allu)
  } else numeric(0)
  ns <- .mcop_nstarts(n_starts, FALSE)
  step1 <- .mcop_step1(um, um0, fixed_uni, ns[["margin"]], control, seed)
  # small random-effect standard deviations: with sd_b free, the
  # outcome is refitted at the boundary sd_b = 0 (boundary rule)
  br <- .mcop_boundary_refit(step1, um, um0, fixed_uni, ynames, margins, ns[["margin"]],
                             control, seed, re)
  step1 <- br$step1
  bnd <- br$bnd
  # sd_b fixed at 0 by the user (left as given by the boundary rule) is a
  # boundary outcome for the computations below
  ubnd <- vapply(seq_len(K), function(k)
    isTRUE(unname(fixed_uni[paste0(ynames[k], ":log_sd_b")]) == -Inf), NA)
  atb <- bnd | ubnd
  # every step-1 run of an outcome failed: stop with the outcome
  for (k in seq_len(K)) {
    r1 <- step1[[k]]$run
    if (!is.finite(r1$loglik) || is.null(r1$H))
      stop("IFM step 1 failed for outcome `", ynames[k], "` (",
           if (nzchar(r1$message %||% "")) r1$message else "no finite maximum", ").",
           call. = FALSE)
  }
  for (k in seq_len(K)) warns <- c(warns, step1[[k]]$sel$warnings)
  t1 <- proc.time()[[3L]] - t1
  par1 <- lapply(step1, function(s) s$run$par)
  small <- rep(FALSE, K)
  if (re != "none") for (k in seq_len(K)) {
    pk <- .mcop_unpack(par1[[k]], um[[k]])
    sk <- if (margins[k] %in% c("gaussian", "tobit")) pk$sigma[1L] else 1
    small[k] <- atb[k] || pk$sd_b[1L] / sk < 0.02
  }
  frame <- .mcop_frame(fs, ds)
  ubnd_note <- function(zu = character(0), zrep = character(0)) {
    msg <- paste0("sd_b of ", paste(ynames[ubnd], collapse = ", "), " fixed at 0 by `fixed`: ",
                  "the random effect is removed from the quadrature",
                  if (length(zu)) paste0(" and the correlation(s) ", paste(zu, collapse = ", "),
                                         " are fixed at 0"),
                  if (length(zrep)) paste0(" (the value given in `fixed` for ",
                                           paste(zrep, collapse = ", "), " is replaced by 0)"),
                  ".")
    message(msg)
    msg
  }
  if (K == 1L) {
    if (any(bnd)) warns <- c(warns, .mcop_boundary_warning(ynames, bnd))
    if (any(ubnd)) notes <- c(notes, ubnd_note())
    return(.mcop_finish_uni(fs, um[[1L]], step1[[1L]], ds, oc, margins, vcov, control,
                            notes, warns, t_all, t1, ynames, fixed, nq, adaptive,
                            pivot_rule, re, cre, cre_means, cre_ti, seed, formulas,
                            bnd = bnd, frame = frame))
  }
  # 5. rough residuals and posterior modes
  bhat <- matrix(0, fs$N, K)
  uh <- matrix(0, fs$n, K)
  for (k in seq_len(K)) {
    if (re != "none" && !atb[k]) {
      ad <- step1[[k]]$run$adapt
      if (is.null(ad)) ad <- .mcop_adapt(par1[[k]], um[[k]])
      bhat[, k] <- ad$zhat[, 1L] * .mcop_unpack(par1[[k]], um[[k]])$sd_b[1L]
    }
    uh[, k] <- .mcop_uhat(um[[k]], par1[[k]], bhat[, k])
  }
  # 6. pivot
  if (K == 3L) {
    if (is.null(pivot)) {
      cand <- which(margins == "gaussian")
      if (!length(cand)) cand <- which(margins == "tobit")
      if (!length(cand)) cand <- seq_len(K)
      if (length(cand) > 1L) {
        tt <- matrix(0, K, K)
        for (a in 1:2) for (b in (a + 1L):3) tt[a, b] <- tt[b, a] <-
          abs(.mcop_kendall(uh[, a], uh[, b], control$kendall_max))
        sc <- rowSums(tt)[cand]
        cand <- cand[which.max(sc)]
      }
      pivot <- cand[1L]
    } else if (is.character(pivot)) {
      pivot <- match(pivot, ynames)
      if (is.na(pivot)) stop("`pivot` is not one of the outcomes.", call. = FALSE)
    }
  } else pivot <- NULL
  # 7. nu
  is_t <- (K == 2L && identical(copula, "t")) ||
    (K == 3L && is.character(copula) && length(copula) == 1L && copula == "t")
  nu_fixed <- NULL
  if (is_t) {
    if (identical(nu, "auto")) {
      if (!any(margins %in% c("gaussian", "tobit"))) {
        nu_fixed <- 8
        msg <- paste0("All margins are discrete: the degrees of freedom of the t copula ",
                      "are fixed at nu = 8 (not identified without variation of the ",
                      "indices); use nu = \"estimate\" to estimate them.")
        message(msg)
        notes <- c(notes, msg)
      }
    } else if (is.numeric(nu)) {
      if (length(nu) != 1L || !(nu > 2)) stop("`nu` must be greater than 2.", call. = FALSE)
      nu_fixed <- nu
    } else if (!identical(nu, "estimate")) {
      stop("`nu` must be \"auto\", \"estimate\" or a number > 2.", call. = FALSE)
    }
  }
  # 8. joint model
  jm <- .mcop_model(Y, Wsc, fs$g, margins, copula = copula, rotation = rotation,
                    pivot = pivot, re = re, nq = nq, adaptive = adaptive,
                    pivot_rule = pivot_rule, J = oc$J)
  lay <- jm$layout
  p <- nrow(lay)
  sc <- scale_of(lay)
  if (length(fixed)) {
    unk <- setdiff(names(fixed), lay$name)
    if (length(unk)) stop("Unknown names in `fixed`: ", paste(unk, collapse = ", "), ".",
                          call. = FALSE)
  }
  fixed_int <- to_int(fixed, lay)
  if (!is.null(nu_fixed)) fixed_int[["cop:log_nu_m2"]] <- log(nu_fixed - 2)
  for (k in which(bnd)) fixed_int[[paste0(ynames[k], ":log_sd_b")]] <- -Inf
  zf <- character(0)
  if (any(small) && any(lay$type == "re_z")) {
    zf <- character(0)
    for (k in which(small)) zf <- c(zf, .mcop_zpairs(k, jm, lay))
    zf <- setdiff(unique(zf), names(fixed_int))
    for (z in zf) fixed_int[[z]] <- 0
    if (any(small & !atb))
      warns <- c(warns, paste0("Step-1 random-effect standard deviation below 0.02 ",
                               "(relative) for ", paste(ynames[small & !atb], collapse = ", "),
                               ": the random-effect correlation(s) ", paste(zf, collapse = ", "),
                               " are fixed at 0."))
  }
  if (any(ubnd)) {
    # the correlations of a random effect removed by the user are 0,
    # whatever value `fixed` gives them
    zu <- unique(unlist(lapply(which(ubnd), .mcop_zpairs, jm = jm, lay = lay)))
    zrep <- zu[vapply(zu, function(z) z %in% names(fixed) && isTRUE(fixed[[z]] != 0), NA)]
    for (z in zu) fixed_int[[z]] <- 0
    notes <- c(notes, ubnd_note(zu, zrep))
  }
  if (any(bnd)) {
    # the same for a random effect removed by the boundary rule: its correlations are 0
    # even when `fixed` gives another value
    zb <- unique(unlist(lapply(which(bnd), .mcop_zpairs, jm = jm, lay = lay)))
    zrb <- zb[vapply(zb, function(z) z %in% names(fixed) && isTRUE(fixed[[z]] != 0), NA)]
    for (z in zb) fixed_int[[z]] <- 0
    if (length(zrb)) {
      msg <- paste0("The value given in `fixed` for ", paste(zrb, collapse = ", "),
                    " is replaced by 0: the random effect of ",
                    paste(ynames[bnd], collapse = ", "),
                    " is removed at the boundary.")
      message(msg)
      notes <- c(notes, msg)
    }
    warns <- c(warns, .mcop_boundary_warning(ynames, bnd, zf))
  }
  free <- !(lay$name %in% names(fixed_int))
  dpiv <- .mcop_discrete_pivot(jm)
  ns <- .mcop_nstarts(n_starts, dpiv)
  # margin part of the joint vector from step 1
  psi_m <- stats::setNames(numeric(p), lay$name)
  for (k in seq_len(K)) psi_m[names(par1[[k]])] <- par1[[k]]
  psi_m[names(fixed_int)] <- fixed_int
  # 9. start sets of step 2
  base <- .mcop_dep_base(jm, uh, bhat, control$kendall_max)
  om_free <- free & lay$block %in% c("re", "cop")
  nuv <- if (is.null(nu_fixed)) 8 else nu_fixed
  mk_start <- function(om) {
    s <- psi_m
    s[names(om)] <- om
    s[names(fixed_int)] <- fixed_int
    s
  }
  d1 <- .mcop_omega(jm, base, NULL, 1, nuv)
  notes <- c(notes, attr(d1, "notes"))
  dsets <- list(d1 = d1, d2 = .mcop_omega(jm, base, 0.05, 0, nuv),
                d3 = .mcop_omega(jm, base, 0.5, 1, nuv),
                d4 = .mcop_omega(jm, base, 0.25, 0.5, nuv))
  ndep <- ns[["dep"]]
  if (ndep > 4L) for (r in 5:ndep) {
    dsets[[paste0("d", r)]] <- .mcop_with_seed(seed + r, {
      om <- d1
      jw <- which(om_free[match(names(om), lay$name)])
      om[jw] <- om[jw] + stats::rnorm(length(jw), 0, 0.5)
      om
    })
  }
  dsets <- dsets[seq_len(max(1L, ndep))]
  starts2 <- lapply(dsets, mk_start)
  # 10. timing and the factor-2 rule
  tim <- list()
  tc0 <- proc.time()[[3L]]
  ad0 <- .mcop_get_adapt(starts2[[1L]], jm)
  tim$adapt_seconds <- proc.time()[[3L]] - tc0
  tc0 <- proc.time()[[3L]]
  ev0 <- .mcop_safe_eval(starts2[[1L]], jm, ad0)
  tim$call_seconds <- proc.time()[[3L]] - tc0
  tim$threads <- control$threads
  if (dpiv) {
    # one-thread-equivalent time for the factor-2 rule: a second,
    # warm call with one thread
    op1 <- options(PanelAI.threads = 1L)
    tc0 <- proc.time()[[3L]]
    .mcop_safe_eval(starts2[[1L]], jm, ad0)
    tim$call_seconds_1thread <- proc.time()[[3L]] - tc0
    options(op1)
    fr <- .mcop_factor2(tim$call_seconds, tim$adapt_seconds, jm$n, jm$nq, method,
                        ndep, ns[["ml"]], isTRUE(control$allow_slow_ml),
                        threads = control$threads,
                        call_seconds_1thread = tim$call_seconds_1thread)
    tim$call_seconds_projected <- fr$projected
    message(fr$message)
    if (fr$stop) stop(fr$stop_message, call. = FALSE)
  }
  if (isTRUE(control$check_gradient)) .mcop_check_gradient(starts2[[1L]], jm, free)
  # 11. step 2
  t2 <- proc.time()[[3L]]
  runs2 <- lapply(names(starts2), function(nm) {
    r <- .mcop_run(jm, starts2[[nm]], om_free, control, label = nm)
    r$reg <- .mcop_reg_of(r, jm, om_free, control)
    r
  })
  sel2 <- .mcop_select(runs2, "IFM step 2", lay$name[om_free])
  best2 <- runs2[[sel2$best]]
  runs2_tab <- runs2
  eb14 <- list()
  eb11_ml <- list()
  zfix14 <- character(0)
  reported2 <- best2$label
  reported3 <- NULL
  # weak-random-effect refit (a): step 2 irregular only through RE correlations
  if (!isTRUE(best2$reg$regular) && re == "correlated") {
    er <- .mcop_eb14_refits("IFM step 2", jm, best2, unname(starts2), om_free, control,
                            allow_sdb = FALSE, prefix = "z", ynames = ynames)
    eb14 <- c(eb14, er$recs)
    runs2_tab <- c(runs2, er$runs)
    if (er$accepted) {
      runs2 <- er$runs
      sel2 <- er$sel
      sel2$best <- match(er$best$label, vapply(er$runs, function(r) r$label %||% "", ""))
      best2 <- er$best
      om_free <- er$free
      for (nm in names(er$fx)) fixed_int[[nm]] <- er$fx[[nm]]
      free <- !(lay$name %in% names(fixed_int))
      zfix14 <- unique(c(zfix14, names(er$fx)))
      reported2 <- er$best$label
      for (r in er$recs) warns <- c(warns, .mcop_eb14_warning(r, ynames))
    }
  }
  warns <- c(warns, sel2$warnings)
  t2 <- proc.time()[[3L]] - t2
  psi_ifm <- best2$par
  # 12. Godambe variance
  t3 <- proc.time()[[3L]]
  gd <- .mcop_godambe(jm, psi_ifm, best2$adapt, step1, free)
  t3 <- proc.time()[[3L]] - t3
  ifm_regular <- all(vapply(step1, function(s) isTRUE(s$run$reg$regular), NA)) &&
    isTRUE(best2$reg$regular)
  idx <- which(free)
  ifm <- list(par = psi_ifm / sc, loglik = best2$loglik, regular = ifm_regular,
              V = .mcop_expand_V(gd$V, idx, p, sc, lay$name),
              V_naive = if (length(gd$omega)) {
                Vn <- matrix(0, p, p, dimnames = list(lay$name, lay$name))
                Vn[gd$omega, gd$omega] <- gd$V_naive
                Vn / outer(sc, sc)
              } else NULL,
              D = gd$D, M = gd$M, free_index = idx, step1_regular =
                vapply(step1, function(s) isTRUE(s$run$reg$regular), NA),
              step2_regular = isTRUE(best2$reg$regular))
  # 13. full ML
  runs3 <- list()
  sel3 <- NULL
  if (method == "ml") {
    t4 <- proc.time()[[3L]]
    nml <- ns[["ml"]]
    noise <- function(r) .mcop_with_seed(seed + r, {
      s <- psi_ifm
      jw <- which(free & lay$block %in% c("re", "cop"))
      jm_ <- which(free & !lay$block %in% c("re", "cop"))
      s[jw] <- s[jw] + stats::rnorm(length(jw), 0, 0.25)
      s[jm_] <- s[jm_] + stats::rnorm(length(jm_), 0, 0.05)
      s
    })
    sm <- list(m1 = psi_ifm)
    if (nml >= 2L) {
      ll2 <- vapply(runs2, function(r) r$loglik, 0)
      okr <- vapply(runs2, function(r) isTRUE(r$reg$regular), NA)
      cand <- setdiff(which(okr), sel2$best)
      cand <- cand[vapply(cand, function(j)
        max(abs(runs2[[j]]$par[om_free] - psi_ifm[om_free])) > 1e-2, NA)]
      sm$m2 <- if (length(cand)) runs2[[cand[which.max(ll2[cand])]]]$par else noise(2L)
    }
    if (nml >= 3L) for (r in 3:nml) sm[[paste0("m", r)]] <- noise(r)
    runs3 <- lapply(names(sm), function(nm) {
      r <- .mcop_run(jm, sm[[nm]], free, control, label = nm)
      r$reg <- .mcop_reg_of(r, jm, free, control)
      r
    })
    sel3 <- .mcop_select(runs3, "Full ML", lay$name[free])
    best <- runs3[[sel3$best]]
    runs3_tab <- runs3
    # weak-random-effect refits (a), (b): full ML irregular only through RE
    # correlations and/or sd_b at the lower end of R4e
    if (!isTRUE(best$reg$regular) && re != "none") {
      er <- .mcop_eb14_refits("Full ML", jm, best, list(best$par, psi_ifm), free, control,
                              allow_sdb = TRUE, prefix = "mb", ynames = ynames)
      eb14 <- c(eb14, er$recs)
      runs3_tab <- c(runs3, er$runs)
      if (er$accepted) {
        runs3 <- er$runs
        sel3 <- er$sel
        best <- er$best
        for (nm in names(er$fx)) fixed_int[[nm]] <- er$fx[[nm]]
        free <- er$free
        for (r in er$recs) {
          if (r$kind == "sd_b") {
            kb <- match(r$outcomes, ynames)
            bnd[kb] <- TRUE
            eb11_ml[[r$outcomes]] <- list(trigger = "Full ML", lr = r$lr,
                                          crit = r$crit, sd_initial = r$sdb_rel,
                                          accepted = TRUE)
            # a correlation of the removed random effect fixed by the user at
            # another value was set to 0 in the refit (er$fx, already copied to
            # fixed_int above); say so
            zrep <- r$z_user
            if (length(zrep)) {
              msg <- paste0("The value given in `fixed` for ", paste(zrep, collapse = ", "),
                            " is replaced by 0: the random effect of ", r$outcomes,
                            " is removed at the boundary in full ML.")
              message(msg)
              notes <- c(notes, msg)
            }
          } else zfix14 <- unique(c(zfix14, r$z))
          warns <- c(warns, .mcop_eb14_warning(r, ynames))
        }
      }
    }
    reported3 <- best$label
    warns <- c(warns, sel3$warnings)
    tim$ml_seconds <- proc.time()[[3L]] - t4
  }
  # 14. variances
  if (method == "ml") {
    idx <- which(free)   # refit (b) may have fixed more parameters
    psi <- best$par
    adapt <- best$adapt
    ev <- .mcop_eval(psi, jm, adapt)
    H <- best$H
    VH <- tryCatch(solve(-H), error = function(e) matrix(NA_real_, length(idx), length(idx)))
    VH <- (VH + t(VH)) / 2
    Sf <- ev$scores[, idx, drop = FALSE]
    N <- jm$N
    VS <- VH %*% ((N / (N - 1)) * crossprod(Sf)) %*% VH
    VS <- (VS + t(VS)) / 2
    infl_f <- N * Sf %*% VH
    regular <- isTRUE(best$reg$regular)
    vall <- list(sandwich = .mcop_expand_V(VS, idx, p, sc, lay$name),
                 hessian = .mcop_expand_V(VH, idx, p, sc, lay$name))
    flags <- sel3$flags
    flags$stages <- list(step1 = lapply(step1, function(s) s$sel$flags), step2 = sel2$flags,
                         ml = sel3$flags)
    loglik <- ev$value
    ll_i <- ev$ll_i
    scores <- ev$scores
    hess <- H
  } else {
    psi <- psi_ifm
    adapt <- best2$adapt
    ev <- gd$ev
    infl_f <- gd$infl
    regular <- ifm_regular
    vall <- list(sandwich = ifm$V)
    flags <- sel2$flags
    flags$no_regular <- flags$no_regular ||
      any(vapply(step1, function(s) s$sel$flags$no_regular, NA))
    flags$stages <- list(step1 = lapply(step1, function(s) s$sel$flags), step2 = sel2$flags)
    loglik <- ev$value
    ll_i <- ev$ll_i
    scores <- ev$scores
    hess <- gd$H
  }
  flags$re_boundary <- stats::setNames(bnd, ynames)
  flags$re_corr_fixed <- length(zfix14) > 0L
  influence <- matrix(0, jm$N, p, dimnames = list(NULL, lay$name))
  influence[, idx] <- infl_f
  influence <- sweep(influence, 2L, sc, "/")
  # without valid standard errors the influence function is NA too, so that
  # population = TRUE standard errors are NA as well
  if (!regular && !isTRUE(control$force_vcov)) {
    vall <- lapply(vall, function(V) V * NA)
    influence <- influence * NA
  }
  scores_rep <- sweep(scores, 2L, sc, "*")
  colnames(scores_rep) <- lay$name
  # 15. quadrature checks
  quad <- list(nq = jm$nq, adaptive = isTRUE(adaptive), pivot_rule = pivot_rule,
               delta_loglik = NA_real_, delta_entity_max = NA_real_,
               delta_pivot = NA_real_,
               n_fallback = if (is.null(adapt)) 0L else adapt$n_fallback,
               n_floor = ev$n_floor)
  qc <- .mcop_quad_checks(psi, jm, adapt, loglik, control, ll_i)
  quad[names(qc)] <- qc
  warns <- c(warns, attr(qc, "warnings"), .mcop_floor_warning(quad$n_floor))
  if (!is.null(adapt) && adapt$n_fallback > 0.01 * jm$N)
    warns <- c(warns, paste0("The adaptive mode search fell back to the non-adaptive ",
                             "rule for ", adapt$n_fallback, " entities."))
  # 16. run tables
  rt <- .mcop_runs_tables(step1, runs2_tab, if (method == "ml") runs3_tab else runs3, um, lay,
                          sc, scale_of)
  par_rep <- stats::setNames(psi / sc, lay$name)
  vtype <- vcov
  tim$step1_seconds <- t1
  tim$step2_seconds <- t2
  tim$godambe_seconds <- t3
  tim$total_seconds <- proc.time()[[3L]] - t_all
  for (w in unique(warns)) warning(w, call. = FALSE)
  fit <- list(
    coefficients = par_rep, vcov = vall[[vtype]], vcov_type = vtype, vcov_all = vall,
    residuals = NULL, fitted.values = NULL, df.residual = fs$n - sum(free),
    nobs = fs$n, N = fs$N, Ti = stats::setNames(fs$Ti, fs$entity_ids),
    entity_ids = fs$entity_ids, Tn = fs$Tn, balanced = fs$balanced, model = "mcopula",
    formula = fs$formula, formulas = formulas, terms = fs$terms, id = fs$id,
    time = fs$time, inference = "z", notes = unique(notes),
    resid_index = row_index(fs),
    K = K, margins = margins, ynames = ynames, copula = jm$copula, rotation = rotation,
    pivot = if (K == 3L) stats::setNames(pivot, ynames[pivot]) else NULL,
    order = if (K == 3L) stats::setNames(jm$order, c("A", "B", "P")) else NULL,
    method = method, re = re, cre = cre, cre_means = cre_means, cre_ti = cre_ti,
    nu = if (is_t) list(mode = if (is.null(nu_fixed)) "estimated" else "fixed",
                        value = unname(.mcop_natural(psi, jm)["cop:nu"])) else NULL,
    par = par_rep, par_natural = .mcop_nat_rep(par_rep, sc, jm), par_internal = psi,
    scale = stats::setNames(sc, lay$name), free = stats::setNames(free, lay$name),
    fixed = fixed_int / sc[match(names(fixed_int), lay$name)],
    loglik = loglik, ll_i = ll_i, scores = scores_rep, hessian = hess,
    influence = influence, runs = rt$runs, runs_par = rt$par, regular = regular,
    flags = flags, re_boundary = ynames[bnd],
    re_boundary_test = utils::modifyList(
      stats::setNames(lapply(step1, function(s) s$boundary_test), ynames), eb11_ml),
    re_corr_fixed = zfix14, boundary_refits = eb14,
    reported_run = list(stage = if (method == "ml") "ml" else "dependence",
                        run = if (method == "ml") reported3 else reported2),
    quad = quad, ifm = ifm, timing = tim,
    layout = lay, mcop = jm, adapt = adapt, design = ds$recipe, frame = frame,
    levels = oc$levels, J = oc$J,
    n_starts = ns, seed = seed, control = control, warnings = unique(warns))
  fv <- .mcop_fitted(fit)
  fit$fitted.values <- fv
  fit$residuals <- Y0 - fv
  fit
}

# Regressor variables of the estimation sample (rows in the order of the
# model), kept in the fit so that ape() and joint_pe() can rebuild design
# columns from counterfactual values.
.mcop_frame <- function(fs, ds) {
  if (is.null(fs$data)) return(NULL)
  v <- unique(unlist(lapply(ds$recipe, function(r) all.vars(r$rhs))))
  v <- intersect(v, names(fs$data))
  out <- fs$data[, v, drop = FALSE]
  rownames(out) <- NULL
  out
}

# Defaults of n_starts.
.mcop_nstarts <- function(n_starts, dpiv) {
  def <- if (dpiv) c(margin = 2L, dep = 3L, ml = 2L) else c(margin = 2L, dep = 6L, ml = 4L)
  if (is.null(n_starts)) return(def)
  if (is.null(names(n_starts)) || !all(names(n_starts) %in% names(def)))
    stop("`n_starts` must be named with margin, dep and/or ml.", call. = FALSE)
  def[names(n_starts)] <- as.integer(n_starts)
  if (any(def < 1L)) stop("`n_starts` must be at least 1.", call. = FALSE)
  def
}

# Quadrature checks at the estimate.
# The node check (2 nq + 1 nodes) runs when control$quad_check is TRUE; the
# pivot-integral check is mandatory and always runs.
# The node check flags |delta log L| > max(tol_abs,
# tol_per_entity * N) (see the notes above fit_mcopula()) and reports the
# largest change of one entity's contribution (ll_i: the entity
# log-likelihoods at the estimate).
.mcop_quad_tol <- function(control, N) {
  tol_abs <- if (is.null(control$tol_abs)) control$tol_delta_loglik else control$tol_abs
  tol_pe <- if (is.null(control$tol_per_entity)) 0 else control$tol_per_entity
  max(tol_abs, tol_pe * N)
}

.mcop_quad_checks <- function(psi, jm, adapt, loglik, control, ll_i = NULL) {
  out <- list()
  w <- character(0)
  if (jm$re != "none" && isTRUE(control$quad_check)) {
    nq2 <- 2L * jm$nq + 1L
    ad2 <- if (.mcop_uses_adapt(jm)) adapt else NULL
    e2 <- tryCatch(.mcop_eval(psi, jm, ad2, gradient = FALSE, nq = nq2),
                   error = function(e) NULL)
    l2 <- if (is.null(e2)) NA_real_ else e2$value
    out$delta_loglik <- l2 - loglik
    out$nq_check <- nq2
    out$tol_delta <- .mcop_quad_tol(control, jm$N)
    out$delta_entity_max <- NA_real_
    if (!is.null(e2) && length(ll_i) == length(e2$ll_i)) {
      de <- e2$ll_i - ll_i
      if (any(is.finite(de))) out$delta_entity_max <- de[which.max(abs(de))]
    }
    if (is.finite(out$delta_loglik) && abs(out$delta_loglik) > out$tol_delta)
      w <- c(w, sprintf(paste0("Quadrature check: the log-likelihood changes by %.3g with ",
                               "%d nodes per dimension (threshold %.3g = max(tol_abs, ",
                               "tol_per_entity * N)); the largest change for one entity is ",
                               "%.3g; increase `nq`."),
                        out$delta_loglik, nq2, out$tol_delta, out$delta_entity_max))
  }
  # the check rule is rule D
  # with every panel halved (see .mcop_rule_set()), a node set different from
  # the default rule D, so that delta_pivot can be non-zero and warn.
  if (.mcop_has_pivot_rows(jm)) {
    lp <- tryCatch(.mcop_eval(psi, jm, adapt, gradient = FALSE, pivot_rule = "check")$value,
                   error = function(e) NA_real_)
    out$delta_pivot <- lp - loglik
    if (is.finite(out$delta_pivot) && abs(out$delta_pivot) > control$tol_delta_pivot)
      w <- c(w, sprintf(paste0("Pivot-integral check: the log-likelihood changes by %.3g ",
                               "with rule D and every panel halved%s."), out$delta_pivot,
                        if (jm$pivot_rule != "dense") "; use pivot_rule = \"dense\"" else
                          paste0("; the pivot integrals are less accurate than validated ",
                                 "(e.g. pair copulas beyond the validated range)")))
  }
  attr(out, "warnings") <- w
  out
}

# fit$runs and fit$runs_par (reported link scale, joint layout columns).
.mcop_runs_tables <- function(step1, runs2, runs3, um, lay, sc, scale_of) {
  rows <- list()
  P <- list()
  addp <- function(par, names_, scl) {
    v <- stats::setNames(rep(NA_real_, nrow(lay)), lay$name)
    v[names_] <- par / scl
    v
  }
  for (k in seq_along(step1)) for (r in c(step1[[k]]$runs_initial, step1[[k]]$runs)) {
    rows[[length(rows) + 1L]] <- .mcop_run_row(r, r$reg, "margin", k)
    ul <- um[[k]]$layout
    P[[length(P) + 1L]] <- addp(r$par, ul$name, scale_of(ul))
  }
  for (r in runs2) {
    rows[[length(rows) + 1L]] <- .mcop_run_row(r, r$reg, "dependence")
    P[[length(P) + 1L]] <- stats::setNames(r$par / sc, lay$name)
  }
  for (r in runs3) {
    rows[[length(rows) + 1L]] <- .mcop_run_row(r, r$reg, "ml")
    P[[length(P) + 1L]] <- stats::setNames(r$par / sc, lay$name)
  }
  list(runs = do.call(rbind, rows), par = do.call(rbind, P))
}

# K = 1: the univariate correlated random effects model (step 1 alone).
.mcop_finish_uni <- function(fs, um, s1, ds, oc, margins, vcov, control, notes, warns,
                             t_all, t1, ynames, fixed, nq, adaptive, pivot_rule, re,
                             cre, cre_means, cre_ti, seed, formulas, bnd = FALSE,
                             frame = NULL) {
  lay <- um$layout
  p <- nrow(lay)
  sc <- rep(1, p)
  for (j in which(lay$type == "coef"))
    sc[j] <- ds$recipe[[1L]]$scale[[sub(paste0("^", ynames[1L], ":"), "", lay$name[j])]]
  run <- s1$run
  free <- s1$free
  idx <- which(free)
  ev <- .mcop_eval(run$par, um, run$adapt)
  N <- um$N
  VH <- tryCatch(solve(-run$H), error = function(e) matrix(NA_real_, length(idx), length(idx)))
  Sf <- ev$scores[, idx, drop = FALSE]
  VS <- VH %*% ((N / (N - 1)) * crossprod(Sf)) %*% VH
  vall <- list(sandwich = .mcop_expand_V((VS + t(VS)) / 2, idx, p, sc, lay$name),
               hessian = .mcop_expand_V((VH + t(VH)) / 2, idx, p, sc, lay$name))
  regular <- isTRUE(run$reg$regular)
  influence <- matrix(0, N, p, dimnames = list(NULL, lay$name))
  influence[, idx] <- N * Sf %*% VH
  influence <- sweep(influence, 2L, sc, "/")
  if (!regular && !isTRUE(control$force_vcov)) {
    vall <- lapply(vall, function(V) V * NA)
    influence <- influence * NA
  }
  quad <- list(nq = um$nq, adaptive = isTRUE(adaptive), pivot_rule = pivot_rule,
               delta_loglik = NA_real_, delta_entity_max = NA_real_,
               delta_pivot = NA_real_,
               n_fallback = if (is.null(run$adapt)) 0L else run$adapt$n_fallback,
               n_floor = ev$n_floor)
  qc <- .mcop_quad_checks(run$par, um, run$adapt, ev$value, control, ev$ll_i)
  quad[names(qc)] <- qc
  warns <- c(warns, attr(qc, "warnings"), .mcop_floor_warning(quad$n_floor))
  allruns <- c(s1$runs_initial, s1$runs)
  rows <- lapply(allruns, function(r) .mcop_run_row(r, r$reg, "margin", 1L))
  P <- do.call(rbind, lapply(allruns, function(r) stats::setNames(r$par / sc, lay$name)))
  fx <- stats::setNames(run$par, lay$name)[!free]
  for (w in unique(warns)) warning(w, call. = FALSE)
  par_rep <- stats::setNames(run$par / sc, lay$name)
  fit <- list(
    coefficients = par_rep, vcov = vall[[vcov]], vcov_type = vcov, vcov_all = vall,
    residuals = NULL, fitted.values = NULL, df.residual = fs$n - sum(free),
    nobs = fs$n, N = fs$N, Ti = stats::setNames(fs$Ti, fs$entity_ids),
    entity_ids = fs$entity_ids, Tn = fs$Tn, balanced = fs$balanced, model = "mcopula",
    formula = fs$formula, formulas = formulas, terms = fs$terms, id = fs$id,
    time = fs$time, inference = "z", notes = unique(notes), resid_index = row_index(fs),
    K = 1L, margins = margins, ynames = ynames, copula = NULL, rotation = 0,
    pivot = NULL, order = NULL, method = "ml", re = re, cre = cre,
    cre_means = cre_means, cre_ti = cre_ti, nu = NULL,
    par = par_rep, par_natural = .mcop_nat_rep(par_rep, sc, um), par_internal = run$par,
    scale = stats::setNames(sc, lay$name), free = stats::setNames(free, lay$name),
    fixed = fx / sc[!free], loglik = ev$value, ll_i = ev$ll_i,
    scores = sweep(ev$scores, 2L, sc, "*"),
    hessian = run$H, influence = influence, runs = do.call(rbind, rows), runs_par = P,
    regular = regular,
    flags = c(s1$sel$flags, list(stages = list(step1 = list(s1$sel$flags)),
                                 re_boundary = stats::setNames(bnd[1L], ynames[1L]))),
    re_boundary = ynames[1L][bnd[1L]],
    re_boundary_test = stats::setNames(list(s1$boundary_test), ynames[1L]), quad = quad, ifm = NULL,
    # the reported run of the one stage of a fit with one outcome (the runs
    # "s<i>", or "b<i>" after an adopted boundary refit); summary() reads it
    reported_run = list(stage = "margin", run = run$label),
    timing = list(step1_seconds = t1, total_seconds = proc.time()[[3L]] - t_all),
    layout = lay, mcop = um, adapt = run$adapt, design = ds$recipe, frame = frame,
    levels = oc$levels,
    J = oc$J, n_starts = c(margin = length(s1$runs)), seed = seed, control = control,
    warnings = unique(warns))
  fv <- .mcop_fitted(fit)
  fit$fitted.values <- fv
  fit$residuals <- fs$Y - fv
  fit
}

# Variance types for vcov(fit, type = ) (registry vcov_fun).
.mcop_vcov_fun <- function(object, type) {
  V <- object$vcov_all[[type]]
  if (is.null(V))
    stop("Variance type `", type, "` is not available for this fit",
         if (identical(object$method, "ifm")) " (IFM: the Godambe sandwich only)", ".",
         call. = FALSE)
  V
}

register_model_B <- function() {
  register_panel_model("mcopula", fit_mcopula,
                       "Multivariate copula panel regression (Model B)", "z",
                       vcov = c("sandwich", "hessian"), vcov_fun = .mcop_vcov_fun,
                       multivariate = TRUE, family = "B")
}
