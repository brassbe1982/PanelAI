# ---------------------------------------------------------------------------
# Model C estimator: panel_dyncop(), the registry fitter
# fit_dyncop(), the split / heckman / GAS rules, start values, multistart
# full ML with the regular-maximum rule, the boundary refit, variances,
# the heckman equivalent-point restarts and the quadrature check.
# ---------------------------------------------------------------------------

# The four-wave threshold
# of split = "auto" and of rules F4 and H3 is n4 >= 200 and n4 >= 0.10 N by
# default. In the Model C Monte
# Carlo study the interval of rho of the full form covers 0.875 with 180 four-wave
# entities of 2000, 0.955 with 219 and with 402.
.dyncop_control_default <- list(maxit = 500L, reltol = 1e-10, outer_max = 10L,
                                polish_max = 5L, allow_functional_form = FALSE,
                                gas_min_M = 10L, split_threshold = c(share = 0.10, n = 200),
                                force_vcov = FALSE, quad_check = TRUE, tol_abs = 1e-2,
                                tol_per_entity = 1e-4, heckman_restarts = TRUE,
                                mirror_start = TRUE,
                                allow_heckman_probit = FALSE,
                                kendall_max = 2000L, regular = list(), trace = FALSE)

.dyncop_control <- function(control) {
  if (!is.list(control)) stop("`control` must be a list.", call. = FALSE)
  bad <- setdiff(names(control), names(.dyncop_control_default))
  if (length(bad))
    stop("Unknown `control` entries: ", paste(bad, collapse = ", "), ". Available: ",
         paste(names(.dyncop_control_default), collapse = ", "), ".", call. = FALSE)
  out <- .dyncop_control_default
  out[names(control)] <- control
  st <- out$split_threshold
  if (!is.numeric(st) || length(st) != 2L || anyNA(st))
    stop("`control$split_threshold` must be c(share = , n = ).", call. = FALSE)
  if (is.null(names(st))) names(st) <- c("share", "n")
  out$split_threshold <- st
  g <- suppressWarnings(as.integer(out$gas_min_M))
  if (length(g) != 1L || is.na(g) || g < 4L)
    stop("`control$gas_min_M` must be an integer of at least 4.", call. = FALSE)
  out$gas_min_M <- g
  out$thr <- .mcop_regular_control(out$regular, 2L)
  out
}

# ---- the split, heckman and GAS rules ---------------------------------------------------------

.dyncop_msg_total <- paste0("under split = 'total' the serial dependence parameter is ",
                            "time-invariant; a gap-dependent or covariate-linked parameter ",
                            "is available only with split = 'full' (four-wave entities)")
.dyncop_msg_auto_family <- paste0("split = 'auto' resolved to 'total' (%s), which %s: %s. ",
                                  "Pass split = 'full' to fit the requested copula (it ",
                                  "then warns that the split is weakly identified), or ",
                                  "set control$split_threshold")
# Rule (a) with no four-wave
# entity. With a latent-normal margin the independence copula with sd_b free
# and the Gaussian total form have the same likelihood whenever r1 >= 0
# (only r1 is identified), so the likelihood ratio of two
# default calls is 0 by identification; with a count margin a serial copula
# would be identified by functional form only (rule F3). Notes, no warning;
# the fit is the one asked for.
.dyncop_msg_indep_n4 <- paste0("split = 'auto' with the independence copula and no entity of ",
                               "four or more waves: rho = 0 is assumed and cannot be tested ",
                               "on this panel. The independence copula (sd_b free) and the ",
                               "Gaussian serial copula have the same likelihood whenever the ",
                               "total residual persistence r1 is not negative, ",
                               "so a likelihood ratio of 0 against the default Gaussian ",
                               "fit is not evidence of no serial dependence.")
.dyncop_msg_indep_n4_count <- paste0("split = 'auto' with a count margin, the independence ",
                                     "copula and no entity of four or more waves: rho = 0 is ",
                                     "assumed and cannot be tested on this panel (a serial ",
                                     "copula would be identified by the functional form of ",
                                     "the count variance function only, rule F3); the split ",
                                     "is assumed, not estimated.")
.dyncop_msg_gap <- paste0("the split between heterogeneity and serial dependence is ",
                          "identified from entities with three waves only by the functional ",
                          "form of the gap link")
# Rule H3, the identification messages of initial = "heckman" by margin:
# (a) probit (and the ordered probit with two observed categories, which is
#     the same model, .dyncop_is_probit_like()): a three-wave model,
#     locally and not globally identified; the second solution exists
#     whenever rho > 0 (not "for about half of the parameter values");
# (b) Gaussian and Tobit margins and the ordered probit with three or more
#     categories, Gaussian serial copula with a constant parameter: globally
#     identified on sd_b > 0, with three waves through the restriction that
#     wave 1 shares sigma (the thresholds) with the later waves, with four or
#     more waves without it; notes, no warning;
# (i) a latent-normal margin with the independence copula: the
#     restriction rho = 0 of the Gaussian copula with a constant
#     parameter, globally identified on sd_b > 0 with three waves (for the
#     probit and the ordered probit at the level of the correlations); a
#     note, no warning;
# (c) every other case (another serial copula family, a covariate or gap
#     link, a count margin): not established.
# The notes of (b) and (i) say "on sd_b > 0" (a fit with
# sd_b fixed at 0 also has the note that w1:kappa is not identified).
.dyncop_msg_H3 <- paste0("initial = 'heckman' is only locally identified with three waves: ",
                         "whenever the serial correlation is positive a second parameter ",
                         "point has the same likelihood; kappa, sd_b and theta are not ",
                         "globally identified")
.dyncop_msg_H3_weak <- paste0("initial = 'heckman' with %d entities of four or more waves: ",
                              "on sd_b > 0, ",
                              "kappa, sd_b and rho are identified through the restriction ",
                              "that wave 1 shares sigma (the thresholds) with the later ",
                              "waves, and may be weakly identified.")
.dyncop_msg_H3_global <- paste0("initial = 'heckman': on sd_b > 0, globally identified with ",
                                "four or more waves; kappa is weakly identified when ",
                                "sd_b is small relative to sigma.")
.dyncop_msg_H3_indep <- paste0("initial = 'heckman' with the independence copula: on sd_b > ",
                               "0, kappa and sd_b are globally identified with three or more ",
                               "waves%s ",
                               "(the model is the restriction rho = 0 of the Gaussian ",
                               "copula); kappa is weakly identified when sd_b is ",
                               "small%s.")
.dyncop_msg_H3_open <- paste0("global identification of %s under initial = 'heckman' has ",
                              "not been established")

# A probit, or an ordered probit that is one (the heckman probit policy
# applies to the equivalent model): with two
# categories the single threshold identifies no scale ratio between wave 1
# and the later waves, so the likelihood is the probit's up to the coding of
# y. The count is of the categories observed (model$J_obs; an ordered outcome
# with an empty category in the middle is binary in the data); model
# descriptions without it fall back on J = max(y).
.dyncop_is_probit_like <- function(model) {
  if (identical(model$margin, "probit")) return(TRUE)
  if (!identical(model$margin, "oprobit")) return(FALSE)
  k <- model$J_obs
  if (is.null(k) || is.na(k)) k <- model$J
  !is.null(k) && !is.na(k) && k < 3L
}

# How the messages name the margin of a probit-like model.
.dyncop_probit_label <- function(model) {
  if (identical(model$margin, "probit")) return("a probit margin")
  # with one observed category (all y equal) the label
  # does not say "two"
  k <- model$J_obs
  if (is.null(k) || is.na(k)) k <- model$J
  paste0("an ordered probit margin with ", if (isTRUE(k < 2L)) "fewer than three" else "two",
         " observed categories (the same model as the probit)")
}

# The case of rule H3 for a model description: "a", "b", "i" or "c".
.dyncop_heck_case <- function(model) {
  ln <- model$margin %in% .dyncop_latent_normal
  if (ln && model$family == "independence") return("i")
  if (!ln || model$family != "gaussian" || model$link_type != "constant")
    return("c")
  if (.dyncop_is_probit_like(model)) "a" else "b"
}

.dyncop_rules <- function(model, split, control, quiet = FALSE) {
  N <- model$N
  n4 <- model$n4
  st <- control$split_threshold
  thr_ok <- n4 >= st[["n"]] && n4 >= st[["share"]] * N
  ln <- model$margin %in% .dyncop_latent_normal
  link <- model$link_type != "constant"
  gaplink <- isTRUE(model$uses_gap)
  fam <- model$family
  warn <- character(0)
  note <- character(0)
  thr_txt <- sprintf("%d of %d entities have four or more waves (threshold: at least %g and %g%%)",
                     n4, N, st[["n"]], 100 * st[["share"]])
  if (model$gas) {
    if (model$margin != "gaussian" || fam != "gaussian")
      stop("gas = TRUE is available for the Gaussian margin with the Gaussian serial copula ",
           "only.", call. = FALSE)
    if (model$initial == "heckman")
      stop("gas = TRUE is not available with initial = 'heckman'.", call. = FALSE)
    if (link) stop("gas = TRUE cannot be combined with a covariate or gap link.", call. = FALSE)
    gm <- control$gas_min_M
    if (mean(model$Mi >= gm) < 0.5)
      stop(sprintf(paste0("gas = TRUE is refused unless at least half of the entities have ",
                          "%d or more modelled periods (control$gas_min_M); here %.0f%% have."),
                 gm, 100 * mean(model$Mi >= gm)),
           call. = FALSE)
    if (gm < 10L) warn <- c(warn, paste0("GAS parameters are very weakly identified with ",
                                         "fewer than about ten waves"))
    if (split == "total")
      stop("gas = TRUE needs split = 'full' (the score-driven parameter varies over time).",
           call. = FALSE)
    split <- "full"
  }
  if (model$initial == "heckman") {
    if (!any(model$Ti >= 3L))
      stop("initial = 'heckman' is not identified with two waves: no ",
           "entity has three or more waves.", call. = FALSE)
    if (split == "total")
      stop("split = 'total' is not available with initial = 'heckman': ",
           "the total form does not apply when wave 1 has its own loading.", call. = FALSE)
    # Heckman ridge policy: with a probit margin (a three-wave model) the data
    # hardly determine sd_b and kappa: in 16 simulated samples (N = 120 to
    # 1000) only 5 fits were regular. Refused unless the user opts in.
    # The policy applies to the equivalent model, an
    # ordered probit with two observed categories.
    if (.dyncop_is_probit_like(model) && !isTRUE(control$allow_heckman_probit))
      stop("initial = 'heckman' with ", .dyncop_probit_label(model), " is refused by ",
           "default: with three waves the data hardly determine sd_b and the ",
           "wave-1 loading, and most fits have no regular maximum or unreliable estimates. ",
           "Use initial = 'wooldridge', or control = list(allow_heckman_probit = TRUE) for ",
           "research use (fits without a regular maximum are then flagged fit$unreliable).",
           call. = FALSE)
    # Rule H3: the wording follows the
    # counts by T_i. The four-wave statement needs four-wave entities, also
    # when the user sets the threshold to zero.
    hcase <- .dyncop_heck_case(model)
    thr4 <- thr_ok && n4 >= 1L
    if (hcase == "a") {
      warn <- c(warn, .dyncop_msg_H3)
    } else if (hcase == "b") {
      note <- c(note, if (thr4) .dyncop_msg_H3_global else sprintf(.dyncop_msg_H3_weak, n4))
    } else if (hcase == "i") {
      # identified as the restriction rho = 0 of case (b)
      # (of case (a) for the probit, whose second solution needs rho > 0)
      disc <- model$margin %in% c("probit", "oprobit")
      note <- c(note, sprintf(.dyncop_msg_H3_indep,
                              if (disc) " at the level of the correlations of the composite errors"
                              else "", if (disc) "" else " relative to sigma"))
    } else {
      open <- sprintf(.dyncop_msg_H3_open,
                      if (fam == "independence") "kappa and sd_b" else "kappa, sd_b and theta")
      if (thr_ok) note <- c(note, paste0(toupper(substring(open, 1, 1)), substring(open, 2),
                                         ".")) else
        warn <- c(warn, sprintf("%s (%s)", open, thr_txt))
    }
    return(list(split = "full", family = fam, rule = paste0("heckman; ", thr_txt),
                warn = warn, note = note, thr_ok = thr_ok, ident = "heckman"))
  }
  if (split == "auto") {
    if (thr_ok) {
      split_used <- "full"
      rule <- paste0("auto -> full: ", thr_txt)
    } else if (fam == "independence" && any(model$Mi >= 2L)) {
      # The independence copula has no serial parameter and no
      # split to identify (only rule F1 applies to it under "full"), so "auto"
      # fits the model that was asked for whatever the threshold. The total
      # form would replace it by the Gaussian copula (latent-normal margins),
      # that is, drop the restriction rho = 0.
      split_used <- "full"
      rule <- paste0("auto -> full (independence copula: no split to identify): ", thr_txt)
    } else {
      if (link) stop("split = 'auto' resolves to 'total' (", thr_txt, "), and ",
                     .dyncop_msg_total, ".", call. = FALSE)
      split_used <- "total"
      rule <- paste0("auto -> total: ", thr_txt)
    }
  } else {
    split_used <- split
    rule <- paste0(split, ": ", thr_txt)
  }
  ident <- ""
  if (split_used == "total") {
    if (link) stop(.dyncop_msg_total, ".", call. = FALSE)
    if (ln) {
      if (fam != "gaussian") {
        # When "auto" chose "total" on a panel with four-wave
        # entities the replacement is a warning, not a message
        if (split == "auto" && n4 >= 1L) {
          warn <- c(warn, sprintf(.dyncop_msg_auto_family, thr_txt, "uses the Gaussian serial copula",
                                  paste0("the requested ", fam, " copula was replaced")))
        } else if (!quiet) message("Model C: split = 'total' uses the Gaussian serial copula (",
                                   "requested: ", fam, ").")
        note <- c(note, paste0("split = 'total': the requested ", fam, " copula was replaced ",
                               "by the Gaussian copula."))
      }
      fam <- "gaussian"
      ident <- paste0("total residual persistence r1", if (n4 >= 1L) " (r2 auxiliary)",
                      "; the split between heterogeneity and serial dependence is not ",
                      "reported (use dependence(fit, implied_split = TRUE))")
    } else {
      # (the serial copula of a count margin is dropped; the
      # independence copula itself goes to "full" under "auto", rule above)
      if (split == "auto" && n4 >= 1L && fam != "independence")
        warn <- c(warn, sprintf(.dyncop_msg_auto_family, thr_txt,
                                "fits a count margin with the independence copula",
                                paste0("the requested ", fam, " serial copula was dropped")))
      fam <- "independence"
      note <- c(note, paste0("split = 'total' with a count margin: theta = independence and ",
                             "sigma_b free; the split is assumed, not estimated (a ",
                             "restriction, not an equivalence)."))
      ident <- "split assumed (count margin, independence copula)"
    }
    return(list(split = "total", family = fam, rule = rule, warn = warn, note = note,
                thr_ok = thr_ok, ident = ident))
  }
  # split = "full": rules F1-F4
  if (!any(model$Mi >= 2L))
    stop("split = 'full' is refused (rule F1): no entity has three or more waves, so the ",
         "serial copula does not enter the likelihood.", call. = FALSE)
  allow <- isTRUE(control$allow_functional_form)
  if (fam == "independence") {
    # With the independence copula there is no serial
    # parameter and no split to identify; only F1 applies.
    # Under "auto" with no four-wave entity the fit says
    # that rho = 0 is assumed, not tested (a note; the fit does not change).
    # The rule text of rule (a) names the copula already.
    if (identical(split, "auto") && n4 == 0L)
      note <- c(note, if (ln) .dyncop_msg_indep_n4 else .dyncop_msg_indep_n4_count)
    if (!grepl("independence copula", rule, fixed = TRUE))
      rule <- paste0(rule, "; independence copula")
    return(list(split = "full", family = fam, rule = rule,
                warn = warn, note = note, thr_ok = thr_ok, ident = "no serial parameter"))
  }
  if (n4 == 0L) {
    if (ln && fam == "gaussian" && !link && !model$gas)
      stop("split = 'full' is refused (rule F2): with no entity of four or more waves the ",
           "split between heterogeneity and serial dependence is exactly not identified",
           "; use split = 'total'.", call. = FALSE)
    what <- c(if (fam != "gaussian") "of the copula family",
              if (!ln) "of the count variance function", if (link) "of the link")
    ff <- paste0("the split is identified only by functional form (",
                 paste(what, collapse = ", "), ")")
    if (!allow)
      stop("split = 'full' is refused (rule F3): no entity has four or more waves, so ", ff,
           "; set control$allow_functional_form = TRUE to fit it anyway.", call. = FALSE)
    warn <- c(warn, ff)
    ident <- ff
  } else if (!thr_ok) {
    if (gaplink) {
      if (!allow)
        stop("split = 'full' with a gap-dependent link is refused (rule F4): ", thr_txt,
             "; the information on the split would come mainly from the functional form of ",
             "the link. Set control$allow_functional_form = TRUE to fit it anyway.",
             call. = FALSE)
      warn <- c(warn, .dyncop_msg_gap)
    } else {
      warn <- c(warn, sprintf(paste0("the split between heterogeneity and serial dependence ",
                                     "is weakly identified, from %d entities with four or ",
                                     "more waves"), n4))
    }
    ident <- sprintf("entities with four or more waves (%d; below the threshold)", n4)
  } else ident <- sprintf("entities with four or more waves (%d)", n4)
  if (gaplink) note <- c(note, paste0(toupper(substring(.dyncop_msg_gap, 1, 1)),
                                      substring(.dyncop_msg_gap, 2), "."))
  list(split = "full", family = fam, rule = rule, warn = warn, note = note, thr_ok = thr_ok,
       ident = ident)
}

# ---- start values -------------------------------------------------------------------------

# The step-0 model: the Wooldridge (or heckman) dynamic CRE model with the
# independence copula.
.dyncop_model0 <- function(model) {
  m0 <- model
  m0$family <- "independence"
  m0$link_type <- "constant"
  m0$gas <- FALSE
  .dyncop_prepare(m0, "full")
}

# Pooled start of the step-0 layout (Model B's rules for one margin).
# `fixed`: internal values of coefficients of the index that the user
# holds fixed (the lag coefficient of a profile, for example). Their columns
# enter as an offset and the other coefficients are estimated given them,
# so that the other coefficients (the initial-condition and Mundlak terms
# above all) are consistent with the fixed ones.
.dyncop_pooled <- function(m0, fixed = NULL) {
  lay <- m0$layout
  par <- stats::setNames(numeric(nrow(lay)), lay$name)
  Wc <- cbind(m0$W, if (!is.null(m0$W1)) m0$W1)
  jc <- which(lay$type %in% c("coef", "w1coef"))
  y <- m0$y
  mg <- m0$margin
  jf <- which(lay$name[jc] %in% names(fixed))
  off <- rep(0, length(y))
  if (length(jf)) {
    vf <- unname(fixed[lay$name[jc][jf]])
    off <- drop(Wc[, jf, drop = FALSE] %*% vf)
    Wc <- Wc[, -jf, drop = FALSE]
    jc <- jc[-jf]
    par[names(fixed)[names(fixed) %in% lay$name]] <- fixed[names(fixed) %in% lay$name]
  }
  ols <- function() {
    f <- stats::lm.fit(Wc, y - off)
    list(coef = ifelse(is.na(f$coefficients), 0, f$coefficients),
         s2 = sum(f$residuals^2) / max(1, length(y) - ncol(Wc)), e = f$residuals)
  }
  js <- which(lay$type == "log_sd_b")
  if (mg %in% c("gaussian", "tobit")) {
    o <- ols()
    par[jc] <- o$coef
    em <- tapply(o$e, m0$ent, mean)
    Tbar <- m0$n / m0$N
    vm <- if (length(em) > 2L) stats::var(em) else 0
    s2b <- max(vm - o$s2 / Tbar, 0.05 * o$s2)
    sig2 <- max(o$s2 - s2b, 0.05 * o$s2)
    par[lay$type == "log_sigma"] <- 0.5 * log(sig2)
    par[js] <- 0.5 * log(s2b)
  } else if (mg %in% c("probit", "poisson", "negbin")) {
    fam <- if (mg == "probit") stats::binomial(link = "probit") else stats::poisson()
    # (the probit index of the pooled fit is the internal one over sqrt(2))
    f <- suppressWarnings(stats::glm.fit(Wc, y, family = fam,
                                         offset = if (length(jf)) off / (if (mg == "probit")
                                           sqrt(2) else 1)))
    cf <- f$coefficients
    cf[is.na(cf)] <- 0
    if (mg == "probit") {
      par[jc] <- cf * sqrt(2)
      par[js] <- 0
    } else {
      par[jc] <- cf
      ji <- which(lay$name %in% c("(Intercept)", "w1:(Intercept)"))
      par[ji] <- par[ji] - 0.125
      par[js] <- log(0.5)
      if (mg == "negbin") par[lay$type == "log_alpha"] <- log(0.5)
    }
  } else if (mg == "oprobit") {
    J <- m0$J
    cp <- cumsum(tabulate(y, J))[-J] / length(y)
    kap <- stats::qnorm(pmin(pmax(cp, 1e-4), 1 - 1e-4)) * sqrt(2)
    kap <- cummax(kap + seq_along(kap) * 1e-3)
    par[lay$type == "cut1"] <- kap[1L]
    par[lay$type == "log_dcut"] <- log(pmax(diff(kap), 1e-3))
    par[js] <- 0
  }
  par[lay$type == "kappa_h"] <- .dyncop_kappa_link(1)
  par
}

# Rough uniform residuals (um + u)/2 of the modelled rows at b = 0.
.dyncop_uhat <- function(par, model) {
  pp <- .dyncop_unpack(par, model)
  xb <- drop(model$W %*% pp$gamma)
  if (!is.null(model$W1)) xb <- xb + drop(model$W1 %*% pp$pi)
  m <- .mcop_margin(model$margin, model$y, xb, sigma = pp$sigma, alpha = pp$alpha,
                    kappa = pp$kappa)
  pmin(pmax((exp(m$up$lu) + exp(m$lo$lu)) / 2, 1e-10), 1 - 1e-10)
}

# Copula link values for a natural constant theta0.
.dyncop_cop_start <- function(model, nat0) {
  lay <- model$layout
  out <- stats::setNames(numeric(0), character(0))
  jc <- which(lay$block == "cop" & lay$type != "log_nu_m2")
  if (!length(jc)) return(out)
  fam <- model$family
  if (model$link_type == "covariate") {
    v <- numeric(length(jc))
    v[lay$name[jc] == "cop:(Intercept)"] <- .mcop_cop_link1(fam, nat0)
    out[lay$name[jc]] <- v
  } else if (model$link_type == "power") {
    gm <- stats::median(model$gapv[model$pair])
    r1 <- if (nat0 > 0) nat0^(1 / gm) else 0.1
    r1 <- min(max(r1, 0.02), 0.98)
    out[lay$name[jc]] <- atanh(2 * r1 - 1)
  } else out[lay$name[jc]] <- .mcop_cop_link1(fam, nat0)
  jn <- which(lay$type == "log_nu_m2")
  if (length(jn)) out[lay$name[jn]] <- log(6)
  out
}

# Profile of the copula start over |tau| in {0.05, 0.2, 0.4}.
.dyncop_profile_cop <- function(model, base, tau_data) {
  levs <- c(0.05, 0.2, 0.4)
  best <- NULL
  for (lv in levs) {
    ps <- .mcop_pair_start(model$family, model$rotation, tau_data, lv)
    st <- base
    cs <- .dyncop_cop_start(model, ps$natural)
    st[names(cs)] <- cs
    ad <- tryCatch(if (.dyncop_uses_adapt(model)) .dyncop_adapt(st, model) else NULL,
                   error = function(e) NULL)
    v <- tryCatch(sum(.dyncop_loglik(st, model, adapt = ad)), error = function(e) -Inf)
    if (is.null(best) || (is.finite(v) && v > best$v)) best <- list(v = v, par = st,
                                                                     nat = ps$natural)
  }
  best
}

# Starts of the final model from the step-0 estimate p0.
.dyncop_starts <- function(model, m0, p0, n_starts, seed, fixed_int, control) {
  lay <- model$layout
  base <- stats::setNames(numeric(nrow(lay)), lay$name)
  common <- intersect(names(p0), lay$name)
  base[common] <- p0[common]
  pp0 <- .dyncop_unpack(p0, m0)
  u <- .dyncop_uhat(p0, m0)
  pr <- which(model$pair)
  tau_data <- if (length(pr) >= 3L) .mcop_kendall(u[pr - 1L], u[pr], control$kendall_max) else 0
  sdb0 <- max(pp0$sd_b, 0.05)
  sig0 <- if (model$margin %in% c("gaussian", "tobit")) pp0$sigma else 1
  starts <- list()
  setfix <- function(st) {
    if (length(fixed_int)) st[names(fixed_int)] <- fixed_int
    st
  }
  if (model$path == "total") {
    ps <- .mcop_pair_start("gaussian", 0, tau_data, 0.2)
    rho0 <- ps$natural
    mk <- function(sdb) {
      st <- base
      s2 <- sig0^2 + sdb^2
      r <- .dyncop_r12(sdb^2, sig0^2, rho0)
      ln <- model$margin %in% c("gaussian", "tobit")
      cf <- if (ln) 1 else 1 / sqrt(s2)
      jc <- which(lay$type == "coef")
      st[jc] <- p0[lay$name[jc]] * cf
      jk <- which(lay$type %in% c("cut1", "log_dcut"))
      if (length(jk)) {
        kap <- pp0$kappa * cf
        st[jk] <- c(kap[1L], log(pmax(diff(kap), 1e-3)))
      }
      if (ln) st["log_sigma"] <- 0.5 * log(s2)
      st["cop:z_r1"] <- atanh(min(max(r[["r1"]], -0.95), 0.95))
      if ("cop:z_r2" %in% names(st)) {
        q <- (r[["r2"]] - r[["r1"]]^2) / (1 - r[["r1"]]^2)
        st["cop:z_r2"] <- min(max(stats::qlogis(min(max(q, 1e-4), 1 - 1e-4)), -8), 8)
      }
      st
    }
    starts <- list(mk(sdb0), mk(sdb0 / 2))
  } else if (model$path == "gas") {
    st <- base
    pr0 <- .dyncop_profile_cop(.dyncop_const_twin(model), base, tau_data)
    rho0 <- pr0$nat
    B0 <- 0.8
    st["gas:omega"] <- atanh(rho0) * (1 - B0)
    st["gas:A"] <- 0.05
    st["gas:atanh_B"] <- atanh(B0)
    st2 <- st
    st2["log_sd_b"] <- log(sdb0 / 2)
    starts <- list(st, st2)
  } else if (model$initial == "heckman") {
    # a start that resets kappa (and sd_b) rescales the
    # wave-1 coefficients of the probit and ordered probit by
    # sqrt(kappa^2 sd_b^2 + 1) / sqrt(kappa0^2 sd_b0^2 + 1), so that the
    # scaled wave-1 index of step 0 (kappa0 = 1 there) is unchanged. For the
    # ordered probit, whose thresholds are shared with the later waves, this
    # is a start heuristic, not an identity.
    k0 <- pp0$kappa_h
    s0 <- pp0$sd_b
    jw1 <- which(lay$type == "w1coef")
    for (sdb in c(sdb0, sdb0 / 2)) {
      b <- base
      b["log_sd_b"] <- log(sdb)
      cp <- if (model$family == "independence") list(par = b) else
        .dyncop_profile_cop(model, b, tau_data)
      for (k in c(-1, 0.5, 1, 2)) {
        st <- cp$par
        st["w1:kappa"] <- .dyncop_kappa_link(k)
        if (model$margin %in% c("probit", "oprobit") && length(jw1))
          st[jw1] <- base[jw1] * sqrt(k^2 * sdb^2 + 1) / sqrt(k0^2 * s0^2 + 1)
        starts[[length(starts) + 1L]] <- st
      }
    }
  } else {
    for (sdb in c(sdb0, sdb0 / 2)) {
      b <- base
      if ("log_sd_b" %in% names(b)) b["log_sd_b"] <- log(sdb)
      cp <- if (model$family == "independence") list(par = b) else
        .dyncop_profile_cop(model, b, tau_data)
      starts[[length(starts) + 1L]] <- cp$par
    }
  }
  starts <- lapply(starts, setfix)
  nd <- length(starts)
  n_total <- max(n_starts, if (model$initial == "heckman") 8L else 1L)
  if (n_total < nd) starts <- starts[seq_len(n_total)]
  if (n_total > nd) {
    extra <- .mcop_with_seed(seed, lapply(seq_len(n_total - nd), function(k) {
      st <- starts[[1L + (k - 1L) %% min(2L, nd)]]
      big <- lay$type %in% c("log_sd_b", "z_r1", "z_r2") | lay$block %in% c("cop", "gas")
      st[big] <- st[big] + stats::rnorm(sum(big), 0, 0.25)
      st[!big] <- st[!big] + stats::rnorm(sum(!big), 0, 0.05)
      setfix(st)
    }))
    starts <- c(starts, extra)
  }
  attr(starts, "tau_data") <- tau_data
  starts
}

# A constant-Gaussian twin of a GAS model (for the copula start).
.dyncop_const_twin <- function(model) {
  m <- model
  m$gas <- FALSE
  .dyncop_prepare(m, "full")
}

# ---- the mirror start of the common-factor structure ----------------------------------------
# With a Gaussian margin the later waves are
#   y_it = lambda y_i,t-1 + x_it' beta + c_i + b_i + e_it,  e_it = rho e_i,t-1 + v_it,
# that is
#   (1 - lambda L)(1 - rho L) y_it = (1 - rho L) x_it' beta + (1 - rho)(c_i + b_i) + v_it,
# which is symmetric in (lambda, rho) on its left-hand side: the lag
# coefficient and the serial correlation can trade places, and only the
# lagged regressors and the start of the sequence (wave 1 under heckman,
# wave 2 under wooldridge) tell the two apart. The likelihood has in
# general two local maxima, one near (lambda, rho) and one near
# (rho, lambda). Every start takes the lag coefficient from step 0
# and the sign of the copula parameter from the step-0 residuals, so all of
# them can end in the same basin: on plm::Males (log wage, eight waves,
# initial = "heckman") the eight starts can end at lag 0.560, rho -0.308,
# log-likelihood -2052.85, while the maximum is at lag -0.325, rho 0.658,
# -2019.70. The mirror point of a run swaps the two and keeps
# (1 - rho) c_i, (1 - rho) sd_b and sigma^2 (1 - rho^2) (the variance of
# v_it) unchanged for the time-invariant part of the index; it is a start,
# not an equivalent point (the run from it is a full BFGS run). Under
# split = "total" the swap is made in the coordinates (sd_b, sigma, rho)
# implied by the total form (closed-form map of .dyncop_total_map());
# without r2 (no entity with four or more waves) the point
# (lambda + 2 r1, -r1) is used, a heuristic start: it keeps the coefficient
# lambda + r1 of the lagged outcome in the regression of the
# second modelled period on the first and nothing else of that regression,
# and its lag coefficient can exceed 1. Tobit: the
# same on the coefficient of the level of the lagged outcome. NULL when the
# model has no such structure in closed form (other margins, a covariate or gap link,
# GAS, the independence copula), when the lag or the copula parameter is
# fixed, when the copula family cannot take the sign needed, or when the
# point is its own mirror.
.dyncop_mirror_point <- function(par, model, free) {
  lay <- model$layout
  if (!model$margin %in% c("gaussian", "tobit") || isTRUE(model$gas) ||
      model$link_type != "constant" || model$family == "independence") return(NULL)
  jl <- match(paste0("lag.", model$ycol), lay$name)
  if (is.na(jl) || !free[[jl]]) return(NULL)
  jc <- which(lay$block == "cop" & lay$type != "log_nu_m2")
  if (!length(jc) || !all(free[jc])) return(NULL)
  cl <- function(x, m = 0.95) min(max(x, -m), m)
  pp <- .dyncop_unpack(par, model)
  lam <- par[[jl]] / lay$scale[jl]
  if (!is.finite(lam)) return(NULL)
  st <- par
  total <- model$path == "total"
  if (total) {
    r1 <- pp$r1
    has2 <- any(lay$type == "z_r2") && is.finite(pp$r2)
    sp <- if (has2) .dyncop_split_from_r(r1, pp$r2, pp$sigma^2) else NULL
    if (is.null(sp) || any(!is.finite(sp)) || sp[["sigma2"]] <= 0) {
      if (abs(r1) < 0.01) return(NULL)
      st[jl] <- (lam + 2 * r1) * lay$scale[jl]
      st[lay$type == "z_r1"] <- -par[lay$type == "z_r1"]
      st[!free] <- par[!free]
      return(st)
    }
    rho <- sp[["rho"]]
    sdb <- sqrt(max(sp[["sigma_b2"]], 0))
    sig <- sqrt(sp[["sigma2"]])
    sg <- 0
  } else {
    th <- .dyncop_theta_rows(pp, model)$theta[model$pair][1L]
    if (!length(th) || !is.finite(th)) return(NULL)
    rho <- .dyncop_rho_ns(model$family, model$rotation, th)
    sdb <- pp$sd_b
    sig <- pp$sigma
    sg <- .mcop_tau_sign(model$family, model$rotation)
  }
  if (!is.finite(rho)) return(NULL)
  lamc <- cl(lam)
  lam2 <- cl(rho)
  rho2 <- lamc
  if (abs(rho2) < 0.02) rho2 <- if (sg != 0) sg * 0.02 else if (rho2 < 0) -0.02 else 0.02
  if (sg != 0 && sign(rho2) != sg) return(NULL)
  if (abs(lam2 - lam) < 0.02 && abs(rho2 - rho) < 0.02) return(NULL)
  f <- (1 - rho) / (1 - lamc)
  tinv <- lay$type == "coef" & (lay$name == "(Intercept)" | lay$name %in% model$hv |
                                 grepl("^(mean|init|ic|Ti)[.]", lay$name))
  st[tinv] <- par[tinv] * f
  st[jl] <- lam2 * lay$scale[jl]
  sig2 <- sig * sqrt((1 - rho^2) / (1 - lamc^2))
  sdb2 <- sdb * f
  if (total) {
    r <- .dyncop_r12(sdb2^2, sig2^2, rho2)
    st[lay$type == "log_sigma"] <- 0.5 * log(r[["s2"]])
    st[lay$type == "z_r1"] <- atanh(cl(r[["r1"]], 0.98))
    q <- (r[["r2"]] - r[["r1"]]^2) / (1 - r[["r1"]]^2)
    st[lay$type == "z_r2"] <- min(max(stats::qlogis(min(max(q, 1e-4), 1 - 1e-4)), -8), 8)
  } else {
    st[lay$type == "log_sigma"] <- log(sig2)
    if (any(lay$type == "log_sd_b") && sdb2 > 0) st[lay$type == "log_sd_b"] <- log(sdb2)
    nat <- if (model$family %in% c("gaussian", "t")) rho2 else
      .mcop_tau_inverse(model$family, 2 / pi * asin(rho2))
    cs <- .dyncop_cop_start(model, nat)
    cs <- cs[names(cs) != "cop:log_nu_m2"]
    st[names(cs)] <- cs
    jk <- which(lay$type == "kappa_h")
    if (length(jk)) st[jk] <- .dyncop_kappa_link(cl(pp$kappa_h / f, 0.9 * .dyncop_kappa_max))
  }
  st[!free] <- par[!free]
  if (any(!is.finite(st[free]))) return(NULL)
  st
}

# The distinct regular maxima among the runs: two
# regular runs are different maxima when their log-likelihoods differ by more
# than 1e-3 and a free coordinate (internal scale) by more than 1e-2. (Maxima
# with the same log-likelihood are the business of .mcop_select().) One row
# per maximum, the highest first: log-likelihood, its distance from the
# highest, the number of runs that ended there, the first of them, and the
# natural values of the lag coefficients and of the dependence parameters.
.dyncop_maxima <- function(runs, model, free) {
  lay <- model$layout
  ok <- vapply(runs, function(r) isTRUE(r$reg$regular) && is.finite(r$loglik), NA)
  if (!any(ok)) return(NULL)
  rr <- runs[ok]
  ll <- vapply(rr, function(r) r$loglik, 0)
  o <- order(-ll)
  rr <- rr[o]
  ll <- ll[o]
  head <- integer(0)
  grp <- integer(length(rr))
  for (j in seq_along(rr)) {
    for (g in seq_along(head)) {
      h <- head[g]
      dp <- if (any(free)) max(abs(rr[[j]]$par[free] - rr[[h]]$par[free])) else 0
      if (abs(ll[j] - ll[h]) <= 1e-3 || dp <= 1e-2) {
        grp[j] <- g
        break
      }
    }
    if (!grp[j]) {
      head <- c(head, j)
      grp[j] <- length(head)
    }
  }
  show <- startsWith(lay$name, "lag.") | lay$block %in% c("re", "cop", "gas") |
    lay$type %in% c("log_sigma", "kappa_h")
  rows <- lapply(seq_along(head), function(g) {
    r <- rr[[head[g]]]
    nat <- .dyncop_natural(r$par, lay)[show]
    data.frame(loglik = r$loglik, below = ll[1L] - r$loglik, n_runs = sum(grp == g),
               run = r$label, as.list(nat), check.names = FALSE, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ---- is the boundary a maximum? ---------------------------------------------------------------
# The boundary refit holds sd_b = 0 (under "total": r2 = r1^2) and is
# regular in the other coordinates, but the coordinate set to the boundary is
# exempt from R2 to R4: nothing said that the log-likelihood does not rise as
# it leaves the boundary. On the log scale the score of log_sd_b vanishes as
# sd_b -> 0 whatever the data (the log-likelihood is even in sd_b, so its
# derivative in sd_b is 0 at 0), and a run that never converged can stop
# there: plm::LaborSupply, log hours, "wooldridge", lag and rho fixed at the
# heckman estimates, would, without the probe, be reported at -191.99 with
# "regular maximum: yes" although the restricted maximum is -85.40 at sd_b = 0.140.
# The probe evaluates the log-likelihood on a line that leaves the boundary
# point `par`: sd_b = c s for c in .dyncop_probe_ratios, s the boundary
# sigma (1 for the margins without a scale); for the Gaussian and Tobit
# margins sigma^2 is reduced by sd_b^2 (the variance of b + e is kept; the
# boundary point is stationary in sigma, so the first-order change is that of
# sd_b^2 alone); under "heckman" the loading kappa takes the values of the
# starts (the one-sided derivative in sd_b^2 is a quadratic in kappa). Under
# "total" the share (r2 - r1^2) / (1 - r1^2) takes .dyncop_probe_shares.
# Returned: the best point of the line, its log-likelihood `value`, the
# `gain` over the boundary point and `slope`, the forward difference of the
# log-likelihood in sd_b^2 (in the share under "total") at the first point
# (the largest over kappa).
# A coordinate that the
# user holds fixed is not moved. With `free` given, sigma is reduced only
# when log_sigma is free (otherwise sd_b leaves 0 alone, at the fixed sigma;
# the first-order change is still that of sd_b^2), and every coordinate that
# is not free keeps the value of the boundary point, so that the run made
# from the best point of the line is a run of the restricted model.
.dyncop_probe_ratios <- c(0.02, 0.05, 0.1, 0.25, 0.5, 0.75)
.dyncop_probe_shares <- c(1e-3, 0.01, 0.05, 0.15, 0.4)
.dyncop_probe_kappa <- c(1, 2, 0.5, -1)
# The boundary is not adopted when the best point of the probe is more than
# this above every run made so far (a convention: differences of the
# log-likelihood below 0.01 carry no information; the first trigger of the boundary refit
# itself treats sd_b/s < 0.02 as the boundary).
.dyncop_boundary_tol <- 1e-2
.dyncop_boundary_probe <- function(par, loglik0, model, bnm, heck_k = FALSE, free = NULL) {
  lay <- model$layout
  pp <- .dyncop_unpack(par, model)
  sdb <- bnm == "log_sd_b"
  ln <- model$margin %in% c("gaussian", "tobit") && any(lay$type == "log_sigma")
  s0 <- if (ln) pp$sigma else 1
  # the coordinates held by the user: everything that is not free,
  # except the coordinate at the boundary and the loading held with it
  hold <- if (is.null(free)) rep(FALSE, length(par)) else
    !unname(free) & lay$name != bnm & !(heck_k & lay$name == "w1:kappa")
  mv <- ln && !any(hold[lay$type == "log_sigma"])
  grid <- if (sdb) .dyncop_probe_ratios else .dyncop_probe_shares
  kaps <- if (heck_k && sdb) .dyncop_probe_kappa else NA_real_
  best <- list(value = -Inf, par = NULL, at = NA_real_, kappa = NA_real_)
  slope <- NA_real_
  for (k in kaps) for (j in seq_along(grid)) {
    st <- par
    if (sdb) {
      st[[bnm]] <- log(grid[j] * s0)
      if (mv) st[lay$type == "log_sigma"] <- log(s0) + 0.5 * log1p(-grid[j]^2)
      if (!is.na(k)) st[["w1:kappa"]] <- .dyncop_kappa_link(k)
    } else st[[bnm]] <- stats::qlogis(grid[j])
    st[hold] <- par[hold]
    v <- tryCatch({
      ad <- if (.dyncop_uses_adapt(model)) .dyncop_adapt(st, model) else NULL
      sum(.dyncop_loglik(st, model, adapt = ad))
    }, error = function(e) -Inf)
    if (!is.finite(v)) next
    if (j == 1L) {
      sl <- (v - loglik0) / (if (sdb) (grid[1L] * s0)^2 else grid[1L])
      if (is.na(slope) || sl > slope) slope <- sl
    }
    if (v > best$value) best <- list(value = v, par = st, at = if (sdb) grid[j] * s0 else grid[j],
                                     kappa = k)
  }
  c(best, list(gain = best$value - loglik0, slope = slope))
}

# ---- the outcome of the mirror run ----------------------------------------------------------
# `base`: the run selected before the mirror run(s) `mruns`. The record says
# whether the basin of the opposite sign was explored: a mirror run that does
# not end at a regular maximum explored nothing, and flags$n_maxima = 1 then
# does not say that the likelihood has one maximum (plm::LaborSupply, log
# hours, 61 men with extreme hours set aside, "heckman": a mirror run can
# end at 1640.60 without convergence, with one maximum reported,
# 2539.09 at lag 0.654, while the likelihood has a higher one, 2548.04
# at lag -0.277).
# A mirror run is
# classified by what it established, not by its end state alone
# (.dyncop_mirror_class()):
#   "regular"   it ended at a regular maximum;
#   "returned"  not at the boundary of the random effect, it
#               converged (R1 and R2) to a point that a run made before
#               it had found (the rule of .dyncop_maxima(): log-likelihoods
#               within 1e-3, or free coordinates within 1e-2), whatever the
#               regularity of that point: the run from the mirror point came
#               back (plm::EmplUK, log employment, "wooldridge": the starts
#               end at 748.5974, irregular only through log_sd_b, and the run
#               "mirror2" ends at the same point; this is not a failure);
#   "boundary"  it is the run that the multistart selects and a trigger of
#               the boundary refit fires on it, or it ended at the boundary of the random
#               effect at the log-likelihood (within 1e-3) of the selected
#               run, which is at that boundary too: the boundary rule and
#               its probe then act on that point;
#   "failed"    anything else, in particular a run that stopped at
#               sd_b -> 0 while another run is selected: the boundary rule
#               never looks at such a run, and an end point at sd_b -> 0 is
#               of the kind shown above to be unreliable.
# The second run ("mirror2") is made when the first is "failed", and the
# mirror run as a whole has failed when every run is.
.dyncop_mirror_at_boundary <- function(r) isTRUE(r$reg$R4e_low) || isTRUE(r$reg$R4z_low)
# Does a trigger of the boundary refit fire on a run? (Model C's coordinates.)
.dyncop_boundary_trigger <- function(reg, bnm, heck_k) {
  (if (bnm == "log_sd_b") isTRUE(reg$R4e_low) else isTRUE(reg$R4z_low)) ||
    isTRUE(if (heck_k) .dyncop_irregular_heckman(reg) else .dyncop_irregular_only(reg, bnm))
}
# Are two runs at the same point? (The rule of .dyncop_maxima().)
.dyncop_same_point <- function(a, b, free) {
  if (!is.finite(a$loglik) || !is.finite(b$loglik)) return(FALSE)
  dp <- if (any(free)) max(abs(a$par[free] - b$par[free])) else 0
  abs(a$loglik - b$loglik) <= 1e-3 || isTRUE(dp <= 1e-2)
}
# `prior`: the runs made before the mirror runs; `selected`: the run that the
# selection takes among all runs (NULL: not known, no run counts as
# selected); `bnm`: the boundary coordinate when it is free (NULL otherwise).
.dyncop_mirror_class <- function(r, prior, selected, free, bnm = NULL, heck_k = FALSE) {
  if (!is.finite(r$loglik)) return(c(class = "failed", same_as = ""))
  if (isTRUE(r$reg$regular)) return(c(class = "regular", same_as = ""))
  # a run at
  # the boundary of the random effect is never a return, even when it
  # converged to the boundary point of another run (the score of log_sd_b
  # vanishes as sd_b -> 0, so convergence there does not say that the run
  # explored its basin); it counts only where the boundary rule acts on it
  if (!.dyncop_mirror_at_boundary(r) && isTRUE(r$reg$R1) && isTRUE(r$reg$R2)) for (q in prior)
    if (.dyncop_same_point(r, q, free)) return(c(class = "returned", same_as = q$label))
  if (!is.null(selected) && !is.null(bnm)) {
    is_sel <- identical(r$label, selected$label)
    if (is_sel && .dyncop_boundary_trigger(r$reg, bnm, heck_k))
      return(c(class = "boundary", same_as = ""))
    if (!is_sel && .dyncop_mirror_at_boundary(r) && .dyncop_mirror_at_boundary(selected) &&
        is.finite(selected$loglik) && abs(r$loglik - selected$loglik) <= 1e-3)
      return(c(class = "boundary", same_as = selected$label))
  }
  c(class = "failed", same_as = "")
}
.dyncop_mirror_record <- function(base, mruns, model, free, prior = list(base),
                                  selected = NULL, bnm = NULL, heck_k = FALSE) {
  lay <- model$layout
  jl <- match(paste0("lag.", model$ycol), lay$name)
  row <- function(r) {
    cl <- .dyncop_mirror_class(r, prior, selected, free, bnm, heck_k)
    data.frame(run = r$label, loglik = r$loglik, regular = isTRUE(r$reg$regular),
               at_boundary = .dyncop_mirror_at_boundary(r),
               lag = unname(r$par[jl] / lay$scale[jl]),
               reason = if (isTRUE(r$reg$regular)) "" else r$reg$boundary,
               class = cl[["class"]], same_as = cl[["same_as"]], stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, lapply(mruns, row))
  rownames(tab) <- NULL
  ok <- which(tab$class == "regular")
  out <- list(attempted = TRUE, failed = all(tab$class == "failed"), runs = tab,
              from = c(run = base$label, loglik = format(base$loglik, digits = 10)))
  if (!length(ok)) {
    out$outcome <- if (any(tab$class == "returned")) "returned to a point of the starts" else
      if (any(tab$class == "boundary")) "ended at the boundary of the random effect" else
        "failed"
    return(out)
  }
  m <- mruns[[ok[which.max(tab$loglik[ok])]]]
  same <- isTRUE(base$reg$regular) &&
    (abs(m$loglik - base$loglik) <= 1e-3 || max(abs(m$par[free] - base$par[free])) <= 1e-2)
  out$outcome <- if (same) "same maximum" else if (!isTRUE(base$reg$regular))
    "regular maximum (the starts had none)" else if (m$loglik > base$loglik)
      "another maximum, higher" else "another maximum, lower"
  out
}
.dyncop_mirror_failed_text <- paste0(
  "the run from the mirror point (lag coefficient and serial correlation swapped) did not ",
  "end at a regular maximum, nor at a point that another run had found: the basin of the ",
  "opposite sign was not explored, and ",
  "flags$n_maxima does not exclude a second, possibly higher, maximum there (fit$mirror; a ",
  "profile of the log-likelihood in the lag coefficient shows the shape)")

# ---- heckman: equivalent points (rule H4) ------------------------------------------------

.dyncop_heck_corr <- function(kappa, a, rho) {
  s1 <- sqrt(kappa^2 * a + 1)
  s <- sqrt(a + 1)
  c(r12 = (kappa * a + rho) / (s1 * s), r13 = (kappa * a + rho^2) / (s1 * s),
    r23 = (a + rho) / (s * s))
}

# All exact solutions (kappa, a = sigma_b^2 / sigma^2, rho) of the
# correlation system at the target, by least squares from `nstart` starts.
.dyncop_heck_solutions <- function(tgt, nstart = 30L, seed = 1L) {
  sols <- list()
  f <- function(p) sum((.dyncop_heck_corr(p[1L], exp(p[2L]), tanh(p[3L])) - tgt)^2)
  .mcop_with_seed(seed, for (k in seq_len(nstart)) {
    x0 <- c(stats::runif(1, -2, 3), log(stats::runif(1, 0.05, 3)),
            atanh(stats::runif(1, -0.9, 0.9)))
    o <- tryCatch(stats::optim(x0, f, method = "BFGS",
                               control = list(reltol = 1e-16, maxit = 2000L)),
                  error = function(e) NULL)
    if (is.null(o)) next
    o2 <- tryCatch(stats::optim(o$par, f, method = "Nelder-Mead",
                                control = list(reltol = 1e-18, maxit = 4000L)),
                   error = function(e) NULL)
    if (!is.null(o2) && o2$value < o$value) o <- o2
    s <- c(o$par[1L], exp(o$par[2L]), tanh(o$par[3L]))
    r <- .dyncop_heck_corr(s[1L], s[2L], s[3L]) - tgt
    if (all(is.finite(r)) && max(abs(r)) < 1e-9) sols[[length(sols) + 1L]] <- s
  })
  if (!length(sols)) return(matrix(0, 0L, 3L))
  out <- list(sols[[1L]])
  for (s in sols[-1L]) {
    d <- vapply(out, function(o) max(abs(o - s)), 0)
    if (all(d > 1e-6)) out[[length(out) + 1L]] <- s
  }
  M <- do.call(rbind, out)
  colnames(M) <- c("kappa", "a", "rho")
  M
}

# Normal-scores correlation of a serial copula (starting device for H4).
.dyncop_rho_ns <- function(family, rotation, theta) {
  if (family == "gaussian") return(theta)
  sin(pi * .mcop_tau(list(family = family, rotation = rotation, par = theta)) / 2)
}

# Restart points equivalent to the best heckman run.
.dyncop_heck_points <- function(par, model, seed = 1L) {
  lay <- model$layout
  pp <- .dyncop_unpack(par, model)
  if (model$family == "independence" || model$link_type != "constant") return(list())
  # the points solve the correlation system of the probit;
  # they are observationally equivalent for the probit only (the variances of
  # the Gaussian and Tobit margins, and the shared thresholds of the ordered
  # probit, add information), so they are built for the probit only,
  # and for the ordered probit with two observed
  # categories, which is the probit.
  if (!.dyncop_is_probit_like(model)) return(list())
  sig <- if (model$margin %in% c("gaussian", "tobit")) pp$sigma else 1
  th <- .dyncop_theta_rows(pp, model)$theta[model$pair][1L]
  rho <- .dyncop_rho_ns(model$family, model$rotation, th)
  a <- (pp$sd_b / sig)^2
  tgt <- .dyncop_heck_corr(pp$kappa_h, a, rho)
  S <- .dyncop_heck_solutions(tgt, 30L, seed)
  out <- list()
  ln_scale <- model$margin %in% c("probit", "oprobit")
  for (k in seq_len(nrow(S))) {
    s <- S[k, ]
    if (max(abs(s - c(pp$kappa_h, a, rho))) < 1e-4) next
    if (abs(s[["kappa"]]) > 0.95 * .dyncop_kappa_max) next
    st <- par
    st["w1:kappa"] <- .dyncop_kappa_link(s[["kappa"]])
    st["log_sd_b"] <- log(sqrt(s[["a"]]) * sig)
    tau <- 2 / pi * asin(s[["rho"]])
    sg <- .mcop_tau_sign(model$family, model$rotation)
    if (sg != 0 && sign(tau) != sg) next
    nat <- if (model$family == "gaussian") s[["rho"]] else
      .mcop_tau_inverse(model$family, tau)
    cs <- .dyncop_cop_start(model, nat)
    st[names(cs)] <- cs
    if (ln_scale) {
      f1 <- sqrt(s[["kappa"]]^2 * s[["a"]] + 1) / sqrt(pp$kappa_h^2 * a + 1)
      f2 <- sqrt(s[["a"]] + 1) / sqrt(a + 1)
      st[lay$type == "w1coef"] <- par[lay$type == "w1coef"] * f1
      st[lay$type == "coef"] <- par[lay$type == "coef"] * f2
      jk <- which(lay$type %in% c("cut1", "log_dcut"))
      if (length(jk)) {
        kap <- pp$kappa * f2
        st[jk] <- c(kap[1L], log(diff(kap)))
        # The ordered probit shares its thresholds between wave 1 and the later
        # waves and gives wave 1 its own constant: the wave-1 index
        # less the threshold between the two observed categories is scaled by
        # f1, the threshold itself by f2. (With an empty category the
        # thresholds between the two observed ones coincide in the limit;
        # their mean is used.)
        j1 <- which(lay$name == "w1:(Intercept)")
        if (length(j1)) {
          obs <- sort(unique(model$y))
          ce <- if (length(obs) == 2L && obs[2L] - 1L <= length(pp$kappa))
            mean(pp$kappa[obs[1L]:(obs[2L] - 1L)]) else pp$kappa[1L]
          st[j1] <- ((par[[j1]] / lay$scale[j1] - ce) * f1 + ce * f2) * lay$scale[j1]
        }
      }
    }
    out[[length(out) + 1L]] <- st
  }
  out
}

# ---- quadrature check (node-count rule) ----------------------------------------------------
.dyncop_quad_check <- function(par, model, value, control) {
  out <- list(nq = model$nq, adaptive = isTRUE(model$adaptive), delta_loglik = NA_real_,
              delta_entity_max = NA_real_, tol_delta = NA_real_)
  if (!isTRUE(control$quad_check)) return(out)
  inp <- if (model$path == "gas") NULL else .dyncop_inputs(par, model)
  quad <- if (model$path == "gas") .dyncop_unpack(par, model)$sd_b > 0 else
    any(vapply(inp, function(x) any(x$sdb > 0), NA))
  if (!quad) {
    out$delta_loglik <- 0
    out$delta_entity_max <- 0
    return(out)
  }
  m2 <- model
  m2$nq <- 2L * model$nq + 1L
  ad <- if (isTRUE(model$adaptive)) .dyncop_adapt(par, m2) else NULL
  l2 <- .dyncop_loglik(par, m2, adapt = ad)
  ad1 <- if (isTRUE(model$adaptive)) .dyncop_adapt(par, model) else NULL
  l1 <- .dyncop_loglik(par, model, adapt = ad1)
  out$delta_loglik <- abs(sum(l2) - sum(l1))
  out$delta_entity_max <- max(abs(l2 - l1))
  out$tol_delta <- max(control$tol_abs, control$tol_per_entity * model$N)
  if (out$delta_loglik > out$tol_delta)
    attr(out, "warning") <- sprintf(paste0("Quadrature check: the log-likelihood changes by ",
                                           "%.3g with %d nodes (threshold %.3g); increase nq."),
                                    out$delta_loglik, m2$nq, out$tol_delta)
  out
}

# ---- variance assembly ---------------------------------------------------------------------
# Fixed coordinates get NA: their standard error is not
# 0 but undefined; estimands use .dyncop_V0().
.dyncop_expand_V <- function(V, idx, p, sc, nm) {
  out <- matrix(NA_real_, p, p, dimnames = list(nm, nm))
  out[idx, idx] <- V
  out / outer(sc, sc)
}

# `fixed` of Model C (as .mcop_check_fixed() of Models B
# and D): finite link-scale values; -Inf only for log_sd_b (sd_b = 0) and
# cop:z_r2 (r2 = r1^2, i.e. sigma_b = 0 under split = "total").
.dyncop_check_fixed <- function(fixed) {
  nf <- !is.finite(fixed)
  okinf <- !is.na(fixed) & fixed == -Inf & names(fixed) %in% c("log_sd_b", "cop:z_r2")
  if (any(nf & !okinf))
    stop("`fixed` must be finite, except -Inf for `log_sd_b` (sd_b = 0) or `cop:z_r2` ",
         "(r2 = r1^2): ", paste(names(fixed)[nf & !okinf], collapse = ", "), ".",
         call. = FALSE)
  invisible(NULL)
}

# ---- the fitter ------------------------------------------------------------------------------

#' Dynamic copula panel: state dependence versus heterogeneity (Model C)
#'
#' Fits Model C of PanelAI: one outcome observed over
#' consecutive waves, with a lagged outcome in the index (state dependence),
#' a correlated random effect with Wooldridge (2005) initial conditions
#' (heterogeneity) and a first-order Markov copula for the latent uniforms of
#' consecutive periods (residual serial dependence). Margins and copula
#' families are those of [panel_mcopula()].
#'
#' @section Model:
#' For the modelled periods `t = 2..T_i` (`initial = "wooldridge"`)
#' `eta_it = x_it' beta + h_i' delta + g(y_i,t-1)' lambda + a_i` with
#' `a_i = g(y_i1)' xi_1 + xbar_i' xi_2 + x_i1' xi_3 + b_i`,
#' `b_i ~ N(0, sd_b^2)`, and `y_it = F^{-1}(U_it; eta_it)` where the latent
#' uniforms form a Markov chain with pair copula `C_theta`. The lag function
#' `g()` is `y` (probit, Gaussian), the indicators of categories `2..J`
#' (ordered probit; `lag = "linear"`: the category), `log1p(y)` (counts;
#' `"indicator"`, `"both"`) and `(1{y > 0}, y)` (Tobit; `"level"`).
#' `ic_means = "modelled+initial"` (default) uses the means over the
#' modelled periods and the initial-wave values (the remedy of Rabe-Hesketh
#' and Skrondal 2013); `"modelled"` the means only; `"all"` the means over all
#' waves (replication only). With `cre_ti = "none"` the same `xi` and `sd_b`
#' apply to entities with different numbers of waves; `"intercept"` adds
#' indicators of `T_i`, `"interact"` also interacts the mean and initial
#' columns with them (Wooldridge 2019; parts (a), (b)).
#'
#' `initial = "heckman"` models all waves: wave 1 has its own reduced-form
#' index `w_i1' pi + kappa b_i` (with its own constant, also for the ordered
#' probit) and the chain starts at wave 1. A regressor that does not vary in
#' wave 1 (the dummy of a later period, a trend in a panel whose entities
#' all start in the same wave), or that is collinear there with the
#' regressors before it, is left out of the wave-1 index, with a message and
#' a note: the wave-1 constant and the other columns span it, so the model
#' is unchanged, and the index of the later waves keeps the regressor. The
#' loading is bounded,
#' `kappa = 20 tanh(w1:kappa / 20)` (so `w1:kappa` on the link scale equals
#' `kappa` to 1% for `|kappa| <= 3`). With a probit margin it is refused by
#' default, because with three waves the data hardly determine `sd_b` and the
#' wave-1 loading (see `control$allow_heckman_probit`). An ordered probit with two observed
#' categories is the same model as the probit (one threshold identifies no
#' scale ratio between wave 1 and the later waves; the likelihood is the
#' probit's up to the coding of the outcome) and is treated as the probit
#' in every rule of `heckman`: refused by default, and with the opt-in it has
#' the restarts, the withheld boundary refit and the flag `fit$unreliable`
#' described here for the probit. The count is of the categories observed
#' in the data, so an outcome coded `1, 3` is such a model. With every
#' margin, `initial = "heckman"` is refused when no entity has
#' three waves (not identified) and always runs at least 8
#' starts; for the probit these are followed by restarts from the
#' observationally equivalent points of the correlation system (the regular
#' maxima, compared at `2 nq + 1` nodes, are kept in `fit$heckman_maxima`).
#' With a discrete margin, entities with four or more waves are dropped (a
#' discrete run of four periods; see the arguments `id`, `time`), so
#' `heckman` with probit or
#' ordered-probit outcomes is in practice a three-wave model. At `sd_b = 0`
#' (fixed by the user or by the boundary refit) `kappa` is not identified
#' and is held at 1.
#'
#' Identification under `initial = "heckman"` (the statements are for
#' latent-normal margins and a
#' Gaussian serial copula with a constant parameter, on `sd_b > 0`):
#' * Gaussian and Tobit margins: `kappa`, `sd_b` and `rho` are globally
#'   identified, given that the lag coefficient is identified from the means
#'   (a time-varying regressor with a non-zero coefficient, or a wave-1
#'   coefficient on the first-wave regressor), so that the covariances of
#'   the composite errors are; the closed-form result assumes this, with
#'   three waves and with four or more, and without it identification has
#'   only numerical support and is weaker. With three waves the result rests on the restriction
#'   that wave 1 has the same `sigma` as the later waves. With
#'   four or more waves it does not: `sd_b`, `sigma` and `rho` come from
#'   waves 2 onwards alone, and wave 1 gives `kappa`. The ordered probit with
#'   three or more observed categories is globally identified with three waves through
#'   the shared thresholds, at the level of the correlations of the composite
#'   errors and the threshold ratio (that the cell probabilities identify
#'   these in the layout of `heckman` is not shown). These fits carry no
#'   identification warning.
#'   `summary()` has a note: "globally identified with four or more waves;
#'   kappa is weakly identified when sd_b is small relative to
#'   sigma" when the four-wave threshold (`control$split_threshold`) holds,
#'   and otherwise that `kappa`, `sd_b` and `rho` are identified through the
#'   restriction on wave 1 and may be weakly identified. Both notes say "on
#'   sd_b > 0".
#' * Global identification is not strong identification: the information on
#'   `kappa` vanishes in proportion to `sd_b^2` whatever the number of waves.
#'   With a small `sd_b` relative to `sigma` the fit often ends at the
#'   boundary refit `sd_b = 0` or without a regular maximum, which the
#'   regular-maximum rule and the boundary refit report.
#' * Probit margin, and an ordered probit with two observed categories, which
#'   is the same model (both run only with
#'   `control$allow_heckman_probit = TRUE`): locally, not globally,
#'   identified, at the level of the three correlations of the composite
#'   errors. Whenever the serial correlation is positive a second parameter
#'   point has the same likelihood, and the fit warns. The second point can
#'   have a very large `|kappa|` and then lies outside the parameter space of
#'   the fit (`|kappa| < 20`).
#' * Independence copula with a latent-normal margin: the model is the
#'   restriction `rho = 0` of the cases above, and `kappa` and `sd_b` are
#'   globally identified with three or more waves (for the probit and the
#'   ordered probit at the level of the correlations; the second point of the
#'   probit needs `rho > 0`). `summary()` has a note and the fit carries no
#'   identification warning. The default refusal of the probit applies with
#'   this copula too.
#' * Other serial copula families, covariate or gap links and count margins
#'   (with every copula): global identification of `kappa`, `sd_b` and
#'   `theta` has not been established. The fit warns when the four-wave
#'   threshold fails, and `summary()` has a note otherwise.
#'
#' @section Identification and `split`:
#' With latent-normal margins (`gaussian`, `probit`, `oprobit`, `tobit`), a
#' Gaussian serial copula and at most three waves per entity, heterogeneity
#' (`sd_b`) and serial dependence (`rho`) are not separately identified; only
#' the total residual persistence `r1` is. `split =
#' "total"` writes the same model in the coordinates `(s, r1, r2)`: `s` the
#' composite scale (fixed at 1 for the probit and ordered probit, so the
#' coefficients are `gamma/s`), `r1`, `r2` the correlations of composite
#' errors one and two periods apart (`r2` only if some entity has four or
#' more waves). It is exactly equivalent to `"full"` for every pattern of
#' `T_i`. `split = "full"` estimates `(sd_b, theta)` and is refused where it is
#' not identified (rules F1 to F4: F1, no entity has three or more waves;
#' F2, with no entity of four or more waves, a latent-normal margin and a
#' Gaussian copula with a constant parameter, where the split is exactly not
#' identified; F3, with no entity of four or more waves in the other cases,
#' where only functional form identifies the split; F4, a gap-dependent link
#' below the four-wave threshold. F3 and F4 can be overridden with
#' `control$allow_functional_form`). The four-wave threshold is at least 200
#' entities and 10% of them (`control$split_threshold`); the
#' share counts the entities left after the data rules, i.e. after the
#' single-wave entities (under `"wooldridge"`) and the entities with a long
#' discrete run (see the arguments `id`, `time`) are dropped.
#' `"auto"` chooses `"full"` when the threshold holds, else `"total"`.
#' The count of 200 comes from the Monte Carlo study of
#' the model: with a Gaussian margin, the 95% interval of `rho` of the full
#' form covered 0.875 with 180 four-wave entities of 2000 and 0.955 with 219
#' and with 402. The threshold is a convention, not a guarantee: with a
#' probit margin, 500 entities and four waves for all of them that interval
#' covered 0.700.
#' `control = list(split_threshold = c(share = 0.10, n = 100))` gives a
#' lower threshold; the two rules below apply under any threshold.
#' Two rules keep the requested serial copula in view when `"auto"` does not
#' choose `"full"` by the threshold. (i) `copula = "independence"` is fitted in the full
#' form whatever the threshold, as long as some entity has three waves: it
#' has no serial parameter and no split to identify, and the total form
#' would replace it by the Gaussian copula, so that a likelihood-ratio test
#' of serial dependence made with two default calls would be 0 by
#' construction. This changes the default fit with the independence copula
#' on every panel below the threshold, three-wave panels included. With no
#' entity of four or more waves that likelihood ratio is still 0, now by
#' identification: with a latent-normal margin the independence copula with
#' `sd_b` free and the Gaussian serial copula have the same likelihood
#' whenever the total residual persistence `r1` is not negative,
#' and with a count margin a serial copula would be
#' identified by functional form only (rule F3). The fit then has a note
#' that `rho = 0` is assumed and cannot be tested on this panel (for a count
#' margin, also that the split is assumed, not estimated); it is not a
#' warning and the fit is the one asked for. (ii) When `"auto"` resolves to `"total"` on a panel with
#' four-wave entities and the requested family is replaced (by the Gaussian
#' copula, latent-normal margins) or dropped (a count margin, fitted with the
#' independence copula and `sd_b` free), the fit **warns**, names what was
#' replaced and points to `split = "full"`. "Requested" includes the
#' default `copula = "gaussian"`: a call with a count margin and no `copula`
#' argument on such a panel warns that the Gaussian serial copula was
#' dropped. With no four-wave entity, and
#' when `split = "total"` is asked for, the replacement is a message (a note
#' for a count margin), as before.
#' Covariate (`theta_link`) and gap-power (`gap_link = "power"`, `rho_it =
#' rho1^gap_it`) links are available only under `"full"`; with a gap link
#' the split is identified from three-wave entities only by the functional
#' form of the link. For count margins `"total"` fixes the copula at
#' independence (the split is assumed).
#'
#' `gas = TRUE` (Gaussian margin and copula) makes `atanh(rho)` follow a
#' score-driven recursion; it is refused unless half of the entities have at
#' least `control$gas_min_M` (default 10) modelled periods, its parameters are
#' very weakly identified with few waves (`fit$gas_info`), and no test of a
#' constant copula is offered.
#'
#' @section Likelihood and estimation:
#' The likelihood is exact for every entity whose sequence
#' decomposes into blocks of at most three periods (every entity with at most
#' four waves under `"wooldridge"`, three under `"heckman"`, and every
#' all-continuous sequence); entities with longer discrete runs are dropped
#' (a Tobit panel with such an entity is refused). One random
#' effect is integrated by adaptive Gauss-Hermite quadrature (`nq` nodes,
#' checked with `2 nq + 1`). The compiled likelihood (Model B's kernels)
#' returns analytic scores; full ML uses BFGS, a Newton polish and the
#' regular-maximum rule of Model B, with multistart.
#'
#' Local maxima. With a Gaussian (or Tobit) margin the later waves are
#' `y_it = lambda y_i,t-1 + x_it' beta + c_i + b_i + e_it` with
#' `e_it = rho e_i,t-1 + v_it`, that is
#' `(1 - lambda L)(1 - rho L) y_it = (1 - rho L) x_it' beta +
#' (1 - rho)(c_i + b_i) + v_it`: the left-hand side is symmetric in the lag
#' coefficient and the serial correlation, and only the lagged regressors
#' and the start of the sequence tell the two apart: wave 1 under
#' `initial = "heckman"`, and under `"wooldridge"` the first modelled period
#' (wave 2), whose disturbance has the marginal variance `sigma^2` and not
#' that of the innovation. The likelihood can therefore have
#' two local maxima, one near `(lambda, rho)` and one near `(rho, lambda)`,
#' also where the model is globally identified. The starts of the multistart
#' take the lag coefficient from the fit without a serial copula and can all
#' end at the same maximum, so one more run starts from the mirror point of
#' the best run (the two swapped, with `(1 - rho) sd_b`, the time-invariant
#' part of the index times `1 - rho` and the innovation variance
#' `sigma^2 (1 - rho^2)` kept; `control$mirror_start`, default `TRUE`; run
#' `"mirror"` in `fit$runs`). It is made for Gaussian and Tobit margins with
#' a serial copula that has a constant parameter, under both treatments of
#' the first wave and both values of `split` (with three waves under
#' `split = "total"` the start `(lambda + 2 r1, -r1)` is a heuristic, and
#' its lag coefficient can exceed 1); other margins have no such closed form
#' and no mirror run. The trade-off between state dependence and serial
#' dependence exists for the probit, ordered probit and count margins as
#' well, without a closed form (the lag acts on the observed outcome, the
#' copula on the latent error); their starts take the lag coefficient and
#' the sign of the dependence from the same preliminary fit and can all end
#' in one basin, so a profile in the lag coefficient is advisable when both
#' are free. `fit$maxima` lists the distinct regular maxima found, for
#' every margin (one row each: log-likelihood, distance from the highest,
#' number of runs, natural values of the lag coefficients and of the
#' dependence parameters), `fit$flags$n_maxima` counts them and
#' `fit$flags$multiple_maxima` is `TRUE` when there are two or more (also,
#' as in Models B and D, when regular runs reach the same log-likelihood at
#' different points, which is one row of `fit$maxima`). The highest is the
#' run selected (the boundary refit `sd_b = 0` and the restarts from the
#' equivalent points of the probit under `"heckman"` come after this
#' selection and have their own records),
#' `summary()` has a note, and the fit warns when the
#' second one is within `qchisq(0.95, 2) / 2 = 3.0` of the first, because the
#' data then hardly choose between two readings of the persistence. The
#' record and the warning are not limited to Gaussian margins: a probit
#' under `initial = "heckman"` (opt-in) whose starts end at two regular
#' maxima has them too. For example, the log wage of `plm::Males` (eight
#' waves, `initial = "heckman"`) has a local maximum at lag 0.56, serial
#' correlation -0.31, log-likelihood -2052.85; the maximum is at lag -0.33,
#' serial correlation 0.66, -2019.70. A multistart is not a proof of a
#' global maximum: a profile of the log-likelihood in the lag coefficient
#' (`fixed = c("lag.<y>" = value)` on a grid) shows the shape.
#'
#' The outcome of the run from the mirror point is recorded in `fit$mirror`
#' (`attempted`, `outcome`, `failed`, and `runs`: label, log-likelihood,
#' whether regular, whether at the boundary `sd_b = 0`, lag coefficient,
#' the reason when not regular, and `class` with `same_as`) and printed.
#' A mirror run is read by what it established (`class`): `"regular"`, it
#' ended at a regular maximum; `"returned"`, it converged, away from the
#' boundary `sd_b = 0`, to a point that
#' an earlier run had found (`same_as`; log-likelihoods within 0.001 or
#' free coordinates within 0.01), regular or not, so the run from the mirror
#' point came back to the point of the starts; `"boundary"`, it is the run
#' that the multistart selects and the boundary rule below acts on it (or it
#' ended at the boundary `sd_b = 0` at the log-likelihood of the selected
#' run, itself at that boundary); `"failed"` otherwise. A mirror run that
#' ends at `sd_b` near 0 while a run away from the boundary is selected is
#' `"failed"`, converged or not: the
#' boundary rule looks at the selected run only. When the first run is
#' `"failed"`, a second run is
#' made in two stages (run `"mirror2"`: the lag coefficient and the copula
#' parameter are first held at their mirror values while the other
#' parameters adjust, then every parameter is released). When both have
#' failed the basin of the opposite sign was not explored:
#' `fit$mirror$outcome` is `"failed"`, `fit$flags$mirror_failed` is `TRUE`,
#' the fit warns, and `fit$flags$n_maxima = 1` then does not say that the
#' likelihood has one maximum. (On the log employment of `plm::EmplUK`
#' under `"wooldridge"` with year dummies the starts end at 748.5974, a
#' point irregular only through `log_sd_b`, the second mirror run converges
#' to that point, and the outcome is `"returned to a point of the starts"`;
#' the boundary refit is then adopted as before.) The mirror run is made
#' once, from the run selected among the starts, before the boundary rule:
#' when that rule ends at a run `"interior"`, `fit$mirror` describes the
#' mirror of the run selected before it, not of the reported maximum. An
#' example of a failed first mirror run: on the log hours of
#' `plm::LaborSupply` with the 61 men whose
#' hours leave `[1/2, 2]` times their median set aside
#' (`initial = "heckman"`), the starts end at 2539.09 (lag 0.654) and the
#' first mirror run ends without convergence at 1640.60; the
#' second run reaches the higher maximum 2548.04 at lag -0.277, serial
#' correlation 0.619.
#'
#' The boundary refit (`sd_b = 0`; under `split = "total"`,
#' `r2 = r1^2`; the rule of [panel_mcopula()]) is adopted only if the
#' boundary is a maximum. On the log scale the score of `log_sd_b` vanishes as `sd_b`
#' goes to 0 whatever the data, so a run that did not converge can stop
#' there. The log-likelihood is evaluated on a line that leaves the refit
#' (`sd_b` from 0.02 to 0.75 times `sigma`, or times 1 for the margins
#' without a scale, at a constant variance of `b + e` when `sigma` is free;
#' under `"heckman"` the loading `kappa` at -1, 0.5, 1 and
#' 2). Parameters in `fixed` keep their values on the line and in the run
#' made from it: with `log_sigma` fixed, `sd_b` leaves 0 at that `sigma`.
#' The best point of the line is compared with a reference: under the first
#' trigger of the boundary refit (an estimate at the boundary) the refit itself, so that
#' `fit$boundary$maximum` says that the log-likelihood does not rise by
#' more than 0.01 along the line; under the second trigger (a run irregular
#' only through this coordinate, with the likelihood-ratio rule) the higher
#' of the selected free run and the refit, so that `maximum` then says that
#' no point of the line is more than 0.01 above every run made so far (the
#' free run can be up to 1.35 above the refit, and `slope` can be positive
#' with `maximum` `TRUE`). When the best point is more than 0.01 above the
#' reference,
#' the refit is not adopted (`fit$boundary$maximum` is `FALSE`, with
#' `slope`, the forward difference of the log-likelihood in `sd_b^2` at the
#' boundary, and `probe`: `gain` over the refit, `loglik`, `at`, `kappa`,
#' the `reference` and `returned`), a run with the parameters of the fit free starts
#' from that point (run `"interior"`), and the selection and the rule are
#' applied again (three passes at most; the rule stops earlier, with a
#' warning and no regular maximum, when the run does not change the
#' selection). One case ends otherwise: under the first trigger, when the
#' run `"interior"` comes back into the band that the boundary refit treats
#' as the boundary (`sd_b/s < 0.02`; under `split = "total"` the internal
#' coordinate of `r2` below -15, that is `r2` at `r1^2`), with a small
#' score (rule R2), without a contribution at the numerical floor and at a
#' log-likelihood not below the point it started from, the rise seen on
#' the line leads back into the band; the reference
#' becomes that run, `maximum` is `TRUE` although `probe$gain` exceeds
#' 0.01, the refit is adopted, and
#' `fit$boundary$probe$returned` names the run. The run need not have
#' converged, and this does not say that the likelihood has a maximum
#' inside the band: on the ridge of the loading `kappa` under `"heckman"`
#' with three waves and no random effect it stops with the loading at its
#' bound. The refit adopted is that of the run selected before the probe.
#' The log-likelihood of the
#' selected run is never the evidence for this. Under `"heckman"` `slope` is the largest of the four
#' loadings of the line, not a property of the boundary alone: the
#' one-sided derivative in `sd_b^2` is a quadratic in `kappa`, and a rise
#' that needs a loading outside these four is not seen. When a refit is adopted although no run of
#' the multistart was regular, `fit$flags$boundary_only` is `TRUE` and
#' `print()` says so next to "regular maximum: yes": the refit is regular
#' in the coordinates it leaves free, and `fit$flags$n_maxima` is 0. An
#' example of a boundary that is not a maximum: for the log hours of
#' `plm::LaborSupply` under
#' `"wooldridge"` with the lag coefficient and the serial correlation fixed
#' (`fixed = c("lag.lnhr" = -0.150, "cop:z_rho" = 0.426)`) the boundary
#' refit has log-likelihood -191.99, whereas the maximum given the fixed
#' values is -85.40 at `sd_b = 0.140`.
#'
#' With a coefficient of the index in `fixed` (the lag coefficient of a
#' profile, for example), the start
#' values are computed given the fixed values: the pooled regression takes
#' the fixed coefficients as an offset, and when the preliminary fit
#' without a serial copula ends at `sd_b = 0` it is made again there and its
#' coefficients are used.
#' `seed` moves the random starts only: the first two starts (the first
#' eight under `"heckman"`) are a fixed grid, so a second fit with another
#' seed and the same `n_starts` repeats them, and `n_starts` has to be
#' raised to obtain other starts.
#'
#' A run that ends without optimiser convergence at a point that meets the
#' other conditions of the regular-maximum rule (small score and Newton
#' decrement, negative definite Hessian, R4) is continued once from that
#' point when no run is regular (run `"<label>+"`); rule R1 itself is
#' unchanged.
#'
#' The mode search of the adaptive quadrature starts at `b_i = 0`. Where the
#' contribution of an entity is at the numerical floor `1e-300` there (a
#' sequence of very large counts), the search starts instead at the best
#' point of a grid (nodes left at 0 would miss the mode, and the
#' log-likelihood would move with the number of nodes). A limit remains
#' for Clayton and Gumbel serial copulas:
#' the probability of a cell in the far upper tail of the margin (a count
#' many standard deviations above its mean) is computed by differences that
#' lose all digits, and such a contribution stays at the floor whatever the
#' random effect; the reflection that cures this is available only for the
#' radially symmetric families (Gaussian, t, Frank). The fit
#' warns when contributions are at the floor at the estimate
#' (`fit$quad$n_floor`). A floored piece at a quadrature node is counted
#' only when that node carries more than `1e-12` of the likelihood of its
#' entity; otherwise the
#' count would grow with the number of nodes where the outer nodes of an entity
#' with very large counts are floored without any effect on the integral.
#' The number counts values at nodes: a piece that is at the floor where
#' the mass of its entity is counts once for each node with weight.
#'
#' @param formula A two-sided formula `y ~ x + ...` with one outcome.
#' @param data A data frame or [panel_data()] object.
#' @param id,time Entity and wave columns; `time` must be an integer wave
#'   index. After the first missing wave the rows of an entity are dropped.
#'   An entity whose modelled sequence has a block of more than three periods
#'   (with probit, ordered probit, Poisson or negative binomial outcomes: four
#'   or more modelled periods) is dropped with a message;
#'   the fit is refused only when every entity has one. With a Tobit outcome a
#'   block is a run of censored values together with the uncensored periods
#'   on either side of it (e.g. the sequence 1.2, 0, 0, 0.7 is one block of
#'   four; 0.5, 0, 0.7, 0, 0.9 is two blocks of three and is fitted); an entity
#'   with a block of four or more is not dropped, because that would select on
#'   the outcome, and the fit is refused (use the first four waves of every
#'   entity, three under `"heckman"`, instead).
#' @param margin One of `"gaussian"`, `"probit"`, `"oprobit"` (outcome
#'   `1..J`), `"poisson"`, `"negbin"`, `"tobit"` (left-censored at 0).
#' @param lag Lag function `g()`: `"default"` or an alternative listed in the
#'   Model section.
#' @param initial `"wooldridge"` (default) or `"heckman"` (refused with a
#'   probit margin, and with an ordered probit of two observed categories,
#'   unless `control$allow_heckman_probit = TRUE`).
#' @param ic_means,cre_ti Initial-condition and Mundlak columns (see Model).
#' @param presample Optional one-sided formula of extra wave-1 variables
#'   (`heckman` only; refused under `"wooldridge"`).
#' @param copula Serial copula family: `"gaussian"`, `"clayton"`, `"gumbel"`,
#'   `"frank"`, `"independence"`, or `"t"` (all-continuous sequences only).
#' @param rotation Rotation of a Clayton or Gumbel copula (0, 90, 180, 270).
#' @param theta_link One-sided formula of the copula covariate link
#'   (`split = "full"` only), evaluated at the period that ends each pair.
#'   The years between waves must be declared through `gap`, also when they
#'   enter `theta_link`: only then does rule F4 refuse a gap-dependent link
#'   below the four-wave threshold; a gap column used in `theta_link` without
#'   `gap =` is treated as an ordinary covariate.
#' @param gap Name of a column with the years between waves `t - 1` and `t`.
#' @param gap_link `"none"` or `"power"` (Gaussian copula, `split = "full"`).
#' @param gas Logical: score-driven copula parameter (see above).
#' @param split `"auto"`, `"total"` or `"full"` (see above).
#' @param nq Number of quadrature nodes.
#' @param adaptive Logical: adaptive quadrature.
#' @param n_starts Number of optimisation runs (at least 8 with `heckman`);
#'   one more run starts from the mirror point where there is one (section
#'   "Likelihood and estimation").
#' @param seed Seed of the random starts (the session RNG is restored). The
#'   first two starts (eight under `"heckman"`) do not depend on it (section
#'   "Likelihood and estimation").
#' @param vcov `"sandwich"` (entity-clustered, default) or `"hessian"`.
#' @param fixed Named link-scale values held fixed (names as in `coef(fit)`);
#'   finite, except `-Inf` for `log_sd_b` (sd_b = 0) and `cop:z_r2`. Their
#'   standard errors are `NA`, and the other standard errors treat them as
#'   known.
#' @param threads Threads of the compiled likelihood
#'   (default `NULL`: `getOption("PanelAI.threads")`, otherwise 2; under
#'   `R CMD check` 1 by default and at most 2).
#' @param control List: `allow_functional_form` (rules F3, F4), `gas_min_M`,
#'   `split_threshold = c(share = 0.10, n = 200)` (the four-wave threshold of
#'   `split`), `regular` (thresholds of the
#'   regular-maximum rule, as in [panel_mcopula()]), `force_vcov`,
#'   `quad_check`, `tol_abs` (1e-2), `tol_per_entity` (1e-4): the check
#'   with `2 nq + 1` nodes warns above `max(tol_abs, tol_per_entity * N)`,
#'   the rule and the defaults of [panel_mcopula()] and [panel_cfcop()] (one
#'   rule for the three models; the evidence for `1e-4` comes from fits of
#'   [panel_mcopula()], see its help page, and the Monte Carlo study has no
#'   fit of this model),
#'   `maxit`, `reltol`,
#'   `outer_max`, `polish_max`, `heckman_restarts`, `mirror_start` (`TRUE`:
#'   the run from the mirror point, section "Likelihood and estimation"),
#'   `kendall_max`, `trace`,
#'   `allow_heckman_probit` (`FALSE`: `initial = "heckman"` with a probit
#'   margin, or with an ordered probit of two observed categories, is
#'   refused; `TRUE` for research
#'   use, every fit without a regular maximum is then flagged `fit$unreliable`).
#' @return An object of class `c("panelai_fit", "panelai_dyncopula")` with
#'   methods `print`, `summary`, `coef(scale = )`, `vcov`, `logLik`, `nobs`,
#'   `predict`, `residuals` and the estimand functions [asd()],
#'   [persistence()], [ape()], [transition()], [dependence()], [quad_check()].
#'   Components include `loglik`, `regular`, `split`, `split_rule`,
#'   `identification`, `counts` (entities by modelled periods), `n4`,
#'   `runs`, `maxima` (the distinct regular maxima of the multistart; its
#'   attribute `"mirror"` is the outcome of the mirror run), `mirror` (the
#'   record of the run from the mirror point),
#'   `flags` (`no_regular`, `top_irregular`, `multiple_maxima`, `n_maxima`,
#'   `n_best_repeat`, `mirror_failed`, `boundary_only`), `heckman_maxima`,
#'   `gas_info`, `quad` and `timing`. `boundary`
#'   (`NULL` when no boundary refit was triggered) describes the boundary refit
#'   (the last one when the rule was applied more than once, `passes`):
#'   `name` (the coordinate set to the boundary), `trigger`, `LR`, `loglik`,
#'   `regular` and `coefficients` (of the refit), `kept` (adopted as the
#'   reported fit), `maximum` (`FALSE` when a point of the line that leaves
#'   the boundary is more than 0.01 above the reference, the refit under the
#'   first trigger (or the run made from the probe when it came back to the
#'   band `sd_b/s < 0.02`) and the higher of the selected run and the refit
#'   under the second; the refit is then not adopted), `slope`
#'   and `probe` (section "Likelihood and estimation"), `withheld` (`TRUE` when it would have been kept but is not
#'   adopted under `initial = "heckman"` with a probit margin, or an ordered
#'   probit with two observed categories, a safeguard) and `kappa_fixed` (the refit held `w1:kappa` at 1). `unreliable`
#'   is `TRUE` for a fit under `initial = "heckman"` with a probit margin
#'   (or an ordered probit of two observed categories;
#'   only with `control$allow_heckman_probit = TRUE`) that
#'   has no regular maximum, whether or not a boundary refit was withheld:
#'   its point estimates are then not determined by the data, `print()` says
#'   so and the estimand functions warn.
#' @references Hyslop, D. R. (1999). State dependence, serial correlation and
#'   heterogeneity in intertemporal labor force participation of married
#'   women. Econometrica, 67, 1255-1294. \doi{10.1111/1468-0262.00080}
#'
#'   Wooldridge, J. M. (2005). Simple solutions to the initial conditions
#'   problem in dynamic, nonlinear panel data models with unobserved
#'   heterogeneity. Journal of Applied Econometrics, 20, 39-54.
#'   \doi{10.1002/jae.770}
#' @seealso [panel_dyncop_sim()], [asd()], [persistence()]
#' @examples
#' d <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 4)
#' fit <- panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit",
#'                     n_starts = 1)
#' fit
#' asd(fit)
#' @export
panel_dyncop <- function(formula, data, id = NULL, time = NULL, margin, lag = "default",
                         initial = c("wooldridge", "heckman"),
                         ic_means = c("modelled+initial", "modelled", "all"),
                         cre_ti = c("none", "intercept", "interact"), presample = NULL,
                         copula = "gaussian", rotation = 0, theta_link = ~1, gap = NULL,
                         gap_link = c("none", "power"), gas = FALSE,
                         split = c("auto", "total", "full"), nq = 11L, adaptive = TRUE,
                         n_starts = 4L, seed = 1L, vcov = c("sandwich", "hessian"),
                         fixed = NULL, threads = NULL,
                         control = list()) {
  initial <- match.arg(initial)
  ic_means <- match.arg(ic_means)
  cre_ti <- match.arg(cre_ti)
  gap_link <- match.arg(gap_link)
  split <- match.arg(split)
  vcov <- match.arg(vcov)
  if (missing(margin)) stop("`margin` is required.", call. = FALSE)
  panel_engine(formula, data, id, time, "dyncopula", vcov,
               list(margin = margin, lag = lag, initial = initial, ic_means = ic_means,
                    cre_ti = cre_ti, presample = presample, copula = copula,
                    rotation = rotation, theta_link = theta_link, gap = gap,
                    gap_link = gap_link, gas = gas, split = split, nq = nq,
                    adaptive = adaptive, n_starts = n_starts, seed = seed, fixed = fixed,
                    threads = threads, control = control),
               match.call())
}

# Scope notes on the interface.
# * residuals() are response residuals y - E[y | w] of the modelled rows
#   (E over the random effect, observed lag), not generalised residuals.
# * persistence() and the observed version of transition() are computed for
#   probit and ordered-probit outcomes (persistence(): initial = "wooldridge",
#   no GAS); ape() takes regressor columns of the formula (no rebuilt
#   transformations, unlike Model B's ape()).
# * The quadrature check is the node-count rule with 2 nq + 1 nodes; Model B's
#   separate pivot-integral check is not repeated. tol_per_entity is
#   1e-4, as in Models B and D (one rule for the
#   three models; a looser 3e-4 was evaluated and not adopted,
#   notes above fit_mcopula()). The evidence is from Model B fits only; Model
#   C's entity terms run over longer sequences and have no calibration of
#   their own, which ?panel_dyncop says.
# * The columns of a covariate copula link are not rescaled internally.
# * predict(newdata = ) is refused (the lag and initial-condition columns need
#   the whole sequence of an entity).
# * panel_dyncop_truth() does not return the population ASD and
#   decomposition by simulation; panel_dyncop_sim() supports the gap-power
#   link through `gap` but not a covariate `theta_link`.

# Contributions at the floor make the log-likelihood flat
# and wrong there (counted where the node carries more than
# 1e-12 of the likelihood of its entity). The number
# counts the values of pieces at nodes, not sequences (a piece at the floor
# where the mass of its entity is counts once for each node with weight),
# and the message says so.
.dyncop_floor_warning <- function(n_floor) {
  if (!isTRUE(n_floor > 0)) return(character(0))
  sprintf(paste0("%d value(s) of pieces of sequence contributions at quadrature nodes are at ",
                 "the floor 1e-300 at the estimate (a piece at the floor counts once for each ",
                 "node of its entity that carries weight): the log-likelihood is inaccurate ",
                 "there (fit$quad$n_floor)."), as.integer(n_floor))
}

# The registry fitter: fit(fs, vcov, ...).
fit_dyncop <- function(fs, vcov = "sandwich", margin = NULL, lag = "default",
                       initial = "wooldridge", ic_means = "modelled+initial", cre_ti = "none",
                       presample = NULL, copula = "gaussian", rotation = 0, theta_link = ~1,
                       gap = NULL, gap_link = "none", gas = FALSE, split = "auto",
                       nq = 11L, adaptive = TRUE, n_starts = 4L, seed = 1L, fixed = NULL,
                       threads = NULL, control = list(), ...) {
  t_all <- proc.time()[[3L]]
  if (is.null(margin) || !is.character(margin) || length(margin) != 1L ||
      !margin %in% .mcop_margins)
    stop("`margin` must be one of ", paste0("\"", .mcop_margins, "\"", collapse = ", "), ".",
         call. = FALSE)
  initial <- match.arg(initial, c("wooldridge", "heckman"))
  ic_means <- match.arg(ic_means, c("modelled+initial", "modelled", "all"))
  cre_ti <- match.arg(cre_ti, c("none", "intercept", "interact"))
  gap_link <- match.arg(gap_link, c("none", "power"))
  split <- match.arg(split, c("auto", "total", "full"))
  if (!is.character(copula) || length(copula) != 1L || !copula %in% .mcop_families)
    stop("`copula` must be one of ", paste0("\"", .mcop_families, "\"", collapse = ", "), ".",
         call. = FALSE)
  .mcop_pair(copula, rotation = rotation, nu = if (copula == "t") 8)
  if (!inherits(theta_link, "formula")) stop("`theta_link` must be a formula.", call. = FALSE)
  nq <- as.integer(nq)
  if (length(nq) != 1L || is.na(nq) || nq < 1L) stop("`nq` must be a positive integer.",
                                                     call. = FALSE)
  n_starts <- as.integer(n_starts)
  if (length(n_starts) != 1L || is.na(n_starts) || n_starts < 1L)
    stop("`n_starts` must be a positive integer.", call. = FALSE)
  control <- .dyncop_control(control)
  threads <- .mcop_threads(threads)
  model <- .dyncop_model(fs, margin, lag, initial, ic_means, cre_ti, presample, copula,
                         rotation, theta_link, gap, gap_link, isTRUE(gas), nq, adaptive,
                         threads, check_rank = "defer")
  rules <- .dyncop_rules(model, split, control)
  if (!is.null(model$rank_error)) stop(model$rank_error, call. = FALSE)
  model_req <- model   # the model as asked for (for the error message of `fixed`)
  model$family <- rules$family
  if (rules$family == "independence") model$link_type <- "constant"
  model <- .dyncop_prepare(model, rules$split)
  lay <- model$layout
  notes <- c(model$notes, rules$note)
  warns <- rules$warn
  # fixed parameters (reported link scale)
  fixed_int <- stats::setNames(numeric(0), character(0))
  if (!is.null(fixed)) {
    if (!is.numeric(fixed) || is.null(names(fixed)) || any(!names(fixed) %in% lay$name)) {
      # a parameter of the full form (log_sd_b,
      # cop:z_rho, ...) is not in the layout when "auto" chose "total".
      # Only the names of the full-form
      # layout of the model that was asked for are called parameters of the
      # full form; the other names are reported as unknown
      why <- ""
      if (is.numeric(fixed) && !is.null(names(fixed)) && identical(split, "auto") &&
          identical(rules$split, "total")) {
        bad <- setdiff(names(fixed), lay$name)
        full_names <- tryCatch(.dyncop_prepare(model_req, "full")$layout$name,
                               error = function(e) character(0))
        in_full <- intersect(bad, full_names)
        unknown <- setdiff(bad, full_names)
        why <- paste0(" These are the parameters of the 'total' form: split = 'auto' ",
                      "resolved to 'total' (", rules$rule, ").",
                      if (length(in_full))
                        paste0(" Pass split = 'full' to fix a parameter of the full form (",
                               paste(in_full, collapse = ", "), ")."),
                      if (length(unknown))
                        paste0(" Not a parameter of either form: ",
                               paste(unknown, collapse = ", "), "."))
      }
      stop("`fixed` must be a named numeric vector with names among: ",
           paste(lay$name, collapse = ", "), ".", why, call. = FALSE)
    }
    .dyncop_check_fixed(fixed)
    fixed_int <- fixed * lay$scale[match(names(fixed), lay$name)]
  }
  # with sd_b = 0 the heckman loading multiplies a random
  # effect that is identically zero; it is fixed (not identified) with it.
  if (initial == "heckman" && "log_sd_b" %in% names(fixed_int) &&
      fixed_int[["log_sd_b"]] == -Inf && !"w1:kappa" %in% names(fixed_int)) {
    fixed_int[["w1:kappa"]] <- .dyncop_kappa_link(1)
    notes <- c(notes, paste0("sd_b = 0 (fixed): the heckman loading w1:kappa is not ",
                             "identified and is held at 1."))
  }
  free <- stats::setNames(!lay$name %in% names(fixed_int), lay$name)
  if (initial == "heckman" && n_starts < 8L) {
    message("Model C: initial = 'heckman' needs at least 8 starts; ",
            "n_starts raised to 8.")
    n_starts <- 8L
  }
  # step 0
  m0 <- .dyncop_model0(model)
  f0 <- intersect(names(fixed_int), m0$layout$name)
  # coefficients of the index held fixed
  # by the user enter the pooled start as an offset
  fix_coef <- f0[m0$layout$type[match(f0, m0$layout$name)] %in% c("coef", "w1coef") &
                   is.finite(fixed_int[f0])]
  p00 <- if (length(fix_coef)) .dyncop_pooled(m0, fixed_int[fix_coef]) else .dyncop_pooled(m0)
  # under heckman kappa is fixed at 1 in step 0 (the
  # starts reset it), so that step 0 cannot follow the kappa ridge
  if (initial == "heckman" && !"w1:kappa" %in% f0) {
    f0 <- c(f0, "w1:kappa")
    p00[["w1:kappa"]] <- .dyncop_kappa_link(1)
  }
  fr0 <- stats::setNames(!m0$layout$name %in% f0, m0$layout$name)
  p00[intersect(names(fixed_int), m0$layout$name)] <-
    fixed_int[intersect(names(fixed_int), m0$layout$name)]
  r0 <- .dyncop_run(m0, p00, fr0, control, "step0")
  # the step-0 estimate is used only when the run
  # converged and improved on the pooled start (re-adapted nodes)
  v00 <- tryCatch({
    a00 <- if (.dyncop_uses_adapt(m0)) .dyncop_adapt(p00, m0) else NULL
    .dyncop_safe_eval(p00, m0, a00)$value
  }, error = function(e) -Inf)
  if (!length(v00) || !is.finite(v00)) v00 <- -Inf
  ok0 <- is.finite(r0$loglik) && r0$code == 0L && isTRUE(r0$outer_ok) &&
    !isTRUE(r0$aborted) && r0$loglik >= v00 - 1e-8
  p0 <- if (ok0) stats::setNames(r0$par, m0$layout$name) else p00
  thr <- control$thr
  # With the lag coefficient (or another
  # coefficient of the index) held fixed, step 0 (no serial copula) can end
  # at sd_b -> 0, where it cannot converge on the log scale, and the starts
  # would take the pooled values. Step 0 is then made again with sd_b = 0, and
  # its coefficients are used (sd_b of the starts from the pooled start).
  # Fits without a fixed coefficient of the index are not touched.
  under_fixed <- length(fix_coef) > 0L
  second0 <- FALSE
  if (!ok0 && under_fixed && is.finite(r0$loglik) && "log_sd_b" %in% m0$layout$name &&
      fr0[["log_sd_b"]]) {
    pp_s <- .dyncop_unpack(r0$par, m0)
    sk_s <- if (m0$margin %in% c("gaussian", "tobit")) pp_s$sigma else 1
    if (isTRUE(pp_s$sd_b / sk_s < thr$R4e[1L])) {
      st0 <- stats::setNames(r0$par, m0$layout$name)
      st0[["log_sd_b"]] <- -Inf
      fr0b <- fr0
      fr0b[["log_sd_b"]] <- FALSE
      r0b <- .dyncop_run(m0, st0, fr0b, control, "step0b")
      if (is.finite(r0b$loglik) && r0b$code == 0L && isTRUE(r0b$outer_ok) &&
          !isTRUE(r0b$aborted) && r0b$loglik >= v00 - 1e-8) {
        p0 <- stats::setNames(r0b$par, m0$layout$name)
        p0[["log_sd_b"]] <- p00[["log_sd_b"]]
        ok0 <- TRUE
        second0 <- TRUE
        r0 <- r0b
        notes <- c(notes, paste0("Step 0 (independence copula, with the fixed values) ended at ",
                                 "sd_b = 0; the starts use its coefficients and the sd_b of the ",
                                 "pooled start."))
      }
    }
  }
  if (!ok0) notes <- c(notes, paste0("Step 0 (independence copula) did not converge to a point ",
                                     "better than the pooled start; the starts use the pooled ",
                                     "start values."))
  # `par` is what the starts are built from and `loglik`
  # the log-likelihood of the step-0 run at its end point `end`; the two
  # are the same point only when the run was used as it ended (`used` and not
  # `second`: after a second step 0 at sd_b = 0, `par` has the log_sd_b of the
  # pooled start; when no step 0 is used, `par` is the pooled start).
  step0 <- list(par = p0, loglik = r0$loglik, end = stats::setNames(r0$par, m0$layout$name),
                used = ok0, second = second0)
  # starts and runs
  starts <- .dyncop_starts(model, m0, p0, n_starts, seed, fixed_int, control)
  t_call <- system.time(.dyncop_eval(starts[[1L]], model,
                                     if (.dyncop_uses_adapt(model))
                                       .dyncop_adapt(starts[[1L]], model) else NULL))[["elapsed"]]
  do_run <- function(st, label, newton_only = FALSE) {
    r <- .dyncop_run(model, stats::setNames(unname(st), lay$name), free, control, label,
                     newton_only = newton_only)
    R1 <- r$code == 0L && isTRUE(r$outer_ok) && !isTRUE(r$aborted)
    r$reg <- .dyncop_regular(r$par, if (is.null(r$grad)) NULL else r$grad[free], r$H,
                             model, free, R1, thr)
    r
  }
  runs <- lapply(seq_along(starts), function(k) do_run(starts[[k]], paste0("start", k)))
  sel <- .mcop_select(runs, "Model C", lay$name[free])
  # When no run is
  # regular and the run with the highest log-likelihood fails R1 only (the
  # optimiser stopped at its iteration limit or with a non-zero code, but the
  # Newton polish brought the point to a small score and decrement, with a
  # negative definite Hessian and R4 holding), the run is continued once from
  # its end point. R1 is unchanged (optimiser code 0, outer loop converged,
  # polish not aborted): the continuation is a new optimiser run
  # that starts at a stationary point and has to report convergence itself.
  # (Example: the dynamic probit without a serial copula on plm::Males,
  # 1984-87, would otherwise have "no regular maximum (R1: no convergence)"
  # with two starts at the point that six starts certified as regular.)
  if (isTRUE(sel$flags$no_regular)) {
    rb <- runs[[sel$best]]
    if (is.finite(rb$loglik) && !isTRUE(rb$reg$R1) && isTRUE(rb$reg$R2) &&
        isTRUE(rb$reg$R3) && isTRUE(rb$reg$R4all)) {
      runs[[length(runs) + 1L]] <- do_run(rb$par, paste0(rb$label, "+"))
      sel <- .mcop_select(runs, "Model C", lay$name[free])
      notes <- c(notes, paste0("The run ", rb$label, " ended without optimiser convergence at a ",
                               "point with a small score; it was continued from there (run ",
                               rb$label, "+)."))
    }
  }
  # One more run from the mirror point of the best
  # run (lag coefficient and serial correlation swapped), so that the basin
  # of the opposite sign is explored; the selection is made again.
  # Then
  # the outcome of the mirror run is recorded (fit$mirror), and when it does
  # not end at a regular maximum a second run is made in two stages (label
  # "mirror2": the lag coefficient and the copula parameter are first held
  # at their mirror values while the other parameters adjust, then every
  # parameter is released). When neither is regular the fit says so.
  # "Does not end at a regular maximum" is read by
  # what the run established (.dyncop_mirror_class()): a run that converged
  # to a point already found, or the selected run on which the boundary rule
  # acts, is not a failure; a run that stopped at sd_b -> 0 while another
  # run is selected is one, and the second run is made.
  bnm <- if (model$path == "total") "cop:z_r2" else "log_sd_b"
  bnat <- if (bnm == "log_sd_b") "sd_b = 0" else "r2 = r1^2"
  heck_k <- initial == "heckman" && "w1:kappa" %in% lay$name && free[["w1:kappa"]]
  bfree <- bnm %in% lay$name && free[[bnm]]
  mirror <- list(attempted = FALSE, failed = FALSE, runs = NULL,
                 outcome = if (isTRUE(control$mirror_start)) "no mirror point" else
                   "switched off")
  if (isTRUE(control$mirror_start)) {
    mbase <- runs[[sel$best]]
    mp <- tryCatch(.dyncop_mirror_point(mbase$par, model, free),
                   error = function(e) NULL)
    if (!is.null(mp)) {
      mruns <- list(do_run(mp, "mirror"))
      mprior <- runs
      all1 <- c(runs, mruns)
      cl1 <- .dyncop_mirror_class(mruns[[1L]], mprior,
                                  all1[[.mcop_select(all1, "Model C", lay$name[free])$best]],
                                  free, if (bfree) bnm, heck_k)
      if (cl1[["class"]] == "failed") {
        frm <- free
        frm[lay$name == paste0("lag.", model$ycol) |
              (lay$block == "cop" & lay$type != "log_nu_m2")] <- FALSE
        rh <- .dyncop_run(model, stats::setNames(unname(mp), lay$name), frm, control,
                          "mirror (held)")
        if (is.finite(rh$loglik)) mruns <- c(mruns, list(do_run(rh$par, "mirror2")))
      }
      runs <- c(runs, mruns)
      sel <- .mcop_select(runs, "Model C", lay$name[free])
      mirror <- .dyncop_mirror_record(mbase, mruns, model, free, mprior, runs[[sel$best]],
                                      if (bfree) bnm, heck_k)
      if (isTRUE(mirror$failed)) {
        notes <- c(notes, paste0("The ", if (length(mruns) > 1L) "runs" else "run",
                                 sub("^the run", "", .dyncop_mirror_failed_text), "."))
        warns <- c(warns, paste0("Model C: ", .dyncop_mirror_failed_text, "."))
      }
    }
  }
  sel$flags$mirror_failed <- isTRUE(mirror$failed)
  # boundary refit (with Model C's coordinates).
  # A refit that would be adopted is adopted
  # only if the boundary is a maximum, that is if no point of the probe that
  # leaves it (.dyncop_boundary_probe()) is above the reference by more than
  # .dyncop_boundary_tol (the reference: the refit under the first trigger,
  # the higher of the selected run and the refit under the second).
  # Otherwise a run with the parameters of the fit free
  # starts from the best point of the probe (label "interior"), the selection
  # is made again and the triggers of the boundary refit are applied to the new selection
  # (three passes at most; when the last boundary refit is still not a
  # maximum it is not adopted and the fit has no regular maximum).
  bnd <- NULL
  keep <- FALSE
  r_bnd <- NULL
  fr2 <- free
  brefits <- list()
  if (bfree) for (pass in 1:3) {
    best <- runs[[sel$best]]
    reg <- best$reg
    trig1 <- if (bnm == "log_sd_b") isTRUE(reg$R4e_low) else isTRUE(reg$R4z_low)
    trig2 <- if (heck_k) .dyncop_irregular_heckman(reg) else .dyncop_irregular_only(reg, bnm)
    if (!(trig1 || trig2)) break
    st <- best$par
    st[bnm] <- -Inf
    fr2 <- free
    fr2[bnm] <- FALSE
    # at sd_b = 0 the heckman loading is not identified (its
    # score and Hessian row are 0); it is fixed with sd_b (at 1)
    if (heck_k) {
      st[["w1:kappa"]] <- .dyncop_kappa_link(1)
      fr2[["w1:kappa"]] <- FALSE
    }
    r <- .dyncop_run(model, st, fr2, control, if (pass == 1L) "boundary" else
      paste0("boundary", pass))
    R1 <- r$code == 0L && isTRUE(r$outer_ok) && !isTRUE(r$aborted)
    r$reg <- .dyncop_regular(r$par, if (is.null(r$grad)) NULL else r$grad[fr2], r$H,
                             model, fr2, R1, thr)
    LR <- 2 * (best$loglik - r$loglik)
    keep <- isTRUE(r$reg$regular) && (trig1 || LR <= stats::qchisq(0.90, 1))
    # Safeguard: with a probit margin the data hardly determine
    # sd_b at T = 3, the LR rule has no power against sd_b = 0, and the
    # boundary fit moves the heterogeneity into the lag and the copula
    # (estimates several SE off at N = 1000). The refit is computed and
    # recorded but never adopted; the free fit is reported as it is.
    # This holds also when the user fixes w1:kappa, and also for the ordered
    # probit with two observed categories (the same model).
    withheld <- initial == "heckman" && .dyncop_is_probit_like(model) && keep
    # Is the boundary a maximum?
    # under the first trigger the selected run is at the boundary, and the
    # probe is compared with the refit alone (the log-likelihood of the
    # selected run can be wrong there, a floor artefact, and would then let
    # a boundary pass that the probe itself shows not to be a maximum);
    # under the second trigger the reference is the higher of the selected
    # free run and the refit, the two terms of the likelihood-ratio rule of
    # the boundary refit (the free run can be above the refit by up to 1.35, so
    # `maximum` then says that no point of the line is above every run made
    # so far, not that the log-likelihood does not rise along the line).
    # The probe and the run made from it keep the user's fixed values.
    # The band of the boundary refit. The first trigger treats sd_b/s < 0.02 as the
    # boundary, and the likelihood can have its maximum inside that band, above
    # the refit (the kappa ridge of "heckman" at T = 3 with a true sd_b of 0:
    # sd_b/s 0.018, kappa at its bound, 0.57 above the refit; a test in
    # test-modelC-estimator-checks.R). The log-likelihood of the selected run is not taken
    # as evidence of that; the run made from the best point of the
    # probe is: when it ends inside the band at a log-likelihood not below
    # the point it started from, the rise seen by the probe leads back into
    # the band, the reference becomes that run and the refit is adopted, as
    # the boundary refit prescribes (`probe$returned`, a note).
    # The run
    # has to end with a small score (R2) and without a piece at the floor
    # (n_floor = 0: its log-likelihood is then an accurate value). Optimiser
    # convergence (R1) is not asked: on the ridge the loading runs to its
    # bound and the optimiser stops with code 1 (in that test: code 1, |kappa| at the
    # bound, R2 holds). What the run shows is that the rise leads back into
    # the band, not that the likelihood has a maximum there.
    probe <- NULL
    pref <- NA_real_
    not_max <- FALSE
    if (keep && !withheld) {
      probe <- .dyncop_boundary_probe(r$par, r$loglik, model, bnm, heck_k, free)
      pref <- if (trig1) r$loglik else max(best$loglik, r$loglik)
      not_max <- is.finite(probe$value) && probe$value > pref + .dyncop_boundary_tol
    }
    bnd <- list(name = bnm,
                trigger = if (trig1) "estimate at the boundary" else if (heck_k &&
                  !isTRUE(best$reg$R4kap)) "heckman loading at its bound" else
                  "irregular only through this coordinate",
                LR = LR, kept = keep && !withheld && !not_max, kappa_fixed = heck_k,
                withheld = withheld, loglik = r$loglik, regular = isTRUE(r$reg$regular),
                coefficients = stats::setNames(r$par / lay$scale, lay$name),
                maximum = if (is.null(probe)) NA else !not_max,
                slope = if (is.null(probe)) NA_real_ else probe$slope,
                probe = if (is.null(probe)) NULL else
                  list(gain = probe$gain, loglik = probe$value, at = probe$at,
                       kappa = probe$kappa, reference = pref, returned = NA_character_),
                passes = pass)
    brefits <- c(brefits, list(r))
    r_bnd <- r
    if (!not_max) break
    keep <- FALSE
    ptxt <- sprintf(paste0("the boundary refit %s (log-likelihood %s) is not a maximum: the ",
                           "log-likelihood rises as %s leaves the boundary (by %s at %s = %s ",
                           "with the other parameters of the refit)"),
                    bnat, format(round(r$loglik, 2), nsmall = 2),
                    if (bnm == "log_sd_b") "sd_b" else "r2",
                    format(round(probe$gain, 2), nsmall = 2),
                    if (bnm == "log_sd_b") "sd_b" else "the share (r2 - r1^2) / (1 - r1^2)",
                    format(signif(probe$at, 3)))
    if (pass == 3L) {
      warns <- c(warns, paste0("Model C: ", ptxt, "; it is not adopted, and the runs made from ",
                               "the points above it did not end at a regular maximum."))
      break
    }
    il <- if (pass == 1L) "interior" else paste0("interior", pass)
    pst <- probe$par
    pst[!free] <- best$par[!free]   # (the user's fixed values; the probe already keeps them)
    b_old <- sel$best
    ri <- do_run(pst, il)
    runs <- c(runs, list(ri))
    sel <- .mcop_select(runs, "Model C", lay$name[free])
    if (trig1 && is.finite(ri$loglik) && ri$loglik >= probe$value - 1e-6 &&
        isTRUE(ri$reg$R2) && isTRUE(ri$n_floor == 0) &&
        (if (bnm == "log_sd_b") isTRUE(ri$reg$R4e_low) else isTRUE(ri$reg$R4z_low))) {
      bnd$maximum <- TRUE
      bnd$kept <- TRUE
      bnd$probe$reference <- ri$loglik
      bnd$probe$returned <- il
      notes <- c(notes, sprintf(paste0(
        "The log-likelihood rises as %s leaves the boundary refit %s (by %s on the line of the ",
        "probe), and the run made from the best point found above it (run %s) came back to ",
        "%s with a small score (log-likelihood %s): the rise leads back into the band that ",
        "the boundary refit treats as the boundary, and the refit is adopted."),
        if (bnm == "log_sd_b") "sd_b" else "r2", bnat, format(round(probe$gain, 2), nsmall = 2), il,
        if (bnm == "log_sd_b") "sd_b/s < 0.02" else "r2 at r1^2 (z_r2 below -15)",
        format(round(ri$loglik, 2), nsmall = 2)))
      break
    }
    # when the selection does not change, the next pass
    # would make the same refit, the same probe and the same run again
    if (identical(sel$best, b_old)) {
      warns <- c(warns, paste0("Model C: ", ptxt, "; it is not adopted, and the run made from ",
                               "the best point found above it (run ", il, ") did not end at a ",
                               "regular maximum."))
      break
    }
    notes <- c(notes, paste0(toupper(substring(ptxt, 1, 1)), substring(ptxt, 2),
                             "; it is not adopted, and a run with the parameters of the fit free was ",
                             "started from the best point found above it (run ", il, ")."))
  }
  if (!is.null(bnd) && isTRUE(bnd$withheld))
    warns <- c(warns, paste0("initial = \"heckman\" with ", .dyncop_probit_label(model),
                             ": the boundary ",
                             "refit sd_b = 0 (LR ", format(round(bnd$LR, 2), nsmall = 2),
                             ") is not adopted (a safeguard): ",
                             "the data hardly determine sd_b and the loading w1:kappa, ",
                             "and the boundary fit can put the lag and copula estimates ",
                             "far from the truth. The free fit is reported; when it is ",
                             "not regular it has no standard errors and its point ",
                             "estimates are not reliable either (they can be as far from ",
                             "the truth as the boundary fit's; fit$unreliable). The ",
                             "refit's log-likelihood, LR and coefficients are in ",
                             "fit$boundary."))
  keep <- !is.null(bnd) && isTRUE(bnd$kept)
  best <- runs[[sel$best]]
  # the distinct regular maxima of the multistart (before the boundary refit
  # and the equivalent points of H4, which have their own records; the runs
  # "interior" of the boundary probe are runs of the multistart)
  maxima <- .dyncop_maxima(runs, model, free)
  if (!is.null(maxima)) attr(maxima, "mirror") <- mirror$outcome
  sel$flags$n_maxima <- if (is.null(maxima)) 0L else nrow(maxima)
  if (sel$flags$n_maxima >= 2L) {
    sel$flags$multiple_maxima <- TRUE
    cf <- model$margin %in% c("gaussian", "tobit") && model$family != "independence"
    # ("the multistart selected the highest", not "the fit reported
    # is the highest": a boundary refit or an equivalent point of H4 can
    # replace the selected run afterwards, with its own note)
    txt <- sprintf(paste0("%d regular local maxima of the likelihood were found (log-likelihood ",
                          "%s; fit$maxima); the multistart selected the highest%s"),
                   nrow(maxima), paste(format(round(maxima$loglik, 2), nsmall = 2), collapse = ", "),
                   if (cf) paste0(". The lag coefficient and the serial dependence trade places ",
                                  "between such maxima (the common-factor structure of a dynamic ",
                                  "model with serially dependent disturbances)") else "")
    notes <- c(notes, paste0(toupper(substring(txt, 1, 1)), substring(txt, 2), "."))
    if (maxima$below[2L] <= 0.5 * stats::qchisq(0.95, 2))
      warns <- c(warns, sprintf(paste0("Model C: %s; the second maximum is only %.2f below the ",
                                       "first, so the data hardly choose between them."),
                                sub("; the multistart selected the highest.*$", "", txt),
                                maxima$below[2L]))
  }
  # a kept boundary refit is regular in the coordinates left free
  # although no run of the multistart was (both triggers of the boundary refit need a
  # selected run that is not regular, and the selection takes a regular run
  # when there is one); the fit says so
  sel$flags$boundary_only <- keep
  # the selection made again after a run "interior"
  # has new flags; the record of the mirror run is kept
  sel$flags$mirror_failed <- isTRUE(mirror$failed)
  runs <- c(runs, brefits)
  if (keep) {
    best <- r_bnd
    free <- fr2
    sel$warnings <- character(0)
    sel$flags$no_regular <- FALSE  # the kept refit is regular
    warns <- c(warns, paste0(if (bnm == "log_sd_b") "sd_b" else "r2 - r1^2",
                             " fixed at the boundary (", if (bnm == "log_sd_b") "sd_b = 0"
                             else "r2 = r1^2, i.e. sigma_b = 0",
                             "): inference on it is non-standard ",
                             "(Self and Liang 1987)",
                             if (heck_k) paste0("; the heckman loading w1:kappa is not ",
                                                "identified at sd_b = 0 and is held at 1"),
                             "."))
    # Under split = "full"
    # the kept refit means that the data do not determine the split
    # (worded for the margin; dependence() is
    # pointed to only where it reports r1, and r2 = r1^2 at this boundary)
    # (no serial parameter, no split, under independence)
    if (bnm == "log_sd_b" && model$family != "independence") {
      r1_avail <- model$margin %in% c("gaussian", "probit", "oprobit", "tobit") &&
        model$family == "gaussian" && model$link_type == "constant" && !isTRUE(model$gas)
      warns <- c(warns, paste0(
        "With sd_b at the boundary the data do not determine the split between ",
        "heterogeneity and serial dependence: the standard errors of ",
        if (model$margin %in% c("gaussian", "tobit")) "sigma and of ",
        "the serial dependence parameters treat sd_b = 0 as known and can be far too ",
        "small (in a simulation they covered the truth in none of the fits with this ",
        "refit).",
        if (r1_avail) paste0(" The lag-1 composite correlation r1 in dependence() is ",
                             "identified, with its standard error (r2 = r1^2 at this ",
                             "boundary by construction).")))
    }
  }
  # heckman: equivalent-point restarts (rule H4). Not from
  # a point with sd_b at the boundary, where kappa is not identified.
  heck <- NULL
  N <- model$N
  if (initial == "heckman" && isTRUE(control$heckman_restarts) && all(free) &&
      !isTRUE(best$reg$R4e_low)) {
    pts <- .dyncop_heck_points(best$par, model, seed)
    # An equivalent point of the best maximum is itself
    # an approximate maximum, so the restart is a Newton polish with the outer
    # adaptation loop (BFGS from such a point can wander along the flat
    # directions of the likelihood with frozen nodes).
    hr <- lapply(seq_along(pts), function(k) do_run(pts[[k]], paste0("equivalent", k),
                                                    newton_only = TRUE))
    runs <- c(runs, hr)
    cand <- c(list(best), hr)
    # The
    # equivalent points are exact for the integral over b, but the quadrature
    # error differs between them (sd_b and kappa differ). Only regular runs
    # are candidates, and they are compared at 2 nq + 1 adaptive nodes, which
    # removes the quadrature error instead of tolerating it; maxima within
    # max(1e-6 max(1, |loglik|), tol_abs) of the best are kept.
    regc <- vapply(cand, function(r) isTRUE(r$reg$regular) && is.finite(r$loglik), NA)
    m2 <- model
    m2$nq <- 2L * model$nq + 1L
    ll2 <- vapply(seq_along(cand), function(j) {
      r <- cand[[j]]
      if (!regc[j]) return(-Inf)
      v <- tryCatch(sum(.dyncop_loglik(r$par, m2, adapt = if (isTRUE(m2$adaptive))
        .dyncop_adapt(r$par, m2) else NULL)), error = function(e) -Inf)
      if (is.finite(v)) v else -Inf
    }, 0)
    keepm <- list()
    if (any(is.finite(ll2))) {
      llb <- max(ll2)
      tol <- max(1e-6 * max(1, abs(llb)), control$tol_abs)
      keepm <- cand[is.finite(ll2) & llb - ll2 <= tol]
      ll2k <- ll2[is.finite(ll2) & llb - ll2 <= tol]
    }
    rowsH <- lapply(seq_along(keepm), function(j) {
      r <- keepm[[j]]
      pp <- .dyncop_unpack(r$par, model)
      th <- .dyncop_theta_rows(pp, model)$theta[model$pair][1L]
      data.frame(loglik = r$loglik, loglik_2nq1 = ll2k[j], kappa = pp$kappa_h, sd_b = pp$sd_b,
                 theta = if (length(th)) th else NA_real_, regular = TRUE,
                 run = r$label, stringsAsFactors = FALSE)
    })
    heck <- if (length(rowsH)) do.call(rbind, rowsH) else NULL
    if (!is.null(heck) && nrow(heck) > 1L) {
      M <- as.matrix(heck[, c("kappa", "sd_b", "theta")])
      dd <- as.matrix(stats::dist(M))
      grp <- stats::cutree(stats::hclust(stats::as.dist(dd), "single"), h = 1e-3)
      heck <- heck[!duplicated(grp), , drop = FALSE]
    }
    if (!is.null(heck)) rownames(heck) <- NULL
    if (!is.null(heck) && nrow(heck) >= 2L)
      warns <- c(warns, paste0("initial = 'heckman': two observationally equivalent maxima ",
                               "(fit$heckman_maxima); kappa, sd_b and theta differ, ASD, APEs ",
                               "and transition probabilities of waves t >= 2 do not."))
    regs <- vapply(cand, function(r) isTRUE(r$reg$regular), NA)
    llc <- vapply(cand, function(r) r$loglik, 0)
    if (any(regs)) {
      jb <- which(regs)[which.max(llc[regs])]
      if (llc[jb] > best$loglik + 1e-8) {
        # the selection's "no regular maximum" warning no
        # longer applies when H4 finds a regular one
        if (!isTRUE(best$reg$regular)) {
          sel$warnings <- character(0)
          sel$flags$no_regular <- FALSE  # a regular maximum was found
        }
        best <- cand[[jb]]
      }
    }
  }
  warns <- c(warns, sel$warnings)
  # final evaluation, variances
  idx <- which(free)
  p <- nrow(lay)
  ev <- .dyncop_eval(best$par, model, best$adapt)
  N <- model$N
  sc <- lay$scale
  VH <- tryCatch(solve(-best$H), error = function(e) matrix(NA_real_, length(idx), length(idx)))
  Sf <- ev$scores[, idx, drop = FALSE]
  VS <- VH %*% ((N / (N - 1)) * crossprod(Sf)) %*% VH
  vall <- list(sandwich = .dyncop_expand_V((VS + t(VS)) / 2, idx, p, sc, lay$name),
               hessian = .dyncop_expand_V((VH + t(VH)) / 2, idx, p, sc, lay$name))
  regular <- isTRUE(best$reg$regular)
  # An irregular probit
  # heckman fit (opt-in), with or without a withheld boundary refit, carries
  # point estimates as unreliable as the boundary fit's (ASD 0.01-0.10
  # against 0.22 at the truth); the fit is flagged and the estimand functions
  # warn. The same holds for the ordered probit with two observed categories.
  unreliable <- (isTRUE(bnd$withheld) ||
                   (initial == "heckman" && .dyncop_is_probit_like(model))) && !regular
  influence <- matrix(0, N, p, dimnames = list(NULL, lay$name))
  influence[, idx] <- N * Sf %*% VH
  influence <- sweep(influence, 2L, sc, "/")
  if (!regular && !isTRUE(control$force_vcov)) {
    vall <- lapply(vall, function(V) V * NA)
    influence <- influence * NA
  }
  gas_info <- NULL
  if (model$path == "gas") {
    jg <- match(c("gas:omega", "gas:A", "gas:atanh_B"), lay$name[idx])
    if (!anyNA(jg)) {
      gas_info <- .dyncop_gas_info(-best$H[jg, jg, drop = FALSE])
      if (is.finite(gas_info) && gas_info < 5e-3)
        warns <- c(warns, sprintf("GAS parameters weakly identified (information %.3g)",
                                  gas_info))
    }
    notes <- c(notes, paste0("No chi-square test of A = 0 (a constant copula) is offered: B ",
                             "is not identified under that null."))
  }
  qc <- tryCatch(.dyncop_quad_check(best$par, model, ev$value, control),
                 error = function(e) list(nq = model$nq, delta_loglik = NA_real_))
  if (!is.null(attr(qc, "warning"))) warns <- c(warns, attr(qc, "warning"))
  qc$n_fallback <- if (is.null(best$adapt$n_fallback)) 0L else best$adapt$n_fallback
  qc$n_floor <- ev$n_floor
  warns <- c(warns, .dyncop_floor_warning(ev$n_floor))
  rowsR <- lapply(runs, function(r) .dyncop_run_row(r, if (is.null(r$reg))
    .dyncop_regular(r$par, NULL, NULL, model, r$free, FALSE, thr) else r$reg, "ml"))
  par_rep <- stats::setNames(best$par / sc, lay$name)
  for (w in unique(warns)) warning(w, call. = FALSE)
  counts <- table(factor(model$Mi, levels = sort(unique(model$Mi))))
  names(dimnames(counts)) <- "M_i"
  ids_rows <- model$ids[model$ent]
  ri <- stats::setNames(data.frame(ids_rows, model$time), c(fs$id, fs$time))
  fit <- list(
    coefficients = par_rep, vcov = vall[[vcov]], vcov_type = vcov, vcov_all = vall,
    residuals = NULL, fitted.values = NULL, df.residual = model$n - sum(free),
    nobs = model$n, N = N, Ti = stats::setNames(model$Ti, model$ids),
    entity_ids = model$ids, Tn = max(model$Ti), balanced = length(unique(model$Ti)) == 1L,
    model = "dyncopula", formula = fs$formula, terms = fs$terms, id = fs$id, time = fs$time,
    inference = "z", notes = unique(notes), resid_index = ri,
    margin = margin, family = model$family, rotation = model$rotation, initial = initial,
    split = rules$split, split_requested = split, split_rule = rules$rule,
    identification = rules$ident, n4 = model$n4, counts = counts,
    par = par_rep, par_internal = stats::setNames(best$par, lay$name),
    par_natural = .dyncop_natural(best$par, lay),
    scale = stats::setNames(sc, lay$name), free = free,
    fixed = par_rep[!free], loglik = ev$value, ll_i = ev$ll_i,
    scores = sweep(ev$scores, 2L, sc, "*"), hessian = best$H, influence = influence,
    runs = do.call(rbind, rowsR),
    runs_par = do.call(rbind, lapply(runs, function(r) stats::setNames(r$par / sc, lay$name))),
    step0 = step0, regular = regular, unreliable = unreliable, flags = sel$flags,
    boundary = bnd, heckman_maxima = heck, maxima = maxima, mirror = mirror, gas_info = gas_info, quad = qc,
    timing = list(call_seconds = t_call, total_seconds = proc.time()[[3L]] - t_all),
    layout = lay, dyn = model, adapt = best$adapt, seed = seed, n_starts = length(starts),
    control = control, warnings = unique(warns), tau_start = attr(starts, "tau_data"))
  fv <- .dyncop_fitted(fit)
  fit$fitted.values <- fv
  fit$residuals <- model$y - fv
  fit
}

# Variance types for vcov(fit, type = ) (registry vcov_fun).
.dyncop_vcov_fun <- function(object, type) {
  V <- object$vcov_all[[type]]
  if (is.null(V)) stop("Variance type `", type, "` is not available for this fit.",
                       call. = FALSE)
  V
}

register_model_C <- function() {
  register_panel_model("dyncopula", fit_dyncop, "Dynamic copula panel (Model C)", "z",
                       vcov = c("sandwich", "hessian"), vcov_fun = .dyncop_vcov_fun,
                       multivariate = FALSE, family = "C")
}
