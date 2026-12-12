# ---------------------------------------------------------------------------
# Model D: panel_cfcop(), the registry fitter fit_cfcop() and
# register_model_D().
# ---------------------------------------------------------------------------

# Release gate: the analytic two-step variance is the K = 2 default only
# after the validation study has passed with a T = 2 group and an
# unbalanced T_i in {2, 3} design. See inst/validation/modelD_twostep_variance.R and
# its stored result. At R = 200 replications the analytic SE / MC SD ratios
# are 0.90-1.14 and the 95% coverage 0.90-0.96 in the T = 2, T = 3 and T_i
# in {2, 3} cells, all inside [0.85, 1.15] (an earlier run with R = 40, outside
# the band, was within Monte Carlo noise). The gate is passed: the analytic two-step
# variance is the K = 2 default, the bootstrap an option; it is also the
# K = 1 default. The replications are stored in the fixture
# (tests/testthat/fixtures/modelD_twostep_variance.rds, k2$replications).
.cfcop_tpd19_passed <- TRUE

# Default variance type: the analytic two-step variance for K = 1 (its
# SE / Monte Carlo SD was 0.891-0.905 at T = 3 in the stored validation
# fixture, inside the gate, and the bootstrap takes about 24 min per fit at
# N = 400) and, the release gate having passed, for K = 2;
# the bootstrap stays available as vcov = "bootstrap".
.cfcop_default_vcov <- function(K) {
  if (K == 1L || .cfcop_tpd19_passed) "analytic" else "bootstrap"
}

#' Copula control function in a correlated-random-effects copula panel (Model D)
#'
#' Fits Model D of PanelAI: Model B ([panel_mcopula()]) with one continuous
#' endogenous regressor `x` whose correlation with the period disturbances
#' is controlled by a copula control function. The first stage is the
#' within regression of `x` on the time-varying exogenous regressors (and
#' the excluded instruments, if any); the control is the rank transform of
#' the within residual within groups of entities with the same number of
#' periods `T_i`, `V = rank / (n_T + 1)` over all rows of the group,
#' `nu = qnorm(V)`; the outcome disturbances are linked to the control by
#' the endogeneity link copula (default Gaussian, `rho_k`). For one outcome
#' the period contribution is Model B's two-outcome contribution with the
#' control as a continuous outcome of density one; for two outcomes it is
#' Model B's three-outcome D-vine with the control as the continuous pivot
#' (tree 1: the two links; tree 2: the period copula of the outcomes given
#' the control). The Mundlak means include those of `x` and of the control
#' (`mean.nu`, dropped when identically zero, as in a balanced two-wave
#' panel).
#'
#' @section Estimators:
#' * E1 (copula only; `instruments = NULL`): identified by the
#'   non-normality of the within innovation only; weak at
#'   `T = 2, 3` (variance inflation of tens to hundreds) and
#'   possibly badly biased when the endogeneity runs through the raw
#'   innovation. It is a sensitivity analysis, also allowed on two-wave
#'   data, with warnings.
#' * E2 (`flexible_control = TRUE`): first stage on `(z, q)`; the link
#'   term is replaced by an additive flexible control
#'   `a_0 nu + sum_j a_j B_j(xdd)` (a cubic B-spline in the within residual
#'   with `e2_knots` interior knots, plus its Mundlak means), identified by
#'   the exclusion of the instruments.
#' * E3 (default with `instruments`): first stage on `(z, q)`, Gaussian
#'   link, identified by the exclusion and by non-normality.
#' * E4 (`include_instruments = TRUE`): the instruments (and their means)
#'   also enter the outcome; identified by non-normality only.
#'
#' @section Variance:
#' `vcov = "analytic"` is the two-step variance, which
#' accounts for the estimated first stage and the rank step (influence
#' functions with the rank and generated-regressor terms); `"bootstrap"`
#' resamples entities and reruns the first stage, the ranks and the
#' estimation `B` times, from the full-sample estimate and with the
#' full-sample refit decisions held (a boundary refit `sd_b = 0`, a
#' correlation fixed at 0, and the user's `fixed`): it is a bootstrap
#' conditional on those decisions. Replications that end at an irregular
#' maximum are kept and counted (`attr(fit$boot, "n_irregular")`, with a
#' warning); failed ones are omitted. `"naive"` treats
#' the control as data (valid only for the exogeneity test, and only when
#' the estimated control does not affect its null distribution; see
#' [exog_test()]). The default (`vcov = NULL`) is the analytic variance
#' for one and for two outcomes (for two outcomes it has been validated by
#' Monte Carlo: SE / Monte Carlo SD 0.90-1.14 at
#' `R = 200` with `T = 2`, `T = 3` and `T_i` in `{2, 3}`). The analytic and
#' naive variances are always computed and stored in `fit$vcov_all`.
#'
#' @param formula A formula (one outcome), a `cbind()` formula (two
#'   outcomes, same regressors) or a list of formulas. The endogenous
#'   regressor must be a regressor of at least one equation. An outcome must
#'   not be among the regressors of an equation (its own or another) or
#'   among the instruments: every regressor other than `endog` is taken as
#'   exogenous, so the outcome would enter the first stage of the endogenous
#'   regressor and its entity mean every equation. Such a formula is
#'   refused, and there is no opt-in (for a triangular system of outcomes
#'   see `formula` in [panel_mcopula()]).
#' @param data A data frame or [panel_data()] object.
#' @param id,time Entity and period columns.
#' @param endog Name of the endogenous regressor (continuous; more than 1%
#'   tied rows stop the fit unless `control$allow_ties = TRUE`). The rule
#'   counts the rows whose value of the regressor is shared with another
#'   row; the message also gives the share for the deviations of the
#'   regressor from its entity mean (`fit$first_stage$tie_share_within`).
#'   The control is built from the ranks of the
#'   first-stage within residual, so a regressor with values repeated across
#'   entities (a rounded wage, a price common to a group) can have many ties
#'   and no tied residual. Under the override the fit warns, and the warning
#'   gives the number of distinct values of the regressor
#'   (`fit$first_stage$n_distinct_x`), that of its deviations from the
#'   smallest value of its entity (`fit$first_stage$n_distinct_within`;
#'   the two elements named `_within` differ in their base: the tie share
#'   is that of the deviations from the entity mean, the count that of the
#'   deviations from the entity minimum) and
#'   the tie share of that residual within its rank groups
#'   (`fit$first_stage$tie_share_resid`; values equal up to rounding error,
#'   `1e-10` relative, count as tied). With a tie share of the residual
#'   above 1% the ranks of the control are tied; otherwise the ranks are
#'   hardly affected, and the continuity of the regressor remains an
#'   assumption that its repeated values speak against.
#'
#'   A discrete regressor is refused, with or without the override and
#'   whether or not the tie rule applies, because a discrete endogenous
#'   regressor is not implemented and the copula control is not valid for
#'   one whatever the ranks. Two cases count as discrete. (i) A regressor
#'   with ten or fewer distinct values, some of them shared (a binary one is
#'   the plainest case). (ii) A regressor whose within-entity variation
#'   takes ten or fewer values: the first stage is a within regression, and
#'   the count is that of the distinct values of `x_it - min_s x_is`, the
#'   deviation from the smallest value of the entity, over all rows. It does
#'   not depend on the number of periods or on the balance of the panel. An
#'   entity level plus a binary switch has many values and two values of
#'   these deviations. An entity level plus a trend (`a_i + t`: age,
#'   experience, tenure without breaks) has as many values of them as there
#'   are waves, so it is refused in a panel of at most ten waves although
#'   no two rows share a value of the regressor: its within variation is the
#'   calendar, not a continuous variable. A regressor whose deviations are
#'   all different apart from the zero of each entity is not concerned,
#'   however small the sample. Case (ii) is a sufficient sign only: a switch
#'   whose size differs across entities is not caught, and a within
#'   variation on a few unequally spaced values has more differences than
#'   values (five values give up to eleven). In the other direction, a
#'   regressor with more than ten values is refused when it lies on a grid
#'   that is coarse against its within variation, so that its differences
#'   within entities take ten or fewer values, also under the override.
#'   Examples: integer codes 1 to 15 observed over three waves; a count
#'   whose changes within an entity stay within four units either way; a
#'   level rounded to one decimal with a within standard deviation of about
#'   0.2. With a finer grid or more within variation (twenty codes, changes
#'   of five units, a within standard deviation of 0.4 in the same
#'   examples) the count exceeds ten, and the tie rule and its override
#'   apply as usual. The refusal is decided on the
#'   estimation sample; the bootstrap samples of `vcov = "bootstrap"` are
#'   not checked again.
#' @param instruments Optional character vector of excluded instruments
#'   (time-varying).
#' @param include_instruments Logical: E4 (instruments in the outcome).
#' @param flexible_control Logical: E2 (flexible control).
#' @param margins Character vector of length `K` (1 or 2): `"gaussian"`,
#'   `"probit"`, `"oprobit"`, `"poisson"`, `"negbin"`, `"tobit"`.
#' @param link Endogeneity link family: `"gaussian"` (default), `"frank"`,
#'   `"clayton"` or `"gumbel"` (sensitivity analysis; identification within
#'   the family only). The link of the second outcome is the copula of
#'   `(V, U_2)`. Rotations of Clayton and Gumbel links:
#'   `control$link_rotation`.
#' @param copula Two outcomes: the period copula given the control
#'   (`"independence"` default, `"gaussian"`, `"frank"`, `"clayton"`,
#'   `"gumbel"`).
#' @param rotation Rotation of `copula` (Clayton and Gumbel).
#' @param cf Control: `"within"` only (the pooled control, which ranks the
#'   residual with the regressor's entity effect, is not offered).
#' @param rank_by `"Ti"` (ranks within groups of equal `T_i`, default) or
#'   `"pooled"`.
#' @param cre_ti,re As in [panel_mcopula()] (`re`: `"correlated"` or
#'   `"diagonal"`).
#' @param method `"ifm"` (two-step) or `"ml"` (two outcomes; one outcome is
#'   always fitted by maximum likelihood).
#' @param vcov `NULL` (the default rule above), `"analytic"`, `"bootstrap"`
#'   or `"naive"`.
#' @param B Bootstrap replications.
#' @param nq Gauss-Hermite nodes per random-effect dimension (default 7).
#' @param adaptive,n_starts,seed,fixed As in [panel_mcopula()]; `fixed`
#'   uses the names of `coef(fit)` (e.g. `cfx1:z_rho`).
#' @param e2_knots Interior knots of the E2 spline.
#' @param threads Threads of the compiled likelihood (default `NULL`:
#'   `control$threads` if given, otherwise `getOption("PanelAI.threads")`,
#'   otherwise 2; under `R CMD check` 1 by default and at most 2).
#' @param control List: Model B's entries (see [panel_mcopula()]) and
#'   `allow_ties` (`FALSE`), `link_rotation` (0), `diag_R` (199, bootstrap
#'   replications of the non-normality p-value computed at fit time),
#'   `h_nu` (1e-5, step of the derivatives in the control), `boot_seed`
#'   (seed of the bootstrap draws; default `seed`). The quadrature check
#'   with `2 nq + 1` nodes uses the rule and the tolerances of
#'   [panel_mcopula()] and [panel_dyncop()]: it warns above
#'   `max(tol_abs, tol_per_entity * N)` with `tol_abs = 1e-2` and
#'   `tol_per_entity = 1e-4` (one rule for the three models). The evidence
#'   for `1e-4` comes from fits of [panel_mcopula()] (see its help page): the
#'   Monte Carlo study has no fit of this model, whose entity integral
#'   differs (the control is a continuous pivot of a vine with one more
#'   outcome). For this model the threshold is therefore the common rule,
#'   not a calibration of its own; compare estimates across `nq`
#'   ([quad_check()]) when the check warns or the application is sensitive.
#'   `fit$quad$n_floor` counts the values of period contributions at
#'   quadrature nodes that are at the numerical floor `1e-300` at the
#'   estimate (at nodes that carry weight, so one period at the floor
#'   counts once for each such node; see [panel_mcopula()]), and the fit
#'   warns when there are any.
#' @return An object of class `c("panelai_fit", "panelai_cfcopula")` with,
#'   besides the common elements, `estimator`, `coefficients` (link scale;
#'   names of the form `<y>:<x>`, `<y>:mean.nu`, `cfx<k>:z_rho`,
#'   `cop12:<par>`), `vcov_all` (`analytic`, `naive`, and `bootstrap` when
#'   computed), `influence` (two-step influence functions, `N x p`),
#'   `first_stage`, `diagnostics` (see [cf_diagnostics()]), `boot` (the
#'   bootstrap estimates), `loglik`, `runs`, `regular`, `quad`,
#'   `re_boundary` (outcomes whose `sd_b` is fixed at 0 by the boundary
#'   refit of step 1), `re_boundary_test` (per outcome, `NULL` or the record
#'   of that refit, as in [panel_mcopula()], section "Random effects at the
#'   boundary": the refit is adopted only if the boundary is a maximum,
#'   `maximum`, `slope`, `probe_gain`, `probe_reference`) and
#'   `internal` (the Model B object used by [ape()], [joint_prob()] and
#'   [dependence()]).
#' @references Breitung, J., Mayer, A. and Wied, D. (2024). Asymptotic
#'   properties of endogeneity corrections using nonlinear transformations.
#'   The Econometrics Journal. arXiv:2207.09246.
#'
#'   Haschka, R. E. (2022). Handling endogenous regressors using copulas: a
#'   generalization to linear panel models with fixed effects and
#'   correlated regressors. Journal of Marketing Research, 59, 860-881.
#'   \doi{10.1177/00222437211070820}
#'
#'   Park, S. and Gupta, S. (2012). Handling endogenous regressors by joint
#'   estimation using copulas. Marketing Science, 31, 567-586.
#'   \doi{10.1287/mksc.1120.0718}
#' @seealso [panel_cfcop_sim()], [cf_diagnostics()], [exog_test()],
#'   [cf_test()], [first_stage()], [cf_ape()], [panelai_cfcopula-methods].
#' @examples
#' d <- panel_cfcop_sim(N = 60, T = 3, margins = "gaussian", rho_x = 0.5,
#'                      e_dist = "exponential", seed = 1)
#' fit <- panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x",
#'                    instruments = "q", margins = "gaussian",
#'                    vcov = "naive", n_starts = c(margin = 1),
#'                    control = list(diag_R = 19))
#' fit
#' exog_test(fit, lr = FALSE)
#' \donttest{
#' summary(fit)
#' cf_diagnostics(fit, R = 49)
#' ape(fit, "y1", "x")
#' }
#' @export
panel_cfcop <- function(formula, data, id = NULL, time = NULL, endog, instruments = NULL,
                        include_instruments = FALSE, flexible_control = FALSE,
                        margins, link = "gaussian", copula = "independence", rotation = 0,
                        cf = "within", rank_by = c("Ti", "pooled"),
                        cre_ti = c("none", "intercept", "interact"),
                        re = c("correlated", "diagonal"), method = c("ifm", "ml"),
                        vcov = NULL, B = 199L, nq = NULL, adaptive = TRUE, n_starts = NULL,
                        seed = 1L, fixed = NULL, e2_knots = 5L,
                        threads = NULL, control = list()) {
  rank_by <- match.arg(rank_by)
  cre_ti <- match.arg(cre_ti)
  re <- match.arg(re)
  method <- match.arg(method)
  formulas <- NULL
  if (is.list(formula) && !inherits(formula, "formula")) {
    formulas <- formula
    formula <- .cfcop_union_formula(formulas)
  }
  panel_engine(formula, data, id, time, "cfcopula", if (is.null(vcov)) "default" else vcov,
               list(endog = endog, instruments = instruments,
                    include_instruments = include_instruments,
                    flexible_control = flexible_control, margins = margins,
                    formulas = formulas, link = link, copula = copula, rotation = rotation,
                    cf = cf, rank_by = rank_by, cre_ti = cre_ti, re = re, method = method,
                    B = B, nq = nq, adaptive = adaptive, n_starts = n_starts, seed = seed,
                    fixed = fixed, e2_knots = e2_knots, threads = threads, control = control),
               match.call())
}

# The registry declares vcov = c("default", "analytic",
# "bootstrap", "naive"). panel_lm(vcov = NULL) selects the first declared
# type, so "default" stands for "not given" and fit_cfcop() resolves it by
# .cfcop_default_vcov() and records the type used in fit$vcov_type.
# `threads` sets the option PanelAI.threads for the
# compiled likelihood during the fit (Model B's control$threads also works).

# The registry fitter: fit(fs, vcov, ...).
fit_cfcop <- function(fs, vcov = "default", endog = NULL, instruments = NULL,
                      include_instruments = FALSE, flexible_control = FALSE, margins = NULL,
                      formulas = NULL, link = "gaussian", copula = "independence",
                      rotation = 0, cf = "within", rank_by = "Ti", cre_ti = "none",
                      re = "correlated", method = "ifm", B = 199L, nq = NULL,
                      adaptive = TRUE, n_starts = NULL, seed = 1L, fixed = NULL,
                      e2_knots = 5L, threads = NULL, control = list(), ...) {
  t_all <- proc.time()[[3L]]
  K <- fs$K
  if (!is.null(formulas) && length(formulas) != K)
    stop("The number of formulas must equal the number of outcomes.", call. = FALSE)
  spec <- .cfcop_spec(fs$formula, formulas, fs$id, fs$time, endog, instruments,
                      include_instruments, flexible_control, margins, link, copula, rotation,
                      cf, rank_by, cre_ti, re, method, nq, adaptive, n_starts, seed, fixed,
                      e2_knots, control, K)
  if (!is.null(threads)) spec$control$threads <- .mcop_threads(threads)
  op_threads <- options(PanelAI.threads = spec$control$threads)
  on.exit(options(op_threads), add = TRUE)
  vtype <- if (identical(vcov, "default")) .cfcop_default_vcov(K) else vcov
  if (K == 2L && vtype == "analytic" && !.cfcop_tpd19_passed)
    message("analytic two-step variance not yet validated by Monte Carlo for two outcomes")
  B <- as.integer(B)
  if (vtype == "bootstrap" && (length(B) != 1L || is.na(B) || B < 2L))
    stop("`B` must be an integer >= 2.", call. = FALSE)
  warns <- character(0)
  # 1. first stage, control, designs
  prep <- .cfcop_prepare(fs$data, spec)
  for (nt in prep$notes) message(nt)
  notes <- prep$notes
  warns <- c(warns, prep$warns)
  mods <- .cfcop_models(prep, spec)
  # 2. estimation
  t1 <- proc.time()[[3L]]
  est <- .cfcop_estimate(prep, mods, spec)
  t1 <- proc.time()[[3L]] - t1
  warns <- c(warns, est$warns)
  # the notes of estimation (fixed weak random effects) reach fit$notes
  notes <- c(notes, est$notes)
  jm <- mods$jm
  lay <- jm$layout
  map <- mods$map_j
  keep <- !is.na(map)
  sc <- est$sc
  # 3. variances
  t2 <- proc.time()[[3L]]
  inf <- .cfcop_influence(est, mods, prep, spec)
  t2 <- proc.time()[[3L]] - t2
  dn <- unname(map[keep])
  p <- length(dn)
  idx <- est$idx
  pos_d <- match(lay$name[idx], names(map)[keep])
  to_rep <- function(iota) {
    out <- matrix(0, prep$N, p, dimnames = list(NULL, dn))
    out[, pos_d] <- sweep(iota, 2L, sc[idx], "/")
    out
  }
  infl_a <- to_rep(inf$analytic)
  infl_n <- to_rep(inf$naive)
  vall <- list(analytic = .cfcop_V_of(infl_a), naive = .cfcop_V_of(infl_n))
  coef_rep <- stats::setNames((est$psi / sc)[keep], dn)
  free_rep <- stats::setNames(est$free[keep], dn)
  fixed_rep <- coef_rep[!free_rep]
  regular <- isTRUE(est$regular)
  boot <- NULL
  if (vtype == "bootstrap") {
    t3 <- proc.time()[[3L]]
    bs <- if (is.null(spec$dctl$boot_seed)) spec$seed else spec$dctl$boot_seed
    boot <- .cfcop_bootstrap(spec, prep$data, coef_rep, fixed_rep, B, bs)
    ok <- stats::complete.cases(boot)
    Vb <- matrix(0, p, p, dimnames = list(dn, dn))
    if (sum(ok) >= 2L) {
      fr <- which(free_rep)
      Vb[fr, fr] <- stats::cov(boot[ok, fr, drop = FALSE])
    } else Vb[] <- NA_real_
    vall$bootstrap <- Vb
    if (attr(boot, "n_failed") > 0L)
      warns <- c(warns, sprintf("Bootstrap: %d of %d replications failed and are omitted.",
                                attr(boot, "n_failed"), B))
    # irregular replications are kept but reported
    if (isTRUE(attr(boot, "n_irregular") > 0L))
      warns <- c(warns, sprintf(paste0("Bootstrap: %d of %d replications ended at an irregular ",
                                       "maximum; they are kept in the bootstrap variance."),
                                attr(boot, "n_irregular"), B))
    attr(boot, "seconds") <- proc.time()[[3L]] - t3
  }
  if (!regular && !isTRUE(spec$control$force_vcov)) {
    vall <- lapply(vall, function(V) V * NA)
    infl_a <- infl_a * NA
    infl_n <- infl_n * NA
  }
  # 4. log-likelihood with density factor 1 for the control
  lphi <- if (spec$linked) as.vector(rowsum(stats::dnorm(prep$nu, log = TRUE), prep$g,
                                            reorder = TRUE)) else 0
  ll_i <- est$ll_i_int - lphi
  # 5. quadrature checks
  quad <- list(nq = jm$nq, adaptive = isTRUE(spec$adaptive), delta_loglik = NA_real_,
               delta_entity_max = NA_real_, delta_pivot = NA_real_,
               n_fallback = if (is.null(est$adapt)) 0L else est$adapt$n_fallback,
               # the count of floored values of period
               # contributions at quadrature nodes at the estimate, stored and
               # warned on as in Model B
               n_floor = if (is.null(est$n_floor)) NA_integer_ else as.integer(est$n_floor))
  qc <- .mcop_quad_checks(est$psi, jm, est$adapt, est$loglik_int, spec$control, est$ll_i_int)
  quad[names(qc)] <- qc
  warns <- c(warns, attr(qc, "warnings"), .mcop_floor_warning(quad$n_floor))
  # 6. diagnostics and warnings
  diag <- .cfcop_diagnostics(prep, R = spec$dctl$diag_R, seed = spec$seed,
                             margins = spec$margins)
  if (spec$estimator %in% c("E1", "E4")) {
    warns <- c(warns, diag$warnings)
    if (spec$estimator == "E1" && all(prep$Ti == 2L))
      warns <- c(warns, paste0("E1 (copula only) on two-wave data: the within residual is ",
                               "symmetric and identification rests on its kurtosis alone; ",
                               "report E1 as a sensitivity analysis."))
  }
  # 7. the result
  dlay <- data.frame(name = dn, natural = .cfcop_natural_names(jm, map),
                     block = ifelse(startsWith(dn, "cfx"), "link", lay$block[keep]),
                     type = lay$type[keep], k = match(sub(":.*$", "", dn), prep$ynames),
                     stringsAsFactors = FALSE)
  timing <- list(estimation_seconds = t1, variance_seconds = t2,
                 bootstrap_seconds = if (is.null(boot)) NA_real_ else attr(boot, "seconds"),
                 total_seconds = proc.time()[[3L]] - t_all)
  fit <- list(
    coefficients = coef_rep, vcov = vall[[vtype]], vcov_type = vtype, vcov_all = vall,
    residuals = NULL, fitted.values = NULL, df.residual = prep$n - sum(free_rep),
    nobs = prep$n, N = prep$N, Ti = stats::setNames(prep$Ti, prep$fs$entity_ids),
    entity_ids = prep$fs$entity_ids, Tn = prep$fs$Tn, balanced = prep$fs$balanced,
    model = "cfcopula", formula = fs$formula, formulas = formulas, terms = fs$terms,
    id = prep$fs$id, time = prep$fs$time, inference = "z", notes = unique(notes),
    resid_index = row_index(prep$fs),
    estimator = spec$estimator, K = K, margins = spec$margins, ynames = prep$ynames,
    endog = spec$endog, instruments = spec$instruments, link = spec$link,
    link_rotation = spec$link_rotation, copula = if (K == 2L) spec$copula else NULL,
    rotation = spec$rotation, rank_by = spec$rank_by, re = spec$re, cre_ti = spec$cre_ti,
    method = spec$method, par = coef_rep, free = free_rep, fixed = fixed_rep,
    layout = dlay, loglik = sum(ll_i), ll_i = ll_i, influence = infl_a,
    influence_naive = infl_n, regular = regular, flags = est$flags,
    re_boundary = prep$ynames[est$bnd], has_meannu = prep$has_meannu,
    re_corr_fixed = if (length(est$re_corr_fixed))
      unname(ifelse(is.na(map[est$re_corr_fixed]), est$re_corr_fixed,
                    map[est$re_corr_fixed])) else character(0),
    boundary_refits = est$boundary_refits,
    # the record of the step-1 boundary test of each outcome,
    # as fit$re_boundary_test of panel_mcopula()
    re_boundary_test = stats::setNames(lapply(est$step1, function(s) s$boundary_test),
                                       prep$ynames),
    first_stage = list(coef = prep$pi, r2_within = prep$r2_within, xdd = prep$xdd,
                       V = prep$V, nu = prep$nu, group = prep$grp,
                       regressors = colnames(prep$Zt), instruments = spec$instruments,
                       tie_share = prep$tie_share,
                       tie_share_within = prep$tie_share_within,
                       tie_share_resid = prep$tie_share_resid,
                       n_distinct_x = prep$n_distinct_x,
                       n_distinct_within = prep$n_distinct_within),
    diagnostics = diag, boot = boot, B = if (is.null(boot)) NULL else B,
    quad = quad, runs = .cfcop_runs_table(est, mods, prep), timing = timing,
    spec = spec, prep = prep, mods = mods, est = est, inf = inf,
    seed = seed, control = spec$control, warnings = unique(warns))
  fit$internal <- .cfcop_internal_fit(fit)
  fv <- .mcop_fitted(fit$internal)
  fit$fitted.values <- fv[, prep$ynames, drop = FALSE]
  fit$residuals <- prep$Y0 - fit$fitted.values
  for (w in unique(warns)) warning(w, call. = FALSE)
  fit
}

# Run table (one row per optimisation run).
.cfcop_runs_table <- function(est, mods, prep) {
  rows <- list()
  K <- length(est$step1)
  for (k in seq_len(K)) for (r in c(est$step1[[k]]$runs_initial, est$step1[[k]]$runs))
    rows[[length(rows) + 1L]] <- .mcop_run_row(r, r$reg, if (K == 1L) "fit" else "step1", k)
  if (!is.null(est$step2)) for (r in est$step2$runs)
    rows[[length(rows) + 1L]] <- .mcop_run_row(r, r$reg, "step2")
  if (!is.null(est$ml)) for (r in est$ml$runs)
    rows[[length(rows) + 1L]] <- .mcop_run_row(r, r$reg, "ml")
  do.call(rbind, rows)
}

# The internal Model B object of a Model D fit (class panelai_mcopula): the
# joint internal model at the Model D estimate, with the Model D variance
# and influence functions placed in its layout (zeros for the fixed
# parameters of the control). Used by ape(), joint_prob() and dependence()
# (the structural estimands are Model B's at Model D's
# parameters, the control integrated out).
.cfcop_internal_fit <- function(fit) {
  est <- fit$est
  mods <- fit$mods
  prep <- fit$prep
  jm <- mods$jm
  lay <- jm$layout
  sc <- est$sc
  map <- mods$map_j
  p <- nrow(lay)
  V <- matrix(0, p, p, dimnames = list(lay$name, lay$name))
  ii <- which(!is.na(map))
  dn <- unname(map[ii])
  V[ii, ii] <- fit$vcov[dn, dn]
  infl <- matrix(0, prep$N, p, dimnames = list(NULL, lay$name))
  infl[, ii] <- fit$influence[, dn]
  rec <- prep$recipe
  if (jm$K > prep$K)
    rec[[jm$K]] <- list(rhs = stats::delete.response(stats::terms(~ 1)), base = character(0),
                        columns = character(0), scale = numeric(0), colinfo = list(),
                        intercept = FALSE, tv = character(0), means = character(0),
                        vars = character(0))
  vv <- unique(unlist(lapply(prep$recipe, function(r) all.vars(r$rhs))))
  frame <- prep$data[, intersect(vv, names(prep$data)), drop = FALSE]
  rownames(frame) <- NULL
  par <- stats::setNames(est$psi / sc, lay$name)
  out <- list(coefficients = par, par = par, par_internal = est$psi, scale = stats::setNames(sc, lay$name),
              layout = lay, mcop = jm, K = jm$K, margins = jm$margins, ynames = jm$ynames,
              design = rec, frame = frame, levels = c(prep$oc$levels, list(NULL))[seq_len(jm$K)],
              J = jm$J, id = prep$fs$id, time = prep$fs$time, re = jm$re,
              copula = jm$copula, order = if (jm$K == 3L) stats::setNames(jm$order, c("A", "B", "P")),
              pivot = if (jm$K == 3L) jm$pivot, free = stats::setNames(est$free, lay$name),
              vcov = V, vcov_all = list(V), vcov_type = fit$vcov_type, influence = infl,
              control = fit$control, method = fit$method, cre = "mundlak", cre_means = "all",
              cre_ti = fit$cre_ti, nu = NULL, N = prep$N, nobs = prep$n,
              Ti = fit$Ti, entity_ids = fit$entity_ids, balanced = fit$balanced, Tn = fit$Tn,
              loglik = fit$loglik, regular = fit$regular, model = "mcopula",
              label = "Model D (internal Model B object)")
  class(out) <- c("panelai_fit", "panelai_mcopula")
  out
}

# Variance types for vcov(fit, type = ) (registry vcov_fun).
.cfcop_vcov_fun <- function(object, type) {
  if (identical(type, "default")) return(object$vcov)
  V <- object$vcov_all[[type]]
  if (is.null(V))
    stop("Variance type `", type, "` is not available for this fit",
         if (identical(type, "bootstrap")) "; refit with vcov = \"bootstrap\"", ".",
         call. = FALSE)
  V
}

register_model_D <- function() {
  register_panel_model("cfcopula", fit_cfcop,
                       "Copula control function in a CRE copula panel (Model D)", "z",
                       vcov = c("default", "analytic", "bootstrap", "naive"),
                       vcov_fun = .cfcop_vcov_fun, multivariate = TRUE, family = "D")
}
