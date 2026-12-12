# ---------------------------------------------------------------------------
# panel_lm(): one engine, a model registry, and the panel_* wrappers.
# ---------------------------------------------------------------------------

# Model registry. Each entry: fit (function(fs, vcov, ...)), label,
# inference ("t" or "z"), vcov (the variance types the model accepts; the
# first is the default), vcov_fun (optional function(object, type) that
# recomputes a variance after fitting; NULL = least squares via ls_vcov()),
# multivariate (TRUE if the model accepts a cbind() response), family.
# Model B registers its models in .onLoad() (the plugin contract).
.panel_registry <- new.env(parent = emptyenv())

register_panel_model <- function(name, fit, label, inference = c("t", "z"),
                                 vcov = vcov_types, vcov_fun = NULL,
                                 multivariate = FALSE, family = "A") {
  stopifnot(is.character(name), length(name) == 1L, is.function(fit),
            is.character(vcov), length(vcov) >= 1L,
            is.null(vcov_fun) || is.function(vcov_fun),
            is.logical(multivariate), length(multivariate) == 1L)
  inference <- match.arg(inference)
  assign(name, list(name = name, fit = fit, label = label, inference = inference,
                    vcov = vcov, vcov_fun = vcov_fun,
                    multivariate = multivariate, family = family),
         envir = .panel_registry)
  invisible(name)
}

register_model_A <- function() {
  register_panel_model("pooling", fit_pooling, "Pooled OLS", "t")
  register_panel_model("within", fit_within, "Within (fixed effects)", "t")
  register_panel_model("between", fit_between, "Between", "t")
  register_panel_model("fd", fit_fd, "First difference", "t")
  register_panel_model("random", fit_random, "Random effects (Swamy-Arora)", "z")
  register_panel_model("mundlak", fit_mundlak, "Mundlak correlated random effects", "z")
  register_panel_model("mg", fit_mg, "Mean group", "z", vcov = "mg")
  register_panel_model("ccemg", fit_ccemg, "CCE mean group", "z", vcov = "mg")
}

get_panel_model <- function(model) {
  if (!is.character(model) || length(model) != 1L ||
      !exists(model, envir = .panel_registry, inherits = FALSE))
    stop("Unknown model `", paste(model, collapse = " "), "`. Available: ",
         paste(sort(ls(.panel_registry)), collapse = ", "), ".", call. = FALSE)
  get(model, envir = .panel_registry, inherits = FALSE)
}

#' Registered panel models
#'
#' Lists the models that [panel_lm()] can fit. Model A (classical benchmarks)
#' is registered when the package is loaded; later models add entries to the
#' same registry.
#'
#' @return A data frame with columns `model` (the value to pass as
#'   `panel_lm(model = )`), `label`, `family` (the model family it
#'   belongs to, e.g. `"A"`), `inference` (`"t"` or `"z"`), `vcov` (accepted variance
#'   types, comma separated; the first is the default) and `multivariate`
#'   (whether a `cbind()` response is accepted).
#' @examples
#' panel_models()
#' @export
panel_models <- function() {
  nm <- sort(ls(.panel_registry))
  ent <- lapply(nm, get, envir = .panel_registry)
  data.frame(model = nm,
             label = vapply(ent, `[[`, "", "label"),
             family = vapply(ent, `[[`, "", "family"),
             inference = vapply(ent, `[[`, "", "inference"),
             vcov = vapply(ent, function(e) paste(e$vcov, collapse = ", "), ""),
             multivariate = vapply(ent, function(e) isTRUE(e$multivariate), NA),
             stringsAsFactors = FALSE)
}

panel_engine <- function(formula, data, id, time, model, vcov, args, call) {
  entry <- get_panel_model(model)
  # Variance types are those declared by the model;
  # NULL selects the model's first (default) type.
  if (is.null(vcov)) vcov <- entry$vcov[1L]
  if (!is.character(vcov) || length(vcov) != 1L || !vcov %in% entry$vcov)
    stop("`vcov` must be one of ", paste0("\"", entry$vcov, "\"", collapse = ", "),
         " for model `", model, "`; \"", paste(vcov, collapse = " "),
         "\" is not available.", call. = FALSE)
  # Model options must be arguments of the fitter; options
  # set to NULL count as not supplied.
  args <- args[!vapply(args, is.null, NA)]
  if (length(args)) {
    nm <- names(args)
    if (is.null(nm) || any(nm == ""))
      stop("Model options passed through `...` must be named.", call. = FALSE)
    opts <- setdiff(names(formals(entry$fit)), c("fs", "vcov", "..."))
    bad <- setdiff(nm, opts)
    if (length(bad))
      stop("Unknown option(s) for model `", model, "`: ",
           paste(bad, collapse = ", "), ". Available: ",
           if (length(opts)) paste(opts, collapse = ", ") else "none", ".",
           call. = FALSE)
  }
  fs <- panel_frame(formula, data, id, time,
                    multivariate = isTRUE(entry$multivariate))
  fit <- do.call(entry$fit, c(list(fs = fs, vcov = vcov), args))
  fit$call <- call
  fit$label <- entry$label
  # The class is c("panelai_fit", <model tag>).
  # The model tag is prefixed ("panelai_within", ...) so that bare names such
  # as "within" or "random" cannot collide with base generics (base::within).
  class(fit) <- c("panelai_fit", paste0("panelai_", fit$model))
  fit
}

#' Classical linear panel estimators (Model A)
#'
#' `panel_lm()` is the single engine behind the Model A estimators; the
#' wrappers `panel_pooled()`, `panel_fe()`, `panel_fd()`, `panel_between()`,
#' `panel_re()`, `panel_mundlak()`, `panel_mg()` and `panel_ccemg()` call it
#' with a fixed `model`. All return an object of class `panelai_fit` with
#' methods for `print`, `summary`, `coef`, `vcov`, `nobs`, `residuals`,
#' `fitted` and `predict`.
#'
#' @section Models:
#' * `"pooling"`: least squares of `y` on `(1, x)` over all rows.
#' * `"within"`: least squares on entity-demeaned data (`effect =
#'   "individual"`) or on two-way demeaned data (`effect = "twoways"`; exact
#'   in balanced panels, alternating projections otherwise). Time-invariant
#'   regressors are dropped with a message. Residual degrees of freedom are
#'   `n - N - p` and `n - (N + T - c) - p`, with `c` the number of connected
#'   components of the entity-period graph.
#' * `"between"`: unweighted least squares on the `N` entity means.
#' * `"fd"`: least squares on differences of consecutive observed rows of an
#'   entity (gaps in time are ignored), with an intercept unless the formula
#'   has `- 1`. With gaps the intercept is not a per-period drift.
#' * `"random"`: feasible GLS with Swamy-Arora variance components in the
#'   form of Baltagi and Chang (1994) for unbalanced panels;
#'   `theta_i = 1 - sqrt(s2e / (Ti * s2a + s2e))`.
#' * `"mundlak"`: the random effects regression augmented with the entity
#'   means of the time-varying regressors (correlated random effects). Its
#'   slopes on the time-varying regressors equal the within estimates, in
#'   balanced and unbalanced panels.
#' * `"mg"`, `"ccemg"`: mean group and common correlated effects mean group
#'   estimators (entity regressions, averaged; variance from the dispersion of
#'   the entity estimates).
#'
#' @section Data rules:
#' Rows are sorted by `id` then `time`, so results do not depend on the input
#' row order. The estimation sample is the set of rows with no missing value
#' in the response or a regressor; `N`, `Ti`, entity means and
#' cross-sectional averages are computed on that sample. All model variables
#' must be columns of `data`; `.` and `offset()` are not supported. The
#' pattern of observed periods may depend on the regressors and on the entity
#' effect, not on the idiosyncratic error.
#'
#' A regressor is time-invariant when its within (entity-demeaned)
#' variation is below `sqrt(.Machine$double.eps)` times its total variation
#' (maximum absolute deviation from its mean). The rule does not depend on
#' the units or the level of the regressor. Time-invariant regressors are
#' dropped from within and first-difference fits and kept, but left out of
#' the entity means, in random effects and Mundlak fits.
#'
#' A model registered with `multivariate = TRUE` accepts a `cbind()` response
#' (none of the Model A models does). Its estimation sample is listwise: a row
#' is used only if all outcomes and all regressors are observed.
#'
#' @section Variance:
#' `vcov = "conventional"` (default) reproduces `plm`. `vcov = "cluster"` is
#' the cluster-robust (entity clusters) estimator
#' `(W'W)^-1 (sum_i W_i' e_i e_i' W_i) (W'W)^-1` of the transformed regression;
#' `vcov = "cluster_ss"` multiplies it by `G/(G-1) * (n_W-1)/(n_W-k_W)`. Use a
#' cluster-robust variance for pooled OLS, for first differences, and
#' whenever serial correlation or heteroskedasticity is possible. The
#' conventional first-difference variance is valid only if the idiosyncratic
#' error is a random walk. The conventional between variance is valid in a
#' balanced panel under homoskedastic error components, but not in an
#' unbalanced panel, where the error variance of entity `i` depends on `Ti`;
#' use `vcov = "cluster"` (HC0) or `"cluster_ss"` (HC1) there. Mean group
#' estimators have no cluster option.
#'
#' Inference uses the t distribution with `df.residual` for pooling, within,
#' between and first-difference fits, and the standard normal for random
#' effects, Mundlak and mean group fits.
#'
#' @param formula A two-sided formula. An intercept is required for
#'   `"random"`, `"between"` and `"mundlak"`.
#' @param data A data frame or a [panel_data()] object.
#' @param id,time Names of the entity and period columns. Optional when
#'   `data` is a `panel_data` object.
#' @param model One of the models listed by [panel_models()].
#' @param vcov Variance type: `"conventional"`, `"cluster"` or
#'   `"cluster_ss"` for the least squares models. In `panel_lm()` the default
#'   `NULL` selects the first type the model declares (`"conventional"` for
#'   Model A, `"mg"` for the mean group models); [panel_models()] lists the
#'   accepted types.
#' @param ... Model options passed to the fitter: `effect` for `"within"`;
#'   `theta` and `time_effects` for `"mundlak"`. Unknown options are an
#'   error.
#' @param effect `"individual"` (one-way) or `"twoways"` (entity and period
#'   effects).
#' @param theta `"swar"` (Swamy-Arora quasi-demeaning) or `"pooled"`
#'   (`theta_i = 0`).
#' @param time_effects Logical. If `TRUE`, period indicators and their entity
#'   means are added; the slopes then equal the two-way within estimates.
#' @return An object of class `c("panelai_fit", "panelai_<model>")`: a list
#'   with `coefficients`, `vcov`, `vcov_type`, `residuals` (of the transformed
#'   regression, in sorted estimation-sample order), `fitted.values`,
#'   `df.residual`, `nobs` (`n`), `N`, `Ti`, `balanced`, `model`, `call`,
#'   `formula`, and where relevant `sigma2`, `theta` (scalar if balanced,
#'   one value per row otherwise), `ercomp`, `fixef`, `indcoef` and `aliased`.
#' @references Baltagi, B. H. and Chang, Y.-J. (1994). Incomplete panels.
#'   Journal of Econometrics, 62, 67-89. \doi{10.1016/0304-4076(94)90017-5}
#'
#'   Mundlak, Y. (1978). On the pooling of time series and cross section
#'   data. Econometrica, 46, 69-85. \doi{10.2307/1913646}
#'
#'   Pesaran, M. H. (2006). Estimation and inference in large heterogeneous
#'   panels with a multifactor error structure. Econometrica, 74, 967-1012.
#'   \doi{10.1111/j.1468-0262.2006.00692.x}
#' @seealso [panel_hausman()], [panel_cd()], [panel_models()].
#' @examples
#' set.seed(1)
#' d <- expand.grid(t = 1:6, id = 1:20)
#' a <- rnorm(20)[d$id]
#' d$x <- 0.5 * a + rnorm(nrow(d))
#' d$y <- 1 + 0.5 * d$x + a + rnorm(nrow(d))
#' fe <- panel_fe(y ~ x, d, id = "id", time = "t")
#' re <- panel_re(y ~ x, d, id = "id", time = "t", vcov = "cluster")
#' summary(re)
#' coef(panel_mundlak(y ~ x, d, id = "id", time = "t"))
#' panel_lm(y ~ x, d, id = "id", time = "t", model = "fd")
#' @export
panel_lm <- function(formula, data, id = NULL, time = NULL, model = "pooling",
                     vcov = NULL, ...) {
  panel_engine(formula, data, id, time, model, vcov, list(...), match.call())
}

#' @rdname panel_lm
#' @export
panel_pooled <- function(formula, data, id = NULL, time = NULL,
                         vcov = "conventional") {
  panel_engine(formula, data, id, time, "pooling", vcov, list(), match.call())
}

#' @rdname panel_lm
#' @export
panel_fe <- function(formula, data, id = NULL, time = NULL,
                     effect = c("individual", "twoways"), vcov = "conventional") {
  effect <- match.arg(effect)
  panel_engine(formula, data, id, time, "within", vcov, list(effect = effect),
               match.call())
}

#' @rdname panel_lm
#' @export
panel_fd <- function(formula, data, id = NULL, time = NULL, vcov = "conventional") {
  panel_engine(formula, data, id, time, "fd", vcov, list(), match.call())
}

#' @rdname panel_lm
#' @export
panel_between <- function(formula, data, id = NULL, time = NULL,
                          vcov = "conventional") {
  panel_engine(formula, data, id, time, "between", vcov, list(), match.call())
}

#' @rdname panel_lm
#' @export
panel_re <- function(formula, data, id = NULL, time = NULL, vcov = "conventional") {
  panel_engine(formula, data, id, time, "random", vcov, list(), match.call())
}

#' @rdname panel_lm
#' @export
panel_mundlak <- function(formula, data, id = NULL, time = NULL,
                          theta = c("swar", "pooled"), time_effects = FALSE,
                          vcov = "conventional") {
  theta <- match.arg(theta)
  panel_engine(formula, data, id, time, "mundlak", vcov,
               list(theta = theta, time_effects = time_effects), match.call())
}

#' @rdname panel_lm
#' @export
panel_mg <- function(formula, data, id = NULL, time = NULL) {
  panel_engine(formula, data, id, time, "mg", NULL, list(), match.call())
}

#' @rdname panel_lm
#' @export
panel_ccemg <- function(formula, data, id = NULL, time = NULL) {
  panel_engine(formula, data, id, time, "ccemg", NULL, list(), match.call())
}
