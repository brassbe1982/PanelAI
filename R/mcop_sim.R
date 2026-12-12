# ---------------------------------------------------------------------------
# Model B simulator and true parameter values.
# ---------------------------------------------------------------------------

# Default true values: coefficients in the order
# (Intercept), x1, x2, mean.x1, mean.x2 (no intercept for oprobit).
.mcop_truth_margin <- function(margin) {
  switch(margin,
    gaussian = list(coef = c(1.0, 0.8, -0.5, 0.5, 0.3), anc = c(sigma = 1.0), sd_b = 0.8),
    probit = list(coef = c(-0.3, 0.6, -0.4, 0.4, -0.2), anc = NULL, sd_b = 0.9),
    oprobit = list(coef = c(0.6, -0.4, 0.4, -0.2),
                   anc = c(kappa1 = -0.8, kappa2 = 0.2, kappa3 = 1.1), sd_b = 0.9),
    poisson = list(coef = c(0.2, 0.4, -0.3, 0.3, 0.2), anc = NULL, sd_b = 0.6),
    negbin = list(coef = c(0.2, 0.4, -0.3, 0.3, 0.2), anc = c(alpha = 0.5), sd_b = 0.6),
    tobit = list(coef = c(0.5, 0.8, -0.5, 0.5, 0.3), anc = c(sigma = 1.2), sd_b = 0.8),
    stop("Unknown margin `", margin, "`.", call. = FALSE))
}

.mcop_truth_cop <- function(family, tree) {
  tab <- list(gaussian = c(k2 = 0.5, tree1a = 0.5, tree1b = 0.4, tree2 = 0.2),
              t = c(k2 = 0.5, tree1a = 0.5, tree1b = 0.4, tree2 = 0.2),
              clayton = c(k2 = 1.5, tree1a = 1.5, tree1b = 1.0, tree2 = 0.5),
              gumbel = c(k2 = 1.6, tree1a = 1.6, tree1b = 1.4, tree2 = 1.2),
              frank = c(k2 = 4.0, tree1a = 4.0, tree1b = 3.0, tree2 = 1.5),
              independence = c(k2 = NA, tree1a = NA, tree1b = NA, tree2 = NA))
  unname(tab[[family]][tree])
}

# Skeleton model (no data) carrying what .mcop_layout() needs.
.mcop_model_skeleton <- function(margins, copula, rotation, pivot) {
  K <- length(margins)
  xcols <- c("x1", "x2", "mean.x1", "mean.x2")
  W <- lapply(margins, function(m) {
    cn <- if (m == "oprobit") xcols else c("(Intercept)", xcols)
    matrix(0, 0L, length(cn), dimnames = list(NULL, cn))
  })
  Y <- matrix(0, 0L, K, dimnames = list(NULL, paste0("y", seq_len(K))))
  cop <- .mcop_copula_spec(K, copula, rotation)
  if (K == 3L) {
    pivot <- as.integer(pivot)
    ab <- setdiff(1:3, pivot)
    ord <- c(A = ab[1L], B = ab[2L], P = pivot)
  } else {
    ord <- seq_len(K)
    pivot <- NA_integer_
  }
  m <- list(K = K, margins = margins, ynames = colnames(Y), Y = Y, W = W,
            J = ifelse(margins == "oprobit", 4L, NA_integer_), copula = cop,
            pivot = pivot, order = ord, re = "correlated")
  m$layout <- .mcop_layout(m)
  m
}

#' True parameter values of the Model B simulator
#'
#' Returns the default true parameter vector of the Model B simulation
#' design in the parameter layout of the
#' package, on the link scale and on the natural scale.
#'
#' Model B is a frequentist correlated-random-effects copula model for
#' mixed-type panel outcomes: Mundlak means per outcome, correlated normal
#' random effects across outcomes, and a copula for the errors of a period;
#' for two outcomes this is the structure of Gunawan, Carter, Fiebig and Kohn
#' (2017), and for three outcomes the period copula is a D-vine on the latent
#' scale with a pivot outcome.
#'
#' @param margins Character vector of length 2 or 3; each one of
#'   `"gaussian"`, `"probit"`, `"oprobit"` (4 categories), `"poisson"`,
#'   `"negbin"`, `"tobit"`.
#' @param copula Period copula. Two outcomes: one of `"independence"`,
#'   `"gaussian"`, `"t"`, `"clayton"`, `"gumbel"`, `"frank"`. Three outcomes:
#'   `"gaussian"` or `"t"` (the trivariate elliptical copula as a D-vine),
#'   one family name for all three pair copulas, or
#'   `list(tree1a = , tree1b = , tree2 = )`.
#' @param rotation Rotation in degrees (0, 90, 180, 270; Clayton and Gumbel
#'   only). For three outcomes a scalar or a vector named `tree1a`,
#'   `tree1b`, `tree2`.
#' @param pivot Three outcomes: position of the pivot outcome.
#' @param natural Optional named numeric vector of natural-scale values that
#'   replace the defaults (names as in the `natural` element of the result).
#' @return A list with elements `link` (named link-scale vector, names as in
#'   `coef()` of a fit), `natural` (named natural-scale vector), `margins`,
#'   `copula`, `rotation`, `pivot`, `order` (positions of the outcomes A, B
#'   and the pivot P), `R_b` (random-effect correlation matrix in formula
#'   order), `Sigma_b`, `Lambda` (Cholesky factor of `Sigma_b` in the order
#'   (A, B, P)) and `layout` (data frame of parameter names, blocks and
#'   links).
#' @references Gunawan, D., Carter, C. K., Fiebig, D. G. and Kohn, R. (2017).
#'   Efficient Bayesian estimation for flexible panel models for
#'   multivariate outcomes: impact of life events on mental health and
#'   excessive alcohol consumption. arXiv:1706.03953.
#' @seealso [panel_mcopula_sim()]
#' @examples
#' tr <- panel_mcopula_truth(c("gaussian", "probit"), copula = "clayton",
#'                           rotation = 180)
#' tr$link
#' tr$natural
#' panel_mcopula_truth(c("probit", "gaussian", "poisson"), copula = "gaussian",
#'                     pivot = 2)$natural
#' @export
panel_mcopula_truth <- function(margins = c("gaussian", "probit"), copula = "gaussian",
                                rotation = 0, pivot = 2, natural = NULL) {
  K <- length(margins)
  if (!K %in% 2:3) stop("`margins` must have length 2 or 3.", call. = FALSE)
  bad <- setdiff(margins, .mcop_margins)
  if (length(bad)) stop("Unknown margin(s): ", paste(bad, collapse = ", "), ".",
                        call. = FALSE)
  if (K == 3L && !pivot %in% 1:3) stop("`pivot` must be 1, 2 or 3.", call. = FALSE)
  sk <- .mcop_model_skeleton(margins, copula, rotation, pivot)
  lay <- sk$layout
  nat <- stats::setNames(rep(NA_real_, nrow(lay)), lay$natural)
  for (k in seq_len(K)) {
    d <- .mcop_truth_margin(margins[k])
    y <- paste0("y", k)
    nat[lay$natural[lay$k %in% k & lay$type == "coef"]] <- d$coef
    if (length(d$anc)) nat[paste0(y, ":", names(d$anc))] <- d$anc
    nat[paste0(y, ":sd_b")] <- d$sd_b
  }
  Rb <- if (K == 2L) matrix(c(1, 0.5, 0.5, 1), 2L) else
    matrix(c(1, 0.5, 0.3, 0.5, 1, 0.4, 0.3, 0.4, 1), 3L)
  if (K == 2L) {
    nat["re:r_12"] <- 0.5
    fam <- sk$copula$family
    if (fam != "independence")
      nat[lay$natural[lay$block == "cop" & lay$pair %in% "12"]] <- .mcop_truth_cop(fam, "k2")
    if (fam == "t") nat["cop:nu"] <- 5
  } else {
    o <- sk$order
    rAB <- Rb[o[["A"]], o[["B"]]]
    rAP <- Rb[o[["A"]], o[["P"]]]
    rBP <- Rb[o[["B"]], o[["P"]]]
    p <- (rBP - rAB * rAP) / sqrt((1 - rAB^2) * (1 - rAP^2))
    nat[lay$natural[lay$type == "re_z"]] <- c(rAB, rAP, p)
    for (tr in c("tree1a", "tree1b", "tree2")) {
      fam <- sk$copula[[tr]]$family
      if (fam != "independence")
        nat[lay$natural[lay$block == "cop" & lay$pair %in% tr]] <- .mcop_truth_cop(fam, tr)
    }
    if (sk$copula$type == "t") nat["cop:nu"] <- 5
  }
  if (!is.null(natural)) {
    unk <- setdiff(names(natural), names(nat))
    if (is.null(names(natural)) || length(unk))
      stop("Unknown names in `natural`: ", paste(unk, collapse = ", "), ".", call. = FALSE)
    nat[names(natural)] <- natural
  }
  link <- .mcop_link(nat, sk)
  sk$n <- 0L
  sk$offset <- matrix(0, 0L, K)
  pp <- .mcop_unpack(link, sk)
  Rb_f <- .mcop_cov2cor(pp$Sigma_b)
  list(link = link, natural = nat, margins = margins, copula = sk$copula,
       rotation = rotation, pivot = sk$pivot, order = sk$order, R_b = Rb_f,
       Sigma_b = pp$Sigma_b, Lambda = pp$Lambda, layout = lay)
}

#' Simulate panel data from Model B
#'
#' Simulates a panel with two or three outcomes of mixed type from the
#' data-generating process of Model B: Mundlak
#' correlated random effects, multivariate normal random effects across
#' outcomes, and a period copula (a D-vine with a pivot for three outcomes).
#'
#' Design `"cre_exact"`: `c_i ~ N(0, 1)`, `x1 = 0.5 c_i + sqrt(0.75) e`,
#' `x2 = 1{0.4 c_i + v > 0}`; entity means over the kept periods; random
#' effects `b_i = Lambda z_i`; period uniforms `U_it` from the copula by
#' conditional inversion; `y = F^{-1}(U; eta)` with
#' `eta = w' gamma + b`. `"cre_misspec"` adds `0.5 (xbar1_i^2 - mean)` to
#' every entity effect. `"serial"` gives the independent uniforms used by
#' the conditional inversion a Gaussian AR(1) dependence over time
#' (coefficient 0.5 on the normal scale), so that the copula within a period
#' is unchanged. `unbalanced = TRUE` keeps each `(i, t)` with probability
#' 0.8, at least one period per entity.
#'
#' @param N Number of entities.
#' @param T Number of periods.
#' @inheritParams panel_mcopula_truth
#' @param truth `NULL` for the default true values, or a list returned by
#'   [panel_mcopula_truth()] (whose `margins`, `copula`, `rotation` and
#'   `pivot` are then used).
#' @param design `"cre_exact"`, `"cre_misspec"` or `"serial"`.
#' @param unbalanced Logical; drop periods at random (see Details).
#' @param seed Optional integer seed. If given, the random number generator
#'   state of the session is restored on exit.
#' @return A data frame with columns `id`, `time`, `y1`, ..., `yK`, `x1`,
#'   `x2`, sorted by `id` and `time`, with attributes `truth` (the list of
#'   [panel_mcopula_truth()]), `latent` (list with `b`, the `N x K` random
#'   effects in formula order, and `U`, the `n x K` period uniforms) and
#'   `call`.
#' @seealso [panel_mcopula_truth()]
#' @examples
#' d <- panel_mcopula_sim(N = 50, T = 3, margins = c("gaussian", "probit"),
#'                        copula = "frank", seed = 1)
#' head(d)
#' d3 <- panel_mcopula_sim(N = 50, T = 3,
#'                         margins = c("probit", "gaussian", "poisson"),
#'                         copula = "clayton", pivot = 2, seed = 2)
#' colMeans(d3[, c("y1", "y2", "y3")])
#' @export
panel_mcopula_sim <- function(N = 1000, T = 4, margins = c("gaussian", "probit"),
                              copula = "gaussian", rotation = 0, pivot = 2,
                              truth = NULL, design = c("cre_exact", "cre_misspec", "serial"),
                              unbalanced = FALSE, seed = NULL) {
  cl <- match.call()
  design <- match.arg(design)
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit({
      if (is.null(old)) rm(".Random.seed", envir = globalenv())
      else assign(".Random.seed", old, envir = globalenv())
    }, add = TRUE)
    set.seed(seed)
  }
  if (is.null(truth)) truth <- panel_mcopula_truth(margins, copula, rotation, pivot)
  margins <- truth$margins
  K <- length(margins)
  N <- as.integer(N)
  TT <- as.integer(T)
  if (N < 1L || TT < 1L) stop("`N` and `T` must be positive.", call. = FALSE)
  nat <- truth$natural
  # 1. regressors
  ci <- stats::rnorm(N)
  e <- matrix(stats::rnorm(N * TT), N, TT)
  v <- matrix(stats::rnorm(N * TT), N, TT)
  x1 <- 0.5 * ci + sqrt(0.75) * e
  x2 <- (0.4 * ci + v > 0) * 1
  keep <- matrix(TRUE, N, TT)
  if (unbalanced) {
    keep <- matrix(stats::runif(N * TT) < 0.8, N, TT)
    none <- which(rowSums(keep) == 0L)
    for (i in none) keep[i, sample.int(TT, 1L)] <- TRUE
  }
  # long format, sorted by id then time
  grid <- which(t(keep), arr.ind = TRUE)            # columns: time, id
  grid <- grid[order(grid[, 2L], grid[, 1L]), , drop = FALSE]
  id <- grid[, 2L]
  time <- grid[, 1L]
  n <- length(id)
  X1 <- x1[cbind(id, time)]
  X2 <- x2[cbind(id, time)]
  # 2. entity means over the kept periods
  Ti <- tabulate(id, N)
  xb1 <- as.vector(rowsum(X1, id, reorder = TRUE)) / Ti
  xb2 <- as.vector(rowsum(X2, id, reorder = TRUE)) / Ti
  # 3. random effects b_i = Lambda z_i (internal order) -> formula order
  Zr <- matrix(stats::rnorm(N * K), N, K)
  Bint <- Zr %*% t(truth$Lambda)
  b <- Bint
  b[, truth$order] <- Bint
  if (design == "cre_misspec") {
    a <- 0.5 * (xb1^2 - mean(xb1^2))
    b <- b + a
  }
  # 4. period uniforms
  V <- matrix(stats::runif(n * K), n, K)
  if (design == "serial") {
    E <- array(0, c(N, TT, K))
    for (k in seq_len(K)) {
      E[, 1L, k] <- stats::rnorm(N)
      if (TT >= 2L) for (s in 2:TT)
        E[, s, k] <- 0.5 * E[, s - 1L, k] + sqrt(0.75) * stats::rnorm(N)
      V[, k] <- stats::pnorm(E[, , k][cbind(id, time)])
    }
  }
  cp <- function(tr_or_k2, pfx) {
    lay <- truth$layout
    j <- which(lay$block == "cop" & lay$pair %in% tr_or_k2)
    nu <- if ("cop:nu" %in% names(nat)) nat[["cop:nu"]] else NULL
    list(par = if (length(j)) unname(nat[lay$natural[j]]) else NA_real_, nu = nu)
  }
  U <- matrix(0, n, K)
  if (K == 2L) {
    pv <- cp("12")
    cop <- .mcop_pair(truth$copula$family, pv$par, truth$copula$rotation, pv$nu)
    U[, 1L] <- V[, 1L]
    U[, 2L] <- .mcop_hinv21(cop, V[, 2L], V[, 1L])
  } else {
    o <- truth$order
    mk <- function(tr, nu_add = 0) {
      pv <- cp(tr)
      nu <- if (!is.null(pv$nu)) pv$nu + nu_add
      .mcop_pair(truth$copula[[tr]]$family, pv$par, truth$copula[[tr]]$rotation, nu)
    }
    c12 <- mk("tree1a")
    c23 <- mk("tree1b")
    c13 <- mk("tree2", 1)
    # labels of the pair roles (1 = A, 2 = P, 3 = B)
    uP <- V[, 2L]
    uA <- .mcop_hinv12(c12, V[, 1L], uP)
    qB <- .mcop_hinv21(c13, V[, 3L], V[, 1L])
    uB <- .mcop_hinv21(c23, qB, uP)
    U[, o[["A"]]] <- uA
    U[, o[["P"]]] <- uP
    U[, o[["B"]]] <- uB
  }
  # 5.-6. indices and outcomes
  Y <- matrix(0, n, K)
  for (k in seq_len(K)) {
    y <- paste0("y", k)
    g0 <- if (margins[k] == "oprobit") 0 else nat[[paste0(y, ":(Intercept)")]]
    eta <- g0 + nat[[paste0(y, ":x1")]] * X1 + nat[[paste0(y, ":x2")]] * X2 +
      nat[[paste0(y, ":mean.x1")]] * xb1[id] + nat[[paste0(y, ":mean.x2")]] * xb2[id] +
      b[id, k]
    u <- U[, k]
    Y[, k] <- switch(margins[k],
      gaussian = eta + nat[[paste0(y, ":sigma")]] * stats::qnorm(u),
      probit = as.numeric(u > stats::pnorm(-eta)),
      oprobit = {
        kap <- nat[paste0(y, ":kappa", 1:3)]
        1 + rowSums(outer(u, rep(1, 3)) > stats::pnorm(outer(-eta, kap, "+")))
      },
      poisson = stats::qpois(u, exp(eta)),
      negbin = stats::qnbinom(u, size = 1 / nat[[paste0(y, ":alpha")]], mu = exp(eta)),
      tobit = pmax(0, eta + nat[[paste0(y, ":sigma")]] * stats::qnorm(u)))
  }
  colnames(Y) <- paste0("y", seq_len(K))
  out <- data.frame(id = id, time = time, Y, x1 = X1, x2 = X2)
  colnames(U) <- colnames(Y)
  colnames(b) <- colnames(Y)
  attr(out, "truth") <- truth
  attr(out, "latent") <- list(b = b, U = U)
  attr(out, "call") <- cl
  out
}
