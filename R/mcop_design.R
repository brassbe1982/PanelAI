# ---------------------------------------------------------------------------
# Model B estimator: equation designs, Mundlak means, Ti terms, internal
# scaling and outcome checks (the data rules). Nothing here is exported.
# ---------------------------------------------------------------------------

# Base model matrix of one equation from the estimation sample.
# `rhs` is a terms object without response.
.mcop_base_matrix <- function(rhs, data, xlev = NULL, contrasts = NULL) {
  mf <- stats::model.frame(rhs, data, xlev = xlev, na.action = stats::na.pass,
                           drop.unused.levels = is.null(xlev))
  Z <- stats::model.matrix(rhs, mf, contrasts.arg = contrasts)
  ctr <- attr(Z, "contrasts")
  asg <- attr(Z, "assign")
  attr(Z, "assign") <- NULL
  attr(Z, "contrasts") <- NULL
  list(Z = Z, xlevels = stats::.getXlevels(rhs, mf), contrasts = ctr, assign = asg)
}

# Term and variables of each column of the base matrix: for
# column j, the term label, the model-frame variables of the term (e.g. `x1`,
# `f3`, `I(x1^2)`) and the data variables they are computed from (all.vars).
# Used by ape() and joint_pe() to find every column that depends on a
# variable. NULL if the information cannot be derived.
.mcop_col_info <- function(rhs, data, cols) {
  bm <- tryCatch(.mcop_base_matrix(rhs, data), error = function(e) NULL)
  if (is.null(bm) || is.null(bm$assign) || !identical(colnames(bm$Z), cols)) return(NULL)
  fac <- attr(rhs, "factors")
  labs <- attr(rhs, "term.labels")
  mfv <- if (length(fac)) rownames(fac) else character(0)
  dv <- lapply(mfv, function(v) tryCatch(all.vars(str2lang(v)), error = function(e) v))
  names(dv) <- mfv
  out <- lapply(seq_along(cols), function(j) {
    a <- bm$assign[j]
    if (a == 0L) return(list(term = "(Intercept)", mf = character(0), data = character(0)))
    mf <- mfv[fac[, a] > 0]
    list(term = labs[a], mf = mf, data = unique(unlist(dv[mf], use.names = FALSE)))
  })
  names(out) <- cols
  out
}

# Indicator matrix of the values `vals` of Ti, at the row level.
.mcop_ti_cols <- function(Ti_row, vals) {
  if (!length(vals)) return(matrix(0, length(Ti_row), 0L))
  M <- vapply(vals, function(v) as.numeric(Ti_row == v), numeric(length(Ti_row)))
  M <- matrix(M, nrow = length(Ti_row))
  colnames(M) <- paste0("Ti.", vals)
  M
}

# Equation designs (constant, regressors, Mundlak means, Ti terms, internal
# scaling). Returns the raw (unscaled) design
# matrices W, the recipe needed to rebuild them on new data, the scale
# factors and notes.
#   fs        panelai_frame (multivariate)
#   formulas  NULL (one cbind formula: the same regressors in every equation)
#             or a list of K two-sided formulas
.mcop_designs <- function(fs, formulas, margins, cre, cre_means, cre_ti, re) {
  K <- length(margins)
  g <- fs$g
  Ti <- fs$Ti
  Ti_row <- Ti[g]
  notes <- character(0)
  use_means <- cre == "mundlak" && re != "none"
  base <- vector("list", K)
  rec <- vector("list", K)
  for (k in seq_len(K)) {
    rhs <- if (is.null(formulas)) stats::delete.response(fs$terms) else
      stats::delete.response(stats::terms(formulas[[k]]))
    bm <- if (is.null(formulas))
      list(Z = fs$Z, xlevels = fs$xlevels, contrasts = fs$contrasts) else
      .mcop_base_matrix(rhs, fs$data)
    Z <- bm$Z
    cinfo <- .mcop_col_info(rhs, fs$data, colnames(Z))
    has_int <- "(Intercept)" %in% colnames(Z)
    if (margins[k] == "oprobit" && has_int) {
      Z <- Z[, colnames(Z) != "(Intercept)", drop = FALSE]
      has_int <- FALSE
    }
    nonint <- setdiff(colnames(Z), "(Intercept)")
    tinv <- time_invariant(Z[, nonint, drop = FALSE], g, Ti)
    base[[k]] <- Z
    rec[[k]] <- list(rhs = rhs, xlevels = bm$xlevels, contrasts = bm$contrasts,
                     intercept = has_int, drop_int = margins[k] == "oprobit",
                     base = colnames(Z), tv = nonint[!tinv],
                     colinfo = if (is.null(cinfo)) NULL else cinfo[colnames(Z)],
                     vars = all.vars(rhs))
  }
  # candidate mean columns per equation (cre_means = "own" or "all")
  allv <- unique(unlist(lapply(rec, `[[`, "tv")))
  src <- list()
  srck <- list()
  for (v in allv) for (k in seq_len(K)) if (v %in% rec[[k]]$tv) {
    src[[v]] <- base[[k]][, v]
    srck[[v]] <- k
    break
  }
  Mn <- if (length(allv)) gmean(do.call(cbind, src), g, Ti) else matrix(0, fs$n, 0L)
  colnames(Mn) <- allv
  ti_all <- sort(unique(Ti))
  ti_ind <- if (cre_ti != "none" && use_means) ti_all[-1L] else integer(0)
  if (cre_ti != "none" && use_means && length(ti_all) == 1L)
    notes <- c(notes, paste0("cre_ti = \"", cre_ti, "\" has no effect in a panel ",
                             "where every entity has the same Ti."))
  W <- vector("list", K)
  for (k in seq_len(K)) {
    Wk <- base[[k]]
    chk_rank <- function(M) qr(if (rec[[k]]$intercept) M else cbind(1, M),
                               tol = 1e-7)$rank
    need <- ncol(Wk) + if (rec[[k]]$intercept) 0L else 1L
    if (chk_rank(Wk) < need)
      stop("The regressors of equation ", k, " (", colnames(fs$Y)[k], ") are ",
           "collinear", if (!rec[[k]]$intercept) " (with the thresholds or a constant)",
           ".", call. = FALSE)
    cand <- list()
    if (use_means) {
      mv <- if (cre_means == "own") rec[[k]]$tv else allv
      if (cre_ti == "interact" && length(ti_all) > 1L) {
        for (v in mv) for (tv in ti_all) {
          cand[[paste0("mean.", v, ":Ti.", tv)]] <- Mn[, v] * (Ti_row == tv)
        }
      } else {
        for (v in mv) cand[[paste0("mean.", v)]] <- Mn[, v]
      }
      if (length(ti_ind)) {
        TM <- .mcop_ti_cols(Ti_row, ti_ind)
        for (j in seq_len(ncol(TM))) cand[[colnames(TM)[j]]] <- TM[, j]
      }
    }
    kept <- character(0)
    dropped <- character(0)
    for (nm in names(cand)) {
      M2 <- cbind(Wk, cand[[nm]])
      if (chk_rank(M2) == need + 1L) {
        Wk <- M2
        colnames(Wk)[ncol(Wk)] <- nm
        need <- need + 1L
        kept <- c(kept, nm)
      } else dropped <- c(dropped, nm)
    }
    if (length(dropped))
      notes <- c(notes, paste0("Equation ", k, ": collinear column(s) dropped: ",
                               paste(dropped, collapse = ", "), "."))
    rec[[k]]$means <- kept[startsWith(kept, "mean.")]
    # with cre_means = "all" a mean may be of a column of another
    # equation; its recipe (rhs, levels, contrasts) is kept to rebuild it
    ov <- setdiff(allv, colnames(base[[k]]))
    rec[[k]]$mean_src <- stats::setNames(lapply(ov, function(v)
      rec[[srck[[v]]]][c("rhs", "xlevels", "contrasts")]), ov)
    rec[[k]]$ti_terms <- kept[!startsWith(kept, "mean.")]
    rec[[k]]$cre_ti <- cre_ti
    rec[[k]]$ti_values <- ti_all
    rec[[k]]$columns <- colnames(Wk)
    s <- apply(Wk, 2L, stats::sd)
    s[colnames(Wk) == "(Intercept)" | !is.finite(s) | s == 0] <- 1
    rec[[k]]$scale <- s
    W[[k]] <- Wk
  }
  list(W = W, recipe = rec, notes = notes)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Rebuild the (unscaled) design of equation k on new data. `g` is the entity
# index of the rows of `data` (1..G) and `Ti` the rows per entity. `use`
# (logical, default all rows) marks the rows that enter the Mundlak means and
# `Ti`: the rows that the listwise rule of the fit would keep
# (`Ti` must then count the used rows). With Ti terms (`cre_ti`), every entity
# must have a value of Ti that the estimation sample had.
.mcop_design_new <- function(rk, data, g, Ti, use = NULL) {
  if (is.null(use)) use <- rep(TRUE, length(g))
  bm <- .mcop_base_matrix(rk$rhs, data, xlev = rk$xlevels, contrasts = rk$contrasts)
  Z <- bm$Z
  if (rk$drop_int) Z <- Z[, colnames(Z) != "(Intercept)", drop = FALSE]
  miss <- setdiff(rk$base, colnames(Z))
  if (length(miss))
    stop("`newdata` does not give the columns ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  out <- Z[, rk$base, drop = FALSE]
  extra <- setdiff(rk$columns, rk$base)
  has_ti <- any(startsWith(extra, "Ti.") | grepl(":Ti.", extra, fixed = TRUE))
  if (has_ti && !is.null(rk$ti_values)) {
    tiu <- unique(Ti[g[use]])
    bad <- setdiff(tiu, rk$ti_values)
    if (length(bad))
      stop("`newdata` has entities with Ti = ", paste(sort(bad), collapse = ", "),
           " periods; the fit (cre_ti = \"", rk$cre_ti, "\") has Ti terms for Ti in {",
           paste(rk$ti_values, collapse = ", "), "} only.", call. = FALSE)
  }
  # entity means over the used rows
  gmean_use <- function(x) {
    G <- length(Ti)
    xs <- ifelse(use, x, 0)
    s <- as.vector(rowsum(xs, factor(g, levels = seq_len(G)), reorder = TRUE))
    (s / Ti)[g]
  }
  if (length(extra)) {
    Ti_row <- Ti[g]
    E <- matrix(0, nrow(out), length(extra), dimnames = list(NULL, extra))
    for (nm in extra) {
      if (startsWith(nm, "mean.")) {
        parts <- strsplit(sub("^mean\\.", "", nm), ":Ti.", fixed = TRUE)[[1L]]
        v <- parts[1L]
        x <- if (v %in% colnames(Z)) Z[, v] else {
          # a mean of a column of another equation (cre_means = "all")
          ms <- rk$mean_src[[v]]
          bm2 <- if (is.null(ms)) list(Z = matrix(0, nrow(Z), 0L)) else
            .mcop_base_matrix(ms$rhs, data, xlev = ms$xlevels, contrasts = ms$contrasts)
          if (!v %in% colnames(bm2$Z))
            stop("Cannot rebuild the mean column `", nm, "` from `newdata`.",
                 call. = FALSE)
          bm2$Z[, v]
        }
        mx <- gmean_use(x)
        if (length(parts) == 2L) mx <- mx * (Ti_row == as.numeric(parts[2L]))
        E[, nm] <- mx
      } else {
        E[, nm] <- as.numeric(Ti_row == as.numeric(sub("^Ti\\.", "", nm)))
      }
    }
    out <- cbind(out, E)
  }
  out[, rk$columns, drop = FALSE]
}

# Outcome checks and recoding. Returns the recoded matrix, the
# number of categories J of ordered outcomes and their original levels.
.mcop_check_outcomes <- function(Y, margins) {
  K <- ncol(Y)
  J <- rep(NA_integer_, K)
  lev <- vector("list", K)
  isint <- function(y) all(abs(y - round(y)) < 1e-8)
  for (k in seq_len(K)) {
    y <- Y[, k]
    nm <- colnames(Y)[k]
    switch(margins[k],
      gaussian = NULL,
      probit = {
        if (!all(y %in% c(0, 1)))
          stop("Outcome `", nm, "` (probit) must be 0/1.", call. = FALSE)
        if (length(unique(y)) < 2L)
          stop("Outcome `", nm, "` (probit) takes only one value.", call. = FALSE)
      },
      oprobit = {
        if (!isint(y))
          stop("Outcome `", nm, "` (oprobit) must be integer codes.", call. = FALSE)
        lv <- sort(unique(y))
        if (length(lv) < 3L)
          stop("Outcome `", nm, "` (oprobit) needs at least 3 observed categories.",
               call. = FALSE)
        Y[, k] <- match(y, lv)
        J[k] <- length(lv)
        lev[[k]] <- lv
      },
      poisson = ,
      negbin = {
        if (any(y < 0) || !isint(y))
          stop("Outcome `", nm, "` (", margins[k], ") must be non-negative integers.",
               call. = FALSE)
        Y[, k] <- round(y)
      },
      tobit = {
        if (any(y < 0))
          stop("Outcome `", nm, "` (tobit, censored at 0) must be non-negative.",
               call. = FALSE)
        if (!any(y == 0))
          warning("Outcome `", nm, "` (tobit) has no censored (zero) value.",
                  call. = FALSE)
        if (sum(y > 0) < 2L)
          stop("Outcome `", nm, "` (tobit) needs positive values.", call. = FALSE)
      },
      stop("Unknown margin `", margins[k], "`.", call. = FALSE))
  }
  list(Y = Y, J = J, levels = lev)
}
