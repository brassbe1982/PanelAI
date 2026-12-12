# ---------------------------------------------------------------------------
# Model C (dynamic copula panel): data contract, designs,
# parameter layout and links.
# Nothing here is exported.
# ---------------------------------------------------------------------------

.dyncop_latent_normal <- c("gaussian", "probit", "oprobit", "tobit")

# The heckman wave-1 loading
# is bounded through its parametrisation, kappa = KMAX tanh(x / KMAX) with
# KMAX = 20 (x the link-scale value `w1:kappa`; x = kappa to 1% for
# |kappa| <= 3), so that kappa sd_b cannot grow without bound along the
# ridge of the T = 3 likelihood, where the wave-1 integrand in b becomes a
# step and the adaptive rule is invalid. R4 fails at |kappa| > 0.95 KMAX.
.dyncop_kappa_max <- 20
.dyncop_kappa_nat <- function(x) .dyncop_kappa_max * tanh(x / .dyncop_kappa_max)
.dyncop_kappa_link <- function(k) {
  r <- k / .dyncop_kappa_max
  if (any(abs(r) >= 1)) stop("|kappa| must be below ", .dyncop_kappa_max, ".", call. = FALSE)
  .dyncop_kappa_max * atanh(r)
}
.dyncop_kappa_d <- function(x) 1 - tanh(x / .dyncop_kappa_max)^2

# ---- lag function g() ---------------------------------------------------------
.dyncop_gspec <- function(margin, lag, J, yname) {
  if (is.null(lag)) lag <- "default"
  ok <- switch(margin, probit = , gaussian = "default", oprobit = c("default", "linear"),
               poisson = , negbin = c("default", "indicator", "both"),
               tobit = c("default", "level"))
  if (!is.character(lag) || length(lag) != 1L || !lag %in% ok)
    stop("`lag` must be one of ", paste0("\"", ok, "\"", collapse = ", "),
         " for the ", margin, " margin.", call. = FALSE)
  pos <- paste0("I(", yname, ">0)")
  l1p <- paste0("log1p(", yname, ")")
  out <- switch(margin,
    probit = , gaussian = list(names = yname, f = function(y) cbind(y)),
    oprobit = if (lag == "linear") list(names = yname, f = function(y) cbind(y)) else
      list(names = paste0(yname, 2:J), f = function(y) 1 * outer(y, 2:J, "==")),
    poisson = , negbin = switch(lag,
      default = list(names = l1p, f = function(y) cbind(log1p(y))),
      indicator = list(names = pos, f = function(y) cbind(as.numeric(y > 0))),
      both = list(names = c(pos, l1p), f = function(y) cbind(as.numeric(y > 0), log1p(y)))),
    tobit = if (lag == "level") list(names = yname, f = function(y) cbind(y)) else
      list(names = c(pos, yname), f = function(y) cbind(as.numeric(y > 0), y)))
  out$lag <- lag
  g0 <- out$f
  out$f <- function(y) {
    M <- g0(y)
    M <- matrix(as.numeric(M), length(y))
    colnames(M) <- out$names
    M
  }
  out
}

# ---- block decomposition ------------------------------------------------------------
# Pieces of the sequence log-likelihood of one entity, from the types of its
# modelled periods (cont = TRUE: continuous type). Returns an integer matrix
# with columns K, r1, r2, r3 (positions in 1..M; K = 2: earlier, later;
# K = 3: first, last, middle = A, B, pivot), or the length of a block that
# spans more than three periods (attribute "too_long").
.dyncop_entity_pieces <- function(cont) {
  M <- length(cont)
  out <- list()
  for (m in which(cont)) out[[length(out) + 1L]] <- c(1L, m, 0L, 0L)
  if (M >= 2L) for (m in 2:M)
    if (cont[m - 1L] && cont[m]) out[[length(out) + 1L]] <- c(2L, m - 1L, m, 0L)
  r <- rle(!cont)
  ends <- cumsum(r$lengths)
  begs <- ends - r$lengths + 1L
  for (k in which(r$values)) {
    a <- begs[k]
    b <- ends[k]
    per <- c(if (a > 1L) a - 1L, a:b, if (b < M) b + 1L)
    L <- length(per)
    if (L > 3L) return(structure(matrix(0L, 0L, 4L), too_long = L))
    out[[length(out) + 1L]] <- switch(L, c(1L, per, 0L, 0L), c(2L, per, 0L),
                                      c(3L, per[1L], per[3L], per[2L]))
  }
  if (!length(out)) return(matrix(0L, 0L, 4L))
  do.call(rbind, out)
}

# Pieces of a set of entities over modelled rows: `cont` per row, `start`
# (0-based starts of the entities' rows, length N + 1). Rows are numbered
# from 0 in the result (C++ convention).
.dyncop_pieces <- function(cont, start, ids = NULL) {
  N <- length(start) - 1L
  P <- vector("list", N)
  ps <- integer(N + 1L)
  for (i in seq_len(N)) {
    rr <- if (start[i + 1L] > start[i]) (start[i] + 1L):start[i + 1L] else integer(0)
    p <- .dyncop_entity_pieces(cont[rr])
    if (!is.null(attr(p, "too_long")))
      stop("Model C computes blocks spanning at most three periods; entity ",
           if (is.null(ids)) i else ids[i], " has a block of ", attr(p, "too_long"),
           " periods.", call. = FALSE)
    if (nrow(p)) {
      pr <- p[, 2:4, drop = FALSE]
      pr[pr > 0L] <- pr[pr > 0L] + start[i] - 1L
      p[, 2:4] <- pr
    }
    P[[i]] <- p
    ps[i + 1L] <- ps[i] + nrow(p)
  }
  M <- do.call(rbind, c(list(matrix(0L, 0L, 4L)), P))
  storage.mode(M) <- "integer"
  list(pieces = M, pstart = as.integer(ps))
}

# ---- outcome checks ---------------------------------------------------------------
.dyncop_check_y <- function(y, margin) {
  if (anyNA(y)) stop("The outcome has missing values.", call. = FALSE)
  bad <- switch(margin,
    probit = !all(y %in% c(0, 1)),
    oprobit = any(y != round(y) | y < 1),
    poisson = , negbin = any(y != round(y) | y < 0),
    tobit = any(y < 0),
    FALSE)
  if (bad)
    stop(switch(margin, probit = "Probit outcomes must be 0 or 1.",
                oprobit = "Ordered probit outcomes must be integers 1..J.",
                poisson = , negbin = "Count outcomes must be non-negative integers.",
                tobit = "Tobit outcomes must be non-negative (left-censored at 0)."),
         call. = FALSE)
  invisible(TRUE)
}

# ---- the model object ----------------------------------------------------------------
# fs: panelai_frame. Returns everything the likelihood, the fitter and the
# estimands need. check_rank = FALSE (tests only) keeps a design whose lag
# and initial-condition columns are collinear; "defer" records the problem in
# model$rank_error (the fitter stops after the split rules, so that rule F1
# is reported first).
.dyncop_model <- function(fs, margin, lag = "default", initial = "wooldridge",
                          ic_means = "modelled+initial", cre_ti = "none", presample = NULL,
                          copula = "gaussian", rotation = 0, theta_link = ~1, gap = NULL,
                          gap_link = "none", gas = FALSE, nq = 11L, adaptive = TRUE,
                          threads = 1L, check_rank = TRUE, quiet = FALSE) {
  notes <- character(0)
  msg <- function(...) if (!quiet) message(...)
  d0 <- fs$data
  y0 <- as.numeric(fs$y)
  if (is.null(y0)) stop("Model C has one outcome; a cbind() response is not supported ",
                        "(K > 1 dynamic systems are not implemented).", call. = FALSE)
  tm0 <- fs$times
  if (!is.numeric(tm0) || any(tm0 != round(tm0)))
    stop("Model C needs `time` to be an integer wave index (consecutive integers per ",
         "survey); give the years between waves in a separate column `gap`.", call. = FALSE)
  o <- order(fs$g, tm0)
  g0 <- fs$g[o]
  tm0 <- tm0[o]
  y0 <- y0[o]
  d0 <- d0[o, , drop = FALSE]
  Z0 <- fs$Z[o, , drop = FALSE]
  # the leading run of consecutive waves
  pos <- stats::ave(seq_along(g0), g0, FUN = seq_along)
  first_t <- tm0[!duplicated(g0)][match(g0, unique(g0))]
  keep <- (tm0 - first_t) == (pos - 1L)
  if (any(!keep)) {
    nd <- sum(!keep)
    msg(sprintf("Model C: %d row(s) after the first missing wave of an entity dropped ", nd),
        "(consecutive waves only).")
    notes <- c(notes, sprintf("%d row(s) after a missing wave dropped.", nd))
  }
  Ti0 <- tabulate(match(g0[keep], unique(g0[keep])))
  # entities with too few waves for the initial-condition approach
  if (initial == "wooldridge") {
    ent_T <- stats::ave(keep, g0, FUN = sum)
    one <- keep & ent_T == 1
    if (any(one)) {
      msg(sprintf("Model C: %d entit%s with one wave dropped (no modelled period under ",
                  sum(one), if (sum(one) == 1) "y" else "ies"), "initial = \"wooldridge\").")
      notes <- c(notes, sprintf("%d entities with one wave dropped.", sum(one)))
      keep <- keep & !one
    }
  }
  if (!any(keep)) stop("No entity has a modelled period.", call. = FALSE)
  # the outcome is checked before any entity is dropped
  .dyncop_check_y(y0[keep], margin)
  # An entity whose modelled sequence has a block of more than three periods
  # (a discrete run of four or more modelled periods) is dropped with a
  # message, as the gap rule of the data checks does, instead of refusing the
  # whole panel. When every entity has such a block the fit is refused. For
  # the Tobit margin the blocks depend on the outcomes (runs of censored
  # values), so dropping would select on y and bias the estimates; the Tobit
  # panel is refused.
  kk <- which(keep)
  if (margin != "gaussian" && length(kk)) {
    gk <- g0[kk]
    posk <- stats::ave(seq_along(kk), gk, FUN = seq_along)
    modk <- if (initial == "wooldridge") posk >= 2L else rep(TRUE, length(kk))
    contk <- if (margin == "tobit") y0[kk] > 0 else rep(FALSE, length(kk))
    rr <- split(seq_along(kk)[modk], factor(gk[modk], levels = unique(gk)))
    long <- vapply(rr, function(r)
      length(r) > 0L && !is.null(attr(.dyncop_entity_pieces(contk[r]), "too_long")), NA)
    if (any(long)) {
      bad <- names(long)[long]
      badrow <- as.character(gk) %in% bad
      bid <- unique(fs$ids[o][kk][badrow])
      if (margin == "tobit")
        stop("Model C computes blocks spanning at most three periods; entity ", bid[1L],
             " has a longer block (a run of censored values). For the ",
             "Tobit margin such entities are not dropped, because the blocks depend on the ",
             "outcomes and dropping them would bias the estimates. Fit the first four waves of ",
             "every entity (three under initial = \"heckman\") instead.", call. = FALSE)
      if (all(long))
        stop("Model C computes blocks spanning at most three periods; every entity ",
             "has a longer block (e.g. entity ", bid[1L], ").",
             call. = FALSE)
      msg(sprintf("Model C: %d entit%s with a block of more than three periods dropped ",
                  length(bid), if (length(bid) == 1L) "y" else "ies"),
          "(e.g. entity ", paste(utils::head(bid, 3L), collapse = ", "), ").")
      notes <- c(notes, sprintf(paste0("%d entities with a block of more than three periods ",
                                       "dropped."), length(bid)))
      keep[kk[badrow]] <- FALSE
    }
  }
  d <- d0[keep, , drop = FALSE]
  y <- y0[keep]
  tm <- tm0[keep]
  ids_raw <- fs$ids[o][keep]
  gid <- g0[keep]
  ue <- unique(gid)
  g <- match(gid, ue)
  N <- length(ue)
  Ti <- tabulate(g, N)
  ids <- ids_raw[!duplicated(g)]
  w <- stats::ave(seq_along(g), g, FUN = seq_along)
  .dyncop_check_y(y, margin)
  J <- NA_integer_
  # J_obs: the number of distinct categories observed. With
  # an empty category the ordered probit has J = max(y) thresholds less one,
  # but only the observed categories inform them: with two observed
  # categories the model is a probit (.dyncop_is_probit_like()).
  J_obs <- NA_integer_
  if (margin == "oprobit") {
    J <- as.integer(max(y))
    J_obs <- length(unique(y))
    if (J < 2L) stop("The ordered probit outcome needs at least two categories.", call. = FALSE)
    if (!all(seq_len(J) %in% y))
      notes <- c(notes, "Some ordered probit categories between 1 and J are not observed.")
  }
  Mi <- if (initial == "wooldridge") Ti - 1L else Ti
  mod <- if (initial == "wooldridge") w >= 2L else rep(TRUE, length(w))
  # regressors
  Z <- Z0[keep, , drop = FALSE]
  has_int <- "(Intercept)" %in% colnames(Z)
  if (margin == "oprobit" && has_int) Z <- Z[, colnames(Z) != "(Intercept)", drop = FALSE]
  if (!has_int && margin != "oprobit")
    stop("Model C needs an intercept in the formula.", call. = FALSE)
  nonint <- setdiff(colnames(Z), "(Intercept)")
  tinv <- if (length(nonint)) time_invariant(Z[, nonint, drop = FALSE], g, Ti) else logical(0)
  xv <- nonint[!tinv]
  hv <- nonint[tinv]
  X <- Z[, xv, drop = FALSE]
  gs <- .dyncop_gspec(margin, lag, J, paste(deparse(fs$formula[[2L]]), collapse = ""))
  G <- gs$f(y)
  dg <- ncol(G)
  first <- w == 1L
  idx_first <- which(first)[g]       # first row of the entity of each row
  # lag columns g(y_{i,t-1})
  Glag <- matrix(NA_real_, length(y), dg)
  Glag[w >= 2L, ] <- G[which(w >= 2L) - 1L, , drop = FALSE]
  # means of the time-varying regressors (Mundlak terms)
  mean_rows <- if (initial == "heckman" || ic_means == "all") rep(TRUE, length(y)) else w >= 2L
  Mn <- if (length(xv)) {
    S <- rowsum(X * mean_rows, g, reorder = TRUE)
    cnt <- as.vector(rowsum(as.numeric(mean_rows), g, reorder = TRUE))
    (S / cnt)[g, , drop = FALSE]
  } else matrix(0, length(y), 0L)
  if (length(xv)) colnames(Mn) <- paste0("mean.", xv)
  if (initial == "wooldridge" && ic_means == "all")
    notes <- c(notes, paste0("ic_means = \"all\": means over all waves without the ",
                             "initial-wave values; Rabe-Hesketh and Skrondal (2013) report ",
                             "that this version can be severely biased (replication only)."))
  X1 <- X[idx_first, , drop = FALSE]
  if (length(xv)) colnames(X1) <- paste0("init.", xv)
  # Ti terms (cre_ti)
  ti_all <- sort(unique(Ti))
  Ti_row <- Ti[g]
  ti_note <- cre_ti != "none" && length(ti_all) == 1L
  if (ti_note) notes <- c(notes, paste0("cre_ti = \"", cre_ti, "\" has no effect when every ",
                                        "entity has the same number of waves."))
  interact <- function(M) {
    if (cre_ti != "interact" || length(ti_all) < 2L || !ncol(M)) return(M)
    out <- do.call(cbind, lapply(colnames(M), function(v) {
      R <- vapply(ti_all, function(tv) M[, v] * (Ti_row == tv), numeric(nrow(M)))
      R <- matrix(R, nrow(M))
      colnames(R) <- paste0(v, ":Ti.", ti_all)
      R
    }))
    out
  }
  TIc <- if (cre_ti != "none" && length(ti_all) > 1L) {
    M <- vapply(ti_all[-1L], function(v) as.numeric(Ti_row == v), numeric(length(y)))
    M <- matrix(M, length(y))
    colnames(M) <- paste0("Ti.", ti_all[-1L])
    M
  } else matrix(0, length(y), 0L)
  rank_of <- function(M, int) qr(if (int) M else cbind(1, M), tol = 1e-7)$rank
  add_cols <- function(W, cand, rows, int, label) {
    need <- ncol(W) + if (int) 0L else 1L
    dropped <- character(0)
    for (j in seq_len(ncol(cand))) {
      M2 <- cbind(W, cand[, j])
      if (rank_of(M2[rows, , drop = FALSE], int) == need + 1L) {
        W <- M2
        colnames(W)[ncol(W)] <- colnames(cand)[j]
        need <- need + 1L
      } else dropped <- c(dropped, colnames(cand)[j])
    }
    if (length(dropped))
      notes <<- c(notes, paste0(label, ": collinear column(s) dropped: ",
                                paste(dropped, collapse = ", "), "."))
    W
  }
  later <- w >= 2L
  base_int <- margin != "oprobit"
  # ---- the index of the periods t >= 2 ----
  colnames(Glag) <- paste0("lag.", gs$names)
  W <- cbind(Z, Glag)
  if (initial == "wooldridge") {
    G1 <- G[idx_first, , drop = FALSE]
    colnames(G1) <- paste0("ic.", gs$names)
    W <- cbind(W, G1)
  }
  W[!later, ] <- 0
  rank_error <- NULL
  if (!isFALSE(check_rank)) {
    rk <- rank_of(W[later, , drop = FALSE], base_int)
    need <- ncol(W) + if (base_int) 0L else 1L
    if (rk < need) {
      zr <- rank_of(Z[later, , drop = FALSE], base_int)
      # a lag (or initial-condition) column that is zero
      # in every modelled period (an ordered outcome with a category that is
      # never observed as a lagged or initial value, e.g. the coding 1, 3) is
      # named as the cause, instead of the two-wave message.
      gl <- grep("^(lag|ic)[.]", colnames(W), value = TRUE)
      zc <- gl[vapply(gl, function(v) all(W[later, v] == 0), NA)]
      rank_error <- if (zr < ncol(Z) + if (base_int) 0L else 1L)
        "The regressors are collinear in the modelled periods." else if (length(zc))
        paste0("The column", if (length(zc) > 1L) "s", " ", paste(zc, collapse = ", "),
               if (length(zc) > 1L) " are" else " is", " zero in every modelled period: ",
               if (margin == "oprobit" && gs$lag == "default")
                 paste0("a category of the ordered outcome is never observed as a lagged ",
                        "(lag.) or initial (ic.) value. Use lag = \"linear\" or recode the ",
                        "outcome to consecutive categories.") else
                 "the lag function has no variation there.") else
        paste0("The lag columns are collinear with the regressors or with the ",
               "initial-condition columns: with two waves per entity only lambda + xi_1 ",
               "is identified; Model C needs entities with three or ",
               "more waves.")
      if (isTRUE(check_rank)) stop(rank_error, call. = FALSE)
    }
  }
  extra <- if (initial == "wooldridge") switch(ic_means,
    "modelled+initial" = cbind(interact(Mn), interact(X1)),
    modelled = interact(Mn), all = interact(Mn)) else interact(Mn)
  extra <- cbind(extra, TIc)
  extra[!later, ] <- 0
  W <- add_cols(W, extra, later, base_int, "Index of t >= 2")
  W[!later, ] <- 0
  # ---- heckman: the wave-1 index ----
  W1 <- NULL
  if (!is.null(presample) && initial != "heckman")
    stop("`presample` is used only with initial = \"heckman\" (the wave-1 index).", call. = FALSE)
  # The wave-1 index of the
  # ordered probit keeps its own constant `w1:(Intercept)` (the thresholds are
  # shared with the later waves, so the constant is identified and shifts
  # wave 1 against them).
  int1 <- TRUE
  if (initial == "heckman") {
    W1 <- if (margin == "oprobit") cbind(`(Intercept)` = 1, Z) else Z
    colnames(W1) <- if (margin == "oprobit") c("(Intercept)", colnames(Z)) else colnames(Z)
    if (!is.null(presample)) {
      pm <- tryCatch(stats::model.matrix(presample, stats::model.frame(presample, d,
                                                                         na.action = stats::na.pass)),
                     error = function(e) stop("`presample`: ", conditionMessage(e), call. = FALSE))
      pm <- pm[, colnames(pm) != "(Intercept)", drop = FALSE]
      if (anyNA(pm[first, ])) stop("`presample` has missing values in wave 1.", call. = FALSE)
      colnames(pm) <- paste0("pre.", colnames(pm))
      W1 <- cbind(W1, pm)
    }
    W1[!first, ] <- 0
    # A regressor that does not vary in wave 1 (the dummy of a later
    # period, a trend in a panel whose entities all start in the same wave)
    # or that is collinear there with the columns before it is spanned by the
    # wave-1 constant and those columns. It is left out of the wave-1 index,
    # with a note and a message; the index of the later waves keeps it. The
    # wave-1 index then spans the same space as the full wave-1 regressor
    # vector, so the model is unchanged (and the fit is not refused for
    # collinear regressors of the wave-1 index).
    if (!isFALSE(check_rank) && rank_of(W1[first, , drop = FALSE], int1) < ncol(W1)) {
      j0 <- match("(Intercept)", colnames(W1))
      K1 <- W1[, j0, drop = FALSE]
      dropped1 <- character(0)
      for (j in setdiff(seq_len(ncol(W1)), j0)) {
        M2 <- cbind(K1, W1[, j, drop = FALSE])
        if (rank_of(M2[first, , drop = FALSE], int1) == ncol(M2)) K1 <- M2 else
          dropped1 <- c(dropped1, colnames(W1)[j])
      }
      W1 <- K1
      txt <- paste0(paste(dropped1, collapse = ", "), if (length(dropped1) > 1L) " do" else
        " does", " not vary in wave 1 (or ", if (length(dropped1) > 1L) "are" else "is",
        " collinear there with the columns before): left out of the wave-1 index, where ",
        "the wave-1 constant and the other columns span ", if (length(dropped1) > 1L) "them"
        else "it", "; the index of the later waves keeps ", if (length(dropped1) > 1L) "them"
        else "it")
      msg("Model C, initial = \"heckman\": ", txt, ".")
      notes <- c(notes, paste0("Wave-1 index: ", txt, "."))
    }
    ex1 <- cbind(interact(Mn), TIc)
    ex1[!first, ] <- 0
    W1 <- add_cols(W1, ex1, first, int1, "Wave-1 index")
    W1[!first, ] <- 0
  }
  # restrict to the modelled rows
  rows <- which(mod)
  n <- length(rows)
  ent <- g[rows]
  start <- as.integer(c(0L, cumsum(tabulate(ent, N))))
  Wm <- W[rows, , drop = FALSE]
  sc <- apply(W[later, , drop = FALSE], 2L, stats::sd)
  sc[colnames(W) == "(Intercept)" | !is.finite(sc) | sc == 0] <- 1
  Wi <- sweep(Wm, 2L, sc, "/")
  W1m <- W1i <- NULL
  sc1 <- numeric(0)
  if (!is.null(W1)) {
    W1m <- W1[rows, , drop = FALSE]
    sc1 <- apply(W1[first, , drop = FALSE], 2L, stats::sd)
    sc1[colnames(W1) == "(Intercept)" | !is.finite(sc1) | sc1 == 0] <- 1
    W1i <- sweep(W1m, 2L, sc1, "/")
  }
  ym <- y[rows]
  wm <- w[rows]
  ylag <- ifelse(wm >= 2L, y[pmax(rows - 1L, 1L)], NA_real_)
  is_w1 <- initial == "heckman" & wm == 1L
  # pairs: modelled rows with a modelled predecessor
  pair <- if (initial == "wooldridge") wm >= 3L else wm >= 2L
  cont <- switch(margin, gaussian = rep(TRUE, n), tobit = ym > 0, rep(FALSE, n))
  pc <- .dyncop_pieces(cont, start, ids)
  # copula: family, links
  fam <- copula
  if (fam == "t" && !all(cont))
    stop("The t serial copula is available for all-continuous sequences only.",
         call. = FALSE)
  link_type <- "constant"
  Zc <- NULL
  gapv <- NULL
  tl_vars <- all.vars(theta_link)
  if (!is.null(gap)) {
    if (!is.character(gap) || length(gap) != 1L || !gap %in% names(fs$data))
      stop("`gap` must name a numeric column of `data` (years between waves).", call. = FALSE)
    gapv <- as.numeric(d[[gap]][rows])
    if (any(pair) && (anyNA(gapv[pair]) || any(gapv[pair] <= 0)))
      stop("The `gap` column must be positive for every modelled pair.", call. = FALSE)
  }
  if (gap_link == "power") {
    if (is.null(gapv)) stop("gap_link = \"power\" needs the `gap` column.", call. = FALSE)
    if (fam != "gaussian")
      stop("The gap-power link is available for the Gaussian serial copula only.", call. = FALSE)
    link_type <- "power"
  }
  if (!identical(deparse(theta_link[[length(theta_link)]]), "1")) {
    if (link_type == "power")
      stop("Give either a covariate link (`theta_link`) or the gap-power link, not both.",
           call. = FALSE)
    if (fam == "independence")
      stop("A covariate link needs a copula family other than independence.", call. = FALSE)
    mf <- stats::model.frame(theta_link, d[rows, , drop = FALSE], na.action = stats::na.pass)
    Zc <- stats::model.matrix(theta_link, mf)
    if (anyNA(Zc[pair, ])) stop("The copula link has missing values.", call. = FALSE)
    if (!"(Intercept)" %in% colnames(Zc))
      stop("`theta_link` must have an intercept.", call. = FALSE)
    link_type <- "covariate"
  }
  uses_gap <- link_type == "power" || (!is.null(gap) && gap %in% tl_vars)
  model <- list(
    margin = margin, J = J, J_obs = J_obs, initial = initial, ic_means = ic_means,
    cre_ti = cre_ti,
    lag = gs, family = fam, rotation = as.numeric(rotation), link_type = link_type,
    uses_gap = uses_gap, gas = isTRUE(gas), theta_link = theta_link, gap = gap,
    N = N, n = n, Ti = Ti, Mi = Mi, ids = ids, ent = ent, start = start,
    rows = rows, wave = wm, time = tm[rows], y = ym, ylag = ylag, cont = cont,
    pieces = pc$pieces, pstart = pc$pstart,
    W = Wi, Wraw = Wm, scale = sc, W1 = W1i, W1raw = W1m, scale1 = sc1, is_w1 = is_w1,
    pair = pair, Zc = Zc, gapv = gapv,
    lb_fixed = rep(1, n), data = d, ycol = paste(deparse(fs$formula[[2L]]), collapse = ""),
    data_rows = rows, w_all = w, g_all = g, Ti_all = Ti,
    xv = xv, hv = hv, notes = notes, rank_error = rank_error, nq = as.integer(nq), adaptive = isTRUE(adaptive),
    threads = threads, pivot_rule = "dense", n4 = sum(if (initial == "wooldridge") Mi >= 3L
                                                       else Mi >= 4L))
  model
}

# ---- parameter layout ----------------------------------------------------------------
# split_used: "full" or "total"; model$family is the family used.
.dyncop_layout <- function(model, split_used) {
  rows <- list()
  add <- function(name, type, block, natural = name, scale = 1) {
    rows[[length(rows) + 1L]] <<- data.frame(name = name, type = type, block = block,
                                             natural = natural, scale = scale,
                                             stringsAsFactors = FALSE)
  }
  mg <- model$margin
  total_ln <- split_used == "total" && mg %in% .dyncop_latent_normal
  for (j in seq_along(model$scale)) add(colnames(model$W)[j], "coef", "coef",
                                       scale = model$scale[j])
  if (mg %in% c("gaussian", "tobit"))
    add("log_sigma", "log_sigma", "anc", if (total_ln) "s" else "sigma")
  if (mg == "negbin") add("log_alpha", "log_alpha", "anc", "alpha")
  if (mg == "oprobit") {
    add("cut1", "cut1", "anc", "cut1")
    if (model$J > 2L) for (j in 2:(model$J - 1L))
      add(paste0("log_dcut", j), "log_dcut", "anc", paste0("cut", j))
  }
  if (!total_ln) add("log_sd_b", "log_sd_b", "re", "sd_b")
  if (model$initial == "heckman") {
    for (j in seq_along(model$scale1))
      add(paste0("w1:", colnames(model$W1)[j]), "w1coef", "w1", scale = model$scale1[j])
    add("w1:kappa", "kappa_h", "w1")
  }
  fam <- model$family
  if (total_ln) {
    add("cop:z_r1", "z_r1", "cop", "r1")
    if (model$n4 >= 1L) add("cop:z_r2", "z_r2", "cop", "r2")
  } else if (model$gas) {
    add("gas:omega", "gas_omega", "gas", "gas:omega")
    add("gas:A", "gas_A", "gas", "gas:A")
    add("gas:atanh_B", "gas_atanh_B", "gas", "gas:B")
  } else if (fam != "independence") {
    if (model$link_type == "covariate") {
      for (nm in colnames(model$Zc)) add(paste0("cop:", nm), "cop_link", "cop")
    } else if (model$link_type == "power") {
      add("cop:z_rho1", "z_rho1", "cop", "cop:rho1")
    } else {
      pn <- .mcop_cop_parname(fam)
      add(paste0("cop:", pn), pn, "cop", paste0("cop:", .mcop_cop_natname(fam)))
    }
    if (fam == "t") add("cop:log_nu_m2", "log_nu_m2", "cop", "cop:nu")
  }
  do.call(rbind, rows)
}

# Inverse link of the copula family and its derivative.
.dyncop_linkinv <- function(fam, x) {
  switch(fam, gaussian = , t = tanh(x), clayton = exp(x), gumbel = 1 + exp(x),
         frank = x, independence = 0 * x)
}
.dyncop_linkinv_d <- function(fam, x) {
  switch(fam, gaussian = , t = 1 - tanh(x)^2, clayton = exp(x), gumbel = exp(x),
         frank = 1 + 0 * x, independence = 0 * x)
}

# Link-scale value -> natural value, parameter by parameter.
.dyncop_natural <- function(par, layout) {
  par <- unname(par)
  nat <- numeric(length(par))
  for (j in seq_along(par)) {
    nat[j] <- switch(layout$type[j],
      coef = , w1coef = par[j] / layout$scale[j],
      kappa_h = .dyncop_kappa_nat(par[j]),
      theta = , cop_link = , gas_omega = , gas_A = , cut1 = par[j],
      log_sigma = , log_alpha = , log_sd_b = , log_theta = exp(par[j]),
      log_theta_m1 = 1 + exp(par[j]), log_nu_m2 = 2 + exp(par[j]),
      z_rho = , gas_atanh_B = , z_r1 = tanh(par[j]),
      z_rho1 = (1 + tanh(par[j])) / 2,
      z_r2 = {
        r1 <- tanh(par[layout$type == "z_r1"])
        r1^2 + (1 - r1^2) * stats::plogis(par[j])
      },
      log_dcut = nat[j - 1L] + exp(par[j]))
  }
  stats::setNames(nat, layout$natural)
}

# Natural value -> link scale (names of layout$natural or in layout order).
.dyncop_link <- function(nat, layout) {
  if (!is.null(names(nat))) {
    miss <- setdiff(layout$natural, names(nat))
    if (length(miss)) stop("Missing natural-scale values: ", paste(miss, collapse = ", "),
                           call. = FALSE)
    nat <- nat[layout$natural]
  }
  nat <- unname(nat)
  par <- numeric(length(nat))
  for (j in seq_along(nat)) {
    par[j] <- switch(layout$type[j],
      coef = , w1coef = nat[j] * layout$scale[j],
      kappa_h = .dyncop_kappa_link(nat[j]),
      theta = , cop_link = , gas_omega = , gas_A = , cut1 = nat[j],
      log_sigma = , log_alpha = , log_sd_b = , log_theta = log(nat[j]),
      log_theta_m1 = log(nat[j] - 1), log_nu_m2 = log(nat[j] - 2),
      z_rho = , gas_atanh_B = , z_r1 = atanh(nat[j]),
      z_rho1 = atanh(2 * nat[j] - 1),
      z_r2 = {
        r1 <- nat[layout$type == "z_r1"]
        stats::qlogis((nat[j] - r1^2) / (1 - r1^2))
      },
      log_dcut = log(nat[j] - nat[j - 1L]))
  }
  stats::setNames(par, layout$name)
}

# Unpack a link-scale vector into the quantities of the model.
.dyncop_unpack <- function(par, model, layout = model$layout) {
  par <- unname(par)
  ty <- layout$type
  get <- function(t) par[ty == t]
  out <- list(gamma = get("coef"), pi = get("w1coef"),
              kappa_h = if (any(ty == "kappa_h")) .dyncop_kappa_nat(get("kappa_h")) else 1,
              dkappa_h = if (any(ty == "kappa_h")) .dyncop_kappa_d(get("kappa_h")) else 1)
  out$sigma <- if (any(ty == "log_sigma")) exp(get("log_sigma")) else 1
  out$alpha <- if (any(ty == "log_alpha")) exp(get("log_alpha")) else NA_real_
  out$lanc <- if (any(ty == "log_sigma")) get("log_sigma") else
    if (any(ty == "log_alpha")) get("log_alpha") else 0
  if (model$margin == "oprobit") {
    cp <- par[ty %in% c("cut1", "log_dcut")]
    out$kappa <- cumsum(c(cp[1L], exp(cp[-1L])))
  } else out$kappa <- numeric(0)
  out$sd_b <- if (any(ty == "log_sd_b")) exp(get("log_sd_b")) else 0
  out$nu <- if (any(ty == "log_nu_m2")) 2 + exp(get("log_nu_m2")) else
    if (model$family == "t") 8 else 0
  out$cop <- par[layout$block == "cop" & ty != "log_nu_m2"]
  out$cop_type <- ty[layout$block == "cop" & ty != "log_nu_m2"]
  if (any(ty == "z_r1")) {
    out$r1 <- tanh(get("z_r1"))
    out$r2 <- if (any(ty == "z_r2")) out$r1^2 + (1 - out$r1^2) * stats::plogis(get("z_r2")) else
      NA_real_
  }
  if (model$gas) out$gas <- c(omega = get("gas_omega"), A = get("gas_A"),
                              B = tanh(get("gas_atanh_B")))
  out
}

# Natural copula parameter of every pair row (NA elsewhere) and its
# derivative with respect to each copula link parameter (n x q matrix).
.dyncop_theta_rows <- function(pp, model, deriv = FALSE) {
  n <- model$n
  th <- rep(0, n)
  D <- NULL
  pr <- model$pair
  fam <- model$family
  if (fam == "independence" || !any(pr) || !length(pp$cop))
    return(list(theta = th, D = matrix(0, n, length(pp$cop))))
  if (model$link_type == "covariate") {
    lp <- drop(model$Zc %*% pp$cop)
    th[pr] <- .dyncop_linkinv(fam, lp[pr])
    if (deriv) {
      D <- model$Zc * .dyncop_linkinv_d(fam, lp)
      D[!pr, ] <- 0
    }
  } else if (model$link_type == "power") {
    r1 <- (1 + tanh(pp$cop)) / 2
    gp <- model$gapv
    th[pr] <- r1^gp[pr]
    if (deriv) {
      D <- matrix(0, n, 1L)
      D[pr, 1L] <- gp[pr] * r1^(gp[pr] - 1) * (1 - tanh(pp$cop)^2) / 2
    }
  } else {
    th[pr] <- .dyncop_linkinv(switch(pp$cop_type, z_rho = "gaussian", log_theta = "clayton",
                                     log_theta_m1 = "gumbel", theta = "frank"), pp$cop)
    if (deriv) {
      D <- matrix(0, n, 1L)
      D[pr, 1L] <- switch(pp$cop_type, z_rho = 1 - tanh(pp$cop)^2, log_theta = exp(pp$cop),
                          log_theta_m1 = exp(pp$cop), theta = 1)
    }
  }
  list(theta = th, D = D)
}

# ---- the "total" map ----------------------------------------------------------------
# (r1, r2) -> (phi, rho) and the derivatives of (log phi, rho) in (z_r1, z_r2).
.dyncop_total_map <- function(z1, z2 = -Inf) {
  r1 <- tanh(z1)
  p <- stats::plogis(z2)
  r2 <- r1^2 + (1 - r1^2) * p
  den <- 1 - 2 * r1 + r2
  phi <- (1 - r1)^2 / den
  rho <- (r1 - r2) / (1 - r1)
  du_r1 <- -2 / (1 - r1) + 2 / den
  du_r2 <- -1 / den
  drho_r1 <- (1 - r2) / (1 - r1)^2
  drho_r2 <- -1 / (1 - r1)
  dr1_z1 <- 1 - r1^2
  dr2_z1 <- 2 * r1 * (1 - p) * dr1_z1
  dr2_z2 <- (1 - r1^2) * p * (1 - p)
  list(r1 = r1, r2 = r2, phi = phi, rho = rho,
       du = c(z1 = du_r1 * dr1_z1 + du_r2 * dr2_z1, z2 = du_r2 * dr2_z2),
       drho = c(z1 = drho_r1 * dr1_z1 + drho_r2 * dr2_z1, z2 = drho_r2 * dr2_z2))
}

# Closed-form map between (sigma_b^2, sigma^2, rho) and (s^2, r1, r2).
.dyncop_r12 <- function(sb2, sig2, rho) {
  s2 <- sb2 + sig2
  c(s2 = s2, r1 = (sb2 + sig2 * rho) / s2, r2 = (sb2 + sig2 * rho^2) / s2)
}
.dyncop_split_from_r <- function(r1, r2, s2 = 1) {
  phi <- (1 - r1)^2 / (1 - 2 * r1 + r2)
  c(sigma_b2 = (1 - phi) * s2, sigma2 = phi * s2, rho = (r1 - r2) / (1 - r1), phi = phi)
}
