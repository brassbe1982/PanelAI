# Boundary refits, the probe of the boundary and mirror runs (panel_dyncop(),
# and the step-1 boundary refit of Models B and D).
# Fixed values: a fit of panel_dyncop() with the lag coefficient and the serial
#   correlation in `fixed` ended at the boundary sd_b = 0 and was reported as
#   a regular maximum although the log-likelihood rises as sd_b leaves 0
#   (plm::LaborSupply, log hours: -191.99 reported, -85.40 the maximum).
#   (a) the boundary refit (sd_b = 0) is adopted only if the boundary is a
#   maximum (Models B, C and D); (b) a refit adopted when no run of the
#   multistart was regular says so; (c) the start values are computed given
#   the fixed values; (d) the help says which starts `seed` moves.
# Mirror run: a mirror run that fails is reported, and a second run is made in
#   two stages (plm::LaborSupply, log hours, 61 men set aside, "heckman":
#   2539.09 at lag 0.654 reported with one maximum, 2548.04 at lag -0.277
#   the maximum).
# Further cases: the mirror run is classified by what it established, the
# probe and the run made from it keep the user's fixed values,
# flags$mirror_failed survives a run 'interior', the reference of
# the probe under the two triggers, a pass that would repeat
# itself is not made, fit$step0.

ps_quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr,
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(value = v, warnings = w)
}
ps_ll <- function(p, m) sum(.dyncop_loglik(p, m, adapt = if (.dyncop_uses_adapt(m))
  .dyncop_adapt(p, m) else NULL))
ps_sim <- function(seed, sd_b = 0.8, initial = "wooldridge", N = 80, T = 5) {
  tr <- panel_dyncop_truth("gaussian", "gaussian", design = paste0(initial, "_exact"),
                           natural = list(sd_b = sd_b, rho = 0.3))
  panel_dyncop_sim(N = N, T = T, truth = tr, seed = seed)
}
ps_fit <- function(d, ..., control = list()) {
  ps_quiet(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", nq = 7,
                        control = c(list(quad_check = FALSE), control), ...))
}
# The starts of an earlier version led some runs to sd_b -> 0, where the score of
# log_sd_b vanishes; the mock puts the first start there (the coordinate
# `nm`), which is what such a run looks like whatever the BLAS.
ps_drift <- function(nm = "log_sd_b", value = -25) {
  orig <- .dyncop_starts
  function(...) {
    s <- orig(...)
    st <- s[[1L]]
    st[[nm]] <- value
    structure(list(st), tau_data = attr(s, "tau_data"))
  }
}
ps_labor <- function() {
  e <- new.env()
  utils::data("LaborSupply", package = "plm", envir = e)
  d <- e$LaborSupply[order(e$LaborSupply$id, e$LaborSupply$year), ]
  d$wave <- d$year - 1978L
  d$age2 <- d$age^2 / 100
  for (y in 1981:1988) d[[paste0("y", y)]] <- as.integer(d$year == y)
  d
}
ps_fm_hours <- stats::as.formula(paste("lnhr ~ lnwg + kids + disab + age2 +",
                                       paste0("y", 1981:1988, collapse = " + ")))

# ---- start values given the fixed values --------------------------------------------------

test_that("dyncop fixed values: the pooled start takes fixed coefficients as an offset", {
  d <- ps_sim(11, N = 60)
  mk <- function(margin, data) {
    fs <- panel_frame(y ~ x, data, "id", "time")
    m <- .dyncop_model(fs, margin, copula = "gaussian", nq = 7L, threads = 1L, quiet = TRUE)
    .dyncop_model0(.dyncop_prepare(m, "full"))
  }
  m0 <- mk("gaussian", d)
  lay <- m0$layout
  jc <- which(lay$type == "coef")
  k <- which(startsWith(lay$name[jc], "lag."))
  expect_length(k, 1L)
  p_free <- .dyncop_pooled(m0)
  # without fixed coefficients: the start of an earlier version, bit for bit
  expect_identical(.dyncop_pooled(m0, NULL), p_free)
  expect_identical(.dyncop_pooled(m0, c("log_sd_b" = -1)), p_free)
  ref_free <- stats::lm.fit(m0$W, m0$y)$coefficients
  expect_equal(unname(p_free[jc]), unname(ref_free), tolerance = 1e-12)
  # a fixed lag coefficient: the other coefficients are those of the
  # regression of y minus the fixed part on the other columns
  fx <- stats::setNames(-0.6 * lay$scale[jc[k]], lay$name[jc[k]])
  p_fix <- .dyncop_pooled(m0, fx)
  expect_identical(p_fix[[names(fx)]], fx[[1L]])
  off <- m0$W[, k] * fx[[1L]]
  ref <- stats::lm.fit(m0$W[, -k, drop = FALSE], m0$y - off)
  expect_equal(unname(p_fix[jc[-k]]), unname(ref$coefficients), tolerance = 1e-12)
  expect_gt(max(abs(p_fix[jc[-k]] - p_free[jc[-k]])), 1e-2)
  # ... and sigma and sd_b come from its residuals, not from the free ones
  s2 <- sum(ref$residuals^2) / (length(m0$y) - ncol(m0$W) + 1L)
  expect_equal(exp(2 * p_fix[["log_sigma"]]) + exp(2 * p_fix[["log_sd_b"]]), s2,
               tolerance = 0.06)   # (floors of 5% of s2 on either part)
  expect_false(isTRUE(all.equal(p_fix[["log_sigma"]], p_free[["log_sigma"]])))
  # two fixed coefficients, in any order
  fx2 <- c(stats::setNames(0.2, "x"), fx)
  p2 <- .dyncop_pooled(m0, fx2)
  jx <- match("x", lay$name[jc])
  ref2 <- stats::lm.fit(m0$W[, -c(k, jx), drop = FALSE],
                        m0$y - off - m0$W[, jx] * 0.2)$coefficients
  expect_equal(unname(p2[jc[-c(k, jx)]]), unname(ref2), tolerance = 1e-12)
  expect_identical(unname(p2[c("x", names(fx))]), unname(fx2))
  # probit: the pooled index is the internal one over sqrt(2); Poisson: 1
  dp <- panel_dyncop_sim(N = 80, T = 4, margin = "probit", seed = 4)
  mp <- mk("probit", dp)
  jp <- which(mp$layout$type == "coef")
  kp <- which(startsWith(mp$layout$name[jp], "lag."))[1L]
  fxp <- stats::setNames(0.4, mp$layout$name[jp[kp]])
  refp <- suppressWarnings(stats::glm.fit(mp$W[, -kp, drop = FALSE], mp$y,
                                          family = stats::binomial(link = "probit"),
                                          offset = mp$W[, kp] * 0.4 / sqrt(2)))$coefficients
  expect_equal(unname(.dyncop_pooled(mp, fxp)[jp[-kp]]), unname(refp) * sqrt(2),
               tolerance = 1e-10)
  dq <- panel_dyncop_sim(N = 80, T = 4, margin = "poisson", seed = 4)
  mq <- mk("poisson", dq)
  jq <- which(mq$layout$type == "coef")
  kq <- which(startsWith(mq$layout$name[jq], "lag."))[1L]
  fxq <- stats::setNames(0.1, mq$layout$name[jq[kq]])
  refq <- suppressWarnings(stats::glm.fit(mq$W[, -kq, drop = FALSE], mq$y,
                                          family = stats::poisson(),
                                          offset = mq$W[, kq] * 0.1))$coefficients
  pq <- .dyncop_pooled(mq, fxq)[jq[-kq]]
  ji <- names(pq) == "(Intercept)"
  expect_equal(unname(pq[!ji]), unname(refq[!ji]), tolerance = 1e-10)
  expect_equal(unname(pq[ji]), unname(refq[ji]) - 0.125, tolerance = 1e-10)
})

test_that("dyncop fixed values: plm::LaborSupply, 100 men, lag and rho fixed (fast reproducer)", {
  skip_on_cran()   # 1.5 s in CRAN mode
  skip_if_not_installed("plm")
  # an earlier version: log-likelihood -113.7271 at the boundary refit sd_b = 0,
  # "regular maximum: yes", flags$n_maxima 0 (the run of the start and the
  # refit, both at -113.73)
  d <- ps_labor()
  d <- d[d$id %in% unique(d$id)[1:100], ]
  q <- ps_quiet(panel_dyncop(lnhr ~ lnwg, d, id = "id", time = "wave", margin = "gaussian",
                             copula = "gaussian", n_starts = 1L, nq = 7L, seed = 1L,
                             fixed = c("lag.lnhr" = -0.15, "cop:z_rho" = 0.4264),
                             control = list(quad_check = FALSE, split_threshold = dc_thr100)))
  f <- q$value
  expect_true(f$regular)
  expect_equal(f$loglik, -90.1393, tolerance = 1e-5)
  expect_equal(exp(coef(f)[["log_sd_b"]]), 0.1604, tolerance = 1e-3)
  expect_gte(f$flags$n_maxima, 1L)
  expect_false(isTRUE(f$boundary$kept))
  expect_false(f$flags$boundary_only)
  expect_identical(unname(coef(f)[c("lag.lnhr", "cop:z_rho")]), c(-0.15, 0.4264))
  # step 0 converges from the pooled start that takes the fixed lag
  # coefficient as an offset
  expect_false(any(grepl("did not converge to a point better than the pooled start", f$notes)))
  expect_false(any(grepl("ended at sd_b = 0; the starts use its coefficients", f$notes,
                         fixed = TRUE)))
  skip_on_cran()
  # (a) alone: with the pooled start of an earlier version the run of the start ends
  # at sd_b -> 0 as it did, the refit is the point that was reported, it is
  # not a maximum, and the run from the probe ends at the maximum
  real <- .dyncop_pooled
  local({
    local_mocked_bindings(.dyncop_pooled = function(m0, fixed = NULL) real(m0))
    g <- ps_quiet(panel_dyncop(lnhr ~ lnwg, d, id = "id", time = "wave", margin = "gaussian",
                               copula = "gaussian", n_starts = 1L, nq = 7L, seed = 1L,
                               fixed = c("lag.lnhr" = -0.15, "cop:z_rho" = 0.4264),
                               control = list(quad_check = FALSE, split_threshold = dc_thr100)))$value
    expect_identical(g$runs$run, c("start1", "interior", "boundary"))
    expect_equal(g$runs$loglik, c(-113.7271, -90.1393, -113.7271), tolerance = 1e-5)
    expect_identical(g$runs$regular, c(FALSE, TRUE, TRUE))
    expect_identical(g$boundary$trigger, "estimate at the boundary")
    expect_identical(g$boundary$maximum, FALSE)
    expect_false(g$boundary$kept)
    expect_gt(g$boundary$slope, 100)
    expect_true(g$regular)
    expect_equal(g$loglik, f$loglik, tolerance = 1e-7)
    expect_equal(coef(g), coef(f), tolerance = 1e-5)
    expect_true(any(grepl("did not converge to a point better than the pooled start",
                          g$notes)))
  })
  # the point that was reported is not a maximum: the probe at the fit with
  # sd_b = 0 also fixed finds the log-likelihood rising
  fb <- ps_quiet(panel_dyncop(lnhr ~ lnwg, d, id = "id", time = "wave", margin = "gaussian",
                              copula = "gaussian", n_starts = 1L, nq = 7L,
                              fixed = c("lag.lnhr" = -0.15, "cop:z_rho" = 0.4264,
                                        "log_sd_b" = -Inf),
                              control = list(quad_check = FALSE, split_threshold = dc_thr100)))$value
  expect_equal(fb$loglik, -113.7271, tolerance = 1e-5)
  pr <- .dyncop_boundary_probe(fb$par_internal, fb$loglik, fb$dyn, "log_sd_b")
  expect_gt(pr$slope, 100)
  expect_gt(pr$gain, 10)
  expect_lte(pr$value, f$loglik + 1e-6)
})

test_that("dyncop fixed values: step 0 that ends at sd_b -> 0 under a fixed coefficient is made again there", {
  skip_on_cran()
  # (a panel without a random effect and with a negative serial correlation,
  # so that the model of step 0, which has no serial copula, has its maximum
  # at sd_b = 0)
  tr <- panel_dyncop_truth("gaussian", "gaussian", natural = list(sd_b = 1e-4, rho = -0.3))
  d <- panel_dyncop_sim(N = 80, T = 5, truth = tr, seed = 105)
  fx <- c("lag.y" = 0.3)
  f <- ps_fit(d, split = "full", n_starts = 1, fixed = fx,
              control = list(mirror_start = FALSE))$value
  expect_true(f$regular)
  expect_false(any(grepl("Step 0", f$notes, fixed = TRUE)))
  expect_false(f$step0$second)
  expect_true(f$step0$used)
  expect_identical(f$step0$end, f$step0$par)
  # step 0 made to end without convergence at sd_b -> 0, as it did on
  # plm::LaborSupply with the pooled start of an earlier version
  real <- .dyncop_run
  labels <- character(0)
  fail0 <- function(model, start, free, control, label = "", ...) {
    labels <<- c(labels, label)
    r <- real(model, start, free, control, label, ...)
    if (label == "step0") {
      r$code <- 1L
      r$par[["log_sd_b"]] <- -30
    }
    r
  }
  pooled <- NULL
  real_pooled <- .dyncop_pooled
  local({
    local_mocked_bindings(.dyncop_run = fail0, .dyncop_pooled = function(m0, fixed = NULL) {
      pooled <<- real_pooled(m0, fixed)
      pooled
    })
    g <- ps_fit(d, split = "full", n_starts = 1, fixed = fx,
                control = list(mirror_start = FALSE))$value
    expect_identical(labels[1:2], c("step0", "step0b"))
    expect_true(any(grepl("ended at sd_b = 0; the starts use its coefficients", g$notes,
                          fixed = TRUE)))
    expect_false(any(grepl("did not converge to a point better than the pooled start",
                           g$notes)))
    # the starts take the coefficients of the second step 0 and the sd_b of
    # the pooled start, not the 0 of that step 0
    expect_equal(g$step0$par[["log_sd_b"]], pooled[["log_sd_b"]], tolerance = 1e-12)
    expect_true(is.finite(g$step0$par[["log_sd_b"]]))
    # (with a Gaussian margin the step 0 at sd_b = 0 is least squares given
    # the offset: the coefficients of the pooled start, and all the residual
    # variance in sigma)
    expect_equal(g$step0$par[c("x", "mean.x")], pooled[c("x", "mean.x")], tolerance = 1e-6)
    expect_gt(g$step0$par[["log_sigma"]], pooled[["log_sigma"]] + 1e-3)
    expect_equal(g$step0$par[["lag.y"]], pooled[["lag.y"]], tolerance = 1e-12)
    # `loglik` is the value at the end point of the second step 0,
    # which is recorded next to the point the starts are built from
    expect_true(g$step0$second)
    expect_true(g$step0$used)
    expect_identical(g$step0$end[["log_sd_b"]], -Inf)
    nb <- names(g$step0$par) != "log_sd_b"
    expect_identical(g$step0$end[nb], g$step0$par[nb])
    expect_true(g$regular)
    expect_equal(g$loglik, f$loglik, tolerance = 1e-7)
  })
  # a second step 0 that is below the pooled start is not used: a panel with
  # a random effect, where sd_b = 0 costs more than the pooled start loses
  labels <- character(0)
  local({
    local_mocked_bindings(.dyncop_run = fail0)
    g <- ps_fit(ps_sim(11), split = "full", n_starts = 1, fixed = fx,
                control = list(mirror_start = FALSE))$value
    expect_identical(labels[1:2], c("step0", "step0b"))
    expect_false(g$step0$second)
    expect_false(g$step0$used)
    expect_false(any(grepl("ended at sd_b = 0; the starts use its coefficients", g$notes,
                           fixed = TRUE)))
    expect_true(any(grepl("did not converge to a point better than the pooled start",
                          g$notes)))
  })
  # a fit without a fixed coefficient of the index: step 0 is not made again
  # (the starts of an earlier version), whatever else is fixed
  for (fz in list(NULL, c("cop:z_rho" = 0.2), c("log_sigma" = 0))) {
    labels <- character(0)
    local({
      local_mocked_bindings(.dyncop_run = fail0)
      g <- ps_fit(d, split = "full", n_starts = 1, fixed = fz,
                  control = list(mirror_start = FALSE))$value
      expect_false("step0b" %in% labels)
      expect_true(any(grepl("did not converge to a point better than the pooled start",
                            g$notes)))
    })
  }
})

# ---- is the boundary a maximum? -----------------------------------------------------------

test_that("dyncop boundary probe: the probe that leaves the boundary point", {
  expect_identical(.dyncop_probe_ratios, c(0.02, 0.05, 0.1, 0.25, 0.5, 0.75))
  expect_identical(.dyncop_boundary_tol, 1e-2)
  # a point with sd_b = 0 where the data have a random effect
  fx <- dc_fix("gaussian", T = 5, N = 40, seed = 3, nq = 7L)
  m <- fx$m
  p0 <- fx$par$truth
  p0[["log_sigma"]] <- log(1.3)
  s0 <- 1.3
  p0[["log_sd_b"]] <- -Inf
  l0 <- ps_ll(p0, m)
  pr <- .dyncop_boundary_probe(p0, l0, m, "log_sd_b")
  expect_true(is.na(pr$kappa))
  expect_true(any(abs(pr$at - .dyncop_probe_ratios * s0) < 1e-12))
  expect_equal(exp(pr$par[["log_sd_b"]]), pr$at, tolerance = 1e-12)
  # the variance of b + e is kept on the line
  expect_equal(exp(2 * pr$par[["log_sigma"]]) + pr$at^2, s0^2, tolerance = 1e-12)
  expect_identical(pr$par[!names(pr$par) %in% c("log_sd_b", "log_sigma")],
                   p0[!names(p0) %in% c("log_sd_b", "log_sigma")])
  # value, gain and slope are those of the log-likelihood of the package
  expect_equal(pr$value, ps_ll(pr$par, m), tolerance = 1e-10)
  expect_equal(pr$gain, pr$value - l0, tolerance = 1e-12)
  line <- function(cj) {
    st <- p0
    st[["log_sd_b"]] <- log(cj * s0)
    st[["log_sigma"]] <- log(s0) + 0.5 * log1p(-cj^2)
    ps_ll(st, m)
  }
  vals <- vapply(.dyncop_probe_ratios, line, 0)
  expect_equal(pr$value, max(vals), tolerance = 1e-10)
  expect_equal(pr$slope, (vals[1L] - l0) / (0.02 * s0)^2, tolerance = 1e-8)
  expect_gt(pr$slope, 0)
  # the forward difference is the one-sided derivative in sd_b^2: a finer
  # step gives the same number
  expect_equal(pr$slope, (line(0.005) - l0) / (0.005 * s0)^2, tolerance = 0.05)
  # heckman: the loading takes the values of the starts, and the slope is
  # the largest of the four
  fh <- dc_fix("gaussian", T = 5, N = 40, seed = 3, nq = 7L, initial = "heckman")
  mh <- fh$m
  ph <- fh$par$truth
  ph[["log_sigma"]] <- log(1.3)
  sh <- 1.3
  ph[["log_sd_b"]] <- -Inf
  ph[["w1:kappa"]] <- .dyncop_kappa_link(1)
  lh <- ps_ll(ph, mh)
  prh <- .dyncop_boundary_probe(ph, lh, mh, "log_sd_b", heck_k = TRUE)
  expect_true(prh$kappa %in% c(1, 2, 0.5, -1))
  expect_equal(.dyncop_kappa_nat(prh$par[["w1:kappa"]]), prh$kappa, tolerance = 1e-12)
  expect_equal(prh$value, ps_ll(prh$par, mh), tolerance = 1e-10)
  sl <- vapply(c(1, 2, 0.5, -1), function(k) {
    st <- ph
    st[["log_sd_b"]] <- log(0.02 * sh)
    st[["log_sigma"]] <- log(sh) + 0.5 * log1p(-0.02^2)
    st[["w1:kappa"]] <- .dyncop_kappa_link(k)
    (ps_ll(st, mh) - lh) / (0.02 * sh)^2
  }, 0)
  expect_equal(prh$slope, max(sl), tolerance = 1e-8)
  expect_gt(max(sl) - min(sl), 1e-3)
  # without the flag the loading is left where it is
  pr1 <- .dyncop_boundary_probe(ph, lh, mh, "log_sd_b", heck_k = FALSE)
  expect_true(is.na(pr1$kappa))
  expect_identical(pr1$par[["w1:kappa"]], ph[["w1:kappa"]])
  expect_equal(pr1$slope, sl[1L], tolerance = 1e-8)
  # split = "total": the share (r2 - r1^2) / (1 - r1^2) leaves 0
  ft <- dc_fix("gaussian", T = 5, N = 40, seed = 3, nq = 7L, split = "total")
  mt <- ft$m
  pt <- ft$par$truth
  pt[["cop:z_r2"]] <- -Inf
  lt <- ps_ll(pt, mt)
  prt <- .dyncop_boundary_probe(pt, lt, mt, "cop:z_r2")
  expect_true(prt$at %in% .dyncop_probe_shares)
  expect_equal(prt$par[["cop:z_r2"]], stats::qlogis(prt$at), tolerance = 1e-12)
  expect_identical(prt$par[names(prt$par) != "cop:z_r2"], pt[names(pt) != "cop:z_r2"])
  vt <- vapply(.dyncop_probe_shares, function(s) {
    st <- pt
    st[["cop:z_r2"]] <- stats::qlogis(s)
    ps_ll(st, mt)
  }, 0)
  expect_equal(prt$value, max(vt), tolerance = 1e-10)
  expect_equal(prt$slope, (vt[1L] - lt) / 1e-3, tolerance = 1e-8)
})

test_that("dyncop boundary probe: a run that stops at sd_b -> 0 where the boundary is no maximum", {
  skip_on_cran()   # 1.1 s in CRAN mode
  d <- ps_sim(11)
  q <- NULL
  local({
    local_mocked_bindings(.dyncop_starts = ps_drift())
    q <<- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))
  })
  f <- q$value
  # an earlier version adopted the refit: "regular maximum: yes" at -481.75
  expect_identical(f$runs$run, c("start1", "interior", "boundary"))
  expect_false(f$runs$regular[1L])
  expect_match(f$runs$boundary[1L], "sd_b/s outside", fixed = TRUE)
  b <- f$boundary
  expect_identical(b$trigger, "estimate at the boundary")
  expect_true(b$regular)
  expect_false(b$kept)
  expect_identical(b$maximum, FALSE)
  expect_identical(b$passes, 1L)
  expect_gt(b$slope, 0)
  expect_gt(b$probe$gain, .dyncop_boundary_tol)
  expect_equal(b$probe$loglik, b$loglik + b$probe$gain, tolerance = 1e-12)
  expect_identical(unname(b$coefficients[["log_sd_b"]]), -Inf)
  # the record is that of the probe at the refit
  pr <- .dyncop_boundary_probe(b$coefficients * f$scale, b$loglik, f$dyn, "log_sd_b")
  expect_equal(pr$slope, b$slope, tolerance = 1e-10)
  expect_equal(pr$at, b$probe$at, tolerance = 1e-12)
  # the fit is the interior maximum
  expect_true(f$regular)
  expect_true(all(f$free))
  expect_gt(f$loglik, b$loglik + 1)
  expect_gt(exp(coef(f)[["log_sd_b"]]), 0.3)
  expect_identical(f$flags$n_maxima, 1L)
  expect_identical(f$maxima$run, "interior")
  expect_false(f$flags$boundary_only)
  expect_false(f$flags$no_regular)
  expect_true(any(grepl("is not a maximum: the log-likelihood rises as sd_b leaves", f$notes,
                        fixed = TRUE)))
  expect_true(any(grepl("(run interior)", f$notes, fixed = TRUE)))
  expect_false(any(grepl("fixed at the boundary", q$warnings, fixed = TRUE)))
  out <- utils::capture.output(print(f))
  expect_true(any(grepl("regular maximum: yes$", out)))
  expect_true(any(grepl("^Boundary: the refit sd_b = 0 .* is not a maximum .* was not adopted",
                        out)))
  expect_false(any(grepl("^Boundary: log_sd_b fixed", out)))
  # ... the one of the unmocked starts
  skip_on_cran()
  plain <- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))$value
  expect_true(plain$regular)
  expect_null(plain$boundary)
  expect_equal(f$loglik, plain$loglik, tolerance = 1e-7)
  expect_equal(coef(f), coef(plain), tolerance = 1e-4)
})

test_that("dyncop boundary probe: the same under 'heckman' and under split = 'total'", {
  skip_on_cran()
  dh <- ps_sim(11, initial = "heckman")
  plain <- ps_fit(dh, initial = "heckman", split = "full",
                  control = list(mirror_start = FALSE))$value
  local({
    local_mocked_bindings(.dyncop_starts = ps_drift())
    f <- ps_fit(dh, initial = "heckman", split = "full",
                control = list(mirror_start = FALSE))$value
    expect_identical(f$runs$run, c("start1", "interior", "boundary"))
    expect_identical(f$boundary$maximum, FALSE)
    expect_true(f$boundary$kappa_fixed)
    expect_true(f$boundary$probe$kappa %in% c(1, 2, 0.5, -1))
    expect_true(f$regular)
    expect_true(f$free[["w1:kappa"]])
    expect_equal(f$loglik, plain$loglik, tolerance = 1e-6)
  })
  dt <- ps_sim(11)
  plain_t <- ps_fit(dt, split = "total", n_starts = 1,
                    control = list(mirror_start = FALSE))$value
  local({
    local_mocked_bindings(.dyncop_starts = ps_drift("cop:z_r2", -30))
    f <- ps_fit(dt, split = "total", n_starts = 1, control = list(mirror_start = FALSE))$value
    expect_identical(f$runs$run, c("start1", "interior", "boundary"))
    expect_identical(f$boundary$name, "cop:z_r2")
    expect_identical(f$boundary$maximum, FALSE)
    expect_true(f$boundary$probe$at %in% .dyncop_probe_shares)
    expect_true(f$regular)
    expect_equal(f$loglik, plain_t$loglik, tolerance = 1e-6)
    expect_true(any(grepl("^Boundary: the refit r2 = r1\\^2 .* rises as r2 leaves",
                          utils::capture.output(print(f)))))
  })
})

test_that("dyncop boundary probe: a boundary that is a maximum is adopted, and says what it is", {
  skip_on_cran()   # 1.4 s in CRAN mode
  # true sd_b = 0: the start ends at sd_b -> 0 and the log-likelihood falls
  # as sd_b leaves 0 (the same fit as with an earlier version, -415.5615)
  d <- ps_sim(105, sd_b = 1e-4)
  q <- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))
  f <- q$value
  b <- f$boundary
  expect_identical(b$trigger, "estimate at the boundary")
  expect_true(b$kept)
  expect_identical(b$maximum, TRUE)
  expect_lt(b$slope, 0)
  expect_lt(b$probe$gain, .dyncop_boundary_tol)
  expect_identical(b$passes, 1L)
  expect_identical(f$runs$run, c("start1", "boundary"))
  expect_true(f$regular)
  expect_equal(f$loglik, -415.5615, tolerance = 1e-6)
  # a fit without `fixed` takes the starts of an earlier version: step 0 is not made
  # again at sd_b = 0
  expect_false(any(grepl("ended at sd_b = 0; the starts use its coefficients", f$notes,
                         fixed = TRUE)))
  expect_identical(unname(coef(f)[["log_sd_b"]]), -Inf)
  expect_false(f$free[["log_sd_b"]])
  # (b): regular in the coordinates left free, and no run of the multistart was
  expect_identical(f$flags$n_maxima, 0L)
  expect_true(f$flags$boundary_only)
  expect_false(f$flags$no_regular)
  expect_true(any(grepl("fixed at the boundary (sd_b = 0", q$warnings, fixed = TRUE)))
  out <- utils::capture.output(print(f))
  expect_true(any(grepl(paste0("regular maximum: yes (the boundary refit; no run of the ",
                               "multistart was regular)"), out, fixed = TRUE)))
  expect_true(any(grepl("^Boundary: log_sd_b fixed", out)))
  expect_false(any(grepl("is not a maximum", out, fixed = TRUE)))
  # a regular interior fit says nothing of the kind
  skip_on_cran()
  g <- ps_fit(ps_sim(11), split = "full", n_starts = 1,
              control = list(mirror_start = FALSE))$value
  expect_false(g$flags$boundary_only)
  expect_true(any(grepl("regular maximum: yes$", utils::capture.output(print(g)))))
})

test_that("dyncop boundary probe: three passes at most; a boundary that stays no maximum is not adopted", {
  skip_on_cran()
  d <- ps_sim(11)
  # every run made from the probe drifts back to sd_b -> 0 and is selected
  # (its log-likelihood is raised, so that each pass has a new selected run)
  real <- .dyncop_boundary_probe
  real_run <- .dyncop_run
  local_mocked_bindings(
    .dyncop_starts = ps_drift(),
    .dyncop_boundary_probe = function(par, loglik0, model, bnm, heck_k = FALSE, free = NULL) {
      pr <- real(par, loglik0, model, bnm, heck_k, free)
      pr$par <- par
      pr$par[["log_sd_b"]] <- -25
      pr
    })
  q <- NULL
  local({
    local_mocked_bindings(.dyncop_run = function(model, start, free, control, label = "", ...) {
      r <- real_run(model, start, free, control, label, ...)
      if (startsWith(label, "interior")) r$loglik <- r$loglik + nchar(label) / 1000
      r
    })
    q <<- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))
  })
  f <- q$value
  expect_identical(f$runs$run, c("start1", "interior", "interior2", "boundary", "boundary2",
                                 "boundary3"))
  expect_identical(f$boundary$passes, 3L)
  expect_false(f$boundary$kept)
  expect_identical(f$boundary$maximum, FALSE)
  expect_false(f$regular)
  expect_true(f$flags$no_regular)
  expect_false(f$flags$boundary_only)
  expect_true(all(f$free))
  expect_true(any(grepl("is not a maximum", q$warnings, fixed = TRUE) &
                    grepl("it is not adopted, and the runs made from the points above it",
                          q$warnings, fixed = TRUE)))
  expect_true(any(grepl("no regular maximum found", q$warnings, fixed = TRUE)))
  expect_true(any(grepl("regular maximum: NO$", utils::capture.output(print(f)))))
  expect_true(all(is.na(vcov(f))))
  # a run from the probe that does not change the selection: the
  # next pass would make the same refit, the same probe and the same run, and
  # is not made
  local({
    local_mocked_bindings(.dyncop_run = function(model, start, free, control, label = "", ...) {
      r <- real_run(model, start, free, control, label, ...)
      if (startsWith(label, "interior")) {
        r$code <- 1L
        r$loglik <- r$loglik - 1000
      }
      r
    })
    q <<- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))
  })
  f <- q$value
  expect_identical(f$runs$run, c("start1", "interior", "boundary"))
  expect_identical(f$boundary$passes, 1L)
  expect_identical(f$boundary$maximum, FALSE)
  expect_false(f$boundary$kept)
  expect_false(f$regular)
  expect_true(f$flags$no_regular)
  expect_identical(sum(grepl("is not a maximum", q$warnings, fixed = TRUE) &
                         grepl("the run made from the best point found above it (run interior)",
                               q$warnings, fixed = TRUE)), 1L)
  expect_false(any(grepl("(run interior)", f$notes, fixed = TRUE)))
})

test_that("dyncop boundary probe: the tolerance of the probe", {
  skip_on_cran()
  # a boundary that is a maximum (true sd_b = 0); the probe is made to report
  # a point above the refit by less, and by more, than the tolerance
  d <- ps_sim(105, sd_b = 1e-4)
  real <- .dyncop_boundary_probe
  above <- function(by) function(par, loglik0, model, bnm, heck_k = FALSE, free = NULL) {
    pr <- real(par, loglik0, model, bnm, heck_k, free)
    pr$value <- loglik0 + by
    pr$gain <- by
    pr
  }
  local({
    local_mocked_bindings(.dyncop_boundary_probe = above(0.5 * .dyncop_boundary_tol))
    f <- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))$value
    expect_true(f$boundary$kept)
    expect_identical(f$boundary$maximum, TRUE)
    expect_equal(f$boundary$probe$gain, 0.5 * .dyncop_boundary_tol)
    expect_identical(f$runs$run, c("start1", "boundary"))
    expect_equal(f$loglik, -415.5615, tolerance = 1e-6)
  })
  local({
    local_mocked_bindings(.dyncop_boundary_probe = above(2 * .dyncop_boundary_tol))
    f <- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))$value
    expect_false(f$boundary$kept)
    expect_identical(f$boundary$maximum, FALSE)
    expect_true("interior" %in% f$runs$run)
  })
})

test_that("dyncop fixed values: a fit with the lag coefficient and rho fixed at a maximum returns it", {
  skip_on_cran()   # the reproducer on plm::LaborSupply is the CRAN test of (c)
  d <- ps_sim(11)
  f0 <- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))$value
  fx <- coef(f0)[c("lag.y", "cop:z_rho")]
  f1 <- ps_fit(d, split = "full", n_starts = 2, fixed = fx)$value
  expect_true(f1$regular)
  expect_equal(f1$loglik, f0$loglik, tolerance = 1e-8)
  expect_equal(coef(f1), coef(f0), tolerance = 1e-5)
  expect_identical(f1$mirror$outcome, "no mirror point")
  expect_false(f1$mirror$attempted)
  # step 0 with the fixed values ends at sd_b -> 0: it is made again there
  # and its coefficients are used (the pooled start of an earlier version otherwise)
  fx2 <- c("lag.y" = -0.4, "cop:z_rho" = 1.2)
  f2 <- ps_fit(d, split = "full", n_starts = 2, fixed = fx2)$value
  expect_true(f2$regular)
  expect_identical(unname(coef(f2)[names(fx2)]), unname(fx2))
  expect_lt(f2$loglik, f0$loglik)
  if (any(grepl("ended at sd_b = 0; the starts use its coefficients", f2$notes, fixed = TRUE)))
    expect_false(any(grepl("did not converge to a point better than the pooled start",
                           f2$notes, fixed = TRUE)))
})

# ---- the outcome of the mirror run --------------------------------------------------------

test_that("dyncop mirror run: the record of the mirror run", {
  fx <- dc_fix("gaussian", T = 5, N = 30, seed = 3, nq = 7L)
  m <- fx$m
  free <- stats::setNames(rep(TRUE, nrow(m$layout)), m$layout$name)
  p <- fx$par$truth
  jl <- match("lag.y", m$layout$name)
  run <- function(par, ll, regular = TRUE, label = "r", why = "R1: no convergence")
    list(par = par, loglik = ll, label = label,
         reg = list(regular = regular, R1 = regular, R2 = regular,
                    boundary = if (regular) "" else why))
  # a run that converged to a point irregular only through log_sd_b (R3c)
  flat <- function(par, ll, label) {
    r <- run(par, ll, FALSE, label, "R3c: link-scale SE > 1 (log_sd_b)")
    r$reg[c("R1", "R2", "R3a", "R3b", "R4", "R4e", "R4z", "R4kap")] <- TRUE
    r$reg$R3c <- FALSE
    r$reg$r3c_fail <- "log_sd_b"
    r
  }
  p2 <- p
  p2[c("lag.y", "cop:z_rho")] <- p[c("lag.y", "cop:z_rho")] + 0.5
  base <- run(p, -100, label = "start2")
  # failed: no regular run from the mirror point
  r <- .dyncop_mirror_record(base, list(run(p2, -400, FALSE, "mirror"),
                                        run(p2, -300, FALSE, "mirror2", "R2a: score not small")),
                             m, free)
  expect_true(r$attempted)
  expect_true(r$failed)
  expect_identical(r$outcome, "failed")
  expect_identical(r$runs$run, c("mirror", "mirror2"))
  expect_identical(r$runs$regular, c(FALSE, FALSE))
  expect_identical(r$runs$at_boundary, c(FALSE, FALSE))
  expect_identical(r$runs$class, c("failed", "failed"))
  expect_identical(r$runs$same_as, c("", ""))
  expect_identical(r$runs$reason, c("R1: no convergence", "R2a: score not small"))
  expect_equal(r$runs$loglik, c(-400, -300))
  expect_equal(r$runs$lag, rep(p2[[jl]] / m$layout$scale[jl], 2))
  expect_identical(r$from[["run"]], "start2")
  # the second run reaches a maximum: not failed
  r <- .dyncop_mirror_record(base, list(run(p2, -400, FALSE, "mirror"),
                                        run(p2, -90, TRUE, "mirror2")), m, free)
  expect_false(r$failed)
  expect_identical(r$outcome, "another maximum, higher")
  expect_identical(r$runs$reason, c("R1: no convergence", ""))
  expect_identical(r$runs$class, c("failed", "regular"))
  expect_identical(.dyncop_mirror_record(base, list(run(p2, -110, TRUE, "mirror")), m,
                                         free)$outcome, "another maximum, lower")
  # the same maximum: the same log-likelihood, or the same point
  expect_identical(.dyncop_mirror_record(base, list(run(p2, -100 - 5e-4, TRUE, "mirror")), m,
                                         free)$outcome, "same maximum")
  p3 <- p
  p3[["lag.y"]] <- p[["lag.y"]] + 5e-3
  expect_identical(.dyncop_mirror_record(base, list(run(p3, -100.5, TRUE, "mirror")), m,
                                         free)$outcome, "same maximum")
  # of two regular mirror runs the higher one is read
  expect_identical(.dyncop_mirror_record(base, list(run(p2, -110, TRUE, "mirror"),
                                                    run(p2, -90, TRUE, "mirror2")), m,
                                         free)$outcome, "another maximum, higher")
  # the starts had no regular run
  r <- .dyncop_mirror_record(run(p, -100, FALSE, "start1"), list(run(p, -100, TRUE, "mirror")),
                             m, free)
  expect_identical(r$outcome, "regular maximum (the starts had none)")
  expect_false(r$failed)
  # a mirror run that ends at the boundary of the random effect
  # counts only where the boundary rule acts on it: when it is the selected
  # run, or when the selected run is at the boundary at its log-likelihood
  rb <- run(p2, -120, FALSE, "mirror", "sd_b/s outside [0.02, 1000]")
  rb$reg$R4e_low <- TRUE
  expect_true(.dyncop_mirror_at_boundary(rb))
  r <- .dyncop_mirror_record(base, list(rb), m, free)
  expect_true(r$failed)
  expect_identical(r$outcome, "failed")
  expect_identical(r$runs$at_boundary, TRUE)
  expect_identical(r$runs$class, "failed")
  # ... while a regular run is selected: failed
  r <- .dyncop_mirror_record(base, list(rb), m, free, list(base), base, "log_sd_b")
  expect_true(r$failed)
  # ... selected itself: the boundary rule acts on it
  r <- .dyncop_mirror_record(base, list(rb), m, free, list(base), rb, "log_sd_b")
  expect_false(r$failed)
  expect_identical(r$outcome, "ended at the boundary of the random effect")
  expect_identical(r$runs$class, "boundary")
  expect_identical(r$runs$same_as, "")
  # ... but not when the boundary coordinate is not free (no boundary rule)
  expect_true(.dyncop_mirror_record(base, list(rb), m, free, list(base), rb, NULL)$failed)
  # ... the selected run is another run at the boundary: the same
  # log-likelihood (within 1e-3) or not
  sb <- run(p, -120 + 5e-4, FALSE, "start1", "sd_b/s outside [0.02, 1000]")
  sb$reg$R4e_low <- TRUE
  r <- .dyncop_mirror_record(sb, list(rb), m, free, list(sb), sb, "log_sd_b")
  expect_false(r$failed)
  expect_identical(r$runs$class, "boundary")
  expect_identical(r$runs$same_as, "start1")
  sb$loglik <- -119
  expect_true(.dyncop_mirror_record(sb, list(rb), m, free, list(sb), sb, "log_sd_b")$failed)
  # a selected mirror run that is irregular only through the boundary
  # coordinate (second trigger of the boundary rule): the boundary rule acts on it
  rf <- flat(p2, -90, "mirror")
  r <- .dyncop_mirror_record(base, list(rf), m, free, list(base), rf, "log_sd_b")
  expect_identical(r$runs$class, "boundary")
  expect_false(r$failed)
  expect_true(.dyncop_boundary_trigger(rf$reg, "log_sd_b", FALSE))
  expect_false(.dyncop_boundary_trigger(rf$reg, "cop:z_r2", FALSE))
  expect_true(.dyncop_mirror_record(base, list(rf), m, free, list(base), base, "log_sd_b")$failed)
  # a selected mirror run that is irregular elsewhere: failed
  expect_true(.dyncop_mirror_record(base, list(run(p2, -90, FALSE, "mirror")), m, free,
                                    list(base), run(p2, -90, FALSE, "mirror"), "log_sd_b")$failed)
  rz <- run(p2, -120, FALSE, "mirror", "|z_r2| > 15")
  rz$reg$R4z_low <- TRUE
  expect_true(.dyncop_mirror_at_boundary(rz))
  expect_true(.dyncop_mirror_record(base, list(rz), m, free)$failed)
  expect_false(.dyncop_mirror_record(base, list(rz), m, free, list(base), rz, "cop:z_r2")$failed)
  expect_true(.dyncop_mirror_record(base, list(rz), m, free, list(base), rz, "log_sd_b")$failed)
  rb$loglik <- -Inf
  expect_true(.dyncop_mirror_record(base, list(rb), m, free, list(base), rb, "log_sd_b")$failed)
  expect_false(.dyncop_mirror_at_boundary(run(p2, -120, FALSE, "mirror")))
  # a mirror run that converges to a point that an earlier run had
  # found came back, whatever the regularity of that point (plm::EmplUK: the
  # starts and the run 'mirror2' at a point irregular only through log_sd_b)
  ib <- flat(p, -100, "start2")
  r <- .dyncop_mirror_record(ib, list(run(p2, -400, FALSE, "mirror"), flat(p, -100, "mirror2")),
                             m, free)
  expect_false(r$failed)
  expect_identical(r$outcome, "returned to a point of the starts")
  expect_identical(r$runs$class, c("failed", "returned"))
  expect_identical(r$runs$same_as, c("", "start2"))
  # ... the same log-likelihood (within 1e-3) or the same point (within 1e-2)
  expect_identical(.dyncop_mirror_record(ib, list(flat(p2, -100 - 5e-4, "mirror")), m,
                                         free)$runs$class, "returned")
  expect_identical(.dyncop_mirror_record(ib, list(flat(p3, -100.5, "mirror")), m,
                                         free)$runs$class, "returned")
  expect_true(.dyncop_mirror_record(ib, list(flat(p2, -100.5, "mirror")), m, free)$failed)
  expect_true(.dyncop_same_point(ib, flat(p3, -100.5, "x"), free))
  expect_false(.dyncop_same_point(ib, flat(p2, -Inf, "x"), free))
  # ... a run that did not converge is not a return, wherever it stopped
  nc <- flat(p, -100, "mirror")
  nc$reg$R1 <- FALSE
  expect_true(.dyncop_mirror_record(ib, list(nc), m, free)$failed)
  nc$reg$R1 <- TRUE
  nc$reg$R2 <- FALSE
  expect_true(.dyncop_mirror_record(ib, list(nc), m, free)$failed)
  # a run at the boundary of the random effect is never a return:
  # converged (R1 and R2) to the boundary point of a start that is not
  # selected, while a regular run is selected, it has failed (the score of
  # log_sd_b vanishes as sd_b -> 0 whatever the data)
  sb2 <- flat(p2, -300, "start2")
  sb2$reg$R4e <- FALSE
  sb2$reg$R4e_low <- TRUE
  mb <- flat(p2, -300, "mirror")
  mb$reg$R4e <- FALSE
  mb$reg$R4e_low <- TRUE
  r <- .dyncop_mirror_record(base, list(mb), m, free, list(base, sb2), base, "log_sd_b")
  expect_true(r$failed)
  expect_identical(r$runs$class, "failed")
  expect_identical(r$runs$same_as, "")
  # ... the same run away from the boundary is a return
  expect_identical(.dyncop_mirror_record(base, list(flat(p2, -300, "mirror")), m, free,
                                         list(base, sb2), base, "log_sd_b")$runs$class,
                   "returned")
  # ... and at the boundary it counts where the boundary rule acts on its
  # point: the selected run is that boundary point
  r <- .dyncop_mirror_record(sb2, list(mb), m, free, list(sb2), sb2, "log_sd_b")
  expect_identical(r$runs$class, "boundary")
  expect_identical(r$runs$same_as, "start2")
  mz <- flat(p2, -300, "mirror")
  mz$reg$R4z <- FALSE
  mz$reg$R4z_low <- TRUE
  expect_true(.dyncop_mirror_record(base, list(mz), m, free, list(base, sb2), base,
                                    "cop:z_r2")$failed)
  # ... a point of any run made before, not of the selected one only
  r <- .dyncop_mirror_record(base, list(flat(p2, -300, "mirror")), m, free,
                             list(base, flat(p2, -300, "start4")))
  expect_identical(r$runs$same_as, "start4")
  expect_false(r$failed)
  # ... a regular mirror run is read first
  r <- .dyncop_mirror_record(ib, list(flat(p, -100, "mirror"), run(p2, -90, TRUE, "mirror2")),
                             m, free)
  expect_identical(r$outcome, "regular maximum (the starts had none)")
  expect_identical(r$runs$class, c("returned", "regular"))
  # a regular run with a non-finite log-likelihood is no maximum
  expect_true(.dyncop_mirror_record(base, list(run(p2, -Inf, TRUE, "mirror")), m, free)$failed)
})

test_that("dyncop mirror run: a failed mirror run is reported; the second run in two stages", {
  skip_on_cran()   # 2.7 s in CRAN mode
  d <- ps_sim(11, N = 60)
  f0 <- ps_fit(d, split = "full", n_starts = 1)$value
  expect_true(f0$mirror$attempted)
  expect_false(f0$mirror$failed)
  expect_false(f0$flags$mirror_failed)
  expect_identical(f0$mirror$runs$run, "mirror")
  expect_identical(attr(f0$maxima, "mirror"), f0$mirror$outcome)
  expect_true(any(grepl("^Mirror run: ", utils::capture.output(print(f0)))))
  expect_identical(f0$runs$run, c("start1", "mirror"))
  real <- .dyncop_run
  spoil <- function(labels) function(model, start, free, control, label = "", ...) {
    r <- real(model, start, free, control, label, ...)
    if (label %in% labels) r$code <- 1L   # the optimiser did not converge
    r
  }
  # the first mirror run fails: the second one is made, with the lag
  # coefficient and rho first held at the mirror values
  held <- NULL
  second <- NULL
  local({
    local_mocked_bindings(.dyncop_run = function(model, start, free, control, label = "", ...) {
      r <- spoil("mirror")(model, start, free, control, label, ...)
      if (label == "mirror (held)") held <<- list(start = start, free = free, end = r$par)
      if (label == "mirror2") second <<- start
      r
    })
    q <- ps_fit(d, split = "full", n_starts = 1)
    f <- q$value
    expect_identical(f$runs$run, c("start1", "mirror", "mirror2"))
    expect_identical(f$mirror$runs$run, c("mirror", "mirror2"))
    expect_identical(f$mirror$runs$regular, c(FALSE, TRUE))
    expect_identical(f$mirror$runs$reason, c("R1: no convergence", ""))
    expect_false(f$mirror$failed)
    expect_false(f$flags$mirror_failed)
    expect_identical(f$mirror$outcome, f0$mirror$outcome)
    expect_equal(f$loglik, f0$loglik, tolerance = 1e-7)
    expect_false(any(grepl("mirror point", q$warnings, fixed = TRUE)))
    expect_false(any(grepl("FAILED", utils::capture.output(print(f)), fixed = TRUE)))
  })
  expect_false(is.null(held))
  expect_identical(names(held$free)[!held$free], c("lag.y", "cop:z_rho"))
  mp <- .dyncop_mirror_point(f0$runs_par[1L, ] * f0$scale, f0$dyn, f0$free)
  expect_equal(unname(held$start), unname(mp), tolerance = 1e-6)
  # ... and are released from the end point of that run
  expect_identical(unname(second), unname(held$end))
  expect_gt(max(abs(held$end - held$start)), 1e-3)
  # both fail: the fit says that the other basin was not explored
  local({
    local_mocked_bindings(.dyncop_run = spoil(c("mirror", "mirror2")))
    q <- ps_fit(d, split = "full", n_starts = 1)
    f <- q$value
    expect_true(f$mirror$failed)
    expect_true(f$flags$mirror_failed)
    expect_identical(f$mirror$outcome, "failed")
    expect_identical(attr(f$maxima, "mirror"), "failed")
    expect_identical(f$mirror$runs$regular, c(FALSE, FALSE))
    expect_identical(f$flags$n_maxima, 1L)
    expect_true(f$regular)
    expect_equal(f$loglik, f0$loglik, tolerance = 1e-7)
    expect_identical(sum(grepl("the basin of the opposite sign was not explored", q$warnings,
                               fixed = TRUE)), 1L)
    expect_true(any(grepl("flags$n_maxima does not exclude a second", q$warnings,
                          fixed = TRUE)))
    expect_true(any(grepl("^The runs from the mirror point .* did not end at a regular maximum",
                          f$notes)))
    expect_true(any(grepl("^Mirror run: FAILED", utils::capture.output(print(f)))))
    expect_true(any(grepl("^Mirror run: FAILED", utils::capture.output(print(summary(f))))))
  })
  # no mirror run: switched off, or a margin without a mirror point
  skip_on_cran()
  f1 <- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))$value
  expect_false(f1$mirror$attempted)
  expect_identical(f1$mirror$outcome, "switched off")
  expect_false(f1$flags$mirror_failed)
  expect_identical(attr(f1$maxima, "mirror"), "switched off")
  expect_false(any(grepl("^Mirror run", utils::capture.output(print(f1)))))
  dp <- panel_dyncop_sim(N = 80, T = 3, margin = "probit", seed = 4)
  fp <- ps_quiet(panel_dyncop(y ~ x, dp, id = "id", time = "time", margin = "probit",
                              n_starts = 1, control = list(quad_check = FALSE)))$value
  expect_false(fp$mirror$attempted)
  expect_identical(fp$mirror$outcome, "no mirror point")
  # a mirror run that ends at sd_b -> 0, as the start did (it converges to
  # the point of the start, with another log_sd_b): no second run and no
  # alarm; the boundary rule decides (a run at the boundary is never
  # 'returned')
  qb <- ps_fit(ps_sim(11, N = 40, T = 4), split = "full", n_starts = 1)
  fb <- qb$value
  expect_identical(fb$runs$run, c("start1", "mirror", "boundary"))
  expect_identical(fb$mirror$runs$at_boundary, TRUE)
  expect_identical(fb$mirror$runs$regular, FALSE)
  expect_identical(fb$mirror$runs$class, "boundary")
  expect_identical(fb$mirror$outcome, "ended at the boundary of the random effect")
  expect_false(fb$mirror$failed)
  expect_false(fb$flags$mirror_failed)
  expect_false(any(grepl("mirror point", qb$warnings, fixed = TRUE)))
  expect_true(fb$boundary$kept)
  expect_identical(fb$boundary$maximum, TRUE)
})

# ---- the boundary refit of step 1 in Models B and D ---------------------------------------

ps_drift_B <- function() {
  orig <- .mcop_margin_starts
  function(um, um0, control) {
    js <- which(um$layout$type == "log_sd_b")
    lapply(orig(um, um0, control), function(st) {
      st[js] <- -25
      st
    })
  }
}

test_that("Step-1 boundary probe: Model B, a step-1 run that stops at sd_b -> 0 where the boundary is no maximum", {
  d <- sim_panel(c("gaussian", "gaussian"), N = 100, T = 4, seed = 5)
  fitB <- function(mg = "gaussian") ps_quiet(
    panel_mcopula(y1 ~ x1 + x2, d, id = "id", time = "time", margins = mg,
                  n_starts = c(margin = 1), control = list(quad_check = FALSE)))
  q <- NULL
  local({
    local_mocked_bindings(.mcop_margin_starts = ps_drift_B())
    q <<- fitB()
  })
  f <- q$value
  # an earlier version adopted sd_b = 0 (first trigger, whatever the log-likelihood)
  expect_identical(f$runs$run, c("s1", "i1"))
  expect_identical(f$runs$regular, c(FALSE, TRUE))
  expect_length(f$re_boundary, 0L)
  tb <- f$re_boundary_test$y1
  expect_identical(tb$trigger, "sd_b/s < 0.02")
  expect_false(tb$accepted)
  expect_identical(tb$maximum, FALSE)
  expect_identical(tb$passes, 1L)
  expect_gt(tb$slope, 0)
  expect_gt(tb$probe_gain, .mcop_boundary_tol)
  expect_lt(tb$loglik_boundary, f$runs$loglik[2L] - 1)
  expect_true(f$regular)
  expect_true(f$free[["y1:log_sd_b"]])
  expect_gt(exp(coef(f)[["y1:log_sd_b"]]), 0.3)
  expect_false(any(grepl("at the boundary", q$warnings, fixed = TRUE)))
  # the fit of the unmocked starts is the one reached
  skip_on_cran()
  plain <- fitB()$value
  expect_true(plain$regular)
  expect_null(plain$re_boundary_test$y1)
  expect_equal(f$loglik, plain$loglik, tolerance = 1e-7)
  expect_equal(coef(f), coef(plain), tolerance = 1e-4)
})

test_that("Step-1 boundary probe: the probe of step 1 and its record", {
  expect_identical(.mcop_probe_ratios, c(0.02, 0.05, 0.1, 0.25, 0.5, 0.75))
  expect_identical(.mcop_boundary_tol, 1e-2)
  d <- sim_panel(c("gaussian", "probit"), N = 60, T = 4, seed = 5)
  for (k in 1:2) {
    mg <- c("gaussian", "probit")[k]
    um <- uni_model(d, k, mg)
    lay <- um$layout
    sdn <- lay$name[lay$type == "log_sd_b"]
    p0 <- stats::setNames(unname(attr(d, "truth")$link[lay$name]), lay$name)
    p0[[sdn]] <- -Inf
    if (mg == "gaussian") p0[[sub("sd_b", "sigma", sdn)]] <- log(1.3)
    ev <- function(p) .mcop_eval(p, um, .mcop_get_adapt(p, um), gradient = FALSE)$value
    l0 <- ev(p0)
    s0 <- if (mg == "gaussian") exp(p0[[sub("sd_b", "sigma", sdn)]]) else 1
    pr <- .mcop_boundary_probe(p0, l0, um, sdn)
    line <- function(cj) {
      st <- p0
      st[[sdn]] <- log(cj * s0)
      if (mg == "gaussian") st[[sub("sd_b", "sigma", sdn)]] <- log(s0) + 0.5 * log1p(-cj^2)
      ev(st)
    }
    vals <- vapply(.mcop_probe_ratios, line, 0)
    expect_equal(pr$value, max(vals), tolerance = 1e-10, label = mg)
    expect_equal(pr$at, .mcop_probe_ratios[which.max(vals)] * s0, tolerance = 1e-12)
    expect_equal(pr$gain, max(vals) - l0, tolerance = 1e-10)
    expect_equal(pr$slope, (vals[1L] - l0) / (0.02 * s0)^2, tolerance = 1e-8)
    expect_equal(ev(pr$par), pr$value, tolerance = 1e-10)
    expect_gt(pr$slope, 0)
  }
  # the check: a boundary run above every probe point is a maximum; one below
  # is not, and the restart adds a run and selects again
  um <- uni_model(d, 1, "gaussian")
  lay <- um$layout
  sdn <- lay$name[lay$type == "log_sd_b"]
  free <- stats::setNames(rep(TRUE, nrow(lay)), lay$name)
  p0 <- stats::setNames(unname(attr(d, "truth")$link[lay$name]), lay$name)
  p0[[sdn]] <- -Inf
  l0 <- .mcop_eval(p0, um, .mcop_get_adapt(p0, um), gradient = FALSE)$value
  pr <- .mcop_boundary_probe(p0, l0, um, sdn)
  ctl <- .mcop_control(list())
  regfun <- function(r, m, fr) .mcop_reg_of(r, m, fr, ctl)
  mk <- function(ll) list(par = p0, loglik = ll, label = "s1", free = free,
                          reg = list(regular = FALSE, boundary = "sd_b/s"))
  s <- list(run = mk(l0), runs = list(mk(l0)), free = free,
            sel = list(best = 1L, warnings = character(0), flags = list()))
  s1 <- list(run = mk(l0))
  test <- list(trigger = "sd_b/s < 0.02", accepted = TRUE)
  test2 <- list(trigger = "irregular through log_sd_b", accepted = TRUE)
  # second trigger: the reference is the higher of the selected run
  # and the refit; a selected run above the probe: a maximum
  sa <- s
  sa$run$loglik <- pr$value
  ck <- .mcop_boundary_check(sa, s1, test2, um, sdn, ctl, regfun, "IFM step 1, outcome 1", 1L)
  expect_false(ck$not_max)
  expect_true(ck$test$accepted)
  expect_identical(ck$test$maximum, TRUE)
  expect_equal(ck$test$probe_gain, pr$gain, tolerance = 1e-12)
  expect_gt(ck$test$probe_gain, .mcop_boundary_tol)   # (it rises along the line)
  expect_identical(ck$test$probe_reference, pr$value)
  expect_length(ck$s$runs, 1L)
  # first trigger: the reference is the refit alone, whatever the
  # log-likelihood of the selected run (it is at the boundary, and a value
  # above the refit there is not to be trusted)
  for (up in c(0, pr$gain, pr$gain + 50)) {
    sa$run$loglik <- l0 + up
    ck <- .mcop_boundary_check(sa, s1, test, um, sdn, ctl, regfun, "st", 3L, restart = FALSE)
    expect_true(ck$not_max)
    expect_identical(ck$test$maximum, FALSE)
    expect_identical(ck$test$probe_reference, l0)
  }
  # ... and a refit above the probe is a maximum under either trigger
  for (tt in list(test, test2)) {
    ck <- .mcop_boundary_check(s, list(run = mk(pr$value)), tt, um, sdn, ctl, regfun, "st", 1L)
    expect_false(ck$not_max)
    expect_identical(ck$test$maximum, TRUE)
  }
  # just inside and just outside the tolerance
  sa$run$loglik <- pr$value - 0.5 * .mcop_boundary_tol
  expect_false(.mcop_boundary_check(sa, s1, test2, um, sdn, ctl, regfun, "st", 1L,
                                    restart = FALSE)$not_max)
  sa$run$loglik <- pr$value - 2 * .mcop_boundary_tol
  ck <- .mcop_boundary_check(sa, s1, test2, um, sdn, ctl, regfun, "IFM step 1, outcome 1", 3L,
                             restart = FALSE)
  expect_true(ck$not_max)
  expect_false(ck$test$accepted)
  expect_identical(ck$test$maximum, FALSE)
  expect_identical(ck$test$passes, 3L)
  expect_equal(ck$test$loglik_boundary, l0)
  expect_length(ck$s$runs, 1L)
  expect_match(ck$s$sel$warnings, "IFM step 1, outcome 1: the boundary refit sd_b = 0 is not a",
               fixed = TRUE)
  expect_match(ck$s$sel$warnings, ") and is not adopted; the runs made from", fixed = TRUE)
  # with the restart: one more run, from the best point of the probe
  ck <- .mcop_boundary_check(s, s1, test, um, sdn, ctl, regfun, "IFM step 1, outcome 1", 2L)
  expect_true(ck$not_max)
  expect_length(ck$s$runs, 2L)
  expect_identical(ck$s$runs[[2L]]$label, "i2")
  expect_true(ck$s$runs[[2L]]$reg$regular)
  expect_gte(ck$s$runs[[2L]]$loglik, pr$value)
  expect_identical(ck$s$sel$best, 2L)
  expect_identical(ck$s$run$label, "i2")
  expect_length(ck$s$sel$warnings, 0L)
  expect_false(ck$stalled)
  # a restart that does not change the selection: the next pass would
  # repeat this one, and the rule stops with the warning of the last pass
  real_run <- .mcop_run
  local({
    local_mocked_bindings(.mcop_run = function(model, start, free, control, label = "") {
      r <- real_run(model, start, free, control, label)
      r$code <- 1L
      r$loglik <- r$loglik - 1000
      r
    })
    ck <- .mcop_boundary_check(s, s1, test, um, sdn, ctl, regfun, "IFM step 1, outcome 1", 1L)
    expect_true(ck$not_max)
    expect_true(ck$stalled)
    expect_length(ck$s$runs, 2L)
    expect_identical(ck$s$sel$best, 1L)
    expect_match(ck$s$sel$warnings, "the boundary refit sd_b = 0 is not a maximum",
                 fixed = TRUE, all = FALSE)
  })
  # the band of the boundary rule (first trigger): a restart that comes back to
  # sd_b/s < 0.02 at a log-likelihood not below the point it started from
  # confirms a maximum inside the band, and the refit is adopted
  back <- function(drop) function(model, start, free, control, label = "") {
    r <- real_run(model, start, free, control, label)
    r$par[[sdn]] <- r$par[[sub("sd_b", "sigma", sdn)]] + log(0.01)
    r$loglik <- pr$value + 0.5 - drop
    r
  }
  local({
    local_mocked_bindings(.mcop_run = back(0))
    ck <- .mcop_boundary_check(s, s1, test, um, sdn, ctl, regfun, "IFM step 1, outcome 1", 1L)
    expect_false(ck$not_max)
    expect_true(ck$confirmed)
    expect_identical(ck$test$maximum, TRUE)
    expect_true(ck$test$accepted)
    expect_identical(ck$test$returned, "i1")
    expect_identical(ck$test$probe_reference, pr$value + 0.5)
    expect_length(ck$s$runs, 2L)
    expect_identical(ck$s$runs[[2L]]$label, "i1")
    # ... not under the second trigger, whose reference is the selected run
    ck <- .mcop_boundary_check(s, s1, test2, um, sdn, ctl, regfun, "IFM step 1, outcome 1", 1L)
    expect_true(ck$not_max)
    expect_null(ck$confirmed)
  })
  # ... nor a floored run, nor a run whose score is not small; a run
  # without optimiser convergence does
  for (v in 1:3) local({
    local_mocked_bindings(.mcop_run = function(model, start, free, control, label = "") {
      r <- back(0)(model, start, free, control, label)
      if (v == 1L) r$n_floor <- 3L
      if (v == 2L) r$grad <- r$grad + 1
      if (v == 3L) r$code <- 1L
      r
    })
    ck <- .mcop_boundary_check(s, s1, test, um, sdn, ctl, regfun, "IFM step 1, outcome 1", 1L)
    expect_identical(isTRUE(ck$confirmed), v == 3L)
    expect_identical(ck$not_max, v != 3L)
    if (v == 3L) expect_false(ck$s$runs[[2L]]$reg$R1)
  })
  local({
    # ... nor when the run ends below the point it started from
    local_mocked_bindings(.mcop_run = back(0.6))
    ck <- .mcop_boundary_check(s, s1, test, um, sdn, ctl, regfun, "IFM step 1, outcome 1", 1L)
    expect_true(ck$not_max)
    expect_null(ck$confirmed)
    expect_identical(ck$test$maximum, FALSE)
  })
  # a scale held fixed is not moved by the probe: sd_b leaves 0 alone
  fr <- free
  fr[[sub("sd_b", "sigma", sdn)]] <- FALSE
  prf <- .mcop_boundary_probe(p0, l0, um, sdn, fr)
  expect_identical(prf$par[names(p0) != sdn], p0[names(p0) != sdn])
  expect_true(any(abs(exp(prf$par[[sdn]]) - .mcop_probe_ratios * exp(p0[[sub("sd_b", "sigma", sdn)]]))
                  < 1e-12))
  expect_equal(prf$value, .mcop_eval(prf$par, um, .mcop_get_adapt(prf$par, um),
                                     gradient = FALSE)$value, tolerance = 1e-10)
  # (with every coordinate free, the line of constant variance as before)
  expect_identical(.mcop_boundary_probe(p0, l0, um, sdn, free), pr)
  # a refit without a finite log-likelihood is not probed
  ck <- .mcop_boundary_check(s, list(run = mk(-Inf)), test, um, sdn, ctl, regfun, "st", 1L)
  expect_false(ck$not_max)
  expect_null(ck$test$maximum)
})

test_that("Step-1 boundary probe: Model B, the probit margin; a boundary that is a maximum is adopted", {
  skip_on_cran()
  d <- sim_panel(c("probit", "gaussian"), N = 100, T = 4, seed = 5)
  fitB <- function(dd = d, mg = "probit") ps_quiet(
    panel_mcopula(y1 ~ x1 + x2, dd, id = "id", time = "time", margins = mg,
                  n_starts = c(margin = 1), control = list(quad_check = FALSE)))
  plain <- fitB()$value
  local({
    local_mocked_bindings(.mcop_margin_starts = ps_drift_B())
    f <- fitB()$value
    expect_identical(f$runs$run, c("s1", "i1"))
    expect_identical(f$re_boundary_test$y1$maximum, FALSE)
    expect_true(f$regular)
    expect_equal(f$loglik, plain$loglik, tolerance = 1e-6)
  })
  # true sd_b = 0: the refit is adopted and its record says that it is a maximum
  found <- FALSE
  for (s in 1:6) {
    d0 <- sim_panel(c("gaussian", "gaussian"), N = 100, T = 4, seed = 40 + s,
                    natural = c("y1:sd_b" = 1e-4))
    q <- fitB(d0, "gaussian")
    if (length(q$value$re_boundary)) {
      found <- TRUE
      tb <- q$value$re_boundary_test$y1
      expect_true(tb$accepted)
      expect_identical(tb$maximum, TRUE)
      expect_lte(tb$probe_gain, .mcop_boundary_tol)
      expect_true(q$value$regular)
      expect_true(any(grepl("at the boundary", q$warnings, fixed = TRUE)))
      break
    }
  }
  expect_true(found)
})

test_that("Step-1 boundary probe: Model D uses the same rule in its step 1", {
  skip_on_cran()   # the rule is the code of Model B, tested above in every mode
  d <- panel_cfcop_sim(N = 150, T = 3, margins = "gaussian", rho_x = 0.4, seed = 301)
  fitD <- function() ps_quiet(
    panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x", instruments = "q",
                margins = "gaussian", vcov = "naive", n_starts = c(margin = 1),
                control = list(diag_R = 0L, quad_check = FALSE)))
  local_mocked_bindings(.mcop_margin_starts = ps_drift_B())
  q <- fitD()
  f <- q$value
  expect_identical(f$runs$run, c("s1", "i1"))
  expect_identical(f$runs$regular, c(FALSE, TRUE))
  expect_length(f$re_boundary, 0L)
  tb <- f$re_boundary_test$y1
  expect_identical(tb$trigger, "sd_b/s < 0.02")
  expect_identical(tb$maximum, FALSE)
  expect_false(tb$accepted)
  expect_gt(tb$slope, 0)
  expect_true(f$regular)
  expect_true(f$free[["y1:log_sd_b"]])
  expect_gt(exp(coef(f)[["y1:log_sd_b"]]), 0.1)
})

test_that("Step-1 boundary probe: Model D, the fit of the unmocked starts is the one reached", {
  skip_on_cran()
  d <- panel_cfcop_sim(N = 150, T = 3, margins = "gaussian", rho_x = 0.4, seed = 301)
  fitD <- function() ps_quiet(
    panel_cfcop(y1 ~ x + z, d, id = "id", time = "time", endog = "x", instruments = "q",
                margins = "gaussian", vcov = "naive", n_starts = c(margin = 1),
                control = list(diag_R = 0L, quad_check = FALSE)))$value
  plain <- fitD()
  expect_null(plain$re_boundary_test$y1)
  local_mocked_bindings(.mcop_margin_starts = ps_drift_B())
  f <- fitD()
  expect_equal(f$loglik, plain$loglik, tolerance = 1e-6)
  expect_equal(coef(f), coef(plain), tolerance = 1e-4)
})

# ---- further cases of the mirror run and the probe ----------------------------------------

# A regularity record that is irregular only through log_sd_b (R3c), as on
# the flat ridge of a random effect that the data hardly see: applied to the
# runs with log_sd_b free that are regular (`force` FALSE), or to the first
# run whatever it is (`force` TRUE).
ps_flat_reg <- function(force = FALSE) {
  real <- .dyncop_regular
  n <- 0L
  function(par, S, H, model, free, R1 = TRUE, thr) {
    reg <- real(par, S, H, model, free, R1, thr)
    n <<- n + 1L
    if (!free[["log_sd_b"]] || (force && n > 1L) || (!force && !isTRUE(reg$regular)))
      return(reg)
    reg[c("R1", "R2", "R2a", "R2b", "R3a", "R3b", "R4", "R4e", "R4z", "R4kap", "R4all")] <- TRUE
    reg$R4e_low <- NULL
    reg$R3c <- FALSE
    reg$R3 <- FALSE
    reg$r3c_fail <- "log_sd_b"
    reg$regular <- FALSE
    reg$boundary <- "R3c: link-scale SE > 1 (log_sd_b)"
    reg
  }
}
ps_run_mock <- function(fun) {
  real <- .dyncop_run
  function(model, start, free, control, label = "", ...)
    fun(real(model, start, free, control, label, ...), label)
}

test_that("dyncop mirror run: a mirror run that returns to a point of the starts is not a failure", {
  skip_on_cran()   # 1.1 s in CRAN mode
  # the starts end at a point that is irregular only through log_sd_b, the
  # first mirror run does not converge and the second converges to the point
  # of the starts (plm::EmplUK, log employment, 'wooldridge': an earlier
  # version reported 'Mirror run: FAILED' and warned)
  d <- ps_sim(11, N = 60)
  q <- NULL
  local({
    local_mocked_bindings(.dyncop_regular = ps_flat_reg(),
                          .dyncop_run = ps_run_mock(function(r, label) {
                            if (label == "mirror") {
                              r$code <- 1L
                              r$loglik <- r$loglik - 10
                            }
                            r
                          }))
    q <<- ps_fit(d, split = "full", n_starts = 1)
  })
  f <- q$value
  expect_identical(f$runs$run, c("start1", "mirror", "mirror2", "boundary"))
  expect_identical(f$runs$regular[1:3], c(FALSE, FALSE, FALSE))
  expect_equal(f$runs$loglik[3L], f$runs$loglik[1L], tolerance = 1e-8)
  expect_identical(f$mirror$runs$class, c("failed", "returned"))
  expect_identical(f$mirror$runs$same_as, c("", "start1"))
  expect_identical(f$mirror$outcome, "returned to a point of the starts")
  expect_false(f$mirror$failed)
  expect_false(f$flags$mirror_failed)
  expect_false(any(grepl("mirror point", q$warnings, fixed = TRUE)))
  expect_false(any(grepl("mirror point", f$notes, fixed = TRUE)))
  out <- utils::capture.output(print(f))
  expect_true(any(grepl("^Mirror run: returned to a point that the starts had found", out)))
  expect_false(any(grepl("FAILED", out, fixed = TRUE)))
  # the second trigger of the boundary rule fires on the selected run, the
  # likelihood-ratio rule does not reject sd_b = 0 (LR 2.34), and the probe
  # is compared with the selected free run: the log-likelihood rises along
  # the line, by less than LR / 2, and no point is above the reference
  b <- f$boundary
  expect_identical(b$trigger, "irregular only through this coordinate")
  expect_lt(b$LR, stats::qchisq(0.90, 1))
  expect_gt(b$LR, 1)
  expect_true(b$kept)
  expect_identical(b$maximum, TRUE)
  expect_identical(b$passes, 1L)
  expect_identical(b$probe$reference, max(f$runs$loglik[1:3]))
  expect_equal(b$probe$reference - b$loglik, b$LR / 2, tolerance = 1e-10)
  expect_gt(b$probe$gain, .dyncop_boundary_tol)
  expect_lt(b$probe$gain, b$LR / 2)
  expect_gt(b$slope, 0)
  expect_true(f$flags$boundary_only)
})

test_that("dyncop mirror run: a mirror run that stops at sd_b -> 0 while a regular run is selected", {
  skip_on_cran()   # (the classes of the record are tested above in every mode)
  # the boundary rule looks at the selected run only: such a mirror run
  # established nothing, the second run is made, and when it ends there too
  # the fit says that the other basin was not explored
  d <- ps_sim(11)
  real <- .dyncop_mirror_point
  q <- NULL
  local({
    local_mocked_bindings(.dyncop_mirror_point = function(par, model, free) {
      st <- real(par, model, free)
      st[["log_sd_b"]] <- -25
      st
    })
    q <<- ps_fit(d, split = "full", n_starts = 1)
  })
  f <- q$value
  # (an earlier version: runs start1, mirror; 'Mirror run: ended at
  # the boundary of the random effect', no warning)
  expect_identical(f$runs$run, c("start1", "mirror", "mirror2"))
  expect_identical(f$runs$regular, c(TRUE, FALSE, FALSE))
  expect_identical(f$mirror$runs$at_boundary, c(TRUE, TRUE))
  expect_identical(f$mirror$runs$class, c("failed", "failed"))
  expect_lt(f$mirror$runs$loglik[1L], f$loglik - 1)
  expect_identical(f$mirror$outcome, "failed")
  expect_true(f$mirror$failed)
  expect_true(f$flags$mirror_failed)
  expect_identical(sum(grepl("the basin of the opposite sign was not explored", q$warnings,
                             fixed = TRUE)), 1L)
  expect_true(any(grepl("^Mirror run: FAILED", utils::capture.output(print(f)))))
  expect_true(f$regular)
  expect_null(f$boundary)
})

test_that("dyncop mirror run: flags$mirror_failed is kept when the boundary rule selects again", {
  skip_on_cran()   # 1.4 s in CRAN mode
  # the start ends at sd_b -> 0, both mirror runs fail, the refit is not a
  # maximum and the run 'interior' is selected: the flags of the new
  # selection keep the record of the mirror run
  d <- ps_sim(11)
  q <- NULL
  local({
    local_mocked_bindings(.dyncop_starts = ps_drift(),
                          .dyncop_run = ps_run_mock(function(r, label) {
                            if (label %in% c("mirror", "mirror2")) {
                              r$code <- 1L
                              r$loglik <- r$loglik - 1000
                              r$par[["log_sd_b"]] <- log(0.5)
                            }
                            r
                          }))
    q <<- ps_fit(d, split = "full", n_starts = 1)
  })
  f <- q$value
  expect_identical(f$runs$run, c("start1", "mirror", "mirror2", "interior", "boundary"))
  expect_true(f$regular)
  expect_identical(f$maxima$run, "interior")
  expect_true(f$mirror$failed)
  expect_identical(f$mirror$outcome, "failed")
  expect_true("mirror_failed" %in% names(f$flags))
  expect_identical(f$flags$mirror_failed, TRUE)
  expect_identical(attr(f$maxima, "mirror"), "failed")
  expect_identical(f$mirror$from[["run"]], "start1")
  expect_true(any(grepl("the basin of the opposite sign was not explored", q$warnings,
                        fixed = TRUE)))
  expect_true(any(grepl("^Mirror run: FAILED", utils::capture.output(print(f)))))
})

test_that("dyncop boundary probe: the reference of the probe under the two triggers", {
  skip_on_cran()   # 8.5 s in CRAN mode
  # a start that ends at sd_b -> 0 where the boundary is not a maximum (the
  # probe finds a point 0.34 above the refit)
  d <- ps_sim(11)
  fit <- function(bump, flat) {
    q <- NULL
    local({
      local_mocked_bindings(.dyncop_starts = ps_drift(),
                            .dyncop_run = ps_run_mock(function(r, label) {
                              if (label == "start1") r$loglik <- r$loglik + bump
                              r
                            }))
      if (flat) local_mocked_bindings(.dyncop_regular = ps_flat_reg(force = TRUE))
      q <<- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))
    })
    q
  }
  # first trigger, the log-likelihood of the selected run 0.5 too high (as a
  # floor artefact can make it): the probe is compared with the refit, the
  # boundary is not a maximum (an earlier version compared with
  # the selected run and adopted the refit, 'regular maximum: yes')
  f <- fit(0.5, FALSE)$value
  b <- f$boundary
  expect_identical(b$trigger, "estimate at the boundary")
  expect_identical(b$maximum, FALSE)
  expect_false(b$kept)
  expect_identical(b$probe$reference, b$loglik)
  expect_gt(b$probe$gain, .dyncop_boundary_tol)
  expect_lt(b$probe$gain, 0.5)
  expect_identical(f$runs$run, c("start1", "interior", "boundary"))
  expect_true(f$regular)
  expect_gt(f$loglik, b$loglik + 1)
  expect_false(f$flags$boundary_only)
  expect_true(is.na(b$probe$returned))
  # first trigger, the band of the boundary rule: the run made from the probe comes back
  # to sd_b/s < 0.02 at a log-likelihood above its start (a maximum inside the
  # band, as on the kappa ridge of 'heckman' at T = 3; a test of
  # test-modelC-estimator-checks.R is the unmocked case): the reference becomes that run
  # and the refit is adopted, as the first trigger prescribes
  band <- function(drop, more = function(r) r, labels = "^interior", flat = FALSE) {
    q <- NULL
    local({
      local_mocked_bindings(.dyncop_starts = ps_drift(),
                            .dyncop_run = ps_run_mock(function(r, label) {
                              if (grepl(labels, label)) {
                                r$par[["log_sd_b"]] <- r$par[["log_sigma"]] + log(0.01)
                                r$loglik <- r$loglik - drop
                                r <- more(r)
                              }
                              r
                            }))
      if (flat) local_mocked_bindings(.dyncop_regular = ps_flat_reg(force = TRUE))
      q <<- ps_fit(d, split = "full", n_starts = 1, control = list(mirror_start = FALSE))
    })
    q
  }
  q <- band(0)
  f <- q$value
  b <- f$boundary
  expect_identical(f$runs$run, c("start1", "interior", "boundary"))
  expect_identical(b$trigger, "estimate at the boundary")
  expect_identical(b$maximum, TRUE)
  expect_true(b$kept)
  expect_identical(b$passes, 1L)
  expect_identical(b$probe$returned, "interior")
  expect_identical(b$probe$reference, f$runs$loglik[2L])
  expect_gt(b$probe$reference, b$probe$loglik)
  expect_gt(b$probe$gain, .dyncop_boundary_tol)
  expect_true(f$regular)
  expect_equal(f$loglik, b$loglik)
  expect_true(f$flags$boundary_only)
  expect_false(f$free[["log_sd_b"]])
  expect_true(any(grepl("came back to sd_b/s < 0.02", f$notes, fixed = TRUE)))
  expect_true(any(grepl("fixed at the boundary (sd_b = 0", q$warnings, fixed = TRUE)))
  expect_false(any(grepl("is not a maximum", q$warnings, fixed = TRUE)))
  # ... a run that comes back into the band below the point it started from
  # confirms nothing (its log-likelihood is put between the refit and the
  # best point of the probe): the refit is not adopted
  q <- band(4.7)
  f <- q$value
  b <- f$boundary
  expect_gt(f$runs$loglik[f$runs$run == "interior"], b$loglik)
  expect_lt(f$runs$loglik[f$runs$run == "interior"], b$probe$loglik)
  expect_identical(b$maximum, FALSE)
  expect_false(b$kept)
  expect_true(is.na(b$probe$returned))
  expect_false(f$regular)
  expect_true(any(grepl("is not a maximum", q$warnings, fixed = TRUE)))
  # what the clause asks of the run: a small score (R2) and no piece
  # at the floor, not optimiser convergence (on the 'heckman' ridge
  # the run stops with code 1)
  f <- band(0, function(r) {
    r$code <- 1L
    r
  })$value
  expect_false(f$runs$R1[f$runs$run == "interior"])
  expect_true(f$runs$R2[f$runs$run == "interior"])
  expect_identical(f$boundary$probe$returned, "interior")
  expect_true(f$boundary$kept)
  for (spoil in list(function(r) {
    r$n_floor <- 7L   # a floored run: its log-likelihood is not to be trusted
    r
  }, function(r) {
    r$n_floor <- NA
    r
  }, function(r) {
    r$grad <- r$grad + 1   # a score that is not small
    r
  })) {
    f <- band(0, spoil)$value
    expect_true(is.na(f$boundary$probe$returned))
    expect_false(f$boundary$kept)
    expect_identical(f$boundary$maximum, FALSE)
    expect_false(f$regular)
  }
  skip_on_cran()
  # the clause belongs to the first trigger: under the second (the
  # selected run irregular only through log_sd_b, at the log-likelihood of
  # the refit) a run 'interior' that ends in the band confirms nothing; the
  # rule goes on, and the run of the second pass ends at the maximum
  f <- band(0, labels = "^interior$", flat = TRUE)$value
  expect_identical(f$runs$run, c("start1", "interior", "interior2", "boundary", "boundary2"))
  expect_true(is.na(f$boundary$probe$returned))
  expect_false(f$boundary$kept)
  expect_true(f$regular)
  expect_identical(f$maxima$run, "interior2")
  # second trigger (the selected run irregular only through log_sd_b), the
  # selected run 1 above the refit (LR = 2, not rejected): the reference is
  # the higher of the two, no point of the line is above it, the refit is
  # adopted, and `maximum` is TRUE although the log-likelihood rises along
  # the line (what the help says of the second trigger)
  q <- fit(1, TRUE)
  f <- q$value
  b <- f$boundary
  expect_identical(b$trigger, "irregular only through this coordinate")
  expect_equal(b$LR, 2, tolerance = 1e-6)
  expect_identical(b$maximum, TRUE)
  expect_true(b$kept)
  expect_equal(b$probe$reference, b$loglik + 1, tolerance = 1e-8)
  expect_identical(b$probe$reference, f$runs$loglik[1L])
  expect_gt(b$probe$gain, .dyncop_boundary_tol)
  expect_lt(b$probe$loglik, b$probe$reference)
  expect_gt(b$slope, 0)
  expect_identical(f$runs$run, c("start1", "boundary"))
  expect_true(f$flags$boundary_only)
  expect_equal(f$loglik, b$loglik)
  expect_true(any(grepl("fixed at the boundary (sd_b = 0", q$warnings, fixed = TRUE)))
  skip_on_cran()
  # second trigger, the selected run at the log-likelihood of the refit: the
  # probe is above both, the refit is not adopted and the run from the probe
  # ends at the maximum
  f <- fit(0, TRUE)$value
  b <- f$boundary
  expect_identical(b$trigger, "irregular only through this coordinate")
  expect_lt(abs(b$LR), 1e-3)
  expect_identical(b$maximum, FALSE)
  expect_false(b$kept)
  expect_equal(b$probe$reference, b$loglik, tolerance = 1e-6)
  expect_identical(f$runs$run, c("start1", "interior", "boundary"))
  expect_true(f$regular)
  expect_gt(f$loglik, b$loglik + 1)
})

test_that("dyncop boundary probe: the band of the first trigger under split = 'total'", {
  skip_on_cran()
  d <- ps_sim(11)
  fit <- function(z) {
    q <- NULL
    local({
      local_mocked_bindings(.dyncop_starts = ps_drift("cop:z_r2", -30),
                            .dyncop_run = ps_run_mock(function(r, label) {
                              if (label == "interior") r$par[["cop:z_r2"]] <- z
                              r
                            }))
      q <<- ps_fit(d, split = "total", n_starts = 1, control = list(mirror_start = FALSE))
    })
    q$value
  }
  # the run 'interior' sent back to r2 at r1^2 (z_r2 below -15): adopted
  f <- fit(-20)
  b <- f$boundary
  expect_identical(b$name, "cop:z_r2")
  expect_identical(f$runs$run, c("start1", "interior", "boundary"))
  expect_identical(b$probe$returned, "interior")
  expect_identical(b$maximum, TRUE)
  expect_true(b$kept)
  expect_gt(b$probe$gain, .dyncop_boundary_tol)
  expect_false(f$free[["cop:z_r2"]])
  expect_true(any(grepl("came back to r2 at r1^2", f$notes, fixed = TRUE)))
  # ... a run that ends above the bound of z_r2 is outside the band
  f <- fit(-14)
  expect_true(is.na(f$boundary$probe$returned))
  expect_false(isTRUE(f$boundary$kept))
})

test_that("dyncop boundary probe: the probe and the run made from it keep the parameters in `fixed`", {
  skip_on_cran()   # 1.2 s in CRAN mode
  # the line of the probe
  fx <- dc_fix("gaussian", T = 5, N = 40, seed = 3, nq = 7L)
  m <- fx$m
  p0 <- fx$par$truth
  p0[["log_sigma"]] <- log(1.3)
  p0[["log_sd_b"]] <- -Inf
  l0 <- ps_ll(p0, m)
  free <- stats::setNames(rep(TRUE, length(p0)), names(p0))
  pr <- .dyncop_boundary_probe(p0, l0, m, "log_sd_b")
  expect_identical(.dyncop_boundary_probe(p0, l0, m, "log_sd_b", free = free), pr)
  fr <- free
  fr[["log_sigma"]] <- FALSE
  prf <- .dyncop_boundary_probe(p0, l0, m, "log_sd_b", free = fr)
  nb <- names(p0) != "log_sd_b"
  expect_identical(prf$par[nb], p0[nb])
  expect_true(any(abs(prf$at - .dyncop_probe_ratios * 1.3) < 1e-12))
  vals <- vapply(.dyncop_probe_ratios, function(cj) {
    st <- p0
    st[["log_sd_b"]] <- log(cj * 1.3)
    ps_ll(st, m)
  }, 0)
  expect_equal(prf$value, max(vals), tolerance = 1e-10)
  expect_equal(prf$slope, (vals[1L] - l0) / (0.02 * 1.3)^2, tolerance = 1e-8)
  # (another fixed coordinate does not stop sigma from moving)
  fr2 <- free
  fr2[["lag.y"]] <- FALSE
  expect_identical(.dyncop_boundary_probe(p0, l0, m, "log_sd_b", free = fr2), pr)
  # heckman with the loading fixed by the user: it stays where it is
  fh <- dc_fix("gaussian", T = 5, N = 40, seed = 3, nq = 7L, initial = "heckman")
  ph <- fh$par$truth
  ph[["log_sd_b"]] <- -Inf
  frh <- stats::setNames(rep(TRUE, length(ph)), names(ph))
  frh[c("w1:kappa", "log_sigma")] <- FALSE
  prh <- .dyncop_boundary_probe(ph, ps_ll(ph, fh$m), fh$m, "log_sd_b", heck_k = FALSE, free = frh)
  expect_identical(prh$par[names(ph) != "log_sd_b"], ph[names(ph) != "log_sd_b"])
  # Model C: a start that ends at sd_b -> 0 with sigma fixed; the fit is the
  # maximum given the fixed sigma (an earlier version reported
  # log_sigma = -0.0323 with `free` FALSE, a fit of another model)
  d <- ps_sim(11)
  f <- NULL
  local({
    local_mocked_bindings(.dyncop_starts = ps_drift())
    f <<- ps_fit(d, split = "full", n_starts = 1, fixed = c(log_sigma = 0),
                 control = list(mirror_start = FALSE))$value
  })
  expect_identical(f$runs$run, c("start1", "interior", "boundary"))
  expect_identical(f$boundary$maximum, FALSE)
  expect_identical(unname(coef(f)[["log_sigma"]]), 0)
  expect_false(f$free[["log_sigma"]])
  expect_identical(unname(f$runs_par[, "log_sigma"]), c(0, 0, 0))
  expect_identical(unname(f$boundary$coefficients[["log_sigma"]]), 0)
  expect_true(f$regular)
  expect_equal(f$loglik, -477.3800, tolerance = 1e-6)
  # Model B, step 1, the scale of the outcome fixed
  dB <- sim_panel(c("gaussian", "gaussian"), N = 100, T = 4, seed = 5)
  fitB <- function() ps_quiet(
    panel_mcopula(y1 ~ x1 + x2, dB, id = "id", time = "time", margins = "gaussian",
                  n_starts = c(margin = 1), fixed = c("y1:log_sigma" = 0),
                  control = list(quad_check = FALSE)))$value
  h <- NULL
  local({
    local_mocked_bindings(.mcop_margin_starts = ps_drift_B())
    h <<- fitB()
  })
  expect_identical(h$runs$run, c("s1", "i1"))
  expect_identical(h$re_boundary_test$y1$maximum, FALSE)
  expect_identical(unname(coef(h)[["y1:log_sigma"]]), 0)
  expect_false(h$free[["y1:log_sigma"]])
  expect_true(h$regular)
  skip_on_cran()
  # the fits of the unmocked starts with the same `fixed` are the ones reached
  g <- ps_fit(d, split = "full", n_starts = 1, fixed = c(log_sigma = 0),
              control = list(mirror_start = FALSE))$value
  expect_true(g$regular)
  expect_equal(f$loglik, g$loglik, tolerance = 1e-7)
  expect_equal(coef(f), coef(g), tolerance = 1e-4)
  h0 <- fitB()
  expect_equal(h$loglik, h0$loglik, tolerance = 1e-7)
  expect_equal(coef(h), coef(h0), tolerance = 1e-4)
  # Model D calls the functions of Model B
  dD <- panel_cfcop_sim(N = 150, T = 3, margins = "gaussian", rho_x = 0.4, seed = 301)
  fitD <- function() ps_quiet(
    panel_cfcop(y1 ~ x + z, dD, id = "id", time = "time", endog = "x", instruments = "q",
                margins = "gaussian", vcov = "naive", n_starts = c(margin = 1),
                fixed = c("y1:log_sigma" = 0), control = list(diag_R = 0L, quad_check = FALSE)))$value
  k0 <- fitD()
  local({
    local_mocked_bindings(.mcop_margin_starts = ps_drift_B())
    k <- fitD()
    expect_identical(k$runs$run, c("s1", "i1"))
    expect_identical(k$re_boundary_test$y1$maximum, FALSE)
    expect_identical(unname(coef(k)[["y1:log_sigma"]]), 0)
    expect_equal(k$loglik, k0$loglik, tolerance = 1e-6)
  })
})

# ---- reproducers on plm data --------------------------------------------------------------

test_that("dyncop reproducer: plm::LaborSupply, log hours, lag and rho fixed at the heckman estimates", {
  skip_on_cran()
  skip_if_not_installed("plm")
  d <- ps_labor()
  q <- ps_quiet(panel_dyncop(ps_fm_hours, d, id = "id", time = "wave", margin = "gaussian",
                             copula = "gaussian", initial = "wooldridge", n_starts = 4L,
                             seed = 20261206L,
                             fixed = c("lag.lnhr" = -0.1499590374, "cop:z_rho" = 0.4263773554)))
  f <- q$value
  # an earlier version: -191.9886 at sd_b = 0, "regular maximum: yes", n_maxima 0;
  # an independent evaluation of the likelihood: -85.398 at sd_b = 0.140
  expect_true(f$regular)
  expect_equal(f$loglik, -85.3977, tolerance = 2e-6)
  expect_equal(exp(coef(f)[["log_sd_b"]]), 0.1403, tolerance = 1e-3)
  expect_gte(f$flags$n_maxima, 1L)
  expect_false(isTRUE(f$boundary$kept))
  expect_false(f$flags$boundary_only)
  message(sprintf("Summary: panel_dyncop(), plm::LaborSupply hours, restricted fit: loglik %.4f, sd_b %.4f, runs %s",
                  f$loglik, exp(coef(f)[["log_sd_b"]]),
                  paste(sprintf("%.2f", f$runs$loglik), collapse = " ")))
  # the boundary logic alone: a start at the point an earlier version reported
  fb <- ps_quiet(panel_dyncop(ps_fm_hours, d, id = "id", time = "wave", margin = "gaussian",
                              copula = "gaussian", n_starts = 1L,
                              fixed = c("lag.lnhr" = -0.1499590374, "cop:z_rho" = 0.4263773554,
                                        "log_sd_b" = -Inf)))$value
  expect_equal(fb$loglik, -191.9886, tolerance = 2e-6)
  pr <- .dyncop_boundary_probe(fb$par_internal, fb$loglik, fb$dyn, "log_sd_b")
  # the one-sided slope of the profile in sd_b^2 by an independent evaluation: +1.6e4
  expect_gt(pr$slope, 1e4)
  expect_lt(pr$slope, 2.5e4)
  expect_gt(pr$gain, 50)
  b0 <- fb$par_internal
  b0[["log_sd_b"]] <- -25
  local_mocked_bindings(.dyncop_starts = function(...) structure(list(b0), tau_data = 0))
  g <- ps_quiet(panel_dyncop(ps_fm_hours, d, id = "id", time = "wave", margin = "gaussian",
                             copula = "gaussian", n_starts = 1L,
                             fixed = c("lag.lnhr" = -0.1499590374,
                                       "cop:z_rho" = 0.4263773554)))$value
  expect_identical(g$boundary$maximum, FALSE)
  expect_false(g$boundary$kept)
  expect_equal(g$boundary$loglik, -191.9886, tolerance = 2e-6)
  expect_true("interior" %in% g$runs$run)
  expect_true(g$regular)
  expect_equal(g$loglik, -85.3977, tolerance = 2e-6)
})

test_that("dyncop reproducer: plm::Wages, log wage, 'heckman', lag and rho fixed at the wooldridge estimates", {
  skip_on_cran()
  skip_if_not_installed("plm")
  e <- new.env()
  utils::data("Wages", package = "plm", envir = e)
  w <- e$Wages
  w$id <- rep(1:595, each = 7)
  w$year <- rep(1976:1982, 595)
  w$wave <- w$year - 1975L
  w$union_b <- as.integer(w$union == "yes")
  w$married_b <- as.integer(w$married == "yes")
  w$black_b <- as.integer(w$black == "yes")
  w$female <- as.integer(w$sex == "female")
  w$exp2 <- w$exp^2 / 100
  for (y in 1978:1982) w[[paste0("y", y)]] <- as.integer(w$year == y)
  q <- ps_quiet(panel_dyncop(lwage ~ union_b + married_b + exp2 + y1978 + y1979 + y1980 + y1981 +
                               y1982 + ed + black_b + female, w, id = "id", time = "wave",
                             margin = "gaussian", copula = "gaussian", initial = "heckman",
                             n_starts = 8L, seed = 20261206L,
                             fixed = c("lag.lwage" = 0.5633682655, "cop:z_rho" = -0.2238095680)))
  f <- q$value
  # an earlier version: 156.3981 at sd_b = 0, "regular maximum: yes", n_maxima 0;
  # an independent evaluation of the likelihood: 1214.332 at sd_b = 0.132, kappa 1.82
  expect_true(f$regular)
  expect_equal(f$loglik, 1214.3321, tolerance = 1e-7)
  expect_equal(exp(coef(f)[["log_sd_b"]]), 0.1318, tolerance = 1e-3)
  expect_equal(.dyncop_kappa_nat(coef(f)[["w1:kappa"]]), 1.82, tolerance = 5e-3)
  expect_false(isTRUE(f$boundary$kept))
  message(sprintf("Summary: panel_dyncop(), plm::Wages, restricted fit: loglik %.4f, sd_b %.4f, kappa %.3f", f$loglik,
                  exp(coef(f)[["log_sd_b"]]), .dyncop_kappa_nat(coef(f)[["w1:kappa"]])))
})

test_that("dyncop reproducer: plm::LaborSupply, log hours, 61 men set aside, 'heckman': the higher maximum", {
  skip_on_cran()
  skip_if_not_installed("plm")
  d <- ps_labor()
  far <- tapply(abs(d$lnhr - stats::ave(d$lnhr, d$id, FUN = stats::median)) > log(2), d$id, any)
  ds <- d[!d$id %in% as.numeric(names(far)[far]), ]
  expect_identical(length(unique(ds$id)), 471L)
  q <- ps_quiet(panel_dyncop(ps_fm_hours, ds, id = "id", time = "wave", margin = "gaussian",
                             copula = "gaussian", initial = "heckman", n_starts = 8L,
                             seed = 20261206L))
  f <- q$value
  # an earlier version: 2539.0942 at lag 0.654, rho -0.314, flags$n_maxima 1, the
  # mirror run at 1640.60 without convergence and without a word
  expect_true(f$regular)
  expect_equal(f$loglik, 2548.0426, tolerance = 1e-7)
  expect_equal(coef(f)[["lag.lnhr"]], -0.2769, tolerance = 2e-3)
  expect_equal(tanh(coef(f)[["cop:z_rho"]]), 0.6190, tolerance = 2e-3)
  expect_identical(f$flags$n_maxima, 2L)
  expect_equal(f$maxima$loglik, c(2548.0426, 2539.0942), tolerance = 1e-7)
  expect_equal(f$maxima[["lag.lnhr"]][2L], 0.6537, tolerance = 2e-3)
  expect_true(f$mirror$attempted)
  expect_false(f$mirror$failed)
  expect_identical(f$mirror$outcome, "another maximum, higher")
  expect_identical(f$mirror$runs$run, c("mirror", "mirror2"))
  expect_identical(f$mirror$runs$regular, c(FALSE, TRUE))
  expect_identical(f$maxima$run[1L], "mirror2")
  message(sprintf(paste0("Summary: panel_dyncop(), plm::LaborSupply hours, stable2, heckman: loglik %.4f, lag %.4f, ",
                         "rho %.4f; mirror runs %s"), f$loglik, coef(f)[["lag.lnhr"]],
                  tanh(coef(f)[["cop:z_rho"]]),
                  paste(sprintf("%.2f", f$mirror$runs$loglik), collapse = " ")))
})
test_that("dyncop reproducer: plm::EmplUK, log employment, 'wooldridge': mirror run and probe", {
  skip_on_cran()
  skip_if_not_installed("plm")
  e <- new.env()
  utils::data("EmplUK", package = "plm", envir = e)
  d <- e$EmplUK[order(e$EmplUK$firm, e$EmplUK$year), ]
  d$n <- log(d$emp)
  d$w <- log(d$wage)
  d$k <- log(d$capital)
  d$ys <- log(d$output)
  d$wave <- as.integer(d$year - 1975)
  for (y in 1978:1984) d[[paste0("y", y)]] <- as.integer(d$year == y)
  q <- ps_quiet(panel_dyncop(stats::as.formula(paste("n ~ w + k + ys +",
                                                     paste0("y", 1978:1984, collapse = " + "))),
                             d, id = "firm", time = "wave", margin = "gaussian",
                             copula = "gaussian", initial = "wooldridge", split = "full",
                             n_starts = 4L, seed = 20261206L))
  # (140 firms, all with four or more waves: below the entity threshold of
  # split = "auto", so split = "full" is asked for, as here; with
  # split = "auto" an earlier version made this fit. The fit warns by rule F4)
  expect_true(any(grepl("weakly identified, from 140 entities", q$warnings, fixed = TRUE)))
  f <- q$value
  # the estimates of an earlier version: the starts at 748.5974, irregular only
  # through log_sd_b, and the adopted refit sd_b = 0 at 748.5496 (LR 0.096)
  expect_true(f$regular)
  expect_equal(f$loglik, 748.5496, tolerance = 1e-7)
  expect_true(f$boundary$kept)
  expect_true(f$flags$boundary_only)
  expect_identical(f$boundary$trigger, "irregular only through this coordinate")
  # the first mirror run does not converge, the second converges to the point
  # of the starts: no failure and no warning (an earlier version:
  # 'Mirror run: FAILED')
  expect_identical(f$mirror$runs$run, c("mirror", "mirror2"))
  expect_identical(f$mirror$runs$class, c("failed", "returned"))
  expect_identical(f$mirror$outcome, "returned to a point of the starts")
  expect_false(f$mirror$failed)
  expect_false(f$flags$mirror_failed)
  expect_false(any(grepl("mirror", q$warnings, fixed = TRUE)))
  expect_false(any(grepl("FAILED", utils::capture.output(print(f)), fixed = TRUE)))
  # the probe under the second trigger: the reference is the selected free
  # run, 0.048 above the refit; the log-likelihood rises along the line
  # (slope +113, by 0.004) and no point of it is above the reference
  b <- f$boundary
  expect_identical(b$maximum, TRUE)
  expect_gt(b$slope, 50)
  expect_gt(b$probe$gain, 0)
  expect_lt(b$probe$gain, .dyncop_boundary_tol)
  expect_equal(b$probe$reference, 748.5974, tolerance = 1e-7)
  expect_equal(b$probe$reference - b$loglik, b$LR / 2, tolerance = 1e-8)
  message(sprintf("Summary: panel_dyncop(), plm::EmplUK: loglik %.4f, mirror '%s', probe gain %.4f, slope %.1f", f$loglik,
                  f$mirror$outcome, b$probe$gain, b$slope))
})

