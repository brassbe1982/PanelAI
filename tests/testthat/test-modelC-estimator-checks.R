# Model C: simulator, heckman, regularity, fixed-value, estimand, reflection and
# boundary-refit tests, and the interval rules of dependence().

test_that("Model C: the simulator takes the design from the truth", {
  tr <- panel_dyncop_truth("probit", design = "heckman_exact")
  d1 <- panel_dyncop_sim(N = 50, T = 3, truth = tr, seed = 5)
  d2 <- panel_dyncop_sim(N = 50, T = 3, truth = tr, design = "heckman_exact", seed = 5)
  d3 <- panel_dyncop_sim(N = 50, T = 3, margin = "probit", design = "wooldridge_exact", seed = 5)
  expect_identical(attr(d1, "truth")$design, "heckman_exact")
  expect_identical(d1$y, d2$y)
  expect_false(identical(d1$y, d3$y))
  expect_error(panel_dyncop_sim(N = 50, T = 3, truth = tr, design = "wooldridge_exact"),
               "conflicts")
  fx <- dc_fix("probit", T = 3, N = 30, seed = 2, initial = "heckman")
  expect_identical(attr(fx$d, "truth")$design, "heckman_exact")
})

test_that("Model C: the simulator refuses the rotations the estimator refuses", {
  msg <- "Clayton and Gumbel families only"
  d0 <- panel_dyncop_sim(N = 40, T = 3, margin = "probit", seed = 3)
  for (cp in c("gaussian", "frank", "independence", "t")) {
    mg <- if (cp == "t") "gaussian" else "probit"
    for (rot in c(90, 180, 270)) {
      lab <- paste(cp, rot)
      # the estimator, the truth and the simulator give the same refusal
      expect_error(panel_dyncop(y ~ x, d0, id = "id", time = "time", margin = "probit",
                                copula = cp, rotation = rot), msg, label = lab)
      expect_error(panel_dyncop_truth(mg, copula = cp, rotation = rot), msg, label = lab)
      expect_error(panel_dyncop_sim(N = 40, T = 3, margin = mg, copula = cp, rotation = rot,
                                    seed = 3), msg, label = lab)
    }
    # a truth edited by hand is checked as well
    tr <- panel_dyncop_truth(mg, copula = cp)
    expect_identical(tr$rotation, 0)
    tr$rotation <- 90
    expect_error(panel_dyncop_sim(N = 40, T = 3, truth = tr, seed = 3), msg, label = cp)
  }
  expect_error(panel_dyncop_truth("probit", copula = "clayton", rotation = 45), "0, 90, 180 or 270")
  expect_error(panel_dyncop_truth("probit", copula = "gaussian", rotation = NA), "0, 90, 180 or 270")
  expect_error(panel_dyncop_truth("probit", copula = "plackett"), "Unknown copula")
  # the rotations of the Clayton and Gumbel families are simulated as before:
  # 90 and 270 give negative serial dependence of a continuous outcome
  for (cp in c("clayton", "gumbel")) for (rot in c(0, 90, 180, 270)) {
    tr <- panel_dyncop_truth("gaussian", copula = cp, rotation = rot,
                             natural = list(sd_b = 1e-8, lambda = 0, xi1 = 0, xi2 = 0, xi3 = 0,
                                            beta = 0))
    expect_identical(tr$rotation, rot)
    d <- panel_dyncop_sim(N = 400, T = 3, truth = tr, seed = 11)
    y <- matrix(d$y, ncol = 3, byrow = TRUE)
    r <- stats::cor(y[, 2L], y[, 3L], method = "kendall")
    expect_gt(if (rot %in% c(90, 270)) -r else r, 0.1, label = paste(cp, rot, "tau"))
  }
})

test_that("Model C: the heckman ordered probit has a wave-1 constant", {
  skip_on_cran()   # 1.5 s in CRAN mode
  tr <- panel_dyncop_truth("oprobit", design = "heckman_exact", natural = list(pi0 = 1))
  expect_true("w1:(Intercept)" %in% names(tr$link))
  # N = 500 on CRAN (1.8 s against 5.7 s); the log-likelihood gain of
  # the true constant is 193 there (478 at N = 1500), against the bound of 50
  d <- panel_dyncop_sim(N = if (dc_full()) 1500 else 500, T = 3, truth = tr, seed = 31)
  fs <- panel_frame(y ~ x, d, "id", "time")
  m <- .dyncop_prepare(.dyncop_model(fs, "oprobit", initial = "heckman", copula = "gaussian",
                                     quiet = TRUE), "full")
  expect_true("w1:(Intercept)" %in% m$layout$name)
  p <- stats::setNames(tr$link[m$layout$name] * m$layout$scale, m$layout$name)
  expect_false(anyNA(p))
  q <- p
  q["w1:(Intercept)"] <- 0
  l1 <- sum(.dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m)))
  l0 <- sum(.dyncop_loglik(q, m, adapt = .dyncop_adapt(q, m)))
  expect_gt(l1 - l0, 50)
})

test_that("Model C: bounded heckman loading; link, natural scale and score", {
  skip_if_not_installed("numDeriv")
  k <- c(-19, -2, 0, 0.5, 1, 3.5, 15)
  expect_lt(max(abs(.dyncop_kappa_nat(.dyncop_kappa_link(k)) - k)), 1e-12)
  expect_lt(abs(.dyncop_kappa_link(3) / 3 - 1), 0.01)
  expect_error(.dyncop_kappa_link(20), "below")
  fx <- dc_fix("probit", "gaussian", T = 3, N = 20, seed = 4, initial = "heckman")
  p <- fx$par$pert
  p["w1:kappa"] <- 30   # natural kappa 18.1: the derivative factor matters
  err <- dc_grad_err(p, fx$m, .dyncop_adapt(p, fx$m))
  expect_lt(err[["w1:kappa"]], 1e-5)
  pp <- .dyncop_unpack(p, fx$m)
  expect_equal(pp$kappa_h, 20 * tanh(1.5))
  # R4: |kappa| above 0.95 x 20 is irregular; R3c is not applied to w1:kappa
  lay <- fx$m$layout
  free <- stats::setNames(rep(TRUE, nrow(lay)), lay$name)
  H <- -diag(1e4, nrow(lay))
  H[lay$name == "w1:kappa", lay$name == "w1:kappa"] <- -1e-2
  q <- fx$par$truth
  reg <- .dyncop_regular(q, rep(0, nrow(lay)), H, fx$m, free, TRUE, .dyncop_control(list())$thr)
  expect_false("w1:kappa" %in% names(reg$se_r3c))
  expect_true(reg$R3c)
  q["w1:kappa"] <- .dyncop_kappa_link(19.5)
  reg2 <- .dyncop_regular(q, rep(0, nrow(lay)), H, fx$m, free, TRUE, .dyncop_control(list())$thr)
  expect_false(reg2$regular)
  expect_match(reg2$boundary, "kappa")
})

test_that("Model C: R3c is not applied to covariate-link and GAS omega, A", {
  fx <- dc_fix("probit", "clayton", T = 4, N = 20, seed = 10, covlink = TRUE)
  lay <- fx$m$layout
  free <- stats::setNames(rep(TRUE, nrow(lay)), lay$name)
  H <- -diag(1e4, nrow(lay))
  diag(H)[lay$type == "cop_link"] <- -1e-2
  reg <- .dyncop_regular(fx$par$truth, rep(0, nrow(lay)), H, fx$m, free, TRUE,
                         .dyncop_control(list())$thr)
  expect_false(any(lay$name[lay$type == "cop_link"] %in% names(reg$se_r3c)))
  expect_true(reg$R3c)
})

test_that("Model C: a run never returns a point below its start", {
  skip_on_cran()   # 3.8 s in CRAN mode
  # a start at the maximum with a long BFGS move made impossible: maxit = 0
  # gives code 1 (no convergence) but the point stays at least as good
  # CRAN time: 20 entities on CRAN (the property
  # holds for any panel; the cost is the Hessian of the all-discrete
  # three-wave likelihood), 40 under NOT_CRAN
  fx <- dc_fix("probit", "gaussian", T = 3, N = if (dc_full()) 40 else 20, seed = 11,
               initial = "heckman")
  m <- fx$m
  p <- fx$par$truth
  fr <- stats::setNames(rep(TRUE, length(p)), names(p))
  r <- .dyncop_run(m, p, fr, .dyncop_control(list()), "t")
  v0 <- sum(.dyncop_loglik(p, m, adapt = .dyncop_adapt(p, m)))
  v1 <- sum(.dyncop_loglik(r$par, m, adapt = .dyncop_adapt(r$par, m)))
  expect_gte(v1, v0 - 1e-6)
  expect_lt(abs(.dyncop_unpack(r$par, m)$kappa_h), 20)
})

test_that("Model C: equivalent points are built for the probit only", {
  for (mg in c("gaussian", "oprobit")) {
    fx <- dc_fix(mg, "gaussian", T = 3, N = 20, seed = 12, initial = "heckman")
    expect_length(.dyncop_heck_points(fx$par$truth, fx$m), 0L)
  }
  fx <- dc_fix("probit", "gaussian", T = 3, N = 20, seed = 12, initial = "heckman",
               natural = list(kappa = 2.3391, sd_b = sqrt(0.3634), rho = 0.7481))
  expect_length(.dyncop_heck_points(fx$par$truth, fx$m), 1L)
})

test_that("Model C: fixed values and presample", {
  skip_on_cran()   # 3.0 s in CRAN mode
  d <- panel_dyncop_sim(N = 120, T = 4, margin = "gaussian", seed = 81)
  fit0 <- function(...) suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", n_starts = 1,
                 control = list(split_threshold = dc_thr100), ...)))
  expect_error(fit0(fixed = c(log_sd_b = NA_real_)), "finite")
  expect_error(fit0(fixed = c("cop:z_rho" = Inf)), "finite")
  f <- fit0(fixed = c(lag.y = 0))
  expect_true(is.na(vcov(f)["lag.y", "lag.y"]))
  expect_true(is.na(summary(f)$coefficients["lag.y", "Std. Error"]))
  expect_true(all(is.finite(diag(vcov(f))[f$free])))
  # NA on the natural scale too, and one convention for
  # estimands that depend on no free parameter
  vn <- vcov(f, scale = "natural")
  expect_true(all(is.na(vn[!f$free, ])))
  expect_true(all(is.finite(diag(vn)[f$free])))
  a <- asd(f)
  expect_equal(a$estimate, 0)
  expect_true(is.na(a$std.error))
  expect_true(is.na(asd(f, population = TRUE)$std.error))
  # a non-zero constant (lag.y fixed at 0.5, Gaussian margin)
  fh <- fit0(fixed = c(lag.y = 0.5))
  expect_equal(asd(fh)$estimate, 0.5, tolerance = 1e-8)
  expect_true(is.na(asd(fh, population = TRUE)$std.error))
  # a natural coordinate that is a function of free ones keeps its SE
  # (r2 = r1^2 at the "total" boundary)
  ft <- fit0(split = "total", fixed = c("cop:z_r2" = -Inf))
  nt <- summary(ft)$natural
  expect_true(is.finite(nt["r2", "Std. Error"]))
  expect_equal(unname(nt["r2", "Std. Error"]), unname(2 * nt["r1", "Estimate"] *
                                                         nt["r1", "Std. Error"]), tolerance = 1e-3)
  expect_true(is.finite(vcov(ft, scale = "natural")["r2", "r2"]))
  out <- utils::capture.output(print(f))
  expect_true(any(grepl("treat the fixed parameters", out)))
  f2 <- fit0(fixed = c(log_sd_b = -Inf), split = "full")
  dep <- dependence(f2, interval = "closed")
  expect_true(is.na(dep$latent$std.error[3L]))
  # theta and tau of the serial copula
  # have the mapped link-scale interval of cop:z_rho; with sd_b at the boundary
  # r1 is rho, a function of that parameter alone, and has the same interval;
  # r2 = rho^2 keeps the delta method; a quantity without a standard error has
  # no interval
  zr <- coef(f2)[["cop:z_rho"]] + c(-1, 1) * stats::qnorm(0.975) *
    sqrt(diag(vcov(f2))[["cop:z_rho"]])
  cpt <- dep$copula
  expect_identical(cpt$ci.method[1:2], rep("transformed", 2L))
  expect_equal(unlist(cpt[1L, c("conf.low", "conf.high")], use.names = FALSE), tanh(zr),
               tolerance = 1e-10)
  expect_equal(unlist(cpt[2L, c("conf.low", "conf.high")], use.names = FALSE),
               (2 / pi) * asin(tanh(zr)), tolerance = 1e-10)
  lt <- dep$latent
  expect_identical(lt$ci.method, c("transformed", "delta", NA))
  expect_equal(c(lt$conf.low[1L], lt$conf.high[1L]), tanh(zr), tolerance = 1e-8)
  expect_equal(c(lt$conf.low[2L], lt$conf.high[2L]),
               lt$estimate[2L] + c(-1, 1) * stats::qnorm(0.975) * lt$std.error[2L],
               tolerance = 1e-12)
  expect_true(is.na(lt$conf.low[3L]) && is.na(lt$conf.high[3L]))
  expect_true(is.na(summary(f2)$natural["sd_b", "Std. Error"]))
  expect_error(panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian",
                            presample = ~ x, n_starts = 1), "heckman")
})

test_that("Model C: ape(), dependence() and the implied split", {
  skip_on_cran()   # 4.5 s in CRAN mode
  # two panels. N = 50, seed 96 (6 s) is an interior fit: the implied
  # sigma_b^2 is 0.748 on the scale sigma = 1, (1 - phi) / phi, against 0.428
  # on the composite scale, 1 - phi, so the implied-split identity tells the two apart.
  # N = 150, seed 91 (71 s) ends with r2 at
  # its boundary, phi = 1, where both scales give 0; it runs under NOT_CRAN.
  cases <- list(c(N = 50, seed = 96))
  if (dc_full()) cases <- c(cases, list(c(N = 150, seed = 91)))
  for (cs in cases) {
    d <- panel_dyncop_sim(N = cs[["N"]], T = 4, margin = "probit", seed = cs[["seed"]])
    f <- suppressWarnings(suppressMessages(
      panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit", n_starts = 1,
                   split = "total")))
    expect_error(ape(f, "x", newdata = d), "newdata")
    expect_error(ape(f, "x", type = "discrete"), "auto")
    a0 <- ape(f, "x")
    a1 <- ape(f, "x", lag_value = 1)
    a2 <- ape(f, "x", lag_value = 0)
    expect_identical(attr(a1, "lag_value"), 1)
    expect_false(isTRUE(all.equal(a1$estimate, a2$estimate)))
    dp <- dependence(f, se = FALSE)
    expect_true(all(is.na(dp$total$std.error)))
    sp <- suppressWarnings(dependence(f, implied_split = TRUE))$implied_split
    expect_match(sp$quantity[1L], "sigma = 1")
    r <- .dyncop_unpack(f$par_internal, f$dyn)
    phi <- .dyncop_split_from_r(r$r1, r$r2)[["phi"]]
    expect_equal(sp$estimate[1L], (1 - phi) / phi)
    # the interior panel: the two scales differ (measured: phi = 0.572)
    if (cs[["seed"]] == 96) expect_lt(phi, 0.9)
  }
})

test_that("Model C: K = 3 upper-tail cells under negative serial dependence", {
  eng <- function(th, y, xb, engine = "cpp") {
    gh <- .mcop_gauss_hermite(3L)
    M <- length(y)
    pc <- .dyncop_pieces(rep(FALSE, M), c(0L, M))
    rs <- .mcop_rule_set("dense")
    sp <- list(N = 1L, n = M, mtype = 1L, J = 0L, fam = unname(.mcop_fam_code["gaussian"]),
               rot = 0L, nu = 0, start = c(0L, M), pieces = pc$pieces, pstart = pc$pstart,
               y = y, xb = xb, lb = rep(1, M), cpar = rep(th, M), sdb = 0, lanc = 0,
               kap = matrix(0, 1L, 0L), zhat = 0, R = 1, logdet = 0, gh_x = gh$x,
               gh_logw = log(gh$w), rule = list(maxw = rs$maxw, tail_one = rs$tail_one,
                                                cross = rs$cross, dense = as.integer(rs$dense),
                                                split = as.integer(rs$split)),
               pivot_rule = "dense", cop_free = FALSE, nu_free = FALSE, threads = 1L)
    if (engine == "cpp") .dyncop_loglik_cpp(sp, FALSE)$ll_i else .dyncop_ll_ref(sp)
  }
  cellp <- function(y, xb) if (y == 1) c(-xb, Inf) else c(-Inf, -xb)
  oracle <- function(rho, y, xbs) {
    L <- lapply(1:3, function(t) cellp(y[t], xbs[t]))
    s <- sqrt(1 - rho^2)
    pc <- function(lim, m) {
      a <- (lim[1] - m) / s
      b <- (lim[2] - m) / s
      ifelse(a > 0, stats::pnorm(a, lower.tail = FALSE) - stats::pnorm(b, lower.tail = FALSE),
             stats::pnorm(b) - stats::pnorm(a))
    }
    f <- function(e) stats::dnorm(e) * pc(L[[1]], rho * e) * pc(L[[3]], rho * e)
    lo <- max(L[[2]][1], -40)
    hi <- min(L[[2]][2], 40)
    br <- sort(unique(c(lo, hi, pmin(pmax(c(-xbs, 0), lo), hi))))
    log(sum(vapply(seq_len(length(br) - 1L), function(k)
      stats::integrate(f, br[k], br[k + 1L], rel.tol = 1e-13, abs.tol = 0,
                       subdivisions = 5000L)$value, 0)))
  }
  # cells that were floored before the reflection (engine 1e-300 against 1e-50 to 1e-140)
  # are accurate after the reflection; cells below about 1e-60 keep a small
  # pivot-integration error (0.25 log units at 1e-141), but no floor
  worst <- 0
  for (cs in list(list(-0.9, c(-3, -3.5, -3)), list(-0.9, c(-4, -4, -4)),
                  list(0.97, c(2.5, -2.5, 2.5)))) {
    for (k in 0:7) {
      y <- as.integer(intToBits(k)[1:3])
      e <- eng(cs[[1]], y, cs[[2]])
      o <- oracle(cs[[1]], y, cs[[2]])
      expect_gt(e, -650)
      if (o > log(1e-60)) worst <- max(worst, abs(e - o)) else expect_lt(abs(e - o), 0.5)
      expect_lt(abs(e - eng(cs[[1]], y, cs[[2]], "R")), 1e-10)
    }
  }
  message(sprintf("Summary: Model C reflection against the R reference, largest |log engine - log oracle| above 1e-60 = %.2e", worst))
  expect_lt(worst, 1e-5)
})

test_that("Model C: the R reference of the reflection with a heckman loading, several nodes", {
  mk <- function(th, y, xb, sdb, lb = rep(1, length(y))) {
    gh <- .mcop_gauss_hermite(7L)
    M <- length(y)
    pc <- .dyncop_pieces(rep(FALSE, M), c(0L, M))
    rs <- .mcop_rule_set("dense")
    list(N = 1L, n = M, mtype = 1L, J = 0L, fam = unname(.mcop_fam_code["gaussian"]),
         rot = 0L, nu = 0, start = c(0L, M), pieces = pc$pieces, pstart = pc$pstart,
         y = y, xb = xb, lb = lb, cpar = rep(th, M), sdb = sdb, lanc = 0,
         kap = matrix(0, 1L, 0L), zhat = 0, R = 1, logdet = 0, gh_x = gh$x,
         gh_logw = log(gh$w), rule = list(maxw = rs$maxw, tail_one = rs$tail_one,
                                          cross = rs$cross, dense = as.integer(rs$dense),
                                          split = as.integer(rs$split)),
         pivot_rule = "dense", cop_free = FALSE, nu_free = FALSE, threads = 1L)
  }
  # the loading (10, 1, 1) moves the first index ten times faster than the
  # others, so the reflection pattern differs between the nodes of b
  bb <- seq(-3, 3, by = 0.5)
  lb <- c(10, 1, 1)
  for (cs in list(list(-0.9, c(1, 1, 0), c(0, -3, -3)), list(-0.9, c(1, 0, 1), c(0, 3, -3)),
                  list(0.9, c(0, 1, 0), c(0, -2, 2)), list(-0.6, c(1, 1, 1), c(0, -3, -3)))) {
    sp <- mk(cs[[1]], as.numeric(cs[[2]]), cs[[3]], 1, lb)
    vec <- expect_silent(.dyncop_seq_ref(sp, 1L, bb))
    one <- vapply(bb, function(b1) .dyncop_seq_ref(sp, 1L, b1), 0)
    cpp <- vapply(bb, function(b1)
      .dyncop_loglik_cpp(mk(cs[[1]], as.numeric(cs[[2]]), cs[[3]] + lb * b1, 0), FALSE)$ll_i, 0)
    expect_true(all(is.finite(vec)))
    expect_lt(max(abs(vec - one)), 1e-10)
    expect_lt(max(abs(one - cpp)), 1e-8)
  }
})

test_that("Model C: the heckman boundary refit holds kappa (Gaussian, sd_b = 0)", {
  skip_if(!dc_full())
  # T = 3, true sd_b = 0, the refit is triggered and kept
  tr <- panel_dyncop_truth("gaussian", design = "heckman_exact", natural = list(sd_b = 0))
  d <- panel_dyncop_sim(N = 300, T = 3, truth = tr, design = "heckman_exact", seed = 902)
  f <- suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", initial = "heckman")))
  b <- f$boundary
  expect_false(is.null(b))
  expect_true(b$kept)
  expect_true(b$kappa_fixed)
  expect_false(b$withheld)
  expect_true(f$regular)
  expect_false(f$free[["log_sd_b"]])
  expect_false(f$free[["w1:kappa"]])
  expect_equal(unname(.dyncop_unpack(f$par_internal, f$dyn)$kappa_h), 1)
  # the path by which the refit is adopted. The starts end on the
  # ridge of the loading inside the band sd_b/s < 0.02, above the refit; the
  # probe rises, the run made from it comes back to the ridge (a small score,
  # no piece at the floor, the loading at its bound, with or without
  # optimiser convergence), and the refit is adopted on that ground
  expect_identical(b$trigger, "estimate at the boundary")
  expect_identical(b$maximum, TRUE)
  expect_identical(b$probe$returned, "interior")
  expect_identical(b$passes, 1L)
  expect_gt(b$probe$gain, 0.01)
  ji <- which(f$runs$run == "interior")
  expect_length(ji, 1L)
  expect_identical(f$runs$run[nrow(f$runs)], "boundary")
  expect_true(f$runs$R2[ji])
  expect_false(f$runs$R4[ji])
  expect_identical(b$probe$reference, f$runs$loglik[ji])
  expect_gt(b$probe$reference, b$probe$loglik)
  expect_gt(b$probe$loglik, b$loglik)
  expect_lt(exp(f$runs_par[ji, "log_sd_b"] - f$runs_par[ji, "log_sigma"]), 0.02)
  expect_equal(f$loglik, -1223.8554, tolerance = 1e-7)
  out <- utils::capture.output(print(f))
  expect_true(any(grepl("w1:kappa not identified, held at 1", out)))
  # the free coefficients are near the truth
  nm <- c("x", "lag.y", "cop:z_rho")
  z <- (coef(f)[nm] - tr$link[nm]) / sqrt(diag(vcov(f)))[nm]
  expect_true(all(abs(z) < 3.5))
})

test_that("Model C: the safeguard also holds when the user fixes w1:kappa", {
  skip_if(!dc_full())
  tr <- panel_dyncop_truth("probit", design = "heckman_exact")
  d <- panel_dyncop_sim(N = 120, T = 3, truth = tr, seed = 401)
  w <- dc_warnings(f <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit", initial = "heckman",
                 nq = 7L, fixed = c("w1:kappa" = unname(tr$link[["w1:kappa"]])),
                 control = list(allow_heckman_probit = TRUE))))
  b <- f$boundary
  expect_false(is.null(b))
  expect_true(b$withheld)
  expect_false(b$kept)
  expect_true(f$free[["log_sd_b"]])
  expect_true(any(grepl("is not adopted (a safeguard)", w, fixed = TRUE)))
  expect_named(b$coefficients, f$layout$name)
  expect_true(is.finite(b$loglik))
})

test_that("Model C: persistence() SE is NA for a share that depends on no free parameter", {
  skip_if(!dc_full())
  d <- panel_dyncop_sim(N = 400, T = 3, margin = "probit", seed = 77)
  f <- suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit", split = "total",
                 fixed = c(lag.y = 0), n_starts = 1)))
  sh <- persistence(f)$shapley
  expect_true(is.na(sh$std.error[sh$component == "SD"]))
  expect_true(all(is.finite(sh$std.error[sh$component != "SD"])))
})

test_that("Model C: heckman with sd_b fixed at 0 holds kappa (not identified)", {
  skip_if(!dc_full())
  tr <- panel_dyncop_truth("gaussian", design = "heckman_exact", natural = list(sd_b = 0.6))
  d <- panel_dyncop_sim(N = 150, T = 3, truth = tr, seed = 44)
  f <- suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", initial = "heckman",
                 fixed = c(log_sd_b = -Inf), nq = 7L)))
  expect_false(f$free[["w1:kappa"]])
  expect_true(any(grepl("w1:kappa is not identified", f$notes)))
  expect_true(f$regular)
})

test_that("Model C: the probit heckman fitter at N = 120 (heckman design)", {
  skip_if(!dc_full())
  tr <- panel_dyncop_truth("probit", design = "heckman_exact")
  d <- panel_dyncop_sim(N = 120, T = 3, truth = tr, seed = 401)
  w <- dc_warnings(f <- suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "probit", initial = "heckman",
                 nq = 7L, n_starts = 8L, control = list(allow_heckman_probit = TRUE))))
  pp <- .dyncop_unpack(f$par_internal, f$dyn)
  # no ridge artefact (a loading near 7e4, log-likelihood -28,383)
  expect_gt(f$loglik, -260)
  expect_lt(abs(pp$kappa_h), 20)
  expect_identical(f$quad$n_floor, 0L)
  starts <- f$runs[startsWith(f$runs$run, "start"), ]
  expect_true(all(starts$loglik > -260))
  # safeguard (a): on this sample the boundary
  # refit sd_b = 0 would be kept with lag.y 4 SE from the truth; it is computed
  # but not adopted, and the reported fit is not a regular boundary fit
  b <- f$boundary
  expect_false(is.null(b))
  expect_true(b$withheld)
  expect_false(b$kept)
  expect_true(f$free[["log_sd_b"]])
  expect_true(any(grepl("is not adopted (a safeguard)", w, fixed = TRUE)))
  expect_true(any(grepl("not adopted", utils::capture.output(print(f)))))
  if (isTRUE(f$regular)) {
    nm <- c("lag.y", "cop:z_rho")
    z <- (coef(f)[nm] - tr$link[nm]) / sqrt(diag(vcov(f)))[nm]
    expect_true(all(abs(z) < 3.5))
  }
  # an irregular free fit is flagged, and the estimands warn
  expect_identical(f$unreliable, !isTRUE(f$regular))
  if (isTRUE(f$unreliable)) {
    expect_true(any(grepl("point estimates are not reliable", utils::capture.output(print(f)))))
    expect_warning(asd(f), "unreliable")
    expect_warning(dependence(f, se = FALSE), "unreliable")
  }
  message(sprintf(paste0("Summary: Model C, N = 120 probit heckman: loglik %.3f, regular %s, kappa %.3f, ",
                         "sd_b %.3f; boundary refit (LR %.2f) withheld %s"),
                  f$loglik, f$regular, pp$kappa_h, pp$sd_b, b$LR, b$withheld))
})

test_that("Model C: structural zeros and the share of the heterogeneity", {
  skip_if(!dc_full())
  zq <- stats::qnorm(0.975)
  ends <- function(f, nm) coef(f)[[nm]] + c(-1, 1) * zq * sqrt(diag(vcov(f))[[nm]])
  fitc <- function(d, ...) suppressWarnings(suppressMessages(
    panel_dyncop(y ~ x, d, id = "id", time = "time", split = "full", n_starts = 1, ...)))
  # Clayton serial copula: no upper tail dependence. A structural zero has
  # standard error 0 and the interval "constant", as in Models B and D
  d <- panel_dyncop_sim(N = 200, T = 4, margin = "gaussian", copula = "clayton", seed = 3)
  f <- fitc(d, margin = "gaussian", copula = "clayton")
  expect_true(f$regular)
  cp <- dependence(f, interval = "closed")$copula
  expect_identical(cp$quantity, c("theta", "tau", "lambda_L", "lambda_U"))
  expect_identical(cp$ci.method, c(rep("transformed", 3L), "constant"))
  expect_identical(unlist(cp[4L, c("estimate", "std.error", "conf.low", "conf.high")],
                          use.names = FALSE), rep(0, 4L))
  th <- exp(ends(f, "cop:log_theta"))
  expect_equal(c(cp$conf.low[3L], cp$conf.high[3L]), 2^(-1 / th), tolerance = 1e-10)
  # rotated by 90 degrees: no tail dependence in the two reported corners
  d9 <- panel_dyncop_sim(N = 200, T = 4, margin = "gaussian", copula = "clayton", rotation = 90,
                         seed = 4)
  c9 <- dependence(fitc(d9, margin = "gaussian", copula = "clayton", rotation = 90),
                   interval = "closed")$copula
  expect_identical(c9$ci.method, c("transformed", "transformed", "constant", "constant"))
  expect_identical(c9$std.error[3:4], c(0, 0))
  # the copula parameter fixed by the user: the tail with tail dependence is a
  # fixed quantity (standard error NA, no interval), the other tail is still
  # the structural zero; se = FALSE gives no interval at all
  ff <- fitc(d, margin = "gaussian", copula = "clayton", fixed = c("cop:log_theta" = log(0.8)))
  cf <- dependence(ff, interval = "closed")$copula
  expect_true(all(is.na(cf$std.error[1:3])) && all(is.na(cf$ci.method[1:3])))
  expect_identical(cf$std.error[4L], 0)
  expect_identical(cf$ci.method[4L], "constant")
  expect_true(all(is.na(dependence(f, se = FALSE)$copula$ci.method)))
  # a lower tail dependence that underflows at the estimate (theta = exp(-8):
  # 2^(-1 / theta) is 0 in double precision, and so is its derivative) but
  # moves over the link-scale interval: the mapped end points, as in Model B.
  # The fit with the parameter moved by hand stands for such a fit.
  fu <- f
  fu$par[["cop:log_theta"]] <- -8
  fu$coefficients <- fu$par
  fu$vcov["cop:log_theta", "cop:log_theta"] <- 16
  cu <- dependence(fu, interval = "closed")$copula
  expect_identical(cu$estimate[3L], 0)
  expect_identical(cu$std.error[3L], 0)
  # (the Wald test of tau = 0 does not reject for this
  # stand-in, so the interval is also marked as closed at independence; its
  # lower end is 0 either way)
  expect_identical(cu$ci.method[3:4], c("transformed, closed at independence", "constant"))
  expect_equal(c(cu$conf.low[3L], cu$conf.high[3L]), c(0, 2^(-1 / exp(-8 + zq * 4))),
               tolerance = 1e-12)
  # `interval = "closed"`: independence is at the
  # boundary of the link scale of a Clayton copula. The fit above rejects
  # tau = 0, and its intervals are not closed. With the parameter moved towards
  # independence (theta = exp(-3), link-scale standard error 2) the Wald test
  # of tau = 0 does not reject, and the intervals of theta, tau and lambda_L
  # are extended to the independence values 0, 0 and 0
  expect_gt(cp$estimate[2L] / cp$std.error[2L], zq)
  fw <- f
  fw$par[["cop:log_theta"]] <- -3
  fw$coefficients <- fw$par
  fw$vcov["cop:log_theta", ] <- 0
  fw$vcov[, "cop:log_theta"] <- 0
  fw$vcov["cop:log_theta", "cop:log_theta"] <- 4
  cw <- dependence(fw, interval = "closed")$copula
  expect_lt(cw$estimate[2L] / cw$std.error[2L], zq)
  expect_identical(cw$ci.method, c(rep("transformed, closed at independence", 3L), "constant"))
  expect_identical(cw$conf.low, rep(0, 4L))
  thw <- exp(-3 + zq * 2)
  expect_equal(cw$conf.high[1:3], c(thw, thw / (thw + 2), 2^(-1 / thw)), tolerance = 1e-10)
  expect_match(attr(dependence(fw, interval = "closed"), "ci_note"), "closed at independence")
  # Gumbel: the independence value of the copula parameter is 1
  dgu <- panel_dyncop_sim(N = 200, T = 4, margin = "gaussian", copula = "gumbel", seed = 8)
  fgu <- fitc(dgu, margin = "gaussian", copula = "gumbel")
  cg <- dependence(fgu, interval = "closed")$copula
  expect_identical(cg$ci.method, c("transformed", "transformed", "constant", "transformed"))
  expect_gt(cg$conf.low[1L], 1)
  fgw <- fgu
  fgw$par[["cop:log_theta_m1"]] <- -3
  fgw$coefficients <- fgw$par
  fgw$vcov["cop:log_theta_m1", ] <- 0
  fgw$vcov[, "cop:log_theta_m1"] <- 0
  fgw$vcov["cop:log_theta_m1", "cop:log_theta_m1"] <- 4
  cgw <- dependence(fgw, interval = "closed")$copula
  tgw <- 1 + exp(-3 + zq * 2)
  expect_identical(cgw$ci.method, c(rep("transformed, closed at independence", 2L), "constant",
                                    "transformed, closed at independence"))
  expect_identical(cgw$conf.low, c(1, 0, 0, 0))
  expect_equal(cgw$conf.high[c(1L, 2L, 4L)], c(tgw, 1 - 1 / tgw, 2 - 2^(1 / tgw)),
               tolerance = 1e-10)
  # `interval = "union"`: the
  # union of the transformed and the delta interval, cut to the parameter
  # space (theta >= 0 for Clayton, >= 1 for Gumbel; tau in [0, 1] at rotation
  # 0). It contains the transformed interval; where the Wald test of tau = 0
  # rejects it starts above independence
  un <- "transformed U delta"
  cpu <- dependence(f, interval = "union")$copula
  expect_identical(cpu[1:3], cp[1:3])
  expect_identical(cpu$ci.method, c(rep(un, 3L), "constant"))
  dl <- cpu$estimate - zq * cpu$std.error
  dh <- cpu$estimate + zq * cpu$std.error
  expect_equal(cpu$conf.low[1:3], pmin(cp$conf.low, dl)[1:3], tolerance = 1e-12)
  expect_equal(cpu$conf.high[1:3], pmax(cp$conf.high, dh)[1:3], tolerance = 1e-12)
  expect_true(all(cpu$conf.low[1:3] > 0))
  expect_match(attr(dependence(f, interval = "union"), "ci_note"),
               "union of the transformed interval")
  # near independence the delta intervals of theta and tau reach below the
  # independence value and the union is cut there: the lower ends of
  # interval = "closed", without a closure. The tail dependence follows
  cwu <- dependence(fw, interval = "union")$copula
  expect_identical(cwu$ci.method, c(rep(paste0(un, ", truncated"), 3L), "constant"))
  expect_identical(cwu$conf.low, rep(0, 4L))
  expect_equal(cwu$conf.high[1:3],
               pmax(cw$conf.high, cwu$estimate + zq * cwu$std.error)[1:3], tolerance = 1e-12)
  cgu <- dependence(fgw, interval = "union")$copula
  expect_identical(cgu$ci.method, c(rep(paste0(un, ", truncated"), 2L), "constant",
                                    paste0(un, ", truncated")))
  expect_identical(cgu$conf.low, c(1, 0, 0, 0))
  expect_true(all(cgu$conf.high >= cgw$conf.high))
  # the copula parameter needs no closure under the union: its interval
  # reaches the independence value at every level at which that of tau does
  for (ff in list(fw, fgw)) for (lv in c(0.99, 0.9, 0.5, 0.3, 0.1)) {
    v0 <- if (ff$dyn$family == "clayton") 0 else 1
    # (the same under the one-sided union, whose end on that side is the same)
    for (iv in c("union", "onesided")) {
      cl <- dependence(ff, level = lv, interval = iv)$copula
      if (cl$conf.low[2L] == 0) expect_identical(cl$conf.low[1L], v0) else
        expect_gt(cl$estimate[2L] / cl$std.error[2L], stats::qnorm(1 - (1 - lv) / 2))
    }
  }
  expect_gt(dependence(fw, level = 0.3, interval = "union")$copula$conf.low[2L], 0)
  # a copula rotated by 90 degrees: tau is in [-1, 0], and its upper end is 0
  f9w <- fitc(d9, margin = "gaussian", copula = "clayton", rotation = 90)
  f9w$par[["cop:log_theta"]] <- -3
  f9w$coefficients <- f9w$par
  f9w$vcov["cop:log_theta", ] <- 0
  f9w$vcov[, "cop:log_theta"] <- 0
  f9w$vcov["cop:log_theta", "cop:log_theta"] <- 4
  c9u <- dependence(f9w, interval = "union")$copula
  expect_identical(c9u$ci.method, c(rep(paste0(un, ", truncated"), 2L), rep("constant", 2L)))
  expect_identical(c(c9u$conf.low[1L], c9u$conf.high[2L]), c(0, 0))
  expect_equal(c9u$conf.low[2L], -thw / (thw + 2), tolerance = 1e-10)
  # the default, `interval = "onesided"`: the
  # one-sided union. The transformed interval of theta, tau and the tail
  # dependence of a Clayton or Gumbel serial copula is extended towards
  # independence by the delta end point on that side only; the end on the far
  # side is the transformed one
  on <- "transformed U delta, one-sided"
  cpo <- dependence(f)$copula
  expect_identical(dependence(f, interval = "onesided"), dependence(f))
  expect_identical(cpo[1:3], cp[1:3])
  expect_identical(cpo$ci.method, c(rep(on, 3L), "constant"))
  expect_equal(cpo$conf.low[1:3], pmin(cp$conf.low, dl)[1:3], tolerance = 1e-12)
  expect_identical(cpo$conf.high, cp$conf.high)
  expect_match(attr(dependence(f), "ci_note"), "on that side only")
  # near independence: cut at the independence value on that side (the lower
  # ends of "closed" and "union"), the transformed upper ends
  cwo <- dependence(fw)$copula
  expect_identical(cwo$ci.method, c(rep(paste0(on, ", truncated"), 3L), "constant"))
  expect_identical(cwo$conf.low, rep(0, 4L))
  expect_identical(cwo$conf.high, cw$conf.high)
  cgo <- dependence(fgw)$copula
  expect_identical(cgo$ci.method, c(rep(paste0(on, ", truncated"), 2L), "constant",
                                    paste0(on, ", truncated")))
  expect_identical(cgo$conf.low, c(1, 0, 0, 0))
  expect_identical(cgo$conf.high, cgw$conf.high)
  # rotated by 90 degrees: the copula parameter is extended downwards to 0,
  # tau upwards to 0 (its space is [-1, 0]); the far ends are the transformed
  # ones, -thw / (thw + 2) for tau
  c9o <- dependence(f9w)$copula
  c9t <- dependence(f9w, interval = "transformed")$copula
  expect_identical(c9o$ci.method, c(rep(paste0(on, ", truncated"), 2L), rep("constant", 2L)))
  expect_identical(c(c9o$conf.low[1L], c9o$conf.high[2L]), c(0, 0))
  expect_identical(c(c9o$conf.high[1L], c9o$conf.low[2L]), c(c9t$conf.high[1L], c9t$conf.low[2L]))
  expect_equal(c9o$conf.low[2L], -thw / (thw + 2), tolerance = 1e-10)
  expect_gt(c9t$conf.high[2L], -1e-2)
  expect_lt(c9t$conf.high[2L], 0)
  # the regular fit at 90 degrees: the test rejects, and the upper end of tau
  # is the larger of the two upper ends, below 0
  f9 <- fitc(d9, margin = "gaussian", copula = "clayton", rotation = 90)
  c9r <- dependence(f9)$copula
  c9rt <- dependence(f9, interval = "transformed")$copula
  expect_identical(c9r$ci.method, c(on, on, "constant", "constant"))
  expect_identical(c9r$conf.low[2L], c9rt$conf.low[2L])
  expect_equal(c9r$conf.high[2L],
               max(c9rt$conf.high[2L], c9r$estimate[2L] + zq * c9r$std.error[2L]),
               tolerance = 1e-12)
  expect_lt(c9r$conf.high[2L], 0)
  expect_equal(c9r$conf.low[1L],
               min(c9rt$conf.low[1L], c9r$estimate[1L] - zq * c9r$std.error[1L]),
               tolerance = 1e-12)
  expect_identical(c9r$conf.high[1L], c9rt$conf.high[1L])
  # "closed" inside "onesided" inside "union", row by row, in every fit of this block
  for (ff in list(f, fw, fgu, fgw, f9, f9w))
    expect_nested_intervals(function(iv) dependence(ff, interval = iv)$copula,
                            paste(ff$dyn$family, ff$dyn$rotation))
  # a Gaussian serial copula: independence is inside the link scale, and the
  # default is the transformed interval for theta and tau
  dgs <- panel_dyncop_sim(N = 200, T = 4, margin = "gaussian", seed = 5)
  fgs <- fitc(dgs, margin = "gaussian")
  cgs <- dependence(fgs)$copula
  expect_identical(cgs$ci.method[1:2], c("transformed", "transformed"))
  expect_identical(cgs, dependence(fgs, interval = "transformed")$copula)
  expect_nested_intervals(function(iv) dependence(fgs, interval = iv)$copula, "gaussian")
  # Probit margin (sigma = 1): the share sd_b^2 / (sd_b^2 + 1) is an increasing
  # function of log_sd_b alone and gets the transformed interval, inside
  # [0, 1]; r1 moves with sd_b and rho and keeps the delta method
  dp <- panel_dyncop_sim(N = 200, T = 4, margin = "probit", seed = 7)
  fp <- fitc(dp, margin = "probit")
  lt <- dependence(fp, interval = "closed")$latent
  sb2 <- exp(ends(fp, "log_sd_b"))^2
  expect_identical(lt$ci.method, c("delta", "delta", "transformed"))
  expect_equal(c(lt$conf.low[3L], lt$conf.high[3L]), sb2 / (sb2 + 1), tolerance = 1e-10)
  expect_true(lt$conf.low[3L] > 0 && lt$conf.high[3L] < 1 && lt$conf.low[3L] < lt$estimate[3L] &&
                lt$estimate[3L] < lt$conf.high[3L])
  # "onesided", the default: the null value 0 of the share is the lower bound of
  # [0, 1], at log_sd_b -> -Inf, so the share is extended downwards by its
  # delta end point; its upper end is the transformed one, and the bound 1 is
  # never reached. With the standard error of log_sd_b raised to 3 the delta
  # end point is below 0 and the interval ends at 0
  lo <- dependence(fp)$latent
  expect_identical(lo$ci.method, c("delta", "delta", "transformed U delta, one-sided"))
  expect_equal(lo$conf.low[3L], min(lt$conf.low[3L], lo$estimate[3L] - zq * lo$std.error[3L]),
               tolerance = 1e-12)
  expect_identical(lo$conf.high[3L], lt$conf.high[3L])
  fpw <- fp
  fpw$vcov["log_sd_b", ] <- 0
  fpw$vcov[, "log_sd_b"] <- 0
  fpw$vcov["log_sd_b", "log_sd_b"] <- 9
  low <- dependence(fpw)$latent
  expect_identical(low$ci.method[3L], "transformed U delta, one-sided, truncated")
  expect_identical(low$conf.low[3L], 0)
  expect_lt(low$conf.high[3L], 1)
  expect_identical(low$conf.high[3L],
                   dependence(fpw, interval = "transformed")$latent$conf.high[3L])
  expect_identical(dependence(fpw, interval = "union")$latent$conf.high[3L], 1)
  for (ff in list(fp, fpw))
    expect_nested_intervals(function(iv) dependence(ff, interval = iv)$latent, "latent")
  # Gaussian margin: the share moves with sd_b and sigma: delta method
  dg <- panel_dyncop_sim(N = 200, T = 4, margin = "gaussian", seed = 5)
  lg <- dependence(fitc(dg, margin = "gaussian"), interval = "closed")$latent
  expect_identical(lg$ci.method[3L], "delta")
  expect_equal(c(lg$conf.low[3L], lg$conf.high[3L]),
               lg$estimate[3L] + c(-1, 1) * zq * lg$std.error[3L], tolerance = 1e-12)
})

test_that("Model C: coverage of a fast design (Gaussian margin, T = 4, N = 200, 40 fits)", {
  skip_if(!dc_full())
  tr <- panel_dyncop_truth("gaussian")
  nm <- c("x", "lag.y", "mean.x", "log_sigma", "log_sd_b", "cop:z_rho")
  cover <- NULL
  for (r in seq_len(40L)) {
    d <- panel_dyncop_sim(N = 200, T = 4, truth = tr, seed = 5000 + r)
    f <- suppressWarnings(suppressMessages(
      panel_dyncop(y ~ x, d, id = "id", time = "time", margin = "gaussian", n_starts = 1,
                   split = "full")))
    if (!isTRUE(f$regular) || !all(f$free)) next
    se <- sqrt(diag(vcov(f)))[nm]
    cover <- rbind(cover, abs(coef(f)[nm] - tr$link[nm]) <= 1.96 * se)
  }
  expect_gte(nrow(cover), 30L)
  cv <- colMeans(cover)
  message("Summary: Model C coverage (", nrow(cover), " regular fits without a boundary refit): ",
          paste(sprintf("%s %.3f", names(cv), cv), collapse = ", "))
  expect_true(all(cv >= 0.8))
})
