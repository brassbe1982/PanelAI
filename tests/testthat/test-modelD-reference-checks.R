# Model D: checks of the K = 2 estimator, its variance and its tests, built
# from independent reference computations:
#   - the K = 2 likelihood factorisation with rotated links;
#   - fits with every link family (and rotation) and every margin at small N;
#   - the structural APE and hold = "control" against closed forms; T0 by hand;
#   - the entity structure of the bootstrap replications;
#   - `fixed = -Inf` against the internal boundary refit (sd_b = 0);
#   - the K = 2 IFM assembly (step-1 blocks against the K = 1 fits, the
#     structural period copula, the IFM variance against full ML);
#   - the E2 and K = 2 IFM influence functions against the delete-one-entity
#     jackknife (NOT_CRAN);
#   - the size of T1 and T2, reduced (NOT_CRAN).
# The tolerances are those measured with R 4.6.2 on one thread; the
# measured values are quoted next to each bound.

rc_ctl <- list(diag_R = 0L, quad_check = FALSE)

# Delete-one-entity jackknife of the whole procedure (first stage, ranks,
# estimation) from the full-sample estimate, with the refit decisions of the
# full fit held, as in the bootstrap. Returns the N x p matrix of
# estimates (reported link scale).
rc_jack <- function(fit) {
  sp <- fit$spec
  sp$control$quad_check <- FALSE
  sp$dctl$allow_ties <- TRUE
  dat <- fit$prep$data
  ids <- unique(dat[[sp$id]])
  cr <- coef(fit)
  t(vapply(ids, function(i) {
    db <- dat[dat[[sp$id]] != i, , drop = FALSE]
    tryCatch(suppressWarnings(suppressMessages({
      pb <- .cfcop_prepare(db, sp)
      mb <- .cfcop_models(pb, sp)
      eb <- .cfcop_estimate(pb, mb, sp, start = cr, fixed_rep = fit$fixed, boundary = FALSE)
      r <- .cfcop_rep_coef(eb, mb)
      if (all(names(cr) %in% names(r))) r[names(cr)] else cr * NA_real_
    })), error = function(e) cr * NA_real_)
  }, cr))
}

# Jackknife influence (N - 1) (psi_hat - psi_(-i)), centred, against an N x p
# matrix of analytic influence functions: SE ratio analytic / jackknife, the
# correlation and the relative root mean square distance of the influences.
rc_jack_cmp <- function(fit, jk, nm, infl = fit$influence) {
  N <- fit$N
  Ij <- (N - 1) * sweep(-jk[, nm, drop = FALSE], 2L, coef(fit)[nm], "+")
  Ij <- sweep(Ij, 2L, colMeans(Ij))
  Ia <- infl[, nm, drop = FALSE]
  se_j <- sqrt(colSums(Ij^2) / (N * (N - 1)))
  se_a <- sqrt(diag(.cfcop_V_of(Ia)))
  list(ratio = stats::setNames(se_a / se_j, nm),
       cor = vapply(nm, function(p) stats::cor(Ia[, p], Ij[, p]), 0),
       rms = stats::setNames(sqrt(colMeans((Ia - Ij)^2) / colMeans(Ij^2)), nm))
}

rc_fmt <- function(x) paste(sprintf("%s %.3f", names(x), x), collapse = ", ")

# The K = 2 IFM fit shared by the assembly test and the jackknife.
rc_k2 <- function() cf_cached("rc_k2", {
  m <- c("gaussian", "gaussian")
  d <- panel_cfcop_sim(N = 60, T = 3, margins = m, rho_x = c(0.4, 0.3), e_dist = "chi2_3",
                       copula = "gaussian", seed = 309)
  list(d = d, m = m,
       fit = cf_fit(d, m, instruments = "q", copula = "gaussian", vcov = "analytic",
                    n_starts = c(margin = 1, dep = 1), control = rc_ctl))
})

test_that("Model D: the K = 2 likelihood factorises into the step-1 likelihoods (rotated links)", {
  skip_on_cran()   # 1.4 s in CRAN mode
  # With the period copula given the control at independence and re:z_12 = 0,
  # joint = step 1 (outcome 1) + step 1 (outcome 2) - log phi(nu): checks the
  # orientation of the tree-1b link C^x_2(V, U_2) between the step-1 model of
  # outcome 2 and the joint vine (reference computation: at most 1.1e-13).
  step1_sum <- function(s, p) {
    Reduce(`+`, lapply(1:2, function(k) {
      um <- s$mods$um[[k]]
      pu <- stats::setNames(numeric(nrow(um$layout)), um$layout$name)
      mp <- s$mods$map_u[[k]]
      for (j in which(!is.na(mp))) pu[j] <- p[[names(s$mods$map_j)[match(mp[[j]], s$mods$map_j)]]]
      pu[names(s$mods$fixed_u[[k]])] <- s$mods$fixed_u[[k]]
      as.vector(.mcop_loglik(pu, um, nq = 15L))
    }))
  }
  d <- panel_cfcop_sim(N = 40, T = 3, margins = c("probit", "gaussian"), rho_x = 0.4,
                       unbalanced = TRUE, seed = 23)
  cfgs <- list(list("gaussian", 0, 0.4, -0.3), list("frank", 0, 3, -2),
               list("clayton", 0, 1.5, 0.8), list("clayton", 90, 1.5, 0.8),
               list("clayton", 180, 1.5, 0.8), list("clayton", 270, 1.5, 0.8),
               list("gumbel", 0, 1.6, 1.3), list("gumbel", 90, 1.6, 1.3),
               list("gumbel", 180, 1.6, 1.3), list("gumbel", 270, 1.6, 1.3))
  pars <- list()
  for (cfg in cfgs) {
    fam <- cfg[[1L]]
    s <- cf_setup(d, c("probit", "gaussian"), link = fam, link_rotation = cfg[[2L]])
    jm <- s$mods$jm
    lay <- jm$layout
    p <- stats::setNames(numeric(nrow(lay)), lay$name)
    set.seed(5)
    jc <- lay$type == "coef"
    p[jc] <- round(stats::rnorm(sum(jc), 0, 0.3), 2)
    p[lay$type == "log_sd_b"] <- log(0.7)
    p[lay$type == "log_sigma"] <- log(1.2)
    p[names(s$mods$fixed_j)] <- s$mods$fixed_j
    p[["re:z_12"]] <- 0
    # different strengths of the two links, so that the orientation matters
    l1 <- names(s$mods$map_j)[which(startsWith(s$mods$map_j, "cfx1:"))]
    l2 <- names(s$mods$map_j)[which(startsWith(s$mods$map_j, "cfx2:"))]
    expect_length(c(l1, l2), 2L)
    p[[l1]] <- .mcop_cop_link1(fam, cfg[[3L]])
    p[[l2]] <- .mcop_cop_link1(fam, cfg[[4L]])
    lj <- as.vector(.mcop_loglik(p, jm, nq = 15L))
    lphi <- as.vector(rowsum(stats::dnorm(s$prep$nu, log = TRUE), s$prep$g))
    expect_true(all(is.finite(lj)), label = paste(fam, cfg[[2L]]))
    expect_lt(max(abs(lj - (step1_sum(s, p) - lphi))), 1e-10,
              label = paste("factorisation", fam, cfg[[2L]]))
    pars[[paste(fam, cfg[[2L]])]] <- list(s = s, p = p, lj = lj, lphi = lphi)
  }
  # the check can fail: the step-1 models of the mirrored rotation (270 for 90)
  # do not reproduce the joint likelihood of the rotation 90
  for (fam in c("clayton", "gumbel")) {
    a <- pars[[paste(fam, 90)]]
    b <- pars[[paste(fam, 270)]]
    expect_gt(max(abs(a$lj - (step1_sum(b$s, a$p) - a$lphi))), 1e-3)
    # and the rotations are different models
    expect_gt(max(abs(a$lj - b$lj)), 1e-3)
  }
})

test_that("Model D: fits with each link family; the reflection x -> -x", {
  skip_on_cran()   # 2.5 s in CRAN mode
  # Each family at N = 150 (reference run at N = 300): a regular fit, estimates
  # within 3.5 standard errors of the simulator's truth (measured: at most
  # 1.64), Kendall's tau of the link within 3 standard errors of
  # (2/pi) asin(0.5) (measured: at most 1.6). Reflection: with x replaced by -x
  # the control is -nu exactly, so the fit must be the same model with the
  # coefficients of x, mean.x and mean.nu (and a Gaussian or Frank link
  # parameter) of opposite sign; for Clayton and Gumbel links the reflected
  # control is the link rotated by 270 degrees (C(u, 1 - v)). Measured: log-
  # likelihoods equal to 4e-13, coefficients to 1e-13 standard errors.
  tau0 <- (2 / pi) * asin(0.5)
  # CRAN time: the Clayton link only on CRAN (3.5 s
  # against 11 s for the four). It runs the branches of the Clayton and
  # Gumbel links: the transformed intervals with a structural zero (three
  # "transformed" rows and one "constant"), the reflection through the link
  # rotated by 270 degrees, and the rotation by 90. Two branches run under
  # NOT_CRAN only, with the Gaussian and Frank links:
  # the reflection without a rotation, in which the link parameter
  # changes its sign (`rot == 0`), and the count of two "transformed" rows.
  # The Gaussian link itself is that of the fits of the next block; Gumbel
  # runs under NOT_CRAN.
  for (lk in if (dc_full()) c("gaussian", "frank", "clayton", "gumbel") else "clayton") {
    d <- panel_cfcop_sim(N = 150, T = 3, margins = "gaussian", link = lk, rho_x = 0.5,
                         e_dist = "chi2_3", seed = 86)
    f0 <- cf_fit(d, "gaussian", instruments = "q", link = lk, vcov = "analytic",
                 n_starts = c(margin = 1), control = rc_ctl)
    expect_true(f0$regular, label = paste(lk, "regular"))
    expect_identical(f0$link, lk)
    se0 <- sqrt(diag(vcov(f0)))
    expect_true(all(is.finite(se0[f0$free]) & se0[f0$free] > 0), label = paste(lk, "SE"))
    tr <- attr(d, "truth")$link
    nm <- intersect(names(coef(f0))[f0$free], names(tr))
    jl <- grep("^cfx1:", names(coef(f0)), value = TRUE)
    expect_length(jl, 1L)
    expect_true(jl %in% nm)
    expect_lt(max(abs(coef(f0)[nm] - tr[nm]) / se0[nm]), 3.5, label = paste(lk, "max |z|"))
    dp <- dependence(f0, interval = "closed")
    tl <- dp[dp$measure == "tau" & grepl("endogeneity link", dp$pair), ]
    expect_identical(nrow(tl), 1L)
    expect_lt(abs(tl$estimate - tau0) / tl$std.error, 3, label = paste(lk, "tau"))
    # Transformed intervals: the measures of an endogeneity
    # link are monotone functions of its one parameter; their intervals are
    # the mapped end points of the link-scale Wald interval, inside the
    # parameter space; a tail without tail dependence is a structural zero
    le <- coef(f0)[[jl]] + c(-1, 1) * stats::qnorm(0.975) * se0[[jl]]
    cpl <- lapply(.dyncop_linkinv(lk, le), function(th) cop_(lk, th, f0$link_rotation))
    expect_identical(tl$ci.method, "transformed", label = paste(lk, "tau interval"))
    expect_equal(c(tl$conf.low, tl$conf.high), vapply(cpl, .mcop_tau, 0), tolerance = 1e-8,
                 label = paste(lk, "tau interval"))
    el <- dp[grepl("endogeneity link", dp$pair), ]
    expect_setequal(el$measure, c("tau", "lambda_L", "lambda_U", "rho_eps"))
    for (ms in c("lambda_L", "lambda_U")) {
      rl <- el[el$measure == ms, ]
      ref <- vapply(cpl, function(cp) .mcop_taildep(cp)[[if (ms == "lambda_L") 1L else 2L]], 0)
      expect_identical(rl$ci.method, if (rl$estimate > 0) "transformed" else "constant",
                       label = paste(lk, ms))
      expect_equal(c(rl$conf.low, rl$conf.high), ref, tolerance = 1e-8, label = paste(lk, ms))
    }
    expect_identical(sum(el$ci.method == "transformed"),
                     if (lk %in% c("clayton", "gumbel")) 3L else 2L)
    re <- el[el$measure == "rho_eps", ]
    expect_identical(re$ci.method, "transformed", label = paste(lk, "rho_eps interval"))
    expect_true(all(el$conf.low >= ifelse(grepl("^lambda", el$measure), 0, -1) &
                      el$conf.high <= 1 & el$conf.low <= el$estimate &
                      el$estimate <= el$conf.high), label = paste(lk, "inside the space"))
    # one rule for every row: the remaining row is sd_b of
    # the outcome, exp of one parameter, which is transformed too
    ot <- dp[!grepl("endogeneity link", dp$pair), ]
    expect_identical(ot$measure, "sd_b", label = paste(lk, "other rows"))
    expect_identical(ot$ci.method, "transformed", label = paste(lk, "sd_b interval"))
    expect_equal(c(ot$conf.low, ot$conf.high),
                 exp(coef(f0)[["y1:log_sd_b"]] + c(-1, 1) * stats::qnorm(0.975) *
                       se0[["y1:log_sd_b"]]), tolerance = 1e-8, label = paste(lk, "sd_b interval"))
    # an argument caught by `...` (a misspelt level) is refused
    expect_error(dependence(f0, lev = 0.9), "Unused argument", label = paste(lk, "dots"))
    # reflection
    dm <- d
    dm$x <- -dm$x
    rot <- if (lk %in% c("clayton", "gumbel")) 270 else 0
    f1 <- cf_fit(dm, "gaussian", instruments = "q", link = lk, vcov = "analytic",
                 n_starts = c(margin = 1), control = c(rc_ctl, list(link_rotation = rot)))
    expect_true(f1$regular, label = paste(lk, "reflected, regular"))
    expect_identical(f1$link_rotation, rot)
    sg <- ifelse(names(coef(f0)) %in% c("y1:x", "y1:mean.x", "y1:mean.nu"), -1, 1)
    if (rot == 0) sg[names(coef(f0)) == jl] <- -1
    expect_lt(abs(f1$loglik - f0$loglik), 1e-6, label = paste(lk, "reflected, loglik"))
    expect_identical(f1$free, f0$free)
    expect_lt(max(abs(coef(f1) - sg * coef(f0))[f0$free] / se0[f0$free]), 1e-3,
              label = paste(lk, "reflected, coef"))
    # se = FALSE on CRAN, where only the estimates are used (0.1 s
    # against 0.9 s). The full suite keeps the standard-error path of
    # the rotated links (270 here, 90 below) and asserts finite standard errors,
    # positive for Kendall's tau of the link.
    dp1 <- dependence(f1, se = dc_full(), interval = "closed")
    tl1 <- dp1[dp1$measure == "tau" & grepl("endogeneity link", dp1$pair), ]
    expect_equal(tl1$estimate, -tl$estimate, tolerance = 1e-5)
    if (dc_full()) {
      expect_true(all(is.finite(dp1$std.error)), label = paste(lk, "reflected, dependence SE"))
      expect_gt(tl1$std.error, 0, label = paste(lk, "reflected, tau SE"))
      # the reflection changes the sign of tau, not its standard error
      expect_equal(tl1$std.error, tl$std.error, tolerance = 0.05)
    # a decreasing map (rotation 270); the end points are ordered and
      # mirror those of the unreflected fit
      expect_identical(tl1$ci.method, "transformed")
      expect_lt(tl1$conf.low, tl1$conf.high)
      expect_equal(c(tl1$conf.low, tl1$conf.high), -c(tl$conf.high, tl$conf.low),
                   tolerance = 0.05)
    }
    # The analytic variance is the same up to the convention of the indicator
    # 1{xdd_it <= xdd_js} of phiF at the row itself (j, s) = (i, t), which the
    # reflection turns into 1{xdd_it >= xdd_js}; the term is O(1 / (n phi(nu)))
    # per row and visible mainly in the nuisance coefficient mean.nu (measured:
    # 8% to 13% there, at most 2.5% for every other coefficient).
    se1 <- sqrt(diag(vcov(f1)))
    oth <- f0$free & names(coef(f0)) != "y1:mean.nu"
    expect_lt(max(abs(se1[oth] / se0[oth] - 1)), 0.05, label = paste(lk, "reflected, SE"))
    expect_lt(abs(se1[["y1:mean.nu"]] / se0[["y1:mean.nu"]] - 1), 0.25)
    if (rot != 0) {
      # rotation 90 (C(1 - u, v)) is another model of negative dependence: a
      # regular fit with a negative tau and a different likelihood
      f9 <- cf_fit(dm, "gaussian", instruments = "q", link = lk, vcov = "naive",
                   n_starts = c(margin = 1), control = c(rc_ctl, list(link_rotation = 90)))
      expect_true(f9$regular)
      d9 <- dependence(f9, se = dc_full(), interval = "closed")
      t9 <- d9[d9$measure == "tau" & grepl("endogeneity link", d9$pair), ]
      expect_lt(t9$estimate, 0)
      if (dc_full()) {
        expect_true(all(is.finite(d9$std.error)), label = paste(lk, "rotation 90, dependence SE"))
        expect_gt(t9$std.error, 0, label = paste(lk, "rotation 90, tau SE"))
      }
      expect_gt(abs(f9$loglik - f0$loglik), 0.1)
    }
  }
})

test_that("Model D: fits with each margin; structural APE and hold = \"control\" in closed form", {
  skip_on_cran()   # 1.5 s in CRAN mode
  # Each margin at N = 150, E3 (reference run at N = 300): a regular fit and
  # every estimate within 3.5 standard errors of the truth (measured: at most
  # 1.71). Closed forms, with eta the fixed index, sd_b the
  # random-effect standard deviation and s the total latent scale:
  #   structural (the control integrated out), s^2 = sigma^2 + sd_b^2:
  #     gaussian beta; probit beta mean(phi(eta/s)/s); ordered probit the
  #     differences of phi at the cut points; count margins
  #     beta mean(exp(eta + sd_b^2/2)); Tobit beta mean(Phi(eta/s)) for E[y]
  #     and beta mean(phi(eta/s)/s) for P(y > 0);
  #   hold = "control" (Gaussian link): the same with eta + sigma rho nu and
  #     s^2 = sigma^2 (1 - rho^2) + sd_b^2.
  # Measured: agreement to 1e-16 (the probit brute force to 1e-8).
  gh <- .mcop_gauss_hermite(80L)
  # CRAN time: the probit (both rows of T0, the
  # closed forms and the brute force) and the Poisson margin (a count closed
  # form, the refusal of hold = "control") on CRAN, 2 s against 6 s for the
  # six; the other four margins run under NOT_CRAN.
  for (mg in if (dc_full()) c("gaussian", "probit", "oprobit", "poisson", "negbin", "tobit") else
       c("probit", "poisson")) {
    d <- panel_cfcop_sim(N = 150, T = 3, margins = mg, rho_x = 0.4, e_dist = "chi2_3",
                         seed = 88)
    f <- cf_fit(d, mg, instruments = "q", vcov = "analytic", n_starts = c(margin = 1),
                control = rc_ctl)
    expect_true(f$regular, label = paste(mg, "regular"))
    expect_identical(f$estimator, "E3")
    se <- sqrt(diag(vcov(f)))
    expect_true(all(is.finite(se[f$free]) & se[f$free] > 0), label = paste(mg, "SE"))
    tr <- attr(d, "truth")$link
    nm <- intersect(names(coef(f))[f$free], names(tr))
    expect_true(all(c("y1:x", "y1:z", "cfx1:z_rho", "y1:log_sd_b") %in% nm))
    expect_lt(max(abs(coef(f)[nm] - tr[nm]) / se[nm]), 3.5, label = paste(mg, "max |z|"))
    # T0 by hand: the Wald statistic with the variance of the rule
    # (naive where the first step adds no variance, here the Gaussian margin; analytic
    # two-step otherwise, the naive one reported) and the likelihood ratio
    # against the fit with the link fixed at independence (measured: 1e-9)
    if (mg %in% c("gaussian", "probit")) {
      et <- exog_test(f)$table
      wald <- function(V) coef(f)[["cfx1:z_rho"]]^2 / V["cfx1:z_rho", "cfx1:z_rho"]
      if (mg == "gaussian") {
        expect_identical(et$test, c("Wald", "LR"))
        expect_equal(et$statistic[1L], wald(f$vcov_all$naive), tolerance = 1e-10)
        f0 <- cf_fit(d, mg, instruments = "q", vcov = "naive", n_starts = c(margin = 1),
                     control = rc_ctl, fixed = c("cfx1:z_rho" = 0))
        expect_false(f0$free[["cfx1:z_rho"]])
        expect_gt(et$statistic[2L], 10)
        expect_equal(et$statistic[2L], 2 * (f$loglik - f0$loglik), tolerance = 1e-6)
        expect_equal(et$p.value[2L], stats::pchisq(et$statistic[2L], 1, lower.tail = FALSE))
      } else {
        # the naive LR test is computed for comparison as well
        expect_identical(et$test, c("Wald", "Wald (naive)", "LR (naive)"))
        expect_equal(et$statistic[1:2], c(wald(f$vcov_all$analytic), wald(f$vcov_all$naive)),
                     tolerance = 1e-10)
      }
    }
    b <- coef(f, "natural")
    W <- f$prep$W[[1L]]
    eta <- drop(W %*% coef(f)[paste0("y1:", colnames(W))])
    sdb <- b[["y1:sd_b"]]
    bx <- b[["y1:x"]]
    sig <- if (mg %in% c("gaussian", "tobit")) b[["y1:sigma"]] else 1
    kk <- if (mg == "oprobit") c(-Inf, b[paste0("y1:kappa", 1:3)], Inf)
    closed <- function(e, s) switch(mg,
      gaussian = bx,
      probit = bx * mean(stats::dnorm(e / s) / s),
      oprobit = vapply(1:4, function(j)
        -bx * mean(stats::dnorm((kk[j + 1L] - e) / s) - stats::dnorm((kk[j] - e) / s)) / s, 0),
      poisson = , negbin = bx * mean(exp(e + sdb^2 / 2)),
      tobit = c(bx * mean(stats::pnorm(e / s)), bx * mean(stats::dnorm(e / s) / s)))
    a <- cf_ape(f, "y1", "x")
    expect_equal(a$estimate, closed(eta, sqrt(sig^2 + sdb^2)), tolerance = 1e-8,
                 label = paste(mg, "structural APE"))
    expect_true(all(is.finite(a$std.error) & a$std.error > 0))
    expect_match(attr(a, "note"), "structural")
    expect_equal(ape(f, "y1", "x")$estimate, a$estimate)
    if (mg %in% c("poisson", "negbin")) {
      expect_error(cf_ape(f, "y1", "x", hold = "control"), "Gaussian link")
      next
    }
    rho <- b[["cfx1:rho"]]
    m <- eta + sig * rho * f$first_stage$nu
    s2 <- sqrt(sig^2 * (1 - rho^2) + sdb^2)
    ac <- cf_ape(f, "y1", "x", hold = "control")
    expect_equal(ac$estimate, closed(m, s2), tolerance = 1e-8,
                 label = paste(mg, "conditional APE"))
    expect_true(all(is.finite(ac$std.error) & ac$std.error > 0))
    expect_match(attr(ac, "note"), "not structural")
    if (mg == "probit") {
      # brute force: the probabilities by 80-node Gauss-Hermite quadrature in
      # the random effect, central difference in x
      P <- function(e, sc) vapply(e, function(ei)
        sum(gh$w * stats::pnorm((ei + sqrt(2) * sdb * gh$x) / sc)) / sqrt(pi), 0)
      h <- 1e-5
      bs <- mean((P(eta + bx * h, 1) - P(eta - bx * h, 1)) / (2 * h))
      bc <- mean((P(m + bx * h, sqrt(1 - rho^2)) - P(m - bx * h, sqrt(1 - rho^2))) / (2 * h))
      expect_equal(a$estimate, bs, tolerance = 1e-6)
      expect_equal(ac$estimate, bc, tolerance = 1e-6)
      # the two effects differ (the test can tell them apart)
      expect_gt(abs(a$estimate - ac$estimate), 1e-4)
    }
  }
})

test_that("Model D: the bootstrap replications resample whole entities", {
  skip_on_cran()   # 2.7 s in CRAN mode
  skip_if_not_installed("testthat", "3.2.0")
  # The data sets that .cfcop_bootstrap() hands to the first stage are
  # recorded: each must consist of N entities with new ids 1..N, every one an
  # intact copy of all rows of one entity of the estimation sample.
  d <- panel_cfcop_sim(N = 40, T = 4, margins = "gaussian", rho_x = 0.4,
                       e_dist = "exponential", unbalanced = TRUE, seed = 91)
  expect_gt(length(unique(table(d$id))), 1L)
  seen <- list()
  prepare <- .cfcop_prepare
  testthat::local_mocked_bindings(.cfcop_prepare = function(data, spec) {
    seen[[length(seen) + 1L]] <<- data
    prepare(data, spec)
  }, .package = "PanelAI")
  # (three replications on CRAN, five under NOT_CRAN)
  B <- if (dc_full()) 5L else 3L
  bfit <- function(...) cf_fit(d, "gaussian", instruments = "q", vcov = "bootstrap", B = B,
                               n_starts = c(margin = 1), ...)
  f <- bfit(control = rc_ctl)
  expect_length(seen, B + 1L)
  expect_identical(dim(f$boot), c(B, length(coef(f))))
  expect_identical(attr(f$boot, "n_failed"), 0L)
  orig <- f$prep$data
  vars <- setdiff(names(orig), "id")
  expect_true(all(c("time", "y1", "x", "z", "q") %in% vars))
  key <- function(dd) vapply(split(dd[, vars, drop = FALSE], dd$id), function(blk)
    paste(format(unlist(blk, use.names = FALSE), digits = 17), collapse = "|"), "")
  k0 <- key(orig)
  N <- length(k0)
  expect_identical(N, 40L)
  expect_false(anyDuplicated(k0) > 0L)
  Ti0 <- as.integer(table(orig$id))
  picks <- lapply(seq_len(B), function(b) {
    db <- seen[[b + 1L]]
    expect_identical(sort(unique(as.integer(db$id))), seq_len(N))
    pk <- match(key(db), k0)
    expect_false(anyNA(pk), label = paste("replication", b, "has intact entities"))
    expect_identical(as.integer(table(db$id)), Ti0[pk])
    expect_identical(nrow(db), sum(Ti0[pk]))
    expect_false(anyDuplicated(db[, c("id", "time")]) > 0L)
    # with replacement
    expect_true(anyDuplicated(pk) > 0L)
    pk
  })
  expect_identical(length(unique(picks)), B)
  # a replication is the whole procedure on its sample: the first stage, the
  # ranks and the estimation rerun on the resampled entities (measured: 3e-7;
  # the replication is 0.6 away from the full-sample estimate)
  fb <- suppressWarnings(suppressMessages(
    panel_cfcop(y1 ~ x + z, seen[[2L]], id = "id", time = "time", endog = "x",
                instruments = "q", margins = "gaussian", vcov = "naive",
                n_starts = c(margin = 1), control = c(rc_ctl, list(allow_ties = TRUE)))))
  fr <- names(coef(f))[f$free]
  expect_equal(coef(fb)[fr], f$boot[1L, fr], tolerance = 1e-4)
  expect_gt(max(abs(coef(fb)[fr] - coef(f)[fr])), 1e-3)
  # the draws are reproducible and depend on control$boot_seed only
  n0 <- length(seen)
  f2 <- bfit(control = rc_ctl)
  expect_identical(f2$boot[seq_len(B), ], f$boot[seq_len(B), ])
  expect_identical(seen[n0 + 1L + seq_len(B)], seen[1L + seq_len(B)])
  f3 <- bfit(control = c(rc_ctl, list(boot_seed = 77L)))
  expect_false(isTRUE(all.equal(f3$boot[, fr], f$boot[, fr], check.attributes = FALSE)))
  expect_equal(coef(f3), coef(f))
})

test_that("Model D: fixed = -Inf equals the internal boundary refit", {
  skip_on_cran()   # 1.2 s in CRAN mode
  cmp <- function(f, fu, y) {
    sdn <- paste0(y, ":log_sd_b")
    expect_identical(f$re_boundary, y)
    expect_identical(fu$re_boundary, character(0))
    expect_true(f$regular && fu$regular)
    expect_identical(unname(coef(f)[[sdn]]), -Inf)
    expect_identical(unname(coef(fu)[[sdn]]), -Inf)
    expect_identical(f$free, fu$free)
    expect_false(f$free[[sdn]])
    fin <- names(coef(f)) != sdn
    # measured: identical, or within 6e-11
    expect_equal(coef(fu)[fin], coef(f)[fin], tolerance = 1e-7)
    expect_equal(fu$loglik, f$loglik, tolerance = 1e-9)
    expect_equal(fu$vcov_all$analytic, f$vcov_all$analytic, tolerance = 1e-6)
    expect_equal(fu$vcov_all$naive, f$vcov_all$naive, tolerance = 1e-6)
    expect_true(all(is.finite(sqrt(diag(f$vcov_all$analytic))[f$free])))
  }
  # K = 1, true sd_b = 0 (seed 304: relative sd_b 1e-6 at the interior maximum)
  tr <- panel_cfcop_truth("gaussian", rho_x = 0.4, n_ape = 0)
  tr$natural["y1:sd_b"] <- 0
  d <- panel_cfcop_sim(N = 100, T = 3, margins = "gaussian", rho_x = 0.4, truth = tr, seed = 304)
  f <- cf_fit(d, "gaussian", instruments = "q", vcov = "analytic", n_starts = c(margin = 1),
              control = rc_ctl)
  fu <- cf_fit(d, "gaussian", instruments = "q", vcov = "analytic", n_starts = c(margin = 1),
               control = rc_ctl, fixed = c("y1:log_sd_b" = -Inf))
  cmp(f, fu, "y1")
  bt <- f$est$step1[[1L]]$boundary_test
  expect_true(bt$accepted)
  expect_lt(abs(bt$lr), 1e-6)
  # oracle: without a random effect the Gaussian fit with the Gaussian link is
  # least squares of y on (W, nu): the coefficient of nu is sigma rho and the
  # mean squared residual sigma^2 (1 - rho^2)
  W <- f$prep$W[[1L]]
  ls <- stats::lm.fit(cbind(W, .nu = f$first_stage$nu), f$prep$Y[, 1L])
  g <- ls$coefficients[[".nu"]]
  s2 <- mean(ls$residuals^2)
  expect_equal(unname(coef(f)[paste0("y1:", colnames(W))]), unname(ls$coefficients[colnames(W)]),
               tolerance = 1e-5)
  expect_equal(coef(f, "natural")[["y1:sigma"]], sqrt(s2 + g^2), tolerance = 1e-5)
  expect_equal(coef(f, "natural")[["cfx1:rho"]], g / sqrt(s2 + g^2), tolerance = 1e-5)
  # K = 2 (IFM), true sd_b of the first outcome 0: the random effect of y1 is
  # removed and re:z_12 fixed at 0 in both fits (CRAN time: under
  # NOT_CRAN, 3 s; the K = 1 comparison above is the CRAN test of the refit)
  if (!dc_full()) return(invisible(NULL))
  m <- c("gaussian", "probit")
  tr2 <- panel_cfcop_truth(m, rho_x = c(0.4, 0.3), copula = "gaussian", n_ape = 0)
  tr2$natural["y1:sd_b"] <- 0
  d2 <- panel_cfcop_sim(N = 100, T = 3, margins = m, rho_x = c(0.4, 0.3), copula = "gaussian",
                        truth = tr2, seed = 341)
  fit2 <- function(...) cf_fit(d2, m, instruments = "q", copula = "gaussian", vcov = "analytic",
                               n_starts = c(margin = 1, dep = 1, ml = 1), control = rc_ctl, ...)
  f2 <- fit2()
  fu2 <- fit2(fixed = c("y1:log_sd_b" = -Inf))
  cmp(f2, fu2, "y1")
  expect_false(f2$free[["re:z_12"]])
  expect_identical(unname(coef(f2)[["re:z_12"]]), 0)
  expect_identical(unname(coef(fu2)[["re:z_12"]]), 0)
  expect_true(f2$free[["y2:log_sd_b"]])
})

test_that("Model D: fixed = -Inf equals the internal boundary refit (K = 2, full ML)", {
  skip_on_cran()
  m <- c("gaussian", "probit")
  tr2 <- panel_cfcop_truth(m, rho_x = c(0.4, 0.3), copula = "gaussian", n_ape = 0)
  tr2$natural["y1:sd_b"] <- 0
  d2 <- panel_cfcop_sim(N = 100, T = 3, margins = m, rho_x = c(0.4, 0.3), copula = "gaussian",
                        truth = tr2, seed = 341)
  fit2 <- function(...) cf_fit(d2, m, instruments = "q", copula = "gaussian", vcov = "analytic",
                               n_starts = c(margin = 1, dep = 1, ml = 1), control = rc_ctl, ...)
  f <- fit2(method = "ml")
  fu <- fit2(method = "ml", fixed = c("y1:log_sd_b" = -Inf))
  expect_identical(f$method, "ml")
  expect_identical(f$re_boundary, "y1")
  expect_identical(fu$re_boundary, character(0))
  expect_true(f$regular && fu$regular)
  expect_identical(f$free, fu$free)
  fin <- is.finite(coef(f))
  expect_identical(fin, is.finite(coef(fu)))
  expect_identical(names(coef(f))[!fin], "y1:log_sd_b")
  expect_equal(coef(fu)[fin], coef(f)[fin], tolerance = 1e-7)
  expect_equal(fu$loglik, f$loglik, tolerance = 1e-9)
  expect_equal(fu$vcov_all$analytic, f$vcov_all$analytic, tolerance = 1e-6)
  # full ML is at least the joint likelihood at the IFM estimate
  fi <- fit2()
  expect_gte(f$loglik, fi$loglik - 1e-6)
})

test_that("Model D: K = 2 IFM assembly: step-1 blocks, structural period copula, full ML", {
  skip_on_cran()   # 1.9 s in CRAN mode
  k2 <- rc_k2()
  f <- k2$fit
  expect_true(f$regular)
  expect_identical(f$method, "ifm")
  expect_identical(f$vcov_type, "analytic")
  # Step 1 of outcome k is the K = 1 Model D fit of that outcome, and D is
  # block lower-triangular, so the IFM influence functions of the step-1
  # parameters (two-step terms included) are those of the K = 1 fits.
  # Measured: coefficients 8e-16, influence 5e-10 (of 13 to 25), variance 9e-8.
  for (k in 1:2) {
    y <- paste0("y", k)
    f1 <- cf_fit(k2$d, k2$m[k], f = stats::as.formula(paste(y, "~ x + z")), instruments = "q",
                 vcov = "analytic", n_starts = c(margin = 1), control = rc_ctl)
    n1 <- sub("^cfx1:", paste0("cfx", k, ":"), names(coef(f1)))
    expect_true(all(n1 %in% names(coef(f))))
    expect_equal(unname(coef(f)[n1]), unname(coef(f1)), tolerance = 1e-8)
    expect_lt(max(abs(f$influence[, n1] - f1$influence)) / max(abs(f1$influence)), 1e-6)
    expect_equal(unname(f$vcov_all$analytic[n1, n1]), unname(f1$vcov_all$analytic),
                 tolerance = 1e-5)
    expect_equal(unname(f$vcov_all$naive[n1, n1]), unname(f1$vcov_all$naive), tolerance = 1e-5)
    # the two-step terms matter for this block (the comparison is not of zeros)
    expect_gt(max(abs(f$influence[, n1] - f$influence_naive[, n1])), 0.1)
  }
  # step-2 parameters have their own influence functions
  n2 <- c("re:z_12", "cop12:z_rho")
  expect_true(all(f$free[n2]))
  expect_true(all(apply(f$influence[, n2], 2L, stats::sd) > 0))
  # Structural period copula: with Gaussian links and a
  # Gaussian period copula given the control, the (U_1, U_2) margin of the
  # vine is Gaussian with correlation r1 r2 + r12.v sqrt((1 - r1^2)(1 - r2^2)).
  nat <- coef(f, "natural")
  r1 <- nat[["cfx1:rho"]]
  r2 <- nat[["cfx2:rho"]]
  rt <- nat[[grep("^cop12:", names(nat))]]
  dp <- dependence(f, interval = "closed")
  ts <- dp[dp$measure == "tau" & grepl("structural period copula", dp$pair), ]
  expect_identical(nrow(ts), 1L)
  expect_equal(ts$estimate, (2 / pi) * asin(r1 * r2 + rt * sqrt((1 - r1^2) * (1 - r2^2))),
               tolerance = 1e-8)
  expect_true(is.finite(ts$std.error) && ts$std.error > 0)
  tg <- dp[dp$measure == "tau" & grepl("given the control", dp$pair), ]
  expect_equal(tg$estimate, (2 / pi) * asin(rt), tolerance = 1e-8)
  tl <- dp[dp$measure == "tau" & grepl("endogeneity link", dp$pair), ]
  expect_equal(sort(tl$estimate), sort((2 / pi) * asin(c(r1, r2))), tolerance = 1e-8)
  # Full ML as an oracle of the IFM variance. In this design (Gaussian margins,
  # links and period copula, the same regressors with their Mundlak means in
  # both equations, balanced panel) the joint law of (y1, y2) given the control
  # factors into the margin of one outcome and a conditional law whose
  # parameters vary freely, so the IFM estimate is the ML estimate. The two
  # variances come from different code: IFM stacks the step-1 and step-2
  # estimating functions with a block-triangular Godambe matrix, ML uses the
  # joint scores and Hessian. Measured: coefficients within 6e-7 standard
  # errors, log-likelihoods within 6e-14, standard errors within 1.1e-7
  # (relative). CRAN time: the full-ML fit runs under NOT_CRAN
  # (CRAN keeps the assembly of the IFM fit above, checked against the K = 1
  # fits and the closed form of the structural copula).
  if (!dc_full()) return(invisible(NULL))
  fm <- cf_fit(k2$d, k2$m, instruments = "q", copula = "gaussian", method = "ml",
               vcov = "analytic", n_starts = c(margin = 1, dep = 1, ml = 1), control = rc_ctl)
  expect_true(fm$regular)
  expect_identical(fm$method, "ml")
  expect_true(all(f$free) && all(fm$free))
  se <- sqrt(diag(f$vcov_all$analytic))
  expect_equal(fm$loglik, f$loglik, tolerance = 1e-8)
  expect_lt(max(abs(coef(fm) - coef(f)) / se), 1e-3)
  expect_lt(max(abs(sqrt(diag(fm$vcov_all$analytic)) / se - 1)), 1e-3)
  expect_lt(max(abs(sqrt(diag(fm$vcov_all$naive)) / sqrt(diag(f$vcov_all$naive)) - 1)), 1e-3)
  expect_lt(max(abs(stats::cov2cor(fm$vcov_all$analytic) - stats::cov2cor(f$vcov_all$analytic))),
            1e-3)
})

test_that("Model D: the E2 influence function against the jackknife, with and without Bx", {
  skip_on_cran()
  # Reference computation at N = 100: the analytic two-step influence of
  # E2 (the spline columns depend on the first stage through
  # the within residual, term Bx of phiPi) against the delete-one-entity
  # jackknife of the whole procedure. Measured (seed 306): SE ratio analytic /
  # jackknife 0.954 (y1:x), 0.983 (y1:z), influence correlation 0.99; without
  # the Bx term 1.96 and 1.80, relative distance of the influences 1.08 and
  # 0.98 against 0.15 and 0.13.
  d <- panel_cfcop_sim(N = 100, T = 3, margins = "gaussian", rho_x = 0.5,
                       e_dist = "exponential", seed = 306)
  f <- cf_fit(d, "gaussian", instruments = "q", flexible_control = TRUE, vcov = "analytic",
              n_starts = c(margin = 1), control = rc_ctl)
  expect_identical(f$estimator, "E2")
  expect_true(f$regular)
  jk <- rc_jack(f)
  expect_identical(sum(stats::complete.cases(jk)), 100L)
  nm <- c("y1:x", "y1:z")
  nm2 <- c("y1:mean.x", "y1:mean.z", "y1:log_sigma", "y1:log_sd_b")
  full <- rc_jack_cmp(f, jk, c(nm, nm2))
  # the terms of the influence function (reported scale)
  inf <- f$inf
  est <- f$est
  expect_false(is.null(inf$Bx))
  dn <- unname(f$mods$map_j[f$mods$jm$layout$name[est$idx]])
  rep_infl <- function(M) {
    I <- sweep(M %*% t(inf$Dinv), 2L, est$sc[est$idx], "/")
    colnames(I) <- dn
    I
  }
  expect_equal(rep_infl(est$G + inf$phiF + inf$phiPi)[, c(nm, nm2)], f$influence[, c(nm, nm2)],
               tolerance = 1e-10)
  nobx <- rc_jack_cmp(f, jk, nm, rep_infl(est$G + inf$phiF + .cfcop_phiPi(inf$A, NULL, f$prep)))
  naive <- rc_jack_cmp(f, jk, nm, f$influence_naive)
  message("Summary: Model D E2: analytic / jackknife SE ", rc_fmt(full$ratio), "; correlation ",
          rc_fmt(full$cor), "; without Bx: SE ratio ", rc_fmt(nobx$ratio),
          ", distance ", rc_fmt(nobx$rms), " (with Bx ", rc_fmt(full$rms[nm]),
          "); naive ", rc_fmt(naive$ratio))
  expect_true(all(abs(full$ratio[nm] - 1) < 0.1))
  expect_true(all(full$cor[nm] > 0.97))
  expect_true(all(full$rms[nm] < 0.25))
  expect_true(all(full$ratio[nm2] > 0.8 & full$ratio[nm2] < 1.15))
  expect_true(all(full$cor[nm2] > 0.9))
  # without the Bx term, and without any two-step term, the
  # influence functions are far from the jackknife
  expect_true(all(abs(nobx$ratio - 1) > 0.3))
  expect_true(all(nobx$rms > 3 * full$rms[nm]))
  expect_true(all(naive$ratio < 0.8))
  expect_true(all(naive$rms > 3 * full$rms[nm]))
})

test_that("Model D: the K = 2 IFM influence functions against the jackknife", {
  skip_on_cran()
  # Reference computation at N = 60: (gaussian, gaussian) margins, Gaussian
  # links and period copula, 60 refits of the whole two-step procedure.
  # Measured: SE ratio analytic / jackknife 0.89 to 1.01 and correlation at
  # least 0.977 for every parameter except the Mundlak coefficients of the
  # control (mean.nu: 0.77 and 0.69, correlation 0.90 and 0.75; these
  # converge slowly, 0.82 to 0.93 at N = 200 in the reference computation).
  k2 <- rc_k2()
  f <- k2$fit
  jk <- rc_jack(f)
  expect_identical(sum(stats::complete.cases(jk)), 60L)
  fr <- names(coef(f))[f$free]
  expect_length(fr, 20L)
  cmp <- rc_jack_cmp(f, jk, fr)
  naive <- rc_jack_cmp(f, jk, fr, f$influence_naive)
  mn <- grepl("mean\\.nu$", fr)
  main <- c("y1:x", "y1:z", "y2:x", "y2:z", "y1:log_sigma", "y2:log_sigma", "cfx1:z_rho",
            "cfx2:z_rho", "cop12:z_rho")
  message("Summary: Model D K = 2 IFM: analytic / jackknife SE ", rc_fmt(cmp$ratio),
          "; minimal correlation without mean.nu ", sprintf("%.3f", min(cmp$cor[!mn])))
  expect_true(all(abs(cmp$ratio[main] - 1) < 0.1))
  expect_true(all(cmp$ratio[!mn] > 0.85 & cmp$ratio[!mn] < 1.1))
  expect_true(all(cmp$cor[!mn] > 0.95))
  expect_true(all(cmp$ratio[mn] > 0.6 & cmp$ratio[mn] < 1.1))
  # the two-step terms: for the coefficients of x and z the naive influence
  # is 3.3 to 4.3 times as far from the jackknife as the analytic one
  # (relative distances 0.29 to 0.41 against 0.08 to 0.10)
  xz <- c("y1:x", "y1:z", "y2:x", "y2:z")
  expect_true(all(cmp$rms[xz] < 0.15))
  expect_true(all(naive$rms[xz] > 2.5 * cmp$rms[xz]))
  # the rank term phiF shows in the scale and link parameters: distances 0.05
  # and 0.04 (log_sigma), 0.12 and 0.15 (links); without phiF 0.13, 0.17, 0.25
  # and 0.31
  expect_true(all(cmp$rms[c("y1:log_sigma", "y2:log_sigma")] < 0.09))
  expect_true(all(cmp$rms[c("cfx1:z_rho", "cfx2:z_rho")] < 0.2))
  # The dependence step (re:z_12 and the period copula given the control):
  # the IFM influence uses the cross block of the Godambe matrix (the effect
  # of the step-1 estimates on step 2). Without it the influence is 3.2 and
  # 6.1 times as far from the jackknife (0.38 and 0.41 against 0.12 and 0.07;
  # correlation 0.93 and 0.91 against 0.997 and 0.998).
  n2 <- c("re:z_12", "cop12:z_rho")
  inf <- f$inf
  est <- f$est
  dn <- unname(f$mods$map_j[f$mods$jm$layout$name[est$idx]])
  w <- which(est$om_free[est$idx])
  expect_identical(dn[w], n2)
  Dbd <- est$D
  expect_gt(max(abs(Dbd[w, -w])), 0)
  Dbd[w, -w] <- 0
  Ibd <- sweep((est$G + inf$phiF + inf$phiPi) %*% t(solve(Dbd)), 2L, est$sc[est$idx], "/")
  colnames(Ibd) <- dn
  bd <- rc_jack_cmp(f, jk, n2, Ibd)
  expect_true(all(cmp$rms[n2] < 0.2))
  expect_true(all(cmp$cor[n2] > 0.99))
  expect_true(all(bd$rms > 2.5 * cmp$rms[n2]))
  expect_true(all(bd$cor < 0.96))
})

test_that("Model D: size of T1 and T2 (reduced), power under the wrong link", {
  skip_on_cran()
  # Reference run (N = 500, R = 200: rejection 0.060 for T1, 0.055 for T2) at
  # N = 200, R = 60: Gaussian margin, T = 3, exponential innovations, design
  # within_exact; T1 on E4 with the analytic variance, T2 on E4 against E2
  # with the stacked influence functions. Measured over 150 replications of
  # this design: 8 rejections of each test at 5%, mean statistic 1.08; over
  # the 60 of this test: 4 (T1) and 3 (T2), mean statistic 1.05, KS p 0.34
  # and 0.45. Bounds for R = 60: at most 7 rejections
  # (P(Bin(60, 0.05) >= 8) = 0.012), mean statistic in [0.6, 1.5]
  # (chi-square(1): 1, standard error 0.26), Kolmogorov-Smirnov p-value of the
  # p-values above 0.01.
  one <- function(design, seed) {
    d <- panel_cfcop_sim(N = 200, T = 3, margins = "gaussian", rho_x = 0.5, design = design,
                         e_dist = "exponential", seed = seed)
    f4 <- cf_fit(d, "gaussian", instruments = "q", include_instruments = TRUE,
                 vcov = "analytic", n_starts = c(margin = 1), control = rc_ctl)
    f2 <- cf_fit(d, "gaussian", instruments = "q", flexible_control = TRUE, vcov = "analytic",
                 n_starts = c(margin = 1), control = rc_ctl)
    t1 <- cf_test(f4)
    t2 <- cf_test(f4, f2, type = "hausman")
    # the statistics by hand: T1 with the analytic two-step variance (and with
    # the naive one, for comparison), T2 with the variance of the difference
    # of the stacked influence functions
    bq <- coef(f4)[["y1:q"]]
    dif <- f4$influence[, "y1:x"] - f2$influence[, "y1:x"]
    N <- length(dif)
    c(s1 = t1$table$statistic, p1 = t1$table$p.value, s2 = t2$table$statistic,
      p2 = t2$table$p.value, regular = f4$regular && f2$regular, vd = t2$V_diff[1L, 1L],
      b4 = coef(f4)[["y1:x"]], b2 = coef(f2)[["y1:x"]],
      w1 = bq^2 / f4$vcov_all$analytic["y1:q", "y1:q"],
      w1n = bq^2 / f4$vcov_all$naive["y1:q", "y1:q"],
      w2 = (coef(f4)[["y1:x"]] - coef(f2)[["y1:x"]])^2 / (sum(dif^2) / (N * (N - 1))))
  }
  R <- 60L
  res <- t(vapply(seq_len(R), function(r) one("within_exact", 70000L + r), numeric(11)))
  expect_true(all(res[, "regular"] == 1))
  expect_true(all(is.finite(res)))
  expect_true(all(res[, "vd"] > 0))
  expect_equal(res[, "s1"], res[, "w1"], tolerance = 1e-10)
  expect_equal(res[, "s2"], res[, "w2"], tolerance = 1e-10)
  # The naive variance would give another statistic, but nearly the same size
  # in this design (measured: 4 rejections, mean statistic 1.15): the size
  # check alone does not tell the two variances apart, the identity above does.
  expect_gt(stats::median(abs(res[, "w1n"] / res[, "w1"] - 1)), 0.02)
  rej <- colSums(res[, c("p1", "p2")] < 0.05)
  ks <- c(suppressWarnings(stats::ks.test(res[, "p1"], "punif")$p.value),
          suppressWarnings(stats::ks.test(res[, "p2"], "punif")$p.value))
  message(sprintf(paste0("Summary: Model D T1/T2 size (R = %d): rejections at 5%% T1 %d, T2 %d; mean ",
                         "statistic %.2f, %.2f; KS p %.2f, %.2f; T1 with the naive variance: ",
                         "%d rejections, mean statistic %.2f"), R, rej[[1L]], rej[[2L]],
                  mean(res[, "s1"]), mean(res[, "s2"]), ks[1L], ks[2L],
                  sum(res[, "w1n"] > stats::qchisq(0.95, 1)), mean(res[, "w1n"])))
  expect_lte(rej[["p1"]], 7)
  expect_lte(rej[["p2"]], 7)
  expect_gt(mean(res[, "s1"]), 0.6)
  expect_lt(mean(res[, "s1"]), 1.5)
  expect_gt(mean(res[, "s2"]), 0.6)
  expect_lt(mean(res[, "s2"]), 1.5)
  expect_true(all(ks > 0.01))
  # Power: in the wrong-link design (the disturbance
  # depends on the squared within residual) both tests reject, E4 is far from
  # the true coefficient 0.5 and E2 is not. Measured over 6 replications: 5
  # rejections of each test at 5% (statistics 3.3 and 11 to 52; 2.9 and 11 to
  # 63), E4 2.6 to 5.1, E2 0.48 to 0.67.
  pw <- t(vapply(1:6, function(r) one("wrong_link", 71000L + r), numeric(11)))
  expect_true(all(pw[, "regular"] == 1))
  expect_gte(sum(pw[, "p1"] < 0.05), 4)
  expect_gte(sum(pw[, "p2"] < 0.05), 4)
  expect_gt(stats::median(pw[, "s1"]), 8)
  expect_gt(stats::median(pw[, "s2"]), 8)
  expect_true(all(pw[, "b4"] > 1.5))
  expect_lt(abs(mean(pw[, "b2"]) - 0.5), 0.15)
})
