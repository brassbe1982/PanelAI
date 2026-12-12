# Model B compiled likelihood against the pure-R reference, the exported
# fixture values and numerical derivatives. Helpers: helper-mcop.R,
# helper-mcop-fixtures.R.

ll_cpp <- function(p, m, ...) .mcop_loglik(p, m, engine = "cpp", ...)
full_tests <- function() identical(Sys.getenv("NOT_CRAN"), "true")
# fixtures with pivot integrals in every row (K = 2 t, K = 3 discrete pivot):
# full test runs only (they take most of the time)
slow_fixtures <- c(5L, 9L, 11L, 22L, 23L, 25L)
ll_ref <- function(p, m, ...) .mcop_loglik(p, m, engine = "R", ...)

# Analytic gradient against numDeriv::grad of the C++ value (frozen nodes).
grad_err <- function(p, m, ...) {
  ga <- .mcop_gradient(p, m, ...)
  gn <- numDeriv::grad(function(q) sum(ll_cpp(q, m, ...)), p)
  rel <- abs(ga - gn) / pmax(1, abs(gn))
  stats::setNames(rel, names(p))
}

test_that("C++ kernel values equal the R kernel (families, rotations, tails, boundaries)", {
  set.seed(11)
  u <- c(runif(40), 1e-40, 1e-12, 0.5, 1 - 1e-12)
  v <- c(runif(40), 0.3, 1 - 1e-9, 1e-30, 0.999)
  g <- fam_grid()
  g <- rbind(g, data.frame(family = c("independence", "clayton", "frank"),
                           par = c(NA, 1e-11, 1e-9), rotation = 0))
  for (r in seq_len(nrow(g))) {
    cp <- cop_(g$family[r], g$par[r], g$rotation[r], nu = if (g$family[r] == "t") 5)
    a1 <- .mcop_ua(log(u), log1p(-u))
    a2 <- .mcop_ua(log(v), log1p(-v))
    M <- .mcop_kernel_values_cpp(cp, a1, a2)
    lab <- paste(g$family[r], g$par[r], g$rotation[r])
    # log h and log c relative to max(1, |value|): the compiled code has its
    # own exp, log and pnorm, and a value such as log h = -430 differs by a
    # few units in its last place (1e-13 absolute) with another C library or
    # with fused multiply-adds.
    if (g$family[r] != "t") expect_lt(maxabs(M[, "C"], .mcop_C(cp, a1, a2)), 1e-14, label = lab)
    h <- .mcop_h12(cp, a1, a2)
    expect_lt(maxrel(M[, "lh12"], h$lu), 1e-13, label = lab)
    expect_lt(maxrel(M[, "lhc12"], h$ls), 1e-13, label = lab)
    h <- .mcop_h21(cp, a1, a2)
    expect_lt(maxrel(M[, "lh21"], h$lu), 1e-13, label = lab)
    expect_lt(maxrel(M[, "lhc21"], h$ls), 1e-13, label = lab)
    expect_lt(maxrel(M[, "logc"], .mcop_logc(cp, a1, a2)), 1e-12, label = lab)
  }
  # boundary rules of the kernel
  cp <- cop_("clayton", 2, 90)
  a1 <- ua_(c(0, 1, 0.3, 0.3))
  a2 <- ua_(c(0.4, 0.4, 0, 1))
  M <- .mcop_kernel_values_cpp(cp, a1, a2)
  expect_identical(M[, "C"], c(0, 0.4, 0, 0.3))
  expect_identical(M[1:2, "lh12"], c(-Inf, 0))
})

test_that("C++ ll_i equal the exported fixture values (25 fixtures, 87 settings)", {
  vals <- readRDS(test_path("fixtures", "modelB_fixture_values.rds"))
  defs <- mcop_fixture_defs()
  expect_length(vals, 25L)
  n <- 0L
  worst <- 0
  js <- if (full_tests()) seq_along(defs) else setdiff(seq_along(defs), slow_fixtures)
  for (j in js) {
    fx <- mcop_fixture(j)
    for (r in vals[[defs[[j]]$name]]) {
      ll <- ll_cpp(fx$par[[r$label]], fx$m, nq = r$nq, adaptive = r$adaptive,
                   adapt = r$adapt, pivot_rule = r$pivot_rule, share_pivot = FALSE)
      d <- max(abs(as.numeric(ll) - r$ll_i))
      worst <- max(worst, d)
      expect_lt(d, 1e-10, label = paste(defs[[j]]$name, r$label, r$nq, r$adaptive))
      expect_lt(abs(sum(ll) - r$loglik), 1e-9)
      # (n_floor is not compared: with the small-rectangle guard fewer node rows reach
      # the floor than in the exported values)
      n <- n + 1L
    }
  }
  if (full_tests()) expect_identical(n, 87L)
})

test_that("C++ log L and ll_i equal the R reference on every fixture and setting", {
  skip_on_cran()   # the R reference takes several minutes on the K = 3 fixtures
  defs <- mcop_fixture_defs()
  worst <- 0
  for (j in seq_along(defs)) {
    fx <- mcop_fixture(j)
    disc3 <- fx$def$K == 3L && j %in% c(9L, 11L, 23L, 25L)
    for (lab in names(fx$par)) for (q in fx$def$quad) {
      p <- fx$par[[lab]]
      ad <- if (q$adaptive) .mcop_adapt(p, fx$m, engine = "R", pivot_rule = "standard")
      # the stored setting (rule S, as exported) and the default rule D
      rules <- if (!disc3 || lab == "truth") c("standard", "dense") else "standard"
      for (rule in rules) {
        lr <- ll_ref(p, fx$m, nq = q$nq, adaptive = q$adaptive, adapt = ad, pivot_rule = rule)
        lc <- ll_cpp(p, fx$m, nq = q$nq, adaptive = q$adaptive, adapt = ad, pivot_rule = rule,
                     share_pivot = FALSE)
        lab2 <- paste(defs[[j]]$name, lab, q$nq, q$adaptive, rule)
        worst <- max(worst, abs(lr - lc))
        expect_lt(max(abs(lr - lc)), 1e-10, label = lab2)
        expect_lt(abs(sum(lr) - sum(lc)), 1e-10, label = lab2)
        # n_floor counts node rows below 1e-300. Clayton and Gumbel rectangles
        # are accurate to about 1e-15 in absolute value only, so
        # rows of order 1e-300 are rounding noise and the C++ numerics
        # (src/mathfn.h) may put a few of them on the other side of the floor
        # (measured: 161 against 165 on K2_negbin_poisson_gumbel180_unbal);
        # their contribution to log L is below 1e-290.
        nfr <- attr(lr, "n_floor")
        expect_lte(abs(attr(lc, "n_floor") - nfr), max(2, 0.03 * nfr), label = lab2)
      }
    }
  }
  message(sprintf("Summary: Model B C++ against the R reference, max |C++ - R| over the fixtures = %.2e", worst))
})

test_that("the shared pivot integral agrees with the per-node rule", {
  for (j in if (full_tests()) c(11L, 9L, 23L, 25L) else c(11L, 23L)) {
    fx <- mcop_fixture(j, N = if (full_tests()) 25 else 5)
    for (lab in c("truth", "perturbed")) {
      p <- fx$par[[lab]]
      a <- ll_cpp(p, fx$m, nq = 5, adaptive = FALSE, share_pivot = TRUE)
      b <- ll_cpp(p, fx$m, nq = 5, adaptive = FALSE, share_pivot = FALSE)
      expect_lt(max(abs(a - b)), 1e-8, label = paste(fx$def$name, lab))
    }
  }
})

test_that("analytic gradient = numDeriv on every fixture design (both quadrature rules)", {
  skip_if_not_installed("numDeriv")
  defs <- mcop_fixture_defs()
  slow <- c(9L, 11L, 23L, 25L)            # K = 3 with a discrete pivot
  js <- if (full_tests()) seq_along(defs) else c(1L, 4L, 13L, 16L, 21L)
  worst <- 0
  for (j in js) {
    K <- length(defs[[j]]$margins)
    fx <- mcop_fixture(j, N = if (j %in% slow) 4 else 6, T = 3)
    nq <- if (K == 3L) 3L else 5L
    labs <- if (j %in% slow) "perturbed" else c("truth", "perturbed")
    for (lab in labs) for (adaptive in c(FALSE, TRUE)) {
      p <- fx$par[[lab]]
      ad <- if (adaptive) .mcop_adapt(p, fx$m)
      e <- grad_err(p, fx$m, nq = nq, adaptive = adaptive, adapt = ad)
      worst <- max(worst, e)
      expect_lt(max(e), 1e-6, label = paste(defs[[j]]$name, lab, adaptive,
                                            names(e)[which.max(e)]))
    }
  }
  message(sprintf("Summary: Model B analytic gradient against numDeriv, largest relative gradient error = %.2e", worst))
})

test_that("entity scores are the Jacobian of ll_i; rule S and share_pivot = FALSE", {
  skip_if_not_installed("numDeriv")
  fx <- mcop_fixture(16L, N = 6)          # probit / oprobit, Gumbel 90
  p <- fx$par$perturbed
  ll <- ll_cpp(p, fx$m, nq = 5, adaptive = FALSE, gradient = TRUE)
  J <- numDeriv::jacobian(function(q) as.numeric(ll_cpp(q, fx$m, nq = 5, adaptive = FALSE)), p)
  expect_identical(dim(attr(ll, "scores")), dim(J))
  expect_identical(colnames(attr(ll, "scores")), fx$m$layout$name)
  expect_lt(max(abs(attr(ll, "scores") - J) / pmax(1, abs(J))), 1e-6)
  expect_lt(max(abs(attr(ll, "gradient") - colSums(J))), 1e-6)
  # rule S and the per-node pivot rule (K = 3, discrete pivot)
  fx <- mcop_fixture(9L, N = 3, T = 2)
  e <- grad_err(fx$par$truth, fx$m, nq = 2, adaptive = FALSE, pivot_rule = "standard",
                share_pivot = FALSE)
  expect_lt(max(e), 1e-6)
})

test_that("gradient at boundary cases: independence, near-independence, censored and zero rows", {
  skip_if_not_installed("numDeriv")
  # independence copula and diagonal Sigma_b: the gradient is the
  # concatenation of the univariate gradients (the likelihood factorises)
  x <- sim_model(c("tobit", "poisson"), "independence", N = 8, seed = 31)
  md <- .mcop_model_df(x$d, "id", "time", c("y1", "y2"), c("x1", "x2"),
                       c("tobit", "poisson"), copula = "independence", re = "diagonal")
  p <- x$par[md$layout$name]
  g <- .mcop_gradient(p, md, nq = 5, adaptive = FALSE)
  lay <- md$layout
  for (k in 1:2) {
    um <- uni_model(x$d, k, md$margins[k])
    gk <- .mcop_gradient(p[lay$k == k], um, nq = 5, adaptive = FALSE)
    expect_lt(max(abs(g[lay$k == k] - gk)), 1e-10)
  }
  expect_lt(max(grad_err(p, md, nq = 5, adaptive = FALSE)), 1e-6)
  # copula parameters at the first-order expansions and at the
  # Gumbel boundary theta = 1: the score in theta is not zero
  for (cs in list(list("clayton", c("cop12:theta" = 1e-11)),
                  list("frank", c("cop12:theta" = 1e-9)),
                  list("gumbel", c("cop12:theta" = 1 + 1e-12)))) {
    y <- sim_model(c("probit", "gaussian"), cs[[1]], N = 6, seed = 32)
    nat <- .mcop_natural(y$par, y$m)
    nat[names(cs[[2]])] <- cs[[2]]
    p <- .mcop_link(nat, y$m)
    e <- grad_err(p, y$m, nq = 4, adaptive = FALSE)
    expect_lt(max(e), 1e-6, label = cs[[1]])
    # d log L / d theta on the natural scale stays away from zero
    g <- .mcop_gradient(p, y$m, nq = 4, adaptive = FALSE)
    j <- grep("^cop12:", names(g))
    th <- nat[[names(cs[[2]])]]
    dth <- switch(cs[[1]], clayton = th, frank = 1, gumbel = th - 1)
    expect_gt(abs(g[[j]] / dth), 1e-3)
  }
  # mostly censored Tobit rows and zero counts; an unbalanced panel with
  # entities of one period
  z <- sim_model(c("tobit", "negbin"), "clayton", N = 8, seed = 33, unbalanced = TRUE)
  nat <- .mcop_natural(z$par, z$m)
  nat[["y1:(Intercept)"]] <- -2.5
  nat[["y2:(Intercept)"]] <- -2
  pz <- .mcop_link(nat, z$m)
  expect_gt(mean(z$m$Y[, 2] == 0), 0.3)
  for (adaptive in c(FALSE, TRUE)) {
    ad <- if (adaptive) .mcop_adapt(pz, z$m)
    e <- grad_err(pz, z$m, nq = 4, adaptive = adaptive, adapt = ad)
    expect_lt(max(e), 1e-6)
  }
  d1 <- z$d[!(z$d$id %in% 1:3 & z$d$time > 1), ]
  m1 <- .mcop_model_df(d1, "id", "time", c("y1", "y2"), c("x1", "x2"),
                       c("tobit", "negbin"), copula = "clayton")
  expect_true(any(m1$Ti == 1))
  p1 <- z$par[m1$layout$name]
  expect_lt(max(grad_err(p1, m1, nq = 4, adaptive = FALSE)), 1e-6)
  # re = "none" and K = 1
  m0 <- .mcop_model_df(x$d, "id", "time", c("y1", "y2"), c("x1", "x2"),
                       c("tobit", "poisson"), copula = "frank", re = "none")
  p0 <- c(x$par[m0$layout$name[m0$layout$block != "cop"]], "cop12:theta" = 2)
  expect_lt(max(abs(ll_cpp(p0, m0) - ll_ref(p0, m0))), 1e-12)
  expect_lt(max(grad_err(p0, m0)), 1e-6)
  u1 <- uni_model(x$d, 1, "tobit")
  pu <- x$par[u1$layout$name]
  expect_lt(max(abs(ll_cpp(pu, u1, nq = 7, adaptive = FALSE) -
                      ll_ref(pu, u1, nq = 7, adaptive = FALSE))), 1e-12)
  expect_lt(max(grad_err(pu, u1, nq = 7, adaptive = FALSE)), 1e-6)
})

test_that("gradient of a t vine with a discrete pivot (nested pivot integrals, nu)", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  # (d, d) rows inside the pivot integral need the t rectangle of tree 2:
  # nested quadrature, slow, so few rows and selected directions
  x <- sim_model(c("probit", "probit", "poisson"), "t", pivot = 3, N = 3, T = 2,
                 seed = 34, cre = FALSE)
  p <- x$par[x$m$layout$name]
  ga <- .mcop_gradient(p, x$m, nq = 2, adaptive = FALSE)
  f <- function(q) sum(ll_cpp(q, x$m, nq = 2, adaptive = FALSE))
  for (j in c(1L, grep("^re:|^cop", names(p)))) {
    gn <- numDeriv::grad(function(h) f(replace(p, j, p[j] + h)), 0)
    expect_lt(abs(ga[j] - gn) / max(1, abs(gn)), 1e-6, label = names(p)[j])
  }
  y <- sim_model(c("probit", "probit", "poisson"), "t", pivot = 3, N = 2, T = 1,
                 seed = 35, cre = FALSE)
  py <- y$par[y$m$layout$name]
  expect_lt(max(abs(ll_cpp(py, y$m, nq = 2, adaptive = FALSE, share_pivot = FALSE) -
                      ll_ref(py, y$m, nq = 2, adaptive = FALSE))), 1e-10)
})

test_that("the C++ mode search agrees with the reference search", {
  for (j in c(1L, 8L, 20L)) {
    fx <- mcop_fixture(j, N = 8)
    p <- fx$par$perturbed
    ac <- .mcop_adapt(p, fx$m, engine = "cpp")
    ar <- .mcop_adapt(p, fx$m, engine = "R")
    expect_identical(ac$n_fallback, 0L)
    expect_lt(max(abs(ac$zhat - ar$zhat)), 1e-5)
    expect_lt(max(abs(ac$R - ar$R)), 1e-4)
    nq <- if (fx$def$K == 3L) 3L else 5L
    expect_lt(max(abs(ll_cpp(p, fx$m, nq = nq, adapt = ac) - ll_cpp(p, fx$m, nq = nq, adapt = ar))),
              1e-5)
  }
})

test_that("small rectangles away from 0 keep their accuracy (R and C++)", {
  cps <- list(cop_("clayton", 2), cop_("clayton", 2, 180), cop_("gumbel", 3, 90),
              cop_("frank", 5), cop_("gaussian", 0.6))
  lo1 <- c(0.97, 0.97, 0.97, 0.3, 0.97)
  d1 <- c(1e-6, 1e-8, 1e-9, 1e-9, 1e-9)
  up1 <- lo1 + d1
  d1 <- up1 - lo1
  lo2 <- c(0.95, 0.95, 0.95, 0.6, 0.95)
  up2 <- c(0.96, 0.96, 0.96, 0.6 + 1e-3, 0.951)
  A <- function(u) ua_(u)
  # The same arguments with the normal scores of the compiled code
  # (qnorm of the smaller tail, src/mathfn.h), for the R reference.
  Ac <- function(u) {
    a <- ua_(u)
    lo <- a$lu < a$ls
    q <- .mcop_mathfn_cpp(6L, ifelse(lo, a$lu, a$ls), 0)[, 1]
    a$z <- pmin(pmax(ifelse(lo, q, -q), -37.5), 37.5)
    a
  }
  for (cp in cps) {
    # reference: midpoint rule for the integral over the narrow coordinate 1
    # of P(U2 in (lo2, up2] | U1 = u) (relative error of order d1^2)
    mid <- A(lo1 + d1 / 2)
    ref <- d1 * (exp(.mcop_h21(cp, mid, A(up2))$lu) - exp(.mcop_h21(cp, mid, A(lo2))$lu))
    lr <- .mcop_logrect(cp, A(lo1), A(up1), A(lo2), A(up2))
    # (the integral is taken on the normal-score scale, whose relative accuracy
    # for a cell of width d is about 1e-16 |z| / dz: up to 4e-8 at d = 1e-9)
    expect_lt(max(abs(exp(lr) / ref - 1)), 1e-7, label = cp$family)
    four <- .mcop_C(cp, A(up1), A(up2)) - .mcop_C(cp, A(lo1), A(up2)) -
      .mcop_C(cp, A(up1), A(lo2)) + .mcop_C(cp, A(lo1), A(lo2))
    expect_gt(max(abs(four / ref - 1)), 1e-7)       # the unguarded combination
    # The compiled code has the same accuracy. It computes the normal scores
    # of the cell limits itself, and their last bit can differ from R's
    # qnorm (contraction to fused multiply-adds, C library): one unit in the
    # last place of z changes a cell of width 1e-9 at u = 0.3 by 3.9e-8.
    lc <- .mcop_logrect_values_cpp(cp, A(lo1), A(up1), A(lo2), A(up2))
    expect_lt(max(abs(exp(lc) / ref - 1)), 1e-7, label = cp$family)
    # With the same normal scores, the compiled code equals the R reference.
    lrc <- .mcop_logrect(cp, Ac(lo1), Ac(up1), Ac(lo2), Ac(up2))
    expect_lt(max(abs(lc - lrc)), 1e-12, label = cp$family)
  }
  # cells at the origin or large cells take the four-term combination unchanged
  cp <- cop_("clayton", 2)
  lr <- .mcop_logrect(cp, A(c(0, 0.2)), A(c(0.3, 0.6)), A(c(0, 0.1)), A(c(0.4, 0.9)))
  four <- .mcop_C(cp, A(c(0.3, 0.6)), A(c(0.4, 0.9))) - .mcop_C(cp, A(c(0, 0.2)), A(c(0.4, 0.9))) -
    .mcop_C(cp, A(c(0.3, 0.6)), A(c(0, 0.1))) + .mcop_C(cp, A(c(0, 0.2)), A(c(0, 0.1)))
  expect_identical(lr, log(four))
})

test_that("K = 3 cells of discrete margins (joint_prob): compiled kernel = R reference", {
  set.seed(17)
  n <- 12
  u1 <- c(0, 0, runif(n - 4), 0.3, 0.6)
  cell <- function(lo, w) mc_disc(lo, pmin(lo + w, 1))
  mA <- cell(u1, c(1, runif(n - 2, 0.05, 0.5), 1))
  mB <- cell(rev(u1), runif(n, 0.05, 0.7))
  mP <- cell(c(0, runif(n - 1, 0, 0.7)), c(runif(n - 1, 0.05, 0.3), 1))
  vines <- list(
    list(c12 = cop_("gaussian", 0.5), c23 = cop_("gaussian", -0.4), c13 = cop_("gaussian", 0.2)),
    list(c12 = cop_("clayton", 1.5), c23 = cop_("gumbel", 1.6, 180), c13 = cop_("frank", -2)),
    list(c12 = cop_("independence"), c23 = cop_("clayton", 2, 90), c13 = cop_("independence")),
    list(c12 = cop_("independence"), c23 = cop_("independence"), c13 = cop_("independence")))
  for (v in vines) {
    r <- .mcop_logl3(v, mA, mB, mP)
    cc <- .mcop_logl3_values_cpp(v, mA, mB, mP, threads = 1L)
    expect_lt(max(abs(cc - r)), 1e-11, label = v$c23$family)
  }
  skip_on_cran()
  tv <- list(c12 = cop_("t", 0.5, nu = 6), c23 = cop_("t", -0.3, nu = 6),
             c13 = cop_("t", 0.2, nu = 7))
  i <- 1:4
  sub <- function(m) .mcop_margin_sub(m, i)
  expect_lt(max(abs(.mcop_logl3_values_cpp(tv, sub(mA), sub(mB), sub(mP), threads = 2L) -
                      .mcop_logl3(tv, sub(mA), sub(mB), sub(mP)))), 1e-11)
})
