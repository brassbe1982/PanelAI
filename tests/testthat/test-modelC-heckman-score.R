# Model C: the analytic score of the probit `heckman` model at extreme loadings. It was NaN
# when the natural loading kappa was close to its
# bound (|kappa| >= 19, bound 20). Cause (src/period.h, logrect()): at a
# far-tail quadrature node of the random effect the wave-1 index
# x'pi + kappa b is extreme, the cells of the K = 3 pivot integral are
# subnormal numbers (below 1 / DBL_MAX = 5.6e-309), and the tangent of their
# logarithm, formed as (1 / r) * dr, was Inf. The node has a negligible but
# non-zero posterior weight, so the row derivatives E, F, C were -Inf and the
# chain rule in R returned NaN. The tangent is now the quotient dr / r.
# Helpers: helper-dyncop.R.

# One entity, one node (no random effect): three probit periods (wave 1, 2,
# 3) with the indices eta, taken at the engine level. `sp` is any engine spec
# of a probit model with a Gaussian copula; rho is the copula parameter of the
# two pairs.
r103_node <- function(sp, y, eta, rho) {
  s <- sp
  s$N <- 1L
  s$n <- 3L
  s$start <- c(0L, 3L)
  s$pieces <- matrix(c(3L, 0L, 2L, 1L), 1L, 4L)   # block (wave 1, period 3; pivot period 2)
  s$pstart <- c(0L, 1L)
  s$y <- as.numeric(y)
  s$xb <- as.numeric(eta)
  s$lb <- c(1, 1, 1)
  s$cpar <- c(0, rho, rho)
  s$sdb <- 0
  s$lanc <- 0
  s$kap <- matrix(0, 1L, 0L)
  s$zhat <- 0
  s$R <- 1
  s$logdet <- 0
  s
}

test_that("Model C: row derivatives at a far-tail node with subnormal pivot cells = numDeriv", {
  skip_if_not_installed("numDeriv")
  fx <- dc_fix("probit", "gaussian", T = 3, N = 6, seed = 21, initial = "heckman")
  sp <- dc_spec(fx$m, fx$par$pert)
  expect_identical(unname(sp$mtype), unname(.mcop_margin_code[["probit"]]))
  # wave-1 indices of the outermost node at kappa = 19 (no subnormal cell),
  # 19.28 and 19.9 (subnormal cells; -Inf before the fix), both tails
  worst <- 0
  for (y in list(c(0, 1, 0), c(1, 0, 1))) for (e1 in c(28.3248, 28.9241, 30.2899, 33)) {
    sg <- if (y[1L] == 0) 1 else -1
    eta <- sg * c(e1, 1.8169, 1.7624)
    s1 <- r103_node(sp, y, eta, 0.47383)
    o <- .dyncop_loglik_cpp(s1, TRUE)
    lab <- sprintf("y = %s, eta1 = %g", paste(y, collapse = ""), eta[1L])
    expect_true(is.finite(o$ll_i), label = lab)
    expect_identical(o$n_floor, 0L, label = lab)
    expect_true(all(is.finite(c(o$E, o$F, o$C))), label = lab)
    f <- function(v) {
      s2 <- s1
      s2$xb <- v[1:3]
      s2$cpar <- c(0, v[4:5])
      .dyncop_loglik_cpp(s2, FALSE)$ll_i
    }
    gn <- numDeriv::grad(f, c(eta, 0.47383, 0.47383))
    # C[r] belongs to the pair that ends at row r
    ga <- c(o$E, o$C[2:3])
    e <- max(abs(ga - gn) / pmax(1, abs(gn)))
    worst <- max(worst, e)
    expect_lt(e, 1e-6, label = lab)
    # the value is the reference's (the fix changes tangents only)
    expect_lt(abs(o$ll_i - .dyncop_ll_ref(s1)), 1e-9, label = lab)
  }
  message(sprintf("Summary: Model C probit heckman, largest relative error of the node derivatives = %.2e", worst))
})

test_that("Model C: the probit heckman score is finite and = numDeriv at loadings near the bound", {
  skip_on_cran()   # 1.6 s in CRAN mode
  skip_if_not_installed("numDeriv")
  fx <- dc_fix("probit", "gaussian", T = 3, N = 30, seed = 21, initial = "heckman")
  m <- fx$m
  worst <- 0
  for (k in c(19.28, 19.9, -19)) {
    p <- fx$par$pert
    p["w1:kappa"] <- .dyncop_kappa_link(k)
    expect_equal(.dyncop_unpack(p, m)$kappa_h, k, tolerance = 1e-12)
    ad <- .dyncop_adapt(p, m)
    ll <- .dyncop_loglik(p, m, adapt = ad, gradient = TRUE)
    lab <- sprintf("kappa = %g", k)
    expect_true(all(is.finite(ll)), label = lab)
    expect_true(all(is.finite(attr(ll, "scores"))), label = lab)
    expect_true(all(is.finite(attr(ll, "gradient"))), label = lab)
    if (k == 19.28 || dc_full()) {
      gn <- numDeriv::grad(function(q) sum(.dyncop_loglik(q, m, adapt = ad)), p)
      e <- abs(attr(ll, "gradient") - gn) / pmax(1, abs(gn))
      worst <- max(worst, e)
      expect_lt(max(e), 1e-6, label = paste(lab, m$layout$name[which.max(e)]))
    }
  }
  message(sprintf("Summary: Model C probit heckman, largest relative gradient error near the bound = %.2e", worst))
})
