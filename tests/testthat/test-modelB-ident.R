# Model B: identification with one period (through the internal likelihood) and
# kernel derivatives through the analytic gradient of one-row likelihoods.

test_that("T = 1, two probits, Gaussian copula: three flat directions", {
  skip_on_cran()   # about 30 s (1600 nodes per row)
  d <- panel_mcopula_sim(N = 300, T = 1, margins = c("probit", "probit"), seed = 20)
  W <- cbind(`(Intercept)` = 1, x1 = d$x1, x2 = d$x2)
  m <- .mcop_model(as.matrix(d[, c("y1", "y2")]), list(W, W), d$id, c("probit", "probit"),
                   copula = "gaussian", nq = 40L, adaptive = FALSE)
  lay <- m$layout
  expect_identical(nrow(lay), 10L)
  sv3 <- function(par) {
    S <- attr(.mcop_loglik(par, m, gradient = TRUE), "scores")
    S <- sweep(S, 2L, sqrt(colSums(S^2)), "/")
    sv <- svd(S)$d
    sum(sv < 1e-6 * max(sv))
  }
  p1 <- stats::setNames(c(-0.3, 0.6, -0.4, log(0.9), 0.2, 0.4, -0.3, log(0.6),
                          atanh(0.5), atanh(0.4)), lay$name)
  p2 <- stats::setNames(c(0.2, -0.5, 0.3, log(1.4), -0.1, 0.2, 0.5, log(1.1),
                          atanh(-0.2), atanh(0.3)), lay$name)
  expect_identical(sv3(p1), 3L)
  expect_identical(sv3(p2), 3L)
  # (ii) equal likelihood at two points with the same gamma_k/s_k and the
  # same (sigma_b12 + rho)/(s1 s2)
  nat <- function(p) {
    sd <- exp(p[c(4, 8)])
    s <- sqrt(1 + sd^2)
    list(g1 = p[1:3] / s[1], g2 = p[5:7] / s[2],
         c = (tanh(p[9]) * sd[1] * sd[2] + tanh(p[10])) / (s[1] * s[2]))
  }
  a <- nat(p1)
  sd2 <- c(0.7, 0.8)
  s2 <- sqrt(1 + sd2^2)
  r2 <- 0.1
  rho2 <- a$c * s2[1] * s2[2] - r2 * sd2[1] * sd2[2]
  expect_lt(abs(rho2), 1)
  q <- c(a$g1 * s2[1], log(sd2[1]), a$g2 * s2[2], log(sd2[2]), atanh(r2), atanh(rho2))
  names(q) <- lay$name
  expect_equal(nat(q)$c, a$c)
  expect_lt(abs(sum(.mcop_loglik(p1, m)) - sum(.mcop_loglik(q, m))), 1e-8)
})

test_that("kernel derivatives through one-row likelihoods (families, rotations, tails)", {
  skip_on_cran()   # about 40 s
  skip_if_not_installed("numDeriv")
  grid <- fam_grid()
  rows <- data.frame(y1 = c(0.3, 4.5, -5), y2 = c(1, 0, 1), y3 = c(-0.2, 3.9, -4.2))
  worst <- 0
  for (i in seq_len(nrow(grid))) {
    fam <- grid$family[i]
    for (mg in list(c("gaussian", "probit"), c("probit", "probit"), c("gaussian", "gaussian"))) {
      Y <- cbind(rows$y1, if (mg[2] == "probit") rows$y2 else rows$y3)
      if (mg[1] == "probit") Y[, 1] <- rows$y2[c(2, 3, 1)]
      colnames(Y) <- c("a", "b")
      W <- matrix(1, 3, 1, dimnames = list(NULL, "(Intercept)"))
      m <- .mcop_model(Y, list(W, W), 1:3, mg, copula = fam, rotation = grid$rotation[i],
                       re = "none")
      lay <- m$layout
      nat <- c(0.2, if (mg[1] == "gaussian") 1.1, -0.3, if (mg[2] == "gaussian") 0.8,
               grid$par[i], if (fam == "t") 6)
      names(nat) <- lay$natural
      par <- .mcop_link(nat, m)
      g <- attr(.mcop_loglik(par, m, gradient = TRUE), "gradient")
      num <- numDeriv::grad(function(p) sum(.mcop_loglik(p, m)), par)
      tol <- if (fam == "t") 1e-5 else 1e-7
      err <- max(abs(g - num) / pmax(1, abs(num)))
      worst <- max(worst, err)
      expect_lt(err, tol, label = paste(fam, grid$par[i], grid$rotation[i], paste(mg, collapse = "/")))
    }
  }
  message(sprintf("Summary: Model B kernel derivatives against numDeriv, largest relative gradient error = %.2e", worst))
})
