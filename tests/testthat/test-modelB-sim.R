# Model B simulator: structure, reproducibility and the simulated latent
# dependence and shares.

test_that("panel_mcopula_sim: structure, supports, designs", {
  d <- panel_mcopula_sim(N = 30, T = 3, margins = c("gaussian", "probit"), seed = 3)
  expect_identical(names(d), c("id", "time", "y1", "y2", "x1", "x2"))
  expect_equal(nrow(d), 90)
  expect_false(is.unsorted(d$id))
  lat <- attr(d, "latent")
  expect_equal(dim(lat$b), c(30, 2))
  expect_equal(dim(lat$U), c(90, 2))
  expect_true(all(d$y2 %in% 0:1))
  expect_identical(attr(d, "truth")$link, panel_mcopula_truth(c("gaussian", "probit"))$link)
  d3 <- panel_mcopula_sim(N = 40, T = 3, margins = c("oprobit", "negbin", "tobit"),
                          copula = list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank"),
                          rotation = c(tree1a = 90, tree1b = 180, tree2 = 0), pivot = 3,
                          unbalanced = TRUE, seed = 4)
  expect_true(all(d3$y1 %in% 1:4))
  expect_true(all(d3$y2 >= 0 & d3$y2 == round(d3$y2)))
  expect_true(all(d3$y3 >= 0))
  Ti <- table(d3$id)
  expect_true(all(Ti >= 1) && nrow(d3) < 120 && length(Ti) == 40)
  # y = F^{-1}(U; eta) reproduced from the latent variables (Tobit outcome)
  tr <- attr(d3, "truth")
  nat <- tr$natural
  U <- attr(d3, "latent")$U
  b <- attr(d3, "latent")$b
  xb1 <- ave(d3$x1, d3$id); xb2 <- ave(d3$x2, d3$id)
  eta3 <- nat[["y3:(Intercept)"]] + nat[["y3:x1"]] * d3$x1 + nat[["y3:x2"]] * d3$x2 +
    nat[["y3:mean.x1"]] * xb1 + nat[["y3:mean.x2"]] * xb2 + b[d3$id, 3]
  expect_equal(d3$y3, pmax(0, eta3 + nat[["y3:sigma"]] * qnorm(U[, 3])), tolerance = 1e-12)
  for (des in c("cre_misspec", "serial")) {
    ds <- panel_mcopula_sim(N = 20, T = 4, margins = c("poisson", "gaussian"),
                            copula = "t", design = des, seed = 5)
    expect_equal(nrow(ds), 80)
  }
  expect_error(panel_mcopula_sim(N = 5, margins = c("probit", "logit")), "Unknown margin")
})

test_that("same seed, same data; the session RNG is untouched (simulator part)", {
  set.seed(99)
  s0 <- .Random.seed
  d1 <- panel_mcopula_sim(N = 20, T = 2, margins = c("probit", "poisson", "gaussian"),
                          copula = "gaussian", pivot = 3, seed = 7)
  expect_identical(.Random.seed, s0)
  d2 <- panel_mcopula_sim(N = 20, T = 2, margins = c("probit", "poisson", "gaussian"),
                          copula = "gaussian", pivot = 3, seed = 7)
  expect_identical(d1, d2)
})

test_that("latent taus, random-effect correlations, uniform margins and shares", {
  skip_on_cran()
  # Kendall's tau of the latent pair by tau = 4 E[C(U1, U2)] - 1.
  # Note: the O(n^2) sample Kendall's tau is too slow at
  # n = 1e5; 4 E[C(U1, U2)] - 1 estimates the same tau with a Monte Carlo
  # standard error of about 0.003 at n = 1e5.
  tau_hat <- function(cp, u1, u2) 4 * mean(.mcop_C(cp, ua_(u1), ua_(u2))) - 1
  for (cf in list(list("gaussian", 0), list("frank", 0), list("clayton", 90),
                  list("gumbel", 180), list("t", 0))) {
    n_ent <- if (cf[[1]] == "t") 7500 else 25000
    d <- panel_mcopula_sim(N = n_ent, T = 4, margins = c("gaussian", "probit"),
                           copula = cf[[1]], rotation = cf[[2]], seed = 24)
    tr <- attr(d, "truth")
    U <- attr(d, "latent")$U
    th <- unname(tr$natural[grep("^cop12:", names(tr$natural))])
    cp <- cop_(cf[[1]], th, cf[[2]], nu = if (cf[[1]] == "t") 5)
    expect_lt(abs(tau_hat(cp, U[, 1], U[, 2]) - .mcop_tau(cp)), 0.01, label = cf[[1]])
    for (k in 1:2) expect_lt(max(abs(ecdf(U[, k])(seq(0.05, 0.95, 0.05)) -
                                       seq(0.05, 0.95, 0.05))), 0.01)
  }
  # K = 3: tree-1 pairs (A, P) and (P, B)
  d <- panel_mcopula_sim(N = 25000, T = 4, margins = c("probit", "gaussian", "poisson"),
                         copula = list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank"),
                         rotation = c(tree1a = 270, tree1b = 0, tree2 = 0), pivot = 2, seed = 25)
  U <- attr(d, "latent")$U
  nat <- attr(d, "truth")$natural
  expect_lt(abs(tau_hat(cop_("clayton", nat[["cop12:theta"]], 270), U[, 1], U[, 2]) -
                  .mcop_tau(cop_("clayton", 1.5, 270))), 0.01)
  expect_lt(abs(tau_hat(cop_("gumbel", nat[["cop23:theta"]]), U[, 2], U[, 3]) -
                  .mcop_tau(cop_("gumbel", 1.4))), 0.01)
  # random-effect correlations (formula order: 0.5, 0.3, 0.4)
  b <- attr(d, "latent")$b
  expect_lt(max(abs(cor(b) - attr(d, "truth")$R_b)), 0.01)
  # shares of the simulator design (2e5 entities, T = 4)
  d1 <- panel_mcopula_sim(N = 2e5, T = 4, margins = c("tobit", "probit"), seed = 26)
  d2 <- panel_mcopula_sim(N = 2e5, T = 4, margins = c("oprobit", "poisson"), seed = 27)
  d3 <- panel_mcopula_sim(N = 2e5, T = 4, margins = c("negbin", "gaussian"), seed = 28)
  got <- c(mean(d1$y1 == 0), mean(d1$y2), as.vector(table(d2$y1)) / nrow(d2),
           mean(d2$y2), mean(d2$y2 == 0), mean(d3$y1), mean(d3$y1 == 0))
  spec <- c(0.411, 0.350, 0.373, 0.253, 0.190, 0.185, 1.62, 0.335, 1.62, 0.409)
  expect_lt(max(abs(got - spec)), 0.01)
})
