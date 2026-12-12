# Model D simulator.

test_that("Model D simulator: the control is uniform within T groups; link tau", {
  skip_on_cran()
  for (dist in c("chi2_3", "exponential", "t5")) {
    d <- panel_cfcop_sim(N = 6000, T = 3, margins = "probit", rho_x = 0.5, e_dist = dist,
                         unbalanced = TRUE, seed = 22)
    lat <- attr(d, "latent")
    Ti <- tabulate(d$id)[d$id]
    for (tv in 2:3) {
      V <- lat$V[Ti == tv]
      expect_gt(suppressWarnings(stats::ks.test(V, "punif"))$p.value, 0.01)
    }
  }
  d <- panel_cfcop_sim(N = 5000, T = 3, margins = c("gaussian", "probit"), rho_x = 0.5,
                       link = "clayton", copula = "frank", seed = 23)
  lat <- attr(d, "latent")
  i <- seq(1, nrow(d), length.out = 12000)
  for (k in 1:2) {
    tau <- stats::cor(lat$U[i, k], lat$V[i], method = "kendall")
    expect_lt(abs(tau - (2 / pi) * asin(0.5)), 0.01)
  }
})

test_that("simulator: designs, presets, truth", {
  d <- panel_cfcop_sim(N = 40, T = 3, margins = "gaussian", design = "omitted_shifter", seed = 1)
  expect_false("q" %in% names(d))
  d <- panel_cfcop_sim(N = 40, T = 3, design = "wrong_link", margins = "gaussian", seed = 1)
  expect_true(all(c("y1", "x", "z", "q") %in% names(d)))
  expect_error(panel_cfcop_sim(N = 40, T = 3, design = "wrong_link", margins = "probit"),
               "Gaussian")
  h <- panel_cfcop_sim(N = 40, preset = "header", seed = 2)
  tr <- attr(h, "truth")
  expect_equal(unname(tr$natural[c("y1:x", "y1:z", "y1:mean.x", "y1:sd_b")]),
               c(1, 0.5, 0.4, 0.5))
  # exact F_T: normal and the T = 2 exponential (Laplace) cases
  u <- c(-2, -0.3, 0, 0.7)
  expect_equal(.cfcop_FT_score(u, "normal", 3), u / sqrt(2 / 3))
  expect_equal(stats::pnorm(.cfcop_FT_score(u, "exponential", 2)),
               ifelse(u < 0, 0.5 * exp(2 * u), 1 - 0.5 * exp(-2 * u)), tolerance = 1e-12)
  # tabulated F_T: uniform control on a large draw
  tr <- panel_cfcop_truth(c("probit", "poisson"), copula = "clayton", n_ape = 2e4)
  expect_true(all(c("cfx1:z_rho", "cfx2:z_rho", "cop12:log_theta", "re:z_12") %in% names(tr$link)))
  expect_equal(nrow(tr$ape), 4L)
  a <- tr$ape[tr$ape$outcome == "y1" & tr$ape$variable == "x", "ape"]
  expect_true(a > 0 && a < 0.5)
})
