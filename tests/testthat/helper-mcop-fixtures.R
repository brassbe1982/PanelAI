# The 25 Model B validation fixtures, rebuilt
# inside the tests. The definitions, seeds and parameter vectors are those of
# inst/validation/export_fixtures.R, so the data and parameter vectors are
# identical to the files that script exports, without reading anything outside
# the package.

mcop_fixture_defs <- function() {
  q <- function(nq, adaptive) list(nq = nq, adaptive = adaptive)
  NA9 <- list(q(9, FALSE))
  NA5 <- list(q(5, FALSE))
  list(
    list(name = "F1_gauss_probit_gaussian", margins = c("gaussian", "probit"),
         copula = "gaussian", quad = list(q(9, FALSE), q(5, TRUE))),
    list(name = "F2_poisson_oprobit_frank", margins = c("poisson", "oprobit"),
         copula = "frank", quad = NA9),
    list(name = "F2b_poisson_oprobit_frank30", margins = c("poisson", "oprobit"),
         copula = "frank", natural = c("cop12:theta" = 30), quad = NA9),
    list(name = "F3_tobit_negbin_clayton180", margins = c("tobit", "negbin"),
         copula = "clayton", rotation = 180, quad = NA9),
    list(name = "F4_probit_probit_t", margins = c("probit", "probit"), copula = "t",
         quad = NA9),
    list(name = "F5_gauss_gauss_gumbel", margins = c("gaussian", "gaussian"),
         copula = "gumbel", quad = NA9),
    list(name = "F5b_gauss_gauss_gaussian_closedform", margins = c("gaussian", "gaussian"),
         copula = "gaussian", quad = list(q(5, TRUE), q(9, FALSE))),
    list(name = "F6_K3_probit_gauss_poisson_gaussvine_pivgauss",
         margins = c("probit", "gaussian", "poisson"), copula = "gaussian", pivot = 2,
         quad = list(q(5, FALSE), q(5, TRUE))),
    list(name = "F7_K3_probit_oprobit_poisson_CGFvine_pivoprobit",
         margins = c("probit", "oprobit", "poisson"),
         copula = list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank"), pivot = 2,
         quad = NA5),
    list(name = "F8_K3_gauss3_tvine", margins = c("gaussian", "gaussian", "gaussian"),
         copula = "t", pivot = 2, quad = NA5),
    list(name = "F9_K3_tobit_tobit_probit_claytonvine_pivtobit",
         margins = c("tobit", "tobit", "probit"), copula = "clayton", pivot = 1,
         natural = c("cop21:theta" = 3, "cop13:theta" = 3, "cop23.1:theta" = 3),
         quad = NA5),
    list(name = "K2_probit_tobit_clayton0_unbal", margins = c("probit", "tobit"),
         copula = "clayton", rotation = 0, unbalanced = TRUE, quad = NA9),
    list(name = "K2_gauss_poisson_clayton90", margins = c("gaussian", "poisson"),
         copula = "clayton", rotation = 90, quad = NA9),
    list(name = "K2_oprobit_negbin_clayton270_unbal", margins = c("oprobit", "negbin"),
         copula = "clayton", rotation = 270, unbalanced = TRUE, quad = NA9),
    list(name = "K2_tobit_gauss_gumbel0", margins = c("tobit", "gaussian"),
         copula = "gumbel", rotation = 0, quad = NA9),
    list(name = "K2_probit_oprobit_gumbel90", margins = c("probit", "oprobit"),
         copula = "gumbel", rotation = 90, quad = NA9),
    list(name = "K2_negbin_poisson_gumbel180_unbal", margins = c("negbin", "poisson"),
         copula = "gumbel", rotation = 180, unbalanced = TRUE, quad = NA9),
    list(name = "K2_gauss_oprobit_gumbel270", margins = c("gaussian", "oprobit"),
         copula = "gumbel", rotation = 270, quad = NA9),
    list(name = "K2_probit_gauss_independence", margins = c("probit", "gaussian"),
         copula = "independence", quad = NA9),
    list(name = "K2_oprobit_oprobit_gaussian_unbal_adaptive", margins = c("oprobit", "oprobit"),
         copula = "gaussian", unbalanced = TRUE, quad = list(q(7, TRUE), q(9, FALSE))),
    list(name = "K2_tobit_tobit_frank", margins = c("tobit", "tobit"), copula = "frank",
         quad = NA9),
    list(name = "K2_probit_negbin_t_unbal", margins = c("probit", "negbin"), copula = "t",
         unbalanced = TRUE, quad = NA9),
    list(name = "K3_probit_negbin_oprobit_mixrot_pivoprobit_unbal",
         margins = c("probit", "negbin", "oprobit"),
         copula = list(tree1a = "clayton", tree1b = "gumbel", tree2 = "frank"),
         rotation = c(tree1a = 90, tree1b = 180, tree2 = 0), pivot = 3, unbalanced = TRUE,
         quad = NA5),
    list(name = "K3_gauss_probit_tobit_gumbelvine_pivgauss_unbal",
         margins = c("gaussian", "probit", "tobit"), copula = "gumbel", pivot = 1,
         unbalanced = TRUE, quad = list(q(5, TRUE))),
    list(name = "K3_probit_probit_probit_gaussvine_pivprobit",
         margins = c("probit", "probit", "probit"), copula = "gaussian", pivot = 3,
         quad = NA5)
  )
}

# Fixture j: data, model and the three parameter vectors of the export
# (truth, truth + 0.1, perturbed with seed 2026). N and T may be reduced
# for the gradient tests (the data then differ from the exported files).
mcop_fixture <- function(j, N = 25, T = 3) {
  f <- mcop_fixture_defs()[[j]]
  K <- length(f$margins)
  rot <- if (is.null(f$rotation)) 0 else f$rotation
  piv <- if (is.null(f$pivot)) 2 else f$pivot
  tr <- panel_mcopula_truth(f$margins, f$copula, rot, piv, natural = f$natural)
  d <- panel_mcopula_sim(N = N, T = T, truth = tr, unbalanced = isTRUE(f$unbalanced),
                         seed = 100 + j)
  m <- .mcop_model_df(d, "id", "time", paste0("y", seq_len(K)), c("x1", "x2"),
                      f$margins, copula = f$copula, rotation = rot,
                      pivot = if (K == 3) piv, J = ifelse(f$margins == "oprobit", 4L, NA))
  set.seed(2026)
  pv <- list(truth = tr$link, truth_plus_0.1 = tr$link + 0.1,
             perturbed = tr$link + stats::rnorm(length(tr$link), 0, 0.2))
  # with a reduced N a Mundlak mean can be collinear, and a collinear Mundlak
  # mean is dropped
  keep <- match(m$layout$name, names(tr$link))
  stopifnot(!anyNA(keep))
  pv <- lapply(pv, function(p) p[keep])
  f$K <- K
  list(def = f, m = m, par = pv)
}
