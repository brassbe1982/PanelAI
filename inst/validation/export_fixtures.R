# ---------------------------------------------------------------------------
# Model B validation fixtures: data sets and R reference log-likelihoods for
# the C++ code and for an independent check of the likelihood in another
# language.
#
# Usage (from a shell):
#   Rscript export_fixtures.R <output-folder> [<package-source-folder>]
# With a package source folder the package is loaded with pkgload::load_all();
# otherwise the installed PanelAI is used. jsonlite is required.
#
# For every fixture <name> the script writes
#   <name>.csv   long format: id, time, outcome columns, covariates (x1, x2
#                and their entity means mean.x1, mean.x2 over the kept
#                periods); numbers with 17 significant digits
#   <name>.json  model description (K, margins, oprobit categories J,
#                copula families and rotations, pivot and internal order
#                (A, B, P), random-effect structure, design columns of each
#                equation, quadrature settings, pivot rule), the parameter
#                layout of the fit, three parameter vectors on the link
#                and natural scales, and for each vector and quadrature
#                setting the R reference log-likelihood (total and per
#                entity); for adaptive settings also the frozen adaptation
#                (zhat_i and R_i, internal order A, B, P)
# and an index file fixtures_index.json.
# Parameter vectors: "truth" (defaults of panel_mcopula_truth() or the stated override),
# "truth_plus_0.1" (every link-scale value + 0.1), and "perturbed"
# (link-scale values + N(0, 0.2^2), seed 2026).
# ---------------------------------------------------------------------------

export_fixtures <- function(outdir, pkgdir = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("export_fixtures.R needs the jsonlite package.")
  if (!is.null(pkgdir)) {
    pkgload::load_all(pkgdir, quiet = TRUE)
  } else {
    requireNamespace("PanelAI")
  }
  ns <- asNamespace("PanelAI")
  fn <- function(name) get(name, envir = ns)
  sim <- fn("panel_mcopula_sim")
  truth_fun <- fn("panel_mcopula_truth")
  model_df <- fn(".mcop_model_df")
  loglik <- fn(".mcop_loglik")
  natural <- fn(".mcop_natural")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  q <- function(nq, adaptive) list(nq = nq, adaptive = adaptive)
  NA9 <- list(q(9, FALSE))
  NA5 <- list(q(5, FALSE))
  fx <- list(
    # ---- fixtures F1-F9 ----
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
         copula = "gaussian", quad = list(q(5, TRUE), q(9, FALSE)), closed_form = TRUE),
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
    # ---- K = 2: remaining families, rotations and margin pairs ----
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
    # ---- K = 3: further pivots ----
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

  index <- list()
  for (j in seq_along(fx)) {
    f <- fx[[j]]
    K <- length(f$margins)
    rot <- if (is.null(f$rotation)) 0 else f$rotation
    piv <- if (is.null(f$pivot)) 2 else f$pivot
    unb <- isTRUE(f$unbalanced)
    tr <- truth_fun(f$margins, f$copula, rot, piv, natural = f$natural)
    d <- sim(N = 25, T = 3, truth = tr, unbalanced = unb, seed = 100 + j)
    ys <- paste0("y", seq_len(K))
    m <- model_df(d, "id", "time", ys, c("x1", "x2"), f$margins, copula = f$copula,
                  rotation = rot, pivot = if (K == 3) piv, J = ifelse(f$margins == "oprobit", 4L, NA))
    stopifnot(identical(m$layout$name, names(tr$link)))
    # data file
    dd <- m$data
    dd$mean.x1 <- ave(dd$x1, dd$id)
    dd$mean.x2 <- ave(dd$x2, dd$id)
    out <- dd[, c("id", "time", ys, "x1", "x2", "mean.x1", "mean.x2")]
    for (cn in names(out)) if (is.double(out[[cn]])) out[[cn]] <- sprintf("%.17g", out[[cn]])
    utils::write.csv(out, file.path(outdir, paste0(f$name, ".csv")), row.names = FALSE,
                     quote = FALSE)
    # parameter vectors
    set.seed(2026)
    pv <- list(truth = tr$link, truth_plus_0.1 = tr$link + 0.1,
               perturbed = tr$link + stats::rnorm(length(tr$link), 0, 0.2))
    res <- lapply(names(pv), function(nm) {
      p <- pv[[nm]]
      ev <- lapply(f$quad, function(qs) {
        ll <- loglik(p, m, nq = qs$nq, adaptive = qs$adaptive)
        r <- list(nq = qs$nq, adaptive = qs$adaptive, pivot_rule = m$pivot_rule,
                  loglik = sum(ll), ll_i = as.numeric(ll),
                  n_floor = attr(ll, "n_floor"))
        if (qs$adaptive) {
          ad <- attr(ll, "adapt")
          r$adapt <- list(zhat = ad$zhat,
                          R = lapply(seq_len(m$N), function(i) ad$R[, , i]),
                          n_fallback = ad$n_fallback)
        }
        r
      })
      out <- list(label = nm, par_link = as.list(p), par_natural = as.list(natural(p, m)),
                  results = ev)
      if (isTRUE(f$closed_form))
        out$closed_form_ll_i <- as.numeric(fn(".mcop_closed_gauss")(p, m))
      out
    })
    cop_desc <- if (K == 2) m$copula else
      c(m$copula[c("tree1a", "tree1b", "tree2")], list(type = m$copula$type))
    desc <- list(
      name = f$name,
      spec = "PanelAI Model B (panel_mcopula)",
      generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      r_version = R.version.string,
      panelai_version = as.character(utils::packageVersion("PanelAI")),
      data_file = paste0(f$name, ".csv"),
      N = m$N, n = m$n, Ti = m$Ti, balanced = all(m$Ti == 3), T = 3,
      K = K, outcomes = ys, margins = f$margins,
      J = stats::setNames(lapply(m$J, function(x) if (is.na(x)) NULL else x), ys),
      copula = cop_desc,
      pivot = if (K == 3) list(index = m$pivot, name = ys[m$pivot]) else NULL,
      order = if (K == 3) as.list(m$order) else NULL,
      order_note = if (K == 3) paste("Random effects and the Cholesky factor are in the",
                                     "internal order (A, B, P); tree1a = (A, P),",
                                     "tree1b = (P, B), tree2 = (A, B | P).") else NULL,
      re = m$re,
      design = stats::setNames(lapply(m$W, colnames), ys),
      design_note = paste("Columns of w for each equation; (Intercept) is the constant,",
                          "mean.x are entity means over the rows of the entity."),
      quadrature = f$quad,
      quadrature_note = paste("Gauss-Hermite for the weight exp(-x^2), product rule;",
                              "adaptive = FALSE: non-adaptive nodes, b = sqrt(2) Lambda x;",
                              "adaptive = TRUE: nodes shifted and scaled by the stored zhat_i, R_i."),
      pivot_rule = m$pivot_rule,
      layout = lapply(seq_len(nrow(m$layout)), function(i) as.list(m$layout[i, ])),
      truth_natural = as.list(tr$natural),
      parameters = res)
    jsonlite::write_json(desc, file.path(outdir, paste0(f$name, ".json")),
                         auto_unbox = TRUE, digits = NA, pretty = TRUE, null = "null")
    index[[j]] <- list(name = f$name, K = K, margins = f$margins,
                       copula = if (is.list(f$copula)) unlist(f$copula) else f$copula,
                       rotation = rot, pivot = if (K == 3) piv else NULL,
                       balanced = !unb, quadrature = f$quad)
    message(sprintf("%-55s N = %d, n = %d, loglik(truth) = %.6f", f$name, m$N, m$n,
                    res[[1]]$results[[1]]$loglik))
  }
  jsonlite::write_json(list(spec = "PanelAI Model B (panel_mcopula)",
                            fixtures = index),
                       file.path(outdir, "fixtures_index.json"), auto_unbox = TRUE,
                       pretty = TRUE, digits = NA, null = "null")
  invisible(index)
}

if (!interactive() && sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) stop("Usage: Rscript export_fixtures.R <output-folder> [<package-folder>]")
  export_fixtures(args[1], if (length(args) >= 2) args[2] else NULL)
}
