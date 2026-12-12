#' PanelAI: generalized panel econometrics
#'
#' Panel data infrastructure and estimators for classical panel benchmarks
#' (Model A, [panel_lm()]), multivariate copula panel regression (Model B,
#' [panel_mcopula()]), dynamic copula panels (Model C, [panel_dyncop()]) and
#' copula-based endogenous panel regression (Model D, [panel_cfcop()]).
#'
#' @references Niankara, I., Aljallad, Y., Soussi, O., Maghrabi, K.,
#'   Alkhyeli, M. and Alghool, S. (2025). The Impact of Artificial
#'   Intelligence on Fresh Graduate Labor Demand. 2025 Global Congress on
#'   Emerging Technologies (GCET), IEEE. \doi{10.1109/GCET68529.2025.11450624}
#' @keywords internal
#' @importFrom stats coef vcov nobs residuals fitted predict logLik
#' @importFrom Rcpp sourceCpp
#' @useDynLib PanelAI, .registration = TRUE
"_PACKAGE"
