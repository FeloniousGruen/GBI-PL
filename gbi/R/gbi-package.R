#' gbi: generalised Bayesian inference for survival data fusion
#'
#' Combine a randomised trial with one or several observational data sets for a
#' time-to-event outcome. Each source enters a generalised (loss-based)
#' posterior with a weight chosen from the trial, using the power-likelihood
#' machinery of the MDPL package. Start with [gbi()]; choose the model with
#' [gbi_cox()], [gbi_finegray()], [gbi_csh()], [gbi_weibull()],
#' [gbi_exponential()] or [gbi_aft()]; read effects off with [gbi_coef()],
#' [gbi_cate()] and [gbi_ate()].
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom stats sd
NULL

`%||%` <- function(x, y) if (is.null(x)) y else x
