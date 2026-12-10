# Estimators as sources ------------------------------------------------------
#
# The fusion only needs, from each source, an estimate on the common target
# scale and a covariance for it. `gbi_estimator()` turns any function that
# returns those into a specification; `gbi_summary()` supplies them directly
# for a source without individual data.

#' Specification from an arbitrary estimator
#'
#' A source (or the trial) can take part in the fusion if it supplies a
#' regular estimator of the shared target and a consistent covariance for it;
#' it need not come from a likelihood, a common loss or even a model. Write a
#' function that maps a data set to an estimate and its covariance, and
#' `gbi_estimator()` makes it a specification that can be passed as `model`
#' or `obs_model` to [gbi()]. Examples: an inverse-probability-weighted Cox
#' model, a g-formula or AIPW estimate of a marginal effect, Kaplan-Meier
#' restricted mean survival times, a transformed estimate (see
#' [delta_method()]).
#'
#' Sources are matched to the trial by **parameter name**: the parameters the
#' two have in common are fused, the others are left alone (a source's other
#' parameters are profiled out, and the trial's other parameters receive no
#' information from it). That the shared names mean the same quantity is for
#' you to assert; `gbi` cannot check it for estimators and custom
#' likelihoods.
#'
#' @param estimate `function(data)` returning a list with `par` (a *named*
#'   numeric vector), `vcov` (its covariance matrix, e.g. a sandwich or
#'   influence-function estimate), optionally `influence` and `n`.
#'
#'   If the function has a second argument called `target`, it receives the
#'   **trial data** when it is fitted to an observational source (and `NULL`
#'   when it is fitted to the trial). Use it to standardise a marginal
#'   estimand to the trial's covariate distribution, so that the source and
#'   the trial estimate the same quantity (see [gbi_rmst()]).
#'
#'   Optionally return `linear = list(G, y, sigma2)` if the estimate is the
#'   least-squares fit of `y` on the design `G` (residual variance `sigma2`);
#'   this enables `gbi(..., method = "cv", type = "press")`. Return
#'   `loglik_mat = function(Theta)` (an `S x n` matrix of per-unit
#'   log-likelihoods, or minus a squared validation error) to define the
#'   default cross-validation score.
#'   `influence` is an `n x p` matrix with one row per unit on the scale of the
#'   estimate (the change in the estimate when that unit is deleted, so that
#'   `crossprod(influence)` approximates `vcov`); it is only needed for
#'   `gbi(..., method = "cv", type = "if")` when the specification is used for
#'   the trial. `n` defaults to the number of rows of `data`.
#'
#'   For an estimator that is an average of unit-level pseudo-values (AIPW,
#'   inverse-probability weighting, ...), return `pseudo` (an `n x p` matrix,
#'   one row per row of `data`) instead of `vcov` and `influence`: both are
#'   derived from it, and `method = "cv"` and `"elpd"` then work without
#'   a `loss`, scoring the squared error to the held-out pseudo-values.
#' @param effect,contrast optional, to use the estimator as the trial model
#'   for [gbi_cate()] and [gbi_ate()]: `contrast` is
#'   `function(newdata, treat)` returning a matrix `L` with effect `L %*%
#'   par`; `effect` is `function(theta, newdata, treat)` for one parameter
#'   vector.
#' @param treatment_terms optional `function(treat)` giving the parameters that
#'   determine the treatment effect (used by `target = "cate"` and
#'   `fuse = "treatment"`). Default: the parameters whose name contains the
#'   treatment variable, or every parameter if there is none.
#' @param label text used when printing.
#' @details When the specification is the **trial** model and
#'   `method = "cv"` is used and `estimate` returns no `pseudo`, there is no
#'   likelihood to score held-out units, so give `loss = function(Theta, data, model)` (one value per held-out
#'   row, lower better), for example a squared-error loss on an
#'   inverse-probability pseudo-outcome. `method = "taylor"` needs nothing
#'   further.
#' @return a specification for [gbi()].
#' @seealso [gbi_summary()], [delta_method()]
#' @examples
#' set.seed(1)
#' d <- data.frame(A = rbinom(200, 1, 0.5)); d$Y <- 0.5 * d$A + rnorm(200)
#' spec <- gbi_estimator(function(data) {
#'   m <- lm(Y ~ A, data)
#'   list(par = coef(m), vcov = vcov(m))
#' }, label = "difference in means")
#' spec$fit(d)$par
#' @export
gbi_estimator <- function(estimate, effect = NULL, contrast = NULL,
                          treatment_terms = NULL, label = "estimator") {
  stopifnot(is.function(estimate))
  uses_target <- "target" %in% names(formals(estimate))
  fit <- function(data) {
    if (is_summary(data)) return(summary_model(data, treatment_terms, contrast, effect))
    est <- if (uses_target) estimate(data, attr(data, "gbi_target")) else estimate(data)
    estimator_model(est, nrow(data), treatment_terms, contrast, effect)
  }
  spec <- new_gbi_spec(fit, NULL, label)
  spec$uses_target <- uses_target
  spec
}

estimator_model <- function(est, n, treatment_terms = NULL, contrast = NULL, effect = NULL) {
  par <- est$par
  pseudo <- est$pseudo
  if (!is.null(pseudo)) {
    pseudo <- as.matrix(pseudo)
    if (ncol(pseudo) != length(par)) stop("`pseudo` must have one column per parameter", call. = FALSE)
    if (is.null(est$influence)) est$influence <- sweep(pseudo, 2, colMeans(pseudo)) / nrow(pseudo)
    if (is.null(est$vcov)) est$vcov <- crossprod(est$influence)
  }
  if (!is.numeric(par) || is.null(names(par)) || anyNA(names(par)) || anyDuplicated(names(par)))
    stop("`par` must be a numeric vector with unique names", call. = FALSE)
  p <- length(par)
  V <- as.matrix(est$vcov)
  if (any(dim(V) != p) || anyNA(V))
    stop("`vcov` must be a ", p, " x ", p, " matrix without missing values", call. = FALSE)
  V <- (V + t(V)) / 2
  OI <- tryCatch(solve(V), error = function(e)
    stop("`vcov` is singular, so the estimate carries no usable information", call. = FALSE))
  OI <- (OI + t(OI)) / 2
  if (any(eigen(V, symmetric = TRUE, only.values = TRUE)$values <= 0))
    stop("`vcov` must be positive definite", call. = FALSE)
  dfb <- est$influence
  if (!is.null(dfb)) {
    dfb <- as.matrix(dfb)
    if (ncol(dfb) != p) stop("`influence` must have one column per parameter", call. = FALSE)
  }
  n <- est$n %||% n
  tt <- treatment_terms %||% function(treat) {
    hit <- terms_with(names(par), treat)
    if (length(hit)) hit else names(par)
  }
  if (is.null(contrast)) {
    eff <- if (is.null(effect)) function(Theta, newdata, treat, scale = "response")
      stop("this estimator has no `effect` or `contrast`; supply one to gbi_estimator()", call. = FALSE)
    else function(Theta, newdata, treat, scale = "response") {
      Theta <- matrix(Theta, ncol = p)
      t(vapply(seq_len(nrow(Theta)), function(s) as.numeric(effect(Theta[s, ], newdata, treat)),
               numeric(nrow(newdata))))
    }
    con <- function(newdata, treat, scale = "response") NULL
  } else {
    con <- function(newdata, treat, scale = "response") contrast(newdata, treat)
    eff <- function(Theta, newdata, treat, scale = "response")
      matrix(Theta, ncol = p) %*% t(contrast(newdata, treat))
  }
  loglik_mat <- if (!is.null(est$loglik_mat)) est$loglik_mat else if (is.null(pseudo)) NULL else function(Theta) {
    Theta <- matrix(Theta, ncol = p)
    t(vapply(seq_len(nrow(Theta)), function(s)
      -rowSums(sweep(pseudo, 2, Theta[s, ])^2) / 2, numeric(nrow(pseudo))))
  }
  MDPL::new_mdpl_model(par, OI, V, n, loglik_mat, eff, con, treatment_terms = tt,
                       label = "estimator", family = "estimator", dfbeta = dfb, linear = est$linear)
}

#' A source known only through a published estimate
#'
#' For a source without individual-level data: the estimate, its covariance
#' and the sample size, e.g. a hazard ratio and confidence interval from a
#' paper. Pass the result in the list of sources to [gbi()]; it is fused with
#' the trial through the parameters it shares by name. Its weight is chosen
#' from the trial like any other, and `bootstrap_CI = TRUE` perturbs it by
#' drawing from `N(par, vcov)` (there are no rows to resample).
#'
#' @param par named numeric vector of estimates.
#' @param vcov covariance matrix of `par`, or a vector of standard errors
#'   (independent estimates).
#' @param n sample size (only used for display).
#' @return a one-row data frame carrying the summary, for the `data_obs` list.
#' @seealso [gbi_estimator()], [delta_method()]
#' @examples
#' # a published hazard ratio 0.70 with 95% CI (0.55, 0.89) for the treatment
#' se <- (log(0.89) - log(0.55)) / (2 * 1.96)
#' gbi_summary(c(A = log(0.70)), se, n = 1200)
#' @export
gbi_summary <- function(par, vcov, n = NA_integer_) {
  p <- length(par)
  if (is.null(names(par))) stop("`par` must be named", call. = FALSE)
  V <- if (is.matrix(vcov)) vcov else if (length(vcov) == p) diag(vcov^2, p) else
    stop("`vcov` must be a matrix or a vector of standard errors", call. = FALSE)
  dimnames(V) <- list(names(par), names(par))
  d <- data.frame(.summary = 1L)
  attr(d, "gbi_summary") <- list(par = par, vcov = V, n = n)
  d
}

is_summary <- function(d) !is.null(attr(d, "gbi_summary"))

summary_model <- function(data, treatment_terms = NULL, contrast = NULL, effect = NULL) {
  s <- attr(data, "gbi_summary")
  estimator_model(list(par = s$par, vcov = s$vcov, n = s$n), 1L, treatment_terms, contrast, effect)
}

summary_spec <- gbi_estimator(function(data) stop("not used"), label = "summary")

perturb_summary <- function(d) {
  s <- attr(d, "gbi_summary")
  R <- chol(s$vcov)
  s$par <- s$par + as.numeric(t(R) %*% stats::rnorm(length(s$par)))
  attr(d, "gbi_summary") <- s
  d
}

#' Covariance of a transformed estimate by the delta method
#'
#' Maps an estimate and its covariance through `g`, using a numerical
#' Jacobian: `g(par)` has covariance `J V J'`. Use it to put an estimator on
#' the scale of the shared target (a log hazard ratio from a hazard ratio, a
#' difference from two arm means, a risk difference from a log odds ratio).
#'
#' @param par estimate.
#' @param V its covariance matrix.
#' @param g function of the parameter vector returning a named numeric
#'   vector.
#' @return a list with `par = g(par)` and `vcov`, ready to return from the
#'   `estimate` function of [gbi_estimator()].
#' @examples
#' # difference of two arm means from their estimates and covariance
#' delta_method(c(m1 = 2, m0 = 1), diag(c(0.04, 0.03)),
#'              function(p) c(A = unname(p["m1"] - p["m0"])))
#' @export
delta_method <- function(par, V, g) {
  J <- numDeriv::jacobian(function(p) { names(p) <- names(par); g(p) }, par)
  out <- g(par)
  W <- J %*% V %*% t(J)
  dimnames(W) <- list(names(out), names(out))
  list(par = out, vcov = (W + t(W)) / 2)
}
