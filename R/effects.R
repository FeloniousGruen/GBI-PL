retarget <- function(x, estimand, time) {
  swap <- function(m) {
    m$effect <- function(Theta, newdata, treat, scale = "response")
      m$effect_at(Theta, newdata, treat, estimand, time)
    m$contrast <- function(newdata, treat, scale = "response") NULL
    m
  }
  x$fit_exp <- swap(x$fit_exp)
  x$posterior <- lapply(x$posterior, function(po) { po$model <- swap(po$model); po })
  x$rct$model <- swap(x$rct$model)
  x
}

check_gbi <- function(x) {
  if (!inherits(x, "gbi")) stop("`x` must be a fit from gbi()")
}

# TRUE if the trial model is a gbi survival model (has survival-scale effects);
# estimator and custom-likelihood trials use MDPL's effect functions instead
is_survival_fit <- function(x) !is.null(x$fit_exp$effect_at)

use_bootstrap <- function(x, ci) {
  has <- !is.null(x$boot$models)
  if (ci == "auto") return(has)
  if (ci == "bootstrap" && !has)
    stop("No stored bootstrap: refit with `gbi(..., bootstrap_CI = TRUE)` or use gbi_bootstrap()")
  ci == "bootstrap"
}

check_time_estimand <- function(x, estimand, time) {
  m <- x$fit_exp
  if (!estimand %in% m$estimands)
    stop("estimand '", estimand, "' is not available for this model (", m$label,
         "); choose from: ", paste(m$estimands, collapse = ", "), call. = FALSE)
  if (is.null(time) || !is.numeric(time) || any(!is.finite(time)) || any(time <= 0))
    stop("`time` must be positive number(s) for estimand '", estimand, "'", call. = FALSE)
  if (any(time > m$horizon))
    warning("`time` exceeds the longest trial follow-up (", signif(m$horizon, 4),
            "); the baseline hazard is extrapolated as flat", call. = FALSE)
}

# percentile / normal summary of an S x m matrix of replicate effects
summarise_draws <- function(est, E, level, interval) {
  a <- (1 - level) / 2
  se <- apply(E, 2, stats::sd, na.rm = TRUE)
  if (interval == "percentile") {
    lo <- apply(E, 2, stats::quantile, a, na.rm = TRUE, names = FALSE)
    hi <- apply(E, 2, stats::quantile, 1 - a, na.rm = TRUE, names = FALSE)
  } else {
    z <- stats::qnorm(1 - a); lo <- est - z * se; hi <- est + z * se
  }
  data.frame(estimate = est, se = se, lower = lo, upper = hi)
}

boot_effect <- function(x, newdata, estimand, time, ate, trace, level, interval) {
  tr <- trace %||% default_trace(x)
  if (!tr %in% x$boot$traces) stop("`trace` must be one of: ", paste(x$boot$traces, collapse = ", "))
  treat <- x$treat
  est <- x$fit_exp$effect_at(x$posterior[[tr]]$mean, newdata, treat, estimand, time)
  B <- dim(x$boot$draws)[1]
  E <- matrix(NA_real_, B, ncol(est))
  for (b in seq_len(B)) {
    th <- x$boot$draws[b, , tr]
    mb <- x$boot$models[[b]]
    if (anyNA(th) || is.null(mb)) next
    E[b, ] <- mb$effect_at(th, newdata, treat, estimand, time)
  }
  if (ate) { est <- matrix(rowMeans(est), 1L); E <- matrix(rowMeans(E), ncol = 1L) }
  summarise_draws(as.numeric(est), E, level, interval)
}

exp_effect <- function(res) {
  for (nm in intersect(c("estimate", "lower", "upper"), names(res))) res[[nm]] <- exp(res[[nm]])
  res$se <- NULL
  res
}

time_loop <- function(time, one) {
  do.call(rbind, lapply(time, function(tt) {
    r <- one(tt)
    k <- match("estimate", names(r))
    cbind(r[seq_len(k - 1L)], time = tt, r[k:ncol(r)])
  }))
}

#' Conditional treatment effects from a gbi fit
#'
#' The effect of switching the treatment from 0 to 1 at each row of `newdata`.
#' The estimand is chosen by `estimand`:
#' \describe{
#'   \item{`"ratio"`}{the hazard ratio (subdistribution or cause-specific
#'     hazard ratio for the competing-risks models; time ratio for
#'     [gbi_aft()]), exp of the linear combination of coefficients;}
#'   \item{`"logratio"`}{the same on the log scale (with a standard error);}
#'   \item{`"survival"`}{difference in survival probability at `time`;}
#'   \item{`"rmst"`}{difference in restricted mean survival time up to `time`;}
#'   \item{`"cif"`}{difference in cumulative incidence at `time`
#'     ([gbi_finegray()] and [gbi_csh()]).}
#' }
#' The ratio estimands do not depend on the baseline hazard. The others do:
#' the baseline hazard is re-estimated from the trial at each coefficient
#' vector (Breslow) or taken from the parametric model. A vector `time` gives
#' one block of rows per time point.
#'
#' With `ci = "posterior"` the interval is a credible interval for the fused
#' coefficients conditional on the trial baseline hazard. With a stored
#' bootstrap (`gbi(..., bootstrap_CI = TRUE)`, the default when present) each
#' replicate also re-estimates the baseline hazard and the weights, which is
#' what you want for survival-scale effects.
#'
#' @param x a [gbi()] fit.
#' @param newdata data frame of covariate values (the treatment column is
#'   overwritten).
#' @param estimand see Details.
#' @param time time point(s) for `"survival"`, `"rmst"` and `"cif"`; the
#'   horizon for `"rmst"`.
#' @param level interval level.
#' @param trace trace multiplier: `"t2"` (default) or `"t1"` (more
#'   conservative).
#' @param n_draws posterior draws for the survival-scale posterior intervals.
#' @param ci `"auto"` (stored bootstrap if present, else posterior),
#'   `"posterior"` or `"bootstrap"`.
#' @param interval `"percentile"` or `"normal"` for bootstrap intervals.
#' @return `newdata` (without the treatment column) with, for the time
#'   estimands, a `time` column, followed by `estimate`, `se`, `lower`,
#'   `upper` (no `se` for `"ratio"`).
#' @examples
#' \donttest{
#' set.seed(1)
#' sim <- function(n) {
#'   X <- rnorm(n, 1); A <- rbinom(n, 1, 0.5)
#'   T <- rexp(n, 0.15 * exp(-0.6 * A + 0.2 * A * X + 0.4 * X)); C <- pmin(rexp(n, 0.05), 6)
#'   data.frame(time = pmin(T, C), status = as.integer(T <= C), A = A, X = X)
#' }
#' fit <- gbi(gbi_cox(survival::Surv(time, status) ~ A * X), sim(300), list(sim(600)))
#' gbi_cate(fit, data.frame(X = c(0, 1, 2)))
#' gbi_cate(fit, data.frame(X = c(0, 1, 2)), "survival", time = 3)
#' }
#' @export
gbi_cate <- function(x, newdata, estimand = c("ratio", "logratio", "survival", "rmst", "cif"),
                     time = NULL, level = 0.95, trace = NULL, n_draws = 1000L,
                     ci = c("auto", "posterior", "bootstrap"),
                     interval = c("percentile", "normal")) {
  check_gbi(x)
  estimand <- match.arg(estimand); ci <- match.arg(ci); interval <- match.arg(interval)
  nd <- as.data.frame(newdata)
  if (!is_survival_fit(x)) {
    if (!estimand %in% c("ratio", "logratio"))
      stop("Survival-scale estimands need a gbi survival model as the trial model", call. = FALSE)
    return(MDPL::mdpl_cate(x, nd, level = level, trace = trace, n_draws = n_draws, ci = ci,
                           interval = interval))
  }
  if (estimand %in% c("ratio", "logratio")) {
    if (!"ratio" %in% x$fit_exp$estimands) stop("no ratio estimand for this model")
    res <- MDPL::mdpl_cate(x, nd, scale = "link", level = level, trace = trace, ci = ci,
                           interval = interval)
    return(if (estimand == "ratio") exp_effect(res) else res)
  }
  check_time_estimand(x, estimand, time)
  boot <- use_bootstrap(x, ci)
  covs <- nd[, setdiff(names(nd), x$treat), drop = FALSE]
  time_loop(time, function(tt) {
    res <- if (boot) boot_effect(x, nd, estimand, tt, FALSE, trace, level, interval)
           else MDPL::mdpl_cate(retarget(x, estimand, tt), nd, scale = "response",
                                level = level, trace = trace, n_draws = n_draws, ci = "posterior")
    if (!boot) res <- res[, c("estimate", "se", "lower", "upper")]
    cbind(covs, res)
  })
}

#' Average treatment effect from a gbi fit
#'
#' The effect averaged over the covariate distribution of `data` (the trial by
#' default): the difference of the marginal survival (or cumulative
#' incidence, or restricted mean) curves after standardisation. Hazard ratios
#' are conditional quantities and have no average, so use [gbi_cate()] or
#' [gbi_coef()] for them.
#'
#' @inheritParams gbi_cate
#' @param estimand `"survival"`, `"rmst"` or `"cif"`.
#' @param data data frame defining the target population; default the trial.
#' @return a data frame with `time`, `estimate`, `se`, `lower`, `upper`, one row
#'   per time point.
#' @examples
#' \donttest{
#' set.seed(1)
#' sim <- function(n) {
#'   X <- rnorm(n, 1); A <- rbinom(n, 1, 0.5)
#'   T <- rexp(n, 0.15 * exp(-0.6 * A + 0.2 * A * X + 0.4 * X)); C <- pmin(rexp(n, 0.05), 6)
#'   data.frame(time = pmin(T, C), status = as.integer(T <= C), A = A, X = X)
#' }
#' fit <- gbi(gbi_cox(survival::Surv(time, status) ~ A * X), sim(300), list(sim(600)))
#' gbi_ate(fit, "rmst", time = 4)
#' }
#' @export
gbi_ate <- function(x, estimand = c("survival", "rmst", "cif"), time = NULL, data = NULL,
                    level = 0.95, trace = NULL, n_draws = 1000L,
                    ci = c("auto", "posterior", "bootstrap"),
                    interval = c("percentile", "normal")) {
  check_gbi(x)
  estimand <- match.arg(estimand); ci <- match.arg(ci); interval <- match.arg(interval)
  if (!is_survival_fit(x))
    return(MDPL::mdpl_ate(x, data = data, level = level, trace = trace, n_draws = n_draws,
                          ci = ci, interval = interval))
  check_time_estimand(x, estimand, time)
  data <- as.data.frame(data %||% x$data_exp)
  boot <- use_bootstrap(x, ci)
  time_loop(time, function(tt) {
    if (boot) boot_effect(x, data, estimand, tt, TRUE, trace, level, interval)
    else MDPL::mdpl_ate(retarget(x, estimand, tt), data = data, scale = "response", level = level,
                        trace = trace, n_draws = n_draws, ci = "posterior")[, c("estimate", "se", "lower", "upper")]
  })
}

#' Treatment-effect coefficients from a gbi fit
#'
#' Posterior (or bootstrap) summary of the coefficients that involve the
#' treatment, e.g. `A` and `A:X`, optionally exponentiated into hazard
#' (or time) ratios.
#'
#' @inheritParams gbi_cate
#' @param terms coefficient names; default the treatment terms.
#' @param exponentiate report `exp(coefficient)`; the standard error is then
#'   omitted.
#' @return a data frame with `term`, `estimate`, `se`, `lower`, `upper`.
#' @examples
#' \donttest{
#' set.seed(1)
#' sim <- function(n) {
#'   X <- rnorm(n, 1); A <- rbinom(n, 1, 0.5)
#'   T <- rexp(n, 0.15 * exp(-0.6 * A + 0.2 * A * X + 0.4 * X)); C <- pmin(rexp(n, 0.05), 6)
#'   data.frame(time = pmin(T, C), status = as.integer(T <= C), A = A, X = X)
#' }
#' fit <- gbi(gbi_cox(survival::Surv(time, status) ~ A * X), sim(300), list(sim(600)))
#' gbi_coef(fit, exponentiate = TRUE)
#' }
#' @export
gbi_coef <- function(x, terms = NULL, exponentiate = FALSE, level = 0.95, trace = NULL,
                     ci = c("auto", "posterior", "bootstrap"),
                     interval = c("percentile", "normal")) {
  check_gbi(x)
  ci <- match.arg(ci); interval <- match.arg(interval)
  res <- MDPL::mdpl_coef(x, terms = terms, level = level, trace = trace, ci = ci, interval = interval)
  if (exponentiate) exp_effect(res) else res
}
