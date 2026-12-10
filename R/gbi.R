#' Fuse a trial with observational sources for a survival outcome
#'
#' Fits the survival model to the trial and to each observational source,
#' chooses one borrowing weight per source from the trial data, and returns
#' the fused generalised posterior. The posterior is
#' \deqn{\pi(\theta \mid D) \propto \exp\{-\ell_E(\theta) - \sum_k \eta_k
#'   \ell_k(\theta)\}\,\pi(\theta),}
#' where \eqn{\ell} is the model's loss: a log-likelihood for the parametric
#' models, the Cox partial likelihood for [gbi_cox()] and the weighted partial
#' likelihood for [gbi_finegray()]. It is evaluated in its normal
#' approximation. This is a thin layer over [MDPL::mdpl()]: the weights, the
#' posterior and the options `method`, `target` and `trace_mult` are those of
#' MDPL, and the result is also an `mdpl` object.
#'
#' Because the partial-likelihood losses are not true likelihoods, the default
#' is `robust = TRUE`: each source contributes its inverse robust (sandwich)
#' covariance as information, which calibrates the loss for misspecification
#' and for estimated weights. Use `robust = FALSE` to use the model-based
#' information of a correctly specified likelihood.
#'
#' @param model a specification from [gbi_cox()], [gbi_finegray()],
#'   [gbi_csh()], [gbi_weibull()], [gbi_exponential()] or [gbi_aft()], or any
#'   other specification: [gbi_estimator()] (an arbitrary estimator and
#'   covariance) or [MDPL::mdpl_custom()] / [MDPL::mdpl_glm()] (a likelihood
#'   you write). The same specification is fitted to the trial and to every
#'   source unless `obs_model` says otherwise. Survival-scale effects need a
#'   gbi survival model for the trial.
#' @param data_exp trial data frame.
#' @param data_obs list of observational data frames (one weight each), or a
#'   single data frame.
#' @param treat name of the numeric 0/1 treatment variable.
#' @param target optional, `method = "taylor"` only. By default (`NULL`) the
#'   borrowing is judged on every parameter, or on the fused block when `fuse`
#'   selects a subset. `"cate"` restricts it to the treatment-effect
#'   parameters, so differences in baseline hazard or shape are not penalised;
#'   or name parameters explicitly.
#' @param method how the borrowing weights are chosen, always starting from
#'   zero borrowing (a single start). `"taylor"` (default) is the fast
#'   quadratic criterion. `"elpd"` is an ELPD *proxy*: WAIC of the trial loss,
#'   which is in-sample and so only a proxy for out-of-sample predictive
#'   accuracy. `"cv"` is the gold standard, cross-validation of the fused
#'   estimate on held-out trial units (see `loss`); it is slower and is not the
#'   default.
#' @param trace_mult trace multipliers of the Taylor surrogate. `t2`
#'   (leave-one-out, the default everywhere) borrows more; `t1` (the Jensen
#'   bound) is more conservative and is selected with `trace = "t1"` in the
#'   effect functions.
#' @param fuse which coefficients are fused: `NULL` or `"all"` (default, the
#'   whole parameter vector, for every model), `"treatment"` (the treatment
#'   terms), or a character vector of parameter names. Each source is first
#'   profiled down to the fused block (its marginal estimate and information
#'   for those parameters), and the other trial parameters receive no
#'   source information (they move only through their correlation with the
#'   fused block). Not available with `pooled = TRUE`.
#' @param metric optional, `method = "taylor"` only: the quadratic form on the
#'   parameters used to judge the fused estimate, a `p x p` matrix or a
#'   function of the trial model returning one. By default it is the trial
#'   curvature.
#' @param cov covariance of the fused estimate: `"sandwich"` (default) uses the
#'   sampling variance of the fused estimator,
#'   \eqn{S^{-1}(\hat{I}_e + \sum_k \eta_k^2 \hat{I}_k)S^{-1}} with
#'   \eqn{S = \hat{I}_e + \sum_k \eta_k \hat{I}_k} and sandwich-based
#'   information; `"curvature"` is the generalised-posterior covariance
#'   \eqn{S^{-1}}, which is wider. Neither accounts for the estimation of
#'   `eta`; use `bootstrap_CI = TRUE` for that.
#' @param pooled stack the sources and use one weight.
#' @param robust use the inverse sandwich covariance as information (default).
#' @param bootstrap_CI if `TRUE`, bootstrap the whole procedure `B` times:
#'   resample the trial and every source within treatment arm, refit, reselect
#'   the weights, and keep the replicates, including the re-estimated
#'   baseline hazard. [gbi_cate()], [gbi_ate()] and [gbi_coef()] then give
#'   bootstrap intervals by default.
#' @param B number of bootstrap replicates.
#' @param boot_seed optional seed for the bootstrap.
#' @param obs_model optional, to model the sources differently from the trial:
#'   a specification used for every source, or a list with one specification
#'   per source. The trial is still fitted with `model`; each source is brought
#'   into the trial model's parameterisation and only the parameters the two
#'   models share are borrowed (the source's other parameters are profiled
#'   out, and the trial's other parameters are not informed by that source).
#'   Allowed mixes among the survival models are [gbi_cox()], [gbi_weibull()]
#'   and [gbi_exponential()] with each other, and [gbi_aft()] with
#'   `dist = "weibull"` with [gbi_weibull()] (converted to hazard ratios).
#'   Any other pairing (a [gbi_estimator()], a [MDPL::mdpl_custom()] or GLM
#'   specification on either side) is matched **by parameter name**: the shared
#'   names are fused and it is up to you that they mean the same quantity.
#'   A source without individual data is passed as [gbi_summary()] and needs
#'   no `obs_model`. A specification that standardises to the trial's covariate
#'   distribution (`transport` in [gbi_aipw()] and [gbi_iptw_cox()], g-formula
#'   [gbi_rmst()]) receives the trial data automatically when it is fitted to a
#'   source, which makes `gbi()` take this route. Studies that target different
#'   quantities cannot be merged and give an error: a different estimand
#'   (event type, cause-specific versus subdistribution), or different
#'   covariates in the formula (hazard ratios are not collapsible, so a
#'   coefficient adjusted for different covariates is a different quantity).
#'   Not available with `pooled = TRUE`.
#' @param ... for `method = "elpd"`, passed to [MDPL::elpd_eta()]; for
#'   `method = "cv"`, to [MDPL::cv_eta()], notably `type` (`"kfold"`, the
#'   default, or `"if"`, influence-function leave-one-out from the models'
#'   `dfbeta`, with no refitting, or `"press"`, the exact leave-one-out error of
#'   the fused fit when the trial model is a linear regression: a Gaussian
#'   GLM or [gbi_aipw_cate()], with no refitting and no `loss`), `folds`, `grid`
#'   and `loss`. `loss` is the
#'   validation loss `function(Theta, data, model)`, one value per held-out
#'   trial row, lower being better; the default is the trial loss. See
#'   [gbi_brier()] for a loss at a fixed time.
#' @return an object of class `c("gbi", "mdpl")`; see [MDPL::mdpl()]. `eta` has
#'   one row per source and one column per trace multiplier.
#' @examples
#' set.seed(1)
#' sim <- function(n, bias = 0) {
#'   X <- rnorm(n, 1); U <- rnorm(n)
#'   A <- rbinom(n, 1, if (bias == 0) 0.5 else plogis(X - 1 + bias * U))
#'   lp <- -0.6 * A + 0.2 * A * X + 0.4 * X + bias * U
#'   T <- (-log(runif(n)) / (0.15 * exp(lp)))^(1 / 1.3)
#'   C <- pmin(rexp(n, 0.05), 6)
#'   data.frame(time = pmin(T, C), status = as.integer(T <= C), A = A, X = X)
#' }
#' fit <- gbi(gbi_cox(survival::Surv(time, status) ~ A * X), sim(300),
#'            list(clean = sim(800), confounded = sim(800, 1)), treat = "A")
#' fit
#' gbi_coef(fit, exponentiate = TRUE)
#' @export
gbi <- function(model, data_exp, data_obs, treat = "A", target = NULL,
                method = c("taylor", "elpd", "cv"), trace_mult = c(1, 2), pooled = FALSE,
                robust = TRUE, bootstrap_CI = FALSE, B = 500L, boot_seed = NULL,
                obs_model = NULL, fuse = NULL, metric = NULL,
                cov = c("sandwich", "curvature"), ...) {
  method <- match.arg(method)
  cov <- match.arg(cov)
  if (!inherits(model, "mdpl_spec"))
    stop("`model` must be a specification such as gbi_cox(), gbi_weibull(), gbi_estimator() ",
         "or MDPL::mdpl_custom()")
  if (is.data.frame(data_obs)) data_obs <- list(data_obs)
  if (identical(fuse, "all")) fuse <- NULL
  has_summary <- vapply(data_obs, is_summary, NA)
  obs_specs <- if (is.null(obs_model)) rep(list(model), length(data_obs))
               else if (inherits(obs_model, "mdpl_spec")) rep(list(obs_model), length(data_obs))
               else obs_model
  if (length(obs_specs) != length(data_obs) || !all(vapply(obs_specs, inherits, NA, "mdpl_spec")))
    stop("`obs_model` must be one specification or a list with one specification per source")
  needs_target <- any(vapply(obs_specs, function(o) isTRUE(o$uses_target), NA) & !has_summary)
  if (!is.null(obs_model) || !is.null(fuse) || any(has_summary) || needs_target) {
    if (pooled) stop("`obs_model`, `fuse`, summary sources and estimators that standardise to the ",
                     "trial population cannot be combined with `pooled = TRUE`")
    obs_specs[has_summary] <- list(summary_spec)
    if (!is.null(fuse) && is.null(target) && is.null(metric) && method == "taylor")
      target <- resolve_fuse(model$fit(as.data.frame(data_exp)), fuse, treat)
    model <- mixed_spec(model, obs_specs, fuse, treat)
    data_exp <- tag_role(data_exp, 0L)
    data_obs <- Map(tag_role, data_obs, seq_along(data_obs))
  }
  fit <- MDPL::mdpl(model, data_exp, data_obs, treat = treat, target = target, method = method,
                    trace_mult = trace_mult, pooled = pooled, robust = robust,
                    metric = metric, bootstrap_CI = FALSE, cate = FALSE, ate = FALSE, coef = FALSE, ...)
  fit <- sampling_cov(fit, cov)
  class(fit) <- c("gbi", class(fit))
  if (bootstrap_CI) fit$boot <- gbi_bootstrap(fit, B, boot_seed)
  fit
}

# meat of the sandwich for one model: I S I, in the information that is added
meat_info <- function(m, robust) {
  if (robust) return(MDPL::model_info(m, TRUE))
  if (!is.null(m$sandwich)) m$OI %*% m$sandwich %*% m$OI else m$OI
}

# replace the curvature covariance S^-1 of each trace's posterior by the sampling
# covariance S^-1 (sum_k eta_k^2 meat_k) S^-1; the curvature one is kept
sampling_cov <- function(fit, cov) {
  fit$cov_type <- cov
  if (cov == "curvature") return(fit)
  Me <- meat_info(fit$fit_exp, fit$robust)
  Mk <- lapply(fit$fit_obs, meat_info, robust = fit$robust)
  Ie <- MDPL::model_info(fit$fit_exp, fit$robust)
  Ik <- lapply(fit$fit_obs, MDPL::model_info, robust = fit$robust)
  one <- function(post) {
    eta <- post$eta
    S <- Ie; M <- Me
    for (k in seq_along(eta)) { S <- S + eta[k] * Ik[[k]]; M <- M + eta[k]^2 * Mk[[k]] }
    Si <- solve(S)
    V <- Si %*% M %*% Si
    post$curvature_cov <- post$cov
    post$cov <- `dimnames<-`((V + t(V)) / 2, dimnames(post$cov))
    post
  }
  fit$posterior <- lapply(fit$posterior, one)
  fit$rct <- one(fit$rct)
  fit
}

#' @export
print.gbi <- function(x, digits = 3, ...) {
  cat("gbi fit (", x$spec$label, ")\n", sep = "")
  cat(length(x$fit_obs), " observational source(s); weights chosen by ", x$method,
      "; scored on ", MDPL::score_desc(x),
      "; ", if (x$robust) "robust" else "model-based", " information\n", sep = "")
  shared <- x$fit_obs[[1]]$shared
  if (!is.null(shared)) cat("Fused parameters: ", paste(shared, collapse = ", "), "\n", sep = "")
  cat("Covariance of the fused estimate: ",
      if (identical(x$cov_type, "curvature")) "curvature (generalised posterior)"
      else "sandwich (sampling variance)", "\n", sep = "")
  cat("Borrowing weights eta",
      if (all(c("t1", "t2") %in% colnames(x$eta))) " (t2 is the default; t1 is more conservative)" else "",
      ":\n", sep = "")
  print(round(x$eta, digits))
  if (!is.null(x$spec$obs_specs) && any(vapply(x$spec$obs_specs, function(o) !identical(o$label, x$spec$exp_spec$label), NA))) cat("Sources are modelled differently from the trial; borrowing is on shared parameters only\n")
  if (!is.null(x$boot)) cat("Bootstrap stored (B = ", x$boot$B, ", ", x$boot$failed, " failed)\n", sep = "")
  invisible(x)
}

default_trace <- function(x) {
  nm <- names(x$posterior)
  if ("t2" %in% nm) "t2" else nm[length(nm)]
}

resample_arm <- function(d, treat) {
  d <- as.data.frame(d)
  if (is_summary(d)) return(perturb_summary(d))
  idx <- unlist(lapply(split(seq_len(nrow(d)), d[[treat]]),
                       function(g) g[sample.int(length(g), replace = TRUE)]),
                use.names = FALSE)
  d[idx, , drop = FALSE]
}

#' Bootstrap the whole fusion procedure
#'
#' Resamples the trial and every source within treatment arm, refits the
#' survival model on each, reselects the borrowing weights and stores the
#' fused coefficients, the weights and the refitted trial model of every
#' replicate. Keeping the refitted trial model matters for survival-scale
#' effects: each replicate re-estimates the baseline hazard from its own
#' resampled trial. Usually called through `gbi(..., bootstrap_CI = TRUE)`.
#'
#' @param fit a [gbi()] fit.
#' @param B number of replicates.
#' @param seed optional seed.
#' @return a list with `draws` (`B x p x traces` array of fused coefficients),
#'   `eta` (`B x K x traces`), `models` (the refitted trial models), `traces`,
#'   `B` and the number of `failed` replicates. Assign it to `fit$boot` to
#'   use it in the effect functions.
#' @export
gbi_bootstrap <- function(fit, B = 500L, seed = NULL) {
  if (!inherits(fit, "mdpl")) stop("`fit` must come from gbi()")
  if (!is.null(seed)) set.seed(seed)
  traces <- names(fit$posterior)
  treat <- fit$treat
  p <- length(fit$fit_exp$par)
  K <- nrow(fit$eta)
  draws <- array(NA_real_, c(B, p, length(traces)),
                 dimnames = list(NULL, names(fit$fit_exp$par), traces))
  etas <- array(NA_real_, c(B, K, length(traces)),
                dimnames = list(NULL, rownames(fit$eta), traces))
  models <- vector("list", B)
  for (b in seq_len(B)) {
    de <- resample_arm(fit$data_exp, treat)
    do <- lapply(fit$data_obs, resample_arm, treat)
    if (!is.null(fit$spec$obs_specs)) {
      de <- tag_role(de, 0L); do <- Map(tag_role, do, seq_along(do))
    }
    rb <- tryCatch(
      do.call(MDPL::mdpl, c(list(fit$spec, de, do,
                                 treat = treat, target = fit$target, method = fit$method,
                                 trace_mult = fit$trace_mult, pooled = fit$pooled,
                                 robust = fit$robust, metric = fit$metric,
                                 bootstrap_CI = FALSE, cate = FALSE, ate = FALSE, coef = FALSE), fit$dots)),
      error = function(e) NULL)
    if (is.null(rb) || ncol(rb$eta) != length(traces)) next
    for (j in seq_along(traces)) {
      draws[b, , j] <- rb$posterior[[j]]$mean
      etas[b, , j] <- rb$eta[, j]
    }
    models[[b]] <- rb$fit_exp
  }
  list(draws = draws, eta = etas, models = models, traces = traces, B = B,
       failed = sum(vapply(models, is.null, logical(1))))
}
