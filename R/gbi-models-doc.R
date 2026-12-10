#' Models and estimators available in gbi
#'
#' Every model below can be the trial model (`model`) or the model of a source
#' (`obs_model`), and models can be mixed freely: the parameters they share
#' *by name* are fused, the others are left alone. Anything not listed can be
#' added at one of three levels (last section).
#'
#' @section Survival models (shared hazard-ratio scale):
#' | specification | model |
#' |---|---|
#' | [gbi_cox()] | Cox proportional hazards (partial likelihood; left truncation) |
#' | [gbi_weibull()], [gbi_exponential()] | parametric proportional hazards |
#' | [gbi_aft()] | accelerated failure time: log-normal, log-logistic, Weibull |
#' | [gbi_finegray()] | Fine-Gray subdistribution hazard (competing risks) |
#' | [gbi_csh()] | cause-specific hazards (competing risks) |
#'
#' Cox, Weibull and exponential models, and Weibull PH and AFT, are converted
#' to each other automatically. These models give hazard ratios and
#' survival-scale effects ([gbi_cate()], [gbi_ate()]).
#'
#' @section Likelihood-based models of any outcome:
#' | specification | model |
#' |---|---|
#' | `MDPL::mdpl_glm(formula, family)` | Gaussian, binomial, Poisson, Gamma GLMs; use `offset(log(followup))` for rates |
#' | `MDPL::mdpl_causl()` | frugal (copula) models from the `causl` package |
#' | `MDPL::mdpl_custom(loglik, start)` | any smooth log-likelihood you write |
#'
#' @section Estimators without a shared likelihood:
#' | specification | estimates | parameter |
#' |---|---|---|
#' | [gbi_iptw_cox()] | marginal hazard ratio by inverse-probability weighting | treatment |
#' | [gbi_aipw()] | doubly robust mean or risk difference | treatment |
#' | [gbi_aipw_cate()] | doubly robust CATE: AIPW pseudo-outcome regressed on a basis | `A`, `A:X1`, ... |
#' | [gbi_rmst()] | restricted mean survival time difference: Kaplan-Meier, g-formula or IPTW | treatment |
#' | [gbi_summary()] | a published estimate and covariance, no individual data | any |
#'
#' @section Same target population:
#' A marginal effect (a hazard ratio, an RMST or mean difference) depends on
#' the covariate distribution it is averaged over, so a source from a
#' different population estimates a different number whenever the effect varies
#' with the covariates. [gbi_aipw()], [gbi_aipw_cate()] and [gbi_iptw_cox()]
#' take `transport = ~ X1 + X2`, which weights a source by the odds of being in
#' the trial given those covariates, and [gbi_rmst()] with `"gformula"`
#' standardises to the trial's covariates. `gbi()` passes the trial data to
#' these estimators when it fits a source; a user estimator gets it by taking
#' a second argument named `target` in [gbi_estimator()].
#'
#' @section Reporting:
#' [gbi_profile()] shows the selection criterion, the fused estimate and its
#' standard error as each source's weight varies, and [gbi_diagnostics()]
#' tabulates for each source the discrepancy from the trial, the shift it
#' causes, its information share and the sensitivity of the criterion to its
#' weight, with a summary of source cancellation.
#'
#' @section Choosing the weights:
#' `method = "taylor"` (default), `"elpd"` and `"cv"`. With `"cv"`,
#' `type = "kfold"`, `"if"` and, when the trial is a linear regression
#' (Gaussian GLM, [gbi_aipw_cate()], or any estimator that returns `linear`),
#' `"press"`: the exact leave-one-out error with no refitting.
#'
#' @section Adding your own:
#' 1. **A likelihood**: `MDPL::mdpl_custom()`. Write the per-row
#'    log-likelihood; gradients, information and sandwich are numerical.
#' 2. **An estimator**: [gbi_estimator()]. Write a function from a data set to
#'    `list(par, vcov)` (and optionally `influence` or `pseudo`). Anything
#'    with an asymptotically linear estimate and a covariance qualifies.
#' 3. **A transformation**: [delta_method()] moves an estimate and covariance
#'    to the shared scale (e.g. log hazard ratio).
#'
#' The sources are matched to the trial by parameter name. That shared names
#' mean the same quantity is an assertion by the user; `gbi` checks it only
#' among its own survival models.
#' @name gbi_models
#' @aliases gbi-models
NULL
