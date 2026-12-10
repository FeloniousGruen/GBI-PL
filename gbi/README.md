# gbi

Generalised Bayesian fusion of a randomised trial with observational data for
**time-to-event outcomes**. A thin survival layer over the `MDPL` package: each
observational source enters through its loss (log-likelihood, Cox partial
likelihood, Fine-Gray weighted partial likelihood), down-weighted by a
borrowing weight chosen from the trial data.

Models: `gbi_cox()`, `gbi_finegray()`, `gbi_csh()`, `gbi_weibull()`,
`gbi_exponential()`, `gbi_aft()`. Workflow: `gbi()` then `gbi_coef()`,
`gbi_cate()`, `gbi_ate()`; optional `bootstrap_CI = TRUE`.

```r
fit <- gbi(gbi_cox(Surv(time, status) ~ A * X), trial, list(obs1, obs2), treat = "A")
gbi_coef(fit, exponentiate = TRUE)
gbi_cate(fit, data.frame(X = 0:2), "survival", time = 4)
```

The sources may be modelled differently from the trial with `obs_model` (e.g. Cox trial, Weibull sources); only shared parameters are borrowed.

Beyond the survival models, any block that supplies an estimate of the shared target and a covariance can be fused, matched to the trial by parameter name. Built in: GLMs and custom likelihoods (`MDPL::mdpl_glm()`, `MDPL::mdpl_custom()`, including Poisson rate models with an `offset()`), and the estimators `gbi_iptw_cox()` (marginal hazard ratio), `gbi_aipw()` (doubly robust effect) and `gbi_aipw_cate()` (a finite-dimensional doubly robust CATE, with exact leave-one-out weight selection via `type = "press"`), and `gbi_rmst()` (restricted mean survival time difference, Kaplan-Meier, g-formula or IPTW). Your own estimator goes through `gbi_estimator()` (with `delta_method()` for transformed estimates), and a source known only from a published estimate and standard error through `gbi_summary()`. `?gbi_models` lists everything. Sources from a different covariate population can be standardised to the trial's (`transport = ~ X` in `gbi_aipw()`, `gbi_aipw_cate()` and `gbi_iptw_cox()`; g-formula `gbi_rmst()`), and `gbi_profile()` and `gbi_diagnostics()` report how much was borrowed from each source and why.

Options: `method = "taylor"` (default), `"elpd"` (an in-sample ELPD proxy) or `"cv"` (gold-standard cross-validation, K-fold or `type = "if"` influence-function leave-one-out; the validation `loss` defaults to the trial loss, `gbi_brier()` is a ready-made alternative); every method starts from zero borrowing. `fuse` selects which coefficients are fused (default all); `cov = "sandwich"` (default) or `"curvature"` sets the covariance of the fused estimate.

## Vignettes

* `gbi-survival`: a first analysis, end to end.
* `gbi-models`: competing risks, parametric models and sources modelled differently from the trial.
* `gbi-weights`: how the borrowing weights are chosen (Taylor, ELPD proxy, CV), `target`, `fuse`, `loss`.
* `gbi-intervals`: posterior and bootstrap intervals, and the covariance of the fused estimate.
* `gbi-estimators`: fusing mixed likelihoods, non-likelihood estimators (RMST, IPTW Cox, AIPW, AIPW CATE), standardising to the trial's population, diagnostics, published summaries, and writing your own block.
* `gbi-cate`: hazard ratios and survival differences as a function of a covariate, with a confounded source.

Requires `MDPL`.
