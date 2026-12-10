# Ready-made estimator blocks --------------------------------------------------
#
# Standard estimators that do not come from a shared likelihood. Each is a
# gbi_estimator() with a documented parameter name (the treatment variable), so
# it can be the trial model or any source.

ps_weights <- function(ps, data) {
  treat <- all.vars(ps)[1]
  e <- stats::fitted(stats::glm(ps, stats::binomial(), data))
  a <- data[[treat]]
  p1 <- mean(a)
  ifelse(a == 1, p1 / e, (1 - p1) / (1 - e))
}

# weights that carry a source's covariate distribution to the trial's: the
# odds of trial membership given `transport`, rescaled to mean one. All ones
# when no transport formula or no trial data (the estimator is the trial).
transport_weights <- function(transport, data, target) {
  if (is.null(transport) || is.null(target)) return(rep(1, nrow(data)))
  vars <- all.vars(transport)
  miss <- setdiff(vars, names(target))
  if (length(miss))
    stop("the trial data lack the `transport` variable(s): ", paste(miss, collapse = ", "), call. = FALSE)
  st <- rbind(data[vars], target[vars])
  st$.z <- rep(c(0, 1), c(nrow(data), nrow(target)))
  m <- stats::glm(stats::update(transport, .z ~ .), stats::binomial(), st)
  pr <- stats::predict(m, data, type = "response")
  w <- pr / (1 - pr) * nrow(data) / nrow(target)
  w / mean(w)
}

#' Marginal hazard ratio by inverse-probability weighting
#'
#' A weighted Cox model `Surv(time, status) ~ A` with stabilised weights from
#' a logistic propensity model fitted in each data set. This estimates the
#' *marginal* hazard ratio, so a source can adjust for different (or more)
#' confounders than the others and still estimate the same quantity as a
#' randomised trial; this is the case that a common likelihood cannot handle.
#' The covariance is the robust (sandwich) one from the weighted partial
#' likelihood and does not account for estimation of the propensity score,
#' which is conservative.
#'
#' The parameter is named after the treatment (the left-hand side of `ps`).
#'
#' @param formula `Surv(time, status) ~ A`, with the treatment as the only term.
#' @param ps propensity formula, e.g. `A ~ X1 + X2`. Use `A ~ 1` for a
#'   randomised trial.
#' @param transport optional one-sided formula, e.g. `~ X1 + X2`. In a source
#'   the weights are multiplied by the odds of being in the trial given these
#'   covariates, so that the hazard ratio refers to the **trial's** covariate
#'   distribution rather than the source's. Without it each source estimates
#'   the marginal hazard ratio in its own population, which differs from the
#'   trial's whenever the effect varies with the covariates. Has no effect
#'   when the specification is fitted to the trial. The estimation of these
#'   weights is not reflected in the covariance.
#' @return a specification for [gbi()].
#' @seealso [gbi_estimator()], [gbi_aipw()], [gbi_rmst()]
#' @examples
#' gbi_iptw_cox(survival::Surv(time, status) ~ A, A ~ X)
#' @export
gbi_iptw_cox <- function(formula, ps, transport = NULL) {
  treat <- all.vars(ps)[1]
  gbi_estimator(function(data, target = NULL) {
    data$.w <- ps_weights(ps, data) * transport_weights(transport, data, target)
    m <- survival::coxph(formula, data = data, weights = .w, robust = TRUE, model = TRUE, x = TRUE, y = TRUE)
    list(par = stats::setNames(stats::coef(m), treat), vcov = matrix(stats::vcov(m), 1),
         influence = matrix(stats::residuals(m, type = "dfbeta", weighted = TRUE), ncol = 1))
  }, treatment_terms = function(tr) treat,
  label = paste0("IPTW Cox: ", deparse1(formula)))
}

#' Augmented inverse-probability-weighted average treatment effect
#'
#' The doubly robust estimate of the average treatment effect for a continuous
#' or binary outcome (a mean or risk difference), from an outcome regression
#' fitted in each arm and a logistic propensity model. The covariance is the
#' empirical variance of the influence function. Because it is an average of
#' unit-level pseudo-values, `method = "cv"` works without a `loss` (it scores
#' the squared error to the held-out pseudo-values), also with
#' `type = "press"`. It supplies a `contrast`, so [gbi_ate()] reports it.
#'
#' The parameter is named after the treatment (the left-hand side of `ps`).
#' This is [gbi_aipw_cate()] with the constant basis.
#'
#' @param outcome outcome regression formula without the treatment, e.g.
#'   `Y ~ X1 + X2`.
#' @param ps propensity formula, e.g. `A ~ X1 + X2`.
#' @param family `gaussian()` (default) or `binomial()` for the outcome model.
#' @param transport optional one-sided formula, e.g. `~ X1 + X2`: in a source
#'   the effect is averaged over the **trial's** covariate distribution
#'   (units are weighted by the odds of being in the trial given these
#'   covariates) instead of the source's own. See [gbi_iptw_cox()].
#' @param folds optional number of folds for cross-fitting the nuisance
#'   models (outcome regressions and propensity score): each unit's nuisance
#'   predictions come from models fitted on the other folds. Recommended with
#'   flexible nuisance models and for honest `type = "press"` validation.
#' @return a specification for [gbi()].
#' @seealso [gbi_estimator()], [gbi_aipw_cate()], [gbi_iptw_cox()]
#' @examples
#' gbi_aipw(Y ~ X, A ~ X)
#' @export
gbi_aipw <- function(outcome, ps, family = stats::gaussian(), transport = NULL, folds = NULL)
  aipw_spec(outcome, ps, ~ 1, family, transport, folds, "AIPW")

#' Doubly robust CATE model
#'
#' A finite-dimensional model for the conditional effect,
#' \eqn{\tau(L) = g(L)^\top \beta}, estimated by regressing the AIPW
#' pseudo-outcome on the basis \eqn{g(L)} (least squares, sandwich
#' covariance). The coefficients are named like the treatment terms of a
#' linear model, so `A` is the effect at `basis = ~ 1` and `A:X1` is the
#' modification by `X1`; a source analysed by a linear model with the same
#' treatment interactions (`MDPL::mdpl_glm(Y ~ A * X1 + ...)`) is matched to
#' it by name. The trial-side least-squares structure makes
#' `method = "cv", type = "press"` available: the exact leave-one-out
#' prediction error of the fused CATE, with no refitting.
#'
#' @inheritParams gbi_aipw
#' @param basis one-sided formula for the basis, e.g. `~ X1 + X2` (with an
#'   intercept, the default for formulas). Every source must use the same
#'   basis, and the trial data must contain its variables.
#' @return a specification for [gbi()]. [gbi_cate()] evaluates the fused
#'   \eqn{g(L)^\top\beta} at `newdata`.
#' @seealso [gbi_aipw()], [gbi_estimator()]
#' @examples
#' gbi_aipw_cate(Y ~ X1 + X2, A ~ X1 + X2, basis = ~ X1)
#' @export
gbi_aipw_cate <- function(outcome, ps, basis = ~ 1, family = stats::gaussian(),
                          transport = NULL, folds = NULL)
  aipw_spec(outcome, ps, basis, family, transport, folds, "AIPW CATE")

aipw_nuisance <- function(data, treat, outcome, ps, family, folds) {
  n <- nrow(data); a <- data[[treat]]
  one <- function(tr, te) {
    e <- stats::predict(stats::glm(ps, stats::binomial(), data[tr, , drop = FALSE]),
                        data[te, , drop = FALSE], type = "response")
    mu <- function(arm) {
      d <- data[tr[a[tr] == arm], , drop = FALSE]
      stats::predict(stats::glm(outcome, family, d), data[te, , drop = FALSE], type = "response")
    }
    list(e = e, m1 = mu(1), m0 = mu(0))
  }
  if (is.null(folds)) return(one(seq_len(n), seq_len(n)))
  id <- sample(rep_len(seq_len(folds), n))
  out <- list(e = numeric(n), m1 = numeric(n), m0 = numeric(n))
  for (f in seq_len(folds)) {
    te <- which(id == f); r <- one(which(id != f), te)
    for (k in names(out)) out[[k]][te] <- r[[k]]
  }
  out
}

aipw_spec <- function(outcome, ps, basis, family, transport, folds, label) {
  treat <- all.vars(ps)[1]
  y <- all.vars(outcome)[1]
  const <- identical(deparse1(basis), "~1")
  gmat <- function(d) if (const) matrix(1, nrow(d), 1, dimnames = list(NULL, "(Intercept)"))
                      else stats::model.matrix(basis, d)
  gbi_estimator(function(data, target = NULL) {
    a <- data[[treat]]; yy <- data[[y]]
    nu <- aipw_nuisance(data, treat, outcome, ps, family, folds)
    psi <- nu$m1 - nu$m0 + a * (yy - nu$m1) / nu$e - (1 - a) * (yy - nu$m0) / (1 - nu$e)
    G <- gmat(data)
    nm <- ifelse(colnames(G) == "(Intercept)", treat, paste0(treat, ":", colnames(G)))
    w <- transport_weights(transport, data, target)
    A <- crossprod(G, G * w)
    beta <- solve(A, crossprod(G, w * psi))
    r <- psi - as.numeric(G %*% beta)
    infl <- (G * (w * r)) %*% solve(A)
    p <- length(beta)
    loglik <- function(Theta) {
      Theta <- matrix(Theta, ncol = p)
      t(vapply(seq_len(nrow(Theta)), function(s) -w * (psi - as.numeric(G %*% Theta[s, ]))^2 / 2,
               numeric(nrow(G))))
    }
    list(par = stats::setNames(as.numeric(beta), nm), vcov = crossprod(infl),
         influence = infl, loglik_mat = loglik,
         linear = if (all(w == 1)) list(G = G, y = psi, sigma2 = mean(r^2)))
  }, contrast = function(newdata, tr) if (const) matrix(1, nrow(newdata), 1) else gmat(newdata),
  label = paste0(label, ": ", deparse1(outcome)))
}

# restricted mean of a right-continuous step survival curve up to tau
rmst_curve <- function(time, surv, tau) {
  o <- order(time); time <- time[o]; surv <- surv[o]
  keep <- time < tau
  t <- c(0, time[keep], tau)
  s <- c(1, surv[keep])
  sum(s * diff(t))
}

#' Restricted mean survival time difference
#'
#' The difference in restricted mean survival time up to `tau` between the
#' treated and untreated, a target that every source can estimate whatever its
#' covariates or its model. Three estimators:
#'
#' * `"km"`: Kaplan-Meier in each arm, with the analytic standard error. Right
#'   for a randomised trial.
#' * `"gformula"`: a Cox model with the covariates in `adjust`, standardised
#'   under each treatment over the covariate distribution of the **trial**
#'   when fitted to a source (the source's own when it is the trial, or when
#'   no trial data are available). The trial data must contain the `adjust`
#'   variables.
#' * `"iptw"`: Kaplan-Meier with stabilised propensity weights from `ps`; with
#'   `transport` the weights also carry the source to the trial's covariate
#'   distribution.
#'
#' Standardising to the trial is what makes a source estimate the same
#' marginal quantity as the trial when the effect varies with the covariates
#' and the covariate distributions differ.
#'
#' The `"gformula"` and `"iptw"` covariances are bootstrap estimates (`B`
#' resamples within treatment arm).
#'
#' The parameter is named after the treatment.
#'
#' @param formula `Surv(time, status) ~ A`.
#' @param tau the restriction time; must be the same in every source.
#' @param method estimator, see above.
#' @param adjust one-sided formula of covariates for `"gformula"`, e.g. `~ X1 + X2`.
#' @param ps propensity formula for `"iptw"`, e.g. `A ~ X1 + X2`.
#' @param B bootstrap replicates for the covariance.
#' @param transport optional one-sided formula for `"iptw"`, e.g. `~ X1 + X2`;
#'   see [gbi_iptw_cox()].
#' @return a specification for [gbi()].
#' @seealso [gbi_estimator()], [gbi_iptw_cox()]
#' @examples
#' gbi_rmst(survival::Surv(time, status) ~ A, tau = 4)
#' @export
gbi_rmst <- function(formula, tau, method = c("km", "gformula", "iptw"),
                     adjust = NULL, ps = NULL, B = 100L, transport = NULL) {
  method <- match.arg(method)
  treat <- all.vars(formula[[3]])[1]
  if (method == "gformula" && is.null(adjust)) stop("`adjust` is needed for method = \"gformula\"")
  if (method == "iptw" && is.null(ps)) stop("`ps` is needed for method = \"iptw\"")
  point <- function(d, target = NULL) {
    a <- d[[treat]]
    if (method == "gformula") {
      f <- stats::update(formula, stats::as.formula(paste(". ~", treat, "+", deparse1(adjust[[2]]))))
      m <- survival::coxph(f, d, model = TRUE)
      cf <- stats::coef(m)
      design <- function(dat) stats::model.matrix(stats::delete.response(stats::terms(m)), dat)[, -1, drop = FALSE]
      s0 <- survival::survfit(m, newdata = d[1, , drop = FALSE])
      H0 <- -log(s0$surv) / exp(sum(design(d[1, , drop = FALSE]) * cf))
      std <- if (is.null(target)) d else target
      miss <- setdiff(all.vars(adjust), names(std))
      if (length(miss))
        stop("the trial data lack the `adjust` variable(s): ", paste(miss, collapse = ", "), call. = FALSE)
      rm <- function(arm) {
        nd <- std; nd[[treat]] <- arm
        e <- exp(as.numeric(design(nd) %*% cf))
        rmst_curve(s0$time, vapply(H0, function(h) mean(exp(-h * e)), 1), tau)
      }
      return(rm(1) - rm(0))
    }
    w <- if (method == "iptw") ps_weights(ps, d) * transport_weights(transport, d, target) else rep(1, nrow(d))
    arm_rm <- function(arm) {
      da <- d[a == arm, , drop = FALSE]; da$.w <- w[a == arm]
      sf <- survival::survfit(stats::as.formula(paste(deparse1(formula[[2]]), "~ 1")), da, weights = .w)
      rmst_curve(sf$time, sf$surv, tau)
    }
    arm_rm(1) - arm_rm(0)
  }
  gbi_estimator(function(data, target = NULL) {
    est <- point(data, target)
    if (method == "km") {
      sf <- survival::survfit(stats::as.formula(paste(deparse1(formula[[2]]), "~", treat)), data)
      tb <- summary(sf, rmean = tau)$table
      v <- sum(tb[, "se(rmean)"]^2)
    } else {
      v <- stats::var(vapply(seq_len(B), function(b) point(resample_arm(data, treat), target), 1))
    }
    list(par = stats::setNames(est, treat), vcov = matrix(v, 1))
  }, contrast = function(newdata, tr) matrix(1, nrow(newdata), 1),
  treatment_terms = function(tr) treat,
  label = paste0("RMST difference (", method, ", tau = ", tau, ")"))
}

utils::globalVariables(".w")
