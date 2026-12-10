# Model object ---------------------------------------------------------------

new_gbi_model <- function(par, OI, sandwich, n, loglik_mat, effect_at, link_contrast,
                          treatment_terms, estimands, ratio_name, horizon, label, ...) {
  p <- length(par)
  effect <- function(Theta, newdata, treat, scale = "response") {
    if (scale == "link")
      return(matrix(Theta, ncol = p) %*% t(link_contrast(newdata, treat)))
    stop("Survival-scale effects need a time: use gbi_cate() or gbi_ate() with ",
         "estimand = \"", setdiff(estimands, "ratio")[1], "\" and `time`", call. = FALSE)
  }
  contrast <- function(newdata, treat, scale = "response")
    if (scale == "link") link_contrast(newdata, treat) else NULL
  MDPL::new_mdpl_model(par, OI, sandwich, n, loglik_mat, effect, contrast,
                       treatment_terms = treatment_terms,
                       effect_at = effect_at, estimands = estimands,
                       ratio_name = ratio_name, horizon = horizon, label = label, ...)
}

new_gbi_spec <- function(fit, formula, label)
  structure(list(fit = fit, formula = formula, label = label),
            class = c("gbi_spec", "mdpl_spec"))

# link-scale contrast for a block of `p` parameters of which `cols` are linear
# in the design
block_contrast <- function(ds, p, cols) {
  function(newdata, treat) {
    L <- matrix(0, nrow(as.data.frame(newdata)), p)
    L[, cols] <- ds$new(newdata, treat, 1) - ds$new(newdata, treat, 0)
    L
  }
}

#' Cox proportional hazards specification
#'
#' The loss is the Cox partial likelihood with Breslow handling of ties. The
#' baseline hazard is left unspecified, so the trial and every observational
#' source may have a completely different baseline hazard: only the regression
#' coefficients are shared and weighted. Delayed entry (left truncation) is
#' supported through `Surv(start, stop, event)`.
#'
#' The information is the observed information of the partial likelihood and
#' the robust covariance is the sandwich built from the score residuals
#' (`type = "dfbeta"` of [survival::coxph()]). Per-subject partial
#' likelihood contributions are used by `method = "elpd"`.
#'
#' The treatment must be a numeric 0/1 column on the right-hand side;
#' interactions with covariates give a conditional effect. Survival-scale
#' effects (survival and restricted-mean differences) use the Breslow baseline
#' hazard re-estimated from the trial at each coefficient vector.
#'
#' @param formula `Surv(time, status) ~ A * X` or
#'   `Surv(start, stop, status) ~ A * X`.
#' @return a model specification, to be passed to [gbi()].
#' @examples
#' gbi_cox(survival::Surv(time, status) ~ A * X)
#' @export
gbi_cox <- function(formula) {
  new_gbi_spec(function(data) fit_cox(formula, as.data.frame(data)), formula,
               paste0("Cox PH: ", deparse1(formula)))
}

fit_cox <- function(formula, data) {
  sv <- std_surv(formula, data)
  ds <- make_design(formula[-2], data, intercept = FALSE)
  X <- ds$X; n <- nrow(X); p <- ncol(X)
  cp <- cp_setup(sv$start, sv$stop, sv$event)
  fit <- fit_cp_cox(sv$start, sv$stop, sv$event, X)
  par <- fit$par
  sand <- crossprod(fit$U)
  loglik_mat <- function(Theta) {
    Theta <- matrix(Theta, ncol = p)
    t(vapply(seq_len(nrow(Theta)), function(s) cp_loglik(cp, as.numeric(X %*% Theta[s, ])),
             numeric(n)))
  }
  effect_at <- function(Theta, newdata, treat, estimand, time) {
    Theta <- matrix(Theta, ncol = p)
    X1 <- ds$new(newdata, treat, 1); X0 <- ds$new(newdata, treat, 0)
    out <- matrix(NA_real_, nrow(Theta), nrow(X1))
    for (s in seq_len(nrow(Theta))) {
      th <- Theta[s, ]
      dH <- cp_dH(cp, as.numeric(X %*% th))
      out[s, ] <- step_arm(cp$u, dH, as.numeric(X1 %*% th), estimand, time) -
                  step_arm(cp$u, dH, as.numeric(X0 %*% th), estimand, time)
    }
    out
  }
  surv_rows <- function(Theta, newdata, time) {
    Xn <- ds$new(newdata, NULL, NULL)
    vapply(seq_len(nrow(Xn)), function(i) {
      th <- Theta[i, ]
      dH <- cp_dH(cp, as.numeric(X %*% th))
      exp(-sum(dH[cp$u <= time]) * exp(sum(Xn[i, ] * th)))
    }, numeric(1))
  }
  new_gbi_model(par, fit$OI, sand, n, loglik_mat, effect_at,
                block_contrast(ds, p, seq_len(p)),
                function(treat) terms_with(names(par), treat),
                estimands = c("ratio", "survival", "rmst"), ratio_name = "hazard ratio",
                horizon = max(sv$stop), label = "cox", family = "ph",
                dfbeta = fit$U, surv_rows = surv_rows, response = response_fn(formula),
                cens_surv = cens_km(sv))
}
