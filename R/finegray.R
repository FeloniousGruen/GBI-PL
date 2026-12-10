#' Fine-Gray subdistribution hazard specification
#'
#' The loss is the Fine-Gray weighted partial likelihood for the subdistribution
#' hazard of one event type in the presence of competing events. Subjects who
#' have a competing event stay in the risk set with inverse-probability-of-
#' censoring weights (survival::finegray()), so the unit in the fusion is still
#' the subject. The regression coefficients are log subdistribution hazard
#' ratios; the cumulative incidence of the event of interest is
#' \eqn{1 - \exp\{-\Lambda_0(t) e^{x'\beta}\}}.
#'
#' This loss is not a likelihood and the weights are estimated, so the
#' model-based information is only approximate: [gbi()] uses the robust
#' (sandwich) information by default. Delayed entry is not supported.
#'
#' @param formula `Surv(time, event) ~ A * X`. `event` is a factor whose first
#'   level means censored, or a numeric/character code with 0 meaning censored.
#' @param cause the event type of interest (a level of `event`); default the
#'   first event type.
#' @return a model specification, to be passed to [gbi()].
#' @examples
#' gbi_finegray(survival::Surv(time, event) ~ A * X, cause = "1")
#' @export
gbi_finegray <- function(formula, cause = NULL) {
  new_gbi_spec(function(data) fit_finegray(formula, as.data.frame(data), cause), formula,
               paste0("Fine-Gray: ", deparse1(formula)))
}

fit_finegray <- function(formula, data, cause) {
  cr <- cr_surv(formula, data)
  cause <- as.character(cause %||% cr$causes[1])
  if (!cause %in% cr$causes) stop("`cause` must be one of: ", paste(cr$causes, collapse = ", "))
  ds <- make_design(formula[-2], data, intercept = FALSE)
  X <- ds$X; n <- nrow(X); p <- ncol(X)
  df <- data.frame(.time = cr$time, .event = cr$event, .row = seq_len(n))
  fg <- survival::finegray(survival::Surv(.time, .event) ~ .row, data = df, etype = cause)
  row <- fg$.row
  Xe <- X[row, , drop = FALSE]
  cp <- cp_setup(fg$fgstart, fg$fgstop, fg$fgstatus, fg$fgwt)
  fit <- fit_cp_cox(fg$fgstart, fg$fgstop, fg$fgstatus, Xe, w = fg$fgwt, id = row)
  par <- fit$par
  sand <- crossprod(fit$U)
  loglik_mat <- function(Theta) {
    Theta <- matrix(Theta, ncol = p)
    t(vapply(seq_len(nrow(Theta)), function(s)
      as.numeric(rowsum(cp_loglik(cp, as.numeric(Xe %*% Theta[s, ])), row)),
      numeric(n)))
  }
  effect_at <- function(Theta, newdata, treat, estimand, time) {
    Theta <- matrix(Theta, ncol = p)
    X1 <- ds$new(newdata, treat, 1); X0 <- ds$new(newdata, treat, 0)
    out <- matrix(NA_real_, nrow(Theta), nrow(X1))
    for (s in seq_len(nrow(Theta))) {
      th <- Theta[s, ]
      dH <- cp_dH(cp, as.numeric(Xe %*% th))
      out[s, ] <- step_arm(cp$u, dH, as.numeric(X1 %*% th), estimand, time) -
                  step_arm(cp$u, dH, as.numeric(X0 %*% th), estimand, time)
    }
    out
  }
  new_gbi_model(par, fit$OI, sand, n, loglik_mat, effect_at,
                block_contrast(ds, p, seq_len(p)),
                function(treat) terms_with(names(par), treat),
                estimands = c("ratio", "cif"), ratio_name = "subdistribution hazard ratio",
                horizon = max(cr$time), label = paste0("finegray/", cause), cause = cause,
                family = paste0("fg:", cause), dfbeta = fit$U)
}
