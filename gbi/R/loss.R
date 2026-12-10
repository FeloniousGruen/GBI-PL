# Validation losses for method = "cv" ------------------------------------------

response_fn <- function(formula) function(data) std_surv(formula, as.data.frame(data))

# Kaplan-Meier of the censoring distribution G(t) = P(C > t), as step functions
# for G(t) and its left limit G(t-)
cens_km <- function(sv) {
  f <- survival::survfit(survival::Surv(sv$stop, 1 - sv$event) ~ 1)
  list(at = stats::stepfun(f$time, c(1, f$surv)),
       minus = stats::stepfun(f$time, c(1, f$surv), right = TRUE))
}

#' Inverse-censoring-weighted Brier loss at a time horizon
#'
#' A validation loss for [gbi()] with `method = "cv"`, for judging the fused
#' model by how well it predicts survival to `time` for held-out trial
#' patients,
#' \deqn{\frac{I(T \le t, \Delta = 1)}{G(T-)}\, S(t)^2 +
#'   \frac{I(T > t)}{G(t)}\, \{1 - S(t)\}^2,}
#' where \eqn{S(t)} is the survival probability predicted from the fused
#' coefficients (with the Breslow baseline hazard of the trial, or the
#' parametric baseline) and \eqn{G} is the Kaplan-Meier estimate of the
#' censoring distribution in the trial. Available for [gbi_cox()] and the
#' parametric models. The default validation loss of [gbi()] is the trial's own
#' loss, so this is only needed when the aim is prediction at a fixed time.
#'
#' A loss is a function `function(Theta, data, model)` returning one value per
#' row of `data` (lower is better); `Theta` has the matching row of fused
#' parameters for each row of `data`. Write your own for any other score.
#'
#' @param time the horizon \eqn{t}.
#' @return a loss function for the `loss` argument of [gbi()].
#' @examples
#' loss <- gbi_brier(3)
#' @export
gbi_brier <- function(time) {
  if (!is.numeric(time) || length(time) != 1L || !is.finite(time) || time <= 0)
    stop("`time` must be a single positive number")
  force(time)
  function(Theta, data, model) {
    if (is.null(model$surv_rows))
      stop("gbi_brier() is available for gbi_cox() and the parametric models", call. = FALSE)
    r <- model$response(data)
    S <- model$surv_rows(Theta, data, time)
    Gm <- pmax(model$cens_surv$minus(r$stop), 0.01)
    Gt <- max(model$cens_surv$at(time), 0.01)
    (r$event == 1 & r$stop <= time) / Gm * S^2 + (r$stop > time) / Gt * (1 - S)^2
  }
}
