#' Parametric survival specifications
#'
#' Likelihood-based alternatives to the Cox model. Because the baseline
#' hazard is parametric, the shape and scale parameters are part of the
#' parameter vector that is weighted, so a source with a different baseline is
#' down-weighted unless borrowing is restricted to the treatment-effect
#' parameters with `target = "cate"` in [gbi()].
#'
#' * `gbi_weibull()`: Weibull proportional hazards,
#'   \eqn{h(t|x) = k t^{k-1} \exp(x'\beta)}. The coefficients are log hazard
#'   ratios on the same scale as [gbi_cox()]; the parameter `log_shape` is
#'   \eqn{\log k}.
#' * `gbi_exponential()`: the same with \eqn{k = 1}.
#' * `gbi_aft()`: accelerated failure time model,
#'   \eqn{\log T = x'\beta + \sigma\varepsilon}, with log-normal, log-logistic
#'   or Weibull errors. The coefficients are log time ratios; the parameter
#'   `log_sigma` is \eqn{\log\sigma}.
#'
#' The formula must contain an intercept (the default). Right censoring only.
#' The information is the numerical Hessian of the log-likelihood and the
#' robust covariance the numerical sandwich.
#'
#' @param formula `Surv(time, status) ~ A * X`.
#' @param dist error distribution of the AFT model.
#' @return a model specification, to be passed to [gbi()].
#' @examples
#' gbi_weibull(survival::Surv(time, status) ~ A * X)
#' gbi_aft(survival::Surv(time, status) ~ A * X, dist = "lognormal")
#' @name gbi_parametric
NULL

#' @rdname gbi_parametric
#' @export
gbi_weibull <- function(formula)
  new_gbi_spec(function(data) fit_param(formula, as.data.frame(data), "weibull_ph"), formula,
               paste0("Weibull PH: ", deparse1(formula)))

#' @rdname gbi_parametric
#' @export
gbi_exponential <- function(formula)
  new_gbi_spec(function(data) fit_param(formula, as.data.frame(data), "exponential"), formula,
               paste0("Exponential: ", deparse1(formula)))

#' @rdname gbi_parametric
#' @export
gbi_aft <- function(formula, dist = c("lognormal", "loglogistic", "weibull")) {
  dist <- match.arg(dist)
  new_gbi_spec(function(data) fit_param(formula, as.data.frame(data), paste0("aft_", dist)), formula,
               paste0("AFT (", dist, "): ", deparse1(formula)))
}

# error-distribution pieces of the AFT models: log density and log survival
# of epsilon, survival function
aft_pieces <- function(dist) switch(dist,
  lognormal = list(ld = function(z) stats::dnorm(z, log = TRUE),
                   ls = function(z) stats::pnorm(z, lower.tail = FALSE, log.p = TRUE),
                   S = function(z) stats::pnorm(z, lower.tail = FALSE), sr = "lognormal"),
  loglogistic = list(ld = function(z) stats::dlogis(z, log = TRUE),
                     ls = function(z) stats::plogis(z, lower.tail = FALSE, log.p = TRUE),
                     S = function(z) stats::plogis(z, lower.tail = FALSE), sr = "loglogistic"),
  weibull = list(ld = function(z) z - exp(z), ls = function(z) -exp(z),
                 S = function(z) exp(-exp(z)), sr = "weibull"))

fit_param <- function(formula, data, kind) {
  sv <- std_surv(formula, data)
  if (any(sv$start != 0)) stop("Delayed entry is only supported by gbi_cox()")
  ds <- make_design(formula[-2], data, intercept = TRUE)
  X <- ds$X; n <- nrow(X); q <- ncol(X)
  time <- sv$stop; event <- sv$event
  if (any(time <= 0)) stop("Parametric models need positive follow-up times")
  lt <- log(time)
  y <- survival::Surv(time, event)
  x <- X
  aft <- startsWith(kind, "aft_")
  dist <- if (aft) sub("aft_", "", kind) else "weibull"
  sr <- suppressWarnings(survival::survreg(y ~ x - 1, dist = if (aft) aft_pieces(dist)$sr else "weibull"))
  b <- stats::coef(sr)
  lsig <- log(sr$scale)
  if (kind == "exponential") {
    sr1 <- suppressWarnings(survival::survreg(y ~ x - 1, dist = "exponential"))
    par <- -stats::coef(sr1)
    names(par) <- colnames(X)
  } else if (kind == "weibull_ph") {
    par <- c(-b / exp(lsig), log_shape = -lsig)
    names(par)[seq_len(q)] <- colnames(X)
  } else {
    par <- c(b, log_sigma = lsig)
    names(par)[seq_len(q)] <- colnames(X)
  }
  p <- length(par)

  pc <- if (aft) aft_pieces(dist)
  rows <- function(th) {
    lp <- as.numeric(X %*% th[seq_len(q)])
    if (aft) {
      sig <- exp(th[q + 1L])
      z <- (lt - lp) / sig
      event * (pc$ld(z) - log(sig) - lt) + (1 - event) * pc$ls(z)
    } else {
      lk <- if (kind == "exponential") 0 else th[q + 1L]
      k <- exp(lk)
      event * (lk + (k - 1) * lt + lp) - exp(lp + k * lt)
    }
  }
  Hs <- -numDeriv::hessian(function(th) sum(rows(th)), par)
  Hs <- (Hs + t(Hs)) / 2
  if (any(eigen(Hs, symmetric = TRUE, only.values = TRUE)$values <= 0))
    stop("The information matrix is not positive definite at the fitted parameters")
  J <- numDeriv::jacobian(rows, par)
  Hi <- solve(Hs)
  dfb <- J %*% Hi
  sand <- crossprod(dfb)

  loglik_mat <- function(Theta) {
    Theta <- matrix(Theta, ncol = p)
    t(vapply(seq_len(nrow(Theta)), function(s) rows(Theta[s, ]), numeric(n)))
  }
  # survival function of one arm at times `tt` (vector) for linear predictors lp
  surv_at <- function(th, lp, tt) {
    if (aft) {
      z <- (outer(rep(1, length(lp)), log(tt)) - lp) / exp(th[q + 1L])
      pc$S(z)
    } else {
      k <- if (kind == "exponential") 1 else exp(th[q + 1L])
      exp(-outer(exp(lp), tt^k))
    }
  }
  nodes <- function(time) time * (seq(0, 1, length.out = 201L))^2
  effect_at <- function(Theta, newdata, treat, estimand, time) {
    Theta <- matrix(Theta, ncol = p)
    X1 <- ds$new(newdata, treat, 1); X0 <- ds$new(newdata, treat, 0)
    out <- matrix(NA_real_, nrow(Theta), nrow(X1))
    tt <- if (estimand == "rmst") nodes(time) else time
    for (s in seq_len(nrow(Theta))) {
      th <- Theta[s, ]
      S1 <- surv_at(th, as.numeric(X1 %*% th[seq_len(q)]), tt)
      S0 <- surv_at(th, as.numeric(X0 %*% th[seq_len(q)]), tt)
      D <- S1 - S0
      out[s, ] <- if (estimand == "rmst") as.numeric(D[, -1L, drop = FALSE] %*% diff(tt) / 2 +
                                                        D[, -ncol(D), drop = FALSE] %*% diff(tt) / 2)
                  else D[, 1L]
    }
    out
  }
  surv_rows <- function(Theta, newdata, time) {
    Xn <- ds$new(newdata, NULL, NULL)
    vapply(seq_len(nrow(Xn)), function(i) {
      th <- Theta[i, ]
      surv_at(th, sum(Xn[i, ] * th[seq_len(q)]), time)[1L]
    }, numeric(1))
  }
  lc <- block_contrast(ds, p, seq_len(q))
  new_gbi_model(par, Hs, sand, n, loglik_mat, effect_at, lc,
                function(treat) terms_with(names(par), treat),
                estimands = c("ratio", "survival", "rmst"),
                ratio_name = if (aft) "time ratio" else "hazard ratio",
                horizon = max(time), label = kind,
                family = if (aft) kind else "ph", dfbeta = dfb, surv_rows = surv_rows,
                response = response_fn(formula), cens_surv = cens_km(sv))
}
