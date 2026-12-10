# Counting-process partial-likelihood engine shared by the Cox-type models.
#
# Rows r carry an at-risk interval (start, stop], an event indicator and a case
# weight w. An ordinary right-censored Cox model has start = 0 and w = 1. The
# Fine-Gray expansion supplies its own (start, stop] pieces and weights.

cp_setup <- function(start, stop, event, w = rep(1, length(stop))) {
  ev <- event == 1
  if (!any(ev)) stop("No events: a survival model cannot be fitted")
  u <- sort(unique(stop[ev]))
  kidx <- rep(NA_integer_, length(stop))
  kidx[ev] <- match(stop[ev], u)
  d <- as.numeric(rowsum(w[ev], kidx[ev], reorder = TRUE)[, 1])
  os <- order(start)
  oe <- order(stop)
  list(start = start, stop = stop, ev = ev, w = w, u = u, d = d, kidx = kidx,
       os = os, oe = oe,
       ns = findInterval(u, start[os], left.open = TRUE),
       ne = findInterval(u, stop[oe], left.open = TRUE),
       N = length(stop), m = length(u))
}

# weighted risk-set sum at each event time for linear predictors `eta`
cp_risk <- function(cp, eta) {
  e <- cp$w * exp(eta)
  cs <- c(0, cumsum(e[cp$os]))
  ce <- c(0, cumsum(e[cp$oe]))
  cs[cp$ns + 1L] - ce[cp$ne + 1L]
}

# per-row (weighted) partial log-likelihood contributions
cp_loglik <- function(cp, eta) {
  eta <- eta - max(eta)
  R <- cp_risk(cp, eta)
  ll <- numeric(cp$N)
  ev <- cp$ev
  ll[ev] <- cp$w[ev] * (eta[ev] - log(R[cp$kidx[ev]]))
  ll
}

# Breslow increments of the baseline cumulative hazard at the event times
cp_dH <- function(cp, eta) cp$d / cp_risk(cp, eta)

# Fit a (weighted) counting-process Cox model with Breslow ties. Returns the
# estimate, the inverse observed information, and the per-unit score influence
# matrix (rows summed within `id`) whose cross-product is the sandwich.
fit_cp_cox <- function(start, stop, event, X, w = NULL, id = seq_along(stop)) {
  y <- survival::Surv(start, stop, event)
  x <- X
  wts <- w
  fit <- suppressWarnings(
    if (is.null(wts)) survival::coxph(y ~ x, ties = "breslow", x = FALSE)
    else survival::coxph(y ~ x, ties = "breslow", weights = wts, x = FALSE))
  b <- fit$coefficients
  if (anyNA(b)) stop("Cox model has non-estimable coefficients (collinear design?)")
  names(b) <- colnames(X)
  dfb <- stats::residuals(fit, type = "dfbeta", weighted = !is.null(wts))
  dfb <- matrix(dfb, ncol = ncol(X))
  U <- rowsum(dfb, id)
  list(par = b, OI = solve(fit$var), U = U, loglik = fit$loglik[2])
}
