# Reporting: the criterion profile and diagnostics ------------------------------

# the pieces of a fit that the diagnostics need, on the fused scale
diag_parts <- function(fit) {
  rob <- isTRUE(fit$robust)
  Ie <- unname(MDPL::model_info(fit$fit_exp, rob))
  Ik <- lapply(fit$fit_obs, function(m) unname(MDPL::model_info(m, rob)))
  the <- unname(fit$fit_exp$par)
  thk <- lapply(fit$fit_obs, function(m) unname(m$par))
  nm <- names(fit$fit_exp$par)
  ix <- if (!is.null(fit$target)) {
    if (is.character(fit$target)) match(fit$target, nm) else as.integer(fit$target)
  } else match(MDPL::treatment_terms(fit$fit_exp, fit$treat), nm)
  ix <- ix[!is.na(ix)]
  if (!length(ix)) ix <- seq_along(nm)
  M <- if (!is.null(fit$selection$A)) fit$selection$A else MDPL::mdpl_metric(fit$fit_exp, nm[ix], rob)
  list(Ie = Ie, Ik = Ik, the = the, thk = thk, nm = nm, ix = ix, M = -unname(M), rob = rob,
       Me = unname(meat_info(fit$fit_exp, rob)), Mk = lapply(fit$fit_obs, function(m) unname(meat_info(m, rob))))
}

# fused estimate, sampling covariance and Taylor-surrogate pieces at weights `eta`
diag_at <- function(d, eta, lambda) {
  K <- length(eta)
  S <- d$Ie; g <- numeric(length(d$the)); Mt <- d$Me
  for (k in seq_len(K)) {
    S <- S + eta[k] * d$Ik[[k]]
    g <- g + eta[k] * as.numeric(d$Ik[[k]] %*% (d$thk[[k]] - d$the))
    Mt <- Mt + eta[k]^2 * d$Mk[[k]]
  }
  Si <- solve(S)
  s <- as.numeric(Si %*% g)
  V <- Si %*% Mt %*% Si
  bias <- -as.numeric(crossprod(s, d$M %*% s))
  variance <- -sum(d$M * Si)
  list(est = d$the + s, V = V, bias = bias, variance = variance,
       criterion = bias + lambda * variance)
}

#' Profile of the weight-selection criterion
#'
#' For each source, varies its borrowing weight over a grid with the other
#' weights held at their chosen values, and reports what the selection
#' criterion, the fused estimate and its standard error do. It shows whether
#' the chosen weight is a sharp optimum or a flat one, and which way the
#' estimate moves as the source is given more weight.
#'
#' The criterion is the Taylor surrogate of the trial's predictive score
#' (higher is better), \eqn{-\hat s^\top M \hat s - \lambda\,\mathrm{tr}(M
#' S^{-1})}, with \eqn{M} the trial information of the targeted parameters
#' (the treatment terms, or `target`). It is split into `bias` (the squared
#' shift of the estimate, in trial-information units) and `variance` (minus
#' the trace term). A fit made with `method = "cv"` also carries the
#' cross-validated loss on its grid, returned in `$cv`.
#'
#' @param fit a [gbi()] fit.
#' @param grid weights to evaluate (the chosen weight is always added).
#' @param trace which trace multiplier, `"t1"` or `"t2"` (default: the fit's
#'   default).
#' @return an object of class `"gbi_profile"`: `$surrogate`, a data frame with
#'   `source`, `eta`, `criterion`, `bias`, `variance`, `estimate`, `se` (of the
#'   first targeted parameter, named in `$param`) and `chosen`; `$cv`, the
#'   cross-validation loss table of each source, or `NULL`.
#' @seealso [gbi_diagnostics()]
#' @examples
#' set.seed(1)
#' sim <- function(n, bias = 0) { X <- rnorm(n); A <- rbinom(n, 1, .5)
#'   data.frame(A = A, X = X, Y = (0.5 + bias) * A + X + rnorm(n)) }
#' fit <- gbi(MDPL::mdpl_glm(Y ~ A + X), sim(150), list(good = sim(500), bad = sim(500, 0.5)))
#' head(gbi_profile(fit)$surrogate)
#' @export
gbi_profile <- function(fit, grid = seq(0, 1, by = 0.05), trace = NULL) {
  if (!inherits(fit, "mdpl")) stop("`fit` must come from gbi()")
  tr <- trace %||% default_trace(fit)
  if (!tr %in% colnames(fit$eta)) stop("`trace` must be one of: ", paste(colnames(fit$eta), collapse = ", "))
  eta0 <- fit$eta[, tr]
  lambda <- if (grepl("^t[0-9.]+$", tr)) as.numeric(sub("^t", "", tr)) else 2
  d <- diag_parts(fit)
  j <- d$ix[1]
  src <- rownames(fit$eta)
  rows <- lapply(seq_along(eta0), function(k) {
    r <- lapply(sort(unique(c(grid, eta0[k]))), function(g) {
      e <- eta0; e[k] <- g
      a <- diag_at(d, e, lambda)
      data.frame(source = src[k], eta = g, criterion = a$criterion, bias = a$bias,
                 variance = a$variance, estimate = a$est[j], se = sqrt(a$V[j, j]),
                 chosen = abs(g - eta0[k]) < 1e-8)
    })
    do.call(rbind, r)
  })
  cv <- if (identical(fit$method, "cv") && !is.null(fit$selection$tables)) {
    out <- Map(function(tb, s) data.frame(source = s, tb), fit$selection$tables, src)
    do.call(rbind, out)
  }
  structure(list(surrogate = do.call(rbind, rows), cv = cv, param = d$nm[j], trace = tr,
                 eta = eta0), class = "gbi_profile")
}

#' @export
print.gbi_profile <- function(x, ...) {
  cat("Criterion profile (", x$trace, ") for ", length(unique(x$surrogate$source)),
      " source(s); estimate and SE are for ", x$param, "\n", sep = "")
  print(x$surrogate[x$surrogate$chosen, c("source", "eta", "criterion", "estimate", "se")],
        row.names = FALSE, digits = 3)
  invisible(x)
}

#' Plot the criterion profile
#'
#' One column per source: the selection criterion against the source's weight
#' (top; the dashed line is the chosen weight), and below it the fused
#' estimate with a 95% band. A cross-validated loss, when the fit has one, is
#' drawn in a further row.
#'
#' @param x a [gbi_profile()].
#' @param ... unused.
#' @return `x`, invisibly.
#' @export
plot.gbi_profile <- function(x, ...) {
  src <- unique(x$surrogate$source)
  rows <- 2L + !is.null(x$cv)
  op <- graphics::par(mfrow = c(rows, length(src)), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(op))
  for (s in src) {
    d <- x$surrogate[x$surrogate$source == s, ]
    ch <- d$eta[d$chosen][1]
    graphics::plot(d$eta, d$criterion, type = "l", xlab = "weight", ylab = "criterion", main = s)
    graphics::abline(v = ch, lty = 2)
  }
  for (s in src) {
    d <- x$surrogate[x$surrogate$source == s, ]
    graphics::plot(d$eta, d$estimate, type = "l", xlab = "weight", ylab = x$param,
                   ylim = range(d$estimate - 2 * d$se, d$estimate + 2 * d$se))
    graphics::lines(d$eta, d$estimate - 1.96 * d$se, lty = 3)
    graphics::lines(d$eta, d$estimate + 1.96 * d$se, lty = 3)
    graphics::abline(v = d$eta[d$chosen][1], lty = 2)
  }
  if (!is.null(x$cv)) for (s in src) {
    d <- x$cv[x$cv$source == s, ]
    graphics::plot(d$eta, d$loss, type = "l", xlab = "weight", ylab = "CV loss")
    graphics::abline(v = x$eta[[s]], lty = 2)
  }
  invisible(x)
}

#' Diagnostics for a fusion
#'
#' One row per source, answering "why was this much borrowed?":
#'
#' * `eta`: the chosen weight;
#' * `discrepancy`, `df`, `p`: the Wald statistic for the difference between
#'   the source's and the trial's estimate of the targeted parameters (the
#'   treatment terms, or `target`), with their sum of covariances. A source the
#'   trial cannot distinguish from itself is not evidence of comparability,
#'   only of too little data to tell;
#' * `shift`: the source's contribution to the move of the fused estimate away
#'   from the trial-only estimate, in units of the trial's standard error
#'   (the norm in the trial's information on the target);
#' * `info_share`: the share of the fused information on the target that the
#'   source supplies;
#' * `gain`: the loss of the selection criterion if this source were dropped
#'   (its weight set to 0, the others kept), i.e. what it contributes to the
#'   predictive score, in units of "number of targeted parameters". Negative
#'   means the criterion would be better without it;
#' * `range`: the range of the criterion over this source's weight (the
#'   profile of [gbi_profile()]) per targeted parameter. Near 0 means the
#'   validation criterion is insensitive to the weight, so the data barely
#'   distinguish a small weight from a large one and the chosen weight should
#'   not be over-read.
#'
#' `cancellation` is the fit-level summary of **source cancellation**: one
#' minus the size of the total shift over the sum of the individual shifts. It
#' is near 0 when the sources all pull the same way and near 1 when they
#' pull in opposite directions and the fused estimate stays near the trial's
#' not because the sources agree with the trial but because their
#' disagreements offset.
#'
#' @param fit a [gbi()] fit.
#' @param trace which trace multiplier (default: the fit's default).
#' @return an object of class `"gbi_diagnostics"` with `$sources` (data
#'   frame), `$cancellation` and `$param` (the targeted parameters).
#' @seealso [gbi_profile()]
#' @examples
#' set.seed(1)
#' sim <- function(n, bias = 0) { X <- rnorm(n); A <- rbinom(n, 1, .5)
#'   data.frame(A = A, X = X, Y = (0.5 + bias) * A + X + rnorm(n)) }
#' fit <- gbi(MDPL::mdpl_glm(Y ~ A + X), sim(150), list(good = sim(500), bad = sim(500, 0.5)))
#' gbi_diagnostics(fit)
#' @export
gbi_diagnostics <- function(fit, trace = NULL) {
  if (!inherits(fit, "mdpl")) stop("`fit` must come from gbi()")
  tr <- trace %||% default_trace(fit)
  eta <- fit$eta[, tr]
  lambda <- if (grepl("^t[0-9.]+$", tr)) as.numeric(sub("^t", "", tr)) else 2
  d <- diag_parts(fit)
  K <- length(eta); ix <- d$ix
  Ve <- tryCatch(solve(d$Ie), error = function(e) NULL)
  S <- d$Ie
  for (k in seq_len(K)) S <- S + eta[k] * d$Ik[[k]]
  Si <- solve(S)
  a0 <- diag_at(d, rep(0, K), lambda); a1 <- diag_at(d, eta, lambda)
  contrib <- lapply(seq_len(K), function(k)
    as.numeric(Si %*% (eta[k] * d$Ik[[k]] %*% (d$thk[[k]] - d$the))))
  mnorm <- function(v) sqrt(max(sum(v * (d$M %*% v)), 0))
  per <- lapply(seq_len(K), function(k) {
    Ik <- d$Ik[[k]]
    sh <- which(diag(Ik) > 1e-10 * max(diag(Ik)))
    tix <- intersect(ix, sh)
    wald <- if (length(tix) && !is.null(Ve)) {
      Vk <- tryCatch(solve(Ik[sh, sh, drop = FALSE]), error = function(e) NULL)
      if (is.null(Vk)) NULL else {
        pos <- match(tix, sh)
        Vt <- Ve[tix, tix, drop = FALSE] + Vk[pos, pos, drop = FALSE]
        dl <- (d$thk[[k]] - d$the)[tix]
        list(stat = as.numeric(crossprod(dl, solve(Vt, dl))), df = length(tix))
      }
    }
    pr <- vapply(seq(0, 1, by = 0.05), function(g) { e <- eta; e[k] <- g; diag_at(d, e, lambda)$criterion }, 1)
    gain_k <- { e <- eta; e[k] <- 0; a1$criterion - diag_at(d, e, lambda)$criterion }
    data.frame(
      source = rownames(fit$eta)[k], eta = eta[k],
      discrepancy = if (is.null(wald)) NA_real_ else wald$stat,
      df = if (is.null(wald)) NA_integer_ else wald$df,
      p = if (is.null(wald)) NA_real_ else stats::pchisq(wald$stat, wald$df, lower.tail = FALSE),
      shift = mnorm(contrib[[k]]),
      info_share = eta[k] * sum(diag(Ik)[ix]) / sum(diag(S)[ix]),
      gain = gain_k,
      range = diff(range(pr)) / max(length(ix), 1))
  })
  src <- do.call(rbind, per)
  rownames(src) <- NULL
  tot <- mnorm(Reduce(`+`, contrib)); ssum <- sum(vapply(contrib, mnorm, 1))
  structure(list(sources = src, cancellation = if (ssum > 0) 1 - tot / ssum else NA_real_,
                 param = d$nm[ix], trace = tr,
                 total_gain = a1$criterion - a0$criterion), class = "gbi_diagnostics")
}

#' @export
print.gbi_diagnostics <- function(x, digits = 3, ...) {
  cat("Diagnostics (", x$trace, "); targeted: ", paste(x$param, collapse = ", "), "\n", sep = "")
  print(x$sources, digits = digits, row.names = FALSE)
  if (nrow(x$sources) > 1L)
    cat("Source cancellation: ", format(round(x$cancellation, digits)),
        " (0 = sources pull together, 1 = their pulls offset)\n", sep = "")
  cat("Criterion gain over the trial alone: ", format(round(x$total_gain, digits)), "\n", sep = "")
  invisible(x)
}
