#' Cause-specific hazards specification
#'
#' One Cox partial likelihood per event type, with the other event types
#' treated as censoring, fitted jointly: the parameter vector stacks the
#' coefficients of every cause (named `cause:term`) and the robust covariance
#' keeps the covariance between causes. The fusion weight is shared across
#' causes, as it belongs to the data source. Unlike the Fine-Gray model, this
#' lets you read the effect on each cause-specific hazard, and the cumulative
#' incidence of the cause of interest is obtained by combining all causes.
#'
#' @param formula `Surv(time, event) ~ A * X`; `event` as for [gbi_finegray()].
#' @param causes event types to model; default all of them.
#' @param primary the cause whose hazard ratio is reported by `gbi_cate()` and
#'   whose cumulative incidence is the `"cif"` estimand; default the first.
#' @return a model specification, to be passed to [gbi()].
#' @examples
#' gbi_csh(survival::Surv(time, event) ~ A * X)
#' @export
gbi_csh <- function(formula, causes = NULL, primary = NULL) {
  new_gbi_spec(function(data) fit_csh(formula, as.data.frame(data), causes, primary), formula,
               paste0("Cause-specific Cox: ", deparse1(formula)))
}

fit_csh <- function(formula, data, causes, primary) {
  cr <- cr_surv(formula, data)
  causes <- as.character(causes %||% cr$causes)
  if (!all(causes %in% cr$causes)) stop("`causes` must be among: ", paste(cr$causes, collapse = ", "))
  primary <- as.character(primary %||% causes[1])
  if (!primary %in% causes) stop("`primary` must be one of `causes`")
  ds <- make_design(formula[-2], data, intercept = FALSE)
  X <- ds$X; n <- nrow(X); p0 <- ncol(X); K <- length(causes)
  cps <- fits <- vector("list", K)
  for (j in seq_len(K)) {
    ev <- as.integer(cr$event == causes[j])
    cps[[j]] <- cp_setup(rep(0, n), cr$time, ev)
    fits[[j]] <- fit_cp_cox(rep(0, n), cr$time, ev, X)
  }
  nm <- unlist(lapply(seq_len(K), function(j) paste0(causes[j], ":", colnames(X))))
  par <- stats::setNames(unlist(lapply(fits, `[[`, "par"), use.names = FALSE), nm)
  p <- length(par)
  OI <- matrix(0, p, p)
  blk <- function(j) (j - 1L) * p0 + seq_len(p0)
  for (j in seq_len(K)) OI[blk(j), blk(j)] <- fits[[j]]$OI
  Uall <- do.call(cbind, lapply(fits, `[[`, "U"))
  sand <- crossprod(Uall)
  jp <- match(primary, causes)

  loglik_mat <- function(Theta) {
    Theta <- matrix(Theta, ncol = p)
    t(vapply(seq_len(nrow(Theta)), function(s) {
      rowSums(vapply(seq_len(K), function(j)
        cp_loglik(cps[[j]], as.numeric(X %*% Theta[s, blk(j)])), numeric(n)))
    }, numeric(n)))
  }
  U <- sort(unique(unlist(lapply(cps, `[[`, "u"))))
  pos <- lapply(cps, function(cp) match(cp$u, U))
  effect_at <- function(Theta, newdata, treat, estimand, time) {
    Theta <- matrix(Theta, ncol = p)
    X1 <- ds$new(newdata, treat, 1); X0 <- ds$new(newdata, treat, 0)
    k <- U <= time
    out <- matrix(NA_real_, nrow(Theta), nrow(X1))
    for (s in seq_len(nrow(Theta))) {
      th <- Theta[s, ]
      dH <- lapply(seq_len(K), function(j) {
        full <- numeric(length(U))
        full[pos[[j]]] <- cp_dH(cps[[j]], as.numeric(X %*% th[blk(j)]))
        full[k]
      })
      arm <- function(Xa) {
        if (!any(k)) return(rep(0, nrow(Xa)))
        haz <- lapply(seq_len(K), function(j) outer(exp(as.numeric(Xa %*% th[blk(j)])), dH[[j]]))
        tot <- Reduce(`+`, haz)
        before <- matrix(0, nrow(tot), ncol(tot))
        run <- numeric(nrow(tot))
        for (l in seq_len(ncol(tot))) { before[, l] <- run; run <- run + tot[, l] }
        inc <- ifelse(tot > 0, exp(-before) * (-expm1(-tot)) * haz[[jp]] / tot, 0)
        rowSums(inc)
      }
      out[s, ] <- arm(X1) - arm(X0)
    }
    out
  }
  new_gbi_model(par, OI, sand, n, loglik_mat, effect_at,
                block_contrast(ds, p, blk(jp)),
                function(treat) terms_with(names(par), treat),
                estimands = c("ratio", "cif"), ratio_name = "cause-specific hazard ratio",
                horizon = max(cr$time), label = paste0("csh/", paste(causes, collapse = "+")),
                causes = causes, primary = primary,
                family = paste0("csh:", paste(causes, collapse = "+")), dfbeta = Uall)
}
