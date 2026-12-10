# Mixing models across the trial and the sources -----------------------------
#
# The fusion adds information matrices on a shared parameter vector. A source
# fitted with a different model is therefore brought into the trial model's
# parameterisation and restricted to the parameters both models have: its
# estimate and information for those are the marginal ones (the inverse of the
# corresponding block of its covariance, i.e. the other parameters are
# profiled out), and the trial-only parameters get zero information.

# (b, s) -> (-b exp(-s), -s): Weibull PH <-> Weibull AFT; its own inverse
weibull_convert <- function(par, V) {
  q <- length(par) - 1L
  b <- par[seq_len(q)]; s <- par[q + 1L]
  J <- matrix(0, q + 1L, q + 1L)
  J[cbind(seq_len(q), seq_len(q))] <- -exp(-s)
  J[seq_len(q), q + 1L] <- b * exp(-s)
  J[q + 1L, q + 1L] <- -1
  list(par = c(-b * exp(-s), -s), V = J %*% V %*% t(J))
}

# names of the parameters to fuse: NULL / "all", "treatment", or explicit names
resolve_fuse <- function(trial, fuse, treat) {
  if (is.null(fuse) || identical(fuse, "all")) return(names(trial$par))
  if (identical(fuse, "treatment")) return(trial$treatment_terms(treat))
  bad <- setdiff(fuse, names(trial$par))
  if (length(bad))
    stop("`fuse` names parameters that are not in the model: ", paste(bad, collapse = ", "),
         ". The parameters are: ", paste(names(trial$par), collapse = ", "), call. = FALSE)
  fuse
}

align_source <- function(trial, src, fuse = NULL, treat = NULL) {
  ft <- trial$family; fs <- src$family
  par <- src$par
  Vm <- solve(src$OI); Vr <- src$sandwich
  surv <- !is.null(trial$effect_at) && !is.null(src$effect_at)
  if (surv && !identical(ft, fs)) {
    to_ph <- ft == "ph" && fs == "aft_weibull"
    to_aft <- ft == "aft_weibull" && fs == "ph" && "log_shape" %in% names(par)
    if (!to_ph && !to_aft)
      stop("Cannot share parameters between a '", trial$label, "' trial and a '", src$label,
           "' source: they do not estimate the same quantity. Compatible mixes are ",
           "Cox / Weibull PH / exponential with each other, and Weibull AFT with Weibull PH ",
           "(converted to hazard ratios).", call. = FALSE)
    cv <- weibull_convert(par, Vm)
    if (!is.null(Vr)) Vr <- weibull_convert(par, Vr)$V
    nm <- names(par); nm[length(nm)] <- if (to_ph) "log_shape" else "log_sigma"
    par <- stats::setNames(cv$par, nm); Vm <- cv$V
  }
  base <- c("(Intercept)", "log_shape", "log_sigma")
  if (surv && !setequal(setdiff(names(trial$par), base), setdiff(names(par), base)))
    stop("The trial and source models have different covariates (trial: ",
         paste(setdiff(names(trial$par), base), collapse = ", "), "; source: ",
         paste(setdiff(names(par), base), collapse = ", "), "). A coefficient adjusted ",
         "for different covariates is not the same quantity (hazard ratios are not ",
         "collapsible), so the studies cannot be merged.", call. = FALSE)
  dimnames(Vm) <- list(names(par), names(par))
  if (!is.null(Vr)) dimnames(Vr) <- list(names(par), names(par))
  shared <- intersect(intersect(names(trial$par), names(par)),
                      resolve_fuse(trial, fuse, treat))
  if (!length(shared))
    stop("The trial and source models have no parameter in common (trial: ",
         paste(names(trial$par), collapse = ", "), "; source: ", paste(names(par), collapse = ", "),
         "). Sources of other kinds are matched to the trial by parameter name.", call. = FALSE)
  p <- length(trial$par)
  embed <- function(V) {
    M <- matrix(0, p, p, dimnames = list(names(trial$par), names(trial$par)))
    B <- solve(V[shared, shared, drop = FALSE]); M[shared, shared] <- (B + t(B)) / 2
    M
  }
  est <- trial$par
  est[shared] <- par[shared]
  out <- src
  out$par <- est
  out$family <- trial$family
  out$OI <- embed(Vm)
  out$robust_info <- if (is.null(Vr)) NULL else embed(Vr)
  out$sandwich <- NULL
  out$shared <- shared
  out$native_label <- src$label
  out$loglik_mat <- function(...) stop("An aligned source has no likelihood in the trial parameterisation")
  out
}

tag_role <- function(d, role) { d <- as.data.frame(d); attr(d, "gbi_role") <- role; d }

# a specification that fits the trial model to the trial and `obs_specs[[k]]`
# to source k; the role is carried on the data as attribute "gbi_role"
mixed_spec <- function(exp_spec, obs_specs, fuse = NULL, treat = NULL) {
  state <- new.env()
  fit <- function(data) {
    role <- attr(data, "gbi_role")
    if (is.null(role)) stop("Mixed specifications need data prepared by gbi()")
    if (role == 0L) {
      m <- exp_spec$fit(data)
      assign("trial", m, envir = state)
      assign("trial_data", data, envir = state)
      return(m)
    }
    trial <- get0("trial", envir = state)
    if (is.null(trial)) stop("The trial must be fitted before the sources")
    if (isTRUE(obs_specs[[role]]$uses_target)) {
      td <- get("trial_data", envir = state)
      attr(td, "gbi_role") <- NULL
      attr(data, "gbi_target") <- td
    }
    align_source(trial, obs_specs[[role]]$fit(data), fuse, treat)
  }
  labs <- vapply(obs_specs, function(s) s$label, "")
  lab <- if (all(labs == exp_spec$label)) exp_spec$label
         else paste0(exp_spec$label, " [trial]; ", paste(labs, collapse = "; "), " [sources]")
  structure(list(fit = fit, formula = exp_spec$formula, label = lab, exp_spec = exp_spec,
                 obs_specs = obs_specs, fuse = fuse), class = c("gbi_spec", "mdpl_spec"))
}
