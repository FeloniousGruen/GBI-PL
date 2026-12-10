# Formula handling shared by the survival models --------------------------

# right-censored or counting-process Surv() response -> start/stop/event
std_surv <- function(formula, data) {
  mf <- stats::model.frame(formula, data, na.action = stats::na.fail)
  y <- stats::model.response(mf)
  if (!inherits(y, "Surv")) stop("The left-hand side must be a survival::Surv() object")
  type <- attr(y, "type")
  if (type == "right") {
    list(start = rep(0, nrow(y)), stop = unname(y[, "time"]), event = unname(y[, "status"]))
  } else if (type == "counting") {
    list(start = unname(y[, "start"]), stop = unname(y[, "stop"]), event = unname(y[, "status"]))
  } else {
    stop("Surv() type '", type, "' is not supported here; for several event types use ",
         "gbi_finegray() or gbi_csh()")
  }
}

# Surv(time, event) with several event types -> time, factor event (censoring
# first), cause labels
cr_surv <- function(formula, data) {
  lhs <- formula[[2]]
  if (!(is.call(lhs) && identical(lhs[[1]], as.name("Surv")) && length(lhs) == 3L))
    stop("The left-hand side must be Surv(time, event) with a multi-valued event")
  env <- environment(formula)
  time <- eval(lhs[[2]], data, env)
  ev <- eval(lhs[[3]], data, env)
  if (anyNA(time) || anyNA(ev)) stop("Missing values in the response are not supported")
  if (!is.factor(ev)) {
    lv <- sort(unique(ev))
    if (!0 %in% lv && !"0" %in% lv)
      stop("A numeric or character event needs 0 to code censoring (or use a factor ",
           "whose first level is censoring)")
    ev <- factor(ev, levels = c(0, setdiff(lv, 0)))
  }
  if (nlevels(ev) < 2L) stop("The event variable has no event types")
  list(time = as.numeric(time), event = ev, causes = levels(ev)[-1])
}

# Design matrix and a function building it for new data with the treatment set
make_design <- function(rhs, data, intercept) {
  tt <- stats::terms(rhs)
  if (!is.null(attr(tt, "specials")) && length(attr(tt, "specials")))
    stop("strata() and cluster() terms are not supported")
  mf <- stats::model.frame(tt, data, na.action = stats::na.fail)
  xlev <- stats::.getXlevels(tt, mf)
  X <- stats::model.matrix(tt, mf)
  keep <- if (intercept) rep(TRUE, ncol(X)) else colnames(X) != "(Intercept)"
  X <- X[, keep, drop = FALSE]
  if (!ncol(X)) stop("The model has no covariates")
  new <- function(newdata, treat, value) {
    nd <- as.data.frame(newdata)
    if (!is.null(value)) nd[[treat]] <- value
    M <- stats::model.matrix(tt, stats::model.frame(tt, nd, xlev = xlev))[, keep, drop = FALSE]
    if (!identical(colnames(M), colnames(X)))
      stop("`newdata` does not reproduce the columns of the fitted model")
    M
  }
  list(X = X, new = new)
}

terms_with <- function(nms, treat) {
  hit <- vapply(strsplit(nms, ":", fixed = TRUE), function(z) treat %in% z, logical(1))
  nms[hit]
}

# Survival-scale summaries for ONE treatment arm -------------------------

# step-function baseline (event times u, increments dH): survival or CIF or
# RMST at `time`, for the linear predictors lp (length m)
step_arm <- function(u, dH, lp, estimand, time) {
  k <- u <= time
  if (estimand == "rmst") {
    Hc <- c(0, cumsum(dH[k]))
    wd <- diff(c(0, u[k], time))
    return(as.numeric(exp(-outer(exp(lp), Hc)) %*% wd))
  }
  H <- sum(dH[k])
  S <- exp(-H * exp(lp))
  if (estimand == "cif") 1 - S else S
}

check_time <- function(model, estimand, time) {
  if (is.null(time) || length(time) != 1L || !is.finite(time) || time <= 0)
    stop("`time` must be a single positive number for estimand '", estimand, "'")
  if (!estimand %in% model$estimands)
    stop("estimand '", estimand, "' is not available for this model (", model$label,
         "); choose from: ", paste(model$estimands, collapse = ", "))
  invisible(time)
}
