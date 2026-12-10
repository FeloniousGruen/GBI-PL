gompertz_spec <- function() MDPL::mdpl_custom(
  function(th, d) {
    lp <- th[["A"]] * d$A + th[["X"]] * d$X + th[["A:X"]] * d$A * d$X
    g <- th[["shape"]]
    d$status * (th[["b0"]] + g * d$time + lp) - exp(th[["b0"]] + lp) * expm1(g * d$time) / g
  },
  start = c(A = 0, X = 0, "A:X" = 0, b0 = -2, shape = 0.05), label = "Gompertz PH")

cox_est <- function() gbi_estimator(function(d) {
  m <- survival::coxph(survival::Surv(time, status) ~ A * X, d, robust = TRUE)
  list(par = stats::coef(m), vcov = stats::vcov(m),
       influence = stats::residuals(m, type = "dfbeta"))
}, treatment_terms = function(treat) c("A", "A:X"))

test_that("an estimator-wrapped Cox model reproduces gbi_cox", {
  set.seed(1)
  tr <- sim_surv(250); obs <- list(a = sim_surv(600), b = sim_surv(600, bias = 1.5))
  f0 <- gbi(gbi_cox(survival::Surv(time, status) ~ A * X), tr, obs, treat = "A")
  f1 <- gbi(cox_est(), tr, obs, treat = "A")
  expect_equal(f1$eta, f0$eta, tolerance = 1e-6)
  expect_equal(unname(f1$posterior$t2$mean), unname(f0$posterior$t2$mean), tolerance = 1e-6)
  expect_equal(gbi_coef(f1)$estimate, gbi_coef(f0)$estimate, tolerance = 1e-6)
})

test_that("cv with a user loss works for an estimator trial, kfold and if", {
  set.seed(2)
  tr <- sim_surv(250); obs <- list(a = sim_surv(600))
  loss <- function(Theta, data, model) (Theta[, "A"] + 0.6)^2
  f <- gbi(cox_est(), tr, obs, treat = "A", method = "cv", type = "if", loss = loss)
  expect_true(all(f$eta >= 0 & f$eta <= 1))
  f <- gbi(cox_est(), tr, obs, treat = "A", method = "cv", folds = 3, loss = loss)
  expect_true(all(f$eta >= 0 & f$eta <= 1))
  expect_error(gbi(cox_est(), tr, obs, treat = "A", method = "cv"), "loss")
})

test_that("Cox trial with estimator and custom-likelihood sources", {
  set.seed(3)
  tr <- sim_surv(250)
  gomp <- gompertz_spec()
  f <- gbi(gbi_cox(survival::Surv(time, status) ~ A * X), tr,
           list(est = sim_surv(500), cust = sim_surv(500)), treat = "A",
           obs_model = list(cox_est(), gomp))
  expect_equal(rownames(f$eta), c("est", "cust"))
  expect_equal(f$fit_obs$cust$shared, c("A", "X", "A:X"))
  expect_s3_class(gbi_cate(f, data.frame(X = 1), "survival", time = 3), "data.frame")
})

test_that("summary sources fuse, cross-validate and bootstrap", {
  set.seed(4)
  tr <- sim_surv(250)
  s <- gbi_summary(c(A = -0.6, "A:X" = 0.2), c(0.08, 0.05), n = 1000)
  spec <- gbi_cox(survival::Surv(time, status) ~ A * X)
  f <- gbi(spec, tr, list(pub = s), treat = "A")
  expect_equal(f$fit_obs$pub$shared, c("A", "A:X"))
  expect_gt(f$eta["pub", "t2"], 0.5)
  fb <- gbi(spec, tr, list(pub = s), treat = "A", bootstrap_CI = TRUE, B = 10, boot_seed = 1)
  expect_equal(dim(fb$boot$draws)[1], 10L)
  expect_s3_class(gbi_coef(fb), "data.frame")
  fc <- gbi(spec, tr, list(pub = s), treat = "A", method = "cv", folds = 3)
  expect_true(all(fc$eta >= 0))
})

test_that("delta_method matches a hand Jacobian", {
  V <- matrix(c(0.04, 0.01, 0.01, 0.03), 2)
  r <- delta_method(c(m1 = 2, m0 = 1), V, function(p) c(lr = log(p[["m1"]] / p[["m0"]])))
  J <- matrix(c(1 / 2, -1 / 1), 1)
  expect_equal(unname(r$vcov), J %*% V %*% t(J), tolerance = 1e-6)
  expect_equal(names(r$par), "lr")
})

test_that("sources with no shared parameter name are refused", {
  set.seed(5)
  tr <- sim_surv(200)
  s <- gbi_summary(c(Z = 0.3), 0.1)
  expect_error(gbi(gbi_cox(survival::Surv(time, status) ~ A * X), tr, list(s), treat = "A"),
               "no parameter in common")
})

test_that("an estimator trial gets CATEs through its contrast", {
  set.seed(6)
  d <- function(n) { A <- rbinom(n, 1, .5); data.frame(A = A, Y = 1 + .5 * A + rnorm(n)) }
  est <- gbi_estimator(function(data) { m <- lm(Y ~ A, data); list(par = coef(m), vcov = vcov(m)) },
                       contrast = function(newdata, treat) matrix(c(0, 1), nrow(newdata), 2, byrow = TRUE))
  f <- gbi(est, d(150), list(d(400)), treat = "A")
  expect_equal(nrow(gbi_cate(f, data.frame(X = 1:2))), 2L)
  expect_equal(nrow(gbi_ate(f)), 1L)
})

test_that("built-in estimators return named parameters and valid covariances", {
  set.seed(7)
  d <- sim_surv(300)
  for (spec in list(gbi_rmst(survival::Surv(time, status) ~ A, tau = 4),
                    gbi_rmst(survival::Surv(time, status) ~ A, tau = 4, "gformula", adjust = ~X, B = 10),
                    gbi_rmst(survival::Surv(time, status) ~ A, tau = 4, "iptw", ps = A ~ X, B = 10),
                    gbi_iptw_cox(survival::Surv(time, status) ~ A, A ~ X))) {
    m <- spec$fit(d)
    expect_equal(names(m$par), "A")
    expect_gt(m$sandwich[1, 1], 0)
  }
})

test_that("AIPW works as trial and source, with cv scored on pseudo-values", {
  set.seed(8)
  g <- function(n, b = 0) {
    X <- rnorm(n); U <- rnorm(n); A <- rbinom(n, 1, plogis(X * (b > 0) + b * U))
    data.frame(X = X, A = A, Y = 1 + 0.5 * A + X + b * U + rnorm(n))
  }
  a <- gbi_aipw(Y ~ X, A ~ X)
  m <- a$fit(g(2000))
  expect_equal(unname(m$par), 0.5, tolerance = 0.15)
  for (type in c("if", "kfold")) {
    f <- gbi(a, g(150), list(g(500), g(500, 1)), treat = "A", method = "cv", type = type)
    expect_true(all(f$eta >= 0 & f$eta <= 1))
  }
  expect_equal(nrow(gbi_ate(f)), 1L)
})

test_that("GLM and custom specifications are accepted as the trial model", {
  set.seed(9)
  g <- function(n) { A <- rbinom(n, 1, .5); data.frame(A = A, y = rpois(n, 2 * exp(0.3 * A))) }
  f <- gbi(MDPL::mdpl_glm(y ~ A, stats::poisson()), g(150), list(g(400)), treat = "A")
  expect_equal(nrow(gbi_coef(f)), 1L)
  expect_equal(nrow(gbi_cate(f, data.frame(z = 1), "ratio")), 1L)
  expect_error(gbi_cate(f, data.frame(z = 1), "survival", time = 2), "survival")
})

# ---- standardisation to the trial, AIPW CATE, PRESS, diagnostics -------------

sim_het <- function(n, mx = 0, randomised = TRUE, bias = 0) {
  X <- rnorm(n, mx)
  A <- rbinom(n, 1, if (randomised) 0.5 else plogis(0.7 * X))
  data.frame(X = X, A = A, Y = (0.5 + 0.5 * X + bias) * A + X + rnorm(n))
}

test_that("a source is standardised to the trial's covariate distribution", {
  set.seed(11)
  tr <- sim_het(500, 0); src <- sim_het(4000, 1)
  naive <- gbi_aipw(Y ~ X, A ~ X)$fit(src)$par[["A"]]
  attr(src, "gbi_target") <- tr
  tp <- gbi_aipw(Y ~ X, A ~ X, transport = ~ X)$fit(src)$par[["A"]]
  expect_gt(naive, 0.9)
  expect_lt(abs(tp - 0.5), 0.15)
  # the trial itself is never reweighted
  expect_equal(gbi_aipw(Y ~ X, A ~ X, transport = ~ X)$fit(tr)$par,
               gbi_aipw(Y ~ X, A ~ X)$fit(tr)$par)
  expect_error(gbi_aipw(Y ~ X, A ~ X, transport = ~ Z)$fit(src), "lack")
})

test_that("gbi() hands the trial data to estimators that standardise", {
  set.seed(12)
  tr <- sim_het(400, 0); src <- sim_het(3000, 1)
  f <- gbi(gbi_aipw(Y ~ X, A ~ X), tr, list(src = src), treat = "A",
           obs_model = gbi_aipw(Y ~ X, A ~ X, transport = ~ X))
  expect_lt(abs(f$fit_obs[[1]]$par[["A"]] - 0.5), 0.2)
  # no obs_model: a trial spec that standardises forces the mixed path as well
  f2 <- gbi(gbi_aipw(Y ~ X, A ~ X, transport = ~ X), tr, list(src = src), treat = "A")
  expect_lt(abs(f2$fit_obs[[1]]$par[["A"]] - 0.5), 0.2)
})

test_that("g-formula RMST and IPTW Cox use the trial population", {
  set.seed(13)
  tr <- sim_surv(300); src <- sim_surv(1500); src$X <- src$X + 1
  S <- survival::Surv(time, status) ~ A
  g <- gbi_rmst(S, tau = 4, "gformula", adjust = ~ X, B = 5)
  a <- g$fit(src)$par
  attr(src, "gbi_target") <- tr
  b <- g$fit(src)$par
  expect_false(isTRUE(all.equal(a, b)))
  expect_error(gbi_rmst(S, tau = 4, "gformula", adjust = ~ Z, B = 5)$fit(src), "lack|object")
  w0 <- gbi_iptw_cox(S, A ~ X)$fit(src)$par
  w1 <- gbi_iptw_cox(S, A ~ X, transport = ~ X)$fit(src)$par
  expect_false(isTRUE(all.equal(w0, w1)))
})

test_that("AIPW CATE has treatment-term names, a contrast and fuses with a linear source", {
  set.seed(14)
  tr <- sim_het(500); srcs <- list(lin = sim_het(1500), bad = sim_het(1500, bias = 0.7))
  spec <- gbi_aipw_cate(Y ~ X, A ~ X, basis = ~ X)
  m <- spec$fit(tr)
  expect_identical(names(m$par), c("A", "A:X"))
  expect_equal(unname(m$par), c(0.5, 0.5), tolerance = 0.2)
  expect_equal(m$contrast(data.frame(X = c(0, 2)), "A"), cbind(1, c(0, 2)), ignore_attr = TRUE)
  f <- gbi(spec, tr, srcs, treat = "A", obs_model = list(MDPL::mdpl_glm(Y ~ A * X), MDPL::mdpl_glm(Y ~ A * X)))
  expect_gt(f$eta["lin", "t2"], f$eta["bad", "t2"])
  ct <- gbi_cate(f, data.frame(X = c(0, 1)))
  expect_equal(nrow(ct), 2L)
  # the constant basis is gbi_aipw
  expect_equal(gbi_aipw(Y ~ X, A ~ X)$fit(tr)$par, gbi_aipw_cate(Y ~ X, A ~ X)$fit(tr)$par)
  # cross-fitting runs
  expect_named(gbi_aipw_cate(Y ~ X, A ~ X, ~ X, folds = 3)$fit(tr)$par, c("A", "A:X"))
})

test_that("PRESS selects weights for AIPW and Gaussian GLM trials", {
  set.seed(15)
  tr <- sim_het(300); srcs <- list(ok = sim_het(1500), bad = sim_het(1500, bias = 0.8))
  f <- gbi(gbi_aipw_cate(Y ~ X, A ~ X, ~ X), tr, srcs, treat = "A", method = "cv", type = "press",
           obs_model = list(MDPL::mdpl_glm(Y ~ A * X), MDPL::mdpl_glm(Y ~ A * X)))
  expect_equal(f$selection$type, "press")
  expect_gt(f$eta["ok", "cv"], f$eta["bad", "cv"])
  g <- gbi(MDPL::mdpl_glm(Y ~ A * X), tr, srcs, treat = "A", method = "cv", type = "press")
  expect_true(all(g$eta >= 0 & g$eta <= 1))
  expect_error(gbi(gbi_cox(survival::Surv(time, status) ~ A), sim_surv(100), list(sim_surv(200)),
                   treat = "A", method = "cv", type = "press"), "linear")
})

test_that("profile and diagnostics report the selection", {
  set.seed(16)
  tr <- sim_het(300); srcs <- list(ok = sim_het(1500), bad = sim_het(1500, bias = 0.8))
  f <- gbi(MDPL::mdpl_glm(Y ~ A * X), tr, srcs, treat = "A")
  p <- gbi_profile(f, grid = seq(0, 1, 0.25))
  expect_s3_class(p, "gbi_profile")
  expect_true(all(table(p$surrogate$source) >= 5))
  expect_equal(sum(p$surrogate$chosen), 2)
  # the chosen weight maximises the profile criterion
  for (s in c("ok", "bad")) {
    d <- p$surrogate[p$surrogate$source == s, ]
    expect_lte(max(d$criterion) - d$criterion[d$chosen][1], 0.5)
  }
  # the criterion at the chosen weights reproduces the fit's own surrogate value
  expect_equal(p$surrogate$criterion[p$surrogate$source == "ok" & p$surrogate$chosen],
               f$selection$value[2], tolerance = 1e-6)
  dg <- gbi_diagnostics(f)
  expect_s3_class(dg, "gbi_diagnostics")
  expect_equal(dg$sources$source, c("ok", "bad"))
  expect_true(dg$cancellation >= 0 && dg$cancellation <= 1)
  expect_lt(dg$sources$p[2], dg$sources$p[1])
  expect_output(print(dg), "cancellation")
  expect_output(print(p), "Criterion profile")
  pdf(NULL); expect_silent(plot(p)); dev.off()
  fc <- gbi(MDPL::mdpl_glm(Y ~ A * X), tr, srcs, treat = "A", method = "cv", type = "press")
  expect_false(is.null(gbi_profile(fc)$cv))
})
