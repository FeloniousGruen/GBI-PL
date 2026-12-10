library(survival)

test_that("gbi_cox matches coxph (coefficients, information, sandwich, loglik)", {
  set.seed(1); d <- sim_surv(250)
  m <- gbi_cox(Surv(time, status) ~ A * X)$fit(d)
  cf <- coxph(Surv(time, status) ~ A * X, d, ties = "breslow")
  cr <- coxph(Surv(time, status) ~ A * X, d, ties = "breslow", robust = TRUE)
  expect_equal(unname(m$par), unname(coef(cf)), tolerance = 1e-6)
  expect_equal(unname(m$OI), unname(solve(cf$var)), tolerance = 1e-6)
  expect_equal(unname(m$sandwich), unname(cr$var), tolerance = 1e-6)
  expect_equal(sum(m$loglik_mat(m$par)), as.numeric(cf$loglik[2]), tolerance = 1e-6)
})

test_that("Cox survival effect uses the Breslow baseline", {
  set.seed(2); d <- sim_surv(250)
  m <- gbi_cox(Surv(time, status) ~ A * X)$fit(d)
  cf <- coxph(Surv(time, status) ~ A * X, d, ties = "breslow")
  nd <- data.frame(X = c(0, 1))
  eff <- m$effect_at(m$par, nd, "A", "survival", 3)
  sf <- function(a) summary(survfit(cf, newdata = data.frame(A = a, X = nd$X)), times = 3)$surv
  expect_equal(as.numeric(eff), as.numeric(sf(1) - sf(0)), tolerance = 1e-6)
})

test_that("Fine-Gray agrees with cmprsk::crr", {
  skip_if_not_installed("cmprsk")
  set.seed(3); d <- sim_cr(300)
  m <- gbi_finegray(Surv(time, event) ~ A + X, cause = "1")$fit(d)
  cr <- cmprsk::crr(d$time, d$event, cbind(A = d$A, X = d$X), failcode = 1, cencode = 0)
  expect_equal(unname(m$par), unname(cr$coef), tolerance = 1e-4)
})

test_that("cause-specific hazards match per-cause coxph and CIFs are additive", {
  set.seed(4); d <- sim_cr(300)
  m <- gbi_csh(Surv(time, event) ~ A + X)$fit(d)
  for (e in 1:2) {
    cf <- coxph(Surv(time, event == e) ~ A + X, d, ties = "breslow")
    expect_equal(unname(m$par[paste0(e, ":", c("A", "X"))]), unname(coef(cf)), tolerance = 1e-6)
  }
  nd <- data.frame(X = c(0, 1)); tt <- 4
  c1 <- gbi_csh(Surv(time, event) ~ A + X, primary = "1")$fit(d)$effect_at(m$par, nd, "A", "cif", tt)
  c2 <- gbi_csh(Surv(time, event) ~ A + X, primary = "2")$fit(d)$effect_at(m$par, nd, "A", "cif", tt)
  S <- function(a) {
    tot <- 0
    for (e in 1:2) {
      cf <- coxph(Surv(time, event == e) ~ A + X, d, ties = "breslow")
      bh <- basehaz(cf, centered = FALSE)
      H0 <- approx(c(0, bh$time), c(0, bh$hazard), xout = tt, method = "constant", f = 0, rule = 2)$y
      tot <- tot + H0 * exp(coef(cf)["A"] * a + coef(cf)["X"] * nd$X)
    }
    exp(-tot)
  }
  expect_equal(as.numeric(c1 + c2), as.numeric(-(S(1) - S(0))), tolerance = 1e-6)
})

test_that("parametric fits match survreg", {
  set.seed(5); d <- sim_surv(250)
  w <- survreg(Surv(time, status) ~ A * X, d, dist = "weibull")
  mw <- gbi_weibull(Surv(time, status) ~ A * X)$fit(d)
  expect_equal(unname(mw$par), unname(c(-coef(w) / w$scale, -log(w$scale))), tolerance = 1e-6)
  ln <- survreg(Surv(time, status) ~ A * X, d, dist = "lognormal")
  ma <- gbi_aft(Surv(time, status) ~ A * X, "lognormal")$fit(d)
  expect_equal(unname(ma$par), unname(c(coef(ln), log(ln$scale))), tolerance = 1e-6)
  expect_equal(sum(ma$loglik_mat(ma$par)), as.numeric(ln$loglik[2]),
               tolerance = 1e-5)
  ex <- survreg(Surv(time, status) ~ A * X, d, dist = "exponential")
  me <- gbi_exponential(Surv(time, status) ~ A * X)$fit(d)
  expect_equal(unname(me$par), unname(-coef(ex)), tolerance = 1e-6)
})

test_that("unsupported inputs give clear errors", {
  set.seed(6); d <- sim_surv(100)
  expect_error(gbi(survival::coxph, d, list(d)), "must be a specification")
  expect_error(gbi_weibull(Surv(time, status) ~ A)$fit(transform(d, time = 0)), "positive")
})
