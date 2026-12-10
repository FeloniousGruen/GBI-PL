library(survival)

test_that("a Weibull source is projected to the shared Cox coefficients", {
  set.seed(20)
  tr <- gbi_cox(Surv(time, status) ~ A * X)$fit(sim_surv(200))
  d <- sim_surv(400)
  src <- gbi_weibull(Surv(time, status) ~ A * X)$fit(d)
  al <- gbi:::align_source(tr, src)
  sh <- names(tr$par)
  expect_equal(names(al$par), sh)
  expect_equal(al$par, src$par[sh])
  V <- solve(src$OI)
  expect_equal(unname(al$OI), unname(solve(V[sh, sh])), tolerance = 1e-8)
  expect_equal(unname(al$robust_info), unname(solve(src$sandwich[sh, sh])), tolerance = 1e-8)
})

test_that("a Weibull-PH trial borrows nothing on unshared parameters from a Cox source", {
  set.seed(21)
  tr <- gbi_weibull(Surv(time, status) ~ A * X)$fit(sim_surv(200))
  al <- gbi:::align_source(tr, gbi_cox(Surv(time, status) ~ A * X)$fit(sim_surv(300)))
  unshared <- c("(Intercept)", "log_shape")
  expect_equal(al$par[unshared], tr$par[unshared])
  expect_true(all(al$OI[unshared, ] == 0) && all(al$OI[, unshared] == 0))
})

test_that("Weibull AFT <-> PH conversion reproduces the other parameterisation", {
  set.seed(22)
  d <- sim_surv(300)
  ph <- gbi_weibull(Surv(time, status) ~ A * X)$fit(d)
  aft <- gbi_aft(Surv(time, status) ~ A * X, "weibull")$fit(d)
  a2p <- gbi:::align_source(ph, aft)
  expect_equal(unname(a2p$par), unname(ph$par), tolerance = 1e-5)
  expect_equal(unname(a2p$OI), unname(ph$OI), tolerance = 1e-3)
  p2a <- gbi:::align_source(aft, ph)
  expect_equal(unname(p2a$par), unname(aft$par), tolerance = 1e-5)
  expect_equal(unname(p2a$OI), unname(aft$OI), tolerance = 1e-3)
  cx <- gbi_cox(Surv(time, status) ~ A * X)$fit(d)
  expect_equal(gbi:::align_source(cx, aft)$par, a2p$par[names(cx$par)])
})

test_that("models that do not estimate the same quantity cannot be mixed", {
  set.seed(23)
  d <- sim_surv(150); dc <- sim_cr(150)
  cx <- gbi_cox(Surv(time, status) ~ A * X)$fit(d)
  expect_error(gbi:::align_source(cx, gbi_aft(Surv(time, status) ~ A * X, "lognormal")$fit(d)),
               "do not estimate the same quantity")
  fg <- gbi_finegray(Surv(time, event) ~ A * X)$fit(dc)
  expect_error(gbi:::align_source(fg, gbi_csh(Surv(time, event) ~ A * X)$fit(dc)),
               "do not estimate the same quantity")
  aftw <- gbi_aft(Surv(time, status) ~ A * X, "weibull")$fit(d)
  expect_error(gbi:::align_source(aftw, cx), "do not estimate the same quantity")
  expect_error(gbi(gbi_cox(Surv(time, status) ~ A * X), d, list(d),
                   obs_model = gbi_weibull(Surv(time, status) ~ A * X), pooled = TRUE), "pooled")
})

test_that("obs_model equal to model reproduces the unmixed fit", {
  set.seed(24)
  d <- sim_surv(250); o <- list(a = sim_surv(400), b = sim_surv(400, bias = 1))
  sp <- gbi_cox(Surv(time, status) ~ A * X)
  f0 <- gbi(sp, d, o); f1 <- gbi(sp, d, o, obs_model = sp)
  expect_equal(f1$eta, f0$eta, tolerance = 1e-6)
  expect_equal(f1$posterior$t2$mean, f0$posterior$t2$mean, tolerance = 1e-6)
})

test_that("mixed fits run end to end, including ELPD, model-based information and bootstrap", {
  set.seed(25)
  d <- sim_surv(250); o <- list(w = sim_surv(500), e = sim_surv(500, shape = 1, bias = 0.5))
  nd <- data.frame(X = c(0, 1))
  f <- gbi(gbi_cox(Surv(time, status) ~ A * X), d, o,
           obs_model = list(gbi_weibull(Surv(time, status) ~ A * X),
                            gbi_exponential(Surv(time, status) ~ A * X)))
  expect_true(all(f$eta >= 0 & f$eta <= 1))
  expect_output(print(f), "modelled differently")
  expect_equal(nrow(gbi_cate(f, nd, "survival", time = 3)), 2L)
  fm <- gbi(gbi_cox(Surv(time, status) ~ A * X), d, o, robust = FALSE,
            obs_model = gbi_weibull(Surv(time, status) ~ A * X))
  expect_true(all(is.finite(fm$posterior$t2$mean)))
  fe <- gbi(gbi_weibull(Surv(time, status) ~ A * X), d, o["w"], method = "elpd",
            obs_model = gbi_aft(Surv(time, status) ~ A * X, "weibull"))
  expect_true(all(fe$eta >= 0 & fe$eta <= 1))
  fb <- gbi(gbi_cox(Surv(time, status) ~ A * X), d, o["w"], obs_model = gbi_weibull(Surv(time, status) ~ A * X),
            bootstrap_CI = TRUE, B = 10, boot_seed = 1)
  expect_equal(fb$boot$failed, 0L)
  expect_equal(nrow(gbi_ate(fb, "rmst", time = 3)), 1L)
})

test_that("studies that target different things cannot be merged", {
  set.seed(40)
  d <- sim_surv(200); o <- sim_surv(300)
  expect_error(gbi(gbi_cox(Surv(time, status) ~ A * X), d, list(o),
                   obs_model = gbi_cox(Surv(time, status) ~ A)), "different covariates")
  expect_error(gbi(gbi_cox(Surv(time, status) ~ A), d, list(o),
                   obs_model = gbi_weibull(Surv(time, status) ~ A * X)), "different covariates")
  dc <- sim_cr(300)
  expect_error(gbi(gbi_finegray(Surv(time, event) ~ A * X, cause = "1"), dc, list(dc),
                   obs_model = gbi_finegray(Surv(time, event) ~ A * X, cause = "2")),
               "do not estimate the same quantity")
  tr <- gbi_finegray(Surv(time, event) ~ A * X, cause = "1")$fit(dc)
  sr <- gbi_finegray(Surv(time, event) ~ A * X, cause = "2")$fit(dc)
  expect_error(MDPL::check_same_target(tr, list(sr)), "different model family or estimand")
})
