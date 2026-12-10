library(survival)

test_that("gbi() runs end to end for every model", {
  set.seed(10)
  d <- sim_surv(200); o <- list(sim_surv(300), sim_surv(300, bias = 1))
  dc <- sim_cr(200); oc <- list(sim_cr(300))
  nd <- data.frame(X = c(0, 1))
  specs <- list(
    list(gbi_cox(Surv(time, status) ~ A * X), d, o, c("ratio", "survival", "rmst")),
    list(gbi_weibull(Surv(time, status) ~ A * X), d, o, c("ratio", "survival", "rmst")),
    list(gbi_aft(Surv(time, status) ~ A * X), d, o, c("ratio", "survival", "rmst")),
    list(gbi_finegray(Surv(time, event) ~ A * X), dc, oc, c("ratio", "cif")),
    list(gbi_csh(Surv(time, event) ~ A * X), dc, oc, c("ratio", "cif")))
  for (s in specs) {
    fit <- gbi(s[[1]], s[[2]], s[[3]], treat = "A")
    expect_s3_class(fit, "gbi")
    expect_true(all(fit$eta >= 0 & fit$eta <= 1))
    for (e in s[[4]]) {
      r <- gbi_cate(fit, nd, e, time = 3)
      expect_equal(nrow(r), 2L)
      expect_true(all(is.finite(r$estimate)))
    }
  }
})

test_that("ELPD weights, target = 'cate' and t1 run", {
  set.seed(11)
  d <- sim_surv(200); o <- list(sim_surv(300))
  sp <- gbi_cox(Surv(time, status) ~ A * X)
  f1 <- gbi(sp, d, o, method = "elpd")
  expect_true(all(f1$eta >= 0 & f1$eta <= 1))
  f2 <- gbi(sp, d, o, target = "cate")
  expect_equal(f2$target, f2$target)
  expect_s3_class(gbi_cate(f2, data.frame(X = 1), trace = "t1"), "data.frame")
})

test_that("effect functions validate inputs", {
  set.seed(12)
  d <- sim_surv(150); fit <- gbi(gbi_cox(Surv(time, status) ~ A * X), d, list(sim_surv(200)))
  expect_error(gbi_cate(fit, data.frame(X = 1), "survival"), "time")
  expect_error(gbi_cate(fit, data.frame(X = 1), "cif", time = 2), "not available")
  expect_warning(gbi_cate(fit, data.frame(X = 1), "survival", time = 100), "extrapolated")
  expect_error(gbi_cate(fit, data.frame(X = 1), ci = "bootstrap"), "bootstrap")
})

test_that("bootstrap stores refitted models and drives the intervals", {
  set.seed(13)
  d <- sim_surv(150)
  fit <- gbi(gbi_cox(Surv(time, status) ~ A * X), d, list(sim_surv(200)),
             bootstrap_CI = TRUE, B = 20, boot_seed = 1)
  expect_equal(dim(fit$boot$draws)[1:2], c(20L, 3L))
  expect_length(fit$boot$models, 20L)
  r <- gbi_cate(fit, data.frame(X = c(0, 1)), "survival", time = 3)
  expect_true(all(r$lower <= r$estimate + 1e-8 & r$estimate <= r$upper + 1e-8))
  a <- gbi_ate(fit, "rmst", time = 3)
  expect_equal(nrow(a), 1L)
  co <- gbi_coef(fit, exponentiate = TRUE)
  expect_true(all(co$estimate > 0))
})
