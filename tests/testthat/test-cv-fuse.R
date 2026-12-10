library(survival)

test_that("fuse = all reproduces the default and a subset fuses only that block", {
  set.seed(31)
  d <- sim_surv(250); o <- list(a = sim_surv(400), b = sim_surv(400, bias = 1))
  sp <- gbi_cox(Surv(time, status) ~ A * X)
  f0 <- gbi(sp, d, o); f1 <- gbi(sp, d, o, fuse = c("A", "X", "A:X"))
  expect_equal(f1$posterior$t2$mean, f0$posterior$t2$mean, tolerance = 1e-6)
  expect_equal(f1$eta, f0$eta, tolerance = 1e-6)
  ft <- gbi(sp, d, o, fuse = "treatment")
  expect_equal(ft$fit_obs[[1]]$shared, c("A", "A:X"))
  expect_equal(ft$target, c("A", "A:X"))
  Ie <- MDPL::model_info(ft$fit_exp, TRUE); dl <- ft$posterior$t2$mean - ft$fit_exp$par
  expect_equal(unname(Ie["X", "X"] * dl[["X"]] + sum(Ie["X", c("A", "A:X")] * dl[c("A", "A:X")])),
               0, tolerance = 1e-8)
  expect_error(gbi(sp, d, o, fuse = "nope"), "not in the model")
  expect_error(gbi(sp, d, o, fuse = "A", pooled = TRUE), "pooled")
})

test_that("the sandwich covariance is the sampling variance and is below the curvature one", {
  set.seed(32)
  d <- sim_surv(250); o <- list(a = sim_surv(400))
  sp <- gbi_cox(Surv(time, status) ~ A * X)
  fs <- gbi(sp, d, o); fc <- gbi(sp, d, o, cov = "curvature")
  expect_equal(fs$posterior$t2$mean, fc$posterior$t2$mean)
  dif <- fc$posterior$t2$cov - fs$posterior$t2$cov
  expect_true(all(eigen(dif, symmetric = TRUE, only.values = TRUE)$values > -1e-10))
  expect_equal(fs$posterior$t2$curvature_cov, fc$posterior$t2$cov)
  eta0 <- gbi(sp, d, o, trace_mult = 2)$rct
  expect_equal(unname(fs$rct$cov), unname(fs$fit_exp$sandwich), tolerance = 1e-8)
})

test_that("method = cv runs for kfold and influence-function deletion and takes a custom loss", {
  set.seed(33)
  d <- sim_surv(250); o <- list(a = sim_surv(500), b = sim_surv(500, bias = 1.5))
  for (sp in list(gbi_cox(Surv(time, status) ~ A * X), gbi_weibull(Surv(time, status) ~ A * X))) {
    fk <- gbi(sp, d, o, method = "cv", folds = 5)
    fi <- gbi(sp, d, o, method = "cv", type = "if")
    expect_equal(dim(fk$eta), c(2L, 1L)); expect_equal(dim(fi$eta), c(2L, 1L))
    expect_true(all(fk$eta >= 0 & fk$eta <= 1))
    fb <- gbi(sp, d, o, method = "cv", folds = 5, loss = gbi_brier(3))
    expect_equal(dim(fb$eta), c(2L, 1L))
  }
  sq <- function(Theta, data, model) (Theta[, "A"] - (-0.6))^2
  fc <- gbi(gbi_cox(Surv(time, status) ~ A * X), d, o, method = "cv", folds = 5, loss = sq)
  expect_equal(dim(fc$eta), c(2L, 1L))
  expect_error(gbi(gbi_cox(Surv(time, status) ~ A * X), d, o, method = "cv", folds = 5,
                   loss = function(Theta, data, model) 1), "one value per")
})

test_that("influence-function deletion agrees with exact leave-one-out for Cox weights", {
  set.seed(34)
  d <- sim_surv(120); o <- list(a = sim_surv(300))
  sp <- gbi_cox(Surv(time, status) ~ A * X)
  fe <- sp$fit(d); fo <- sp$fit(o[[1]])
  Ie <- MDPL::model_info(fe, TRUE); Io <- MDPL::model_info(fo, TRUE)
  eta <- 0.5; n <- nrow(d)
  S <- Ie + eta * Io
  th <- solve(S, Ie %*% fe$par + eta * Io %*% fo$par)
  i <- 7
  if_i <- th - solve(S, Ie %*% fe$dfbeta[i, ])
  m <- sp$fit(d[-i, ]); g <- (n - 1) / n
  ex <- solve(MDPL::model_info(m, TRUE) + g * eta * Io,
              MDPL::model_info(m, TRUE) %*% m$par + g * eta * Io %*% fo$par)
  expect_lt(max(abs(if_i - ex)), 0.05)
})

test_that("gbi_brier checks its inputs and models", {
  expect_error(gbi_brier(-1), "positive")
  set.seed(35)
  d <- sim_cr(200)
  m <- gbi_finegray(Surv(time, event) ~ A * X, cause = "1")$fit(d)
  expect_error(gbi_brier(3)(matrix(0, nrow(d), 2), d, m), "gbi_cox")
})

test_that("a fuse subset with elpd and the bootstrap still runs", {
  set.seed(36)
  d <- sim_surv(200); o <- list(a = sim_surv(300))
  sp <- gbi_weibull(Surv(time, status) ~ A * X)
  f <- gbi(sp, d, o, method = "elpd", fuse = "treatment", bootstrap_CI = TRUE, B = 4)
  expect_equal(f$boot$B, 4)
  expect_output(print(f), "Fused parameters")
})
