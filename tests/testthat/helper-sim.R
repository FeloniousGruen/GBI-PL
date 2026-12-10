sim_surv <- function(n, shape = 1.3, bias = 0) {
  X <- rnorm(n, 1); U <- rnorm(n)
  A <- rbinom(n, 1, if (bias == 0) 0.5 else plogis(X - 1 + bias * U))
  lp <- -0.6 * A + 0.2 * A * X + 0.4 * X + bias * U
  T <- (-log(runif(n)) / (0.15 * exp(lp)))^(1 / shape)
  C <- pmin(rexp(n, 0.05), 6)
  data.frame(time = pmin(T, C), status = as.integer(T <= C), A = A, X = X)
}

sim_cr <- function(n) {
  X <- rnorm(n, 1); A <- rbinom(n, 1, 0.5)
  h1 <- 0.10 * exp(-0.6 * A + 0.3 * X); h2 <- 0.06 * exp(0.3 * A)
  T <- rexp(n, h1 + h2); ev <- ifelse(runif(n) < h1 / (h1 + h2), 1L, 2L)
  C <- pmin(rexp(n, 0.04), 8)
  data.frame(time = pmin(T, C), event = ifelse(T <= C, ev, 0L), A = A, X = X)
}
