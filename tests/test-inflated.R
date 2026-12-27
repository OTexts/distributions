# Results in inflated.qmd

inflate <- function(f, omega, c = 0) \(x) omega * (x == c) + (1 - omega) * f(x)

test_that("the mean, variance and generating functions of an inflated count are correct", {
  x <- 0:200
  omega <- 0.2
  f_Y <- dnbinom(x, 2.5, mu = 3)
  v_Y <- 3 + 3^2 / 2.5
  for (value in c(0, 4)) {
    f <- omega * (x == value) + (1 - omega) * f_Y
    m <- sum(x * f)
    v <- sum((x - m)^2 * f)
    expect_equal(sum(f), 1)
    expect_equal(m, omega * value + (1 - omega) * 3)
    expect_equal(v, (1 - omega) * v_Y + omega * (1 - omega) * (3 - value)^2)
    expect_equal(sum(x^3 * f), omega * value^3 + (1 - omega) * sum(x^3 * f_Y))
    expect_equal(
      sum(exp(0.1 * x) * f),
      omega * exp(0.1 * value) + (1 - omega) * sum(exp(0.1 * x) * f_Y)
    )
    dist <- dist_inflated(dist_negative_binomial(2.5, 2.5 / 5.5), omega, x = value)
    expect_equal(dens1(dist, 0:20), f[1:21])
    expect_equal(cdf1(dist, 0:20), cumsum(f)[1:21])
    expect_equal(mean(dist), m)
    expect_equal(variance(dist), if (value == 0) v else NA_real_)
  }
})

test_that("inflation at zero gives overdispersion", {
  omega <- 0.3
  X <- dist_inflated(dist_binomial(10, 0.4), omega)
  expect_equal(variance(X) / mean(X), 2.4 / 4 + omega * 4)
})

test_that("the quantiles of a zero-inflated distribution are correct", {
  omega <- 0.3
  p <- c(0.01, 0.3, 0.35, 0.5, 0.95)
  for (Y in list(dist_poisson(3), dist_gamma(0.8, 0.25))) {
    X <- dist_inflated(Y, omega)
    p_zero <- cdf1(X, 0)
    base <- quantiles(Y, pmax(p - omega, 0) / (1 - omega))
    expect_equal(quantiles(X, p), ifelse(p <= p_zero, 0, base))
  }
})

test_that("the zero-inflated Poisson and Negative Binomial results are correct", {
  omega <- 0.3
  lambda <- 4
  zip <- dist_inflated(dist_poisson(lambda), omega)
  expect_equal(dens1(zip, 0), omega + (1 - omega) * exp(-lambda))
  expect_equal(variance(zip), (1 - omega) * lambda * (1 + omega * lambda))
  n <- 2
  mu <- 3
  zinb <- dist_inflated(dist_negative_binomial(n, n / (n + mu)), omega)
  expect_equal(dens1(zinb, 0), omega + (1 - omega) * (n / (n + mu))^n)
  expect_equal(mean(zinb), (1 - omega) * mu)
  expect_equal(variance(zinb), (1 - omega) * mu * (1 + omega * mu + mu / n))
  # Same mean and variance, with probability size / (size + mean)
  size <- (1 - omega) / omega
  nb <- dist_negative_binomial(size, 1 / (1 + omega * lambda))
  expect_equal(size / (size + mean(zip)), 1 / (1 + omega * lambda))
  expect_equal(mean(nb), mean(zip))
  expect_equal(variance(nb), variance(zip))
})

test_that("a hurdle model is a zero-inflated model with another parameter", {
  theta <- 0.4
  hurdle <- dist_inflated(dist_truncated(dist_poisson(3), lower = 1), theta)
  f <- c(theta, (1 - theta) * dpois(1:9, 3) / (1 - dpois(0, 3)))
  expect_equal(dens1(hurdle, 0:9), f)
  omega <- (theta - dpois(0, 3)) / (1 - dpois(0, 3))
  expect_equal(dens1(dist_inflated(dist_poisson(3), omega), 0:9), f)
})

test_that("distributional treats the inflated value as described", {
  X <- dist_inflated(dist_exponential(2), 0.3)
  expect_equal(dens1(X, 0), 0.3 + 0.7 * 2)
  expect_equal(cdf1(X, 0), 0.3)
  expect_equal(log_likelihood(X, list(0)), log(0.3 + 0.7 * 2))
  expect_equal(dens1(dist_inflated(dist_gamma(3, 1), 0.3), 0), 0.3)
  expect_equal(dens1(dist_inflated(dist_gamma(0.8, 0.25), 0.5), 0), Inf)
  # The highest density region should be the point zero and one interval
  region <- unname(unlist(hdr(dist_inflated(dist_gamma(3, 1), 0.3), 90)))
  expect_gt(region[3], 0.1) # the upper end of the first part
  expect_error(skewness(X))
  expect_error(kurtosis(X))
  expect_error(dist_inflated(dist_poisson(1), -0.1))
  # Two inflated values
  twice <- dist_inflated(dist_inflated(dist_poisson(3), 0.2), 0.1, x = 1)
  expect_equal(
    dens1(twice, 0:2),
    0.9 * (0.2 * (0:2 == 0) + 0.8 * dpois(0:2, 3)) + 0.1 * (0:2 == 1)
  )
})

test_that("the rectified Normal results are correct", {
  for (mu in c(-1, 0, 1.5)) {
    sigma <- 2
    z <- mu / sigma
    normal <- dist_normal(mu, sigma)
    X <- dist_inflated(dist_truncated(normal, lower = 0), prob = cdf(normal, 0))
    m <- mu * pnorm(z) + sigma * dnorm(z)
    m2 <- (mu^2 + sigma^2) * pnorm(z) + mu * sigma * dnorm(z)
    f <- \(x) dnorm(x, mu, sigma)
    expect_equal(quad(\(x) x * f(x), 0, Inf), m)
    expect_equal(quad(\(x) x^2 * f(x), 0, Inf), m2)
    expect_equal(mean(X), m)
    expect_equal(variance(X), m2 - m^2)
    p <- c(0.1, 0.5, 0.9)
    expect_equal(quantiles(X, p), pmax(0, mu + sigma * qnorm(p)))
    expect_equal(cdf1(X, 0:3), pnorm(0:3, mu, sigma))
    expect_equal(dens1(X, 1:3), f(1:3))
  }
})

zip_log_lik <- function(x, omega, lambda) {
  sum(log(inflate(\(x) dpois(x, lambda), omega)(x)))
}

test_that("the zero-inflated Poisson estimates maximise the likelihood", {
  x <- boot::nitrofen$brood2
  m <- length(x)
  m0 <- sum(x == 0)
  lambda <- uniroot(
    \(l) l / (1 - exp(-l)) - sum(x) / (m - m0),
    c(1, 20),
    tol = 1e-12
  )$root
  omega <- 1 - mean(x) / lambda
  expect_equal(omega + (1 - omega) * exp(-lambda), m0 / m)
  best <- optim(
    c(0, 1),
    \(p) -zip_log_lik(x, plogis(p[1]), exp(p[2])),
    control = list(reltol = 1e-14)
  )
  expect_equal(
    c(plogis(best$par[1]), exp(best$par[2])),
    c(omega, lambda),
    tolerance = 1e-4
  )
  # EM algorithm
  par <- c(0.5, 1)
  for (i in 1:200) {
    tau <- par[1] / (par[1] + (1 - par[1]) * exp(-par[2]))
    par <- c(tau * m0 / m, sum(x) / (m - tau * m0))
  }
  expect_equal(par, c(omega, lambda))
})

test_that("the estimate is on the boundary if zeros are not too common", {
  x <- c(0, 1, 1, 1, 2, 2, 2)
  expect_lt(mean(x == 0), exp(-mean(x)))
  grid <- expand.grid(omega = seq(0, 0.9, 0.05), lambda = mean(x) * seq(0.5, 2, 0.05))
  log_lik <- purrr::pmap_dbl(grid, \(omega, lambda) zip_log_lik(x, omega, lambda))
  best <- unlist(grid[which.max(log_lik), ])
  expect_equal(unname(best), c(0, mean(x)))
})

test_that("the score test for inflation is approximately Chi-squared", {
  withr::local_seed(1)
  m <- 400
  statistic <- replicate(1e4, {
    x <- rpois(m, 1.5)
    p0 <- exp(-mean(x))
    (sum(x == 0) - m * p0)^2 / (m * p0 * (1 - p0 - mean(x) * p0))
  })
  expect_equal(mean(statistic), 1, tolerance = 0.05)
  expect_equal(mean(statistic > qchisq(0.95, 1)), 0.05, tolerance = 0.15)
})

test_that("the probability generating function is correct", {
  x <- 0:200
  for (value in c(0, 4)) {
    f <- inflate(\(x) dpois(x, 3), 0.2, value)(x)
    expect_equal(sum(0.7^x * f), 0.2 * 0.7^value + 0.8 * exp(3 * (0.7 - 1)))
  }
})
