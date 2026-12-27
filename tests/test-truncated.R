# The formulas in truncated.qmd, and what it says about dist_truncated()

test_that("the density, cdf and quantiles are those of the conditional distribution", {
  X <- dist_gamma(3, 1)
  Y <- dist_truncated(X, 1.5, 5)
  kept <- pgamma(5, 3) - pgamma(1.5, 3)
  x <- c(1.6, 3, 4.9)
  p <- c(0.1, 0.5, 0.95)
  expect_equal(dens1(Y, x), dgamma(x, 3) / kept)
  expect_equal(cdf1(Y, x), (pgamma(x, 3) - pgamma(1.5, 3)) / kept)
  expect_equal(quantiles(Y, p), qgamma(pgamma(1.5, 3) + p * kept, 3))
  expect_equal(dens1(Y, c(1.4, 5.1)), c(0, 0))
  # As in the interactive figure
  part <- \(shape) pgamma(5, shape) - pgamma(1.5, shape)
  expect_equal(mean(Y), 3 * part(4) / kept)
  expect_equal(variance(Y), 12 * part(5) / kept - (3 * part(4) / kept)^2)
})

test_that("both limits are included", {
  X <- dist_poisson(2)
  expect_equal(
    dens1(dist_truncated(X, 1, 3), 0:4),
    c(0, dpois(1:3, 2), 0) / sum(dpois(1:3, 2))
  )
  expect_equal(dens1(dist_truncated(X, 0), 0:3), dpois(0:3, 2))
  mixed <- dist_truncated(dist_inflated(dist_normal(1, 1), 0.3, 0), 0)
  expect_equal(cdf1(mixed, 0), 0.3 / (0.3 + 0.7 * pnorm(1)))
  expect_error(dist_truncated(X, 2, 2))
  expect_true(is.nan(dens1(dist_truncated(dist_uniform(0, 1), 2, 3), 2.5)))
})

test_that("the general results for the mean and variance hold", {
  for (a in seq(-5, 4)) {
    expect_lt(variance(dist_truncated(dist_normal(), a)), 1)
    expect_gt(mean(dist_truncated(dist_normal(), a)), 0)
    for (b in a + c(0.5, 1, 4)) {
      expect_lt(variance(dist_truncated(dist_normal(), a, b)), 1)
    }
  }
  # Given a type II Pareto variable is above a, the rest has scale sigma + a
  X <- dist_pareto(3, 2)
  Y <- dist_truncated(X, 4)
  expect_equal(cdf1(Y, 4 + 1:5), cdf1(dist_pareto(3, 6), 1:5))
  expect_gt(variance(Y), variance(X))
})

test_that("the zero-truncated Poisson has the mean and variance given", {
  x <- 1:200
  for (lambda in c(0.01, 0.5, 3, 40)) {
    f <- dens1(dist_truncated(dist_poisson(lambda), 1), x)
    mu <- lambda / (1 - exp(-lambda))
    expect_equal(sum(x * f), mu)
    expect_equal(sum((x - mu)^2 * f), mu * (1 + lambda - mu))
    expect_lte(mu * (1 + lambda - mu), mu) # equal after rounding if lambda is large
  }
})

test_that("some distributions keep their form", {
  y <- c(0.1, 0.8, 2.5)
  expect_equal(cdf1(dist_truncated(dist_uniform(0, 9), 2, 5), 2 + y), y / 3)
  expect_equal(cdf1(dist_truncated(dist_exponential(0.7), 2), 2 + y), pexp(y, 0.7))
  expect_equal(cdf1(dist_truncated(dist_geometric(0.3), 4), 4 + 0:5), pgeom(0:5, 0.3))
  # Pareto type I: X / m given X > a is a / m times the same distribution
  type_i <- \(x, m) 1 - (m / x)^1.5
  expect_equal((type_i(3 + y, 2) - type_i(3, 2)) / (1 - type_i(3, 2)), type_i(3 + y, 3))
  half <- dist_truncated(dist_normal(0, 2), 0)
  expect_equal(cdf1(half, y), pnorm(y, 0, 2) - pnorm(-y, 0, 2))
})

test_that("dist_truncated() behaves as described", {
  # If these fail, distributional has improved, and the chapter should be changed
  positive <- dist_truncated(dist_poisson(3), 1)
  mu <- 3 / (1 - exp(-3))
  expect_gt(abs(mean(positive) - mu), 1e-4)
  expect_equal(mean(positive), mean(quantiles(positive, ppoints(1000))))
  expect_equal(variance(positive), var(quantiles(positive, ppoints(1000))))
  expect_error(skewness(positive), "no applicable method")
  # Numerical integration misses a narrow peak
  expect_lt(variance(dist_truncated(dist_normal(100, 1), 0)), 0)
  # The integral leaves out a point mass, which matters unless it is at 0
  mixed_mean <- \(at) {
    kept <- 0.3 + 0.7 * pnorm(1)
    part <- quad(\(x) x * dnorm(x, 1), 0, Inf)
    c(
      mean(dist_truncated(dist_inflated(dist_normal(1, 1), 0.3, at), 0)),
      (0.3 * at + 0.7 * part) / kept
    )
  }
  expect_equal(mixed_mean(0)[1], mixed_mean(0)[2])
  expect_gt(abs(diff(mixed_mean(1))), 0.3)
  # The mean for a sample is exact
  expect_equal(mean(dist_truncated(dist_sample(list(c(1, 2, 3.5, 4, 9))), 2, 4)), 9.5 / 3)
  # Rounding errors in the upper tail
  far <- dist_truncated(dist_normal(), 9)
  expect_equal(dens1(far, 9.1), Inf)
  expect_equal(quantiles(far, 0.3), Inf)
  expect_lt(pnorm(8.2), 1)
  expect_equal(1 - pnorm(8.3), 0)
  upper <- quantile(far, 0.3, tail = "upper")
  expect_equal(pnorm(-upper) / pnorm(-9), 0.3)
  mirror <- dist_truncated(dist_normal(), upper = -9)
  expect_equal(dens1(mirror, -9.1), dnorm(9.1) / pnorm(-9))
  expect_equal(-mean(mirror), dnorm(9) / pnorm(-9))
})

test_that("Robert's method gives a truncated Normal distribution", {
  for (a in c(0.001, 1, 5, 30)) {
    r <- (a + sqrt(a^2 + 4)) / 2
    accepted <- \(z) r * exp(-r * (z - a)) * exp(-(z - r)^2 / 2)
    z <- a + c(0.01, 0.1, 0.3) / r
    normal <- dnorm(z, log = TRUE) - pnorm(-a, log.p = TRUE)
    total <- quad(accepted, a, a + 40 / r)
    expect_equal(accepted(z) / total, exp(normal))
    expect_gt(total, 0.76)
  }
  expect_gt(total, 0.99)
})

test_that("maximum likelihood matches the moments of the truncated distribution", {
  # Zero-truncated Poisson
  y <- c(1, 1, 2, 1, 4, 2, 3)
  minus_log_lik <- \(lambda) {
    -log_likelihood(dist_truncated(dist_poisson(lambda), 1), list(y))
  }
  lambda <- optimize(minus_log_lik, c(0.01, 10), tol = 1e-8)$minimum
  expect_equal(lambda / (1 - exp(-lambda)), mean(y), tolerance = 1e-6)

  # log_likelihood() includes both terms
  expect_equal(
    log_likelihood(dist_truncated(dist_poisson(2), 1), list(y)),
    sum(dpois(y, 2, log = TRUE)) - length(y) * log(1 - exp(-2))
  )

  # A Normal truncated at 0 has a coefficient of variation less than 1, which tends
  # to 1 as the mean decreases
  cv <- \(mu) {
    d <- dist_truncated(dist_normal(-mu, 1), upper = 0)
    -sqrt(variance(d)) / mean(d)
  }
  values <- sapply(c(5, 1, 0, -2, -5, -15), cv)
  expect_true(all(diff(values) > 0) && all(values < 1))
  expect_gt(values[6], 0.99)
})

test_that("a rectified distribution is an inflated truncated distribution", {
  X <- dist_normal(1, 1)
  Y <- dist_inflated(dist_truncated(X, 0), cdf(X, 0), 0)
  expect_equal(cdf1(Y, c(-1, 0, 1, 3)), c(0, pnorm(c(-1, 0, 2))))
})
