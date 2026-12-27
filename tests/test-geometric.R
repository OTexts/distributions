# Results in geometric.qmd which are not in the data file

test_that("the two versions have the stated properties", {
  p <- 0.3
  trials <- dist_geometric(p) + 1
  expect_equal(mean(trials), 1 / p)
  expect_equal(variance(trials), (1 - p) / p^2)
  expect_equal(1 - cdf1(trials, 1:6), (1 - p)^(1:6))
  y <- 1:200
  expect_equal(sum(y * p * (1 - p)^(y - 1)), 1 / p)
  # With the mean as the parameter
  mu <- 2.5
  X <- dist_geometric(1 / (1 + mu))
  expect_equal(dens1(X, 0:6), (mu / (1 + mu))^(0:6) / (1 + mu))
  expect_equal(c(mean(X), variance(X)), c(mu, mu + mu^2))
  # Stan's neg_binomial() has a shape and rate
  expect_equal(dens1(dist_geometric(p), 0:6), dnbinom(0:6, 1, mu = 1 / (p / (1 - p))))
  expect_equal(mean(dist_geometric(1)), 0)
  expect_equal(dens1(dist_geometric(1), 0), 1)
})

test_that("both versions lack memory", {
  p <- 0.3
  at_least <- \(x) 1 - cdf1(dist_geometric(p), x - 1)
  more <- \(x) 1 - cdf1(dist_geometric(p), x)
  expect_equal(at_least(3 + 0:5) / at_least(3), at_least(0:5))
  expect_equal(more(3 + 0:5) / more(3), at_least(0:5))
  expect_equal(more(3 + 0:5 - 1) / more(3 - 1), more(0:5 - 1)) # for trials
  expect_equal(dens1(dist_geometric(p), 0:9) / at_least(0:9), rep(p, 10))
})

test_that("the time of the first of many rare successes is Exponential", {
  m <- 1e6
  x <- c(0.3, 1, 2.7)
  no_success <- pgeom(floor(m * x) - 1, 2 / m, lower.tail = FALSE)
  expect_equal(no_success, (1 - 2 / m)^floor(m * x))
  expect_equal(no_success, exp(-2 * x), tolerance = 1e-5)
})

test_that("the minimum of several variables is Geometric", {
  p <- c(0.1, 0.25, 0.4)
  upper <- sapply(0:6, \(x) prod(pgeom(x, p, lower.tail = FALSE)))
  expect_equal(1 - upper, pgeom(0:6, 1 - prod(1 - p)))
})

test_that("the expected number of trials to find every type is correct", {
  # P(more than k rolls), by inclusion and exclusion
  n <- 6
  more <- \(k) sum((-1)^(1:n + 1) * choose(n, 1:n) * (1 - 1:n / n)^k)
  mean_trials <- sum(sapply(0:500, more))
  expect_equal(mean_trials, n * sum(1 / 1:n))
  expect_equal(round(mean_trials, 1), 14.7)
})

test_that("the entropy is the largest for a given mean", {
  entropy <- \(f) -sum(f[f > 0] * log(f[f > 0]))
  mu <- 2
  largest <- entropy(dgeom(0:500, 1 / (1 + mu)))
  for (f in list(
    dpois(0:500, mu),
    dnbinom(0:500, 0.8, mu = mu),
    dnbinom(0:500, 1.2, mu = mu),
    dbinom(0:500, 6, mu / 6),
    dunif(0:4, -1, 5) * 6 / 5
  )) {
    expect_lt(entropy(f), largest)
  }
})

test_that("the estimates of p have the stated bias and standard error", {
  p <- 0.3
  n <- 200
  t <- 0:5000
  f <- dnbinom(t, n, p)
  estimate <- n / (n + t)
  bias <- sum(f * estimate) - p
  expect_equal(bias / (p * (1 - p) / n), 1, tolerance = 0.01)
  se <- sqrt(sum(f * estimate^2) - sum(f * estimate)^2)
  expect_equal(se / (p * sqrt((1 - p) / n)), 1, tolerance = 0.01)
  f <- dnbinom(t, 3, p)
  expect_equal(sum(f * (3 - 1) / (3 + t - 1)), p)

  # Two sequences end with a success, and one is stopped after four failures
  log_lik <- \(p) sum(dgeom(c(3, 0), p, log = TRUE)) + pgeom(3, p, FALSE, log.p = TRUE)
  best <- optimise(log_lik, c(0.01, 0.99), maximum = TRUE, tol = 1e-8)
  expect_equal(best$maximum, 2 / (2 + 7), tolerance = 1e-5)
})

test_that("the confidence interval contains p often enough", {
  t <- 0:3000
  for (n in c(1, 5)) {
    lower <- qbeta(0.025, n, t + 1)
    upper <- ifelse(t == 0, 1, qbeta(0.975, n, t))
    # At the limits, the observed total is just in a tail with probability 0.025
    expect_equal(pnbinom(4, n, lower[5]), 0.025)
    expect_equal(pnbinom(3, n, upper[5], lower.tail = FALSE), 0.025)
    for (p in c(0.02, 0.2, 0.51, 0.9)) {
      expect_gte(sum(dnbinom(t, n, p)[lower <= p & p <= upper]), 0.95)
    }
  }
})

test_that("the posterior is a Beta distribution", {
  x <- c(4, 0, 7)
  p <- c(0.2, 0.5, 0.7)
  posterior <- sapply(p, \(p) dbeta(p, 2, 3) * prod(dgeom(x, p)))
  ratio <- posterior / dbeta(p, 2 + 3, 3 + sum(x))
  expect_equal(ratio, rep(ratio[1], 3))
})

test_that("a mixture of probabilities has a decreasing hazard", {
  x <- 0:10
  f <- beta(3, 1.5 + x) / beta(2, 1.5)
  at_least <- 1 - c(0, cumsum(f)[-11])
  expect_true(all(diff(f / at_least) < 0))
})

test_that("the method of simulation is correct", {
  # floor(log(U) / log(1 - p)) = x when U is between (1 - p)^(x + 1) and (1 - p)^x
  p <- 0.3
  u <- (seq_len(1e5) - 0.5) / 1e5
  x <- floor(log(u) / log(1 - p))
  expect_equal(sapply(0:5, \(k) mean(x == k)), dgeom(0:5, p), tolerance = 1e-3)
})

test_that("Fermat's values are the probabilities of the first six on each throw", {
  expect_equal(dgeom(0:3, 1 / 6), c(1 / 6, 5 / 36, 25 / 216, 125 / 1296))
})
