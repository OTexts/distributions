# Results in exponential.qmd which are not in the data file

test_that("results for several Exponential variables are correct", {
  # The largest of n variables has cdf F^n
  mean_largest <- \(n) quad(\(x) 1 - pexp(x, 2)^n, 0, Inf)
  expect_equal(mean_largest(5), sum(1 / 1:5) / 2)
  expect_equal((log(100) + 0.577) / sum(1 / 1:100), 1, tolerance = 0.002)

  # Sum of two with different rates
  exact <- sapply(1:3, \(x) quad(\(y) dexp(y, 0.5) * dexp(x - y, 2), 0, x))
  expect_equal(0.5 * 2 / (2 - 0.5) * (exp(-0.5 * 1:3) - exp(-2 * 1:3)), exact)

  # The probability that the first is the smaller
  smaller <- quad(\(x) dexp(x, 0.5) * pexp(x, 2, lower.tail = FALSE), 0, Inf)
  expect_equal(smaller, 0.5 / 2.5)
})

test_that("the mean of the estimated rate and the interval are correct", {
  n <- 6
  total <- dist_gamma(n, 2)
  expect_equal(expectation(total, \(t) n / t), n * 2 / (n - 1), tolerance = 1e-5)
  # The interval contains the rate if 2 * rate * t is between the two quantiles
  limits <- qchisq(c(0.025, 0.975), 2 * n) / (2 * 2)
  expect_equal(diff(cdf1(total, limits)), 0.95)
})

test_that("the hazard of a mixture of rates decreases", {
  hazard <- \(x) mean(dexp(x, c(0.5, 2))) / mean(pexp(x, c(0.5, 2), lower.tail = FALSE))
  expect_true(all(diff(sapply(0:5, hazard)) < 0))
})

test_that("the Geometric distribution has the lack of memory property", {
  # P(X >= x), counting failures
  at_least <- \(x) 1 - cdf1(dist_geometric(0.3), x - 1)
  expect_equal(at_least(2 + 0:4) / at_least(2), at_least(0:4))
})

test_that("results for the shifted distribution and censored lifetimes are correct", {
  x <- c(2.3, 3.1, 2.9, 5.4)
  log_lik <- \(mu, rate) sum(dexp(x - mu, rate, log = TRUE))
  rate <- 1 / (mean(x) - min(x))
  expect_gt(log_lik(min(x), rate), log_lik(min(x) - 0.01, rate))
  best <- optimise(\(r) log_lik(min(x), r), c(0.01, 10), maximum = TRUE, tol = 1e-8)
  expect_equal(best$maximum, rate, tolerance = 1e-5)
  expect_equal(1 - (1 - pexp(1:3, 2))^4, pexp(1:3, 4 * 2)) # the minimum less mu

  # The first two items failed, and the last two were still working
  censored <- \(r) {
    sum(dexp(x[1:2], r, log = TRUE), pexp(x[3:4], r, lower.tail = FALSE, log.p = TRUE))
  }
  best <- optimise(censored, c(0.01, 10), maximum = TRUE, tol = 1e-8)
  expect_equal(best$maximum, 2 / sum(x), tolerance = 1e-5)

  # Stopped at the second failure of three, the total time is the sum of the gaps
  # multiplied by the numbers still working, each of which is Exponential(rate)
  expect_equal(pexp(1:3 / 3, 3 * 2), pexp(1:3, 2))
  expect_equal(cdf1(dist_gamma(2, 2), 1:3), pchisq(2 * 2 * 1:3, 2 * 2))
})
