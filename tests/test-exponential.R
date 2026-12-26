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
