# Results in beta.qmd which are not in the data file

test_that("results involving logarithms are correct", {
  for (p in entries$beta$tests) {
    a <- p$shape1
    b <- p$shape2
    X <- dist_beta(a, b)
    logit <- expectation(X, qlogis)
    expect_equal(expectation(X, log), digamma(a) - digamma(a + b), tolerance = 1e-4)
    expect_equal(logit, digamma(a) - digamma(b), tolerance = 1e-4)
    expect_equal(
      expectation(X, \(x) (qlogis(x) - logit)^2),
      trigamma(a) + trigamma(b),
      tolerance = 1e-4
    )
    # The information matrix is the covariance matrix of log(X) and log(1 - X)
    expect_equal(
      expectation(X, \(x) log(x) * log1p(-x)) -
        expectation(X, log) * expectation(X, \(x) log1p(-x)),
      -trigamma(a + b),
      tolerance = 1e-4
    )
  }
})

test_that("the approximate median is as accurate as stated", {
  shapes <- expand.grid(a = seq(1, 30, by = 0.25), b = seq(1, 30, by = 0.25))
  error <- with(shapes, (a - 1 / 3) / (a + b - 2 / 3) / qbeta(0.5, a, b) - 1)
  expect_lt(max(abs(error)), 0.04)
  expect_lt(max(abs(error[shapes$a >= 2 & shapes$b >= 2])), 0.01)
  # The order of the averages
  ordered <- subset(shapes, a > 1 & a < b)
  with(ordered, {
    median <- qbeta(0.5, a, b)
    expect_true(all((a - 1) / (a + b - 2) < median & median < a / (a + b)))
  })
})

test_that("parameterisations and special cases are correct", {
  # Mean and standard deviation
  kappa <- 0.3 * 0.7 / 0.1^2 - 1
  X <- dist_beta(0.3 * kappa, 0.7 * kappa)
  expect_equal(c(mean(X), variance(X)), c(0.3, 0.1^2))
  # Mode and precision
  shapes <- 1 + c(0.2, 0.8) * (9 - 2)
  expect_equal(sum(shapes), 9)
  expect_equal((shapes[1] - 1) / 7, 0.2)
  expect_equal(shapes[1] / 9, (1 + 0.2 * 7) / 9)

  x <- c(0.1, 0.4, 0.9)
  expect_equal(cdf1(dist_beta(0.5, 0.5), x), 2 / pi * asin(sqrt(x)))
  expect_equal(dens1(dist_beta(0.5, 0.5), x), 1 / (pi * sqrt(x * (1 - x))))
  expect_equal(cdf1(dist_beta(2.5, 1), x), x^2.5)
  # PERT, with limits 2 and 10 and mode 5
  shapes <- 1 + 4 * c(5 - 2, 10 - 5) / 8
  expect_equal(2 + 8 * shapes[1] / sum(shapes), (2 + 4 * 5 + 10) / 6)
  # Product of Beta(2, 3) and Beta(5, 1.5)
  product <- sapply(x, \(z) {
    quad(\(y) pbeta(pmin(z / y, 1), 2, 3) * dbeta(y, 5, 1.5), 0, 1)
  })
  expect_equal(product, pbeta(x, 2, 4.5), tolerance = 1e-6)
})
