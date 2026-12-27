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

test_that("the Beta distribution is a conjugate prior for a probability", {
  p <- c(0.1, 0.4, 0.9)
  # Prior Beta(2, 3), with 7 successes and 3 failures
  posterior <- function(likelihood) {
    joint <- \(p) likelihood(p) * dbeta(p, 2, 3)
    joint(p) / quad(joint, 0, 1)
  }
  expected <- dens1(dist_beta(2 + 7, 3 + 3), p)
  expect_equal(posterior(\(p) p^7 * (1 - p)^3), expected)
  expect_equal(posterior(\(p) dbinom(7, 10, p)), expected)
  expect_equal(posterior(\(p) dnbinom(3, 7, p)), expected)
  # One geometric observation of 3 failures
  expect_equal(posterior(\(p) dgeom(3, p)), dens1(dist_beta(3, 6), p))
  # The posterior mean for the Uniform and Haldane priors
  mean_of <- function(prior) {
    f <- \(p) prior(p) * dbinom(7, 10, p)
    quad(\(p) p * f(p), 0, 1) / quad(f, 0, 1)
  }
  expect_equal(mean_of(\(p) 1), (7 + 1) / (7 + 3 + 2))
  expect_equal(mean_of(\(p) 1 / (p * (1 - p))), 7 / 10)
})

test_that("other claims about the shapes are correct", {
  # Mode and precision, using the density
  shapes <- 1 + c(0.2, 0.8) * (9 - 2)
  mode <- optimize(\(x) dbeta(x, shapes[1], shapes[2]), 0:1, maximum = TRUE)$maximum
  expect_equal(mode, 0.2, tolerance = 1e-3)
  expect_equal(variance(dist_beta(shapes[1], shapes[2])), prod(shapes) / (81 * 10))
  # The table of shapes, from the sign of the slope of the density
  x <- seq(0.001, 0.999, by = 0.001)
  slopes <- \(a, b) unique(sign(diff(dbeta(x, a, b))))
  expect_equal(slopes(2.5, 1.5), c(1, -1))
  expect_equal(slopes(0.5, 0.7), c(-1, 1))
  for (b in c(1, 1.5, 3)) {
    expect_equal(slopes(0.5, b), -1)
    expect_equal(slopes(b, 0.5), 1)
  }
  expect_equal(slopes(1, 2.5), -1)
  expect_equal(slopes(2.5, 1), 1)
  expect_equal(c(dbeta(0, 1, 2.5), dbeta(1, 2.5, 1)), c(2.5, 2.5))
  # Any continuous distribution at its kth smallest value: k = 2 and n = 5
  u <- c(0.1, 0.4, 0.9)
  expect_equal(1 - pbinom(1, 5, pexp(qexp(u))), pbeta(u, 2, 4))
})

test_that("the maximum likelihood estimate for a power function distribution is correct", {
  x <- c(0.4, 0.9, 0.75, 0.6)
  fit <- optimise(
    \(a) sum(dbeta(x, a, 1, log = TRUE)),
    c(0.01, 50),
    maximum = TRUE,
    tol = 1e-9
  )
  expect_equal(fit$maximum, -4 / sum(log(x)), tolerance = 1e-5)
})
