# Results in gamma.qmd which are not in the data file

for_each_gamma <- function(test) {
  for (p in entries$gamma$tests) {
    X <- dist_gamma(p$shape, p$rate)
    test(X, p$shape, p$rate, paste0("gamma(", toString(p), ")"))
  }
}

test_that("moments involving log(X) are correct", {
  for_each_gamma(\(X, shape, rate, label) {
    m <- digamma(shape) - log(rate)
    expect_equal(expectation(X, log), m, tolerance = 1e-5, label = label)
    v <- expectation(X, \(x) (log(x) - m)^2)
    expect_equal(v, trigamma(shape), tolerance = 1e-5, label = label)
    covariance <- expectation(X, \(x) (x - shape / rate) * (log(x) - m))
    expect_equal(covariance, 1 / rate, tolerance = 1e-5, label = label)
  })
})

test_that("the Fisher information and its inverse are correct", {
  for_each_gamma(\(X, shape, rate, label) {
    score <- list(
      \(x) log(x) + log(rate) - digamma(shape),
      \(x) shape / rate - x
    )
    integrated <- outer(
      1:2,
      1:2,
      Vectorize(\(i, j) {
        expectation(X, \(x) score[[i]](x) * score[[j]](x))
      })
    )
    information <- matrix(
      c(trigamma(shape), -1 / rate, -1 / rate, shape / rate^2),
      nrow = 2
    )
    expect_equal(information, integrated, tolerance = 1e-5, label = label)
    variances <- c(shape, rate^2 * trigamma(shape)) / (shape * trigamma(shape) - 1)
    expect_equal(variances, diag(solve(information)), label = label)
  })
})

test_that("the approximations are as accurate as stated", {
  error <- \(shape) shape * (1 - 1 / (9 * shape))^3 / qgamma(0.5, shape) - 1
  expect_equal(round(100 * error(1), 1), 1.3)
  expect_lt(max(abs(error(seq(2, 100, by = 0.1)))), 0.005)

  shape <- 10^seq(-3, 3, by = 0.01)
  d <- log(shape) - digamma(shape)
  thom <- (1 + sqrt(1 + 4 * d / 3)) / (4 * d)
  expect_lt(max(abs(thom / shape - 1)[shape >= 1]), 0.01)
})

test_that("the approximations are poor for small shapes, as stated", {
  median_error <- \(shape) shape * (1 - 1 / (9 * shape))^3 / qgamma(0.5, shape) - 1
  expect_lt(median_error(0.11), -1)
  expect_gt(median_error(0.112), -1)
  expect_gt(abs(median_error(0.1)), 0.15)

  shape <- c(0.5, 0.2, 0.1, 0.05, 0.01)
  d <- log(shape) - digamma(shape)
  thom <- (1 + sqrt(1 + 4 * d / 3)) / (4 * d) / shape - 1
  expect_equal(round(100 * thom[1]), 4)
  expect_true(all(diff(thom) > 0))
})

test_that("a multiple of a Gamma variable is Chi-squared", {
  for_each_gamma(\(X, shape, rate, label) {
    x <- c(0.5, 1, 4)
    expect_equal(
      cdf(X, x / (2 * rate))[[1]],
      pchisq(x, 2 * shape),
      label = label
    )
  })
})

test_that("the hazard changes in the direction stated, towards the rate", {
  hazard <- \(x, shape) dgamma(x, shape, 2) / pgamma(x, shape, 2, lower.tail = FALSE)
  x <- seq(0.1, 10, by = 0.1)
  expect_true(all(diff(hazard(x, 0.5)) < 0))
  expect_equal(hazard(x, 1), rep(2, length(x)))
  expect_true(all(diff(hazard(x, 3)) > 0))
  expect_equal(hazard(300, c(0.5, 3)), c(2, 2), tolerance = 0.01)
})

test_that("moment estimators lose most accuracy when the shape is small", {
  shape <- 10^seq(-2, 2, by = 0.1)
  ml <- shape / (shape * trigamma(shape) - 1)
  efficiency <- ml / (2 * shape * (shape + 1))
  expect_true(all(efficiency < 1))
  expect_true(all(diff(efficiency) > 0))
})

test_that("the numerical limits are as stated", {
  expect_true(is.finite(gamma(171)))
  expect_true(is.infinite(suppressWarnings(gamma(172))))
  expect_equal(density(dist_gamma(1e6, 1), 1e6)[[1]], dnorm(0) / 1e3, tolerance = 1e-5)
  expect_equal(density(dist_gamma(1000, 1), 3000)[[1]], 0)
  expect_true(is.finite(density(dist_gamma(1000, 1), 3000, log = TRUE)[[1]]))
  # Values below about 2.5e-324 are rounded to 0; log F(x) is accurate for small x
  p <- exp(-0.001 * 1075 * log(2) - lgamma(1.001))
  expect_gt(p, 0.45)
  expect_lt(p, 0.5)
  withr::with_seed(1, expect_equal(mean(rgamma(1e4, 0.001) == 0), p, tolerance = 0.05))
})
