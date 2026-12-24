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
