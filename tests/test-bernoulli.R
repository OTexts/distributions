# Results in bernoulli.qmd which are not in the data file

p <- c(0.05, 0.3, 0.5, 0.85)

test_that("the conversions from odds and log odds are correct", {
  odds <- p / (1 - p)
  eta <- log(odds)
  expect_equal(odds / (1 + odds), p)
  expect_equal(1 / (1 + exp(-eta)), p)
  expect_equal(odds / (1 + odds)^2, p * (1 - p))
  expect_equal(exp(eta) / (1 + exp(eta))^2, p * (1 - p))
  # An unobserved Logistic or Normal variable above zero
  expect_equal(1 - plogis(0, location = eta), p)
  expect_equal(1 - pnorm(0, mean = qnorm(p)), p)
})

test_that("the log probability has the exponential family form", {
  for (x in 0:1) {
    log_f <- unlist(density(dist_bernoulli(p), x, log = TRUE))
    expect_equal(x * log(p / (1 - p)) + log(1 - p), log_f)
  }
})

test_that("the variance, entropy and kurtosis have the stated extremes", {
  p <- seq(0.01, 0.99, by = 0.01)
  facts <- distribution_data()$bernoulli$facts
  value <- \(fact) evaluate(facts[[fact]]$r, prob = p)
  half <- which.min(abs(p - 0.5))
  expect_equal(which.max(value("variance")), half)
  expect_equal(max(value("variance")), 1 / 4)
  expect_equal(which.max(value("entropy")), half)
  expect_equal(max(value("entropy")), log(2))
  expect_equal(which.min(value("kurtosis")), half)
  expect_equal(min(value("kurtosis")), -2)
  # A Beta distribution with the same mean has a smaller variance
  expect_true(all(
    variance(dist_beta(0.01 * p, 0.01 * (1 - p))) < value("variance")
  ))
})

test_that("a Rademacher variable has mean 0 and variance 1", {
  X <- 2 * dist_bernoulli(0.5) - 1
  expect_equal(c(mean(X), variance(X)), c(0, 1))
})

test_that("the Fisher information is correct", {
  # Variance of the derivative of the log probability
  score <- cbind(-1 / (1 - p), 1 / p)
  expect_equal((1 - p) * score[, 1]^2 + p * score[, 2]^2, 1 / (p * (1 - p)))
})

test_that("pairwise independence does not imply independence", {
  x <- expand.grid(a = 0:1, b = 0:1)
  x$c <- (x$a + x$b) %% 2
  for (pair in list(c("a", "b"), c("a", "c"), c("b", "c"))) {
    expect_true(all(table(x[pair]) / 4 == 1 / 4))
  }
  expect_equal(mean(x$a * x$b * x$c), 0) # not 1/8
})
