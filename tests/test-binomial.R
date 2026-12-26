# Results in binomial.qmd which are not in the data file

test_that("the Normal approximation is as accurate as stated", {
  error <- \(npq) {
    largest <- sapply(seq(0.05, 0.95, by = 0.01), \(p) {
      n <- ceiling(npq / (p * (1 - p)))
      z <- (0:n + 0.5 - n * p) / sqrt(n * p * (1 - p))
      max(abs(pbinom(0:n, n, p) - pnorm(z)))
    })
    max(largest)
  }
  expect_equal(c(round(error(10), 2), round(error(30), 3)), c(0.02, 0.011))
})

test_that("results for unequal probabilities are correct", {
  probs <- c(0.1, 0.5, 0.9, 0.2)
  f <- 1
  for (p in probs) {
    f <- c(f, 0) * (1 - p) + c(0, f) * p
  }
  expect_equal(sum(0:4 * f), sum(probs))
  variance <- sum((0:4)^2 * f) - sum(0:4 * f)^2
  average <- mean(probs)
  expect_equal(variance, 4 * average * (1 - average) - sum((probs - average)^2))
})

test_that("the confidence intervals have the properties stated", {
  n <- 50
  x <- 0:n
  p_hat <- x / n
  z <- qnorm(0.975)
  se <- sqrt(p_hat * (1 - p_hat) / n)
  centre <- (p_hat + z^2 / (2 * n)) / (1 + z^2 / n)
  width <- z * sqrt(se^2 + z^2 / (4 * n^2)) / (1 + z^2 / n)
  wilson <- cbind(centre - width, centre + width)
  # Beta(0, b) and Beta(a, 0) aren't allowed, but stats::qbeta() gives the right limits
  exact <- cbind(qbeta(0.025, x, n - x + 1), qbeta(0.975, x + 1, n - x))
  for (i in c(1, 21, 51)) {
    expect_equal(exact[i, ], as.numeric(binom.test(x[i], n)$conf.int))
    test <- suppressWarnings(prop.test(x[i], n, correct = FALSE))
    expect_equal(wilson[i, ], as.numeric(test$conf.int))
  }
  p <- seq(0.02, 0.98, by = 0.002)
  coverage <- \(limits) {
    sapply(p, \(p) sum(dbinom(x, n, p) * (limits[, 1] <= p & p <= limits[, 2])))
  }
  expect_gte(min(coverage(exact)), 0.95)
  expect_equal(mean(coverage(wilson)), 0.95, tolerance = 0.005)
  expect_lt(mean(coverage(cbind(p_hat - z * se, p_hat + z * se))), 0.93)
})
