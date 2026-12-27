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

test_that("unequal probabilities make the tails no larger than the Binomial tails", {
  poisson_binomial <- \(probs) {
    Reduce(\(f, p) c(f, 0) * (1 - p) + c(0, f) * p, probs, 1)
  }
  set.seed(1)
  for (n in rep(c(2, 5, 12), 50)) {
    probs <- rbeta(n, 0.5, 0.5)
    np <- sum(probs)
    f <- poisson_binomial(probs)
    g <- dbinom(0:n, n, np / n)
    lower <- 0:n <= np - 1
    upper <- 0:n >= np + 1
    expect_true(all((cumsum(f) <= cumsum(g) + 1e-12)[lower]))
    expect_true(all((rev(cumsum(rev(f))) <= rev(cumsum(rev(g))) + 1e-12)[upper]))
  }
})

test_that("the Agresti-Coull interval has the Wilson centre, and good coverage", {
  z <- qnorm(0.975)
  for (n in c(50, 200)) {
    x <- 0:n
    # Add z^2 / 2 successes and z^2 / 2 failures
    size <- n + z^2
    p_new <- (x + z^2 / 2) / size
    expect_equal(p_new, (x / n + z^2 / (2 * n)) / (1 + z^2 / n))
    width <- z * sqrt(p_new * (1 - p_new) / size)
    p <- seq(0.02, 0.98, by = 0.002)
    coverage <- sapply(p, \(p) {
      sum(dbinom(x, n, p) * (p_new - width <= p & p <= p_new + width))
    })
    expect_gt(min(coverage), 0.93)
  }
})

test_that("the figure code finds one mode or two, as in the key facts", {
  modes <- \(size, prob) {
    mass <- dbinom(0:size, size, prob)
    which(dplyr::near(mass, max(mass))) - 1
  }
  expect_equal(modes(10, 0.3), 3)
  expect_equal(modes(9, 0.3), 2:3)
  expect_equal(modes(10, 0), 0)
  expect_equal(modes(10, 1), 10)
})

test_that("the arcsine transformation gives a nearly constant variance", {
  ratio <- \(n, p) {
    f <- dbinom(0:n, n, p)
    y <- asin(sqrt(0:n / n))
    4 * n * (sum(f * y^2) - sum(f * y)^2)
  }
  # The smallest and largest p with np(1 - p) >= 10, and some between
  for (n in c(40, 50, 100, 1000, 20000)) {
    smallest <- (1 - sqrt(1 - 40 / n)) / 2
    ratios <- sapply(seq(smallest, 1 - smallest, length.out = 21), \(p) ratio(n, p))
    expect_lt(max(abs(ratios - 1)), 0.05)
  }
})
