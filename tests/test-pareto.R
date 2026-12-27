# Results in pareto.qmd which are not in the data file

test_that("a very heavy tail is handled correctly", {
  # A shape below 1 makes the integrals in test-facts.R diverge
  x <- c(0.1, 2, 50)
  X <- dist_pareto(0.6, 2)
  expect_equal(cdf1(X, x), 1 - (1 + x / 2)^(-0.6))
  expect_equal(mean(dist_pareto(c(0.6, 1), 2)), c(Inf, Inf))
  expect_equal(variance(dist_pareto(c(1.4, 2), 2)), c(Inf, Inf))
  expect_true(is.nan(suppressWarnings(variance(X))))
  # Integrate over u = log(1 + x / 2), which is Exponential(0.6)
  moment <- quad(\(u) (2 * expm1(u))^0.3 * 0.6 * exp(-0.6 * u), 0, 100)
  expect_equal(moment, 2^0.3 * gamma(0.3) * gamma(1.3) / gamma(0.6), tolerance = 1e-6)
})

test_that("the mean and variance fail for large shapes", {
  # The fault described in the notes. If this fails, delete the note
  expect_equal(mean(dist_pareto(170, 1)), 1 / 169)
  expect_equal(mean(dist_pareto(172, 1)), 0)
  expect_true(is.nan(suppressWarnings(mean(dist_pareto(175, 1)))))
})

test_that("the alternative parameters are correct", {
  X <- dist_pareto(3.4, 0.6)
  xi <- 1 / 3.4
  psi <- 0.6 * xi
  expect_equal(mean(X), psi / (1 - xi))
  expect_equal(variance(X), psi^2 / ((1 - xi)^2 * (1 - 2 * xi)))
  m <- mean(X)
  expect_equal(m * (3.4 - 1), 0.6)
  expect_equal(variance(X), 3.4 * m^2 / (3.4 - 2))
})

test_that("the type I formulas are correct", {
  a <- 3.4
  m <- 1.7
  X <- dist_pareto(a, m)
  Y <- X + m
  y <- c(1.7, 2, 6)
  p <- c(0.1, 0.5, 0.99)
  expect_equal(dens1(Y, y), a * m^a / y^(a + 1))
  expect_equal(cdf1(Y, y), 1 - (m / y)^a)
  expect_equal(quantiles(Y, p), m * (1 - p)^(-1 / a))
  expect_equal(mean(Y), a * m / (a - 1))
  expect_equal(quantiles(Y, 0.5), 2^(1 / a) * m)
  expect_equal(expectation(X, \(x) (x + m)^2.5), a * m^2.5 / (a - 2.5), tolerance = 1e-6)
  expect_equal(dens1(Y, y) / (1 - cdf1(Y, y)), a / y)
  # Above a threshold, the shape is the same
  expect_equal(
    (1 - cdf1(Y, 4:6)) / (1 - cdf1(Y, 3)),
    1 - cdf1(dist_pareto(a, 3) + 3, 4:6)
  )
  # The largest share of a proportion 0.2
  share <- \(a, p) {
    quad(\(u) (1 - u)^(-1 / a), 1 - p, 1) / quad(\(u) (1 - u)^(-1 / a), 0, 1)
  }
  expect_equal(share(3, 0.2), 0.2^(1 - 1 / 3), tolerance = 1e-6)
  expect_equal(0.2^(1 - 1 / (log(5) / log(4))), 0.8)
  expect_equal(round(log(5) / log(4), 2), 1.16)
})

test_that("the Gini coefficients are correct", {
  # 1 - integral(S^2) / mean, for a positive variable
  gini <- \(S, mean) 1 - quad(\(x) S(x)^2, 0, Inf) / mean
  a <- 2.3
  expect_equal(gini(\(x) (1 + x / 2)^(-a), 2 / (a - 1)), a / (2 * a - 1))
  type1 <- \(y) ifelse(y < 2, 1, (2 / y)^a)
  value <- 1 - (2 + quad(\(y) type1(y)^2, 2, Inf)) / (2 * a / (a - 1))
  expect_equal(value, 1 / (2 * a - 1))
  expect_equal(gini(\(x) exp(-x), 1), 1 / 2)
})

test_that("the remaining lifetime, largest value and tail are correct", {
  X <- dist_pareto(2.6, 1.5)
  x <- c(0.5, 2, 10)
  remaining <- dist_pareto(2.6, 1.5 + 4)
  expect_equal((1 - cdf1(X, 4 + x)) / (1 - cdf1(X, 4)), 1 - cdf1(remaining, x))
  expect_equal(mean(remaining), 5.5 / 1.6)
  # n^(1/2) is large when the shape is 2
  n <- 1e10
  largest <- exp(n * log1p(-(1 + x * n^(1 / 2))^-2))
  expect_equal(largest, exp(-x^-2), tolerance = 1e-4)
  expect_equal((1 + 1e6)^-2.6 / 1e6^-2.6, 1, tolerance = 1e-5)
})

test_that("the standard errors are correct", {
  a <- 2.7
  sigma <- 1.4
  X <- dist_pareto(a, sigma)
  score <- list(
    \(x) 1 / a - log1p(x / sigma),
    \(x) -1 / sigma + (a + 1) * x / (sigma * (sigma + x))
  )
  log_f <- \(par) density(dist_pareto(par[1], par[2]), 2.2, log = TRUE)[[1]]
  for (i in 1:2) {
    h <- replace(numeric(2), i, 1e-5)
    slope <- (log_f(c(a, sigma) + h) - log_f(c(a, sigma) - h)) / 2e-5
    expect_equal(score[[i]](2.2), slope, tolerance = 1e-6)
  }
  information <- outer(
    1:2,
    1:2,
    Vectorize(\(i, j) {
      expectation(X, \(x) score[[i]](x) * score[[j]](x))
    })
  )
  expect_equal(
    sqrt(diag(solve(information))),
    c(a * (a + 1), sigma * (a + 1) * sqrt((a + 2) / a)),
    tolerance = 1e-5
  )
  expect_equal(1 / sqrt(information[1, 1]), a, tolerance = 1e-5)
})

test_that("the estimators are correct", {
  x <- c(0.2, 0.5, 0.7, 1.1, 14)
  n <- length(x)
  log_lik <- \(a, sigma) sum(density(dist_pareto(a, sigma), x, log = TRUE)[[1]])
  best <- optimise(\(a) log_lik(a, 2), c(0.01, 20), maximum = TRUE, tol = 1e-9)$maximum
  expect_equal(best, n / sum(log(1 + x / 2)), tolerance = 1e-5)

  # The largest likelihood along each scale has a maximum if the variation is large,
  # and increases towards the Exponential likelihood in this example where it is small
  profile <- \(x, sigma) {
    a <- length(x) / sum(log1p(x / sigma))
    sum(density(dist_pareto(a, sigma), x, log = TRUE)[[1]])
  }
  cv <- \(x) sqrt(mean((x - mean(x))^2)) / mean(x)
  sigmas <- 10^seq(-2, 4, by = 0.25)
  expect_gt(cv(x), 1)
  expect_lt(which.max(sapply(sigmas, profile, x = x)), length(sigmas))
  even <- c(1, 1.5, 2, 2.2)
  expect_lt(cv(even), 1)
  values <- sapply(sigmas, profile, x = even)
  expect_true(all(diff(values) > 0))
  expect_equal(max(values), sum(dexp(even, 1 / mean(even), log = TRUE)), tolerance = 1e-3)

  # The moment estimators give back the parameters
  X <- dist_pareto(3.4, 0.6)
  expect_equal(sqrt(variance(X)) / mean(X), sqrt(3.4 / 1.4))
  shape <- 2 * variance(X) / (variance(X) - mean(X)^2)
  expect_equal(c(shape, (shape - 1) * mean(X)), c(3.4, 0.6))
})

test_that("the type I estimators, interval and posterior are correct", {
  a <- 1.3
  n <- 6
  # The sum of log(y / m) is Gamma(n, a), and the estimate is n divided by the sum
  expect_equal(cdf1(dist_pareto(a, 2) + 2, 2 * exp(1:3)), pexp(1:3, a))
  limits <- qchisq(c(0.025, 0.975), 2 * n) / (2 * n) # multiples of the estimate
  expect_equal(diff(pgamma(rev(n * limits / a), n, a)), -0.95)
  # The smallest of n
  expect_equal(1 - (2 / 3:5)^(a * n), cdf1(dist_pareto(n * a, 2) + 2, 3:5))

  x <- c(0.2, 0.9, 5)
  shapes <- c(0.5, 1, 2)
  log_lik <- sapply(shapes, \(a) sum(density(dist_pareto(a, 2), x, log = TRUE)[[1]]))
  joint <- exp(log_lik) * dgamma(shapes, 1.5, 0.8)
  posterior <- dgamma(shapes, 1.5 + 3, 0.8 + sum(log(1 + x / 2)))
  expect_equal(joint / joint[1], posterior / posterior[1])
})
