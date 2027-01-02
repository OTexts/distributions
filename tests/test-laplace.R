# Results in laplace.qmd which are not in the data file

test_that("the table of tail probabilities is correct", {
  k <- 1:5
  X <- dist_laplace(1.5, 0.6)
  sd <- sqrt(variance(X))
  expect_equal(cdf1(X, 1.5 - k * sd) + 1 - cdf1(X, 1.5 + k * sd), exp(-k * sqrt(2)))
  digits <- c(3, 3, 4, 4, 5)
  expect_equal(round(exp(-k * sqrt(2)), digits), c(0.243, 0.059, 0.0144, 0.0035, 0.00085))
  expect_equal(
    round(2 * pnorm(-k), c(3, 3, 4, 5, 7)),
    c(0.317, 0.046, 0.0027, 0.00006, 0.0000006)
  )
})

test_that("a scaled geometric sum converges to a Laplace distribution", {
  # Uniform(-1, 1) variables, with variance 1 / 3
  t <- c(0.4, 1.5, 3)
  p <- 1e-7
  phi <- sin(sqrt(p) * t) / (sqrt(p) * t)
  total <- p * phi / (1 - (1 - p) * phi)
  scale <- sqrt(1 / 3) / sqrt(2)
  expect_equal(total, 1 / (1 + scale^2 * t^2), tolerance = 1e-5)
})

test_that("the properties are correct", {
  X <- dist_laplace(-2, 1.7)
  expect_equal(quantiles(X, c(0.25, 0.75)), -2 + c(-1, 1) * 1.7 * log(2))
  expect_equal(expectation(X, \(x) abs(x + 2)), 1.7, tolerance = 1e-6)
  for (r in c(2, 4, 6)) {
    expect_equal(expectation(X, \(x) (x + 2)^r), factorial(r) * 1.7^r, tolerance = 1e-5)
  }
  # Lack of memory above mu
  expect_equal((1 - cdf1(X, 3 + 1.2)) / (1 - cdf1(X, 3)), exp(-1.2 / 1.7))
  # Infinitely divisible: the characteristic function of a difference of Gammas
  t <- 0.7
  n <- 5
  one <- exp(1i * -2 / n * t) * (1 - 1i * 1.7 * t)^(-1 / n) * (1 + 1i * 1.7 * t)^(-1 / n)
  expect_equal(one^n, exp(-2i * t) / (1 + 1.7^2 * t^2))
  # Larger entropy than others with the same mean absolute deviation, which is 1
  normal <- log(2 * pi * exp(1) * pi / 2) / 2 # standard deviation sqrt(pi / 2)
  uniform <- log(4) # on (-2, 2)
  expect_gt(1 + log(2), max(normal, uniform))
})

test_that("results for the asymmetric Laplace distribution are correct", {
  mu <- 1.5
  sigma <- 0.6
  for (tau in c(0.2, 0.5, 0.85)) {
    f <- \(x) {
      tau *
        (1 - tau) /
        sigma *
        ifelse(x <= mu, exp(-(1 - tau) * (mu - x) / sigma), exp(-tau * (x - mu) / sigma))
    }
    integral <- \(g) quad(\(x) g(x) * f(x), -Inf, mu) + quad(\(x) g(x) * f(x), mu, Inf)
    m <- mu + (1 - 2 * tau) * sigma / (tau * (1 - tau))
    v <- (1 - 2 * tau + 2 * tau^2) * sigma^2 / (tau^2 * (1 - tau)^2)
    expect_equal(integral(\(x) 1), 1)
    expect_equal(quad(f, -Inf, mu), tau)
    expect_equal(integral(\(x) x), m)
    expect_equal(integral(\(x) (x - m)^2), v, tolerance = 1e-6)

    # The scale used in the figure, for a variance of 1, and the height of the peak
    figure_sigma <- tau * (1 - tau) / sqrt(1 - 2 * tau + 2 * tau^2)
    expect_equal(v * (figure_sigma / sigma)^2, 1)
    expect_lt(tau * (1 - tau) / figure_sigma, 1)

    # The function in the chapter
    X <- dist_mixture(
      mu - dist_exponential((1 - tau) / sigma),
      mu + dist_exponential(tau / sigma),
      weights = c(tau, 1 - tau)
    )
    x <- c(-1, 1.2, 2, 5)
    expect_equal(dens1(X, x), f(x))
    expect_equal(c(mean(X), variance(X), cdf(X, mu)), c(m, v, tau))
    # Both sides include mu
    expect_equal(dens1(X, mu), 2 * f(mu))

    # The difference of two Exponential variables
    difference <- sapply(x - mu, \(z) {
      quad(\(y) dexp(z + y, tau / sigma) * dexp(y, (1 - tau) / sigma), max(0, -z), Inf)
    })
    expect_equal(difference, f(x))

    # The densities in the documentation of Stan and SciPy
    s <- 2 * sigma
    stan <- 2 *
      tau *
      (1 - tau) /
      s *
      exp(-2 / s * ((1 - tau) * (x < mu) * (mu - x) + tau * (x > mu) * (x - mu)))
    expect_equal(stan, f(x))
    kappa <- sqrt(tau / (1 - tau))
    s <- sigma / sqrt(tau * (1 - tau))
    z <- (x - mu) / s
    scipy <- ifelse(z >= 0, exp(-z * kappa), exp(z / kappa)) / (kappa + 1 / kappa) / s
    expect_equal(scipy, f(x))
  }
  x <- c(-1, 1.2, 2, 5)
  expect_equal(
    0.25 / sigma * exp(-abs(x - mu) / (2 * sigma)),
    dens1(dist_laplace(mu, 2 * sigma), x)
  )
})

test_that("the estimation results are correct", {
  x <- c(-1.2, 0.3, 0.5, 1.1, 1.4, 9, 2.2)
  log_lik <- \(par) sum(dens1(dist_laplace(par[1], exp(par[2])), x) |> log())
  mu <- median(x)
  sigma <- mean(abs(x - mu))
  best <- log_lik(c(mu, log(sigma)))
  grid <- expand.grid(mu = seq(-2, 10, by = 0.1), log_sigma = seq(-1, 3, by = 0.1))
  expect_gte(best, max(apply(grid, 1, log_lik)))

  # Fisher information, from the variances of the scores
  X <- dist_laplace(0, 1.7)
  score_mu <- \(x) sign(x) / 1.7
  score_sigma <- \(x) -1 / 1.7 + abs(x) / 1.7^2
  expect_equal(expectation(X, \(x) score_mu(x)^2), 1 / 1.7^2, tolerance = 1e-6)
  expect_equal(expectation(X, \(x) score_sigma(x)^2), 1 / 1.7^2, tolerance = 1e-6)
  expect_equal(expectation(X, \(x) score_mu(x) * score_sigma(x)), 0, tolerance = 1e-6)

  # Large-sample variances of the median and of s / sqrt(2), multiplied by n
  expect_equal(1 / (4 * dens1(X, 0)^2), 1.7^2)
  fourth <- expectation(X, \(x) x^4)
  v <- variance(X)
  expect_equal((fourth - v^2) / (4 * v) / 2, 1.25 * 1.7^2, tolerance = 1e-6)
})

test_that("the Bayesian results are correct", {
  x <- c(-1.2, 0.3, 0.5, 1.1)
  s <- c(0.5, 1, 3)
  inverse_gamma <- \(s, a, b) s^(-a - 1) * exp(-b / s)
  likelihood <- sapply(s, \(s) prod(dens1(dist_laplace(0.4, s), x)))
  ratio <- likelihood *
    inverse_gamma(s, 2, 3) /
    inverse_gamma(s, 6, 3 + sum(abs(x - 0.4)))
  expect_equal(ratio, rep(ratio[1], 3))

  # The lasso criterion is -2 * omega^2 times the log posterior density, plus a constant
  beta <- c(-0.5, 0.2, 1.3)
  z <- c(0.5, -1, 2, 0.1)
  posterior <- sapply(beta, \(b) {
    sum(dnorm(x, b * z, 0.8, log = TRUE)) + log(dens1(dist_laplace(0, 1.7), b))
  })
  criterion <- sapply(beta, \(b) sum((x - b * z)^2) + 2 * 0.8^2 / 1.7 * abs(b))
  expect_equal(diff(criterion), -2 * 0.8^2 * diff(posterior))
})

test_that("the notes are correct", {
  # The densities of a value released for two data sets differ by a factor of at most
  # exp(epsilon) when their statistics differ by 3
  epsilon <- 0.4
  x <- seq(-20, 20, by = 0.5)
  ratio <- dens1(dist_laplace(0, 3 / epsilon), x) / dens1(dist_laplace(3, 3 / epsilon), x)
  expect_equal(range(ratio), exp(c(-1, 1) * epsilon))
})

test_that("dependence has the effect described on the estimates for the gilgai data", {
  x <- diff(log(MASS::gilgais$c80))
  # The ratio of the standard error to its value for independent changes, from
  # the autocorrelations of the influence function
  ratio <- \(u, lags) {
    rho <- acf(u, lags, plot = FALSE)$acf[-1]
    sqrt(1 + 2 * sum((1 - seq_len(lags) / (lags + 1)) * rho))
  }
  for (lags in c(10, 15, 20)) {
    expect_equal(ratio(sign(x - median(x)), lags), 0.8, tolerance = 0.1)
    expect_equal(ratio(abs(x - median(x)), lags), 1.2, tolerance = 0.1)
  }
})
