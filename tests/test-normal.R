# Results in normal.qmd which are not in the data file

test_that("the table of probabilities is correct", {
  inside <- \(z) round(pnorm(z) - pnorm(-z), 4)
  expect_equal(inside(1:3), c(0.6827, 0.9545, 0.9973))
  expect_equal(round(inside(c(1.645, 1.96, 2.576)), 2), c(0.9, 0.95, 0.99))
})

test_that("central moments and Stein's identity are correct", {
  for (p in entries$normal$tests) {
    X <- dist_normal(p$mu, p$sigma)
    for (r in c(2, 4, 6)) {
      moment <- expectation(X, \(x) (x - p$mu)^r)
      expect_equal(moment, prod(seq(r - 1, 1, by = -2)) * p$sigma^r, tolerance = 1e-5)
    }
    expect_equal(expectation(X, \(x) abs(x - p$mu)), p$sigma * sqrt(2 / pi))
    expect_equal(
      expectation(X, \(x) (x - p$mu) * sin(x)),
      p$sigma^2 * expectation(X, cos),
      tolerance = 1e-5
    )
  }
})

test_that("the approximations are as accurate as stated", {
  z <- c(3, 5)
  tail <- pnorm(z, lower.tail = FALSE)
  expect_equal(round(dnorm(z) / z / tail - 1, 2), c(0.09, 0.04))
  z <- seq(0.1, 20, by = 0.1)
  tail <- pnorm(z, lower.tail = FALSE)
  expect_true(all((1 / z - 1 / z^3) * dnorm(z) < tail & tail < dnorm(z) / z))

  z <- seq(-6, 6, by = 0.001)
  error <- \(n) max(abs(pgamma(n + z * sqrt(n), n) - pnorm(z)))
  expect_equal(round(c(error(10), error(20)), 3), c(0.042, 0.030))
  uniform_sum <- \(x, n) {
    k <- 0:floor(x)
    sum((-1)^k * choose(n, k) * (x - k)^n) / factorial(n)
  }
  z <- seq(-4, 0, by = 0.01) # the error is symmetric
  exact <- sapply(6 + z, uniform_sum, n = 12)
  expect_equal(round(max(abs(exact - pnorm(z))), 3), 0.002)
})

test_that("results for related distributions are correct", {
  half <- dist_truncated(dist_normal(0, 2), lower = 0)
  expect_equal(dens1(half, 1:3), 2 * dnorm(1:3 / 2) / 2)
  expect_equal(mean(half), 2 * sqrt(2 / pi))
  expect_equal(variance(half), 4 * (1 - 2 / pi))

  mu <- 0.7
  sigma <- 1.3
  folded <- quad(\(x) x * (dnorm(x, mu, sigma) + dnorm(x, -mu, sigma)), 0, Inf)
  expect_equal(
    folded,
    sigma * sqrt(2 / pi) * exp(-mu^2 / (2 * sigma^2)) + mu * (1 - 2 * pnorm(-mu / sigma))
  )
  z <- (c(-1, 2) - mu) / sigma
  expect_equal(
    quad(\(x) x * dnorm(x, mu, sigma), -1, 2) / diff(pnorm(z)),
    mu + sigma * (dnorm(z[1]) - dnorm(z[2])) / (pnorm(z[2]) - pnorm(z[1]))
  )
  rate <- 0.8
  modified <- \(x) {
    rate *
      exp(-rate * (x - mu) + rate^2 * sigma^2 / 2) *
      pnorm((x - mu) / sigma - rate * sigma)
  }
  for (x in c(-1, 0.5, 3)) {
    exact <- quad(\(e) dnorm(x - e, mu, sigma) * dexp(e, rate), 0, Inf)
    expect_equal(modified(x), exact)
  }
})

test_that("the Fisher information is correct", {
  X <- dist_normal(1, 2)
  expect_equal(expectation(X, \(x) ((x - 1) / 4)^2), 1 / 4, tolerance = 1e-5)
  expect_equal(expectation(X, \(x) ((x - 1)^2 / 8 - 1 / 2)^2), 2 / 4, tolerance = 1e-5)
})

test_that("the variances of the variants are correct", {
  mu <- 0.7
  sigma <- 1.3
  folded <- \(x) dnorm(x, mu, sigma) + dnorm(x, -mu, sigma)
  expect_equal(quad(\(x) x^2 * folded(x), 0, Inf), mu^2 + sigma^2)

  for (limits in list(c(-1, 2), c(1, Inf), c(-Inf, 0))) {
    z <- (limits - mu) / sigma
    p <- diff(pnorm(z))
    moment <- \(r) quad(\(x) x^r * dnorm(x, mu, sigma), limits[1], limits[2]) / p
    zphi <- ifelse(is.finite(z), z * dnorm(z), 0)
    delta <- -diff(dnorm(z)) / p
    expect_equal(moment(1), mu + sigma * delta)
    expect_equal(moment(2) - moment(1)^2, sigma^2 * (1 - diff(zphi) / p - delta^2))
  }

  # The exponentially modified Gaussian, with rate 0.8
  modified <- \(x) {
    0.8 *
      exp(-0.8 * (x - mu) + 0.8^2 * sigma^2 / 2) *
      pnorm((x - mu) / sigma - 0.8 * sigma)
  }
  moment <- \(r) quad(\(x) x^r * modified(x), -15, 40)
  expect_equal(moment(1), mu + 1 / 0.8)
  expect_equal(moment(2) - moment(1)^2, sigma^2 + 1 / 0.8^2)
})

test_that("the Box-Muller transform gives independent Normal variables", {
  # The joint characteristic function, integrated over the unit square
  joint <- \(s, t) {
    quad(
      \(u) sapply(u, \(u1) {
        r <- sqrt(-2 * log(u1))
        quad(\(u2) cos(r * (s * cospi(2 * u2) + t * sinpi(2 * u2))), 0, 1)
      }),
      0,
      1
    )
  }
  expect_equal(joint(0.7, 0), exp(-0.7^2 / 2), tolerance = 1e-6)
  expect_equal(joint(0.7, 1.1), exp(-(0.7^2 + 1.1^2) / 2), tolerance = 1e-6)
})

test_that("the error function gives the cdf", {
  erf <- \(z) 2 / sqrt(pi) * quad(\(t) exp(-t^2), 0, z)
  z <- c(-2, 0.5, 1.7)
  expect_equal(pnorm(z), (1 + sapply(z / sqrt(2), erf)) / 2)
})

test_that("the estimators and natural parameters are correct", {
  # E[S^2] = sigma^2, so the maximum likelihood estimator has mean (n - 1) sigma^2 / n
  n <- 6
  s2 <- \(v) 4 * v / (n - 1)
  expect_equal(quad(\(v) s2(v) * dchisq(v, n - 1), 0, Inf), 4)

  eta <- c(1.5 / 0.6^2, -1 / (2 * 0.6^2))
  expect_equal(-eta[1] / (2 * eta[2]), 1.5)
  expect_equal(1 / sqrt(-2 * eta[2]), 0.6)
  x <- -1:3
  expect_equal(
    log(dens1(dist_normal(1.5, 0.6), x)),
    eta[1] * x + eta[2] * x^2 - 1.5^2 / (2 * 0.6^2) - log(0.6 * sqrt(2 * pi))
  )

  # The posterior for a known variance is proportional to prior times likelihood
  y <- c(1.2, 0.4, 2.5)
  v <- 1 / (1 / 2 + 3 / 4) # prior N(1, 2) and sigma^2 = 4
  posterior <- dnorm(x, v * (1 / 2 + 3 * mean(y) / 4), sqrt(v), log = TRUE)
  target <- dnorm(x, 1, sqrt(2), log = TRUE) +
    sapply(x, \(m) sum(dnorm(y, m, 2, log = TRUE)))
  expect_equal(diff(posterior), diff(target))
})
