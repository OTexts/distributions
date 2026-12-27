# Results in lognormal.qmd which are not in the data file

for_each_lognormal <- function(test) {
  for (p in entries$lognormal$tests) {
    test(dist_lognormal(p$mu, p$sigma), p$mu, p$sigma, toString(p))
  }
}

test_that("the conversions between parameters are correct", {
  for_each_lognormal(\(X, mu, sigma, label) {
    M <- mean(X)
    s <- sqrt(variance(X))
    v <- log(1 + s^2 / M^2)
    expect_equal(c(log(M) - v / 2, v), c(mu, sigma^2), label = label)
    expect_equal(s / M, sqrt(exp(sigma^2) - 1), label = label)
    expect_equal(exp(expectation(X, log)), median(X), tolerance = 1e-5, label = label)
    log10X <- log10(X)
    expect_equal(mean(log10X) * log(10), mu, label = label)
    expect_equal(variance(log10X) * log(10)^2, sigma^2, label = label)
  })
  expect_equal(round(log(c(2, 10)), 3), c(0.693, 2.303))
})

test_that("probabilities about the mean and median are as stated", {
  for_each_lognormal(\(X, mu, sigma, label) {
    expect_equal(cdf1(X, mean(X)), pnorm(sigma / 2), label = label)
    expect_equal(mean(X) / median(X), exp(sigma^2 / 2), label = label)
    for (k in 1:2) {
      inside <- diff(cdf1(X, exp(mu + c(-k, k) * sigma)))
      expect_equal(round(inside, 2), c(0.68, 0.95)[k], label = label)
    }
  })
  expect_equal(round(pnorm(c(1, 2) / 2), 2), c(0.69, 0.84))
  expect_equal(round(exp(3^2 / 2)), 90)
  expect_equal(round(pnorm(-3 / 2), 2), 0.07)
})

test_that("the approximating distribution of the growth process is as stated", {
  moment <- \(g) quad(\(u) g(u) / 0.7, 0.7, 1.4)
  m <- moment(log)
  expect_equal(moment(identity), 1.05)
  expect_equal(round(exp(m), 2), 1.03)
  # The formulas used in js/widgets.js
  integral <- \(g) (g(1.4) - g(0.7)) / 0.7
  expect_equal(integral(\(u) u * log(u) - u), m)
  expect_equal(
    integral(\(u) u * (log(u)^2 - 2 * log(u) + 2)),
    moment(\(u) log(u)^2)
  )
})

test_that("another density has the same moments", {
  for_each_lognormal(\(X, mu, sigma, label) {
    wave <- \(y) sin(2 * pi * (y - mu) / sigma^2)
    for (r in 0:4) {
      # Relative to E[X^r], on the scale of log(x)
      centre <- mu + r * sigma^2
      difference <- quad(
        \(y) exp(r * (y - mu) - r^2 * sigma^2 / 2) * wave(y) * dnorm(y, mu, sigma),
        centre - 8 * sigma,
        centre + 8 * sigma,
        tol = 1e-7
      )
      expect_lt(abs(difference), 1e-6, label = label)
    }
  })
  other <- \(x) dlnorm(x) * (1 + 0.5 * sin(2 * pi * log(x)))
  x <- seq(0.05, 6, by = 0.001)
  peaks <- x[which(diff(sign(diff(other(x)))) == -2) + 1]
  expect_equal(round(peaks, 1), c(0.1, 0.2, 0.5, 1.2, 3))
  expect_equal(order(other(peaks), decreasing = TRUE), c(3, 2, 4, 1, 5))
})

test_that("the mgf and its series diverge for t > 0", {
  exponent <- \(z, t) t * exp(z) - z^2 / 2
  expect_gt(exponent(20, 1e-4), 1e4)
  r <- 50:100
  expect_true(all(diff(r^2 / 2 + r * log(0.001) - lfactorial(r)) > 0))
})

test_that("shares of the total are correct", {
  for_each_lognormal(\(X, mu, sigma, label) {
    k <- exp(mu + 0.4)
    z <- (log(k) - mu) / sigma
    above <- quad(\(y) exp(y) * dnorm(y, mu, sigma), log(k), mu + 12 * sigma)
    expect_equal(above / mean(X), pnorm(sigma - z), label = label)
    expect_equal(
      above / (1 - cdf1(X, k)),
      mean(X) * pnorm(sigma - z) / pnorm(-z),
      label = label
    )
    x <- quantiles(X, c(0.1, 0.5, 0.9))
    weighted <- dist_lognormal(mu + sigma^2, sigma)
    expect_equal(x * dens1(X, x) / mean(X), dens1(weighted, x), label = label)
  })
})

test_that("the natural parameters are correct", {
  for_each_lognormal(\(X, mu, sigma, label) {
    y <- mu + sigma * (-2:2)
    rest <- density(X, exp(y), log = TRUE)[[1]] -
      (mu / sigma^2 * y - y^2 / (2 * sigma^2)) +
      y
    expect_equal(rest, rep(rest[1], 5), label = label)
  })
})

test_that("the hazard rises to one peak then falls towards zero", {
  # The log hazard at exp(sigma * z), with a median of 1
  log_hazard <- \(z, sigma) {
    dnorm(z, log = TRUE) - pnorm(z, lower.tail = FALSE, log.p = TRUE) - sigma * z
  }
  z <- seq(-30, 60, by = 0.001)
  for (sigma in c(0.05, 0.25, 0.5, 1, 2, 5)) {
    h <- log_hazard(z, sigma)
    peak <- which.max(h)
    expect_true(all(diff(h)[seq_len(peak - 1)] > 0) && all(diff(h)[-seq_len(peak)] < 0))
  }
  expect_lt(log_hazard(-30, 1), -100)
  expect_lt(log_hazard(1e4, 1), -100)
})

test_that("the right tail is heavier than those of the Gamma and Weibull", {
  # Even a Weibull with a small shape, with all medians equal to 1
  log_tail <- plnorm(1e200, sdlog = 1, lower.tail = FALSE, log.p = TRUE)
  weibull <- pweibull(
    1e200,
    0.1,
    1 / qweibull(0.5, 0.1),
    lower.tail = FALSE,
    log.p = TRUE
  )
  gamma <- pgamma(1e200 * qgamma(0.5, 0.1), 0.1, lower.tail = FALSE, log.p = TRUE)
  expect_gt(log_tail, weibull)
  expect_gt(log_tail, gamma)
})

test_that("the relative efficiency of the sample mean is as stated", {
  ratio <- \(sigma) (exp(sigma^2) - 1) / (sigma^2 + sigma^4 / 2)
  expect_equal(round(ratio(c(0.5, 1, 2)), 2), c(1.01, 1.15, 4.47))
  # n times the variance of the sample mean, and of exp(ybar + s^2 / 2) from the
  # delta method, where Var(s^2) is about 2 sigma^4 / n
  for_each_lognormal(\(X, mu, sigma, label) {
    delta <- mean(X)^2 * (sigma^2 + (1 / 2)^2 * 2 * sigma^4)
    expect_equal(variance(X) / delta, ratio(sigma), label = label)
  })
})

test_that("the confidence interval for the mean has about the right coverage", {
  covers <- withr::with_seed(1, {
    replicate(4000, {
      y <- rnorm(30)
      margin <- qt(0.975, 29) * sqrt(var(y) / 30 + var(y)^2 / (2 * 29))
      abs(mean(y) + var(y) / 2 - 1 / 2) < margin
    })
  })
  expect_equal(mean(covers), 0.95, tolerance = 0.02)
})
