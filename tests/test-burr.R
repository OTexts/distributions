# Results in burr.qmd which are not in the data file

sf <- \(x, a, g, s) (1 + (x / s)^g)^(-a)
gini <- function(quantile) {
  # Half the mean absolute difference, divided by the mean
  quad(\(u) (2 * u - 1) * quantile(u), 0, 1) / quad(quantile, 0, 1)
}

test_that("the mixture of Weibull distributions is correct", {
  x <- c(0.3, 1, 4)
  a <- 1.7
  g <- 2.5
  s <- 1.4
  # The average survival function, and the Gamma distribution of B among survivors
  for (z in x) {
    joint <- \(b) exp(-b * (z / s)^g) * dgamma(b, a, 1)
    expect_equal(quad(joint, 0, Inf), sf(z, a, g, s), tolerance = 1e-6)
    b <- c(0.2, 1, 3)
    expect_equal(joint(b) / sf(z, a, g, s), dgamma(b, a, 1 + (z / s)^g))
  }
  # The hazard is the mean of B among survivors times the common hazard
  X <- dist_burr(a, g, scale = s)
  hazard <- dens1(X, x) / (1 - cdf1(X, x))
  expect_equal(hazard, a / (1 + (x / s)^g) * g / s * (x / s)^(g - 1))
})

test_that("the tails are power functions", {
  a <- 0.7
  g <- 3.2
  s <- 1.4
  expect_equal(sf(1e4, a, g, s) / (1e4 / s)^(-a * g), 1, tolerance = 1e-6)
  x <- 1e-3
  expect_equal(cdf1(dist_burr(a, g, scale = s), x) / (a * (x / s)^g), 1, tolerance = 1e-5)
  # A Dagum distribution with the same shapes
  Y <- 1 / dist_burr(a, g, rate = s)
  expect_equal((1 - cdf1(Y, 1e3)) / (a * (1e3 / s)^-g), 1, tolerance = 1e-5)
  expect_equal(cdf1(Y, 1e-4) / (1e-4 / s)^(a * g), 1, tolerance = 1e-5)
})

test_that("the hazard has the shape described", {
  hazard <- \(x, a, g) a * g * x^(g - 1) / (1 + x^g)
  x <- seq(0.01, 10, by = 0.01)
  for (a in c(0.5, 4)) {
    for (g in c(0.6, 1)) {
      expect_true(all(diff(hazard(x, a, g)) < 0))
    }
    for (g in c(1.3, 4)) {
      peak <- optimise(\(x) hazard(x, a, g), c(0, 5), maximum = TRUE, tol = 1e-9)$maximum
      expect_equal(peak, (g - 1)^(1 / g), tolerance = 1e-5)
    }
  }
  expect_lt(hazard(1e6, 4, 3), 1e-4)
  # The peak in the alt text
  expect_equal(hazard(1.5^(1 / 2.5), 2, 2.5), 2.55, tolerance = 0.002)
})

test_that("the Gini coefficients are correct", {
  burr <- \(a, g) {
    1 - exp(lgamma(a) + lgamma(2 * a - 1 / g) - lgamma(a - 1 / g) - lgamma(2 * a))
  }
  dagum <- \(a, g) {
    exp(lgamma(a) + lgamma(2 * a + 1 / g) - lgamma(2 * a) - lgamma(a + 1 / g)) - 1
  }
  for (p in list(c(1.7, 3), c(0.7, 5.5), c(1, 4))) {
    a <- p[1]
    g <- p[2]
    expect_equal(gini(\(u) ((1 - u)^(-1 / a) - 1)^(1 / g)), burr(a, g), tolerance = 1e-5)
    expect_equal(gini(\(u) (u^(-1 / a) - 1)^(-1 / g)), dagum(a, g), tolerance = 1e-5)
  }
  expect_equal(c(burr(1, 4), dagum(1, 4)), c(1, 1) / 4)
  # With shape 1, the Pareto value
  expect_equal(burr(2.3, 1), 2.3 / 3.6)
  # Decreases when either shape increases
  shapes <- expand.grid(a = seq(0.3, 8, by = 0.1), g = seq(0.4, 12, by = 0.1))
  ok <- shapes$a * shapes$g > 1.001
  expect_true(all(with(
    shapes[ok, ],
    burr(a + 0.1, g) < burr(a, g) & burr(a, g + 0.1) < burr(a, g)
  )))
})

test_that("the Log-logistic formulas are correct", {
  g <- 4.6
  s <- 1.8
  x <- c(0.4, 1.8, 6)
  p <- c(0.1, 0.5, 0.95)
  X <- dist_burr(1, g, scale = s)
  expect_equal(dens1(X, x), (g / s) * (x / s)^(g - 1) / (1 + (x / s)^g)^2)
  expect_equal(cdf1(X, x), 1 / (1 + (x / s)^-g))
  expect_equal(quantiles(X, p), s * (p / (1 - p))^(1 / g))
  expect_equal(mean(X), pi * s / g / sin(pi / g))
  expect_equal(median(X), s)
  mode <- optimise(\(x) dens1(X, x), c(0, 5), maximum = TRUE, tol = 1e-9)$maximum
  expect_equal(mode, s * ((g - 1) / (g + 1))^(1 / g), tolerance = 1e-5)
  for (r in c(0.7, 2)) {
    expect_equal(
      expectation(X, \(x) x^r),
      s^r * (pi * r / g) / sin(pi * r / g),
      tolerance = 1e-5
    )
  }
  # The odds, and the reciprocal
  expect_equal((1 - cdf1(X, x)) / cdf1(X, x), (x / s)^-g)
  expect_equal(1 - cdf1(X, 1 / x), cdf1(dist_burr(1, g, scale = 1 / s), x))
})

test_that("the Dagum formulas are correct", {
  a <- 1.6
  g <- 4.6
  s <- 1.8
  y <- c(0.4, 1.8, 6)
  p <- c(0.1, 0.5, 0.95)
  Y <- 1 / dist_burr(a, g, rate = s)
  expect_equal(
    dens1(Y, y),
    a * g / s * (y / s)^(a * g - 1) / (1 + (y / s)^g)^(a + 1)
  )
  expect_equal(dens1(Y, y), actuar::dinvburr(y, a, g, scale = s))
  expect_equal(cdf1(Y, y), (1 + (y / s)^-g)^-a)
  expect_equal(quantiles(Y, p), s * (p^(-1 / a) - 1)^(-1 / g))
  mode <- optimise(\(y) dens1(Y, y), c(0, 5), maximum = TRUE, tol = 1e-9)$maximum
  expect_equal(mode, s * ((a * g - 1) / (g + 1))^(1 / g), tolerance = 1e-5)
  for (r in c(-3, 1, 2)) {
    value <- quad(\(u) quantiles(Y, u)^r, 0, 1)
    expect_equal(
      value,
      s^r * gamma(a + r / g) * gamma(1 - r / g) / gamma(a),
      tolerance = 1e-4
    )
  }
  # (Y / s)^g is Beta prime (a, 1)
  expect_equal(cdf1(Y, s * y^(1 / g)), pbeta(y / (1 + y), a, 1))
})

test_that("the estimator and posterior for the first shape are correct", {
  x <- c(0.2, 0.9, 1.5, 5)
  log_lik <- \(a) sum(density(dist_burr(a, 2.5, scale = 2), x, log = TRUE)[[1]])
  best <- optimise(log_lik, c(0.01, 20), maximum = TRUE, tol = 1e-9)$maximum
  total <- sum(log(1 + (x / 2)^2.5))
  expect_equal(best, 4 / total, tolerance = 1e-5)
  shapes <- c(0.5, 1, 2)
  joint <- exp(sapply(shapes, log_lik)) * dgamma(shapes, 1.5, 0.8)
  posterior <- dgamma(shapes, 1.5 + 4, 0.8 + total)
  expect_equal(joint / joint[1], posterior / posterior[1])
})

test_that("the mean and variance fail for large shapes", {
  # The fault described in the notes. If this fails, delete the note
  expect_equal(mean(dist_burr(165, 3)), 165 * beta(165 - 1 / 3, 4 / 3))
  expect_true(is.nan(suppressWarnings(mean(dist_burr(175, 3)))))
  expect_true(is.nan(suppressWarnings(variance(dist_burr(175, 3)))))
  expect_error(skewness(dist_burr(3, 3)), "no applicable method")
})

test_that("the Generalised Beta density of the second kind includes both distributions", {
  gb2 <- \(x, a, b, g, s) {
    g / (s * beta(a, b)) * (x / s)^(a * g - 1) / (1 + (x / s)^g)^(a + b)
  }
  a <- 1.6
  g <- 4.6
  s <- 1.8
  x <- c(0.4, 1.8, 6)
  expect_equal(gb2(x, 1, a, g, s), dens1(dist_burr(a, g, scale = s), x))
  expect_equal(gb2(x, a, 1, g, s), dens1(1 / dist_burr(a, g, rate = s), x))
  expect_equal(quad(\(x) gb2(x, 1.3, 2.1, g, s), 0, Inf), 1, tolerance = 1e-6)
  # The power of x in each tail
  slope <- \(x) log(gb2(2 * x, 1.3, 2.1, g, s) / gb2(x, 1.3, 2.1, g, s)) / log(2)
  expect_equal(slope(1e-4), 1.3 * g - 1, tolerance = 1e-5)
  expect_equal(slope(1e4), -2.1 * g - 1, tolerance = 1e-5)
})
