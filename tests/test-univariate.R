# Definitions, examples and descriptions of figures in univariate.qmd

gamma <- dist_gamma(shape = 3, rate = 1)

# The rth derivative at `at`, from values on a circle in the complex plane
derivative <- function(f, r, at = 0, radius = 0.1) {
  z <- radius * exp(2i * pi * (0:63) / 64)
  factorial(r) * mean(f(at + z) / z^r)
}

test_that("the interquartile range of a Normal is 1.349 standard deviations", {
  expect_equal(round(diff(quantiles(dist_normal(5, 2), c(0.25, 0.75))) / 2, 3), 1.349)
})

test_that("highest density regions have the highest density and smallest size", {
  region <- unname(unlist(hdr(gamma, 90))[1:2])
  between <- quantiles(gamma, c(0.05, 0.95))
  # hdr() is approximate
  expect_equal(diff(cdf1(gamma, region)), 0.9, tolerance = 5e-3)
  expect_equal(diff(dens1(gamma, region)), 0, tolerance = 1e-3)
  expect_lt(diff(region), diff(between))
  # Shifted towards the mode at 2
  expect_true(all(region < between))
})

test_that("the median is at most one standard deviation from the mean", {
  dists <- c(
    dist_exponential(1),
    dist_bernoulli(c(0.01, 0.5, 0.51, 0.99)),
    dist_lognormal(0, c(0.5, 2)),
    dist_gamma(0.05, 1)
  )
  gap <- abs(mean(dists) - as.numeric(unlist(quantile(dists, 0.5))))
  expect_true(all(gap <= sqrt(variance(dists)) + 1e-12))
})

test_that("Poisson distributions with an integer mean have two modes", {
  for (lambda in c(1, 4)) {
    f <- dens1(dist_poisson(lambda), 0:20)
    expect_equal(which(f > max(f) - 1e-12) - 1, c(lambda - 1, lambda))
  }
})

test_that("the central moments follow from the moments about zero", {
  raw <- c(1, purrr::map_dbl(1:6, \(r) expectation(gamma, \(x) x^r)))
  for (r in 2:6) {
    expect_equal(
      sum(choose(r, 0:r) * (-3)^(r - 0:r) * raw[0:r + 1]),
      expectation(gamma, \(x) (x - 3)^r),
      tolerance = 1e-5
    )
  }
})

test_that("the examples of skewness and kurtosis are correct", {
  x <- c(-4, 1, 5)
  p <- c(1 / 3, 1 / 2, 1 / 6)
  expect_equal(sum(p), 1)
  expect_equal(sum(p * (x - sum(p * x))^3), 0)
  expect_equal(kurtosis(dist_bernoulli(0.5)), -2)
  expect_equal(round(skewness(gamma), 2), 1.15)
  expect_equal(
    kurtosis(c(dist_uniform(0, 1), dist_normal(0, 1), dist_laplace(0, 1))),
    c(-1.2, 0, 3)
  )
})

test_that("the contributions to the kurtosis are as stated", {
  # E[|Z|^r] over values between `from` and `to` standard deviations from the mean
  part <- \(f, r, from, to = Inf) 2 * quad(\(z) z^r * f(z), from, to)
  laplace <- \(z) exp(-sqrt(2) * abs(z)) / sqrt(2)
  expect_equal(round(part(dnorm, 4, 2) / 3, 2), 0.55)
  expect_equal(round(part(laplace, 4, 2) / 6, 2), 0.84)
  expect_lt(part(dnorm, 4, 0, 1) / 3, 0.04)
  expect_lt(part(laplace, 4, 0, 1) / 6, 0.04)
  # Var(Z^2) - 2 is the excess kurtosis
  for (f in c(dnorm, laplace)) {
    expect_equal(part(f, 2, 0), 1, tolerance = 1e-6)
  }
  expect_equal(2 * quad(\(z) (z^2 - 1)^2 * laplace(z), 0, Inf) - 2, 3, tolerance = 1e-6)
})

test_that("moments and cumulants are derivatives of the generating functions", {
  mgf <- \(t) (1 - t)^-3
  cf <- \(t) mgf(1i * t)
  moments <- c(3, 12, 60, 360)
  cumulants <- 3 * factorial(0:3)
  for (r in 1:4) {
    expect_equal(expectation(gamma, \(x) x^r), moments[r], tolerance = 1e-6)
    expect_equal(derivative(mgf, r), moments[r] + 0i)
    expect_equal(derivative(\(t) log(mgf(t)), r), cumulants[r] + 0i)
    expect_equal(derivative(cf, r), 1i^r * moments[r])
    expect_equal(derivative(\(t) log(cf(t)), r), 1i^r * cumulants[r])
  }
  # The first four cumulants in terms of central moments
  central <- purrr::map_dbl(2:4, \(r) expectation(gamma, \(x) (x - 3)^r))
  expect_equal(
    c(central[1:2], central[3] - 3 * central[1]^2),
    cumulants[2:4],
    tolerance = 1e-6
  )
})

test_that("cumulants come from the characteristic function if the mgf is infinite", {
  # Student's t with 5 df has a finite variance of 5/3, but no mgf
  cf <- \(t) exp(-sqrt(5) * abs(t)) * (1 + sqrt(5) * abs(t) + 5 * t^2 / 3)
  h <- 1e-3
  second <- (log(cf(h)) - 2 * log(cf(0)) + log(cf(-h))) / h^2
  expect_equal(second, -variance(dist_student_t(5)), tolerance = 1e-2)
})

test_that("derivatives of the pgf give the probabilities and factorial moments", {
  dist <- dist_binomial(6, 0.3)
  pgf <- \(s) (0.7 + 0.3 * s)^6
  for (r in 1:4) {
    expect_equal(derivative(pgf, r) / factorial(r), dens1(dist, r) + 0i)
    expect_equal(
      derivative(pgf, r, at = 1),
      expectation(dist, \(x) choose(x, r) * factorial(r)) + 0i
    )
  }
})

test_that("another distribution has the same moments as the Lognormal", {
  # E[X^r sin(2 pi log X)] = 0, so multiplying the density by
  # 1 + sin(2 pi log x) / 2 leaves the moments unchanged
  for (r in 0:4) {
    difference <- quad(\(z) exp(r * z) * sin(2 * pi * z) * dnorm(z), r - 10, r + 10)
    expect_equal(difference / exp(r^2 / 2), 0, tolerance = 1e-6)
  }
})

test_that("the survival and hazard functions are related as stated", {
  hazard <- \(x) dens1(gamma, x) / (1 - cdf1(gamma, x))
  expect_equal(exp(-quad(hazard, 0, 4)), 1 - cdf1(gamma, 4))
  expect_equal(quad(\(x) 1 - cdf1(gamma, x), 0, 60), 3)
  geometric <- dist_geometric(0.3)
  f <- dens1(geometric, 0:10)
  expect_equal(f / (1 - cdf1(geometric, 0:10) + f), rep(0.3, 11))
})

test_that("the tails are as described in the figure", {
  above <- \(dist, x) 1 - cdf1(dist, x)
  expect_lt(above(dist_normal(0, 1), 5), 1e-6)
  expect_equal(-log(1e-6), 14, tolerance = 0.02)
  lognormal <- above(dist_lognormal(0, 1), 30)
  t <- above(dist_student_t(2), 30)
  expect_gt(lognormal, 1e-4)
  expect_gt(t, lognormal)
})

test_that("properties change as in the table when a variable is shifted and scaled", {
  z <- gamma
  x <- 2 + 1.5 * z
  points <- c(3, 5, 9)
  expect_equal(dens1(x, points), dens1(z, (points - 2) / 1.5) / 1.5)
  expect_equal(cdf1(x, points), cdf1(z, (points - 2) / 1.5))
  p <- c(0.1, 0.5, 0.9)
  expect_equal(quantiles(x, p), 2 + 1.5 * quantiles(z, p))
  # Expectations over the density of X itself
  e <- \(g) quad(\(u) g(u) * dgamma((u - 2) / 1.5, 3) / 1.5, 2, 80)
  mu <- e(identity)
  central <- purrr::map_dbl(2:4, \(r) e(\(u) (u - mu)^r))
  expect_equal(mu, 2 + 1.5 * 3)
  expect_equal(central[1], 1.5^2 * 3)
  expect_equal(central[2] / central[1]^1.5, 2 / sqrt(3))
  expect_equal(central[3] / central[1]^2 - 3, 2)
  expect_equal(central[2], 1.5^3 * 6)
  expect_equal(e(\(u) exp(0.2 * u)), exp(0.4) * (1 - 0.3)^-3)
  cf <- complex(real = e(\(u) cos(0.2 * u)), imaginary = e(\(u) sin(0.2 * u)))
  expect_equal(cf, exp(0.4i) * (1 - 0.3i)^-3)
  entropy <- \(d, to) quad(\(u) ifelse(d(u) > 0, -d(u) * log(d(u)), 0), to[1], to[2])
  expect_equal(
    entropy(\(u) dgamma((u - 2) / 1.5, 3) / 1.5, c(2, 80)),
    entropy(\(u) dgamma(u, 3), c(0, 52)) + log(1.5)
  )
})

test_that("Chebyshev's inequality holds, and the limit can be reached", {
  k <- c(1.5, 2, 3)
  expect_equal(round(2 * pnorm(-2), 3), 0.046)
  expect_true(all(2 * pnorm(-k) < 1 / k^2))
  # Values -k, 0 and k, with mean 0 and variance 1
  outer <- 1 / k^2
  expect_equal(outer * k^2, rep(1, 3))
})

test_that("the Vysochanskij-Petunin inequality holds, and the limit can be reached", {
  limit <- \(k) 4 / (9 * k^2)
  expect_equal(round(limit(2:3), 3), c(0.111, 0.049))
  k <- c(sqrt(8 / 3), 2, 3, 5)
  dists <- c(
    gamma,
    dist_exponential(1),
    dist_uniform(0, 1),
    dist_laplace(0, 1),
    dist_student_t(3)
  )
  for (i in seq_along(dists)) {
    mu <- mean(dists[i])
    sigma <- sqrt(variance(dists[i]))
    outside <- cdf1(dists[i], mu - k * sigma) + 1 - cdf1(dists[i], mu + k * sigma)
    expect_true(all(outside <= limit(k)))
  }
  # Uniform on (-3k/2, 3k/2) with probability 4 / (3k^2), and otherwise 0. This is the
  # limit of continuous distributions with a peak at 0
  p <- 4 / (3 * k^2)
  expect_equal(p * (3 * k)^2 / 12, rep(1, 4))
  expect_equal(p * (1 - 2 * k / (3 * k)), limit(k))
})

test_that("the mean absolute deviation is as stated", {
  mad <- \(f, mu, from, to) {
    quad(\(x) (mu - x) * f(x), from, mu) + quad(\(x) (x - mu) * f(x), mu, to)
  }
  expect_equal(mad(dnorm, 0, -Inf, Inf), sqrt(2 / pi), tolerance = 1e-6)
  expect_equal(round(sqrt(2 / pi), 3), 0.798)
  expect_lt(mad(\(x) dgamma(x, 3), 3, 0, Inf), sqrt(3))
  # Equal to the standard deviation for two equally likely values
  expect_equal(mean(abs(c(-1, 1))), sqrt(variance(2 * dist_bernoulli(0.5) - 1)))
})

test_that("the approximations for functions of a variable are correct", {
  # log(X) for X ~ Gamma(50, 5), with exact mean and variance
  mu <- 10
  v <- 2
  expect_equal(log(mu) - v / (2 * mu^2), digamma(50) - log(5), tolerance = 1e-4)
  expect_equal(v / mu^2, trigamma(50), tolerance = 0.02)
})

test_that("the mean and median minimise the expected distances", {
  minimise <- \(g) {
    optimise(\(c) quad(\(x) g(x - c) * dgamma(x, 3), 0, Inf), c(1, 5), tol = 1e-7)$minimum
  }
  expect_equal(minimise(\(d) d^2), 3, tolerance = 1e-4)
  expect_equal(minimise(abs), qgamma(0.5, 3), tolerance = 1e-3)
})

test_that("a Weibull with shape 3.5 is an exception to the order of the averages", {
  k <- 3.5
  m <- base::gamma(1 + 1:3 / k)
  skewness <- (m[3] - 3 * m[1] * m[2] + 2 * m[1]^3) / (m[2] - m[1]^2)^1.5
  middle <- log(2)^(1 / k)
  expect_gt(skewness, 0)
  expect_lt(skewness, 0.05)
  expect_lt(m[1], middle)
  expect_lt(middle, ((k - 1) / k)^(1 / k))
})
