# Formulas and claims in transformed.qmd. Those about distributional describe
# version 0.9.0.9000: if one of them fails, the package has changed, so check the
# section "How results are calculated"

mean_of <- function(dist, g) quad(\(p) g(quantile(dist, p)[[1]]), 0, 1, tol = 1e-6)

test_that("cdf, density and quantiles of monotonic functions are correct", {
  X <- dist_gamma(3, 1)
  p <- c(0.1, 0.5, 0.8)
  y <- c(0.3, 0.7, 1.5)
  # Increasing
  expect_equal(cdf1(sqrt(X), y), pgamma(y^2, 3))
  expect_equal(dens1(sqrt(X), y), dgamma(y^2, 3) * 2 * y)
  expect_equal(quantile(sqrt(X), p)[[1]], sqrt(qgamma(p, 3)))
  # Decreasing
  expect_equal(cdf1(1 / X, y), 1 - pgamma(1 / y, 3))
  expect_equal(dens1(1 / X, y), dgamma(1 / y, 3) / y^2)
  expect_equal(quantile(1 / X, p)[[1]], 1 / qgamma(1 - p, 3))
  expect_equal(cdf1(sqrt(X), -1), 0)
})

test_that("the mode, HDR and entropy change as described", {
  mode <- optimize(\(y) dlnorm(y, 0.5, 0.8), c(0, 5), maximum = TRUE, tol = 1e-9)
  expect_equal(mode$maximum, exp(0.5 - 0.8^2), tolerance = 1e-6)
  # Transformed ends of the Normal HDR do not have the same Lognormal density
  ends <- exp(0.5 + c(-1, 1) * qnorm(0.95) * 0.8)
  expect_gt(abs(diff(dlnorm(ends, 0.5, 0.8))), 0.1)
  entropy <- quad(\(y) -dlnorm(y, 0.5, 0.8) * dlnorm(y, 0.5, 0.8, log = TRUE), 0, Inf)
  expect_equal(entropy, log(0.8 * sqrt(2 * pi * exp(1))) + 0.5)
})

test_that("densities of the absolute value and square are correct", {
  absolute <- \(y) dnorm(y, 1) + dnorm(-y, 1)
  square <- \(y) (dnorm(sqrt(y), 1) + dnorm(-sqrt(y), 1)) / (2 * sqrt(y))
  expect_equal(quad(absolute, 0, 1.3), pnorm(1.3, 1) - pnorm(-1.3, 1))
  expect_equal(quad(square, 0, 1.3), pnorm(sqrt(1.3), 1) - pnorm(-sqrt(1.3), 1))
  expect_equal(dnorm(sqrt(1:3)) / sqrt(1:3), dchisq(1:3, 1))
  # The shapes described in the alt text of the figure
  y <- seq(0, 4, 0.01)
  expect_true(all(diff(absolute(y)) < 0))
  expect_lt(dnorm(-2, 1), 0.005)
})

test_that("functions of discrete variables are correct", {
  X <- dist_poisson(4)
  expect_equal(cdf1(-X, -3), ppois(2, 4, lower.tail = FALSE))
  expect_equal(dens1(abs(X - 3), 0:4), dpois(3:7, 4) + c(0, dpois(2:0, 4), 0))
  expect_equal(cdf1(abs(X - 3), 1), sum(dpois(2:4, 4)))
  expect_equal(diff(pexp(0:5, 0.3)), dgeom(0:4, 1 - exp(-0.3)))
})

test_that("products and ratios are correct", {
  X <- dist_gamma(3, 1)
  Y <- dist_gamma(2, 1)
  product <- \(v) quad(\(y) dgamma(v / y, 3) * dgamma(y, 2) / y, 0, Inf)
  ratio <- \(w) quad(\(y) y * dgamma(w * y, 3) * dgamma(y, 2), 0, Inf)
  expect_equal(product(2), dens1(log(X) + log(Y), log(2)) / 2, tolerance = 1e-4)
  expect_equal(ratio(2), dbeta(2 / 3, 3, 2) / 9)
  # The example
  expect_equal(cdf1(log(X) - log(Y), 0), pbeta(0.5, 3, 2), tolerance = 1e-5)
  # The ratio has mean E(X) E(1/Y) = 3, which is more than E(X) / E(Y)
  expect_equal(
    quad(Vectorize(\(p) qbeta(p, 3, 2) / qbeta(1 - p, 2, 3)), 0, 1),
    3,
    tolerance = 1e-3
  )
  expect_equal(mean_of(Y, \(y) 1 / y), 1, tolerance = 1e-5)
})

test_that("operators return the distributions described", {
  X <- dist_normal(1, 0.5)
  expect_true(all(
    vapply(list(X + 1, 1 - X, 2 * X, X / 2, X + X, X - X), family, "") == "normal"
  ))
  expect_equal(variance(X - X), 0.5)
  expect_equal(family(exp(X)), "lognormal")
  for (f in c(log, log2, log10)) {
    expect_equal(family(f(exp(X))), "normal")
  }
  expect_equal(family(sqrt(dist_sample(list(1:4)))), "sample")
  expect_equal(family(2^X), "transformed")
  expect_equal(cdf1(2^X, 3), plnorm(3, log(2), 0.5 * log(2)))
  expect_equal(cdf1(2 * dist_gamma(3, 1), 3), pgamma(3, 3, 0.5))

  # Products of functions of the same variable
  G <- dist_gamma(3, 1)
  expect_error(G * G, "not supported")
  expect_error(X * X, "not supported")
  expect_equal(mean(sqrt(G) * sqrt(G)), 3, tolerance = 1e-6)
  expect_equal(mean((2 * G) * (3 * G)), 6 * 12, tolerance = 1e-6)
  expect_equal(family(sqrt(G) + sqrt(G)), "convolved")
})

test_that("functions without an inverse are accepted", {
  X <- dist_normal(0, 1)
  G <- dist_gamma(3, 1)
  for (f in c(abs, round, floor)) {
    expect_error(dens1(f(G), 1), "not yet supported")
    expect_error(cdf1(f(G), 1), "not yet supported")
  }
  expect_true(suppressWarnings(is.na(cdf(abs(X), 1))))
  # A wrong inverse
  expect_equal(cdf1(dist_transformed(G, sqrt, \(y) y), 1), pgamma(1, 3))
  # The example with an inverse
  logit <- dist_transformed(dist_beta(2, 3), qlogis, plogis)
  expect_equal(median(logit), qlogis(qbeta(0.5, 2, 3)))
  expect_equal(dens1(logit, 0), dbeta(0.5, 2, 3) / 4)
})

test_that("methods for transformed distributions are as described", {
  Z <- dist_normal(0, 1)
  expect_warning(quantile(Z^2, 0.5), "non-monotonic")
  expect_warning(cdf(Z^2, 1), "non-monotonic")
  expect_no_warning(half <- dens1(Z^2, 1))
  expect_equal(half, dchisq(1, 1) / 2)
  expect_error(skewness(sqrt(dist_gamma(3, 1))))
  expect_error(kurtosis(sqrt(dist_gamma(3, 1))))
  expect_equal(formals(utils::getS3method("hdr", "distribution"))$n, 512)

  # Whether g is monotonic is only checked at 21 quantiles, up to 21/22
  expect_warning(cdf(dist_normal(1.4, 1)^2, 1), "non-monotonic")
  expect_no_warning(wrong <- cdf(dist_normal(2, 1)^2, 1))
  expect_equal(wrong, pnorm(1, 2))
  expect_gt(wrong, pnorm(1, 2) - pnorm(-1, 2))
  expect_equal(round(100 * pnorm(0, 2), 1), 2.3)

  # The same for a discrete variable: X = 0 is missed, as P(X = 0) < 1/22
  P <- dist_poisson(4)
  expect_equal(dens1((P - 1)^2, 1), dpois(2, 4))
  expect_equal(dens1((P - 3)^2, 1), dpois(2, 4) + dpois(4, 4))
  expect_warning(quantile((P - 3)^2, 0.5), "non-monotonic")

  # Truncation
  half <- dist_truncated(Z, lower = 0)
  expect_equal(cdf1(half^2, 1:3), pchisq(1:3, 1))
  expect_equal(dens1(half, 1:2), 2 * dnorm(1:2))
})

test_that("mean and variance of a transformed distribution are Taylor series", {
  taylor <- function(g, g1, g2, m, v) {
    c(g(m) + g2(m) * v / 2, g1(m)^2 * v + g2(m)^2 * v^2 / 2)
  }
  moments <- \(dist) c(mean(dist), variance(dist))
  expect_equal(
    moments(sqrt(dist_chisq(3))),
    taylor(sqrt, \(x) x^-0.5 / 2, \(x) -x^-1.5 / 4, 3, 6),
    tolerance = 1e-5
  )
  expect_equal(moments(log(dist_exponential(1))), c(-0.5, 1.5), tolerance = 1e-5)
  # Exact for linear functions, and quadratic functions of a Normal variable
  expect_equal(moments(2 * dist_gamma(3, 1) + 1), c(7, 12), tolerance = 1e-6)
  expect_equal(moments(dist_normal(1, 1)^2), c(2, 6), tolerance = 1e-5)
  expect_equal(mean(dist_gamma(3, 1)^2), 12, tolerance = 1e-6)
  # Exact values, and the integral used in the chapter
  expect_equal(mean_of(dist_chisq(3), sqrt), sqrt(8 / pi), tolerance = 1e-5)
  expect_equal(mean_of(dist_exponential(1), log), digamma(1), tolerance = 1e-5)
  expect_equal(mean_of(dist_gamma(3, 1), \(x) 1 / x), 1 / 2, tolerance = 1e-5)
  expect_equal(mean_of(dist_gamma(3, 1), \(x) 1 / x^2), 1 / 2, tolerance = 1e-5)
  expect_equal(mean_of(dist_normal(0, 1), abs), sqrt(2 / pi), tolerance = 1e-5)
  # Issue 180, and an infinite mean
  expect_gt(mean(abs(dist_normal(0, 1))), 1000)
  expect_true(is.finite(mean(exp(dist_exponential(1)))))
})

test_that("the formula for Box-Cox forecasts is the same approximation", {
  # Equation 5.3 of Hyndman and Athanasopoulos (2021)
  w <- 4
  v <- 0.5
  lambda <- 0.2
  y <- dist_transformed(
    dist_normal(w, sqrt(v)),
    \(w) (lambda * w + 1)^(1 / lambda),
    \(x) (x^lambda - 1) / lambda
  )
  u <- lambda * w + 1
  expect_equal(
    mean(y),
    u^(1 / lambda) * (1 + v * (1 - lambda) / (2 * u^2)),
    tolerance = 1e-5
  )
})

test_that("transformations in js/widgets.js have the correct Jacobians", {
  y <- c(0.4, 1, 1.7)
  expect_equal(dens1(sqrt(dist_gamma(3, 1)), y), dgamma(y^2, 3) * 2 * y)
  expect_equal(dens1(dist_gamma(3, 1)^2, y), dgamma(sqrt(y), 3) / (2 * sqrt(y)))
  expect_equal(dens1(log(dist_gamma(3, 1)), y), dgamma(exp(y), 3) * exp(y))
  expect_equal(dens1(1 / dist_gamma(3, 1), y), dgamma(1 / y, 3) / y^2)
})
