# Results in tweedie.qmd which are not in the data file

parts <- function(mean, dispersion, power) {
  list(
    lambda = mean^(2 - power) / (dispersion * (2 - power)),
    alpha = (2 - power) / (power - 1),
    beta = mean^(1 - power) / (dispersion * (power - 1))
  )
}

test_that("the alternative parameters are correct", {
  p <- parts(3.1, 0.8, 1.35)
  mean <- p$lambda * p$alpha / p$beta
  power <- (p$alpha + 2) / (p$alpha + 1)
  expect_equal(c(mean, power), c(3.1, 1.35))
  expect_equal(mean^(2 - power) / (p$lambda * (2 - power)), 0.8)
  # The variance of a random sum
  X <- dist_tweedie(3.1, 0.8, 1.35)
  expect_equal(variance(X), p$lambda * p$alpha * (p$alpha + 1) / p$beta^2)
  # The amounts in the figure
  expect_equal(unlist(parts(4, 2, 1.5)), c(lambda = 2, alpha = 1, beta = 0.5))
})

test_that("the parameters have the effects described", {
  zero <- \(mean, dispersion, power) cdf1(dist_tweedie(mean, dispersion, power), 0)
  expect_gt(zero(2, 1, 1.4), zero(3, 1, 1.4))
  expect_lt(zero(2, 1, 1.4), zero(2, 1.5, 1.4))
  upper <- \(dispersion) quantiles(dist_tweedie(2, dispersion, 1.4), 0.99)
  expect_lt(upper(1), upper(1.5))

  # The start of the density
  start <- \(power) dens1(dist_tweedie(4, 2, power), 1e-12)
  expect_lt(start(1.4), 1e-3)
  p <- parts(4, 2, 1.5)
  expect_equal(start(1.5), p$lambda * p$beta * exp(-p$lambda), tolerance = 1e-6)
  expect_gt(start(1.6), 100)

  # Peaks close to multiples of the dispersion
  x <- seq(0.01, 7, by = 0.01)
  f <- dens1(dist_tweedie(4, 2, 1.05), x)
  peaks <- x[which(diff(sign(diff(f))) < 0) + 1]
  expect_equal(peaks, 2 * 1:3, tolerance = 0.05)
})

test_that("density() at zero gives the probability", {
  # As the chapter says. If distributional changes, so must the example
  X <- dist_tweedie(4, 2, 1.5)
  expect_equal(dens1(X, 0), cdf1(X, 0))
  expect_equal(cdf1(X, 0), exp(-2))
  expect_equal(
    log_likelihood(X, list(c(0, 0, 3))),
    2 * log(cdf1(X, 0)) + log(dens1(X, 3))
  )
})

test_that("the distribution is an exponential family", {
  X <- \(mean) dist_tweedie(mean, 0.8, 1.35)
  natural <- \(mean) mean^(1 - 1.35) / (0.8 * (1 - 1.35))
  # The log of the ratio of two densities is linear in x, including at zero
  x <- c(0, 0.5, 2, 6)
  ratio <- log(dens1(X(3), x) / dens1(X(2), x))
  expect_equal(ratio - ratio[1], (natural(3) - natural(2)) * x)
})

test_that("other powers have the variance given", {
  # Inverse Gaussian with mean m and shape 1 / phi, and phi times a Poisson variable
  m <- 1.7
  phi <- 0.4
  expect_equal(variance(dist_inverse_gaussian(m, 1 / phi)), phi * m^3)
  expect_equal(variance(phi * dist_poisson(m / phi)), phi * m)
  expect_equal(variance(dist_gamma(1 / phi, 1 / (phi * m))), phi * m^2)
  expect_equal(mean(dist_gamma(1 / phi, 1 / (phi * m))), m)
  # The skewness of a Gamma distribution is twice the coefficient of variation
  expect_equal(skewness(dist_gamma(2.3, 1)), 2 / sqrt(2.3))
})

test_that("the estimators are correct", {
  x <- c(0, 0, 0.4, 1.2, 3, 7.5)
  for (par in list(c(1, 1.3), c(2.5, 1.7))) {
    log_lik <- \(mean) log_likelihood(dist_tweedie(mean, par[1], par[2]), list(x))
    best <- optimise(log_lik, c(0.1, 10), maximum = TRUE, tol = 1e-8)$maximum
    expect_equal(best, mean(x), tolerance = 1e-5)
  }
  # The moment estimators give back the parameters
  X <- dist_tweedie(3.1, 0.8, 1.35)
  lambda <- -log(cdf1(X, 0))
  power <- 2 - mean(X)^2 / (lambda * variance(X))
  expect_equal(c(power, variance(X) / mean(X)^power), c(1.35, 0.8))
})

test_that("rounded data have a spurious maximum near a power of 1", {
  x <- withr::with_seed(1, generate(dist_tweedie(2, 1, 1.5), 100)[[1]])
  log_lik <- \(x, phi, p) log_likelihood(dist_tweedie(mean(x), phi, p), list(x))
  # Near a power of 1, choose the dispersion so that the mean amount is 0.1
  near_one <- \(x) {
    purrr::map_dbl(1 + 10^-(3:6), \(p) {
      log_lik(x, 0.1 / ((2 - p) * mean(x)^(p - 1)), p)
    })
  }
  finite <- \(x) {
    -optim(c(0, 0), \(par) -log_lik(x, exp(par[1]), 1 + plogis(par[2])))$value
  }
  rounded <- round(x, 1)
  expect_true(all(diff(near_one(rounded)) > 0))
  expect_gt(near_one(rounded)[4], finite(rounded))
  expect_lt(max(near_one(x)), finite(x))
})

test_that("a power of 1.5 gives a noncentral Chi-squared distribution", {
  mean <- 2.6
  dispersion <- 1.3
  x <- c(0, 0.5, 2, 9)
  expect_equal(
    cdf1(dist_tweedie(mean, dispersion, 1.5), x),
    pchisq(4 * x / (dispersion * sqrt(mean)), 0, ncp = 4 * sqrt(mean) / dispersion),
    tolerance = 1e-8
  )
  # The density for x > 0, with a Bessel function
  p <- parts(mean, dispersion, 1.5)
  y <- x[-1]
  z <- 2 * sqrt(p$lambda * p$beta * y)
  expect_equal(
    dens1(dist_tweedie(mean, dispersion, 1.5), y),
    exp(-p$lambda - p$beta * y) * sqrt(p$lambda * p$beta / y) * besselI(z, 1)
  )
})

test_that("zeros in a likelihood need care for inflated distributions", {
  # The probability of zero is correct only if the base density is 0 there
  expect_equal(dens1(dist_inflated(dist_gamma(2, 1), 0.3), 0), 0.3)
  expect_gt(dens1(dist_inflated(dist_gamma(1, 1), 0.3), 0), 0.3)
})

test_that("only powers between 1 and 2 are allowed", {
  # If this fails, change the introduction
  for (power in c(0, 1, 2, 3)) {
    expect_error(dist_tweedie(4, 2, power), "interval (1, 2)", fixed = TRUE)
  }
})

test_that("hdr() can leave out zero", {
  # The fault described in the notes. If this fails, delete the note
  X <- dist_tweedie(1, 0.2, 1.1)
  expect_gt(cdf1(X, 0), 0.001)
  expect_gt(min(unlist(vctrs::field(hdr(X), "lower"))), 0.1)
})
