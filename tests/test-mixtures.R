# Results in mixtures.qmd

normal_mixture <- function(w, mu, sigma) {
  dist_mixture(dist_normal(mu[1], sigma[1]), dist_normal(mu[2], sigma[2]), weights = w)
}

# The modes of a mixture of two Normal distributions, which are between the means
mixture_modes <- function(w, mu, sigma, n = 20000) {
  x <- seq(mu[1], mu[2], length.out = n)
  x <- c(x[1] - 0.001, x, x[n] + 0.001)
  f <- w[1] * dnorm(x, mu[1], sigma[1]) + w[2] * dnorm(x, mu[2], sigma[2])
  x[which(diff(sign(diff(f))) < 0) + 1]
}

test_that("the properties of a mixture are found from those of the components", {
  w <- c(0.3, 0.7)
  components <- c(dist_normal(-1, 0.5), dist_gamma(9, 2))
  X <- dist_mixture(components[1], components[2], weights = w)
  x <- c(-1, 0.5, 4)
  expect_equal(dens1(X, x), w[1] * dnorm(x, -1, 0.5) + w[2] * dgamma(x, 9, 2))
  expect_equal(cdf1(X, x), w[1] * pnorm(x, -1, 0.5) + w[2] * pgamma(x, 9, 2))
  m <- sum(w * mean(components))
  v <- sum(w * variance(components)) + sum(w * (mean(components) - m)^2)
  expect_equal(mean(X), m)
  expect_equal(variance(X), v)
  expect_equal(expectation(X, identity), m, tolerance = 1e-6)
  expect_equal(expectation(X, \(x) (x - m)^2), v, tolerance = 1e-6)
  expect_equal(prod(w) * diff(mean(components))^2, sum(w * (mean(components) - m)^2))
  third <- expectation(components[1], \(x) x^3) *
    w[1] +
    expectation(components[2], \(x) x^3) * w[2]
  expect_equal(expectation(X, \(x) x^3), third, tolerance = 1e-6)
  # Missing from distributional
  expect_null(package_value(skewness, X))
  expect_null(package_value(kurtosis, X))
})

test_that("averages have a smaller variance than the mixture", {
  mu <- c(0, 3)
  sigma <- c(1, 2)
  w <- c(0.4, 0.6)
  for (rho in c(-1, 0, 0.5, 1)) {
    average <- sum(w^2 * sigma^2) + 2 * rho * prod(w * sigma)
    expect_lt(average, variance(normal_mixture(w, mu, sigma)))
  }
  Q <- dist_mixture(
    dist_normal(0, 1),
    dist_normal(3, 2),
    weights = w,
    type = "quantile"
  )
  p <- c(0.1, 0.5, 0.8)
  expect_equal(quantiles(Q, p), w[1] * qnorm(p) + w[2] * qnorm(p, 3, 2))
  expect_equal(mean(Q), sum(w * mu))
  expect_equal(variance(Q), sum(w * sigma)^2, tolerance = 1e-4)
})

test_that("a mixture of two Normal distributions has two modes when stated", {
  # Between means of 0 and d, with variances 1 and s, the turning points are where
  # this is equal to log(w[2] / w[1])
  ratio <- function(x, d, s) {
    log(x) +
      dnorm(x, log = TRUE) -
      log((d - x) / s) -
      dnorm(x, d, sqrt(s), log = TRUE)
  }
  # So there are two modes for some weights unless the function is increasing
  bimodal <- function(d, s) {
    x <- seq(0, d, length.out = 1e5)[-c(1, 1e5)]
    any(diff(ratio(x, d, s)) < -1e-13)
  }
  limit <- function(s) {
    sqrt((2 * (1 - s + s^2)^1.5 - (2 * s^3 - 3 * s^2 - 3 * s + 2)) / s)
  }
  expect_equal(limit(1), 2)
  for (s in c(0.04, 0.25, 1, 4, 9)) {
    expect_false(bimodal(limit(s) * 0.999, s))
    expect_true(bimodal(limit(s) * 1.001, s))
  }
  # For equal variances, as in the derivation
  d <- 3
  x <- c(0.2, 1, 2.5)
  expect_equal(ratio(x, d, 1), log(x / (d - x)) - d * x + d^2 / 2)
  h <- 1e-5
  slope <- (ratio(x + h, d, 1) - ratio(x - h, d, 1)) / (2 * h)
  expect_equal(slope, d * (1 / (x * (d - x)) - 1), tolerance = 1e-6)
  expect_length(mixture_modes(c(0.5, 0.5), c(0, 2.05), c(1, 1)), 2)
  expect_length(mixture_modes(c(0.999, 0.001), c(0, 2.05), c(1, 1)), 1)
})

test_that("two Normal distributions with the same mean have positive excess kurtosis", {
  for (sigma in c(0.2, 0.9, 1.1, 3)) {
    X <- normal_mixture(c(0.6, 0.4), c(0, 0), c(1, sigma))
    v <- expectation(X, \(x) x^2)
    expect_gt(expectation(X, \(x) x^4) / v^2, 3)
  }
})

test_that("the kurtosis of a scale mixture is correct", {
  # V is Inverse Gamma for a t distribution, and Exponential for a Laplace
  nu <- 9
  a <- nu / 2
  m <- a / (a - 1)
  v <- m^2 / (a - 2)
  expect_equal(3 * v / m^2, 6 / (nu - 4))
  expect_equal(3 * 1 / 1^2, kurtosis(dist_laplace(0, 1)))
})

test_that("the horseshoe density is correct", {
  exact <- function(x, tau) {
    z <- x^2 / (2 * tau^2)
    exp(z) * expint::expint_E1(z) / (tau * sqrt(2 * pi^3))
  }
  mixed <- function(x, tau) {
    sapply(x, \(x) quad(\(u) dnorm(x, 0, tau * tan(pi * u / 2)), 0, 1))
  }
  x <- c(0.1, 1, 5)
  for (tau in c(0.5, 1, 3)) {
    expect_equal(exact(x, tau), mixed(x, tau), tolerance = 1e-6)
  }
  # Infinite at zero, with tails in proportion to 1 / x^2, and below the Cauchy
  expect_gt(exact(1e-100, 1), 50)
  expect_equal(exact(30, 1) * 30^2, exact(25, 1) * 25^2, tolerance = 0.01)
  x <- seq(1, 5, by = 0.1)
  expect_true(all(exact(x, 1) < dcauchy(x)))
  # The shrinkage weight is Beta(1/2, 1/2)
  k <- c(0.1, 0.5, 0.8)
  expect_equal(2 * pcauchy(sqrt(1 / k - 1), lower.tail = FALSE), pbeta(k, 0.5, 0.5))
})

test_that("dist_horseshoe() is conditional on lambda", {
  x <- c(0, 0.5, 3)
  expect_equal(dens1(dist_horseshoe(2, 1.5), x), dnorm(x, 0, 3))
  x <- withr::with_seed(1, {
    lambda <- abs(generate(dist_cauchy(0, 1), 1e4)[[1]])
    unlist(generate(dist_horseshoe(lambda, tau = 1), 1))
  })
  inside <- quad(\(l) (2 * pnorm(1 / l) - 1) * 2 * dcauchy(l), 0, Inf)
  expect_length(x, 1e4)
  expect_equal(mean(abs(x) < 1), inside, tolerance = 0.03)
})

test_that("the likelihood of the geyser data is unbounded", {
  wait <- faithful$waiting
  log_lik <- function(sigma) {
    log_likelihood(normal_mixture(c(0.1, 0.9), c(80, 71), c(sigma, 14)), list(wait))
  }
  expect_gt(log_lik(1e-40), log_lik(1e-20))
  expect_gt(log_lik(1e-40), -1034)
})

test_that("the numerical problems are as described", {
  X <- dist_mixture(dist_poisson(2), dist_poisson(10), weights = c(0.5, 0.5))
  q <- quantiles(X, c(0.1, 0.5, 0.9))
  expect_false(any(q == round(q)))
  expect_lt(max(abs(q - round(q))), 2e-4)
  expect_true(all(cdf1(X, round(q)) >= c(0.1, 0.5, 0.9)))
  expect_true(all(cdf1(X, round(q) - 1) < c(0.1, 0.5, 0.9)))
  Y <- normal_mixture(c(0.6, 0.4), c(0, 3), c(1, 1))
  expect_equal(density(Y, 60, log = TRUE)[[1]], -Inf)
})

test_that("the JavaScript summary of a Normal mixture is correct", {
  skip_if(Sys.which("node") == "", "node is not installed")
  cases <- list(
    list(w = 0.6, mu = 3, sigma = 1),
    list(w = 0.5, mu = 0, sigma = 3),
    list(w = 0.9, mu = 2.5, sigma = 0.2),
    list(w = 0.2, mu = 5, sigma = 3),
    list(w = 1, mu = 3, sigma = 1),
    list(w = 0, mu = 3, sigma = 0.5)
  )
  script <- paste0(
    "import { normalMixtureSummary as f } from '",
    here::here("js/distributions.js"),
    "'; const cases = ",
    jsonlite::toJSON(cases, auto_unbox = TRUE),
    "; console.log(JSON.stringify(cases.map((p) => ({ ...f(p), f1: f(p).pdf(1) }))))"
  )
  output <- system2(
    "node",
    c("--input-type=module", "-"),
    input = script,
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  for (i in seq_along(cases)) {
    p <- cases[[i]]
    js <- output[[i]]
    w <- c(p$w, 1 - p$w)
    mu <- c(0, p$mu)
    sigma <- c(1, p$sigma)
    label <- toString(p)
    moment <- \(g) {
      sum(sapply(1:2, \(k) w[k] * quad(\(z) g(mu[k] + sigma[k] * z) * dnorm(z), -12, 12)))
    }
    m <- moment(identity)
    s <- sqrt(moment(\(x) (x - m)^2))
    expect_equal(js$mean, m, label = label)
    expect_equal(js$sd, s, label = label)
    expect_equal(js$skewness, moment(\(x) ((x - m) / s)^3), label = label)
    expect_equal(js$kurtosis, moment(\(x) ((x - m) / s)^4) - 3, label = label)
    expect_equal(js$f1, sum(w * dnorm(1, mu, sigma)), label = label)
    if (p$mu > 0) {
      expect_equal(js$modes, mixture_modes(w, mu, sigma), tolerance = 1e-3, label = label)
    } else {
      expect_equal(js$modes, 0, label = label)
    }
  }
})
