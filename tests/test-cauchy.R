# Results in cauchy.qmd which are not in the data file

test_that("statements about the density and tails are correct", {
  X <- dist_cauchy(1.5, 0.6)
  expect_equal(quantiles(X, c(0.25, 0.75)), c(0.9, 2.1))
  expect_equal(dens1(X, 1.5), 1 / (pi * 0.6))
  expect_equal(dens1(X, c(0.9, 2.1)) / dens1(X, 1.5), c(1, 1) / 2)
  expect_equal(round(100 * 2 * pcauchy(-c(10, 100)), 1), c(6.3, 0.6))
  # Four of the lines in the figure of the lighthouse reach the shore outside (-4, 4)
  expect_equal(sum(abs(tan(pi * (ppoints(24, a = 0.5) - 0.5))) > 4), 4)
})

test_that("the characteristic function gives the density", {
  # test-facts.R checks the characteristic function only for small t
  for (x in c(-1, 1.5, 4)) {
    real <- \(t) Re(exp(-1i * t * x) * exp(1i * 1.5 * t - 0.6 * abs(t)))
    expect_equal(quad(real, 0, Inf) / pi, dcauchy(x, 1.5, 0.6))
  }
})

test_that("only absolute moments of order less than 1 are finite", {
  sigma <- 1.7
  for (r in c(-0.6, 0.3, 0.8)) {
    # The substitution x = sigma * tan(a), for angles between 0 and pi / 2
    moment <- quad(\(a) 2 / pi * (sigma * tan(a))^r, 0, pi / 2, tol = 1e-7)
    expect_equal(moment, sigma^r / cos(pi * r / 2), tolerance = 1e-4)
  }
  partial <- sapply(10^c(3, 6), \(b) {
    quad(\(x) x * dcauchy(x), 0, 1) + (log1p(b^2) - log(2)) / (2 * pi)
  })
  expect_equal(diff(partial), 3 * log(10) / pi, tolerance = 1e-5)
})

test_that("ratios of linear functions have a Cauchy distribution", {
  a <- 1.3
  b <- -2
  c <- 0.7
  d <- 0.4
  theta <- complex(real = 1.5, imaginary = 0.6)
  new <- (a * theta + b) / (c * theta + d)
  y <- c(-3, 0.5, 6)
  # The density of Y = (aX + b) / (cX + d), from its inverse
  x <- (b - d * y) / (c * y - a)
  slope <- abs((a * d - b * c) / (c * y - a)^2)
  expect_equal(
    dcauchy(x, 1.5, 0.6) * slope,
    dcauchy(y, Re(new), abs(Im(new)))
  )
})

test_that("the expectation in the maximum entropy property is correct", {
  X <- dist_cauchy(1.5, 0.6)
  expect_equal(
    expectation(X, \(x) log1p(((x - 1.5) / 0.6)^2)),
    log(4),
    tolerance = 1e-6
  )
})

test_that("results for the half-Cauchy distribution are correct", {
  X <- dist_truncated(dist_cauchy(0, 2), lower = 0)
  x <- c(0.3, 2, 9)
  expect_equal(dens1(X, x), 2 / (pi * 2 * (1 + (x / 2)^2)))
  expect_equal(cdf1(X, x), pcauchy(x, 0, 2) - pcauchy(-x, 0, 2))
  expect_equal(quantiles(X, 0.5), 2)
})

test_that("the density of the Voigt distribution is correct", {
  sigma <- 0.8
  tau <- 1.3
  for (x in c(-2, 0, 3.5)) {
    z <- complex(real = x, imaginary = sigma) / (tau * sqrt(2))
    # w(z) = exp(-z^2) * erfc(-iz) is an integral of exp(-t^2 / 4 + izt)
    w <- quad(\(t) Re(exp(-t^2 / 4 + 1i * z * t)), 0, Inf) / sqrt(pi)
    sum <- quad(\(y) dcauchy(x - y, 0, sigma) * dnorm(y, 0, tau), -Inf, Inf)
    expect_equal(w / (tau * sqrt(2 * pi)), sum)
    inverted <- quad(\(t) cos(t * x) * exp(-sigma * t - tau^2 * t^2 / 2), 0, Inf) / pi
    expect_equal(inverted, sum)
  }
})

test_that("the code for the Voigt distribution is accurate", {
  voigt <- dist_cauchy(0, 1) + dist_normal(0, 1)
  x <- c(0, 1, 3)
  exact <- sapply(x, \(x) quad(\(y) dcauchy(x - y) * dnorm(y), -Inf, Inf))
  approx <- density(voigt, x, n = 2^16, tail_p = 1e-4)[[1]]
  expect_lt(max(abs(approx / exact - 1)), 0.002)
  # Fails when the default settings become accurate
  default <- suppressWarnings(density(voigt, x))[[1]]
  expect_gt(
    max(abs(default / exact - 1)),
    0.01,
    label = "The default Voigt density is now accurate, so simplify {#voigt} in cauchy.qmd. Error"
  )
})

test_that("the density of the slash distribution is correct", {
  f <- \(x) (1 - exp(-x^2 / 2)) / (x^2 * sqrt(2 * pi))
  for (x in c(0.4, 1, 5)) {
    # The density of Z / U is E[U * dnorm(x * U)]
    expect_equal(f(x), quad(\(u) u * dnorm(x * u), 0, 1))
  }
  expect_equal(quad(\(u) u * dnorm(0), 0, 1), 1 / (2 * sqrt(2 * pi)))
  # The ratio of the tails to those of the Cauchy tends to a constant
  expect_equal(f(1e4) / dcauchy(1e4), sqrt(pi / 2), tolerance = 1e-6)
  # The peak is less sharp: the curvature relative to the height, for the same height
  # at zero and the same half-width
  half <- \(f, top) uniroot(\(x) f(x) - top / 2, c(0.1, 10), tol = 1e-10)$root
  curvature <- \(f, top) {
    w <- half(f, top)
    (top - f(0.01 * w)) / top
  }
  expect_lt(curvature(f, 1 / (2 * sqrt(2 * pi))), curvature(dcauchy, 1 / pi))
})

test_that("the code for the slash distribution is correct", {
  chapter <- readLines(here::here("cauchy.qmd"))
  start <- which(chapter == "#| label: slash")
  end <- start + which(tail(chapter, -start) == "```")[1]
  eval(parse(text = chapter[start:(end - 1)]))
  x <- c(-3, 0, 1e-9, 0.5, 4, 50)
  expect_equal(dens1(slash, x), sapply(x, \(x) quad(\(u) u * dnorm(x * u), 0, 1)))
  expect_equal(cdf1(slash, x), sapply(x, \(x) quad(\(u) pnorm(x * u), 0, 1)))
  p <- c(0.001, 0.3, 0.5, 0.99)
  expect_equal(cdf1(slash, quantiles(slash, p)), p)
  withr::with_seed(1, z <- generate(slash, 1e4)[[1]])
  expect_gt(ks.test(z, pslash)$p.value, 0.01)
})

test_that("the standard errors and Fisher information are correct", {
  sigma <- 1.7
  X <- dist_cauchy(0, sigma)
  score <- list(
    \(x) 2 * x / (sigma^2 + x^2),
    \(x) -1 / sigma + 2 * x^2 / (sigma * (sigma^2 + x^2))
  )
  information <- \(i, j) expectation(X, \(x) score[[i]](x) * score[[j]](x))
  expect_equal(information(1, 1), 1 / (2 * sigma^2), tolerance = 1e-5)
  expect_equal(information(2, 2), 1 / (2 * sigma^2), tolerance = 1e-5)
  expect_equal(information(1, 2), 0, tolerance = 1e-5)
  # The covariance matrix of the sample quartiles and median, multiplied by n
  p <- 1:3 / 4
  covariance <- outer(p, p, \(a, b) pmin(a, b) - a * b) /
    tcrossprod(dens1(X, quantiles(X, p)))
  half_iqr <- c(-1, 0, 1) / 2
  expect_equal(covariance[2, 2], (pi * sigma / 2)^2)
  expect_equal(c(half_iqr %*% covariance %*% half_iqr), (pi * sigma / 2)^2)
  expect_equal(round(100 * (1 - sqrt(2) / (pi / 2))), 10)
})

test_that("the likelihood equations and the number of maxima are correct", {
  x <- c(-6, -5, 0, 1, 6)
  log_lik <- \(mu, sigma) sum(dcauchy(x, mu, sigma, log = TRUE))
  best <- optim(
    c(0, 1),
    \(par) -log_lik(par[1], exp(par[2])),
    control = list(reltol = 1e-15)
  )
  mu <- best$par[1]
  s2 <- exp(2 * best$par[2])
  expect_equal(sum((x - mu) / (s2 + (x - mu)^2)), 0, tolerance = 1e-4)
  expect_equal(sum(s2 / (s2 + (x - mu)^2)), 5 / 2, tolerance = 1e-4)

  maxima <- \(values) sum(diff(sign(diff(values))) == -2)
  mu <- seq(-10, 10, by = 0.05)
  expect_equal(maxima(sapply(mu, log_lik, sigma = 1)), 2)
  profile <- sapply(mu, \(m) {
    optimize(\(s) log_lik(m, s), c(0.01, 100), maximum = TRUE)$objective
  })
  expect_equal(maxima(profile), 1)
})

test_that("the JavaScript functions are accurate in the tails", {
  skip_if(Sys.which("node") == "", "node is not installed")
  x <- c(-1e12, 1e12)
  p <- c(1e-12, 0.5)
  input <- list(list(
    name = "cauchy",
    parameters = list(location = 2, scale = 3),
    x = x,
    p = p
  ))
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  expect_equal(output[[1]]$pdf * 1e24, dcauchy(x, 2, 3) * 1e24)
  expect_equal(output[[1]]$cdf[1] * 1e12, pcauchy(x[1], 2, 3) * 1e12)
  expect_equal(output[[1]]$quantile / 1e12, qcauchy(p, 2, 3) / 1e12)
})

test_that("dependence has the effect described on the estimates for the US surplus", {
  x <- diff(read.csv("../data/us_surplus.csv")$surplus)
  z <- (x - 0.043) / 0.967 # the maximum likelihood estimates
  expect_equal(sum(z / (1 + z^2)), 0, tolerance = 0.05)
  expect_equal(mean(z^2 / (1 + z^2)), 0.5, tolerance = 1e-3)
  # The ratio of the standard error to its value for independent changes, from
  # the autocorrelations of the influence function
  ratio <- \(u, lags) {
    rho <- acf(u, lags, plot = FALSE)$acf[-1]
    sqrt(1 + 2 * sum((1 - seq_len(lags) / (lags + 1)) * rho))
  }
  for (lags in c(8, 10, 12)) {
    expect_equal(ratio(z / (1 + z^2), lags), 1, tolerance = 0.1)
    expect_equal(ratio(z^2 / (1 + z^2), lags), 4 / 3, tolerance = 0.1)
  }
})
