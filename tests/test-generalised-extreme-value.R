# Results in generalised-extreme-value.qmd which are not in the data file

euler <- -digamma(1)
pgev <- \(x, location, scale, shape) cdf1(dist_gev(location, scale, shape), x)
dgev <- \(x, location, scale, shape) dens1(dist_gev(location, scale, shape), x)
qgev <- \(p, location, scale, shape) quantiles(dist_gev(location, scale, shape), p)

# The skewness for a shape that is not 0
skew <- function(shape) {
  g <- gamma(1 - 1:3 * shape)
  sign(shape) * (g[3] - 3 * g[1] * g[2] + 2 * g[1]^3) / (g[2] - g[1]^2)^1.5
}

test_that("the shape has the effects stated", {
  for (shape in c(-2, -0.3, 0, 0.5, 2)) {
    expect_equal(pgev(1.5, 1.5, 2, shape), exp(-1))
  }
  expect_equal(uniroot(skew, c(-0.4, -0.1), tol = 1e-8)$root, -0.28, tolerance = 0.01)
  # At the upper limit
  near <- \(shape) dgev(-1 / shape - 1e-9, 0, 1, shape)
  expect_lt(near(-0.8), 0.01)
  expect_equal(near(-1), 1, tolerance = 1e-6)
  expect_gt(near(-1.5), 100)
  # The mode is at the limit when the shape is -1
  x <- seq(-3, 1 - 1e-9, length.out = 1001)
  expect_true(all(diff(dgev(x, 0, 1, -1)) > 0))
})

test_that("the location is the mean only when the shape is -1, and the mode only when it is 0", {
  shapes <- c(-3, -1.5, -0.99, -0.5, 0, 0.5)
  expect_equal(mean(dist_gev(3, 2, -1)), 3)
  expect_false(any(abs(mean(dist_gev(3, 2, shapes)) - 3) < 1e-3))
  mode <- \(shape) (1 + shape)^-shape - 1
  expect_equal(mode(0), 0)
  expect_true(all(mode(c(-1, -0.99, -0.5, 0.5, 2)) != 0))
  # The standard deviation can equal the scale
  expect_equal(variance(dist_gev(3, 2, -1)), 4)
  expect_equal(variance(dist_gev(3, 2, 0)), 4 * pi^2 / 6)
})

test_that("the parameterisations are correct", {
  x <- c(2.5, 3, 5)
  # Frechet with m = 2, s = 1.5 and alpha = 3, and reversed Weibull with m = 6
  expect_equal(exp(-((x - 2) / 1.5)^-3), pgev(x, 3.5, 0.5, 1 / 3))
  expect_equal(exp(-((6 - x) / 1.5)^3), pgev(x, 4.5, 0.5, -1 / 3))
  expect_equal(exp(-(1 + 0.2 * (x - 3) / 2)^(-1 / 0.2)), pgev(x, 3, 2, 0.2))
  # Moments, and the maximum, of a Frechet with lower limit 0
  X <- dist_gev(1.5, 0.5, 1 / 3)
  for (r in c(0.5, 1, 2)) {
    expect_equal(expectation(X, \(x) x^r), 1.5^r * gamma(1 - r / 3), tolerance = 1e-5)
  }
  expect_equal(cdf1(X, x)^7, cdf1(X, x / 7^(1 / 3)))
})

test_that("the shape of the limit is the limit of the derivative of 1 / hazard", {
  # Far into the upper tail, by a difference of f and S on both sides of a quantile
  slope <- function(density, survival, x, h) {
    reciprocal <- \(x) survival(x) / density(x)
    (reciprocal(x + h) - reciprocal(x - h)) / (2 * h)
  }
  upper <- \(f, ...) \(x) f(x, ..., lower.tail = FALSE)
  limits <- list(
    list(0, slope(\(x) dgamma(x, 3), upper(pgamma, 3), 300, 0.1)),
    list(0, slope(dlogis, upper(plogis), 30, 0.1)),
    list(0, slope(dnorm, upper(pnorm), 35, 0.01)),
    list(0, slope(\(x) dweibull(x, 2), upper(pweibull, 2), 20, 0.01)),
    list(1 / 2.5, slope(\(x) dt(x, 2.5), upper(pt, 2.5), 1e5, 10)),
    list(1, slope(dcauchy, upper(pcauchy), 1e5, 10)),
    list(-1, slope(dunif, upper(punif), 0.999, 1e-5)),
    list(-1 / 2, slope(\(x) dbeta(x, 3, 2), upper(pbeta, 3, 2), 0.9999, 1e-6))
  )
  for (limit in limits) {
    expect_equal(limit[[2]], limit[[1]], tolerance = 0.01)
  }
  # The Lognormal has a very slow limit
  reciprocal <- \(x) plnorm(x, lower.tail = FALSE) / dlnorm(x)
  lognormal <- sapply(c(1e2, 1e4, 1e8, 1e14), \(x) {
    (reciprocal(1.001 * x) - reciprocal(0.999 * x)) / (0.002 * x)
  })
  expect_true(all(diff(lognormal) < 0) && lognormal[4] < 0.05)
  # Pareto, for which the relationship is exact
  expect_equal(slope(\(x) 2 * x^-3, \(x) x^-2, 50, 0.1), 1 / 2, tolerance = 1e-6)
})

test_that("the constants in the figure give the limits stated", {
  z <- c(-0.5, 0.3, 0.9)
  limit <- function(q_upper, density, survival, n = 1e10) {
    b <- q_upper(1 / n)
    a <- 1 / (n * density(b))
    exp(n * log1p(-survival(b + a * z)))
  }
  upper <- \(f, ...) \(x) f(x, ..., lower.tail = FALSE)
  expect_equal(limit(upper(qexp), dexp, upper(pexp)), pgev(z, 0, 1, 0), tolerance = 1e-6)
  expect_equal(
    limit(upper(qnorm), dnorm, upper(pnorm)),
    pgev(z, 0, 1, 0),
    tolerance = 0.03
  )
  expect_equal(
    limit(upper(qcauchy), dcauchy, upper(pcauchy)),
    pgev(z, 0, 1, 1),
    tolerance = 1e-6
  )
  expect_equal(
    limit(upper(qbeta, 2, 2), \(x) dbeta(x, 2, 2), upper(pbeta, 2, 2), n = 1e8),
    pgev(z, 0, 1, -1 / 2),
    tolerance = 1e-3
  )
  # The error for the Normal, multiplied by log(n), is bounded away from 0 and infinity
  error <- sapply(10^c(4, 8, 16, 32), \(n) {
    b <- qnorm(1 / n, lower.tail = FALSE)
    x <- seq(-2, 5, by = 0.01)
    exact <- exp(-n * pnorm(b + x / (n * dnorm(b)), lower.tail = FALSE))
    max(abs(exact - exp(-exp(-x)))) * log(n)
  })
  expect_true(all(error > 0.05 & error < 1))
})

test_that("return levels have the properties stated", {
  years <- 1e6
  expect_equal(1 - (1 - 1 / years)^years, 0.63, tolerance = 0.01)
  # Growth with T
  level <- \(years, shape) qgev(1 - 1 / years, 0, 1, shape)
  expect_equal(level(1e9, 0.5) / level(1e7, 0.5), 10, tolerance = 0.001)
  expect_equal(level(1e9, 0) - level(1e7, 0), log(100), tolerance = 1e-6)
  expect_equal(level(1e12, -0.5), 2, tolerance = 1e-5)
})

test_that("the probability-weighted moments give the parameters", {
  for (par in list(c(1, 2, 0.2), c(-1, 0.7, -0.3))) {
    X <- do.call(dist_gev, as.list(par))
    b <- sapply(0:2, \(r) expectation(X, \(x) x * cdf1(X, x)^r))
    ratio <- (3 * b[3] - b[1]) / (2 * b[2] - b[1])
    shape <- uniroot(
      \(k) (3^k - 1) / (2^k - 1) - ratio,
      par[3] + c(-0.1, 0.1),
      tol = 1e-10
    )$root
    scale <- (2 * b[2] - b[1]) * shape / (gamma(1 - shape) * (2^shape - 1))
    location <- b[1] - scale * (gamma(1 - shape) - 1) / shape
    expect_equal(c(location, scale, shape), par, tolerance = 1e-5)
  }
  expect_equal((3^1e-6 - 1) / (2^1e-6 - 1), log(3) / log(2), tolerance = 1e-5)
})

test_that("the likelihood is unbounded for shapes less than -1", {
  x <- c(1, 2.5, 4)
  log_lik <- \(gap) {
    shape <- -1.5
    scale <- 1
    location <- max(x) + gap + scale / shape
    sum(log(dgev(x, location, scale, shape)))
  }
  expect_true(all(diff(sapply(10^-(3:12), log_lik)) > 0))
})

test_that("shapes rounded to 8 decimal places are accurate", {
  # as in the functions to fit a GEV and a GPD
  x <- c(-2, 0.5, 5)
  expect_equal(dgev(x, 0, 1, 1e-8), dgev(x, 0, 1, 0), tolerance = 1e-6)
  y <- c(0.1, 1, 5)
  expect_equal(dens1(dist_gpd(0, 1, 1e-8), y), dexp(y), tolerance = 1e-6)
})

test_that("the JavaScript is accurate for shapes near 0 and at the limits", {
  skip_if(Sys.which("node") == "", "node is not installed")
  shapes <- c(1e-17, -1e-12, 1e-8, -1e-5, 0.0099, 0.0101, -0.0099, -0.0101)
  x <- c(-2, 0.5, 3)
  p <- c(0.01, 0.5, 0.999)
  input <- lapply(c(shapes, 0), \(shape) {
    list(
      name = "generalised-extreme-value",
      parameters = list(location = 0, scale = 1, shape = shape),
      x = x,
      p = p
    )
  })
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  # The density is infinite at an upper limit that isn't exact, for a shape below -1
  script <- paste0(
    "import {distributions} from '",
    here::here("js/distributions.js"),
    "'; const d = distributions['generalised-extreme-value'];",
    "const par = {location: 5, scale: 4, shape: -1.5}; console.log(d.pdf(d.mode(par), par));"
  )
  infinite <- system2(
    "node",
    c("--input-type=module", "-e", shQuote(script)),
    stdout = TRUE
  )
  expect_equal(infinite, "Infinity")
  gumbel <- tail(output, 1)[[1]]
  for (i in 1:3) {
    fields <- c("pdf", "cdf", "quantile", "mean", "sd")
    expect_equal(output[[i]][fields], gumbel[fields], tolerance = 1e-7)
  }
  for (i in 5:8) {
    shape <- shapes[i]
    g <- gamma(1 - 1:2 * shape)
    expect_equal(output[[i]]$mean, (g[1] - 1) / shape, tolerance = 1e-10)
    expect_equal(output[[i]]$sd, sqrt(g[2] - g[1]^2) / abs(shape), tolerance = 1e-8)
    expect_equal(output[[i]]$pdf, dgev(x, 0, 1, shape), tolerance = 1e-10)
  }
})

test_that("a power of the cdf, as for a stationary time series, has the same shape", {
  x <- c(0.5, 2, 4)
  theta <- 0.6
  for (shape in c(-0.3, 0.2)) {
    expect_equal(
      pgev(x, 1, 2, shape)^theta,
      pgev(x, 1 + 2 * (theta^shape - 1) / shape, 2 * theta^shape, shape)
    )
  }
})

test_that("the function in the chapter can give a shape less than -1 in a small sample", {
  source_chunk("generalised-extreme-value", "fit-gev")
  shape <- \(n, seed) {
    set.seed(seed)
    parameters(fit_gev(generate(dist_gev(0, 1, -0.2), n)[[1]]))$shape
  }
  expect_true(any(sapply(1:20, \(seed) shape(10, seed)) < -1))
  expect_equal(shape(1000, 1), -0.2, tolerance = 0.2)
})
