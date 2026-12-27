# Results in weibull.qmd which are not in the data file

g <- \(r, shape) gamma(1 + r / shape)
euler <- -digamma(1)

test_that("the shape determines the skewness and the order of the averages", {
  skew <- \(shape) skewness(dist_weibull(shape, 1))
  expect_equal(uniroot(skew, c(3, 4), tol = 1e-8)$root, 3.60, tolerance = 0.001)
  # The Gumbel distribution, of which this is the reflection, has positive skewness
  expect_equal(skew(1000), -1.14, tolerance = 0.01)
  expect_equal(-skewness(dist_gumbel(0, 1)), -1.14, tolerance = 0.001)

  averages <- \(shape) {
    rbind(max(0, 1 - 1 / shape)^(1 / shape), log(2)^(1 / shape), g(1, shape))
  }
  increasing <- sapply(c(0.3, 1, 2, 3.25), averages)
  expect_true(all(diff(increasing) > 0))
  decreasing <- sapply(c(3.45, 5, 10, 100), averages)
  expect_true(all(diff(decreasing) < 0))
  expect_false(all(diff(averages(3.27)) > 0))
  expect_false(all(diff(averages(3.43)) < 0))
})

test_that("results for several Weibull variables are correct", {
  x <- c(0.2, 1, 2.5)
  survival <- \(x, shape, scale) pweibull(x, shape, scale, lower.tail = FALSE)
  # Different scales
  scale <- (0.7^-1.8 + 2^-1.8)^(-1 / 1.8)
  expect_equal(
    survival(x, 1.8, 0.7) * survival(x, 1.8, 2),
    survival(x, 1.8, scale)
  )
  # The bi-Weibull has a bathtub-shaped hazard, whose slope changes sign once
  hazard <- \(x, shape, scale) dweibull(x, shape, scale) / survival(x, shape, scale)
  for (shapes in list(c(0.5, 1.2), c(0.9, 5))) {
    x <- 10^seq(-6, 1, by = 0.05)
    h <- shapes[1] * x^(shapes[1] - 1) + shapes[2] * x^(shapes[2] - 1)
    small <- x < 2
    expect_equal(
      hazard(x[small], shapes[1], 1) + hazard(x[small], shapes[2], 1),
      h[small]
    )
    slope <- sign(diff(h))
    expect_equal(rle(slope)$values, c(-1, 1))
  }
})

test_that("the parameterisations are equivalent", {
  x <- c(0.2, 1, 2.5)
  s <- pweibull(x, 1.7, 3, lower.tail = FALSE)
  expect_equal(exp(-(3^-1.7) * x^1.7), s)
  expect_equal(2^-((x / qweibull(0.5, 1.7, 3))^1.7), s)
  expect_equal(qweibull(0.5, 1.7, 3) * log(2)^(-1 / 1.7), 3)
  expect_equal(pweibull(3, c(0.5, 4), 3), rep(1 - exp(-1), 2))
})

test_that("moments of log(X) and the distance from the origin are correct", {
  X <- dist_weibull(1.7, 3)
  m <- expectation(X, log)
  expect_equal(m, log(3) - euler / 1.7, tolerance = 1e-5)
  v <- expectation(X, \(x) (log(x) - m)^2)
  expect_equal(v, pi^2 / (6 * 1.7^2), tolerance = 1e-5)
  # The square of the distance, divided by tau^2, is Chi-squared with 2 df
  tau <- 1.3
  expect_equal(pchisq((1:3 / tau)^2, 2), pweibull(1:3, 2, sqrt(2) * tau))
})

test_that("the large-sample variances are correct", {
  shape <- 1.7
  scale <- 3
  X <- dist_weibull(shape, scale)
  z <- \(x) (x / scale)^shape
  score <- list(
    \(x) 1 / shape + log(x / scale) * (1 - z(x)),
    \(x) shape / scale * (z(x) - 1)
  )
  information <- outer(
    1:2,
    1:2,
    Vectorize(\(i, j) expectation(X, \(x) score[[i]](x) * score[[j]](x)))
  )
  variances <- c(
    6 * shape^2 / pi^2,
    scale^2 / shape^2 * (1 + 6 * (1 - euler)^2 / pi^2)
  )
  expect_equal(diag(solve(information)), variances, tolerance = 1e-5)
  expect_equal(round(sqrt(6 / pi^2), 2), 0.78)
  expect_equal(round(sqrt(1 + 6 * (1 - euler)^2 / pi^2), 2), 1.05)
})

# As in the chapter, but allowing for lifetimes which are censored
fit <- function(x, failed = rep(TRUE, length(x))) {
  y <- x / max(x)
  shape <- uniroot(
    \(a) sum(y^a * log(y)) / sum(y^a) - 1 / a - mean(log(y[failed])),
    c(0.01, 1e3),
    tol = 1e-10
  )$root
  c(shape, max(x) * (sum(y^shape) / sum(failed))^(1 / shape))
}

test_that("the maximum likelihood estimates are correct, with and without censoring", {
  x <- c(0.4, 1.3, 2.9, 3.3, 5.1)
  for (failed in list(rep(TRUE, 5), c(TRUE, TRUE, FALSE, TRUE, FALSE))) {
    minus_log_lik <- \(par) {
      par <- exp(par)
      -sum(dweibull(x[failed], par[1], par[2], log = TRUE)) -
        sum(pweibull(x[!failed], par[1], par[2], lower.tail = FALSE, log.p = TRUE))
    }
    best <- optim(c(0, 1), minus_log_lik, control = list(reltol = 1e-14))
    expect_equal(fit(x, failed), exp(best$par), tolerance = 1e-4)
  }
})

test_that("the estimated shape is biased as stated, whatever the parameters", {
  bias <- \(n) {
    withr::with_seed(1, mean(replicate(5000, fit(rexp(n))[1])) - 1)
  }
  expect_equal(bias(10), 0.17, tolerance = 0.06)
  expect_equal(bias(50), 0.03, tolerance = 0.25)
  x <- c(0.4, 1.3, 2.9, 3.3, 5.1)
  expect_equal(fit(3 * x^(1 / 2))[1], 2 * fit(x)[1])
})

test_that("the hazards of the alternatives have the limits stated", {
  gamma_hazard <- dgamma(150, 3, 2) / pgamma(150, 3, 2, lower.tail = FALSE)
  expect_equal(gamma_hazard, 2, tolerance = 0.01)
  lognormal <- \(x) dlnorm(x) / plnorm(x, lower.tail = FALSE)
  expect_true(all(diff(lognormal(10^(1:10))) < 0))
  expect_lt(lognormal(1e10), 1e-8)
})

test_that("the variance used in the figures is accurate for large shapes", {
  skip_if(Sys.which("node") == "", "node is not installed")
  shape <- c(99.9, 100, 1e6)
  input <- lapply(shape, \(shape) {
    list(
      name = "weibull",
      parameters = list(shape = shape, scale = 1),
      x = c(1, 1),
      p = c(0.5, 0.5)
    )
  })
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  sd <- purrr::map_dbl(output, "sd")
  expect_equal(sd[1:2], sqrt(g(2, shape[1:2]) - g(1, shape[1:2])^2), tolerance = 1e-8)
  expect_equal(sd[3], pi / sqrt(6) / 1e6, tolerance = 1e-5)
})
