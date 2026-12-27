# Results in multivariate-normal.qmd which are not in the data file or in
# test-multivariate.R

mu <- c(1, 2, -1)
sigma <- rbind(c(4, 2, 1), c(2, 3, 0.5), c(1, 0.5, 2))
joint <- dist_multivariate_normal(list(mu), list(sigma))

test_that("the bivariate density and its Cholesky factor are correct", {
  sd <- c(2, 1.5)
  rho <- 0.6
  covariance <- diag(sd) %*% rbind(c(1, rho), c(rho, 1)) %*% diag(sd)
  pair <- dist_multivariate_normal(list(mu[1:2]), list(covariance))
  z1 <- (0.7 - mu[1]) / sd[1]
  z2 <- (-1.2 - mu[2]) / sd[2]
  density <- exp(-(z1^2 - 2 * rho * z1 * z2 + z2^2) / (2 * (1 - rho^2))) /
    (2 * pi * prod(sd) * sqrt(1 - rho^2))
  expect_equal(dens1(pair, cbind(0.7, -1.2)), density)
  factor <- rbind(c(sd[1], 0), sd[2] * c(rho, sqrt(1 - rho^2)))
  expect_equal(factor %*% t(factor), covariance)
  p <- c(0.5, 0.1, 0.01)
  expect_equal(qchisq(1 - p, 2), -2 * log(p))
})

test_that("central moments are correct", {
  # The mean of a product, by summing over a grid in two or three dimensions
  z <- seq(-8, 8, by = 0.25)
  grid <- as.matrix(expand.grid(z, z, z))
  y <- grid %*% chol(sigma)
  weight <- exp(-rowSums(grid^2) / 2) * (0.25 / sqrt(2 * pi))^3
  average <- \(...) sum(weight * apply(y[, c(...)], 1, prod))
  fourth <- \(i, j, r, s) {
    sigma[i, j] * sigma[r, s] + sigma[i, r] * sigma[j, s] + sigma[i, s] * sigma[j, r]
  }
  expect_equal(average(1, 1), sigma[1, 1])
  expect_equal(average(1, 2, 3), 0)
  expect_equal(average(1, 1, 2), 0)
  expect_equal(average(1, 1, 1, 1), fourth(1, 1, 1, 1))
  expect_equal(average(1, 1, 2, 3), fourth(1, 1, 2, 3))
  expect_equal(average(1, 2, 2, 3), fourth(1, 2, 2, 3))
})

test_that("the natural parameters are correct", {
  precision <- solve(sigma)
  exponent <- \(x) sum(precision %*% mu * x) - sum(precision * x %o% x) / 2
  a <- c(0, 1, 2)
  b <- c(3, -1, 0)
  expect_equal(
    log(dens1(joint, rbind(a)) / dens1(joint, rbind(b))),
    exponent(a) - exponent(b)
  )
})

test_that("condition_normal() is correct", {
  code <- readLines(here::here("multivariate-normal.qmd"))
  start <- which(startsWith(code, "condition_normal <- function"))
  end <- start + which(code[-seq_len(start)] == "}")[1]
  eval(parse(text = code[start:end]))
  given <- condition_normal(mu, sigma, keep = c(1, 3), values = 3)
  expect_equal(
    dens1(given, rbind(c(2, 0), c(-1, 1))),
    dens1(joint, rbind(c(2, 3, 0), c(-1, 3, 1))) / dnorm(3, mu[2], sqrt(sigma[2, 2]))
  )
})

test_that("the covariance matrix of a stacked matrix Normal is a Kronecker product", {
  U <- rbind(c(2, 0.5), c(0.5, 1))
  V <- sigma
  index <- expand.grid(i = 1:2, j = 1:3)
  expect_equal(kronecker(V, U), U[index$i, index$i] * V[index$j, index$j])
})

test_that("the statistic T^2 has a scaled F distribution", {
  n <- 10
  k <- 3
  t2 <- withr::with_seed(
    1,
    replicate(1e4, {
      x <- generate(joint, n)[[1]]
      stats::mahalanobis(colMeans(x), mu, cov(x)) * n
    })
  )
  expect_gt(ks.test((n - k) / (k * (n - 1)) * t2, "pf", k, n - k)$p.value, 0.01)
})
