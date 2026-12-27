# Claims in the text of the Multinomial chapter

test_that("properties of the Multinomial counts are correct", {
  n <- 6
  p <- c(0.5, 0.3, 0.2)
  v <- covariance(dist_multinomial(n, list(p)))[[1]]
  a <- c(1, -1, 0)
  difference <- c(a %*% v %*% a)
  expect_equal(difference, n * (p[1] + p[2] - (p[1] - p[2])^2))
  expect_gt(difference, v[1, 1] + v[2, 2])
  # Equal probabilities
  for (k in 2:5) {
    r <- cov2cor(covariance(dist_multinomial(n, list(rep(1 / k, k))))[[1]])
    expect_equal(r[1, 2], -1 / (k - 1))
  }
  # The covariance matrix has rank k - 1, but not if a probability is 0
  expect_equal(qr(v)$rank, 2)
  expect_equal(qr(v[1:2, 1:2])$rank, 2)
  zero <- covariance(dist_multinomial(n, list(c(0.5, 0.5, 0))))[[1]]
  expect_equal(qr(zero[1:2, 1:2])$rank, 1)
})

test_that("merged categories of a Multinomial are Multinomial", {
  p <- c(0.1, 0.2, 0.4, 0.3)
  joint <- dens1(dist_multinomial(6, list(p)), cbind(1, 2, 0:3, 3:0))
  merged <- dist_multinomial(6, list(c(0.1, 0.2, 0.7)))
  expect_equal(sum(joint), dens1(merged, cbind(1, 2, 3)))
})

test_that("the counts of a Negative Multinomial are positively correlated", {
  # Trials continue until m results in the category with probability p0
  m <- 3
  p <- c(0.2, 0.3)
  p0 <- 0.5
  x <- as.matrix(expand.grid(0:80, 0:80))
  total <- rowSums(x)
  f <- dnbinom(total, m, p0) * dbinom(x[, 1], total, p[1] / sum(p))
  expect_equal(sum(f), 1)
  covariance <- sum(x[, 1] * x[, 2] * f) - sum(x[, 1] * f) * sum(x[, 2] * f)
  expect_equal(covariance, m * p[1] * p[2] / p0^2)
  # Poisson counts with means that are multiples of the same Gamma variable, which
  # has shape m and rate 1
  mixture <- \(a, b) {
    g <- \(u) dpois(a, u * p[1] / p0) * dpois(b, u * p[2] / p0) * dgamma(u, m)
    quad(g, 0, Inf)
  }
  few <- which(total <= 4)
  expect_equal(mapply(mixture, x[few, 1], x[few, 2]), f[few], tolerance = 1e-6)
  # Each count is Negative Binomial
  expect_equal(sum(f[x[, 1] == 2]), dnbinom(2, m, p0 / (p0 + p[1])))
})

test_that("logs are needed for small probabilities", {
  dist <- dist_multinomial(5000, list(rep(1, 1000)))
  x <- rbind(rep(5, 1000))
  expect_equal(factorial(5000) |> suppressWarnings(), Inf)
  expect_equal(density(dist, x)[[1]], 0)
  exact <- lgamma(5001) - 1000 * lgamma(6) - 5000 * log(1000)
  expect_equal(c(density(dist, x, log = TRUE)[[1]]), exact)
  large <- dist_multinomial(5000, list(c(0.5, 0.3, 0.2)))
  expect_gt(density(large, cbind(2500, 1500, 1000))[[1]], 1e-4)
})

test_that("the degrees of freedom for a table are correct", {
  x <- matrix(c(12, 15, 9, 20, 11, 14, 8, 17, 13, 10, 16, 18), nrow = 3)
  expect_equal(unname(chisq.test(x)$parameter), (3 - 1) * (4 - 1))
  expect_equal(3 * 4 - 1 - (3 - 1) - (4 - 1), (3 - 1) * (4 - 1))
})
