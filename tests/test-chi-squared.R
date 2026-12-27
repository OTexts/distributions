# Results in chi-squared.qmd which are not in the data file

test_that("the tables of quantiles are correct", {
  p <- c(0.025, 0.05, 0.95, 0.975, 0.99)
  rows <- readLines(here::here("chi-squared.qmd")) |>
    stringr::str_subset("^\\|\\s+\\d+ \\|") |>
    stringr::str_split("\\|") |>
    purrr::map(\(x) as.numeric(x[2:7]))
  expect_length(rows, 7)
  for (row in rows) {
    expect_equal(row[-1], round(qchisq(p, row[1]), 3))
  }
  z <- qnorm(0.95)
  approximate <- c(
    10 + z * sqrt(20),
    (z + sqrt(19))^2 / 2,
    10 * (1 - 2 / 90 + z * sqrt(2 / 90))^3
  )
  expect_equal(round(approximate, 2), c(17.36, 18.02, 18.29))
  expect_equal(round(qchisq(0.95, 10), 2), 18.31)
})

test_that("the closed forms for integer degrees of freedom are correct", {
  x <- c(0.1, 1, 3, 12)
  p <- c(0.02, 0.5, 0.95)
  expect_equal(2 * pnorm(sqrt(x)) - 1, pchisq(x, 1))
  expect_equal(1 - exp(-x / 2), pchisq(x, 2))
  expect_equal(2 * pnorm(sqrt(x)) - 1 - sqrt(2 * x / pi) * exp(-x / 2), pchisq(x, 3))
  expect_equal(1 - (1 + x / 2) * exp(-x / 2), pchisq(x, 4))
  expect_equal(qnorm((1 + p) / 2)^2, qchisq(p, 1))
  expect_equal(-2 * log(1 - p), qchisq(p, 2))
  survival <- exp(-x / 2) * colSums(outer(0:3, x, \(j, x) (x / 2)^j / factorial(j)))
  expect_equal(survival, pchisq(x, 8, lower.tail = FALSE))
})

test_that("the median is between the bounds in the key facts", {
  df <- c(0.01, 0.3, 1, 2, 5, 50, 1e4)
  median <- qchisq(0.5, df)
  expect_true(all(df - 2 / 3 < median & median < df))
})

test_that("the sums and mean squares have the Gamma distributions given", {
  x <- c(0.5, 4, 20)
  s2 <- 2.5
  expect_equal(pchisq(x / s2, 7), cdf1(dist_gamma(7 / 2, 1 / (2 * s2)), x))
  expect_equal(pchisq(7 * x / s2, 7), cdf1(dist_gamma(7 / 2, 7 / (2 * s2)), x))
  mean_square <- dist_gamma(7 / 2, 7 / (2 * s2))
  expect_equal(c(mean(mean_square), variance(mean_square)), c(s2, 2 * s2^2 / 7))
})

test_that("a quadratic form is Chi-squared only if its matrix is idempotent", {
  # Z'AZ has cf prod((1 - 2 i t e)^(-1/2)), where e are the eigenvalues of A
  cf <- \(A, t) prod((1 - 2i * t * eigen(A)$values)^(-1 / 2))
  design <- cbind(1, c(1, 3, 4, 8, 9))
  residual <- diag(5) - design %*% solve(crossprod(design), t(design))
  expect_equal(residual %*% residual, residual)
  expect_equal(cf(residual, 0.3), (1 - 0.6i)^(-3 / 2))
  expect_false(isTRUE(all.equal(cf(2 * residual, 0.3), (1 - 0.6i)^(-3 / 2))))
})

test_that("results for the noncentral distribution are correct", {
  df <- 3.5
  ncp <- 2.2
  X <- dist_chisq(df, ncp)
  x <- c(0.3, 2, 9)
  mixture <- sapply(x, \(x) sum(dpois(0:100, ncp / 2) * dchisq(x, df + 2 * 0:100)))
  expect_equal(mixture, dens1(X, x))
  # Moments of the mixture, from those of the Chi-squared distribution
  j <- 0:100
  raw <- sapply(1:4, \(r) {
    sum(dpois(j, ncp / 2) * 2^r * exp(lgamma(df / 2 + j + r) - lgamma(df / 2 + j)))
  })
  m <- raw[1]
  central <- c(
    raw[2] - m^2,
    raw[3] - 3 * m * raw[2] + 2 * m^3,
    raw[4] - 4 * m * raw[3] + 6 * m^2 * raw[2] - 3 * m^4
  )
  cumulants <- c(m, central[1:2], central[3] - 3 * central[1]^2)
  r <- 1:4
  expect_equal(cumulants, 2^(r - 1) * factorial(r - 1) * (df + r * ncp))
  moments <- c(
    df + ncp,
    2 * (df + 2 * ncp),
    sqrt(8) * (df + 3 * ncp) / (df + 2 * ncp)^1.5,
    12 * (df + 4 * ncp) / (df + 2 * ncp)^2
  )
  expect_equal(
    moments,
    c(m, central[1], cumulants[3] / central[1]^1.5, cumulants[4] / central[1]^2)
  )
  # The skewness and kurtosis were wrong in version 0.9.0
  expect_equal(moments, c(mean(X), variance(X), skewness(X), kurtosis(X)))
  # The sum of squares of Normal variables with means 1 and 2
  mu <- c(1, 2)
  squares <- \(z) {
    quad(
      \(u) {
        a <- sqrt(z - u^2)
        dnorm(u, mu[1]) * (pnorm(a, mu[2]) - pnorm(-a, mu[2]))
      },
      -sqrt(z),
      sqrt(z)
    )
  }
  expect_equal(sapply(x, squares), pchisq(x, 2, ncp = 5))
  # The sum of two noncentral variables
  sums <- \(z) quad(\(y) pchisq(z - y, df, ncp) * dchisq(y, 3, 1.4), 0, z)
  expect_equal(sapply(x, sums), pchisq(x, df + 3, ncp + 1.4))
})

test_that("estimating q parameters by maximum likelihood removes q degrees of freedom", {
  # Counts with probabilities p^2, 2p(1 - p) and (1 - p)^2, where p is estimated
  counts <- withr::with_seed(1, rmultinom(20000, 500, c(0.16, 0.48, 0.36)))
  p <- (2 * counts[1, ] + counts[2, ]) / 1000
  expected <- 500 * rbind(p^2, 2 * p * (1 - p), (1 - p)^2)
  statistic <- colSums((counts - expected)^2 / expected)
  expect_equal(mean(statistic), 1, tolerance = 0.05)
  expect_equal(mean(statistic > qchisq(0.95, 1)), 0.05, tolerance = 0.1)
})

test_that("the power of the test for a biased die is approximately correct", {
  fair <- rep(1 / 6, 6)
  biased <- c(rep(0.15, 5), 0.25)
  ncp <- 100 * sum((biased - fair)^2 / fair)
  critical <- qchisq(0.95, 5)
  power <- pchisq(critical, 5, ncp, lower.tail = FALSE)
  expect_equal(round(power, 2), 0.36)
  counts <- withr::with_seed(1, rmultinom(20000, 100, biased))
  simulated <- mean(colSums((counts - 100 / 6)^2 / (100 / 6)) > critical)
  expect_equal(simulated, power, tolerance = 0.1)
})

test_that("results for the chi and Maxwell distributions are correct", {
  chi_mean <- \(df) sqrt(2) * exp(lgamma((df + 1) / 2) - lgamma(df / 2))
  for (df in c(1, 2, 3, 6.5)) {
    f <- \(x) x^(df - 1) * exp(-x^2 / 2) / (2^(df / 2 - 1) * gamma(df / 2))
    x <- c(0.4, 1.5, 3)
    expect_equal(sapply(x, \(x) quad(f, 0, x)), pchisq(x^2, df))
    m <- quad(\(x) x * f(x), 0, Inf)
    expect_equal(chi_mean(df), m)
    expect_equal(quad(\(x) (x - m)^2 * f(x), 0, Inf), df - m^2)
  }
  # The bias of the sample standard deviation when n = 5
  expect_equal(round(chi_mean(4) / sqrt(4), 2), 0.94)

  sigma <- 1.7
  maxwell <- \(x) sqrt(2 / pi) * x^2 / sigma^3 * exp(-x^2 / (2 * sigma^2))
  speed <- sigma * sqrt(dist_chisq(3))
  expect_equal(maxwell(1:4), dens1(speed, 1:4), tolerance = 1e-6)
  m <- quad(\(x) x * maxwell(x), 0, Inf)
  expect_equal(m, 2 * sigma * sqrt(2 / pi))
  expect_equal(quad(\(x) (x - m)^2 * maxwell(x), 0, Inf), sigma^2 * (3 - 8 / pi))
  mode <- optimize(maxwell, c(0, 10), maximum = TRUE, tol = 1e-8)$maximum
  expect_equal(mode, sigma * sqrt(2), tolerance = 1e-6)
  # The standard deviation of each component for nitrogen at 20 degrees
  expect_equal(sqrt(8.314 * 293.15 / 0.028014), 295, tolerance = 1e-3)
  expect_equal(
    unlist(quantile(295 * sqrt(dist_chisq(3)), c(0.25, 0.75))),
    295 * sqrt(qchisq(c(0.25, 0.75), 3))
  )
})

test_that("the approximation for a weighted sum matches its mean and variance", {
  weight <- c(0.5, 2, 3)
  df <- c(4, 7, 2)
  a <- sum(weight^2 * df) / sum(weight * df)
  b <- sum(weight * df)^2 / sum(weight^2 * df)
  expect_equal(a * b, sum(weight * df))
  expect_equal(a^2 * 2 * b, sum(weight^2 * 2 * df))
  # The degrees of freedom of a t test with unequal variances
  x <- c(1.2, 0.4, 2.5, 1.9)
  y <- c(3.1, 2.2, 9.0, 1.7, 2.9, 3.3)
  weight <- c(var(x) / (4 * 3), var(y) / (6 * 5))
  df <- c(3, 5)
  expect_equal(
    sum(weight * df)^2 / sum(weight^2 * df),
    unname(t.test(x, y)$parameter)
  )
})

test_that("the estimators of the degrees of freedom are correct", {
  x <- c(1.2, 5.5, 3.1, 9.4, 2.2)
  best <- optimize(\(df) sum(dchisq(x, df, log = TRUE)), c(0.1, 50), maximum = TRUE)
  expect_equal(digamma(best$maximum / 2), mean(log(x / 2)), tolerance = 1e-4)
  # The Fisher information is the variance of the score
  for (df in c(0.5, 4, 40)) {
    score <- \(x) (log(x / 2) - digamma(df / 2)) / 2
    information <- expectation(dist_chisq(df), \(x) score(x)^2, tol = 1e-7)
    expect_equal(information, trigamma(df / 2) / 4, tolerance = 1e-4)
  }
  df <- 10^seq(-3, 4, by = 0.25)
  expect_true(all(4 / trigamma(df / 2) < 2 * df))
})

test_that("the upper tail is accurate where 1 - cdf is not", {
  X <- dist_chisq(3)
  expect_identical(1 - cdf1(X, 100), 0)
  expect_equal(
    cdf(X, 100, tail = "upper") / pchisq(100, 3, lower.tail = FALSE),
    1,
    tolerance = 1e-10
  )
})
