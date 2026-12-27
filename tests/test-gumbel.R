# Results in gumbel.qmd which are not in the data file

euler <- -digamma(1)
pgum <- \(x, location = 0, scale = 1) cdf1(dist_gumbel(location, scale), x)
dgum <- \(x, location = 0, scale = 1) dens1(dist_gumbel(location, scale), x)

test_that("the numbers in the text are correct", {
  expect_equal(pgum(3, 3, 2), exp(-1))
  expect_equal(round(pgum(-2), 4), 0.0006)
  expect_equal(round(1 - pgum(2), 3), 0.127)
  expect_equal(round(-log(log(2)), 3), 0.367)
  expect_equal(round(12 * sqrt(6) * -psigamma(1, 2) / 2 / pi^3, 3), 1.140)
  # High quantiles
  q <- 10^-(2:6)
  expect_equal(-log(-log1p(-q)), log(1 / q), tolerance = 1e-3)
})

test_that("the upper tail is inaccurate for dist_gumbel(), but not for dist_gev()", {
  upper <- \(dist) cdf(dist, 41, tail = "upper")
  expect_equal(upper(dist_gumbel(1, 1)), 0)
  expect_equal(upper(dist_gev(1, 1, 0)), exp(-40))
  expect_equal(signif(exp(-40), 1), 4e-18)
})

test_that("the largest of n Exponential values is as stated", {
  x <- c(-1, 0, 2)
  expect_equal(pexp(x + log(1e8) / 2, 2)^1e8, pgum(x, 0, 1 / 2), tolerance = 1e-6)
  # The sum of E_j / j has the same Laplace transform as the maximum
  n <- 5
  t <- 0.7
  transform <- quad(\(y) exp(-t * y) * n * dexp(y) * pexp(y)^(n - 1), 0, Inf)
  expect_equal(prod(1:n / (1:n + t)), transform)
  expect_equal(sum(1 / 1:1e6) - log(1e6), euler, tolerance = 1e-5)
})

test_that("the largest of a Poisson number of Exponential values is Gumbel above zero", {
  x <- c(0, 0.5, 2)
  lambda <- 3
  beta <- 1.7
  exact <- colSums(dpois(0:100, lambda) * outer(0:100, x, \(n, x) pexp(x, beta)^n))
  expect_equal(exact, pgum(x, log(lambda) / beta, 1 / beta))
})

test_that("the parameterisations and the distribution for minima are correct", {
  x <- c(-1, 0.5, 3)
  expect_equal(exp(-4 * exp(-1.7 * x)), pgum(x, log(4) / 1.7, 1 / 1.7))
  s <- 1.3 * pi / sqrt(6)
  expect_equal(s * sqrt(6) / pi, 1.3)
  # Minima
  Y <- -dist_gumbel(-0.8, 1.3)
  z <- (x - 0.8) / 1.3
  expect_equal(cdf1(Y, x), 1 - exp(-exp(z)))
  expect_equal(dens1(Y, x), exp(z - exp(z)) / 1.3)
  expect_equal(expectation(-Y, \(x) -x), 0.8 - euler * 1.3, tolerance = 1e-6)
  expect_equal(quantiles(Y, 0.5), 0.8 + 1.3 * log(log(2)))
  mode <- optimize(\(y) dens1(Y, y), c(-3, 4), maximum = TRUE, tol = 1e-8)$maximum
  expect_equal(mode, 0.8, tolerance = 1e-5)
  # The logarithm of a Weibull variable
  expect_equal(pweibull(exp(x), 1.7, 3), 1 - exp(-exp((x - log(3)) * 1.7)))
  # Gompertz, from an increasing exponential hazard
  y <- c(0.5, 1, 2)
  hazard <- dens1(Y, y) / (1 - cdf1(Y, y))
  expect_equal(hazard, exp((y - 0.8) / 1.3) / 1.3)
})

# As in the chapter
fit <- function(x) {
  y <- x - min(x)
  scale <- uniroot(
    \(s) s + weighted.mean(y, exp(-y / s)) - mean(y),
    c(1e-3, 1) * mean(y),
    tol = 1e-10
  )$root
  c(min(x) - scale * log(mean(exp(-y / scale))), scale)
}

test_that("the maximum likelihood estimates are correct", {
  x <- c(0.4, 1.3, 2.9, 3.3, 5.1)
  best <- optim(
    c(1, 0),
    \(par) -sum(log(dgum(x, par[1], exp(par[2])))),
    control = list(reltol = 1e-14)
  )
  expect_equal(fit(x), c(best$par[1], exp(best$par[2])), tolerance = 1e-4)
  s <- fit(x)[2]
  expect_equal(s, mean(x) - sum(x * exp(-x / s)) / sum(exp(-x / s)))
  # The bias
  bias <- \(n) withr::with_seed(1, 1 - mean(replicate(5000, fit(-log(rexp(n)))[2])))
  expect_equal(bias(10), 0.07, tolerance = 0.1)
  expect_equal(bias(50), 0.015, tolerance = 0.2)
})

test_that("the large-sample variances are correct", {
  score <- list(\(z) 1 - exp(-z), \(z) z * (1 - exp(-z)) - 1)
  information <- outer(
    1:2,
    1:2,
    Vectorize(\(i, j) expectation(dist_gumbel(0, 1), \(x) score[[i]](x) * score[[j]](x)))
  )
  variances <- c(1 + 6 * (1 - euler)^2 / pi^2, 6 / pi^2)
  expect_equal(diag(solve(information)), variances, tolerance = 1e-5)
  expect_equal(round(sqrt(variances), 2), c(1.05, 0.78))
  # The moment estimator of the scale, from the variance of s
  moments <- (12 / 5 + 2) / 4
  expect_equal(moments, 1.1)
  expect_equal(variances[2] / moments, 0.55, tolerance = 0.01)
})
