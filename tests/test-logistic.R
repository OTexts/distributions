# Results in logistic.qmd which are not in the data file

sd1 <- sqrt(3) / pi # the scale for which the standard deviation is 1

# The generalised Logistic density
generalised <- \(z, a, b) exp(-b * z) / (1 + exp(-z))^(a + b) / beta(a, b)

test_that("the comparisons with the Normal and t distributions are correct", {
  k <- 1:5
  expect_equal(round(2 * plogis(-k, 0, sd1)[1], 3), 0.280)
  expect_equal(round(2 * plogis(-k, 0, sd1)[-1], 4), c(0.0518, 0.0086, 0.0014, 0.0002))
  expect_equal(round(2 * pnorm(-k)[1], 3), 0.317)
  expect_equal(signif(2 * pnorm(-k)[-1], 1), c(0.05, 0.003, 6e-5, 6e-7))
  expect_equal(round(2 * pnorm(-(2:3)), 4), c(0.0455, 0.0027))

  z <- seq(-10, 10, 0.001)
  expect_equal(round(max(abs(plogis(z, 0, sd1) - pnorm(z))), 3), 0.023)
  expect_lt(max(abs(plogis(z) - pnorm(z / 1.702))), 0.01)
  expect_equal(6 / (9 - 4), 6 / 5) # the kurtosis with 9 df, from student-t.yml
  t9 <- dist_student_t(9, 0, sqrt(7 / 9))
  expect_equal(variance(t9), 1)
  expect_equal(round(max(abs(plogis(z, 0, sd1) - cdf1(t9, z))), 3), 0.005)
})

test_that("properties of the shape and tails are correct", {
  X <- dist_logistic(0.4, 1.7)
  f <- \(x) dens1(X, x)
  curvature <- \(x) (f(x + 1e-3) - 2 * f(x) + f(x - 1e-3)) / 1e-6
  turn <- uniroot(curvature, 0.4 + 1.7 * c(0.5, 3), tol = 1e-8)$root
  expect_equal(turn, 0.4 + 1.7 * log(2 + sqrt(3)), tolerance = 1e-4)
  expect_equal(round(log(2 + sqrt(3)), 3), 1.317)
  expect_equal(f(0.4), 1 / (4 * 1.7))
  expect_equal(expectation(X, \(x) abs(x - 0.4)), 2 * 1.7 * log(2), tolerance = 1e-6)
  expect_equal(cdf1(X, 0.4 - 1.7 * 30), exp(-30))

  x <- c(-3, 0.5, 6)
  expect_equal((1 - cdf1(X, x)) / cdf1(X, x), exp(-(x - 0.4) / 1.7))
  expect_equal(f(x), cdf1(X, x) * (1 - cdf1(X, x)) / 1.7)
  expect_equal(f(x) / (1 - cdf1(X, x)), cdf1(X, x) / 1.7) # hazard
  expect_equal(round(c(pi / sqrt(3), 100 * (pi / sqrt(3) - 1))), c(2, 81))
  expect_equal(round(pi / sqrt(3), 3), 1.814)
})

test_that("results for the generalised Logistic are correct", {
  z <- c(-3, 0.2, 2)
  for (shapes in list(c(0.5, 0.5), c(3, 1), c(2.3, 4))) {
    a <- shapes[1]
    b <- shapes[2]
    cdf <- sapply(z, \(z) quad(\(u) generalised(u, a, b), -100, z))
    expect_equal(cdf, pbeta(plogis(z), a, b), tolerance = 1e-6)
    m <- quad(\(z) z * generalised(z, a, b), -100, 100)
    v <- quad(\(z) (z - m)^2 * generalised(z, a, b), -100, 100)
    expect_equal(m, digamma(a) - digamma(b), tolerance = 1e-6)
    expect_equal(v, trigamma(a) + trigamma(b), tolerance = 1e-6)
  }
  # The formula used in the figure, and the height of its axis
  y <- plogis(z)
  expect_equal(dbeta(y, 2.3, 4) * y * (1 - y), generalised(z, 2.3, 4))
  peaks <- outer(seq(0.5, 5, 0.1), seq(0.5, 5, 0.1), \(a, b) {
    generalised(log(a / b), a, b)
  })
  expect_lt(max(peaks), 0.65)
  # Type I
  expect_equal(pbeta(plogis(z), 2.3, 1), (1 + exp(-z))^(-2.3))
  # Order statistics
  exact <- factorial(5) /
    (factorial(1) * factorial(3)) *
    plogis(z) *
    (1 - plogis(z))^3 *
    dlogis(z)
  expect_equal(generalised(z, 2, 5 - 2 + 1), exact)
})

test_that("results for the hyperbolic secant and half-Logistic are correct", {
  f <- \(x) 1 / (exp(pi * x / 2) + exp(-pi * x / 2))
  x <- c(-1.5, 0.3, 2)
  expect_equal(f(x), 1 / cosh(pi * x / 2) / 2)
  expect_equal(f(x), pi * generalised(pi * x, 1 / 2, 1 / 2))
  moment <- \(r) quad(\(x) x^r * f(x), -50, 50)
  expect_equal(moment(2), 1)
  expect_equal(moment(4) / moment(2)^2 - 3, 2)
  expect_equal(quad(\(x) cos(0.7 * x) * f(x), -50, 50), 1 / cosh(0.7))
  # P(2 / pi * log|C| <= x)
  expect_equal(
    2 * pcauchy(exp(pi * x / 2)) - 1,
    sapply(x, \(x) quad(f, -50, x)),
    tolerance = 1e-6
  )

  half <- dist_truncated(dist_logistic(0, 1.7), lower = 0)
  expect_equal(cdf1(half, c(1, 4)), tanh(c(1, 4) / (2 * 1.7)))
  expect_equal(mean(half), 2 * 1.7 * log(2), tolerance = 1e-5)
  expect_equal(variance(half), 1.7^2 * (pi^2 / 3 - 4 * log(2)^2), tolerance = 1e-5)
})

test_that("the estimation results are correct", {
  x <- c(-1.2, 0.3, 0.5, 1.1, 1.4, 4)
  n <- length(x)
  log_lik <- \(par) sum(dlogis(x, par[1], exp(par[2]), log = TRUE))
  starts <- list(c(mean(x), log(sd(x) * sd1)), c(-5, 1))
  for (start in starts) {
    best <- optim(start, log_lik, control = list(fnscale = -1, reltol = 1e-15))$par
    z <- (x - best[1]) / exp(best[2])
    expect_equal(sum(1 / (1 + exp(-z))), n / 2, tolerance = 1e-4)
    expect_equal(sum(z * (1 - exp(-z)) / (1 + exp(-z))), n, tolerance = 1e-4)
  }
  # Concave in the reciprocal scale a and b = location / scale
  surface <- \(par) sum(dlogis(par[1] * x - par[2], log = TRUE) + log(par[1]))
  for (par in list(c(0.3, 1), c(2, -3), c(5, 4))) {
    expect_true(all(eigen(optimHess(par, surface))$values < 0))
  }

  s <- 1.7
  X <- dist_logistic(0, s)
  score <- list(\(x) tanh(x / (2 * s)) / s, \(x) (x / s * tanh(x / (2 * s)) - 1) / s)
  information <- outer(
    1:2,
    1:2,
    Vectorize(\(i, j) {
      expectation(X, \(x) score[[i]](x) * score[[j]](x))
    })
  )
  expect_equal(
    information,
    diag(c(1 / (3 * s^2), (3 + pi^2) / (9 * s^2))),
    tolerance = 1e-5
  )
  expect_equal(round(c(sqrt(3), 3 / sqrt(3 + pi^2)), 3), c(1.732, 0.836))

  # Large-sample variances of the mean, median and Hodges-Lehmann estimator, times n
  best <- 3 * s^2
  expect_equal(round(pi^2 * s^2 / 3 / best, 2), 1.10)
  expect_equal(round(1 / (4 * dens1(X, 0)^2) / best, 2), 1.33)
  expect_equal(1 / (12 * expectation(X, \(x) dens1(X, x))^2), best, tolerance = 1e-6)
})
