# Results in estimation.qmd

# The posterior is proportional to the prior times the likelihood, and the
# predictive distribution is the average of f(x; theta) over the posterior
expect_conjugate <- function(theta, prior, posterior, f, x, new, predictive, range) {
  log_ratio <- purrr::map_dbl(
    theta,
    \(t) log(prior(t)) + sum(log(f(x, t))) - log(posterior(t))
  )
  expect_equal(diff(log_ratio), rep(0, length(theta) - 1), tolerance = 1e-8)
  averaged <- purrr::map_dbl(new, \(y) {
    integrate(
      \(t) purrr::map_dbl(t, \(t) f(y, t)) * posterior(t),
      range[1],
      range[2],
      rel.tol = 1e-9
    )$value
  })
  expect_equal(predictive(new), averaged, tolerance = 1e-5)
}

test_that("the conjugate priors for a probability are correct", {
  a <- 2.5
  b <- 1.5
  prior <- \(p) dbeta(p, a, b)
  p <- c(0.2, 0.5, 0.7)
  check <- function(a1, b1, f, x, new, predictive) {
    expect_conjugate(p, prior, \(p) dbeta(p, a1, b1), f, x, new, predictive, 0:1)
  }
  x <- c(1, 0, 1, 1)
  a1 <- a + 3
  b1 <- b + 4 - 3
  check(a1, b1, \(x, p) dbinom(x, 1, p), x, 0:1, \(y) dbinom(y, 1, a1 / (a1 + b1)))
  x <- c(3, 1, 4)
  a2 <- a + sum(x)
  b2 <- b + 3 * 6 - sum(x)
  check(a2, b2, \(x, p) dbinom(x, 6, p), x, 0:6, \(y) {
    choose(6, y) * beta(a2 + y, b2 + 6 - y) / beta(a2, b2)
  })
  a3 <- a + 3
  b3 <- b + sum(x)
  check(a3, b3, dgeom, x, 0:5, \(y) beta(a3 + 1, b3 + y) / beta(a3, b3))
  # Negative Binomial with size 4
  a4 <- a + 3 * 4
  check(a4, b3, \(x, p) dnbinom(x, 4, p), x, 0:5, \(y) {
    choose(y + 3, y) * beta(a4 + 4, b3 + y) / beta(a4, b3)
  })
})

test_that("the conjugate priors for a rate are correct", {
  a <- 2.5
  b <- 1.5
  x <- c(3, 1, 4)
  new <- c(1, 2, 5)
  check <- function(a1, b1, f, predictive) {
    expect_conjugate(
      c(0.5, 1, 2),
      \(t) dgamma(t, a, b),
      \(t) dgamma(t, a1, b1),
      f,
      x,
      new,
      predictive,
      c(0, 30)
    )
  }
  a1 <- a + sum(x)
  b1 <- b + 3
  check(a1, b1, dpois, \(y) dnbinom(y, a1, b1 / (b1 + 1)))
  a2 <- a + 3
  b2 <- b + sum(x)
  # dist_pareto() is the Pareto type II
  check(a2, b2, dexp, \(y) density(dist_pareto(a2, b2), y)[[1]])
  a3 <- a + 3 * 2
  check(a3, b2, \(x, t) dgamma(x, 2, t), \(y) {
    (y / b2)^(2 - 1) * (1 + y / b2)^(-2 - a3) / beta(2, a3) / b2
  })
  a4 <- a + 3 / 2
  b4 <- b + sum((x - 2)^2) / 2
  check(a4, b4, \(x, t) dnorm(x, 2, 1 / sqrt(t)), \(y) {
    scale <- sqrt(b4 / a4)
    dt((y - 2) / scale, 2 * a4) / scale
  })
})

test_that("the conjugate prior for a Normal mean is correct", {
  x <- c(3, 1, 4)
  v <- 1 / (1 / 5 + 3 / 2)
  m <- v * (1 / 5 + sum(x) / 2)
  expect_conjugate(
    c(0, 1, 3),
    \(t) dnorm(t, 1, sqrt(5)),
    \(t) dnorm(t, m, sqrt(v)),
    \(x, t) dnorm(x, t, sqrt(2)),
    x,
    c(0, 2, 5),
    \(y) dnorm(y, m, sqrt(v + 2)),
    c(-10, 15)
  )
})

test_that("the conjugate prior for Multinomial probabilities is correct", {
  log_dirichlet <- \(p, a) lgamma(sum(a)) - sum(lgamma(a)) + sum((a - 1) * log(p))
  a <- c(2, 1.5, 3)
  x <- rbind(c(1, 2, 1), c(0, 3, 1))
  log_ratio <- purrr::map_dbl(
    list(c(0.2, 0.3, 0.5), c(0.5, 0.2, 0.3), c(0.1, 0.7, 0.2)),
    \(p) {
      log_lik <- sum(apply(x, 1, dmultinom, prob = p, log = TRUE))
      log_dirichlet(p, a) + log_lik - log_dirichlet(p, a + colSums(x))
    }
  )
  expect_equal(diff(log_ratio), c(0, 0))
})

test_that("the likelihood for truncated data is correct", {
  X <- dist_gamma(2, 1)
  x <- c(1.5, 2, 2.7)
  truncated <- density(X, x)[[1]] / (cdf(X, 3) - cdf(X, 1))
  expect_equal(
    log_likelihood(dist_truncated(X, 1, 3), list(x)),
    sum(log(truncated))
  )
})

test_that("the Binomial moment estimate of the size is correct", {
  X <- dist_binomial(12, 0.3)
  expect_equal(mean(X)^2 / (mean(X) - variance(X)), 12)
})

test_that("the size of a Negative Binomial has a finite estimate only if overdispersed", {
  profile <- \(x, size) sum(dnbinom(x, size, mu = mean(x), log = TRUE))
  best <- \(x) optimise(\(s) profile(x, exp(s)), c(-5, 12), maximum = TRUE)$maximum
  under <- c(1, 2, 2, 3, 2) # variance less than the mean
  over <- c(0, 1, 9, 2, 0)
  expect_gt(best(under), 11.9)
  expect_lt(best(over), 5)
})

test_that("quantiles give the parameters of a Cauchy distribution", {
  X <- dist_cauchy(3, 2)
  expect_equal(median(X), 3)
  expect_equal((quantile(X, 0.75) - quantile(X, 0.25)) / 2, 2)
})

test_that("the error of the largest of n Uniform observations is approximately Exponential", {
  n <- 1e4
  x <- c(0.1, 1, 3)
  # P(n(theta - max)/theta > x), where P(max <= m) = (m/theta)^n
  expect_equal((1 - x / n)^n, 1 - pexp(x), tolerance = 1e-3)
})

test_that("the likelihood is unbounded for a Normal mixture and a three-parameter Weibull", {
  x <- c(1.2, 2.5, 3.1, 4.8)
  sd <- 10^-(2:6 * 10)
  mixture <- purrr::map_dbl(
    sd,
    \(s) sum(log(0.5 * dnorm(x, x[1], s) + 0.5 * dnorm(x, 3, 1)))
  )
  expect_equal(diff(mixture), rep(10 * log(10), 4), tolerance = 1e-6)
  weibull <- \(shape) {
    purrr::map_dbl(
      sd,
      # The smallest observation is sd above the lower limit
      \(s) sum(dweibull(c(s, x[-1] - x[1]), shape, 2, log = TRUE))
    )
  }
  for (shape in c(0.2, 0.5, 0.9)) {
    expect_equal(
      diff(weibull(shape)),
      rep((1 - shape) * 10 * log(10), 4),
      tolerance = 1e-3
    )
  }
  expect_true(all(diff(weibull(1.5)) < 0))
})
