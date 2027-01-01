# Formulas and claims in quantile-functions.qmd

# The functions defined in the chapter
local({
  lines <- readLines(here::here("quantile-functions.qmd"))
  before <- ls(globalenv())
  for (label in c("find-cdf", "new-type", "new-vector")) {
    start <- which(lines == paste("#| label:", label))
    end <- start + which(lines[-seq_len(start)] == "```")[1]
    code <- parse(text = lines[(start + 1):(end - 1)])
    # Only the definitions
    for (e in code[grepl("^[^(]* <- function", as.character(code))]) {
      eval(e, globalenv())
    }
  }
  added <- setdiff(ls(globalenv()), before)
  withr::defer(rm(list = added, envir = globalenv()), teardown_env())
})
p <- c(0.001, 0.2, 0.5, 0.7, 0.99)
wakeby <- \(p, xi, a, b, g, d) xi + a / b * (1 - (1 - p)^b) + g / d * ((1 - p)^-d - 1)
kappa <- \(p, h, k) (1 - ((1 - p^h) / h)^k) / k

test_that("find_cdf() inverts quantile functions", {
  expect_equal(find_cdf(qlogis)(c(-40, -3, 0, 3)), plogis(c(-40, -3, 0, 3)))
  expect_equal(find_cdf(qexp)(c(-1, 0, 1)), pexp(c(-1, 0, 1)))
  expect_equal(find_cdf(qunif)(c(-1, 0.3, 1, 2)), c(0, 0.3, 1, 1))
  expect_identical(find_cdf(qnorm)(NA_real_), NA_real_)
  x <- find_cdf(\(p) wakeby(p, 1, 2, 3, 1, 0.2))
  expect_equal(x(wakeby(p, 1, 2, 3, 1, 0.2)), p)
})

test_that("the notes on numerical care are correct", {
  expect_lt(abs(find_cdf(qlogis)(3) - plogis(3)), 1e-15)
  # Tail probabilities near 1e-16 are wrong in both tails
  logistic <- dist_from_q(qlogis, "L")
  expect_gt(abs(cdf(logistic, -38) / plogis(-38) - 1), 0.5)
  expect_gt(abs(cdf(logistic, 38, tail = "upper") / plogis(-38) - 1), 0.5)
  # The density, for both ways to create a distribution
  for (dist in list(
    logistic,
    dist_transformed(dist_uniform(0, 1), qlogis, find_cdf(qlogis))
  )) {
    x <- qlogis(c(1e-10, 1e-14))
    error <- abs(density(dist, x)[[1]] / dlogis(x) - 1)
    expect_lt(error[1], 0.01)
    expect_gt(error[2], 0.1)
  }
  expect_equal(density(dist_from_q(qexp, "E"), 0), 0.5, tolerance = 1e-3)
})

test_that("both ways to create a distribution are accurate", {
  Q <- \(p) log(p) - 3 * log(1 - p)
  f <- \(p) 1 / (1 / p + 3 / (1 - p))
  for (dist in list(
    dist_transformed(dist_uniform(0, 1), Q, find_cdf(Q)),
    skew_logistic(1, 3)
  )) {
    expect_equal(quantile(dist, p)[[1]], Q(p))
    expect_equal(cdf1(dist, Q(p)), p)
    expect_equal(dens1(dist, Q(p)), f(p), tolerance = 1e-6)
  }
  expect_equal(cdf(dist, 1, tail = "upper"), 1 - cdf(dist, 1))
  # Mean b - a, and the variance from the covariance of log U and log(1 - U)
  dist <- skew_logistic(1, 1:3)
  expect_equal(mean(dist), 0:2, tolerance = 1e-5)
  expect_equal(variance(dist), 1 + (1:3)^2 + 2 * 1:3 * (pi^2 / 6 - 1), tolerance = 1e-5)
  expect_length(c(dist, dist_normal()), 4)
  # NA if infinite, except when the two halves cancel
  tail <- \(d) dist_from_q(\(p) wakeby(p, 0, 2, 3, 1, d), "W")
  expect_equal(mean(tail(0.9)), 0.5 + 1 / 0.1, tolerance = 1e-4)
  expect_true(is.finite(variance(tail(0.45))))
  expect_equal(variance(dist_from_q(\(p) qt(p, 3), "t")), 3, tolerance = 1e-4)
})

test_that("the methods work for vectors of distributions", {
  dist <- skew_logistic(1, 1:3)
  Q <- \(p, b) log(p) - b * log(1 - p)
  expect_equal(quantile(dist, 0.9), Q(0.9, 1:3))
  expect_equal(quantile(dist, 0.9, tail = "upper"), Q(0.1, 1:3))
  expect_equal(quantile(dist, c(0.1, 0.9))[[3]], Q(c(0.1, 0.9), 3))
  expect_equal(cdf(dist, 1:2)[[2]], cdf(dist[2], 1:2)[[1]])
  expect_equal(cdf(dist, Q(0.3, 1:3)[2])[2], 0.3)
  expect_equal(
    density(dist, 0),
    c(density(dist[1], 0), density(dist[2], 0), density(dist[3], 0))
  )
  expect_length(generate(dist, 2), 3)
  # In combination with others
  both <- dist_mixture(dist[1], dist[2], weights = c(0.5, 0.5))
  expect_equal(cdf(both, 0), mean(cdf(dist[1:2], 0)))
})

test_that("the formulas for L-moments and the rules for combining are correct", {
  # The second L-moment of an Exponential is half the mean
  expect_equal(quad(\(p) (2 * p - 1) * qexp(p), 0, 1), 0.5, tolerance = 1e-6)
  expect_equal(-qexp(1 - p), log(p))
  expect_equal(log(p) + qexp(p), qlogis(p))
  expect_equal(1 / qgamma(1 - p, 3), quantile(dist_inverse_gamma(3, 1), p)[[1]])
  # Changing the probabilities: the largest of 3 Exponential variables
  expect_equal(pexp(qexp(p^(1 / 3)))^3, p)
  # The log-likelihood from the quantile density of the skew logistic
  Q <- \(p) log(p) - 3 * log(1 - p)
  x <- c(-1, 0.5, 4)
  u <- find_cdf(Q)(x)
  expect_equal(
    -sum(log(1 / u + 3 / (1 - u))),
    sum(log(dens1(skew_logistic(1, 3), x))),
    tolerance = 1e-6
  )
})

test_that("the Wakeby distribution is described correctly", {
  expect_equal(wakeby(p, 2, 0, 1, 3, 0.2), 2 + quantile(dist_gpd(0, 3, 0.2), p)[[1]])
  u <- seq(0.0001, 0.9999, length.out = 2000)
  rising <- \(...) all(diff(wakeby(u, 0, ...)) > 0)
  expect_true(rising(-1, 2, 1, 0.3)) # alpha + gamma = 0
  expect_true(rising(1, -0.2, 0.5, 0.3))
  expect_true(rising(1, 2, 0, 0.3))
  expect_false(rising(-1.1, 2, 1, 0.3))
  expect_false(rising(1, 2, -0.1, 0.3))
  # Logarithms when beta or delta is 0
  expect_equal(wakeby(p, 0, 2, 1e-8, 3, 1e-8), -5 * log(1 - p), tolerance = 1e-6)
})

test_that("the special cases of the kappa and Davies distributions are correct", {
  expect_equal(kappa(p, 1, -0.2), quantile(dist_gpd(0, 1, 0.2), p)[[1]])
  expect_equal(
    kappa(p, 1e-8, -0.2),
    quantile(dist_gev(0, 1, 0.2), p)[[1]],
    tolerance = 1e-6
  )
  expect_equal(kappa(p, -1, 1e-8), qlogis(p), tolerance = 1e-6)
  # Log-logistic with shape 1/0.2, multiplied by 5 and moved by -5
  expect_equal(kappa(p, -1, -0.2), 5 * (p / (1 - p))^0.2 - 5)
  expect_equal(
    2 * (1 - p)^-0.4,
    2 + quantile(dist_pareto(shape = 1 / 0.4, scale = 2), p)[[1]]
  )
  # The cdf of the kappa distribution, for both signs of h
  for (h in c(-0.5, 0.7)) {
    expect_equal((1 - h * (1 - 0.3 * kappa(p, h, 0.3))^(1 / 0.3))^(1 / h), p)
  }
  # Moments of the Davies distribution
  davies <- \(p) 2 * p^0.5 / (1 - p)^0.2
  for (r in 1:3) {
    expect_equal(
      integrate(\(p) davies(p)^r, 0, 1)$value,
      2^r * beta(1 + r * 0.5, 1 - r * 0.2),
      tolerance = 1e-4
    )
  }
})

test_that("the statements about the Tukey lambda distribution are correct", {
  q <- \(p, l) (p^l - (1 - p)^l) / l
  f <- \(p, l) 1 / (p^(l - 1) + (1 - p)^(l - 1))
  p <- c(0.001, 0.2, 0.5, 0.7, 0.99)
  expect_equal(f(p, 1.7), 1e-6 / (q(p + 5e-7, 1.7) - q(p - 5e-7, 1.7)), tolerance = 1e-6)
  expect_equal(q(p, 1e-7), qlogis(p), tolerance = 1e-6)
  expect_equal(q(0:1, 3), c(-1, 1) / 3)
  expect_equal(q(p, 1), qunif(p, -1, 1))
  expect_equal(q(p, 2), qunif(p, -1 / 2, 1 / 2))
  # Lowest in the middle for lambda between 1 and 2
  expect_true(all(f(c(0.01, 0.3), 1.2) > f(0.5, 1.2), f(c(0.01, 0.3), 1.9) > f(0.5, 1.9)))
  # The power law, S(x) = (-lambda x)^(1 / lambda)
  expect_equal((0.5 * q(1 - 1e-10, -0.5))^-2, 1e-10, tolerance = 1e-3)
  # Hastings et al. (1947), Table I: the means of the largest of 2, 3 and 7 values
  # of the standardised "special distribution"
  Q <- \(p) q(p, -0.1)
  sd <- sqrt(integrate(\(p) Q(p)^2, 0, 1)$value)
  largest <- sapply(c(2, 3, 7), \(n) {
    integrate(\(p) n * p^(n - 1) * Q(p), 0, 1)$value / sd
  })
  expect_equal(largest, c(0.53493, 0.80240, 1.33506), tolerance = 1e-5)
  # Close to the Normal
  many <- ppoints(1e5)
  expect_equal(mean(q(many, 0.14)^2), 2.11, tolerance = 1e-3)
  expect_lt(max(abs(pnorm(q(many, 0.14), 0, sqrt(2.11)) - many)), 0.001)
})

test_that("the generalised lambda and metalog distributions are described correctly", {
  p <- seq(0.001, 0.999, 0.001)
  # The first version isn't always increasing
  expect_true(any(diff(p^0.5 - (1 - p)^-0.5) < 0))
  # The second always is
  for (l3 in c(-2, -0.5, 0.5, 3)) {
    for (l4 in c(-2, -0.5, 0.5, 3)) {
      expect_true(all(diff((p^l3 - 1) / l3 - ((1 - p)^l4 - 1) / l4) > 0))
    }
  }
  # A metalog with two terms is Logistic
  expect_equal(3 + 2 * qlogis(p), quantile(dist_logistic(3, 2), p)[[1]])
})
