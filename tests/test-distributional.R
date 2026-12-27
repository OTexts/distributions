# Statements in distributional.qmd about how the package behaves

dist <- c(dist_normal(10, 2), dist_gamma(3, 1), dist_poisson(4))

test_that("the form of the values gives the form of the result", {
  expect_equal(cdf(dist, 3), c(pnorm(3, 10, 2), pgamma(3, 3), ppois(3, 4)))
  expect_equal(
    cdf(dist, c(3, 5)),
    list(pnorm(c(3, 5), 10, 2), pgamma(c(3, 5), 3), ppois(c(3, 5), 4))
  )
  expect_equal(
    cdf(dist, list(paired = c(8, 2, 5), fixed = 3)),
    data.frame(
      paired = c(pnorm(8, 10, 2), pgamma(2, 3), ppois(5, 4)),
      fixed = cdf(dist, 3)
    ),
    ignore_attr = "class"
  )
  expect_error(cdf(dist, list(1:2)), "recycle")
  expect_error(dist_normal(1:3, 1:2), "recycle")
  expect_type(generate(dist, 1), "list")
  expect_equal(covariance(dist), variance(dist))
  expect_error(sd(dist))
})

test_that("base R functions have the equivalents given", {
  normal <- dist_normal(10, 2)
  expect_equal(density(normal, 11), dnorm(11, 10, 2))
  expect_equal(cdf(normal, 11), pnorm(11, 10, 2))
  expect_equal(cdf(normal, 11, tail = "upper"), pnorm(11, 10, 2, lower.tail = FALSE))
  expect_equal(quantile(normal, 0.3), qnorm(0.3, 10, 2))
  expect_equal(1 - cdf(dist_normal(0, 1), 10), 0)
  expect_equal(
    cdf(dist_normal(0, 1), 10, tail = "upper") / pnorm(-10),
    1
  )
})

test_that("arithmetic and comparisons treat distributions as independent", {
  expect_true(3 + 2 * dist_normal(10, 2) == dist_normal(23, 4))
  expect_true(exp(dist_normal(0, 1)) == dist_lognormal(0, 1))
  expect_true(dist_normal(10, 2) - dist_normal(10, 2) == dist_normal(0, sqrt(8)))
  gamma <- dist_gamma(3, 1)
  expect_equal(variance(gamma - gamma), 6)
  expect_equal(family(gamma > 5), "bernoulli")
  expect_equal(mean(gamma > dist_exponential(1)), 1 - 1 / 2^3, tolerance = 1e-6)
  exact <- integrate(\(y) pgamma(5 - y, 3) * dexp(y, 0.5), 0, 5)$value
  expect_equal(cdf(gamma + dist_exponential(0.5), 5), exact, tolerance = 1e-5)
})

test_that("missing and invalid values are handled as described", {
  with_missing <- c(dist_normal(10, 2), NA)
  expect_equal(mean(with_missing), c(10, NA))
  expect_equal(is.na(with_missing), c(FALSE, TRUE))
  expect_false(is.na(dist_normal(NA, 1)))
  expect_equal(mean(dist_normal(NA, 1)), NA_real_)
  expect_no_error(dist_logistic(0, -1))
  expect_warning(density(dist_logistic(0, -1), 1), "NaN")
})

test_that("results described as approximate or exact are", {
  expect_equal(mean(sqrt(dist_chisq(3))), 1.588, tolerance = 1e-3)
  expect_equal(sqrt(2) * gamma(2) / gamma(1.5), 1.596, tolerance = 1e-3)
  expect_equal(mean(1 / dist_exponential(1)), 2, tolerance = 1e-6)
  expect_equal(median(sqrt(dist_chisq(3))), sqrt(qchisq(0.5, 3)))
  # The sum of two Cauchy variables, with no warning
  expect_no_warning(p <- cdf(dist_cauchy(0, 1) + dist_cauchy(0, 1), 2))
  expect_lt(p, 0.6)
  expect_equal(cdf(dist_cauchy(0, 2), 2), 0.75)
  expect_equal(
    density(dist_poisson(2) + dist_poisson(3), 0:12)[[1]],
    dpois(0:12, 5),
    tolerance = 1e-8
  )
  # Means of discrete truncated distributions are averages over quantiles
  truncated <- mean(dist_truncated(dist_poisson(1), upper = 3))
  expect_equal(truncated, 0.9375, tolerance = 1e-3)
  expect_false(isTRUE(all.equal(truncated, 0.9375, tolerance = 1e-5)))
})

test_that("dist_wrap() gives the mean of the Log-logistic distribution", {
  dist <- dist_wrap("llogis", shape = 3, scale = 2, package = asNamespace("actuar"))
  expect_equal(mean(dist), (2 * pi / 3) / sin(pi / 3), tolerance = 1e-5)
})

test_that("other limits of the functions are as described", {
  # Logarithms of probabilities
  expect_equal(cdf(dist, 5, log = TRUE), log(cdf(dist, 5)))
  expect_equal(quantile(dist, log(0.3), log = TRUE), quantile(dist, 0.3))
  # Several sizes, in a list
  expect_equal(dim(hilo(dist, list(80, 95))), c(3, 2))
  expect_equal(dim(hdr(dist, list(80, 95))), c(3, 2))
  expect_error(density(dist_studentized_range(3, 10, 1), 1))
  expect_equal(mean(sum(dist)), sum(mean(dist)))
  gamma <- dist_gamma(3, 1)
  expect_error(gamma * dist_exponential(1), "not supported")
  expect_error(gamma / dist_exponential(1), "not supported")
  expect_equal(mean(2 * gamma + 1), 7)
  expect_equal(variance(2 * gamma + 1), 12)
  # Small upper tail probabilities of sums
  expect_equal(cdf(gamma + gamma, 60, tail = "upper"), 0)
  expect_gt(pgamma(60, 6, lower.tail = FALSE), 0)
  sum_poisson <- dist_poisson(2) + dist_poisson(3)
  expect_equal(quantile(sum_poisson, 1:9 / 10)[[1]], qpois(1:9 / 10, 5))
})

test_that("numerical integration and hdr() fail in the cases given", {
  expect_no_warning(m <- mean(dist_wrap("norm", mean = 1000, sd = 1)))
  expect_lt(m, 1)
  # The density of Beta(0.5, 0.5) is lowest in the middle of this interval
  beta <- dist_beta(0.5, 0.5)
  region <- format(hdr(beta, 80))
  interval <- hilo(beta, 80)
  expect_equal(
    as.numeric(stringr::str_extract(region, "0\\.\\d+")),
    interval$lower,
    tolerance = 1e-5
  )
  expect_lt(density(beta, 0.5), density(beta, interval$lower / 2))
})

# Quarto leaves out the Observable runtime from a page with no ojs cell, and live
# R cells then don't appear
test_that("the page has what the live R cell needs", {
  chapter <- readLines(here::here("distributional.qmd"))
  expect_in(
    c("```{webr}", "```{ojs}", "{{< include _extensions/r-wasm/live/_knitr.qmd >}}"),
    chapter
  )
})
