# Results in choosing.qmd

normal_scores <- function(x) pnorm((x - mean(x)) / sd(x))
kolmogorov <- function(u) {
  n <- length(u)
  u <- sort(u)
  sqrt(n) * max(seq(n) / n - u, u - (seq(n) - 1) / n)
}
kolmogorov_upper <- function(x) {
  sapply(x, \(x) 2 * sum((-1)^(0:199) * exp(-2 * (1:200)^2 * x^2)))
}

test_that("the plotting positions are the mean and median of a Beta variable", {
  n <- 20
  i <- 1:n
  X <- dist_beta(i, n + 1 - i)
  expect_equal(mean(X), i / (n + 1))
  expect_equal(median(X), (i - 0.3) / (n + 0.4), tolerance = 0.005)
})

test_that("each point is in the band with probability 0.95, or more if fitted", {
  withr::local_seed(1)
  n <- 155
  i <- seq(n)
  inside <- \(u) mean(u >= qbeta(0.025, i, n + 1 - i) & u <= qbeta(0.975, i, n + 1 - i))
  all_inside <- replicate(2000, {
    x <- sort(rnorm(n))
    c(inside(pnorm(x)), inside(normal_scores(x)), inside(pnorm(x)) == 1)
  }) |>
    rowMeans()
  expect_equal(all_inside[1], 0.95, tolerance = 0.01)
  expect_gt(all_inside[2], 0.99)
  expect_lt(all_inside[3], 0.5)
  exponential <- replicate(2000, {
    x <- sort(rexp(n))
    inside(pexp(x, 1 / mean(x)))
  })
  expect_gt(mean(exponential), 0.97)
})

test_that("the statistics that separate distributions are correct", {
  cv <- \(X) sqrt(variance(X)) / mean(X)
  expect_equal(cv(dist_exponential(3)), 1)
  for (shape in c(0.5, 0.9)) {
    expect_gt(cv(dist_gamma(shape, 2)), 1)
    expect_gt(cv(dist_weibull(shape, 2)), 1)
  }
  for (shape in c(1.1, 4)) {
    expect_lt(cv(dist_gamma(shape, 2)), 1)
    expect_lt(cv(dist_weibull(shape, 2)), 1)
  }
})

test_that("the properties of the Kolmogorov distribution are correct", {
  # The survival function is 1 near zero, where the series converges slowly
  m <- 0.15 + quad(kolmogorov_upper, 0.15, 5)
  expect_equal(m, sqrt(pi / 2) * log(2), tolerance = 1e-6)
  second <- 0.15^2 + quad(\(x) 2 * x * kolmogorov_upper(x), 0.15, 5)
  expect_equal(round(sqrt(second - m^2), 3), 0.260)
  expect_equal(kolmogorov_upper(1.358), 0.05, tolerance = 1e-3)
  k <- 1:100
  density <- \(x) 8 * x * sum((-1)^(k - 1) * k^2 * exp(-2 * k^2 * x^2))
  h <- 1e-5
  slope <- (kolmogorov_upper(0.8 - h) - kolmogorov_upper(0.8 + h)) / (2 * h)
  expect_equal(density(0.8), slope, tolerance = 1e-6)
  # The one-sided version
  x <- c(0.3, 1, 1.5)
  expect_equal(cdf(dist_weibull(2, 1 / sqrt(2)), x)[[1]], 1 - exp(-2 * x^2))
})

test_that("the Kolmogorov statistic is that of ks.test()", {
  x <- withr::with_seed(1, rnorm(30))
  D <- unname(ks.test(x, "pnorm")$statistic)
  expect_equal(kolmogorov(pnorm(x)), sqrt(30) * D)
})

test_that("the Kolmogorov test is affected by estimation and discrete data", {
  withr::local_seed(1)
  n <- 200
  known <- replicate(4000, kolmogorov(runif(n)))
  estimated <- replicate(4000, kolmogorov(normal_scores(rnorm(n))))
  expect_equal(unname(quantile(known, 0.95)), 1.358, tolerance = 0.03)
  expect_equal(unname(quantile(estimated, 0.95)), 0.89, tolerance = 0.03)
  # For counts, the largest distance is at a jump
  discrete <- replicate(4000, {
    x <- rpois(n, 2)
    sqrt(n) * max(abs(ecdf(x)(0:20) - ppois(0:20, 2)))
  })
  expect_lt(mean(discrete > 1.358), 0.03)
})

test_that("the Chi-squared test is reliable with small expected counts", {
  withr::local_seed(1)
  size <- function(expected) {
    n <- sum(expected)
    counts <- rmultinom(5e4, n, expected / n)
    mean(colSums((counts - expected)^2 / expected) > qchisq(0.95, length(expected) - 1))
  }
  for (expected in list(c(1, rep(11, 9)), c(1, 1, rep(14, 7)), rep(2, 10))) {
    expect_equal(size(expected), 0.05, tolerance = 0.2)
  }
})

test_that("estimates from the original data are between the two Chi-squared tests", {
  withr::local_seed(1)
  breaks <- qnorm(1:4 / 5)
  statistic <- replicate(1e4, {
    x <- rnorm(200)
    z <- (x - mean(x)) / sqrt(mean((x - mean(x))^2))
    counts <- tabulate(findInterval(z, breaks) + 1, 5)
    sum((counts - 40)^2 / 40)
  })
  expect_gt(mean(statistic > qchisq(0.95, 2)), 0.06)
  expect_lt(mean(statistic > qchisq(0.95, 4)), 0.04)
})

test_that("the Anderson-Darling test rejects a Lognormal distribution for the rainfall", {
  rain <- read.csv(here::here("data/melbourne_rain.csv"))
  y <- log(rain$rain[rain$month == 2])
  n <- length(y)
  anderson_darling <- function(u) {
    u <- sort(u)
    -n - mean((2 * seq(n) - 1) * (log(u) + log(1 - rev(u))))
  }
  # The sum agrees with the integral in the chapter
  u <- sort(normal_scores(y))
  ends <- c(0, u, 1)
  pieces <- sapply(0:n, \(i) {
    integrate(\(v) (i / n - v)^2 / (v * (1 - v)), ends[i + 1], ends[i + 2])$value
  })
  expect_equal(n * sum(pieces), anderson_darling(u), tolerance = 1e-4)
  simulated <- withr::with_seed(
    1,
    replicate(10000, anderson_darling(normal_scores(rnorm(n))))
  )
  expect_lt(mean(simulated >= anderson_darling(u)), 0.001)
})

test_that("the Shapiro-Wilk test detects more departures than the Lilliefors test", {
  withr::local_seed(1)
  n <- 50
  limit <- quantile(replicate(4000, kolmogorov(normal_scores(rnorm(n)))), 0.95)
  for (simulate in list(\() rt(n, 3), \() rgamma(n, 3), \() runif(n))) {
    detected <- rowMeans(replicate(500, {
      x <- simulate()
      c(kolmogorov(normal_scores(x)) > limit, shapiro.test(x)$p.value < 0.05)
    }))
    expect_gt(detected[2], detected[1])
  }
})

test_that("log-likelihoods for transformed data are converted correctly", {
  x <- c(0.5, 2, 7)
  expect_equal(
    log_likelihood(dist_normal(1, 2), list(log(x))) - sum(log(x)),
    log_likelihood(dist_lognormal(1, 2), list(x))
  )
  # The penalty of BIC is larger than that of AIC
  expect_gt(log(8), 2)
  expect_lt(log(7), 2)
})

test_that("with two separate groups, a QQ plot is steeper than the sd of each group", {
  # The slope at probability p, for a group with sd 1 and weight w below the other
  slope <- \(p, w) dnorm(qnorm(p)) / (w * dnorm(qnorm(p / w)))
  for (w in c(0.05, 0.3, 0.5, 0.9)) {
    expect_true(all(slope(w * seq(0.001, 0.999, by = 0.001), w) > 1))
  }
})
