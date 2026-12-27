# Results in from-data.qmd

x <- c(2, 4, 4, 9, 1)

test_that("a sample has the properties described", {
  X <- dist_sample(list(x))
  expect_equal(cdf1(X, c(0, 4, 8.9, 9)), c(0, 0.8, 0.8, 1))
  expect_equal(mean(X), mean(x))
  expect_equal(variance(X), var(x))
  p <- c(0.1, 0.4, 0.41, 0.5)
  expect_equal(quantile(X, p, type = 1)[[1]], sort(x)[ceiling(5 * p)])
  expect_equal(quantiles(X, (0:4) / 4), sort(x))
  expect_equal(density(X, 4), density(x, from = 4, to = 4, n = 1)$y)
  expect_equal(unlist(generate(X - X, 10)), rep(0, 10))
  expect_equal(mean(X * dist_sample(list(5:1))), mean(x * 5:1))
  pairs <- dist_sample(list(cbind(x, 5:1)))
  expect_equal(as.numeric(mean(pairs)), c(mean(x), 3))
})

test_that("the simultaneous band and the median interval have the right coverage", {
  expect_equal(sqrt(log(2 / 0.05) / 2), 1.358, tolerance = 1e-3)
  withr::local_seed(1)
  n <- 30
  error <- replicate(5000, max(abs(ppoints(n, 0.5) - sort(runif(n)))) + 0.5 / n)
  expect_lt(mean(error > 1.358 / sqrt(n)), 0.05)
  # The interval for any quantile, from the Beta distribution of an order statistic
  for (p in c(0.2, 0.5)) {
    r <- qbinom(0.025, n, p)
    s <- qbinom(0.975, n, p)
    coverage <- pbeta(p, r, n - r + 1) - pbeta(p, s + 1, n - s)
    expect_equal(coverage, sum(dbinom(r:s, n, p)))
    expect_gte(coverage, 0.95)
  }
})

test_that("type 8 quantiles are approximately median-unbiased", {
  withr::local_seed(1)
  below <- \(type) {
    mean(replicate(10000, quantile(rexp(20), 0.75, type = type) <= qexp(0.75)))
  }
  expect_equal(below(8), 0.5, tolerance = 0.03)
  expect_gt(below(7), below(8) + 0.03)
  # Long and short eruptions alternate
  expect_lt(cor(faithful$eruptions[-1], faithful$eruptions[-272]), -0.5)
})

test_that("a kernel density estimate is a mixture of Normal distributions", {
  h <- 0.7
  at <- c(1, 3, 8)
  mixture <- sapply(at, \(a) mean(dnorm(a, x, h)))
  smooth <- weird::dist_kde(x, h = h)
  expect_equal(dens1(smooth, at), mixture, tolerance = 1e-3)
  expect_equal(mean(smooth), mean(x))
  expect_equal(variance(smooth), mean((x - mean(x))^2) + h^2)
  # Exponentiating an estimate for the logarithms leaves nothing below zero
  logs <- weird::dist_kde(log(x), h = h)
  expect_equal(cdf(exp(logs), 0), 0)
  expect_equal(cdf(exp(logs), 3), cdf(logs, log(3)))
})

test_that("the bandwidths are those described", {
  e <- faithful$eruptions
  n <- length(e)
  expect_equal(weird::kde_bandwidth(e, "plugin"), bw.SJ(e))
  expect_equal(
    weird::kde_bandwidth(e),
    1.059 * robustbase::Qn(e) * n^(-1 / 5),
    tolerance = 1e-3
  )
  expect_equal(bw.nrd0(e), 0.9 * min(sd(e), IQR(e) / 1.34) * n^(-1 / 5))
})

test_that("dist_density() interpolates and rescales", {
  expect_warning(X <- dist_density(list(0:2), list(c(0, 3, 0))), "standardising")
  expect_no_warning(dist_density(list(0:2), list(c(0, 1.005, 0))))
  expect_equal(dens1(X, c(-1, 0.5, 1, 3)), c(0, 0.5, 1, 0))
  expect_equal(cdf1(X, c(0.5, 1, 3)), c(0.125, 0.5, 1))
  expect_equal(c(mean(X), variance(X)), c(1, 1 / 6))
})

test_that("distributions from quantiles have the properties described", {
  values <- list(c(12, 15, 18, 22, 28))
  p <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  Q <- dist_quantile(values, list(p))
  others <- c(dist_percentile(values, list(100 * p)), dist_cdf(values, list(p)))
  for (X in list(Q, others[1], others[2])) {
    expect_equal(quantiles(X, c(0.05, 0.4, 0.95)), c(NA, 16.8, NA))
    expect_equal(cdf1(X, c(5, 20, 30)), c(NA, 0.625, NA))
    simulated <- withr::with_seed(1, generate(X, 1e4)[[1]])
    expect_true(all(simulated >= 12 & simulated <= 28))
    expect_equal(mean(simulated < 18), 0.5, tolerance = 0.03)
    # Change the table in the chapter if these are fixed
    expect_true(is.na(variance(X)))
    values_differ <- withr::with_seed(1, density(X, 18) != density(X, 18))
    expect_true(values_differ)
  }
  # The mean of the straight lines is 3, but a spline is used
  X <- dist_quantile(list(c(0, 1, 10)), list(c(0, 0.5, 1)))
  expect_equal(mean(X), 7 / 3)
})

test_that("the Kaplan-Meier estimate and its variance are correct", {
  treated <- subset(MASS::gehan, treat == "6-MP")
  km <- summary(survival::survfit(survival::Surv(time, cens) ~ 1, treated))
  t <- sort(unique(treated$time[treated$cens == 1]))
  d <- sapply(t, \(t) sum(treated$time == t & treated$cens == 1))
  # Those censored at the same time are still at risk
  n <- sapply(t, \(t) sum(treated$time >= t))
  S <- cumprod(1 - d / n)
  expect_equal(km$time, t)
  expect_equal(km$surv, S)
  expect_equal(km$std.err^2, S^2 * cumsum(d / (n * (n - d))))
  expect_equal(max(treated$time), 35)
  X <- dist_cdf(list(c(0, t)), list(c(0, 1 - S)))
  steps <- sapply(c(0.25, 0.5), \(p) t[1 - S >= p][1])
  expect_equal(steps, c(13, 23))
  expect_true(all(quantiles(X, c(0.25, 0.5)) < steps))
  expect_lt(mean(X), 0) # an impossible value, from extending the curve
  # Without censoring, it is one minus the empirical cdf
  control <- subset(MASS::gehan, treat == "control")
  km <- summary(survival::survfit(survival::Surv(time, cens) ~ 1, control))
  expect_equal(km$surv, 1 - ecdf(control$time)(km$time))
})
