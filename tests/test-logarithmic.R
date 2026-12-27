# Results in logarithmic.qmd which are not in the data file

mu <- \(p) -p / ((1 - p) * log1p(-p))

test_that("the parameterisations are correct", {
  p <- 0.7
  odds <- p / (1 - p)
  expect_equal(mean(dist_logarithmic(p)), odds / log(1 + odds))
  # The index of diversity, with N = 200 individuals
  alpha <- 200 * (1 - p) / p
  expect_equal(p, 200 / (200 + alpha))
  expect_equal(200 / mu(p), alpha * log(1 + 200 / alpha))
})

test_that("successive probabilities have the stated ratio", {
  f <- dens1(dist_logarithmic(0.7), 1:10)
  expect_equal(f[-1] / f[-10], 0.7 * 1:9 / 2:10)
})

test_that("the ratio of the variance to the mean is correct", {
  ratio <- \(p) variance(dist_logarithmic(p)) / mean(dist_logarithmic(p))
  p <- c(0.1, 0.5, 0.9)
  expect_equal(ratio(p), 1 / (1 - p) - mu(p))
  expect_equal(ratio(1 - exp(-1)), 1)
  expect_lt(ratio(0.63), 1)
  expect_gt(ratio(0.64), 1)
})

test_that("the ends of the range of p are described correctly", {
  expect_equal(dens1(dist_logarithmic(1e-7), 1), 1, tolerance = 1e-6)
  dists <- dist_logarithmic(1 - 10^-(1:5))
  expect_true(all(
    diff(mean(dists)) > 0,
    diff(variance(dists)) > 0,
    diff(median(dists)) > 0
  ))
  # The median grows like the square root of 1 / (1 - p)
  q <- 10^-(4:6)
  expect_equal(
    median(dist_logarithmic(1 - q)),
    exp(digamma(1)) / sqrt(q),
    tolerance = 0.01
  )
})

test_that("each doubling has about the same probability", {
  p <- 1 - 1e-6
  X <- dist_logarithmic(p)
  octave <- \(x) sum(dens1(X, x:(2 * x - 1)))
  expect_equal(
    sapply(c(10, 100, 1000), octave),
    rep(-log(2) / log(1 - p), 3),
    tolerance = 0.04
  )
})

test_that("thinning multiplies the odds", {
  p <- 0.8
  r <- 0.3
  kept <- r * p / (1 - p + r * p)
  expect_equal(kept / (1 - kept), r * p / (1 - p))
  # The expected index of diversity is unchanged
  alpha <- \(individuals, p) individuals * (1 - p) / p
  expect_equal(alpha(r * 1000, kept), alpha(1000, p))
})

test_that("the factorial moments are correct", {
  p <- 0.6
  f <- dens1(dist_logarithmic(p), 1:300)
  for (r in 1:4) {
    falling <- sapply(1:300, \(x) prod(x - 0:(r - 1)))
    expect_equal(sum(f * falling), -factorial(r - 1) / log(1 - p) * (p / (1 - p))^r)
  }
})

test_that("the estimates are correct", {
  source_chunk("logarithmic", "fit-logarithmic")
  x <- c(1, 1, 1, 2, 5, 1, 3)
  p <- parameters(fit_logarithmic(x))$p
  expect_equal(mu(p), mean(x))
  log_lik <- \(p) sum(density(dist_logarithmic(p), x, log = TRUE)[[1]])
  best <- optimize(log_lik, c(0.01, 0.99), maximum = TRUE, tol = 1e-8)$maximum
  expect_equal(p, best, tolerance = 1e-5)
  # The information is the variance of x, divided by p^2
  p <- 0.6
  information <- sum(
    dens1(dist_logarithmic(p), 1:300) * (1:300 / p + 1 / ((1 - p) * log(1 - p)))^2
  )
  expect_equal(information, variance(dist_logarithmic(p)) / p^2)
  # Without iteration
  expect_equal(1 - dens1(dist_logarithmic(p), 1) / mu(p), p)
  # If all observations are 1, the likelihood is largest at p = 0
  f1 <- sapply(c(0.001, 0.01, 1:9 / 10, 0.99), \(p) dens1(dist_logarithmic(p), 1))
  expect_true(all(diff(f1) < 0))
})

test_that("the efficiency of the simple estimate is correct", {
  # By the delta method, from the covariance matrix of the proportion of ones and the mean
  efficiency <- \(p) {
    f1 <- dens1(dist_logarithmic(p), 1)
    m <- mu(p)
    v <- variance(dist_logarithmic(p))
    covariance <- matrix(c(f1 * (1 - f1), f1 * (1 - m), f1 * (1 - m), v), 2)
    gradient <- c(-1 / m, f1 / m^2)
    (p^2 / v) / drop(gradient %*% covariance %*% gradient)
  }
  expect_equal(round(efficiency(0.1), 2), 0.98)
  expect_equal(round(efficiency(0.9), 2), 0.74)
})

test_that("cdf() is wrong between integers", {
  # The fault described in the notes. If this fails, delete the note, and the exception
  # for this distribution in tests/test-facts.R
  X <- dist_logarithmic(0.5)
  expect_equal(cdf(X, 1.5), cdf(X, 2))
  expect_equal(cdf(X, 1), 0.5 / log(2))
})

test_that("the JavaScript agrees with sums for extreme parameters", {
  skip_if(Sys.which("node") == "", "node is not installed")
  # From long sums, starting with the smallest terms
  total <- \(p, x) sum(rev(p^(1:x) / 1:x)) / -log1p(-p)
  p <- 1 - 1e-7
  x <- c(500, 2000, 1e6)
  js <- evaluate_js("logarithmic", list(prob = p), x)
  expect_equal(js$cdf, sapply(x, total, p = p), tolerance = 1e-9)
  js <- evaluate_js("logarithmic", list(prob = 1e-6), 1:3)
  expect_equal(js$survival[1:2] / c(1e-6 / 2, 1e-12 / 3), c(1, 1), tolerance = 1e-5)
  expect_equal(js$sd, sqrt(1e-6 / 2), tolerance = 1e-5)
})
