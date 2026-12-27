# Results in negative-binomial.qmd which are not in the data file

test_that("the parameterisations are correct", {
  mu <- 4
  size <- 2.5
  X <- dist_negative_binomial(size, size / (size + mu))
  expect_equal(mean(X), mu)
  expect_equal(variance(X), mu + mu^2 / size)
  dispersion <- 1 / size
  expect_equal(size / (size + mu), 1 / (1 + dispersion * mu))
  # Shape 3 and rate 0.5 of the Gamma mixture
  X <- dist_negative_binomial(3, 0.5 / 1.5)
  expect_equal(c(mean(X), variance(X)), c(3 / 0.5, 3 * 1.5 / 0.5^2))
  expect_gt(dens1(X, 0), exp(-mean(X)))
})

test_that("successive probabilities have the stated ratio", {
  for (p in entries$`negative-binomial`$tests) {
    f <- dens1(dist_negative_binomial(p$size, p$prob), 0:10)
    expect_equal(f[-1], (p$size + 0:9) * (1 - p$prob) / 1:10 * f[-11])
  }
})

test_that("the estimates of p with a known size are correct", {
  # Based on the total, which has size mn
  x <- 0:5000
  for (total_size in c(1.5, 9)) {
    f <- dens1(dist_negative_binomial(total_size, 0.3), x)
    expect_equal(sum(f * (total_size - 1) / (total_size - 1 + x)), 0.3)
    expect_gt(sum(f * total_size / (total_size + x)), 0.31)
  }
  # The posterior with a Beta(2, 3) prior is proportional to prior times likelihood
  x <- c(4, 0, 7)
  p <- c(0.2, 0.5, 0.7)
  posterior <- sapply(p, \(p) {
    dens1(dist_beta(2, 3), p) * prod(dens1(dist_negative_binomial(1.5, p), x))
  })
  ratio <- posterior / dens1(dist_beta(2 + 3 * 1.5, 3 + sum(x)), p)
  expect_equal(ratio, rep(ratio[1], 3))
})

test_that("sums of Logarithmic variables have the stated distribution", {
  size <- 1.7
  p <- 0.4
  one <- c(0, dens1(dist_logarithmic(1 - p), 1:10))
  convolve11 <- \(f, g) sapply(0:10, \(z) sum(f[0:z + 1] * g[z - 0:z + 1]))
  sums <- Reduce(\(f, i) convolve11(f, one), 1:10, c(1, rep(0, 10)), accumulate = TRUE)
  total <- Reduce(`+`, Map(`*`, sums, dens1(dist_poisson(-size * log(p)), 0:10)))
  expect_equal(total, dens1(dist_negative_binomial(size, p), 0:10))
})

test_that("the probabilities for an urn converge to the Negative Binomial", {
  # The number drawn of one colour is Beta-Binomial
  draws <- 1e7
  size <- 1.5
  b <- 0.6
  x <- 0:5
  urn <- exp(
    lchoose(draws, x) +
      lbeta(size + x, draws * b + draws - x) -
      lbeta(size, draws * b)
  )
  expect_equal(urn, dens1(dist_negative_binomial(size, b / (1 + b)), x), tolerance = 1e-5)
})

test_that("the variance of the estimated probability is correct in large samples", {
  p <- 0.3
  # The total of m counts with size n is Negative Binomial with size mn
  variance_ratio <- \(mn) {
    y <- 0:qnbinom(1 - 1e-14, mn, p)
    f <- dnbinom(y, mn, p)
    estimate <- mn / (mn + y)
    (sum(f * estimate^2) - sum(f * estimate)^2) / (p^2 * (1 - p) / mn)
  }
  expect_equal(variance_ratio(1000), 1, tolerance = 0.005)
  expect_equal(dnbinom(0:6, 3, p), choose(3 + 0:6 - 1, 0:6) * p^3 * (1 - p)^(0:6))
})
