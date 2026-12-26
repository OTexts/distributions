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
