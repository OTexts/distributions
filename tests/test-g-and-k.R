# Results in g-and-k.qmd which are not in the data files

transform_k <- \(z, g, k, c = 0.8) (1 + c * tanh(g * z / 2)) * z * (1 + z^2)^k
transform_h <- \(z, g, h, c = 0.8) (1 + c * tanh(g * z / 2)) * z * exp(h * z^2 / 2)
slope_k <- function(z, g, k, c = 0.8) {
  (1 + z^2)^k *
    ((1 + c * tanh(g * z / 2)) *
      (1 + (2 * k + 1) * z^2) /
      (1 + z^2) +
      c * g * z / (2 * cosh(g * z / 2)^2))
}
slope_h <- function(z, g, h, c = 0.8) {
  exp(h * z^2 / 2) *
    ((1 + c * tanh(g * z / 2)) * (1 + h * z^2) + c * g * z / (2 * cosh(g * z / 2)^2))
}

test_that("the derivatives of T are correct", {
  z <- c(-3, -0.4, 0, 1.3, 2.5)
  slope <- \(f, ...) (f(z + 1e-5, ...) - f(z - 1e-5, ...)) / 2e-5
  expect_equal(slope_k(z, 1.2, 0.3), slope(transform_k, 1.2, 0.3), tolerance = 1e-7)
  expect_equal(slope_k(z, -2, -0.2), slope(transform_k, -2, -0.2), tolerance = 1e-7)
  expect_equal(slope_h(z, 1.2, 0.3), slope(transform_h, 1.2, 0.3), tolerance = 1e-7)
})

test_that("the statements about valid parameters are correct", {
  z <- c(seq(-30, 30, 0.01), 10^(2:6), -10^(2:6))
  valid_k <- \(g, k, c = 0.8) all(slope_k(z, g, k, c) > 0)
  valid_h <- \(g, h, c = 0.8) all(slope_h(z[abs(z) < 30], g, h, c) > 0)
  g <- c(-10, -2, -0.5, 0, 0.1, 1, 4, 20)
  for (tail in c(0, 0.1, 1)) {
    expect_true(all(purrr::map_lgl(g, valid_k, tail)))
    expect_true(all(purrr::map_lgl(g, valid_h, tail)))
  }
  # The limit for c is about 0.83
  expect_true(all(purrr::map_lgl(g, valid_k, 0, c = 0.833)))
  expect_false(valid_k(4, 0, c = 0.84))
  # Never valid
  expect_false(any(purrr::map_lgl(g, valid_h, -0.05)))
  expect_false(any(purrr::map_lgl(g, valid_k, -0.51)))
  # The safe rule, and exceptions to the rule which are valid
  safe <- \(g) max(-0.5, -0.045 - 0.01 * g^2)
  expect_true(all(purrr::map_lgl(seq(-8, 8, 0.1), \(g) valid_k(g, safe(g)))))
  expect_true(all(purrr::map_lgl(c(-0.49, -0.3, -0.1), \(k) valid_k(0, k))))
  expect_false(valid_k(1, -0.2))
  # Invalid parameters are accepted. If this fails, change "Using distributional"
  expect_no_error(dist_gk(0, 1, 1, -0.2))
})

test_that("the tails are as described", {
  # log P(X > x) for the g-and-k is asymptotic to -{x / (B (1 + c sign(g)))}^{2 / (2k + 1)} / 2
  z <- 1e4
  for (g in c(-0.5, 0, 0.5)) {
    x <- 3 + 2 * transform_k(z, g, 0.7)
    approximation <- -(x / (2 * (1 + 0.8 * sign(g))))^(2 / 2.4) / 2
    expect_equal(
      approximation,
      pnorm(z, lower.tail = FALSE, log.p = TRUE),
      tolerance = 1e-3
    )
  }
  # P(X > x) x^{1/h} for the g-and-h varies slowly, so log P / log x tends to -1/h
  z <- 1e4
  log_x <- log(1.8 * z) + 0.3 * z^2 / 2
  expect_equal(
    pnorm(z, lower.tail = FALSE, log.p = TRUE) / log_x,
    -1 / 0.3,
    tolerance = 1e-4
  )
})

test_that("the moments of the symmetric versions are correct", {
  moment <- \(f, r, ...) quad(\(z) f(z, 0, ...)^r * dnorm(z), -40, 40)
  for (h in c(0, 0.1, 0.2)) {
    m2 <- moment(transform_h, 2, h)
    expect_equal(m2, (1 - 2 * h)^-1.5, tolerance = 1e-6)
    expect_equal(
      moment(transform_h, 4, h) / m2^2 - 3,
      3 * (1 - 2 * h)^3 / (1 - 4 * h)^2.5 - 3,
      tolerance = 1e-6
    )
  }
  expect_equal(moment(transform_k, 2, 0.5), 4, tolerance = 1e-6)
  expect_equal(moment(transform_k, 2, 1), 22, tolerance = 1e-6)
  # With g and k not 0, B can still be the standard deviation
  sd <- \(k) {
    sqrt(
      quad(\(z) transform_k(z, 0.5, k)^2 * dnorm(z), -40, 40) -
        quad(\(z) transform_k(z, 0.5, k) * dnorm(z), -40, 40)^2
    )
  }
  expect_true(sd(-0.04) < 1 && sd(0) > 1)
})

test_that("the skewness measure depends only on g", {
  p <- c(0.6, 0.9, 0.999)
  measure <- function(dist) {
    q <- \(p) quantile(dist, p)[[1]]
    (q(p) + q(1 - p) - 2 * q(0.5)) / (q(p) - q(1 - p))
  }
  expected <- 0.8 * tanh(0.7 * qnorm(p) / 2)
  expect_equal(measure(dist_gk(3, 2, 0.7, 0.4)), expected)
  expect_equal(measure(dist_gh(-1, 5, 0.7, 0.1)), expected)
})

test_that("the number and height of the peaks are as described", {
  z <- seq(-4, 4, 0.001)
  peaks <- function(g, k) {
    f <- dnorm(z) / slope_k(z, g, k)
    list(x = transform_k(z, g, k)[which(diff(sign(diff(f))) < 0) + 1], height = max(f))
  }
  expect_length(peaks(0, -0.16)$x, 1)
  expect_length(peaks(0, -0.17)$x, 2)
  expect_equal(sum(peaks(0, -0.3)$x), 0)
  expect_length(peaks(0, -0.45)$x, 2)
  # Large |g| gives a tall peak
  expect_gt(peaks(4, 0)$height, 10 * dnorm(0))
  expect_lt(abs(peaks(4, 0)$x[1]), 0.5)
})

test_that("the Tukey g-and-h distribution is described correctly", {
  # A Lognormal distribution moved to start at A - B/g, if h = 0
  x <- c(-1.5, 0, 3, 10)
  expect_equal(
    gk::pgh(x, 2, 3, 0.8, 1e-12, type = "tukey"),
    cdf(dist_lognormal(log(3 / 0.8), 0.8), x - (2 - 3 / 0.8))[[1]],
    tolerance = 1e-4
  )
  # The two versions differ, but have the same median
  versions <- purrr::map(c("tukey", "generalised"), \(type) {
    gk::qgh(c(0.5, 0.9), 2, 3, 0.8, 0.1, type = type)
  })
  expect_equal(versions[[1]][1], versions[[2]][1])
  expect_gt(abs(versions[[1]][2] - versions[[2]][2]), 0.1)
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

test_that("the quantile estimators recover the parameters", {
  z <- qnorm(c(0.75, 0.95))
  for (family in c("gk", "gh")) {
    dist <- if (family == "gk") dist_gk(3, 2, -0.6, 0.3) else dist_gh(3, 2, -0.6, 0.3)
    q <- \(z) quantile(dist, pnorm(z))[[1]]
    g <- 2 / z * atanh((q(z) + q(-z) - 2 * q(0)) / (0.8 * (q(z) - q(-z))))
    expect_equal(g, c(-0.6, -0.6))
    log_spread <- log((q(z) - q(-z)) / (2 * z))
    x <- if (family == "gk") log(1 + z^2) else z^2 / 2
    tail <- diff(log_spread) / diff(x)
    expect_equal(tail, 0.3)
    expect_equal(exp(log_spread - tail * x), c(2, 2))
  }
})

test_that("the faults described in the notes are still there", {
  # If this fails, change the notes
  expect_identical(mean(dist_gh(0, 1, 0, 1.2)), 0)
  expect_identical(variance(dist_gh(0, 1, 0, 0.4)), NA_real_)
  expect_identical(mean(dist_gh(0, 1, 0.5, 0.9)), NA_real_)
  dist <- dist_gk(0, 1, 0.5, 0.2)
  z <- seq(-3, 3, 0.1)
  error <- max(abs(cdf(dist, transform_k(z, 0.5, 0.2))[[1]] - pnorm(z)))
  expect_lt(error, 2e-5)
  expect_gt(error, 1e-8)
})
