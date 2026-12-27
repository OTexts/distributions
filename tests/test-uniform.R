# Results in uniform.qmd which are not in the data file

test_that("the unbiased estimators are correct", {
  # The smallest and largest of n variables on (0, 1) have these means
  n <- 7
  smallest <- 1 / (n + 1)
  largest <- n / (n + 1)
  expect_equal(smallest - (largest - smallest) / (n - 1), 0)
  expect_equal(largest + (largest - smallest) / (n - 1), 1)
  # Interval for b when a = 0, where the largest divided by b is Beta(n, 1)
  expect_equal(1 - cdf1(dist_beta(n, 1), 0.05^(1 / n)), 0.95)
})

test_that("the density of a sum in JavaScript is correct", {
  skip_if(Sys.which("node") == "", "node is not installed")
  script <- "import { uniformSumPdf } from './js/distributions.js';
    console.log(JSON.stringify([1, 2, 3, 20].map((n) =>
      [0.1, 0.3, 0.5, 0.8].map((q) => uniformSumPdf(n * q, n)))))"
  output <- withr::with_dir(
    here::here(),
    system2("node", c("--input-type=module", "-"), input = script, stdout = TRUE)
  )
  # By inverting the characteristic function
  exact <- \(x, n) {
    quad(\(t) (sin(t / 2) / (t / 2))^n * cos(t * (x - n / 2)), 0, 400) / pi
  }
  densities <- jsonlite::fromJSON(output)
  q <- c(0.1, 0.3, 0.5, 0.8)
  expect_equal(densities[1, ], rep(1, 4))
  expect_equal(densities[2, ], 1 - abs(2 * q - 1))
  expect_equal(densities[3, ], sapply(3 * q, exact, n = 3), tolerance = 1e-4)
  expect_equal(densities[4, ], sapply(20 * q, exact, n = 20), tolerance = 1e-7)
})

test_that("results for the log-uniform distribution are correct", {
  X <- exp(dist_uniform(log(2), log(50)))
  expect_equal(dens1(X, c(3, 20)), 1 / (c(3, 20) * log(25)))
  expect_equal(quad(\(x) x / (x * log(25)), 2, 50), 48 / log(25))
  digits <- log10(1 + 1 / 1:9)
  expect_equal(sum(digits), 1)
  expect_equal(round(digits[c(1, 9)], 2), c(0.30, 0.05))
})

test_that("the midrange has the variance given, and is better than the mean if n > 2", {
  # Var(smallest) + Var(largest) + 2 Cov, for n variables on (0, 1)
  midrange <- \(n) (2 * n + 2) / ((n + 1)^2 * (n + 2)) / 4
  n <- 1:20
  expect_equal(midrange(n), 1 / (2 * (n + 1) * (n + 2)))
  # Independently, by integrating over the joint density of the two extremes
  second_moment <- quad(
    \(y) {
      sapply(y, \(y) {
        quad(\(x) ((x + y) / 2)^2 * 5 * 4 * (y - x)^3, 0, y)
      })
    },
    0,
    1
  )
  expect_equal(second_moment - 1 / 4, midrange(5))
  expect_equal(midrange(1:2), 1 / (12 * 1:2))
  expect_true(all(midrange(3:20) < 1 / (12 * 3:20)))
})

test_that("moment estimators are much less accurate in large samples", {
  withr::local_seed(1)
  x <- matrix(runif(50 * 5000), nrow = 50)
  largest <- apply(x, 2, max)
  moment <- colMeans(x) + sqrt(3) * apply(x, 2, sd)
  unbiased <- largest + (largest - apply(x, 2, min)) / 49
  expect_gt(mean((moment - 1)^2), 5 * mean((unbiased - 1)^2))
  expect_gt(mean(moment < largest), 0.1)
})

test_that("a log-uniform variable is equally likely to have each order of magnitude", {
  X <- exp(dist_uniform(log(1), log(1000)))
  expect_equal(diff(cdf1(X, 10^(0:3))), rep(1 / 3, 3))
  # First digits
  first <- sapply(1:9, \(d) sum(cdf1(X, (d + 1) * 10^(0:2)) - cdf1(X, d * 10^(0:2))))
  expect_equal(first, log10(1 + 1 / 1:9))
})

test_that("1 - U is Uniform on (0, 1)", {
  p <- c(0.1, 0.4, 0.8)
  U <- dist_uniform(0, 1)
  expect_equal(1 - cdf1(U, 1 - p), cdf1(U, p))
})

test_that("n events of a Poisson process are at independent Uniform times", {
  # The number in part of the interval, given n events in total, is Binomial
  k <- 0:5
  expect_equal(
    dpois(k, 2 * 0.3) * dpois(5 - k, 2 * 0.7) / dpois(5, 2),
    dens1(dist_binomial(5, 0.3), k)
  )
})

test_that("the range of n Uniform values is Beta(n - 1, 2)", {
  # Integrate over the smallest value
  r <- c(0.2, 0.5, 0.9)
  for (n in c(2, 3, 7)) {
    cdf_range <- \(r) {
      quad(\(u) n * (pmin(u + r, 1) - u)^(n - 1), 0, 1 - r) +
        quad(\(u) n * (1 - u)^(n - 1), 1 - r, 1)
    }
    expect_equal(sapply(r, cdf_range), cdf1(dist_beta(n - 1, 2), r))
  }
})
