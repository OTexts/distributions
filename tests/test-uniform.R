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
