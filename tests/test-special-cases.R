# Claims in special-cases.qmd. Those about distributional describe version
# 0.9.0.9000: if one of them fails, the package has changed, so check the text

test_that("results for a degenerate distribution are as described", {
  dist <- dist_degenerate(5)
  expect_equal(cdf1(dist, c(4.9, 5, 5.1)), c(0, 1, 1))
  expect_equal(dens1(dist, c(4.9, 5)), c(0, 1))
  expect_equal(quantile(dist, c(0.1, 0.9))[[1]], c(5, 5))
  expect_equal(c(mean(dist), median(dist), variance(dist)), c(5, 5, 0))
  expect_equal(c(skewness(dist), kurtosis(dist)), c(NA_real_, NA_real_))
  expect_error(hdr(dist, 95))
  date <- as.Date("2026-01-01")
  expect_equal(mean(dist_degenerate(date)), date)
  expect_equal(mean(dist_degenerate("a")), "a")
  expect_equal(mean(dist_degenerate(factor("a"))), factor("a"))
  expect_equal(cdf(dist_degenerate(date), date + 1), 1)
  expect_error(cdf(dist_degenerate("a"), "a"), "ordered")
  expect_equal(mean(dist_degenerate(list(c(1, 2)))), rbind(1:2))
})

test_that("a Normal distribution converges to a degenerate one", {
  p <- unlist(cdf(dist_normal(2, 1e-8), c(1.999, 2, 2.001)))
  expect_equal(p, c(0, 0.5, 1))
  expect_equal(dens1(dist_binomial(3, 1), 0:3), c(0, 0, 0, 1))
})

test_that("inflated distributions and shifts are as described", {
  G <- dist_gamma(3, 1)
  mixture <- dist_mixture(dist_degenerate(0), G, weights = c(0.3, 0.7))
  inflated <- dist_inflated(G, prob = 0.3)
  expect_equal(cdf1(mixture, 0:3), cdf1(inflated, 0:3))
  expect_equal(quantile(inflated, 0.2), 0)
  expect_gt(quantile(mixture, 0.2), 0)
  exact <- pgamma(1:4 - 1.5, 3)
  expect_equal(cdf1(G + 1.5, 1:4), exact)
  approximate <- cdf1(G + dist_degenerate(1.5), 1:4)
  expect_equal(approximate, exact, tolerance = 0.01)
  expect_false(isTRUE(all.equal(approximate, exact, tolerance = 1e-5)))
})

test_that("missing distributions are handled as described", {
  dist <- c(dist_normal(10, 2), NA)
  expect_equal(is.na(dist), c(FALSE, TRUE))
  expect_equal(mean(dist), c(10, NA))
  expect_equal(mean(dist, na.rm = TRUE), c(10, NA))
  expect_length(dist[!is.na(dist)], 1)
  expect_true(is.na(sum(dist)))
  missing <- dist_missing(2)
  for (f in c(mean, variance, median, skewness, \(d) cdf(d, 1), \(d) density(d, 1))) {
    expect_true(all(is.na(f(missing))))
  }
  expect_true(all(is.na(missing + 1)))
  expect_true(is.na(dist_missing() + dist_normal(0, 1)))
  expect_error(hdr(missing, 95))
  expect_false(is.na(dist_normal(NA, 1)))
  expect_equal(mean(dist_normal(NA, 1)), NA_real_)
})

test_that("dist_wrap() uses functions from a package", {
  dist <- dist_wrap("llogis", shape = 3, scale = 2, package = asNamespace("actuar"))
  expect_equal(mean(dist), (2 * pi / 3) / sin(pi / 3), tolerance = 1e-5)
  expect_equal(cdf(dist, 2), 0.5)
  # The package must be attached if it is given by name
  expect_error(dist_wrap("nnet", package = "nnet"), "not attached")
  expect_error(skewness(dist), "no applicable method")
  expect_error(kurtosis(dist), "no applicable method")
})

test_that("limits of dist_wrap() are as described", {
  # Without the r function. ptukey() and qtukey() are the only functions in base R
  expect_error(cdf(dist_wrap("tukey", nmeans = 3, df = 10), 3), "rtukey")
  dnew <- dpois
  pnew <- ppois
  qnew <- qpois
  expect_error(density(dist_wrap("new", 3), 1), "rnew")
  # Whole numbers stored as doubles
  rnew <- \(n, lambda) as.numeric(rpois(n, lambda))
  new <- dist_wrap("new", 3)
  expect_equal(density(new, 1), dpois(1, 3))
  expect_lt(suppressWarnings(mean(new)), 0.01)
  # Approximate for a discrete distribution
  poisson <- dist_wrap("pois", lambda = 3)
  expect_equal(mean(poisson), 3, tolerance = 1e-3)
  expect_false(isTRUE(all.equal(mean(poisson), 3)))
  expect_equal(mean(dist_wrap("cauchy")), 0)
  expect_equal(
    cdf(dist_wrap("norm", 0, 1), 20, tail = "upper"),
    pnorm(20, lower.tail = FALSE)
  )
  expect_no_error(dist_wrap("nosuchname", 1))
})

test_that("the functions for the Gompertz distribution are correct", {
  # Run the code in the chapter
  chapter <- readLines(here::here("special-cases.qmd"))
  chunk <- function(label) {
    start <- which(chapter == paste("#| label:", label)) + 1
    end <- start + which(chapter[-(1:start)] == "```")[1] - 1
    parse(text = chapter[start:end])
  }
  env <- new.env(parent = globalenv())
  invisible(eval(chunk("gompertz"), env))
  a <- 2e-5
  b <- 0.1
  x <- c(10, 65, 90)
  expect_equal(env$dgompertz(x, a, b), a * exp(b * x) * (1 - env$pgompertz(x, a, b)))
  expect_equal(quad(\(x) env$dgompertz(x, a, b), 0, 90), env$pgompertz(90, a, b))
  expect_equal(env$qgompertz(env$pgompertz(x, a, b), a, b), x)
  # The mean is exp(a / b) E1(a / b) / b
  mean <- exp(a / b) * expint::expint_E1(a / b) / b
  expect_equal(mean(env$lifetime), mean, tolerance = 1e-6)
  survivors <- 65 +
    quad(\(x) 1 - env$pgompertz(x, a, b), 65, 200) /
      (1 - env$pgompertz(65, a, b))
  expect_equal(mean(env$at_65), survivors, tolerance = 1e-5)
  # The most common age
  expect_equal(
    optimize(\(x) env$dgompertz(x, a, b), c(50, 110), maximum = TRUE)$maximum,
    log(b / a) / b,
    tolerance = 1e-4
  )

  # The new type of distribution
  withr::defer({
    rm(list = methods, envir = globalenv())
  })
  methods <- paste0(c("format", "density", "cdf", "quantile"), ".dist_gompertz")
  eval(chunk("gompertz"), globalenv())
  withr::defer(
    rm(
      list = c(paste0(c("d", "p", "q", "r"), "gompertz"), "lifetime", "at_65"),
      envir = globalenv()
    )
  )
  utils::capture.output(eval(chunk("new-type"), globalenv()))
  withr::defer(rm(list = c("dist_gompertz", "lifetimes"), envir = globalenv()))
  dist <- globalenv()$lifetimes
  expect_equal(mean(dist)[1], mean, tolerance = 1e-6)
  expect_equal(variance(dist)[1], variance(env$lifetime), tolerance = 1e-5)
  expect_equal(cdf(dist, 80, tail = "upper")[1], 1 - env$pgompertz(80, a, b))
  expect_length(generate(dist, 2), 2)
})
