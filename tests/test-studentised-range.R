# Results in studentised-range.qmd which are not in the data file

test_that("the table of critical values is correct", {
  k <- c(2:6, 10, 20)
  expected <- rbind(
    c(3.635, 4.602, 5.218, 5.673, 6.033, 6.995, 8.208),
    c(3.151, 3.877, 4.327, 4.654, 4.912, 5.598, 6.467),
    c(2.950, 3.578, 3.958, 4.232, 4.445, 5.008, 5.714),
    c(2.829, 3.399, 3.737, 3.977, 4.163, 4.646, 5.241),
    c(2.772, 3.314, 3.633, 3.858, 4.030, 4.474, 5.012)
  )
  df <- c(5, 10, 20, 60)
  for (i in 1:4) {
    values <- purrr::map_dbl(k, \(k) quantiles(dist_studentized_range(k, df[i], 1), 0.95))
    expect_equal(round(values, 3), expected[i, ])
  }
  limit <- purrr::map_dbl(k, \(k) {
    uniroot(\(w) normal_range(w, k) - 0.95, c(1, 9), tol = 1e-10)$root
  })
  expect_equal(round(limit, 3), expected[5, ])
})

test_that("the means of the range are correct", {
  means <- purrr::map_dbl(c(2, 3, 5, 10), \(k) quad(\(w) 1 - normal_range(w, k), 0, 20))
  expect_equal(round(means, 3), c(1.128, 1.693, 2.326, 3.078))
})

test_that("the cdf of the range and the density of S are correct", {
  # The range of 2 is |N(0, 2)|, and the density is the slope of the cdf
  w <- c(0.1, 1, 3)
  expect_equal(normal_range(w, 2), 2 * pnorm(w / sqrt(2)) - 1)
  expect_equal(
    (normal_range(w + 1e-4, 5) - normal_range(w - 1e-4, 5)) / 2e-4,
    normal_range_density(w, 5),
    tolerance = 1e-6
  )
  s <- c(0.3, 1, 1.7)
  nu <- 7
  expect_equal(
    nu^(nu / 2) * s^(nu - 1) * exp(-nu * s^2 / 2) / (2^(nu / 2 - 1) * gamma(nu / 2)),
    2 * nu * s * dchisq(nu * s^2, nu)
  )
})

test_that("the quantiles for two means are correct", {
  p <- c(0.05, 0.5, 0.95, 0.999)
  expect_equal(
    quantiles(dist_studentized_range(2, 7, 1), p),
    sqrt(2) * qt((1 + p) / 2, 7),
    tolerance = 1e-6
  )
})

test_that("the approximation for the upper tail is correct", {
  for (m in c(1, 3)) {
    k <- 4
    nu <- 5
    moment <- quad(\(w) nu * w^(nu - 1) * (1 - normal_range(w, k)^m), 0, 20)
    constant <- nu^(nu / 2 - 1) * moment / (2^(nu / 2 - 1) * gamma(nu / 2))
    x <- 500
    # The density is the derivative of the approximation
    expect_equal(
      dens1(dist_studentized_range(k, nu, m), x),
      constant * nu * x^(-nu - 1),
      tolerance = 1e-3
    )
  }
})

test_that("the family-wise error rate is correct", {
  # Simulated two-sided t tests for all pairs of 5 groups of 7
  set.seed(1)
  rejected <- replicate(4000, {
    x <- matrix(rnorm(35), 7)
    s <- sqrt(mean(apply(x, 2, var)))
    diff(range(colMeans(x))) / (s * sqrt(2 / 7)) > qt(0.975, 30)
  })
  rate <- 1 - ptukey(sqrt(2) * qt(0.975, 30), 5, 30)
  expect_lt(abs(mean(rejected) - rate), 4 * sqrt(rate * (1 - rate) / 4000))
  # The values in the alt text
  rate <- \(k, df) 1 - ptukey(sqrt(2) * qt(0.975, df), k, df)
  expect_equal(range(rate(5, c(10, 30, 120))) |> round(2), c(0.24, 0.28))
  expect_equal(range(rate(20, c(10, 30, 120))) |> round(2), c(0.74, 0.90))
})

test_that("Newman-Keuls has an error rate of almost 0.1 with two pairs of equal means", {
  # Each pair is tested with k = 2, so an error is made if the larger of two ranges is too big
  df <- c(12, 36, 1000)
  rate <- 1 - ptukey(qtukey(0.95, 2, df), 2, df, nranges = 2)
  expect_true(all(rate > 0.094 & rate < 0.1))
})

test_that("the range divided by the standard deviation of the same sample is bounded", {
  # The largest value has half the observations, or one, at each end of the range
  ratio <- \(x) diff(range(x)) / sd(x)
  expect_equal(ratio(c(-1, 0, 0, 0, 1)), sqrt(2 * 4))
  set.seed(1)
  expect_true(all(replicate(1000, ratio(rnorm(5))) <= sqrt(8)))
})

test_that("the faults described in the chapter are still there", {
  # If any of these fail, change the chapter
  dist <- dist_studentized_range(3, 12, 1)
  expect_error(density(dist, 1))
  expect_true(is.na(mean(dist)) && is.na(variance(dist)))
  expect_error(dist_studentized_range(3, 10), "nranges")
  expect_warning(low <- quantile(dist_studentized_range(20, 60, 1), 0.05), "qtukey")
  expect_true(is.nan(low))
  set.seed(1)
  random <- suppressWarnings(generate(dist_studentized_range(20, 60, 1), 5000)[[1]])
  expect_equal(mean(is.nan(random)), 0.25, tolerance = 0.1)
  expect_error(dist_studentized_range(3), "df")
  expect_warning(expect_true(is.nan(cdf(dist_studentized_range(3, 1.9, 1), 3))))
  expect_equal(round(quantiles(dist_studentized_range(20, 60, 1), 0.05), 2), 2.57)
  expect_equal(round(quantile(dist_studentized_range(2, 2, 1), 0.999), 1), 34.7)
  expect_equal(round(sqrt(2) * qt(0.9995, 2), 1), 44.7)
})

test_that("the JavaScript functions are more accurate than ptukey()", {
  # test-js.R compares them with ptukey(), but needs a larger tolerance
  skip_if(Sys.which("node") == "", "node is not installed")
  cases <- list(c(2, 2, 1), c(3, 3, 1), c(20, 3, 3), c(3, 12, 1), c(20, 60, 1))
  x <- c(0.5, 2, 4, 10, 50)
  input <- lapply(cases, \(case) {
    parameters <- as.list(setNames(case, c("nmeans", "df", "nranges")))
    list(name = "studentised-range", parameters = parameters, x = x, p = c(0.5, 0.9))
  })
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  for (i in seq_along(cases)) {
    case <- cases[[i]]
    expected <- studentised_range_cdf(x, case[1], case[2], case[3])
    expect_equal(output[[i]]$cdf, expected, tolerance = 1e-7)
    expect_equal(
      output[[i]]$pdf,
      studentised_range_density(x, case[1], case[2], case[3]),
      tolerance = 1e-6
    )
  }
})
