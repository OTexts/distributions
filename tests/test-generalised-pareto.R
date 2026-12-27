# Results in generalised-pareto.qmd which are not in the data file

sgpd <- \(x, location, scale, shape) 1 - cdf1(dist_gpd(location, scale, shape), x)
dgpd <- \(x, location, scale, shape) dens1(dist_gpd(location, scale, shape), x)

test_that("the density has the shapes stated", {
  z <- c(0.001, 0.25, 0.5, 0.75, 0.999)
  slopes <- \(shape) {
    x <- if (shape < 0) -z / shape else 5 * z
    diff(dgpd(x, 0, 1, shape)) / diff(x)
  }
  for (shape in c(-0.9, -0.3, 0, 0.5, 2)) {
    expect_equal(dgpd(1e-9, 0, 2, shape), 1 / 2, tolerance = 1e-6)
    expect_true(all(slopes(shape) < 0))
  }
  expect_equal(slopes(-1 / 2), rep(-1 / 2, 4))
  expect_equal(slopes(-1), rep(0, 4))
  expect_true(all(slopes(-1.5) > 0))
  expect_gt(dgpd(1 / 1.5 - 1e-9, 0, 1, -1.5), 100)
  expect_lt(dgpd(1 / 0.9 - 1e-12, 0, 1, -0.9), 0.1)
})

test_that("the parameterisations are correct", {
  x <- c(0.2, 1, 2.5)
  expect_equal((1 + x / 3)^-2.5, sgpd(x, 0, 3 / 2.5, 1 / 2.5))
  expect_equal((1 - 0.2 * x / 3)^(1 / 0.2), sgpd(x, 0, 3, -0.2))
  # The density in Stan
  expect_equal(2.5 / 3 * (1 + x / 3)^-3.5, dgpd(x, 0, 3 / 2.5, 1 / 2.5))
})

test_that("excesses of maxima which are GEV have the scale stated", {
  # n is large, so the approximation is accurate
  u <- 4
  y <- c(0.5, 2, 6)
  for (shape in c(-0.1, 0.3)) {
    n <- 1e6
    # 1 - F(x), where F(x)^n is the cdf of GEV(1, 2, shape)
    upper <- \(x) -expm1(log(cdf1(dist_gev(1, 2, shape), x)) / n)
    expect_equal(
      upper(u + y) / upper(u),
      sgpd(y, 0, 2 + shape * (u - 1), shape),
      tolerance = 1e-5
    )
  }
})

test_that("the limits in the figure have the shapes stated", {
  y <- c(0.5, 1, 3) # as multiples of the scale
  upper <- \(f, ...) \(x) f(x, ..., lower.tail = FALSE)
  excess <- function(u, density, survival) {
    survival(u + y * survival(u) / density(u)) / survival(u)
  }
  expect_equal(
    excess(1e6, dcauchy, upper(pcauchy)),
    sgpd(y, 0, 1, 1),
    tolerance = 1e-5
  )
  expect_equal(
    excess(1e4, \(x) dt(x, 4), upper(pt, 4)),
    sgpd(y, 0, 1, 1 / 4),
    tolerance = 1e-5
  )
  expect_equal(
    excess(0.9999, \(x) dbeta(x, 2, 3), upper(pbeta, 2, 3)),
    c(pmax(0, 1 - y / 3)^3),
    tolerance = 1e-3
  )
  expect_equal(
    excess(300, \(x) dgamma(x, 3), upper(pgamma, 3)),
    exp(-y),
    tolerance = 0.02
  )
  expect_equal(excess(35, dnorm, upper(pnorm)), exp(-y), tolerance = 0.01)
})

test_that("the mean excess is linear, and the return level is correct", {
  X <- dist_gpd(1, 2, 0.3)
  for (v in c(1, 2, 5)) {
    tail <- quad(\(x) 1 - cdf1(X, x), v, Inf)
    expect_equal(tail / (1 - cdf1(X, v)), (2 + 0.3 * (v - 1)) / 0.7, tolerance = 1e-6)
  }
  # The expected number of values above the level in T years is 1
  level <- 20 + 11 / 0.1 * ((4.8 * 100)^0.1 - 1)
  expect_equal(4.8 * 100 * sgpd(level, 20, 11, 0.1), 1)
})

test_that("the profile likelihood and moment estimates are correct", {
  y <- c(0.3, 0.5, 1.1, 1.9, 2.2, 4.8, 9.7)
  log_lik <- \(shape, tau) sum(dgpd(y, 0, shape / tau, shape) |> log())
  for (tau in c(0.1, 0.8)) {
    best <- optimize(log_lik, c(0.001, 5), tau = tau, maximum = TRUE, tol = 1e-8)
    expect_equal(best$maximum, mean(log(1 + tau * y)), tolerance = 1e-5)
  }
  X <- dist_gpd(0, 1.7, 0.2)
  ratio <- mean(X)^2 / variance(X)
  expect_equal((1 - ratio) / 2, 0.2)
  expect_equal(mean(X) / 2 * (1 + ratio), 1.7)
})

test_that("the large-sample variances are correct", {
  for (shape in c(-0.1, 0.3)) {
    # The derivatives of the log density, by differences, when the scale is 1
    log_f <- \(x, scale, shape) density(dist_gpd(0, scale, shape), x, log = TRUE)[[1]]
    h <- 1e-5
    score <- list(
      \(x) (log_f(x, 1 + h, shape) - log_f(x, 1 - h, shape)) / (2 * h),
      \(x) (log_f(x, 1, shape + h) - log_f(x, 1, shape - h)) / (2 * h)
    )
    # Integrate over the quantiles, a little way from the upper limit
    q <- \(p) quantiles(dist_gpd(0, 1, shape), p)
    information <- outer(
      1:2,
      1:2,
      Vectorize(\(i, j) {
        quad(\(p) score[[i]](q(p)) * score[[j]](q(p)), 0, 1 - 1e-7, tol = 1e-6)
      })
    )
    expect_equal(
      diag(solve(information)),
      c(2 * (1 + shape), (1 + shape)^2),
      tolerance = 5e-3
    )
  }
})

test_that("the JavaScript is accurate for shapes near 0 and at the limits", {
  skip_if(Sys.which("node") == "", "node is not installed")
  shapes <- c(1e-17, -1e-12, 1e-9, 0)
  input <- lapply(shapes, \(shape) {
    list(
      name = "generalised-pareto",
      parameters = list(location = 0, scale = 1, shape = shape),
      x = c(0, 1e-10, 0.5, 3),
      p = c(1e-10, 0.01, 0.5, 0.999)
    )
  })
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  fields <- c("pdf", "cdf", "survival", "quantile", "mean", "sd")
  for (i in 1:4) {
    expect_equal(output[[i]][fields], output[[4]][fields], tolerance = 1e-7)
  }
  expect_equal(output[[4]]$cdf, pexp(c(0, 1e-10, 0.5, 3)))
})
