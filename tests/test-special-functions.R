# The definitions, identities and R code in special-functions.qmd

page <- readLines(here::here("special-functions.qmd"))

# Run a chunk of R code from the page
chunk <- function(label, envir = parent.frame()) {
  start <- which(page == paste("#| label:", label))
  expect_length(start, 1)
  end <- start - 1 + which(page[-seq_len(start - 1)] == "```")[1]
  code <- grep("^#\\|", page[start:(end - 1)], value = TRUE, invert = TRUE)
  suppressWarnings(eval(parse(text = code), envir))
}

a <- c(0.3, 1, 2.7)
b <- c(1.6, 0.8, 3.2)
z <- c(0.4, 1.3, 5)
euler <- -digamma(1)
gamma_upper <- expint::gammainc
gamma_lower <- \(a, z) pgamma(z, a) * gamma(a)

# An integral for each value of the arguments
integral <- function(f, lower, upper, ...) {
  mapply(\(...) quad(\(t) f(t, ...), lower, upper), ...)
}

test_that("the gamma function is as described", {
  expect_equal(
    integral(\(t, a) t^(a - 1) * exp(-t), 0, Inf, a),
    gamma(a),
    tolerance = 1e-4
  )
  expect_equal(gamma(a + 1), a * gamma(a))
  expect_equal(gamma(0:6 + 1), factorial(0:6))
  expect_equal(gamma(c(1, 2, 0.5)), c(1, 1, sqrt(pi)))
  expect_equal(gamma(0.3) * gamma(0.7), pi / sin(0.3 * pi))
  expect_equal(gamma(a) * gamma(a + 0.5), 2^(1 - 2 * a) * sqrt(pi) * gamma(2 * a))
  expect_equal(gamma(-1.5), gamma(-0.5) / -1.5)
  expect_equal(
    integral(\(t, a, b) t^(a - 1) * exp(-b * t), 0, Inf, a + 1, b),
    gamma(a + 1) / b^(a + 1),
    tolerance = 1e-6
  )
  expect_equal(
    integral(\(t, a, c) t^(a - 1) * exp(-t^c), 0, Inf, a + 1, b),
    gamma((a + 1) / b) / b,
    tolerance = 1e-6
  )
  stirling <- \(a) (a - 0.5) * log(a) - a + log(2 * pi) / 2 + 1 / (12 * a)
  error <- abs(stirling(seq(1, 50, by = 0.1)) - lgamma(seq(1, 50, by = 0.1)))
  expect_lt(max(error), 0.003)
  expect_equal(exp(lgamma(1e6 + 2.5) - lgamma(1e6)), 1e6^2.5, tolerance = 1e-5)
  expect_equal(gamma(150) / gamma(148), 148^2, tolerance = 0.01)
  expect_gt(exp(lgamma(110) - lgamma(100)) / 100^10, 1.5) # a = 10r is not enough
  expect_true(is.finite(gamma(171.6)))
  expect_equal(suppressWarnings(gamma(171.7)), Inf)
  expect_equal(chunk("gamma-ratio"), sqrt(200), tolerance = 0.001)
})

test_that("the incomplete gamma functions are as described", {
  expect_equal(
    integral(\(t, a, z) (t > z) * t^(a - 1) * exp(-t), 0, Inf, a + 1, z),
    gamma_upper(a + 1, z),
    tolerance = 1e-3
  )
  expect_equal(gamma_lower(a, z) + gamma_upper(a, z), gamma(a))
  expect_equal(gamma_upper(a, z) / gamma(a), pgamma(z, a, lower.tail = FALSE))
  expect_equal(gamma_upper(a + 1, z), a * gamma_upper(a, z) + z^a * exp(-z))
  expect_equal(gamma_lower(1, z), 1 - exp(-z))
  expect_equal(gamma_lower(0.5, z^2), sqrt(pi) * (2 * pnorm(z * sqrt(2)) - 1))
  expect_equal(gamma_upper(4 + 1, z) / factorial(4), ppois(4, z))
  expect_equal(
    gamma_upper(-1.5, 2),
    quad(\(t) t^-2.5 * exp(-t), 2, Inf),
    tolerance = 1e-6
  )
})

test_that("the digamma and trigamma functions are as described", {
  h <- 1e-5
  expect_equal((lgamma(a + h) - lgamma(a - h)) / (2 * h), digamma(a), tolerance = 1e-6)
  k <- 0:1e5
  expect_equal(sapply(a, \(a) sum(1 / (a + k)^2)), trigamma(a), tolerance = 1e-4)
  expect_equal(digamma(a + 1), digamma(a) + 1 / a)
  expect_equal(trigamma(a + 1), trigamma(a) - 1 / a^2)
  expect_equal(digamma(0.5), -euler - 2 * log(2))
  expect_equal(trigamma(c(1, 0.5)), c(pi^2 / 6, pi^2 / 2))
  expect_equal(digamma(50), log(50) - 1 / 100, tolerance = 1e-4)
  expect_equal(trigamma(50), 1 / 50 + 1 / 5000, tolerance = 1e-4)
  expect_equal(psigamma(a, 1), trigamma(a))
  # Moments of the logarithm of a Gamma(3, 1) variable
  m <- sapply(1:3, \(r) quad(\(x) log(x)^r * dgamma(x, 3), 0, Inf))
  expect_equal(m[1], digamma(3), tolerance = 1e-5)
  expect_equal(m[2] - m[1]^2, trigamma(3), tolerance = 1e-5)
  expect_equal(m[3] - 3 * m[2] * m[1] + 2 * m[1]^3, psigamma(3, 2), tolerance = 1e-4)
  # The minimum of the gamma function, in the figure
  lowest <- optimize(gamma, c(1, 2), tol = 1e-8)
  expect_equal(round(c(lowest$minimum, lowest$objective), 3), c(1.462, 0.886))
  expect_equal(digamma(lowest$minimum), 0, tolerance = 1e-6)
  expect_equal(round(digamma(4), 2), 1.26)
})

test_that("the beta function and binomial coefficients are as described", {
  expect_equal(
    integral(\(t, a, b) t^(a - 1) * (1 - t)^(b - 1), 0, 1, a + 1, b + 1),
    beta(a + 1, b + 1),
    tolerance = 1e-6
  )
  expect_equal(gamma(a) * gamma(b) / gamma(a + b), beta(a, b))
  expect_equal(c(beta(2.7, 1), beta(0.5, 0.5)), c(1 / 2.7, pi))
  expect_equal(beta(a + 1, b), beta(a, b) * a / (a + b))
  expect_equal(
    integral(\(t, a, b) t^(a - 1) / (1 + t)^(a + b), 0, Inf, a + 1, b + 1),
    beta(a + 1, b + 1),
    tolerance = 1e-5
  )
  expect_equal(suppressWarnings(beta(1000, 1000)), 0)
  expect_true(is.finite(lbeta(1000, 1000)))
  x <- 1:5
  expect_equal(beta(x, 5 - x + 1), 1 / (x * choose(5, x)))
  expect_equal(choose(6.5, 3), gamma(7.5) / (gamma(4) * gamma(4.5)))
})

test_that("the regularised incomplete beta function is as described", {
  p <- c(0.2, 0.5, 0.9)
  expect_equal(pbeta(p, a, b), 1 - pbeta(1 - p, b, a))
  expect_equal(pbeta(p, a, 1), p^a)
  expect_equal(pbeta(p, 1, b), 1 - (1 - p)^b)
  expect_equal(pbeta(p, 0.5, 0.5), 2 / pi * asin(sqrt(p)))
  expect_equal(pbeta(0.3, 1:5, 5 - 1:5 + 1), 1 - pbinom(1:5 - 1, 5, 0.3))
})

test_that("the error functions are as described", {
  value <- chunk("error-function")
  expect_equal(round(value[1], 4), 0.8427)
  expect_equal(erf(z), 2 / sqrt(pi) * mapply(\(z) quad(\(t) exp(-t^2), 0, z), z))
  expect_equal(erfc(z), 1 - erf(z))
  expect_equal(erf(erf_inverse(0.3)), 0.3)
  expect_equal(pnorm(z), (1 + erf(z / sqrt(2))) / 2)
  expect_equal(erf(-z), -erf(z))
  expect_equal(pnorm(20, lower.tail = FALSE), dnorm(20) / 20, tolerance = 0.01)
})

test_that("the modified Bessel functions are as described", {
  K <- besselK
  expect_equal(
    integral(\(t, nu, z) exp(-z * cosh(t)) * cosh(nu * t), 0, 10, a, z),
    K(z, a),
    tolerance = 1e-6
  )
  expect_equal(
    integral(
      \(x, nu, a, b) ifelse(x == 0, 0, x^(nu - 1) * exp(-a * x - b / x)),
      0,
      Inf,
      a,
      b,
      z
    ),
    2 * (z / b)^(a / 2) * K(2 * sqrt(b * z), a),
    tolerance = 1e-5
  )
  expect_equal(K(z, 0.5), sqrt(pi / (2 * z)) * exp(-z))
  expect_equal(K(z, 1.5), K(z, 0.5) * (1 + 1 / z))
  expect_equal(K(z, 2.7 + 1), K(z, 2.7 - 1) + 2 * 2.7 / z * K(z, 2.7))
  expect_equal(K(z, -2.7), K(z, 2.7))
  expect_equal(K(1e-4, 1.2), gamma(1.2) / 2 * (1e-4 / 2)^-1.2, tolerance = 1e-3)
  expect_equal(K(600, 2) / K(600, 0.5), 1, tolerance = 0.01)
  k <- 0:50
  expect_equal(
    besselI(5, 1.2),
    sum(2.5^(1.2 + 2 * k) / (factorial(k) * gamma(1.2 + k + 1)))
  )
  expect_gt(K(704, 1), 0)
  expect_equal(suppressWarnings(K(707, 1)), 0)
  expect_equal(K(2, 1, expon.scaled = TRUE), exp(2) * K(2, 1))
  expect_gt(K(1e4, 1, expon.scaled = TRUE), 0)
})

test_that("the exponential integral is as described", {
  E <- expint::expint_E1
  expect_equal(
    E(z),
    sapply(z, \(z) integrate(\(t) exp(-t) / t, z, Inf)$value),
    tolerance = 1e-5
  )
  expect_equal(E(z), gamma_upper(0, z))
  expect_equal(E(1.3), quad(\(t) exp(-1.3 * t) / t, 1, Inf), tolerance = 1e-5)
  expect_equal(E(1e-6), -euler - log(1e-6), tolerance = 1e-6)
  expect_equal(E(200), exp(-200) / 200, tolerance = 0.01)
})

test_that("the confluent hypergeometric functions are as described", {
  value <- chunk("hypergeometric")
  value_r <- c(hyperg_1F1(1, 2, 0.5), hyperg_U(1.5, 2.5, 2))
  expect_equal(value_r, value, tolerance = 1e-5)
  series <- \(a, b, z) {
    k <- 0:60
    sum(exp(lgamma(a + k) - lgamma(a) - lgamma(b + k) + lgamma(b)) * z^k / factorial(k))
  }
  expect_equal(hyperg_1F1(1.2, 3.1, 0.7), series(1.2, 3.1, 0.7), tolerance = 1e-5)
  expect_equal(series(1.2, 1.2, 0.7), exp(0.7))
  expect_equal(series(1.2, 3.1, 0.7), exp(0.7) * series(1.9, 3.1, -0.7))
})

test_that("the zeta function and the constants are as described", {
  value <- chunk("zeta")
  k <- 1:1e5
  expect_equal(value, c(sum(1 / k^2), sum(1 / k^3)), tolerance = 1e-4)
  expect_equal(c(zeta(2), zeta(4)), c(pi^2 / 6, pi^4 / 90))
  expect_equal(round(zeta(3), 4), 1.2021)
  expect_equal(round(euler, 5), 0.57722)
  expect_equal(sum(1 / k) - log(1e5), euler, tolerance = 1e-4)
  expect_equal(-quad(\(t) exp(-t) * log(t), 0, Inf), euler, tolerance = 1e-5)
  expect_equal(sum(1 / 1:7), digamma(8) + euler)
})

test_that("the Bernoulli numbers are as described", {
  chunk("zeta")
  chunk("bernoulli")
  B <- sapply(0:20, bernoulli)
  expect_equal(B[c(1:3, 5, 7, 9)], c(1, -1 / 2, 1 / 6, -1 / 30, 1 / 42, -1 / 30))
  expect_equal(B[c(4, 6, 8, 10)], rep(0, 4))
  expect_equal(sum(B * 0.8^(0:20) / factorial(0:20)), 0.8 / expm1(0.8))
  r <- 1:10
  expect_equal(
    sapply(2 * r, zeta),
    (2 * pi)^(2 * r) / (2 * factorial(2 * r)) * abs(B[2 * r + 1]),
    tolerance = 1e-3
  )
  expect_true(bernoulli(21) != 0)
})

test_that("the Stirling numbers are as described", {
  expect_equal(chunk("stirling"), c(1, 7, 6, 1))
  expect_equal(stirling2(3, 5), 0)
  expect_equal(stirling2(7, 3), 3 * stirling2(6, 3) + stirling2(6, 2))
  # Fourth moment of a Binomial(5, 0.3) variable, from the factorial moments
  x <- 0:5
  factorial_moment <- \(k) sum(choose(x, k) * factorial(k) * dbinom(x, 5, 0.3))
  expect_equal(
    sum(x^4 * dbinom(x, 5, 0.3)),
    sum(sapply(1:4, stirling2, r = 4) * sapply(1:4, factorial_moment))
  )
})

test_that("links to this page go to sections that exist", {
  ids <- na.omit(stringr::str_match(page, "^#+ .*\\{#([\\w-]+)\\}")[, 2])
  files <- c(
    list.files(here::here(), "\\.qmd$", full.names = TRUE),
    list.files(here::here("data/distributions"), "\\.yml$", full.names = TRUE)
  )
  links <- unlist(lapply(files, \(f) {
    stringr::str_match_all(readLines(f), "special-functions\\.qmd#([\\w-]+)") |>
      lapply(\(m) m[, 2])
  }))
  expect_gt(length(links), 10)
  expect_in(links, ids)
  here_links <- unlist(
    stringr::str_match_all(page, "\\]\\(#([\\w-]+)\\)") |> lapply(\(m) m[, 2])
  )
  expect_in(here_links, ids)
})
