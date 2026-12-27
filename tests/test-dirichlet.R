# Claims in the text of the Dirichlet chapter which are not in the data file

alpha <- c(2, 3, 4)
total <- sum(alpha)

# Simulated proportions, one set in each row, from independent Beta variables
broken_stick <- function(n, a, b) {
  z <- mapply(\(a, b) rbeta(n, a, b), a, b)
  left <- t(apply(cbind(1, 1 - z), 1, cumprod))
  cbind(z, 1) * left
}

test_that("proportions and total of Gamma variables are independent", {
  # The joint density of the first two proportions and the total factorises
  y <- rbind(c(0.2, 0.3, 0.5), c(0.6, 0.3, 0.1))
  for (s in c(1, 5, 12)) {
    joint <- apply(y, 1, \(z) prod(dgamma(s * z, alpha, 2))) * s^2
    expect_equal(joint, dens1(dist_dirichlet(list(alpha)), y) * dgamma(s, total, 2))
  }
})

test_that("the urn gives the moments of a Dirichlet distribution", {
  # The probability of colours 1, 1, 3 is the mean of X1^2 X3
  urn <- (2 / 9) * (3 / 10) * (4 / 11)
  r <- c(2, 0, 1)
  moment <- gamma(total) / gamma(total + sum(r)) * prod(gamma(alpha + r) / gamma(alpha))
  expect_equal(urn, moment)
  # The numbers of each colour in 3 draws, from every sequence of draws, compared
  # with a Multinomial distribution averaged over the Dirichlet
  draws <- as.matrix(expand.grid(1:3, 1:3, 1:3))
  sequence <- apply(draws, 1, \(d) {
    balls <- alpha
    p <- 1
    for (colour in d) {
      p <- p * balls[colour] / sum(balls)
      balls[colour] <- balls[colour] + 1
    }
    p
  })
  counts <- t(apply(draws, 1, tabulate, nbins = 3))
  for (y in list(c(3, 0, 0), c(2, 0, 1), c(1, 1, 1))) {
    from_urn <- sum(sequence[colSums(t(counts) == y) == 3])
    mixture <- quad(
      \(a) {
        sapply(a, \(x1) {
          quad(
            \(b) {
              x <- cbind(x1, (1 - x1) * b, (1 - x1) * (1 - b))
              f <- dens1(dist_dirichlet(list(alpha)), x)
              f * apply(x, 1, \(z) dmultinom(y, prob = z)) * (1 - x1)
            },
            0,
            1
          )
        })
      },
      0,
      1
    )
    expect_equal(from_urn, mixture, tolerance = 1e-6)
  }
})

test_that("breaking a stick gives a Dirichlet, or a generalised Dirichlet", {
  # Density from the Beta variables, divided by the Jacobian
  a <- c(1.5, 2, 3, 0.7)
  x <- c(0.1, 0.4, 0.3, 0.2)
  b <- rev(cumsum(rev(a)))[-1]
  left <- 1 - cumsum(c(0, x[1:2]))
  z <- x[1:3] / left
  expect_equal(
    prod(dbeta(z, a[1:3], b) / left),
    dens1(dist_dirichlet(list(a)), rbind(x))
  )
  # b_i = a_{i+1} + b_{i+1}
  expect_equal(b[1:2], a[2:3] + b[2:3])
  # Parts after the first can be positively correlated, but not the first
  withr::local_seed(1)
  parts <- broken_stick(1e4, c(1, 50, 50), c(1, 100, 50))
  expect_equal(rowSums(parts), rep(1, 1e4))
  expect_gt(cor(parts)[2, 3], 0.5)
  expect_true(all(cor(parts)[1, -1] < 0))
})

test_that("conditional distributions are Dirichlet", {
  dist <- dist_dirichlet(list(c(1.5, 2, 3, 0.7)))
  y <- rbind(c(0.2, 0.3, 0.5), c(0.6, 0.3, 0.1))
  # The proportions y add to 1, so there is a factor 0.6^2 for the first two
  joint <- dens1(dist, cbind(0.4, 0.6 * y)) * 0.6^2
  expect_equal(
    joint / dbeta(0.4, 1.5, 5.7),
    dens1(dist_dirichlet(list(c(2, 3, 0.7))), y)
  )
})

test_that("correlations and means of logarithms are correct", {
  for (k in 2:5) {
    r <- cov2cor(covariance(dist_dirichlet(list(rep(0.7, k))))[[1]])
    expect_equal(r[1, 2], -1 / (k - 1))
  }
  one <- cov2cor(covariance(dist_dirichlet(list(alpha)))[[1]])
  expect_equal(cov2cor(covariance(dist_dirichlet(list(5 * alpha)))[[1]]), one)
  marginal <- \(g) quad(\(u) g(u) * dbeta(u, 2, 7), 0, 1)
  expect_equal(marginal(log), digamma(2) - digamma(9))
  # X1 / (X1 + X2) has a Beta(2, 3) distribution
  ratio <- \(g) quad(\(u) g(qlogis(u)) * dbeta(u, 2, 3), 0, 1)
  m <- digamma(2) - digamma(3)
  expect_equal(ratio(identity), m)
  expect_equal(ratio(\(y) (y - m)^2), trigamma(2) + trigamma(3))
})

test_that("the Logistic-Normal has the stated number of parameters", {
  k <- 2:6
  expect_equal((k - 1) + (k - 1) * k / 2, (k - 1) * (k + 2) / 2)
})

test_that("fit_dirichlet() maximises the likelihood", {
  code <- readLines(here::here("dirichlet.qmd"))
  start <- which(startsWith(code, "fit_dirichlet <- function"))
  end <- start + which(code[-seq_len(start)] == "}")[1]
  eval(parse(text = code[start:end]))
  withr::local_seed(1)
  for (a in list(alpha, c(0.3, 1, 5, 20))) {
    x <- generate(dist_dirichlet(list(a)), 200)[[1]]
    fit <- parameters(fit_dirichlet(x))$alpha[[1]]
    # The likelihood equations
    expect_equal(digamma(fit) - digamma(sum(fit)), colMeans(log(x)), tolerance = 1e-4)
  }
  # The moment estimates of the total are exact for the true moments
  dist <- dist_dirichlet(list(alpha))
  m <- c(mean(dist))
  expect_equal(m * (1 - m) / c(variance(dist)) - 1, rep(total, 3))
})

test_that("the notes on distributional are correct", {
  dist <- dist_dirichlet(list(alpha))
  expect_gt(dens1(dist, cbind(2, 3, 5)), 0)
  expect_equal(c(quantile(dist, 0.3)), qbeta(0.3, alpha, total - alpha))
  # The cdf is simulated, so its value changes
  q <- cbind(0.4, 0.5, 0.6)
  withr::with_seed(1, expect_false(cdf(dist, q) == cdf(dist, q)))
  small <- dist_dirichlet(list(rep(1e-4, 3)))
  withr::with_seed(1, expect_true(anyNA(generate(small, 100)[[1]])))
})

test_that("JavaScript for the highest density regions is correct", {
  skip_if(Sys.which("node") == "", "node is not installed")
  cases <- list(c(2, 3, 4), c(0.2, 0.2, 0.2), c(0.2, 10, 3), c(10, 10, 10))
  script <- paste0(
    "import { dirichletLevels, dirichletLogPdf } from './js/distributions.js';
    console.log(JSON.stringify(",
    jsonlite::toJSON(cases),
    ".map((a) => [dirichletLogPdf([0.2, 0.3, 0.5], a),
      ...dirichletLevels(a, [0.5, 0.9, 0.99])])))"
  )
  output <- withr::with_dir(
    here::here(),
    system2("node", c("--input-type=module", "-"), input = script, stdout = TRUE)
  ) |>
    jsonlite::fromJSON()
  withr::local_seed(1)
  for (i in seq_along(cases)) {
    a <- cases[[i]]
    dist <- dist_dirichlet(list(a))
    expect_equal(output[i, 1], log(dens1(dist, cbind(0.2, 0.3, 0.5))), tolerance = 1e-8)
    # The probability inside each region, by simulation
    x <- generate(dist, 1e5)[[1]]
    x <- pmax(x, 1e-300) # tiny proportions can be rounded to 0
    f <- density(dist, x, log = TRUE)[[1]]
    inside <- colMeans(outer(f, output[i, -1], ">="))
    expect_lt(max(abs(inside - c(0.5, 0.9, 0.99))), 0.01)
  }
})
