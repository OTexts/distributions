# The facts of the Categorical distribution, which test-facts.R leaves out because the
# outcomes are labels, and other claims in the chapter

entry <- entries$categorical
fact <- \(name, ...) evaluate(entry$facts[[name]]$r, ...)

test_that("the Categorical facts agree with distributional", {
  u <- c(0.05, 0.25, 0.55, 0.65, 0.999)
  for (test in entry$tests) {
    prob <- test$prob
    x <- seq_along(prob)
    dist <- dist_categorical(list(prob), list(ordered(x)))
    f <- dens1(dist, x)
    expect_equal(fact("mass", prob = prob, x = x), f)
    expect_equal(fact("cdf", prob = prob, x = x), cdf1(dist, x))
    expect_equal(fact("quantile", prob = prob, p = u), quantiles(dist, u))
    expect_equal(fact("median", prob = prob), as.numeric(median(dist)))
    expect_equal(f[fact("mode", prob = prob)], max(f))
    expect_equal(
      fact("entropy", prob = prob),
      -sum(f * density(dist, x, log = TRUE)[[1]])
    )
  }
})

test_that("distributional gives missing values as described", {
  p <- list(c(0.5, 0.3, 0.2))
  for (outcomes in list(1:3, c("a", "b", "c"), factor(1:3))) {
    dist <- dist_categorical(p, list(outcomes))
    expect_true(is.na(cdf(dist, outcomes[2])))
    expect_true(is.na(quantile(dist, 0.5)))
  }
  numbers <- dist_categorical(p, list(c(1, 5, 10)))
  expect_true(is.na(mean(numbers)) && is.na(variance(numbers)))
  expect_equal(dens1(dist_categorical(list(c(5, 3, 2))), 1:3), p[[1]])
})

test_that("the option with the largest score has the softmax probabilities", {
  eta <- c(1, 0.5, -0.5)
  p <- exp(eta) / sum(exp(eta))
  expect_equal(exp(eta + 3) / sum(exp(eta + 3)), p)
  largest <- sapply(1:3, \(i) {
    quad(
      \(g) {
        others <- lapply(eta[-i], \(e) cdf1(dist_gumbel(e, 1), g))
        dens1(dist_gumbel(eta[i], 1), g) * Reduce(`*`, others)
      },
      -6,
      40
    )
  })
  expect_equal(largest, p)
})

test_that("the entropy and the probability of a match have the stated limits", {
  p <- withr::with_seed(1, matrix(rexp(4000), ncol = 4))
  p <- p / rowSums(p)
  expect_true(all(-rowSums(p * log(p)) <= log(4)))
  expect_true(all(rowSums(p^2) >= 1 / 4))
  expect_equal(fact("entropy", prob = rep(1 / 4, 4)), log(4))
  expect_equal(sum(rep(1 / 4, 4)^2), 1 / 4)
})

test_that("the likelihoods of Categorical data and their counts are proportional", {
  x <- c(1, 2, 1, 3, 1)
  ratio <- sapply(list(c(0.5, 0.3, 0.2), c(0.1, 0.2, 0.7)), \(p) {
    dens1(dist_multinomial(5, list(p)), rbind(tabulate(x, 3))) /
      prod(dens1(dist_categorical(list(p)), x))
  })
  expect_equal(ratio, rep(factorial(5) / factorial(3), 2))
})

test_that("the prediction with a Dirichlet prior is correct", {
  # Two categories, so the Dirichlet is a Beta distribution
  alpha <- c(0.5, 2)
  n <- c(0, 4)
  posterior <- \(u) dens1(dist_beta(alpha[1] + n[1], alpha[2] + n[2]), u)
  expect_equal(
    quad(\(u) u * posterior(u), 0, 1),
    (alpha[1] + n[1]) / (sum(alpha) + sum(n)),
    tolerance = 1e-6
  )
})
