# Results in poisson.qmd which are not in the data file

test_that("properties of the Poisson distribution are correct", {
  for (p in entries$poisson$tests) {
    lambda <- p$lambda
    X <- dist_poisson(lambda)
    label <- paste0("poisson(", lambda, ")")
    for (r in 1:4) {
      moment <- expectation(X, \(x) sapply(x, \(k) prod(k - seq_len(r) + 1)))
      expect_equal(moment, lambda^r, label = paste(label, "factorial moment", r))
    }
    g <- \(x) 1 / (1 + x)
    expect_equal(
      expectation(X, \(x) x * g(x)),
      lambda * expectation(X, \(x) g(x + 1)),
      label = paste(label, "characterisation")
    )
    # The joint distribution of recorded and unrecorded events
    k <- expand.grid(recorded = 0:5, unrecorded = 0:5)
    n <- k$recorded + k$unrecorded
    expect_equal(
      dens1(X, n) * dbinom(k$recorded, n, 0.3),
      dpois(k$recorded, 0.3 * lambda) * dpois(k$unrecorded, 0.7 * lambda),
      label = paste(label, "thinning")
    )
    truncated <- dens1(X, 1:200) / (1 - exp(-lambda))
    expect_equal(sum(truncated), 1, label = paste(label, "zero-truncated total"))
    expect_equal(
      sum(1:200 * truncated),
      lambda / (1 - exp(-lambda)),
      label = paste(label, "zero-truncated mean")
    )
  }
})

test_that("the median is within the bounds, and equals an integer mean", {
  expect_equal(qpois(0.5, 1:100), 1:100)
  lambda <- seq(0.01, 60, by = 0.01)
  difference <- qpois(0.5, lambda) - lambda
  expect_true(all(difference >= -log(2) & difference < 1 / 3))
})

test_that("the approximations are as accurate as stated", {
  x <- 0:200
  error <- \(lambda) {
    max(abs(ppois(x, lambda) - pnorm((x + 0.5 - lambda) / sqrt(lambda))))
  }
  expect_equal(round(c(error(10), error(30)), 3), c(0.021, 0.012))

  variances <- sapply(seq(4, 60, by = 0.1), \(lambda) {
    p <- dpois(x, lambda)
    y <- 2 * sqrt(x + 3 / 8)
    sum(p * y^2) - sum(p * y)^2
  })
  expect_lt(max(abs(variances - 1)), 0.01)

  for (n in c(5, 20, 100)) {
    for (p in c(0.01, 0.1, 0.4, 0.9)) {
      # The largest difference for any set of counts
      difference <- sum(abs(dbinom(0:500, n, p) - dpois(0:500, n * p))) / 2
      expect_lte(difference, p * (1 - exp(-n * p)) + 1e-12)
    }
  }
})

test_that("the mean and variance of a random sum are correct", {
  # The sum of X independent Binomial(3, 0.4) variables
  y <- 0:3
  for (lambda in c(0.5, 4.3)) {
    p <- dpois(0:60, lambda)
    total <- colSums(p * outer(0:60, 0:180, \(n, s) dbinom(s, 3 * n, 0.4)))
    m <- sum(0:180 * total)
    expect_equal(m, lambda * sum(y * dbinom(y, 3, 0.4)))
    expect_equal(sum((0:180 - m)^2 * total), lambda * sum(y^2 * dbinom(y, 3, 0.4)))
  }
})

test_that("the predictive distribution is Negative Binomial", {
  a <- 1.5
  b <- 0.7
  x <- c(3, 0, 4, 2, 3)
  posterior <- dist_gamma(a + sum(x), b + 5)
  expect_equal(
    sapply(0:8, \(k) {
      integrate(\(l) dpois(k, l) * dens1(posterior, l), 0, Inf, rel.tol = 1e-10)$value
    }),
    dens1(dist_negative_binomial(a + sum(x), (b + 5) / (b + 6)), 0:8),
    tolerance = 1e-6
  )
})

test_that("the confidence interval agrees with poisson.test()", {
  for (total in c(1, 12, 10097)) {
    interval <- c(
      quantile(dist_gamma(total, 26), 0.025),
      quantile(dist_gamma(total + 1, 26), 0.975)
    )
    expect_equal(interval, as.numeric(poisson.test(total, 26)$conf.int))
  }
  expect_equal(poisson.test(0, 26, alternative = "less")$conf.int[2], -log(0.05) / 26)
})

test_that("the Binomial probabilities in JavaScript are correct", {
  skip_if(Sys.which("node") == "", "node is not installed")
  script <- "import { binomialPmf } from './js/distributions.js';
    const f = (n, p) => Array.from({ length: 21 }, (_, x) => binomialPmf(x, n, p));
    console.log(JSON.stringify([f(10, 0.4), f(10, 0.8), f(200, 0.02)]))"
  output <- withr::with_dir(
    here::here(),
    system2("node", c("--input-type=module", "-"), input = script, stdout = TRUE)
  )
  expect_equal(
    jsonlite::fromJSON(output),
    rbind(dbinom(0:20, 10, 0.4), dbinom(0:20, 10, 0.8), dbinom(0:20, 200, 0.02)),
    tolerance = 1e-10
  )
})

test_that("the sample variance has the variance given", {
  n <- 3
  for (lambda in c(0.5, 2)) {
    x <- as.matrix(expand.grid(rep(list(0:qpois(1 - 1e-12, lambda)), n)))
    f <- apply(matrix(dpois(x, lambda), ncol = n), 1, prod)
    s2 <- (rowSums(x^2) - rowSums(x)^2 / n) / (n - 1)
    expect_equal(sum(f * s2), lambda)
    expect_equal(sum(f * s2^2) - lambda^2, lambda / n + 2 * lambda^2 / (n - 1))
  }
})

test_that("the cumulants of a random sum are correct", {
  # Y is 1, 2 or 5
  lambda <- 1.7
  y <- c(1, 2, 5)
  prob <- c(0.5, 0.3, 0.2)
  counts <- expand.grid(rep(list(0:25), 3))
  total <- as.matrix(counts) %*% y
  f <- apply(mapply(dpois, counts, lambda * prob), 1, prod)
  mu <- sum(f * total)
  central <- sapply(2:4, \(r) sum(f * (total - mu)^r))
  cumulants <- c(mu, central[1:2], central[3] - 3 * central[1]^2)
  expect_equal(cumulants, sapply(1:4, \(r) lambda * sum(prob * y^r)))
})
