# The JavaScript used in the interactive figures must agree with distributional

test_that("JavaScript functions agree with distributional", {
  skip_if(Sys.which("node") == "", "node is not installed")
  probs <- c(0.001, 0.05, 0.5, 0.95, 0.999)
  corners <- function(entry) {
    ranges <- lapply(entry$parameters, \(p) c(p$range, p$default))
    names(ranges) <- purrr::map_chr(entry$parameters, "name")
    asplit(expand.grid(ranges), 1)
  }
  for (name in names(univariate)) {
    entry <- univariate[[name]]
    tolerance <- entry$tolerance %||% 1e-8
    # The extremes of the sliders and values typed beyond them, as well as the
    # usual test values
    large <- lapply(entry$parameters, \(p) {
      switch(p$type %||% "positive", probability = 1 - 1e-4, power = 1.9, 1e4)
    })
    names(large) <- purrr::map_chr(entry$parameters, "name")
    large <- entry$large %||% large
    cases <- c(entry$tests, lapply(corners(entry), as.list), list(large))
    # Leave out combinations which aren't allowed
    cases <- Filter(\(p) do.call(evaluate, c(entry$valid %||% "TRUE", p)), cases)
    # and those with quantiles that overflow, because JSON has no infinite numbers
    cases <- Filter(
      \(p) all(is.finite(quantiles(make_dist(entry, p), probs))),
      cases
    )
    input <- lapply(cases, \(parameters) {
      x <- quantiles(make_dist(entry, parameters), probs)
      list(name = name, parameters = parameters, x = x, p = probs)
    })
    output <- system2(
      "node",
      here::here("tests/evaluate.mjs"),
      input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
      stdout = TRUE
    ) |>
      jsonlite::fromJSON(simplifyDataFrame = FALSE)
    expect_length(output, length(cases))
    for (i in seq_along(cases)) {
      dist <- make_dist(entry, cases[[i]])
      x <- input[[i]]$x
      label <- paste0(name, "(", toString(cases[[i]]), ")")
      js <- output[[i]]
      # Zero has a probability, not a density, if the distribution is mixed
      zero <- if (is_mixed(entry)) cdf1(dist, 0) else 0
      expect_equal(js$zero, zero, tolerance = tolerance, label = paste(label, "zero"))
      f <- !is_mixed(entry) | x > 0
      expect_equal(
        js$pdf[f],
        dens1(dist, x[f]),
        tolerance = tolerance,
        label = paste(label, "pdf")
      )
      expect_equal(
        js$cdf,
        cdf1(dist, x),
        tolerance = tolerance,
        label = paste(label, "cdf")
      )
      expect_equal(
        js$survival,
        1 - cdf1(dist, x),
        tolerance = tolerance,
        label = paste(label, "survival")
      )
      if (is_mixed(entry)) {
        # Those from dist_tweedie() have errors of about 1e-4, so use its cdf
        expect_equal(js$quantile[x == 0], x[x == 0], label = paste(label, "quantile"))
        expect_equal(
          cdf1(dist, js$quantile[f]),
          probs[f],
          tolerance = 1e-8,
          label = paste(label, "cdf of quantile")
        )
      } else {
        expect_equal(
          js$quantile,
          unname(x),
          tolerance = 1e-8,
          label = paste(label, "quantile")
        )
      }
      # Use the formulas, tested in test-facts.R, if the moments exist, because some
      # in distributional overflow for large parameters
      moment <- \(fact, default) {
        if (applies(entry$facts[[fact]], cases[[i]])) {
          do.call(evaluate, c(entry$facts[[fact]]$r, cases[[i]]))
        } else if (!is.null(entry$facts[[fact]]$r_otherwise)) {
          do.call(evaluate, c(entry$facts[[fact]]$r_otherwise, cases[[i]]))
        } else {
          default
        }
      }
      expected_mean <- moment("mean", mean(dist))
      expected_sd <- sqrt(moment("variance", variance(dist)))
      expect_equal(as.numeric(js$mean), expected_mean, label = paste(label, "mean"))
      expect_equal(as.numeric(js$sd), expected_sd, label = paste(label, "sd"))
      if (
        name %in%
          c(
            "bernoulli",
            "binomial",
            "logarithmic",
            "negative-binomial",
            "poisson",
            "poisson-inverse-gaussian"
          )
      ) {
        counts <- seq(0, max(js$modes) + 2)
        f <- dens1(dist, counts)
        modes <- counts[f > max(f) * (1 - 1e-8)]
        expect_equal(js$modes, modes, label = paste(label, "modes"))
      }
    }
  }
})

test_that("JavaScript survival functions are accurate in the far tail", {
  skip_if(Sys.which("node") == "", "node is not installed")
  # 1 - cdf rounds to 0 here
  x <- c(10, 15)
  input <- list(list(
    name = "gamma",
    parameters = list(shape = 3, rate = 5),
    x = x,
    p = c(0.1, 0.9)
  ))
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  ratio <- output[[1]]$survival / pgamma(x, 3, 5, lower.tail = FALSE)
  expect_equal(ratio, c(1, 1), tolerance = 1e-10)
})

test_that("fixed axes have limits that the figures can use", {
  fixed <- Filter(\(entry) !is.null(entry$axes), univariate)
  for (name in names(fixed)) {
    # YAML reads some names, such as y, as TRUE
    axes <- widget_data(name)$axes
    expect_named(axes, c("xlim", "ylim"), label = name)
    expect_true(diff(axes$xlim) > 0 && diff(axes$ylim) > 0, label = name)
  }
})
