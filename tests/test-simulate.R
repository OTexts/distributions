# The random values in js/simulate.js must come from the right distributions

# Run some JavaScript which uses `input`, with the same random numbers every time
run_js <- function(code, input) {
  script <- paste0(
    "import { sampler, sumHistogram } from '",
    here::here("js/simulate.js"),
    "'; import { distributions } from '",
    here::here("js/distributions.js"),
    "'; import { readFileSync } from 'node:fs';",
    "const input = JSON.parse(readFileSync(0, 'utf8'));",
    # The mulberry32 generator
    "let state = 1967;
    Math.random = () => {
      let t = (state = (state + 0x6d2b79f5) | 0);
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 2 ** 32;
    };",
    "console.log(JSON.stringify(input.map(",
    code,
    ")));"
  )
  system2(
    "node",
    c("--input-type=module", "-e", shQuote(script)),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
}

test_that("simulated values have the right distribution", {
  skip_if(Sys.which("node") == "", "node is not installed")
  size <- 50000
  probs <- c(0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99)
  for (name in names(univariate)) {
    entry <- univariate[[name]]
    # The ends of the sliders as well as the usual test values
    ranges <- lapply(entry$parameters, \(p) c(p$range, p$default))
    names(ranges) <- purrr::map_chr(entry$parameters, "name")
    cases <- c(entry$tests, lapply(asplit(expand.grid(ranges), 1), as.list))
    cases <- Filter(\(p) do.call(evaluate, c(entry$valid %||% "TRUE", p)), cases)
    input <- lapply(cases, \(p) {
      list(name = name, parameters = p, x = I(quantiles(make_dist(entry, p), probs)))
    })
    input <- Filter(\(d) all(is.finite(d$x)), input)
    # The proportion of values up to each quantile, and the cdf there
    output <- run_js(
      sprintf(
        "({ name, parameters, x }) => {
          const draw = sampler(name, parameters);
          const values = Array.from({ length: %d }, draw);
          // Rounding can put an atom on either side of its value
          const near = x.map((q) => q + 1e-9 * Math.abs(q));
          return {
            proportion: near.map((q) => values.filter((v) => v <= q).length / values.length),
            cdf: near.map((q) => distributions[name].cdf(q, parameters)),
          };
        }",
        size
      ),
      input
    )
    for (i in seq_along(input)) {
      p <- output[[i]]$cdf
      se <- sqrt(pmax(p * (1 - p), 1e-4) / size)
      z <- max(abs(output[[i]]$proportion - p) / se)
      expect_lt(z, 5.5, label = paste0(name, "(", toString(input[[i]]$parameters), ")"))
    }
  }
})

test_that("the histogram of standardised sums has the right heights", {
  skip_if(Sys.which("node") == "", "node is not installed")
  # Distributions of the sum of 5 variables
  cases <- list(
    list("exponential", list(rate = 2), FALSE, dist_gamma(5, 2)),
    list("normal", list(mu = 3, sigma = 2), FALSE, dist_normal(15, sqrt(20))),
    list("bernoulli", list(prob = 0.3), TRUE, dist_binomial(5, 0.3)),
    list("poisson", list(lambda = 4), TRUE, dist_poisson(20)),
    list("poisson", list(lambda = 200), TRUE, dist_poisson(1000))
  )
  input <- lapply(cases, \(d) list(name = d[[1]], parameters = d[[2]], discrete = d[[3]]))
  output <- run_js(
    "({ name, parameters, discrete }) => {
      const histogram = sumHistogram(name, parameters, { n: 5, discrete });
      // In two parts, as in the figure
      histogram.add(40000);
      histogram.add(100000);
      return histogram.bars();
    }",
    input
  )
  for (i in seq_along(cases)) {
    total <- cases[[i]][[4]]
    bars <- dplyr::bind_rows(output[[i]])
    expect_equal(bars$x1[-1], head(bars$x2, -1))
    expect_lte(bars$x1[1], -4 + 1e-9)
    expect_gte(tail(bars$x2, 1), 4 - 1e-9)
    edges <- mean(total) + c(bars$x1, tail(bars$x2, 1)) * sqrt(variance(total))
    if (cases[[i]][[3]]) {
      # Halfway between integers, so that no value is on the side of a bar
      expect_equal(edges %% 1, rep(0.5, length(edges)))
    }
    expected <- diff(cdf1(total, edges))
    expect_lt(max(abs(bars$y * (bars$x2 - bars$x1) - expected)), 0.008)
  }
})
