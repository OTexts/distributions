# The JavaScript used in the interactive figures must agree with distributional

test_that("JavaScript functions agree with distributional", {
  skip_if(Sys.which("node") == "", "node is not installed")
  probs <- c(0.001, 0.05, 0.5, 0.95, 0.999)
  corners <- function(entry) {
    ranges <- lapply(entry$parameters, \(p) c(p$range, p$default))
    names(ranges) <- purrr::map_chr(entry$parameters, "name")
    asplit(expand.grid(ranges), 1)
  }
  for (name in names(entries)) {
    entry <- entries[[name]]
    # The extremes of the sliders, as well as the usual test values
    cases <- c(entry$tests, lapply(corners(entry), as.list))
    input <- lapply(cases, \(parameters) {
      x <- unlist(quantile(make_dist(entry, parameters), probs))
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
      expect_equal(js$pdf, dens1(dist, x), tolerance = 1e-8, label = paste(label, "pdf"))
      expect_equal(js$cdf, cdf1(dist, x), tolerance = 1e-8, label = paste(label, "cdf"))
      expect_equal(
        js$quantile,
        unname(x),
        tolerance = 1e-8,
        label = paste(label, "quantile")
      )
      expect_equal(js$mean, mean(dist), label = paste(label, "mean"))
      expect_equal(js$sd, sqrt(variance(dist)), label = paste(label, "sd"))
    }
  }
})
