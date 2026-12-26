test_that("each relationship holds", {
  for_each_case(
    \(entry, name, parameters, label) {
      X <- make_dist(entry, parameters)
      p <- c(0.05, 0.3, 0.5, 0.9)
      # For a multivariate distribution, x is a matrix with a point in each row
      x <- if (is_multivariate(entry)) points_of(X, 5) else quantiles(X, p)
      for (related in entry$related) {
        sides <- lapply(related[c("lhs", "rhs")], \(expr) {
          do.call(evaluate, c(expr, parameters, list(X = X, x = x, p = p)))
        })
        expect_equal(
          sides$lhs,
          sides$rhs,
          tolerance = related$tolerance %||% 1e-6,
          label = paste(label, related$type, related$to)
        )
      }
    },
    entries = entries
  )
})
