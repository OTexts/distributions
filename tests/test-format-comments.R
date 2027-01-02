# format-comments.lua hides the comments that control Air when the book is rendered

filtered <- function(text) {
  file <- withr::local_tempfile(lines = text, fileext = ".md")
  system2(
    "quarto",
    c("pandoc", file, "-t", "markdown", "-L", here::here("format-comments.lua")),
    stdout = TRUE
  )
}

test_that("only the comments that control Air are hidden", {
  expect_equal(
    filtered(c(
      "``` r",
      "# fmt: skip",
      "x <- 1",
      "",
      "# A note",
      "  # fmt: skip",
      "y <- 2",
      "```"
    )),
    c("``` r", "x <- 1", "", "# A note", "y <- 2", "```")
  )
  other <- c("``` python", "# fmt: skip", "x = 1", "```")
  expect_equal(filtered(other), other)
})
