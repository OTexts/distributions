test_that("the figures in R and JavaScript use the same colours", {
  js <- paste(readLines(here::here("js/colours.js")), collapse = "\n") |>
    stringr::str_match_all('(\\w+): "(#\\w{6})"')
  expect_equal(setNames(js[[1]][, 3], js[[1]][, 2]), colours)
  expect_in(colours, c(otexts::book_colours(), "#000000"))
})
