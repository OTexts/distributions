test_that("the figures in R and JavaScript use the same colours", {
  js <- paste(readLines(here::here("js/colours.js")), collapse = "\n") |>
    stringr::str_match_all('(\\w+): "(#\\w{6})"')
  expect_equal(setNames(js[[1]][, 3], js[[1]][, 2]), colours)
  expect_in(colours, c(otexts::book_colours(), "#000000"))
})

test_that("the R code shown in chapters uses the same colours", {
  chapters <- list.files(here::here(), pattern = "\\.qmd$", full.names = TRUE)
  used <- unlist(lapply(chapters, readLines)) |>
    stringr::str_extract_all('(?<=")#[0-9A-Fa-f]{6}(?=")') |>
    unlist()
  expect_in(used, colours)
})
