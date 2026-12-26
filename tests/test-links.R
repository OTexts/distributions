# links.lua shows links to unwritten chapters as plain text, which would also
# hide a misspelt name, so check that every linked chapter is written or planned

test_that("linked chapters are written or planned", {
  chapters <- list.files(here::here(), pattern = "\\.qmd$")
  known <- c(
    tools::file_path_sans_ext(chapters),
    readLines(here::here("data/planned-chapters.txt"))
  )
  linked <- function(text) {
    stringr::str_match_all(text, "\\]\\(([^()\\s]+)\\.qmd")[[1]][, 2]
  }
  for (chapter in chapters) {
    text <- paste(readLines(here::here(chapter)), collapse = "\n")
    expect_equal(setdiff(linked(text), known), character(), label = chapter)
  }
  for (name in names(entries)) {
    related <- purrr::map_chr(entries[[name]]$related, "to")
    expect_equal(setdiff(related, known), character(), label = paste(name, "data"))
  }
})

test_that("each key fact links to the section which defines it", {
  expect_setequal(names(fact_sections), names(fact_labels))
  sections <- \(chapter) {
    headings <- readLines(here::here(chapter)) |>
      stringr::str_match("^## .*\\{#([\\w-]+)\\}")
    headings[, 2]
  }
  in_chapter <- c(
    sections("describing.qmd"),
    paste0("multivariate.qmd#", sections("multivariate.qmd"))
  )
  expect_in(c(fact_sections, "parameters", "support"), in_chapter)
})
