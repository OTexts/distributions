# Checks of the look-up pages against the text of the chapters. They are here, and not in
# test-finder.R and test-lookup.R, so that changing a chapter doesn't run those slow tests
source(here::here("R/finder.R"))
source(here::here("R/lookup.R"))

found <- finder_data()
book <- book_distributions()

test_that("variants are covered in the section given", {
  for (name in names(found)) {
    chapter <- readLines(here::here(paste0(entries[[name]]$chapter, ".qmd")))
    # Without links and other markup
    simplify <- \(x) tolower(gsub("\\]\\([^)]*\\)|[[*$^]", "", x))
    text <- simplify(paste(chapter, collapse = "\n"))
    for (variant in names(found[[name]]$variants)) {
      label <- paste(name, variant)
      # Without the superscript of Hotelling's T²
      expect_true(
        grepl(simplify(sub("²", "", variant)), text, fixed = TRUE),
        label = label
      )
      section <- found[[name]]$variants[[variant]]
      if (!is.null(section)) {
        expect_true(
          any(grepl(paste0("{#", section, "}"), chapter, fixed = TRUE)),
          label = label
        )
      }
    }
  }
})

test_that("links from the look-up pages go to sections that exist", {
  # In chapters that have been written
  pages <- c(
    map_list(book),
    density_table(book),
    fact_table(book, names(fact_labels))
  )
  links <- stringr::str_match_all(
    paste(pages, collapse = "\n"),
    "\\]\\(([\\w-]+)\\.qmd#([\\w-]+)\\)"
  )[[1]]
  expect_gt(nrow(links), 0)
  for (chapter in unique(links[, 2])) {
    lines <- readLines(here::here(paste0(chapter, ".qmd")))
    if ("To be completed." %in% lines) {
      next
    }
    ids <- stringr::str_match(lines, "\\{#([\\w-]+)")[, 2]
    headings <- stringr::str_match(lines, "^#+ ([^{]+?)\\s*$")[, 2]
    expect_in(links[links[, 2] == chapter, 3], c(ids, gsub(" ", "-", tolower(headings))))
  }
})
