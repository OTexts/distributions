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

test_that("distributions covered only in a general chapter have a section", {
  others <- unlist(yaml::read_yaml(here::here("data/finder.yml"))$others)
  for (name in names(others)) {
    target <- strsplit(others[[name]], "#")[[1]]
    chapter <- readLines(here::here(target[1]))
    expect_true(
      any(grepl(paste0("{#", target[2], "}"), chapter, fixed = TRUE)),
      label = name
    )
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

test_that("the code shown to readers downloads the data", {
  expect_equal(
    download_data('x <- read_csv("data/a.csv") |>'),
    'x <- read_csv(\n  "https://OTexts.com/distributions/data/a.csv"\n) |>'
  )
  expect_equal(
    download_data('read_csv("data/a.csv", show_col_types = FALSE)$x'),
    paste0(
      'read_csv(\n  "https://OTexts.com/distributions/data/a.csv",\n',
      '  show_col_types = FALSE\n)$x'
    )
  )
  # Every file that is read exists, and is changed to a download
  lines <- unlist(lapply(
    list.files(here::here(), "\\.qmd$", full.names = TRUE),
    readLines
  ))
  read <- grep('^[^`]*"data/[^"]+"', lines, value = TRUE)
  expect_gt(length(read), 0)
  files <- stringr::str_extract(read, '"(data/[^"]+)"', group = 1)
  expect_true(all(file.exists(here::here(files))))
  expect_no_match(download_data(read), '"data/')
})
