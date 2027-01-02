# Every figure and table is numbered, with a caption, and mentioned in the text by number
chapters <- fs::dir_ls(here::here(), glob = "*.qmd")
text <- purrr::map(setNames(chapters, basename(chapters)), readLines, warn = FALSE)

# Labels are "{#tbl-x}" after a table, or a chunk option
labels <- purrr::map(text, \(x) {
  found <- stringr::str_match(
    x,
    "\\{#((?:tbl|fig)-[\\w-]+)|^(?:#|//)\\| label: ((?:tbl|fig)-[\\w-]+)"
  )
  na.omit(dplyr::coalesce(found[, 2], found[, 3]))
})

test_that("written tables have a caption and a label", {
  for (chapter in names(text)) {
    lines <- text[[chapter]]
    in_code <- cumsum(grepl("^\\s*```", lines)) %% 2 == 1
    rows <- grepl("^\\s*\\|.*\\|\\s*$", lines) & !in_code
    ends <- which(rows & !dplyr::lead(rows, default = FALSE))
    for (end in ends) {
      after <- paste(lines[end + 1:5], collapse = "\n")
      expect_match(after, "^\n: [^{][^|]*\\{#tbl-", label = paste0(chapter, ":", end))
    }
  }
})

test_that("tables and figures made by code have a caption and a label", {
  makes_table <- "kable\\(|key_facts\\(|related_distributions\\(|_table\\("
  # The only table on these pages is almost the whole page, so it needs neither
  for (chapter in setdiff(names(text), c("data-index.qmd", "software-names.qmd"))) {
    all <- paste(text[[chapter]], collapse = "\n")
    chunks <- stringr::str_extract_all(all, "(?ms)^```\\{(r|ojs)\\}.*?^```$")[[1]]
    for (chunk in chunks) {
      label <- stringr::str_match(chunk, "\\| label: (\\S+)")[2]
      name <- paste(chapter, label)
      if (grepl("^(tbl|fig)-", label)) {
        expect_match(chunk, paste0("\\| ", substr(label, 1, 3), "-cap: "), label = name)
      } else if (!grepl("include: false|output: false", chunk)) {
        expect_no_match(chunk, makes_table, label = name)
      }
    }
  }
})

test_that("labels are used only once in the book", {
  all <- unlist(labels, use.names = FALSE)
  expect_equal(all[duplicated(all)], character())
})

test_that("tables and figures are mentioned by number", {
  mentioned <- unlist(stringr::str_extract_all(
    unlist(text),
    "(?<=@)(tbl|fig)-[\\w-]*\\w"
  ))
  expect_in(mentioned, unlist(labels))
  # Those with nothing but tables are introduced as a whole
  look_up <- c("function-index.qmd", "notation.qmd", "property-tables.qmd")
  needed <- grep(
    "-key-facts$",
    unlist(labels[setdiff(names(labels), look_up)]),
    value = TRUE,
    invert = TRUE
  )
  expect_equal(setdiff(needed, mentioned), character())
  prose <- grep("code-summary", unlist(text), value = TRUE, invert = TRUE)
  vague <- "\\b([Tt]his|[Nn]ext) table\\b|table (above|below)"
  expect_equal(unname(grep(vague, prose, value = TRUE)), character())
})
