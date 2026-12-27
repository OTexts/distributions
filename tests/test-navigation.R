source(here::here("R/navigation.R"))

# A page of a book with chapters index, a, b, c and d, as written by Quarto
page_html <- function(previous, following) {
  sidebar <- paste0(
    '  <a href="./',
    c("", "a.html", "b.html", "c.html", "d.html"),
    '" class="sidebar-item-text sidebar-link">\n <span class="menu-text">',
    c("Home", "A", "Student's <em>t</em>", "C", "D"),
    "</span></a>\n",
    collapse = ""
  )
  button <- \(side, to) {
    paste0(
      '  <div class="nav-page nav-page-',
      side,
      '">\n',
      if (!is.null(to)) {
        paste0('      <a href="./', to, '.html">', to, "</a>          \n")
      },
      "  </div>\n"
    )
  }
  paste0(
    if (!is.null(following)) paste0('<link href="./', following, '.html" rel="next">\n'),
    if (!is.null(previous)) paste0('<link href="./', previous, '.html" rel="prev">\n'),
    sidebar,
    button("previous", previous),
    button("next", following),
    "</nav>"
  )
}

# The chapters which the buttons and the links in the header go to
targets <- function(html) {
  find <- \(pattern) stringr::str_match(html, pattern)[, 2]
  list(
    buttons = c(
      find('nav-page-previous">\\n\\s*<a href="\\./([\\w-]+)\\.html'),
      find('nav-page-next">\\n\\s*<a href="\\./([\\w-]+)\\.html')
    ),
    links = c(
      find('<link href="\\./([\\w-]+)\\.html" rel="prev">'),
      find('<link href="\\./([\\w-]+)\\.html" rel="next">')
    )
  )
}
expect_targets <- function(html, previous, following) {
  expected <- c(previous, following)
  expect_equal(targets(html), list(buttons = expected, links = expected))
}

test_that("the buttons skip unwritten chapters", {
  unwritten <- c("a", "c")
  skip <- \(page, ...) skip_unwritten(page_html(...), page, unwritten)
  expect_targets(skip("index", NULL, "a"), NA_character_, "b")
  expect_targets(skip("b", "a", "c"), "index", "d")
  expect_targets(skip("d", "c", NULL), "b", NA_character_)
  # From an unwritten chapter
  expect_targets(skip("c", "b", "d"), "b", "d")
})

test_that("there is no button if no chapter in that direction is written", {
  html <- skip_unwritten(page_html("a", "c"), "b", c("c", "d"))
  expect_targets(html, "a", NA_character_)
})

test_that("titles with markup are kept, and other pages are unchanged", {
  html <- skip_unwritten(page_html("index", "b"), "a", character())
  expect_match(
    html,
    '<span class="nav-page-text">Student\'s <em>t</em></span>',
    fixed = TRUE
  )
  expect_match(html, 'aria-label="Student\'s t"', fixed = TRUE)
  html <- page_html("a", "c")
  expect_equal(skip_unwritten(html, "404", "a"), html)
})

test_that("unwritten chapters are recognised", {
  dir <- withr::local_tempdir()
  writeLines(c("# A", "", "To be completed."), file.path(dir, "a.qmd"))
  writeLines(c("# B", "", "This is not To be completed."), file.path(dir, "b.qmd"))
  expect_equal(unwritten_chapters(dir), "a")
})

test_that("the front page links to the first written chapter", {
  dir <- withr::local_tempdir()
  chapters <- list("index.qmd", list(part = "P", chapters = c("a.qmd", "b.qmd")), "c.qmd")
  yaml::write_yaml(list(book = list(chapters = chapters)), file.path(dir, "_quarto.yml"))
  for (chapter in c("index", "b", "c")) {
    writeLines("Text", file.path(dir, paste0(chapter, ".qmd")))
  }
  writeLines("To be completed.", file.path(dir, "a.qmd"))
  expect_equal(first_chapter(dir), "b.qmd")
  writeLines("Text", file.path(dir, "a.qmd"))
  expect_equal(first_chapter(dir), "a.qmd")
})

test_that("every distribution chapter explains the name", {
  files <- list.files(here::here("data/distributions"), pattern = "yml$")
  for (chapter in sub("yml$", "qmd", files)) {
    text <- readLines(here::here(chapter))
    expect_true(any(grepl("{#name}", text, fixed = TRUE)), label = chapter)
  }
})
