# Quarto links the buttons at the bottom of each page to the chapters on either side,
# whether or not they have been written. Link to the nearest written chapters instead.
# Run by post-render.R, and used by the front page.

# As in sidebar.lua, a chapter is unwritten while it has the line "To be completed."
unwritten_chapters <- function(dir = here::here()) {
  files <- list.files(dir, pattern = "\\.qmd$", full.names = TRUE)
  unwritten <- purrr::map_lgl(files, \(f) {
    any(startsWith(readLines(f), "To be completed."))
  })
  tools::file_path_sans_ext(basename(files[unwritten]))
}

# The file of the first written chapter after the front page, which links to it
first_chapter <- function(dir = here::here()) {
  book <- yaml::read_yaml(file.path(dir, "_quarto.yml"))$book
  # This also has the titles of the parts
  files <- stringr::str_subset(unlist(book$chapters), "\\.qmd$")
  setdiff(files, c("index.qmd", paste0(unwritten_chapters(dir), ".qmd")))[1]
}

# The html of a page, where `page` is its name without .html. The order and titles of
# the chapters come from the sidebar.
skip_unwritten <- function(html, page, unwritten) {
  links <- stringr::str_match_all(
    html,
    '<a href="\\./([\\w-]*)(?:\\.html)?" class="sidebar-item-text[^>]*>\\s*<span class="menu-text">(.*?)</span>'
  )[[1]]
  chapters <- dplyr::if_else(links[, 2] == "", "index", links[, 2])
  position <- match(page, chapters)
  if (is.na(position)) {
    return(html) # such as 404.html
  }
  written <- which(!chapters %in% unwritten)
  html |>
    set_button(
      "prev",
      "previous",
      tail(written[written < position], 1),
      chapters,
      links[, 3]
    ) |>
    set_button("next", "next", head(written[written > position], 1), chapters, links[, 3])
}

# Replace the contents of one button, and the matching <link> in the header
set_button <- function(html, rel, side, i, chapters, titles) {
  button <- link <- ""
  if (length(i) == 1) {
    href <- paste0("./", chapters[i], ".html")
    label <- stringr::str_remove_all(titles[i], "<[^>]+>")
    text <- paste0('<span class="nav-page-text">', titles[i], "</span>")
    arrow <- \(way) paste0('<i class="bi bi-arrow-', way, '-short"></i>')
    text <- if (rel == "prev") paste(arrow("left"), text) else paste(text, arrow("right"))
    button <- stringr::str_glue(
      '      <a href="{href}" class="pagination-link" aria-label="{label}">\n        {text}\n      </a>\n',
      .trim = FALSE
    )
    link <- stringr::str_glue('<link href="{href}" rel="{rel}">\n', .trim = FALSE)
  }
  html |>
    stringr::str_replace(
      stringr::str_glue('(?s)(<div class="nav-page nav-page-{side}">\\n).*?(  </div>)'),
      \(x) paste0('<div class="nav-page nav-page-', side, '">\n', button, "  </div>")
    ) |>
    stringr::str_replace(
      stringr::str_glue('<link href="[^"]*" rel="{rel}">\\n'),
      \(x) link
    )
}

skip_unwritten_chapters <- function(files = otexts::quarto_output_files()) {
  unwritten <- unwritten_chapters()
  for (file in files[endsWith(files, ".html")]) {
    html <- readr::read_file(file)
    page <- tools::file_path_sans_ext(basename(file))
    readr::write_file(skip_unwritten(html, page, unwritten), file)
  }
}
