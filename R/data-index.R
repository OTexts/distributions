# The table in data-index.qmd, from data/examples.yml. Needs R/people.R for chapter_title()

example_data <- function() {
  yaml::read_yaml(here::here("data/examples.yml"))
}

# The headings of a chapter, named by their ids, which Quarto makes from the text if not given
section_titles <- function(chapter) {
  lines <- readLines(here::here(chapter), warn = FALSE)
  in_code <- cumsum(grepl("^```", lines)) %% 2 == 1
  parts <- stringr::str_match(
    lines[!in_code],
    "^##+ ([^{]+?)\\s*(?:\\{#([\\w-]+)[^}]*\\})?$"
  )
  parts <- parts[!is.na(parts[, 1]), , drop = FALSE]
  made <- tolower(parts[, 2]) |>
    stringr::str_remove_all("[^\\w\\s.-]") |>
    stringr::str_replace_all("\\s+", "-")
  purrr::set_names(parts[, 2], dplyr::coalesce(parts[, 3], made))
}

# Links to sections such as "gamma.qmd#example". The text is the name of the chapter, or
# the titles of the sections if there are several in the same chapter
section_links <- function(sections) {
  chapters <- sub("#.*", "", sections)
  links <- purrr::map_chr(unique(chapters), \(chapter) {
    here <- sections[chapters == chapter]
    title <- chapter_title(chapter)
    if (length(here) == 1) {
      return(paste0("[", title, "](", here, ")"))
    }
    titles <- section_titles(chapter)[sub(".*#", "", here)]
    paste0(title, ": ", toString(paste0("[", titles, "](", here, ")")))
  })
  paste(links, collapse = "<br>")
}

example_source <- function(d) {
  if (!is.null(d$file)) {
    paste0("[`", d$file, "`](data/", d$file, ")")
  } else if (!is.null(d$object)) {
    package <- if (is.null(d$package)) "R" else paste0("**", d$package, "**")
    paste0("`", d$object, "` in ", package)
  } else {
    "Code in the chapter"
  }
}

example_table <- function(examples = example_data()) {
  tibble::tibble(
    Data = purrr::map_chr(examples, "data"),
    Source = purrr::map_chr(examples, example_source),
    `Described in` = purrr::map_chr(examples, \(d) section_links(d$described)),
    `Also used in` = purrr::map_chr(examples, \(d) section_links(d$used))
  ) |>
    knitr::kable(format = "pipe")
}
