# The entries in people.qmd, from data/people.yml. Needs R/book.R

people_data <- function() {
  people <- yaml::read_yaml(here::here("data/people.yml"))
  surnames <- purrr::map_chr(people, \(p) p$surname %||% sub(".* ", "", p$name))
  key <- stringi::stri_trans_general(paste(surnames, names(people)), "Latin-ASCII")
  purrr::map2(people, surnames, \(p, surname) {
    c(p[names(p) != "surname"], surname = surname)
  })[
    order(tolower(key))
  ]
}

# The people linked in each chapter, by file name in the order of the book
people_links <- function() {
  chapters <- unlist(yaml::read_yaml(here::here("_quarto.yml"))$book$chapters)
  chapters <- setdiff(grep("\\.qmd$", chapters, value = TRUE), "people.qmd")
  purrr::map(purrr::set_names(chapters), \(chapter) {
    text <- readLines(here::here(chapter), warn = FALSE)
    unique(unlist(stringr::str_extract_all(text, "(?<=\\]\\(people\\.qmd#)[^)]*")))
  })
}

# "Gamma distribution" is only "Gamma" in the list of chapters
chapter_title <- function(chapter) {
  title <- grep("^# ", readLines(here::here(chapter), warn = FALSE), value = TRUE)[1]
  stringr::str_remove(title, "^# ") |>
    stringr::str_remove(" \\{.*") |>
    stringr::str_remove("( an?)? distributions?$")
}

# A badge, styled in book.scss
wikipedia_badge <- function(page) {
  language <- stringr::str_match(page, "^([a-z]{2}):")[, 2]
  url <- paste0(
    "https://",
    dplyr::coalesce(language, "en"),
    ".wikipedia.org/wiki/",
    utils::URLencode(sub("^[a-z]{2}:", "", page))
  )
  # Brackets would end the link
  url <- gsub(")", "%29", gsub("(", "%28", url, fixed = TRUE), fixed = TRUE)
  languages <- c(de = "German", es = "Spanish", fr = "French")
  note <- if (is.na(language)) "" else paste0(" (", languages[[language]], ")")
  paste0("[[]{.bi .bi-wikipedia} Wikipedia", note, "](", url, "){.wikipedia-badge}")
}

people_list <- function(people = people_data(), links = people_links()) {
  entries <- purrr::imap_chr(people, \(p, id) {
    chapters <- names(purrr::keep(links, \(ids) id %in% ids))
    see <- purrr::map_chr(chapters, \(file) {
      paste0("[", chapter_title(file), "](", file, ")")
    })
    paste(
      c(
        paste0(
          "[**",
          p$name,
          "**]{#",
          id,
          "}",
          if (!is.null(p$lived)) paste0(" (", p$lived, ")"),
          ". ",
          p$who,
          "."
        ),
        p$text,
        p$history,
        if (length(see) > 0) paste0("Mentioned in: ", toString(see), "."),
        if (!is.null(p$wikipedia)) wikipedia_badge(p$wikipedia)
      ),
      collapse = "\n"
    )
  })
  initials <- toupper(substr(
    stringi::stri_trans_general(purrr::map_chr(people, "surname"), "Latin-ASCII"),
    1,
    1
  ))
  sections <- split(entries, initials)
  knitr::asis_output(paste0(
    "## ",
    names(sections),
    " {#",
    tolower(names(sections)),
    "}\n\n",
    purrr::map_chr(sections, paste, collapse = "\n\n"),
    collapse = "\n\n"
  ))
}
