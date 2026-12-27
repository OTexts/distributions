# The relationship map, comparison tool, property tables and software names. Everything
# comes from data/distributions and _quarto.yml, apart from the names in data/software.yml.
# Needs R/book.R and R/finder.R. The interactive parts are in js/lookup.js

# ---- The distributions, and links to their chapters ----

# The chapter of a distribution, which can share it, as g-and-h and g-and-k do
chapter_of <- function(name, d) {
  if (!is.null(d$chapter)) {
    return(d$chapter)
  }
  if (file.exists(here::here(paste0(name, ".qmd")))) {
    return(name)
  }
  chapter <- unname(constructor_chapters[d$constructor])
  if (is.na(chapter)) name else sub("#.*", "", chapter)
}

# The data files in the order of the book, with the chapter and the part of the book added
book_distributions <- function() {
  parts <- yaml::read_yaml(here::here("_quarto.yml"))$book$chapters |>
    purrr::keep(is.list) |>
    purrr::map(\(p) setNames(rep(p$part, length(p$chapters)), p$chapters)) |>
    unlist()
  distributions <- purrr::imap(distribution_data(), \(d, name) {
    d$chapter <- chapter_of(name, d)
    # "Univariate continuous: positive values" is only "Positive values"
    d$group <- parts[[paste0(d$chapter, ".qmd")]] |>
      stringr::str_remove("^Univariate continuous: ") |>
      stringr::str_to_sentence()
    d
  })
  chapters <- purrr::map_chr(distributions, "chapter")
  distributions[order(match(paste0(chapters, ".qmd"), names(parts)), names(chapters))]
}

# Without the markup for italics
plain_name <- function(d) gsub("*", "", d$name, fixed = TRUE)

# Links in the data files go to sections of the chapter, and "given above" refers to it
link_from <- function(text, chapter) {
  text <- gsub("(given|defined) (\\[?)(above|below)\\b", "\\1 \\2in the chapter", text)
  gsub("](#", paste0("](", chapter, ".qmd#"), text, fixed = TRUE)
}

distribution_link <- function(d) chapter_link(d$chapter, d$name)

# ---- Relationship map ----

# The distribution which a relationship is with, or NA if it has no data file. If several
# share the chapter, they are told apart by the name that is displayed. A different name is
# for a variant covered in the chapter, such as the Logit-Normal in the one on the Beta
related_name <- function(related, distributions) {
  shared <- names(purrr::keep(distributions, \(d) d$chapter == related$to))
  match <- if (is.null(related$name)) {
    c(intersect(related$to, shared), shared)
  } else {
    names <- purrr::map_chr(distributions[shared], "name")
    shared[tolower(names) == tolower(related$name)]
  }
  if (length(match) == 0) NA_character_ else match[1]
}

# Each relationship between two distributions with data files
relationships <- function(distributions = book_distributions()) {
  purrr::imap(distributions, \(d, name) {
    to <- purrr::map_chr(d$related, related_name, distributions = distributions)
    keep <- !is.na(to) & to != name
    related <- d$related[keep]
    tibble::tibble(
      from = name,
      to = to[keep],
      type = purrr::map_chr(related, "type"),
      text = link_from(purrr::map_chr(related, "text"), d$chapter)
    )
  }) |>
    purrr::list_rbind()
}

# What relationshipMap() needs to know. The types of relationship used only a few times
# are grouped together
map_spec <- function(distributions = book_distributions()) {
  relations <- relationships(distributions)
  counts <- sort(table(relations$type), decreasing = TRUE)
  common <- names(counts)[counts >= 5]
  pairs <- relations |>
    dplyr::mutate(
      a = pmin(from, to),
      b = pmax(from, to),
      type = dplyr::if_else(type %in% common, type, "Other")
    ) |>
    dplyr::summarise(types = list(as.list(unique(type))), .by = c(a, b))
  groups <- unique(purrr::map_chr(distributions, "group"))
  list(
    nodes = purrr::imap(distributions, \(d, name) {
      list(
        id = name,
        name = plain_name(d),
        href = paste0(d$chapter, ".html"),
        group = match(d$group, groups) - 1
      )
    }) |>
      unname(),
    edges = purrr::pmap(pairs, \(a, b, types) list(a = a, b = b, types = types)),
    groups = as.list(groups),
    types = as.list(c(common, if (length(common) < length(counts)) "Other"))
  )
}

# The relationships in words, which are complete without the map. relationshipMap() copies
# the rows for the edge that is chosen
map_list <- function(distributions = book_distributions()) {
  relations <- relationships(distributions)
  items <- purrr::imap_chr(distributions, \(d, name) {
    rows <- relations[relations$from == name, ]
    # Relationships given only in the other chapter
    others <- setdiff(relations$from[relations$to == name], rows$to)
    paste0(
      "::: {.map-item #map-",
      name,
      "}\n\n<details><summary>",
      gsub("\\*(.*?)\\*", "<em>\\1</em>", d$name),
      "</summary>\n\n",
      "::: {.map-notation}\n",
      "[",
      d$name,
      " distribution](",
      d$chapter,
      ".qmd), ",
      math(paste(
        if (is_multivariate(d)) "\\boldsymbol{X}" else "X",
        "\\sim",
        d$notation
      )),
      "\n:::\n\n",
      paste0(
        "::: {.map-row data-to=\"",
        rows$to,
        "\"}\n**",
        purrr::map_chr(rows$to, \(to) distribution_link(distributions[[to]])),
        "** · ",
        rows$type,
        "\\\n",
        rows$text,
        "\n:::\n",
        recycle0 = TRUE,
        collapse = "\n"
      ),
      if (length(others) > 0) {
        paste0(
          "\nSee also ",
          knitr::combine_words(
            purrr::map_chr(others, \(to) distribution_link(distributions[[to]])),
            oxford_comma = FALSE
          ),
          ", which list their relationships with this distribution.\n"
        )
      },
      "\n</details>\n\n:::\n"
    )
  })
  knitr::asis_output(paste(items, collapse = "\n"))
}

# ---- Comparison ----

# The univariate distributions of numbers, for comparison() in js/lookup.js, which leaves
# out any without functions in js/distributions.js
comparison_spec <- function(distributions = book_distributions()) {
  distributions |>
    purrr::discard(\(d) is_multivariate(d) || has_labels(d)) |>
    purrr::imap(\(d, name) {
      c(widget_data(name), list(label = plain_name(d), group = d$group))
    }) |>
    unname()
}

# ---- Property tables ----

# The order in which a column of facts is sorted: those that always hold, those with a
# condition, those with no closed form or value, and those that aren't defined.
# (`fact$tex` would also match `text`)
fact_rank <- function(fact) {
  if (is.null(fact)) {
    4
  } else if (is.null(fact[["tex"]])) {
    3
  } else if (!is.null(fact$when)) {
    2
  } else {
    1
  }
}

# Text with a key for sortableTables(), which sorts by the text if there is no key
sort_key <- function(text, key) paste0("[", text, "]{data-key=\"", key, "\"}")

fact_cell <- function(d, fact) {
  value <- d$facts[[fact]]
  text <- if (is.null(value)) "–" else link_from(format_fact(value), d$chapter)
  paste0(sort_key("", fact_rank(value)), text)
}

# Whether a moment is finite, for the summary
finite_cell <- function(d, fact) {
  value <- d$facts[[fact]]
  if (is.null(value) || has_labels(d)) {
    sort_key("–", 5)
  } else if (!is.null(value$when)) {
    sort_key(paste("If", math(value$when)), 2)
  } else if (!is.null(value[["tex"]])) {
    sort_key("Always", 1)
  } else if (grepl("^(Does not exist|Infinite)", value$text %||% "")) {
    sort_key("Never", 4)
  } else {
    # Without a formula, the condition is only given in words
    sort_key(paste0("[See chapter](", d$chapter, ".qmd#key-facts)"), 3)
  }
}

property_table <- function(distributions, columns) {
  c(
    list(Distribution = purrr::map_chr(distributions, distribution_link)),
    purrr::map(columns, \(f) purrr::map_chr(distributions, f))
  ) |>
    tibble::as_tibble() |>
    knitr::kable(format = "pipe")
}

fact_table <- function(distributions, facts) {
  labels <- unname(fact_labels[facts])
  columns <- lapply(facts, \(fact) \(d) fact_cell(d, fact))
  property_table(distributions, setNames(columns, labels))
}

# A summary from the finder, so the values are those in the filters there
summary_table <- function(distributions = book_distributions(), entries = finder_data()) {
  choices <- function(field, options) {
    \(d) {
      values <- options[names(options) %in% unlist(entries[[d$file]][[field]])]
      if (length(values) == 0) {
        return(sort_key("–", 9))
      }
      key <- paste(match(names(values), names(options)), collapse = "")
      sort_key(stringr::str_to_sentence(paste(tolower(values), collapse = ", ")), key)
    }
  }
  skewness <- c(symmetric = "none", right = "right", left = "left")
  distributions <- purrr::imap(distributions, \(d, name) c(d, file = name))
  property_table(
    distributions[names(distributions) %in% names(entries)],
    list(
      Values = choices("support", finder_supports),
      Parameters = \(d) as.character(length(d$parameters)),
      Skewness = choices("shape", skewness),
      Tails = choices("tails", finder_tails),
      `Finite mean` = \(d) finite_cell(d, "mean"),
      `Finite variance` = \(d) {
        finite_cell(d, if (is_multivariate(d)) "covariance" else "variance")
      }
    )
  )
}

# The density or mass function, with the support
density_table <- function(distributions = book_distributions()) {
  supports <- unique(purrr::map_chr(distributions, \(d) d$support$tex))
  property_table(
    distributions,
    list(
      # Those with the same support are sorted together
      Support = \(d) sort_key(math(d$support$tex), match(d$support$tex, supports)),
      `Density or probability mass` = \(d) {
        fact <- intersect(c("density", "mass"), names(d$facts))[1]
        fact_cell(d, fact)
      }
    )
  )
}

# ---- Software names ----

software_data <- function() {
  yaml::read_yaml(here::here("data/software.yml"))$distributions
}

# Each parameter of the constructor, by name, as an R expression in the symbols of the
# book. If there is only a rate or a scale in the data file, the other is its reciprocal
parameter_expressions <- function(d) {
  names <- purrr::map_chr(d$parameters, "name")
  values <- setNames(lapply(names, as.name), names)
  if ("rate" %in% names) {
    values$scale <- values$scale %||% quote(1 / rate)
  }
  if ("scale" %in% names) {
    values$rate <- values$rate %||% quote(1 / scale)
  }
  values
}

# An R expression in the parameters of a distribution as TeX. Only for the simple
# arithmetic in data/software.yml
expression_tex <- function(text, d) {
  symbols <- setNames(
    purrr::map_chr(d$parameters, parameter_symbol),
    purrr::map_chr(d$parameters, "name")
  )
  e <- str2lang(as.character(text))
  e <- do.call(substitute, list(e, parameter_expressions(d)))
  # The precedence of the operator at the top of an expression
  level <- function(e) {
    if (!is.call(e)) {
      return(4)
    }
    switch(
      deparse(e[[1]]),
      "+" = 1,
      "-" = 1,
      "*" = 2,
      "/" = 2,
      "^" = 3,
      4
    )
  }
  tex <- function(e, minimum = 0) {
    if (is.name(e)) {
      symbol <- symbols[as.character(e)]
      if (is.na(symbol)) {
        stop("No parameter called ", e, " in the data file for ", d$name)
      }
      return(unname(symbol))
    }
    if (is.numeric(e)) {
      return(format(e))
    }
    if (level(e) < minimum) {
      return(paste0("(", tex(e), ")"))
    }
    f <- deparse(e[[1]])
    if (f == "(") {
      tex(e[[2]], minimum) # brackets are added where they are needed
    } else if (f == "-" && length(e) == 2) {
      paste0("-", tex(e[[2]], 2))
    } else if (f %in% c("+", "-")) {
      paste(tex(e[[2]]), f, tex(e[[3]], if (f == "-") 2 else 1))
    } else if (f == "*") {
      paste0(tex(e[[2]], 2), tex(e[[3]], 2))
    } else if (f == "/") {
      paste0(tex(e[[2]], 2), "/", tex(e[[3]], 3))
    } else if (f == "^") {
      paste0(tex(e[[2]], 4), "^{", tex(e[[3]]), "}")
    } else if (f == "exp") {
      paste0("e^{", tex(e[[2]]), "}")
    } else {
      stop("Can't write ", f, " as TeX")
    }
  }
  tex(e)
}

# A cell of the table: the function, with each argument on a line of its own
software_cell <- function(entries, d, wikipedia = FALSE) {
  if (is.null(entries)) {
    return("None")
  }
  if (!is.null(entries$call) || !is.null(entries$page)) {
    entries <- list(entries)
  }
  cells <- purrr::map_chr(entries, \(e) {
    values <- purrr::map_chr(e$args, expression_tex, d = d)
    lines <- if (wikipedia) {
      # The symbol alone if it is the same as ours
      c(
        paste0(
          "[",
          gsub("_", " ", e$page),
          "](https://en.wikipedia.org/wiki/",
          gsub("'", "%27", e$page),
          ")"
        ),
        math(ifelse(
          names(values) == gsub("\\^\\{(.)\\}", "^\\1", values),
          names(values),
          paste(names(values), "=", values)
        ))
      )
    } else {
      c(paste0("`", e$call, "`"), paste0("`", names(values), "` = ", math(values)))
    }
    only <- if (!is.null(e$only)) {
      symbols <- purrr::map_chr(names(e$only), expression_tex, d = d)
      values <- math(paste(symbols, "=", unlist(e$only)))
      paste("Only", knitr::combine_words(values))
    }
    paste(c(lines, only, e$note), collapse = "<br>")
  })
  paste(cells, collapse = "<br><br>")
}

software_table <- function(
  distributions = book_distributions(),
  names = software_data()
) {
  missing <- setdiff(names(distributions), names(names))
  if (length(missing) > 0) {
    stop("No entry in data/software.yml for ", toString(missing))
  }
  rows <- purrr::imap(distributions, \(d, name) {
    entry <- names[[name]]
    # The functions in base R are known by the one for the density, or the cdf
    base <- entry$base
    if (!is.null(base)) {
      prefix <- if (exists(paste0("d", base$call), "package:stats")) "d" else "p"
      base$call <- paste0(prefix, base$call)
    }
    arguments <- purrr::map_chr(d$parameters, \(p) {
      paste0("`", p$name, "` = ", math(parameter_symbol(p)))
    })
    tibble::tibble(
      Distribution = distribution_link(d),
      `**distributional**` = paste(
        c(paste0("`", d$constructor, "`"), arguments),
        collapse = "<br>"
      ),
      `Base R` = software_cell(base, d),
      SciPy = software_cell(entry$scipy, d),
      Stan = software_cell(entry$stan, d),
      Wikipedia = software_cell(entry$wikipedia, d, wikipedia = TRUE)
    )
  })
  knitr::kable(purrr::list_rbind(rows), format = "pipe")
}
