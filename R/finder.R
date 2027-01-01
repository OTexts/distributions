# The distribution finder (finder.qmd). The facts come from data/distributions, and the
# rest from data/finder.yml. Needs R/book.R. finder() in js/widgets.js does the filtering

finder_supports <- c(
  real = "Any real number",
  positive = "Positive values",
  interval = "An interval",
  counts = "Counts with no upper limit",
  finite = "A finite set of values",
  vector = "Several variables"
)
finder_shapes <- c(
  symmetric = "Symmetric",
  right = "Skewed to the right",
  left = "Skewed to the left"
)
finder_tails <- c(light = "Light", heavy = "Heavy", power = "Power-law")

# The entries which have a data file, in the order of the book
finder_data <- function() {
  extra <- yaml::read_yaml(here::here("data/finder.yml"))$distributions
  d <- distribution_data()
  chapters <- unlist(yaml::read_yaml(here::here("_quarto.yml"))$book$chapters)
  position <- match(purrr::map_chr(d, "chapter"), tools::file_path_sans_ext(chapters))
  names <- names(d)[order(position)]
  missing <- setdiff(names, names(extra))
  if (length(missing) > 0) {
    stop("No entry in data/finder.yml for ", toString(missing))
  }
  purrr::map2(d[names], extra[names], \(d, e) {
    dist <- finder_example(d, e)
    e$support <- e$support %||% finder_support(d, dist)
    e$dist <- dist
    c(e, list(facts = d))
  })
}

# The distribution with its default parameters, or the one to draw in the sketch
finder_example <- function(d, e) {
  if (!is.null(e$sketch)) {
    return(eval(parse(text = e$sketch)))
  }
  parameters <- lapply(d$parameters, `[[`, "default")
  names(parameters) <- purrr::map_chr(d$parameters, "name")
  do.call(getExportedValue("distributional", d$constructor), parameters)
}

finder_support <- function(d, dist) {
  if (is_multivariate(d)) {
    return("vector")
  }
  limits <- is.finite(as.numeric(unlist(quantile(dist, c(0, 1)))))
  if ("mass" %in% names(d$facts)) {
    if (limits[2]) "finite" else "counts"
  } else if (all(limits)) {
    "interval"
  } else if (limits[1]) {
    "positive"
  } else {
    "real"
  }
}

without_distribution <- function(x) sub(" distribution$", "", x)
italic_t <- function(x) gsub("\\bt\\b", "*t*", x)

# What finder() needs to know, for ojs_define(). The options are only those that some
# distribution has
finder_spec <- function(entries = finder_data()) {
  uses <- unlist(yaml::read_yaml(here::here("data/finder.yml"))$uses)
  items <- purrr::imap(entries, \(e, name) {
    names <- c(e$facts$name, without_distribution(e$facts$aliases), names(e$variants))
    list(
      id = paste0("finder-", name),
      names = as.list(names),
      text = paste(c(e$summary, uses[unlist(e$uses)]), collapse = " "),
      support = list(e$support),
      shape = as.list(e$shape),
      # A power law is one kind of heavy tail
      tails = as.list(union(e$tails, if ("power" %in% e$tails) "heavy")),
      parameters = list(as.character(min(length(e$facts$parameters), 3))),
      uses = as.list(e$uses)
    )
  })
  filter <- function(key, label, options) {
    used <- unlist(purrr::map(items, key))
    list(key = key, label = label, options = as.list(options[names(options) %in% used]))
  }
  list(
    items = unname(items),
    filters = list(
      filter("support", "Support", finder_supports),
      filter("shape", "Shape", finder_shapes),
      filter(
        "tails",
        "Tails",
        replace(finder_tails, "heavy", "Heavy (including power-law)")
      ),
      filter("parameters", "Parameters", c("1" = "1", "2" = "2", "3" = "3 or more")),
      filter("uses", "Used for", uses)
    )
  )
}

# ---- The list of distributions, which finder() filters ----

variant_links <- function(name, variants) {
  sections <- purrr::map_chr(variants, \(section) {
    if (is.null(section)) "" else paste0("#", section)
  })
  paste0("[", italic_t(names(variants)), "](", name, ".qmd", sections, ")")
}

finder_list <- function(entries = finder_data()) {
  or <- \(x) paste(x, collapse = " or ")
  cards <- purrr::imap_chr(entries, \(e, name) {
    n <- length(e$facts$parameters)
    properties <- c(
      math(e$facts$support$tex),
      paste(n, if (n == 1) "parameter" else "parameters"),
      if (length(e$shape) == 3) {
        "symmetric or skewed"
      } else if (length(e$shape) == 2) {
        "skewed to the right or left"
      } else {
        tolower(finder_shapes[unlist(e$shape)])
      },
      if (length(e$tails) > 0) {
        paste(tolower(or(finder_tails[unlist(e$tails)])), "tail")
      }
    )
    others <- c(
      if (length(e$facts$aliases) > 0) {
        paste("Other names:", toString(italic_t(without_distribution(e$facts$aliases))))
      },
      if (length(e$variants) > 0) {
        paste("Also covers:", toString(variant_links(e$facts$chapter, e$variants)))
      }
    )
    paste0(
      "::: {#finder-",
      name,
      " .finder-item}\n",
      sketch(e$dist, e$facts),
      "\n\n",
      "::: {.finder-text}\n",
      "**",
      chapter_link(e$facts$chapter, e$facts$name),
      "**\n\n",
      e$summary,
      "\n\n",
      "[",
      paste(properties, collapse = " · "),
      "]{.finder-properties}\n",
      if (length(others) > 0) {
        paste0("\n[", paste(others, collapse = ". "), "]{.finder-others}\n")
      },
      ":::\n:::\n"
    )
  })
  knitr::asis_output(paste(cards, collapse = "\n"))
}

# Every name in alphabetical order, linked to where it is covered
name_index <- function(entries = finder_data()) {
  names <- purrr::imap(entries, \(e, name) {
    aliases <- without_distribution(e$facts$aliases)
    main <- chapter_link(e$facts$chapter, e$facts$name)
    list(
      name = c(e$facts$name, aliases, names(e$variants)),
      text = c(
        main,
        if (length(aliases) > 0) paste0(italic_t(aliases), ": ", main),
        if (length(e$variants) > 0) {
          paste0(variant_links(e$facts$chapter, e$variants), ": ", e$facts$name)
        }
      )
    )
  })
  others <- yaml::read_yaml(here::here("data/finder.yml"))$others
  names$others <- list(
    name = names(others),
    text = paste0("[", names(others), "](", others, ")")
  )
  text <- unlist(purrr::map(names, "text"), use.names = FALSE)
  key <- stringr::str_remove_all(unlist(purrr::map(names, "name")), "[^\\p{L} -]")
  knitr::asis_output(paste0("- ", text[stringr::str_order(key)], collapse = "\n"))
}

# A small drawing of a density or mass function, or a sample from a multivariate
# distribution
sketch <- function(dist, d) {
  width <- 120
  height <- 60
  scale <- \(x, limits, size) (x - limits[1]) / diff(limits) * size
  path <- \(d, ...) {
    paste0('<path d="', d, '" stroke="', colours[["curve"]], '" ', ..., "/>")
  }
  svg <- if (is_multivariate(d)) {
    x <- generate(dist, 150)[[1]][, 1:2]
    x <- apply(x, 2, \(x) scale(x, range(x), 1))
    points <- as.data.frame(table(x = 4 + 112 * x[, 1], y = 56 - 52 * x[, 2]))
    points <- points[points$Freq > 0, ]
    # A larger dot for repeated values
    dots <- split(points, points$Freq) |>
      purrr::map_chr(\(p) {
        at <- sprintf(
          "M%.1f %.1fh0",
          as.numeric(as.character(p$x)),
          as.numeric(as.character(p$y))
        )
        size <- 2.5 * sqrt(min(p$Freq[1], 9))
        path(paste(at, collapse = ""), 'stroke-linecap="round" stroke-width="', size, '"')
      })
    paste(dots, collapse = "")
  } else if ("mass" %in% names(d$facts)) {
    limits <- finder_limits(dist, d)
    x <- seq(limits[1], limits[2])
    y <- scale(density(dist, x)[[1]], c(0, max(density(dist, x)[[1]])), height - 5)
    x <- scale(x, limits + c(-1, 1), width)
    path(
      paste(sprintf("M%.1f %dv-%.1f", x, height - 1, y), collapse = ""),
      'stroke-width="3"'
    )
  } else {
    limits <- finder_limits(dist, d)
    x <- seq(limits[1], limits[2], length.out = 200)
    y <- finder_density(dist, x)
    y <- height - 1 - scale(y, c(0, max(y)), height - 5)
    at <- sprintf("%.1f %.1f", scale(x, limits, width), y)
    path(paste0("M", paste(at, collapse = "L")), 'fill="none" stroke-width="2"')
  }
  base <- if (!is_multivariate(d)) {
    '<path d="M0 59.5H120" stroke="#999" stroke-width="1"/>'
  }
  paste0(
    '<svg class="finder-sketch" viewBox="0 0 120 60" aria-hidden="true">',
    base,
    svg,
    "</svg>"
  )
}

# The Studentised Range distribution has no density() method, so use the slope of the cdf
finder_density <- function(dist, x) {
  if (family(dist) != "studentized_range") {
    return(density(dist, x)[[1]])
  }
  step <- 0.01
  (cdf(dist, x + step)[[1]] - cdf(dist, x - step)[[1]]) / (2 * step)
}

# The interval to draw, which must not be too wide if the tails are heavy
finder_limits <- function(dist, d) {
  q <- as.numeric(unlist(quantile(dist, c(0.001, 0.25, 0.75, 0.999))))
  if (anyNA(q)) {
    # A Categorical distribution has no quantiles
    return(range(which(density(dist, 1:100)[[1]] > 0)))
  }
  if ("mass" %in% names(d$facts)) {
    return(q[c(1, 4)])
  }
  spread <- 4 * (q[3] - q[2])
  limits <- c(max(q[1], q[2] - spread), min(q[4], q[3] + spread))
  limits + c(-0.05, 0.05) * diff(limits)
}
