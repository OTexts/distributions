# Helpers which turn the files in data/distributions into the tables and figures of the
# chapters. Sourced by before-each-chapter.R and the tests.

# The data for one distribution or, with no name, a named list of them all
distribution_data <- function(name = NULL) {
  if (is.null(name)) {
    files <- list.files(here::here("data/distributions"), pattern = "\\.yml$")
    names <- tools::file_path_sans_ext(files)
    return(lapply(setNames(names, names), distribution_data))
  }
  # YAML such as [0.2, 10] is read as a list, because the types differ
  as_numbers <- function(x) if (is.list(x)) unlist(x) else x
  d <- yaml::read_yaml(here::here("data/distributions", paste0(name, ".yml")))
  # Two distributions can share a chapter
  d$chapter <- d$chapter %||% name
  d$parameters <- lapply(d$parameters, \(p) {
    p$range <- as_numbers(p$range)
    p
  })
  if (!is.null(d$axes)) {
    d$axes <- lapply(d$axes, as_numbers)
  }
  # The sets of parameters used in the tests can have vectors, and lists of rows
  d$tests <- lapply(d$tests, \(test) {
    lapply(test, \(p) {
      is_matrix <- is.list(p) && all(lengths(p) > 1)
      if (is_matrix) do.call(rbind, lapply(p, as_numbers)) else as_numbers(p)
    })
  })
  d
}

is_multivariate <- function(d) isTRUE(d$multivariate)

# Whether the outcomes are labels, so that moments are not defined
has_labels <- function(d) isTRUE(d$labels)

# Whether zero has positive probability, and the other values have a density
is_mixed <- function(d) "zero" %in% names(d$facts)

# The role of each colour in every chapter, as in js/colours.js. For groups, such
# as several shapes, use the default discrete scale, which has the same palette
colours <- c(
  curve = "#0072B2", # density, mass function or cdf
  area = "#56B4E9", # probabilities, and histograms of data or simulations
  mean = "#D55E00",
  median = "#009E73",
  mode = "#CC79A7",
  event = "#E69F00", # single observations or events
  reference = "#000000" # limits and other fixed values
)

math <- function(x) paste0("$", x, "$")

# Link to a chapter, or to a section such as "describing#cdf". links.lua removes the
# link if the chapter hasn't been written
chapter_link <- function(to, name = NULL) {
  file <- sub("(#|$)", ".qmd\\1", to)
  paste0("[", name %||% stringr::str_to_sentence(to), "](", file, ")")
}

# The facts in the order they are always listed. The probability of zero is only given
# for mixed distributions, which have a density for the other values. The survival and hazard
# functions are only given for lifetime distributions, and the probability
# generating function for counts
fact_labels <- c(
  density = "Density",
  mass = "Probability mass",
  zero = "Probability of zero",
  cdf = "Cdf",
  quantile = "Quantile function",
  mean = "Mean",
  median = "Median",
  mode = "Mode",
  variance = "Variance",
  covariance = "Covariances",
  correlation = "Correlations",
  skewness = "Skewness",
  kurtosis = "Excess kurtosis",
  entropy = "Entropy",
  moment = "$r$th moment about zero",
  cumulant = "$r$th cumulant",
  mgf = "Moment generating function",
  cf = "Characteristic function",
  pgf = "Probability generating function",
  survival = "Survival function",
  hazard = "Hazard function",
  marginal = "Marginal distributions",
  conditional = "Conditional distributions"
)
# The section which defines each one, in describing.qmd unless a chapter is given
fact_sections <- c(
  density = "density",
  mass = "density",
  zero = "support",
  cdf = "cdf",
  quantile = "quantiles",
  mean = "averages",
  median = "averages",
  mode = "averages",
  variance = "moments",
  skewness = "skewness-kurtosis",
  kurtosis = "skewness-kurtosis",
  entropy = "entropy",
  moment = "moments",
  cumulant = "generating-functions",
  mgf = "generating-functions",
  cf = "generating-functions",
  pgf = "generating-functions",
  survival = "hazard",
  hazard = "hazard",
  covariance = "multivariate.qmd#covariance",
  correlation = "multivariate.qmd#covariance",
  marginal = "multivariate.qmd#marginal",
  conditional = "multivariate.qmd#conditional"
)
optional_facts <- c("density", "mass", "zero", "pgf", "survival", "hazard")
multivariate_facts <- c("covariance", "correlation", "marginal", "conditional")
# These are rarely used, or not defined, for multivariate distributions
univariate_facts <- c(
  "cdf",
  "quantile",
  "median",
  "variance",
  "skewness",
  "kurtosis",
  "moment",
  "cumulant"
)
# These need numbers, not labels
number_facts <- c("variance", "skewness", "kurtosis", "moment", "cumulant", "mgf", "cf")

define <- function(label, section) {
  chapter <- ifelse(grepl("#", section), "", "describing.qmd#")
  paste0("[", label, "](", chapter, section, ")")
}

format_fact <- function(fact) {
  # `text` is for facts given in words
  value <- fact$text %||% if (is.null(fact$tex)) "No closed form" else math(fact$tex)
  if (!is.null(fact$when)) {
    value <- paste0(value, " if ", math(fact$when))
  }
  if (!is.null(fact$note)) {
    # A note starting with a capital is a new sentence
    joiner <- if (grepl("^[A-Z]", fact$note)) ". " else ", "
    value <- paste0(value, joiner, fact$note)
  }
  value
}

key_facts <- function(name) {
  d <- distribution_data(name)
  not_needed <- if (is_multivariate(d)) univariate_facts else multivariate_facts
  if (has_labels(d)) {
    not_needed <- c(not_needed, number_facts)
  }
  missing <- setdiff(
    names(fact_labels),
    c(names(d$facts), optional_facts, not_needed)
  )
  if (length(missing) > 0) {
    stop("No entry for ", toString(missing), " in the facts for ", name)
  }
  arguments <- purrr::map_chr(d$parameters, "name")
  parameters <- purrr::map_chr(d$parameters, \(p) {
    paste0(math(p$domain), " (`", p$name, "`)")
  })
  facts <- d$facts[intersect(names(fact_labels), names(d$facts))]
  tibble::tibble(
    Property = c(
      "Notation",
      "Constructor",
      define("Parameters", "parameters"),
      define("Support", "support"),
      define(fact_labels[names(facts)], fact_sections[names(facts)])
    ),
    Value = c(
      math(paste0(
        if (is_multivariate(d)) "\\boldsymbol{X}" else "X",
        " \\sim ",
        d$notation
      )),
      paste0("`", d$usage %||% paste0(d$constructor, "(", toString(arguments), ")"), "`"),
      toString(parameters),
      math(d$support$tex),
      purrr::map_chr(facts, format_fact)
    )
  ) |>
    knitr::kable(format = "pipe", col.names = c("", ""))
}

related_distributions <- function(name) {
  d <- distribution_data(name)
  related <- d$related
  tibble::tibble(
    Distribution = purrr::map_chr(related, \(r) {
      if (r$to == d$chapter) r$name %||% d$name else chapter_link(r$to, r$name)
    }),
    Type = purrr::map_chr(related, "type"),
    Relationship = purrr::map_chr(related, "text")
  ) |>
    knitr::kable(format = "pipe")
}

# The symbol of a parameter. Without a `symbol`, as for vectors and matrices, it is
# whatever comes before the relation in the domain
parameter_symbol <- function(p) {
  p$symbol %||% sub(" ?(\\\\in|\\\\ge|\\\\le|\\\\text|<|>).*", "", p$domain)
}

# The notation for every distribution with a data file, for notation.qmd
notation_table <- function() {
  distributions <- distribution_data()
  tibble::tibble(
    file = purrr::map_chr(distributions, "chapter"),
    name = purrr::map_chr(distributions, "name"),
    Distribution = chapter_link(file, name),
    Notation = math(purrr::map_chr(distributions, "notation")),
    Arguments = purrr::map_chr(distributions, \(d) {
      toString(purrr::map_chr(d$parameters, \(p) {
        paste0(math(parameter_symbol(p)), " (`", p$name, "`)")
      }))
    })
  ) |>
    dplyr::arrange(tolower(name)) |>
    dplyr::select(Distribution, Notation, Arguments) |>
    knitr::kable(format = "pipe")
}

# Chapters, or sections, for functions whose names differ from the chapter's file. A
# data file with the function as its constructor takes priority. Only for
# function-index.qmd
constructor_chapters <- c(
  dist_cdf = "from-data",
  dist_degenerate = "special-cases#degenerate",
  dist_density = "from-data",
  dist_gev = "generalised-extreme-value",
  dist_gh = "g-and-k",
  dist_gk = "g-and-k",
  dist_gpd = "generalised-pareto",
  dist_horseshoe = "mixtures",
  dist_inverse_exponential = "inverse-gamma",
  dist_missing = "special-cases#missing",
  dist_mixture = "mixtures",
  dist_percentile = "from-data",
  dist_quantile = "from-data",
  dist_sample = "from-data",
  dist_studentized_range = "studentised-range",
  dist_wrap = "special-cases#wrap"
)

# The heading of a section, or of a chapter without the word "distribution". NULL if
# the chapter doesn't exist yet
heading <- function(to) {
  to <- strsplit(to, "#")[[1]]
  file <- here::here(paste0(to[1], ".qmd"))
  if (!file.exists(file)) {
    return(NULL)
  }
  id <- if (length(to) > 1) to[2] else paste0("sec-", to[1])
  title <- stringr::str_match(readLines(file), paste0("^#+ (.*?) \\{#", id, "[ }]"))[, 2]
  title <- title[!is.na(title)]
  if (length(to) > 1) title else sub(" distributions?$", "", title)
}

# Every function that creates distributions, with its type and where it is explained.
# A new function is assumed to have a chapter of the same name
constructors <- function() {
  distributions <- distribution_data()
  in_data <- setNames(
    purrr::map_chr(distributions, "chapter"),
    purrr::map_chr(distributions, "constructor")
  )
  parts <- yaml::read_yaml(here::here("_quarto.yml"))$book$chapters |>
    purrr::keep(is.list) |>
    purrr::map(\(p) setNames(rep(p$part, length(p$chapters)), p$chapters)) |>
    unlist()
  tibble::tibble(
    name = sort(grep("^dist_", getNamespaceExports("distributional"), value = TRUE)),
    to = dplyr::coalesce(
      in_data[name],
      constructor_chapters[name],
      gsub("_", "-", sub("^dist_", "", name))
    ),
    part = parts[paste0(sub("#.*", "", to), ".qmd")],
    type = dplyr::case_when(
      grepl("^Multivariate", part) ~ "multivariate",
      grepl("continuous", part) ~ "continuous",
      grepl("discrete", part) ~ "discrete",
      .default = "building"
    )
  )
}

# One table of function-index.qmd
constructor_table <- function(type) {
  rows <- constructors()
  rows <- rows[rows$type == type, ]
  tibble::tibble(
    Function = purrr::map_chr(rows$name, \(f) {
      arguments <- names(formals(getExportedValue("distributional", f)))
      paste0("`", f, "(", toString(arguments), ")`")
    }),
    `Explained in` = purrr::map_chr(rows$to, \(to) chapter_link(to, heading(to)))
  ) |>
    knitr::kable(format = "pipe")
}

# What the interactive figures need to know, for ojs_define()
widget_data <- function(name) {
  d <- distribution_data(name)
  list(
    name = name,
    constructor = d$constructor,
    discrete = "mass" %in% names(d$facts),
    axes = d$axes,
    parameters = lapply(d$parameters, \(p) {
      fields <- c("name", "title", "label", "type", "range", "step", "default")
      p[intersect(names(p), fields)]
    })
  ) |>
    purrr::compact()
}

# Change code that reads a CSV file from data/ to download the file from the website
download_data <- function(code) {
  code <- gsub(
    'read_csv\\("(data/[^"]+)"(, ([^()]+))?\\)',
    'read_csv(\n  "https://OTexts.com/distributions/\\1",\n  \\3\n)',
    code
  )
  gsub(',\n  \n)', '\n)', code, fixed = TRUE)
}
