# The tables in function-index.qmd

page <- readLines(here::here("function-index.qmd"))
types <- c("continuous", "discrete", "multivariate", "building")
tables <- lapply(setNames(types, types), \(type) unclass(constructor_table(type))[-(1:2)])
exports <- getNamespaceExports("distributional")

# The functions in the first column of the rows of a table
functions <- function(rows) {
  first <- stringr::str_match(rows, "^\\|\\s*(`.*?`)\\s*\\|")[, 2]
  unlist(stringr::str_match_all(first, "`([\\w.]+)\\(") |> purrr::map(\(m) m[, 2]))
}

test_that("every function that creates distributions is in one table", {
  expect_setequal(functions(unlist(tables)), grep("^dist_", exports, value = TRUE))
  expect_equal(anyDuplicated(functions(unlist(tables))), 0)
  for (type in types) {
    expect_true(any(grepl(paste0('constructor_table("', type, '")'), page, fixed = TRUE)))
    expect_false(is.unsorted(functions(tables[[type]])))
  }
})

test_that("every other function or method is listed, or left out for a reason", {
  left_out <- c(
    # For writing packages that extend distributional
    "new_dist",
    "new_hdr",
    "new_hilo",
    # The class of distribution vectors, used internally
    "class_distribution",
    # Described in the row for variates()
    "variates<-",
    # Methods for base R functions which need no explanation, or give an error
    "[[",
    "[<-",
    "all.equal",
    "as.character",
    "as.list",
    "dimnames",
    "dimnames<-",
    "format",
    "is.finite",
    "is.infinite",
    "is.nan",
    "is.numeric",
    "Summary",
    # Listed as operators
    "[",
    "Ops"
  )
  generics <- attr(methods(class = "distribution"), "info")$generic
  # Other packages can add methods
  defined <- ls(asNamespace("distributional"), all.names = TRUE)
  generics <- generics[paste0(generics, ".distribution") %in% defined]
  others <- grep("^dist_", union(exports, generics), value = TRUE, invert = TRUE)
  expect_in(left_out, others)
  others <- setdiff(others, left_out)
  listed <- functions(grep("^\\| `", page, value = TRUE))
  expect_equal(setdiff(others, listed), character())
  expect_equal(anyDuplicated(listed), 0)
  expect_true(any(grepl("`variates(dist) <- value`", page, fixed = TRUE)))
})

test_that("distributions are in the table for their type", {
  rows <- constructors()
  for (entry in entries) {
    type <- if (is_multivariate(entry)) {
      "multivariate"
    } else if ("mass" %in% names(entry$facts)) {
      "discrete"
    } else {
      "continuous"
    }
    expect_equal(rows$type[rows$name == entry$constructor], type, label = entry$name)
  }
  expect_in(c("dist_mixture", "dist_missing", "dist_sample"), functions(tables$building))
})

test_that("the arguments listed are those of the function", {
  expect_match(
    tables$continuous,
    "`dist_gamma(shape, rate, scale)`",
    fixed = TRUE,
    all = FALSE
  )
  calls <- stringr::str_match(page, "^\\| `(\\w+)\\(dist(?:, ([\\w, ]+))?\\)`")
  calls <- calls[!is.na(calls[, 1]) & calls[, 2] != "variates", ]
  expect_gt(nrow(calls), 0)
  for (i in seq_len(nrow(calls))) {
    f <- calls[i, 2]
    method <- getS3method(f, "distribution", envir = asNamespace("distributional"))
    # The method for one distribution, for arguments passed on in `...`
    normal <- getS3method(f, "dist_normal", TRUE, asNamespace("distributional"))
    known <- c(names(formals(method)), names(formals(normal %||% method)))
    # cdf() has a separate function for logarithms
    if (f == "cdf") {
      known <- c(known, names(formals(distributional::cdf)))
    }
    listed <- if (is.na(calls[i, 3])) character() else strsplit(calls[i, 3], ", ")[[1]]
    # Arguments that are rarely needed, or are the distribution itself
    known <- setdiff(known, c("x", "object", "...", "na.rm", "recursive"))
    expect_setequal(listed, !!known)
  }
})

test_that("links go to chapters that are written or planned, and sections that exist", {
  links <- stringr::str_match_all(
    c(page, unlist(tables)),
    "\\[([^\\[\\]]*)\\]\\(([\\w-]+)\\.qmd(?:#([\\w-]+))?\\)"
  ) |>
    do.call(what = rbind)
  # Every row of the generated tables has a link
  expect_match(unlist(tables), "\\]\\([\\w-]+\\.qmd(#[\\w-]+)?\\)", perl = TRUE)
  files <- tools::file_path_sans_ext(list.files(here::here(), "\\.qmd$"))
  expect_in(links[, 3], c(files, readLines(here::here("data/planned-chapters.txt"))))
  for (i in which(!is.na(links[, 4]))) {
    title <- heading(paste0(links[i, 3], "#", links[i, 4]))
    expect_length(title, 1)
    # One link to a section has the title of its chapter
    expect_in(links[i, 2], c(title, "The distributional package"))
  }
})

test_that("chapters are only given for functions that exist", {
  expect_in(names(constructor_chapters), exports)
})

test_that("a function whose chapter isn't planned is shown without failing", {
  expect_null(heading("not-a-chapter"))
  expect_equal(chapter_link("not-a-chapter", NULL), "[Not-a-chapter](not-a-chapter.qmd)")
})

test_that("descriptions of functions explained only here are correct", {
  expect_equal(has_symmetry(c(dist_normal(0, 1), dist_gamma(3, 1))), c(TRUE, FALSE))
  # These are wrong. Change the page if they are fixed
  expect_false(has_symmetry(2 * dist_uniform(0, 1)))
  expect_true(has_symmetry(dist_student_t(5, ncp = 1)))
  events <- dist_bernoulli(c(0.5, 0.4))
  expect_equal(mean(!events), c(0.5, 0.6))
  expect_equal(mean(events[1] & events[2]), 0.2)
  expect_equal(mean(events[1] | events[2]), 0.7)
  expect_equal(events != events[1], c(FALSE, TRUE))
  dist <- dist_multivariate_normal(list(c(0, 1)), list(diag(2)))
  expect_null(variates(dist))
  variates(dist) <- c("a", "b")
  expect_equal(colnames(mean(dist)), c("a", "b"))
  expect_true(is_distribution(dist))
  expect_true(is_hdr(hdr(dist_normal(0, 1))))
  expect_true(is_hilo(hilo(dist_normal(0, 1))))
})
