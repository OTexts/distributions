# The drawing on the front page, based on Mitchell O'Hara-Wild's hex sticker for distributional
# (https://github.com/mitchelloharawild/distributional/blob/main/hex/src.R).
# The bow (figs/bow.svg) comes from the sticker, and is the N(0, 1) density with 5% in the
# tails. The head of each arrow is a density or mass function, and its fletching is the cdf.

# Light and dark halves of the arrows
arrow_colours <- list(
  discrete = c("#e05a4f", "#a14038"),
  real = c("#b6d46a", "#83984c"),
  positive = c("#4cb5a8", "#368278"),
  interval = c("#e7ae47", "#a67d33"),
  built = c("#8fb4e3", "#6782a3")
)

# The arrows start at (x, y), where the bow is at the origin and points along the x-axis.
# `from` and `to` are the values drawn
front_arrows <- function() {
  arrow <- \(name, chapter, dist, from, to, type, x, y) {
    tibble::tibble(name, chapter, dist, from, to, type, x, y)
  }
  mixture <- dist_mixture(
    dist_normal(-2.2, 0.8),
    dist_normal(0.9, 0.7),
    dist_normal(3.6, 1.15),
    weights = c(0.28, 0.37, 0.35)
  )
  dplyr::bind_rows(
    arrow("Poisson", "poisson", dist_poisson(2.5), 0, 7, "discrete", 95, -158),
    arrow("Student’s t", "student-t", dist_student_t(3), -5, 5, "real", 125, -79),
    arrow("Gamma", "gamma", dist_gamma(3, 1), 0, 10, "positive", 150, 0),
    arrow("Beta", "beta", dist_beta(0.6, 0.7), 0.02, 0.98, "interval", 125, 79),
    arrow("Binomial", "binomial", dist_binomial(6, 0.6), 0, 6, "discrete", 95, 158),
    arrow("Laplace", "laplace", dist_laplace(0, 1), -4.5, 4.5, "real", 405, -119),
    arrow("Geometric", "geometric", dist_geometric(0.35), 0, 7, "discrete", 455, -40),
    arrow("Weibull", "weibull", dist_weibull(3, 1), 0, 2, "positive", 455, 40),
    arrow("Mixture", "mixtures", mixture, -5, 7.5, "built", 405, 119)
  )
}

front_page_art <- function() {
  bow <- readLines(here::here("figs/bow.svg"))
  bow <- paste(bow[-c(1, length(bow))], collapse = "\n")
  arrows <- front_arrows() |>
    dplyr::mutate(delay = dplyr::row_number() * 0.07) |>
    purrr::pmap_chr(draw_arrow)
  knitr::asis_output(paste0(
    "```{=html}\n",
    '<svg class="front-art" viewBox="25 20 765 640" role="group" ',
    'aria-label="A bow and arrows made from distributions, with links to their chapters">\n',
    '<g class="front-rings">',
    paste0('<circle cx="640" cy="190" r="', c(430, 330, 230, 130), '"/>', collapse = ""),
    "</g>\n",
    '<g transform="translate(125 490) rotate(-30)">\n',
    '<a class="front-bow" href="normal.html" aria-label="Normal distribution">',
    "<title>Normal distribution</title>",
    bow,
    '<text x="50" y="7">Normal</text>',
    "</a>\n",
    paste(arrows, collapse = "\n"),
    "\n</g>\n</svg>\n```"
  ))
}

draw_arrow <- function(name, chapter, dist, from, to, type, x, y, delay) {
  fletching <- c(9, 99) # start and end
  head <- c(218, 280)
  col <- arrow_colours[[type]]
  label <- sub(" t$", ' <tspan font-style="italic">t</tspan>', name)
  shape <- arrow_shape(dist, from, to, discrete = type == "discrete")

  vane <- \(side) {
    svg_path(
      c(fletching[2], fletching[2] - 90 * shape$at, fletching[1]),
      c(0, side * 24 * shape$cdf, 0)
    )
  }
  # The upper half is lighter, so draw the head again with the lower half clipped off
  blade <- svg_path(
    c(head[1], head[1] + diff(head) * shape$density, head[1]),
    34 * c(shape$across[1], shape$across, tail(shape$across, 1))
  )
  fill <- \(d, i, more = "") {
    stringr::str_glue('<path d="{d}" fill="{col[i]}" stroke="{col[i]}" {more}/>')
  }
  barbs <- paste0("M", seq(27, 87, 12), " 0l-13 -26m0 52l13 -26", collapse = "")

  stringr::str_glue(
    '<g transform="translate({x} {y})">',
    '<a class="front-arrow" href="{chapter}.html" aria-label="{name} distribution" ',
    'style="animation-delay:{delay}s">',
    '<rect x="-6" y="-34" width="290" height="68" fill="transparent"/>',
    '<path class="front-shaft" d="M2 0H{head[1]}"/>',
    '<clipPath id="vanes-{chapter}"><path d="{vane(-1)}{vane(1)}"/></clipPath>',
    '{fill(vane(-1), 1)}{fill(vane(1), 2)}',
    '<path class="front-barbs" clip-path="url(#vanes-{chapter})" d="{barbs}"/>',
    '<path class="front-quill" d="M7 0H101"/>',
    '{fill("M-4 -5H3V5H-4Z", 1)}',
    '<clipPath id="head-{chapter}"><rect x="210" y="-40" width="80" height="40"/></clipPath>',
    '{fill(blade, 2)}',
    '{fill(blade, 1, clip_to("head", chapter))}',
    '<path class="front-binding" d="M{head[1] - 1} -16V16"/>',
    '<text x="148" y="-10">{label}</text>',
    "</a></g>"
  )
}

clip_to <- function(id, chapter) paste0('clip-path="url(#', id, "-", chapter, ')"')

# The cdf against the proportion of the way along the fletching, and the density against
# the position across the head, from -1 to 1. All have a maximum of 1
arrow_shape <- function(dist, from, to, discrete) {
  if (discrete) {
    k <- seq(from, to)
    x <- rep(k, each = 2) + c(-0.5, 0.5) # both sides of each bar
    f <- rep(density(dist, k)[[1]], each = 2)
    p <- rep(cdf(dist, k)[[1]], each = 2)
  } else {
    x <- seq(from, to, length.out = 150)
    f <- density(dist, x)[[1]]
    p <- cdf(dist, x)[[1]]
  }
  # Put the middle of the visible part on the shaft
  middle <- mean(range(x[f > 0.05 * max(f)]))
  list(
    at = (x - min(x)) / diff(range(x)),
    cdf = p / max(p),
    density = f / max(f),
    across = (x - middle) / max(abs(x - middle))
  )
}

svg_path <- function(x, y) {
  paste0("M", paste(sprintf("%.1f %.1f", x, y), collapse = "L"), "Z")
}
