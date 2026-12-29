# Distribution data

One file per distribution, with the same name as its chapter: `gamma.yml` goes with `gamma.qmd`.
A chapter on two distributions has a file for each, and the one with another name says which chapter it is in, as in `chapter: g-and-k`.
Each supplies the key facts table, the interactive figures, the table of related distributions and the tests.

- `facts`: each has `tex` (displayed), and optionally `when` (a condition), `note`, and `r`.
  `r` is an R expression in the parameters (and `x`, `t` or `r`) that is tested against **distributional** and numerical integration.
  `r_when` is the R version of a condition, such as `df > 2` for a moment that doesn't always exist.
  The fact is tested only where the condition is true.
  `r_otherwise`, for a mean or variance, is its value elsewhere, if **distributional** doesn't give it.
  Only the JavaScript is compared with it.
  `tex: null` means there is no closed form, and `text` gives a fact in words instead.
  A discrete distribution has `mass` in place of `density`, and can have `pgf`, tested at `r_s`.
  A mixed distribution, for which zero has positive probability and the other values have a density, has `zero` as well as `density`.
  Its probability is shown beside the density in the interactive figure.
- `related`: `text` is displayed.
  `to` is the chapter to link to, or a section of it for a variant, such as `burr#log-logistic`.
  `lhs` and `rhs` are R expressions which the tests check are equal.
  They can use `X` (the distribution), the parameters, `x` and `p`.
- `parameters`: `title` is an optional name for the slider, in place of `name`.
  `range` limits the slider only: any allowed value can be typed in the box beside it.
  `type` gives the allowed values: `positive` (the default), `real`, `probability`, `count` or `power` (between 1 and 2).
- `usage`: optional code for the constructor in the key facts, if an argument has to be named.
- `valid`: an optional R expression for a restriction on the parameters jointly, such as `min < max`.
- `axes`: optional limits, `xlim` and `ylim`, for a figure that starts with fixed axes.
  Use these if the distribution would otherwise look the same whatever the parameters.
- `tolerance`: an optional tolerance for the comparisons with **distributional**, if its results are not accurate enough for the usual one.
  A row of `related` can have one too.
- `multivariate: true` for a multivariate distribution.
  The values of its parameters in `tests` can be vectors and matrices.
- `labels: true` for a distribution of labels, such as the Categorical.
  Its facts leave out the moments and generating functions, and are tested in its own test file.
- `tests`: parameter values at which everything is checked.
- `large`: optional parameter values far beyond the sliders, at which only the JavaScript is checked.
  By default, they are 10,000, or 0.9999 for a probability.
  Give smaller values if **distributional** is too slow for these.

Quote a value that YAML would read as true or false, such as `label: 'n'`.
The letters `n` and `y` are not safe without quotes, even as names.
Use `\lvert` and `\rvert` in place of `|` in equations, because `|` breaks the tables.
