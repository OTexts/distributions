# Distribution data

One file per distribution, with the same name as its chapter: `gamma.yml` goes with `gamma.qmd`.
Each supplies the key facts table, the interactive figures, the table of related distributions and the tests.

- `facts`: each has `tex` (displayed), and optionally `when` (a condition), `note`, and `r`.
  `r` is an R expression in the parameters (and `x`, `t` or `r`) that is tested against **distributional** and numerical integration.
  `tex: null` means there is no closed form.
  A discrete distribution has `mass` in place of `density`, and can have `pgf`, tested at `r_s`.
- `related`: `text` is displayed. `lhs` and `rhs` are R expressions which the tests check are equal.
  They can use `X` (the distribution), the parameters, `x` and `p`.
- `parameters`: `title` is an optional name for the slider, in place of `name`. `range` limits the slider only: any positive value can be typed in the box beside it.
- `tests`: parameter values at which everything is checked.
