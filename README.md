# The Interactive Encyclopedia of Probability Distributions

An online reference book, using the [distributional](https://pkg.mitchelloharawild.com/distributional/) package for R.

## Building

You need Quarto, Node (for the tests), pngquant, and [rig](https://github.com/r-lib/rig) to manage R and its packages.
Install the packages with

```bash
rig proj sync
```

This installs the versions given in `rproj.lock` into a library for this project only, in `.rvenv/lib`.
R uses the library when it is started from this folder.

- To add a package from CRAN, use `rig proj add <package>`.
- To update all the packages, use `make update`, then `make` to check that the book still works.
- [distributional](https://github.com/mitchelloharawild/distributional) and [otexts](https://github.com/OTexts/otexts) come from GitHub.
  The book uses the development version of distributional, fixed at the commit in `rproj.lock`.
  The live R code in the browser uses the latest development version, from [r-universe](https://mitchelloharawild.r-universe.dev), so run `make update` often enough to keep the two together.

```bash
make          # test and render into _book/, if anything has changed
make test     # check the formulas and the JavaScript affected by any changes
make test-all # check everything
make preview  # live preview
make update   # update the R packages
make deploy   # render if anything has changed, then upload to OTexts.com/distributions
```

The interactive figures use JavaScript modules, so view the book with `make preview` rather than opening the files directly.

## Adding a distribution

1. Add a file to `data/distributions/`, described in the [README](data/distributions/README.md) there.
   It supplies the key facts, the related distributions, the settings of the interactive figures, and the tests.
2. Add its functions to `js/distributions.js`.
3. Run `make test`, which compares every formula with **distributional** and with numerical integration or summation, and the JavaScript with **distributional**.
   The tests use the R version of each formula (`r`), so also check by eye that the displayed version (`tex`) matches it.
4. Add entries to `data/finder.yml`, for the distribution finder, and `data/software.yml`, for the software names.
   Add any new data, or new use of the same data, to `data/examples.yml`, for the data index.
   The other look-up pages come from the data files (`R/lookup.R`, `js/lookup.js`).
5. Write the chapter, using `gamma.qmd` as the model, or `poisson.qmd` for a discrete distribution, or `multivariate-normal.qmd` for a multivariate one.
   Chapters planned for the first two waves already have a file, and are listed in `_quarto.yml`; for a later one, add both.
   Delete the line "To be completed.", which makes `sidebar.lua` fade the chapter in the sidebar.

Give R code for every figure, in a folded chunk (`code-fold: true`) just before it.
For an interactive figure, the code draws it with the default settings, and `output: false` hides the result but still checks that the code runs.
Readers will copy this code, so load the packages it needs and write the colours as hex codes, not with helpers from `R/book.R`.
Read CSV files with `read_csv("data/...")`: `before-each-chapter.R` changes the code shown to readers so that it downloads the file from the website.

Link to every distribution you mention, with `[Poisson](poisson.qmd)`, even if its chapter isn't written.
Until it is, `links.lua` shows the name without a link.
The names of planned chapters are in `data/planned-chapters.txt`.

The tests handle continuous distributions on any interval, counts, and multivariate distributions.
Put tests of any other result stated in a chapter in a file of its own, such as `tests/test-gamma.R`.

## Colours

All figures use the Okabe-Ito palette, and each colour means the same thing in every chapter: for example, the mean is always vermilion.
The roles are defined in `js/colours.js` and in `colours` in `R/book.R`.
Use colour, not line type, to tell lines apart.

## Licence

[CC BY-NC 4.0](LICENSE.txt)
