# make          run the tests that are out of date, then make html
# make test     run the tests affected by any changes since they last passed
# make test-all run all the tests
# make html     render the book into _book/, if anything has changed since it was last rendered
# make preview  preview the book, re-rendering on save
# make update   update the R packages (rproj.toml -> rproj.lock -> .rvenv/lib)
# make deploy   make html, then upload the book to otexts.com
# make clean    remove the rendered book and caches

.PHONY: all test test-all tests-passed html no-book always preview update deploy clean

all: test html

# ---- Tests ----

# When tests/test-gamma.R passes, .tests/gamma has the time that it started. The test is out
# of date when any of the files it depends on are newer

TESTS := $(patsubst tests/test-%.R,.tests/%,$(wildcard tests/test-*.R))
CHAPTERS := $(wildcard *.qmd)
DATA := $(wildcard data/distributions/*.yml)

# The tests that mention a file or function
mention = $(patsubst tests/test-%.R,.tests/%,$(shell grep -lE '$(1)' tests/test-*.R))

# The names of the chapters and data files, to notice any that are removed or renamed
NAMES := .tests/.names
$(shell mkdir -p .tests; echo $(sort $(CHAPTERS) $(DATA)) | cmp -s - $(NAMES) || \
  echo $(sort $(CHAPTERS) $(DATA)) > $(NAMES))

# Run tests at the same time, and carry on after a failure to find any others
RUN_TESTS := --no-print-directory --jobs=8 --keep-going --output-sync tests-passed

test:
	@$(MAKE) $(RUN_TESTS)

test-all:
	@$(MAKE) --always-make $(RUN_TESTS)

tests-passed: $(TESTS)

# Every test depends on its own chapter and data file, if they exist
.SECONDEXPANSION:
$(TESTS): .tests/%: tests/test-%.R $$(wildcard $$*.qmd data/distributions/$$*.yml) \
  tests/run.R tests/helper.R R/book.R rproj.lock
	@echo $*
	@touch $@.started
	@Rscript tests/run.R $*
	@mv $@.started $@

# Tests that read all the chapters, which are quick
$(addprefix .tests/,chapters colours data-index front-page function-index links live navigation \
  notation people software-names special-functions): $(CHAPTERS) $(NAMES)

# Tests that use the data for all the distributions
$(addprefix .tests/,chapters facts finder function-index js links lookup multivariate \
  navigation notation related software-names special-functions): $(DATA) $(NAMES)

# Tests that use other files
$(call mention,distributions\.js|evaluate_js|evaluate\.mjs): js/distributions.js tests/evaluate.mjs
$(call mention,widgets\.js): js/widgets.js
$(call mention,simulate\.js): js/simulate.js js/distributions.js
$(call mention,colours\.js): js/colours.js
$(call mention,R/finder\.R): R/finder.R data/finder.yml _quarto.yml
$(call mention,R/front-page\.R): R/front-page.R
$(call mention,R/lookup\.R): R/lookup.R data/software.yml
$(call mention,R/navigation\.R): R/navigation.R
$(call mention,planned-chapters): data/planned-chapters.txt
.tests/finder .tests/lookup: $(wildcard js/*.js)
.tests/choosing: data/melbourne_rain.csv
.tests/data-index: R/data-index.R R/people.R $(wildcard data/*.csv) data/examples.yml
.tests/function-index: _quarto.yml
.tests/function-links: js/function-links.html
.tests/g-and-k: data/distributions/g-and-h.yml
.tests/people: R/people.R data/people.yml references.bib _quarto.yml
.tests/names: names.lua $(CHAPTERS) $(DATA)
.tests/format-comments: format-comments.lua
.tests/live: _extensions/r-wasm/live/resources/live-runtime.js
.tests/multivariate-t: data/distributions/student-t.yml
# This also uses a file in Quarto, which can be updated at any time, so always run it
.tests/preload: always

always:

# ---- The book ----

SOURCES := $(CHAPTERS) $(DATA) $(wildcard *.R *.lua R/*.R js/* figs/* data/*.*) book.scss \
  _quarto.yml references.bib rproj.lock .htaccess $(shell find _extensions -type f)

# Quarto keeps the results of the R code in _freeze, and runs a chapter's code again only if
# its .qmd file has changed. It doesn't notice changes to the other files that the code uses,
# so remove all the results when any of these change
# (except those for people.qmd and data-index.qmd, which always run)
R_SOURCES := $(DATA) $(filter-out %/people.R %/people.yml %/data-index.R %/examples.yml, \
  $(wildcard R/*.R data/*.*)) \
  before-each-chapter.R _quarto.yml rproj.lock $(shell find _extensions -type f)

.rendered-code: $(R_SOURCES)
	rm -rf _freeze
	@touch $@

# These use the other chapters, the data for all the distributions, or the date, so always run them
ALWAYS_RUN := index finder relationship-map comparison property-tables software-names \
  function-index data-index notation people using

# .rendered has the time that the last successful render started
html: .rendered

# Also render if _book has been removed
.rendered: $(SOURCES) $(NAMES) .rendered-code $(if $(wildcard _book/index.html),,no-book)
	@touch $@.started
	@rm -rf $(addprefix _freeze/,$(ALWAYS_RUN))
	quarto render --to otexts-html
	@mv $@.started $@

no-book:

preview:
	quarto preview --to otexts-html

update:
	rig proj lock --upgrade
	rig proj sync

deploy: html
	rsync -zrvc --delete -e 'ssh -p 18765' _book/ u192-zw4zvui1lqsb@ssh.otexts.com:www/otexts.com/public_html/distributions
	touch .deployed

clean:
	rm -rf _book _freeze *_cache *_files
