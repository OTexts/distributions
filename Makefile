# make          test, then render the book into _book/
# make test     check the formulas and the JavaScript
# make preview  preview the book, re-rendering on save
# make clean    remove the rendered book and caches

.PHONY: all test html preview clean

all: test html

test:
	Rscript tests/run.R

html:
	quarto render --to otexts-html

preview:
	quarto preview --to otexts-html

clean:
	rm -rf _book *_cache *_files
