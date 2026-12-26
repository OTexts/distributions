# make          test, then render the book into _book/
# make test     check the formulas and the JavaScript
# make preview  preview the book, re-rendering on save
# make update   update the R packages (rproj.toml -> rproj.lock -> .rvenv/lib)
# make deploy   render the book and upload it to otexts.com
# make clean    remove the rendered book and caches

.PHONY: all test html preview update deploy clean

all: test html

test:
	Rscript tests/run.R

html:
	quarto render --to otexts-html

preview:
	quarto preview --to otexts-html

update:
	rig proj lock --upgrade
	rig proj sync

deploy: html
	rsync -zrvc --delete -e 'ssh -p 18765' _book/ u192-zw4zvui1lqsb@ssh.otexts.com:www/otexts.com/public_html/distributions
	touch .deployed

clean:
	rm -rf _book *_cache *_files
