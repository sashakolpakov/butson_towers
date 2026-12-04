.PHONY: test test-search test-theory formal docs paper-search paper-theory paper-theory-intervals

test:
	./scripts/run_tests.sh

formal:
	./scripts/check_formal.sh


test-search:
	./scripts/run_tests.sh search/tests

test-theory:
	./scripts/run_tests.sh theory/tests

docs:
	./scripts/build_docs.sh html

paper-search:
	cd search/manuscript && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex

paper-theory:
	cd theory/manuscript && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex

paper-theory-intervals:
	cd theory/manuscript && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build friable_orders.tex
