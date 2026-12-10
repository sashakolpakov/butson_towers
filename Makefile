.PHONY: test test-search test-theory formal docs papers paper-search paper-theory paper-theory-intervals paper-paley-sections paper-index-eight index-eight-supplement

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

papers: paper-search paper-theory paper-theory-intervals paper-paley-sections paper-index-eight

paper-index-eight: PAPER := butson_hadamard_matrices_of_order_8q_from_finite_fields
paper-index-eight: export SOURCE_DATE_EPOCH ?= 1796774400

index-eight-supplement:
	python3 scripts/build_index_eight_supplement.py

paper-paley-sections: PAPER := hadamard_sections_of_paley_matrices
paper-paley-sections: export SOURCE_DATE_EPOCH ?= 1796688000

.PHONY: paley-supplement
paley-supplement:
	python3 scripts/build_paley_supplement.py

paper-search: PAPER := butson_towers_and_high_rank_hadamard_matrices
paper-theory: PAPER := new_hadamard_orders_via_multiplicative_functions
paper-theory-intervals: PAPER := hadamard_orders_in_short_intervals

# Use each manuscript's printed date (UTC) for reproducible PDF metadata.
paper-search: export SOURCE_DATE_EPOCH ?= 1795824000
paper-theory: export SOURCE_DATE_EPOCH ?= 1795910400
paper-theory-intervals: export SOURCE_DATE_EPOCH ?= 1796342400

paper-search paper-theory paper-theory-intervals paper-paley-sections paper-index-eight:
	cd manuscripts && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build "$(PAPER).tex"
	cd manuscripts && { cmp -s "build/$(PAPER).pdf" "$(PAPER).pdf" || cp "build/$(PAPER).pdf" "$(PAPER).pdf"; }
