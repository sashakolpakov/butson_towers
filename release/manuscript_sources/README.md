# Manuscript source packages

Each ZIP holds one file, named `main.tex` at the archive root. Its contents match the paper’s current [manuscript source](../../manuscripts/README.md) byte for byte. The paper gives the repository links and commands for reproducing its calculations.

| Paper | Source ZIP |
|---|---|
| Butson Hadamard matrices of order \(8q\) from finite fields | [Download](butson_hadamard_matrices_of_order_8q_from_finite_fields.zip) |
| Hadamard sections of Paley matrices | [Download](hadamard_sections_of_paley_matrices.zip) |
| Hadamard orders in short intervals | [Download](hadamard_orders_in_short_intervals.zip) |
| New Hadamard orders via multiplicative functions | [Download](new_hadamard_orders_via_multiplicative_functions.zip) |
| Butson towers and high-rank Hadamard matrices | [Download](butson_towers_and_high_rank_hadamard_matrices.zip) |

From the repository root, rebuild the ZIPs after editing a manuscript.

~~~sh
python3 scripts/build_submission_sources.py
~~~

To verify the ZIPs against the sources and compile each extracted paper in an empty directory, run the following command with `latexmk` and pdfLaTeX installed.

~~~sh
python3 scripts/build_submission_sources.py --check --compile
~~~
