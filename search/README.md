# Constructive Hadamard search

Run the commands below from the repository root. The separate
[theory area](../theory/) develops existence formulas and interval coverage.

Dated `--check` commands use `scripts/replay_historical.py` to run the exact
archived implementation. Its `experiments.scalar_lift` argument identifies
that historical source; active programs use `search.code`. Current tests
exercise the active programs and verify their actual source digests.

**Forty-nine new Hadamard orders and seventeen selected infinite families.**
Exact executable checks verify the finite inputs; mathematical induction
proves every family parameter. Lean proofs cover the original
thirty-four new orders and the original nine families. The eight added
families have mathematical induction proofs and independent exact replay.
This repository accompanies
Alexander Kolpakov's manuscript
*Butson towers and high-rank Hadamard matrices*.

[Read the paper (PDF)](../manuscripts/butson_towers_and_high_rank_hadamard_matrices.pdf) ·
[LaTeX source](../manuscripts/butson_towers_and_high_rank_hadamard_matrices.tex) ·
[Audited version-4 submission](../release/hexagon_2611_01070_v4/README.md) ·
[Lean proofs and scope](docs/FORMALIZATION.md)

[Sphinx manual](https://sashakolpakov.github.io/butson_towers/) ·
[Manual PDF](https://sashakolpakov.github.io/butson_towers/butson-towers-manual.pdf) ·
[Build the HTML and PDF](docs/sphinx/contributing.md)

The first version is published as
[HexagonMath 2611.01070v1](https://hexagonmath.org/2611.01070v1).
Its [25 November submission record](../release/butson_towers_v3/submission-status.json)
and [PDF](../release/butson_towers_v3/announcement.pdf) remain unchanged.
The [manuscript-only revision](../release/hexagon_2611_01070_manuscript/README.md)
contains the preceding thirty-four-order, nine-family results and is published
as [version 3](https://hexagonmath.org/2611.01070v3) of the same article.
Its frozen service receipt records the status at submission time.
The current manuscript adds the paired-design results and extended Spence
families below, for forty-nine new orders and seventeen listed families.
Its reproduction programs and documentation are preserved in the code snapshot
[`hexagon-2611.01070-v4-code`](https://github.com/sashakolpakov/butson_towers/tree/hexagon-2611.01070-v4-code).
Hexagon lists the [audited version-4 manuscript](../release/hexagon_2611_01070_v4/README.md)
as published. The public record was checked on 4 December 2026.
[Hexagon work record](https://hexagonmath.org/api/v1/works/2611.01070)

The [submission receipt](../release/hexagon_2611_01070_v4/submission-status.json)
records the server PDF check on 28 November. The paper has 45 pages, with 10 pages before
the appendices and a guide to running the reproduction programs.
Only `main.tex` is deposited; Hexagon generates the PDF, and code and data
remain in the cited repository. The earlier oversized version-2 package was
[canceled](../release/hexagon_2611_01070_v2/cancellation-status.json).
Run `make paper-search` from the repository root to rebuild the PDF beside
its LaTeX source. The manuscript index links the two theory papers and
their reproduction instructions. [Manuscript index](../manuscripts/README.md)

## Results

A real Hadamard matrix of order $n$ has entries in $\{1,-1\}$ and satisfies
$HH^{\mathsf T}=nI_n$. It has rank $n$.
The forty-nine new orders are

**7572, 17668, 22716, 26168, 26968, 32812, 42808, 42908, 44728, 55288, 58052, 66328, 73196, 75128, 78244, 80728, 82168, 86168, 91288, 91768, 93388, 98436, 108532, 118628, 128724, 133772, 148916, 153964, 169108, 174156, 184252, 199396, 229684, 234732, 244828, 259972, 275116, 295308, 320548, 386172, 2985892, 4772884, 13001124, 15131380, 31305172, 38816596, 47251804, 68806764, 291145924.**

Here and in the paper, “new” means new to the best of the author's knowledge;
prior constructions located are recorded in the [dated literature ledger](docs/HADAMARD_HIGHER_ORDER_RECORDS.md).

The seventeen selected families give a matrix for **every integer $r\geq0$**:

| Hadamard order | Source recurrence |
|---|---|
| $7572\cdot5^r$ | Spence, $q=5$ |
| $17668\cdot13^r$ | Spence, $q=13$ |
| $22716\cdot17^r$ | Spence, $q=17$ |
| $32812\cdot3^r$ | Sixth-root source tripling |
| $78244\cdot61^r$ | Spence, $q=61$ |
| $128724\cdot101^r$ | Spence, $q=101$ |
| $153964\cdot121^r$ | Spence, $q=121$ |
| $174156\cdot137^r$ | Spence, $q=137$ |
| $15131380\cdot109^r$ | Spence, $q=109$, starting at its first expansion |
| $32812\cdot25^r$ | Spence, $q=25$ |
| $93388\cdot73^r$ | Spence, $q=73$ |
| $199396\cdot157^r$ | Spence, $q=157$ |
| $229684\cdot181^r$ | Spence, $q=181$ |
| $244828\cdot193^r$ | Spence, $q=193$ |
| $295308\cdot233^r$ | Spence, $q=233$ |
| $13001124\cdot10301^r$ | Spence, $q=10301$ |
| $38816596\cdot30757^r$ | Spence, $q=30757$ |

These are sixteen Spence specializations and the cubic family. The Spence
specializations satisfy the uniform theorem
$H(1262(q+1)q^r)$ for every prime power $q\equiv1\pmod4$ and integer $r\geq0$;
the uniform theorem is not counted as another family. Nineteen fixed-q
Spence recurrences are verified, including three retained construction controls.
The [extended-family proof and exact scopes](docs/EXTENDED_SPENCE_FAMILIES.md)
separate all-parameter induction from bounded finite replay.

Each selected family has an initial order new to the best of the author's
knowledge. Individual known members are identified separately. The six
newly audited first expansions add new orders **31305172, 47251804 and
68806764**, and recover known orders **820300, 6817324 and 41572804**.
The construction campaign recovers **37 known orders**, for **86 distinct
completed orders** in total. The [separate known-order table](docs/sphinx/known-orders.md)
gives positive prior constructions for all 37. Our order-885924 sixth-root representative is
inequivalent to the standard Paley matrix: their ranks modulo 3 are 246090
and 442962. Equivalence at the other recovered orders remains unsettled.
There is a separate new [periodic T-matrix construction of order 127](../artifacts/t-matrices-127/README.md).

The frozen [continuing source campaign](docs/CONTINUING_SOURCE_CAMPAIGN.md) runs
its original profiles on validated T-sequence ingredients of lengths 919, 1453
and 1951. A separately validated [conditional T919 one-head search](docs/ONEHEAD_T919_PILOT.md)
targets a coordinate-count range omitted by those profiles. Its pilot compares
complete sign-lift throughput with ordinary sampling of the same range.
Each discovery is durably queued for independent verification, and generation
continues after success. The ten preceding
Williamson runs took too long with the direct approach and produced no verified
new source; this does not exclude their source classes. Their complete frozen
inputs, checkpoints and random-generator states are archived privately for
retry. The earlier eleven one-hot T-input workers also remain paused.
The [Williamson method and dated selection](docs/WILLIAMSON_SYMMETRY_SEARCH.md)
are retained. The [reviewed strategy](docs/SYMMETRY_PREFLIGHT_V2.md) now retains
weaker symmetry charts and uses one endpoint ledger across three order ranges.
A bounded W919/T919 comparison validates an exact W919 symmetry quotient and
packed sign filter; neither pilot found a new source. The exhausted W919/m54
C3 chart is excluded from continuing generation.
The [source-search analysis](docs/SOURCE_SEARCH_FAILURE_ANALYSIS.md) separates
coverage gaps, modular survivors and complete integer sources. Its independent
replays retain the exact scope of every exclusion and control. The search and
pilot records do not automatically add completed orders to the results above.

The [complete source inventory](docs/SOURCE_INVENTORY.md) records the four
compatible sixth-root seed orders, the 27 original cyclic inputs, the 19
additional compatible inputs and the recurrence sources. Its
[86-order ledger](../certificates/scalar-lift/completed-order-inventory-v3.json)
deduplicates repeated constructions.

## Construction

The main finite input is an explicitly specified function on
$\mathbb Z/631\mathbb Z$ taking values in the eight signed standard basis
vectors of $\mathbb Z^4$. Its four coordinates have disjoint supports and
an exact summed periodic correlation identity. These data produce four
matrices with entries $0,1,-1$. At each position, exactly one of the four
matrices has a nonzero entry. Their proved Gram identities allow substitution
of the verified source matrices, including those generated by the recurrences,
to obtain the original thirty-four new orders and nine families. Eight
further strong starters extend this to seventeen selected families and
three additional new finite orders. The
conditional paired-design construction adds twelve new finite orders and
recovers three known orders; its
exact input and transfer identities are independently replayed in the
[paired-design evidence](../certificates/scalar-lift/paired-od-pilot-20261128/README.md).

The same input supplies a rational action of the sixth roots used in a
Butson source. Restricting scalars preserves orthogonality with its trace
metric. The final sign entries and the equality between Gram scale and
expanded order are proved separately. Intermediate matrices may have
unequal entry magnitudes.

“Butson towers” is our name for chains of these scalar restrictions.
Sixteen selected output families use Spence's classical source recurrence;
the remaining family uses classical sixth-root source tripling. The
[foundations note](docs/FOUNDATIONS.md) gives the earlier scalar-morphism
references and attribution. The immediate starting reference was
[Egan–Ó Catháin, *On complete morphisms of Butson Hadamard matrices*](https://doi.org/10.1002/jcd.70047).

The [Sphinx manual](https://sashakolpakov.github.io/butson_towers/) follows the
whole argument: exact T-matrix input, disjoint orthogonal design, scalar
action and trace metric, final sign entries, and the resulting orders and
families. Proofs appear beside the code, data contracts and replay checks
that implement them. The [active engine guide](code/README.md)
links the current T-source campaigns, conditional pilots and exact verification
stages. The [Williamson guide](docs/WILLIAMSON_SYMMETRY_SEARCH.md) retains the
separate dense source model and its dated search selection.

Every finite input and recurrence needed for the results is printed in the
**current paper**. Large matrices have exact entry recipes and algebraic
proofs, so verification does not require storing their dense expansions.

## Reproduce the calculations

For the repository tools, use **Python 3.11 or later**:

```sh
git clone https://github.com/sashakolpakov/butson_towers.git
cd butson_towers
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e .
python scripts/verify_manuscript_data.py
python scripts/check_lean_literal_data.py
python scripts/check_lean_additional_sources.py
python scripts/replay_historical.py scripts.audit_known_order_provenance --check
python -m search.code.extended_family_inventory
python scripts/replay_historical.py experiments.scalar_lift.known_order_comparisons \
  --check certificates/scalar-lift/known-order-paley-comparison.json
```

The first check uses only Python's standard library and verifies the literal
finite inputs in the manuscript. The next two compare the original and
additional public inputs with their Lean literals. The remaining commands
replay the historical 31-order provenance record, the current 86-order union
and eight-family admission, and the separate order-885924 rank comparison.
The comparison uses NumPy for exact arithmetic modulo 3. The later paired
known-order controls have their own exact replay in `paired_completed_orders`.

The [version 4 package](../release/hexagon_2611_01070_v4/README.md)
records the submitted construction manuscript and its verification.
The paper cites this repository for its code, data and proof replays.
The earlier submitted archive retains its
original 18-order, six-family scope. Replay
that historical package in a fresh temporary directory with:

```sh
python release/butson_towers_v3/verify.py
```

This reconstructs the order 7572 matrix, checks all **28,663,806** distinct
row pairs, and replays the finite sources, recurrences and trace audit.
The archive also works independently of this repository; its
[README](../release/butson_towers_v3/README.md) lists the standalone commands.

To run the full repository test suite, install the additional test and
search dependencies:

```sh
python -m pip install -e '.[dev,native,search]'
./scripts/run_tests.sh
```

The [original submission audit](../release/butson_towers_v3/audit.json) records
326 passing tests and 4 passing subtests for that earlier source snapshot.
The command above checks the current checkout.

## Read and build the documentation

Read the [hosted manual](https://sashakolpakov.github.io/butson_towers/)
or download its [PDF](https://sashakolpakov.github.io/butson_towers/butson-towers-manual.pdf).
The [documentation workflow](../.github/workflows/docs.yml) rebuilds and publishes
both after relevant changes on `main`, once all documentation checks pass.

The manual includes a complete small H84 example, the scalar-restriction
and endpoint proofs, the finite-field/sign solvers, implicit families,
checkpointed campaigns, Lean verification and a source-linked API reference.
Its chapters follow the construction rather than separating mathematical
and implementation material.

```sh
python -m pip install -e '.[docs,dev]' -c search/docs/requirements.txt
./scripts/build_docs.sh html
./scripts/build_docs.sh doctest
```

Open `search/docs/_build/html/index.html`. For the printable manual, install
XeLaTeX and `latexmk`, then run `./scripts/build_docs.sh pdf`; the output is
`search/docs/_build/latex/butson-towers-manual.pdf`. The build treats unresolved
references and documentation warnings as errors. Generated files and local
research state are excluded from Git.

## Verify the Lean proofs

The formal development proves **the original thirty-four existence statements
and the original nine families for every nonnegative parameter**, from literal
finite witnesses. The fifteen later paired-design orders, eight added Spence
families and six audited first expansions have mathematical proofs and exact
executable replay; no additional Lean theorem is claimed for them.
It checks signs, correlations, source norms, the matrix constructions and
all recurrence steps. The
[paper-to-Lean audit](docs/MANUSCRIPT_LEAN_AUDIT.md) follows the actual proof
chain and records its conventions and scope.

With elan/Lake installed, run:

```sh
./scripts/check_formal.sh
```

The project pins **Lean 4.32.0** and mathlib revision
`81a5d257c8e410db227a6665ed08f64fea08e997`. The axiom audit checks 85
selected statements from the original development, 10 sixth-root matrix
identities and 48 additional source, endpoint and family statements (143
selected reports in total). Only Lean's standard `propext`,
`Classical.choice` and `Quot.sound` occur.

Three source-only packages provide isolated reproduction instructions and
fresh extracted verification records:

- [Current additional sources and all proof dependencies](../release/additional_source_verification/README.md).
- [Original existence development](../release/lean_verification/README.md).
- [Ten sixth-root matrix identities](../release/lean_sixth_root_pair/README.md).

The [formalization guide](docs/FORMALIZATION.md) gives the named theorems,
dependency setup and exact scope.

## Find your way around

| Location | Contents |
|---|---|
| [Manuscripts](../manuscripts/README.md) | Current LaTeX sources, PDFs and build instructions for all three papers |
| [`formal/ButsonTowers/`](../formal/ButsonTowers) | Lean constructions, finite witnesses and endpoint theorems |
| [`artifacts/hadamard-7572/`](../artifacts/hadamard-7572) | Original order 7572 matrix, recipe and independent audits |
| [`release/hexagon_2611_01070_manuscript/`](../release/hexagon_2611_01070_manuscript) | Version 3 manuscript, build record and submission receipt |
| [`release/hexagon_2611_01070_v2/`](../release/hexagon_2611_01070_v2) | Canceled oversized version-2 package and cancellation record |
| [`release/butson_towers_v3/`](../release/butson_towers_v3) | Original submitted PDF, source package and verification records |
| [`search/docs/`](docs) | Construction proofs, literature checks and research notes |
| [`search/code/`](code) | Active construction and search implementations |

Earlier article releases, matrix bundles and the original Lean archive are
preserved. Credentials and saved submission parameters stay in ignored
`.local` files and are excluded from public source packages.

## Licenses

The [code license](../LICENSE) is MIT. The HexagonMath manuscript submission
uses **CC BY-SA 4.0**, as recorded in its public metadata.


The [lower-order symmetry pivot](docs/LOWER_ORDER_SEARCH_PIVOT.md) records
bounded searches toward 2876 and 5752, the version 63 knownness refresh and
independently acquired published T463 data. The conditional paired-design route
and its [bounded continuation](../certificates/scalar-lift/paired-od-completed-orders-20261128.json)
add twelve new real Hadamard orders and recover three known orders. New
means new to the best of the author's knowledge
after the dated primary-source checks. The exactly verified order 41368
representative is retained separately because Pender previously claimed
existence at that order; the earlier construction and matrix comparison
remain unresolved. That record and the known order 43768 control are outside the
86-order campaign inventory.

## Replaying dated source hashes

The active Python modules now use `search.code`. Saved certificates retain
both their original paths and their original source digests. A current
report identifies its actual implementation, so a strict current `--check`
can reject a dated report whose source path or digest changed during the
split. Replay those checks with the archived source bytes:

```sh
python scripts/replay_historical.py experiments.scalar_lift.echelon_preflight --check
python scripts/replay_historical.py experiments.scalar_lift.known_order_comparisons \
  --check certificates/scalar-lift/known-order-paley-comparison.json
```

The launcher verifies the archive and each extracted source file before
running the selected historical check in a temporary directory. The current
test suite separately executes the relocated algorithms and verifies that
only the declared path substitutions changed their reports. Mathematical
fields, witness digests, and literal matrix checks are retained. The
[archive manifest](../archive/layout-before-split-20261129/manifest.json)
identifies the exact historical bytes.
