# Research focus

The repository has two active areas: `search/` for constructions and source
searches, and `theory/` for existence consequences and interval coverage.
Each has its own proofs, code and tests. Current papers and PDFs live in
`manuscripts/` under title-based filenames. Use `manuscripts/README.md`
for their build commands and versioned submission packets. For theoretical work,
read `theory/README.md` and state the construction grammar and hypotheses
explicitly. Counts of its outputs do not bound all Hadamard existence orders;
finite replays and analytic proofs establish different claims.

This repository is Butson Towers: exact scalar restriction of verified
Butson-related designs, weighted orthogonal sources and certified flat
endpoints. Read `search/docs/FOUNDATIONS.md` and `search/docs/SCALAR_REDUCTION.md` first.
Use `search/docs/RESULTS_SCOPE.md` for the precise scope of a completed result.

- Start from complete sources with exact Gram proofs. Carry the source,
  scalar action, conjugation, trace metric, actual entry alphabet,
  dimension and Gram scale through every restriction.
- Orthogonality is inherited with the transported metric. A Euclidean
  root/sign endpoint additionally requires a verified compatible frame
  and entry test. Never identify the inherited Gram scale with expanded
  order without proving the required equality.
- Weighted intermediate matrices need not be Butson matrices. Preserve
  zeros when reducing weighing or conference designs and state the
  resulting weight.
- Towers may pass through number fields or products of number fields.
  For product algebras retain all factors, multiplicities, trace
  normalizations and reconstruction maps; test the actual final blocks.
- Prefer forward reductions and replayable literal matrix recipes. Keep
  complete sources, incomplete searches and completed outputs distinct.
  Timeouts and necessary-condition survivors prove neither nonexistence
  nor a new matrix.
- Use the active engines listed in `search/code/README.md`.
  Other retained modules may be dependencies of exact source recipes.
  Do not reopen superseded searches for routine context. Consult a
  historical certificate only to answer a concrete question.
- `.ignore` excludes generated scalar stores from broad searches. Read
  an explicit path or use `rg --no-ignore` when a particular store is
  needed.
- Compare an actual completed endpoint with current primary literature.
  Label it known where a prior construction was located; otherwise use
  new to the best of the author's knowledge after the dated literature
  checks. Keep incomplete work labelled as targets. An infinite existence
  family does not make every member's order new.
- Attribute the 2026 starting reference and older morphism constructions
  as recorded in `search/docs/FOUNDATIONS.md`. The project name does not claim
  priority for restriction of scalars or for Butson morphisms.
- Preserve frozen construction bundles and their hashes. Put subsequent
  status updates, new outputs and independent audits in separate records.
- Run `./scripts/run_tests.sh` for the repository suite. Use focused
  replay commands from the active engine guide when validating an
  individual source or endpoint.

# Manuscript updates

- Incorporate newly verified matrix orders and infinite families into the
  current manuscript and completed-result ledger. Keep the abstract concise:
  report the counts of new orders and families, with the full finite order
  list and all family formulas in the main theorem. Update these together.
- Preserve submitted versioned packages and their hashes as historical
  records when preparing a later manuscript revision.

# Formalization status

- The original thirty-four announced orders and nine output families (eight Spence-source
  families and the cubic family) have complete Lean existence proofs from
  literal finite witnesses. See
  `search/docs/FORMALIZATION.md` and the portable verification package for their
  precise scope. The current paired-design extension adds twelve author-knowledge
  new orders and three recovered known orders with exact executable proofs;
  no additional Lean existence proofs are claimed. The current inventory has
  86 distinct completed orders (49 author-knowledge new and 37 known) and
  seventeen selected families (sixteen Spence specializations and one cubic).
  The eight added Spence families have mathematical induction proofs and
  independent exact executable replay; they do not expand the original
  34-order/nine-family Lean scope. Nineteen fixed-q Spence recurrences are
  verified; the uniform prime-power theorem is not counted as another family.
  Keep executable exact verification and proof-assistant verification separately
  identified.
- Claim a theorem as kernel checked only after its actual successful
  check. Record the theorem, file, command and result, and retain the
  scope of any imported assumptions.
- Do not introduce `sorry`, `admit` or unchecked axioms to make a
  formalization pass. Do not report a planned or incomplete formalization
  as complete.

# HexagonMath submission defaults

- Load fixed administrative preferences from `hexagon_parameters.local`.
  The user's standing instruction authorizes reusing those preferences
  without asking again. Keep the title, abstract, classifications and
  version data specific to each article, as distinguished in that file.
- Credentials stay separately in `hexagon_key.local`. Both local files
  remain private, excluded from Git, logs and submission/release archives.
  Do not print credentials or copy them into generated artifacts.
- Saved preferences and local package preparation do not authorize a
  remote draft, submission or publication. Follow the current task's
  expressly authorized action scope.
