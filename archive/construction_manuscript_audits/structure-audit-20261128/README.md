# Expository restructuring, 28 November 2026

The main text is now **10 pages**, compared with text continuing onto
page 31 before the restructure. The complete paper has **45 pages**,
including appendices and references. The change follows the constructions
in the body and groups full data and expanded calculations by topic in the
appendices.

The body keeps the complete 49-order and 17-family theorem, the coefficient
design and substitution argument, the H7572 scalar example, the uniform
Spence induction, cubic tripling, the paired mechanism, and the main
matrix-equivalence conclusions. New explanatory passages describe how the
four routes relate, how support and Gram identities serve different purposes,
and why the strong Spence norms allow iteration. The q13 example illustrates
the recurrence numerically.

| Appendix | Supporting material |
|---|---|
| A | T631/T127 orbit tables, correlation counts and coefficient calculations |
| B | Trace metrics, transitivity and the sixth-root action |
| C | Complete finite commuting inputs and scalar-algebra decompositions |
| D | Strong starters, field arithmetic and Spence checks |
| E | Cubic seed and expanded tripling proof |
| F | Paired coefficients, partitions and finite-field recipes |
| G | Known-order constructions and matrix-comparison proofs |
| H | How to run the current checks and portable Lean package; formalization details |

Appendix H.1 gives the standard-library quick check, current repository
replays, exact portable archive name and hash, extraction and verification
commands, expected output and the difference between payload verification
and kernel compilation. The portable Lean package retains its 34-order and
nine-family scope. The paper's current mathematical scope is unchanged.

`before.tex` and `before.pdf` preserve the preceding version. `rebuild.py`,
the source fragments and `ideas.tex` reproduce the new source as `after.tex`.
`preservation.json` checks every original mathematical fragment, displayed
equation, literal table, code block, label and the main theorem. The proof
and navigation review, practical command checks and final build evidence are
recorded in the adjacent JSON files. `structure.diff` gives the full edit.

From the repository root:

```
python3 manuscript/structure-audit-20261128/rebuild.py
python3 scripts/verify_manuscript_data.py
```

The first command reconstructs the editorial source and preservation record;
it is separate from the mathematical reproduction commands in Appendix H.1.
The implementation, construction certificates, finite ledgers, frozen releases
and Lean sources remain unchanged.
