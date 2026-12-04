# Manuscript language audit, 28 November 2026

The working manuscript was edited for a natural mathematical voice.
The main changes remove repeated assurances and project-report terminology,
connect the proof steps more directly, and use “order” where “rank” meant
matrix size. The novelty convention, precise algebraic hypotheses, unresolved
matrix comparisons, classical attribution and formalization scope are preserved.
The computational-assistance disclosure remains explicit.

The revised PDF has **38 pages**, as before. TeXcount reports about
**9,130 prose words**, including headings and captions;
the edit removes **611 words**. This count excludes mathematical
expressions and executable code. The main text continues onto page 31,
where Appendix A begins.

The audit checks all 1,602 mathematical fragments, displayed equations,
literal tables, eight executable verbatim blocks, bibliography and reference
targets against the preceding source. The existence counts remain 49 new
orders and 17 listed families; Lean coverage remains 34 finite orders and
nine families. The source, data and implementation hashes from the preceding
construction validation are unchanged.

- `before.tex` and `before.pdf` preserve the preceding manuscript and resolve
  its hashes in the earlier construction-validation record.
- `language.diff` records the prose changes.
- `early-notes.md`, `family-notes.md` and `back-notes.md` summarize the
  independent editing passes.
- `language-audit.json`, `word-count.json` and `validation.json` record
  preservation checks, length and the clean PDF build.

The independent manuscript-data checker passes. No new tests were added for
wording changes; the preceding 526-test construction suite remains unchanged.
