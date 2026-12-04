# Final language audit: technical appendices A–D

The remaining problems were editing residue and repeated verification commentary,
rather than a need to rewrite the mathematical exposition throughout. The staged
revision makes 25 targeted prose changes and leaves conventional mathematical
sentences alone.

The clearest defect was the dangling clause “They satisfy [identities], and that
at each matrix position…”. This now reads as two coordinated assertions. The
transpose-of-a-Kronecker-product sentence now explicitly says “Kronecker product”
in both places, avoiding an ambiguity about which matrix product is intended.

Other changes clarify the definition of the field trace, replace self-references
to “the appendix” with the nearby verification program, remove a repeated claim
that the final entry condition is polynomial, and replace “literal starters” and
“saved representatives” where those words were merely project bookkeeping.
The literature paragraph now names the cited survey instead of calling it
“subsequent work”, avoiding an unclear chronology without altering the cited
sources, date, priority convention or conclusions.

Preservation checks assert byte-for-byte equality and order for all 939 mathematical
fragments, six executable verbatim blocks, displayed equations, literal tables,
and label/reference/citation commands. No proof step or mathematical claim has
been changed. The trace normalization, transported metrics, full field factors
and module multiplicities, alphabets, all-parameter statements and finite-check
scopes are retained. No new mathematical defect was found.

Files:

- `/tmp/final-voice-technical.tex`: edited appendix chunk.
- `/tmp/final-voice-technical.diff`: complete old/new prose diff.
- `/tmp/final-voice-technical.json`: hashes, invariant counts and replacements.
- `/tmp/final-voice-technical-before.tex`: exact input chunk.

The chunk starts at `\section{Finite T-matrices and coefficient calculations}`
and ends immediately before `\section{The cubic seed and tripling identities}`.
No production file was modified.
