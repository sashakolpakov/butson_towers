# Language audit: known orders, verification and appendices

The edit is staged in `/tmp/hadamard-language-back.tex`. It replaces only the
chunk beginning `\section{Recovered known orders and matrix equivalence}`
and leaves the production manuscript untouched.

The main problems were project-report wording ("retained source inventory",
"provenance replays", "endpoint", "algebraic replay"), repeated defensive
qualifications, and long sentences about repository bookkeeping. The revised
prose states what the constructions give and what the calculations prove,
then states the remaining uncertainty directly. The verification section now
reads as an account for a mathematical reader rather than a release report.

Representative changes:

- "The retained source inventory also gives..." becomes "The same
  constructions also give...".
- "The repository's provenance replays verify... and bind..." becomes
  "The verification programs in the repository check... and link...".
- "These particular normalized labelled arrays are not identical" becomes
  "The normalized labelled matrices therefore differ at the displayed
  entries", followed by the still-open equivalence question.
- "The actual real endpoint is" becomes "The resulting real matrix is".
- Lean coverage, fixed-source checks, novelty assessment and matrix comparison
  remain distinct, but the prose groups related facts into readable paragraphs.

Every inline/displayed mathematical expression (in its original order),
executable verbatim block, citation/reference/label command, table entry and
bibliography entry is unchanged. The audit script asserts these invariants.
The exact changes and SHA256 hashes are in `/tmp/hadamard-language-back.json`.

The current auxiliary file records 38 pages in total. The main text continues
onto page31, where Appendix A begins; Appendix B starts on page32 and Appendix C
on page34. The auxiliary file does not record the reference-list starting page,
and no PDF text extractor is installed in the current Python environment.
