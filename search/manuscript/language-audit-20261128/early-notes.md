# Language audit: finite construction, scalar restriction and cubic family

Staged chunk: `/tmp/hadamard-language-early.tex`.
Bounds: from `\section{Two finite correlation identities}` to immediately
before `\section{Thirteen finite commuting quadruples}`.

The mathematical exposition was generally clear. Its least natural passages
were the repeated assurances of exactness and completeness, descriptions of
``saved'' objects and ``literal conventions'', and phrases that sounded like
instructions to a verifier. I revised those passages into ordinary mathematical
prose while retaining the explanations and claim boundaries.

Representative changes:

- “For the saved length-p constructions ... the literal convention is ...”
  becomes “For the length-p constructions, take ... Thus ...”.
- “Here is the exact algebra, basis, involution and trace in their scalar
  interpretation” becomes “We now express their construction as restriction
  of scalars”. All definitions follow unchanged.
- “No unmentioned change of basis or rescaling is used” is folded into the
  statement of the chosen trace metric.
- “These are distinct pieces of the construction” is replaced by direct
  statements of the source order, Gram scale, algebra dimension and metric.
- “Here are the required checks” and “recurrence-to-endpoint route” are
  replaced by a proof transition and “the construction formalized in the
  Lean existence proof”.
- The cubic introduction now states the construction and the two steps of
  its proof directly. The distinction between its real and sixth-root
  representatives is preserved.

No mathematical expression, table, code block, reference identifier,
proof step, entry-alphabet qualification, trace normalization or formalization
scope was changed. The staging script checks byte-for-byte equality and order
of all 745 mathematical expressions and 66 protected table/code/reference
blocks. Exact hashes and the replacement count are in
`/tmp/hadamard-language-early.json`; the detailed old/new wording is in
`/tmp/hadamard-language-early-edits.json`.

The manuscript still contains non-typeset comments announcing “Standalone
replacement fragments” before the scalar-restriction section. Those comments
are harmless but could be deleted when the root agent assembles the edit.

No production files were written.
