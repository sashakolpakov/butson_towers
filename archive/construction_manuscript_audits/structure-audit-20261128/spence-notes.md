# Spence section restructuring

The staged main fragment is `/tmp/hadamard-restructure-spence-main.tex`. It has
430 prose words and ten displays, with a theorem-first argument replacing
roughly eight pages of interleaved data, field construction and proof.

Keep the following in the main text:

- The uniform theorem and its complete strong-norm induction.
- Classical Turyn/Spence attribution and the T631 substitution.
- The sixteen selected q values, q109 shift and family-count convention.
- The finite-intersection argument distinguishing the seventeen sequences.
- The three new and three known first-step outputs; the two uncomputed
  large first-step coefficient rows remain outside the finite inventory.

Move the original entire section to an appendix labelled
`app:spence-details`. All original labels remain there; the new main labels
are distinct. The main fragment points to that appendix for literal source
rows, character tables, GF121/GF25 models, coefficient calculations and
expanded proof details. It also points to the existing independent integer
appendix and general verification section.

The main fragment does not identify the classical Turyn starter with a
particular retained labelled starter; the latter may replace the former
because both satisfy the same strong norm identities. For q=p^e the additive
field factor is (C_p)^e, so composite-field arithmetic is preserved.

Root should keep the existing finite-order completion table (the eight
selected higher recurrence members) in the main theorem proof or an explicit
appendix cross-reference. This fragment adds no separate duplicate of that
table. Proof-assistant coverage remains 34 finite orders and nine families;
the main fragment defers the detailed formal scope to Verification.

No production files were modified.
