# Bounded paired-block diagnostics for H1436

The target route uses Kline's paired-block conference transfer: a conference
matrix of order720 and a paired-block real H1436 would give H5752. A real
Hadamard matrix is paired-block only if rows and columns can each be
partitioned into pairs so every resulting2x2 block has entry product-1.
Determinants may have either sign. The mere existence of H1436 is insufficient.

The primary PNG was decoded independently with a standard-library PNG reader.
All1030330 distinct row distances are718, proving the full integer Gram1436I.
The independent TableA2 reconstruction matches this PNG up to row/column sign
normalization. Those sign changes do not affect2x2 entry products. Its first28
rows/columns form the border; the four352-block core uses lexicographic
G=C2 x C2 x C8 x C11 coordinates (last coordinate minor).

For a prescribed partial column pairing, form each row's vector of products
on those column pairs. A row partner must have the antipodal vector.
A perfect row pairing therefore exists iff each vector occurs with the same
multiplicity as its antipode. This is an exact criterion for the prescribed
column pairs, not for arbitrary column pairings. It was positively checked
on the independently verified paired F1196 source used for H4792.

The following literal-index partial column pairings were checked:

* Consecutive full column pairs: no antipodal row pair exists.
* All seven nonidentity order-two translations within each of the four core
  G-blocks: no antipodal row pair exists.
* Each of six pairs of core GS-blocks, with cross-block map z -> +/-z+t for
  every t in G: none of the4224 partial pairings extends to a perfect row
  pairing. The best permits366 of718 row pairs.

A profile reduction then broadened the structured family. Pair row positions
x with alpha*x+s across a GS-block pair, and columns y with alpha*y+t across
the same GS-block pair. Here alpha is the same involutive block-diagonal
linear automorphism on rows and columns. The32 possibilities are four
involutions on C2^2, four units on C8, and either sign on C11.

Let A be the diagonal GS sequence and B the appropriate offdiagonal
sequence (B,C,D or its inverse, depending on the block pair). Put
c=t-s, d=alpha*s-t, and K=im(I+alpha). The diagonal rectangle condition is
exactly

    P_A^c(z) = P_B^d(-z-s),  P_B^d invariant under translations by K,
    P_F^a(z) = F(z) F(alpha*z+a).

Translation invariance needs checks only on at most four generators of K.
Thus most translation families are discarded before any pairing search.
All six block-pair types and all row/column translations were covered by
this necessary profile test, a parameter scope of23789568 templates.
The only2112 profile matches have alpha=identity and s=t: the352 translations
for each of six GS-block pairs. All those column pairings are among the
already excluded4224 literal partial pairings. Every other tested alpha
has zero profile matches. The profile computation took2.45 seconds.

The profile identity was independently compared with576 full literal352x352
diagonal rectangles, including12 positive rectangle controls; every result
agreed. Files:

* initial-pairing-proof.json, pairing_probe.py: PNG/full-Gram and fixed-pair controls.
* structured-pairing-proof.json, structured_pairing_probe.py:4231 partial core pairings.
* gs-profile-proof.json, gs_profile_probe.py:32 structured profile families.
* gs-profile-literal-controls.json, check_gs_profiles_literal.py: literal identity controls.

No pairing was found. These calculations exclude only the prescribed
structured templates of this particular H1436 representative. Mixed
core/border pairings, other core automorphisms, different row/column block
matchings, and other H1436 matrices remain unsearched. They prove neither
that this matrix is globally unpaired nor nonexistence of H5752. No new
Hadamard order or Lean theorem is claimed.
