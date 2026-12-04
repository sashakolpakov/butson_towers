# Independent per-row mode unions

The PSD replacement proof in PSD_DEDUP.md extends to the union of candidate
rows from R, P, S and B modes, provided the field pair and the complete
literal coarse row are fixed. Each retained representative must include an
actual candidate word and a mode that it satisfies.

All four modes use the same full eight-basis PSD key and coordinate order.
An R row must use the expanded full key, rather than the older shorter
reflected-row encoding. Equal keys and equal coarse rows imply equal PAFs,
so replacing a candidate by a representative from any permitted mode leaves
the summed core Gram and fixed-coarse border action unchanged.

The Goethals-Seidel construction does not require the four rows to share
one of the extra coupled Q/nonsquare symmetries. It only needs their common
base QR-invariance chart and the four-row correlation identities. Thus
independent mode choices in the four rows are valid. The union represents
existence across these choices; it does not retain a classification of
which particular mode pattern or which matrix representatives occur.

The single-free-row zero-w-coefficient filter must be disabled in this
union, since other selected rows may also carry w-containing norm terms.
Any other condition derived from a specific common mode pattern must also
be removed or checked after an actual tuple is selected.

For a union row pool to be complete, all its relevant mode generators must
finish, unless a separate proof covers the omitted tail. A completed empty
union row pool excludes that selected coarse source cell immediately.
Time, raw-word or distinct-key caps remain unfinished computations.

No binary lift, border, Hadamard matrix or new order is asserted here.
