# An exact finite test for a restricted block repair

30 November 2026. This is a conditional repair lemma, not a Hadamard
existence theorem. It removes continuous optimization from one proposed
endgame. It does not assert that a successful choice exists.

## The matrix assumptions

Let `n>=5` be odd. Suppose an integer matrix `A` with `4n` rows and eight
columns satisfies `A^T A=4n I_8`. Its first four rows form a sign matrix
`E`. Suppose a sign matrix `Z` completes this frame:

    EE^T = ZZ^T = 8 I_4,    EZ^T = 0.

Designate another eight rows as `K`. Assume their row sums are even and
`||K|| <= sqrt(10)+1`. Every remaining row of `A` is a sign row.
Fix `G` so that `2G` is a sign Hadamard matrix of order four. Apply `G`
to the first four rows and leave all other rows unchanged, giving `X`.
Its top rows `GE` are integral, and `X^T X=4n I_8`.

Consider right orthogonal maps that preserve the original boundary:

    O(D) = (E^T G^T E + Z^T D Z)/8,    D in O(4).             (1)

They satisfy `GE O(D)=E`. Conversely these are all orthogonal maps
with that prescribed boundary action. The question is whether `X O(D)`
is a sign matrix. The left action and the boundary are fixed throughout.

These hypotheses arise from the eight columns of an inversion pair in
the Goethals–Seidel matrix of an aligned type-A `Q=12` source. The own
eight rows have one double, three zeros and four signs each. Its block
has skew diagonal perturbations `2I+B`, with `||B||^2<=6`, and off-diagonal
blocks `+/-I`. Thus its norm is at most `sqrt(10)+1`. This application
requires the exact complementary source; the lemma does not supply it.

## At most 65,536 candidates

Put `U=X Z^T/2`. All its rows are integral: every nonorigin source row
has even coordinate sum, and every entry of `Z` is odd. Its origin rows
vanish. Also

    U^T U = 8n I_4.

The own-pair rows contribute operator norm at most
`||K Z^T/2||^2 <= 22+4 sqrt(10)`. The Gram of the remaining sign rows
therefore dominates `(8n-22-4 sqrt(10))I`, which is positive for `n>=5`.
Choose four such rows `x_i` for which `u_i=x_i Z^T/2` are independent,
and assemble their row matrix `U_0`.

For a sign image `y_i=x_i O(D)`, the boundary action requires

    y_i E^T = x_i E^T G^T.                                  (2)

There are at most sixteen possible sign rows `y_i`: choose four
independent columns of `E`; assigning the other four signs determines
the remaining coordinates uniquely. Reject an assignment unless those
coordinates are also signs and satisfy (2).

For each choice of four image rows, put `v_i=y_i Z^T/2` and assemble
`V_0`. The only possible map is

    D = U_0^{-1} V_0.                                       (3)

Check `V_0 V_0^T=U_0 U_0^T`, which is equivalent to orthogonality of
`D`, then check all entries of `X O(D)`. This exhausts every real `D`
in (1), using at most `16^4=65,536` exact candidates. Constructing and
checking the menu uses `O(n)` arithmetic operations, with an absolute
constant. No unknown full Hadamard matrix is enumerated.

For a complete paired array with only the origin left gauge applied,
assume its four origin columns are already signs after that action.
This holds in the stated application: the corner `2I` becomes `2G`,
and the other origin-column entries remain signs. The other column
pairs can be treated independently. The fixed model is
therefore decidable in `O(n^2)` exact arithmetic operations. This is a
decision procedure for the restricted model, not a successful
construction at every parameter. The cost assumes the stated source
and frame identities have been certified; checking both full Grams by
direct dense multiplication has a separate cubic cost.

## At most 1,152 candidates when small odd factors are absent

Every selected row `u_i` has norm at most four, and all four of its
coordinates have the same parity. Indeed distinct rows of `Z` differ
in four positions, so their contributions to `x_i Z^T/2` differ by a
sum of four signs. The common-parity lattice in `Z^4` has index eight.
Hadamard's determinant inequality consequently gives

    det U_0 = 8k,    0 < |k| <= 32.                          (4)

If `Y=X O(D)` is a sign matrix, `V=Y Z^T/2` is integral and `V=UD`.
Hence

    D = U^T V/(8n).

Together with (3), this shows that every entry of `D` has denominator
dividing `8 gcd(n,k)`. If every prime divisor of odd `n` exceeds 31,
that denominator is a power of two.

There are exactly 1,152 dyadic orthogonal matrices of order four. For
a unit column written in least dyadic denominator as `w/2^d`, `d>=2`
would give `sum w_i^2=4^d`; reduction modulo eight forces every `w_i`
even, contrary to minimality. Thus a column is a signed axis or has
four entries `+/-1/2`. The two types cannot be orthogonal to each other.
The full matrix is a signed permutation (384 choices) or half a sign
Hadamard of order four (768 choices). Testing this menu suffices under
the stated prime-factor condition, including every prime `n>32`.

This is specific to the fixed left action. With nonidentity left
rotations on the other pairs, the rows used above need no longer be
integer sign rows. Neither the finite-menu proof nor the dyadic
conclusion transfers to that larger model without another argument.

## Current control and remaining obligation

An exact menu replay on the retained length-11 source, with
`G=I-J/2`, found no repair in this entire fixed-left, fixed-boundary
class. Other origin choices were not exhausted. The independently
verified atomic `H(44)` repair changes the boundary and lies outside
this class. This failure does not concern general Hadamard existence.

A useful next construction must either prove successful choices in a
different reusable subclass, solve the coupled two-sided constraints,
or use larger sign trades. Weighted orthogonality alone does not force
any of these finishers to succeed.
