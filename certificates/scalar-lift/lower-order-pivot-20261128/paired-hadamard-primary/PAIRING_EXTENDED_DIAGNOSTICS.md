# Extended affine pairing diagnostics for the literal H1436

This extends the earlier 32-automorphism profile audit. It remains an audit
of prescribed structured pairings of one matrix, not a classification of
all row/column pairings and not a nonexistence result for H5752.

## Every group involution, including mixing of the 2-primary factors

Every automorphism of C2^2 x C8 has the form

    a' = M a + v (c mod2),
    c' = u c + 4 l.a  (mod8),

where M is in GL2(F2), l,v are binary two-vectors, and u is odd modulo8.
There are 6*4*4*4=384 such maps. The C11 factor has ten automorphisms,
so the full group has3840. The script verifies all maps are distinct
permutations and retains those whose square is identity: exactly176,
including144 not in the earlier block-diagonal family.

The previous exact diagonal GS profile filter applies unchanged. For each
involution alpha, each of six identical row/column GS-block pairs, and all
row/column translations s,t, put c=t-s, d=alpha*s-t, K=im(I+alpha). Then

    A(z)A(alpha*z+c) = B(-z-s)B(alpha*(-z-s)+d)

must hold, and the right profile must be invariant under K. Four generating
translations suffice to prove that invariance. The script covers all
130842624 prescribed templates in2.23 seconds by this exact pruning.

Again the only2112 matches have alpha=identity and s=t (six GS-block pairs
times352 translations). Every one of those prescribed column pairings was
already excluded by the complete literal row-signature test. Thus there
is no pairing in the same-alpha affine-involution family when row and
column GS-block matchings are the same. This includes all mixing between
C8 and the C2 factors.

## Different GS block matchings: an odd-factor obstruction

Suppose a row-block pair and a column-block pair intersect in exactly one
GS-block index. Reorder within those pairs so that their common index is
top-left. The core rectangle contains the diagonal generator A and three
offdiagonal generators U,V,W (B,C,D, possibly inverted and with signs).
Pair group positions by affine maps alpha_R*x+s and alpha_C*y+t. The two
automorphisms may differ. Assume their restrictions to C11 are signs
(epsilon_R,epsilon_C), as they necessarily are for group involutions.

Fix the C2^2 x C8 coordinates, and on C11 put

    z=y-x, q=x+y.

Since2 is invertible modulo11, q and z are independent. The product of the
four rectangle entries factors as a function of q times a function of z.
In each sign case one factor is a single core generator:

| epsilon_R | epsilon_C | Singleton factor |
|---|---|---|
| +1 | +1 | A(z) |
| +1 | -1 | V(q+s) |
| -1 | +1 | U(q+t) |
| -1 | -1 | W(-q+s+t) |

To make the product constantly-1, that singleton must be constant on its
C11 fibre. As the two remaining group coordinates vary, its argument
covers every C2^2 x C8 fibre, because the relevant linear maps are
invertible. Therefore a structured pairing would force one of A,B,C,D
to be periodic under C11 translations.

The literal source disproves that necessary condition. A,B,C have32 of32
nonconstant C11 fibres; D has31 of32. In particular none of the four
sequences is periodic under the C11 factor. Hence different GS row/column
block matchings are also impossible in this affine family. The argument
permits independent row and column involutions and arbitrary mixing of
their 2-primary factors.

The factorization was checked on192 literal rectangles of size11x11,
covering all24 ordered triples of distinct GS-block indices, all four
C11 sign choices, independent mixed row/column automorphisms, and two
2-primary coordinate samples. Every factorization agreed; all192 sampled
singleton factors were nonconstant. This is a control for the algebraic
argument, not a substitute for its surjectivity step.

## Evidence and remaining scope

* gs_all_involution_profiles.py and gs-all-involution-profile-proof.json:
  complete176-involution diagonal profile audit.
* C11-fibre-nonperiodicity.json: exact fibre counts of the four generators.
* check_mixed_GS_factorization.py and mixed-GS-factorization-controls.json:
  independent literal controls for the odd-factor argument.
* paired1436-extended-diagnostic-summary.json: hashes of these inputs/results.

Mixed core/border column or row pairs, non-affine maps within group blocks,
automorphisms of C11 of orders other than1 or2, and other H1436 matrices
remain outside these results. Even among affine pairings with matching
GS-block matchings, this audit does not cover differing row/column
involutions; the mixed-matching lemma does allow them. No H5752 matrix,
new matrix order or Lean theorem has been obtained.
