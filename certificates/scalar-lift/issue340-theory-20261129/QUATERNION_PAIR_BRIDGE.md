# An exact scalar-restriction baseline for issue 340

This is a proved construction baseline and an obstruction audit. It adds no
new Hadamard order or infinite existence family. The source audit located the
stronger classical product theorem H(4a), H(4b) => H(8ab), attributed to Agaian
in Table 4 of Egan--Kotsireas--London--Ó Catháin,
<https://arxiv.org/html/2610.27175v1#S4.T4>. The formulas below explain how the
quaternion-pair route reaches that established coverage using our scalar
restriction language.

## Exact source hypotheses

Let P consist of the sixteen quaternions

    (s0+s1*i+s2*j+s3*k)/2,  s0,s1,s2,s3 in {-1,1}.

Let A and B be square quaternion matrices of orders n and m with entries in P,
such that AA*=nI and BB*=mI. Group-developed perfect arrays give these complete
sources, but the proof does not require group development, parity of n or m,
or commutativity of the original scalar algebra.

Use the complex star embedding

    chi(a+b*i+c*j+d*k) = [[a+b*i, c+d*i], [-c+d*i, a-b*i]].

It satisfies chi(q*r)=chi(q)chi(r) and chi(conj(q))=chi(q)*. Put

    Gamma(q)=(1+i)chi(q).

For q in P, every Gamma(q) entry is in {1,-1,i,-i}. The complete block matrix
Gamma(A) has order 2n and Gram 2nI. Thus A supplies BH(2n,4), not merely a
real H(4n).

## A universal eight-dimensional pair rule

For a complex number z=a+b*i let

    rho(z)=[[a,-b],[b,a]],   F=[[1,1],[1,-1]].

Both rho(z) and F are real. Rho is a star representation, FF^T=2I, and
rho(z)F is a dense sign matrix for each fourth root z.

Define the 8 by 8 sign block

    Phi(q,r)=rho(Gamma(q) tensor Gamma(r)) (I4 tensor F).

Here rho is applied to each complex scalar entry. This is bilinear over R in
the ordered pair (q,r). It does not depend only on their quaternion product.
For every q,r in P it has all entries in {-1,1} and Phi Phi^T=8I.

More importantly, after fixed row and column permutations, applying Phi to
the pairs (A_ij,B_kl) is exactly the real scalar restriction of
Gamma(A) tensor Gamma(B). That complex matrix has order 4nm, entries in the
fourth roots and Gram 4nmI. Its realification followed by I_(4nm) tensor F
therefore has order 8nm, sign entries and Gram 8nmI.

This proves the universal implication

    P-Hadamard(n), P-Hadamard(m) => H(8nm).

The norm identity for arbitrary quaternions is

    Phi(q,r) Phi(q,r)^T = 8 |q|^2 |r|^2 I8.

It follows directly from chi and the frame identity. Repeating the complex
tensor step gives H(2^(r+1) product(n_j)) from r such sources. These remain
ordinary consequences of fourth-root tensor products and scalar restriction;
they must not be counted as new theoretical coverage.

## Sharp block-dimension threshold for a fixed pair rule

Consider a fixed function taking each ordered pair of half-units to a real
d by d sign block. Require that applying this function entrywise to every
pair of complete half-unit quaternion sources produces a sign Hadamard matrix
of order dnm. This includes the group-developed perfect-array setting, but
does not permit the output at equal input pairs to vary with their positions.
The least possible positive block dimension is exactly eight.

The upper bound is the displayed bilinear Phi. For the lower bound, use
n=m=3. The output order is 9d, so the elementary necessary condition on a
real Hadamard matrix of order greater than two gives 4 dividing d. It remains
to exclude d=4.

The argument below is the fixed-rule obstruction stated at checkpoint
[4dbce997](https://github.com/1337isnot1337/solved-conjectures/tree/4dbce997a8fa39a900c71b6c4a024141c826a5bf/research/hadamard-conjecture),
rederived here with sign outputs rather than half-sign outputs.

Let a=(1+i+j+k)/2, b=conj(a), K=J3-I3, and Q=aI3+bK. Since K has eigenvalues
2,-1,-1, the quaternion eigenvalues of Q are a+2b and a-b, both of squared
norm three. Thus QQ*=3I. Feed Q and an identical copy to the proposed rule,
and denote its four sign-block outputs by A,B,C,D according to the pairs
(a,a),(a,b),(b,a),(b,b). The assembled matrix is

    I3 tensor I3 tensor A + I3 tensor K tensor B
      + K tensor I3 tensor C + K tensor K tensor D.

Conjugate by the tensor product of real eigenbases of K. Two diagonal blocks
are W=A-B-C+D and Z=A+2B-C-2D. Both would need Gram 36I4. Take corresponding
rows alpha,beta,gamma,delta in these four sign blocks, and put

    w=(alpha-beta-gamma+delta)/2,  p=(beta-delta)/2.

Then ||w||²=||w+3p||²=9. The four entries of w lie in {-2,-1,0,1,2}, so their
absolute values must be 2,2,1,0. At the two positions of magnitude two, the
four signs are forced and p is the opposite sign to w. In particular p has
at least two nonzero entries, each of magnitude one.

Subtracting the two norm equations gives 2w dot p=-3||p||². Hence p has an
even number of nonzero entries. If that number is two, the forced positions
give w dot p=-4, but the equation requires -3. If it is four, the equation
requires w dot p=-6, while |w dot p| is at most 2+2+1+0=5. Both possibilities
are impossible. Therefore d=4 is excluded and the minimum is eight.

An independent finite control enumerates every one of the 2^16 possible
quadruples of four sign rows and tests the necessary unscaled equations

    ||alpha-beta-gamma+delta||²=36,
    ||alpha+2beta-gamma-2delta||²=36.

It finds zero simultaneous solutions. This is a finite check of the lower-
bound convention, separate from the written all-rule argument. The threshold
is a scoped statement about composition overhead in this fixed-rule model;
it is not a new Hadamard existence family or a priority claim.

## Why doubling the raw-product representation is insufficient

The product P*P is the full set of twenty-four Hurwitz units. It includes

    u=(-1+i+j+k)/2,    u^2=(-1-i-j-k)/2,
    1+u+u^2=0.

Any real-linear map L from H to real matrices preserves this relation. If
L(1), L(u), L(u^2) were all dense sign matrices, every entry would be a sum
of three signs equal to zero, which is impossible. Hence no fixed scalar-
linear rule can flatten the entire raw-product palette, at any output
dimension. This is the existing odd-integral-relation obstruction specialized
to Hurwitz units; no novelty is claimed.

The eight-dimensional rule avoids that obstruction because it remembers the
ordered pair. The pairs giving the same quaternion product need not give the
same Phi block. This distinction is essential: merely replacing a four-real-
dimensional representation by a larger one leaves the odd relation intact.

## A restricted four-dimensional closure

There is also a simple conditional composition at order 4nm. If A instead has
entries in Q8={+/-1,+/-i,+/-j,+/-k}, while B still has entries in P, their
ordered raw products remain in P. The matrix C_(i,k),(j,l)=A_ij B_kl has Gram
nmI automatically: summing over l first produces the central scalar
m delta_(k,k'), and summing over j then uses AA*=nI. The ordinary four-real-
dimensional representation has Gram nmI and entries +/-1/2; multiplying it
by 2 gives dense signs, order 4nm and Gram 4nmI. This is H(4nm).

This is not available for two nontrivial odd-size perfect arrays by inserting
a Q8 source: an odd number of Q8 units cannot sum to zero in their four
integer coordinates. Thus a Q8-valued perfect array of odd size greater than
one is impossible. Powers-of-two Q8 controls recover familiar doubling, not
new existence orders. Other even Q8 source families require a separate
comparison with the classical product closure before claiming a coverage
gain.

## Exact executable controls

`quaternion_bridge_exact.py` uses only Python's standard library. Run it with
an explicit output path:

```sh
python3 quaternion_bridge_exact.py --output /tmp/quaternion-bridge-replay.json
```

It checks
all 256 pairs in P by exact integer arithmetic; each 8 by 8 image is a sign
matrix with Gram 8I. It also confirms that raw products reach all 24 Hurwitz
units and verifies the displayed odd relation.

For full controls it builds explicit cyclic quaternion-perfect sources of
lengths 3 and 5, checks every source correlation, forms their complete
fourth-root matrices and scalar-restricts their tensor products. The H72 and
H120 outputs pass every pair of distinct rows (2,556 and 7,140 pairs). The
signed-byte hashes are recorded in `quaternion-bridge-exact-controls.json`.
These are known-order controls and not claims of matrix inequivalence.

## The actual length-five by length-seven palette

The script also replays the literal length-five and length-seven sources
derived from the paper's witnesses and independently recomputes every one of
the 35 product correlations on C5 x C7. Its actual used palette has twelve
symbols, not the full twenty-four. Nevertheless it already contains the
following relation, written in twice-quaternion coordinates:

    (-1,-1,-1,-1) + (0,0,2,0) = (-1,-1,1,-1).

The same entrywise odd-sum contradiction excludes a fixed real-linear dense-
sign map on this actual source palette at every dimension. All eight ordered
three-term relations of this form are independently recovered. The inputs,
palette, exact zero correlations and relation are in the JSON replay report.

There is a separate global limit on retaining the original source class.
The primary paper's Theorem 9 identifies cyclic QT sequences with cyclic
Williamson-type sequences. Its introduction explains that no such source
exists at length 35, using the cited earlier nonexistence results. Since
C5 x C7 is isomorphic to C35 while the paper supplies sources at 5 and 7,
no universal product, even a global nonlinear one, can always return a
perfect array in the same Q+ palette on the unchanged product group.
The half-unit palette P and Q+ differ by a fixed quaternion rotation, which
preserves perfection, so the same conclusion holds for P. This uses the
published nonexistence theorem; our finite controls do not reprove it.
It excludes preserving that source class, not a real Hadamard matrix of
order 140 or more general constructions.

Primary source: [Bennett--Bright--Colinot--Nayak, introduction and Theorem 9](https://arxiv.org/html/2601.22337).

The general existence proof is algebraic; finite controls check the literal
conventions and scaling. No Lean/kernel verification is asserted.
