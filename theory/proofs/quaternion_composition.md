# Quaternionic composition and existence coverage

[Issue 340](https://github.com/1337isnot1337/solved-conjectures/issues/340) motivates an all-size composition question. We examined that route together with our scalar restrictions and orthogonal designs. The useful outcome is a precise boundary for a universal block construction and an explicit multiparameter existence corollary. The product constructions used in the corollary are classical. No finite order, selected-family count or Lean claim changes here.

Write H(N) for the assertion that a real Hadamard matrix of order N exists. This notation makes no claim about matrix equivalence or the novelty of N.

## A multiparameter existence corollary

Our retained T631/Turyn/Spence theorem gives

\[
H\bigl(1262(q+1)q^r\bigr)
\quad(q\equiv1\pmod4\text{ a prime power},\ r\geq0).
\]

See the [uniform source proof](../../search/docs/EXTENDED_SPENCE_FAMILIES.md). Choose k such inputs independently and put

\[
a_i=631\frac{q_i+1}{2}q_i^{r_i}.
\]

Define c(1)=0 and, omitting terms whose argument is below one,

\[
c(k)=\min\{1+c(k-1),\;2+c(k-3),\;7+c(k-11)\}.
\]

Then, for every permitted choice of the independent parameters,

\[
\boxed{H\!\left(2^{2+c(k)}\prod_{i=1}^k a_i\right)}.
\]

Additional powers of two may be inserted by Sylvester tensoring. Two useful specializations are

\[
H\!\left(631^4\prod_{i=1}^4(q_i+1)q_i^{r_i}\right)
\]

and

\[
H\!\left(\frac{631^{12}}8\prod_{i=1}^{12}(q_i+1)q_i^{r_i}\right).
\]

The latter order is an integer because every q_i+1 is even. The q_i may repeat, and the r_i are arbitrary nonnegative integers. These statements give existence at all parameter values satisfying the written hypotheses, without a matrix search.

The proof uses three published products. Two inputs H(4a), H(4b) give H(8ab). Four inputs H(4a_i) give H(16 product(a_i)); twelve give H(512 product(a_i)). The two-input product is described in [de Launey (1993), Section 2](https://ajc.maths.uq.edu.au/pdf/7/ocr-ajc-v7-p123.pdf). The four-input result is [Craigen, Seberry and Zhang (1992), Theorem 1](https://documents.uow.edu.au/~jennie/WEBPDF/168_1992.pdf); the twelve-input result is [de Launey (1993), Section 3](https://ajc.maths.uq.edu.au/pdf/7/ocr-ajc-v7-p123.pdf). Their positive integer parameters need no symmetry, coprimality, distinctness or oddness hypothesis.

For a proof tree with u2, u4 and u12 internal nodes of the three kinds, the leaf count and extra exponent satisfy

\[
k-1=u_2+3u_4+11u_{12},\qquad c=u_2+2u_4+7u_{12}.
\]

Every nonnegative triple satisfying the first equation is realized by a tree: successively replace one leaf by the required number of children. Minimizing its cost gives the recurrence above. This proves optimality only among these three declared product rules. It does not optimize over all Hadamard constructions or over constructions retaining additional structured intermediates.

| Number of inputs k | Power E=2+c(k) in H(2^E product(a_i)) |
| ---: | ---: |
| 1 | 2 |
| 2 | 3 |
| 4 | 4 |
| 12 | 9 |
| 64 | 43 |

This corollary organizes a wider set of consequences of our existing source theorem than the seventeen selected one-parameter families. It is not a new multiplication theorem, and it is not counted as another new family. A finite member still needs a separate priority assessment before it can be labelled new to the best of the author's knowledge. The existing positive-screening code already uses the binary product; this assessment adds explicit unbounded formulas and the four- and twelve-input derivation machinery.

## Why the quaternionic product needs care

Let P be the sixteen unit quaternions (±1±i±j±k)/2. A square quaternion matrix Q over P with QQ*=nI gives a real H(4n) through the left regular representation. Multiplying two such arrays gives a correct quaternion norm but may introduce coordinate units alongside the half-integral entries.

This palette problem persists in an actual control. The published perfect sequences of lengths 5 and 7, rotated into P, have a perfect raw product on C5 x C7. Its twelve-symbol palette contains

\[
x=(-1,-1,-1,-1)/2,\quad y=(0,0,2,0)/2,\quad
z=(-1,-1,1,-1)/2,\qquad x+y=z.
\]

If a fixed real-linear map sent all three symbols to dense sign blocks, each coordinate would satisfy ±1±1=±1, which is impossible. This applies in every output dimension. It is an application of our existing odd-integral-relation obstruction, not a new general obstruction theorem. It says nothing about maps that use positions or mix several source entries.

There is also a limit on a broader attempted composition. Perfect sequences in the cited Q+ class exist at lengths 5 and 7, while the cyclic class at length 35 is empty. Since C5 x C7 is cyclic, even an arbitrary global rule cannot always keep its output in that perfect-sequence class on the direct-product group. This follows from the correspondence and nonexistence results discussed in [Bennett, Bright, Colinot and Nayak (2026), Theorem 9 and Section 1.3](https://arxiv.org/html/2601.22337v1). It is a source-class obstruction: H(140), for example, exists by Paley's order-139 construction.

Thus a universal product must change something substantial: its output source class, its order, or its allowable input pairs. Merely loosening the local search inside the same impossible model cannot supply a theorem.

## Separate frames and four-coordinate block gauges

Put `Q8={+/-1,+/-i,+/-j,+/-k}` and `Q24=Q8 union P`. The quotient
`Q24/Q8` is cyclic of order three; its two nonidentity cosets are `P`.
An odd-order quaternion-perfect matrix of order greater than one cannot
use a single coset. A global unit multiplication would put it in `Q8`,
and an off-diagonal row inner product would be an odd sum of signed
coordinate units, which cannot vanish modulo two.

This gives an obstruction even when the factor entries are initially
arbitrary quaternions. Suppose odd-order matrices `A,B`, of orders
`a,b>1`, satisfy `AA*=aI`, `BB*=bI`, and every ordered entry product
`A_ij B_kl` lies in `P`. Their entry norms must be constant reciprocals;
the diagonal Gram equations force both constants to be one. Fix entries
`a0,b0` and replace the factors by `A'=A b0`, `B'=b0^(-1)B`.
Then `A'` lies in `P`, while

    b0^(-1)b = (a0 b0)^(-1)(a0 b)

puts `B'` in `Q24`. Both perfect factors must use at least two quotient
colors. Two subsets of `Z/3Z` of size at least two have zero in their
sumset, contradicting the half-unit palette for every ordered product.
Real orthogonal row and column changes within each factor preserve
perfection, so none of those separate changes avoids this obstruction.

If only the first factor is perfect and `Sc(BB*)=bI`, the same argument
forces `A'` to use both half-unit cosets and `B'` to lie entirely in
`Q8`. Thus `B'=D0+iD1+jD2+kD3` consists of four disjoint ternary
matrices, with supports covering every cell and summed Gram `bI`.
Conversely those palettes give half-unit products. Turning that palette
into a Hadamard matrix still requires the verified commuting-coefficient
and transpose-involution conditions of the construction. For arbitrary
quaternion matrices the reverse row pairing is not the column Gram;
perfection of `A` alone is not being used to infer the missing identities.
This identifies the existing represented T-source mechanism as the
remaining separate-factor case, without proving a uniform source supply.

Now let both sources be quaternion-perfect `Q24`-valued matrices of odd
orders `a,b>1`. Represent their ordered tensor entries by four-dimensional
left multiplication blocks
`g_rc=L(t_rc)`. The real matrix with blocks `2g_rc` has order and Gram
scale `4ab`. Allow arbitrary real orthogonal block gauges `U_r,V_c`,
depending on both source indices, and ask whether every `2U_r g_rc V_c`
is a sign block. Such a normalized block must be a Hadamard matrix
divided by two.

Write `W=O(4,Z[1/2])` and let `B` be its signed permutation subgroup.
The dyadic unit-vector argument gives exactly 384 signed permutations
and 768 half-Hadamard matrices. For least denominator `2^d`, `d>=2`,
four integer squares summing to `4^d` would have all numerators even
by reduction modulo eight. The remaining unit vectors are coordinate
axes or half-cube vectors; an orthogonal frame cannot mix those types.

Normalize the source connection by its cycle products

    h_rc = g_00 g_r0^(-1) g_rc g_0c^(-1).

Successful block outputs `H_rc=U_r g_rc V_c` put
`U_0 h_rc U_0^(-1)=H_00 H_r0^(-1)H_rc H_0c^(-1)` in `W`.
The subgroup generated by the `h_rc` lies in `L(Q24)`. Every such
subgroup has type `1,C2,C3,C4,C6,Q8,Q24`. Any orthogonal conjugation
of one of them into `W` can be matched on that subgroup by a signed
permutation:

- The trivial subgroup and `C2={I,-I}` are fixed by every conjugation.
- An order-three generator has trace `-2`. Its image cannot be a
  signed permutation, whose order-three trace is one. If `h` is its
  image, `S=2h+I` is a skew conference matrix with `S^2=-3I`.
  Writing its upper entries as `(a,b,c,d,e,f)` gives
  `(d,e,f)=(epsilon*c,-epsilon*b,epsilon*a)` for four independent
  signs `a,b,c,epsilon`. Diagonal signs and coordinate permutations
  conjugate all sixteen possibilities.
  This also handles `C6`, since its remaining generator is `-I`.
- An order-four generator is skew. A half-Hadamard has nonzero
  diagonal, so its image is one of twelve skew signed permutations.
  Their oriented coordinate pairs give the required conjugation.
- For `Q8`, let `J1,J2` be the images of `L(i),L(j)`. For a coordinate
  axis `e`, the columns `e,J1e,J2e,J1J2e` form a signed permutation
  intertwining the generators. Agreement on `Q8` gives agreement on
  its real span, the full left quaternion algebra, hence also on `Q24`.

Let `S0` be such a signed permutation, matching `U_0` on the cycle
subgroup. Then the finite gauges

    Uhat_r = H_r0 H_00^(-1) S0 g_00 g_r0^(-1),
    Vhat_c = g_0c^(-1) S0^(-1) H_0c

reproduce every block output exactly. This removes all continuous
freedom without assuming the desired endpoint.

The group `W` permutes three frames: the coordinate units and the two
half-cube chirality classes. `B` stabilizes the coordinate frame, and
`L(Q24)` acts on them through `C3`. Finite block gauges therefore give
the same palette feasibility as quaternion row and column phases
chosen among powers of `q=(1+i+j+k)/2`.

Those phases cannot flatten the odd tensor. Reduction of the Hurwitz
ring modulo its norm-two prime sends `Q8` to one, the other cosets to
`omega,omega^2` in `F4`, and conjugation to squaring. Each perfect source
is unitary over `F4`. In an odd half-unit perfect matrix every row must
use both colors: a constant-color row paired with another row would
sum an odd number of only two nonzero field values, which cannot vanish.
After hypothetical tensor row/column phases, fix an outer row and
column. The inner `b`-by-`b` block is perfect, so each row uses both
colors. Comparing two outer rows multiplies this inner row by a constant
field phase; staying in the two allowed colors forces that phase to be
one. The two corresponding outer source rows would then be proportional
over `F4`, contradicting unitarity.

Thus arbitrary orthogonal gauges within the four-coordinate blocks do
not flatten any such odd-by-odd perfect `Q24` tensor. Mixing distinct
source indices, changing the construction, or using a scalar-only
second factor remains outside this theorem. In the latter case the
actual GS block labeling must be checked separately.

Independent finite controls enumerate all 1,152 dyadic frames, the
sixteen order-three conjugates, twelve skew complex structures, and
48 ordered `Q8` intertwiners. The three-frame action has six fibers of
size 192. These checks support the group calculations; the argument
above, rather than a finite matrix search, proves the stated scope.

## A scalar-norm test before searching raw products

The cyclic quaternion-perfect endpoint is stronger than a
Goethals–Seidel endpoint. This distinction matters at 35, 47, 53 and 59:
the former is excluded even without symmetry. Right-multiplying one
circulant component of a near-Williamson source by the reversal
permutation supplies a valid noncirculant matrix source instead. This
differs from coefficient reversal, which remains circulant. It does
not supply a flat raw product automatically. The four finite exclusions
do not rule out quaternion-perfect sources at every sufficiently large
length; they do refute an unrestricted all-input closure rule.

Here is an exact test for the weaker scalar norm. Work over real
commutative group algebras, with star reversing the group coordinate and
conjugating quaternion units. Suppose

\[
\operatorname{Sc}(qq^*)=a\delta,\qquad
\operatorname{Sc}(rr^*)=b\delta,
\]

and put

\[
q^*q=a\delta+L_q,\qquad qq^*=a\delta+R_q,
\]

and similarly for `r`. The defects are pure-imaginary quaternion
polynomials. On independent
group factors, cyclicity of the scalar part gives

\[
\operatorname{Sc}\bigl((qr)(qr)^*\bigr)
=ab\delta-\sum_{j=1}^3(L_q)_j\otimes(R_r)_j.                 \tag{1}
\]

Indeed, move `q*` to the front inside the scalar part and expand
`(a delta+L_q)(b delta+R_r)`. The scalar part of a product of pure
imaginary quaternions is minus their coefficient dot product. Thus the
required scalar norm holds **if and only if** the coefficient spans of
`L_q` and `R_r` in `R^3` are orthogonal. This is a coefficientwise
criterion, not an average. A constant middle unit quaternion rotates
one span; it cannot make a full three-dimensional span orthogonal to
any nonzero span.

For a near-Williamson cyclic input
`q=(A+iB+jC+kD)/2`, with `B,C,D` symmetric, both defects factor as

\[
L_q=R_q=(A^*-A)(B,C,D)/4.                                  \tag{2}
\]

At prime length `p`, a nonzero skew factor `A*-A` is invertible on
the augmentation ideal over `Q`: its trivial component is zero and
its `Q(zeta_p)` component is nonzero. The defect span is therefore the
span of the centered sign triples `(B_t,C_t,D_t)`.

For `p>12`, its low-rank possibilities are restricted:

- Rank one forces antipodal cube vertices, hence a body-diagonal
  coefficient line `(±1,±1,±1)`. Otherwise one row would be constant,
  contributing `p^2>4p` to the squared row-sum norm.
- In rank two, a plane normal with one zero coordinate forces a
  repeated or opposite pair of rows, so its normal is a permutation
  of `(1,±1,0)`. A cube plane with all three normal coordinates
  nonzero and at least three noncollinear vertices instead has equation
  `±x±y±z=±1`. Its signed row sums would total `±p`, giving
  `p^2<=3(beta_B^2+beta_C^2+beta_D^2)<=12p`, a contradiction.

Two nonzero spans of these types cannot be orthogonal: body diagonals
have odd nonzero dot products, a body diagonal cannot be a
face-diagonal normal, and two planes have dimensions summing to four.
A full span cannot be orthogonal to any nonzero span either.
Consequently the raw product of two genuinely asymmetric
near-Williamson inputs of prime lengths greater than 12 fails even
the scalar norm test (1). This assertion includes component signs and
permutations; it does not cover arbitrary middle rotations of the
rank-deficient cases, independent shifts that change the symmetry
type, or nonlocal matrix constructions.

A replay of the 19 retained near-Williamson inputs found both cyclic
defect ranks equal to three in all 18 genuinely asymmetric fixtures;
the symmetric width-69 fixture has rank zero. Szöllősi's separate
two-symmetric width-47 fixture also has both ranks three. An independent
Hamilton-convolution replay verifies these ranks. For the unreversed
width-35 and width-47 fixtures, a direct mixed-lag calculation gives
unnormalized scalar defect 64 at lag `(1,1)`, equal to the corresponding
unnormalized negative dot product; the normalized value in (1) is 4.
Their raw product therefore cannot be used even after
an arbitrary constant middle quaternion rotation.

This exclusion concerns the unreversed cyclic rows. All 19 existing
matrix sources still pass their exact sign, symmetry, six commutation
and six amicability checks after the recorded reversal. For
near-Williamson input `(A,B,C,D)`, the lift `(AR,B,C,D)` is symmetric
and commuting because `B,C,D` commute with both `A` and reversal `R`.
It preserves the summed Gram. The cyclic nonexistence theorem does not
apply to this noncirculant lift.

One such perfect matrix source can be multiplied with any binary
scalar-complementary cyclic source while retaining the scalar norm in
(1). Twice the
quaternion coefficient matrices are then integral, with each physical
cell either four signs or one signed double and three zeros. They
commute and have total Gram `4ab I`. The involution
`J=I_a tensor R_b` implements transpose, so the generalized GS array
is an exact integer orthogonal matrix of order `4ab`. A sign palette
and a reusable output type are additional requirements; this weighted
construction alone supplies neither.

## A parity obstruction for the divided two-square product

The broader normal commuting quaternary-pair construction does not
make the standard divided two-square product flat. This can be checked
without any circulant assumption. Let quaternary matrices `X,Y` of
odd order `a>1` satisfy `XX*+YY*=2aI`. Their entrywise relative phase
parity cannot be constant. Otherwise multiply `Y` by `i` if needed so
that `(X+Y)/2=P` and `(X-Y)/2=Q` have disjoint quaternary-or-zero
supports covering every cell, and `PP*+QQ*=aI`. Modulo `1+i`, write
those supports as `S,J+S` and put `r=S1` over `F_2`. The norm becomes

\[
I=J+r1^{\mathsf T}+1r^{\mathsf T}.
\]

Every distinct pair of rows would require `r_i+r_j=1`, impossible on
three rows. Now consider

\[
E=\frac{X\otimes U-Y\otimes V^*}{1+i},\qquad
F=\frac{X\otimes V+Y\otimes U^*}{1+i}.
\]

Although the norm identity holds under the commuting-normal pair
hypotheses, fixing any second-factor entry shows that flatness of `E`
alone would force the forbidden constant relative parity of `X/Y`.
Thus this formula cannot give the desired product for nontrivial odd
inputs, including the Szöllősi pair class. Position-dependent repairs
and other products require their own norm and entry proofs.

## A complete pilot of axis-only near-Williamson repairs

The weaker repair target also needs a scope check before a long search.
Take the retained clean WT5-by-WT7 product on `C5 x C7`. Its four rows
are even under each coordinate inversion. Keep all entries with both
coordinates nonzero fixed, and seek a binary scalar-complementary
endpoint with at most one nonsymmetric row. Such an endpoint would
give a reusable matrix source after right-multiplying that row's
circulant by the reversal permutation.

Only one axis can carry asymmetry in that row. Write it as
`A=E+u(x) delta_y+delta_x v(y)`, with `E` separately even and `u,v` odd.
Its norm is

\[
AA^*=E^2-u^2\delta_y-\delta_xv^2-2u\otimes v.
\]

The last term is odd in both variables; every other term of the
required summed norm is separately even. Hence `u tensor v=0`, so
`u=0` or `v=0`. There are therefore eight finite cases: the choice of
nonsymmetric channel and of its active axis.

Each case has 26 or 27 independent sign bits, including every origin
column. One encoding uses cached XOR variables and mismatch counts;
a separate encoding uses 44 raw axis bits, explicit symmetry equations,
and direct sign-agreement counts. Both include all 35 exact periodic
autocorrelation equations and independently reconstruct the source.
CP-SAT and Z3 both completed all eight cases as infeasible, without a
timeout. Their scripts, versions and terminal results are retained;
no externally checked UNSAT proof logs or Lean proofs are claimed.

Thus these two independent exact solver replays reject the axis-only
finisher for this literal source, rather than merely failing to find
a short repair. Different input sources, changes away from the axes,
and broader matrix repairs remain outside the pilot.

## Keeping the ordered tensor factors

A positive construction appears when we keep the two quaternion inputs separate until the final entry test. Use the complex *-representation

\[
\chi(a+bi+cj+dk)=
\begin{pmatrix}a+bi&c+di\\-c+di&a-bi\end{pmatrix},
\qquad \Gamma(Q)=(1+i)\chi(Q).
\]

For Q over P, every entry of Gamma(Q) is a fourth root of unity and

\[
\Gamma(Q)\Gamma(Q)^*=2nI_{2n}.
\]

Consequently, Gamma(Q) tensor Gamma(R) is a BH(4nm,4). For a complex scalar z, put

\[
\rho(z)=\begin{pmatrix}\Re z&-\Im z\\\Im z&\Re z\end{pmatrix},
\qquad F_2=\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
\]

Every block rho(z)F2 is a sign block when z is a fourth root. The representation preserves the adjoint and F2 F2^T=2I, so the final real matrix has order and Gram scale 8nm. This defines one fixed bilinear map Phi from an ordered pair of symbols in P to an 8-by-8 sign block. It does not factor through their quaternion product: the replay exhibits equal raw products whose Phi images differ. Retaining the tensor data is what avoids the palette relation above.

The same argument with k inputs gives H(2^(k+1) product(n_i)). This is a clean scalar proof, but its existence conclusion is already implied by the classical binary product. It must not be presented as new Hadamard-order coverage.

## Eight is sharp for this fixed-entrywise model

Consider a fixed symbol-pair rule that outputs d-by-d sign blocks and must give H(dnm) for every pair of P-valued quaternion Hadamard arrays of odd sizes greater than one. The smallest possible d is eight.

The upper bound is Phi. For the lower bound, take the size-three quaternion array with diagonal a=(1+i+j+k)/2 and off-diagonal b=(1-i-j-k)/2. Its quaternion Gram is 3I. Applied to this array twice, a fixed rule has only four output blocks. The final order is 9d, so Hadamard divisibility leaves d=4 as the only possibility below eight.

Normalize the four putative blocks A,B,C,D to have entries ±1/2. The two eigenvalues 2 and -1 of J3-I3 force both

\[
W=A-B-C+D,\qquad W+3(B-D)
\]

to have row Gram 9I. A row w of W has entries in {-2,-1,0,1,2} and squared norm nine, so its squared entries are 4,4,1,0. Put p equal to the matching row of B-D. At the two positions where |w|=2, p=-sign(w). Norm equality requires

\[
2w\cdot p=-3\lVert p\rVert^2.
\]

The number of nonzero entries of p must be even and at least two. If it is two, the forced dot product is -4 whereas the equation requires -3. If it is four, the equation requires -6 whereas |w dot p| is at most the l1 norm of w, namely five. Both cases are impossible.

This rederives the four-block obstruction from the [issue's follow-up](https://github.com/1337isnot1337/solved-conjectures/issues/340#issuecomment-7125691672) and combines it with a classical positive construction to settle the minimum block size in this model. Separate implementations also exhaust all 65,536 four-row sign assignments: 2,304 pass the first necessary norm equation, 5,120 pass the second, and none passes both. All 256 ordered half-unit palette pairs pass the dimension-eight sign and Gram tests.

The minimum-eight statement does not restrict position-dependent or nonlocal constructions. It does not prove nonexistence of a Hadamard order, and no priority claim is made for the structural corollary.

## The bridge to our T-source method

The circulant QT-to-amicable argument extends to a finite abelian group. At each complex character write the four component values as zj=xj+i yj and put wij=xi yj-yi xj. The quaternion norm equations give

\[
w_{01}=-w_{23},\quad w_{02}=w_{13},\quad w_{03}=-w_{12}.
\]

The Plücker identity w01 w23-w02 w13+w03 w12=0 then becomes a negative sum of three squares. Hence every wij vanishes, and the four real group-developed blocks are pairwise amicable. This proof uses commutativity of the character values; it does not assert the conclusion for arbitrary nonabelian or nongroup-developed arrays.

After the common quaternion rotation identifying Q+ with P, a perfect Q+ array on a finite abelian group G therefore supplies four sign blocks of order |G|, with summed Gram 4|G|I and pairwise amicability. They can be substituted into our exact T631 design. The weighted algebra-valued source has order 2524 and Gram scale 2524|G|. Restriction in the inverse-group basis has trace metric I_|G|, and disjoint coefficient supports give a sign endpoint H(2524|G|). Source symmetry is unnecessary.

This is a conditional lifting theorem: it requires an actual complete perfect array. It does not supply one for every G. In particular, it does not evade the length-35 source-class obstruction.

## Mixing distinct source positions

The block-gauge obstruction above does not cover mixing different source indices.
One verified route of this kind realizes classical Cooper–Wallis
substitution. Suppose a supplied full design
`OD(4t;t,t,t,t)` has disjoint ternary coefficient matrices `E_i` with

\[
\sum_i|E_i|=J,\qquad E_iE_i^T=tI,\qquad
E_iE_j^T+E_jE_i^T=0\quad(i\ne j).
\]

If four sign matrices `W_i` of order `b` are pairwise amicable and
have summed Gram `4bI`, then

\[
H=\sum_i E_i\otimes W_i,\qquad HH^T=H^TH=4tbI.
\]

Amicability cancels the cross terms; disjoint coefficient supports make
each entry exactly one signed entry of a `W_i`. The two arguments are
separate: a summed Gram identity alone would not prove the alphabet.
[Cooper–Wallis, Theorem 3, pp. 274–275](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/8842ACA441F6CBF1272F7D4B58E84D11/S0004972700045019a.pdf/construction_for_hadamard_arrays.pdf)
already gives this source mechanism. It is not a new Hadamard construction.

The coupled-frame realization uses both quaternion chiralities. For
`S=sum_i L_i tensor W_i`, partial transpose on the four quaternion
coordinates, leaving each inner `W_i` untouched, gives

\[
(L_3\otimes I)\Gamma(S)(L_3^T\otimes I)
=\sum_i\epsilon_iL_i\otimes W_i,
\qquad \epsilon=(1,1,1,-1).
\]

Both sides have Gram `4bI` by amicability. Partial transpose is not
being assumed to preserve arbitrary matrix Grams. The real Clifford
decomposition of the `E_i` uses copies of these two chiralities; its
coordinate changes mix distinct source indices. This explains why the
construction escapes the preceding four-coordinate block-gauge theorem.
An independent replay from literal coefficient and frame matrices
reproduced the old H36 and H60 endpoints, every entry and both full Grams.
Their natural four GS blocks fail all six amicability tests, so these
endpoints do not themselves provide reusable Williamson-type inputs.

Keeping the original four colors does not fix that closure problem.
After the first substitution retain `F_i=E_i tensor W_i`, and let
`G_i=W_iW_i^T`. For another amicable sign tuple `Z_i` of order `c`
with summed Gram `4cI`, put `M_i=Z_iZ_i^T`. Substituting these into
the unchanged colors gives a
sign matrix with the required Gram if and only if

\[
\sum_iG_i\otimes M_i=4bcI,
\quad\text{equivalently}\quad
\sum_i(G_i-bI)\otimes(M_i-cI)=0. \tag{*}
\]

For two odd circulant binary tuples of lengths `b,c>1`, this is
impossible. At nonzero lags write their individual correlations as
`g_i=b-4u_i` and `h_i=c-4v_i`; a cyclic binary row differs from its
translate in an even number of positions. The two summed-Gram equations
give `sum_i u_i=b` and `sum_i v_i=c`, hence

\[
\sum_i g_ih_i\equiv-4bc\not\equiv0\pmod {16}.
\]

This contradicts the corresponding off-diagonal entry of (*). Component
signs, permutations, and reversal lifts with the same individual Grams
do not change the obstruction. It excludes unchanged-color reuse;
recoloring or mixing supports would require another construction.

## Semi-Williamson products and their entry frames

There is a classical reusable class with zeros. A semi-Williamson tuple
consists of four pairwise amicable ternary matrices `T_i` of order `N`
with summed Gram `2NI` and exactly two nonzero coefficients at every
matrix position. Seberry–Zhang prove

\[
\operatorname{SWT}(m),\operatorname{WT}(n)
\longrightarrow\operatorname{SWT}(mn).
\]

Paired averaging first gives `SWT(n)` from `WT(n)`. Iteration supplies
`W(4N,2N)` for products of supplied Williamson-type orders.
The statement about H8N on printed page 69 assumes a second disjoint
weighing matrix; it is not an unconditional Hadamard output of the
product theorem.
[Seberry–Zhang, Lemmas 3–4 and Theorem 1, pp. 66–69 (1992)](https://combinatorialpress.com/jcmcc-articles/volume-011/semi-williamson-type-matrices-and-the-w2nn-conjecture/).

For a given semi-Williamson palette there is an exact constant-frame
test. Partition its two-coordinate supports into the three matchings

\[
\{01,23\},\qquad\{02,13\},\qquad\{03,12\}.
\]

There exists `O in O(4)` such that every coefficient vector `x` becomes
a sign vector `sqrt(2)Ox` if and only if the palette misses one matching.
For sufficiency, apply an H2 frame separately to the two pairs of the
missing matching. Every used support meets both pairs once, so all four
output coordinates are signs. Linear combinations preserve amicability,
and the factor `sqrt(2)` changes the summed Gram to `4NI`; thus this
case gives a Williamson-type tuple and H4N.

For necessity, divide each root vector by `sqrt(2)` and identify opposite
vectors. Within one matching the four root lines are orthogonal; across
matchings their absolute inner products are `1/2`. Occupying all three
matchings therefore gives a triangle in that inner-product graph. The
eight projective sign-cube lines, normalized to length one, split by
coordinate product into two orthogonal bases. Their absolute-inner-product
`1/2` graph is bipartite, so cannot contain such a triangle. This rules
out every fixed real orthogonal coefficient frame, including one chosen
after seeing the source.

An actual classical product already occupies all three matchings. Set
`F=J_3-I_3`; then

\[
T=(I\otimes I,\ F\otimes I-I\otimes F,
       (I-F)\otimes(I-F),\ -F\otimes F)
\]

is the order-nine product from the order-three Williamson tuple.
Using `F^2=F+2I` verifies its summed Gram `18I` and all amicabilities.
Its entry vectors are `(1,0,1,0)`, `(0,-1,-1,0)`, `(0,1,-1,0)` and
`(0,0,1,-1)`. They use all three matchings. The obstruction concerns
this constant-frame method; H36 itself is a known positive control.

There is also a terminal extraction test using row and column quaternion
gauges. For `Q=sum_i e_i T_i`, the matrix `V=(1-i)Q/2` has entries
in `Q24` and satisfies `VV*=NI`. The three support matchings above
map, respectively, to its three `Q8` cosets. Thus its support labels
`c_rc in Z/3Z` suffice to test

\[
c_{rc}+a_r+b_c\ne0\pmod3\quad\text{at every entry}.
\]

A solution gives a half-unit source, then BH(2N,4) and H4N by the
existing transfer. It need not preserve coefficientwise amicability,
so it is not a proved reusable semi-Williamson product. For the displayed
order-nine source all `3^8=6561` normalized row-phase assignments were
checked; none admits column phases. This also illustrates the stronger
odd-tensor block-gauge obstruction above. Mixing distinct source positions
remains outside these frame restrictions.

The printed multiplication lies exactly inside that older obstruction.
For an old tuple `(X,Y,Z,U)` of order `m` and a new WT tuple `(K,L,M,P)`
of order `n`, its quaternion output is

\[
Q_{\rm new}=\tfrac12
(X-iZ-jU-kY)\mathbin{\otimes_{\!\mathbb H}}(K+iM+jP+kL).
\]

Here the tensor entries are ordered quaternion products. Set
`alpha=(1-i)/2`. The factors `alpha(X-iZ-jU-kY)` and
`(K+iM+jP+kL)/2` are Q24-valued perfect matrices of orders `m,n`;
the coefficient permutation preserves all amicabilities. Their ordered
tensor is exactly `alpha Q_new`. Thus for odd `m,n>1`, even arbitrary
orthogonal gauges confined to its four-coordinate row and column blocks
cannot finish the generated product. This applies to the printed product,
not to every semi-Williamson source or to nonlocal support mixing.

## Arithmetic for nonlocal completion

Let `W` be a supplied `W(4N,2N)`, with `N` odd, and write `S=|W|`.
A real right mixer giving a sign endpoint `H=WR` necessarily satisfies

\[
R=\frac{W^TH}{2N},\qquad NR\in\mathbb Z^{4N\times4N}.
\]

Each dot product in the numerator is a sum of `2N` signs, hence even.
Thus every reduced denominator divides `N`. A dyadic right mixer is
therefore integral. If it gives a Hadamard endpoint, `R^TR=2I`; its
columns have exactly two unit entries. Their corresponding columns of
`W` must have complementary supports. Conversely complementary support
classes of equal multiplicity give a skew signed permutation `P`, and
`W(I+P)` is sign with both Grams `4NI`. Integer norm-two matrices are
signed, permuted sums of H2 blocks, so this criterion exhausts integer
and dyadic right mixing. It does not restrict general two-sided mixing.

For an odd quaternion two-coordinate source, complementary physical
columns cannot cross source indices. In each four-row block their
supports are affine lines in `F2^2`; complementary lines have the same
direction. A cross-index pair would therefore give identical matching
columns, hence identical columns in the unitary F4 reduction of
`(1-i)Q/2`. This contradicts invertibility. A companion exists exactly
when every source column omits a matching. The printed product of two
nontrivial odd WT factors has no such pairs. In the two literal product
controls, even independent row and column permutations cannot produce
a disjoint equivalent companion: the support and its complement have
different triple-intersection histograms. Those latter exclusions concern
only the retained W36 and W60, not all sources.

There are useful preflights before enumerating signs. If a sign column
uses `k` columns of `W` with coefficient denominator `D>1`, an invertible
ternary `k`-minor expresses those coefficients by Cramer's rule. Hence

\[
D\mid\det M,\qquad q\le k^{k/2}\quad\text{for every prime }q\mid D.
\]

For prime `N=p` and no complementary pairs, every endpoint column
therefore needs a support size at least
`(2-o(1)) log(p)/log(log(p))` as `p` tends to infinity. This is a
restriction on this completion method, not on Hadamard existence.
At most three input columns never
improve the pairing rule: a ternary three-minor has determinant at most
four, so an odd nonintegral denominator can only be three. Norm two
then forces coefficient magnitudes `(4,1,1)/3`; a zero in the dominant
weighing column makes a sign output impossible. Four-input nonintegral
columns do occur in supplied-H benchmarks; no uniform repair follows.

More generally, for odd `D|N`, the following conditions on an integer
`4N`-by-`4N` matrix `Z` give an exact full-frame criterion:

\[
WZ\equiv0\pmod D,\qquad SZ\equiv J\pmod2,\qquad
Z^TZ=2D^2I. \tag{**}
\]

They make `H=WZ/D` integral with odd entries and column Gram `4NI`.
Every column has `4N` odd entries and squared norm `4N`, so every
entry is a sign. Conversely an endpoint with mixer denominator dividing
`D` supplies such a `Z`. For a single column, replace the last identity
by `||z||^2=2D^2`. If `q|D` for its reduced denominator, `z mod q` is
a nonzero word in `ker(W mod q)`. The code's minimum distance supplies
another exact support bound. These congruences permit code-based lifting;
finding a full orthogonal frame in the required coset is still necessary.

At the full denominator `D=N`, this criterion is exactly the original
Hadamard problem in changed coordinates. In fact the entire congruence
coset is

\[
\mathcal A_N=\tfrac12W^T\mathbf1+W^T\mathbb Z^{4N},\qquad
h\longleftrightarrow z=\tfrac12W^Th,
\quad h\in(2\mathbb Z+1)^{4N}.
\]

Its minimum squared norm is `2N^2`, with exactly `2^(4N)` minimum
vectors: the images of all sign vectors. Inner products scale by `N/2`,
so their orthogonality graph and full-frame problem are precisely those
of the sign cube. Independent uniform sampling of these minimum vectors
therefore gives no source-dependent probability improvement. For a
proper divisor `D`, the image instead retains the restriction
`W^Th=0 mod(N/D)` on odd vectors. Thus the proper-denominator exclusions
below are informative, but moving to the full denominator only removes
those exclusions. A useful construction still needs an additional source
property that produces a frame; the equivalence (**) is not one.

The literal order-nine semi-Williamson product illustrates why using the
full denominator matters. Its W36 output has `ker(W^T mod3)` equal
to a direct sum of three length-twelve codes. Each block has dimension
six and exactly 24 full-sign words: the signs of twelve orthogonal
Hadamard basis vectors. Exact row reduction and all `3^6=729` words
per block verify these assertions. The input and output kernels are
kept distinct in the replay.

For any three such basis blocks, there are at most half as many mutually
orthogonal full-sign columns as their total length. To see this,
write a candidate partial frame as `diag(B1,B2,B3)T`. Each column of
`T` has one signed unit in each of the three row groups, and orthogonal
columns have inner products `3I`. Their support triples intersect in
zero or two positions. An intersecting pair has supports `abc,abd`,
with `c,d` in the same group. Any third support in that component must
share the core `ab`: the alternatives `acd,bcd` repeat a group.
Three columns sharing that core would require three nonzero orthogonal
vectors in two dimensions. Thus components have at most two columns
on four rows, or one on three rows. There are at most half as many
columns as rows. Disjoint two-column components attain the bound when
each group size is a multiple of four.

Consequently at most 18 orthogonal H36 columns can have effective mixer
denominator dividing three for this source. A literal 18-column frame
attains that bound. Any full endpoint must use denominator nine in at
least 18 columns. This excludes all smaller-denominator frames, regardless
of sparsity; it does not exclude H36. The independently supplied classical
H36 control gives an exact full mixer with denominator nine.

The local recovery record `recovery/support-companion-20261130/` retains
the source-bound integer replays, complete small-code enumerations,
four-column census, finite lift results and independent proof reviews.
No construction satisfying (**) uniformly, or complete source supply
at every sufficiently large required order, has been proved.

## A fixed border for a uniform quotient profile

The [quotient-lift proof](quotient_lift.md) now keeps the uniform arithmetic
profiles, fixed H12 border, exact C4 channel alphabet, and remaining binary
correlation equations together. It gives H(16k+12) conditional on the full
binary lift; the lift has not been proved uniformly. The known-order
controls and their finite scopes are recorded there.

## What this does for the present search

The new product-rule machinery does not remove any of the current candidates through order 100000. For a four-input output 16abcd in that range, sort a<=b<=c<=d. Then ab<=79. The baseline already knows H(4ab), so two binary products with H(4c) and H(4d) give the same result. For a twelve-input output 512m, m<=195; the already known H(4m) tensor H(128) gives that order. Strong induction covers nested product trees. The independent audit checks the complete known prefix, 66,838 sorted four-factor tuples and all 195 twelve-product multipliers.

The four quotient-search targets considered in this audit are all 4 modulo 8. A product whose output is necessarily divisible by eight cannot settle those cases directly. A theorem that improves their coverage must provide a new odd-core source family or a construction with less inflation under additional source hypotheses. A source-specific global flatness theorem remains worth pursuing; a universal fixed-entrywise rule with dimension four is already excluded.

The current manuscript's 49 author-knowledge new orders and seventeen selected families remain unchanged. The formulas here are explicitly derived existence closure, not extra family counts or finite novelty claims. These replays do not launch a search campaign.

## The direct Yang product at odd orders

Let \(G,H\) be finite abelian groups of odd order greater than one.
A signed coordinate word \(X\) puts one signed unit vector of
\(\mathbb Z^4\) at each group element. Write \(a(g)\) for its axis
and call the word perfect if
\(\sum_g X(g)\cdot X(g+s)=0\) for each \(s\ne0\).
Suppose \(X\) on \(G\) and \(Y\) on \(H\) are both perfect. Apply
Yang's four-coordinate product directly, with the two inputs on the
two factors of \(G\times H\) and star acting on group elements by
negation. The product has the required scalar Gram. **At some site
its coefficient fails to be a signed unit vector.** This holds for
every choice of signs and every labelling of the four input axes.
[Yang's product as written by Đoković and Zhao, p. 2](https://arxiv.org/pdf/1002.2752#page=2)

To see where the entry condition fails, label the axes \(0,1,2,3\).
In the product every index pair \(i,j\) contributes one signed
monomial. For \(i=0\) both inputs are unstarred. For \(i>0\) the
second input is starred, and the first is starred precisely when
\(j\notin\{0,i\}\). Write \(b(h)\) for the axis of \(Y\).
At the site \((g,h)\) put \(a=a(g),\ a'=a(-g),\ c=b(-h)\).
If \(c=0\) exactly one monomial is active. If \(c\ne0\), the number is
\[
             {\bf1}_{a\in\{0,c\}}+{\bf1}_{a'\notin\{0,c\}} .
\]
Indeed the \(i=0\) term occurs if \(a=0\), the \(i=c\) term if
\(a=c\), and the remaining possible term uses \(a'\). A signed unit
has odd coordinate sum, so zero or two active monomials cannot
produce one, regardless of signs or cancellation.

The word \(Y\) occupies at least three axes. With at most two axes,
the number of axis changes under any translation is the size of the
symmetric difference of a set and its translate, which is even.
There would be an odd number of equal-axis terms at every lag,
contradicting perfection. Thus \(c\) takes at least two distinct
nonzero values. The two sets \(\{0,c\}\) for these values distinguish
all four axes by membership. Exactly one active monomial at *every*
site would therefore imply \(a(g)=a(-g)\) for every \(g\).

Fix a nonzero lag \(s\) in \(G\). Reflection \(g\mapsto-s-g\)
pairs the equal-axis terms at lag \(s\), except at the unique solution
of \(2g=-s\). At that site \(g+s=-g\), so its two axes agree as well.
The total number of equal-axis terms is odd, contradicting perfection
of \(X\). This proves the assertion for direct multiplication.
Constructions that translate output channels separately or use
additional blocks change the site count and require their own analysis.

### What happens if both inputs have four signs at each site?

Take the same four Yang forms on independent group variables, now
with dense sign words \(X=(x_0,\ldots,x_3)\) and \(Y=(y_0,\ldots,y_3)\).
If both are complementary, dividing every output by two gives the
total squared norm required of four dense output words. Can the
division actually give signs? For every fixed \(h\in H\), at least
one of the four coordinates at some \((g,h)\) fails this test,
provided \(G\) has odd order greater than one and \(X\) is
complementary. No correlation hypothesis on \(Y\) is needed.

Here complementary means \(\sum_g X(g)\cdot X(g+s)=0\) for
every \(s\ne0\). In each Yang form the four fixed monomial signs
have product \(-1\). A sum of four signs is \(2\) or \(-2\)
exactly when their product is \(-1\), so the product of the four
input monomials, before their fixed signs, must be \(+1\).
Fix \(h\). All factors coming from \(Y\) in each of these four
tests are now constants.
Put \(P(g)=\prod_{i=0}^3 x_i(g)\) and
\(d_i(g)=x_i(g)x_i(-g)\). In the scalar output the first-input
factor is \(P(g)\). In output \(k=1,2,3\) it is
\(P(g)\prod_{1\le i\le3,\ i\ne k}d_i(g)\), by the star placements
in the displayed source identity. If every test passes on this
slice, \(P\) is constant. Evaluating each of the other tests also
at \(g=0\) then gives \(d_i(g)d_j(g)=1\) for all
\(1\le i<j\le3\). Since \(\prod_i d_i(g)=P(g)P(-g)=1\),
all four \(d_i(g)\) agree. Thus \(X(-g)=\pm X(g)\) at every site.

The constant value of \(P\) makes the Hamming distance between
any two sign quadruples \(X(g),X(g')\) even, so their inner product
is \(0\) or \(\pm4\). At a nonzero lag \(s\), pair \(g\) with
\(-g-s\). The two associated inner products agree up to sign.
Each two-element orbit therefore contributes a multiple of eight.
The unique fixed point satisfies \(g+s=-g\) and contributes
\(\pm4\). The correlation at \(s\) is consequently \(4\bmod 8\),
contradicting complementarity. This argument concerns direct
division of these four forms. A change to a channel after the
product requires a separate flatness test.
[Yang's four product formulas, p. 2](https://arxiv.org/pdf/1002.2752#page=2)

## Exact replays

From the repository root, these commands use Python's standard library:

```sh
python3 -m theory.code.quaternion_bridge_exact --output /tmp/quaternion-bridge.json
python3 -m theory.code.existence_product_closure --limit 64 --output /tmp/existence-closure.json
```

The first command checks the palette and norm claims, full known-order H72/H120 controls, the literal 5-by-7 source product, and the finite dimension-four contradiction. The second checks the product-tree arithmetic through 64 inputs by three methods, rejects altered derivations and validates uniform-source specializations. Its generic checker is conditional on separately established input existence; the specialized leaves cite the retained source theorem. Neither is a Lean kernel check or a new matrix search.

The [theory records](../../certificates/scalar-lift/issue340-theory-20261129) retain independent mathematical review, source versions and hashes, the complete scope audit and replay outputs. Full external papers are linked at their primary sources rather than copied into the package.

## A periodic Yang product at the exact order

Let \(G,H\) be finite abelian groups of odd orders \(u,v\). Suppose
each carries a perfect signed coordinate word as defined above. In
each word, group the four axes into two pairs. Assume the sites occupied
by the first pair are invariant under reflection about some group
element. Translating the word makes this element zero. The two groups
may use different pairings. Under these hypotheses there is a real
Hadamard matrix of order \(4uv\). When \(u,v\) are odd this order
is four modulo eight, including when \(u,v\) have common factors.

Write \(T_0,\ldots,T_3\) for the coordinate functions on \(G\).
In the group ring let \(a=T_0+T_1,\ b=T_0-T_1,\ c=T_2+T_3,\
d=T_2-T_3\), and let \(E\) be the support of \(a,b\). The latter
are signs on \(E=-E\), and \(c,d\) are signs on its complement.
This change of variables is reversible by half-sums and
half-differences. For \(p^*(x)=p(-x)\) and group-ring convolution,
\[
 aa^*+bb^*+cc^*+dd^*=2u\,\delta_0 .
\]
On \(H\) use the same convention with \(f,g\) on \(F=-F\) and
\(h,e\) on the complement, so their four norms sum to \(2v\delta_0\).

In the following products a function on \(G\) and a function on
\(H\) give their outer product on \(G\times H\). Evaluate the four
Yang forms
\[
\begin{aligned}
 Q&=af^*+cg-b^*e+dh, & R&=bf^*+dg^*+a^*e-ch^*,\\
 S&=ag^*-cf-bh-d^*e, & T&=bg-df+ah^*+c^*e .
\end{aligned}
\]
For each output, its four terms occupy the four rectangles obtained
by choosing either \(E\) or its complement and either \(F\) or its
complement. Star preserves those supports. Each output entry is
therefore a single sign. The Lagrange identity for a commutative
ring with involution gives
\[
 QQ^*+RR^*+SS^*+TT^*=(2u\delta_0)\otimes(2v\delta_0)
                   =4uv\delta_{(0,0)} .
\]
The identity holds in \(\mathbb Z[G\times H]\) by polynomial
substitution, or by expanding the four norms. There is no
requirement that the correlations vanish for a linear ordering of
either group's elements. [Munemasa and Putri, Lemmas 3.1 and 3.2](https://arxiv.org/html/1705.05062#S3)

For a word \(p\) on \(G\times H\) use the matrix
\(A_p[i,j]=p(j-i)\). Put \(A=A_Q,B=A_R,C=A_S,D=A_T\) and let
\(J\) act by inversion on the indices. The matrices and their
transposes commute, \(JA_pJ=A_p^{\mathsf T}\), and the four matrix
Grams sum to \(4uvI\). These identities give the Goethals–Seidel array
\[
 \begin{pmatrix}
 A&BJ&CJ&DJ\\
 -BJ&A&-D^{\mathsf T}J&C^{\mathsf T}J\\
 -CJ&D^{\mathsf T}J&A&-B^{\mathsf T}J\\
 -DJ&-C^{\mathsf T}J&B^{\mathsf T}J&A
 \end{pmatrix}.
\]
Every diagonal block of its Gram is \(4uvI\). Off the diagonal the
terms cancel in pairs by commutativity and the inversion identity.
This gives the asserted order directly from the four sign functions.
The [earlier obstruction](#the-direct-yang-product-at-odd-orders)
concerns using one occupied coefficient per input site and requiring
the same kind of output.

### Why both support unions must be symmetric

For these four Yang forms, the reflection test is also necessary.
Let \(E,F\) be the two occupied support unions in the construction,
without assuming symmetry. Reduction modulo two ignores all signs.
At \((x,y)\) the parity of \(Q\) differs from one by
\[
 {\bf1}_E(x){\bf1}_{H\setminus F}(-y)
 +{\bf1}_E(-x){\bf1}_{H\setminus F}(y) \pmod2.
\]
This follows by inserting the support indicators in its four monomials.
Thus \(Q\) can consist of signs only if the rectangles
\(E\times -(H\setminus F)\) and \((-E)\times(H\setminus F)\) agree.
Projecting onto each group gives both symmetries. The projections are
nonempty since a perfect word at a nontrivial odd order uses at least
three axes. More quantitatively, the number of sites where \(Q\) is
even equals the size of the symmetric difference of the two rectangles.
This argument includes all possible cancellations among the signs.

The retained T127, T463 and T631 words all fail this test. We allowed
an independent invertible affine map on each of the four supports,
which even includes maps that may destroy the original correlation
identity. In each pairing, consider the pair containing stored axis
zero. A common affine change fixes its first support \(A\), so we
need only try \(sB+d\) for every nonzero \(s\) and every \(d\) on
the other support. Discard overlaps. At prime index \(p\), a proper
nonempty union \(U\) fixed by \(x\mapsto k-x\) must have
\(k=2\sum_{x\in U}x/|U|\pmod p\). This leaves one candidate reflection.

| Stored word | Disjoint placements of the partner, for axes 1, 2, 3 | Of these, reflection-invariant unions |
|---|---|---|
| T127 | 3, 3, 3 | 0, 0, 0 |
| T463 | 3, 4, 1 | 0, 0, 0 |
| T631 | 3, 3, 3 | 0, 0, 0 |

The counts use each distinct dilated support once before translation.
The [finite replay](../code/paired_yang_source_audit.py) reads each
literal source, verifies its periodic correlations, and checks all
six axis pairs. Run the module theory.code.paired_yang_source_audit
from the repository root. This excludes these specific source orbits
from the displayed multiplication. Other words of those lengths can
have different supports.

### Base sequences as inputs

A member \((A,B,C,D)\) of \(BS(k+1,k)\) yields such a source on
\(C_{2k+1}\). Put the signs of the long words \(A,B\) at sites
\(2j-k\) for \(0\le j\le k\), and those of \(C,D\) at
\(2j+1-k\) for \(0\le j<k\). These two sets partition the cycle
and both are invariant under negation. The original base-sequence
identity, evaluated at \(z^2\), gives the required group-ring norm
after reducing modulo \(z^{2k+1}-1\). The independent shifts of
the two pairs cancel in their norms. Taking half-sums and
half-differences recovers the corresponding signed coordinate word.

In particular \(BS(k+1,k)\) and \(BS(l+1,l)\) give
\(H(4(2k+1)(2l+1))\). Yang's aperiodic multiplication already
provides four binary complementary words of common length
\((2k+1)(2l+1)\) in this case. Applying the displayed array to their
cyclic reductions gives the same order. For two binary Golay lengths
\(k,l\), the inputs always exist. Given a Golay pair \((U,V)\) of
length \(k\), take \((U+z^k,U-z^k,V,V)\). Thus, for example,
\(k,l\) may independently range over all \(2^a10^b26^c\) with
nonnegative exponents. [Yang's theorem in Munemasa and Putri, Theorem 1.1](https://arxiv.org/pdf/1705.05062#page=1) ·
[Turyn's Golay multiplication](https://doi.org/10.1016/0097-3165(74)90056-9)

### A sufficient set of base-sequence indices of density zero

For an odd integer \(u\), let \(u_1\) be the product of its prime powers
with prime \(1\bmod4\), and put \(u_3=u/u_1\). Write \(P_1,P_3\) for
the two sets of integers with all prime factors in the indicated class,
including one in each. Throughout this section logarithms are natural.

Fix an integer \(K\ge1\), and set
\[
 B_K=\{u\text{ odd}:\min(u_1,u_3)\le K\}.
\]
If a reflection-paired perfect signed coordinate word on an abelian group
of order \(b\) exists for every \(b\in B_K\) above \(K\), then a Hadamard
matrix exists at every sufficiently large multiple of four. Base sequences
are one sufficient source of such words. In fact, any \(BS(a,b)\) with
\(a+b=u\) odd suffices. Put its first two words on the interval
\([0,a-1]\) of the cycle of size \(u\) and its last two on the complement.
Reflection \(x\mapsto a-1-x\) preserves both intervals. Translation
of the short or long words preserves their polynomial norms, and
reduction to the cycle preserves their sum. Half-sums and half-differences
give the signed coordinate word.

Indeed, given an odd \(u>K\), if both \(u_1,u_3>K\) apply the periodic
Yang construction once to these two source orders. Each belongs to
\(B_K\) since its opposite factor is one. If either factor is small,
then \(u\in B_K\). In that case applying the order-four Walsh matrix
at each position of the single coordinate word makes four complementary
sign words. The Goethals–Seidel array gives \(H(4u)\) in either case.
The small-factor case actually requires only \(H(4u)\) itself.
Doubling handles even indices with odd part above \(K\). The finitely
many smaller odd parts are covered at sufficiently high exponents by
the [dyadic existence theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex).

The number of possible input orders in \(B_K\) up to \(X\) is
\(O_K(X/\sqrt{\log X})\). To see this, put
\(A_i(x)=\#(P_i\cap[1,x])\). Mertens' theorem in progressions
modulo four gives
\[
 \sum_{a\in P_i,\ a\le x}\frac1a
 \le\prod_{p\equiv i\ (4),\ p\le x}(1-1/p)^{-1}\ll\sqrt{\log(2x)} .
\]
Expand \(\log a=\sum_{p^j\mid a}\log p\) for \(a\in P_i\). Chebyshev's
bound for the sum of \(\log p\) over prime powers up to \(x/d\) gives
\[
 \sum_{a\in P_i,\ a\le x}\log a
 \le\sum_{d\in P_i,\ d\le x}\ \sum_{p^j\le x/d}\log p
 \ll x\sqrt{\log(2x)} .
\]
Terms above \(\sqrt x\) have \(\log a\ge(\log x)/2\), so
\(A_i(x)\ll x/\sqrt{\log(2x)}\). Every element of \(B_K\) is one
of at most \(2K\) fixed dilations of these two sets.

The same factorization gives a density-one criterion. Suppose the
number \(E_i(x)\) of members of \(P_i\) through \(x\) lacking a
paired word is \(o(x/\sqrt{\log x})\) for each class. Then
\(H(4u)\) exists for all but \(o(X)\) odd \(u\le X\). For example,
count products \(ab\le X\) with \(a\) exceptional in \(P_1\) and
\(b\in P_3\). For \(b\le\sqrt X\), summing \(E_1(X/b)\) costs
\(o(X/\sqrt{\log X})\sum_{b\le\sqrt X,\ b\in P_3}1/b=o(X)\).
For \(b>\sqrt X\), now \(a\le\sqrt X\), and summing \(A_3(X/a)\)
costs at most \(O(X/\sqrt{\log X})\) times the reciprocal sum of
the exceptional \(a\le\sqrt X\). Partial summation gives
\(o(\sqrt{\log X})\) for this reciprocal sum. Interchange the two
classes for the other possible failure. If the exceptional inputs
are finite, the total is \(O(X/\sqrt{\log X})\) since only finitely
many dilations occur. Doubling gives the same respective bounds for
all indices \(u\le X\): sum the odd-index estimates at \(X/2^j\)
through \(2^j\le\sqrt X\), and bound the remaining tail by
\(O(\sqrt X)\). Neither hypothesis on paired words has been proved.

The scale \(X/\sqrt{\log X}\) is optimal in order of magnitude
for a uniform bound on the size of an input set whose pairwise products
must cover every sufficiently large odd index. For such a set \(B\)
of odd integers include one to allow single inputs, and write
\(F(s)=\sum_{b\in B}b^{-s}\) for \(s>1\). Counting unordered pairs
gives
\[
 F(s)^2+F(2s)\ \ge\ 2(1-2^{-s})\zeta(s)-O(1).
\]
Thus \(\liminf_{s\downarrow1}\sqrt{s-1}\,F(s)\ge1\).
If \(L=\limsup_{x\to\infty}B(x)\sqrt{\log x}/x\) is finite, the
partial summation formula \(F(s)=s\int_1^\infty B(x)x^{-s-1}\,dx\)
bounds the corresponding upper limit by \(L\sqrt\pi\). Indeed,
\(\int_1^\infty x^{-s}/\sqrt{\log x}\,dx=\sqrt{\pi/(s-1)}\).
Consequently \(L\ge1/\sqrt\pi\). This lower bound concerns the
two-factor covering argument. The general theory of thin multiplicative
bases goes back to Raikov. [Pach and Sándor, Theorems 2 and 3](https://arxiv.org/pdf/1602.06724#page=2)

### Removing primes from the Yang input set

The prime indices need less structure. For odd \(b>1\) let
\(\Omega(b)\) count prime factors with multiplicity. Let \(C\) contain
all odd composite integers whose prime factors lie in a single residue
class modulo four, together with all odd integers with \(\Omega(b)=2\)
or \(3\). There is no prime in \(C\). Any odd composite \(u\) either
lies in \(C\) or is the product of two members of \(C\). Indeed,
when both \(u_1,u_3\) are composite these two factors suffice. When
one is a prime and the other has at least three prime factors,
pair the isolated prime with one from the other class. This gives
a mixed semiprime and leaves a pure composite. The remaining cases
already belong to \(C\).

It follows that the following two inputs suffice for the Hadamard
conjecture: a paired word at every order in \(C\), and an ordinary
\(H(4p)\) at every prime \(p\equiv3\pmod4\). At odd composite
indices the factorization just proved uses at most one application
of Yang's construction. At even indices use doubling. If the index
is a prime \(p\equiv1\pmod4\), strong induction gives the real
Hadamard matrix at \(p-1=4((p-1)/4)\) needed for Miyamoto's theorem,
which gives \(H(4p)\). The induction starts with \(H(4)\).
A direct \(H(4u)\) also suffices at mixed indices with
\(\Omega(u)=3\), since these are never required as factors.
[Miyamoto's 1991 construction](https://doi.org/10.1016/0097-3165(91)90008-5)

The same formulation allows a fixed verified prefix through index \(K\),
even if the small paired words are unknown. Add the composite numbers
\(d v\) with odd \(d\le K\) and \(v\in C\) to \(C\). Require paired
words on the resulting set only above \(K\), and require ordinary
\(H(4p)\) only for \(p>K\) in the class three. Whenever one of the two
factors in the construction falls below or at the cutoff, the target
itself belongs to the enlarged set. The finite prefix supplies the
initial cases for Miyamoto's induction.

All these sets of possible paired orders have size
\(O_K(X/\sqrt{\log X})\) up to \(X\). The pure elements were counted
above. For fixed \(j\ge1\), the number of odd integers through \(X\)
with \(\Omega(u)=j\) is \(O_j(X(1+\log\log X)^{j-1}/\log X)\).
Indeed, for \(u>\sqrt X\) a largest prime factor exceeds or equals
\(X^{1/(2j)}\). Sum first over the product \(v\) of the other
\(j-1\) primes. Chebyshev's bound gives \(O_j(X/(v\log X))\)
choices for that largest prime. The sum of \(1/v\) is bounded by
\((\sum_{p\le X}1/p)^{j-1}\), as required. Finite dilations only
change the constant. The reusable words on this thin set of composites
and the plain Hadamard matrices at the remaining primes are both
unproved hypotheses.

### What the four output signs permit

The four signs at a site would have to have constant product across
sites for a fixed Walsh transform to recover one signed axis at every
site. The usual division by four maps precisely the eight signed
Walsh columns to signed units. Those columns have positive sign
product, and a fixed channel sign change can switch the required
product to negative. The same test governs the simpler regrouping
into two common complementary supports by half-sums. Indeed
\((Q+R)/2\) and \((S+T)/2\) agree in support exactly where
\(QR=ST\).

If \(u,v>1\), the displayed Yang forms have **both** possible sign
products. To see this, put
\[
 k(x)=\begin{cases}
     (ab)(x)(ab)(-x),&x\in E,\\
     (cd)(x)(cd)(-x),&x\notin E ,
     \end{cases}
\]
where products in this formula are entrywise. Multiplying the four
surviving terms at a site gives
\[
 Q(x,y)R(x,y)S(x,y)T(x,y)
 =\begin{cases}
   g(y)g(-y),&y\in F,\\
   h(y)h(-y)\,k(x),&y\notin F .
  \end{cases}
\]
The complement of \(F\) is nonempty. A perfect word on an odd
group of order greater than one requires at least three axes,
since with two axes their number of mismatches at each shift is
the even size of a symmetric difference and the match count is odd.
Also \(k(0)=1\), while \(k\equiv1\) would require each of the
four individual axis supports on \(G\) to be invariant under
negation. Indeed \(ab=T_0^2-T_1^2\) pointwise on \(E\), and
similarly on its complement. Under this invariance the matches at
any nonzero lag \(s\) pair off under \(x\mapsto-s-x\) except
for the unique midpoint \(2x=-s\), which is itself a match.
Again the count is odd. Taking a fixed \(y\notin F\) and varying
\(x\) therefore gives both signs in the displayed formula. Reusing
these outputs at the same power of two would require some further
operation.

### Finite checks

For \(k=2\) take the base quadruple
\((+++ ,++-,+-,+-)\). For \(l=3\) take
\((+++-,+--+,+++, +-+)\). As a separate periodic source use the
following word on \(C_{11}\), where the magnitude of each entry
specifies its coordinate axis and the sign gives its orientation.
\[
          (1,2,3,1,4,3,3,-4,-1,4,-1).
\]
Its first two axes occupy \(E=\{0,\pm1,\pm3\}\). At lags one
through five the scalar correlations from these axes are
\((-1,1,0,-1,-1)\), and the other two axes give their negatives.
This word has two pairs of different axes across reflection about
zero. The numbers of such pairs about the eleven possible centers
are \(2,3,5,5,3,4,5,4,4,3,5\). Thus no translation or group
automorphism gives the single split
of the base-sequence construction. [One-split characterization](quotient_lift.md)

We formed the four signs from the displayed formulas, computed every
periodic displacement, and checked every pair of full matrix rows
by counting disagreements. On \(C_5\times C_7\),
\(C_5\times C_{11}\), and \(C_{11}\times C_{11}\) the orders were
\(140,220,484\), respectively. The numbers of sites with positive
four-sign product were \(29/35,31/55,69/121\). The last product
uses the noncyclic translation group \(C_{11}^2\).

We also tested whether translating or reversing the four output
words independently would permit Walsh conversion in these three
examples. These operations preserve each individual group-ring norm.
Encode each word by the set of its negative sites. Fix the first
word by a common translation and reversal. For each of the other
three, list the negative sets of all its translates and reflected
translates. A constant sign product requires that the symmetric
difference of the first two sets equal that of the last two,
possibly after complementing one side. Exhaustive comparison gave
no match for any of the three products. The general parity argument
above concerns the unshifted outputs.

The [product generator](../code/paired_yang_product.py) accepts signed-axis
words on products of odd cyclic groups or classical base sequences. It checks
the input supports and correlations, constructs the four output channels, and
can return the full matrix as packed sign rows. Run the three controls and the
[regression tests](../tests/test_paired_yang_product.py) from the repository root.

~~~sh
python3 -m theory.code.paired_yang_product
./scripts/run_tests.sh theory/tests/test_paired_yang_product.py
~~~

### Replacing one dense channel

Let \(A,B,C\) be three of the four output words, after independently
translating or reversing them on the product group \(K\). Put
\(D'=ABC\) pointwise. The four words now have positive product at
every site. They are complementary exactly when \(D'\) has the
same periodic autocorrelation as the omitted channel \(D\), since
the three individual autocorrelations are unchanged. This condition
is called homometry. It admits a direct counting test. At lag \(s\),
write \(r=A(x)A(x+s)\) and define \(t,u\) in the same way for
\(B,C\). A site's contribution to the total correlation is
\(r+t+u+rtu\), equal to \(4\) when all three signs are positive,
\(-4\) when all are negative, and zero otherwise. Thus at each
nonzero lag the number of sites of the first kind must equal the
number of the second.

There is a separate test for reusing a successful repair. Walsh
inversion of the positive-product columns gives one signed axis at
every site. The three ways to group the four axes into two pairs
are the two level sets of \(AB\), of \(AC\), and of \(BC\).
For example, in the order-four Walsh matrix the product of two
different row entries is a nonconstant character on its four column
labels. Multiplying the whole column by a sign leaves this product
unchanged. Hence the grouping belonging to \(A,B\) has reflection
center \(c\) exactly when
\[
 A(c+x)A(c-x)=B(c+x)B(c-x)\qquad(x\in K).
\]
Independent translations allow the original words to use different
centers. Reversing a word changes the sign of its center and leaves
its list of possible profiles unchanged, since the displayed profile
is even in \(x\). Two retained words must therefore share a centered
profile before any relative placement can give a reusable source.
For prescribed placements equality at a common center is necessary
and sufficient for the pairing. Homometry still has to hold at that
same placement.

We fixed the first retained word by a common translation and
reversal and tried every distinct translated or reversed placement
of the other two. All four omissions were tested. At each placement
the code compared squared sign sums and the integer autocorrelation
at one representative of every pair of nonzero opposite shifts.

| Group | Relative placements per omission | Homometric replacements | Pairs of channels sharing a centered profile |
|---|---:|---:|---|
| \(C_5\times C_7\) | 4,900 | 0 | \(S,T\), at one pair of centers |
| \(C_5\times C_{11}\) | 12,100 | 0 | None |
| \(C_{11}\times C_{11}\) | 58,564 | 0 | None |
| \(C_5\times C_3\) | 900 | 9 | All six pairs |

For the last line, use the length-five source above and the
length-three source from \((++,+-,+,+)\). Eight of the nine
repairs return a reflection-paired signed-axis word. In each of
these eight cases the replacement is a signed translate or reversal
of the omitted word. For one of them keep \(R(x)\), take
\(S((1,1)-x)\) and \(T((1,0)-x)\), and multiply them pointwise.
Their product is \(Q(x+(2,2))\). Walsh inversion gives a word
whose axes \(1,4\) occupy a reflection-invariant set about
\((0,1)\). This is a reusable source on \(C_5\times C_3\).
Pairing it with any admissible source of odd order \(v\) gives
\(H(60v)\), including \(v=2k+1\) for every binary Golay length
\(k\). With the length-three source again the full \(H(180)\)
has 16,110 pairs of distinct rows, all verified orthogonal.
This example demonstrates three successive factors. It establishes
no closure rule for arbitrary inputs.

The ninth replacement has the same autocorrelation as \(T\) while
lying outside its orbit under sign change, translation and reversal.
It is \(Q(x)R((2,1)-x)S((0,1)-x)\). None of its three Walsh axis
pairings has a reflection center. The two tests therefore distinguish
a homometric replacement from a reusable source.

~~~sh
python3 -m theory.code.paired_yang_product --repairs
~~~

## A sharp bound for products with independently chosen blocks

Write \(P\) for the sixteen unit quaternions with coordinates
\((\pm1,\pm1,\pm1,\pm1)/2\). Precisely these units give a real sign
block \(2L(u)\) under left multiplication. Let \(a,b>1\) be odd.
For each \(j\le b\) choose a quaternion matrix \(A^{(j)}\) of order
\(a\) with unit entries and row Gram \(aI\). For each \(k\le a\) choose
\(B^{(k)}\) of order \(b\) with unit entries and row Gram \(bI\). Form

\[
       U_{(i,j),(k,l)}=A^{(j)}_{ik} B^{(k)}_{jl}.
\]

Then \(UU^*=U^*U=abI\), but **at least \(ab\) entries of \(U\) lie
outside \(P\)**. All \(a+b\) input matrices can be chosen separately.
An arbitrary unit quaternion inserted between the factors at each
\((j,k)\) can be absorbed into column \(k\) of \(A^{(j)}\). The input
entries may be arbitrary points on the quaternion unit sphere.

For the row Gram, sum over \(l\) first. The inner sum from \(B^{(k)}\)
is zero for \(j\ne j'\) and equals the real scalar \(b\) otherwise.
The remaining sum is \(b(A^{(j)}A^{(j)*})_{ii'}\). All the matrices
are square over the quaternions, so the scaled right inverse is also
a left inverse. In particular the columns of each \(A^{(j)}\) are
orthogonal, as the counting argument will require.

Let \(Q_{24}=Q_8\cup P\) be the group of Hurwitz units. Reduction of
the Hurwitz integers modulo their two-sided prime above two gives
\(\mathbb F_4\). On units it maps onto the three-element group
\(\mathbb F_4^\times\), with kernel \(Q_8\), and quaternion conjugation
becomes squaring. To see this directly, the ideal generated by \(1+i\)
is two-sided because conjugation by \(1+i\) fixes \(i\) and sends
\(j,k\) to \(k,-j\), preserving the Hurwitz integers. Multiplication
by \(1+i\) scales lengths by \(\sqrt2\), so the ideal has index four.
The quotient kills \(2=(1+i)(1-i)\) and sends \(i\) and its unit
conjugates \(j,k\) to one. The remaining generator
\(w=(1+i+j+k)/2\) satisfies \(w^2-w+1=0\), irreducible over
\(\mathbb F_2\), and \(\bar w=1-w\) maps to \(w^2\) in the quotient.
Call the image the colour of a Hurwitz unit.
Two orthogonal columns of odd length with entries in \(Q_{24}\) cannot
both have constant colour. In fact, if one column has constant colour,
the sum of the colours of the other column, possibly conjugated and
multiplied by a nonzero scalar, must be zero. In \(\mathbb F_4\) the
three nonzero elements sum to zero and any two are linearly independent
over \(\mathbb F_2\). Their multiplicities in an odd zero sum are
therefore all odd. The second column uses all three colours. The same
argument applies to orthogonal rows. Independently multiplying columns
on the right, or rows on the left, by unit quaternions preserves their
orthogonality.

Fix \(j,k\) and abbreviate the column and row in the formula for \(U\)
by \(u_i,v_l\). Put \(m=\min(a,b)\). If fewer than \(m\) of the products
\(u_iv_l\) lie outside \(P\), the edges with \(u_iv_l\in P\) connect the
\(a+b\) vertices of the complete bipartite graph. Indeed a cut having
vertices from just one side of the bipartition in one part crosses at
least \(m\) edges. If each part of the cut contains vertices from both
sides, every vertex on the larger side of the bipartition has at least
one edge across the cut. Pick a vertex \(l_0\) and put \(c=v_{l_0}\).
Along a retained edge \(u_iv_l\in Q_{24}\), the conditions
\(u_ic\in Q_{24}\) and \(c^{-1}v_l\in Q_{24}\) are equivalent.
Following paths from \(l_0\) puts the entire rescaled column and row
in \(Q_{24}\). Changing between two admissible choices of \(c\) only
translates each set of colours within \(\mathbb F_4^\times\).

Call a pair \((j,k)\) clean if all its \(ab\) products lie in \(P\).
In a clean pair at least one of the rescaled column and row has
constant colour. Otherwise their two colour sets, each of size at
least two, have a product containing one in the group of order three.
That product would give a \(Q_8\) entry. Let \(J\) count the indices
\(j\) at which a clean pair has a constant-colour column, and \(K\)
count the indices \(k\) at which a clean pair has a constant-colour
row. For each such \(j\) there is only one such column, by column
orthogonality. Similarly there is only one such row for each counted
\(k\). There are consequently at most \(J+K\) clean pairs.

In a counted \(j\), every other \(k\) contributes at least \(m\)
products outside \(P\). Indeed, fewer than \(m\) would put its column
and row into \(Q_{24}\) by the connected-graph argument. Its column
is orthogonal to the constant-colour column, so it has all three
colours. Each of its \(b\) partners then gives at least one \(Q_8\)
entry, a contradiction. Likewise each counted \(k\) has at least
\(b-1\) pairs with at least \(m\) products outside \(P\). Starting
with one product outside \(P\) per pair, subtracting one for each
clean pair and counting the excess with multiplicity at most two
gives the lower bound

\[
  ab-(J+K)+\frac{m-1}{2}\big((a-1)J+(b-1)K\big)\ \ge\ ab .
\]

Odd Williamson inputs attain the bound whenever both lengths admit
ordinary Williamson sequences. Normalize each quaternion word by left
multiplication so its origin is \(1\). By Williamson's product theorem
its other entries all belong to one nonidentity \(Q_8\) coset. If the
two words use different cosets, apply the quaternion automorphism
\(i\mapsto i,\ j\mapsto k,\ k\mapsto-j\) to one word. It interchanges
the two half-unit cosets. In the group-developed product a nonidentity
displacement in one factor now has colour \(\omega\), and nonidentity
displacements in both have colour \(\omega^2\). A \(Q_8\) block occurs
precisely when both displacements vanish, once per row and once per column.
Arbitrary \(Q_8\) factors at the interfaces preserve this count.
The theorem concerns the sign blocks obtained from the displayed
product. [Williamson's odd-order product theorem, as stated by Bright](https://cs.uwaterloo.ca/~cbright/reports/williamson-product-theorem.pdf)

A small control uses \(h=(-1+i+j+k)/2\). The cyclic word \((1,h,h)\)
has squared norm three and zero autocorrelation at either nonzero
shift since \(1+h+\bar h=0\). The following replay inserts the
twists \(i^{kj}\), verifies both full quaternion Grams and counts
the nine failed blocks.

~~~sh
python3 - <<'PY'
from theory.code.quaternion_bridge_exact import hamilton, qconj

one, h = (2, 0, 0, 0), (-1, 1, 1, 1)   # twice each quaternion
powers = [one, (0, 2, 0, 0), (-2, 0, 0, 0), (0, -2, 0, 0)]
sites = [(i, j) for i in range(3) for j in range(3)]

def multiply(x, y):
    product = hamilton(x, y)
    assert all(t % 2 == 0 for t in product)
    return tuple(t // 2 for t in product)

u = [[multiply(multiply(one if i == k else h, powers[k*j % 4]),
               one if j == l else h) for k, l in sites] for i, j in sites]
adjoint = [[qconj(x) for x in column] for column in zip(*u)]
for matrix in (u, adjoint):
    for i, row in enumerate(matrix):
        for j, other in enumerate(matrix):
            terms = [hamilton(x, qconj(y)) for x, y in zip(row, other)]
            assert tuple(map(sum, zip(*terms))) == (36 * int(i == j), 0, 0, 0)
    assert [sum(any(abs(c) != 1 for c in x) for x in row)
            for row in matrix] == [1] * 9
print("both order-nine Grams verified, nine non-sign blocks")
PY
~~~
