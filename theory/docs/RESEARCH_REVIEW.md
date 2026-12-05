# Research review and recovery guide

30 November 2026. The completed construction and counting results remain in
the [theory manuscript](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) and the
[constructive ledger](../../search/docs/RESULTS_SCOPE.md). The subsequent
general-existence experiments produced useful criteria and counterexamples,
but no new order or theorem covering all sufficiently large orders.

## What the existing tower already supplies

The [scalar-transfer construction](../../search/docs/HADAMARD_SCALAR_TRANSFER.md)
gives a direct route `BH(2m,4) -> H(4m)`. For a complete source `K=A+iB`,
the integer matrices `X=A+B` and `Y=A-B` are signs, and
`[[X,Y],[Y,-X]]` has exact Gram `4m I`. The compatible scalar frame is
already implemented in `src/hadamard/dense_lift.py`; no new frame or
completion theorem is required. Admitted sixth- and twelfth-root sources
of order `m` provide another existing route to `H(4m)`. These direct
outputs need not contain a Hall set, so the Hall restriction below is
optional for the existence goal.

The missing result is a complete source family at every sufficiently
large required parameter. The finite source inventory and the stated
Spence families do not establish one. The verified `T631` design gives
outputs with an order factor `631`; that fixed-design route alone
cannot cover every large order. Larger towers also carry their actual
dimension multipliers. The source order, its used palette and the final
order must all match the target before searching for a frame.
Requiring `BH(2m,4)` at every sufficiently large `m` would prove an
asymptotic version of the
[complex Hadamard conjecture](https://arxiv.org/html/2610.28394v1#S1).
This is a sufficient source target, not a consequence of restriction alone.
The same block lift applied to `2m-r` orthogonal quaternary source rows gives
`4m-2r` orthogonal real rows. For `r<=3`, the classical completion theorem
for at most seven missing real rows gives a real sign row; see
[Verheiden's dissertation](https://thesis.caltech.edu/2899/).
Every such row decodes to a quaternary row orthogonal to the source.
Appending its two real companion rows and repeating completes the source
within the quaternary alphabet. A residual-coordinate algorithm needs at
most `16+4+1=21` normalized candidate checks when three source rows are
missing, after exact linear algebra. Thus `2m-3` supplied quaternary rows
already suffice for `BH(2m,4)` and `H(4m)` when `m>=2`. Likewise, `m-1`
orthogonal rows of length `m` over the sixteen Hurwitz half-units complete
within that alphabet. These are stopping rules, not weaker existence
conjectures: deletion gives the converse in each case.

There is a stronger attributed endgame at odd `m`, with `2m>=6`.
[Kevin Fathi's October 2026 working paper](https://doi.org/10.5281/zenodo.23846437),
Theorem 7.4, proves that a supplied quaternary partial frame
with four missing rows completes exactly when the column counts of
imaginary entries have mixed parity. We checked its rational residual,
unimodular enlargement and rank-eight lattice argument in the primary
source. An exact finisher tests at most 64 normalized next rows, then uses
the three-row endgame. This theorem supplies no such partial frame
uniformly. Its binary-frame and modular-lift results also cover the phase
skeletons independently derived during our audit; no novelty is claimed
for those overlapping results.

The two-column source game has an exact limitation. At width `n=2m`
with odd `m`, dephasing gives a binary phase matrix `B` with
`BB^T=I+J` over `F_2`. An even-row frame with `rank B=r-2` admits no
next quaternary row. A legal nonmonomial two-column move requires equal
projective squared-phase signatures. We independently replayed Fathi's
published `10 by 14` frame: it has the obstructed rank and fourteen
distinct signatures. Thus neither row addition nor any nonmonomial
two-column unitary is available, even with arbitrary free phase gauges.
Odd horizontal repetitions give frozen `10 by 14t` frames for every
odd `t`: columns from different original classes cannot mix, and copies
within one class permit only an effective phase change.
The same source gives a literal seven-column repair. Its exact row Gram
is unchanged, its parity becomes mixed, and the residual finisher
constructs `BH(14,4)` and `H(28)`. These are known-order controls. They
exclude a universal strategy restricted to pair moves and row additions;
larger column operations or a stronger maintained invariant are needed.

Increasing the alphabet does not remove this requirement for complete
uniform substitutions. [Egan–Ó Catháin, Corollary 2.7 and Proposition 2.5](https://arxiv.org/html/2610.28394v1#S2.SS2)
show that a complete morphism to real signs requires a power-of-two
source alphabet; for level `2^a`, its block size is divisible by
`2^(a-1)`. For any odd `m>1`, a nontrivial smaller-source transfer
to `H(4m)` has block degree two. Indeed, its block frame is itself real
Hadamard, so its degree is two or divisible by four. In the latter case
the source order is odd, whereas a nontrivial Butson matrix over a
power-of-two alphabet has even order. Degree two leaves only the
quaternary source `BH(2m,4)`; a real source of order `2m` is impossible.
A degree-one map starts with the original real-order problem, and a
source of order one requires a block frame that already is `H(4m)`.
These conclusions apply to complete uniform morphisms,
including compositions of such morphisms. Restricted source palettes
remain a separate option.

For prime targets `4p`, the existing transfer audit narrows the uniform
smaller-block routes to quaternary sources of order `2p`, or admitted
sixth/twelfth-root sources of order `p`. If `p=11 mod12`, a determinant
norm obstruction excludes the latter two fields. Thus `BH(2p,4)` is the
remaining source target within that precise scalar-block framework;
this is not a restriction on arbitrary Hadamard constructions. The two
retained controls `BH(14,4) -> H(28)` and admitted
`BH(7,6) -> BH(14,4) -> H(28)` were replayed with both integer Grams.
They verify reuse of the construction and add no new order.

There is a direct source family already present in our work. The
[Turyn–Spence quadruples](../../search/docs/SPENCE_SCALAR_FAMILIES.md)
of component order `(q+1)q^r/2` give
`BH((q+1)q^r,4)`, hence `H(2(q+1)q^r)`, for every prime power
`q=1 mod4` and `r>=0`. These are classical orders, obtained without
the optional T631 multiplier. The retained source product has component
order `2uv`, rather than `uv`; ordinary tensoring of `BH(2a,4)` and
`BH(2b,4)` similarly gives `BH(4ab,4)`, hence `H(8ab)`. Neither rule
establishes the desired product at order `4ab`.

A broader source construction is
[Szöllősi's Theorem 4](https://arxiv.org/html/2603.09572v1#S2).
Take four real sign circulants `A,B,C,D` of order `m`, with only `A,B`
required symmetric, and with total row Gram `4m I`. For reversal `R`, set

    X = (A+B)/2 + i(A-B)/2,
    Y = (C+DR)/2 + i(C-DR)/2.

Then `[[X,Y],[Y*,-X*]]` is `BH(2m,4)` and feeds the existing transfer.
This admits more inputs than pairwise amicable quadruples; `Y` need not
be circulant. An independent integer replay of the paper's literal
order-47 example checked both full Grams of `BH(94,4)` and `H(188)`.
Five of the six original real matrix pairs fail amicability. This is a
verified enlargement of the input class, with no new real order claimed.
The real order also follows from the Goethals–Seidel array; this recipe
supplies the smaller quaternary input for further transfers.

The retained quaternion representation also admits a useful source test
for [Rutledge's half-unit quaternion setting](https://doi.org/10.1090/S0002-9939-1952-0051211-9).
Let `TT*=mI`, where `T` has order `m` and entries among the 24 Hurwitz
units. Let `c_ij` label its cosets modulo `Q8` by `Z/3Z`.
Row and column gauges put every entry among the sixteen half-units
exactly when `c_ij+r_i+s_j != 0 mod3` for all entries. Then
`(1+i) rho(T)` after gauging is `BH(2m,4)` and gives `H(4m)`.
The half-unit map is already implemented in
`theory/code/quaternion_bridge_exact.py`. This criterion does not supply
`T` or guarantee the gauges. In particular, it does not evade the
retained obstruction for raw products of two odd quaternion sources.
Rutledge's square-free normal form uses general Hurwitz-integral row
and column operations. Those operations need not preserve the alphabet;
the theorem assumes a completed source and does not construct one.

The checked primary quaternion constructions supply Turyn lengths
`m=(q+1)/2` for prime powers `q=1 mod4`, products and finite seeds.
Together with the retained square-order sources, this declared grammar
still misses primes `p=11 mod12` beyond its finite seeds: `2p-1=21 mod24`
is divisible by three but cannot be a power of three. This is a gap in
those constructions, not a nonexistence claim for Q24 sources. The
published order-35 Q24 sequence was replayed with both full quaternion
Grams; it uses all three cosets and supplies no real endpoint here.

There is also an early symmetry test. A prime-length Q24-perfect sequence
constant on `d` multiplicative cosets must satisfy `p<=(d+1)^2`, by its
augmentation norm. At `p=599`, the sharper integer-norm condition excludes
every multiplicative subgroup of size greater than two. Thus index 299
is the first not excluded in this particular cyclic model. Neither the
inequality nor that survivor establishes a source, and the test does not
apply to arbitrary Hadamard constructions.

The global half-unit source problem does have a uniform local solution.
For odd `m`, choose an integer quaternion `q` of squared norm `m`, put
`h=(1+i+j+k)/2`, `a=qh`, and `e=J_m/m`. Then
`T=q(I-e)+ae` has both quaternion Grams `mI` and the required half-odd
entry coset at the prime two. At every odd prime, the integral frame `qI` supplies
the local solution. These need not be one globally integral matrix:
the off-diagonal entries of the displayed rational `T` have squared norm `1/m`,
so it is not globally integral when `m>1`. The checked representation
theorems do not yet give a uniform application to this growing-rank
problem in the prescribed standard entry lattice. Full proofs, primary-source scopes and exact
controls are retained in `recovery/hurwitz-supply-20261130/`; no new
Hadamard order or global source theorem follows.

The tower cannot flatten this particular rational `T` by a fixed
entrywise quaternion representation and frame. Its diagonal squared
norm is `m-1+1/m`, whereas its off-diagonal squared norm is `1/m`.
A block `rho(t)Z`, with `ZZ^T=cI` and a star representation of the
quaternions, has Gram `c|t|^2 I`. Dense sign blocks of one size therefore
require constant input norm. Separate orthogonal block-row and block-column
gauges preserve this restriction. Mixing different source indices or
constructing another complete weighted design remains outside this test.

A supplied starting frame is now available at every sufficiently large
critical quaternary width `n=2m`, with odd `m`. Halupczok's ternary-prime
theorem gives three comparable primes `p_i=1 mod4` with sum `n-3`.
Concatenating selected rows of the symmetric Paley sources
`C_(p_i+1)+iI` gives `r=n/3-O(n^theta)` orthogonal quaternary rows,
for any fixed `2/3<theta<1`. Unequal source sizes give its binary phase
matrix row rank `r-1`. These actual rows install in the canonical
characteristic lattice using at most `r Omega_Z[i](m)` odd-prime
neighbor steps, giving characteristic minimum at least `r`.
No endpoint is assumed. The transported global integral
lattice can still be nonstandard; this is the remaining distinction
from a full quaternary source. After at least three unit lines are
installed, a ramified neighbor with all odd local components fixed
has no unit lines.

Uniform sampling of compatible gluing choices is inefficient even
after this installation. At `n=2p`, with inert prime `p=3 mod4`, a
supplied `r`-row prefix with rank `r<p` modulo `p` leaves at most
`2r` forced unit rays.
The probability that a uniformly selected compatible maximal isotropic
subspace gives a standard lattice is at most
`4^(n-1)/((n-2r)(p^(n-2r-1)+1))`. This includes the forced rays;
it does not estimate all Hadamard constructions. The exact
`398 by 1198` control, built from Paley source orders `398,398,402`,
gives a bound below `2.06e-396` for that sampler. It supplies 796 real
rows at width 2396, not a square matrix. Further growth requires
structured odd-prime selection or replacement, with a proved gain.

Allowing row and column operations to mix different source indices does
not by itself solve the conversion problem. For every raw Fourier tensor
`F3^tensor d`, `d>=2`, the Gaussian image has rank `d+2` over `F9` at
the prime three. Gaussian-dyadic two-sided operations preserve this rank.
A fourth-moment bound for the ternary code of any real Hadamard matrix
excludes a flat endpoint in that class. This is an infinite obstruction
for these particular raw sources; the orders themselves already have
Hadamard constructions. A rational Gaussian conversion would have to use
a denominator divisible by three. The proof, sharper order-36 control
and independent rank replays are retained in
`recovery/nonlocal-gaussian-20261130/`.

The [quaternary conference template](https://github.com/vatskishan03/Hadamard/blob/d885022/complex-hadamard/CONFERENCE.md)
provides a different conditional source: for prime `q=1 mod4`, a
quaternary conference matrix of order `(q+3)/2` gives `BH(2(q+2),4)`.
It accepts non-Hermitian conferences, but does not construct its required
conference input. Its output is a Butson matrix, so this statement alone
is not a recurrence within the conference class.

The elementary prime-power source families still leave an unbounded gap.
For every prime `p=59 mod60`, none of `p-2, 2p-1, 4p-1` is a prime
power. The first two are divisible by 3, congruent to 1 modulo 4 and
2 modulo 5: a prime power would be an even power of 3, which has residue
1 or 4 modulo 5. The third is divisible by 5 and congruent to 3 modulo 8,
which no power of 5 can be. Dirichlet's theorem gives infinitely many
such primes. This excludes the conference template's finite-field
parameter and the two Paley negaperiodic-pair source series at those
targets; the latter series are described by
[Balonin–Đoković](https://arxiv.org/abs/1508.00640).
It does not exclude other inputs to our tower. In particular,
`p=599` remains a source target. A uniform supply of the broader sources,
or a different product with the required order, is still needed.

### A recursion that keeps quaternary sources

The [explicit completion in §19 of the construction notes](https://github.com/vatskishan03/Hadamard/blob/d885022/NOTES.md)
proves `BH((q-1)/2,4) -> BH(2q,4)` for prime powers `q=1 mod4`,
without requiring a symmetric input. We independently checked the block
proof and replayed `q=5,13,17` with full integer row and column Grams.
All three inputs were nonsymmetric; the order-six input was also nonreal.
The four intermediate real sign blocks were not pairwise amicable, so
this conclusion must not be strengthened to Williamson-type existence.

Write `Q(m)` for `BH(2m,4)` existence. The recursion gives
`Q((p-1)/4) -> Q(p)` for every prime `p=1 mod4`. Together with the
known `Q(1)` and doubling, two additional statements would suffice for
all indices:

1. `Q(a), Q(b) -> Q(ab)` for odd factors, including repeated primes.
2. `Q(p)` for every prime `p=3 mod4`.

Strong induction then uses doubling at even indices, the product at odd
composites, and the appropriate prime rule. Both numbered statements
remain unproved. A product with extra input structure also needs that
structure after each recursive step; arbitrary Butson existence does
not supply it. A theorem only for large primes needs the smaller prime
sources too, since their powers and multiples are unbounded.

The tempting complementary recursion
`Q((p+1)/4) -> Q(p)` for `p=3 mod4` remains unproved. Its smaller
input is already available from Paley data at `p`: writing `p=4m-1`,
the folded Paley core gives `BH(2m,4)`. Thus a proof of this recursion
would supply the missing prime branch outright; the smaller source
is not the outstanding input. For its normalized Paley core `D0`,
every other normalized core `D` of that order is `D0 U`, where
`U=(D0*D+J)/(2m)` is unitary and fixes the all-ones vector. These norm
identities give no larger-order root-entry construction.

The old two-dense-block format cannot be repaired merely by changing
signs. Put `r=(p-1)/2`, odd and at least three. No two real sign
matrices `X,Y` of order `r`, and no real or complex residual block `Z`,
can satisfy `XX^T+YY^T+ZZ*=pI`. Each residual row would have norm one;
its off-diagonal Gram entries would be even integers of modulus at most
one, hence zero. Then `[X Y]` would contain three orthogonal binary
rows of length `2r=2 mod4`, impossible. A successful replacement must
redistribute supports or change the dense real block format. This is
a format obstruction, not an obstruction to the desired Hadamard order.
Independent integer controls checked the Paley source at
`p=7,11,19,167`; none constructs the target `BH(2p,4)`.

### What the product inputs still lack

There is a classical product with no order inflation:
[Zhang, Theorem 5](https://ajc.maths.uq.edu.au/pdf/7/ocr-ajc-v7-p65.pdf)
combines two *nice* Williamson-type quadruples of orders `a,b` into one
of order `ab`. Here nice requires `AB^T+CD^T=0` in addition to the usual
identities. This is substantial extra data. Put `X=(A+B)/2` and
`V=(C+D)/2`; then `(X+iV)(X+iV)*=nI`. For odd `n`, its Gaussian-integer
determinant forces `n` to be a sum of two integer squares. This product
class excludes the prime parameters `p=3 mod4` needed above. All 45
nontrivial literal Williamson and near-Williamson inputs retained here
fail the nice identity under every component sign and permutation.

The [composition note](../proofs/quaternion_composition.md#why-the-quaternionic-product-needs-care)
already records a stronger source obstruction that must also be applied
to repair proposals: cyclic binary quaternion-perfect quadruples do not
exist at lengths `35,47,53,59`, even without symmetry. Thus the clean
WT5-by-WT7 product cannot be repaired back into that cyclic class by any
number of changes. Near-Williamson matrix sources `(AR,B,C,D)` escape
this restriction because the first block is generally not circulant.
These finite exclusions refute an unrestricted all-input closure rule;
they do not disprove eventual existence within the cyclic source class.

For the weaker scalar norm, the [defect-span test](../proofs/quaternion_composition.md#a-scalar-norm-test-before-searching-raw-products)
checks raw products before a sign search. The left defect of one source
and the right defect of the other must have orthogonal coefficient
spans. All 18 genuinely asymmetric retained cyclic near-Williamson
fixtures have both spans of rank three; their raw products fail this
test even after a constant middle quaternion rotation. All 19 recorded
noncirculant matrix lifts retain their exact verified Grams. They give
a broader weighted product whose sign palette and reusable output type
still need proof. The same note excludes the direct divided two-square
product of odd-order quaternary pairs by an independent parity argument.

The proposed near-Williamson repair confined to the axes was tested on
the clean WT5-by-WT7 control. Separating even and odd parts shows that
any sole asymmetric row can be asymmetric on at most one axis. All eight
channel/axis choices, with every binary origin column allowed, were infeasible in
both independent CP-SAT and Z3 models. All models completed; no UNSAT
proof log is claimed. This rejects axis-only repair for that source,
not near-Williamson matrices at order 35. Changing entries away from
the axes or using a broader matrix repair remains necessary there.

The [frame obstruction](../proofs/quaternion_composition.md#separate-frames-and-four-coordinate-block-gauges)
also excludes arbitrary separate real orthogonal changes inside two
odd quaternion-perfect factors. For fixed perfect `Q24` sources, even
arbitrary orthogonal gauges on each four-coordinate row and column
block cannot flatten their tensor. The proof reduces the continuous
gauges to a finite group, then to an impossible three-color condition.
With only one perfect factor, the remaining separate-factor palette
requires a disjoint ternary scalar source, as in the existing T design.
These results do not exclude mixing distinct source indices, other
source classes, or a construction valid above a sufficiently large threshold.

Mixing distinct indices does recover a valid classical construction:
a supplied full `OD(4t;t,t,t,t)` and a supplied amicable sign quadruple
of order `b` give H(4tb) by Cooper–Wallis substitution. Its coupled-frame
realization uses a partial transpose of the quaternion coordinates,
leaving the inner matrices untouched; inner symmetry is unnecessary.
The literal H36 and H60 controls were independently reproduced entry
by entry with both full Grams. Keeping their four coefficient colors
for a second substitution fails a congruence modulo 16 for two
nontrivial odd circulant inputs. It therefore does not give the needed
reusable product. At a prime parameter `tb=p`, one input must already
provide either the prime amicable source or a design furnishing H(4p).

The classical semi-Williamson product does preserve a weaker source:
four amicable ternary matrices with exactly two occupied coefficients
at each position. Its output is W(4N,2N), with zeros. An exact frame
test now characterizes when a constant orthogonal change of those
four coefficients gives H4N: the palette must omit one of the three
support matchings `{01,23}`, `{02,13}`, `{03,12}`. A genuine order-nine
product uses all three and fails the test. Its support-only quaternion
row/column gauge test was also exhausted, with no solution among
6,561 normalized row-phase assignments. The
[proof and attribution](../proofs/quaternion_composition.md#semi-williamson-products-and-their-entry-frames)
keep the positive transfer, these frame limits and the remaining
possibility of nonlocal support mixing separate. No additional matrix
or all-large existence theorem follows from these checks.

The next completion test exposed an arithmetic restriction worth using
from the start. For any supplied half-weight `W(4N,2N)`, `N` odd,
a sign endpoint `H=WR` has `NR` integral. Any right mixer all of whose
coefficients have power-of-two denominators therefore reduces to integer
H2 pairing.
For odd quaternion sources, complementary columns cannot cross source
indices; the F4 source norm forbids identical matching columns. Even
two-sided signed permutations fail the necessary support test on the
literal W36 and W60 products. Nonintegral right mixing with the actual
odd denominator is a different option. The
[arithmetic completion criterion](../proofs/quaternion_composition.md#arithmetic-for-nonlocal-completion)
combines two linear congruences with an exact short-frame condition;
it does not assume that such a frame exists.

For the W36 control, code lifting produced 288 verified seven-input
sign columns with denominator three, up to global sign. A stronger
source-specific theorem
then showed why these cannot form a full endpoint: at most 18 mutually
orthogonal sign columns can have denominator dividing three. The output
code splits into three length-twelve blocks whose full-sign words are
exactly signed Hadamard basis vectors. A support argument gives the
18-column bound, and an explicit partial frame attains it. Hence every
full H36 endpoint for this source needs denominator nine in at least
18 mixing columns. All block codes and the partial frame were
independently replayed exactly. This shows which denominator a completion
must allow; it supplies no new real order or uniform existence theorem.

Allowing the full denominator does not itself reduce the search.
At `D=N`, the congruence coset is exactly
`(W^T 1)/2 + W^T Z^(4N)`, with minimum vectors `W^T h/2` for all
`2^(4N)` sign vectors `h`. Their inner products scale by `N/2`.
Thus full-frame search, uniform minimum-vector sampling and Gram-defect
optimization are the original Hadamard problem in rotated coordinates.
Proper divisors impose genuine source-dependent modular restrictions;
the full denominator removes them. Further progress requires a source
theorem or a structured frame construction beyond this equivalence.

There is now a source-specific conditional branch with a fixed border.
For every fiber size `k>=1`, four squares of `4k+3` give feasible
quotient sums on `C4`: one constant row and three rows with a single
entry reduced by two. The same explicit H12 corner and corrected
16-coordinate quotient frames work at every `k`. All changes of the
four means annihilate the balanced frames; the corner therefore
remains sign after pull-back. This removes the separate frame-entry
problem for this profile family.

The initial frame obtained from the doubled smaller Paley source was
not compatible even at `k=1`: all 1296 balanced rows fail its corner
test. Two legal closed-quartet switches correct that frame and produce
the known H28 without a supplied target. Direct fiber generation and
correlation-signature joins then reproduce known H44 and H60 at
`k=2,3`, with both full Grams checked. The two joins use 144 and 8748
pair records rather than iterating 2048 and 14348907 quadruples.

The [fixed-border theorem](../proofs/quotient_lift.md)
still requires actual binary core functions with the prescribed full
correlations, not just their quotient sums. Arithmetic feasibility and
the small controls do not prove that lift. A uniform lift would cover
`H(16k+12)`; the full goal also requires the other admissible orders.

The detailed argument now has its own flat proof file,
[the binary quotient lift](../proofs/quotient_lift.md). Four-point Fourier
decomposition gives two integer channels and one Gaussian-integer
channel, with an exact sixteen-state local alphabet. Solving their
norm equations independently does not establish a binary lift. The
minimum number of exceptional fibers is three; fixing them leaves
inhomogeneous ternary/quaternary equations with shared supports.
The ordinary T-system shortcut imposes an additional skew-sum condition
and misses every `k=5 mod8`, including `k=149` for order 2396. A supplied
V4 core transfers only with an aggregate cross-correlation identity;
the 48 tested mode/inversion conversions of the published k41 core fail.
Neither finding excludes the general C4 lift.

The next control, `k=4`, is also positive. Individual periodic
correlation classes reduce 165112971264 ordered quadruples to 12036
weighted class-pair comparisons, yielding 17031168 lifts and a verified
known H76. Refining that same join gives 1198080 lifts with the minimum
three exceptional fibers. These counts exhaust only the displayed
profile on `C4 x C4`. They do not prove an eventual supply theorem,
equivalence-class counts, or new Hadamard orders.

The first omitted congruence class is now tested at `k=5`, with
`t=(1,-1,-1,1)`. Its exact join counts 30147830000 ordered lifts,
including 179290000 with three exceptions, and reconstructs known H92.
The extracted positive-channel source has a nonzero homogeneous defect
cancelled by the retained linear term. Thus the ordinary-T restriction
really would lose valid sources. Independent fixed-sum fibers have the
correct mean correlation, but exact fourth moments give source energy
`64k^2+32k|A[2]|+O(k)`. The new source gap is 64, so this law does not
give the small expected energy required by that probabilistic bound.
The proof note records both the scale transfer and the remaining need
for a coupled source construction.

The next reduction solves one binary fiber from the other fifteen.
For an odd prime cyclic fiber group, the outside-kernel equations
either have full rank, giving one rational candidate, or leave at most
`(k-1)/2` free sign coordinates. An explicit quadratic-character choice
reduces recovery to a cyclic difference equation at every odd prime.
The sign test and the within-kernel correlations remain required.
The same rank argument bounds independent fixed-sum sampling success
by `O(sqrt(k) 2^(-k))` at prime cyclic length; an all-group bound is
`min(1,4/sqrt(k))`. These bounds concern that independent law, not a
sampler using reconstruction. No uniform source completion follows.

At exactly three exceptional fibers, the repeated-fiber Paley template
forces its held-out fiber to equal the fourth one. The shifted choice
then fails a spectral positivity test at large prime parameters. A
complementary Paley first row avoids this failure and leaves explicit
three-row norms, with a complete source verified at k5. Classical
ternary and Legendre C-pairs supply the real channels separately;
shared supports, exceptional phases and the complex channel still
need a simultaneous construction. The bounded coupled-pair pilot
does not supply one. These calculations are recorded beside the
decoder in the same flat proof note, without changing the manuscript.

Allowing more exceptional fibers gives a complete reusable control.
With row zero unrestricted, the same k5 profile has 159600 ordered
sources with special rows 1 and 2 inversion-symmetric; one has mixed
counts `(2,3,5,5)`. The existing border supports a uniform conditional
fold to `BH(8k+6,4)` whenever two special rows are inversion-symmetric.
The literal k5 source reconstructs H92 and BH46, with independent
checks of both real and complex Grams. The three fixed-Paley-row-zero
symmetry cases were empty. Thus the minimum-three and fixed-row
restrictions are optional, and lost this positive control.

A separate complete QLP bridge also produces quaternary sources.
At the target length `4k+2`, the two cited primary constructions
require respectively `8k+5` prime power, or `2k+1` prime together
with `4k+1` prime power. Their source-level algebra is recorded with
explicit amicability and norm inputs on one common group. Both
primary parameter gates fail at every `k=5 mod9`; this excludes
those gates, not QLPs or Hadamard matrices there. The k5 bordered
source supplies BH46 without either gate. Both source recipes require
actual complete inputs. They do not supply a uniform large-order
construction.

A dated primary-source recheck also found no omitted classical
quaternary prime initializer. The
[skew-Hadamard construction of Fallon–Iverson](https://arxiv.org/html/2312.09975v1#S4)
reaches complex order `2p`, but for `p>3` has a cross-ratio
outside the fourth roots, so monomial gauges cannot give the required
`BH(2p,4)`. The
[September 2026 near-Williamson constructions](https://arxiv.org/html/2605.08661v2)
use the already retained amicable/reversal source class and leave uniform odd
source supply conjectural. The recovery note records the exact formulas
and references, without asserting a current first unresolved order.

A concrete candidate game uses four balanced flips: swap opposite
signs at `x,y=x+2s` in the designated nonsymmetric row, and flip the
pair `s,-s` in a different, symmetric row. The selector has summed
autocorrelation `4 delta_0`, so its quadratic correction cancels away
from zero. Moves always exist when the designated row has both signs
off the origin. For odd `n>=5`, fix all origin entries and the number
`k` of negative off-origin entries in that row, with `0<k<n-1`.
The remaining candidate graph is connected, with quadratic routing
length to any supplied candidate. This is a reachability
theorem; it does not supply a candidate of zero Gram defect.
All 54,144 eligible single moves on the supplied length-35 control
failed the exact finisher test. A separate 30-second optimization
retained only the known near-Williamson literal, with 50 changed mixed
entries and lower bound zero. It established neither a smaller repair
nor optimality. No longer search was launched.

### A real construction target with a wider border

The [paper explaining the twelve orders below 2000](https://hexagonmath.org/pdf/2611.00637v1),
§§4.3 and 5.6, gives another target that does not require a quaternary
endpoint. Put `p=4m+3` and take an abelian group `N` of order `m`.
A width-12 core lives on `C2 x C2 x N`. Its four-point Fourier transform
has four channels `b[f,theta]` for each of the four block rows `f`.
At every position, the four channel entries must be either a single
`+2` or `-2` with three zeros, or four signs with product `-1`.
The exact group-ring equations are

    sum_f b[f,0] b[f,0]* = p delta_0,
    sum_f b[f,theta] b[f,theta]* = p delta_0 - 4 J_N  (theta != 0).

Here star reverses the group coordinate. These equations and the palette
specify the binary core; the border is a subsequent completion. They
give the core of the paper's second Hadamard matrix of order 668.
The paper's mixed-fibre
count does not prove that the supports and signs exist for every `m`:
the example obtains them by finite matching. Ordinary T-matrices also
do not supply these inhomogeneous channel equations automatically.
Thus this is an alternative source problem for the real existence goal,
not an additional quaternary assumption or a completed uniform family.

A finite-field pilot supplies three of these channels for field orders
`m=7 mod12`, using the three cubic classes in the additive group of the
field. The last channel requires signs `v_j` on those classes satisfying

    sum_j v_j v_j* + (v+v*)/2 = (m-1) delta_0,  v=sum_j v_j.

Reduction modulo four forces each `v_j` to be symmetric. More generally,
the same conclusion holds for any inversion-stable shared partition
carrying the required skew channel triple. The last equation is
equivalent to a smaller symmetric Williamson-type quadruple with a
prescribed signed sum and support partition. These are ordinary
circulants when `m` is prime; existence of an arbitrary `H(4m)` does not
supply it. Complete bounded checks of the fixed cubic supports give
respectively `1,0,0,0` signings at `m=7,19,31,43`. The first gives a known
`H(124)` with both full Grams checked. The other results exclude those
support patterns, not Hadamard matrices at the corresponding orders.
They provide no proof of eventual completion at larger parameters.

A subsequent matrix audit removed the circulant hypothesis and then
relaxed the demand that both core Grams be prescribed. One prescribed
Gram, together with a finite border entry test, suffices. For the printed
border frame, however, the test forces the original right-hand projector
up to column signs and permutations. Thus this relaxation does not
enlarge the completed class for that frame. Cutting four complete row
layers from any product `F tensor H(4m)` also fails: the required rational
Gram eigenvalues contradict integrality, with a parity argument excluding
the two small exceptions. This concerns that row selection, not all
interleaved selections or all uses of a complete source.

The [classical Craigen–Seberry–Zhang construction](https://documents.uow.edu.au/~jennie/WEBPDF/168_1992.pdf)
supplies a weighing matrix `U` of order `N=4ab` and weight `k=N/2` from
`H(4a), H(4b)`. The full family of Hadamard completions agreeing with its
nonzero entries has the exact description

    H=RU,  RR^T=2I,  diag(R)=1,  |RU|<=1 entrywise.

The norm and bound force sign entries. The diagonal condition gives
`H_i dot U_i=k`, which forces agreement at all `k` prescribed entries
of each row. A uniform completion theorem for these supplied matrices
would give the desired product. Its box condition remains unproved.

The earlier choice `R=I+J`, with `J^T=-J` and `J^2=-I`, is more
restrictive: it requires `H-U` itself to be a weighing matrix. An exact
order-eight CSZ example has a Hadamard completion outside that family;
its complementary and mixed Gram errors cancel. The example also has a
completion inside the stronger family, so it does not disprove that
family's existence for its input. Both models returned `UNKNOWN` after
25 seconds on the same canonical order-36 input. Neither run establishes
completion or infeasibility. A separate proof excludes arbitrary real
mixing confined to one source factor when both odd parameters exceed
one; a repair within this approach must mix the two source indices.
No product theorem or new Hadamard order follows from these audits.

The additive alternatives also need further source compatibility.
The actual Craigen/Livinskyi amalgamation retains `2r+1` anticommuting
coefficient units. Every product-preserving representation with the
correct central minus sign has dimension divisible by `2^r`. Thus a
degree-two scalar replacement cannot remove the growing multiplier
from that same source when `r>=2`. A different assembly remains possible.
The primary-source and actual-coefficient proofs are retained in
`recovery/additive-source-20261201/`.

Wilson's theorem supplies pairwise-balanced designs with block sizes
`3,4,5` at every sufficiently large parameter, but no verified rule
assembles the available `H(12), H(16), H(20)` into `H(4v)` from such a
design. The checked incidence constructions give sparse rectangular
frames. Likewise, concatenating complementary sequences needs vanishing
cross-correlations between the inputs; their individual norm identities
do not supply a reusable additive closure.

### An integral process starting at every odd parameter

There is an alternative to supplying a complete Butson source first.
For every odd `n`, a primitive four-square tuple `sum a_i^2=n` exists:
[Jacobi's formula](https://doi.org/10.1017/S144678870002440X) and square-divisor
Möbius inversion give the positive count
`r4_primitive(n)=8n product_(p|n)(1+1/p)`.
In `Z[z]/(z^n-1)`, start with `P_i=2a_i delta_0`. Then

    sum_i P_i P_i* = 4n delta_0.

The corresponding integer Goethals–Seidel array has order `4n` and
Gram `4n I`; its entries are initially weighted, with zeros. Cyclic
channel shifts, signs and permutations preserve this identity. Mixing
the four channels by `H4/2` also preserves it, and is integral exactly
when their coefficient sum is even at every position. These are legal
exact moves, with no fractional rounding or Gram-error tolerance.

The potential `Q=sum_(i,j) P_i(j)^4-4n` is nonnegative. Reaching zero
forces every one of the `4n` coefficients to be a sign, producing
`H(4n)`. Primitive initialization removes a genuine trap: a common odd
divisor cannot be removed by these moves. Permanently transporting one
pairing also cannot finish for `n>2`; it merely permutes the amplitudes
of the paired half-sums and half-differences. Regrouping or more general
legal shifts must be allowed.

Exact coin controls reach the known orders `H(12), H(20), H(28)`.
The latter two need neutral or uphill moves: their finishing cascades
are `48,48,48,12,0` and `36,48,48,36,0`, respectively. At `n=11`, a
longer path reaches `Q=12`. Its entire 55-state component with `Q<=36`
contains no flat state, as checked by replaying every legal neighborhood.
Thus any coin-only finish from that checkpoint must first reach `Q>=48`.
A height-48 continuation stopped at 5,000 states with 862 states still
queued; it supplies no stronger barrier.

Allowing atomic repairs gives another endgame. After aligning a type-A
`Q=12` source so that `P(0)=2 eta e_0`, choose an origin correction
`v=(-eta,+/-1,+/-1,+/-1)` and put `X=P+v delta_0`. Then `X` is binary.
Flipping `X_r(tau)=sigma` at a nonorigin position produces an exact
complementary quadruple if and only if, for every nonzero lag `s`,

    sum_i v_i(P_i(s)+P_i(-s))
        = 2 sigma (X_r(tau+s)+X_r(tau-s)).

Two five-coefficient repairs pass this criterion at `n=11`; both full
Grams of each resulting `H(44)` were independently checked. A separate
clean weighted source at `n=15` needs two nonorigin flips in the tested
origin-patch domain and gives an independently verified `H(60)`. These
are single atomic repairs: their intermediate patched arrays are not
orthogonal. They are known-order controls, not new Hadamard orders or a
uniform finishing theorem. The repaired quadruples also fail the extra
quaternion identities needed by the proposed reusable source product.

The [finite block-repair lemma](../proofs/finite_block_repair.md) removes
continuous optimization from one narrower endgame. With only the origin
left gauge applied and every boundary frame fixed, each right block has
at most 65,536 exact candidates; this drops to 1,152 if every prime
divisor of odd `n` exceeds 31. This decides that restricted model in
quadratic arithmetic work. The complete menu for the retained `n=11`
source and origin reflection has no successful entry. Nonidentity left
gauges on the other blocks require a separate argument.

Primitive initialization does not settle orbit selection. Channel sums
remain in a finite signed-Walsh orbit; different primitive seeds can have
different such orbits. The supplied length-13 Williamson endpoint is
inaccessible from the primitive seed `(3,2,0,0)` by this invariant. This
does not exclude every flat endpoint from that seed. A winning rule
must establish reachability, rather than assume all primitive starts
have the same orbit.

A winning rule for every sufficiently large odd `n` would suffice for
the full eventual-existence goal. Doubling handles all their multiples
by powers of two. For the finitely many smaller odd parts,
[Seberry Wallis's Theorem 11](https://documents.uow.edu.au/~jennie/WEB/WEBSUNDRY/51_On_the_existence_of_Hadamard_matrices.pdf)
supplies a starting Hadamard order after a finite power-of-two increase;
one common threshold then covers the remaining large orders. This
conditional reduction is proved; reachability of flat states remains
unproved.

## The probability target

For an explicitly defined sampler producing a full sign matrix `A_n`, the
target is

    P(A_n A_n^T = n I) >= 1 - epsilon(n),
    epsilon(n) -> 0 as n -> infinity through multiples of four.

The bound must hold for every sufficiently large admissible order, rather
than a selected subsequence. It would imply Hadamard existence at every
sufficiently large order. Repeating a sampler at a fixed order only helps
after its positive probability of success has been established. No such
uniform full-matrix success bound has been proved here.

Without a time bound, this probability target is equivalent to existence
at every sufficiently large admissible order. Indeed, if one Hadamard
matrix exists at order `n`, a uniform sign matrix hits one with probability
at least `2^(-n^2)`. Trying `n*2^(n^2)` independent matrices and checking
their exact Grams makes failure at most `exp(-n)`. This observation gives
no existence proof. A useful randomized proof must establish a positive
success probability without assuming an unknown matrix; an efficient
construction must also bound its cost.

For a binary core `G` of size `v=4m-1` with all margins `2m-1`, put

    E = ||G G^T - (m I + (m-1) J)||_F^2.

The retained design-gap criterion gives `E=0` or
`E >= Delta_m = 4(sqrt(m+1)-1)^2`. Thus an actual sampling law with
`E[E]=o(m)` would give success probability tending to one. The gap grows
linearly, but the ordinary sampling bounds obtained so far are cubic.
The gap and its provenance are preserved in
`theory/proofs/rigidity_recurrence.md` in the recovery commit below.

Two independent tools remain in the active tree:

- [Exact threshold and repair](../proofs/signed_gram_threshold.md): for a
  full sign matrix of order `n`, the nonzero Gram energy is at least
  `8(n-1)`, and equality admits an exact one-entry repair. A sampler with
  expected Gram energy `o(n)` would therefore succeed after this repair
  with probability tending to one. No sampler achieving that estimate is
  supplied by the threshold theorem. This expectation bound is sufficient,
  not necessary; directly bounding the failure probability is another route.
- [Fourth-moment reduction](../proofs/signed_birkhoff_moments.md): after
  random relabeling of a full regular core,
  `E[E] = v^2(v-1)^2 (p4-p4*)`. Consequently the sufficient small-energy
  target requires `p4-p4*=o(m^-3)`. Consistent local moments do not by
  themselves define a joint law on the full matrix.

Randomizing the existing source/product recipes also cannot supply this
theorem. Their set of covered orders is unchanged by random choices within
the same recipes. The manuscript proves density zero for its explicitly
stated completed-matrix product grammar; that result is not an upper bound
on all Hadamard orders or on other construction rules.

## First direct test of the probability target

Consider an actual sampler defined at every order: choose a uniform
`(2m-1)`-subset `S` of the cyclic group of order `v=4m-1`, and use its
translates as a binary core. Its margins are exact. Put
`A_t=|S intersect (S+t)|`. A Hadamard output requires `A_t=m-1` for
every nonzero shift.

The first equation requires exactly `m` runs of ones in the cyclic word.
Counting positive compositions of the one-runs and zero-runs gives

    P(A_1=m-1) = (4m-1)/m * binom(2m-2,m-1) * binom(2m-1,m-1)
                           / binom(4m-1,2m-1)
                ~ sqrt(2/(pi*m)).

Thus this unconditioned sampler has success probability tending to zero.
We also tried imposing the first equation from the start. Sample independent
uniform positive compositions of `2m-1` and `2m` into `m` parts, alternate
their one-runs and zero-runs, and rotate uniformly. This samples exactly the
conditional law without rejection.

Let `U,V` count singleton one-runs and zero-runs. Counting pairs within
one-runs and across singleton zero-runs gives `A_2=U+V-1`. The independent
singleton counts have laws

    P(U=u) = binom(m,u) binom(m-2,u-1) / binom(2m-2,m-1),
    P(V=j) = binom(m,j) binom(m-1,j)   / binom(2m-1,m-1).

Hence full success requires `U+V=m`. The largest atom of `V` is at
`floor(m/2)`. Writing `B=binom(m,floor(m/2))`, the elementary bounds
`B^2 <= 4^m/(m+1)` and `binom(2m,m) >= 4^m/(2 sqrt(m))` give

    P(full success | A_1=m-1) <= max_j P(V=j) <= 2/sqrt(m) -> 0.

An exact enumeration of all labeled subsets at `m=2,3,4` checked the
composition laws and both Gram equations; it is a finite check of the
displayed argument, not its asymptotic justification. The proof rules out
these two sampling laws. It does not rule out a deliberately biased law,
a repair algorithm, or noncirculant matrices. Further conditioning needs
its own nonemptiness and efficiency proof.

The one-entry finisher does not enlarge their success events: with
`d_t=A_t-(m-1)`, cyclicity gives `E=v sum d_t^2` and `d_t=d_{-t}`;
the fixed margins give `sum d_t=0`. Since `v` is odd, `E` is a multiple
of `4v`. The bordered sign matrix has Gram energy `16E`, already above
the one-entry threshold whenever it is nonzero.

## Why an abelian core cannot cover all large orders

There is a stronger arithmetic obstruction than the small probabilities
above. Suppose a core is developed by translating one subset `D` in a
finite group of order `v=4m-1`, and that this group has a quotient of order
three. A Hadamard core would require `|D|=2m-1` and exactly `m-1`
representations of every nonidentity group element as a difference of two
elements of `D`.

Let `a,b,c` count the elements of `D` in the three quotient classes.
For a primitive cube root `omega`, the difference equations give

    |a+b*omega+c*omega^2|^2 = m,
    m = x^2-x*y+y^2,  where x=a-c and y=b-c.

This follows by applying the quotient character to
`D D^(-1) = m*identity + (m-1)*sum(group elements)`.
Modulo five, the norm form vanishes only when both `x,y` vanish.
Consequently any positive value of this form has an even five-adic
valuation: divide out a factor of 25 and repeat.

For every `m=150t+55`, `t>=0`, we have `3 | (4m-1)` and the five-adic
valuation of `m` is one. Every abelian group of that order has a quotient
of order three, so none can develop the desired core. This excludes an
infinite progression of odd parameters for **every** sampler confined
to such cores, regardless of conditioning or running time.

This obstruction concerns the core symmetry. For example, Paley II gives
`H(220)`, with `m=55`. More generally, put `q=109^(10j+1)` and
`m=(q+1)/2`. Paley II gives `H(4m)` for every `j>=0`, while
`q=109 mod 300` puts every such `m` in the excluded progression. The
`q=109` matrix was reconstructed and both full integer Gram identities
were checked independently. No new order or priority claim is made.

The character-norm identity is classical; see
[Turyn, *Character sums and difference sets*, pp. 319 and 323](https://msp.org/pjm/1965/15-1/pjm-v15-n1-p32-s.pdf).
The Paley construction is also stated in the
[2026 construction survey](https://arxiv.org/abs/2610.27175).
An all-large-order sampler therefore needs a construction space that
escapes this abelian development restriction.

## What the checked design theorems leave open

The required binary core is a symmetric design with parameters
`2-(4m-1,2m-1,m-1)`. Its block count is forced to equal its number of
points, rather than being a free large parameter.
[Keevash's design theorem](https://arxiv.org/abs/2411.18291), and the
[iterative absorption theorem](https://arxiv.org/abs/1706.01800), fix the
block template before taking the number of points sufficiently large.
Our blocks have roughly half the points. The more general
[Kuperberg–Lovett–Peled theorem, Theorem 2.4](https://arxiv.org/abs/1302.4295)
requires at least a constant times `(dim V)^6 log^6(2 dim V)` selected
blocks. For pair-incidence constraints on these subsets,
`dim V=binom(v,2)`, whereas we need only `v` blocks. These sufficient
theorems do not reach our parameters.

For sequential sampling of unrestricted orthogonal rows, let `q_r` be
the conditional probability of reaching a prefix with no next row,
under the sampler's actual distribution at stage `r`. Full success is
`product(1-q_r)`, so `sum q_r=o(1)` would suffice. Estimates only for
early rows, or under a different uniform-prefix distribution, do not
establish this bound. No such continuation estimate through the final
rows has been proved. This is the remaining full-matrix question;
additional early-row certificates are not being retained as a campaign.

Row replacement does escape some maximal prefixes. For
`R tensor 1_3`, deleting one row permits nine orthogonal replacements
from the ternary simplex. With suitable symbol offsets, three compatible
exchanges give `12 -> 20 -> 28 -> 36` rows, starting from any supplied
`H12`; every intermediate prefix is maximal. This also tensors to known
orders. It supplies a test case for repeated moves, rather than arbitrary
order coverage. The larger field-based simplex construction gives the
classical [Scarpis orders `q(q+1)`](https://arxiv.org/abs/1601.00635),
which do not settle the required prime orders `4p`.

Two constraints survive as useful checks on a future construction.
For an odd replication factor `m`, replacing `k` original rows by `q`
orthogonal rows gives `q<=k*m^2`, by projecting onto the released
block-constant space and applying Bessel's inequality. Full completion
requires `k>=r/(m+1)`; the bound is sharp on a known-order family requiring
`n/12` original rows to change. A bounded number of changes in total is
therefore insufficient; bounded changes at each step remain possible.

At width `4p`, retain three canonical rows of `H4 tensor 1_p`.
The `4p-3` new rows have odd block-sum amplitudes `t_i` satisfying
`sum t_i^2=p^2`. Orienting two rows to positive amplitudes gives the
additional bound `|t_i|+|t_j|<=p-1`: their dot product in each `p`-block
is at least `|t_i|+|t_j|-p`. For every odd `p>7`, these constraints force
any profile with at most three rows having `|t_i|>1` to be
`(p-2,1,...,1)`. To check this, pad the three largest magnitudes to
`a>=b>=c>=1`; then `a^2+b^2+c^2=(p-2)^2+2`. The alternative
`a<=(p-1)/2` is too small. On the remaining interval, the convex bound
`a^2+2(p-1-a)^2` reaches the required value only at `a=p-2`, `b=c=1`.
This is exactly the classical [Hall-set case](https://arxiv.org/html/math/0507515v4#S3.SS5).
The exact remaining object can be stated with one Gram equation. Put
`s=p-1` and `D=I4 tensor J_s`. A binary square matrix `C` of order `4s`
with `CC^T=(s+1)I+(s-1)J-D` suffices. Its dual column groups and the
required Hall block margins follow automatically: the integer symmetric
matrix `D'=(s+1)I+(s-1)J-C^T C` satisfies `D'^2=sD'`, diagonal one and
row sums `s`; hence each entry is zero or one, and `D'` is four disjoint
all-one blocks after a permutation. The resulting four-group quotient
is `(s/2)J4-P` for a permutation matrix `P`. A uniform binary filling
of this exact group-divisible design has not been supplied.

For `9` not dividing `p`, the binary requirement can be replaced by
the existence of a **square integer** factor `XX^T=G`, where
`G=pI+(s-1)J-D`. Put `c=X^T 1` and `k=2s-1`. The identity
`G^-1=(I+D)/p-(s-1)J/k^2` gives `k^2 | p(s-1)c_j^2`, hence `k|c_j`.
Then `epsilon=c/k` is integral, has squared norm `4s`, and satisfies
`X epsilon=k1`. Since `det X` is odd, reduction modulo two makes every
entry of `epsilon` odd; its norm forces all entries to be signs.
Signing the columns of `X` therefore gives row sum equal to squared
row norm, and `sum x(x-1)=0` forces binary entries. This covers every
prime parameter; it is an equivalence, not an existence theorem.

The relaxed integer Gram equation has a factor over every ring of
prime-adic integers, and hence modulo every positive integer. These
are congruences for integer factors without binary entry constraints.
They do not supply a global integer factor in the standard lattice.
The checked [local-to-global representation theorem](https://arxiv.org/abs/math/0604232)
requires positive codimension and further hypotheses; our square
factor has codimension zero. The distinction already occurs in
[Goldhaber's incidence-equation work](https://doi.org/10.4153/CJM-1960-011-9).

Leaving three rows unfilled does not make the primitive version of this
representation argument applicable. For an `(N-3)`-by-`N` integer
matrix with Gram `NI`, reduction at any odd prime dividing `N` has a
totally isotropic row span of dimension at most `N/2`. When `N>6` this
cannot be a locally primitive embedding of rank `N-3`. Requiring all
entries odd also makes the reduction modulo two have rank one.
[Einsiedler--Lindenstrauss--Mohammadi--Wieser, Theorem 1.3](https://mathweb.ucsd.edu/~ammohammadi/Adelic-Effective.pdf)
requires local primitivity; its constants also depend on the ambient
dimension. Thus its codimension-three conclusion cannot be applied
to these partial Hadamard rows. This is a failed theorem hypothesis,
not a nonexistence statement about the rows or their completion.

Uniform arithmetic sampling does not close the gap either. For prime
`p>3`, put `v=4s` and `h=v/2-2`. The exact Gram lattice has
`N=2 product_(i=1)^(h-1)(p^i+1)` embedded odd unimodular overlattices.
Only at most `2^(v^2)/v!` can be standard, since every standard choice
gives a binary Gram factor after orientation. Thus uniform sampling of
these embedded lattices has full success at most
`2^(v^2)/(v! N) = exp(-(1/8+o(1))v^2 log p)`, tending to zero.
This counts complete global candidates, not partial-obstruction tests;
it does not exclude a deliberately biased construction.

Two proposed fillings have now been excluded. For a deleted Paley core
`B` with `BB^T=pI-J-uu^T`, both sign blocks `I+B` and `I-B` are singular
and have operator norm at most `1+sqrt(p)`. Independent signed
permutations and transposes preserve these facts. A null direction of a
diagonal Hall block requires the other three blocks to supply squared
norm `4p`, which is impossible when `3(1+sqrt(p))^2<4p`, in particular
for `p>=43`. This excludes that palette of blocks, rather than every
use of Paley data. Independently permuting arbitrary legal blocks also
fails: even with all within-group Grams solved, a balanced hypergeometric
atom bounds full success by `2 sqrt(2/s)`, tending to zero. Correlated
alignments using genuinely different blocks remain possible but
unconstructed. These checks add no new order or all-large theorem.

## Why three Paley inputs do not yet give an additive construction

Specializing [Halupczok's Theorem 1.1](https://numdam.org/item/10.5802/jtnb.839.pdf#page=3)
shows that every sufficiently large `S=1 mod4` is a sum of three distinct
primes `p_i=3 mod4`, each within `S^theta` of `S/3`, for any fixed
`2/3<theta<1`. Thus comparable Paley inputs are available. This arithmetic
statement supplies no operation producing `H(S-1)` from them.

The proposed assembly retained all three input matrices at one common
corner, with disjoint interiors covering the remaining rows and columns.
That format cannot retain three distinct input orders. More generally,
write the source orders as `b+a_i`, where `b` is their common corner
size, and allow `t` extra rows and columns. If `a_i` is strictly largest,
the complementary-block Gram identities force `|a_j-a_l|<=t`.
With no extra rows or columns, the other two sizes must therefore agree.
This uses no Paley structure and remains true for real off-diagonal blocks.
Increasing the common corner alone does not remove the obstruction.

Allowing altered source blocks gives a quantitative requirement. Write
`A_i=H_i+Delta_i`, where the supplied Hadamard orders satisfy
`h_1>h_2>h_3`, and retain the same corner and padding layout. Then
`rank(Delta_1)+rank(Delta_2)>=h_2-h_3-t`. A sharper version counts the
negative Gram-error directions in source 1 and the positive directions
in source 2. In particular, if both sources keep their interior row
Grams unchanged, their gap must satisfy `h_2-h_3<=t+2b`. Even changing
every interior diagonal entry of a Paley source leaves only two error
directions of each sign when `b=2`. Thus a large entry change can still
be insufficient; at least one interior Gram must change when that bound
fails. The proof and exact alteration controls are retained separately
in `recovery/altered-paley-20261130/`.

For a shared `H2` corner, imposing the additional condition that every
off-diagonal block preserve both border subspaces also fails at every
target order `4 mod8`. Its integral two-by-two moment would need a squared
row norm congruent to `24 mod32`, which is impossible. This second
obstruction requires that extra invariant-subspace condition.

Repeated sizes are possible: an explicit rearrangement of ordinary
doubling retains sources of orders `4,h,h`, and was replayed exactly.
They do not close the gap. Covering all targets with repeated Paley
parameters would require an unproved restricted equation `S=2p+q`, as
well as a matrix assembly. The proof, primary-source audit and bounded
controls are in `recovery/three-paley-20261130/` on the local safety branch
below. No general gluing theorem or new Hadamard order was obtained.

A rectangular sign alteration can meet the retained rank, inertia and
error-magnitude requirements. In a supplied `H_h`, flipping a core
rectangle gives Gram-error eigenvalues `+/-2 sqrt(lambda(h-lambda))`,
where `lambda` ranges over the rectangle's row Gram. Matrix Chernoff
bounds supply `s` directions of each sign, each of magnitude at least
`g`, using sublinear row and column regions when
`s log(s+1)=o(h)` and `g=o(h)`. Applied to the comparable Paley triples,
this prepares source blocks for every sufficiently large `N=4 mod8`;
the preparation fails with probability `O(N^(-1/4))` at each target. By itself it
does not construct orthogonal off-diagonal sign blocks. The precise preparation
corollary, remaining Gram equations and exact controls are retained in
`recovery/additive-source-20261201/`. The checked doubled-order
completion is ordinary doubling and adds no Hadamard order.

The linear border equations can now be solved jointly in signs. Four
integral flows fill the off-diagonal rectangles whenever their core sign
classes satisfy `max(s,t)<=(R-2r_max)/4`; this holds eventually for the
sublinear preparation. Alternating four-entry and six-entry switches
connect the entire fixed-margin sign fiber. Integral moment centering
also makes both eight-dimensional quotient Gram defects positive
semidefinite at all sufficiently large prepared targets. None of these
steps solves the interior quadratic Gram equations.

A joint compression test is needed in addition to the separate source
budgets. One retained altered `A12` extends to `H20` but cannot coexist
with the prescribed shared-corner `H8`, even with real unknown entries;
an exact ten-square determinant proves this before a sign search. This
small imbalanced example does not exclude the comparable preparation.
Adding four reserved alteration directions makes these pairwise tests
pass asymptotically. The retained 84/80/72 control passes them and the
linear and quotient tests, but its centered binary Gram energy is
`11003744`, not zero. Proofs, literal controls and their precise scopes
are retained in `recovery/joint-source-20261201/`.

The matched-column opposite-error transfer redistributes columns of an
existing partial frame. For four source columns with product sum
`lambda`, the bound `h+abs(lambda)<=L` supplies an embedding in a doubled
exterior. The resulting `84 x 220` control has row Gram `220I`, protected
borders and cancelling source errors, but the whole partial frame is a
column permutation of its original concatenation. Its extendibility is
therefore unchanged. Any use of the operation concerns relative placement
against other row groups; it is not a separate source of extendible frames.

A valid cascade needs one common embedding for all prescribed packets.
Separate packet tests can pass while joint embedding fails. An exact
conditional theorem now supplies common embeddings for logarithmically
many columns, using a deterministic exterior-column selector and Paley
pattern bounds. It also gives logarithmically many source-error
directions of each sign. This does not meet the polynomial direction
budget of the current prime-source preparation. Repeated literal cores
with padding do not give a shortcut: the copy-only palette needs linear
padding. Proofs and exact controls are retained in
`recovery/cascade-source-20261201/`.

Independent exterior-frame permutations are also insufficient as a
high-success alignment law: the exact cross-row decoder gives an
exponential success bound for that sampling model. The separate whole
Hall-field transfer has total width divisible by eight and requires
Hall sets absent from the large literal type-I Paley sources. Its
positive small control cannot be used as a primitive-order source.
Proofs and these source/target checks are retained in
`recovery/interior-source-20261201/`; full joint interior orthogonality
remains unproved.

## What modular orthogonality can certify

The [modular rigidity theorem](../proofs/modular_rigidity.md) proves that,
at an order `n=0 mod4`, an odd modulus `M>n/4` forces every `MH(n,M)`
sign matrix to be Hadamard. At the boundary `n=4m` with odd `m>1`,
it is enough to have no equal or opposite pair of rows and no such pair
of columns; nonsingularity over the rationals guarantees both conditions.
The proof compares two rows: a nonzero correlation would force a third
row to balance an odd support of size less than `M`. At the boundary it
instead forces proportional columns. The proof needs no energy bound,
lattice classification or completion census. It supplies no modular
matrix at an arbitrary order. In this range, such modular sources are
already exact endpoints.

The inspected modular constructions do not supply this order-dependent
modulus and nonsingularity together. Eliahou's published order-668
modulus-64 source was rebuilt literally and both Grams were checked.
Its Gram energy is `1121812480`, well above the modular energy finish.
Tensoring with a genuine Hadamard of order `q` multiplies its modulus
by `q`, its order by `q`, and its energy by `q^3`; that operation does
not improve the required energy ratio. Even a modulus almost as large
as the order is insufficient by itself: the nonsingular sign matrix
`J_n-2I_n` has even modulus `n-4` and large nonzero Gram energy. These facts
do not exclude a different modular construction.

The proofs, primary-source scope audit and exact controls are retained
in `recovery/modular-finish-20261130/` on the local safety branch below.
Finite case checks are distinguished from the universal rigidity proof.
No source-existence or all-large-order theorem has been obtained.

## What to keep from the discarded routes

The useful distinction is between a move that is legal, a criterion that
certifies a finished matrix, and a theorem forcing the process to reach
that criterion. The experiments supplied many of the first two and no
general theorem of the third kind.

| Useful result or warning | Original location in the recovery commit |
|---|---|
| Fractional and nonflat local minima invalidate simple descent arguments. Escaping those minima still needs a global selection rule. | `theory/proofs/signed_birkhoff_boundary_obstruction.md`; `theory/proofs/rigidity_normalized_landscape.md` |
| Rank-two repair and small-deficiency completion give actual endgames under checkable hypotheses. Their applicability to arbitrary starts remains unproved. | `theory/proofs/rank_two_rectangle.md`; `theory/proofs/vertex_cover_endgame.md`; `theory/certificates/prefix-progress-20261130/geometry/` |
| Longer rational descents and modular row growth can still stop before a full matrix. | `theory/proofs/repeatable_games.md`; `theory/proofs/nested_row_augmentation.md` |
| Safety of arbitrary modular spans does not imply completion. For actual sign-generated prefixes, the desired general implication remains open. | `theory/proofs/continuation_invariants.md`; `theory/proofs/source_bounds_and_continuation.md` |
| Exact source-matching mass formulas and omitted-image constraints are reusable. A quotient index or covolume alone does not bound short-vector counts. | `theory/proofs/source_mass_and_matching.md`; `theory/certificates/canonical-bound-20261130/probability/ARITHMETIC_FIBERS.md` |
| Exponential bounds for selected coefficient sectors leave an uncontrolled remainder and a separate completion problem. They are not full-matrix success probabilities. | `recovery/fiber-estimate-uninstalled-20261130/` |

The active tree no longer contains the chronological proof summaries,
solitaire controllers, lattice-routing packages, or repeated known-order
controls. They remain recoverable with their original evidence. The two
retained tools have their own tests and do not import that infrastructure.

## Recovery

Local safety branch: `safety/theory-before-cleanup-20261130`.
Commit: `fde9aaabb8adfa35c92f0a1f258a06e45214b9d0`.

This commit preserves 1,211 original files: the complete theory directory
apart from caches, plus the uninstalled coefficient-sector drafts. Its
`recovery/theory-before-cleanup-manifest.json` records every file's hash.
The unfinished robust-profile producer had not received an independent
executable replay; inclusion in the snapshot does not change that status.

Recover a single note without changing the working tree:

```sh
git show safety/theory-before-cleanup-20261130:theory/proofs/rigidity_recurrence.md
```

Or extract the saved theory and drafts into a separate directory:

```sh
mkdir -p /tmp/theory-recovery
git archive safety/theory-before-cleanup-20261130 theory recovery \
  | tar -x -C /tmp/theory-recovery
```

The safety commit stores the theory work; its parent has the older
repository layout. It is a recovery record, not a standalone release.
The manuscripts, construction records and submitted release packages were
preserved in place. No remote publication or repository update was made.

### Later integral controls

The subsequent integer-game proofs and exact controls are saved separately
on local branch `safety/integral-game-20261130`, under
`recovery/integral-game-20261130/`. Its manifest binds the four original
staging directories and the current proof and review. It includes the
primitive initializer, known-order coin paths, complete height-36
certificate, unfinished height-48 queue, atomic repairs, and the finite
block-menu proof and replay. The snapshot keeps these records recoverable
without restoring their search controllers to the active tree. It does
not change any completeness or existence claim.

The later product checks are saved on local branch
`safety/source-products-20261130`, under
`recovery/source-products-20261130/`. They retain the weaker norm
identities, independent literal defect-rank replays, the valid
noncirculant matrix-source checks, and both independent encodings of
the eight restricted axis models. The submitted manuscripts and release
packages are outside these research changes.

The same branch also retains `recovery/frame-repairs-20261130/`: the
uniform frame proofs, balanced-move and connectivity proofs, independent
finite group controls, and bounded repair reports. Copies of the proof
and review at that checkpoint are inside that recovery directory;
earlier snapshots and their manifests remain unchanged. None of these
records supplies an eventual-existence theorem.

The further `recovery/coupled-frames-20261130/` record on that branch
contains the Cooper–Wallis realization, independent literal endpoint
replays, the unchanged-color congruence, the semi-Williamson primary-source
audit and exact controls, and the prime-three core calculations. It also
retains the older literal frame certificate needed by the independent
replay. Current proof and review copies are inside that recovery prefix;
the earlier manifests and submitted packages remain unchanged.

The same branch retains `recovery/support-companion-20261130/`: exact
support tests, the odd-denominator and code-lift proofs, the bounded
four-column census, the source-specific denominator-nine theorem and
its independent replay. The finite code lifts and restricted assembly
attempts retain their actual scopes. The submitted manuscripts and
completed construction records are outside these changes.

The further `recovery/full-denominator-20261130/` record keeps the
full-denominator equivalence audit, Paley-algebra preflights, uniform
border and quotient-profile proofs, the fixed-frame obstruction,
two-switch repair, fixed-frame transfer and exact small lift controls.
The research notes and code remain in recovery rather than adding another
active search package. No manuscript, frozen submission or completed
order inventory was changed.

The subsequent `recovery/quotient-lift-20261130/` record preserves the
exact character-channel and minimal-three source equations, the scoped
V4 conversion check, and the complete k4 signature/mixed-count controls.
The active quotient proof is one file in `theory/proofs/`; its finite
search code remains in recovery. Source existence and coverage of all
sufficiently large admissible orders remain unproved.

The `recovery/inhomogeneous-source-20261130/` record adds the complete
k5 control, its explicit nonzero linear correction, the source-energy
gap and exact independent-fiber fourth moments. Its primary-source
audit separates classical Yang/Golay orders from a transfer to the C4
profile. The manuscript, frozen packages and completed-order inventory
are unchanged.

The `recovery/fiber-reconstruction-20261130/` record retains the exact
rank dichotomy, explicit decoder, independent-sampling bounds and
bounded decoder controls. The attempted source product did not supply
an affine composition law. Its short preflight remains in recovery;
no additional active search package or manuscript was created.

The `recovery/three-row-source-20261130/` record keeps the minimum-three
reduction, the complementary Paley first row, precise primary pair
inputs, and a positive fixed-first-row k5 control with an independent
replay. The unsuccessful coupled-pair pilot retains its exact finite
scope. No unbounded full source or all-large-order theorem is claimed.

The `recovery/broad-coupling-20261130/` record adds the full-state
partition identities, exact two-symmetric source query, explicit
border complex structures, BH46/H92 witnesses and independent replay.
The complete QLP bridge and its precise primary-source gates are kept
separate. No manuscript, frozen package or completed-order ledger was
changed.

The `recovery/three-paley-20261130/` record retains the shared-corner rank
and padding proof, its separately scoped invariant-subspace obstruction,
the three-prime theorem specialization, ordinary-doubling controls, and
independent exact replays. The capped order-20 completion query remains
unfinished. This rejected assembly is kept in recovery rather than
installed as another active search campaign.

The `recovery/altered-paley-20261130/` record adds the alteration-rank and
Gram-inertia bounds, exact rectangle and diagonal-flip controls, and a
primary-source audit of weaving and embedding constructions. These
checks do not supply the joint sign cross frames required by a splice.
The analytic proofs and finite replay scopes remain separate; no
manuscript, submitted package or completed-order entry was changed.

The `recovery/modular-finish-20261130/` record preserves the odd-quarter
rigidity proof, generic modular energy lemmas, the exact published
modular-668 replay, local proof gates and boundary counterexamples.
A wording clarification of the preceding deletion note is a separate
provenance record; its frozen original and all earlier manifests are
unchanged. No manuscript or submitted package was altered.

The `recovery/hurwitz-supply-20261130/` record retains the Q24 source
audit and printed order-35 replay, uniform local Hurwitz frame, precise
representation-theorem gaps, Paley-recursion alphabet costs and
multiplicative-orbit preflights. Its known H12 and rational controls
remain separate from global existence. No active search engine,
manuscript, submitted package or completed-order entry was changed.

The `recovery/nonlocal-gaussian-20261130/` record adds exact Gaussian
pair-move rules and an infinite obstruction to dyadic flattening of raw
Fourier tensors. A denominator-three reflection changes the order-nine
source's arithmetic class while preserving its entry norms; this is an
escape move, not a full completion. The published order-35 control has
a three-row certificate excluding Q24 row/column gauges. Its prescribed
pair rotations leave 70 zeros at a strict local minimum for the declared
pair moves. The single bounded walk and the finite reflection preflight
retain their actual scopes. No new Hadamard matrix order or uniform
source theorem was obtained, and the manuscript and submitted package
were unchanged.

The `recovery/additive-source-20261201/` record retains the actual
additive coefficient-dimension proof, the controlled rectangle alteration,
its uniform Paley-source preparation corollary, and the unsolved joint
sign-block equations. Four literal controls and one implicit large-source
control use exact arithmetic. The preparation and known doubled-order
completions remain separate from a construction at the target order.
No manuscript, submitted package or completed-order entry was changed.

The `recovery/joint-source-20261201/` record adds four-flow sign
completion of every linear border equation, exact block-moment centering,
the connected four/six-entry move system, and a feasible quotient
compression. Its joint core-inertia gate distinguishes individual source
extendibility from compatibility. Known-order controls and the remaining
nonzero energy are stated explicitly. Interior orthogonality and the
all-large-order theorem remain unproved; no manuscript or submitted
package was changed.

The `recovery/interior-source-20261201/` record retains the automatic
thin-column opposite-error construction, its four-column doubled-source
extension and primitive-width partial-frame control, plus the exact
cross-row decoder and alignment bounds. Hall-source and target-parity
gates keep a separate positive control within its actual scope. No
cascade, square endpoint or all-large theorem is asserted, and no
manuscript or submitted package was changed.

The `recovery/cascade-source-20261201/` record makes the full-column
exchange invariant explicit and preserves the conditional growing-column
cascade theorem, deterministic selection proof, simultaneous-embedding
counterexample and precise repeated-core padding bounds. A compact
implicit control checks every selected-column match without allocating
the large source or frame. These are partial-frame and placement results;
no square endpoint or all-large-order theorem was obtained.

The `recovery/frame-move-20261201/` record gives a four-column orthogonal
move that can change sign extendibility. An exact 4-by-12 control has
zero further sign rows before the move, 64 afterwards, and an explicit
known H12 completion. A separate move on the retained 84-by-220 frame
preserves its full row Gram and changes its column vectors. The exact
weighted-row criterion is proved; its one bounded large-frame pilot
returned four UNKNOWN results. A uniform supply of further rows remains
unproved. No manuscript or completed-order entry was changed.

The `recovery/tower-bridge-20261201/` record audits reuse of the existing
towers at exact target orders. It proves the near-complete source
criteria stated above, the complete-uniform-morphism restriction for
odd parameters, and the unequal-norm gate for the rational local
Hurwitz frame. The supplied H12 controls and their exact replays check
the transfers; they do not supply sources uniformly. Source-event and
Gram-energy identities keep the probabilistic claim conditional on an
actual source distribution. No new order, manuscript change, active
search engine or remote action is included.

The `recovery/quaternary-game-20261201/` record preserves the two-column
unitary classification, weighted-row and modular menus, the exact
21/85-check finisher and a single bounded WT5 fibre with independent
replay. Primary-source checking identified Fathi's existing binary,
modular and defect-four results; these are attributed in the current
review. The published width-fourteen trap and its seven-column escape
were independently replayed, and odd repetition proves frozen states
at unbounded widths for the restricted pair game. This narrows the
permitted strategy rather than supplying an all-large-order theorem.
No manuscript, completed-order entry or active search engine changed.

The `recovery/global-source-20261201/` record supplies the uniform
linear-height Paley prefix and its odd-prime installation bound,
transports the canonical integral lattice to the earlier rational
Hurwitz frame, and proves the ramified reset and conditioned-gluing
obstructions. Exact implicit controls include the 398-by-1198 source
prefix at the order-2396 target. Complete character-correlation checks
replace a dense target allocation. This is a starting-source theorem
and an efficiency test; standardness and the all-large-order theorem
remain unproved. No manuscript or completed-order entry changed.
