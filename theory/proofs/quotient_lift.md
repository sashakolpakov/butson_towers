# A fixed border and the binary quotient lift

## The conditional construction

A different use of the source separates a small border from a binary
correlation problem. The underlying bordered Goethals–Seidel theorem
is classical at width four and is extended in
[Claude, Theorem 5](https://hexagonmath.org/pdf/2611.00637v1),
including width twelve. The statement here fixes one explicit
width-twelve frame and identifies a quotient profile it handles at
every fiber size. It is conditional on the full binary core.

Let `k>=1`, let `A` be a finite abelian group of order `k`, and set
`G=C4 x A`, `N={0} x A`. Choose integers satisfying

\[
t_f\equiv k\pmod2,\qquad
t_0^2+\sum_{i=1}^3(t_i^2-t_i)=k,
\]

and define four functions on `C4` by

\[
\beta_0=t_0\mathbf1,\qquad
\beta_i=t_i\mathbf1-2\delta_0\quad(i=1,2,3). \tag{***}
\]

Such parameters with every `|beta_f(c)|<=k` exist for every `k`.
One can choose `t0=1` for odd `k` and `t0=0` for even `k`.
The three-square theorem writes respectively `4k-1` and `4k+3`
as three odd squares, since each integer is three modulo eight.
Sign their roots so that `a_i=2k-1 mod4` and set
`t_i=(a_i+1)/2`. This gives the required parity and parameter equation.
For `k>=4`, the bound `sqrt(4k+3)<=2k-3` gives the fiber capacities.
The tuples
`(1,1,1,1)`, `(0,0,0,2)`, `(1,-1,1,1)` handle `k=1,2,3`.
In the group algebra of `C4`,

\[
\sum_f\beta_f\beta_f^*=12\delta_0+4kJ.
\]

**The unsupplied input is four binary functions** `a_f:G->{+1,-1}`
whose sums over `A` are (***) and whose total periodic correlation is

\[
\sum_f\operatorname{PAC}_{a_f}(h)=
\begin{cases}
16k,&h=0,\\
-12,&h\in N\setminus\{0\},\\
4,&h\notin N.
\end{cases} \tag{****}
\]

Arithmetic feasibility of the fiber sums does not prove (****).
If these functions exist, their group Goethals–Seidel array `K_G`
is a sign matrix of order `16k` with exactly the prescribed border
defect. The same literal matrices
`D:16x12`, `E:12x16` and `C:12x12` then produce

\[
H=\begin{pmatrix}C&E_G\\D_G&K_G\end{pmatrix}
\in H(16k+12),
\]

where `D_G,E_G` repeat the quotient entries on the `k` elements of
each fiber. There is no further frame or corner-entry search for
this profile. The fixed matrices have sign entries, `CC^T=12I`,
and `D^TD=EE^T=16I`. Their separate segments are balanced.

Here is why the border works uniformly. The literal `k=1` core has
quotient rows `1`, `1-2delta0`, `1-2delta0`, `1-2delta0`. Changing
any `t_f` only adds constant blocks to its quotient array. All four
coefficient changes annihilate the balanced frames on both sides.
Thus `-E K_beta^T D/16` stays equal to the same sign corner `C`.
The pull-back identities multiply both numerator and denominator by
`k`, so the corner remains unchanged in `G`. Equation (****) supplies
the full Gram identity; the fixed frames supply the sign border.
Sixteen exact zero-matrix actions replay this coefficient argument.

The frame was obtained without a target matrix. Doubling the smaller
Paley H8 and deleting a closed quartet first gives a balanced frame.
That particular frame is incompatible with the valid `k=1` core:
an exact projection energy is `3t`, whereas four sign coordinates
would require four. The complete 1296-word check agrees. Two legal
closed-quartet column switches repair it and give H28. A switch
preserves the sign alphabet and both frame Grams: for quartet row product
`eta`, precisely the half-unit coefficient axes with coefficient sign product `-eta`
give sign columns. They form one new four-axis frame. The complete
one-switch census fails; the retained two-switch chain succeeds.

Direct fiber generation and exact correlation-signature joins also
give complete small controls for the displayed profiles at `k=2,3`,
reproducing known H44 and
H60 with both full Grams checked. They inspect respectively 144 and
8748 pair records instead of iterating 2048 and 14348907 ordered
quadruples. These are finite controls, not an existence theorem at
unbounded `k`. The local record `recovery/full-denominator-20261130/`
retains the literal frame, proofs, switch chain and replayable pilots.
Proving a binary lift (****) for every sufficiently large `k` remains
open; it would cover the progression `16k+12`, not by itself every
admissible Hadamard order.

## When the same border gives a quaternary source

There is a stronger conditional output. If at least two of source
rows 1,2,3 are invariant under inversion of the full group `G`, the
same corrected border gives `BH(8k+6,4)`. Row zero and the other
special row may be arbitrary. This is an extra source hypothesis,
not a consequence of its correlation norms.

For example, suppose rows 1 and 2 are symmetric. In the GS core let

\[
J_{\rm out}=\begin{pmatrix}
0&0&0&1\\0&0&-1&0\\0&1&0&0\\-1&0&0&0
\end{pmatrix},\qquad P=J_{\rm out}\otimes I_{4k}.
\]

Direct block multiplication gives `PK=KP`. With the pulled-back
frames define

\[
L_b=EPE^{\mathsf T}/(16k),\qquad
R_b=D^{\mathsf T}PD/(16k).
\]

The literal sixteen-coordinate frames make both matrices skew signed
permutations. Pullback cancels `k`, so this is the same finite check
at every fiber size. The frame and corner identities give

\[
\operatorname{diag}(L_b,P)H
   =H\operatorname{diag}(R_b,P).
\]

Pair coordinates along these signed complex structures. Every
resulting two-by-two block is `[[a,-b],[b,a]]`, with `a,b` signs.
Replacing it by `(a+ib)/(1+i)` gives a fourth root of unity, and the
full Gram identity gives `BH(8k+6,4)`. The two other symmetry pairs
have analogous outer actions; the existing frame passes all three.
No new frame search or further entry test is needed. This argument
requires signed monomial actions; arbitrary orthogonal changes of
basis would not preserve the entry conclusion.

A bounded control shows why the number of exceptional fibers should
remain free. In the same `k=5` profile, requiring special rows 1 and
2 symmetric, with `t=(1,-1,-1,1)`, gives 159,600 ordered source
quadruples when row zero
is unrestricted. A fiber is mixed when its four signs have product
-1; a retained source has mixed counts `(2,3,5,5)`.
It reconstructs H92 and folds to a literal `BH(46,4)`, with all
source equations, both real Grams, the fourth-root alphabet and
both complex Grams verified. These are known-order controls;
BH46 already follows from classical Williamson data and
[Kharaghani–Seberry, Lemma 3](https://documents.uow.edu.au/~jennie/WEBPDF/181_1993.pdf#page=3).
The fixed complementary Paley row zero had no completion under
any of the three two-symmetric-row restrictions in this profile.
The other two pairs with unrestricted row zero were not searched;
no union or equivalence-class count is claimed.

The upgrade supplies reusable quaternary output once its stronger
binary input exists. Uniform existence of that input remains open.

## Exact character channels

For a four-sign fiber `(a0,a1,a2,a3)`, define

\[
u=(a_0+a_1+a_2+a_3)/2,\quad
v=(a_0-a_1+a_2-a_3)/2,\quad
w=(a_0-a_2+i(a_1-a_3))/2.
\]

Write `p=4k+3`. The binary core exists exactly when functions
`u_f,v_f:A->Z`, `w_f:A->Z[i]` satisfy all three requirements below.
The involution `*` in the complex channel includes conjugation as
well as inversion of `A`.

1. Their group-ring norms are

   \[
   \sum_f u_fu_f^*=p\delta,\qquad
   \sum_f v_fv_f^*=\sum_f w_fw_f^*=p\delta-4J_A.
   \]

2. Their row means are

   \[
   \sum_Au_f=(2t_0,2t_1-1,2t_2-1,2t_3-1)_f,
   \quad\sum_Av_f=\sum_Aw_f=(0,-1,-1,-1)_f.
   \]

3. At each `(f,x)`, their values belong to the following exact
   sixteen-state alphabet. Here `s=+1` or `-1`.

   | Type | `(u,v,w)` | Number of states |
   |---|---|---:|
   | Constant | `(±2,0,0)` | 2 |
   | Alternating | `(0,±2,0)` | 2 |
   | Complex sector | `(0,0,±1±i)` | 4 |
   | Exceptional, real | `(s,-s,±1)` | 4 |
   | Exceptional, imaginary | `(s,s,±i)` | 4 |

These statements follow by the four-point Fourier transform and its
inverse. In particular the norms alone are insufficient: the inverse
entries

\[
\tfrac12(u+v+2\Re w),\quad
\tfrac12(u-v+2\Im w),\quad
\tfrac12(u+v-2\Re w),\quad
\tfrac12(u-v-2\Im w)
\]

must all be signs. This is precisely the local alphabet requirement.
The means recover the prescribed quotient sums.

Let `M` count exceptional fibers, and `c_u,c_v,c_w` the first three
types. Zero-lag in the norm equations gives

\[
4c_u+M=4k+3,\quad4c_v+M=4k-1,\quad2c_w+M=4k-1.
\]

Thus `M=3 mod4` and `M>=3`. At the minimum the counts are
`(c_u,c_v,c_w)=(k,k-1,2k-2)`. The odd means of rows 1,2,3 force
one exception in each of those rows and none in row 0. Independent
translations in `A` may put these three exceptions at zero.

## The three-exception source condition

At the exceptions write the values as `epsilon_f,eta_f,zeta_f`, where
`epsilon_f,eta_f` are signs, `zeta_f` is a fourth root, and
`epsilon_f eta_f=-zeta_f^2`. Set all three to zero in row 0. Then

\[
u_f=2U_f+\epsilon_f\delta,\quad
v_f=2V_f+\eta_f\delta,\quad
w_f=(1+i)W_f+\zeta_f\delta.
\]

Outside the three exceptions, exactly one of `U_f,V_f,W_f` is
nonzero: its value is a sign for `U,V` and a fourth root for `W`.
All three vanish at the exceptions. The remaining exact norm equations
are

\[
\begin{aligned}
\sum_fU_fU_f^*+\tfrac12\sum_f\epsilon_f(U_f+U_f^*)&=k\delta,\\
\sum_fV_fV_f^*+\tfrac12\sum_f\eta_f(V_f+V_f^*)&=k\delta-J_A,\\
\sum_fW_fW_f^*+\tfrac12\sum_f\bigl[(1+i)\bar\zeta_fW_f
                  +(1-i)\zeta_fW_f^*\bigr]&=2k\delta-2J_A.
\end{aligned}
\]

The preceding means and shared support constraints remain part of
the source. Fixing the shared supports and exceptional values separates
these three equations; it does
not solve them. An arbitrary complete ordinary T-system does not
include the linear terms or this compatibility data.

There is a limited positive source identity. If a complete periodic
T-system satisfies `sum T_f T_f*=k delta`, its origin is in channel 0,
and `sum_(f>0) epsilon_f(T_f+T_f*)=0`, then `u=2T+epsilon delta`
has the required positive norm. The signed-skew hypothesis is substantial.
At augmentation it forces

\[
k=r_0^2+2(a^2+ab+b^2).
\]

This excludes every `k=5 mod8`, since the Eisenstein norm would have
to be two modulo four. In particular it cannot supply the target
`k=149` underlying order 2396. This excludes that initializer, not
the general inhomogeneous source equation or the binary core.

The distinction is realized by a complete lift at `k=5`, with
`t=(1,-1,-1,1)`. After translating its three exceptions to zero,
the positive channel has

\[
\epsilon=(0,1,-1,-1),\qquad
U=(\delta_4,-\delta_1-\delta_3,-\delta_4,\delta_2)
\]

on `C5`. Its homogeneous norm is `5 delta+delta2+delta3`, while the
linear term is `-delta2-delta3`. They add to the required `5 delta`.
The retained binary lift also satisfies the negative-channel norms,
means and local alphabet, and gives known H92. Thus dropping the
linear terms would discard an actual source. This seed supplies no
recurrence for other parameters.

## Transferring a complete V4 core

The primary paper's three-exception reduction uses four real Walsh
channels. It cannot be imported as four independent real systems for
`C4`. If its two chosen nontrivial real Walsh channels are `Y,Z`, the corresponding
complex channel is

\[
w=(Y+Z+i(Y-Z))/2,
\quad
\sum_f w_fw_f^*
=\tfrac12\sum_f(Y_fY_f^*+Z_fZ_f^*)
 +\tfrac i2\sum_f(Y_fZ_f^*-Z_fY_f^*).
\]

A supplied `V4` core with our quotient profiles therefore transfers
exactly when the chosen pair is aggregate-amicable:
`sum Y_f Z_f*=sum Z_f Y_f*`. Two symmetric channel families suffice.
No uniform supply of those families is proved here. A general `C4`
core need not have the separate `Y,Z` norms of a `V4` core, so the
two source classes are not identified.

For the retained published `V4 x C41` source, all three choices of real
mode and all sixteen choices of independent inversion in `A` for the
four source rows fail this conversion
test. This is a complete 48-choice preflight for that source, without
allocating H668. It is not a nonexistence result for another core or
another conversion.

## Reconstructing one fiber before enumerating signs

There is an exact elimination step when `A=C_k` and `k` is an odd
prime. Write the four fibers in source row zero as `(a,c,b,d)`, with
`b` unknown and all their sums equal to `t=t0`. Hold the other fifteen
fibers fixed. Subtracting the known contributions from the quotient
lag-two and lag-one equations gives

\[
s=a^*b+ab^*,\qquad z=c^*b+db^*.
\]

Here `0<|t|<=sqrt(k)<k`. Set `P=da*-ac*`. The combined real linear
system has rank `k` when `P!=0`, and rank `(k+1)/2` when `P=0`.
Indeed, a nonconstant binary
function on a prime cyclic group has no zero nontrivial Fourier
coefficient: its polynomial cannot be a multiple of `Phi_k`.
The first equation has rank one on every conjugate character pair;
the second adds a rank precisely where the Fourier value of `P` is
nonzero. Since `aug P=0`, irreducibility makes this an all-or-none
alternative. The trivial character contributes one rank, since `t`
is odd and nonzero.

In the full-rank case there is just one rational candidate:

\[
b=(P+J)^{-1}(ds-az+tJ).
\]

In the other case, exact elimination leaves at most `(k-1)/2` free
sign coordinates. Both original linear equations, the sign alphabet
and all quotient-lag-zero correlations must still be checked. The
method recovers the retained k5 source exactly; two prescribed
alterations are already inconsistent with the linear equations.
The within-kernel check is essential: another input with the same
profile satisfies every outside-kernel correlation, but has kernel
PAC `(80,-40,16,16,-40)` instead of `(80,-12,-12,-12,-12)`.
Its held-out fiber is recovered as signs and then rejected at this check.

A known choice of three fibers makes the inversion simpler at every
odd prime. Choose the legal profile with `t0=1`, let `chi` be the
quadratic character with `chi(0)=0`, and take
`a=c=chi+delta`, `d=g a` for a nonidentity cyclic shift `g`.
Write `r=ds-az`. The eliminated equation becomes `(g-1)b=f`, where

\[
f=\begin{cases}
r/(k+1),&k=3\pmod4,\\
\bigl((k+1)r-2\chi r\bigr)/(k-1)^2,&k=1\pmod4.
\end{cases}
\]

All products here are convolutions. The quadratic-character norm
identities prove these formulas on the augmentation-zero subspace.
Recovery then uses cumulative sums around the cycle. A sign solution
requires jumps in `{0,+2,-2}`, alternating nonzero jumps, and sum one;
the original correlations remain mandatory. An affine normalization
of the retained k5 source puts it in this quadratic-character form,
and recovery checks all of its prescribed correlations. Constructing
the other twelve fibers to force these conditions at unbounded
parameters remains open. The formula does not assert that an arbitrary
partial input has a completion.

## A supplied first row and the three-row remainder

At exactly three exceptional fibers, source row zero has none. Its
pointwise product is therefore +1. If that row is `(a,a,b,d)`, this
forces `b=d`. The shifted Paley choice above then cannot work uniformly
in this subclass: at prime `k=3 mod4`, its remaining positive-channel
energy has the character value `4(k+1)sin^2(pi/k)-1`, which is negative
for `k>=43`. This does not invalidate the decoder or exclude inputs
with more exceptional fibers.

A complementary choice avoids that failure. On the additive group of
an odd finite field of order `k`, put

\[
(a_0(0,\cdot),a_0(1,\cdot),a_0(2,\cdot),a_0(3,\cdot))
=(\delta+\chi,\delta+\chi,\delta-\chi,\delta-\chi),
\]

where `chi` is the quadratic character, zero at the origin. These
are signs of sum one. Their channels are
`u0=2 delta`, `v0=0`, `w0=(1+i)chi`. Since
`chi chi*=k delta-J`, the other three rows must have exactly

\[
\sum_{i=1}^3u_iu_i^*=(4k-1)\delta,\qquad
\sum_{i=1}^3v_iv_i^*=(4k+3)\delta-4J,\qquad
\sum_{i=1}^3w_iw_i^*=(2k+3)\delta-2J.
\]

All three right sides have nonnegative character values. The means
and local alphabet remain required. In the minimum-three case each
of the pure U, V and W types occupies `k-1` cells across these rows;
this does not require one of each type at every inner coordinate.
At `k=5` this fixed first row has 5,604,000 ordered completions in
the displayed profile, including 1,016,000 with three exceptions.
An independent join and literal channel checks reproduce these
counts and a complete source for known H92.

Supplied complementary pairs give some exact channel inputs. A pair
with sole zero `a(0)=0` and `aa*+bb*=(2k-1)delta` gives
`u=(a+b,a-b,delta)`; orient its odd row sums to be one modulo four.
A Legendre C-pair with the same zero pattern,
norm `(2k+1)delta-2J` and sums zero and one gives
`v=(-a-b,a-b,-delta)`. The pair sources must use the same fiber group
as the first row. These separate identities do not give disjoint
U/V supports or the required W channel. A bounded attempt combining
specific classical pairs at `k=5` has 312 phase assignments with the
required means, but no W completion among all 16,384 assignments. The
general fixed-first-row source remains nonempty there, as the
preceding control shows. A full unbounded completion remains open.

## A larger finite control and its scope

The next tested profile is `k=4`, `t=(2,0,0,0)`, on `C4 x C4`.
There are 256 choices for row 0 and 864 for each other row. Their
individual periodic-correlation signatures collapse to 16 and 102
classes. Keeping multiplicities permits an exact join of 12,036
class pairs, instead of 165,112,971,264 ordered quadruples. It gives
17,031,168 ordered lifts; a retained witness reconstructs known H76
with both full Grams and all sign entries verified.

Refining the same classes by `M` gives the following complete counts
for this single profile; no individual accepted quadruple enumeration
is required.

| Exceptional fibers `M` | Ordered lifts |
|---:|---:|
| 3 | 1,198,080 |
| 7 | 11,366,400 |
| 11 | 4,466,688 |
| 15 | 0 |

Thus the minimum-three source condition is nonempty beyond the earlier
pilots. These are ordered-function counts, not equivalence classes or
new-order claims. At `k=5` the profile just described has
30,147,830,000 ordered lifts, of which 179,290,000 have three exceptions.
Individual PAC classes reduce its 2,500,000,000,000,000 possible input
quadruples to 470,021 class-pair operations. The complete join and
known H92 verification took about two seconds and 42 MB. An independent
implementation reproduced both counts and both full Grams. This is one
profile on `C4 x C5`.

## What a sampler would have to improve

Let `R` be the difference between the actual total correlation and
(****), and put `Q=sum_h R(h)^2`. Every sign input with the prescribed
fiber sums satisfies

\[
Q=0\quad\hbox{or}\quad Q\ge64.
\]

Indeed, every quotient fiber of `R` sums to zero, `R(h)=R(-h)`, and
all residuals are multiples of four. At an involution they are multiples
of eight: the four rows have an odd total number of negative entries.
The quotient fibers 1 and 3 contribute equally; if nonzero, each costs
at least 32. In fibers 0 and 2, the only possible positive contribution
below 64 would be one equal pair of residuals +4 or -4, contrary to
the zero-sum condition. Thus any full-source sampling law has
`Pr(Q=0)>=1-E[Q]/64`.

There is a direct law worth checking before launching a random search:
choose each sign fiber independently and uniformly with its prescribed
sum. Its mean correlation is exactly (****), but its squared error is
too large for this bound. Exact fourth moments give, uniformly over the
legal profiles,

\[
\mathbb E Q=64k^2+32k|A[2]|+O(k),
\]

where `A[2]` includes the identity. For example the tested `k=5` profile
has `E[Q]=7456/5`. The border transports this error as
`||HH^T-(16k+12)I||_F^2=16kQ`; the normalized incidence energy is `kQ`.
The growing matrix-energy gap must be compared with that same scale.
A useful sampling proof therefore needs a coupling beyond independent
fixed-sum fibers. The exact mean alone does not supply one.

There is also a direct bound on the success probability of this
independent law, stronger than the expectation calculation alone.
At lag `(2,0)` the correlation is twice a sum of eight independent
fiber inner products. Conditioning on seven leaves one hypergeometric
intersection count. Its largest atom is at most `min(1,4/sqrt(k))`,
uniformly over legal profiles and fiber groups. Thus this sampling
law has success probability tending to zero.

For cyclic odd prime `k`, the reconstruction lemma gives the stronger
bound

\[
\Pr(\text{full source})\le
\frac1{B_k}+\frac{2^{(k-1)/2}-1}{B_k^2}
=O(\sqrt{k}\,2^{-k}),\qquad
B_k=\binom{k}{(k+t_0)/2}.
\]

Given `a,c`, at most one `d` makes `P=0`, because `a` is invertible
in the rational group algebra. In the other cases only one `b` can
work; in the exceptional case at most `2^((k-1)/2)` can work. Counting
these possibilities proves the bound. It does not apply to a sampler
which reconstructs `b` rather than sampling it independently.

Neither the finite controls nor this benchmark proves a binary lift
for every sufficiently large `k`. The source equations, their local
coupling, and coverage outside `16k+12` remain obligations for the full
existence goal.

Detailed derivations, exact data and independent replays are preserved
under `recovery/quotient-lift-20261130/` and
`recovery/inhomogeneous-source-20261130/`, with the reconstruction and
anti-concentration proofs under `recovery/fiber-reconstruction-20261130/`
and the three-row source calculations under
`recovery/three-row-source-20261130/`. The broader coupled-state
control, uniform conditional quaternary upgrade and independent
real/complex replays are under `recovery/broad-coupling-20261130/`
on the local safety branch.

## A cyclic construction passing every divisor trace test

For the unbordered order \(4m\) problem, the following construction works
simultaneously at all divisors of any odd \(m\). Use the quaternion units
\(Q_8=\{\pm1,\pm i,\pm j,\pm k\}\) as the eight signed coordinate vectors
in \(\mathbb Z^4\), and write \(|v|^2=v\bar v\). There is a word
\(F:\mathbb Z/m\mathbb Z\to Q_8\) such that for every \(d\mid m\) and
every \(a\bmod d\),
\[
              \left|\sum_{t\equiv a\bmod d}F(t)\right|^2=m/d .
\]
Here the norm condition holds on each individual residue class. It
specifies the squared sum without prescribing its quaternion direction.

To construct the word, write \(m=\prod_p p^{e_p}\). For each prime \(p\)
choose an integral quaternion \(u\) of norm \(p\) by the four-square
theorem. Its coordinate absolute values have sum at most \(2\sqrt p\)
and this sum is congruent to \(p\bmod2\). For \(p=3\) the sum is three.
Thus \(u\) is the sum of exactly \(p\) signed coordinate vectors, filling
any spare pairs with opposite units. At each of the \(e_p\) base-\(p\)
digit positions choose a function \(f\) taking those \(p\) vectors as
values. Identify \(t\) with its residues modulo each \(p^{e_p}\), expand
each residue in digits, and set \(F(t)\) equal to the product of the
corresponding \(f\)-values in one fixed order. The empty product covers
\(m=1\). A residue modulo \(d\) fixes exactly the lowest \(v_p(d)\) digits
at each \(p\). Summing over all other digits replaces each free factor by
its quaternion sum. The factor order stays fixed, so distributivity and
multiplicativity of the quaternion norm give the formula.

Let \(T_1,\ldots,T_4\) be the coordinate words of \(F\). Their supports
partition the cycle. Define
\[
 R(s)=\sum_t\sum_{j=1}^4T_j(t)T_j(t+s),\qquad
 P(\chi)=\sum_{j=1}^4\left|\sum_tT_j(t)\chi(t)\right|^2.
\]
Summing the fiber norm identities over residues gives
\(\sum_{0\le s<m,\,d\mid s}R(s)=m\) for each fixed \(d\mid m\). Since
\(R(0)=m\), divisor inversion gives zero total correlation on each nonzero
class \(\{s:\gcd(s,m)=g\}\). The units modulo \(m\) act transitively on
each such class. A uniform dilation of the word therefore has expected
autocorrelation \(m\mathbf1_{s=0}\). Taking Fourier transforms gives
mean \(m\) for \(P(\chi)\) over all characters of each fixed exact
order dividing \(m\).

This yields an arithmetic criterion for completing the construction.
For a representative \(\chi\) of every exact character order \(d\mid m\),
it suffices to show that \(P(\chi)/m\) is an algebraic integer. Indeed,
the Galois group of \(\mathbb Q(\zeta_d)\) takes \(P(\chi)\) to its
intensities at every primitive character of order \(d\). These values
are nonnegative and have mean \(m\). If one were zero, they would all be
zero. Hence their normalized values are strictly positive and have mean
one. Under the integrality hypothesis their product is the positive
integer field norm of \(P(\chi)/m\). The arithmetic-geometric mean
inequality forces every value to equal one. Fourier inversion now gives
\(R(s)=m\mathbf1_{s=0}\). Multiplying the four coordinate words by a
Walsh matrix of order four gives four sign words with total periodic
autocorrelation \(4R\). Their cyclic Goethals–Seidel array is a real
Hadamard matrix of order \(4m\).

The digital construction proves the fiber and trace identities.
Divisibility at individual primitive frequencies remains open. A
dilation permutes the correlations, so choosing among the dilations of
a fixed word cannot repair a nonzero correlation.

## Even correlation at every nonzero lag

A second construction works on \(C_m\) for every sufficiently large
odd \(m\). It gives \(R(s)\equiv0\bmod2\) at each \(s\ne0\), together
with \(\left|\sum_tF(t)\right|^2=m\). The other divisor fiber norms in
the preceding section concern a different choice of word.

Label the four unsigned quaternion axes by \((a_t,b_t)\in\mathbb F_2^2\).
The parity of \(R(s)\) is the parity of the number of axis matches.
Writing \(a,b\) as binary polynomials on \(C_m\), the polynomial of
these parities is \(J+ab^*+ba^*\), with \(J=\sum_{t=0}^{m-1}z^t\).
Indeed the match indicator at positions \(t,t+s\) is
\((1+a_t+a_{t+s})(1+b_t+b_{t+s})\); summation cancels the terms
linear in the bits and the two same-position products.

Take \(a\) to be the indicator of a centered interval of odd length
\(L\), choosing the odd member of \(\{(m-1)/2,(m+1)/2\}\).
Then \(a=a^*\) and \(a\) is a unit in \(\mathbb F_2[z]/(z^m-1)\).
Indeed \(\gcd(L,m)=1\), and the unshifted interval polynomial
\(1+\cdots+z^{L-1}\) excludes \(z=1\) from its roots. The symmetric
word \(Q=a^{-1}(J+1)\) has augmentation zero, hence its coefficient at
the origin is zero by pairing nonzero positions under inversion. Solve
\(b+b^*=Q\) separately on the pairs \(\{t,-t\}\).
Then \(ab^*+ba^*=J+1\), as required.

Both members of a reflected pair have the same \(a\)-bit. If \(Q_t=1\),
give the pair one \(b\)-bit of each kind. If \(Q_t=0\), both \(b\)-bits
can be zero or both one. Within each \(a\)-class distribute those pairs
as evenly as possible; the origin may use either bit. Each of the four
axis populations \(N_j\) is consequently \(m/4+O(1)\). For the
all-positive word we have \(\sum_jN_j^2=\sum_s R(s)\equiv m\bmod4\),
since \(s\) and \(-s\) contribute equal even values for \(s\ne0\).
The number of odd \(N_j\) is therefore one or three according as
\(m\equiv1\) or \(3\bmod4\). Every integral quaternion of norm \(m\)
has that same number of odd coordinates. Choose one by the four-square
theorem and permute its coordinates to match the parities. All its
coordinates have absolute value at most \(\sqrt m\), eventually below
every \(N_j\). We can now sign each axis class to obtain those exact
coordinate sums, preserving every lag parity.

## Correlations divisible by four at every lag

For every odd \(m=2h+1\) there are four disjoint ternary words on \(C_m\)
whose supports cover the cycle, with \(R(0)=m\) and \(4\mid R(s)\) for
every nonzero \(s\). The following elementary construction imposes the
lag congruences. For every sufficiently large odd \(m\), a choice of
blocks and signs also gives squared total norm \(m\) and integer
correlation zero on an interval of at least \(\lfloor h/64\rfloor+1\)
consecutive lags ending at \(h\).
[Odd \(h\)](cyclic_four_lift.md) · [Even \(h\)](cyclic_exact_window.md)

Reserve a singleton on one axis. Follow it with two consecutive blocks
of \(h\) positions each, called \(X,Y\). Give \(X\) its own axis, and
use one or both remaining axes for \(Y\). For \(1\le s\le h\), the
periodic correlation is the sum of the aperiodic correlations inside
the two blocks. Distinct blocks have disjoint axes and an internal
displacement of \(m-s\ge h+1\) cannot occur. It suffices to treat
\(s<h\), since the two blocks have no pairs at distance \(h\) and
\(R(-s)=R(s)\). Length one is immediate.

If \(h\) is even, choose any \(h\) signs \(X_i\) and use
\((-1)^iX_i\) for \(Y_i\) on a single different axis, indexing from
zero. At odd \(s\) the two correlations cancel. At even \(s\) their sum
is twice a sum of the even number \(h-s\) of signs.

For odd \(h\), use alternate axes in \(Y\). Given a sign word
\(Z_i=(-1)^{z_i}\), \(0\le i<h\), put
\[
 S_Z(s)=\sum_{i=0}^{s-1}(z_i+z_{h-1-i})\bmod2,\qquad 0\le s\le h.
\]
Its aperiodic correlation satisfies \(C_Z(s)\equiv h-s-2S_Z(s)\bmod4\):
in the linear term from expanding the signs modulo four, the overlapping
prefix and suffix contributions cancel modulo two. One has
\(S_Z(0)=S_Z(h)=0\) and \(S_Z(h-s)=S_Z(s)\). Conversely every bit
function with these properties is attainable. The reflection difference
at \(i\) is \(S_Z(i+1)+S_Z(i)\); it takes the same value on the two
members of a reflected pair and vanishes at the center.

Prescribe \(S_X(s)=(h-s)/2\bmod2\) at the odd \(s\) between one and
\(h-1\), extending by reflection. At each odd lag the \(Y\)-block has
no matches and the \(X\)-block contributes zero modulo four. At the
even \(s\) in that range prescribe \(S_Y(s)=1+S_X(s)\bmod2\) for the
signs of \(Y\), again extending by reflection. Each even lag matches
axes throughout \(Y\). The two blocks then have total correlation
\(2(h-s)-2(S_X(s)+S_Y(s))\equiv0\bmod4\). Each reflection class
\(\{s,h-s\}\) contains exactly one even and one odd member, so these
prescriptions are consistent.

Applying the four-by-four Walsh matrix to the coordinate words yields
four sign words. Their total cyclic correlation is \(4R(s)\); the
Goethals–Seidel array consequently has diagonal Gram entries \(4m\)
and off-diagonal Gram entries divisible by sixteen.

### Exact total norm for even block lengths

Put \(m=4q+1\). For every sufficiently large \(q\equiv1,2\bmod4\),
there is a word as above satisfying both \(4\mid R(s)\) at every
nonzero lag and \(\left|\sum_tF(t)\right|^2=m\). The same conclusion
holds for \(q\equiv0\bmod4\) whenever \(q\) is a sum of three squares.
Equivalently, this last condition excludes \(q=4^a(8b+7)\).

Set \(h=2q\). Keep the singleton, the single-axis \(X\)-block, and the
two-axis \(Y\)-block. For physical indices \(0\le i<h\) write
\(Y_i=(-1)^{u_i}\mathbf v_{d_i}\) using the two axes
\(\mathbf v_0,\mathbf v_1\). We choose
the bits \(d_i\) symmetric under \(i\mapsto h-1-i\). Write
\(e_i=u_i+u_{h-1-i}\bmod2\) for the reflected sign differences.
The following condition is sufficient in the cyclic algebra
\(\mathbb F_2[z]/(z^h-1)\):
\[
                             d(d+e)=0 .                    \tag{1}
\]
Indeed the two Walsh sign components of \(Y\) have negative-entry bits
\(u,u+d\). For a binary sign word with negative-entry set \(U\),
the periodic correlation at shift \(s\) is
\(h-4(|U|-|U\cap(U+s)|)\). The sum of those two correlations is twice
the periodic correlation of \(Y\). The total cardinality of the two
negative-entry sets is even, since \(d\) is symmetric of even length.
Their two intersection parities as a polynomial sum to
\[
 uu^*+(u+d)(u+d)^*=z\,d(d+e),
\]
using \(d^*=zd\) and \(u^*=z(e+u)\). Thus (1) gives periodic
correlation \(h\bmod4\) at every shift.

Let \(C_Y(s)\) denote the aperiodic correlation inside \(Y\).
It has parity \(h-s\) because any mismatch of axes pairs with its
distinct reflected mismatch. Put
\[
              S(s)=(h-s+C_Y(s))/2\bmod2,\qquad 0\le s\le h .
\]
One has \(S(0)=S(h)=0\). At \(0<s<h\), the sum
\(C_Y(s)+C_Y(h-s)\equiv h\bmod4\) just proved gives
\(S(s)=S(h-s)\), since \(h\) is even. The preceding reflection
construction therefore produces \(X\) with \(S_X=S\) and
\(C_X(s)+C_Y(s)\equiv0\bmod4\). Changing both signs of one aligned
reflected pair in \(Y\) preserves \(C_Y(s)\bmod4\): the edges meeting
the pair occur in reflection pairs with the same axis-match indicator,
and their changes are multiples of four. Consequently \(S\) stays
fixed while aligned \(Y\)-pair signs are varied.

Here are the choices that give control of the total sums. Fix
\(K=\lceil2\sqrt m\rceil\). Require \(d\) to be constant and \(e=1\)
on the first \(K\) positions and their reflections. Temporarily give
those first \(K\) positions positive signs; the last \(K\) then have
negative signs. For \(1\le j\le K\) this gives \(C_Y(h-j)=-j\),
whence \(S(j)=S(h-j)=0\). In particular \(X\) has at least \(K\)
aligned reflected pairs.

* If \(q\equiv1\bmod4\), take \(d,e\) to be two copies of palindromes
  of length \(q\). Both are multiples of \(1+z^q\), whose square is
  zero in the cyclic algebra, giving (1). At the central position
  of the \(q\)-word set \(e=1\). Every aligned reflected pair in the
  full \(Y\)-block now belongs to a pair of such pairs of the same
  axis, so the aligned pair counts on both axes are even. Away from
  the first and last \(K\) positions of the \(q\)-word and its center,
  distribute the reflected positions equally among both axis colors,
  using \(e=0\) there. Each color then has at least \(q/4-O(K)\)
  aligned pairs in \(Y\).
* If \(q\) is even, again take \(d\) to be two copies of a length-\(q\)
  palindrome \(d_0\). Take \(w=d+e\) with
  \(w_{i+q}=1+w_i\) and \(w_{q-1-i}=1+w_i\) for \(0\le i<q\);
  the latter condition is consistent since \(q\) is even. This makes
  \(w\), hence also \(e\), symmetric across the full length \(2q\).
  In the product \(dw\) the sum of the two \(q\)-slices of \(w\) is
  the all-one word, and convolution of this word with \(d_0\) is zero
  modulo two since \(d_0\) has even weight. This proves (1).
  In each orbit of four positions under the period shift and reflection
  there are two reflected pairs, with opposite values of \(e\).
  If \(n_j\) positions of \(d_0\) use axis \(j\), then \(Y\) has exactly
  \(n_j/2\) aligned pairs of that axis. Choose both \(n_j=q/2+O(1)\);
  the parity of \(n_1/2\) can be prescribed by changing one
  reflected pair of \(d_0\). The required first \(K\) values of \(d,e\)
  fit these choices, since they meet distinct four-position orbits for
  large \(q\).

It remains to set the sums. Choose \(q=a^2+b^2+c^2\), possible by the
three-square theorem for every \(q\equiv1,2\bmod4\) and by hypothesis
in the other case. We want sums \(2a,2b,2c\) on the \(X\) axis and the
two \(Y\) axes, respectively. With \(M\) aligned pairs a coordinate
can have sum \(2v\) for every \(|v|\le M\) and \(v\equiv M\bmod2\).
For \(q\equiv1\bmod4\), only one root is odd; assign it to \(X\).
For \(q\equiv2\bmod4\), two roots are odd; assign one to \(X\) and
prescribe \(n_1/2\) to match one of the two remaining roots. The
parity of \(n_0/2=q/2-n_1/2\) then matches the other. For
\(q\equiv0\bmod4\), all roots are even, and we may make both
\(n_j/2\) even. In each case the \(X\)-axis parity follows from
\(\left|\sum_tF(t)\right|^2=m+2\sum_{s=1}^hR(s)\equiv m\bmod8\),
which already holds for every permitted signing. Each aligned-pair
count exceeds the required root magnitude for large \(q\), so the
choices of signs realize the target norm \(1+4q=m\).

### A test when the longer block uses both axes

Allow the first \(h+1\) positions to use two axes \(0,1\), assigning
axis \(0\) at position zero and axis \(1\) at position \(h\). Take
\(h=2q\). On the interior \(1,\dots,h-1\), the axis bits have a
reflection-symmetric mask \(D_i=D_{h-i}\); set \(D_0=0\) for the
missing interior position on \(C_h\). Let \(r_i\) be the reflected
sign differences there, with \(r_0=r_q=0\). The other block uses
two different axes with symmetric axis bits \(b_i=b_{h-1-i}\) and
reflected sign differences \(e_i=e_{h-1-i}\).

For these choices, signs exist giving zero correlation modulo four at
every nonzero lag if and only if the following equation holds in
\(\mathbb F_2[C_h]\):
\[
 z\,b(b+e)= |D|J+D+D^2+Dr+(D\odot r).                    \tag{2}
\]
Here \(J\) is the all-one word, \(|D|\) is the number of ones in \(D\),
ordinary multiplication is convolution, and \(\odot\) denotes entrywise
multiplication. To see this, let \(F(s)\) be the aperiodic correlation
sum for the interior and the second block, with both long-block endpoint
terms omitted. For \(0<s<h\), \(F(s)\) is odd. Reflection pairs the
mismatches in each palindrome of axis labels, and the two uncolored
lengths \(h-1,h\) together contribute an odd number of pairs. Exactly
one endpoint has an axis matching the interior at the complementary
position. With both endpoint signs fixed positive, this last term is
a freely chosen sign, and its counterpart at \(h-s\) is that sign
times \((-1)^{r_s}\). The interior contributions modulo four depend
only on the reflected sign differences: changing both signs of one
reflected pair changes its aperiodic correlations by multiples of four.
At the fixed center changing its single sign also has this property,
since edges at the same lag involving the center occur in reflected
pairs. Thus compatible endpoint terms can be assigned independently
at each reflected pair of lags. The compatibility condition, also
valid at \(s=q\), is
\[
                F(s)+F(h-s)\equiv 2(1+r_s)\pmod4 .
\]
At \(s=h\) the endpoints have different axes and no edge contributes.

Write \(r_0'=(1+D)\odot r\), the interior reflection differences on
axis zero (here \(1+D_i\) is taken entrywise). The two cyclic interior
correlations sum to
\[
 (J-1-D)^2+D^2-2\{(J-1)r'_0+D r\}\pmod4 .
\]
The cyclic correlation of the other block is \(hJ+2z\,b(b+e)\bmod4\)
by the Walsh calculation above. The desired sum as a polynomial is
\(2J+1+2r\bmod4\), where \(1\) denotes the identity coordinate.
Using \(J^2=hJ\), \(JD=|D|J\), and the even weight of \(r'_0\),
subtract and divide by two to obtain (2). This tests the lag
congruences. The four total coordinate sums have to be checked
separately.

### Why a product of perfect axis words loses evenness

Quotient \(Q_8\) by its central signs, identifying the result with the
additive group \(V=\mathbb F_2^2\). For any axis word on an odd cycle,
let \(N_v(s)\) count the pairs whose axis difference is \(v\).
Their total is odd and \(\sum_v N_v(s)v=0\) in \(V\), since translation
permutes the indices. The parity vector in the order \(0,i,j,k\) is
therefore either \((1,0,0,0)\) or \((0,1,1,1)\). Even scalar correlation
at a nonzero lag forces the second option.

Consider words of odd lengths \(u,v>1\) each satisfying this weaker
evenness at every nonzero lag. On the direct product, assign the sum
of their two \(V\)-labels to each position. At a shift active in both
coordinates the number of output matches is the dot product of the two
parity vectors, hence odd. For a mixed-radix word using the same axis
law at \(t=x+uy\), \(0\le x<u\), write a shift as \(r+uk\) with
\(0<r<u\) and \(0\le k<v\). A lower pair has upper shift \(k+1\)
at exactly \(r\) starting digits (the carries) and \(k\) elsewhere.
If \(1\le k\le v-2\), both upper shifts have vector \((0,1,1,1)\);
the parity of all matches is again one. If \(k=0\), the non-carry
positions count equal lower axes and the carry positions count unequal
lower axes modulo two, so the result is \(r\bmod2\). At \(k=v-1\)
the roles interchange and the result is \((u-r)\bmod2\).
For \(r=0\) and nonzero \(k\) both sides have even scalar correlation
on that shift. Hence \((u-1)(v-1)\) nonzero shifts fail the parity test
in either product, even with arbitrary signs at every output position.


### When just one reflected pair uses different axes

Let \(m=2h+1>1\). At each site of \(C_m\) put one signed coordinate
vector from four axes, and write \(R(s)\) for its scalar periodic
correlation. Call \(\{j,-j\}\) split if its two sites have different
axes. We classify the axis choices with at most one split pair for which
every nonzero correlation is even. The signs are arbitrary in this test.

Over \(\mathbb F_2[C_m]\) let \(A_i\) be the indicator of axis \(i\), let
\(A_i^*(z)=A_i(z^{-1})\), and let \(J=1+z+\cdots+z^{m-1}\).
The correlation polynomial modulo two is \(\sum_i A_i A_i^*\).
If there is no split pair then each \(A_i=A_i^*\), and the polynomial
is \(\sum_i A_i^2=J\), because doubling permutes the sites.
Thus every nonzero correlation is odd. In particular an integral
reflection-even word and an integral reflection-odd word cannot be
combined about this centre to give a perfect signed coordinate word.
Indeed their sum and its reflection have identical axis labels modulo two.

Suppose the only split pair is \(\{p,-p\}\), with axes \(a,b\), and
let \(M=A_a+A_b\). Then \(A_i+A_i^*=z^p+z^{-p}\) on these two axes
and is zero on the others. Evenness at all nonzero lags is equivalent to
\[
                 (z^p+z^{-p})M=J+1 .
\]
Equating coefficients gives \(M_{k-p}+M_{k+p}=1\) for \(k\ne0\),
and zero at \(k=0\). If \(p\) is not a unit, a coset outside
\(\langle p\rangle\) would alternate around an odd cycle in steps
of \(2p\), which is impossible. For a unit \(p\), start at
\(M_p=1\), and take steps of \(2p\). The unique solution is
\[
    M_{(2j+1)p} = \begin{cases}1&j\text{ even},\\0&j\text{ odd},\end{cases}
                    \qquad 0\le j<m .
\]
It includes both split sites and is symmetric under reflection. Give
each other reflected pair, and the central site, a single axis from
\(\{a,b\}\) inside \(M\) or from the complementary pair outside \(M\).
These are all the choices passing the parity test with this split.

There is a familiar interpretation of the integer equations. Change
coordinates to \(x=(k-p)/(4p)\) on \(C_m\). This takes \(M\) to the
interval \(0,\ldots,h\), with the split sites at its endpoints. The
remaining block has length \(h\) and uses the other two axes. For
\(1\le s\le h\), the periodic correlation is the sum of the two
aperiodic block correlations, since the blocks use disjoint axes and
\(m-s>h\). In a two-axis block with coordinate words \(u,v\), the
words \(u+v,u-v\) are binary and their combined autocorrelation is
twice the block correlation. Applying this change in each block gives
a base sequence \(BS(h+1,h)\) exactly when all the integer lags vanish.

Conversely, turn any such binary base sequence into two-axis blocks
by the inverse half-sum and half-difference. Write \(\lambda_i\) for
the XOR of the long colour bits at \(i,h-i\), and \(\mu_i\) for that
of the short bits at \(i,h-1-i\). At lag \(s\), the number of potential
edges from both blocks is \(2h+1-2s\), which is odd. In either block the
parity of the number of colour mismatches is the sum of its first \(s\)
reflection differences: each interior bit is counted twice or zero
times. Vanishing correlation therefore gives
\(\sum_{i<s}(\lambda_i+\mu_i)=1\) modulo two at \(1\le s\le h\).
At lag \(h\) only the long endpoints meet, so \(\lambda_0=1\).
Hence \(\mu_0=0\) and \(\lambda_i=\mu_i\) for \(1\le i<h\).
For \(0\le i<h-1\),
\(\mu_i=\mu_{h-1-i}=\lambda_{h-1-i}=\lambda_{i+1}=\mu_{i+1}\).
All short pairs and all interior long pairs therefore have matching
colours across the reflection. This is the usual base-sequence quad
condition in two-axis notation. The one-split parity classification
alone supplies no integer solution of the base-sequence equations.
[Đoković, Classification of base sequences, §2](https://doi.org/10.1155/2010/851857)

For a finite check, for each odd \(3\le m\le25\) and each
\(1\le p\le h\) we enumerated all \(2^h\) choices of membership in
\(M\) at the centre and the other reflected pairs, with both split
sites included. Direct lag counts passed for 68 of the 90,114 masks,
exactly one for each unit \(p\). To count matches one may assign
\(M\setminus\{p\}\), \(\{p\}\) and \(C_m\setminus M\) to three
axes, since the reflection equation above makes the result independent
of how any unsplit pair is assigned within its group. Separately,
joining all labelled binary pairs of lengths \(h+1\) and \(h\) by
opposite integer autocorrelation vectors gave respectively
32, 128, 256, 1792 and 3200 base sequences for \(h=1,\ldots,5\).
Every joined pair had the asserted single split.
