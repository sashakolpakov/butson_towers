# Recovering a prescribed quaternary tail by linear programming

Let \(A\) be a square fourth-root Hadamard matrix of order \(a\), and let
\(B\) consist of \(a\) orthogonal fourth-root rows of width \(b\ge a\).
Fix the rows \([A\mid B]\) at width \(N=a+b\), and put \(d=b-a\).
We want to append a row whose head \(e\) has already been chosen. Write
\[
 \mu=\max_{j\ne k}|B_{*,j}^*B_{*,k}|,\qquad h=b-a^2/b=Nd/b.
\]
Take \(\mu=0\) when there is just one column. When \(\mu=0\), the columns
are independent and the cross equations have at most one solution. In
the inequalities below interpret \(a/\mu\) as infinity in this case.

**Theorem.** If \(2h<1+a/\mu\), every fourth-root head has at most one
fourth-root tail perpendicular to the fixed rows. One rational linear
program either recovers the tail or proves its absence. The same bound
works simultaneously for all heads and every possible \(A\) of this
order. For any list of heads, solve once per head and check the mutual
inner products of the recovered rows. This decides their simultaneous
extension. In particular a prescribed lower-left panel of \(b\) heads
has a polynomial-time test for a full square.

## Why a fractional point can decide the question

Use columns \(e,f\) for the conjugates of the prospective head and
tail. We need \(Bf=-Ae\). Since \(BB^*=bI\), the particular solution
\(f_0=-B^*Ae/b\) is orthogonal to \(\ker B\) and has squared norm
\(a^2/b\). If a fourth-root solution \(f\) exists, then
\(\|f-f_0\|_2^2=h\).

Replace each fourth-root coordinate by its convex hull, the diamond
\(\{z:|\operatorname{Re}z|+|\operatorname{Im}z|\le1\}\).
Suppose \(x\) is any feasible point of this relaxation and \(f\) is a
fourth-root solution. Put \(v=f-x\). When \(f_j=1\), the diamond gives
\(|\operatorname{Im}x_j|\le1-\operatorname{Re}x_j\). Rotating the same
inequality to each vertex gives
\[
 |v_j|\le\sqrt2\operatorname{Re}(\overline{f_j}v_j).
\]
Since \(Bv=0\), summing and applying Cauchy–Schwarz gives
\(\|v\|_1\le\sqrt{2h}\,\|v\|_2\). On the other hand, expansion of the
column Gram gives
\[
 0=\|Bv\|_2^2\ge (a+\mu)\|v\|_2^2-\mu\|v\|_1^2 .
\]
The strict inequality in the theorem forces \(v=0\). In particular,
if a root solution exists it is the only feasible point even after
convexification. Infeasibility itself is an unconditional exclusion.
Without the strict inequality, a fractional feasible point leaves the
root problem open.

Writing each unknown as two real coordinates uses \(2b\) unknowns,
\(2a\) integer equalities and \(4b\) inequalities. Coefficients
and right sides have \(O(\log N)\) bits each. The coherence test
can also use only integers by comparing squared quantities.
Polynomial bit complexity follows from the rational linear programming
theorem. The claim concerns finding a tail for a supplied head. It
does not enumerate or produce all the heads of a square. [Khachiyan,
*Polynomial algorithms in linear programming*](https://doi.org/10.1016/0041-5553(80)90061-0)

## How often a donor meets the bound

Fix any whole quaternary Hadamard donor of order \(b\). Omit \(d>0\)
of its rows uniformly without replacement. The inner product of two
retained columns is the negative sum of their products over the
omitted rows. The real and imaginary parts of the population
each lie in \([-1,1]\) and each has mean zero. For \(u>0\),
\[
 \Pr(\mu\ge u)\le
 \min\{1,\,2b(b-1)\exp(-u^2/(4d))\}.
\]
Indeed if the modulus is at least \(u\), at least one component
has absolute value at least \(u/\sqrt2\). Hoeffding's comparison
with independent draws gives a bound of \(2\exp(-u^2/(4d))\)
per component. Sum over the two components and the unordered
column pairs. [Hoeffding, Theorem 4](https://doi.org/10.1080/01621459.1963.10500830)

For \(2h>1\), take \(u=a/(2h-1)\). When \(a\asymp b\), the exponent
is \(\gg b^2/d^3\). At the available every-width split
\(d=O(N^{21/40})\) a random omission satisfies the theorem with
probability at least \(1-\exp(-\Omega(N^{17/40}))\).
Row permutations and row phases preserve the certificate. The donor may
already carry complex phases. The estimate holds for any fixed donor
and any head independent of, or chosen after seeing, the omission.
Other requirements imposed on the omitted labels would change the
sampling law. The high probability concerns the decision and
uniqueness guarantee. It gives no lower bound on how often the answer
is positive. [The prescribed-width split](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

## When the native imaginary entries force a conference matrix

Now \(N\equiv2\bmod4\), \(a\equiv2\bmod4\), \(4\mid b\),
\(A=C+iI_a\) for a real symmetric conference matrix \(C\), and \(B\)
is real. If all added rows have just one imaginary pivot after phasing
their heads real, reorder and sign the added rows to place their pivots
on the diagonal with phase \(+i\). Each tail column has one pivot by
the column cross equations. After this normalization the complete
matrix must be
\[
 \begin{pmatrix} C&B\\ B^{\mathsf T}&F\end{pmatrix}+iI_N ,
\]
where the real part is a symmetric conference matrix. This follows
directly by expanding the full Gram and comparing imaginary parts.
For the fixed native rows the normalization does not change \(C,B\).
[The singleton criterion and its proof](quaternary_sources_at_odd_indices.md#what-happens-when-the-real-donor-rows-are-chosen-uniformly)

For column \(j\) of \(F\) the linear conditions are
\(Bf=-CB_{*,j}\) and \(f_j=0\). Every other entry must be a sign.
Its minimum-norm particular solution before the diagonal is imposed is
\[
 f_0=-B^{\mathsf T}CB_{*,j}/b,\qquad
 h_{\rm r}=\|f-f_0\|^2=b-1-a(a-1)/b=(N-1)d/b .
\]
Use the box \(-1\le x_k\le1\), with the diagonal fixed at zero. The
vertex inequality now holds with equality and constant one:
\(\|f-x\|_1=\langle f,f-x\rangle\). The same kernel estimate proves
that a sign solution is the only box-feasible point whenever
\(h_{\rm r}<1+a/\mu\).

The earlier singleton test uses the greatest odd integer
\(S\le h_{\rm r}+1\) and requires \(S<3\) or \(\mu S<a\).
Either condition implies the new real inequality. Indeed
\(S>h_{\rm r}-1\), and when \(S<3\) we have \(h_{\rm r}<2\) and
\(\mu\le a\). Hence under the singleton test one can decide every
full completion of the original native rows with \(b\) rational
linear programs and one exact conference Gram test. There is at most
one full completion in the normalization above. This result also
applies when the necessary sum-of-two-squares test for \(N-1\) passes.
If only the real inequality holds, these programs still decide the
conference model. Other quaternary completions then remain possible.

## Two nearest-root rounds can replace the linear program

There is a faster decision when \(4\mu h<a\). Keep the conjugate-column
notation \(Bf=t=-Ae\). Round each coordinate of \(f_0=B^*t/b\) to
its nearest fourth root, obtaining \(q\). Break any ties in a fixed
order. Compute
\[
             z=q+B^*(t-Bq)/a
\]
and round \(z\) once more. If the second word has score \(t\), it is
an exact solution. Under the strict bound, a failed score check proves
that the head has no fourth-root tail.

To see why, suppose \(f\) is a fourth-root solution and write \(v=f-q\).
The coordinatewise nearest-root property gives
\(\|v\|_2\le2\|f-f_0\|_2=2\sqrt h\). Distinct fourth roots are at
distance at least \(\sqrt2\), so
\[
         \|v\|_1\le \|v\|_2^2/\sqrt2\le2\sqrt2\,h .
\]
Now \(z-f=(B^*B/a-I)v\). Every diagonal entry of \(B^*B\) is \(a\);
every off-diagonal entry has modulus at most \(\mu\). Consequently
\[
         \|z-f\|_\infty\le(\mu/a)\|v\|_1 < 1/\sqrt2 .
\]
The second nearest root must therefore be \(f\) in every coordinate.
This proves uniqueness and recovery. Outside the bound a passing score
check still supplies a tail and a failed check is inconclusive.

For arithmetic over the integers, round the numerators \(B^*t\) and
\(a q+B^*(t-Bq)\). Multiplying by a positive real denominator does
not change the nearest root. Once the panels and coherence have been
checked, a head takes \(O(a^2+ab)\) integer operations. No kernel
basis or linear-programming solve is needed. Direct preprocessing for
the two panel Grams and the column coherence uses
\(O(a^3+a^2b+ab^2)\) operations. At \(d>0\), using
\(u=a/(4h)\) in the preceding probability estimate gives the same
\(1-\exp(-\Omega(N^{17/40}))\) decision guarantee at the guaranteed
every-width split. When \(d=0\), the cross equations fix the tail
already.

In the real conference frame, if the singleton test and the two-round
test both hold, we can decide whether the *whole native frame* extends
without specifying its lower-left panel. After giving a new row's
single imaginary pivot \(j\) the phase \(+i\), its head must be
\(B_{*,j}\) by the imaginary cross equation. Thus the \(b\) columns
of \(B\) supply every head to test, up to row phase. A full completion
uses each pivot once. Decode these \(b\) heads, check their pivots,
and check their mutual Gram. Success gives a full square and failure
excludes every completion of these native rows. This takes
\(O(b(a^2+ab)+b^2N)\) operations after preprocessing, including the
direct final Gram check.

With a known conference pivot, sign rounding gives the weaker sufficient
condition \(2\mu h_{\rm r}<a\). Round off the pivot to the nearest
real sign at each stage and keep the pivot zero. Here every nonzero
entry of \(f-q\) has magnitude two, so
\(\|f-q\|_1=\|f-q\|_2^2/2\le2h_{\rm r}\). The same update is within
distance one of each true off-diagonal sign under the stated inequality.
This is the fast path used by the full conference decoder. Without the
singleton test, a negative answer still excludes only the conference
completion.

## Exact replay

The implementation uses fourth-root exponents for the general test
and literal integer signs for the conference specialization. It checks
orthogonality of both supplied panels. In the complex case it writes
a candidate in the affine space of the cross equations, with \(2d\)
real parameters. The two quantities \(\operatorname{Re}z+\operatorname{Im}z\)
and \(\operatorname{Re}z-\operatorname{Im}z\) convert each diamond
to an ordinary unit box. In both specializations the numerical question
is the same: how small can \(\|v-Wq\|_\infty\) be for rational
\(v,W\)? A primal point \(q\) and a dual vector \(\lambda\) satisfying
\[
 W^{\mathsf T}\lambda=0,\quad \|\lambda\|_1\le1,\quad
 \lambda^{\mathsf T}v=\|v-Wq\|_\infty
\]
certify the exact optimum by Hölder's inequality. The solver checks
these identities with rational arithmetic. If its first simplex call
fails to certify the answer, it repeats the bounded dual calculation
with Bland's finite pivot rule. These practical simplex routines have
exponential worst-case pivot counts. [Implementation](../code/quaternary_tail_lp.py)

At width 30, a specified order-14 Paley head and fourteen signed
Walsh rows of width 16 have \(\mu=2\) and satisfy the strict complex
bound. The solver recovers a prescribed tail with one imaginary pivot.
Separate heads at the same dimensions exhibit an empty relaxation and
a fractional feasible relaxation. Direct enumeration checks all three
decisions. At order 14 the real test recovers an entire conference
matrix from its two upper panels, at parameters where the stronger
singleton test is inconclusive. The tests also include a fractional
point outside the complex bound with an actual root solution and
simulate a defective external solver result. [Replay](../tests/test_quaternary_tail_lp.py)

At width 126, \(a=62\), \(b=64\) and \(\mu=2\) meet the two-round
bound. An exact matching of native signs and Walsh rows, described
below, supplies a prescribed tail with one imaginary entry. The two
integer rounds recover it and exclude a different head. Enumeration
on the two free tail entries confirms the rejection. A separate
width-62 conference frame is excluded by the real two-round test.

## Choosing the native signs and row pairing for proposed rows

One can also reverse the question. Suppose \(k\) proposed full rows
\([e_\ell\mid y_\ell]\) are already mutually perpendicular. Fix the
native left rows \(A_i\) and a pool of \(b_0\ge a\) mutually
perpendicular donor rows \(H_r\). A native right row may be any
unused \(H_r\), multiplied by an allowed row phase. For each demand
and each available donor form the vectors
\[
 t_i=(-\langle A_i,e_\ell\rangle)_{\ell=1}^k,\qquad
 z_r=(\langle H_r,y_\ell\rangle)_{\ell=1}^k,
\]
where the product is linear in the first argument. Choosing donor
\(r\) with phase \(\omega\) works at row \(i\) precisely when
\(\omega z_r=t_i\). This single equation tests the row against all
\(k\) proposals.

Let the allowed phases form a coset \(\omega_0G\) of a subgroup of
the fourth roots, with \(g=|G|\). These alphabets allow any one
fixed phase, either pair of opposite phases, or all four phases.
Group the demands \(t_i\) and the shifted supplies \(\omega_0z_r\)
by their orbits under \(G\). In class \(c\), write \(m_c\) for the
number needed and \(n_c\) for the number available. Let \(m_0\) be
the number of zero demands. There are exactly
\[
                g^{m_0}\prod_c (n_c)_{m_c}
\]
successful assignments, where \((n)_m=n(n-1)\cdots(n-m+1)\) and
\((n)_m=0\) for \(m>n\). Indeed each ordered injection within a
class works. A nonzero vector has exactly one phase taking it to a
specified target, while every phase works at zero. Distinct classes
use disjoint sets of donor rows. The ratio of this count to
\(g^a(b_0)_a\) is the exact success probability of a uniform labeled
injection with independent uniform allowed phases. Sampling the
injection uniformly within each class, and choosing a uniform phase
at each zero, samples directly from the successful assignments.

When \(k=1\), \(A=C+iI\), and the proposed tail is \(f+i\,\mathbf e_j\)
with \(f_j=0\) and signs elsewhere, there is an equivalent integer
test for a real sign head \(e\) and real donor \(H\). The native
row equations after inserting \(B_i=\sigma_iH_r\) say
\(\sigma_i H_{rj}=e_i\) and \(\sigma_i(Hf)_r=-(Ce)_i\). The supply
of each integer \(-H_{rj}(Hf)_r\) must therefore meet its demand
among the \(e_i(Ce)_i\).

The width-30 replay builds such a signed panel directly from the
specified row and all sixteen Walsh donors. Of the
\(171\,399\,494\,762\,496\,000\) ordered injections and sign choices,
\(1\,036\,800\) succeed, giving probability \(1/165\,315\,870\,720\)
under uniform unrestricted sampling. The class sampler constructs a
successful injection in one draw. This matches already proposed rows.
Finding enough mutually orthogonal proposals at a general width is
still required. [Matching and exact count](../code/quaternary_tail_lp.py) ·
[Enumeration and replay](../tests/test_quaternary_tail_lp.py)
