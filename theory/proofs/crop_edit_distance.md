# How many signs must change in a cropped Hadamard matrix?

Let \(A\) be **any** \(n\)-square submatrix of a real Hadamard matrix of order \(N=n+d\), with \(d>0\). For an arbitrary sign square \(Y\) of order \(n\), write \(k\) for its entrywise Hamming distance from \(A\). List its singular values in increasing order and put
\[
 \beta^2=\frac1d\sum_{j=1}^d\sigma_j(Y)^2,\qquad
 F(Y)=\|YY^{\mathsf T}-nI\|_F^2 .
\]
Here and below \(d\le n\) and logarithms are natural. If \(R=n/d^2\to\infty\), then uniformly over the source, its crop and the sign square,
\[
 \frac{k}{n\sqrt d\log R}\ \ge\ \frac{\beta}{\pi\sqrt n}-o(1).       \tag{1}
\]
In particular, every exact Hadamard endpoint has distance at least \((1/\pi-o(1))n\sqrt d\log(n/d^2)\). A finite bound at such an endpoint, valid whenever \(n\ge16\) and \(1\le d\le\sqrt n/4\), is
\[
 k\ \ge\ \frac{n\sqrt d}{4\pi}\log\frac{n}{8d^2}.                \tag{2}
\]
The same proof applies to arbitrary relabelings and sign choices of either matrix. The conclusion is conditional on existence at the target order whenever the endpoint is required to be Hadamard.

The earlier crop bound is \(k\ge(\sqrt{nd}-d)^2/4\) for an exact endpoint. It also gives \(F(Y)\ge(1-o(1))n^2d\) for \(k=o(nd)\) and \(d=o(n)\). Both bounds remain available. In the range \(d=o((\log n)^2)\), the distance in (1) exceeds the older one by a factor tending to infinity. This includes the positive gaps \(d\le(\log n)^{o(1)}\) supplied at every sufficiently large order by the packet grid. For gaps much larger than \((\log n)^2\), the earlier distance bound can be larger. [Earlier crop bound](cropped_core.md) · [Uniform grid](friable_packet_orders.md)

## An estimate after removing the most heavily edited rows

Let \(r_1\ge\cdots\ge r_n\) count the edits on each row, in decreasing order. For each integer \(0\le s\le n-d\) with \(d(d+s)<N\),
\[
 \sum_{i>s}r_i^2\ \ge\
 \frac{[N-d(d+s)]d}{4(d+s)}\bigl(\beta-\sqrt{d+s}\bigr)_+^2.       \tag{3}
\]
The column degrees satisfy the same inequalities, by transposition. Different choices of \(s\) need not give the same subspace.

Remove the \(s\) most edited rows from \(A,Y\), leaving \(A',Y'\). In the parent, let \(C\) consist of its \(d+s\) omitted rows on the \(n\) retained columns, and let \(S\) be those rows on the \(d\) omitted columns. Then
\[
 CC^{\mathsf T}=NI-SS^{\mathsf T},\qquad (A')^{\mathsf T}A'=NI-C^{\mathsf T}C.
\]
The first Gram has least eigenvalue at least \(N-d(d+s)>0\), since \(\|S\|_F^2=d(d+s)\). Hence the projector \(P_0=C^{\mathsf T}(CC^{\mathsf T})^{-1}C\) onto the row space of \(C\) has every diagonal entry at most \((d+s)/(N-d(d+s))\). The numerator is the squared norm of a column of \(C\). Taking the trace using the second Gram gives
\[
 \|A'P_0\|_F^2=N(d+s)-\|C\|_F^2=d(d+s).
\]

Intersect this \((d+s)\)-dimensional row space with the kernel of the \(s\) removed rows of \(Y\). Let \(P\) project onto any \(d\)-dimensional subspace of the intersection. The removed target rows annihilate \(P\), so \(\|Y'P\|_F^2=\|YP\|_F^2\ge d\beta^2\) by the variational characterization of the sum of the bottom \(d\) eigenvalues. Also \(P\preceq P_0\), hence \(\|A'P\|_F^2\le d(d+s)\). The reverse triangle inequality gives the lower bound \(\|(Y'-A')P\|_F\ge\sqrt d\,(\beta-\sqrt{d+s})_+\).

An error row with \(r_i\) changes is a sum of \(r_i\) signed coordinate vectors scaled by two. Each coordinate projects to length at most \(\sqrt{\max_j(P_0)_{jj}}\). The triangle inequality on each surviving row bounds \(\|(Y'-A')P\|_F^2\) by \(4(d+s)\sum_{i>s}r_i^2/(N-d(d+s))\). This proves (3).

## Adding the estimates at different scales

Every nonincreasing sequence of nonnegative row counts satisfies
\[
 \sum_{s=1}^{n-1}\frac{1}{\sqrt s}\Big(\sum_{i>s}r_i^2\Big)^{1/2}
 \ \le\ \frac\pi2\sum_i r_i=\frac\pi2 k.                          \tag{4}
\]
Indeed, write \(r_i=\sum_{m=i}^n(r_m-r_{m+1})\) with \(r_{n+1}=0\). The triangle inequality bounds each tail norm by the corresponding positive mixture of \(\sqrt{(m-s)_+}\). For each \(m\), the decreasing summand gives
\[
 \sum_{1\le s<m}\sqrt{(m-s)/s}\le\int_0^m\sqrt{(m-x)/x}\,dx=\pi m/2.
\]
Summation over \(m\) proves (4).

At an exact endpoint \(\beta=\sqrt n\). For \(d\le s\le\lfloor n/(8d)\rfloor\) under the hypotheses of (2), one has \(N-d(d+s)\ge n/2\), \(d+s\le n/4\), and \(d+s\le2s\). Thus (3) implies \(\sqrt{s}\,(\sum_{i>s}r_i^2)^{1/2}\ge n\sqrt d/8\). Insert this into (4) and use \(\sum_{s=d}^{\lfloor n/(8d)\rfloor}1/s\ge\log(n/(8d^2))\) to obtain (2).

For (1) set \(\omega=\exp(\sqrt{\log R})\). Apply (3) to integers \(\omega d\le s\le n/(\omega d)\). Throughout this range \(d/s\le1/\omega\), \(d(d+s)/n\le1/R+1/\omega\), and \((d+s)/n=o(1)\). The square root of the right side of (3), multiplied by \(\sqrt s\), is at least
\[
 \frac{n\sqrt d}{2}\left(\frac{\beta}{\sqrt n}-o(1)\right).
\]
The error is uniform because \(0\le\beta/\sqrt n\le1\), by the trace of the full target Gram. The harmonic sum over this range is \(\log R-2\sqrt{\log R}+o(1)\). Substitution in (4) proves (1).

## Gram energy and the probability for a uniformly chosen pair

By Cauchy–Schwarz on the smallest \(d\) squared singular values,
\[
 F(Y)\ge d(n-\beta^2)^2 .
\]
Consequently \(k=o(n\sqrt d\log R)\) forces \(F(Y)\ge(1-o(1))n^2d\). The original crop has \(F(A)=(1+o(1))n^2d\) in this range. Indeed its squared singular values are \(N\) except for the \(d\) squared singular values of the deleted \(d\)-square corner, all at most \(d^2=o(n)\). A fixed reduction \(F(Y)\le(1-\delta)n^2d\), \(0<\delta\le1\), therefore requires
\[
 k\ge\left(\frac{\sqrt{1-\sqrt{1-\delta}}}{\pi}-o(1)\right)n\sqrt d\log R .
\]

For a random full sign square \(Y\), choose one of the two axes fairly and an unordered pair of distinct labels uniformly. Write \(p\) for the probability of nonzero inner product, including the randomness of \(Y\). Every non-Hadamard sign square has at least \(n\) failed pairs on the two axes combined. Thus \(\Pr(Y\text{ is Hadamard})\ge[1-(n-1)p]_+\). If \(B(n,d)\) denotes the right side of (2), then
\[
 \mathbb E\operatorname{dist}(Y,A)\ \ge\ B(n,d)[1-(n-1)p]_+ .
\]
This also holds for a random crop at a fixed gap, even if \(Y\) depends on the crop. A hard upper bound on edits strictly smaller than \(B(n,d)\) rules out \(p<1/(n-1)\) for that law. [Mixed-pair threshold](gram_pair_threshold.md)

There is no matching upper bound here for an exact endpoint. The existing biased matching walk takes \(O(d\sqrt n)\) steps of two changes per row and reaches a sign square with all singular values \((1+o(1))\sqrt n\) with high probability for the subpower gaps used there. Its total edit budget of \(O(n^{3/2}d)\) is larger. At the level of estimate (3) alone, a decreasing count profile proportional to \(n\sqrt d/(s+d)\) has the required tail-square scale and total of logarithmic order. Turning such a profile into compatible sign changes on both axes remains open. [Existing conditioning result](biased_matching_walk.md)

## Which exact directions can a diffusion keep?

Write \(C\) for the deleted rows on the retained columns, \(V=\ker C\),
and \(\lambda=\sqrt{n/(n+d)}\). On \(V\) the rescaled crop \(\lambda A\)
has squared singular value \(n\). For \(0<d<2\sqrt n+1\) the scalar
\(\lambda\) is irrational. Indeed two distinct integers with a common
squarefree part \(s\), the smaller equal to \(n=su^2\), differ by
at least \(s(2u+1)\ge2\sqrt n+1\).

For any ordinary order-\(n\) Hadamard matrix \(Y\), let \(h\) be the
dimension of the subspace of \(V\) on which \(Yx=\lambda Ax\).
The equations \(Cx=0,\ (Y-\lambda A)x=0\) have coefficients in
\(\mathbb Q(\lambda)\). Conjugating their minors gives the same nullity
for \(Cx=0,\ (Y+\lambda A)x=0\). These two real subspaces are
perpendicular. For one vector from each, the inner product of their
images under \(Y\) is both \(n\langle x,y\rangle\) and
\(-\lambda^2\langle Ax,Ay\rangle=-n\langle x,y\rangle\).
If \(k\) signs differ between \(A,Y\), this gives
\[
  2h\le\dim V,\qquad
  4nh\le\|Y-\lambda A\|_F^2=n^2(1-\lambda)^2+4\lambda k .
\]
The second inequality follows by testing the difference on an
orthonormal basis of the space with the negative sign. Thus even a
Hadamard matrix allowed to differ from the crop in \(o(n^2)\) places
can preserve its *action* on only \(o(n)\) of these directions at
the small gaps above.

There is a lower bound on motion even when a drift can rotate all of
them. Let \(P_V\) be the projector onto \(V\). The contribution of
\(V^\perp\) to the squared norm of \(Y-\lambda A\) is at most \(4nd\),
by its dimension and the operator norm bound \(2\sqrt n\).
Consequently for \(d=(\log n)^{o(1)}\), (1) implies
\[
  \|(Y-\lambda A)P_V\|_F^2\ \ge\
                  (4/\pi-o(1))n\sqrt d\log(n/d^2).
\]
This quantifies the change required on the originally saturated
directions, in addition to changes on the \(d\) deficient directions.
Continuously rotating a saturated action can preserve both Gram
matrices. A bounded martingale obeying the cap instead fixes that
action, by the conditional variance identity on each saturated vector.

## How many independent changes does a crop require?

Write the donor as \(\left(\begin{smallmatrix}A&B\\ C&D\end{smallmatrix}\right)\),
with \(D\) of order \(d\) and \(0<d\le n\). Every real matrix \(Y\) with
\(Y^{\mathsf T}Y=nI\) satisfies
\[
                       \operatorname{rank}(Y-A)\ge n-d .
\]
Indeed \(A^{\mathsf T}A=(n+d)I-C^{\mathsf T}C\). On \(\ker C\) a
nonzero vector has a strictly larger image norm under \(A\) than
under \(Y\). Thus \(C\) is injective on \(\ker(Y-A)\), so the latter
has dimension at most \(d\). In particular an exact sign repair must
change entries at \(n-d\) positions in distinct rows and distinct
columns. A nonzero minor of that size supplies the matching.

The bound is sharp over the reals whenever \(d^2<n\) and \(d\le n/2\).
The singular values of \(A\) consist of \(n-d\) copies of
\(\sqrt{n+d}\) and the \(d\) singular values of \(D\), all at most
\(d\). Thus the quadratic form \(A^{\mathsf T}A-nI\) has \(n-d\)
positive directions and \(d\) negative ones. Pair each negative
eigenvector with a different positive one. In each pair choose a
nonzero linear combination on which the form vanishes. Their span
has dimension \(d\), and there \(A/\sqrt n\) preserves all inner
products. Extend the isometry to the whole space and multiply by
\(\sqrt n\). It agrees with \(A\) on this span.
[Complementary singular values](prescribed_hadamard_corner.md#the-complementary-square)

At every sufficiently large \(4\mid n\), the donor and the crop can
be chosen so equality is attained by a **rational** square preserving
\(d\) specified full sign rows and \(d\) specified full sign columns
of \(A\). Use the nearby Hadamard orders \(d\) and \(n+d\) from the
prescribed-corner construction, where \(d=(\log n)^{o(1)}\) and all
projective sign patterns occur among the rows of \(B\) and among the
columns of \(C\). Choose a row set \(I\) of size \(d\) for which the
rows of \(B\) are the rows of an order-\(d\) Hadamard matrix up to
sign. Independently choose \(d\) columns \(J\) of \(C\) in the same
way. Then the rows \(A_{I,:}\) are mutually perpendicular and so are
the columns \(A_{:,J}\). The intersections agree by construction.
The rational isometry extension for prescribed rows and columns
gives \(Y^{\mathsf T}Y=nI\) with all these lines unchanged. Keeping
the \(d\) columns gives \(\operatorname{rank}(Y-A)\le n-d\), hence
equality. The change on the remaining \((n-d)\)-square is invertible.
Whether the rational completion can have sign entries throughout
that square at every such order remains open.
[Pattern supply](prescribed_hadamard_corner.md#prescribing-the-corner-on-both-axes) ·
[Rational isometry extension](gram_leverage_pair_probability.md#preserving-complete-sign-rows-and-columns-in-a-rational-square)

For comparison, the least squared Frobenius change over real \(Y\)
of Gram \(nI\) is
\[
 (n-d)(\sqrt{n+d}-\sqrt n)^2+
       \sum_{j=1}^{d}(\sigma_j(D)-\sqrt n)^2 .
\]
To see this, use the left and right singular bases of \(A\).
The trace pairing with \(Y\) is at most \(\sqrt n\sum_j\sigma_j(A)\),
since each diagonal entry of an orthogonal matrix is at most one.
Taking the identity in these bases attains the bound. As
\(\sum_j\sigma_j(D)^2=d^2\), Cauchy–Schwarz bounds
\(\sum_j\sigma_j(D)\) by \(d\sqrt d\), with equality for a Hadamard
corner. Dividing by four therefore gives any exact sign endpoint
the edit lower bound
\[
  \frac{(n-d)(\sqrt{n+d}-\sqrt n)^2+d(\sqrt n-\sqrt d)^2}{4}.
\]
The logarithmic bound (1) above is stronger at the small gaps used here.

## Uniformly sampling edit locations at this scale

Suppose \(d=(\log n)^{o(1)}\) and choose a uniformly random \(k\)-subset of the \(n^2\) cells to flip, with \(k\le C n\sqrt d\log n\) for a fixed \(C\). Uniformly in the crop,
\[
 \Pr(Y\text{ is Hadamard})\le \exp\bigl(-c_C n\sqrt d(\log n)^2\bigr)
\]
for all sufficiently large \(n\), with \(c_C>0\). The law in this statement samples supports without looking at the parent signs.

To see this, consider the necessary degree profile of an exact endpoint. Let \(m=\lfloor\sqrt n\rfloor\). Apply the lower estimate in the proof of (1) only for \(d\exp(\sqrt{\log(n/d^2)})\le s\le n^{1/3}\). Its sum after division by \(s\) is at least \((1/6-o(1))n\sqrt d\log n\). In the left side of (4), the contribution from coordinates beyond \(m\) on this range is at most \(2n^{1/6}\|(r_i)_{i>m}\|_2\le2n^{1/6}k/\sqrt m=o(n\sqrt d\log n)\), since \(r_{m+1}\le k/m\). Apply (4) to the sequence stopped at \(m\). The \(m\) most heavily edited rows must contain at least \((1/(3\pi)-o(1))n\sqrt d\log n\) edits. The same conclusion holds for the \(m\) most heavily edited columns.

Put \(u=\lceil n\sqrt d\log n/(4\pi)\rceil\). For any prescribed set of \(m\) rows, the probability that at least \(u\) of the sampled edits land there is at most \(\binom ku(m/n)^u\le(ekm/(nu))^u\) when \(k\ge u\), and is zero otherwise. This follows by considering every choice of \(u\) distinct draws and sampling them without replacement. The ratio \(ekm/(nu)\) is \(O_C(n^{-1/2})\). Taking a union bound over the \(\binom nm\) possible row sets proves the claim. This estimate pertains to the uniform-mask model. A rule that coordinates the edits with the parent matrix requires a separate success argument.

## Orthogonal row groups at the minimum edit cost

Let \(H\) be any real Hadamard matrix of order \(N=n+d\). Fix any
\(n\)-square crop, where \(4\mid n\), \(4\mid d\), \(d>0\), and
\(d=o(\log n)\) as \(n\) tends to infinity. Put \(\lambda=d/4\).
The short-interval theorem supplies such a positive gap at every
sufficiently large admissible order. The assertions below apply to
every choice of deleted rows and columns at the stated gap.

* On the row axis one can partition \(n-o(n)\) rows into groups of
  size \(g=(1-o(1))\log_2 n\). Exactly \(\lambda\) changes per group
  member make all the rows within each group mutually orthogonal.
* One can instead act on both axes. Match disjoint groups of \(g\)
  retained rows with disjoint groups of \(g\) retained columns, using
  \(n-o(n)\) indices on each axis. Here \(g\) is a multiple of
  \(\lambda\) and is again \((1-o(1))\log_2 n\). Each group consists
  of \(g/\lambda\) subsets of size \(\lambda\). Within a group, every
  pair from different subsets becomes orthogonal. The edit count is
  exactly \(\lambda\) in every active row and column.

In each case \(d/4\) is the minimum *average* number of changes per
group member needed for the stated internal row equations, even if
all retained coordinates may be used. The same minimum holds for
columns in the second assertion.

### Finding prescribed sign patterns in an arbitrary row and column pool

Let \(T,U\) be subsets of the row and column labels of \(H\), with
\(K=|T|\), \(S=|U|\) and \(Q=KS/N\). The following sufficient threshold
will also specify the size of the groups. Suppose \(g\) is sufficiently
large and \(Q\ge\max(g^{10},g^4 2^g)\). For any list of at most \(g\)
distinct prescribed sign vectors of length \(g\), one can choose
\(g\) distinct ordered rows of \(T\) so that every listed word occurs
at least \(g\) times among the columns of \(U\) restricted to these rows.

To prove this, draw \(g\) rows independently and uniformly from \(T\),
initially allowing repetitions. For \(j,l\in U\), write
\[
 u_j=K^{-1}\sum_{i\in T}H_{ij},\qquad
 \rho_{jl}=K^{-1}\sum_{i\in T}H_{ij}H_{il}.
\]
The averages of \(u_j^2\) and \(\rho_{jl}^2\), over their respective
index sets, are at most \(1/Q\). For the first inequality apply
\(\|H^{\mathsf T}\|_{\rm op}=\sqrt N\) to the indicator of \(T\).
For the second, set \(V=H_{T,U}\). Then
\(\|V^{\mathsf T}V\|_F^2\le\|V\|_{\rm op}^2\|V\|_F^2\le NKS\).
Discard the columns with \(|u_j|>g^{-4}\). The remaining set \(U'\)
has size at least \((1-g^8/Q)S\).

Fix a word \(v\). The chance a column \(j\in U'\) spells this word
is \(2^{-g}\prod_i(1+v_i u_j)=(1+O(g^{-3}))2^{-g}\), uniformly in
\(v\). If \(Z\) counts its occurrences on \(U'\), then
\(\mathbb EZ=(1+O(g^{-3}))|U'|2^{-g}\). The chance that columns
\(j,l\) both spell \(v\) is
\[
  4^{-g}\prod_{i=1}^g(1+v_i(u_j+u_l)+\rho_{jl})
   \le (1+O(g^{-3}))4^{-g}(1+|\rho_{jl}|)^g .
\]
For \(0\le t\le1\) the binomial expansion gives
\((1+t)^g\le 1+gt+2^g t^2\). On \(U'\times U'\) the averages of
\(|\rho_{jl}|\) and \(\rho_{jl}^2\) are \(O(Q^{-1/2})\) and
\(O(Q^{-1})\), respectively. Subtracting the squared mean yields
\[
 \frac{\operatorname{Var}Z}{(\mathbb EZ)^2}
        =O(g^{-3}+g/\sqrt Q+2^g/Q)=O(g^{-3}).
\]
Since \(S\ge Q\), half the mean exceeds \(g\). Chebyshev's inequality
and a union bound over the list give failure probability \(O(g^{-2})\).
The chance of a repeated row is at most \(g(g-1)/(2K)=o(1)\), since
\(K\ge Q\). Thus a single ordered set of distinct rows works.

### Packing the edits

Divide the unused retained rows by their exact words on the \(d\)
deleted columns. There are at most \(2^d\) classes. Divide unused
retained columns by their words on the deleted rows in the same way.
With \(a\) unused indices on each axis, take a largest class on each
side. These pools give \(Q\ge a^2/(4^dN)\). For the row-only assertion
use every retained column in every round, so the same lower bound
holds when \(a\) is the number of unused rows.

For explicit parameters, let \(a_0=\lceil N\exp(-\sqrt{(d+1)\log N})\rceil\)
and \(Q_0=a_0^2/(4^dN)\). Then \(a_0=o(n)\) and \(Q_0=N^{1-o(1)}\).
Start with \(g=\lfloor\log_2 Q_0-5\log_2\log N\rfloor\).
For the two-axis construction round \(g\) down to a multiple of
\(\lambda\). Both values are \((1-o(1))\log_2 n\), satisfy the pool
threshold for \(a\ge a_0\), and exceed \(\lambda\) for large \(n\).

For the first assertion ask for the \(g\) words with one minus sign
and all other signs plus. For each row choose \(\lambda\) distinct
columns bearing its word and turn its minus signs to plus. Every chosen
column belongs to the retained crop. The columns for different rows
in this group are disjoint, and later groups act on other rows. Since
the deleted signs agree throughout a group, the cropped Hamming distance
of a pair started at \(N/2\). It falls by \(2\lambda=d/2\), giving
distance \(n/2\).

For the second assertion, partition the \(g\) places in the prescribed
word into subsets of size \(\lambda\). For each subset prescribe a word
which is negative on that subset and positive elsewhere. Choose
\(\lambda\) distinct column occurrences of each word. The selected
square equals \(J_g-2\operatorname{diag}(J_\lambda,\ldots,J_\lambda)\)
after ordering. Replace this entire square by \(J_g\). Each active
row and column changes \(\lambda\) entries. A pair in different subsets
loses exactly \(2\lambda\) differences. Its deleted signs were identical,
on either axis, so its new inner product is zero. A pair of distinct
indices in the same subset keeps Hamming distance \(N/2\) and has
inner product \(-d\). Discard these \(g\) row and column labels before
the next round. Stopping when \(a<a_0\) leaves \(o(n)\) unused indices.

For optimality, let \(e_i\) be the number of changed entries on row
\(i\). Each required pair has initial distance \(N/2\), and hence
\(e_i+e_j\ge d/2\) is necessary for its final distance to be \(n/2\).
The graph of required pairs has the same positive degree at every
group member: \(g-1\) in the first construction and \(g-\lambda\) in
the second. Summing the inequalities gives average cost at least
\(d/4\). The two-axis packing enforces \((1-o(1))n\log_2 n\) local
orthogonality equations across both axes combined. It gives no condition
on pairs from different groups. At these gaps its total budget of at
most \(nd/4\) is below the full-matrix lower bound (1).

### A limit on the number of rows sharing one column rule

Suppose an exact repair applies one common rule to \(k\) donor rows:
for each retained column, the output sign is an arbitrary function
of the input sign, the same function for all \(k\) rows. Columns may
use different functions. Functions on two signs are signed identities
or constants. Include all deleted columns and the retained columns
with constant function in a set \(D\), of size \(L\). Every pair loses
exactly its distance on \(D\), so the donor rows restricted to \(D\)
have pairwise Hamming distance \(d/2\). This reasoning only needs
the \(k\) output rows to be mutually orthogonal.

Their Gram on \(D\) is \(dI+(L-d)J\), hence \(L\ge k-1\).
Writing \(c_j\) for the full donor column sum on the selected rows gives
\(\sum_j c_j^2=Nk\). Counting their disagreeing pairs on \(D\) gives
\[
                 L=d(1-1/k)+k^{-2}\sum_{j\in D}c_j^2
                       \le d(1-1/k)+N/k .
\]
For every gap this implies
\(k\le(d+1+\sqrt{(d-1)^2+4N})/2\).

There is a sharper bound when \(d=o(\log n)\). Negate columns of the
restricted donor words so their first word is positive. The other
\(k-1\) negative supports have size \(w=d/2\) and pairwise intersections
of size \(\lambda=d/4\). If \(k-2>w\binom{w}{\lambda}\), fix one support.
More than \(w\) others have the same intersection with it, of
size \(\lambda\). Their complements to this intersection are pairwise
disjoint. Any support missing one of the common points would have to
meet all these disjoint sets, exceeding its size \(w\). Thus all the
supports share these \(\lambda\) points and are disjoint off them.
Precisely \(k\lambda\) columns of \(D\) now have a single exceptional
sign across the \(k\) rows, each with squared column sum \((k-2)^2\).
Parseval therefore gives \(k\le2+2\sqrt{N/d}\). If the counting
hypothesis fails then \(k\le2+w\binom{w}{\lambda}=N^{o(1)}\), which
already satisfies the same bound for all sufficiently large \(n\).
Thus a full repair of a short-gap crop needs \(\Omega(\sqrt{nd})\)
distinct row rules. Rules determined only by the \(d\) deleted signs
supply at most \(2^d=n^{o(1)}\).

## Binary rank of the edit mask at orders four modulo eight

Let \(n\equiv4\bmod8\), let \(A\) be an \(n\)-square crop of an
order-\(N=n+d\) Hadamard matrix \(H\), and suppose \(Y\) is Hadamard
of order \(n\). Let \(E_{ij}=1\) if \(A_{ij}\ne Y_{ij}\) and zero
otherwise. Write \(r(H)\) for the binary rank of the negative-entry
mask after normalizing a row and a column to be positive. Then
\[
       \operatorname{rank}_{\mathbb F_2} E\ \ge\ n-2-r(H).
                                                               \tag{6}
\]
This holds for every alignment, including independent row and column
permutations, sign changes, and transposition on either side.

To see the invariance, encode signs by their negative-entry bits \(C\).
With row \(i_0\) and column \(j_0\) as anchors, the normalized bits are
\[
  C_{ij}+C_{i j_0}+C_{i_0 j}+C_{i_0 j_0}\pmod2.
\]
Deleting the zero anchor row and column represents the restriction of
the bilinear form \(C\) to even-parity vectors on both axes, in the
bases of differences with the anchors. Its rank is independent of the
anchors. Cropping restricts to smaller subspaces, and applying the
same operation to \(E\) cannot increase its rank.

For a normalized Hadamard matrix of order \(4h\), the negative mask
\(B\) on its \(4h-1\) nonanchor coordinates has row and column weight
\(2h\). Distinct rows meet in \(h\) sites. If \(h\) is odd,
\(BB^{\mathsf T}=I+J\) over \(\mathbb F_2\), of rank \(4h-2\).
Because \(B\mathbf1=0\), this gives \(r(Y)=n-2\). Subadditivity of
rank on the normalized masks now proves (6). If \(8\mid N\), the
donor instead has \(BB^{\mathsf T}=0\). Its row space lies in the
even-parity subspace of the \(N-1\) nonanchor coordinates. The
ordinary dot product is nondegenerate there, since its orthogonal
complement is spanned by the odd-weight all-one vector. The totally
isotropic row space therefore has dimension at most \((N-2)/2\).
For every such donor, (6) gives the lower bound \((n-d)/2-1\).
[Related rank bound for subsets of orthogonal rows](binary_rank_two_panel.md)

The short-interval theorem also supplies donors arbitrarily close on
the logarithmic scale with retained dyadic structure. For example, take
\(t=2^{\lceil\sqrt{\log\log n}\rceil}\) and apply the theorem at
\(n/t\), giving an order \(h>n/t\) at distance \((\log n)^{o(1)}\).
Choose the donor \(H=W_t\otimes H_h\), where \(W_t\) is the Walsh
matrix of order \(t\). Thus \(N=th>n\) and
\(d=t(h-n/t)=(\log n)^{o(1)}\). The binary mask of the normalized
tensor product is the sum of the two factor masks, each constant on
the other factor. Since Walsh bits are the dot products of binary
labels, \(r(H)\le\log_2 t+r(H_h)\le \log_2 t+h=o(n)\).
This particular choice forces edit rank at least \(n-o(n)\). The
tensor factor is introduced here by doubling the smaller donor.
[Short-interval theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Each sign flip on a row-set times a column-set adds one binary
rank-one mask. Consequently at least \(\max(0,n-2-r(H))\) such
flips are necessary, even when their rectangles overlap.

There is a separate bound on the entries one can leave together in
an unchanged rectangle. It holds at any two distinct orders
\(N=n+d>n\). Suppose the matrices share an \(a\)-by-\(b\) block
\(C\). The smaller matrix gives \(CC^{\mathsf T}\preceq nI_a\).
In the larger matrix the other \(N-b\) columns on these rows have Gram
\(NI_a-CC^{\mathsf T}\succeq dI_a\), of rank \(a\). Hence
\(a+b\le N\). At most \(d\) entire retained rows or columns can
agree, and a common square has side at most \(\lfloor(n+d)/2\rfloor\).
These estimates constrain the shape of the edits. The earlier
Hamming bounds count individual edited entries.

## The distribution of pair errors in a short-gap crop

For every sufficiently large \(4\mid n\) there is an \(n\)-square
sign matrix \(A\) with the following simultaneous properties. Write
\(G=AA^{\mathsf T}-nI\), and use the same statements for
\(A^{\mathsf T}A-nI\). Its squared operator norm before subtracting
\(nI\) is \(N=n+d\), where \(d\to\infty\) and
\(d=(\log n)^{o(1)}\). Every off-diagonal error has magnitude at
most \(d\). Nevertheless, for every fixed \(0<p<1\),
\[
     \sup_{1\le i\le n}\frac1n\sum_{j\ne i}|G_{ij}|^p=O_p(1).
\]
The construction also gives explicit bounds for each row quantile.

Take \(w=\lceil\sqrt{\log\log n}\rceil\), \(t=2^w\), and choose a
Hadamard order \(h>n/t+1\) by the short-interval theorem. Its
explicit gap bound gives \(t<d=th-n\le t^{1+o(1)}\): the logarithm
of the gap bound at \(n/t+1\) is \(2^{O(\sqrt{\log\log\log n})}=o(w)\).
Use the donor \(H_h\otimes W_t\), indexing Walsh coordinates by
the binary digits of \(0,\ldots,t-1\). On each axis delete \(d\)
indices as full Walsh fibers followed by an initial segment of one
more fiber. For two distinct surviving rows, the error is the negative
inner product on the deleted columns. The full donor bounds the
squared operator norm by \(N\), and the \(n-d\) surviving directions
perpendicular to the deleted rows attain \(N\).
[Short-interval bound](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Fix \(1\le k\le w\). If the two Walsh row labels differ on their
lowest \(k\) bits, their product character sums to zero on every
aligned block of \(2^k\) deleted columns. The outer labels contribute
only a constant sign on such a block. Writing \(r_k=d\bmod2^k\),
the last incomplete block contributes at most
\(\min(r_k,2^k-r_k)=\operatorname{dist}(n,2^k\mathbb Z)\) in
absolute value, also by summing the complement in that block.
Thus each row has at most \(N/2^k\) exceptional labels for this
bound. For \(k=2\), at least \(n-N/4\) entries have zero error.
More generally, for \(1\le x\le t/2\), choosing the largest
power \(2^k\le2x\) bounds the fraction with \(|G_{ij}|>x\) by
\(N/(nx)\). The transpose has the same bounds.

For a row whose partner first differs at bit \(j\), counting from
zero, the error is at most \(2^j\), and the full donor has
\(N/2^{j+1}\) such partners. Equal Walsh labels have \(N/t\)
partners and off-diagonal error at most \(d\). Consequently the
fractional moment above is at most
\[
 \frac{N}{n}\left(\frac{1}{2(1-2^{p-1})}+\frac{d^p}{t}\right).
\]
The second term in parentheses tends to zero for each fixed \(p<1\).

There are limits to what deletion can do. In **any** \(n\)-square
crop of an order-\(N=n+d\) Hadamard matrix, each row has a word on
the \(d\) deleted sites. There are at most \(K=2^{d-1}\) such words
up to sign. If \(n>K\), at least \(n(n-K)/(2K)\) unordered pairs
are in the same class, by the sum of squared class sizes. Every such
pair attains \(|G_{ij}|=d\). Moreover, for every retained row \(i\),
\[
    Nd-(d+1)d^2
          \ \le\ \sum_{j\ne i}G_{ij}^2\ \le\ Nd-d^2.
\]
Indeed the sum on all \(N\) donor rows of the squared inner products
of their deleted words with row \(i\)'s deleted word equals \(Nd\),
by orthogonality of the deleted columns. Remove the self-term \(d^2\)
and at most \(d\) more terms bounded by \(d^2\). Thus at these short
gaps every row has root-mean-square error \((1+o(1))\sqrt d\).
In particular a raw crop has no row orthogonal to all the others.
An exact normalized margin repair with worst error \(O(d)\) is
available separately. Its errors have a different distribution.
[Fixed-margin crop repair](nearest_margin_crop.md)

The first absolute moment already behaves differently from the
fractional moments. Let \(r=d\bmod t\) and
\[
       L(r)=\frac1t\sum_{u\in\mathbb F_2^w}
                    \left|\sum_{0\le x<r}(-1)^{u\cdot x}\right|.
\]
Every nonzero Walsh difference occurs \(h\) times before removing
the \(d\) donor rows. The outer sign does not affect its magnitude.
Hence the first absolute moment of **each** surviving row is at least
\((N/n)(L(r)-r/t)-d^2/n\). The same holds for columns. If
\(r=2^j+s\), \(0\le s<2^j\), then
\[
                      L(r)=1+L(s)-s/2^j,\qquad L(0)=0 .
\]
In fact the first \(2^j\) summands cancel unless the lowest \(j\)
character bits are zero. On those characters the average of the
absolute values \(2^j\pm s\) is \(2^j\), replacing the previous
contribution \(s/2^j\) by one. For \(r=4+4^2+\cdots+4^a<t\) with
\(a=\lfloor(w-1)/2\rfloor\), the recurrence gives \(L(r)\ge2a/3\).
There are arbitrarily large \(n\equiv-r\bmod t\) with the indicated
value of \(w\), since the interval producing each \(w\) contains
all residue classes modulo \(t\). Thus this prefix choice can incur
mean absolute error of order at least \(\log t\).

Even choosing the last \(r\) sites freely inside that single Walsh
fiber cannot give a constant mean at every size. The same lower
bound applies with \(L(r)\) replaced by the normalized Fourier
norm of the chosen set's indicator. Green and Sanders prove that
a Boolean function on \(\mathbb F_2^w\) of Fourier norm at most \(M\)
is a signed sum of at most \(C(M)\) subgroup indicators. Thus its
cardinality is a signed sum of at most \(C(M)\) powers of two.
For fixed \(M\), only \(O_M((w+1)^{C(M)})\) cardinalities have this
description, while there are \(2^{w-2}\) possible remainders divisible
by four. This obstruction concerns the choice of one partial Walsh
fiber. A uniform first-moment bound for other sign squares with
exact margins remains open here.
[Green and Sanders, Theorem 1.3](https://arxiv.org/abs/math/0605524)

### Exact margins with a bound on the fraction of large errors

The same crop can be repaired so that its positive border is
perpendicular to every other row and column. The maximum off-diagonal
error stays \(O(d)\), and on each axis the fraction of all ordered
off-diagonal pairs with error greater than \(x\) in absolute value is
\(O(1/x)\) for \(1\le x\le t\). This fraction averages over all
pairs. The preceding unrepaired bound applies to each row separately.

First bound the absolute mean in each row of the raw crop from above.
Put \(a=\lfloor d/t\rfloor\). At equal Walsh labels the deleted inner
product has the form \(t\sum_{\ell=1}^a H_{u\ell}H_{v\ell}\) plus
a term of magnitude at most \(r=d\bmod t\). Over all \(h\) outer
row labels \(v\), the sum over \(\ell\) has mean square \(a\), by
orthogonality of those \(a\) columns. Adding the unequal Walsh labels
gives row average at most \((N/n)(L(r)+\sqrt a)\); the same bound
holds on the other axis. The recursion for \(L\) gives \(L(r)\le w\).
Set \(M=1+w+\sqrt a\), so that \(M/\sqrt d\to0\).

Choose any row and column and make both positive by sign changes. In the
binary core let \(e_i\) denote a line's absolute count discrepancy
from \(n/2-1\). It is half the magnitude of the signed row or column
sum after normalization, hence half the magnitude of its original dot
product with the corresponding anchor. On each axis the total of the
\(e_i\) is \(O(nM)\), their maximum is at most \(d/2\), and the
previous fractional-moment bound gives \(\sum_i\sqrt{e_i}=O(n)\).

Reserve \(s=\lceil nM/d\rceil\) nonanchor rows and as many nonanchor
columns, so \(d+\log n=o(s)\) and \(s=o(n)\). Choose them so every
row has at least \(s/3\) entries of each sign on the reserved columns
and every column has the corresponding counts on the reserved rows,
in both cases excluding the anchors. Require also that for any two
distinct nonanchor columns at least \(s/8\) reserved rows have signs
\((+,-)\) in the indicated order. These choices exist by sampling
each set uniformly: all single-sign populations are \(n/2+O(d)\)
and the two-sign populations are \(n/4+O(d)\), by the two column sums
and their dot product. Sampling without replacement has exponentially
small lower tails in \(s\), which permits a union bound over the
\(O(n^2)\) tests.

Correct each unreserved core row with exactly \(e_i\) flips on
reserved columns. Spread the flips with load \(O(nM/s)=O(d)\) per
reserved column: a cap eight times the total row demand divided by
\(s\), rounded up, leaves at most \(s/8\) saturated columns.
Each row can still use enough distinct columns of the correct sign.
Correct the unreserved columns in the same way using only reserved
rows. The two operations occupy disjoint rectangles. Inside the
reserved square the remaining row and column discrepancies now have
size at most \(D=O(d)\), and their signed totals agree.

Inside that square first correct the rows, bounding the load of each
column by \(8D+1\) by the same cap. Then transfer one positive entry
at a time from a surplus column to a deficit column by exchanging
\((+,-)\) in one row. Each column needs \(O(D)\) changes in this
step. Its changes in both steps together exclude only \(O(D)\)
originally eligible rows for any column pair. Since \(s/8\) were
eligible, a cap of a sufficiently large constant times \(D+1\)
transfers per row also suffices: the total number of transfers is
\(O(s(D+1))\). These operations give all the required margins.

Write the resulting sign square as \(A+E\) with \(A\) now normalized.
Every unreserved line changes in exactly \(e_i\) places. Every
reserved line changes in \(O(d)\) places. Thus on each axis the edit
degrees \(f_i\) have maximum \(O(d)\) and
\[
   \frac1n\sum_i\sqrt{f_i}
       =O\!\left(1+\frac{s\sqrt d}{n}\right)=O(1).
\]
The maximum Gram error is \(O(d)\) by the linewise edit bound. For
the sum of absolute changes, the \(i\)-th row of \(EA^{\mathsf T}\)
has Euclidean norm at most \(2\sqrt{N f_i}\). Cauchy–Schwarz gives
\(n^{-2}\sum_{ij}|(EA^{\mathsf T})_{ij}|=O(1)\), and its transpose
has the same bound. Also \(n^{-2}\sum_{ij}|(EE^{\mathsf T})_{ij}|
\le4n^{-2}\sum_j f_j^2=O(d^2/n)\) using the column degrees.
The mean absolute change of Gram entries is consequently \(O(1)\)
on both axes. Apply Markov's inequality at \(x/2\) to this change
and the bound at \(x/2\) to the raw crop. This proves the asserted
fraction, while the logarithmic lower examples retain a diverging
absolute mean even after this repair.

## How many donor columns must enter a change of order?

Let \(H\) be any real Hadamard matrix of order \(N=n+d\), with \(d>0\).
Retain the same \(n\) rows in all \(N\) columns, writing \(A\) for the
retained matrix and \(E\) for the \(d\) deleted rows. We allow arbitrary
real linear combinations of the columns of \(A\); coefficients and
supports may be chosen separately for each target column.

Suppose \(k\ge1\) and
\[
                             2d\,k^{k+1}<N.
\]
Among any mutually perpendicular sign columns of length \(n\), **at
most \(d\)** can be represented using at most \(k\) columns of \(A\)
apiece. In particular, if there is a Hadamard matrix of order \(n\),
at least \(n-d\) of its columns require more than \(k\) donor columns
in every representation. The row selection and donor are arbitrary.
As \(N/d\to\infty\), one may take
\(k=\lfloor\log(N/d)/\log\log(N/d)\rfloor\) for all sufficiently
large \(N/d\). At the short-interval donor gaps this is
\((1-o(1))\log n/\log\log n\).

To prove the bound, write a represented sign column as \(y=Aa\)
with support \(I\) of size \(s\le k\). Since
\[
 A_I^{\mathsf T}A_I=NI_s-E_I^{\mathsf T}E_I,\qquad
                         \|E_I\|_F^2=ds,
\]
the restricted columns are independent. Select a nonsingular
\(s\)-row minor of \(A_I\). Solving on it gives the nonzero entries
of \(a\) a common positive integer denominator at most
\(s^{s/2}\le k^{k/2}\), by Cramer's rule and Hadamard's determinant
bound. Also \(\|a\|^2\le n/(N-dk)\le2\), since \(N>2dk\).
From \(N\|a\|^2=n+\|Ea\|^2\) and
\(\|Ea\|^2\le dk\|a\|^2\) we obtain
\[
                  \big|\|a\|^2-1\big|\le 2dk/N < k^{-k}.
\]
The squared norm has denominator at most \(k^k\), so it equals one.

For a second such column \(Ab\) perpendicular to \(Aa\),
\(N(a\cdot b)=(Ea)\cdot(Eb)\). Both coefficient vectors have norm
one, so \(|a\cdot b|\le dk/N<k^{-k}\). The two denominators may
differ, but their product is at most \(k^k\). Thus \(a\cdot b=0\).
Collecting the coefficient vectors as the columns of \(Q\) gives
\(Q^{\mathsf T}Q=I\) and consequently
\[
                         (EQ)^{\mathsf T}(EQ)=dI.
\]
The \(d\) omitted coordinates must carry as many nonzero perpendicular
vectors as there are represented columns. This proves the claim.
The count \(d\) is attained for Walsh donors: delete the rows indexed
by a subgroup of size \(d\) and take one column for each of its \(d\)
characters, extending each character to the ambient binary group.
The selected columns restricted to those rows have Gram \(dI\), so
the retained parts have Gram \(nI\). Each uses one donor column.

There is also a denominator test without a restriction on support.
Suppose \(Y=AQ\) has \(t\) perpendicular sign columns and \(DQ\) is
integral for a common positive integer \(D\). If \(t>d\), the identity
\[
                NQ^{\mathsf T}Q=nI_t+(EQ)^{\mathsf T}(EQ)
\]
shows that \(D^2n/N\) is an eigenvalue of the integral matrix
\((DQ)^{\mathsf T}(DQ)\), by taking a nonzero vector in the kernel
of \(EQ\). A rational eigenvalue of an integral matrix is an integer.
It follows that \(N/\gcd(N,d)\) divides \(D^2\). These restrictions
apply to synthesis from a particular larger matrix. They do not
exclude an independently constructed matrix at the target order.
