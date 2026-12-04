# Balancing the free entries of two orthogonal sign frames

In a partially filled square of even order \(n\), suppose the complete
prescribed rows \(R\) are mutually orthogonal and the complete
prescribed columns \(C\) are mutually orthogonal. Their entries agree
at their crossings. All other entries are free. Write
\(h=n-|R|\) and \(w=n-|C|\), and fix labels \(a\in R\), \(b\in C\).
Call a label clean if it is orthogonal to every other label on its axis.

One can make \(a\) clean while retaining all the prescribed entries.
If \(hw\ge64n\), one can keep **every prescribed entry** and make both
a retained row and a retained column clean. One anchor can be chosen
in advance. If \(h\ge w\) this may be the row anchor, and if \(h\le w\)
it may be the column anchor. For equal deficits either one can be fixed.
If both anchors may be chosen and \(h=w\), already \(h\ge6\sqrt n\)
suffices.

To make **both** given anchors \(a,b\) clean, suppose along a sequence that
\(h,w=o(n)\) and \(hw/n\to\infty\). It suffices to release at most
\[
       O(n/w+\log n)\quad\text{rows of }R,\qquad
       O(n/h+\log n)\quad\text{columns of }C .                  \tag{1}
\]
Every other prescribed row and column survives intact. The constants
are absolute. The construction consists of sampling the labels to
release, testing their margins, and one integral flow in the free
rectangle. The probability that the sampled labels pass the test tends
to one. With both anchors normalized to all ones, deleting them and
encoding \(+1\) as one gives a binary square with every row and
column sum \(n/2-1\). Orthogonality between the other
labels outside the two frames requires further conditions.

## One clean row

Write \(V\) for the \(n\)-by-\(|C|\) matrix of prescribed columns and
let \(P=I-VV^{\mathsf T}/n\). This is a projection with constant
diagonal \(w/n\). For \(i\ne a\), the part of the row inner product
already fixed by \(C\) is \(d_i=(VV^{\mathsf T})_{ia}=-nP_{ia}\).
Cauchy–Schwarz on \(Pe_i,Pe_a\) gives \(|d_i|\le w\). Also
\(d_i\equiv |C|\equiv w\pmod2\). In each unprescribed row \(i\),
set the remaining signs equal to those of row \(a\) in exactly
\((w-d_i)/2\) positions and opposite in the others. The choices can be
made independently, and rows in \(R\setminus\{a\}\) are already
perpendicular to \(a\).

## Row and column margins in the free rectangle

By changes of row and column signs make the anchors both all ones.
Every other retained full row and column has total zero. For each
unprescribed row, its required signed sum in the free rectangle is the
negative of its sum on the retained columns. The analogous formula
gives the required column sums. For arbitrary retained sets containing
the anchors, let \(H,W\) be the numbers of unprescribed rows and
columns and write \(s_i,t_j\) for these required margins.
The totals of the two lists agree. Indeed the sum of all retained rows
is \(n\), as is the sum of all retained columns. Subtract their common
intersection from each. The parities are \(s_i\equiv W\pmod2\) and
\(t_j\equiv H\pmod2\).

The column projection also gives a bound on the sum of squares. For
\(c=n-W\) retained columns the Gram \(VV^{\mathsf T}\) squares to
\(nVV^{\mathsf T}\). Its \(a\)-column therefore has squared norm \(nc\),
of which \(c^2\) occurs on the diagonal. Thus
\[
                \sum_i s_i^2\le cW\le nW,\qquad
                \sum_j t_j^2\le (n-H)H\le nH.                  \tag{2}
\]

Put \(\gamma=n/(HW)\). Suppose \(\gamma\le1/16\) and the individual
margins satisfy
\[
       |s_i|\le (1-4\gamma)W,\qquad |t_j|\le (1-4\gamma)H.     \tag{3}
\]
Then the free rectangle can be filled with signs at the required
margins. In fact a unit-capacity flow through the complete bipartite
graph assigns the positive entries, with row and column degrees
\((W+s_i)/2,(H+t_j)/2\). Its cut conditions, using the equal totals,
are precisely
\[
 \left|\sum_{i\in I}s_i-\sum_{j\in J}t_j\right|
 \le |I|W+|J|H-2|I||J|
\]
for all subsets \(I,J\) of the row and column labels, respectively.
One sign of this cut inequality is the usual capacity condition. Taking
both complementary subsets gives the other sign. All degrees and
capacities are integers, so a feasible flow has an integral solution.

To check the cuts put \(x=|I|/H,\ y=|J|/W\). Taking both complements
if necessary makes \(x+y\le1\) and preserves the cut. Equations (2)
and (3), followed by Cauchy–Schwarz, bound the left side divided by
\(HW\) by \(f(x)+f(y)\), where
\(f(z)=\min((1-4\gamma)z,\sqrt{\gamma z})\). We need to save
\(2xy\) from \(x+y\). If both coordinates are at least \(4\gamma\),
each saves at least half its size, and \(4xy\le(x+y)^2\le x+y\).
If both are at most \(4\gamma\), then \(2xy\le4\gamma(x+y)\).
Otherwise the larger coordinate saves at least half its size, enough
since twice the smaller is at most \(8\gamma\le1/2\).

## Releasing labels

Choose \(m=\lceil128(n/h+\log n)\rceil\) labels uniformly from
\(C\setminus\{b\}\) without replacement, and release these columns.
This is possible eventually since \(w=o(n)\) and \(h\to\infty\).
For every \(i\ne a\) its original sum on \(C\) has absolute value at
most \(w\), by the projection bound. The expected sum on the removed
labels has absolute value at most \(m(w+1)/(|C|-1)=o(m)\). For
each row, the probability of a deviation exceeding \(m/4\) from this
mean is at most \(2\exp(-m/32)\) by Hoeffding's bound for sampling
without replacement. A union bound controls all rows at once. Thus
the required signed row sums after deletion have absolute value at
most \(w+m/2\), with failure probability \(O(n^{-3})\).

Independently release \(k=\lceil128(n/w+\log n)\rceil\) members of
\(R\setminus\{a\}\). With the same probability bound the required
column sums have absolute value at most \(h+k/2\). Both bounds apply
also to labels just released on the opposite axis, since the estimates
took the union over all labels other than the relevant anchor. Now
\(W=w+m,\ H=h+k\), so the margin slack on each row is at least
\(m/2\ge4n/H\), and that on each column is at least \(k/2\ge4n/W\).
These are (3). Also \(n/(HW)\le n/(hw)\to0\). The flow argument now
fills the square while preserving the two retained frames. This proves
(1).

## Choosing the anchors without releasing any labels

Return to the original rectangle of size \(h\)-by-\(w\), and put
\(\eta=n/(hw)\). The absolute row margins depend only on the row anchor
\(a\), and the absolute column margins only on \(b\). Indeed, before
normalization they are the respective absolute inner products restricted
to \(C\) or \(R\). Fix an unprescribed row \(i\). With \(c=n-w\),
the off-diagonal terms in column \(i\) of \(VV^{\mathsf T}\) have
sum of squares \(cw\), as in (2). Summing over the \(h\) unprescribed
rows and averaging over the \(n-h\) choices of \(a\) gives
\[
 \mathbb E_a\#\{i:|s_i|>(1-\lambda)w\}
 \le \frac{\rho}{(1-\lambda)^2},\qquad
 \rho=\frac{h(n-w)}{w(n-h)} .
\]
The transposed bound for the number of \(j\) with
\(|t_j|>(1-\lambda)h\) has \(1/\rho\) in the numerator.

First suppose \(h\ge w\), so \(\rho\ge1\). Fix any row anchor.
Take \(\lambda=16\eta\). When \(hw\ge64n\) the expected count of
exceptional column margins is at most \(16/9<2\). Choose an anchor
\(b\) for which at most one column margin is exceptional. We check
all the flow cuts. As before write \(x=|I|/h,\ y=|J|/w\), taking
complements so that \(x+y\le1\). Each margin is bounded by its full
width or height by the projection bound. If both \(x,y\ge4\eta\),
(2) saves half of each coordinate, enough for the cut. If just one
is at least \(4\eta\), half that coordinate also suffices, since twice
the smaller is at most \(8\eta\le1/2\).

There remain the small cuts, with \(i=|I|\le4n/w\) and
\(j=|J|\le4n/h\). If \(j\ge2\), the nonexceptional column margins
alone save at least \((j-1)16n/w\ge (8n/w)j\ge2ij\) from \(iw+jh\).
The cut with \(j=0\) follows from the individual bounds.

In fact every cut with \(j=1\) holds for any two anchor choices.
To see this, take a real square \(Y\) of Gram \(nI\) that agrees with
all the prescribed entries. Such an extension exists by matching the
prescribed rows by an orthogonal change of basis, then matching the
remaining parts of the prescribed columns in the perpendicular space
of the fixed row coordinates. Their Grams there agree, since the full
column Grams and the fixed parts agree. In \(Y\) the free part of
every unprescribed row has squared norm \(w\) and the free part of
every unprescribed column has squared norm \(h\). The anchors are
orthogonal to the other labels in this completion, so the margins of
its free rectangle are precisely \(s_i,t_j\).
[Orthogonal extension of compatible prescriptions](sign_core_orthogonal_completion.md)

Orient the cut as \(\sum_{i'\in I}s_{i'}-t_{j_0}\) for its single
column. Let \(z\) rows in \(I\) have \(s_{i'}=w\). Cauchy–Schwarz
forces each such free row in \(Y\) to consist entirely of ones. In
the single column the other \(h-z\) entries then have squared norm
\(h-z\), so \(t_{j_0}\ge 2z-h\). The column saves at least \(2z\), and
each of the other \(i-z\) rows saves at least two by parity. Together
these save the required \(2i\). For the other sign of the cut negate
the free real rectangle and its margins in this argument. This
proves feasibility for \(h\ge w\). Transposition covers \(h\le w\).
The proportion of suitable anchors on the chosen side is at least
\(1-1/[2(1-16\eta)^2]\) by Markov's inequality. In particular it is
at least \(1/2-o(1)\) when \(hw/n\to\infty\), independently of the
choice on the other side.

For the smaller constant when \(h=w\), take \(\lambda=8\eta\) and
choose both anchors. At \(h\ge6\sqrt n\) the two expected counts are
at most \((1-8/36)^{-2}<2\), so each axis can have at most one
exceptional margin. The preceding large-cut argument applies. Empty
subsets give the individual margin bounds after summing. Small cuts
with a singleton on either side hold by the real completion
argument and its transpose. For the rest, \(i,j\ge2\) and their slack
is at least \((i-1)8n/h+(j-1)8n/h\). Since \(i,j\le4n/h\), the
first summand is at least \(ij\), and so is the second. All cuts hold.

## Consequences for frames at prescribed orders

At every sufficiently large multiple of four the joint row and column
construction has deficits at least \(n-\ell M-1\) on each axis.
Here \(n-\ell M=M+\ell d\) and \(M\asymp n/(\log n)^\alpha\) for
fixed \(\alpha>2\). Thus their product exceeds \(64n\) for all
sufficiently large \(n\). Both clean anchors are available at every
such order without losing a prescribed row or column. The score bounds
for those particular frames also allow the two labels added by matching
to be chosen as the clean row and clean column together, even for
unequal frame sizes.
[Bounds for the two added labels](scalar_group_two_axis_extension.md#making-the-two-new-words-perpendicular-to-every-other-label)

At the orders in the uniform interval theorem one can
retain a frame on each axis with common deficit
\(h=w=\lfloor n/(\log H_0)^A\rfloor\), where \(H_0\) is the interval
length, by discarding any surplus labels. When \(H_0\to\infty\)
and \(n\ge\sqrt{H_0}\), we have \(h^2/n\to\infty\) uniformly.
Discarding the smaller orders adds at most \(O(\sqrt{H_0})\) exceptions.
Thus the same interval and exception estimates hold with a
single ordinary sign square having both clean anchors and the claimed
numbers of mutually perpendicular full rows and columns.
[Uniform interval theorem](scalar_group_ramanujan_intervals.md)

## Nearest rounding at almost every admissible order

Choose an order uniformly among the multiples of four in \([N,2N]\).
For any fixed \(A,E>0\), with probability \(1-O_{A,E}((\log N)^{-E})\)
there is an explicit fractional core for which **every** nearest
fixed-margin binary vertex yields an ordinary sign square containing
at least \(n(1-(\log N)^{-A})\) mutually perpendicular rows and as
many mutually perpendicular columns. The two sets occur in the same
square. Both normalized design margins hold exactly. The probability
is over the order. Once the frame is specified, the rounding guarantee
is deterministic.

To see how the fractional core is chosen, normalize the two clean
anchors in the preceding construction to ones and remove them. Put
\(v=n-1\), \(r=(v-1)/2\), and \(P=I-J/v\). Form the matrix \(W\)
by keeping the signs on all prescribed core entries and writing zero
on every free entry. Define
\[
               x=\frac rv J+\lambda PWP,\qquad \lambda=1/16 .
\]
Every row and column of \(x\) sums to \(r\). Double centering gives
\(\max_{ij}|(PWP)_{ij}|\le4\), so all the entries of \(x\) are strictly
between zero and one. Every binary vertex \(Y\) has squared norm
\(vr\) and satisfies \(PYP=Y-(r/v)J\). Its squared distance to \(x\)
therefore differs from \(-2\lambda\langle W,Y\rangle\) by a constant
independent of \(Y\). Each sign prescription that \(Y\) violates
costs one unit of \(\langle W,Y\rangle\). The integral flow above
guarantees a vertex satisfying them all. Hence the full-polytope
nearest vertices are exactly the binary margin tables honoring all
the prescribed entries. Applying the uniform interval theorem gives
the stated probability. The construction starts from compatible signs
on the two frames. Finding signs that also solve the residual Gram
equations is open. [Exact construction and nearest-vertex algorithm](../code/nearest_margin_crop.py)

The same conclusion holds in a neighborhood of \(x\). Suppose that
the free entries form a rectangle of size \(h\) by \(w\), and let
\(z\) be another fractional core with the same margins. It suffices that
\[
         \max_{ij}|z_{ij}-x_{ij}|<\frac{\lambda}{1+2\min(h,w)} .
\]
Indeed, given a violating vertex \(Y\), compare it with an honoring
vertex \(Y_0\). Their difference splits into alternating simple cycles
in the row-column bipartite graph, because the margins agree. Switch
toward \(Y_0\) on a cycle containing a violated prescription. If the
cycle corrects \(k\ge1\) prescribed entries, it increases the objective
\(\langle x,Y\rangle\) by \(k\lambda\). Every changed prescribed
entry was a violation. The cycle uses at most \(2\min(h,w)\) free
entries, by simplicity. Thus the change in the perturbation objective
has magnitude at most \((k+2\min(h,w))\max_{ij}|z_{ij}-x_{ij}|\),
strictly less than the gain. This rules out \(Y\) as a nearest vertex
to \(z\).
