# Failed pairs in every crop of the exact-scale array

Use the [exact-scale construction](exact_bulk_singular_values.md), with
fiber width \(t\), \(G=gh\) fibers on each axis, parent order \(N=tG\)
and target order \(n=N-d\). For each fixed parameter \(0<\delta<1/8\),
\(t\asymp n^{1/4}\), \(d=o(n)\), \(G/d=o(1)\) and \(a/g\to1\).
Every \(n\)-square minor of the parent has
\[
                 p_r,\ p_c\ \ge\ (1-o(1))\,t/n .
\]
The errors are uniform over both deletion sets. The result includes
singular minors. The estimates below use only the stated parameter
limits, so also hold under any parameter choice that retains them.

## What the deleted coordinates record

The full parent \(Y\) has row Gram \(nI\) on the nonconstant inner
characters, and leaves the constant-character space invariant. Thus
\(YY^{\mathsf T}-nI\) is constant on each pair of inner fibers. Its
diagonal entries are \(d\). Any two distinct rows of the same fiber
have full inner product \(d\). After deleting \(d\) columns their
inner product is precisely twice the Hamming distance between their
sign words on the deleted columns. Within each retained fiber the
conflict graph therefore joins all rows in different word classes.

Call a row fiber good if it retains at least \(7t/8\) labels and at
least \(d/2\) deleted columns lie in its signed bent blocks \(B\).
The coefficient \(P=U\otimes H\) is nonzero on exactly \(ah\)
outer row positions in each outer column, by the weighing identity
for \(U\). Each deleted column therefore misses a bent block on
\(G(1-a/g)\) fibers. At most \(2G(1-a/g)+8d/t=o(G)\) row fibers
are not good, and the good fibers contain \(n-o(n)\) retained labels.

On a good fiber there are at least \(d/(2G)\) distinct inner column
positions among its bent deletions, since at most \(G\) deleted
columns can share a position. For \(B_{z,w}=(-1)^{q(z+w)}\) with
\(q(x,y)=x\cdot y\), write \(\beta\) for the nondegenerate bilinear
form polarizing \(q\). Two row words identical on the deleted
columns must satisfy
\[
   q(z)+q(z')+\beta(z+z',w)=0
\]
on all these inner positions \(w\). The overall sign of each bent
block cancels in this comparison. With one \(w_0\) fixed, \(z+z'\)
is perpendicular to the span of the \(w-w_0\). That span has size
at least \(d/(2G)\), so each word class has size at most
\(2tG/d=o(t)\). Summed over good fibers, the number of same-class
pairs is \(o(nt)\). Before deletions there are \(G\binom t2\)
same-fiber pairs. Row deletion loses at most \(dt\) of them and
the discarded bad fibers account for another \(o(nt)\). This
proves the row probability bound. The column proof uses
\(Y^{\mathsf T}Y\) and the row weights of \(P\).

## The size of an edit

Let \(X\) be a crop. The sum \(\Sigma\) of its within-fiber row inner
products over unordered pairs is at least \((1/2-o(1))ndt\).
Indeed, on every bent fiber a deleted column splits the original
\(t\) signs into classes of sizes \((t+\sqrt t)/2,(t-\sqrt t)/2\),
in either order, by the signed row sum of \(B\). Its contribution
to twice the total Hamming distances before deleting rows is
\((t^2-t)/2\) per such fiber. Row deletions reduce each column's
contribution by at most \(2dt\). Summing over the \(d\) columns
gives the estimate.

Suppose a modification of \(X\) changes \(k\) entries and leaves
\(e_r\) failed unordered row pairs. Restrict \(\Sigma\) to pairs
orthogonal at the end. This costs at most \(2de_r\), since the
initial inner products are in \([0,2d]\). Each changed entry
alters the restricted sum by at most \(2(t-1)\). Hence
\[
          2(t-1)k+2de_r\ \ge\ (1/2-o(1))ndt .
\]
In particular a repair with \(\mathbb E e_r=O(n)\) costs at least
\((1/4-o(1))nd\) changed entries in expectation, also for a random
starting crop. The transposed estimate holds as well.

## Testing the rectangle criterion

Consider any law supported on these crops at a fixed order and any
fixed decomposition satisfying the [rectangle splicing hypotheses](gram_pair_equality.md#taking-successful-rectangles-from-different-draws).
Write \(e_{r,j},e_{c,j}\) for its local counts. Some fixed rectangle
obeys
\[
        \frac2n\sqrt{\mathbb E e_{r,j}\,\mathbb E e_{c,j}}
                \ \ge\ c_0\sqrt{dt/n}
\]
for an absolute \(c_0>0\). This grows without bound, so the sufficient
test requiring every one of these quantities to be below one fails
for this entire class of laws, including laws on nonsingular crops.

To prove this, the retained labels \(F\) of each good row fiber lie
in one actual row conflict component. Its word classes form a complete
multipartite graph with more than one part. Let \(A,C\) be the row
and column labels of its actual *coupled* component, using the
[integer coupling test](gram_pair_equality.md#counting-failures-separately-on-coupled-components).
In the notation \(D=XX^{\mathsf T}-nI\), at least \(d/2\) bent
deletions split \(F\) into two sets of at least \(t/4\) rows for
large \(t\). The deleted-word identity therefore gives
\(\mathbf1_F^{\mathsf T}D\mathbf1_F\ge c_1dt^2\). Since every
pair contributes at most \(2d\) before doubling the unordered
sum, at least \(c_2t^2\) row pairs fail inside \(F\).

On the other hand, \(X[A,C^{\rm c}]\) has operator norm at most
\(\sqrt n\). Indeed the exceptional singular summand vanishes there,
as shown in the coupling proof. Thus
\[
 \mathbf1_F^{\mathsf T}D\mathbf1_F
       \le\|X[F,C]^{\mathsf T}\mathbf1\|_2^2
       \le |C|t^2 .
\]
In particular \(|C|\ge c_1d\). Each actual coupled component lies in
a single fixed rectangle \(R_j\times C_j\). By the column bound on
that component, \(2e_{c,j}\ge n|C|/|A|\ge c_1dn/|R_j|\).

Let \(W_j\) count the good row labels in \(R_j\). The row-pair counts
from their good fibers add, giving \(e_{r,j}\ge c_2t W_j\). The last
column bound applies whenever \(W_j>0\). Since \(W_j\le |R_j|\),
\[
 \mathbb E e_{c,j}\ge
       \frac{c_1dn}{2|R_j|^2}\,\mathbb E W_j
       \quad (|R_j|>0).
\]
All good labels belong to actual conflict components, so
\(\sum_j\mathbb E W_j=n-o(n)\). The fixed row sets are disjoint.
For some \(j\), \(\mathbb E W_j/|R_j|\ge1-o(1)\). Multiplying the
two local bounds proves the claim.

All three arguments still apply if the draws are individually
relabelled, transposed, or have their row and column signs switched.
For row switches use the signed fiber indicator in the quadratic
form, and undo the switches when counting changes to signs. The
fixed rectangles in the splicing test are in the final labels.
The obstruction concerns unchanged minors as sampler outputs. For
samplers that modify the entries first, the edit estimate gives a
separate necessary condition.

A [single-layer redesign](aligned_exact_bulk_crop.md) reduces the overshoot below the number of fibers and repairs the within-fiber pairs on both axes.
