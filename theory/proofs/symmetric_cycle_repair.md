# Repairing a balanced Gram defect supported on cycles

Let \(Z\) be a symmetric sign matrix of order \(n=4m\), and set
\(G=Z^2-nI\). Assume \(G\mathbf1=0\). Put an undirected edge \(ij\)
wherever \(G_{ij}\ne0\), and let \(t\) be the number of vertices
incident to an edge. Suppose the maximum degree is two.

If \(0<t<3n/4\), every component containing an edge is a four-cycle.
There is then an explicit symmetric matrix \(U\) of order \(r=t/2\)
with entries \(0,\pm1\) and exactly \(m\) nonzeros on each line.
A Hadamard repair preserving the action of \(Z\) on \(\ker G\) exists
**if and only if** the support of \(U\) admits a weighing matrix of
weight \(m\). A weighing matrix here is a square ternary matrix \(W\)
with \(W^{\mathsf T}W=mI\). The resulting repair is symmetric if and
only if \(W\) is symmetric. At \(t=0\), \(Z\) is already Hadamard.

### Why only four-cycles remain

The diagonal of \(G\) is zero. Balance rules out degree one and makes
the two nonzero entries on every active row negatives of each other.
Hence every active component is an even cycle with edge weights
alternately \(a,-a\) for some nonzero \(a\). There are \(t\) edges.

Consider a component of length \(2k\). A vector in \(\ker G\)
takes the same value at all vertices of one parity of that cycle:
the equation at each vertex equates its two neighbors. If \(j\)
is clean, then \(Ge_j=0\) and \(GZe_j=ZGe_j=0\). Thus the \(k\)
rows on one side agree in each of the \(n-t\) clean columns.
These rows are pairwise orthogonal since no edge lies within a side.
Their sum has squared norm \(kn\) and contributes \(k^2(n-t)\)
on the clean columns. For odd \(k\) its entry in every other column
is also odd. Consequently
\[
  t\ \ge\
  \begin{cases}
     n(1-1/k),& k\ \text{even},\\
     nk/(k+1),& k\ \text{odd}.
  \end{cases}
\]
For every \(k\ge3\) this gives \(t\ge3n/4\). Equality for \(k=3\)
requires the three signs to sum to \(+1\) or \(-1\) at every active
coordinate. The existing example of order \(8q\) has \(q\) six-cycles
and \(2q\) isolated vertices after switching to the balanced gauge.
It attains equality, so the strict cutoff for the four-cycle conclusion
cannot be increased. [Six-cycle construction](entrywise_orthogonal_rounding.md#sharpness-after-imposing-a-balanced-gram-defect)

### The part of the matrix that can change

Assume all active components are four-cycles. In each, pair opposite
vertices; write the resulting \(r\) pairs as \((a_i,b_i)\).
The vectors \(v_i=(e_{a_i}-e_{b_i})/\sqrt2\) form an orthonormal
basis of \(\operatorname{im}G\). Indeed the kernel on each cycle
consists exactly of vectors constant on each of its two pairs.
The clean coordinate vectors also belong to the kernel.
Since \(GZ=ZG\), both spaces are invariant under \(Z\).
The permutation that simultaneously swaps the members of all the
pairs is \(+I\) on \(\ker G\) and \(-I\) on \(\operatorname{im}G\).
It commutes with \(Z\). Thus between any two pairs the physical
matrix, in their indicated orders, is
\[
                 \begin{pmatrix}a&b\\ b&a\end{pmatrix},
                 \qquad a,b\in\{-1,1\}.
\]
The block acts by \(a+b\) between the normalized sums and by
\(a-b\) between the normalized differences. Exactly one of these
numbers is zero; the other has magnitude two. A clean coordinate
couples only to the sums. Write \(2U\) for the matrix on the
differences, so \(U_{ij}=(a-b)/2\). For each \(i\),
\(v_i^{\mathsf T}Gv_i=0\), since opposite vertices have no edge.
Hence the diagonal of \(4U^2\) is \(n\), and \(U=U^{\mathsf T}\)
has exactly \(m=n/4\) nonzeros in every row and column.

Leave the kernel restriction untouched and replace \(2U\) on the
differences by \(2W\) with the same support and signs arbitrary at
the occupied sites. Each physical block on that support becomes
\(\left(\begin{smallmatrix}W_{ij}&-W_{ij}\\-W_{ij}&W_{ij}\end{smallmatrix}\right)\).
All other entries are unchanged. On the kernel the original Gram
is \(nI\); on the differences the new Gram is \(4W^{\mathsf T}W\).
This constructs the asserted repair. Conversely, any Hadamard
repair agreeing with \(Z\) on \(\ker G\) maps that space onto
itself, as \(Z\) does there. Scaled orthogonality then preserves
its perpendicular space. In the same block formula the sum
component is fixed. A sign block must keep its difference
component zero where the sum is nonzero and equal to \(\pm2\)
where the sum is zero. Its difference restriction must therefore
be \(2W\) of the given support and weight.

### Full support and one missing entry per row

Counting support gives \(r\ge m\), or \(t\ge n/2\), at every
nonzero four-cycle defect. In the equality case \(U\) has full
support: each pair of opposite rows agrees on the clean half and
is opposite on the active half. Any Hadamard matrix of order \(m\)
supplies the required \(W\). This recovers the four-cycle instance
of the [previous equality-case substitution](gram_pair_equality.md#repair-by-substituting-a-smaller-ordinary-matrix).

If \(t=n/2+2\), then \(r=m+1\). The single zero on each row and
each column forms a permutation. Any conference matrix of order
\(m+1\) supplies an ordinary repair, since its one zero per line
can be moved to this permutation by permuting columns. Symmetric
repairs in both cases require a symmetric \(W\) on the actual
support. These are conditional conclusions; the hypotheses include
both the stated form of the defect and the smaller weighing matrix.

The [exact checks](../tests/test_symmetric_cycle_repair.py) construct
full symmetric sign fixtures for each support case and distinguish
ordinary from symmetric repairs.

### Different row and column cycles

The reduction also applies to an ordinary sign square \(X\) of order
\(n=4m\). Suppose its two Gram defects \(D=XX^{\mathsf T}-nI\) and
\(E=X^{\mathsf T}X-nI\) each kill a sign vector and both conflict
graphs have maximum degree two. Switch rows and columns independently
so \(D\mathbf1=E\mathbf1=0\). Write \(r,c\) for the numbers of active
rows and columns. If \(0<c<3n/4\), every row cycle has length four.
Indeed \(DX=XE\) puts every clean column in \(\ker D\), and the
sum-of-rows estimate above uses just the \(n-c\) clean columns.
The argument with the axes exchanged applies if \(r<3n/4\).

In fact, four-cycles on either axis force four-cycles on the other at
*every* order. To see this, take a balanced cycle of length \(2k\)
with alternating integer edge weights \(b,-b\), where \(b\ne0\).
Between its two parity classes the defect block is \(b(I-P)\) for
a cyclic shift \(P\) of order \(k\). Its singular values are
\(2|b|\sin(\pi j/k)\), \(0\le j<k\). The full symmetric defect has
these values and their negatives as eigenvalues. A four-cycle
therefore has only integral eigenvalues, including zero. The two
Gram defects have identical spectra, since they are determined by
the squared singular values of the same square matrix.

Conversely, if the spectrum is rational, \(2\sin(\pi/k)\) must be
rational. It is also an algebraic integer, since it equals
\(-i(\zeta-\zeta^{-1})\) for \(\zeta=e^{\pi i/k}\). For \(k>2\)
it lies strictly between zero and two and hence must equal one.
This would require \(k=6\), whose \(j=2\) singular value is
\(|b|\sqrt3\), irrational. Thus \(k=2\) for every nontrivial cycle.
This proves the four-cycle conclusion on both axes whenever
\(0<\min(r,c)<3n/4\), or whenever either defect has rational
spectrum, without the size condition.

Now the ranks of the two defects are \(r/2,c/2\), so \(r=c\).
Pair opposite vertices on each axis; the two pairings may differ.
The reflection about \(\ker D\) swaps the members of each row pair.
The reflection about \(\ker E\) does the same on each column pair.
The identity \(DX=XE\) intertwines the two reflections: \(X\) maps
\(\ker E\) onto \(\ker D\) as a scaled isometry and maps their
perpendicular spaces into each other. Consequently every intersection
of an active row pair and column pair has the same form
\(\left(\begin{smallmatrix}a&b\\b&a\end{smallmatrix}\right)\)
as above. Set \(U_{ij}=(a-b)/2\). The normalized differences
on the two axes give the matrix \(2U\). The diagonal of \(D\) on
the row differences is zero, since opposite vertices have zero
inner product. The same holds for \(E\) on the column differences.
Thus \(U\) has exactly \(m=n/4\) occupied entries in every row and
column.

It follows that an ordinary Hadamard repair agreeing with \(X\) on
\(\ker E\) exists exactly when this mask supports a weighing matrix
of order \(r/2\) and weight \(m\). One direction replaces \(2U\) by
twice the weighing matrix and keeps the action on the kernel.
Conversely, a scaled-orthogonal repair that agrees on the kernel
must carry its complement onto \(\operatorname{im}D\). Every
row-pair average is then fixed, so a sign block has zero difference
where its average is nonzero and difference \(\pm2\) everywhere
else. Its difference matrix supplies the required weighing matrix.

## Changing class margins while preserving protected rows

Let \(Z=\left(\begin{smallmatrix}D&T^{\mathsf T}\\T&B\end{smallmatrix}\right)\)
be a symmetric sign square of order \(n=k+d\) with symmetric Hadamard
head \(D\) of order \(d\), \(T^{\mathsf T}T=kI_d\), and \(BT=-TD\).
Partition the \(k\) lower sites into \(g\) labels on which the rows of
\(T\) are constant. Write \(E\) for their indicator matrix,
\(M=E^{\mathsf T}E\), \(T=EV^{\mathsf T}\), and \(C=BE\). Let
\(c_i\in\mathbb Z^g\) be the transpose of row \(i\) of \(C\), the vector
of its signed class sums. Hadamard completion at fixed \(C\) requires
\[
 G:=C^{\mathsf T}C=G_*:=nM-MV^{\mathsf T}VM.
\]
Every such \(B\) already satisfies \(GV^{\mathsf T}=G_*V^{\mathsf T}
=dMV^{\mathsf T}\). For the left equality with \(dMV^{\mathsf T}\), use
\(CV^{\mathsf T}=BT=-TD\) and apply \(E^{\mathsf T}B\); for the right
use \(VMV^{\mathsf T}=kI\).
[Compression test for the protected rows](conditioned_symmetric_clean_rows.md#which-class-sums-could-lead-to-full-orthogonality)

**Two-site switch.** Choose distinct sites \(i,j\) of one label with
\(B_{ii}=B_{jj}\). Put \(u=(c_i-c_j)/2\); it is integral and \(Vu=0\)
since the two protected scores agree. Outside \(i,j\) count, separately
in each class \(a\), the \(p_a\) rows with
\((B_{\ell i},B_{\ell j})=(+1,-1)\) and the \(q_a\) rows with the
opposite pair. Then \(p_a-q_a=u_a\). Indeed the two omitted rows
cancel in their common class by symmetry and equality of their
diagonal signs.

Swap any chosen pairs of these opposite entries, also swapping their
transposes. The two-site corner and the full diagonal stay fixed.
The attainable changes that preserve \(BT=-TD\) are exactly
\[
  c_i'=c_i-2a,\qquad c_j'=c_j+2a,\qquad
  a\in\ker_{\mathbb Z}V,\qquad -q_b\le a_b\le p_b\text{ for all }b .
\]
All other rows have unchanged signed class sums, since the two
columns belong to one class. To realize \(a\), choose \(a_b\) pairs
of the first orientation if it is nonnegative, or \(-a_b\) pairs of
the other orientation otherwise. The changes to the two protected
scores vanish precisely when \(Va=0\). In particular, the totals
\(E^{\mathsf T}BE\) stay fixed, even when the individual margins change.

Expanding the two changed outer products gives
\[
                 G'-G=-4\{a(u-a)^{\mathsf T}+(u-a)a^{\mathsf T}\}.
\]
If \(c_i\equiv c_j\pmod4\) but \(c_i\ne c_j\), then \(a=u/2\) is
integral and lies between the available bounds. This equalizes their
class sums and decreases \(G\) by \(2uu^{\mathsf T}\). Iterating must
stop, since its trace drops by a positive integer each time. At that
point for each label and each diagonal sign there are at most
\(2^{g-d}\) distinct margin vectors. To see this, fix one such vector
\(c_0\); the differences \((c_i-c_0)/2\) lie in the integral kernel of
\(V\), a free group of rank \(g-d\). Two differences agreeing in its
quotient by twice the kernel would give identical margins at termination.
This descent concerns the compressed Gram trace. Full orthogonality
prescribes the specific matrix \(G_*\).

One can also move in *both* directions. Whenever \(a,-a\) are
available, their two outcomes satisfy
\[
                   G(a)+G(-a)-2G(0)=16aa^{\mathsf T}.
\]
For the [thin bank with a two-entry selector](thin_clean_row_bank.md)
this gives a criterion for attaining the whole possible affine span.
Suppose one pair \(i,j\) as above has at least four disagreements of
each orientation in every exterior class (counting its own class after
the two sites are removed). Fix a label \(h\), denote the label unit
vectors by \(e_b\), and let \(v_b\) be the corresponding column of
\(V\). With the selector \(P\) from that bank put
\[
        z_b=e_b-e_h-P(v_b-v_h)/2.
\]
These are integral vectors in \(\ker V\) since \(VP=2I\). Every row
of \(P\) has at most one nonzero entry of magnitude one, giving
\(\|z_b\|_\infty\le2\). They generate the integral kernel: for
\(x\) in that kernel, \(\sum_b x_b=0\) since the first row of \(V\)
is constant, and \(\sum_b x_b z_b=x\). Thus the switches for
\(\pm z_b\) and \(\pm(z_b+z_c)\) are all available. Their second
differences give the rank-one squares, and polarization gives the
cross terms. The affine hull of these actual compressed Grams is
therefore exactly \(G+\operatorname{Sym}(\ker V)\), where the latter
space consists of symmetric matrices annihilating the row space of
\(V\). This criterion concerns the affine hull; membership of \(G_*\)
in the discrete set of attainable Grams requires further information.
[Exact compression and two-site switch](../tests/test_conditioned_symmetric_clean_rows.py)

### Supplies of both switch orientations at every large order

In the [conditioned clean-row theorem](conditioned_symmetric_clean_rows.md),
suppose in addition that \(f/\log n\to\infty\). At every sufficiently
large multiple of four there is a square attaining its conclusions for
which the two-site switches above span the entire admissible affine
space of class Grams. All the neighboring squares used to span it have
the same protected rows, class totals and trace, and retain the relative
singular-value error \(O_C(f^{-1/4})\).

Here \(d\) is the largest power of two at most \(n/(f\log n)\), and
\(f\le(\log n)^C\) as in that theorem. Write \(m_b\) for a class size.
Its [weighted Walsh library](thin_symmetric_margin_rounding.md#giving-the-top-walsh-scale-more-sites)
has \(\min m_b\asymp f\gg\log n\); the bottom-scale selector \(P_1\)
has the two disjoint signed entries per column used above.

Let \(A\) be the nearest signs of the starting real symmetric
involution multiplied by \(\sqrt k\). Its diagonal is balanced.
Reserve two positive-diagonal sites \(i,j\) in a single class.
The two rows of the scaled involution are orthogonal and differ
entrywise from their signs by \(o(1)\). Hence the agreement and
disagreement sets of rows \(i,j\) of \(A\) each have \(k/2+o(k)\)
sites. Allocate the remaining sites uniformly within each diagonal
sign, giving every class \(m_b/2+O(1)\) sites of each diagonal sign.
The expected number from either set in class \(b\), excluding the
reserved pair, is \((1/2+o(1))m_b\), uniformly in \(b\). Sampling
without replacement in each of the two diagonal pools gives a tail
\(O(\exp(-c m_b))\) for deviation exceeding \(m_b/12\). Thus we
may fix an allocation with at least \(m_b/3\) agreements and as many
disagreements in every class. [Hoeffding, §6, Theorem 4](https://www.cs.rpi.edu/academics/courses/spring06/random/hoefding.pdf#page=17)

Now use the independent site signs of the [real border construction](symmetric_flat_border.md#a-random-sign-conjugation-at-the-inner-order).
Condition temporarily on the two signs at \(i,j\). They determine which
of the two sets becomes the disagreement set. At its other sites the
independent conjugating signs make the two orientations independent
fair choices. With failure probability \(O(\sum_b e^{-c'm_b})=o(1)\),
each orientation occurs at least \(m_b/8\) times in every class. This
bound is uniform in the two conditioned signs. The real border
estimates have probability bounded away from zero for the original
independent conjugation, so both requirements hold together. The
subsequent conjugation of the head preserves the physical labels and
the nearest free signs.

Use uniform contraction and integer margins as in the conditioned
theorem. The fractional binary entries are within \(O(\alpha)\) of
the conjugated donor bits off the diagonal, where
\(\alpha=Kf^{-1/2}=o(1)\). In choosing the balanced bits on the diagonal
use its initial balanced allocation and perform the parity adjustments
away from \(i,j\), possible since both signs occur abundantly in their
class. Thus the two reserved diagonal signs still agree.

In each off-diagonal rectangle use the same unbiased simple-cycle
rounding as in the conditioned theorem. On a fixed line, the product
of the entries of any subset is a supermartingale: if two selected
entries move, their changes have opposite signs and equal magnitude,
and the other selected factors are fixed and nonnegative. The conditional
mean is unchanged if fewer than two move. The same holds for products
of complements. In a row or column with \(m_b\) sites, split possible
flips by their initial donor bit. The probability of at least
\(m_b/32\) flips is at most
\[
       2\binom{m_b}{t}(C_1\alpha)^t,\qquad t=\lceil m_b/64\rceil,
\]
by summing the corresponding product bound over subsets. Its sum
over all classes and both reserved lines is \(o(1)\), since
\(\binom{m_b}{t}\le(64e)^t\) and \(\min m_b\gg\log n\). At the same
time the operator estimate for the off-diagonal rectangles holds with
probability at least one half on doubling its expectation bound.

In the diagonal block of the reserved class use the protected
nearest-bit bipartite rounding on both axes, followed by its symmetric
Euler rounding. Each bipartite line changes \(O(\alpha m_b+1)\) sites
from its nearest bits. At any vertex a half-edge after symmetrization
requires a change on its row or column; there are \(O(\alpha m_b+1)\)
such edges and at most one additional edge toggled there on the odd
cycles. The final number of changes on that line is still
\(O(\alpha m_b+1)\). This choice retains the conditioned proof's
operator bound for the diagonal blocks, each of which has size at most
\(\max_b m_b\). [Protected line cost and symmetric rounding](thin_symmetric_margin_rounding.md#rounding-the-class-totals)

After the two lines' changes, there are at least four disagreements of
each orientation in every exterior class. The preceding affine-hull proof
now applies with \(P_1\). For every generating vector \(a\) used there,
\(\|a\|_1=O(d)\): apart from at most three label coordinates, its support
lies on the same \(2d\) rows of \(P_1\), and its entries have magnitude at
most four. The switch changes the lower block by
\(-2(xb^{\mathsf T}+bx^{\mathsf T})\), where \(b=e_i-e_j\) and \(x\)
has \(\|a\|_1\) nonzero entries of magnitude one, all outside \(i,j\).
Its norm is \(2\sqrt{2\|a\|_1}=O(\sqrt d)\), within the original spectral
error. In particular the class margins that fail the compression test
can be changed while retaining these estimates. The affine span gives
no discrete choice of margins with Gram exactly \(G_*\).
