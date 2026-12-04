# Almost linearly many completely orthogonal rows and columns

There is an absolute constant \(c>0\) such that every sufficiently large
multiple of four \(n\) admits a symmetric normalized real sign matrix with at least
\(c n/\log n\) rows orthogonal to every other row and at least as many
columns orthogonal to every other column. Both conclusions hold for the
same square. Permutations put the specified rows and columns at any
desired labels. The remaining pairs have no orthogonality guarantee.
The construction uses unrestricted real signs. At orders divisible by eight,
a doubling also places the square in the finite-field theta source.
The odd-parameter case of that source and full Hadamard existence
require additional conditions.

The earlier [simultaneous anchor construction](orthogonal_anchors.md)
uses all the sign patterns on its designated rows. Here each scale of a
Walsh transform supplies two sets of patterns. The ability to correct
integer sums on successively smaller coordinate blocks lets us work with
\(O(k\log k)\) patterns for \(k\) designated rows and columns.

## Coordinate classes and their multiplicities

Take a dyadic \(k\), later the largest power of two below
\(c_0 n/\log n\) for a sufficiently small constant \(c_0\).
Write \(H_b\) for the symmetric Walsh matrix of order \(b\), with
all-plus first row and column, ordered so that
\(H_{ab}=H_a\otimes H_b\) at dyadic orders. Write \(T_j\) for a skew
Hadamard matrix of dyadic order \(j\). Such matrices start at \((1)\)
and double by taking block rows \([T,T]\) and \([-T^t,T^t]\).

Build a \(k\)-row sign matrix \(W\). First include \(H_k\). For each
\(b=1,2,\ldots,k\) running over powers of two, include the two square
arrays
\[
       T_{k/b}\otimes H_b,\qquad -T_{k/b}^t\otimes H_b .
\]
Multiply each column by its first entry to make the first row all plus.
Put \(D_b=I_{k/b}\otimes H_b\). Subtracting the two arrays before
dephasing shows that there is a signed selector \(P_b\) with
\[
                        WP_b=2D_b .
\]
Its \(i\)-th column selects the two positions for column \(i\) of this
pair with the signs needed to undo the dephasing and take the
difference. Each supported row contains a single sign. Different scales
have disjoint row supports. Let \(Z\) select the initial \(k\) Walsh
columns in order and put \(E=WZ=H_k\). These \(k\) coordinate classes
will each contain one designated index. Write \(\delta\) for the
selector of the all-plus column of the initial Walsh matrix.

The width so far is \(q_0=k(1+2(1+\log_2 k))\). Fix a sufficiently large
even integer \(C\) and a sufficiently large odd integer \(M\), independent
of \(k,n\). Each column of a lower-scale pair (\(b<k\)) has multiplicity
\(C\). Choose \(4k\le r<5k\) such that \(Mr\equiv n\pmod k\), which is
possible since \(M\) is odd. Then \(4\mid r\) for \(k\ge4\). Append a
\(k\)-by-\(r\) sign matrix with orthogonal rows, again dephased on the
first row. At every sufficiently large admissible width \(r\) the
[partial-row theorem](partial_row_join.md) supplies \(r/2-o(r)>k\)
orthogonal rows. Give these last columns multiplicity \(M\).

All columns of the top-scale pair have multiplicity \(t\). All initial
Walsh columns have multiplicity \(d\). Choose positive integers satisfying
\[
       d+2t=(n-Mr)/k-2C\log_2 k ,
\]
with both comparable to the right-hand side. For small enough \(c_0\)
they are comparable to \(n/k\) and exceed an arbitrarily large constant
times \(\log n\). For example the ratio \(n/k\) exceeds
\(\log n/c_0\), whereas the two subtractions are at most
\(5M+2C\log_2 n\). Write \(c_s\) for the resulting class sizes and
\(q=q_0+r=O(k\log k)\). Every library has mutually orthogonal rows, so
\[
 W W^t=qI_k,\qquad W\operatorname{diag}(c)W^t=nI_k,\qquad Wc=n e_0 .
\]
Here \(e_0\) is the first coordinate of \(\mathbb R^k\).

Use the same classes on the two axes. In each designated row \(i\), all
entries of class \(s\) are \(W_{is}\), and in designated column \(i\)
they are likewise \(W_{is}\) throughout class \(s\). The two prescriptions
agree at their intersections since \(E\) is symmetric. The second Gram
identity already makes the designated rows pairwise orthogonal, and
likewise the designated columns.

## Integer totals for the remaining entries

Let \(B_{st}\) be the desired sum over the entire block of classes
\((s,t)\). We construct a symmetric integer \(B\) satisfying
\[
             WB=nZ^t,\qquad B_{st}\equiv c_sc_t\pmod 2 .
\]
The first identity expresses the anchor constraints after summing over
all columns in a class. Symmetry gives the corresponding row identity.

Let \(n_0=8k\lfloor n/(8k)\rfloor\). Start \(B\) with
\((n_0/k)ZEZ^t\), which has even entries and contributes \(n_0 Z^t\)
to \(WB\). Write \((n-n_0)/4<2k\) as a sum of distinct powers of two.
For each such digit \(b\) put \(U_b=P_bD_b^t/(2b)\). Since \(D_bD_b^t=bI\),
we have \(WU_b=I\). Add the symmetric matrix
\[
  G_b=4b(U_bZ^t+ZU_b^t-U_b E U_b^t)
     =2(P_bD_b^tZ^t+ZD_bP_b^t)-P_b E P_b^t .
\]
For the second expression use
\(D_b^t E D_b=bE\), which follows by writing \(E=H_{k/b}\otimes H_b\).
Thus \(G_b\) is integral, has uniformly bounded entries, and
\(WG_b=4bZ^t\).

Its parity is \(p_b p_b^t\), with \(p_b=P_b\mathbf1\bmod2\).
To remove this parity, let \(v_b=D_b\mathbf1/b\), the indicator of
the first position in each block of size \(b\). If \(b>1\), put
\(y_b=P_{b/2}D_{b/2}^t v_b\); then \(Wy_b=bv_b\).
Every block of size \(b/2\) contains at most one nonzero coordinate of
\(v_b\), so \(\|y_b\|_\infty\le1\). At \(b=1\) put \(y_1=\delta\),
which gives the same identity. The integer vector
\(\eta_b=P_b\mathbf1-2y_b\) lies in \(\ker W\), represents \(p_b\)
modulo two, and has maximum absolute entry at most three. Add
\(\eta_b\eta_b^t\) along with each \(G_b\). This gives even totals.

It remains to supply the desired parities. Let \(p_s\in\{0,1\}\) be
\(c_s\bmod2\). Since the multiplicities are constant within each library
and the first row of each is all plus, \(Wp=a e_0\), where \(a\) is the
sum of the widths of libraries of odd multiplicity. Every width is a
multiple of four. Only the initial Walsh array, the top-scale pair and
the added library can contribute, so \(0\le a\le 3k+r<8k\).
Write \(a/4\) in binary using dyadic \(b\le k\). For those digits set
\[
                y=\sum_b P_bD_b^t e_0,\qquad \xi=p-2y .
\]
Then \(Wy=(a/2)e_0\). The disjoint scale supports give
\(\|y\|_\infty\le1\) and \(\|\xi\|_\infty\le3\).
Adding \(\xi\xi^t\) to \(B\) proves both required identities.

The entries outside the initial Walsh-by-Walsh block are bounded by
an absolute constant. For a fixed position only one \(G_b\) can
contribute. Each scale position belongs to the supports of at most
two of the \(\eta_b\); the reference position can also receive the
\(b=1\) correction. In the initial block there is the additional term
of magnitude \(n_0/k\le n/k\).

## Distribute each total over individual lines

In class \(s\) let \(N_s=c_s-1\) if it contains a designated index and
\(N_s=c_s\) otherwise. Its designated row, when present, already has
full signed block-sum vector \(v^s=(c_t W_{it})_t\), where \(i\) is
its anchor label. Set \(v^s=0\) for other classes. The integer vector
\[
               z=(B_{s,*}^t-v^s-N_s\xi)/2
\]
lies in \(\ker W\). Indeed the numerator is even from the parities,
and \(Wv^s=n e_i\) on a designated class, zero otherwise.

For \(N=N_s\), split \(z=\sum_{h=1}^N a_h\) by independently rounding
each coordinate across the \(N\) lines. For coordinate \(j\), choose
a uniform subset of \(z_j\bmod N\) lines to receive
\(\lfloor z_j/N\rfloor+1\); the others receive \(\lfloor z_j/N\rfloor\).
For each line, the coordinate errors from \(z/N\) are independent,
centered and at most one in absolute value. Every component of
\(Wa_h\) has the same parity. An even number of lines have odd
parity because \(\sum_h Wa_h=0\). Split them equally between signs
\(p_h=1,-1\) and put \(p_h=0\) on the even lines. The integer vectors
\(w_h=(Wa_h-p_h\mathbf1)/2\) sum to zero.

We represent \(w_h\) in the Walsh bases at successive scales. At
scale \(k\), the coefficient vector is \(H_k^tw_h/k\). Each row of
\(H_k^tW/k\) has squared Euclidean norm \(q/k\), by \(WW^t=qI\).
Consequently a bounded-variable tail bound applied to the independent
rounding errors of a line makes every coefficient
\(O(\sqrt{(q/k)\log n}+1)=O(\log n)\) simultaneously: there are at
most \(nk\) coefficients over all lines and classes. The term involving
\(p_h\) changes each coefficient by at most one; its dependence on the
rounding is harmless. Fix a successful choice.

At a scale \(b\), write \(w\) for the current integer residual on a
line. Its coefficients \(D_b^tw/b\) sum to zero across lines at
every coordinate. Round them to integers \(l_{b,h}\) with coordinate
sums zero, using floors and ceilings, and subtract \(D_b l_{b,h}\)
from the residual. In a block of size \(2b\) the residual just after
rounding is \(H_{2b}(\epsilon_1,\epsilon_2)^t\), where each half of
the coefficient error has entries of magnitude less than one.
The two child blocks have coefficient vectors
\(\epsilon_1+\epsilon_2\) and \(\epsilon_1-\epsilon_2\) in their own
Walsh bases. Thus all coefficients after the first scale have absolute
value at most two, uniformly in the number of scales. At \(b=1\) the
residual is integral and is removed exactly. In particular
\[
       w_h=\sum_b D_b l_{b,h},\qquad \sum_h l_{b,h}=0\quad\text{for each }b .
\]

Replace \(a_h\) by
\[
        a'_h=a_h-p_h\delta-\sum_b P_b l_{b,h}.
\]
These integer vectors lie in \(\ker W\) and sum to \(z\).
The full signed profiles \(u_h=\xi+2a'_h\) now have the desired
parity and sum \(B_{s,*}^t-v^s\). Their difference from their
mean \((B_{s,*}^t-v^s)/N_s\) is \(O(\log n)\) in the top pair's
classes and \(O(1)\) in every other class. This last bound uses
the disjoint row supports of the \(P_b\); a coordinate receives at
most one Walsh correction. Give the corresponding columns in class
\(s\) the same list of full profiles.

## Fill the ordinary rectangles

Subtract from every profile the contribution of its fixed designated
entry in each column class that has one, and do the same on the other
axis. The two requested totals for the ordinary part of every block
agree. They both count \(B_{st}\) less its fixed row and column sums,
with the fixed corner restored if counted twice. The row targets have
the parity of \(N_t\), and the column targets the parity of \(N_s\).

Every signed row target in this rectangle has magnitude at most
\(N_t/3\), with the analogous bound for columns. To verify constants,
the mean contribution \(B_{st}/N_s\) is bounded absolutely when
both classes are designated, since then \(N_s\asymp n/k\) and
\(|B_{st}|\le n/k+O(1)\). It is bounded absolutely for all other
pairs by the uniform bound outside that block. A fixed row contributes
at most \(c_t/N_s\) to the mean; a fixed column costs at most one more
when removed. First take the constant multiplicities \(C,M\) large
compared with the absolute lower-scale rounding bound, then take
\(c_0\) small so the multiplicity of the top pair dominates its
\(O(\log n)\) rounding bound. These choices establish the claimed
one-third bound in every block.

The ordinary block can be completed by a binary matrix with those
margins, interpreting a positive sign as one. Here is the elementary
Gale–Ryser check. For a block of \(a\) rows and \(b\) columns the row
degrees lie in \([b/3,2b/3]\) and the column degrees in \([a/3,2a/3]\).
For \(j\le a/3\), the sum of the column degrees capped at \(j\) is
\(bj\), bounding the top \(j\) row degrees. For \(a/3\le j\le a/2\)
that sum is at least \(ab/3\ge 2bj/3\). If \(a/2\le j\le2a/3\), the
bottom \(a-j\) rows supply at least \(b(a-j)/3\ge b(2a/3-j)\), which
covers the sum of column excesses above \(j\). For \(j\ge2a/3\) there
is no excess. These are all the inequalities, and the total degrees agree.

Fill off-diagonal rectangles in transpose pairs. A diagonal rectangle
has identical row and column degrees, so its realization can be made
symmetric. To see this, view any binary realization as a directed graph
with optional loops. Set aside its loops and pairs of opposite arcs.
The remaining directed arcs have equal in- and out-degrees and split
into edge-disjoint simple directed cycles. Replace an even cycle by both
orientations of a matching around the cycle. On an odd cycle, if some
vertex has no loop, add a loop there and match the remaining vertices
in order along their path. If all its vertices already have loops,
remove one loop and join its vertex to both neighbors, then match the
remaining path. Insert both orientations of each chosen edge.
In each case every vertex retains its row and column degrees, counting
a loop once. No edge can conflict with another cycle, since the original
residual arcs contained no opposite pair.

Every ordinary line now has signed profile
in \(\ker W\), so its inner product with each designated line is
zero. The designated lines are pairwise orthogonal on both axes, as
checked at the start. Their first row and column are all plus.

For \(8\mid n\) one may further require membership in the
[binary theta source](theta_even_source.md). Apply the unrestricted
construction at order \(n/2\) and tensor with the symmetric Walsh
matrix of order two. The original square has its first row and column all
plus and every other row and column balanced. Therefore its off-diagonal
inner products are multiples of four: two balanced words have even
Hamming distance. The tensor doubles all surviving inner products,
yielding the two required Gram congruences modulo eight. It doubles the
number of completely orthogonal lines on each axis as well.

The [finite replay](../code/multiscale_anchors.py) constructs full sign
squares at orders 1724 and 2492 and checks each of eight designated rows
and eight columns against every label. Both choices use all four binary
digits available at \(k=8\). At order 2492 the replay also checks the
one-third margin bound before filling each ordinary rectangle. The uniform
bound is the argument above.

## Further extension

The half-width partial frame theorem here supplies the final rectangular
library at width \(r\); using a longer list of rows in that same library
does not increase the number of rows in the other libraries. This
construction has to allocate at least \(2k\) positions to each dyadic
scale, even with class size one. Its \(\log_2 k+1\) scales thus require
\(n\ge 2k(\log_2 k+1)\). A positive constant fraction of fully clean
rows and columns would need another way to carry the integer residual
between scales. Iterating the theorem on the ordinary part would
also have to preserve its individual rectangular margins and its
cross inner products with all previously designated lines.

There is an exact reduction if we keep all the designated rows and
columns fixed. After reordering, write the symmetric square as
\[
 X=\begin{pmatrix} E & A\\ A^t&D\end{pmatrix},\qquad
 E=H_k,\qquad d'=n-k .
\]
Full orthogonality of the designated rows gives \(AA^t=d'I_k\) and
\(AD=-EA\). In coordinates on the designated subspace and the
orthonormal image of \(A^t/\sqrt{d'}\), the action of \(X\) is
\[
          \begin{pmatrix}E&\sqrt{d'}I\\ \sqrt{d'}I&-E\end{pmatrix}.
\]
This block squares to \(nI_{2k}\) and has trace zero. Thus the square
has at least \(k\) eigenvalues equal to each of \(+\sqrt n,-\sqrt n\).
The remaining action is on the \((n-2k)\)-dimensional subspace
\(\ker A\) of the ordinary coordinates.

Write \(P=I-A^tA/d'\) for the projector onto that subspace. A symmetric
Hadamard completion with the prescribed anchors exists exactly when
there is a real symmetric matrix \(S=PSP\) satisfying
\[
           S^2=nP,\qquad -A^t E A/d'+S\in\{-1,1\}^{d'\times d'} .
\]
Indeed the fixed action on the image of \(A^t\) forces the first term of
this prospective corner, and the invariant-subspace formula supplies
all remaining Gram equations. In particular an arbitrary Hadamard matrix
of order \(n-2k\), even when one is available, still has to meet the
displayed entry condition after transport to \(\ker A\). The latter
contains no coordinate axis, since every column of \(A\) is a sign vector.

### A volume bound for rounding arbitrary kernel residuals

Suppose \(W\) is any \(k\)-by-\(q\) sign library containing a Hadamard
submatrix of order \(k\). Let its positive integer class sizes \(c_j\)
satisfy \(\sum c_j=n\) and \(W\operatorname{diag}(c)W^t=nI_k\). Fix a
constant \(A>0\) and an integer \(N\ge2\). Assume that **for every**
\(z\in\Lambda=\ker W\cap\mathbb Z^q\) there is \(z'\in\Lambda\) with
\[
                     |z_j/N-z'_j|\le A c_j \qquad(1\le j\le q).
\]
Then
\[
        \frac{k}{2}\log k-k\log\gcd(k,n)\ \le\ C_A n .
\]
In particular, for dyadic \(k\ge4\) and \(n\equiv4\bmod8\), this
uniform rounding guarantee requires \(n=\Omega_A(k\log k)\).
The bound concerns arbitrary kernel residuals. A construction controlling
only the profiles arising from its particular block totals could avoid it.

To prove it, write \(V=\ker_{\mathbb R}W\) and \(L=W\mathbb Z^q\).
The contained Hadamard block \(H\) has \(HH^t=kI\), so \(k\mathbb Z^k
\subset L\). The weighted Gram also gives \(n\mathbb Z^k\subset L\).
Thus \([\mathbb Z^k:L]\le\gcd(k,n)^k\). The kernel covolume in its
Euclidean span is
\[
 \det\Lambda=\frac{\sqrt{\det(WW^t)}}{[\mathbb Z^k:L]}
             \ \ge\ \frac{k^{k/2}}{\gcd(k,n)^k}.
\]
For the identity, adjoin to an integer basis of \(\Lambda\) any lifts of
a basis of \(L\); together they are a basis of \(\mathbb Z^q\). Their
unit volume is the kernel covolume times the volume of the projections
of the lifts onto \(V^\perp\). On \(V^\perp\), \(W\) scales
\(k\)-volume by \(\sqrt{\det(WW^t)}\). The lower bound uses
\(WW^t\succeq HH^t=kI\).

For any \(x\in V\), approximate \(N^j x\) by a lattice point with
error bounded by a fixed fundamental parallelepiped, then apply the
assumed rounding \(j\) times. The coordinate errors are at most
\(A c_i(1+N^{-1}+\cdots+N^{1-j})+O_\Lambda(N^{-j})\).
Taking a limit, using discreteness of \(\Lambda\), shows that translates
of \(K=V\cap\prod_i[-2Ac_i,2Ac_i]\) cover \(V\). Thus
\(\det\Lambda\le\operatorname{vol}_{q-k}(K)\).

By Cauchy–Binet applied to an orthonormal basis of \(V\), some projection
onto \(q-k\) coordinate axes has volume factor at least
\(\binom{q}{k}^{-1/2}\). The projected section lies in the projected
box. Its volume is at most the product of the corresponding \(4Ac_i\),
so
\[
       \det\Lambda\le\binom{q}{k}^{1/2}\prod_{i=1}^q\max(1,4Ac_i)
                       \le \exp(C_A n).
\]
Here \(q\le n\) and \(\sum_i\log c_i\le\sum_i c_i=n\). Combining the
two covolume bounds proves the claim.
