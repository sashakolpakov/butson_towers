# A mod-8 starting point for the regular-core walk

At every order \(n=8L+4\), \(L\ge1\), we construct a normalized sign
matrix \(Y\) whose first row and column are exactly orthogonal to all the
others and whose Gram matrix equals \(nI\) modulo 8. For \(L\ge2\) it
has specific directions in which the squared length under \(Y^T\) is
only 4. One layer of six-row moves raises this length to at least
\(n-8\) in each of \(\lfloor L/2\rfloor\) specified orthonormal
directions, while preserving both margins and the congruence. By
choosing the starter, we can obtain the exact Hadamard Gram form on
an explicit subspace of dimension linear in the order. On a different starter, a sequence of logarithmically many moves decreases
the full Gram energy at each step by a factor at most one half plus a
term tending to zero.

Modular Hadamard matrices alone are known at larger moduli. In
particular, Eliahou and Kervaire give mod-32 constructions at every
multiple of four. Our question concerns moves within the exact-margin
state space. [Eliahou and Kervaire, §3.2](https://morfismos.cinvestav.mx/sites/default/files/Upload/vol07-n2-2.pdf)

## The starting matrix

Put \(N=4L\) and \(m=N/2+1\), so \(n=4m=2N+4\). Index the binary core
\(G\) by three special indices and \(N\) pairs \((i,0),(i,1)\).
Assign \(c_i\in\{000,011,101,110\}\), using each triple \(L\) times.
All operations on bits are in \(\mathbb F_2\). Choose a binary array
\(h\) subject to
\[
 h_{ii}=[c_i=000],\qquad h_{ij}+h_{ji}=c_i\cdot c_j\ (i\ne j),
 \qquad \sum_j h_{ij}=p
\]
for one fixed bit \(p\). Choose the entries above the diagonal on the
first \(N-1\) indices freely. Transposition fixes their reverses, and
the first \(N-1\) row parities fix the edges to the last index. The
last parity follows by summing all the equations. Indeed the diagonal
sum is \(L\) modulo two and the sum of \(c_i\cdot c_j\) over unordered
pairs is \(3\binom{2L}{2}\equiv L\). This gives
\(2^{\binom{N-1}{2}}\) different labeled arrays for each \(p\).

Let \(D\) have column \(c_i\) at both members of pair \(i\). Set
\[
 F_{(i,b),(j,e)}=[e=b+h_{ij}],\qquad
 G=\begin{pmatrix} I_3&D\\D^T&F+I_{2N}\end{pmatrix}.
\]
The lower-right addition toggles the diagonal. Every row and column
of \(G\) has weight \(N+1\). A special row has its diagonal one and
meets both copies of \(2L\) types carrying its bit. An ordinary row
starts with \(N\) ones in \(F\). A nonzero type adds two special ones
and loses a diagonal one. Type zero gains a diagonal one. The same
count applies to columns.

Over \(\mathbb F_2\), \(DD^T=0\) because columns occur in pairs, and
\(DF^T=0\) because each row of \(F\) meets each pair once and
\(\sum_i c_i=0\). The mod-two dot product of any two rows of \(F\) is
the parity of the number of labels where their chosen bits agree.
This parity is zero since \(N\) is even and their orientation rows
have the same parity. Finally \(F+F^T=D^TD\) by the transpose
equations, including the diagonal blocks because every type has even
weight. Block multiplication gives \(GG^T=I\) over \(\mathbb F_2\).

Border \(2G-J\) by an all-one first row and column to obtain \(Y\).
The exact margins give the orthogonality of both borders. For distinct
core rows \(a,b\), the full sign inner product is
\(4(|G_a\cap G_b|-(m-1))\). Both terms inside the parentheses are
even. This proves the mod-8 assertion.

## The short directions

Let \(P_i=e_{i,0}+e_{i,1}\) in the full row or column index space, and
let \(t_i=2h_{ii}-1\). Summing the two sign rows in pair \(i\) gives
twice the sign vector \((1,2c_i-\mathbf1)\) on the four special columns
and \(2t_i P_i^T\) on the ordinary columns. Indeed the two entries in
any foreign ordinary column cancel. At both of their own columns
they agree with value \(t_i\). An identical formula holds for column
sums. Thus if \(c_u=c_v\) and \(x=(P_u-P_v)/2\), then
\(\|x\|=1\), \(Y^Tx=2t_ux\) and \(Yx=2t_ux\). More generally
there are \(N-4\) independent pair-sum directions of singular value 2,
obtained by taking coefficients of sum zero within each type.

For two different labels of the same type, the inner products of one
sign row from the first with the two rows from the second sum to 8.
The four special entries contribute 8 and the contribution from the
other pair's own columns cancels. Consequently the displayed starter
fails mod 16 for every \(L\ge2\), regardless of the free choices.

## Six rows suffice to leave the pairing

Fix \(u,v\) of the same type. Among labels \(j\ne u,v\) pick two
helpers \(s,t\) with the same value \(d=h_{uj}+h_{vj}\). Select both
rows from each helper and one row each from \(u,v\), using bits
\(b_u,b_v\) with \(b_u+b_v=1+d\). In each core column having odd
weight among these six rows, complement all six entries. Call these
columns active. No border entry changes.

This operation is the binary linear map \(T=I+ww^T\) on each core
column, where \(w\) indicates the selected rows. Since \(w\) has even
weight, \(TT^T=I\). To check the exact margins, consider the possible
columns.

* The special columns have even weight because the two singleton
  types agree and both helpers occur in pairs.
* At a helper label the ordinary rows from that helper contribute
  zero or two ones in each column. The other helper contributes one.
  The singleton rows disagree by the choice of \(d\), giving one more
  one. Both columns are inactive.
* At any other label outside \(u,v\), the two helpers contribute
  two ones. Both columns are active exactly when the singleton rows
  disagree, or equivalently when \(h_{uj}+h_{vj}=d\). Each active
  column has three ones, and each selected row has one one across
  that pair of columns.
* At \(u\) and \(v\), the two helpers again contribute two ones.
  Before toggling the core diagonal, the singleton rows either
  disagree at both labels or agree at both, since \(h_{uv}=h_{vu}\)
  and \(h_{uu}=h_{vv}\). Let \(a=1\) in the disagreement case and
  \(a=0\) otherwise. After the diagonal toggles the active columns
  are \((u,b_u+a)\) and \((v,b_v+a)\). Their weights are both three.
  The singleton row from \(u\) has bit \(h_{uu}\) in the first and
  \(1-h_{uu}\) in the second, and the singleton row from \(v\) has
  the reverse. For either helper \(j\), transposition and \(c_u=c_v\)
  give \(h_{ju}+h_{jv}=d\), so each helper row takes opposite bits in
  these two columns as well.

Each active column and each selected row on the active set are thus
half full, as required. Also \(G\) is invertible modulo two and
\(T\) is not a permutation, so this move cannot just permute rows.

Write \(A\) for the number of active columns and \(Y'\) for the new
sign matrix. On an active column the two singleton signs disagree.
The change in \(Y^Tx\) is minus twice the original sign in the chosen
row from \(u\). The original vector is supported on the four columns
of \(u,v\); exactly two are active. On those two the change is minus
twice the old coordinate. Hence
\[
                 \|(Y')^Tx\|^2=4+4(A-2)=4A-4.
\]
Among all \(N-2\) other labels a majority choice of \(d\) gives
\(A\ge N-4\), since its helpers are inactive and there are two
exceptional active columns.

To obtain a layer, reserve all four labels of a move before choosing
the next. At stage \(k\), starting at zero, \(N-4k\) labels remain.
For \(k<\lfloor N/8\rfloor\) at least two have the same type.
Take these as \(u,v\), use the majority difference among the remaining
\(N-4k-2\) candidates, and choose two helpers from that majority.
Then \(A\ge N-4k-4\ge N/2\). Distinct moves use disjoint rows,
including the unselected partners used to define \(x\). They commute
and preserve each other's length calculation. The resulting
\(\lfloor N/8\rfloor\) vectors \(x\) are orthonormal, and each
squared length is at least \(2N-4=n-8\). This bound concerns the
listed vectors individually. Their images may have large mutual
inner products.

## Prescribing actual Gram eigenvectors

We now choose the starter along with the moves. Let \(w=2\lfloor
L/2\rfloor\), let \(Q\) be the least power of two at least \(w\), and
assume \(L\ge2\). Choose the largest integer \(k\le\lfloor L/2\rfloor\)
with \(4k+Q+1\le4L\) when \(L\) is even. When \(L\) is odd require
\(k\) even and \(5k+Q+1\le4L\). There are \(k\) disjoint moves for
which each contrast \(x_i\) is an **eigenvector** of \(Y'Y'^T\),
with eigenvalues
\[
 \lambda_i =
 \begin{cases}
 n & L\text{ even},\\
 n-8,n+8\text{ in alternating order} & L\text{ odd}.
 \end{cases}
\]
Originally all these vectors had eigenvalue 4. At even \(L\),
\(k=L/2\). At odd \(L\), pairing a low and a high vector gives a
normalized sum of squared image length exactly \(n\). These sums
span a \(k/2\)-dimensional subspace on which the compressed Gram
form is \(nI\), although these sums are not eigenvectors. Since
\(Q<2L\), the dimension with exact compression is at least
\(L/5-O(1)\) for either parity.

Choose \(2k\) singleton labels of type zero to form the pairs
\((u_i,v_i)\). Each move will use bits \(b_{u_i}=b_{v_i}=0\).
Reserve \(Q/2\) additional **pairs of labels** for observations, and
when \(L\) is odd, one more such pair for each even-numbered move.
The two labels of an observation pair must have the same nonzero
type. There are \(3\lfloor L/2\rfloor\) such disjoint pairs available.
Use \(2k\) of the other labels as helpers and retain a pivot distinct
from all those used so far.

Prescribe a ternary observation matrix \(W\) with \(k\) rows, one
column for each observation label. On the common pairs take the
first \(k\) rows of a weighing matrix of order \(Q/2\) and weight
\(w/2\), repeating each column twice. Give each private pair the
value \(+1\) in both columns in its owner's row and zero elsewhere.
The rows of \(W\) are orthogonal. Their weights \(w_i\) are all \(L\)
when \(L\) is even, and alternate \(L-1,L+1\) when \(L\) is odd.
The dyadic weighing matrix exists at every requested weight. The
replay implements the original doubling recurrence.
[Geramita, Pullman and Wallis, *Families of weighing matrices*, theorem and Corollary 2](https://doi.org/10.1017/S0004972700040703)

Write \(S_{ab}=(-1)^{h_{ab}}\). The transpose rule multiplies a
reversed sign by \((-1)^{c_a\cdot c_b}\). In particular this factor
is one at every singleton. The following instructions set both
orientations of each edge by that rule.

* Start with the type rule \(h_{ab}=[c_a>c_b](c_a\cdot c_b)\) away
  from the diagonal. Thus \(S_{u_i v_i}=1\) and the two singleton
  labels have equal signs to any exterior label. At each of their two
  designated helpers, change these signs to \(+1,-1\) respectively.
* In each observation pair \((a,b)\) set \(S_{ab}=+1\). Between two
  observation pairs use a checkerboard of signs, alternating along
  both axes. Every exterior label other than a singleton has opposite
  signs to the two observation labels.
* If \(W_{ia}=W_{ib}\ne0\), assign \(S_{u_i j}=-W_{ij}\) and
  \(S_{v_i j}=W_{ij}\) at both labels \(j=a,b\). On a zero pair give
  both singleton labels the same signs, alternating across \(a,b\).

Before solving the parities, the two singleton rows of each move
have equal parity. Their differences at their two own labels
cancel, their helpers contribute two differences, and \(w_i\) is
even. The two rows of an observation pair also have equal parity.
At their own labels the contributions cancel. Every other
observation pair and each pair of singleton labels contributes an
even difference. Every remaining label contributes one difference,
and their number is even. Completing the parities at the pivot
therefore changes both edges to a singleton pair in the same way
and both edges to an observation pair in the same way. This preserves
the specified equality or opposition at the pivot.

We check all coordinates of the eigenvector equation. Write
\(y_i=(Y')^Tx_i\). It is zero in the four special columns. At each
ordinary label \(j\) it has opposite coordinates \((z_j,-z_j)\), where
\[
                 z=e_{u_i}-e_{v_i}+2W_i.
\]
Here \(W_i\) is extended by zero outside the observations. To check
the signs at the singleton labels use \(h_{u_i u_i}=1\),
\(h_{u_i v_i}=0\) in the exceptional-column calculation above.
The vectors \(y_i\) are mutually orthogonal with squared lengths
\(\lambda_i=4+8w_i\).

* Each special row has equal values on the two columns of every
  ordinary label, so its dot product with \(y_i\) vanishes.
* Before switching, an ordinary row \((a,b)\) has dot product
  \(2(-1)^b[(S+T)z]_a\), where \(T=\operatorname{diag}(t_a)\)
  and \(S+T\) has zero diagonal. For an observation label \(a\), the
  other observation pairs give zero by alternation. Its mate contributes
  \(2W_{ia}\), while the singleton labels contribute
  \(S_{a u_i}-S_{a v_i}=-2W_{ia}\). These rows stay fixed. At every
  exterior label outside the helpers and singletons, both terms vanish
  separately.
* For a helper of move \(j\), the signs contributing to the two
  labels of each observation pair alternate. Switching affects both
  labels together, preserving the cancellation. At its own move's
  two singleton labels exactly one column at each is switched, so
  the two signs within each label become equal and contribute zero.
  At the singleton labels of any other move the two contributions
  cancel by the type rule.
* For a singleton label of move \(j\), the observation contribution
  to \([(S+T)z]_a\) at \(a=u_j\) is
  \(-2\langle W_j,W_i\rangle\), because zero pairs alternate.
  At \(v_j\) the sign reverses. The singleton contribution itself
  is respectively \(-1,+1\) when \(j=i\) and zero otherwise. Thus
  the original two unselected partner rows already have the required
  dot products \(+\lambda_i/2,-\lambda_i/2\) at \(u_i,v_i\).
  The selected row at \(u_j\) changes by \(y_j-Y^Tx_j\) and the
  one at \(v_j\) changes by its negative, since these two rows have
  opposite signs on the active set. The original \(Y^Tx_j\) has
  equal coordinates at each ordinary label, so it is orthogonal
  to \(y_i\). The selected dot products change by
  \(+\lambda_i,-\lambda_i\) at move \(i\) and zero elsewhere.

This gives \(Y'y_i=\lambda_i x_i\) throughout the matrix. The same
layer leaves at least \(N-4-k\) independent directions with squared
singular value exactly 4. To see this, write \(x=\sum_j a_j P_j\)
with coefficient sum zero within each type. Impose \(a_u=a_v\) for
the two singleton labels of every move. This costs at most \(k\)
dimensions out of \(N-4\).

Both the move increment and its transpose kill \(x\). In the row
calculation every whole active column pair has opposite signs within
each selected row. The two exceptional columns also have opposite
signs there, and their coefficients \(a_u,a_v\) agree. In the
column calculation each helper contributes a pair of opposite signs
on every active column, and the two singleton rows have opposite
signs and equal coefficients. For the original matrix both \(Yx\)
and \(Y^Tx\) equal \(\sum_j 2t_j a_j P_j\). This vector satisfies the
same constraints because the two singleton labels have the same
type. Thus \(Y'Y'^Tx=4x\). In particular, for large \(L\) the endpoint
still has \(\sigma_{\min}(Y')^2\le4\).
Its squared sign-Gram error is at least \((N-4-k)(n-4)^2\).
Since \(k\le L/2\), this is of order at least \(n^3\) for large \(L\).

There is a minimum length requirement even for a different sequence
of moves from this starter. Any update confined to six rows or six
columns that preserves both margins has real rank at most five: on
the changed rows the sum of all row increments is zero, and on changed
columns the transposed argument applies. After \(s\) such updates the
total change has rank at most \(5s\). The original \((N-4)\)-dimensional
left singular subspace at squared value 4 intersects the left kernel
of the total change in dimension at least \(N-4-5s\). On this
intersection the squared length under the new transpose remains four
times the original squared length. The min-max principle therefore
requires at least \(\lceil(N-4)/5\rceil\) updates to raise every squared
singular value above 4. This argument allows row and column moves to
alternate and makes no assumption about their probabilities.

The odd case reflects a parity restriction on every six-row move
above. The two orientation rows have the same parity, their
differences at their own labels cancel, and changing singleton
orientation complements a set of \(N-2\) foreign labels. Thus an
even number of foreign labels have disagreeing singleton signs.
Removing the two helpers leaves an even number \(s\) of active ordinary
pairs. The new squared length is \(4+8s\equiv4\pmod{16}\). At odd
\(L\), \(n\equiv12\pmod{16}\).

## Randomizing the remaining signs

The prescribed eigenvectors are compatible with a global energy bound.
Partition the labels into the singleton pairs of the moves, the
observation pairs, and individual exterior labels. For every unordered
pair of distinct parts draw an independent fair sign and multiply the
entire orientation block, and its transpose, by that sign. Omit the
prescribed nonzero singleton-to-observation blocks and the edges from
a singleton pair to its own helpers. Perform the pivot parity
completion last. The changes multiply both edges from a singleton or
observation pair together. They preserve the equalities, oppositions
and pair parity checks in the eigenvector proof. The active columns
are still determined by \(W\) and the fixed internal singleton edges.
This is the optional randomized law in the replay.

Both before and after the moves, this law gives operator norm
\(O(\sqrt n)\) with probability \(1-\exp(-\Omega(n))\). To see this,
first omit pivot completion. The four special rows and columns
contribute \(O(\sqrt n)\) in operator norm. In the ordinary blocks
the fixed internal edges and own-helper edges have bounded row and
column support. The remaining fixed nonzero part, from singletons
to observations, is a row and column repetition of signed copies of
\(W\), each coordinate repeated at most four times. At a nonzero
observation entry the move flips the first row of each singleton
label, a fixed choice of row signs across this block. Its transpose
block is fixed as well. Their norms are \(O(\|W\|)=O(\sqrt n)\),
since \(W\) has orthogonal rows of weight at most \(L+1\).
Pivot completion changes entries only in two ordinary rows and two
ordinary columns, with norm \(O(\sqrt n)\).

For the centered part \(R\), the independent variable on parts
\(i,j\) fills a block and its reverse, each of at most four ordinary
rows and four ordinary columns. Even after switching, the coefficient
of this sign in \(x^TRy\) has absolute value at most
\(4(\|x_i\|\|y_j\|+\|x_j\|\|y_i\|)\), where the subscripts restrict
to these parts. For unit \(x,y\) the squared coefficients sum to at
most 32. The elementary exponential bound for independent signs
therefore gives
\(\Pr(|x^TRy|\ge t)\le2\exp(-t^2/64)\).
Take a \(1/4\)-net of the unit sphere of size at most \(9^n\). A
union bound over both net points with \(t=32\sqrt n\) and the usual
net approximation give \(\|R\|\le64\sqrt n\) except with exponentially
small probability. Applying this estimate at both endpoints proves
the norm bound there. It follows that
\(\|YY^T-nI\|_F^2=O(n^3)\) at both endpoints with the same probability.
This upper bound does not prescribe the sign of the energy difference.

## Repeated decreases in the total energy on the same walk

Write \(F(Y)=\|YY^T-nI\|_F^2\). At every sufficiently large
\(n=8L+4\) there is a regular mod-8 starter and a sequence of
\(s\) legal moves from it such that
\[
 F(Y_{j+1})\le
 \left(\tfrac12+O(\sqrt d\,n^{-1/4})\right)F(Y_j),
 \qquad 0\le j<s,\qquad d=2^s=o(\sqrt n).
\]
The constant is absolute. One can take
\(s=\lfloor\gamma\log_2 n\rfloor\) for any fixed \(0<\gamma<1/2\).
Every step is a single binary transvection and preserves both exact
margins. The bound is uniform over the free signs in the starter.
With independent fair signs the starting energy is \(O(dn^3)\)
and the final energy is \(O(n^3)\), simultaneously with probability
\(1-\exp(-\Omega(n/d))\). Thus any fixed number of these decreases
can start at cubic energy. When \(d\) grows, the starting energy
grows by the corresponding factor. The regular binary core energy is
\(F(Y)/16\).

**The moves.** Reserve \(s\) disjoint pairs of type-zero anchors
\(u_j,v_j\) and a spare parity pivot. Within each type, partition
the other labels into full groups of \(d\) identical types, setting
aside the remainder. Index each group by \(b\in\{0,1\}^s\). Let \(a\)
be the number of groups, discarding one if necessary to make
\(ad/2\) even. The central natural rows and columns have size
\(h=2ad=n-O(d+s)\) and form all but \(O(d)\) rows and columns.
These choices fit for all sufficiently large \(n\) under the
stated bound on \(d\).

Assign one common orientation sign between each ordered pair of
different groups, choosing the signs freely up to the transpose
equation; use \(+1\) between distinct labels of the same group.
Give each whole group identical orientations to any exterior label.
In particular let every \(u_j\) have sign \(+1\) and every \(v_j\)
sign \(-1\) to every central label. At other foreign labels the two
anchors of each move agree, with \(S_{u_jv_j}=1\). Complete the
parities at the pivot. All members of a group had the same parity
before this operation; the diagonal depends only on their common
type. The two anchors of each move also had the same parity because
\(ad\) is even. Pivot completion preserves the asserted equalities.

At step \(j\) select the zero-bit rows of \(u_j,v_j\) and both
natural rows at all \(ad/2\) central labels with \(b_j=0\).
Complement the selected entries of each core column having odd
selected weight. Precisely the following columns are active at this
step:

* Both natural columns of every central label with \(b_j=1\).
* One natural column at each of \(u_j,v_j\), as in the six-row
  exceptional-column calculation.

To verify this also after the previous steps, observe that both
natural rows of each selected central label have always been
toggled together at each affected column. They still contribute
one bit at any foreign column. A central label's own columns were
never active at an earlier step which selected its rows, so its
diagonal exception is intact. The central rows still have one bit
across both columns of each foreign central label, since previous
steps always toggled central columns in complete pairs. The present
anchor rows have yet to move and their columns have remained
inactive. Thus at a selected central label the selected weight is
even, by the diagonal exception and the disagreement of the two
anchors. At an unselected central label the weight is \(ad/2+1\),
half the number of selected rows. Every other nonanchor column is
even, including earlier anchor columns. The two active anchor
columns each have half the selected weight, and each selected row
has opposite bits across them. These observations prove the
induction and the margin assertions. Mod-8 follows throughout from
the binary orthogonal transvection, which has an even number of
selected rows.

Each step also changes a short direction of the starting matrix.
For \(x_j=(P_{u_j}-P_{v_j})/2\) the squared image length was 4.
Its selected singleton rows have opposite bits on the active set,
of size \(ad+2\). The same four-coordinate calculation as above gives
\(\|Y_{j+1}^T x_j\|^2=4ad+4\). Later steps leave all four defining
rows of \(x_j\) alone.

**The energy estimate.** On the central indices ordered by group,
clone bits and natural bit, define
\[
 B=\begin{pmatrix}1&-1\\-1&1\end{pmatrix},\qquad
 K=\begin{pmatrix}1&-1\\1&1\end{pmatrix}.
\]
Let \(R\) record the signs between groups, with diagonal \(+1\).
Ignoring the natural diagonal corrections, the central sign
matrix after \(j\) moves is, in the corresponding bit order,
\[
     R\otimes K^{\otimes j}\otimes J_2^{\otimes(s-j)}\otimes B .
\]
Indeed step \(j\) negates exactly the central rectangle with row bit
zero and column bit one. Extend this tensor product by zeros to a
full-order matrix \(M_j\). The \(O(d)\) omitted rows and columns
give a Frobenius error \(O(\sqrt{nd})\). Within the central matrix
only the disjoint \(2\)-by-\(2\) blocks of individual labels differ:
intragroup off-diagonal signs were chosen equal to \(R_{ii}=1\).
Those blocks have bounded operator norm and total Schatten 4-norm
\(O(n^{1/4})\). Thus
\[
 \|Y_j-M_j\|_{S_4}=O(\sqrt{nd}),\qquad
 \|M_j\|_{S_4}\ge \|M_j\|_F/n^{1/4}=h/n^{1/4}=\Omega(n^{3/4}).
\]
The error in the fourth moment is consequently a relative
\(O(\sqrt d\, n^{-1/4})=o(1)\), uniformly over all stages and free
signs. The fourth moments of \(J_2\) and \(K\) are 16 and 8, so
\(\|M_{j+1}\|_{S_4}^4=\|M_j\|_{S_4}^4/2\) exactly.

To pass from fourth moments to the energy, note that for \(j<s\)
the model rank is at most \(a2^j\le ad/2=h/4\). Cauchy–Schwarz on
its singular values gives \(\|M_j\|_{S_4}^4\ge 4h^3=(4-o(1))n^3\).
The sign entries give \(F(Y_j)=\|Y_j\|_{S_4}^4-n^3\), whence
\(F(Y_j)\ge(3-o(1))n^3\) before each move. Subtracting \(n^3\)
from the halved fourth moment and using this lower bound proves the
energy contraction. At the last stage the analogous rank bound is
\(h/2\), still giving \(F(Y_s)\ge(1-o(1))n^3\).

For independent fair signs, the bilinear-form/net estimate above
gives \(\|R\|_{\rm op}=O(\sqrt a)\) except with probability
\(\exp(-\Omega(a))\); each free sign occurs in an entry and its
transpose. Then \(\|M_s\|_{\rm op}=O(\sqrt{ad})=O(\sqrt n)\), and
its fourth spectral moment is \(O(n^3)\). Every earlier model fourth
moment is exactly \(2^{s-j}\) times the last. Applying the relative
error bound yields the asserted simultaneous energy estimates.
No independence between successive steps is needed. The terminal
cubic lower bound shows where this construction stops.

At order 260 with seed 3, the one-stage starter uses 126 selected
rows and 126 active columns. Its binary-core energy falls from
6,945,408 to 3,010,080. A three-stage starter at the same order
and seed follows the exact sequence
31,953,920, 17,419,776, 9,931,776, 5,989,632.

## Flipping one entry of every ordinary two-by-two block

Another starter at each \(L\ge2\) admits a move that affects every
ordinary block, including pairs that stayed short in the preceding
walk. The recipe below constructs this starter separately. To append
the move to a particular previous walk its terminal margins must be
checked in the state actually reached.

Choose \(b=011\), one of the four types. Let \(v\) select those
two special coordinates and the zero-bit column from every natural
pair. Use common orientation parity zero and write
\[
 a_i=c_i\cdot b\pmod2,\quad r_i=(-1)^{a_i},\quad
 S_{ij}=(-1)^{h_{ij}},\quad C_{ij}=r_i S_{ij}.
\]
Then \(u=Gv\) over \(\mathbb F_2\) selects the same two special rows
and row \((i,a_i)\) from every natural pair. Indeed the orientation
row has even parity and the diagonal toggle occurs at its zero-bit
coordinate. Since \(G^TG=I\) modulo two, \(G^Tu=v\). The
transvection \(I+uu^T\) therefore toggles precisely \(u\times v\).

For the margins, both the selected rows and the selected columns
must be half full within this rectangle. Each special index meets
its own diagonal and \(2L\) ordinary ones. At an ordinary selected
row \(i\), the sign contribution of the two special columns is
\(2|c_i\cap b|-2\), and the diagonal exception adds
\(2t_i[a_i=0]\). These sum to zero for each of the four types.
The remaining sign sum is the \(i\)th row sum of \(C\). The same
calculation at a selected ordinary column gives the corresponding
column sum. Thus the exact condition is \(C\mathbf1=C^T\mathbf1=0\).

The diagonal of \(C\) is positive on type \(b\) and negative
elsewhere. The transpose equation for \(S\) requires \(C\) to be
symmetric within each type and between \(b\) and every other
type. The edges between any two distinct other types are skew.
Orient the three skew blocks in a cycle, assigning constant signs
and reversing them on transposition. Their row and column sums
cancel. Write \(t=0\) at even \(L\), \(t=-1\) at \(L\equiv1\pmod4\)
and \(t=1\) at \(L\equiv3\pmod4\). Give the three other diagonal
blocks row sum \(t\), their rectangles to type \(b\) row and column
sum \(-t\), and the distinguished diagonal block row sum \(3t\).
These contributions also cancel at each coordinate.

To fill the symmetric blocks, take the positive off-diagonal edges
of a regular simple graph on \(L\) vertices of degree
\((L+t)/2\) in an ordinary type and \((L+3t)/2-1\) in the
distinguished type. Both degrees lie in \([0,L-1]\), and at odd
\(L\) they are even. Put the vertices on a cycle, join the nearest
neighbors in pairs of distances, and use the opposite matching
when the degree is odd. The rectangles can be made circulant
with \((L-t)/2\) positive entries in every row and column.
Setting \(S_{ij}=r_iC_{ij}\) now gives the required diagonal and
transpose rules. Every orientation row has even parity since a
balanced row of length \(4L\) has \(2L\) negative signs and its
overall sign does not change that parity.

In a foreign ordinary block the original sign matrix was
\(S_{ij}\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)\).
The move flips its \((a_i,0)\) entry, turning that rank-one block
into a two-by-two Hadamard matrix. This verifies local orthogonality
throughout the ordinary off-diagonal blocks. Correlations between
rows belonging to different blocks still involve \(S\).

**An obstruction at the transversal endpoint.** Write \(P_i\) for the
selected ordinary sign row of label \(i\), \(Q_i\) for its partner,
and \(d_i=-r_i t_i\). In ordinary columns their pair at label \(j\)
has the form
\[
 P_i|_j=-C_{ij}(1,1)+2d_i[i=j]e_{a_i},\qquad
 Q_i|_j=-C_{ij}(1,-1)+2t_i[i=j]e_{1-a_i}.
\]
On the special columns the sign pattern of \(P_i\) is \(u_{c_i+b}\)
and that of \(Q_i\) is \(u_{c_i}\), where
\(u_c=(1,2c-\mathbf1)\). The constant and alternating pairs are
orthogonal. The two diagonal corrections and the special columns give
\[
            P_i\cdot Q_j
       =4[c_j=c_i+b]+2(t_iC_{ji}-t_jC_{ij}).
\]
For each unordered type-matched pair \(c_i+b=c_j\), the two dots
\(P_i\cdot Q_j,P_j\cdot Q_i\) sum to 8. Each lies in \(\{0,8\}\)
by mod-8 orthogonality, so one equals 8. At any other pair the dots
are divisible by 8 and have magnitude at most 4, hence vanish.
There are \(2L^2\) matched unordered pairs. Their contribution to
the full squared Gram defect is exactly \(256L^2\), for every choice
of the balanced orientation matrix.

There is also a short vector after the flip. Put \(z=0\) on the four
special columns and \(z=(1,-1)\) at every ordinary column pair. The
four special rows have zero dot product with \(z\): the unselected
rows cancel within each pair, and either selected special coordinate
has equal numbers of ordinary plus and minus signs across labels.
The bulk of \(P_i\) cancels within pairs. That of \(Q_i\) contributes
\(-2\sum_j C_{ij}=0\). The remaining diagonal correction has
magnitude 2 in all \(2N\) ordinary rows. Thus
\(\|Y'z\|^2=4\|z\|^2\) and \(\sigma_{\min}(Y')\le2\). This entire
class of transversal endpoints misses exact Hadamard orthogonality.

For completeness, let \(K_k\) be a special row, including the
all-one border as \(k=0\), and put
\(B_{ki}=\sum_j (u_{c_j})_k C_{ij}\). The four special rows remain
mutually orthogonal. Flipping the two selected positions on four
special columns permutes the rows of the bordered \(H_4\) within
each of the two classes of selected and unselected special rows.
Mixed-class inner products therefore vanish on the special columns,
and their ordinary columns cancel in pairs. Within a class the flags
on the two rows agree and the old inner product persists.

If \(k\) is selected then \(K_k\cdot P_i=0\) and
\(K_k\cdot Q_i=2B_{ki}\). If \(k\) is unselected then
\(K_k\cdot Q_i=0\) and \(K_k\cdot P_i=-2B_{ki}\).
For these identities, the four special columns contribute one
coordinate of \(H_4u_{c_i}=-2t_i u_{c_i}\), with the row index
permuted in the mixed case. This cancels the diagonal correction in
the displayed pair formulas. In a mixed pair the remaining ordinary
contribution is the indicated signed type sum. All four special rows
would therefore be globally orthogonal exactly when every row of
\(C\) has zero sum within each separate type. The four sign vectors
\(u_c\) form an orthogonal basis, and each of the four type classes
has odd size when \(L\) is odd.

## The energy test

For \(m=5\), the replay test gives two draws with the same row parity.
One move changes
\(\|GG^T-(mI+(m-1)J)\|_F^2\) by \(+32\) on the first and \(-160\)
on the second. Both moves satisfy the length formula. The sign of the
energy change, or a lower bound on the singular values on a whole
subspace, requires additional control. The construction supplies no
new Hadamard order.

Run the exact integer checks with
`./scripts/run_tests.sh theory/tests/test_modular_pair_walk.py`.
