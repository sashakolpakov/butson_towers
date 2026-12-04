# Rounding a fractional Hadamard core at small Gram energy

Let \(n=4m\), \(v=n-1\), and \(k=2m-1\). Suppose that
\(x\) is a real \(v\)-square matrix with entries in \([0,1]\) and all
row and column sums equal to \(k\). Define its energy by
\[
 E(x)=\bigl\|xx^T-mI-(m-1)J\bigr\|_F^2 .
\]
At every order \(n=4m\), if \(E(x)\le\sqrt n/160\), rounding each entry
to its nearest integer gives the core of a normalized Hadamard matrix.
Ties may be settled arbitrarily.

For a diffusion \(x_t\) in this polytope and any observation or stopping
time \(\tau\) at which the state is defined, Markov's inequality gives
\[
 \Pr\{\text{rounding }x_\tau\text{ gives a Hadamard core}\}
 \ \ge\ 1-160\,\mathbb E[E(x_\tau)]/\sqrt n .
\]
Thus a mean energy below \(\sqrt n/160\) proves existence at that order.
A mean of \(o(\sqrt n)\) gives success probability tending to one.

These tests also give a density-one target without requiring that
every order have a small expected energy. Choose \(n\) uniformly among
the multiples of four in \([N,2N]\), and use any fractional
exact-margin sampler \(x_n\) for that order. The proportion of these
orders admitting a Hadamard matrix is at least
\[
            1-160\,\mathbb E_{n,x_n}\,[E(x_n)/\sqrt n].
\]
Indeed every order without a Hadamard matrix forces every sampled
energy above the rounding threshold. The same lower bound holds for
the joint probability of successful rounding: in the threshold
region an entrywise nearest binary table is already feasible with
the required margins, so every Frobenius-nearest fixed-margin
vertex is Hadamard after bordering. An averaged energy estimate
tending to zero on this scale would prove density one. The
[nearest-crop construction](nearest_margin_crop.md) proves small
inner products at every order but does not reach this energy scale.
Obtaining either mean bound at all sufficiently large orders remains open.

## A statement on the whole cube

For any even \(n\) and any \(X\in[-1,1]^{n\times n}\), put
\[
 w=\|XX^T-nI\|_F^2=\|X^TX-nI\|_F^2.
\]
Equality follows by expanding both traces. If \(w\le\sqrt n/10\),
then every entrywise nearest-sign rounding \(R\) of \(X\) is Hadamard.
For the fixed-margin statement take
\[
 X=\begin{pmatrix}1&\mathbf1^T\\\mathbf1&2x-J\end{pmatrix}.
\]
Both margins make the first row and first column orthogonal to the
remaining rows and columns, respectively. The lower block of
\(XX^T-nI\) is \(4(xx^T-mI-(m-1)J)\). Consequently \(w=16E(x)\),
giving the stated constant.

This gives a distance test on the orthogonal group as well. For an
orthogonal \(O\) of even order \(n\), put \(Y=\sqrt n\,O\) and
\(b^2=\sum_{ij}(|Y_{ij}|-1)_+^2\). If \(b\le n^{-1/4}/8\), the
entrywise signs of \(O\) give a Hadamard matrix. In fact, clipping
\(Y\) to the cube gives \(X\) with \(\|X-Y\|_F=b\). Expanding \(XX^T\)
around \(YY^T=nI\) bounds \(\sqrt w\) by \(2\sqrt n\,b+b^2\).
Under the stated assumption this is less than \(n^{1/4}/\sqrt{10}\), and
clipping preserves the signs. Jaming and Matolcsi give a related
rounding criterion with upper and lower bounds on each entry of an
orthogonal matrix. The condition here measures the total squared
excess above the cube across all entries.
[Jaming and Matolcsi, Proposition 2.1](https://arxiv.org/pdf/1505.03668#page=3)

### Rows and columns already orthogonal after rounding

Write \(D=R-X\), and let \(l_i=\sum_j|D_{ij}|\). Every entry satisfies
\(|D_{ij}|=1-|X_{ij}|\le 1-X_{ij}^2\). Hence
\[
 l_i\le n-\|X_i\|_2^2,\qquad \sum_i l_i^2\le w.
\]
The same holds for columns. Declare a row exceptional if \(l_i\ge2/3\)
or if it occurs in an off-diagonal entry of \(XX^T\) of modulus at
least \(2/3\). Each exceptional row contributes at least \(4/9\)
to \(w\) from that row of the Gram defect, including its diagonal.
There are therefore at most \(9w/4\) exceptional rows.
Define exceptional columns by the transposed rule.

For any two distinct rows, the rounded and unrounded dot products
differ by at most \(l_i+l_j\). This follows by subtracting one factor
at a time and using the entrywise bound one on both matrices. Two
unexceptional rounded rows therefore have dot product of modulus less
than two. The dot product is even, so it vanishes. The same argument
gives orthogonality among the unexceptional rounded columns. For later
use, every off-diagonal rounded column dot, including those involving
exceptional columns, has modulus at most \(3\sqrt w\).

### Completing the retained rows and columns over the reals

Throughout the proof we retain a set of full rows of \(R\) already known
to be mutually orthogonal, and the original set of unexceptional full
columns of \(R\). Denote the remaining row and column sets by \(I\) and
\(J\), and write \(r=|I|, c=|J|\). Initially both sizes are at most
\(9w/4\). If either is zero, orthogonality on that whole axis gives the
claim.

There is a real \(Q\), with \(QQ^T=nI\), agreeing with \(R\) outside
\(I\times J\). To see this, prescribe the action of \(Q/\sqrt n\) on
\(e_j\) for \(j\notin J\) to be the full rounded column
\(R_{*,j}/\sqrt n\), and its action on \(R_{i,*}^T/\sqrt n\) for
\(i\notin I\) to be \(e_i\). Each of these two lists is orthonormal, and
all cross inner products agree on the two sides, entry by entry.
The lists therefore prescribe an isometry of their span, which extends
to an orthogonal transformation. This is the real completion used in
the [sign corner criterion](pair_cover_sign_completion.md).

### Adding one more rounded row

Choose \(i\in I\) with \(l_i\le\sqrt{w/r}\), and put
\(A=R_{I^c,J^c}\), \(B=R_{I^c,J}\). Regard the row fragments as column
vectors. Orthogonality of row \(i\) of \(Q\) to its retained sign rows
gives
\[
 B(Q_{i,J}-X_{i,J})^T=-A D_{i,J^c}^T-z,\qquad
 z=D_{I^c,*}X_i^T+(XX^T)_{I^c,i}.
\]
Both summands in \(z\) have Euclidean norm at most \(\sqrt w\).
For the first use \(|D_{j,*}X_i^T|\le l_j\). For the second use
\(i\in I\), so that the selected entries are off diagonal.

Put \(L=r+3\sqrt w\). The diagonal of \(B^TB\) equals \(n-r\) and
its off-diagonal entries have modulus at most \(L\), by deleting the
\(r\) rows from full column dot products of \(R\).
Every entry of \(B^TA\) has modulus at most \(L\) by the same argument
on distinct columns. As \(r,c\ge1\), we have \(w\ge4/9\) and
\[
 cL\le (9/4)(9/4+9/2)w^2<16w^2<n/2
\]
under the stated hypothesis. Thus \(B^TB\) has smallest eigenvalue
at least \(n/2\). Its inverse also satisfies
\(\|(B^TB)^{-1}\|_{\infty\to\infty}\le2/n\).
Indeed, apply the strict diagonal dominance bound to a coordinate
where a test vector has maximum modulus.

Apply \(B^+=(B^TB)^{-1}B^T\) to the cross equation above. The term
\(B^+z\) has Euclidean norm at most \(2\sqrt{2w/n}\).
For the other term, use
\(\|B^TA D_{i,J^c}^T\|_\infty\le L l_i\). These two estimates give
\[
 \begin{aligned}
 \eta_i:=\sqrt c\,\|Q_{i,J}-X_{i,J}\|_2
 &\le 2\sqrt{2cw/n}+2cL\sqrt{w/r}/n\\
 &\le 3\sqrt{2}\,w/\sqrt n+(81/4)w^2/n.
 \end{aligned}
\]
The last inequality uses \(1\le r,c\le 9w/4\) and
\((r+3\sqrt w)\sqrt{w/r}\le(3/2+3)w\).
In particular \(3\eta_i<2\).

Outside \(J\) the completed row is already its original rounded sign
row. Its corner has squared norm \(c\), since the full squared norm is
\(n\). Hence
\[
 \sum_{j\in J}|R_{ij}-X_{ij}|
 \le c-\|X_{i,J}\|_2^2
 \le 2\sqrt c\,\|Q_{i,J}-X_{i,J}\|_2=2\eta_i.
\]
The triangle inequality now gives \(\|Q_i-R_i\|_1\le3\eta_i<2\).
Every retained row is a sign vector and is orthogonal to \(Q_i\), so
its dot product with \(R_i\) has modulus less than two. Since \(n\) is
even, this dot product is an even integer and vanishes. We may retain
row \(i\) of the original \(R\), and recompute
a real completion with one fewer exceptional row and the same retained
columns. Iteration certifies every rounded row. All these arguments use
the initially chosen signs, including at ties.

When the total rounding distance in every row and column is at most
\(1/2\), the larger threshold \(E<n/4\) suffices. This criterion also
applies directly to the matrix of posterior means of the observation
diffusion. [Rounding-distance test and finite-time estimate](fractional_diffusion_stopping.md)

## A trace test for a diffusion under a spectral bound

Let \(n\) be even. Suppose \(X\in[-1,1]^{n\times n}\) has operator norm at
most \(\sqrt n\). Its trace deficit is
\[
 T=n^2-\|X\|_F^2=\sum_{ij}(1-X_{ij}^2).
\]
If \(T\le\sqrt n/5\), **every** nearest-sign rounding of \(X\) is a
Hadamard matrix. This test uses the total deficit, even if individual
rows or columns carry a large share of it. At a stopping time of any
diffusion in this constrained cube, a mean deficit below
\(\sqrt n/5\) therefore proves existence. More precisely, rounding
succeeds with probability at least \(1-5\mathbb E T/\sqrt n\).

The same test permits a temporary or terminal excess in the singular
values. For an arbitrary \(X\) in the signed cube put
\[
 L=\|nI-XX^T\|_*=
    T+2\sum_j(\sigma_j(X)^2-n)_+ ,
\]
where the nuclear norm sums the singular values. If \(L\le\sqrt n/5\),
every nearest signing is Hadamard. At a random observation time the
corresponding lower bound for success is \(1-5\mathbb E L/\sqrt n\).
The spectrally bounded case has \(L=T\).

Fix any nearest signing \(R\). For each row let \(d_i=n-\|X_i\|_2^2\)
and define column deficits in the same way. Each list sums to \(T\).
The rounding distance on a line is at most its deficit. For
\(M=nI-XX^T\) give row \(i\) weight \(a_i=(|M|)_{ii}\), where
\(|M|=(M^2)^{1/2}\). Define column weights with \(nI-X^TX\).
Both weight lists sum to \(L\). The inequalities
\[
 d_i\le a_i,\qquad |M_{ij}|\le\sqrt{a_i a_j},\qquad
 \|Me_i\|^2\le L a_i
\]
follow by writing \(M=|M|^{1/2}\operatorname{sign}(M)|M|^{1/2}\)
and \(M^2\preceq L|M|\). Hence two distinct rounded rows have dot
product of modulus at most \(a_i+a_j+\sqrt{a_i a_j}\), by changing the
two rows one at a time. If both weights are less than \(2/3\), this
is less than two. Their dot product is even and vanishes. The same
argument applies to columns.

Initially retain all these mutually orthogonal rounded rows and
columns. There are at most \(3L/2\) omitted labels on each axis. At every
step choose the axis with more omitted labels, transposing if needed
so that their counts satisfy \(r\ge c\). The procedure finishes if
either count is zero. Otherwise choose an omitted row \(i\) of least
weight. Then \(a_i\le L/r\), and every retained row has weight at
most \(a_i\), because rows and columns are each added in order of
increasing weight.

Write \(I,J\) for the omitted row and column sets,
\(A=R[I^c,J^c]\), and \(B=R[I^c,J]\). Any two distinct full rounded
columns have dot product of modulus at most \(3L/2\), since their
two weights sum to at most \(L\). Consequently
the diagonal of \(B^TB\) equals \(n-r\), and all its off-diagonal
entries and all entries of \(B^TA\) have modulus at most \(r+3L/2\).
Its diagonal dominance margin is at least
\[
 \lambda=n-c(r+3L/2)\ge n-9L^2/2.
\]
In particular \(\|B^+\|_{2\to2}\le1/\sqrt\lambda\) and
\(\|(B^TB)^{-1}\|_{\infty\to\infty}\le1/\lambda\).

As in the preceding section there is a real square \(P\) with
\(PP^T=nI\) preserving all retained rounded rows and columns.
Put \(D=R-X\). Testing row \(i\) of \(P\) against its retained rows gives
\[
 B(P_{i,J}-X_{i,J})^T
   =-A D_{i,J^c}^T-z,\qquad
 z=D_{I^c,*} X_i^T+(XX^T)_{I^c,i}.
\]
The first summand of \(z\) has squared norm at most
\(\sum_{j\in I^c}d_j^2\le a_i L\). The second has squared norm at most
\(\|M e_i\|^2\le L a_i\). Write
\(\eta=\sqrt c\,\|P_{i,J}-X_{i,J}\|_2\). Apply \(B^+\) to this
identity, estimating the first term with \(B^TA\) entrywise. This gives
\[
 \eta\le 2\sqrt{c L a_i/\lambda}
        +\frac{c(r+3L/2)a_i}{\lambda}
 \le \frac{2L}{\sqrt{n-9L^2/2}}+
       \frac{3L^2}{n-9L^2/2}.
\]
At \(L\le\sqrt n/5\) the right side is at most
\(2\sqrt{2/41}+6/41<2/3\). The squared norm of \(P_{i,J}\) equals
\(c\), because its other \(n-c\) entries are known signs. It follows
that
\[
 \|R_{i,J}-X_{i,J}\|_1\le c-\|X_{i,J}\|_2^2\le2\eta,qquad
 \|P_i-R_i\|_1\le3\eta<2.
\]
Row \(P_i\) is orthogonal to every retained sign row. Its replacement
by \(R_i\) changes each of those products by less than two, so each
rounded dot product is zero. Retain row \(i\) and repeat. This
proves the trace test and the probability bound follows by Markov's
inequality.

For a fixed-margin binary-coordinate core \(x\), the bordered signing
has \(T=4\sum_{ij}x_{ij}(1-x_{ij})\). Thus the test requires a total
core deficit at most \(\sqrt n/20\) along a spectrally bounded path.

## A limit on a universal rounding threshold

At each Hadamard order \(n=4m\) with \(m>1\), take a normalized binary
design core \(G\) and choose an alternating two-by-two rectangle.
Such a rectangle exists because two distinct rows have equal weight
and differ in both directions. Exchange its two diagonals by a switch
\(uv^T\), using \(u=e_i-e_j\) and a signed difference of column
coordinate vectors \(v\) oriented so that \(G+uv^T\) is binary.
Along the margin-preserving segment \(x(t)=G+tuv^T\), \(0\le t\le1\),
let \(s=Gv\). Then \(\|s\|^2=2m\) by the column design equations and
\(u^Ts=-2\) by the switch orientation. The Gram residual is
\(t(su^T+us^T)+2t^2uu^T\), giving
\[
 E(x(t))=(8m+8)t^2-32t^3+16t^4.
\]
For \(t>1/2\) the unique rounded core is \(G+uv^T\), whose energy is
\(8m-8>0\). At \(t=1/2\) this same rounding is available and the energy
is \(2m-1=n/2-1\). Thus any orderwise universal energy guarantee
for arbitrary nearest rounding must respect this upper limit on
Hadamard orders. The estimates here leave the interval between the
square-root and linear scales open.

For the trace deficit \(T=n^2-\|X\|_F^2\) under the spectral bound
\(\|X\|_{\rm op}\le\sqrt n\), the square-root scale is sharp even with
fixed margins. At every Hadamard order \(n\ge144\), there is such an
\(X\) with \(T\le4\sqrt n+56\) whose unique rounding fails.

Take a normalized Hadamard matrix \(H\) and an alternating rectangle
in its core. Let \(u,v\) be the unit differences of the selected row
and column coordinate vectors, oriented so that \(H\) coincides with
\(2uv^T\) on the rectangle. Put \(Q=H/\sqrt n,\ w=Q^Tu\), and set
\[
 a=\tfrac12+6/\sqrt n,\qquad
 K=2\{a(ww^T+vv^T)+wv^T\},\qquad X=H-QK .
\]
The correction is \(QK=2a(uw^T+(Qv)v^T)+2uv^T\). Each of \(u,v,w,Qv\)
has coordinate sum and first coordinate zero, since \(H\) is normalized.
Thus \(X\) preserves the border and both core margins. The entries of
\(uw^T\) on the selected rows equal \(H_{ij}/\sqrt n\) wherever those
rows disagree and vanish elsewhere. The corresponding column statement
holds for \((Qv)v^T\). Outside the rectangle the correction is zero or
\(2aH_{ij}/\sqrt n\). Inside it equals \((1+4a/\sqrt n)H_{ij}\).
As \(n\ge144\) and \(a\le1\), \(X\) lies in the cube and its unique
rounding \(R=H-4uv^T\) switches exactly the rectangle.

To check the spectral bound, write \(t=w^Ty,\ s=v^Ty\) for any \(y\).
Then
\[
 y^T(K+K^T)y=4a(t^2+s^2)+4ts\ge(4a-2)(t^2+s^2),\qquad
 \|Ky\|^2=4\|w(at+s)+vas\|^2\le24(t^2+s^2).
\]
Since \(\sqrt n(4a-2)=24\), we have
\(K^TK\preceq\sqrt n(K+K^T)\), which gives the cap for
\(X=Q(\sqrt n I-K)\). Also \(w^Tv=2/\sqrt n\) by the four signs of
the rectangle, so \(T=2\sqrt n\,\operatorname{tr} K-\|K\|_F^2
\le8a\sqrt n+8=4\sqrt n+56\).

Exactly \(n-4\) unordered row pairs fail after the switch. The two
selected columns disagree in \(n/2\) rows, including both selected
rows. Each switched row loses orthogonality to the other \(n/2-2\)
rows of this set, while the two switched rows keep their mutual dot
product. Transposing gives the same count for columns.

## A linear energy gap on a prescribed rational grid

For any real \(X\in[-1,1]^{n\times n}\), let
\(A=XX^T-nI\), \(B=X^TX-nI\), and
\(w=\|A\|_F^2=\|B\|_F^2\). Suppose that every nonzero entry of \(A\)
has modulus at least \(\delta_r>0\), and likewise at least \(\delta_c>0\)
in \(B\). Then either \(w=0\) or
\[
                         w\ge n\delta_r\delta_c.                  \tag{1}
\]
In particular, for entries in \(q^{-1}\mathbb Z\) one may use
\(\delta_r=\delta_c=1/q^2\).

To see this, let \(r\) and \(c\) count the nonzero rows of \(A\) and
\(B\). For every zero row of \(B\), the corresponding column of \(X\)
has squared norm \(n\), hence consists of signs. These \(n-c\) columns
are mutually orthogonal and \(AX=XB\) shows that \(A\) kills them.
The orthogonal projector onto their common perpendicular space has
all diagonal entries \(c/n\). For a vector \(v\) in this space,
Cauchy–Schwarz gives \(|v_i|^2\le(c/n)\|v\|_2^2\). Every nonzero
such vector therefore has at least \(n/c\) nonzero coordinates.
When \(w>0\), both counts \(r,c\) are positive, and each nonzero row
of \(A\) lies in this space by symmetry. It follows that
\(w\ge(rn/c)\delta_r^2\). Transposition gives
\(w\ge(cn/r)\delta_c^2\). Multiplying proves (1). This extends the
[projector argument for sign pair counts](gram_pair_threshold.md)
to bounded entries and the full Gram defects, including their diagonals.

For a fixed-margin binary-core relaxation \(x\) on the grid
\(\{0,1/q,\ldots,1\}\), bordering \(2x-J\) gives \(w=16E(x)\).
Every Gram defect of the bordered square has a zero border and
interior entries in \((4/q^2)\mathbb Z\) on both axes, by the exact
margins. Thus (1) yields the stronger core normalization
\[
             E(x)=0\quad\text{or}\quad E(x)\ge n/q^4 .            \tag{2}
\]
At zero energy, the row norm deficits force \(x\) itself to be binary
and its bordered signing is Hadamard. For fixed \(q\) the threshold
in (2) grows linearly. It exceeds the unrestricted \(\sqrt n/160\)
threshold whenever \(q^4<160\sqrt n\), and weakens monotonically as the
specified denominator increases. A random process with exact margins
observed on this grid therefore satisfies
\(\Pr(E=0)\ge1-q^4\mathbb E[E]/n\).

A fractional point can also be tested against a nearby grid. If \(y\)
has the same exact margins, lies on the \(q\)-grid, and
\(\|x-y\|_F\le e\), then
\[
 \sqrt{E(x)}+2\sqrt{m+\sqrt{E(x)}}\,e+e^2<\sqrt n/q^2
 \quad\Longrightarrow\quad y\text{ is an exact Hadamard core}.
\]
Indeed \(x-y\) has zero margins and the operator norm of \(x\) on the
perpendicular space to the constants is at most \(\sqrt{m+\sqrt{E(x)}}\).
Expanding the row Gram around \(x\) bounds \(\sqrt{E(y)}\) by the left
side, and (2) applies. If \(e<1/2\), \(y\) is also the unique nearest
binary rounding of \(x\). The inequality needs an actual grid distance
estimate; the unrestricted fractional energy alone supplies no such
estimate in this proof.

A linewise perturbation estimate avoids a dependence on the number of
cells changed. Let \(x,y\) have the same design margins, let \(y\) lie on
the \(q\)-grid, and put \(l_r=\max_i\|x_i-y_i\|_1\) and
\(l_c=\max_j\|x_{*,j}-y_{*,j}\|_1\). If
\[
 l_r,l_c<q^{-2},\qquad E(x)<n(q^{-2}-l_r)(q^{-2}-l_c),            \tag{3}
\]
then \(y\) is an exact binary Hadamard core. Indeed, write \(N_r,N_c\)
for the counts of all nonzero row and column Gram defect entries of
\(y\), including diagonal entries and both orientations. Their
bordered sign counts agree with these core counts because both borders
have zero defect. The projector argument for (1) gives \(N_rN_c\ge n^2\)
unless \(y\) is exact. A zero-sum row error tested against a vector
in \([0,1]^v\) costs at most half its \(\ell_1\) norm. Subtraction of
the factors in a row dot product of \(x\) and \(y\), including a row
paired with itself, therefore costs at most \(l_r\). Every nonzero
row defect in \(y\) costs at least \((q^{-2}-l_r)^2\) in \(E(x)\);
the transposed statement holds for \(l_c\). Multiplying yields (3).

## Independently varying alternating cycles

There are absolute constants \(c>0\) and \(n_0\) with the following
property. At any \(n=4m\ge n_0\), suppose a fixed-margin core \(x\)
has at most two entries strictly between zero and one on every row
and column. If \(E(x)<c n/\log n\), its nearest binary rounding is
unique and gives a normalized Hadamard matrix after bordering.

Every line having a fractional entry must have exactly two, with sum
one, because the margin is an integer. In the bipartite graph on row
and column labels the fractional cells therefore form disjoint even
cycles, alternating between \(t\) and \(1-t\) on each cycle. The
parameters can be chosen independently. Assign \(d_i=|t-1/2|\) to
each label on such a cycle, and \(d_i=1/2\) to every integral label;
keep the two axes distinguished. The row diagonal deficit on a
fractional label is \(b_i=1/2-2d_i^2\), and the same formula holds
for a column.

For any \(T\in[a,b]=[1/32,1/16]\), round cycles with \(d_i>T\)
to their nearest binary endpoint and put one half in every fractional
cell on the remaining cycles. The resulting core \(y(T)\) has exact
margins. Call the first labels integral and the second half-integral,
counting the originally integral lines in the first type. Half the
\(\ell_1\) line error between \(y(T)\) and \(x\) is \(1/2-d_i\) on
integral labels and \(d_i\) on half-integral ones. Let \(M(t)\) count
the labels with \(d_i\le t\) on one axis. The count agrees on both
axes because each bipartite cycle has equal numbers of row and column
labels.

Consider a nonzero row defect at labels \(i,j\) in \(y(T)\);
write \(D_{ij}\) for the corresponding defect in \(x\). The zero-sum
estimate used in (3) bounds its change by the sum of the two half
line errors. The following estimates include diagonal entries.

- With two integral labels, the nonzero defect is an integer and
  \(|D_{ij}|\ge d_i+d_j\ge 2a\).
- With two half-integral labels, it is a multiple of \(1/4\) and
  \(|D_{ij}|\ge1/4-d_i-d_j\ge1/4-2b\).
- With one of each, write \(d_i>T\ge d_j\). The nonzero defect is
  a multiple of \(1/2\), so \(|D_{ij}|\ge d_i-d_j\).

The same estimates hold on the column axis. The argument also works
when the phases describe another exact-margin point \(z\) with at
most two fractional entries per line and both maximum linewise
\(\ell_1\) distances from \(x\) to \(z\) at most \(\epsilon\).
Build \(y(T)\) from \(z\) in that case. The zero-sum dot product
estimate subtracts at most \(\epsilon\) from each lower bound.
We will prove exact nearest rounding whenever
\[
                  \epsilon+E(x)/n < c/\log n .                     \tag{4}
\]
The original face statement takes \(z=x\) and \(\epsilon=0\).

Write \(e_i\) for the sum of the squared Gram defects of \(x\) on one
line, retaining both axes as separate labels, so \(\sum_i e_i=2E(x)\).
Take \(s_0=1/16\) and
\(\eta=C_0(\epsilon+E(x)/n)\) for a sufficiently large absolute
\(C_0\). We can assume that \(E(x)>0\), since an exact \(x\) is already
binary and \(\epsilon<1/2\) settles the claim for \(z\). For every
threshold define
\[
 A(T)=\frac{1}{n}\sum_{|d_i-T|\ge\eta}
             \frac{e_i}{\min(s_0,|d_i-T|)^2}.
\]
On every included line each nonzero defect of \(y(T)\) costs at least
\(\min(s_0,|d_i-T|)^2/4\) in the same line of \(x\). Indeed the three
bounds above cost at least \(\min(s_0,|d_i-T|)\) in absolute value
before perturbation, and \(\eta\ge2\epsilon\), \(s_0\ge2\epsilon\).
The advantage of keeping each line's own energy is that
\[
   \int_a^b A(T)\,dT
   \le \frac{2E(x)}{n}\left(\frac 2\eta+
                                      \frac{b-a}{s_0^2}\right).
\]
This follows by integrating the reciprocal square separately for each
fixed label. By choosing \(C_0\) large, then \(c\) small in (4), the
set of thresholds in \([a+\eta,b-\eta]\) with \(A(T)\le1/16\) has
measure at least \((b-a)/2\) for all sufficiently large \(n\).

At one such threshold, suppose \(y(T)\) is imperfect and write
\(r,c'\) for the numbers of its nonzero row and column Gram defect
lines. The projector proof of (1) gives at least \(n/c'\) nonzero
entries on each such row and at least \(n/r\) on each such column.
For a bad row with \(|d_i-T|\ge\eta\), its summand in \(A(T)\) is
therefore at least \(1/(4c')\). The total number of these rows is at
most \(c'/4\); the analogous number of columns is at most \(r/4\).
Consequently
\[
 r\le M(T+\eta)+c'/4,\qquad
 c'\le M(T+\eta)+r/4.
\]
Every line with \(d_i\le T-\eta\) has fractional entries in \(y(T)\)
and hence a nonzero diagonal defect. Thus
\(M(T-\eta)\le c'/4\le M(T+\eta)/3\).
If instead \(y(T)\) is exact, it is binary and necessarily
\(M(a)=0\).

Choose a maximal collection of good thresholds separated by at least
\(2\eta\). The intervals of radius \(2\eta\) about them cover the good
set, so there are at least \((b-a)/(8\eta)\) of them. In increasing
order their recurrence intervals have disjoint interiors. Chaining the
inequalities yields \(M(a)\le n3^{-(b-a)/(8\eta)}<1\), after decreasing
the absolute constant in (4). Hence all cycles have \(d_i>a\). The
binary endpoint has exact margins and differs from \(x\) by at most
\(1-2a+\epsilon\) in each line's \(\ell_1\) norm. Apply (3) with
\(q=1\), since (4) gives \(E(x)<n(2a-\epsilon)^2\) for large \(n\).
This endpoint is the unique nearest rounding of both matrices because
every entry of \(z\) is at distance at least \(a>\epsilon\) from a tie.

For a common value of \(d_i=d\) on all fractional cycles, the condition
\(E(x)<n/64\) guarantees exact nearest rounding at every order. This includes an arbitrary point of any single edge of the
transportation polytope. If \(d\ge1/16\), apply (3) to the nearest
binary endpoint; its two gaps \(1-l_r,1-l_c\) are at least \(2d\).
If \(d\le1/16\), apply (3) to the midpoint grid \(q=2\); the two
gaps are at least \(1/4-2d\ge1/8\). The midpoint is fractional on every
active cycle, so this second case cannot occur below the stated energy.
