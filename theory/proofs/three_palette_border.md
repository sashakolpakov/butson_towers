# A square-root pair bound with exact margins and uniform conditioning

At every sufficiently large multiple of four \(n\), one real sign square
\(X\) has a positive row and column, all other lines balanced, and
\[
 P_r(X),P_c(X)=\Theta(n^{-1/2}),\qquad
 c\sqrt n\le\sigma_{\min}(X)\le\sigma_{\max}(X)\le C\sqrt n .
\]
Here \(P_r,P_c\) are the fractions of unordered pairs of distinct rows
or columns with nonzero inner product. Removing the positive lines and
coding a positive entry as one gives a binary core with all margins
\(n/2-1\). The Gram energy of this square has order \(n^{5/2}\).

There is also a choice of width. Fix \(\epsilon>0\) and take a power of
four \(s\ge16\) with \(T=\sqrt{n/s}\ge n^{2/5+\epsilon}\). At all
sufficiently large such \(n\), one can choose \(h=n-d\) a Hadamard order,
with \(d=(3+o(1))T\), and construct an \(X\) as above with
\[
 P_r(X),P_c(X)=\Theta(1/T),\qquad
 \|XX^T-nI\|_F^2=(3+o(1))n^2d.                                    \tag{1}
\]
At least \(n-O(d)\) singular values equal \(\sqrt h\) exactly. Taking
\(s=16\) gives the first assertion. The [construction with a narrower
border](routed_hadamard_border.md) gives a separate choice with
\(n^{2+o(1)}\) energy.

## Choosing the three widths

Let \(M=2^{\lceil C_0(1+\log\log(3n))^3\rceil}\), with \(C_0\)
at least the absolute constant in the
[Hadamard order theorem](complementary_matrix_orders.md). Every
positive multiple of \(M\) below \(n\) is then a Hadamard order.
Put \(d_*=3T(1-1/\log n)\), \(z=(n-d_*)/(sM^2)\) and
\(a=\lceil\sqrt z\rceil\). Take the largest integer \(k\ge0\)
with \(k(k+1)\le a(a+1)-z\), and define
\[
 p=M(a-k),\quad q=M(a+1+k),\quad h=spq,\quad d=n-h.
\]
Here \(k=O(\sqrt a)\) since \(a(a+1)-z=O(a)\), so
\(p,q=T+o(T/\log n)\) and \(p\le q\). The difference
\((a-k)(a+1+k)-z\) is nonnegative and less than \(2k+2\).
Consequently
\[
 0\le d_*-d=O(sM^{3/2}\sqrt T)=o(T/\log n),
\]
where the last ratio is \(O(nM^{3/2}\log n/T^{5/2})=o(1)\).
Both \(p,q\) are positive multiples of \(M\), giving normalized
Hadamard matrices \(J_p,K_q\). Their tensor product with the Walsh
matrix \(W_s\) is the normalized Hadamard matrix \(A\) of order \(h\).

The integer \(r=d/2-3\) is positive and odd because \(4\mid d\).
The theorem of Matomäki, Maynard and Shao writes \(r\) as the sum of
three primes \(r_1,r_2,r_3\) with \(|r_l-r/3|\le r^{3/5}\).
Thus \(t_l=2(r_l+1)\) sum to \(d\) and satisfy
\(t_l=T(1-1/\log n+o(1/\log n))<p\). Paley's second construction
gives an order-\(t_l\) Hadamard matrix at \(r_l\equiv1\bmod4\).
For \(r_l\equiv3\bmod4\) double the order \(r_l+1\) Paley matrix.
Call the rows of each of these three matrices a palette.
[Matomäki, Maynard and Shao, Theorem 1.1](https://arxiv.org/pdf/1610.02017#page=1)
· [Paley](https://doi.org/10.1002/sapm1933121311)

## Three balanced words and their transformed inner products

Write \(u=s/4=4^m\). Label the \(u\) coordinates by
\((v,w)\in\mathbb F_2^m\times\mathbb F_2^m\) and let
\(f(v,w)=(-1)^{v\cdot w}\). Multiply \(f\) by three distinct Walsh
characters to obtain mutually orthogonal sign words \(f_l\).
The normalized Walsh transforms \(g_l=W_u f_l/\sqrt u\) are also
mutually orthogonal sign words. Indeed the transform of \(f\) at
\((v',w')\) is \(\sqrt u\,(-1)^{v'\cdot w'}\) before normalization,
by summing over \(w\), and modulation translates that transform.

On \(\mathbb F_2^2\) take the two nonconstant characters \(b,c'\)
with respective frequencies \((1,0)\) and \((0,1)\).
Since \(W_4^{-1}b\) is the unit vector at \((1,0)\),
\((c')^TW_4^{-1}b=1\). Form the \(s\)-by-three matrices with columns
\[
 U_l=f_l\otimes b,\qquad V_l=g_l\otimes c'.
\]
All six words are balanced, and the two ordinary Grams and the
transformed inner products are
\[
 U^TU=V^TV=s I_3,\qquad V^TW_s^{-1}U=(\sqrt s/2)I_3.             \tag{2}
\]
The length-four factor lets the words be balanced while retaining
a positive transformed inner product.

## The sign square before margin repair

Label native rows by \((i,j,x)\) and native columns by \((a,b',y)\),
where the first coordinate has \(p\) values, the second \(q\), and
the third \(s\). For palette \(l\), write \(u_i^l\) for its assigned
row at routing label \(i\), considered as a column vector in
\(\mathbb R^{t_l}\). On \(0\le i<p\) use every palette row once or twice,
with the row at zero used only once. Extend to \(p\le i<q\) by repeating
unused singletons other than that row. This is possible because
\(p-t_l,q-t_l=o(p)\), so every multiplicity is still at most two.
Choose any map \(\psi:\{0,\ldots,q-1\}\to\{0,\ldots,p-1\}\)
which is the identity on the first \(p\) labels.

The upper-right wing \(B\) and the transpose \(C^T\) of the bottom-left
wing are \(h\)-by-\(d\) sign matrices. In column \(e\) of palette \(l\)
set
\[
 B_{ijx,le}=(K_q)_{ji}(u_i^l)_e U_{xl},\qquad
 C^T_{ab'y,le}=(J_p)_{\psi(b'),a}(u_{b'}^l)_e V_{yl}.
\]
In \(A^TB\) the sum over \(j\) is \(q\,\mathbf1_{i=b'}\). Only
\(b'<p\) remains. Then \(\psi(b')=b'\), so multiplication by \(C\)
squares the \(J_p\) entry and summing over \(a\) gives \(p\).
Using (2), the following three matrices are block diagonal by palette,
with blocks
\[
 \begin{aligned}
 (CA^{-1}B)_l&=(\sqrt s/2)\sum_{i<p}u_i^l(u_i^l)^T,\\
 (B^TB)_l&=qs\sum_{i<p}u_i^l(u_i^l)^T,\qquad
 (CC^T)_l=ps\sum_{i<q}u_i^l(u_i^l)^T.                           \tag{3}
 \end{aligned}
\]
The first matrix has eigenvalues \((\sqrt s/2)t_l\) times one or two,
all of order \(\sqrt h\). Both wings have norm \(O(\sqrt h)\).
In each of the latter two Grams, a single-use palette row has
eigenvalue \(qs t_l=(1+o(1))h\) or \(ps t_l=(1+o(1))h\).
Only \(o(d)\) eigenvalues have multiplicity factor two. In particular
\[
 \|B^TB-hI_d\|_F+\|CC^T-hI_d\|_F=o(h\sqrt d).                    \tag{4}
\]

Dephase at the first native row and column. As \(A\) is normalized,
only new rows and columns receive sign changes, which preserve
(4) and the singular values of the score \(CA^{-1}B\). For the added
corner after dephasing use
\[
 D=\begin{pmatrix}D_0&-D_0\\-D_0&D_0\end{pmatrix},
\]
where \(D_0\) is a \(d/2\)-square crop from the least dyadic Hadamard
order at least \(d/2\). Then \(D\) has zero margins and
\(\|D\|\le2\sqrt d=o(\sqrt h)\). The Schur complement
\(D-CA^{-1}B\) has singular values of order \(\sqrt h\). The triangular
Schur factors for \(Y=\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)\)
and their inverses have bounded norm since
\(\|A^{-1}B\|,\|CA^{-1}\|=O(1)\). Hence
\(c_*\sqrt h\le\sigma_{\min}(Y)\le\sigma_{\max}(Y)\le C_*\sqrt h\)
with positive absolute constants.

## Restoring the native margins

All new lines are balanced because the columns of \(U,V\) are.
For an old row, dephasing tests its palette row against that of
the original anchor. Thus only the rows \(i=0\) can require a change
and only the old columns \(b'=0\) can require one. Omit the two
positive native lines and call these respective sets \(R,T_0\).
They have size at most \(qs,ps=O(h/p)\). In the binary native
core, the required changes of margins are \(-(B\mathbf1)_i/2\)
and \(-(C^T\mathbf1)_j/2\), evaluated away from the two anchors.
They have signed total \(d/2\) on each axis. If \(a_i,b_j\) are
their absolute values, then
\[
 a_i,b_j\le d/2,\quad
 \sum a_i+\sum b_j=O(h),\quad
 \sum a_i^2+\sum b_j^2=O(hd).                                    \tag{5}
\]
These estimates follow directly from their support sizes and \(d\asymp p\).

Use \(k=\lceil Kd\rceil\) auxiliary slots with \(K\) a large absolute
constant. For the middle step choose
\[
 L=\lceil C_0'(h/p+k+h/k)\rceil
\]
with a sufficiently large absolute \(C_0'\). Here \(k,L=O_K(h/p)=o(h)\),
since \(h/p=qs\ge(1+o(1))16p\), and they exceed every fixed multiple
of \(\log h\) eventually. The
[three-stage native repair](routed_hadamard_border.md#repairing-the-native-margins)
applies with these sizes. Its estimates at this scale are as follows.

1. Sample \(k\) columns outside \(T_0\) and the positive column so
   that every affected row sees at least \(k/3\) entries of each bit.
   Sampling without replacement gives such a choice since the native
   rows are balanced and the excluded columns are \(o(h)\). Call
   the set \(T_1\). Fix each required row on \(T_1\). For each edit in
   row \(i\) charge the column ordinary cost one and weighted cost
   \(a_i\). By (5), at each step the numbers of columns exceeding
   fixed large multiples of \(h/k\) and \(hd/k\), respectively, sum to
   less than \(k/12\). At most \(d/2\) cells in the row have been used.
   Choose an eligible column below both thresholds. The maximum final
   loads are \(O(h/k+1)\) and \(O(hd/k+d)\).
   Cauchy–Schwarz in each row bounds the squared operator norm
   of this binary change by the maximum weighted column load.

2. The columns \(T_1\) gained \(d/2\) bits in total. Give them interim
   targets zero or one above their original totals, summing to the
   present total. Equalize these columns using switches \((1,0)\)
   to \((0,1)\) inside one row, monotone at both columns. Select \(L\)
   auxiliary nonborder rows outside \(R\). They are untouched by the
   first step. For every ordered pair in \(T_1\), the original native
   columns have \(h/4\) rows of the required pattern. Exclusions cost
   \(o(h)\), so a uniform sample has at least \(L/6\) candidates
   simultaneously for all pairs with probability tending to one.
   Each column changes \(O(h/k+1)\) times here, so for \(C_0'\)
   large enough at least \(L/12\) candidates remain for every switch.
   A least-used eligible row is used \(O(h/L+1)\) times, as the total
   number of switches is \(O(h)\). The product of the maximum row and
   column loads bounds the squared norm by
   \(O((h/L+1)(h/k+1))=O(h/K)+o(h)\), using \(L\ge h/p\)
   and \(k\ge Kd\).

3. The remaining signed column adjustments sum to zero, have absolute
   values \(\ell_j\le d\), and \(\sum\ell_j^2=O(hd)\), by (5)
   and the zero-or-one interim changes in \(T_1\). Choose another
   \(k\) native nonborder rows outside \(R\) and the middle-step
   sample. These rows have not been changed. By uniform sampling
   they may be chosen to provide at least \(k/6\) candidates for
   each ordered column pair in \(T_0\cup T_1\). Run monotone column
   switches there. At most \(2d\) previous changes per pair can have
   spoiled its pool. Charge \(\ell_j+\ell_l\) to the row of each
   switch on columns \(j,l\), using a least-charged eligible row.
   The total charge is \(\sum\ell_j^2\), so the maximum row charge is
   \(O(hd/k+d)\), also a bound on the squared norm by Cauchy–Schwarz
   on columns.

All sampling estimates here follow from the hypergeometric tail bound
and a union bound over at most \(h^2\) pairs. Including the factor two
when returning to signs, the native perturbation has norm
\(C_1\sqrt{h/K}+o(\sqrt h)\) with absolute \(C_1\). Fix \(K\) large
enough that \(C_1/\sqrt K<c_*/2\). This preserves the two bounds on
singular values. The change uses \(O(h)\) binary edits in total by
(5) and the monotone counts. It meets only \(O_K(h/p)\) native labels
on each axis and has rank at most \(2k\), as the first two steps use
only \(k\) columns and the third only \(k\) rows.

The linear edit count has the correct scale for these wings. For
old rows with \(i=0\) the required binary adjustment before repair
has magnitude \(\tfrac12|\sum_l t_l\,U_{xl}U_{0l}|\), the
normalized \(K_q\) column at zero being positive. Across the \(s\)
values of \(x\), the three signs \(U_{xl}U_{0l}\) are pairwise
orthogonal. They are all equal on exactly one quarter of the labels:
their equality indicator is one quarter of one plus the sum of the
three pairwise products. The absolute signed sum of three unit
weights therefore averages \(3/2\). Since \(t_l=(1+o(1))T\), summing
the absolute binary adjustments over the \(q\) values of \(j\) and
omitting the positive anchor gives \((3/4+o(1))h\). Every repair
that leaves the wings fixed must flip at least this many native bits.

## Failed pairs and Gram energy

Two untouched native rows were orthogonal in the principal block.
Their wings are orthogonal unless their routing labels share a row
of at least one palette. Each row can have at most \(6qs=O(h/p)\)
such native partners. For columns the same bound uses \(6ps\).
Including all pairs touching edited or new labels on each axis costs
\(O(n(h/p+d))=O(n^2/p)\).

Conversely the \(qs\) native rows with the same \(i\) all use identical
palette rows. The tail inner product of any two is a signed sum of
\(t_1,t_2,t_3\). It never vanishes for large \(n\) since each
\(t_l=(1+o(1))T\). There are \(\Theta(h^2/p)\) such native pairs.
Deleting \(O_K(h/p)\) edited labels removes only \(O_K((h/p)^2)\)
of them, since each label occurs in at most \(qs\) such pairs. On the
column axis, the \(ps\) native labels with common \(b'\) give the same
conclusion because \(q/p\to1\). This proves both sides of the pair
estimate for every order in (1).

Before the edits the native block of \(YY^T-nI\) is \(BB^T-dI_h\).
Its squared Frobenius norm is \((1+o(1))h^2d\), by (4) and \(d=o(h)\).
The two mixed blocks are transposes of \(AC^T+BD^T\), where
\(\|AC^T\|_F=h\sqrt d\) and \(\|BD^T\|_F=O(\sqrt h\,d)=o(h\sqrt d)\).
The remaining block \(CC^T+DD^T-nI_d\) has Frobenius norm
\(o(h\sqrt d)\) by (4) and \(\|D\|=O(\sqrt d)\).
The native perturbation making \(X\) has Frobenius norm \(O(\sqrt h)\)
and both squares have operator norm \(O(\sqrt h)\). Its effect on
the Gram in Frobenius norm is \(O(h)=o(h\sqrt d)\), proving (1).
The column Gram has the same energy. Finally \(YY^T-hI\) has rank
at most \(3d\): the old principal block has rank at most \(d\) and the
border costs at most another \(2d\). The native perturbation has rank
at most \(2k\), so its change to the Gram costs rank at most \(4k\).
This leaves \(n-O(d)\) singular values equal to \(\sqrt h\).

The matching lower bound counts genuinely nonorthogonal pairs, even
after fixing the margins. Thus these squares remain above the
[existence threshold](gram_pair_threshold.md) \(1/(n-1)\).
