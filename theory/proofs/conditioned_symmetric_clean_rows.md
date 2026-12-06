# A symmetric sign matrix with many exactly orthogonal rows and nearly equal singular values

Let \(n\) tend to infinity through multiples of four. Fix \(C>0\) and
let \(f=f(n)\) tend to infinity with \(f\le(\log n)^C\).
Let \(d\) be the largest power of two at most \(n/(f\log n)\).
There is a symmetric trace-zero \(n\)-by-\(n\) sign matrix \(Z\) such that
\[
   Z^2e_i=ne_i\quad(1\le i\le d),\qquad
   \max_j\left|\frac{\sigma_j(Z)}{\sqrt n}-1\right|=O_C(f^{-1/4}).
   \tag{1}
\]
In particular each of the first \(d\) rows is perpendicular to every
other row. Symmetry gives the same assertion for columns. There are at
least \(d\) eigenvalues of \(Z\) equal to \(+\sqrt n\) and at least
\(d\) equal to \(-\sqrt n\). With \(f=(\log n)^\eta\) for any fixed
\(\eta>0\), this gives order \(n/(\log n)^{1+\eta}\) such rows.

There is also a probability law on matrices satisfying (1), with the
same prescribed rows in every draw, for which \(\mathbb E[Z^2]=nI\).
The law can be supported entirely on matrices with \(Z^2\ne nI\).
Thus the squared error \(\mathbb E\|Z^2-nI\|_F^2\) can remain positive
even under this exact average and the simultaneous bounds (1).

The point of (1) is to achieve both estimates on the same square.
An earlier construction gives \(c n/\log n\) exactly orthogonal rows
and columns without a bound on the remaining singular values. A
different construction keeps a prescribed panel from a nearby Hadamard
matrix and controls the spectrum while fixing logarithmically many
rows. Here the proof chooses its own panel. [Many completely orthogonal
rows](multiscale_anchors.md) · [Rows with a prescribed panel](symmetric_clean_rows.md)

## Choosing the rows that will stay exact

Put \(k=n-d\). Form a \(k\)-by-\(d\) sign matrix \(T\) by repeating
the columns of the weighted Walsh library as rows. Write \(u_e\) for
the pattern of label \(e\), \(m_e\) for its multiplicity, and \(V\) for
the matrix of labelled columns \(u_e\). Different labels can have the
same pattern. The construction gives
\[
 T^{\mathsf T}T=kI_d,\qquad T^{\mathsf T}{\bf1}=k e_1,\qquad
 \min_e m_e\asymp k/(d\log d),\quad s:=\max_e m_e=O(k/d).
\]
In particular the smallest classes grow and \(s=O(f\log n)\).
Let \(D\) be the symmetric Walsh matrix of order \(d\), allowing a
conjugation by diagonal signs. It satisfies \(D^2=dI\) and has trace
zero. The first \(d\) columns of the desired square are
\(\binom{D}{T}\), with Gram matrix \(nI_d\). In the remaining symmetric
block \(B\) the equation we must preserve is \(BT=-TD\). [Library and
multiplicities](thin_symmetric_margin_rounding.md#giving-the-top-walsh-scale-more-sites)

Write \(L=T/\sqrt k\). The real completion of this border chooses the
sign conjugation of \(D\) and gives a symmetric matrix
\[
 Y=\begin{pmatrix}D&T^{\mathsf T}\\ T&X\end{pmatrix},\qquad
 X=\sqrt n\,J-LDL^{\mathsf T},\qquad Y^2=nI .
\]
Here \(J\) is a balanced involution on the orthogonal complement
of the columns of \(T\), extended by zero on their span. The entry
estimates give
\[
  \max_{ij}\bigl||X_{ij}|-1\bigr|=O(f^{-1/2}),\qquad
  \|LDL^{\mathsf T}\|_{\max}=o(1).
\]
Indeed the leading term is \(\sqrt{d\log k/k}\), the crop error is
\(k^{-1/2+o(1)}\), and the head term is
\(O((d\sqrt{\log k}+\sqrt d\log k+d)/k)\).
[Real completion and entry estimates](symmetric_flat_border.md)

## Making the block degrees integral

Choose \(\alpha=K f^{-1/2}\) for a sufficiently large constant \(K\).
Replace \(X\) by
\[
    F=(1-\alpha)\sqrt n\,J-LDL^{\mathsf T}
      =(1-\alpha)X-\alpha LDL^{\mathsf T}.
\]
This leaves \(FT=-TD\) and costs at most \(\alpha\sqrt n\) in operator
norm. Each entry of \(F\) has magnitude between \(1-O(\alpha)\)
and \(1-\alpha/2\). In binary coordinates
\(P^0=({\bf1}{\bf1}^{\mathsf T}-F)/2\), every entry is at distance
at least \(\alpha/4\) from the boundary of the unit interval and
within \(O(\alpha)\) of one of its endpoints.

For a row of type \(u_e\), let \(b\) record the sum of its binary
entries in each column class. The equation \(FT=-TD\) reads
\(Vb=(ke_1+D u_e)/2\). This target has integral coordinates of one
parity. Indeed two rows of \(D\) disagree in the even number \(d/2\)
of positions, so their scores on \(u_e\) agree modulo four, and
\(4\mid k\). The multiscale integer-margin lemma therefore supplies a
symmetric fractional matrix \(P^1\) for which every row sum into each
class is integral and \(P^1 T=P^0 T\). We can give \(P^1\) binary
diagonal entries with exactly \(k/2\) ones and with the parity of every
diagonal block correct. For completeness, the total of all entries
is \((k^2+kD_{11})/2\equiv k/2\pmod2\). Start with \(k/2\) ones
split as evenly as possible within classes, using both bits in each
class. An even number of class parities require a change. Flip one bit
in each, half upwards and half downwards. The lemma restores the
line sums by changes \(O(1/\min m_e)\) off the diagonal.
[Integer margins, equation (4)](thin_symmetric_margin_rounding.md#giving-the-top-walsh-scale-more-sites)
· [Target parity](thin_clean_row_bank.md)

Writing \(z=d\sqrt{\log(2d)\log(2k)}/k\), the full off-diagonal
change is \(O(z+z^2+1/\min m_e)=O(f^{-1})\). Thus \(P^1\) lies in
the cube, and \(P^1_{ij}(1-P^1_{ij})=O(\alpha)\) everywhere. The
operator cost, including the chosen diagonal, is
\[
 O\!\left(1+\sqrt{d\log(2d)}
   +\frac{d\log(2d)}{k}\bigl(\sqrt{d\log(2d)}+\sqrt{\log(2k)}\bigr)\right)
 = O(\sqrt{n/f}).
\]

## Rounding the rectangles

For each pair of distinct labels, round the rectangle of \(P^1\)
to bits with exactly its row and column sums. Make one independent
choice per unordered pair and copy its transpose to the opposite
rectangle. The following elementary variance estimate will allow us
to add the errors from all these choices.

Let \(p\) be one rectangle. In the bipartite graph of its strictly
fractional entries, any nonisolated vertex has at least two incident
edges, by integrality of its margin. Choose a simple cycle, alternate
signs on its edges, and move by a common signed amount to either of
the first two boundary points in these directions. Choose the two
probabilities to give the displacement mean zero. The margins stay
fixed, at least one entry becomes integral, and entries already
integral stay fixed. It follows in finitely many steps that the
binary output \(Q\) satisfies \(\mathbb E Q=p\).

Two distinct entries on the same line have nonpositive covariance at
the endpoint. At each step the conditional mean of their product is
unchanged if at most one is moved. If both move, the cycle changes
them with opposite signs, so the conditional mean drops by the
conditional second moment of the displacement. Put \(A=Q-p\).
Then \(\mathbb E AA^{\mathsf T}\) has nonpositive off-diagonal entries,
zero row sums since \(A^{\mathsf T}{\bf1}=0\), and diagonal
\(\sum_j p_{ij}(1-p_{ij})\). It is a weighted graph Laplacian.
Applying \((x_i-x_j)^2\le2(x_i^2+x_j^2)\) bounds it above, in
quadratic form order, by twice its diagonal. Transposition gives
the same result for \(\mathbb E A^{\mathsf T}A\).

Let \(M_a\) be the symmetric \(k\)-square with \(A\) and \(A^{\mathsf T}\)
in rectangle pair \(a\) and zero elsewhere, and let \(M=\sum_a M_a\).
These independent matrices are centered. Their norms are at most
\(s\), by the Frobenius norm bound on one rectangle. Since \(M_a^2\)
has just the two diagonal blocks \(AA^{\mathsf T},A^{\mathsf T}A\),
the preceding Laplacian bound gives
\[
 \sigma^2:=\|\mathbb E M^2\|\le
 2\max_i\sum_j P^1_{ij}(1-P^1_{ij})=O(k\alpha).
\]
Also \(v^2:=\|\operatorname{Cov}(\operatorname{vec}M)\|\le2s^2\).
Indeed the coordinate supports of the vectorized \(M_a\) are disjoint,
so independence makes their covariance a direct sum. The trace of each
positive semidefinite summand is at most \(2s^2\).

Sharp concentration for sums of independent self-adjoint matrices now
gives
\[
   \mathbb E\|M\|\ \le\
   2\sigma+O\!\left(\sqrt{v\sigma}\log^{3/4}(2k)
     +s^{1/3}\sigma^{2/3}\log^{2/3}(2k)+s\log(2k)\right).
\]
Here \(s=O((\log n)^{1+C})\), so all terms after \(2\sigma\) are
\(O(n^{1/3}(\log n)^{O_C(1)})\). In particular some outcome costs
only \(O_C(\sqrt{n\alpha})\) in operator norm. Keeping the rectangles
independent matters here. A bound that pays a factor \(\sqrt{\log n}\)
on the leading variance term need not give a vanishing relative
spectral error in (1). [Brailovskaya and van Handel, *Universality and
sharp matrix concentration inequalities*, Corollary 2.17](https://web.math.princeton.edu/~rvan/tuniv240625.pdf#page=15)

Each diagonal class can be completed separately with its prescribed
degrees and diagonal bits. One proof rounds it first as a bipartite
matrix and averages with its transpose. The half-integral edges then
have even degree at every vertex. Alternating along even tours removes
them. The remaining odd components occur in pairs because the
off-diagonal total is even. Changing a single integral edge between
two odd cycles lets each cycle be rounded with its prescribed degrees.
These choices act on disjoint diagonal blocks, so their combined
operator error is at most \(s\). [Degree-preserving symmetric rounding](symmetric_panel_repair.md#making-the-signs-symmetric)

## The spectrum after rounding

Call the binary outcome \(Q\) and set \(B={\bf1}{\bf1}^{\mathsf T}-2Q\).
The preserved class degrees give \(BT=-TD\), and the chosen diagonal
gives \(\operatorname{tr}B=0\). For \(Z\) obtained by replacing \(X\)
in \(Y\) by \(B\), the preceding bounds yield
\[
  \|Z-Y\|_{\rm op}
   \le \alpha\sqrt n+O_C\bigl(\sqrt{n/f}+\sqrt{n\alpha}+s\bigr)
   =O_C(\sqrt n\, f^{-1/4}).
\]
Every singular value of \(Y\) is \(\sqrt n\), proving the spectral
estimate. In the two orthogonal coordinate frames given by the
first \(d\) coordinate vectors and by \(\binom{0}{L}\), the restriction
of \(Z\) is
\[
     \begin{pmatrix}D&\sqrt k\,I\\ \sqrt k\,I&-D\end{pmatrix}.
\]
This block squares to \(nI_{2d}\) and has trace zero, proving all
the exact assertions. On the remaining \(n-2d\) dimensions, (1)
allows nonzero Gram error. Proving that this error can be made zero
would give a Hadamard matrix at order \(n\).

## Which class sums could lead to full orthogonality?

Let \(E\) be the \(k\)-by-\(g\) matrix of class indicators. Fixing
every row degree into every class fixes \(C=BE\) for all subsequent
binary draws. Any Hadamard completion must obey
\[
       C^{\mathsf T}C=E^{\mathsf T}(nI-TT^{\mathsf T})E.       \tag{2}
\]
Both sides can be computed as soon as the degrees have been chosen.
If they differ, the conditional probability of exact completion is zero.

In fact the uniform contraction in this proof forces them to differ
for every choice of margins within our operator bound, if \(K\) is
chosen sufficiently large. Let \(S=\operatorname{col}E\cap
(\operatorname{col}T)^\perp\). It has dimension \(g-d>0\) since
the columns of \(T\) are constant on each class. For a unit \(x\in S\)
we have \(\|Fx\|=(1-\alpha)\sqrt n\). Put
\(F_1={\bf1}{\bf1}^{\mathsf T}-2P^1\). The margin lemma bounds
\(\|F_1-F\|\le K_0\sqrt{n/f}\) with \(K_0\) independent of \(K\).
Choose \(K>2K_0\). Every binary draw with these margins agrees with
\(F_1\) on \(\operatorname{col}E\), so
\[
     \|Bx\|\le(1-\alpha/2)\sqrt n\quad (x\in S,\ \|x\|=1).
\]
Equation (2) requires \(\|Bx\|=\sqrt n\) on this same space. Thus
resampling rectangles with the selected margins cannot finish the
construction, even at an order that already admits a Hadamard matrix.
The defect is measurable before sampling. On the \(g-d\) dimensional
space of vectors \(\binom{0}{x}\) with \(x\in S\), the Rayleigh quotient
of \(Z^2-nI\) is at most \(-(\alpha-\alpha^2/4)n\). By the min–max
principle there are at least \(g-d\) eigenvalues this far below zero.
[Exact check of the class-sum test](../tests/test_conditioned_symmetric_clean_rows.py)

It is possible to say precisely what (2) buys if the entries are
allowed to be real. Suppose candidate margins \(C\) admit a symmetric
real block \(B_0\) with \(B_0E=C\) and \(B_0T=-TD\). Then (2) is
necessary and sufficient for these margins to admit a symmetric real
completion with square \(nI\) after adjoining the sign border.
Indeed on \(S\) the prescribed map \(A:x\mapsto B_0x/\sqrt n\) takes
values perpendicular to the columns of \(T\). Equation (2) says it
preserves inner products there. Its compression to \(S\) is symmetric.
On \(S+AS\), send \(x+Ay\) to \(Ax+y\) for \(x,y\in S\).
The two vectors have the same norm by these two identities, so the
map is well defined and is an isometry. Applying it twice gives the
identity. Extend it by any symmetric involution on the remaining
space perpendicular to \(T\). Multiplying by \(\sqrt n\) and using
the prescribed action \(-D\) in the frame \(T/\sqrt k\) gives the
required real block. One may also balance the trace since
\(2\dim S=o(k)\) here and \(k-d\) is even. To turn real completion
into sign completion, the individual entries must reach the binary
endpoints. A [degree-changing switch](symmetric_cycle_repair.md)
describes how some integral choices of \(C\) can be altered while
retaining \(BT=-TD\).

## Keeping the real class sums during contraction

For the full range of \(f\) in (1) we can keep every real class sum
\(XE\) and still move all entries into the interior of the sign cube.
Write \(P_E=E(E^{\mathsf T}E)^{-1}E^{\mathsf T}\) for averaging within
classes and \(Q_E=I-P_E\). We choose the real completion so that
\[
                       \|XP_E\|_{\max}\le 1/12.                 \tag{3}
\]
Then \(Q_EXQ_E=X-XP_E-P_EX+P_EXP_E\) differs from \(X\) by at most
\(1/4\) in each entry, by symmetry and averaging. Put
\[
                         F'=X-\alpha Q_EXQ_E .
\]
It differs entrywise from \((1-\alpha)X\) by at most \(\alpha/4\).
Since \(\bigl||X_{ij}|-1\bigr|=O(f^{-1/2})\), choosing \(K\)
sufficiently large gives slack at least \(\alpha/2\) in the sign
cube. The operator cost is at most \(\alpha\sqrt n\). We have
\(F'E=XE\) and \(F'T=-TD\), so the real class sums satisfy (2)
exactly.

To prove (3), reserve a Sylvester matrix \(W_M\) of fixed order
\(M=4096=2^{12}\) in the donor for the inner order \(k\). Increasing
the exponent of the symmetric dyadic grid by twelve gives a donor
\(H_h\otimes W_M\) of order \(N=hM\) just above \(k\), with
\(N-k=k^{o(1)}\). Keep the first \(k\) principal sites in tensor
order and call the crop \(A\). The donor has trace zero. The crop also
has equal numbers of positive and negative diagonal entries, since
consecutive even and odd Walsh indices have opposite diagonal signs
and \(k\) is even. The real crop construction gives a balanced
symmetric involution \(U_0\) with
\(\|\sqrt k\,U_0-A\|_{\max}\le k^{-1/2+o(1)}\).
Assign the physical rows of \(T\) in consecutive class intervals.
[Symmetric dyadic grid and real crop](symmetric_ternary_frames.md#approximating-all-the-entries-at-a-prescribed-order)

A fibre consists of the \(M\) Walsh coordinates at one outer index.
For \(u\in\mathbb F_2^{12}\) put
\[
 \beta(u)=(-1)^{u_1u_2+u_3u_4+\cdots+u_{11}u_{12}}.
\]
The sum of \(\beta\) against any Walsh character has absolute
value \(\sqrt M\). It factors into six two-bit sums, each equal to
\(2\) or \(-2\). Give each fibre \(a\) an independent uniform sign
\(\xi_a\), set \(\epsilon_{a,u}=\xi_a\beta(u)\), and conjugate
\(U_0\) by \(\operatorname{diag}(\epsilon)\) to obtain \(U\).
In a fixed row of the switched crop, a whole fibre contributes
\(\pm\sqrt M\) to a class sum. A class interval has at most two
incomplete end fibres. Consequently, for every choice of the signs,
\[
  \|\sqrt k\,UP_E\|_{\max}
  \le M^{-1/2}+2M/\min_e m_e+k^{-1/2+o(1)} < 1/16
\]
eventually. This only uses \(\min_e m_e\to\infty\).

We verify that these fibre signs also give the estimates used to
complete the real border. Let \(P=TT^{\mathsf T}/k\) and let \(S\)
have one column per fibre with entries \(\beta(u)\) there and zero
elsewhere. Thus \(\epsilon=S\xi\) and \(\|S\|\le\sqrt M\).
A linear sum in \(\epsilon\) gains at most a factor \(M\) in its
squared coefficient norm. A quadratic form with coefficient matrix
\(G\) now has coefficient matrix \(S^{\mathsf T}GS\), whose operator
and Frobenius norms are at most \(M\) times the old bounds. The
means require care because signs in one fibre are dependent.

For an entry of \(PUP\) we have
\(G=\operatorname{diag}(P_{i,*})U_0\operatorname{diag}(P_{*,j})\).
Summing absolute values over pairs in the same fibre bounds the
new mean by \(O(Md/k^{3/2})\), using Cauchy–Schwarz on the fibre
sums and \(\|P_{i,*}\|_2=\sqrt{d/k}\). For the squared row norm
of \(UT/\sqrt k\) the coefficient matrix is positive semidefinite,
so its new mean is at most \(M\operatorname{tr}G=O(Md/k)\).
The linear concentration and the Hanson–Wright bounds from the
real border proof now give the first three estimates in its display
(2) with constants depending only on \(M\).

Finally, \(\operatorname{tr}(PU)\) has coefficient matrix
\(G_{ij}=P_{ij}(U_0)_{ij}\). There are at most \(Mk\) same-fibre
pairs, each of magnitude \(O(d/k^{3/2})\). Its mean is therefore
\(O(Md/\sqrt k)\) in absolute value and its standard deviation is
\(O(M\|G\|_F)=O(M\sqrt{d/k})\). Chebyshev's inequality allows
a single choice satisfying the three preceding estimates and
\(\lvert\operatorname{tr}(PU)\rvert=O(Md/\sqrt k+M\sqrt{d/k})\).
In the border proof the trace enters the entry error as
\(\sqrt k\,|b|=O(|\operatorname{tr}(PU)|/\sqrt k)\).
Its new contribution is \(O_M(d/k)\), within \(O(f^{-1/2})\).
The rest of that proof, including the orientation of \(D\), gives
\(\|X-\sqrt k\,U\|_{\max}=O(f^{-1/2})\).
Averaging transfers our fibre estimate to (3).
[Real border and concentration estimates](symmetric_flat_border.md#a-random-sign-conjugation-at-the-inner-order) ·
[Exact Walsh fibre checks](../tests/test_thin_symmetric_margin_rounding.py)

After this change the real inputs to degree rounding have the
required class Gram. The remaining arithmetic question is whether
one can choose integer sums with that Gram, their prescribed
parities and bounds, and symmetry of the class totals. Even such
sums would still need a binary completion that is orthogonal on
the remaining directions.

## Integral class Grams on both sides of the target

For every sufficiently large order in (1), two symmetric trace-zero
sign squares with the prescribed border give integer class sums
whose Grams bracket (2) in positive semidefinite order. Both
inequalities are strict in every direction of \(S\).

Use the same real completion \(X\) as in (3). Denote the orthogonal
projection on \(S\) by \(P_S=P_E-P\), where \(P=TT^{\mathsf T}/k\).
Set \(\beta=K_1/\sqrt f\) and replace the preceding \(F'\) by
\[
       F_+=F'+\beta(XP_S+P_SX-P_SXP_S).
\]
The added term annihilates the columns of \(T\), since \(X\)
preserves their span. For \(x\in S\) it equals \(\beta Xx\), giving
\(F_+x=(1+\beta)Xx\). Moreover
\(XP_S=XP_E-XP\) and \(P_SXP_S=P_EXP_E-PXP\), since \(X\)
commutes with \(P\). Here \(XP=PXP=-LDL^{\mathsf T}\) has maximum
entry \(o(1)\). By (3), the change from \(F'\) costs at most
\((1/4+o(1))\beta\) entrywise and at most \(3\beta\sqrt n\) in
operator norm.

Take \(K_1>2K_0\), with \(K_0\) the constant in the sign-coordinate
margin bound, and then take \(K\) sufficiently large compared with
\(K_1\) and the constants in the real border bound. The entries of
\(F_+\) now have slack of order \(\alpha\) and are within
\(O(\alpha)\) of a sign. Its distance from \(X\) in operator norm is
at most \((\alpha+3\beta)\sqrt n\). The targets for degree rounding
are unchanged. Its entry correction off the diagonal is \(O(1/f)\)
and its operator cost is at most \(K_0\sqrt{n/f}\), including the
chosen binary diagonal. These two bounds depend on the library and
the rounding steps, uniformly in the fractional input. Complete
the resulting integral margins to a symmetric sign matrix \(B_+\)
by the rectangle procedure above. Its action on \(S\) agrees with
the corrected fractional input, so
\[
                 \|B_+x\|\ge(1+\beta/2)\sqrt n\,\|x\|
                    \qquad(x\in S).
\]
For \(B_-\) use the integral margins from the uniform contraction,
which gave the reverse bound \((1-\alpha/2)\sqrt n\,\|x\|\).

For clarity, write \(G_\pm=(B_\pm E)^{\mathsf T}(B_\pm E)\) and
\(G_*=E^{\mathsf T}(nI-TT^{\mathsf T})E\). For a class coefficient
vector \(v\), decompose \(Ev=y+x\) with \(y\in\operatorname{col}T\)
and \(x\in S\). Both \(B_\pm\) and \(X\) preserve
\(\operatorname{col}T\) and its orthogonal complement and agree on
\(y\). Thus \(v^{\mathsf T}(G_\pm-G_*)v=\|B_\pm x\|^2-n\|x\|^2\).
In particular \(G_-\preceq G_*\preceq G_+\), with equality in either
quadratic form exactly when \(Ev\in\operatorname{col}T\).
For any one positive semidefinite linear test
\(G\mapsto\operatorname{tr}(AG)\), mixing the two integer systems
can give the desired expectation. The mixing probability may depend
on \(A\), and neither endpoint supplies equality in (2).

## One law with the exact expected Gram matrix

There is a finite probability distribution on the symmetric sign
matrices of (1), all with the same fixed border \(D,T\), for which
\[
                            \mathbb E Z^2=nI_n.                    \tag{4}
\]
The distribution can be supported entirely on matrices which fail
the class Gram test (2). In fact their compressed Gram errors have
operator norm at least \(c n/\sqrt f\) in orthonormal class coordinates,
for an absolute \(c>0\). Thus even the exact mean of the full Gram,
with all the spectral and orthogonality guarantees in (1) holding
on every draw, can coexist with zero probability of a Hadamard draw.

Let \(N=E\operatorname{diag}(m_e^{-1/2})\), so \(N^{\mathsf T}N=I_g\).
In these coordinates put \(P_0=N^{\mathsf T}PN\) and \(S_0=I_g-P_0\).
The image of \(NS_0\) is the physical space \(S\) from the preceding
sections. The \(e\)th diagonal of \(P_0\) is
\(\lambda_e=d m_e/k\), since the sign row repeated in class \(e\)
has squared norm \(d\). For a symmetric free block \(B\), measure the
Gram error on \(S\) by
\[
     G(B)=(BNS_0)^{\mathsf T}(BNS_0)-nS_0 .
\]
We shall show that for every nonzero real symmetric test
\(A=S_0 A S_0\) there is an attainable sign block \(B\) satisfying
\[
              \operatorname{tr}(A G(B))\ge \beta n\|A\|_*,
              \qquad \beta=K_1/\sqrt f .                         \tag{5}
\]
Here \(\|A\|_*\) is the sum of its absolute eigenvalues. The constant
\(K_1\) is fixed independently of the test and of \(n\).

### A bounded perturbation for each test

Write \(\Pi\) for the positive spectral projector of \(A\). Its range
lies in that of \(S_0\). For a standard Gaussian \(g\)-vector \(z\),
clip each coordinate of \(\Pi z\) to \([-L,L]\), where \(L\) is a fixed
large constant, and call the result \(y\). It is centered by symmetry,
and \(y\) approximates the required covariance in operator norm.
Indeed put \(r=y-\Pi z\) and \(p=2\exp(-L^2/2)\). For every unit
vector \(v\), the almost-everywhere gradient of \(v^{\mathsf T}r\)
is \(-\Pi\operatorname{diag}({\bf1}_{|(\Pi z)_j|>L})v\).
Every coordinate of \(\Pi z\) has variance at most one, so the
mean squared norm of this gradient is at most \(p\).
Gaussian Poincaré gives \(\operatorname{Var}(v^{\mathsf T}r)\le p\).
Cauchy–Schwarz on the cross term with \(v^{\mathsf T}\Pi z\) now gives
\(\|\operatorname{Cov}(y)-\Pi\|_{\rm op}\le 2\sqrt p+p\).
Choose \(L\) so this last number is at most \(1/32\).
[Gaussian concentration and Poincaré inequalities, Appendix A.1](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2023/Archive/EECS-2023-259.pdf#page=83)

Form a \(k\)-by-\(g\) matrix \(Y_1\) from independent copies of
\(y^{\mathsf T}\). Every \(v^{\mathsf T}y\) is a centered
\(\|v\|_2\)-Lipschitz function of a standard Gaussian vector.
Consequently every unit bilinear test of \(Y_1\) is a centered
one-Lipschitz function of the entire Gaussian sample. Apply Gaussian
concentration to \(1/4\)-nets of sizes at most \(9^k,9^g\) to get
\(\|Y_1\|_{\rm op}\le C\sqrt k\) with failure probability at most
\(n^{-12}/2\), using \(g=o(k)\). The functional
\((P_0y)_e\) is \(\sqrt{\lambda_e}\)-Lipschitz. A union bound gives
\(\lvert(P_0y_i)_e\rvert\le C\sqrt{\lambda_e\log n}\) for every
sample row \(i\) and every class, with the same failure bound.
The constants can be chosen independently of \(\Pi\). On this joint
event,
\[
 \|Y_1 S_0 N^{\mathsf T}\|_{\max}
 \le \frac{L}{\sqrt{\min m_e}}+C\sqrt{\frac{d\log n}{k}}
 =O(f^{-1/2}).
\]
The identity \(\lambda_e/m_e=d/k\) is why this estimate covers even
the smallest classes for arbitrarily slowly increasing \(f\).

On the joint event put \(U=Q_E Y_1 S_0 N^{\mathsf T}\), and put
\(U=0\) on its complement. Subtracting a class average increases
the maximum entry by at most a factor of two. Thus always
\(\|U\|_{\max}=O(f^{-1/2})\) and \(\|U\|_{\rm op}=O(\sqrt n)\).
It sends \(S\) into \((\operatorname{col}E)^\perp\) and vanishes
on \(S^\perp\). The event is unchanged by reversing all Gaussian
signs, so \(\mathbb E U=0\). Before setting the exceptional outcomes
to zero, independence and centering give
\[
     \mathbb E [Y_1^{\mathsf T}Q_E Y_1]
                    =(k-g)\operatorname{Cov}(y).
\]
Truncation changes this identity by at most \(L^2kg\,n^{-12}\)
in operator norm, since \(\|Y_1\|_F^2\le L^2kg\) deterministically.
In particular, for large \(n\),
\[
  \left\|\frac{\mathbb E (UN)^{\mathsf T}(UN)}{k-g}-\Pi
  \right\|_{\rm op}\le 1/16 .                                    \tag{6}
\]

### Separation with integer margins

Use the original uniform contraction \(F\) with \(\alpha=\beta\).
It gives \(FT=-TD\) and \(FNS_0=(1-\beta)XNS_0\).
For the specified test take
\[
        F_A=F+\gamma(U+U^{\mathsf T}),\qquad
        \gamma=\sqrt{4\beta n/(k-g)} .
\]
Both added terms annihilate \(T\). Their combined entry cost is
\(O(\sqrt\beta/\sqrt f)=o(\beta)\), below the original slack
\(\beta/2\). All entries of \(F_A\) remain within \(O(\beta)\)
of a sign, and \(\|F_A-X\|_{\rm op}=O(\sqrt{\beta n})\) on every
outcome. Since \(U^{\mathsf T}N=0\), its exact action on \(S\) is
that of \(F+\gamma U\). The mixed term in the expected Gram vanishes
by centering. On \(S\) the original \(X\) has square \(nI\), giving
by (6)
\[
    \mathbb E G(F_A)
       = n(-2\beta+\beta^2)S_0+4\beta n(\Pi+R),
          \qquad \|R\|_{\rm op}\le1/16 .
\]
Since \(2\operatorname{tr}(A\Pi)-\operatorname{tr}A=\|A\|_*\),
the mean of \(\operatorname{tr}(A G(F_A))\) is at least
\((2-\beta-1/4)\beta n\|A\|_*\). Select one outcome attaining at
least this bound. No simultaneous choice for different tests is needed.

The symmetric margin correction gives a fractional block \(F_1\)
with feasible integer class sums, \(F_1 T=-TD\), and
\(\|F_1-F_A\|_{\rm op}\le K_0\sqrt{n/f}\); its off-diagonal
entry cost \(O(1/f)\) fits in the slack. Here \(K_0\) is uniform
in the input and includes the choice of the binary diagonal.
For large \(n\), \(\|F_A\|_{\rm op}\le 2\sqrt n\). Expanding the two
Gram matrices bounds \(\|G(F_1)-G(F_A)\|_{\rm op}\) by
\(5K_0 n/\sqrt f\). Choose \(K_1>20K_0\), large enough also for
the original contraction estimate. Complete the integral margins
by the rectangle rounding above, selecting an outcome with operator
error \(O_C(\sqrt{\beta n})\). Such an outcome exists uniformly
for these inputs since every off-diagonal variance is \(O(\beta)\).
The binary square in sign coordinates has \(BN=F_1N\), hence exactly
the same \(G\) as \(F_1\). For large \(n\) this proves (5).
Its full matrix \(Z\) still has trace zero, the fixed border and the
spectral estimate (1), including on the outcomes selected this way.

### Passing from class averages to every pair of coordinates

Consider the finite set of sign blocks with these guarantees and
\(\|G(B)\|_{\rm op}\ge\beta n\). Inequality (5) puts every selected
block in this set by trace duality. Its Gram-error convex hull contains
the operator-norm ball of radius \(\beta n\) about zero in the space
of symmetric maps on \(\operatorname{im} S_0\). Indeed (5) bounds its
support function below by that of the ball in every direction, so a
separating hyperplane is impossible. In particular there is a finite
mixture with \(\mathbb E G(B)=0\). On \(\operatorname{col}T\) every
block has the exact action \(-D\) in the normalized frame \(T/\sqrt k\),
and by symmetry there are no cross terms between that space and \(S\).
Thus the mixture has \(\mathbb E (BE)^{\mathsf T}(BE)=G_*\)
on the entire class space.

Finally, independently permute the sites within every class, using
the same uniform permutation on rows and columns and fixing the
first \(d\) indices. This leaves \(D,T\), the trace, the spectrum,
and the class Gram of each draw unchanged. Put \(W=Z^2-nI\) after
this randomization. Its first \(d\) rows and columns vanish on every
draw. Each diagonal entry also vanishes because every row has \(n\)
signs. In the lower block, every pair of distinct classes has total
expected error zero by the class Gram identity; permutation symmetry
makes its individual expected entries equal, hence zero. In a
diagonal class block the same reasoning applies to the off-diagonal
entries, since the diagonal already vanishes. This proves (4).
The lower bound on \(\|G(B)\|_{\rm op}\) holds throughout the mixture
and after permutation. In particular every draw has
\(\|Z^2-nI\|_F^2\ge \beta^2n^2\), since compression by an orthonormal
frame cannot increase the operator norm. A row-pair inner product can
have either sign, whereas its square contributes to this error in
every draw. [Exact finite example with cancellation](../tests/test_conditioned_symmetric_clean_rows.py)

The weights in (4) can be taken rational. On this finite support,
the equations for the weights have integer coefficients in the
physical coordinates, so their nonempty probability polytope has a
rational vertex. At order eight a separate control takes 4,224
permutations of a switched Walsh square. Every retained class Gram
misses its target, while the full average Gram is \(8I\).
[Exact permutation average](../tests/test_symmetric_flat_border.py)
