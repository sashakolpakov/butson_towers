# A well-conditioned sign square with few nonorthogonal pairs and exact margins

At every sufficiently large multiple of four \(n\) there is a normalized
sign square \(X\) with all other row and column sums zero, for which
\[
 \max(P_r(X),P_c(X))\le n^{-1/3+o(1)},\qquad
 c\sqrt n\le\sigma_{\min}(X)\le\sigma_{\max}(X)\le C\sqrt n .
\]
Here \(P_r,P_c\) are the fractions of unordered pairs of distinct rows
or columns with nonzero inner product. Deleting the positive row and
column and coding a positive sign as one gives a binary square with
all margins \(n/2-1\).

The construction also controls the Gram energy. Put
\[
 M=2^{\lceil C_0(1+\log\log(3n))^3\rceil}
\]
with \(C_0\) at least the absolute constant in the
[Hadamard order theorem](complementary_matrix_orders.md). The following
parameter choice will allow any available Hadamard order \(p\). Suppose
\[
 n=p^2s+d,\qquad h=p^2s,\qquad M\mid p,\qquad
 p\longrightarrow\infty,\qquad pM=o(d),\qquad pd=o(n),             \tag{1}
\]
and Hadamard matrices of orders \(p,s\) are given. Then one square
has the stated margins and singular-value bounds, together with
\[
 \max(P_r,P_c)=O(1/p),\qquad
 \|XX^T-nI\|_F^2=(3+o(1))n^2d.                                    \tag{2}
\]
At least \(n-O(d)\) singular values equal \(\sqrt h\) exactly.

For a choice valid at every large \(n\), use a power of two \(p\ge M\)
with \(p^3M=o(n)\). Choose \(p^2M\le d<2p^2M\) congruent to \(n\)
modulo \(p^2M\). Now \(s=(n-d)/p^2\) is a multiple of \(M\) and its
odd part is at most \(n\), so the order theorem supplies \(H_s\).
The largest power of two below \((n/M)^{1/3}/\log n\) gives the
exponent \(1/3\). Choosing \(p=M\) instead gives one square with
energy \(n^{2+o(1)}\) and both failure probabilities \(O(1/M)\),
smaller than any fixed inverse power of \(\log n\).

## How to split the border width

A palette of order \(t\) is the set of rows of a Hadamard matrix of
that order. We will need at most four palettes with respective widths
\(w_k\), where \(d=\sum_k t_kw_k\), \(t_k\asymp p\) and
\(w=\sum_k w_k=O(d/p)=o(s)\). Most coordinates of the border will
belong to a single palette of order \(p\).

Let \(t_0=3^e+1\) with \(e\) the largest positive odd integer for
which \(3^e+1\le p/2\). Thus \(p/20\le t_0\le p/2\) eventually and
\(t_0/4\) is odd. Paley's construction supplies its Hadamard matrix.
Choose \(0\le w_0<M/4\) so that \((t_0/4)w_0\equiv d/4\pmod{M/4}\);
\(4\mid d\) follows from (1). Omit this palette if \(w_0=0\).
Put \(d'=d-t_0w_0\) and use \(k=\lfloor d'/p\rfloor-1\) copies of
the order-\(p\) palette as a single block of width \(k\).
The remainder \(R=d'-kp\) lies in \([p,2p)\) and is divisible by
\(M\). If \(R=p\), add one more copy to the dominant block. Otherwise
\(p\ge2M\). Split \(R\) into two positive multiples of \(M\) differing
by at most \(M\). Each lies in \([p/4,p]\) and is a Hadamard order
by the order theorem. The non-dominant
palettes occupy only \(O(pM)=o(d)\) coordinates. Assign each palette's
rows to the \(p\) routing labels surjectively, with the row at label
zero used only once. Distributing the remaining labels evenly keeps
all multiplicities bounded by an absolute constant. For the dominant
palette use each row exactly once.
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

## A pair of balanced sign matrices for the inner order

For a normalized Hadamard matrix \(H\) of order \(s\) and
\(w=o(s)\), with \(w\to\infty\), there are \(s\)-by-\(w\) matrices of
signs \(U,V\) whose columns all sum to zero and which satisfy
\[
 \|U^TU-sI\|+\|V^TV-sI\|=o(s),\qquad
 V^TH^{-1}U=\Lambda+E,\quad \|E\|=o(\sqrt s),\quad
 c\sqrt s\,I\preceq\Lambda\preceq\sqrt s\,I,                       \tag{3}
\]
where \(\Lambda\) is diagonal and unmarked norms are operator norms.

Draw a standard Gaussian \(g\in\mathbb R^s\) and let
\(b=\operatorname{sgn}(g)\), \(c'=\operatorname{sgn}(H^Tg/\sqrt s)\).
Each vector separately has independent fair sign coordinates. For two
standard Gaussian coordinates with correlation \(r\), their signs
have correlation \(2\arcsin(r)/\pi\), by measuring the angle between
the two corresponding half-planes. Thus
\[
 q=(c')^T H^{-1} b\le\sqrt s,\qquad
 \mathbb E q=(2/\pi)s\arcsin(1/\sqrt s)\ge(2/\pi)\sqrt s .
\]
The event \(q\ge\sqrt s/4\) and
\(|\mathbf1^Tb|,|\mathbf1^Tc'|\le A\sqrt s\) has probability at
least an absolute \(\rho>0\) for fixed large \(A\), by the mean
bound and Chebyshev's inequality. This use of a positively correlated
sign pair is related to probabilistic Hadamard bordering for
determinants. [Brent, Osborn and Smith](https://arxiv.org/abs/1501.06235)

Draw \(m=\lceil 3w/\rho\rceil=o(s)\) independent pairs *before*
restricting to those meeting this event. Their matrices \(U_0,V_0\)
each have independent fair entries. Both Gram matrices are
\(sI_m+o(s)\) in operator norm with probability tending to one.
Indeed for each unit vector \(z\), each row dot product is
subgaussian with variance one, so the sum of its squared values
deviates from \(s\) by \(\eta s\) with probability at most
\(2\exp(-c\eta^2s)\) for \(0<\eta<1\), by the exponential
moment bound for sums of independent subexponential variables.
Taking a \(1/4\)-net of size \(9^m\) gives the claim with
\(\eta\to0\) and \(m=o(\eta^2s)\).

Write \(T=V_0^TH^{-1}U_0\). Its off-diagonal part has norm
\(O(\sqrt m)\) with probability tending to one. For disjoint sets
\(I,J\) partitioning the indices, condition on \((V_0)_I\) with norm
at most \(2\sqrt s\). This matrix is independent of \((U_0)_J\).
For fixed unit vectors on the two index sets, the corresponding
bilinear form in \(T_{I,J}\) is a sum of independent signs with
squared coefficient norm at most four. Nets on both spheres, a
union over all \(2^m\) partitions and the scalar sign tail bound show
that every such block has norm \(O(\sqrt m)\), apart from a
probability \(\exp(-c m)\) and the single event
\(\|V_0\|>2\sqrt s\). For a uniform random partition, the average
of the rectangular block extended by zeros is one quarter of the
off-diagonal matrix, proving the bound.

With probability tending to one at least \(w\) of these \(m\) pairs
meet the score and sum conditions. Restrict to \(w\) such columns.
Principal restriction preserves the preceding norm estimates.
Balance each chosen vector by reversing a uniform subset of its
majority signs, independently across columns. Each column changes
on \(O(\sqrt s)\) entries. Conditional on the vectors, any one entry
changes with probability \(O(1/\sqrt s)\). The maximum number of changes
in any row in either matrix is \(O(w/\sqrt s+\log s)\) with probability
tending to one, by a Chernoff bound and a union bound. The two
perturbations therefore have norm
\(O(\sqrt w+s^{1/4}\sqrt{\log s})=o(\sqrt s)\) by their maximum
absolute row and column loads. This changes the two Grams by \(o(s)\)
and the score matrix by \(o(\sqrt s)\). Using the original retained
diagonal scores for \(\Lambda\) proves (3).

## Passing through two routing indices

Let \(J,K\) be normalized Hadamard matrices of order \(p\), and set
\(A=J\otimes K\otimes H\). Its row labels are \((i,j,x)\) and
its column labels are \((a,b,y)\). Regard the assigned row of palette
\(k\) at label \(i\) as a column vector \(u_i^k\) of length \(t_k\).
Split \(U,V\) from (3) into column blocks \(U_k,V_k\) of widths \(w_k\).
Take the \(h\)-by-\(d\) sign wings \(B,C^T\) as follows, with coordinates
\((e,l)\) ranging over \(t_k,w_k\) in block \(k\):
\[
 B_{ijx,k e l}=K_{ji}(u_i^k)_e(U_k)_{xl},\qquad
 C^T_{aby,k e l}=J_{ba}(u_b^k)_e(V_k)_{yl}.
\]
For \(z=(z_k)_k\in\mathbb R^d\) let \(Qz\) have \(p\) blocks of width
\(w\). Its \(i\)-th block concatenates \(((u_i^k)^T\otimes I_{w_k})z_k\)
over \(k\). The eigenvalues of \(Q^TQ\) are between \(c p\) and \(C p\):
on palette \(k\) they are \(t_k\) times the multiplicities of its
orthogonal rows. On the dominant palette \(Q^TQ=pI\).

In \(A^TB\) the sum over \(j\) gives
\(\sum_j K_{jb}K_{ji}=p\,\mathbf1_{i=b}\). The remaining factor
\(J_{ba}\) occurs again in \(C\), and summing its square over \(a\)
gives the other factor \(p\). Consequently
\[
 CA^{-1}B=Q^T(I_p\otimes V^TH^{-1}U)Q,\qquad
 B^TB=pQ^T(I_p\otimes U^TU)Q.                                    \tag{4}
\]
The identity for \(CC^T\) uses \(V^TV\). The diagonal-score contribution
\(Q^T(I_p\otimes\Lambda)Q\) in (4) has least eigenvalue at least
\(c p\sqrt s\). The score error has norm \(o(p\sqrt s)\). Thus all
singular values of \(CA^{-1}B\) lie between absolute positive
multiples of \(\sqrt h=p\sqrt s\). Both wings have norm \(O(\sqrt h)\).

Dephase at the first native row and column, multiplying only the
new rows and columns by signs. This preserves the singular values
of the score matrix in (4). After dephasing take the added corner
\[
 D=\begin{pmatrix}D_0&-D_0\\-D_0&D_0\end{pmatrix},
\]
where \(D_0\) is a \(d/2\)-square crop of the smallest dyadic
Hadamard order at least \(d/2\). Its lines in the full corner are
balanced and \(\|D\|\le2\sqrt d\). The Schur complement
\(D-CA^{-1}B\), using the dephased wings, still has singular values
of order \(\sqrt h\). Both block triangular factors in Schur
elimination and their inverses have bounded norm because
\(\|A^{-1}B\|,\|CA^{-1}\|=O(1)\). The full bordered square therefore
has its singular values in \([c_*\sqrt h,C_*\sqrt h]\) for absolute
positive constants \(c_*,C_*\).

## Repairing the native margins

The columns of \(B\) and the rows of \(C\) have sum zero, since all
inner columns are balanced. Dephasing preserves these sums. On a
native row, the sum across the new slots vanishes unless \(i=0\):
after dephasing, each palette word is tested against \(u_0^k\).
Similarly only native columns with \(b=0\) can have a nonzero sum
in their new slots. Let \(R,T\) be those respective exceptional
sets with the positive lines omitted. Each has at most \(L=h/p\) labels.

Code the nonborder native square in zeros and ones. The changes
needed in its row and column sums are \(-(B\mathbf1)_i/2\) and
\(-(C^T\mathbf1)_j/2\). They are integers of magnitude at most
\(d/2\), and their signed totals are \(d/2\) on both axes: the
omitted native border sees \(d\) positive signs and the new lines
are balanced. Write \(a_i,b_j\) for their absolute values. By the
wing norms and the sizes of their supports,
\[
 \sum a_i^2+\sum b_j^2=O(hd),\qquad
 \sum a_i+\sum b_j=O(N),\qquad N=\sqrt{Lhd}.
\]
Take \(k=\lceil K_0d\rceil\) with \(K_0\) a large absolute constant.
We have \(d\gg\log h,\ k=o(L)\) and \(N/k=o(L)\) by (1), since
\(d/p\to\infty\). The following three steps change only native
nonborder cells.

1. Choose \(k\) auxiliary native columns \(T_1\) outside \(T\) and
   the positive column, such that every affected row has at least
   \(k/3\) entries of each bit in \(T_1\). Every full nonborder
   native row is balanced and the exclusions cost \(o(h)\), so
   sampling without replacement and a union bound give such a set.
   Fix all row deficits using \(T_1\). Charge an edit in row \(i\)
   ordinary cost one and weighted cost \(a_i\) to its column.
   The two total charges are \(O(N)\) and \(O(hd)\). If the two
   thresholds are fixed large multiples of these totals divided by
   \(k\), fewer than \(k/12\) columns exceed either threshold combined.
   At most \(d/2\) cells have already been used in the row. Choose an
   eligible unused cell below both thresholds. The maximum ordinary
   and weighted loads per column are \(O(N/k+1)\) and \(O(hd/k+d)\).
   Cauchy–Schwarz on each row bounds the squared operator norm of
   this change by the maximum weighted column load.

2. The \(T_1\) columns gained a signed total \(d/2\) and did not
   originally need adjustment. Specify their interim changes from
   their original totals as zeros and ones summing to \(d/2\). Pair
   excess columns with deficient columns, switching a \((1,0)\) to a
   \((0,1)\) within one row. Use \(L\) auxiliary rows \(R_1\) outside
   \(R\) and the positive row. Any ordered pair of distinct original
   nonborder columns has \(h/4\) rows with pattern \((1,0)\), by
   balance and orthogonality. Sampling \(R_1\) without replacement
   supplies at least \(L/6\) for every pair. These rows were untouched
   in step 1. No \(T_1\) column changes more than \(O(N/k+1)=o(L)\)
   times in this step, by monotonicity. Always choose a least-used
   eligible row. There are \(O(N+d)\) switches in total and each row
   is used \(O(N/L+1)\) times. The squared operator norm of this
   change is bounded by the product of its largest absolute row
   and column sums, \(O((N/L+1)(N/k+1))=O(hd/k+o(h))\).

3. The remaining column adjustments have absolute values
   \(\ell_j\le d\), signed sum zero, and \(\sum\ell_j^2=O(hd)\).
   Only \(T\cup T_1\) occurs, with at most one unit per \(T_1\)
   column. Select \(k\) native rows \(R_2\) outside \(R\cup R_1\)
   and the border. No cells there have changed. Uniform sampling
   supplies at least \(k/6\) rows of each required ordered pattern
   for every column pair. Use monotone column switches on these rows.
   At most \(2d\) rows of any pool can have been spoiled by earlier
   switches in this step. Charge \(\ell_j+\ell_l\) to the
   row of a switch in columns \(j,l\), choosing a least-charged
   eligible row. Total charge is \(\sum\ell_j^2\), so the maximum
   row charge is \(O(hd/k+d)\). Cauchy–Schwarz on each column
   bounds the squared operator norm by that maximum charge.

All margins now have their target values. In sign coordinates the
total native perturbation has norm at most
\(C_1\sqrt{h/K_0}+o(\sqrt h)\) for absolute \(C_1\), including the
factor two for binary flips. Choose \(K_0\) so large that
\(C_1/\sqrt{K_0}<c_*/2\). Both singular-value bounds survive.
The first two changes use only \(k\) columns and the third only \(k\)
rows, so their combined rank is at most \(2k\). Before these changes
the row Gram minus \(hI\) has rank at most \(3d\): its native principal
block has rank at most \(d\), and the new rows and columns cost at most
another \(2d\). A rank-\(2k\) change to a square changes the Gram by
rank at most \(4k\), which proves the stated multiplicity of \(\sqrt h\).

## Counting the failed pairs and the energy

At most \(O(L)\) native labels on either axis meet an edit. Two
unaffected native rows were orthogonal on \(A\). Their wings are
orthogonal unless at least one palette row is shared. Each row has
\(O(h/p)\) native partners sharing its row in any particular palette,
and there are at most four palettes. The transpose argument counts
the column pairs. Counting all pairs meeting edited or added labels
costs \(O(n(L+d))\), so each failure probability is \(O(1/p)\).

This rate is sharp here on the entire layer \(n\equiv4\pmod8\).
On that layer \(w_0\) is odd, since all other palette orders are
multiples of \(M\), while \(t_0\equiv4\pmod8\). For two different
routing labels assigned the same \(t_0\)-palette row, the inner product
of the two corresponding tails is \(4\bmod8\). The first component
is \(\pm t_0\) times an odd integer, and every other component is
divisible by eight. There are \(\Theta(p)\) unordered pairs of such
routing labels because \(t_0\le p/2\) and the multiplicities are
bounded. Each gives \((h/p)^2\) native pairs. Any one native row is
in \(O(h/p)\) of these pairs, so removing the \(O(L)\) edited rows
discards only \(O((h/p)^2)\) of them. The same reasoning applies to
columns. Thus both probabilities are \(\Theta(1/p)\) on this layer.

For the energy, (3) and (4) imply
\[
 \|B^TB-hI_d\|_F+\|CC^T-hI_d\|_F=o(h\sqrt d).
\]
Replacing the inner Grams by \(sI\) makes operator error \(o(h)\)
on all \(d\) coordinates. The principal term \(psQ^TQ\) equals
\(hI\) on the dominant palette, and differs by \(O(h)\) on only
\(O(pM)=o(d)\) other coordinates. Dephasing preserves these estimates.
The old–old block of the row Gram defect before the edits is
\(BB^T-dI_h\); its squared Frobenius norm is \((1+o(1))h^2d\)
by expanding the trace and using \(d=o(h)\). Its mixed block is
\(AC^T+BD^T\), where \(\|AC^T\|_F=h\sqrt d\) and
\(\|BD^T\|_F=O(\sqrt h\,d)=o(h\sqrt d)\).
This block occurs twice. The remaining block \(CC^T+DD^T-nI_d\)
has Frobenius norm \(o(h\sqrt d)\), since \(\|D\|=O(\sqrt d)\).

The three native repair steps together use \(O(N+k+d)\) flips. In
step 3 the total count is at most the original column adjustments on
\(T\) plus \(d/2\) on \(T_1\). Since \(N=h\sqrt{d/p}=o(nd)\), the
native change has Frobenius norm \(o(\sqrt{nd})\). Multiplying by the
sum of the initial and final operator norms shows its effect on the
Gram in Frobenius norm is \(o(n\sqrt d)\). This proves (2); the
column energy is identical by the singular-value formula.

The bounds describe individual squares. The lower bound on the
\(4\bmod 8\) layer keeps this construction above the
[existence threshold](gram_pair_threshold.md) \(1/(n-1)\). Attaining
that threshold at general orders remains open.
