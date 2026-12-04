# Pair counts from a Hadamard corner with prescribed weights

Let \(n=sk+d\), where \(s=2u\ge2\), \(1\le k\le d\), and real Hadamard
matrices \(T,H\) exist at orders \(k,d\), respectively. Write \(e(K)\) for
the number of nonzero unordered off-diagonal entries of a symmetric
matrix \(K\). For any two integer vectors \(w,v\) of length \(d\) satisfying
\[
 0\le w_i,v_i\le u,\qquad \sum_i w_i=\sum_i v_i=uk,
\]
there is a sign matrix \(X\) of order \(n\) for which the last \(d\)
rows have exactly \(e(H\operatorname{diag}(v)H^T)\) failed pairs,
and the last \(d\) columns have exactly \(e(H^T\operatorname{diag}(w)H)\).
On each axis at most \(sk+2k\binom{s}{2}\) other unordered pairs fail.
A pair fails when its ordinary real inner product is nonzero.

At every sufficiently large multiple of four the parameters can be
chosen with \(d\sim k\asymp n^\alpha\) for any fixed \(30/43<\alpha<1\).
The count outside either corner is then \(O(n^{2-\alpha})=o(n^{4/3})\).
An improvement on the [all-order pair bound](sparse_gram_blocks.md)
therefore follows if the two weighted conjugates can each be made to
have \(o(n^{4/3})\) off-diagonal pairs at these scales. The choice of
weights that would give this improvement at every order is open.
For the type-I Paley corner used below, every nonconstant choice has
at least order \(d^{3/2}\) off-diagonal entries. Thus for such weights
the proposed improvement requires \(\alpha<8/9\). Also the cross
pairs alone contribute \(2sk\) to the sum of the two failure counts.
At these scales \(2sk/n\to2\), so even a diagonal weighted corner
would leave this square above the strict pair threshold.
[Support bound for Paley corners](paley_weighted_support.md)

## Choosing the row labels

To realize \(w\), assign label \(i\) to \(w_i\) consecutive positions
in a list of length \(uk\), using one consecutive run for each label.
Deal the positions cyclically to \(u\) lists. Each receives \(k\)
positions and no label occurs twice in one list, since a run has
length at most \(u\). Thus the resulting \(k\)-subsets
\(S_1,\dots,S_u\) have precisely the required frequencies. Use the
same procedure independently for \(v\), giving sets \(S'_1,\dots,S'_u\).

Let \(B,C\) be \(sk\)-by-\(d\) matrices, each written in \(s\) groups
of \(k\) rows. For groups \(2j-1,2j\) use the same ordered rows
\(H[S_j,:]\) in \(B\), and the same ordered rows \(H^T[S'_j,:]\)
in \(C\). Set \(a_{2j-1}=1,\ a_{2j}=-1\) and form
\[
 M=aa^T\otimes T,\qquad
 X=\begin{pmatrix}M&B\\ C^T&H\end{pmatrix}.
\]
In particular, the corner itself is a Hadamard matrix. Its row list
and column list can be used independently even when \(H\) is asymmetric.

## Computing the two Gram matrices

Consecutive groups cancel in \(MC\) and \(M^TB\). Also
\(MM^T=M^TM=sk\,aa^T\otimes I_k\). Block multiplication now gives
\[
 XX^T=
 \begin{pmatrix}
 sk\,aa^T\otimes I_k+BB^T&BH^T\\
 HB^T&dI_d+2H\operatorname{diag}(v)H^T
 \end{pmatrix},
 \qquad
 X^TX=
 \begin{pmatrix}
 sk\,aa^T\otimes I_k+CC^T&CH\\
 H^TC^T&dI_d+2H^T\operatorname{diag}(w)H
 \end{pmatrix}.
\]
Every one of the \(sk\) rows of \(BH^T\) and \(CH\) has exactly one
nonzero entry, of value \(d\). This counts precisely \(sk\) failed
pairs between the two parts on each axis. Within each upper group
there are none. Between two different upper groups the first summand
has \(k\) entries on the matching inner indices, and the second has
at most \(k\) entries on the matching Hadamard labels. This proves
the stated bound. A sharper upper bound for the upper row pairs is
\[
 k\binom{s}{2}+\sum_i\binom{2w_i}{2}.
\]
Here label \(i\) occurs once in each of \(2w_i\) different groups.
The column version uses \(v_i\). Both bounds allow overlap or
cancellation of the two contributions.

The choice \(aa^T\) gives \(\operatorname{rank}M=k\) and
\(\operatorname{rank}X\le k+2d\), since adding the \(d\) final rows
and columns increases rank by at most \(2d\). There is a higher-rank
choice whenever an order-\(u\) Hadamard matrix \(W\) is available,
as it is for the dyadic \(s\) used below. Set
\[
 D_2=\begin{pmatrix}1&-1\\-1&1\end{pmatrix},\qquad
 M=(W\otimes D_2)\otimes T .
\]
The two rows and the two columns in each pair still have opposite
signs, so \(MC=M^TB=0\). Here both Grams of \(M\) equal
\(sk\,I_u\otimes D_2\otimes I_k\), and \(\operatorname{rank}M=uk\).
Only the \(uk\) pairs with matching inner indices in the same outer
pair contribute off-diagonal entries from this term. The upper row
bound therefore improves to \(uk+\sum_i\binom{2w_i}{2}\), with \(v_i\)
in the column bound. The cross counts and both weighted corner
matrices stay as computed above. The full square has rank between
\(uk\) and \(uk+2d\). At the scales below this is \(n/2+O(d)\).

## What the weights imply about connected components

Let \(K=H^T\operatorname{diag}(w)H\), and join two different coordinate
labels when \(K_{ij}\ne0\). For each distinct integer value \(t\) of
the weights let \(m_t=\#\{i:w_i=t\}\), and put \(g=\gcd_t m_t\).
Each connected component has size divisible by \(d/g\). In particular
there are at most \(g\) components and \(e(K)\ge d-g\).

Indeed the orthogonal projector onto the \(dt\)-eigenspace of \(K\) is
\[
 E_t=d^{-1}H^T\operatorname{diag}(\mathbf 1_{\{w_i=t\}})H .
\]
Each diagonal entry of \(E_t\) is \(m_t/d\). The coordinate projection
onto a component \(U\) commutes with \(K\), hence with every \(E_t\),
since each is a polynomial in \(K\). The restricted projector has
integer rank \(|U|m_t/d\). Thus \(d\) divides \(|U|m_t\) for all
\(t\), and hence divides \(|U|g\). Since \(g\) divides
\(\sum_t m_t=d\), this proves the assertion. Each connected component
on \(|U|\) labels contributes at least \(|U|-1\) edges.
Further, \(g\mid\gcd(d,uk)\), by the prescribed sum. The same argument
holds with \(H\) transposed. A diagonal \(K\) must equal \(ukI_d\)
because its diagonal entries all equal \(uk\). Its eigenvalues then
force all \(w_i=uk/d\). Conversely these constant weights work whenever
\(d\mid uk\). The \(sk\) cross pairs in the full square still fail.

For a first comparison write \(uk=qd+r\), \(0\le r<d\). Give a uniform
\(r\)-subset of labels weight \(q+1\), and the other labels weight
\(q\). These weights are feasible, including \(r=0\). For any fixed
two different columns the list of their entrywise products has
\(d/2\) plus signs and \(d/2\) minus signs when \(d>1\). The
probability their off-diagonal entry in \(K\) vanishes is zero for
odd \(r\) and otherwise equals
\[
 \frac{\binom{d/2}{r/2}^{\,2}}{\binom{d}{r}} .
\]
This is the exact mean fraction of successful corner pairs for that
choice. The component condition also applies to unequal weights.

## Choosing both Hadamard orders

Fix \(30/43<\alpha<1\). Choose \(0<\eta<43\alpha/30-1\) and set
\[
 s=2^{\lfloor(1-\alpha)\log_2 n\rfloor},\quad
 x=\frac{n}{s+1},\quad
 h=n^{1-\alpha+17\alpha/30+\eta}.
\]
Here \(s\asymp n^{1-\alpha}\), \(x\asymp n^\alpha\) and \(h=o(x)\).
Let \(D=2^{\lceil C\log n/\log\log n\rceil}\). With \(C\) sufficiently
large every positive multiple of \(D\) of size at most \(n\) is a
Hadamard order for sufficiently large \(n\). Indeed the Golay
construction needs at most \(O(\log b/\log\log b)\) doublings for an
odd part \(b\), with the bounded odd parts absorbed by increasing \(C\).
[Symmetric Golay construction](symmetric_hadamard_orders.md)

Use the modulus \(Q=sD\) and residue \(n-1\bmod Q\), which is odd
since \(4\mid n\). We have
\[
 \frac{h}{\phi(Q)}=n^{17\alpha/30+\eta-o(1)}
             \ge x^{17/30+\eta/(2\alpha)}
\]
for large \(n\). The short-interval theorem for powers of the prime two
therefore gives von Mangoldt weight \((1+o(1))h/\phi(Q)\) in this
class on \((x,x+h]\). All prime powers of exponent at least two
contribute \(O(\sqrt{x}\log^2 x)\) up to \(x+h\), which is smaller
than the main term. Choose a prime \(p\) in the interval and class.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

Put \(d=p+1\) and \(k=(n-d)/s\). Since \(4\mid Q\) and \(4\mid n\),
\(p\equiv3\bmod4\), so \(d\) is a Paley Hadamard order. The congruence
\(d\equiv n\bmod sD\) makes \(k\) an integer multiple of \(D\).
Also \(d>x\), \(d=x+O(h)\), and \(k=x-(d-x)/s>0\). Thus \(k\le d\),
\(d/k\to1\), and \(d-k=O(h)\), giving the asserted simultaneous
scales. [Paley, *On Orthogonal Matrices*](https://doi.org/10.1002/sapm1933121311)
