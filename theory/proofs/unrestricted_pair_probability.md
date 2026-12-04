# The one-pair probability for an unrestricted determinant-weighted law

Fix any multiple of four \(n\). On all real \(n\)-by-\(n\) sign arrays
give \(X\) weight \(\cosh(\eta\det X/2^{n-2})\), with
\(\eta=2\log n\). This is a probability law after normalization. It
is defined from the entries alone and is invariant under row and
column permutations, individual sign changes, and transpose. Thus its
random-axis, random-pair failure probability \(p_n\) is the chance
that the last row has nonzero ordinary inner product with a uniform
one of the other rows.

Let \(R\) be the first \(n-1\) rows and \(c_j\) its signed last-row
cofactor divided by \(2^{n-2}\). Each \(c_j\) is an integer: subtract
the first row of the minor from all other rows and factor out their
twos. Laplace expansion gives \(Rc=0\) and
\(\det[R;y]/2^{n-2}=\sum_j c_j y_j\). Summing the full weight over
\(y\) therefore gives the following exact parent law, relative to
uniform independent entries in the rectangular matrix:
\[
            d\nu(R)=\frac{\prod_j\cosh(\eta c_j)}
                              {\mathbb E_{\rm unif}\prod_j\cosh(\eta c_j)}
                         \,d\Pr_{\rm unif}(R).
\]
Conditional on \(R\), sample a fair common sign and multiply it by a
vector of independent signs with means \(\tanh(\eta c_j)\).
This gives the full last-row law, by expanding the hyperbolic cosine
into its two exponentials. The common sign has no effect on balance.
In particular for a selected old row \(r\), the exact conditional
probability of balance is
\[
 \frac{[z^{n/2}]\prod_{j=1}^n(1+z\exp(2\eta c_j r_j))}
      {\prod_{j=1}^n(1+\exp(2\eta c_j r_j))}.
\]

## A uniform bound on the error of the last-row rounding

Given \(R\), take \(s_j=\operatorname{sgn}(c_j)\) at each nonzero
cofactor, with independent fair signs at the zeros. Couple this vector
to the conditional draw, ignoring its irrelevant common sign.
For each nonzero coordinate the chance of a discrepancy is at most
\(e^{-2\eta |c_j|}\le n^{-4}\). Thus, uniformly over all parents, the
conditional last-row failure differs from the rounded one by at most
\(n^{-3}\). Define
\[
   B(R)=\mathbb E_s\#\{i\le n-1:(Rs)_i\ne0\}.
\]
Then the actual full-sampler probability satisfies
\[
             \left|(n-1)p_n-\mathbb E_\nu B(R)\right|
                      \le(n-1)n^{-3}.                             \tag{1}
\]
The parent statistic uses no determinant of the completed array.
If \(z\) cofactors vanish and \(b_i=\sum_{c_j\ne0} R_{ij}\operatorname{sgn}(c_j)\),
the chance that row \(i\) is balanced after rounding is
\(2^{-z}\binom z{(z-b_i)/2}\), with value zero for a nonintegral
or out-of-range index. This handles zero cofactors in a full-rank
parent as well.

The contribution of parents of rank below \(n-1\) in (1) is negligible
uniformly as \(n\) increases. There every cofactor vanishes and the
parent weight is one. Conversely
\[
 \mathbb E_{\rm unif}\prod_j\cosh(\eta c_j)
 \ge 1+\frac{\eta^2}{2}\mathbb E_{\rm unif}\sum_j c_j^2
 =1+\frac{\eta^2 n!}{2\,4^{n-2}} .
\]
The square determinant expectation of a uniform sign minor of size
\(n-1\) is \((n-1)!\): in its double permutation expansion only equal
permutations survive. Since \(B(R)\le n-1\), the rank-deficient
contribution is \(o(n^{-K})\) for every fixed \(K\).

A sufficient analytic estimate on the full-rank parents follows from
their real null vector. Put
\[
                d(c)=n-\frac{\|c\|_1^2}{\|c\|_2^2}.
\]
For every rounded vector \(s\), this is its squared Euclidean distance
to the line through \(c\), even with zero cofactors. Since \(Rc=0\)
and every nonzero entry of \(Rs\) is an even integer,
\[
                    B(R)\le\tfrac14\|R\|_{\rm op}^2\,d(c).
\]
In particular a uniform upper bound strictly below four on the
\(\nu\)-mean of this last product on full-rank parents (with a fixed
positive margin) would imply \(p_n<1/(n-1)\) for all sufficiently
large orders in the range of that bound. Directly estimating
\(\mathbb E_\nu B(R)\) in (1) can be weaker. Neither estimate for
full-rank parents is proved here. The universal bound on conditional
rounding error addresses only the final row draw. It does not justify
an assumption of independence between the previously sampled rows.
[Implication of the one-pair estimate](gram_pair_threshold.md)

## One bias suffices at every order that admits a solution

There is a uniform converse for this law. At every sufficiently large
order admitting an ordinary Hadamard matrix, its one-pair failure
probability is \(o(1/n)\), uniformly over those orders. At any order
without a Hadamard matrix, it is at least \(1/(n-1)\).

For the first assertion put \(D_n=n^{n/2}\). At any failed square two
rows have a nonzero even inner product, of magnitude at least two.
Place these rows first in Gram–Schmidt. The other orthogonalized
lengths are at most \(\sqrt n\), giving
\[
                  |\det X|\le D_n\sqrt{1-4/n^2}
                             \le D_n(1-2/n^2).
\]
A Hadamard matrix contributes at least
\(\tfrac12\exp(\eta D_n/2^{n-2})\) to the normalizing sum, if one
exists. The total number of arrays is \(2^{n^2}\), so
\[
 p_n\le \Pr(XX^T\ne nI)
 \le 2^{n^2+1}\exp\!\left(-\frac{2\eta D_n}{2^{n-2} n^2}\right).
\]
The right side is \(o(n^{-K})\) for every fixed \(K\). For the second
assertion apply the pair-count bound to every sampled array. Consequently
this law achieves the requested threshold at all sufficiently large
orders precisely when those orders admit Hadamard matrices. The
conditional bound proves that one and the same weighting amplifies
success uniformly. An estimate of the rectangular expectation in (1)
independent of existence is still required to prove new existence
by this argument. The law is defined by its finite weights;
the conditional last-row draw alone does not give an efficient sampler
for the initial rectangular matrix.

## How much weight must a row with zero failures gain?

Mark a row. Let \(K\) count its nonorthogonal partners and let \(U\)
be the uniform law on square sign matrices. Under \(U\), conditional on
the mark's entries, each of the other \(d=n-1\) rows is independently
perpendicular to it with probability \(\rho=2^{-n}\binom n{n/2}\).
Put \(a=\rho^d\) and \(A=\mathbb E_U(K-1)_+=d(1-\rho)-1+a\).
For the actual weight \(w=\cosh(\eta\det X/2^{n-2})\), write
\[
 Z_0=\mathbb E_U[w\mid K=0],\qquad
 Z_{\rm ex}=\mathbb E_U[(K-1)_+w]/A .
\]
The second mean gives a marked row with \(k\ge2\) failures weight
proportional to \(k-1\). By permutation and transpose invariance,
\(d p_n=\mathbb E_U[Kw]/\mathbb E_U[w]\). Thus
\(1-K=\mathbf1_{K=0}-(K-1)_+\) gives the exact equivalence
\[
 p_n<1/d \quad\Longleftrightarrow\quad
 \log Z_0-\log Z_{\rm ex}>\log(A/a)
  =\tfrac12 n\log n+\tfrac n2\log(\pi/2)+O(\log n).             \tag{2}
\]
Rows with one failed partner cancel, however much weight they carry.
The last estimate follows from the central binomial coefficient
asymptotic. [Stirling's formula](https://dlmf.nist.gov/5.11#E3)

### A uniform lower bound on the first mean

Put \(D=n^{n/2}\), \(W=(\det X/D)^2\), and \(T=\eta D/2^{n-2}\).
At every even order,
\[
 Z_0\ \ge\ \mathbb E_U\cosh\big(T W^{\gamma/2}\big),\qquad
 \gamma=1+\frac4{2-\log3}.                                      \tag{3}
\]
Choose the marked row \(j\) uniformly and multiply columns by its
signs to make it all ones. In each other row \(r_i\), of mean \(m_i\),
flip a uniform subset of \(n|m_i|/2\) majority signs, independently
between rows. Leave balanced rows unchanged. The resulting row has
sum zero and mean vector \((r_i-m_i\mathbf1)/(1+|m_i|)\), by the
probability that a given majority entry flips. Starting from \(U\),
the new rows are independent and uniform on the balanced slice by
permutation symmetry. The output determinant magnitude therefore
has exactly its law conditional on \(K=0\).

For a fixed input and mark, multilinearity and subtraction of
multiples of the marked row show that the absolute value of the
conditional mean determinant is
\[
       |\det X|\prod_{i\ne j}(1+|m_i|)^{-1}
       \ \ge\ |\det X|e^{-S_j},\qquad S_j=\sum_{i\ne j}|m_i|.
\]
Let \(u=\|XX^{\mathsf T}-nI\|_F/n\). The mean of \(S_j\) over the
mark is at most \(\min(u,u^2/2)\). Cauchy–Schwarz gives the first
bound. The second uses \(|g|\le g^2/2\) for each even off-diagonal
inner product \(g\).

For nonsingular \(X\) write \(1+x_i\) for the eigenvalues of
\(XX^{\mathsf T}/n\). Then \(\sum x_i=0\) and \(\sum x_i^2=u^2\).
For \(\phi(x)=x-\log(1+x)\), the ratio
\(\phi(x)/x^2=\int_0^1 t/(1+tx)\,dt\) decreases on \(x>-1\),
with its continuous value at zero. Since \(x_i\le u\),
\(-\log W=\sum\phi(x_i)\ge\phi(u)\), also when \(u=0\).
For \(0<u\le2\), \(u^2/[2\phi(u)]\) increases. For \(u\ge2\),
\(u/\phi(u)\) decreases by convexity and \(\phi(0)=0\). Thus
\(\min(u,u^2/2)\le 2(-\log W)/(2-\log3)\).
Apply Jensen's inequality first to the determinant inside the
hyperbolic cosine, then over the mark to the convex decreasing
function \(s\mapsto\cosh(T\sqrt W e^{-s})\). This proves (3).
For a singular input the right-hand integrand is one. The same
rounding ensures that every input admits an output \(Y\) with one
row perpendicular to all the others and \(W(Y)\ge W(X)^\gamma\).

### An upper bound on the competing mean

For \(4\mid n\) define
\[
 b_n=\max\left\{(1-4/n^2)^{n-1},
                  \exp\!\left(-\frac8{n+4\sqrt n}\right)\right\}.
\]
Every failed matrix satisfies \(W\le b_n\), so
\(Z_{\rm ex}\le\cosh(T\sqrt{b_n})\). In particular
\(b_n=1-4/n+O(n^{-2})\).

To see this, partition the rows by the product of their entries.
Two rows in opposite classes differ in an odd number of coordinates;
their inner product has magnitude at least two. If both classes
occur, take a spanning tree of the complete bipartite graph between
them and put each parent before its children. Each of the \(n-1\)
children loses at least \(4/n^2\) from its squared normalized length
in Gram–Schmidt. This gives the first bound. The same argument
applies to mixed column classes.

Otherwise every off-diagonal inner product on both axes is divisible
by four. By the [pair-count inequality](gram_pair_threshold.md),
at least one axis has at least \(n/2\) failed pairs. The squared
Frobenius defects are equal on the two axes, hence \(u^2\ge16/n\).
The integral for \(\phi\) above gives
\(-\log W\ge\phi(u)\ge u^2/[2(1+u)]\), which proves the second
bound. The singular case satisfies both determinant bounds directly.

### What the quadratic term detects

The exact second-moment advantage for the zero-failure event is
\[
 \frac{\mathbb E_U[(\det X)^2\mid K=0]}{\mathbb E_U[(\det X)^2]}
    =\left(\frac n{n-1}\right)^{n-1}\longrightarrow e.          \tag{4}
\]
After the mark is made all ones, a uniform balanced row has
second-moment matrix \((n/d)(I-J/n)\). For \(d\) independent rows
in \(d\) dimensions with common second-moment matrix \(M\), the mean
squared determinant is \(d!\det M\) by the double permutation
expansion. The mark has squared length \(n\), giving \(n d!(n/d)^d\)
for the numerator. The denominator is \(n!\).

More generally, under weight \((\det X)^2\), the chance that any
specified \(h\) partners are all perpendicular to the mark is
\((\rho n/d)^h\). Conditional on these \(h\) balances under \(U\),
the second moment on the perpendicular space is \((n/d)I\) for the
specified rows and \(I\) for the others. Scaling those \(h\) factors
in the squared-determinant expansion gives the formula. Thus the
balance indicators of a marked row are independent at quadratic
weight. Equations (3) and (4) give a lower bound and an exact Taylor
coefficient for the favorable side of (2). The upper bound using
\(b_n\) gives a loss of order \(1/n\) in the normalized squared
determinant for the competing side. To deduce (2) from these bounds
one would need the right side of (3) to exceed
\((A/a)\cosh(T\sqrt{b_n})\). That comparison, and (2) itself
at all sufficiently large admissible orders, remain open.

## Exact contribution from the largest failing determinants

For \(4\mid n\), \(n\ge64\), set \(F_* = 16(n-2)\). The
[repair theorem](signed_gram_threshold.md#the-gap-above-a-one-entry-error)
identifies every \(X\) with \(0<F<F_*\) as a one-entry change to a
unique Hadamard matrix. Here \(F=\|XX^{\mathsf T}-nI\|_F^2\). Write
\(\mathcal H=\{F=0\}\) and \(\mathcal N=\{0<F<F_*\}\). For the
determinant law \(\mu\), without an assumption that \(\mathcal H\)
is nonempty, this gives
\[
 \mathbb E_\mu[(K-1)_+\mathbf1_{\mathcal N}]
  = n(n-2)\frac{\cosh(T(1-2/n))}{\cosh T}\,\mu(\mathcal H).
                                                               \tag{5}
\]
Indeed each Hadamard matrix has \(n^2\) single-entry changes. None
are shared by different Hadamard matrices. In a single change the
determinant magnitude drops from \(D\) to \(D(1-2/n)\) by the
cofactor formula \(H^{-1}=H^{\mathsf T}/n\). For a fixed marked
row, the \(n\) changes in that row have \(K=n-1\) and the other changes
have \(K=1\). Each Hadamard matrix itself has \(K=0\).
Thus the part of the excess in (5) uses at most
\(2n(n-2)e^{-2T/n}\) times this contribution to the favorable side
of the marked-row comparison.

All remaining failures satisfy
\[
 W\le c_n=\exp\!\left(-\frac{8(n-2)}{n(n+4\sqrt{n-2})}\right)
         =1-\frac8n+O(n^{-3/2}).
\]
This follows from \(F\ge F_*\) and the earlier spectral inequality
\(-\log W\ge F/[2n(n+\sqrt F)]\). Also
\(2(1-2/n)^2>1+4\sqrt{n-2}/n\) for \(n\ge64\), so
\(-\log c_n>4/(n-2)\ge-2\log(1-2/n)\). Hence every such failure
has strictly smaller determinant magnitude than \(D(1-2/n)\).

One can bound how many of the remaining failures approach this
ceiling under the uniform law. Fix \(C>8\). On \(W\ge e^{-C/n}\)
the spectral inequality gives \(F=O_C(n)\). Thus the nonorthogonal
row pairs form a graph with \(O_C(n)\) edges. For one prescribed
allowed graph with \(m\) edges, expose the rows in order and retain
only independent prefixes, as \(W>0\) requires. If \(d_i\) earlier
neighbors of row \(i\) are allowed, it must lie in a subspace of
codimension \(i-1-d_i\). A real subspace of dimension \(s\)
contains at most \(2^s\) sign vectors by projection onto \(s\)
independent coordinates. Multiplying the conditional probabilities
gives \(2^{-\binom n2+m}\). There are \(\exp(O_C(n\log n))\)
possible graphs. Consequently, for the same \(A\) as in (2),
\[
 \frac{\mathbb E_U[(K-1)_+ w\,\mathbf1_{F\ge F_*}]}{A}
 \le \cosh(T\sqrt{c_n})\,
       \exp\!\left(-\tfrac12(\log2)n^2+O_C(n\log n)\right).
\]
Below \(W=e^{-C/n}\) the integrand weight is at most
\(\cosh(T e^{-C/(2n)})\), which is absorbed in the right-hand side
since \(T/n\gg n^2\). The factor \((K-1)_+/A\) is bounded uniformly.
Equation (5) bounds one part of the excess relative to the actual
favorable mass. For \(F\ge F_*\) the last inequality is an absolute
upper bound. Proving that the available favorable mass also covers
this remaining contribution is open.
