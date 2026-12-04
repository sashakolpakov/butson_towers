# Matching several rows and columns of the exterior

Let \(a<b\) be Hadamard orders with \(b/a\to1\), and set \(n=a+b\)
and \(d=b-a\). Take any order-\(a\) Hadamard matrix \(A\). Let \(B,C\)
each consist of any \(a\) rows of an order-\(b\) Hadamard matrix. The two
larger matrices may differ. Using natural logarithms, set
\[
               k=\left\lfloor\frac{2\log a}{\log\log a}\right\rfloor .
\]
We select \(k\) columns of each panel. Relabel the columns of \(C\) so
that their labels \(I\) are the first \(k\), and do the same in \(B\)
for the labels \(J\). These two label sets refer to different axes. If
the controlled lines are selected after the assignments, their number
can be any \(k=o(\log a)\) on each axis, as shown below.

There is a randomized procedure using just the donors that signs and
permutes the rows of each panel, obtaining \(B',C'\), and produces one
sign matrix \(R\) of side \(b\). Put
\[
 M=C'^{\mathsf T}A^{\mathsf T}B',\qquad
 H=\begin{pmatrix}A&B'\\ C'^{\mathsf T}&-R\end{pmatrix}.
\]
The marked lines obey the following estimate uniformly in the donors,
with convergence in probability.
\[
 \max\!\left\{
  \max_{i\in I}\frac1b\sum_j(M_{ij}/a-R_{ij})^2,\quad
  \max_{j\in J}\frac1b\sum_i(M_{ij}/a-R_{ij})^2
 \right\}\longrightarrow0 .                                    \tag{1}
\]
In particular, every marked line has entrywise absolute sum
\((1-o(1))ab\) in \(M\), and the sign of \(M\) agrees with \(R\) on
all but \(o(b)\) entries of each such line, with probability tending to
one. Under independent switches the expected absolute sum of even one
specified line is \((\sqrt{2/\pi}+o(1))ab\).
[Independent-switch calculation](join_pair_probability.md#the-independent-switch-estimate)

In the sign square \(H\), the \(k\) marked lower rows are **exactly**
mutually orthogonal. The \(k\) marked right-hand columns are also
exactly mutually orthogonal. Their native-to-marked inner products have
mean square \(o(a)\) over the native partners of each marked line.
The near-half decompositions supply such donors at every sufficiently
large multiple of four. A full completion would require the native
inner products to vanish and all remaining line pairs to be orthogonal.
Estimate (1) controls \(o(b)\) squared error per marked line. The
squared correction from the center \(-M/b\) to a compatible sign row
or column is exactly \(nd/b\), of order \(d\).
[Near-half donors](partial_row_join.md) ·
[Exact correction per line](sign_window_join.md#a-necessary-absolute-sum-on-every-row-and-column)

## Choosing the marked words

Write \(E,D\) for the \(d\) omitted rows of the larger sources used
for \(C,B\), respectively. The columns \(c_i\) of \(C\) have squared
norm \(a\), and \(CC^{\mathsf T}=bI_a\). Thus
\(\sum_{i\ne j}(c_i^{\mathsf T}c_j)^2=ab(b-a)\).
For a uniform subset \(I\) of \(k\) columns, it follows that
\[
 \mathbb E\big\|C_I^{\mathsf T}C_I/a-I_k\big\|_F^2
        =\frac{k(k-1)d}{a(b-1)} .
\]
Choose a subset at or below this bound and choose \(J\) the same way
in \(B\). These are finite donor calculations. Random draws with a
cutoff at twice the bound also work and have expected cost at most two
draws per panel. In particular both normalized marked Grams differ
from \(I_k\) by \(O(k/\sqrt a)\) in operator norm.

Construct a sign template \(R_0\) of side \(b\). Fill its upper left
\(a\)-square by any order-\(a\) Hadamard matrix, for example \(A\).
At the right end of its marked row \(i\), put the \(d\) signs of
column \(i\) of \(E\). At the bottom of its marked column \(j\), put
column \(j\) of \(D\). Fill unprescribed signs arbitrarily. Every intersection of a marked row with a marked column already lies
inside the chosen upper left square. Let \(Y\) have
as its columns the transposed marked rows of \(R_0\), and let \(V\)
have the marked columns of \(R_0\). Then
\[
      C_I^{\mathsf T}C_I+Y^{\mathsf T}Y=nI_k,\qquad
      B_J^{\mathsf T}B_J+V^{\mathsf T}V=nI_k.                 \tag{2}
\]
For example, \(Y^{\mathsf T}Y=aI_k+E_I^{\mathsf T}E_I\) and the full
larger source has orthogonal columns. Consequently
\(Y^{\mathsf T}Y/b\) and \(V^{\mathsf T}V/b\) also differ from
\(I_k\) by \(O(k/\sqrt a)\) in operator norm.

Let \(D_z\) denote the diagonal matrix with diagonal \(z\). Draw
independent uniform sign vectors \(u,v\) of length \(a\) and set
\(B_0=D_uB,\ C_0=D_vC\). Draw independent sign vectors \(r,t\) of
length \(b\), fixing \(r_i=1\) on \(I\) and \(t_j=1\) on \(J\),
and choosing all other signs uniformly. Put \(R=D_rR_0D_t\). Its
marked rows, transposed, are the columns of \(D_tY\), and its marked
columns are those of \(D_rV\). The Gram identities (2) are unchanged.

## Two assignments that preserve each other's marked entries

Partition the \(a\) row positions by their patterns in \((B_0)_J\).
Within each class, match the rows of the two arrays
\[
                  A(C_0)_I/\sqrt a,\qquad B_0D_tY/\sqrt b       \tag{3}
\]
to minimize total squared Euclidean distance in \(\mathbb R^k\).
Call the resulting permutation of the second array \(P\), so
\(P(B_0)_J=(B_0)_J\). Separately partition the positions by their
patterns in \((C_0)_I\), and make the same assignment for
\[
            A^{\mathsf T}(B_0)_J/\sqrt a,\qquad C_0D_rV/\sqrt b . \tag{4}
\]
Its permutation \(Q\) of the second array satisfies
\(Q(C_0)_I=(C_0)_I\). Take \(B'=PB_0\), \(C'=QC_0\).
Thus each assignment preserves the marked inputs of the other, and
the two chosen assignments can be used in the same square. The
minimum coupling cost for two equally weighted finite point sets is
attained by a permutation. The coupling matrix is a scaled doubly
stochastic matrix, and the cost is linear in its entries.

We show below that the minimum cost in (3), summed over all classes
and divided by \(a\), tends to zero in probability. The same holds for
(4). For any column \(i\) of (3), call the matched vectors \(x_i,y_i\)
in their displayed normalizations. Then \(\|x_i\|^2=a\) exactly and
\(\max_i\|x_i-y_i\|^2/a=o(1)\) in probability. Consequently
\[
   \frac{\langle M_{i,*},R_{i,*}\rangle}{ab}
        =\sqrt{a/b}\,\frac{\langle x_i,y_i\rangle}{a}
        =1-o(1)
\]
uniformly in \(i\). Since \(B'B'^{\mathsf T}=bI\) and
\(AA^{\mathsf T}=aI\), each row of \(M\) has squared norm \(a^2b\).
Expanding the square proves (1) on rows. Apply (4) for columns.
The unscaled vector of native-to-marked inner products is
\(\sqrt a\,x_i-\sqrt b\,y_i\), whose squared norm is \(o(a^2)\).
Identities (2) and the Gram invariance of the panel operations give
the asserted exact pairwise orthogonality. With probability tending to
one, each marked head and suffix is at Hamming distance
\((1/2+o(1))\) times its length from every signed row or column of its
corresponding native basis. For the heads their independent common
mask remains in place at every marked column after the permutations.
For the suffixes at most \(k\) mask coordinates were fixed. A
sign-sum tail bound and a union bound over the marked and native
labels give the claim.

## Empirical matching in growing dimension

Here is the uniform estimate used in the assignments. Let \(L\) be
any set of \(m\) orthogonal sign rows of length \(h\), where
\(h=a\) or \(b\). Let \(W\) be an \(h\)-by-\(k\) sign array with
\(G=W^{\mathsf T}W/h\) satisfying \(\|G-I_k\|_{\rm op}=O(k/\sqrt a)\).
For a uniform vector of independent signs \(\xi\), let \(\mu\) be
the empirical probability measure of the rows of \(LD_\xi W/\sqrt h\).
If
\[
 m\ge a/4^k,
\]
then \(\mathbb E W_2^2(\mu,\gamma_k)=o(1)\), where \(\gamma_k\) is
standard Gaussian measure in \(\mathbb R^k\). Here \(W_2^2\) is the
minimum expected squared Euclidean distance over couplings, using the
sum over all \(k\) coordinates. The bound is uniform in \(L,W,m\).

For \(z\in\mathbb R^k\), put \(w=Wz\) and \(q=\|w\|^2/h\le2\|z\|^2\).
Then \(\max_j w_j^2\le k\|z\|^2\) and
\(\sum_j w_j^4/h^2\le 2k\|z\|^4/h\).
The characteristic function at \(z\) for one row is
\(\prod_j\cos(w_j/\sqrt h)\). Its difference from \(e^{-q/2}\)
has magnitude \(O(k\|z\|^4/h)\). Indeed,
\(|\cos t-e^{-t^2/2}|\le C t^4\) for all real \(t\), and both factors
have magnitude at most one. For the difference of two row vectors
\(l,l'\), the same estimate applies with the coefficients multiplied
by \(L_{lj}-L_{l'j}\). Its Gaussian characteristic function is
\(e^{-q+K_{ll'}}\), where
\[
              K_{ll'}=h^{-1}\sum_j L_{lj}L_{l'j}w_j^2 .
\]
For each \(l\), orthogonality gives
\(\sum_{l'}K_{ll'}^2\le\sum_j w_j^4/h\le2k\|z\|^4\).
The signed first moment is smaller than the mean absolute value. In fact
\[
 0\le \frac1{m^2}\sum_{l,l'} K_{ll'}
 =\frac{1}{hm^2}\sum_j w_j^2\left(\sum_l L_{lj}\right)^2
 \le\frac{k\|z\|^2}{m},
\]
since the squared norm of the sum of the \(m\) rows is \(hm\).
Both \(q\) and \(q-K_{ll'}\) are nonnegative. Taylor's formula gives
\(e^{-q+K_{ll'}}=e^{-q}(1+K_{ll'})+O(K_{ll'}^2)\) since the
exponential is at most one throughout the Taylor interval. Expand the
second moment of the difference between the empirical characteristic
function \(\widehat\mu(z)\) and \(e^{-q/2}\). The pair terms use this
Taylor estimate and the preceding bound on \(\sum_{l'}K_{ll'}^2\).
The single-row terms use the cosine estimate. Finally
\(|e^{-q/2}-e^{-\|z\|^2/2}|\le|q-\|z\|^2|/2\). As \(m\le h\),
this proves
\[
 \mathbb E\left|\widehat\mu(z)-e^{-\|z\|^2/2}\right|^2
 \le C\left[\frac{k}{m}\|z\|^2+
      \left(\frac{k}{m}+\|G-I_k\|_{\rm op}^2\right)\|z\|^4\right].   \tag{5}
\]

Convolve both measures with a centered Gaussian of covariance
\(\delta^2 I_k\), where \(\delta=1/(\sqrt k\log\log k)\). Undoing
either convolution costs at most \(k\delta^2=o(1)\) in squared
transport distance. Write \(f,g\) for the convolved densities and
let \(K\) be the Euclidean ball of radius \(10\sqrt k\). Its volume
is at most \(C^k\), for example by integrating the standard Gaussian
density over the ball. The squared Fourier multiplier is
\(e^{-\delta^2\|z\|^2}\). Its integrals against \(\|z\|^2\) and
\(\|z\|^4\), divided by its integral, are \(O(k/\delta^2)\) and
\(O(k^2/\delta^4)\), respectively. By Cauchy–Schwarz on \(K\),
Plancherel's identity, and (5),
\[
 \mathbb E\int_K |f-g|
 \le (C/\delta)^{k/2}
 O\!\left[\sqrt{k/m}\,\frac{\sqrt k}{\delta}
  +\bigl(\sqrt{k/m}+\|G-I_k\|_{\rm op}\bigr)\frac{k}{\delta^2}\right].
\]
Using \(m\ge a/4^k\), the logarithm of the right side is at most
\[
 -\tfrac12\log a+\tfrac k4\log k+
         \tfrac k2\log\log\log k+O(k)
       =-(1/4+o(1))k\log\log\log a .
\]
Indeed \(\log k=\log\log a-\log\log\log a+O(1)\).

In any fixed unit direction, a sampled convolved row is subgaussian
with variance proxy at most \(\|G\|_{\rm op}+\delta^2\le3\). The same
bound holds for \(g\). A Euclidean half-net on the unit sphere with
at most \(5^k\) points bounds the probability of leaving \(K\) by
\(2\cdot5^k e^{-25k/6}\), averaging also over the signs for \(f\).
The fourth moment of the Euclidean norm is \(O(k^2)\) by coordinate
fourth moments and Cauchy–Schwarz. Thus the expected second moment
outside \(K\) is \(o(1)\). Couple the common density \(\min(f,g)\)
on \(K\) identically and couple the remainders arbitrarily. Their expected squared cost is
at most twice their total second moments, bounded by
\(200k \int_K |f-g|\) plus twice the second moments outside.
Its expectation tends to zero. The triangle
inequality for \(W_2\) finishes the estimate. Fixing up to \(k\)
coordinates of \(\xi\) at \(+1\) also preserves it. Coupling the
two masks on the remaining coordinates changes each row vector by
Euclidean norm at most \(2k^{3/2}/\sqrt h=o(1)\).

For (3), condition on \(u\), hence on all of its classes. Both sign
arrays in a large class meet the empirical estimate, the first with
mask \(v\) and the second with mask \(t\). Their expected squared
matching cost per point is \(o(1)\) by the triangle inequality through
\(\gamma_k\). Classes below the size cutoff have total relative
weight at most \(2^{-k}\). On each such class
the identity assignment costs \(O(k)\) per point in expectation,
by the single-coordinate second moments and the bound for the fixed
mask entries. This proves expected cost \(o(1)\) for (3) after
normalizing by \(a\). For (4) condition instead on \(v\) and use the
independent masks \(u,r\). Markov's inequality puts both normalized
costs below a quantity tending to zero on the same draw.

## Selecting the controlled lines after the matching

For any growing \(s=o(\log a)\), start with \(h=2s\) marked lines on
each axis. Repeat the argument with dimension \(h\), retaining classes
of size at least \(a/4^h\) and taking
\(\delta=\exp(-\sqrt{(\log a)/h})\). The smoothed density bound on the
ball is now \(a^{-1/2+o(1)}\) because
\(h\log(C/\delta)=O(h+\sqrt{h\log a})=o(\log a)\). The tail on the ball
complement is still exponentially small in \(h\). Undoing the smoothing
costs at most \(h\delta^2=o(h)\), and the small classes cost
\(O(h2^{-h})\). Thus each assignment has total squared cost divided by
\(a\) equal to \(o(h)\) in probability. Retain the \(s\) marks of lowest
individual cost on each axis. Their largest cost divided by \(a\) is at
most twice the normalized sum divided by \(h\), which tends to zero.
The proof of (1) applies to these marks, and (2) already held for all
\(h\). Bounded choices of \(s\) follow by taking subsets of the first
construction.

The leading constant two is sharp for the first Gaussian approximation in
total squared distance. For any set of \(a\) points, the probability
that a standard \(k\)-dimensional Gaussian lies within distance \(t\)
of one of them is at most \(a(et^2/k)^{k/2}\), by the volume of a ball
and the maximum Gaussian density. Taking
\(t^2=(k/e)(2a)^{-2/k}\) gives squared transport cost at least
\(t^2/2\) for any measure supported on those points. This diverges at
\(k=\lfloor c\log a/\log\log a\rfloor\) for each fixed \(c>2\).
The bound concerns transport through a Gaussian measure. Other ways of
matching the two finite arrays might control more marked lines.

## How often do the matched inner products actually vanish?

For this sampling law, with probability tending to one, **every** native
row is perpendicular to at most four of the marked rows. The same holds
for the native and marked columns. These bounds apply even if one chooses
the best permutation after observing the scores, as long as the two
assignments preserve each other's marked inputs as in (3) and (4).
In particular the fraction of nonzero native-to-marked inner products
tends to one, while their mean square divided by \(n\) tends to zero.

Here is the local probability estimate. Fix \(s\) marked rows, with
\(s\) independent of \(n\), and let \(Y_s\) be their \(b\)-by-\(s\)
suffix array before masking. Its Gram is bounded below by \(aI_s\)
by the construction of \(Y\). Remove the \(k=O(\log a)\) fixed
coordinates of the mask. The Gram decreases in
operator norm by at most \(sk\). Fix a possible native row position
and one possible donor row to assign there. Conditional on the other
mask banks, the variable part of the \(s\) suffix scores is a sum of
independent signs times vectors in \(\{-1,1\}^s\). Multiplying the
vectors by donor row entries preserves their outer products.

For large \(n\), the sum of those outer products is at least
\(bI_s/2\). Discard every sign pattern represented fewer than
\(b/(4s2^s)\) times. This discards operator norm at most \(b/4\),
so the remaining patterns span \(\mathbb R^s\). Select \(s\)
independent ones. Conditional on contributions from all other patterns,
a specified vector of integer scores determines the coefficient of each
selected pattern. These coefficients are independent sums of
\(\Omega_s(b)\) fair signs. The largest binomial point mass bounds
the probability of the specified vector by \(C_s b^{-s/2}\), uniformly
in the head scores and fixed coordinates. With \(s=5\), the union bound
over at most \(a^2\binom{k}{5}\) choices of two positions and five
marked rows costs \(O(n^{-1/2}k^5)=o(1)\). The other assignment has
the same bound by transposition.

There is a quantitative version for approximate orthogonality. For
every fixed \(0<\epsilon<1/2\), with probability tending to one, each
native row has at most \(O_\epsilon(1)\) marked partners whose inner
product has magnitude at most \(n^{1/2-\epsilon}\). For fixed
\(s>2/\epsilon\), a box of this radius contains
\(O_s((1+n^{1/2-\epsilon})^s)\) possible integer vectors. The preceding
union bound is now \(O_s(n^{2-s\epsilon}k^s)=o(1)\). This also holds
on the column axis and for subsets selected later from the original
marks. Improving the matched mean square to a polynomial saving,
or obtaining many exact zeros, requires changing the law that
generates the score vectors.
