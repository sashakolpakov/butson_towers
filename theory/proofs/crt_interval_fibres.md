# Aligning the repeated columns of the exceptional panel

The exceptional rows in the [paired-core construction](crt_pair_transfer.md)
have the same spatial positions, but each secondary type groups these
positions into different sets of repeated columns. We can order the
positions so that all these sets are intervals. This reduces the
number of failed exceptional pairs on both axes. The price is a
cross-Gram condition on the Hadamard matrices used by the secondary
types. We give its exact weights below.

## Interval construction

Let \(M=4L,\ R=n/M\), and suppose the exceptional part has \(e>0\)
copies of \(M\) positions. The regular core has \(r=(n-eM)/2\) base
labels, repeated in pairs. A secondary type \(\alpha\) has a divisor
\(d_\alpha\mid L\), spatial width \(m_\alpha=M/d_\alpha\), and
\(b_\alpha\) copies, with \(r=\sum_\alpha b_\alpha m_\alpha\).
Use any real Hadamard matrix \(H_\alpha\) of order \(m_\alpha\) and
a symmetric \(H_0\) of order \(M\) for the full type \(d_0=1\).
Only populated types need be included.

Index exceptional positions by \(0\le y<M\). In the row for a regular
base label of type \(\alpha\) and position \(x\), use
\[
        U_{(\alpha,x),y}=H_\alpha(x,\lfloor y/d_\alpha\rfloor)
\]
in each exceptional copy. Use this row and its negative on the two
members of the pair. Fill the transpose by symmetry and use \(H_0\)
in each exceptional corner block. As in the paired-core construction,
the regular square consists of four identical copies of a symmetric
order-\(r\) sign square \(A\).

For an exceptional position \(y\), put \(I_\alpha(y)\) equal to the
interval of length \(d_\alpha\) containing \(y\) in the partition
into successive intervals of that length, starting at zero. For
two exceptional rows, the regular columns of type \(\alpha\) give
exactly
\[
               2b_\alpha m_\alpha\,
                         {\bf1}_{y'\in I_\alpha(y)} .
\]
This follows by summing over the complete Hadamard rows, with both
members of each pair. The exceptional columns add \(eM{\bf1}_{y=y'}\).
All intervals containing \(y\) overlap there, so their union is one
interval. The exact number of distinct failed exceptional partners
of this row is \(e|\bigcup_\alpha I_\alpha(y)|-1\), at most
\(e(2\max_\alpha d_\alpha-1)-1\). Averaging over the whole square
gives a contribution at most \(2e^2\max_\alpha d_\alpha/R\).

## The remaining cross Grams

For a pair of types, including the full exceptional type, put
\[
 g=\gcd(d_\alpha,d_\gamma),\qquad
 a=d_\alpha/g,\quad b=d_\gamma/g,\qquad h=M/(gab).
\]
The sides have \(hb\) and \(ha\) spatial positions. Define the
\(b\times a\) integer matrix
\[
 (T_{b,a})_{uv}=
 \big|[ua,(u+1)a)\cap[vb,(v+1)b)\cap\mathbb Z\big|,
 \qquad 0\le u<b,\quad 0\le v<a .
\]
The matrix of interval intersections in the full panel is
\(g(I_h\otimes T_{b,a})\), since in each group of \(gab\) consecutive
positions the two partitions start again at the same boundary.
Thus the contribution of all exceptional columns, up to the signs
of the two physical row labels, is the entry at their spatial
positions of
\[
       eg K_{\alpha\gamma},\qquad
       K_{\alpha\gamma}
       =H_\alpha (I_h\otimes T_{b,a})H_\gamma^{\mathsf T}.       \tag{1}
\]

Let \(w_\alpha=2b_\alpha\), adding \(e\) to \(w_0\) or introducing
the full type with weight \(e\) if needed. Use \(H_0\) for regular
full types as well. For independent physical row draws, the exact
probability of a nonzero contribution from the exceptional columns is
\[
       \frac{1}{n^2}\sum_{\alpha,\gamma}
             w_\alpha w_\gamma\,\operatorname{nnz}(K_{\alpha\gamma}).
                                                                  \tag{2}
\]
The type weights count physical labels per spatial position. For its
mean distinct-partner count, multiply (2) by \(n\) and subtract one.
Each regular row and each exceptional row have zero inner product
on the regular columns, since one is constant and the other changes
sign on every column pair. Thus (1) is their entire inner product.
For two regular base labels \(u,v\), the four physical inner products
have the form \(2(AA^{\mathsf T})_{uv}\pm (U_{\rm all}U_{\rm all}^{\mathsf T})_{uv}\),
where \(U_{\rm all}\) includes all \(e\) exceptional copies. Each
sign occurs twice. For distinct base labels, a nonzero exceptional
contribution forces at least two of the four to fail, whatever \(A\).
Conversely a union bound using (2), the regular core's pair count
and the preceding interval bound covers every failure.

For the two-level secondary widths in the transfer proof, take
\(X=\log(n/4)\) and choose \(R\asymp X^2\). The same residue
allocation has \(\sum w_\alpha=O(R)\), \(e=O(1)\), and
\(\max d_\alpha\le X^{4+o(1)}\). The exceptional pairs then cost
at most \(X^{2+o(1)}\) in mean degree. It would suffice to choose
the Hadamard matrices in (1) simultaneously so that, uniformly,
\[
              \operatorname{nnz}(K_{\alpha\gamma})
                         \le h a b\, X^{o(1)}.                    \tag{3}
\]
Indeed \(hab=M/g\), so the overall mean from (2) would be
at most \(X^{o(1)}(\sum w_\alpha)^2/R=X^{2+o(1)}\). The weighted
sum in (2) is the weaker condition that actually needs bounding.
With the [divisible-order regular core](crt_private_rectangles.md)
either estimate would yield failure probability
\((\log n)^{2+o(1)}/n\) at every large multiple of four. The
interval calculation establishes the exceptional-pair estimate.
Condition (3) and the required weighted version remain open.

## A lower bound for retuning the native projections

In the original bridge the positions are projected by deleting
coordinates, and each secondary copy uses all rows of the corresponding
Hadamard matrix. Suppose \(L=\prod_i u_i^4\) with pairwise coprime
odd integers \(u_i>1\), \(N=n/4\), and the regular rows occupy at
least a fixed positive fraction of the square. Keep a full spatial
Hadamard in the exceptional corner. Arbitrary translations within a
complete copy and row signs preserve its column Gram. In particular,
for native coordinate fibres every contribution to an exceptional
pair is a nonnegative multiple of an agreement indicator.

If \(u_i^4\nmid N\), some populated secondary type must omit that
coordinate. Otherwise \(u_i^4\) divides every \(L/d_\alpha\), hence
also \(N=eL+2\sum_\alpha b_\alpha L/d_\alpha\). Changing just that
coordinate of an exceptional position therefore always gives a
failed pair. Write
\[
      D=L/\gcd(L,N),\qquad
      S=\sum_{i:\,u_i^4\nmid N}(u_i^4-1).
\]
The mean degree contributed by these pairs alone is at least
\(e^2 S/R\). When \(D\) tends to infinity,
\[
                      S\gg\frac{(\log D)^5}{\log\log D}.
\]
Indeed the product of the active fourth powers is at least \(D\).
For \(t=c\log D\) with \(c>0\) sufficiently small, the product of
the pairwise coprime \(u_i\le t\) divides
\(\operatorname{lcm}(1,\ldots,\lfloor t\rfloor)\), whose logarithm
is \(O(t)\) by Chebyshev's estimate. The larger active bases
therefore contribute \(\gg\log D\) to the sum of their logarithms.
For \(u_i>t\), \(u_i^4-1\gg(t^4/\log t)\log u_i\), as required.

There is a second bound independent of the spatial kernels. For
the \(r\) base rows on the \(eM\) exceptional columns, the number
of ordered pairs with nonzero inner product, including the diagonal,
is at least \(r^2/(eM)\). Apply the trace–rank inequality to their
Gram matrix and use \(eM\) as the bound on each absolute entry.
The two signs in the twin calculation then give mean degree at
least \(2(r^2/(eM)-r)/n\), which is \(\gg R/e-O(1)\) under the
regular-mass assumption. Combining the two lower bounds gives
\(\gg\sqrt{eS}-O(1)\).

For example this applies uniformly along the infinite class
\(N\) prime with \(1\le e=O(1)\). Here \(L<N\), so \(D=L\).
If \(L\le\sqrt N\), the dimension bound alone gives mean degree
\(\gg\sqrt N\). Otherwise the two bounds give
\(\gg(\log n)^{5/2}/\sqrt{\log\log n}\). Thus retuning the
coprime fourth powers and translating complete native blocks cannot
give a uniform exponent two in this grammar. Independent interval
partitions change the fibres themselves and escape this lower bound.
