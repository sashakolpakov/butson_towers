# Exact singular values at every large multiple of four

For every sufficiently large multiple of four \(n\), there is a nonsingular
ordinary sign matrix \(X\) of order \(n\) such that
\[
             \operatorname{rank}(X^TX-nI)
             =\operatorname{rank}(XX^T-nI)
             \le n^{3/4+o(1)}.
\]
Thus at least \(n-n^{3/4+o(1)}\) singular values equal \(\sqrt n\) exactly.
The exponent means that for every fixed \(\varepsilon>0\) the defect is
\(O_\varepsilon(n^{3/4+\varepsilon})\).

## Choosing the three weights

Fix \(0<\delta<1/8\). Choose a power of four \(t\asymp n^{1/4}\), a power
of two \(g\asymp n^{1/2}\), and a power of two
\(K\asymp n^{1/4+\delta}\). Choose a symmetric Hadamard order \(h\) at
or just below \(h_* = n/(t(g-K))\).
Here \(h\asymp n^{1/4}\) and \(0\le h_*-h\le n^{o(1)}\).
Indeed, on \([h_*/2,h_*]\) every multiple of a suitable power of two
\(h_*^{o(1)}\) is a symmetric Hadamard order. Take the last such
multiple. [Uniform symmetric-order progression](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order)

Put \(m=n/4\), \(q=th/4\), and divide in two steps,
\[
   a=2\left\lfloor\frac{m}{2q}\right\rfloor,\qquad
   m-qa=hb+c,\qquad 0\le c<h.
\]
Then \(0\le b<t/2\). The integer \(u=a-(g-K)\) is even and nonnegative
because \(g-K\) is even and \(n/(th)\ge g-K\). Furthermore
\[
   u\le \frac{n}{th}-(g-K)
      =(g-K)\frac{h_*-h}{h}
      \le n^{1/4+o(1)} .
\]
Consequently \(u,b,c=o(K)\). The [dyadic seed and its extension](dyadic_two_weight_seed.md)
give disjoint ternary matrices \(U,V,W\) of order \(g\) and respective
weights \(a,b,c\). Thus \(UU^T=aI\), and likewise for the other
weights, with \(UV^T+VU^T=UW^T+WU^T=VW^T+WV^T=0\). The initial
seed at order \(K\) uses weights \(u,b,c\). Extending it to \(g\) adds
\(g-K\) to the first weight.

## A sign array with prescribed singular values

Write \(t=2^{2k}\) and take the symmetric sign matrix \(B\) indexed by
\(z=(x,y)\) in \(\mathbb F_2^k\times\mathbb F_2^k\), with
\(B_{z,z'}=f(z+z')\) and \(f(x,y)=(-1)^{x\cdot y}\). Its character
at \((v,w)\) has eigenvalue \(2^k(-1)^{v\cdot w}\), by summing first
over \(y\). Let \(C=J_t-2I_t\). Each nonconstant character has
\(C\)-eigenvalue \(-2\) and \(J_t\)-eigenvalue zero.

Let \(H\) be a symmetric Hadamard matrix of order \(h\). At outer
order \(G=gh\) use the disjoint coefficients
\[
                  P=U\otimes H,\quad Q=V\otimes H,\quad
                  R=W\otimes I_h .
\]
Their weights are \(ah,bh,c\). They retain the three cross identities
above since \(H=H^T\). In each occupied position insert the sign of
its coefficient times \(B,C,C\), respectively. In every other position
insert \(J_t\). This gives an ordinary sign matrix \(Y\) of order
\(N=tgh\).

On a nonconstant character the outer matrix is
\(L=\lambda P-2Q-2R\), where \(\lambda^2=t\). The cross identities give
\[
             LL^T=(tah+4bh+4c)I_G=nI_G .
\]
The same holds for \(L^TL\) because \(L\) is square. The orthogonal
character decomposition therefore gives
\(\operatorname{rank}(Y^TY-nI_N)\le G\) and
\(\operatorname{rank}Y\ge N-G\). Only the constant character was set aside.

## Returning to exactly \(n\) rows and columns

Put \(d=N-n=th(K-u)-4(hb+c)\). Since \(hb+c< th/2\) and
\(u=o(K)\), we have \(d\sim thK\asymp n^{3/4+\delta}\).
In particular \(d>G\asymp n^{3/4}\) for sufficiently large \(n\).
Thus \(Y\) has rank at least \(n\), and we may take any nonsingular
minor of order \(n\) for \(X\). For its column set \(S\), let \(D\)
be the restriction to \(S\) of the \(d\) discarded rows. Then
\[
 X^TX-nI_n=(Y^TY-nI_N)[S,S]-D^TD .
\]
The right side has rank at most \(G+d\). This bound holds for every
minor of order \(n\). Choosing a nonsingular one gives the extra
conclusion in the theorem. Taking \(\delta<\varepsilon\) gives the claimed
exponent.

## What remains for the pair estimate

For a coordinate pair the failure event is a nonzero entry of the Gram
defect. Its rank counts independent exceptional directions. A single
such direction can have nonzero coordinates on many labels. The
[rank-dependent pair inequality](gram_rank_pair_probability.md)
quantifies how concentrated these directions must be for a failed square
to approach the [mixed-pair threshold](gram_pair_threshold.md). The rank
bound alone leaves the expected number of failed pairs undetermined.

In fact the same singular-value estimate is compatible with a failure
probability of at least \(1/2-o(1)\) on *each* axis at every sufficiently
large multiple of four. In the nonsingular \(X\) just constructed, choose
a row and a column with a nonsingular complementary minor. Resample
their union using independent fair signs, obtaining \(\widetilde X\).
The alteration has rank at most two. Expanding the difference of the
Grams shows that this difference has rank at most four, so at most four
of the exact singular values are lost.

Condition on everything outside the resampled row. Each column inner
product is a fixed integer plus the product of two independent signs
in that row. It vanishes with probability at most \(1/2\). The sign
products indexed by distinct unordered column pairs are pairwise
independent, even when the pairs share a label. Thus the conditional
variance of the failure count is at most \(\binom n2/4\). Chebyshev's
inequality gives a column failure fraction at least \(1/2-n^{-1/2}\)
with probability \(1-O(1/n)\). Conditioning outside the resampled
column gives the same assertion for rows, so both bounds hold together
with probability \(1-O(1/n)\). Given all signs except the intersection,
the determinant is affine in that last sign with nonzero slope, the
chosen complementary minor up to sign. Hence \(\widetilde X\) is still
invertible with probability at least \(1/2\). A nonsingular choice
meeting both failure bounds exists.
