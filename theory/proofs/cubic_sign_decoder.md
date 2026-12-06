# Correcting unmarked sign errors with a cubic score

Let \(X\) be an ordinary \(n\times n\) sign matrix. Compute
\[
 S(X)=(2n-1)X-XX^{\mathsf T}X
\]
and round its entries to signs, retaining \(X_{ij}\) if \(S(X)_{ij}=0\). Call the result \(T(X)\). For every real Hadamard matrix \(H\), this single update recovers \(H\) from independent, unmarked sign flips of probability \(p\le c/\log n\), with probability \(1-O(n^{-2})\). The absolute \(c>0\) is sufficiently small and the estimate is uniform in \(H\). In particular the expected number of errors may be of order \(n^2/\log n\). An exact Gram check on \(T(X)\) certifies success on any input.

Kline obtained the same corruption scale for random **erasures** and studied a search based on matrix inversion. Here the damaged positions are hidden, and the statistic is a cubic polynomial in the received signs. The [bounded-distance decoder](hadamard_decoding_radius.md) handles arbitrary corruption of fewer than \(n/2\) entries. [Kline, *Geometric search for Hadamard matrices*](https://doi.org/10.1016/j.tcs.2019.01.025).

## What the score measures

Put \(G=XX^{\mathsf T}-nI\) and \(F(X)=\operatorname{tr}(G^2)\). For any cell define the signed score
\[
 b_{ij}=X_{ij} S(X)_{ij}=n-1-X_{ij}(GX)_{ij}.
\]
Flipping this cell changes \(F\) by exactly \(8b_{ij}\). Indeed a row inner product \(g_{ia}\) changes by \(-2X_{ij}X_{aj}\), and both copies of its square occur in \(F\). Thus \(T\) flips all individually improving cells simultaneously. Interactions matter when several are changed together.

Here is a certificate computable from \(X\) for any proposed set \(E\) of edits. Let \(\Delta\) be the largest absolute inner product between distinct rows or between distinct columns. Count the unordered pairs of edits that share a row or column as \(P\), and all remaining pairs as \(Q\). Then
\[
 \left|F(X^E)-F(X)-8\sum_{e\in E} b_e\right|
            \le 16\big[(\Delta+1)P+Q\big].                    \tag{1}
\]
Here \(X^E\) is \(X\) with the listed signs reversed. In particular, for \(4\mid n\), \(n\ge64\), if the upper estimate for \(F(X^E)\) in (1) is strictly below \(16(n-2)\), one can recover a Hadamard matrix from \(X^E\) with at most one further edit. This sufficient test needs no choice of a reference matrix. The exact Gram of the edited square can also be checked directly. [One-entry repair below the next energy level](signed_gram_threshold.md#the-gap-above-a-one-entry-error).

To prove (1), let \(z_R\) be the product of the four signs of an axis-aligned rectangle \(R\). Expanding the squared row products gives \(F(X)=n^2(n-1)+4\sum_R z_R\). In a rectangle containing \(k\) edits, subtracting the sum of the individual energy changes leaves \(8(k-\mathbf1_{\{k\ {\rm odd}\}})z_R\). First charge \(16z_R\) to every adjacent pair of edited corners in this rectangle. Over all rectangles containing an adjacent pair in row \(i\), columns \(j,l\), the sum of \(z_R\) is \(X_{ij}X_{il}(X_{:,j}\cdot X_{:,l})-1\), of absolute value at most \(\Delta+1\). The column case is the transpose. The remaining rectangle contribution is zero for \(k=0,1\) or for two adjacent edits. It is \(16z_R\) for two opposite edits, \(-16z_R\) for three edits, and \(-32z_R\) for four. Its absolute value is at most 16 per opposite pair, and each opposite pair determines its rectangle uniquely.

### Choosing the edits from the observed square

One can minimize the upper estimate in (1) over all edit sets of a given size \(t\) in polynomial time. Let \(r_i,c_j\) denote their row and column counts. Since \(P=\sum_i\binom{r_i}{2}+\sum_j\binom{c_j}{2}\) and \(P+Q=\binom{t}{2}\), the part of the upper bound to minimize, after division by eight and removal of the terms independent of the edit positions, is
\[
          \sum_{(i,j)\in E}b_{ij}
           +2\Delta\left[\sum_i\binom{r_i}{2}
                             +\sum_j\binom{c_j}{2}\right].        \tag{3}
\]
Use a directed network with one node for each row and column. Each row-to-column arc has unit capacity and cost \(b_{ij}\). Into each row from the source, put \(n\) unit-capacity arcs costing \(2\Delta s\) for \(s=0,\ldots,n-1\). Use the same marginal costs from each column to the sink. A minimum-cost integral flow of value \(t\) selects \(t\) distinct cells. Its row and column costs are precisely the two binomial sums in (3), since the cheapest slots can always be used first. Conversely every set of \(t\) cells has a flow of that cost. Successive shortest augmenting paths give the optima for all \(0\le t\le n^2\). Starting at zero, the residual network of a minimum flow has no negative cycle, and any competing flow of value one larger differs by one augmenting path and cycles. This proves each step, including for negative cell costs.

If the optimum in (3) is \(u_t\), the condition
\[
        F(X)+8u_t+16\binom{t}{2}<16(n-2)
\]
therefore certifies a Hadamard matrix at every \(4\mid n,\ n\ge64\) where it holds. The flow gives the edits themselves. Its edited square can also be checked against the exact energy threshold. This tests a sufficient condition for existence; the estimates below identify starting points where collective edits of small size cannot satisfy it.

For example, suppose \(X\) comes from a Hadamard matrix by changing \(t\) entries in distinct rows and distinct columns. For the actual repair, (1) puts its upper estimate at most \(32\binom{t}{2}\) above its true energy zero. If \(t(t-1)<n-2\), the flow optimum at that cardinality therefore certifies some repair without knowing the changed positions.

## A uniform noise estimate

A more general statement explains both the correction theorem and its behavior on all-order approximants. Fix \(L,\rho>0\) and \(K>0\). Let \(A\) be any sequence of sign squares with
\[
 \|A\|_{\rm op}\le L\sqrt n,\qquad
 \min_{i,j}|S(A)_{ij}|\ge \rho n ,
\]
and with off-diagonal inner products on both axes bounded by \(\Delta=o(n/\log n)\). Independently flip its entries with probability \(p\le c_{L,\rho,K}/\log n\) to obtain \(X\). For all sufficiently large \(n\),
\[
                 \Pr\big[T(X)=T(A)\big]\ge1-O_K(n^{-K}).       \tag{2}
\]
In particular, \(A=H\) has \(\|H\|_{\rm op}=\sqrt n\), \(\Delta=0\) and \(S(H)=(n-1)H\), proving the opening assertion.

Fix a cell \((i,j)\). Its score is the negative of the sum of \((n-1)^2\) rectangle triples
\[
 \sum_{a\ne i,\ t\ne j} X_{aj}X_{at}X_{it};
\]
it uses none of \(X_{ij}\). Write \(B=A_{-i,-j}\), and denote the clean portions of column \(j\) and row \(i\) by column vectors \(u,v\), respectively. Set \(\alpha=1-2p\), and write the corresponding received portions as \(\alpha u+e,\alpha v+f\). The coordinates of \(e,f\) are independent centered variables of absolute value at most two and variance at most \(4p\). Conditional on the received row and column the centered interior contribution is a sum of \((n-1)^2\) independent terms of absolute value at most two and total variance at most \(4pn^2\). Its conditional mean before centering is \(\alpha(\alpha u+e)^{\mathsf T}B(\alpha v+f)\).

The unconditional mean of the rectangle sum is \(\alpha^3u^{\mathsf T}Bv=-\alpha^3 S(A)_{ij}\). The remaining centered terms in the conditional mean are \(\alpha^2 e^{\mathsf T}Bv,\alpha^2 u^{\mathsf T}Bf,\alpha e^{\mathsf T}Bf\). The weights in the first two have absolute value at most \(\Delta+1\), by adjoining the missing coordinate to the relevant row or column inner product. Their squared lengths are at most \(L^2 n^2\). For the bilinear term condition on \(f\). Deterministically \(\|Bf\|_2\le2Ln\), and Hoeffding's inequality followed by a union bound over the \(n-1\) rows gives
\[
                 \|Bf\|_\infty\le C_K\sqrt{n\log n}
\]
except with probability \(O_K(n^{-K-4})\). The independence of \(e\) is preserved by this conditioning.

For each of the four centered sums Bernstein's inequality now gives a probability \(O_K(n^{-K-3})\) of absolute value exceeding \(\rho n/16\), including the exceptional event for \(f\). In detail, the variance is at most \(C_Lpn^2\) in each application. The largest summand is bounded by \(2\), \(2(\Delta+1)\), or \(2C_K\sqrt{n\log n}\), respectively. In Bernstein's exponent the variance term gives at least a constant times \(\rho^2/(C_Lp)\), and the bounded-summand term divided into \(\rho n\) grows faster than \(\log n\). Choose \(c_{L,\rho,K}\) sufficiently small. Since \(\alpha^3\ge1/2\) for large \(n\), a union bound over the \(n^2\) cells proves (2).

## What happens to all-order crops

Suppose a Hadamard matrix of order \(n+d\) is partitioned as
\[
 \begin{pmatrix}A&B\\ C&D\end{pmatrix}
\]
with \(A\) of order \(n\). If \(0<d<n\), then \(A\) cannot itself be Hadamard, because \(AA^{\mathsf T}=(n+d)I-BB^{\mathsf T}\) and \(BB^{\mathsf T}\) has rank at most \(d\). Orthogonality gives \(B^{\mathsf T}A=-D^{\mathsf T}C\), whence
\[
   (AA^{\mathsf T}-nI)A=dA+BD^{\mathsf T}C .
\]
Consequently every signed score of \(A\) is at least \(b=n-1-d-d^2\). For \(b>0\) the decoder leaves the crop fixed. Its off-diagonal inner products on both axes are at most \(d\), and \(\|A\|_{\rm op}\le\sqrt{n+d}\). For \(d=o(\sqrt n)\), (2) proves that random flips at rate \(c/\log n\) return to the same imperfect crop with probability \(1-O(n^{-2})\). The nearby orders available at every sufficiently large target have \(d=n^{o(1)}\) and meet these bounds. [Nearby Hadamard orders and the raw crop](cropped_core.md#a-nearby-source-for-every-sufficiently-large-target).

There is also a deterministic restriction on escaping from this particular starting point. Any edit set of size \(t\ge1\) with \((d+1)(t-1)<b\) strictly increases its energy by (1). For edits in distinct rows and distinct columns the sufficient condition is \(t-1<b\). At \(d=n^{o(1)}\), an improving move must therefore change at least \(n^{1-o(1)}\) signs. These conclusions concern the unmodified crop; restoring margins or constructing another starting point changes the scores. The noise theorem proves recovery where an underlying Hadamard matrix is supplied. The crop calculation explains why the same theorem does not establish existence at the target order.

The [exact replay](../tests/test_cubic_sign_decoder.py) checks the energy identity, certificate, crop formula and repair.

## A linear sequence of determinant increases from a maximum minor

For every sufficiently large multiple of four \(n\), there is a Hadamard
matrix of order \(h=n+d\), with \(d\sim(\log_2 n)/10\), and a maximum
absolute-determinant \(n\)-row, \(n\)-column minor \(A\) of that matrix
with the following property. One can change at least \(c n\) different
signs, one at a time, increasing the absolute determinant at every step.
The final determinant is at least \(c'\sqrt{\log n}\,|\det A|\), for
absolute constants \(c,c'>0\). The construction below specifies which
maximum minor to use. The earlier [determinant bound for bordering a
smaller matrix](cropped_core.md#how-much-of-a-smaller-hadamard-matrix-can-a-large-determinant-retain)
concerns a different starting square.

For the source order, apply the short-interval theorem at
\(x=n+\lfloor(\log_2 n)/10\rfloor\). Its interval length
\(2^{C3^{\log^* x}}\) is \(o(\log x)\), which gives the asserted
asymptotic for \(d\). The remaining proof works for any Hadamard matrix
at this \(h\). [Hadamard orders in short intervals, Theorem 1 and its
short-interval corollary](../../release/hexagon_short_intervals_20261204/manuscript.pdf).

**Choosing the deleted minor.** Let \(D\) be a sign matrix of order
\(d\) of maximum absolute determinant. It is invertible. Choose sign
vectors \(\beta\) (a row) and \(\gamma\) (a column) to maximize
\(z=\beta D^{-1}\gamma\). Then \(z\ge\sqrt{d/3}\).
Indeed, each row \(w\) of \(D^{-1}\) has scalar product one with the
corresponding column of \(D\), so \(\|w\|_2\ge d^{-1/2}\).
For uniform random \(\gamma\), the second and fourth moments of
\(w\gamma\) are \(\|w\|_2^2\) and at most \(3\|w\|_2^4\).
Hölder's inequality gives \(\mathbb E|w\gamma|\ge\|w\|_2/\sqrt3\).
Sum over the rows, then optimize \(\beta\).

Write \(L=h/2^d\). Select \(d\) donor rows independently with
replacement and switch each selected row by an independent fair sign.
For any fixed donor column its signature is uniform on \(\{\pm1\}^d\).
Two distinct columns have independent signatures because the two
columns agree in exactly half the rows, and the common random switch
makes the two entries individually fair. Each of the \(2^d\) signature
counts has mean \(L\) and variance at most \(L\). Chebyshev's inequality
and a union bound put every count between \(0.9L\) and \(1.1L\), except
with probability \(O(4^d/h)\). Repeated row indices have probability
\(O(d^2/h)\). Fix distinct rows and switches satisfying these bounds.

Choose the deleted columns in order. At step \(j\), at least \(0.9L-d\)
unused columns have the required signature \(D_{:,j}\). Call this set
\(V\), and let \(T\) consist of the undeleted rows having matched the
first \(j-1\) entries of \(\beta\). The donor has operator norm
\(\sqrt h\), hence
\[
             \left|\sum_{t\in T,v\in V}H_{tv}\right|
                     \le\sqrt{h|T||V|}.
\]
Some column in \(V\) matches \(\beta_j\) on at least
\((|T|/2)(1-\sqrt{h/(|T||V|)})\) of these rows. Starting with
\(h-d\) rows, the retained count after \(j\) steps is at least
\((h-d)2^{-j}(1-O(2^d/\sqrt h))^j\): inductively the current
\(|T|\ge L/2\), and \(d2^d/\sqrt h=o(1)\) preserves this bound.
We have planted \(D\) and can take exterior row and column sets
\(I,J\) of equal size \(s=\lfloor L/2\rfloor\) having signatures
\(\beta,\gamma\) on the deleted columns and rows, respectively.
The deleted columns removed at most \(d\) occurrences of \(\gamma\).
Jacobi's complementary minor identity gives
\[
                 |\det A|=h^{h/2-d}\,|\det D|.
\]
It gives the same identity for every other crop with its own deleted
minor. The maximality of \(|\det D|\) therefore proves the maximality
claimed for \(A\). Row switches preserve all these absolute values and
can be undone throughout the path.

**Choosing the edits.** Use the donor block notation above. With
\(Z=BD^{-1}C\), block orthogonality gives \(A(A-Z)^{\mathsf T}=hI\).
On \(I\times J\), the restriction of \(Z\) is the constant \(z\).
Set \(M=A_{I,J}\), so \(\|M\|_{\rm op}\le\sqrt h\). The total of its
entries has absolute value at most \(s\sqrt h\). Since \(s/\sqrt h\to\infty\),
at least \(0.4s^2\) entries are positive.

Fix \(\theta=10^{-5}\), set \(t_*=\lfloor\theta h\rfloor\) and
\(a=\lceil16\theta h/s\rceil\). Greedily select \(t_*\) positive
entries, using each only once and allowing at most \(a\) in any row or
column. After \(t<t_*\) selections, at most \(t/a\) vertices on each
side have reached capacity. Together with the entries already chosen,
at most \(2st/a+t\le s^2/8+t\) positions are forbidden. This is
less than \(0.4s^2\), because \(h=o(s^2)\). For the zero-one
indicator \(E\) of any prefix of the chosen entries,
\[
       \|E\|_{\rm op}\le a=o(\sqrt h),\qquad
       \|E\|_F^2=t,\qquad \operatorname{tr}(ME^{\mathsf T})=t.
\]
The norm bound uses the largest row and column sums.

**Tracking the inverse.** Write \(A^E\) for the result of the \(t\)
flips, and \(e\) for an all-one vector of length \(s\). Put
\[
 \begin{gathered}
 \lambda=2/h,\quad P=I-\lambda M E^{\mathsf T},\quad
 Q=I-\lambda M^{\mathsf T}E,\\
 C_0=P^{-1}M,\qquad u=P^{-1}e,\qquad v=Q^{-1}e .
 \end{gathered}
\]
Both inverses exist since \(\|I-P\|,\|I-Q\|\le2a/\sqrt h=o(1)\).
The inverse update formula and the determinant lemma give
\[
 \begin{aligned}
 h(A^E)^{-\mathsf T}_{I,J}
    &=C_0-\frac{zuv^{\mathsf T}}
                     {1+\lambda z e^{\mathsf T}E^{\mathsf T}u},\\
 \frac{\det A^E}{\det A}
    &=\det(P)\big(1+\lambda z e^{\mathsf T}E^{\mathsf T}u\big).
 \end{aligned}                                                     \tag{4}
\]
Indeed, before the flips \(hA^{-\mathsf T}_{I,J}=M-zee^{\mathsf T}\).
The update multiplies this on the left by
\([I-\lambda(M-zee^{\mathsf T})E^{\mathsf T}]^{-1}\).
Applying the rank-one inverse formula at \(P\) yields (4) whenever
its scalar denominator is nonzero.

Each entry of \(u-e,v-e,C_0-M\) has absolute value at most
\(\lambda as/(1-2a/\sqrt h)<1/16\) for large \(n\).
For example, \(C_0-M=\lambda ME^{\mathsf T}P^{-1}M\), and each
outer row and column in this product has norm \(\sqrt s\). For the
vector estimates replace the last column by \(e\), or transpose the
argument. The scalar denominator in (4) lies between 1 and
\(1+3\theta z\). Consequently every entry of the rescaled inverse
in (4) is at most
\[
                  1+1/16-\frac{(15/16)^2 z}{1+3\theta z}<0
\]
for \(z\ge2\), as holds eventually. The next chosen entry is still
\(+1\). Its flip multiplies the determinant by
\(1-2(A^E)^{-\mathsf T}_{ij}>1\). This proves strict ascent at every step.

For the endpoint take \(T=\lambda ME^{\mathsf T}\). We have
\(\operatorname{tr}T=2t/h\), \(\|T\|=o(1)\) and
\(\|T\|_F^2\le4t/h\). The logarithmic determinant series and
\(|\operatorname{tr}(T^j)|\le\|T\|^{j-2}\|T\|_F^2\) for \(j\ge2\)
give \(\det P\ge\exp(-O(t/h))\). The determinant is positive by
continuity along \(I-xT\), \(0\le x\le1\). Also
\(e^{\mathsf T}E^{\mathsf T}u\ge15t/16\). At \(t=t_*\), (4) now
gives the factor \(\gg\sqrt d\) in the theorem.

This phase leaves \(n-s>d\) rows untouched. If they were mutually
orthogonal in the crop, their deleted sign tails would be mutually
orthogonal in dimension \(d\). Thus the endpoint still needs further
edits to reach a Hadamard matrix. It shows that determinant ascent can make a growing improvement
from this strict Gram-energy minimum at every large admissible width.

## Coordinating changes on several rectangles

At every sufficiently large multiple of four \(n\), the same choice of
donor order \(h=n+d\), \(d\sim(\log_2 n)/10\), allows a larger total
gain. There is a sign square \(X\) differing in at most \(2hd\) entries
from a maximum absolute-determinant \(n\)-minor \(A\) of the donor,
with
\[
       \frac{|\det X|}{|\det A|}
               \ \ge\ (1-o(1))e^{-d}\sqrt{d!}.
\tag{5}
\]
In particular the logarithm of the gain is at least
\((\tfrac12-o(1))d\log d\). The preceding single-flip result controls
every intermediate determinant. The proof of (5) controls the endpoint.

Use any sign square \(D\) of order \(d\) with maximum absolute
determinant. Replacing column \(i\) by any sign vector shows that row
\(i\) of \(D^{-1}\) has absolute sum at most one, by the linear
determinant expansion in that column. The transposed argument bounds
the absolute column sums. In particular \(\|D^{-1}\|_{\rm op}\le1\).
Also \(|\det D|\ge\sqrt{d!}\), since the expected squared determinant
of an independent fair sign square of order \(d\) is \(d!\) by the
permutation expansion.

We need the row and column signatures of the **same** \(D\) on
disjoint sets of exterior indices. Choose and sign the deleted rows
as in the preceding proof. Put \(L=h/2^d\), \(s=\lfloor L/2\rfloor\).
There are at least \(0.9L-d\) unused columns having any specified
signature throughout the choice of the deleted columns. At step \(j\)
take as candidates the set \(V'\) with signature \(D_{:,j}\). For
each of the at most \(d\) desired row signatures, let \(T\) be the
undeleted rows still matching its prefix. Since the donor is
Hadamard, the sums of those rows in the individual columns satisfy
\[
           \sum_v\left|\sum_{u\in T}H_{uv}\right|^2=h|T|.
\]
Thus among the candidates the proportion whose imbalance on \(T\)
exceeds \(\eta|T|\) is at most \(h/(\eta^2|T||V'|)\).
Take \(\eta=d^{-2}\). While \(|T|\ge L/2\), the sum of these bounds
over all desired row signatures is \(O(d^5 4^d/h)=o(1)\).
Choose a column passing every test. Each desired sign retains at
least \((1-\eta)|T|/2\) rows. Induction through all \(d\) steps gives
at least \((h-d)2^{-d}(1-\eta)^d>L/2\) for every required signature.
The deleted block is \(D\). Choose \(d\) sets \(I_i\) of \(s\)
exterior rows with respective signatures \(D_{i,:}\), and \(d\)
sets \(J_i\) of \(s\) exterior columns with signatures \(D_{:,i}\).
Invertibility of \(D\) makes the sets on each axis disjoint.
As before the remaining block \(A\) attains the largest absolute
determinant among the \(n\)-minors of this donor.

Write \(U,V\) for the two \(n\)-by-\(d\) indicator matrices of these
sets, so \(\|U\|=\|V\|=\sqrt s\), with unqualified norms denoting
operator norm. Let \(K\) agree with \(A\) on the \(d\) rectangles
\(I_i\times J_i\) and vanish elsewhere. Independent permutations
place those rectangles on the block diagonal, so \(\|K\|\le\sqrt h\)
and \(\|K\|_F=s\sqrt d\). Put \(\alpha=h/s^2\) and \(A_0=A-\alpha K\).

We first estimate the cost of replacing the signs by their reduced
means on those rectangles. The inverse formula above gives
\(A^{-1}=(A^{\mathsf T}-Z^{\mathsf T})/h\), \(Z=BD^{-1}C\).
Here \(\|Z/h\|\le1\) and \(\operatorname{rank} Z\le d\).
On **every** rectangle \(I_i\times J_j\) the value of \(Z\) is
\(D_{ij}\). Consequently
\[
 \operatorname{tr}(\alpha A^{-1}K)=d+O(d\sqrt h/s),\qquad
 \|\alpha A^{-1}K\|_F
       \le\alpha\bigl(s\sqrt{d/h}+\sqrt{dh}\bigr)=o(1).
\]
For the trace, the sum of \(A\) on each diagonal rectangle has
magnitude at most \(s\sqrt h\). For the Frobenius estimate use the
operator norm of \(A^{\mathsf T}/h\) on the first term and the rank
bound for \(Z/h\) on the second. We have \(s=h^{9/10+o(1)}\).
The log determinant series, with the terms of degree at least two
bounded by \(O(\|\alpha A^{-1}K\|_F^2)\), now gives
\(\det A_0/\det A=\exp(-d+o(1))\).

The compressed inverse records the interaction of the rectangles:
\[
 \frac h{s^2}V^{\mathsf T}A^{-1}U
      =-D^{\mathsf T}+\frac{V^{\mathsf T}A^{\mathsf T}U}{s^2}.
\]
The last term has norm at most \(\sqrt h/s\). Also
\(\|A^{-1}\|\le1+h^{-1/2}\) and
\(\|A_0^{-1}-A^{-1}\|=O(\alpha\sqrt h)\) by the inverse identity.
Hence \(\alpha V^{\mathsf T}A_0^{-1}U\) differs from \(-D^{\mathsf T}\)
in norm by \(O(\sqrt h/s+h^{5/2}/s^3)=o(1/d)\).
Since \(\|D^{-1}\|\le1\), multiplying by its inverse gives a
perturbation of the identity whose \(d\) singular values lie between
\(1-o(1/d)\) and \(1+o(1/d)\). The absolute determinant of this
compressed matrix is \((1+o(1))|\det D|\).

Finally choose independent fair signs \(\xi_i\). In each rectangle
\(I_i\times J_i\), independently replace each entry by \(\xi_i\) with
probability \(\alpha\), leaving the remaining entries as they were.
Given \(\xi\), the entries are independent and determinant multilinearity
gives conditional mean determinant
\[
                    \det(A_0+\alpha U\operatorname{diag}(\xi)V^{\mathsf T}).
\]
Its coefficient of \(\prod_i\xi_i\) is
\(\det A_0\,\det(\alpha V^{\mathsf T}A_0^{-1}U)\) by the determinant
lemma. This coefficient equals \(\mathbb E[\det X\prod_i\xi_i]\).
The number of replacement attempts has binomial law with mean \(dh\),
and exceeds \(2dh\) with probability \(\exp(-\Omega(dh))\).
Since \(|\det X|\le n^{n/2}\) and
\(n^{n/2}/|\det A|\le h^{d/2}\) by the complementary-minor formula,
discarding that event changes the expectation by
\(o(e^{-d}|\det A|)\). Some remaining outcome therefore proves (5).

The comparison in (5) is with cropping this larger Hadamard donor.
All edits are confined to \(ds=o(n)\) rows. More than \(d\) untouched
rows remain, so the deleted-tail argument above rules out an exact
Hadamard endpoint of this phase.

### Keeping the gain while changing every row and column

There is also a square \(Y\) with
\[
   \log\frac{|\det Y|}{|\det A|}\ \ge\ \tfrac12 d\log d-O(d)
\]
for which every row and column differs from \(A\) in at least \(d\)
positions, the total number of edits is \(O(nd)\), and the matrix
\((Y-A)/2\) has **odd determinant**. In particular, the change has
full rank. We prove this by prescribing a pattern of additional edits
before choosing the rectangle signs.

Let \(I=\bigcup I_i,\ J=\bigcup J_i\). Select exterior sets \(I',J'\)
of size \(ds\) disjoint from \(I,J\) on their respective axes. Match
\(I\) with \(J'\), \(I'\) with \(J\), and the remaining row and column
indices with one another. In each matched rectangle, partition the
indices into paired square blocks with sizes \(\ell\) between \(d+2\)
and \(2d+3\). Such a partition exists since all three sizes exceed
\(d+2\); start with blocks of size \(d+2\) and attach the remainder
to one of them. Within a block take the circulant zero-one mask with
\(t\) consecutive ones in each row, where \(t=\ell-1\) for even
\(\ell\) and \(t=\ell-2\) for odd \(\ell\). It is invertible over
\(\mathbb F_2\). Indeed \(t\) is odd and coprime to \(\ell\), so
\(1+X+\cdots+X^{t-1}\) shares no root with \(X^\ell-1\).

Call the resulting full mask \(T\). It has row and column weights
between \(d\) and \(2d+2\). It misses \(I\times J\), and the
\(J\times I\) block of its inverse over \(\mathbb F_2\) is zero by
the pairing of the three groups. Any additional zero-one mask \(L'\)
supported on \(I\times J\) satisfies \(L'T^{-1}L'=0\). Thus \(T+L'\)
is invertible over \(\mathbb F_2\). Flip every marked sign and let \(W\)
be the corresponding signed mask, equal to \(A\) on \(T\) and zero
elsewhere. The two kinds of edits are disjoint, so any outcome of
the subsequent random rectangle replacements has the asserted rank
and minimum number of changes per line.

It remains to show that the deterministic edits leave the large
determinant coefficient available. Form
\[
 M=\begin{pmatrix}A&U\\ V^{\mathsf T}&0\end{pmatrix}.
\]
For any leading square \(A'\), the coefficient of the product of all
rectangle biases in \(\det(A'+\alpha U\operatorname{diag}(\xi)V^{\mathsf T})\)
is \((-1)^d\alpha^d\det\left(\begin{smallmatrix}A'&U\\V^{\mathsf T}&0\end{smallmatrix}\right)\)
by the determinant lemma, extended to singular \(A'\) by polynomial
identity. Before the shrink or the new flips, the compressed inverse
calculation gives \(\alpha^d|\det M|=(1+o(1))|\det A|\,|\det D|\).

We bound the first \(n\)-square block \(G\) of \(M^{-1}\). Set
\(a=A^{\mathsf T}/h,\ b=C^{\mathsf T},\ c=B^{\mathsf T},\
D_1=D^{\mathsf T}-hV^{\mathsf T}aU/s^2\). The planting gives
\(cU=V^{\mathsf T}b=sD^{\mathsf T}\) and
\(\|D_1^{-1}-D^{-\mathsf T}\|=O(\sqrt h/s)\).
The block inverse formula gives
\(G=A^{-1}-A^{-1}U(V^{\mathsf T}A^{-1}U)^{-1}V^{\mathsf T}A^{-1}\).
Substituting \(A^{-1}=a-bD^{-\mathsf T}c/h\) yields
\[
 G-a=\frac1h b(D_1^{-1}-D^{-\mathsf T})c
      -\frac{aU D_1^{-1}c+bD_1^{-1}V^{\mathsf T}a}{s}
      +\frac h{s^2}aU D_1^{-1}V^{\mathsf T}a .
\]
Its image is contained in the column span of \(b,aU\), of dimension
at most \(2d\). Since \(\|b\|,\|c\|\le\sqrt h\) and
\(\|aU\|,\|V^{\mathsf T}a\|\le\sqrt{s/h}\), its norm is
\(O(\sqrt h/s+s^{-1/2}+s^{-1})=O(\sqrt h/s)\).

Put \(E=-\alpha K-2W\). The row and column weight bounds give
\(\|W\|=O(d)\) and \(\|W\|_F=O(\sqrt{nd})\). Consequently
\[
 \|GE\|=o(1),\qquad
 \|GE\|_F=O(\sqrt d),\qquad |\operatorname{tr}(GE)|=O(d).
\]
For the Frobenius estimate, use
\(\|aE\|_F\le(\alpha s\sqrt d+2\|W\|_F)/\sqrt h\).
The rank and norm bounds make \(\|(G-a)E\|_F=o(1)\) and
\(|\operatorname{tr}((G-a)E)|=o(1)\).
Finally \(\operatorname{tr}(a\alpha K)=d\), and
\(\operatorname{tr}(aW)\) is the size of the deterministic mask divided
by \(h\). The bordered determinant changes by the factor
\(\det(I+GE)\ge \exp(-O(d))\), by the log determinant series.
With the fixed mask already flipped, the rectangle replacements now
have conditional mean \(A+E+\alpha U\operatorname{diag}(\xi)V^{\mathsf T}\).
The coefficient estimate and the same binomial tail truncation as in (5)
give the stated gain at \(O(nd)\) total edits.

The remaining distance can be quantified. At \(d\sim(\log_2 n)/10\),
any Hadamard matrix of order \(n\) is at Hamming distance at least
\((1/\pi-o(1))n\sqrt d\log(n/d^2)\) from the original crop.
Our edit budget is smaller by a factor tending to infinity. In fact,
the same distance inequality applied to \(Y\) makes the mean of its
smallest \(d\) squared singular values \(o(n)\). Jensen's inequality
on those \(d\) values gives
\(\|YY^{\mathsf T}-nI\|_F^2\ge(1-o(1))dn^2\).
The growing determinant gain and full-rank change still leave a large
Gram error. [Distance bound and its singular-value form](crop_edit_distance.md)
