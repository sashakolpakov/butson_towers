# A drift that reduces the native Gram errors at a near-half join

At every sufficiently large multiple of four \(n\), take the two-pivot
signed join with \(n=a+b\) and \(d=b-a\asymp n^{7/8}(\log n)^2\).
The construction below works with any of its normalized Hadamard donors.
It preserves the fixed sign rows and columns and keeps the two added
pivots perpendicular to every other line on their axes. Starting at
the exact-margin fractional table, a continuous diffusion with drift
in the remaining corner reduces the full squared Gram error by at least
\[
                          c b^3/\sqrt{\log b}
\]
on every path after a successful choice of boundary, for an absolute
\(c>0\). The boundary selection succeeds with probability tending to
one. The endpoint still has fractional cells. This decrease exceeds
the maximum \(n^2 d\) available to a martingale from the same start by
a factor tending to infinity. It addresses the mixed native equations
as well as the singular directions perpendicular to the donors.
[How the boundary is chosen](two_axis_score_extension.md) ·
[Fixed-mean bound and the Brownian motion on the remaining directions](correlated_join_gram_diffusion.md)

## Choosing the drift from the known exterior

Write the full square as \(X=[A\ B; C^{\mathsf T}\ Z]\), where
\(BB^{\mathsf T}=CC^{\mathsf T}=bI_a\) and \(A A^{\mathsf T}=aI_a\).
For the marked axes of the two-pivot construction, \(By=Az\) and
\(Cv=A^{\mathsf T}w\). The first row and column of \(Z\) are fixed.
In the signed gauge \(\operatorname{diag}(v) Z\operatorname{diag}(y)\)
the free \((b-1)\)-square table has fixed row and column sums.
Use its additive starting table (row mean plus column mean minus
grand mean). Its physical signed corner \(Z_0\) has free entries of
size \(O(d/b)\) and \(\|Z_0\|_F=O(\sqrt b)\). For the second estimate
the row margins have Euclidean norm \(O(b)\) because
\(\|C^{\mathsf T}z\|^2=ba\); the column margins have the same bound
using \(B^{\mathsf T}w\). Repeating the row or column means contributes
\(O(\sqrt b)\) in Frobenius norm. The pinned lines also cost only
\(O(\sqrt b)\).

Define \(K=C^{\mathsf T}A^{\mathsf T}B/b\). The linear term of the
full Gram energy in the free matrix \(Z\) is \(4b\langle K,Z\rangle\).
The direction \(-K\) can have large individual entries, and the
pivots prescribe some of its row and column moments. Both issues
can be handled using choices left over after matching the scores.

Group the \(a\) native row positions according to the signed target
score for the selection of \(B\). On the good event from the boundary
proof there are \(g=O(\sqrt{b\log b})\) nonempty groups. Fix \(C\),
both heads and suffixes, and a set of sufficiently many matching
donor rows in each group, trimmed to the required size. Uniformly
permute the matched rows within each group, independently between
groups, and then apply the prescribed row orientations. All the
matching equations and the common pivot cell remain exact.
Let \(\Pi\) be the orthogonal projection onto group-constant vectors
conjugated by the diagonal matrix of those orientations. Then
\(\Pi B\) is the conditional mean of \(B\) and is itself unchanged
by the chosen permutations. Put
\[
                  K_*=C^{\mathsf T}A^{\mathsf T}(I-\Pi)B/b.
\]
From the three source Grams,
\(\|K_*\|_{\rm op}\le\sqrt a\),
\(\langle K,K_*\rangle=\|K_*\|_F^2=a(a-g)\), and
\(\|K\|_{\rm op}=\sqrt a\).

With probability \(1-O(b^{-2})\) the largest absolute entry of
\(K_*\) is at most \(C_0\sqrt{\log b}\) for an absolute \(C_0\).
Indeed each entry times \(b\) is a centered weighted sum of permuted
signs. Its coefficients are a column of \(AC\) with the fixed row
orientations, of Euclidean norm \(a\). To check the tail bound within
a group, write a sampled sign as twice a binary indicator minus one.
For a collection of \(k\) specified positions the chance of all ones is
at most \(q^k\), where \(q\) is the proportion of ones. The same holds
for zeros with \(1-q\). Expanding the exponential product bounds the
moment generating function with nonnegative weights by that of
independent Bernoulli variables with the same marginals. Split the
weights into positive and negative parts, complement the bits in the
negative part, and apply Cauchy–Schwarz. For either sign of the
Laplace parameter the centered sum has moment generating function
at most \(\exp(C\lambda^2\sum_i w_i^2)\). Multiply over the independent
groups and use a union bound over \(b^2\) entries. The bound on
\(K_*\) can also be checked directly before running the diffusion.

Let \(P,Q\) project orthogonally to \(\operatorname{span}(e_1,v)\)
and \(\operatorname{span}(e_1,y)\), respectively, and put
\(D=-P K_* Q\). These projections zero the pinned index and, after
the sign change, subtract the mean over the other indices. Thus
\(D\) preserves the required signed margins, has maximum entry
at most \(4C_0\sqrt{\log b}\), and has operator norm at most \(\sqrt a\).
Also \(K_*-P K_*Q\) has rank at most four and operator norm at most
\(2\sqrt a\). The trace pairing with \(K\) therefore gives
\[
                      \langle K,D\rangle=-a(a-g)+O(a).
\]

## Gram energy along a continuous guided path

Let \(\mathcal E(Z)=\|X X^{\mathsf T}-nI\|_F^2\). Expanding by
blocks gives, up to a constant independent of \(Z\),
\[
  \mathcal E(Z)=4b\langle K,Z\rangle
      +2b\|Z P_B\|_F^2+2b\|P_C Z\|_F^2
      -2n\|Z\|_F^2+\|ZZ^{\mathsf T}\|_F^2 ,
\]
where \(P_B=B^{\mathsf T}B/b\), \(P_C=C^{\mathsf T}C/b\).
On the path \(Z=Z_0+sD\), \(0\le s\le1\),
\(\|Z\|_F=O(\sqrt b+sb)\), \(\|Z\|_{\rm op}=O(\sqrt b)\),
and \(\|D\|_F=O(b)\). The absolute derivatives of all terms except
the linear one sum to \(O(b^{5/2}+s b^3)\). For example, the
quartic derivative is bounded by
\(4\|Z\|_{\rm op}^2\|Z\|_F\|D\|_F\).
Since \(a\sim b\), the energy derivative along the path is at most
\(-c_1 b^3\) for large \(b\) and \(0\le s\le s_*=c_2/\sqrt{\log b}\),
with fixed positive constants. Choose \(c_2\) small enough that all
drift displacements have size at most \(1/4\).

The same path admits simultaneous Brownian noise. Use the
\(r=d-2\) mutually perpendicular kernel directions on each side
from the two-pivot diffusion. Its right directions lie in
\(\ker B\cap e_1^\perp\cap y^\perp\) and its left directions in
\(\ker C\cap e_1^\perp\cap v^\perp\). The starting square kills
the embedded right directions, and its transpose kills the left ones.
So does the drift on the corresponding sides, because \(Q\) and
\(P\) act as the identity there. Add the Brownian correction from
the cited construction while running the drift at \(s=s_*t\).
Its maximum displacement is \(O(\sqrt{d\log b/b})=o(1)\), uniformly
over time and paths. Every cell stays in the cube. The stochastic
part adds squared singular values \(nt\) in the \(r\) directions
and leaves the complementary action of the drifting square alone.
The full energy on each path is therefore
\[
          \mathcal E(Z_0+s_*tD)-r n^2(2t-t^2),\qquad 0\le t\le1 .
\]
Both terms decrease the error. The starting mean moves in a direction
chosen from the known exterior, so the bound for a fixed-mean
martingale does not apply to the drift. At the endpoint the new
singular directions are exact, but the native mixed Gram equations
can still fail.

## Projecting the fractional endpoint to the nearest sign vertex

Keep the signed boundary and pivot margins fixed. In the pivot gauge
the free binary table has integral row and column degrees. Its
vertices are binary by integrality of bipartite flow. Nearest
projection in squared Frobenius distance from a fractional table
therefore maximizes a linear cost over this transportation polytope:
all sign vertices have the same squared norm. The additive table
\(Z_0\) has constant inner product with all feasible corners, since
its free part in the gauge is a row function plus a column function
and its pinned cells stay fixed. All feasible sign corners are
equidistant from this particular start. The guided endpoint has a
different cost.

One can arrange that **every nearest sign corner** \(R\) to the
guided endpoint satisfies
\[
                          \langle -K,R\rangle\ge c_3 a^2 .
\]
For an exact completion the same statistic equals \(a^2\), by the
mixed equations or by the orthogonal decomposition of the corner.
The result gives a fixed positive fraction of that target in a
sign square with the prescribed margins. It does not show that the
other Gram terms are small.

For the proof, require the tie choice to satisfy
\(\sum_{ij}(K_*)_{ij}^4\le C_1 b^2\) as well as the maximum-entry
bound. The entrywise tail estimate gives this additional condition
with probability at least \(3/4\) for a suitable absolute constant;
one may repeat the permutations. Clip each entry of \(K_*\)
to \([-L,L]\) to obtain \(T_L\), where \(L\) is a sufficiently large
fixed constant. The contribution of squared entries exceeding
\(L\) in absolute value is at most \(C_1b^2/L^2\). Consequently
\(\langle K_*,T_L\rangle\ge a^2/2\) for large orders.
Replacing \(K_*\) by \(P K_*Q\) costs \(O(b^{3/2})\) in this
pairing, by the rank-four error and \(\|T_L\|_F=O(b)\).
The fractional competitor
\[
                     Z'=Z_0- P T_L Q/(8L)
\]
satisfies every margin, preserves both pins and stays in the cube.
It gives \(\langle D,Z'-Z_0\rangle\ge c_4a^2\), while
\(|\langle D,Z_0\rangle|=O(b^{3/2})\).

The guided endpoint has the form \(Z_0+s_*D+W\), with
\(\|W\|_F=\sqrt{nr}\) for its Brownian correction. The same argument
allows \(W=0\) for the drift alone. Maximizing its linear functional,
compare \(R\) to \(Z'\); integrality allows any feasible fractional
competitor. The constant \(Z_0\) term cancels, giving
\[
     \langle D,R\rangle\ge\langle D,Z'\rangle-
                            2b\sqrt{nr}/s_* .
\]
The error is \(o(b^2)\) because \(d\log b=o(b)\).
Finally \(\|D+K\|_F\le\sqrt{ag}+O(\sqrt a)=o(b)\).
This proves the stated bound for every minimizing vertex. Generic
independent tie choices on the two axes still rarely admit an
exact completion. [Bound for all possible sign corners at such an exterior](two_axis_score_extension.md#independent-tie-choices-on-the-two-axes)

## What a high-probability completion requires of the starting mean

There is a constraint on any martingale at a fixed join, even one
with arbitrary synchronized covariance. Fix a physical lower sign
head \(c\), let \(z\) be its random terminal sign suffix, and set
\(u=-Ac\), \(v_0=B^{\mathsf T}u/b\). On the event that the row
meets all its native equations, \(\langle z,v_0\rangle=a^2/b\).
On every endpoint \(|\langle z,v_0\rangle|\le a\), because
\(\|v_0\|=a/\sqrt b\). With starting signed mean \(m\), the chance
of that event is consequently at most
\[
                   \frac{a+\langle m,v_0\rangle}{a+a^2/b}.
\]
An initial row with \(\|m\|_2=o(\sqrt b)\) gives an upper bound
\(1/2+o(1)\) on full-square success, independently of all other
rows. More generally, if success has probability \(1-o(1)\), its
conditional mean lies within \(\sqrt{nd/b}\) of \(v_0\) since every
successful word lies on the sphere of that radius. The starting mean
differs from the conditional mean by at most
\(2\sqrt b\,\Pr(\text{failure})\). High-probability completion at
this fixed exterior thus requires the starting row to lie within
\(o(\sqrt b)\) of the prescribed projection. The same argument
applies to columns. The drift above moves the mean toward these
equations. Reaching them with a sign corner remains open.

One can also bound the chance of reaching a sign square with few
failed pairs, allowing even those inner products that fail to be
arbitrarily large. Use the same tie permutations for \(B\), and form
the array \(U=A^{\mathsf T}(I-\Pi)B\). Each entry has fourth moment
\(O(a^2)\), by the permutation estimate above, now with a coefficient
vector of length \(\sqrt a\). Thus a choice can be made with
\(\sum_{ij}U_{ij}^4\le C b^4\) and the previous maximum-entry bound
on \(K_*\). Checking both conditions and repeating the permutations
takes a bounded expected number of attempts. This choice is made
before the diffusion starts.

Write \(N=A^{\mathsf T}B+CZ\) at an arbitrary terminal sign corner,
and let \(S\) count its nonzero entries. These count pairs of one
native column and one right column. Exactly
\(\|U\|_F^2=\langle U,A^{\mathsf T}B\rangle=ab(a-g)\).
If the signed starting mean has \(\|\mathbb EZ\|_F=o(b)\), then
\(\langle U,\mathbb EN\rangle=(1-o(1))b^3\), since
\(\|C^{\mathsf T}U\|_F=\sqrt b\|U\|_F\). On each outcome,
\(\|N\|_F\le n\sqrt b\). Cauchy–Schwarz restricted to its support,
followed by Hölder's inequality there, gives
\[
        |\langle U,N\rangle|
           \le n\sqrt b\, S^{1/4}\Big(\sum_{ij}U_{ij}^4\Big)^{1/4}.
\]
Taking expectations proves \(\mathbb ES\ge c b^2\) for an absolute
\(c>0\). In particular, the target \(1/(n-1)\) for uniform mixed
pair failure is impossible from this centered mean under any
coordinate martingale with these fixed panels, even if noise on
distinct entries is synchronized.

There is a probability bound as well. If \(S\le\varepsilon b^2\),
then \(\langle U,CZ\rangle\le-(1-C'\varepsilon^{1/4}-o(1))b^3\);
on every outcome its absolute value is at most
\(b\sqrt b\|U\|_F=(1+o(1))b^3\). Its expectation is \(o(b^3)\).
Consequently for any \(\varepsilon\to0\) the chance of at most
\(\varepsilon b^2\) failures in this block alone is at most
\(1/2+o(1)\). This estimate applies to distributions with the stated
mean. A drift can change the mean; the partial descent constructed
above still leaves its norm \(o(b)\) at the end of the drift phase,
so simply switching off the drift and rounding from its unconditional
mean still faces this pair bound.
