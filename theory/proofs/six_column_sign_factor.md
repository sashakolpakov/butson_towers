# Completing a sign core with six or seven missing columns

Let \(4\mid N\), let \(0\le r<N\), and let \(A\) be an \((N-r)\times(N-t)\)
matrix of signs. Consider its row Gram deficit \(K=NI-AA^{\mathsf T}\).

**Theorem.** Suppose \(K\succeq0\) and \(\operatorname{rank}K\le t\).
There is an \((N-r)\times t\) sign matrix \(B\) with \(BB^{\mathsf T}=K\)
in each of the following ranges.

| Missing columns \(t\) | Order |
|---|---|
| 6 | \(N>12r\) |
| 7 | \(N>76r\) |

The rows of \([A\ B]\) are orthogonal. If also \(r\le7\), Verheiden's
completion theorem supplies the missing rows, preserving every entry of
\(A\). In particular, an \((N-7)\times(N-7)\) sign core satisfying the
two Gram conditions completes whenever \(4\mid N\) and \(N\ge536\).
Producing such a core at a prescribed order is a separate existence
problem. [Verheiden, *Arithmetical Properties of Combinatorial Matrices*,
Chapter IV](https://thesis.caltech.edu/2899/)

## The Euclidean factor and its parity

Factor \(K=XX^{\mathsf T}\) over the reals using \(t\) columns, and call the
rows \(x_i\). Each has squared norm \(t\). Since \(0\preceq K\preceq NI\),
the operator \(D=NI_t-X^{\mathsf T}X\) is positive semidefinite, with trace
\(t r\), the product of the two deficits. In particular, when \(N>t r\) the
\(x_i\) span all \(t\) dimensions. For each subspace \(W\) of dimension \(h\),

\[
Nh-t r\ \le\ \sum_i\|\operatorname{proj}_W x_i\|^2\ \le\ Nh.
\tag{1}
\]

Write \(p_i\) for the product of the entries of source row \(i\).
For \(i\ne j\), the Hamming distance \(d_{ij}\) has
\((-1)^{d_{ij}}=p_ip_j\) and \(K_{ij}=-(N-t)+2d_{ij}\).
Thus \(K_{ij}\equiv t\pmod4\) for equal parities and
\(K_{ij}\equiv t+2\pmod4\) for opposite parities.

## Six missing columns

In \(\mathbb R^6\oplus\mathbb R^2\) put

\[
z_i=(x_i,1,p_i)/2,\qquad \alpha=e_7+e_8,\qquad\beta=e_7-e_8.
\]

These vectors have squared norm two and their inner products are integers.
In particular, \(z_i\) pairs to one with exactly one marked root
\(\alpha,\beta\), and to zero with the other. Their integral span \(L\) is
a positive definite even integral root lattice. Indeed an independent
subset gives coordinates with bounded denominator by inverting its
integral Gram matrix. Its norm-two vectors form a finite simply laced
root system and generate \(L\). The marked roots and the span of the
\(x_i\) give rank eight. We use the ADE classification with all roots of
squared length two.

First suppose that \(L\) embeds isometrically in the \(E_8\) lattice. A
Weyl transformation sends the ordered marked pair to \(e_7+e_8,e_7-e_8\).
Indeed the group is transitive on the roots of \(E_8\), and the roots
perpendicular to one root form the irreducible system \(E_7\), again
transitive on its roots. In the standard \(E_8\) realization the roots
are \(\pm e_i\pm e_j\) and half-sign vectors with an even number of minus
signs. A vector with marked pairings \((1,0)\) or \((0,1)\) has seventh
coordinate \(1/2\), so its first six coordinates are half-signs too.
Twice those six coordinates give \(B\), since the orthogonal projection
onto the perpendicular complement of the marked pair recovers the
Gram matrix \(K/4\). [Coordinates and roots of
\(E_8\)](https://people.math.harvard.edu/~elkies/M272.19/sep30.pdf)

If the marked roots lie in the same irreducible component, this component
contains every \(z_i\). Its rank is eight, so it is \(A_8,D_8\), or \(E_8\).
Each embeds in \(E_8\). For \(A_8\), realize it as the zero-sum integer
vectors in nine coordinates and adjoin
\((2,2,2,-1,-1,-1,-1,-1,-1)/3\). This vector has squared norm two, pairs
integrally with \(A_8\), and has order three modulo \(A_8\). The resulting
even lattice has determinant \(9/3^2=1\) and rank eight, so it is \(E_8\).
The \(D_8\) roots occur among the integer roots in the displayed
coordinate model. [Rank-eight subsystems, including the direct sums
used below](https://www.math.ucla.edu/~totaro/papers/public_html/e8.pdf)

Suppose instead the marked roots lie in two components. Each component
contains just one of them, say \(\gamma\). A component of rank \(s\) has
\(s-1\) directions perpendicular to both marked roots. Its \(b\) source
rows each have squared projection six onto this subspace, since their
residual vectors in the lift are \(2z_i-\gamma\). The other rows are
orthogonal to the component. Equation (1) gives

\[
 b\ge N(s-1)/6-r. \tag{2}
\]

In \(A_s\), take \(\gamma=e_1-e_2\). The roots pairing to one give
residual vectors \(\pm(e_1+e_2-2e_j)\) for \(3\le j\le s+1\).
When \(s\ge2\), each vector's squared projection on the line of
\[
e_1+e_2-\frac{2}{s-1}\sum_{j=3}^{s+1}e_j
\]
is \(2(s+1)/(s-1)\). The upper bound in (1) yields
\(b\le N(s-1)/(2(s+1))\). For \(s\ge3\), (2) then gives
\(N\le6r(s+1)/((s-1)(s-2))\le12r\).
An \(A_1\) component can contain only its marked root and its negative,
so it contains no \(z_i\).

In \(D_s\), \(s\ge4\), again take \(\gamma=e_1-e_2\).
The residuals have the form \(\pm(e_1+e_2)\pm2e_j\), \(j\ge3\).
Their squared projection on the line of \(e_1+e_2\) is two. Hence
\(b\le N/2\), and (2) excludes \(s\ge5\) for \(N>6r\).
At total rank eight the only remaining pairs are \(D_4+D_4\),
\(E_6+A_2\), and \(E_7+A_1\). All embed in \(E_8\).
Indeed \(D_4+D_4\subset D_8\) by disjoint sets of four coordinates.
The other two are obtained by deleting a node from the extended
\(E_8\) Dynkin diagram, or directly from the rank-eight subsystem list
cited above. This establishes the required embedding in every case.

## Seven missing columns

The source width \(N-7\) is odd, so changing the sign of a source row
changes its parity. Switch rows to make every \(p_i=1\), transforming
\(K\) by the same diagonal congruence. We undo these switches on the
completed rows. In \(\mathbb R^7\oplus\mathbb R\) use

\[
 z_i=(x_i,1)/2,\qquad v=2e_8.
\]

The \(z_i\) have squared norm two, integral pairings and \(z_i\cdot v=1\).
They generate an ADE root lattice \(L\) of rank seven or eight, since the
\(x_i\) span seven dimensions. Every root has integer pairing with \(v\),
of absolute value at most two.

**A root of height two.** Suppose \(a\in L\) is a root with \(a\cdot v=2\).
Then \(a=(u,1)\), \(\|u\|=1\), and \(a'=v-a=(-u,1)\) also has squared
norm two and pairs integrally with all \(z_i\). The two pairings of
\(z_i\) with \(a,a'\) sum to one. Neither pairing equals two, since that
would identify \(z_i\) with a vector of height two. Both pairings are
therefore zero or one. Thus \(x_i\cdot u=\pm1\) for all \(i\).
Append these signs to \(A\). The new Gram deficit is the Gram of
\(x_i-(x_i\cdot u)u\), which are six-dimensional. The enlarged source
is a sign matrix of width \(N-6\), so its row parities satisfy exactly
the congruences used in the six-column argument.

**All root heights at most one.** In each irreducible component the
projection of \(v\) on its span is a nonzero weight. Its pairings
with the simple roots are integers, and some generating \(z_i\) lies
in this component with pairing one. Move the weight into the dominant
chamber. Its pairing with the highest root is at most one, so it is the
fundamental weight of a node with highest-root coefficient one. These
are the minuscule weights. Their squared norms are as follows, with
roots of squared length two. The classical entries also follow directly
from their coordinate models. For \(E_6,E_7\) they are the corresponding
diagonal entries of the inverse Cartan matrix.
[Minuscule weights, MIT lecture notes](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf)

| Component | Possible squared norms |
|---|---|
| \(A_s\) | \(j(s+1-j)/(s+1)\), \(1\le j\le s\) |
| \(D_s\), \(s\ge4\) | \(1,\ s/4\) |
| \(E_6\) | \(4/3\) |
| \(E_7\) | \(3/2\) |
| \(E_8\) | no nonzero minuscule weight |

Each entry is at most half the rank of the component, and the inequality
is strict unless the component is \(A_1\). If \(L\) has rank eight,
the squared norms sum to \(\|v\|^2=4\), so every component is \(A_1\).
Each component contributes one height-one root, possibly repeated among
the \(z_i\). The eight distinct residual vectors \(x_i\) therefore have
squared norm seven and pairwise inner product \(-1\). Delete the constant
column from the Sylvester matrix of order eight. Its rows realize this
Gram matrix in seven signs, giving the required factor for all rows.

It remains to handle rank seven. The projection of \(\operatorname{span}L\)
onto the first seven coordinates is an isomorphism. Write its graph as
\((x,u\cdot x)\), where \(x_i\cdot u=1\) for every \(i\). Put \(h=\|u\|^2\)
and \(s=\|\operatorname{proj}_{\operatorname{span}L}v\|^2\). Projecting
off the normal \((-u,1)\) gives \(s=4h/(1+h)\). On the other hand (1) gives
\((N-7r)h\le N-r\le Nh\). Consequently,

\[
 2-\frac{2r}{2N-r}\ \le\ s\ \le\ 2+\frac{6r}{N-4r}.
\tag{3}
\]

At total rank seven the neighboring possible sums in the table are
\(59/30<2<25/12\). Here is the complete small arithmetic check. Start
with \(V_0=\{0\}\), write \(P_j\) for the union of the table entries at
rank \(j\), and form \(V_h=\bigcup_{j=1}^h(P_j+V_{h-j})\). The following
exact Python calculation replays both extrema.

~~~python
from fractions import Fraction as F

P = {s: {F(j * (s + 1 - j), s + 1) for j in range(1, s + 1)}
     for s in range(1, 8)}
for s in range(4, 8):
    P[s].update([F(1), F(s, 4)])
P[6].add(F(4, 3))
P[7].add(F(3, 2))
V = [{F(0)}]
for h in range(1, 8):
    V.append({a + b for j in range(1, h + 1) for a in P[j] for b in V[h-j]})
assert max(a for a in V[7] if a < 2) == F(59, 30)
assert min(a for a in V[7] if a > 2) == F(25, 12)
~~~

For \(N>76r\), (3) lies strictly inside that gap, so \(s=2\) and
\(\|u\|=1\). Appending the constant column of signs again removes one
unit projection from the Gram factor. The six-column theorem applies,
and undoing the initial switches completes the proof.
