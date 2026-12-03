# A smaller set of inner products suffices for the Hadamard pair test

Let $X$ be a square sign matrix of order $n$, with $4\mid n$ and $n\ge16$. Choose rows or columns with equal probability, then a uniform unordered pair on the chosen axis. Record the pair if its ordinary inner product $s$ satisfies

```math
 s\ne0\quad\text{and}\quad
 \bigl(s\equiv0\pmod4\ \text{ or }\ s^2<4n\bigr).
```

**Every non-Hadamard square has at least $n$ recorded pairs across the two axes**. Thus one can discard every pair with $s\equiv2\pmod4$ and $|s|\ge2\sqrt n$ without changing the sufficient probability bound. For any distribution on the square, let $p$ be the probability that the pair is recorded, including the randomness of the square. Then

```math
 \Pr(XX^{\mathsf T}=nI)\ \ge\ 1-(n-1)p .
```

In particular, $p<1/(n-1)$ at a specified order certifies existence there. A broad upper estimate on $p$ for a constructive law is still needed. The conclusion certifies the sampled square itself. The proof does not require a rank or symmetry assumption.

## Counts on one axis

Color a sign word by the parity of its number of negative entries. Two words of different colors have inner product $2\bmod4$. Words of the same color have inner product $0\bmod4$. This follows by writing $s=n-2d$, where $d$ is Hamming distance. In particular every nonorthogonal pair of the same color is recorded. An unrecorded pair of different colors has squared normalized inner product at least $4/n=1/L$, where $L=n/4$. We normalize each word to length one in the following count.

Suppose both colors occur on one axis and $E$ pairs there are recorded. Then $E\ge n-2L$. If every pair across the two colors is recorded, their number alone is at least $n-1$. Otherwise retain the endpoints of one unrecorded cross-color pair and delete one endpoint of each recorded pair, always preserving the two retained words. At least $n-E$ words survive. Each color class among the survivors is orthonormal. Fix a survivor of the opposite color. Each member of the orthonormal class contributes at least $1/L$ to the sum of its squared projections, which is at most one by Bessel's inequality. There are at most $L$ survivors of each color, as required.

We also need a count for the neighbors of a single word $v$ across the two colors. Suppose $v$ has $d$ unrecorded neighbors on the opposite side. Join two of those neighbors whenever their pair is recorded. An independent set is orthonormal and has size at most $L$ by the same projection argument. This graph has at least $2d-3L$ edges. Indeed, in a uniformly random ordering, the vertices earlier than all their neighbors form an independent set. Thus $\sum_i 1/(1+h_i)\le L$ for their degrees $h_i$. For every nonnegative integer $h$ one has $h/2\ge 2-3/(1+h)$, since $(h-1)(h-2)\ge0$. Summing proves the edge bound.

## Using both axes

If both colors occur on both axes, the first count gives at least $2(n-2L)=n$ recorded pairs. If each axis is monochromatic, every nonorthogonal pair is recorded. For completeness, a non-Hadamard sign square always has at least $n$ nonorthogonal pairs in total. Let $r,c$ count the rows and columns with a nonorthogonal partner. The $n-c$ clean columns are orthogonal of norm $\sqrt n$. The projection onto their perpendicular space has constant diagonal $c/n$. Every nonzero vector in that space therefore has at least $n/c$ nonzero coordinates, by Cauchy–Schwarz. Every nonzero column of $XX^{\mathsf T}-nI$ lies in that space, with its nonzeros indexing the partners of one row. Thus twice the row count is at least $rn/c$. The column bound is $cn/r$ by transposition. Adding the bounds proves the claim.

It remains to consider a mixed axis and a monochromatic axis. On the mixed axis let $x\le y=n-x$ be the color class sizes. The total number of negative entries can be counted by rows or by columns. A monochromatic axis gives an even total since $n$ is even. Hence $x$ is even and $x\ge2$.

Write $C$ for the number of recorded cross-color pairs on the mixed axis, $e_y$ for the number recorded within the larger class, and $E_h$ for the count on the monochromatic axis. For each word of the smaller class apply the neighbor count, then average over those $x$ words. Their average number of unrecorded neighbors is $y-C/x$, giving

```math
 e_y\ \ge\ 2y-2C/x-3L .
```

If $x=2$, already $e_y+C\ge2y-3L=5n/4-4\ge n$. Otherwise $x\ge4$. The row and column Gram defects have equal squared Frobenius norms, by cyclicity of the trace. Their diagonals vanish. On the monochromatic axis all nonorthogonal pairs are counted and each squared inner product is at most $n^2$. On the mixed axis each of the $xy-C$ unrecorded cross pairs contributes at least $4n=n^2/L$. It follows that $E_h\ge(xy-C)/L$. Since $1-2/x-1/L\ge0$,

```math
 e_y+C+E_h\ \ge\ 2y-3L+xy/L
   =5n/4+2x(1-2x/n)\ \ge\ n .
```

This completes the deterministic proof. Averaging uses the identity $n(n-1)p=\mathbb E(E_r+E_c)$ for the recorded row and column counts $E_r,E_c$.
