# Few failed pairs with prescribed singular values

For every sufficiently large multiple of four \(n\), there is a real
sign square \(X\) of rank \(n-o(n)\) with at least
\(c(\log n)^3/\log\log n\) singular values exactly \(\sqrt n\), for
an absolute \(c>0\). On each axis of this same square a uniform
distinct pair has nonzero inner product with probability
\[
                   O\!\left(\frac{(\log n)^{10}}
                               {n(\log\log n)^2}\right).
\]
At orders \(4\bmod8\) even one such singular value excludes a failing
square with exactly \(n\) failed pairs across the two axes.
[Rank and the stopping probability](gram_rank_pair_probability.md#equality-and-the-stopping-probability)

## Spatial copies

Write \(x=\log n\), \(R=x^5/\log x\). Use the
[compatible Hadamard blocks](crt_pair_probability.md) at widths
\(\sqrt n\le w\le n\) divisible by four. For a parameter \(D\)
equal to \(R\) or of order \(x^2\), apply the prime and tuning-factor
choice there with target \(w/(4D)\). It gives pairwise coprime fourth
powers \(p_i\), including \(p_1=81\), with product
\(L\asymp w/(4D)\), sum \(Q=O(R)\), and \(O(x/\log x)\) factors.
Each physical copy of type \(i\) has width \(4L/p_i\). Give each
type its prescribed CRT count in \((p_i,2p_i]\), then assign the
remaining width to type 1. The initial width is \(O(Lx/\log x)=o(w)\)
and the remainder is divisible by \(4L\). Type 1 has \(\Theta(D)\)
copies, each of width \(\asymp w/D\).

Let \(\pi_i\) be the fraction of labels of type \(i\). The counts
give \(\sum_i\pi_i p_i=O(1+Q/D)\). For rows of types \(i,l\) a
column copy of type \(j\) can contribute only if the row labels agree
on the common spatial coordinates. The fraction of label pairs
passing the test is at most \(p_i p_l p_j/(4L)\), independently of
the copy of type \(j\). Summing over types, the number of ordered
pairs, including equal labels, that can receive a contribution from
any copy is at most
\[
                        CwDR(1+R/D)^2 .                         \tag{1}
\]
This still bounds the count when summation is restricted to any
union of whole copies, even if the union depends on the pair. The
column bound is identical and copy-dependent overall signs preserve
the test. [Coordinate contraction](crt_pair_probability.md#assembling-the-square)

## Separating successive replacements

Take \(h=6c_0\), where \(c_0\) is the smallest power of two exceeding
\(2\log n\). At width \(n\) use \(D=R\) and the
[invertible copy signs](crt_pair_rank.md#exact-rank). Select \(h\)
copies of type 1, of common spatial width \(s_1\asymp n/R\) and
label set \(S_1\). Set the square on these copies temporarily to zero.
Across its boundary the entries are independent of the selected copy
because a block between different copies has positive copy sign.

In the interior use \(D=h^2\). Put \(m=n/4\),
\(t=\lceil\sqrt m\rceil\), and \(g=\lfloor R/h^3\rfloor\).
Starting with \(S_1\), take a single type-1 copy at width
\(s_j=|S_j|\) for the next set \(S_{j+1}\). Stop before its width
would fall below \(4tg\). Thus \(s_{j+1}\asymp s_j/h^2\) and the
final width is \(4tg\le s_d=O(tg h^2)\). The first width exceeds
\(4tg\) for large \(n\) and each reduction at least halves the width.
There are fewer than \(2\log n\) levels.

Divide the \(h\) copy labels into \(c_0\) groups of six. Give each
nonterminal interior level a distinct nonconstant Walsh row of length
\(c_0\), extended to a sign word \(v_j\) by repeating each entry six
times. On \(S_j\times S_j\) use the spatial square from (1), with
the block \(S_{j+1}\times S_{j+1}\) removed. Tensor this partially
filled matrix with \(v_jv_j^{\mathsf T}\) on the copy indices. The
next level fills the removed block. At the last level we use signs
in \(h\)-by-\(h\) blocks in which every six-by-six subblock has
zero row and column sums.

In either Gram all cross terms between levels vanish. For distinct
interior levels the sum over copy labels contains
\(v_i^{\mathsf T}v_j=0\). At the outer boundary it is against the
constant word. Each terminal subblock kills every word constant on
the six-label groups, on both sides. In its own Gram a nonterminal
level sums over all spatial copies or all except the removed copies,
depending on the row pair. Thus (1) bounds its support, with a
factor \(h^2\) for the replicated interior labels.

## Installing the singular values

Write \(u=(1,-1,0,0,0,0)^{\mathsf T}\). There are symmetric
six-by-six sign matrices \(T_e\), \(e\in\{0,1,-1\}\), with zero row
and column sums and \(T_e u=2eu\). For \(T_0\) take the outer product
of \((1,1,1,-1,-1,-1)\) with itself. For \(T_{\pm1}\) put
\(\pm K\) in the first two-by-two block, where
\(K=\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)\).
The two upper-right rows are both \((1,1,-1,-1)\). Transpose them
for the lower-left block. The bottom four-by-four block is
\(\left(\begin{smallmatrix}-J_2&K\\K&J_2\end{smallmatrix}\right)\),
where \(J_2\) is all ones.

By Lagrange's four-square theorem choose an integer quaternion of
norm squared \(m\). Its left multiplication matrix \(M\) satisfies
\(MM^{\mathsf T}=mI_4\), and every entry has magnitude at most
\(t\). On \(4t\) spatial labels realize \(M\) on the four normalized
indicators of disjoint groups of size \(t\). For entry \(M_{ij}\)
take a ternary circulant whose first row contains \(|M_{ij}|\)
copies of its sign and zeros elsewhere. Both its row and column sums
are \(M_{ij}\), so the four-dimensional space is invariant for the
resulting array and its transpose.

Place \(g\) disjoint copies of this array in a ternary square \(V\)
on \(S_d\), with zeros elsewhere. At a spatial entry \(e=V_{ij}\),
fill every diagonal six-by-six copy block with \(T_e\) and every
other six-by-six block with \(T_0\). On the first-pair difference
in any one group of six the terminal matrix acts as \(2V\) in space,
and its transpose as \(2V^{\mathsf T}\). Earlier levels kill these
differences. Thus the full square has \(4c_0g\) mutually orthogonal
directions on which \(XX^{\mathsf T}\) acts as \(4mI=nI\).
Their number is \(\gg R/h^2\gg x^3/\log x\).

## Counting both axes

The root costs \(O(nR^2)\) ordered pairs by (1). The interior levels
cost at most \(O(h^2(R^3/h^2)\sum_{j<d}s_j)=O(R^3s_1)=O(nR^2)\),
since \(h^2\ll R\) and the widths decrease geometrically. Even
counting every terminal pair costs only
\(O(h^2s_d^2)=O(t^2g^2h^6)=O(nR^2)\). Division by the number of
ordered distinct pairs proves the probability bound on each axis.
Only a square of side \(hs_1=o(n)\) changed in the original invertible
matrix, giving rank at least \(n-hs_1\).

This explicit construction still has repeated rows. At a nonterminal
spatial position inside the selected outer copies, labels in one group
of six have identical rows. The construction proves simultaneous
control of exact singular values and Gram support at every admissible
order. The estimate for a law that reaches the stopping threshold
remains open.
