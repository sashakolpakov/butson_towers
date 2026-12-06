# A dyadic Miyamoto construction for odd prime powers

Write an odd prime power as \(q=1+2^v t\), with \(t\) odd. Suppose the
two packet operations in the [short-interval paper](../../manuscripts/hadamard_orders_in_short_intervals.tex)
give length \(t\) at width \(2^w\), starting with the width-two, length-one
packet and allowing direct sums to raise the width. Then there is an ordinary
real Hadamard matrix of order
\[
                     4q\,2^{\max(0,w-v)}.                         \tag{1}
\]
The input packet may have nonsymmetric coefficients. The construction applies
to both residue classes of \(q\) modulo four. At width \(D=1\) the array below
recovers the ordinary Miyamoto implication from an order-\(q-1\) Hadamard
matrix. The dyadic extension uses a property of the packet's individual
tiles. We state the condition first so that it can be checked for other inputs.
[Miyamoto (1991)](https://doi.org/10.1016/0097-3165(91)90008-5) ·
[Seberry and Yamada, Theorem 34 and Corollary 35](https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf#page=30)

## Two ordinary sign matrices

Let \(D\) admit a real Hadamard matrix \(B\), put \(h=(q-1)/2\), and
write \(P=I_{2h}\otimes B\). Suppose \(K\) is an ordinary Hadamard matrix
of order \(2hD\) for which
\[
                         K'=P K^{\mathsf T}P/D                     \tag{2}
\]
has sign entries. Orthogonality gives \(K'K'^{\mathsf T}=2hD I\).
The matrix
\[
             Z=\begin{pmatrix}P&K\\-K'&P\end{pmatrix}
\]
has Gram \(qD I\). Indeed its upper off-diagonal block is
\(-P K'^{\mathsf T}+K P^{\mathsf T}=0\), by (2).
For the symmetric Walsh matrix \(B\) a sufficient tile condition is
that **each** \(D\)-square tile of \(K\) is a signed permutation matrix
times \(B\). If the tile is \(M B\), its contribution to the transposed
position of \(K'\) is \(B(M B)^{\mathsf T}B/D=M^{\mathsf T}B\), again a
sign tile. Ordinary orthogonality alone need not give this entry test.

## The field and the border

We give the scalar matrices explicitly. On the subgroup \(R\) of nonzero
squares in \(\mathbb F_q\), let \(\chi\) denote the quadratic character
with \(\chi(0)=0\). Choose a nonsquare \(\gamma\), taking \(\gamma=-1\)
if \(q\equiv3\pmod4\). Set
\[
 A_{xy}=\chi(x-y),\quad T_{xy}=\chi(x-\gamma y),\quad
 S_{xy}=\mathbf 1_{xy=1}.
\]
Use the following choices of \(U_1,U_2\), the index \(j\) of the
one with holes, and the permutation \(F\) occupying its holes.

| \(q\bmod4\) | \(U_1\) | \(U_2\) | \(j\) | \(F\) |
|---|---|---|---|---|
| 1 | \(-A\) | \(TS\) | 1 | \(I_h\) |
| 3 | \(-T\) | \(AS\) | 2 | \(S\) |

Both matrices are symmetric and they commute. Indeed \(A,T\) are
convolutions on the abelian group \(R\), and for any such convolution
\(L\), inversion gives \(SLS=L^{\mathsf T}\). The first matrix in each
row of the table is a symmetric convolution. The row sums of \(U_1,U_2\)
are respectively one and zero. To see this, the row sum of \(A\) is
\((-1-\chi(-1))/2\), by substituting the indicator of squares in
\(\sum_{y\in R}\chi(1-y)\). The row sums of \(A,T\) add to \(-1\).
Finally
\[
                    U_1U_1^{\mathsf T}+U_2U_2^{\mathsf T}=qI_h-2J_h .
\]
Summing the two character products runs through all nonzero field elements.
With zero included the diagonal sum is \(q-1\), and each off-diagonal sum
is \(-1\) by the bijection \(z\mapsto(x-z)/(y-z)\) away from its pole.
Deleting zero subtracts one in both cases.
[Field blocks and the character sums](amicable_prime_power_lift.md#two-matrices-from-the-field)

Here are four explicit signed permutation matrices. Number the four
coordinates by \(0,1,2,3\). Set \(E_1=I_4\) and take
\[
 E_2=\begin{pmatrix}0&-1&0&0\\1&0&0&0\\0&0&0&-1\\0&0&1&0\end{pmatrix},
 \qquad
 E_3=\begin{pmatrix}0&0&-1&0\\0&0&0&1\\1&0&0&0\\0&-1&0&0\end{pmatrix},
 \qquad E_4=E_2 E_3 .
\]
Their supports partition the square. The last three square to \(-I_4\)
and anticommute. Thus for \(L=\sum_i E_i\), \(C=L-2I_4\),
\[
             LL^{\mathsf T}=CC^{\mathsf T}=4I_4,\qquad
                         LC^{\mathsf T}=-2C .
\]
For the order of indices (sheet, field index, internal coordinate), put
\[
 \begin{split}
 U&=(E_1\otimes U_1+E_2\otimes U_2)\otimes B,\\
 V&=(E_j\otimes I_{hD})\, Z\,(I_4\otimes F\otimes I_D).
 \end{split}
\]
The two halves of \(Z\) correspond to sheets \(0,1\) and \(2,3\).
In the two diagonal quadrants \(V\) fills exactly the missing
\(F\)-positions in the sheet blocks indexed by \(E_j\). This follows
from the diagonal \(P=I_2\otimes I_h\otimes B\) in \(Z\).
In the two off-diagonal quadrants \(V\) is full and \(U\) vanishes.
Thus \(U+V\) and \(U-V\) have sign entries everywhere. Also
\[
 UU^{\mathsf T}=D I_4\otimes(qI_h-2J_h)\otimes I_D,\qquad
 VV^{\mathsf T}=qD I_{4hD}.
\]
The first identity uses the commutation of \(U_1,U_2\) and the
skew-symmetry of \(E_2\).

With \(e=\mathbf1_h\), put \(G=C\otimes(e^{\mathsf T}\otimes B)\) and
\(G'=C\otimes(e\otimes B)\). The required order-\(4Dq\) matrix is
\[
 \begin{pmatrix}
 L\otimes B&G&G\\
 G'&U+V&U-V\\
 G'&U-V&U+V
 \end{pmatrix}.                                                   \tag{3}
\]
All borders are sign matrices. The top block of the row Gram is
\(4D(1+2h)I\). Its cross-blocks vanish by the row sums of the two field
matrices and \(LC^{\mathsf T}+2C=0\). In the bottom two block rows the
border contributes \(4D I_4\otimes J_h\otimes I_D\). The remaining
contribution is \(2UU^{\mathsf T}+2VV^{\mathsf T}\) on the diagonal
and \(2UU^{\mathsf T}-2VV^{\mathsf T}\) off it. This proves the row
Gram is \(4DqI\). Squareness gives the same column Gram.

## Splitting the Walsh blocks

A packet of width \(2^w\) has two colour classes of \(2^{w-1}\)
indices. Within each tap, the entries from a specified row colour to
a specified column colour form a signed permutation. We can construct the
packets in the theorem so that every one of these permutations preserves
the partitions by initial bits of a common binary labelling on the colour
classes. A permutation preserves such a partition if it takes each
set of strings sharing a prefix of a given length onto another such set.

For the width-two seed the labels have length zero. Prepending a copy
label gives the assertion for direct sums. For a packet product, each
tap fixes the intermediate colour. Its permutation is a composition
of the two permutations for the chosen colours. Align the two colour
classes by the agreed binary labels before forming the product.

For the length \(2a+b\) operation, write the exterior and middle
indices as \((\alpha,x)\), \((\beta,y)\), with colours \(\alpha,\beta\).
In the output the colour is \(c=\alpha+\beta\pmod2\). Within this colour
use the label \((u,\alpha,x,y)\), where \(u\) is the new block bit.
At an exterior tap \(u\) and \(\beta\) stay fixed. For target colour
\(c'\), the new \(\alpha\) is \(\alpha+c+c'\). The map on \(x\)
is a conditioned exterior permutation and \(y\) stays fixed. The
length-one connector can be the direct sum of the width-two seed with
identity action on its internal labels. At a middle tap \(u\) flips,
\(\alpha,x\) stay fixed and \(y\) undergoes a conditioned middle
permutation. These maps and their inverses preserve every prefix
partition. In particular the transposed blocks at reversed taps have
the same property. This proves the assertion for the stated grammar.

Raise the packet width to \(k=2^{\max(v,w)}\) by direct sums if needed,
and set \(s=k/2\), \(D=k/2^v\). Perform the usual cyclic evaluation at
length \(t\) followed by Walsh spreading on each of the two colours.
This gives a Hadamard matrix \(K\) of order \(kt=D(q-1)\). Each original
\(s\)-square block is \(M W_s\) for a signed permutation \(M\) preserving
all the prefix partitions, where \(W_s(x,y)=(-1)^{x\cdot y}\).
Divide the rows and columns of this block by their prefixes of length
\(\log_2(s/D)=v-1\). For fixed row prefix, the permutation sends all row
labels into a single prefix and permutes their \(\log_2 D\) trailing bits.
For fixed column prefix the leading bits in the Walsh exponent now
give a constant sign. The trailing bits give a permuted \(W_D\), and
the row signs of \(M\) carry through. Each new tile therefore has the
form required after (2). Taking \(B=W_D\) proves (1).

For a width bound \(2^{T(X)}\) valid for all odd lengths through \(X\),
a fixed \(j\ge1\) and \(T(X)\ge j+2\), every prime \(q\le X\) with
\(q\equiv1\pmod{2^{j+2}}\) admits order \(2^{T(X)-j}q\), by doubling
(1) if needed. For fixed \(j\) this progression contains a proportion
tending to \(2^{-(j+1)}\) of primes, by the prime number theorem in
arithmetic progressions. The exponent in this conclusion still depends
on the packet width bound.

The same saving can be counted at a prescribed output exponent. Fix an
odd modulus \(M\), a unit \(a\bmod M\), and \(0<\epsilon<13/30\).
Take \(T=\max(2,\lceil C3^{\log^*(2X)}\rceil)\) large enough for all
packet lengths up to \(2X\). For \(0\le j\le T-2\), all primes satisfying
\[
      X<p\le X+H,\qquad p\equiv a\bmod M,\qquad
      p\equiv1\bmod 2^{T-j}
\]
give an ordinary Hadamard matrix of order \(2^{2+j}p\), by (1) and
doubling. Uniformly for \(X^{17/30+\epsilon}\le H\le X\), the number
of primes in this sufficient class is
\[
       (1+o_{M,\epsilon}(1))\,
       \frac{H}{\varphi(M)\,2^{T-j-1}\log X}.
\]
In particular \(j=0\) supplies prime odd parts at the exact order
\(4p\) in every reduced class modulo a fixed odd modulus, including
classes that obstruct both direct Paley tests. The denominator counts
one specified progression and gives a lower bound for the number of
orders certified.

Indeed the two congruences determine a reduced class modulo
\(Q=M2^{T-j}=X^{o(1)}\). Every conductor dividing \(Q\) has its prime
factors in the fixed set of divisors of \(2M\). Baker and Zhao's
Lemma 11 therefore gives a zero-free strip of width
\(\gg_M(\log X)^{-4/5}\) up to height \(X^2\), uniformly here.
This width times \(\log X\) tends to infinity. In the last clause of
Chen, Gupta and Li's Corollary 1.4, choose a fixed positive exponent
smaller than \(\epsilon/2\). Both the term with \(X^{1/2}Q^{1/6}\)
and the term with \(X^{17/30}\), with that exponent added, are
\(o(H/\varphi(Q))\). Their prime number theorem in short intervals
now applies. Higher prime powers contribute \(O(\sqrt X\log^2 X)\)
to the von Mangoldt sum, which is \(o(H/\varphi(Q))\). Division by
\(\log X\) gives the stated count.
[Earlier prime-index count](miyamoto_williamson_coverage.md#prime-indices-from-the-short-interval-paper) ·
[Baker and Zhao, Lemma 11](https://arxiv.org/pdf/1412.0574#page=7) ·
[Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem4)

At \(j=0\) the lower count stays of order
\(H/(2^T\log X)\) after removing the seeds and completed-matrix products
of *New Hadamard orders via multiplicative functions*, even with the Scarpis
orders included. Choose four distinct odd primes not dividing \(M\).
At the first two impose \(4p\equiv1\) and at the other two impose
\(2p\equiv1\). These four extra reduced congruences change the
preceding estimate by a fixed factor. They give \(4p-1\) and
\(2p-1\) two distinct prime divisors each, ruling out both direct
Paley parameters. A seed carrying the fixed factor 631 would require
\(p=631\). A positive-stage plain seed has odd index
\((Q+1)Q^h/2\) with \(Q\equiv1\bmod4\) a prime power and \(h\ge1\),
which is composite. At two-adic valuation two every output of the
completed-matrix products must already be a seed. Finally
\(4p=Q(Q+1)\) for an odd prime power \(Q\) forces \(Q=p=3\).
Finite seed lists discard only finitely many primes. A fixed finite list
of geometric sequences of orders with ratios greater than one discards
at most \(O(\log X)\) further primes through \(2X\), negligible here. This comparison
is with the named rules of that paper. At \(j=0\) the construction
itself is classical Miyamoto once \(H(p-1)\) is supplied.
[Seed and product rules in the comparison](scarpis_extension.md)

## An arbitrary ordinary donor

From any ordinary Hadamard matrix \(A\) of order \(d(q-1)\) for dyadic
\(d\), formula (3) gives order \(4d^2q\) without assuming any packet
structure. Here take \(D=d^2\), index the points in a fibre by
\((u,v)\in\mathbb F_2^{\log_2 d}\times\mathbb F_2^{\log_2 d}\), and set
\[
 W_{uv}=d^{-1/2}(-1)^{u\cdot v},\qquad
 M_{(u,v),(x,z)}=d^{-1/2}(-1)^{v\cdot x}\mathbf1_{z=x+u}.
\]
The matrix \(M\) is orthogonal by disjointness in \(u\) and Walsh
orthogonality in \(v\). Set \(M_0=I_{q-1}\otimes M\),
\(K(A)=\sqrt d M_0(A\otimes I_d)\), and \(B=dM(I_d\otimes W)\).
Their entries are signs. In macro tile \(i,j\) the first matrix has entries
\((-1)^{v\cdot(z+u)} A_{(i,z+u),(j,y)}\) at internal row \((u,v)\)
and column \((y,z)\). The entries of \(B\) there have sign
\((-1)^{v\cdot y+(y+u)\cdot z}\). Both Grams have the required scales.
Since \(W=W^{\mathsf T}=W^{-1}\), cancellation in (2) gives precisely
\(K'=K(A^{\mathsf T})\). This uses the Walsh change of basis in the
[amicable construction](amicable_prime_power_lift.md#starting-with-a-symmetric-hadamard-matrix).

In terms of the least exponent \(\tau\) for ordinary matrices, this
says \(\tau(q)\le 2+2(\tau(t)-v)_+\) when \(q-1=2^v t\) with \(t\)
odd. Take \(d=2^{(\tau(t)-v)_+}\), doubling the starting matrix if
necessary. The unrestricted input uses the ordinary exponent of
\(t\). Formula (1) instead uses a packet at \(t\) and incurs only
one output doubling for each input bit left over.

The square cost is sharp for a *universal linear encoding of an arbitrary
tile* in this two-donor mechanism. Suppose a \(D\)-square sign tile
depends linearly on \(d^2\) independent signs, all used, and its conjugate
transpose as in (2) has sign entries for every assignment. A real linear
form taking only the values \(\pm1\) on the sign cube is a single signed
coordinate. This follows by expanding its square and comparing the terms
of degree two. Hence the coefficient matrices of the \(d^2\) symbols are
disjoint sign supports, both before and after the change. Every nonzero
support survives the invertible change, so its image has an entry of
absolute value one. That entry was obtained by dividing a signed sum on
the original support by \(D\). Each such support therefore has size at
least \(D\), which gives \(D^2\ge d^2D\). The packet proof avoids this
restriction because the signs in an individual donor tile are related.

[Exact matrix checks on both axes](../tests/test_dyadic_miyamoto_lift.py)

## Multiplication and a second application of the construction

There is more structure in (3) when \(B=W_D\) and the input tiles
have the form \(M W_D\) from the packet proof. Remove the common right
factor \(W_D\) from each output tile. Every resulting tile is a signed
permutation of the \(D\) coordinates preserving all the binary prefix
partitions. Indeed (3) uses only \(\pm B\), tiles of \(K\), and tiles of
\(K'\), with an overall sign. Their permutations are the identity,
an input permutation or its inverse. The \(U\)- and \(V\)-terms never
occupy the same tile. Formula (2) transposes the tile indices.

In general write \(A=(A_{ij})\) for an \(l\)-by-\(l\) array of such
signed permutations with \(AA^{\mathsf T}=lI_{lD}\), where the Gram
uses ordinary block multiplication. Right multiplication by
\(I_l\otimes W_D\) gives an ordinary Hadamard matrix of order \(lD\).
The array extracted from (3) has \(l=4q\). Moreover its columns can
be paired so that in every block row the two tiles of a pair agree up
to an overall sign. Pair the corresponding columns in the two core
blocks. The two border incidences there agree, and each core tile comes
entirely from \(U\) or entirely from \(V\). The four remaining border
columns can be paired arbitrarily since all their tiles are \(\pm I_D\).

Suppose \(A\) has this pairing, and let \(B_{st}\) now denote the
tiles of a second such orthogonal array of even base order \(b\) and
the same tile size \(D\). Pair the columns of \(A\) consecutively,
and write
\[
 P_{ij}=(A_{i,2j}+A_{i,2j+1})/2,\qquad
 N_{ij}=(A_{i,2j}-A_{i,2j+1})/2 .
\]
Exactly one of \(P_{ij},N_{ij}\) is nonzero. For \(0\le s<b/2\)
form the array
\[
       C_{(i,s),(j,t)}=P_{ij}B_{s,t}+N_{ij}B_{s+b/2,t}.
\]
Each entry is a signed permutation preserving the same partitions.
In the row Gram, summing first over \(t\) cancels all mixed terms.
The rest is \(b\delta_{ss'}\sum_j(P_{ij}P_{i'j}^{\mathsf T}
+N_{ij}N_{i'j}^{\mathsf T})=(lb/2)\delta_{ss'}\delta_{ii'}I_D\).
Thus the new base order is \(lb/2\). A column pairing of the second
array survives by pairing the same \(t\)'s at every \(j\). This is the
paired-column product for ordinary matrices applied to signed
permutations in their displayed multiplication order.
[Classical product, Agayan and Sarukhanyan](https://documents.uow.edu.au/~jennie/WEBPDF/175_1992.pdf#page=13)

In particular let \(m=\prod_{i=1}^r q_i\) with \(r\ge1\) and any odd
prime powers \(q_i\), allowing repetitions. Write \(q_i-1=2^{v_i}t_i\)
and take a packet for \(t_i\) of width \(2^{w_i}\) from the stated
grammar. Set
\[
            g=\max_i (w_i-v_i)_+,\qquad x_+=\max(0,x).
\]
There is an array of base order \(2^{r+1}m\) and tile size \(2^g\)
with the pairing and all the prefix partitions. To put the individual
arrays at the common tile size use direct sums of copies of **each
tile**, with the copy label first. The paired-column formula now
applies \(r-1\) times. In particular
\[
                       \tau(m)\le r+1+g .                           \tag{4}
\]
Here \(\tau(m)\) is the least exponent giving an ordinary real
Hadamard matrix of order \(2^{\tau(m)}m\). Only the largest remaining
packet cost enters (4). The separate term \(r+1\) counts the factors.
Taking the \(q_i\) to be the full prime powers in \(m\) makes \(r\)
the number of distinct prime divisors.

The arrays can also serve as inputs to (3). To double a base order
and halve a tile size \(D\ge2\), cut each \(M W_D\) by the first row
and column bit. Each subtile is again a signed permutation times
\(W_{D/2}\), by the prefix argument above. After \(D\) reaches one
ordinary Sylvester doubling gives any further doubling of the base.
Consequently, if \(p=1+2^v m\) is itself a prime power and \(v\ge r+1\),
there is a paired array for base \(4p\) with log tile size at most
\((g+r+1-v)_+\). This conclusion can be used again at the next step.

For example, consider any chain of odd prime powers
\(p_{i+1}=1+2^{v_i}p_i\) with \(v_i\ge2\). Start with a paired
array at base \(4p_0\) of tile size \(2^g\). The terminal prime
power \(p_k\) has such an array with log tile size at most
\((g-\sum_{i<k}(v_i-2))_+\), by induction. When the sum reaches
\(g\) this gives \(H(4p_k)\). The assertion takes a given chain
as input. It requires no assumption on the distribution of chains.

## Regrouping when the predecessor has fewer factors of two

The construction also accepts predecessors at a larger base order
than \(q-1\). A direct application of the arbitrary-donor argument
would square the entire excess, including the existing tile size.
The following computation shows that only the excess in the **base**
has to be squared.

Let \(B\) be any Hadamard matrix of order \(D\). Suppose a sign
matrix \(A\) of order \(d(q-1)D\) is Hadamard, \(d\) is a power
of two, and each of its \(D\)-square tiles \(X\) has a sign dual
\(\Phi_B(X)=B X^{\mathsf T} B/D\). Then there is an ordinary
Hadamard matrix of order \(4d^2Dq\). Its individual \(D\)-square
tiles are signed copies of \(B\), of old tiles, or of their duals.
Thus signed permutations times \(W_D\) persist at their original
tile size if that was the input. The output at this tile size also
has the column pairing described above. For the enlarged border,
every fine tile is a signed copy of \(B\).

To verify the assertion, group the old tiles \(d\) at a time on both
axes. For one such \(d\)-by-\(d\) group \(X=(X_{ab})\), let \(E(X)\)
have entries that are themselves \(D\)-square blocks, given by
\[
 E(X)_{(u,v),(y,z)}=(-1)^{v\cdot(z+u)}X_{z+u,y},
 \qquad u,v,y,z\in\mathbb F_2^{\log_2 d}.
\]
Use this formula separately on each group. This is the preceding
orthogonal change of basis tensored with \(I_D\), after moving the
internal index to the end. It multiplies the row Gram scale by \(d\).
Take the new filling matrix \(B'=B_d\otimes B\), where \(B_d\)
is the order-\(d^2\) sign matrix of the preceding construction.
Then
\[
          \Phi_{B'}(E(X))=E\big((\Phi_B(X_{ba}))_{a,b}\big).
\]
Indeed expand \(E(X)=\sum_{a,b}E(e_{ab})\otimes X_{ab}\)
in the scalar matrix units \(e_{ab}\). We have
\(\Phi_{B_d}(E(e_{ab}))=E(e_{ba})\) by the same linear
identity used in (2). The tensor factors give the displayed formula.
Both fillings therefore have signs. Apply (3) with tile size \(d^2D\).
At that size its new tiles also have sign duals since
\(\Phi_{B'}^2\) is the identity and \(\Phi_{B'}(B')=B'\).
At the original size \(D\) the entry formula gives the claimed
fine tiles directly.
[Independent tile and full-matrix checks](../tests/test_dual_tile_regrouping.py)

For the product \(m\) in (4), if \(p=1+2^v m\) is a prime power with
\(v<r+1\), put \(d=2^{r+1-v}\) and \(D=2^g\). The result is
\[
                       \tau(p)\le 2+g+2(r+1-v).
\]
Together the two cases give a construction on either side of the
valuation threshold, including \(p\equiv3\bmod4\). In that last
class, for \(p>3\), equation (3) cannot reach order \(4p\) at
\(D=1\). It would require an ordinary Hadamard matrix at \(p-1>2\),
which is two modulo four.

There is an elementary limit on recovering another factor of two
by the same column-pair product. Suppose the base order is \(2a>2\)
with \(a\) odd, and two block columns agree up to a sign in each
block row. Their inner product forces exactly \(a\) of those signs
to be positive. Orthogonality of both columns to any third column,
followed by addition and division by two, gives a zero sum of \(a\)
signed permutation matrices on these rows. Modulo two, each summand
sends the all-ones vector to itself, contradicting the oddness of
\(a\). This holds at every tile size. An argument for general
existence at \(4m\) will need a different step at this point.
