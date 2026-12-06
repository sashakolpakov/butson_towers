# A lattice test for the missing skew corner

Let \(n=Tg+\ell\), where \(T\) is odd and both \(g\) and \(\ell\)
are positive multiples of four. Suppose a physical rational square
has both Grams \(nI\) and has the form
\[
 \begin{pmatrix}Y & D B\\ -B^{\mathsf T}D^{\mathsf T}&F\end{pmatrix},
 \qquad D=I_g\otimes\mathbf1_T,\qquad F+F^{\mathsf T}=-2I_\ell .
\]
Here \(B\) is a \(g\)-by-\(\ell\) sign matrix of full column rank.
The native sign square \(Y\) is partitioned into \(g^2\) tiles of
order \(T\). All diagonal tiles are identical, and for \(i\ne j\)
the tile \(Y_{ji}\) is \(-Y_{ij}^{\mathsf T}\). In the cubic
construction these hypotheses hold when the first ternary coefficient
is identity plus a skew matrix and the other two are skew: the three
inner tiles are symmetric and the diagonal tile is the same core
on each fibre. The prescribed top rows and left columns are literal
signs throughout this test.

Choose any row \(b_0\) of \(B\). Form the full-rank lattice
\[
 \mathcal L=\left\langle b_0,\ (b_i-b_0)/2:\ 1\le i\le g\right\rangle_{\mathbb Z}
 \subseteq\mathbb Z^\ell .
\]
It has full rational span because it contains all the \(b_i\).
For each prime \(p\) dividing its index, let \(W_p\) be the
annihilator of its reduction in \(\mathbb F_p^\ell\) under the
ordinary dot product. Suppose that

* for odd \(p\), \(W_p\) contains no two-dimensional subspace on
  which all pairwise dot products vanish, including self-products;
* for \(p=2\), \(W_2\) contains no two-dimensional subspace in
  which every vector has Hamming weight divisible by four.

Then **every entry of \(F\) is a sign**. In particular, the criterion
holds if \(\mathbb Z^\ell/\mathcal L\) is cyclic, which includes every
squarefree index. In that case every annihilator has dimension at
most one, by the integer Smith form. The criterion also applies to
some noncyclic quotients. The ordinary signed exterior test checks
individual isotropic vectors. Here the skew symmetry of the missing
corner requires an entire plane. [Ordinary exterior denominator test](exterior_denominator_test.md)

## A sign corner with the correct row parities

For a sign word, call the parity of its number of minus entries its
parity. All full top rows have the same parity \(\alpha\): two
orthogonal sign rows of length \(n\) have even distance \(n/2\).
The number of minus entries in \(Y\) is even. Its \(g\) identical
diagonal tiles contribute an even number, while each unordered pair
of off-diagonal tiles contributes precisely \(T^2\). There are
\(\binom g2\) such pairs, an even number. The combined number of
minuses in all top rows is also even, since \(Tg\) is even and they
have the same parity. Thus \(D B\) has an even number of minuses.
Each row of \(B\) was repeated \(T\) times with \(T\) odd, so \(B\)
has an even number of minuses, and so does \(-B^{\mathsf T}D^{\mathsf T}\).

We choose a provisional sign corner \(S\) with diagonal \(-1\) and
\(S_{ij}=-S_{ji}\) off the diagonal. Prescribe the parity of each
row of \(S\) so that the entire corresponding bottom row has parity
\(\alpha\). These required parities sum to zero modulo two, by the
preceding count and \(2\mid\ell\). Every orientation of the
off-diagonal pairs has exactly \(\ell+\binom\ell2\) minus entries,
an even number since \(4\mid\ell\). Start with any orientation,
pair up the vertices with incorrect row parity and reverse the edge
in each pair. This toggles just those two parities, so the final
\(S\) has every prescribed row parity.

## Excluding prime denominators

Set \(X=(F-S)/2\). This rational matrix is skew-symmetric with zero
diagonal. Write \(x_i,s_i\) for the corresponding rows of \(X,S\).
For each bottom row \(i\), its provisional full sign word has dot
product divisible by four with every full top row: both words have
the same parity, so their distance is even, and \(4\mid n\).
The true dot product with that top row is zero. Subtracting the two
products therefore gives \(b_j\cdot x_i\in2\mathbb Z\) for every
wing row \(b_j\). In particular \(b_0\cdot x_i\) is integral, and
\((b_j-b_0)\cdot x_i/2\) is integral. Thus every row of \(X\)
lies in \(\mathcal L^*\), the rational dual of the stated lattice.
Moreover
\[
 FF^{\mathsf T}=nI_\ell-TB^{\mathsf T}B,\qquad
 \|F_{i,:}\|^2=n-Tg=\ell=\|s_i\|^2,\qquad
 \|x_i\|^2+x_i\cdot s_i=0.                                      \tag{1}
\]

Let \(h\) be the least positive integer making \(U=hX\) integral.
It divides the lattice index by duality. If \(p\mid h\), the
reduction of \(U\) modulo \(p\) is nonzero by minimality. Its rows
lie in \(W_p\), since \(U\mathcal L^{\mathsf T}\) has all pairings
divisible by \(h\). A nonzero off-diagonal entry gives a nonsingular
alternating two-by-two principal minor in every characteristic.
Consequently its row space has dimension at least two.

For odd \(p\mid h\), reducing \(hF=hS+2U\) and its Gram modulo \(p\)
gives \(4UU^{\mathsf T}=0\), as \(FF^{\mathsf T}\) is integral.
Thus that row space is totally isotropic, contradicting the
odd-prime hypothesis.

For \(2\mid h\), (1) gives \(\|U_{i,:}\|^2=-hU_{i,:}\cdot s_i\).
First reduce modulo two: every row of \(U\) has even weight modulo
two. Since \(s_i\) has sign entries, its dot with this row is even.
The same equation modulo four now shows that each row weight is
divisible by four. To check sums of rows, write \(h=2a\) and expand
the whole Gram exactly:
\[
 UU^{\mathsf T}
 =a^2(FF^{\mathsf T}-SS^{\mathsf T})
        -a(US^{\mathsf T}+SU^{\mathsf T}).
\]
Both \(FF^{\mathsf T}\) and \(SS^{\mathsf T}\) are even entrywise:
use (1), \(2\mid g,\ell,n\) and the sign entries of \(B,S\).
The remaining two matrices are even by the row parities of \(U\).
Every two rows of \(U\) therefore intersect evenly over \(\mathbb F_2\).
The formula for the weight of a binary sum shows that the entire
row space has weights divisible by four, contradicting the hypothesis
at two.

It follows that \(h=1\). Hence \(F=S+2X\) is odd integral. Each
row has \(\ell\) odd entries of squared norm \(\ell\), so each entry
has magnitude one. This finishes the conditional corner calculation.

At order 16 the plane test can be stronger even for literal exterior
data. Start at \(H=[1]\) and iterate
\(\left(\begin{smallmatrix}H&H\\-H^{\mathsf T}&H^{\mathsf T}\end{smallmatrix}\right)\)
four times. Use its negative, place the first four coordinates last
on both axes, and take \(T=1,\ g=12,\ \ell=4\). The wing consists of
three copies of four rows
\[
 (1,-1,-1,-1),\quad (1,1,1,-1),\quad
 (1,-1,1,1),\quad (1,1,-1,1).
\]
Relative to the first, the three nonzero half-differences have first
coordinate zero and last three coordinates \(110,011,101\).
These generate the even-sum lattice in those three coordinates.
Adjoining the reference word gives index two; the annihilator at
two is the line spanned by \(1111\). That word has weight four.
The single-vector test permits a denominator at two on both identical
wings, while the plane test excludes it.
