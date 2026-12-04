# How close can a finite-field output come to the Hadamard determinant?

Let \(X\) be a square sign matrix of order \(n=4m\). Assume every off-diagonal
entry of both Gram matrices is a multiple of eight. These are the
congruences of the full finite-field sources in both residue classes.
Write
\[
 D=XX^{\mathsf T}-nI,\qquad D'=X^{\mathsf T}X-nI,\qquad
 F=\|D\|_F^2=\|D'\|_F^2,\qquad W=(\det X)^2/n^n.
\]
Hadamard's inequality gives \(W=1\) precisely at an ordinary Hadamard
matrix. At every other point,
\[
 W\le e^{-L_n},\qquad
 L_n=\frac{32}{n+8\sqrt n}
           =\frac{32}{n}+O(n^{-3/2}).
\]
The leading constant 32 is best possible uniformly over multiples of
four. In particular, even on the full finite-field source an estimate
\(W=1-O(1/n)\) can hold at a failure. An estimate
\(W>1-(32-\epsilon)/n\), for fixed \(0<\epsilon<32\), forces a Hadamard
output at every sufficiently large order where the estimate holds.
[The two source laws](theta_source_determinant.md)

## The finite-order bound

A failure has at least \(n/2\) nonorthogonal pairs on one of the two
sides, each contributing at least 128 to the Frobenius square. Thus
\(F\ge64n\). [The pair-count inequality](gram_pair_threshold.md)
Suppose first that \(X\) is nonsingular. Write \(1+x_i\) for the
eigenvalues of \(XX^{\mathsf T}/n\), so \(\sum_i x_i=0\) and
\(\sum_i x_i^2=F/n^2\). For every \(x>-1\),
\[
 x-\log(1+x)\ge \frac{x^2}{2(1+\max(0,x))}.
\]
Integrate \(t/(1+t)\) from zero to \(x\), bounding the denominator by
\(1+x\) for positive \(x\), or integrating \((-t)/(1+t)\ge-t\) from
\(x\) to zero for negative \(x\). Since \(\max_i x_i\le\sqrt F/n\),
\[
 -\log W\ge \frac{F}{2n(n+\sqrt F)}\ge L_n .
\]
The function \(y^2/(n+y)\) increases for positive \(y\). A singular
matrix has \(W=0\) and satisfies the bound as well.
[Classification at equality in the energy bound](gram_pair_equality.md#the-frobenius-threshold-with-a-prescribed-modulus)

## An exact bound when a row has only one failed partner

Join two rows by an edge when their inner product is nonzero and define
the column graph in the same way. If either graph has no isolated
vertices, or either has a vertex of degree one, then at \(n>8\)
\[
                    W\le(1-64/n^2)^{n/2}.
\]
In fact, a row of \(D\) with a single nonzero entry gives a row of
\(DX\) with every entry nonzero. Since \(DX=XD'\), no column of \(D'\)
can vanish. The transpose handles a column with one failed partner.

Take a spanning forest of a graph with no isolated vertices and put a
parent before each child. In the Gram–Schmidt product for the determinant
of the normalized Gram matrix, the squared residual length of a child
is at most one minus the squared normalized inner product with its
parent. Each such factor is at most \(1-64/n^2\). There are at least
\(n/2\) forest edges, since every component has at least two vertices.
All root factors are at most one. A dependent collection has zero
determinant and also satisfies the bound.

## Sharp examples in the finite-field source

Put
\[
 C=\begin{pmatrix}0&1&1&1\\-1&0&1&-1\\-1&-1&0&1\\-1&1&-1&0\end{pmatrix},
 \qquad S=\begin{pmatrix}-1&-1\\-1&1\end{pmatrix},\qquad
 J=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
For complementary supports use the block matrix
\[
 B(U,V)=\begin{pmatrix}U+V&U-V\\ U-V&U+V\end{pmatrix}.
\]
Take \(A=B(C,I_4)\), \(H=B(J\otimes S,I_2\otimes S)\) and
\(R=J\otimes I_4\). Multiplication of these displayed matrices gives
\[
 AA^{\mathsf T}=A^{\mathsf T}A=8I+4R,\quad HH^{\mathsf T}=8I,\quad
 AH^{\mathsf T}=HA^{\mathsf T},\quad A^{\mathsf T}H=H^{\mathsf T}A .
\]
For any dyadic \(q\ge1\), take a skew conference matrix \(K_q\) of order
\(q\), with \(K_1=0\). The elementary doubling recurrence is given in
the [spectral rigidity note](spectral_rigidity.md#sharpness-with-the-exact-margins).
Let \(H_2=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\) and form
\[
                  X=(I_q\otimes A+K_q\otimes H)\otimes H_2 .
\]
It has sign entries and order \(n=16q\). The mixed terms cancel in each
Gram product, giving \(D=D'=8I_q\otimes R\otimes I_2\). Thus every row
has one failed partner, with inner product eight. The normalized Gram
eigenvalues are \(1\pm 8/n\), each with multiplicity \(n/2\). Hence
\[
            W=(1-64/n^2)^{n/2},\qquad -n\log W\longrightarrow32 .
\]
Dephasing preserves Gram divisibility on both sides. Thus each example
has a representative in the [characteristic-two source](theta_even_source.md).
The orders in this construction are multiples of sixteen.

Every repair to an ordinary Hadamard matrix must change at least \(2n\)
entries. A pair of rows with inner product eight must change in at least
four positions between its two rows, since each entry flip changes that
inner product by at most two. Add over the \(n/2\) disjoint pairs. On
this family the entire repair takes at most \(8n\) flips. Replacing each
diagonal block \(A\) by \(H\) gives
\(((I_q+K_q)\otimes H)\otimes H_2\), a Hadamard matrix. The seeds differ
in 32 entries, each repeated four times per diagonal block.

## What a perfect matching gives at an arbitrary order

Suppose \(n>8\) and the row defect is eight times a signed perfect
matching. Then \(D^2=64I\), and \(X\) is nonsingular since
\(XX^{\mathsf T}\) has eigenvalues \(n\pm8\). The similarity
\(D'=X^{-1}DX\) gives \((D'/8)^2=I\). The matrix \(D'/8\) is integral,
symmetric and hollow, so every row has squared length one. Thus the
column defect is also eight times a signed perfect matching. Row and
column sign changes and permutations make both matchings
\(J\otimes I_{2m}\). Commutation with this common involution expresses
\(X\) as \(B(U,V)\), where \(U,V\) are ternary matrices with disjoint
supports covering their \(2m\)-by-\(2m\) array. On the plus and minus
eigenspaces \(X\) acts by \(2U\) and \(2V\), respectively. Thus
\[
 UU^{\mathsf T}=(m+2)I,\qquad VV^{\mathsf T}=(m-2)I .
\]
Conversely, any complementary pair with these two weights yields both
defect matchings by this formula.

At odd \(m\), both \(m+2\) and \(m-2\) must be sums of two integer squares.
Indeed, a weighing matrix of order \(2m=4s+2\) and weight \(w\) gives
a rational isometry of the sum of \(4s+2\) squares with its multiple
by \(w\). Four squares admit the same isometry, by multiplication by
an integral quaternion of norm \(w\) from Lagrange's theorem. Witt
cancellation of \(s\) copies of the four-square form leaves an
isometry of the two-square form with its multiple by \(w\). Thus
\(w\) is a sum of two rational squares. Every prime congruent to
three modulo four must have even valuation in \(w\), which by the
two-squares theorem gives the integral representation. In particular,
the perfect-matching case is impossible at \(m\equiv1\pmod4\).
More generally the eligible odd parameters have natural density zero.
For example, \(m+2\) must avoid valuation one at each prime
\(p\equiv3\pmod4\). For any finite list of these primes the surviving
fraction among odd integers is \(\prod_p(1-1/p+1/p^2)\) by the
Chinese remainder theorem. This tends to zero by the divergence
of \(\sum_{p\equiv3\ (4)}1/p\). This restricts perfect-matching
failures at odd parameters. It gives no restriction on ordinary
Hadamard orders.

For a same-order repair, the upper \(2m\) rows of \(B(U,V)\) are already
mutually orthogonal. If \(UV^{\mathsf T}=VU^{\mathsf T}\), appending
\([-(U-V)\ \ U+V]\) below \([U+V\ \ U-V]\) completes a Hadamard matrix.
If \(UV^{\mathsf T}=-VU^{\mathsf T}\), then \(U+V\) itself is a Hadamard
matrix of order \(2m\), which one can double. These classical pair
identities require the indicated hypothesis. [Giora Dula, slides 19–20](https://netanya.ac.il/gur/data/Hadamard_Research/research6.pdf#page=19)

For a test with prescribed upper rows, write the two halves of a
proposed sign row as \(p+z,p-z\). Here \(p,z\) are ternary columns
with complementary supports. Orthogonality to the whole upper half
is precisely \(Up+Vz=0\), whence
\[
      |\operatorname{supp}p|=m-2,\qquad
      z=-V^{\mathsf T}U p/(m-2).
\]
The norm formula follows by taking squared lengths in \(Up=-Vz\) and
using \(|\operatorname{supp}p|+|\operatorname{supp}z|=2m\).
Thus all possible added rows can be obtained from signed
\((m-2)\)-subsets. Retain those yielding a ternary \(z\) on precisely
the complementary coordinates. Two surviving candidates are
orthogonal exactly when their \(p\) vectors are orthogonal, because
the map \(p\mapsto z\) rescales inner products by \((m+2)/(m-2)\).
Completing those prescribed rows is equivalent to finding \(2m\)
mutually orthogonal surviving \(p\)'s up to sign.

The upper half can already be maximal among all orthogonal sign rows.
Here is an example at order 28. Let \(C(a)\) have row \(i\) equal to the
right cyclic shift of the seven-entry word \(a\) by \(i\), starting at
zero. Put
\[
 T(a,b)=\begin{pmatrix}C(a)&C(b)\\-C(b)^{\mathsf T}&C(a)^{\mathsf T}\end{pmatrix}.
\]
Take
\[
\begin{aligned}
 U&=T((0,0,1,1,0,1,0),(0,1,1,-1,1,-1,-1)),\\
 V&=E\,T((1,-1,0,0,1,0,1),(1,0,0,0,0,0,0)),
\end{aligned}
\]
where \(E\) is diagonal and \(E_{ii}=(-1)^{b_i}\) with \(b_i\) bit
\(i\) of 13331, numbering bits from zero. Both Grams of \(B(U,V)\)
have all their prescribed matching entries equal to eight. Yet its
first 14 rows have no perpendicular sign vector. An exact enumeration
of the \(\binom{14}{5}2^4=32{,}032\) possible \(p\)'s up to sign gives
no survivor. A second check uses the original signs directly. For
\(A=U+V\) and \(B=U-V\) the two sets
\[
 \{Aa:a\in\{-1,1\}^{14}\},\qquad
 \{-Bb:b\in\{-1,1\}^{14}\}
\]
are disjoint. These two lists test all \(2^{28}\) potential sign rows.
Thus keeping an arbitrarily chosen one of each pair can make even
the next row impossible. In this example, reversing the choice in pairs
0 and 3 rescues the construction. For these prescribed rows the same
enumeration yields exactly 14 candidates up to sign. Their literal
rows are mutually orthogonal and complete an ordinary matrix of order
28. Whether some choice of partners always allows a repair remains
open here.

Run the exact checks from the repository root with
`python -m theory.code.theta_determinant_gap`.
