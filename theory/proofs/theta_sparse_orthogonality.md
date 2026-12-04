# A symmetric square with most pairs exactly orthogonal

For every fixed \(\epsilon>0\) and every sufficiently large multiple of
four \(n\), the binary theta source contains a symmetric dephased sign
matrix whose proportion of nonorthogonal unordered pairs of distinct
rows is
\[
                       O_\epsilon(n^{-43/120+\epsilon}).
\]
The same statement holds for its columns, since the matrix is symmetric.
Using only primes in a fixed residue class gives the simpler bound
\(O(n^{-1/3})\). These are counts of actual zero inner products over
the integers. The remaining pairs can have large correlations. The
argument gives neither a full Hadamard matrix nor a bound of this
order on the squared Gram error.

This construction keeps a Hadamard principal block of order
\(n-o(n)\). A different symmetric construction achieves
\(O(n^{4/3})\) nonorthogonal pairs and peak \(n^{2/3+o(1)}\) when the
main block is free to change. [Symmetric block construction](theta_symmetric_sparse_block.md)

## The main block and the extra coordinates

First suppose \(n\equiv4\pmod8\). Let \(H\) be a symmetric dephased
Hadamard matrix of order \(h\equiv4\pmod8\), and put \(d=n-h>0\).
Let \(q=2^r\) with \(32q\mid d\), allowing \(r=0\). We prove the
uniform bound
\[
                O\!\left(\frac{1}{\sqrt {qd}}+\frac dn+\frac1n\right)
                \tag{1}
\]
when \(d/q\to\infty\) and \(h\sim n\).

We arrange the \(d\) extra coordinates in pairs of boxes. In a pair,
the first box is \(X\times Y\times\mathbb F_2^r\) and the second
is a copy with \(X,Y\) interchanged. All side lengths \(|X|,|Y|\)
are multiples of four comparable to \(\sqrt{d/q}\). Two pairs suffice.
Indeed set \(D=d/(32q)\), \(a=\lfloor\sqrt D/3\rfloor\).
Choose \(a\le v<2a\) congruent to \(D\pmod a\);
then \(u=(D-(a+1)v)/a\) is positive and comparable to \(\sqrt D\)
for large \(D\). The two rectangles have side lengths
\((4a,4u)\) and \((4(a+1),4v)\).

At each side length choose \(K\asymp\sqrt{d/q}\) mutually orthogonal
sign rows. One common \(K\) works on all sides, by the existence of
asymptotically half as many orthogonal sign rows as the length at
every sufficiently large multiple of four. Dephase each library at
a fixed coordinate, choosing an all-plus row. Every row then has an
even number of minus signs, since it is constant or balanced.
[Partial Hadamard theorem](partial_row_join.md)

## An isometry giving both sets of zeros

For a multiple of four \(s\), write \(V_s=\mathbf 1^\perp/
\langle\mathbf1\rangle\) over \(\mathbb F_2\), with quadratic form
\(Q(x)=\operatorname{wt}(x)/2\bmod2\) on even representatives and
polar form \(B\) given by the dot product. Choose a base coordinate
\(a_0\) in the main block. For the extra coordinates choose \(b_0\)
at both reference side coordinates and Walsh label zero in the first
box. Each class in \(V_h\) and \(V_d\) has a unique even representative
zero at its local base. Embedding those representatives by zero
extension gives the orthogonal decomposition
\[
        V_n=V_h\perp V_d\perp\langle e,f\rangle,
        \qquad e=[\mathbf1_h]=[\mathbf1_d],\quad
        f=[e_{a_0}+e_{b_0}].
\]
Indeed \(e,f\) pair to one, both are perpendicular to the two embedded
spaces, and the dimensions sum to \(n-2\). Here \(e_i\) denotes a
coordinate vector. For a main label \(i\ne a_0\) put
\(p_i=\mathbf1_h+e_i+e_{a_0}\in V_h\) in the zero-base convention,
and put \(p_{a_0}=0\). The global source root \([e_i+e_{a_0}]\)
equals \(p_i+e\) for \(i\ne a_0\). The \(h-1\) nonzero \(p_i\)
span \(V_h\) with their sum as their only relation. For an extra
coordinate \(j\), its global root is \(f+p'_j+e\) if \(j\ne b_0\)
and \(f\) otherwise, where \(p'_j\) has the analogous definition
in \(V_d\).

The dephased \(H\) corresponds to an isometry \(g_h\) on \(V_h\)
with entries \((-1)^{B(g_h p_i,p_j)}\). Symmetry of \(H\) makes
\(g_h\) self-adjoint, hence an involution. Let \(P\) exchange
each box and its transposed partner by the indicated coordinate
permutation of the extra positions. It induces an involution on
\(V_d\). Let \(\gamma=g_h\oplus P\oplus I\) on the displayed
decomposition. [Binary source and the isometry correspondence](normalized_theta_kernels.md#the-binary-orthogonal-group)

Discard the base and one more main label for the following prescriptions.
The remaining \(h-2\) vectors \(p_i\) are a basis. Assign these labels
as evenly as possible to the indices \(1,\ldots,K\). On each side
\(X\) define a linear map \(F_X\) from \(V_h\) into binary words
of length \(|X|\), taking each basis vector to its assigned library
row in sign-exponent notation. Use the same assignments on all sides.
Choose a uniform linear map \(D_0:V_h\to\mathbb F_2^r\).
For \(x\in V_h\), define the extra-coordinate word \(A(x)\) to be
\[
 \begin{array}{ll}
 F_Y(x)_b+D_0(x)\cdot z &
      \text{on }(a,b,z)\in X\times Y\times\mathbb F_2^r,\\
 F_X(x)_a &
      \text{on }(b,a,z)\in Y\times X\times\mathbb F_2^r .
 \end{array}
\]

The images of \(A\) and \(PA\) together span a totally singular
subspace \(U\) of \(V_d\). To check this, consider the words on a
single box obtained by evaluating one side word or one Walsh linear
form. Each has weight divisible by four, by repetition in the other
directions. Two side words from different axes have even dot
product since their individual side weights are even. Two on the
same axis have their dot product repeated a multiple of four times.
Pairings involving a Walsh form also have a side length as an even
factor. Words on different boxes have disjoint supports. All words
are zero at both \(b_0\) and its exchanged coordinate, so on this
space \(P\) simply permutes word entries.

The map \(T:x+u\mapsto x+A(x)+u\) on \(V_h\oplus U\) is an
injective isometry, since \(U\) is totally singular and perpendicular
to \(V_h\). Extend it by Witt's lemma to an isometry of
\(V_h\perp V_d\), then take the identity on \(\langle e,f\rangle\).
Conjugating gives the isometric involution \(g=T\gamma T^{-1}\).
Its action on \(V_h\) is independent of the chosen extension:
\[
                  gx=g_hx+Lx,\qquad L=A g_h+P A.
\]
Indeed \(T^{-1}x=x+Ax\) on this subspace and \(T\) fixes \(U\)
pointwise. Thus \(S(g)\) is symmetric and its entire main square
is \(H\). For a nonbase main row \(i\), its signs on the extra
coordinates have exponents \(1+(Lp_i)_j\): pairing \(e\) with
\(f\) gives the one, and pairing a zero-base even word with \(p'_j\)
recovers its coordinate \(j\). This also holds at \(j=b_0\).
[Witt's lemma in characteristic two, Theorem 3.4](https://arxiv.org/abs/1811.12219)

For two prescribed main rows let \(w=p_i+p_j\ne0\). Their main parts
are orthogonal. On the first box their sign products have exponent
\[
                  F_X(w)_a+F_Y(g_hw)_b+D_0(g_hw)\cdot z.
\]
On the second box the exponent is
\(F_Y(w)_b+F_X(g_hw)_a+D_0(w)\cdot z\).
If the assigned indices differ, orthogonality in the \(a\) or \(b\)
factor makes the sum zero on every box. If the indices agree, both
orientations still give zero whenever both \(D_0(w)\) and
\(D_0(g_hw)\) are nonzero. The probability of an exception is at
most \(2/q\), since both arguments are nonzero. The possible
coincidence of the two tests does not affect the union bound.

There are \(O(h^2/K)\) pairs with equal assigned index. Some hash
therefore leaves at most \(O(h^2/(Kq))\) defective prescribed pairs.
Pairs involving either unprescribed main row or an extra row
contribute at most \((d+2)n\). This proves (1) on both axes.

## Choosing the orders

For \(n\equiv4\pmod8\), take \(q\) a power of two comparable to
\(n^{3/40}\). With \(D_n=n^{77/120+\delta}\) for small fixed
\(\delta>0\), select a prime \(p\equiv n-1\pmod{32q}\) between
\(n-2D_n\) and \(n-D_n\). Corollary 1.5 of Chen, Gupta and Li
gives positive von Mangoldt weight asymptotic to
\(D_n/\phi(32q)\), because this quotient has order
\(n^{17/30+\delta}\). Prime powers of exponent at least two
contribute only \(O(\sqrt n\log^2 n)\). As \(p\equiv3\pmod8\),
Paley's construction gives the required symmetric matrix of order
\(h=p+1\): make the border positive and permute the core columns
by field negation. Its core kernel then depends symmetrically on
the sum of the field labels, with the special diagonal condition
becoming \(x+y=0\). We have \(d\asymp D_n\) and \(32q\mid d\).
The first term of (1) is \(O(n^{-43/120-\delta/2})\); the second
is \(O(n^{-43/120+\delta})\). Taking \(\delta\le\epsilon\) proves
the stated bound. Alternatively take \(q=1\) and
\(D_n=n^{2/3}\), using just modulus 32. [Chen, Gupta and Li,
Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1) ·
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

For arbitrary \(4\mid n\), write \(n=2^s n_0\) with
\(n_0\equiv4\pmod8\). Tensor the construction at \(n_0\) with the
symmetric Sylvester matrix of order \(2^s\). Each bad unordered
pair on either axis gives exactly \(2^s\) bad pairs, since rows
with distinct Sylvester indices are orthogonal. The fraction therefore
decreases by at least the factor \(2^{-s}\). If \(n_0\) is bounded,
any symmetric dephased array in its source (for example the identity
isometry) gives \(O(1/n)\) by the same count. The tensor has both
off-diagonal Grams divisible by eight, so at \(8\mid n\) it belongs
to the corresponding source. [Source at multiples of eight](theta_even_source.md)

The main square retains a full Hadamard block of size \(h>n/2\).
If two of its complete rows are orthogonal, their tails must be
orthogonal in \(\mathbb R^d\). This allows at most \(d\) mutually
orthogonal main rows, regardless of how few pairs fail. Any completion
to full orthogonality must change the main block.

## Exact replay

The [paired-box replay](../code/theta_sparse_orthogonality.py) takes the
symmetric order-44 Paley block and two transposed four-by-four boxes
with an optional Walsh coordinate. It constructs the full isometry.
For a basis \(p_i\) write \(u_i=A p_i\) and let \(z_i\) be its
dual in \(V_h\). Here \(z_i=e_i+e_{h-2}\) with zero-based labels
and the last coordinate as base. For \(\alpha_i=B(u_i,y)\) the map
\[
 y\longmapsto y+\sum_i u_i B(z_i,y)+\sum_i z_i\alpha_i
                     +\sum_i u_i(C\alpha)_i
\]
restricts to the required shear on \(V_h\oplus U\). Choose \(C\)
upper triangular with diagonal \(Q(z_i)\) and entries above
the diagonal \(B(z_i,z_j)\). Then
\(\alpha^{\mathsf T}C\alpha=Q(\sum_i z_i\alpha_i)\), giving
preservation of \(Q\) by expansion. The inverse uses \(C^{\mathsf T}\).

Running `python -m theory.code.theta_sparse_orthogonality` checks all
entries of the main block, both Gram congruences by symmetry, and
every predicted zero between differently assigned rows. The numbers
of nonorthogonal unordered pairs per axis at orders 76, 108 and 172
are respectively 1,188, 3,083 and 8,502. These fixed-size controls
exercise the map and the exact zeros. Their box sizes do not follow
the asymptotic choice.
