# Strict descent by rank-two isometries

Let \(n=4m\) with \(m\) odd and sufficiently large. There is an explicit
starting family in the binary theta source whose ordinary Gram energy can
be reduced from \(\Omega(n^{10/3})\) to \(O(n^3)\) by successive
rank-two binary isometries. Every move strictly lowers the energy. At
every step, on both axes, all pairs outside the same prescribed set of
\(O(n^{4/3})\) pairs remain exactly orthogonal. One can choose each move
by checking a single matrix of order \(O(n^{1/3})\). The bound \(O(n^3)\)
is the scale attainable in this family. Full orthogonality requires a
change of family.

## A four-edge change in the outer matrix

Use the [skew block square](sparse_gram_blocks.md), with large dyadic
\(k\asymp n^{2/3}\), \(s\asymp n^{1/3}\) divisible by eight, and
\(d=n-sk\asymp k\). Fix the skew Hadamard matrix and the rectangular
sign matrix \(R\) from that construction, including its bound on the
column correlations. Set \(t=s/2\) and choose any symmetric sign matrix
\(C\) of order \(t\) with positive diagonal. For the outer matrix take
\[
              A=\begin{pmatrix}C&-C\\-C&C\end{pmatrix}.
\]
It always has row sums zero and positive diagonal. When \(i\ne j\),
reversing \(C_{ij}=C_{ji}\) reverses the four outer edges between labels
\(i_+,i_-\) and \(j_+,j_-\). Two positive edges become negative and
two negative edges become positive.

The corresponding move on source points has binary rank two. Let \(a_i\)
be the indicator, in \(V_n=\mathbf1^\perp/\langle\mathbf1\rangle\), of
the two length-\(k\) fibers at \(i_+,i_-\). Each \(a_i\) is singular for
\(Q(x)=\mathrm{wt}(x)/2\bmod2\). For \(i\ne j\) these are independent
and perpendicular. If \(g\) denotes the source isometry before the
change, we have \(g a_i=a_i\). In fact multiply the \(2k\) sign rows
in the two fibers, entry by entry. In the first \(sk\) columns the
two copies of a column of the skew factor multiply to \(+1\), except
for the single flipped diagonal entry at each coordinate in those
two fibers. Their tails occur twice. The product is therefore the
sign word of \(a_i\). Dephasing at a tail coordinate preserves this
identity in the quotient \(V_n\).

The map
\[
       h(x)=x+B(x,a_i)a_j+B(x,a_j)a_i
\]
preserves \(Q\), since \(a_i,a_j\) are singular and perpendicular and
the two linear terms in its quadratic expansion coincide. Its difference
from the identity has rank two. For a source root \(u\),
\(B(gu,a_i)=B(u,a_i)\) by \(g^{-1}a_i=a_i\). Applying \(h\) on the left
of \(g\) therefore reverses exactly the four indicated blocks of signs.
The fixed block partition of both Grams follows at each step from the
original Gram formula. [Source isometry correspondence](normalized_theta_kernels.md)

## The descent test

Let \(E\) be the sum of squared ordinary inner products over unordered
pairs of distinct rows. The two Grams are identical for the skew block
square, so this is also the column energy. Its part depending on \(C\)
equals
\[
          8k^3 f(C),\qquad
          f(C)=\mathrm{tr}(C^4)-\frac4k\mathrm{tr}(C^3).
\]
Indeed the main Gram is \((kA^2-4A+4I+dJ)\otimes I_k\).
Expand its squared trace, subtract the fixed diagonal and divide by
two. The dependence on \(A\) is
\(k(k^2\mathrm{tr}(A^4)-8k\mathrm{tr}(A^3))/2\), using \(A\mathbf1=0\),
\(\mathrm{tr}(A)=s\) and \(\mathrm{tr}(A^2)=s^2\).
The nonzero eigenvalues of \(A\) are twice those of \(C\), counted
with multiplicity.

Write \(c=C_{ij}\) and \(F=-2c(e_ie_j^T+e_je_i^T)\).
Then
\[
 \begin{aligned}
 \mathrm{tr}(C+F)^4-\mathrm{tr}C^4&=32t-16c(C^3)_{ij},\\
 \mathrm{tr}(C+F)^3-\mathrm{tr}C^3&=24-12c(C^2)_{ij}.
 \end{aligned}
\]
For the fourth power the terms containing at least two copies of \(F\)
have traces \(4\mathrm{tr}(C^2F^2)=32t\),
\(2\mathrm{tr}(CFCF)=32\), \(4\mathrm{tr}(CF^3)=-64\), and
\(\mathrm{tr}(F^4)=32\). The cubic expansion uses
\(3\mathrm{tr}(CF^2)=24\) and \(\mathrm{tr}(F^3)=0\).
Thus reverse a pair whenever
\[
           c\left((C^3)_{ij}-\frac3k(C^2)_{ij}\right)>2t-\frac6k .
\]
The objective \(kf(C)\) is integral, so the strict descent terminates.
Its initial range is \(O(kt^4)\). A direct implementation can recompute
\(C^2,C^3\) and scan all pairs.

At termination, sum the reverse inequality over ordered \(i\ne j\).
Since \(\mathrm{tr}(C^2)=t^2\) and all diagonal entries of \(C\) are
one, the result is
\[
  \mathrm{tr}(C^4)\le
   (1+3/k)\mathrm{tr}(C^3)-(3/k)t^2+(2t-6/k)t(t-1).
\]
Cauchy–Schwarz on the eigenvalues gives
\(\lvert\mathrm{tr}(C^3)\rvert\le t\sqrt{\mathrm{tr}(C^4)}\).
Solving the quadratic inequality in \(\sqrt{\mathrm{tr}(C^4)}\)
yields \(\mathrm{tr}(C^4)\le 2t^3+O(t^{5/2})\). The main off-diagonal
energy is then \(O(k^3t^3+ks^2d^2)=O(n^3)\). The fixed tail contributes
\(O(n^{8/3+o(1)})\) by its count and peak bounds.

Starting with \(C=J_t\), a positive fraction of the main pairs with
the same internal label have correlation \(n-4\), giving energy
\(\Omega(n^{10/3})\). Initially \(f(C)=t^4-4t^3/k\). Each reversal
changes \(f\) by at most \(O(t^2)\) by the displayed formulas.
Consequently every descending run to a single-move minimum uses at
least \(\Omega(t^2)=\Omega(n^{2/3})\) strict moves.

For each outer label \(i\), its two copies have opposite outer rows.
The main Gram between these two copies at a common internal label
is \(-ks+4+d\), independent of \(C\). These \(kt\) pairs alone
give \(\Omega(n^3)\) energy since \(d=o(n)\). This explains which
constraints must be released for a further power saving.

## Leaving the paired outer rows in one correlated move

One further strict source move reduces the energy to \(n^{8/3+o(1)}\)
while keeping the same block partition. Its binary rank is at most
\(s-1\), rather than two. Let \(A_*\) be a balanced symmetric sign
matrix with positive diagonal and off-diagonal correlations bounded by
\(s^{o(1)}\), as in the original block construction. Its resulting
energy has the stated upper bound by the pair and peak estimates.
The lower bound from the \(kt\) forced pairs above makes the move from
any member of the paired family strictly decreasing for large \(n\).

Here is the isometry implementing the move. Write \(D_{ij}=1\) when
\(A_{ij}\ne(A_*)_{ij}\), and zero otherwise. Then \(D\) is a symmetric
binary matrix with zero diagonal and even row sums since both outer
matrices are balanced. For the length-\(k\) fiber indicators \(b_i\) set
\[
        H_D x=x+\sum_{i,j}D_{ij}\,b_i B(b_j,x).
\]
The \(b_i\) span a totally singular space, and \(D\) is alternating,
so \(H_D\) preserves the quadratic form. Its difference from the
identity has rank at most \(\mathrm{rank}(D)\le s-1\). The product of
the signs from any two complete fibers, as calculated above, shows
that \(g\) fixes every even sum of fiber indicators. Consequently
each \(\sum_jD_{ij}b_j\) is fixed by \(g^{-1}\). It follows by testing
the coordinate roots that \(H_D g\) reverses precisely the full
\(k\)-by-\(k\) blocks indicated by \(D\), giving the square with outer
matrix \(A_*\). This move gives an endpoint with smaller ordinary
energy. It leaves the order-\(d\) corner intact, so that corner still
requires repair for full orthogonality.

The [integer replay](../code/sparse_gram_descent.py) compares the binary
rank-two action entry by entry with the rebuilt sign matrix after every
move. It also checks both ordinary Grams and the energy decrease.

| Order | Strict moves | Initial row energy | Final row energy |
|---:|---:|---:|---:|
| 84 | 2 | 908,800 | 220,672 |
| 148 | 9 | 15,080,960 | 1,973,760 |
| 212 | 21 | 78,740,992 | 6,733,312 |
