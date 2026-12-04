# A nonsingular sign square with a sharper pair bound

For every sufficiently large multiple \(n\) of four there is a
nonsingular ordinary \(n\times n\) sign matrix such that
\[
 p_r,\ p_c
  =O\!\left(\frac{(\log n)^6(\log\log n)^8}
                  {n(\log\log\log n)^2}\right).
\]
Here the probabilities refer to uniformly drawn pairs of distinct
rows and columns, respectively. In the same matrix, the maximum
number of failed partners of a single row or column is at most
\[
 O\!\left(\frac{(\log n)^{10}(\log\log n)^{12}}
                 {(\log\log\log n)^2}\right).
\]
For the explicit choice of signs below the mean estimate is sharp up to
absolute constant factors. The construction improves the [single-coordinate bound](crt_pair_probability.md)
by giving each primary congruence several smaller coefficients.
[Signs depending on the omitted coordinate](crt_tagged_full_rank.md) give
a nonsingular symmetric square at the smaller rate
\(O((\log n)^5/(n\log\log n))\).

## Groups that omit several coordinates

Take the groups \(W_i\), normalized sign functions and Hadamard
matrices \(H_I\) from the [compatible product construction](crt_pair_probability.md).
Write \(L=\prod_i|W_i|\) and \(N=n/4\). A type \(\alpha\) omits a set
\(S_\alpha\) of coordinates. Put \(d_\alpha=\prod_{i\in S_\alpha}|W_i|\)
and use \(a_\alpha\) copies of its group of \(m_\alpha=4L/d_\alpha\)
spatial labels. Every group retains the Klein coordinate. The dimension
condition is \(N=\sum_\alpha a_\alpha L/d_\alpha\).

On each block of types \(\alpha,\beta\), project both spatial labels
onto the coordinates outside \(S_\alpha\cup S_\beta\), including the
Klein coordinate, and evaluate the Hadamard matrix on this common
group. Multiply its entries by a sign that is constant for the
chosen pair of copies. For rows of types \(\alpha,\gamma\), the
contribution from one column copy of type \(\beta\) vanishes unless
the row labels agree on the Klein coordinate and on every coordinate
outside \(S_\alpha\cup S_\beta\cup S_\gamma\). Indeed, sum out the
coordinates belonging to only one of the two projected matrices.
The marginal identity leaves an inner product of rows of the same
smaller Hadamard matrix. The transpose satisfies the same condition.

Write \(\pi_\alpha=a_\alpha L/(Nd_\alpha)\), \(\bar d=\sum_\alpha
\pi_\alpha d_\alpha\), and \(Q=\sum_\alpha d_\alpha\). For a fixed
row and an independent row of specified types \(\alpha,\gamma\), the
probability of the required agreement is at most
\(d_\alpha d_\beta d_\gamma/(4L)\). This upper bound also holds when
omitted sets overlap. Summing over column types and averaging over
the partner type gives, for a fixed row of type \(\alpha\),
\[
    \Pr(\text{failure with a uniform distinct partner})
       \le \frac{n}{n-1}\frac{d_\alpha\bar d Q}{4L}.
       \tag{1}
\]
Thus on each axis the mean failure probability is at most
\(n\bar d^2Q/[4(n-1)L]\).

## How to choose the sizes

Set \(X=\log N,\ Y=\log X,\ k_0=X/Y\). Use as auxiliary sizes
\(r_1,\ldots,r_s\) the fourth powers of the odd primes up to \(4Y\),
omitting five and taking \(r_1=3^4\). Write \(F=\prod_j r_j\) and
\(U=\sum_j r_j\). The prime number theorem gives
\[
 F=X^{16+o(1)},\qquad s=O(Y/\log Y),\qquad
 r_{\max}=O(Y^4),\qquad U=O(Y^5/\log Y),\qquad s/U=o(1).
 \tag{2}
\]
For example, a positive proportion of the auxiliary primes are
between \(2Y\) and \(4Y\), which gives the last estimate.

Take \(T_*=N/(k_0U)\). Beginning with \(F\), multiply by the fourth
powers of successive primes above \(4Y\) while the product remains at
most \(T_*\). Finally, multiply by the largest power \(5^{4b}\) that
still fits, omitting this factor if \(b=0\). Denote the primary sizes
by \(p_1,\ldots,p_k\), including this last factor when it is present.
It is available by composing \(b\) copies of the seed over \(\mathbb F_5^4\).
Put \(P=\prod_i p_i\) and \(L=PF\). Then
\[
       T_*/5^4<L\le T_*,\qquad
       k=O(k_0),\qquad p_{\max}=O(X^4),\qquad
       \sum_i p_i=O(k_0 X^4).
       \tag{3}
\]
Indeed the next unused prime is \(O(X)\) by the prime number theorem,
and the tuning factor is smaller than its fourth power. All the
primary and auxiliary sizes are pairwise coprime. By (2) and (3),
\(F\ge p_{\max}\) for large \(N\).

Use one type for each pair \(i,j\) that omits the primary coordinate
of size \(p_i\) and the auxiliary coordinate of size \(r_j\).
Use one more type for each \(j\) omitting only \(r_j\), and one type
omitting no coordinates. To prescribe the primary residue modulo
\(p_i\), choose an integer \(M_i\) such that
\[
        2sF\le M_i<2sF+p_i,\qquad (P/p_i)M_i\equiv N\pmod{p_i}.
\]
For each \(j\), solve \(b_{ij}(F/r_j)\equiv M_i\pmod{r_j}\) with
\(25\le b_{ij}\le r_j+24\). As \(r_j\ge81\), the initial sum
\(\sum_j b_{ij}F/r_j\) is less than \(2sF\). Its difference from
\(M_i\) is a nonnegative multiple of \(F\) of size at most
\((2s+1)F\). Increase \(b_{i1}\) in multiples of \(r_1\) to obtain
\[
       \sum_j b_{ij}F/r_j=M_i,\qquad \sum_j b_{ij}=O(U).
       \tag{4}
\]
The cost of the adjustment in the second bound is \(O(sr_1)=O(U)\).

Give the double-omission types multiplicities \(b_{ij}\). Their
contribution to \(N\) is \(B=\sum_i (P/p_i)M_i\). Equation (4)
and the primary congruences give \(P\mid N-B\), and
\[
             B\le(2s+1)k L=o(N)
\]
by (2) and (3). Put \(M=(N-B)/P\); then \(M\asymp k_0 UF\), in
particular \(M/F\gg s+25\). For each \(j\) choose \(25\le b_j\le r_j+24\)
with \(b_j(F/r_j)\equiv M\pmod{r_j}\). Use these \(b_j\) as the
single-omission multiplicities. The type retaining every coordinate
gets the positive integer
\[
                       a_0=(M-\sum_j b_jF/r_j)/F .
\]
The resulting square has exactly \(n\) rows and columns. All
multiplicities, including \(a_0\), are at least 25 for large \(n\).

The omitted sizes sum to \(Q=1+U+U\sum_i p_i=O(k_0 X^4 U)\).
The mean omitted size is \(\bar d=(L/N)\sum_\alpha a_\alpha=O(1)\):
the term from \(a_0\) is at most one, and the other multiplicities
sum to \(O(kU+U)\). Thus (1) gives mean probability
\[
                O(Q/L)=O(k_0^2 X^4 U^2/n).
\]
Since \(d_{\max}=O(X^4Y^4)\), the per-label bound for the number of
partners has the additional factor \(O(nX^4Y^4)\). Substitution
from (2) gives the two estimates in the statement.

## Choosing invertible blocks with an exact pair count

We specify the signs between copies. For each \(a\ge25\) partition
\(a\) into summands between four and seven, by starting with fours and
adding the residue to one summand. Form a block diagonal binary matrix
\(B\) on these parts. Within a part of size \(b\), let its successive
rows be
\[
       e_1,\quad e_2,\quad e_1+e_2+e_3,\quad e_1+e_2+e_4,
       \quad e_1+e_r\quad(5\le r\le b),
\]
where the \(e_r\) are coordinate row vectors. Thus \(B\) is lower
triangular with diagonal one. On each part take the vector
\((1,1,-1,-1,0,\ldots,0)^T\) and concatenate them to obtain \(v\).
Then \(Bv=\mathbf1\) and \(\mathbf1^Tv=0\). Put \(A_a=J-2B\).
The determinant lemma gives \(\det A_a=(-2)^a\), and
\(A_av=-2\mathbf1\) gives \(\mathbf1^TA_a^{-1}\mathbf1=0\).

Use \(A_{a_\alpha}\) as the copy signs within type \(\alpha\), and use
all plus signs between different types. The within-type physical
blocks form an invertible block diagonal matrix \(D\), with blocks
\(A_{a_\alpha}\otimes H_{S_\alpha^c}\). Write \(E\) for the remaining
blocks. Each has an all-ones matrix as its copy factor. Therefore
\(ED^{-1}E=0\). Every term passing through type \(\alpha\) contains
\(\mathbf1^TA_{a_\alpha}^{-1}\mathbf1\). In particular
\((D+E)^{-1}=D^{-1}-D^{-1}ED^{-1}\).

Every row of \(B\) has at most three ones and every column at most
six. All row and column sums of \(A_a\) are positive, and so are all
inner products of two rows or two columns. Indeed even two columns
differ in at most twelve entries, and \(a-24>0\). Thus the copy
contraction through each summation type is strictly positive on
both axes. The surviving spatial contraction is a positive multiple
of the squared row length on the shared group.

In detail, for two types let \(V\) be the union of their omitted
coordinate sets. Among coordinates outside \(V\), at most one primary
and one auxiliary mismatch are allowed. Each such combination is
covered by a populated summation type. The fraction of independent
pairs of those types with a nonzero Gram entry is therefore exactly
\[
 \frac{\big(1+\sum_{i\notin V,\ {\rm primary}}(p_i-1)\big)
       \big(1+\sum_{j\notin V,\ {\rm auxiliary}}(r_j-1)\big)}
      {4\prod_{t\notin V}|W_t|}.
\]
Average this expression with the type proportions on both axes,
subtract \(1/n\) for the diagonal, and divide by \(1-1/n\) to
obtain the exact distinct-pair probability. The evaluator computes
this rational number using only the factor sizes and multiplicities.
Run `python -m theory.code.crt_pair_probability --nested N` from
the repository root, replacing `N` by the requested multiple of four.
The implementation uses integer bit lengths for the logarithmic
scales, which preserves the exponents. [Exact evaluator](../code/crt_pair_probability.py)

## A coordinate change that always fails

Fix a row, including its copy label. Change just one coordinate \(t\)
retained by that row, keeping the Klein coordinate fixed. In every
column block that omits \(t\), the two restricted rows agree entry for
entry. In every other block their restrictions are orthogonal. The
projected Hadamard labels still differ at \(t\), and each projected
column occurs equally often. The two copy signs are identical in each
column copy. Their inner product is therefore exactly
\[
             \sum_{\beta:\ t\in S_\beta}a_\beta m_\beta>0 .
\]
Every primary and auxiliary coordinate is omitted by a populated type.
Consequently every row has at least
\(\sum_{t\notin S_\alpha}(|W_t|-1)\) failed partners, for *any* choice of
the copy signs. Transposition gives the same bound for columns.

For this schedule the lower bound is
\(\Omega((\log n)^5/\log\log n)\) per label. Indeed, if \(z\) is the
largest ordinary primary prime, then \(4\sum_{\ell\le z}\log\ell
=(1+o(1))\log N\), summing over primes. The omitted small primes, the
tuning factor, and the factor \(N/L\) change the logarithm by
\(o(\log N)\). By the prime number theorem \(z\sim(\log N)/4\).
There are \(\gg z/\log z\) primes between \(z/2\) and \(z\), each
furnishing a factor of order at least \((z/2)^4\). A row type omits
at most one of these primary factors. The construction therefore
retains explicit nonorthogonal pairs. Crossing the strict threshold
requires changing how entries depend on the coordinates.

For the specified copy matrices we can also bound the *mean* from
below at the same scale as the theorem. The full type carries a
\(1-o(1)\) fraction of the labels, since \(B=o(N)\) and the
single-omission types cost \(O(sL)=o(N)\) in the width calculation.
For a pair of full-type labels the exact formula has denominator
\(4L\) and numerator
\((1+\sum_i(p_i-1))(1+\sum_j(r_j-1))\).
The prime count just used gives \(\sum_i(p_i-1)\asymp X^5/Y\).
Likewise the auxiliary primes between \(2Y\) and \(4Y\) give
\(\sum_j(r_j-1)\asymp U\asymp Y^5/\log Y\). Finally
\(L\asymp N/(k_0U)\). These contributions alone give
\[
          p_r,p_c\asymp\frac{X^6 Y^8}{n(\log Y)^2}.
\]
Subtracting the diagonal costs only \(1/n\). This last estimate
describes this explicit choice of matrices.

There is an exact first test for an alteration that gives the omitted
coordinates a role. In a block from a full-type row to columns of
type \(\beta\), allow a sign multiplier that depends on the row's
coordinates \(z=x|_{S_\beta}\) as well as the two copy labels.
At a fixed row copy let \(v_\beta(z)\) be its word of \(a_\beta\)
multipliers across column copies. For two rows of this copy differing
only at \(t\), their new inner product is
\[
 \sum_{\beta:\,t\in S_\beta}
       m_\beta\langle v_\beta(x|_{S_\beta}),
                      v_\beta(x'|_{S_\beta})\rangle .
\]
For a contributing type the spatial restrictions still agree. Every
other type contributes zero by the same Hadamard orthogonality as
before. This identity gives finite sign equations for removing the
forced pairs of the full type. Orthogonality between different types
and the column equations must also be established for any such change.
