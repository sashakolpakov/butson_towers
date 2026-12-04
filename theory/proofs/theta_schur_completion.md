# Recovering a growing number of rows from a theta coefficient

Let \(n\) be a multiple of four. Every real Hadamard matrix of order
\(n\) has a set of \(c\) rows that can be deleted and recovered from the
remaining rows, up to signs and order, whenever \(1\le c<n\) and
\[
        (c-1)(c-2)(c-3)<2(n-c+1).
\]
The largest such \(c\) is \((2n)^{1/3}+O(1)\). The recovery test uses
only the retained sign matrix. Its success on a given input proves the
existence of a full ordinary Hadamard matrix of the same order.

The relevant independence condition on sign vectors is called *Schur
independence*. Kueng and Tropp use it to recover sign components of a
positive semidefinite matrix. Here the components we need are mutually
orthogonal. The counting argument below selects sufficiently many of
them inside **every** real Hadamard matrix. It also gives a lower bound
for the fraction of deletions that work.
[Kueng and Tropp, §§2–3](https://tropp.caltech.edu/papers/KT21-Binary-Component-I.pdf)

## The test on the retained rows

Suppose \(R\) is a \((n-c)\)-by-\(n\) sign matrix with
\(RR^{\mathsf T}=nI\). The orthogonal projection onto its nullspace is
\[
        P=I-R^{\mathsf T}R/n.
\]
It has rank \(c\) and constant diagonal \(c/n\). Form the real vector space
\[
 \mathcal A=\{X=X^{\mathsf T}:PXP=X,\quad
                X_{11}=X_{22}=\cdots=X_{nn}\}.
\]
Accept \(R\) if \(\dim\mathcal A=c\) and every two elements of
\(\mathcal A\) commute. Linear equations over the rationals give a
basis, so it suffices to test the commutators of basis elements.

To prove recovery, simultaneously diagonalize these symmetric operators
on \(\operatorname{im}P\). The space of all diagonal operators there
has dimension \(c\), hence equals \(\mathcal A\) in this basis. In
particular every coordinate line has its orthogonal projector
\(uu^{\mathsf T}\) in \(\mathcal A\). Its trace is one, so each of its
diagonal entries is \(1/n\). Thus \(\sqrt n\,u\) is a sign row. The
\(c\) recovered rows are mutually orthogonal and perpendicular to
\(R\). Conversely, any completing sign row has its normalized rank-one
projector in \(\mathcal A\) and therefore lies on one of these same
lines. There are exactly \(2^c c!\) ordered sign completions of an
accepted prefix.

All these lines are rational because they are spanned by sign vectors.
They can be extracted by splitting common eigenspaces over the rationals.
The [executable test](../code/theta_schur_completion.py) works on the
\(c\)-dimensional nullspace and verifies the full integer Gram after
recovery. An inconclusive test can occur on a prefix that has a
completion.

## Selecting the missing rows

Write \(h_i\) for the rows of a full Hadamard matrix, and \(\circ\) for
entrywise multiplication. Choose a set \(S\) of \(t\) rows for which
all the \(h_i\circ h_j\), \(i<j\) in \(S\), are linearly independent.
Each is perpendicular to the all-ones vector. Write \(W\) for their
span and \(b=\binom t2\). For each row \(h\) of the matrix let
\[
 U_h=\operatorname{span}\{h\circ h_i:i\in S\}.
\]
For fixed \(h\) these \(t\) vectors divided by \(\sqrt n\) are
orthonormal. For fixed \(i\) and varying \(h\) they give an
orthonormal basis of \(\mathbb R^n\). Consequently
\(\sum_h P_{U_h}=tI\), where the summands are orthogonal projections.
For \(h\in S\), exactly \(t-1\) of the displayed basis vectors of
\(U_h\) lie in \(W\). The remaining one is proportional to the all-ones
vector. Taking traces against \(P_W\) gives
\[
 \sum_{h\notin S}\operatorname{tr}(P_WP_{U_h})
      =tb-t(t-1)=t(t-1)(t-2)/2 .
\]
A nontrivial intersection contributes at least one to this trace.
Each unused row with zero intersection adds \(t\) independent pair
products. Thus the proportion of successful choices at this step is
at least \(1-t(t-1)(t-2)/(2(n-t))\). Starting from the empty set
proves the claimed bound by induction.

Delete the selected rows to obtain \(R\). In their normalized basis,
a symmetric operator supported on \(\operatorname{im}P\) has diagonal
in the original coordinates equal to a constant vector plus a linear
combination of the pair products. The coefficient of \(h_i\circ h_j\)
is \(2X'_{ij}/n\), where \(X'\) is its matrix in the normalized basis.
Independence and perpendicularity to the constant vector force every
off-diagonal coefficient to vanish if that diagonal is constant.
Thus \(\mathcal A\) consists of all diagonal operators in this basis,
and \(R\) passes the stated test.

## The coefficient and the missing existence estimate

Use the [level-four lattice-coset theta series](function_field_theta_kernel.md)
in degree \(g=n-c\). At each source evaluation, inspect its sign array
\(R\). Give it weight one if it passes the test above, including the
Gram check, and zero otherwise. The coefficient at \(nI_g\) counts
exactly the accepted evaluations, since an odd integer row of squared
norm \(n\) and length \(n\) consists entirely of signs. Equivalently
the weight can use just the dimension and commutator tests with the
displayed formula for \(P\), letting the coefficient enforce the Gram
check.

For the source giving each ordered sign prefix weight one, let \(C_{n,c}\)
be this coefficient and let \(h_n\) count all ordered, labeled full
Hadamard matrices. Set
\[
 p_{n,c}=\prod_{t=0}^{c-1}
       \left(1-\frac{t(t-1)(t-2)}{2(n-t)}\right).
\]
Under the theorem's bound,
\[
   p_{n,c}\,h_n\ \le\ 2^c c!\, C_{n,c}\ \le\ h_n .
\]
Indeed uniform row permutation makes the last \(c\) rows a uniform
deletion. The conditional selection estimates multiply, and an
accepted ordered prefix has precisely the displayed number of
completions. In particular \(p_{n,c}=1-O(c^4/(n-c+1))\) for
\(c=o(n^{1/4})\). This probability is conditional on having a full
matrix from which to delete rows.

The whole sign source is available directly over a characteristic-two
field by assigning a trace bit to each entry. At orders \(4m\) with
odd \(m\), the smaller [iterated kernel](normalized_theta_kernels.md)
also detects every order admitting a real Hadamard matrix. Normalize
a full matrix, permute the desired rows to the end, then normalize
again. Column sign changes cancel in every pair product, and row sign
changes only change its overall sign, so this operation preserves the
test. The two-sided count above is for the uniform ordered-prefix
source. The iterated kernel can give its outputs different weights.

At an unsettled order the open step is to prove a positive coefficient
from the source data. In particular the number of retained orthogonal
rows required here is \(n-O(n^{1/3})\). The
[available all-orders partial construction](partial_row_join.md) gives
\((1/2-o(1))n\). The recovery theorem supplies the missing sign rows
once a qualifying prefix has been found.

The [two-sided test](two_sided_schur_completion.md) recovers the same
number of missing columns and rows simultaneously from a square core.
