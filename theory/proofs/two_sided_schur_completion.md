# Recovering a Hadamard matrix from a square of surviving entries

Put \(d=\lfloor(2n)^{1/3}\rfloor\). In every Hadamard matrix of
sufficiently large order \(n\) one can erase \(d\) rows and \(d\)
columns so that the surviving \((n-d)\)-square determines the whole
matrix up to signs and permutations of the erased rows and columns.
There is an exact test on a proposed square of signs. Every accepted
square gives a Hadamard matrix, and at least one square passes at
every order that admits a Hadamard matrix in this range.

## Recovering the two borders

Write a possible completion as
\[
                       \begin{pmatrix}A&E\\ F&K\end{pmatrix}.
\]
Only \(A\) is given. Column orthogonality requires
\(F^TF=nI-A^TA\); row orthogonality requires \(EE^T=nI-AA^T\).
The rows of \(F\), or the columns of \(E\), are *Schur independent*
when their distinct pairwise entrywise products are linearly independent
together with the all-one vector. Ordinary linear independence follows
by squaring any linear relation entrywise. If both lists are Schur
independent, the two Gram matrices determine the respective lists up to
signs and order. Then
\[
                    K=-F A^T E(E^TE)^{-1}
\]
follows from \(AF^T+EK^T=0\). Check that \(K\) has sign entries and
that the whole matrix has Gram \(nI\) before accepting. The use of
Gram factorization in Hadamard completion goes back at least to
Goldberger and Strassler. Schur independence as a sufficient condition
for unique sign decomposition of a positive semidefinite matrix is
due to Kueng and Tropp. [Goldberger and Strassler](https://doi.org/10.1007/s10801-021-01077-z) · [Kueng and Tropp, Theorem I](https://doi.org/10.1137/19M1278612)

For each Gram matrix \(G\), require rank \(d\) and positive
semidefiniteness. Choose a rational basis matrix \(B\) for its image
and write \(G=BJB^T\) with \(J\) positive definite. Solve for all
symmetric \(M\) for which \(BMB^T\) has constant diagonal. For a
promised sign decomposition \(G=VV^T\), write \(V=BT\).
Schur independence says that \(T^{-1}MT^{-T}\) must be diagonal,
and all diagonal choices work. Indeed, a nondiagonal entry would
give a nontrivial relation among the pair products and the all-one
vector. Since \(J=TT^T\), the rational actions \(MJ^{-1}\) in this
case span \(T\,\mathrm{Diag}\,T^{-1}\).

Require that the space have dimension \(d\) and that its actions
commute and split into \(d\) simultaneous rational eigenlines.
Map each line into the physical coordinates by \(B\) and normalize
its first entry to \(+1\). Require sign entries and \(VV^T=G\).
These checks also suffice for uniqueness on an unpromised input.
Every sign vector \(v\) in the image of \(G\) contributes the
constant-diagonal rank-one matrix \(vv^T\). Its corresponding
action has rank one in the diagonal algebra, so \(v\) lies on one
of the extracted physical lines. With \(d\) independent lines, any
decomposition into \(d\) signs uses each once.
[Exact recovery code](../code/theta_schur_completion.py)

## Choosing the two sets to erase

For a partial list of \(t\) distinct columns of the full Hadamard
matrix and a candidate column \(h\), let \(U_h\) be the span of
the \(t\) entrywise products of \(h\) with the list. Dividing the
products by \(\sqrt n\) makes them orthonormal. For each fixed column
of the list, varying \(h\) gives a whole orthonormal basis. Therefore
\(\sum_h P_{U_h}=tI\). For any space \(W\), at most \(t\dim W\)
candidates have \(U_h\cap W\ne0\), because each such intersection
contributes at least one to \(\sum_h\operatorname{tr}(P_WP_{U_h})\).
An already chosen column belongs to the excluded candidates whenever
\(\mathbf1\in W\), since its product with itself is \(\mathbf1\).
The same identities hold for rows. [Row selection argument](theta_schur_completion.md#selecting-the-missing-rows)

First choose \(d\) rows \(R\), taking \(W\) to be the span of
\(\mathbf1\) and the current row pair products. Next choose the
columns. In this step take \(W\) to be the span of \(\mathbf1\),
the current column pair products and the \(d\) coordinate vectors
indexed by \(R\). Avoiding the intersection ensures independence
of the enlarged column system after restriction to the surviving
rows. Also exclude every column whose removal would drop the rank
of the row-product system on the currently surviving columns. There
are at most \(b_d=1+\binom d2\) such columns. Each belongs to every
column basis of that system, and one basis has size \(b_d\).
This second exclusion preserves the row condition through all deletions.

At column step \(t\), both exclusions together cost at most
\[
                 B(t)=t\bigl(1+\tbinom t2+d\bigr)+b_d
\]
of the original \(n\) labels. This also bounds the row exclusions.
The maximum for \(0\le t<d\) is
\[
             B(d-1)=(d^3-d^2+4d-2)/2<d^3/2\le n
\]
for \(d\ge4\). Thus a choice exists at each step on both axes.

## Success probability under independent fair signs

Let \(h_n\) be the number of ordered sign Hadamard matrices of
order \(n\) and \(C_{n,d}\) the number of accepted ordered cores.
There is an absolute constant \(a>0\) such that, with the above \(d\),
\[
      e^{-ad}h_n
          \ \le\ 2^{2d}(d!)^2 C_{n,d}\ \le\ h_n .
\]
To prove the lower bound, erase independent uniform lists of rows
and columns, each drawn without replacement. Conditional on all earlier
steps succeeding, the probability of another allowed choice is at
least \((n-B(t))/n\). Uniformly in \(0\le t<d\), this is at least
a constant times \((d-t)/d\). Indeed \(n-B(d-1)\gg d^2\), and
\(B(t+1)-B(t)=1+d+(3t^2+t)/2\gg d^2\) for \(t\ge d/2\).
For \(t<d/2\), monotonicity supplies a constant fraction of \(n\).
The product over both lists is at least a constant to the power \(2d\)
times \((d!/d^d)^2\), hence at least \(e^{-ad}\).
At smaller deletion depths \(1\le d=o(n^{1/4})\), summing \(B(t)/n\)
gives success probability \(1-O(d^4/n)\).

Uniform permutations put the deleted labels last. Each accepted
ordered core has exactly \(2^{2d}(d!)^2\) ordered completions from
the two independent signed permutations. This gives the count.
If \(u_n=h_n/2^{n^2}\) is the success probability of independent fair
signs and \(q_n=C_{n,d}/2^{(n-d)^2}\) is the probability of successful
completion of an independent fair core, then
\[
 \frac{2^{\,2nd-d^2}e^{-ad}}{2^{2d}(d!)^2}\,u_n
 \ \le\ q_n\ \le\
 \frac{2^{\,2nd-d^2}}{2^{2d}(d!)^2}\,u_n .
\]
The gain is exponential in \(n^{4/3}\) whenever \(u_n>0\). Nevertheless
the absolute success probability of the fair core obeys
\[
                         q_n\le 2^{-\binom n2+O(n^{4/3})}.
\]
Indeed a subspace of dimension \(s\) contains at most \(2^s\) sign
vectors, since restriction to some \(s\) coordinates is injective.
After \(j\) orthogonal rows have been chosen, the next fair row
therefore has probability at most \(2^{-j}\) of being perpendicular
to all of them. Multiplication gives \(u_n\le2^{-\binom n2}\).

For a core sampler with success probability \(q\), try \(k\) independent
cores and return the first certified completion. On exhausting all
tries, return a fixed sign square with mixed pair failure \(p_0\).
Its exact mixed failure probability is \((1-q)^k p_0\). On orders
using the approximate branch below, \((n-1)p_0\asymp n^{0.310}\);
the strict pair target requires
\(k[-\log(1-q)]>\log((n-1)p_0)\) when \(0<q<1\).
Independent fair signs therefore require exponentially many attempts
even at an order with a Hadamard matrix. Positivity of \(q\) at every
sufficiently large admissible order would prove existence. A practical
use of this test needs a law giving large weight to completable cores.

## Testing the current all-order source

If changing entries confined to \(r\) rows and \(c\) columns of an
\(n\)-square \(X\) can give a Hadamard matrix \(H\), then
\(\operatorname{rank}(X-H)\le r+c\). Expanding
\(XX^T-HH^T=(X-H)X^T+H(X-H)^T\) therefore shows
\(\operatorname{rank}(XX^T-nI)\le2(r+c)\).

In the approximate branch of the [weighted construction](weighted_pair_probability.md),
there are \((P-1)m\) singular values \(\sqrt m\,|\lambda|\) with
\(\lambda\) an integer Walsh eigenvalue. The identity \(n=Pm+d_0\)
uses a corner of order \(0<d_0<m\). Thus \(n/m\) lies strictly
between two successive integers and none of these singular values
equals \(\sqrt n\). Any repair confined to rows and columns there
requires \(r+c\ge(P-1)m/2=(1/2-o(1))n\). In particular, a core from
this branch cannot pass the two-sided test after erasing \(o(n)\)
lines on each axis.

## When individually feasible rows complete a frame

Let \(R\) consist of \(n-h\) mutually orthogonal sign rows of length
\(n\). Suppose \(h\ge1\), and let \(U\) be any \(h\) independent sign
rows perpendicular to \(R\). Write \(u_i\) for the rows of \(U\).
They form a Hadamard completion precisely when the constant vector
\(\mathbf1\) is outside the linear span of the coordinatewise products
\(u_i\circ u_j\) for \(i<j\). In particular, suppose a common restriction
of these \(h\) rows to a set of coordinates makes them mutually
orthogonal. Then the full rows already complete \(R\). This criterion
allows dependencies among the pair products.

Put \(K=UU^{\mathsf T}/n\). The two formulas for the projector onto
the perpendicular space of \(R\) give
\[
 I-R^{\mathsf T}R/n= U^{\mathsf T}K^{-1}U/n .
\]
The left side has constant diagonal \(h/n\). Taking diagonals on the
right therefore gives
\[
       (h-\operatorname{tr}K^{-1})\mathbf1
             =2\sum_{i<j}(K^{-1})_{ij}(u_i\circ u_j).
\]
If the constant is outside the product span, \(\operatorname{tr}K^{-1}=h\).
Since \(\operatorname{tr}K=h\), equality in the arithmetic-harmonic
mean inequality forces \(K=I\). Conversely when \(K=I\), each product
has coordinate sum zero. A common orthogonal restriction gives the
same separation by averaging only its coordinates.

There is a quantitative test for an approximate restriction. Write
\(v_j\) for column \(j\) of \(U\), and let \(B=\sum_j w_jv_jv_j^{\mathsf T}\)
for any nonnegative weights summing to one. The projector identity
gives \(v_j^{\mathsf T}K^{-1}v_j=h\) for every \(j\), so
\(\operatorname{tr}(K^{-1/2}BK^{-1/2})=h\). The arithmetic-geometric
mean inequality on its eigenvalues gives \(\det B\le\det K\).
Suppose \(4\mid n\), \(R\) is nonempty, and \(K\ne I\). Normalizing
one retained row to ones makes every new row balanced. Thus some
off-diagonal entry of \(K\) has magnitude at least \(4/n\). Taking
the Schur complement of that two-by-two principal minor, its
remaining diagonal entries are at most one. Hadamard's determinant
inequality yields \(\det K\le1-16/n^2\). A single weighted
restriction with \(\det B>1-16/n^2\) therefore suffices.

These tests concern the *same* independently feasible sign rows on
all tested coordinates. The near-full frame theorem does not supply
such a basis or such a restriction at every order. Schur independence
as used for unique sign decompositions imposes independence of the
constant and all the products together. [Kueng and Tropp, §2](https://tropp.caltech.edu/papers/KT21-Binary-Component-I.pdf)
