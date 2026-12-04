# A linear bound for the first half-integral checkerboard similarity

Write \(n=4m\). Let \(\sigma_n\) be the least positive multiplier
\(u\) for which there is an odd integer square matrix \(M\) with
\(MM^{\mathsf T}=4uI_n\). Equivalently, \(M/2\) is a half-integral
similarity preserving the checkerboard lattice and its dual. The norm
of a row gives \(u\ge m\), with equality exactly for an ordinary
Hadamard matrix. For every fixed \(\epsilon>0\) and all sufficiently
large \(n=4m\), the construction below gives
\[
 m\le \sigma_n\le 3m+O_\epsilon(m^{17/30+\epsilon}).
\]
It gives a matrix \(M\) with at most \(O_\epsilon(n^{47/30+\epsilon})\)
entries outside \(\{-1,1\}\). The norm of the exceptional entries
accounts for the excess multiplier.
[Checkerboard equivalence](theta_checkerboard_similitudes.md)

## Replacing one coordinate group by three

Take an odd \(r\) for which a Williamson matrix \(H\) of order
\(4r\) exists. In its quaternion coordinates this is an \(r\)-by-\(r\)
array of four-dimensional blocks \(H_{ij}\). Turyn writes each block
as **right** multiplication by a quaternion with all four coefficients
in \(\{-1,1\}\). Thus every block has sign entries and commutes with
the same matrix \(T\) of **left** multiplication by
\(\mathbf i+\mathbf j+\mathbf k\). In particular
\(TH_{ij}T^{\mathsf T}=3H_{ij}\), because
\(TT^{\mathsf T}=3I_4\). Reversing both multiplication conventions gives
the same argument. Turyn's theorem supplies this form for
\(r=(q+1)/2\) at every prime power \(q\equiv1\pmod4\).
[Turyn, pp. 319–320](https://doi.org/10.1016/0097-3165(72)90095-7)

For any odd \(m\) between \(r\) and \(3r\), take \(h_i\in\{1,3\}\)
with \(\sum_i h_i=m\), using \((m-r)/2\) threes. Replace coordinate
group \(i\) by \(h_i\) copies of \(\mathbb R^4\). Define an isometric
embedding \(E:\mathbb R^{4r}\to\mathbb R^{4m}\) by placing the block
\(T_i/h_i\) in each copy of group \(i\), with \(T_i=I_4\) for a
singleton and \(T_i=T\) for a triple. Indeed
\(T_i^{\mathsf T}T_i=h_iI_4\), and the projection \(P=EE^{\mathsf T}\)
simply averages the copies of each group.

By four squares take an integral quaternion of norm \(r\), and let
\(Q\) act by its multiplication matrix on each four-dimensional copy.
Then \(QQ^{\mathsf T}=rI_{4m}\) and \(Q\) commutes with \(P\).
Set
\[
                  M=3EHE^{\mathsf T}+6Q(I-P).
\]
On the image of \(E\) the first summand has Gram \(36rP\) since
\(HH^{\mathsf T}=4rI\). The second has Gram \(36r(I-P)\), and the
cross products vanish. Hence \(MM^{\mathsf T}=36r I_{4m}\).

Between copies in groups \(i,j\), the first summand has block
\(3T_iH_{ij}T_j^{\mathsf T}/(h_i h_j)\). For two singletons this
is \(3H_{ij}\). For two triples it is exactly \(H_{ij}\). For one of
each it is \(TH_{ij}\) or \(H_{ij}T^{\mathsf T}\), whose entries
are sums of three signs since each row and column of \(T\) has three
nonzero signs. All three cases give odd integers. The second summand
is supported within individual groups and adds only even entries:
its blocks there are \(6(\delta_{xy}-1/h_i)Q_0\), where \(Q_0\) is
the integral four-dimensional multiplier. This proves
\(\sigma_{4m}\le9r\).

## Choosing the order and counting the signs

For odd \(m\), choose a prime \(q\equiv1\pmod4\) just above
\(2m/3\). The prime number theorem in this fixed progression suffices
to take \(q=2m/3+o(m)\). For the stated error term one can take
\(q=2m/3+O_\epsilon(m^{17/30+\epsilon})\) by the short-interval
progression theorem with modulus four. Prime powers of exponent at
least two contribute \(O(\sqrt m\log^2 m)\) to the von Mangoldt
weight and hence do not exhaust the interval. Then \(r=(q+1)/2\) is
odd, \(r\le m\le3r\) for large \(m\), and \(9r=3m+
O_\epsilon(m^{17/30+\epsilon})\).
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

There are \((3r-m)/2\) singleton groups. The positions incident to
them number \(O(m(3r-m))\). Within individual groups there are at
most \(144r\) further positions. At every other position the entry
is an unchanged Williamson sign. This proves the stated count.

For general \(m=2^s m_0\) with \(m_0\) odd, use an ordinary Hadamard
matrix if the dyadic existence bound applies. Otherwise
\(m_0\to\infty\) as \(m\to\infty\) and \(2^s=m_0^{o(1)}\).
Tensor the above odd matrix at \(m_0\) with the Sylvester matrix of
order \(2^s\). This multiplies the multiplier by \(2^s\) and the
number of exceptional entries by \(2^{2s}\). Using a smaller positive
\(\epsilon\) in the odd case absorbs these factors in the asserted
errors. The odd numerator gives the required two-sided checkerboard
similarity also at even multiplier.
[Dyadic existence bound](symmetric_hadamard_orders.md)

## What the sign entries force

Write \(s=(3r-m)/2\) for the number of singleton groups and
\(t=(m-r)/2\) for the number of triples in the odd-order-parameter
construction. Fix a triple group and one quaternion coordinate. The
three corresponding rows of \(M\) agree outside the 12 columns of
that group, since only the local correction distinguishes the copies.
Rounding each entry to its sign therefore gives pairwise inner products
at least \(n-24\) for these rows. Even if every nonsign is replaced
independently, the rows still agree at \(n-12-4s\) common ordinary
positions from the other triples. Their pairwise inner products are
then at least \(n-24-8s\).

In fact any ordinary Hadamard matrix of this order must change at
least \(4t(3n/4-12-4s)\) of the **existing sign entries** of \(M\).
Three orthogonal sign rows have \(3n/2\) pairwise disagreements in
total. A column contributes either zero or two, so the three signs
differ in exactly \(3n/4\) columns. At least \(3n/4-12-4s\) of
these columns were unanimous ordinary signs. Sum over the \(4t\)
disjoint triples of rows. As \(m\) grows through odd values the
resulting lower bound is \((1/4-o(1))n^2\). Thus a sparse set of
exceptional entries can carry enough norm to make the weighted rows
orthogonal even when a positive proportion of their signs must change.

A weight-three weighing matrix cannot remove the factor three from this
construction once five or more groups are tripled. Indeed, suppose
\(WW^{\mathsf T}=3I_n\), with entries \(0,\pm1\), and \(D=MW/3\) is
integral. Then \(D\) is odd and has Gram \(12r I_n\). For one fixed
coordinate in a tripled group, let \(d_1,d_2,d_3\) be its three
rows of \(D\). If \(q_x\) places the corresponding row of \(Q_0\) in
copy \(x\) and is zero elsewhere, then
\(d_x-d_y=2(q_x-q_y)W\). Hence \(\sum_x d_x\equiv2\sum_xq_xW\pmod3\).
If \(e\) of the four quaternion coefficients are nonzero modulo three,
at most \(9e\) coordinates survive on the right: each of three copies
contributes at most \(e\) rows of \(W\), each of weight three. The
centroid \((d_1+d_2+d_3)/3\) has squared norm \(4r\) by orthogonality.
Outside these at most \(9e\) coordinates it is an odd integer. At every
coordinate its magnitude is at least \(1/3\). Thus \(4r\ge n-8e\),
which gives \(t=(m-r)/2\le e\le4\). This obstruction is independent
of the chosen weighing matrix.

## A limit on local corrections

Consider the same averaging construction with arbitrary positive group
sizes \(h_1,\ldots,h_r\), allowing each copy an orthogonal choice of
four-dimensional coordinates. Suppose the coarse map is
\(\sqrt\kappa\,H\), while the correction acts only within the
individual groups. A four-by-four block \(B\) between copies of
distinct groups then satisfies
\(BB^{\mathsf T}=4\kappa I_4/(h_i h_j)\), since every quaternion
block of \(H\) has Gram \(4I_4\). If \(B\) has odd integer entries,
each row has squared norm congruent to four modulo eight. Hence
\(\kappa/(h_i h_j)\) is an odd positive integer for every \(i\ne j\).
For \(r\ge3\) all group sizes have the same two-adic valuation, and
they are all odd if their sum \(m\) is odd.

Order the group sizes decreasingly. The full row norm on the coarse
space forces \(u=\kappa r\). If \(h_2\ge3\), then
\(u/m\ge h_1h_2r/m\ge h_2\ge3\). If only \(h_1=h\ge3\) is
enlarged, then \(u/m\ge hr/(r+h-1)\ge3r/(r+2)\). Thus every
nontrivial inflation of this type at odd \(m\) has ratio at least
\(3-o(1)\) as \(r\to\infty\). Lowering the leading constant requires
a change in the coarse map or a correction coupling distinct groups.

## Finite check

At \(r=3\) take \(A=J_3\) and \(B=C=D=J_3-2I_3\). These symmetric
commuting matrices have \(A^2+B^2+C^2+D^2=12I_3\). Using their
entries for right multiplication in \(H_{ij}\), and taking \(Q_0\)
to be right multiplication by \(\mathbf i+\mathbf j+\mathbf k\),
gives the following exact check. In each case integer matrix
multiplication gives both Grams \(108I\) and all entries are odd.

| Tripled groups | Width | Entries of absolute value one |
| ---: | ---: | ---: |
| 0 | 12 | 0 |
| 1 | 20 | 180 |
| 2 | 28 | 504 |
| 3 | 36 | 972 |


The [entry evaluator](../code/theta_linear_multiplier.py) selects a prime
Williamson source or the ordinary dyadic construction directly from
\(m\). For example, `linear_multiplier(11)` gives order 44, multiplier
63 and a zero-based `entry(i, j)` method. To replay the table, pass its
four cyclic first rows and any subset of the three group indices to
`WilliamsonMultiplier(rows, tripled_groups, quaternion=(0, 1, 1, 1))`.
Only the source and the copy indices need to be stored.
Run `python -m pytest -q theory/tests/test_theta_linear_multiplier.py`
from the repository root for the literal projection, both Gram checks,
and a one-group example in which division by three succeeds.
