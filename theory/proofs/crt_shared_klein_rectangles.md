# Sharing the Klein coordinate between two rectangular constructions

For every sufficiently large multiple \(n\) of sixteen there is a symmetric
sign square of rank \(n-o(n)\) in which a uniform distinct row pair, or
a uniform distinct column pair, has nonzero inner product with probability
\[
       O\!\left(\frac{(\log n)^2(\log\log n)^8}{n}\right).
\]
The two tests use the same square. The [construction at multiples of
64](crt_private_rectangles.md) uses a Klein four-group in its spatial
matrix and a second one in its private rectangle. Both tests of spatial
agreement can be carried out with a single Klein coordinate.

## A rectangle with shared spatial coordinates

Let \(D\) be any product of the odd coordinate groups in the
[compatible Hadamard construction](crt_pair_probability.md#hadamard-matrices-with-compatible-coordinate-sums),
including the empty product. Write \(K=\mathbb F_2^2\).
For comparable positive integers \(u,v\), put \(m=\min(u,v)\).
There is a sign rectangle with rows indexed by \(K\times D\times[u]\)
and columns by \(K\times D\times[v]\). If the \(K\times D\) positions of
two rows differ, their inner product is zero. At the same such position,
two independently uniform private labels in \([u]\) give a nonzero inner
product with probability at most
\[
                      C(1+\log m)^{10}/m.                         \tag{1}
\]
The same statements hold for the columns. When \(u=v\) the rectangle
can be symmetric. Its rank is at least \((1-o(1))4|D|m\) as
\(m\to\infty\), uniformly in \(D\).

Use the [rectangular multiplicity construction](crt_private_rectangles.md#a-rectangular-version-of-the-compatible-product-bound)
at the two widths \(4u,4v\). Thus **each private label** on a given axis
encodes one smaller type, a copy index, and the retained *odd* coordinates
of that type. The Klein coordinate is supplied by the external label.
In each pair of smaller types, use the Hadamard on the common group
\(K\times D\) times the product of the odd private coordinates shared
by those types. The phrase “on the common group” means one compatible
kernel on the full list of factors in its inherited order. There is
only one Klein group. Repetition of an underlying prime between \(D\)
and a private factor causes no difficulty: coprimality is only used
among the private moduli when choosing their multiplicities. The
matrix composition and its coordinate sums hold for repeated factors
as well.

For two rows, in each summation type remove all private coordinates seen
by just one of the two kernels by the ordinary coordinate-sum identity.
The answer is a multiple of a Hadamard row inner product on all common
coordinates, including every coordinate of \(K\times D\). This gives
the first assertion. At one fixed common position the remaining
agreement probability is the private CRT count, with the Klein
agreement probability removed. This costs a factor four in its bound.
For clarity, if the odd private product has size \(P\), its omitted
sizes are \(d_j\) (including 1 for the full type), and the private
row-type probabilities are \(\pi_i\), the same union bound is
\[
                 (\textstyle\sum_j d_j)(\sum_i\pi_i d_i)^2/P .
\]
The private construction has \(P\asymp m/(1+\log m)^{5+o(1)}\);
more precisely its displayed estimates for \(P,\sum d_j\) give (1).
Transposition gives the column calculation. For bounded \(m\), use
the same full Hadamard on \(K\times D\) in every private block and
enlarge \(C\).

Use the full-type allocation in the [rank proof](crt_private_rectangles.md#keeping-n-on-independent-rows).
Its full-to-full block has the copy-sign rectangle of full possible
rank tensored with the spatial Hadamard of order \(4|D|P\). These full
copies account for \((1-o(1))m\) private labels on the smaller side.
This gives the stated rank, and the copy signs preserve the agreement
argument.

## Exact widths at multiples of sixteen

Write \(N=n/4\), \(X=\log N\), \(Y=\log X\). Use the factors \(d_i\),
the product \(L\), and the \(q\) padded types from the
[high-rank width choice](crt_private_rectangles.md#keeping-n-on-independent-rows).
Here \(q\asymp X/Y\), each omitted size \(d_i=O(X^4)\) appears for
one or two types, and the tag lengths \(T_i\in\{T_A,T_B\}\) obey
\(q\le T_i=(1+o(1))q\), \(\gcd(T_A,T_B)=4\), and \(\gcd(T_i,d_i)=1\).
Both banks occur on \(\asymp q\) types. Put
\[
                         g=N/(L\textstyle\sum_iT_i)\asymp Y .
\]
We now need \(n=4\sum_i T_i b_i L/d_i\), where the private counts
\(b_i\) may have any parity. For each distinct \(d\), assign the
residue of \(N\bmod d\) to its first type and zero to any duplicate.
Choose \(b_i\) with \(T_i b_i L/d_i\) equal to its assigned residue
modulo \(d_i\), in \([(g-4)d_i,(g-3)d_i)\). These choices are positive
for large \(n\). Then
\[
           \Delta=(N-\textstyle\sum_i T_i b_i L/d_i)/L
                \in (3\textstyle\sum_iT_i,4\textstyle\sum_iT_i].
\]
It is an integer divisible by four because \(4\mid N,T_i\) and \(L\)
is odd. In particular \(\Delta/4>(T_A/4)(T_B/4)\) for large \(n\).
The two latter integers are coprime, so \(\Delta=xT_A+yT_B\) with
nonnegative \(x,y=O(q)\). For instance, solve for the coefficient
of \(T_B/4\) modulo \(T_A/4\) with its least nonnegative representative.
Distribute the increments \(b_i\gets b_i+d_i\) among the respective
banks. Every type needs \(O(1)\) increments, and \(b_i/d_i=g+O(1)\)
uniformly. The widths are now exact.

For types \(i,j\), let \(D_{ij}\) contain the odd spatial coordinates
they both retain, and let \(h_{ij}=d_j/\gcd(d_i,d_j)\).
Type \(i\) has \(u=b_i h_{ij}\) labels private to that pair,
while type \(j\) has \(v=b_j h_{ji}\). Their ratio is \(1+O(1/g)\).
Use the rectangle above on \(K\times D_{ij}\) with these private
counts. Transpose it for the reverse pair and take a symmetric square
on the diagonal. Multiply each entry by the two tag signs
\(w_{ij}(s)w_{ji}(t)\) of the original outer construction.

Two different row types are orthogonal through every column type by
the tag words. For rows of the same type \(i\), the common positions
in \(K\times D_{ij}\) must agree for type \(j\) to contribute. At each
such position (1) bounds the mean number of potentially contributing
partners by \(O(T_i(1+\log m)^{10})=O(q Y^{10})\), because
\(u/v\asymp1\) and \(m\le O(YX^8)\). Summing over the \(q\) column
types gives \(O(q^2Y^{10})=O(X^2Y^8)\). Division by \(n-1\) proves
the probability bound. Finally the tag words put distinct ordered
blocks in orthogonal domain and image spaces. Their ranks therefore
add, and each block has rank at least
\((1-o(1))4|D_{ij}| b_i h_{ij}\). Since \(q/T_i\to1\) uniformly,
their sum is \((1-o(1))n\). This argument gives an upper bound on failed
pairs; the strict mixed-pair stopping estimate remains open.
