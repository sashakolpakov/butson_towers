# A nearest fixed-margin repair of a Hadamard crop

Let \(n\ge4\) be a multiple of four. Take a normalized Hadamard matrix
of order \(N=n+d\), retain its positive border, and delete any \(d\)
other rows and \(d\) other columns. Denote the resulting sign square
by \(A\). Encode each positive sign in its \((n-1)\)-square core as
one, and each negative sign as zero, to get \(B\). A *repair* is a
binary core \(Y\) with all margins \(r=n/2-1\). A nearest repair
minimizes the number \(T\) of entries where \(Y\) differs from \(B\).
Write \(H(Y)\) for the square obtained by restoring signs and the
positive border. Its first row and column are perpendicular to all
the others on their respective axes.

If \(0<d=o(n)\), there is a nearest repair with \(O(d)\) changes in
every row and column. More precisely, each line needs at most its
own absolute margin error plus \(O(\sqrt d)\) changes. For this repair
the inner product of any two distinct rows, or any two distinct
columns, of \(H(Y)/\sqrt n\) has magnitude \(O(d/n)\). For **every**
nearest repair the root-mean-square inner product of distinct rows is
\(O(\sqrt d/n)\), and the same holds for columns. When \(d=0\) the
normalized rows and columns are orthonormal.

The uniform grid of source orders gives \(0<d\le(\log n)^{o(1)}\)
for every sufficiently large multiple of four \(n\). Thus a nearest
repair with exact margins has worst normalized inner product at most
\(n^{-1}(\log n)^{o(1)}\) at every such order. Nonetheless, when
\(0<d=o(\sqrt n)\), every Hamming-nearest repair of this crop has
at least one pair with nonzero inner product for sufficiently large
\(n\). [Source-order grid](friable_packet_orders.md) ·
[Distance from the crop to an exact endpoint](crop_edit_distance.md)

## Which fractional point has these nearest vertices?

Put \(v=n-1\) and \(\rho=r/v\). The relevant polytope consists of
the real \(v\)-squares with entries in \([0,1]\) and all margins
\(r\). Its vertices are exactly the binary repairs, by integrality
of the bipartite transportation problem with unit capacities.
The entrywise map \(x\mapsto 2x-1\) gives the signed core polytope
with margins \(-1\) and scales Frobenius distances by two.

Write \(b_i,c_j,\bar b\) for the row means, column means and overall
mean of \(B\). Let \(D\) be the largest absolute margin error among
all its rows and columns. With \(\theta=\min(\rho,1-\rho)\), set
\[
 \lambda=\frac{\theta}{\theta+4D/v},\qquad
 x_{ij}=\rho+\lambda(B_{ij}-b_i-c_j+\bar b).
\]
This point has all margins \(r\). The three means differ from
\(\rho\) by at most \(D/v\). Hence \(x_{ij}\) differs from
\((1-\lambda)\rho+\lambda B_{ij}\) by at most \(3\lambda D/v\).
For \(D>0\) the latter point lies at least
\((1-\lambda)\theta=4\lambda D/v\) from the endpoints of the unit
interval. For \(D=0\) we have \(x=B\).

Any positive scale small enough to keep the point in the cube gives
the same nearest vertices. The implementation takes the largest feasible
scale up to one along this direction and multiplies it by \(v/(v+1)\).
This also gives a strictly interior point when the crop already has the
target margins.

Every binary repair has squared norm \(vr\). Finding a nearest vertex
to \(x\) in Frobenius distance therefore amounts to maximizing its
inner product with \(x\). For two repairs, terms constant on rows or
columns cancel from this comparison. Since \(\lambda>0\), the
maximizers are exactly the maximizers of \(\langle B,Y\rangle\).
These are the Hamming-nearest repairs, since
\[
 \operatorname{dist}(B,Y)=\sum_{ij}B_{ij}+vr-2\langle B,Y\rangle .
\]
In particular one can find a first nearest repair by an integral
minimum-cost flow, assigning cost \(-B_{ij}\) to the unit-capacity
edge from row \(i\) to column \(j\).

## Moving edits between lines at the same cost

The following argument applies to any binary \(v\)-square. Assume
that for each ordered pair of distinct columns \(j,k\) there are at
least \(s>0\) rows with \(B_{ij}=1,\ B_{ik}=0\). Assume the same
property with rows and columns exchanged. Let \(D_\ell\) be the
absolute difference between the original margin of line \(\ell\)
and its target. Some nearest repair satisfies, on every line,
\[
 t_\ell\ \le\
 \max\left\{D_\ell+\frac{6T}{s},\ 2+\frac{3T}{s}\right\},
 \tag{1}
\]
where \(t_\ell\) counts the edits on that line.

Among the nearest repairs, take one minimizing \(\sum_\ell t_\ell^2\)
over both axes. Suppose row \(i\) violates (1) and has load \(t\).
Its additions and deletions together number \(t\), and their counts
differ in absolute value by \(D_i\). Each count thus exceeds \(3T/s\).
At most \(3T/s\) columns have load greater than \(s/3\), since the
column loads sum to \(T\). Choose a deletion in column \(j\) and an
addition in column \(k\), both of load at most \(s/3\).

At least \(s\) rows have the original pattern \((1,0)\) on these
columns. At most \(2s/3\) of those rows contain an edit in either
position. Among the remaining at least \(s/3\) rows there is a row
\(h\) of load \(t_h\le3T/s\), since the row loads also sum to \(T\).
Restore the two entries of row \(i\) to \((1,0)\) and change these
entries of row \(h\) to \((0,1)\). Every margin, both column loads
and the Hamming distance are preserved. The change in the sum of
squared loads is \(4(t_h-t+2)<0\). This contradicts the choice of
the repair. Transposing the argument gives (1) for columns as well.

Starting from any nearest repair, one may perform this exchange on
any line violating (1). The nonnegative integer \(\sum_\ell t_\ell^2\)
decreases at each exchange, so the procedure terminates with the
stated bound.

## The size of the repair and its Gram coefficients

In the normalized source every ordered pair of ordinary columns has
exactly \(N/4\) rows with pattern \((+,-)\), as follows from their
zero sums and orthogonality. The border row has pattern \((+,+)\).
After cropping there are consequently at least \(s=N/4-d\) rows
of the required type. The same count holds on transposing. For
\(d=o(n)\) we have \(s\sim n/4\).

The signed sum of an ordinary row of \(A\) is twice its binary
margin error and equals the negative sum of the \(d\) deleted signs.
Thus \(D_\ell\le d/2\). The indicator of the deleted columns has
squared norm \(d\). Multiplication by the full Hadamard matrix
multiplies this squared norm by \(N\), and its border coordinate
is \(d\). Summing squared margin errors on the retained ordinary rows
therefore gives at most \((Nd-d^2)/4=nd/4\). This holds for columns
as well. The sum of the absolute errors on each axis is consequently
at most \(\sqrt{vnd}/2\).

Correcting all row margins takes \(L_R\) flips, where \(L_R\) is
their initial total absolute error. The resulting total column error
is at most \(L_C+L_R\), where \(L_C\) is the original column total.
While one column has excess degree, another has a deficit. The first
has a one and the second a zero in some common row because the first
has larger degree. Exchanging those entries costs two flips and
reduces the column error by two. Hence
\[
 T\le 2L_R+L_C\le \tfrac32\sqrt{vnd}.
 \tag{2}
\]
Together (1) and (2) give \(t_\ell\le D_\ell+O(\sqrt d)\) for the
selected repair. The inner product of two original cropped rows has
magnitude at most \(d\), since the deleted \(d\) terms complete it to
zero. Each edit in either row changes the inner product by at most
two. Consequently a pair \(i,h\) in the repaired matrix has inner
product of magnitude at most \(d+2(t_i+t_h)=O(d)\), and the argument
also bounds column pairs. [Original total-edit estimate](cropped_core.md)

For any nearest repair define
\(F=\|H(Y)H(Y)^{\mathsf T}-nI\|_F^2\). The original crop has Gram
defect of Frobenius norm at most \(n\sqrt d\). The edit matrix
\(Z=H(Y)-A\) has Frobenius norm \(2\sqrt T\), and
\(\|A\|_{\rm op}\le\sqrt N\). Expanding the Gram matrix gives
\[
 \sqrt F\le n\sqrt d+4\sqrt{NT}+4T=O(n\sqrt d)
\]
by (2) for \(1\le d\le n\). The two Gram matrices have the same
squared defect by their singular values. On each axis, the mean
square inner product between distinct rows or columns normalized to
unit length is \(F/[n^3(n-1)]\). This gives the claimed root-mean-square
bound without any choice among nearest vertices.

There is also a spectral description for the nearest vertex chosen
by the load-balancing exchanges. Write the parent as
\([A\ B_1; C_1\ S]\), with \(S\) of side \(d\).
The equalities \(A^{\mathsf T}A=NI-C_1^{\mathsf T}C_1\) and
\(C_1 C_1^{\mathsf T}=NI-SS^{\mathsf T}\) show that the singular
values of the crop are \(\sqrt N\) repeated \(n-d\) times and
the \(d\) singular values of \(S\), each at most \(d\).
Here \(d=o(\sqrt n)\) ensures that \(C_1\) has full row rank.
The signed edit matrix has absolute row and column sums at most
twice the respective maximum edit loads. Its operator norm is
bounded by the geometric mean of those two bounds, hence is
\(O(d)\). The singular-value perturbation bound gives
\(n-d\) singular values of the repaired square equal to
\(\sqrt{n+d}+O(d)\), and the remaining \(d\) are \(O(d)\).
Along the uniform grid this leaves at most \((\log n)^{o(1)}\)
exceptional directions at every sufficiently large admissible order.

The [exact nearest-vertex routine](../code/nearest_margin_crop.py)
maximizes the rational linear objective by integer flow and has a
separate entry point for balancing the edits of a nearest crop repair.

## Distance from exact orthogonality

When \(0<d=o(\sqrt n)\), any exact Hadamard matrix at the target
order differs from the original crop in at least
\[
 (1/\pi-o(1))\,n\sqrt d\,\log(n/d^2)
\]
positions. The logarithm tends to infinity. Equation (2) puts every
Hamming-nearest repair strictly inside this distance for sufficiently
large \(n\). More quantitatively, the same crop-distance theorem
gives \(F\ge(1-o(1))n^2d\) for every such repair. For the selected
repair in (1) all off-diagonal Gram entries are \(O(d)\), so a uniform
distinct pair on either axis has nonzero inner product with probability
at least \(c/d\) for an absolute \(c>0\). Small normalized inner
products thus coexist with many nonorthogonal pairs, even as the
normalized worst inner product tends to zero.
[Crop-distance theorem and energy bound](crop_edit_distance.md)
