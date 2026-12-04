# Two rows and two columns perpendicular to every other line on their axis

Let \(a<b\) be Hadamard orders divisible by four, \(d=b-a\) and \(n=a+b\),
with \(\sqrt b=o(d)\) and \(d=o(b)\). Start with a successful
[two-axis signed boundary](two_axis_score_extension.md). Thus \(A\)
is an order-\(a\) Hadamard matrix, \(B,C\) are \(a\)-by-\(b\) sign
matrices with \(BB^{\mathsf T}=CC^{\mathsf T}=bI_a\), and the sign
words \(z,w\) of length \(a\) and \(y,v\) of length \(b\) satisfy
\[
 By=Az,\quad Cv=A^{\mathsf T}w,\quad B_{*,1}=w,\quad C_{*,1}=z,\quad
 y_1=v_1=s_0 .
\]
In the square \(X=\left(\begin{smallmatrix}A&B\\ C^{\mathsf T}&Z\end{smallmatrix}\right)\),
the added row and column are at the first positions of the lower and
right blocks. They are \((z^{\mathsf T},-y^{\mathsf T})\) and
\((w;-v)\).

For all sufficiently large \(b\), choose any native row \(k\) and
native column \(\ell\) such that
\[
                  |(Az)_k|\le d/4,\qquad
                  |(A^{\mathsf T}w)_\ell|\le d/4.                        \tag{1}
\]
There is a sign corner \(Z\) with the prescribed row and column for
which **the added row and row \(k\) are each perpendicular to every
other row, and the added column and column \(\ell\) are each
perpendicular to every other column**. For each fixed boundary (1)
excludes at most \(16a^2/d^2=o(a)\) labels on either axis, since
\(\|Az\|^2=\|A^{\mathsf T}w\|^2=a^2\). Each pair of qualifying labels
can have its own corner. The original \(a+1\) mutually perpendicular
rows and \(a+1\) mutually perpendicular columns remain in the square.
Given the signed boundary and the chosen labels, the routine
\(\mathtt{finish\_native\_pair}\) fills these rectangles and checks the
four complete lines by integer inner products.
[Executable construction](../code/two_global_join_lines.py)

## The four rectangles and their sums

Put \(F=\operatorname{diag}(v)Z\operatorname{diag}(y)\); its first
row and first column must both be constant \(-s_0\). Let
\(\alpha=A_{k,*}^{\mathsf T}\), \(\beta=A_{*,\ell}\), write \(\circ\)
for entrywise multiplication, and define the sign words
\[
                   P=y\circ B_{k,*}^{\mathsf T},\qquad
                   Q=v\circ C_{\ell,*}^{\mathsf T}.
\]
The four required conditions on the corner are
\[
 \begin{array}{ll}
 F\mathbf1=r=v\circ C^{\mathsf T}z-ns_0e_1, &
 FP=t=-v\circ C^{\mathsf T}\alpha,\\
 F^{\mathsf T}\mathbf1=c=y\circ B^{\mathsf T}w-ns_0e_1, &
 F^{\mathsf T}Q=u=-y\circ B^{\mathsf T}\beta .
 \end{array}                                                            \tag{2}
\]
For example, a lower row \(i>1\) has product
\(C_{*,i}^{\mathsf T}z-(Zy)_i\) with the added row and product
\(C_{*,i}^{\mathsf T}\alpha+(Z B_{k,*}^{\mathsf T})_i\) with row
\(k\). These vanish by the first line of (2). The term at \(e_1\)
accounts for the added row's product \(n\) with itself. The same
calculation applies to columns; products among the native rows or
among the native columns already have their required values.

All four row and column totals in (2) are compatible:
\[
 \mathbf1^{\mathsf T}r=\mathbf1^{\mathsf T}c,\quad
 \mathbf1^{\mathsf T}t=P^{\mathsf T}c=-a w_k,\quad
 Q^{\mathsf T}r=\mathbf1^{\mathsf T}u=-a z_\ell,\quad
 Q^{\mathsf T}t=P^{\mathsf T}u=-bA_{k\ell}.
\]
The first equality uses \(z^{\mathsf T}Cv=w^{\mathsf T}By\). For the
second, \(-\alpha^{\mathsf T}Cv=-a w_k\), while
\((BB^{\mathsf T}w)_k-ns_0 P_1=(b-n)w_k\). The third follows by
transposition and the fourth by \(CC^{\mathsf T}=BB^{\mathsf T}=bI_a\).
The pinned first row realizes \(r_1=-bs_0,\ t_1=-s_0\sum_j P_j\);
the first column realizes \(c_1=-bs_0,\ u_1=-s_0\sum_i Q_i\).

Split the remaining columns by \(P_j=\delta\) and the remaining rows
by \(Q_i=\gamma\), where \(\gamma,\delta\in\{-1,1\}\). In rectangle
\((\gamma,\delta)\) the prescribed signed row and column sums are
\[
   R_{i,\delta}=(r_i+\delta t_i)/2+s_0{\bf1}_{P_1=\delta},\qquad
   S_{\gamma,j}=(c_j+\gamma u_j)/2+s_0{\bf1}_{Q_1=\gamma}.
                                                                         \tag{3}
\]
For instance, \((r_i+\delta t_i)/2\) is the required sum over all
columns of that sign, including the pivot if \(P_1=\delta\).
The indicators of the two full groups are
\((\mathbf1+\gamma Q)/2\) and \((\mathbf1+\delta P)/2\).
The four compatibility identities give equal row and column totals
on multiplying by these indicators. Removing the realized first row
and column subtracts the same pinned entries from both totals. Thus
(3) has equal totals in each of the four separate rectangles.

## Parity and room at the ends of the degree ranges

Write \(h_k=(Az)_k\). Including the pivot, the \(P=\delta\) group
has \((b+\delta h_k)/2\) columns because \(By=Az\). For \(i>1\) its
required signed sum is
\[
  (r_i+\delta t_i)/2
       =v_i\sum_{j:\,z_j=-\delta A_{kj}} C_{ji}z_j .
\]
It is a sum of \((a-\delta h_k)/2\) signs. Its parity agrees with
the size of the full group, as the two counts differ by the even
integer \(d/2+\delta h_k\). Removing a pinned entry changes the
parity of its row sum and its group size together. If \(q\) is the
remaining width, it follows that \((q+R_{i,\delta})/2\) is an
integer and that
\[
                q-|R_{i,\delta}|\ge d/2+\delta h_k-2 .
\]
The same arguments for columns use \(h_\ell'=(A^{\mathsf T}w)_\ell\)
and the full group size \((b+\gamma h_\ell')/2\).

In a rectangle of height \(p\) and width \(q\), write
\[
           D_i=(q+R_{i,\delta})/2,\qquad
           E_j=(p+S_{\gamma,j})/2 .
\]
These are the desired numbers of plus signs. Every \(D_i\) is
between \(h=d/8-1\) and \(q-h\), and every \(E_j\) between \(h\)
and \(p-h\), by (1). Both \(p\) and \(q\) are
\((1/2+o(1))b\). We also have
\[
     \sum_i|D_i-q/2|+\sum_j|E_j-p/2|=O(b^{3/2}).                        \tag{4}
\]
Indeed the four vectors \(C^{\mathsf T}z,C^{\mathsf T}\alpha,
B^{\mathsf T}w,B^{\mathsf T}\beta\) each have squared norm \(ab\).
After excluding the first coordinate, (3) therefore has Euclidean
norm \(O(b)\) on either axis of the rectangle. Cauchy–Schwarz gives
(4). Also \(\sum_iD_i=\sum_jE_j\), by the signed totals above.

## Realizing the rectangle

The Gale–Ryser inequalities require, for each set \(U\) of \(s\)
rows, that
\[
                     \sum_{i\in U}D_i\le\sum_{j=1}^q\min(s,E_j).
\]
Together with equal totals these conditions are sufficient for a
binary matrix with the specified degrees. Equivalently, use unit
capacities from every row to every column, row source capacities
\(D_i\) and column sink capacities \(E_j\). For fixed source-side
rows \(U\) the minimum cut over placements of the columns has
capacity \(\sum_{i\notin U}D_i+\sum_j\min(s,E_j)\). Integral maximum
flow then gives the required entries.
[Ryser, Theorem 2.1](https://doi.org/10.4153/CJM-1957-044-3)

For \(s\le h\), the right side is \(qs\); for \(s\ge p-h\), it is
the total column degree. Both inequalities follow at once. For
\(h<s<p-h\), replacing every row and column degree by \(q/2\)
and \(p/2\), respectively, gives a gap on the right of
\[
                  q\min(s,p/2)-sq/2=(q/2)\min(s,p-s).
\]
The total error in this comparison is \(O(b^{3/2})\) by (4), since
\(\min(s,\cdot)\) changes by at most the change of its argument.
The gap exceeds \(qh/2\), and \(qh/b^{3/2}\to\infty\). This proves
every cut inequality. Fill the four rectangles independently, convert
each binary entry to a sign, and undo the switches by \(v,y\). The
result is a sign matrix with the boundary and orthogonalities claimed.

## The normalized binary core

Move the added row and column to first position, then sign rows and
columns to make both entirely \(+1\). Delete that row and column, and
replace each remaining \(+1\) by one and \(-1\) by zero. For \(n=4m\)
this gives a binary \((4m-1)\)-square matrix with every row and
column sum \(2m-1\), since every unremoved line had total sign sum
zero before deletion. The row inherited from \(k\) meets every other
row in exactly \(m-1\) ones; the column inherited from \(\ell\) meets
every other column in exactly \(m-1\) ones. Indeed the corresponding
sign products were zero in the full matrix and become \(-1\) upon
deletion. The intersections between two unmarked lines outside the
prescribed orthogonal families are still unrestricted by this proof.
