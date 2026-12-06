# One rank test in characteristic five for seven missing columns

Let \(4\mid n\) and let \(A\) be an \((n-r)\)-by-\((n-7)\) sign matrix.
Suppose \(K=nI-AA^{\mathsf T}\) is positive semidefinite. If \(n>5r\),
then
\[
        \operatorname{rank}_{\mathbb F_5}K\le7
               \quad\Longleftrightarrow\quad
        \operatorname{rank}_{\mathbb R}K\le7 .
\]
In particular, for \(1\le r\le7\) and \(n>76r\) this single test
decides whether the given corner completes to a Hadamard matrix of
order \(n\). Here the [seven-column completion
theorem](sign_core_border_completion.md) supplies the sign factor and
the remaining rows. Positive semidefiniteness is a hypothesis throughout.

## The integral root lattice

Put \(N=n-r\). Switch each row of \(A\) by its original product of
signs and conjugate \(K\) by the same switches. Two rows at Hamming
distance \(d\) initially have off-diagonal entry \(7-n+2d\) in \(K\).
After the switches every entry is \(-1\bmod4\), including the diagonal
of seven. Take Gram vectors \(x_i\) of this new \(K\), and adjoin one
orthogonal coordinate to their space. With \(w_*=2e_{\rm last}\),
\[
             u_i=(x_i,1)/2,\qquad
             (w_*,u_i)=1,\qquad
             (u_i,u_j)=(K_{ij}+1)/4 .
\]
The \(u_i\) generate a positive integral lattice \(\Gamma\) by vectors
of squared norm two. Indeed their coordinates in any independent
subset are rational with a common denominator by the integral Gram.
Thus \(\Gamma\) is an orthogonal sum of root lattices of types \(A,D,E\),
and every \(u_i\) belongs to one component. [Coordinate models and
classification of root lattices](https://people.math.harvard.edu/~elkies/M272.19/sep30.pdf)

Let \(C\) be the Gram matrix of a simple-root basis of \(\Gamma\).
Project \(w_*\) onto each irreducible component, writing \(w_j\) for
the projections, \(a_j=\|w_j\|^2\), and \(s=\sum a_j\le4\).
Let \(\lambda\) list their integer pairings with the simple roots.
The matrix \(Z\) of the \(u_i\) in this basis maps \(\mathbb Z^N\)
onto the full basis lattice. In particular this surjection persists
over every prime field. We have
\[
           K=Z^{\mathsf T}(4C-\lambda\lambda^{\mathsf T})Z .
\]
Write \(R=\operatorname{rank}\Gamma\). Since the \(x_i\) are twice
the projections of \(u_i\) perpendicular to \(w_*\), their real rank
is \(R\) when \(s<4\) and \(R-1\) when \(s=4\). A failure of the
claimed rank test must therefore have \(R\ge8\), with \(R\ge9\) if
\(s=4\). Also \(\operatorname{rank}_{\mathbb F_5} C\le8\).

The type \(A_l\) has determinant \(l+1\) and loses exactly one rank
modulo five when \(5\mid l+1\): deleting an endpoint leaves determinant
\(l\). Each \(D_l,E_6,E_7,E_8\) determinant is one of \(4,3,2,1\), so
these types retain full rank at five. Thus the only possible losing
components are \(A_4,A_9\), and the total real rank is at most ten
(two \(A_4\)'s already use six modular dimensions). This puts a fixed
bound on the computation, independent of \(n\).

## Bounding how many rows the roots can represent

For each component choose a vector \(t_j\) satisfying
\(\lvert(t_j,u_i)\rvert=1\) on every represented root in it. Set
\(b_j=\|t_j\|^2\), \(c_j=\lvert(w_j,t_j)\rvert\), and
\(d=\max(0,2\max_j c_j-\sum_j c_j)\). Then
\[
        \frac{N}{n}\le
        \frac14\left(\sum_j b_j + \frac{d^2}{4-s}\right).       \tag{1}
\]
At \(s=4\) this bound is used only when \(d=0\), with the quotient
replaced by zero.

To prove (1), take plane vectors \(v_j\) of length one so that
\(\|\sum_j(w_j,t_j)v_j\|=d\). Segments of lengths \(c_j\) form a
closed polygon if the largest does not exceed the sum of the rest;
otherwise put the shorter ones opposite the longest. Define a linear
map \(T\) to that plane on each root component by
\(Tz=(t_j,z)v_j\). If \(w_0=w_*-\sum_j w_j\ne0\), extend \(T\)
on the line of \(w_0\) by \(Tw_0=-\sum_j(w_j,t_j)v_j\).
If \(w_0=0\), the stated condition \(d=0\) already gives \(Tw_*=0\).
Take \(T=0\) on any remaining perpendicular space. Then
\(\|T\|_F^2=\sum b_j+d^2/(4-s)\), with the stated convention.
For each row \(\|T(x_i,0)\|^2=4\|Tu_i\|^2=4\), since \(Tw_*=0\).
The sum of the outer products of the \(x_i\) has operator norm at most
\(n\), because its nonzero eigenvalues are those of \(K\preceq nI\).
Consequently \(4N\le n\|T\|_F^2\).

## The finite calculation

Choose simple roots in each component so \(w_j\) is dominant. Its
Dynkin labels, the pairings with the simple roots, are nonnegative
integers. The highest root has all coefficients positive, so the sum
of the labels is at most \(\sqrt{2a_j}\le\sqrt8<3\).
They cannot all vanish or consist of a single two, since the
component contains a root pairing to one. Hence it suffices to try
a single one or two distinct ones. If \(C_j\) is the Cartan matrix,
\(a_j=\lambda_j^{\mathsf T}C_j^{-1}\lambda_j\).

The choice \(t_j=w_j\) always works. The following additional choices
supply each bound in the table.

* In \(A_l\), write \(w_j\) in its \(l+1\) ordinary coordinates,
  subtracting the mean from integer levels \(0,1,2\). The last level
  may be empty. Every represented root joins the middle level to one
  of the outer levels. Put arbitrary signs on the middle vertices and
  zero elsewhere, or arbitrary signs on the outer vertices and zero
  in the middle, and then subtract the coordinate mean. Each resulting
  \(t_j\) pairs to a sign on every represented root. With \(a,b,c\)
  vertices in the three levels, the middle choice with sign sum \(y\)
  gives \(b_j=b-y^2/(l+1)\) and \(c_j=|y(a-c)|/(l+1)\).
  For the outer choice with sign sums \(z_0,z_2\), put \(z=z_0+z_2\).
  Then \(b_j=a+c-z^2/(l+1)\) and
  \(c_j=|2z_2-(b+2c)z/(l+1)|\).
* In \(D_l\), switch coordinates to make \(w_j\) nonnegative.
  An integral \(w_j\) has \(h\) coordinates equal to one and the
  others zero. A single two, or support on every coordinate, would
  preclude a height-one root. Such roots have exactly one coordinate
  in the support. Put arbitrary signs there to obtain \(b_j=h\) and
  \(c_j\) the absolute value of their sum. Alternatively put ones on
  its complement, giving \(b_j=l-h,\ c_j=0\). If \(w_j\) has
  half-integer coordinates, each is \(1/2\), except for at most one
  entry equal to \(3/2\). Replace that entry, if present, by \(-1/2\).
  On a root \(\pm e_i\pm e_j\), the pairing stays odd whenever it was
  one, and its magnitude is now at most one. The new values are
  \(b_j=l/4,\ c_j=|l/4-h|\), where \(h\) counts the replaced entries.
* In type \(E\) use \(t_j=w_j\).

For each unordered list of components retain \(s\le4\) and the real
rank conditions above. Row-reduce \(4C-\lambda\lambda^{\mathsf T}\)
over \(\mathbb F_5\), keeping ranks at most seven. Minimize (1) over
the supplied probes. To make the counts precise, the calculation
identifies reversals of the \(A_l\) levels, signed permutations of
the \(D_l\) coordinates, and \(E\)-labels with the same local norm.
For \(E\) the norm suffices: the Cartan matrix is invertible modulo five,
so its contribution to the rank-one update is exactly
\(\lambda_j^{\mathsf T}C_j^{-1}\lambda_j\bmod5\). This also explains
why merging these labels before the modular row reduction is harmless.

| Real root rank \(R\) | Lists surviving the modular test | Largest bound for \(N/n\) |
|---:|---:|---:|
| 8 | 32 | \(4/5\) |
| 9 | 4 | \(4/5\) |
| 10 | 0 | — |

The [exact replay](../tests/test_seven_column_rank_modulo_five.py)
constructs the Cartan matrices from their diagrams, enumerates the
labels, and verifies the table by prime-field row reduction and rational
arithmetic. Thus any failure of the rank implication would satisfy
\(N\le4n/5\), contradicting \(n>5r\). The reverse implication follows
by reducing the eight-row minors modulo five.
