# Completing from a sparse graph of candidate columns

Fix at least one perpendicular fourth-root column at order \(N\equiv2\bmod4\).
Let \(U\) be the complement of the fixed columns, of dimension \(w\), and
list distinct eligible fourth-root lines \(y_i\) there. Join two indices if
their columns have nonzero inner product. A catalogue completion selects
\(w\) perpendicular columns from this list. Additional equalities can
prescribe the number selected from specified subsets, as in the donor banks.

Two graph tests reduce the decision, using the physical entries rather
than any assumed independence between choices. They apply to a nonnegative
resolution \(N\Pi_U=\sum_i\alpha_i y_i y_i^*\). They also locate the
possible support of any **real dependence** \(\sum_i t_i y_i y_i^*=0\),
whose coefficients may have either sign. Put \(v_i=y_i/\sqrt N\).

### What can happen at one vertex?

A weight one in a nonnegative resolution is perpendicular to all other
positive columns. A weight strictly between zero and one must have at
least three positive neighbors. Indeed, applying the operator identity
to \(v_i\) gives
\[
 (1-\alpha_i)v_i=\sum_{j\sim i}\alpha_j(v_j^*v_i)v_j .
\]
Zero neighbors are impossible and one neighbor would be proportional to
\(v_i\). If there are exactly two, the three lines lie in a plane. Dephase
the center to ones. A flat mixture \(a+bu\) of two independent flat words
can take constant modulus on three distinct fourth-root values of \(u\)
only if \(ab=0\): the condition on \(\operatorname{Re}(\bar a b\,u)\)
puts the three points on a straight line. Thus the two neighbors are
constant on the same two classes. After separate scalar phases they are
\((1,z)\) on those classes for distinct \(z\in\{-1,i,-i\}\). Write the
class sizes \(pN,qN\), with \(p+q=1\). The two class indicators lie in
the eligible span. If \(p=q\), orthogonality of any fixed prefix column
to either indicator requires an odd number of fourth roots to sum to
zero, impossible modulo \(1+i\). Hence \(p\ne q\).

Subtract the second class equation from the first. Each neighbor
contributes its real coefficient times
\[
       (1-z)(p+q\bar z)=(p-q)(1-\operatorname{Re}z)-i\operatorname{Im}z .
\]
With positive coefficients the real parts have the same nonzero sign.
For a real dependence, the left coefficient \(1-\alpha_i\) is replaced
by \(-t_i\ne0\), and the neighbors have coefficients \(t_j\). Here too
the difference cannot vanish: any two of the three displayed complex
numbers, indexed by \(z=-1,i,-i\), are linearly independent over the
reals at \(p\ne q\). Thus the support of a signed dependence also has
minimum degree at least three.

### What can happen between two vertices?

For any two perpendicular catalogue probes \(v_j,v_k\), sandwich the
projection identity between \(v_j^*\) and \(v_k\). Its left side is zero.
Only common neighbors contribute on the right, each with a nonzero
factor \((v_j^*v_i)(v_i^*v_k)\). The identical statement holds for a
signed dependence. If exactly one possible common neighbor remains,
its coefficient must be zero. This test uses the original probes,
including those already ruled out as terms in a resolution. Delete the
forced zeros and repeat until no new zero follows.

On the surviving graph, consider a vertex \(i\). Link two of its
neighbors when they are themselves adjacent or have another remaining
common neighbor besides \(i\). All neighbors of \(i\) in a positive
fractional support, or in a signed dependence, must be linked in
pairs. They number at least three. If this auxiliary graph contains
no triangle, discard \(i\) as a possible member of such a support,
then repeat on the remaining vertices. A vertex discarded at this
stage can still have weight one. The final set \(C\) contains every
possible fractional support and every signed dependence support.
It is contained in the ordinary graph 3-core. A catalogue without
triangles or four-cycles has \(C=\varnothing\), since two distinct
neighbors of a vertex there are neither adjacent nor joined via a
second common neighbor.

### The exact decision

On the \(K\) labels surviving the forced-zero test, form the real
integer Gram matrix \(L_{ij}=|y_i^*y_j|^2\). Solve
\[
 L\alpha=N^2\mathbf1,\qquad \sum_i\alpha_i=w
\]
together with the prescribed count equations. These give the full
projector identity over the reals. The first equation makes the
residual orthogonal to every \(y_i y_i^*\) in the Frobenius inner
product. Its squared norm is then \(N^2(w-\sum_i\alpha_i)\), which
the second equation sets to zero.

Any difference between two real solutions is a signed dependence
supported on \(C\). Thus every free coordinate in row-reduced echelon
form lies in \(C\). If the affine solution dimension is \(h\), the
solver tests at most \(2^h\) binary tuples. It recovers all pivot
coordinates from each tuple and checks the resulting column inner
products and counts before returning a literal square. With empty
\(C\), the outer products are independent, the real solution is
unique if consistent, and no branching is needed. A negative result
excludes a completion from these prescribed lines and counts.
[Solver](../code/quaternary_sparse_catalogue.py) ·
[Exact replays](../tests/test_quaternary_sparse_catalogue.py)
