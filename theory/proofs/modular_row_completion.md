# Completing a modular Hadamard matrix from orthogonal rows

Let $Y$ be an $n$-by-$n$ sign matrix satisfying
$Y^{\mathsf T}Y\equiv nI\pmod M$. Suppose that $n-k$ specified rows are
mutually orthogonal, where $1\le k\le n$.

**Theorem.** If $M>2k$, then $Y$ is a real Hadamard matrix. If $M=2k$,
one can make $Y$ a real Hadamard matrix by choosing a set of columns
and negating the entries of those columns in the $k$ remaining rows.
At this boundary, a nonzero Gram error requires $k\mid n$. The same
statements hold with rows and columns exchanged if the congruence is
available on the other side.

At modulus 128, for example, a witness with $n-64$ mutually orthogonal
rows can be completed at its own order. If $64\nmid n$, it was already
Hadamard. The theorem takes the orthogonal rows as input. Existence of
a 128-modular witness at every admissible order leaves open how many
mutually orthogonal rows one can guarantee in the witness.

## Proof

Write $R$ for the $n-k$ orthogonal rows and $U$ for the other $k$ rows.
Define two integer matrices
\[
             A=U^{\mathsf T}U,\qquad K=nI-R^{\mathsf T}R.
\]
Since $RR^{\mathsf T}=nI$, the matrix $K/n$ is an orthogonal projection
of rank $k$. In particular $K^2=nK$. Both $A$ and $K$ are positive
semidefinite with diagonal $k$, so all their entries lie in $[-k,k]$.
Their difference $A-K=Y^{\mathsf T}Y-nI$ vanishes modulo $M$. For
$M>2k$ this gives $A=K$, hence $Y^{\mathsf T}Y=nI$.

Now take $M=2k$. If $|A_{ij}|<k$ then $K_{ij}=A_{ij}$. If
$|A_{ij}|=k$ then $K_{ij}$ is $k$ or $-k$. Write $u_i$ and $v_i$
for Gram vectors of $A$ and $K$, respectively. All have norm $\sqrt k$.
Equality in Cauchy–Schwarz shows that $u_i,u_j$ are proportional if and
only if $v_i,v_j$ are proportional. This partitions the columns into
the same classes for both Grams.

Choose a representative $i$ in one class, and write
$u_j=\epsilon_j u_i$ and $v_j=\eta_j v_i$ within it, with
$\epsilon_j,\eta_j\in\{1,-1\}$. If $u_i$ is nonorthogonal to some
$u_\ell$ in another class, both $A_{i\ell}$ and $A_{j\ell}$ have
magnitude strictly between zero and $k$. They agree with the
corresponding entries of $K$. Since $A_{i\ell}\ne0$, division of
these two identities gives $\eta_j=\epsilon_j$ for all $j$ in the
class. Its entire Gram block therefore agrees in $A$ and $K$.

Every other class is orthogonal to all the others in both Grams. On
such a class the two blocks are $k\epsilon\epsilon^{\mathsf T}$ and
$k\eta\eta^{\mathsf T}$. Set $s_j=\epsilon_j\eta_j$ there and take
$s_j=1$ on the classes already in agreement. Then $S=\operatorname{diag}(s)$
satisfies $SAS=K$. Replacing $U$ by $US$ gives column Gram
$SAS+R^{\mathsf T}R=nI$. The repaired matrix is square, so its row
Gram is $nI$ as well.

If an isolated class has $h$ columns, its $K$ block squares to $kh$
times itself. Restricting $K^2=nK$ to this nonzero block gives $kh=n$.
A discrepancy between $A$ and $K$ requires such a class. This proves
the divisibility claim.

## Finding the signs

The proof uses Gram vectors to explain the geometry. The repair uses
only integer dot products. In fact, for *any* proposed row set $I$,
form $A$ from the rows in $I$ and $K$ from the rows outside it as above.
A rectangle with row side $I$ works exactly when there is a choice of
column signs with $SAS=K$. Compare the absolute values of all entries.
If they agree, join $i,j$ whenever $A_{ij}\ne0$ and $i\ne j$, and
label the edge by $K_{ij}/A_{ij}\in\{1,-1\}$. On each connected
component set one sign to one and propagate $s_j=(K_{ij}/A_{ij})s_i$.
The signs exist precisely when every cycle has label product one. Flip
the columns with $s_j=-1$ on the specified rows. The theorem guarantees
these tests succeed at its boundary.

If the row set is unknown, any single-rectangle repair must put opposite
ends of every nonzero row Gram error on opposite sides of the row
partition. In particular, when this graph is connected on all $n$ rows
and bipartite, its two color classes give the only partition to test,
up to exchange. Complementing the row side of a rectangle changes the
repaired matrix by whole-column sign changes, which preserve
Hadamard orthogonality.

## An actual lift at modulus 128

An order-256 example already requires all 64 rows allowed by the
boundary. Write $V=U\oplus W$ with $U=\mathbb F_2^6$ and
$W=\mathbb F_2^2$. In the Walsh matrix $H_{xy}=(-1)^{x\cdot y}$
flip the $64$-by-$64$ rectangle indexed by $U\times U$, identifying
$U$ with $U\times\{0\}$. Call the resulting sign matrix $Y$.
For $x\in U$ and $y\notin U$, their new row product is
\[
   -2\sum_{j\in U}(-1)^{(x+y)\cdot j}
     =-128\,\mathbf1_{x+y\in W}.
\]
Every other off-diagonal pair has product zero, and symmetry gives the
same formula for columns. The row error graph consists of 64 disjoint
three-leaf stars. The 192 rows outside $U$ are mutually orthogonal,
and taking one edge from each star proves that deleting fewer than 64
rows cannot suffice. The changed submatrix is a Walsh matrix of rank
64. In coordinates ordered by $W$ and then $U$,
$Y=(H_4-2e_0e_0^{\mathsf T})\otimes H_{64}$. The matrix determinant
lemma gives $\det(H_4-2e_0e_0^{\mathsf T})=\det(H_4)/2$, so $Y$ is
nonsingular. The integer decoder reconstructs ordinary orthogonality.
[Decoder](../code/modular_row_completion.py) ·
[Literal controls](../tests/test_modular_row_completion.py)

## Testing the construction at 5756

Within each site and quaternion coordinate, every two different
rows of the [order-5756 witness](order_5756_mod128.md) have nonzero
dot product. The thirteen sites and four coordinates partition its rows
into 52 such sets. A mutually orthogonal collection therefore contains
at most 52 original rows. The completion theorem at modulus 128 requires
5692. Even allowing arbitrary edits, any ordinary Hadamard matrix at
this order would have to differ from the witness in at least 5704 rows.

More generally, a nonzero regular row-error graph of degree \(d\)
on \(n\) vertices has no independent set larger than \(n/2\).
Indeed, if \(I\) is independent, all \(d|I|\) edges from \(I\) end
outside it, where the total available degree is \(d(n-|I|)\).
For a Goethals–Seidel array from four circulants the row Gram consists
of four copies of the same sum of cyclic autocorrelations along its
block diagonal. Its row-error graph is regular. If the array is
nonordinary and \(M<n\), it cannot have the \(n-\lfloor M/2\rfloor\)
orthogonal rows required here. This applies even to the order-5468
array, whose actual off-diagonal products are zero or 4096.

For a different starting point, Verheiden proved that \(n-7\)
mutually orthogonal sign rows of length \(n\), for \(4\mid n\) and
\(n\ge8\), can be completed without supplying candidate last rows
at all. [Verheiden, *Arithmetical Properties of Combinatorial Matrices*](https://thesis.caltech.edu/2899/)

## Further boundary examples

There are also examples with a rank-one changed rectangle at arbitrarily
large orders. Let $d\ge14$, $n=2^d$, and index the Walsh matrix by
$V=\mathbb F_2^d$, with $H_{xy}=(-1)^{x\cdot y}$. Let $I$ be the span
of the first six coordinate vectors and $J$ the span of the next six.
Both have size 64, and all entries on $I\times J$ are positive. Form
$Y=H-2\mathbf 1_I\mathbf 1_J^{\mathsf T}$. Character orthogonality on
$J$ gives $H\mathbf1_J=64\mathbf1_{J^\perp}$, so
\[
 YY^{\mathsf T}-nI=-128\bigl(
 \mathbf1_I\mathbf1_{J^\perp\setminus I}^{\mathsf T}+
 \mathbf1_{J^\perp\setminus I}\mathbf1_I^{\mathsf T}\bigr).
\]
Exchanging $I,J$ gives the column error. Both are nonzero and divisible
by 128. The $n-64$ rows outside $I$ are mutually orthogonal, so the
integer procedure produces an ordinary Hadamard matrix at the same order.
The supplied $Y$ is even nonsingular. The matrix determinant lemma and
$H^{-1}=H^{\mathsf T}/n$ give
\[
             \det Y=\det H\,(1-8192/n)\ne0.
\]
The active row and column sets both have size $n/64$, and their size
product is at least $4n$. This family therefore falls beyond the
$2n$ [support-product repair criterion](gram_support_repair.md). In its
row error graph the two active shores have sizes 64 and $n/64-64$,
so 64 disjoint nonzero pairs show that deleting fewer than 64 rows
cannot leave a mutually orthogonal set.
