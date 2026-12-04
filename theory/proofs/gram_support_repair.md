# Exact repair from the supports of the two Gram errors

For a square sign matrix $Y$ of order $n$, let $R$ consist of rows
having a nonzero inner product with another row. Define $C$ in the
same way for columns and put $r=|R|$, $c=|C|$. These counts give an
integer stopping test.

**Theorem.** If $rc<2n$, then $Y$ is Hadamard. If $rc=2n$, a sign
flip on one $(r/2)$-by-$(c/2)$ rectangle produces a Hadamard matrix of
the same order. The latter case requires $\operatorname{rank}Y=n-1$.
For a normalized matrix in the fixed-margin state space, the rectangle
can be flipped using $n/8$ disjoint legal two-by-two switches. In
particular, a fixed-margin state at $n\equiv4\bmod8$ is already
Hadamard whenever $rc\le 2n$.

### The support bound

Write $D=YY^T-nI$ and $E=Y^TY-nI$. Let $t=\operatorname{rank}D$.
It counts the singular values of $Y$ whose square differs from $n$,
with multiplicity, so $\operatorname{rank}E=t$ too. All corresponding
left singular vectors are supported in $R$, since they belong to the
image of $D$. The right ones are supported in $C$. This includes the
left and right null spaces if $Y$ is singular.

Split the singular value decomposition into these $t$ exceptional
directions and the other $n-t$ directions. In the block $A=Y[R,C]$
each exceptional left/right pair still has both unit vectors intact.
Its rank-one matrix is Frobenius-orthogonal to the restriction of the
other summand, by support and orthogonality of its singular vectors.
Consequently

$$
rc=\|A\|_F^2\ \ge\!
\sum_{\sigma_i^2\ne n}\sigma_i^2
=\|Y\|_F^2-(n-t)n=nt.
$$

A nonzero $D$ has zero trace, so $t\ge2$. This gives the strict
stopping test. At $rc=2n$ we have $t=2$ and equality in the displayed
inequality. Thus $A$ consists entirely of the two exceptional terms.
The standard singular summand vanishes on this block.

### Why equality forces one flat null vector on each side

Let $P$ and $Q$ be the projectors onto the two exceptional singular
planes restricted to $R$ and $C$, respectively. The standard left
singular summand contributes $n(I-P)$ to the row Gram on $R$. The
other contribution has diagonal entries $c$, the squared lengths of
the rows of $A$. Since all complete rows have squared length $n$,

$$
P_{ii}=c/n=2/r,\qquad Q_{jj}=r/n=2/c.
$$

If $A$ had rank two, its sign rows would fall into exactly two
proportionality classes. Indeed, for two independent sign rows $a,b$,
both $a_j=b_j$ and $a_j=-b_j$ occur. A sign row $xa+yb$ then requires
$x+y$ and $x-y$ to be signs, so it is one of $\pm a,\pm b$.
The same holds for columns. The column space of $A$ is spanned by the
two signed indicators of its row classes. It equals the image of $P$,
whose diagonal entries on a class are the reciprocal of its size.
Thus the two row classes have size $r/2$. Likewise the two column
classes have size $c/2$. Up to individual signs and permutations,
$A$ is obtained from a two-by-two Hadamard matrix by repeating its
rows and columns equally often. Its two squared singular values are
both $rc/2=n$, contradicting the choice of the exceptional planes.

Hence $A$ has rank one. Write $A=ab^T$ with sign vectors $a,b$.
The two exceptional singular values are $\sqrt{rc}=\sqrt{2n}$ and
zero. In the left plane one unit direction is $a/\sqrt r$.
The projector diagonal shows the unit vector perpendicular to it has
entries of magnitude $1/\sqrt r$. Write it as $p/\sqrt r$ for a sign
vector $p$. Likewise the right plane has an orthonormal basis
$b/\sqrt c,\,q/\sqrt c$. Orthogonality makes $p_i/a_i$ and $q_j/b_j$
balanced signs on their respective supports.

### The rectangle and its switches

Flip $Y_{ij}$ on

$$
\{i\in R:p_i/a_i=-1\}\ \times\ \{j\in C:q_j/b_j=-1\}.
$$

After removing the row and column signs $a_i,b_j$, the new block is
the balanced repetition of $\left(\begin{smallmatrix}1&1\\1&-1
\end{smallmatrix}\right)$. It acts on precisely the same exceptional
planes and its two singular values are $\sqrt{rc/2}=\sqrt n$.
The unchanged standard summand is orthogonal to those planes on both
sides. Their sum therefore has every singular value $\sqrt n$.

The repair requires only integers. On $R$, $D^2$ equals $n^2P$ since
the two exceptional eigenvalues of $D$ are $n,-n$. Thus
$pp^T=(r/n^2)(D^2)[R,R]-aa^T$. Read $p$ from any column of this
sign matrix. Recover $q$ from $E^2$ in the same way. The arbitrary
overall signs of $p,q$ only change which of the four rectangles is used.

In a normalized fixed-margin state the first row and column are all
ones, with every other full row and column summing to zero. These
first indices lie outside $R,C$ and stay unchanged. Because the
repaired matrix is Hadamard, each changed row and column again sums
to zero. On the flipped rectangle the original signs are $a_i b_j$.
Hence the $a_i$ on its rows and the $b_j$ on its columns each have
sum zero. Pair the positive and negative indices on each side. Each
pair of pairs is an alternating two-by-two rectangle, and these
disjoint rectangles tile the flip. There are $rc/16=n/8$ of them.
They may be switched in any order with all intermediate margins
preserved. Their number requires $8\mid n$.

### A sharp example

For $\ell\ge1$ take the Walsh matrix on $\mathbb F_2^{2\ell+1}$,
of order $n=2^{2\ell+1}$. Let $I$ be the first $\ell$ coordinate
directions' span and $J$ the next $\ell$ directions' span. Flip the
rectangle $I\times J$, whose original entries are all $+1$. The
result is $Y=H-2\mathbf1_I\mathbf1_J^T$. The Walsh identities
$H\mathbf1_J=|J|\mathbf1_{J^\perp}$ and
$H^T\mathbf1_I=|I|\mathbf1_{I^\perp}$ give

$$
YY^T-nI=-2|J|
\bigl(\mathbf1_I\mathbf1_{J^\perp\setminus I}^T+
      \mathbf1_{J^\perp\setminus I}\mathbf1_I^T\bigr).
$$

The column formula exchanges $I,J$. Hence $R=J^\perp$, $C=I^\perp$,
$r=c=2^{\ell+1}$ and $rc=2n$ with positive Gram error. Choose the
all-one border by dephasing at any clean row and any clean column.
This preserves the support counts and makes the normalized matrix a
fixed-margin state. At orders $8,32,128$, direct integer calculation
gave support sizes $4,8,16$ on each side and Gram-error rank two on
both sides. Reconstructing the rectangle from the projectors and
decomposing its flip into $1,4,16$ switches, respectively, preserved
every intermediate margin and gave both exact Hadamard Gram identities
at each order.

Run `python -m theory.code.gram_support_repair` for the three controls, or add
`--endpoint walk.json` to check a saved walk report or a full `rows_hex` certificate.

The [construction with designated orthogonal rows and columns](orthogonal_anchors.md)
gives $r,c\le n-k$ for $k=o(\log n)$. Reaching $rc\le2n$ from that
construction remains open.

## Rank two, the determinant and the exact test for a rectangle flip

Suppose \(D=YY^{\mathsf T}-nI\) has rank two. Write \(e_r,e_c\)
for the numbers of nonorthogonal unordered pairs of distinct rows
and columns. If \(\lambda>0\) is the positive eigenvalue of \(D\), set
\(\delta=\sqrt{n^2-\lambda^2}\). Then
\[
 2\sqrt{e_r e_c}\ \ge\ n+\delta,\qquad
 \delta=|\det Y|/n^{(n-2)/2}.
 \tag{1}
\]
Equality in the pair-product bound (1) always permits exact repair by
one rectangle flip. More generally, four candidate rectangles suffice
to find **every rank-one change** from \(Y\) to a Hadamard sign matrix.
The row and column failure counts may exceed the equality bound.

Here are the four rectangles. The eigenvalues of the symmetric hollow
\(D\) are \(\lambda,-\lambda\) and zeros. Let \(p,q\) be orthonormal
eigenvectors for its positive and negative eigenvalues. Its diagonal
gives \(p_i^2=q_i^2\) at every coordinate. Thus \(a_1=(p+q)/\sqrt2\)
and \(a_2=(p-q)/\sqrt2\) are disjointly supported unit vectors, with
supports \(R_1,R_2\). In this basis \(D\) acts as \(\lambda J\),
where \(J\) interchanges the two coordinates. Apply the same argument
to \(E=Y^{\mathsf T}Y-nI\), obtaining \(b_1,b_2\) supported on
\(C_1,C_2\) and the same matrix \(\lambda J\). The row conflict graph
on its active labels is complete bipartite with parts \(R_1,R_2\):
the row defect is \(\lambda(a_1a_2^{\mathsf T}+a_2a_1^{\mathsf T})\).
The corresponding column parts are \(C_1,C_2\). This recovers the
parts from the integer Gram matrices.

The identity \(DY=YE\) splits the action of \(Y\) between the two
exceptional planes and their orthogonal complements. On the latter
it is \(\sqrt n\) times an isometry. The matrix \(M\) of coefficients
\(M_{ij}=a_i^{\mathsf T}Y b_j\) commutes with \(J\), so
\[
 M=\begin{pmatrix}s&t\\t&s\end{pmatrix},\qquad
 s^2+t^2=n,\qquad 2st=\lambda.
\]
These identities also hold when \(Y\) is singular. Hence
\(\max(s^2,t^2)=(n+\delta)/2\). The determinant formula in (1)
follows by multiplying the squared singular values of \(Y\).
At even order \(\delta\) is an integer: its square is the integer
\(n^2-\sum_{i<j}D_{ij}^2\) and the determinant formula makes it rational.

For \(r_i=|R_i|\) and \(c_j=|C_j|\) the entry signs of \(Y\) give
\[
 |M_{ij}|\le\|a_i\|_1\|b_j\|_1\le\sqrt{r_i c_j}.
 \tag{2}
\]
The larger coefficient magnitude occurs on a pair of opposite
rectangles. Multiplying their bounds in (2) gives (1) since
\(e_r=r_1r_2\) and \(e_c=c_1c_2\).
Equality in (1) forces equality in (2) on each of those rectangles.

If (2) is an equality on any rectangle, both unit vectors have
constant magnitude on their respective supports. Equality in the
first inequality makes the signs there align, so that the restriction
of \(Y\) to this rectangle, extended by zero, equals
\(M_{ij}a_i b_j^{\mathsf T}\). Flipping the rectangle changes only the
sign of \(M_{ij}\) in \(M\). Its two rows now have inner product zero
and squared length \(n\), and the complementary isometry is unchanged.
The new sign square is Hadamard.

Conversely let \(H=Y+uv^{\mathsf T}\) be a Hadamard sign square
with \(uv^{\mathsf T}\ne0\). Expanding \(HH^{\mathsf T}=nI\) gives
\(\operatorname{im}D\subseteq\operatorname{span}(u,Yv)\).
Both spaces have dimension two, so \(u\in\operatorname{im}D\).
Transposing gives \(v\in\operatorname{im}E\). Any nonzero coefficient
of the change in the two exceptional bases changes every cell of its
rectangle. Those changes have magnitude two and signs opposite to the
original cells. This forces both basis vectors on that rectangle to
be flat on their supports, and the original rectangle to be aligned.
In particular (2) is an equality there, and the corresponding
coefficient of \(M\) changes sign. For the two new rows of \(M\) to
be perpendicular, an odd number of its four entries must change sign,
since their original inner product was \(2st\ne0\). Changing three
would give a rank-two change in \(M\), since the remaining corner of
the change is zero and both its off-corner neighbours are nonzero.
Thus precisely one entire rectangle flips. Checking the four flips
with exact Gram arithmetic finds every rank-one repair in \(O(n^3)\)
operations. A non-Hadamard square of any other defect rank admits
none, since a rank-one change gives defect rank at most two and a
nonzero traceless symmetric matrix cannot have rank one.

Suppose a sampler always has defect rank at most two and all its
imperfect outputs satisfy \(|\det Y|/n^{n/2}\ge\eta\), where
\(0\le\eta\le1\). On every output that still fails after the rectangle
test, the integer \(e_r+e_c\) is at least
\(T=\lfloor n(1+\eta)\rfloor+1\), by (1) and its equality repair.
If \(p\) is the original mixed pair-failure probability, the chance
of a verified Hadamard output after the test is at least
\(1-n(n-1)p/T\). In particular \(p\le(1+\eta)/(n-1)\) suffices for
existence. Producing a sampler meeting these hypotheses at every
sufficiently large order remains open.

## One exceptional singular value on one side of the target

There is also a one-axis test with no determinant or rank-two
hypothesis. Suppose \(4\mid n\), and exactly one singular value of
\(Y\) exceeds \(\sqrt n\), or exactly one falls below it. If \(r\ge16\)
rows have nonorthogonal partners, then
\[
             e_r<8(r-8)\quad\Longrightarrow\quad
             \text{a Hadamard matrix of order }n\text{ exists}.
\]
The same implication holds for columns. When every row is active, the
row-pair failure fraction may be as large as
\(16(n-8)/(n(n-1))\) with a strict inequality.

Indeed, after possibly negating \(D\), its spectral representation
takes the form \(D_{ij}=t_it_j-z_i^{\mathsf T}z_j\), with scalar
\(t_i\) and real vectors \(z_i\). The diagonal forces
\(\|z_i\|=|t_i|\). An active row has \(t_i\ne0\); conversely any
nonzero spectral coordinate gives an active row, since the spectral
factors have full column rank and the form is nondegenerate on them.
Two active rows are perpendicular exactly when the unit vectors
\(z_i/t_i\) and \(z_j/t_j\) coincide. Thus the conflict graph on
active labels is complete multipartite. The largest part, together
with the clean labels, gives perpendicular rows.

If all parts have size at most \(r-8\), their sum of squares is at
most \((r-8)^2+8^2\), since \(r\ge16\). Moving one vertex from a
smaller part to a larger one up to the cap increases the sum of
squares. Counting the pairs between parts now gives \(e_r\ge8(r-8)\).
Below this bound some part has at least \(r-7\) labels, and at least
\(n-7\) sign rows of \(Y\) are mutually perpendicular.
[Verheiden's completion theorem](https://thesis.caltech.edu/2899/)
supplies the remaining rows.

In particular, suppose a random square at order \(n\) satisfies the
one-sided spectral condition on every imperfect output and has at
least \(r_0\ge16\) active rows there. The probability of obtaining
an exact matrix, either immediately or by completing the frame just
identified, is at least \(1-\binom n2 p_r/[8(r_0-8)]\), where \(p_r\)
is the row-pair failure probability of the original sampler. The
spectral condition and the pair estimate must hold for the same law.
