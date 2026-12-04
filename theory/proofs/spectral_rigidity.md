# The last spectral gap for fixed-margin sign matrices

Let $n=4m$ and let $Y$ be a sign matrix with all-one first row and column
and all other row and column sums zero. Write

    D = (Y Yᵀ − nI)/4,    B = (Yᵀ Y − nI)/4,
    nΦ = n − σ_min(Y)² = −4 λ_min(D).

The first rows and columns of both defects vanish. The inner product of
two balanced rows is $n-4t$ for an integer $t$, so both defects are
integral. They have zero diagonal and zero row sums. Indeed,
$Y^T 1=n e_1$ and $Y e_1=1$, and the same argument applies to the
transpose.

Let $-\alpha$ be the smallest root of $x^3-7x-7$, so that
$5/3<\alpha<17/10<\sqrt 3$.

- If $n\Phi <4\alpha$, the matrix is Hadamard.
- Throughout the larger interval $0<n\Phi <4\sqrt 3$, the only possible value
  is exactly $4\alpha$. After permuting indices, either defect is the direct
  sum of zero coordinates and copies of the seven-by-seven circulant
  $L$ with first row $(0,0,-1,1,1,-1,0)$.
- Equality $n\Phi =4\alpha$ occurs at arbitrarily large orders with the required
  margins. In particular the universal finishing threshold for $n\Phi$
  cannot grow with the order.

These statements concern the value at a position. To obtain existence
from a walk one must still show that it reaches a Hadamard position, or
one from which a repair is proved possible.

The argument also gives a stopping rule for a walk with a prescribed
Gram congruence. Suppose the off-diagonal row inner products are
divisible by a positive integer $q$. The matrix $(YY^T-nI)/q$ is
integral, hollow and has zero row sums. Applying the same classification
to this matrix gives

$$
                  n-\sigma_{\min}(Y)^2<q\alpha
                  \quad\Longrightarrow\quad YY^T=nI .
$$

For example, a fixed-margin matrix on the mod-8 locus with every squared
singular value at least $n-8$ would be exactly Hadamard. Bounds on a
proper subspace leave the minimum over all directions to be determined.
Sharpness of the constant for $q=4$ follows from the example below.

## Why seven coordinates remain

We prove the following stronger statement about matrices. Let $D$ be
integral, symmetric, hollow, and have zero row sums. If
$\lambda_{\min}(D)>-\sqrt 3$, every nonzero connected component of its support is
$L$, up to simultaneous permutation. Any entry of absolute value at
least two already supplies a principal submatrix with least eigenvalue
at most $-2$. Thus each remaining component is the signed adjacency
matrix of a connected graph. The row-sum condition holds separately on
each component.

First consider a component on $r>8$ vertices. Its Gram matrix $2I+D$
is positive definite of rank $r$. The representation theorem for signed
graphs with least eigenvalue greater than $-2$ realizes it in $D_s$
or $E_8$. Rank excludes $E_8$. The finite calculation below enumerates the smaller signed graphs directly. [Greaves, Koolen, Munemasa, Sano and
Taniguchi, Theorem 2](https://arxiv.org/pdf/1309.5178)

Consequently $2I+D$ is the Gram matrix of independent vectors
$v_i=\pm e_a\pm e_b$ with $a\ne b$. Draw an edge $ab$ for each vector and
retain just the coordinates used. This connected multigraph has $r$
edges and at least $r$ vertices by independence. It is a tree or has
exactly one cycle. A path of five edges on six distinct coordinates
induces a signed five-vertex path among the five vectors. Switching
signs on the path makes all four inner products positive. Its least
eigenvalue is $-\sqrt 3$, so interlacing excludes such a path.

Put $b=\sum_i v_i$. For every edge $uv$, its two incidence signs
satisfy $\varepsilon_u b_u+\varepsilon_v b_v=2$, since $(2I+D)1=2\cdot 1$. The $b_u$ have
the same parity throughout, and $b_u\equiv \deg u\pmod 2$. At a leaf the
incidence sign equals $b_u=\pm 1$. The equation gives absolute value one
at its neighbour too. If all coordinates have absolute value one, every
incidence agrees with the sign of its coordinate, so every vertex has
degree one.

A tree here has diameter at most four. At diameter at most three every
vertex is a leaf or its neighbour. At diameter four the only possible
exception is the center. If it has no leaf neighbour, each of its
neighbours $u$ supports leaves and has $|b_u|=1$. Those leaf edges
all contribute $b_u$ at $u$. Since every degree is odd and $u$
has at least one leaf, $u$ has exactly two leaves, and its edge to
the center contributes $-b_u$. Thus the center has absolute value
three, and every incidence there has its sign. Its degree is three.
This last tree also fails the eigenvalue test. Reflecting coordinate
axes along the tree makes every root an oriented incidence vector.
Its Gram eigenvalues are the nonzero Laplacian eigenvalues of the tree.
To see that the Laplacian has eigenvalue $t=2-\sqrt 3$, set the center and one branch
to zero, put $1$ on both leaves of the second branch and $1-t$ at
their parent, and negate those values on the third branch.
Hence $D$ has eigenvalue $-\sqrt 3$.

For a unicyclic multigraph with a leaf every degree is odd. A double
edge would give two independent signed roots on the same coordinate
pair. Their two equations $v_i\cdot b=2$ force zero at one coordinate,
contrary to oddness. On an ordinary cycle every cycle vertex has an
off-cycle neighbour. A cycle of length at least four gives a five-edge
path by extending the ends of three consecutive cycle edges. If the
cycle is a triangle, a branch of depth two, two cycle edges and another
off-cycle edge again form a forbidden path. With only depth-one branches
every coordinate is a leaf or its neighbour. Finally, a unicyclic graph
without leaves is a single cycle, and $r>8$ gives a five-edge path.
This exhausts the possibilities in rank greater than eight.

For sizes two through eight there is a short exact enumeration. Generate
upper-triangular entries row by row from $\{-1,0,1\}$, enforcing zero
sum on each completed row. Vertices to the right with the same prefix
can be ordered by their next entry. Permuting such vertices fixes every
earlier row, so this pruning retains every permutation class. Discard
isolated vertices and disconnected completions. Discard a branch as
soon as a leading principal minor of $26I+15D$ is nonpositive.
Since $26/15>\sqrt 3$, Sylvester's criterion retains every required matrix.
The verifier uses integer determinants and adjugates.

| Size | Connected survivors | Exact check |
| --- | ---: | --- |
| 2, 3, 4, 5 | 0 | |
| 6 | 2 | Both have characteristic polynomial $x^2(x^2-3)^2$. |
| 7 | 1 | Permuting along the cycle of zero entries gives $L$. |
| 8 | 0 | |

Counts are the leaves of this enumeration. The two six-vertex leaves
need not represent distinct classes. The characteristic polynomial of
$L$ is $x(x^3-7x-7)^2$, which proves both spectral assertions.

## Sharpness with the exact margins

Define bordered sign matrices $A,H$ of order eight using the following
seven row masks for their cores. Bit zero is the first core column,
a set bit is $+1$, and the border is all ones.

    A = (7, 25, 104, 38, 19, 88, 100)
    H = (11, 37, 76, 81, 22, 98, 56)

Direct multiplication gives $HH^T=8I$, $AH^T=HA^T$, and
$AA^T-8I=4(0\oplus L)$. Multiplying the middle identity by $H^T$ on
the left and $H$ on the right gives $H^TA=A^TH$. Both seeds have
the stated margins.

For any power of two $q$, start with $K_1=(1)$ and double by

    K_{2s} = [ K_s     K_s   ]
             [−K_sᵀ    K_sᵀ  ].

Induction gives $K_qK_q^T=qI$ and $K_q+K_q^T=2I$, so
$C=K_q-I$ is a skew conference matrix. The order-$8q$ sign matrix

    X = I_q ⊗ A + C ⊗ H

satisfies $XX^T-8qI=I_q\otimes (AA^T-8I)$, and analogously for the column
defect. Its first row and first column are already orthogonal to every
other row and column respectively. Dephasing at those two coordinates
therefore gives the required margins and preserves the singular values.
This gives arbitrarily large examples at equality.

## A repair at equality and a barrier for individual switches

Let $k$ count the active seven-blocks of the row defect. The column
defect has the same spectrum, hence the same number of blocks. Permute
the rows and columns separately into their blocks. The identity $DY=YB$
shows that every active-to-fixed strip is constant on its seven entries.
For an active-to-active block $T_{ab}$ it gives $LT_{ab}=T_{ab}L$.
The kernel of $L$ consists of the constants, so every such block has a
common row and column sum $s_{ab}$.

Project a given row block onto its six-dimensional space of zero-sum
vectors. The projected squared norm of $T_{ab}$ is $49-s_{ab}^2$.
The fixed columns contribute zero. The trace of its projected row Gram
is $6n$, since $L$ annihilates constants and has zero trace. Thus

    Σ_b (49 − s_ab²) = 6n,       n/8 ≤ k ≤ n/7.

At $n=8k$ each $s_{ab}=\pm 1$. If $S=(s_{ab})$ satisfies
$SS^T=kI$, keep the fixed coordinates and replace every active block
by $s_{ab}P$, where $P$ is the negative of the core of $H$ above.
It has row and column sums one and $PP^T=8I-J$. On the space of
fixed coordinates and block constants the new matrix agrees with the
old one, whose Gram there is $nI$. On the sum of the six-dimensional
zero-sum spaces it acts by $S\otimes P$, whose Gram there is
$8kI=nI$. Both subspaces are preserved from the column side to their
row-side counterparts. The resulting matrix is Hadamard. The replay
implements this repair and checks the final Gram with integer arithmetic.
The condition on $S$ holds for the seed family. A repair for all equality
positions remains open.

Every individual legal fixed-margin switch costs energy
at an equality position once $n\ge 28$. Write a switch as
$Y'=Y-2suv^T$, where $u=e_i-e_j$, $v=e_a-e_b$ and $s=Y_{ia}$.
The vector $g=Yv/2-su$ vanishes at $i,j$ and has entries $0,\pm 1$.
The new defect is $D'=D-s(ug^T+gu^T)$. Since
$\lVert g\rVert^2=n/2-2-2B_{ab}\ge n/2-4$, and every row of $D$ has at most
four nonzero entries of absolute value one,

    ‖D′‖²_F − ‖D‖²_F = 4(‖g‖² − s uᵀDg) ≥ 2n − 48.

The perturbation has least eigenvalue $-\sqrt 2\lVert g\rVert$ when $g\ne 0$.
As $\lambda_{\max}(D)\le 4$, the new $n\Phi '$ is at least
$4(\sqrt{n-8}-4)$. For $n\ge 44$ even the larger terminal window has been
left. Further, unchanged rows in a single active block must be mutually
orthogonal in any Hadamard repair. Only consecutive vertices on the
seven-cycle of zeros are orthogonal, so no more than two rows can be
kept per block. Every repair changes at least $5k$ distinct rows and,
by transposition, at least $5k$ distinct columns.

The [verifier](../code/spectral_rigidity.py) and its
[tests](../tests/test_spectral_rigidity.py) run from the repository root.

```sh
python -m theory.code.spectral_rigidity
python -m unittest theory.tests.test_spectral_rigidity
```
