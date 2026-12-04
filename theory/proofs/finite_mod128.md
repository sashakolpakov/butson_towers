# Hadamard matrices modulo 128 at every multiple of four

**Theorem.** For every positive integer $n$ divisible by four there is an
$n$-by-$n$ sign matrix $H$ satisfying
$$
             HH^{\mathsf T}\equiv H^{\mathsf T}H\equiv nI\pmod{128}.
$$
This answers Problem 10 of Egan et al. Their question asks for the row
Gram congruence. The matrices here also satisfy the column congruence.
The conclusion concerns modular orthogonality. For example, our witness
at 5756 has a pair of rows whose ordinary dot product has absolute value
5632. [Egan et al., §5.4, Problem 10](https://arxiv.org/html/2610.27175v2#S5.SS4)

Independent substitution of small real Hadamard cores proves the theorem
above order 7516. Below that cutoff we use the published real-order
survey, quaternary cores, and explicit sign arrays. The final section
accounts for every finite case.

## A substitution over the real signs or the Gaussian units

Let the entries be real signs or fourth roots of unity. Work modulo a
positive integer $K$ in the corresponding integer ring. Suppose $A$ is
a Hadamard matrix of order $a$ with $A+A^*=2I$. For each $i$ let $H_i$
have order $h_i\equiv r\pmod K$, with both Grams congruent to $h_i I$.
Normalize its first row and column to ones, and delete those to get
$C_i$ of size $w_i=h_i-1$. Both its row and column sums are $-1$
modulo $K$, and both its Grams have every off-diagonal entry $-1$
modulo $K$.

Put $C_i$ in diagonal position $i$ of a block matrix $Y$ and
$a_{ij}J_{w_i,w_j}$ in each off-diagonal position. Its order is
$N=\sum_i w_i$. Assume $a(r-1)\equiv r\pmod K$, so $N\equiv r$.
Two distinct rows of the same block have inner product
$N-w_i-1\equiv0$. For rows from different blocks $i,j$, the product
modulo $K$ is
$$
(r-1)(AA^*)_{ij}-r(\overline{a_{ji}}+a_{ij})=0.
$$
Here the two corrections replace a diagonal block of ones, of row sum
$r-1$, by a core of row sum $-1$. Each row has squared norm $N$.
Applying the same calculation to $Y^*$ with outer matrix $A^*$ proves
the column congruence. The real result is an ordinary modular Hadamard
matrix and the Gaussian result is a modular quaternary Hadamard matrix.

## An explicit real cutoff

For $K\in\{8,16,32,64,128\}$ and $r\equiv4\pmod8$, $0<r<K$,
take the least positive residue $a=r/(r-1)\pmod K$. The division makes
sense because $r-1$ is odd. This $a$ is a multiple of four, at most 124.
A skew Hadamard matrix is known for every such $a$. True Hadamard
matrices are also known at both $r$ and $r+K$, whose maximum is 252.
[Small skew Hadamard orders, p. 240](https://ajc.maths.uq.edu.au/pdf/41/ajc_v41_p235.pdf) ·
[Real orders, Egan et al., §1](https://arxiv.org/html/2610.27175v2#S1)

Set $B=a(r-1)$ and $d=(B-r)/K$. Taking $j$ cores of order $r+K$ and
$a-j$ of order $r$ supplies $B+jK$ for $0\le j\le a$. Taking one
previously constructed core of order $h$ and $a-1$ of order $r$ supplies
$h+dK$. Since $1\le d<a$, induction supplies every order congruent to $r$
from $B$ onwards. Sylvester doubling doubles both the modulus and order.
When the modulus divides the order, the all-ones matrix has the required
two Gram congruences. Reducing the even indices this way shows that the
largest order the real cutoff leaves open at modulus 128 is 7516.
The class attaining this bound is $r=92$ at $K=128$, for which $a=84$,
$B=7644$. Only the multiples of four at or below the cutoff need
individual examination.

## Half-size quaternary cores

Use the same substitution at Gaussian modulus $K/2$ and order $N/2$.
For $z\in\{1,-1,i,-i\}$ substitute for $z$ the real sign block
$$
\begin{pmatrix}\Re z&-\Im z\\\Im z&\Re z\end{pmatrix}
\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$
The row Gram is twice the real representation of the Gaussian row Gram.
For the column Gram, conjugation of its real representation by the
block-diagonal order-two Walsh matrices also contributes a factor two:
on each $2\times2$ block $R(z)$ it gives $H_2R(z)H_2=2R(\bar z)$.
This gives both real Gram congruences modulo $K$.

When $a-1$ is a prime power congruent to one modulo four, the symmetric
Paley conference matrix $C$ gives the quaternary template $I+iC$.
For $a=2$ use the order-two skew Hadamard. Mathon's symmetric
conference matrix gives the template at $a=46$. The Paley conference
recipe also supplies many inner matrices. [Mathon (1978), p. 330](https://doi.org/10.4153/CJM-1978-029-1)

For the other small cores we use symmetric
commuting Williamson quadruples $P,Q,S,T$ of odd sizes up to 31. Put
$\alpha=(1+i)/2$, $U=\alpha P+\bar\alpha Q$ and
$V=\alpha S+\bar\alpha T$. The entries of $U,V$ are Gaussian units and
$UU^*+VV^*=2wI$, where $w$ is the quadruple's order. Commutation gives
a quaternary Hadamard matrix of order $2w$ with block rows $(U,V)$ and
$(-V^*,U^*)$. These quadruples are available in SageMath's explicit
small-order table.
[SageMath, Williamson quadruples](https://doc.sagemath.org/html/en/reference/combinat/sage/combinat/matrices/hadamard_matrix.html#sage.combinat.matrices.hadamard_matrix.williamson_type_quadruples_smallcases)

At real order 2676 use Gaussian modulus 64, an outer matrix of order
10, seven cores from order 58 and three from order 314. The ten inner
orders are all 58 modulo 64. The core sizes sum to
$7\cdot57+3\cdot313=1338$. The Williamson source has width 29 and
the Paley parameters are $9$ and $313$. The option `--literal-2676`
constructs the full sign matrix and checks its 7,158,300 unordered
pairs of distinct rows and columns. Both largest absolute products are
2560. Its SHA-256 digest in signed-byte row-major order is
`e835c5af82a5b55e5dfe3def92fee707d7bad38d9aa9a9a45772311767fdd5d6`.

## Finite coverage

There are 1879 multiples of four in $[4,7516]$. The following counts
use the real Hadamard orders listed as known by Egan et al. The 95
exceptions transcribed from their Table 5 were compared entry by entry
with the published table. Each later row of the count uses a proof or
certificate described here. [Egan et al., Table 5](https://arxiv.org/html/2610.27175v2#S4.T5)

| Rule applied | Orders still to cover |
| --- | ---: |
| Real independent cores and doubling | 731 |
| Known real orders from Egan et al. | 36 |
| Published modular Golay congruences | 36 |
| Quaternary core substitution | 11 |
| Five periodic Goethals–Seidel arrays | 6 |
| Multisite arrays and doubling | 3 |
| Hierarchical arrays at 2876 and 6268 | 1 |
| Hadamard cores and the field of order 331 at 5756 | 0 |

The 25 quaternary recipes specify every inner order, the outer source,
and the doubling factor. The subsequent five cyclic arrays have orders
2396, 3004, 4676, 5884 and 6852. Their certificates check every periodic
autocorrelation by integer arithmetic.
[Goethals–Seidel constructions](modular_goethals_seidel.md)

Multisite arrays give orders 3452 and 4348. There is also a two-sided
64-modular array at 2876, whose Sylvester double gives 5752. A two-level
array at 2876 attains modulus 128 directly. At 6268 the final join
combines sites of widths 992 and 575. The latter uses a Cooper–Wallis
Hadamard matrix of order 2300. Its T-sequences have length 23, and its
symmetric Williamson quadruple has length 25. Their line sums give
$(5,5,-39,27)$ across the first block row, as required for the join.
The full matrix at 6268 passes 39,281,556 individual products.
[Cooper–Wallis construction](https://doc.sagemath.org/html/en/reference/combinat/sage/combinat/matrices/hadamard_matrix.html#sage.combinat.matrices.hadamard_matrix.hadamard_matrix_cooper_wallis_construction) ·
[T-sequence construction and sources](https://doc.sagemath.org/html/en/reference/combinat/sage/combinat/t_sequences.html#sage.combinat.t_sequences.T_sequences_smallcases) ·
[Replayable Cooper–Wallis factors](../code/cooper_wallis_leaves.py)

At 5756 take ten cores of width 39, one of width 295, one of width
423, and four circulants over the field of 331 elements. The Gram
calculation uses four-by-four products and the fact that the cube
subgroup of this field has 110 elements. It completes the last case.
Independently, Python and C++ checked all 33,125,780 unordered row and
column pairs. The largest absolute dot product on each side was 5632.
[Algebraic proof at 5756](order_5756_mod128.md) ·
[Portable certificates for 2876, 5756 and 6268](../certificates/mod128/README.md)

Four of the quaternary orders, 3436, 3820, 4204 and 7516, also appear
as known real orders in the later frozen Hadamard Explorer inventory.
The finite proof uses the explicit quaternary recipes at those four
orders. [Frozen order inventory](../../certificates/scalar-lift/explorer-v63-primary-20261128.json)

Run `python -m theory.code.finite_mod128` from the repository root. Its
JSON output gives the stage counts and component orders and verifies the
endpoint Grams. The optional `--literal-2676` rebuilds the mixed-core
example above. [Finite replay](../code/finite_mod128.py)

For $n=2^a m$ with $m$ odd and $a\ge2$, the theorem at order $4m$
also gives a witness at order $n$ modulo $2^{a+5}$. Indeed, tensoring
with a Sylvester matrix of order $2^{a-2}$ multiplies every entry of
both Gram matrices on the corresponding diagonal blocks by $2^{a-2}$.
These witnesses are nonsingular over the reals. At order $4m$, dividing
the integer row Gram by four gives a matrix congruent to $mI=I$ modulo
two, whose determinant is odd. The Sylvester tensor preserves full rank.
