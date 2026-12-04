# Finite modular witnesses from four sign matrices

The [replay](../code/modular_goethals_seidel.py) constructs real matrices whose row and column Grams are congruent to the order times the identity. It supplies 128-modular matrices at orders 2396, 2676, 3004, 4460, 4676, 5308, 5468, 5692, 5748, 5884, 6332, 6852 and 6988 from four cyclic sequences. It also gives 128-modular matrices at 2876, 3452, 4348 and 6476 by joining smaller arrays. Doubling the order-2876 matrix with the order-two Hadamard gives order 5752 at the same modulus. These are modular existence statements. At these witnesses some ordinary row inner products are nonzero.

## The cyclic witnesses

The four first rows in each cyclic witness are constant on orbits of a subgroup of the units of $\mathbb Z/m$, where $m$ is one quarter of the order. The stored masks select the negative positions. The replay generates each row and sums its four periodic autocorrelations at **every** displacement. At zero the sum is $4m$. At every other displacement it is divisible by 128. Substitution in the Goethals–Seidel array gives both claimed Gram congruences by circulant multiplication and the reversal identity. The code specifies each signed, transposed or reversed block and exposes individual matrix entries. [The Goethals–Seidel construction in Eliahou and Kervaire, §2](https://morfismos.cinvestav.mx/sites/default/files/Upload/vol07-n2-2.pdf)

At order 2396 one can dispense with the masks. Use two constant sequences, one sequence with a single negative entry, and the quadratic character modulo 599 with value $+1$ at zero. Their individual periodic correlations at each nonzero shift are $599,599,595,-1$. The last equality follows from the quadratic-character correlation and $\chi(-1)=-1$. Their sum is $1792=14\cdot128$.

## Joining smaller arrays

Write $L(a,b,c,d)$ for the quaternion sign array with rows
```
( a,  b,  c,  d)
(-b,  a, -d,  c)
(-c,  d,  a, -b)
(-d, -c,  b,  a).
```
Set $X=L(1,1,1,1)$, so $XX^T=X^TX=4I_4$. A site of length $r$ contains an array $L(A,B,C,D)$ on $4r$ coordinates. In the examples its four coefficient matrices are signed choices of $J_r$, $J_r-2I_r$, and the symmetric core $C_r$ of a normalized symmetric Hadamard matrix of order $r+1$. They commute, $C_r$ has line sums $-1$, and $C_r^2=(r+1)I-J$. The three types have respective ordinary off-diagonal Gram entries $r,r-4,-1$ independent of sign.

For site sizes adding to $p$, connect sites $i,j$ with the rectangle $X\otimes J_{r_i,r_j}$. Within one quaternion coordinate of site $i$, distinct rows have dot product equal to their internal autocorrelation sum plus $4(p-r_i)$. Different quaternion coordinates at that site are orthogonal by the quaternion identity. Let $T_i$ be the four-by-four quaternion matrix of scalar line sums at site $i$. For different sites the four-by-four array of row inner products is
$$
 T_iX^T+XT_j^T+4(p-r_i-r_j)I.
$$
The column formula uses $T_i^T X+X^T T_j$ for its first two terms. The replay verifies both formulas over the integers before reducing. The following table uses $D=J-2I$ and $C$ for the normalized symmetric core at the indicated size.

| Order | Modulus | Partition of $p$ | Signed coefficient matrices at each site |
|---:|---:|---|---|
| 2876 | 64 | $16\cdot19+5\cdot83$ | $-C,-C,-J,C$ |
| 3452 | 128 | $5\cdot39+4\cdot167$ | $-C,-C,-C,-D$ |
| 4348 | 128 | $4\cdot115+627$ | $-D,D,-J,-C$ |
| 6476 | 128 | $20\cdot71+199$ | $C,-J,D,-J$ |

All sources are checked as literal symmetric sign matrices with ordinary orthogonal rows. The order-116 source is the first family in §4.2 of Di Matteo, Đoković and Kotsireas. Paley constructions and doubling give the remaining sources in the table. [Order-116 data](https://arxiv.org/pdf/1503.04226)

## Two levels give modulus 128 at order 2876

Take three sites of lengths $270,51,398$. The first consists of ten length-27 sites. The third consists of nine length-27 sites and one length-155 site. Give lengths 27 and 155 the four coefficient matrices $C,C,J,D$, and give length 51 the matrices $C,J,D,D$. The symmetric sources of orders 28 and 52 are Paley II over the fields of orders 13 and 25. The order-156 source is the first propus family in §4 of Balonin and coauthors. [Order-156 data](https://arxiv.org/pdf/1708.05098)

The following rule determines the signs and ordering at each join. In each of the four coefficient matrices of a parent, put $+1$ on every rectangle between different children. Inside a child of length $r$, permute and sign its four matrices to make their row sums congruent to $r+v_j$ modulo 128 for $1\le j\le4$. At the two lower joins take $v=(74,76,102,102)$. At the upper join take $v=(26,76,126,126)$. The replay chooses the first signed permutation in lexicographic permutation order, trying the positive sign before the negative sign. It checks the row sums and symmetry before each join. Finally insert the four length-719 coefficient matrices in $L$. All 8,268,500 unordered row and column pairs of this order-2876 sign matrix pass the modulus-128 test.

To verify the cyclic witnesses, the table, or the full order-2876 matrix, run the corresponding command from the repository root.

```sh
python -m theory.code.modular_goethals_seidel
python -m theory.code.modular_goethals_seidel --sites
python -m theory.code.modular_goethals_seidel --hierarchy
```

Adding `--all-pairs` to `--sites` checks every row and column pair of the displayed site matrices directly from their packed signs.

## Order 6268

Here the two leaves are ordinary Hadamard matrices of orders 124 and 2300. Write their widths as 31 and 575, so each matrix has four block rows and four block columns. The width-31 leaf is the Williamson array on the four circulants in the Sage table. The width-575 leaf is the Cooper–Wallis array on T-matrices of length 23 and Williamson matrices of length 25. Its four signed block row sums are $5,5,-39,27$. The replay includes the T-matrix and Williamson words and checks their defining identities. [Williamson source](https://github.com/sagemath/sage/blob/8de8dad7bcb38e1baa43508cbe944bf04a2d0401/src/sage/combinat/matrices/hadamard_matrix.py) · [Cooper–Wallis leaf and sources](../code/cooper_wallis_leaves.py)

To join children, keep their signed matrices on the diagonal sites and put $X=L(1,1,1,1)$, with each scalar expanded to a constant rectangle, between sites. An entry $-j$ below means that the new block row or column takes the negative of old block row or column $j$. Apply the listed permutations before joining.

| Width of child | Signed block rows | Signed block columns | Join |
|---:|---|---|---|
| 31 | $1,-2,4,3$ | $-1,2,-4,-3$ | Sixteen copies give width 496. |
| 496 | $1,-2,-3,4$ | $-1,2,3,-4$ | Two copies give width 992. |
| 992 | $1,4,-2,-3$ | $-4,1,-3,2$ | Join to the width-575 leaf in its original orientation. |

The final width is $992+575=1567$. Over all 39,281,556 distinct unordered row and column pairs, every inner product is divisible by 128. The largest absolute inner product on each side is 6144. To repeat the full check, run `python -m theory.code.modular_goethals_seidel --hierarchy --order 6268`.
