# An odd integral Paley join at every sufficiently large multiple of four

Fix $`0<\varepsilon<13/30`$. At each sufficiently large $`4\mid n`$, choose
Hadamard orders $`a,b`$ with

```math
n=a+b,\qquad n/3-O_\varepsilon(n^{17/30+\varepsilon})\le a\lt n/3,
 \qquad b=p+1
```

for a prime $`p\equiv3\pmod4`$. There are $`a\times b`$ matrices $`B,C`$
of consecutive finite rows of the order-$`b`$ Paley matrix with the
following property. For **every** order-$`a`$ Hadamard matrix $`A`$, one
can compute an odd integer matrix $`Z`$ such that

```math
Y=\begin{pmatrix}A&B\\ C^{\mathsf T}&Z\end{pmatrix},
 \qquad ZB^{\mathsf T}=-C^{\mathsf T}A^{\mathsf T},
 \qquad CZ=-A^{\mathsf T}B.
 \tag{1}
```

Consequently the first $`a`$ rows have squared norm $`n`$ and are
orthogonal to all other rows. The first $`a`$ columns have the corresponding
property on the column axis. A deterministic integer calculation gives
one $`Z`$, and free integer parameters give a sampler with this guarantee
on every draw. The remaining row and column norms can exceed $`n`$.

## Source orders and the choice of Paley rows

Put $`H=n^{17/30+\eta}`$ for $`0<\eta<\varepsilon`$. Choose the common
dyadic grid $`Q=2^{\lceil K\log n/\log\log n\rceil}`$, with $`K`$ large
enough that every positive multiple of $`Q`$ of size asymptotic to
$`n/3`$ is a Hadamard order. In $`(2n/3+H,2n/3+2H]`$ take a prime
$`p\equiv n-1\bmod Q`$. The residue class is odd, and
$`H/\varphi(Q)\ge n^{17/30+\eta/2}`$ for large $`n`$. The dyadic
prime-progression estimate gives von Mangoldt weight asymptotic to
$`H/\varphi(Q)`$, while proper prime powers contribute at most
$`O(\sqrt n\log^2 n)`$. This yields the stated orders $`b=p+1`$ and
$`a=n-b`$, with $`a<b/2`$.
[Dyadic Hadamard grid](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order) ·
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

Use the normalized Paley matrix $`F`$ with infinity row and column all
ones and finite block $`(\chi(i-j)-\delta_{ij})_{i,j\in\mathbb F_p}`$.
Write $`t=(p-1)/2`$, take any cyclic interval $`S`$ of $`t`$ finite labels,
and put $`R=\mathbb F_p\setminus S`$. This complementary interval has
$`b/2`$ labels. The square $`F[R,S\cup\{\infty\}]`$ has determinant
of magnitude $`2^{b/2-1}`$. Each sign column belongs to the lattice
$`\Lambda_{b/2}`$ of integer vectors with all coordinates of the same
parity. Its index is $`2^{b/2-1}`$, so these columns form an integer
basis of $`\Lambda_{b/2}`$. Now take **any consecutive interval**
$`I\subseteq R`$ of exactly $`a`$ finite labels and put $`B=F[I,:]`$.
Coordinate projection maps $`\Lambda_{b/2}`$ onto $`\Lambda_a`$.
It follows that $`B\mathbb Z^b=\Lambda_a`$. Make the same choices
independently for $`C`$. Both matrices satisfy $`BB^{\mathsf T}
=CC^{\mathsf T}=bI_a`$. The argument also permits row switches
and permutations of either matrix after choosing the intervals.
[Square Paley panel and its projections](paley_sampler_inputs.md#the-half-width-integer-basis) · [Cropped Paley panels](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel) ·
[Chapman, Theorem 5](https://www.impan.pl/shop/publication/transaction/download/product/83684#page=9)

## Solving the two integer equations together

Write $`J`$ for the all-ones square of order $`b`$ and $`Z=J+2X`$.
Define two integer right sides

```math
P=(-C^{\mathsf T}A^{\mathsf T}-JB^{\mathsf T})/2,\qquad
 T=(-A^{\mathsf T}B-CJ)/2 .
```

We need $`XB^{\mathsf T}=P`$ and $`CX=T`$. Each row of $`P`$ belongs
to $`\Lambda_a`$. Indeed its entries are minus one half of the inner
products of a sign row $`[c^{\mathsf T},\mathbf1^{\mathsf T}]`$
with the rows of $`[A,B]`$, where $`c`$ is a column of $`C`$. Each
inner product is even. Any two rows of $`[A,B]`$ differ in exactly
$`n/2`$ positions, an even number. The corresponding inner products
therefore differ by a multiple of four. This gives the common coordinate
parity in the row of $`P`$. The same argument with the prescribed
columns shows that each column of $`T`$ belongs to $`\Lambda_a`$.
By the two column-lattice equalities, the first equation has an integer
solution row by row, and the second one has an integer solution column
by column. Their overlap agrees because

```math
CP=TB^{\mathsf T}
                   =(-bA^{\mathsf T}-CJB^{\mathsf T})/2.
```


For clarity, take Smith forms $`U_B B V_B=[D_B\ 0]`$ and
$`U_C C V_C=[D_C\ 0]`$ with unimodular integer changes of basis.
The $`a\times a`$ diagonal matrices $`D_B,D_C`$ have positive
diagonal entries. Put

```math
X=V_C X' V_B^{\mathsf T},\qquad
 P'=V_C^{-1}P U_B^{\mathsf T},\qquad
 T'=U_C T V_B^{-\mathsf T}.
```

In these coordinates the first $`a`$ columns of $`X'`$ must be
$`P'D_B^{-1}`$, and the first $`a`$ rows must be $`D_C^{-1}T'`$.
Both are integral by individual solvability. Transforming
$`CP=TB^{\mathsf T}`$ gives
$`[D_C\ 0]P'=T'[D_B\ 0]^{\mathsf T}`$.
This proves entrywise agreement of the two prescriptions on their
common $`a\times a`$ square. The remaining $`(b-a)\times(b-a)`$
block of $`X'`$ is entirely free. Setting it to zero gives a
deterministic solution. Sampling it from any prescribed distribution
on integer matrices gives an odd integral $`Y`$ satisfying (1) on
every draw. In fact every such corner occurs for exactly one choice
of this free block.
