# Exact rows and columns in symmetric modular Hadamard matrices

**Theorem.** For every sufficiently large multiple of four $n$, there is a real symmetric sign matrix $H$ of order $n$, a power of two $K$ with
```math
                         n^{1/400}\le K<2n^{1/400},
```
and a set $I$ of at least $n^{1/3}-O(n^{1/4})$ indices such that
```math
 H^2\equiv nI_n\pmod K,\qquad
 H_{I,:}H_{I,:}^{\mathsf T}=H_{:,I}^{\mathsf T}H_{:,I}=nI_{|I|}.
```
The same indices therefore give mutually orthogonal rows and mutually orthogonal columns over the integers. The construction below also gives two unmarked rows whose inner product is at least $n-o(n)$.

We start with a Paley matrix over a cubic field extension. A subfield gives the marked rows. We find several lists of columns on which those rows remain mutually orthogonal, counting repetitions in a list. We then copy these columns the required number of times while maintaining the full modular Gram identity. The available list lengths determine whether we can reach the prescribed order exactly.

## Copying columns at a prescribed modulus

Write $K=4L$ and $m=n/4$. We use two coprime positive integers $g_1,g_2$. For either $g=g_i$, we can replace a single index of a symmetric modular sign matrix by $v=1+Kg$ indices. At every other row this copies the old entry at that index $v$ times. Here are the design and size estimates we need. [Two Paley tournaments and their strides](dyadic_tournament_designs.md)

Choose primes $w\equiv n-1\pmod K$ and $wq\equiv1\pmod K$, and let $v=wq$. Both primes are three modulo four. Write $A_s(x,y)=1$ when $y-x$ is a nonzero square in $\mathbb F_s$, and $0$ otherwise. Set
```math
 T=A_q\otimes J_w+I_q\otimes(A_w+I_w),\qquad
 D=(J_v-T)(P_q\otimes P_w),
```
where $P_s$ permutes the coordinates by negation. Since $P_s A_s P_s=A_s^{\mathsf T}$, $D$ is symmetric. Its row and column sums are $k=(v-1)/2$. To check its Gram, use
$A_s+A_s^{\mathsf T}=J-I$ and
$A_sA_s^{\mathsf T}=((s+1)I+(s-3)J)/4$. Multiplication gives
```math
 TT^{\mathsf T}=\mu I_v+\frac{v-1}{4}(I_q\otimes J_w)
            +\left(\frac{w(q-3)}4+2\mu\right)J_v,\qquad \mu=(w+1)/4.
```
Complementing $T$ subtracts $J_v$ from its Gram, since the line sums of $T$ are $(v+1)/2$. The column permutation preserves the row Gram. Modulo $L$, the middle term vanishes, $\mu\equiv m$, and the diagonal of $DD^{\mathsf T}$ is $k\equiv0$. Hence $DD^{\mathsf T}=D^{\mathsf T}D\equiv m(I_v-J_v)\pmod L$.

Let $E$ copy the chosen index $v$ times and retain every other index once. Start with $EHE^{\mathsf T}$ and change its new diagonal block from $\tau J_v$ to $\tau(J_v-2D)$, where $\tau$ is the former diagonal sign. This preserves symmetry and all entries are signs. Since $E^{\mathsf T}E\equiv I\pmod K$, the uncorrected square has Gram $nEE^{\mathsf T}\pmod K$. The correction has line sums $-2\tau k\equiv0\pmod K$, so both cross terms vanish. Its Gram adds $4DD^{\mathsf T}\equiv n(I_v-J_v)\pmod K$ on the new block. This restores the required diagonal Gram. The new order still equals $n$ modulo $K$. Copies of the original coordinate can be expanded again, with the appropriate new diagonal sign.

For explicit bounds use the least-prime estimate $O(b^6)$ in a reduced class modulo $b$. First choose $w\ll K^6$ as above and $q_1\ll K^6$ with $wq_1\equiv1+K\pmod{2K}$. The integer $g_1=(wq_1-1)/K$ is odd and $g_1\ll K^{11}$. If $g_1>1$, choose $q_2$ with $wq_2\equiv1\pmod K$ and $wq_2\equiv2\pmod{g_1}$. This is a reduced class because $g_1$ is odd and coprime to $wK$. Then $q_2\ll (Kg_1)^6\ll K^{72}$, and $g_2=(wq_2-1)/K\ll K^{77}$ is coprime to $g_1$. If $g_1=1$, use that stride alone and put $g_2=1$. Set $G=1+g_1g_2\ll K^{88}$. Every integer $U\ge G$ is a nonnegative sum of the two strides, by choosing the coefficient of $g_2$ modulo $g_1$. Thus we can add $KU$ copies of any column at an unmarked index while keeping its entries in the marked rows. Every individual replacement has $v\ll K^{78}$. [Xylouris, Linnik's least-prime bound](https://arxiv.org/abs/0906.2749)

## Two kinds of exact column lists

For now fix a prime $p\equiv3\pmod4$, $p\ge31$. Put $F=\mathbb F_{p^3}$ and let $\chi_F$ be its quadratic character with $\chi_F(0)=0$. The Paley matrix has an all-positive border at infinity and finite entries
```math
                         H_{xy}=\chi_F(y-x)-\mathbf1_{x=y}.
```
Indeed the character part is skew, has zero line sums and has row Gram $p^3I-J$. These identities give Gram $(p^3+1)I$ after subtracting the identity and adjoining the border. Mark the $p$ rows indexed by $\mathbb F_p$. On the finite subfield columns and the border column their row Gram is $(p+1)I_p$. This is the same bordered Paley formula over $\mathbb F_p$, since the cubic extension preserves its quadratic character. Call this first list of columns the list of length $a=p+1$. [Paley, *On Orthogonal Matrices*](https://doi.org/10.1002/sapm1933121311)

There is a second list of length
```math
                            b_t=p^2-t^2
```
for every odd $1\le t\le\sqrt p$. Waterhouse's ordinary isogeny-class theorem gives an elliptic curve over $\mathbb F_p$ with trace $t$, since $|t|<2\sqrt p$ and $p\nmid t$. Write it as $Y^2=f(X)$ with $f$ a monic squarefree cubic. Its group has odd order $p+1-t$, so it has no rational point of order two. Thus $f$ has no root over $\mathbb F_p$, and any root $y$ of $f$ generates $F$. [Waterhouse, Theorem 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf)

For $x\in\mathbb F_p$, $N_{F/\mathbb F_p}(y-x)=-f(x)$. The quadratic character of a nonzero element of $F$ equals the base-field character of its norm. Since $\chi_p(-1)=-1$ and $\sum_x\chi_p(f(x))=-t$, the sum of the marked entries in column $y$ is $t$. Use all columns labeled $uy+v$, for $u\in\mathbb F_p^\times,\ v\in\mathbb F_p$. Their labels are distinct since $y\notin\mathbb F_p$. Under an affine change of the row label, each column word is permuted to another such word up to a constant sign $\chi_p(u)$. Two-transitivity therefore makes the off-diagonal row Gram constant. For each of the $p(p-1)$ columns the sum over ordered pairs of distinct rows is $t^2-p$. There are $p(p-1)$ such ordered pairs, so their common inner product is $t^2-p$. Add $p-t^2$ copies of the positive border column. All off-diagonal products now vanish and every row has squared length $p(p-1)+p-t^2=b_t$.

## Choosing the prime and the list multiplicities

Take $K=2^{\lceil(\log_2 n)/400\rceil}$, $X=(n-1)^{1/3}$, and $z=X^{3/4}$. Cubing permutes the odd residue classes modulo $8K$, since their group has power-of-two order. In the unique class satisfying $p^3\equiv n-1\pmod{8K}$ choose a prime
```math
                             X-2z<p\le X-z.
```
This class is $3\pmod4$. For the prime's existence apply Thorner and Zaman with modulus $8K$, right endpoint $X-z$ and interval length $z$. The radical of the modulus is two, so their exceptional-zero criterion applies for all large $K$. Also $z/\varphi(8K)\gg X^{3/4-3/400}> X^{2/3}$ eventually. In (3.2) the radical is fixed and the error is $o(1)$ relative to the main term. We obtain $p\ge n^{1/3}-O(n^{1/4})$ and $n-(p^3+1)\asymp X^2z$. [Thorner and Zaman, §3.1, equation (3.2)](https://arxiv.org/pdf/2108.10878#page=7)

It remains to add $Kx=n-(p^3+1)$ entries to each marked row. The integer $x$ is divisible by eight. Choose a prime $M$ between $B=\max(G,\lceil(\log n)^2\rceil)$ and $2B$ that does not divide $a$. The prime number theorem gives $\gg B/\log B$ primes in this interval, while $a$ has at most $\log_2 a$ distinct prime factors. Thus $M\ge G$ and $KM\ll K^{89}=o(z)$.

Write $g=\gcd(8,a)$, which is 4 or 8. As $\gcd(M,a)=1$ and $g\mid x$, there is an integer $0\le r<a/g$ satisfying $-8Mr\equiv x\pmod a$. For $p\ge31$ this $r$ is the sum of at most three nonnegative integers no larger than $\lfloor(p-1)/8\rfloor$. By Gauss's theorem each is a sum of three triangular numbers $T_j=j(j+1)/2$, allowing zero. Each summand therefore satisfies $8T_j+1=(2j+1)^2\le p$. These at most nine positive odd traces $t=2j+1$, counted with multiplicity, have
```math
       \sum_t M b_t
       \equiv \sum_t M(1-t^2)=-8Mr\equiv x\pmod a .
```
The sum is at most $9Mp^2$. Since $K(9Mp^2+aG)=o(X^2z)$, the integer
```math
                          U=\frac{x-\sum_t M b_t}{a}
```
is at least $G$ for all large $n$. We have represented the target width using only multiplicities allowed by the two modular strides. [Gauss's three-triangular-numbers theorem](https://www.ams.org/proc/2013-141-05/S0002-9939-2012-11419-4/S0002-9939-2012-11419-4.pdf#page=1)

## Keeping the same rows and columns

For the chosen root $y$ of each cubic, its affine orbit lies in the plane $\mathbb F_p+\mathbb F_p y$. Choose $c\in F$ outside the union of these planes and the base field, possible because $9p^2+p<p^3$. Permute the finite Paley columns by $s\mapsto c-s$, fixing infinity. The new finite entry is $\chi_F(c-s-x)-\mathbf1_{x+s=c}$, symmetric in $s,x$. The marked columns now carry old labels in $c+\mathbb F_p$, disjoint from every required plane and the base field. All columns in our lists occur at unmarked indices. The border index is unmarked as well.

For each occurrence in the first list add $KU$ copies of its marked column word. For each occurrence in a trace list add $KM$ copies. Use the single-index replacements above, always at an unmarked descendant of that column. Repeated occurrences are allowed, since the descendants agree on every marked row. The added Gram on those rows is
```math
                 K\left(Ua+\sum_t M b_t\right)I_p=KxI_p.
```
The original rows had Gram $(p^3+1)I_p$, so the final marked Gram is $nI_p$. Each intermediate matrix was symmetric and retained its modular square, which proves the column statement and the full congruence.

There is a large ordinary inner product in the last replacement. Any two distinct rows in its fibre of size $v$ agree in all $n-v$ coordinates outside that fibre. The contribution from inside it is at least $-v$, so their inner product is at least $n-2v$. Here $v\ll K^{78}=o(n)$. The witness produced by these particular replacements therefore has nonorthogonal pairs even though every row pair passes the modular test.

The cubic-field tests construct the trace-three orbit over $\mathbb F_{11^3}$, verify the norm and character signs, and multiply both row and column panels before and after the symmetric relabeling. The modular-design tests check the two tournament factors, symmetry, both Grams and the attained strides at finite parameters. [Cubic-field tests](../tests/test_paley_cubic_banks.py) · [Modular-design tests](../tests/test_dyadic_modular_orders.py)

## What happens if all rows of a hyperplane are marked?

The choice of a line leaves room to vary the list length. Let
$F=\mathbb F_{p^e}$ with $p\equiv3\pmod4$ and $e\ge3$ odd. Mark all
rows of a codimension-one $\mathbb F_p$-subspace $V$ of $F$. Any
multiset of columns of this Paley matrix whose marked rows are mutually
orthogonal has length **exactly $(p^e+1)b$**, where $b$ is its
multiplicity at the border column.

Average the finite column multiplicities over translations by $V$.
These permute the marked rows and preserve the zero inner products.
The averaged weights are constant on each coset $U$ of $V$. For two
marked rows at displacement $h\ne0$, let $C_U(h)$ be the sum of their
entry products over $U$ (translate the first row to zero). For
$u\in\mathbb F_p^\times$, one has $C_{uU}(uh)=C_U(h)$: away from
the diagonal the two characters gain the same sign. On the coset $V$
the two diagonal correction terms cancel since $\chi_F(-h)=-\chi_F(h)$.
We may therefore average the coset weights over these multipliers,
which are transitive on the nonzero classes in $F/V$. Call the
resulting finite weights $\alpha$ on $V$ and $\beta$ outside.
Throughout, the border still has weight $b$ and total weight is preserved.

The finite part of the full donor contributes $-1$ to each
off-diagonal inner product. The averaged equations are therefore
$$
           (\alpha-\beta)C_V(h)+(b-\beta)=0\qquad(0\ne h\in V).
$$
The values $C_V(h)$ cannot all be equal. On $V$ the sign word
$f(x)=\chi_F(x)-\mathbf1_{x=0}$ has sum $-1$, since its nonzero
arguments occur in opposite pairs. All its autocorrelations sum to
one, including the diagonal term $|V|$, so a common off-diagonal
value would be $-1$. Yet a sign word and its translate have equal
weight and even Hamming distance. Their inner product is congruent
to $|V|=p^{e-1}\equiv1\pmod4$. Thus $\alpha=\beta=b$, proving the
claim about total length.

In the cubic construction this applies to $p^2$ marked rows. Trying
to protect a whole plane by copying existing columns can therefore add
only multiples of the seed order, even with unrestricted multiplicities.
