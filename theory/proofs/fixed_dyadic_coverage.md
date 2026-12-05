# What can be proved at a fixed power of two?

Write \(n=2^v u\), with \(u\) odd. The first layer retained when we
exclude \(n\equiv4\pmod8\) is \(v=3\). Proving existence for all
sufficiently large multiples of eight is equivalent to proving
\(H(8u)\) for all sufficiently large odd \(u\). The forward implication
is immediate. For the converse double from \(8u\) as often as needed.
For the finitely many smaller odd \(u\), each has a Hadamard matrix
at some dyadic exponent, so only finitely many exceptions remain.
[Dyadic sufficient condition](symmetric_hadamard_orders.md)

## Exact orders in each fixed layer

Fix an integer $v\ge2$ and a real $c>1$. Write $D_v(X,c)$ for the number of
distinct orders in $[X,cX]$ with exact two-adic valuation $v$ obtained by
the manuscript's construction rules. As $X\to\infty$,

$$
 D_v(X,c)\asymp_{v,c}
 \frac{X}{\log X}(\log\log X)^{\lfloor 11(v-2)/7\rfloor}.
$$

Thus the valuation-three layer contributes at least a constant times
$X\log\log X/\log X$ actual Hadamard orders. At valuation four the
exponent of $\log\log X$ rises to three. The upper bound counts only
the orders supplied by the stated rules.

More generally, take any fixed set $S$ of positive integers such that
$H(4a)$ is known for every $a\in S$. Assume $S$ contains
$A=\{(p+1)/4:p\text{ prime},\ p\equiv3\pmod 8\}$ and that
$\#\{a\in S:a\le x\}=O_S(x/\log(2x))$. Start with the orders $4a$
and allow doubling, Kronecker products and the two-, four- and
twelve-input products of completed real Hadamard matrices. The same
two-sided estimate holds for this closure, with constants also depending
on $S$. The manuscript verifies the source bound for the Paley orders,
the plain Turyn–Spence family, the two fixed-design families at $t=631$
and any fixed finite set of completed orders. Here $a$ is the full
integer $n/4$, including any factors of two. [Source families and product
rules](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex)

### How many inputs fit at valuation $v$?

The three products combine respectively $2,4,12$ inputs of orders
$4a_i$ into an order $4\cdot2^d\prod_i a_i$, where $d=1,2,7$.
They reduce the number of inputs by $1,3,11$. Each reduction costs at
least $7/11$ of a power of two per input removed. A Kronecker product
costs two powers for one removal. It follows that a construction with
$j$ source leaves has order $4\cdot2^b\prod_i a_i$, where
$\lceil7(j-1)/11\rceil\le b\le v-2$ at exact valuation $v$.
In particular $j\le J_v=1+\lfloor11(v-2)/7\rfloor$.
[Two- and twelve-input products](https://ajc.maths.uq.edu.au/pdf/7/ocr-ajc-v7-p123.pdf) ·
[Four-input product](https://documents.uow.edu.au/~jennie/WEBPDF/168_1992.pdf)

With odd inputs this many leaves can always be used. Write
$v-2=7s+r$ with $0\le r\le6$. Use $s$ twelve-input nodes,
$\lfloor r/2\rfloor$ four-input nodes and $r\bmod2$ binary nodes.
Their total cost is $v-2$. Their total reduction is
$11s+3\lfloor r/2\rfloor+(r\bmod2)=\lfloor11(v-2)/7\rfloor$,
as is seen separately for even and odd $r\le6$. Starting with a single
leaf and expanding any leaf at each node realizes these counts as a
tree. Every $a\in A$ is odd, and Paley gives $H(4a)$.
Assign any $J_v$ such inputs to the leaves. Every resulting order
$2^v\prod_i a_i$ has exact valuation $v$.
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

For the upper bound, a product of any fixed $j$ members of $S$ in
$[Z,cZ]$ has a factor at least $Z^{1/j}$. With the product $d$ of
the other factors fixed there are $O_{S,j,c}(Z/(d\log Z))$ choices
for this largest factor because $cZ/d\ge Z^{1/j}$. Partial summation
of the source bound gives
$\sum_{a\in S,\,a\le cZ}1/a=O_S(\log\log(3Z))$. Choosing the largest
factor's position and summing over the others gives an upper bound
$O_{S,j,c}(Z(\log\log Z)^{j-1}/\log Z)$, even when repetitions are
counted separately. Apply this with $Z=X/(4\cdot2^b)$ and sum over
the bounded choices $b\le v-2$ and $1\le j\le J_v$.

The manuscript also combines its symmetric Williamson-type quadruples
before substituting them in a fixed design. Their output orders belong
to the same closure. A product of $j$ quadruples of source widths
$w_i=(q_i+1)q_i^{r_i}/2$ has width $2^{j-1}\prod_i w_i$. With design
multiplier $t$ its order is $4t2^{j-1}\prod_i w_i$. The same order
comes from $j-1$ binary products on the completed inputs
$4tw_1,4w_2,\ldots,4w_j$, each already a source at $t=631$ or $t=1$.
The manuscript's mixed products also start with precisely those completed
inputs. Replacing each structured construction by its completed inputs
therefore preserves the order in any subsequent product tree. The same
reasoning works for a fixed finite list of verified designs after
including their single-input source families. Allowing new design
multipliers or new quadruple sources requires checking the source bound
again. [Williamson-type product and fixed-design substitutions](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex)

### Counting distinct Paley products

Let $A_j$ be the set of products of exactly $j$ members of $A$, allowing
repeated factors and counting each integer once. For fixed $j\ge1$,
\[
 \#\{u\in A_j:X\le u\le cX\}
     \asymp_{j,c} \frac{X}{\log X}(\log\log X)^{j-1}.              \tag{1}
\]
Applying (1) at $X/2^v$ with $j=J_v$ gives the lower bound for $D_v$.
The lower bound below controls coincidences between different products.

The prime number theorem in the fixed class \(3\bmod8\) proves (1)
for \(j=1\). For every fixed $j$ the upper bound follows from the
preceding largest-factor estimate with $S=A$.

For the lower bound suppose (1) is known for \(j\), and put
\(Y=\exp((\log X)^{1/12})\). The lower bound in successive dyadic
intervals implies
\[
               \sum_{a\in A_j,\,a\le Y}1/a\gg_j(\log\log Y)^j .
\]
Indeed on \([2^h,2^{h+1})\) the contribution is
\(\gg (\log h)^{j-1}/h\) for large \(h\).
For each such \(a\) count the set \(S_a\) of integers \(u=ab\)
in \([X,cX]\) with \(b\in A\). Uniformly over these \(a\) the prime
number theorem gives \(|S_a|\gg_c X/(a\log X)\), since
\(X/a\ge X/Y\to\infty\). Thus the sum of these cardinalities is
\(\gg_{c,j}X(\log\log X)^j/\log X\).

For distinct \(a,b\le Y\) write \(l=\operatorname{lcm}(a,b)\).
At any overlap \(u=lt\), both \(4(l/a)t-1\) and \(4(l/b)t-1\)
must be primes. Write \(U=4l/a,V=4l/b,D=2UV|U-V|\).
For every prime \(p\nmid D\), two distinct residues of \(t\bmod p\)
are forbidden. Take \(z=\exp((\log X)^{7/8})\). The two required
primes exceed \(z\) for large \(X\), since \(u/a,u/b\ge X/Y\).
Ignore primes dividing \(D\).

Truncate the inclusion-exclusion upper bound at the least even integer
\(K\ge100\log\log X\). A set of \(i\) distinct allowed sieving primes
cuts out \(2^i\) residue classes modulo their product. Replacing each
count by interval length times its density costs \(O(2^i)\). The sum
of these rounding errors is \(O((2z+2)^{K+1})=X^{o(1)}\), uniformly
in \(a,b\). The truncated density differs from the full Euler product
by at most \(\sum_{i>K} S^i/i!\), with
\(S=\sum_{p\le z}2/p\le3\log\log X\) by Mertens' estimate.
This tail is \(O((\log X)^{-10})\) by the factorial bound. For the full
product, excluding primes dividing \(D\) costs at most
\(O((1+\log\log(3D))^C)\) compared to sieving all odd primes.
For \(p\le\log(3D)\) use Mertens' estimate, and the sum of \(1/p\) for
larger prime divisors is bounded. Since \(D\ll Y^3\), another use
of Mertens' estimate gives
\[
 |S_a\cap S_b|\ll_c
     \frac{X(\log\log X)^C}{l(\log X)^{7/4}}+X^{o(1)}.
\]
Finally \(\sum_{a,b\le Y}1/\operatorname{lcm}(a,b)\ll(1+\log Y)^3\).
Write \(a=dt,b=ds\) at their gcd and sum \(1/(dts)\). Summing all
overlaps therefore costs \(O_c(X(\log\log X)^C/(\log X)^{3/2})+
X^{o(1)}=o(X/\log X)\). The two-term inclusion-exclusion lower bound
now proves (1) for \(j+1\).

As a finite check, for the interval from 100,000 to 200,000 the
two-input formula has 2,732 unordered factor representations and
2,065 distinct orders of exact valuation three. From 1,000,000 to
2,000,000 it has 24,421 representations and 18,441 distinct orders.
Direct factorization of every odd cofactor in each interval gives
the same sets as enumeration of shifted-prime pairs. These counts
refer only to this explicit formula.

## Why doubling the sparse matrix does not finish a fixed layer

For an order-\(b\) sign matrix let \(p_b\) be the fraction of failing
pairs, giving rows and columns equal weight. A Sylvester tensor of order
\(L\) duplicates each failed pair exactly \(L\) times. Thus
\[
                    (Lb-1)p_{Lb}=(b-1)p_b.
\]
In particular \(L=2^{v-2}, b=4u\) gives
\(p_n=O(u^{1/3}/n)\) for the earlier sparse input.
For bounded \(v\) and growing \(u\) this still gives exponent
\(-2/3\). For the specific input with a matching pair-count lower
bound, the normalized defect grows as \(u^{1/3}\) on these tensors.
The [stopping rule](gram_pair_threshold.md) needs a value below one.
If \(v\ge C\log u/\log\log u\) for sufficiently large \(u\) and
a suitable absolute \(C\), the [Golay construction](symmetric_hadamard_orders.md)
already gives \(p_n=0\). This last condition allows arbitrary odd
parts and requires a growing exponent.

## The direct even-order block at the first layer

The direct symmetric construction at multiples of eight also has a
matching lower bound at \(n\equiv8\pmod{16}\). Within this formula
every choice of its blocks and sizes leaves \(\Omega(n^{4/3})\)
nonorthogonal unordered pairs on each axis.
[Direct even construction](theta_symmetric_sparse_block.md#controlling-every-nonzero-inner-product-in-the-same-symmetric-matrix)

Indeed its parameters have \(n=sk+d\), with \(8\mid s,k\), \(s,k>0\),
a symmetric balanced sign matrix \(A\) of order \(s\), and \(k\)
balanced orthogonal sign rows \(R\) of length \(d\). Its two Gram
blocks are
\[
              (kA^2+dJ_s)\otimes I_k,\qquad sR^TR+dJ_d .
\]
Every off-diagonal entry of \(A^2\) is a multiple of four since it
is the inner product of two balanced sign rows of length divisible
by four. For the corresponding same-index top pair to be orthogonal
one would need \(4k\mid d\). But \(d\equiv8\pmod{16}\) and
\(8\mid k\). Thus all \(k\binom{s}{2}\) such pairs fail.

For two distinct uniform column labels let \(Y\) be their inner
product in \(R\). Its mean is \(\mu=-k/(d-1)\), and its second
moment is \(k(d-k)/(d-1)\le k\), by \(R\mathbf1=0\) and \(RR^T=dI\).
In particular \(d>k\) and \(\mu\ge-1\).
If \(a=d/s+\mu>0\), the fraction of nonorthogonal tail pairs
satisfies \(\Pr(Y\ne-d/s)\ge a^2/(k+a^2)\) by the one-sided
variance bound. [Derivation](sparse_gram_blocks_optimum.md#lower-bound)

If \(d\ge n/2\), then \(d/s\ge k\), so at least half the tail pairs
fail. If \(d<n/2\) and \(k\le n^{2/3}\), the top count alone is
\(\gg n^2/k\ge n^{4/3}\). Finally, if \(d<n/2\) and \(k>n^{2/3}\),
then \(d/s> k^2/n>\sqrt k\) and hence \(a>\sqrt k/2\). At least
one fifth of \(\binom d2\gg n^{4/3}\) tail pairs fail. This proves
the stated lower bound. It concerns this direct formula and gives
no obstruction to a Hadamard matrix from a different source.
