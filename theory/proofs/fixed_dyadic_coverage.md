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

## Squarefree odd parts at each fixed valuation

Fix \(v\ge2\), \(c>1\), and \(J=1+\lfloor11(v-2)/7\rfloor\). The
number of distinct orders \(n\in[X,cX]\) produced by the stated
rules with \(v_2(n)=v\) and \(n/2^v\) squarefree is
\[
          \asymp_{v,c} \frac{X}{\log X}(\log\log X)^{J-1}.
\]
One may also require the odd part to avoid any prescribed finite set
of primes, with the implied lower constant then depending on this set.
The [fixed-layer upper bound](#exact-orders-in-each-fixed-layer) still
applies. For the lower bound we use \(J\) Paley inputs and arrange
that their odd parts are squarefree and pairwise coprime.

Write \(a=(p+1)/4\) for a prime \(p\equiv3\bmod8\), and set
\[
                         L(a)=\sum_{\ell\mid a,\ \ell\text{ prime}}
                                     \frac{1}{\ell-1}.
\]
We first show how to choose the next factor after a partial product
\(d\). Fix \(\delta>0\) small in terms of \(J\), then choose \(R\)
sufficiently large, including every prime we wish to avoid. Put
\(W=\prod_{3\le\ell\le R}\ell\), the product over odd primes.
Retain only primes \(p\equiv3\bmod8,\ p\equiv1\bmod W\). Then \(a\)
is odd and has no prime factor at most \(R\). Our set of input
factors consists of such \(a\) that are squarefree and satisfy
\(L(a)\le\delta\).

For \(a\in[T,cT]\) the corresponding \(p\) run through one reduced
class modulo \(8W\) in an interval of length \(4(c-1)T\). The prime
number theorem in this fixed progression counts
\[
                N_T\sim \frac{4(c-1)T}{\varphi(8W)\log T}.
\]
For \(R<\ell\le T^{1/4}\) and \(h=1,2\), requiring
\(\ell^h\mid a\) restricts \(p\) to one reduced class modulo
\(8W\ell^h\). The Brun–Titchmarsh theorem bounds that count by
\(C N_T/\varphi(\ell^h)\) with an absolute \(C\) for all sufficiently
large \(T\). Indeed the logarithm of the interval length divided by
the modulus is at least \(\tfrac13\log T\) once \(W,c\) are fixed.
The threshold may depend on \(W,c\); the constant used to choose
\(\delta,R\) does not. [Granville, Corollary 1.4.3, interval form of
Brun–Titchmarsh](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44)

The proportion lost to squares \(\ell^2\) with \(\ell\le T^{1/4}\)
is \(O(\sum_{\ell>R}1/(\ell(\ell-1)))=O(1/R)\).
For larger \(\ell\le\sqrt{cT}\), even counting all integers
\(a\in[T,cT]\) divisible by \(\ell^2\) costs at most
\[
        \sum_{T^{1/4}<\ell\le\sqrt{cT}}
            \left(\frac{cT}{\ell^2}+1\right)
                  =O_c(T^{3/4}+\sqrt T)=o(N_T).
\]
The mean of \(L(a)\) among the \(N_T\) candidates is at most
\(C\sum_{\ell>R}(\ell-1)^{-2}+O_c(T^{-1/4})\). For the last term,
each \(a\le cT\) has at most five prime factors exceeding \(T^{1/4}\)
for large \(T\). Thus the proportion lost to \(L(a)>\delta\) is
\(O(1/(R\delta))+o(1)\).

Suppose now that \(d\) is a product of at most \(J-1\) retained
factors and \(d\le T^{1/4}\); the empty product is allowed.
Each prime \(\ell\mid d\) lies in the range of the same
Brun–Titchmarsh bound. The proportion of candidates with
\((a,d)>1\) is at most \(C L(d)\le CJ\delta\). Choose
\(\delta\) so this is at most \(1/8\), then choose \(R\) to make
the two preceding losses together at most \(1/4\) for large \(T\).
Consequently there are \(\gg T/\log T\) eligible choices of \(a\)
coprime to \(d\), uniformly over these \(d\).

Let \(C_j\) be the set of distinct products of \(j\) pairwise coprime
retained factors. At \(j=1\) we have just proved the required lower
bound. If the bound holds at \(j<J\), summing it on dyadic
intervals gives, for \(Y=\exp((\log X)^{1/12})\),
\[
                     \sum_{d\in C_j,\ d\le Y}1/d
                            \gg(\log\log Y)^j.
\]
For each such \(d\), put \(T=X/d\). Uniformly for large \(X\),
\(d\le Y\le T^{1/4}\). The products \(da\in[X,cX]\) from the
eligible choices just counted are squarefree. Their total count
before removing repetitions is \(\gg X(\log\log X)^j/\log X\).
For distinct \(d,d'\), the intersection of the two sets of products
is contained in the overlap already bounded in [Counting distinct
Paley products](#counting-distinct-paley-products). There the bound
was summed over all \(d,d'\le Y\), with total \(o(X/\log X)\).
It applies to this subset without any uniformity assumption on a
varying progression. Subtracting these intersections proves the
induction. The argument applies to every fixed interval ratio,
including two for the dyadic summation. Finally put the \(J\)
factors into the [completed-matrix product](#how-many-inputs-fit-at-valuation-v)
at valuation \(v\), and rescale the interval by \(2^v\).

## Squarefree odd parts in prescribed residue classes

Let \(M\ge1\) and \(r\bmod M\) be fixed. The class can contain odd squarefree integers precisely when \(r\) is odd if \(2\mid M\) and there is no prime \(\ell\) for which \(\ell^2\mid M\) and \(\ell^2\mid r\). For every such class, every fixed \(v\ge3\), and every fixed \(c>1\), the number of distinct orders \(n\in[X,cX]\) supplied by the stated rules with \(v_2(n)=v\) and squarefree \(n/2^v\equiv r\bmod M\) is
\[
 \asymp_{v,c,M}\frac{X}{\log X}
                (\log\log X)^{\lfloor11(v-2)/7\rfloor}.
\]
The same estimate holds at \(v=2\) if at least one of \(4r-1,\,2r-1\) is coprime to \(M\). Any prescribed finite set of primes may also be excluded from the odd part, provided no prime in the set divides both \(M\) and \(r\). The implied lower constant can then depend on that set. The upper bound throughout is the unrestricted fixed-layer count above.

To prove the lower bound, put \(J=1+\lfloor11(v-2)/7\rfloor\). Each odd \(b\) for which either \(\kappa b-1\) is prime, with \(\kappa=4\) or \(\kappa=2\), gives \(H(4b)\). The respective primes are three modulo eight and one modulo four, so these are the two Paley constructions. We will prescribe a residue and one choice of \(\kappa_i\) for each of the \(J\) odd factors \(b_i\). [Paley's two constructions](https://doi.org/10.1002/sapm1933121311)

Take \(Q=\operatorname{lcm}(2,M,\operatorname{rad}(M)^2)\), with \(\operatorname{rad}(1)=1\). Lift \(r\bmod M\) to an odd \(r'\bmod Q\). At each odd prime dividing both \(r\) and \(M\), choose a lift divisible exactly once by that prime. This is possible by the compatibility assumption. Our classes \(s_i\bmod Q\) will have product \(r'\) and satisfy \((\kappa_i s_i-1,Q)=1\) separately.

For \(J\ge2\), use \(\kappa_i=4\) for \(i<J\). If \(3\mid M\) and \(3\nmid r\), choose \(\kappa_J\) so that the product has the required residue modulo three. Indeed the only allowed unit \(s_i\bmod3\) is \(-1\) for type four and \(+1\) for type two. In other cases either last type can be used. The following local choices, combined by the Chinese remainder theorem, give all the classes.

- At the two-part of \(Q\) take any odd units with product \(r'\).
- At any odd \(\ell\mid(r,M)\), let the first factor carry \(\ell\). For the remaining factors choose units with \(\kappa_i s_i\ne1\bmod\ell\). Their product is a unit. Dividing \(r'\) by it at the full \(\ell\)-power in \(Q\) specifies \(s_1\), whose \(\ell\)-adic valuation is exactly one.
- At a prime \(\ell\ge5\) dividing \(M\) and coprime to \(r\), choose admissible units for the first \(J-2\) factors and call the required remaining product \(R\). For \(s_{J-1}\) the only forbidden units modulo \(\ell\) are \(\kappa_{J-1}^{-1}\) and \(\kappa_J R\). Choose any other unit, lift to the full \(\ell\)-power, and set \(s_J=R/s_{J-1}\) there.
- For \(3\mid M\), \(3\nmid r\), the unit choices already specified have the correct product modulo three. Lift the first \(J-1\) units and set the last by division at the full power of three.

When \(J=1\), choose \(s_1=r'\) and whichever type satisfies the coprimality hypothesis. This proves the local assertion for that layer too.

It remains to impose squarefreeness and count distinct products. Here are the changes needed in the [squarefree input count](#squarefree-odd-parts-at-each-fixed-valuation). Fix the small \(\delta>0\) there in terms of \(J\), and choose \(R_0\) sufficiently large to include every prime dividing \(Q\) and every prime to be excluded. At each odd \(\ell\le R_0\) outside \(Q\) fix a unit residue for \(b_i\) with \(\kappa_i b_i\ne1\bmod\ell\). Such a choice exists even at three. Together with \(s_i\bmod Q\), this places the prime \(\kappa_i b_i-1\) in one fixed reduced class modulo \(\kappa_i Q\prod_{3\le\ell\le R_0,\,\ell\nmid Q}\ell\), with the product over primes. For \(b_i\in[T,cT]\) let \(N_i(T)\asymp T/\log T\) count its candidates by the prime number theorem. Constants here may depend on all the fixed classes.

The same interval Brun–Titchmarsh estimate as above bounds the proportion of candidates divisible by \(\ell^h\) by \(C/\varphi(\ell^h)\) for \(R_0<\ell\le T^{1/4}\) and \(h=1,2\). The absolute constant is uniform once \(T\) passes a threshold depending on the fixed progression and interval ratio. The primes dividing \(Q\) already have their square and coprimality conditions fixed. Consequently we can exclude all other prime squares and impose
\[
          \sum_{\substack{\ell\mid b_i\\\ell>R_0}}
                       \frac1{\ell-1}\le\delta
\]
with the same relative losses \(O(1/R_0)+O(1/(R_0\delta))+o(1)\) as before. At the \(i\)-th step, for any retained previous product \(d\le T^{1/4}\), a common prime exceeding \(R_0\) costs at most \(CJ\delta\) in relative proportion. Small common primes are already excluded by the assigned residues, including the primes carried by the first factor. There are thus \(\gg T/\log T\) choices of \(b_i\) coprime to \(d\). [Montgomery and Vaughan, the interval Brun–Titchmarsh estimate](https://doi.org/10.1112/S0025579300004708)

Induct exactly as in the preceding section, now using the prescribed class and type at each step. The total before subtracting intersections has the same lower bound. For distinct small previous products \(d,d'\) and \(l=\operatorname{lcm}(d,d')\), their next-step overlap requires both \(\kappa_i(l/d)t-1\) and \(\kappa_i(l/d')t-1\) prime. Their slopes are distinct and even. The [intersection estimate](#counting-distinct-paley-products) applies with \(4\) replaced by \(\kappa_i\), with the same two forbidden residues outside the divisors of the slopes and their difference. Its sum is \(o(X/\log X)\). This proves the lower bound for the distinct products of \(J\) factors. The completed-matrix tree gives their orders at valuation \(v\).

### A lower bound in every sufficiently long interval

At \(v=2\) there is also a separate bound for prime odd parts in
every unit class modulo a fixed odd \(M\), including classes for which
both direct Paley tests fail. It uses Miyamoto's construction and has a
smaller lower count. [Prime odd parts at multiplier four](dyadic_miyamoto_lift.md#splitting-the-walsh-blocks)

Under the same hypotheses on \(v,M,r\), fix \(0<\epsilon<13/30\). Uniformly for \(X^{17/30+\epsilon}\le D\le X\), the number of distinct orders in \((X,X+D]\) with the stated squarefree odd part and residue is
\[
        \gg_{v,M,\epsilon} \frac{D}{\log X}(\log\log X)^{J-1}.
\]
A fixed finite list of permitted prime exclusions is allowed as above, with the constant also depending on that list.

Work first at the scale of the odd index. Choose the first \(J-1\) factors by the fixed-ratio result just proved, setting \(d=1\) when \(J=1\). For products \(d\le Y=\exp((\log X)^{1/12})\), the last factor is sought in \((T,T+H]\), where \(T=X/d\) and \(H=D/d\). We have \(\log T\sim\log X\) and \(T^{17/30+\epsilon/2}\le H\le T\) uniformly for these \(d\).

The last prime \(\kappa_J b_J-1\) lies in the one fixed reduced progression specified above. Its candidate count is asymptotic to \(\kappa_J H/(\varphi(m_0)\log T)\), where \(m_0\) is that progression's modulus. Indeed Chen, Gupta and Li's Corollary 1.4 gives the short-interval von Mangoldt asymptotic for this fixed modulus. Baker and Zhao's Lemma 11, applied to conductors dividing \(m_0\) at height \(T^2\), gives a zero-free strip of width \(\gg_{m_0}(\log T)^{-4/5}\) for large \(T\). Its width times \(\log T\) tends to infinity. The condition in the last clause of Corollary 1.4 holds with any sufficiently small positive exponent less than \(\epsilon/2\), since \(m_0\) is fixed. If the prime interval length exceeds its lower endpoint by one, trim that unit. Removing prime powers of exponent at least two costs \(O(\sqrt T\log^2T)=o(H)\), and the primes in the interval have logarithm \((1+o(1))\log T\). These estimates are uniform as \(T\ge X/Y\) tends to infinity. [Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem4) and [Baker and Zhao, Lemma 11](https://arxiv.org/pdf/1412.0574#page=7).

In the relative Brun–Titchmarsh bounds use \(R_0<\ell\le T^{1/8}\). For \(h=1,2\), the logarithm of the prime interval length divided by \(m_0\ell^h\) is at least \(\tfrac14\log T\) for all sufficiently large \(T\). Increasing the absolute constant used to choose \(\delta,R_0\) therefore suffices. The square divisors with \(\ell>T^{1/8}\) remove at most \(O(H/T^{1/8}+\sqrt T)=o(H/\log T)\) integers in the interval, by counting multiples individually. The contribution of primes above that cutoff to the reciprocal sum of any candidate is \(O(T^{-1/8})\), since it has at most nine such divisors. All prime divisors of \(d\le Y\) are below \(T^{1/8}\) for large \(X\). Thus each \(d\) gives \(\gg H/\log T\) suitable last factors, with an implied constant independent of \(d\).

Summing first over \(d\) supplies \(D(\log\log X)^{J-1}/\log X\) up to a positive constant, using the harmonic sum for the **fixed-ratio** counts of the first \(J-1\) factors. In the overlap sieve the interval for \(t\) now has length \(D/l\) instead of a constant times \(X/l\). The two required primes still exceed \(\exp((\log X)^{7/8})\). The rounding errors, already \(X^{o(1)}\) after summing, remain \(o(D/\log X)\). The sum of the main overlap bounds is \(O(D(\log\log X)^C/(\log X)^{3/2})\) by the same least-common-multiple sum. Subtracting these intersections finishes the count for odd indices. Scaling \(X,D\) by \(2^{-v}\) and applying the argument with \(\epsilon/2\) gives the stated bound for orders.
