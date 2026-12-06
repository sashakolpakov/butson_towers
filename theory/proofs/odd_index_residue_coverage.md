# Hadamard orders in every odd-index residue class

Fix an even modulus \(D\) and any odd residue \(a\bmod D\). The residue
may have a common factor with \(D\). For each fixed \(0<\delta<13/30\),
uniformly in \(X^{17/30+\delta}\le H\le X\), there are
\(\gg_{D,\delta}H/\log X\) integers \(m\in(X,X+H]\) with
\(m\equiv a\bmod D\) for which a real Hadamard matrix of order \(4m\)
exists. The indices counted here can all be taken outside the
completed-matrix product family based on the fixed design at 631 in
[the preceding manuscript, Appendix on the product closure](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex).
Each order has exact two-adic valuation two.

More generally, let \(L\) be an admissible exponent in Linnik's
least-prime theorem. For any fixed \(A>0\) and even \(D\le(\log X)^A\)
the same count is at least
\[
  c_{A,\delta}\frac{H}
       {D^{2L}\varphi(D)(\log(2D))^8\log X} .                 \tag{1}
\]
The lower bound counts distinct orders and does not resolve the
existence question for every \(m\) in a class.

## The two constructions

For a prime \(s\equiv3\bmod8\), put \(b=s^2\). Xia, Xia, Seberry and
Zuo construct T-matrices \(T_1,\ldots,T_4\) on the additive group of
\(\mathbb F_{s^2}\). In their Theorem 6 the four sign functions of the
difference sets have total correlation zero off the identity, and at
each position an even number of their entries are negative. Applying
the order-four Walsh transform divided by four at each position gives
exactly one signed unit. Hence the four group-developed ternary
matrices have disjoint supports covering the square and satisfy
\(\sum_j T_jT_j^{\mathsf T}=bI\). Their convolution algebra is
commutative and group inversion interchanges its matrices with their
transposes. [Xia et al., Theorems 6 and 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16)

For \(k=2\) and prime \(q\equiv1\bmod4\), the classical Turyn
Williamson quadruple of width \((q+1)/2\) combines with these
T-matrices by Cooper–Wallis substitution. For \(k=4\) and prime
\(q\equiv3\bmod8\), the Paley matrix of width \(q+1\) admits a
four-by-four array of negacyclic blocks \(N_{ij}\) of width
\(w=(q+1)/4\). Set \(A_j=\sum_iT_i\otimes N_{ij}\). Their entries
are signs. Block-row orthogonality gives
\(\sum_j A_j A_j^{\mathsf T}=4bwI\). These four matrices commute with
one another and with their transposes, and group inversion tensored
with the reversing permutation of the negacyclic coordinates takes
each to its transpose. The Goethals–Seidel array therefore gives
order \(4bw\). Both constructions yield \(H(4m)\) at
\(m=b(q+1)/k\). [Williamson substitution and the four-block Paley proof](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) · [Seberry and Yamada, Theorem 4](https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf#page=9)

## Placing the index and excluding the fixed sources

Choose \(k\in\{2,4\}\) so \(ka\ne1\bmod3\) if \(3\mid D\).
For each odd prime \(p\mid D\), choose \(z_p\ne0\bmod p\) with
\(z_p^2\ne ka\bmod p\). There are at least two nonzero squares when
\(p\ge5\), and the choice of \(k\) handles \(p=3\). Take \(s\equiv
z_p\bmod p\) at each such prime and \(s\equiv3\bmod8\). This is a
reduced prime progression, so Linnik gives \(s\ll D^L\). In particular
\(b\) is coprime to \(kD\). The progression
\[
                  q\equiv ka b^{-1}-1\pmod{kD}
\]
is also reduced. It makes \((q+1)/k\) odd and \(m\equiv a\bmod D\).
Consequently \(q\equiv1\bmod4\) for \(k=2\) and \(q\equiv3\bmod8\)
for \(k=4\). [Linnik's least-prime theorem](https://www.mathnet.ru/eng/sm6196)

For each \((j,t)\in\{2,4\}\times\{1,631\}\), take two fresh primes
\(\ell\) outside the divisors of \(2Dbt(jb-kt)\). The factors \(jb-kt\)
are nonzero because \(b\) is the square of an odd prime.
Impose \(q\equiv kt/(jb)-1\bmod\ell\) at both. These additional
residues are reduced and ensure \(\ell\mid jm-t\). If \(t\mid m\),
then \(jm/t-1\) has at least two distinct prime divisors for large
\(X\). Thus no candidate arises from a direct Paley order or from
the linear prime-power inputs to the fixed design. The eight primes
can be taken \(\ll\log(2D)\). Indeed the product of all forbidden
nonzero factors is at most \((2D)^{O(1)}\), while the product of the
primes up to \(C\log(2D)\) exceeds this even after eight primes are
removed, for sufficiently large absolute \(C\).
The combined modulus \(R\) therefore satisfies
\(\varphi(R)\ll\varphi(D)(\log(2D))^8\).

The remaining infinite seeds of the stated grammar have index
\(t(q+1)q^j/2\) with \(j\ge1\), or belong to a fixed finite
collection of geometric progressions. The former give
\(O(\sqrt X\log X)\) indices through \(2X\), by counting
\(q=O(\sqrt X)\) and \(j=O(\log X)\), and the latter give
\(O(\log X)\). Finitely many individual inputs also have bounded
cost. The grammar's leaf bound excludes all nontrivial products and
doublings at exact two-adic valuation two. Removing these seeds
therefore excludes its entire stated closure. Other Hadamard
constructions can cover the same orders.

## Counting the primes

Put \(y=kX/b-1\) and \(h=\min(kH/b,y)\). Truncation removes at most
one unit of length. Here \(R\ll D(\log(2D))^8\), \(b\ll D^{2L}\),
and \(\log y\sim\log X\) uniformly for \(D\le(\log X)^A\).
Baker and Zhao's Lemma 11 at scale \(y^2\) gives a zero-free strip of
width \(\gg(\log y)^{-4/5}\) up to height \(y^2\) for all primitive
conductors dividing \(R\), since their radicals are polylogarithmic.
The extra Euler factors of imprimitive characters have no zeros in
this strip. Its width times \(\log y\) tends to infinity.
For any sufficiently small fixed \(\epsilon<\delta/4\),
\[
 h/\varphi(R)\ge y^{1/2+\epsilon}R^{1/6}+y^{17/30+\epsilon}
\]
eventually, and the heights \(y^{\epsilon/3}(y/h)^{1+o(1)}\)
are below \(y^2\). Corollary 1.4 of Chen, Gupta and Li supplies
von Mangoldt weight \((1+o(1))h/\varphi(R)\) in our reduced class.
Prime powers of exponent at least two contribute at most
\(O(\sqrt y\log^2 y)\). Thus the prime count is asymptotic to
\(kH/(b\varphi(R)\log X)\). The map from primes to indices is
injective. The omitted higher-stage seeds are negligible even at
the lower endpoint of the interval range, giving (1).
[Baker and Zhao, Lemma 11](https://arxiv.org/pdf/1412.0574#page=7) · [Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem4)

## Arithmetic progressions of certified orders

Fix an even modulus \(D\), an odd residue \(a\), an even residue \(t\),
and a length \(r\ge2\). For any fixed \(0<\delta<3/8\) and all large
\(X\), every interval \((X,X+H]\) with \(X^{5/8+\delta}\le H\le X\)
contains
\[
   \gg_{D,r,\delta} H^2/(\log X)^r
\]
distinct increasing progressions \(m,m+d,\ldots,m+(r-1)d\) with
\(m\equiv a\) and \(d\equiv t\bmod D\), such that each \(4(m+id)\)
is a real Hadamard order outside the fixed-design product family
specified above. All these orders are \(4\bmod8\).

For each \(0\le i<r\), apply the residue choice above to \(a+it\).
This gives \(k_i\in\{2,4\}\) and a prime \(s_i\equiv3\bmod8\) coprime
to \(D\), such that \(b_i=s_i^2\) differs from \(k_i(a+it)\) modulo
every odd prime dividing \(D\). Take the \(s_i\) distinct by Dirichlet's
theorem. Alongside \(m\equiv a,\ d\equiv t\bmod D\), require both
\(m\) and \(d\) to be divisible by every \(s_i^3\). For each
\((j,c)\in\{2,4\}\times\{1,631\}\), take two further primes \(\ell\),
all distinct and coprime to \(2Dc\prod_i b_i(jb_i-k_ic)\). Require
\(d\equiv0,\ m\equiv c/j\bmod\ell\). The Chinese remainder theorem
gives \(m=m_0+Mu,\ d=d_0+Mv\) with a fixed common modulus \(M\).

The affine forms
\[
    F_i(u,v)=k_i(m+id)/b_i-1
\]
have integer coefficients and pairwise nonparallel gradients
\((k_iM/b_i)(1,i)\). They are simultaneously nonzero modulo each
prime. At a prime dividing \(D\) this follows from the choice of
\(b_i\) and the parity of \(k_i\). At each \(s_j\) all forms equal
\(-1\), and at each auxiliary \(\ell\) they equal \(k_i c/(jb_i)-1\).
At any prime outside \(M\), take \(m=d=0\) modulo that prime. These
checks give a positive singular series. Indeed, away from the finitely
many primes dividing \(M\) or a pairwise determinant of the gradients,
each equation \(F_i=0\) cuts out a line of density \(1/p\), and two
lines meet in one point. The normalized local factor is
\(1+O_r(p^{-2})\).

Count pairs in the rectangle \(X<m\le X+H/4\),
\(H/(8r)<d\le H/(4r)\). Every index lies in the stated interval.
Choose \(0<\eta<\min(\delta,1/8)\) and
\(h=\lfloor X^{5/8+\eta}\rfloor\). In the \((u,v)\)-plane the rectangle
contains disjoint integer grid squares of side \(h\) whose total
area is \(\gg_{M,r}H^2\), since \(h=o(H)\). Translate each square
to \((\lfloor X\rfloor,\lfloor X\rfloor+h]^2\), translating the
arguments of the forms along with it. Their gradients and local
factors stay fixed, their constant terms are \(O_{M,r}(X)\), and
their values in the square are positive and of order \(X\).
Theorem 1.7 of Matomäki, Shao, Tao and Teräväinen gives von Mangoldt
weight equal to the singular series times \(h^2\), with a uniform
error \(o(h^2)\). There are \(O(\sqrt X\log X)\) higher prime powers
of size \(O(X)\). Each value of a form accounts for \(O(h)\) points
of a square, so their total weight is \(O(h\sqrt X(\log X)^{r+1})=o(h^2)\).
Dividing by \(O((\log X)^r)\) and summing the squares gives the stated
count with all \(F_i\) prime. [Matomäki, Shao, Tao and Teräväinen, Theorem 1.7](https://doi.org/10.1017/fmp.2023.28)

For each \(i\), the quotient \((m+id)/b_i\) is odd. Thus the prime
\(F_i\) has residue \(1\bmod4\) when \(k_i=2\), and \(3\bmod8\)
when \(k_i=4\). The two matrix constructions give every asserted
order. The auxiliary primes exclude the linear prime-power seeds at
every position. The remaining exceptional seeds through \(2X\) number
\(O(\sqrt X\log X)\). Each can occupy a specified position in \(O(H)\)
pairs, which removes \(o(H^2/(\log X)^r)\) progressions altogether.
The step \(d\) varies across this count. Fixing its exact value leaves
only one free parameter, and the prime forms then have parallel gradients.

## Clusters at prescribed offsets

For every \(r\ge1\) there is a \(K_0(r)\) with the following property.
Fix \(K\ge K_0(r)\) distinct even integers \(h_1,\ldots,h_K\), an even
modulus \(D\), and an odd residue \(a\bmod D\). For each fixed
\(0<\epsilon<19/40\) and \(X^{21/40+\epsilon}\le H\le X\), at least
\(\gg H/(\log X)^K\) starts \(n\equiv a\bmod D\) in \((X,X+H]\)
give real Hadamard matrices at \(4(n+h_i)\) for at least \(r\) of
the prescribed offsets. Those orders lie outside the earlier product
closure. The constant and the lower threshold for \(X\) may depend on
the fixed data. One may require every translated index to stay in the
interval by trimming its endpoints by \(\max_i|h_i|\).

Enlarge \(D\) to \(D'=\operatorname{lcm}(D,\prod_{p\le K}p)\), and
fix a lift \(a'\) of \(a\). For each \(i\) choose \(k_i\in\{2,4\}\)
and \(s_i\equiv3\bmod8\) prime as in the single-index argument, using
the target residue \(a'+h_i\bmod D'\). Write \(b_i=s_i^2\). We will
impose \(n\equiv a'\bmod D'\) and \(n\equiv-h_i\bmod s_i^3\).
At \(s_j\), for \(j\ne i\), we need
\(b_i\ne k_i(h_i-h_j)\bmod s_j\). To arrange this, choose the
\(s_i>K+3\) successively. At each previously chosen \(s_j\) there
is a nonzero square different from \(k_i(h_i-h_j)\). Prescribe a
square root of it for \(s_i\). Also omit prime divisors of the earlier
integers \(b_j-k_j(h_j-h_i)\). Dirichlet's theorem permits arbitrarily
large choices, so take every \(b_i>4(631+\max_{u,v}|h_u-h_v|)\) and
the rational numbers \(b_i/k_i-h_i\) distinct.

For each \(i\) and \((j,c)\in\{2,4\}\times\{1,631\}\), impose
\(n\equiv c/j-h_i\) at two fresh primes. Choose them coprime to
\(2D'c\prod_v b_v\) and to each \(jb_v-k_v(c+j(h_v-h_i))\).
The size bound on \(b_v\) makes these integers nonzero. The full CRT
class \(n=n_0+Mu\) now gives integer affine forms
\(F_i(u)=k_i(n+h_i)/b_i-1\) with positive slopes and distinct roots.
They are nonzero modulo every prime dividing \(M\) for all \(u\):
at \(s_i\) the corresponding form equals \(-1\), and the other
residues were chosen above. At a prime outside \(M\), the forms
exclude at most \(K\) residue classes and the prime exceeds \(K\).
Thus the forms are jointly admissible.

Alweiss and Luo's Theorem 4.1 gives \(\gg z/(\log y)^K\) integers
\(u\in(y-z,y]\) for which at least \(r\) forms are prime when
\(y^{21/40}\le z\le y\) and \(K\) is sufficiently large in terms of
\(r\). Our interval for \(u\) has upper endpoint \(y\asymp X/M\)
and length \(z=H/M+O(1)\), which meets these bounds for large \(X\).
Each prime gives the indicated matrix because \((n+h_i)/b_i\) is odd.
The fresh primes exclude the linear seeds, and translates of the
remaining exceptional seeds discard \(O(K\sqrt X\log X)\) starts.
[Alweiss and Luo, Theorem 4.1](https://arxiv.org/pdf/1707.05437#page=12)

The sieve selects the successful offsets. Indeed, write \(\mathcal F\)
for the union of all indices \(s^2(q+1)/k\) above, with \(s,q\) prime
and \(k\in\{2,4\}\). Then
\[
  \#(\mathcal F\cap[1,X])\sim
  \left(2\sum_{s\ {\rm prime},\,s\equiv3\bmod8}s^{-2}\right)
  \frac{X}{\log X}.
\]
For fixed \(s,k\), the primes \(q\equiv k-1\bmod 2k\) give
\(\sim X/(s^2\log X)\) distinct indices by the prime number theorem
in progressions. For two distinct recipes, restrict the index to
multiples of both squares. The two resulting prime forms have different
roots, since \(s^2/k\) determines \(s,k\). The upper-bound sieve for
two linear forms gives \(O(X/\log^2 X)\) common indices for each fixed
pair. Hence the leading constants add for any finite list. For
\(S<s\le X^{1/4}\), Chebyshev's prime bound gives a total
\(\ll X/(S\log X)\). For \(s>X^{1/4}\), summing \(O(X/s^2)\) up to
\(s\le 2\sqrt X\) costs \(O(X^{3/4})\). Letting \(S\) tend to infinity
proves the formula. Consequently, if \(0\le w=o(\log X)\), at most
\(O((w+1)X/\log X)=o(X)\) integer starts in \([X,2X]\) see any
member of \(\mathcal F\) in \([n,n+w]\). This limit concerns these
two recipes at all their prime-square multipliers. [Upper-bound sieve for linear forms, Theorem 2.5](https://ford126.web.illinois.edu/sieve2023.pdf#page=19)

## Counting additional odd indices after removing the prime-square family

Let $\mathcal F$ be the prime-square family counted in the previous
section. Put $\mathcal G=\{2^a10^b26^c:a,b,c\ge0\}$ and let
$\mathcal B$ consist of the distinct integers
$$
  1+g\quad(g\in\mathcal G,\ g>1,\ g\ne8),\qquad
  p^{4j+2}\quad(p\equiv3\bmod8\text{ prime},\ j\ge1).
$$
For $B\in\mathcal B$ and $k=2,4$, count the odd indices
$m=B(q+1)/k$ with $q$ prime and $q\equiv k-1\bmod 2k$.
Delete every index in $\mathcal F$ or in the fixed-design completed
product family from the preceding manuscript. Write $\mathcal N$
for the remaining set. Each member gives a real Hadamard matrix of
order $4m$.

For fixed $\delta>0$, uniformly on $X^{17/30+\delta}\le H\le X$,
$$
  \#\bigl(\mathcal N\cap(X,X+H]\bigr)
     =(C_{\rm add}+o(1))\frac{H}{\log X},\qquad
  C_{\rm add}=
    2\!\sum_{\substack{g\in\mathcal G\\g>1,\ g\ne8}}\frac1{1+g}
     +2\!\sum_{\substack{p\ {\rm prime}\\p\equiv3\ (8)}}
                                      \frac1{p^2(p^4-1)} .
$$
The additional coefficient is $1.903071089149\ldots$. The coefficient of
$\mathcal F$ alone is about $0.24762$. These count distinct orders
outside the specified constructions. Other matrix constructions
can give some of these orders. The same asymptotic for
$\#(\mathcal N\cap(x,x+H])$ holds for all but $o(X)$ integer starts
$x\in[X,2X]$ whenever $X^{2/15+\delta}\le H\le X$. Here $H$ is
fixed for each $X$, and the error is relative to $H/\log X$.

**Matrix inputs.** Take a binary Golay pair $A,D$ of length $g$. The
two coefficient words $(A+D)/2,(A-D)/2$ have one signed unit between
them at each site and their summed aperiodic norm is $g$. Append a
single unit on a third coordinate. It is orthogonal to both previous
coordinates, so the length-$g+1$ word has constant total norm $g+1$.
Cyclic folding gives the required T-matrices. Binary Golay pairs exist
at every indicated $g$ by the three seed pairs and their classical
multiplication. In the other family $s=p^{2j+1}\equiv3\bmod8$ is a
prime power. Xia, Xia, Seberry and Zuo's theorem gives T-matrices
of order $s^2$. Apply the two block substitutions already proved
above to each $B$.
[Turyn's Golay constructions](https://doi.org/10.1016/0097-3165%2874%2990056-9) ·
[Xia et al., Theorem 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16)

The parameters $(a,b,c)$ give distinct $g$, by taking valuations at
5, 13 and 2 in that order. For $s\equiv3\bmod8$, the integer
$s^2-1$ has two-adic valuation three. Thus an equality $s^2=1+g$
with one of the prime powers under consideration forces $a+b+c=3$.
Among the ten integers $1+8\cdot5^b13^c$, $b+c\le3$, the only squares
are $9$ and $2601=51^2$, and $51$ is not a prime power. Removing
$g=8$ therefore removes the only duplicate with the original
prime-square multipliers. Also $631-1=630$ is not in $\mathcal G$.
Both reciprocal sums converge: $\sum_{g\in\mathcal G}g^{-1}$ is a
product of three geometric series, and $\sum_{j\ge1}p^{-4j-2}=
1/(p^2(p^4-1))$.

For the numerical value, summing over $0\le a\le74$, $0\le b\le24$,
$0\le c\le17$ and primes $p\le10^5$ gives $1.9030710891493874196096$
to twenty decimal places. In the first sum replace $1/(1+g)$ by
$1/g$ in the omitted terms and sum the three geometric tails. In the
second use $2/(p^2(p^4-1))\le3/p^6$. The total omitted is at most
$$
 \frac{208}{45}\bigl(2^{-75}+10^{-25}+26^{-18}\bigr)
       +\frac{3}{5(10^5)^5}<1.24\cdot10^{-22}.
$$

**Distinct images and tails.** For a fixed $B,k$, the prime number
theorem in progressions in the stated interval range gives
$(1+o(1))H/(B\log X)$ indices. Here the prime interval has length
$kH/B$ and $\varphi(2k)=k$. Consider any fixed finite list, including
any original prime-square multipliers one wants to remove. A shared
index for two different recipes is a multiple of both multipliers.
After setting $m=\operatorname{lcm}(B,B')u$, the two prime forms
have different roots because $B/k$ determines the odd integer $B$
and $k\in\{2,4\}$. The two-form upper-bound sieve on this interval
costs $O_{B,B'}(H/(\log X)^2)$. The same argument excludes the linear
prime seeds of the earlier manuscript with multipliers 1 and 631.
Higher prime powers in those linear seeds, along with the remaining
seeds and their closure, have the $O(\sqrt X\log X)$ bound or the
valuation exclusions proved above. These errors are negligible here.
[Two-linear-form sieve](https://ford126.web.illinois.edu/sieve2023.pdf#page=19)

To remove the cutoff $B\le U$, fix a small $\alpha>0$.
For $U<B\le X^\alpha$, the interval upper bound for primes, applied
without a residue condition, bounds the contribution by
$O((H/\log X)\sum_{B>U}1/B)$ whenever $H\ge X^\theta$ with
$\theta>\alpha$. For larger eligible $B=s^2$, bound each contribution
by $O(H/B+1)$ and sum over $X^{\alpha/2}<s\le 2\sqrt X$.
This costs $O(HX^{-\alpha/2}+\sqrt X)$. The same estimate works for
the old prime-square recipes being removed. The larger $B=1+g$ cost
$O((1+HX^{-\alpha})(\log X)^3)$ because there are only
$O((\log X)^3)$ such $B\le 8X$. Thus the cutoff errors have
arbitrarily small normalized limsup by taking $U$ large whenever
$\theta>1/2$. Taking the finite-list limit proves the leading
constant. One can also exclude indices $s^2p$ for all prime powers
$s\equiv3\bmod8$ and primes $p$: for each fixed $s$ their prime form
has root zero and the same tail bound applies. Indices
$s^2p^{2^j}$ with $j\ge1$ are squares and contribute $O(\sqrt X)$.
This additionally separates the count from those explicit
[Miyamoto products](miyamoto_williamson_coverage.md).

**Odd residue classes.** Fix even $D$ and odd $a\bmod D$. The coefficient
for the indices in this class is the sum over $B\in\mathcal B$ and
$k=2,4$ of the following local contributions. Write $d=(B,D)$.
If $d\nmid a$, the contribution is zero. Otherwise let
$r=(a/d)(B/d)^{-1}\bmod D/d$. If $(kr-1,kD/d)=1$, the contribution
is $k/(B\varphi(kD/d))$; otherwise it is zero. Indeed the odd integer
$(q+1)/k$ must be $r\bmod D/d$, and $D/d$ is even. The fixed-modulus
prime estimate and exactly the overlap arguments above now apply.
This coefficient is positive in every odd class. Take a prime
$p\equiv3\bmod8$ and $k$ making the earlier prime-square recipe
primitive in this class, with $(p,D)=1$. Set $l=1+2\varphi(D)>1$.
Then $p^{2l}\equiv p^2\bmod D$, and $B=p^{2l}$ belongs to the
additional family.

There are already $\gg_{D,\delta} H/\log X$ indices of $\mathcal N$
in this class in **every** interval $X^{13/25+\delta}\le H\le X$.
Runbo Li's Theorem 3 gives at least
$0.004y^{0.52}/(\varphi(Q)\log y)$ primes in $(y-y^{0.52},y]$
in each reduced class modulo $Q\le(\log y)^K$. Here $Q=kD/d$
is fixed. Partition the prime interval for the single eligible $B,k$
above into intervals of that length, taking successive right
endpoints from right to left. The leftover length is $O(X^{0.52})=o(H)$.
Finite overlaps have the same sieve upper bound throughout this
range. For the infinite original tail take $U$ large enough that
its upper bound is smaller than half the positive lower bound.
Li's result is a preprint. At the slightly longer length
$X^{21/40+\delta}$ the published minorant of Alweiss and Luo,
Theorem 2.3(ii)–(iii), gives the same conclusion: bound the discrepancy
at one fixed modulus by their sum of discrepancies, and use their
long-interval lower bound for the reference mass.
[Li, Theorem 3, p. 35](https://arxiv.org/pdf/2308.04458v8#page=35) ·
[Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8)

**Most shorter intervals.** For a fixed finite list of recipes,
including fixed $D$, each corresponding prime progression obeys
the asymptotic in almost all windows of length $H\ge X^{2/15+\delta}$.
We give the analytic inputs since this is an average over the starting
point at a *fixed* modulus. In Harm's Corollary 2.12 take
$A>30/13$ sufficiently close to $30/13$ that $1-2/A<2/15+\delta/2$.
For any fixed modulus $Q$, the bound in Chen, Gupta and Li's Theorem
1.2 that applies to every modulus is
$$
 \sum_{\chi\bmod Q}N(\sigma,T,\chi)
  \ll (QT)^{o(1)}
  \left(Q^{(7/3)(1-\sigma)}T^{2(1-\sigma)}
       +(QT)^{(30/13)(1-\sigma)}\right).
$$
For $1/2<\sigma\le4/5$ the excess in $A$ absorbs the $o(1)$
uniformly, since $1-\sigma\ge1/5$. The total-zero bound
$O_Q(T\log(2T))$ suffices at $1/2$. For $4/5\le\sigma\le1$
Jutila's log-free bound is $O_\eta((QT)^{(2+\eta)(1-\sigma)})$.
Take $0<\eta<A-2$. Thus Harm's Condition 1.2 holds with $g(Q,T)=1$
and an implicit constant depending on $Q,A$. In Corollary 2.12 this
gives the prime number theorem in almost every interval of length
$h\ge Y^{1-2/A+\varepsilon}$ at scale $Y$, for any sufficiently small
fixed $\varepsilon>0$. After the fixed linear rescaling of the
endpoint and length, rounding changes a prime count by $O(1)$.
Each integer prime endpoint has at most $O_B(1)$ original starts
mapping to it, and the scaled endpoints lie in a bounded number of
dyadic intervals. Thus the integer-endpoint conclusion of the
corollary proves convergence in probability
for each fixed recipe. Fixed overlaps have $O(X/\log^2 X)$ members
through $3X$ and the higher seeds have $O(\sqrt X\log X)$.
[Harm, Corollary 2.12](https://arxiv.org/html/2507.15334v2#S2.Thmtheorem12) ·
[Chen, Gupta and Li, Theorem 1.2](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem2) ·
[Jutila, Theorem 1, equation (1.7)](https://journals.msp.org/mscand/article/download/1943/1942/1974#page=2)

Each such exceptional index occurs in at most $H+1$ windows with
integer starts. The tail count through $3X$ has normalized limsup
$O(\sum_{B>U}1/B)$ on the scale $X/\log X$, by the dyadic estimate
above (or by the same upper bounds cumulatively). Averaging over
window starts, applying Markov's inequality, and then sending $U$
to infinity show that all omitted terms are negligible in probability
relative to $H/\log X$. This proves the same leading constant outside
$o(X)$ starts, including the stated coefficient in every fixed odd
class. The statement concerns the chance that a *window* contains
many certified indices; the set counted here still has density zero
among the odd indices.

## Windows of logarithmic length

Let the integer start $x$ be chosen uniformly from $[X,2X]$, and let
$w=w(X)\ge0$ be an integer. For the additional family $\mathcal N$
defined above, if $w=o(\log X)$, then
$$
  \Pr\bigl([x,x+w]\cap\mathcal N\ne\varnothing\bigr)
          =(C_{\rm add}+o(1))\frac{w+1}{\log X}.
$$
The $+1$ includes both endpoints, in particular the case $w=0$.
For each fixed $\lambda>0$, the probability has positive lower
limit at $w=\lfloor\lambda\log X\rfloor$. These probabilities concern
the indicated subset of Hadamard orders $4m$.

Write $Y(x)$ for the number of members in the window. Each index in
$[X+w,2X]$ occurs at exactly $w+1$ starts. There are $O(w+1)$ boundary
indices on either side, so their effect on the sum of $Y(x)$ over
starts is $O((w+1)^2)$. The dyadic count therefore gives
$\mathbb E Y=(C_{\rm add}+o(1))(w+1)/\log X$ throughout
$w=O(\log X)$. This is already the upper bound for the probability
of a nonempty window.

For the lower bound retain a fixed finite list $B\le U$ of additional
multipliers, while still deleting every old index specified in the
definition of $\mathcal N$. Write $Y_U$ for the resulting count and
$C_U=2\sum_{B\in\mathcal B,\,B\le U}1/B$. Its expectation is
$(C_U+o_U(1))(w+1)/\log X$. Indeed the preceding finite-list proof
counts its distinct indices, and the tail of old recipes removed has
arbitrarily small normalized limsup.

Consider two distinct indices $m,m+d$ with $1\le d\le w$. For fixed
recipes $(B,k),(B',k')$, restrict $m$ to the simultaneous congruences
$B\mid m$, $B'\mid m+d$. If compatible they fix one class modulo
$\operatorname{lcm}(B,B')$. The two prospective primes are the
integer affine forms $km/B-1$ and $k'(m+d)/B'-1$ on this class.
The roots coincide precisely when
$$
          D(d)=kk'd+k'B-kB'=0 .
$$
In that case the forms are proportional. Their slopes cannot be
equal when $d>0$ and their roots coincide. Two different proportional
forms with fixed positive slopes can both be prime only at a bounded
value, since the reduced ratio of those primes is then the fixed
ratio of the slopes. This case contributes nothing for large $X$.

For $D(d)\ne0$ the two-linear-form upper-bound sieve on a dyadic
interval gives
$$
 \ll_U \frac{X}{(\log X)^2}
     \prod_{\ell\mid D(d)}\left(1+\frac{C}{\ell}\right)
$$
possible pairs. The constant $C$ is absolute after absorbing in the
implied constant the primes dividing the fixed slopes and denominators.
Outside these primes the two roots are different modulo $\ell$ unless
$\ell\mid D(d)$ (the factor from the common progression step is fixed).
This gives the indicated local factors in the sieve. A nonprimitive
form can contribute only a bounded prime divisor of its slope.
[Ford, upper-bound sieve for distinct affine forms](https://ford126.web.illinois.edu/sieve2023.pdf#page=19)

The products above sum to $O_U(w+1)$ over $1\le d\le w$ with
$D(d)\ne0$. Expand them as a sum of $\mu^2(e)C^{\omega(e)}/e$ over
$e\mid D(d)$; here $\mu$ is the Möbius function and $\omega(e)$ counts
its distinct prime divisors. Primes dividing $kk'$ can be absorbed
before expanding. Each remaining $e$ then allows at most $w/e+1$
values of $d$, and $e\ll_U w+1$. The terms with $w/e$ contribute
$O_U(w)$ by convergence of $\prod_\ell(1+C/\ell^2)$. The terms with
1 contribute $O_U((\log(2w+2))^{C'})=O_U(w+1)$ by the elementary
upper bound for $\sum_{\ell\le y}1/\ell$. This bound includes fixed
$w$. After summing the finite list of recipes, each index pair lies in
at most $w+1$ windows. Consequently
$$
         \mathbb E\binom{Y_U}{2}
                   \ll_U (w+1)^2/(\log X)^2 .
$$

If $w=o(\log X)$ this is $o_U((w+1)/\log X)$. Applying the first
two inclusion-exclusion terms to $Y_U$ gives a normalized liminf at
least $C_U$, and then $U\to\infty$ gives $C_{\rm add}$. No uniform
sieve constant in $U$ is needed. At $w=\lfloor\lambda\log X\rfloor$
keep any one nonempty finite list: $\mathbb E Y_U\to\lambda C_U>0$
and $\mathbb E Y_U^2=O_{U,\lambda}(1)$. Cauchy–Schwarz now gives
the positive lower limit.

## A small multiplier for every odd residue

**Multiplier lemma.** Write \(L=\log(2D)\) for an even integer \(D\ge2\).
For every odd residue \(a\bmod D\) there are \(k\in\{2,4\}\) and a
prime \(s\equiv3\bmod8\) such that
\[
 b=s^2\ll L^{32},\qquad (s,2D)=1,\qquad (ka-b,D)=1.              \tag{4}
\]
The constants are absolute. In particular \(s\) can be chosen even
when \(a\) shares a prime factor with \(D\).

If \(3\mid D\), choose \(k\) with \(ka\not\equiv1\bmod3\); otherwise
use \(k=2\). For \(\ell\ge5\) dividing \(D\), let \(\nu(\ell)\le2\)
be the number of nonzero solutions of \(u^2\equiv ka\bmod\ell\).
We will avoid these roots while choosing a prime \(s\).
For large \(D\) take \(Y=L^{16}\) and \(z=L^{101/100}\). Start with
the primes \(s\in(Y/2,Y]\) in the class \(3\bmod8\), and sieve the
forbidden roots at \(\ell\le z\). The local proportion is
\(g(\ell)=\nu(\ell)/(\ell-1)\) for these primes and zero otherwise.
It is always at most \(1/2\). For \(2\le w\le z\),
\(\sum_{w\le\ell\le z}g(\ell)\log\ell\le2\log(z/w)+O(1)\)
by Mertens' estimate, uniformly in \(D,a\). Also
\(\prod_{\ell\le z}(1-g(\ell))\gg(\log z)^{-2}\).

Here are the errors in using a lower-bound sieve. For squarefree \(d\)
formed from the sieving primes, CRT gives \(\nu(d)=\prod_{\ell\mid d}
\nu(\ell)\) reduced classes modulo \(8d\). Their expected total is
\((\operatorname{li}(Y)-\operatorname{li}(Y/2))g(d)/4\), where \(g\)
is extended multiplicatively. Define
\[
 E(T;q)=\max_{2\le y\le T}\max_{(u,q)=1}
    |\pi(y;q,u)-\operatorname{li}(y)/\varphi(q)|.
\]
The error is bounded by \(2\nu(d)E(Y;8d)\).
Ford's lower-bound sieve at dimension two needs only \(d\le z^{7.8}\),
which here is \(Y^{0.492375}\).
For each fixed \(J\), the total error in this range is
\(O_J(Y/(\log Y)^J)\). Indeed, apply Cauchy–Schwarz with weight
\(E(Y;8d)\). Bombieri–Vinogradov bounds the sum of the weights by
\(O_A(Y/(\log Y)^A)\) for any fixed \(A\). The second weighted
sum, with the factor \(\nu(d)^2\), is \(O(Y(\log Y)^5)\):
use \(E(Y;8d)\ll Y\log Y/d\) and
\(\sum_{d\le Y}\mu^2(d)4^{\omega(d)}/d\ll(\log Y)^4\).
This proves the claimed error and leaves \(\gg Y/(\log Y)^3\)
primes after sieving. [Ford, Theorems 3.3(ii) and 3.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=32) ·
[Bombieri, *On the large sieve*](https://doi.org/10.1112/S0025579300005313)

Each \(\ell\mid D\) greater than \(z\) excludes at most
\(2(Y/z+1)\) integers. There are \(O(L)\) such primes. Since
\(L/z=L^{-1/100}\), removing these candidates and the \(O(L)\)
primes \(s\mid D\) costs \(o(Y/(\log Y)^3)\). A surviving \(s\)
satisfies (4), including the condition at 3. Increasing the absolute
constant handles the bounded range, by the reduced progression
construction above.

**Consequence in every short interval.** In the first theorem of
this note the denominator \(D^{2L_0}\varphi(D)(\log(2D))^8\), where
\(L_0\) denotes a Linnik exponent, can be replaced by
\(\varphi(D)(\log(2D))^{40}\). In fact for fixed \(K,\delta>0\),
\(D\le(\log X)^K\) and \(X^{21/40+\delta}\le H\le X\), the number of
distinct eligible indices in \((X,X+H]\) and \(a\bmod D\) is
\[
            \gg_{K,\delta}\frac{H}{\varphi(D)L^{40}\log X}.         \tag{5}
\]
Each gives a real \(H(4m)\) outside the earlier fixed-design product
closure. To see this, use (4) and the eight auxiliary primes in
[the exclusion argument](#placing-the-index-and-excluding-the-fixed-sources).
They can still be chosen \(\ll L\), since \(b\ll L^{32}\) and the
product of the forbidden factors is \(D^{O(1)}\). We obtain a reduced
prime class \(u\bmod R\) with \(kD\mid R\), \(R/D\ll L^8\) and
\(\varphi(R)\ll\varphi(D)L^8\). Every prime \(q\) in it gives
\(m=b(q+1)/k\equiv a\bmod D\); the two block constructions above
give the matrix. The prime interval has length \(kH/b\) at scale
\(\asymp X/b\). The short-interval prime minorant gives
\(\gg H/(b\varphi(R)\log X)\) primes, uniformly for these polylogarithmic
moduli. Its use at this exponent is detailed in the
[short-interval argument](short_interval_dyadic_layers.md#shorter-intervals-for-small-moduli).
After the eight exclusions, at most \(O(\sqrt X\log X)\) remaining
exceptional seed indices through \(2X\) need removal. This is smaller
than (5). [Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8)

## Every odd residue for every modulus up to a small power

Fix \(32/37<\alpha\le1\). There is an \(\eta=\eta(\alpha)>0\) such
that for all sufficiently large \(X\), every even \(2\le D\le X^\eta\)
and every odd \(a\bmod D\) have the following property. In every
interval \(I=(U,U+H]\subset[X,2X]\) of length \(H\ge X^\alpha\),
there are at least
\[
   \gg_\alpha \frac{H}
        {\varphi(D)D^{1/2}(\log(2D))^{44}\log X}
\]
distinct odd indices \(m\equiv a\bmod D\) for which \(H(4m)\) exists
outside the earlier fixed-design product closure at 631. For example,
\(\alpha=9/10\) gives one absolute positive exponent \(\eta\) with
no exceptional moduli or residue classes. For fixed \(0<\delta<1/2\)
one can replace the denominator factor \(D^{1/2}(\log(2D))^{44}\)
by \(D^\delta(\log(2D))^{40+8\delta}\). The implied constant in
this last estimate can depend ineffectively on \(\delta\).

Put \(L=\log(2D)\). The [small multiplier lemma](#a-small-multiplier-for-every-odd-residue)
gives \(b=s^2\ll L^{32}\), with \(s\) prime and \(s\equiv3\bmod8\),
and \(k=2\) or 4 for which \((b,kD)=(ka-b,D)=1\). Prescribe
\(q\equiv kab^{-1}-1\bmod kD\). This is a reduced class, and
\(m=b(q+1)/k\) is an odd integer in the desired class for every
prime \(q\) in it. The [two matrix constructions](#the-two-constructions)
give \(H(4m)\). For each \((j,t)\in\{2,4\}\times\{1,631\}\), impose
two further prime congruences on \(q\) as in the
[fixed-source exclusion](#placing-the-index-and-excluding-the-fixed-sources).
The eight auxiliary primes are distinct, coprime to \(kD\), and
\(\ll L\). These congruences force two distinct prime factors of
\(jm/t-1\) whenever \(t\mid m\). Together they give one reduced class
\(u\bmod R\) with
\[
           kD\mid R,\qquad R\ll DL^8,\qquad
           \varphi(R)\ll\varphi(D)L^8 .
\]
The other fixed-source indices left to remove number
\(O(\sqrt X\log X)\) through \(2X\).

The prime variable runs over \((x-h,x]\), where
\[
    x=k(U+H)/b-1,\qquad h=kH/b,\qquad x\asymp X/b .
\]
In particular \(4\le h\le x\) and \(\log x\sim\log X\) uniformly.
If there is an exceptional real zero \(\beta_1\) for the modulus
\(R\), write \(\chi_1\) for its real character and put
\[
    \lambda=\frac{1}{h}\int_{x-h}^{x}
                   (1-\chi_1(u)t^{\beta_1-1})\,dt,\qquad
    \theta=32/37 .
\]
In its absence put \(\lambda=1\) and \(\theta=7/12\).
Thorner and Zaman's inequalities (1.2) and (1.7) give
\(\lambda\gg\min(1,(1-\beta_1)\log x)\gg R^{-1/2}\)
in the exceptional case, with an effective constant. Thus in both cases
\[
     \frac{\lambda h}{\varphi(R)}
       \gg \frac{H}{\varphi(D)D^{1/2}L^{44}}
       \gg X^{\alpha-3\eta/2-o(1)} .
\]
[Thorner and Zaman, Theorem 1.1 and (1.2), (1.7)](https://arxiv.org/pdf/2108.10878#page=2)

To check the relative error as well as the size of the main term,
fix \(\epsilon=(\alpha-32/37)/4\). First choose \(\eta>0\)
small enough that \(\alpha-3\eta/2>32/37+2\epsilon\).
Then \(\lambda h/\varphi(R)\ge x^{\theta+\epsilon}\), the hypothesis
of Theorem 1.1. Its error relative to \(\lambda h/\varphi(R)\) is
bounded by
\[
 C_\epsilon\exp\!\left(
 \frac{-c_\epsilon\log x}{
  \log R+(\log(x/h))^{2/3}(\log^+\!\log(x/h))^{1/3}
        +(\log x)^{2/5}(\log\log x)^{1/5}}\right).
\]
Here \(x/h\ll X/H\), so the last two terms in the denominator are
\(o(\log X)\) uniformly, while \(\log R\le(\eta+o(1))\log X\).
Decrease \(\eta\) if needed to make
\(C_\epsilon\exp(-c_\epsilon/(2\eta))<1/2\). The sum of \(\log q\)
over the primes in this reduced class is therefore at least
\(\lambda h/(2\varphi(R))\). Division by \(\log x\) gives the
claimed number of primes, and each gives a distinct index \(m\).
The bound exceeds \(X^{32/37+\epsilon}/\log X\) up to a constant,
so deleting the remaining \(O(\sqrt X\log X)\) indices preserves it.
For the stated \(\delta\)-variant, (1.2) gives instead
\(\lambda\gg_\delta R^{-\delta}\). The effective estimate already
checked the hypotheses of Theorem 1.1.

This extends the modulus range in which every class is covered. It
counts orders at exact two-adic valuation two in each progression.
The estimate does not establish existence at a prescribed index.

### The expected scale in most classes of each prime modulus

Fix \(32/37<\alpha\le1\) and \(0<\rho<1\). For all large \(X\) and
**every** odd prime \(\ell\le X^{\eta(\alpha)}\), at least
\((1-\rho)\ell\) residues \(a\bmod\ell\) have the following property.
Every \(I\subset[X,2X]\) of length \(H\ge X^\alpha\) contains
\[
                         \gg_{\alpha,\rho}\frac{H}{\ell\log X}
\]
distinct odd \(m\equiv a\bmod\ell\) giving \(H(4m)\) outside the
fixed-design closure at 631. The same classes work for all the
intervals. The bound on their counts has no exceptional-zero factor.

Choose a fixed \(J>2/\rho\) and distinct primes \(s_i\equiv3\bmod8\)
for \(1\le i\le J\). Set \(b_i=s_i^2\) and use \(k=4\) throughout.
For each \((j,t)\in\{2,4\}\times\{1,631\}\), choose two distinct
auxiliary primes outside the divisors of every
\(2b_it(jb_i-4t)\), taking eight different primes in all. Their
product \(C\) is fixed. For now let \(\ell\) be large enough to
avoid \(8C\), all \(b_i\) and the differences \(b_i-b_j\) for
\(i\ne j\). The prime variable \(q\) has one common modulus
\(R=8C\ell\). In branch \(i\), prescribe \(q\equiv3\bmod8\), the
eight fixed-source exclusion congruences for \(b_i\) at the divisors
of \(C\), and
\[
                         q\equiv 4ab_i^{-1}-1\bmod\ell .
\]
The class \(u_i\bmod R\) is reduced unless \(a=d_i=b_i/4\bmod\ell\).
Apart from these \(J\) distinct residues, all branches are available.

If \(R\) has no exceptional zero, every available branch has
\(\lambda=1\). Otherwise its exceptional real character \(\chi_1\)
has nontrivial component at \(\ell\) once \(\ell\) is sufficiently
large in terms of \(C\). A character trivial there is induced by a
character of conductor dividing \(8C\). The finitely many nonprincipal
primitive \(L\)-functions of those conductors are all nonzero at one,
and the omitted Euler factors have no zeros of positive real part.
None can have a real zero in the defining interval
\([1-1/(13\log(3R)),1)\) for large \(\ell\).
Hence the component at \(\ell\) is its quadratic character \(\chi\).
The residue at \(8C\) is fixed by CRT in each branch, so the sign
\(\sigma_i\) contributed there can depend on \(\chi_1\) and \(i\),
but is independent of \(a\). Since \(4/b_i\) is a nonzero square
modulo \(\ell\),
\[
                      \chi_1(u_i)=\sigma_i\chi(a-d_i).
\]
Whenever one of these signs is negative, its branch has
\(\lambda\ge1\) in every interval.

Extend \(\chi\) by zero at zero and put
\(T(a)=\sum_i\sigma_i\chi(a-d_i)\). For \(i\ne j\) one has
\(\sum_a\chi(a-d_i)\chi(a-d_j)=-1\): away from \(d_j\) the quotient
\((a-d_i)/(a-d_j)\) runs through all residues except one, namely
the value 1. Squaring and summing therefore gives
\[
        \sum_{a\bmod\ell}T(a)^2
          =J\ell-\Bigl(\sum_i\sigma_i\Bigr)^2\le J\ell .
\]
Outside the \(d_i\), failure of every branch requires \(T(a)=J\).
At most \(\ell/J+J\) residues must therefore be discarded. For all
large \(\ell\) this is at most \(\rho\ell\).

For each remaining \(a\), apply Theorem 1.1 in one branch with
\(\lambda\ge1\). Here \(b_i\) and \(C\) are fixed in terms of \(\rho\),
\(\log R\le(\eta+o(1))\log X\), and the prime interval has length
\(4H/b_i\). The same choice of \(\eta(\alpha)\) as above gives
relative error less than \(1/2\) for large \(X\). The prime count is
\(\gg_{\alpha,\rho}H/(\ell\log X)\); the map \(q\mapsto b_i(q+1)/4\)
is injective. The remaining \(O(\sqrt X\log X)\) old seed indices
are negligible. For the finitely many smaller \(\ell\), apply (5)
at \(D=2\ell\) to the unique odd lift of each \(a\). Taking the
minimum of these finitely many constants gives the stated bound
for every class of those primes.

## Every odd residue for almost all larger moduli

Fix \(A,B>0\) and \(0<\eta<1/2\). For each
\(2\le U\le X^{1/2-\eta}\), all but \(O_{A,B,\eta}(U/(\log X)^A)\)
even moduli \(D\in[U,2U]\) have the following property. For **every**
odd residue \(a\bmod D\) and **every** interval \(I\subset[X,2X]\)
of length \(H\ge X/(\log X)^B\), at least
\[
           \gg_{A,B,\eta}\frac{H}{\varphi(D)(\log(2D))^{40}\log X}
\]
distinct indices \(m\in I\), \(m\equiv a\bmod D\), give \(H(4m)\)
outside the same fixed-design closure. The exceptional set of moduli
is common to all the intervals and residue classes.

Use (4) and the eight additional congruences as in (5). All candidate
prime moduli satisfy \(R\le C U(\log X)^8\). Call such a modulus bad if
\[
                      E(8X;R)>\frac{X}{U(\log X)^{B+44}}.
\]
They lie within the Bombieri–Vinogradov range for \(8X\) with an
arbitrary fixed logarithmic saving. Thus for any fixed \(J\) the
number of bad \(R\) is \(O_J(U(\log X)^{B+44-J})\).
Discard every \(D\) for which some such \(R\) is a multiple of \(D\)
with quotient \(\ll(\log X)^8\). Each bad \(R\) removes
\(O((\log X)^8)\) moduli. Taking \(J>A+B+53\) gives the exceptional
set asserted above.

For every remaining \(D\), the prime interval corresponding to \(I\)
has endpoints in \([2,8X]\) for large \(X\), and length \(kH/b\).
The difference of its logarithmic integrals divided by \(\varphi(R)\)
is \(\gg H/(b\varphi(R)\log X)\). Both endpoint errors together
are \(\le 2X/(U(\log X)^{B+44})\), smaller uniformly since
\(b\varphi(R)\ll U(\log X)^{40}\). The map \(q\mapsto m\) is injective.
The residual \(O(\sqrt X\log X)\) seed indices are negligible as well:
the lower bound is \(\gg X^{1/2+\eta}/(\log X)^{B+41}\).

### Many occupied classes for every large even modulus

Write \(\mathcal N\) for the set of additional odd indices defined above,
after the prescribed deletions. Suppose \(L=L(X)\to\infty\),
\(L\le\log X\), and \(Q=X/(L\log X)\). For **every** even integer
\(Q<D\le2Q\), put \(d=(3,D)\) and \(M=D/d\). At least
\(\gg\varphi(M)\) odd residue classes modulo \(D\) each contain
\[
       \gg \frac{X}{\varphi(M)\log X}
\]
distinct members of \(\mathcal N\cap(X,2X]\). All constants are absolute.
In particular, the number of indices in each such class tends to infinity.

Use the single multiplier \(B=3\) with \(k=4\), so
\(m=3(p+1)/4\) and \(p\equiv3\pmod8\). The fixed-multiplier estimate
above, including the deletions, gives \(S\sim X/(3\log X)\) distinct
surviving indices. Two source primes give the same \(m\bmod D\) precisely
when their difference is divisible by \(4M\). The integer \(M\) is even.
For all large \(X\) the primes in this construction exceed \(4M\)
uniformly in \(D\). Exactly \(\varphi(4M)/\varphi(8)=\varphi(M)\)
reduced residue classes modulo \(4M\) reduce to \(3\bmod8\).
Thus the construction has \(\varphi(M)\) compatible classes.

Let \(Y_a\) count the surviving indices in the class \(a\bmod D\).
In the sum \(\sum_a Y_a^2\), each off-diagonal pair comes from primes at
distance \(4Mj\), where \(1\le j\ll X/M\). The upper-bound sieve for
prime pairs at an even distance \(v\ll X\) bounds their number for
primes of size \(O(X)\) by
\[
 \ll \frac{X}{(\log X)^2}\,\mathfrak s(v),\qquad
 \mathfrak s(v)=\prod_{\substack{\ell\mid v\\\ell>2\ {\rm prime}}}
                        \frac{\ell-1}{\ell-2}.
\]
The bound is uniform in \(v\). [Ford, *Sieve Methods*, Theorem 2.5 and
Corollary 2.6](https://ford126.web.illinois.edu/sieve2023.pdf#page=21)

The product satisfies \(\mathfrak s(Mj)\le\mathfrak s(M)\mathfrak s(j)\)
and \(\mathfrak s(M)\ll M/\varphi(M)\). Expanding it over squarefree
divisors gives \(\sum_{j\le J}\mathfrak s(j)\ll J\), since
\(\prod_{\ell>2}(1+1/(\ell(\ell-2)))\) converges. Adding the diagonal,
\[
  \sum_a Y_a^2
   \ll S+\frac{X^2}{\varphi(M)(\log X)^2}
   \ll \frac{X^2}{\varphi(M)(\log X)^2}.
\]
At least \(S/2\) indices lie in classes with \(Y_a\ge S/(2\varphi(M))\).
Cauchy–Schwarz on these classes proves the assertion. Since
\(\varphi(M)\ge\varphi(D)/3\), this gives at least a constant times
\(\varphi(D)\) classes for every \(D\). The proportion here is relative to
the compatible classes. The next estimate explains why the denominator
\(D/2\), which counts all odd classes, changes the conclusion.

### A limit for the full multiplier family at primorial multiples

In the same range there is an even \(D\in(Q,2Q]\) for which the
proportion of all odd residues \(a\bmod D\) containing any member of
\(\mathcal N\cap(X,2X]\) is
\[
     \ll \left(\frac{L}{(\log\log X)^5}\right)^{1/6}
                  + O\!\left(L\log X\, X^{-5/12}\right).
\]
In particular, if \(L\to\infty\) and \(L=o((\log\log X)^5)\), this
proportion tends to zero. The estimate concerns indices supplied by
\(\mathcal N\). Existence of ordinary Hadamard matrices at other
indices is a separate question.

Take \(y=\tfrac12\log Q\). The prime number theorem gives
\(\prod_{\ell\le y,\ \ell\ {\rm prime}}\ell=Q^{1/2+o(1)}<Q\), so
some multiple \(D\) of this primorial lies in \((Q,2Q]\). Mertens'
product estimate gives \(\varphi(D)/D\ll1/\log y\ll1/\log\log X\).
The multiplier set has
\[
  \#\{B\in\mathcal B:B\le t\}\ll t^{1/6},\qquad
  \sum_{\substack{B\in\mathcal B\\ B>u}} B^{-1}\ll u^{-5/6}
  \quad(t,u\ge2).
\]
Indeed the Golay multipliers contribute \(O((\log(2t))^3)\).
Among the prime-power multipliers, sixth powers contribute \(O(t^{1/6})\)
and all higher exponents together contribute \(O(t^{1/10}\log(2t))\).
Dyadic summation gives the reciprocal bound.

Set \(U=L\log\log X\). If \(B\le U\) and \(m=B(p+1)/k\in(X,2X]\),
then \(p\ge 2X/U-1>4D\) for large \(X\). Write \(d_B=(B,D)\)
and \(M_B=D/d_B\). For a fixed \(B,k\), the residue of \(p\bmod kM_B\)
determines \(m\bmod D\). Every such prime gives a reduced residue,
including when \(B\) and \(D\) share prime factors. As \(B\) is odd
and \(M_B\) is even, there are at most
\(\varphi(kM_B)=k\varphi(M_B)\le k\varphi(D)\) such residues.
Summing over both values of \(k\) and all \(B\le U\) gives
\(O(U^{1/6}\varphi(D))\) occupied classes.

For \(U<B\le\sqrt X\), Chebyshev's bound applied to \(p\le 8X/B\)
gives \(O(X/(B\log X))\) indices per multiplier. For \(B>\sqrt X\)
only \(B\le 2X\) can contribute, since \(m\) is a multiple of \(B\).
Counting \(O(X/B+1)\) indices per multiplier bounds this part by
\(O(X^{7/12}+X^{1/6})\). Both estimates allow primes dividing \(D\).
Counting an occupied class once for each index in these two ranges
therefore gives an upper bound even before the prescribed deletions.
After division by \(D/2\) the three contributions are
\[
    \ll U^{1/6}\frac{\varphi(D)}D
                  +L U^{-5/6}+\frac{X^{7/12}}Q .
\]
Substitution of \(U=L\log\log X\) proves the claim.

### The number of indices in a typical residue class

Keep \(L\to\infty\), \(L\le\log X\) and \(Q=X/(L\log X)\). Choose a
pair \((D,a)\) uniformly from all even \(Q<D\le2Q\) and odd
\(0\le a<D\). Let \(T_X(D,a)\) count the distinct \(m\in\mathcal N\)
in \((X,2X]\) congruent to \(a\bmod D\). For every \(w=w(X)\ge0\)
with \(w=o(L)\),
\[
                    \Pr\{T_X(D,a)>w\}\longrightarrow1 .
\]
Each counted index gives an ordinary Hadamard matrix of order \(4m\).
The random choice is the modulus and residue class. The matrices follow
from the explicit constructions defining \(\mathcal N\).

We first give the mean error of a local formula for \(T_X\).
For \(B\in\mathcal B\), \(k\in\{2,4\}\), set \(d=(B,D)\) and
\(r=kD/d\). When \(d\mid a\), put
\[
       h=(a/d)(B/d)^{-1}\pmod{D/d},\qquad c=kh-1\pmod r .
\]
Define \(\kappa_{B,k}(D,a)=kD/(B\varphi(r))\) if \(d\mid a\) and
\((c,r)=1\), and set it to zero otherwise. Then
\[
 \mathbb E\left|
       \frac{D\log X}{X}\,T_X(D,a)
       -\sum_{\substack{B\in\mathcal B\\k\in\{2,4\}}}
                            \kappa_{B,k}(D,a)\right|=o(1).
 \tag{7}
\]
For a fixed \(D\) the sum converges since \(\sum_B1/B<\infty\).
Its mean over the \(D/2\) odd classes is exactly
\(4\sum_B 1/B=2C_{\rm add}\). Indeed odd \(a\) divisible by \(d\)
correspond bijectively to the classes \(c\bmod r\) with
\(c\equiv k-1\bmod 2k\). Exactly \(\varphi(r)/\varphi(2k)=\varphi(r)/k\)
of these are reduced, so the mean contribution of one \(B,k\) is \(2/B\).

To prove (7), first fix \(B,k\) and count the prime sources of this
recipe before deletions. For each compatible class they are the primes
\(p\equiv c\bmod r\) in
\((x_1,x_2]=(kX/B-1,\,2kX/B-1]\). For large \(X\) every such prime
exceeds \(r\), so classes with \((c,r)>1\) have no sources. For fixed
\(D\), distinct eligible \(a\) give distinct \(c\bmod r\). Each \(r\)
arises from at most as many \(D\) as there are divisors of \(B\), since
\(D=rd/k\). Gallagher's Barban–Davenport–Halberstam bound at the two
endpoints therefore gives
\[
 \sum_{D,a}^{*}
 \left|
     \psi(x_2;r,c)-\psi(x_1;r,c)
        -\frac{kX}{B\varphi(r)}
 \right|^2 \ll_B XQ\log X .
\]
The star restricts the sum to \(d\mid a\), \((c,r)=1\), and \(\psi\)
counts prime powers with von Mangoldt weights. The theorem sums over
all reduced classes of all moduli up to \(8Q\). Its range
\(x_i/(\log x_i)^3\le8Q\le x_i\) holds at both endpoints for fixed
\(B,k\) and large \(X\).
[Gallagher's bound as stated by Harper, p. 2](https://arxiv.org/pdf/2412.19644#page=2)

There are \(\asymp Q^2\) pairs. Cauchy–Schwarz and \(D\le2Q\) bound
the mean absolute error after multiplication by \(D/X\) by
\(O_B(\sqrt{Q\log X/X})=O_B(L^{-1/2})\).
At each fixed \(D\), removing proper prime powers costs at most
\(O_B(\sqrt X(\log X)^2)\) in total weight. Replacing \(\log p\) by
\(\log X\) on the remaining terms costs \(O_B(X/\log X)\) in total,
since \(|\log p-\log X|=O_B(1)\) on this interval.
After averaging over the \(D/2\) classes with factor \(D/X\), both
changes cost \(o_B(1)\). This proves (7) for the raw count of one recipe.

For the fixed finite list \(B\le U\), passing from a sum of raw counts
to distinct indices after the prescribed deletions costs
\(o_U(X/\log X)\) indices counted with multiplicity, by the two-form
sieve and tail bounds in **Distinct images and tails** above.
Each such index lies in one class for each \(D\), so its contribution
to the normalized mean error is \(2\log X/X\). For \(B>U\), the two
large-multiplier estimates in the preceding section bound the total
number of raw indices, with multiplicity, by
\[
            \ll \frac{X}{\log X}\,U^{-5/6}+X^{7/12}.
\]
The mean of the omitted local coefficients is exactly
\(4\sum_{B>U}1/B\ll U^{-5/6}\) at every \(D\). First let \(X\) grow
with \(U\) fixed, then let \(U\) grow. This proves (7) for
\(\mathcal N\).

It remains to show that the local sum is bounded below outside a small
fraction of pairs. Fix \(P\ge5\) and put \(M=\prod_{\ell\le P}\ell\),
where the product is over primes. For each odd residue \(A\bmod M\),
choose \(k=2\) or \(4\) with \(kA\not\equiv1\bmod3\). At each prime
\(5\le\ell\le P\), choose a unit \(u_\ell\) with
\(u_\ell^{14}\not\equiv kA\bmod\ell\). This is possible because
\(\ell-1\) does not divide \(14\) for any such prime, so the cyclic
unit group has at least two distinct fourteenth powers. By the Chinese
remainder theorem and Dirichlet's theorem choose a prime \(s>P\)
congruent to \(3\bmod8\), to \(1\bmod3\), and to each
\(u_\ell\bmod\ell\). Use \(B=s^{14}\), which belongs to \(\mathcal B\)
with \(j=3\). Then \((kA-B,M)=1\). This makes one fixed choice
\((B,k,s)\) for each \(A\), independent of \(X\).

Represent \(a\) in \([0,D)\) and use the choice for \(A=a\bmod M\).
It succeeds whenever \(s\nmid D\) and no prime \(\ell>P\) divides
both \(D\) and \(ka-B\). Indeed \(d=1\) and \(cB\equiv ka-B\bmod D\),
while \(c\equiv-1\bmod k\). On success its coefficient is
\(kD/(B\varphi(kD))\ge 1/B\).

For one \(A\) the condition \(s\mid D\) accounts for
\(O((Q/s)(Q/M+1))\) pairs, since \(D\le2Q\); if \(s>2Q\) the
count is zero. For a prime \(P<\ell\le2Q\) dividing \(D\), the
condition \(\ell\mid ka-B\) restricts \(a\equiv A\bmod M\) to one
class modulo \(M\ell\). There are \(O(Q/\ell)\) possible \(D\)
and \(O(Q/(M\ell)+1)\) possible \(a\) for each. Summing over \(A\)
and these primes bounds the total number of failed pairs by
\[
   \ll Q^2/P+M Q\log(2Q).
\]
Here we used \(s>P\), \(\sum_{\ell>P}\ell^{-2}\ll1/P\) and the
harmonic bound for \(\sum_{\ell\le2Q}\ell^{-1}\). Thus, with \(P\)
fixed, all except a proportion \(O(1/P)+o_P(1)\) have local sum
at least \(\delta_P=1/\max_A B>0\).

By (7) and Markov's inequality, except on a further \(o_P(1)\) of
the pairs, the normalized count on this set is at least \(\delta_P/2\).
It follows there that \(T_X\ge\delta_P X/(2D\log X)\ge\delta_P L/4\),
which exceeds \(w\) for large \(X\). The constant in \(O(1/P)\) is
absolute. Letting \(P\) tend to infinity proves the probability claim.
