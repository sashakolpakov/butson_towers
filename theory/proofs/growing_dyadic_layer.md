# Counting Hadamard orders at a prescribed growing power of two

Fix $b>0$ and $c>1$. In each interval $(X,cX]$ consider the orders with
two-adic valuation exactly $v=2+\lfloor b\log_3 X\rfloor$, where
$\log_j$ denotes the $j$-fold natural logarithm. Put

$$
 \eta_* = \frac{2+\log 2-\sqrt{(2+\log 2)^2-4}}{2}
          =0.444764\ldots .
$$

For any fixed $0<\eta<\eta_*$ write $h=|\log\eta|$ and
$s=\min\{11b/7,1/h\}$. The number of **distinct real Hadamard orders**
in this single layer is at least

$$
 \frac{X}{\log X}\exp\!\left[
       \left(s-\frac{h}{2}s^2+o(1)\right)(\log_3 X)^2\right].
 \tag{1}
$$

The construction uses Paley matrices and the classical products with two,
four and twelve inputs. For $b\ge 7/(11|\log\eta_*|)$, every constant
strictly below $1/(2|\log\eta_*|)=0.617122\ldots$ is admissible as
the coefficient in (1) for large $X$. All choices of $b,c,\eta$ are
fixed before taking the limit. [Paley's construction](https://doi.org/10.1002/sapm1933121311) ·
[Product rules and exact leaf counts](fixed_dyadic_coverage.md)

## One more shifted prime

Let $A=\{(p+1)/4:p\equiv3\pmod8\text{ prime}\}$. Each member is odd
and supplies $H(4a)$. Let $A_j$ consist of the distinct products of $j$
members, with $A_0=\{1\}$. Since $1\in A$, every $A_j$ contains $1$.
We will use sets $E_j\subseteq A_j$ and write

$$
 S_j(U)=\sum_{\substack{a\in E_j\\a\le U}}\frac1a,\qquad
 D_j(x)=\#(E_j\cap(x,cx]).
$$

For $Y=\exp((\log x)^\eta)$ and fixed $c$ we prove
$$
             D_j(x)\ge d_0\frac{x}{\log x} S_{j-1}(Y)
             \quad(j\ge1,\ x\ge x_0).                         \tag{2}
$$
The constants $d_0>0,x_0$ are independent of $j$.

First take $E_j=A_j$. Given $a\in E_{j-1}$ with $a\le Y$, count
$u=ad\in(x,cx]$ with $d\in A$. The prime number theorem in the fixed
class $3\bmod8$ gives $\gg_c x/(a\log x)$ choices uniformly, since
$x/a\ge x/Y\to\infty$. Distinct choices for a fixed $a$ give distinct
$u$. We subtract the pairwise overlaps between different $a$.

For two distinct cofactors $a,a'\le Y$, put $l=\operatorname{lcm}(a,a')$.
An overlap has $u=lt$, with both $Ut-1$ and $Vt-1$ prime, where
$U=4l/a$ and $V=4l/a'$. Fix $0<\alpha<1$ and sieve by primes up to
$z=\exp((\log x)^\alpha)$. The two primes being counted exceed $z$.
Every prime $q\nmid 2UV(U-V)$ excludes two distinct residues of $t$.
The number of overlaps for this pair is therefore at most

$$
 O_c\!\left(\frac{x(1+\log\log x)^{O(1)}}{l(\log x)^{2\alpha}}\right)
   +x^{o(1)},                                                    \tag{3}
$$

uniformly in $a,a'$. For completeness, truncate inclusion-exclusion at
the least even integer $K\ge100\log\log x$. A product of $i$ sieving
primes removes $2^i$ residue classes, each counted with rounding error
at most one. All roundings cost $O((2z+2)^{K+1})=x^{o(1)}$. For the
densities, the absolute tail beyond $K$ is bounded by
$\sum_{i>K}(3\log\log x)^i/i!=O((\log x)^{-10})$. The full product
over odd primes up to $z$ is $O((\log z)^{-2})$ by Mertens' estimate.
Omitting prime divisors of $D=2UV|U-V|\ll Y^3$ costs at most
$(1+\log\log(3D))^{O(1)}$. Indeed Mertens bounds the loss through
$\log(3D)$, and larger prime divisors of $D$ have bounded reciprocal
sum. This proves (3).

There is already a bound for every $\eta<1/3$ without any condition on
the prime factors of $a$. Summing $1/l$ over all $a,a'\le Y$ gives
$O((1+\log Y)^3)$ by writing $a=gr$, $a'=gr'$ at their greatest common
divisor and summing $1/(grr')$. Take $(1+3\eta)/2<\alpha<1$. The sum
of (3) is $o(x/\log x)$, including $Y^2x^{o(1)}$ rounding error. Since
$S_{j-1}(Y)\ge1$, subtracting this from the count of all choices proves
(2) for $E_j=A_j$, uniformly in $j$.

## Keeping the divisor count small

For $\eta<\eta_*$ there are constants $\lambda,\delta>0$ such that
$$
 1+\delta+\lambda\eta<\lambda,\qquad
                  \eta(1+\lambda\log 2)<1.                      \tag{4}
$$
Indeed the condition after taking $\lambda$ just above $1/(1-\eta)$
is $(1-\eta)^2>\eta\log2$, whose smaller equality root is $\eta_*$.
Let $\Omega(a)$ count prime factors with multiplicity, with $\Omega(1)=0$.
This time use
$$
                 E_j=\{a\in A_j:\Omega(a)\le\lambda\log_2(3a)\}.
$$
All these sets contain $1$.

We need a positive proportion of the new factors $d=(p+1)/4$ to have
$\Omega(d)\le(1+\delta)\log_2(3d)$. Here is a proof using only
Brun–Titchmarsh and Mertens' estimate in addition to the prime number
theorem. For primes $p\le T$ put $y=\log_2 T$ and $P=T^{1/y^2}$. Fix
$e$ with $0<e<\min(\delta/5,1/4)$ and put $r=\lfloor ey/2\rfloor$.
Write $w(p)$ for the number of distinct prime divisors of $p+1$ up to
$P$. Summing over their squarefree $r$-fold products gives
$$
 \sum_{p\le T}\binom{w(p)}r
   \ll \frac{T}{\log T}\frac{(y+O(1))^r}{r!}.
$$
Each modulus $m\le P^r\le\sqrt T$ contributes
$O(T/(\varphi(m)\log T))$ by Brun–Titchmarsh, and
$\sum_{q\le P,\ q\text{ prime}}1/(q-1)\le y+O(1)$. On the event
$w(p)>(1+e)y$ the binomial coefficient is at least
$((1+e)y-r)^r/r!$. Division shows that only $o(T/\log T)$ primes
have this many small distinct divisors. [Montgomery and Vaughan, Theorem 2](https://doi.org/10.1112/S0025579300004708)

The number of distinct divisors that are primes between $P$ and
$\sqrt T$ has mean $O(\log y)$ over primes $p\le T$, by
Brun–Titchmarsh and the difference of the two Mertens sums. At most two
prime divisors larger than $\sqrt T$ can divide $p+1\le T+1$.
Repeated prime divisors contribute mean $O(1)$. To see this, count all
proper prime powers $q^k\mid p+1$, $k\ge2$. Up to $\sqrt T$, sum
the Brun–Titchmarsh bounds using $\sum_{q,k\ge2}1/\varphi(q^k)<\infty$
with $q$ prime. Above $\sqrt T$, the trivial bound $T/q^k+1$ per
prime power costs $O(T^{3/4}\log T+\sqrt T\log T)$ in total, since
there are $O(\sqrt u\log(2u))$ proper prime powers up to $u$.
Markov's inequality now gives $\Omega(p+1)\le(1+3e)y$ for all but
$o(T/\log T)$ primes. In any fixed-ratio interval at scale $T$ the
good primes in class $3\bmod8$ retain their prime-number-theorem main
term. There $\log_2(3d)=y+o(1)$, so they meet the required bound on
$\Omega(d)$.

Return to $a\le Y$ in the proof of (2) and take only these good $d$.
They still supply $\gg_c x/(a\log x)$ choices uniformly in $a$.
For $a\in E_{j-1}$ we have $\log_2(3a)\le\eta\log_2 x+o(1)$, and
for $x<ad\le cx$ we have $\log_2(3d)\le\log_2 x+o(1)$. Thus
$\Omega(ad)=\Omega(a)+\Omega(d)\le\lambda\log_2(3ad)$ for all
large $x$, by the strict first inequality in (4). Each counted product
belongs to $E_j$.

Write $E=E_{j-1}\cap[1,Y]$ and let $\tau(a)$ count the positive
divisors of $a$. Since $\gcd(a,a')=\sum_{h\mid a,\ h\mid a'}\varphi(h)$,
$$
 \sum_{a'\le Y}\frac{\gcd(a,a')}{a'}\ll \tau(a)\log(2Y).
$$
For $a\in E$, $\tau(a)\le2^{\Omega(a)}\le(\log(3Y))^{\lambda\log2}$.
Consequently the sum of $1/\operatorname{lcm}(a,a')$ over $E\times E$
is $O(S_{j-1}(Y)(\log(3Y))^{1+\lambda\log2})$. Take
$(1+\eta(1+\lambda\log2))/2<\alpha<1$, which is possible by (4).
Now (3), summed over the pairs, is $o(S_{j-1}(Y)x/\log x)$ uniformly in
$j$. Subtracting these overlaps proves (2) in the full range of $\eta$.

## Iterating with constants independent of the number of factors

Put $f_j(y)=S_j(\exp(\exp y))$. For large $U$, each $m\le U$ has total
weight at most $(c-1)/m$ in the integral of $D_j(x)\,dx/x^2$ over
$x_0\le x\le U/c$. Indeed its contributing $x$ lie between $m/c$ and
$m$. Substituting (2) and changing variables to $u=\log_2 x$ therefore
gives constants $d_1>0,B_0,H>0$ such that
$$
             f_j(y)\ge d_1\int_{B_0}^{y-H} f_{j-1}(\eta u)\,du .
$$
This holds when $y\ge B_0+H$. The constant $H$ accounts for the upper
cutoff $U/c$. With $T_0\ge B_0$ and $T_j=H+T_{j-1}/\eta$, induction
by integrating a power gives
$$
 f_j(y)\ge \frac{d_1^j\eta^{j(j-1)/2}}{j!}(y-T_j)_+^j
                  \qquad(j\ge1),\qquad T_j=O(\eta^{-j}).         \tag{5}
$$
The base uses $f_0=1$. At the next step the integrand can be restricted
to $u\ge T_{j-1}/\eta\ge B_0$, which gives exactly the displayed
recurrence for $T_j$.

Let $L=\log_3 X$, $Z=X/2^v$ and
$$
 J=1+\lfloor11(v-2)/7\rfloor,\qquad
 k=\min\!\left\{J,\left\lfloor\frac{L-2\log L}{h}\right\rfloor\right\}.
$$
For large $X$ we have $k=sL+o(L)$, $v=O(L)$ and $\log_2 Z=\log_2 X+o(1)$.
Use (2) at $Z$ with $j=k$, then (5) at $y=\eta\log_2 Z$ with $j=k-1$.
The cutoff satisfies $T_{k-1}/y=O(L^{-2})$ because $\eta^{-k}\le e^L/L^2$.
Writing $m=k-1$, the logarithm of the right side of (5) is at least
$$
 mL-\frac h2m(m-1)-O(m\log(m+1))
      =\left(s-\frac h2s^2+o(1)\right)L^2 .
$$
Also $Z/\log Z=(X/\log X)\exp(-O(L))$. This proves the desired count
of odd products in $(Z,cZ]$.

The completed-matrix product tree of cost exactly $v-2$ has $J$ leaves.
Assign the $k$ Paley factors to $k$ leaves and put the normalized input
$1$ on every remaining leaf using $H(4)$. For each distinct odd product
$u$ the resulting order $2^v u$ lies in $(X,cX]$ and has exact valuation
$v$. The map $u\mapsto2^v u$ is injective. This proves (1).
[Exact cost and padding in a fixed layer](fixed_dyadic_coverage.md)

Ford's value-distribution theorem gives the larger leading constant
$0.817814\ldots$ for all products of shifted primes in the manuscript's
unstratified application. Its local count sums over valuations. The
function on prime inputs in Ford's Theorem 14 must have $f(p)-p$ in a
fixed finite set. Restricting to primes $3\bmod8$ and replacing each
$p+1$ by $(p+1)/4$ falls outside that direct application. Formula (1)
places its entire lower bound in the valuation specified in advance by
$b$ and $X$. [Ford, Theorems 1, 4 and 14](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf) ·
[The manuscript's application](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex)
