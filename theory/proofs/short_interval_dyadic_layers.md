# Hadamard orders at a fixed valuation in short arithmetic progressions

Fix $v\ge2$ and $\varepsilon>0$. Let $Q\ge2$ be a power of two and
$r$ any odd residue modulo $Q$. Uniformly for $h\le x$ and
$h/Q\ge x^{17/30+\varepsilon}$, the number of **distinct odd** $u$ in
$(x,x+h]$ with $u\equiv r\pmod Q$ for which we construct a real
Hadamard matrix of order $2^v u$ is at least
$$
 c_{v,\varepsilon}\frac{h}{Q\log x}
       (\log\log x)^{\lfloor 11(v-2)/7\rfloor} .                 \tag{1}
$$
Thus at valuation three every such progression contains at least
$c_\varepsilon h\log\log x/(Q\log x)$ distinct odd indices. This
count has the correct order of magnitude for products of two of the
Paley indices used below. The estimate counts matrices by their orders,
once per order. It leaves open the existence question at a prescribed
odd index.

Write $A=\{(p+1)/4:p\equiv3\pmod8\text{ prime}\}$ and let $A_j$
denote the set of $j$-fold products of elements of $A$, with $A_0=\{1\}$.
Fixing $v$ allows $J=1+\lfloor 11(v-2)/7\rfloor$ leaves in a tree of
classical two-, four- and twelve-input Hadamard products. Since $1\in A$,
any $u\in A_j$ for $j\le J$ gives the order $2^v u$, with unused leaves
filled by $1$. [Exact product costs and padding](fixed_dyadic_coverage.md#how-many-inputs-fit-at-valuation-v)

## Adding a Paley factor inside the progression

Write $0<\eta<\eta_*$, where $\eta_*=0.444764\ldots$ is the
smaller root of $(1-\eta)^2=\eta\log 2$, and put
$Y=\exp((\log x)^\eta)$. Use the previously constructed sets
$$
 E_i=\{a\in A_i:\Omega(a)\le\lambda\log\log(3a)\},\qquad
 S_i(Y)=\sum_{\substack{a\in E_i\\a\le Y}}1/a .
$$
Here $\Omega$ counts prime factors with multiplicity. We take the
fixed $\lambda$ from the [cofactor estimate](growing_dyadic_layer.md#keeping-the-divisor-count-small),
so $\eta(1+\lambda\log 2)<1$. We will prove uniformly for $j\ge1$
that
$$
 \#\{u\in A_j:x<u\le x+h,\ u\equiv r\pmod Q\}
   \gg_{\varepsilon,\eta}\frac{h}{Q\log x} S_{j-1}(Y).       \tag{2}
$$

Fix $a\in E_{j-1}$ with $a\le Y$. The choices
$u=a(p+1)/4$ count primes in the interval
$(4x/a-1,4(x+h)/a-1]$ in the one class
$p\equiv4r a^{-1}-1\pmod {4Q}$, where the inverse is taken modulo
$Q$. This class is $3\bmod8$. The ratio of the interval length to
$\varphi(4Q)$ is $2h/(aQ)$. Since $a=x^{o(1)}$ uniformly, the ratio
exceeds $(4x/a)^{17/30+\varepsilon/2}$ for all large $x$. At $h=x$,
or whenever needed to keep the interval shorter than its left endpoint,
we may count just its first half with the same exponent margin.
The prime number theorem for powers of two in short intervals gives
$\gg h/(aQ\log x)$ primes uniformly. Indeed the von Mangoldt weight
of all higher prime powers up to $8x$ is $O(\sqrt{x}\log^2 x)$,
which is negligible even at the smallest allowed $h/(aQ)$.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

For distinct cofactors $a,a'$, put $l=\operatorname{lcm}(a,a')$.
Each common output has the form $u=lt$ with $t\equiv r l^{-1}\pmod Q$
and with both $Ut-1,Vt-1$ prime, where $U=4l/a$ and $V=4l/a'$.
Write $t=t_0+Qw$ using that residue. The interval for $w$ now has
length $h/(Ql)$. Every prime $p\nmid 2UV(U-V)$ excludes two distinct
classes of $w$, because $Q$ is a power of two. Thus the elementary
[two-linear-form sieve](growing_dyadic_layer.md#one-more-shifted-prime)
gives the upper bound
$$
 O\!\left(\frac{h(1+\log\log x)^{O(1)}}
                 {Q l(\log x)^{2\alpha}}\right)+x^{o(1)}
$$
for any fixed $0<\alpha<1$. In that sieve one uses primes through
$z=\exp((\log x)^\alpha)$ and an even truncation of order
$100\log\log x+O(1)$. The two primes being counted exceed $z$.
The number of residue classes per squarefree divisor and its additive
rounding error are unchanged by the length or location of the interval.
All exceptional odd prime divisors still divide $UV(U-V)$.

For the chosen cofactors $\tau(a)\le (\log(3Y))^{\lambda\log2}$,
where $\tau$ counts divisors. Summing $1/l$ over cofactor pairs gives
$O(S_{j-1}(Y)(\log(3Y))^{1+\lambda\log2})$ by the gcd sum in the
[cofactor estimate](growing_dyadic_layer.md#keeping-the-divisor-count-small).
Take $(1+\eta(1+\lambda\log2))/2<\alpha<1$. The total overlap is
$o(hS_{j-1}(Y)/(Q\log x))$. This also absorbs $Y^2x^{o(1)}$ since
$h/Q\ge x^{17/30+\varepsilon}$ and $1\in E_{j-1}$. Subtracting
pairwise overlaps proves (2). Only the smaller cofactors had a bound
on $\Omega$, so the argument needs no normal-order estimate for primes
in these short progressions.

## Fixed and growing valuations

For fixed $j$, the [reciprocal sum bound (5)](growing_dyadic_layer.md#iterating-with-constants-independent-of-the-number-of-factors)
gives $S_{j-1}(Y)\gg_{j,\eta}(\log\log x)^{j-1}$. Taking $j=J$
in (2) proves (1).

There is a matching upper bound for this Paley product family whenever
$j$ is fixed and $h/Q\ge x^{1-1/j+\varepsilon}$. Every product in
$A_j\cap(x,x+h]$ has a largest factor at least $x^{1/j}$. The product
$a$ of the other factors is at most $2x^{1-1/j}$. For each $a$ the
Brun–Titchmarsh inequality bounds the number of choices for the
largest factor by $O_{j,\varepsilon}(h/(aQ\log x))$, since
$h/(aQ)\gg x^\varepsilon$. The reciprocal sum over possible $a$
is $O_j((\log\log x)^{j-1})$ by the prime number theorem and
multiplication of the $j-1$ one-factor sums. In particular $j=2$
needs no additional interval length beyond the hypothesis of (1).
[Montgomery and Vaughan, Theorem 2](https://doi.org/10.1112/S0025579300004708)

The same short progressions allow the valuation to grow. Take any
fixed $b>0$ and write $L=\log\log\log x$, $v=2+\lfloor bL\rfloor$,
$d=|\log\eta|$ and $s=\min\{11b/7,1/d\}$. The corresponding number of
distinct odd indices is at least
$$
 \frac{h}{Q\log x}
 \exp\!\left[\left(s-\frac d2s^2+o(1)\right)L^2\right].      \tag{3}
$$
Indeed, choose $j$ as the smaller of $J$ and
$\lfloor(L-2\log L)/d\rfloor$. The reciprocal sum proof gives
$\log S_{j-1}(Y)\ge(s-ds^2/2+o(1))L^2$ for exactly this $Y$ and
$j$. Insert this in (2) and pad the remaining input leaves. The
error term is uniform in $Q,h,r$ under the stated length condition.
For $b\ge7/(11|\log\eta_*|)$ any coefficient strictly below
$1/(2|\log\eta_*|)=0.617122\ldots$ is available in (3).
[Reciprocal sum and choice of the number of factors](growing_dyadic_layer.md#iterating-with-constants-independent-of-the-number-of-factors)

## Shorter intervals for small moduli

Fix $K,\varepsilon>0$. If $2\le Q\le(\log x)^K$ is a power of two,
then both lower bounds (1) and (3) hold in every interval of length
$x^{21/40+\varepsilon}\le h\le x$, uniformly in the odd residue $r$.
Using Theorem 3 of Runbo Li's preprint lowers $21/40$ to $13/25$.
Thus the shorter intervals are available at every fixed valuation
$v\ge2$ and also for the growing valuations in (3).

Only the count of primes for a single cofactor $a$ needs to
change. Put $y=4(x+h)/a-1$ and $z=4h/a$. Since $a\le Y=x^{o(1)}$,
we have $z\ge y^{21/40+\varepsilon/2}$ uniformly. In the prime
minorant of Alweiss and Luo, Theorem 2.3, take the scale to be
$2y$ and count in $(y-z,y]$. Part (ii) gives a main term
$\gg z/(\varphi(4Q)\log y)$ in the prescribed reduced class, and
part (iii) bounds its individual error by $O_A(z/(\log y)^A)$.
Here $4Q\le z(2y)^{-21/40+\varepsilon_0}$ for the absolute
$\varepsilon_0>0$ of that theorem. Taking $A>K+2$ gives
$\gg h/(aQ\log x)$ primes. For Li's bound, partition the prime
interval from the right into successive intervals of length
$t^{13/25}$ at right endpoint $t$. The leftover has length
$O(y^{13/25})=o(z)$, and $4Q\le(\log t)^{K+1}$ uniformly.
Adding the lower bounds from Theorem 3 again gives
$\gg h/(aQ\log x)$ primes.
[Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8) ·
[Li, Theorem 3](https://arxiv.org/pdf/2308.04458v8#page=35)

The two-form sieve and reciprocal sums used in (2) still apply.
Their additive error $Y^2x^{o(1)}$ is negligible because $h/Q$
exceeds a fixed positive power of $x$. This proves the stated
lower bounds with the same logarithmic factors.
