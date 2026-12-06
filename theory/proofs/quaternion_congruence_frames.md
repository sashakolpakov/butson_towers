# Quaternion Gram congruences with an exactly orthogonal set of rows

Let $\mathcal O$ be the Hurwitz order. Its elements have four integer
coordinates or four strict half-integer coordinates. Write $T^*$ for
the conjugate transpose, and let
$$
 S=\{(\pm1\pm i\pm j\pm k)/2\}.
$$
Both signs and quaternion conjugation preserve this set of sixteen units.
Congruences modulo $L\mathcal O$ are entrywise. All logarithms below
are natural.

**Theorem.** For every fixed $A>0$ and all sufficiently large integers
$m$, there are a power of two $L$, an $m$-by-$m$ matrix $T$ over
$S$, and a set of $r$ rows such that
$$
 TT^*\equiv T^*T\equiv m I\pmod{L\mathcal O},\qquad
 r\gg_A\sqrt{\frac{\log m}{\log\log m}},\qquad
 L\ge (\log m)^A .
$$
The Gram of those $r$ rows is **exactly** $mI_r$ over the quaternions.
Their inner products with rows outside that set satisfy the congruence.
Alternatively, there is an absolute $\delta>0$ for which one can take
$$
 L\ge m^\delta,\qquad
 r\gg\sqrt{\frac{\log\log m}{\log\log\log m}}
$$
at every sufficiently large $m$.

Twice the real matrix of left multiplication by an element of $S$ has
only sign entries. Applying this substitution to $T$ gives a real
sign matrix of order $4m$ with $4r$ mutually orthogonal rows. Both
full integer Gram matrices are congruent to $4mI$ modulo $2L$:
left multiplication respects multiplication and adjoints, and four times
a coordinate of $L\mathcal O$ is a multiple of $2L$.
Existence of a full Hadamard matrix at the prescribed order remains open.

## Enlarging one coordinate

First suppose $m$ is odd, and fix a dyadic $L\ge4$. Start with a
square $T_0$ over $S$ of order $a\equiv m\pmod{4L}$ whose two Grams
are $mI$ modulo $L\mathcal O$. Choose a diagonal entry $t$ whose
coordinate will be replaced by $v\equiv1\pmod{4L}$ coordinates.
On these positions we need a square $F$ over $S$ with every row and
column sum congruent to $t$ and with
$$
 FF^*\equiv F^*F\equiv mI_v+(1-m)J_v\pmod{L\mathcal O}.           \tag{1}
$$

Here is the replacement. Let $B$ be the zero-one matrix that copies
the chosen coordinate $v$ times and copies every other coordinate once.
In $BT_0B^{\mathsf T}$ replace the diagonal block $tJ_v$ by $F$.
Since $B^{\mathsf T}B\equiv I$, the uncorrected Gram is
$mBB^{\mathsf T}$ on either side. The correction $F-tJ_v$ has zero
line sums modulo $L\mathcal O$, so the cross terms vanish. By (1) its
two Grams are $m(I_v-J_v)$ there: the two mixed terms each subtract
$J_v$, and $tJ_v(tJ_v)^*\equiv J_v$. Thus the enlarged square has
both required congruences. Every row outside the enlarged coordinate
simply repeats its original column entry $v$ times.

## Two possible increments

Put $K=4L$. Choose primes $w,q$ with $w\equiv4m-1\pmod K$ and
$wq\equiv1\pmod K$. Both are three modulo four. We recall the
two-Paley construction to specify exactly which design and which
modulus are used here. For such a prime $p$, let $A_p(x,y)=1$
when $y-x$ is a nonzero square in $\mathbb F_p$, and zero otherwise.
The degree is $(p-1)/2$, $A_p+A_p^{\mathsf T}=J-I$, and
$A_pA_p^{\mathsf T}=((p+1)I+(p-3)J)/4$; these identities also hold
for the transpose. The intersection count follows by summing
$\chi((z-x)(z-y))$ for $x\ne y$, which gives $-1$.

Set $v=wq$, $u=(w+1)/4$, and
$$
 D_0=A_q\otimes J_w+I_q\otimes(A_w+I_w),\qquad D=J_v-D_0 .
$$
The two terms of $D_0$ have disjoint supports. Its line sums are
$(v+1)/2$. Multiplying with the preceding identities gives, on both
axes, the Gram of $D_0$:
$$
 uI_v+\frac{v-1}{4}(I_q\otimes J_w)
            +\left(\frac{w(q-3)}4+2u\right)J_v .
$$
The middle coefficient is divisible by $L$. Complementing $D_0$
subtracts $J_v$ from its Gram on both axes. The degree of $D$ is
$k=(v-1)/2\equiv0\pmod L$, and $u\equiv m\pmod L$.
Reading the diagonal now gives
$DD^{\mathsf T}\equiv D^{\mathsf T}D\equiv mI_v-mJ_v\pmod L$.
Choose $s\in S$ by changing one coordinate sign of $t$. Then
$N(s-t)=1$. The matrix $F=tJ_v+(s-t)D$ has the required line sums
since $k\equiv0$, and its two Grams satisfy (1).
[Two-Paley design calculation](dyadic_tournament_designs.md)

There are two choices of $q$ for which the positive integers
$g_i=(wq_i-1)/K$ are coprime, with $g_1,g_2\le C K^{C}$ for an
absolute $C$. Indeed Linnik's theorem supplies $w\ll K^C$.
Choose $q_1$ with $wq_1\equiv1+K\pmod{2K}$. Then $g_1$ is odd
and is coprime to $w$. Choose $q_2$ with $wq_2\equiv1\pmod K$
and $wq_2\equiv2\pmod{g_1}$. This is a reduced class by the Chinese
remainder theorem; $Kg_2\equiv1\pmod{g_1}$. Linnik bounds $q_1$
by a fixed power of $K$, then $q_2$ by a fixed power of $Kg_1$.
The estimates are uniform in the odd residue $m$.
[Linnik's theorem, introductory statement in Xylouris](https://arxiv.org/abs/0906.2749)

Write $G=g_1g_2$. Every integer $U\ge G$ is a nonnegative combination
of $g_1,g_2$: choose the coefficient of $g_2$ between zero and
$g_1-1$ to give the right residue modulo $g_1$.
We may therefore add exactly $KU$ copies of any unmarked column to
the designated rows by enlarging its coordinate and then successively
enlarging a descendant of that same coordinate. At every step the
design can be constructed for whichever diagonal unit that descendant
carries.

## Keeping selected rows exactly orthogonal

We use a true quaternion matrix at an auxiliary odd width. For a prime
$P\equiv1\pmod4$, Turyn gives symmetric circulant sign matrices
$W_0,W_1,W_2,W_3$ of size $a=(P+1)/2$ with $\sum W_i^2=4aI$.
They commute. Thus $T_0=(W_0+iW_1+jW_2+kW_3)/2$ is over $S$ and
both its Grams equal $aI$. We will choose $P\equiv2m-1\pmod{2K}$,
so that $a\equiv m\pmod K$.
[Turyn, *An infinite class of Williamson matrices*](https://doi.org/10.1016/0097-3165(72)90095-7)

Take any $r$ rows of this square. For their restricted column
$v=(v_1,\ldots,v_r)$ record the four real coordinates of
$2v_i\bar v_j$ for each $i<j$. The result is an integer vector
$f(v)$ in dimension $D=2r(r-1)$ with coordinates of absolute
value at most two, since the product is a Hurwitz unit. The sum of all
these vectors is zero. In addition to the full list of $a$ columns,
there is a shorter multiset of columns, with repetitions allowed,
whose positive length $w_0$ satisfies
$$
   w_0\le B_r=\left\lceil(D+1)(2\sqrt{D+1}+1)^{D+1}\right\rceil,
   \qquad \sum f(v)=0.                                             \tag{2}
$$
Indeed take a minimal simplex in the convex hull containing zero.
Its $l\le D+1$ vertices are affinely independent. Solve the affine
equations for the convex coefficients using an invertible
$l$-by-$l$ minor of the matrix with columns $(f(v),1)$. Cramer's
rule gives nonnegative coefficients of sum one with a common positive
denominator at most $(2\sqrt{D+1}+1)^{D+1}$ by Hadamard's determinant
inequality. Clearing the denominator gives (2). Thus
$\log B_r=O(r^2\log(2r))$. Both multisets have exactly orthogonal rows
because the off-diagonal Gram is zero and every entry has norm one.

Suppose $r\ge2$ and that $a>1$ has no prime factor at most $B_r$.
Then $a>B_r$ and $\gcd(a,w_0)=1$. In the applications
$a>r16^r$ as well. First move the chosen rows to the first $r$
positions. There are at most $16^r$ different restricted column
words. Some word occurs at least $r+1$ times, so an independent column
permutation can place $r$ occurrences in the first $r$ positions.
Keep these coordinates unexpanded. Every column word, including the
one just used, still occurs at an unmarked position.

If
$$
                 \frac{m-a}{K}\ge (a+w_0)G+a w_0,                    \tag{3}
$$
subtract $(a+w_0)G$ and use the same two-generator argument for
$a,w_0$. This gives $(m-a)/K=aU+w_0 V$ with $U,V\ge G$.
For each column in the first multiset choose an unmarked representative
and add $KU$ copies by the coordinate replacement. For each column
in the multiset from (2), add $KV$ copies. Representatives can be
reused because each replacement produces columns with the same marked
entries. The marked rows now have Gram
$(a+KUa+KVw_0)I_r=mI_r$ over the quaternions. Equation (1) has kept
both full Gram congruences valid throughout.

## Choosing the parameters

For the first bound take $L$ to be the least power of two at least
$(\log m)^A$ and $X=m^{1/4}$. A prime $P\in[X,2X]$ in the
class $2m-1\pmod{2K}$ may be chosen with $(P+1)/2$ free of odd
prime factors up to $X^{1/10}$. Here are the sieve details to make
the uniformity in this moving class explicit. For odd squarefree
$d$ the two congruences on $P$, the second being $P\equiv-1
\pmod d$, give one reduced class modulo $2Kd$. Relative to the prime
main term $X_0=(\operatorname{li}(2X)-\operatorname{li}(X))/\varphi(2K)$
the sieve density is $1/\varphi(d)$. This has dimension one by
Mertens' product estimate, since the factor at an odd prime $p$ is
$1/(p-1)$. Apply the lower-bound sieve at $z=X^{1/10}$ with level
$X^{2/5}$: the ratio of the logarithms is four, above the sieve limit
(the elementary bound 3.35 suffices). It gives a positive constant
times $X_0/\log z$, up to the sum of absolute distribution errors.
Bombieri–Vinogradov bounds that sum by $O_H(X/(\log X)^H)$ for
arbitrarily large fixed $H$, because $2KX^{2/5}\le X^{9/20}$
eventually and each modulus $2Kd$ occurs once. Taking $H>A+4$
makes the error smaller than the main term. The integer $(P+1)/2$
is odd by the chosen dyadic class.
[Ford, *Sieve Methods*, Theorems 3.3 and 3.4 and the shifted-prime example](https://ford126.web.illinois.edu/sieve2023.pdf#page=35)

Take $r=\lfloor c\sqrt{\log m/\log\log m}\rfloor$ with sufficiently
small absolute $c>0$. Then $B_r<X^{1/10}$ and $a\asymp X$ exceeds
$r16^r$. In (3), $w_0\le X^{1/10}$ and $G=K^{O(1)}$ is at most a
fixed power of $\log m$. Thus (3) holds for all sufficiently large
odd $m$.

For the second bound we only need Linnik's theorem for the seed.
Take $L$ to be the least power of two at least $m^\delta$, and put
$r=\lfloor c'\sqrt{\log\log m/\log\log\log m}\rfloor$. Let $Q$ be
the product of all odd primes at most $B_r$. Choose $c'$ sufficiently
small so that $B_r\le(\log m)^{1/2}$ eventually. The elementary bound
$\log Q\le B_r\log B_r=o(\log m)$ gives $Q=m^{o(1)}$. Prescribe
$P\equiv1\pmod Q$ and $P\equiv 2m-1\pmod{2K}$. Linnik provides a
prime in the combined reduced class with $P\ll (2KQ)^{C_0}$, for an
absolute $C_0$. Here $a=(P+1)/2>1$ is coprime to $Q$; all its
prime factors exceed $B_r$. As $r$ tends to infinity,
$B_r>r16^r$, so the repeated-column step applies. We have
$a\le m^{C_0\delta+o(1)}$, $G\le m^{C_1\delta+o(1)}$ for another
absolute $C_1$, and $w_0\le B_r=m^{o(1)}$. Taking
$0<\delta<1/(2+2C_0+2C_1)$ makes the right-hand side of (3)
strictly smaller than $(m-a)/K$ for all sufficiently large odd $m$.

Finally write an arbitrary $m=su$, where $s$ is a power of two and
$u$ is odd. Tensor a quaternion witness of width $u$ with the real
Sylvester matrix of order $s$. A modulus $L_u$ becomes $sL_u$
and $r_u$ exact rows give $sr_u$ mutually orthogonal rows.
For bounded odd $u$ we may use a witness with modulus four and one
marked row: take $tJ+(s'-t)I$, where the half-units $s',t$ differ
in $h=1$ or $3$ coordinates with $h\equiv u\pmod4$. Its two
Grams equal $hI+(u-h)J$. If $s\ge\sqrt m$, even this last
construction at $u$ suffices for both asserted rates. Otherwise
$u>\sqrt m$, so the row bounds at $u$ give the bounds at $m$ up
to absolute constants. Use the odd-width result with exponent $A+1$
for the logarithmic modulus. For the power modulus,
$s u^\delta=m^\delta s^{1-\delta}\ge m^\delta$.
