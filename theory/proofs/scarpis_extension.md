# A classical strict extension of the stated construction grammar

The Scarpis construction, extended to prime powers by Dragomir Ž. Đoković,
gives real sign Hadamard matrices of order `q(q+1)` for every prime power
`q = 3 mod 4`. These orders are classical known existence results. This
note proves that infinitely many fall outside the explicit source and
product grammar of the twenty-page theory manuscript. It makes no claim
of a previously unknown Hadamard order or of an improvement to the general
density bound.

The primary reference is Đoković, *Generalization of Scarpis's theorem on
Hadamard matrices*, [arXiv:1601.00635](https://arxiv.org/abs/1601.00635),
Theorem 1, Corollary 1 and Section 2; published in *Linear and Multilinear
Algebra* 65 (2017), issue 10,
[DOI:10.1080/03081087.2016.1265062](https://doi.org/10.1080/03081087.2016.1265062).
The prime case is Scarpis's 1898 construction. The prime-power extension
is due to Đoković, not de Launey.

## Source, literal signs and Gram identity

Let `q = 3 mod 4` be a prime power and let `A` be a normalized real
Hadamard matrix of order `q+1`. Paley supplies such an `A`. Label the rows
and columns of its core `C` by the finite field `F_q`. Write `c_x` for
row `x`. Normalization and the Hadamard identity give

```
sum_y C[x,y] = -1,
c_x dot c_z = q if x=z, and -1 otherwise.
```

All arithmetic inside field labels below is in `F_q`, not integer
arithmetic modulo a composite prime power. The endpoint has rows and
columns indexed by `({infinity} union F_q) x F_q`. For `k,y,r,i in F_q`,
define the actual entries

```
B[infinity,k; infinity,y] = 1,
B[infinity,k; i,y]        = C[k,i],
B[r,k; infinity,y]       = C[r,y],
B[r,k; i,y]              = C[i*r+k,y].
```

Every entry is a sign, and every row has `q(q+1)` entries. The complete
row Gram follows from four cases:

1. Distinct rows `(infinity,k)` and `(infinity,l)` have inner product
   `q(1+c_k dot c_l)=0`.
2. Distinct rows `(r,k)` and `(r,l)` with the same finite `r` have inner
   product `q+q(-1)=0`: their first blocks agree, and each other block
   uses two distinct core rows.
3. Rows `(infinity,k)` and `(r,l)` have inner product
   `-1-sum_i C[k,i]=0`, by the core row sums.
4. If `r != s`, rows `(r,k)` and `(s,l)` have first-block inner product
   `-1`. Among their other `q` blocks, exactly one satisfies
   `i*r+k=i*s+l`, since `r-s` is invertible in the field. These blocks
   contribute `q+(q-1)(-1)=1`, cancelling the first block.

Thus `B B^T=q(q+1)I` over the ordinary integers. This proves the full
matrix theorem for all the stated prime powers, independently of any
finite replay size.

## Symmetric matrices at the same orders

Take the Paley core, so that $C[x,y]=f(y-x)$, where
$f(u)=\chi(u)-\mathbf 1_{u=0}$ and $\chi$ is the quadratic character of
the field, extended by $\chi(0)=0$. Negate both finite column coordinates
in the Scarpis matrix, fixing the symbol $\infty$. Written in the new
column order, the matrix $S$ has entries

$$
\begin{aligned}
S_{\infty k,\infty y}&=1, &
S_{\infty k,iy}&=f(-i-k),\\
S_{rk,\infty y}&=f(-r-y), &
S_{rk,iy}&=f(ir-k-y).
\end{aligned}
$$

The finite block is symmetric because field multiplication and addition
commute. The two border formulas are transposes of each other. A column
permutation preserves the row Gram, so $S^2=q(q+1)I$. This identifies a
symmetric representative of the particular Paley-input Scarpis matrix.

The longer classical family also admits symmetric representatives. For
every prime power $q\equiv3\pmod4$ and integer $r\ge0$ there is a
symmetric Hadamard matrix of order $(q+1)q^r$. The ordinary family is
given by Spence's Theorem 6. Symmetric existence already follows by
taking $t=1$ and $X=Y=[1]$ in Kline's Theorem 1. Here is a signed
column permutation that works directly on Spence's Paley matrices.
[Spence (1977), Theorem 6](https://doi.org/10.1017/S1446788700020255) ·
[Kline (2026), Theorem 1](https://doi.org/10.5281/zenodo.24383049)

Let $Q_{xy}=\chi(y-x)$, let $P$ send $x\mapsto-x$, and put

$$
C_0=\begin{pmatrix}0&\mathbf1^{\mathsf T}\\-\mathbf1&Q\end{pmatrix},
\qquad D=\operatorname{diag}(-1,P).
$$

The identity $\chi(-u)=-\chi(u)$ gives $PQP=Q^{\mathsf T}$ and
$DC_0D=C_0^{\mathsf T}$. Both involutions preserve the identity, and
$PJP=J$ for the all-ones matrix $J$ of order $q$. Spence starts with
$U_1=I\otimes J+C_0\otimes Q$, $V_1=C_0\otimes I$. Each later step
forms sums of tensors by adjoining one of $I,J,Q$ to the previous terms.
Thus conjugation by $M_r=D\otimes P^{\otimes r}$ transposes every tensor
in $H_r=U_r+V_r$. At $r=0$ take $H_0=I+C_0$. Since $M_r$ is a
symmetric signed permutation, $H_rM_r=M_r H_r^{\mathsf T}$ is symmetric
and its Gram is $(q+1)q^r I$.

## Infinitely many orders outside the paper's specified grammar

Here the comparison grammar starts from the manuscript's plain family

```
F_1 = { 2(Q+1)Q^r : Q a prime power, Q=1 mod4, r>=0 },
```

its two fixed-631 families `F_631`, `G_631`, all Paley orders, and any
additional finite list of completed seed orders. Its operations are the
stated two-, four- and twelve-input completed-matrix products, Kronecker
products and doubling. The fixed-design structured products explicitly
stated in the manuscript are already contained in that order grammar.
This comparison is not against every possible input to a conditional
substitution theorem or against all known Hadamard constructions.

Take any prime

```
p = 67 mod 25240,        n = p(p+1).
```

The modulus is `8*5*631`, and the residue is coprime to it. Dirichlet's
theorem therefore gives infinitely many such primes. Their residues are
`p=3 mod8`, `p=2 mod5`, and `p=67 mod631`.

First, `v_2(n)=2`. Every completed-matrix product with at least two
nontrivial admissible seed leaves has strictly positive additional
two-adic cost, so has two-adic valuation at least three. Doubling also
raises that valuation. Thus, at these orders, membership in the grammar
requires membership in its original seed set.

The following arguments exclude its infinite named seed families:

- Neither fixed-631 family applies, because `631` divides neither `p`
  nor `p+1`.
- Paley I would require `n-1=p^2+p-1` to be a prime power. This integer
  is divisible by `5`, since `p=2 mod5`, but is `3 mod8`, since
  `p=3 mod8`. A power of `5` is `1` or `5 mod8`, so this is impossible.
- Paley II would require
  `n/2-1=(p+2)(p-1)/2` to be a prime power. Both factors exceed one,
  and their gcd divides three. A prime-power product would therefore
  require both factors to be powers of three. Writing them as `3^a`
  and `3^b`, their difference relation is `3^b-2*3^a=3`. It forces
  `a=1`, `b=2`, hence `p=7`, which is outside the progression.
- Stage zero of `F_1` requires the same excluded parameter `n/2-1`.
  For a positive stage, suppose
  `(Q+1)Q^r=p(p+1)/2` with `r>=1` and `Q=1 mod4` a prime power.
  If the underlying prime of `Q` is `p`, then its exponent must be
  even because `p=3 mod4`, giving `Q>=p^2>p(p+1)/2`. Otherwise
  `Q^r` divides `(p+1)/2`, whereas `p` must divide `Q+1`. This is
  impossible since `Q+1 <= (p+3)/2 < p` for `p>3`.

An arbitrary additional finite seed list can cover only finitely many
of these distinct `n`. One may also include any fixed finite collection
of geometric seed families `u*v^r`, with fixed positive integer `u,v`:
if `p(p+1)=u*v^r`, then the prime `p` divides `u*v`. There are only
finitely many such primes. Therefore infinitely many of the displayed
Scarpis orders remain outside this expanded comparison grammar.

The conclusion also persists if the two stated prime-power families are
instantiated at any fixed finite list of additional verified T-matrix or
orthogonal-design parameters `t`. Preserve `p=67 mod25240` and impose
`p=1 mod ell` for each new odd prime `ell` other than `5,631` dividing
one of those parameters. The Chinese remainder theorem gives a reduced
subprogression: the added prime moduli are distinct and coprime to
`25240`, and each prescribed residue is nonzero. The existing residues
already keep both `p` and `p+1` nonzero modulo `5,631`; the added
residues do the same modulo every other relevant odd prime. Thus an odd
parameter `t>1` cannot divide `p(p+1)`, excluding the corresponding
families. An even parameter produces orders with two-adic valuation at
least three, while `t=1` is already covered by the plain-family and
Paley exclusions. The same positive-cost product argument still
applies. This robustness statement concerns finitely many verified
parameters used in the stated families and grammar. It does not assert
separation from every possible conditional input to the paper's general
substitution theorem or from an unspecified infinite supply of designs.

### Additional orders in every sufficiently large fixed-ratio interval

For the original fixed-631 grammar, let `S` consist of the orders
`p(p+1)` with `p=67 mod25240` prime, after removing any members already
in an additional finite seed list or finite collection of fixed-base
geometric seed families. Those removals are finite by the argument
above. For each fixed real `lambda>1`,

```
#(S intersect [N,lambda*N])
    ~ ((sqrt(lambda)-1)/5040) * sqrt(N)/log(N).
```

Indeed, set `rho(x)=(-1+sqrt(1+4*x))/2`. The strictly increasing map
`p -> p(p+1)` identifies this count, up to a bounded endpoint error and
the finite removals, with

```
pi(rho(lambda*N);25240,67) - pi(rho(N);25240,67).
```

Apply the prime number theorem in a fixed reduced arithmetic progression,
as in [Kedlaya, *Analytic Number Theory*, Theorem 5.10](https://kskedlaya.org/ant/chapter-5.html),
the reference already used in the manuscript. Since
`rho(N)=sqrt(N)-1/2+O(N^(-1/2))`, the resulting main term is

```
2*(sqrt(lambda)-1)/phi(25240) * sqrt(N)/log(N).
```

Here `phi(25240)=phi(8)*phi(5)*phi(631)=4*4*630=10080`, giving the
displayed constant. Both prime-counting errors are
`o(sqrt(N)/log(N))`, so their subtraction is valid at fixed
`lambda>1`. In particular there are additional orders in every
sufficiently large interval of this fixed ratio. If the preceding CRT
refinement is used for extra design parameters, its fixed modulus
changes this constant; the explicit `1/5040` formula is asserted only
for the original progression. This is a count of additional classical
construction outputs relative to the specified grammar, not a new
general Hadamard density record.

The progression begins with `p=67`, giving the known order `4556`.
There, `4555=5*911` and `2277=3^2*11*23` are its two excluded Paley
parameters. The separate known example `p=43` gives order `1892`, with
`1891=31*61` and `945=3^3*5*7`; the same positive-stage argument excludes
`F_1`, and neither `631` nor a positive product cost applies.

This is an infinite extension of the stated grammar, not an all-large
existence theorem. Its orders were already supplied by the classical
Scarpis construction.

## Exact orders beyond the Scarpis family

Enlarge the manuscript's comparison grammar above by adjoining every
Scarpis order $x(x+1)$ with $x$ a prime power congruent to three modulo
four. Even this larger grammar misses infinitely many symmetric orders
with exactly two factors of two.

Take a prime $p\equiv283\pmod{106008}$ and any positive integer
$r\equiv2\pmod6$. Here $106008=8\cdot7\cdot3\cdot631$, and 283 is
coprime to the modulus. The order $n=p^r(p+1)$ has the symmetric
construction above. Since $p\equiv3\pmod8$, its two-adic valuation is
two. This rules out doubling and every positive-cost completed-matrix
product in the stated grammar. It remains to check the seeds.

* We have $p\equiv3\pmod7$ and $3^6\equiv1\pmod7$, so $n\equiv1\pmod7$.
  Hence $4n+1\equiv5\pmod7$ is a quadratic nonresidue, whereas
  $4x(x+1)+1=(2x+1)^2$. This excludes every Scarpis seed. It also
  follows that $7\mid n-1$, while $n-1\equiv3\pmod8$. A power of seven
  is congruent to one or seven modulo eight, which excludes Paley I.
* Factor $n/2-1$ as
  $((p-1)/2)(p^r+2\sum_{j=0}^{r-1}p^j)$. The first factor is divisible
  by three because $p\equiv1\pmod3$. The second factor exceeds one and
  is $1+2r\equiv2\pmod3$. This excludes Paley II and stage zero of $F_1$.
* For a positive stage $2(Q+1)Q^d=n$ with $Q$ a prime power congruent
  to one modulo four, first suppose $Q$ is a power of $p$. Taking
  $p$-adic valuations gives $Q^d=p^r$, so $2(Q+1)=p+1$, although
  $Q\ge p$. Otherwise $Q^d\mid(p+1)/2$ and $p^r\mid Q+1$, which
  contradicts $Q+1\le(p+3)/2<p^r$.
* The residue of $p$ modulo 631 is 283, so $631\nmid n$. This excludes
  the fixed-631 families. Additional finite seeds and finitely many
  families $u v^j$ with fixed $u,v$ exclude only finitely many prime
  parameters, since membership in one such family implies $p\mid uv$.

For example, $p=283$ and $r=2$ give the symmetric order $22\,745\,276$.
For fixed $r=2$ the map $p\mapsto p^2(p+1)$ is strictly increasing,
with inverse $x^{1/3}+O(1)$ at $x$. The prime number theorem in the
fixed progression therefore counts

$$
\left(\frac{3(c^{1/3}-1)}{\varphi(106008)}+o(1)\right)
\frac{N^{1/3}}{\log N}
$$

of these additional orders in $[N,cN]$ for each fixed $c>1$. The
comparison concerns the formulas retained in this repository. The
orders themselves belong to the previously published existence families.

## A tower whose multiplier has distinct prime divisors

Spence's Theorem 6 takes a skew conference matrix of order $s+1$.
It only needs $s\equiv3\pmod4$. A skew Hadamard matrix $K$ of that
order supplies the conference matrix $C=K-I$, since $C^{\mathsf T}=-C$
and $CC^{\mathsf T}=sI$. Simultaneous row and column sign changes put
its first row in the form used by Spence. Theorem D of the November
2026 public report on skew and symmetric Hadamard matrices gives a
skew $K$ of order $3(p+1)$ for every prime power $p\equiv3\pmod4$.
Substitution gives ordinary real Hadamard matrices of all orders

$$
3(p+1)(3p+2)^r,\qquad r=0,1,2,\ldots .
$$

This argument uses the skew property at the input. It proves ordinary
Hadamard existence at the output. Theorem D is publicly stated in a
research report, and Spence's recurrence is published.
[Theorem D, with the explicit block construction](https://github.com/vatskishan03/Hadamard/blob/d885022144ba6bf4efa8315e14871a3736947527/skew/PALEY_SKEW.md) ·
[Spence, Theorem 6](https://doi.org/10.1017/S1446788700020255)

We can count orders supplied by this step even after adjoining the
source orders $3(P+1)$ and both prime-power towers to the manuscript's
comparison grammar. Take primes $p$ in the reduced progression specified
by

$$
p\equiv(3,1,4,10,1,1)\pmod{(8,5,7,13,29,631)}
$$

coordinate by coordinate. Write $M=8\cdot5\cdot7\cdot13\cdot29\cdot631$,
$s=3p+2$ and $n=s(s+1)$. Then $35\mid s$, and $v_2(n)=2$, so neither
a completed-matrix product nor a doubling can first supply $n$. The
following checks exclude the source orders and the first tower stages.

* $p\equiv1\pmod{29}$ gives $n\equiv30\equiv1\pmod{29}$. Thus
  $29\mid n-1$, while $n-1\equiv3\pmod8$ rules out a power of 29.
  Also $2n+1\equiv3\pmod{29}$ and $3^{14}\equiv-1\pmod{29}$.
  This excludes $n=2t(t+1)$, which would make $2n+1$ a square.
* $n/2-1=((s-1)/2)(s+2)$ has two coprime factors greater than one.
  A common divisor would divide three, whereas $s+2=3p+4$ is one
  modulo three. This excludes Paley II and stage zero of $F_1$.
* $13\mid n/3-1$ by the residue of $p$ modulo 13, and $n/3-1$ is
  three modulo eight. This excludes all $3(P+1)$ with $P$ a prime
  power. The residue of $n$ modulo 631 is 30, excluding the fixed
  designs. Finally $n=t(t+1)$ uniquely determines $t=s$, and $s$ has
  the two distinct prime factors 5 and 7.

For the remaining tower stages it suffices to count all positive integers
$t\ge2$, even those outside the allowed prime powers. Up to $x$, at most
$O(x^{1/3}\log x)$ values have either form $t^j(t+1)$ or $2t^j(t+1)$
with $j\ge2$, since $t\le x^{1/3}$ and $j\le\log_2 x$. Finitely many
fixed-base geometric families and finite seed lists contribute
$O(\log x)$ more. The map $p\mapsto(3p+2)(3p+3)$ is strictly increasing,
with inverse $\sqrt{x}/3+O(1)$. Hence the number of its progression
outputs in $[N,cN]$ outside the enlarged grammar is

$$
\left(\frac{2(\sqrt c-1)}{3\varphi(M)}+o(1)\right)
\frac{\sqrt N}{\log N}\quad(c>1\text{ fixed}).
$$

The estimate counts the stated progression after removing possible
overlap. It measures the contribution of admitting skew conference
inputs with a composite multiplier to this particular set of formulas.

The same order of growth survives any **fixed finite list of extra
multipliers**. More precisely, let $\mathcal A$ be a finite set of
positive integers and allow as seeds all admissible Hadamard orders
of the form $aQ^j(Q+1)$ with
$a\in\mathcal A$, $j\ge0$ and $Q$ any prime power. There are still
$\gg_{\mathcal A,c}\sqrt N/\log N$ orders of the displayed composite
construction in $[N,cN]$ outside the enlarged grammar. The implied
constant depends on the list through the following subprogression.

Write $F(X)=(3X+2)(3X+3)$. For each $a$, choose two fresh primes
$\ell\nmid aM$ for which $F(X)-a$ has a nonzero root modulo $\ell$.
Such primes are available in unlimited supply. In fact, for any
nonconstant integral polynomial $g$ with $g(0)\ne0$ and any finite
set of primes, let $L$ be their product, including the prime divisors
of $g(0)$. The integer $g(kLg(0))/g(0)$ is one modulo each prime in
the set and has absolute value greater than one for large $k$. A new
prime divisor gives a root of $g$, which is nonzero modulo that prime
since the prime does not divide $g(0)$. Apply this with $g=F-a$ unless
$a=6$, when $F(X)-6=X(9X+15)$ and we take $g(X)=9X+15$.
Choose $p$ in the two root classes. Then $F(p)=a(Q+1)$ is impossible,
since both fresh primes would divide $Q$.

For $a=1$ the condition $35\mid s$ still excludes $F(p)=Q(Q+1)$.
For each $a>1$, this first-stage equation $F(p)=aQ(Q+1)$ would make
$a(4F(p)+a)$ a square. Choose a further fresh prime
$\ell>7$ not dividing $6a(a-1)$. The polynomial
$a((6X+5)^2+a-1)$ takes a quadratic nonresidue value at some
nonzero $X\bmod\ell$. To see this, sum its quadratic character over the
field. The sum is $-\chi(a)$, since the number of solutions of
$u^2-v^2=a-1$ is $\ell-1$, one for each nonzero choice of $u-v$.
There are at most two zeros, so at least $(\ell-3)/2$ inputs give
nonresidues. Prescribe one of the nonzero inputs for $p$.

The Chinese remainder theorem combines these choices with the original
progression. All residue classes are coprime to their moduli. The prime
number theorem on the resulting fixed progression gives the asserted
lower bound after subtracting $O_{\mathcal A}(N^{1/3}\log N)$ for the
stages $j\ge2$. The positive cost of every nontrivial product still
applies to the admissible Hadamard seeds, since the target has two-adic
valuation two.

## Executable scope and replay

The [executor](../code/scarpis_extension.py) uses prime fields only, with
`q<=251`. It forms the literal Paley core
`C[x,y]=chi(y-x)-delta[x,y]`, checks its full integer Gram and row sums,
and stores the checked core with exact implicit endpoint entry and row
access. The endpoint orders and Gram scales agree because all output
entries are signs and the four-case proof has the displayed scale.

Dense int64 endpoints are limited to order `512`; the replay checks all
Gram entries at orders `12,56,132,380`. By default the order-1892 and
order-4556 examples remain implicit. Selected full rows receive integer inner
product controls, which are distinguished from the all-row algebraic
proof. The code rejects composite prime powers: the proof covers them,
but this executable does not implement their finite-field arithmetic.

The optional `packed_certificate()` API materializes every sign in a
packed bit matrix and checks both complete integer Grams, with hard caps
of order `5000` and `25,000,000` distinct unordered pair checks in total
across the row and column Grams. Bit one means a positive sign, bit zero
a negative sign, and `numpy.packbits(..., bitorder='little')` sets the
unused high bits to zero. The certificate stores every packed row as
hexadecimal bytes, the packed row and column hashes, and the hash of the
decoded sign matrix in row-major int8 order. The transpose uses a
temporary uint8 bit array followed by repacking; it never allocates an
order-squared int64 endpoint. For distinct rows, and separately for
columns, `dot(u,v)=n-2*popcount(u XOR v)` checks every unordered pair.
The actual sign alphabet certifies the diagonal norms, and Gram symmetry
certifies the reverse ordered pairs. Packed materialization and these
full pair checks are explicitly distinguished from dense int64 replay
and from the default selected-row controls.

From the repository root:

```sh
python -m pytest -q theory/tests/test_scarpis_extension.py
python -m theory.code.scarpis_extension --output /tmp/scarpis-extension.json
# Optional full packed matrices and both full Grams for H1892 and H4556:
python -m theory.code.scarpis_extension --packed-certificates \
  --output /tmp/scarpis-packed-certificates.json
```

Tests compare small endpoints with a separate permutation-block assembly,
check full integer Grams, replay a supplied Sylvester core, independently
enumerate the relevant finite plain-source parameters, and verify input,
index and allocation-budget rejections. They check the symmetric Scarpis
formula at orders 12, 56 and 132, and the transpose involution through
four Spence stages at $q=3$ and two at $q=7$. A separate skew
Goethals–Seidel matrix of order 36 supplies a composite multiplier of
35, and every pair of rows of the resulting order-1260 matrix is checked.
An arithmetic control excludes all prime-power tower stages at the
single composite-multiplier order $31\,441\,430\,376\,126\,540$.
The replay JSON is a finite
executable record; the infinite separation is the mathematical argument
above. No additional Lean proof is claimed.
