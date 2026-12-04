# Symmetric Hadamard orders from Yang multipliers

Let $q$ be odd. There is a real symmetric Hadamard matrix of order $2^tq$
for every integer $t\ge T(q)$, where, uniformly as $q\to\infty$,
$$
T(q)=O\!\left(\sqrt{\frac{\log q}{\log\log q}}\right).
$$
Consequently, for every sufficiently large integer $n$ there is a symmetric
Hadamard order in $(n,n+\exp(O(\sqrt{\log n/\log\log n}))]$. The proof
works with binary aperiodic complementary quadruples. One quadruple can
absorb many multiplicative factors before it enters the additive
construction of the odd part.

## Lengths that can be multiplied repeatedly

For a binary word $A$ let $A(z)$ be its coefficient polynomial and put
$N(A)=A(z)A(z^{-1})$. Words are jointly complementary if the sum of
their norms is constant. Write $\mathcal Q$ for the lengths of four
jointly complementary binary words of equal length. These are the
nonempty base-sequence sets $BS(L,L)$.

Let $\mathcal G=\{2^a10^b:a,b\ge0\}$. Every $g\in\mathcal G$ is the
length of a binary Golay pair $(U,V)$. Repeating the pair gives a
quadruple. The normal sequence of parameter $g$ needed in Yang's first
multiplication theorem is $((U,+1),(U,-1),V,V)$, where parentheses
within a word denote concatenation. The last-coordinate cross terms
cancel, and the remaining norms sum to $2N(U)+2N(V)+2=4g+2$.
[Golay and Turyn's length construction](https://doi.org/10.1016/0097-3165(74)90056-9)

Yang's theorem sends $NS(g)\times BS(s,t)$ to $T$-sequences of length
$(2g+1)(s+t)$. A $T$-sequence has four ternary words with exactly one
occupied entry per position and constant total norm. Applying the
order-four Walsh matrix at each position produces four binary words and
multiplies their total norm by four. Setting $s=t=L$ therefore gives
$$
L\in\mathcal Q,\quad g\in\mathcal G
\quad\Longrightarrow\quad 2(2g+1)L\in\mathcal Q.
$$
The output is a quadruple of the same kind as the input, so the rule
can be used any number of times. [Yang, Theorem 1](https://doi.org/10.1090/S0002-9939-1989-0979054-5)
· [Đoković, maps (2.1) and (4.1), including the corrected formulas](https://www.m-hikari.com/imf-2011/17-20-2011/djokovicIMF17-20-2011.pdf)

## A quadruple length just below a given number

Krenn, Suppakitpaisarn and Wagner's Lemma 3, applied to bases $2,10$,
puts a member of $\mathcal G$ in
$[N\exp(-C(\log N)^{-\kappa}),N]$ for every integer $N>1$, with fixed
$C,\kappa>0$. For every large real $z$ it follows that there is a member
$g$ with
$$
z\le g\le z\exp(C'(\log z)^{-\kappa}).
$$
Indeed take $N=\lceil z\exp(2C(\log z)^{-\kappa})\rceil$.
[Krenn, Suppakitpaisarn and Wagner, Lemma 3](https://arxiv.org/pdf/1808.06330)

Fix a large real target $x$. Take
$B=\lfloor\log x/(2\log 10)\rfloor$ and
$J=\lfloor\log_2(x/10^B)\rfloor$. Then
$P=2^J10^B\le x<2P$, and both $J\log2$ and $B\log 10$ equal
$(\log x)/2+O(1)$. We approximate $x/P$ from below by factors
$1+1/(2g)$. Each factor can be realized by reserving $4g$ in $P$ and
replacing it with $2(2g+1)$.

Write $u$ for the logarithm still to be supplied, initially
$u=\log(x/P)<\log2$. If $u=0$, stop. To reach any fixed small positive
upper bound on $u$, consider $1+2^{-a}$ successively for
$a=1,2,\ldots$, taking a factor when its logarithm is at most the
remaining $u$. After step $a$ the remainder is less than
$\log(1+2^{-a})$, since $1+2^{1-a}<(1+2^{-a})^2$.
These factors use $g=2^{a-1}$, so a fixed initial segment has bounded
cost.

For small positive $u$ put $h=\log(1/u)$ and choose $g$ by the preceding
lemma with $z=1/[2(\exp(u)-1)]$. Then $w(g)=\log(1+1/(2g))\le u$.
On $t\ge z$ the absolute derivative of $\log(1+1/(2t))$ with respect
to $\log t$ is $1/(2t+1)\le1-\exp(-u)\le u$. Since $\log z=h+O(1)$,
the new remainder satisfies
$$
0\le u-w(g)\le C_1 u h^{-\kappa},\qquad \log(4g)\le h+C_2.
$$
A positive new remainder therefore increases $h$ by at least
$(\kappa/2)\log h$ once $h$ exceeds a fixed constant. To reach $h\ge A$
takes $O(A/\log A)$ choices. Before $h$ reaches $\sqrt A$ there are
$O(\sqrt A)$ steps, since each increases $h$ by at least one. Thereafter
each increases it by at least $(\kappa/4)\log A$. This also bounds the
number of choices when the remainder becomes zero before the threshold.
Every choice made while $h<A$ costs at most $A+C_2$, so
$\sum\log(4g)=O(A^2/\log A)$.

Choose $A=c\sqrt{\log x\log\log x}$ with $c>0$ small enough that the
total cost, including the bounded prefix, is at most $(\log x)/3$. Write
each $4g=2^{a+2}10^b$. The stock $P$ has enough of both bases, since
each type of factor contributes at most $(\log x)/3$ of logarithmic cost.
Thus $P/\prod(4g)\in\mathcal G$ supplies the starting quadruple. Applying
Yang multiplication at every selected $g$ gives the integer
$L=P\prod(1+1/(2g))\in\mathcal Q$. The final remainder yields
$$
0\le x-L\le x\exp\!\left(-c\sqrt{\log x\log\log x}\right).
$$

## From lengths to symmetric matrices

Repeatedly subtract the length just obtained from an integer $M$.
For a nonzero new remainder its logarithm decreases from $y=\log M$
by at least $c\sqrt{y\log y}$. The increasing function
$\int_{3}^{y}(t\log t)^{-1/2}\,dt$ decreases by at least $c$ whenever
both values of $y$ are above the fixed cutoff. This integral is
$O(\sqrt{y/\log y})$, as follows by differentiating
$\sqrt{y/\log y}$. Below the cutoff use words of length one. In this
way every sufficiently large $M$ is a sum of
$O(\sqrt{\log M/\log\log M})$ quadruple lengths.

Write $(q-1)/2=2M+e$, with $e\in\{0,1\}$. For each quadruple of length
$L$ in the sum for $M$, group its words into two pairs. These take up
two intervals of length $L$. If $e=1$, add the length-one Golay pair.
Together the intervals partition $1,\ldots,(q-1)/2$. If there are $s$
quadruples, there are $r=2s+e$ pairs. Their total aperiodic norm is
$2\sum_{i=1}^r L_i$, since cancellation holds for each whole quadruple.

For clarity, put the two words of pair $i$ on its interval and the
reflected interval in the cyclic group of order $2q$, obtaining sparse
words $U_i,V_i$. Use the channels $U_i+V_i$ and $z^q(U_i-V_i)$,
and add the singletons at $0,q$. All supports are disjoint and invariant
under reflection. The two channels contribute $2(N(U_i)+N(V_i))$ to
the total norm, which becomes the constant $2q$ after summing over
all pairs and including the two singletons. Splitting the channels
into their even and odd parts and taking the symmetric sign
coefficients in the linked construction gives a real symmetric Hadamard
matrix of order $2q16^{p+b-2}$, with $p\le 2r+2$ even parts and
$b\le 2r$ odd parts. For $r>0$ some nonsingleton channel has an odd
part, because the two channels use opposite relative signs. Thus
dyadic exponent $16r+1$ suffices. The case $q=1$ uses Walsh matrices,
which also supply all higher exponents by tensor product.
[Symmetric sign coefficients and their Gram proof](symmetric_hadamard_orders.md#the-cyclic-construction)

Choose a common sufficient exponent $t=O(\sqrt{\log n/\log\log n})$
for all odd parts through $2n$. For large $n$, the first multiple of
$2^t$ strictly above $n$ is at most $2n$ and is a symmetric Hadamard
order. Its excess over $n$ is at most $2^t$. For $4\mid n$, cropping
this source and repairing the margins gives a binary core of size
$n-1$, every margin $n/2-1$, with row-intersection energy
$E\le n^2\exp(O(\sqrt{\log n/\log\log n}))$.
[Crop and margin repair](cropped_core.md)

Mark's $O(\log q/\log\log q)$ bound uses sums of Golay pair lengths
from a finitely generated multiplicative monoid. The lower bounds for
sparse representations in that setting concern its specified lengths.
The iterated multipliers $2(2g+1)$ above give a different set of
quadruple lengths. The result supplies an extra power-of-two factor
depending on the odd part. Existence at every sufficiently large
multiple of four remains open. [Mark, Theorems 4.2 and 5.1](https://aixiv.online/pdf/2611.00465)
