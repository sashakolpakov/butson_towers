# Removing one prime denominator by orthogonal reflections

Let $Y$ be a rational square matrix with $Y^{\mathsf T}Y=nI$, where
$n$ is a positive integer. At a prime $p$, write its Smith exponents
as $a_i$, allowing negative integers. The sum
\[
                         H_p(Y)=\sum_i\max(0,-a_i)
\]
counts all powers of $p$ in its denominator factors. For a frame
with entries in $\mathbb Z[1/p]$ that are odd modulo two, reaching
$H_p=0$ makes every entry an odd integer. When its order is $n$,
each row then has $n$ odd entries of squared lengths summing to
$n$, so every entry is a sign.

## Which reflections decrease the denominator?

Suppose $p$ is odd. Put $\Lambda=\mathbb Z_p^n$ for an order-$n$
frame, $L=Y\Lambda$, and
\[
                 C=(pL\cap\Lambda+p\Lambda)/p\Lambda .
\]
The same argument works at any matrix size and positive integral Gram
scale. A nonzero word in $C$ is the reduction of $p y$ for some
$y\in L$ with $p y\in\Lambda$. Thus $C$ is the subgroup killed
by $p$ in $(L+\Lambda)/\Lambda$, identified by multiplication by
$p$. Its dimension is the number of negative Smith exponents.
It includes directions of smaller denominator even when other
directions have a higher power of $p$.

Let $v\in\mathbb Z^n$ have squared norm $pu$, with $u=1$
or $2$. Its reflection is
\[
                R_v x=x-\frac{2(v\cdot x)}{pu}v .
\]
Then $H_p(R_vY)=H_p(Y)-1$ **if and only if** the residue line
of $v$ belongs to $C$. At every other prime the Smith exponents
are unchanged. The same criterion on $Y^{\mathsf T}$ treats a
column reflection. An odd frame stays odd: an orthogonal matrix
over $\mathbb Z_{2}$ fixes the all-ones vector modulo two, because
every row's squared norm and coordinate sum agree modulo two.

To prove the assertion, $H_p(Y)$ is the length of the finite
$\mathbb Z_p$-module $(L+\Lambda)/\Lambda$. The lattices
$\Lambda$ and $\Lambda'=R_v\Lambda$ have equal covolume and
meet in
\[
       \Lambda_0=\{z\in\Lambda:z\cdot v=0\bmod p\},
       \qquad [\Lambda:\Lambda_0]=[\Lambda':\Lambda_0]=p .
\]
If the residue line belongs to $C$, take $y=v/p+z\in L$ with
$z\in\Lambda$. Since $L$ is integral, $y\cdot y\in\mathbb Z_p$,
so $u+2v\cdot z=0\bmod p$. Substitution in the reflection gives
$R_v y\in\Lambda$. Hence $y\in\Lambda'\setminus\Lambda$, and
$\Lambda'=\Lambda_0+\mathbb Z_p y$. For $l\in L\cap\Lambda$,
the pairing $l\cdot y$ is integral, giving $l\cdot v=0\bmod p$.
It follows that $\Lambda'+L=\Lambda_0+L$ has index $p$ in
$\Lambda+L$. This proves the drop by one. Conversely, both sums
contain $\Lambda_0+L$ with index either one or $p$. A drop
therefore requires $\Lambda'\subseteq\Lambda+L$. An element
of $\Lambda'\setminus\Lambda$ has fractional part a nonzero
multiple of $v/p$, forcing the residue line into $C$.

At $p=3$, a word of weight three in $C$ immediately supplies
$v$: lift its nonzero symbols to signs. Weight six works in the
same way. A vector of norm six may also have absolute entries
$2,1,1$, whose residue again has weight three. Thus weights three
and six give the complete test for these two norms.

A signed four-coordinate Walsh transform has dyadic entries and a
dyadic inverse. No sequence of them, acting on either or both axes,
changes any odd-prime Smith exponent. They can, however, change the
code $C$ before a prime reflection. We give an explicit preparation
which keeps every intermediate frame odd.

## Preparing a three-coordinate reflection

Let $v\in\mathbb Z^m$ be primitive with all coordinates odd. Write
$S=v\cdot v$ and suppose $9\mid S$. The least number of coordinates
nonzero modulo three obtainable by signed four-coordinate Walsh
reflections preserving oddness at each step is
\[
                        s_* = \max\{3,(9m-S)/8\}.
\]
An explicit sequence uses $O(m\log(2S))$ reflections and coordinate
sign changes. In particular, one can prepare a three-coordinate
reflection whenever $S\ge9m$.

On four chosen positions write $D_\sigma=I-\sigma\sigma^{\mathsf T}/2$
with $\sigma\in\{\pm1\}^4$, acting identically elsewhere. This
is an orthogonal signed Walsh matrix divided by two. It keeps odd
coordinates odd whenever $\sum \sigma_i v_i=0\bmod4$. Its inverse
is the same matrix, so an odd prime cannot enter or leave the common
divisor. Oddness itself excludes a common factor two.

Call the positions nonzero modulo three active. Their number $s$
is positive by primitivity and divisible by three by the norm
congruence. Every active coordinate contributes at least one to $S$,
and every inactive one at least nine. Hence $s\ge s_*$. As
$S\equiv m\bmod 8$, the quantity $(9m-S)/8$ is an integer. It
is a multiple of nine. While $s>s_*$, change coordinate signs so that the
active entries $x_i$ are all one modulo three. The following three
steps reduce $s$ by three.

* If both odd residue classes modulo four occur among the active
  entries, choose four for which an odd number are minus one modulo
  four. Such a choice exists: retain three other positions and exchange
  two positions with differing residues in the fourth place. Set three
  entries of $\sigma$ positive and one negative. The four signed
  entries have product one modulo four, so their sum is zero modulo
  four. Over $\mathbb F_3$, the reflection takes the four ones to
  a vector supported at the position with negative sign.
* If every active entry agrees modulo four but they are not all
  equal as integers, take $k=\min_{x_i\ne x_j} v_2(x_i-x_j)\ge2$.
  Write $x_i=c+2^k b_i$ with $c$ their common residue modulo
  $2^k$. Choose four active positions with an odd sum of the
  $b_i$; the same exchange proves this is possible. Use the signs
  $+,+,-,-$. The signed sum has exact valuation $k$ and is zero
  modulo three. Its half changes bit $k-1$ in precisely the four
  selected entries. A fifth active position is unchanged. The new
  minimum valuation is $k-1$, and all active entries remain one
  modulo three. Repetition reaches the first step.
* If the active entries are the identical integer $q$, there is
  an inactive entry $z$ with $|z|\ne3|q|$. Otherwise every
  coordinate has magnitude $|q|$ or $3|q|$, including the case
  of no inactive coordinate. Primitivity forces $|q|=1$, giving
  $S=9m-8s$, contrary to $s>s_*$. On three entries $q$ and the entry $z$,
  choose signs $+,+,+,\pm$ making $3q\pm z=0\bmod4$.
  Its half is a nonzero multiple of three. The three chosen active
  values change, another copy of $q$ survives, and $s$ is
  unchanged. The preceding steps now apply.

All coordinates have magnitude at most $\sqrt S$, so the valuations
in the second step are at most $\log_2(2\sqrt S)$. There are at
most $m/3$ reductions. If $S<9m$, this stops at $s_*=(9m-S)/8\ge9$.
Equality in the coordinate norm bound forces every active coefficient
to have magnitude one and every inactive coefficient magnitude three.
If $S\ge9m$, the process stops at $s=3$. In this case let $u$ be the sign lift of
the three active residues and zero elsewhere. Write $v=u+3z$.
From $9\mid S$ and $u\cdot u=3$ we get
$1+2u\cdot z=0\bmod3$. Therefore
\[
                  w=R_u v/3
\]
is an odd integer vector of squared norm $S/9$. It is primitive
away from three because the transformation is invertible there. If
$3\mid w$ entrywise then $v=3R_u w$ is divisible by three, also
impossible. The inequality $S\ge9m$ is necessary for this final
odd vector to have norm $S/9$.

## Applying the moves to the square frame

In the [rank-four construction](odd_denominator_frames.md#a-square-root-denominator-at-every-sufficiently-large-order),
take $n=4m$, integers $x_i$ with $\sum x_i^2=m$ and
$t=\sum x_i>0$, and a primitive odd $v$ with
$v^{\mathsf T}v=ht$, where $h=9^e$. The four blocks put into
the quaternion array are $2x_iI-P$, where $P=vv^{\mathsf T}/h$.
Because $P^2=tP$, they have total square $4mI$; they commute,
so both Grams of the full square are $nI$. Its entries are odd at
two. Its least denominator is $h$: the reduction of $vv^{\mathsf T}$
modulo three is nonzero, and the coefficient of $P$ in every block
is a sign.

Apply every positional change $D$ above as conjugation by
$I_4\otimes D$. This sends $P$ to $(Dv)(Dv)^{\mathsf T}/h$
and fixes all scalar blocks. Every Walsh step therefore gives another
odd rational frame on the same denominator grid. If $e>0$ and
$ht\ge9m$, the final conjugation by $I_4\otimes R_u$ changes
the projector exactly to
\[
                          \frac{ww^{\mathsf T}}{h/9}.
\]
Both the numerator and the new vector are primitive at three, so
the least denominator has lost two powers of three. Repeat down
to the least power $h_0$ of nine with $h_0t\ge m$. Below that
threshold an odd integer vector of squared norm $h_0t/9$ would
have fewer squared units than its $m$ coordinates. Thus this
descent reaches the best denominator for the stated scalar blocks
and vector formula. Since $t\le2\sqrt m$, the resulting bound
$h_0\ge\sqrt m/2$ still grows with the order. Reaching an ordinary
matrix at high orders requires leaving this fixed rank-four formula.

At a positive terminal level put $k=(9m-h_0t)/8$. After preparing the
vector and changing signs it consists of $k$ ones and $m-k$ threes.
The $k$ active positions account for the entries of $P$ with full
denominator: on the two mixed rectangles one factor three cancels,
and on the other diagonal block two factors cancel. In each of the
four positional channels the leading code is generated by the same
vector modulo three, since the quaternion coefficient of $P$ has
determinant 16. The other Smith exponents are nonnegative: the
fractional image of the frame is just four copies of the cyclic
group generated by $v/h_0$. Thus the whole order-three code on either
axis has minimum weight $k\ge9$ after preparation, and no positional
orientation can lower it below $k$. A further descent by a short
reflection needs a change that also acts on the scalar blocks.

[Exact checks of the reflection height and the four-coordinate moves](../tests/test_short_reflection_descent.py)

## Passing the terminal level with two orthogonal directions

For every sufficiently large odd $m$ we can choose a rank-four frame
at its positive terminal denominator $h$, and then change four more
directions to obtain least denominator $h/3$. Both frames have order
$4m$, both Grams equal $4mI$, and all entries odd modulo two. The
denominator after this change is still of order $\sqrt m$.

Write $a=(1,1,1,1)$ and $\eta=(1,1,1,-2)$. For a real quaternion
with coefficient vector $b$, let $L(b)$ be its four-by-four matrix of
left multiplication, so its Gram is $\lVert b\rVert^2I_4$. The
starting frame in the preceding section is
\[
                Y=2L(x)\otimes I-L(a)\otimes vv^{\mathsf T}/h,
       \qquad v=(\mathbf 1_k,3\mathbf 1_{m-k}).
\]
Suppose $k=(9m-ht)/8>0$, and
\[
                 c=2(x\cdot\eta)/7
         \ \text{is a positive even integer},\qquad hc\ge2k .
\]
There is a vector $z$ with $z\equiv v\bmod3$, $v\cdot z=0$ and
$z\cdot z=hc$ when $m$ is sufficiently large. To see this, use
$k/3$ copies of $-2$ and $2k/3$ copies of $1$ among the active
positions and zeros elsewhere. This has the required residue and
pairing, and squared norm $2k$. Since $k$ and $h$ are multiples
of nine, $hc-2k$ is a nonnegative multiple of 18. In four disjoint
pairs of equal coordinates, replace $(r,r)$ by $(r+3b,r-3b)$.
Choose the pairs from a single one of the three constant classes
of the starting $z$; its corresponding entries of $v$ also agree.
For large $m$ the largest class contains eight sites. Writing
$(hc-2k)/18$ as four squares supplies the $b$'s. The threshold
$2k$ is sharp: for $v_i=1$ and $z_i\equiv1\bmod3$ one has
$z_i^2+v_i z_i\ge2$; for $v_i=3$ and $3\mid z_i$ the same
expression is nonnegative. Sum and use $v\cdot z=0$.

The new frame is
\[
                     Y'=Y-\frac2h L(\eta)\otimes zz^{\mathsf T}.
\]
On the positional line of $z$ its coefficient is $2L(x-c\eta)$.
Its scale agrees with that of $2L(x)$ by the definition of $c$ and
$\lVert\eta\rVert^2=7$. On the line of $v$ and on the common
orthogonal complement the operator agrees with $Y$, proving both
Grams. The correction to $hY$ is even integral. Moreover
$\eta\equiv a\bmod3$ and $z\equiv v\bmod3$, so $hY'$ is divisible
by three. It is not divisible by nine: in the quaternion array the
first and fourth coefficient matrices of $hY'$ differ, modulo nine,
by $6zz^{\mathsf T}$ up to sign, and $z$ has a unit coordinate.
Thus the least denominator is exactly $h/3$.

It remains to choose the four integers $x$ at every sufficiently
large odd $m$. Take the least power $h$ of nine at least $4\sqrt m$.
Then $\gamma=h/\sqrt m$ lies in $[4,36)$. Set $\tau=7.5/\gamma$.
On the unit sphere choose $y$ satisfying $a\cdot y=\tau$ with
maximal $\eta\cdot y$. The projection of $\eta$ on $a^\perp$ has
length $3\sqrt3/2$, so
\[
         \eta\cdot y=\tau/4+(3\sqrt3/2)\sqrt{1-\tau^2/4}>0.85
          \qquad (7.5/36<\tau\le7.5/4).
\]
We want $\lVert x\rVert^2=m$, $\lVert x/\sqrt m-y\rVert<1/500$,
$a\cdot x\equiv m\bmod8$ and $\eta\cdot x\equiv0\bmod7$.

At two, choose an odd $t_0\in\{1,3,5,7\}$ congruent to $m$ modulo
eight. The positive integer $4m-t_0^2$ is three modulo eight and
is a sum of three odd squares. Changing the three signs so their sum
plus $t_0$ is divisible by four, then applying the order-four Walsh
matrix to these four integers and dividing by four, gives an integral
vector of norm $m$ and sum $t_0$. Use its residue modulo eight.
At seven, $\eta$ is a nonzero isotropic vector. The quotient of
$\eta^\perp$ by its radical line is a nondegenerate binary quadratic
space over $\mathbb F_7$, which represents every nonzero residue
(the split product or the norm from $\mathbb F_{49}$). For $7\mid m$
take $\eta$ itself. In either case a nonzero representative in
$\eta^\perp$ lifts to a solution of the norm equation over
$\mathbb Z_7$ by Hensel's lemma. The four-square theorem supplies local
solutions elsewhere. Combine the two chosen residues modulo 56.
Sardari's four-variable theorem for odd targets, with this fixed
modulus and cap radius, supplies the required $x$ for all sufficiently
large $m$, uniformly over the unit sphere.
[Sardari, Theorem 1.2](https://arxiv.org/pdf/1510.00462#page=2)

Now $t=a\cdot x$ satisfies $7m<ht<8m$, since the error from the
cap is at most $2\gamma m/500$. In particular $h$ is the terminal
power of nine for this $t$. The integer $k=(9m-ht)/8$ is positive,
divisible by nine and less than $m/4$. Finally $c$ meets the
divisibility condition and
\[
          \frac{hc}{m}\ \ge\ \frac{2\gamma}{7}
                      (0.85-\sqrt7/500)>0.9>2k/m .
\]
This proves the stated denominator reduction. The argument constructs
a suitable starting representation for each order; it gives no
further descent from the rank-eight output.

## Changing linearly many directions at the same denominator step

At every sufficiently large odd $m$, the preceding starting frame admits
a change of rank $4r$, where $r\ge m/2880-3$. The new frame has least
denominator $h/3$ and still has odd entries modulo two. If $h=3^E$,
its negative Smith exponents at three are $-(E-1)$ eight times and
$-(E-2)$ another $4(r-1)$ times. Here $E>2$ for large $m$.
In particular the subgroup killed by three in its denominator group has
dimension $4(r+1)$. The construction preserves orthogonality and parity
in one change. It gives no guarantee that the new residue code contains
a word of weight three or six for the next reflection.

**Pairwise independent events on a prescribed number of sites.**
For every sufficiently large $k$ divisible by nine, a set of $k$ sites
has $\lfloor k/360\rfloor$ subsets, each of size $k/3$, with each
pair meeting in $k/9$ sites. Repeated membership patterns are allowed.

First let $q$ be a prime power congruent to one modulo three. Choose
a surjective homomorphism $\chi:\mathbb F_q^\times\to\mathbb F_3$
with additive target. For $c\in\mathbb F_3$ extend it by $\chi_c(0)=c$.
Index $q$ subsets by $i\in\mathbb F_q$ on $9q$ sites $(t,c,b)$,
where $t\in\mathbb F_q$ and $c,b\in\mathbb F_3$. Include the site
in subset $i$ when $\chi_c(i-t)+b=0$. Each subset has $3q$ sites.
For two distinct indices $i,j$, the ratio $(i-t)/(j-t)$ ranges
once over $\mathbb F_q^\times\setminus\{1\}$ for $t\ne i,j$.
It lies in the kernel of $\chi$ for $(q-4)/3$ of those shifts.
These contribute $q-4$ common sites: there are three possible $c$'s
and one $b$ for each. Each of $t=i,j$ contributes one more common
site. Adjoin three sites in all subsets and six in none. The new
length is $9(q+1)$ with subset size $3(q+1)$ and pair intersections
$q+1$.

To reach exactly $k=9u$, write $u$ as a sum of $q+1$'s with every
$q\ge u/40$. If $u$ is odd, first subtract $q_0+1$ with $q_0$ the
largest power of four at most $u/10$; then $q_0>u/40$. If $u$ is
even, make no subtraction. The remaining number $U$ is even and
at least $0.89u$ for large $u$. Choose $s\in\{3,4,5\}$ with
$U\equiv 2s\bmod6$. We require $s$ primes congruent to one modulo
six summing to $U-s$. Choose $s-3$ such primes in $[U/12,U/10]$
by the prime number theorem in a fixed progression. The remaining
target $N$ is three modulo six and at least $0.79U$ for large $U$.
It is a sum of three primes each $N/3+o(N)$ and each one modulo six.
Indeed, the proof of the almost-equal three-primes theorem works in
three specified reduced residue classes $b_i$ modulo
$W=\prod_{p\le0.1\log\log(N/3)}p$ whose sum is $N$ modulo $W$.
Choose all three classes one modulo six. At each other prime of $W$
choose three nonzero residues summing to $N$ (choose the first one,
and then avoid zero and at most one further value for the second).
The Chinese remainder theorem gives the required $b_i$.
[Matomäki, Maynard and Shao, proof of Theorem 2.1, pp. 5–6](https://arxiv.org/pdf/1610.02017#page=5)

All the fields just obtained have at least $u/40$ elements. In each
block retain the same number $\lfloor u/40\rfloor$ of subsets and
concatenate their incidence vectors. Sizes and intersections add,
proving the assertion for $k$ sites.

**Integer directions of equal norm.** Take the $h,x,c,k$ above so
$m/8<k<m/4$ and $hc>0.9m$. For any $1\le r\le\lfloor k/360\rfloor$
with $r\equiv1\bmod3$, choose $r$ of the subsets. On the $k$ active
sites take $z_j=1-3\mathbf1_{S_j}$ for the $j$th subset $S_j$,
initially zero elsewhere. Each vector sums to zero and has squared
norm $2k$. Two distinct vectors have inner product
$k-3(2k/3)+9(k/9)=0$.

Give each vector ten distinct private passive sites, disjoint across
all $j$. These sites are available since $10r\le k/36<m-k$.
On them place five pairs $(3b,-3b)$. Take $b=1$ in the first pair.
For the other four pairs use any four-square representation of
\[
                            (hc-2k)/18-1 .
\]
This is a nonnegative integer for large $m$, since $h,k$ are
multiples of nine, $c$ is even and $hc-2k>0.4m$.
Now $z_j\cdot z_j=hc$, $z_i\cdot z_j=0$ for $i\ne j$,
$z_j\cdot v=0$, and $z_j\equiv v\bmod3$.

Replacing $zz^{\mathsf T}$ by $\sum_{j=1}^r z_jz_j^{\mathsf T}$
in the preceding formula for $Y'$ changes the quaternion coefficient
on each of these $r$ perpendicular lines from $2L(x)$ to
$2L(x-c\eta)$. This changes precisely $4r$ physical directions;
the correction on each has rank four since $L(\eta)$ is invertible.
Both exact Grams therefore hold. The correction to $hY$ is even, and
the fractional numerator modulo three is proportional to
$(1+2r)L(a)\otimes vv^{\mathsf T}$. This vanishes for the stated
$r$. The first and fourth quaternion coefficients differ by
$6\sum_j z_jz_j^{\mathsf T}$ modulo nine, up to sign. On an active
diagonal this difference is nonzero modulo nine since $r$ is a
unit modulo three. Thus the least denominator is exactly $h/3$.
Taking the largest permitted $r$ gives $r\ge m/2880-3$.

**How many denominator directions survive?** Put $u_j=(z_j-v)/3$.
The vectors $v,u_1,\ldots,u_r$ are independent modulo three.
At the two private positions carrying $(3,-3)$ for $z_i$, the
values of $u_i$ differ by two; the two entries of every other
$u_j$ agree, and so do those of $v$. Subtraction in a prospective
relation forces the coefficient of $u_i$ to vanish. The remaining
vector $v$ is nonzero modulo three. These columns can therefore be
extended to a basis over $\mathbb Z_3$. Working on their span and
on the four quaternion coordinates, the fractional numerator in the
new basis is, up to an overall sign, the matrix with blocks
\[
  K_{00}=L(a+2r\eta),\qquad K_{0j}=K_{j0}=6L(\eta),\qquad
       K_{ij}=18\,\delta_{ij}L(\eta)\quad(1\le i,j\le r).
\]
Multiplication on each side by an integral invertible matrix accounts
for the basis changes. The remaining blocks of this numerator vanish.
The integral part of $Y'$ has no effect on its image modulo
$\mathbb Z_3^n$.

Split the last $r$ coordinates into their constant line and its
perpendicular; this is an integral direct sum since $3\nmid r$.
On the perpendicular summand $K/9$ is invertible: its scalar form
is unimodular and $L(\eta)$ has determinant $7^2$. On the top
coordinate and the constant line, $K/3$ is integral since
$a+2r\eta\equiv0\bmod3$. Modulo three its off-diagonal blocks are
$2rL(\eta)$ and its lower diagonal block is zero, so this eight-by-eight
matrix is invertible. Dividing by $h$ gives the asserted Smith exponents.
Compared to the four exponents $-E$ at the start, the number of
denominator directions is now proportional to the order. The common
denominator continues to grow on the scale $\sqrt m$.
