# Decoding the sign corner of a nearly equal Hadamard join

Let $a<b$ be real Hadamard orders, $n=a+b$ and $d=b-a$.
Take an order-$a$ Hadamard matrix $A$. From each of two order-$b$
Hadamard matrices retain $a$ rows, called $B,C$, and denote the $d$
omitted rows by $D,E$, respectively. The two larger matrices may be
the same. We seek a sign corner $Z$ in the square
\[
              Y=\begin{pmatrix}A&B\\ C^{\mathsf T}&Z\end{pmatrix}.
\]
There is a deterministic choice of omitted rows for which an ordinary
corner, if it exists, is uniquely determined by two rounds of sign
decisions. This works at every sufficiently large admissible width for
the nearly equal orders furnished by the [two-source join](partial_row_join.md).
The test below decides completion for the three prescribed blocks.

## Recovering each row

Write $\mu_D=\max_{i\ne j}|(D^{\mathsf T}D)_{ij}|$. For a column
$x$ of $C$, the transpose $z$ of the corresponding corner row must
satisfy $Bz=-Ax$. Put
\[
      P=B^{\mathsf T}B/b,\qquad Q=D^{\mathsf T}D/b=I-P,\qquad
      p=-B^{\mathsf T}Ax/b,\qquad r=\operatorname{sgn}(p).
\]
Take $\operatorname{sgn}(0)=1$ throughout. The two projectors are
orthogonal. Any sign solution has $Pz=p$, so
\[
      \|z-p\|_2^2=b-a^2/b=nd/b .
\]
Here $\|Ax\|_2^2=a^2$ and $BB^{\mathsf T}=bI_a$. A coordinate where
$z$ and $r$ differ contributes at least one to the squared distance,
including a disagreement at $p_i=0$. Thus at most $s=\lfloor nd/b\rfloor$
coordinates disagree.

Since $Q_{ii}=d/b$, the identity $z=p+Qz$ gives
\[
       (1-d/b)z_i=p_i+\sum_{j\ne i}Q_{ij}z_j .
\]
Replacing $z_j$ on the right by $r_j$ changes the value by at most
$2s\mu_D/b$. Consequently, when $2s\mu_D<b-d$, any sign solution
must equal the explicitly computable word
\[
       \widehat z_i=\operatorname{sgn}\!\left(
                 -(B^{\mathsf T}Ax)_i+(D^{\mathsf T}D r)_i-d r_i
                                          \right).
\]
In particular the slightly stronger condition $2d+2s\mu_D<b$ also
suffices. All sign decisions use integers after clearing the positive
denominator $b$. The equation $B\widehat z=-Ax$ tests whether this
unique candidate completes the row. Apply the formula to all $b$ heads
and check the Gram of the resulting square. A failed check excludes
every sign corner for these blocks. If desired, the same decoder on
the transposed square uses $E$ to recover each candidate column.

## Choosing the omitted rows deterministically

For any Hadamard matrix of order $b$, we can choose $d$ rows with
$\mu_D=O(\sqrt{d\log b})$ in polynomial time. Let $h$ be the least
integer with $h^2\ge 8d\lceil\log_2(2b)\rceil$. For two distinct
columns, their coordinatewise products consist of $b/2$ signs of
each kind. The sum $T$ of these products on $d$ uniformly sampled
distinct rows satisfies
\[
     \Pr(|T|>h)\le 2e^{-h^2/(2d)}.
\]
Indeed $\mathbb E e^{uT}$ is the mean of the products of $d$ distinct
entries of a list containing $b/2$ copies each of $e^u,e^{-u}$.
This mean is at most the $d$th power of their arithmetic mean, since
averaging two entries at fixed sum can only increase their elementary
symmetric polynomial. Applying $\mathbb E e^{uT}\le(\cosh u)^d\le
e^{du^2/2}$ to each tail proves the inequality. The expected number
of column pairs exceeding
$h$ is strictly below one.

Choose the omitted rows one at a time, keeping the conditional
expected number of offending pairs from increasing. The calculation
is exact. If $k$ rows have been chosen, $w$ is their sum for a
particular column pair, and $m_+,m_-$ are its counts of positive and
negative products among the remaining rows, its conditional tail is
\[
     \frac{\displaystyle\sum_{j:\ |w+2j-(d-k)|>h}
                  \binom{m_+}{j}\binom{m_-}{d-k-j}}
          {\displaystyle\binom{b-k}{d-k}} ,
\]
with impossible binomial coefficients taken as zero. For each possible
next row sum these tails after including it, and take a row minimizing
the sum. The average over the choices equals the current conditional
expectation. At the end the number of offending pairs is an integer
less than one, proving the bound. The same argument chooses $E$.

For each fixed $0<\epsilon<1/10$, the [near-half decomposition](partial_row_join.md)
supplies $d=O_\epsilon(n^{17/30+\epsilon})$ with $b\asymp n$ at all
sufficiently large multiples of four. Here $s<2d$ and
$d\sqrt{d\log b}=o(b)$ because $17/30+\epsilon<2/3$.
Both decoders therefore apply after these choices of omissions.

## The remaining Gram equations

Suppose the candidate sign corner satisfies both systems of cross
equations
\[
                BZ^{\mathsf T}=-AC,\qquad CZ=-A^{\mathsf T}B .
\]
Set $U=D^{\mathsf T}/\sqrt b$, $V=E^{\mathsf T}/\sqrt b$ and
$K=C^{\mathsf T}A^{\mathsf T}B/b$. The cross equations give
$Z(I-UU^{\mathsf T})=(I-VV^{\mathsf T})Z=-K$. Hence
\[
                   Z=-K+VMU^{\mathsf T},\qquad M=V^{\mathsf T}ZU.
\]
The lower diagonal blocks of $YY^{\mathsf T}-nI$ and $Y^{\mathsf T}Y-nI$
are, respectively,
\[
        V(MM^{\mathsf T}-nI_d)V^{\mathsf T},\qquad
        U(M^{\mathsf T}M-nI_d)U^{\mathsf T}.
\]
All other blocks vanish. This follows by multiplication, using
$KK^{\mathsf T}=a(I-VV^{\mathsf T})$ and
$K^{\mathsf T}K=a(I-UU^{\mathsf T})$. Thus $MM^{\mathsf T}=nI_d$
is the final test. One can perform it with integers using
$bM=EZD^{\mathsf T}$.

The two cross equations also give a larger gap in the count of failed
pairs. Every nonzero vector $v$ in the column space of $D^{\mathsf T}$
has at least
\[
                    k_D=\left\lceil1+\frac{b-d}{\mu_D}\right\rceil
\]
nonzero entries. To see this, apply $v=Qv$ at an index where $|v_i|$
is largest. The other entries must supply $(1-d/b)|v_i|$, while each
contributes at most $\mu_D|v_i|/b$. Here $\mu_D>0$ since $b>d>0$
nonzero columns cannot all be orthogonal in dimension $d$. Define
$k_E$ in the same way.

At a failure both displayed Gram defects are nonzero. Every nonzero
row of the row defect has at least $k_E$ nonzero entries. Its diagonal
vanishes because $Y$ has sign entries. Its partners and the row itself
therefore account for at least $k_E+1$ active rows, each with at least
$k_E$ partners. The column side gives $k_D(k_D+1)$ ordered failed
pairs in the same way. For a law on sign squares obeying both cross
equations, let $p$ be the probability of failure for a uniformly
chosen distinct pair on a uniformly chosen axis. If $k$ is a common
lower bound for $k_D,k_E$ throughout the law, then
\[
             \Pr(YY^{\mathsf T}=nI)\ \ge\
                           1-\frac{n(n-1)p}{k(k+1)} .
\]
With the deterministic choices above, $k\gg b/\sqrt{d\log b}$
when $d=o(b)$. Thus an expected number of partners per label
$(n-1)p=o(b/(d\log b))$ would give success probability tending to one
in this class. Existence of such a law, including sign corners that
pass both cross equations, remains open.
