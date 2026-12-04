# Hadamard orders by matching low binary digits

For every sufficiently large odd $q$ we construct a binary complete
complementary code of exact length $q$ and power-of-two width $2^{T(q)}$
with
$$
 T(q)\ \le\
 (C_*+o(1))(\log\log q)^3,\qquad C_*=0.481529\ldots .
 \tag{1}
$$
Its block circulant gives a real Hadamard matrix of order $2^{T(q)}q$.
Walsh doubling supplies every larger exponent. The logarithms in (1)
are natural. Equal blocks give the constant $0.514742\ldots$.
Allowing the later blocks to cover more bits gives $C_*$. The proof builds an
integer below $q$ that agrees with it in many low bits. Removing that
integer leaves an exactly known power of two in the difference.

## Packet operations

A packet of width $k$ and length $h$ is a square polynomial matrix
with Gram $2hI$ whose coefficients have two signed entries per row and
column, at opposite colours on the other axis. The row and column
colourings agree and are balanced. We use these established identities.

- Lengths $1,2,4,\ldots$ have width-two packets. Tensoring with an
  identity inflates a width to any power-of-two multiple.
- Lengths $a,b$ at the same width give length $2ab$ at that width. In
  particular a packet length can be doubled repeatedly at unchanged width.
- Lengths $a,b$ at widths $k,l$ give length $2a+b$ at width $2kl$.
  We call $a$ the exterior length and $b$ the centre length.
- A width-$k$ packet at length $h$ gives a binary complete complementary
  code of width $k$ and length $h$, hence a real Hadamard matrix of order $kh$.

[Polynomial matrix formulas, coefficient supports, and block circulant](complementary_matrix_orders.md)

## Products with prescribed low bits

Fix an integer $s\ge2$. Given a positive bit length $R$ and an odd
residue $r\bmod 2^R$, we will construct an odd $P\equiv r\bmod 2^R$
and a packet at length $2^eP$, width $k$. With $D=\lceil\log_s R\rceil$,
the bounds are
$$
 \begin{split}
 0\le e&\le\min(R-1,(s-1)D),\qquad \log_2 k\le1+2D,\\
 \log_2 P&\le c_s R\log R+4s^3R,\qquad
                  c_s=\frac{s-1}{2\log s}.                         \tag{2}
 \end{split}
$$

At $R=1$ take $P=1$, $e=0$, $k=2$. For $R>1$ split the $R$ bit
positions, starting at the least significant, into $\min(s,R)$
consecutive nonempty blocks. Their sizes differ by at most one.
Put the larger blocks first. Obtain the initial odd product $P_0$
by solving the first block recursively.

Visit each later block $[a,b)$ in turn. The current odd product $P_0$
already agrees with $r$ modulo $2^a$. Compute $z=r/P_0\bmod 2^b$,
using the inverse of the odd integer $P_0$. If $z=1$ modulo $2^b$,
the block is already correct. Otherwise write $z=1+2^jv$ modulo
$2^b$, with $a\le j<b$ and $v$ odd modulo $2^{b-j}$. Apply the
construction to those $b-j$ bits, obtaining $Q\equiv v\bmod 2^{b-j}$
and a packet of length $2^{e_Q}Q$. Replace $P_0$ by
$$
                       P_0(1+2^jQ).
$$
This product agrees with $r$ through the current block. The final
product $P$ agrees through all $R$ bits.

The factor $1+2^jQ$ itself has an exact-length packet. The first block
is at least as long as every later block, so $b-j\le j$. By induction
$e_Q\le b-j-1\le j-1$. Inflate the length of the packet for $Q$
dyadically to $2^{j-1}Q$. Put it around the length-one centre to get
the factor at four times the width of the packet for $Q$. Multiply
all the factors into the initial packet after aligning widths.
Each such multiplication adds one to the initial dyadic exponent.
There are at most $s-1$ multiplications at this step, and each uses a
different later block of at least one bit. Thus the exponent is at most
$(s-1)D$ and at most the first block size minus one plus the number of
later bits, hence at most $R-1$. The width grows by at most a factor of
four per level. Every child has at most $\lceil R/s\rceil$ bits, so
the depth is at most $D$. This proves the first line of (2).

For the size bound, each factor contributes at most $j+1$ bits
beyond the size of its recursively constructed $Q$. At a node with
$T$ bits and $h=\min(s,T)$ blocks, the sum of their starting positions
is at most
$$
 \sum_{i=1}^{h-1}i\lceil T/h\rceil
 \le (s-1)T/2+s(s-1)/2 .
$$
For a factor from $[a,b)$, its extra $j-a$ positions are omitted from
the child interval. Over the whole tree the sum of these omissions is
at most $R$, since the total child length at a node is at most the
parent length minus the omissions. At every depth the active lengths
sum to at most $R$. There are fewer than $2sR$ nodes in the full
$s$-ary tree through depth $D$, since $s^D<sR$. Thus summing all
$j+1$ costs, including the rounding of block starts, gives at most
$(s-1)RD/2+O(s^3R)$ bits. More explicitly, beyond $(s-1)RD/2$ one
can charge $R$ for omitted positions, $2sR$ for the individual factors,
and $s^2(s-1)R$ for the block-start rounding. Using
$D\le1+\log R/\log s$ proves (2).

The integer constructor `low_bit_packet(r, R, arity=s)` returns the
odd representative in `odd_part` and the physical packet length in
`length`. Its `dyadic_exponent` and `width_exponent` give $e$ and
$\log_2 k$. The stored factors specify each exterior doubling, wrap
and product. Large certificates use only integers. For small inputs
the optional `packet()` method expands the same operations into literal
coefficients. [Constructor](../code/low_bit_packets.py) ·
[Residue, dimension and Gram checks](../tests/test_low_bit_packets.py)

## Recovering the whole odd part

First we construct a packet at some length $2^{e(q)}q$ with
$e(q)=O_s(1+\log\log(3q))$. Write $J=\log_2 q$. For large $J$ choose
$$
          R=\left\lfloor\frac{J}{c_s\log J+4s^3+1}\right\rfloor .
$$
Apply (2) to $q\bmod 2^R$. Its representative satisfies
$\log_2 P\le J-R$, so $q-P>0$. Write $q-P=2^a h$ with $h$ odd.
Then $a\ge R$ and $\log_2 h\le J-R$.

Recursively construct the packet of length $2^{e(h)}h$. We maintain
$e(h)\le(s-1)\lceil\log_s(\max(2,\log_2 h))\rceil$ throughout.
Choose a fixed cutoff $J_s$ large enough that for $J>J_s$,
$R\ge1+(s-1)\lceil\log_s J\rceil$. Below the cutoff take the exact
odd length, starting with length one and wrapping a dyadic exterior
for every further set binary digit. In the recursive step the
length $2^{e(h)}h$ can be inflated to $2^{e+a-1}h$, where $2^eP$
was the length in (2). Wrap this exterior around the centre of length
$2^eP$. The resulting length is exactly $2^eq$, so $e(q)=e$ satisfies
the maintained bound. The new log-width in bits exceeds the recursive
log-width by at most $1+\log_2 k\le2+2\lceil\log_s R\rceil$.

To sum the width costs, put $u=\log J$. Each step reduces $J$ by at
least $R\sim J/(c_s\log J)$. The guaranteed decrease in $(\log J)^3$
is at least
$$
       (\log J)^3-(\log(J-R))^3
          =(3/c_s+o(1))\log J .
$$
If $h$ passes below the fixed cutoff, its remaining cost is bounded.
The width cost of the step is at most $(2/\log s)\log J+O_s(1)$.
For every fixed constant above $2c_s/(3\log s)$, its product with
the decrease of the cubic potential pays this cost once $J$ is large
enough. The remaining bounded inputs contribute an additive constant.
It follows that the normalized packet has log-width at most
$$
       \left(\frac{s-1}{3(\log s)^2}+o(1)\right)(\log\log q)^3.    \tag{3}
$$

For a packet of exact odd length $q$, choose an integer
$L=O_s(1+\log\log(3q))$ larger than every possible $e(h)$ for odd
$h\le q$ by at least one. Let $b$ be the least positive residue of
$q$ modulo $2^L$. The exact length $b$ has a packet with log-width at
most $1+2L$ by its binary expansion. If $q>b$, write $q-b=2^a h$,
$a\ge L$, and use the normalized construction for $h$. Inflate its
length to $2^{a-1}h$ and wrap it around the centre $b$. This gives
exactly $q$, with the same bound (3) since the extra log-width is
$O_s(1+\log\log(3q))$. For even lengths one can double the exact
packet of the odd part. Taking $s=5$ gives the equal-block constant
$4/(3(\log 5)^2)$.

## Unequal bit blocks

Number the blocks from the low bits upwards, starting at zero. Use the
fixed proportions
$$
 (p_0,\ldots,p_7)=(16,40,100,250,625,625,625,625)/2906 .
$$
Put $\theta=\max_i p_i$, $H=-\sum_i p_i\log p_i$ and
$A=\sum_i(7-i)p_i$. The quantity $AT$ is the sum of the seven
interior block boundaries before rounding in a node of $T$ bits.

Round each cumulative boundary down to an integer. For small $T$ use
the equal-block rule with arity eight. More precisely, use the unequal
rule when its first block has at least $1+7\lceil\log_2 T\rceil$ bits.
This holds for every sufficiently large $T$. With either rule each
child has at most $\lceil T/2\rceil$ bits. Each node therefore has
depth at most $\lceil\log_2 T\rceil$ below it and its normalized
exponent $e$ is at most seven times that depth. In an unequal split
each shift $j$ is at least the length of the first block, so
$j-1\ge e_Q$ for every correction. An equal split also has
$e_Q\le b-j-1\le j-1$ as before. Here $e\le T-1$ holds for both
rules by counting later nonempty blocks along the first-child path.
Thus all wraps and products use integral lengths.

For an unequal split the nominal lengths $n_i$ satisfy
$n_i=p_iT+O(1)$ and $n_i\le\theta T+1$. Along any path the latter
bound iterates to $T_d\le\theta^d R+1/(1-\theta)$ until a bounded
size is reached. A bounded number of further levels suffices. The
packet width $k$ and its normalized exponent consequently satisfy
$$
 \log_2 k\le \frac{2}{|\log\theta|}\log R+O(1),
 \qquad e=O(1+\log R).
$$

Write $B=\log_2 P$ at each node and let $t_i\le n_i$ be its actual
child lengths. Give a skipped correction $t_i=B_i=0$. The initial
child has $t_0=n_0$. In a later block starting at $a_i$, the factor
$1+2^jQ$ contributes at most $B_i+a_i+(n_i-t_i)+1$ bits, since
$j-a_i=n_i-t_i$ when the correction is used. As $\sum a_i=AT+O(1)$,
$$
 B-T\le\sum_i(B_i-t_i)+AT+O(1).
$$
Set $0\log 0=0$. Since $\sum n_i=T$, rounding the $p_iT$ changes
$\sum n_i\log n_i$ by $O(1)$. The common derivative term
$\log T+1$ cancels and each $\log p_i$ is fixed. It follows that
$$
 T\log T-\sum_i t_i\log t_i\ge HT-O(1).
$$
Sum the last two inequalities over the tree, stopping at bounded
size. There are $O(R)$ nodes. The positive leaf lengths sum to at
most $R$, each one-child node discards at least one bit, and the
number of nodes with two or more children is less than the number
of leaves. These counts absorb all bounded-size and rounding costs,
giving the following bound uniformly in the prescribed residue.
$$
               \log_2 P\le (A/H)R\log R+O(R).
$$

In the recovery argument take $R=\lfloor J/((A/H)\log J+C)\rfloor$,
where the fixed $C$ absorbs the linear error and ensures
$\log_2 P\le J-R$. Each step pays at most
$(2/|\log\theta|)\log J+O(1)$ in log-width and decreases the cubic
potential by at least $(3H/A+o(1))\log J$. The final exact-length
wrap still costs $O(1+\log\log q)$, since $e=O(1+\log R)$.
This proves (1) for every sufficiently large odd $q$, with
$$
 C_*=\frac{2A}{3H|\log\theta|},\qquad
 A=\frac{2801}{1453},\quad \theta=\frac{625}{2906},
 \quad H=1.7366877064\ldots .
$$
The integer constructor `weighted_low_bit_packet(r, R)` uses these
eight proportions and the same certificate and Gram replay as the
equal-block constructor.

In particular, for every sufficiently large $x$ there is a Hadamard
order in
$$
 \left(x,\ x+\exp\left[\left(C_*\log 2+o(1)\right)
                                  (\log\log x)^3\right]\right].
$$
Take one sufficient exponent for all odd parts up to $2x$, then take
the next multiple of the corresponding power of two strictly above
$x$. This argument still requires a dyadic factor that grows with the
odd part in its uniform guarantee.
