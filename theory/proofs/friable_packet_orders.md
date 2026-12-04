# Hadamard orders from sums of three smooth numbers

## Exact orders for every odd part

For an odd \(q\), let \(\tau(q)\) be the least \(e\) for which \(2^e q\)
is the order of a real Hadamard matrix. The short-interval paper
proves \(\tau(q)\le C3^{\log^*q}\) for every odd part. In particular,
every sufficiently large \(x\) has a Hadamard order strictly above it
within \(2^{C'3^{\log^*x}}\). Here \(\log^*\) stops at two. The proof
at the end of this note allows a small power of two in the intermediate
lengths and removes it to recover the exact target. The preceding
sections retain earlier estimates and constructions.
[Submitted manuscript (PDF)](../../release/hexagon_short_intervals_20261204/manuscript.pdf) ·
[Proof of the base-three bound](#three-recursive-widths-with-a-proportional-length-allowance)

From the repository root, the following command checks both polynomial
Gram identities at a finite length used by the construction.

~~~sh
PYTHONPATH=src:. python -m theory.code.doubling_block_packets 18 --verify
~~~

The finite search uses a sieve with a configurable quotient limit. The
tests also exercise several digit corrections at the same width.
[Replay](../code/doubling_block_packets.py) ·
[Controls](../tests/test_doubling_block_packets.py)

## The preceding triple-logarithm bound

For each positive odd integer \(q\), write \(\tau(q)\) for the least
exponent \(e\) for which there is an ordinary real Hadamard matrix of
order \(2^e q\). All logs in this section are to base two. There is an
absolute \(C\) such that
\[
             \tau(q)\le 2^{C\sqrt{\log\log\log(16q)}} .
\]
Walsh doubling supplies every larger exponent. Given any fixed
\(\epsilon>0\), every sufficiently large real \(x\) has a Hadamard
order in \((x,x+(\log x)^\epsilon]\). Indeed, choose one exponent
large enough for all odd parts through \(2x\). Every multiple of
its power of two between \(x\) and \(2x\) is then a Hadamard order.
The spacing is at most \(2^{2^{O(\sqrt{\log\log\log x})}}\).
In particular, for fixed \(c>1\), the interval \([x,cx]\) contains
at least \(x/(\log x)^\epsilon\) distinct Hadamard orders for all
sufficiently large \(x\), by applying the spacing estimate with
\(\epsilon/2\). The proportion given by this counting argument may
tend to zero. The [submitted manuscript](../../release/hexagon_short_intervals_20261204/manuscript.pdf)
proves the stronger bound stated at the start of this note.

The same interval and counting bounds hold if one prescribes a particular
Hadamard matrix of order \(h\) as a tensor factor. Apply the short-interval
bound at \(x/h\) with exponent \(\epsilon/2\), then take the tensor product
with the prescribed matrix. Its order exceeds \(x\) by at most
\(h(\log(x/h))^{\epsilon/2}\le(\log x)^\epsilon\) for large \(x\). For the
count, multiply the common grid in \([x/h,cx/h]\) by \(h\).

The saving comes from using two different kinds of power of two.
A factor in the matrix width increases the final order. During the
construction, a factor in the length can instead be absorbed by
the trailing zeros of an integer already known to be divisible by it.
Here are the details. Write \(F(t)\) for the largest, over all lengths
of at most \(t\) bits, of the least base-two log of their exact packet
width. For \(8\le D\le\sqrt{\log t}\), take \(s=\lceil t^{1/D}\rceil\)
and \(K=(s-1)D+2\).

1. For an odd \(h\) of \(t'\le t\) bits, take
   \(R=\lfloor t'/(4s(D+1))\rfloor\) when \(t'>8s(D+1)\).
   The low-digit construction gives \(P\equiv h\bmod 2^R\) with
   a packet of length \(2^eP\), log-width at most \(1+2D\), and
   \(e\le(s-1)D\). To bound the size of \(P\), split the \(R\) positions
   into \(s\) equal-sized blocks up to rounding. After matching the first
   block, the correction for each later block multiplies the current odd
   representative by \(1+2^jQ\). At a node of \(b\) bits, the shifts
   cost at most \(sb\) bits in \(\log P\), in addition to the logs of
   its children. The child precisions sum to at most \(b\), and there
   are at most \(D\) levels. Thus \(\log P\le sRD\le t'/4\).
   [Residue calculation and packet identities](low_bit_packet_orders.md#products-with-prescribed-low-bits)
2. The positive quotient \(M=(h-P)/2^R\) is large uniformly in this
   range. Write it as three smooth positive integers by the arithmetic
   theorem below. Within each summand, group the prime factors into
   at most \(R\) factors of at most \(B=O(s(D+1)+\log t)\) bits
   by closing each group when its log reaches \(t'/R\).
   A product of \(R\) packets, padding with ones, has length
   \(2^{R-1}\) times the summand at the largest width of a factor.
   Double each product \(e\) further times and place the three products
   around the packet for \(2^eP\). The result has length \(2^eh\)
   and log-width at most \(2D+3F(B)+O(1)\). For smaller \(t'\) use
   an exact packet and \(e=0\).
3. For an odd target \(q\), let \(b\) be its least positive residue
   modulo \(2^K\). If \(q>b\), write \(q-b=2^a h\), \(h\) odd.
   Since \(a\ge K>e\), the preceding packet doubles to length
   \(2^{a-1}h\). Placing it around a packet for \(b\) recovers
   **exactly \(q\)**. Enlarge the absolute constant in \(B\) to cover
   \(K\) as well. Even lengths follow by doubling the odd part.

For large \(t\), \(B\le t^{3/D}\) uniformly over this range of \(D\).
We have proved
\[
             F(t)\le 2D+O(1)+4F(\lfloor t^{3/D}\rfloor).
\]
Put \(U=\log\log t\) and \(D=\lfloor 2^{\sqrt U}\rfloor\).
In a recursive call the new value of \(U\) is at most
\(U-\sqrt U+O(1)\), so its square root decreases by at least \(1/3\)
for large \(U\). Induction gives \(F(t)\le A2^{12\sqrt U}\) for
\(t\ge4\). The packet of length \(q\) and width \(2^{F(t)}\), allowing
width padding if needed, gives the ordinary order bound.

The exact-length algorithm generates an arithmetic certificate, which
can be replayed without searching again for the smooth summands.
The search uses a sieve up to its quotient and can be expensive for
large inputs. Run from the repository root.

~~~sh
python -m theory.code.normalized_friable_packets --generate 4095 > certificate.json
python -m theory.code.normalized_friable_packets certificate.json
~~~

For dimensions within the dense checker’s budget, add `--verify` on
replay to check both Laurent Grams.
[Generator and replay](../code/normalized_friable_packets.py) ·
[Normalization tests](../tests/test_normalized_friable_packets.py)

## Short intervals at a prescribed dyadic exponent

Fix \(0<\eta<1\) and \(A>0\). In every \([X-X^\eta,X]\) for sufficiently
large \(X\), there is a run of at least \((\log X)^A\) consecutive
odd integers \(q\), all of which give Hadamard orders \(2^s q\) at
every integer exponent
\[
                  s\ge 2^{C_{\eta,A}\sqrt{\log\log\log\log X}} .
\]
In particular \(s\) is the exact power-of-two exponent of the orders.
To see this, let \(t=\lceil\log X\rceil\), \(R=\lfloor\eta t/2\rfloor\),
and \(r=\lceil A\log t\rceil+2\). Set
\[
                 M=\left\lfloor (X-2^r)/2^R\right\rfloor .
\]
For each positive odd \(b<2^r\), the integer \(2^RM+b\) is in the
required interval, since its distance below \(X\) is at most
\(2^R+2^r\le X^\eta\) for large \(X\). These integers are consecutive
among the odd integers. Write \(M\) as the sum of three smooth numbers
and group their prime factors into at most \(R\) chunks each. Each
chunk has \(O_\eta(\log t)\) bits, since \(t/R\) stays bounded.
The same three exterior packets work for every \(b\). The total
log-width is at most \(3+3F(O_\eta(\log t))+F(r)\). Substitution of
the uniform bound on \(F\) and Walsh doubling prove the assertion.

## The first bound with a literal low-bit remainder

Write \(\log^* x\) for the number of base-two logarithms needed to
bring \(x\) down to at most two, with value zero for \(x\le2\).
There is an absolute constant \(C\) such that, for every positive
odd \(q\), a real Hadamard matrix of order \(2^e q\) exists for
every integer
\[
             e\ \ge\ C\,\log\log(3q)\,3^{\log^*q}.                 \tag{1}
\]
The logarithms outside \(\log^*\) can be taken to base two.
This improves the cubic power of \(\log\log q\) in the
[earlier packet construction](complementary_matrix_orders.md).
The matrices themselves come from the same polynomial identities.
The change is how we represent the prescribed length.

In particular, for all sufficiently large real \(x\), the interval
\[
        \bigl(x,\ x+(\log x)^{C'3^{\log^*x}}\bigr]
\]
contains a Hadamard order, for an absolute \(C'\). Choose a single
exponent in (1) that works for every odd part up to \(2x\). The
first multiple of its power of two strictly above \(x\) has the
required order, since Walsh doubling supplies every larger
exponent. The passage from \(2x\) to \(x\) changes the absolute
constant. This gives the simpler upper bound
\(\exp((\log\log x)^{1+o(1)})\). The exponent \(3^{\log^*x}\)
in the more precise bound still grows.

## The arithmetic input

There is a fixed \(\kappa\) for which every sufficiently large integer
\(M\) is a sum \(u_1+u_2+u_3\) of positive integers all of whose prime
factors are at most \((\log M)^\kappa\). This is the linear case
\(k=1,s=3,x=M\) of Drappeau and Shao's Theorem 2.4. Take
\(y=(\log M)^\kappa\) with \(\kappa\) sufficiently large. The saddle-point
parameter tends to \(1-1/\kappa>2/3\). Propositions 8.2 and 8.4
give a positive lower bound for the product of the real and local factors
in this range, and the error in Theorem 2.4 tends to zero. The result
covers each prescribed \(M\), of either parity.
[Drappeau and Shao, Theorem 2.4 and §8](https://arxiv.org/pdf/1602.07885#page=5)

## Paying for each multiplication

Use the class \(\mathcal P_k\) from the
[polynomial-matrix construction](complementary_matrix_orders.md).
A packet of length \(a\) and power-of-two width \(k\) has Laurent
Gram \(2aI_k\) and two signed entries per row and column at each time,
one in each index colour. We use four consequences proved there.

* Every dyadic length, including one, is available at width two.
* A direct sum of identical packets raises the width to any larger
  power of two, keeping the length and both colours.
* Two lengths \(a,b\) at the same width give length \(2ab\) at that
  width.
* A packet of length \(a\) and width \(k\) can be placed around a
  packet of length \(b\) and width \(l\). The result has length
  \(2a+b\) and width \(2kl\).

Let \(t\) be the bit length of a target \(N\), and, for large \(t\),
take \(L=\lceil t/\log_2 t\rceil\). Write
\[
                 N=2^L M+r,\qquad 1\le r\le 2^L .
\]
Equivalently \(M=\lfloor(N-1)/2^L\rfloor\). This convention gives a
positive centre even when \(N\) is divisible by \(2^L\). As \(t\)
increases the quotient tends to infinity uniformly, so the theorem
above supplies \(M=u_1+u_2+u_3\).

Factor each \(u_i\) into at most \(L\) chunks. For a direct proof,
collect prime factors until their base-two logarithms sum to at
least \(t/L\), start a new chunk, and keep the final shorter chunk
if present. Since \(\log_2 u_i<t\), the number of chunks is at most
\(L\). Each has bit length at most
\[
                   1+t/L+\kappa\log_2 t+O(1)\le C_0\log_2 t .
\]
Represent one by a single chunk of value one. For each summand
choose exact packets for its chunks, raising their widths to the
largest width used for that summand. Pad with chunks of length one
to make exactly \(L\) factors. Their successive products give a packet
of length \(2^{L-1}u_i\) at that same width. The first factor uses no
doubling and each of the remaining \(L-1\) factors uses one.

Start with an exact packet for \(r\). Put the three product packets
around it in turn. The resulting length is exactly
\(r+2\sum_i 2^{L-1}u_i=N\). Separating off the low \(L\) bits lets
the high part supply all the doublings inside its three products.

## The width bound

Let \(F(t)\) be the largest, among positive lengths of at most \(t\)
bits, of the least base-two logarithm of a packet width. It is finite
by the earlier construction and nondecreasing. With \(C_0\) enlarged
to an absolute constant, the preceding argument gives, for large \(t\),
\[
 \begin{split}
  F(t)&\le F(t_1)+3F(t_2)+3,\\
  t_1&=\lceil t/\log_2 t\rceil+1,\qquad
  t_2=\lceil C_0\log_2 t\rceil .                                  \tag{2}
 \end{split}
\]
The last three units come from the three outer factors of two in
the widths \(2kl\). For the maximum defining \(F(t)\), apply the
argument at the actual bit length of each integer. The two bounds on
child size are eventually increasing, and the finitely many small
lengths are already covered by \(F(t_1)\).

Here is an induction that keeps the cost of the short chunks
explicit. Put \(W(t)=\max(1,\log_2 t-b)\), with \(b\) a sufficiently
large constant depending only on \(C_0\). For all large \(t\),
\[
                  W(t)-W(t_1)\ \ge\ W(t_2)+1 .
\]
Indeed the left side is \(\log_2\log_2 t+o(1)\), while
\(W(t_2)=\log_2\log_2 t+\log_2 C_0-b+o(1)\).
Choose a sufficiently large \(T_0\), and put
\(T_{j+1}=2^{T_j/(2C_0)}\). Whenever \(T_{j-1}<t\le T_j\)
we have \(t_2\le T_{j-1}\), and \(t_1<t\).
Choose \(A\ge3\) with \(F(t)\le A W(t)\) on \(1\le t\le T_0\).
Induction on integer \(t\) within successive intervals proves
\(F(t)\le A3^j W(t)\) there. In (2) the three short-chunk terms
together cost at most \(A3^j W(t_2)\), and the extra unit in the
inequality for \(W\) pays for the three wraps.

The interval index is at most \(\log^*t+O(1)\). For example, start
\(S_{j+1}=2^{S_j}\) with \(S_0\) sufficiently large and take
\(T_0\ge4C_0 S_0\). Then \(T_j\ge4C_0 S_j\) by induction.
It follows that
\[
             F(t)=O\bigl(\log(2t)\,3^{\log^*t}\bigr).
\]
Finally, spreading a packet of exact length \(N\) and width \(k\)
by the two Walsh blocks makes all coefficients signs. Evaluating at
the cyclic shift of order \(N\) gives an ordinary sign matrix of
order \(kN\) with both Grams \(kN I\). Apply this with \(N=q\) and
double as needed to obtain (1).

## Symmetric Hadamard matrices

The same decomposition improves the bound when the matrix must also
be symmetric. For every sufficiently large odd \(q\) there is a real
symmetric Hadamard matrix of order \(2^e q\) for every integer
\[
              e\ \ge\ (\log\log(3q))^{C_1 3^{\log^*q}}
\]
with an absolute \(C_1\). We use a consequence of the reflected-interval
construction. Suppose \(s\) pairs of binary words have respective lengths
\(a_1,\ldots,a_s\), with \(\sum_j a_j=(q-1)/2\). If the sum of the
aperiodic autocorrelations of all \(2s\) words vanishes at every nonzero
lag, the construction gives a symmetric Hadamard matrix at odd part \(q\)
and exponent at most \(16s+1\). Indeed the two reflected channels for
each pair preserve twice its sum of autocorrelations, and the proof uses
only the sum over all pairs. A symmetric Walsh factor supplies every higher
exponent. [Reflected-interval proof](symmetric_hadamard_orders.md#the-cyclic-construction)

A packet \(V\) of width \(k\) and length \(a\) supplies \(k\) words of
length \(a\). Take \(V(z)v\), where \(v\) indicates the columns of colour
zero. Each coefficient of every word is a sign, and their total Laurent
norm is \(2a\,v^{\mathsf T}v=ka\). Paired arbitrarily, the words therefore
supply \(k/2\) intervals of total length \(ka/2\).

Start with \(x=(q-1)/2\) and write \(x=2^L M+r\) with the same conventions
as above, taking \(t\) to be the bit length of \(x\). Split \(M\) into its
three smooth summands. This time close a chunk when its logarithm reaches
\(3t/L\). Each summand \(z\) then uses \(j\le L/2\) chunks for large \(t\),
each of at most \(C_2\log t\) bits. Taking \(j=1\) also covers \(z=1\).
By the width bound just proved, all its chunks fit at a common width
\(k=2^u\), where \(u=O(\log\log t\,3^{\log^*t})=o(L)\).
Their product has length \(2^{j-1}z\). Products with length-one packets
double this up to \(2^{L+1-u}z\), since \(j-1\le L+1-u\).
At this length the \(k/2\) intervals contribute exactly \(2^L z\).

Repeat on the remainder \(r\), which has at most \(L+1\le t/2\) bits
for large \(t\). The three groups use at most
\((\log t)^{O(3^{\log^*t})}\) pairs per step. There are \(O(\log t)\)
steps, and a bounded final remainder uses one-letter pairs. The same
bound thus holds for the total number \(s\) of pairs. All the groups
are complementary in total and their interval lengths add to
\((q-1)/2\). Substitution into \(16s+1\) proves the claim.
With the stronger uniform bound on \(F\), the log-width \(u\) here is
at most \(2^{O(\sqrt{\log\log\log t})}=o(\log\log t)\). Thus each
step uses \((\log t)^{o(1)}\) pairs, and all the steps together use
\((\log t)^{1+o(1)}\). This gives the sufficient symmetric exponent
\((\log\log q)^{1+o(1)}\).
The exact replay also checks a family in which every individual pair
has a nonzero sidelobe, verifying the cancellation across pairs at every
cyclic lag. [Symmetric channel tests](../tests/test_yang_complementary_orders.py)

## What is needed at exponent two

The explicit construction in the working paper starts with the
length-one packet at width two. Its first addition \(2a+b\) already
requires width \(2kl\ge8\). Without an addition, repeated products
\(2ab\) and width padding give only powers of two as lengths. An
order \(4q\) with odd \(q>1\) from this particular recipe would require
width two or four, since the width divides the output order.
Consequently reaching arbitrary \(4q\) requires another input or
another operation. This restriction is on the recipe. The definition
of a polynomial packet allows other witnesses.

There is a similar counting argument at any fixed width. Let
\(L_j\) be the lengths this recipe reaches at widths at most \(2^j\).
For every fixed \(j\) and \(\sigma>0\), the number of elements of
\(L_j\) up to \(X\) is \(O_{j,\sigma}(X^\sigma)\). At \(j=1\) all
lengths are dyadic. For the induction, look at the doubled lengths
\(2a\). A product of packets multiplies their doubled lengths exactly.
Every addition at level \(j\) uses two strictly lower levels, and its
doubled length is \(2(2a+b)\). By induction, the number of possible
values of \(2(2a+b)\) through \(X\) is \(O_{j,\delta}(X^{2\delta})\)
for every \(\delta>0\). Together with the seed and the doubled lengths
from lower levels these form a set of generators \(G\), all at least
two, with \(\sum_{g\in G} g^{-\sigma}<\infty\) for every \(\sigma>0\)
(take \(2\delta<\sigma\) and sum over dyadic intervals). The series
over their products is bounded by
\(\prod_{g\in G}(1-g^{-\sigma})^{-1}<\infty\), proving the count.
Thus even the choice of an entirely different arithmetic planner for
these same rules cannot give every sufficiently large odd part while
keeping the final exponent bounded.

## Constructing and checking the packets

The smooth-summand theorem is used to bound the width. For a finite
input one can find a decomposition by increasing the permitted
largest prime factor until a triple is found. A finite search suffices
regardless of the implicit threshold in the theorem. Small lengths can
use the existing exact planner. The
[recursive certificate tool](../code/friable_packet_lengths.py)
can generate the arithmetic tree or replay a supplied one.
It uses the integer shift \(\lfloor t/\lceil\log_2 t\rceil\rfloor\) for
large \(t\) and puts successive prime factors in the lightest available
group. This keeps \(t/L=O(\log t)\) and each group product at most
\(u_i^{1/L}\) times its largest permitted prime factor. For a zero
remainder the first summand supplies the central packet directly.

~~~sh
python -m theory.code.friable_packet_lengths --generate 4095 > certificate.json
python -m theory.code.friable_packet_lengths certificate.json
~~~

On certified dimensions within the dense memory budget, adding
the `--verify` flag expands the packets and checks the two Laurent
Grams. The [tests](../tests/test_friable_packet_lengths.py) also
check a cyclic evaluation on both axes. Generating the smooth
summands can take substantial time. The bound (1) controls the
matrix order. The existence of \(H(4q)\) for all sufficiently large odd
\(q\) remains open.

## Counting matrices at an order in a short interval

Write \(C(n)\) for the number of ordinary real Hadamard matrices of
order \(n\) up to signed row and column permutations and transposition.
Choose a dyadic integer \(Q=Q(x)=(\log x)^{o(1)}\) as in the uniform
bound above, large enough that all its positive multiples up to \(2x\)
are Hadamard orders. Below, logarithms in asymptotic constants are natural.

For each fixed \(\alpha>0\) and all sufficiently large \(x\), the
interval \((x,x+(\log x)^\alpha]\) contains an order \(n\) with
\[
                    \log C(n)\ge \tfrac12 n\log n-O(n).
\]
Indeed, let \(4u\) be the first multiple of \(Q\) exceeding \(x/8\).
Normalizing its matrix and removing the positive border gives a
Hadamard design of order \(u\), with \(4u-1\) points. Merchant's
Theorem 5.2 gives at least \((16u-2)!/(2^{10}u^3)\) nonisomorphic
Hadamard designs of order \(8u\). These designs give matrices of order
\(n=32u\), with \(x<n\le x+8Q\). A fixed signed equivalence class of
matrices of order \(n\) gives at most \(n^2\) isomorphism classes of
designs. Once a row and a column are chosen for the positive border,
normalization determines their core up to permutations of its rows
and columns. Admitting transposition can merge two signed classes.
Dividing Merchant's bound by \(2n^2\) and applying Stirling's formula
gives the inequality. The factorial estimate belongs to Merchant.
The uniform spacing here comes from the packet construction.
[Merchant, *Structure and automorphism groups of Hadamard designs*,
Theorem 5.2, p. 148](https://doi.org/10.1007/s10801-006-0012-9)

### Distinguishing matrices by their Smith factors at three

One can also give an invariant that separates a smaller set of classes.
For every fixed \(\alpha>0\) and large \(x\), some order \(n\) in the
same interval has at least
\[
    \exp\!\left[\left(\frac{\alpha}{\log 144}-o(1)\right)
                         \log x\,\log\log x\right]
\]
distinct lists of valuations at three of the Smith invariant factors
of its real Hadamard matrices.

Use the Paley skew matrices \(H_{12},H_{72}\) at primes \(11,71\)
and the Sylvester matrix \(H_2\). A skew Hadamard matrix \(H\) of
width \(w\) divisible by an odd prime \(p\) has rank \(w/2\) over
\(\mathbb F_p\). Indeed \(HH^{\mathsf T}=0\) over that field, so its
row space lies in its orthogonal complement. The identity
\(H+H^{\mathsf T}=2I\) gives the reverse rank bound. Thus the two
order-144 matrices \(A=H_{12}\otimes H_{12}\) and
\(B=H_2\otimes H_{72}\) have ranks 36 and 72 over \(\mathbb F_3\).
[Paley, *On orthogonal matrices*](https://doi.org/10.1002/sapm1933121311)

For a nonsingular integer square \(T\) with Smith invariant factors
\(d_i>0\), put \(P_T(z)=\sum_i z^{v_3(d_i)}\). Tensoring integer
Smith decompositions gives \(P_{T\otimes U}=P_TP_U\), since over
\(\mathbb Z_{(3)}\) the valuations of the diagonal products only need
to be sorted. Direct sums add these polynomials. The ratio \(P_B/P_A\)
is nonconstant, as its value is 1 at \(z=1\) and 2 at \(z=0\).
For each \(r\), the \(r+1\) matrices
\(A^{\otimes(r-j)}\otimes B^{\otimes j}\) have linearly independent
polynomials over \(\mathbb Q\). A linear dependence, divided by
\(P_A^r\), would give a nonzero polynomial with rational coefficients
vanishing at the nonconstant rational function \(P_B/P_A\).

Take a Hadamard matrix \(W\) of width \(s\) coprime to three. Choose
one of the \(r+1\) matrices \(K_i\) of width \(h=144^r\) independently
in each of \(s\) slots. The matrix
\[
       (W\otimes I_h)\operatorname{diag}(K_1,\ldots,K_s)
\]
has sign entries and Gram matrix \(shI\). The left factor is invertible
over \(\mathbb Z_{(3)}\) because \(WW^{\mathsf T}=sI\). The Smith
polynomial of the result is therefore the sum of those of its blocks.
Each of the \(\binom{s+r}{r}\) block multiplicity lists gives a
different polynomial. Signed permutations and transposition preserve
every Smith factor.

Let \(r=\lfloor\log((\log x)^\alpha/(2Q))/\log144\rfloor\). Among the
first two multiples of \(Q\) strictly above \(x/h\) one has \(3\nmid s\).
Then \(x<hs\le x+2hQ\le x+(\log x)^\alpha\). Here
\(r=(\alpha/\log144-o(1))\log\log x\) and
\(\log(s/r)=(1-o(1))\log x\). The bound follows from
\(\binom{s+r}{r}\ge(s/r)^r\). This same order also has the factorial
class bound above. Indeed \(8\mid h\) and \(Q\mid s\), so \(hs/8\)
is another Hadamard order on the uniform grid.

### Prescribing ranks over several prime fields

Fix distinct odd primes \(p_1,\ldots,p_r\) and let \(P=\prod_i p_i\).
For each \(i\), choose primes \(q,t\equiv3\bmod4\) such that
\(a=q+1\) has \(v_{p_i}(a)=1\), \(b=t+1\) has \(v_{p_i}(b)=2\),
and \(ab\) is coprime to every \(p_j\) for \(j\ne i\).
For example, prescribe \(q\equiv p_i-1\bmod p_i^2\),
\(t\equiv p_i^2-1\bmod p_i^3\) and \(q,t\equiv1\bmod p_j\) at
the other primes. Each combined residue is reduced, so Dirichlet's
theorem supplies the two primes. Write \(L=\operatorname{lcm}(a^2,b)\).
Both \(L/a^2\) and \(L/b\) are coprime to \(p_i\), since \(v_{p_i}(L)=2\).
By the odd-part existence bound above and doubling, choose a common
\(d\) for which \(U=2^dL/a^2\) and \(V=2^dL/b\) are Hadamard orders.

At width \(h_i=2^dL\) use the matrices
\(A_i=H_a\otimes H_a\otimes H_U\) and \(B_i=H_b\otimes H_V\), with
the skew Paley choices at \(a,b\). The last factors are invertible over
\(\mathbb F_{p_i}\), so the ranks at \(p_i\) are \(h_i/4,h_i/2\),
respectively. At each other chosen prime both matrices have full
rank because \(h_i\) is coprime to it. Put \(h=\prod_i h_i\).
Use \(\bigotimes_i A_i\) as the first seed and create one further seed
for each \(i\) by changing only \(A_i\) to \(B_i\).

For any Hadamard width \(s\) coprime to \(P\), the same block formula
gives the simultaneous rank lists
\[
       \operatorname{rank}_{p_i}H=\tfrac h4(s+k_i)
       \quad (1\le i\le r),\qquad
       k_i\ge0,\quad \sum_i k_i\le s .
\]
Here \(k_i\) counts copies of the seed changed at \(i\). The remaining
slots use the first seed. Given \(x\), take the first multiple \(s\) of
\(Q\) above \(x/h\) whose quotient by \(Q\) is \(1\bmod P\). Since \(P\)
is odd, \(s\) is coprime to \(P\), and \(x<hs\le x+hPQ\).
For fixed primes \(hP\) is constant. Thus every prescribed positive
polylogarithmic interval eventually contains one order supporting all
\(\binom{s+r}{r}\) distinct field-rank lists.

## Absorbing the excess powers of two in the smooth summands

All logarithms in this section have base two. Put
\[
 d=\sqrt{2\log 3},\qquad L(q)=\log\log\log(16q).
\]
There is an absolute constant \(A\) such that, for every positive odd \(q\),
\[
              \tau(q)\le A(1+\sqrt{L(q)})\,2^{d\sqrt{L(q)}}.       \tag{3}
\]
A packet for an integer \(n\) used inside a product may have length \(2^e n\).
For each smooth summand we can absorb the total of these extra exponents
into the power of two that already divides the unreconstructed part.
As a result, the recurrence for log-width pays for the three summands.
We impose exact length on the final packet in a separate step.

### The allowance for packet lengths

Keep \(F(t)\) as above. For \(t\ge4\) define
\[
 r_t=\sqrt{\log\log t},\qquad V_t=3\,2^{d r_t},\qquad
 E(t)=\left\lceil t^{2/V_t}\right\rceil .
\]
For \(1\le t<4\) set \(E(t)=1\). Define \(G(t)\) as the maximum over
\(1\le n<2^t\) of the least log-width of a packet of length \(2^e n\),
where \(0\le e\le E(t)\). Both \(G(t)\) and \(F(t)\) are finite for
every \(t\), since exact packets exist at every length. We do not need
monotonicity of \(G\).

For a large integer \(t\), put
\[
 D=\lceil V_t\rceil,\qquad X=t^{1/D},\qquad
 s=\lceil X\rceil,\qquad B=\lfloor X^3\rfloor.
\]
These choices depend only on \(t\). We will use
\[
 B<t,\qquad E(B)\le\sqrt{s},\qquad (s-1)D\le E(t),\qquad E(t)+1\le B.
                                                               \tag{4}
\]
Here \(X\) grows faster than any fixed power of \(\log t\), since
\(\log X=(\log t)/D\) and \(\log D=d\sqrt{\log\log t}+O(1)\).
In particular \(B\to\infty\), \(V_B\to\infty\) and
\(E(B)\le1+X^{6/V_B}\le\sqrt{s}\) eventually. Also
\(E(t)=\lceil X^{2D/V_t}\rceil\) with \(D/V_t\to1\). Thus \(E(t)\)
lies between \(X^2\) and \(2X^{5/2}\) for large \(t\), proving the
other bounds in (4), since \(D=o(X)\). In particular \(E(B)\le E(t)\).

### The recurrence with three summands

We claim for every sufficiently large \(t\) that
\[
                   G(t)\le 2D+3G(B)+4 .                          \tag{5}
\]
First consider an odd target \(h\) with \(t'\le t\) bits. If \(t'\le B\),
use the packet allowed by \(G(B)\) and (4). If \(t'>B\), put
\(R=\lfloor t'/(4s(D+1))\rfloor\). The low-bit construction gives an
odd \(P\equiv h\bmod 2^R\) and a packet of length \(2^{e_P}P\), with
\[
       \log P\le sRD\le t'/4,\qquad e_P\le(s-1)D,\qquad
       \log(\text{width})\le1+2D .
\]
Indeed \(s^D\ge t\ge R\), so the depth in the residue lemma is at most
\(D\). We have \(R\gg X^2/D\), uniformly in this range of \(t'\).
In particular \(R/\sqrt{s}\to\infty\). The integer \(M=(h-P)/2^R\)
tends uniformly to infinity: \(h\ge2^{t'-1}\), \(P\le2^{t'/4}\),
\(R\le t'/4\), and \(t'>B\to\infty\).
Write \(M=u_1+u_2+u_3\) by the Drappeau–Shao theorem used above. Each
prime dividing any of the \(u_i\) has at most \(\kappa\log t+O(1)\) bits.

For one summand \(u\) set \(g=\lfloor R/(1+\lceil\sqrt{s}\rceil)\rfloor\).
Group the prime factors of \(u\), closing a group as soon as its
logarithm reaches \(t'/g\). Retain a final nonempty group below that
threshold. Since \(\log u<t'\), there are at most \(g\) groups. For
\(u=1\) use one group of value one. A group product has bit length at
most
\[
      1+t'/g+\kappa\log t+O(1)
              =O(s^{3/2}D+\log t)<B .
\]
Indeed \(g\gg R/\sqrt{s}\) and \(t'/R\ll sD\), uniformly here.

Suppose the \(p\le g\) group products are \(n_i\). Choose packets of
length \(2^{e_i}n_i\) at log-width at most \(G(B)\), raise their widths
to the maximum and multiply. Their combined length is \(2^f u\), with
\[
        f=p-1+\sum_{i=1}^p e_i
          \le g(1+\lceil\sqrt{s}\rceil)-1\le R-1
\]
by (4). Multiply by length-one packets at the same width until the
length is \(2^{R+e_P-1}u\). Apply this to each of the three summands,
then use the \(2a+b\) operation three times around the packet of length
\(2^{e_P}P\). The result has length \(2^{e_P}h\) and log-width at most
\(1+2D+3(G(B)+1)\). The exponent \(e_P\) satisfies the allowance in
(4). An even target uses the same construction on its odd part
followed by multiplication by length-one packets for its full
two-adic valuation. This proves (5).

### Solving the recurrence and requiring exact length

Since \(D\ge3\,2^{d r_t}\), the child radius satisfies
\[
 r_B^2\le \log\log(t^{3/D})=r_t^2+\log 3-\log D
          \le r_t^2-d r_t,\qquad r_B\le r_t-d/2
\]
for large \(t\). Define \(W(t)=(1+r_t)2^{d r_t}\) for \(t\ge4\),
and set \(W(t)=1\) below four. The identity \(3\,2^{-d^2/2}=1\)
gives
\[
                 3W(B)\le W(t)-(d/2)\,2^{d r_t}.                \tag{6}
\]
Choose a constant \(A_1\) large enough to cover the finitely many
initial inputs and to give \(A_1(d/2)2^{d r_t}\ge2D+4\) at every
larger input. Induction on integer \(t\) in (5) proves
\(G(t)\le A_1 W(t)\).

For an odd \(n<2^t\), set \(K=E(t)+1\le B\) and let \(b\) be its
least positive residue modulo \(2^K\). Since \(b\) is odd it has
at most \(K\) bits. If \(n=b\), it already has an exact packet at
log-width at most \(F(B)\). Otherwise write \(n-b=2^a h\) with
\(h\) odd and \(a\ge K\). The packet allowed by \(G(t)\) for \(h\)
has excess exponent at most \(E(t)\le a-1\). Raise its length to
\(2^{a-1}h\) at constant width and use the \(2a+b\) operation with
the exact packet for \(b\). Even lengths again follow by doubling.
This proves \(F(t)\le G(t)+F(B)+1\). Since \(W(B)\le W(t)/3\), a
second induction gives \(F(t)\le A_2W(t)\) for an absolute \(A_2\)
(for example choose \(A_2\ge 3(A_1+1)/2\) and cover the bounded
initial range). A packet of exact length \(q\) gives
\(\tau(q)\le F(\lfloor\log q\rfloor+1)\).
Here \(r_{\lfloor\log q\rfloor+1}=\sqrt{L(q)}+o(1)\), proving (3).

### Commuting coefficient algebras

Giving three input packets a common width \(k\) allows their widths
to be reused in a product. The addition proof above places the
coefficient algebras of its inputs on commuting tensor factors. There
is a dimension bound for a construction required to support *arbitrary*
real \(k\)-by-\(k\) coefficients independently in three such factors.
Three mutually commuting unital copies of \(M_k(\mathbb R)\) acting on
\(\mathbb R^N\) induce a unital representation of their tensor product
\(M_{k^3}(\mathbb R)\). The images of its \(k^3\) diagonal matrix units
decompose \(\mathbb R^N\) into subspaces of equal dimension, since the
off-diagonal matrix units give isomorphisms between them. Thus
\(k^3\mid N\). For two independently represented coefficient algebras
the same proof gives \(k^2\mid N\). This addresses the tensor-factor
argument. Packet families whose coefficients satisfy additional
identities could admit a different addition formula.

## A fixed-width question about prime squares

A fixed width for exact packets at all sufficiently large prime-square
lengths would imply a fixed width for **all** positive lengths. It
would follow that every multiple of some absolute power of two is a
Hadamard order. The converse for packet lengths follows by restriction.

Indeed, Hua proved that every sufficiently large integer congruent to
five modulo 24 is a sum of five prime squares. For an odd target \(q\)
choose the unique positive odd \(b\le47\) congruent to \(q-10\) modulo
48. Then \(M=(q-b)/2\) is five modulo 24. For large \(q\) write
\(M=p_1^2+\cdots+p_5^2\) by Hua's theorem. The finitely many small
prime squares and centers \(b\) have exact packets. Under the hypothesis
all five inputs and the center therefore use a common fixed width
\(2^w\). Starting at \(b\), insert each of the five prime-square packets
once. The resulting length is exactly \(b+2M=q\), at log-width at most
\(6w+5\). Length doubling treats even inputs, and increasing the common
width covers the finitely many small targets.
[Hua, *Some results in the additive prime-number theory*](https://doi.org/10.1093/qmath/os-9.1.68)

The hypothesis concerns the coefficient supports and the aperiodic
polynomial Gram of the packets. A matrix of order \(4p^2\), or
periodic complementary words on a group of order \(p^2\), would need
a further construction to supply it. The two packet operations with
dyadic seeds produce \(x^{o(1)}\) lengths up to \(x\) at any fixed
width, while the prime squares alone number asymptotically
\(2\sqrt x/\log x\) (natural logarithm).
At the particular exponent two the restriction is even simpler.
Starting with the length-one, width-two packet, the first use of
\(2a+b\) has width at least \(2\cdot2\cdot2=8\). All subsequent
operations keep or increase that width. Before any such addition the
product rule gives only power-of-two lengths. Thus these two operations
with the stated seed alone cannot yield order \(4q\) at any odd
\(q>1\), regardless of how the summands are chosen. The restriction
concerns the packet operations used here. The other constructions in
the repository do produce orders of this form.
[Counting the lengths of the two packet operations](complementary_matrix_orders.md#a-binary-polynomial-matrix-at-every-exact-length)

## Three recursive widths with a proportional length allowance

For every positive odd \(q\) the short-interval construction gives
\[
                          \tau(q)=O(3^{\log^* q}).
\]
We allow intermediate lengths to contain a small extra power of two.
This lets us use Drappeau and Shao’s three summands at every recursive
step. We recover the exact length after matching its low binary digits.

Use base-two logarithms and put \(\epsilon=1/16\). Give each positive
integer \(n\), of either parity, the allowance
\[
                   E(n)=\max(0,\lfloor\epsilon\log n\rfloor-2).
\]
Let \(W(t)\) be the largest, over all \(n\) of at most \(t\) bits, of
the least log-width of a packet of length \(2^e n\) with \(0\le e\le
E(n)\). Keep \(F(t)\) for the corresponding maximum at exact length
(\(e=0\)). Both functions are finite, as every positive integer has
an exact packet, and both are nondecreasing.

### The three-summand recurrence

Take \(B(t)=\lceil C\log(t+2)\rceil\) for a sufficiently large fixed
\(C\). For large \(t\) we claim
\[
                         W(t)\le3W(B(t))+2.                       \tag{7}
\]
An input \(n\) of \(s\le B(t)\) bits already has its own allowance
at width exponent at most \(W(B(t))\). For \(B(t)<s\le t\),
the smooth-summand theorem above gives \(n=u_1+u_2+u_3\).
Every prime factor of a summand is at most \(c s^\kappa\) for fixed
\(c,\kappa\).

For each summand \(u\), group its prime factors with multiplicity,
closing a group as soon as its product reaches \(K=2^{64}\). Merge
any final product smaller than \(K\) into the preceding group, or
keep it alone if there is no preceding group. For \(u=1\) take the
single group of value one. Every group product is at most
\(K^2\max(1,cs^\kappa)\). It therefore has at most \(B(t)\) bits
after increasing \(C\). If there are \(g\ge2\) groups, then every
group product \(v_i\) is at least \(K\). In this case
\(E(v_i)=\lfloor\epsilon\log v_i\rfloor-2\).

Use packets for the \(v_i\) from \(W(B(t))\), raise their widths to
the largest one and multiply. The resulting length is \(2^f u\),
where \(f=g-1+\sum_i e_i\) and \(e_i\le E(v_i)\). For \(g\ge2\)
we get
\[
 f\le\lfloor\epsilon\log u\rfloor-g-1\le E(n)-1.
\]
For a single group, \(f\le E(u)=O(\log(s+2))\), whereas
\(E(n)-1\ge\lfloor(s-1)/16\rfloor-3\). Thus \(f\le E(n)-1\)
also in this case, uniformly for \(s>B(t)\) and \(t\) large.
Double the three products at their respective widths until their
lengths are \(2^{E(n)-1}u_i\). Double the first once more to start
with \(2^{E(n)}u_1\), then place the second and third around it.
These two uses of \(2a+b\) give length \(2^{E(n)}n\); the log-width
is at most \(3W(B(t))+2\). This proves (7).

### Reducing the allowance and recovering exact length

For every odd \(h\) of \(s\le t\) bits we now construct a packet
of length \(2^{e_P}h\) with
\[
                    e_P\le\lceil\log s\rceil,\qquad
                    \log(\mathrm{width})\le2W(t)+3 .
\]
If \(s<8\), \(E(h)=0\) already. Otherwise take \(R=\lfloor s/8\rfloor\).
Start with \(P=1\). For \(a=1,2,4,\ldots<R\), put \(b=\min(2a,R)\)
and take the least positive residue \(z=hP^{-1}\bmod 2^b\). Omit it
if \(z=1\). Otherwise \(z=1+2^jQ\), with \(a\le j<b\) and \(Q\) odd,
and we replace \(P\) by \(Pz\). Each replacement preserves the first
\(a\) bits and matches the next \(b-a\). The bit lengths used by the
factors sum to at most the sum of the endpoints \(b\), which is less
than \(3R\). Hence we obtain an odd
\(P\equiv h\bmod 2^R\), with \(\log P<3R\). It is the product of at
most \(\lceil\log R\rceil\) factors \(1+2^jQ\), each with \(j\ge1\),
\(Q\) odd and \(\ell(Q)\le j\le s\), where \(\ell\) denotes bit length.
For each \(Q\), use \(W(t)\). Its excess exponent is at most
\(E(Q)\le j-1\). Double to \(2^{j-1}Q\) and place this packet around
a length-one packet. Every factor thus has its *exact* length at
log-width at most \(W(t)+2\). At their common width the product
has length \(2^{e_P}P\), with one excess doubling for each
multiplication. An empty product uses the length-one packet and
\(e_P=0\). This proves the required bound on \(e_P\).

The integer \(M=(h-P)/2^R\) is positive since \(3R<s-1\).
It has at most \(s\) bits and \(E(M)\le R-1\): indeed
\(\log M<s<8R+8\) and \(R\ge1\). A *single* packet from \(W(t)\)
therefore doubles to \(2^{R+e_P-1}M\). Placing it around the packet
for \(2^{e_P}P\) gives \(2^{e_P}h\) at the stated log-width.

Finally, let \(q\) be odd with at most \(t\) bits, and let \(b\)
be its positive residue modulo \(2^D\), \(D=\lceil\log t\rceil+2\).
If \(q=b\), use its exact packet at log-width at most \(F(D)\).
Otherwise write \(q-b=2^a h\) with \(h\) odd. As \(a\ge D\), the
packet just constructed for \(h\) doubles to \(2^{a-1}h\).
Placing it around an exact packet for \(b\) gives exact length \(q\).
Doubling the exact packet of the odd part covers even lengths too.
Since \(D\le B(t)\) for large \(t\), this proves
\[
                         F(t)\le 2W(t)+F(B(t))+4 .
\]
Iteration of \(B(t)\) to a fixed threshold has depth
\(d\le\log^*t+O(1)\), since \(B(Ay)\le A\log y\) for a
fixed \(A>2C+2\) and all sufficiently large \(y\). Apply this inequality
at \(y=t,\log t,\log\log t,\ldots\). On this same
chain \(t_0=t,t_{i+1}=B(t_i)\), (7) gives
\(W(t_i)=O(3^{d-i})\). Summing the exact-length recurrence gives
\(F(t)=O(3^d)\). The packet of length \(q\) yields an ordinary
Hadamard matrix with dyadic exponent at most \(F(\ell(q))\). Walsh
doubling gives every larger exponent.

## A parity obstruction to multiplying two odd packets at width four

The packet product of lengths \(a,b\) above has length \(2ab\). One
way to seek length \(ab\) is to insert a fixed integral matrix \(U\)
between the two packets and divide by two. At width four the Gram
identity allows this choice, but the coefficient supports rule it out
whenever both lengths are odd and greater than one.

**Parity lemma.** Let \(G\) be a finite group of odd order \(h>1\),
and let \(F=\sum_{g\in G}F_g g\) be a square matrix over
\(\mathbb Z[G]\) with \(F^*F=hI\). Here the adjoint transposes the
matrix and inverts group elements. The coefficients cannot all have
exactly one sign in each row and zeros elsewhere. The same holds for
columns.

Indeed, reduce the identity modulo two, so \(F^*F=I\). Write
\(\mathbf1\) for the column of ones and \(D=\sum_{g\in G}g\).
Under the row hypothesis \(F\mathbf1=\mathbf1 D\). For \(u\ne1_G\)
we have \(D(1+u)=0\) in \(\mathbb F_2[G]\). Thus \(F\) kills the
nonzero column \(\mathbf1(1+u)\), contrary to \(F^*F=I\). Since
\(F\) acts on a finite-dimensional vector space over \(\mathbb F_2\),
its left inverse there is also its right inverse. Apply the row argument
to \(F^*\) for the column assertion. An aperiodic sequence of odd
length \(h\) specializes to this lemma by setting \(z^h=1\).

**Width-four product.** Let \(A,B\) be width-four packets of odd
lengths \(a,b>1\), so that \(A^*A=2aI\) and \(B^*B=2bI\). Each
two-by-two block of a coefficient, indexed by row and column colour,
is a signed permutation. Take any integral \(4\)-by-\(4\) matrix
\(U\) with \(U^{\mathsf T}U=2I\). For aperiodic inputs form
\[
                C(z)=\tfrac12 A(z^b)U B(z).
\]
Each exponent \(bi+j\), \(0\le i<a,\ 0\le j<b\), occurs once, so its
coefficient is \(A_iUB_j/2\). For periodic inputs take the corresponding
product on \(C_a\times C_b\), where \((i,j)\) again distinguishes every
coefficient. This group is cyclic precisely when \(\gcd(a,b)=1\).
In either setting multiplication gives \(C^*C=2abI\). Nevertheless
some coefficient fails to have one sign in each inherited row colour
in every column, with its remaining entries zero.

To prove this, each column of \(U\) has two signs. Two columns have
disjoint or identical supports, since a single common position would
give inner product \(1\) or \(-1\). Also \(UU^{\mathsf T}=2I\), so
each row occurs twice. The columns therefore form two pairs, each a
two-by-two Hadamard matrix on its own pair of rows. Consider the two
positions used by a column of \(B_j\). If they select two columns from
the same pair of \(U\), their signed sum has a single entry of
magnitude two. If this happens for every column of every \(B_j\),
then \(UB/2\) has one sign per column in every coefficient and Gram
\(bI\). The parity lemma excludes it.

There is consequently a column whose two selected positions lie in
different pairs. Fix its image \(v=UB_j e_t\in\{\pm1\}^4\).
In either row colour of any \(A_i\), the two rows together use each
of the four intermediate positions once. Each of these rows gives
a nonzero entry of \(A_i v/2\) exactly when its two signed summands
agree. For precisely one row to do so, the product of the four
summands must be \(-1\). The product of the four nonzero signs of
\(A_i\) in that row colour must therefore equal \(-\prod_\ell v_\ell\),
a constant independent of \(i\) and of the row colour.

Let \(H=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\)
and \(D=H\oplus H\). The packet \(\widehat A=DAD/2\) still has Gram
\(2aI\). For a signed permutation block \(M\), the block \(HMH/2\)
is a signed permutation whose support is diagonal if the two signs
of \(M\) have product \(+1\), and off-diagonal otherwise. Indeed
conjugation by \(H/\sqrt2\) interchanges the coordinate swap and
\(\operatorname{diag}(1,-1)\), which generate the signed permutations
up to overall sign. The two blocks in each row colour of
\(\widehat A_i\) thus have the same support for every \(i\) and row
colour, or opposite supports for every \(i\) and row colour. In the
latter case swap the two columns of the second column colour once.
Denote the resulting packet by \(A'\). Now put
\[
       F=\tfrac12 A'
          \begin{pmatrix} I_2&I_2\\ I_2&-I_2\end{pmatrix}.
\]
Each row of each coefficient of \(A'\) has two signs at matching
positions in its two column colours. Their half-sum and half-difference
give one sign in the corresponding row of \(F\). But \(F^*F=aI\),
again contradicting the parity lemma. This completes the proof.

Transposition gives the same obstruction when the output inherits
the column colouring of \(B\). A construction that changes both
colourings, or combines several tap pairs at one position, would
require a separate argument. Yang multiplication uses different
input and output data. It takes a normal or near-normal sequence
and a base-sequence quadruple to a single \(T\)-sequence quadruple
of the product length. [Djoković, §3, equation (3.1)](https://www.m-hikari.com/imf-2010/29-32-2010/djokovicIMF29-32-2010.pdf)
