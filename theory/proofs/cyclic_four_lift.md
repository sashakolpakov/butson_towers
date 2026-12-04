# Four cyclic words with prescribed total norm and correlations divisible by four

For every sufficiently large odd \(h\), put \(m=2h+1\). There is a word
\(F:C_m\longrightarrow\{\pm e_0,\pm e_1,\pm e_2,\pm e_3\}\) with
\[
 \left\|\sum_jF(j)\right\|^2=m,\qquad
 R(s):=\sum_j F(j)\cdot F(j+s)\equiv0\pmod4\quad(0<s<m).
\]
Its four coordinates are disjoint ternary words covering the cycle.
A periodic T-matrix construction needs \(R(s)=0\) as integers at every
nonzero lag. The theorem proves the four-divisibility and the exact
equation at the trivial character. One can also make every integer
correlation vanish for $\lceil 3h/4\rceil\le s\le h$.

Place \(+e_3\) at the origin, followed by two consecutive blocks \(X,Y\)
of length \(h=2t+1\). All of \(X\) uses axis 0. In \(Y\), an interval
of odd length \(L\) centred at position \(t\) uses axis 2, and the rest
uses axis 1. The indices within either block are \(0,\ldots,h-1\);
write \(i'=h-1-i\). Since the blocks use disjoint axes, for
\(1\le s\le h\) the correlation \(R(s)\) is the sum of the two
aperiodic within-block correlations \(C_X(s),C_Y(s)\). At \(s=h\)
both are zero, and \(R(-s)=R(s)\).

## The reflection bits

Work first over \(\mathbb F_2\). An entry of sign \((-1)^{y_i}\) has
sign bit \(y_i\). Its reflection bit is \(r_i=y_i+y_{i'}\).
A reflection-bit word is palindromic with zero central bit. Conversely,
every such word is realized by choosing one sign per reflected pair
and one sign at the centre. In a pair with \(r_i=0\), both signs can
be reversed together.

In ordinary polynomial coordinates let \(J=1+z+\cdots+z^{h-1}\),
\(a=(h-L)/2\), and \(D=z^a(1+\cdots+z^{L-1})\), the axis-2 indicator.
Choose \(L\) coprime to \(h\), set \(v=L^{-1}\bmod h\) in \([1,h-1]\),
and first take the indicator \(T\) of
\[
 j=t+(L-1)/2+\nu L\bmod h,\qquad 0\le\nu<v .
\]
If \(v\) is even replace \(T\) by its complement, adding \(J\).
For any word \(P\) let \(\bar P=z^{-t}P\bmod(z^h-1)\), which
centres its coordinates. Then \(\bar D\bar T=1\). Indeed the product
before the possible complementation is the consecutive sum from degree
zero through \(Lv-1\). Reducing modulo \(z^h-1\) gives \(1\) plus a
multiple of \(J\), and evaluation at \(1\) tells which occurs.
Adding \(J\) toggles this multiple since \(L\) is odd. The inverse
is symmetric under \(z\mapsto z^{-1}\) since \(\bar D\) is, so \(T\)
is palindromic. Its central bit equals its weight modulo two and is 1.

Set
\[
 r_Y=D+T,\qquad (r_0)_i=(1+D_i)(r_Y)_i,\qquad
 Q=\frac{z^{h-1}+DT}{J},\qquad r_X=J+D+r_0+Q .
\]
Here \(DT\) is ordinary polynomial multiplication. In centred cyclic
coordinates the inverse identity implies \(DT\equiv z^{h-1}\pmod{z^h-1}\).
Thus the division is exact, \(Q\) has degree at most \(h-1\), and
\(Q(1)=0\) because \(z^h-1=(z+1)J\) in characteristic two.
The numerator is symmetric about degree \(h-1\), and \(J\) is
symmetric about degree \(t\); consequently \(Q\) is palindromic
as a length-\(h\) word and its central bit is zero. The same is true
of \(r_X,r_Y\), since \(D_t=T_t=1\). These are precisely the
reflection bits in the [implementation](../code/cyclic_four_lift.py).

## Checking every lag

First consider the auxiliary **cyclic** correlations inside blocks
of length \(h\). For \(0<s<h\) their values are
\(C_X(s)+C_X(h-s)\) and \(C_Y(s)+C_Y(h-s)\). The first is \(h\bmod4\)
because a cyclic binary sign word differs from its translate at an
even number of positions. For \(Y\), the number of axis mismatches
is twice \(L-I_s\), where \(I_s\) counts the intersection of the
axis-2 interval and its translate. Symmetry gives
\(I_s\bmod2=[z^s]\bar D^2\). On matched axes, the parity
of the number of sign disagreements is
\[
 \sum_i(1+D_i+D_{i+s})(y_i+y_{i+s})
   = [z^s]\bar D\,\bar r_Y
   = [z^s]\bar D^2 .
\]
The first equality follows by expansion and reflection. The second
uses \(\bar D\bar r_Y=\bar D^2+1\) and \(s\ne0\bmod h\). Subtract
one for each axis mismatch and two for each sign disagreement from
\(h\). This gives the cyclic correlation \(h-2L\equiv-h\pmod4\).
It follows that \(R(s)+R(h-s)\equiv0\pmod4\).

It remains to check \(s=h-b\), \(1\le b\le t\). The \(b\) edges in
each block connect positions \(i\) and \((b-1-i)'\) for \(0\le i<b\).
Write \(P_b(w)=\sum_{i<b}w_i\) modulo two. In \(Y\) the number
of mismatched edges is even. Half this number, reduced modulo two,
is \(P_b(D)+[z^{b-1}]D^2\): count the 1-bits in the prefix and
subtract the number of ordered pairs of 1-bits at indices summing
to \(b-1\). The parity of sign disagreements on matched edges is
\[
 \sum_{i<b}(1+D_i+D_{b-1-i})(r_Y)_i
      =P_b(r_0)+[z^{b-1}]D r_Y .
\]
Here matching is invariant under \(i\mapsto b-1-i\), giving the
reflection bits in the first expression. In \(X\) the disagreement
parity is \(P_b(r_X)\). Therefore \(R(h-b)\equiv0\pmod4\) is equivalent to
\[
 P_b(r_X)=b+P_b(D)+P_b(r_0)+[z^{b-1}]DT \pmod2 .
\]
This is exactly the defining formula for \(r_X\):
\([z^{b-1}]JQ=P_b(Q)=[z^{b-1}]DT\). Thus all choices of signs with
the prescribed reflection bits satisfy the lag congruences.

## Choosing the interval and the integer sums

For large odd \(h\) one may choose
\[
 h/4\le L\le h/2,\qquad h/64\le v\le63h/64 .
\]
Inclusion-exclusion counts the odd reduced residues in the first
interval as \(\varphi(h)/8+O(2^{\omega(h)})\), where \(\omega\)
counts distinct prime divisors. Inversion permutes all reduced
residues; at most \(\varphi(h)/32+O(2^{\omega(h)})\) of their
inverses lie in the two excluded end intervals. The error is
\(o(\varphi(h))\), since
\(\varphi(h)/2^{\omega(h)}=\prod_{p^k\parallel h}p^{k-1}(p-1)/2\)
tends to infinity through odd \(h\). Indeed, a bound on this
product bounds every prime and exponent appearing in it.

The 1-bits of the uncomplemented \(T\) have density \(v/h\) with
error at most one in the count on every interval of consecutive
positions. To see this, subtract its fixed translate and multiply
the position by \(v\bmod h\). The bit is 1 just when the resulting
residue is less than \(v\). Successive residues advance by \(v\);
the bit records a crossing of a multiple of \(h\) from the preceding
residue to the current one. Counting crossings telescopes. The
complement has the same bound at density \(1-v/h\).

In the leading interval of length \(a\), \(D=0\) and \(Q=0\).
The latter follows from the vanishing of the first \(a\) coefficients
of \(JQ\) and the constant term 1 of \(J\). On this interval,
\(r_Y=T\) and \(r_X=1+T\). Thus axes 0 and 1 each have at least
\(a/64-1\) aligned reflected pairs. In the left half of the central
interval, of length \((L-1)/2\), \(r_Y=1+T\), so axis 2 has at least
\((L-1)/128-1\) aligned pairs. All three counts exceed \(\sqrt{2h+1}\)
for sufficiently large \(h\).

An axis with \(p\) aligned pairs contributes any sum \(2w\) with
\(|w|\le p\) and \(w\equiv p\bmod2\). On axes 0 and 2 the independent
central sign can be added, allowing every odd sum of magnitude at
most \(2p-1\). Axis 1 has only pairs. Its permitted even sums have
one residue modulo four. This residue is forced by the lag identity
\[
       \left\|\sum_jF(j)\right\|^2=m+2\sum_{s=1}^hR(s)\equiv m\pmod8 ,
\]
since the other three sums are odd. By Legendre's three-square theorem
\(2h\equiv2\bmod4\) is a sum of three squares; exactly two of the
three roots are odd. Assign the even root to axis 1. Its square is
\(m-3\bmod8\), giving the required residue modulo four, since
squaring distinguishes 0 and 2 among even residues modulo four.
Assign the odd roots to axes 0 and 2. Their magnitudes are at most
\(\sqrt{2h}\), within the capacities proved above. With the singleton
on axis 3 this gives squared total norm \(2h+1=m\).

## A range of exactly zero correlations

Let \(a=(h-L)/2\). On the first \(a\) positions the reflection bits
satisfy \(r_X=1+r_Y\). In particular, for each such position and its
reflection, exactly one of the two blocks has equal signs. Keep those
equal signs as chosen to give the coordinate sums. Choose the two
signs in the other block so that \(X_i=Y_i\) on the left tail and
\(X_{i'}=-Y_{i'}\) on the right, where the letters here denote signs
on their respective axes. This changes only pairs of opposite signs,
whose sum is zero. It also preserves every reflection bit.

Write \(s=h-b\) with \(0\le b\le a\). In each block every edge at
lag \(s\) joins one of the first \(b\) sites to one of the last \(b\).
Both tails of \(Y\) use axis 1. The product of the endpoint signs
in \(X\) is the negative of the product in \(Y\) for the corresponding
edge. Hence \(R(s)=0\) in the integers throughout \([h-a,h]\).
Since \(L\le h/2\), this includes every lag from \(\lceil 3h/4\rceil\)
through \(h\), together with their negatives on the cycle.

## Choosing signs with small correlations

Fix \(L,v\) in the ranges above, the three target sums and the two
central signs. On each of axes 0, 1 and 2, assign the prescribed number
of positive aligned pairs uniformly among its aligned pairs. Make
these three choices independently. Couple the opposed pairs on the
tails as above, and orient every other opposed pair independently
with a fair sign. Every draw has the same coordinate sums, the same
lag congruences and the same interval of exact zeros. For each fixed
\(A>0\) and all sufficiently large odd \(h\), it satisfies
\[
 \Pr\!\left\{\max_{0<s<m}|R(s)|\le C_A\sqrt{m\log m}\right\}
 \ge 1-m^{-A}.
\]

To bound the mean, first consider an axis with \(p\) aligned pairs.
The signs assigned to them have fixed sum \(w\) with
\(|w|\le(\sqrt{2h}+1)/2\) and \(p\gg m\). Each sign has mean
\(w/p=O(m^{-1/2})\). The mean product of two distinct assignments
on this axis is \((w^2-p)/(p(p-1))=O(1/m)\), by squaring the fixed
sum. Signs from different axes are sampled independently.
The coupling copies an assignment to the other block only at the
same reflected pair. Distinct reflected pairs within one block
therefore still draw from distinct assignments or independent fair
signs. At a given lag \(1\le s\le h\), at most one edge per block
joins a pair to its own reflection, since its left endpoint must
satisfy \(i+s=h-1-i\). At most four other edges meet a central
position. All remaining products have mean \(O(1/m)\), up to sign,
so \(|\mathbb E R(s)|=O(1)\) uniformly.

Expose the three random shuffles and the remaining fair signs one pair
at a time. Interchanging two aligned pair assignments changes at most
eight entries after copying signs across the tails. Each entry occurs
in at most two summands at a fixed lag, so this changes \(R(s)\) by
at most 32. Conditional on earlier labels in a shuffle, two possible
next labels can be coupled by interchanging them. The exposure
martingale thus has differences bounded by 32 and fewer than \(m\)
steps. Azuma–Hoeffding gives a two-sided deviation bound
\(2\exp(-u^2/(2048m))\). Summing over the \(h\) distinct lags proves
the claim.

From the repository root, the following commands reproduce a sign
assignment, recompute its integer correlations, and run the replay
tests.

~~~sh
python -m theory.code.cyclic_four_lift 101 --seed 17
./scripts/run_tests.sh theory/tests/test_cyclic_four_lift.py
~~~

The seed fixes a pseudorandom replay. The probability estimate concerns
the uniform shuffles and independent signs in the proof. The replay
reports the number of nonzero correlations and their largest magnitude;
exact T-matrices require that number to be zero.
