# Sparse cyclic correlations with prescribed sums at every large odd length

Let \(m\) be odd. At each site of \(C_m=\mathbb Z/m\mathbb Z\) place one
of the eight vectors \(\pm e_0,\ldots,\pm e_3\), and write
\[
       R(t)=\sum_{j\in C_m}F(j)\cdot F(j+t).
\]
There are absolute constants \(c,C>0\) with the following property.
At every sufficiently large odd \(m\), prescribe any set \(T\) of
nonzero lags, one from each chosen pair \(\{t,-t\}\), with
\[
                     |T|\le c\sqrt m/\log\log(3m).
\]
There is a word with \(R(t)=0\) for all \(t\in T\), with at most
\(C\sqrt m\) nonzero displacements having nonzero correlation in total.
The vector of its four signed sums can be any prescribed integral
four-square representation of \(m\), after labeling the axes. The
union of two axis supports is invariant under a reflection of \(C_m\).
For prime \(m\), the allowed size of \(T\) increases to \(c\sqrt m\).

The bulk word below has a nonzero correlation of size \(m-O(\sqrt m)\)
at a known displacement. This is a result about the number and location
of the remaining equations. The Walsh transform followed by the abelian
Goethals–Seidel array turns these into the remaining row and column
displacements at order \(4m\).
[Array and Gram identity](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

## An odd number of correction sites on each of two axes

Take the least dyadic \(b\ge4\sqrt m\). For a scalar polynomial
\(P\), write \(P^*(x)=P(x^{-1})\) and
\(\widetilde P=x^{b-1}P^*\) for reversal using length \(b\).
The star of a column also transposes it. Take a binary Golay
pair \(U,V\) of length \(b/2\), so \(U^*U+V^*V=b\).
Repeated doubling from \((1,1)\) produces the pair at every required
length. Set
\[
 g=(U(x^2),xV(x^2))^{\mathsf T},\qquad
 h=(-\widetilde{g_1},\widetilde{g_0})^{\mathsf T},
\]
indexing components from zero. Both words put one signed unit at each
site, on axis 0 at even sites and axis 1 at odd sites. The reversal
interchanges parities because \(b\) is even. We have \(g^*g=b\) and
\(g^*h=0\). [Golay doubling](golay_pair_probability.md#the-sign-matrix-and-its-two-gram-matrices)

In \(A=\mathbb Z[x]/(1+x^b)\), put
\[
                         K=(h-x^2h)/2 .
\]
Use representatives of degree below \(b\). Multiplication by \(x^2\)
shifts positions by two, changing the sign when a coefficient wraps.
Hence \(K\) is integral. It has either zero or a signed unit at each
site on the same parity axis as \(g\), and \(g^*K=0\) in \(A\).
On either parity class the shift by two passes through all its sites
and changes one sign at the wrap. The product of the comparisons between
the old sign and the shifted sign is therefore \(-1\). The number of
positions where they disagree is odd. Thus \(K\) has odd support on
each of axes 0 and 1. This step uses the negacyclic mate from the
[binary pair construction](even_pair_repetition.md#a-tail-that-cancels-the-repeated-block).

## Realizing the four signed sums

Choose \(z=(z_0,z_1,z_2,z_3)\in\mathbb Z^4\) with \(\|z\|^2=m\).
Lagrange's theorem guarantees such a vector. An odd sum of four
squares has one odd coordinate for \(m\equiv1\pmod4\), and three for
\(m\equiv3\pmod4\). After permuting coordinates we may take \(z_2\)
odd and \(z_3\) even, with \(z_0,z_1\) both even in the first case
and both odd in the second.

Let \(L\) be the largest even integer such that \(W=m-bL\ge3b+10\).
For large \(m\) we have \(L\ge2\) and \(3b+10\le W<5b+10\).
Begin with \(L\) copies of \(g\) with alternating signs.
They occupy \(bL\) sites and have zero total. The remaining \(W\)
sites will contain two identical blocks of length \(b\), followed
by a block of odd length \(Z=W-2b\).

In the last block put the nonzero coefficients of \(K\) at their
positions in its first \(b\) sites if \(m\equiv3\pmod4\). Put none
there if \(m\equiv1\pmod4\). Call the resulting sums \(p_0,p_1\).
They have the parities of \(z_0,z_1\) and satisfy \(|p_i|\le b/2\).
Fill every remaining even position on axis 2 and every remaining odd
position on axis 3. Since \(Z\equiv m\pmod4\), the initial counts
of even and odd positions in this block are \((Z+1)/2,(Z-1)/2\).
Subtracting the occupied counts on the two parities leaves an odd
number of holes on axis 2 and an even number on axis 3 in both
cases. Each has at least five holes, since \(Z\ge b+10\).

Write \(p_2,p_3\) for the two hole sums. For \(i=0,1\) choose
\[
                   p_{i+2}\equiv z_i+z_{i+2}-p_i-b\pmod4 .
\]
This residue has the parity of the hole count. A representative of
absolute value at most two can therefore be attained by signs in
those holes. Now \(u=(z-p)/2\) is integral. On each parity it obeys
\[
 u_i+u_{i+2}\equiv b/2\pmod2,\qquad
 |u_i|+|u_{i+2}|\le
       \big(\sqrt{2m}+b/2+2\big)/2\le b/2
\]
for sufficiently large \(m\). Form a block \(C\) with \(b/2\) sites
of each parity. On parity \(i\) place \(|u_i|\) units on axis \(i\)
and \(|u_{i+2}|\) on axis \(i+2\) with the respective prescribed
signs. Fill the even number of remaining sites by opposite-sign pairs.
This block has sum \(u\). Insert two copies of it in the reserved
positions. The full word now has signed sums \(z\). Its axes 0 and 2
occupy exactly the even representatives between 0 and \(m-1\);
reflection \(j\mapsto m-1-j\) preserves this union.

## The exceptional displacements

Let \(D_L(y)=\sum_{j=0}^{L-1}(-y)^j\), and let \(Y\) be the whole
tail of length \(W\), including the two copies of \(C\). Its scalar
product with \(g\) uses the first two coordinates. The two copies
contribute a multiple of \(1+x^b\) to \(g^*Y\); on the last block
the first two coordinates consist of \(K\), or of zeros. Hence
\(g^*Y=(1+x^b)J\) for an integral Laurent polynomial \(J\).
When \(J\ne0\) its exponents lie between \(1-b\) and \(W-1-b\).

The word polynomial is \(gD_L(x^b)+x^{bL}Y\), with \(g\) extended
by two zero coordinates. The bulk norm \(bD_L(x^{-b})D_L(x^b)\)
is supported on multiples of \(b\) of absolute value below \(bL\).
The tail norm has support in \([1-W,W-1]\). The cross term equals
\[
 x^{bL}D_L(x^{-b})g^*Y=(x^{bL+b}-x^b)J ,
\]
using that \(L\) is even. Its support lies in \([1,W-1]\) and
\([bL+1,bL+W-1]\); the reverse term supplies the negatives.
After reduction modulo \(x^m-1\), every exceptional nonzero lag lies in
\[
  D=\{\pm a:1\le a<W\}\ \cup    \{\pm jb:1\le j<L\}\pmod m .
\]
Thus \(|D|\le2(W+L-2)=O(\sqrt m)\). In fact,
at \(t=10b\) we have \(R(t)=b(L-10)\) for all sufficiently large
\(m\). Both \(10b\) and \(m-10b\) are farther than \(W\) from zero
on the cycle. Since \(b\nmid m\), the latter cannot be a multiple of
\(b\). Only the indicated bulk coefficient contributes. A change to
the tail preserving these support conditions cannot remove it.
[The corresponding four-sign bulk construction](alternating_bulk_pair_probability.md)

## Moving the exceptional displacements away from a prescribed set

For a nonzero \(t\) put \(g_t=\gcd(t,m)\) and \(v_t=m/g_t\).
A uniformly chosen unit \(a\bmod m\) sends \(t\) uniformly to the
\(\varphi(v_t)\) residues with gcd \(g_t\) with \(m\). Indeed reduction
from units modulo \(m\) to units modulo \(v_t\) is onto, by the Chinese
remainder theorem. At most \(2(W-1)/g_t\) of the short distances
in \(D\) are multiples of \(g_t\). Also \(\gcd(b,m)=1\), so
\(g_t\mid jb\) exactly when \(g_t\mid j\). Therefore
\[
 \Pr(at\in D)\le
 \frac{2(W+L-2)}{m}\frac{v_t}{\varphi(v_t)} .
\]
A sufficient condition for some unit to avoid \(D\) simultaneously
on \(T\) is
\[
             \frac{2(W+L-2)}m
                 \sum_{t\in T}\frac{v_t}{\varphi(v_t)}<1 .
\]
This gives the stated bound by \(v/\varphi(v)\ll\log\log(3v)\);
at prime \(m\) all nonzero lags have order \(m\). Replace the word by
\(F_a(j)=F(aj)\). Its correlation at \(t\) is \(R(at)\), its signed
sums are unchanged and its reflection becomes
\(j\mapsto-a^{-1}-j\) modulo \(m\).
[Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=9)

The replay builds the individual signed sites, recomputes all cyclic
correlations, checks the support, and finds a unit for the supplied lags.

~~~sh
python3 -m theory.code.sparse_one_hot_correlations 8191 1 2 3
./scripts/run_tests.sh theory/tests/test_sparse_one_hot_correlations.py
~~~

## A sparse word whose largest error is sublinear

One can remove the large correlation at \(10b\) by changing the bulk
word and spending more displacements on the correction. For every
sufficiently large odd \(m\) and every integral \(z\) with
\(\|z\|^2=m\), there is a signed coordinate word with exactly those
four sums and
\[
 \#\{t\ne0:R(t)\ne0\}=O(m^{2/3}),\qquad
 \max_{t\ne0}|R(t)|=O(m^{2/3}\sqrt{\log m}).
\]
It can also clear any prescribed \(m^{1/3-\epsilon}\) nonzero lags
for a fixed \(0<\epsilon<1/3\); the implied constants may then
depend on \(\epsilon\). At a prime index one may prescribe up to
\(c m^{1/3}\) lags. The reflection assertion in the first theorem
uses its particular allocation of even and odd sites. We have not
proved a corresponding reflection assertion for this construction.

Simply changing the signs of the old copies has a limitation. If a
length-\(L\) outer word has \(M\) pairs of equal consecutive signs,
its correlation at lag one is \(2M-(L-1)\). The old telescoping
argument applied to this word leaves \(M+2\) nonzero difference
coefficients. If \(M=o(L)\), the bulk correlation at lag \(b\)
therefore still has magnitude \(m-o(m)\); edges meeting the tail
can change it by at most \(2W\).

### One additional site in each copy

Choose \(b=B^2\asymp m^{1/3}\) to be a power of four, and put
\(d=b+1\). In the first two axes take a one-hot Golay block
\(g=(g_0,g_1)^{\mathsf T}\) of length \(b\) as above. Its coordinate
sums have squared norm \(b\). Repeated division of a sum of two
squares by four shows that these sums are \((\pm B,0)\) in some order.
A signed permutation makes them \((B,0)\). Append one site on axis 2,
making the length-\(d\) word
\[
                  A=(g_0,g_1,x^b,0)^{\mathsf T}.
\]
Its norm polynomial is the constant \(d\). Its sum vector is
\((B,0,1,0)\). The additional site gives a way to cancel the bulk
interaction of a single unit on either of the first two axes. For
\(i=0,1\) use the following length-\(d\) word on its occupied sites:
\[
                  H_i=e_i-x^b g_i^* e_2 .
\]
The unit is at site zero; the second term uses only sites 1 through
\(b\). Thus all occupied taps are signed coordinate vectors and
\(A^*H_i=0\) as a Laurent polynomial. Also the length-\(b\) word
\(H=(-\widetilde{g_1},\widetilde{g_0},0,0)^{\mathsf T}\)
has \(A^*H=0\) and sum \((0,B,0,0)\). Empty sites in any of these
words may be filled on axis 3 since \(A\) never uses it.

### Arbitrary signed totals

Take \(a\) to be the nearest integer to \((Bz_0+z_2)/d\), and set
\[
        r=z_0-Ba,\qquad E=Bz_0+z_2-da .
\]
Since \(d\) is odd, \(|E|\le(d-1)/2\), and
\[
 |a|\le\sqrt{m/d}+1/2,\qquad
 |r|\le \sqrt{m/d}+B/2.
\]
For the second bound, subtract \(B(Bz_0+z_2)/d\) from \(z_0\)
and apply Cauchy–Schwarz to \((z_0-Bz_2)/d\).

Plan a tail made of length-\(d\) blocks. Start with \(|E|\) blocks
each containing one unit of the sign of \(E\) on axis 2 at site
\(b\). Use \(|r|\) copies of \(H_0\) signed to contribute \(r\)
on axis 0. Use \(\lfloor |z_1|/B\rfloor\) signed copies of \(H\)
(padded by one site) and \(|z_1|\bmod B\) signed copies of \(H_1\)
to make the whole sum on axis 1. Reserve at least \(\lceil\sqrt m\rceil\)
more sites after these blocks. Let \(j\) be the largest integer of
parity \(a\bmod2\) for which the first \(dj\) sites leave this much
room. The actual tail length \(W=m-dj\) satisfies
\[
          W=O(\sqrt{mb}+b^2+\sqrt m),\qquad j\sim m/d .
\]
Indeed at most \(O(b+\sqrt{m/b}+B)\) blocks were requested,
and rounding \(j\) costs less than \(2d\). In particular \(j\ge|a|\)
for large \(m\).

Put \(j\) copies of \(A\) at the start, with signs having sum \(a\).
They contribute \((Ba,0,a,0)\). After the tail blocks the
sum on axis 2 is \(a-Br+E=z_2\), and the
sums on axes 0 and 1 are \(z_0,z_1\). Put signed units on axis 3
in all remaining positions. At least \(\lceil\sqrt m\rceil\)
are available, which suffices for \(|z_3|\). Their count has parity
\(z_3\) because each occupied site contributes an odd signed unit
and \(\sum z_i\equiv\sum z_i^2=m\pmod2\). No restrictions on the
signs of the \(j\) bulk copies beyond their sum were needed.

### Counting and bounding the remaining correlations

Let \(P\) be the word of the \(j\) bulk signs. The bulk norm is
\(dP(x^{-d})P(x^d)\); it contributes only at multiples of \(d\).
All tail blocks other than the \(|E|\) single units on axis 2 have
zero cross-correlation with \(A\), including their axis-3 fillers.
These \(|E|\) sites and all bulk axis-2 sites have index \(b\bmod d\).
Hence every bulk–tail term is also at a multiple of \(d\) before
folding. The tail norm uses only lags of absolute value below \(W\).
The exceptional cyclic lags are contained in
\[
   \{\pm s:1\le s<W\}\ \cup\
   \{\pm ld:1\le l\le\lfloor(m-1)/d\rfloor\}\pmod m .
\]
This gives the stated count. For a fixed nonzero cyclic lag, the
tail contributes at most \(W\) to its correlation, and the mixed
contributions have magnitude at most \(2|E|\).

Choose the bulk signs uniformly with sum \(a\). The expected
aperiodic correlation \(C_P(l)\) at \(1\le l<j\) is
\[
         (j-l)\frac{a^2-j}{j(j-1)}=O(1).
\]
A transposition of two signs affects at most four directed edges
at a given lag, each by at most two. Expose a uniformly permuted
multiset of signs one site at a time. Two possible next signs can
be coupled by a transposition in the remaining slots, so each
martingale difference is bounded by eight. Azuma's inequality and
a union bound over \(j-1\) lags give a choice with
\(\max_{l>0}|C_P(l)|=O(\sqrt{j\log(2j)})\). Folding adds at most
two bulk coefficients per cyclic lag. Thus
\[
        \max_{t\ne0}|R(t)|=O(\sqrt{mb\log m}+W).
\]
With \(b\asymp m^{1/3}\) this proves the claim.

The block width also lets one trade the number of errors for their size.
For \(0<\alpha\le1/3\) fixed, take \(b\asymp m^\alpha\). The same
estimates give \(O(m^{1-\alpha})\) exceptional displacements and
height \(O(m^{(1+\alpha)/2}\sqrt{\log m})\). Choosing instead
\(b\asymp(m/\log m)^{1/3}\) gives both quantities the common bound
\(O(m^{2/3}(\log m)^{1/3})\). These choices change the number of
bulk copies and the available tail length; the coordinate sums are
still prescribed exactly.

There is still an explicit obstruction for \(d\nmid m\). Choose
\(ld\) between \(m/3\) and \(m/2\) with \(j-l\) odd. The tail norm
cannot reach this lag for large \(m\); its complementary displacement
\(m-ld\) is not a multiple of \(d\). The bulk coefficient
\(dC_P(l)\) has magnitude at least \(d\), since \(C_P(l)\) is the sum
of an odd number of signs. At the positive aperiodic lag \(ld\)
each tail unit on axis 2 can meet at most one bulk endpoint, so the
mixed contribution has magnitude at most \(|E|<d/2\). Thus
\(\gg m/d\) displacements have \(|R(t)|>d/2\), for every choice of
the signs. No near-\(m\) correlation is forced, but a further change
of bulk or tail is necessary for exactness in this range.

### Dilation at composite index

For \(h=\gcd(t,m)\), \(v=m/h\), the probability that a random unit
moves \(t\) into the last displayed support is at most
\[
           \frac{2v}{m\varphi(v)}
             \left(W+\frac{m}{d}\gcd(h,d)\right).
\]
Indeed \(h\mid ld\) if and only if \(h/\gcd(h,d)\mid l\). At
prime \(m\), necessarily \(\gcd(h,d)=1\). For arbitrary \(m\)
start with the largest power of four at most \(m^{1/3}\), and consider
that value and the next \(J-1\) powers of four. Keep \(J>2/\epsilon\)
fixed. For two candidates separated by \(u\) exponents, the gcd of
the corresponding numbers \(d=b+1\) divides \(4^u-1\).
Consequently \(\prod_d\gcd(d,m)\le C_J m\): take the least common
multiple, which divides \(m\), and bound its repeated prime factors
by the product of the pairwise gcds. Some candidate thus has
\(\gcd(d,m)\le (C_Jm)^{1/J}\), still with \(b\asymp_J m^{1/3}\).
The last probability bound, the totient estimate above, and the
union bound prove simultaneous avoidance for \(|T|\le m^{1/3-\epsilon}\).
Dilation preserves both the maximum error and the signed sums.

~~~sh
python3 -m theory.code.sparse_one_hot_correlations 16385 --flat --seed 9
~~~
