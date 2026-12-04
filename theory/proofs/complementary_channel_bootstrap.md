# A symmetric Hadamard order near every large integer

For each fixed \(\varepsilon>0\) there is a constant \(C_\varepsilon\)
such that every odd integer \(q\ge3\) admits real symmetric Hadamard
matrices of orders \(2^tq\) for all integers
\[
                  t\ge C_\varepsilon(\log q)^\varepsilon .        \tag{1}
\]
In particular, every sufficiently large real \(x\) has a symmetric
Hadamard order \(h\) with
\[
              x<h\le x+\exp(C'_\varepsilon(\log x)^\varepsilon).
                                                                    \tag{2}
\]
The constants and the number of sequences used in the construction
depend on \(\varepsilon\). The theorem leaves open existence at a
prescribed large multiple of four with small 2-adic valuation.

The construction uses a family of binary words whose autocorrelations
cancel. We first build many lengths for such families while keeping
their number of words fixed. Each iteration makes the lengths more
closely spaced and increases the number of words. Only after the last
iteration do we pass to symmetric Hadamard matrices.

## Multiplying the length of a complementary family

Represent a binary word by the polynomial with its signs as coefficients
in increasing order. For a Laurent polynomial \(p\) put
\(p^*(z)=p(z^{-1})\). For matrices the star includes transposition.
Words \(p_1,\ldots,p_s\) are complementary if
\(\sum_i p_i^*p_i=S\), where \(S\) is the sum of their lengths. This
is aperiodic complementarity, an identity of Laurent polynomials.
Families are indexed, and words may repeat.
Let \(\mathcal L_k\) be the set of lengths of \(k\) complementary
binary words of equal positive length.

**Multiplication lemma.** Given any \(s\) complementary words, possibly
of different lengths, put \(D=2^s\). Then
\[
                    L\in\mathcal L_D\quad\Longrightarrow\quad
                    2SL\in\mathcal L_D .                           \tag{3}
\]

Write \(a_i\) for the sum of the lengths before word \(i\). Place the
words on successive intervals of positive odd exponents by taking
\(u_i(z)=z^{2a_i+1}p_i(z^2)\). Their supports partition
\(\{1,3,\ldots,2S-1\}\), and \(\sum u_i^*u_i=S\). Index a square
matrix by \(s\)-bit strings. For \(i=1,\ldots,s\) set
\[
 Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
 \Gamma_i=Z^{\otimes(i-1)}\otimes
     \begin{pmatrix}0&u_i\\u_i^*&0\end{pmatrix}
       \otimes I_2^{\otimes(s-i)} .
\]
These matrices are self-adjoint. Two different ones anticommute
because \(Z\) anticommutes with the off-diagonal factor at the first
of their two indices. Each squares to \(u_i^*u_i I_D\). Thus
\(\Gamma=\sum_i\Gamma_i\) satisfies \(\Gamma^*\Gamma=SI_D\).

Pair each row with the row indexed by its bitwise complement. A
constant matrix \(W\) takes the sum and the difference on each pair,
so \(W^{\mathsf T}W=2I_D\). At a fixed positive odd exponent, only
one \(u_i\) contributes. Exactly one row of each pair has a term, in
one column, with coefficient \(+1\) or \(-1\). At the negative exponent
the other row contributes. Hence every row of \(W\Gamma\) has exactly
one signed coefficient across all columns at each of the \(2S\)
occupied exponents. Define \(K\) by
\[
                  K(z^2)=z^{2S-1} W\Gamma(z).
\]
It has consecutive exponents \(0,\ldots,2S-1\) in its own variable and
\(K^*K=2S I_D\). Given an input vector \(P(z)\) of \(D\) complementary
words of length \(L\), take \(K(z^L)P(z)\). Each output word is a
concatenation of \(2S\) signed input words, and its family's total norm
is \(2S\,P^*P=2SLD\). This proves (3).
[Exact coefficient and Gram replay](../code/clifford_complementary_kernel.py)

## Improving the spacing of the lengths

Say that \(k\) has exponent \(\alpha\), \(0\le\alpha<1\), when for
some \(c>0\) and every sufficiently large real \(x\) there exists
\(g\in\mathcal L_k\) with
\[
            0\le x-g\le x\exp(-c(\log x)^\alpha).                  \tag{4}
\]
Two words have exponent zero. Golay pairs exist at every power of two:
start with the pair of one-letter words and double by concatenating
\((A,B)\) and \((A,-B)\). The largest dyadic length below \(x\), or
equal to \(x\), exceeds \(x/2\). Repetitions of this pair also give
every dyadic length in \(\mathcal L_k\) when \(k\) is even.

**Spacing lemma.** If \(k\) is even and has exponent \(\alpha\), then
\(D=2^{k+2}\) has exponent \(1/(2-\alpha)\).

Take a dyadic Golay pair of length \(2^j\) and a family of \(k\)
words of length \(g\in\mathcal L_k\). Their total norm is constant
\(2^{j+1}+kg\). By (3) the lengths in \(\mathcal L_D\) admit the
multiplier
\[
             2(2^{j+1}+kg)=2^{j+2}
                         \left(1+\frac{kg}{2^{j+1}}\right).       \tag{5}
\]
The dyadic part on the right can be reserved in advance.

For a target \(x\), start with \(J=\lfloor\log_2 x\rfloor\) and
\(u=\log(x/2^J)\). The variable \(u\) is the logarithm of the ratio
still to be supplied. Stop if \(u=0\). Otherwise \(0<u<\log 2\)
and \(h=\log(1/u)>0\). Choose a fixed \(G_0\) large enough for (4).
Choose \(j\ge0\) so that
\[
  G_0/u\ \le\ G=\frac{2^{j+1}(e^u-1)}{k}\ <\ 2G_0/u .
\]
This is possible since successive choices double \(G\).
Enlarge \(G_0\) once to cover \(j=0\) and the full initial range of
\(u\). We have \(j+2=O_k(1+h)\) and \(\log G=h+O_k(1)\), with
constants also depending on (4).

Apply (4) at \(G\) and put \(s=g/G\). Using (5) changes \(u\) to
\(u'=u-\log(1+s(e^u-1))\). Concavity of the logarithm gives
\[
       0\le u'\le (1-s)u\le u\exp(-c(\log G)^\alpha).
\]
If \(u'>0\), its new value of \(h\) exceeds the old one by at least
\(c_1(1+h)^\alpha\) for a fixed \(c_1>0\).

Continue until \(u=0\) or \(h\ge A\). In a range
\(H\le1+h<2H\) there are \(O(1+H^{1-\alpha})\) choices and each
uses \(O(H)\) powers of two from the exponent \(J\). Summing over
dyadic \(H\le2(A+1)\) puts the total exponent used at
\(O((1+A)^{2-\alpha})\). In particular the last choice is charged at
its old value of \(h\), regardless of how far the new value jumps.
Take \(A=c_2(\log x)^{1/(2-\alpha)}\) with \(c_2>0\) small enough that
the total exponent cost is at most \(J\). Start the actual construction
with a complementary family of size \(D\) at dyadic length
\(2^{J-\sum(j+2)}\). Apply the selected multipliers (5) successively.
Its final integer length \(L\le x\) satisfies
\(\log(x/L)\le e^{-A}\), hence \(x-L\le x e^{-A}\), proving the lemma.

Starting at \(\alpha=0\), after \(d-1\) applications the exponent is
\(1-1/d\), for every fixed integer \(d\ge1\). The associated even
number \(k\) is fixed once \(d\) is chosen.

## Passing from length estimates to genuine Hadamard orders

Greedily subtract lengths satisfying (4) from a positive integer \(M\).
Writing \(y\) for the logarithm of the current remainder, the new
logarithm, if defined, is at most \(y-cy^\alpha\). While both
remainders exceed the fixed cutoff, \(y^{1-\alpha}\) falls by at
least \(c(1-\alpha)\) at each step, by concavity. Below the cutoff use
length one. We obtain \(M\) as a sum of \(O_k(1+(\log M)^{1-\alpha})\)
members of \(\mathcal L_k\) for \(M\ge1\).

This also gives short complementary sets at every *exact* length.
For each of the \(s\) summands take its \(k\) words. Choose \(s\)
different columns of a Walsh matrix of order
\(w=2^{\lceil\log_2 s\rceil}\). For every channel \(i\) and Walsh
row \(a\), concatenate word \(i\) from the successive summands,
giving each piece the sign of row \(a\) in its chosen Walsh column.
In the sum of autocorrelations, summing over \(a\) cancels each
cross term between distinct pieces. The remaining terms sum to
\(wkM\) by the complementarity on each piece. Thus every integer
\(M\ge2\) admits a binary aperiodic complementary set of length
\(M\) with at most \(C_\varepsilon(\log M)^\varepsilon\) words, for
every fixed \(\varepsilon>0\). This uses the classical Walsh
concatenation construction. [Feng, Shiue and Xiang](https://doi.org/10.1109/18.746823)

Put \(b=k/2\) and write \((q-1)/2=bM+e\), with \(0\le e<b\).
For each summand of \(M\), group its \(k\) words into \(b\) pairs
and add \(e\) one-letter Golay pairs. The case \(M=0\) only uses these
one-letter pairs. In consecutive intervals, one per pair, the lengths
now sum to \((q-1)/2\). Complementarity is required jointly over
all pairs and holds by construction.

For completeness, place the first member \(U\) of each pair on its
interval and the second \(V\) on the reflected interval in
\(\mathbb Z/(2q)\). Use the two ternary circulants \(U+V\) and
\(z^q(U-V)\). Together with singletons at \(0,q\) they partition all
positions and have reflection-invariant supports. Each pair contributes
\(2(U^*U+V^*V)\). Summing gives total norm \(2q\), including the
singletons. The symmetric sign-coefficient construction then gives a
real symmetric Hadamard matrix of order \(2^{O(1+R)}q\) for \(R\)
intervals. Its proof splits these circulants into their symmetric and
skew parts and uses explicit anticommuting symmetric sign matrices.
Tensoring with symmetric Walsh matrices gives every higher exponent.
[Sign coefficients and proof of the symmetric Gram identity](symmetric_hadamard_orders.md#the-cyclic-construction)

Here \(R\le C_d(1+(\log q)^{1/d})\). Choose \(d\) with
\(1/d\le\varepsilon\) to get (1). For (2), take one dyadic exponent
\(T=\lceil C_\varepsilon(\log(2x))^\varepsilon\rceil\) that works
for all odd parts up to \(2x\). It suffices to prove the assertion
with \(0<\varepsilon<1\), for which \(2^T=o(x)\). The next multiple
of \(2^T\) strictly above \(x\) is at most \(x+2^T\). Its odd part
is at most \(2x\) and its dyadic exponent is at least \(T\). If the
odd part is one, use a Walsh matrix. The same construction works on
the whole dyadic progression within \([x,2x]\).

One can also compare the orders certified by the two sequence
constructions at the *same* dyadic exponent. Fix \(0<\varepsilon<1\).
Choose \(t=\lceil C_\varepsilon(\log(2X))^\varepsilon\rceil\). Every
odd \(q\in[X,2X]\) now gives \(2^tq\). A construction that requires
\((q-1)/2\) to be a sum of \(O(t)\) lengths \(2^a10^b26^c\), with
nonnegative integer exponents, can certify at most \(X^{o(1)}\) such
odd parts. There are only \(O((\log X)^3)\) possible individual
lengths below \(2X\). Even counting all ordered lists with repetitions
gives at most \(\exp(O(t\log\log X))=X^{o(1)}\) possible sums.
This is a comparison with that Golay length rule. Other constructions
may also give matrices at these orders.
[Previous fixed-basis bound](https://aixiv.online/pdf/2611.00465)

The same progression also supplies inputs to Miyamoto's construction
in orders congruent to four modulo eight. Put \(Q=2^t\) with \(t\)
as in the preceding paragraph and take any prime \(X<p\le2X\)
congruent to \(1\bmod Q\). Then (1) gives a Hadamard matrix at
\(p-1\), and Miyamoto gives an ordinary Hadamard matrix at \(4p\).
There are \((1+o(1))X/(\varphi(Q)\log X)\) such primes. The prime
number theorem in this dyadic progression applies on \((X,2X]\)
since \(Q=X^{o(1)}\), and higher prime powers contribute at most
\(O(\sqrt X\log^2 X)\) to the von Mangoldt sum. This counts outputs
of the stated composition. It gives no priority claim at individual
orders. [Miyamoto's construction](https://www.sciencedirect.com/science/article/pii/0097316591900085) ·
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

Only a proportion \(O(1/\log X)\) of these \(4p\) can arise
directly from either Paley construction. That would require
\(kp-1\) to be a prime power for \(k=4\) or \(k=2\), respectively.
For a prime value, write \(p=Qj+1\). The upper-bound sieve for
the two linear forms \(Qj+1\) and \(kQj+k-1\) gives
\(O((X/Q)/\log^2(X/Q))\) choices of \(j\) for each \(k\).
The product of the leading coefficients and the absolute determinant
is \(kQ^3\), a power of two, so the sieve constant is uniform here.
Higher powers account for at most \(O(\sqrt X\log X)\) more values.
Dividing by the prime count above proves the comparison. Other known
constructions may cover individual orders in this family.
[Paley's constructions](https://doi.org/10.1002/sapm1933121311) ·
[Ford's sieve notes, Theorem 2.5](https://ford126.web.illinois.edu/sieve2023.pdf)

For each sufficiently large prescribed \(4\mid n\), choose the order
\(h>n\) from (2) and apply the fixed-margin crop and repair. Its binary energy
is \(O(n^2(h-n))\). Consequently the whole-matrix diffusion with exact
exponential guide at \(\beta=1\), observed at \(T=32\log(n-1)\), gives
with probability at least \(1-(n-1)^{-2}-e^{-(n-1)^2}\) a regular core
of energy at most
\[
                   n^2\exp(C''_\varepsilon(\log n)^\varepsilon).
\]
This improves the uniform upper benchmark for that diffusion. The
rigidity bound that forces a Hadamard matrix at \(n\) is of order \(n\).
[Crop and margin repair](cropped_core.md) · [Finite-time diffusion bound](fixed_margin_diffusion.md#finite-time-denoising-with-exponential-energy-weights)

For orders \(n=2^tq\) in (1), the conclusion about the diffusion
is stronger. Choose any fixed \(\delta>0\), inverse temperature
\(\beta=(\tfrac12\log 2+\delta)n\), and observation time
\(T=8\log(n-1)\). Then the core recovered using the two margins
gives a full Hadamard matrix with probability tending to one.
Indeed (1) supplies an exact core. The Gibbs bound makes the chance
of drawing an imperfect core exponentially small in \(n^2\), and
the margin-constrained decoder recovers the draw with probability
\(1-o(1)\). At the same observation time, counting the labels
affected by each decoding error gives a sharper pair estimate.
A uniformly chosen row or column pair of the decoded square fails
with probability at most
\(O(1/(n\sqrt{\log n}))\), strictly below \(1/(n-1)\) for large
\(n\). At an order outside the proven existence families the
missing step is to bound the mass at zero energy. Increasing the
observation time recovers the draw more accurately.
[Exact-core Gibbs estimate](fixed_margin_diffusion_temperature.md) ·
[Observation time and decoding](fixed_margin_diffusion.md#how-much-observation-time-recovers-the-binary-core)

## Replaying the length choices

From the repository root, use the following command with the desired
odd part and a nonnegative depth. Depth zero uses a dyadic Golay pair;
depth \(d-1\) realizes the construction with exponent \(1/d\) in (1).

~~~sh
python -m theory.code.complementary_channel_lengths --odd-part "$q" --depth "$depth"
~~~

It returns the dyadic seeds, nested multipliers, interval lengths,
and a sufficient exponent as integers. In (5) the implementation uses
\(r=x/L-1\), with \(L\) the current integer length. It chooses the
least \(j\ge0\) for which \(2^{j+1}r^2\ge k\), then recurses at the
integer part of \(2^{j+1}r/k\). This has the same asymptotic estimate:
\(r\asymp u\) on \(0<u\le\log2\), and a dyadic length exceeding
half the real subtarget is available below the fixed cutoff. The floor
loses less than one, absorbed in (4) since \(\alpha<1\).
The loop stops when the next multiplier exceeds the dyadic reserve.
The exponent budget in the spacing proof guarantees that the error
target is reached before this can happen at sufficiently large \(x\).
By default the command returns only the arithmetic certificate. For feasible
odd parts and depths, append `--entry ROW COL` to expand the binary words
and evaluate a zero-based entry at the certificate's sufficient exponent.
The option may be repeated. Add `--verify` to check every cyclic Gram block
before Walsh padding. Both options use the cyclic coefficient lists and
order-16 tensor factors to represent the matrix, so the full sign square
need never be stored. The odd part one gives the one-entry matrix.
[Length planner](../code/complementary_channel_lengths.py) ·
[Literal multiplier and Gram tests](../tests/test_clifford_complementary_kernel.py) ·
[Arithmetic certificate tests](../tests/test_complementary_channel_lengths.py)
