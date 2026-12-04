# Testing a quaternary source for order 2396

A \(BH(1198,4)\) would give a real Hadamard matrix of order 2396 by the
usual two-dimensional quaternary transfer. The other nontrivial source
dimensions in the repository's dense block-transfer model have already
been excluded. We tried to build the surviving quaternary input using
two circulant blocks. The live real four-row quotient campaign searches
a different class. [Scalar-transfer proof](HADAMARD_SCALAR_TRANSFER.md) ·
[Real source campaign](CONTINUOUS_QUOTIENT_CAMPAIGN.md)

Let \(p=599\). For a word \(f:\mathbb F_p\to\{1,i,-1,-i\}\), write
\[
    C_f(d)=\sum_x f(x+d)\overline{f(x)}.
\]
If \(C_f(d)+C_g(d)=0\) at every nonzero shift, the circulants \(A,B\)
of \(f,g\) give a quaternary Hadamard matrix
\(\left(\begin{smallmatrix}A&B\\-B^*&A^*\end{smallmatrix}\right)\).
Indeed \(AA^*+BB^*=2pI\) and the circulants commute. At zero frequency
this demands \(s_f+s_g=1198\), where \(s_f=|\sum_x f(x)|^2\). Each
\(s_f\) is an odd sum of two integer squares.

A Kronecker factorization within the quaternary alphabet cannot supply
this input either. The only nontrivial dimensions are \(1198=2\cdot599\).
For two distinct rows of a \(BH(599,4)\) the inner product would be a
vanishing sum of 599 Gaussian units. Zero real and imaginary parts force
the terms to occur in opposing pairs, giving even length. For an ordinary
real Kronecker product the only dimension splits of 2396 are
\(2\cdot1198\) and \(4\cdot599\); neither 1198 nor 599 is an admissible
real Hadamard order.

## Multiplier test

Suppose a word is invariant under an affine multiplier of order
\(k>2\) with nonidentity linear part. Translate its fixed point to zero
and multiply the word by a fourth root to make its value there one.
All other orbits have size \(k\). Its Gaussian sum \(a+ib\) thus
has \(a\equiv1,\ b\equiv0\pmod k\), with \(a+b\) odd. The only
possible orders \(k>2\) are \(13,23,26,46,299,598\). Enumerating
\(|a|,|b|\le34\) gives the following necessary norms.

| Multiplier order | Possible \(s_f<1198\) |
| --- | --- |
| 13 | 1, 313, 365, 625, 677, 729 |
| 23 | 1, 1013, 1105 |
| 26 | 1, 625, 677, 729 |
| 46, 299, 598 | 1 |

No two table entries sum to 1198, including pairs from different rows
of the table. Hence the two sequences of a solution cannot both have
a multiplier of order greater than two. This argument does allow their
multipliers and their centers to differ.

## All lookups of three translated quadratic characters

Define \(L(x)=1\) at zero and at nonzero squares and \(L(x)=-1\)
at nonsquares. For every \(t\ne0,1\) and every map
\(F:\{1,-1\}^3\to\{1,i,-1,-i\}\), test the word
\[
                   f(x)=F\big(L(x),L(x-1),L(x-t)\big).
\]
The other word can use a different \(t\), a different \(F\), and its
own affine coordinate change. This covers arbitrary triples of distinct
translates of \(L\). In fact, one can order the first two offsets so
their difference is a square since \(-1\) is a nonsquare modulo 599.
A translation and dilation by that square normalize the offsets while
preserving the convention at zero. Reordering the three inputs merely
changes the lookup rule. Output negations, quarter turns and complex
conjugations are also covered.

There are 597 spacings and \(4^7=16{,}384\) rules after fixing one
value of \(F\) by an overall phase. Of the **9,781,248** recipes,
**197,073** at 486 spacings have a zero-frequency norm that could pair
with an unrestricted quaternary word. For these, put \(r_d=\Re C_f(d)\),
\(j_d=\Im C_f(d)\), and record
\[
   \left(s_f,\ \sum_{d=1}^{299}r_d^2,\ \sum_{d=1}^{299}j_d^2,\
                     \sum_{d=1}^{299}r_d^3\right).
\]
Each real summand is unchanged on replacing \(d\) by \(-d\), including
\(j_d^2\). Affine relabelings of a word preserve these sums since their
linear parts permute the pairs \(\{d,-d\}\). Complementary words must
have complementary first components summing to 1198, equal second and
third components, and opposite fourth components. Across **33,311**
distinct signatures, **zero pairs** meet these conditions.

For each shift the program counts how often each of the 64 ordered
pairs of input patterns occurs, then multiplies those counts by the
Gaussian units specified by the lookup. All operations in the replay
are integer. Each autocorrelation component has absolute value at
most 599 and the largest possible absolute sum of cubes is bounded by
\(299\cdot599^3<2^{36}\), within the chosen signed 64-bit arithmetic.
From the repository root run

~~~sh
.venv/bin/python -m search.code.quaternary_golay_599
~~~

This finite exclusion leaves general periodic quaternary Golay pairs of
length 599, other \(BH(1198,4)\) constructions, and ordinary order 2396
open. [Replay](../code/quaternary_golay_599.py)
