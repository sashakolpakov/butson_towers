# Recovering a sign word from imperfect Paley scores

Fix a prime \(p\equiv3\pmod4\), let \(b=p+1\), and put \(h=(p-1)/2\).
Use the normalized Paley matrix with positive border and finite block
\(H_{ij}=\chi(i-j)-\mathbf1_{i=j}\). Take any retained row labels,
with \(m\) of them finite, and prescribe integer target scores \(u_i\)
on those rows. Suppose a sign baseline \(r\) of length \(b\) and two
nonnegative integer error budgets \(e,t\) are given. If
\[
                        2(e+t)<m-h ,
\]
there is at most one sign word within \(e\) changes of \(r\) whose
scores disagree with at most \(t\) targets. The algorithm recovers
that word or certifies its absence. The budgets include the infinity
coordinate or score when present. Arbitrary omitted rows and independent
retained-row orderings are allowed. Undo retained-row sign changes
in the targets before decoding.
[Implementation](../code/paley_score_decoder.py) ·
[Exact tests](../tests/test_paley_score_decoder.py)

## Two polynomial calculations and a check over the integers

For a putative word \(z\), form over \(\mathbb F_p\)
\[
              F(X)=z_\infty+\sum_{j=0}^{p-1} z_j(X-j)^h .
\]
Euler's criterion, including the zero at \(i=j\), gives
\(F(i)=(Hz)_i+z_i\) in the field. The available evaluations
\(u_i+r_i\) disagree with \(F(i)\) at no more than \(e+t\)
retained finite labels. Two degree-at-most-\(h\) polynomials fitting
the budget would agree at more than \(h\) points. To recover the
polynomial let \(s=e+t\), take \(h+2s+1\) of these evaluations, and
solve the polynomial error-locator equation. A locator vanishing on
the erroneous points has degree at most \(s\); multiplying by it
turns the evaluations into a polynomial of degree at most \(h+s\).
The implementation uses polynomial Euclid on the interpolation
polynomial and the product of the sample point factors. At the first
remainder of degree at most \(h+s\), its companion multiplier has
degree at most \(s\), by the Euclidean degree recurrence. For a true
locator \(\Lambda\), the product of \(\Lambda\) with this remainder
minus \(\Lambda\) times the multiplier times \(F\) vanishes on all
\(h+2s+1\) points and has degree at most \(h+2s\). Hence the quotient
is exactly \(F\). Nonzero remainders on division and invalid degrees
are rejected. [Welch–Berlekamp decoding](https://web.stanford.edu/class/cs250/lectureNotes/Lecture5-compressed.pdf#page=2)

The coefficients at degrees \(h-k\), for \(0\le k<2e\), now give
\(\sum_j z_j j^k\) after division by \((-1)^k\binom hk\). These
coefficients have positive degree since \(2e\le h\); indeed
\(m\le p=2h+1\). Subtract the known baseline moments. The result
is a sum of at most \(e\) streams \((z_j-r_j)j^k\), one at each
changed finite position. The monic shortest recurrence has characteristic
polynomial \(\prod_{j:z_j\ne r_j}(X-j)\), including a possible root
at zero with \(0^0=1\). To see uniqueness, a competing recurrence of
degree at most the actual number of changes must annihilate all those
roots, by the Vandermonde system on the first consecutive moments of
its residual. The available \(2e\) moments suffice. The code recovers
this recurrence by the Berlekamp–Massey algorithm and flips exactly
its roots in the baseline. The constant coefficient of \(F\) then
recovers the infinity bit. Finally it checks the Hamming distance
and every retained score over the integers. Thus even an erroneous
target congruent to the correct one modulo \(p\) counts against the
score budget. The elementary implementation uses \(O(p^2)\) field
operations and \(O(p)\) working field elements.
[Syndrome and locator calculation](https://flintlib.org/doc/tutorials/algebra/reed-solomon.html)

## An exact mixed-row test at every sufficiently large width

Let \(B\) retain \(a\) signed Paley rows, \(n=a+b\), and \(d=b-a\).
For a sign head \(c\) and an order-\(a\) Hadamard matrix \(A\), the
prescribed row equation has target \(u=-Ac\). Use the physical row
orientations in \(v=B^{\mathsf T}u/b\) and take \(r=\operatorname{sgn}v\),
with sign \(+1\) at zero. If \(Bz=u\), then \(v\) is the orthogonal
projection of \(z\) onto the row space of \(B\). Consequently
\[
       \|z-v\|^2=b-\|u\|^2/b=b-a^2/b=nd/b.
\]
A sign disagreement with \(r\) costs at least one in this squared
distance. The projected baseline therefore works without guessing
an input word. Take \(e=\lfloor nd/b\rfloor\), \(t=0\). At every
sufficiently large multiple of four one can choose the upper prime
Paley split with \(d=O(n^{21/40})\), so the decoding inequality
holds for every choice of retained rows. The same argument applies
when \(a/b\) stays above \((\sqrt{21}-1)/4\) by a fixed margin.
This constant follows from \(2(1-(a/b)^2)<a/b-1/2\).
Applying the test to all lower rows gives the unique candidate for
the whole corner for this exterior, or proves that one of the rows
already excludes it. Checking the full integer Gram decides the
exterior. The choice of a compatible exterior at every order is
still open.
[Order selection and mixed Gram tests](mixed_paley_rounding.md) ·
[Earlier interval-lattice decoder](two_sided_paley_panel.md)

There is also a test without a given baseline for approximate scores.
If \(\|Bz-u\|_2\le w\), then
\[
   \|z-v\|^2=nd/b-2\langle Bz-u,u\rangle/b
                     \le nd/b+2aw/b .
\]
Use the floor of this upper bound for \(e\), and the prescribed
number of inconsistent scores for \(t\). Whenever the decoding
inequality holds, the algorithm finds every word meeting these
conditions (at most one), after checking the norm of its residual.
In particular \(t+w=o(b)\) is within the radius at the near-half
split. This tests approximate mixed equations on the actual signs.
Passing a row test alone leaves the other rows and the full Gram to
be checked.
