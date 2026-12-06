# Prescribing coefficients of four binary words at prime length

Let \(p\) be a sufficiently large odd prime. Prescribe four odd integers
\(s_i\) with \(\sum_i s_i^2=4p\). Such integers always exist. Apply the
order-four Walsh matrix to an integral four-square representation of \(p\).
Each resulting entry is odd and the matrix multiplies the squared norm by four.
For a sign word on \(\mathbb F_p\), write \(F(X)=\sum_{x=0}^{p-1}f(x)X^x\).
The coefficients we prescribe are those of \(F(1+T)\) in \(\mathbb F_p[T]\).
The coefficient of degree zero is prescribed as an *integer* word sum.

* For each fixed \(0<c<1\), one can prescribe **all four words' coefficients
  of degrees \(1,\ldots,\lfloor c\sqrt p\rfloor\)** arbitrarily and retain
  the four exact integer sums. With probability tending to one under the
  resulting uniform law, every nonzero summed periodic correlation has
  absolute value \(O(\sqrt{p\log p})\).
* For an absolute \(c_0>0\), the same arbitrary prescriptions through
  \(d=\lfloor c_0\sqrt p\rfloor\), sums and magnitude bound are compatible
  with making the correlations **identically zero** for cyclic distances
  at least \(p/4+O(1)\). The interval placement used here forces a nonzero
  correlation at every distance below \(p/4-O(1)\).
* A different choice makes only \(O(b+p/b)\) displacements available for
  nonzero correlations, for dyadic \(C\sqrt p\le b\le p/16\), while
  prescribing all four words' coefficients through \(d\le c_1 b/\sqrt p\)
  and retaining their sums. For example, \(b\asymp p/\log p\) permits
  order \(\sqrt p/\log p\) coefficients per word, with at most
  \(O(p/\log p)\) nonzero displacements. This construction has a compulsory
  correlation of order \(p\) when \(b=o(p)\).

All three statements concern the **same four words** within each assertion.
The constants \(C,c_1\) in the third are absolute. Big-O constants in the
first may depend on \(c\). Choosing zero for the prescribed coefficients
gives the following exact test for an ordinary Hadamard matrix.

## When a finite-field test proves ordinary orthogonality

Set \(F^*(X)=F(X^{-1})\) and \(R=\sum_i F_iF_i^*\) in the cyclic group
ring. Its integer coefficient \(R(t)\) is the summed periodic correlation
at \(t\), with \(R(0)=4p\). Over \(\mathbb F_p\) the entire group ring is
\(\mathbb F_p[T]/(T^p)\) under \(X=1+T\). If each
\(F_i(1+T)\equiv s_i\bmod T^{d+1}\), then \(R\equiv0\bmod T^{d+1}\).
Inversion sends \(T\) to \(-T/(1+T)\), and \(\sum s_i^2=4p\).

Every \(R(t)\) is a multiple of four. The number of unequal signs between
a word and a translate is even, so each of the four individual correlations
is \(p\bmod4\). If \(R(t)\equiv0\bmod p\), the only possible integer values
are \(0,4p,-4p\). The last is impossible because translating repeatedly
around an odd cycle cannot negate a sign at every step. With congruences
at all lags, even the positive extreme at a nonzero lag is excluded by
\(\sum_tR(t)=\sum_i s_i^2=4p\). Thus **full precision on \(R\)** gives the
ordinary complementary-word identity, and the Goethals–Seidel array gives
\(H(4p)\). The same saturation argument holds at every odd length \(m\)
with congruences modulo \(m\) and exact squared margin \(4m\).
[Goethals–Seidel array](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

Even partial precision on \(R\) suffices if its integer defect has sufficiently
small support. Vanishing through degree \(d\) gives
\(\sum_t t^jR(t)=0\bmod p\) for \(0\le j\le d\), since the binomial
polynomials \(\binom{x}{j}\) are triangular in the powers \(x^j\) for
\(j<p\). Suppose only \(k\le\lfloor d/2\rfloor+1\) inverse pairs of nonzero
lags have nonzero integer correlations. The even powers through \(2k-2\)
give \(k\) homogeneous equations on their coefficients modulo \(p\):
the common factor two comes from \(R(t)=R(-t)\), and \(R(0)=0\bmod p\).
The nodes \(t^2\) for these pairs are distinct, so the Vandermonde matrix
is invertible. The integer saturation argument now applies.

Full precision on the four *individual* words is a different requirement.
In fact, asking a sign word of an admissible sum \(s_i\) to have every
positive-degree coefficient zero through \((p-1)/2\) already fails.
Let \(D\) be its negative sites away from zero. For
\(1\le j\le(p-1)/2\), the identity
\(\sum_{x\in\mathbb F_p^\times}x^j=0\) turns the prescribed zero moments into
\(\sum_{x\in D}x^j=0\), and gives the same for its complement in
\(\mathbb F_p^\times\). Both sets are nonempty because \(|s_i|\le2\sqrt p\).
The smaller has size \(h\le(p-1)/2\). Its first \(h\) zero power sums would
force its \(h\)-th elementary symmetric function to vanish by Newton's
identities, although that function is the product of its nonzero elements.
Any extension using such high precision must allow nonconstant individual
coefficients whose contributions cancel in the sum of norms.

## Exact word sums and polynomial moments

Choose independent fair signs \(\epsilon_x\) on the full field. Prescribing
the positive-degree coefficients through \(d<p\) is equivalent to
prescribing \(J_j=\sum_x\epsilon_x x^j\) in \(\mathbb F_p\) for
\(1\le j\le d\), by the same triangular change of basis with zero constant
terms. Write \(e_p(y)=\exp(2\pi i y/p)\). For a nonzero Fourier test on
these \(d\) moments, put \(P(x)=\sum_{j=1}^d a_jx^j\). At any real
\(\theta\), independence and the arithmetic-geometric mean give
\[
 \left|\prod_x\cos(\theta+2\pi P(x)/p)\right|
 \le \left(\frac12+\frac1{2p}\left|\sum_x e_p(2P(x))\right|\right)^{p/2}
 \le \left(\frac{1+c}{2}\right)^{p/2}.
\]
The last inequality is Weil's bound \((\deg P-1)\sqrt p\) for the
nontrivial additive character. Its hypothesis holds since \(1\le\deg P<p\).
[Weil bound, Theorem 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10941333/)

Integrating against \(e^{-is\theta}\) imposes the exact integer sum
\(S=\sum_x\epsilon_x=s\). Fourier inversion on the moments gives, uniformly
in \(a\in\mathbb F_p^d\) and \(s\),
\[
 \Pr(J=a,S=s)=p^{-d}\Pr(S=s)+O(e^{-\gamma p})                    \tag{1}
\]
for \(\gamma>0\) depending on \(c\). For admissible \(s\) with
\(|s|\le2\sqrt p\), the binomial formula gives \(\Pr(S=s)\gg p^{-1/2}\).
Since \(d\log p=o(p)\), (1) is positive. Apply it independently to the
four words.

We will also need (1) after fixing signs on at most \(O(\log p)\) specified
sites. If \(k\) signs have been fixed, the sum of \(\cos^2\) on the free
sites is at most its old bound \(p(1+c)/2\); its average is still less
than a fixed constant below one. The same proof gives an exponential
error before dividing by the exact-sum probability. Every marginal law
on \(O(\log p)\) signs, after conditioning on both the sum and the moments,
therefore differs from the marginal under the sum alone by at most
\(\exp(-\gamma' p)\) in total variation. Indeed the denominator in (1)
is \(\gg p^{-d-1/2}\). Summing over the \(2^{O(\log p)}\) possible sign
patterns preserves an exponential error. This holds uniformly in their
locations and in the specified moment vector.

Here is how that local comparison controls every lag. Under the sums alone,
each word independently has the law of a uniform permutation of fixed signs.
For \(t\ne0\), its mean correlation is \((s_i^2-p)/(p-1)\). The four
means sum to zero. A transposition changes one word's correlation by at
most eight, since at most four directed products change sign. In the
permutation exposure martingale, alternate choices at one position are
coupled by transposing two unexposed values. Bounded differences over
\(4p\) exposures gives a tail \(2\exp(-u^2/(C_2p))\) at a fixed lag,
and hence a \(2k\)-th absolute moment at most \((C_3pk)^k\) by integration.
Expand \(R(t)^{2k}\). There are \((4p)^{2k}\) terms and each depends on
at most \(4k\) signs. Taking \(k=\lceil\log p\rceil\), the marginal
comparison changes this moment by at most \((4p)^{2k}e^{-\gamma'p}=o(1)\).
Markov's inequality at \(A\sqrt{p\log p}\), with a sufficiently large
absolute \(A\), followed by a union bound over \(t\), proves the asserted
simultaneous magnitude bound with probability tending to one.

## Combining the moments with an interval of exact correlations

Change the signs of the four target sums, and the corresponding target
coefficients, so that every sum is \(1\bmod4\). For the symmetric Walsh
matrix \(W_4\), the vector \(z=W_4s/4\) is integral, satisfies
\(\sum z_j^2=p\) and has entries of absolute value at most \(\sqrt p\).
Partition the cycle into four consecutive intervals \(I_j\), of lengths
\(N_j=p/4+O(1)\) with \(N_j\equiv z_j\bmod2\). Round the first three
lengths and take the remainder; the last parity follows from
\(\sum z_j\equiv\sum z_j^2\equiv p\bmod2\). In interval \(j\) take each
four-sign column to be a free sign times column \(j\) of \(W_4\). Its
free signs must sum to \(z_j\). Two positions in distinct intervals
contribute zero at their mutual lag; two positions in the same interval
are at cyclic distance at most \(\max_jN_j-1\). This proves the asserted
terminal interval of exact zeros. Walsh inversion also gives the required
higher moments of the free signs on each individual interval.
[Earlier exact-lag interval construction](singleton_wrap_correlations.md#the-entire-upper-half-of-the-shifts-with-prescribed-sums)

This particular placement also fixes the parity of the number of terms at a
short lag. For \(1\le t\le\min_j N_j\), there are exactly
\(\sum_j(N_j-t)=p-4t\) same-interval pairs at displacement \(t\).
This number is odd. Each contributes \(4\) or \(-4\) and every other
pair contributes zero, so \(R(t)\equiv4\bmod8\). The terminal zeros and
uniform magnitude control therefore coexist with compulsory short-lag
failures in this construction.

For clarity, the Fourier estimate on each interval still holds after
arbitrary fixings at \(O(\log p)\) sites. For \(\deg P\ge2\), take a
translate of \(w=1_U*1_{-U}/|U|\) supported inside the interval, where
\(U\) consists of \(\lfloor N_j/2\rfloor\) consecutive residues.
Then \(0\le w\le1\), \(\sum w=|U|\), and its normalized Fourier
coefficients have absolute sum one: before translation these coefficients
are nonnegative and sum to \(w(0)=1\). Each linear twist of \(2P\)
still has degree \(\deg P\). Thus
\[
 \sum_{x\in I_j}\sin^2(\theta+2\pi P(x)/p)
       \ \ge\ \tfrac12\bigl(|U|-(d-1)\sqrt p\bigr)\gg p
\]
when \(d\le c_0\sqrt p\) for a sufficiently small absolute \(c_0\).
For linear \(P\), its values on the interval are distinct. The proportion
of field residues with \(\sin^2(\theta+2\pi y/p)\le\delta\) is
\(O(\sqrt\delta+1/p)\) uniformly in \(\theta\): the corresponding arcs
have that total length. Choose fixed \(\delta\) so at most \(p/10\)
residues lie there. This again supplies a lower bound of order \(p\).
Removing \(O(\log p)\) summands preserves either bound. The inequality
\(|\cos u|\le\exp(-\sin^2u/2)\) now gives the same exponential Fourier
bound as in (1). Each prescribed interval sum has mass \(\gg p^{-1/2}\).

Under just the interval sums, distinct signs of interval \(j\) have
expected product \((z_j^2-N_j)/(N_j(N_j-1))=O(1/p)\). Hence the
mean of \(R(t)\) is \(O(1)\) uniformly at nonzero lags. Transpositions
still change \(R(t)\) by at most an absolute constant, as a same-interval
dot product is four times a sign product. The preceding moment proof
applied to these four permutations gives the same \(O(\sqrt{p\log p})\)
bound after the coefficient prescriptions. Undo the initial sign changes.

## Prescribing coefficients with a sublinear set of possible failed lags

For \(C\sqrt p\le b\le p/16\) dyadic use the
[alternating Golay blocks and repeated reserve](alternating_bulk_pair_probability.md#prescribing-four-sequence-sums).
The construction first changes word signs so target sums in the pairs
\((1,2),(3,4)\) are opposites modulo four, which can be undone at the end.
At each word the resulting polynomial has the form
\[
                  F(X)=A(X)+X^a(1+X^b)\,U(X).                    \tag{2}
\]
Here \(A\) is fixed and \(U\) is any length-\(b\) sign word with prescribed
integer sum \(u\), \(|u|\le\sqrt p+1\), \(u\equiv b\bmod2\).
The four reserves may be chosen independently. The bulk has an even
number \(L\) of alternating copies of a length-\(b\) Golay pair, using
four columns of the form \((P,P,Q,Q)\). It is followed by two copies
of the reserve and fewer than \(2b+2\) final columns perpendicular to
every bulk column. The bulk autocorrelation is supported on multiples
of \(b\); its cross term with the reserve telescopes to its two ends.
Including the remaining \(O(b)\) lags and their negatives gives
\(O(b+p/b)\) possible nonzero cyclic displacements, uniformly in \(U\).

For \(d\le c_1 b/\sqrt p\), the interval Fourier proof above gives a
bound \(e^{-\gamma_1 b}\) for every test of degree **at least two**
on the moments of \(U\), still uniformly in the exact-sum angle.
Indeed the triangular weight now has mass \(\lfloor b/2\rfloor\).
Linear tests need not obey this bound on a short interval. Write
\(J_1,\ldots,J_d\) for its power moments, and keep the linear tests
in Fourier inversion. For fixed \(v\) and any \(w\in\mathbb F_p^{d-1}\),
\[
 \Pr(S=u,J_1=v,(J_2,\ldots,J_d)=w)
   =p^{-(d-1)}\Pr(S=u,J_1=v)+O(e^{-\gamma_1 b}).                 \tag{3}
\]
The estimate remains true when \(w\) is an arbitrary function of \(v\).
Sum (3) over \(v\). The binomial formula, or Stirling's bounds for
\(|u|/b\le1/2\), gives
\(\Pr(S=u)\gg b^{-1/2}\exp(-C_4 u^2/b)\).
As \(b\ge C\sqrt p\), we have \(u^2/b\le (1+o(1))b/C^2\).
Taking \(C\) sufficiently large and using \(d\log p=o(b)\) makes the
main term larger than the total error \(O(p e^{-\gamma_1 b})\).

It remains to choose \(w(v)\). In (2) the multiplier of \(U\) has
constant coefficient two at \(X=1\), so it is invertible modulo
\(T^{d+1}\). Once \(J_1=v\) and \(S=u\) are given, the first coefficient
of the complete \(F(1+T)\) is an explicitly determined \(h\).
To attain any prescribed first coefficient \(h'\), translate the entire
word by \(k=(h'-h)/s_i\bmod p\); its polynomial is now \(X^kF(X)\).
Here \(s_i\ne0\bmod p\) since \(s_i\) is odd and \(|s_i|\le2\sqrt p<p\).
The constant and linear terms now agree. Invert \(X^{k+a}(1+X^b)\)
to obtain the required remaining coefficients of \(U\), hence \(w(v)\).
Equation (3) realizes this choice. For \(d=1\) the translation alone
does the job. Each of the four independent translations preserves its
entire autocorrelation, so all the lag support bounds survive.

The [earlier folded-moment theorem](cyclic_pair_character_gap.md)
uses the same arrangement of signs to prescribe weighted sums of the
**combined correlations** at a separate prime greater than \(8p\).
Here the prescribed data are linear in each word, use the characteristic
of its own cycle, and persist for any specified individual coefficient
vectors. Both arguments leave a gap between the guaranteed number of
possible failures and the number that the Vandermonde test can clear.
The repeated bulk itself actually forces nonzero correlations:
at displacement \(5b\) its dot product is \(-4b(L-5)\), which the
reserve cannot change. In particular this subclass cannot contain a
Hadamard quadruple. The unrestricted coefficient test and the first
probability law do allow other arrangements.
[Exact bulk obstruction](alternating_bulk_pair_probability.md#a-surviving-displacement-and-full-rank)

A simpler repetition using only two independent Golay blocks in
perpendicular two-dimensional subspaces has a separate arithmetic
restriction. If their lengths are \(g_1,g_2\) and the sums of their
repetition signs are \(x,y\), their total power at one is
\(4(g_1x^2+g_2y^2)\). For any fixed finite set of primes supporting the
two lengths, take a prime \(p\equiv-1\bmod 8\prod_{\ell\ {\rm odd}}\ell\),
where the product runs over the odd primes in that set. Quadratic
reciprocity gives \((\ell/p)=1\) for each such \(\ell\), as well as
\((2/p)=1\), whereas \((-1/p)=-1\). Thus
\(g_1x^2+g_2y^2\equiv0\bmod p\) forces \(p\mid x,y\), precluding
\(g_1x^2+g_2y^2=p\). The repeated four-channel reserve in (2) supplies
the independent integer sums that this two-block choice lacks.

[Finite checks of coefficient interpolation and integer recovery](../tests/test_cyclic_prime_moments.py)
