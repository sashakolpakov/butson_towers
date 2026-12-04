# Completing three aperiodic sign words

Fix three words of length \(m\) with entries in \(\{-1,1\}\). One can
list every fourth sign word for which the four **aperiodic**
autocorrelations sum to zero at all nonzero shifts, in deterministic
time polynomial in \(m\). Up to negating the fourth word, there are
at most \(m^{\log 2/(2\log\theta)}\) candidates, where \(\theta\) is
the real root greater than one of \(x^3-x-1\). The exponent is about
1.2325. At odd length a binary linear system also gives the exact
number of completions without enumerating them.

The three input words are fixed. Finding a triple that admits a
completion at every desired length is a separate existence question.
A successful quadruple gives a real Hadamard matrix of order \(4m\).
Reducing its identity modulo \(x^m-1\) adds the two aperiodic
correlations at each nonzero cyclic lag. The resulting four sign
circulants have Gram sum \(4mI\), as required by the Goethals–Seidel array.
A cyclic complement may cancel a pair of end effects after wraparound;
the test here requires both aperiodic coefficients to vanish.

## Choosing the reciprocal factors

Write \(P_i(x)=\sum_{j=0}^{m-1}p_{ij}x^j\) for the given words and
\(P^*(x)=P(x^{-1})\). For \(n=m-1\) form the ordinary polynomial
\[
 H(x)=x^n\left(4m-\sum_{i=1}^3 P_i(x)P_i^*(x)\right).
\]
The coefficient of \(x^n\) is \(m\). At \(m=1\) the unique fourth word
up to sign is \((1)\). For \(m>1\), both end coefficients of \(H\)
equal \(\epsilon=-\sum_i p_{i0}p_{in}\). A completion has
\(\epsilon\in\{-1,1\}\), its product of end signs. Reject the triple
if this fails. Set \(F=\epsilon H\), which is monic of degree \(2n\)
with constant coefficient one.

For a monic polynomial \(f\) with constant term \(f(0)=\pm1\),
let \(f^\#(x)=f(0)x^{\deg f}f(x^{-1})\) be its monic reciprocal.
Negating a word if necessary, normalize its last sign to \(+1\),
so that its polynomial \(D\) is monic. A completion must satisfy
\(D D^\#=F\) and \(D(0)=\epsilon\).

Factor \(F\) into monic irreducibles over \(\mathbb Z\). All constant
terms are units and \(F^\#=F\). Each self-reciprocal factor must
occur to even multiplicity \(2h\); put exactly \(h\) copies in
\(D\). Each distinct pair \(f_i,f_i^\#\) occurs to the same
multiplicity \(e_i\) on both sides of the pair. Put \(k_i\) copies
of \(f_i\) and \(e_i-k_i\) copies of \(f_i^\#\) in \(D\), for
\(0\le k_i\le e_i\). Unique factorization gives every candidate
exactly once. Reciprocal-factor allocation for words with a specified
aperiodic autocorrelation also appears in the classification of
Katz, Rahman and Ward. [Theorem 1.1](https://arxiv.org/pdf/2308.07467#page=5)

Every allocation has degree \(n\). Its middle coefficient identity is
\[
       D(0)\sum_{j=0}^n D_j^2=[x^n]D D^\#=\epsilon m .
\]
Consequently \(D(0)=\epsilon\) and \(\sum D_j^2=m\) for every
allocation, even one with zero coefficients. The allocation is a sign
word exactly when its \(m\) coefficients are all odd. Keeping these
allocations gives precisely the solutions, since then
\(x^n D D^*=H\). The normalized reversal \(D^\#\) remains in the list
whenever it differs from \(D\).

Rational coefficients introduce no extra polynomial norm factors
once \(|\epsilon|=1\). Write a rational factor as \(dV\) with
\(d\in\mathbb Q\) and \(V\) primitive integral with nonzero endpoints.
Then \(H\) equals \(d^2\) times the product of \(V\) and its reversal.
The latter product is primitive by Gauss's lemma and \(H\) is primitive
by its end coefficient. Hence \(d=\pm1\). The parity test above still
determines which integral factors are sign words.

## How many allocations are there?

For monic \(f\), its Mahler measure is the product of
\(\max(1,|\alpha|)\) over its roots with multiplicities. It is
multiplicative and is unchanged under monic reciprocation for the
polynomials above. Smyth's theorem gives \(M(f)\ge\theta\) for every
nonreciprocal monic irreducible integral polynomial here.
[Smyth, *On the product of the conjugates outside the unit circle of an algebraic integer*](https://doi.org/10.1112/blms/3.2.169)

If the self-reciprocal multiplicities pass the evenness test, choose
any allocation \(D\). Jensen's formula and the geometric-to-quadratic
mean inequality on the unit circle give
\(M(D)\le(\sum D_j^2)^{1/2}=\sqrt m\) by Parseval. Since each
pair contributes exactly \(e_i\) nonreciprocal factors to \(D\),
\[
     \theta^{\sum_i e_i}\le M(D)\le\sqrt m,\qquad
     \prod_i(e_i+1)\le2^{\sum_i e_i}\le m^{\log 2/(2\log\theta)}.
\]
If the multiplicities fail, there are no candidates.

The input polynomial has degree \(2m-2\) and coefficients bounded
by \(3m\) in absolute value. Factoring it over the rationals and
recovering its monic integral factors takes deterministic polynomial
bit time by the Lenstra–Lenstra–Lovász algorithm. All partial products
used to form a candidate are monic divisors of \(F\); their coefficient
magnitudes are at most \(2^{2m}M(F)\), by bounding elementary symmetric
functions of their roots. After the multiplicity test, \(M(F)=M(D)^2\le m\).
Thus each multiplication and final coefficient test uses polynomially
many bit operations. Together with the allocation bound, this proves
the complexity claim for the full list.
[Lenstra, Lenstra and Lovász, *Factoring polynomials with rational coefficients*](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

## Odd length and a binary linear system

Suppose \(m>1\) is odd. Write \(J_m=1+x+\cdots+x^{m-1}\) over
\(\mathbb F_2\), and denote coefficient reduction by a bar.
Each input reduces to \(J_m\), so \(\bar F=J_m^2\).
The polynomial \(x^m-1\) is squarefree in characteristic two,
and hence so is its factor \(J_m\). Every candidate divides \(F\);
therefore each irreducible \(q\mid J_m\) occurs in \(\bar D\) with
multiplicity zero, one or two. The condition \(\bar D=J_m\) is
equivalent to requiring odd multiplicity for every such \(q\).

Let \(S\) be the fixed product of the self-reciprocal factors allocated
to \(D\). For any \(q\mid J_m\) denote its multiplicity in a polynomial
over \(\mathbb F_2\) by \(v_q\). The equation on the exponent parities is
\[
 v_q(\bar S)+\sum_i\big[
       k_i v_q(\bar f_i)+(e_i-k_i)v_q(\overline{f_i^\#})\big]
                          =1\pmod2 .
\]
Solve these equations over \(\mathbb F_2\). Every parity choice
can be realized by an integer allocation, taking \(k_i=0\) or 1.
For a solution, the middle coefficient identity now forces all
the coefficients of that allocation to be signs. This decides
existence after polynomial factorization and binary linear algebra.
Factoring \(J_m\) over the fixed field \(\mathbb F_2\) also takes
deterministic polynomial time. [Berlekamp, *Factoring polynomials over finite fields*](https://doi.org/10.1002/j.1538-7305.1967.tb03174.x)

In fact every consistent parity vector gives exactly one completion.
Since \(\bar F=J_m^2\) and each \(\bar f_i\) has positive degree,
\(e_i\le2\). If \(e_i=2\), each irreducible dividing \(\bar f_i\)
already occurs twice in \(\bar F\), so it occurs once in \(\bar f_i\)
and nowhere in the reductions of the other integer factors. Its
multiplicity in \(\bar D\) is exactly \(k_i\), forcing \(k_i=1\).
For \(e_i=1\) the parity already determines the exponent.
Thus a consistent system of nullity \(r\) gives \(2^r\) normalized
fourth words.

## Exact replay

The [solver](../code/aperiodic_fourth_word.py) enumerates reciprocal
allocations using SymPy's exact factorization backend and checks each
returned word by direct integer aperiodic correlation. The theoretical
bit bound above applies with a polynomial-time factorization routine.
Run the [tests](../tests/test_aperiodic_fourth_word.py) from the
repository root.

~~~sh
.venv/bin/python -m pytest -q theory/tests/test_aperiodic_fourth_word.py
~~~

The replay compares all outputs against exhaustive sign enumeration
through length five, using input permutations and global sign changes
to avoid repeating equivalent triples. It also checks a length-sixteen
triple with four distinct completions and a length-five triple that
has a cyclic completion but none under aperiodic correlation.
