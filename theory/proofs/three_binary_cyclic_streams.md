# Three binary circulants and the fourth norm

For every sufficiently large length \(m\), three real sign words on
\(C_m\) can be completed by one real word to give a Goethals–Seidel
square with Gram \(4mI\). One can prescribe all four ordinary sums
as the Walsh transform of any integral four-square vector for \(m\).
When \(m\) is even one can also prescribe the alternating sums
specified in the [two-stream proof](cyclic_rational_norm_completion.md#choosing-the-two-binary-words).

The same three words can be held fixed while drawing a **binary**
fourth word whose expected Gram is exactly \(4mI\). Each draw has the
prescribed sums. A matrix with the required Gram on an individual
draw would prove existence. The equality in expectation does not
supply such a draw.

## The real completion and the binary distribution

Write \(\widehat f(w)=\sum_{j=0}^{m-1}f_jw^j\), where \(w^m=1\).
The analytic input for the distribution statement is the two-sided
ultraflat Littlewood theorem. For every sufficiently large length,
one can choose a polynomial with coefficients \(\pm1\) and modulus
\((1+o(1))\sqrt m\) uniformly on the unit circle. The two-sided
statement is Theorem 1 of OpenAI's October 5, 2026 preprint. The
authors' formalization record covers the September upper bound and
finite-exponent mean flatness. It does not list the October uniform
lower bound among the formalized results.
[October preprint](https://github.com/openai/math/blob/main/preprints/Ultraflat-real-Littlewood-polynomials-October-5-2026/ultraflat-real-littlewood-polynomials.pdf)
· [September preprint](https://github.com/openai/math/blob/main/preprints/Asymptotically-minimal-maxima-of-real-Littlewood-polynomials-September-23-2026/paper.pdf)
· [Authors' Lean scope](https://github.com/openai/math/blob/main/lean/docs/076.md)

Start three words from the two-sided theorem, using the same initial
polynomial if desired. Adjust each word to its prescribed sum by
dispersing \(O(\sqrt m)\) sign changes; at even length do this separately
on each parity. The required parities and sizes of the sampling pools
are checked in the two-stream proof. At each nonreal root, the expected
Fourier change is \(O(1)\) and sampling without replacement gives a
simultaneous error \(O(m^{1/4}\sqrt{\log m})\) with positive probability.
Indeed the phase sum on each sampling pool is \(O(\sqrt m)\), by
the upper Fourier bound and the vanishing geometric sum on the whole
class. A transposition in the pool changes its sampled sum by at most
four. These estimates give the three adjusted words \(f_0,f_1,f_2\).
[Dispersed margin changes](cyclic_rational_norm_completion.md#choosing-the-two-binary-words)

For \(w\notin\{1,-1\}\) put
\[
       a(w)=4m-\sum_{i=0}^2|\widehat f_i(w)|^2=(1+o(1))m>0
\]
uniformly. At a real character the residual is exactly the square of
the prescribed fourth value. Choose conjugate Fourier values of modulus
\(\sqrt{a(w)}\) at opposite nonreal characters and the prescribed signed
values at real characters. Fourier inversion gives a real fourth word
\(D\) with the required Gram. It can be chosen with squared distance
\(o(m)\) to a sign word \(u\) having the same margins: take a fourth
adjusted ultraflat word and use its Fourier phases. Then
\[
 \sum_j|D_j-u_j|^2=\frac1m\sum_{w^m=1}
       \left(\sqrt{a(w)}-|\widehat u(w)|\right)^2=o(m).
\]

The September upper-bound theorem alone suffices for real completion
and the squared-distance assertion. It gives \(a(w)\ge(1-o(1))m\)
at nonreal roots. The normalized powers of each sign word have mean
one by Parseval, and the one or two real characters contribute
\(O(1/m)\) to this mean. The uniform upper bound \(1+o(1)\) on the
other powers thus gives mean absolute deviation \(o(1)\) from one there.
The same holds for \(a(w)/m\). The distance estimate follows from
\((\sqrt u-\sqrt v)^2\le |u-v|\) for nonnegative \(u,v\);
assign arbitrary conjugate phases at any zeros.

For the binary fourth word use the two-sided bound. Prescribe its
normalized power \(a(w)/m=1+o(1)\) at the nonreal roots and its actual
signed margins at the real ones. The powers have precisely the required
total \(m\), by Parseval applied to the first three words. The
one-word fixed-margin spectrum lemma realizes these powers in
expectation by a distribution on sign words. The Goethals–Seidel
Gram identity is linear in the four power spectra, so both expected
Grams are \(4mI\). [Fixed-margin spectrum lemma](cyclic_rational_norm_completion.md#a-sign-distribution-with-the-exact-expected-gram)

## What a single rational norm requires

For each divisor \(d>2\) of \(m\) put \(E_d=\mathbb Q(\zeta_d)\),
\(K_d=\mathbb Q(\zeta_d+\zeta_d^{-1})\), and \(a_d=a(\zeta_d)\).
The group-ring Chinese remainder theorem shows that a rational fourth
word exists exactly when every \(a_d\) is a norm from \(E_d\) to
\(K_d\). The real-character factors have already been solved. All
real conjugates of \(a_d\) are positive. At a split finite place
there is no condition. At an unramified nonsplit place the necessary
and sufficient condition is even valuation, since units are norms
and the valuation of a norm is twice the valuation upstairs. At a
ramified place one must check the local norm subgroup, equivalently
the quadratic Hilbert symbol. The Hasse norm theorem for the cyclic
extension \(E_d/K_d\) makes these local tests sufficient together.
A rational word may still have nonintegral coefficients. An **odd
integral** fourth word would automatically consist of signs, since
the coefficient at zero forces the sum of its \(m\) squares to be
\(m\). [Hasse norm theorem](https://web.math.ucsb.edu/~agboola/teaching/2021/fall/225A/neukirch.pdf#page=403)

Spectral flatness alone cannot ensure these tests. For every sufficiently
large multiple of three, one can arrange \(v_5(a_3)=1\) without
disturbing the margins or the asymptotic spectral bounds. Write
\(B_i=(J-f_i)/2\), where \(J=1+X+\cdots+X^{m-1}\); the coefficients
of \(B_i\) indicate the negative sites. At nontrivial roots
\[
                  a_d/4=m-\sum_{i=0}^2 N(B_i(\zeta_d)).
\]
In \(\mathbb Z[\zeta_3]/25\) the norms of units onto
\((\mathbb Z/25)^\times\) are surjective because 5 is inert and
unramified. Write \(m-5\bmod25\) as the sum of two units by choosing
the first residue different from zero and \(m\) modulo five. Set two
\(B_i(\zeta_3)\) to the corresponding norm preimages and the third to
zero, all modulo 25. These residues can be imposed by boundedly many
opposite-sign swaps between classes modulo three. Their increments
are \(X^j(X-1)\); at even length use sites of the same parity and
increments \(X^j(X^2-1)\). Both multipliers are units at \(\zeta_3\)
modulo five. Each needed sign class has positive density by Fourier
inversion on the fixed residue classes. The resulting \(a_3/4\equiv5\)
modulo 25 cannot be a norm from \(\mathbb Q(\zeta_3)\).

For any fixed odd prime \(p\) the same obstruction can be planted on all
large multiples of \(p\). Take a fixed prime \(\ell\ge5\) congruent
to \(-1\bmod p\). It splits completely in \(K_p\), and is inert and
unramified in each quadratic completion upstairs. In one of these
components prescribe \(a_p/4\equiv\ell\bmod\ell^2\), using two unit
norms as above and lifting the residues by the Chinese remainder theorem.
There are sufficiently many sites of each sign in every fixed class,
and \(X-1\) (or \(X^2-1\)) is a unit at every primitive \(p\)-th
root modulo \(\ell\). Consequently the set of lengths admitting
three flat binary words with **no rational fourth word for this
triple** has natural density one. Indeed the multiples of any fixed
finite list of odd primes are eventually included; the complementary
density is at most \(\prod_p(1-1/p)\) over that list, which tends to
zero. Other triples at the same lengths remain available.

## Simultaneous local completions at odd length

At every sufficiently large odd \(m\) there is also a positive choice
of the three sign words. A single triple has all the analytic
properties above, and its residual is a local norm

- above 2 at **every** nontrivial conductor \(d\mid m\);
- above every prime \(\ell\le y=c\log m\) at each conductor \(d\mid m\)
  whose prime-to-\(\ell\) part is at most \(y\).

Here \(c>0\) is an absolute constant. For this assertion take the
fourth sum equal to one. Indeed \(4m-1\equiv3\pmod8\) is a sum of
three odd squares, by the three-square theorem; the signs of their
roots can be chosen one modulo four. Together with one these are
valid Walsh sums as in the [single-denominator construction](cyclic_one_denominator.md#the-two-prescribed-sign-words).

**Edits on small cyclic quotients.** Put
\(D=\operatorname{lcm}\{d:d\mid m,\ d\le y\}\), and let
\(M=\prod_{\ell\le y}\ell\). Both are at most \(\exp(2y)\) for
large \(y\), by the usual Chebyshev bound or the prime number theorem.
Take, for example, \(c=1/100\). For each \(\ell\mid M\) let
\(D_\ell=D/\ell^{v_\ell(D)}\). In
\(\mathbb F_\ell[X]/(X^{D_\ell}-1)\) the polynomial is separable,
and inversion permutes its field factors. Away from \(X=1\) a fixed
factor has a nonidentity involution; on the other factors inversion
exchanges a pair. Here the oddness of \(m\) excludes the order-two
root. Prescribe \(B_1=B_2=0\) on these factors and choose \(B_0\)
with norm \(m-1\): use finite-field norm surjectivity in a fixed
factor, and the pair \((1,m-1)\) in exchanged factors using their
identification by inversion. This sets \(a/4=1\) in every nontrivial
factor. In particular this prescription applies to all odd-order roots
of order dividing \(D\) at \(\ell=2\).

On the nontrivial factors \(X-1\) is invertible. Thus one may impose
all these targets by adding \((X-1)H_i(X)\) to the initial \(B_i\),
choosing each \(H_i\) of degree below \(D\) with coefficients
modulo \(M\) by the two Chinese remainder theorems. Realize its
coefficient at \(X^j\) by at most \(M-1\) swaps from the negative
sites in class \(j\bmod D\) to positive sites in class \(j+1\bmod D\).
Each class originally has \(m/(2D)+O(\sqrt m)\) sites of each sign
by Fourier inversion. When the proof below reserves \(O(m^{9/20})\)
sites in advance we exclude them from these swaps. There are still
more than enough unreserved sites; use fresh sites at every swap.
All \(O(DM)\) changed pairs preserve margins and perturb every
Fourier value by \(o(\sqrt m)\).

For odd \(\ell\le y\), a primitive \(d\)-th root reduces in residue
characteristic \(\ell\) to a root of order
\(s=d/\ell^{v_\ell(d)}\). If \(1<s\le y\), it follows that
\(a_d\equiv4\) in the residue field, hence \(a_d\) is a local square
by Hensel's lemma, even at a ramified place. If \(s=1\) it reduces
to its value at one, which is \(1\) by our choice of fourth sum.
This too is a local square. At two the extension is split or
unramified for every \(d\mid m\), and an odd unit \(a_d/4\) is a
local norm. The next argument makes it a unit even when \(d\nmid D\).

**All dyadic places.** Over \(\mathbb F_2\), group the nontrivial
\(m\)-th roots into Frobenius-and-inversion orbits. An orbit of
size \(2e\) gives an algebra \(L\), either \(\mathbb F_{2^{2e}}\)
with its quadratic conjugation, or
\(\mathbb F_{2^e}\times\mathbb F_{2^e}\) with its factors exchanged.
Its fixed field is \(K=\mathbb F_{2^e}\). There are at most
\(2^e/e\) such orbits for each \(e\): the inverse pair over a root
\(x\) maps to \(x+x^{-1}\), which has degree \(e\).
[Orbit count and protected swaps](cyclic_support_parity.md#the-first-test-and-its-exact-count)

We only change values on orbits not dividing \(X^D-1\). Protect an
interval of pairs of sites \((h+i,h+i+B)\) by setting the two
negative-support coefficients to \((1,0)\). Swapping the two entries
for selected \(i\) adds \(X^h(1+X^B)H(X)\) in characteristic two,
where the coefficients of \(H\) select the swaps. Choose \(B\) of the
form \(2^jD\), at least the number of pairs; its multiplier is a unit
at every orbit under consideration and fixes every previously tested
quotient of order dividing \(D\) over the integers. Reserve two
disjoint intervals of such pairs before the small-quotient edits.
The first has \(k=\lceil3\log_2m\rceil\) pairs for word 0, the
second will have \(O(m^{9/20})\) pairs in each of words 0 and 1,
with the same protected pattern. Taking the smallest available \(B\)
at each step makes the total span \(O(m^{9/20}+D)\). Restore the
ordinary margins outside the reserved sites. This preparation changes
\(O(m^{9/20})\) entries per word.

With the small-quotient edits complete, first arrange that
\(C=B_0+B_1\) is nonzero on at least one component of each remaining
orbit. Use uniformly random independent toggles in the first interval.
A failure on a size-\(2e\) orbit has probability
\(2^{-\min(k,2e)}\) since evaluation on that orbit has this rank.
By the orbit count, the sum of these probabilities is at most
\(\sum_{e\ge1}1/(e2^e)+m2^{-k}=\log2+o(1)<1\).
Fix a successful choice.

The second interval adds the same \(U\) to \(B_0,B_1\). The change
in their norm sum is the fixed-field trace \(C^*U+CU^*\), because the
two quadratic terms cancel in characteristic two. It is onto \(K\)
on every remaining orbit: in a field this is the trace after a nonzero
multiplication, and in a split pair at least one component of \(C\)
is nonzero.

Let \(e_0=\lfloor(9/20)\log_2m\rfloor\). The orbit polynomials of
degrees \(2e\) with \(e\le e_0\), omitting those already settled, have
a product \(V\) of degree at most \(\sum_{e\le e_0}2^{e+1}=
O(m^{9/20})\). Trace surjectivity and polynomial CRT choose a
polynomial \(H_0\) of degree below \(\deg V\) that makes \(a/4=1\)
on all of them after inclusion of the protected multiplier. Use
\(H_0=0\) if the product is empty. For the other orbits use
\(H=H_0+VQ\), with \(Q\) uniform of degree below
\(k'=\lceil2.1\log_2m\rceil\). Reserve at least \(\deg V+k'\) pairs
in the second interval, using the preceding upper bound beforehand.
When \(e_0<e\le k'/2\), evaluation of \(Q\) gives the entire orbit
algebra, and failure has probability \(2^{-e}\). The total is at most
\[
        \sum_{e_0< e\le k'/2}1/e
                  =\log(1.05/0.45)+o(1)<1 .
\]

For \(e>k'/2\) absorb the nonzero multipliers into \(C^*\) and
write the linear map as \(U\mapsto\operatorname{Tr}(cU)\).
If \(c\) is a unit, the two equations
\(\operatorname{Tr}(cU)=\operatorname{Tr}(cxU)=0\) imply \(U=0\),
since \(x\ne x^{-1}\) and their difference is a unit in the orbit
algebra. Evaluation of polynomials of degree below \(k'-1\) is
injective since \(2e>k'\). Thus the map on inputs of degree below
\(k'\) has binary rank at least \((k'-1)/2\): two copies of its image
contain an injective image of this \((k'-1)\)-dimensional space.
For a split orbit where \(c\) has just one nonzero component,
the rank is \(\min(e,k')\) by evaluation in that factor. Each
remaining failure probability is at most \(2^{-(k'-1)/2}\); there
are at most \(m\) of them, giving \(o(1)\) in total. The union
bound now leaves an assignment with every residual nonzero. All
protected changes together perturb the Fourier values by
\(O(m^{9/20})=o(\sqrt m)\).

These arguments test the stated places of one and the same triple.
The argument gives no local guarantee at an untested odd place.
In particular positivity, the binary distribution, and the dyadic
units do not establish a single rational fourth word for every length.

## Lag errors for one binary fourth word

Fix the first three streams above. Let \(T(s)\) be the required
fourth autocorrelation and let \(\nu(w)=\widehat T(w)/m\) be its
normalized power. Take a fourth binary seed \(u\) with the specified
real-character sums and nonreal powers
\(\mu(w)=|\widehat u(w)|^2/m=1+o(1)\), using the same dispersed
adjustment of an ultraflat word. Write \(\eta\) for the maximum of
\(1/m,|\mu(w)-1|,|\nu(w)-1|\) over nonreal \(w\). One binary word
\(D\) with the prescribed ordinary sum and, when present, alternating
sum satisfies both
\[
 \max_{s\ne0}|R_D(s)-T(s)|
     \ll \eta^{1/6}\sqrt{m\log m}+\log m,\qquad
 \sum_{s\ne0}|R_D(s)-T(s)|^2\ll \eta^{1/3}m^2.
\]
In particular its peak error is \(o(\sqrt{m\log m})\) and its total
squared error is \(o(m^2)\).

Put \(\rho=\eta^{1/3}\) and \(t=1-2\rho\). Independent flips of the
seed with probability \(\rho\) have normalized expected powers
\(t^2\mu(w)+1-t^2\). We will correlate the flips. Form provisional
powers \(\widetilde\nu\) by keeping these independent-flip powers at
real characters and adding a common \(O(\rho/m)\) to the target
nonreal powers so that the total is \(m\). This size follows from
\(\mu=\nu=O(1)\) at each real character. The real symmetric circulant
\(H\) with eigenvalues \(\widetilde\nu-t^2\mu-(1-t^2)\) has diagonal
zero and \(\|H\|_{\rm op}=O(\eta)\). Its kernel \(h_s\) has
\(\sum_s h_s^2\le\|H\|_{\rm op}^2\) by Parseval. Adding \(h_s\)
to the expected product at each pair of distinct sites \(j,j+s\)
adds \(mh_s\) to the unnormalized lag sum, exactly the correction for
the provisional powers. Replacing those powers by the desired ones
changes each expected lag by \(O(\rho)\).

Take \(a=\Phi^{-1}(1-\rho)\), where \(\Phi,\phi\) denote the standard
normal distribution function and density. We use \(S_j=\operatorname{sgn}
(G_j+a u_j)\) with a centered Gaussian \(G\) of unit marginal
variances, so \(\mathbb E S_j=t u_j\). For two seed signs with product
\(e\), let \(F_e(v)\) be the covariance of these signs after thresholding
two Gaussians of correlation \(v\). Then \(F_e(0)=0\) and
\[
 F'_e(v)=d(1-v^2)^{-1/2}\exp\!\left(\frac{e a^2v}{1+ev}\right),
 \qquad d=4\phi(a)^2\gg\rho^2 .
\]
Indeed, differentiating a bivariate normal quadrant probability in
\(v\) gives its density at the two thresholds: the derivative of the
density equals its mixed spatial derivative, which can be integrated
twice. The last bound follows by the Gaussian tail estimate
\(\rho\le\phi(a)/a\) for \(a>0\). On \(|v|\le c/(1+a^2)\) the
derivative is comparable to \(d\) and its derivative is
\(O((1+a^2)d)\), uniformly for both choices of \(e\). Hence
\[
   F_e^{-1}(h)=h/d+O((1+a^2)(h/d)^2)
      \quad\text{if } |h|/d\le c'/(1+a^2).
\]
Here \(\max|h_s|/d=O(\rho)\) and \(a^2=O(\log(1/\rho))\), so
the inverses exist. Take \(K_{ii}=1,\ K_{ij}=F_{u_i u_j}^{-1}(h_{j-i})\)
for \(i\ne j\). The linear part of \(K-I\) is \(H/d\); the maximum
absolute row sum of the remainder is \(O((1+a^2)\eta^2/d^2)\).
Thus \(\kappa=\|K-I\|_{\rm op}=O(\rho)\). In particular \(K\) is
positive definite for large \(m\), and using it as the covariance
of \(G\) realizes all the required provisional expectations.

Write \(G=Y+\sqrt{1-\kappa}\,Z\) with \(Z\) independent standard
white noise and \(Y\) Gaussian of covariance norm at most \(2\kappa\).
Given \(Y\) the signs are independent. Their conditional means are
bounded functions of the individual \(Y_j\) with uniformly bounded
derivatives, including at the displaced thresholds. The conditional
expected total flip count has mean \(\rho m\) and is \(O(\sqrt m)\)-
Lipschitz in \(Y\). Gaussian concentration therefore bounds this count
by \(2\rho m\) with probability tending to one, since
\(\rho^2m/\kappa\gg \rho m\ge m^{2/3}\) when \(\kappa>0\); the case
\(\kappa=0\) is deterministic.

At a fixed nonzero displacement the edges can be partitioned into
at most three matchings by coloring the cycles of translation. At
\(s=m/2\) each edge occurs twice and is given weight two. In each
matching the conditional products are independent, and each variance
is bounded by four times the sum of the endpoint flip probabilities
(up to the squared weight). Conditional Bernstein and a union bound
give simultaneous deviations from the conditional means of
\(O(\sqrt{\rho m\log m}+\log m)\) on the event above. Each conditional
lag mean is a sum of products of conditional site means, hence is
\(O(\sqrt m)\)-Lipschitz in \(Y\). Gaussian concentration at covariance
norm \(O(\rho)\) gives the same bound about its unconditional mean,
simultaneously. The unconditional variance of each lag is \(O(\rho m)\):
condition on \(Y\), average the matching variance bounds, and use the
Gaussian variance bound for the conditional mean.

Use the same estimates for the ordinary sum, or the two parity-class
sums at even length. Their expectations are \(t\) times their required
values, differing by \(O(\rho\sqrt m)\). Restore the sums by flipping
the necessary signs within each class. The total number \(k\) of edits
obeys \(\mathbb E k^2=O(\rho m)\), and with probability tending to one
it is \(O(\sqrt{\rho m\log m}+\log m)\). An edit changes a nonzero
lag by at most four. The asserted peak bound now holds with probability
tending to one; summing the individual second-moment bounds gives
expected squared error \(O(\rho m^2)\) after the edits. Markov's
inequality with twice this expectation leaves probability at least
one half for the energy bound, so both conclusions hold on one draw.
