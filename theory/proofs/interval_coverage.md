# Interval coverage and a density barrier for the declared construction grammar

These statements concern explicitly specified construction outputs. They are
not upper bounds on the set of orders at which Hadamard matrices actually
exist. All logarithms are natural unless a base is written.

Fix c>1. Let H(n) mean that a real Hadamard matrix of order n exists, and put

    F = {1262(q+1)q^r : q is an odd prime power, q=1 mod4, r>=0}.

The retained T631/Turyn/Spence theorem proves H(n) for every n in F.

## 1. Exact interval asymptotic for the uniform source family

**Proposition.** As N tends to infinity,

    # (F intersect [N,cN]) ~ (c-1) N / (2524 log N).

Consequently its proportion among admissible multiples of four in the same
interval is asymptotic to 1/(631 log N), and tends to zero. Nevertheless, for
every fixed c>1, every sufficiently large interval [N,cN] contains such an
order. Thus a vanishing relative gap and density one are different questions.

**Proof.** First take r=0 and q=p prime with p=1 mod4. The map
p -> 1262(p+1) is injective. The prime number theorem in the fixed progression
1 mod4 gives

    pi(x;4,1) ~ x/(2 log x).

Subtract this estimate at x=cN/1262-1 and x=N/1262-1. Since c is fixed and
greater than one, the difference is asymptotic to the displayed main term.

It remains to bound all other parameters; collisions only decrease this
error bound. Nonprime prime powers q<=X contribute at most

    sum_{2<=e<=log_2 X} X^(1/e) = O(sqrt(X) log X)

possible q. For r>=1, an output at most X satisfies q^(r+1)<=X/1262,
and q>=5 implies r=O(log X). Hence all such ordered parameter pairs number
at most

    sum_{1<=r<=O(log X)} (X/1262)^(1/(r+1))
      = O(sqrt(X) log X).

Taking X=cN, these errors are o(N/log N). This proves the result for the set
of distinct orders, even though different q,r can give the same order.
For example, the q=5,r=1 order also occurs at q=29,r=0. QED.

The asymptotic is for each fixed c; it is not asserted uniformly for a ratio
c=c(N) approaching one. No numerical threshold N0 is supplied.

The analytic input is the classical prime number theorem in arithmetic
progressions. A primary author exposition with proof is K. S. Kedlaya,
Analytic Number Theory, Theorem 5.10:
https://kskedlaya.org/ant/chapter-5.html . The same course's original notes are
https://kskedlaya.org/18.785/dirichlet.pdf . Dirichlet infinitude alone would
not justify this counting asymptotic.

### 1.1 Any verified T_t source

The number 631 does not play a special role in the construction or counting
argument. Suppose a verified T-sequence source of length t supplies an
orthogonal design OD(4t;t,t,t,t), with its four coefficient supports
partitioning the design entries. Let

    F_t = {2t(q+1)q^r : q is an odd prime power, q=1 mod4, r>=0}.

Then H(n) holds for every n in F_t, and for each fixed c>1,

    # (F_t intersect [N,cN]) ~ (c-1) N / (4t log N).

To see the existence statement, the Turyn/Spence construction supplies four
commuting symmetric sign matrices W_i of size
w=(q+1)q^r/2, with sum(W_i^2)=4wI. Substitute them into the four variables
of the design. Commutativity and symmetry cancel mixed terms, and the design
identity gives Gram matrix 4twI. The support partition makes every entry a
sign. The resulting order is 4tw=2t(q+1)q^r. This uses the same construction
proof as the retained t=631 theorem; it does not assert a new T-sequence
exists at an unverified length.

The interval count follows by replacing 1262 with 2t in Proposition 1. The
prime r=0 subfamily contributes the main term; nonprime prime powers and
positive stages contribute O_t(sqrt(N) log N) possible parameters through
cN, for fixed c. More precisely, if P_t(N,c) is the exact number of primes
p=1 mod4 for which N<=2t(p+1)<=cN, then

    P_t(N,c) <= # (F_t intersect [N,cN])
             <= P_t(N,c) + O_{t,c}(sqrt(N) log N).

This separates the exact constructive prime contribution from its analytic
asymptotic. The finite replay records P_t directly, so it does not depend on
the accuracy of N/log N at a chosen numerical bound. Every output has exact
two-adic exponent 2+v2(t). In particular, each
verified t gives infinitely many orders with multiplicative gaps tending
to zero, while its relative density among multiples of four tends to zero.

Several verified t values can be added as separate source families and
combined with the product formulas below. The generalization is conditional
on each declared design certificate, and makes no claim that the resulting
orders were previously unknown.

### 1.2 Combining a fixed finite set of design lengths

Let T be a fixed finite set of distinct positive integers and put
F_T=union_{t in T} F_t. Then

    # (F_T intersect [N,cN])
       ~ ((c-1)/4) * (sum_{t in T} 1/t) * N/log N.

If all the designs for T are independently verified, every integer counted
is a Hadamard existence order. The constant is additive even when two
different source lengths can generate the same order.

**Proof.** Fix distinct t,u. Write g=gcd(t,u), a=t/g, b=u/g, so gcd(a,b)=1
and a!=b. An overlap of the two prime, stage-zero subfamilies satisfies

    t(p+1)=u(p'+1).

Therefore p=bh-1 and p'=ah-1 for an integer h, and the common order is
2*lcm(t,u)*h. For orders up to cN we have h=O_{t,u,c}(N). The standard
two-linear-form Selberg upper-bound sieve gives O_{t,u,c}(N/log^2 N)
possibilities for which both bh-1 and ah-1 are prime. Its determinant
condition holds because ab(a-b)!=0. Dropping the congruence conditions on
the primes only enlarges this upper bound. All overlaps involving another
stage or a nonprime prime power are covered by the O_{t,u,c}(sqrt(N)log N)
exceptional-parameter bounds from Proposition 1. Thus each pairwise
intersection has size o(N/log N). The elementary upper and lower union
bounds, followed by the single-source asymptotics, prove the formula. QED.

For the precise sieve statement one may use Theorem 5 in F. Luca,
J. Ouaknine and J. Worrell, "A Universal Skolem Set of Positive Lower
Density", LIPIcs 241 (MFCS 2022), 73:1--73:12, DOI
10.4230/LIPIcs.MFCS.2022.73. Its displayed theorem is the classical
two-linear-form upper bound; it cites Halberstam and Richert, *Sieve
Methods* (1974), Chapter 2.6, Theorem 2.3. The publisher's open-access PDF:
https://drops.dagstuhl.de/storage/00lipics/lipics-vol241-mfcs2022/LIPIcs.MFCS.2022.73/LIPIcs.MFCS.2022.73.pdf

Only fixed finite T is asserted. No uniformity over a growing list of
lengths is used. Adding more verified lengths increases this leading
constant, while the positive-stage Spence extensions affect only the
lower-order term in this particular interval count.

## 2. Arithmetic of the exact product grammar

Let A be a set of positive integers. The source orders are H(4a), a in A.
Include 1 in A, which adds the known H(4). Permit these operations:

    H(4a),H(4b) -> H(8ab);
    four H(4a_i) -> H(16 product(a_i));
    twelve H(4a_i) -> H(512 product(a_i));
    Kronecker products and doubling.

The binary and four-input products are proved in Section 2 of Warwick de
Launey, "A Product for Twelve Hadamard Matrices", Australasian Journal of
Combinatorics 7 (1993), 123--127; the twelve-input theorem is in Section 3:
https://ajc.maths.uq.edu.au/pdf/7/ocr-ajc-v7-p123.pdf . The original four-input
paper is R. Craigen, J. Seberry and Xian-Mo Zhang, "Product of four Hadamard
matrices", Journal of Combinatorial Theory, Series A 59 (1992), 318--320,
Theorem 1: https://documents.uow.edu.au/~jennie/WEBPDF/168_1992.pdf . These
products require positive integer parameters; no oddness, distinctness or
coprimality hypothesis is added here.
The normalized costs for the three displayed products are 1,2,7 and the
corresponding decreases in the number of leaves are 1,3,11. A Kronecker
binary node has normalized cost two, so it cannot improve the minimum cost.

Define

    c(1)=0;
    c(k)=min(1+c(k-1),2+c(k-3),7+c(k-11)),

omitting invalid indices. Every nontrivial output of this grammar has form

    n = 4 * 2^b * product_{i=1}^k a_i,    b>=c(k), a_i in A.

Conversely every such expression is attained at the level of existence
theorems: use an optimal product tree and then double b-c(k) times. Trivial
H(1),H(2) factors are absorbed by identity and doubling; H(4) is a leaf.
This is an arithmetic characterization relative to separately proved seeds,
not a new proof of arbitrary input existence.

**Closed form.** The recurrence simplifies exactly to

    c(k) = ceil(7(k-1)/11).

The node-cost ratio proves the lower bound. For the reverse bound write
k-1=11t+s, 0<=s<=10, and use t twelve-input nodes, floor(s/3) four-input
nodes and s mod3 binary nodes. The leaf reduction is k-1 and the cost is

    7t + 2 floor(s/3) + (s mod3) = 7t + ceil(7s/11).

The final equality is checked for s=0,...,10. These node counts are realized
by starting at one leaf and successively replacing a leaf by an internal
node of the chosen arity. The assigned inputs may then label the final
leaves in any order. Thus the classical rules imply the compact formula

    H(4a_1),...,H(4a_k)
       -> H(2^(2+ceil(7(k-1)/11)) product(a_i)).

The exponent is minimal within the declared grammar for odd a_i. This
optimizes the stated classical rules; it is not a new multiplication theorem.

In particular, put b_i=((q_i+1)/2) q_i^r_i, with q_i an odd prime power
congruent to 1 mod4 and r_i>=0. The uniform source theorem gives

    H(2^(2+ceil(7(k-1)/11)) * 631^k * product(b_i)).

All b_i are odd, so the displayed power of two is the output's exact
two-adic exponent before optional doubling. This provides an unbounded
multi-parameter existence statement, without asserting priority for any
particular output or for the classical product rules.

**Sharp leaf budget.** If v2(n)=j>=2, then

    k <= 1 + floor(11(j-2)/7).

Indeed every node has cost at least 7/11 times its leaf reduction, whence
b >= 7(k-1)/11, while b<=j-2. The underlying budget bound is sharp. Write a
budget B=7t+r, 0<=r<=6, and use t twelve-input nodes, floor(r/2) four-input
nodes and r mod2 binary nodes. Their cost is B and their leaf reduction is

    11t+3 floor(r/2)+(r mod2) = floor(11B/7).

The last identity is checked for r=0,...,6. Such node counts are realized by
successive leaf expansion. Equality in the v2 bound is attained by odd a_i,
for example copies of H(4). Adding input factors with extra powers of two
can only reduce the available budget.

## 3. Fixed products of a prime-sparse set

**Lemma.** Suppose A(x)=#{a in A:a<=x}=O(x/log(2x)). For every fixed k>=1,

    #{a_1 ... a_k in [N,cN]: a_i in A}
       = O_{c,k}( N/log N * (log log N)^(k-1) ).

The bound counts distinct products; proving it for ordered tuples suffices.

**Proof.** Partial summation gives

    H_A(X) = sum_{a in A,a<=X} 1/a = O(log log(3X)).

In a tuple whose product is in [N,cN], some largest factor is at least
N^(1/k). Choose its position in at most k ways, and let B be the product of
the other factors. Then B<=cN^(1-1/k), so cN/B>=N^(1/k). The number of
possibilities for the selected factor is at most

    A(cN/B) <= C*c*k*N/(B log N).

Sum over all choices for the other k-1 factors, enlarging their ranges to
[1,cN]. The reciprocal sum factors as H_A(cN)^(k-1). This proves the claim.
Ties for the largest factor merely overcount. QED.

## 4. Density zero of the whole grammar

**Theorem.** Under the preceding bound on A(x), let C be the set of orders
generated by the stated source set and product grammar. Then for every
fixed c>1,

    # (C intersect [N,cN]) = o(N).

Its relative density among multiples of four in every such interval is zero.

**Proof by strata.** Fix j. An output with v2(n)=j has bounded b and, by the
leaf budget, bounded k. Its normalized product lies in an interval
[N/(4*2^b), cN/(4*2^b)]. Apply the preceding lemma and sum over the finitely
many b,k: this gives o(N) outputs in the j-th stratum. For fixed J, sum over
j=2,...,J-1. The remaining outputs are divisible by 2^J, so at most
(c-1)N/2^J+O(1) can occur. Dividing by the number of multiples of four,
(c-1)N/4+O(1), bounds the limiting upper relative density by 2^(2-J).
Now let J tend to infinity. QED.

This applies to the union of the whole uniform Spence family, any finite
collection of retained source orders, and even all generic Paley I/II seeds.
Use the full normalized input a=n/4, not the odd core, when checking A(x).
The Spence source count follows from Proposition 1. Paley I has
a=(q+1)/4, q=3mod4 a prime power; Paley II has a=(q+1)/2, q=1mod4 a prime
power. Prime and prime-power counting gives O(x/log x) in each case. A finite
seed collection changes this estimate only by a constant. The fixed source
factor 631 is therefore not needed for the full density-zero theorem.

The exact-v2=2 stratum makes the limitation particularly plain: b=0 forces
k=1. No nontrivial displayed product can add a new 4mod8 order to the input
seed set. This does not prohibit some entirely different Hadamard construction.

### A power saving for the completed-matrix products

Suppose the seed indices satisfy \(A(y)\ll y/\log(2y)\). For the closure
\(\mathcal C\) of Section 4 there is a fixed \(\delta>0\), depending
only on the seed set, such that for each fixed \(c>1\)
\[
 \#(\mathcal C\cap[x,cx])\ll_{A,c} x/(\log x)^\delta .
\]
Here logarithms are natural. Combined with the grid of Hadamard orders
in the short-interval paper, this gives at least \(x/(\log x)^\epsilon\)
distinct orders **outside** \(\mathcal C\) in \([x,cx]\), for every fixed
\(\epsilon>0\) and large \(x\). Indeed use the grid count with exponent
\(\min(\delta,\epsilon)/2\) and subtract the displayed upper bound.
[Short-interval paper](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Let \(S(u)=\sum_{a\in A,\,a\le u}1/a\le K\log\log u\) for large \(u\),
by partial summation. Write \(W_r(u)\) for the reciprocal sum over
nondecreasing lists of \(r\) seed indices at most \(u\), with repetition
allowed. For fixed \(0<z\le1/2\), expansion of the finite product gives
\[
 z^r W_r(u)\le\prod_{a\in A,\,a\le u}(1-z/a)^{-1}
       \ll \exp(zS(u))\le(\log u)^{Kz}.
\]
The constant comes from the convergent sum \(\sum_a z^2/a^2\).

Choose \(z\) with \(Kz<1/4\), then \(\eta>0\) with
\((11/7)\eta\log(1/z)<1/4\). Put \(J=\lfloor\eta\log\log x\rfloor\).
There are \(O_c(x2^{-J})\) multiples of \(2^J\) in the interval.
Every other output is \(4\cdot2^b\prod_{i=1}^k a_i\) with
\(b<J\) and \(k-1\le11J/7\), by Section 2. Set \(Y=x/(4\cdot2^b)\).
Fix the nondecreasing list of all factors except a largest one, and
write \(B\) for their product. Whenever a completion is possible,
\(cY/B\ge Y^{1/k}\). Hence there are at most
\(A(cY/B)\ll_{A,c} kY/(B\log Y)\) choices for the largest factor.
Summing over the list gives at most
\[
 O_{A,c}\!\left(\frac{kY}{\log x}\,
               z^{-(k-1)}(\log(cx))^{Kz}\right)
\]
products, since \(\log Y\sim\log x\) uniformly. The last two factors
are \(O_c((\log x)^{1/2})\). Summing \(Y=x/(4\cdot2^b)\) over \(b\)
and \(k\) over its \(O(J)\) possible values gives
\(O_{A,c}(xJ^2/(\log x)^{1/2})\). Together with the multiples of
\(2^J\) this proves the estimate with
\(\delta=\min(1/3,\eta\log 2)\).

The estimate also applies to where short intervals start. Let \(G\)
be the common grid spacing for odd parts up to \(3X\) in the
short-interval paper, so \(G=(\log X)^{o(1)}\). For each
\(y\in[X,2X]\), the first multiple of \(G\) above \(y\) is a
Hadamard order. Every such multiple in \(\mathcal C\) accounts for
at most \(G\) units of length in starting points. Applying the bound
on \([X,3X]\), the exceptional starting points have total length
\(O_A(XG/(\log X)^\delta)=O_A(X/(\log X)^{\delta/2})\).

There is a shorter proof of the fixed-ratio comparison alone. Write
\(E=\lceil 2^{C\sqrt{\log_2\log_2\log_2(16cx)}}\rceil\) for the common
exponent from the short-interval theorem. The odd multiples of \(2^E\)
in \([x,cx]\) give \((c-1)x/2^{E+1}+O(1)\) distinct Hadamard orders.
Within this set an old output has \(b\le E\) and \(k\le2E\) by Section 2.
For fixed \(b,k\) the largest-factor argument of Section 3 bounds the
number by \(O_c(k^2 Y(K\log\log(cx))^{k-1}/\log Y)\), where
\(Y=x/(4\cdot2^b)\) and \(K\) is independent of \(k\).
Since \(E\log\log\log x=o(\log\log x)\), the sum over \(b,k\) is at
most \(x/(\log x)^{1-o(1)}=o(x/2^E)\). The remaining grid points
already give the asserted lower bound outside \(\mathcal C\).

## 5. A simpler but weaker invariant

Without adding generic Paley families, every infinite-family source in the
present programme is divisible by 631. Any expression using such a source
remains divisible by 631, since the stated products only remove powers of
two. Outputs using only a finite set of source orders have prime support in
a finite set and count O((log X)^d) for some fixed d. Therefore even this
elementary invariant gives upper relative density at most 1/631. The stratum
theorem is stronger: it proves zero and survives the addition of Paley seeds.

There are 12 author-knowledge new finite orders in the current ledger not
divisible by 631, so it would be false to assert the invariant for every
retained finite seed individually. The finite-prime-support argument handles
them. The attached check records the exact ledger digest and this distinction.

## 6. Interpretation and prior work

These results do not establish an almost-all Hadamard theorem. They prove
that this specified family/closure route cannot establish one. The entire
set of actual Hadamard orders may still have density 1/4, as conjectured.

The broad phenomenon predates this assessment. De Launey and Gordon,
On the Density of the Set of Known Hadamard Orders, arXiv:1004.4872v1,
already study the asymptotic counting functions of known-construction monoids
and prove a much more precise scale for the classical constructions they
analyze. Our argument is an elementary, source- and grammar-specific barrier;
no priority claim for zero-density known-construction phenomena is made.

To escape the theorem, a new route must violate one of its substantive
hypotheses: for example, add a source family not satisfying O(x/log x), or use
products without a uniform positive two-adic cost per added leaf. Such a
change invalidates this obstruction but does not by itself prove density one.
