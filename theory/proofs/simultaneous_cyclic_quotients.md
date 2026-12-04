# Symmetric sign words with prescribed cyclic quotient sums

Four sign words of odd length \(m\) give a cyclic complementary
quadruple if their total squared Fourier modulus is \(4m\) at every
\(m\)-th root of unity. We construct four symmetric words on the same
cycle satisfying this equation on many overlapping quotient groups.
For every sufficiently large odd \(m\) the tested roots include every
\(m\)-th root of order at most \(\exp(\tfrac1{10}\sqrt{\ln m\,\ln\ln m})\).
The primitive \(m\)-th roots remain outside this range.

## Lifting compatible tables

Write \(C_b=\mathbb Z/b\mathbb Z\). Fix \(0<\varepsilon<1/6\) and a
constant \(K>0\). Let \(m\) be odd, let \(b_1,\ldots,b_h>1\) be
pairwise coprime, and suppose that their product divides \(m\).
For a subset \(S\subseteq\{1,\ldots,h\}\), put
\[
 G_S=\prod_{i\in S} C_{b_i},\qquad d_S=|G_S|,\qquad
 \pi_S(t)=(t\bmod b_i)_{i\in S}.
\]
Let \(\mathcal F\) be a family of subsets containing the empty set
and closed under taking subsets. Suppose that
\(d_S\le D=m^{1/6-\varepsilon}\) for every \(S\in\mathcal F\).
We identify \(G_\varnothing\) with a single point.

**Lifting lemma.** For each \(S\in\mathcal F\) let
\(U_S:G_S\to\mathbb Z\) be a table with the following properties.

1. Every entry is odd, \(U_S(-x)=U_S(x)\), and
   \(|U_S(x)|\le K\sqrt m\).
2. For each \(i\in S\), summing \(U_S\) over coordinate \(i\)
   gives \(U_{S\setminus\{i\}}\).

For all sufficiently large \(m\), depending only on \(K,\varepsilon\),
there is a sign word \(w:C_m\to\{-1,1\}\) with \(w(-t)=w(t)\) and
\[
             \sum_{\pi_S(t)=x} w(t)=U_S(x)
             \qquad(S\in\mathcal F,\ x\in G_S).
\]
The lemma applies separately to each of four prescribed families of
tables on the same quotients.

Let \(g=U_\varnothing\). Fix the sign at the origin to be the unique
\(\eta\in\{-1,1\}\) such that \(\eta+m-1\equiv g\pmod4\). In a
symmetric word each of the other \((m-1)/2\) pairs contributes
\(2\pmod4\) to the total. This choice also gives the right congruence
at the fixed class in each quotient. Indeed, the other \(d_S-1\)
classes come in pairs with equal odd table entries, so
\(g-U_S(0)\equiv d_S-1\equiv m-m/d_S\pmod4\).

### Reserving disjoint sets of sites

Put \(G=\prod_i C_{b_i}\). The Chinese remainder theorem makes the
map \(C_m\to G\) surjective. Choose one representative of each fibre,
using \(0\) above \(0\) and opposite representatives above \(u,-u\).
This is possible because \(G\) has odd order. Each site now has a
unique label consisting of its coordinates in \(G\) and an element of
the kernel. Negation reverses every coordinate of this label.

For nonempty \(S\) and \(x\in G_S\) with all coordinates nonzero,
let a rectangle use the two labels \(0,x_i\) on each axis \(i\in S\).
Its other coordinates, including the kernel label, are fixed at a
tuple \(y\). The signed pattern on this rectangle is
\[
                    E_x=\bigotimes_{i\in S}(\delta_{x_i}-\delta_0),
\]
where \(\delta_a\) has value one at \(a\) and zero elsewhere. Pair
the rectangle with its negative and give the reflected rectangle the
reflected pattern \(E_{-x}\). There are \(m/d_S\) choices for \(y\).
We exclude \(y=0\), so that the two rectangles occupy disjoint sites.
We use one representative of each pair \(\{x,-x\}\). For
\(S=\varnothing\), a pair of rectangles means two singleton sites
\(t,-t\) with \(t\ne0\).

Take \(A=C_K\sqrt{m\log m}\), where the constant will also cover the
initial errors below. At each chosen \(x\) reserve
\(L_k=\lceil 16A k!4^k\rceil\) pairs of rectangles, with \(k=|S|\).
Use the same prescription at \(k=0\). All reserved sites can be made
disjoint. To see this, each subset specifies a different divisor
\(d_S\) of \(m\). Thus there are at most \(\tau(m)=m^{o(1)}\)
subsets, where \(\tau\) counts positive divisors. The \(k\) axis
sizes are distinct integers greater than one, so \(k!\le d_S\le D\)
and \(k=O(\log m/\log\log m)\). There are at most \(d_S\) choices
of \(x\) for a given subset. The total number of sites requested is
at most
\[
           \sum_{S\in\mathcal F} d_S 2^{|S|+1}L_{|S|}
             \le m^{1/2+o(1)}D^2=o(m/D).
\]
The last inequality follows from \(D^3\le m^{1/2-3\varepsilon}\).
In selecting the next pair, a previously used site rules out at most
two outside tuples, one on the specified rectangle and one on its
reflection. Since \(m/d_S\ge m/D\), a legal choice remains at each
step.

### Choosing the initial signs

Independently for each reserved pair, use its specified pattern or
the negative of that pattern with equal probability. On the other
nonzero pairs \(t,-t\), use equal independent fair signs, one random
choice per pair. With positive probability both of the following
statements hold.

* In each group of \(L_k\) reserved pairs, each orientation occurs
  at least \(L_k/4\) times.
* In every class \(x\) of every tested quotient \(G_S\), the initial
  sum differs from its expectation by at most
  \(C\sqrt{(m/d_S)\log m}\), with an absolute \(C\).

The first assertion follows from the binomial tail bound. For the
second, a rectangle on axes \(I\) contributes zero to the class sum
if \(I\not\subseteq S\), since summing over a missing axis cancels its
two signs. Otherwise it has at most one corner in the class. The
contribution of each reflected pair, including a free pair, is
therefore an independent fair sign times a coefficient of absolute
value at most two. Its squared coefficient is at most twice the
number of its sites in the class. Summed over all pairs this is at
most \(2m/d_S\). Hoeffding's inequality gives the second assertion
after a union bound. Each assertion involves at most
\(\tau(m)D\) groups or classes, and the possible contribution of the
fixed origin to the expectation has size one. Choose \(C_K\) large
enough that the initial difference between the target and actual sum
in every class has absolute value at most \(2A\).

### Correcting the quotient sums

First make the total equal to \(g\). Flipping a reserved singleton
pair changes the total by four in the required direction. The choice
of \(\eta\) makes the discrepancy a multiple of four, and at most
\(A\) flips suffice. Process the remaining subsets in order of
increasing size. When reaching \(S\), let \(V(x)\) be half the
difference between the target and the current sum in class \(x\).
It is an integer because each fibre has odd size \(m/d_S\). Its
margins on proper subsets of \(S\) are zero by compatibility and the
previous corrections. Hence
\[
                  V=\sum_{x:\ x_i\ne0\ \forall i\in S} V(x)E_x.
\]
Indeed the two sides agree at every cell having no zero coordinates.
The zero marginal along each axis then determines the cells with one
zero coordinate, followed in turn by all the other cells. Since
\(V(-x)=V(x)\), the terms at \(x,-x\) have equal coefficients.
Flipping a reserved pair changes the class sums in units of two by
\(E_x+E_{-x}\) or its negative. On any earlier subset missing an axis
of \(S\), this change sums to zero.

It remains to count the flips required at each \(\{x,-x\}\). We show
by induction that at most \(A k!4^k\) are needed when \(|S|=k\).
The initial discrepancy in units of two is at most \(A\). The empty
stage can change one such cell by at most two units per flip. Among
the other earlier subsets only \(I\subsetneq S\) can affect it.
For each nonempty \(I\), the cell \(x\) has all coordinates nonzero,
so only the group at \(\{x|_I,-x|_I\}\) can affect it. At most one of
the two reflected rectangles in each pair can meet this cell, since
\(x|_I\ne -x|_I\). Writing \(b_i=A i!4^i\), induction therefore gives
\[
       |V(x)|\le 2A+\sum_{i=0}^{k-1}\binom{k}{i}b_i
       \le 2A+b_k(e^{1/4}-1)\le b_k \qquad(k\ge1).
\]
Here the term \(i=0\) includes the second possible unit from an empty
stage flip. Each of the two required orientations was reserved at
least \(L_k/4\ge b_k\) times. Earlier flips used disjoint sites.
Thus all the coefficients can be corrected, completing the proof.

## Choosing the Fourier values on overlapping quotients

Keep the assumptions on \(m,\varepsilon,b_i\) and \(\mathcal F\) above.
Prescribe four odd integers \(g=(g_1,g_2,g_3,g_4)\) with
\(\|g\|_2^2=4m\). For each nonempty \(T\in\mathcal F\) choose any unit
vector \(a_T\in\mathbb R^4\). There are four symmetric sign words on
\(C_m\) with sums \(g\) and the following property. If a character
factors through a tested quotient \(G_S\), let \(T\subseteq S\) be the
axes on which it is nontrivial. The four Fourier values form one real
integer vector \(v_T\), common to all characters with that set of axes.
They satisfy
\[
 v_\varnothing=g,\qquad \|v_T\|_2^2=4m,\qquad
 \left\|\frac{v_T}{2\sqrt m}-a_T\right\|_2
        \le m^{-\varepsilon/2}\quad(T\ne\varnothing).
\]
In particular the same four physical words have exact joint power
\(4m\) at every tested character. The freedom to choose \(a_T\) allows
different quotients to carry different vectors while agreeing on their
shared characters.

### Finding compatible four-square vectors

Put \(v_\varnothing=g\) and process nonempty sets \(S\) in increasing
order of size. Write \(v_S=2z_S\), where we want an integral vector
of squared length \(m\). Impose the congruences
\[
                   2z_S\equiv v_{S\setminus\{i\}}\pmod{b_i}
                   \qquad(i\in S).
\]
The \(b_i\) are odd and pairwise coprime. Thus these congruences
specify one vector \(\lambda\bmod d_S\). At any prime \(p\mid d_S\)
there is a unique \(i\in S\) with \(p\mid b_i\). The vector
\(v_{S\setminus\{i\}}/2\) is an exact point of squared length \(m\)
over \(\mathbb Z_p\) in the prescribed class. This includes the case
of an empty predecessor, since division by two is allowed at odd \(p\).
At all other primes an ordinary four-square representation of \(m\)
gives a local solution.

Sardari's strong approximation theorem for four variables gives an
integral point of odd squared length \(N\) in a specified class modulo
\(M\), with normalized direction in a prescribed real ball of radius
\(r\), provided these local solutions exist and
\(N\gg_\eta(M/r)^{6+\eta}\). The constants are uniform for centers
on the unit sphere, which is compact. Take \(r=m^{-\varepsilon/2}\),
\(N=m\), \(M=d_S\), and \(\eta=\varepsilon\). Then
\((M/r)^{6+\eta}\le m^{(1/6-\varepsilon/2)(6+\varepsilon)}=o(m)\).
The estimate is uniform over the sets \(S\) and all previously chosen
vectors. [Sardari, Theorem 1.2, pp. 2–3](https://arxiv.org/pdf/1510.00462#page=2)

Some prescribed local vectors can have every coordinate divisible by
the same prime. To see explicitly why they are allowed, choose integer
representatives of the class and put
\(c=\gcd(M,\lambda_1,\lambda_2,\lambda_3,\lambda_4)\). The exact local
vectors at primes dividing \(c\) give \(c^2\mid N\). Divide the norm,
modulus and target by \(c^2,c,c\), respectively. At every prime still
dividing \(M/c\), the new target has a unit coordinate. The old local
solutions divided by \(c\) give the scaled local solutions. At an
unconstrained prime a primitive local point is also available, since
every odd positive integer has a primitive four-square representation.
For example, Möbius inversion in Jacobi's four-square formula gives
\(8n\prod_{p\mid n}(1+1/p)\) such representations of odd \(n\).
The new height ratio is
\[
       \frac{N/c^2}{\big((M/c)/r\big)^{6+\eta}}
       =c^{4+\eta}\frac{N}{(M/r)^{6+\eta}} .
\]
Multiplying the resulting point back by \(c\) restores the original
class and leaves the normalized direction unchanged. This is the
common-factor reduction in Sardari's Remark 1.7. Applying the theorem
at each step yields the required \(z_S\).
[Sardari, Remark 1.7](https://arxiv.org/pdf/1510.00462#page=5) ·
[Jacobi's four-square formula](https://dlmf.nist.gov/27.13)

### From the vectors to integral tables and sign words

For \(x_i\in C_{b_i}\) let \(K_i(x_i)=b_i{\bf1}_{x_i=0}-1\). Define
the four-component table on \(G_S\) by
\[
          U_S(x)=\frac{1}{d_S}
          \sum_{T\subseteq S} v_T\prod_{i\in T}K_i(x_i).
\]
For any fixed \(i\in S\), pair the terms indexed by \(T\) and
\(T\cup\{i\}\), with \(i\notin T\). Since \(K_i(x_i)\equiv-1\bmod b_i\)
and \(v_{T\cup\{i\}}\equiv v_T\bmod b_i\), each paired numerator
vanishes modulo \(b_i\). Coprimality gives divisibility by \(d_S\).
The numerator is odd in every coordinate, since its empty-set term
is \(g\) and all the others are even. Hence all four table entries
at each cell are odd integers. The tables are symmetric, and summing
over \(x_i\) gives \(U_{S\setminus\{i\}}\) because \(K_i\) has sum
zero. Each scalar entry is bounded by
\[
        \frac{2\sqrt m}{d_S}
                   \prod_{i\in S}\bigl(1+|K_i(x_i)|\bigr)
             \le 2\sqrt m .
\]
The lifting lemma now supplies four symmetric sign words realizing
all the tables.

For a character on \(G_S\), let \(T\) be the set of its nontrivial
axes. On axis \(i\), the constant function has Fourier value \(b_i\)
at the trivial character and zero elsewhere. The function \(K_i\)
has Fourier value zero at the trivial character and \(b_i\) at every
other character. Thus only the term indexed by \(T\) survives in the
transform of \(U_S\), and its value is exactly \(v_T\). Taking squared
norms and inverting the transform proves the integral group-ring
identity
\[
                 \sum_{j=1}^4 U_{S,j}U_{S,j}^*
                           =4m\,\delta_0\qquad\text{in }\mathbb Z[G_S].
\]
Here \(U^*(x)=U(-x)\) and multiplication is cyclic convolution. The
identity describes the Gram on the tested quotients. The sign words
still have to meet the equations at any untested characters.

The [finite regression](../tests/test_simultaneous_cyclic_quotients.py)
recompresses actual symmetric words of length \(35{,}595\) on the
axes \(3,5,7\), checks the cyclic dot products there, and verifies
different Fourier vectors at orders three and five.

## Which cyclic frequencies are exact?

A quotient of size \(d\mid m\) sees exactly the characters whose orders divide
\(d\). The choice of axes in the preceding result gives three useful ranges.

* **Every sufficiently large odd length.** Put
  \(B=\exp(\tfrac1{10}\sqrt{\ln m\,\ln\ln m})\). For every prime \(p\le B\)
  dividing \(m\), take as its axis the largest power of \(p\) dividing \(m\)
  and at most \(B\). A divisor \(d\le B\) with \(r\) distinct primes divides
  the product of its \(r\) axes. Since \(r!\le d\), Stirling's formula gives
  \(r\le(1+o(1))\ln B/\ln\ln B\) uniformly. The axis product is therefore
  at most \(B^r\le m^{1/50+o(1)}\). Use the preceding result with \(D=m^{1/8}\).
  One quartet realizes the prescribed totals and the exact power at every
  \(m\)-th root of order at most \(B\).
* **Squarefree conductors.** At every sufficiently large odd \(m\), take the
  prime divisors of \(m\) as axes. For any fixed \(0<\epsilon<1/6\), one
  quartet then works for all squarefree \(d\mid m\) through \(m^{1/6-\epsilon}\).
  At squarefree \(m\) this includes all its divisors in that range.
* **Almost every odd length.** For each fixed \(0<\epsilon<1/6\), on a set of
  odd lengths of relative natural density one, a single quartet realizes all
  \(d\mid m\) through \(m^{1/6-\epsilon}\). Take the full prime powers in
  \(m\) as axes and put \(Q(m)=\prod_{p^a\parallel m,\ a\ge2}p^a\). Each
  divisor \(d\) divides the product of its corresponding axes, of size at
  most \(dQ(m)\). The mean of \(\ln Q(m)\) over odd \(m\le X\) is bounded.
  Counting multiples of each \(p^j\) bounds it by a constant times
  \(\sum_p \ln p\,(2/p^2+\sum_{j\ge3}p^{-j})<\infty\).
  Discard \(m<\sqrt X\) and apply Markov's inequality. Outside a set of
  relative density zero, \(Q(m)\le m^{\epsilon/2}\). Now use
  \(D=m^{1/6-\epsilon/2}\).

Here density refers to the lengths at which the stated range of Fourier
equations holds. For prime \(m\) the only root in these ranges is 1.
A full construction from these words would require the equality at every
\(m\)-th root, including those of order \(m\). Existence of a Hadamard matrix at every
sufficiently large multiple of four remains open.

### A single larger quotient when the row sums are free

Choose an odd \(d\mid m\) with \(m/d\ge2\sqrt m+1\). A single quotient can
reach this square-root scale by an elementary construction. By the three-square
theorem the positive integer \(4m-d^2\equiv3\bmod8\) is a sum of three odd
squares, say \(a^2+b^2+c^2\). Choose signs so \(a,b,c\equiv d\bmod4\).
Let \(H\) be the symmetric order-four Walsh matrix with first row and column
all ones. Then \(t=H(d,a,b,c)^{\mathsf T}/4\) is integral, \(\sum_jt_j=d\),
and \(\sum_jt_j^2=m\). On \(C_d\) take the four functions
\(2t_j{\bf1}_{x=0}-1\). Their Fourier vector is \(2t\) away from the trivial
character and \(2t-d{\bf1}\) at that character. Both have squared norm \(4m\).
Each function has odd values of magnitude at most \(2\sqrt m+1\le m/d\).
Thus signs on the \(m/d\) sites in each residue class can supply its required
sum. Choose assignments on opposite nonzero classes by reflection. In the
zero class assign \(+1\) to the fixed site precisely when the required number
of positive signs is odd, then fill the remaining positive sites in pairs.
The result is one quartet of symmetric words on \(C_m\).

### Uniform sampling within a single exact quotient

There is another way to lift any one exact table. Let \(d\mid m\),
let \(L=m/d>1\), and suppose the four tables \(U_j\) on \(C_d\) have
admissible sign sums and \(\sum_jU_jU_j^*=4m\delta_0\).
For each word and each residue class independently, permute its \(L\)
signs uniformly while keeping their sum. This sampling rule retains
the entire tested quotient in every draw. In this paragraph there is
no reflection constraint.

Write \(R(s)=\sum_{j,t}w_j(t)w_j(t+s)\). For \(s\not\equiv0\bmod d\)
the two entries in each product come from independent classes. Hence
\(\mathbb E R(s)=(1/L)\sum_j(U_jU_j^*)(s\bmod d)=0\).
For \(s\equiv0\bmod d\), \(s\ne0\bmod m\), they are distinct sites
in the same class. If the sum in a class is \(u\), its expected
ordered pair product equals \((u^2-L)/(L(L-1))\). Adding all
contributions gives
\[
          \mathbb E R(s)=\frac{\sum_{j,x}U_j(x)^2-4dL}{L-1}=0.
\]
Thus every remaining correlation vanishes in expectation.

Swapping two sites of one word changes any one \(R(s)\) by at most
eight. Expose the \(4m\) signs in their classes one at a time. Two
possible signs at the next position can be coupled by a transposition
of that position with one remaining site. The resulting exposure
martingale has increments bounded by eight, so
\(\Pr(|R(s)|>u)\le2\exp(-c u^2/m)\) for an absolute \(c>0\).
A union bound controls the maximum by \(O(\sqrt{m\log m})\) with
probability tending to one. Integrating the tail and summing gives
\(\mathbb E\sum_{s\ne0}R(s)^2=O(m^2)\). By Markov's inequality the
same words can meet both bounds and the entire exact quotient. The
expectation of a signed correlation here does not control the chance
that all the correlations vanish.

For odd \(m\) and symmetric tables the same conclusions hold for a
reflection-symmetric sampler. On each pair of opposite nonzero classes
choose the assignments by reflection after shuffling one class. In the
zero class fix the origin sign by parity and shuffle the signs on the
\((L-1)/2\) pairs uniformly. To check the expectations, first suppose
\(s\not\equiv0\bmod d\). Except when \(r+s=-r\bmod d\), the classes
at \(r,r+s\) are independently assigned. The possibly nonconstant
means in the zero class still sum to its prescribed value, while the
means in the other class are constant. For the one exceptional \(r\),
reflection identifies the two classes. The map \(t\mapsto-t-s\) on
the \(L\) sites of class \(r\) has exactly one fixed site. The sum of
expected products in that class is therefore
\[
             1+(L-1)\frac{U_j(r)^2-L}{L(L-1)}
                           =\frac{U_j(r)^2}{L},
\]
the same as for two independent classes of equal sum.

If \(s\ne0\bmod m\) is a multiple of \(d\), each nonzero class gives
the same expectation as before. In class zero, with sum \(u\), the
expected correlation is the same at every nonzero shift on its
\(L\)-cycle. Indeed two terms involve the fixed origin, one term
uses a site and its negative, and the remaining \(L-3\) terms use
two distinct nonzero reflection pairs. Within each of these three
types the expectation is constant by exchangeability. Summing over
all shifts gives \(u^2\), and the shift-zero term is \(L\), so the
common expectation is \((u^2-L)/(L-1)\), as required.
A transposition in the shuffled data now changes at most four
physical entries, and hence any \(R(s)\) by at most sixteen. The same
concentration and squared-error bounds follow.

### What must change at large conductors

Let \(F(\chi)\in\mathbb C^4\) be the Fourier vector of any quartet of
sign words at an \(m\)-th root \(\chi\), whether symmetric or not.
For \(d\mid m\), let \(\mu_d\) be the mean of \(F\) over the
\(\varphi(d)\) roots of order exactly \(d\). Every coordinate satisfies
\[
             |(\mu_d)_j|\le 2^{\omega(d)}m/d,
\]
where \(\omega(d)\) counts distinct prime factors. Indeed the class sums
on the \(d\)-cycle have magnitude at most \(m/d\). Their coefficients
in this average are \(c_d(x)/\varphi(d)\), where \(c_d(x)\) is the
sum of the primitive characters at \(x\). For \(d=p^a\) these values
are \(\varphi(d)\) at zero, \(-p^{a-1}\) at the \(p-1\) other multiples
of \(p^{a-1}\), and zero elsewhere. Thus \(\sum_x|c_d(x)|=2\varphi(d)\)
at a prime power. The Chinese remainder theorem multiplies the sums
for coprime moduli, proving the bound.

If every primitive root of order \(d\) has the required power \(4m\),
the exact variance identity gives
\[
 \frac1{\varphi(d)}\sum_{\operatorname{ord}\chi=d}
       \|F(\chi)-\mu_d\|_2^2
       =4m-\|\mu_d\|_2^2
       \ \ge\ 4m-4\bigl(2^{\omega(d)}m/d\bigr)^2.
\]
Consequently a common Fourier vector on those roots can work only if
\(d\le 2^{\omega(d)}\sqrt m\). This condition applies whenever all
four Fourier entries at one primitive root are rational, since Galois
conjugation then fixes them. For \(d\ge m^{1/2+\eta}\) and fixed
\(\eta>0\), the mean-square variation required is \(4m(1-o(1))\),
using \(2^{\omega(d)}=m^{o(1)}\) uniformly for \(d\mid m\). Thus
extending the integer Fourier vectors in this proof to all characters
is impossible for large \(m\). A completion using sign words must allow
their primitive Fourier values to vary with the character.

There is also a degree constraint when \(p\mid m\) is a prime greater
than \(\sqrt m\). For any quartet with \(\sum g_j^2=4m\), already at
least one Fourier entry at a primitive \(p\)-th root has algebraic
degree at least
\[
                      \frac{p-1}{2\sqrt m+m/p}.
\]
To see this, choose \(j\) with \(|g_j|\ge\sqrt m\) and compress its
word to a function \(U\) on \(C_p\). The Galois stabilizer \(H\) of
\(\widehat U(\zeta_p)\) acts by multiplication on the nonzero residues.
The function \(U\) is constant on its orbits. Indeed the Galois group
is abelian, so \(H\) fixes every conjugate Fourier value, and inversion
gives the invariance. Every such orbit has size \(|H|\). Hence
\(|H|\) divides \(g_j-U(0)\), a nonzero integer of absolute value at
most \(2\sqrt m+m/p\) because \(|U(0)|\le m/p<\sqrt m\). Taking the
index of \(H\) proves the claim. In particular, at prime lengths the
degree required in at least one word grows at least as \((1/2+o(1))\sqrt m\),
even if only the equation at the trivial character has been imposed.

### Passing to an even length

For a pair of words \(A(z),B(z)\), the polynomials
\(A(z^2)+zB(z^2)\) and \(A(z^2)-zB(z^2)\) have sign coefficients by
interleaving. At \(|z|=1\), their summed power is twice the original sum at
\(z^2\). Apply this to both pairs. At length \(2^v m\) it gives exact power
at every root whose \(2^v\)-th power was exact on the odd grid. The claims
about prescribed totals and symmetry above apply to the original odd length.
