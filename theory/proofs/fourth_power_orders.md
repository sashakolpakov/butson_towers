# Exact Hadamard orders from fourth powers, prime-power squares and the fixed design

For every positive odd integer $u$, the design of order $2524$ in the construction manuscript gives a real Hadamard matrix of order $2524u^4$. Every order in this family is congruent to four modulo eight. Infinitely many of these orders fall outside the seed and product rules counted in the theory manuscript, even after adding the Scarpis orders. This comparison makes no claim of priority for any individual Hadamard order.

## The input to the design

Muzychuk and Xiang construct a reversible Hadamard difference set in $K\times G$, where $K=C_2^2$ and $G$ is abelian of order $g=u^4$. For prime $u$ they take the additive group of a four-dimensional vector space. For general odd $u>1$ they use Turyn's composition on the same Klein four group, multiplying the odd group orders. The difference set has parameters $(4g,2g-u^2,g-u^2)$. [Muzychuk and Xiang, construction preceding Theorem 3.1 and proof of Theorem 3.5](https://arxiv.org/pdf/math/0501026)

Give a group element sign $-1$ if it belongs to the set, and $+1$ otherwise. The difference-set identity says that the autocorrelation of this sign function at any nonidentity shift is zero. Indeed, at such a shift there are $2(k-\lambda)$ sign disagreements, where $k=2g-u^2$ and $\lambda=g-u^2$, and $4g-4(k-\lambda)=0$. The autocorrelation at the identity is $4g$.

For each $i\in K$, let $W_i[x,y]$ be the sign of $(i,y-x)$, for $x,y\in G$. These four real sign matrices commute because they act by convolution on the abelian group $G$. They are symmetric because the difference set is reversible and $i=-i$. The autocorrelations at shifts $(0,h)$ yield
\[
  \sum_{i\in K} W_i^2=4gI.
\]
They therefore give a symmetric Williamson-type quadruple. The case $u=1$ uses four scalar signs. Substitution in the full $OD(2524;631,631,631,631)$ gives the claimed order by the manuscript's substitution proposition. The result also holds with $631$ replaced by any positive $t$ for which an $OD(4t;t,t,t,t)$ is given. [Manuscript, section on orthogonal designs and Williamson-type matrices](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex)

## A second family at the same power of two

The same fixed design gives \(H(2524\cdot9u^4)\) for every positive odd
\(u\). Here is the extra reversible difference set needed for Turyn's
composition. In \(\mathbb F_3^2\) take the four lines through zero. For
three of the four fibres take the line itself as the negative set. For
the fourth take the complement of its line. The four sign sums are
\(3,3,3,-3\). Their four Walsh coefficients on the Klein group all
have absolute value six. Each nontrivial additive character of
\(\mathbb F_3^2\) is trivial on exactly one line. Its sum on that line
is three and its sums on the other lines are zero. Thus exactly one
fibre has a nonzero sign coefficient at that character, of absolute
value six. All 36 character coefficients on the product group have
absolute value six. Fourier inversion proves the difference-set
condition, and every fibre is invariant under negation.

The numbers of negative signs in the fibres are \(3,3,3,6\).
Relabel them with the large fibre first or last as required in
Turyn's composition. The fourth-power difference set has the matching
three-small/one-large fibre sizes by Muzychuk and Xiang's construction.
Their composition retains reversibility and the same fibre-size pattern
on the common Klein group. Applying the substitution above gives the
second family. Its orders are disjoint from \(2524u^4\), since the
exponent of three has different residue modulo four. The order-36
difference set is classical. [Turyn composition and fibre sizes,
Theorem 3.3](https://arxiv.org/pdf/math/0501026) and [Momihara and
Xiang on Turyn's order-36 input](https://bpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2019/10/1-s2.0-S1071579719301042-main.pdf).

## Separation from the stated seed and product rules

Write $n=2524p^4$, where $p\ne631$ is a prime satisfying
\[
 p\equiv3\pmod4,\quad
 p\equiv1\pmod3,\quad p\equiv3\pmod7,\quad
 p\equiv5\pmod{11},\quad p\equiv1\pmod{13},\quad
 p\equiv3\pmod{23}.
\]
The Chinese remainder theorem and Dirichlet's theorem supply infinitely many such primes. The exponent of two in $n$ is exactly two. Doubling and every stated product with at least two nontrivial leaves increase this exponent, so the comparison grammar can reach $n$ only if it already contains $n$ as a seed. The grammar includes the manuscript's two fixed-design families, its plain family, both Paley constructions, and the specified completed-matrix products. [The source and product rules](scarpis_extension.md)

To exclude the seeds, the three candidate prime powers $2524p^4-1$, $1262p^4-1$, and $2p^4-1$ have the respective pairs of distinct prime divisors $(3,11),(7,13),(7,23)$. These exclude Paley I, Paley II, and stage zero of the two $\mathcal F$ families. The remaining $\mathcal G_{631}$ parameter $4p^4-1$ factors into the coprime integers $2p^2-1$ and $2p^2+1$, both greater than one.

At a positive stage, $Q^r(Q+1)$ would equal either $2p^4$ or $1262p^4$, for $r\ge1$ and a prime power $Q\equiv1\pmod4$. The underlying prime of $Q$ cannot be $631$, since it would occur to even exponent in $Q$ and only once in the target. The remaining possible prime is $p$, and coprimality with $Q+1$ forces $Q^r=p^4$. This gives $Q=1$ or $Q=1261=13\cdot97$, neither an allowed prime power. Finally $n\equiv1\pmod3$, while every Scarpis order $q(q+1)$ is congruent to zero or two modulo three. Adding finitely many individual seeds removes at most finitely many orders from the comparison. The same holds for finitely many fixed-base geometric families $ab^j$, since $p\mid ab$ for every intersection.

## A literal order-204444 construction

At \(u=3\) the four fibres have length 81. The replay stores their signs in
lexicographic order on the additive group \(\mathbb F_3^4\).
It checks every one of the 324 autocorrelations in the full difference
set, then checks symmetry, commutativity and the ordinary sum of the
four squared matrices. Substituting in the retained T631 design gives
entry and row access to the matrix of order \(2524\cdot81=204444\).
The certificate checks the design coefficients and samples six complete
endpoint rows. A separate order-324 control checks both dense integer
Grams. Run `python -m theory.code.fourth_power_orders` from the
repository root. [Entry recipe and literal fibres](../code/fourth_power_orders.py)
and [dense control](../tests/test_fourth_power_orders.py).

## A square in place of a fourth power

For every prime power \(q\equiv1\pmod4\) the fixed design gives an
ordinary Hadamard matrix of order \(2524q^2\). In every interval
\([X,cX]\) with \(c>1\) fixed, this supplies
\(\gg_c\sqrt X/\log X\) distinct orders outside the manuscript's
seed and product rules, even after adding the two fourth-power families
above and the Scarpis orders.

Let \(G\) be the additive group of \(\mathbb F_{q^2}\), of order
\(v=q^2\). Leung and Momihara exhibit four symmetric subsets
\(D_0,\ldots,D_3\) of \(G\) forming a difference family of type H.
This means that \(D_i=-D_i\) and that every \(h\ne0\) occurs
\(\lambda=\sum_i|D_i|-v\) times as an ordered difference of two
elements of the same \(D_i\), summed over the four sets.
[Leung and Momihara, Definition 1.2 and Theorem 4.1](https://arxiv.org/pdf/1809.05253#page=18)
The square-order Williamson input also has a direct construction by
[Xia, Xia and Seberry](https://documents.uow.edu.au/~jennie/WEBPDF/2005_07.pdf).

Set \(f_i(x)=1-2\mathbf1_{D_i}(x)\) and \(W_i[x,y]=f_i(y-x)\).
For \(h\ne0\) the sum of the four autocorrelations at \(h\) is
\[
    4v-4\sum_i |D_i|+4\lambda=0.
\]
At \(h=0\) it is \(4v\). The matrices are symmetric and commute by
convolution in \(G\), so \(\sum_i W_i^2=4vI\). Substituting in
\(OD(2524;631,631,631,631)\) proves the assertion. The same argument
gives \(H(4tq^2)\) for any supplied \(OD(4t;t,t,t,t)\). The factor
\(q^2\) is the number of additive field elements indexing each block.
One can realize the field as \(\mathbb F_q[T]/(P)\) for any irreducible
quadratic \(P\). Changing \(P\) preserves that cardinality. The signs
and their dot products are ordinary integers throughout. The argument
uses the difference counts within each of the four subsets.

For \(q=5\) take \(\mathbb F_{25}=\mathbb F_5[\alpha]/(\alpha^2-2)\)
with primitive element \(1+2\alpha\). In the explicit construction
preceding Theorem 4.1, the first set contains the nonzero elements
whose exponents to this base are \(2,3,6,9,10\bmod12\).
The other three sets shift these exponents by 3, 6 and 9. Index
\(a+b\alpha\) by \(5a+b\), with \(0\le a,b<5\). The membership bit
masks in this order are \(\mathtt{120865e},\mathtt{d085b2},
\mathtt{16303e},\mathtt{19cc2c}\) in base 16. Each has ten elements.
The sum of the four sign autocorrelations is 100 at zero and zero at
each of the other 24 shifts. This example supplies the blocks for order
\(63100=2524\cdot25\).

For the count restrict to primes \(p\) satisfying
\[
 p\equiv1\pmod{4\cdot3\cdot29\cdot13\cdot97},\qquad
 p\equiv2\pmod7,\qquad p\equiv3\pmod{17}.
\]
These are the reduced class \(4388281\bmod 52220532\).
At \(n=2524p^2\), the three possible Paley or initial-stage
prime powers \(2524p^2-1,\ 1262p^2-1,\ 2p^2-1\) have pairs of
distinct prime divisors \((3,29),(13,97),(7,17)\), respectively.
The fourth candidate factors as \(4p^2-1=(2p-1)(2p+1)\), with coprime
factors. At positive stages the two remaining equations are
\(Q^r(Q+1)=2p^2\) and \(Q^r(Q+1)=1262p^2\), with
\(Q\equiv1\pmod4\) an odd prime power and \(r\ge1\).
The prime below \(Q\) cannot be 631, since an even exponent would
be needed and the right side contains at most one factor of 631.
Discarding \(p=631\), coprimality with \(Q+1\) then gives \(Q^r=p^2\).
The resulting \(Q=1\) or \(Q=1261=13\cdot97\) is inadmissible.

As in the fourth-power comparison, \(v_2(n)=2\) rules out every
nontrivial product or doubling in the stated grammar, and
\(n\equiv1\pmod3\) rules out Scarpis. For \(p\ne3\), the valuation
\(v_p(n)=2\) excludes both \(2524u^4\) and \(22716u^4\).
The prime number theorem in this fixed progression, applied between
\(\sqrt{X/2524}\) and \(\sqrt{cX/2524}\), proves the count.
It compares explicit construction rules. Priority for individual
orders requires a separate literature check.

## A literal order-3,455,356 construction

Set \(q=37\). The [generator](../code/square_field_orders.py) builds the
four blocks on \(\mathbb F_{1369}\) using \(\alpha^2=2\) and primitive
element \(1+3\alpha\). Each negative set contains 666 elements, selected
from the 76 multiplicative cosets in the published recipe. Direct integer
convolution checks commutativity and the summed Gram at all 1,369 additive
displacements. The sum is 5476 at zero and zero everywhere else.
The four concatenated sign words, stored as signed bytes in order of
the label \(37a+b\) for \(a+b\alpha\), have SHA-256
\(\mathtt{e8d8ab7b50e53b86f1e4ac6a3c2884dd41c1cbd068b7bbc9c5b6787a6db3cb3e}\).

Substituting in the order-2524 design gives \(n=3455356\). The replay
checks all 6310 polynomial Gram coefficients of the design and reads
six full rows of the output, checking their signs and pairwise
orthogonality. The two input identities establish the Gram for the
entire matrix. The endpoint exposes individual entries and arbitrary
full rows. From the repository root run

~~~sh
python -m theory.code.square_field_orders
~~~

Although \(p=37\) is outside the progression used in the asymptotic
count, the same separation can be checked directly. The three seed
candidates factor as
\[
  n-1=3\cdot5\cdot230357,\qquad n/2-1=7\cdot246811,\qquad
  2p^2-1=7\cdot17\cdot23.
\]
The fourth is \((2p-1)(2p+1)=73\cdot75\). The positive-stage,
doubling, Scarpis and fourth-power exclusions above also apply.
This order lies outside the stated rules. Its global priority has
not been assessed.

## A shifted order from the same four fibres

Let \(u\) be any positive odd integer. For each of \(v=u^4\) and
\(v=9u^4\), there are four pairwise commuting symmetric sign matrices
of order \(2v+1\) whose squares sum to \(4(2v+1)I\). The Williamson
array gives a real Hadamard matrix of order \(4(2v+1)\). Substitution
in the fixed design of order 2524 gives another of order \(2524(2v+1)\).
In particular all four families have exact two-adic valuation two.
The symmetry assertion concerns the four input matrices. A Williamson
array built from them need not itself be symmetric.

Leung and Momihara already proved the ordinary orders \(4(2v+1)\)
for both fourth-power families and for \(v=q^2\) with \(q\equiv1\bmod4\)
a prime power. We give the four symmetric matrices themselves because
they can be used in the order-2524 design. The same substitution gives
\(H(2524(2q^2+1))\), as shown below. [Leung and Momihara, Theorem 1.9](https://arxiv.org/pdf/1809.05253#page=5)

We prove the statement for any reversible Menon difference set on
\(C_2^2\times G\), with \(G\) abelian of odd square order \(v=s^2\).
The difference sets of Muzychuk and Xiang supply \(v=u^4\), and Turyn's
composition with the order-36 set above supplies \(v=9u^4\). Translations
in the Klein group freely move the one large fibre to the required
position for that composition. For \(v=1\) the difference set consists
of a single element of the Klein group. The bordering step below is
Miyamoto's lemma in the form proved by Seberry and Yamada. Their
Corollary 18 also obtains width \(2v+1\) from conference data when
\(2v-1\) is a prime power. The four fibres here supply the hypotheses of
the lemma for every stated \(u\).
[Muzychuk and Xiang, Theorems 3.3 and 3.5](https://arxiv.org/pdf/math/0501026#page=4) ·
[Seberry and Yamada, Lemma 13 and Corollary 18](https://documents.uow.edu.au/~jennie/WEBPDF/134_1989.pdf#page=5)

**The four character sums.** Let \(f_1,\ldots,f_4\) be the sign
functions of the four fibres, negative on the difference set. For a
character \(\chi\) of \(G\), put
\(\widehat f_i(\chi)=\sum_x f_i(x)\chi(x)\). The four Walsh sums of
the vector \((\widehat f_i(\chi))_i\) are the character sums of the
full sign function on \(C_2^2\times G\). They have absolute value
\(2s\) by its zero off-origin autocorrelation, and are real by
reversibility. Inverting the four-by-four Walsh matrix leaves two
possibilities: one entry is \(\pm2s\) and the other three vanish, or
all four entries are \(\pm s\). This follows by applying the Walsh
matrix to a sign vector: an even number of negative entries gives
one nonzero component and an odd number gives four components of
absolute value two. For a nonprincipal \(\chi\), each fibre sum is
\(-2\sum_{x:f_i(x)=-1}\chi(x)\), twice an algebraic integer. The odd
integer \(s\) cannot occur, since the rational algebraic integers are
integers. At the principal character the four sums are odd, so all have
absolute value \(s\).

Orient the fibres by setting \(w_i(x)=f_i(0)f_i(x)\). They all equal
one at zero, and the individual absolute character sums just found
are unchanged. We need both their signs away from zero and their
means. Write \(D_i=\{x:w_i(x)=-1\}\), \(k_i=|D_i|\), and use
\(J=\sum_{x\in G}[x]\) in the group ring. Reversibility and
\(\sum_i w_i*w_i=4v[0]\) give
\[
          \sum_i D_i^2=v[0]+\left(\sum_i k_i-v\right)J .
\]
Modulo two, \(D_i^2=\sum_{x\in D_i}[2x]\). Doubling permutes \(G\),
and zero belongs to none of the \(D_i\). Comparing coefficients shows
that at every \(x\ne0\) an odd number of \(w_i(x)\) are negative.

Choose any sign vector \(d=(d_i)\) with two negative entries. The
function \(c_d=\tfrac12\sum_i d_iw_i\) vanishes at zero and has values
\(\pm1\) elsewhere, by this parity calculation. At every nonprincipal
character it has absolute transform \(s\), since just one fibre
contributes. Parseval gives
\[
        |\widehat c_d(1)|^2=v(v-1)-(v-1)s^2=0 .
\]
The three vectors \((1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)\) span
the space perpendicular to \((1,1,1,1)\). Thus the four oriented
fibre means are equal, each \(\pm s\). In particular \(c_d\) is a
symmetric conference core, with convolution square \(v[0]-J\).
Polhill previously constructed Paley-type partial difference sets at
both families of group orders. Wang showed that these give all
possible non-prime-power orders for such a set in an abelian group.
[Polhill (2010)](https://www.sciencedirect.com/science/article/pii/S0097316510000361) ·
[Wang (2019)](https://arxiv.org/abs/1908.07055)

**The bordering step.** Identify each function with its symmetric
Cayley matrix on \(G\). Define
\[
 \begin{split}
 a&=(w_1-w_2)/2,\qquad b=(w_3-w_4)/2,\\
 A&=(w_1+w_2)/2,\qquad B=(w_3+w_4)/2,\qquad c=A-B.
 \end{split}
\]
Take \(U=(I,a,b,c)\) and \(V=(c,A,B,I)\). All eight matrices commute.
Each pair \(U_i,V_i\) has disjoint supports whose union is the whole
square: \(c\) is zero exactly on the diagonal, and for two signs their
half-sum and half-difference have complementary supports. The row sums
of the four \(U_i\) are \(1,0,0,0\). At each nonprincipal character,
\(\widehat a^2+\widehat b^2=\widehat A^2+\widehat B^2=v\) and
\(\widehat c^2=v\). At the principal character \(a,b,c\) vanish
and both \(A,B\) have absolute sum \(s\). Thus
\[
       \sum_i U_i^2=(2v+1)I-2J,\qquad
       \sum_i V_i^2=(2v+1)I ,
\]
where \(J\) is now the all-ones matrix.

For a literal construction, set
\[
 S_i=\begin{pmatrix}U_i+V_i&U_i-V_i\\U_i-V_i&U_i+V_i\end{pmatrix},
 \qquad
 X_i=\begin{pmatrix}1&\sigma_i{\bf1}^{\mathsf T}\\
                     \sigma_i{\bf1}&S_i\end{pmatrix},
 \quad (\sigma_1,\sigma_2,\sigma_3,\sigma_4)=(-1,1,1,1).
\]
Each \(X_i\) is a symmetric sign matrix. The two subspaces
\((z,z)\) and \((z,-z)\) reduce \(S_i\) to \(2U_i\) and \(2V_i\),
respectively. Hence the \(S_i\) commute and their squares sum to
\(4(2v+1)I_{2v}-4J_{2v}\). Their row sums \(r_i\) are \(2,0,0,0\).
The \(X_i\) commute since \(1-r_i=\sigma_i\), which gives equality
of the mixed border entries in \(X_iX_j\) and \(X_jX_i\). In the
sum of their squares the four border columns restore \(4J_{2v}\),
and the off-diagonal border vanishes since
\(\sum_i\sigma_i(1+r_i)=0\). This proves the required identity.
[Seberry and Yamada, detailed proof of the bordering lemma](https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf#page=23)

**Prime-power squares.** Let \(q\equiv1\bmod4\) be a prime power,
\(v=q^2\), and \(D_0,\ldots,D_3\) the four symmetric sets on the
additive group of \(\mathbb F_{q^2}\) in Leung and Momihara's
Theorem 4.1. Write \(f_i=J-2D_i\) for the four sign matrices.
Type H gives \(\sum f_i^2=4vI\). Their condition (d3), using symmetry
and commutativity of the Cayley matrices, reads
\[
       2(D_0D_2+D_1D_3)=(\textstyle\sum_i |D_i|-v+1)J .
\]
Consequently \(f_0 f_2+f_1 f_3=2J\). Use the pairs \((f_0,f_2)\)
and \((f_1,f_3)\) for the half-sums \(A,B\) and half-differences
\(a,b\). Adding and subtracting the two displayed Gram identities gives
\[
                    a^2+b^2=vI-J,\qquad A^2+B^2=vI+J .
\]
The first identity forces both \(a\) and \(b\) to annihilate \({\bf1}\).
Here take \(c[x,y]\) to be the quadratic character of \(y-x\) in
\(\mathbb F_{q^2}\), extended by zero at zero. This symmetric Paley
core annihilates \({\bf1}\) and satisfies \(c^2=vI-J\). The same
\(U,V,S_i,X_i\) now give four symmetric Williamson-type matrices of
order \(2q^2+1\). This argument uses (d3) and the field character
directly. It applies to the prime-square sources whether or not their
four fibres form a full reversible Menon difference set.
[Leung and Momihara, Definition 1.7 and Theorem 4.1](https://arxiv.org/pdf/1809.05253#page=4) ·
[Paley's quadratic-character construction](https://doi.org/10.1002/sapm1933121311)

The frozen four-fibre input on \(\mathbb F_3^4\) gives \(v=81\)
and \(2v+1=163\), although \(2v-1=7\cdot23\). The replay checks
the signs, symmetry, six commutators and sum of squares of the four
order-163 matrices, then both full integer Grams of the order-652
Williamson array. It also checks the four lines on \(\mathbb F_3^2\)
and their order-19 blocks, and the prime-square construction at
\(q=5\) and width 51. The unscaled orders have the earlier source
given above. Priority for the structured and fixed-design
specializations is unassessed.

~~~sh
python -m pytest -q theory/tests/test_fourth_power_orders.py -k shifted
~~~

**Comparison with the earlier source rules.** For each fixed \(c>1\),
at least a constant multiple of \(X^{1/4}\) of the orders
\(n=4(2u^4+1)\) in \([X,cX]\) lie outside the earlier manuscript's
specified seeds and completed-matrix products, even after adjoining
the Scarpis orders. To see this, take odd \(u\) in the single
progression specified by
\[
 u\equiv0\pmod{5\cdot631},\quad u\equiv1\pmod{11},\quad
 u\equiv2\pmod{131},\quad u\equiv3\pmod{7\cdot23}.
\]
The Chinese remainder theorem applies because the moduli, including
two, are pairwise coprime. At two-adic valuation two, the stated rules
can only give a seed. The factor 631 is absent since \(n\equiv4\bmod631\).
Paley I would require the prime power \(n-1=8u^4+3\), which has the
two distinct prime divisors 11 and 131. For Paley II and stage zero of
the plain family the required prime power is
\[
             n/2-1=4u^4+1=(2u^2-2u+1)(2u^2+2u+1).
\]
These factors are coprime: a common odd prime would divide their
difference \(4u\), but each is one modulo \(u\). Both exceed one for
\(u>1\).

Write \(k=n/4=2u^4+1\). Each prime \(p\mid k\) is odd and
\((2u^2)^2\equiv-2\bmod p\), so quadratic reciprocity gives
\(p\equiv1,3\bmod8\). At a positive stage of the plain family we
would have \(k=Q^r(Q+1)/2\), with \(Q\equiv1\bmod4\) a prime power
and \(r\ge1\). Since \(k\equiv3\bmod4\), this forces
\(Q\equiv5\bmod8\), impossible for a prime power dividing \(k\).
Finally \(1+4n\equiv2\bmod5\) excludes the Scarpis formula \(q(q+1)\),
for which \(1+4n=(2q+1)^2\). The last congruence for \(u\) also makes
\(2u^4-1\) divisible by 7 and 23, excluding the prime-power input of
Seberry and Yamada's Corollary 18 at \(v=u^4\).

The interval of \(u\) producing these orders has length
\(\big((cX-4)/8\big)^{1/4}-\big((X-4)/8\big)^{1/4}\asymp_c X^{1/4}\).
The progression occupies a fixed fraction of it, and the resulting
orders are distinct. Extra finite seed lists remove only finitely many
orders. Any fixed finite collection of geometric lists removes
\(O(\log X)\) through \(cX\). This comparison is with the named rules
of the earlier manuscript.
[Definition of the comparison grammar](scarpis_extension.md)

The prime-square family gives \(\gg_c\sqrt X/\log X\) distinct
unscaled orders in the same comparison. For \(n=4(2p^2+1)\), take
primes \(p\equiv1\bmod{4\cdot5\cdot11\cdot631}\),
\(p\equiv2\bmod{7\cdot17}\) and \(p\equiv4\bmod131\).
These specify one reduced class. The factor 631 is absent, and
\(n-1\) is divisible by 11 and 131. Now \(n/2-1=4p^2+1\) is
divisible by 5 and 17. Positive stages are excluded by the same
\(-2\) argument with \(k=2p^2+1\). Here \(1+4n=32p^2+17\)
is five modulo seven, a quadratic nonresidue. The prime number
theorem in the fixed class gives the count between
\(\sqrt{(X-4)/8}\) and \(\sqrt{(cX-4)/8}\).

## How many shifted square orders lie outside the earlier formulas?

For each fixed \(c>1\), at least a constant times \(\sqrt X/\log X\)
distinct orders \(n=2524(2p^2+1)\) in \([X,cX]\) lie outside all of
the following collections together: the earlier manuscript's stated seeds
and completed-matrix products, the Scarpis orders, the three unshifted
families \(2524q^2,2524u^4,22716u^4\) above, and the order families
listed in Leung and Momihara's Theorem 1.9. Here \(p\equiv1\pmod4\)
is prime. Other Hadamard constructions may reach some of these orders.
[Earlier seed and product rules](scarpis_extension.md) ·
[Leung and Momihara, Theorem 1.9](https://arxiv.org/pdf/1809.05253#page=5)

Put \(k=2p^2+1\). The exact two-adic valuation of \(2524k\) is two.
Consequently only seeds can contribute in the earlier product rules.
The direct Paley and stage-zero tests ask whether one of
\(2524k-1,1262k-1,4k-1,2k-1\) is a prime power. In addition to
\(p\equiv1\bmod4\), prescribe the following residues. Each row
gives two distinct prime divisors of the corresponding integer.

| Integer | First residue of \(p\) | Second residue of \(p\) |
|---|---|---|
| \(2524k-1\) | \(2\bmod5\) | \(2\bmod7\) |
| \(1262k-1\) | \(5\bmod11\) | \(2\bmod41\) |
| \(4k-1\) | \(5\bmod29\) | \(9\bmod31\) |
| \(2k-1\) | \(4\bmod13\) | \(2\bmod17\) |

The moduli are pairwise coprime and all the residues are units. The
prime number theorem in the resulting fixed progression gives
\(\gg_c\sqrt X/\log X\) primes in the range producing
\(X\le2524(2p^2+1)\le cX\). Distinct primes give distinct orders.

A positive-stage seed would satisfy \(n=h(Q+1)Q^r\), with
\(h=2\) or \(1262\). For \(r\ge2\) there are only
\(O_c(X^{1/3}\log X)\) such orders even allowing every integer
\(Q\ge2\). For \(r=1\), putting \(y=2Q+1\) gives
\(y^2=(4/h)n+1\). The Scarpis formula has the same test with
\(h=1\). Each is an equation \(y^2-Bp^2=C\) with fixed positive
integers \(B,C\).

Any one such equation has only \(O_{B,C,c}(\log X)\) positive solutions
with \(p=O_c(\sqrt X)\), even without primality. Order the solutions
by \(y+p\sqrt B\). For two distinct solutions let \(r>1\) be the
ratio of the larger quantity to the smaller. Then
\[
       r-r^{-1}=2\sqrt B\,|p'y-py'|/C\ge 2\sqrt B/C .
\]
The determinant is nonzero since two proportional positive solutions
with the same nonzero norm coincide. Successive quantities thus grow
by a factor bounded away from one.

All three unshifted families have the form \(2524s^2\), whereas
\(2p^2+1\equiv3\bmod8\) cannot be a square. In Leung and Momihara's
Theorem 1.9 only \(4(2v+1)\) has two-adic valuation two. Apart from
three fixed values their \(v\) is a square, including
\(9u^4=(3u^2)^2\). Equality forces \(s^2-631p^2=315\) and thus
discards only logarithmically many orders. Finite seeds and finitely
many geometric lists cost \(O(\log X)\) more. All deletions together
are \(o(\sqrt X/\log X)\), which proves the claim.
