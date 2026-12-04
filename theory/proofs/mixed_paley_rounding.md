# When the mixed Gram equations force a full Hadamard square

Take a real Hadamard matrix \(A\) of order \(a\), and use the prime
Paley matrix of order \(b=p+1>a\) on both sides of the join. Write
\(d=b-a\), \(n=a+b\), and \(L=b/2-d>0\). In each copy retain \(a\)
rows, called \(B,C\), and call the omitted rows \(D,E\). The retained
rows can be independently reordered and signed. A proposed corner
\(Z\) has signs in every cell. Its mixed row and column Gram blocks are
\[
 X=\begin{pmatrix} A&B\\ C^{\mathsf T}&Z\end{pmatrix},\qquad
 M=AC+BZ^{\mathsf T},\qquad N=A^{\mathsf T}B+CZ .
\]
The two mixed systems are linear in \(Z\).

At every sufficiently large \(4\mid n\) the orders can be chosen with
\(d=O(n^{21/40})\). With the interval omissions below, we prove a
sufficient rounding test whose total squared-error threshold is of
order \(n^{5/4}\). It also tests the two mixed systems. On all but
\(O_K(X_0/(\log X_0)^K)\) admissible orders in \([X_0,2X_0]\), for
every fixed \(K>0\), the mixed test alone suffices: as soon as both
mixed systems hold for a sign square, all its remaining rows and
columns are perpendicular. At these widths every individually feasible
line has its signs fixed by the same real array. Testing
\(O(d\log(2d))\) complete lines on each axis, selected from the
exterior as below, suffices. Producing an exterior that passes the
individual tests remains open.

## The mixed defects detect one another

For a matrix \(T\), let \(\#T\) count its nonzero entries. At every such
join, with any choices of deleted rows,
\[
                    M=N=0\quad\text{or}\quad \# M+\# N\ge L.       \tag{1}
\]
In fact, if both blocks are nonzero, their total support is at least
\(2(L-1)\) when \(L\ge2\).
The top left block of \((XX^{\mathsf T}-nI)X=X(X^{\mathsf T}X-nI)\)
gives \(M C^{\mathsf T}=B N^{\mathsf T}\). Let \(i\) and \(j\) be
the numbers of nonzero rows of \(M,N\), respectively. If \(v\) is a
nonzero row of \(M\), then \(Cv^{\mathsf T}\) vanishes outside the
\(j\) nonzero row labels of \(N\). The full Paley transform of
\(v^{\mathsf T}\) therefore has support at most \(d+j\).

For the full Paley matrix \(H\), every nonzero real \(u\) satisfies
\[
                 |\operatorname{supp}u|+|\operatorname{supp}Hu|
                            \ge b/2 .
\]
For a vector whose finite part is nonzero this follows by applying
Tao's prime Fourier uncertainty theorem to the combination of the
finite input and finite output that vanishes on one quadratic
frequency class. If the input is supported at infinity only, its
image has all \(b\) entries nonzero. The estimate is invariant under
signed permutations and also holds for the transpose by invertibility
and \(H^{\mathsf T}H=bI\).
[Paley support calculation](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions) ·
[Tao, Theorem 1.1](https://arxiv.org/pdf/math/0308286#page=2)

Consequently every nonzero row of \(M\) has at least
\(\max(1,L-j)\) nonzero entries. Transposition gives the bound
\(\max(1,L-i)\) for the nonzero rows of \(N\). If just one block
is nonzero this proves (1). If both are nonzero and
\(1\le i,j\le L-1\), the bilinear lower bound
\(i(L-j)+j(L-i)\) takes its minimum on this rectangle at a vertex;
that minimum is \(2(L-1)\). If \(i\ge L\) and \(j\le L-2\), the
first block alone has at least \(2L\) nonzeros. When \(i\ge L\)
and \(j\ge L-1\), the sum is at least \(i+j\). Exchanging the
blocks covers the remaining case.

There is also an energy gap
\[
          M=N=0\quad\text{or}\quad \|M\|_F^2+\|N\|_F^2\ge16L .      \tag{2}
\]
The native rows all have the same product of signs since they are
mutually perpendicular and \(4\mid n\). The analogous assertion
holds for the native columns. If every other row and column agrees
with the native sign product on its axis, all entries of \(M,N\) are
divisible by four and (1) proves (2). Otherwise let \(s,t\) count
the exceptional row and column products. Both equalities
\((-1)^s=\prod_{ij}X_{ij}=(-1)^t\) follow by multiplying lines,
so \(s+t\ge2\). Every exceptional row or column has inner product
\(2\bmod4\) with every native partner. Hence the energy is at least
\(4a(s+t)\ge8a\ge16L\).

A second test counts failed pairs wholly within the lower rows and
within the right columns. Write \(U_{\rm pair}\) for their total
unordered count. When \(M=N=0\), a nonzero lower Gram defect has
every column in the span of \(E^{\mathsf T}\) and every row in the
same span after transposition. Every nonzero vector there has
support at least \(L\), by the Paley support inequality. A nonzero
column therefore gives at least \(L\) nonzero rows, each of weight
at least \(L\). The column Gram obeys the same bound using \(D\),
and the two Grams vanish together because \(X\) is square. Their
diagonals have no defects. Thus under *any* law of sign corners,
even one allowing errors in both mixed systems,
\[
 \Pr(X\text{ is Hadamard})
 \ \ge\ 1-\frac{\mathbb E(\# M+\# N)}{L}
          -\frac{\mathbb E U_{\rm pair}}{L^2}.
\]
This argument permits arbitrary omitted rows in both donors.
[Support of the remaining Gram defect](join_corner_decoding.md#the-remaining-gram-equations)

## A larger Gram defect after the mixed equations vanish

Suppose the \(d\) omitted rows in each source are finite and lie in
a half-width interval, as in the two-sided Paley construction. The
integer span of the columns of each omitted-row panel then contains
\(2\mathbb Z^d\). In fact this interval condition is needed on only
one of the two panels for the argument below; impose it on \(E\).
[Interval lattice and its integer inverse](two_sided_paley_panel.md#the-unique-possible-sign-completion)

When \(d<\sqrt p\), every choice of the \(d\) omitted row labels
has this lattice property. For completeness let \(S\) be any set of
\(d\) labels, adjoin the all-ones column to the binary incidence
columns \((1-H_{*,k})/2\), and restrict to \(S\). The integer span
of that augmented array contains \(b\mathbb Z^d\) by the sign
Gram. Full row rank at every prime dividing \(b\) makes this span
\(\mathbb Z^d\); multiplying by two then gives \(2\mathbb Z^d\)
in the sign-column span. At an odd prime dividing \(b\), a relation
would be a dual word of the full Paley column code, supported on
\(S\). Its minimum nonzero weight is at least \(1+\lceil\sqrt p\rceil\)
by the extended quadratic-residue square-root bound. In characteristic
two the relation has even support because of the ones column. Its
finite support \(U\) must be nonempty; put \(s=|U|\). At every
finite label \(x\notin U\) the binary relation gives
\(\prod_{i\in U} H_{ix}=1\). The product equals the character of
a square-free polynomial up to a fixed sign. Thus \(p-s\le(s-1)\sqrt p\)
by Weil's bound, forcing \(s\ge\sqrt p\). This too contradicts the
size of \(S\). For product vectors involving the infinity row, its
three distinct finite partners give a cubic character sum and at most
four corrections, within the same coherence bound \(\mu\).
[Augmented integer lattice test](random_paley_row_lattice.md#the-finite-field-tests-for-the-integer-lattice) ·
[Minimum weight at the odd primes](paley_join_integrality_probability.md#odd-primes-dividing-b)


Suppose \(M=N=0\). Write \(W=EZD^{\mathsf T}/b\). Orthogonality
of the two donor bases gives
\[
 XX^{\mathsf T}-nI=0_a\oplus E^{\mathsf T}K E,\qquad
 K=(WW^{\mathsf T}-nI_d)/b .
\]
Indeed \(Z=-C^{\mathsf T}A^{\mathsf T}B/b+E^{\mathsf T}WD/b\).
The mixed terms in the lower Gram cancel. The physical lower defect
\(\Delta=E^{\mathsf T}K E\) has diagonal zero; its off-diagonal entries
are divisible by four because every row is perpendicular to a fixed
native row other than itself and thus has the common row parity.
Equivalently, dephase a globally perpendicular native row to all plus:
all other rows then have \(n/2\) minus signs.
[Residual Gram identity](join_corner_decoding.md#the-remaining-gram-equations)

Take an integer \(U\) with \(EU=2I_d\). Then \(4K=U^{\mathsf T}\Delta U\)
has entries divisible by four, with diagonal divisible by eight by
symmetry and the zero diagonal of \(\Delta\). Hence \(K\) is integral
with even diagonal. Also \(K+2I=(WW^{\mathsf T}+dI)/b\) is positive
definite. Thus its predecessor \(K\) has nonnegative diagonal, and
\(0=\operatorname{tr}\Delta=b\operatorname{tr}K\) gives
\(K_{ii}=0\) for every \(i\).

Write \(e_i\) for row \(i\) of \(E\), and \(v_{ij}=e_i\circ e_j\)
for the entrywise products, \(i<j\). The diagonal equation in
physical coordinates now says
\[
                         \sum_{i<j}K_{ij}v_{ij}=0.                   \tag{3}
\]
Each \(v_{ij}\) has squared norm \(b\). Two distinct products that
share one row are orthogonal. For disjoint pairs their inner product
has absolute value at most \(\mu=3\sqrt p+5\). In the unpermuted
finite block the entries are \(\chi(i-x)-\delta_{ix}\). Away from
four roots their product is the quadratic character of a polynomial
with four distinct linear factors. Weil's bound for the full character
sum is \(3\sqrt p\). At the four roots and at the infinity column
the correction has magnitude at most five in total. Row signs and
a common signed column permutation preserve these absolute inner
products. [Weil's character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/)

If (3) is nonzero in its coefficients, take its inner product with
a \(v_{ij}\) for which \(|K_{ij}|\) is maximal. The number \(m\)
of nonzero unordered coefficients satisfies \(b\le(m-1)\mu\).
Put \(m_0=\lceil1+b/\mu\rceil\). Integrality and
\(EE^{\mathsf T}=bI\) now give
\[
 X\text{ is Hadamard}\quad\text{or}\quad
  m\ge m_0,\qquad
       \|XX^{\mathsf T}-nI\|_F=b\|K\|_F\ge b\sqrt{2m_0}.             \tag{4}
\]
In particular, if \(\binom d2<m_0\), a sign corner satisfying
both mixed equations is automatically a full Hadamard completion.
This conclusion concerns any signs and matching of the retained
donors with \(A\).

One may also start with the integral residual parameter \(W\) of
the two-sided Paley construction, imposing its corner congruence
modulo \(2b\) on the two complementary half-width panels. The
construction then yields an odd integer square satisfying both mixed
equations. Its trace excess \(\|W\|_F^2-nd\) is nonnegative and
is a multiple of \(2b\). Thus \(\|W\|_F^2<nd+2b\) forces every
physical entry to be a sign. When \(\binom d2<m_0\), (4) now
gives the full Gram as well. On these splits it suffices to test
the congruence and this scalar norm bound.
[Congruence and trace calculation](two_sided_paley_panel.md#a-gap-for-the-norm-of-a-congruence-compatible-corner)

## Repairing one wrong sign in the corner

Assume the columns of each omitted donor panel generate a lattice
containing \(2\mathbb Z^d\), and \(d=o(b)\). This holds for the
interval omissions just used. For all sufficiently large \(b\), if
\[
                         {\cal E}=\|M\|_F^2+\|N\|_F^2<8b,             \tag{5}
\]
then either \(M=N=0\) or one explicitly identified corner sign can
be flipped to make both blocks zero. In the second case
\({\cal E}=8a\). On the splits with \(\binom d2<m_0\) this procedure
produces a full Hadamard matrix. On the other splits one can use
(4) after the flip. For example the two sufficient inequalities
are \(bh<8b\) and \(\sqrt{D_F}+2<\sqrt{r_n}\), with the notation
of the rounding test below.

First suppose the sign products are constant on each axis. If both
mixed blocks are nonzero, their squared energy is at least
\(32(L-1)>8b\) by the two-block bound above. If only \(M\) is nonzero,
each of its rows \(v\) satisfies \(vC^{\mathsf T}=0\), thus \(v=gE\)
for a real row \(g\). With \(EU=2I\) integral as above,
\(2g=vU\) is divisible by four, so \(g=2s\) is even integral.
Every \(v_j\) is divisible by four and \(E\) consists of signs, so
\(\sum s_i\) is even. If \(s\ne0\), its squared norm is at least two,
giving \(\|v\|^2=b\|g\|^2\ge8b\). The same proof uses \(D\) when
only \(N\) is nonzero.

Now let \(s,t\) be the exceptional product counts on the two axes.
They have the same parity. Each exceptional line costs \(4a\) in the
energy, and \(16a>8b\) for these orders. Therefore \(s+t=2\).
Write \(M_0,N_0\) for the two blocks with their exceptional columns
set to zero. The exceptional columns already cost \(8a\), and all
other entries are multiples of four, so
\[
                \#M_0+\#N_0\le({\cal E}-8a)/16<d/2 .
\]
If the two exceptional lines are rows, every row of \(M\) has
at most \(2+\#M_0\) nonzeros and \(N\) has at most \(\#N_0\)
nonzero rows. Any nonzero row of \(M\) would require their sum
to be at least \(L\), a contradiction. The case of two exceptional
columns is ruled out by transposition.

It remains to consider one exceptional lower row \(r\) and one
exceptional right column \(c\); use their indices within the
corner. For a native row index \(i\) outside the nonzero rows of
\(M_0\) and a native column index \(j\) outside those of \(N_0\),
the compatibility identity reduces to
\[
                        M_{ir}C_{jr}=B_{ic}N_{jc}.
\]
There are \(a-O(d)\) allowed indices on either side. Thus a common
\(\lambda\) satisfies \(M_{ir}=\lambda B_{ic}\) and
\(N_{jc}=\lambda C_{jr}\) on these index sets. It is \(2\bmod4\).
A value with \(|\lambda|\ge6\) would by itself cost at least
\(36(a-O(d))>8b\). Therefore \(\lambda=\pm2\).

Subtract \(\lambda\) from corner entry \((r,c)\). The corrected
\(M,N\) have total support at most \(2(\#M_0+\#N_0)<d<L\): away
from the previous exceptional columns the entries are those of
\(M_0,N_0\), and the exceptional-column remainders are confined
to their nonzero native rows. The support proof of (1) used only the
top two Gram blocks and their compatibility. It applies to a
real-valued corner too. Both corrected mixed blocks therefore vanish.

If this change had produced an entry of absolute value three, the
new square would have only odd entries, with trace excess exactly
eight. The same mixed-equation decomposition gives its lower
row Gram defect \(E^{\mathsf T}K E\). Every entry of this defect
is divisible by four and each diagonal entry is divisible by eight.
For the off-diagonal statement, dephase a globally perpendicular
native row and replace each odd entry by the sign congruent to it
modulo four. Every other row has weight \(n/2\bmod 2\) in minus
signs, so the dot products vanish modulo four. Since \(EU=2I\),
\(4K=U^{\mathsf T}E^{\mathsf T}K E U\) again gives integral
\(K\) with even diagonal. The trace excess \(b\operatorname{tr}K\)
is a multiple of \(2b>8\). This contradiction shows that the change
was a sign flip. Returning to the original square gives exactly
\(M_{*,r}=\lambda B_{*,c}\), \(N_{*,c}=\lambda C_{*,r}\) and no
other mixed defects, proving \({\cal E}=8a\).

## Repairing a rectangle with many failed equations

There is a second repair that places no pointwise bound on the
failed dot products. Let \(R\) be the set of lower rows with a
nonzero column in \(M\), and \(J\) the set of right columns with a
nonzero column in \(N\). Suppose
\[
           |R|<L,\qquad 2^{|J|}(|J|\sqrt p+d+1)=o(p).
                                                                    \tag{6}
\]
The transposed version interchanges the two axes. Write \(j=|J|\).
At the all-order split \(d=O(b^{21/40})\), the second bound holds
for \(j\le c\log_2 b\) with any fixed \(c<19/40\).

There is a unique real correction supported on \(R\times J\) that
repairs all mixed equations, and every correction entry is an
even integer. At the almost-all splits from the next section, the
corrected square is Hadamard. Thus the number of lower rows needing
repair can approach \(b/2\) when the affected right columns are few.

For the proof, \(C_R\) denotes the columns of \(C\) indexed by \(R\),
and \(B_J\) those of \(B\) indexed by \(J\). The real Paley support
inequality gives \(C_R\) full column rank because \(|R|<L\).
It gives \(B_J\) full column rank as well. Compatibility reads
\(M_{:,R} C_R^{\mathsf T}=B_J N_{:,J}^{\mathsf T}\). Apply a right
inverse of \(C_R^{\mathsf T}\) to see that \(M_{:,R}=B_J V^{\mathsf T}\)
for a unique \(|R|\)-by-\(j\) array \(V\). Since \(B_J\) is injective,
\(N_{:,J}=C_R V\). Subtracting \(V\) from the corner on \(R\times J\)
repairs both blocks. Empty index sets give zero mixed blocks by
the same identity and injectivity.

Every projective sign pattern on \(J\) occurs among the retained rows
of \(B_J\) for all large \(p\). For \(s\le j\) finite column labels
and a prescribed sign pattern, expand
\(2^{-s}\prod_{\ell}(1+\epsilon_\ell\chi(x-\ell))\) and sum on
\(x\in\mathbb F_p\). The empty term gives \(p/2^s\). Weil's bound
on every nonconstant term bounds the combined error by \(s\sqrt p\).
Dropping the at most \(s\) roots and \(d\) omitted rows leaves a
positive count by (6). The infinity column, if requested, is
constant before the row switches. The calculation then supplies
every pattern with its infinity sign fixed. Row switches preserve
the projective patterns. Differences and sums of pairs of patterns
show that the integer span of the rows contains \(2\mathbb Z^j\).
This also holds when \(j=1\).

For a representation \(y^{\mathsf T}B_J=2e_k^{\mathsf T}\) with
integer coefficients, \(\sum_i y_i\) is even by parity. Entries
down any one column of \(M\) all agree modulo four, since the
native rows have one sign product. Hence \(y^{\mathsf T}M_{:,r}\)
is divisible by four for every \(r\), and \(2V_{rk}\) is divisible
by four as claimed. The corrected square \(X'\) is odd.

Use interval omissions on \(D\), or any choice for which its
column span contains \(2\mathbb Z^d\). The corrected column
Gram defect is \(0_a\oplus D^{\mathsf T}K'D\), with
\(K'=((W')^{\mathsf T}W'-nI)/b\) for its corrected residual
parameter \(W'\). Its entries before taking the small Gram
are ordinary odd integers, so the preceding integral argument
applies: \(K'\) is integral with even nonnegative diagonal.
Outside \(J\), the diagonal of the physical defect vanishes since
the entire column there is still signed. On these \(b-j\) positions
we have the relation
\[
   (\operatorname{tr}K')\mathbf1+
        2\sum_{\ell<m}K'_{\ell m}(D_{\ell,*}\circ D_{m,*})=0.
\]
After restriction each of the displayed vectors has squared norm
\(b-j\), and distinct vectors have inner product of magnitude at
most \(\mu+j\), including the constant vector. Consequently
\[
                   \binom d2(\mu+j)<b-j                              \tag{7}
\]
makes them independent by the largest-coefficient argument. This
holds on the almost-all splits with (6). It forces \(\operatorname{tr}K'=0\)
and all off-diagonals to vanish. Nonnegative diagonals then give
\(K'=0\). Every column of the odd square \(X'\) now has squared norm
\(n\), so all its entries are signs. This proves the exact repair.

At the all-order split one can also repair to signs under the
energy bound \(\|M\|_F^2<b(b-dj)\). Indeed
\(B_J^{\mathsf T}B_J=bI-D_{:,J}^{\mathsf T}D_{:,J}\succeq (b-dj)I\)
and \(dj=o(b)\) here. Hence \(\|V\|_F^2<b\). Replacing an old sign
\(z\) by \(z-v\) for an even integer \(v\) increases its square
by at most \(2v^2\). Thus the total trace excess is nonnegative
and at most \(2\|V\|_F^2<2b\); it is \(b\operatorname{tr}K'\),
a multiple of \(2b\). It vanishes, so the corrected square is
signed and satisfies both mixed systems. At all widths the
rounding test below now gives full orthogonality if
\(\sqrt{D_F}+\|V\|_F<\sqrt{r_n}\), assuming interval lattice on
the side used for (4). The corrected squared distance is bounded
using the triangle inequality.

### Arbitrary damaged labels up to the square-root scale

At the almost-all splits, (6) can be replaced by
\[
                     |R|<L,\qquad d+j-1<\sqrt p,\qquad
                     d+j=o(p).
\]
The last condition is automatic from the middle one. In particular
one may take any \(j\le c\sqrt p\) with fixed \(c<1\). Condition
(7) still holds when \(d=O(p^{1/15+\epsilon})\) and
\(1/15+\epsilon<1/4\). This repairs a rectangle containing
order \(n^{3/2}\) cells with arbitrary locations of its projections.

Here is the integer rank argument that replaces the sign-pattern
count. We can take \(j\ge1\). A projective Paley equivalence sends
a chosen column in \(J\) to infinity; it only permutes or switches
the row and column labels and preserves the parity lattice. On the
remaining \(j-1\) finite labels use the incidence entries
\(D^{\rm inc}_{xy}=(1-\chi(x-y)+\delta_{xy})/2\), with zero
in the infinity row. To get the sign-row lattice containing
\(2\mathbb Z^j\), it suffices that the cropped rows of
\([\,\mathbf1,\ D^{\rm inc}_{*,J\setminus\{\infty\}}\,]\) span
\(\mathbb Z^j\). This follows by taking the sign-coordinate map
\((c,v)\mapsto(c,c\mathbf1-2v)\). We verify independence of its
columns modulo every prime \(\ell\), before taking this map.
[Projective equivalence and the incidence array](random_paley_row_lattice.md#symmetry-of-the-row-dependence-tests)

A putative column relation has coefficients \((\lambda,f)\), with
the finite word \(f\) supported on \(j-1\) labels. On \(\mathbb F_p\)
write \(g=\lambda+\kappa*f\), where
\(\kappa(x)=(1-\chi(x)+\delta_{x0})/2\) as an integer function
before reduction. The \(d\) omitted rows are the only possible
support of \(g\). If \(f=0\) then also \(\lambda=0\).

For \(\ell\ne p\), take Fourier transforms in a splitting field
of characteristic \(\ell\) containing the \(p\)-th roots of unity.
The two nonzero quadratic frequency classes give two distinct values
\(u,v\) of \(\widehat\kappa\). In odd characteristic their difference
is a unit multiple of the quadratic Gauss sum with square \(-p\);
in characteristic two their sum is one by summing the nonzero
\(p\)-th roots and partitioning them into the two classes.
Consequently if \(f\ne0\), one of \(g-uf,g-vf\) is nonzero,
and its Fourier transform vanishes on one nonzero quadratic class.
Its spatial support has size \(s\le d+j-1<\sqrt p\).
[Fourier calculation in every characteristic](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel)

In fact no such nonzero word \(h\) of weight \(s<\sqrt p\) exists.
For every nonsquare \(t\) its convolution with \(x\mapsto h(x/t)\)
is constant, since the Fourier supports intersect only at zero.
The convolution has support at most \(s^2<p\), so it is zero.
Let \(S=\operatorname{supp}h\) and put
\(u_a=\sum_{x\in S\setminus\{a\}}\chi(x-a)\) as an ordinary
integer for each \(a\in S\). Antisymmetry gives \(\sum_a u_a=0\).
Choose \(a,c\in S\) with \(u_a u_c\le0\). If \(a+tc\) has
another representation \(x+ty\) with \(x,y\in S\), then
\(t=-(x-a)/(y-c)\). For \(t\) nonsquare this requires equal
character signs on \(x-a,y-c\). There are at most
\(((s-1)^2+u_a u_c)/2<(p-1)/2\) such pairs. Some nonsquare \(t\)
therefore gives a unique representation and a nonzero convolution
term \(h(a)h(c)\), a contradiction.

For \(\ell=p\), on finite labels \(x\) outside the supports of \(f,g\)
the degree-\((p-1)/2\) polynomial
\(2\lambda+\sum_i f_i(1-(x-i)^{(p-1)/2})\) vanishes.
There are more roots than its degree. Its highest \(|\operatorname{supp}f|\)
coefficients give consecutive power moments of \(f\) starting at
degree zero, with units as binomial factors. Vandermonde
invertibility then gives \(f=0\). This finishes the proof of the
integer span, and the preceding even correction and Gram arguments
apply unchanged.

### A half-width set of damaged columns chosen in advance

On the almost-all splits one can designate \(b/2\) right columns
and \(a\) lower rows in advance and permit every entry in their
rectangle to be unknown. In the first Paley source take the
designated columns \(J\) to be infinity and a consecutive interval
of \((p-1)/2\) finite labels. Place the \(d\) omitted rows within
that finite interval. The integer row span of \(B_J\) contains
\(2\mathbb Z^{b/2}\) by the half-width interval calculation, and
\(B_J\) has full column rank. In \(C\) take any \(a\) columns
forming a real basis; use their labels for the designated lower
rows \(R\). Then \(C_R\) also has full column rank. Sign conditions
and the native equations on *just* the \(d\) lower rows outside \(R\)
and the \(b/2\) right columns outside \(J\) determine whether this
partial table fills to a Hadamard square. Precisely, if these complete
lines are signs, satisfy their respective native equations, and agree
on their intersections, there is always such a filling on the
almost-all splits below. The region recovered can contain
\(ab/2=(1/8+o(1))n^2\) entries. This still requires producing those
complete lines with their common signs.
[Half-width parity lattice](two_sided_paley_panel.md#choosing-the-same-exterior-on-both-axes)

To prove the claim fill the designated rectangle temporarily with
arbitrary signs. The same compatibility and parity argument produces
the unique odd correction there, using only the full column ranks
and the integer row span of \(B_J\). For the diagonal test on
\(J^c\) we need to bound the pairwise inner products on a consecutive
finite interval of length \(b/2\). Each relevant nonconstant product
agrees, except at at most four roots, with \(u(x)=\chi(F(x))\) for
a product \(F\) of between one and four distinct linear factors.
Common row factors in a product cancel as sign entries square to one.
The omitted rows are finite. Uniformly in the chosen interval \(I\),
\[
                         \left|\sum_{x\in I}u(x)\right|=O(p^{3/4}).
\]
For a direct proof average the sums on the first
\(H=\lfloor\sqrt p\rfloor\) translates of \(I\), at cost \(O(H)\).
Cauchy–Schwarz bounds the square of the average by
\[
       \frac{|I|}{H^2}\sum_{x\in\mathbb F_p}
                     \left|\sum_{m=1}^H u(x+m)\right|^2
                    =O\!\left(\frac{p^2}{H}+p^{3/2}\right).
\]
For two different shifts the square-free root sets cannot coincide:
a nonzero translation generates \(\mathbb F_p\), while the root
set is nonempty and proper. The product therefore has at least
one root of odd multiplicity and at most eight distinct roots.
Weil's bound gives \(O(\sqrt p)\) for its complete sum.

The constant vector and the \(\binom d2\) pair-products on \(J^c\)
thus have squared norm \(b/2\) and mutual correlations
\(O(p^{3/4})\). They are independent if \(d=o(p^{1/8})\).
The nearly-everywhere prime estimate permits any fixed
\(0<\epsilon<1/8-1/15\). On those splits the vanishing diagonal on
\(J^c\) again forces \(K'=0\), and all entries of the odd repaired
square are signs. Computing the repair involves rational linear
algebra and integer verification.

## Independently feasible rows and columns agree

Put \(Z_0=-C^{\mathsf T}A^{\mathsf T}B/b\). For any lower head
\(C_{*,i}\) and any sign word \(r_i\) perpendicular to the native
rows, the equation \(B r_i^{\mathsf T}=-AC_{*,i}\) gives
\(r_iP_B=(Z_0)_{i,*}\), with \(P_B=B^{\mathsf T}B/b\).
The target has squared norm \(a^2\).
The difference \(r_i-(Z_0)_{i,*}\) lies in the row span of \(D\)
and has squared norm \(b-a^2/b=nd/b\). Projection onto that
span has diagonal \(d/b\). Evaluation at any one coordinate
therefore gives
\[
                  |r_{ij}-(Z_0)_{ij}|\le d\sqrt n/b .
\]
The same bound holds for any individually feasible right column
word, using the omitted rows of \(E\). If \(d\sqrt n<b\), there
is at most one possible sign on each cell. Whenever a complete
line is feasible it equals the corresponding line of
\(\operatorname{sgn}(Z_0)\). A zero of \(Z_0\) precludes either
line from being feasible. Thus witnesses found on the two axes
agree at every common cell. Checking any one head requires just
rounding its line and evaluating its native equations.

In particular take \(d=o(b^{1/4})\), and let \(r,s\) count the lower
and right heads that individually fail these tests. If
\[
                         d+r<\sqrt p,\qquad s<L ,
\]
then the exterior admits a full Hadamard completion. Indeed the
feasible words agree, so complete their unspecified rectangle
temporarily with any signs. Use the square-root rectangle repair
with axes interchanged. Condition (7) on the row panel after
excluding the \(r\) damaged rows follows from \(d^2=o(\sqrt p)\)
and \(r<\sqrt p\). At these widths all omitted panels have the
required full parity lattice, even for arbitrary choices of their
row labels. Either axis can be the one with fewer failures.

For a law of exteriors at such a width, let \(q_r,q_c\) be the
failure probabilities for testing a uniform lower or right head.
Markov's inequality gives
\[
 \Pr(\text{exterior admits a full Hadamard completion})\ge
   1-\frac{b q_r}{\sqrt p-d}-\frac{b q_c}{L}.
\]
Thus \(q_r=o(b^{-1/2})\) together with \(q_c=o(1)\) suffices for
probability tending to one on these widths. Establishing these
estimates for one law of exteriors remains open.

## Testing only a few complete lines of a fixed exterior

At every sufficiently large admissible order there are two lists of
\(O(d\log(2d))\) lower and right line labels with the following
property. Use interval omissions on **both** Paley panels for the
all-order statement, providing both integer lattices. At \(d<\sqrt p\)
the deterministic lattice argument gives these spans for arbitrary
omissions. The final probability bound for random complete-line
tests below uses the two interval panels. The lists are computed
from the exterior before any proposed
complete words on them are supplied. The exterior is Hadamard-completable
if and only if the listed rows and columns can be made sign words that
satisfy their individual native equations, agree at their intersections,
and pass at most one additional row inner-product test. At the
almost-all splits with \(d=o(b^{1/4})\) no inner-product test between
the supplied words is needed and intersection agreement follows
automatically from the individual tests. The last line labels can depend on the
entire exterior. This dependence matters if the exterior and the words
are sampled jointly.

Start a list \(I\) of lower rows with \(d\) physical columns of
\(E\) forming a basis. Choose a basis of maximum absolute determinant.
Every physical column is a combination of the basis columns with
coefficients of magnitude at most one, by replacing one basis column
and using Cramer's rule. Coefficients at most two suffice below and
can be obtained in polynomial time: start with any basis, and exchange
a column whenever doing so more than doubles its absolute determinant.
Its initial integer determinant has absolute value at least one, and
the final one is at most \(d^{d/2}\).

Enlarge \(I\) until \(E_I\) generates the same integer column
lattice as \(E\). Each newly added column can at least halve the
index in \(\mathbb Z^d\) whenever the current lattice is too small.
The starting index is at most \(d^{d/2}\), so at most
\(\tfrac12d\log_2d\) additions suffice. Choose a list \(J\) of
right columns by the same integer argument on \(D\), starting from
any real basis. Both of these restricted lattices contain
\(2\mathbb Z^d\).

For arbitrary \(d=o(b)\), append to \(I\) the support of a weighted
spectral sparsifier of the omitted panel. Its columns scaled by
\(1/\sqrt b\) have outer products summing to \(I_d\).
The Batson–Spielman–Srivastava theorem with parameter four therefore
gives at most \(4d\) labels and weights \(w_i\ge0\), in the original
sign coordinates, with
\[
          I_d\preceq\sum_i w_i e_{*,i}e_{*,i}^{\mathsf T}\preceq9I_d .
\]
Here \(e_{*,i}\) denotes column \(i\) of \(E\). Taking the
trace gives \(\sum_iw_i\le9\).
[Batson, Spielman and Srivastava, Theorem 3.1](https://arxiv.org/pdf/0808.0163#page=5)

Suppose the listed words have been supplied with the stated signs,
native equations and intersection agreements. We may fill the rest
of the square temporarily with arbitrary signs. The complementary
columns \(C_{I^c}\) and \(B_{J^c}\) have full column rank: for example,
a right null vector of \(C\) is in the range of \(E^{\mathsf T}\),
and no nonzero such vector vanishes on \(I\) since \(E_I\) has rank
\(d\). The rectangle argument therefore gives a unique real completion
of all mixed equations preserving the listed words. Write \(W\) for
its residual parameter. Because the entire row at each \(i\in I\)
has squared norm \(n\), its residual direction satisfies
\(\|W^{\mathsf T}e_{*,i}\|^2=nd\) by the formula for \(K\).
The bounded basis coefficients alone imply
\(\|W^{\mathsf T}e_{*,j}\|\le2d\sqrt{nd}\) for every label \(j\).
Averaging their squares and using \(EE^{\mathsf T}=bI\) gives
\(\|W\|_F\le2d\sqrt{nd}=o(b)\) whenever \(d=o(b^{1/3})\).
At all near-half splits the weighted test gives
\(\|W\|_F^2\le\sum_i w_i\|W^{\mathsf T}e_{*,i}\|^2\le9nd=o(b^2)\).

Choose integer \(U,V\) with \(E_IU=D_JV=2I_d\). Each column has
even sum, as its product with a sign matrix is even. In particular
\(C_I U/2\) and \(B_J V/2\) are integer matrices. On the shared
signed rectangle the mixed-equation formula gives
\[
             4W=4G+bU^{\mathsf T}Z_{I,J}V,\qquad
             G=(C_IU/2)^{\mathsf T}A^{\mathsf T}(B_JV/2).
\]
Because the rectangle is signed, \(U^{\mathsf T}Z_{I,J}V\) is
even entrywise. Thus \(W\) is integral and \(W\equiv G\bmod b/2\).
Every entry has absolute value less than \(b/4\) for large \(b\).
There is at most one possibility, obtained by centered modular
reduction, and \(G\) was determined before the words were supplied.
[Residue calculation on the physical coordinates](two_sided_paley_panel.md#the-unique-possible-sign-completion)

Compute the mixed-equation square for this centered parameter. A tie
at \(b/4\) would already preclude compatible words by the size bound.
If some cell is not a sign, add its lower row to \(I\). All former
compatible words forced this same square, so the enlarged lists
admit no compatible words. If every cell is a sign, the two mixed
systems and (4) give a full Hadamard square at the almost-all splits.
At the other widths a signed but nonorthogonal candidate has two
lower rows with nonzero inner product: append their labels and
require this pair to be perpendicular. If the candidate is
Hadamard its restrictions supply all required words.

At a fixed exterior the final deterministic checks may instead be
replaced by random complete-line tests independent of the candidate.
If its Gram is imperfect, the nonzero lower Gram block
\(E^{\mathsf T}K E\) has at least \(L(L-1)\) nonzero ordered
off-diagonal entries by the same support proof as in (1).
This does not require sign entries. If the Gram is exact but the
integral-parameter candidate has nonsign entries, at least
\(\lceil\sqrt p-2d/(\sqrt p+1)\rceil\) of its physical lower
rows contain a nonodd entry, by the Paley residue-support bound
for interval omissions. A nonodd entry is necessarily a nonsign;
otherwise odd entries and the exact norms would give only signs.
Thus \(O(\log(1/\delta))\) uniform lower row pairs, tested for
perpendicularity, and \(O(\sqrt b\log(1/\delta))\) uniform
lower rows, tested for complete signs, detect an imperfect
candidate with probability at least \(1-\delta\). All labels may
be drawn before proposing words, after fixing the exterior. The
selected lines must also satisfy the native equations. No estimate
here establishes that random exteriors admit the required words.
[Residue-support proof](paley_join_integrality_probability.md#the-entry-test-and-its-probability)

## Rounding and choosing the donor orders

Let \(Y\) be any real completion of the same exterior with
\(YY^{\mathsf T}=nI\). Write \(F=Z-Y_{\rm corner}\),
\(P_B=B^{\mathsf T}B/b,\ P_C=C^{\mathsf T}C/b\), and set
\[
 h=\|F P_B\|_F^2+\|P_C F\|_F^2,\qquad D_F=\|F\|_F^2,\qquad
 r_n=(\sqrt{n+b\sqrt{2m_0}}-\sqrt n)^2 .
\]
If \(h<16L/b\) and \(D_F<r_n\), then \(X\) is Hadamard. Indeed
\(M=BF^{\mathsf T}\), \(N=CF\), so \(bh=\|M\|_F^2+\|N\|_F^2\);
the first inequality gives \(M=N=0\). The full perturbation,
supported on the corner, gives the upper bound
\(\|XX^{\mathsf T}-nI\|_F\le2\sqrt{nD_F}+D_F\).
The second inequality makes this strictly smaller than (4).
The implication permits any choice of sign rounding and any method
for selecting the real completion. In particular,
a law on such pairs of completions and candidate corners satisfies
\[
     \Pr(X\text{ is Hadamard})\ \ge\
          1-\frac{b\,\mathbb E h}{16L}
            -\frac{\mathbb E D_F}{r_n}.
\]
The threshold \(16L/b\) tends to eight and \(r_n\asymp n^{5/4}\)
as \(d=o(b)\) and \(n\to\infty\). If \(\binom d2<m_0\), the term
in \(D_F\) may be dropped entirely. One may then use the
support test \(\#M+\#N<L\) instead of the energy test.

The two large donors can be copies of a single Paley matrix. For
each sufficiently large \(n\) choose the dyadic grid modulus \(Q\)
so that multiples of \(Q\) in the relevant range are Hadamard orders.
Set \(x=3n/4,\ H=\lceil x^{21/40}\rceil,\ y=\lfloor n/2\rfloor+2H\).
The prime minorant estimate applies on \((y-H,y]\) in the reduced
class \(n-1\bmod Q\), with \(x/2\le y<x\). Taking such a prime
\(p\), we have \(b=p+1>n/2,\ a=n-b\) on the grid and \(d=O(H)\).
For the almost-everywhere statement take \(H=\lceil X_0^{1/15+\epsilon}\rceil\)
for the dyadic interval. The same short-interval progression estimate
as in the almost-all split applies to \(j=n/2+H\) in place of
\(n/2-2H-2\); these integer starting points are still distinct.
Choose a prime \(p\in(j,j+H]\) in the same class. Apart from
\(O_{\epsilon,K}(X_0/(\log X_0)^K)\) exceptional integers this
gives \(d=O_\epsilon(X_0^{1/15+\epsilon})\). Any fixed
\(0<\epsilon<1/4-1/15\) gives \(\binom d2<m_0\) for all sufficiently
large nonexceptional widths.
[Dyadic grid and short-interval argument](partial_row_join.md) ·
[Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8) ·
[Koukoulopoulos, Theorem 1.3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3)

