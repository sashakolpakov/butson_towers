# Choosing further sign rows during the diffusion

Take the widths \(a+b=n\), the tensor factors \(L,K\), and the \(t\)
pivot rows in the [join extension](sign_row_join_extension.md#polynomially-many-added-rows-in-both-congruence-classes).
Write \(d=b-a\). For \(d\asymp n^{9/10}\) take \(L,K\asymp n^{1/8}\)
and \(t\gg n^{1/40}\). Alternatively, for each fixed \(0<\eta<13/60\),
take \(d\asymp n/\log n\), \(L,K\asymp n^{13/60-\eta/2}\), and
\(t\ge n^{13/60-\eta}\). Both choices work at every sufficiently large
multiple of four. In both, take \(t\asymp dL/n\).

There is a fixed choice of the \(a\) joined rows such that each pivot
has a family of sign rows, and **any choice of one row from each family**
extends the join. Even after fixing \(q\asymp\sqrt d\) complete sign
columns of a fractional square, each family retains at least
\[
               \exp\!\left(c\,\frac dL\log\frac nd\right)
\]
choices, for a positive constant in each stated regime. A controlled
diffusion can install words from these families after seeing its earlier
choices. Every installed line stays perpendicular to its peers. The
matrix between contacts lies in the sign cube with the normalized margins
and operator norm at most \(\sqrt n\).

## Independent choices of which columns to flip

Reserve all third-coordinate slices used for the pair corrections and
the marker. Fix the membership in \(S\) of every coordinate in those
slices. At \(8\mid n\), keep the common marker outside \(S\). In the
other congruence the inside and outside fibers have the status required
by the pair corrections. Their reserved slices use \(O((t^2+1)LK)=o(d)\)
columns in both regimes. In each case the fixed inside size is divisible
by four.

The remaining required size, \(\asymp d\), is still divisible by four.
Choose fewer than \(L/4\) extra whole \(K\)-fibers to get the right
residue modulo \(L\). Fix these on one fresh third-coordinate slice.
They use \(O(LK)=o(d)\) columns. In the other fresh slices there are
\(F\asymp n/L\) disjoint whole \(L\)-fibers. Each pivot \(i\) may choose
*its own* \(u\asymp d/L\) of them, giving a set \(S_i\) of the required
size. All the private corrections are disjoint from the variable fibers.
The symmetric difference \(S_i\triangle S_j\) of any two choices is
a union of whole \(L\)-fibers.

The native-row equations in the join proof use only the size of \(S_i\),
its vanishing restricted inner products, the marker and the fixed
corrections. They hold for every choice above. For the inner product
of two new rows the extra term, relative to identical choices of
variable fibers, is
\[
              -2\sum_{v\in S_i\triangle S_j} B_i(v)B_j(v)=0.
\]
Indeed the pivots have distinct Walsh row labels and the two fixed
masks agree on all variable fibers. Each choice gives different signs
in that pivot row. Thus each family has \(\binom Fu\) members and the
admissible choices form their Cartesian product.

## Keeping complete columns fixed

Select one reference word per family and form a frame of \(k=a+t\)
rows. Use a native row and a column of the smaller panel for dephasing.
Every variant keeps the reference word's first coordinate, so the same
normalization applies to it.

Apply the [simultaneous column selection argument](prefix_gram_diffusion.md#keeping-the-same-columns-through-successive-row-contacts)
to this reference frame with \(g=n-2k=d-2t\asymp d\). Two estimates
justify the parameters and the order of installation. Shuffle the native
rows except the first, and put the \(t\) reference rows last. At every
native prefix the off-diagonal error from the scaled final Gram entries
is \(O(\sqrt{n\log n}+t)\). This follows from sampling the native rows
without replacement. The \(t\) reference rows change each off-diagonal
entry by at most \(t\), and changing the scaling denominator from \(a\)
to \(a+t\) costs at most \(t\). At prefixes in the last \(t\) rows the
error is \(O(t)\). It is therefore \(o(g/\log n)\) throughout.

With threshold \(\tau=g/(A\log n)\) the graph of large correlations
has degree \(O((n\log n/g)^2)\), and its squared graph has degree
\(D_2=O((n\log n/g)^4)\). In both regimes \(D_2=o(\sqrt g)\) and
\(np^2D_2=o(\sqrt g)\) at sampling probability \(p=c_0\sqrt g/n\).
The first bound covers conflicts with the required first column and
the second covers the expected number of other sampled conflicts.
The Bernstein estimates in the linked proof require only
\(\sqrt g\gg\log n\) and \(g/\tau=A\log n\), with \(A\) sufficiently
large. Thus the same construction gives \(q\asymp\sqrt g\) columns
\(J\), their whole sign matrix \(W\), and slack at least \(g/(2n)\)
in the unprescribed cells at every reference stop. The residual Gram
on \(J\) has smallest eigenvalue at least \((1-\zeta)(n-k)\), for the
absolute constant \(\zeta<1/2\) of that proof. The diffusion can first
install these columns and all the native rows.

In each family retain the reference choice on every variable fiber that
meets \(J\). At most \(q\) fibers meet it. If \(h\le q\) fibers are
fixed and \(s\le h\) belong to the reference mask, there are still
\(\binom{F-h}{u-s}\) choices. We have \(q=o(u)\), \(u=o(F)\) and
\(F/u\asymp n/d\). The inequality \(\binom Mj\ge(M/j)^j\) proves
the stated lower bound. Each remaining word has its prescribed trace
on \(J\).

## Moving to a chosen word

After installing the native rows, choose the next pivot words from
their remaining families. They are perpendicular to all earlier choices
and agree with \(W\) on the selected columns. The
[one-row update](prefix_gram_diffusion.md#one-further-sign-row-while-the-columns-stay-fixed)
applies throughout. Each step removes a sign outer product of norm \(q\)
from the residual Gram on \(J\), and \(tq=o(g)\) keeps its minimum
eigenvalue comparable to \(n\). Off the row being installed, each
update changes a free entry by \(O(q/n)\). Over all steps this consumes
\(O(tq/n)=o(g/n)\) of the available slack. Earlier sign rows and
columns stay fixed exactly.

For Brownian noise and pathwise monotone Grams, choose two or three words
per stage. The consecutive centers differ by a \(\sqrt n\)-scaled
partial isometry of that rank. The planar rotation in the prefix proof,
with slack \(g/(4n)\), gives the diffusion. Choices may depend on the
whole past at the start of the stage. On either axis the squared
Frobenius Gram error falls by \(n^2\) per installed row between stops.

The terminal square has \(a+t\) complete sign rows, \(q\) complete sign
columns, and residual squared Gram error \(n^2(n-a-t-q)\). Since
\(t=o(d)\), the guaranteed row count is below \(n/2\). The choice
count concerns mutually compatible partial rows. It gives no lower
bound on the probability of a complete Hadamard endpoint.

## Why one fixed change to the smaller panel stops below half

At every sufficiently large \(n\equiv4\pmod8\) in these constructions,
\(a\equiv4\pmod8\) and the larger source has a Walsh factor \(W_L\).
Allow arbitrary choices of the row pairing, of row signs, and of all
new suffixes. Suppose the new heads must still come from distinct
rows of \(A\) by one common set \(S\) of column sign changes. Up to
sign, this includes every head used in the polynomial construction.
At most \(\lfloor d/(L-1)\rfloor\) such rows can be added in either
of the stated regimes. The conclusion holds even if the added rows
are required only to be perpendicular to the native join.

To prove it, take \(s\ge3\) of the added words with distinct pivot
labels \(i_1,\ldots,i_s\), and orient each head \(x_j\) as row \(i_j\)
flipped on \(S\). Write \(y_j\) for its suffix. For any native row
label \(r\),
\[
 A_r x_j^{\mathsf T}=a\,\mathbf1_{r=i_j}
               -2\sum_{v\in S}A_r(v)A_{i_j}(v).
\]
Subtract the score at \(j=1\) and divide by four. The result is an
integer. Modulo two, the summands from the difference in the second
term depend only on where \(A_{i_j}\) and \(A_{i_1}\) disagree in
\(S\), since the sign of each nonzero summand disappears. Thus the
vector of these parities, for \(2\le j\le s\), equals a constant
\(p\) on the \(a-s\) ordinary native rows. On the marked rows its
values are \(p+\mathbf1\) at \(i_1\) and \(p+e_{j-1}\) at \(i_j\)
for \(j\ge2\). These \(s\) marked signatures are distinct from each
other and from \(p\), since \(s\ge3\) and \(a/4\) is odd.

The same parities must occur in the matched larger-source scores.
Multiplying a larger row by its orientation sign preserves them.
Put \(D_j=\{v:y_j(v)\ne y_1(v)\}\). For any larger-source row \(R\)
the difference of its two scores is twice a sum of \(|D_j|\) signs.
Divisibility by four on even one retained row forces \(|D_j|\) even.
After division by four its parity is \(|D_j|/2\) plus the number of
negative summands modulo two. Write a larger row as \((w,h)\), with
Walsh row label \(w\). In the Walsh notation
\(W_L(w,u)=(-1)^{w\cdot u}\), that parity is
\[
           c_{hj}+w\cdot\sum_{v\in D_j}u_v\pmod2 ,
\]
where \(u_v\) denotes the Walsh column label of physical column \(v\).
The linear part is the same at every \(h\). If the vector of these
linear functions were nonconstant, at most half of all \(b\) rows
could carry signature \(p\). As soon as \(a-s>b/2\), this is
impossible. Each block of \(L\) Walsh rows must then have constant
signature. Each of the \(s\) distinct marked signatures uses at least
one such block and occurs only once among the retained rows. Thus
\(s(L-1)\le b-a=d\).

If more than \(\lfloor d/(L-1)\rfloor\) rows were available, choose
\(s=\lfloor d/(L-1)\rfloor+1\) of them. Here \(d/L\to\infty\) and
\(d=o(b)\), so \(s\ge3\) and \(a-s>b/2\). This contradicts the
bound just proved. In particular, crossing \(n/2=a+d/2\) on this
progression requires changing the smaller-panel prescription or
the source family. Making more suffix choices alone cannot do it.

More generally, let \(s\) new heads come from distinct native pivots by
individual flip sets \(F_1,\ldots,F_s\). Suppose \(a-s>b/2\).
Let \(r\) be the binary rank of the \(a\times s\) matrix \(T\) whose
columns are the indicators of the \(F_i\). Then
\[
                         r\ \ge\ s-(d+s)/L .
\]
In particular, in a collection that crosses half the order, take its
first \(s=\lfloor d/2\rfloor+1\) new heads and compare them to any
distinct native pivots. Even relative to a common reference flip set,
their masks must have affine dimension at least \(s-1-(d+s)/L\) over
\(\mathbb F_2\). This is \((1-o(1))s\) under the stated parameters.

For the proof write \(V=\mathbb F_2^s/\operatorname{rowspan}(T)\).
For a native row \(A_j\), form the parity of
\((A_jx_i^{\mathsf T}+2|F_i|)/4\) at every \(i\). Expanding the score
as above shows that it is the sum modulo two of the pivot indicator,
a constant depending on \(i\), and the dot product of the negative
indicator of \(A_j\) with the indicator of \(F_i\). The last term
vanishes as a vector in \(V\). Thus the \(a-s\) nonpivots in \(V\)
have the same signature \(p\); at pivot \(i\) it is \(p+[e_i]\).

Use a normalized larger source and write \(w_i\) for the weight of
the negative entries of \(y_i\). All raw larger rows have sum zero
modulo eight. Their scores against \(y_i\) are therefore congruent
to \(-2w_i+4\langle R^-,y_i^-\rangle\) modulo eight, where a
superscript minus denotes the negative indicator. Matching modulo
four yields \(w_i\equiv |F_i|\pmod2\). Reversing the sign of a larger
row adds the vector \((w_i\bmod2)_i\) to the parity signature. This
is the sum of the rows of \(T\), so orientation disappears in \(V\).
The signature on a larger row is consequently affine in its Walsh
label with common linear part, as in the fixed-mask proof. Since
\(a-s>b/2\), the quotient signature is constant on each block of
\(L\) Walsh rows.

The distinct nonzero values among \([e_i]\) span \(V\), so there
are at least \(s-r\) such values. Each corresponding signature
occupies at least \(L\) larger rows. At most \(s\) of these rows
were retained, hence \(d\ge L(s-r)-s\). Finally, subtracting any
fixed reference column from every column of \(T\) changes its rank
by at most one. Taking the reference to be one of the masks gives
the affine-dimension statement.

The first construction with different markers attained affine dimension
\(s-1\) for \(s=\lfloor(\log_2 n)/100\rfloor\) at its chosen pairing.
A later construction attains \(s-1\) for \(s\ge n^\delta\) with an
absolute \(\delta>0\), even if the signed native pivots are reassigned.
It still leaves open the simultaneous integer score matches for
\(d/2+1\) rows that would cross half.
[First construction with distinct markers](sign_row_join_extension.md#different-markers-for-orders-four-modulo-eight) ·
[Polynomially many independent head changes](independent_join_masks.md)

## How far the suffix masks must move to reach half the order

Let \(H\) be any real Hadamard matrix of order \(b\). Retain a set
\(I\) of \(a\) rows and let \(D\) be the \(d=b-a\) omitted labels.
Orient the retained rows as \(B_r\) and pair them with the rows
\(A_r\) of a Hadamard matrix of order \(a\). For a set \(S\) of \(s\)
columns of \(H\), write
\[
 h_{ir}(S)=\sum_{j\in S} B_i(j)B_r(j),\qquad \rho=s/b .
\]
Suppose \(T\subseteq I\) consists of \(t\) distinct pivots. If
\(0<s<b\) and \(h_{ir}(S)=0\) at every \(i\in T,\ r\in I\setminus\{i\}\),
then
\[
                         t\le \frac{ds}{b-s}.                 \tag{1}
\]
For the common set \(s=d/2+O(1)\) and \(d\to\infty,\ d=o(b)\), this
allows only \(O(d^2/b)=o(d)\) pivots. Reaching half the order
\((a+b)/2\) from \(a\) native rows requires \(d/2\) further rows.
The bound applies to a common set with the stated vanishing, for any
pairing or tensor structure. Indeed, the smaller panel plays no role
in (1).

To prove it, extend the chosen row signs to \(H\), let \(P_S\) be the
diagonal coordinate projection, and put \(Q=HP_SH^{\mathsf T}/b\).
This is an orthogonal projection with every diagonal entry \(\rho\).
Write \(C=Q_{II}\) and \(E=Q_{DD}\). At each pivot,
\(C e_i=\rho e_i\). From \(Q^2=Q\),
\[
 Q_{ID}Q_{DI}=C-C^2,\qquad E Q_{DI}=Q_{DI}(I_a-C).
\]
Thus \(Q_{DI}e_i\), for \(i\in T\), are mutually orthogonal vectors of
squared norm \(\rho(1-\rho)>0\). Each is an eigenvector of \(E\) with
eigenvalue \(1-\rho\). Since \(E\) is positive semidefinite and
\(\operatorname{tr} E=d\rho\), inequality (1) follows.

There is a quantitative version for arbitrary individual masks. Fix
any \(S\) with \(0<s<b/2\). At pivot \(i\) flip \(F_i\) in its smaller
source row and \(M_i\) in its larger source row. Suppose the resulting
sign row is perpendicular to every native join row \([A_r,-B_r]\).
Then, with \(x_+=\max(x,0)\),
\[
 s\sqrt{\left(t-\frac{d\rho}{1-2\rho}\right)_+}
 \ \le\
 \sqrt{b\sum_{i\in T}|M_i\mathbin{\triangle}S|}
 +\sqrt{a\sum_{i\in T}|F_i|}.                                \tag{2}
\]
The added rows need only satisfy the native equations for this bound.

In fact every eigenvalue \(\lambda\) of \(C\) in \((0,2\rho)\) gives
an eigenvalue \(1-\lambda>1-2\rho\) of \(E\), with its multiplicity.
The two projection identities above show that \(Q_{DI}\) maps the
\(\lambda\)-eigenspace injectively into the \((1-\lambda)\)-eigenspace.
There are at most \(d\rho/(1-2\rho)\) such eigenvalues. All other
eigenvalues of \(C\), including zero, have distance at least \(\rho\)
from \(\rho\). Summing \(\|(C-\rho I_a)e_i\|_2^2\) over the \(t\)
pivots gives at least \(\rho^2(t-d\rho/(1-2\rho))_+\): the sum of
their squared projections onto the exceptional eigenspaces is at most
the dimension of those spaces. Multiplication by \(b^2\) identifies
the sum on the left with
\(\sum_{i\in T}\sum_{r\in I\setminus\{i\}} h_{ir}(S)^2\).

For \(r\ne i\), the native score equation reads
\[
                 h_{ir}(M_i)=\sum_{j\in F_i} A_i(j)A_r(j).
\]
By orthogonality of \(A\), the full vector on the right, indexed by
\(r\), has squared norm \(a|F_i|\). On the larger side the difference
\(h_{ir}(S)-h_{ir}(M_i)\), extended to all \(b\) rows, is the
Hadamard transform of a vector with entries \(\pm1\) on
\(S\triangle M_i\) and zero elsewhere. Its squared norm is
\(b|S\triangle M_i|\). Restrict both vectors to the off-diagonal
retained positions, stack them over \(i\in T\), and use the triangle
inequality. This gives (2).

In particular, if \(t\ge d/2\), \(s\sim d/2\), and \(d=o(b)\), then
\[
 \frac1t\sum_{i\in T}\bigl(|M_i\triangle S|+|F_i|\bigr)
 \ \ge\ \frac{s^2}{a+b}
       \left(1-\frac{d\rho}{t(1-2\rho)}\right)
 \ =\ (1-o(1))\,\frac{d^2}{4n}.
\]
Here \(n=a+b\), and the displayed bound follows from (2) by
Cauchy–Schwarz. At the split \(d\asymp n/\log n\), reaching half
therefore costs \(\Omega(n/(\log n)^2)\) changes per pivot on average
when measured against any such common set. The [independent singleton
head construction](independent_join_masks.md) attains full affine
dimension on a polynomial number of added rows. Inequality (2)
gives a separate condition on their suffixes at the larger target
\(t=d/2\).

## How close can the new heads stay to native rows?

Suppose the larger Hadamard source is \(W_{2^r}\otimes H\), up to
signed row and column permutations, and \(a,b\) are multiples of four
with \(d=b-a>0\). Retain any \(a\) larger rows, orient them arbitrarily
and pair them with the \(a\) smaller rows. Consider sign words
perpendicular to the whole native join. For word \(i\), suppose its
head differs from a signed native pivot in \(c_i\) coordinates. Its
suffix is unrestricted. Initially take distinct pivots. Write
\[
 \lambda_i=\prod_{j=0}^{c_i}(d/2+2j).
\]
For every integer \(0\le k<r\), the number of pivots with
\(v_2(\lambda_i)\le k\) satisfies
\[
 t_{\le k}\ \le\
 d\,\frac{\sum_{j=0}^{k}\binom rj}{2^{r-k}-1}.                 \tag{3}
\]
The masks may vary freely with the pivot and the omitted rows may
lie anywhere in the larger source.

Orient word \(i\) so its head is the paired row \(A_i\) flipped on its
\(c_i\) positions. Write the suffix as \(B_i\) flipped on \(M_i\).
The score against \([A_i,-B_i]\) gives \(|M_i|=d/2+c_i\).
On a different retained row \(j\), the sum of \(B_iB_j\) over
\(M_i\) equals the sum of \(A_iA_j\) over the head flips. Its value
belongs to \(\{-c_i,-c_i+2,\ldots,c_i\}\). Reversing either larger
row sign preserves this set. Column signs cancel in each product.

Fix the row label of \(H\) at the pivot and vary the Walsh label \(w\)
over \(\mathbb F_2^r\). With \(u_i\) the pivot's Walsh label, the
ungauged suffix sum is
\[
 F_i(w)=\sum_{(x,y)\in M_i}(-1)^{(w+u_i)\cdot x}.
\]
The integer Walsh polynomial
\(P_i(w)=\prod_{j=0}^{c_i}(F_i(w)-c_i+2j)\) vanishes on all the
other retained labels in this block and equals \(\lambda_i\) at
\(u_i\). In its multilinear expansion in the bits of \(w\), every
degree-\(j\) coefficient is divisible by \(2^j\). Indeed, products of
Walsh characters are characters, and each character expands as a
product of factors \(1-2w_s\).

Let \(\nu\) be the minimum valuation of the nonzero values of \(P_i\)
on the block. For a pivot counted in (3) we have \(\nu\le k\).
All multilinear coefficients are divisible by \(2^\nu\), since each
is an alternating sum of values at Boolean points. Thus
\(P_i/2^\nu\) reduces modulo two to a nonzero polynomial of degree
at most \(\nu\). Such a polynomial takes value one at least
\(2^{r-\nu}\) times. To see this, fix the variables outside one
highest-degree monomial arbitrarily. Its coefficient remains one,
so some assignment of the remaining variables gives value one.
Only the pivot can be retained at any of these positions. Each
block containing a counted pivot therefore uses at least
\(2^{r-k}-1\) of the \(d\) omissions.

Within one block, evaluate the monomials of degree at most \(k\) on
all retained labels over \(\mathbb Z/2^{k+1}\mathbb Z\). Their span
contains \(\lambda_i e_i\), since higher degrees vanish modulo
\(2^{k+1}\). Multiplying by \(2^{k-v_2(\lambda_i)}\) gives \(2^k e_i\).
These elements of order two are independent over \(\mathbb F_2\).
A finite abelian 2-group generated by \(m\) elements has at most
\(m\) independent elements of order two, by its cyclic-factor
decomposition. There are only \(\sum_{j\le k}\binom rj\) monomials.
Multiplying this bound by the number of occupied blocks proves (3).

For the [source with independent head masks](independent_join_masks.md#a-single-matching-for-all-markers),
take \(r=\lfloor(\log_2 n)/50\rfloor\), \(C=\lfloor r/20\rfloor\),
\(k=\lfloor r/5\rfloor\), and \(h=\lfloor r/12\rfloor\).
Exclude the orders satisfying
\[
            n/4\equiv j\pmod {2^h}\quad\text{for some }0\le j\le C.
                                                                    \tag{4}
\]
At all other sufficiently large orders, every pivot with
\(c_i\le C\) is counted in (3). Indeed, \(d/4=b/2-n/4\) and
\(2^{r-1}\mid b/2\), so \(v_2(d/4+j)<h\) for all these \(j\).
In the consecutive integers \(d/4,\ldots,d/4+c_i\), choose a term
of largest valuation, at \(j_*\). Every other valuation is at most
\(v_2(j-j_*)\), so their sum is bounded by
\(v_2(j_*!(c_i-j_*)!)\le v_2(c_i!)\le c_i\).
Restoring the factors of two in \(\lambda_i\) gives
\(v_2(\lambda_i)\le 2c_i+h\le k\) for large \(r\). Consequently
the number of such pivots is at most
\[
  2d\,2^{-\gamma r}=o(d),\qquad
  \gamma=1-1/5-H_2(1/5)>0,
\]
where \(H_2(u)=-u\log_2 u-(1-u)\log_2(1-u)\). Here we used the
binary entropy bound \(\sum_{j\le r/5}\binom rj\le2^{rH_2(1/5)}\).
On \([N,2N)\) with \(N=2^m\), \(r=\lfloor m/50\rfloor\) is constant.
Thus (4) excludes at most \((C+1)(N/(4\cdot2^h)+1)
=O((\log N)(N^{1-1/600}+1))\) orders. The restriction holds on a
density-one set of multiples of four.

For a mutually orthogonal extension, distinctness of the close pivots
is automatic when \(d+4C<n/2\). Two words oriented at the same pivot
differ on at most \(2C\) head coordinates and \(d+2C\) suffix
coordinates, fewer than the \(n/2\) required for orthogonality.
In particular, at the split \(d\asymp n/\log n\), any extension to
half the order outside (4) must use at least \(d/2-o(d)\) heads at
distance greater than \(C\) from every signed native row. This
restriction concerns joins with the indicated physical Walsh factor.
