# Spectral tests for an order and its four-column extension

Let \(4\mid n\), \(n\ge8\), and let \(Y\) be any \(n\)-square sign
matrix. Write \(N=n+4\), \(G=YY^{\mathsf T}-nI\), and
\(K=NI-YY^{\mathsf T}\). There are two exact tests.

1. If \(\|Y\|_{\rm op}^2<N\), then \(Y\) is Hadamard. For \(n>16\),
   the weak inequality suffices as soon as \(n\) is a squared singular
   value of \(Y\). In particular it suffices to have one row orthogonal
   to all the others.
2. The given \(Y\) occurs as a submatrix of a real Hadamard matrix of
   order \(N\) if and only if \(K\) is positive semidefinite of rank
   at most four. If \(Y\) has rows of both weight parities, or columns
   of both weight parities, the norm bound \(\|Y\|_{\rm op}^2\le N\)
   already implies this embedding. Weight means the number of minus
   signs. Row or column sign changes preserve the property that both
   parities occur on an axis.

The short-interval theorem supplies an \(n\)-square crop \(A\) of a
Hadamard matrix of order \(n+d\) with \(d=(\log n)^{o(1)}\). Its
squared operator norm is exactly \(n+d\) when \(0<d<n\): the deleted
rows have rank at most \(d\) on the retained columns, so at least
\(n-d\) singular directions retain the full squared scale. In fact any
real update of rank less than \(n-d\) has a nonzero kernel vector in
that subspace and cannot reduce the operator norm. These facts give no
uniform constant bound for the excess.
[Short-interval theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex) · [Sign-edit bounds](crop_edit_distance.md)

## The strict bound and the four-column completion

The diagonal of \(G\) is zero. Each off-diagonal entry has absolute
value at most \(\lambda_{\max}(G)\) by its two-row principal submatrix.
Rows of the same weight parity have inner product divisible by four.
Rows of opposite parity have inner product two modulo four.
Under the strict bound, rows within each parity are orthogonal.
If both types occur, \(G\) has zero diagonal blocks and cross block
\(B\) with entries \(\pm2\). Its largest eigenvalue is \(\|B\|_{\rm op}\),
at least \(2\sqrt{\max(a,b)}\ge4\), where \(a+b=n\) are the class
sizes. This proves the first, strict assertion.

Now assume \(K\succeq0\) and represent \(K/2\) as the Gram of real
vectors of squared norm two. Within a parity class their distinct
lines are orthogonal, because their pairwise products are \(0,\pm2\).
Different classes have mutual products \(\pm1\). If both classes
occur, Bessel's inequality applied to a vector in one class and one
unit vector per line in the other bounds the latter's number of lines
by four. Orient one vector on each line. The cross products form an
\(a\)-by-\(b\) sign matrix \(S\), now counting lines. Positivity of
the joint Gram with diagonal blocks \(2I_a,2I_b\) gives
\(\|S\|_{\rm op}\le2\).

Every such \(S\) embeds in a four-by-four Hadamard matrix. If one
dimension is four, the norm bound forces the rows on the other axis
to be orthogonal. Any orthogonal set of at most four length-four
sign rows extends to four: after normalizing one row, the other
orthogonal lines are exactly the three balanced sign lines. If one
dimension is two, take it as the row dimension. For \(b\) columns
the row dot product \(t\) satisfies \(|t|\le4-b\) and
\(t\equiv4-b\bmod2\), so append \(4-b\) columns whose row products
sum to \(-t\). A single row embeds directly. The only remaining size
is three-by-three. The matrix \(4I-SS^{\mathsf T}\) is positive
semidefinite with diagonal one. Its off-diagonal entries are odd,
so they are all \(\pm1\). Its Gram vectors are on one line, and the
matrix equals \(uu^{\mathsf T}\) for a sign column \(u\). Append it.

The four even-weight sign lines of length four and the four odd-weight
lines give two orthogonal frames. Their cross products, divided by two,
form a Hadamard matrix of order four. Every Hadamard matrix of that
order is equivalent to this one by signs and permutations, by the
same description of balanced sign lines. Thus the embedding of \(S\)
realizes the original Gram \(K\) with four sign columns, say
\(K=TT^{\mathsf T}\). Restore repeated lines with their original
signs. If there is only one parity and \(\operatorname{rank}K\le4\),
at most four orthogonal lines occur and one frame suffices.

The \(n\) rows of \([Y\ T]\) are now mutually orthogonal at length
\(N\). The four-missing-row completion theorem extends this array to
a real Hadamard matrix. Conversely deleting four columns from such an
array leaves precisely the positive semidefinite Gram deficit of
rank at most four. Applying the argument to the transpose gives the
column-parity assertion. Any Hadamard matrix of order \(N\) also
supplies a mixed-parity crop: normalize its rows to have even weight,
fix three columns and choose a fourth whose product with the three
is nonconstant. At most one candidate fails, since distinct columns
are orthogonal. After deleting these columns, retain rows with both
product signs when deleting the four rows.
[Verheiden, *Arithmetical Properties of Combinatorial Matrices*, Chapter IV](https://thesis.caltech.edu/2899/)

For \(n>12\), a positive semidefinite deficit of rank at most four
must have rank exactly four, since its trace is \(4n\) and each
eigenvalue is at most \(N\). Thus \(n-4\) squared singular values
of \(Y\) equal \(N\) and the other four sum to \(16\).

## When every row and every column has the same weight parity on its axis

Suppose \(\|Y\|_{\rm op}^2\le N\) and the parities on each axis
are uniform. On either axis the Gram \(K/4\), or its column analogue,
has diagonal one and off-diagonal entries \(0,\pm1\). Its vectors
therefore form classes of parallel vectors on mutually orthogonal
lines. Change signs and permute on each axis so that both deficits
are four times direct sums of all-one matrices \(J_s\). The Gram
spectra agree, hence the row and column lists of class sizes agree
with multiplicity. Every class size satisfies \(s\le N/4\).

The identity \((NI-YY^{\mathsf T})Y=Y(NI-Y^{\mathsf T}Y)\) reads
\(J_s B=BJ_t\) for a block \(B\) between classes of sizes \(s,t\).
All column sums and all row sums of \(B\) equal one common integer.
Counting the total entries with signs shows this integer is zero
if \(s\ne t\). In that case both sizes are even. Thus any odd
class size forces every class to have that same size. On the
orthonormal constant vectors of the classes of size \(s\), the
matrix acts by their block sums \(W_s\), an integral square matrix
of order the multiplicity \(c_s\), and
\[
                W_s W_s^{\mathsf T}=(N-4s)I_{c_s}.
\]
In particular \(N-4s\) must be a square if \(c_s\) is odd.

A squared singular value of \(n\) requires a singleton class.
The odd-size rule makes every class a singleton and gives \(G=0\).
If either parity was mixed, the four-small-values formula already
excludes a squared singular value \(n>16\). This proves the inclusive
test stated above. One orthogonal row gives the required eigenvalue
on its coordinate vector.

For classes all of size two, each two-by-two block is either a signed
\(J_2\) or a signed \(C=\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)\).
Consequently \(Y=P\otimes J_2+Q\otimes C\), where \(P,Q\) have
disjoint complementary supports and entries \(0,\pm1\). On block
constants and contrasts the action is \(2P\) and \(2Q\). Their
weights are \(n/4-1,n/4+1\) respectively, on both axes.
This yields a further sufficient construction. Put \(A=P+Q,\ B=P-Q\).
The two row Grams sum to \(nI\), as do the two column Grams. If
\(PQ=QP\), the sign square
\(\left(\begin{smallmatrix}A&B\\-B^{\mathsf T}&A^{\mathsf T}\end{smallmatrix}\right)\)
is Hadamard by block multiplication. If \(PQ^{\mathsf T}=QP^{\mathsf T}\),
the lower blocks can instead be \(-B,A\). For odd \(n/4\), the
classical necessary condition for a weighing matrix of order two
modulo four requires both weights to be sums of two squares. Thus
this class size cannot occur for \(n/4\equiv5,7\bmod8\).
The class equations alone do not imply either commutation identity.
[Weighing-matrix condition](https://doi.org/10.1016/S0378-3758(99)00006-3)

## A larger threshold with exact row and column sums

Normalize the first row and column to be positive, and assume all
remaining rows and columns sum to zero. Let \(\rho\) be the largest
root of \(z^3-7z+7\), approximately \(1.69202\). Then
\[
          \|Y\|_{\rm op}^2<n+4\rho\quad\Longrightarrow\quad
          YY^{\mathsf T}=nI.
\]
With the weaker bound \(\|Y\|_{\rm op}^2<n+4\sqrt3\), the same
conclusion holds if more than \(n/8\) rows are orthogonal to all the
others, or if more than \(n/8\) columns have this property. There is
no prescribed cyclic action on either axis.

Indeed \(D=(YY^{\mathsf T}-nI)/4\) is a symmetric integer matrix
with zero diagonal. Its row sums are zero since
\(Y^{\mathsf T}\mathbf1=ne_1\) and \(Ye_1=\mathbf1\). The transposed
square gives the same properties on the column axis.

We prove that any such \(D\) with \(\lambda_{\max}(D)<\sqrt3\)
is a direct sum of single zero indices and copies, up to ordinary
permutation, of the seven-site matrix with first cyclic row
\((0,-1,0,1,1,0,-1)\). The latter's largest eigenvalue is \(\rho\).
The two-by-two minors of \(\lambda_{\max}(D)I-D\) bound all
off-diagonal entries by one in absolute value. Take one connected
component of the nonzero off-diagonal entries, with \(r\ge2\) indices.
The matrix \(K=2I-D\) is positive definite on the component and
\(K\mathbf1=2\mathbf1\). It is the Gram of a basis of \(r\) roots
for a positive definite irreducible integral root lattice. Its
determinant is even, since the integer characteristic polynomial has
root two. This excludes \(E_6,E_8\), of determinants three and one.
[ADE classification and determinants](https://people.math.harvard.edu/~elkies/M272.19/sep30.pdf)

**The coordinate root systems.** In type \(A_r\) or \(D_r\), draw an
edge for each basis root \(\pm e_i\pm e_j\), joining coordinates
\(i,j\). This graph is connected, since edge sets on disjoint vertex
sets give orthogonal sublattices. It uses all \(r+1\) or \(r\)
coordinates respectively because the roots have rank \(r\). With
\(r\) edges, it is a tree in type \(A\) and has just one cycle in
type \(D\), allowing a pair of parallel edges. A simple path of five
edges gives an induced path on five indices in \(D\): consecutive
edges have dot product \(\pm1\), and others are disjoint. Changing
signs on this principal submatrix makes its edges positive, so its
largest eigenvalue is \(2\cos(\pi/6)=\sqrt3\). Thus the coordinate
graph has no such path.

Let \(w\) be the sum of its basis roots. We have
\(\|w\|^2=2r\) and each root has dot product two with \(w\).
At each vertex \(v\), \(w_v\) has the parity of its degree. The
dot product on an edge shows that its two endpoints have the same
parity. A leaf and its neighbor both have \(|w_v|=1\): the leaf
contributes one to the dot product of its incident root with \(w\),
so the other endpoint must contribute one too.

In a tree, change coordinate signs so that each root is an oriented
edge \(e_i-e_j\). If the diameter is at most three, every vertex is
a leaf or its neighbor. Then \(2r=\|w\|^2=r+1\), contrary to \(r\ge2\).
At diameter four the same holds except possibly at the center.
That coordinate must have absolute value three, since the drop on an
oriented edge is two and an adjacent coordinate has absolute value one.
Up to overall sign, the center has value three and all neighbors have
value one. All its edges point outward, so it has three neighbors.
Each neighbor has one incoming and two outgoing edges and thus two
leaves. This tree's Laplacian has eigenvalue \(2-\sqrt3\). To see
this, put zero at the center, use opposite values on two branches,
and put zero on the third. On each nonzero branch, values \(a,b\)
at the neighbor and its two leaves transform to \(3a-2b,b-a\).
The nonzero Laplacian eigenvalues agree with those of the edge
incidence Gram \(K\). Hence \(D\) has eigenvalue \(\sqrt3\).

For a graph with one cycle, parallel edges must have independent roots
on the same two coordinates. Their two equations of dot product two
force the corresponding coordinates of \(w\) to have absolute values
two and zero. Then all degrees are even, so there is no leaf and
the graph is just the parallel pair. Its two roots are orthogonal.
For an ordinary cycle with no leaves, the support of \(D\) is the
cycle itself. Row sums zero require alternating signs on its edges.
Its length is even. Length four has positive sign product and peak
eigenvalue two. Length at least six already contains the five-edge
path in the coordinate graph. If there are leaves, every degree is
odd. Every cycle vertex then has an attached branch. At cycle length
at least four, the long way between adjacent vertices and a branch
edge at each end give a path of at least five edges. At length three
this also occurs if any branch has depth at least two. If all the
branches are single leaves, all \(r\) coordinates have magnitude one,
contradicting \(\|w\|^2=2r\). This exhausts the coordinate types,
including \(D_4\), without an assumption on automorphisms.

**The seven-dimensional calculation.** Only type \(E_7\) remains.
Here is the finite enumeration used in the exact check. Assign the
upper-triangular entries of a seven-by-seven symmetric matrix one
row at a time from \(\{-1,0,1\}\), keeping every completed row
nonzero and of sum zero. When assigning a row, group the still
unassigned indices by their entries in every earlier row. Within
each group the new entries may be listed in increasing order:
permuting these indices preserves everything already assigned.
This retains at least one representative of each permutation class.
The recursion reaches 611 complete matrices. For each, test positive
definiteness of \(1733I-1000D\) by the signs of the leading principal
minors using exact integer elimination. This cutoff exceeds \(\sqrt3\).
One matrix survives. Ordinary permutation of its seven indices puts
it in the cyclic form stated above, and its characteristic polynomial
is \(z(z^3-7z+7)^2\). Wang identified this pattern in the cyclic
order-seven case. The enumeration here allows all symmetric matrices.
[Complete integer enumeration](../tests/test_four_column_spectral_completion.py) · [Wang, Lemma 5](https://doi.org/10.3390/math14193480)

Finally suppose there are \(t>0\) seven-blocks and \(s=n-7t\)
single zero indices on the row axis. The same numbers occur on the
column axis by equality of the two Gram spectra. Write \(D_R,D_C\)
for the errors there, so \(D_RY=YD_C\). On a row seven-block each
singleton column is constant, since the kernel of the seven matrix
is the constant line. Each seven-by-seven block sends the constant
line to the constant line, as does its transpose. Its row and column
sums therefore have one common odd value \(b_j\). On a fixed row
seven-block the internal Gram has row sum \(n\). Each singleton
column contributes seven to that sum, and each column seven-block
contributes \(b_j^2\). Thus
\[
                  n=7s+\sum_{j=1}^t b_j^2\ \ge\ 7s+t.
\]
Since \(n=7t+s\), it follows that \(s\le t\) and \(s\le n/8\).
The singleton indices are exactly the rows orthogonal to every other
row. This proves the claim, including the transposed version.

## A skew conference border from four missing coordinates

Let \(s\ge4\) be divisible by four. A skew sign core is an \(s\)-square
matrix \(S\) with \(S^{\mathsf T}=-S\) and every off-diagonal entry in
\(\{-1,1\}\). It occurs as a principal submatrix of a skew conference
matrix of order \(s+4\) if and only if
\[
             G=(s+3)I+S^2\succeq0,\qquad \operatorname{rank}G\le4.
                                                               \tag{1}
\]
In particular the original core is preserved, with the four additional
rows determined by skew symmetry once the four columns have been found.
Adding the identity to the completed conference matrix gives a real
Hadamard matrix of order \(s+4\).

For necessity, let \(X\) be the upper right border. Squaring the
conference matrix gives \(G=XX^{\mathsf T}\). Conversely, under (1)
the rank is four. The eigenvalues of \(S\) occur in conjugate pairs,
so the rank of \(G\) is even. Rank at most two would force
\(4s=\operatorname{tr}G\le 2(s+3)\). Apply the four-sign-column
Gram factorization above to \(I+S\), whose deficit at scale \(s+4\)
is exactly \(G\). The proof of that factorization also applies at
\(s=4\). This produces a sign matrix \(X\) with \(XX^{\mathsf T}=G\).

Since \(SG=GS\), the image of \(X\) is invariant under \(S\).
There is a unique real square \(D\) of side four with \(SX=-XD\).
Commutation and \(S^{\mathsf T}=-S\) give
\(X(D+D^{\mathsf T})X^{\mathsf T}=0\), so \(D\) is skew.
Applying \(G=(s+3)I+S^2\) to \(X\) yields
\[
                      X^{\mathsf T}X-D^2=(s+3)I_4 .
\]
Thus each row of \(D\) has three off-diagonal entries with squares
summing to three. Choose any four independent rows of \(X\). Their
determinant is divisible by eight by subtracting the first row from
the others, and has absolute value at most sixteen by Hadamard's
inequality. Their inverse is therefore dyadic, as is \(D\) by
\(SX=-XD\). If a dyadic triple of squared norm three needs a positive
power of two in its denominator, clearing it gives three integer
squares with sum divisible by four. Each must be even by reduction
modulo four, contradicting lowest terms. Thus each row of \(D\) has
all three off-diagonal entries in \(\{-1,1\}\). Direct multiplication
now gives the skew conference matrix
\[
                 \begin{pmatrix}S&X\\-X^{\mathsf T}&D\end{pmatrix}.
\]
This construction works for every four-column sign factor of \(G\).

**A spectral characterization.** The real quasi-orthogonality index of
\(S\) is the fewest coordinates one must adjoin to \(S\) as a principal
submatrix to obtain a real skew matrix whose Gram is scalar. If
\(\rho=\|S\|_{\rm op}\), the index equals \(s-2\mu\), where \(\mu\)
is the multiplicity of \(i\rho\). Earlier spectral characterizations
cover indices up to three and the skew conference submatrices obtained
by deleting one, two or three vertices.
[Boussaïri, Chergui, Sarir and Zouagui, Theorems 3.1 and 4.1](https://arxiv.org/abs/2410.19594) · [Greaves and Suda, Theorem 4.1](https://arxiv.org/abs/1601.02769)

At \(s\ge12\), a skew sign core has real index four if and only if
it extends to a skew conference matrix of order \(s+4\). Equivalently,
its characteristic polynomial is
\[
       (x^2+s+3)^{(s-4)/2}\,f(x),\qquad
       f(x)=(x^2+3)^2\quad\hbox{or}\quad f(x)=x^4+6x^2+1 .
                                                               \tag{2}
\]
Indeed, for index four the monic polynomial with roots the \(s/2\)
squared singular values, counted once per conjugate pair, is integral
by the even characteristic polynomial of \(S\). The root \(\rho^2\)
has multiplicity \((s-4)/2>2\) and only two other roots remain.
All algebraic conjugates have the same multiplicity, so \(\rho^2\)
is an integer. It is odd, since modulo two \(S\) equals \(J-I\),
which is invertible for even \(s\). The trace of \(SS^{\mathsf T}\)
is \(s(s-1)\). Its other four eigenvalues are positive and strictly
smaller than \(\rho^2\), hence
\[
               s-1<\rho^2<s+3+\frac{12}{s-4}.
\]
The only odd possibilities are \(s+1\) and \(s+3\). In the first
case the positive semidefinite matrix \((s+1)I+S^2\) has rank four
and diagonal two. Within each weight parity of \(I+S\), its
off-diagonal entries are divisible by four, hence zero by positivity.
There can be at most four such mutually perpendicular vectors of
positive norm in each parity. This contradicts \(s\ge12\). Thus
\(\rho^2=s+3\), proving (1).

Conversely, for a completed border, \(S\) acts on \(\operatorname{im}X\)
by a matrix similar to \(-D\), while \(S^2=-(s+3)I\) on its
orthogonal complement. The characteristic polynomial of \(D\) is
\(x^4+6x^2+\operatorname{Pf}(D)^2\). Its Pfaffian is a sum of three
signs, giving the two possibilities in (2). Every root of either
quartic has squared modulus at most \(3+2\sqrt2<s+3\), so (2)
also implies index four.

**What the operator norm alone forces.** Suppose
\(\|S\|_{\rm op}^2\le s+3\). If \(I+S\) has rows of both weight
parities, the four-column factorization above already gives (1).
Otherwise \(G/4\) is the Gram of unit vectors with pairwise products
in \(\{0,\pm1\}\). Simultaneous signed permutation of the rows and
columns makes \(G/4=\operatorname{diag}(J_{t_1},\ldots,J_{t_c})\)
and preserves skew symmetry of \(S\). Commuting with \(G\) makes the
row sums and column sums of each block of \(S\) all equal. In a
diagonal block this common value is zero by skew symmetry, so its
size \(t_i\) is odd. In a rectangular block, unequal side sizes would
force the common value to be zero, which is impossible with an odd
number of signs. Thus all classes have the same odd size \(t\mid s\).
If \(s=4p\) with \(p\) an odd prime, either \(t=1\) and \(S\) is
already a skew conference matrix, or \(t=p\) and (1) gives a skew
conference matrix of order \(s+4\). Applying the criterion at any
prescribed width still requires a skew sign core meeting the norm
or index hypothesis.

## Five missing coordinates in a skew conference matrix

Let \(s\equiv3\pmod4\), \(s\ge7\), and let \(S\) be a skew sign
core of side \(s\). It is a principal submatrix of a skew conference
matrix of order \(s+5\) if and only if
\[
                      G=(s+4)I+S^2\succeq0,\qquad
                      \operatorname{rank}G\le5.                 \tag{3}
\]
Necessity again follows from the border Gram. In the converse
direction the rank is five. It is odd because nonzero eigenvalues
of \(S\) occur in conjugate pairs and \(s\) is odd. Rank at most
three would give \(5s\le3(s+4)\). The five-column sign factorization
applied to \(I+S\) gives \(G=XX^{\mathsf T}\), with \(X\) a sign
matrix of side \(s\) by five.
[Five-column sign factorization](sign_core_border_completion.md#five-columns)

As in the four-column argument, \(SX=-XD\) determines a skew rational
matrix \(D\) of side five and
\(X^{\mathsf T}X-D^2=(s+4)I_5\). We first show that \(D\) is dyadic.
Every nonzero five-row minor of \(X\) has determinant divisible by
sixteen and of absolute value at most \(5^{5/2}<56\). The only
possible odd denominator prime is three. In fact \(X\) has rank five
modulo three. Otherwise a dependence modulo three uses \(k\) columns
with coefficients in \(\{-1,1\}\). After changing their signs, their
row sums are divisible by three. For \(k=1\) this is impossible.
For \(k=2,4\) every such sum is zero, giving a rational dependence.
For \(k=3\) each row consists of three equal signs, again giving a
rational dependence. For \(k=5\) the sums are all \(\pm3\). The
vector \(v\) of the five coefficient signs would then give
\[
          9s=\|Xv\|^2\le(s+4)\|v\|^2=5(s+4),
\]
contrary to \(s>5\). Here \(XX^{\mathsf T}=G\preceq(s+4)I\).
A five-row minor invertible modulo three therefore has absolute
determinant sixteen or thirty-two. Solving \(SX=-XD\) on those rows
proves the dyadic claim.

Each row of \(D\) has four off-diagonal entries whose squares sum
to four. If these dyadic entries had a nontrivial denominator \(2^h\),
clearing it would give four integer squares summing to \(4^{h+1}\).
An even sum divisible by eight cannot have exactly two odd terms
(reduce modulo four), or four odd terms (reduce modulo eight). All
four entries would be even, contradicting lowest terms. Thus \(D\)
is integral. Each row has either four entries of magnitude one or
one of magnitude two. By skew symmetry the second possibility would
isolate a pair of indices. No other row could then use four
off-diagonal entries of magnitude one, so every index would have to
belong to an isolated pair. Five is odd. Hence all off-diagonal
entries are signs and the block construction in the preceding
section yields the required skew conference matrix.

For \(s\equiv3\pmod4\), \(s\ge15\), condition (3) is also equivalent
to real quasi-orthogonality index five. For the forward direction
the complementary five-dimensional action is similar to \(-D\).
Since \(\|D\|_{\rm op}\le4\) by its absolute row and column sums,
its squared singular values are strictly below \(s+4\). Thus
\(\sqrt{s+4}\) has the required multiplicity as a singular value of
\(S\), and the index formula gives five.

Conversely suppose the index is five. The squared spectral radius
\(\rho^2\) has multiplicity \((s-5)/2>2\) in the polynomial of the
positive squared frequencies of \(S\), counted once per conjugate
pair. Here \(S\) has nullity one: modulo two it equals \(J-I\) of
rank \(s-1\). That frequency polynomial is integral, by expanding
\(\det(xI-S)/x\) in \(x^2\). Its other two roots therefore cannot
contain an algebraic conjugate of \(\rho^2\), so \(\rho^2\) is an
integer. The constant term of \(\det(xI-S)/x\) is odd, being a sum
of \(s\) odd principal determinants of even order. This makes
\(\rho^2\) odd. Trace now gives
\[
             s-1<\rho^2<s+4+\frac{20}{s-5}.
\]
For the stated range, the candidates are \(s,s+2,s+4\). The Gram
\(\rho^2 I+S^2\) has rank five. At \(\rho^2=s\) its diagonal is
one and all off-diagonal entries are odd, which forces rank one.
At \(\rho^2=s+2\) its diagonal is three. Orient the rows of \(I+S\)
to a common weight parity, conjugating the Gram by the same sign
changes. This is possible since \(s\) is odd. The off-diagonal
entries now equal one modulo four, so they are either \(-3\) or \(1\).
A pairing of \(-3\) would give opposite Gram vectors whose pairings
with a third vector cannot both equal one modulo four. Thus the
Gram equals \(2I+J\) of rank \(s>5\). The only remaining value is
\(\rho^2=s+4\), which gives (3). This is a completion criterion
for a given core. Constructing a core of index five at every
sufficiently large such \(s\) remains a separate existence question.

## Adding one vertex while preserving the spectral bound

Let \(S\) be any real skew matrix, let \(q>0\), and suppose
\(\|S\|_{\rm op}^2\le q\). For a real column \(x\), the exact test
for adding one vertex is
\[
 \left\|\begin{pmatrix}S&x\\-x^{\mathsf T}&0\end{pmatrix}\right\|_{\rm op}^2
        \le q
 \quad\Longleftrightarrow\quad qI+S^2\succeq xx^{\mathsf T}.       \tag{4}
\]
Indeed the eigenvalues of \(iS\) are real and occur in opposite pairs,
as do those of the bordered Hermitian matrix. Apply the Schur
complement test to \(\sqrt q I\) minus the latter matrix, whose upper
left block is \(\sqrt q I-iS\). For real \(x\), membership in the
range of that block is equivalent to \(x\in\operatorname{im}(qI+S^2)\):
orthogonality to its complex kernel gives orthogonality to the
conjugate kernel as well. On this real range the inverse of
\(\sqrt q I-iS\) acts as \((\sqrt q I+iS)(qI+S^2)^+\), where \(+\)
denotes the Moore–Penrose inverse. The skew term vanishes in the
quadratic form on \(x\). The scalar Schur condition is therefore
\(x^{\mathsf T}(qI+S^2)^+x\le1\). Together with the range condition
this is exactly the right-hand side of (4).

Suppose \(s\equiv3\pmod4\) and \(S\) is a skew sign core of side
\(s\) with \(\|S\|_{\rm op}^2\le s+4\). There is always a sign
column \(x\) satisfying (4) with \(q=s+4\), regardless of the
rank of \(G=qI+S^2\). To see this, orient its Gram vectors by the
row sign products of \(I+S\), as in the five-column factorization.
Write \(U\) for the matrix of oriented Gram vectors, of squared
length five. If two have dot product \(-3\), their half-sum \(a\)
is a unit vector and \(Ua\) is a sign column. Since
\(I-aa^{\mathsf T}\succeq0\), its outer product is bounded above by
\(UU^{\mathsf T}\). Otherwise distinct vectors have mutual product
one. Grouping identical vectors gives
\(UU^{\mathsf T}=J+4\operatorname{diag}(J_{t_1},\ldots,J_{t_c})\).
Here the all-ones column suffices. Undo the row orientations to
obtain \(x\) in the original coordinates.

The resulting skew sign core of side \(s+1\) thus satisfies the
four-missing-coordinate norm bound at that width. In particular,
if \(s=4p-1\) with \(p\) an odd prime, such a starting core implies
the existence of a skew conference matrix at \(4p\) or \(4p+4\)
by the preceding norm dichotomy. The construction of the new vertex
uses only \(S\) and never assumes a completed donor at either order.
