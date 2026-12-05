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
