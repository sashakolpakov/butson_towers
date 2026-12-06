# Globally orthogonal rows and columns at every large multiple of four

For some absolute \(c>0\) and every sufficiently large multiple of
four \(n\), there is a sign square \(H=I+S\), with \(S^{\mathsf T}=-S\),
having at least
\[
                     c\,n^{2/3}
\]
rows perpendicular to **every** other row. The columns at the same
indices are perpendicular to every other column. The submatrix at
these indices is a full skew Hadamard matrix. The construction works
at the prescribed order \(n\), including \(n\equiv4\pmod8\). It leaves
the inner products between two unmarked rows uncontrolled.

The tournament constraint matters here. For symmetric sign squares
the multiscale construction already gives \(c n/\log n\) globally
orthogonal indices. The skew construction below allows one to fix
tournament arrows and to prescribe the mean Gram after those choices.
[Symmetric construction](multiscale_anchors.md)

## Choosing the marked entries and the width

Let \(k\) be the largest power of two at most
\(\gamma n^{2/3}\), with the positive absolute constant
\(\gamma\) chosen sufficiently small below. We use a skew conference
matrix \(Q\) of order \(k\), so its diagonal is zero, its other entries
are signs, and \(Q^2=-(k-1)I\). Such matrices at powers of two follow
by starting with the zero matrix of order one and replacing \(Q\) by
\[
 \begin{pmatrix}Q&I+Q\\-I+Q&-Q\end{pmatrix}.
\]
Direct multiplication verifies the identity at the doubled order.
Simultaneous sign changes of rows and columns make the first row
positive off its diagonal. The marked \(k\)-square corner of \(H\)
will be \(I+Q\).

The two Hadamard matrices \(I+Q,-I+Q\) supply a rectangular block
of width \(2k\). Negate any column with negative first entry. All
columns are now of the form \(u=(1,\sigma)^{\mathsf T}\), with
\(\sigma\) a sign word of length \(k-1\). All \(2k\) columns are
distinct for \(k\ge4\). Indeed the columns of either matrix are
orthogonal, and the cross inner products before normalization are
the entries of \((k-2)I+2Q\), of magnitudes less than \(k\).
The first column of the second matrix becomes all ones. For every
index \(i>1\), its two columns at \(i\) have positive first entry and
differ only at \(i\).

Choose an odd integer \(f\) between \(n/(110k)\) and \(n/(100k)\).
Since \(k\) is dyadic, there is an integer \(f\le b<2f\) with
\(2kb\equiv n-k\bmod f\). The integer \(h=(n-k-2kb)/f\) is
divisible by four and lies between \(90k\) and \(110k\) for large
\(n\). Split \(h=a_1+a_2\) into two Hadamard orders, each at least
\(h/3\). The two-order splitting theorem gives such a split at every
sufficiently large multiple of four. From each matrix take \(k\)
rows and make the first row positive by column sign changes.
[Two-order splitting theorem](partial_row_join.md)

To the right of the marked corner put \(b\) copies of the block
of width \(2k\) and \(f\) copies of each of the two other blocks.
Call this \(k\)-by-\((n-k)\) sign matrix \(U\). Its row Gram is
\((n-k)I\). Let \(W\) list its distinct columns \(u_\sigma\), and
let \(D=\operatorname{diag}(f_\sigma)\) list their multiplicities.
The number \(d\) of occurring types is at most \(2k+h\le112k\).
We have \(WDW^{\mathsf T}=(n-k)I\) and
\[
                   f\le f_\sigma\le(n-k)/k .
\]
The upper bound follows by testing the Gram identity in the
direction \(u_\sigma\), whose squared length is \(k\).

## Integer sums needed on the unmarked cells

Write \(S=\left(\begin{smallmatrix}Q&U\\-U^{\mathsf T}&T\end{smallmatrix}\right)\).
For a vertex \(x\) in unmarked cell \(\sigma\), let \((s_x)_\tau\)
be its row sum in \(T\) on cell \(\tau\). We require
\[
                W s_x=Q u_\sigma .
\]
These equations make the marked-to-unmarked block of \(S^2\) vanish.
The marked block is already \(Q^2-UU^{\mathsf T}=-(n-1)I\).

Use the invertible linear change of coordinates \(L\) taking
\((1,\sigma)\) to \((1,(1-\sigma)/2)\), and put \(V=LW\).
There is an integer right inverse \(R\) of \(V\) with at most one
nonzero entry, equal to a sign, in each row. For its first column use
the all-positive type. For every bit coordinate use the difference
between the two column types above which differ only in that bit,
in the order giving \(+1\). These \(k-1\) pairs and the all-positive
type have disjoint indices. Consequently \(G=I_d-RV\) has integer
entries of magnitude at most two, \(VG=0\), and \(Gz=z\) on \(\ker V\).

First solve the integer equations without size bounds. Let \(p_\sigma\)
have entries \(f_\tau-[\sigma=\tau]\) reduced modulo two to zero or one,
and set \(T_\sigma=LQ u_\sigma\). In the parity calculation for prescribed
tournament rows, the positive border is the first mark, the underlying
tournament has \(v=n-1\) vertices, \(t=k-1\) of them are marked, and
\(N=n-k\) are unmarked. The calculation gives
\(Vp_\sigma\equiv T_\sigma\bmod2\). Hence
\(s^0_\sigma=p_\sigma+R(T_\sigma-Vp_\sigma)\) has the correct
parities and \(V s^0_\sigma=T_\sigma\).
There is a skew integer matrix \(A\) whose row \(\sigma\), transposed,
satisfies \(V A_{\sigma,:}^{\mathsf T}=f_\sigma T_\sigma\), with
\(A_{\sigma\tau}\equiv f_\sigma f_\tau\bmod2\) off the diagonal.
Indeed start with any skew \(A_0\) of these parities and write
\(E=(D[\,T_\sigma\,]^{\mathsf T}-A_0 V^{\mathsf T})/2\), where
\([\,T_\sigma\,]\) lists the \(T_\sigma\) as columns. It follows
from the parity identity that \(E\) is integral. The Gram identity
and skewness of \(Q\) give \(VE=-(VE)^{\mathsf T}\). Set
\(A=A_0+2(ER^{\mathsf T}-RE^{\mathsf T}-R(VE)R^{\mathsf T})\)
and multiply by \(V^{\mathsf T}\) to check the claim.
[Individual parities and skew totals](triangle_tournament_completion.md#protecting-a-growing-set-of-prescribed-vertices)

## Rounding the cell totals and the individual degrees

We use the following consequence of Spencer's discrepancy theorem.
For an \(m\)-square real matrix \(D_0\) with entries of magnitude
at most \(b_0\), and any \(z\in\mathbb R^m\), one can round every
coordinate of \(z\) to its floor or ceiling so that
\(\|D_0(\widehat z-z)\|_\infty\le C b_0\sqrt m\) with absolute \(C\).
Indeed, Spencer's theorem gives a signing with this bound for any
subset of the columns, by setting the other columns to zero.
Subtract the integer parts of \(z\). For dyadic fractions of
denominator \(2^j\), round the odd numerators up or down according
to a signing of their columns. The error at this step is at most
\(2^{-j}C b_0\sqrt m\), and the next denominator is \(2^{j-1}\).
The errors sum to at most \(C b_0\sqrt m\). For arbitrary fractions
use dyadic approximations within \([0,1]\), keeping integer
coordinates fixed, and pass to a subsequence with the same integral
rounding. [Spencer's theorem](https://doi.org/10.1090/S0002-9947-1985-0784009-0) ·
[Bounded real matrix formulation, Theorem 1](https://www.cs.toronto.edu/~anikolov/Prague18/Lectures/lect2.pdf) ·
[Lovász, Spencer and Vesztergombi on linear discrepancy](https://doi.org/10.1016/S0195-6698%2886%2980041-5)

The real skew solution
\[
                  A^\#=\frac{D W^{\mathsf T}Q^{\mathsf T}W D}{n-k}
\]
satisfies \(A^\# V^{\mathsf T}=A V^{\mathsf T}\). Its contribution
to an individual row has the uniform bound
\[
      |A^\#_{\sigma\tau}|/f_\sigma
           \le f_\tau k\sqrt{k-1}/(n-k) \le \sqrt k ,
\]
by \(\|Q\|=\sqrt{k-1}\) and the multiplicity bound. Put
\(C=(A^\#-A)/2\). It is skew, \(CV^{\mathsf T}=0\), and
\(GCG^{\mathsf T}=C\). On skew matrices consider the linear map
\(C\mapsto2GCG^{\mathsf T}\), recording only the strict upper triangle
on each side. Its matrix is square of order \(\binom d2\), and its
coefficients \(2(G_{\sigma i}G_{\tau j}-G_{\sigma j}G_{\tau i})\)
have magnitude at most 16. The rounding bound gives a skew integral
\(\widehat C\) for which \(A_*=A+2G\widehat C G^{\mathsf T}\) differs
from \(A^\#\) by at most \(C_1d\) in every entry. Since \(VG=0\),
\(A_*\) retains the integer equations and parities of \(A\).

Write \(a_\sigma\) for row \(\sigma\) of \(A_*\), transposed. The
integer vector \(z=(a_\sigma-f_\sigma s^0_\sigma)/2\) satisfies
\(Vz=0\), so \(Gz=z\). Distribute this total among the \(f_\sigma\)
vertices by recursively splitting each group as evenly as possible.
If a group of size \(s\ge2\) holds the integer vector \(w\), let
\(r=\lfloor s/2\rfloor\). Apply the rounding bound to \(G\) and
\((r/s)w\), give the resulting integer vector \(w'\) to the first
\(r\) vertices, and give \(w-w'\) to the others. The two groups have
opposite errors in their \(G\)-images, both of infinity norm at most
\(2C\sqrt d\). For a child of size \(s'\), the change in the
\(G\)-image **per vertex** is therefore at most \(2C\sqrt d/s'\).
Every child has size at most \(2s/3\). Along a path ending in a
singleton the reciprocals of the child sizes sum to at most
\(1+2/3+(2/3)^2+\cdots=3\).

If the singleton at \(x\) receives \(z_x\), put
\(s_x=s^0_\sigma+2Gz_x\). The identity
\(\sum_x z_x=z\) within its cell gives the required total
\(a_\sigma\). The equations at each vertex follow from \(VG=0\),
and the factor two preserves its parities. The path bound gives
\(\|s_x-a_\sigma/f_\sigma\|_\infty\le C_2\sqrt d\) at every vertex.

Combining the two roundings gives
\[
       \max_{x,\tau}|(s_x)_\tau|
        \le \sqrt k+C_1 d/f+C_2\sqrt d.
\]
Since \(d\le112k\), \(f\ge n/(110k)\), and
\(k\le\gamma n^{2/3}\), we can ensure
\(f\ge C_3\sqrt{k}\) for any fixed \(C_3\) by choosing
\(\gamma\) sufficiently small. The displayed bound is then at most
\(f/2\) for large \(n\).

For two distinct cells the prescribed margins in opposite directions
have opposite totals because \(A_*\) is skew. They have the parities
of their opposite cell sizes. Inside each cell the total is zero and
the parity is that of its size minus one. The integral bipartite and
tournament flow criteria therefore realize these margins, since every
absolute value is at most half the smallest cell size. This fills \(T\)
with signs off its zero diagonal. The result \(H=I+S\) satisfies
\(HH^{\mathsf T}=H^{\mathsf T}H=I-S^2\); all marked rows and columns
have the required orthogonality.
[Flow inequalities for the two kinds of cell](triangle_tournament_completion.md#prescribing-two-complete-rows)

## How much room the real cell sums leave

At larger \(k\) one can still put the real solution strictly inside
every cell's capacity. Take a dyadic \(k\) of order
\(\delta n/\sqrt{\log n}\), with a small fixed \(\delta>0\), and use
the same width construction. Keep its rectangular block \(U\) fixed,
and replace the skew conference corner by \(Q'=JQJ\), where
\(J\) is diagonal with independent uniform signs. For fixed types
\(u,w\), the entry \(u^{\mathsf T}Q'w\) is a quadratic form in
those signs. Its symmetric coefficient matrix is the symmetric part
of \(\operatorname{diag}(u)Q\operatorname{diag}(w)\), with zero
diagonal, Frobenius norm at most \(k\) and operator norm at most
\(\sqrt{k-1}\). The Hanson–Wright inequality and a union bound over
at most \((112k)^2\) pairs give a single \(J\) for which all entries
have magnitude at most \(C(k\sqrt{\log n}+\sqrt{k}\log n)\).
For the stated \(k\), this is at most \((n-k)/4\) for a sufficiently
small \(\delta\) and all sufficiently large \(n\).
[Rudelson and Vershynin, Theorem 1.1](https://arxiv.org/abs/1306.2872)

In particular \(T_0=U^{\mathsf T}(Q')^{\mathsf T}U/(n-k)\) is skew,
has every entry in \([-1/4,1/4]\), and satisfies \(UT_0=-Q'U\)
exactly. Its sum on each pair of distinct cells uses at most one
quarter of their sign capacity. A simultaneous sign change on
marked rows and columns restores a positive border if desired,
without changing \(T_0\). This establishes slack in the real
equations well past \(k\asymp n^{2/3}\). Extending the sign theorem
to this larger \(k\) still requires integral skew totals and
compatible individual degrees within the available cell sizes.

## Prescribing the tournament between the marked vertices

There is also an absolute \(c'>0\) such that **every** tournament on
at most \(c'n^{1/3}\) vertices can be prescribed on
the marked indices at order \(n\). Every one of its vertices gives
a globally orthogonal row and column. In this version the small
corner itself can have arbitrary inner products.

Include the positive border, and add any necessary marked vertices
with freely chosen arrows to reach a power of two \(k\ge4\), at most
twice the required size plus four. Let \(Q\) be this skew corner in
\(S\); \(I+Q\) is now prescribed. Normalize the Walsh matrix \(F_k\)
to have first row and column positive. For each column \(h_j\) of
\(I+Q\), the Hadamard matrix \(\operatorname{diag}(h_j)F_k\) has
first column \(h_j\) and first row positive. Concatenate the \(k\)
matrices and move these first columns to the front in their prescribed
order. These \(k\) rows of width \(k^2\) are orthogonal and begin
with exactly the required corner.

Choose odd \(f\) between \(n/(110k^2)\) and \(n/(100k^2)\). Append
\(f\) whole copies of each of the \(k\) Walsh matrices, as well as
\(f\) copies of the block of width \(2k\) made from a separate
dyadic skew conference matrix. Thus every type already present occurs
at least \(f\) times among the unmarked columns, and the disjoint
coordinate pairs still give \(R\). Append \(b\) copies of one Walsh
matrix, choosing \(f\le b<2f\) so that \(kb\equiv n-k^2\bmod f\).
The remaining width is \(fh\) with
\[
              h=(n-k^2-kb)/f-k^2-2k.
\]
Here \(4\mid h\), since \(f\) is odd and \(4\mid k,n\). The
integer \(h\) is comparable to \(k^2\) and larger than
\(3k\). For growing \(k\), split \(h\) into two Hadamard orders as
before and use \(f\) copies of the \(k\)-row blocks from each.
Bounded \(k\) is covered by padding the original tournament up to
a growing admissible \(k\). The resulting \(d=O(k^2)\) types all
have multiplicity at least \(f\).

The rectangular Gram is now \(P=WDW^{\mathsf T}=(n-1)I+Q^2\).
It commutes with \(Q\) and is bounded above by \((n-1)I\), so
\(f_\tau\le (n-1)/k\) as before. Since \(\|Q\|\le k-1\) and
\(k^2=o(n)\), we have \(\|P^{-1}\|\le 2/n\). Use the real skew
solution \(A^\#=D W^{\mathsf T}P^{-1}Q^{\mathsf T}W D\); its
entries divided by \(f_\sigma\) have magnitude at most \(2k\).
All the parity and rounding calculations still apply. The upper
bound on an individual signed margin is now
\[
          2k+C_1d/f+C_2\sqrt d.
\]
Taking \(c'\) small makes \(f\) larger than any needed constant
times \(k\), so these margins are at most \(f/2\).
The same degree flows complete the proof.

## A subspace with \(2k\) exact singular values

In both constructions \(P=UU^{\mathsf T}=(n-1)I+Q^2\) is positive
definite. Thus \(U^{\mathsf T}P^{-1/2}\) is an isometric embedding of
\(\mathbb R^k\) in the unmarked coordinates. Together with the marked
coordinate space its image spans a \(2k\)-dimensional subspace
\(\mathcal E\). The vanishing cross block \(QU+UT=0\) gives
\(TU^{\mathsf T}=-U^{\mathsf T}Q\). Since \(Q\) commutes with
\(P^{1/2}\), the matrix of \(S\) on \(\mathcal E\), in these isometric
coordinates, is
\[
       \begin{pmatrix}Q&P^{1/2}\\-P^{1/2}&-Q\end{pmatrix}.
\]
Its square is \(-(n-1)I_{2k}\). Both \(\mathcal E\) and its
orthogonal complement are invariant under \(S,H\) and \(H^{\mathsf T}\).
On \(\mathcal E\), \(H^{\mathsf T}H=nI_{2k}\), so **at least
\(2k\) singular values of \(H\) equal \(\sqrt n\)**. Further copies
of that singular value can occur on the complement
\(\{0\}\oplus\ker U\).

There is a direct finishing test for any such signed square with
\(U\) of full row rank. Let \(K=\ker U\), with dimension
\(r=n-2k\), and let \(T_K\) be the restriction of the unmarked
skew matrix to \(K\). The whole square is Hadamard precisely when
\(T_K^2=-(n-1)I_K\). If \(r\le2\), this equation follows already.
Indeed, \(r\) is even, and in dimension two the square of every real
skew matrix is a scalar matrix. The residual Gram has trace \(nr\):
the full square has \(n^2\) sign entries of squared magnitude one,
and its Gram on \(\mathcal E\) accounts for \(2kn\) of the trace.
Thus the only possible scalar for the residual Gram is \(n\).

At larger \(r\) one can test the marked columns alone for the same
conclusion. Project the unmarked coordinate vectors orthogonally onto
\(K\), writing \(z_j=\Pi_K e_j\). If the symmetric matrices
\(z_jz_j^{\mathsf T}\) span all symmetric operators on \(K\), any
sign filling with the stated global orthogonality is Hadamard. In
fact \(D=-(n-1)I_K-T_K^2\) is the entire remaining Gram defect.
For every \(j\), its inner product with \(z_jz_j^{\mathsf T}\)
is the diagonal defect at \(j\), which vanishes because that column
has \(n\) signs. The spanning hypothesis forces \(D=0\). This test
needs at least \(r(r+1)/2\) projected coordinates and only \(n-k\)
are available. The construction above with \(k\) of order \(n^{2/3}\)
does not yet reach that range.

There is also a gap in how many indices of a skew sign square can
still have a nonzero inner product. Let \(B\) consist of those indices,
\(b=|B|\), and let \(q\) be the rank of the defect
\(F=H^{\mathsf T}H-nI\). For every skew sign square, regardless of
how its signs were chosen,
\[
                  b(b-1)\ \ge\ (n-1)q .
\]
Indeed, \(M=\operatorname{im}F\) lies in the coordinates \(B\).
It is invariant under \(S\) because \(F=-(n-1)I-S^2\). As \(F\)
vanishes on \(M^\perp\) and has zero trace, the squared Frobenius norm
of \(S\) restricted to \(M\) equals \((n-1)q\). This much of the norm
lies in \(S_{BB}\), whose squared Frobenius norm is \(b(b-1)\).
Every eigenvalue of \(-S^2\) has even multiplicity: real skew matrices
split orthogonally into rotation blocks of size two, with nullity
even in even dimension. A nonzero traceless \(F\) has both a positive
and a negative eigenvalue. Thus \(q\ge4\) whenever \(H\) fails to be
Hadamard. In particular, if a random skew sign square at even order
has an expected number of defective indices less than
\((1+\sqrt{16n-15})/2\), some draw is Hadamard. The mean-Gram theorem
below does not bound that number.
[Support and rank for general sign squares](gram_support_repair.md)

## Exact repairs at defect rank four

Let \(4\mid n\), put \(h=n-1\), and write \(F=-hI-S^2\). Changing
one star means reversing any chosen arrows incident with one vertex and
keeping every other arrow. For \(F\ne0\), such a change gives a skew
Hadamard matrix **if and only if**
\[
    \operatorname{rank}F=4,\qquad
    (F^2)_{ii}=\tfrac14\operatorname{tr}(F^2)
          \quad\text{for some vertex }i.
\]
The test involves integer inner products alone. The successful index
can be used directly to construct the missing row and column.

To prove necessity, suppose \(C^2=-hI\) and \(S=C+\Delta\) differs
from \(C\) only at vertex \(i\). Then
\(\Delta=e_iw^{\mathsf T}-we_i^{\mathsf T}\) for a nonzero \(w\)
orthogonal to \(e_i\). Expanding \(F=-C\Delta-\Delta C-\Delta^2\)
shows that its image is contained in
\(\operatorname{span}(e_i,w,Ce_i,Cw)\). The preceding even-multiplicity
and trace argument gives \(\operatorname{rank}F\ge4\). Thus this span
is exactly \(M=\operatorname{im}F\), and in particular \(e_i\in M\).
At rank four the nonzero eigenvalues of \(F\) are a pair of opposite
numbers, each of multiplicity two. Hence \(F^2=d\Pi_M\), where
\(d=\operatorname{tr}(F^2)/4>0\) and \(\Pi_M\) is the orthogonal
projection. The displayed diagonal test is equivalent to \(e_i\in M\).

Conversely, suppose the test holds and delete index \(i\) from \(S\),
leaving a skew matrix \(T\) of order \(h\). The space \(M^\perp\)
lies in the retained coordinates. There \(T\) agrees with \(S\) and
squares to \(-hI\), since \(S\) commutes with \(F\). Its orthogonal
complement within the core has dimension three. The sum of the
squared singular values of \(T\) on those three dimensions is
\[
              h(h-1)-(n-4)h=2h .
\]
A real skew operator in dimension three has one zero singular value
and a pair of equal singular values. Thus the pair equals \(\sqrt h\).
It follows that \(hI+T^2\) is positive semidefinite of rank one.
Every diagonal entry is one because each row of \(T\) contains
\(h-1\) signs. Consequently \(hI+T^2=xx^{\mathsf T}\) for a sign
vector \(x\), which can be read from any column. Also \(Tx=0\),
since \(T^2x=0\) and \(T\) is skew. Restoring the deleted vertex as
the first index gives the exact repair
\[
       C=\begin{pmatrix}0&x^{\mathsf T}\\-x&T\end{pmatrix},
       \qquad C^2=-hI,\qquad H'=I+C .
\]

### Sixteen candidates for a repair preserving the good subspace

For an arbitrary rank-four defect, one can decide whether any skew
Hadamard completion preserves the action of \(S\) on \(M^\perp\).
Let \(P=\Pi_M\) and \(S_0=S(I-P)\). Any such completion replaces
\(S\) by \(S_0+K\), where \(K\) is skew, vanishes on \(M^\perp\),
and satisfies \(K^2=-hI\) on \(M\). Indeed skewness makes the
orthogonal complement of \(M^\perp\) invariant too.

Choose an oriented orthonormal identification of \(M\) with the
quaternions. Every real skew operator on this space is uniquely
\(L(p)+R(q)\), left and right multiplication by pure quaternions
\(p,q\). The two three-dimensional spaces intersect trivially and
together span the six-dimensional space of skew operators. The square is
\[
       -(|p|^2+|q|^2)I+2L(p)R(q).
\]
For nonzero \(p,q\) the last product is invertible and has trace zero,
as is seen on the three imaginary quaternion basis units by bilinearity.
Thus each allowable \(K\) lies in one of the two three-dimensional
spaces. In either space take a basis \(K_1,K_2,K_3\) extended by zero
on \(M^\perp\). The matrix with rows
\(((K_1)_{ij},(K_2)_{ij},(K_3)_{ij})\), \(i<j\), has rank three
because a skew matrix is determined by its entries above the diagonal.
Choose three independent rows. Assigning signs to those three entries
of \(S_0+\sum_l t_l K_l\) determines \(t_1,t_2,t_3\). Try the eight
assignments in each space and retain exactly the matrices whose entries
off the diagonal are signs and whose square is \(-hI\).

These tests can all be made over the rationals. Both \(M\) and
\(M^\perp\) have rational bases. If \(D_0\) is the metric matrix in
a rational basis of \(M^\perp\) and \(J_0\) represents \(S\) there,
then \(D_0J_0\) is alternating. Its determinant is a rational Pfaffian
square, and \(\det J_0=h^{(n-4)/2}\) is a square since \(4\mid n\).
Thus \(\det D_0\) is a rational square. Putting the two orthogonal
bases together shows that the metric determinant on \(M\) is a
rational square as well. In dimension four the two quaternion spaces
above are the self-dual and anti-self-dual alternating two-forms:
for instance left and right multiplication by \(i\) rotate the
\((1,i)\) plane alike and the \((j,k)\) plane in opposite directions.
The Hodge star in a rational basis uses the inverse metric and the
square root of its determinant, both rational here. Its two
eigenspaces therefore supply rational bases for the linear tests.

Every repair whose skew change has rank two is included, even if it
reverses many arrows. Indeed if \(S=C+\Delta\) for a conference
matrix \(C\) and a skew change of rank two, the same expansion gives
\(\operatorname{im}F\subset\operatorname{im}\Delta+C(\operatorname{im}\Delta)\).
At a nonzero defect equality of dimensions again gives rank four
and \(\operatorname{im}\Delta\subset M\). Skewness forces \(\Delta\)
to vanish on \(M^\perp\), exactly the action retained by the test.
Repairs acting on \(M^\perp\) require a larger search.

## An exact conditional second moment

For an absolute \(c_0>0\) one can fix the complete marked rows and
columns of a skew Hadamard corner of size \(k\ge c_0\sqrt n\) and
choose a finite law of completions with
\(\mathbb E(H^{\mathsf T}H)=\mathbb E(HH^{\mathsf T})=nI_n\).
Each marked row and column is globally orthogonal in every draw.
Every tournament on at most \(c_1 n^{1/4}\) vertices, for an
absolute \(c_1>0\), admits the same conclusion with its prescribed
arrows. The law in each case is chosen for those fixed stars.

Indeed take the largest dyadic \(k\le\delta\sqrt n\) for the skew
Hadamard corner. For the tournament, include the border and pad to
a dyadic \(k\le\delta n^{1/4}\) large enough to contain it, choosing
\(c_1\) small enough. The two width constructions give respectively
\(f_{\min}\ge n/(110k)\) and \(f_{\min}\ge n/(110k^2)\). For
sufficiently small absolute \(\delta\), each is at least
\(64\sqrt{n-1}\). The zero bit pattern and the \(k-1\) disjoint
coordinate-difference pairs occur among the unmarked columns.
Removing the positive border leaves \(k-1\) prescribed tournament
rows with zero sums and with mutual inner products \(-1\), as follows
from orthogonality of the original marked rows of \(H\). The
disjoint-pairs theorem at \(v=n-1\) now supplies a finite law of
regular tournament completions with all these rows fixed and all
entries of the mean Gram defect zero. Restoring the border gives
the displayed expectation. [Conditional mean Gram and disjoint-pairs criterion](triangle_tournament_completion.md#the-conditional-mean-gram-with-prescribed-stars)

In particular, write the \(k\) fixed row vectors as columns
\(h_1,\ldots,h_k\). From a draw choose a uniform unmarked row and
give it an independent uniform sign, obtaining a centered vector \(X\).
Its conditional covariance for the fixed stars is exactly
\[
       \mathbb E XX^{\mathsf T}
         =\frac{nI-\sum_{i=1}^k h_i h_i^{\mathsf T}}{n-k}
         =\frac{n}{n-k}\,\Pi_{\operatorname{span}(h_1,\ldots,h_k)^\perp}.
\]
The first equality subtracts the contribution of the fixed rows from
the full mean Gram. The same argument gives the column covariance
using the prescribed column vectors.

## Finite replay

Run `python -m theory.code.skew_orthogonal_stars` from the repository
root. At width 1572 the replay uses the dyadic corner of order eight
and rectangular blocks taken from orders twelve and sixteen. It draws
integer roundings and checks the margin bounds directly before filling
the tournament. Integer matrix multiplication then checks each of the
eight marked rows against all 1572 rows and repeats the check for
columns. With seed 19 the largest absolute signed margin is 15, the
smallest cell has size 33, and rows 9 and 10 have inner product
\(-704\). The discrepancy bound in the proof applies across orders
independently of the success rate of these finite draws.
[Replay](../code/skew_orthogonal_stars.py)
