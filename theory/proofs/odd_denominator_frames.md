# Exact orthogonality with one allowed denominator prime

**Theorem.** Fix any odd prime \(p\). At every order \(n\) divisible by
four there is an \(n\)-by-\(n\) matrix \(Y\) over \(\mathbb Z[1/p]\)
such that
\[
 YY^{\mathsf T}=Y^{\mathsf T}Y=nI,\qquad Y_{ij}\equiv1\pmod2.
\]
Here reduction modulo two is defined because \(p\) is odd. Both Gram
identities are equalities of rational matrices. Write \(n=4\cdot 2^s m\)
with \(m\) odd. A common denominator is \(d=p^{\lceil\log_p m\rceil}\),
so \(m\le d<pm\). More generally, every odd integer \(d\ge m\) works as
a common denominator.

The condition one still needs is integrality at \(p\) on the same
matrix. It would make all entries odd integers. The squared norm of
each row is \(n\), forcing all \(n\) entries in it to be signs.

## A square-root denominator at every sufficiently large order

Fix any odd prime \(p\). For every sufficiently large \(n=4m\) there
are an even integral matrix \(Y_0\) and a rational matrix \(Y\), both
of order \(n\) and Gram \(nI_n\), such that
\[
 hY\text{ has only odd integer entries},\qquad
 h=p^{2k}=O_p(\sqrt n),\qquad \operatorname{rank}(Y-Y_0)=4 .
\]
Only four invariant factors contain a denominator. If the prime
divisors are free, one can take \(h\le\sqrt{n/8}+8\). When the odd
part of \(m\) tends to infinity one can take \(h=(1+o(1))\sqrt n/4\).
Every such change of rank at most four requires \(h\ge\sqrt n/4\).

First choose integers \(x_1,\ldots,x_4\) such that
\[
  \sum_i x_i^2=m,\qquad t=\sum_i x_i\equiv m\pmod8,\qquad
                    \sqrt{2m}\le t\le2\sqrt m .
\]
First suppose \(32\nmid m\). Choose \(t=2\sqrt m-O(1)\) strictly below
\(2\sqrt m\) so that \(4m-t^2\) is a sum of three squares. For
odd \(m\), take \(t\equiv m\pmod8\). The difference is three
modulo eight. For even \(m=2^e u\), \(u\) odd, the following
choices form residue classes of bounded modulus. Take the largest
admissible \(t<2\sqrt m\).

| \(e\) | Choice of \(t\) | Three-square test |
|---|---|---|
| 1 | \(t=2z\equiv m\bmod8\) | \((4m-t^2)/4=2u-z^2\) is one or five modulo eight. |
| 2 | \(t=4z\), \(z\) odd | \((4m-t^2)/16=u-z^2\). For \(u\equiv3\bmod4\) this is two modulo four. For \(u\equiv1\bmod8\) choose \(z^2\equiv u-8\bmod16\) to give valuation three. For \(u\equiv5\bmod8\) choose \(z^2\equiv u-4\bmod32\) to give four times a number one modulo eight. |
| 3 | \(t=8z\) | \(4m-t^2=32(u-2z^2)\) has odd two-adic valuation. |
| 4 | \(t=8z\) | \((4m-t^2)/64=u-z^2\). Take \(4\mid z\) for \(u\not\equiv7\bmod8\), and \(z\equiv2\bmod4\) for \(u\equiv7\bmod8\). |

All residues one modulo eight are squares modulo 16 and 32, as the
odd residues show directly. The three-square theorem supplies
\(4m-t^2=y_1^2+y_2^2+y_3^2\). For odd \(m\), choose the signs to
make \(t+y_1+y_2+y_3\) divisible by four. For even \(m\) all \(y_i\)
are even. The four numbers \(t/2,y_1/2,y_2/2,y_3/2\) have squared
norm \(m\) and hence even sum. In either case applying the symmetric
order-four Walsh matrix to \((t,y_1,y_2,y_3)\) and dividing by four
gives the required integral \(x_i\).
[Three-square criterion](https://isa-afp.org/entries/Three_Squares.html)

If \(32\mid m\), start at \(m\) and repeatedly divide the current
integer by four as long as it is divisible by eight. This writes
\(m=4^j M\) with \(j\ge2\) and \(M\equiv2,4,6\bmod8\).
We seek four integers of norm squared \(M\) and sum \(2T\). The
even case of the Walsh calculation above supplies them whenever
\(M-T^2\) is a sum of three squares, including zero. For \(M\equiv
2,6\bmod8\), every \(T\le\sqrt M\) with \(T\ge0\) passes and we use
\(\lfloor\sqrt M\rfloor\). This is at least \(\sqrt{M/2}\) for
\(M\ge12\) and directly for \(M=2,6,10\). For \(M\equiv4\bmod8\)
use the largest odd \(T\le\sqrt M\). The difference is three modulo
eight. For \(T\ge5\) we have \(T/\sqrt M>T/(T+2)\ge5/7>1/\sqrt2\).
At \(M=4,12,20\) instead use \(T=2,3,4\), respectively. Multiplying
the resulting four integers by \(2^j\) gives squared norm \(m\)
and sum \(t=2^{j+1}T\), which is divisible by eight. Thus
\(\sqrt{2m}\le t\le2\sqrt m\), with \(2\sqrt m-t=O(2^j)\).
In particular \(t/(2\sqrt m)\to1\) whenever the odd part tends to infinity.

Take \(h\) to be the least even power of \(p\) at least \(m/t\).
Then \(h\equiv1\pmod8\), \(m\le ht\), and \(h\le p^2\sqrt m\).
There is an odd integer vector \(v\) of length \(m\) with
\(v^{\mathsf T}v=ht\) and at least one unit coordinate. Indeed
\(ht-m+3\) is positive and three modulo eight, so is a sum of three
odd squares. Use those three entries and take the other \(m-3\)
entries equal to one. Alternatively choose the least \(h\equiv1
\pmod8\) at least \(m/t\) for the bound without a prescribed prime.
The rank-four block formula with \(P=vv^{\mathsf T}/h\) now gives
\(Y\), and setting \(P=0\) gives \(Y_0\). The calculation uses
only \(P^2=tP\) and the two displayed identities for \(x_i\).
The image of \(hY\bmod h\) is a free module of rank four.
Finally \(h(Y-Y_0)\) has \(n^2\) odd entries, while its rank is
four and its operator norm is at most \(2h\sqrt n\). Comparing
squared Frobenius norms gives \(n^2\le16h^2 n\), as claimed.
[Block formula and the rank bound](two_sided_paley_panel.md#constructing-an-odd-residual-matrix-of-the-prescribed-norm)

At the target \(h=1\), the same inequality for rank \(r\) gives
\(r\ge n/4\). Thus reaching a Hadamard matrix from any even
integral matrix of Gram \(nI_n\) requires changing at least that many
independent directions.
[Exact checks of both Grams and the rank modulo the denominator prime](../tests/test_odd_denominator_frames.py)

## A quaternion line of prescribed norm

Let \(L=\mathbb Z+\mathbb Zi+\mathbb Zj+\mathbb Zk\) be the integer
quaternions. Begin at \(n=4m\) with \(m\) odd. By the four-square
theorem choose \(q\in L\) of norm \(m\) (the norm is the sum of the four
squared coordinates). Choose \(v\in L^m\) with every coordinate of odd
norm and \(v^*v=d\). For instance, take \(v_1\) of norm \(d-m+1\)
by four squares and all remaining coordinates equal to 1.

Put \(h=(1+i+j+k)/2\), a unit quaternion, and form
\[
 U=I+\frac{v(h-1)v^*}{d},\qquad T=U(qI).
\]
On the right quaternion line \(v\mathbb H\), the first matrix sends
\(v b\) to \(v h b\); on its perpendicular complement it is the
identity. Hence \(UU^*=U^*U=I\) and \(TT^*=T^*T=mI\).

Every one of the four coordinates of
\[
 (2dT)_{ij}=2d\,\delta_{ij}q+v_i\,(-1+i+j+k)\,\overline{v_j}q
\]
is an odd integer. To see this, reduce \(L\) modulo two. Left or right
multiplication by any of \(1,i,j,k\) permutes the four basis elements
there. Consequently, multiplying their sum by an integral quaternion
of odd coordinate sum fixes that sum. Odd norm implies odd coordinate
sum, and quaternion conjugation preserves parity. This proves the
claim on both sides of the middle factor.

Let \(\rho\) represent each quaternion by left multiplication on the
orthonormal real basis \(1,i,j,k\). It respects multiplication and takes
conjugate transpose to transpose. Set \(Y=2\rho(T)\). Each real entry
of \(dY\) is a coordinate of \(2dT\), up to sign. Both Grams of \(Y\)
are \(4mI\), and the entry condition follows. Tensoring with a Sylvester
matrix of order \(2^s\) proves the theorem at \(n=4\cdot2^s m\).
The representation has fixed real dimension four at every odd \(m\).

Taking \(d=m\) and \(v=\mathbf 1\) is the constant-projector
construction already studied in the archived Hurwitz work, up to the
choice of multiplying \(q\) on the right or left. Allowing an
independently prescribed denominator gives all the odd primes dividing
\(m\) the same treatment as the other odd primes: none of them must
occur in the denominator.

## Can this one operation remove its denominator?

For \(m>1\) the displayed choice of \(v\) cannot itself yield an
integral \(Y\). If \(m\ge3\), choose distinct \(i,j>1\); then
\[
              |T_{ij}|^2=|(h-1)q/d|^2=m/d^2<1 .
\]
If \(Y\) had odd integer entries, all four coordinates of \(T_{ij}\)
would be odd half-integers, whose squared norms sum to at least one.
The failure is visible in a single off-diagonal quaternion.

In fact one can make \(d\) the least common denominator for every odd
\(m\ge3\). Choose a primitive integral \(q\) of norm \(m\) as follows.
By the three-square theorem, \(4m-1=x^2+y^2+z^2\). Its residue three
modulo eight forces \(x,y,z\) all odd. Choose their signs to make
\(1+x+y+z\) divisible by four. Apply the order-four Walsh sign matrix
with first row and column all positive to \((1,x,y,z)^{\mathsf T}\)
and divide by four. All four
coordinates are integral since the last three rows each change two
signs. Their sum is one and their squared norm is \(m\). Use them as
the coordinates of \(q\). For \(i,j>1\) distinct, the numerator is
\((-1+i+j+k)q\), with the letters \(i,j,k\) here denoting the
quaternion units. The first factor has norm four, hence is invertible
modulo every odd prime. No odd prime can divide all four coordinates
of the product. The four coordinates are odd, so their gcd is one.
This proves the assertion about the least denominator. The same
primitive four-square argument appears in the [earlier research
review](../docs/RESEARCH_REVIEW.md).

There is also a limit for several orthogonal lines twisted in one
step. Suppose \(V\in L^{m\times t}\), \(V^*V=dI_t\) with \(d\) odd,
and use
\(U=I+V((h-1)I_t)V^*/d\) in place of the matrix above.
Let \(E\in\mathbb F_2^{m\times t}\) be the parity of the coordinate
sum of each entry of \(V\). Coordinate-sum parity is multiplicative,
so \(E^{\mathsf T}E=I_t\). The same calculation with \(2(h-1)\)
shows that the four coordinates in position \((i,j)\) of \(2dT\)
are all congruent to \((EE^{\mathsf T})_{ij}\). Thus the required
oddness forces \(EE^{\mathsf T}=J_m\). But \(EE^{\mathsf T}\) has rank
\(t\) since \(E^{\mathsf T}E=I_t\), and \(J_m\) has rank one. Hence
\(t=1\). All \(v_i\) must then have odd norm and \(d=\sum_i|v_i|^2\ge m\).
This calculation covers a single simultaneous operation; it imposes no
such rank bound on a product of different operations.

## A one-sided denominator bound

There is a stronger obstruction to reaching actual signs by row
operations. If \(m\) has a prime factor other than \(p\), **no row of
\(WY\) can consist entirely of signs**, for any orthogonal
\(W\in M_{4m}(\mathbb Z[1/p])\), regardless of its denominator.
This follows from the four-column blocks of the initial frame.
Set \(Q=I_m\otimes\rho(q)\). Since \(Y=2\rho(U)Q\) and
\(QQ^{\mathsf T}=mI\), all entries of
\[
                    (WY)Q^{\mathsf T}/m=2W\rho(U)
\]
belong to \(\mathbb Z[1/p]\). If a row of \(WY\) had four sign entries
on even one of the prescribed blocks, call those entries \(\varepsilon\).
Then the four entries of \(\varepsilon\rho(q)^{\mathsf T}/m\) would
belong to this ring. But their squared norm is \(4/m\), which is outside
the ring. In particular the obstruction holds for a single four-entry
block, and persists under every sequence of row operations over this
ring. Mixing columns can change those blocks.

This identifies exactly which extra primes a left transformation must
allow if an ordinary Hadamard matrix exists at \(4m\). Let \(P\) be a
set of odd primes containing \(p\). A rational orthogonal matrix over
\(\mathbb Z[1/\ell:\ell\in P]\) can take \(Y\) to an ordinary Hadamard
matrix **if and only if** an ordinary matrix of this order exists and
\(P\) contains every prime divisor of \(m\). Necessity follows from
the four-entry norm calculation with the enlarged ring. More precisely,
if \(\ell\ne p\) divides \(m\) to exponent \(a\), a successful \(W\)
needs denominator exponent at least \(\lceil a/2\rceil\) at \(\ell\):
its denominator must cover the squared norm \(4/m\) on each block.

For the converse take an ordinary Hadamard matrix \(H\). Reduce each
entry of \(Y\) and \(H\) modulo four to a sign; this is defined since
\(p\) is odd. Within each matrix, the reduced rows have a common parity
of their numbers of minus signs: a dot product zero modulo four says
that their Hamming distance is even. If necessary negate one whole
column of \(H\) so that the parities also agree between the two
matrices. Then every entry of \(HY^{\mathsf T}\) belongs to
\(4\mathbb Z[1/p]\). Taking \(W=HY^{\mathsf T}/(4m)\) now gives
\(WW^{\mathsf T}=I\) and \(WY=H\), with no denominator primes outside
\(\{p\}\cup\{\ell:\ell\mid m\}\). This implication uses the supplied
ordinary matrix and does not construct one.

At order 20 the choice \(m=5,d=9\) and a symmetric Paley target give
a row transformation of least denominator \(45=3^2\cdot5\). The
[integer replay](../tests/test_odd_denominator_frames.py) checks the
full transformation. The factor five is forced by the four-entry
norm argument.

Take \(n=4m\), with \(m\ge3\) odd, and an odd prime \(p\nmid m\). Let
\(d=p^e\) be the least power of \(p\) at least \(m\), and use the frame
above with \(v_i=1\) for \(i>1\). Let \(W\) be any real orthogonal
matrix with entries in \(\mathbb Z[1/p]\). Then
\[
 p^{e-1}W\text{ integral}\quad\Longrightarrow\quad
 p^{e-1}WY\text{ is not integral}.
\]
The transformation may mix all \(n\) rows. For instance, at order 2396
and \(p=3\), the frame has denominator \(729\). An orthogonal change
of rows with denominator dividing 243 cannot even bring that down to
243. The assertion concerns this starting frame.

For the proof let \(V\) be the real \(n\)-by-four block column with
blocks \(\rho(v_i)\), and set
\(S=\rho(2(h-1))\). The integral numerator factors as
\[
                   B=dY=2dQ+VSV^{\mathsf T}Q .
\]
If both smaller denominator bounds held, \(WB\) and \(2dWQ\) would
have entries divisible by \(p\). Look at the four columns of their
difference in any block \(j>1\). They form \(WVS\rho(q)\).
The integer matrices \(S\) and \(\rho(q)\) are invertible over
\(\mathbb Z_p\) since their quaternion norms are \(4\) and \(m\).
It follows that \(WV\) has entries in \(p\mathbb Z_p\).

Set \(g=V\mathbf 1_4\). Its entries are odd because each row of
\(\rho(v_i)\) is a signed permutation of that quaternion's
coefficients. Also \(V^{\mathsf T}V=dI_4\), so \(\|g\|^2=4d\).
Now \(Wg/p\) is integral at \(p\) and has no other possible
denominator. All its entries are odd: modulo two the row sum of \(W\)
equals its row's squared norm, namely one. Thus \(\|Wg/p\|^2\ge4m\).
But orthogonality gives \(\|Wg/p\|^2=4d/p^2<4m\), a contradiction.

Consequently, if orthogonal \(L_0,R_0\) over \(\mathbb Z[1/p]\)
give an integral matrix \(H=L_0YR_0\), at least one transformation
needs a denominator divisible by \(p^e\). Otherwise
\(L_0Y=HR_0^{\mathsf T}\) and \(L_0\) would both satisfy the smaller
bound. This still allows a sequence whose cumulative transformation
has the full denominator.

## What a descent would have to prove

Even for \(p=3\), one cannot infer a smaller denominator by reducing the
numerator modulo three. For \(m=5,d=9\), take \(q=v_1=2+i\). At
distinct \(i,j>1\) the quaternion \(2dT_{ij}=(-1+i+j+k)(2+i)\)
has coordinates \((-3,1,3,1)\). This matrix needs its full denominator
nine. Replacing it by a different matrix with odd integer entries and
the same Gram scale would give an ordinary Hadamard matrix.

Equivalently, for fixed \(n,p\), let \(e\) be the least nonnegative
integer for which an odd integral \(B\) satisfies
\(B^{\mathsf T}B=n p^{2e}I\). The construction bounds \(e\) above by
\(\lceil\log_p m\rceil\). A descent must find a new odd frame at
exponent \(e-1\) when \(e>0\). Merely producing frames separately
for many different choices of \(p\) gives no such step.
[Exact finite checks](../tests/test_odd_denominator_frames.py)

## What changes when both rows and columns can move?

At order 20 one can reach the Paley matrix from the original frame
using only powers of three in the two changes of basis. The right
matrix in the [exact replay](../tests/test_odd_denominator_frames.py)
has least denominator \(3^8\), and the left one has least denominator
\(3^{10}\). The product is checked entry by entry. Thus the factor
five required of a row change disappears when columns can move.

There is also a uniform result. Let \(m>1\) be odd, \(n=4m\),
\(D=\mathbb Z[1/p]\), and \(F=2\rho(U)\) from the first construction.
Thus \(FF^{\mathsf T}=4I\) and all its entries reduce to one modulo
two. For each of \(m\) four-dimensional blocks, choose a positive
integer \(c\) and integer quaternions \(a,b\) such that
\[
                        c^2N(a)N(b)=m .
\]
The block \(x\mapsto caxb\) is integral and multiplies squared norms
by \(m\). Write \(C\) for the block diagonal matrix. Every column of
\(C\) has odd sum because it has odd squared norm. Thus \(Y=FC\)
has odd entries in \(D\) and \(YY^{\mathsf T}=nI\).

**Theorem.** Every \(X\) over \(D\) with \(XX^{\mathsf T}=nI\) and
all entries congruent to one modulo two can be written
\[
                         X=L(FC)R,\qquad L,R\in O_n(D)
\]
for one of these finitely many choices of \(C\). In particular, every
ordinary Hadamard matrix at this order, if one exists, occurs. When
\(m\) is prime, the original repeated left-multiplication block
already suffices. For squarefree composite \(m\), it suffices to choose
the side of quaternion multiplication separately at each prime. For
prime powers dividing \(m\) repeatedly, the scalar \(c\) and both
quaternions allow additional elementary divisors.

**The local row lattices.** At an odd prime \(\ell\mid m\),
\(\ell\ne p\), put \(\Lambda=\mathbb Z_\ell^n\) and
\(\mathcal M(T)=T^{\mathsf T}\Lambda\). These are the integral linear
combinations of the rows, written as columns. Put \(A=v_\ell(m)\).
The dot product on \(\Lambda\) splits as \(2m\) hyperbolic planes.
Indeed the integral quaternions at an odd prime identify with
\(M_2(\mathbb Z_\ell)\) with norm the determinant. One can send
\(i\) to \(\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\)
and \(j\) to \(\left(\begin{smallmatrix}s&t\\t&-s\end{smallmatrix}\right)\),
where \(s^2+t^2=-1\). Such a pair exists over the residue field by
intersecting two translates of the set of squares and lifts by Hensel's
lemma. These matrices and their products give an integral basis, and
the determinant \(xw-yz\) has two hyperbolic planes.

For an integral similitude \(T\) of scale \(n\), there is a hyperbolic
basis of the ambient lattice in which \(\mathcal M(T)\) has generators
\[
       \ell^{e_i}u_i,\quad\ell^{A-e_i}v_i,\qquad
       0\le e_i\le A/2,\quad 1\le i\le 2m .
\]
To see this apply \(T^{\mathsf T}\) to the domain and divide out the
largest common power \(\ell^d\) of its entries. Denote the resulting
map by \(B\), of scale \(s=n/\ell^{2d}\). At least one vector \(x\)
of a hyperbolic basis has primitive image \(u=Bx\). Choose isotropic
\(v\) with \(\langle u,v\rangle=1\). A pairing-one vector can be
made isotropic by subtracting half its squared norm times \(u\).
Now \(y=B^{\mathsf T}v\) is isotropic, \(\langle x,y\rangle=1\),
and \(By=sv\). Removing the two hyperbolic planes spanned by
\(x,y\) and by \(u,v\) leaves split unimodular complements and a map
between them of the same scale. For the split assertion reduce
modulo \(\ell\), where removing a hyperbolic plane leaves a split
space, and lift a hyperbolic basis. Restoring the removed common
factor and repeating gives the indicated exponents. Their multiset
is intrinsic by Smith normal form.

**Building the blocks.** Pair the lower exponents \(e_i\) in any order.
For a pair \(e\le f\le A/2\), prescribe in its block
\[
   v_\ell(c)=e,\qquad
   \{v_\ell N(a),v_\ell N(b)\}=\{f-e,\ A-e-f\}.
\]
At \(p\mid m\) one may assign the entire exponent to \(N(a)\).
Multiply the prime powers to obtain positive integers \(c,N(a),N(b)\)
and take primitive integer quaternions of those norms by the
four-square argument above (use 1 for norm one). At \(\ell\) each
primitive quaternion of norm valuation \(t\) has elementary divisors
\(1,\ell^t\) as a two-by-two matrix. In these coordinates
\(\mathcal M(C)\) on a block is \(c\,\bar a M_2(\mathbb Z_\ell)\bar b\).
It is the tensor product of a column lattice and a row lattice,
scaled by \(c\). Its four elementary exponents are
\(e,f,A-f,A-e\). Since \(F\) is invertible over \(\mathbb Z_\ell\),
\(\mathcal M(FC)=\mathcal M(C)\). The hyperbolic basis calculation
gives an integral orthogonal isometry from \(\mathcal M(X)\) to this
lattice.

We may require this local isometry to have determinant \(+1\). Swapping
the two norm valuations in one block sends its lattice to the image
under quaternion conjugation, up to an isometry of determinant \(+1\).
Indeed conjugation interchanges the two lattice factors and has
determinant \(-1\) in dimension four. For fixed valuations, all
choices of the two primitive quaternions give properly isometric
lattices. On each two-dimensional factor \(\mathrm{SL}_2(\mathbb
Z_\ell)\) is transitive on the lattices with elementary divisors
\(1,\ell^t\), by Smith reduction: the stabilizer of the diagonal
lattice has matrices of every unit determinant. Acting on the left
and right by these two determinant-one groups preserves the quaternion
norm and has determinant \(+1\) on the block. Thus a swap supplies
the other orientation whenever necessary. If the valuations coincide,
the same argument gives an improper isometry stabilizing the block.
These choices are independent at the different primes, since changing
global quaternion representatives with unchanged local valuations
preserves the proper local lattice type.

For squarefree \(m\) every pair has \(e=f=0\). One can assign the
norm-prime factor on the same side in every block at each prime:
interchanging all \(m\) sides changes orientation as \(m\) is odd.
If there is only one odd prime to match, the sign of the determinant
of a global column permutation can be chosen for that prime. More
explicitly, a transposition of two columns of \(X\) reverses its local
orientation and preserves its row sign parities modulo four. This
gives the assertion for the unmodified frame at prime \(m\), including
any choice of quaternion of that prime norm.

**One rational change of columns.** The rows of \(X\), reduced modulo
four to signs, all have the same parity of minus signs. This follows
from pairwise orthogonality, and holds separately for \(Y\). If these
parities differ, compose a single sign change and a transposition of
columns of \(X\). This toggles the parity and has determinant \(+1\),
so all the local proper isometries above still exist. Keep this adjusted
\(X\) until the end of the proof.

We can choose the local isometries in the image of the spin group.
At odd \(\ell\) the spinor norm of an integral isometry is a unit
modulo squares. Indeed integral isometries of a unimodular lattice
are products of reflections in unit-norm vectors. Compare a unit
vector of an orthogonal basis with its image: their sum or difference
has unit norm, and one then continues on the complement. The stabilizer
of our row lattice contains \(u_i\mapsto t u_i,\ v_i\mapsto t^{-1}v_i\)
for each unit \(t\). This proper isometry has spinor norm \(t\)
modulo squares, by writing it as the product of the reflections in
\(u_i+v_i\) and \(u_i+t v_i\). Composing with such an isometry gives
trivial spinor norm, the criterion for a lift to the spin group.

Apply strong approximation to \(\mathrm{Spin}_n\) of the sum of
squares away from \(\{p,\infty\}\). Here \(n=4m\ge12\), so the group
is absolutely almost simple and simply connected. The quadratic
space is split over \(\mathbb Q_p\) by the same determinant model as
above, hence the spin group is noncompact there. Choose a rational
spin element close to each specified lift at \(\ell\mid m,\ell\ne p\),
close to the identity at two, and integral at the other primes outside
\(\{p,\infty\}\). The image \(R\) is in \(SO_n(D)\). It can be chosen
to satisfy \(R\mathcal M(X)=\mathcal M(Y)\) at all the specified odd
primes, since lattice stabilizers are open, and \(R\equiv I\bmod4\).
[Platonov's strong approximation theorem](https://www.mathnet.ru/eng/im2220)

Set \(L=XR^{\mathsf T}Y^{\mathsf T}/n\). It is orthogonal. At each
specified odd prime its transpose carries \(\Lambda\) into itself
because \(YR\mathcal M(X)/n=Y\mathcal M(Y)/n=\Lambda\). At two,
\(XY^{\mathsf T}\equiv0\bmod4\) by the common row sign parity, and
\(4\) is the full power of two in \(n\). At all other primes except
\(p\), the divisor \(n\) is a unit. Hence \(L\in O_n(D)\) and
\(LYR=X\). Undo the signed column permutation by incorporating its
inverse into the right change of basis. This proves the theorem.

The starting frames can be listed before seeing \(X\). At each
\(\ell^A\parallel m\), \(\ell\ne p\), list the multisets of \(2m\)
lower exponents in \(\{0,\ldots,\lfloor A/2\rfloor\}\). Sort each
list, pair consecutive entries, and allow a swap of the two norm
valuations in the first block to cover either orientation. One
primitive quaternion per prescribed norm suffices. Thus at most
\[
    \prod_{\substack{\ell^A\parallel m\\\ell\ne p}}
    2\binom{2m+\lfloor A/2\rfloor}{\lfloor A/2\rfloor}
\]
starting frames cover every possible integral solution. For squarefree
\(m\) this is at most \(2^{\omega(m)}\), where \(\omega(m)\) counts
its distinct prime divisors. The rational changes within each orbit
remain unrestricted. The proof gives no step that forces a given orbit
to contain a sign matrix.

### Using one fixed block for each prime

There is a second way to cover every possible solution when \(m\)
contains repeated prime factors. For each \(\ell\mid m\), fix a single
quaternion of norm \(\ell\), and let \(K_\ell\) be its left
multiplication repeated on the \(m\) blocks. Fix any ordering of the
prime factors of \(m\) with multiplicity. Every \(X\) in the theorem
is a product starting with an orthogonal change of \(F\), using each
of the prescribed \(K_\ell\) once in that ordering and allowing an
independent change in \(O_n(D)\) between consecutive factors and at
the ends. Here no block type depends on \(X\).

To prove this, remove the factors in reverse order. Suppose the
current matrix \(B\) has Gram \(4sI\), with \(\ell\mid s\). For
\(\ell\ne p\), the rows of \(B\bmod\ell\) span a totally isotropic
space. Extend it to a maximal one by completing hyperbolic pairs.
The row space of \(K_\ell\bmod\ell\) is also maximal, by its two
unit elementary divisors per block. An isometry of the residue
space carries the former maximal space to the latter: choose
hyperbolic bases adapted to them. It lifts to an integral local
isometry by lifting a reflection factorization in vectors of nonzero
norm. If the determinant is negative, first apply a global coordinate
transposition. The stabilizer of the target plane has all unit
spinor norms: use a hyperbolic basis adapted to the integral row
lattice of \(K_\ell\) as above. Strong approximation at this single
prime then gives a \(P\in O_n(D)\) such that the rows of
\(BP\bmod\ell\) belong to the row space of \(K_\ell\bmod\ell\).
Consequently \(B'=BPK_\ell^{\mathsf T}/\ell\) belongs to \(M_n(D)\).
For \(\ell=p\) take \(P=I\). Each step keeps every numerator odd,
since the columns of \(P\) and of \(K_\ell^{\mathsf T}\) have odd
sum. The new Gram is \(4(s/\ell)I\), and \(B=B'K_\ell P^{\mathsf T}\).
At the end \(B'\) and \(F\) have Gram \(4I\). After a column sign
change if needed, \(B'F^{\mathsf T}/4\in O_n(D)\) by the row parity
calculation. Reversing the steps gives the asserted product.
