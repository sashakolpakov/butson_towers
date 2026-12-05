# Completing rows of quaternion-type Hadamard matrices

Let \(S=\{(\pm1\pm i\pm j\pm k)/2\}\), with the four signs chosen
independently. If an \(r\)-by-\(m\) matrix \(B\) over \(S\) satisfies
\(BB^*=mI_r\), replace each entry \(s\) by twice the real matrix of
left multiplication by \(s\). The resulting \(4r\) sign rows have
Gram \(4mI_{4r}\). We prove that **at \(r=m-1\), one can always fill
the last quaternion row over \(S\)**. This preserves the four-by-four
block form and all the given entries. At odd width with **two rows
missing**, both can be filled exactly if and only if the column
minus-count parities are not all equal. Here one counts minus signs
among the four coefficients of every entry in the column. Any full
choice of admissible residue colors then lifts, completing eight
real rows in the prescribed quaternion form.

The four-coordinate blocks in the [integer frame](integral_frames_every_line.md)
also come from quaternion multiplication. Its exceptional blocks still
have to be made into sign blocks before their rows satisfy the hypothesis
here. No circulant assumption enters the completion. For the circulant
version and its relation to Williamson sequences, see
[Bennett, Bright, Colinot and Nayak](https://arxiv.org/abs/2601.22337).
For completion of ordinary real partial Hadamard matrices with at most
seven missing rows, see [Verheiden](https://thesis.caltech.edu/2899/).
The last row below retains the quaternion alphabet and block structure.

## The last row

The Hurwitz order \(\mathcal O\) consists of quaternions whose four
coordinates are all integers or all strict half-integers. Its 24
units comprise \(S\) and \(Q_8=\{\pm1,\pm i,\pm j,\pm k\}\).
Reduction modulo \(\mathfrak p=(1+i)\mathcal O\) sends the units to
\(\mathbb F_4^\times=\{1,\omega,\omega^2\}\). The eight elements of
\(Q_8\) reduce to 1. The two fibers over \(\omega,\omega^2\) partition
\(S\), and conjugation induces squaring. Indeed conjugation by \(1+i\)
preserves \(\mathcal O\), so \(\mathfrak p\) is two-sided. Its index is
\(N(1+i)^2=4\) and it contains 2. The element \(h=(1+i+j+k)/2\)
satisfies \(h^2-h+1=0\), so its image generates \(\mathbb F_4\) and
its conjugate reduces to \(\omega^2\) when \(h\) reduces to \(\omega\).
The image of the group \(Q_8\) has order dividing both 8 and 3.
[Voight, *Quaternion Algebras*, Chapter 11](https://jvoight.github.io/quat-book.pdf#page=181)

Suppose \(B\) has \(m-1\) rows. The quaternion Hermitian matrix
\[
 K=mI_m-B^*B
\]
is \(m\) times a rank-one orthogonal projection and has diagonal 1.
In particular \(K_{ij}=K_{i1}K_{1j}\) and \(N(K_{ij})=1\).
Its entries belong to \(\mathcal O\), hence they are units. Set
\(v_j=K_{1j}\). The row \(v\) satisfies \(v^*v=K\). All rows with
this Gram have the form \(uv\) for a unit quaternion \(u\). An \(S\)-row
requires \(u\in\mathcal O^\times\) since \(v_1=1\).

Write the reduction of \(B\) as \(\omega J+X\), where \(J\) is the
all-one matrix and \(X\) is binary. Put \(a_j=\sum_i X_{ij}\bmod2\).
In the basis \(1,\omega\), the coefficient of \(\omega\) in the
reduction of \(K_{jl}\) is \(a_j+a_l\). This follows by expanding
\((\omega^2+X_{ij})(\omega+X_{il})\). When \(a_j=a_l\), the unit
\(K_{jl}=\bar v_jv_l\) therefore reduces to 1. All \(v_j\) with
the same parity \(a_j\) have the same residue. At most two residues
occur. Multiplication on the left by a Hurwitz unit can send these
residues into \(\{\omega,\omega^2\}\), giving the desired \(S\)-row.

There are exactly eight labeled choices for the last row if both
residues occur, and sixteen if just one occurs. When \(m>1\) is odd,
every row of a full array uses both residues. Otherwise its inner
product with a second row reduces to a sum of an odd number of terms
in a fixed pair of distinct elements of \(\mathbb F_4^\times\).
The two elements are independent over \(\mathbb F_2\), so this sum
cannot vanish. Thus at odd \(m>1\) all choices of the last row differ
by left multiplication by \(Q_8\).

## When several rows are missing

With \(d\ge2\) rows missing, \(K/m\) projects onto the orthogonal
complement of the given rows, now of quaternion dimension \(d\).
Choose \(d\) independent columns of \(K\), with index set \(D\).
The principal submatrix \(K_{DD}\) is invertible. Every row \(w\)
in the complement is determined by its values at \(D\):
\[
                    w=w_D K_{DD}^{-1}K_{D,:}.
\]
Indeed the rows \(K_{D,:}\) span the complement and their restriction
to \(D\) is invertible. Enumerate \(w_D\in S^d\), compute \(w\) from
this formula, and retain it if all entries belong to \(S\). Its squared
norm is then \(m\). Common left multiplication by \(Q_8\) preserves
the test and acts freely, leaving \(16^d/8\) trials. Each successful
row can be appended before repeating the test with \(d-1\) rows
missing. For \(d=2\), the first successful trial completes both rows
by the last-row result. All operations use rational quaternion
coordinates.

## Completing the residue matrix at odd width

Suppose \(m\) is odd and \(1\le r<m\). For a given prefix the residue
condition is \(AA^*=I_r\) with \(A=\omega J+X\). In the off-diagonal
entries the coefficient of \(\omega\) gives equality of the binary row
parities of \(X\). Call their common value \(p\), including when
\(r=1\). The remaining equation is
\[
                    XX^{\mathsf T}=I_r+(1+p)J_r.
\]
Consequently \(y_i=x_i+(1+p)\mathbf1\), where \(x_i\) is row \(i\)
of \(X\), are binary orthonormal vectors. Conversely binary orthonormal
vectors give rows of the required residue matrix by reversing this
formula at the same \(p\).

**A full two-residue completion exists if and only if \(\mathbf1\)
lies outside the span of the \(y_i\).** The orthogonal complement
of their span is nonsingular. It contains a vector of odd weight
precisely when \(\mathbf1\) is outside the span, since
\(z\cdot z=z\cdot\mathbf1\). Every nonsingular symmetric form over
\(\mathbb F_2\) that has an odd vector admits an orthonormal basis.
To see this, split off lines of norm one until the remainder is
alternating, then split that remainder into hyperbolic planes.
An orthogonal unit \(e\) and a hyperbolic pair \(f,g\) can be
replaced by the three orthonormal vectors \(e+f,e+g,e+f+g\).
This absorbs all the planes. If \(\mathbf1\) did belong to the
span of the \(y_i\), its coefficients would all be one.
Its squared norm then forces \(r\equiv m\bmod2\). In particular,
every prefix of odd codimension extends at the residue level.

## Two missing rows at odd width

Let \(m\ge3\) be odd and put \(r=m-2\). The orthogonal projection of
\(\mathbf1\) onto the binary span above is \(\sum_i y_i\), since
every \(y_i\) has odd weight. Hence \(\mathbf1\) belongs to the span
precisely when every column of \(X\) has sum \(p\) modulo two. If
the column parities are constant, their common value must be \(p\)
by counting all entries, since \(r,m\) are odd. The bit \(X_{ij}\)
is itself the parity of the number of minus signs among the four
coordinates of \(B_{ij}\). Indeed changing one sign changes the
residue by 1. This gives the stated column test.

Suppose that test passes and denote the last two rows of a full
residue completion by \(R\). We lift these very rows to \(S\).
Put \(K=mI-B^*B\), of rank two with diagonal 2. Its reduction
is \(R^*R\), since the completed residue square has both Grams \(I_m\).
The columns \(v_j=K_{:,j}/\sqrt m\) have Gram \(K\). Their right
Hurwitz span \(L\) is free of rank two. Indeed scaling by \(\sqrt m\)
gives a submodule of \(\mathcal O^m\), and \(\mathcal O\) is Euclidean
on both sides. Inner products in \(L\) belong to \(\mathcal O\).
For a basis with Gram entries \(a,g,\bar g,b\), put
\(\Delta=ab-N(g)\), a positive integer. Orthogonal projection gives
squared lengths \(a,\Delta/a\). The real covolume of \(L\) is
\(\operatorname{covol}(\mathcal O)^2\Delta^2\), since each quaternion
coordinate has real dimension four.

Choose two columns of \(R\) forming an invertible matrix \(R_D\).
The corresponding \(v_i,v_j\) generate a sublattice of determinant
\(\Delta_0=4-N(K_{ij})\). The pivot Gram modulo \(\mathfrak p\) has
zero diagonal and is invertible, so \(N(K_{ij})\) is odd.
Positive definiteness gives \(\Delta_0=1\) or \(3\). The index is
\((\Delta_0/\Delta)^2\), an integer. Thus \(\Delta_0/\Delta\), a
positive rational number, is an integer.

If \(\Delta=1\), take a shortest nonzero vector of squared norm \(a\).
It extends to an \(\mathcal O\)-basis. Indeed its two coefficients
cannot have a nonunit common right divisor by shortestness, and
Euclidean row operations take a primitive column to the first
coordinate vector. Subtract a right multiple of this shortest
vector from the second basis vector to reduce its parallel component.
The Hurwitz covering radius has square at most \(1/2\). If
\(t_i\in[0,1/2]\) are the distances of four coordinates to the
nearest integers, the squared distances to the nearest integer and
half-integer points are \(\sum t_i^2\) and \(\sum(1/2-t_i)^2\), whose
average is at most \(1/2\). The reduced second vector therefore has
squared norm at most \(1/a+a/2\). Shortestness yields \(a^2\le2\),
so \(a=1\). One can now subtract its exact integral projection from
the second vector to obtain an orthogonal second unit vector.
Thus \(L\) is isometric to \(\mathcal O^2\).

If \(\Delta=3\), the pivots already form a basis and their inner
product is a unit. A right unit multiple makes the inner product 1.
The vectors \((1,1)^{\mathsf T}\) and \((h,\bar h)^{\mathsf T}\),
with \(h=(1+i+j+k)/2\), have that same Gram, embedding \(L\)
isometrically in \(\mathcal O^2\).

In both cases put the images of the \(v_j\) in the columns of \(Z\),
so \(Z^*Z=K\). Over \(\mathbb F_4\) equality of the two pivot Grams
gives \(Z_D=U R_D\) for a unitary \(U\). Taking inner products
with the pivots gives \(Z=UR\) over the field. A unit vector in two
dimensions over \(\mathbb F_4\) has exactly one nonzero coordinate,
since each nonzero coordinate has norm one. Thus \(U^{-1}\) lifts
to a permutation matrix with Hurwitz unit factors. Apply the lift
to \(Z\) on the left. Both coordinates in every column now have
their prescribed nonzero residue. Their positive integral squared
norms sum to two, so they are units, and their colors put them
in \(S\). Appending these two rows gives column Gram \(mI_m\),
hence also row Gram \(mI_m\).

The [implementation](../code/quaternion_prefix_completion.py) first
checks the column parities. When both occur, the two-pivot interpolation
above recovers the missing rows using at most 32 choices, independent of
\(m\). All calculations use integers in doubled coordinates.

## Choosing the quaternion entries up to their signs

At odd \(m\), any full two-residue completion lifts to a square over
\(S\) with both Grams equal to \(mI_m\) modulo \(2\mathcal O\), keeping
all prescribed rows. This fixes a quaternion unit up to one ordinary
sign at every position.

Put \(R=\mathcal O/2\mathcal O\) and \(I=\mathfrak p/2\mathcal O\).
Here \(I^2=0\), since \((1+i)^2=2i\) and \(\mathfrak p\) is two-sided.
Each of the twelve elements of \(R\) with nonzero residue in
\(\mathbb F_4\) comes from two opposite Hurwitz units. Indeed
\(2\mathcal O\) consists of the integer vectors whose coordinates
have the same parity. Two distinct coordinate units agree modulo
\(2\mathcal O\) just when they are opposite. Two distinct half-units
also agree just when they are opposite, since their coordinate
differences belong to \(\{0,1,-1\}\). This gives twelve classes of units.

Take any lift \(T\) of the two-residue array to \(S\), retaining the
actual prefix. In \(R\), the Hermitian error \(E=TT^*-I_m\) has entries
in \(I\). Its diagonal is zero by the norms, and its leading
\(r\)-by-\(r\) block vanishes. Let \(C\) be its strictly lower-triangular
part. Its first \(r\) rows are zero, and \(C+C^*=E\). As \(I^2=0\)
and \(R\) has characteristic two,
\[
                 ((1+C)T)((1+C)T)^*=I_m+E+C+C^*=I_m .
\]
This also gives the opposite Gram since a surjection of a finite free
module to itself is bijective. All entries keep their original nontrivial
residues. Lift them back to \(S\). Any choice of central signs on the
free entries preserves both congruences.

If central signs make the first \(m-1\) rows exact, the two choices
for the last row are opposite. In fact, write \(w\) for its prescribed
orientation modulo \(2\mathcal O\). The opposite Gram gives \(K=w^*w\)
in \(R\). Hence \(v_j=K_{1j}\equiv\bar w_1w_j\) in the last-row
proof. Choose either unit lift \(u\) of \(w_1\). Every \(uv_j\) is
a unit reducing to \(w_j\), so it is one of the two allowed signs.

The next modulus has an exact linear test. Let
\(a_{ij}=T_{ij}\bmod\mathfrak p\) for a lift with both Grams correct
modulo \(2\mathcal O\). Put \(e_{ik}=(TT^*)_{ik}/2\bmod\mathfrak p\)
for \(i<k\). Replacing \(T_{ij}\) by \((-1)^{s_{ij}}T_{ij}\) gives
row Gram \(mI_m\) modulo \(2\mathfrak p\) exactly when
\[
     \sum_j a_{ij}\bar a_{kj}(s_{ij}+s_{kj})=e_{ik}
                        \quad\text{in }\mathbb F_4\quad(i<k).
\]
A summand with one sign changed loses twice its value. The diagonals
are exact, and the opposite triangle follows by conjugation. Set the
bits \(s_{ij}\) to zero on the prescribed rows. Each equation gives
two binary linear equations. Existence of a solution at this modulus
depends on the orientations.

## An exact starting prefix at every sufficiently large width

For every fixed \(\epsilon>0\) and sufficiently large \(m\), one can give
\[
                  r\ \ge\ m/2-O_\epsilon(m^{7/12+\epsilon})
\]
mutually orthogonal \(S\)-rows of width \(m\), together with a full
residue array satisfying the required Gram. For odd \(m\), let \(Q\)
be a power of two such that every multiple of \(Q\) through \(m\)
is an ordinary Hadamard order. The
[short-interval theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex) permits
\(4\le Q=(\log m)^{o(1)}\). We may assume \(0<\epsilon<1/4\).
Set \(h=m^{7/12+\epsilon}\). There is a prime \(q\equiv 2m-1\bmod 2Q\)
between \(m-2h\) and \(m-h\). Indeed this is a reduced residue class
and \(2Q\le\log m\) eventually. In the short-interval theorem of
Thorner and Zaman take \(x=m-h\) and interval length \(h\).
We have \(h\ge x^{7/12+\epsilon/2}\log x\) eventually. Their
unconditional estimate for moduli bounded by a power of \(\log x\)
gives a positive prime count. [Thorner and Zaman, Theorem 1.1, Remark 1.2 and the discussion after (1.6)](https://arxiv.org/pdf/2108.10878)

Set \(a=(q+1)/2\) and \(b=m-a\). Since \(q\equiv1\bmod4\), Turyn's
Williamson construction supplies a full quaternion array over \(S\)
at width \(a\). Also \(Q\mid b\) and \(b\ge a\). Append to the \(a\)
rows any \(a\) rows of an ordinary Hadamard matrix of order \(b\)
times a fixed \(s\in S\). The two banks contribute \(aI_a\) and
\(bI_a\) to the Gram. Under reduction the appended entries have
the same residue, since \(s\) and \(-s\) agree. The even width
\(b\) leaves the binary row parity \(p\) unchanged. Choose the
residue of \(s\) so that the normalized binary rows \(y_i\)
vanish on this whole bank. Their span excludes \(\mathbf1\), so the
residue completion follows. [Turyn, pp. 319–320](https://doi.org/10.1016/0097-3165%2872%2990095-7)

For \(m=2^j u\) with \(u\) odd, use the dyadic step through \(m\).
If \(2^j\ge Q\), an ordinary Hadamard matrix of order \(m\) times
one member of \(S\) gives a full array. Otherwise
\(u\ge m/Q=m^{1-o(1)}\). Tensor the prefix for \(u\), constructed
with exponent \(7/12+\epsilon/2\), with a real
Sylvester matrix of order \(2^j\). This multiplies its row count and
width by \(2^j\), keeps its entries in \(S\), and gives the stated
error since \(2^j u^{7/12+\epsilon/2}\le Qm^{7/12+\epsilon/2}
=O(m^{7/12+\epsilon})\). The same tensor product applied to
the completed residue array gives Gram \(mI_m\) over \(\mathbb F_4\).

At odd width the lift through \(2\mathcal O\) applies to the whole square.
At even width tensor the lifted square at \(u\) with the same Sylvester
matrix to preserve both congruences.

## Why the real second bank stops at this modulus

For the odd-width prefix above with \(a>1\), **no** choice of the
remaining rows in \(S\) gives the full Gram even modulo
\(2\mathfrak p\). This applies to any full odd quaternion donor in
the first bank. It identifies where the starting construction must
change to approach the two-row theorem.

Write the first bank as \(A\), with normalized binary residue matrix
\(U_a\), and the second bank as \(sH\), with \(H_{kj}=(-1)^{e_{kj}}\).
By construction \(\sigma=s\bmod\mathfrak p\) and
\(A_{ki}\equiv\sigma+(U_a)_{ki}\). Every column sum \(c_i=\sum_k A_{ki}\)
therefore reduces to \(\gamma=\sigma+1\). In any full residue
completion the normalized binary matrix must be block diagonal
with blocks \(U_a,V_b\): the prescribed rows span the whole left
binary coordinate subspace. Both blocks are orthogonal.
For a remaining row \((x,y)\), write \(v\) for its row of \(V_b\), so
\(y_j\equiv\sigma+v_j\). Since \(b\) is even and \(v\) has odd
weight, \(Y=\sum_j y_j\) reduces to 1.

Multiply the hypothesized cross equation
\(xA^*+yH^{\mathsf T}\bar s\equiv0\bmod 2\mathfrak p\) on the right
by \(A\). As \(A^*A=aI_a\), it gives
\[
 a x_i\equiv -Y\bar s c_i+2Z_i,\qquad
 Z_i=\sum_{k,j}e_{kj}y_j\bar s A_{ki}\pmod{2\mathfrak p}.
\]
Squared norms in this congruence agree modulo four. Indeed changing
a vector by \(2z\), \(z\in\mathfrak p\), changes its norm by a
multiple of four since the trace of an element of \(\mathfrak p\)
is even. For two native column indices \(i,l\), put \(d\) equal to
the binary sum of rows \(i,l\) of \(U_a^{\mathsf T}(e_{kj})\).
Comparison of the two norms, using \(N(x_i)=N(x_l)=1\), gives
\[
        d\cdot(\mathbf1+v)=\frac{N(c_i)-N(c_l)}2\pmod2 .
\]
In detail the common scalar in the leading norms is \(N(Y)\), which
is odd. The cross traces modulo two reduce to the field trace of
\(\bar\gamma\sum_j d_j y_j\), since \(s\bar s=1\) and \(Y\equiv1\).
Here \(\operatorname{Tr}_{\mathbb F_4/\mathbb F_2}(\bar\gamma y_j)
=1+v_j\), giving the displayed equation.

Thus \(d\cdot v\) has the same value for every row \(v\) of \(V_b\).
Orthogonality and \(V_b^{\mathsf T}\mathbf1=\mathbf1\) force \(d\) to
be constant. Every pair of rows of \(U_a^{\mathsf T}(e_{kj})\) now
differs by a constant. Multiplying by \(U_a\), which also fixes
\(\mathbf1\), shows \(e_{kj}=f_k+g_j\) for some binary \(f,g\).
Consequently \(H\) has real rank one, contradicting its \(a>1\)
orthogonal rows.

The [exact tests](../tests/test_quaternion_prefix_completion.py) check
the last-row count, the prescribed central signs, both lifted Grams and
the next binary equations using doubled integer quaternion coordinates.
