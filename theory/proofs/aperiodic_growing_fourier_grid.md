# Four sign words with an exact Fourier grid

Fix a power \(q=5^r\), \(r\ge1\), and a real number \(0<\epsilon<1\).
For every sufficiently large odd \(m\) there are four polynomials
\(F_i(X)=\sum_{k=0}^{m-1}f_{i,k}X^k\), all \(f_{i,k}\in\{-1,1\}\), satisfying
\[
 \sum_{i=0}^3 |F_i(w)|^2=4m\quad(w^q=1),\qquad
 (1-\epsilon)\sqrt m\le |F_i(u)|\le(1+\epsilon)\sqrt m\quad(|u|=1).
 \tag{1}
\]
No divisibility relation between \(q\) and \(m\) is required. In particular
there are powers \(q(m)\to\infty\) for which the same assertion holds with
\(\epsilon(m)\to0\) through all odd lengths. The proof gives no explicit
growth rate for \(q(m)\). The two grids of orders \(q\) and \(m\) intersect
in the roots of order dividing \(\gcd(q,m)\). For the four-circulant
Hadamard construction the required equality is at every \(m\)-th root.

The [last section](#all-odd-moduli) proves (1) for every fixed odd
\(q\). Consequently one can impose the equality simultaneously at
every root of odd order up to \(B(m)\), for a bound \(B(m)\to\infty\)
through all odd lengths. We first give the power-of-five argument,
which uses only unitary rotations on pairs of coordinates.

The analytic input for full-circle flatness is Theorem 1 of the October
2026 ultraflat real Littlewood polynomial preprint. We use the two-sided
version, with the degree convention that a word of length \(m\) has degree
\(m-1\). The authors' Lean record covers the earlier upper bound and
finite-exponent mean flatness.
[October theorem](https://github.com/openai/math/blob/main/preprints/Ultraflat-real-Littlewood-polynomials-October-5-2026/ultraflat-real-littlewood-polynomials.pdf)
· [Formalization record](https://github.com/openai/math/blob/main/lean/docs/076.md)

## The integer profile

Write \(A=\mathbb Q[X]/(X^q-1)\) and \(R=\mathbb Z[X]/(X^q-1)\), with
involution \(X^*=X^{-1}\). On matrices, star includes transpose. A sign
word of length \(m\) compresses to the \(q\) sums of its signs on the
residue classes. If class \(j\) has \(n_j\) positions, its sum must lie
between \(-n_j\) and \(n_j\) and have parity \(n_j\). Thus all four target
profiles must reduce modulo two to
\[
 T_m(X)=\sum_{k=0}^{m-1} X^k \pmod{(2,X^q-1)}.
\]
This polynomial depends only on \(m\bmod 2q\).

Take the real Walsh matrix \(W\) of size four with first column all ones,
so \(W^TW=4I\). We shall construct a unitary \(M\in M_4(A)\) and an
ordinary integer column \(z\) of squared length \(m\) for which
\[
 L=Mz\in R^4,\qquad \sum_i L_i=T_m\pmod2.
 \tag{2}
\]
Every row of \(S=WL\) then has the required parity, and
\(S^*S=4m\) in \(R\). At every \(q\)-th root, all four values \(S_i(w)\)
will approximate a prescribed common value \(\sqrt m\,\eta_w\).
Here \(\eta_1=1\), \(|\eta_w|=1\), and
\(\eta_{\bar w}=\overline{\eta_w}\).

## Fixing parity over finite fields

The ordinary parity of \(z\) will be \(v=(1,0,0,0)^T\) for
\(m\equiv1\pmod4\) and \(v=(1,1,1,0)^T\) for \(m\equiv3\pmod4\).
In each case its coordinate sum and its squared norm are one modulo two.
We use plane rotations, each acting on two chosen coordinates by
\[
 \begin{pmatrix}a&-\bar b\\ b&\bar a\end{pmatrix},
 \qquad a\bar a+b\bar b=1,
 \tag{3}
\]
and by the identity on the other two. On the trivial cyclotomic
component \(X=1\) all rotations are the identity.

For \(d=5^h\mid q, d>1\), the polynomial \(\Phi_d\) is irreducible
modulo two. Indeed two has order four modulo five and
\(v_5(2^4-1)=1\), so its order modulo \(5^h\) is \(4\cdot5^{h-1}\).
The residue field \(E\) at \(d\) is a quadratic extension of
\(k=\mathbb F_{2^{2\cdot5^{h-1}}}\), with inversion of \(X\) inducing
the nontrivial involution. Put \(N(a)=a\bar a\). Given the value \(t\)
of \(T_m\) in \(E\), there is a vector with norm one and coordinate
sum \(t\). For \(t\ne0\), take \((a,t+a,0,0)\) and solve
\[
  N(t)+\operatorname{Tr}_{E/k}(a\bar t)=1.
\]
The trace map is onto. For \(t=0\), use \((1,b,1+b,0)\) with
\(\operatorname{Tr}_{E/k}b=1\).

The plane rotations (3) act transitively on the vectors in \(E^4\)
of norm one. A pair of coordinates with nonzero total norm \(s\) can
be replaced by \((c,0)\) for any \(c\) of norm \(s\). Indeed the
column obtained by dividing the pair by \(c\) is the first column of a
matrix (3), and the inverse matrix makes the replacement. Thus any two
nonzero coordinates with distinct norms can be merged. If there are
several remaining nonzero coordinates and their norms agree, there
must be three, all of norm one, since their sum in \(k\) is one. Use the
empty coordinate and the inverse of a merge to split one of these norms
as \(\alpha+(1+\alpha)\), where \(\alpha\notin\{0,1\}\).
Such an \(\alpha\) exists since \(|k|\ge4\), and every nonzero element
of \(k\) is a norm. The list is now \(1,1,\alpha,1+\alpha\).
Merge \(1,\alpha\), then the remaining \(1\) with a \(1+\alpha\),
then the resulting \(\alpha,1+\alpha\). The final norm is one. A last
rotation can set its phase and move it to the first coordinate.
Applying these moves to the starting and ending vectors gives the
asserted transitivity.

For each \(d>1\) choose a sequence taking \(v\) to a vector with sum \(t\).
The rotations assigned to one \(d\) can be declared the identity at the
others. Concatenation gives a finite list of coordinate pairs and desired
local rotations at two. The trivial component already has the right sum.
Append a rotation on coordinates 0 and 1, the identity at two.
At every complex embedding prescribe identity matrices for the first
rotations and prescribe the final plane rotation to be
\(\operatorname{diag}(\eta_w,\bar\eta_w)\). Thus the desired product at
\(w\) takes the first coordinate vector \(e_0\) to \(\eta_w e_0\).

## Realizing the rotations with controlled denominators

Factor \(A=\prod_{d\mid q}\mathbb Q(\zeta_d)\).
In a nontrivial component put \(E_d=\mathbb Q(\zeta_d)\) and
\(K_d=\mathbb Q(\zeta_d+\zeta_d^{-1})\). The matrices (3) form the
norm-one group of the quaternion algebra \((E_d/K_d,-1)\).
Index the rotations in the order in which they act, \(R_1,\ldots,R_J\),
and assign distinct primes \(p_j\equiv1\pmod{4q}\), available by
Dirichlet's theorem. At every place above \(p_j\) the quaternion algebra
splits. Its norm-one group is simply connected, absolutely almost simple,
and noncompact there. Strong approximation away from the places over
\(p_j\) therefore permits simultaneous approximation at the archimedean
places and membership in the specified open sets at the remaining
finite places. We apply it separately in each nontrivial component.
[Strong approximation, Theorem 13.6.5](https://math.jhu.edu/~sakellar/automorphic-files/book.pdf#page=169)

At two the finite-field rotations lift to integral norm-one rotations.
At least one of \(a,b\) in (3) is a unit. An arbitrary lift has norm sum
one modulo two. To correct its \(2^k\) digit, multiply a unit coordinate
by \(1+2^k c\). Its norm changes modulo \(2^{k+1}\) by \(2^k\) times
its unit norm times the residue trace of \(c\), which can be prescribed.
The successive corrections converge. At five prescribe each matrix to
be the identity modulo \(q\) in every cyclotomic integer ring. To see
why this suffices for gluing, an element with components \(b_d\) has
coefficient at \(X^s\) equal to
\[
  \frac1q\sum_{d\mid q}
      \operatorname{Tr}_{E_d/\mathbb Q}(b_d\zeta_d^{-s}),\qquad E_1=\mathbb Q .
\]
When every \(b_d\) is divisible by \(q\) at five, this is integral at
five. At other primes away from \(p_j\) it suffices to impose ordinary
cyclotomic integrality. These conditions define the full integral
subgroup at almost all places. Choose the archimedean neighborhoods
small enough for the product to approximate the prescribed matrices to
any given tolerance. Keep the trivial component exactly the identity.

Choose the rational rotations in **reverse** order, \(R_J,\ldots,R_1\).
Once \(R_j\) is chosen its entries belong to \(R[1/p_j]\). Choose
\(a_j\ge0\) so \(p_j^{a_j}R_j\) is integral. In choosing every
earlier \(R_i\), \(i<j\), impose the additional open condition
\(R_i\equiv I\pmod {p_j^{a_j}}\) at every component above \(p_j\).
Since \(p_j\nmid q\), Fourier inversion preserves this congruence in
the group ring. Now set \(M=R_J\cdots R_1\).

Write \(I_j\) for the two coordinates of \(R_j\). It suffices for
integrality of \(Mz\) that \(p_j^{a_j}\mid z_i\) for \(i\in I_j\),
for every \(j\). Indeed, at \(p_j\) the vector
\(R_{j-1}\cdots R_1 z\) agrees with \(z\) modulo \(p_j^{a_j}\).
The only denominator in \(R_j\) occurs in the active two-by-two block,
so \(R_j\cdots R_1z\) is integral there. The later factors all preserve
integrality there. At any other prime integrality holds for every
factor. Reduction at two gives (2) for each \(z\equiv v\pmod2\).

## Finding an integer starting vector of a given norm

For each \(i\) put \(h_i=\prod_{j:i\in I_j}p_j^{a_j}\). Impose the
odd divisibilities \(h_i\mid z_i\) and require \(z_i\) even wherever
\(v_i=0\). This defines a fixed diagonal sublattice \(D\subset\mathbb Z^4\).
The remaining parities follow from \(\sum_i z_i^2=m\pmod4\). For \(m\equiv1\pmod4\) precisely one coordinate is odd, and for
\(m\equiv3\pmod4\) precisely three are odd. We claim that for every
fixed neighborhood of \(e_0\) in the unit three-sphere and all
sufficiently large \(m\) in the required odd congruence class, \(D\)
contains a vector \(z\) of squared length \(m\) pointing into that
neighborhood.

Here are the uniform local density bounds for the claim. We use
coordinates on \(D\), so its quadratic form is the sum of four squares
weighted by the squares of its diagonal spacings.

- At an odd prime \(p\) outside the index of \(D\), changing variables
  by units gives four ordinary squares. Modulo \(p\) this is a split
  four-dimensional quadratic form. Its number of nonzero-vector solutions
  is \(p^3-p\) for a nonzero target and \(p^3+(p-1)p-1\) for zero.
  For example, write the split form as a dot product of two pairs
  and count the second pair after fixing the first. All these solutions
  lift smoothly. Their density is at least \(1-p^{-2}\).
- At a prime \(p=p_j\) dividing the index, the two coordinates outside
  \(I_j\) are free since all the denominator primes are distinct.
  With \(i^2=-1\) in \(\mathbb Z_p\), set \(u+iv=1, u-iv=m\). Then \(u^2+v^2=m\) and the two entries cannot both vanish modulo \(p\).
  Setting the constrained pair to zero gives a smooth residue solution
  for the diagonal form, and hence local density at least \(p^{-3}\),
  uniformly in \(m\).
- At two, reserve one odd coordinate. Prescribe the other required odds
  to be odd and take the evens to be zero modulo four, changing one
  even to two modulo four if needed. Their squares then leave a value
  \(1\pmod8\) for the reserved square. This is possible since both
  parity patterns include an even coordinate and the target is in its
  stated class modulo four. In coordinates on \(D\) these restrictions
  on the three unreserved entries have uniformly positive Haar measure.
  For any such triple modulo \(2^k, k\ge3\), the reserved entry has
  exactly four square roots modulo \(2^k\), after dividing by the square
  of its odd spacing. This gives a fixed positive lower bound for the
  density at two.

The real density is a positive constant times \(m\). Since
\(\prod_p(1-p^{-2})>0\), Siegel's formula gives an Eisenstein
coefficient \(\gg_D m\) for the theta series of \(D\). Its cuspidal
part has weight two and coefficients \(O_{D,\gamma}(m^{1/2+\gamma})\)
for every \(\gamma>0\), by Deligne's bound at fixed level, including oldforms. Thus there are \(\gg_D m\) representations throughout the
required progression.
[Rouse, quaternary theta series and local densities](https://arxiv.org/abs/1802.03437)

For a homogeneous harmonic polynomial \(P\) of degree \(l>0\) on the
ambient Euclidean space, the theta series of \(D\) weighted by \(P\)
is cuspidal of weight \(2+l\). Dividing its coefficient bound by
\(m^{l/2}\) gives
\[
 \sum_{z\in D,\ \|z\|^2=m} P(z/\sqrt m)
       =O_{P,D,\gamma}(m^{1/2+\gamma}).
\]
Dividing again by the representation count shows that every
nonconstant harmonic average tends to zero. Finite sums of spherical
harmonics approximate continuous functions on the sphere, so the
directions are equidistributed. In particular any fixed open cap
around \(e_0\) contains a direction for every sufficiently large
admissible \(m\).
[Weighted theta theorem for rational lattices](https://people.math.harvard.edu/~elkies/M272.19/nov11.pdf#page=1)
· [Four-square directions and harmonic averages](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/SPE-Chap1.pdf#page=13)

## Realizing the profiles by sign words

Fix a small accuracy \(\delta>0\). Up to \(\delta\) in each coordinate,
the tuples of compatible target phases are covered by a finite net.
There are also only finitely many possibilities for \(T_m\) and \(v\).
Choose the preceding rotations and a sufficiently small cap for each
net point and parity choice before taking \(m\) large. This makes the
lattices and thresholds a finite list. Since each evaluated \(M(w)\)
is unitary and \(We_0\) is the all-ones column, we obtain (2) with
\[
  |S_i(w)-\sqrt m\,\eta_w|\le C\delta\sqrt m
        \qquad (w^q=1,\ 0\le i<4)
\]
for any prescribed phases. The constant \(C\) may be taken absolute
by choosing the individual approximation tolerances in terms of the
number of rotations.

Take a two-sided ultraflat length-\(m\) sign polynomial \(U\), changing
its overall sign so that \(U(1)>0\). Use \(\eta_w=U(w)/|U(w)|\).
For sufficiently large \(m\), \(|S_i(w)-U(w)|\le(C+1)\delta\sqrt m\)
on the grid. Inverse Fourier transformation gives the same upper bound
on the difference between each target class sum and the class sum of
\(U\). Each target is \(O(\sqrt m)\), while every class has
\(m/q+O(1)\) positions. Thus the target has the correct parity and
lies within the class capacity. Flip half the absolute class-sum
difference, choosing signs of the required kind. Do this independently
in each class on each of four copies of \(U\). The resulting \(F_i\)
have the target grid evaluations exactly. At every point of the circle
the change in each \(F_i\) is at most the sum of the absolute class-sum
differences, hence at most \(q(C+1)\delta\sqrt m\).
Choosing \(\delta\) sufficiently small compared with
\(\epsilon/q\) proves (1).

Finally take increasing thresholds \(M_j\ge 5^{2j}\) so that (1) holds
with \(q=5^j\) and \(\epsilon=1/(j+1)\) for all odd \(m\ge M_j\).
On \(M_j\le m<M_{j+1}\) choose \(q(m)=5^j\).
The resulting grid size tends to infinity even though the proof does
not bound the thresholds as a function of \(j\).

## All odd moduli

For every fixed odd \(q\), the assertion (1) holds for all sufficiently
large odd \(m\). The parity calculation at two now involves more
finite fields. The only one that requires a different rational matrix
is the field with four elements.

Since \(q\) is odd, \(X^q-1\) remains separable modulo two. Inversion
either preserves an irreducible factor or exchanges it with another.
At a preserved nontrivial factor, inversion is nonidentity because a root
of odd order greater than one differs from its inverse. Thus the residue
field \(E\) is a quadratic extension of its fixed field \(k\). For
\(|k|\ge4\) the norm and plane-rotation argument above applies verbatim.
The case \(|k|=2\) occurs exactly for the primitive cube roots.

For two exchanged factors use inversion to identify their fields with
the same \(k\). A vector there consists of two columns \(a,b\in k^4\)
of pairing \(a^Tb=1\). A determinant-one transformation \(g\) on the
first acts by \(g^{-T}\) on the second. Coordinate-plane rotations
at this pair give arbitrary embedded \(\mathrm{SL}_2(k)\) matrices,
which generate \(\mathrm{SL}_4(k)\) by elementary row operations.
The latter is transitive on pairs of pairing one. Indeed, take \(a\)
as the first basis vector and extend by a basis of the kernel of
\(b^T\), scaling one of the last three vectors to make the determinant
one. This matrix sends the standard pair \((e_0,e_0)\) to \((a,b)\).
For any desired sums \(t,t'\) we can use
\[
   a=(1,1+t,0,0)^T,\qquad b=(1,0,1+t',0)^T.
\]
The local rotations lift at two. On an exchanged pair this amounts to
lifting a matrix in \(\mathrm{SL}_2(k)\) over an unramified local ring,
which follows by lifting elementary matrices.

At a primitive cube root write \(\omega^2+\omega+1=0\).
Every nonzero element of \(\mathbb F_4\) has norm one. If the initial
vector has three occupied coordinates, their values can be given
arbitrary nonzero phases, one by one, by using diagonal rotations on
each coordinate and the empty one. To get sum \(t\ne0\) choose
\(t,1,1\). To get zero choose \(1,\omega,\omega^2\).
If the initial vector is \(e_0\), a diagonal phase gives every
nonzero \(t\). It remains to treat a zero target in this last case.
Here \(3\mid q,\ 3\mid m\) and \(m\equiv1\pmod4\). When these
conditions do not all hold the proof above proceeds as before.
For gluing at each prime dividing \(q\), require all cyclotomic
components to agree with the identity modulo \(q\).

In the remaining case keep the two-adic plane rotations trivial at the
cubic component. After all plane rotations, apply one more rational
unitary matrix \(H\), the identity on every cyclotomic component except
\(E_3=\mathbb Q(\omega)\). Choose an odd integer \(B\) for which
\(-(1+B^2)\) is a nonzero square modulo each prime dividing \(q\).
For each odd \(p\mid q\), the equation \(b^2+c^2=-1\) over
\(\mathbb F_p\) has \(p-(\tfrac{-1}{p})\) solutions, by the norm count
in the quadratic algebra \(\mathbb F_p[i]\). At most two have \(c=0\).
For \(p=3\) there are four solutions, so at every such \(p\) one may
choose \(c\ne0\). The Chinese remainder theorem now gives the odd \(B\).
Set
\[
  u=(1,B,\omega,0)^T,\qquad D=B^2+2,\qquad
  H_3=I-\frac{1-\omega}{D}uu^*.
\]
Since \(u^*u=D\), this matrix acts as \(\omega\) on the line through
\(u\) and as the identity on its orthogonal complement. Reduction at
two is allowed since \(D\) is odd. At the cubic component,
\[
  {\boldsymbol 1}^T H_3e_0
      =1-(1-\omega)(1+B+\omega)/D
      \equiv 1-(1-\omega)\omega=0\pmod2.
\]
This gives the missing parity pattern. No determinant-one assertion
about this final matrix is needed.

Put \(h=qD\). Fourier inversion shows \(hH\in M_4(R)\).
Require the fixed odd congruences
\[
       z_0+Bz_1\equiv z_2\equiv0\pmod h.
       \tag{4}
\]
Then \(u^*z\) is divisible by \(h\) at the cubic component.
The coefficient formula shows \(Hz\in R^4\): in \(Hz-z\) only the
cubic component contributes and its denominator \(qD\) cancels.
For each auxiliary plane rotation take a distinct prime
\(p_j\equiv1\pmod{4q}\) away from \(h\), and require the rotation to
agree with the identity modulo \(h\) in \(R\otimes\mathbb Z_p\) for
all \(p\mid h\). Requiring componentwise congruence modulo \(qh\)
there suffices by Fourier inversion. As before, construct the plane
rotations in reverse order. At primes dividing \(h\), their product
applied to \(z\) still agrees with \(z\) modulo \(h\), so the final
\(H\) preserves integrality of that vector. At the auxiliary primes
\(H\) itself is integral and the original two-coordinate divisibilities
suffice.

Condition (4) defines a fixed sublattice in addition to the earlier
constraints. At each odd \(p\mid h\) it has the unrestricted directions
\((-B,1,0,0)\) and \((0,0,0,1)\), which extend to a local lattice basis
by adjoining \(h e_0,h e_2\) up to \(p\)-adic units. On the two free
directions the form is
\[
          (1+B^2)y^2+v^2.
\]
At \(p\mid q\), \(-(1+B^2)\) is a nonzero square by construction.
At \(p\mid D\) it is one modulo \(p\).
In either case choose \(\lambda\in\mathbb Z_p^\times\) with
\(\lambda^2=-(1+B^2)\). The factors \(v+\lambda y=1\) and
\(v-\lambda y=m\) give a primitive representation of \(m\) with a
unit partial derivative at \(p\).
This proves the required uniform lower bound on local densities.
At every other prime the previous local counts apply. Siegel's formula
and the harmonic theta argument hold for this fixed integral lattice
just as for a diagonal one.

To prescribe the archimedean phases, append to the plane rotations a
finite sequence of coordinate-plane rotations taking \(e_0\) to
\(\eta_w H(w)^*e_0\) at each complex embedding. Such rotations exist
by merging pairs of complex coordinates into one of the same Euclidean
norm. Assign identity rotations at the other embeddings as needed and
at every prime over two. Strong approximation realizes the enlarged
list, with \(H\) still applied last. The trivial component remains fixed
and \(\eta_1=1\). After \(H\) the prescribed direction is
\(\eta_w e_0\) everywhere. The finite phase net, approximation by
integer vectors, and sign changes in residue classes finish the proof.

For the simultaneous assertion take \(q_j\) to be the least common
multiple of all positive odd integers at most \(j\). Use increasing
thresholds for (1) with \(q=q_j\) and \(\epsilon=1/(j+1)\).
At odd lengths between successive thresholds choose \(B(m)=j\).
Every root of odd order at most \(B(m)\) belongs to that grid. In
particular this includes all characters of \(C_m\) whose individual
orders are at most \(B(m)\). Characters of larger order are still
uncontrolled by the exact identity.
