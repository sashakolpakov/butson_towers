# Which sign residues lift to an exact rational frame?

Fix \(n=4m\ge12\) with \(m\) odd. For every odd prime \(p\), the
dephased sign arrays produced by the [function-field kernel](normalized_theta_kernels.md)
are exactly the reductions modulo four of square frames \(X\) over
\(\mathbb Z[1/p]\) with odd entries at two and \(XX^{\mathsf T}=nI_n\).
Every array in the image has such a lift with a common denominator
dividing
\[
                   D=p^{(n+3)\lceil\log_p m\rceil}.
\]
This compares a whole residue pattern, entry by entry. The denominator
bound gives a positive theta coefficient for each pattern at the
integer Gram index \(nD^2I_n\). Positivity at \(nI_n\) would give a
sign matrix. Existence at all sufficiently large \(4m\) with \(m\)
odd would give existence at all sufficiently large multiples of four:
double a matrix when the odd part is large, and use the
[dyadic theorem](symmetric_hadamard_orders.md) for the finitely many
smaller odd parts.

## Reduction modulo four

For each odd entry \(X_{ij}\in\mathbb Z_2^\times\), let \(A_{ij}\) be
its representative in \(\{1,-1\}\) modulo four, and write
\(X_{ij}=A_{ij}+4E_{ij}\). The norm of row \(i\) gives the identity
\[
 0=\frac{\sum_jX_{ij}^2-n}{8}
   =\sum_j(A_{ij}E_{ij}+2E_{ij}^2).
\]
In particular \(\sum_j E_{ij}=0\bmod2\). For two distinct rows \(i,h\),
expand their inner product modulo eight. The mixed terms contribute
\(4\sum_j(E_{ij}+E_{hj})=0\bmod8\), since each sign is one modulo
two. Thus \(A_i\cdot A_h=0\bmod8\). The columns satisfy the same
congruence because \(X^{\mathsf T}X=nI_n\). These arguments also
apply to frames defined only over \(\mathbb Q_2\).

Choose row and column signs to make the last row and column of \(A\)
positive, applying the same changes to \(X\). The kernel characterization
identifies exactly the dephased sign arrays with the row congruence
above. It identifies their rows with classes in
\(V=\mathbf1^\perp/\langle\mathbf1\rangle\) over \(\mathbb F_2\),
and the arrays with the isometries of \(Q([v])=\operatorname{wt}(v)/2
\bmod2\). [Recognition proof](normalized_theta_kernels.md)

## Lifting each reflection

Start with one exact odd rational frame over \(\mathbb Z[1/p]\) and
dephase its residue. The quaternion construction supplies this frame
with denominator dividing \(p^{\lceil\log_p m\rceil}\).
Every target in the image can be reached from this starting isometry
by at most \(n+2\) reflections in classes \(w\) with \(Q(w)=1\).
[Starting frame](odd_denominator_frames.md) · [Reflection bound and finite-field parametrization](normalized_theta_kernels.md)

Choose the smaller of the two complementary supports representing \(w\),
and call it \(C\). Its size \(h\le n/2\) satisfies \(h\equiv2\bmod4\).
Put \(e=\lceil\log_p(h/2)\rceil\). The nonnegative integer
\((2p^e-h)/4\) is a sum of four squares \(\sum_{\nu=1}^4 z_\nu^2\).
Form \(u\in\mathbb Z^n\) by putting ones on \(C\), the four entries
\(2z_\nu\) in distinct positions outside \(C\), and zeros elsewhere.
There are at least six positions outside \(C\). Since \(u^{\mathsf T}u
=2p^e\), the matrix
\[
                      R_u=I-uu^{\mathsf T}/p^e
\]
is orthogonal over \(\mathbb Z[1/p]\).

Consider any current row \(x\). If \(t\) of its sign residues on
\(C\) are negative, then
\[
             xu\equiv h-2t+2\sum_\nu z_\nu\pmod4 .
\]
This is even, so multiplying \(x\) by \(R_u\) preserves oddness and
leaves its residues outside \(C\) unchanged. On \(C\), subtraction
of \((xu)/p^e\) flips the sign residues by
\((-1)^{h/2+\sum_\nu z_\nu+t}\). Apply the fixed column sign
\((-1)^{h/2+\sum_\nu z_\nu}\) on \(C\). Each row now multiplies its
entries on \(C\) by \((-1)^t\), the product of its old signs there.
On the binary exponent this is \(v\mapsto v+(v\cdot w)w\), the
desired reflection. Dephase the residue again by ordinary sign changes.
All operations preserve the exact rational Gram. For example, when
\(p=3\) and \(h=6\), the combined operation on the six columns is
simply \(J_6/3-I_6\).

Each step increases the possible denominator exponent by at most
\(\lceil\log_p m\rceil\). The starting denominator and the \(n+2\)
steps give the stated common \(D\). For every target array \(A\)
the integral matrix \(DX\) is odd, has Gram \(nD^2I_n\), and lies
in the coset \(DA\bmod4\).

## Real density with the entire source residue fixed

Fix one of these lifts \(X\) and an odd prime \(p\) used for its
denominators. The real closure of the lifts with this residue and
this determinant sign contains the whole component \(X\,SO(n)\).
There is no uniform bound on the denominators in this assertion.

In fact the group of rational rotations over \(\mathbb Z[1/p]\)
congruent to \(I\bmod4\) is dense in \(SO(n)\). Choose an integral
vector \(z\) of squared norm \(p\) by four squares and an index \(i\)
where \(z_i\ne0\). The product of the reflections in \(e_i\) and
\(z\) is a rotation on their plane, and the identity off it. Its
trace on the plane is \(4z_i^2/p-2\), which is rational and
nonintegral. A finite-order rotation would have algebraic-integer
trace. Thus this rotation has infinite order. Some positive power
is the identity modulo four since the reduction group is finite.
Its powers are dense in that plane's rotation circle.

The closed group under consideration therefore contains the circle
with infinitesimal generator \(e_i z^{\mathsf T}-z e_i^{\mathsf T}\)
and all its conjugates by signed permutations, which preserve the
congruence condition. Their real linear span is all skew-symmetric
matrices. Indeed averaging the signed diagonal conjugates against the
sign character \(\epsilon_j\epsilon_k\) isolates any one nonzero
\((j,k)\) entry and its negative transpose; permutation moves it to
any coordinate pair. The matrix exponential product formula
\(\exp(U+V)=\lim_{r\to\infty}(\exp(U/r)\exp(V/r))^r\) now puts every
coordinate-plane rotation in the closure. These rotations generate
\(SO(n)\), proving the claim. Right multiplication of \(X\) by
the rational rotations preserves its entire residue array and its
exact Gram.

In particular each residue permits arbitrarily good real approximation
to any point in that component. Approximating the *specified sign
array* \(A\) arbitrarily well would require \(AA^{\mathsf T}=nI\)
by continuity. The existence question is whether this happens for
some source label at each sufficiently large order.

## Counting distinct source arrays at a fixed index

Let \(\mathcal A_n\) be the set of distinct dephased arrays in the
function-field image. For an odd prime \(p\), let \(B_r(n,p)\) count
all labeled odd integer matrices \(M\) with
\(MM^{\mathsf T}=np^2I_n\) and \(\operatorname{rank}(M\bmod p)=r\).
Use the positive lattice theta test \(F_{p,A,r}\) which selects
\(M\equiv pA\bmod4\) and rank \(r\) modulo \(p\). With \([G]\)
denoting the coefficient at integer Gram \(G\),
\[
       \sum_{A\in\mathcal A_n}[np^2I_n]\,\Theta_{F_{p,A,r}}
                      =\frac{B_r(n,p)}{2^{2n-1}} .
\]
Indeed \(X=M/p\) has an exact dephased residue in \(\mathcal A_n\)
after row and column sign changes. The two sign groups together have
\(2^{2n-1}\) effective elements, since negating all rows and all
columns acts trivially. All entries of \(M\) are nonzero, so this
effective action is free. Exactly one numerator in each orbit gives
positive residues along the last row and column of \(M/p\). This is
why the test uses \(pA\bmod4\), including when \(p\equiv3\bmod4\).
Counting every source parameter separately would also count the
multiplicities of its output arrays.

At \(r=0\) the numerator is \(pH\), where \(H\) is an odd integer
matrix with row norms \(n\), hence is an ordinary Hadamard matrix.
At \(r=1\) and \(p\nmid n\) the total counts characteristic frames
on \(p\)-neighbors. The constructive lift proves positivity of each
individual residue class at its common index \(nD^2I_n\), without
fixing the rank of the numerator modulo \(p\). [Rank contributions and the neighbor identity](theta_neighbor_coefficient.md)

For all sufficiently large primes at fixed \(n\), the
[level-marked neighbor theorem](theta_neighbor_coefficient.md#a-single-denominator-line-with-all-sign-residues-prescribed)
gives \(D=p\) and numerator rank one in **every** prescribed source
coset. The identity isometry already shows why this leaves an
integrality question. Its dephased sign matrix has a positive last
row and column, with positive diagonal and negative off-diagonal in
the \((n-1)\)-square core. Its last row has inner product \(4-n\)
with each other row. It has the rational lifts above at every order
in the theorem, although its signs fail ordinary orthogonality.

## Evaluating a source label

The [implementation](../code/theta_source_frame.py) constructs the
starting quaternion frame and then transports its residue to the
requested source label. It first checks the source signs themselves
and returns them with denominator one whenever they are already
Hadamard. For example, run this from the repository root.

~~~python
from sympy import eye
from theory.code.theta_kernel import theta_kernel_matrix
from theory.code.theta_source_frame import theta_source_frame

n, label, prime = 12, 0, 3
M, D = theta_source_frame(n, label, prime)
A = theta_kernel_matrix(n, label)
assert M * M.T == n * D**2 * eye(n)
assert M.T * M == n * D**2 * eye(n)
assert all((v - D*w) % 4 == 0 for v, w in zip(M, A))
~~~

This input gives \(D=27\) and \(4-n=-8\) for the indicated sign
inner product. The constructive transport can use up to \(2(n-2)\)
reflections. The existence bound above uses Taylor's shorter word
bound and need not be the bound achieved by this executor.

Here is how the executor finds its word. Let \(g\) be the isometry
carrying the target binary basis to the current one and set
\(W=\operatorname{im}(g-I)\); its perpendicular is the fixed space.
If \(w=gx+x\) has \(Q(w)=1\), then \(B(gx,w)=1\).
Reflection in \(w\) fixes the old fixed space and sends \(gx\) to
\(x\). A nonsingular vector in \(W\), if present, can be found
among a spanning set and its pairwise sums by polarization.

Otherwise \(W\) is totally singular and \(g\) fixes it pointwise.
For \(g\ne I\), the form \(B(x,(g-I)y)\) is nonzero and alternating.
Choose \(x,y\) on which it is one and put \(u=(g-I)x,\ v=(g-I)y\).
The map \(z\mapsto z+B(z,u)v+B(z,v)u\), composed with \(g\), fixes
\(x,y\) as well as the old fixed space. The classes of \(x,y\)
are independent modulo that space by the alternating pairing. The
map is a product of the four commuting reflections with normals
\(c,c+u,c+v,c+u+v\), where \(Q(c)=1\) and \(c\perp u,v\).
In last-coordinate-zero representatives, choose two of the first
\(n-1\) positions with the same pair of bits in \(u,v\). Their
weight-two indicator gives such a \(c\). Each single reflection
therefore gains one fixed dimension and each four-reflection step
gains at least two, proving the executable bound.
