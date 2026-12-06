# Rational skew completion of a saturated cubic sign border

At every sufficiently large multiple of four \(n\) there is a sign
rectangle \(B\) of cubic width for which the following equations have
rational skew-symmetric solutions \(S,D\):
\[
 \begin{aligned}
   S^2&=TBB^{\mathsf T}-(n-1)I_g, &
   D^2&=TB^{\mathsf T}B-(n-1)I_\ell, &
   SB&=BD .
 \end{aligned}                                                    \tag{1}
\]
Here \(n=Tg+\ell\), \(T\) is odd, \(8\mid g\), and \(4\mid\ell\).
The divided row differences of this same rectangle generate
\(\mathbb Z^\ell\). In particular both rectangular borders consist
of signs and the reduced skew equations hold with exactly the required
diagonal. The remaining Hadamard condition is that the native skew
matrix have the prescribed signs and mask values. The known saturation
argument forces the corner to consist of signs once the native integer
conditions hold. [Cubic sign criterion](cubic_skew_wing.md)

For the original site ordering, the border-distance bound rules out placing
this small perturbation of the product donor into the literal native sign
blocks. Regrouped borders are subject to the site projection bounds at the
fixed native sites. [Distance and projection bounds](cubic_skew_wing.md#how-far-an-exact-border-must-be-from-the-product-donor)

## What the border supplies

The [quaternion residue construction](cubic_quaternion_residue_wing.md)
provides \(B\) with \(T\|B\|_{\rm op}^2<n-1\). The rectangle is an
array of four-dimensional right multiplication blocks, each quaternion
coefficient having four coordinates in \(\{1,-1\}\). Write \(U\) for
the quaternion matrix formed by halving these coefficients and let
\(h=\ell/4\). Its entries belong to the Hurwitz order \(\mathcal O\).
Put \(q=n/4\) and take \(a\in\{0,1\}\) with \(a\equiv1-q\pmod2\).
The residue condition is that \(U^*U-aI_h\) is nilpotent modulo
\(\mathfrak P=(1+i)\mathcal O\); here \(^*\) denotes conjugate transpose.
The ideal is two-sided, \(\mathfrak P^2=2\mathcal O\), and its residue
field is \(\mathbb F_4\). One may see the ideal square directly since
\(1+i\) normalizes \(\mathcal O\) and \((1+i)^2=2i\).
Saturation of the divided differences implies that \(B\) has full
column rank, since the real row span contains those differences.

In the row-coordinate convention for right multiplication, matrix
multiplication and transpose realize quaternion multiplication and
conjugate transpose. Hence
\(A=B^{\mathsf T}B/4\) is the realification of \(U^*U\).
It is a positive definite symmetric rational matrix. In the integral
basis of the row lattice \(\mathcal O^h\) it is an integral
endomorphism. Since \((U^*U-aI)^h\) has entries in \(\mathfrak P\),
the operator \((A-aI)^{2h}/2\) also preserves this lattice. For each
eigenvalue \(\alpha\) both \(\alpha\) and \((\alpha-a)^{2h}/2\) are
therefore algebraic integers. In particular, at every prime above two,
\(\alpha\) reduces to \(a\) in the residue field. This deduction does
not require choosing eigenvectors over a local integral ring.

## A pure quaternion for each nonzero spectral factor

Let \(K=\mathbb Q(\alpha)\) and \(b_\alpha=n-1-4T\alpha\).
All conjugates of \(\alpha\) are eigenvalues of \(A\), so \(K\) is
totally real. The strict norm bound makes \(b_\alpha\) positive under
every embedding. We claim that it is a sum of **three** squares in
\(K\). This is where the residue condition does more than the
[four-square norm argument](cubic_saturated_wing.md#a-rational-completion-with-both-gram-identities).

The Hamilton algebra \((-1,-1)_{\mathbb Q}\) ramifies at two and at
the real place. At a finite place of \(K\) over an odd prime it
therefore splits. At a place \(v\) over two it splits when the local
degree is even, since extension of scalars multiplies the local Brauer
invariant by \([K_v:\mathbb Q_2]\). Equivalently, a local quadratic
extension splits the quaternion division algebra, and the local
invariant is \(1/2\) before restriction.
[Voight, local invariants and quadratic embeddings](https://doi.org/10.1007/978-3-030-56694-4_14)

Suppose then that the local degree is odd. The residue degree \(f\)
is odd as well. We have
\[
        -b_\alpha=1+4u,\qquad u=T\alpha-q\equiv 1
                           \pmod{\mathfrak p_v}.
\]
If \(y^2=1+4u\) in \(K_v\), then \(w=(y-1)/2\) satisfies the monic
integral equation \(w^2+w=u\). Thus \(w\) belongs to the valuation
ring, including at ramified dyadic places. In its residue field
the trace to \(\mathbb F_2\) of \(w^2+w\) is zero, whereas the trace
of 1 is \(f\bmod2=1\). This proves that \(-b_\alpha\) is a nonsquare
at every such place. It is negative at each real place.
Consequently no ramified place of the Hamilton algebra over \(K\)
splits in \(K(\sqrt{-b_\alpha})\). The quaternionic quadratic
embedding theorem embeds that field in the algebra. The image of
\(\sqrt{-b_\alpha}\) has reduced trace zero, hence is a pure quaternion.
Squaring it gives \(-b_\alpha\), as required.
[Voight, Proposition 14.6.7](https://jvoight.github.io/quat-book.pdf#page=245)

The minimal polynomial of \(A\) is square-free. By the polynomial
Chinese remainder theorem there are \(p_1,p_2,p_3\in\mathbb Q[X]\)
realizing the three coordinates for every spectral factor at once.
Writing \(J_{u,s}\) for componentwise left multiplication by the
\(s\)-th imaginary basis unit on \(u/4\) quaternion sites, put
\[
                 D=\sum_{s=1}^3 J_{\ell,s}p_s(A).
\]
The matrices \(p_s(A)\) are symmetric and commute with the left actions
and each other. The imaginary left actions are skew, square to \(-I\)
and pairwise anticommute. Therefore \(D\) is rational and skew,
and \(D^2=TB^{\mathsf T}B-(n-1)I\).

## The native kernel and the physical completion

The image of \(B\) and its perpendicular complement are rational
quaternion subspaces in the native coordinates. On the image prescribe
\(S(Bz)=BDz\). This is well-defined since \(B\) is injective. It is
skew for the physical dot product because \(D\) is skew and commutes
with \(B^{\mathsf T}B\). Squaring it gives the first equation of (1)
on the image by intertwining the two Grams.

Let \(W=\ker B^{\mathsf T}\), of real dimension \(g-\ell\). There is a
rational orthonormal quaternion basis on \(W\): apply Gram–Schmidt for
the standard quaternion Hermitian form, whose nonzero squared lengths
are positive rationals. Any positive rational \(c=u/v\) is the norm
of a rational quaternion, by writing \(uv\) as four integral squares
and dividing by \(v\). Rescaling on the appropriate side therefore
normalizes each basis vector rationally. Its four unit multiples give
four ordinary orthonormal rational vectors.

We need a rational skew operator on this space with square \(-(n-1)I\).
If \(n\equiv4\pmod8\), then \(n-1\equiv3\pmod8\) is a sum of three
integer squares by the three-square theorem. Pure quaternion
multiplication gives the required operator on each group of four.
If \(8\mid n\), then \(\ell=n-Tg\) and \(g-\ell\) are multiples
of eight. Take a four-square quaternion matrix \(V\) of norm \(n-1\).
On each group of eight use
\(\left(\begin{smallmatrix}0&V\\-V^{\mathsf T}&0\end{smallmatrix}\right)\).
This bypasses the three-square obstruction at \(n-1\equiv7\pmod8\).
Joining the two orthogonal rational subspaces gives \(S\) on the full
native space and proves (1).

In unit fibre-constant coordinates the matrix is
\[
   -I+\begin{pmatrix}S&\sqrt T B\\-\sqrt T B^{\mathsf T}&-D\end{pmatrix}.
\]
The skew part squares to \(-(n-1)I\) by (1), so both Grams are
\(nI\). In physical coordinates retain the original exact contrast
operator, set the native action on the fibre constants to \(-I+S\),
repeat \(B\) on each fibre, and put \(-B^{\mathsf T}\) with the same
repetitions below and \(-I-D\) in the corner. This gives a rational
square with two sign borders, the required Gram and diagonal \(-1\)
in the corner. The prescribed integer signs in the native block have
yet to be obtained.

## The same quaternion action on the native signs and the rational completion

At every sufficiently large multiple of four, the native sign block
and its masks admit the same two anticommuting signed permutations
as the rational completion. In appropriate signed coordinates the
whole physical rational square is therefore an array of right
quaternion multiplication blocks. If its order is \(n=4s\), halving
the quaternion entries gives an \(s\)-square rational quaternion
matrix with both quaternion Grams \(sI_s\). On both rectangular
wings all four coefficients of every halved entry are \(\pm1/2\).
The original physical native sign block also has this property.
Replacing its constant operator to obtain the rational Gram
identity preserves the symmetry and every fibre contrast.
Whether the replacement can preserve all the prescribed native
entries is still open.

For a Paley prime \(q\equiv3\bmod4\), use the skew conference
matrix \(D_q\) and the signed permutation \(R_q\) of the
[cubic construction](exact_bulk_cubic_balance.md#choosing-the-order-and-building-the-blocks).
In that convention \(D_{\infty,x}=1\), \(D_{x,y}=\chi(y-x)\)
on the finite sites with \(\chi(0)=0\), and \(R_q\) negates the
infinity basis vector and sends \(e_x\) to \(e_{-x}\).
Introduce the signed permutation
\[
 U_q e_\infty=-e_0,\qquad U_q e_0=e_\infty,\qquad
 U_q e_x=\chi(x)e_{-1/x}\quad(x\ne0,\infty).
\]
It squares to \(-I\) since \(\chi(-1)=-1\), and \(U_qR_q=-R_qU_q\).
It commutes with \(D_q\). Indeed conjugation by \(U_q\) preserves
each finite nonzero pair since
\(\chi(xy)\chi((y-x)/(xy))=\chi(y-x)\).
The pairs \((\infty,y)\) give \(-\chi(y)\chi(-1/y)=1\);
the pairs \((0,y)\) give \(\chi(y)\); the pair \((\infty,0)\)
gives \(-D_{0,\infty}=1\).

For the two chosen primes \(p,r\), the native conference matrix is
\(C_m=D_p\otimes H_r+I\otimes D_r\), with \(H_r=(I+D_r)R_r\).
The signed permutations
\[
          J_1=U_p\otimes I,\qquad J_2=R_p\otimes U_r
\]
commute with \(C_m\). For \(J_2\), both \(R_pD_p=-D_pR_p\)
and \(U_rH_r=-H_rU_r\) are needed. Each squares to \(-I\), and
they anticommute. They partition the conference sites into orbits
of four after signs are forgotten. Indeed \(U_q\) has no fixed site,
since \(x^2=-1\) has no solution. The first permutation changes
the first site, the second changes the second site, and their
product changes the second site as well. In each orbit choose a
coordinate vector \(e\) and take the signed basis
\(e,J_1e,J_2e,J_1J_2e\). On this basis \(J_1,J_2\) are the
standard left actions of \(i,j\) on Hamilton quaternions.

Extend these actions by the identity on the \(K\) dyadic labels
and the \(T\) inner labels. The first two native coefficient
matrices \(C_m\otimes H_K+I_m\otimes P_0\) and \(I_m\otimes Q_0\)
commute with them. At each conference orbit choose the same skew
signing of the unoccupied dyadic positions at its four sites.
Then the third native coefficient commutes with them too: the
conjugating site signs cancel on a diagonal block. This retains
one independent signing of every unused pair for each orbit,
and the literal native \(Tg\)-square commutes with both actions.
In the signed orbit basis its blocks are right multiplications,
the full commutant of left multiplication on a quaternion line.
The signed change of basis preserves ordinary sign entries and
acts identically at every inner coordinate of a fibre.

Use the saturated quaternion rectangle from above in these orbit
coordinates; its intertwinement identifies the left quaternion
actions in the native and border spaces. Its divided row differences
generate the full integer lattice in this basis. On returning to
the physical site coordinates, the lattice generated by the
reference word **and** all divided differences remains full:
permuting rows merely changes the reference, and negating a row
changes its divided difference by that integer word, already in
the augmented lattice. Applying the inverse changes proves
equality. This is the lattice used in the
[physical corner test](skew_corner_lattice.md).

It remains to choose the rational operators in (1) to commute with
these *same* left actions. On each rational spectral factor \(V_f\)
of \(A=B^{\mathsf T}B/4\) set \(K_f=\mathbb Q(\alpha)\), with
\(\alpha\) acting as \(A\). The rational dot product induces a
\(K_f\)-valued symmetric form \(b\) specified by
\[
 \operatorname{Tr}_{K_f/\mathbb Q}(c\,b(x,y))=\langle cx,y\rangle
                          \qquad(c\in K_f).
\]
The trace pairing is nondegenerate. The action of \(K_f\) is
self-adjoint, so \(b\) is \(K_f\)-bilinear; the imaginary left
units are skew for \(b\). For any nonzero \(x\), \(b(x,x)\ne0\)
since its trace is the positive rational \(\langle x,x\rangle\).
Thus \(x,ix,jx,ijx\) are \(b\)-orthogonal, all of that same
nonzero length squared. Their span is a left quaternion line
over \(K_f\); its orthogonal complement is again invariant.
Iterating yields an orthogonal sum of such lines, defined over
\(K_f\).

Take the pure quaternion \(z\) with \(z^2=-(n-1-4T\alpha)\)
already constructed over \(K_f\). On each line define
\(D(hx)=(hz)x\). This right multiplication commutes with the
left actions. It is skew on the four-coordinate line because
\(z\) is pure and the four squared lengths agree. It squares to
the prescribed scalar. Assembling the spectral factors gives a
rational \(D\) which is skew for the original dot product by the
trace identity and commutes with \(A\). Transfer it via \(B\) to
the image as in (1). On the native kernel use its rational
orthonormal quaternion lines: for \(n\equiv4\bmod8\) choose
*right* multiplication by a pure quaternion of norm \(n-1\);
for \(8\mid n\) pair the lines and use the displayed eight-dimensional
block with \(V\) a *right* multiplication of that norm. These
kernel operators also commute with the left actions.

Both rational blocks in (1) now have the required symmetries.
Replacing the native fibre constants by \(-I+S\) preserves the
physical symmetries, since both the native action and the
constant-fibre projection commute with them. Realification
preserves products and adjoints in the row convention used for
the wings, so dividing every block quaternion by two changes
the Gram scale from \(n\) to \(n/4\). In particular the native
congruence needed for a sign solution can be posed in the
same quaternion coordinates as the rational completion, with
the native and wing coordinate changes explicitly identified.

[Exact physical and quaternion symmetry check at order 252](../tests/test_cubic_native_quaternion_symmetry.py)

### An equivariant signing at the first integral precision

For this same rectangle the permitted native signs can also be chosen
in quaternion orbits so that the one-wing identity holds modulo \(4T\).
The two rational identities above hold as equalities for a possibly
different equivariant constant operator.

For each quaternion row of the wing, record the parity of the number
of minuses in its first physical row. The other three rows have the
same parity: multiplying four coefficients by a basis unit permutes
them with zero or two changes of sign. Over all quaternion rows the
sum of the recorded parities is zero. Indeed in the
[residue construction](cubic_quaternion_residue_wing.md) the bit
indicating an odd number of minus coefficients in block \(ij\) is
\(W_{ij}\): the all-plus coefficient quartet halves to the unit of
residue \(\omega\), and each sign flip adds one. The binary matrix
\(W\) has even column weights. The number of quaternion rows is
even, so pair rows of odd parity with one another and rows of even
parity with one another. Permute whole quaternion rows of the wing
to give each conference orbit \(K/2\) pairs. This preserves its
spectral and lattice properties. In physical coordinates each
conference site now has an even total number of minus entries in
its \(K\) wing rows. The orbit basis may negate a row, which
preserves its parity since \(\ell\) is even.

Start with any orbit-constant skew signing \(S_*\), and write
\(s_i=(S_*\mathbf1)_i\), \(w_i=\#\{\text{minuses in }B_{i,:}\}\).
The \(s_i\) are odd. At one representative site of each orbit prescribe
\(s_i\equiv1+2w_i\bmod4\) on its \(K\) labels. The sum of the new
residues is zero modulo four, since \(4\mid K\) and the site's total
\(w_i\) is even. The old residues also sum to zero modulo four: the
local skew block sums to zero and every conference off-diagonal
block is a signed copy of \(H_K\), whose total sum is zero modulo
four. Its rows have equal sums modulo four by orthogonality, and
\(4\mid K\). Thus an even number of labels require a change by two.
The graph of the unused pairs at this site is connected since
its minimum degree \(K-u-b\) exceeds \(K/2\). Join mismatched
labels in pairs by paths and reverse the edges occurring an odd
number of times. This gives the requested residues because each
edge reversal changes both endpoint sums by two modulo four.
Copy these reversals to the other three sites in the orbit.

At each representative site every top physical row now has sum
\(-1+s_i+\ell-2w_i\equiv0\bmod4\). This holds throughout its
orbit. Indeed each of the two quaternion generators acts on the full
\(n\) columns by a signed permutation squaring to \(-I\). Its
underlying transpositions each have one negative sign, for an even
number \(n/2\) of sign changes. The corresponding top row may itself
be negated, which preserves its minus parity as \(n\) is even.
All full top rows therefore have the same minus parity, so all their
mutual products are divisible by four. On different fibres these
products are the off-diagonal entries of
\([TBB^{\mathsf T}-(n-1)I-S_*^2]/T\) with the new signing.
The diagonal is exact by the physical row norms. This proves the
\(4T\) congruence in the same quaternion-equivariant coordinates.
[Physical Gram formula and parity calculation](cubic_skew_wing.md#the-same-sign-border-passes-the-first-parity-conditions)

## A paired native signing with the prescribed number of large modes

There is a second construction at every sufficiently large order \(4\mid n\).
Use the cubic widths with \(v\) the least power of two at least \((\log n)^8\).
One can choose an **actual** permitted skew native signing \(S\), a sign wing
\(B\) of width \(\ell=g-d\), its negative transpose, and a sign corner such
that the resulting physical sign square \(X\) satisfies
\[
 \max_j|\sigma_j(X)/\sqrt n-1|=O(1/\log n),\qquad
 \#\{j:\sigma_j(X)\ne\sqrt n\}\le g+\ell=O(n^{2/3}(\log n)^4).
\]
Both full Gram matrices agree with \(nI\) modulo four. The signed exterior
satisfies the native Gram equation modulo \(4T\), with exact diagonal.
Its wing's reference word and divided row differences
generate \(\mathbb Z^\ell\). The construction keeps the signed order-four
action of \(J_1\), pairing the conference sites. Each pair of corresponding
top fibres gives \(2T\) mutually orthogonal sign rows and \(2T\) mutually
orthogonal sign columns. On the constants,
\(S/\sqrt n\) is close to a skew partial isometry with exactly \(d\)
unit singular values. In particular we control the dimension of the
large singular subspace at orders \(n\equiv4\bmod8\) as well.

We use \(g=mK,\ n=Tg+\ell,\ T=t-1\), and the estimates of the
[one-sided cubic width choice](cubic_skew_wing.md#choosing-a-literal-native-sign-matrix).
They give \(d/m=(1+O(n^{-1/96}))K/v\), \(T^2Kv/n=1+O(n^{-1/96})\),
\(u=O(Kn^{-1/96})\) and \(b=O(K/\sqrt v)\).
Pick one representative of each pair of conference sites under \(J_1\).
On each pair use equal even ranks \(r_i\), choosing either
\(2\lfloor d/(2m)\rfloor\) or \(2\lceil d/(2m)\rceil\).
Changing a pair between consecutive choices adds four to the sum.
As \(4\mid d\) and \(2\mid m\), we can arrange \(\sum_{i=1}^m r_i=d\).
Uniformly \(r_i\sim K/v\).

**A skew block on each pair.** Partition the \(K\) coordinates of each
representative into \(r_i\) cells of sizes differing by at most one.
Write \(V_i\) for the matrix of their indicators, \(N_i=V_i^{\mathsf T}V_i\),
and \(U_i=V_iN_i^{-1/2}\). Use the
[flat skew-orthogonal matrix at even order](cubic_skew_wing.md#flat-skew-orthogonal-matrices-at-every-large-even-order):
let \(F_i\) be real, skew and orthogonal, and \(a_i=\max_{j,k}|(F_i)_{jk}|\).
The bound there gives \(a_i\sqrt{r_i}=1+o(1/\log n)\) at these ranks.
Put \(E_i=V_i F_i V_i^{\mathsf T}/a_i\). Its entries have magnitude at
most one. Its range is the cell space and it kills the orthogonal
complement. All diagonal entries are zero. Since
\[
 N_i/v=I+O(n^{-1/96}+v/K+1/v)
\]
in operator norm and \(T^2Kv/n=1+O(n^{-1/96})\), we have
\[
 \|T E_i/\sqrt n-U_iF_iU_i^{\mathsf T}\|=o(1/\log n),
 \qquad \|E_i\|^2=O(Kv).                                           \tag{7}
\]
Indeed the compression between normalized indicators is
\(N_i^{1/2}F_iN_i^{1/2}/a_i\). We may permute the physical coordinates
on both axes together, preserving the skew symmetry and (7).

**The occupied dyadic positions.** Write \(M=|P_0|+|Q_0|\) for the mask
on a site. There is a simultaneous row and column permutation of each
\(E_i\) giving
\[
                         \|E_i\odot M\|=O(\sqrt{v(1+u+b)}).         \tag{8}
\]
Here \(\odot\) is entrywise product. The identity slot contributes
zero since \(u\equiv1\bmod4\) and \(E_i\) has zero diagonal.
For every occupied positive dyadic level \(j\) put \(\rho=2^{j-1}\).
Fixing the two auxiliary indices from the 16-site factor leaves
disjoint \(\rho\)-square rectangles, forming a direct sum up to
separate row and column permutations. On each rectangle the row
and column sets are disjoint, since their labels differ in the
\(j\)-th dyadic bit. Also \(\rho\le u+b=o(K)\).
[Dyadic support formula](dyadic_two_weight_seed.md#allocating-the-digits)

Conjugate \(E_i\) by a uniform permutation. Given the images of the
rectangle's column labels, its rows are a uniform sample without
replacement from the other \(K-\rho\) labels. Each candidate row,
restricted to these columns, has squared norm at most \(\rho\). The
sum of their outer products has norm at most \(\|E_i\|^2=O(Kv)\);
thus the expected sampled sum has norm \(O(\rho v)\).
Matrix Chernoff for sampling without replacement shows that the
rectangle has squared norm at most \(C\rho v\) except with probability
\(\rho e^{-c v}\), on taking a sufficiently large absolute \(C\).
The rectangles over all sites are polynomially many.
Their union bound tends to zero. On each fixed auxiliary pair the
direct-sum norm is the maximum. Summing over at most 256 auxiliary
pairs and the dyadic levels costs \(O(\sqrt{v(1+u+b)})\), since the
square roots of the distinct powers \(\rho\) grow geometrically.
This proves (8) for skew conjugation of both axes. Make the chosen
permutation identical at the two sites of a pair.
[Matrix Chernoff and the rectangle estimate](cubic_full_spectrum.md#removing-the-positions-already-used-by-the-cubic-coefficients)

On each unused upper-triangular site independently select a sign
of mean \((E_i)_{jk}\); use its negative below the diagonal. There
is a choice for which the noise norm is \(O(\sqrt K)\). Indeed for
unit vectors \(x,y\) the centred bilinear form has independent
summands with squared coefficient sum
\(\sum_{j<k}(x_jy_k-x_ky_j)^2\le1\). Hoeffding on two fixed
\(1/4\)-nets of cardinality at most \(9^K\) gives the claimed norm,
with failure probability \(e^{-cK}\) after enlarging its constant.
The occupied native skew terms have norm
\(O(\sqrt{u-1}+T\sqrt b)\): \(P_0-I\) is skew of weight \(u-1\)
and \(Q_0\) has weight \(b\). On the unused positions the signed
coefficient has magnitude \(T\). Equations (7), (8), and the
conference perturbation \(\sqrt{(m-1)K}\) therefore give
\[
               \left\|S/\sqrt n-O_*\right\|=O(1/\log n),\qquad
                O_*=\bigoplus_i U_iF_iU_i^{\mathsf T}.             \tag{9}
\]
In this display the cell indicators include the chosen permutations.
For example the masked error divided by \(\sqrt n\) is
\(O(\sqrt{(1+u+b)/K})=O(v^{-1/4}+n^{-1/192})\), and the rounding
noise contributes \(O(v^{-1/2})\). The norm of the off-site term
divided by \(\sqrt n\) is \(O(T^{-1/2})\).
Each local signing is copied to its partner.

We may still prescribe any feasible pattern of row-sum residues
modulo four on each representative. The graph on the unused edges
has minimum degree \(K-u-b>K/2\), so it has a Hamilton path by
Dirac's theorem. On that path choose the edges to reverse so that
vertices requiring a change by two have odd degree in the selected
edges. This is possible for every even set of vertices, by successive
elimination along the path. It changes the local skew block by a
matrix with row and column sums of absolute values at most \(4T\),
of norm at most \(4T=o(\sqrt n/\log n)\). We shall use this freedom
after fixing the wing.

**The complementary wing on pairs of sites.** In the signed basis
\(e,J_1e\) on each pair, the projection onto the range of \(O_*\)
has the form \(P_0'\otimes I_2\): the partner sites use the same
cells and the sign on an orbit basis vector is uniform across its
\(K\) dyadic coordinates. On the quotient there are \(g/2\) sites,
\(d/2\) normalized cell indicators and \(\ell/2\) remaining dimensions.
Every cell size is comparable to \(v\); \(g/2=m(K/2)\) is a Hadamard
order. The [rectangular sign approximation](cubic_full_spectrum.md#a-rectangular-sign-matrix-for-the-complement-of-a-partition)
gives a real sign bank \(B_0\) and an isometry \(O_0\) onto
\(\ker P_0'\) with
\(\|B_0/\sqrt{g/2}-O_0\|=O(\log g/v^{1/4})=O(1/\log n)\).
Start in orbit coordinates with \(B_0\otimes R(1+i)\), where
\(R(a+bi)=\left(\begin{smallmatrix}a&b\\-b&a\end{smallmatrix}\right)\).
The wing divided by \(\sqrt g\) approximates the
isometry \(O_B=O_0\otimes(R(1+i)/\sqrt2)\) onto the complement
of the cell space. The following modification retains this estimate.

**The integer wing lattice.** Write \(G=g/2,\ h=\ell/2\) for the
numbers of Gaussian rows and columns and \(D=G-1-h\asymp d\) for
the surplus beyond one frozen row. In \(h\) distinct nonfrozen
Gaussian rows, change the imaginary coefficient sign in one block
each, using distinct columns. Place the selected rows in pairs in
each representative conference site; this is possible since \(h,K\)
are even and \(D\to\infty\). This need not permute \(B_0\): choose
the positions of the changes where required. The cost in norm is
at most two by disjointness of their block rows and columns.
Now, independently in each nonfrozen block, replace its Gaussian
entry with a random choice of itself or its negative with probability
\(\alpha=C\log g/D\), leaving it untouched otherwise. This keeps
the assigned parity of its two coefficients. Each possible scalar
sign has maximum atom \(1-\alpha/2\).

For clarity, subtract the frozen Gaussian row from each other row
and divide by two. The two real physical rows per Gaussian difference
are differences of corresponding physical components, hence in the
ordinary divided-difference lattice in orbit coordinates. Modulo
two the augmentation of each Gaussian difference is the sum of
its integer coefficients. It equals one exactly at the marked
positions, since the frozen entry on each column has equal signs.
These \(h\) rows therefore span the augmentation quotient. The
two physical components of a Gaussian row generate its multiples
by \(1,i\). In \(\mathbb F_2[i]\) the kernel of augmentation is
generated by \(1+i\) with square zero. Applying this nilpotence
once after lifting the augmented generators shows that the physical
rows span all of \(\mathbb F_2^\ell\).

At odd \(p\) the Gaussian algebra modulo \(p\) is a field or two
copies of \(\mathbb F_p\). In each field factor the two possible
values of each block project to distinct scalars: both \(1+i\)
and \(1-i\) are units there, as their norms are two. Translation
by the frozen value and division by two preserve distinctness.
Coordinates are independent across blocks. Thus, conditional on
a span of codimension \(j\) in that field, the next Gaussian row
fails to increase its rank with probability at most
\((1-\alpha/2)^j\), by conditioning on all nonpivot coordinates.
Full Gaussian span in every field factor gives full ordinary rank
modulo \(p\), by taking the two real component rows per generator.

Here are the estimates making the choice simultaneous at all
primes. Expose \(h+\lfloor D/2\rfloor\) rows first, including all
marked rows. Their ordinary rank at two supplies a nonzero integer
\(\ell\)-square minor \(\Delta\) with \(\log|\Delta|\le\ell\log\ell/2\).
Put \(j_0=\lfloor D/8\rfloor\). At a fixed odd prime and factor,
a first-group deficiency above \(j_0\) would require at least
\(f=\lfloor D/2\rfloor\) unsuccessful draws while codimension exceeds
\(j_0\). The probability is at most
\(g^f(1-\alpha/2)^{j_0f}\le e^{-cD\log g}\) for sufficiently
large \(C\). Take a union over the at most two factors of every
odd prime up to \(\exp(64\ell\log\ell/D)\); the exponent cost
is \(o(D\log g)\) since \(D^2\gg\ell\). Above this cutoff a
field-factor deficiency \(j\) causes ordinary deficiency at least
\(j\), hence \(p^j\mid\Delta\) by the Smith form, forcing
\(j<j_0\). Conditional on the first group, only
\(O(\ell\log\ell)\) prime divisors of \(\Delta\) remain. At each
factor the remaining independent rows have at least \(D/3\)
draws beyond the deficiency. The geometric delay estimate (2)
of the [saturated wing proof](cubic_saturated_wing.md#saturation-over-every-prime),
with failure parameter \(1-\alpha/2\), bounds the failure probability
by \(4\alpha^{-1}e^{-\alpha D/12}\). Increasing \(C\) makes the final
union bound tend to zero. Thus the ordinary divided differences
in the signed pair basis generate \(\mathbb Z^\ell\); the augmented
lattice remains full in physical coordinates as above.

The random reset has mean change of norm \(O(\alpha\sqrt g)\),
since the starting bank has norm \(O(\sqrt g)\) and the frozen
rows are unchanged. The independent centred block changes have
bounded norm and both rectangular variance parameters are
\(O(g\alpha)\). Matrix Bernstein gives a simultaneous choice with
\[
 \|\text{reset change}\|
       =O(\alpha\sqrt g+\sqrt{g\alpha\log g}+\log g)
       =o(\sqrt g/\log n).
\]
Both the saturation and norm events have probability tending to one.
Thus the physical wing \(B\), in the corresponding coordinates,
still satisfies \(\|B/\sqrt g-O_B\|=O(1/\log n)\).

**Physical parity and spectra.** In the first component of each
Gaussian row, the parity of its minus count is its number of marked
blocks modulo two. In its other component the parity differs by
\(h\bmod2=0\). Negating blocks during resets preserves these parities,
as does negating a physical row of even length on returning from
orbit coordinates. Consequently each conference site has even total
minus count in its wing rows. Prescribe \(s_i\equiv1+2w_i\bmod4\)
on each representative, in the notation of the preceding section.
The required set of parity changes is even. Use the Hamilton path
adjustment and copy it to the partner. The signed action on the
complete column labels squares to \(-I\), so the partner full top
rows have the same minus parity. This proves
\[
                  (n-1)I+S^2\equiv TBB^{\mathsf T}\pmod{4T}.
\]
The diagonal identity is exact. This change preserves (9).

Take the negative transpose as the bottom wing. For the corner
choose \(F=-I+H\) in signed pair coordinates, where \(H\) is skew
and Gaussian-linear. In each upper off-diagonal Gaussian block use
two independent uniform signs as its real and imaginary coefficients;
set the transposed block to its negative real transpose. On each
diagonal use right multiplication by \(i\) or \(-i\). Then \(F\)
consists of physical signs and can be chosen with
\(\|F\|=O(\sqrt\ell)\). The same two-net argument as for the native
noise applies: in a fixed real bilinear form each random sign has
a coefficient obtained by adding at most four distinct entry
coefficients with signs, and these groups of entries are disjoint.
Their squared sum is thus bounded by an absolute constant for unit
test vectors. The diagonal blocks also have bounded norm.

We can still change the sign of the imaginary coefficient on each
diagonal Gaussian block. Both bottom rows of a pair have the same
minus parity, since the signed permutation pairing them negates
\(n/2\) of the columns. Reversing their common diagonal-block
coefficient changes one entry in each row. Use these reversals to give
every bottom row the parity of the top rows. Their total operator
cost is at most two, since they act on disjoint pairs. The corresponding
column and row of any top label have opposite parity: the diagonal
fibre tile is symmetric, and the other \(n-T\) signs change on
transposition. For a bottom label the \(n-1\) off-diagonal signs change.
Thus all columns have the same parity as one another. Distinct rows
or columns with the same minus parity have even Hamming distance.
Since \(4\mid n\), their dot products are divisible by four, giving
both full Gram congruences. Each row is also exactly orthogonal to
its partner under the signed order-four action, since a real
skew-symmetric operator pairs every vector to zero with its image.
The same holds for columns.

On the constants and the border the physical square acts as
\[
 \begin{pmatrix}-I+S&\sqrt T B\\-\sqrt T B^{\mathsf T}&F\end{pmatrix}.
\]
Dividing by \(\sqrt n\), (9), the wing bound, \(Tg/n=1-\ell/n\),
and the corner estimate bound its operator distance by \(O(1/\log n)\)
from the orthogonal matrix with block rows
\((O_*,O_B)\) and \((-O_B^{\mathsf T},0)\).
Indeed \(O_*^{\mathsf T}O_*=O_*O_*^{\mathsf T}\) is the cell-space
projection and \(O_B\) maps isometrically onto its complement.
The \((T-1)g\) contrast directions retain both exact Gram identities.
This proves the assertions on \(X\). The bound for this wing controls
\(B/\sqrt g\) at precision \(O(1/\log n)\); it gives no strict
inequality \(T\|B\|^2<n-1\). Exact equality of the native Gram
equation remains to be obtained.

The [polynomial cubic width choice](reciprocal_paley_product_tuning.md#a-polynomial-choice-of-the-dyadic-fraction)
gives another rate for this same construction. With the least dyadic
\(v\ge n^{1/1000}\), the relative width errors in (7) are
\(O(n^{-2003/192000}+1/t+v/K+1/v)\), \(u/K=O(n^{-2003/192000})\),
and \(b/K=O(v^{-1/2})\). The flat-kernel error is
\(O((K/v)^{-1/10}\sqrt{\log n})=o(v^{-1/4})\).
Thus the local signing error in (9) is \(O(v^{-1/4})\) and the
rectangular wing error is \(O(v^{-1/4}\log n)\). The surplus still
satisfies \(D^2\gg\ell\), and the sparse Gaussian reset costs
\(o(\sqrt g\,v^{-1/4})\). These estimates give
\[
 \max_j|\sigma_j(X)/\sqrt n-1|=O(n^{-1/4096}),\qquad
 \#\{j:\sigma_j(X)\ne\sqrt n\}=O(n^{2/3+1/2000}).
\]
Using the unrounded exponent \(v^{-1/4}\log n\) in the operator bound
gives \(\|XX^{\mathsf T}-nI\|_F^2=O(n^{8/3}(\log n)^2)\), since the
exceptional dimension is \(O(n^{2/3}\sqrt v)\). The \(4T\) congruence
and the lattice conclusion still hold. [Finite integral checks of paired signings and Gaussian saturation](../tests/test_cubic_native_quaternion_symmetry.py)

### How close would force an exact completion?

For an exterior with the parity and lattice properties just proved, set
\[
   R=(n-1)I_g+S^2-TBB^{\mathsf T}.
\]
Its diagonal is zero and every entry is a multiple of \(4T\).
There are additional exact zeros. If the signed action on the \(g\)
labels is \(J\), then \(R\) is symmetric and commutes with \(J\).
Thus \(RJ\) is skew and \(e_i^{\mathsf T}RJ e_i=0\). This says that
the entry of \(R\) joining each label to its partner is zero. Indeed
the full top row Gram at positions \((i,a),(j,b)\) is
\(n\delta_{ij}\delta_{ab}-R_{ij}/T\), since the contrasts have their
exact Gram and a normalized constant has each coordinate \(1/\sqrt T\).
The same formula holds for the top column Gram. It proves the stated
orthogonality of every group of \(2T\) rows or columns.

If \(R_{ij}\ne0\), the principal matrix on indices \(i,j\) has
eigenvalues \(\pm |R_{ij}|\). By interlacing,
\(\lambda_{\min}(R)\le-4T\) and \(\lambda_{\max}(R)\ge4T\).
Thus either one-sided bound \(\lambda_{\min}(R)>-4T\) or
\(\lambda_{\max}(R)<4T\) would force \(R=0\). Equivalently it
suffices to make every off-diagonal entry smaller than \(4T\) in
absolute value. When \(R=0\), the native block and border determine
the rational corner, and the full reference lattice forces every
entry of that corner to be a sign. [Corner reconstruction](cubic_skew_wing.md#reconstructing-the-corner) · [Reference lattice criterion](skew_corner_lattice.md)

In particular, write \(Y\) for the rectangular matrix of all \(Tg\)
top rows, including their border. Its Gram has eigenvalue \(n\) on
the contrasts and equals \(nI-R\) on the constants. Therefore
\[
   \|Y\|_{\rm op}^2-n=\max(0,-\lambda_{\min}(R)).
\]
For any distribution supported on the permitted exteriors with the
parity and lattice properties, Markov's inequality now gives
\[
   \Pr(\text{the exterior completes to a Hadamard matrix})
   \ \ge\ 1-\frac{\mathbb E[\|Y\|_{\rm op}^2-n]}{4T}.
\]
The completion event here allows the corner to take its forced value.
It depends only on the top rows. An expected overshoot below \(4T\)
would prove existence at the chosen order.

For comparison, \(-R\) is the compression of \(XX^{\mathsf T}-nI\)
to the normalized constants on the top fibres. The polynomial bound
above gives \(\|R\|=O(n^{1-1/4096})\); at those widths
\(T\asymp n^{1/3-1/2000}\). This estimate leaves room for nonzero
residuals. The unresolved step is to choose signs giving \(R=0\),
or to obtain one of the strict one-sided bounds.
