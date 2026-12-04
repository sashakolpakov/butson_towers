# A full-degree theta coefficient on the \(p\)-neighbors of \(\mathbb Z^n\)

Fix \(4\mid n\) and an odd prime \(p\nmid n\). At integer Gram index
\(np^2I_n\), the [level-eight Fourier transform](theta_weil_kernel.md)
counts square odd integer matrices \(M\) with \(MM^{\mathsf T}=np^2I_n\),
each with a phase. Sort the terms by the rank of \(M\bmod p\).
The rank-zero term is a fixed scalar times the number of ordinary
Hadamard matrices of order \(n\). The rank-one term is nonzero for
every sufficiently large \(p\) at each fixed \(n\).

## The sign of each rank contribution

Write \(A_r(n,p)\) for the part of the transformed coefficient
\([np^2I_n]\Theta_{(\mathcal Ff_0)^{\otimes n^2}}\) at rank \(r\)
and \(B_r(n,p)\) for the number of odd matrices in that part. With the
integer Gram convention of the level-eight series,
\[
 A_r(n,p)=\kappa_n B_r(n,p),\qquad
 \kappa_n=(-1)^{n/4}2^{-n^2/2-1}.
\]
Indeed \((\mathcal Ff_0)(x)=2^{-1/2}\exp(-\pi i x/4)\) at every odd
integer and vanishes at the even integers. Independent column sign
changes preserve the rank and both Gram matrices. Averaging the phase
over these changes gives \(\prod_j\cos(\pi s_j/4)\), where \(s_j\)
is the \(j\)-th column sum. Distinct columns are orthogonal. Replacing
their entries modulo four by signs shows that their Hamming distance
is even, since \(4\mid n\). Hence all \(s_j\) agree modulo four.
Changing the sign of one row exchanges the common residues zero and two.
Half of the matrices are in the zero sector. There
\[
 \prod_j\cos(\pi s_j/4)=(-1)^{\sum_j(s_j/4)^2}=(-1)^{n/4},
 \qquad \sum_j s_j^2=n^2p^2 .
\]
In the other sector the product vanishes. This gives the formula
for every \(r\), so the unfiltered coefficient has the same sign
whenever one of its parts is nonzero.

At rank zero, \(M=pH\) with \(H\) odd and \(HH^{\mathsf T}=nI_n\).
All \(n\) squares in each row must equal one. Thus
\(B_0(n,p)=h_n\), the number of ordered, labeled real Hadamard arrays.

## Rank one and a single neighbor

Put \(I=\mathbb Z^n\) with its ordinary inner product. A \(p\)-neighbor
\(L\) of \(I\) is an integral lattice for which \(L\cap I\) has index
\(p\) in each lattice. Let \(r(L)\) count ordered orthogonal \(n\)-tuples
of characteristic vectors of squared norm \(n\). A vector \(x\in L\)
is characteristic if \(x\cdot z\equiv z\cdot z\bmod2\) for every
\(z\in L\). Since \(L\otimes\mathbb Z_2=I\otimes\mathbb Z_2\), this
means precisely that every coordinate of \(x\) is odd in \(\mathbb Z_2\).

There is an exact counting identity
\[
                 B_1(n,p)=\sum_{L\text{ a }p\text{-neighbor of }I}r(L).
\]
For a rank-one matrix \(M\), take a row \(m\) nonzero modulo \(p\) and
let \(\ell\) be the line it spans there. The row has squared norm
\(np^2\). The neighbor belonging to \(\ell\) is
\[
 I_\ell+\mathbb Z(m/p),\qquad I_\ell=\{z\in I:z\cdot m\equiv0\bmod p\}.
\]
Every row of \(M\) is \(k m+pz\) for some \(k\in\mathbb Z\), \(z\in I\).
Taking its inner product with \(m\) gives \(z\in I_\ell\), since both
the inner product and \(m\cdot m\) are divisible by \(p^2\). The rows
of \(M/p\) therefore form a characteristic frame in this neighbor.
Conversely, if \(X\) is a frame counted by \(r(L)\), then \(pX\) is
odd and integral because \(pL\subset I\). The rows of \(X\) span
\(L\otimes\mathbb Z_p\), since their Gram determinant \(n^n\) is a
\(p\)-adic unit. The image of \(pL\) in \(I/pI\) is the line of
the neighbor, so \(pX\bmod p\) has rank exactly one and determines
\(L\). [Chenevier, formulas (1.2) and (1.3)](https://arxiv.org/pdf/2104.06846#page=3)

The same identity holds with the level-eight weights on the frames
\(X=M/p\). Evaluating the phases at \(X\bmod8\) replaces each eighth
root of unity in the sum at \(M\) by its \(p^{-1}\)-th power modulo
eight. This Galois automorphism fixes the total \(A_1(n,p)\), since
both the common factor \(2^{-n^2/2}\) and the signed sum are rational.

## Why the genus average is positive

Let \(\mathcal G\) be the finite set of isometry classes in the genus
of \(I\), and set
\[
 \mu_n=\frac{\sum_{L\in\mathcal G}r(L)/|O(L)|}
             {\sum_{L\in\mathcal G}1/|O(L)|}.
\]
Choose an odd prime \(q\nmid n\). The [rational frame theorem](odd_denominator_frames.md)
gives \(YY^{\mathsf T}=nI_n\) with entries in \(\mathbb Z[1/q]\)
that are odd at two. For \(n=2^s4m\), \(m\) odd, the construction
tensors its order-\(4m\) frame with the Sylvester matrix of order \(2^s\),
whose entries preserve oddness. At \(q\) take the \(\mathbb Z_q\)-lattice
spanned by the rows of \(Y\), and at every other prime take the
standard lattice. At the odd prime \(q\) this lattice has Gram \(nI_n\),
which is unimodular with square determinant and therefore isometric
to \(I\otimes\mathbb Z_q\). Intersecting these local lattices inside
\(\mathbb Q^n\) gives a lattice in \(\mathcal G\). It contains every
row of \(Y\), and the rows are characteristic by their coordinates at
two. Consequently \(\mu_n>0\).

Write \(d_p\) for the number of \(p\)-neighbors of \(I\). To see that
its genus is a single spinor genus, apply Chenevier's Corollary 7.12
with the saturated subgroup \(A=0\) in the odd unimodular lattice \(I\).
The discriminant group is trivial, so the inertial genus is the
ordinary genus, and the required inequality is \(0\le n-3\).
Theorem A gives the frequency of each class among the neighbors.
Summing over the finite genus at fixed \(n\) gives
\[
 \frac{A_1(n,p)}{\kappa_n d_p}
   =\mu_n+
   \begin{cases}
       O_n(p^{-1}),& n>4,\\
       O(p^{-1/2}),& n=4 .
   \end{cases}
\]
Here \(p\) tends to infinity through odd primes prime to \(n\).
Thus the orthogonal \(p\)-neighbor Hecke average at Gram \(nI_n\)
has positive characteristic-frame mass in full degree. On the
standard lattice this gives \(M/p\) with exact Gram \(nI_n\) and
one line of denominators modulo \(p\). The ordinary matrix count
is the separate term \(A_0(n,p)/\kappa_n=h_n\), whose positivity
at every admissible order remains open. [Chenevier, Theorem A](https://arxiv.org/pdf/2104.06846#page=4) · [Corollary 7.12](https://arxiv.org/pdf/2104.06846#page=35)

## Which contributing lines give ordinary matrices?

Write \(\ell=\langle v\rangle\subset\mathbb F_p^n\), let \(J\) be the
support of \(v\), and let \(u(\ell)\) count pairs of opposite unit
vectors in the neighbor \(L_\ell\). This number can be computed from
the residues of \(v\) alone. For \(1\le a\le(p-1)/2\), let \(b_j(a)\)
be the representative of \(av_j\) between \(-(p-1)/2\) and
\((p-1)/2\), and put \(N_a=\sum_j b_j(a)^2\). Isotropy gives
\(p\mid N_a\). Then
\[
 u(\ell)=n-|J|+
 \sum_{a=1}^{(p-1)/2}
 [t^{\,p-N_a/p}]\prod_{j\in J}(1+t^{\,p-2|b_j(a)|}).
\]
A negative exponent contributes zero.

To prove the formula, choose an integral lift \(v'\) of \(v\) with
\(p^2\mid v'\cdot v'\). Such a lift exists since \(2v\ne0\bmod p\):
adding \(pz\) changes the squared norm by \(2pv'\cdot z\bmod p^2\).
The units in \(L_\ell\cap I\) are precisely the pairs \(\pm e_j\)
for \(j\notin J\). Every other unit is \(w/p\) with \(w\bmod p=av\)
nonzero and \(w\cdot w=p^2\). Conversely these two conditions put
\(w/p\) in \(L_\ell\). Indeed write \(w=av'+pz\). Reduction of its
squared norm modulo \(p^2\) gives \(z\cdot v'\equiv0\bmod p\), as
required by the neighbor formula.

For a nonzero residue vector, \(|w_j|<p\) in every coordinate, since
equality would use the whole squared norm and give zero residue vector.
Thus \(w_j=0\) off \(J\). On \(J\) there are just two possible lifts,
\(b_j\) and \(b_j-p\,\mathrm{sgn}(b_j)\). Taking the second adds
\(p(p-2|b_j|)\) to \(N_a\). The coefficient counts the choices that
use exactly the remaining squared norm. Taking half the nonzero
scalars counts each opposite pair once.

Distinct unit lines of an integral positive definite lattice are
orthogonal, since their inner product is an integer of absolute value
less than one. Hence \(u(\ell)\le n\), with equality precisely when
the neighbor is isometric to \(I\): \(n\) orthogonal units span a
sublattice of determinant one in a unimodular lattice. Given a
contributing frame \(X=M/p\) and a unit \(w/p\), all
\(M_{i*}\cdot w/p^2\) are odd integers by the characteristic condition.
Their squares sum to \(n\) by \(X^{\mathsf T}X=nI\), so every one is a
sign. Each unit line thus supplies a column of \(n\) signs. If
\(u(\ell)=n\), the \(n\) columns have Gram \(nI\) and give the
desired ordinary Hadamard matrix. The [exact implementation](../code/theta_neighbor.py)
retains the subsets realizing each coefficient to recover the columns.

Let \(d_p^{\rm std}\) count the lines with \(u(\ell)=n\). Then
\[
       \sum_{\ell:\,u(\ell)=n} r(L_\ell)=d_p^{\rm std}\,h_n .
\]
Indeed an isometry \(L_\ell\simeq I\) takes each ordered characteristic
frame of norm \(n\) to an ordered Hadamard matrix, bijectively. Moreover
\(d_p^{\rm std}>0\) for every odd prime \(p\): take integral \(z\)
with \(z\cdot z=p\) by Lagrange's four-square theorem, padding with
zeros. The reflection \(S=I-2zz^{\mathsf T}/p\) sends \(I\) to an
isometric neighbor. Since \(z\not\equiv0\bmod p\), \(Sx\) is integral
for \(x\in I\) precisely when \(z\cdot x\equiv0\bmod p\), an
index-\(p\) condition. The other index is also \(p\) because \(S\)
is an involution. Thus both the set of standard neighbors and the
set carrying a frame are nonempty at all sufficiently large \(p\).
The displayed sum singles out their intersection. The genus average
above does not establish its positivity.

## A single denominator line with all sign residues prescribed

Fix \(4\mid n\) and a sign array \(A\). Suppose an odd prime \(q\nmid n\)
and a matrix \(Y\) over \(\mathbb Z[1/q]\) satisfy
\(YY^{\mathsf T}=nI_n\) and \(Y\equiv A\bmod4\) entry by entry.
Then for every sufficiently large prime \(p\nmid 2n\) there is an
integer matrix \(M\) such that
\[
 MM^{\mathsf T}=np^2I_n,\qquad M\equiv pA\pmod4,\qquad
                    \operatorname{rank}_{\mathbb F_p}(M\bmod p)=1 .
\]
In particular this holds for **each** array in the dephased
function-field image at \(n=4m\ge12\) with \(m\) odd, by the
[rational residue lift](theta_residue_lift.md). At fixed \(n\) one
can take a common threshold for all arrays in this finite image.

To keep the residues, at two use the subgroup \(K_2\subset O(\mathbb Z_2^n)\)
fixing each all-odd vector modulo four. This subgroup is open because it
contains the principal congruence subgroup modulo four. Use
\(K_\ell=O(\mathbb Z_\ell^n)\) at odd primes and put
\(K=\prod_\ell K_\ell\). A class at this level records a lattice and a
dyadic identification with \(\mathbb Z_2^n\) up to
\(K_2\). Isometries of these marked objects preserve the specified
residue of each odd vector.

The marked genus has a single spinor genus. For every odd prime \(p\)
take \(z\in I\) with \(z\cdot z=p\) by four squares. Let \(R_z\)
be its reflection and \(D_z\) the diagonal sign change on the odd
coordinates of \(z\). For every all-odd \(x\in\mathbb Z_2^n\), the scalar
\(x\cdot z\) is odd, so
\[
 R_zx=x-2z(z\cdot x)/p\equiv x-2z\pmod4 .
\]
Consequently \(D_zR_z\) fixes \(x\bmod4\). This rational isometry
is integral away from \(p\) and carries \(I\) to a \(p\)-neighbor,
as in the reflection argument above. The neighbor with the unchanged
dyadic marking thus has the same marked isometry class as \(I\).
By Chenevier's rule (R2) its spinor displacement \(\delta_p\) is
trivial. Every element of the spinor-norm quotient \(S_1(K)\) occurs
as \(\delta_p\) for some odd prime, so \(S_1(K)=1\). The determinant
quotient is trivial as well. Each odd local group contains both
determinants, and a rational reflection supplies the remaining
diagonal sign. The exact sequence for these quotients gives \(S(K)=1\).
[Chenevier, (3.3)–(3.5)](https://arxiv.org/pdf/2104.06846#page=12) ·
[Rule (R2), Theorem 5.9 and Remark 5.11](https://arxiv.org/pdf/2104.06846#page=21)

Take the lattice \(L_*\) built above from the rows of \(Y\), with its
standard dyadic marking. This defines a class \(y\) at level \(K\)
carrying a frame of residue \(A\). Theorem 5.9 applies to the definite
rational space of dimension \(n>2\). With trivial spinor quotient it
gives, for the standard marked class \(x\),
\[
 \frac{N_p(x,y)}{d_p}\ \longrightarrow\
   \frac{1/|\operatorname{Aut}(y)|}
        {\sum_{z\in X(K)}1/|\operatorname{Aut}(z)|}>0 ,
\]
where \(X(K)\) denotes the finite set of marked isometry classes.
Transporting \(Y\) into any of those neighbors gives a frame \(X\)
with \(X\equiv A\bmod4\). The rank-one bijection gives \(M=pX\).
Write \(B_{1,A}(n,p)\) for the number of these numerators and \(r_A(z)\)
for the number of frames of this residue in the marked class \(z\).
The bijection gives \(B_{1,A}(n,p)=\sum_{z\in X(K)}N_p(x,z)r_A(z)\).
Thus \(B_{1,A}(n,p)/d_p\) tends to the mass-weighted mean of \(r_A\),
strictly positive since \(r_A(y)>0\).

If \(A\) is dephased, its all-plus row forces every row sum of \(M\)
to be divisible by four, by orthogonality modulo four. Each matrix
in this residue class then has the same level-eight Fourier weight
\((-1)^{n/4}2^{-n^2/2}\), so the signed rank-one contribution is
nonzero as well. The rank-zero count with the same residue equals
\(\mathbf 1_{\{AA^{\mathsf T}=nI_n\}}\), because division by \(p\)
gives a sign matrix and its residue modulo four specifies it entry
by entry.

For \(n=4m\ge12\) with \(m\) odd, let \(\mathcal A_n\) be the set of
distinct dephased arrays in the function-field image. Their common
limiting mass is
\[
 \lim_{p\to\infty}\frac{B_{1,A}(n,p)}{d_p}
              =\frac{\mu_n}{2^{2n-1}|\mathcal A_n|}
                 \qquad(A\in\mathcal A_n).
\]
Indeed \(O(\mathbb Z_2^n)\) preserves the set of all-odd residue
vectors, since these are the reductions of the characteristic vectors.
The kernel of that permutation action is \(K_2\). Changing the dyadic
marking by any \(h\in O(\mathbb Z_2^n)\) therefore permutes \(X(K)\)
and preserves the orders of the automorphism groups. In the new
marking, the residues of the frame vectors are transformed by
\(h^{-1}\). Individual row sign changes also act bijectively on
ordered frames.

The [reflection lift](theta_residue_lift.md) takes any dephased source
array to any other by rational orthogonal transformations with odd
denominators and by row and column sign changes. Each transformation
on columns lies in \(O(\mathbb Z_2^n)\), so its action on the residues
depends only on the given array. The dephasing signs can likewise be
chosen once for that array. The mass means of the two functions
\(r_A\) are therefore equal. Finally, effective row and column sign
changes give \(2^{2n-1}\) choices, exactly one dephased, on every
rank-one numerator. Its dephased residue lies in \(\mathcal A_n\).
Summing \(B_{1,A}(n,p)\) over this set gives \(2^{1-2n}B_1(n,p)\).
The unmarked limit above determines the common value.

## Removing the common contribution

Fix \(n=4m\ge12\) with \(m\) odd, and distinguish a nonbase row of
the dephased array. For uniform \(A\in\mathcal A_n\) let \(\beta_n\)
be the probability that this row sums to zero. Write its sign
exponent as the even binary word with last coordinate zero. It is
uniform on the nonsingular vectors of
\(\mathbf1^\perp/\langle\mathbf1\rangle\) by Witt's extension theorem.
Nonsingularity means weight \(2\bmod4\), so
\[
 \beta_n=\frac{\binom{n-1}{n/2}}
                 {\sum_{j\equiv2\bmod4}\binom{n-1}{j}}
         =\frac{\binom{n-1}{n/2}}{2^{n-3}+2^{n/2-2}} .
\]
The sum follows by the fourth-roots-of-unity filter. It includes the
weight-two words, so \(0<\beta_n<1\). [Finite quadratic space and its action](normalized_theta_kernels.md#the-binary-orthogonal-group)

Give the coset of \(A\) the explicit signed weight
\(f_n(A)=\mathbf1_{\{\text{distinguished row sums to zero}\}}-\beta_n\).
This is a test on a single row, independent of Hadamard existence.
Its full-degree contribution at ranks zero and one satisfies
\[
 \sum_A f_n(A)B_{0,A}(n,p)
      =(1-\beta_n)\frac{h_n}{2^{2n-1}},\qquad
 \frac1{d_p}\sum_A f_n(A)B_{1,A}(n,p)=O_n(1/p).
\]
The first equality uses the all-plus base row of every dephased
Hadamard matrix. The second uses the equality of the limiting
masses and the error term of Theorem 5.9 for \(n>4\), summed over
the finite source at fixed \(n\). Thus a prescribed change in the
theta test removes the common main term and keeps a positive
multiple of the ordinary count. The remaining estimate is two-sided;
it gives no positive lower bound for \(h_n\).

## How often are prescribed rows already orthogonal?

Take the base row and \(k\) fixed nonbase rows, where \(k\) is even.
Let \(r=k+1\), \(s=\binom r2\) and \(d=n-2\). For \(r=O(n^{1/3})\)
the number \(T\) of possible ordered images of the \(k\) binary
vectors in the source orthogonal group satisfies
\[
                    T=(1+o(1))\,2^{k(d-1)-\binom k2}.
\]
Indeed, after \(j<k\) independent vectors the next satisfies \(j\)
independent polar-pairing conditions and one quadratic condition.
The affine space allowed by the former has dimension \(d-j\) and its
direction space has polar rank at least \(d-2j\). The absolute value
of the quadratic character sum on it is at most \(2^{d/2}\):
squaring the sum and summing first over translations kills every
direction outside the polar radical, whose dimension is at most \(j\).
Thus there are \(2^{d-j-1}+O(2^{d/2}+2^j)\) choices after removing
the span of the existing vectors. All choices extend by Witt's
theorem. The sum of the relative error bounds is
\(O(k\,2^{k-d/2}+k\,2^{2k-d})=o(1)\), giving the stated product.

Let \(N_{r,n}\) count all ordered \(r\)-by-\(n\) ordinary partial
Hadamard matrices. Every such matrix, after dephasing, is a feasible
source prefix here. Its nonbase exponent vectors have the prescribed
quadratic values and polar Gram \(I+J\), which is nonsingular since
\(k\) is even. Witt's theorem gives an extension to the source
group with the same number of extensions for every prefix. The row
and column sign orbit has \(2^{n+k}\) members. Consequently the
probability of ordinary orthogonality of these \(r\) sign rows is
exactly \(N_{r,n}/(2^{n+k}T)\).

When \(r\to\infty\) and \(n/r^3\to\infty\), Davis's count gives
\(N_{r,n}\sim 2^{rn+2s-r+1}(2\pi n)^{-s/2}\). Substitution gives
the asymptotic probability
\[
                    (1+o(1))\left(\frac8{\sqrt{2\pi n}}\right)^s .
\]
For \(r\sim c n^{1/3}\) with a sufficiently small fixed \(c>0\),
his Theorem 1.1 bounds the count by a constant times the same
expression for \(N_{r,n}\). An ordinary square matrix must pass
these \(s\) tests. Its probability among uniform distinct source
arrays is therefore at most \(\exp(-c' n^{2/3}\log n)\) for some
absolute \(c'>0\). [Davis, Theorem 1.1](https://arxiv.org/html/2603.30013v1#S1)

The same calculation supplies weights for a kernel testing several
rows. Put \(\beta_{n,k}=N_{r,n}/(2^{n+k}T)\) and subtract it from
the indicator that these \(r\) rows are mutually orthogonal. The
rank-one mean again vanishes. At rank zero the resulting coefficient
is exactly \((1-\beta_{n,k})h_n/2^{2n-1}\). With \(r\sim c n^{1/3}\),
the factor \(1-\beta_{n,k}\) differs from one by at most
\(\exp(-c' n^{2/3}\log n)\). This removes the genus main term without
requiring the value of \(h_n\) to choose the weights. The fixed-\(n\)
bound for the rank-one remainder still gives only an absolute error.

The same exponential upper bound holds for the limiting probability
that a uniformly chosen rank-one numerator has Hadamard sign residues,
with the auxiliary prime tending to infinity **first** at fixed \(n\). The two
function-field curves can assign different numbers of parameters to
the distinct arrays. Recovery by changing the lattice basis instead
uses the [unit-vector moments of the framed lattice](theta_framed_mass.md).
