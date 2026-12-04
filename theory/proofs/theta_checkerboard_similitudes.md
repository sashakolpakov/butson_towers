# A difference of two ordinary theta coefficients

At every order \(n=4m\), the labeled Hadamard count equals the
difference of two counts of lattice similarities of multiplier \(m\).
The first count preserves the checkerboard lattice and its dual, and
the second preserves \(\mathbb Z^n\). At odd multiplier the dual
condition is automatic. At even multiplier it is a single level-two
condition on the first theta coefficient, as proved in the last section.

First take \(m\) odd, and let \(I=\mathbb Z^n\) and
\(D=\{x\in I:\sum x_i\equiv0\bmod2\}\). For a positive odd integer \(u\)
write
\[
 \operatorname{Sim}_u(L)=\{g\in M_n(\mathbb Q):g^{\mathsf T}g=uI_n,\
                                      gL\subset L\},\qquad
 S_u(L)=|\operatorname{Sim}_u(L)|.
\]
For a general integral lattice take matrices in its rational quadratic
space. In a fixed basis of \(L\) of Gram \(G_L\), \(S_u(L)\) is the
coefficient at \(uG_L\) in its ordinary degree-\(n\) theta series, in
the convention that indexes terms by their integer Gram. Let \(h_n\)
count all ordered, labeled real Hadamard matrices of order \(n\). Then
\[
 S_u(D)-S_u(I)=0\quad(0<u<m,\ u\ {\rm odd}),\qquad
                         S_m(D)-S_m(I)=h_n .
\]

Indeed \(2e_i\in D\) puts every column of a map in \(\operatorname{Sim}_u(D)\)
in \(\tfrac12 I\). At two, \(g\) acts bijectively on \(D_2\), since its
determinant has odd absolute value \(u^{n/2}\). It also preserves the
dual \(D_2^\vee\), by \(g^{\mathsf T}g=uI_n\). This dual consists of
the integral-coordinate vectors and the vectors all of whose coordinates
are \(1/2\bmod\mathbb Z_2\). Since \(e_i\in D_2^\vee\), each column is
entirely integral or entirely half-integral. The differences \(e_i-e_j\in D\)
force all columns to have the same type. Conversely, every
\(g\in\operatorname{Sim}_u(I)\) preserves \(D\), since each column
has odd coordinate sum by its odd squared norm.

In the half-integral case put \(M=2g\). Each entry is an odd integer
and each column of \(M\) has squared norm \(4u\ge n\). At \(4u=n\),
all entries are signs. Conversely, any odd integer square matrix \(M\)
of Gram \(4uI_n\) gives a similarity \(M/2\) of \(D\). Its column sums
are even and all agree modulo four. To see this, replace entries by
their sign representatives modulo four. Orthogonality modulo four
and \(4\mid n\) make the Hamming distance between distinct columns
even. Thus \(M(e_i\pm e_j)/2\) has integer entries and even coordinate
sum, and these roots generate \(D\). This proves the two identities
and identifies the nonnegative difference at every odd multiplier.
The identification uses all ordinary sign matrices and fixes no border.
The related description by frames of \(D_n^+\) concerns a unimodular
overlattice. [Frame description and references](orthogonal_lattice_sampling.md)

## The kernel on the function-field source

Assume \(n\ge12\). Let \(\mathcal A_n\) be the distinct dephased arrays
produced by the [characteristic-two source](normalized_theta_kernels.md).
For an array \(A\) define \(K_A(u)\) to be the number of similarities
of \(D\) at multiplier \(u\) for which \(2g\equiv A\pmod4\). At **every**
positive odd multiplier there is an identity
\[
        S_u(D)-S_u(I)=2^{2n-1}\sum_{A\in\mathcal A_n}K_A(u).
\]
This sum uses arrays once each. Different function-field parameters
can give the same array.

To see why all the half-integral contributions occur in this source,
write \(2g=M=A+4E\) with \(A\) the entrywise sign representative.
The squared norm of each row gives
\(\sum_j E_{ij}\equiv (u-m)/2\pmod2\). The row sum on the left has
the same parity for every row. In any off-diagonal row inner product
the two mixed terms therefore add to zero modulo eight. All the row
inner products of \(A\) off the diagonal are divisible by eight.
The binary source characterization puts its dephased array in
\(\mathcal A_n\). Multiplying rows and columns by signs preserves
\(D\) and acts freely after quotienting by the common pair of minus
identities, since every entry of \(M\) is nonzero. Each dephased
residue thus accounts for exactly the factor displayed above.

This is an additive-character kernel in an integer theta coefficient.
For \(i=\sqrt{-1}\) and entrywise pairing \(\langle\ ,\ \rangle\),
finite Fourier inversion gives
\[
 K_A(u)=4^{-n^2}\!
       \sum_{T\in M_n(\mathbb Z/4)}
       i^{-\langle T,A\rangle}
       \sum_{g\in\operatorname{Sim}_u(D)}i^{\langle T,2g\rangle}.
\]
In the inner sum write \(g=YU^{-1}\), with \(U\) a basis matrix for
\(D\) and \(Y\) a tuple of columns in \(D\) of Gram \(uG_D\).
Since \(2U^{-1}\) is integral, the character is a well-defined
finite-level weight even before the Gram coefficient is taken.
At the boundary \(u=m\), \(K_A(m)\) is exactly 1 if \(A\) is an
ordinary Hadamard matrix and 0 otherwise. This realizes the proposed
transfer at the level of individual coefficients. Nonvanishing
for some source array at every sufficiently large order requires
an additional estimate.

## A fourth-moment lower bound

Give \(\operatorname{Sim}_m(D)\) the uniform measure. This finite set
is nonempty by four squares, applied in quaternion blocks. Put
\[
                       F(g)=\frac{1}{nm}\sum_{i,j}g_{ij}^4 .
\]
On integer similarities \(F(g)\ge1\), since \(x^4\ge x^2\) for every
integer \(x\), and the squared entries sum to \(nm\). On half-integral
similarities \(F(g)=1/4\), since every entry is a half-sign. Therefore
\[
        \frac{h_n}{S_m(D)}
           \ \ge\ \max\left(0,\frac43(1-\mathbb E F(g))\right).
\]
The sum in the expectation is a polynomially weighted theta coefficient
of \(D\) at \(mG_D\). In a basis matrix \(U\) for \(D\), an ordered
tuple with column matrix \(Y\) of Gram \(mG_D\) corresponds to
\(g=YU^{-1}\), giving the polynomial explicitly.

A real similarity \(\sqrt m\,R\), with \(R\) Haar-distributed on
\(O(n)\), has \(\mathbb E F=3m/(n+2)\) by the fourth moment
\(3/[n(n+2)]\) of a coordinate of a uniform unit vector. Thus at the
arithmetic shell it would suffice to bound
\[
                \mathbb E F-3m/(n+2)<(m+2)/(4m+2).
\]
In the more usual normalization for angular equidistribution put
\[
 \phi(R)=\frac{\sum_{ij}R_{ij}^4-3n/(n+2)}{n(n-1)/(n+2)} .
\]
This centered fourth harmonic has value one at the identity. In fact
\(\sum_i x_i^4-3\|x\|^4/(n+2)\) is harmonic by taking its Laplacian,
and summing it on the columns gives the numerator of \(\phi\).
The sufficient bound is
\(\mathbb E\phi(g/\sqrt m)<(m+2)/[m(4m-1)]\), of order \(1/n\).
The real Haar calculation determines the reference value. A one-sided
estimate at this accuracy for the actual arithmetic shell at multiplier
\(m=n/4\) remains open.

## An exact test in one coordinate

Let \(X=g_{11}\) and \(s=\lfloor\sqrt m\rfloor\). At the boundary
multiplier, integral similarities have \(X\in\{-s,\ldots,s\}\).
On a half-integral similarity every entry is \(\pm1/2\). This gives
two ways to select exactly the ordinary count by a single theta
weight:
\[
 \frac{h_n}{S_m(D)}
   =\mathbb E\,\sin^2(\pi X)
   =\mathbb E\prod_{j=0}^s\frac{X^2-j^2}{1/4-j^2}.
\]
The polynomial has degree \(2s+2\). Each factor removes one squared
integer value while preserving the target. This is the smallest degree
for univariate interpolation with these specified values. Indeed every
integer \(j\) with \(j^2\le m\) occurs for \(n\ge12\). On eight
coordinates use the integral block
\(\left(\begin{smallmatrix}jI_4&B\\-B^{\mathsf T}&jI_4\end{smallmatrix}\right)\),
where \(B\) is quaternion multiplication of norm \(m-j^2\), and fill
the other coordinates with quaternion blocks of norm \(m\). A polynomial
of degree at most \(2s+1\) vanishing on all those integers is a scalar
multiple of the odd product \(\prod_{j=-s}^s(X-j)\), so cannot take the
value 1 at both half-points. The interpolation imposes these values
irrespective of whether a half-integral similarity exists.

A simpler sufficient inequality uses the first absolute moment. By
signed permutation symmetry \(\mathbb E X^2=m/n=1/4\). For integer
\(X\) one has \(|X|\le X^2\), while for half-signs
\(|X|-X^2=1/4\). Consequently
\[
            \frac{h_n}{S_m(D)}\ge 4\mathbb E|X|-1.
\]
This asks for a one-sided inequality in the actual finite
distribution. The continuous orthogonal group cannot model every
moment at this scale. For instance, with \(Y=X^2\), the polynomial
\(Y(Y-1/4)(Y-1)(Y-4)\) is nonnegative everywhere on the arithmetic
support. For a Haar-distributed real similarity at multiplier
\(m=n/4\) its expectation tends to \(-11/128\), obtained from
\(\mathbb E X^{2j}=m^j(2j-1)!!/[n(n+2)\cdots(n+2j-2)]\).
A bound for a particular theta weight must allow this discrepancy.

## The three discriminant classes

The nonzero classes of \(D^\vee/D\) are the vector class \(v=e_1+D\)
and the two half-integral classes
\(\frac12\mathbf1+D,\frac12\mathbf1+e_1+D\).
They all have quadratic value \(1/2\bmod\mathbb Z\) because \(m\) is
odd. An odd-multiplier similarity acts by a permutation of these
three classes. Its global action on \(D^\vee\) follows from the
dyadic calculation and \(D^\vee_\ell=D_\ell\) at every odd prime.
Let \(\rho(g)\in S_3\) denote this permutation. The integer maps
are precisely those for which \(\rho(g)v=v\).

Write \(a_u=S_u(I)\) and \(b_u=S_u(D)-S_u(I)\), and suppose \(n\ge12\).
The integral automorphisms of \(D\) are the signed coordinate
permutations. One proof is to apply the column dichotomy with
\(u=1<m\), then use the orthonormality of the integral columns.
Their discriminant image is the order-two stabilizer of \(v\),
since negating one coordinate exchanges the two half-integral
classes. Multiplication on the left and the right by these
automorphisms gives equal counts on each double coset in \(S_3\).
The identity and the transposition fixing \(v\) each occur \(a_u/2\)
times. Each of the other four permutations occurs \(b_u/4\) times.
Thus, for the two-dimensional standard character \(\chi\) of \(S_3\),
\[
          b_u=\frac{2}{3}\left(S_u(D)-
                     \sum_{g\in\operatorname{Sim}_u(D)}\chi(\rho(g))\right).
\]
In particular, both genuine three-cycles occur at the first multiplier
where a vector class moves. The ordinary sign character of \(S_3\) sums
to zero at every multiplier, including those below \(m\).

Proper similarities give the same test. An ordinary transposition of
two coordinate positions has determinant \(-1\) and acts trivially
on the discriminant. Multiplying by it pairs the two determinant
signs in every fiber of \(\rho\). The existence of a proper similarity
by itself places no restriction on which multiplier first moves \(v\).
For example, left multiplication by an integral quaternion of norm
\(u\), repeated in four-dimensional blocks, gives a proper integral
similarity at every positive \(u\) by the four-square theorem.

## Products and the first possible multiplier

Put \(w=|O(D)|\), \(\alpha_u=a_u/w,\ \beta_u=b_u/w\).
For relatively prime positive odd \(u,v'\), products of similarities
inside \(D\) give the bounds
\[
\begin{aligned}
 \alpha_{uv'} &\ge \alpha_u\alpha_{v'}+\tfrac12\beta_u\beta_{v'},\\
 \beta_{uv'} &\ge \alpha_u\beta_{v'}+\beta_u\alpha_{v'}
                                   +\tfrac12\beta_u\beta_{v'}.
\end{aligned}
\]
For \(g=g_1g_2\) in this product, \(g_1D\) is determined by \(gD\)
and \(u\). Locally it equals \(gD\) at primes dividing \(u\), because
\(g_2\) is invertible there, and equals \(D\) elsewhere. Two such
factorizations consequently differ by precisely the choice of an
automorphism between the factors. Each product is counted \(w\) times
as an ordered pair. Among pairs where both factors move the vector
class, exactly half of the products fix it, by the double-coset counts.
The displayed right sides count the products that admit this
factorization. Other similarities can pass through a different
intermediate lattice class.

At any odd multipliers, multiplication by a fixed integral similarity
preserves the property of moving the vector class. Thus every odd
multiple of a multiplier with \(b_u>0\) also has positive difference.
At the target multiplier \(m\), every factor of smaller positive odd
multiplier that preserves \(D\) is integral. Even factors with a
common prime divisor cannot produce the first nonintegral map as a
product inside \(D\). A factorization argument at this first shell
must account for other intermediate lattices if it uses smaller
multipliers.

Here is a uniform upper bound on how long it takes to leave the vector
class. For odd \(m\) let \(\sigma_n\) be the smallest positive odd
\(u\) with \(b_u>0\). Then
\[
                  m\le \sigma_n\le (m^2+3)/4 .
\]
Choose four integers \(x_i\) as equal as possible with sum \(-m\).
Their squared norm is \((m^2+3)/4\), as is seen by writing \(m=4s+1\)
or \(4s+3\). Identify \(x\) and \(e=(1,1,1,1)\) with quaternions,
and let \(L_x,L_e\) be their left multiplication matrices in the basis
\(1,i,j,k\). With \(J_m\) the all-ones matrix, set
\[
                     M=2L_x\otimes I_m+L_e\otimes J_m .
\]
Every entry of \(L_e\) is a sign, so \(M\) is odd. On the constant
vectors in the second factor, \(M\) acts by \(L_{2x+me}\), and on
their perpendicular space it acts by \(L_{2x}\). The two quaternion
norms agree because \(\sum x_i=-m\). Hence
\(M^{\mathsf T}M=4\|x\|^2I_n\), proving the upper bound. For \(m>3\)
this explicit multiplier exceeds the Hadamard target.

## What a genus average would count

The discriminant comparison must distinguish \(D_n\) within its
genus. At every odd \(m\ge3\), take \(L\) to be the orthogonal sum of
\((m-1)/2\) copies of \(E_8\) and one copy of \(D_4\). It belongs
to the genus of \(D_n\).
It has the same signature and the same quadratic discriminant form,
the anisotropic form on \((\mathbb Z/2)^2\). These invariants determine
the genus of an even lattice. The lattices are distinct, since the
roots of \(D_n\) form an irreducible system while those of \(L\)
split between its factors.
[Genus criterion used by Chenevier, Lemma 7.14](https://arxiv.org/pdf/2104.06846#page=35)

On \(L\), all six discriminant permutations occur at every positive
odd multiplier \(u\). For existence of one similarity, take the same
integral norm-\(u\) quaternion on each four-dimensional block. It
preserves \(D_4\) and \(D_4^\vee\). The diagonal glue of two copies
of \(D_4\) is an even unimodular rank-eight lattice, hence \(E_8\),
and applying the same map to both factors preserves this glue.
On the last \(D_4\) the integral automorphism group permutes all three
nonzero discriminant classes. A coordinate sign change interchanges
the half-integral classes, and half of a normalized order-four
Hadamard matrix sends \(e_1\) into a half-integral class. Composing
on the left realizes every desired permutation. Thus the genus
already contains a positive contribution to the moving-class count
even at multipliers \(u<m\), where the contribution from \(D_n\) is
zero. Proving that \(S_m(D_n)>S_m(I_n)\) for all sufficiently large
odd \(m\) still requires information on the individual lattice.

## The lattice and its dual at every order

Now let \(n=4m\) with any \(m\ge1\), and allow any positive integer
\(u\) in the definition of \(S_u\). Keep \(I,D\) as above and define
\[
 S^{\pm}_u(D)=
 \#\{g:g^{\mathsf T}g=uI_n,\ gD\subset D,\ g^{\mathsf T}D\subset D\},
 \qquad b^{\pm}_u=S^{\pm}_u(D)-S_u(I).
\]
Then
\[
 b^{\pm}_u\ge0,\qquad
 b^{\pm}_u=0\ \text{if }u<m\text{ or }u\not\equiv m\bmod2,\qquad
                         b^{\pm}_m=h_n.
\]
To prove this, \(gD\subset D\) implies \(2g\) is integral. Applying
\(g\) to \(e_i-e_j\) shows that each row of \(2g\) has constant
parity. Applying the same argument to \(g^{\mathsf T}\) shows this
for every column too. Thus \(2g\) is entirely even or entirely odd.
An integral \(g\) of multiplier \(u\) preserves \(D\) on both sides,
because all row and column sums are \(u\bmod2\). In the odd case the
column norm gives \(4u\ge n\), and reducing its \(n\) odd squares
modulo eight gives \(u\equiv m\bmod2\). Conversely an odd integer
\(M\) with \(M^{\mathsf T}M=4uI_n\) has \(MM^{\mathsf T}=4uI_n\)
as well. Applying the column-sum argument above both to \(M\) and
to its transpose shows \(g=M/2\) preserves \(D\) on both sides.
At \(u=m\) these matrices \(M\) are exactly the Hadamard matrices.
The fourth-moment and first absolute moment bounds above hold at
every \(m\) with the uniform measure on these two-sided similarities.

Preserving \(D\) on both sides is the same as preserving the lattice
chain \(D\subset D^\vee\), by duality. Since \(D^\vee/D\) has exponent
two, \(E=2D^\vee/2D\) is a two-dimensional subspace of \(D/2D\).
For \(gD\subset D\), the extra condition is precisely
\((g\bmod2)E\subset E\). In basis coordinates for \(D\), the columns
of \(g\) are the tuples counted by its ordinary degree-\(n\) theta
coefficient at \(uG_D\). Testing this subspace on their reductions
picks out \(S^{\pm}_u(D)\). For odd \(u\), invertibility at two gives
this condition as in the initial proof.

The transpose condition can be needed already at the Hadamard
multiplier. Take the symmetric Sylvester matrix \(H_4\), write
\(H_8=\left(\begin{smallmatrix}H_4&H_4\\H_4&-H_4\end{smallmatrix}\right)\),
and put
\[
        M=\operatorname{diag}(H_4/2,I_4)\,H_8
        =\begin{pmatrix}2I_4&2I_4\\ H_4&-H_4\end{pmatrix},
        \qquad g=M/2 .
\]
Then \(g^{\mathsf T}g=2I_8\). Every row of \(M\) has constant parity
and every column sum is \(2\bmod4\). Hence \(g(e_i\pm e_j)\) is
integral with even coordinate sum, so \(gD_8\subset D_8\).
But \(g^{\mathsf T}(e_1-e_5)\) has half-integral coordinates. Counting
only the first inclusion would count this mixed-parity matrix in
addition to the integral and the Hadamard sectors.

For \(8\mid n\), the discriminant group has isotropic classes \(s,c\)
and one nonsingular class \(v=s+c\). At even \(u\), the endomorphism
\(\rho\) induced by a two-sided similarity and the map \(\rho^*\)
induced by its transpose are adjoint for the discriminant bilinear
form and both have totally singular image. Here the discriminant forms
take values in \(\{0,1/2\}\subset\mathbb Q/\mathbb Z\), identified
with \(\mathbb F_2\). For integral \(g\), the even column and row sums
give \(\rho v=\rho^*v=0\). Hence the image lies in
\(v^\perp=\langle v\rangle\), forcing \(\rho=0\).
For half-integral \(g\), both \(\rho v\) and \(\rho^*v\) are nonzero
half-integral classes. The resulting rank-one map has the form
\(x\mapsto B(x,t)s'\) with \(t,s'\in\{s,c\}\).
Negating one coordinate on the left or right exchanges \(s,c\)
independently at the two ends, so the four possible maps occur
equally often. At odd \(u\) the action is invertible, and it fixes
the unique nonsingular class \(v\).

The quaternion matrix above also bounds the first positive multiplier
for every \(m\). With \(r\) the residue of \(m\) in \(\{0,1,2,3\}\),
the same balanced integer vector has
\(\|x\|^2=(m^2+r(4-r))/4\). Thus some odd-entry \(M=2g\) occurs
between multipliers \(m\) and \((m^2+r(4-r))/4\), inclusive.
As before, a product of maps inside this lattice chain at smaller
multipliers cannot produce the first moving map at \(m\).

The sum of the individual kernels has a characteristic-two source
in both congruence classes. At \(n\equiv4\bmod8\), \(n\ge12\), its
labels are isometries of the binary quadratic space. At \(8\mid n\)
they are linear maps on that space whose image and adjoint image
are both totally singular. The second description gives the same
coefficient identity for every even multiplier, with the dual-lattice
condition imposed as above. Every ordinary array occurs after
dephasing. The unresolved step is positivity for some array at the
boundary multiplier.
[Isometry source](normalized_theta_kernels.md) ·
[Source at multiples of eight and its coefficient](theta_even_source.md)

At \(n=4\), the three nonbase roots are the three nonzero vectors
of the binary plane, all of quadratic value one. Its six isometries
permute them freely. Each produces a normalized Hadamard matrix,
since the three nonbase exponent words and their pairwise differences
all have weight two. Thus the formula gives
\(h_4=2^7\cdot6=768\), also obtained by enumerating the orthogonal
ordered quadruples of sign rows directly.

## Full support above a quadratic threshold

At each fixed order, every sufficiently large multiplier of the required
parity occurs. For odd \(m\) one can take every odd \(u\ge(m^2+3)/4\).
For even \(m=2k\), put \(r=k\bmod 4\) in \(\{0,1,2,3\}\). One can
take every even \(u\ge u_0=(k^2+r(4-r))/2\). These are thresholds for
an entire tail. A different argument places its first positive
coefficient at a multiplier at most \(3m+o(m)\).
[Linear bound](theta_linear_multiplier.md)

For odd \(m\), the quaternion construction above works for every
integer \(x\) with \(\sum x_i=-m\) and \(\|x\|^2=u\). Write
\(H_4x=(-m,y_1,y_2,y_3)\) for the symmetric dephased Sylvester
matrix. The three-square theorem represents \(4u-m^2\equiv3\bmod8\)
by three odd squares. Of the ordered signed representations, exactly
half have \(-m+\sum y_i\equiv0\bmod4\), by negating \(y_1\). For
these triples, each entry of \(H_4^{\mathsf T}(-m,y_1,y_2,y_3)^{\mathsf T}\)
is divisible by four, since every other entry differs from its first
by twice the sum of two odd numbers. Division by four gives the
required integer \(x\).

For even \(m=2k\), use left multiplication \(L_x\) by an octonion
in the standard basis. Its multiplicative norm gives
\(L_x^{\mathsf T}L_x=\|x\|^2I_8\), and \(L_e\) has sign entries for
\(e=(1,\ldots,1)\). Hence
\[
 M_x=2L_x\otimes I_k+L_e\otimes J_k
\]
has odd entries and Gram \(4uI_n\) whenever
\(\sum x_i=-2k\) and \(\|x\|^2=u\). Indeed the two restrictions act
by \(L_{2x}\) and \(L_{2x+ke}\), whose norms are equal.
Fix four integers \(s_i\) as equal as possible with sum \(-k\).
For every \(t\in\mathbb Z^4\) put \(x=(s+t,s-t)\). Then
\(\|x\|^2=u_0+2\|t\|^2\). The four-square theorem gives every even
multiplier claimed.

Write \(r_d(h)\) for the number of ordered signed representations of
\(h\) by \(d\) integer squares, including \(r_d(0)=1\). The same
argument yields labeled full-frame counts
\[
\begin{aligned}
b^{\pm}_u&\ge 2^n n!\,r_3(4u-m^2)/2 &&(m\text{ odd},\ m\ge3),\\
b^{\pm}_u&\ge 2^n n!\,r_4((u-u_0)/2) &&(m=2k,\ k\ge3)
\end{aligned}
\]
on the respective tails. Order columns by their second tensor index.
Each row consists of repetitions of one row of \(L_e\), with a
single different block. With at least three blocks, the majority
determines that background row and its sign, since the rows of
\(L_e\) are orthogonal. The exceptional block gives its position
and recovers the corresponding row of \(2L_x\) by subtraction.
It is always different since \(L_x\) is invertible. Thus distinct
\(x\)'s give disjoint signed row-permutation orbits. Each orbit has
size \(2^n n!\) because \(M_x\) is invertible.
