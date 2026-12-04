# Determinant moments of the binary sources at every admissible order

Let \(4\mid n\) and \(d=n-2=\dim V\). At \(n\equiv4\bmod8\) take
\(L\) uniform in \(G=O(V,Q)\). At \(8\mid n\) choose two independent
uniform maximal totally singular planes and a uniform binary
coefficient matrix as described below. The theorem also holds at
\(8\mid n\) when each distinct admissible map is given equal mass.
Write \(\mu_n\) for the chosen law of \(L\), \(S(L)\) for its dephased sign matrix, and
\(Y\) for an \(n\)-by-\(n\) matrix of independent uniform signs.
There are absolute \(a,c>0\) such that, at every sufficiently large
multiple of four, uniformly in integers \(1\le j\le an\),
\[
 \mathbb E_{\mu_n}(\det S(L))^{2j}
      =(1+O(2^{-cn}))\,\mathbb E(\det Y)^{2j}.
\]
In particular the second moment is \((1+O(2^{-cn}))n!\).
There is a source output of determinant at least
\((1-O(2^{-cn}))\sqrt{n!}\) in absolute value. At the other end of
this moment range, for a fixed sufficiently small \(a>0\), the mean
of \((\det(S(L)S(L)^{\mathsf T}/n))^{\lfloor an\rfloor}\) is between
\(\exp(-C n^2)\) and \(\exp(-c' n^2)\), with positive constants \(C,c'\).
[Source and trace formula](theta_source_marginals.md#a-positive-full-degree-weight-and-its-finite-field-trace-formula)

## Fourier decay for the isometry group

For \(M\in\operatorname{End}(V)\) of positive rank \(r\), put
\[
               \Phi(M)=\mathbb E_G(-1)^{\operatorname{tr}(Mg)} .
\]
We show \(|\Phi(M)|\le 2^{-c_0dr}\) with an absolute \(c_0>0\)
at all sufficiently large \(d\). The polar form \(B\) of \(Q\) is
nondegenerate. Write \(M=\sum_{i=1}^r x_i B(y_i,\cdot)\) with both
lists independent. Its trace against \(g\) is \(\sum_i B(y_i,gx_i)\).
By Witt extension, \((gx_i)_i\) runs uniformly over independent
tuples with the quadratic values and pairings of \((x_i)_i\).
[Witt extension in characteristic two](https://web.math.ku.dk/~wahl/Forms.pdf#page=13)

First omit independence and prescribe a quadratic Gram on \(s\)
vector variables \(u_i\). For any independent linear labels \(y'_i\),
the absolute value of the sum of \((-1)^{\sum_iB(y'_i,u_i)}\) over
the resulting tuples is at most \(2^{ds/2}\). Indeed, expand all
\(s(s+1)/2\) binary constraints by Fourier inversion. A symmetric
binary coefficient matrix \(C\) gives the quadratic phase
\[
       \sum_i C_{ii} Q(u_i)+\sum_{i<j} C_{ij}B(u_i,u_j)
\]
with polar form \(C\otimes B\). If \(0\ne b\in\ker C\), the phase
vanishes on every \((b_i z)_i\), since \(b^{\mathsf T}Cb=0\).
These vectors are in the polar radical. Translation by one of them
with \(B(\sum b_i y'_i,z)=1\) cancels the whole sum. For nonsingular
\(C\) the unrestricted Gauss sum has absolute value \(2^{ds/2}\).
Squaring the sum proves this last identity by cancellation of each
nonzero translation. Fourier inversion averages these bounds. The
empty list has sum one.

Restore injectivity by Möbius inversion on kernels in
\(\mathbb F_2^r\). Every kernel is contained in the radical of the
prescribed polar Gram, of dimension \(h\le\min(r,d-r)\) since the
original list is independent in \(V\). Requiring a \(k\)-subspace of
that radical to lie in the kernel leaves either no tuples, or a
prescribed quadratic Gram on \(r-k\) free vectors. A change of basis
of the domain leaves their \(r-k\) linear labels independent. The
number of \(k\)-subspaces is at most \(C_1 2^{k(h-k)}\), by the
Gaussian binomial product. The absolute value of the subspace
Möbius coefficient is \(2^{k(k-1)/2}\), by expanding
\(\prod_{\ell=0}^{k-1}(1-2^\ell z)\) at \(z=1\).
Consequently the sum before division by the number of independent
embeddings has magnitude at most
\[
 C_1\,2^{dr/2}\sum_{k=0}^{h}
              2^{k(h-d/2)-k(k+1)/2}
                  \ \ll\ 2^{dr/2}.
\]

For \(r\le d/4\), count independent embeddings one vector at a time.
After \(i\) choices, the pairings prescribe a coset of a subspace
of dimension \(d-i\), on which the restricted polar radical has
dimension at most \(i\). The bias of the required quadratic value
is at most \(2^{-(d-2i)/2}\), by the same squared Gauss sum bound.
Discarding the at most \(2^i\) dependent choices leaves at least
\(2^{d-i-2}\) choices at each step for large \(d\).
Hence the embedding count is at least \(2^{dr-r(r-1)/2-2r}\).

For larger \(r\), use orbit-stabilizer. The full group has size at
least \((2/3)2^{d(d-1)/2}\). An isometry fixing the input span
pointwise has at most \(2^{h'(h'+1)/2}\) choices, where \(h'=d-r\).
Extend a basis of the span to \(V\); the successive images have their
pairings with \(r,r+1,\ldots,d-1\) independent vectors fixed.
Dividing the character bound by these embedding counts gives
\(|\Phi(M)|\le2^{-c_2dr}\) whenever \(1\le r\le15d/16\). In the
range \(r\ge d/4\) the base-two logarithm of the bound is at most
\(-r(d-r)/2+O(d)\).
[Orthogonal-group size bound](theta_partial_period.md#multiplicity-at-an-unconditional-theta-coefficient)

Finally take \(r>15d/16\). Let \(J\) be the isometry group of a
nondegenerate subspace of even dimension \(\ell=2\lfloor d/4\rfloor\),
acting trivially on its perpendicular complement. A symplectic basis
of the polar form supplies this subspace. Averaging right translates
and applying Cauchy–Schwarz gives
\[
                  |\Phi(M)|^2
             \le \mathbb E_{u\in J}\Phi((u-I)M).
\]
Indeed squaring the inner average over \(J\) pairs two translates;
their quotient is uniform in \(J\), and the outer average is Haar.
The proportion of \(u\) with \(\operatorname{rank}(u-I)\le3\ell/16\)
is \(2^{-\Omega(d^2)}\). There are at most
\((\ell+1)2^{2\ell(3\ell/16)}\) matrices of such rank on that
subspace, by factoring through a space of dimension at most
\(3\ell/16\), whereas \(|J|\ge(2/3)2^{\ell(\ell-1)/2}\).
For the remaining \(u\), the rank of \((u-I)M\) is at most \(\ell\)
and at least \(\operatorname{rank}(u-I)-(d-r)=\Omega(d)\).
The preceding bound now proves the claimed decay at high ranks too.

## Fourier decay for the two-plane source

When \(8\mid n\), \(V\) is split of dimension \(2h=d\). Let \(U,W\)
be the two independent uniform maximal totally singular \(h\)-planes.
Choose any ordered bases \((u_i),(w_j)\) of these planes, then take
the \(h^2\) entries of \(C\) independently and uniformly in
\(\mathbb F_2\). The map is
\[
                  Lx=\sum_{i,j} C_{ij}u_i B(w_j,x).
\]
Changing the bases preserves the conditional law. Every admissible
map, and in particular every dephased ordinary matrix, occurs with
positive probability. The law weights maps by their number of
parameter choices. [Source parametrization and plane counts](theta_even_source.md)

For \(M\) of positive rank \(r\), average over \(C\) first. The trace
character survives exactly when \(B(w_j,Mu_i)=0\) for all \(i,j\).
Each maximal plane is its own perpendicular, so
\[
             \Phi(M)=\mathbb E_{\mu_n}(-1)^{\operatorname{tr}(ML)}
                         =\Pr(MU\subseteq W).
\]
Write \(N(h)=\prod_{i=0}^{h-1}(2^i+1)\) for the number of maximal
planes, including both families, with \(N(0)=1\). A given totally
singular \(s\)-plane is contained in exactly \(N(h-s)\) maximal
planes by passing to its perpendicular quotient. A space containing
a nonsingular vector has no such extensions. In either case the
probability of containment is at most
\[
            N(h-s)/N(h)\le 2^{-s(h-(s+1)/2)}.
\]

Set \(b=\min(r,h)\) and fix any \(b\)-plane \(E\) in
\(\operatorname{im}M^*\). Restriction to \(U\) of the linear forms
represented by \(\operatorname{im}M^*\) has rank \(\dim MU\). As
\(U^\perp=U\), it follows that \(\dim MU\ge b-\dim(E\cap U)\).
Put \(s=\lceil3b/4\rceil\). A union bound over the \(s\)-planes of
\(E\) gives
\[
 \Pr(\dim(E\cap U)\ge s)
  \le {b\brack s}_2\,N(h-s)/N(h)
  \ll 2^{-s(h-b+(s-1)/2)}=2^{-\Omega(hb)} .
\]
For \(b\le h/2\), use \(h-b\ge h/2\). For \(b>h/2\), use
\(s\ge3b/4\) and \(b>h/2\) in the quadratic part of the exponent.
Off this event \(\dim MU\ge b-s+1\ge b/4\). Independently choosing
\(W\), the same extension ratio bounds its chance to contain \(MU\)
by \(2^{-b(h-1)/8}\). Thus \(0\le\Phi(M)\le2^{-c_3dr}\) at large
\(d\), since \(r\le2h\) and \(hb\ge dr/4\).

At \(n=8\), the direct source count gives an ordinary array exactly
when \(C\) has rank three. Lower ranks have at most four distinct
rows and give determinant zero. Thus the normalized determinant
has every positive moment \(168/512=21/64\) at this order. Enumerating
the 30 possible planes also gives rank-one Fourier coefficients
\(0,1/5,9/25\) according as neither, one, or both of the two defining
vectors are nonzero singular vectors.

## Sparse Fourier support of even determinant powers

For \(T\) uniform on the entire additive space \(\operatorname{End}(V)\),
define \(S(T)_{ij}=(-1)^{B(Tv_i,v_j)}\) with the same source vectors
\(v_i=[e_i+e_n]\). The permutation trace identity holds for every
linear \(T\), including singular ones. The nonnegative function
\(f(T)=(\det S(T))^{2j}\) has every additive Fourier coefficient
bounded in absolute value by its constant coefficient \(\widehat f(0)\).
The expansion of the determinant shows that each frequency \(M\) in
its support is induced on \(V\) by a sum \(M_0\) of \(2j\) coordinate
permutation matrices over \(\mathbb F_2\). Its rows and columns have
weight at most \(2j\). If \(r=\operatorname{rank}(M)\), the rank \(R\)
of \(M_0\) on the full coordinate space is at most \(r+2\), since
restriction and quotient each remove one dimension.

There are at most
\[
       n^{2R} \left(\sum_{s\le2j}\binom ns\right)^{2R}
\]
such binary matrices of rank \(R\). Choose \(R\) rows and \(R\)
columns with nonsingular intersection, then specify those full rows
and columns. Their values determine the remaining matrix by its rank.
For \(j\le an\), \(2a<1/2\), the binomial sum is at most
\(2^{nH_2(2a)}\), with \(H_2\) the binary entropy. For \(r\ge1\)
we have \(R\le3r\). Choose \(a>0\) small enough that
\(6H_2(2a)<c_0/4\). Summing the rank bounds and the Fourier decay
over the nonzero frequencies gives
\[
            \sum_{\substack{M\in\operatorname{supp}\widehat f\\M\ne0}}
                     |\Phi(M)|\le 2^{-c n}.
\]
By Fourier inversion \(\mathbb E_{\mu_n} f=(1+O(2^{-cn}))\widehat f(0)\),
using the smaller absolute rank-decay constant from the two cases.

For \(4j<n\), a matrix \(M_0\) of this kind inducing the zero map
on \(V\) must itself vanish. The difference of any two columns is
constant since the corresponding even vector maps into
\(\langle\mathbf1\rangle\). Its weight is at most \(4j<n\), so the
columns are equal. A nonzero entry would then give a row of weight
\(n>2j\). Consequently the constant coefficient counts exactly the
signed permutation tuples in which every coordinate occurs evenly.
This is precisely the determinant expansion with independent uniform
entries, proving the moment comparison. At \(j=1\) only two identical
permutations survive, giving \(n!\).

## Size of the positive weight at a linear power

Put \(j=\lfloor an\rfloor\), decreasing the positive constant \(a\)
if necessary. For the independent model, Gram–Schmidt factors
\(\det(YY^{\mathsf T}/n)\) into the successive squared distances
of independent sign rows from the preceding span, divided by \(n\).
All factors are at most one. A dependent prefix already has zero
contribution. In the final \(n/4\) steps the perpendicular projection
\(P\) for each independent prefix has rank at most \(n/4\).

Given that prefix, draw a fresh iid sign row \(X\). A row in the
preceding span contributes zero.
Gaussian linearization gives, at \(0<s<1/2\),
\[
 \mathbb E_X e^{s\|PX\|^2}
   =\mathbb E_{Z\sim N(0,P)}\mathbb E_X e^{\sqrt{2s}\,Z\cdot X}
   \le (1-2s)^{-\operatorname{rank}(P)/2},
\]
using \(\cosh u\le e^{u^2/2}\). At \(s=1/4\) this bounds
\(\Pr(\|PX\|^2>n/2)\) by \(\exp(-(1-\log 2)n/8)\). Hence the
conditional mean of \((\|PX\|^2/n)^j\) is at most
\(2^{-j}+\exp(-(1-\log 2)n/8)\). Multiplication over the final
steps bounds the full expectation by \(\exp(-c'n^2)\).
Conversely Jensen's inequality and the second moment give the lower
bound \((n!/n^n)^j\ge\exp(-C n^2)\). Both bounds transfer to \(\mu_n\).

In particular this argument gives \(\Pr_{\mu_n}(S(L)\text{ is Hadamard})
\le\exp(-c'n^2)\) at every sufficiently large multiple of four, since the
normalized weight equals one at a success. The moment comparison
covers linear powers; the polynomial for exact integer extraction
in the [source-marginal note](theta_source_marginals.md#a-positive-full-degree-weight-and-its-finite-field-trace-formula)
uses higher powers. In fact, a law supported entirely on failures
matches these moments exactly through a smaller absolute linear range.
[Which simultaneous entry products determine the count?](theta_matching_moments.md)

This also recovers the upper exponent of Ferber, Jain and Zhao for
the number \(H(n)\) of labeled ordinary Hadamard matrices. The number
of equally likely parameters is \(|G|\) or \(N(h)^2 2^{h^2}\), both
at most \(2^{n^2/2+O(n)}\). Every dephased success has at least one
parameter, and restoring row and column signs gives \(2^{2n-1}\)
labeled matrices per dephased success. The preceding probability
bound therefore gives \(H(n)\le2^{(1/2-c'')n^2}\) for some
\(c''>0\) at every sufficiently large multiple of four.
[Ferber, Jain and Zhao, Theorem 1.2](https://doi.org/10.1017/S0963548321000377)

## A positive determinant weight for the square theta kernel

Let \(W(L)=(\det S(L))^2/n^n\), \(Z_j=\mathbb E_{\mu_n}W^j\), and
weight \(\mu_n\) by the density \(W(L)^j/Z_j\), with \(Z_0=1\).
The second-moment estimate gives \(Z_j>0\) for every \(j\ge1\) at
all sufficiently large orders. At \(n\equiv4\bmod8\) every source
matrix is nonsingular. At \(8\mid n\) a positive power gives zero
mass to singular outputs. A nonsingular output exists at every such
order: \(H_8\otimes K\) has both Grams divisible by eight for every
nonsingular sign matrix \(K\) of order \(n/8\), for instance the
all-ones matrix with every diagonal sign except the first reversed.
The weight is available directly from its real sign
entries, or from the finite-field permutation trace formula. Equivalently,
multiply each source term of the sign-coset theta series by the
nonnegative integer \((\det S(L))^{2j}\) before normalization.

Write \(\alpha\) for the probability of a Hadamard output under \(\mu_n\).
Since \(W=1\) there, the new success probability is exactly
\(\alpha/Z_j\). At \(j=\lfloor an\rfloor\) our two bounds on \(Z_j\)
show that the weight multiplies the probability of every existing
ordinary output by \(\exp(\Theta(n^2))\). There is also a limit to this
gain. The uniform bound \(\alpha\le\exp(-c_1n^2)\) holds with a fixed
\(c_1>0\). Jensen and the second moment give
\(Z_j\ge[(1-O(2^{-cn}))n!/n^n]^j\).
Hence for some \(a_0>0\) the success probability of every tilt
\(0\le j\le a_0n\) still tends to zero exponentially in \(n^2\).
[Uniform rarity bound](theta_source_marginals.md)

The [uniform determinant gap](theta_determinant_gap.md) gives the stronger
finite failure bound \(W\le e^{-L_n}\), with \(nL_n\to32\), and examples
show that 32 is optimal over all admissible orders. The following
rational criterion uses a looser threshold to simplify the arithmetic.

Two consecutive normalizing constants give a positivity test without
knowing \(\alpha\). The quotient \(Z_{j+1}/Z_j\) is the mean of \(W\)
under the tilted law. Every failure satisfies \(W\le q_n=\exp(-4/n)\)
for \(n\ge128\). Indeed the [support and modulus bound](signed_gram_threshold.md#support-and-modulus-bound)
applies to both sources since both Gram defects have entries divisible
by eight. It gives \(F=0\) or \(F\ge32n\); for nonsingular failures
the logarithmic determinant bound applies, and a singular failure
has \(W=0\). Thus \(Z_{j+1}>q_n Z_j\) at just one power proves
existence at that order. The separation also yields a conditional
amplification bound. At either order let \(B_n\) be the number of
equally likely parameter choices: \(|G|\) in the isometry case and
\(N(h)^2 2^{h^2}\) in the two-plane case (fix a basis on each plane).
If at least one parameter choice succeeds, then
\[
 \Pr_j(\mathrm{failure})\le B_n\exp(-4j/n).
\]
A sufficiently large constant times \(n^3\) in the exponent \(j\)
gives success probability tending to one at every such order.
In fact choose \(j=\lceil(n/4)\log(nB_n)\rceil\). At an order
with a successful point the failure probability is then at most
\(1/n\). Thus the tilted mean of \(W\) is at least
\(1-1/n>\exp(-4/n)\). At an order without a successful point it is
at most \(\exp(-4/n)\). The consecutive-moment test at this single
specified power is therefore equivalent to existence for \(n\ge128\).
One can dispense with both logarithms and real thresholds. In both
parameter spaces \(B_n\le 2^{n^2}\). For the two-plane source use
\(N(h)\le 2^{h(h+1)/2}\). At \(j=n^3\) the same failure bound is
less than \(1/n\), while \(\exp(-4/n)<1-2/n\) for \(n\ge128\).
Consequently, writing \(D_j=\sum_{\omega}(\det S_\omega)^{2j}\)
over the stated parameter choices, the exact integer criterion is
\[
                H(n)\text{ exists}\quad\Longleftrightarrow\quad
                nD_{j+1}>(n-2)n^n D_j,\qquad j=n^3 .
\]
The finite permutation trace formula computes both sides without
first selecting Hadamard outputs. Its size remains a barrier.
This assertion assumes an endpoint at the order under consideration.
To establish all sufficiently large orders we would need an
unconditional lower bound for the consecutive-moment quotient above
the failure threshold. The comparison through small linear powers
does not give it. Drawing from the tilted law efficiently is a
separate question from defining or normalizing it.

## Exact distribution at order twelve

At order twelve, the source has six double cosets under coordinate
permutations. The table gives the number of right cosets in each,
the absolute determinant, and the squared Frobenius norm of the row
Gram defect. Each right coset has \(12!\) elements.

| Right cosets | Absolute determinant | Gram defect energy |
|---:|---:|---:|
| 1 | 20,480 | 8,448 |
| 462 | 53,248 | 3,840 |
| 5,775 | 110,592 | 2,304 |
| 30,800 | 200,704 | 1,536 |
| 62,370 | 512,000 | 768 |
| 5,040 | 2,985,984 | 0 |

To reproduce the count, represent a right coset by the unordered
set \(\{gv_i\}_{i=1}^{12}\) up to translation in \(V\). Indeed,
\(\pi v_i=v_{\pi(i)}+v_{\pi(12)}\), and the roots span \(V\), so a
permutation and a translation relating two such sets give exactly
right multiplication by a coordinate permutation. Store the least
sorted translate having zero as a vertex. Starting at the identity,
apply a coordinate 12-cycle, a transposition of adjacent coordinates,
and a reflection supported on six coordinates. This produces 104,448
right cosets. The count is exhaustive since it equals
\(|O^-(10,2)|/12!\). Here the minus type follows by counting the
496 singular vectors, including zero, from weights divisible by four.
The cycle and transposition give the double cosets by acting on this
finite list. Both coordinate actions preserve absolute determinant
and energy, being row or column permutations followed by dephasing.
One exact determinant and Gram calculation per double coset therefore
suffices. Run `python -m theory.code.theta_order12_cosets` from the
repository root. [Replay](../code/theta_order12_cosets.py)

The count of dephased Hadamard matrices is \(5{,}040\cdot12!
=2{,}414{,}168{,}064{,}000\). This agrees with the independent
count \((12!)^2/95{,}040\) from the unique order-twelve class and its
automorphism group \(2.M_{12}\). [Hall (1962)](https://doi.org/10.1007/BF01650080)

The table gives \(\mathbb E_G(\det S)^2=10{,}188{,}752{,}945{,}152/17\).
The independent-sign value at this order is \(12!\). Under probabilities
proportional to \(W^j\), where \(W=(\det S)^2/12^{12}\), the exact
success probabilities at \(j=0,1,2\) are respectively
\[
 \frac{105}{2176},\qquad
 \frac{55{,}801{,}305}{77{,}734{,}016},\qquad
 \frac{29{,}655{,}101{,}330{,}505}{29{,}976{,}094{,}849{,}664}.
\]

## Appendix. Counting each map once at multiples of eight

Let \(\mathcal L\) be the set of maps with both images, those of \(L\)
and \(L^*\), totally singular. Under the two-plane construction a
particular rank-\(k\) map has mass
\[
                p_k=2^{-h^2}\bigl(N(h-k)/N(h)\bigr)^2.
\]
Each image must lie in its chosen plane, and the coefficient matrix
is then unique. Accepting the map with probability \(N(h-k)^{-2}\)
therefore gives the uniform law on \(\mathcal L\). Acceptance has
probability greater than \(1/4\), since an invertible coefficient
matrix is always accepted and \(\prod_{i=1}^h(1-2^{-i})>1/4\).
In particular the uniform probability of \(k<h/2\) is
\(2^{-\Omega(h^2)}\). Before acceptance the rank is that of a
uniform binary square matrix: the number of rank-\(k\) matrices is
at most \({h\brack k}_2 2^{hk}\ll 2^{h^2-(h-k)^2}\).

Condition on \(k\ge h/2\). Choose independent uniform maximal planes
\(U,W\), then uniform \(k\)-planes in each. The resulting two
\(k\)-planes are independent and uniform among totally singular
\(k\)-planes, by the identical extension counts. Using an invertible
\(k\)-by-\(k\) coefficient matrix, uniformly chosen, now gives every
rank-\(k\) map with the same probability. We bound its trace character
at a frequency \(M\) of rank \(r>0\).

Write \(b=\min(r,h)\). The intersection estimate above gives
\(\dim MU\ge b/4\) except with probability \(2^{-\Omega(hb)}\).
Apply that same estimate to \(MU\) and the independent plane \(W\).
Since \(W^\perp=W\), the pairing \(B(Mu,w)\) on \(U\times W\)
has rank \(\dim MU-\dim(MU\cap W)\), hence at least \(b/16\)
outside an exceptional event of the same order.

Restricting either argument of a rank-\(s\) pairing on these planes
to a uniform \(k\)-plane leaves rank at least \(s/4\), except with
probability \(2^{-\Omega(hs)}\). Indeed the rank lost is the
intersection dimension of a fixed \(s\)-space of linear forms with
the random annihilator of dimension \(h-k\). A fixed \(z\)-plane
lies in that annihilator with probability at most \(2^{-kz}\),
by the ratio \({h-k\brack z}_2/{h\brack z}_2\). For
\(z=\lceil3s/4\rceil\) the union bound is at most
\(O(2^{z(s-z-k)})\). Here \(s-z\le s/4\le h/4\) and \(k\ge h/2\).
After both independent restrictions the coefficient pairing has rank
\(j\ge b/256\), with failure probability \(2^{-\Omega(hb)}\).

At rank \(j\), averaging the coefficient character over
\(\mathrm{GL}_k(2)\) gives exactly
\[
                 \frac{(-1)^j}{\prod_{i=0}^{j-1}(2^{k-i}-1)}.
\]
To see this, evaluate \(j\) independent linear labels on the images
of \(j\) independent vectors. Those images are uniform over the
\(\prod_{i=0}^{j-1}(2^k-2^i)\) ordered independent frames. Möbius
inversion on the kernel of the frame map cancels every term with
positive-dimensional quotient: a surviving free vector has a
nonzero linear label. The zero-dimensional quotient contributes
the Möbius value \((-1)^j2^{j(j-1)/2}\), giving the formula. Its
absolute value is \(O(2^{-kj+j(j-1)/2})\).

Since \(k\ge h/2\), \(j\le k\) and \(hb\ge dr/4\), averaging these
bounds and including the small-rank tail proves Fourier decay
\(2^{-\Omega(dr)}\) for uniform counting measure on \(\mathcal L\).
The sparse Fourier support argument now gives the stated determinant
moments for this law. Its probability of an ordinary output is the
number of distinct dephased ordinary arrays divided by \(|\mathcal L|\).
In the conditional amplification bound one may take \(B_n=|\mathcal L|\).
