# The binary Fourier kernel inside an integer theta series

For every sufficiently large multiple of four \(n\), Fourier inversion
of one fixed lattice test function gives a nonzero coefficient counting
ordinary orthogonal sign rows in degree \(g=(1/2-o(1))n\). That same
coefficient is zero before inversion. In degree \(n\), the transformed
coefficient is an explicit nonzero scalar times the number of real
Hadamard matrices of order \(n\). The half-degree nonvanishing uses
the [partial-row theorem](partial_row_join.md). Its extension to full
degree remains open.

## An exact local Fourier identity

Give \(L=8\mathbb Z\) the bilinear form \(B(x,y)=xy/8\). Its dual is
\(\mathbb Z\), so the residue group is \(D=\mathbb Z/8\). Write
\(e_r\) for the indicator of residue \(r\). For \(a\in\{0,1\}\) set
\[
 \epsilon_a=(-1)^a,\qquad f_a=e_{\epsilon_a}-e_{\epsilon_a+4}.
\]
On the two shortest odd integers, \(f_a\) selects exactly the sign
\(\epsilon_a\). The negative term has its shortest representative
of absolute value three.

Use the unitary transform
\(\mathcal F e_r(s)=8^{-1/2}\exp(-2\pi i r s/8)\).
The span of \(f_0,f_1\) consists of functions supported on the odd
residues that change sign on translation by four. Fourier inversion
exchanges these last two conditions, so it preserves their common
space. Its matrix there has entries
\[
 (\mathcal F)_{ab}
   =\frac{1}{\sqrt2}e^{-\pi i\epsilon_a\epsilon_b/4}
   =e^{-\pi i/4}\,i^{a+b}\frac{(-1)^{ab}}{\sqrt2}.
\]
The two Fourier terms for residues \(\epsilon_b\) and
\(\epsilon_b+4\) have opposite signs at \(\epsilon_a\), which gives
the displayed normalization.

The two diagonal phases can also be produced by lattice operations.
Multiplication by \(\exp(\pi i(x-1)^2/8)\) is a translate of the
usual quadratic phase on \(D\). It acts on \((f_0,f_1)\) as
\(C=\operatorname{diag}(1,i)\). Thus
\(e^{\pi i/4}C^{-1}\mathcal FC^{-1}\) is exactly the normalized
binary Fourier matrix. Tensoring gives the Fourier kernels for
several bits used in the [function-field construction](normalized_theta_kernels.md).
For source signs at a point, take the tensor of their respective
\(f_a\)'s. Summing over source points assigns their actual
multiplicities to the theta series.

## The inversion formula and the shortest rows

For a function \(F\) on \(D^{g\times n}\) define
\[
 \Theta_F(Z)=\sum_{X\in\mathbb Z^{g\times n}}
 F(X\bmod8)\exp\!\left(\frac{\pi i}{8}\operatorname{tr}(XX^{\mathsf T}Z)\right),
 \qquad Z=Z^{\mathsf T},\quad\operatorname{Im}Z>0.
\]
Poisson summation in the \(n\) columns gives
\[
 \Theta_F(-Z^{-1})=\det(Z/i)^{n/2}\,
              \Theta_{\mathcal F^{\otimes gn}F}(Z).
\]
Indeed, on each residue class use Poisson summation on \(8\mathbb Z^g\)
with dual frequencies \(y/8\). The Gaussian integral contributes
\(8^{g/2}\det(Z/i)^{1/2}\) per column and the lattice covolume is
\(8^g\). The Fourier phases may be conjugated by replacing every
summation column by its negative simultaneously. This gives the
displayed convention and the factor \(8^{-gn/2}\) in the finite
transform. This is the inversion of the ordinary lattice theta series
over the rationals. The function-field matrix supplies its finite test
data. [Bruinier, Howard, Kudla, Rapoport and Yang, §2, on lattice test
functions and the Weil representation](https://archive.ymsc.tsinghua.edu.cn/pacm_download/232/8768-64_TH_Yang_J_Bruinier_and_B_Howard_Heights_of_KudlaRapoport_divisors_and_derivatives_of_L-functions.pdf#page=10)

Below \([G]\Theta_F\) denotes the sum at the **integer** Gram
\(XX^{\mathsf T}=G\), with the factor \(1/8\) in the exponential as
displayed. At \(G=nI_g\) every row with odd entries must consist of
signs, since its squared norm is \(n\). The auxiliary residue classes
in \(f_a\) can contribute to higher norms only.

## What one inversion proves

Take \(F_0=f_0^{\otimes gn}\) and let \(N_{g,n}\) count ordered
\(g\)-by-\(n\) real sign arrays \(Y\) with \(YY^{\mathsf T}=nI_g\).
For \(g\ge2\) we have \([nI_g]\Theta_{F_0}=0\), since the only
shortest array selected at the source is all plus. At the other cusp
the following identities hold:
\[
 \begin{aligned}
 [nI_g]\Theta_{\mathcal F^{\otimes gn}F_0}
   &=(-1)^{n(g-1)/8}\,2^{-(g+1)n/2} N_{g,n}
       && (g\text{ odd}),\\
 [nI_n]\Theta_{\mathcal F^{\otimes n^2}F_0}
   &=(-1)^{n/4}\,2^{-n^2/2-1}N_{n,n}
       && (4\mid n).
 \end{aligned}
\]
To see this, a shortest entry \(y=\pm1\) has transformed weight
\(2^{-1/2}e^{-\pi i y/4}\). For every orthogonal array \(Y\) let
\(s_j=\sum_iY_{ij}\). Averaging over independent column sign changes
replaces the product of phases by \(\prod_j\cos(\pi s_j/4)\), and
\(\sum_j s_j^2=gn\).

For odd \(g\), each cosine equals
\(2^{-1/2}(-1)^{(s_j^2-1)/8}\). The product has the same sign for
every orthogonal array, proving the first formula. Taking an odd
\(g=(1/2-o(1))n\) from the unconditional partial-row construction
makes this transformed coefficient nonzero at every sufficiently large
admissible order.

For \(g=n\), all the columns of \(Y\) have the same parity of their
number of minus signs because each column pair has distance \(n/2\),
which is even. One row sign change interchanges the two possible
parities. Exactly half the arrays have even parity in every column.
For these, all \(s_j\) are divisible by four and the product of
cosines is \((-1)^{\sum_j s_j^2/16}=(-1)^{n/4}\). For the others it
vanishes. This proves the full-degree formula.

Thus the original coefficient can vanish and its Fourier transform can
give positive absolute mass at a prescribed diagonal index. The proof
currently supplies that mass unconditionally through the available
partial rows. Nonvanishing of the entire transformed series does
not determine the square coefficient. The [completion
test](theta_schur_completion.md) describes a higher-degree coefficient
whose positivity would suffice for the square result.

One can also vary the integral Gram index while keeping the full
degree. At \(np^2I_n\), the contribution with numerator rank one
modulo \(p\) is a [Hecke average over neighboring lattices](theta_neighbor_coefficient.md).
It is nonzero for every fixed \(n\) divisible by four and all
sufficiently large primes \(p\). At the same index, the rank-zero
contribution equals \((-1)^{n/4}2^{-n^2/2-1}h_n\), where \(h_n\)
counts ordinary matrices.

For an exact replay the [kernel tests](../tests/test_theta_kernel.py)
check the local Fourier matrix on all eight residues and independently
sum the shortest-vector phases in degrees three and four at order four.
