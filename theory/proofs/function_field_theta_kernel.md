# A function-field input for an integer Hadamard theta coefficient

Fix a multiple of four \(n\ge 12\). We seek an ordinary sign matrix of
order \(n\), with no conditions on its symmetries or on the factorization
of \(n\). Alpöge describes the role of successive theta lifts in his
proposed RH argument as supplying the multiplicity of the function-field
argument. His operators act on automorphic data over number fields.
The construction below gives a different, explicit map on test
functions, for which a single specified Fourier coefficient counts
successful evaluations. An automorphic intertwining theorem between
the two global fields would be an additional result.
[Alpöge's account, p. 1](https://alpo.ge/remark.pdf) ·
[Kernel and its action in the released development](https://github.com/CocoSgt/riemann-hypothesis-lean/blob/7cbf7a0c32fca1badf05931879a37c3f8a2b03b4/src/Formalism/LocalRingCardinality/DataKernels.lean#L23-L67)

## The coefficient

Let \(g=n-7\), and let \(U\) be a smooth affine curve over
\(k=\mathbb F_{2^s}\) with \(M=\#U(k)>0\). Start with any \(g\)-by-\(n\)
matrix \(F=(f_{ij})\) of functions in \(k(U)\) regular on \(U\).
At \(P\in U(k)\) give its entries the ordinary signs
\[
 S_{ij}(P)=(-1)^{\operatorname{Tr}_{k/\mathbb F_2} f_{ij}(P)} .
\]
Feed these signs into the following degree-\(g\) theta series. Our
Fourier index is the Gram matrix in the exponential with factor \(\pi i\).
\[
 \mathcal T_F(Z)=
 \sum_{P\in U(k)}\;
 \sum_{\substack{X\in\mathbb Z^{g\times n}\\X\equiv S(P)\pmod4}}
       \exp\!\big(\pi i\,\operatorname{tr}(XX^T Z)\big),
 \qquad Z=Z^T,\quad \operatorname{Im}Z>0 .
\]
This is a sum of ordinary positive-definite lattice-coset theta series.
Equivalently the source supplies the level-four test function
\(X\mapsto\#\{P:S(P)\equiv X\bmod4\}\) on integer matrices.
One can assemble the inner kernel a column at a time: column \(j\)
adds \(vv^T\) to the Fourier index for each
\(v\in S_{*j}(P)+4\mathbb Z^g\). These kernels have nonnegative
integer coefficients.

There is an exact identity
\[
 [nI_g]\mathcal T_F =
 A_F:=\#\{P\in U(k): S(P)S(P)^T=nI_g\}.
\]
Every integer in the indicated cosets is odd. A row of length \(n\)
and squared norm \(n\) must therefore consist of signs. Its residue
modulo four prescribes each of them uniquely. Orthogonality in this
coefficient is equality over the integers. The coefficient counts
points with multiplicity if several points give the same matrix.
If it is positive, Verheiden's completion theorem gives the seven
remaining sign rows. [Verheiden, *Arithmetical Properties of
Combinatorial Matrices*](https://thesis.caltech.edu/2899/)

For a growing number of missing rows the coefficient can be weighted
by an exact test on the retained rows. Every full matrix has a choice
of about \((2n)^{1/3}\) deleted rows for which the test recovers them
uniquely up to signs and order. A finite kernel realizes all possible
dephased Hadamard endpoints at \(n\equiv4\bmod8\).
[Schur completion](theta_schur_completion.md) ·
[Normalized finite kernels](normalized_theta_kernels.md)

We can prescribe \(f_{in}=\sum_{j<n} f_{ij}\), so the product of the
entries in each sign row is \(+1\). This convention loses no
Hadamard order: after making one row all plus, every other row has
\(n/2\) minus signs and \(n/2\) is even. There is no implicit
restriction to a particular design in the map itself. The trace
onto \(\mathbb F_2\) is surjective, so every even-parity sign row
can occur. This observation says nothing about nonvanishing for a
geometrically specified \(F\).

## A sufficient inequality involving only point counts

Use the even-parity convention. Write \(R=\binom g2\),
\(N=R\binom n2\). For \(i<j,\ a<b\) put
\[
 h_{ijab}=f_{ia}+f_{ja}+f_{ib}+f_{jb},\qquad
 V_{ijab}=\{(P,y):P\in U,\ y^2+y=h_{ijab}(P)\}.
\]
Let \(C_F=\sum_{i<j,\,a<b}\#V_{ijab}(k)\), counting affine fibers over
the specified open curve only. Then
\[
 {A_F\over M}\ \ge\
 1-\frac{1}{16}\left[nR+2\left({C_F\over M}-N\right)\right].
\]
In particular a sufficient function-field estimate for an ordinary
Hadamard matrix at the prescribed order is
\[
             \frac{C_F}{MN}
        < 1-\frac1{n-1}+\frac8N .
\]
Neither the left side nor the construction of these quadratic covers
uses any previous Hadamard matrix.

Indeed, put \(E(P)=\sum_{i<j}(\sum_a S_{ia}(P)S_{ja}(P))^2\).
Every dot product is divisible by four because the two rows have even
Hamming distance. Thus \(E(P)=0\) or \(E(P)\ge16\).
Expanding the square gives \(nR\) plus twice the sum of the \(N\)
rectangle characters. The equation \(y^2+y=h(P)\) has precisely
\(1+(-1)^{\operatorname{Tr} h(P)}\) solutions over \(k\).
Averaging proves the inequality. The sign of the required estimate
matters. An estimate that merely puts the mean number of points per
fiber near one can leave the mean squared correlations of size \(nR\).

## Isolating a rare successful point by higher traces

The preceding test can miss families having only a few successful
points. There is also a quantitative comparison for the exact
coefficient \(A_F\) that allows arbitrary rarity. Set \(D=n^2R\), an
upper bound for \(E\). For a positive integer \(h\) let
\[
 x(e)=\frac{D+16-2e}{D-16},\qquad
 P_h(e)=\left(\frac{T_h(x(e))}{T_h(x(0))}\right)^2,\qquad
 S_h=\sum_{P\in U(k)}P_h(E(P)),
\]
where \(T_h\) is the Chebyshev polynomial. Then
\[
    A_F\ \le\ S_h\ \le\
       A_F+\frac{M-A_F}{T_h(x(0))^2}.
\]
At zero the weight equals one. On the possible nonzero energies,
\(16\le e\le D\), its numerator is at most one. Moreover,
\(\operatorname{arcosh}x(0)=2\operatorname{artanh}(4/\sqrt D)
\ge8/\sqrt D\). Since \(\cosh v\ge e^v/2\), the integer count
\(A_F=\lfloor S_h\rfloor\) whenever
\(h>\sqrt D\,\log(4M)/16\).

This bound gives an exact way to test a proposed trace estimate:
\(S_h\ge1\) at that depth suffices, even if only one source point
works. The number \(S_h\) is a rational linear combination of
function-field point counts. Expand the degree-\(2h\) polynomial
in the rectangle characters above. A product of characters is a
single character of the sum of their functions. Each resulting
character sum is the number of points on its Artin–Schreier cover
minus \(M\). This is an algebraic amplification of the specified
theta coefficient. The number of distinct sums and their cancellation
need control before the formula gives an effective analytic estimate.

There is a stronger version using all \(g=n\) source rows. The same
theta coefficient then counts full ordinary matrices directly. For
any square sign array its energy is zero or at least
\(\Delta=4(n-1)\) in our unordered-pair convention; this uses both
row and column Grams. In all the preceding formulas replace \(16\)
by \(\Delta\) in the energy threshold and interval endpoints, replace
\(8/N\) by \(\Delta/(2N)\), and take
\(h>\sqrt{D/\Delta}\log(4M)/4\). Indeed
\(\operatorname{arcosh}((D+\Delta)/(D-\Delta))\ge2\sqrt{\Delta/D}\).
The amplifier now needs \(O(n^{3/2}\log(4M))\) steps.
[Unrestricted square-array energy gap and proof](signed_gram_threshold.md)

The seven-row test also has a gap growing linearly with \(n\).
Here is an elementary bound for any fixed deficiency \(c\ge1\).
Let \(X\) have \(g=n-c\) rows of even parity. Put \(r=c+1\),
\(\kappa=(2r!\,r(c+1)^{r-1})^{-1}\). Then
\[
       E(X)\le 2n\kappa/(1+\kappa)\quad\Longrightarrow\quad E(X)=0 .
\]
To prove it put \(B=XX^T-nI_g\), \(t=E/(2n)\). Since its entries
are divisible by four, \(\sum_{ij}|B_{ij}|/n\le t\). For \(t<1\)
the rows of \(X\) are independent. Compare the integer matrix
\(K_0=nI_n-X^TX\) with
\[
         K=nI_n-X^T(I_g+B/n)^{-1}X .
\]
The latter is \(n\) times the orthogonal projection onto \(\ker X\),
of rank \(c\). The Neumann series and \(|X_{ij}|=1\) give
\(\max_{ij}|K_{ij}-(K_0)_{ij}|\le\delta=t/(1-t)\): the entrywise
contribution from the \(j\)th power of \(B/n\) is at most \(t^j\).
The diagonal of \(K_0\) is \(c\); positivity gives
\(|K_{ij}|\le c+\delta\) and hence \(|(K_0)_{ij}|\le c+2\delta\).
All \(r\)-minors of \(K\) vanish. By expansion of the determinant
and telescoping each product, the corresponding integer minor of
\(K_0\) has magnitude at most \(r!\,r\delta(c+2\delta)^{r-1}\).
For \(\delta\le\kappa\) this is at most one half, so all those
minors vanish as well. On the \(c\)-dimensional space \(\ker X\),
\(K_0\) acts as \(nI\). Its rank is at most \(c\), so by symmetry
it vanishes on the row space of \(X\). This gives \(XX^T=nI_g\).
In the seven-row formulas one can therefore take
\(\Delta=\max(16,2n\kappa/(1+\kappa))\) with \(c=7\). The
constant here is small; its role is to give the same asymptotic
amplifier depth as in the square case while allowing seven missing
rows. All these bounds concern actual integer entries.

## Which geometric terms could establish positivity?

There is a way to find the signed main term before estimating any
error. Assume \(U\) is geometrically connected. Over extensions
\(k_r/k\) of odd degree, \(\operatorname{Tr}_{k_r/\mathbb F_2} c\)
equals \(\operatorname{Tr}_{k/\mathbb F_2}c\) for \(c\in k\).
Write \(\wp(w)=w^2+w\). Choose a basis \(h_1,\ldots,h_{s'}\) for the
span of the entry functions modulo \(\wp(k(U))+k\) over \(\mathbb F_2\).
Then
\[
 f_{ij}=\wp(w_{ij})+c_{ij}+\lambda_{ij}\cdot h,\qquad
 c_{ij}\in k,\quad \lambda_{ij}\in\mathbb F_2^{s'} .
\]
Remove finitely many points if necessary so every displayed function
is regular. For \(P\) over \(k_r\), set \(v(P)=\operatorname{Tr}h(P)\)
coordinatewise. The sign array is then exactly
\(S_{ij}(v)=(-1)^{\operatorname{Tr} c_{ij}+\lambda_{ij}\cdot v}\).
All \(2^{s'}\) values of \(v\) occur with limiting frequency
\(2^{-s'}\) as \(r\to\infty\) through odd integers, with \(n,F\)
held fixed.

Indeed for \(u\ne0\) the cover \(y^2+y=u\cdot h\) is geometrically
connected. Otherwise a root over \(\bar k(U)\) would change by
zero or one under the constant-field Frobenius. Subtracting a
constant with that Frobenius difference would give a root up to a
constant over \(k(U)\), contradicting independence. The Weil bound
on the smooth projective completions, with the missing points
removed, gives a mean character \(O_{F,U}(|k|^{-r/2})\). Fourier
inversion on \(\mathbb F_2^{s'}\) gives the stated frequencies.
This argument asserts positivity of the frequency of a *label*;
the energy carried by that label depends on the entry functions.
[Bombieri's proof of the curve bound](https://www.numdam.org/item/SB_1972-1973__15__234_0/)

Conversely, every binary affine space of prescribed sign patterns
has a realization by such functions. Over \(\mathbb F_2(t)\) take
\(h_j=t^{2j-1}\) and use the desired constants and linear forms in
the displayed formula for \(f_{ij}\). A nonempty sum of these basis
functions has a pole of odd order at infinity, whereas every pole
of \(w^2+w\) has even order. This proves the required independence
even over the algebraic closure of the constants. Thus the possible
patterns over large odd extensions have an exact algebraic
description. Merely changing the curve or increasing the degree
gives no general lower bound for the number of good labels in its
affine space.

For example, for each pair \(i<j\) group columns by
\(\lambda_{ia}+\lambda_{ja}=\nu\), and put
\[
 b_{ij,\nu}=\sum_{a:\,\lambda_{ia}+\lambda_{ja}=\nu}
                    (-1)^{\operatorname{Tr}(c_{ia}+c_{ja})}.
\]
The limiting mean energy is exactly \(\sum_{i<j,\nu} b_{ij,\nu}^2\)
by character orthogonality. This is a sufficient test involving only
relations between functions and their constant parts. If this sum
is less than the appropriate energy gap, the theta coefficient is
positive over every sufficiently large odd extension.
If all rectangle covers are geometrically connected, the \(n\)
labels within each row pair are distinct, so the same sum is
exactly \(nR\). Increasing the extension degree then misses the
first-moment bound. The higher-moment test below can still detect a
rare successful label.

The higher-moment test has a positive term that can be bounded from
below without estimating all the other terms. On the label space
expand the **unsquared** amplifier as
\[
 T_h(x(E(v)))=\sum_{\alpha} d_\alpha(-1)^{\alpha\cdot v},
 \qquad x(e)=(D+\Delta-2e)/(D-\Delta).
\]
Use \(\Delta=16\) for the seven-row completion test or
\(\Delta=4(n-1)\) for the square test. Each \(d_\alpha\) is obtained
by multiplying rectangle characters and collecting equal geometric
labels with their arithmetic signs. With the uniform probability
measure, Parseval gives mean squared amplitude \(\sum_\alpha
d_\alpha^2\). At every unsuccessful label the squared amplitude is
at most one. Hence for **any** set of labels \(J\),
\[
 \Pr_v(E(v)=0)\ \ge\
 \frac{\sum_{\alpha\in J}d_\alpha^2-1}
      {T_h(x(0))^2-1}.
\]
A partial sum strictly larger than one therefore suffices, at any
depth \(h\ge1\). Once such a lower bound is proved, knowing the
full coefficient vector also provides a deterministic extraction:
when a bit of \(v\) is fixed, pairs of Fourier coefficients merge by
addition or subtraction. The two squared norms average to the parent
norm. Choosing the larger at each step ends at an explicit sign
array with squared amplitude greater than one, hence energy zero.

The outstanding theorem is a uniform choice of geometric input and
a lower bound for this amplified trace, or the stronger first-moment
estimate above, for each sufficiently large \(4\mid n\).
Nonvanishing of the whole theta series alone does not control the
coefficient. No such uniform estimate is proved here.

## How much separation a trace kernel needs at full width

Consider any fixed source point over \(k=\mathbb F_{2^d}\). Suppose
the signs that its kernel prescribes at this point have the form
\[
  S_{ij}=(-1)^{a_i+b_j+
             \operatorname{Tr}_{k/\mathbb F_2}
             (\sum_{\ell=1}^r u_{i\ell}v_{\ell j})}.
\]
The labels may be arbitrary functions of the point. This includes
nonlinear functions of its field coordinate. What limits this form is
the number \(r\) of products separating the row and column indices.

At \(n=4m\) with \(m\) odd, an ordinary square endpoint requires
\[
                              rd\ge n-2.
\]
In fact, if the kernel prescribes just \(k_0<n\) complete rows
which extend to an ordinary square endpoint, it already requires
\(rd\ge k_0-1\). For example, one trace product over a polynomial-size
field can prescribe only logarithmically many complete rows of an
extendible array in these orders. This applies to each summand of a
positive mixture that fixes all those signs, even if its remaining
rows are free.

To prove this, dephase around a row and column in the prescribed
block. The row and column phases cancel, and each product in its
binary exponent matrix becomes
\(\operatorname{Tr}((u_{i\ell}-u_{0\ell})(v_{\ell j}-v_{\ell0}))\).
Expanding in trace-dual bases bounds the binary rank by \(rd\).
For a dephased full Hadamard matrix let \(L\) be the exponent matrix
with the positive row and column deleted. Each of its rows has
weight \(2m\), and any two distinct rows have intersection size \(m\).
Thus \(LL^{\mathsf T}=I+J\) over \(\mathbb F_2\), of rank \(n-2\).
Every column of \(L\) also has even weight, so the sole relation among
the \(n-1\) rows is their sum. This gives the full rank and the
independence of every proper subset. Restricting to the prescribed
nonbase rows proves both inequalities.

At the level of representing a *given* square matrix this bound is
sharp. Factor its dephased binary exponents over \(\mathbb F_2\)
at rank \(n-2\). Group the factors into packets of at most \(d\),
and encode each packet as a single trace product using dual bases
of \(k\). This uses \(\lceil(n-2)/d\rceil\) products. Obtaining a
successful point without being given the matrix is the existence
problem. The unrestricted isometry source has the necessary rank at
every point. The rank calculation explains why substituting a single
trace product for that source would lose every square endpoint
over a small field. [Source parametrization](normalized_theta_kernels.md)

When the source instead prescribes a rectangle with fewer than
\(n\) columns, high-probability and pointwise positive coefficients
can already be proved on the affine line. Arbitrary fixed sign masks
allow full column rank after dephasing in that construction.
[Prescribing rows and completing the columns](theta_prescribed_rows.md)
