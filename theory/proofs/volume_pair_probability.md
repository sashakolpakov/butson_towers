# Computing the pair probability from a law on sign rows

Let \(n\) be a multiple of four. Take any probability measure \(\mu\)
on sign vectors \(x\in\{-1,1\}^n\) with \(\mathbb E xx^{\mathsf T}=I\).
Draw \(n\) independent rows from \(\mu\), then weight each resulting
square \(X\) by \(\det(X)^2/n!\). This defines a probability law
supported on nonsingular squares. Independent samples \(x,y\) below
always refer to the original row law \(\mu\). Write
\(\rho=\Pr(\langle x,y\rangle\ne0)\).

## One formula for each axis

Under the weighted law, the failure probability of a uniform row pair is
\[
                         p_r=\frac{n\rho-1}{n-1}.
\]
For a column pair \(j\ne k\) form the real symmetric matrix
\[
 T_{jk}=\mathbb E_\mu[x_jx_k\,xx^{\mathsf T}],\qquad
 A_{jk}=(I-T_{jk})/2.
\]
The probability that these columns are orthogonal is exactly
\[
             [z^{n/2}]\,\det(I+(z-1)A_{jk}).                    \tag{1}
\]
Thus the mixed probability of a full square is computable from
\(\rho\) and the fourth moments of a *single* sign row. It falls
below the [existence threshold](gram_pair_threshold.md) exactly when
\[
        n\rho+(n-1)\,\underset{j<k}{\operatorname{avg}}
              \big(1-[z^{n/2}]\det(I+(z-1)A_{jk})\big)<3.
\]

To verify these formulas, for any scalar weight \(w(x)\) expand both
determinants in \(\det(X)^2\) and integrate row by row. This gives
\[
 \frac{1}{n!}\mathbb E_{\mu^n}\!\left[\det(X)^2\prod_i w(X_i)\right]
                    =\det\mathbb E_\mu[w(x)xx^{\mathsf T}].
\]
The choice \(w=1\) proves normalization. Keeping two rows \(x,y\)
fixed and integrating the others gives their joint density relative
to \(\mu^2\) as \((n^2-\langle x,y\rangle^2)/(n(n-1))\):
the squared area of the first two rows multiplies the expected
squared determinant of the other rows projected onto their
orthogonal complement, which equals \((n-2)!\) by isotropy. Also
\(\mathbb E\langle x,y\rangle^2=n\), which gives \(p_r\).
For columns, use \(w(x)=z^{\mathbf1_{\{x_jx_k=-1\}}}\). The exponent
counts disagreeing rows, and orthogonality requires exactly \(n/2\).
This is the finite projection case of the determinantal counting
formula of [Hough, Krishnapur, Peres and Virág](https://arxiv.org/abs/math/0503110).

The eigenvalues of \(A_{jk}=\mathbb E[xx^{\mathsf T}
\mathbf1_{\{x_jx_k=-1\}}]\) lie in \([0,1]\). Equation (1) makes
the disagreement count a sum of independent Bernoulli variables with
these parameters. Its mean is \(n/2\), and its variance is
\[
             v_{jk}=\tfrac14(n-\|T_{jk}\|_F^2).
\]
For its failure probability \(p_{jk}\) we obtain
\[
     (1-e^{-2v_{jk}})/2\ \le\ p_{jk}\ \le\ \min(1,v_{jk}).       \tag{2}
\]
The upper bound uses the integer distance from the mean at a failure.
For the lower bound, wrong parity already causes failure. The
absolute parity expectation is the product of \(|1-2\lambda|\)
over the Bernoulli parameters, at most \(\exp(-2v_{jk})\).
As a check, summing the expected squared column correlations gives
\[
       \mathbb E_{\rm vol}\|X^{\mathsf T}X-nI\|_F^2
                    =n^3-\mathbb E_{\mu^2}\langle x,y\rangle^4.
\]
Indeed \(\sum_{jk}\|T_{jk}\|_F^2=\mathbb E\langle x,y\rangle^4\),
including the diagonal pairs for which \(T_{jj}=I\).

Dephasing every input word at one fixed coordinate leaves the
weighted sampling law unchanged up to row signs. It gives a simpler
sufficient test using just its third-moment tensor. For two such
independent words put \(S=\langle x,y\rangle\) and
\[
    L=n^2-\mathbb E S^3
     =n^2-\|\mathbb E x^{\otimes3}\|_F^2
     =\mathbb E[S^2(n-S)] .
\]
Since \(0\le n+S\le2n\), the expected Gram defect above is at most
\(2nL\). For \(4\mid n\), \(n\ge64\), the
[one-entry repair bound](signed_gram_threshold.md#the-gap-above-a-one-entry-error)
therefore produces an exact Hadamard matrix with probability at least
\[
                     1-\frac{L}{8(1-2/n)}
\]
per volume sample followed by that repair. In particular it suffices
to prove \(L<8(1-2/n)\) uniformly. This test has no component,
symmetry, or prescribed-row hypothesis.

## Two nearby source orders

At every sufficiently large \(4\mid n\) one can take Hadamard orders
\(a+b=n\) with \(a<b\), \(d=b-a\to\infty\) and \(d=o(n)\). In the
[prime interval argument](partial_row_join.md), use the half of the
interval farther from \(n/2\) to ensure \(d\to\infty\).
Let \(u_i,v_l\) be the rows of the two Hadamard matrices. Use
the words \((u_i,\sigma v_l)\), with fair relative sign \(\sigma\).
Any joint label law with uniform marginals makes these rows isotropic.
Conversely isotropy on these projective words forces those marginals
and fair relative signs conditional on every occupied label pair.
This follows by evaluating the three covariance blocks in the two
Hadamard bases.

Give \((i,i)\) mass \(1/b\) for \(1\le i\le a\). Give \((i,l)\) mass
\(1/(ab)\) for all \(l>a\) and zero mass elsewhere. Since \(a\ne b\),
two words fail precisely when at least one label agrees. Consequently
\[
    \rho=1/a+1/b-a/b^2-d/(ab^2),\qquad (n-1)p_r=1+O(d/n).
\]
Every column pair fails with probability \(1-O(d^{-1/2})\)
in this same sampler.

For a pair from the first coordinate group, let \(f_i\) be the product
of its entries in \(u_i\). In normalized source coordinates \(T_{jk}\)
is diagonal. The first \(a\) entries and the \(a\) matched entries in
the second group are \(f_i\). The last \(d\) entries are zero, since
\(\sum_i f_i=0\). The exact probability of orthogonality is
\(2^{-d}\binom d{d/2}\).

For a pair from the second group let \(g_l\) be its product in
\(v_l\) and let \(g_*\) be the mean of the \(d\) unmatched values.
The second diagonal block of \(T_{jk}\) has entries \(g_l\). The
first has entries \(c_i=(ag_i+dg_*)/b\). Since
\(\sum_{i\le a}g_i=-dg_*\), the variance in (2) is
\[
          (a-\textstyle\sum_i c_i^2)/4
          =\tfrac a4\big(1-a^2/b^2+d^2g_*^2/b^2\big)\sim d/2 .
\]
A sum of independent Bernoulli variables of variance \(v\ge1\) has
every point mass \(O(1/\sqrt v)\). Its characteristic function
has modulus at most \(\exp[-2v\sin^2(\theta/2)]\), which gives
the bound on integration over \([-\pi,\pi]\).

For a cross pair the relative sign makes both diagonal blocks of
\(T_{jk}\) zero. Its rectangular block has size \(a\) by \(b\), so
at least \(d\) eigenvalues of \(T_{jk}\) vanish. The count in (1)
therefore contains \(d\) independent fair Bernoulli terms. Its point
mass at \(n/2\) is at most \(2^{-d}\binom d{\lfloor d/2\rfloor}\).
This last obstruction holds for every coupling of the source labels.

The same restriction applies beyond the two source bases. Suppose
an isotropic projective row law is invariant under reversing the
signs on one side of a nontrivial partition into \(a\le b\)
coordinates. For any cross pair the same zero diagonal blocks in
\(T_{jk}\) give the bound above with \(d=b-a>0\). If \(4\mid a\)
and \(a<b\), at least half of the \(ab\) cross pairs fail in
expectation, already exceeding \(n\) failures for \(n>8\).
If \(a\) is odd, the inner product on its coordinates never vanishes.
If \(a\equiv2\bmod4\), at most two length-\(a\) sign words can
be mutually perpendicular. The probability of orthogonality of two
independent draws on these words is at most \(1/2\). Indeed the
orthogonality graph is triangle-free: the weighted degrees of the
endpoints of any edge sum to at most one. Summing this inequality
over oriented edges with their product weights and applying
Cauchy–Schwarz to the weighted degrees gives the bound.
Conditional on a nonzero inner product in the first part, at
least one of the two relative signs gives a nonzero total. Thus
\(\rho\ge1/4\) in either of these last two cases.
At \(n\equiv4\bmod8\) the equal split also has \(a\equiv2\bmod4\).
No nontrivial coordinate sign reversal can therefore be a symmetry
of a row law crossing the mixed threshold by volume sampling at
such sufficiently large orders.

## Applying the test to the prescribed-row sampler

The [matched-panel frame](matched_frame_covariance.md) supplies a
second all-order input with very different row constraints. Give each
of the \(q=\lfloor B/2\rfloor\) prescribed rows mass \(1/n\), and
give their perpendicular row law the remaining mass \((n-q)/n\).
Its covariance identity makes the combination isotropic. Every
volume sample includes all \(q\) prescribed rows since each spans
its own perpendicular component. The coupled choice of unused labels
in that construction gives \(\rho=O(1/B)\), including coincidences
of a prescribed row with itself. Hence every draw is nonsingular
and the row failure probability is \(O(\log^7 n/n)\).

For this law the volume weighting still leaves \(p_c\to1\). With
probability \(\alpha=(n-q)(1-qm_*)/n\), bounded below by an absolute
positive constant, the input chooses only unused labels with
independent fair panel signs. Fix coordinates \(j,k\) in different
panels \(h,h'\). Let \(P\) project onto the unused source directions
in all panels other than \(h,h'\), embedded with zeros outside
their panel. This space has dimension \(\Omega(n)\) since
each panel width is between \(B\) and \(2B\), \(B=o(n)\) and \(q\le B/2\).

On the indicated event the sign of the coordinate product is fair.
In either half of the event the signs of all panels other than
\(h,h'\) are still independent and fair, even conditional on the
labels and the signs in \(h,h'\). The selection of either half gives
every unused label its original marginal law, since the product of
the two panel signs is fair for every assignment of the labels.
Consequently each such panel contributes a diagonal covariance
block with eigenvalue \((\alpha/2)w_l/(w_l-q)\) on the unused
directions of a panel of width \(w_l\),
and all its cross terms vanish. This proves both
\(A_{jk}\succeq(\alpha/2)P\) and
\(I-A_{jk}\succeq(\alpha/2)P\). Taking the trace of their product gives
\(v_{jk}\ge(\alpha/2)^2\operatorname{rank}P=\Omega(n)\).
The point-mass bound above makes orthogonality on every cross-panel
pair \(O(n^{-1/2})\). Pairs inside a panel account for only
\(O(B/n)\) of all column pairs. Thus the independent panel signs
preclude the desired mixed estimate even with the prescribed rows
and determinant weighting.

## When a vanishing column failure rate suffices

Form a graph on the support of \(\mu\), combining antipodal rows, and
join distinct sign directions with nonzero inner product. Suppose
each connected component spans at most \(D\) dimensions. For fixed
\(D\) there is a constant \(c_D>0\), independent of \(n\), such that
\[
                p_c<c_D\quad\Longrightarrow\quad
      \text{the support contains an ordinary Hadamard basis}.       \tag{3}
\]
One way to certify this rank bound is to find at least \(n/D\)
coordinate indices whose column pairs are orthogonal in every volume
sample. In particular, a vanishing column failure probability
suffices when \(D\) is bounded.

Write \(P_E\) for the orthogonal projector onto the span of a
component \(E\), of dimension \(d_E\). Different components have
perpendicular spans, and isotropy gives
\[
       P_E=\sum_{x\in E}\mu(x)xx^{\mathsf T},\qquad
       (P_E)_{jj}=\mu(E)=d_E/n .
\]
The mass formula follows by taking the trace. A basis selects
exactly \(d_E\) rows from \(E\). The determinant weight factors over
the perpendicular spans, so these local selections are independent
and each supported local basis has positive probability.

For a uniform list of \(N\) rows, repetitions allowed, the mass
identity reads \(N d_E=n\,\#E\), counting multiplicities in
\(\#E\). Each positive rank is a multiple of \(n/\gcd(n,N)\).
This tests the proposed component bound before forming determinants.

To see the coordinate certificate, the variance formula above gives
\[
     4v_{jk}=\mathbb E\big[\langle x,y\rangle^2
                  (1-x_jx_ky_jy_k)\big].
\]
Thus \(v_{jk}=0\) exactly when \(x_jx_k\) is constant on every
component. By (1) this is equivalent to orthogonality of columns
\(j,k\) in every draw. These pair relations are transitive. On a
class of \(s\) such coordinates, every row of one component
restricts to the same sign word up to sign. The corresponding
principal block of \(P_E\) is a sign outer product times \(d_E/n\),
of norm \(sd_E/n\le1\). This gives the claimed rank bound.
A class of size \(s>n/3\) even guarantees a Hadamard matrix on
every draw. There is no component of rank two: in the span of two
independent sign vectors \(u,v\), a sign vector \(\alpha u+\beta v\)
must satisfy \(|\alpha+\beta|=|\alpha-\beta|=1\), leaving just
the two given lines. A positive isotropic decomposition of a plane
on two lines requires them to be perpendicular, which separates
them in the graph.

There is a uniform gap for a nonorthogonal basis inside one of these
spaces. Take any \(d=d_E\) independent support rows in \(E\) and
write them as the \(d\)-by-\(n\) matrix \(R\). Let \(T\) be the set
of column patterns of \(R\), with repetitions removed. Then
\[
    M=RR^{\mathsf T}/n=\sum_{v\in T}\lambda_v vv^{\mathsf T},
    \qquad \sum_v\lambda_v=1,\qquad v^{\mathsf T}M^{-1}v=d
                                  \quad (v\in T).
\]
The last equality is the diagonal of
\(P_E=R^{\mathsf T}(RR^{\mathsf T})^{-1}R\). The matrix \(M\)
is uniquely determined by \(T\). If \(N\) is a second positive
definite matrix with these properties, averaging its pattern
decomposition against \(M^{-1}\), and conversely, gives
\(\operatorname{tr}(M^{-1}N)=\operatorname{tr}(N^{-1}M)=d\).
The eigenvalues of \(M^{-1/2}NM^{-1/2}\) are positive. Since each
satisfies \(z+z^{-1}\ge2\), the two trace equalities force them all
to be one and give \(N=M\).

For \(d\le D\) there are only finitely many subsets of
\(\{\pm1\}^d\), hence finitely many possible \(M\). Let \(\delta_D\)
be the smallest nonzero absolute off-diagonal entry among these
matrices, taking \(\delta_D=1\) if there is none. Every nonorthogonal
local basis then has some row inner product of magnitude at least
\(n\delta_D\).

If every \(E\) has a supported orthogonal basis, taking one from each
gives an ordinary Hadamard matrix with positive sampling probability.
Otherwise fix an \(E\) for which every local basis is nonorthogonal.
For its random basis \(R\) put \(Q=R^{\mathsf T}R\).
Each ordered row of the full square has marginal \(\mu\) by the
two-row formula and isotropy. Summing its outer product on the
event that it belongs to \(E\), over all \(n\) rows, gives \(\mathbb E Q=nP_E\).
Each diagonal entry of \(Q\) always equals \(d\), and
\[
 2\sum_{j<k}\operatorname{Var}(Q_{jk})
 =\mathbb E\|Q-nP_E\|_F^2
 =\mathbb E\|RR^{\mathsf T}-nI_d\|_F^2
 \ge 2n^2\delta_D^2 .
\]
Condition now on the samples from all other components. For column pair
\(j,k\) to be orthogonal, \(Q_{jk}\) must hit one value specified
by those samples. For a random variable \(Y\in[-d,d]\) and any target
\(a\), the probability \(\Pr(Y\ne a)\) is at least
\(\operatorname{Var}(Y)/(4d^2)\). For \(a\in[-d,d]\) use
\(\operatorname{Var}(Y)\le\mathbb E(Y-a)^2\). Outside that interval
the probability is one. Independence preserves the local variance
after conditioning. Averaging over pairs gives
\[
          p_c\ \ge\ \frac{n}{n-1}\frac{\delta_D^2}{2D^2}.
\]
Thus \(c_D=\delta_D^2/(2D^2)\) works for every \(n\ge2\).

There is also a divisibility consequence. Let \(L_D\) be the least
common multiple of the denominators of entries of the matrices \(M\)
realized by sign bases in components of rank at most \(D\), across
all orders. These entries are rational by construction, and the
finiteness just proved makes \(L_D\) finite. Write \(n=4m>D\).
Two independent support rows in the same component are both
perpendicular to some support row in another component. Change
column signs to make that exterior row all ones. Each of the two
rows then has \(2m\) positive entries, so their dot product is a
multiple of four. Extend the two rows to a local basis. Their dot
product divided by \(n\) belongs to both \(m^{-1}\mathbb Z\) and
\(L_D^{-1}\mathbb Z\), hence to \(\gcd(m,L_D)^{-1}\mathbb Z\).
If \(m\) is coprime to \(L_D\), every pair of distinct support
directions is perpendicular, and every draw is Hadamard. This uses
only the component rank bound. For other \(m\) the variance proof
applies with \(1/\gcd(m,L_D)\) in place of \(\delta_D\).

## A growing dimension bound and an extraction algorithm

One can use the explicit sufficient threshold
\[
           c_D=\frac{1}{2D^2p_D^{\,p_D+2}},\qquad
           p_D=\max\{1,\tbinom D2\},\quad D\ge2 .                 \tag{4}
\]
It follows that \(p_c\le n^{-\eta}\), for any fixed \(\eta>0\),
suffices if all component ranks are
\(o(\sqrt{\log n/\log\log n})\).

For a local basis of size \(d\ge2\), write \(p=\binom d2\) and let
\(y,u\in\mathbb R^p\) list the upper off-diagonal entries of \(M\)
and \(M^{-1}\), respectively. For each column pattern \(v\) put
\(w_v=(v_i v_j)_{i<j}\). The projector identity gives
\[
       2w_v^{\mathsf T}u=d-\operatorname{tr}(M^{-1}).
\]
If \(M\ne I\), the right side is strictly negative by the arithmetic
and harmonic mean inequality on the eigenvalues of \(M\), whose sum
is \(d\). Hence the affine span of the \(w_v\) excludes zero.
If \(M=I\), then \(0=y=\sum_v\lambda_v w_v\). Thus membership of zero
in the affine span of the observed patterns is an exact orthogonality
test for a basis of this component.

For \(M\ne I\), choose \(r\le p\) linearly independent pattern
vectors spanning all the \(w_v\). Every other pattern is an affine
combination of these vectors, since their inner products with \(u\)
are all the same nonzero number. Select \(r\) pivot coordinates to
make the square sign matrix \(B\) on the chosen vectors invertible.
Solve \(Bz=\mathbf1\) on those coordinates and extend \(z\) by zeros.
Then \(w_v^{\mathsf T}z=1\) for every pattern, hence \(y^{\mathsf T}z=1\).
By Cramer's rule, each nonzero coordinate of \(z\) has magnitude at
most \(r^{r/2}\). The numerator is a sign determinant bounded by
Hadamard's inequality, and the denominator is a nonzero integer.
It follows that \(\|y\|_\infty\ge1/\|z\|_1\ge p^{-1-p/2}\).
Using this bound for the largest overlap in each bad local basis in
the variance proof gives (4).

With a support list in hand, (3) gives a deterministic construction.
Find the components by sign inner products and search inside each
for \(d\) mutually perpendicular rows. In a \(d\)-dimensional
subspace, restriction to a suitable set of \(d\) coordinate positions
is injective. Thus there are at most \(2^{d-1}\) projective sign
rows per component and at most \(2^{d^2}\) tuples to check. Joining
the local bases yields the full matrix. This search has polynomial
cost in \(n\) in the growing-rank regime above. Constructing an
isotropic row law with both this rank bound and the required column
probability remains open.

## What small column failure forces in an arbitrary row law

The same fourth moments constrain the support even when its component
ranks are unknown. On projective support rows define the reversible
Markov transition
\[
     K(x,y)=\mu(y)\langle x,y\rangle^2/n .
\]
Isotropy gives row sum one and its communicating classes are the
components above. For each nonsingleton component \(E\) let
\(\gamma_E\) be the spectral gap of the chain restricted to \(E\),
with stationary law \(\mu(\cdot\mid E)\). Then for \(p_c<1/4\),
\[
      \sum_{E:\ d_E\ge3}\gamma_E(d_E-2)
                    \le -2\log(1-4p_c).                         \tag{5}
\]
In particular, small column failure forces slow mixing within every
large component. If one can construct row laws with \(p_c\to0\)
and \(\gamma_E d_E\) bounded below by a fixed positive constant on
all components of rank at least three, every sufficiently large draw
is Hadamard. Indeed (5) excludes rank three and higher, and a
rank-two component is impossible as shown above.

Fix a coordinate \(k\). The functions \(h_j(x)=x_jx_k\) are
orthonormal in \(L^2(\mu)\) by isotropy. The Dirichlet form of
\(h_j\) for \(K\) equals \(4v_{jk}/n\) by the pair variance identity,
where \(v_{kk}=0\). For any set \(C\) of \(s\) coordinates,
Bessel's inequality applied to \(\mathbf1_E/\sqrt{\mu(E)}\) gives
\(\mu(E)\sum_{j\in C}(\mathbb E[h_j\mid E])^2\le1\).
Consequently \(\mu(E)\sum_{j\in C}\operatorname{Var}(h_j\mid E)\)
is at least \((s\mu(E)-1)_+\). Summing the component Poincaré
inequalities and using \(n\mu(E)=d_E\) yields
\[
      4\sum_{j\in C}v_{jk}
          \ge\sum_{E:\ d_E\ge3}\gamma_E(s d_E-n)_+ .
\]
Choose \(k\) with mean failure over its partners at most \(p_c\),
put \(p_{kk}=0\), and take \(C=\{j:p_{jk}\le2p_c\}\). Then
\(s\ge n/2\). Equation (2) gives
\(4v_{jk}\le-2\log(1-4p_c)\) throughout \(C\). Dividing by \(s\)
proves (5).
