# How many angular directions can contacts remove?

Let \(n=4m\ge8\), \(v=n-1\), \(h=v-1\), \(Q=I-J/v\) and
\(\mu=(2m-1)/v\). Write an exactly isotropic core as
\(x=\mu J+sO\), where \(O^TO=OO^T=Q\); thus \(O\) is an orthogonal
operator on the \(h\)-dimensional contrast space. For any set \(C\)
of \(p\) cells, let \(\Delta\) be its largest degree on either axis
and \(w=\max_{ij}|O_{ij}|\). A skew operator \(K\) on contrasts has
zero instantaneous motion at these cells if \((OK)_{ij}=0\) on
\(C\). Write \(\mathcal L\) for this subspace of skew operators.

Use the Frobenius metric on skew operators, and let \(K_b\) be an
orthonormal basis of the perpendicular complement of \(\mathcal L\).
The following estimate is uniform, including at points where the
contact derivatives become dependent:
\[
 R=\sum_b K_b^T K_b,\qquad
          \|R\|_{\mathrm{op}}\le4\Delta+8p^2 w^4
                 \quad\text{if }\Delta\le v/8.                     \tag{1}
\]
On a full basis of skew operators the corresponding sum is
\((h-1)I/2\), as seen from the coordinate-plane rotations each
divided by \(\sqrt2\). Thus \(R\) measures the angular covariance
removed by the contacts.

## Proof of the estimate

Put \(u_i=O^Te_i\), \(t_j=Qe_j\). Each collection is a Parseval
frame on contrasts, both have Gram \(Q\), and \(u_i^Tt_j=O_{ij}\).
The normal space is spanned by the matrices
\[
       W_{ij}=(u_it_j^T-t_ju_i^T)/\sqrt2,\qquad (i,j)\in C.
\]
Their Gram matrix \(G\) is \(G_0-B\), where, in contact labels,
\[
 (G_0)_{ij,i'j'}=(\delta_{ii'}-1/v)(\delta_{jj'}-1/v),\qquad
 B_{ij,i'j'}=O_{ij'}O_{i'j}.
\]
Expanding \(G_0\) gives \(I\) minus \(1/v\) times the two matrices
that indicate coincident row or column labels, plus \(J_p/v^2\).
Each indicating matrix has operator norm at most \(\Delta\), since
its nonzero blocks are all-ones matrices of size at most \(\Delta\).
Hence \(G_0\succeq(1-2\Delta/v)I\succeq3I/4\). Also
\(\|B\|_F\le p w^2\).

On the spectral subspace of \(G\) below \(1/2\), the compression of
\(B\) is at least \(I/4\). Its dimension is consequently at most
\(16p^2 w^4\), by the Frobenius bound. This count can include zero
eigenvalues, which do not contribute normal directions. Each unit
skew normal in the corresponding left singular space has squared
operator norm at most \(1/2\), since its nonzero singular values
occur in equal pairs. Its contribution to \(R\) is bounded by
\(I/2\).

For the remaining left singular vectors the orthogonal projector is
bounded by \(2\sum_{ij\in C}W_{ij}\otimes W_{ij}\), by their squared
singular values of at least \(1/2\). For any unit contrast vector \(y\),
the contribution of these directions to \(y^TRy\) is therefore at
most \(2\sum_{ij\in C}\|W_{ij}y\|^2\). This follows by applying the
projector inequality to the coordinate functionals of \(K\mapsto Ky\).
Since \(\|u_i\|,\|t_j\|\le1\),
\[
  \|W_{ij}y\|^2\le |t_j^Ty|^2+|u_i^Ty|^2 .
\]
The two Parseval frames and the degree bound make the sum on the right
at most \(2\Delta\). Adding the low singular contribution proves (1).

The same proof gives a test using the geometry of the particular
contacts. For any \(\theta>0\),
\[
 \|R\|_{\mathrm{op}}\le \frac{2\Delta}{\theta}
              +\frac12\,\#\{\lambda(G):0<\lambda(G)<\theta\},
                                                                    \tag{2a}
\]
counting multiplicity. Indeed the high projector is bounded by
\(\theta^{-1}\sum W_{ij}\otimes W_{ij}\), and each remaining normal
again contributes at most \(I/2\). This estimate can be used even
when \(p\) is large. For a certificate uniform in a neighborhood,
count the eigenvalues in \([0,2\theta]\) at the central point: by
continuity this bounds the positive count below \(\theta\) nearby.

## A local scale maximum

For a given \(O\), the largest feasible scale is \(s(O)=1/\rho(O)\),
where
\[
 \rho(O)=\max_{ij}\{O_{ij}/(1-\mu),-O_{ij}/\mu\}.
\]
At \(O_*\), take \(C\) to be the cells attaining this maximum and,
on each, retain the active signed linear function \(f_\ell(O)\).
In a neighborhood of \(O_*\), \(\rho=\max_{\ell\in C} f_\ell\).

Suppose that everywhere in such a neighborhood there are skew
directions \(K_b\) and nonnegative weights \(\lambda_b\) with
\[
 (OK_b)_{ij}=0\quad ((i,j)\in C),\qquad
                     \sum_b\lambda_b K_b^T K_b=I_h.                 \tag{2}
\]
Then \(O_*\) cannot be a local maximum of \(s\). This implication
remains valid if the rank of the contact derivatives changes.

Indeed, suppose \(\rho\) had a local minimum \(\rho_*>0\) there.
Choose a small closed ball around \(O_*\) in the orthogonal manifold
on which \(\rho\ge\rho_*\) and \(f_\ell\ge\rho_*/2\) for all old
contacts. On the ball minimize
\[
 \tau\log\sum_{\ell\in C}\exp(f_\ell(O)/\tau)
                   +\kappa\|O-O_*\|_F^2,\qquad \kappa>0 .
\]
As \(\tau\downarrow0\) the first term converges uniformly to \(\rho\).
For fixed \(\kappa\) the limiting objective has a strict unique
minimum at \(O_*\), so the minimizers converge to \(O_*\) and are
interior. At any such minimizer use (2) in the geodesics
\(O\exp(tK_b)\). Every derivative \(f_\ell'\) vanishes, so the
second derivative of the logarithmic sum in each direction is just
the softmax-weighted average of the \(f_\ell''\). On summing in \(b\)
with weights \(\lambda_b\), the second derivative of each \(f_\ell\)
is \(-f_\ell(O)\) by (2). The result is at most \(-\rho_*/2\).
The squared-distance penalty has weighted second derivative
\[
     2\kappa h-2\kappa\langle O-O_*,O\rangle_F
           \le 2\kappa(h+\sqrt h\,\|O-O_*\|_F).
\]
Take \(\kappa\) small enough that this is less than \(\rho_*/2\)
throughout the ball. The sum of second derivatives is then negative
at an interior minimum, a contradiction. No continuous choice of the
directions or weights was needed.

The [covariance construction](isotropic_tangent_noise.md) supplies
(2) when the bound on \(\|R\|_{\mathrm{op}}/h\) is sufficiently
small. The strict version of this test is valid in a neighborhood by
(1), with \(C\) fixed and \(w\) continuous. At scales
\(s=(1-o(1))\sqrt m\) one has \(w\le(1-\mu)/s=O(n^{-1/2})\).
Consequently a local maximum at these scales has either a row or
column with at least \(c n\) contacts, or at least \(c n^{3/2}\)
contacts in total, for an absolute \(c>0\).

For a local maximum with \(\Delta=o(n)\), the second alternative has
an additional restriction on the locations of those contacts. There
must be a subspace of dimension at least \(c' n\) of arrays \(a\)
supported on \(C\) such that every matrix
\[
                  M_a=\sum_{(i,j)\in C}a_{ij}u_i t_j^T
\]
satisfies \(\|(M_a-M_a^T)/2\|_F\le C'\sqrt{\Delta/n}\,\|M_a\|_F\).
To see this, denote the absolute covariance threshold in the companion
result by \(\kappa_0 h\). In (2a) take
\(\theta=8\Delta/(\kappa_0 h)\). If fewer than \(\kappa_0 h\) eigenvalues
of \(G\) at the maximum were in \([0,2\theta]\), then (2a) throughout
a neighborhood would give \(\|R\|_{\mathrm{op}}<3\kappa_0 h/4\),
contradicting local maximality. Take the corresponding low eigenspace
at the maximum. On it
\(\|(M_a-M_a^T)/2\|_F^2=a^TGa/2\le\theta\|a\|_2^2\), whereas
\(\|M_a\|_F^2=a^TG_0a\ge(1-2\Delta/v)\|a\|_2^2\). Some of these
arrays may give exactly symmetric matrices. This last estimate does
not require the contact derivatives to have locally constant rank.

## What the warm start can reach

At each sufficiently large admissible order, take the
[interior starting frame](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values)
with scale \(s_0=(1-o(1))\sqrt m\). Its orientation \(O_0\) lies in
the compact semialgebraic superlevel \(\{O:s(O)\ge s_0\}\).
This set has finitely many compact path-connected components, by
semialgebraic triangulation. Choose an orientation \(O_1\) maximizing
\(s(O)\) on the component of \(O_0\). It is also a local maximum on the
whole orthogonal manifold: a nearby point at strictly greater scale
would lie in the same component, since the other compact components
have positive distance. Such a maximum therefore satisfies the
contact alternative above. [Coste, semialgebraic triangulation, Theorem 3.12](https://perso.univ-rennes1.fr/michel.coste/polyens/SAG.pdf)

Along any continuous path \(O(t)\) in this component from \(O_0\)
to \(O_1\), choose the scale \(\min_{u\in[t,1]}s(O(u))\). This is a
continuous nondecreasing function, bounded by the feasible scale at
every point. If its initial value exceeds \(s_0\), first move radially
to that value. The endpoint scale exceeds \(s_0\), since the starting
frame was strictly interior. This proves existence of a path at every
such order. It gives neither a quantitative final deficit nor a hitting
time for a prescribed diffusion.
