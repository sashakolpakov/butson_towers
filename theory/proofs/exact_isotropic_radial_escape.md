# Increasing the scale of an exactly isotropic core

Let \(n=4m\ge8\), \(v=n-1\), \(h=v-1\), \(\mu=(2m-1)/v\) and
\(Q=I-J/v\). Consider an exact fixed-margin frame
\[
             x=\mu J+sO\in[0,1]^{v\times v},\qquad s>0,
             \quad O^TO=OO^T=Q.
\]
The operator \(O\) is orthogonal on the even-dimensional contrast space
\(\mathbf1^\perp\) and zero on constants. The common line deficit is
\(h(m-s^2)/v\), so increasing \(s\) lowers it. Call a cell a contact
when its value is zero or one. If the contacts meet \(r\) distinct rows
and \(c\) distinct columns, and \(r+c<h\), a straight segment can
increase \(s\) strictly while keeping every old contact fixed. The
segment stays exactly isotropic. This applies to the
[interior frame constructed at every sufficiently large order](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values).

## A complex structure for the contact rectangle

For subspaces \(U,V\) of a real Euclidean space of even dimension \(h\),
suppose \(d=\dim U\) and \(d+\dim V<h\). There is an orthogonal
skew-symmetric operator \(K\) with \(KU\perp V\). When \(d=0\), pair
the vectors of any orthonormal basis and rotate each pair by a right
angle. Otherwise choose a \((d+1)\)-dimensional space \(L\subset V^\perp\).
The squared singular values of \(P_U:L\to U\), including one zero,
are \(\lambda_1\ge\cdots\ge\lambda_{d+1}=0\). We first find a
hyperplane \(T\) in \(L\) such that the positive singular values of
\(P_U:T\to U\) occur with even multiplicity.

Take the eigenbasis of \((P_U|_L)^*(P_U|_L)\) in this order. Keep
every even-indexed eigenvector. In the span of the odd-indexed ones
take a hyperplane whose compression has eigenvalues
\(\lambda_2,\lambda_4,\ldots,\lambda_{2\lfloor d/2\rfloor}\).
These interlace the odd-indexed eigenvalues. To see directly that this
hyperplane exists, suppose first that the odd eigenvalues
\(\alpha_1>\cdots>\alpha_l\) are distinct and the desired interlacing
values are \(\beta_1,\ldots,\beta_{l-1}\). Its unit normal can have
squared coordinates
\[
 z_i^2=\frac{\prod_j(\alpha_i-\beta_j)}{\prod_{k\ne i}(\alpha_i-\alpha_k)}.
\]
These numbers are nonnegative. Interpolating the monic polynomial
\(\prod_j(t-\beta_j)\) gives \(\sum_i z_i^2\prod_{k\ne i}(t-\alpha_k)\),
so they sum to one. This polynomial is the characteristic polynomial
on \(z^\perp\), by evaluating the cofactor in the unit normal direction
of \(tI-\operatorname{diag}(\alpha_i)\). Repeated eigenvalues follow by
perturbing the ordered list and taking a convergent subsequence of unit
normals. The sum of this hyperplane and the even-indexed space is the
required \(T\). If \(d\) is odd, its last unpaired eigenvalue is
\(\lambda_{d+1}=0\); if \(d\) is even, all eigenvalues occur in pairs.

Choose orthonormal singular bases \(u_i\) of \(U\) and \(t_i\) of \(T\),
so \(P_Ut_i=\sigma_i u_i\). On each positive pair define the isometry
\(A:U\to T\) by \(Au_i=t_{i+1}, Au_{i+1}=-t_i\). Match any zero
singular directions arbitrarily. Its compression \(P_UA\) is skew.
On \(U+T\) put \(K(u+Aw)=Au-w\). Skewness gives
\(\|Au-w\|=\|u+Aw\|\) for all \(u,w\in U\), so the rule is well defined
and preserves lengths, even if \(U\cap T\ne0\). Applying it twice
gives \(K^2=-I\). Thus \(U+T\) has even dimension; extend \(K\) over
its even-dimensional orthogonal complement in right-angle pairs. Since
\(KU=T\subset V^\perp\), this proves the claim.

Apply the claim with \(U\) spanned by \(O^T Qe_i\) for the contact rows
and \(V\) by \(Qe_j\) for the contact columns. Extend \(K\) by zero on
constants. Every entry of \(OK\) on their whole Cartesian rectangle
vanishes. The two rays
\[
                 x(t)=x+tOK,\qquad (sO+tOK)^T(sO+tOK)=(s^2+t^2)Q
\]
preserve both margins. They remain inside the cube for all sufficiently
small \(|t|\), since every other entry starts strictly inside. In either
direction continue up to the first new contact. This occurs at finite
distance because \(OK\ne0\). Repeat while the dimension condition
holds. Each step increases squared scale and adds at least one contact,
so after at most \(v^2\) steps the contacts meet at least \(h\) labels
in total. The argument gives no upper bound on the resulting positive
deficit at that point beyond its strict decrease.

There is also a first-order test that uses the number \(p\) of contact
cells and the maximum numbers \(d_r,d_c\) in one row and column. Put
\(w=\max_{ij}|O_{ij}|\). At a local maximum of the scale on this
manifold one necessarily has
\[
                      p w^2+(d_r+d_c)/v\ge1.
\]
Indeed, if a skew \(K_1\) points strictly inward on every contact via
\(O K_1\), a short orthogonal rotation opens all the contacts, allowing
a larger scale. Otherwise separation of the linear space of contact
derivatives from the strictly inward orthant gives a nonzero matrix
\(M\) supported on the contacts, with their outward signs, for which
\(O^T Q M Q\) is symmetric. Consequently
\(\|Q M Q\|_F^2=\operatorname{tr}((O^T M)^2)\le w^2\|M\|_1^2
\le p w^2\|M\|_F^2\), where \(\|M\|_1\) sums absolute entries.
Projecting off the row and column constants loses squared norm at most
\((d_r+d_c)\|M\|_F^2/v\), by Cauchy–Schwarz on each line. This proves
the test. At \(w=(1+o(1))/\sqrt n\) and \(d_r+d_c=o(n)\), it requires
at least \((1-o(1))n\) contact cells.

## A quantitative first step from the interior

Put \(w=\max_{ij}|O_{ij}|\). For every \(O\) as above there is an
orthogonal complex structure \(K\) on contrasts with
\(\max_{ij}|(OK)_{ij}|\le Cw\) for an absolute \(C\). In particular,
if the least entrywise slack of \(x\) is \(\delta>0\), both rays are
feasible for \(|t|\le\delta/(Cw)\). The squared radius increases by
at least \(\delta^2/(Cw)^2\), which is at least a constant times
\(s^2\delta^2\) since \(sw\le1-\mu\).
Conversely, if both signs of \(t\) are feasible on a ray of this form,
then \(ht^2=\|tOK\|_F^2\le\sum_{ij}\min(x_{ij},1-x_{ij})^2\).
When all slacks are comparable to \(\delta\) and \(w=O(v^{-1/2})\),
the guaranteed gain therefore has the right order for a two-sided ray.

Write \(a=\mathbf1/\sqrt v\), \(d_0=e_v-a\), \(\beta=1-1/\sqrt v\).
The Householder map \(T_0=I-d_0d_0^T/\beta\) interchanges \(a,e_v\).
On the first \(v-1\) coordinates let \(P\) rotate consecutive pairs
by signed right angles, and set \(Pe_v=0\). Then \(K=T_0 P T_0\) is
skew orthogonal on contrasts and zero on constants. Expanding gives
\[
            OK=OP+ (OPa)d_0^T/\beta-(Oe_v)(Pa)^T/\beta.
\]
The first term has maximum entry at most \(w\), and the last at most
\(w/(\beta\sqrt v)\). Up to our choices of signs, \(OPa\) is the sum
of the \((v-1)/2\) vectors \(O(e_{2i-1}-e_{2i})/\sqrt v\).
The discrepancy estimate below makes its largest coordinate \(O(w)\).

Here is the signing estimate used in that step. For a real matrix with
\(N\) rows, \(k\le N/2\) columns and entries of modulus at most one,
one can sign the columns with maximum absolute row sum
\(O(\sqrt{k\log(2N/k)})\). For completeness, choose independent
uniform signs and quantize each row sum to the nearest multiple of
\(D=C_0\sqrt{k\log(2N/k)}\), recording its integer index \(Z\).
The usual exponential-moment bound for a Rademacher sum gives
\(\Pr(|Z|\ge j)\le2\exp[-D^2j^2/(8k)]\) for integers \(j\ge1\).
Set \(g=D^2/(16k)\). Comparing with the discrete law proportional to
\(e^{-g|j|}\) bounds the entropy of this index in nats by
\(g\mathbb E|Z|+\log\sum_{j\in\mathbb Z}e^{-g|j|}=O(e^{-g})\).
For a sufficiently large absolute \(C_0\), all \(N\) indices therefore
have joint entropy at most \(k/20\), by subadditivity. Some set of
signings with identical indices has size at least \(2^k e^{-k/20}\).
This exceeds the size of a Hamming ball of radius \(k/4\), bounded by
\(\exp(k[-\tfrac14\log(1/4)-\tfrac34\log(3/4)])\). Two of those signings
thus differ on at least a quarter of the columns. Their half-difference
signs those columns, leaves the others at zero, and has all absolute
row sums at most \(D/2\). Repeat on the remaining columns. Their counts
fall geometrically, and the sum of the corresponding bounds is
\(O(\sqrt{k\log(2N/k)})\), proving the estimate. This is the entropy
argument for partial colouring. [Spencer, *Six standard deviations suffice*](https://doi.org/10.1090/S0002-9947-1985-0784009-0)
