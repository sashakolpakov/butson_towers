# The edit distance for exact transport of the deleted panels

A crop of a Hadamard matrix has a small group of deficient singular
values. One can repair all the corresponding subspaces with order
\(n^{3/2}\) sign changes and at the same time keep every other singular
value within any fixed relative tolerance. For the prescribed transport, one can also determine the leading
constant in the edit distance.

For every sufficiently large multiple of four \(n\), choose a Hadamard
matrix of order \(h=n+d\) in blocks
\[
 H=\begin{pmatrix}A&B\\ C&D\end{pmatrix},
 \qquad A\in\{\pm1\}^{n\times n},\quad DD^{\mathsf T}=dI.
\]
The [prescribed-corner theorem](prescribed_hadamard_corner.md#choosing-the-two-orders)
supplies \(d\to\infty\), \(d=(\log n)^{o(1)}\), and this layout at
every such \(n\). In particular \(A\) has maximum absolute determinant
among the \(n\)-minors of this donor. Its squared singular values are
\(h\) with multiplicity \(n-d\) and \(d\) with multiplicity \(d\).
The same source supplies a specific even integral \(W\) of order \(d\)
with \(W^{\mathsf T}W=nI\).

**Minimum distance for the prescribed transport.** Let \(a_1,\ldots,a_4\)
be the four quaternion coefficients of \(W/\sqrt n\), with
\(\sum a_l^2=1\), and let \(L=\sum |a_l|\). Among sign matrices
satisfying \(XC^{\mathsf T}=BW\) and \(B^{\mathsf T}X=WC\), the
minimum edit distance from \(A\) is
\[
                   (L/2+o(1))\,n^{3/2}.
\]
Here \(1\le L\le2\) can depend on the order and the chosen quaternion.
One can attain this asymptotic distance while all but at most
\(2^d\) singular values differ from \(\sqrt n\) by at most
\(n^{1/4+o(1)}\). The following bounds control every singular
value at an additional cost depending on the requested accuracy.

**The distance bound.** For every odd integer \(1\le k<d\) there is a
sign matrix \(X\) satisfying
\[
  XC^{\mathsf T}=BW,\qquad B^{\mathsf T}X=WC,\qquad
  \operatorname{dist}(A,X)\le O(k n^{3/2}).                     \tag{1}
\]
Let \(A_*=A+B(W+D^{\mathsf T})C/n\), the real matrix transporting these
panels and agreeing with \(A\) on their orthogonal complements. The
same output also satisfies
\[
 \max\left\{\|X-A_*\|_{\rm op},\ \max_i |\sigma_i(X)-\sqrt n|\right\}
     \le 2(1+o(1))k2^{-k}\sqrt n+n^{1/4+o(1)}.                 \tag{2}
\]
Alternatively, one can remove the first term of (2) and use at most
\(O(\sqrt d\,n^{3/2})\) edits. The constants and the \(o(1)\) estimates
are uniform in the stated range of \(k\). Every sign matrix obeying
the first two equations of (1) must change at least
\((\sqrt n-\sqrt d)/2\) entries in every row and in every column.

Thus for fixed \(0<\epsilon<1/2\) and all sufficiently large \(n\)
one can achieve relative error at most \(\epsilon\) at a cost
\(O((1+\log(1/\epsilon))n^{3/2})\). One can also let the relative error
tend to zero while the cost grows above \(n^{3/2}\) by an arbitrarily
slowly diverging factor. The two equations in (1) imply
\(XX^{\mathsf T}B=nB\) and \(X^{\mathsf T}XC^{\mathsf T}=nC^{\mathsf T}\).
On the other \(n-d\) directions the conclusion is (2).
The [earlier construction](prescribed_hadamard_corner.md#repairing-the-deficient-subspaces-on-both-axes)
gives the same exact panel equations with \(O(d n^{3/2})\) edits and
also treats a normalized border.

## Why the transport requires so many changes

The donor gives \(B^{\mathsf T}B=CC^{\mathsf T}=nI\) and
\(AC^{\mathsf T}=-BD^{\mathsf T}\). For a row \(b\) of \(B\), the
required change in its panel score has length
\[
  \|b(W+D^{\mathsf T})\|_2
        \ge \|bW\|_2-\|bD^{\mathsf T}\|_2
        =\sqrt d(\sqrt n-\sqrt d).
\]
Flipping one sign changes that score by twice a column of \(C\), of
length \(2\sqrt d\). The triangle inequality proves the row bound,
and transposition gives the column bound. This lower bound concerns
the specified two-sided transport from the chosen crop.

## A kernel for the panel signatures

For odd \(k\) use a real function \(f\) on the sign cube of dimension
\(d\), normalized using the uniform probability measure. Its degree-one
Walsh coefficients equal one, its even coefficients vanish, and each
remaining coefficient has magnitude at most \(k2^{-k}\). It also
satisfies \(\mathbb E|f|\le2k\). Such approximations to the linear
function are used in the proof of Pisier's inequality.
[Iyer, Rao, Reis, Rothvoss and Yehudayoff, Lemma 4](https://homes.cs.washington.edu/~anuprao/pubs/Pisier.pdf#page=4)

For completeness, let \(t_j=\tfrac12\cos(j\pi/k)\), \(0\le j\le k\),
and let \(w_j\) be the derivative at zero of the Lagrange cardinal
polynomial for \(t_j\). Then
\(\sum_j w_j p(t_j)=p'(0)\) through degree \(k\). The nodal polynomial
\(q(t)=\prod_j(t-t_j)\) is even, so
\(w_j=-q(0)/(q'(t_j)t_j^2)\) alternates in sign. Applying the
identity to the Chebyshev polynomial \(T_k(2t)\), which takes the
alternating values \((-1)^j\) and has derivative of absolute value
\(2k\) at zero, gives \(\sum|w_j|=2k\). Set
\[
             f(x)=\sum_{j=0}^k w_j\prod_{r=1}^d(1+t_j x_r).
\]
Each product is nonnegative and has mean one. A coefficient of degree
\(a\) equals \(\sum_j w_j t_j^a\). These moments vanish for even
\(a\) by reflection, have the asserted values through degree \(k\),
and have magnitude at most \(2k\,2^{-k-1}\) for \(a>k\).
For the alternative estimate use \(f(x)=\sum_r x_r\), whose mean
absolute value is at most \(\sqrt d\) and whose higher coefficients vanish.
Write \(m=2k\), \(\lambda=k2^{-k}\) for the first kernel and
\(m=\sqrt d\), \(\lambda=0\) for the second. In both cases
\(\|f\|_\infty+\sum_S|\widehat f(S)|=n^{o(1)}\), by the above
coefficient bounds and \(2^d=n^{o(1)}\).

Switch the retained rows and columns of the donor so each row of \(B\)
and each column of \(C\) has first coordinate one. The projective
signature estimate in the prescribed-corner proof gives each of the
\(G=2^{d-1}\) patterns multiplicity \((1+O(\delta))n/G\) on both
axes, where \(\delta=n^{-1/8+o(1)}\). Indeed its relative tolerance
is \(h^{-1/8}\) before the removal of at most \(d\) indices per class.
These sign switches preserve distances and singular values.
[Signature estimate](prescribed_hadamard_corner.md#prescribing-the-corner-on-both-axes)

The characters indexed by odd subsets of \(\{1,\ldots,d\}\) restrict
to a full orthonormal basis on these \(G\) representatives: each
subset of the last \(d-1\) coordinates has a unique odd extension.
Let \(U,V\) evaluate this basis on the rows of \(B\) and columns of
\(C\), respectively. Both have norm at most
\(\sqrt{(1+O(\delta))n}\), by grouping equal signatures. Distinct
character columns on the same axis have scalar product \(O(n\delta)\).

Write \(W/\sqrt n=\sum_{l=1}^4 a_l S_l\) where \(S_l\) are signed
permutation matrices and \(\sum_l|a_l|\le2\). Take an integral quaternion of norm \(n/4\). Each diagonal block
of the prescribed \(W\) is twice its left multiplication matrix. Its four coefficient matrices
are signed permutations, and the four normalized coefficients have
squared sum one. For row signature \(b_i\) and column signature
\(c_j\), let the \(r\)th coordinate of \(x_{ijl}\) be
\((b_i)_r(S_lc_j)_r\). Define
\[
 J_{ij}=\frac1{\sqrt n}\sum_l a_l f(x_{ijl})+
                       \frac{(BD^{\mathsf T}C)_{ij}}{n},\qquad
 J_0=\frac{B(W+D^{\mathsf T})C}{n},\qquad R=J-J_0 .
\]
The degree-one part gives \(BWC/n\). For the remaining odd degrees
a signed permutation permutes the characters within each degree and
may reverse their signs. Hence \(R\) factors as \(1/\sqrt n\) times
\(U\), a sum of four signed, weighted permutation matrices with
coefficient norm at most \(2\lambda\), and \(V^{\mathsf T}\). In particular
\[
             \|R\|_{\rm op}\le2(1+O(\delta))\lambda\sqrt n.
\]
The uniform-pattern average of \(|f(b_i\mathbin{\circ}S_lc_j)|\) on
either axis is at most \(m\), since \(|f|\) is unchanged by a common
sign reversal. Thus \(\sum_{ij}|J_{ij}|=O(m n^{3/2})\), including
the \(O(d^{3/2}/n)\) second term per cell. Also
\(\|J\|_{\max}\le n^{-1/2+o(1)}\).

Put \(P=BB^{\mathsf T}/n\), \(Q=C^{\mathsf T}C/n\), and denote
their complementary projections by \(P^\perp,Q^\perp\). A high-degree
character column \(u\) of \(U\) satisfies \(\|Pu\|_\infty=O(d\delta)\),
since the columns of \(B\) are the degree-one characters. The same
holds on the other axis. Summing the absolute Fourier coefficients in
the factorization of \(R\) gives
\[
 \|P^\perp R Q^\perp-R\|_{\max}
     \le n^{-1/2+o(1)}\bigl(d\delta+d^2\delta^2\bigr)
     =o(n^{-1/2}).                                                \tag{3}
\]

## Preserving both panel equations inside the sign cube

The matrix \(A+J_0\) already has the required panel scores. On the
complementary subspaces its singular values are \(\sqrt h\), and on
the panel spaces they are \(\sqrt n\). Any correction
\(P^\perp T Q^\perp\) preserves both equations.

Set \(S=A\mathbin{\circ}|J|\), with entrywise absolute value and
product. The square \(A+J-S\) lies in the sign cube for large \(n\).
The weights \(|J_{ij}|\) are constant on each signature rectangle.
Each block of \(A\) has operator norm at most \(\sqrt h\). Comparing
the norms of the \(G\) input and output blocks by Cauchy–Schwarz yields
\[
            \|S\|_{\rm op}\le G\sqrt h\,\|J\|_{\max}=n^{o(1)}.
\]
To make the shrink preserve the panel scores, let
\[
 u_i=\sqrt{d/n}\|(SQ)_{i,:}\|_2,\qquad
 v_j=\sqrt{d/n}\|(PS)_{:,j}\|_2.
\]
Since every diagonal of \(P,Q\) equals \(d/n\),
\(|(SQ)_{ij}|\le u_i\), \(|(PS)_{ij}|\le v_j\), and
\(\|PSQ\|_{\max}\le(d/n)\|S\|_{\rm op}\).
Both \(u,v\) have maximum at most \(n^{-1/2+o(1)}\) and sum at most
\(d\|S\|_{\rm op}=n^{o(1)}\), by the Frobenius norm bound for a rank
\(d\) compression.

Use the additional inward displacement
\[
 T=\operatorname{diag}(u)A+A\operatorname{diag}(v)+2A/\sqrt n.
\]
Then \(\|P^\perp TQ^\perp-T\|_{\max}=o(n^{-1/2})\).
For example every entry of \(P\operatorname{diag}(u)A\) has magnitude
at most \((d/n)\sum_i u_i\), since \(|P_{ij}|\le d/n\).
Also \(PA=AQ=-BD^{\mathsf T}C/n\) has maximum norm at most
\(d^{3/2}/n\), giving the claim for \(\operatorname{diag}(u)A Q\)
and for the uniform term. For the two-sided projection of
\(\operatorname{diag}(u)A\) apply \(P\), of maximum absolute row sum at
most \(d\), to \(\operatorname{diag}(u)A Q\). The column argument is
the transpose. Finally \(\|T\|_{\rm op}\le n^{o(1)}\) by the maximum
bounds on \(u,v\).

Now take
\[
                 Y=A+J_0+P^\perp(R-S-T)Q^\perp .
\]
It has the prescribed panel scores. Relative to \(A+J-S-T\), (3)
and the shrink estimates allow entrywise error at most
\(u_i+v_j+o(n^{-1/2})\). The term \(T_{ij}\) moves toward zero from
the nearby sign by \(u_i+v_j+2/\sqrt n\). Thus \(Y\) has cube slack
at least \(1/\sqrt n\) and remains within \(n^{-1/2+o(1)}\) of \(A\)
in every entry. The estimates on \(J,u,v\) also give
\(\sum_{ij}|Y_{ij}-A_{ij}|=O(m n^{3/2})\).
Since \(Y-A_*=P^\perp(R-S-T)Q^\perp\), the same estimates bound \(\|Y-A_*\|_{\rm op}\). Its singular values differ from \(\sqrt n\) by at most
\(2(1+O(\delta))\lambda\sqrt n+n^{o(1)}\), using the bounds on
\(R,S,T\) and \(\sqrt h-\sqrt n\).

## Rounding without losing the exact scores

Apply the [integer block-margin construction](prescribed_hadamard_corner.md#repairing-the-deficient-subspaces-on-both-axes)
to \((\mathbf 1\mathbf 1^{\mathsf T}-Y)/2\). Its hypotheses
are the same two panel equations, the quaternion parity of \(W\),
and the class multiplicities above. Rounding the block totals with
a lattice right inverse, then rounding cumulative row and column
degrees, changes the fractional matrix by \(O(dG^2/n)=n^{-1+o(1)}\)
in each entry. The slack just proved absorbs this adjustment. Its
operator norm is at most \(O(dG^2)=n^{o(1)}\), and its total absolute
entry change is \(n^{1+o(1)}\). Every block now has feasible integer
margins whose weighted sums give exactly the indicated panel scores.

Use independent fixed-margin rounding martingales on the blocks.
The fractional variance of each full line is at most
\(n^{1/2+o(1)}\) by the maximum distance to the nearest donor sign.
The common-clock estimate for the blocks consequently gives operator
error \(n^{1/4+o(1)}\) with probability at least \(1-n^{-2}\). This
proves the spectral estimate on that event. The martingales preserve
the fractional means. Since distance in a binary cell from a fixed bit
is affine, the expected total edit count is \(O(m n^{3/2})\). Markov's
inequality with factor two leaves positive probability for both bounds
to hold. Every outcome preserves both exact panel scores. Undoing the
initial switches yields (1) and (2) in the original coordinates.
[Fixed-margin spectral rounding](spectral_degree_rounding_diffusion.md) ·
[Common-clock block estimate](prescribed_hadamard_corner.md#repairing-the-deficient-subspaces-on-both-axes)

The [finite checks](../tests/test_sparse_panel_transport.py) verify the
kernel and projection identities and replay an explicit sign transport.

## The leading constant for the exact transport

In each four-coordinate block of \(bW\), its first coordinate is the
scalar product of those four signs with a signed permutation of
\(\sqrt n(a_1,\ldots,a_4)\). For a uniform block the probability of
absolute value \(L\sqrt n\) is at least \(1/8\), since at least two
opposite patterns attain it. In a uniformly chosen oriented pattern
the last \(d/4-1\) blocks are independent. The proportion of donor
rows lacking such a coordinate is at most
\((1+O(\delta))(7/8)^{d/4-1}=o(1)\). For all other rows,
\(\|b(W+D^{\mathsf T})\|_\infty\ge L\sqrt n-d\).
One sign change moves each score coordinate by at most two, so the
panel equations require at least \((L/2-o(1))n^{3/2}\) edits.

For the upper bound use the kernel
\[
 f(x)=2^{d-1}\bigl(\mathbf1_{\{x=\mathbf1\}}
                    -\mathbf1_{\{x=-\mathbf1\}}\bigr).
\]
Its odd Walsh coefficients are all one, its even coefficients vanish,
and \(\mathbb E|f|=1\). All projection and rounding arguments above
apply, since \(2^d=n^{o(1)}\). Keep the same \(u,v\), and change
the uniform term in \(T\) from \(2A/\sqrt n\) to \(2n^{-9/16}A\).
Indeed (3) is \(n^{-5/8+o(1)}\) here, while the other projected
errors beyond \(u_i+v_j\) are \(n^{-1+o(1)}\). The resulting slack
of at least \(n^{-9/16}\) still exceeds the integer block adjustment.

The pattern counts give
\(\sum_{ij}|J_{ij}|\le (L+o(1))n^{3/2}\). For the first term of
\(J\), sum the absolute coefficients \(|a_l|\) and use the uniform
mean one in each row to relative accuracy \(O(\delta)\). The second
term has total magnitude \(O(nd^{3/2})\). Also
\[
  |\langle A,J\rangle|\le G n\sqrt h\,\|J\|_{\max}=n^{1+o(1)}.
\]
On a signature rectangle of size \(n_e\) by \(m_f\) the sum of the
donor entries has absolute value at most \(\sqrt{h n_e m_f}\).
Summing the bounds uses
\(\sum_e\sqrt{n_e}\,\sum_f\sqrt{m_f}\le Gn\).

The fractional Hamming cost of \(A+J-S\) is exactly
\((\sum_{ij}|J_{ij}|-\langle A,J\rangle)/2\), because a bit
corresponding to a sign of mean \(y\) differs from a fixed sign
\(a\) with probability \((1-ay)/2\).
The total cost of the two adaptive shrinks and their projection errors
is \(o(n^{3/2})\), using \(n(\sum u_i+\sum v_j)=n^{1+o(1)}\), the
new uniform floor and (3). The integer adjustment also costs
\(n^{1+o(1)}\). The expected distance after all rounding is consequently
at most \((L/2+o(1))n^{3/2}\).

The higher-degree term \(P^\perp RQ^\perp\) has rank at most \(G\).
All other changes from \(A+J_0\) have operator norm
\(n^{1/4+o(1)}\) with probability at least \(1-n^{-2}\).
Singular-value interlacing under a rank-\(G\) perturbation leaves
all but at most \(2G\) singular values within that distance of
\(\sqrt n\). Conditioning the nonnegative edit count on this event
can raise its expected upper bound by at most the factor \(1/(1-n^{-2})\).
An outcome in the event therefore attains the claimed leading term.
The result leaves exact Hadamard existence at the prescribed width open.
