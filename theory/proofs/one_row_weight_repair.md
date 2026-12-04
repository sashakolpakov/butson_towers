# A one-row repair from an isotropic sign law

Let \(4\mid n\) and let \(\mu\) be an isotropic probability law on
projective sign rows, with \(\ell_x=n\mu(x)\le1\). Form \(B\) from
its \(n\) heaviest distinct directions and set \(t=\sum_{x\notin B}\ell_x\).
If \(t<2\), \(B\) gives a Hadamard matrix after at most one row
replacement. The new row can be read from \(B\) and can lie outside
the support. The [column probability bound](isotropic_row_rounding.md#a-column-estimate-for-the-rounding-error)
therefore proves existence whenever \(2p_c<(1-e^{-2})s_\nu\).
For pairwise correlations \(o(n)\) uniformly among distinct directions,
any fixed column failure rate below \((1-e^{-2})/4\) suffices.
Without separation, \(p_c<(1-e^{-2})/n\) suffices.

## Reading the replacement from the Gram matrix

Write \(\delta_i=1-\ell_i\) on the selected rows. Their deficits and
the weights of the omitted rows both sum to \(t\). By isotropy, the
difference of the two corresponding weighted sums of row outer products
is \(G-nI\), where \(G=B^{\mathsf T}B\). Every off-diagonal entry
is an even integer of magnitude at most \(2t<4\). Partition the columns
by the parity of their number of minus signs. Within either part the
correlations are divisible by four, hence zero. Across the parts they
are \(2\) or \(-2\). If one part is empty, \(B\) is already Hadamard.

The signs in the rectangular cross block factor into row signs times
column signs. If any two-by-two rectangle had sign product \(-1\),
take the sum of its four entries with their own signs as coefficients.
The result is eight. Evaluated on any sign-row outer product this
sum has absolute value at most two, since the four terms have negative
product. On \(G-nI\) it would therefore be at most \(4t<8\).
Fixing one row and one column gives the factorization, also when one
part is a singleton. Switch column signs to make the cross block positive.
With \(w=\mathbf1_n\) and \(v\) equal to one on the first part and
minus one on the other, the new Gram is
\[
                 G=nI+ww^{\mathsf T}-vv^{\mathsf T}.
\]
A row equal to \(\pm w\) can now be replaced by \(v\), after which
one undoes the column switches. We prove that such a row occurs.

## Why the required row occurs

Append \(v\) to get \(Z\). Denote its rows, as vectors, by \(z_i\)
and put \(u_i=z_i^{\mathsf T}w/n\). The inverse of
\(Z^{\mathsf T}Z=nI+ww^{\mathsf T}\) is \((I-ww^{\mathsf T}/(2n))/n\).
The rank-one projector perpendicular to the columns of \(Z\) thus has
diagonal \(u_i^2/2\). Its spanning unit vector has entries
\(\epsilon_i u_i/\sqrt2\), where \(\epsilon_i=\pm1\). The projector
formula yields
\[
 z_i^{\mathsf T}z_j/n
 =\mathbf1_{\{i=j\}}+(1-\epsilon_i\epsilon_j)u_i u_j/2.
\]
Each sign class \(F\) is an orthogonal family and
\(\sum_{i\in F}u_i z_i=w\). Indeed the two sums agree by
perpendicularity to \(Z\), and together give \(Z^{\mathsf T}Zw/n=2w\).
In particular \(\sum_{i\in F}u_i^2=1\).

If \(F\) has no constant row then \(\sum_{i\in F}|u_i|\ge2\).
Orient any two rows to have nonnegative sums. They agree in exactly
half the coordinates by orthogonality, giving \(|u_i|+|u_j|\le1\).
If \(c=\max |u_i|\le1/2\), then \(1=\sum u_i^2\le c\sum|u_i|\).
If \(1/2<c<1\), the other magnitudes are at most \(1-c\), so their
sum is at least \((1-c^2)/(1-c)=1+c\).

Give the appended row weight zero and deficit one, and set
\(d_F=\sum_{i\in F}\delta_i\). The matrix formed by weighting the
rows of \(Z/\sqrt n\) by \(\sqrt{1-\delta_i}\) has column Gram
bounded above by the identity, by isotropy. Its row Gram obeys the
same bound. Subtract the row Gram from the identity. In each class
its diagonal block is \(\operatorname{diag}(\delta_i)\), and its
cross block is the negative outer product of the two vectors with
entries \(\sqrt{1-\delta_i}\,u_i\). Add \(\eta I\), \(\eta>0\), and
take the Schur complement. This gives
\[
 S_+(\eta)S_-(\eta)\le1,\qquad
 S_F(\eta)=\sum_{i\in F}\frac{(1-\delta_i)u_i^2}{\delta_i+\eta}
   =(1+\eta)\sum_{i\in F}\frac{u_i^2}{\delta_i+\eta}-1 .
\]
If neither class contained a constant row, Cauchy–Schwarz would
give \(\lim_{\eta\downarrow0}S_F(\eta)\ge4/d_F-1\) for each,
interpreted as infinity when \(d_F=0\). Both bounds are positive
because \(d_++d_-=1+t<3\). Their product being at most one would
imply \((4-d_+)(4-d_-)\le d_+d_-\), hence \(d_++d_-\ge4\).
This contradiction supplies the constant row. It is one of the
original rows because the appended row \(v\) is nonconstant.

## Testing a square without an input law

There is also a sufficient test using only the proposed sign square
\(B\). Find \(0\le\ell_i\le1\) such that
\[
 R=nI-B^{\mathsf T}\operatorname{diag}(\ell_i)B\succeq0,\qquad
 t=\sum_{i=1}^n(1-\ell_i)<4(\sqrt2-1).
\]
These are semidefinite constraints with a linear objective \(t\).
They imply the same deterministic repair. To prove this, the diagonal
of \(R\) is \(t\). If \(t=0\), \(R=0\) and \(B\) is Hadamard. For
\(t>0\), \(R/t\) is a Gram matrix of unit vectors, hence
\(|R_{jk}|\le t\). The bound \(|G_{jk}|\le2t<4\) for \(j\ne k\)
and the parity partition still hold. On a rectangle with sign product
\(-1\), the signed sum of the four entries of \(R/t\) has magnitude at
most \(2\sqrt2\). In fact, after orienting its vectors, the sum has
the form \(\langle u,z+z'\rangle+\langle u',z-z'\rangle\);
\(\|z+z'\|+\|z-z'\|\le2\sqrt2\) by the parallelogram identity.
The four Gram correlations of \(B\) would therefore give
\(8\le(2+2\sqrt2)t\), contrary to the stated threshold. The cross
signs factor again. The second part of the proof only used the
weighted column Gram inequality, so it applies unchanged to locate
the row to replace.

The [coordinated two-source square](coordinated_two_source_pairs.md)
does not satisfy this test. An extra column has a correlation of
magnitude \(a\sim n/2\) with an old column. Thus any such scaling
requires \(t\ge a/2\), whatever its two pair-failure probabilities.

## Recovery from samples alone

Suppose \(t<2\) and the sampler supplies squares without revealing the
list of row weights. There is a verified recovery algorithm with
single-draw success probability at least \(1-2^7/7!>0.974\). For
\(n\ge8\), try deleting up to seven sampled rows. For each orthogonal
remaining set, seek a sign basis of its perpendicular complement. This
last step has bounded search size: in a space of dimension \(j\le7\),
restriction to some \(j\) coordinate positions is injective, so all
sign vectors in it arise from at most \(2^j\) assignments. Test these
vectors and the final Gram over the integers. Trying all deletions
gives polynomial time for fixed seven.

To see the guarantee, let \(K\) count sampled directions outside the
unknown set of the \(n\) heaviest. Its generating polynomial is
\(\det(I+(z-1)M)\), where \(M=\sum_{x\notin B}\mu(x)xx^{\mathsf T}\).
This is the determinant-weighted moment identity applied with scalar
weight \(z\) outside the set and one inside. We have \(0\preceq M\preceq I\)
and \(\operatorname{tr} M=t\). The seventh binomial moment of \(K\)
is the seventh elementary symmetric polynomial in these eigenvalues,
at most \(t^7/7!\) by expanding \((\operatorname{tr} M)^7\).
Hence \(\Pr(K\ge7)\le t^7/7!\). On \(K\le6\), discard those outside
rows and, if present, the one original row changed by the repair.
All remaining rows lie in the Hadamard basis proved above. One of
the tested complements therefore has a sign basis. With independent
draws the probability of missing every time in \(r\) trials is at
most \((2^7/7!)^r\). In particular \(O(\log n)\) draws give success
probability tending to one under the single bound \(t<2\) at each order.

A faster implementation can branch on the two ends of a failed
row pair, stopping each branch at seven deletions or as soon as the
remaining rows are mutually perpendicular. Every such partial matrix
missing at most seven rows is completable at \(4\mid n\) by Verheiden's
theorem. This reduces the number of deletion branches to at most
\(2^7\) leaves. The polynomial algorithm and its probability proof
above do not require the completion theorem.
[Verheiden, Caltech thesis](https://thesis.caltech.edu/2899/)
