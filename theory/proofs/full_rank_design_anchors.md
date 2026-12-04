# Nonsingular sign squares with a linear number of fully orthogonal rows and columns

For some absolute \(c>0\), every sufficiently large multiple of four \(n\)
admits a nonsingular \(n\times n\) sign matrix with at least \(cn\) rows
orthogonal to all other rows and at least \(cn\) columns orthogonal to all
other columns. We use the constants and notation of
[the linear anchor construction](linear_design_anchors.md). We change its
filler, add a bounded even correction to its matrix \(G\) of block sums,
and choose the circulant in each ordinary \(M\times M\) block. The first
two sections use real matrices, kernels and transposes throughout.

## Duplicating the panel stack

Recall \(n=k+Mq,\ M=3^m\) odd and fixed. On either axis the library
starts with \(J\) panels, each of width \(k\). Append a second identical
copy of this entire stack immediately after it. Let \(S\) be the coordinates
of both stacks and \(F\) those of the remaining filler, of width
\(f=q-2Jk\). The original selectors and all \(k\) designated positions
still belong to the first stack. Since \(q/k>A\) and
\(J\le7+2\log_2 s+2\lceil\log_2t\rceil\), the chosen constants give
\(f>8k\) and \(4\mid f\). Each of the three almost equal Hadamard orders
summing to \(f\) in the original filler construction exceeds \(2k\).
Take \(2k\) distinct rows in each panel, using \(k\) for \(W_{C,F}\)
and the other \(k\) for \(W_{R,F}\). Normalize each library's first row
by its own column signs. There is now a diagonal sign matrix \(J_F\),
the product of the two gauges, such that
\[
 W_{C,F}J_F W_{R,F}^{\mathsf T}=0 .
\]
Here the extra index \(F\) denotes restriction to the filler columns.

The modified libraries satisfy all hypotheses of the original block-sum
formula, including \(W_\sigma W_\sigma^{\mathsf T}=qI\) and a constant
first row. The formula gives an odd, entrywise bounded matrix \(G\) with
\[
 W_CG=-EW_R,\qquad GW_R^{\mathsf T}=-W_C^{\mathsf T}E. \tag{1}
\]
On \(F\times F\) all its terms vanish except the outer product of the two
null vectors of all-ones parity, each of which equals one on \(F\).
Thus \(G_{F,F}={\bf1}{\bf1}^{\mathsf T}\).

## A bounded even correction

The fresh unit-weight panel pairs are chosen identically on both axes,
including their column signs after normalization. Their right inverses
\(U_\sigma=P_{\sigma,*}/2\) satisfy
\[
 W_\sigma U_\sigma=I,\qquad U_C=U_R,\qquad U_\sigma^{\mathsf T}U_\sigma=I/2 .
\]
They vanish on the second stack and on \(F\). Set \(K_\sigma=I-U_\sigma W_\sigma\)
and let \(P_\sigma=I-W_\sigma^{\mathsf T}W_\sigma/q\) be the orthogonal
projection onto \(\mathcal H_\sigma=\ker W_\sigma\). Then
\({\rm im}\,K_\sigma=\mathcal H_\sigma,\ \ker K_\sigma={\rm im}\,U_\sigma\)
and \(K_\sigma^{\mathsf T}P_\sigma=K_\sigma^{\mathsf T}\).

For each coordinate \(i\) of the first stack choose a variable \(d_i\).
Place \(d_i\) on that coordinate and \(-d_i\) on its duplicate in a diagonal
matrix \(D_S\) supported on \(S\). Extend \(J_F\) by zero outside \(F\)
and put \(D=D_S+J_F\). Then \(W_CD W_R^{\mathsf T}=0\) for every
choice of the variables, by duplication and the filler identity. Put
\[
 G'=G+4K_C D K_R^{\mathsf T}.
\]
It still satisfies (1). The correction expands to
\(4D-4U_CW_C D-4D W_R^{\mathsf T}U_R^{\mathsf T}\). Each row of \(U_\sigma\)
contains at most one nonzero entry, a signed half. Hence for ternary
\(d_i\in\{-1,0,1\}\) the correction is even integral, with entrywise
bound eight. The new \(G'\) remains odd with \(|G'_{ij}|<M\) by choosing
the fixed \(M\) sufficiently large.

To prove invertibility, (1) makes \(G'\) map \({\rm im}\,W_R^{\mathsf T}\)
isomorphically onto \({\rm im}\,W_C^{\mathsf T}\), and \(\mathcal H_R\)
into \(\mathcal H_C\). We examine its restriction to the latter spaces.
First choose all \(d_i=x\), so \(D_S=xJ_S\), where \(J_S\) is \(+1\) on
the first stack, \(-1\) on the second, and zero on \(F\). The coefficient
\(4K_CJ_SK_R^{\mathsf T}\) has rank \(|S|-k\). Indeed the \(S\)-parts
of the outputs of \(K_R^{\mathsf T}\) exhaust the space there perpendicular
to \(U_R\). They belong to it since \(U_R\) is supported on \(S\), and
every vector supported on \(S\) in this perpendicular space is fixed by
\(K_R^{\mathsf T}\). After application of \(J_S\), that subspace has
zero intersection with \({\rm im}\,U_C=\ker K_C\), since
\(U_R^{\mathsf T}J_SU_C=I/2\). Restricting the input to \(\mathcal H_R\)
does not change the image, since \(K_R^{\mathsf T}P_R=K_R^{\mathsf T}\).

The right and left kernels of the coefficient within the indicated
\(\mathcal H_\sigma\) are respectively \(P_R\mathbb R^F\) and
\(P_C\mathbb R^F\): for \(v\) supported on \(F\), we have
\(K_\sigma^{\mathsf T}P_\sigma v=v\), which \(J_S\) kills. Each
\(P_\sigma\) is injective on this coordinate space, since a vector in
\({\rm im}\,W_\sigma^{\mathsf T}\) supported on \(F\) vanishes on the
invertible crossing panel and must be zero. The dimension \(f\) thus
accounts for each whole kernel. In these coordinates the constant part
of the restricted pencil is
\[
 4J_F+(P_CGP_R)_{F,F}
 =4J_F+{\bf1}{\bf1}^{\mathsf T}+q^{-1}W_{C,F}^{\mathsf T}E W_{R,F}. \tag{2}
\]
The projection identity follows by expanding \(P_CGP_R\) and using (1).
The two terms after \(4J_F\) in (2) have the form
\(W_{C,F}^{\mathsf T}B W_{R,F}\), since the first row of either library
is ones. On \(F\), \(J_F^2=I\) and \(W_{R,F}J_FW_{C,F}^{\mathsf T}=0\).
Thus \(J_F W_{C,F}^{\mathsf T}B W_{R,F}\) squares to zero, and (2)
is invertible.

Split off the left and right kernels of the coefficient of \(x\) in
bases of \(\mathcal H_C,\mathcal H_R\). The determinant coefficient
of degree \(|S|-k\) equals, up to a nonzero change-of-basis factor, the
determinant of the nonsingular coefficient block times the determinant
of (2). Thus \(\det G'\) is a nonzero polynomial in the \(d_i\). Each
\(d_i\) makes a rank-at-most-two contribution, so its individual degree
in the determinant is at most two. Successive univariate interpolation
gives a point in \(\{-1,0,1\}^{Jk}\) with \(\det G'\ne0\).

There is also a successive deterministic choice. With the remaining
variables all set equal to one indeterminate, keep the determinant
nonzero as a polynomial while fixing the next variable to a ternary value.
If all three choices failed, interpolation in that variable would contradict
the previous nonzero specialization. These tests may use \(\det G'\) in
the original rational coordinates.

## Filling the nonconstant character spaces

For each block \((r,c)\) put \(w=(M+G'_{c,r})/2\), which lies between
one and \(M-1\). Use a circulant with plus positions
\(\{0,\ldots,w-2\}\cup\{w\}\) modulo \(M\), taking the first interval
empty at \(w=1\). Its plus-set polynomial is
\(f_w(z)=\sum_{j=0}^{w-2}z^j+z^w\). If \(f_w(z)=0\) with \(|z|=1\)
and \(z\ne1\), then
\[
 (z-1)f_w(z)=z^{w-1}(z^2-z+1)-1=0 .
\]
Hence \(|2\operatorname{Re}z-1|=1\), so \(z=1\) or \(z=\pm i\).
No nontrivial \(M\)-th root is a zero. At each such root the sign
circulant has coefficient \(2f_w(z)\), since the constant vector has
coefficient zero there.

Apply a cyclic shift \(h_{r,c}\) to each circulant. Under the same
Fourier convention on both axes, the transform on each nonconstant
character has a \(q\times q\) matrix with entries \(2f_w(z)z^{h_{r,c}}\).
Reversing the convention conjugates all entries. The designated
coordinates couple only to the constant character because their entries
are constant on ordinary classes. Fix all off-diagonal shifts arbitrarily.
Choose the diagonal shifts in order, so each leading principal minor is
nonzero at one primitive \(3^a\)-th root for every \(1\le a\le m\).
The empty minor is one. At each step the new minor is affine in
\(z^{h_{ii}}\), with nonzero coefficient given by the preceding minor
times \(2f_w(z)\). For each \(a\) at most one residue of \(h_{ii}\)
modulo \(3^a\) is excluded. The excluded fraction modulo \(M=3^m\)
is at most \(\sum_{a=1}^m3^{-a}<1/2\), so a single shift works
simultaneously. The final determinants are nonzero at every nontrivial
character by Galois conjugacy within each order.

The constant-character restriction has zero kernel as well. A kernel
vector has zero entries at the designated columns, since those columns
are mutually orthogonal and orthogonal to all ordinary columns and each
has squared norm \(n\). A constant-character kernel vector then takes
values \(v_c\) on the ordinary classes \(c\). Its output on the ordinary
row classes is \(G'^{\mathsf T}v\), so \(v=0\). This accounts for the whole
complexification and proves the real sign matrix is nonsingular.

Every block retains its prescribed row and column sums, so exactly the same
\(k\ge cn\) designated lines on both axes are fully orthogonal. Indeed the
new entrywise bound \(2000(1+A)^2+8\) still gives
\(Mk+\sum_c(G'_{c,r})^2<n/2\) and the corresponding column estimate.
Every other line therefore fails a same-class pair, by the class-sum
argument of the linear anchor construction. This determinant proof gives
no uniform lower bound for the smallest singular value.

For this choice of correction some singular values can be evaluated
exactly. Take \(v\) supported on \(F\) with \(W_{C,F}v=0\) and
\(W_{R,F}J_Fv=0\). These two row spaces are orthogonal and each has rank
\(k\), so this space has dimension \(f-2k\). The original filler formula
gives \(G^{\mathsf T}v=GJ_Fv=0\). Both vectors have coordinate sum zero,
the designated selectors vanish there, and the corresponding libraries
annihilate them. Also \(K_C^{\mathsf T}v=v,\ K_RJ_Fv=J_Fv\), and on
reversing the axes \(K_R^{\mathsf T}J_Fv=J_Fv,\ K_Cv=v\).
It follows that \(G'^{\mathsf T}v=4J_Fv,\ G'J_Fv=4v\). Embedding \(v\)
and \(J_Fv\) as normalized ordinary class means, zero on designated
positions, gives the same equations for the full sign square and its
transpose. Thus its singular value \(4\) has multiplicity at least
\(f-2k\), for every grid choice and every set of block shifts above.

The full-rank examples also retain a large singular value. On the filler
submatrix we have \(G'_{F,F}={\bf1}{\bf1}^{\mathsf T}+4J_F\), since the
right inverses vanish on \(F\). Compression to the normalized ordinary
class means therefore gives \(\|X\|_{\rm op}\ge f-4\). At each sign
endpoint the squared Frobenius norm of either Gram defect is at least
\(((f-4)^2-n)^2\) for large \(n\). Its diagonal is zero and each
failed ordered pair contributes at most \(n^2\). Thus on either axis
\[
 p\ge\frac{((f-4)^2-n)^2}{n^3(n-1)}=\Omega(1),
\]
since \(f>8k\) and \(k\ge cn\). Full rank and the two protected sets
alone therefore allow a positive fraction of failed pairs in this family.

## A continuous path from the fractional block means

There is a bounded continuous martingale from the blockwise fractional
matrix to a random sign square with the proved rank and clean lines.
Here the initial matrix has the design's exact designated lines and
constant entry \(G'_{c,r}/M\) throughout each ordinary block \((r,c)\).
The process uses a constructed nonsingular template \(X\) as input.

Let \(P\) rotate the \(M\) ordinary row positions in every class by one
place, fixing all designated row positions. For a probability vector
\(\rho\) on \(\mathbb Z/M\), put
\[
 X(\rho)=\left(\sum_{j=0}^{M-1}\rho_jP^j\right)X .
\]
The uniform vector gives the stated fractional matrix by the column sums
of each block. Start \(\rho\) there, run isotropic Brownian motion in the
affine span of the simplex up to its boundary, and iterate on the smallest
face reached until a vertex is hit. Each positive-dimensional face is
bounded, so its exit is almost surely finite. There are at most \(M-1\)
such stops. The result is a bounded martingale, and its terminal vertex
is uniform by the initial barycentric coordinates. Every \(X(\rho)\)
keeps both sets of block margins and the designated lines, so all \(k\)
designated lines remain orthogonal to all other lines on their axes.

In fact \(X(\rho_t)\) is nonsingular simultaneously at all \(t>0\)
almost surely, although \(X(\rho_0)\) is singular. On a nonconstant
character \(z\) of the row rotation, the factor multiplying \(X\) has
eigenvalue \(\sum_j\rho_j z^j\). On a fixed live face with at least
three distinct values \(z^j\) among its vertices, these roots on the
unit circle have two-dimensional real affine span. The eigenvalue thus
evolves as a planar Brownian motion with positive definite covariance
until the next face is reached. A point is polar for planar Brownian
motion, including at all strictly positive times when started at that
point. Indeed for standard planar Brownian motion started at radius
\(s\in(0,R)\), the harmonic logarithm gives probability
\(\log(R/s)/\log(R/\epsilon)\) of hitting radius \(\epsilon\) before
radius \(R\). Let \(\epsilon\downarrow0\) and then \(R\uparrow\infty\).
From the origin apply the result at any positive deterministic time,
where the law has a density, and then use a sequence of times decreasing
to zero. An invertible linear change handles any positive definite
covariance. If at most two distinct values occur, their convex hull excludes
zero because odd \(M\) precludes antipodal roots. The constant character
has eigenvalue one. Applying the strong Markov property over the finitely
many face intervals and taking the finitely many characters proves the
claim, including at exits. The terminal square is a common cyclic row
shift of \(X\) and has the template's ordinary pair failure counts.
