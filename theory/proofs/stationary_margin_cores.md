# Row swaps at stationary fractional cores

Let \(n=4m\ge8\), \(v=n-1\), \(k=2m-1\). Suppose \(x\in[0,1]^{v\times v}\)
has every row and column sum equal to \(k\). Write \(Q=I-J/v\),
\(Y=x-(k/v)J\), and set
\[
 D=YY^{\mathsf T}-mQ,\qquad D'=Y^{\mathsf T}Y-mQ,\qquad
 E=\|D\|_F^2=\|D'\|_F^2.
\]
The row defect is also \(xx^{\mathsf T}-mI-(m-1)J\). A constrained
first-order stationary point satisfies \(\langle DY,z-x\rangle\ge0\)
for every feasible \(z\), since the gradient on the margin space is
\(4DY\). The following results impose no limit on the number of entries
of \(x\) already equal to zero or one.

## The information in a single swap

Swapping any two rows gives a feasible endpoint. For \(u=e_i-e_j\) its
displacement is \(-uu^{\mathsf T}Y\). Hence at stationarity
\[
 u^{\mathsf T}(mD+D^2)u\le0,\qquad
 \|x_i-x_j\|_2^2\le 2m-\|D_i-D_j\|_2^2/m .                         \tag{1}
\]
Here \(YY^{\mathsf T}D=mD+D^2\) and \(Q u=u\). Column swaps give the
same inequalities for \(D'\). These chords are available even when
the face containing \(x\) has very few free directions.
[Energy gradient and swap directions](continuous_rectangle_descent.md)

## A rounding neighbourhood independent of energy

Round to a nearest binary matrix \(G\). Let \(l_i\) and \(l'_j\) be the
row and column sums of the entrywise rounding distances. Write
\(l_{(1)}\ge l_{(2)}\) for the largest two row sums. If
\[
              l_{(1)}+l_{(2)}\le1,\qquad \max_j l'_j<1 ,             \tag{2}
\]
then every constrained stationary point is itself a binary Hadamard
core. The transposed condition also suffices. In particular the result
holds when every line on both axes has total rounding distance at most
\(1/2\).

First, the rounded column margins are exact, since their deviations
are integers of modulus less than one. The same holds on the rows if
\(l_{(1)}<1\). If \(l_{(1)}=1\), every other row is integral, and the
last margin follows by summing the column margins. Thus \(W=x-G\)
has zero row and column sums. In each column, every \(|W_{ij}|\) is at
most \(l'_j/2\), since the positive and negative parts have equal sums.

For two rows of \(G\), their squared distance minus the corresponding
squared distance in \(x\) is strictly less than two. Indeed, where
their bits agree the contribution is nonpositive. Where the bits
differ, put \(t=|W_{ij'}|+|W_{jj'}|\) at that column \(j'\). The
contribution is \(2t-t^2\), and all those \(t\) sum to at most
\(l_i+l_j\le1\). This proves the strict bound even at equality in (2).
By (1), the binary squared distances are therefore less than \(2m+2\).
They are even since the binary row weights agree. Their average is
exactly \(2m\): summing over columns counts \(v k(v-k)\) disagreements
across unordered pairs. Every pair consequently has squared distance
\(2m\), making \(G\) a Hadamard core.

It remains to show that a stationary \(x\) equals this \(G\). Put
\(C=W^{\mathsf T}W\). For each column index \(j\),
\[
 \sum_b |C_{jb}|\le\sum_i |W_{ij}|l_i
         \le (l_{(1)}+l_{(2)})l'_j/2\le l'_j/2.
\]
The second inequality uses \(\sum_i |W_{ij}|=l'_j\) and the upper
bound \(l'_j/2\) on each summand's weight. Meanwhile
\(-D'_{jj}=\sum_i |W_{ij}|(1-|W_{ij}|)\ge(1-l'_j/2)l'_j\).
If \(W\ne0\), squaring these estimates over the columns gives
\(\|C\|_F<\|D'\|_F=\sqrt E\). Along \(G+tW\), the column defect is
\(t(D'-C)+t^2 C\) because \(G\) is exact. At \(t=1\) the directional
derivative toward \(G\) is \(-2E-2\langle D',C\rangle<0\). This
contradicts stationarity and proves (2).

## Integral lines and the rank of the remaining defect

Call a row integral if all its entries are bits. For two integral
rows \(i,j\), the diagonal defects vanish. Formula (1) gives
\[
       2mD_{ij}\ge\|D_i-D_j\|_2^2 .                                 \tag{3}
\]
Thus \(D_{ij}=0\) exactly when the two entire defect rows are equal.
Otherwise \(D_{ij}\) is a positive integer. Equal defect rows form
classes. Every pair from different classes contributes at least two
to \(E\), counting both orientations. If there are \(b\ge2\) integral
rows and \(E<2(b-1)\), there is only one class, since any nontrivial
partition has at least \(b-1\) pairs crossing its classes. The column
statement holds with the same energy.

Let \(R,C_0\) be the sets of rows and columns containing at least one
fractional entry, and let \(r=|R|,c=|C_0|\). Suppose
\[
                      E<2(\min(v-r,v-c)-1).                        \tag{4}
\]
Define \(U=\operatorname{span}\{Qe_i:i\in R\}\) and
\(V=\operatorname{span}\{Qe_j:j\in C_0\}\). By (3), \(D\) kills
the differences of integral coordinate rows. It also kills the
constant vector. Its range therefore lies in \(U\), the space of
zero-sum vectors constant outside \(R\). Likewise the range of \(D'\)
lies in \(V\).

There is a direct test on the known bits. If the column patterns
\(x[R,j]\) at the integral columns \(j\notin C_0\) affinely span
\(\mathbb R^r\), then \(E=0\). Indeed, if \(D\ne0\), take an
eigenvector \(u=\sum_{i\in R} a_i Qe_i\) with a nonzero eigenvalue.
The identity \(Y^{\mathsf T}D=D'Y^{\mathsf T}\) implies that
\(Y^{\mathsf T}u\in V\), including when its value is zero. It is
constant on all integral columns. Consequently \(\sum_{i\in R}a_i
x_{ij}\) is constant there, a nontrivial affine relation. This proves
the test. The analogous affine-span test on integral rows suffices
on its own as well.

There is also a bound depending only on the dimensions. Under (4),
if \(E<m^2\) and \(t=\operatorname{rank}D\), then
\[
 t(m-\sqrt E)\le
     \frac{[(v+1)/(2v)]^2\,rc}{(1-r/v)(1-c/v)}.                   \tag{5}
\]
For each singular value \(s\) of \(Y\) on the contrast space with
\(s^2\ne m\), the corresponding left and right singular vectors lie
in \(U,V\). There are \(t\) such values and each has \(s^2\ge m-\sqrt E\).
Thus the squared Frobenius norm of \(P_U Y P_V\), using orthogonal
projectors, is at least the left side of (5). To bound this norm above,
orthonormalize the columns of \(A=Q[:,R]\) and \(B=Q[:,C_0]\). The
two Gram matrices are \(I-J/v\) of sizes \(r,c\), with least
eigenvalues \(1-r/v,1-c/v\) when the sizes are positive. Also
\(A^{\mathsf T}YB=Y[R,C_0]\), whose entries have modulus at most
\((v+1)/(2v)\). Applying the inverse Gram square roots on the two
sides proves (5). If one size is zero the corresponding projector
is zero and the assertion holds directly.

In particular, at stationary points with \(E=o(n)\) and \(r,c=o(n)\),
each nonzero defect rank requires \(rc\ge(1-o(1))nt\). This constrains
how little of a core can remain fractional at low energy. The affine
span, rounding and dimension tests leave open the behaviour of
stationary points that fail all three. [Angular descent on faces](angular_face_diffusion.md)

## When rows and columns together cover the pins

Here \(R,C_0\) have a different role. Suppose every entry equal to zero
or one lies in a row of \(R\) **or** a column of \(C_0\). Put
\(r=|R|,c=|C_0|,k_0=\max(1,r,c)\), \(\lambda=\sqrt E\) and
\(H_0=1+\lambda/\sqrt m\). Consider the explicit conditions
\[
 \lambda\le m/2,\qquad r,c\le v/2,\qquad
 rc H_0^2/m\le 1/96,\qquad
 \lambda\left(256H_0^2 k_0/m+8\sqrt{k_0}/v\right)\le 1/16.         \tag{6}
\]
At a constrained stationary point satisfying (6), round all the cells,
convert to signs and add the usual border. The \(n-r\) full rows outside
\(R\), including the border, are mutually orthogonal. The \(n-c\) full
columns outside \(C_0\) are mutually orthogonal in the same square.
Thus either \(r\le7\) or \(c\le7\) suffices for existence at this order
by the completion theorem for a partial Hadamard matrix of deficiency
at most seven. [Verheiden, Theorem 4.5](https://thesis.caltech.edu/2899/)

For example, (6) holds at all sufficiently large orders along any
sequence with \(E=O(n)\) and \(r,c=o(\sqrt n)\). For bounded \(r,c\),
it holds even for \(E=o(n^{4/3})\). These are conditions on an actual
stationary point, with no assumption about an existing Hadamard matrix.

Work on the contrast space. Keep \(U=\operatorname{span}Q[:,R]\) and
\(V=\operatorname{span}Q[:,C_0]\) for these new sets. If \(u\perp U\)
and \(w\perp V\), both signs of a small displacement \(uw^{\mathsf T}\)
are feasible because all its possibly nonzero entries are in unpinned
cells. Stationarity therefore gives \(Y^{\mathsf T}Du\in V\).
All contrast singular values of \(Y\) lie between \(\sqrt{m-\lambda}\)
and \(\sqrt{m+\lambda}\). Write
\[
 B=\sqrt m\,Y^{-\mathsf T}Q[:,C_0],\qquad
 B_0=(I-P_U)B,\qquad W_0=\operatorname{range}B_0 .
\]
Inverses here act on contrasts and vanish on constants. The compression
of \(D\) to \(U^\perp\) has range in \(W_0\), and by symmetry it also
annihilates the perpendicular of \(W_0\) within \(U^\perp\).

The singular decomposition gives
\(\|\sqrt m\,Y^{-\mathsf T}-Y/\sqrt m\|_{\rm op}
\le\lambda/(\sqrt m\sqrt{m-\lambda})\). Each entry of \(B\) consequently
has modulus at most \(2H_0/\sqrt m\). Before projecting off \(U\), its
least singular value is at least
\(\sqrt{m(1-c/v)/(m+\lambda)}\ge1/\sqrt3\).
The inverse Gram bound for \(Q[:,R]\) gives
\[
 \|P_U B\|_{\rm op}^2\le\|B[R,:]\|_F^2/(1-r/v)\le8rcH_0^2/m.
\]
It follows from (6) that the least singular value of \(B_0\) is at
least \(1/2\). If \(c=0\), the range is zero and these singular-value
estimates are unnecessary. At \(i\notin R\) the row of \(P_U B\) equals
\(-\sum_{j\in R}B[j,:]/(v-r)\), while
\(\|P_U e_i\|^2=r/[v(v-r)]\). In particular every entry of row \(i\)
of \(B_0\) has modulus at most \(4H_0/\sqrt m\). Hence
\(\|P_{W_0}e_i\|^2\le64H_0^2 c/m\).

Let \(d_i=\sum_jx_{ij}(1-x_{ij})=-D_{ii}\). Decomposing \(Qe_i\)
along \(U,U^\perp\), and applying \(\|D\|_{\rm op}\le\lambda\) and the
two projection bounds just proved, gives
\[
 d_i\le\lambda(64H_0^2 c/m+4\sqrt r/v)\qquad (i\notin R).
\]
For distinct \(i,j\notin R\), \(u=e_i-e_j\) already belongs to
\(U^\perp\), so \(|u^{\mathsf T}Du|\le256\lambda H_0^2 c/m\).
Each corresponding row rounding distance \(l_i\) is at most \(2d_i\).
Condition (6) therefore makes every such rounded margin exact and
every rounded squared distance strictly within two of \(2m\): the
unrounded distance differs by \(u^{\mathsf T}Du\), and rounding changes
it by at most \(2(l_i+l_j)\). Each rounded distance is even, hence it
equals \(2m\). Transposition proves the column assertion.

### Excluding positive stationary energy below the mixed-cover bound

On a sequence with \(k_0=o(\sqrt n)\) and \(k_0^3 E=o(n)\), there
are no positive-energy stationary points with these pin covers for all
sufficiently large \(n\). This conclusion has no seven-line limit.

In this range (6) holds and \(H_0=O(1)\). Let \(X\) be the normalized
bordered square with signed interior \(2x-J\), and let \(S\) be its
entrywise sign rounding. The line estimates above bound the total
rounding distance of each retained row and column by
\(O(k_0\sqrt E/n)\), including the factor two from signed coordinates.
Summing the squared row distance bounds over the retained rows and the
squared column distance bounds over the retained columns gives
\[
 \|(X-S)_{\rm outside}\|_F=O(k_0\sqrt{E/n})
\]
outside the unknown \(r\)-by-\(c\) corner. The two
margins give \(\|XX^{\mathsf T}-nI\|_F=4\sqrt E\). Replacing every
singular value of \(X\) by \(\sqrt n\) yields a real matrix \(P\) of
Gram \(nI\) with \(\|P-X\|_F\le4\sqrt{E/n}\).

The two retained sign frames have matching intersections and extend
to a real orthogonal square of squared scale \(n\), by extending the
isometry prescribed by those rows and columns. Write that completion
as \(\left(\begin{smallmatrix}A&B_1\\F&Z\end{smallmatrix}\right)\).
All its entries outside \(Z\) are the prescribed signs of \(S\).
[Completion of compatible sign frames](pair_cover_sign_completion.md#proof-and-recovery)
Every row of \(Z\) has squared norm \(c\). Thus
\(B_1^{\mathsf T}B_1=nI-Z^{\mathsf T}Z\succeq(n-rc)I\).
For a nonempty corner, subtract the retained-row orthogonality
equations of the completion and \(P\). Denoting the matching blocks
of \(P\) by subscripts, this gives
\[
 B_1(Z-P_Z)^{\mathsf T}
 =-A(F-P_F)^{\mathsf T}-([A\ B_1]-P_{\rm top})P_{\rm bottom}^{\mathsf T}.
\]
Both factors \(A,P_{\rm bottom}\) have operator norm at most \(\sqrt n\).
Since \(rc=o(n)\), the lower singular-value bound on \(B_1\) proves
\(\|Z-X_{\rm corner}\|_F=O(k_0\sqrt{E/n})\). This estimate is automatic
for an empty corner.

For a corner row \(z\) of the completion, write \(w\) for its original
signed fractional row fragment. From \(\|z\|_2^2=c\), \(|w_j|\le1\),
and Cauchy–Schwarz,
\[
 \|\operatorname{sign}(w)-w\|_1\le c-\|w\|_2^2
                 \le 2\sqrt c\,\|z-w\|_2.
\]
Thus \(\|z-\operatorname{sign}(w)\|_1\le3\sqrt c\,\|z-w\|_2=o(1)\)
uniformly in the rows. The full rounded row dot products are even and
within \(o(1)\) of the orthogonal ones: only the corner changed, and
each entry of \(Z\) has modulus \(1+o(1)\) or less. Hence \(S\) itself
is Hadamard. Let \(G\) be its binary core. Squaring the preceding
row inequalities and adding the exterior bound gives
\(\|x-G\|_F^2=O(k_0^3 E/n)=o(1)\). For \(E\ge1\), the column product
\((x-G)^{\mathsf T}(x-G)\) then has Frobenius norm strictly below
\(\sqrt E\). As in the proof of (2), the segment toward \(G\) has
strictly negative derivative. At \(0<E<1\) for all sufficiently large
\(n\) the same conclusion follows from the
[energy-only rounding and capture bound](continuous_rectangle_descent.md#exponential-capture-after-rounding).
Both cases contradict constrained stationarity.

## Lines without any pinned entries

There is a complementary bound at a full-rank first-order stationary
point of the original Gram energy. Let \(R\) be the rows that contain
at least one pin and \(C\) the columns that contain at least one pin.
Here a pin is an exact zero or one. Write \(r=|R|,c=|C|\). The
following bounds do not require an upper bound on energy.

Any two rows outside \(R\) have identical defect rows. In fact one
may perturb their difference in either direction against every
zero-sum column vector. Stationarity gives
\((e_i-e_j)^T DY=0\). Invertibility on the contrast space gives
\(D(e_i-e_j)=0\). Thus their squared Euclidean distance is exactly
\(2m\). All rows outside \(R\) have the same diagonal defect
\(-b_0\), and every entry of the principal defect block on these rows
equals \(-b_0\). For \(r<v\) this yields
\[
 -(v-r)^2 b_0=\mathbf1_R^T D\mathbf1_R
 \ge -m\,\mathbf1_R^T Q\mathbf1_R=-mr(1-r/v),
 \qquad b_0\le\frac{mr}{v(v-r)}.                                  \tag{7}
\]
The equality uses \(D\mathbf1=0\), and the inequality uses
\(YY^T\succeq0\). For a single outside row the same diagonal
and block argument applies. The column bound follows by transposition.

If \(r<v^2/(2v+1)\), (7) gives \(b_0<1/4\). Each outside row has
rounding distance at most \(2b_0\), so its binary margin is exact.
The squared pair distance changes by at most \(8b_0<2\), since
on \([-1,1]\) the square function is 2-Lipschitz. The binary squared
distance is even and must still be \(2m\). With the positive border,
rounding these rows therefore gives \(n-r\) mutually orthogonal sign
rows at the prescribed order. If \(r\le7\), for all sufficiently
large \(n\) the partial matrix has a full sign completion by
Verheiden's theorem. The same implication holds on the column axis.
[Verheiden, *Arithmetical Properties of Combinatorial Matrices*](https://thesis.caltech.edu/2899/)

The pin locations also bound the *rank* of the defect. Suppose
\(r,c<v\) and write \(d=\operatorname{rank}D\). Then
\[
 m d\le \frac{m(r+c)}{v}
       +\frac{rc}{(1-r/v)(1-c/v)}
                    \left(\frac{v+1}{2v}\right)^2.                \tag{8}
\]
Indeed, the identical defect rows give
\(\operatorname{range}D\subset U=\operatorname{span}\{Qe_i:i\in R\}\),
and likewise \(\operatorname{range}D'\subset V\) for the pin columns.
Write \(L=\sum x_{ij}(1-x_{ij})\). Since \(\operatorname{tr}D=-L\),
we have \(md=L+\sum_{\lambda\ne m}\lambda\), over the contrast
eigenvalues of \(YY^T\) with multiplicity. The sum is bounded above
by \(\|P_UYP_V\|_F^2\), hence by
\(A\sum_{R\times C}(x_{ij}-\mu)^2\), where
\(\mu=k/v\) and \(A=[(1-r/v)(1-c/v)]^{-1}\), by the compression
calculation for (5). Formula (7) and its transpose bound the
contribution to \(L\) outside this rectangle by \(m(r+c)/v\).
Inside the rectangle use \(A\ge1\) and
\[
 x_{ij}(1-x_{ij})+(x_{ij}-\mu)^2
       =\mu^2+(1-2\mu)x_{ij}\le(1-\mu)^2.
\]
This proves (8), also when a pin set is empty. When \(r,c=o(n)\),
any positive defect therefore requires \(rc\ge(1-o(1))nd\).
The rectangles in (5) and (8) cover different sets of cells: (5)
uses the positions of the fractional entries and (8) uses the pins.
