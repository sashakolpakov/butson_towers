# A prescribed corner in a nearby Hadamard matrix

For every sufficiently large multiple of four $n$, one can choose $d\to\infty$
with $d=(\log n)^{o(1)}$ such that both $d$ and $N=n+d$ are Hadamard
orders. Fix any Hadamard matrix of order $N$. For each prescribed sign
matrix $D$ of order $d$, row and column permutations and sign changes put
the matrix in the form

$$
 H=\begin{pmatrix}A&B\\ C&D\end{pmatrix}.
$$

Let a projective sign pattern be a pair $\{x,-x\}$ in $\{\pm1\}^d$.
Every such pattern occurs $(1+o(1))N/2^{d-1}$ times among the rows of
$B$ and among the columns of $C$, uniformly in the pattern and $D$.
In particular, one may take $D$ itself Hadamard. Then the $n$-square
sign matrix $A$ has squared singular values $N$ with multiplicity $n-d$
and $d$ with multiplicity $d$. The last two sections construct a binary
endpoint at the prescribed order, repair those $d$ deficient directions
on each axis, and retain the exact row and column sums of a normalized
core throughout the final diffusion.

## Choosing the two orders

Use the uniform dyadic order bound to choose a power of two
$M\ge8$ tending to infinity with $M=(\log n)^{o(1)}$ for which every
multiple of $M$ in $[n,2n]$ is a Hadamard order.
[Uniform grid proof](friable_packet_orders.md#the-uniform-bound) ·
[Manuscript](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Take the representative $b\in[M,2M)$ congruent to $-n-1$ modulo
$M$. It is odd. Linnik's theorem gives a prime $p\equiv b\pmod{2M}$
with $M\le p\ll M^{L}$ for an absolute $L$. Since $p\equiv3\pmod4$,
Paley's construction gives a Hadamard matrix of order $d=p+1$.
Also $n+d$ is a multiple of $M$ in the required interval. In
particular $d^2=o(\log N)$, which is the smallness condition used below.
[Xylouris on Linnik's theorem](https://arxiv.org/abs/0906.2749) ·
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

## Prescribing the corner on both axes

Sample an ordered list of $d$ row labels independently and uniformly
with replacement. For each of the $K=2^{d-1}$ projective patterns let
$m_x$ count the parent columns having that pattern on the sampled rows.
Two distinct columns agree on exactly half the rows and disagree on
the other half. Their restrictions therefore agree up to sign with
probability $2^{1-d}=1/K$. Counting ordered collisions, including a
column paired with itself, gives the exact second moment

$$
 \mathbb E\sum_x(m_x-N/K)^2=N(1-1/K).
$$

Set $\epsilon=N^{-1/8}$. The probability that any count differs from
$N/K$ by more than $\epsilon N/K$ is at most
$K^2/(\epsilon^2 N)=N^{-3/4+o(1)}$. The probability of repeated labels
is at most $d(d-1)/(2N)$. The same bounds hold for an independent list
of $d$ column labels and its counts over the parent rows.

Condition first on a distinct row list satisfying the count bounds.
Each independently drawn column matches the prescribed projective
pattern of the corresponding column of $D$ with probability at least
$(1-\epsilon)/K$. The probability of all $d$ matches and a good row
list is consequently at least
$(1-o(1))((1-\epsilon)/K)^d=N^{-o(1)}$. The unconditional probability
of a repeated or unbalanced column list is only $N^{-3/4+o(1)}$.
There is therefore a selection meeting the prescription and both
count bounds. Negate selected columns as needed to obtain $D$ exactly.
These sign changes permute the projective classes on the selected
column coordinates and preserve projective patterns on the selected
row coordinates. Removing the selected labels from the counts costs
at most $d=o(N/K)$ on either axis.

## The complementary square

For a Hadamard corner $D$, block multiplication gives
$B^{\mathsf T}B=CC^{\mathsf T}=nI_d$. Thus
$P=BB^{\mathsf T}/n$ and $P'=C^{\mathsf T}C/n$ are orthogonal
projections of rank $d$, and

$$
 AA^{\mathsf T}=NI_n-nP,\qquad A^{\mathsf T}A=NI_n-nP'.
$$

This gives the two singular values above. For an arbitrary deleted
corner $D_0$ of the same size, the $d$ smaller squared singular
values of its complementary square $A_0$ are the squared singular
values of $D_0$. Indeed, $B_0^{\mathsf T}B_0=NI_d-D_0^{\mathsf T}D_0$
and $A_0A_0^{\mathsf T}=NI_n-B_0B_0^{\mathsf T}$.
Hence

$$
 |\det A_0|=N^{(n-d)/2}|\det D_0|
       \le N^{(n-d)/2}d^{d/2}.
$$

The prescribed Hadamard corner attains equality. It also minimizes
the squared Gram defect among these crops. Its value is $nd(n-d)$,
and for $D_0$ the excess above this minimum is exactly
$\|D_0^{\mathsf T}D_0-dI_d\|_F^2$, by summing the squared spectral
deviations from $n$ and using $\|D_0\|_F^2=d^2$. Thus a repair at the
prescribed order starts from two explicitly identified deficient
subspaces, each of dimension $d$, with identical deficits in every
direction of either subspace. A Hadamard matrix at order $n$ still
requires every squared singular value to equal $n$.
[Banica, Nechita and Schlenker on complementary submatrices](https://arxiv.org/abs/1311.0764)

## Repairing the deficient subspaces on both axes

Take the Hadamard corner \(D\) above. At every sufficiently large
\(4\mid n\) there is a sign matrix \(Z\) of order \(n\) for which
\[
    ZC^{\mathsf T}=BW,\qquad B^{\mathsf T}Z=WC,\qquad
    W^{\mathsf T}W=WW^{\mathsf T}=nI_d.                         \tag{1}
\]
In particular \(ZZ^{\mathsf T}B=nB\) and
\(Z^{\mathsf T}ZC^{\mathsf T}=nC^{\mathsf T}\). These are exactly
the two subspaces on which the starting crop had squared singular
value \(d\). The construction changes \(O(d\sqrt n)\) signs in
each row and each column of \(A\), and all singular values of \(Z\)
lie within \(O(n^{1/4}\sqrt{d\log n}+\log n+d)\) of \(\sqrt n\).
On the remaining \(n-d\) directions the result is an approximation.
Exact Hadamard existence requires the remaining singular values
also to equal \(\sqrt n\).

**Choosing the real matrix to round.** Write \(E=B^{\mathsf T}\) and
\(F=C\), so \(EE^{\mathsf T}=FF^{\mathsf T}=nI_d\).
By the four-square theorem, take an integral quaternion of norm
\(n/4\). Its left multiplication matrix \(Q\) has squared Gram
\((n/4)I_4\), since the quaternion norm is multiplicative. Its
rows and columns are signed permutations of its four coefficients.
Use \(W=2\operatorname{diag}(Q,\ldots,Q)\), with \(d/4\) copies.
For every sign vector \(v\), every coordinate of either \(Wv\) or
\(W^{\mathsf T}v\) is congruent to \(2(n/4)\) modulo four, since
an integer and its square have the same parity.

Put \(\alpha=4d/\lfloor\sqrt n\rfloor\) and set
\[
  Y=(1-\alpha)A+
           \frac1n E^{\mathsf T}\bigl(W+(1-\alpha)D^{\mathsf T}\bigr)F .
\]
The donor identities \(AF^{\mathsf T}=-E^{\mathsf T}D^{\mathsf T}\)
and \(EA=-D^{\mathsf T}F\) give (1) for \(Y\). Each added entry has
absolute value at most \(d(\sqrt n+\sqrt d)/n\le2d/\sqrt n\).
Hence for large \(n\) the rational matrix \(Y\) lies entrywise within
\(7d/\sqrt n\) of \(A\) and inside
the sign cube with slack at least \(2d/\sqrt n\). On \(\ker F\)
it agrees with \((1-\alpha)A\), mapping into \(\ker E\). On the
orthogonal complement its singular value is \(\sqrt n\). Thus all
singular values of \(Y\) lie within \(O(d)\) of \(\sqrt n\).

**Integral margins for the pattern classes.** Negate retained donor
rows and columns independently so every column of both \(E\) and \(F\)
has first coordinate \(+1\). Switch \(A,Y\) on the same axes and undo
these switches at the end. The Gram relations and (1) are equivariant.
Let \(V\) have as columns the \(G=2^{d-1}\) resulting possible
patterns, and let \(n_e,m_f=(1+o(1))n/G\) be the two class sizes.
Use binary variables \(X=(J-Z)/2\). For a row of type \(e\), its
counts in the \(F\)-classes, arranged as a vector \(x\), must satisfy
\(Vx=h_e=(F\mathbf1-W^{\mathsf T}e)/2\). For a column of type \(f\)
the corresponding target is \(g_f=(E\mathbf1-Wf)/2\).

The column lattice of \(V\) is
\(\Lambda=\{v\in\mathbb Z^d:v_i\equiv v_1\bmod2\text{ for all }i\}\).
Here is a linear right inverse \(L\) of \(V\) integral on this lattice.
For \(i=2,\ldots,d\), put \(c_i=(v_1-v_i)/2\) on the type
\(\mathbf1-2\mathbf e_i\). Put \(c_0=v_1-\sum_{i=2}^d c_i\) on
\(\mathbf1\), and put zero elsewhere. Then \(VLv=v\) and
\(\|Lv\|_\infty\le d\|v\|_\infty\). Conversely every sign column
has coordinates of the same parity. The targets \(h_e,g_f\) belong
to \(\Lambda\). Indeed any two rows of either panel differ in \(n/2\)
coordinates, an even number preserved by the orientation switches.
Their sums therefore have the same residue modulo four. Subtracting
the indicated quaternion scores preserves this property, and each
difference is even.

Set \(X^0=(J-Y)/2\) and let \(T^0_{ef}\) be its total on the
\(n_e\times m_f\) block. We require integer block totals \(T\) with
\[
       \sum_f T_{ef}f=n_e h_e,\qquad
       \sum_e T_{ef}e=m_f g_f.                                   \tag{2}
\]
The fractional totals already satisfy both equations. Round them
entrywise to nearest integers. Correct each row by applying \(L\) to
its residual in (2), then correct each column in the same way. Each
residual lies in \(\Lambda\), so the corrections are integral.
The second correction preserves the row equations. In fact the column
residuals \(b_f=m_f g_f-\sum_e T_{ef}e\) satisfy
\(\sum_f b_f f^{\mathsf T}=0\) by the row equations and the compatibility
of \(T^0\), so \(\sum_f (Lb_f)f^{\mathsf T}=0\). The first correction
is \(O(dG)\) per entry and the second is \(O(d^2G^2)\).

Next assign individual row and column degrees within each block.
For a row in class \(e\), start with its actual row sums in \(X^0\)
in the various column classes. Add \((T-T^0)_{ef}/n_e\) in class
\(f\). The resulting fractional degree vector still maps to \(h_e\).
Order the rows of class \(e\) and let \(s_j\) denote the sum of
these vectors through row \(j\). Replace it by the integer vector
\[
     t_j=\operatorname{round}(s_j)+
                       L\bigl(jh_e-V\operatorname{round}(s_j)\bigr).
\]
The residual is in \(\Lambda\), \(Vt_j=jh_e\), and
\(\|t_j-s_j\|_\infty=O(dG)\). At the endpoints \(t_0=0\) and
\(t_{n_e}=T_{e,*}\). The differences \(t_j-t_{j-1}\) are the integer
row degrees. Treat columns the same way. Each block now has matching
integer degree totals and the desired weighted margins on both axes.

To obtain a feasible fractional matrix with these degrees, let
\(r_i,c_j\) denote the discrepancies from the actual row and column
sums of \(X^0\) in one block, with common total \(\Delta\).
Add to its entry \(ij\) the quantity
\[
       r_i/m_f+c_j/n_e-\Delta/(n_e m_f).
\]
The resulting \(X^1\) has the designated degrees. The discrepancies
are \(O(dG+ d^2G^2/\min(n_e,m_f))\), so the entry correction is
\(O(dG^2/n)\), using \(dG^2=o(n)\). Since \(G=n^{o(1)}\), this is
\(o(d/\sqrt n)\), smaller than the slack of \(X^0\). Thus
\(X^1\in[0,1]^{n\times n}\) and its nearest binary entry at each
position is the donor bit \((1-A_{ij})/2\).

For a deterministic construction with the stated edit count, use a
bipartite flow in each block. Split each row node and each column node
into two according to the original donor bit on its incident cells.
Keep the designated total degree at the unsplit node and bound the
flow to each of its two parts by the floor and ceiling of its \(X^1\)
total. The fractional matrix gives a feasible flow, and integrality
gives a binary solution. Its number of edits on each full line exceeds
the fractional edit cost by at most \(2G\). The next choice of rounding
also controls the operator norm.

**Controlling the other singular values.** Round each rectangular
block of \(X^1\) with its integer degrees fixed, using independent
copies of the [spectral rounding diffusion](spectral_degree_rounding_diffusion.md).
One may pad a rectangular block to a square with fixed zero cells.
The resulting binary blocks preserve all the equations in (2) and
all individual weighted margins. The fixed sums here are the individual
row and column sums *within each pattern block*. Their global consequence
is (1). Full row and column sums need not have the values required of
a normalized binary Hadamard design. The nearest-bit bound (1) of the
rounding proof with \(k=0\) bounds the number of changes from the nearest
bits on every block line by twice the maximum initial
line variance in that block plus seven. Each cell variance is
\(O(d/\sqrt n)\) and the maximum block side is \(O(n/G)\).
Summing the bounds over \(G\) blocks gives \(O(d\sqrt n+G)=O(d\sqrt n)\)
changes on every full line.

For the operator bound one can use those same independent processes
on a common clock. In the notation of the cited proof, for the full
matrix use its symmetric dilation, and let \(R\) contain the total
fractional variance of each full line. The bracket bounds
\(\mathcal Q(\mathcal D(X-X^1))\preceq12V\) and
\(\mathcal Q(M)\preceq12V\), where \(dR=dM-V\,dt\), add over the
independent blocks upon embedding each block in the full row and column
coordinates and summing its diagonal \(V\). Different blocks have zero
cross-variation even when they touch the same full row or column.
The trace-exponential argument of the cited proof therefore applies
in dimension \(2n\), with
\(\|R_0\|\le C d\sqrt n\). With probability at least \(1-n^{-2}\)
the operator error at termination is
\(O(n^{1/4}\sqrt{d\log n}+\log n)\).
Furthermore \(\|X^1-X^0\|_{\rm op}=O(dG^2)\) by the maximum entry
bound, which is absorbed by this estimate. Converting back to signs
multiplies the rounding error by two. This proves the claimed singular
value estimates for \(Z\), while (1) holds at every binary endpoint.
The operator estimate is a high-probability additive bound. The argument
does not impose the exact global cap \(\sqrt n\) along a realized path
or at its endpoint.

There is a cost even for just the exact identities (1). Their first
equation gives \((Z-A)F^{\mathsf T}=E^{\mathsf T}(W+D^{\mathsf T})\).
Every row on the right has norm at least
\(\sqrt d(\sqrt n-\sqrt d)\). A single changed sign contributes a
vector of norm \(2\sqrt d\), so each row must change at least
\((\sqrt n-\sqrt d)/2\) signs. Transposing gives the same lower
bound on every column. Thus the total number of changed signs is
at least \((1-o(1))n^{3/2}/2\), with upper bound \(n^{3/2+o(1)}\).

## A normalized core with exact margins

One can also require a designated row and column to be orthogonal to
all the other rows and columns on their respective axes. After
normalizing these two lines to ones, deleting them and mapping each
remaining sign \(z\) to \((1+z)/2\), every row and column then has sum
\(n/2-1\). The same construction preserves (1) in its original
orientations, costs \(O(d\sqrt n)\) edits per line, and has the same
high-probability singular value bound. In the new rounding diffusion
these normalized core margins hold along every path.

**Selecting the border.** Keep the canonical panel orientations used
above. Start with a binary-sign endpoint \(Z_0\) from the preceding
construction whose singular values differ from \(\sqrt n\) by at most
\(\delta=O(n^{1/4}\sqrt{d\log n}+\log n+d)\).
Choose row \(i\) and column \(j\), and write \(v^{\mathsf T}\) and \(u\)
for the corresponding sign words of \(Z_0\), and \(s=v_j=u_i\).
We can arrange that \(v\) splits every \(F\)-class into two sets
of comparable sizes, and \(u\) does the same for the \(E\)-classes.
For an \(F\)-class \(J_f\) we have
\(\|A\mathbf1_{J_f}\|^2\le N m_f\). At most \(4N/m_f\) rows have
absolute sum greater than \(m_f/2\) in this class. The union over
all classes excludes only \(O(G^2)\) rows. Switching from \(A\) to
\(Z_0\) changes a row sum by at most \(O(d\sqrt n)=o(n/G)\).
The column argument is identical, and the two choices are independent.

Write \(E',F',u',v'\) for the panels and words with the border
coordinates deleted, and \(Z_0'\) for its interior. Let \(e,f\)
be columns \(i,j\) of \(E,F\), respectively. The augmented panels
\(\widetilde E=[E';{u'}^{\mathsf T}]\) and
\(\widetilde F=[F';{v'}^{\mathsf T}]\) now contain all \(2G\) canonical
patterns in dimension \(d+1\), each with multiplicity comparable to
\(n/G\). To preserve (1) and make this border orthogonal to its other
lines, the required interior \(S\) must satisfy
\[
 S\widetilde F^{\mathsf T}
   =[\,{E'}^{\mathsf T}W-u'f^{\mathsf T},\ -s u'\,],
 \qquad
 \widetilde E S
   =\begin{bmatrix}WF'-e{v'}^{\mathsf T}\\-s{v'}^{\mathsf T}\end{bmatrix}.
                                                                    \tag{3}
\]
These targets depend only on the augmented row or column type.
Their binary versions belong to the same-parity lattice
\(\Lambda\) in dimension \(d+1\). To see this, start with the
actual binary word from \(Z_0'\) on the given line. Its old panel
coordinates already give the new targets. Its last binary target
changes by half the inner product of the original full row with
\(v\), or of the original full column with \(u\). Each such
product is divisible by four. Indeed the first row of \(F\) is
all ones, so the full row sums of \(Z_0\), by (1) and the quaternion
parity, are all congruent modulo four. Thus any two such rows are
at even Hamming distance, and their inner product is zero modulo
four. The first row of \(E\) gives the same column argument.
An even change in one coordinate preserves \(\Lambda\).

**An interior point for rounding.** Take \(r=(Z_0v)_{-i}\) and
\(c=(Z_0^{\mathsf T}u)_{-j}\). Then \(E'r=F'c=0\), by (1) and
\((Z_0v)_i=(Z_0^{\mathsf T}u)_j=n\). Also
\(\gamma={u'}^{\mathsf T}r=c^{\mathsf T}v'\), by evaluating
\(u^{\mathsf T}Z_0v\) in two ways. Distinct donor crop rows or columns
have inner product bounded by \(d\). Comparing two lines of \(Z_0\)
with the corresponding crop lines therefore gives
\(\|r\|_\infty,\|c\|_\infty=O(d\sqrt n)\).
The full Gram error of \(Z_0\) has operator norm \(O(\sqrt n\,\delta)\),
so \(\|r\|_2,\|c\|_2=O(\sqrt n\,\delta)\) as well.

Let \(P_H\) denote the orthogonal projection onto the row space of
a panel \(H\). Put \(p=(I-P_{F'})v'\), \(q=(I-P_{E'})u'\), and
\(\eta=p/\|p\|^2,\ \xi=q/\|q\|^2\). The donor and border identities give
\[
   F'{F'}^{\mathsf T}=nI-ff^{\mathsf T},\qquad
   F'v'=W^{\mathsf T}e-sf .
\]
The second vector has norm \(O(\sqrt{nd})\), and the first matrix
has least eigenvalue \(n-d\). Thus
\(\|P_{F'}v'\|^2=O(d)\), with entries of order \(O(d/\sqrt n)\).
The same estimates hold on the other axis. The duals \(\eta,\xi\) have norm
\(O(n^{-1/2})\), entries \(O(1/n)\), and satisfy
\({v'}^{\mathsf T}\eta={u'}^{\mathsf T}\xi=1\).
Consequently
\[
           S=Z_0'-r\eta^{\mathsf T}-\xi c^{\mathsf T}
                                      +\gamma\xi\eta^{\mathsf T}
\]
satisfies (3). This also proves compatibility of the two sets of
targets. Its correction is \(O(d/\sqrt n)\) entrywise and \(O(\delta)\)
in operator norm, using \(|\gamma|\le\|u'\|\,\|r\|\) for the latter.

To leave room inside the cube, subtract
\(\alpha(I-P_{\widetilde E})Z_0'(I-P_{\widetilde F})\) from \(S\),
where \(\alpha=K d/\lfloor\sqrt n\rfloor\) and \(K\) is a sufficiently
large absolute constant. This preserves (3). Here the matrix being
subtracted before scaling equals \(Z_0'+O(d/\sqrt n)\) entrywise.
For example \(P_{\widetilde F}=P_{F'}+p\eta^{\mathsf T}\).
The row norms of \(Z_0'{F'}^{\mathsf T}\) are \(O(\sqrt{nd})\) by
(3)'s original panel coordinates, giving
\(\|Z_0'P_{F'}\|_{\max}=O(d/\sqrt n)\).
We have \(\|Z_0'v'\|_\infty=O(d\sqrt n)\) and
\(\|Z_0'P_{F'}v'\|_\infty=O(d)\) by the two preceding panel estimates,
so \(Z_0'p\eta^{\mathsf T}\) has the required entry bound too.
The transposed argument handles \(P_{\widetilde E}Z_0'\).
Finally each column of either projection has norm \(O(\sqrt{d/n})\)
by its formula above, and \(\|Z_0'\|_{\rm op}=O(\sqrt n)\).
This bounds each entry of \(P_{\widetilde E}Z_0'P_{\widetilde F}\)
by \(O(d/\sqrt n)\).

The resulting fractional interior lies within \(O(d/\sqrt n)\) of
\(Z_0'\) and has cube slack at least \(c d/\sqrt n\). Restoring the
unchanged border gives operator distance \(O(\delta)\) from \(Z_0\).
Apply the same lattice right inverse, cumulative integer degree
construction, and block diffusion as above, now in dimension \(d+1\)
with \(2G\) pattern classes. Equations (3), the parity check, and the
feasible fractional interior give precisely the weighted margins
required in that argument. Its integer degree correction still costs
\(O(dG^2/n)\) per cell. The previous edit and spectral estimates
therefore hold also for this second rounding, relative to the original
crop by the triangle inequality. Conditional on a good first endpoint,
the second spectral estimate holds with probability at least
\(1-n^{-2}\). Running both stages without checking the first gives
the joint bound \(1-2n^{-2}\).

On the full sign square at every point of this last diffusion, multiply
line \(k\) on the row axis by \(u_k\) and line \(\ell\) on the column
axis by \(s v_\ell\). The fixed border becomes ones. Equations (3)
make each other full row and column sum zero. Thus its interior gives
the stated exact binary design margins after rescaling, continuously
and at termination. The prescribed Gram subspaces are carried along
by the same sign changes. In fact there are at least \(d+2\) exact
Gram directions on each axis. On the row axis add \(u\) and the
coordinate vector at \(i\) to the columns of \(E^{\mathsf T}\),
and on the column axis add \(v\) and the coordinate vector at \(j\)
to the columns of \(F^{\mathsf T}\). Their independence follows
from full row rank of the augmented panels after deleting the border.
Orthogonality between two nonborder lines
outside these prescribed subspaces remains unresolved.
