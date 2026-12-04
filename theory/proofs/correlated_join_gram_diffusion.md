# How far correlated diffusion can lower the Gram error at a fixed join

Let \(n=a+b\) be an admissible near-half split with \(d=b-a\), and fix
the signed panels \(A,B,C\) of a successful two-axis join. Thus
\[
 X(Z)=\begin{pmatrix}A&B\\ C^{\mathsf T}&Z\end{pmatrix},\qquad
 AA^{\mathsf T}=aI_a,\qquad BB^{\mathsf T}=CC^{\mathsf T}=bI_a .
\]
Use the ordinary squared Gram error
\[
       \mathcal E(Z)=\|X(Z)X(Z)^{\mathsf T}-nI_n\|_F^2 .
\]
The column Gram gives the same value. At any deterministic starting
corner \(Z_0\), a martingale that moves only \(Z\) can lower this
energy in expectation by at most \(n^2d\), regardless of the covariations
between its entries.

At every sufficiently large multiple of four there is a correlated
diffusion that attains \(n^2(d-o(d))\) of this descent on **every path**.
Use \(d=(2+o(1))n^{7/8}(\log n)^2\) and take the centered starting table
of the marked join. Conditional on any successful boundary and the
prescribed marks from that construction, all entries stay in \([-1,1]\).
The marked rows and columns remain perpendicular to all their partners.
For an explicitly chosen even \(r\ge d-O(2^{2k})\), where
\(k=\lfloor(3/8)\log_2 b\rfloor\) is the number of native marks on
each axis, the energy at time \(0\le t\le1\) is exactly
\[
            \mathcal E(Z_t)=\mathcal E(Z_0)-n^2r(2t-t^2).                \tag{1}
\]
On both axes the moving subspace has dimension \(r\). All these
directions start at singular value zero and finish at \(\sqrt n\).
The other singular values and all inner products with a native line
stay fixed. The starting and ending corners are fractional. In
particular a nonzero native cross product at the start survives this
motion. [Boundary sampler](two_axis_score_extension.md) ·
[Marked centered starting table](global_join_marks.md#starting-the-diffusion-close-to-the-constant-table)

## The bound for every fixed starting corner

Let \(Z=Z_0+Q\) be any random corner with mean \(Z_0\) and finite
fourth moment. Set \(L=\mathbb E[QQ^{\mathsf T}]\) and
\(R=\mathbb E[Q^{\mathsf T}Q]\). Write
\(P_C=C^{\mathsf T}C/b\), \(P_B=B^{\mathsf T}B/b\). Both are
orthogonal projectors of rank \(a\). Direct block multiplication gives
\[
 \mathcal E(Z)=2\|AC+BZ^{\mathsf T}\|_F^2+
                   \|bP_C+ZZ^{\mathsf T}-nI_b\|_F^2 .
\]
The expected change in the first term is \(2b\,\operatorname{tr}(P_BR)\).
For the quartic term,
\[
 \mathbb E\|ZZ^{\mathsf T}\|_F^2-\|Z_0Z_0^{\mathsf T}\|_F^2
       \ \ge\ \|L\|_F^2 .
\]
Indeed the mean of \(ZZ^{\mathsf T}-Z_0Z_0^{\mathsf T}\) is \(L\).
Expand the square, apply Jensen, and use
\(\operatorname{tr}(Z_0 Z_0^{\mathsf T} L)\ge0\). Transposing yields
the bound \(\|R\|_F^2\) on the same difference. Their average and
\(\operatorname{tr}L=\operatorname{tr}R\) give
\[
 \mathbb E\mathcal E(Z)-\mathcal E(Z_0)\ \ge\
 \sum_{(P,S)=(P_C,L),(P_B,R)}
 \left\{\tfrac12\|S\|_F^2+2b\operatorname{tr}(PS)-n\operatorname{tr}S\right\}.
\]
Each summand equals
\[
 \tfrac12\|S-n(I-P)\|_F^2-\tfrac12 n^2d
                   +(2b-n)\operatorname{tr}(PS).
\]
The last term is nonnegative since \(2b-n=d>0\). Summing proves
the upper bound on descent. It applies to a bounded stopped martingale
and also to distributions defined without a path.

At a fully signed endpoint the trace of both \(L\) and \(R\) is fixed:
\(\mathcal V=b^2-\|Z_0\|_F^2\), the sum of the initial cell variances.
The squared-norm terms above are each at least
\((\mathcal V-nd)^2/b\) before the factor \(1/2\), by Cauchy–Schwarz
on the diagonal. It follows that
\[
       \mathbb E\mathcal E(Z)-\mathcal E(Z_0)
            \ \ge\ (\mathcal V-nd)^2/b-n^2d .                            \tag{2}
\]
The centered starting table used here has \(\|Z_0\|_F^2=o(bd)+O(b)\):
in the free signed corner each squared entry is at most its absolute
value, whose total is \(o(bd)\) by the centered-table estimate; the
pivots use at most \(2b\) further entries. Thus any martingale from
this start that reaches signs increases the expected energy by at
least \((1-o(1))b^3\) in total. The expected decrease before absorption
in (1) is compatible with this final increase. More generally, for
absorption to decrease energy in expectation, its starting cell
variance sum must satisfy \(\mathcal V<n(d+\sqrt{bd})\).

## Finding large kernels in the centered corner

Work first with the marked binary starting table. The free columns
have \(G=2^k\) types and the rows have \(G\) types. For each column
type \(\tau\), its width \(N_\tau\) and head multiplicity \(m_\tau\)
are \(\asymp b/G\). The proof of the marked construction gives the
corrected signed margin in every free lower row \(i\) over this type as
\[
  v_i\sum_{q:\sigma_q=\tau} C_{qi} z_q+O(T+ (k+1)G),\qquad
     T=\sqrt{(k+1)b}+(k+1)^{3/2}G+(k+1)^2G^3/b .
\]
Here \(z,v\) are the fixed signs of the pivot lines. The error is
uniform and \(G(T+(k+1)G)=o(d)\). Summing the square of the leading
term over all physical rows \(i\) gives at most \(b m_\tau\), by
\(CC^{\mathsf T}=bI_a\). It follows that at most \(O(G)\) physical
rows have signed margin exceeding \(N_\tau/16\) in absolute value.
The union of these exceptional labels over the \(G\) column types
is a row set of size \(O(G^2)\). The transposed argument gives a
column set of that size. Include the corresponding pivot coordinate
in both sets. Denote them by \(I,J\).
[Corrected margins and their bounds](global_join_marks.md#reconciling-the-row-and-column-totals)

Outside the rows \(I\) and columns \(J\), every free cell of the
centered binary table from that proof lies in \([5/16,11/16]\).
Indeed the exception cutoff there is a binary margin deviation of
one thirty-second of the corresponding dimension. On the regular
part of each type rectangle the entries are a sum of a row function
and a column function. Thus each of the \(G^2\) rectangles has
rank at most two after removing \(I,J\), also in signed coordinates.
Restoring the exceptional rows and columns adds at most \(|I|+|J|\)
to the rank. The diagonal sign changes from the margin table to the
physical corner preserve these estimates. The signed corner \(Z_0\)
therefore has rank \(O(G^2)\), and \(|(Z_0)_{ij}|\le3/8\) whenever
\(i\notin I,\ j\notin J\).

Take a subspace \(U\) perpendicular to the rows of \(B,Z_0\), to
the pivot suffix \(y\), and to the coordinate vectors indexed by
\(J\). Take \(V\) perpendicular to the rows of \(C,Z_0^{\mathsf T}\),
to the other pivot suffix \(v\), and to the coordinates indexed by
\(I\). The intersections specified this way have dimensions at least
\(d-O(G^2)\). Take subspaces of the same largest available even
dimension \(r\), allowing a discarded direction for parity.
Here \(G^2\le b^{3/4}=o(d)\). Writing \(U,V\) also for matrices with
orthonormal basis columns, we have
\[
 BU=Z_0U=0,\quad CV=Z_0^{\mathsf T}V=0,\qquad
       \|U_{j,*}\|^2,\ \|V_{i,*}\|^2\le d/b .
\]
The last inequalities follow by comparison with the projectors of
the full donor kernels. Their diagonal entries are identically \(d/b\).

With just the two pivots and their exact margins one can use \(r=d-2\).
In the pivot sign gauge, the first row and column of \(Z_0\) are
constant; the other entries of this starting table are
\(R_i/(b-1)+S_j/(b-1)-T'/(b-1)^2\), with \(T'\) the common signed
margin total. All of these free entries are \(O(d/b)\). Since
\(S_j=y_j(B^{\mathsf T}w)_j+s_0\), undoing the gauge shows that
each row of \(Z_0\) belongs to
\(\operatorname{span}(y,B^{\mathsf T}w,e_1)\). Its columns likewise
belong to \(\operatorname{span}(v,C^{\mathsf T}z,e_1)\). Thus it
suffices to impose two extra orthogonality conditions inside each
donor kernel, taking \(d-2\) directions, an even number.
[Pivot margin formulas](two_axis_score_extension.md#completing-a-sign-square-with-exact-design-margins)

## A continuous correction with known singular values

In even dimension \(r\), take \(J_0\) block diagonal with blocks
\(\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\).
There is an orthogonal \(r\)-square matrix \(O\) such that both
\[
    H_1=\sqrt n\,V O U^{\mathsf T},\qquad
    H_2=\sqrt n\,V O J_0 U^{\mathsf T}
\]
have maximum absolute entry \(O(\sqrt{d\log b/b})=o(1)\). To see
this, take \(O\) uniformly on the orthogonal group. The inner
product of two fixed vectors with such a rotation between them
has the law of the product of their lengths times the first
coordinate \(g\) of a uniform unit vector. Its even moments satisfy
\[
 \mathbb E g^{2h}
  ={(2h-1)!!\over r(r+2)\cdots(r+2h-2)}
              \le (2h/r)^h .
\]
This follows by writing a standard Gaussian vector as its length
times its independent direction and using the even moments of a
scalar Gaussian and of the Gaussian length. Taking \(h=\lceil 8\log b\rceil\) and applying
Markov's inequality gives \(|g|\le \sqrt{8h/r}\) except with
probability at most \(4^{-h}\). There are at most \(2b^2\) entries
to check, and their two lengths multiply to at most \(d/b\).
This proves the bound as \(r\sim d\). A rotation satisfying the
entry bound can be selected by drawing and checking candidates
before starting the diffusion.

Let \(\theta_u\), \(-\infty<u\le0\), be stationary Brownian motion
on the circle, with angular increment over a time interval of length
\(h\) distributed as a centered normal of variance \(h\) modulo
\(2\pi\). For \(0<t\le1\) set
\[
 \xi_t+i\eta_t=\sqrt t\,e^{i\theta_{\log t}},\qquad \xi_0=\eta_0=0.
\]
The resulting planar process is continuous and a martingale. For \(0<u<t\),
conditional expectation of the exponential at \(\log t\) is its
value at \(\log u\) times \(\exp[-\log(t/u)/2]\). The uniform
angle gives zero initial mean. In particular \(\xi_t^2+\eta_t^2=t\)
on every path.

Use \(Z_t=Z_0+\xi_t H_1+\eta_t H_2\). All entries in the exceptional
rows and columns stay fixed. In every other cell the displacement
is \(o(1)\), uniformly over paths and time. Thus the signed table
stays in the cube. The increments preserve the native cross products
by \(BU=CV=0\). They preserve the pivot products by the conditions
on \(y,v\). Those lines themselves are fixed. Consequently every
previously verified marked orthogonality equation continues to hold.

The coordinates of \(U\), embedded in the right \(b\) positions of
the full square, lie in the kernel of \(X(Z_0)\); those of \(V\),
embedded in the bottom positions, lie in the kernel of its transpose.
Between these two subspaces the new map is
\(\sqrt n\,O(\xi_t I+\eta_t J_0)\), and it is unchanged on the orthogonal
complements. Since \(J_0^{\mathsf T}=-J_0\) and \(J_0\) is orthogonal,
all \(r\) new squared singular values are \(nt\). The contribution of
these directions to the Gram error changes from \(r n^2\) to
\(r n^2(1-t)^2\), proving (1). The final gain uses a fraction
\(1-o(1)\) of the universal upper bound. Progress beyond that bound
in expected Gram energy requires changing the starting mean or
allowing motion of the fixed exterior.

If the only prescribed signs are the original three panels, take
the zero starting corner and the full donor kernels for \(U,V\).
Then \(r=d\) is even and the same diffusion attains the universal
bound \(n^2d\) exactly. This holds for any donors on the chosen
all-order split.
