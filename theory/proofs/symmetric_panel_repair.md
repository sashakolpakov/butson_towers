# Repairing the deficient eigenspace of a symmetric Hadamard crop

Fix \(0<c<1/8\). For every sufficiently large multiple of four \(n\)
one can delete \(d=(c+o(1))\log_2 n\) principal coordinates of a
symmetric Hadamard matrix of order \(N=n+d\), then change signs in
the remaining square to obtain a symmetric sign matrix \(Z\) with
trace zero. The following hold together.

- On the entire \(d\)-dimensional space where the crop had eigenvalues
  of magnitude \(\sqrt d\), the repaired matrix has eigenvalues
  \(+\sqrt n,-\sqrt n\), each with multiplicity \(d/2\).
- All other eigenvalues have absolute value within
  \(O(n^{1/4}\sqrt{d\log n})\) of \(\sqrt n\).
- Each row differs from the crop in \(O(d\sqrt n)\) entries.

Thus all eigenvalues that were small after deletion acquire exactly
their required magnitude in one sign matrix. Finishing the Hadamard
construction still requires exact magnitudes on its complementary
\(n-d\) directions. The proof uses the bipartite degree rounding from
the earlier, unrestricted panel repair. The additional work is to impose
symmetry on the integer margins and on the signs themselves.
[Unrestricted panel repair](prescribed_hadamard_corner.md#repairing-the-deficient-subspaces-on-both-axes)

## A symmetric fractional matrix with the desired action

Use the [prescribed principal corner](symmetric_prescribed_corner.md).
Write the donor as \(\left(\begin{smallmatrix}A&B\\B^{\mathsf T}&D\end{smallmatrix}\right)\).
Both donor and corner \(D\) are symmetric Hadamard matrices of trace
zero, \(B^{\mathsf T}B=nI_d\) and \(AB=-BD\). Conjugate by sign
changes on the retained coordinates to make the first column of \(B\)
all ones. Its \(G=2^{d-1}\) oriented row patterns, written as columns
\(e\), have sizes \(m_e\asymp n/G\), with both diagonal signs of \(A\)
abundant in each class. Let \(V\) be the \(d\)-by-\(G\) matrix of
these patterns, and \(W\) the integral symmetric matrix constructed
in the corner note. It has trace zero, all entries even,
\(W^2=nI_d\), and the entries of every \(We\) are equal modulo four.

Put \(\alpha=4d/\sqrt n\) and set
\[
 F=(1-\alpha)A+\frac1n B\bigl(W+(1-\alpha)D\bigr)B^{\mathsf T}.
\]
Then \(FB=BW\). On the orthogonal complement of the columns of \(B\),
the matrix \(F\) equals \((1-\alpha)A\), whose eigenvalues there
have magnitude \((1-\alpha)\sqrt N=\sqrt n+O(d)\). The correction
to \((1-\alpha)A\) is at most \(d(\sqrt n+\sqrt d)/n\) entrywise.
Thus \(F\) has the signs of \(A\) and stays at least \(2d/\sqrt n\)
inside the sign cube for large \(n\).

We shall round \(X^0=(\mathbf 1\mathbf 1^{\mathsf T}-F)/2\).
For every row of type \(e\), its counts of ones against the classes
must have weighted sum
\[
             h_e=(B^{\mathsf T}\mathbf 1-We)/2 .
\]
In fact \(B^{\mathsf T}\mathbf1=n e_1\), where \(e_1\) is the
first coordinate vector. The vector \(h_e\) belongs to the lattice
\(\Lambda=\{u\in\mathbb Z^d:u_i\equiv u_1\pmod2\}\).
The columns of \(V\) generate this lattice. For the right inverse
\(L\) of \(V\), put coefficient \((u_1-u_i)/2\) on the pattern
which is negative only at \(i\), for \(2\le i\le d\). Put the
balance needed for the first coordinate on the all-positive pattern.
This map is integral on \(\Lambda\) and
\(\|Lu\|_\infty\le d\|u\|_\infty\).

## Integer margins with symmetry and trace

Let \(T^0_{ef}\) be the total of \(X^0\) on the block of types
\(e,f\). This is a symmetric array and \(T^0 V^{\mathsf T}=H\),
where row \(e\) of \(H\) is \(m_e h_e^{\mathsf T}\).
Round \(T^0\) entrywise to a symmetric integral \(T'\), and put
\(R=H-T'V^{\mathsf T}\). Each row of \(R\) is in \(\Lambda\).
The matrix \(VR\) is symmetric since
\(VR=V(T^0-T')V^{\mathsf T}\). The corrected totals are
\[
 T=T'+RL^{\mathsf T}+LR^{\mathsf T}-LVRL^{\mathsf T}.
\]
They are symmetric and \(TV^{\mathsf T}=H\). Integrality follows since
\(RL^{\mathsf T}\) is integral, as is \(LV\), whose columns are
images of lattice generators. Each correction is \(O(d^2 G^2)\)
entrywise by the bound for \(L\) and the entrywise rounding error.

Within type \(e\), first change the fractional degree of each row
against class \(f\) by \((T-T^0)_{ef}/m_e\). The weighted row sums
stay fixed. If \(s_j\) is the cumulative vector of these degrees
through the first \(j\) rows of the class, replace it by
\[
 t_j=\operatorname{round}(s_j)+
         L\bigl(j h_e-V\operatorname{round}(s_j)\bigr).
\]
The differences \(t_j-t_{j-1}\) are integer degree vectors of the
desired weighted sum. Their totals are the row of \(T\), since the
last \(s_j\) already equals that integral row. The individual
discrepancies from the original degrees are \(O(dG+d^2G^3/n)\).
Use these same row degrees as column degrees on the transposed
blocks. On a block with row and column discrepancies \(r_i,s_j\)
of common total \(\Delta\), add
\(r_i/m_f+s_j/m_e-\Delta/(m_em_f)\). This correction is symmetric
over the whole square and has magnitude \(O(dG^2/n)\) per entry,
which is smaller than the slack in \(X^0\).

Prescribe binary diagonal entries in class \(e\) with sum
\(T_{ee}\bmod2\), keeping exactly \(n/2\) ones across all classes.
To see that this is possible, start with the donor bits
\((1-A_{ii})/2\). Their total is already \(n/2\). The number of
classes with incorrect parity is even: by symmetry
\[
 \sum_e T_{ee}\equiv\sum_{ef}T_{ef}
 =\sum_e m_e(h_e)_1=(n^2-nW_{11})/2\equiv0\pmod2 .
\]
Change one bit in each such class, half upwards and half downwards.
Both kinds of bit are available. In a diagonal block of size \(M\),
fix the diagonal at these chosen values and let \(r_i\) be the row
error still to be added. With
\(z_i=(r_i-\sum_k r_k/(2M-2))/(M-2)\), adding \(z_i+z_j\) at
\(i\ne j\) restores the row and column degrees. Each added entry
is \(O(1/M)\). Denote the resulting symmetric fractional array by
\(X^1\). It is in the binary cube, its diagonal is fixed, and
\(\|X^1-X^0\|_{\rm op}=O(dG^2+1)\) by the row sum bound. On
off-diagonal cells its nearest bits remain the donor bits, and
every cell variance \(X^1_{ij}(1-X^1_{ij})\) is \(O(d/\sqrt n)\).

## Making the signs symmetric

First round all ordered blocks by independent bipartite degree
rounding. The resulting binary square \(P\) has the prescribed
degrees on both axes and the prescribed diagonal. With probability
at least \(1-n^{-2}\),
\[
      \|P-X^1\|_{\rm op}
        =O\bigl(n^{1/4}\sqrt{d\log n}+\log n\bigr).
\]
Indeed the independent bracket estimates of the degree rounding
theorem add on the full square, whose maximum line variance is
\(O(d\sqrt n)\). On each block line the signed nearest-bit cost
is at most twice that line's initial variance bound plus seven, by
protecting this linear cost while there are eight or more fractional
cells. Using the maximum block side \(O(n/G)\) and summing over
blocks gives \(O(d\sqrt n+G)\) donor changes on every full line,
including the possible changed diagonal bit.
[Degree rounding and its line bound](spectral_degree_rounding_diffusion.md) ·
[Independent blocks on a common clock](prescribed_hadamard_corner.md#repairing-the-deficient-subspaces-on-both-axes)

Fix one such \(P\). The symmetric matrix
\(M=(P+P^{\mathsf T})/2\) has the required degrees within each
block. Its only fractional entries are halves. A half-edge joins
distinct indices \(i,j\) with \(P_{ij}\ne P_{ji}\). At each vertex
the number of half-edges to any given class is even, because the
degree into that class is integral. The full half-edge degree is
\(O(d\sqrt n+G)\) since \(A\) is symmetric and each such edge
contributes a donor change to at least one of the two lines of \(P\).

Between distinct classes, split the half-edges into even cycles.
Within a class take an Euler tour in each component; split off
proper even closed segments while possible, splitting the resulting
even tours further by the same rule. An unsplit even tour visits
any vertex at most twice, since among three visits two have the
same parity along the tour. An unsplit odd tour is a simple cycle,
since a repeated vertex would bound a proper even segment in one
of the two directions. There is at most one such odd cycle in each
original component.

On each even tour, round the entries alternately to zero and one,
with either starting bit equally likely. This preserves the degrees.
The number of odd components in a diagonal block is even: twice
the sum of its off-diagonal upper triangle is the block total minus
the fixed diagonal sum. Modulo two this counts its half-edges, and
we prescribed even parity. Pair the odd components of the block.
For each pair choose one vertex on each odd cycle and toggle the
symmetric edge between them, which is integral since the components
are distinct. On each odd cycle alternate the rounding signs with
the double change at the chosen vertex oriented to cancel the
toggle. This also keeps all degrees and never moves a diagonal
bit. The odd cycles are vertex-disjoint and the toggled edges are
a matching. Together their changes have operator norm at most two.

For completeness, the independent even-tour changes \(U_t\) are
centered symmetric matrices with norm at most two. The maximum
degree of a vertex on a tour is four and its entries there have
magnitude one half. Rowwise Cauchy–Schwarz gives
\(\sum_t U_t^2\preceq\operatorname{diag}(k_i)\), with \(k_i\)
the full half-edge degree. The matrix Bernstein inequality therefore
bounds the operator norm of the sum by
\(O(\sqrt{(d\sqrt n+G)\log n}+\log n)\) with positive probability.
Fix such a rounding, and call its binary output \(X\). The line
edit bound persists, since only half-edges and at most one extra
edge per vertex moved in this last step.
[Matrix Bernstein inequality, Theorem 6.1.1](https://arxiv.org/pdf/1501.01571#page=82)

Finally \(Z=\mathbf 1\mathbf 1^{\mathsf T}-2X\) is symmetric with
trace zero and \(ZB=BW\) exactly. Undo the sign conjugation on the
retained indices. The eigenvalues on the column space of \(B\)
are those of \(W\), so both multiplicities there are \(d/2\).
The remainder is an invariant subspace by symmetry. Since
\(dG^2=n^{2c+o(1)}=o(n^{1/4})\), the bounds on
\(\|X-X^1\|_{\rm op}\) and \(\|X^1-X^0\|_{\rm op}\) give the
claimed eigenvalue error there by the variational characterization
of eigenvalues. This perturbation is \(o(\sqrt n)\), so the positive
and negative inertia of the full square are also balanced.

There is a lower bound on the work any sign repair of this panel
action must do. In a row of type \(e\), the identity
\((Z-A)B=B(W+D)\) requires a change of weighted scores with norm
at least \((\sqrt n-\sqrt d)\sqrt d\), by the reverse triangle
inequality. Flipping one sign changes that score vector by
\(2\sqrt d\) in Euclidean norm. Every row must therefore change at
least \((\sqrt n-\sqrt d)/2\) entries. The upper bound proved here
is within a logarithmic factor of this necessary per-row cost.

The [symmetric rounding implementation](../code/symmetric_panel_rounding.py)
accepts the binary square and the class of each vertex. Its
[exact tests](../tests/test_symmetric_panel_rounding.py) check the
degree and diagonal constraints, including pairs of odd components.
A [literal sign square](../tests/test_symmetric_panel_repair.py)
also checks the repaired panel action and a nonzero residual defect
against an actual principal crop.

## A larger entrywise stopping radius after panel repair

The exact panel equation gives an additional test for finishing.
For a fixed \(c_0<4\) and all sufficiently large \(n\), if a real
square \(Y\) with \(YY^{\mathsf T}=nI\) satisfies
\(\max_{ij}|Y_{ij}-Z_{ij}|\le c_0/n\), then \(Z\) itself is
Hadamard. For unrestricted roundings the sharp leading guarantee
is \(2/n\). The panel makes the entries of a second matrix of
correlations divisible by eight and doubles the guaranteed constant.
[Unrestricted entrywise threshold](entrywise_orthogonal_rounding.md)

Work in the gauge where \(B\) has first column \(\mathbf1\), and
put \(G_0=ZZ^{\mathsf T}-nI\). Since \(W^2=nI_d\) and \(Z\)
is symmetric, \(G_0\mathbf1=0\). Also \(Z\mathbf1=BW e_1\) has
all entries congruent modulo four, because \(W\) is even. The counts
of negative signs in the rows of \(Z\) therefore have the same
parity. Their pairwise Hamming distances are even and all inner
products are multiples of four. Thus \(G_0\) is divisible by four.
For every sign column \(z\), the entries of \(z-\mathbf1\) are even,
so \(G_0z=G_0(z-\mathbf1)\) is divisible by eight.

Write \(E=Z-Y\), \(\varepsilon=\max|E_{ij}|\), and
\(T=\|G_0\|_F^2\). Expanding the Gram identity gives
\[
 T=2\langle G_0Z,E\rangle-\langle G_0,EE^{\mathsf T}\rangle .
\]
The sum of the absolute entries of an integer matrix divisible by
\(k\) is at most its squared Frobenius norm divided by \(k\).
Here \(\|G_0Z\|_F^2\le\|Z\|_{\rm op}^2 T\), every entry of
\(EE^{\mathsf T}\) has magnitude at most \(n\varepsilon^2\), and
\(\|Z\|_{\rm op}\le\sqrt n+n\varepsilon\). Consequently, if
\(T>0\), then
\[
               4\le \varepsilon(\sqrt n+n\varepsilon)^2
                         +n\varepsilon^2 .
\]
The right side tends to at most \(c_0\) at the claimed radius,
which forces \(T=0\). The argument applies to any sign square with
equal row parities and a Gram defect killing a sign vector, after
switching rows to orient that vector. The existence theorem above
achieves exact panel scores but does not yet achieve this entrywise
radius.

There are examples with entrywise error \(4/n+O(n^{-2})\) satisfying
the two divisibility conclusions and preserving an orthogonal bank of
\(n/4\) sign columns. They require a linear number of sign changes.
[Sharpness under balance and the Gram congruence](entrywise_orthogonal_rounding.md#sharpness-after-imposing-a-balanced-gram-defect)
