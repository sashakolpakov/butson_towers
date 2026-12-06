# Symmetric integer margins on a small set of sign patterns

Partition \(n\) coordinates into \(g=O(d)\) labelled classes of sizes
\(n_e\asymp n/d\). Different labels may carry the same sign pattern.
Write \(V\) for the \(d\)-by-\(g\) matrix of their patterns, with
first row all \(+1\). Assume
\[
  \|V\|_{\rm op}\le C\sqrt d,\qquad VP=2I_d,\qquad
  P\in\mathbb Z^{g\times d},\qquad \|P\|_{\rm op}\le C .
\]
All constants below may depend on these fixed bounds and the constants
in the class sizes. Let \(X^0\) be a symmetric real matrix with entries
in \([\alpha,1-\alpha]\). For each line \(i\), let \(b_i\in\mathbb R^g\)
be its vector of counts, namely \(b_{if}=\sum_{j\in f}X^0_{ij}\).
Assume \(h_i=Vb_i\) belongs to the lattice
\(\Lambda=\{v\in\mathbb Z^d:v_j\equiv v_1\bmod2\}\).
Targets may differ within a class.

There is a symmetric fractional array \(X^1\) with integer counts on
every class of every line and the same weighted scores \(h_i\).
Before fixing the diagonal, its displacement from \(X^0\) satisfies
\[
 \begin{split}
 \|X^1-X^0\|_{\max}
   &\le C_1\sqrt{\log(2n)}
                \left(\frac{d^{3/2}}n+\frac{d^3}{n^2}\right),\\
 \|X^1-X^0\|_{\rm op}
   &\le C_1\left(d+\frac{d^2}n
                        (\sqrt d+\sqrt{\log(2n)})\right).
 \end{split}                                                     \tag{1}
\]
In particular \(X^1\) remains inside the binary cube whenever the first
bound is smaller than \(\alpha\). The second bound is \(O(d)\) throughout
that range. The construction can be sampled, and for a sufficiently
large fixed \(C_1\) both bounds hold with probability at least
\(1-n^{-10}\) for \(n\ge2\).

To obtain a **binary** symmetric array one must also choose compatible
diagonal bits. With at least three sites per class, this costs a further
\(O(d/n)\) per off-diagonal entry and \(O(1)\) in operator norm, including
the fixed diagonal. The paragraph on the diagonal below gives the
exact parity condition and shows how to preserve a prescribed trace.
The result extends the integer-margin step of the
[symmetric panel repair](symmetric_panel_repair.md#integer-margins-with-symmetry-and-trace).

## Rounding the class totals

Let \(J\) be the \(n\)-by-\(g\) indicator matrix of the classes and
\(R=J\operatorname{diag}(1/n_e)\). Thus \(J^{\mathsf T}R=I_g\) and
\(\|R\|_{\rm op}=1/\sqrt{\min n_e}\). Put \(T^0=J^{\mathsf T}X^0J\)
and \(H=T^0V^{\mathsf T}\); each row of \(H\) is the sum of the
corresponding \(h_i^{\mathsf T}\). We first need a formal symmetric
integer solution \(T_*\) of \(T_*V^{\mathsf T}=H\); it may have negative
entries. Choose any label \(a\), with coordinate vector \(e_a\) and
pattern \(v_a\). The map
\[
       L_0v=v_1 e_a+\tfrac12 P(v-v_1v_a)
\]
is a right inverse of \(V\), integral on \(\Lambda\). In particular
\(L_0V\) is integral. Since \(VH=VT^0V^{\mathsf T}\) is symmetric, take
\[
       T_*=H L_0^{\mathsf T}+L_0H^{\mathsf T}
                    -(L_0V)(H L_0^{\mathsf T}).
\]
Each summand is integral, and direct multiplication gives the desired
symmetry and equation.

Put \(L=P/2\), \(A=I_g-LV\). This second right inverse, used only
on even residuals, gives \(\|A\|_{\rm op}=O(\sqrt d)\).
Independently round each upper-triangular entry of \(T^0\) to one of
the two surrounding integers in its prescribed residue \(T_*\bmod4\),
with probabilities giving its original mean. Copy across the diagonal
to form \(T'\). Put
\[
               T=T_*+A(T'-T_*)A^{\mathsf T}.
\]
Since \(2A\) is integral and \(T'-T_*\) is divisible by four
entrywise, \(T\) is integral. Also \(VA=0\), giving
\(TV^{\mathsf T}=H\). Because \(T^0-T_*\) is killed by \(V\) on
the left and by \(V^{\mathsf T}\) on the right,
\[
                    T-T^0=A(T'-T^0)A^{\mathsf T}.                \tag{2}
\]

Here and below we use a bounded-entry estimate. If \(E\) is an
\(a\)-by-\(b\) matrix of independent centered random variables bounded
by a fixed constant, then for deterministic \(x,y\) the scalar
\(x^{\mathsf T}Ey\) has a tail at height \(s\|x\|\|y\|\) bounded
by \(2\exp(-c_0s^2)\), by Hoeffding's inequality. The same holds in
the symmetric case with the upper triangle independent: the squared
coefficients of the upper-triangular variables sum to at most
\(2\|x\|^2\|y\|^2\). Taking \(1/4\)-nets on the two unit spheres of
sizes at most \(9^a,9^b\) and using the triangle inequality gives
\(\|E\|_{\rm op}=O(\sqrt a+\sqrt b+\sqrt{\log(2n)})\) with failure
probability at most \(n^{-12}/10\), after fixing the constant.
The net bound follows by packing disjoint radius-\(1/8\) balls within
a ball of radius \(9/8\).

In (2) the independent errors have magnitude at most four. The
operator estimate bounds \(\|T-T^0\|_{\rm op}\) by
\(O(d(\sqrt d+\sqrt{\log(2n)}))\). For each entry apply the scalar
bound to two rows of \(A\), whose norms are \(O(\sqrt d)\). A union
bound gives \(\|T-T^0\|_{\max}=O(d\sqrt{\log(2n)})\).
Add \(R(T-T^0)R^{\mathsf T}\) to \(X^0\) to produce \(X^a\).
It has totals \(T\); its weighted line scores are unchanged. Its
contribution to the first bound in (1) is
\(O(d^3\sqrt{\log(2n)}/n^2)\), and to the second is
\(O(d^2(\sqrt d+\sqrt{\log(2n)})/n)\).

## Rounding each line

Order the rows within each class \(e\). For \(j=0,\ldots,n_e\),
let \(s_{ej}\) be the vector of cumulative counts against all classes
in the first \(j\) rows of \(X^a\). Thus \(Vs_{ej}\in\Lambda\).
At an interior prefix let \(w=L_0Vs_{ej}\). Independently for every
coordinate, prefix and class, round \(s_{ej}\) to a vector \(s'\)
of integers congruent to \(w\bmod2\), again preserving the mean.
Set
\[
          t_{ej}=w+A(s'-w)=s_{ej}+A(s'-s_{ej}).
\]
This vector is integral, and \(Vt_{ej}=Vs_{ej}\).
Use \(t_{e0}=s_{e0}=0\) and \(t_{e,n_e}=s_{e,n_e}=T_{e,:}^{\mathsf T}\)
exactly. The endpoint does not need to have the parity used for an
interior prefix.

The first differences of \(t_{ej}\) give all the required integer line
counts. Let \(D\) be the \(n\)-by-\(g\) matrix of discrepancies between
these counts and those in \(X^a\). We have
\(DV^{\mathsf T}=0\), and \(J^{\mathsf T}D=0\) by telescoping at the
endpoints. Conditional on the totals, the raw interior errors \(s'-s_{ej}\)
form an independent, centered matrix with entries bounded by two.
Put them in an \(n\)-by-\(g\) array \(E\), using zero on the last
row of each class. Then \(D=\partial E A^{\mathsf T}\), where
\(\partial\) differences successive rows in each class from an initial
zero. Its norm is at most two since it subtracts a truncated shift.
The net estimate yields \(\|E\|_{\rm op}=O(\sqrt n)\), using \(d\le n\)
and \(g=O(d)\). Applying the scalar estimate to each row of \(E\)
and each row of \(A\), then differencing and taking the union bound,
gives
\[
       \|D\|_{\rm op}=O(\sqrt{nd}),\qquad
       \|D\|_{\max}=O(\sqrt{d\log(2n)}).
\]

Finally set \(X^1=X^a+D R^{\mathsf T}+R D^{\mathsf T}\).
This is symmetric, and \(X^1J=X^aJ+D\) since \(J^{\mathsf T}D=0\).
Hence all line counts and weighted scores are as claimed. The two
last terms cost \(O(d^{3/2}\sqrt{\log(2n)}/n)\) per entry. Their
operator cost is \(O(d)\) by the bound on \(\|R\|_{\rm op}\).
This proves (1) on the joint event for the two rounds. Negative counts
are excluded automatically when the perturbation is within the cube.
For the \(O(d)\) simplification note that the slack condition forces
\(d^{3/2}/n=O(1)\) and \(d\sqrt{\log(2n)}/n=O(1)\).

## Diagonal bits and final binary rounding

Let \(T_{ee}\) be the integer total on diagonal block \(e\). If the
desired **binary** trace is \(s\), we need diagonal bits summing to
\(s\) and an even off-diagonal total in every diagonal block. Exactly
these choices are possible before taking account of the off-diagonal
slack:
\[
  \sum_e p_e\ \le s\le\
      \sum_e\bigl(n_e-((n_e-p_e)\bmod2)\bigr),\qquad
          s\equiv\sum_e p_e\bmod2,\quad p_e=T_{ee}\bmod2 .
\]
Indeed the allowed bit counts in class \(e\) are
\(p_e,p_e+2,\ldots\) up to the largest such count at most \(n_e\).
Their sum has no gaps of its allowed parity. The parity of the total
is known before rounding, since symmetry gives
\(\sum_e T_{ee}\equiv\sum_{ef}T_{ef}\pmod2\); the latter total is
fixed by the first row of \(V\). A common useful case starts with
reference bits of trace \(s\) and both kinds present in every class.
If the parity condition holds, there are evenly many mismatched
classes. Flip one bit in each, increasing half of their counts and
decreasing the other half. For a trace-zero sign output take \(s=n/2\).

Given the selected bits, set the diagonal of \(X^1\) to them. Within
a class of size \(s_e\ge3\) let \(r_i\) be the required correction to its
\(i\)-th row sum after this change. Put
\[
       z_i=\frac{r_i-\sum_{j\in e}r_j/(2s_e-2)}{s_e-2}.
\]
Adding \(z_i+z_j\) at all distinct \(i,j\) of this class restores
its row and column counts. Since \(|r_i|\le1\), the off-diagonal
change is \(O(d/n)\) and the operator cost of the entire block
diagonal correction is \(O(1)\). With this much additional slack
all free cells remain in the binary cube.

Round each ordered block with its integral degrees, freezing the
prescribed diagonal. Bipartite flow integrality applies because the
corrected fractional array is feasible with those degrees. The resulting
binary array has matching row and column degrees into every class.
The [Euler-trail repair](symmetric_panel_repair.md#making-the-signs-symmetric)
then makes it symmetric, preserving all these integer counts and the
diagonal. If \(v\) bounds the maximum full-line sum of the corrected
fractional cell variances, the bipartite degree diffusion on a common
clock has operator error \(O(\sqrt{v\log(2n)}+\log(2n))\).
For each block line its protected cost from the initial nearest bits
starts at most twice *that line's* variance and increases by at most
seven after it has fewer than eight fractional cells. Take the nearest
bits symmetrically. Summing over classes bounds each full line's
number of edits by \(2v+7g\). In the ensuing Euler rounding each vertex
has \(O(v+g)\) incident disagreements. The symmetric binary endpoint
therefore has operator error \(O(\sqrt{(v+g)\log(2n)}+\log(2n))\)
from this fractional square on an attainable realization.
[Protected nearest-bit cost](spectral_degree_rounding_diffusion.md#one-variable-per-path) ·
[Common-clock block rounding](prescribed_hadamard_corner.md#repairing-the-deficient-subspaces-on-both-axes)
The estimate (1) concerns the cost before this final binary step.

The [exact controls](../tests/test_thin_symmetric_margin_rounding.py)
check both congruence corrections, distinct labels with the same
pattern, nonzero random corrections, integral scores with varying
targets, and the two operator factorizations.

## A multiscale bank removes the square-root loss

Let \(d\ge4\) be dyadic. Take the [multiscale sign library](multiscale_anchors.md#coordinate-classes-and-their-multiplicities)
with \(g=O(d\log(2d))\) labelled columns, including an optional
additional orthogonal-row library of width \(O(d)\). Thus \(VV^{\mathsf T}=gI_d\).
Writing \(D_b=I_{d/b}\otimes H_b\) for the block Walsh matrix, the library
has signed selectors \(P_b\) with \(VP_b=2D_b\), for all dyadic \(1\le b\le d\).
Their row supports are disjoint, and \(P_b^{\mathsf T}P_b=2I_d\).
Suppose every class size is comparable to \(n/g\).

Under the same hypotheses on the symmetric fractional input and the
weighted scores, there is a symmetric fractional output with the same
scores and integer counts, now with the following costs. Put
\(l=\log(2d)\), \(u=\log(2n)\).
\[
\begin{split}
 \|\Delta X\|_{\max}
     &\le C\left(\frac{g}{n}\sqrt{lu}
                    +\frac{g^2}{n^2}l\sqrt u\right),\\
 \|\Delta X\|_{\rm op}
     &\le C\left(\sqrt{gl}
                  +\frac{g}{n}l(\sqrt g+\sqrt u)\right).           \tag{3}
\end{split}
\]
The optional diagonal correction has the same additional costs \(O(g/n)\)
off the diagonal and \(O(1)\) in operator norm. In particular
\(d=o(n/(\log n)^2)\) gives \(o(1)\) entrywise margin cost and
\(o(\sqrt n)\) operator cost. If the input slack itself tends to zero,
the first bound in (3), including the diagonal cost if used, must still
fit within that slack. The statement concerns exact weighted margins
in the fractional square; it does not supply the initial geometric
construction or make its final binary rounding error vanish.

### A basis for carrying remainders between scales

Set \(b_i=d/2^{i-1}\) for \(1\le i\le m=1+\log_2 d\). Use
\[
   C_0=I_g,\quad C_i=P_{b_i},\quad W_i=VC_i,\qquad W_m=2I_d .
\]
Here the \(C_i\) map auxiliary coefficient spaces of dimensions
\(g,d,\ldots,d\) into the labelled pattern space. Put
\[
   M_0=H_d^{\mathsf T}V/(2d),\qquad
   M_i=D_{b_{i+1}}^{\mathsf T}D_{b_i}/b_{i+1}
                          \quad(1\le i<m).
\]
Then \(W_{i+1}M_i=W_i\).
The first map has norm \(\sqrt{g/d}/2=O(\sqrt l)\);
the others have norm \(\sqrt2\) by the Walsh Gram identities.
Let \(\mathcal L\) be the rectangular block matrix with block columns
indexed by \(0,\ldots,m-1\) and block rows by \(0,\ldots,m\).
Column block \(i\) has \(I\) in row \(i\), \(-M_i\) in row \(i+1\),
and zeros elsewhere. Set
\[
 \Gamma=[C_0,\ldots,C_m]\mathcal L,\qquad p=g+(m-1)d=O(g).
\]
We have \(V\Gamma=0\) and \(\|\Gamma\|_{\rm op}=O(\sqrt l)\).
Indeed \(\mathcal L\) is a diagonal embedding minus a one-step
block shift, of norm at most \(1+\max_i\|M_i\|\). The map
\([C_0,\ldots,C_m]\) has norm at most \(\sqrt3\), since the selectors
have pairwise disjoint row supports. Write \(\Gamma_0=I_g-C_1M_0\)
for its first block. It is the identity on \(\ker V\).

To round a real \(x\in\ker V\) to an integral vector in the same
kernel, embed its coefficients as \(s^0=(x,0,\ldots,0)\in\mathbb R^p\).
Choose \(s_i\) in order, rounding each coordinate of \(s_i^0\)
unbiasedly to the two surrounding points of the translated lattice
that makes \((\mathcal Ls)_i\) an even integer. This is possible because
that entry is \(s_i\) plus a quantity already determined by the preceding
block. Although \(x\) need not have integral entries, the final
unrounded block of \(\mathcal Ls\) must also be integral: it is
\(-\frac12\sum_{i<m}W_i(\mathcal Ls)_i\). Therefore \(\Gamma s\) is
integral, belongs to \(\ker V\), and differs from \(x\) by
\(\Gamma(s-s^0)\). Each new coefficient error is centered conditional
on the preceding choices and has magnitude at most two.

### Symmetric class totals

Use the formal symmetric integer \(T_*\) constructed above, taking
\(P=P_1\) in its formula. Set \(\Delta=T^0-T_*\), and embed \(\Delta\)
as block \(00\) of a \(p\)-square array \(S^0\), with all other blocks
zero. Then \(\Gamma S^0\Gamma^{\mathsf T}=\Delta\).
Construct a symmetric \(S\) one upper block at a time, in increasing
order of \(i+j\). For each \(i,j<m\) require that the corresponding
block of \(Y=\mathcal L S\mathcal L^{\mathsf T}\) have all entries
divisible by four. In fact
\[
 Y_{ij}=S_{ij}-M_{i-1}S_{i-1,j}
               -S_{i,j-1}M_{j-1}^{\mathsf T}
               +M_{i-1}S_{i-1,j-1}M_{j-1}^{\mathsf T}
\]
with terms involving negative indices omitted. All terms after \(S_{ij}\)
are already fixed. Round each entry of \(S^0_{ij}\) unbiasedly to the
translated lattice of step four specified by these terms. On diagonal
blocks the offset is symmetric, so round only the upper triangle and
copy it to the lower. On other blocks copy the transposed block.
Every upper-triangular error has magnitude at most four and mean
zero conditional on all earlier choices.

Only the last block row and column of \(Y\) were uncontrolled.
Since \([W_0,\ldots,W_m]\mathcal L=0\), for \(j<m\) we have
\(Y_{mj}=-\frac12\sum_{i<m}W_iY_{ij}\), which is even integral.
The doubly terminal block is
\[
                 Y_{mm}=\frac14\sum_{i,j<m}W_iY_{ij}W_j^{\mathsf T},
\]
which is integral. Consequently the class totals
\[
     T=T_*+\Gamma S\Gamma^{\mathsf T}
       =T_*+[C_0,\ldots,C_m]Y[C_0,\ldots,C_m]^{\mathsf T}
\]
are symmetric integral and meet exactly the required margins.
Their discrepancy is \(\Gamma(S-S^0)\Gamma^{\mathsf T}\).

Conditional centering suffices for the same bilinear tail and net
bounds used above. For a fixed scalar weighted sum of the successive
errors, condition on the past and apply the bounded-variable exponential
moment bound at each step. Multiplying these bounds gives a subgaussian
tail with scale a constant times the Euclidean norm of the weights.
For symmetric matrices combine the two transpose weights before doing
this. Hence, with failure probability at most \(n^{-12}/10\) after
fixing absolute constants,
\[
 \|T-T^0\|_{\max}=O(l\sqrt u),\qquad
 \|T-T^0\|_{\rm op}=O(l(\sqrt g+\sqrt u)).
\]
Use \(R(T-T^0)R^{\mathsf T}\) as before. This supplies the second
term of each bound in (3).

### Line counts and attainable class sizes

For each interior prefix use the vector rounding on
\(x=s_{ej}-L_0Vs_{ej}\). Add back the integral vector \(L_0Vs_{ej}\),
and again use the exact integer endpoints. The tall raw coefficient
error \(E\) has shape \(n\times p\); conditional centering within and
between the prefixes gives \(\|E\|_{\rm op}=O(\sqrt n)\) by the same
net argument, since \(p=O(g)=O(n)\). The line discrepancies are now
\(D=\partial E\Gamma^{\mathsf T}\). Each entry of \(E\Gamma^{\mathsf T}\)
is \(O(\sqrt{lu})\) with the required joint probability by the scalar
tail bound. Normalized replication in
\(DR^{\mathsf T}+RD^{\mathsf T}\) proves the first terms of (3).
The integral diagonal conditions and subsequent binary step are
unchanged. All estimates can be attained at once by a union bound.

The multiplicities required in (3) are available at every sufficiently
large \(4\mid n\) with dyadic \(d\ge4\), \(d\to\infty\), \(d\log d=o(n)\).
There are \(h=1+2(1+\log_2 d)\) whole square libraries before the
extra one, of total width \(g_0=dh\). Take the largest odd \(s\)
at most \(n/(g_0+5d)\). Choose \(4d\le r<5d\) with
\(sr\equiv n\bmod d\); in particular \(4\mid r\). Append a \(d\)-by-\(r\)
sign array with orthogonal rows and make its first row all positive by
column switches. Such an array exists at every sufficiently large
admissible \(r\) by the [partial-row theorem](partial_row_join.md), which
gives more than \(r/4\) orthogonal rows. Give all labels multiplicity
\(s\). The remaining width is \(dN=n-s(g_0+r)\), with \(0\le N=O(s+h)\).
Distribute the \(N\) extra copies as evenly as possible among the \(h\)
whole square libraries. Each resulting multiplicity is
\(\asymp s\asymp n/g\), \(g=g_0+r\). Every library has orthogonal
rows, so \(V\operatorname{diag}(n_e)V^{\mathsf T}=nI_d\).

### Giving the top Walsh scale more sites

A different choice of multiplicities reaches the full range
\(d\log d=o(n)\) with \(o(\sqrt n)\) operator cost and \(o(1)\)
entry cost when \(d=o(n/\log n)\). Give the \(2d\) labels in
\(P_d\) multiplicities \(\asymp n/d\), and all other labels
multiplicities \(\asymp n/(d\log(2d))\).
With \(z=d\sqrt{lu}/n\), the two rounding costs are now
\[
 \|\Delta X\|_{\max}=O(z+z^2),\qquad
 \|\Delta X\|_{\rm op}
  =O\left(\sqrt{dl}+\frac{dl}{n}(\sqrt{dl}+\sqrt u)\right).        \tag{4}
\]
The optional trace correction costs \(O(dl/n)\) off the diagonal
and \(O(1)\) in operator norm.

In fact every row of \(\Gamma\) outside the top selector has bounded
absolute row sum. Its block-zero part is a coordinate vector. Each
lower transition is \(I\otimes H_2\otimes I\) in the tensor ordering
specified above, hence it has at most two entries, both signs, in
each row. The disjoint selector supports leave at most two more block
terms in any physical row. Also the submatrix of \(\Gamma\) on these
non-top rows has bounded operator norm: deleting the top rows deletes
the entire \(C_1 M_0\) term, and the remaining block shift has bounded
norm. On the top rows the previous \(O(\sqrt l)\) operator bound
suffices. As \(R^{\mathsf T}R=\operatorname{diag}(1/n_e)\), this
gives \(\|R\Gamma\|_{\rm op}=O(\sqrt{dl/n})\). Apply this bound on both
sides of the total error and one side of the prefix error to get (4)'s
operator estimate.

A non-top prefix error is bounded by an absolute constant because the
individual raw errors are bounded. On top rows it is
\(O(\sqrt{lu})\) by the conditional scalar tail bound. For a class
total with two non-top indices the absolute error is bounded by a
constant, using the bounded absolute sums on both sides. With one
top index it is \(O(\sqrt{lu})\) by the scalar tail bound, and with
two top indices it is \(O(l\sqrt u)\). Divide by the corresponding
class size for a prefix and both class sizes for a total. Using
\(l=O(u)\) yields the stated \(O(z)\) and \(O(z^2)\) costs.
Thus for \(d=o(n/\log n)\) the entry cost tends to zero as well.

To obtain these sizes at every such order, perform the preceding
multiplicity construction with \(s\) the largest odd integer at most
\(n/(2(g_0+5d))\). The same congruence supplies the extra width \(r\).
Now the remaining \(N=(n-s(g_0+r))/d\) whole-library copies are
\(\asymp n/d\). Divide them as evenly as possible between the two top
libraries. All other labels keep multiplicity \(s\), and orthogonality
still holds exactly. The [exact replay](../tests/test_thin_symmetric_margin_rounding.py)
also verifies the block transfer, conditional congruence rounding, and
automatic integral terminal row and column.
