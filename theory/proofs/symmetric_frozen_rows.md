# Keeping literal rows orthogonal after symmetric panel repair

Fix \(0<c<1/8\). For every sufficiently large \(n=4m\), take the
symmetric Hadamard crop of order \(n\) and its \(d=(c+o(1))\log_2 n\)
deleted columns \(B\) from the [principal-corner construction](symmetric_prescribed_corner.md).
For every integer \(k=o(\log n)\) one can produce a symmetric sign
matrix \(Z\) of trace zero with the following properties simultaneously.

- \(ZB=BW\), with the same symmetric \(W\) of square \(nI_d\) as
  in the initial panel repair.
- There are \(k\) indices \(j\) whose rows are orthogonal to **every**
  other row. Once such a row has been chosen, every subsequent step
  keeps its entries and its orthogonality. There are at least \(d+2k\)
  linearly independent vectors in \(\ker(Z^2-nI)\).
- Each row differs from the donor crop in at most \(n^{1/2+o(1)}\)
  entries. Every eigenvalue has absolute value within \(n^{1/4+o(1)}\)
  of \(\sqrt n\).

For fixed \(\epsilon>0\) there is also a \(\rho=\rho(c,\epsilon)>0\)
for which \(k=\lfloor\rho\log_2 n\rfloor\) works with bounds
\(n^{1/2+\epsilon}\) and \(n^{1/4+\epsilon}\), respectively. These
are exact Gram conditions on selected coordinates and on the original
panel. A full Hadamard matrix requires all the remaining conditions.
The [single-border argument](prescribed_hadamard_corner.md#a-normalized-core-with-exact-margins)
is the starting point for the iteration. The
[one-shot clean-row construction](symmetric_clean_rows.md) chooses the
marked words together. Here the next word is an already generated row
of the current endpoint. Its entries are kept verbatim even if the
next mark is chosen in response to those entries. At each step one may
also prescribe its panel type and its signs at the earlier marks and on
the diagonal. In particular the final principal sign corner on the marks
may be specified before the first step.

## Choosing another row

Work in the orientation in which the first column of \(B\) is all ones.
Start with the square from the [symmetric panel repair](symmetric_panel_repair.md).
At a later stage let \(I\) be the set of \(l\) frozen indices. Write
\(e\) for the largest number of changes from the fixed crop \(A\) on
one line of the current square, and \(\delta\) for the largest
deviation of an eigenvalue's absolute value from \(\sqrt n\).
In the following estimates assume \(e\le n^{3/5}\),
\(\delta\le n^{2/5}\), and \(d+l+1\le(\log_2 n)/8\). The final
bounds below verify these assumptions at every stage used.

The current classes are given by the rows of \(B\), the entries on
\(I\), and, for choosing the next mark only, the **donor** diagonal
sign. Initially their sizes are \((1+O(n^{-1/8}))n/2^d\).
Choose a new row which splits each such class nearly in half. Indeed
\(\|A\mathbf1_C\|^2\le(n+d)|C|\). For a cell \(C\) of size
\(\gg n/2^{d+l}\), at most \((n+d)n^{1/8}/|C|\) row labels have
absolute sum on \(C\) exceeding \(n^{-1/16}|C|\). Over all cells,
their union has size \(O(4^{d+l}n^{1/8})=O(n^{3/8})\). Avoid this
union and the frozen labels. If type, earlier signs and diagonal have
been requested, choose the new label in their cell, of size
\(\gg n^{7/8}\). Omit the sites where the current diagonal differs
from the donor diagonal; their number is \(O(2^{d+l})\) by the diagonal
count below. This still leaves admissible choices. Changing from \(A\) to the current square
adds at most \(2e\) to such a row sum; omitting the frozen labels costs
at most \(l+1\) entries. Thus each split has relative error
\(O(n^{-1/16})\) since \(|C|\gg n^{7/8}\). Over \(O(\log n)\) splits
the relative error stays \(o(1)\). The new row and all earlier frozen
rows remain physically fixed afterwards, so these are the classes
available at the next stage as well. Denote the chosen index by \(j\),
the enlarged index set by \(J=I\cup\{j\}\), and its complement by \(L\).

## Correcting the new row without changing the old ones

Put \(u=Ze_j\) and \(r=((Z^2-nI)e_j)_L\). The full residual is zero
on \(J\): the old marked coordinates are clean and row \(j\) has
squared norm \(n\). Let \(U=[B,\;Z_{:,I}]_{L,:}\), \(v=u_L\), and set
\[
 p=(I-P_U)v,\qquad \eta=p/\|p\|^2,\qquad K=Z_{L,L}.
\]
Here \(P_U\) projects onto the column space. We have \(U^{\mathsf T}r=0\):
the full defect annihilates \(B\), the old coordinate vectors and
their images under \(Z\). Its symmetry gives the claim after restriction.
The symmetric correction
\[
 S=K-r\eta^{\mathsf T}-\eta r^{\mathsf T}
                 +(v^{\mathsf T}r)\eta\eta^{\mathsf T}
\]
keeps \(SU=KU\) and changes \(Sv\) to \(Kv-r\). With the unchanged
border on \(J\) restored, this gives the original action on \(B\)
and makes all the frozen and newly marked rows orthogonal to the
other rows.

Here are uniform bounds; write \(q=d+l+1\). Before restricting to
\(L\), the old marks and the new row are mutually orthogonal, all of
squared norm \(n\). Their cross Gram with \(B\) has column norms
\(\sqrt{nd}\), since \(B^{\mathsf T}Ze_i=W B_{i,:}^{\mathsf T}\).
Deleting \(l+1\) rows changes the full Gram of \([U,v]\) by operator
norm at most \((l+1)q\). Its least eigenvalue is therefore
\(n-O(\sqrt{nd(l+1)}+(l+1)q)\ge n/2\). Also
\(\|U^{\mathsf T}v\|\le\sqrt{nd}+(l+1)\sqrt q\).
Every row of \(U\) has norm at most \(\sqrt q\). These facts give
\(\|P_Uv\|_\infty=O(q/\sqrt n)\), \(\|p\|^2=(1-o(1))n\),
\(\|\eta\|_\infty=O(1/n)\), and \(\|\eta\|_2=O(1/\sqrt n)\).

Distinct rows of \(A\) have inner products bounded by \(d\). Thus
\(\|r\|_\infty\le d+4e\) and
\(\|r\|_2\le(2\sqrt n+\delta)\delta\). The displayed formula for
\(S\) now gives
\[
        \|S-K\|_{\max}\le C(d+e)/n,\qquad
        \|S-K\|_{\rm op}\le C\delta
\]
with an absolute \(C\).

## Rounding the interior

Let \(P\) project onto the columns of \(D=[U,v]\). To move the interior
strictly inside the sign cube, subtract
\(\alpha(I-P)K(I-P)\) from \(S\), with
\(\alpha=C_0(e+\sqrt n)/n\) for a sufficiently large absolute \(C_0\).
This preserves the action on \(D\). In fact
\((I-P)K(I-P)=K+o(1)\) entrywise, uniformly at the stages used.
To verify this, a row of \(KD\) has norm
\(O(\sqrt{nd}+e+(l+1)\sqrt q)\): the full panel scores have norm
\(\sqrt{nd}\), the old inner products vanish, the last is bounded by
\(d+4e\), and we have removed \(l+1\) terms per coordinate.
The Gram bound for \(D\) therefore gives
\(\|KP\|_{\max}=O((\sqrt{nd}+e+(l+1)\sqrt q)\sqrt q/n)=o(1)\).
Symmetry handles \(PK\), and
\(\|PKP\|_{\max}\le(2q/n)(\sqrt n+\delta)=o(1)\).
The fractional interior now has slack at least \(\alpha/2\) in the
sign cube, adjusting \(C_0\) if necessary, and differs from \(K\)
by \(O(\alpha)\) in each entry. Its operator distance from \(K\)
is \(O(\delta+\alpha\sqrt n)\).

The required scores against the columns of \(D\) depend only on
the augmented type. For example a full panel score on line \(a\)
is \(B_{a,:}W\), and each full score against a marked column is
zero for \(a\in L\). The contributions to subtract at the deleted
coordinates are determined by the \(l+1\) marked entries on line \(a\).
All oriented types occur, with \(G=2^{q-1}\). The binary score targets
belong to the lattice of vectors whose coordinates have common parity.
Indeed the actual binary row of \(K\) already gives the old target
coordinates. Its last score changes by \(r_a/2\), up to sign.
All row sums of the current sign matrix are equal modulo four,
because \(ZB=BW\), the first panel column is all ones, and all entries
of \(W B_{a,:}^{\mathsf T}\) are \(2m\bmod4\) for each sign type.
All row weights therefore have equal parity; at \(4\mid n\) the
inner product of any two such rows is a multiple of four.
Thus the last binary score changes by an even integer.

Apply the [symmetric weighted-margin rounding](symmetric_panel_repair.md#integer-margins-with-symmetry-and-trace)
on \(L\), with \(q\) coordinates and \(G\) classes of comparable
sizes. Its symmetric correction to block totals and cumulative
rounding of individual degrees use only the lattice condition, the
type sizes, and a symmetric fractional solution to the target
equations, all verified above. Here the resulting entry adjustment
is \(O(qG^2/n)=o(n^{-1/2})\), since \(q\le(\log_2 n)/8\).
The operator cost is \(O(qG^2)\).

Keep trace zero by starting from the current diagonal bits on \(L\).
The total of the target binary degrees on the interior is the
current binary total: the first panel column is positive and all
entries on the removed border are frozen. Consequently the sum of
the target diagonal-block totals has the same parity as the current
diagonal sum on \(L\), by symmetry. Correct the parity in each
mismatched class by one diagonal flip, half in each direction.
Both signs of the current diagonal occur abundantly in each class.
Indeed both donor signs occur there, and at most
\(\sum_{a\le l+1}2^{d+a}=O(2^{d+l+1})\) diagonal sites have
changed over all stages, including the initial repair. This is
\(o(n^{7/8})\). The diagonal correction in the cited proof has
additional entry cost \(O(G/n)\) off the diagonal and bounded
operator cost.

The [bipartite and symmetric rounding steps](symmetric_panel_repair.md#making-the-signs-symmetric)
give an endpoint obeying all the target degrees and the chosen diagonal
bits. For clarity, the fractional variance per unfixed entry is
\(O(\alpha)\), and the nearest bit comes from \(K\). For each line
the deterministic edit count after bipartite rounding is
\(O(\alpha n+G)\); after symmetric rounding it is still bounded by
an absolute constant times this quantity, as each disagreement is an
edit on at least one of the two transposed lines. The spectral error
is \(O(\sqrt{(\alpha n+G)\log n}+\log n)\) on an attainable
realization. The frozen border has zero rounding error. In particular
the same new symmetric square satisfies
\[
 \begin{split}
 e_{\rm new}&\le C_1(e+\sqrt n),\\
 \delta_{\rm new}
 &\le C_1\bigl(\delta+qG^2+(e+\sqrt n)/\sqrt n
                +\sqrt{(e+\sqrt n)\log n}+\log n\bigr).
 \end{split}
\]
The constants are absolute: previous row constraints enlarge the
dimension in the explicit lattice correction \(qG^2\), while the
rank correction for each new row uses just one vector \(\eta\).

## How many steps can be taken?

Initially \(e_0=O(d\sqrt n)\) and
\(\delta_0=O(n^{1/4}\sqrt{d\log n}+\log n)\). For all steps under
consideration \(qG^2=O(n^{1/4}\log n)\). The two recurrences give,
for an absolute \(C_2>1\),
\[
    e_l\le C_2^{l+1}\sqrt n\log n,\qquad
    \delta_l\le C_2^{l+1}n^{1/4}(\log n)^2.
\]
For example, first bound \(e_l\) by \((2C_1)^{l+1}\)
times a constant multiple of \(\sqrt n\log n\). Substitution in
the second recurrence leaves an inhomogeneous term bounded by
a constant multiple of \((2C_1)^{l+1}n^{1/4}(\log n)^2\).
Summing the geometric recurrence gives the displayed bounds after
enlarging \(C_2\).

If \(k=o(\log n)\), the exponential factors are \(n^{o(1)}\).
For the fixed-rate statement choose
\(\rho>0\) so that \(c+2\rho<1/8\) and
\(2\rho\log_2 C_2<\min(\epsilon,1/10)\). In both cases the
bounds keep \(e\le n^{3/5}\) and \(\delta\le n^{2/5}\), closing
the induction. Finally \(Z^2=nI\) on the columns of \(B\), on each
marked coordinate \(e_i\), and, by commutation, on each marked
column \(Ze_i\). Restricting to \(L\) leaves the \(d+k\) panel and
word columns independent by the Gram bound. Restoring the \(k\)
coordinate vectors gives the claimed \(d+2k\) independent exact
directions.

The [exact regression](../tests/test_symmetric_frozen_rows.py) checks the new
rank correction, unchanged earlier rows, target parity, and interior
projection at four different frozen-border sizes.
