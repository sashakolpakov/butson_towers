# Cleaning logarithmically many rows of a symmetric sign matrix

Fix \(b,c>0\) with \(b+c<1/8\). At every sufficiently large
\(n\equiv0\bmod4\) there is a symmetric trace-zero sign matrix \(Z\)
with the following simultaneous properties.

* For \(k=\lfloor b\log_2 n\rfloor\) distinct indices \(i\),
  \(Z^2e_i=ne_i\). Each of these actual rows is perpendicular to every
  other row, and the same indices give clean columns.
* The \(d=(c+o(1))\log_2 n\) sign columns of the symmetric crop panel
  \(B\) retain their integral action \(ZB=BW\), with \(W^2=nI_d\).
  The Gram matrix \(Z^2\) equals \(nI\) on a space of dimension at
  least \(d+2k\).
* Every eigenvalue of \(Z\) has absolute value
  \(\sqrt n+O(n^{1/4}(\log n)^{O(1)})\). Each row differs from the
  original symmetric crop in at most \(O(\sqrt n(\log n)^{O(1)})\)
  entries.

One may prescribe the entire symmetric \(k\)-by-\(k\) sign corner
on the selected labels and their \(k\) panel patterns in advance.
Each panel pattern must have positive first coordinate in the chosen
gauge. The physical indices realizing these data are chosen in the
construction.

More generally the first two conclusions and the same edit bound hold
when \(c<1/8\) and \(b+c<1/4\). The spectral error is then
\(O(n^{1/4}(\log n)^{O(1)}+n^{2(b+c)+o(1)})=o(\sqrt n)\).
The construction fixes all the distinguished lines before rounding the
remaining square. The older anchor construction made \(o(\log n)\)
rows and columns clean in a square without the required symmetry
or prescribed panel action. The symmetric panel rounding supplies
the starting matrix here. [Earlier orthogonal anchors](orthogonal_anchors.md) ·
[Symmetric crop and rounding](symmetric_panel_repair.md)

## Choosing the rows and correcting their mutual inner products

Work in the panel gauge where the first column of \(B\) is positive.
Use the symmetric starting matrix \(Z_0\) with \(Z_0B=BW\),
\(B^{\mathsf T}B=nI_d\), and \(W=W^{\mathsf T}\) even. Let \(\delta\ge1\)
bound the deviations of its singular values from \(\sqrt n\), and let
\(e_0\) bound its edits per line from the gauged crop. We can take
\(\delta=O(n^{1/4}\sqrt{d\log n}+\log n+d)\) and \(e_0=O(d\sqrt n)\).
Distinct crop rows have dot of magnitude at most \(d\). The signs of
the diagonal of \(Z_0\) each occur \(\asymp n/2^{d-1}\) times in
every initial panel class: its construction changed at most one
diagonal sign per class from the donor. Its Gram error
\(G_0=Z_0^2-nI\) has operator norm \(O(\sqrt n\,\delta)\).

Choose labels one at a time, building sign columns \(s_j\) close to
\(Z_0e_{i_j}\). Require
\[
       s_j^{\mathsf T}B=(B W)_{i_j,:},\qquad
       s_i^{\mathsf T}s_j=n\mathbf1_{i=j}.
\]
Put \(G=2^{d+k-1}\), \(a=k^{3/2}\sqrt G\), and
\(L=C(a\delta+a^2)\) with a sufficiently large absolute \(C\).
Each selected column will use at most \(L\) sign changes. In both
ranges in the theorem \(L=o(\sqrt n)\) and \(\sqrt{kL}=o(n^{1/4})\).
At each step partition all physical indices by their \(B\) pattern,
the old \(s_j\) signs and their \(Z_0\) diagonal sign. We keep every
class comparable to \(n/2^{d+j}\) after \(j\) steps.

For any present class of size \(m\), the squared sum over all candidate
columns of their imbalances on it is at most
\(\|Z_0\|_{\rm op}^2m=O(nm)\). Take \(\rho=(\log n)^{-2}\).
At most \(O(4^{d+k}/\rho^2)=o(n/G)\) labels fail to split at least
one present class within \((1\pm\rho)/2\) of its size. For an old
column \(s_j\), away from its own label,
\[
 \|(Z_0s_j)_{-i_j}\|_2
 \le \|G_0e_{i_j}\|_2+\|Z_0\|_{\rm op}\|s_j-Z_0e_{i_j}\|_2
 =O\bigl(\sqrt n(\delta+\sqrt L)\bigr).
\]
The desired new label's panel pattern, signs against the previous
selected labels, and diagonal sign define one current class of size
at least \(c_1 n/G\) for an absolute \(c_1>0\). Over all old columns
we can exclude fewer than \(c_1 n/(3G)\) candidates and ensure all
the relevant dots have magnitude at most \(C_1\sqrt{kG}(\delta+\sqrt L)\),
by summing squares and choosing \(C_1\) large enough. Also exclude
all previous labels and every site previously edited, at most
\(k(1+L)=o(n/G)\) sites. Choose one remaining label \(i\) in the
specified class and write \(z=Z_0e_i\).

Every dot \(z^{\mathsf T}s_j\) is divisible by four. Indeed
the full signed sums of the old columns \(s_j\) still equal those
of \(Z_0e_{i_j}\) by the first panel equation. The sums of all
columns of \(Z_0\) are equal modulo four, since \(Z_0\mathbf1=BW e_1\)
and \(W\) is even. Thus the Hamming distance between \(z\) and
\(s_j\) is even. To change one dot by \(+4\) or \(-4\), choose two
sites with identical \(B\) pattern and identical previous signs
except for opposite \(s_j\) signs. Choose opposite \(z\) signs,
with \(z s_j\) having the required common sign. Flipping \(z\) at
these sites preserves every panel score and every other old dot.
Never use a site twice or a selected label, including \(i\).
The total number of changes needed is at most
\(C_1 a(\delta+\sqrt L)/2\le L\) by our choice of \(C\).
After splitting, each required bin has \(\gg n/2^{d+k}\gg k+L\)
available sites. The resulting \(s\) is the new column.

For the class-size induction, all changes in a
given step perturb the count in any child class by at most \(L\).
Relative to the smallest target class, this is \(O(LG/n)\). Over
\(k\) steps \(k(\rho+LG/n)=o(1)\), so the split bounds and initial
lower and upper constants imply the asserted comparability at every
stage. Removal of the selected labels costs only \(k=o(n/G)\)
per class. In particular both diagonal signs still occur abundantly.

Let \(I\) be the set of selected labels in their construction order,
\(F\) its complement, and \(S=[s_1,\ldots,s_k]\). Avoiding the old
edited sites when choosing a label, and avoiding all old labels when
changing a column, ensures \(S_I=(Z_0)_{II}\). This symmetric
corner permits \(S\) to be frozen as both rows and columns. We have
\[
       S^{\mathsf T}S=nI_k,\quad S^{\mathsf T}B=B_IW,\quad
       \|S-(Z_0)_{:,I}\|_F\le 2\sqrt{kL}.                       \tag{1}
\]

## Enforcing all the constraints on the remaining square

Write \(E_I\) for the columns of the identity with indices in \(I\),
\(T_*=[B,S]\), and \(J_*=[BW,nE_I]\). We need \(ZT_*=J_*\).
Let \(\widetilde Z\) be \(Z_0\) with the selected rows and columns
replaced by \(S^{\mathsf T},S\). It already realizes these equations
at \(I\) by (1); its free square is \(A=(Z_0)_{FF}\).
Set \(T=(T_*)_F\), \(K=(J_*-\widetilde ZT_*)_F\) and \(t=d+k\).
The full matrix \(T_*^{\mathsf T}J_*\) is symmetric: its diagonal
blocks are \(nW,nS_I^{\mathsf T}\) and its off-diagonal blocks
are \(nB_I^{\mathsf T},nB_I\). Hence \(T^{\mathsf T}K\) is symmetric.
The diagonal blocks of \(T_*^{\mathsf T}T_*\) are \(nI\), and its
mixed block has norm at most \(\sqrt{ndk}\), by (1). Removing the
\(k\) selected rows changes its norm by at most \(kt\). It follows
that the least eigenvalue of \(T^{\mathsf T}T\) is \(n(1-o(1))\).

The residual has the bounds
\[
 \|K\|_{\max}=O(e_0+d+L+k),\qquad
 \|K\|_{\rm op}=O\bigl(\sqrt n(\delta+\sqrt{kL})\bigr).          \tag{2}
\]
For the first bound, each panel score comes from at most \(k\)
changed frozen sites in a free row. Its score against \(s_j\) differs
from the original cross Gram of distinct crop rows by at most
\(4e_0+2L+2k\). For the second bound note that
\(\|\widetilde Z-Z_0\|_{\rm op}\le4\sqrt{kL}\) and
\(\|T_*\|_{\rm op}=O(\sqrt n)\). The original residual on the
\(B\) columns is zero. On the other columns it is bounded by
\(\|G_0E_I\|_{\rm op}+\|Z_0\|_{\rm op}\|S-Z_0E_I\|_{\rm op}\).
These prove (2).

Let \(Q=T(T^{\mathsf T}T)^{-1}\), \(P=QT^{\mathsf T}\), and set
\[
           H=KQ^{\mathsf T}+QK^{\mathsf T}
                      -Q(T^{\mathsf T}K)Q^{\mathsf T}.
\]
Then \(H=H^{\mathsf T}\) and \(HT=K\). We have
\(\|Q\|_{\rm op}=O(n^{-1/2})\) and each row has norm \(O(\sqrt t/n)\).
The first two terms of \(H\) have entries \(O(t\|K\|_{\max}/n)\).
The last has entries \(O(t\|K\|_{\rm op}/n^{3/2})\). Its operator
norm is bounded by \(\|K\|_{\rm op}\|Q\|_{\rm op}\), since it is
\(PKQ^{\mathsf T}\). Thus
\[
       \|H\|_{\max}=O(t(e_0+d+L+k+\delta+\sqrt{kL})/n),\qquad
       \|H\|_{\rm op}=O(\delta+\sqrt{kL}).
\]
Take \(\alpha\) a sufficiently large constant times
\(t(e_0+d+L+k+\delta+\sqrt{kL}+\sqrt n)/n\).
It is \(n^{-1/2}(\log n)^{O(1)}\). The symmetric fractional interior
\[
                  A+H-\alpha(I-P)A(I-P)
\]
meets the desired scores and has cube slack at least \(\alpha/2\).
Indeed \(AP=(AT)Q^{\mathsf T}\). The rows of \(AT\) have norm
\(O(\sqrt{nd}+k\sqrt t+\sqrt t\,\|K\|_{\max})\), by their target
scores minus the frozen contribution and \(K\). Therefore
\(\|AP\|_{\max}=o(1)\), and similarly for \(PA\). The projector
column norms are \(O(\sqrt{t/n})\), giving
\(\|PAP\|_{\max}=O(t/\sqrt n)\). Hence \((I-P)A(I-P)=A+o(1)\)
entrywise. This proves the slack claim and also shows every free
entry is within \(O(\alpha)\) of its old sign.

## Integer degrees, the diagonal and the final spectral estimate

Each free row of \(T\) is a sign pattern beginning in \(+1\).
All \(G=2^{t-1}\) patterns occur, with sizes \(\asymp n/G\).
The target for the free signed scores depends only on this type,
since the fixed entries of a free row on \(I\) are precisely the
last \(k\) coordinates of its type. The binary score vector belongs
to the lattice of integer vectors with all coordinates equal modulo
two. To see the parity without any assumption about the changed
frozen entries, start with the original *full* row of \(Z_0\).
Its desired change in signed score on \(B\) is zero; on \(s_j\)
it is \(- (Z_0s_j)_\ell\) at a free row \(\ell\). This is divisible
by four by the common signed-sum argument above. In binary scores
these changes are therefore even in every coordinate. Each site
altered on the frozen part contributes, after division by two,
one signed row of \(T_*\). All its coordinates are odd. After
subtracting the frozen contribution from the desired change,
the residual difference belongs to the same-parity lattice.
The current free binary score is itself a sum of pattern vectors.
This establishes the required lattice condition for the target.

Apply the symmetric panel rounding to this free square, using the
same degree vector on corresponding lines of transposed blocks.
For precision, rounding block totals and correcting them by the
same-parity lattice right inverse costs \(O(t^2G^2)\) per total.
Rounding cumulative row degrees costs \(O(tG+t^2G^3/n)\) per
degree. On the fractional cells their row and column corrections
are \(O(tG^2/n+t^2G^4/n^2)=o(\alpha)\), since \(b+c<1/4\).
The integer and fractional symmetric block-total compatibilities
follow from the symmetric fractional interior just constructed.

Prescribe the free diagonal to retain the original full trace.
The total number of negative entries required in the full square
is fixed by the all-positive first panel column. Modulo two it
equals the original full negative diagonal count, since \(Z_0\)
is symmetric. The desired sum of the free diagonal bits has the
same parity as the sum of all free block totals: the two frozen
cross rectangles contribute an even number of negative entries,
and the frozen principal square is symmetric. Thus an even number
of free classes have incorrect diagonal parity relative to the old
diagonal. Change one available bit in each such class, half up and
half down. Abundance of both old diagonal signs in each class was
ensured during selection. The diagonal correction costs \(O(G/n)\)
on each remaining cell in that class.

The symmetric degree rounding now keeps the integer scores and
these diagonal entries. The change from the fractional free square
has operator norm
\[
      O\bigl(tG^2+1+\sqrt{(n\alpha+G)\log n}+\log n\bigr)
\]
at some endpoint, and costs \(O(n\alpha+G)\) changes from \(Z_0\)
on each free line, in addition to the frozen sites. These are the
line-variance and degree-correction estimates in the symmetric
rounding proof, with \(O(\alpha)\) variance per cell and \(G\)
block lines at every vertex. The initial freezing, the correction
\(H\) and the shrinkage cost \(O(\delta+\sqrt{kL}+\alpha\sqrt n)\)
in operator norm. Together these give the two asserted spectral
ranges, using \(G=n^{b+c+o(1)}\). The selected lines retain their
initial edit bound \(e_0+L\). [Symmetric degree rounding](symmetric_panel_repair.md#making-the-signs-symmetric)

Finally \(Z^2B=nB\), \(ZE_I=S\), and \(ZS=nE_I\). The sign columns
of \([B,S]\) remain independent after restricting to \(F\), by the
lower Gram bound for \(T\). Thus the \(d+2k\) columns of \([B,S,E_I]\)
are independent exact Gram directions. The other Gram directions
can still have nonzero error. [Exact finite replay](../tests/test_symmetric_clean_rows.py)
