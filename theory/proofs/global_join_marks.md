# Logarithmically many global rows and columns at one join

Let \(a<b\) be Hadamard orders divisible by four, let \(n=a+b\), and
write \(d=b-a=o(b)\). Fix a successful two-axis signed boundary,
including its actual choices of retained rows and signs. Thus
\(A\) is Hadamard of order \(a\), \(B,C\) are \(a\)-by-\(b\) sign
matrices with \(BB^{\mathsf T}=CC^{\mathsf T}=bI_a\), and
\[
 By=Az,\quad Cv=A^{\mathsf T}w,\qquad
 B_{*,1}=w,\quad C_{*,1}=z,\qquad y_1=v_1=s_0\in\{-1,1\}.
\]
The intended sign square is \(X=[A\ B;C^{\mathsf T}\ Z]\). Its first
lower row \((z^{\mathsf T},-y^{\mathsf T})\) and first right-hand
column \((w;-v)\) are already fixed. Call these the pivots. A global
row is perpendicular to every other complete row, and similarly for
a global column. [Sampling the fixed boundary](two_axis_score_extension.md)

At every sufficiently large \(4\mid n\), use the split
\(d=(2+o(1))n^{7/8}(\log n)^2\). Set
\[
                     k=\left\lfloor\tfrac38\log_2 b\right\rfloor .
\]
For **every** successful boundary at that split, one can choose \(k\)
native rows and \(k\) native columns, then fill **one** sign corner
\(Z\) making all those lines and both pivots global. The \(a+1\)
prescribed rows remain a mutually perpendicular family, as do the
\(a+1\) prescribed columns. The boundary sampler succeeds with
probability \(1-O((\log n)^{-3/2})\). Conditional on its success, the
completion of the marked constraints below is guaranteed. It leaves
the other unrestricted row pairs and column pairs unresolved.
[Two native marks by four rectangles](two_global_join_lines.md)

The sufficient condition used below applies to any fixed signed
boundary as above. Write \(G=2^k\), \(K=k+1\), and put
\[
        T=\sqrt{Kb}+K^{3/2}G+K^2G^3/b .
\]
It suffices that \(GT=o(d)\). In particular \(G=o(\sqrt b)\).
For \(G\le b^{3/8}\) and \(K=O(\log b)\), the three terms of \(GT\)
are bounded respectively by
\(O(b^{7/8}\sqrt{\log b})\), \(O(b^{3/4}(\log b)^{3/2})\), and
\(O(b^{1/2}(\log b)^2)\). All are \(o(d)\) at the asserted split.
For a wider gap \(d\asymp b/\log b\), the same criterion permits, for
example, \(k=\lfloor\log_2(\sqrt b/(\log b)^3)\rfloor\).

## Selecting the native labels

Let \(S\) be an ordered choice of \(k\) distinct native row labels
and \(L\) an ordered choice of \(k\) native column labels. For a
head coordinate \(q\) and a suffix coordinate \(j>1\) define types
in \(\{-1,1\}^k\) by
\[
       \sigma_q=-z_q A_{S,q},\qquad \tau_j=y_j B_{S,j}.
\]
For the transposed problem use, for \(p\le a,\ i>1\),
\[
       \omega_p=-w_p A_{p,L}^{\mathsf T},\qquad
       \nu_i=v_i C_{L,i}.
\]
Also set \(\tau_1=s_0 w_S\), \(\nu_1=s_0 z_L\). These two pivot
coordinates are excluded from the counts. Write \(m_\tau,N_\tau\)
for the multiplicities of \(\sigma,\tau\) of each type, and
\(m'_\nu,N'_\nu\) for those of \(\omega,\nu\).

We can choose \(S,L\) so that each count is within \(O(\sqrt b)\)
of its own mean over types, namely \(a/G\) or \((b-1)/G\).
For example, take \(S\) uniformly without replacement. For a nonempty
subset of its \(k\) positions the corresponding binary Fourier
coefficient of the \(\sigma\)-counts is the sum over \(q\) of the
product of the selected type signs on those positions. Condition on
all but one of the sampled row labels. The sum over the remaining
choices of the squared coefficient is at most \(a^2\), because it
pairs a fixed sign word against distinct rows of \(A\). For \(\tau\)
the fixed word has modulus one on \(j>1\) and zero at \(j=1\), so the
same sum is at most \(b(b-1)\) by \(BB^{\mathsf T}=bI\).
Averaging over the remaining label bounds the mean square of each
nonconstant coefficient by \(b^2/(a-k+1)=O(b)\). Parseval on the
sign cube divides the sum over these coefficients by \(G\). Thus
the expected sum of squared count deviations is \(O(b)\), for both
histograms together. Markov's inequality gives the required choice,
and random choices repeated until this bound holds take a bounded
expected number of trials. Transposing gives the same conclusion for
\(L\) independently on this fixed boundary. No reordering or switching
of a previously prescribed line is required.

In particular the group sizes \(N_\tau,N'_\nu\) are
\((1+o(1))b/G\). The surpluses
\(M_\tau=N_\tau-m_\tau\) and \(M'_\nu=N'_\nu-m'_\nu\) are both
\((1+o(1))d/G\) uniformly, since \(d/G\gg\sqrt b\).

## Prescribing integer sums on each marked type

Set \(F=\operatorname{diag}(v)Z\operatorname{diag}(y)\). Its first
row and column are both pinned to \(-s_0\). Let \(V\) have columns
\((1,\tau)^{\mathsf T}\) indexed by all \(G\) column types, and \(U\)
have columns \((1,\nu)^{\mathsf T}\) indexed by the row types.
Their coordinates are ordered by the respective marked labels.
For each nonpivot lower row \(i\), make a provisional signed sum on
its columns of type \(\tau\):
\[
 R_{i,\tau}=v_i\sum_{q:\sigma_q=\tau} C_{qi}z_q+h_\tau.               \tag{2}
\]
Here \(h\) is the same integer vector for every such row. Choose it
to satisfy
\[
       Vh=s_0(1,\tau_1)^{\mathsf T},\qquad h_\tau\equiv M_\tau\pmod2,
       \qquad \|h\|_\infty=O(KG).                                       \tag{3}
\]
To check existence, the integer column span of \(V\) consists of the
vectors whose coordinates all have the same parity. The all-plus type
and its \(k\) single-flip types give an integer basis for that lattice.
For a vector \(g=(g_0,g_1,\ldots,g_k)^{\mathsf T}\) in the lattice,
the single-flip basis coefficients are \((g_0-g_i)/2\) and the
all-plus coefficient is \(g_0\) minus their sum. In particular this
choice of right inverse has coefficients \(O(K\|g\|_\infty)\).
By \(By=Az\) and the sign in the definition of \(\sigma\),
\[
  VM-s_0(1,\tau_1)^{\mathsf T}
      =\big(d-1-s_0,\ 2(Az)_S-(1+s_0)\tau_1\big)^{\mathsf T}.
\]
Half this vector is in the parity lattice. If \(s_0=1\), its
coordinates are all odd, since \(4\mid d\) and \(Az\) is even.
If \(s_0=-1\), they are all even. Replacing \(M\) by its vector of
residues \(m_0\in\{0,1\}^G\) preserves the lattice condition.
Apply the basis formula to
\((s_0(1,\tau_1)^{\mathsf T}-Vm_0)/2\), whose entries have size
\(O(G)\), and add twice these coefficients to \(m_0\). This proves (3).

The parity of \(R_{i,\tau}\) now agrees with its width \(N_\tau\),
and \(N_\tau-|R_{i,\tau}|\ge M_\tau-O(KG)\).
The vector of its type moments, with the pinned entry restored, is
\[
 V R_{i,*}^{\mathsf T}-s_0(1,\tau_1)^{\mathsf T}
     =\big(v_i C_{*,i}^{\mathsf T}z,\,
                  -v_i A_{S,*}C_{*,i}\big)^{\mathsf T}.                 \tag{4}
\]
These are exactly the corner moments making row \(i\) perpendicular
to the pivot row and to all native rows in \(S\).
By the identical calculation with transposed data, the provisional
signed column sums are
\[
       C^{(0)}_{\nu,j}
             =y_j\sum_{p:\omega_p=\nu} B_{pj}w_p+h'_\nu ,
\]
with \(Uh'=s_0(1,\nu_1)^{\mathsf T}\),
\(h'_\nu\equiv M'_\nu\bmod 2\), and \(\|h'\|_\infty=O(KG)\).
They have the required column moments, parity and endpoint room.

## Reconciling the row and column totals

Let \(D\) be half the difference of the provisional block totals,
indexed by a row type and a column type:
\[
        2D_{\nu,\tau}=\sum_{i:\nu_i=\nu}R_{i,\tau}
                     -\sum_{j:\tau_j=\tau}C^{(0)}_{\nu,j} .
\]
The sums omit pivot indices. Both totals have the parity of the
rectangle's number of cells, so \(D\) is integer. Moreover
\[
                           U D V^{\mathsf T}=0.                           \tag{5}
\]
To verify this compatibility, use the real orthogonal completion of
the prescribed boundary. After scaling the desired square by
\(1/\sqrt n\), each native or pivot column coordinate vector maps
to its normalized prescribed column, and each normalized prescribed
row, transposed, maps to its row coordinate vector. The two lists
have equal Grams by orthogonality on each axis and agreement at the
shared cells. The resulting isometry on the spans extends to a full
orthogonal map. Undo the scaling and apply the corner gauge to this
completion. Its actual block totals have the same right
\(V^{\mathsf T}\)-moments as the row totals by (4), and the same
left \(U\)-moments as the column totals. This gives (5).
[Real completion at the fixed boundary](two_axis_score_extension.md#the-remaining-real-and-rational-completions)

The block discrepancy satisfies
\[
            \max_{\nu,\tau}|D_{\nu,\tau}|=O(b^{3/2}/G+Kb).
\]
Indeed the first term in (2), summed on one row type, pairs \(C\)
against signed indicator vectors of squared norms \(m_\tau,N'_\nu\).
Its magnitude is at most \(\sqrt{b m_\tau N'_\nu}=O(b^{3/2}/G)\).
The constant costs \(O((b/G)KG)=O(Kb)\). The same bounds hold on
the other axis.

We split \(D=P+Q_0\) into integer matrices with \(PV^{\mathsf T}=0\)
and \(UQ_0=0\). For \(W=U,V\) define an integer projection \(J_W\)
on the \(G\) type coordinates by mapping \(x\) to the basis
representation of \(Wx\) on the all-plus and single-flip types and
zero elsewhere. The formulas used in (3) give
\[
 WJ_W=W,\qquad J_W^2=J_W,\qquad \ker J_W=\ker W,\qquad
 \|J_W\|_{\infty\to\infty}=O(KG).
\]
The basis formulas are integral on all integer \(x\), since \(Wx\)
belongs to the parity lattice.

First use the real orthogonal projection \(J=U^{\mathsf T}U/G\),
where \(UU^{\mathsf T}=G I_K\). Its maximum absolute row sum is at
most \(\sqrt K\) by Cauchy–Schwarz, since each row has squared norm
\(K/G\). Put \(P_0=JD\); it has \(UP_0=UD\) and \(P_0V^{\mathsf T}=0\)
by (5). Round each entry of \(P_0\) to the nearest integer to obtain
\(P_*\). Now set
\[
 P_1=(I-J_U)P_*+J_U D,\qquad
 P=P_1(I-J_V)^{\mathsf T},\qquad Q_0=D-P .
\]
These are integer matrices. We have \(UP_1=UD\), and
\(UDJ_V^{\mathsf T}=0\) because \(UDV^{\mathsf T}=0\) and \(J_V\)
factors through \(V\). Thus \(UP=UD\), and \(PV^{\mathsf T}=0\)
follows from \(V(I-J_V)=0\). The same transformations applied to
\(P_0\) leave it fixed, so
\[
              P-P_0=(I-J_U)(P_*-P_0)(I-J_V)^{\mathsf T}.
\]
Every entry of this error is \(O(K^2G^2)\). Consequently every entry
of \(P\) or \(Q_0\) has magnitude
\[
                  O\big(\sqrt K(b^{3/2}/G+Kb)+K^2G^2\big).             \tag{6}
\]

Distribute the row \(P_{\nu,*}\) among the \(m=N'_\nu\) physical
rows of its type. View the total as a column \(p\in\ker V\). In
each type coordinate distribute the integer total \(p_\tau\) among
\(m\) integers, each a floor or a ceiling of \(p_\tau/m\). Write
\(x_i\) for the resulting vectors and put \(p_i=(I-J_V)x_i\). These
integer vectors lie in \(\ker V\), sum to \(p\), and differ in each
coordinate from \(p/m\) by \(O(KG)\) because \(J_Vp=0\). The same
procedure distributes columns of \(Q_0\) to integer \(q_j\in\ker U\)
on physical columns. Dividing (6) by \(m\asymp b/G\) gives
\[
                       \|p_i\|_\infty,\ \|q_j\|_\infty=O(T).
\]
Replace \(R_{i,*}\) by \(R_{i,*}-2p_i^{\mathsf T}\) and
\(C^{(0)}_{*,j}\) by \(C^{(0)}_{*,j}+2q_j\). All block totals now
agree by \(P+Q_0=D\). The factor two preserves the parities and the
kernel conditions preserve each physical line's marked moments.
Since \(KG+T=o(d/G)\), all these signed margins have room
at least \(c_1d/G\) from both ends of their possible ranges.

## Filling every rectangle with signs

In a rectangle of height \(p\) and width \(q\), convert a corrected
signed row sum \(r_i\) to the plus degree \((q+r_i)/2\), and similarly
convert the column sums using \(p\). These are integer degrees with
equal totals and room at least \(h=c_2d/G\) from the endpoints of their
respective ranges. Both \(p,q\asymp b/G\).

The sum of absolute deviations of these degrees from \(q/2,p/2\) is
\(O((b/G)T)\) in each rectangle. For the first term in (2), the
vector over all lower positions has Euclidean norm at most
\(\sqrt{b m_\tau}\), since \(CC^{\mathsf T}=bI\). Restrict to one
row type and use Cauchy–Schwarz to bound its absolute sum by
\(O(b^{3/2}/G)\). The constant and corrections contribute
\(O((b/G)(KG+T))\). Transposition gives the column bound.

For any subset of \(s\) rows, Gale–Ryser requires the sum of its
degrees to be at most the sum of \(\min(s,e_j)\) over the column
degrees \(e_j\). For \(s\le h\) this upper sum is \(qs\). For
\(s\ge p-h\) it is the total column degree. Both inequalities hold.
For \(h<s<p-h\) the constant degrees \(q/2,p/2\) give slack
\((q/2)\min(s,p-s)\ge qh/2\). Changing to the prescribed degrees
costs at most their total absolute deviation, which is
\(O((b/G)T)=o(qh)\). This proves every inequality, so an integral
bipartite flow fills the rectangle. Fill all rectangles and undo the
gauge. Equation (4) and its transpose hold on every physical line,
proving all the marked orthogonalities in the same sign square.
[Ryser, Theorem 2.1](https://doi.org/10.4153/CJM-1957-044-3)

For the normalized binary core write \(n=4m\). Move the two pivots
to first position and sign the rows and columns to make both pivots
all \(+1\). Delete both pivots and encode \(+1\) by one. Every
remaining row and column has \(2m-1\) ones because it was perpendicular
to the corresponding pivot. Each of the \(k\) marked remaining rows
meets every other remaining row in exactly \(m-1\) ones, and the
\(k\) marked columns have the same property with every other remaining
column. Indeed their sign inner product after deletion is \(-1\),
which gives the stated intersection size from the equal weights.

## A continuous martingale from the interior to signs

The same cuts give a strictly interior starting table with the corrected
binary margins in every rectangle. Let \(h_*\) be the least distance of
any prescribed degree from either endpoint of its range, and \(p_*\) the
largest rectangle dimension. Set
\[
 D=2+\left\lceil\max\{b/d,\,4p_*/h_*\}\right\rceil,\qquad \delta=1/D .
\]
Here \(h_*\gg d/G\), \(p_*=O(b/G)\), and \(\delta\asymp d/b\). To
require every cell to lie in \([\delta,1-\delta]\), subtract \(\delta\)
from each entry and divide by \(1-2\delta\). The resulting row degrees
are \((r_i-\delta q)/(1-2\delta)\), where \(r_i\) denotes a binary
degree. The corresponding column formula uses \(p\). Their endpoint distances are at
least \(3h_*/4\). Their deviations from half the width or height are
the original deviations divided by \(1-2\delta\). The preceding cut
proof therefore applies with \(h_*/2\) in place of \(h\), including
for these fractional margins. Multiply the rescaled flow problem by
\(D-2\): its edge capacities are \(D-2\), and its row and column totals
are the integers \(Dr_i-q\) and \(De_j-p\). An integral maximum flow
\(f\) gives the original starting entries \((1+f_{ij})/D\).

Work in the binary coordinates of \(F\). In a rectangle with
fractional cells, their bipartite graph contains a simple cycle:
the unfrozen entries at each incident vertex sum to an integer, so
there cannot be just one. Add a scalar Brownian motion, with
alternating signs around that cycle, until a cell first reaches zero
or one. All marked orthogonalities hold throughout, since every
rectangle margin is constant and the marked lines themselves are
fixed signs. At the exit at least one new cell is integral and all
integral cells stay frozen. Repeat in the first unfinished rectangle.
This continuous bounded martingale reaches signs in at most
\(M=(b-1)^2\) stages almost surely. Each Brownian exit interval has
length at most one, hence mean exit time at most \(1/4\).
After dephasing about the pivots, the interior sign table is
\(-s_0 F\), so these are also alternating cycles in the normalized
core. [Pair crossings under cycle diffusion](cycle_diffusion_pair_crossings.md)

There is a single choice rule giving every feasible binary fill of
these corrected margins probability at least \((2D)^{-M}\). Before
starting, draw one independent fair bit per free cell. Direct its
edge from row to column for one and in reverse for zero. Whenever
possible, use a directed cycle of fractional cells, with the positive
direction increasing its row-to-column entries. If there is no directed
cycle, use any fractional cycle. Fix tie orders and use fresh Brownian increments.
For a given feasible fill \(Y\), the bits agree with \(Y\) with
probability \(2^{-M}\). As long as frozen entries agree, \(Y-W\),
where \(W\) is the current binary-coordinate table, gives a balanced
directed flow on the fractional edges, with weights \(|Y_{ij}-W_{ij}|\).
Every unfinished rectangle then has a directed cycle. Exiting toward
\(Y\) freezes only entries agreeing with \(Y\). At stage boundaries
the entries stay on the \(1/D\) grid, so the opposite barrier is at
distance at least \(1/D\). The Brownian exit probability toward
\(Y\) is that distance divided by the interval length, hence at
least \(1/D\). Multiplying over at most \(M\) stages proves the
bound. Whether any of the fillings with these marks and margins is
Hadamard remains open.

## Starting the diffusion close to the constant table

One can give the same diffusion a strictly interior starting table
\(W\) with the corrected margins and
\[
          \sum_{\text{free cells }(i,j)} |W_{ij}-1/2|
                     =O(bGT)=o(bd).                                      \tag{7}
\]
Thus all but \(O(bGT)\) free cells start in \([1/4,3/4]\). Since there
are \((b-1)^2\) free cells, a fraction \(1-o(1)\) even starts within
\(o(1)\) of \(1/2\).

In each \(p\)-by-\(q\) rectangle, put
\(\Delta=\sum_i|r_i-q/2|+\sum_j|e_j-p/2|=O((b/G)T)=o(pq)\).
Keep the preceding interior flow table \(Y\) in every row with
\(|r_i-q/2|>q/32\) and every column with \(|e_j-p/2|>p/32\).
Together these rows and columns contain at most \(32\Delta\) cells:
each selected row accounts for \(q\) cells and each selected column
for \(p\). This leaves a \(p'\)-by-\(q'\) rectangle, with
\(p'=p-o(p)\) and \(q'=q-o(q)\), uniformly in the rectangles.
Let \(E_i,F_j\) be its residual row and column margins minus \(q'/2\)
and \(p'/2\), respectively. Their sums have the same value \(S\).
On a remaining row,
\(|E_i|\le q/32+(q-q')/2\), since each fixed entry deviates from
\(1/2\) by at most \(1/2\). The analogous column bound gives
\(|E_i|/q',|F_j|/p'\le1/16\) for large \(b\). Also
\(\sum_i|E_i|+\sum_j|F_j|=O(\Delta)\), by summing the contributions
of the copied cells.

On that remaining rectangle set
\[
             W_{ij}=\tfrac12+E_i/q'+F_j/p'-S/(p'q').
\]
Summing over either index verifies the residual margin. Since
\(|S|/(p'q')\le1/16\), these entries lie in \([5/16,11/16]\).
Their total deviation from \(1/2\) is at most
\(\sum_i|E_i|+\sum_j|F_j|+|S|=O(\Delta)\). The copied entries
also contribute \(O(\Delta)\) and retain the endpoint distance
\(\delta\). Summing over \(G^2\) rectangles proves (7). The entries
in this rectangle have denominators dividing \(2Dp'q'\), including
the copied entries from the \(1/D\) grid. A cycle stays in its own
rectangle, so the preceding support proof gives each feasible
endpoint probability at least \((4D p_*^2)^{-M}\) from this start.
The central cells also permit a lower bound on unmarked pair failures
under local cycle noise. [Local-cycle estimate at a near-half join](cycle_diffusion_pair_crossings.md#what-local-cycle-noise-does-at-a-near-half-join)
