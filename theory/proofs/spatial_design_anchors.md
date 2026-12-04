# A positive fraction of fully orthogonal lines with a vanishing pair failure probability

There are absolute constants \(c,C>0\) such that every sufficiently large
\(n\) divisible by \(64\) admits a real sign square of order \(n\) with all
three of the following properties.

- At least \(cn\) rows are orthogonal to every other row.
- At least \(cn\) columns are orthogonal to every other column.
- On each axis the probability that a uniformly chosen pair of distinct
  lines fails orthogonality is at most \(Cn^{-1/4}\).

A designated row and column can be made positive by sign changes, giving
the normalized fixed-margin square. The construction gives no estimate
as small as \(1/(n-1)\).

## Local sign matrices of controlled proportions

We first record a consequence of the [two-library construction](linear_design_anchors.md).
Let \(a\) be a sufficiently large power of two, \(h\le a\) a Paley
skew Hadamard order \(3^b+1\) for an odd positive \(b\), and \(k=ah\).
There are absolute constants \(B,M_0\) for the following assertion.
Let \(B\le q/k\le 20B\), with \(4\mid q\), and let \(M>M_0\) be odd.
There is a sign square of order \(k+Mq\) whose first \(k\) rows and
columns are fully orthogonal. Their crossing is \(E_a\otimes H_h\);
\(E_a\) depends only on \(a\), and \(H_h\) only on \(h\).
On each side of the crossing the \(k\times Mq\) matrix of designated
entries is a library \(W_\sigma\), with each of its \(q\) columns repeated
\(M\) times. Each \(W_\sigma\) has an odd integer null vector \(\xi_\sigma\)
with all entries of absolute value less than \(M/2\). Here and below
\(W_R\) records designated *columns* transposed.

To verify the uniformity in \(h\), fix Robinson's full binary orthogonal
design of dyadic order \(a\). Giving every variable the value \(+1\)
gives a single Hadamard \(E_*\). For each \(0\le\beta\le a\), a subset of
the variable weights sums to \(\beta\), and its coefficient \(D\) and the
complement \(K\) satisfy \(D+K=E_*\). The identity
\(D^{\mathsf T}E_*D^{\mathsf T}=\beta(D-K)^{\mathsf T}\) follows from
the design identities. This is the same \(E_*\) for every subset.
[Robinson, Lemma 3.2](https://doi.org/10.1017/S0004972700023327)

Choose the Paley skew matrix \(S\) of order \(h\), with diagonal \(+1\).
In its border convention the top right is all \(+1\), bottom left all
\(-1\), and the finite block is \(I+Q\) with \(Q_{xy}=\chi(y-x)\)
for the quadratic character of \(\mathbb F_{3^b}\). The signed involution
\(R\), which negates the border coordinate and permutes \(x\) to \(-x\)
on the finite coordinates, has \(RSR=S^{\mathsf T}\). Hence \(H_*=SR\)
is symmetric Hadamard, and \(SH_*=H_*S^{\mathsf T}\),
\(S^{\mathsf T}H_*=H_*S\). Dephase \(E_*,H_*\) separately to give
\(E_a,H_h\), using the corresponding column and row gauges in every local
library exactly as in the two-library proof.
[Paley, On orthogonal matrices](https://doi.org/10.1002/sapm1933121311)

As in that proof, write \(q=q_0+8w+4\varepsilon\) with \(q_0\) a multiple
of \(8k,\ 0\le w<k,\ \varepsilon\in\{0,1\}\). Write \(w=h\beta_1+\beta_2\)
with \(\beta_1<a,\ \beta_2<h\le a\). Only two positive weights are needed,
and both are available relative to the same crossing \(E_*\otimes H_*\).

- For \(h\beta_1>0\), tensor the two Hadamards \(D+K,K-D\) for
  \(\beta_1\) by \(H_*\), giving difference half \(D\otimes H_*\).
- For \(\beta_2>0\) use the two panels
  \[
  D\otimes S+K\otimes H_*,\qquad -D\otimes S^{\mathsf T}+K\otimes H_* .
  \]
  They are sign matrices since the supports of \(D,K\) partition the
  square. Each has Gram \(ahI\): the pure terms use the two Hadamard
  factors of order \(h\), and the mixed terms cancel by
  \(DK^{\mathsf T}=-KD^{\mathsf T}\) and the displayed identities
  for \(S,H_*\). Their difference half is \(D\otimes I_h\).

On the other axis take the transposed panels. The difference half \(D'\)
and its transpose satisfy the coupling condition
\((D')^{\mathsf T}(E_*\otimes H_*)(D')^{\mathsf T}/b'\) sign for the
respective positive weight \(b'=h\beta_1\) or \(b'=\beta_2\).
This follows by tensoring the displayed Robinson identity with either
\(H_*^{\mathsf T}H_*H_*^{\mathsf T}=hH_*^{\mathsf T}\) or \(H_*\).
The dedicated unit pair exists by skew doubling from \(h\); the separate
weight-\(k/4\) impulse uses an order-\(k/4\) Hadamard. Thus at most nine
panels are needed including the crossing. One can take \(B=100\).
The remaining width \(q-Jk>4k\) is divisible by four and has the
three-panel partial Hadamard filler in the two-library proof.
Its simultaneous integer block-sum and parity calculation applies
verbatim with at most two weights, \(q_0/k\le20B\). The entry bounds
and \(\|\xi_{\sigma,1}\|_\infty\le1+2\max(q_0/k,2)\) are absolute.
Choosing the fixed \(M_0\) above twice these bounds proves the assertion.

We will need two orthogonal sign words on the \(Mq\) ordinary positions
in the kernel of either repeated library. First choose a word \(\tau\)
with sums \(\xi_{\sigma,r}\) in its \(M\)-element groups, possible by
parity and the bound above. A second word with the same group sums can
exchange \(s_r\) plus-minus pairs in group \(r\) for any integer
\(0\le s_r\le (M-|\xi_{\sigma,r}|)/2\). Its dot with the first is
\(Mq-4\sum_r s_r\). The total capacity is at least \(Mq/4\), and
\(Mq/4\) is an integer. Choose the exchanges to attain this sum.
Both words are in the kernel, by their identical group sums.

## Three spatial factors at each prescribed order

Fix a power of three \(M_1=M_3>M_0\) and a power of five \(M_2>M_0\).
Write \(M_\Sigma=M_1+M_2+M_3\), and fix \(K_0=1+3B M_\Sigma\).
Choose \(\delta>0\) with \(2K_0\delta^4<1\). For large \(64\mid n\)
take the largest positive odd \(\ell\) such that \(3^{\ell+4}+1\le
\delta n^{1/4}\). Put
\[
 h_i=3^{\ell+2(i-1)}+1=4u_i,\quad 1\le i\le3,\qquad
 H=h_1h_2h_3=64U,\quad U=u_1u_2u_3,\quad N=n/64 .
\]
Each \(h_i\asymp n^{1/4}\), with absolute constants. The odd exponents are
pairwise coprime, as their differences are two or four. Thus any two
of the \(h_i\) have greatest common divisor four. Indeed the order of
three modulo their common divisor divides the greatest common divisor
of twice the two exponents, hence divides two. Raising three to either
odd exponent is therefore congruent to three modulo that divisor.
Since \(3^b+1\equiv4\bmod8\) for odd \(b\), the \(u_i\) are odd
and pairwise coprime. They are also coprime to 15, since \(3^b\)
never equals \(-1\bmod5\) for odd \(b\).

Take the largest dyadic \(a\) with \(K_0aU\le N\). Then
\(a>N/(2K_0U)\ge n^{1/4}/(2K_0\delta^3)\ge\max h_i\).
For each \(i\), choose \(0\le b_{i,0}<u_i\) solving
\[
 M_i b_{i,0}U/u_i\equiv N\pmod {u_i}.
\]
The integer \(R_0=(N-aU-\sum_i M_i b_{i,0}U/u_i)/U\) exists by the
Chinese remainder theorem. Choose integers \(t_i=R_0/M_\Sigma+O(1)\)
satisfying \(\sum_i M_i t_i=R_0\). Indeed taking all three integers first
equal to \(\lfloor R_0/M_\Sigma\rfloor\) leaves a bounded residual, and
\(\gcd(M_1,M_2)=1\) corrects that residual with bounded adjustments.
Set \(b_i=b_{i,0}+u_i t_i,\ q_i=4b_i,\ k_i=ah_i\).
Since \(K_0\le N/(aU)<2K_0\), these sizes satisfy
\(B\le q_i/k_i\le20B\) for all large \(n\). In particular they are
positive. They give the exact count
\[
 n=aH+\sum_{i=1}^3 M_i q_i\,H/h_i . \tag{3}
\]
The designated part \(aH\) lies between \(n/(2K_0)\) and \(n/K_0\).

## Entries and orthogonality

Use one designated type \(0\) and three ordinary types \(1,2,3\) on both
axes. A designated label has an index from \(1\) to \(a\) and all three
spatial coordinates \(x_i\in[h_i]\). An ordinary label of type \(i\)
has a local ordinary index in \([M_iq_i]\) and coordinates \(x_j\) for
\(j\ne i\). Equation (3) counts the labels. For each \(i\) construct the
local square above at \((k_i,q_i,M_i)\). Denote its designated crossing by
\(E_a\otimes H_{h_i}\), its two physical off-diagonal rectangles by
\(L_{0i}, L_{i0}\), and its ordinary square by \(L_{ii}\). In this
orientation \(L_{i0}\) is the transpose of the repeated \(W_{R,i}\).
The local designated labels are \((\alpha,x_i)\).

- In the designated crossing use \(E_a\otimes H_{h_1}\otimes H_{h_2}
  \otimes H_{h_3}\).
- In blocks \(0,i\), \(i,0\), and \(i,i\), use the corresponding
  \(L_{0i}, L_{i0}, L_{ii}\) with the additional factors \(H_{h_t}\)
  for \(t\ne i\). Thus the submatrix on types \(0,i\) is the entire
  local square tensored with \(\bigotimes_{t\ne i}H_{h_t}\), up to
  consistent ordering of labels.
- In a block \(i,j\) with \(i,j\) ordinary and distinct, use
  \[
    \tau_{i,j}^R(r)\,\tau_{j,i}^C(c)
       \prod_{t\notin\{i,j\}} H_{h_t}(x_t,y_t)
  \]
  for local ordinary indices \(r,c\). For each bank \(i\) the words
  \(\tau_{i,j}^R\) for the two other ordinary types are the orthogonal
  pair in the kernel of the repeated \(W_{R,i}\). Independently,
  \(\tau_{i,j}^C\) are the pair in the kernel of the repeated \(W_{C,i}\).
  This block is independent of \(x_j,y_i\), which occur on only one side.

All entries are signs. For two distinct designated rows the crossing
gives zero dot product. Each bank does as well, since its contribution
is the tensor product of the local designated-wing row Gram \(M_iq_i I_{k_i}\)
with the Grams of the two remaining spatial factors. For a designated
row and a row of type \(i\), the contributions from column types \(0,i\)
sum to zero by the exact local orthogonality and the tensor description.
For any other column bank \(j\), summing over its local index applies
\(W_{C,j}\) repeated \(M_j\) times to \(\tau_{j,i}^C\), giving zero.
The transposed argument with the \(R\)-words proves full orthogonality
of the designated columns.

## Counting failures on each axis

Draw two independent uniform row labels. Conditional on their types, the
spatial coordinates they possess are uniform and independent. If their
types are the same ordinary type \(i\), and their two retained coordinates
differ in both positions, they are orthogonal. Indeed, within every
column type at least one of those two spatial factors is still retained.
The sum over its column coordinate is a dot product of distinct rows of
that Hadamard factor. All other terms of the two entries are independent
of that coordinate. A failure is therefore confined to at least one
coordinate agreement.

For distinct ordinary types \(i,j\), let \(t\) be the third ordinary type.
Through column types \(0,i,j\), factor \(h_t\) is common to both words
and to the column type, forcing zero if the two \(t\)-coordinates differ.
Through the remaining column bank \(t\), summing over its local index
gives \(\langle\tau_{t,i}^C,\tau_{t,j}^C\rangle=0\) unconditionally.
Thus a failure between these two types requires agreement on the one
coordinate \(t\). The transposed calculation uses the \(R\)-words.
A pair of distinct labels involving a designated line never fails.
After conditioning on distinct labels this gives on either axis
\[
 p\le \frac{n}{n-1}\,\frac{2}{\min_i h_i}=O(n^{-1/4}).
\]
All estimates hold on the same deterministic sign square. The fixed
divisor \(64\) in (3) comes from using three factors divisible by four
and ordinary local widths divisible by four.

## A pair exponent arbitrarily close to one on a fixed progression

For every fixed integer \(s\ge3\) there are positive constants \(c_s,C_s\)
such that every sufficiently large multiple of \(4^s\) admits one sign
square with at least \(c_s n\) fully orthogonal lines on each axis and
\[
 p_r,\ p_c\le C_s n^{-(s-2)/(s+1)}. \tag{4}
\]
Thus for each fixed \(\epsilon>0\), a fixed arithmetic progression admits
a simultaneous bound \(O_\epsilon(n^{-1+\epsilon})\) and a fixed positive
proportion of fully orthogonal rows and columns.

For this proof a local library may supply up to \(k_i\) mutually
orthogonal sign words in its kernel without changing \(M_0\).
Duplicate the stack of at most nine square panels before filling the
remaining width, using the original selectors only on the first stack.
For auxiliary row \(b\) use row \(b\) of each original panel and its
negative on the copy. This makes all auxiliary rows perpendicular to
every library row across the two stacks, and different auxiliary rows
are mutually perpendicular there. The filler width exceeds
\((B-18)k_i\). In each of the three almost equal Hadamard panels
making up this width, take \(k_i\) library rows and another \(k_i\)
distinct auxiliary rows. Dephase the library using column signs on both
sets of rows. The rectangular filler preserves the required
orthogonalities. Repeating each entry of an auxiliary word \(M_i\)
times gives a physical sign word in the kernel of the repeated library.
The original local block-sum formula applies to these enlarged libraries
since the total width and all signed selectors satisfy the same identities.
For fixed \(s\) we eventually have \(s-1\le k_i\), so this supplies every
word needed in bank \(i\).

Use \(s\) spatial factors. Choose a fixed even integer \(D\) divisible
by every prime at most \(s\), and exponents
\(\ell,\ell+D,\ldots,\ell+(s-1)D\) with \(\ell\equiv1\bmod D\).
These odd numbers are pairwise coprime because any common prime divides
the difference, hence divides \(D\), whereas every exponent is one
modulo \(D\). Again \(h_i=3^{\ell+(i-1)D}+1=4u_i\) have pairwise coprime
odd parts prime to 15. Take the largest such \(\ell\) with
\(\max h_i\le\delta_s n^{1/(s+1)}\). Then each \(h_i\asymp_s
n^{1/(s+1)}\). Use \(N=n/4^s,\ U=\prod_i u_i,\ H=4^sU\) and fixed large
powers of three or five for \(M_i\), including at least one of each.
The same congruences and bounded Bézout adjustment give
\(n=aH+\sum_i M_iq_i H/h_i\) with \(B\le q_i/(ah_i)\le20B\).
Indeed take \(K_0=1+3B\sum_iM_i\) as before. The largest dyadic \(a\)
with \(K_0 aH\le n\) has \(aH>n/(2K_0)\) and \(a\ge\max h_i\) if
\(2K_0\delta_s^{\,s+1}<1\).

Use the same blocks, now attaching in each ordinary bank a distinct
member of its \(s-1\) orthogonal null words to each other ordinary type.
The designated-line proof is unchanged. For different ordinary types
\(i,j\), each column bank other than \(0,i,j\) has zero local contraction
by its distinct words. The other three banks all require agreement of
the two row coordinates at every one of the \(s-2\) spatial indices
other than \(i,j\). For two rows of the same ordinary type, within
each possible summing bank they must agree on at least \(s-2\) spatial
coordinates. A union bound over the \(s+1\) banks bounds each conditional
failure probability by \((s+1)(\min h_i)^{-(s-2)}\), before conditioning
on a distinct pair. The transpose uses the independently chosen row
words. This proves (4). Since two fixed powers of three and five suffice for
all \(M_i\), independently of \(s\), the designated fraction
\(1/(2K_0)\) can be bounded below by \(c/s\) for a universal \(c>0\).
The threshold for \(n\) and the pair-bound constant still depend on \(s\).

This exponent is attained as a lower bound for the displayed cross blocks.
Fix distinct ordinary types \(i,j\) and draw two rows of type \(i\)
that differ in coordinate \(j\) and agree at every one of the \(s-2\)
coordinates outside \(i,j\). Every column type except \(j\) retains
the differing coordinate, giving zero. Across bank \(j\) the common
spatial Hadamard signs square to one and the local column word is the
same on both rows. Their dot on that bank is therefore
\[
 \tau_{i,j}^R(r)\tau_{i,j}^R(r')\,M_j q_j H/h_j\ne0 .
\]
Type \(i\) has probability bounded below by a positive constant depending
on \(s\), since \(M_i q_i H/h_i\ge M_i B aH\). The stated one-coordinate
difference and all other agreements have conditional probability
\((1-1/h_j)\prod_{t\notin\{i,j\}}h_t^{-1}\). Thus on each axis
\(p=\Theta_s(n^{-(s-2)/(s+1)})\), including \(s=3\). Achieving a smaller
rate with this geometry requires changing the blocks between ordinary
types or the way their contributions cancel.

## What changes when the tags distinguish a missing coordinate

The enlarged libraries above supply at least \((s-1)h_i\) orthogonal
physical null words on either axis of bank \(i\), since \(a\ge s-1\)
eventually and \(k_i=ah_i\). In block \(i,j\) replace the two tag factors
by \(\tau^R_{i,j,y_i}(r)\tau^C_{j,i,x_j}(c)\), choosing distinct
orthogonal words for distinct pairs of indices after the bank label.
The designated-line cancellations persist because each word is still
in the indicated kernel. In comparing two rows of type \(i\) through
bank \(j\), its column tags now force the two \(j\)-coordinates to
agree. Every other retained coordinate is tested by its Hadamard factor.
Thus a same-bank failure requires agreement on *all* \(s-1\) retained
coordinates, giving conditional probability \(O_s(n^{-(s-1)/(s+1)})\).
For distinct types, the banks other than \(0,i,j\) still cancel by
orthogonal tags. The upper bound (4) on the total persists. The previous
same-bank lower bound uses tags independent of the missing coordinate
and does not hold for this change.

There is a different obstruction to further mixed-pair repairs. Keep the
designated crossing \(E\) of order \(k=aH\), the two wings \(B_i,C_i\)
of sizes \(k\times m_i,m_i\times k\), and the diagonal ordinary blocks
\(A_i\), where \(m_i=M_iq_i H/h_i\). Allow arbitrary off-diagonal
blocks \(S_{ij}\) between ordinary types, provided they preserve the
separate anchor equations \(C_i^{\mathsf T}S_{ij}=0,\ S_{ij}B_j^{\mathsf T}=0\).
Both constructions of tags have these properties. The local square
identities give \(C_i^{\mathsf T}C_i=m_i I_k\) and
\(A_i^{\mathsf T} C_i=-B_i^{\mathsf T}E\).
Write \(Q_{ij}\) for the row Gram between ordinary banks \(i,j\). Then
\[
 Q_{ij}C_j=m_j C_i,\qquad Q_{ij}^{\mathsf T}C_i=m_i C_j . \tag{5}
\]
Indeed expand \(Q_{ij}\) as \(C_iC_j^{\mathsf T}+A_i S_{ji}^{\mathsf T}
+S_{ij}A_j^{\mathsf T}+\sum_{\ell\ne i,j}S_{i\ell}S_{j\ell}^{\mathsf T}\).
On multiplication by \(C_j\) only the first term survives. The second
identity follows by interchanging the banks. Thus \(\sqrt{m_i m_j}\)
is a singular value on \(k\) matched orthonormal directions. In particular
\(\|Q_{ij}\|_F^2\ge k m_i m_j\), and every row of \(Q_{ij}\) has squared
norm at least \(m_j k\) by (5) and \(\|C_j\|_{\rm op}=\sqrt{m_j}\).

The designated signatures force many *distinct* failed pairs as well.
Use the fresh unit-weight pair \(P_{R,*}\) in bank \(i\), where
\(W_{R,i}P_{R,*}=2I_{k_i}\). Each of its \(k_i\) column pairs gives two
ordinary rows with a signed difference of designated signatures equal
to \(2e_{\beta,z}\) in the local coordinates. Pair the same physical
replicate and the same exterior coordinates \(x_t\) in these two
classes. Their signed difference as rows of \(C_i\) is
\[
 2e_{\beta,z}\otimes\bigotimes_{t\ne i} H_{h_t}[x_t,:] .
\]
By (5), \(m_j\) times this vector is a combination of the rows of \(C_j\)
at the failed partners of these two rows. Every row of \(C_j\) contains
a single row of \(H_{h_i}\) as its factor on coordinate \(i\), indexed
by its own retained \(i\)-coordinate. The point mass at \(z\) in the
displayed vector has a nonzero coefficient on *every* such row, since
Hadamard entries are signs. Projection onto each of these \(h_i\)
mutually orthogonal coordinate directions therefore requires at least
one failed partner of that label. The \(M_i k_i H/h_i=M_i aH\) physical
row pairs used here have disjoint endpoints. Their failing edges to
bank \(j\) give at least \(M_i aH h_i\) different unordered pairs.
The column argument uses the corresponding fresh pair on the other axis.
Since \(aH\ge c_s n\), every such separate-anchor repair satisfies
\[
 p_r,\ p_c=\Omega_s(h_i/n)=\Omega_s(n^{-1+1/(s+1)}).
\]
This bound applies even when the interbank blocks are redesigned several
at once. It uses the fixed unit-pair signatures and the individual null
equations, neither of which follows from the number of fully orthogonal
lines alone.
