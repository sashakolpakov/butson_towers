# Cleaning a prescribed row by a shortest sequence of switches

Let \(G\) be a binary square of order \(v=4m-1\), with every row and
column sum \(r=2m-1\). Write \(\lambda=m-1\). Two distinct rows pass
the orthogonality test in the bordered sign matrix precisely when their
intersection has size \(\lambda\). Call a row *clean* if it passes
against every other row, and use the same convention for columns.

Fix a row \(a\). There is a sequence of legal two-by-two switches that
keeps row \(a\) fixed and makes it clean. The minimum number of switches
and the minimum number of entries that must change are, respectively,
\[
 L=\frac12\sum_{b\ne a}|d_b|,\qquad 4L,\qquad
 d_b=(GG^{\mathsf T})_{ab}-\lambda .
\]
One sequence attains both minima. If a different row and a column are
already clean, the same minima apply when both must stay fixed and
clean throughout. More generally one can protect sets of clean rows
and columns under the pattern condition below. All statements also
hold with rows and columns interchanged.

## Moving one unit of excess intersection

Write \(A=\{x:G_{ax}=1\}\). Summing the intersections with row \(a\)
over the other rows gives \(r(r-1)=(v-1)\lambda\). Hence the excesses
\(d_b\) sum to zero. Whenever one is nonzero, choose rows \(b,c\) with
\(d_b>0>d_c\). Inside \(A\), row \(b\) has \(d_b-d_c\) more ones
than row \(c\), so there are at least that many choices of \(x\in A\)
where their entries are \(1,0\). Their total row sums agree, so there
are at least as many choices of \(y\notin A\) where their entries are
\(0,1\). Exchange the two rows' entries at \(x,y\).

The switch preserves every margin and changes the two excesses to
\(d_b-1,d_c+1\). All other excesses at \(a\) stay fixed. Once a
neighbour passes the test against \(a\), it keeps passing. A given
failing pair incident to \(a\) can be given priority by choosing its
other endpoint at every step until that pair passes. The sum of the
positive excesses falls by one at every step. It starts at \(L\), so
every such sequence finishes after \(L\) steps.

For the lower bound, a switch that holds \(a\) fixed changes at most
two excesses, by opposite units. The sum of the positive excesses can
fall by at most one. For the entry count, a final row \(b\ne a\) must
change at least \(|d_b|\) entries in \(A\), and at least \(|d_b|\)
outside \(A\) to preserve its margin. Summing gives the lower bound
\(4L\). The constructed sequence makes just four changes per step.

## Preserving clean rows and columns

Let \(R\) be a set of clean rows excluding \(a\), and let \(C\) be a
set of clean columns. On the columns outside \(C\), group indices with
identical entries on \(R\). Assume each group indicator lies in the
real span of the constant vector and the rows of \(R\), all restricted
to columns outside \(C\). Impose the transposed condition on the
groups of rows outside \(R\) obtained by reading the columns in \(C\).
For a single protected row or column the two indicators are its binary
vector and its complement. Empty sets also satisfy the condition.

Define
\[
 D=GG^{\mathsf T}-mI-\lambda J,\qquad
 P=G^{\mathsf T}G-mI-\lambda J.
\]
They have diagonal zero and annihilate the constant vector. Also
\(DG=GP\), since \(GJ=JG=rJ\). Extend the excess vector by \(d_a=0\),
so \(d\) is the transpose of row \(a\) of \(D\). For every \(z\in C\),
the column of \(P\) at \(z\) vanishes. Hence \(d\) has dot product
zero with \(G_{\cdot z}\). It vanishes on \(R\) since those rows are
clean. By the span condition, the excesses sum to zero within
each group of rows outside \(R\). Pick opposite excesses in the same
group. The donor \(b\) and receiver \(c\) then agree on all of \(C\).

The row difference \(G_{b\cdot}-G_{c\cdot}\) vanishes on \(C\), has
sum zero, and has dot product zero with every row in \(R\), since
both rows meet every protected row in \(\lambda\) ones. It therefore
sums to zero within each group \(U\) of free columns. On at least
one \(A\cap U\) its sum is positive, since these sums add up to
\(d_b-d_c>0\). On \(U\setminus A\) its sum is then negative. Choose
\(x\in A\cap U\) and \(y\in U\setminus A\) with the required opposite
disagreements. Every protected row has equal entries at \(x,y\), so
its intersections with \(b,c\) are preserved. Every protected column
has equal entries at \(b,c\), so its intersections with \(x,y\) are
also preserved. All protected entries stay fixed. The pattern
conditions still hold at the next step, proving the assertion by
induction with the same optimal cost \(L\).

## A fifth clean row in the quaternion construction

At every sufficiently large odd \(m\) the quaternion construction
gives four clean real rows and four clean real columns, at the same
quaternion index. Its four-coefficient parity is odd on the diagonal
and even elsewhere. For a block with coefficient signs
\(\alpha,\beta,\gamma,\delta\), the product down any column of the
real block is \(\alpha\beta\gamma\delta\), and the product across any
row is \(-\alpha\beta\gamma\delta\), by the displayed left
multiplication matrix. Thus the product of the four clean rows is
constant outside the four clean columns. The transposed statement
holds as well. [Quaternion construction](quaternion_parity_pair_bound.md)
· [Real block convention](quaternion_mixed_pairs.md#counting-the-failed-pairs)

Normalize at one of the clean rows and one of the clean columns,
then remove them to form the regular binary core. A sign change on a
column occurs four times in the four-row product, and row sign
changes multiply that product by a constant. Hence, on the free
columns, the three remaining protected row signs satisfy
\(h_3=\varepsilon h_1h_2\) for a constant
\(\varepsilon\in\{-1,1\}\). The indicator for signs \(h_1=u,h_2=w\)
is \((1+uh_1)(1+wh_2)/4\). It belongs to the span of
\(1,h_1,h_2,h_3\), which also equals the span of the constant and the
three binary rows on those columns. The column patterns have the
same property. The transport therefore makes any chosen fifth row
clean while preserving the initial four clean rows and four clean
columns of the bordered sign square. Transposition gives the
corresponding option for a fifth column. Cleaning the additional row
may change the quaternion block structure.

## Failures elsewhere in the square

Let \(e_r,e_c\) count unordered failed pairs on the two axes and put
\(S=e_r+e_c\). The repair edits only the \(u\) rows that initially
failed against \(a\), and it uses at most \(\min(2L,v)\) distinct
columns. At the endpoint all \(u\) anchor failures have disappeared.
Every newly failed row pair touches an edited row, and every newly
failed column pair touches an edited column.

For a single step using rows \(b,c\) and columns \(x,y\), let
\(s=r-(GG^{\mathsf T})_{bc}\) and \(t=r-(G^{\mathsf T}G)_{xy}\).
Write \(k_b,k_c\) for the current row failure degrees and \(f_x,f_y\)
for the column failure degrees. The step satisfies
\[
 S_{\rm after}-S_{\rm before}
 \ \ge\ 4(s+t-2)-2(k_b+k_c+f_x+f_y).
\]
Indeed \(2(t-1)\) other rows distinguish \(x,y\), and for each of
these both intersections with \(b,c\) change by one in absolute
value. Each changed zero creates a failure. Each of the at most
\(k_b+k_c\) originally failed pairs among them can remove one failure
instead. Transposition gives the column contribution. Thus the anchor
excess can fall even at a step that must increase the total number of
failed pairs. The uniform-switch estimates describe this global count.
[Drift of the pair count](signed_birkhoff_walk.md#how-a-legal-switch-changes-the-number-of-failed-pairs)

The completion problem with prescribed partial frames allows one to fill
an entire free rectangle at once. The switch distance here starts from
an already filled square with exact margins.
[Partial-frame completion](partial_frame_margins.md)

## Keeping the sparse pair bound while cleaning a fifth row

For every sufficiently large odd \(m\), one can choose the orientations
in the quaternion construction so that **any prescribed native real row
outside the clean quartet** can be made clean, with the original four
clean rows and four clean columns fixed and clean throughout. For either
axis the fraction of failed pairs stays \(O(n^{-12/25})\) along the
whole sequence of legal switches, where \(n=4m\). The sequence may
depend on the target. Here *native* means one of the \(4M\) real rows
of the initial Williamson matrix. In the notation of the construction
the added quaternion width is \(s=m-M\asymp m^{13/25}\). Initially
each axis has \(O(ns)\) failed pairs.
[Quaternion seed and width bound](quaternion_parity_pair_bound.md)

### Choosing orientations and bounding the target defects

Keep the words assigned to the native pairs \(\{r,-r\}\) and multiply
the two opposite words of each pair by the same independent fair sign
\(\varepsilon_r\). Their cancellation at the distinguished index and
their multiplicities up to sign are preserved. For a native quaternion
row \(i\) and an added index \(t\), the native contribution to the
quaternion row Gram entry, apart from its term at index zero, is
\[
 \sum_{\{r,-r\}} \varepsilon_r u_{r,t}
        (A_{ir}-A_{i,-r})\bar w .
\]
Here \(u_r\) is the word before the random orientation and \(A,w\)
are the native quaternion matrix and the wing half-unit. Every
summand has norm at most two. Scalar Hoeffding bounds on the four
components and a union bound give \(O(\sqrt{m\log m})\) for every
such native sum with probability tending to one. The \(s\) added
terms cost at most \(s\) in norm. A native-native off-diagonal Gram
entry is a word inner product of magnitude at most \(s\), and only
\(O(M/s)\) groups per native row share its word up to sign. Thus
every native real target \(a\) has \(O(s+M/s)=O(s)\) failing
neighbours. Its binary excesses satisfy \(\max_{b\ne a}|d_b|=O(s)\)
because the real Gram entry is \(4d_b\) after normalization. These
two estimates concern the degree and the size of the defects
separately.

Work in the normalized real sign square \(X\) when taking sign sums
and in its regular binary core \(G\) for switches. Choose one of the
four column patterns of the clean rows, excluding the four protected
columns, and denote its index set by \(U\). Each free quaternion
group contributes one coordinate. Its real \(4\times4\) block has
orthogonal columns, and dephasing the first of the four row signs
leaves four distinct patterns with the prescribed product. Thus
\(|U|=m-1\). The four transposed pattern classes \(V\) of free rows
also have size \(m-1\). On the free columns the indicator of \(U\)
is a signed sum of the four clean rows with coefficients of magnitude
\(1/4\), as shown above. Each free row is orthogonal to those four
rows on the full square. Removing their four protected columns
therefore gives \(\left|\sum_{j\in U}X_{bj}\right|\le4\) for every
free row \(b\). The corresponding bound on \(V\) holds for every
free column. Both facts continue to hold while the quartet on each
axis is fixed and clean.

Write \(J_0\) for the native real columns. For a fixed native target
\(a\), orthogonality of the native \(4M\)-square gives exactly
\[
 \sum_{b\,{\rm native}}
   \left|\sum_{j\in U\cap J_0} X_{aj}X_{bj}\right|^2
        =4M\,|U\cap J_0|.
\]
Consequently only \(O(1)\) native rows have this inner product larger
than \(m/100\) in absolute value. For an added row \(b\), the same sum
is \(O(\sqrt{m\log m})\) with probability tending to one,
simultaneously for every native \(a\) and added \(b\). Indeed
\(U\cap J_0\) depends only on the native protected rows and contains
one coordinate per free native group. In an added row these coordinates
come from the blocks \(T_{rt}w\). The contributions of \(r,-r\)
combine into one independent signed scalar of absolute value at most
two. Column dephasing cancels in \(X_{aj}X_{bj}\), and row dephasing
only changes the overall sign. Hoeffding's inequality and a union
bound again apply. Fix orientations meeting both concentration
bounds. Adding \(U\setminus J_0\) costs at most \(s\) in each sum.

### Repairing the exceptional rows and filling two rectangles

For the chosen \(a\), first prioritize its failing pairs with the
\(O(1)\) exceptional native rows identified by the squared-sum bound.
Use the shortest-switch rule with both protected quartets. Each switch
decreases the absolute excess of the chosen neighbour, and no other
absolute excess increases. This phase uses \(O(s)\) switches by the
peak estimate. It changes \(O(s)\) entries in total and hence changes
every sign sum against the fixed target on \(U\) by at most \(O(s)\).
All exceptional rows now pass against \(a\).

Put \(U_+=\{j\in U:X_{aj}=1\}\) and \(U_-=U\setminus U_+\).
Both sizes are \(m/2+O(1)\). For each remaining failing row and
every nonexceptional free native row distinct from \(a\), the fraction
of binary ones on each of \(U_+,U_-\) belongs to \([0.48,0.52]\)
for sufficiently large \(m\). Indeed its signed sum on either set
equals half the sum or difference of
\(\sum_U X_{bj}\) and \(\sum_U X_{aj}X_{bj}\). The first has
absolute value at most four and the second at most \(m/100+O(s)\).

In each \(V\), take every row that still fails against \(a\). Add
\(\lceil Ks\rceil\) uniformly sampled native rows of \(V\) without
replacement, excluding \(a\), the exceptional rows and the failing
rows. Call the resulting set \(R_V\). Here \(K\) is a sufficiently
large absolute constant. For any free column its one-density in \(V\)
is \(1/2+O(1/m)\) by the sign-sum bound. Excluding the added rows
and the ineligible native rows removes \(O(s)\) of \(m-1\) entries,
so the density among eligible rows is \(1/2+O(s/m)\). A
hypergeometric tail bound and a union bound over all columns and
the four classes give densities in \([0.46,0.54]\) on every sampled
set with probability tending to one. Choose \(K\) large enough that
including the required failing rows leaves the densities on \(R_V\)
in \([0.4,0.6]\).

Independently sample \(W=\lceil K's\rceil\) columns \(J_+,J_-\) from
\(U_+,U_-\), respectively, without replacement, with \(K'\) a
sufficiently large absolute constant. Each eligible row density on
both sets before sampling was in \([0.48,0.52]\). The same
hypergeometric bound gives densities in \([0.45,0.55]\) on \(J_+,J_-\)
simultaneously for the selected rows with probability tending to one.
The failure probabilities here are \(O(n\exp(-c s))\) for constants
\(c>0\). Fix successful choices.

On each \(R_V\times J_+\) retain the column totals and subtract the
current excess \(d_b\) from the row total of each \(b\in R_V\).
On \(R_V\times J_-\) retain the column totals and add \(d_b\) to the
row total. All remaining failed rows in \(V\) are present, and
\(\sum_{b\in V}d_b=0\) by the protected-pattern identity. Each set
of prescribed margins therefore has equal totals. By increasing \(K'\)
we have \(\max|d_b|/W\le0.05\), so every prescribed degree is between
\(0.4\) and \(0.6\) times the length of its row or column.

These bounds give a direct integral filling. For a rectangle with
height \(H\), width \(W\), row degrees \(l_i\), column degrees \(k_j\)
and common total \(T\), the real entries
\[
             l_i/W+k_j/H-T/(HW)
\]
have the required margins and lie in \([0.2,0.8]\). They provide a
feasible flow from the rows to the columns with unit edge capacities.
Integral max-flow gives a binary filling with the same margins.

The fillings preserve each row's total inside \(U\) and every
column's total on each \(V\). Hence they preserve the original
quartets and all core margins. The changes on \(J_+\) remove exactly
the remaining excesses against \(a\). Many entries may change in
the fillings, but their union occupies only \(O(s)\) rows and
\(O(s)\) columns. Including the preliminary switches gives the same
bound on the number of edited labels on either axis. Relative to
the seed, every new failed pair meets an edited label. Thus each axis
has \(O(ns)\) failed pairs at the endpoint.

The filling can also be reached by legal switches within each
\(R_V\times(J_+\cup J_-)\), where the old and new binary tables have
identical margins. Their symmetric difference decomposes into simple
even cycles alternating between old-only and new-only entries.
An alternating cycle of length four is one switch. A chord of a
longer cycle splits it into two shorter even cycles. Its current bit
closes exactly one into an alternating cycle. Flip that cycle first,
then the other, restoring the chord. Induction implements a cycle
of length \(2k\) in \(k-1\) switches. The resulting \(O(s^2)\)
switches keep both protected quartets clean. Every intermediate
state differs from the seed on at most \(O(s)\) rows and columns, so
the same \(O(ns)\) pair bound holds along the path. Individual steps
may increase the pair count. Dividing by \(\binom n2\) gives the
claimed rate on each axis, still above the mixed threshold
\(1/(n-1)\). [Stopping threshold](gram_pair_threshold.md)

At least \(k=4M-O(s)\) native rows remain unchanged throughout the
repair. They are mutually perpendicular on the first \(4M\) columns.
Their normalized tails of length \(4s\) have a Gram matrix of trace
\(k\) and rank at most \(4s\). Its squared Frobenius norm is at least
\(k^2/(4s)\), and each off-diagonal squared entry is at most one.
Thus at least \(k(k/(4s)-1)/2\) pairs among these rows still fail.
The unchanged columns give the same bound. In particular the actual
pair probabilities along this repair are at least a constant times
\(1/s\). Crossing the stopping threshold requires changes that reach
more of the original rows and columns.

The [simultaneous repair](simultaneous_margin_transport.md) chooses
\(\gg\log n\) target rows and columns in the same native block and
fixes all of their intersections in one filling. The four original
clean rows and columns are retained, and each pair-failure fraction
stays \(O(n^{-12/25})\) along a legal switch path.
