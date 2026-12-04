# A two-panel diffusion that moves every physical column

Fix \(\varepsilon>0\). At every sufficiently large multiple of four
\(n=2a+d\), with \(d\asymp n^{0.98}\), there is a continuous bounded
matrix martingale with the following properties. Its first \(a\) rows
are the fixed, mutually orthogonal sign words \([A,-B]\). Each of its
next \(a\) rows stays perpendicular to its assigned native row. The
last \(d\) rows are fixed mutually orthogonal sign words. At absorption the whole square has
sign entries. In each individual panel every middle row is at distance
at least \(n^{1-\varepsilon}\) from every signed native word in that
panel.

There is an integer \(s\asymp n^{1-\rho}\), where
\(0<\rho<\min(\varepsilon,1/100)\), for which the changes from the
copied middle bank \([A,B]\) have the following spatial distribution.
Every head column and every suffix column outside a set of size
\(d\) changes on exactly \(s\) middle rows, on every draw. In each regular
block of columns, elementary cubes have distinct patterns of changed
rows separated by at least \(s/2\) coordinates. Each of
the \(d\) skew columns changes on at least \(b/2-d\) middle rows,
where \(b=a+d\). Every physical column has moving middle entries
with positive quadratic variation. On each axis an independently
drawn uniform pair of distinct lines has probability
\(O_\varepsilon(n^{-c_\varepsilon})\) of having nonzero inner product
at **any** time, for some \(c_\varepsilon>0\).

The starting mean is specified by the Brownian choices below. The
claim concerns the ordinary sign cube and the indicated fixed
lines and scores. It gives no upper bound of \(1/(n-1)\) for the
terminal failure probability. [Diffusion on balanced row choices](two_panel_diffusion.md)
· [Source orders and native rows](two_panel_motion.md#the-two-sources)

## Using row and column cubes throughout the head

Use the parameters of the cited source proof, including
\(k\asymp_\rho\log n\), \(r=\lfloor k/40\rfloor\),
\(T=2^r\le n^{1/1000}\), and \(L,K=n^{1/50+o(1)}\).
The injection \(G:\mathbb F_2^r\to\mathbb F_2^k\) has minimum
nonzero Hamming weight at least \(k/4\). The source divisibility
\(LKTQ\mid b\) lets us take the larger matrix in the specific form
\[
                  H_b=W_T\otimes W_L\otimes H_K\otimes H_{b/(TLK)}.
\]
Here \(W\) denotes a Walsh matrix, and the factors of orders \(L,K\)
retain their skew signed permutations. In the low-valuation source
the head has outer indices, one starter index, and \(k\) field indices
in \(\mathbb F_p\), on both axes. The prime \(p>2^{20}\) is one
of a fixed finite list, and \(p^k<n^{\rho/2}\).
At each outer entry one symmetric Spence component occurs with a sign.
[Spence entries and their symmetry](spence_pair_reduction.md#a-set-of-columns-in-the-spence-construction)

Partition \(\mathbb F_p\) into disjoint ordered pairs and one singleton.
A stratum specifies one of these parts at each field site and allows
all outer and starter indices. If it has \(e\) singleton sites, its
size is \((a/p^k)2^{k-e}\). Discard strata with \(e>r/64\). Their
total proportion is \(\exp(-\Omega(k))\) by the binomial bound with
success probability \(1/p\). Pair each remaining row stratum to the
column stratum obtained by cycling the pair labels at every paired
site, keeping singleton sites unchanged. This bijection preserves
size, and at each paired site the two chosen pairs are disjoint.

Inside a stratum, order the paired-site labels by bits. Restrict
\(G\) to those sites. It still has rank \(r\) by the distance bound.
Its binary cosets thus partition every fixed outer and starter slice
of this stratum into cubes of width \(T\). Index each cube by
\(v\in\mathbb F_2^r\), with its paired-site bits equal to
\(\sigma+Gv\) on the retained sites. The coset representative
\(\sigma\) can vary.

We record the cancellation used on these cubes. Fix one retained
template. For a word being read across its cubes, mark the singleton
sites and the paired sites at which the word's field label belongs
to the selected pair. Write \(F\) for this marked set, and \(N_F\)
for the first site, \(F\), and the sites immediately following
\(F\). At a site outside \(N_F\) the preceding Spence pair has equal
entries, and both current entries multiply by the same quadratic
character. Thus on every cube the word has Walsh support inside
\[
             \beta+\operatorname{span}\{G_j:j\in N_F\}.
             \tag{1}
\]
The span has dimension at most \(2|F|+1\). The part of \(\beta\)
from a free site with pair \((z_0,z_1)\) is its row \(G_j\)
multiplied by the bit of \(\chi((x_j-z_0)(x_j-z_1))\). Reversing
the order of the two bits changes the constant sign of the character
on a cube. Its frequency stays the same. Pulling these character
factors through the subsequent recurrence leaves a function only of
the bits at \(N_F\). This proves (1) simultaneously for all cosets,
outer indices and starter indices of the fixed template. The same
argument reads columns across row cubes because every inner component
is symmetric, including when the outer coefficient arrays are
transposed. [Entry calculation on a cube](two_panel_motion.md#cubes-on-which-most-row-pairs-cancel)

A word in the paired template has \(|F|=e\le r/64\).
For an independent uniform word, the number of newly marked sites is
binomial with rate \(2/p\), so \(|F|\le r/32\) except with probability
\(\exp(-\Omega(k))\). Conditional on the marked sites and the actual
field values in \(N_F\), the remaining bits in \(\beta\) are
independent, each with bias \(-1/(p-2)\). This follows by summing
the quadratic character of a polynomial with distinct roots over
the field. For each nonzero dual input at least \(k/9\) sites
remain in its code support. Fourier inversion bounds every point
mass of \(\beta\) by \(T^{-1}+(p-2)^{-k/9}\).
Consequently the support (1) of a uniform test word hits a prescribed
frequency with probability \(\exp(-\Omega(k))\). It also meets the
support of any fixed word in the paired template with at most this
probability: the sum of the two span dimensions is at most
\(2(r/32+r/64)+2\) on the stated event. Disjoint Walsh supports give
zero inner products on **every** whole cube in the template.

For the high-valuation source \(A=W_T\otimes H_{a/T}\), take one
stratum on each axis. Its cubes are the complete Walsh fibres. Each
word has just its own Walsh label as frequency on every cube, and
the collision probability against a uniform test word is \(1/T\).
The rest of the construction is common to the two sources.

## Assigning groups on the two axes

Choose \(s\) as the largest multiple of \(\operatorname{lcm}(T,L)\)
at most \(n^{1-\rho}\). In each paired pair of strata, on each axis
form the same even number of groups of \(s\) labels, using whole cubes.
Leave fewer than \(2s\) unused labels per stratum. Each retained
stratum has at least \(a/p^k\) labels in the low-valuation case, so
the total unused proportion, including the discarded strata, is at
most \(O(sp^k/a)+\exp(-\Omega(k))=O(n^{-c})\) for a fixed \(c>0\).
In the high-valuation case there is just one rounding loss. Group the
row sets into pairs within each stratum, and associate to each pair
\((R_0,R_1)\) two corresponding head-column groups \((C_0,C_1)\)
from its paired template.

As in the source construction omit \(d\) rows of \(H_b\) in disjoint
complete fibres of widths \(L,K\). Reserve separately \(d\) suffix
columns in such fibres for the skew operation. Even if every omitted
row breaks a different \(T\)-fibre, at most \(Td\) row labels lie
in broken fibres. The reserved column \(K\)-fibres number less than
\(L/4\). Apart from the reserved columns themselves, fewer than
\(L^2K\) further column labels can lie in \(L\)-fibres broken by
them. Drop whole pairs of groups, if necessary, until the number
\(u\) of leftover head row labels is at least
\(Td+L^2K+2s\). This still gives \(u/n=O(n^{-c})\), after reducing
\(c>0\) if needed.

Match each good **row** cube, label by label in its \(v\) coordinate,
to one intact \(W_T\) row fibre of \(H_b\). This leaves a bijection
between the unused head rows and unused retained suffix rows; use
any such bijection to define \(B\). No native row orientation is
needed. On every good row cube a physical suffix column is now a
signed Walsh character with frequency its first tensor column label,
the same frequency on every matched cube. For each good pair of row
groups take two disjoint sets \((D_0,D_1)\) of \(s\) suffix columns
formed from whole unreserved \(L\)-fibres. Make all these sets disjoint
over the group pairs. Their total size is \(a-u\), and the preceding
loss bound guarantees capacity. The unused head columns and unused
**non-skew** suffix columns each number exactly \(u\).

## An exactly orthogonal bottom bank

We construct all \(d\) bottom rows at length \(n\). Take \(L_0\) the
largest power of two at most \(\sqrt d\), and \(K_0\) the largest
Paley order \(3^{2j+1}+1\) at most \(\sqrt d\). Both are
\(\Theta(\sqrt d)\); consecutive Paley orders in this sequence
have ratio less than nine. Since \(K_0\equiv4\pmod8\),
\(\gcd(L_0,K_0)=4\). Write \(d=u_0L_0+v_0K_0\), choosing
\(0\le v_0<L_0/4\) from the congruence modulo \(L_0/4\) after
division by four. Then \(u_0\ge0\) because \(L_0K_0\le d\).

Take a power of two \(z\) with \(h=L_0K_0z\in[4d,8d)\). In the
Hadamard \(W_{L_0}\otimes H_{K_0}\otimes W_z\) select \(u_0\)
complete \(L_0\)-row fibres and \(v_0\) complete \(K_0\)-row
fibres from different halves of the \(z\)-labels; either half has
capacity \(h/2\ge2d\). The resulting matrix \(F\) has
\(FF^{\mathsf T}=hI_d\). Two of its columns are orthogonal if
both their \(L_0\) and \(K_0\) labels differ. This follows by
summing on every selected fibre individually.

Use \(j=\lfloor(n-3d)/h\rfloor\) full copies of \(F\) and set
\(n_0=n-jh\in[3d,11d)\), a multiple of four. At order \(n_0\)
the two-order construction gives \(n_0/2-O(n_0^{21/40})\ge d\)
orthogonal sign rows. Append any \(d\) of them to the repeated
copies. The bottom row Gram is exactly \(jhI_d+n_0I_d=nI_d\).
[Orthogonal sign words at every large multiple of four](partial_row_join.md)

Place the \(n_0\) exceptional columns among the leftover head columns;
\(u\ge Td\ge11d\) eventually. To retain exact bottom dots inside
every good head cube, partition each copy's bulk labels into sets
of size \(T\). Identify the first two factors with integer labels.
For fixed \(g,k_0,z_0\) take the labels
\[
           (gT+t,\ k_0+t\bmod K_0,\ z_0),\qquad 0\le t<T.
\]
These sets partition the copy since \(T\mid L_0\), and have
pairwise distinct labels in each of the first two factors since
\(T\le\min(L_0,K_0)\). Assign one set to each good head cube;
there are enough, since \(jh=n-n_0\ge a-u\). Assign the remaining
bulk labels arbitrarily. Each \(L_0\) label occurs exactly \(jh/L_0\)
times in the bulk, and likewise for \(K_0\). On any two tested
panels of size comparable to \(n\), the probability that both
positions are bulk and the bottom dot is nonzero is therefore at
most \(O(1/L_0+1/K_0)=O(d^{-1/2})\). This includes mixed-panel
dots. The leftover head columns are already charged separately.

## Continuous choices and exact distances

Pair the elementary row cubes of \(R_0\) bijectively with those of
\(R_1\), writing their indices as \((\alpha,e)\) with
\(1\le\alpha\le P=s/T\) and \(e\in\{0,1\}\). In the head, pair the
cubes in \(C_0,C_1\) the same way, indexed by \((\beta,f)\),
\(1\le\beta\le Q=P\). In the suffix use whole paired \(L\)-fibres
in \(D_0,D_1\), with \(Q=s/L\). For each of these two
\(2s\)-by-\(2s\) blocks fix a \(P\)-by-\(Q\) sign array \(W\).
On the indicated elementary rectangle multiply the copied signs by
\[
             \gamma\,(-1)^{e+f} W_{\alpha\beta}.                 \tag{2}
\]
One common Brownian motion \(\gamma\), started at zero and stopped
at \(\pm1\), suffices for **all** regular blocks on both panels.
The original signs are retained off these blocks and the skew columns.
Each block has zero row and column sums of multipliers, throughout
the path. Hence the reversal weight (the sum of half of one minus
the sign multiplier) is \(s\) on each of its rows and columns.

Choose \(W\) so every two distinct rows, and every two distinct
columns, have Hamming distance from each other and their negatives
at least a quarter of the corresponding length. Independent fair
entries miss these inequalities with probability at most
\[
   2\binom{P}{2}e^{-Q/8}+2\binom{Q}{2}e^{-P/8}
\]
per block, by the binomial tail bound. The probability of an exact
row or column coincidence up to sign is at most
\(2^{1-Q}\binom P2+2^{1-P}\binom Q2\).
Both bounds remain negligible after summing over the blocks. We
can therefore fix the arrays before the diffusion. At either exit,
distinct physical head cubes in a given block have masks differing
on at least \(s/2\) middle rows. For the two cubes of an assigned
pair the masks are complementary throughout the block. The same
assertions hold for suffix fibres and, with indices reversed, for
paired row cubes on both panels. Between disjoint blocks the two
reversal masks have disjoint supports and thus distance \(2s\).
Within each regular panel block, only the members of an elementary
cube or fibre share its mask.
In particular every head cube itself has full column Gram \(nI_T\)
at the endpoints: its shared middle row signs preserve its Gram
\(aI_T\), and the native and bottom banks contribute \(aI_T\) and
\(dI_T\), respectively.

Index the three leftover sets of size \(u\) cyclically. In each
leftover square choose the two masks where column minus row lies in
\(\{0,\ldots,s-1\}\) or \(\{s,\ldots,2s-1\}\), respectively.
They are disjoint since \(u\ge2s\). Let \(\theta\) be Brownian motion from \(1/2\) stopped at zero or one.
On the two masks multiply the copied signs by \(1-2\theta\) and
\(2\theta-1\), respectively.
Every leftover row and column has reversal weight exactly \(s\).

On each reserved skew fibre multiply its donor word, acted on by
the source's skew signed permutation, by a separate Brownian
motion from zero stopped at \(\pm1\).
Use independent drivers for the leftover squares and the skew fibres.
Each cell is an affine function of a single bounded martingale and lies in the cube. Every skew-fibre
word has dot zero with its own native word at every time. Thus the
two assigned panel dots before the native suffix minus sign equal
\(a-2s\) and \(b-d-2s=a-2s\).

The drivers absorb almost surely, and all entries then are signs.
The assigned native head and suffix distances are \(s\) and
\(s+d/2\), respectively. Every other signed native word is at
distance at least \(a/2-s\) or \(b/2-s-d/2\) by the triangle
inequality and native orthogonality. The opposite of the assigned
word is farther for large \(n\). Each nonskew column has exactly
\(s\) changed middle entries. Each skew column is a signed copy of
a different full donor column, hence differs on exactly \(b/2\)
full donor rows before at most \(d\) omissions. Each nonskew column
also contains \(2s\) middle entries with nonzero Brownian coefficients,
and every middle entry in a skew column has one. The number of drivers
is polynomial in \(n\). Their interval exit tails are exponential, so
all absorb in \(O_A(\log n)\) Brownian time with probability at least
\(1-n^{-A}\) for any fixed \(A>0\).

## Pair bounds along the whole path

The following exceptions are sets of physical label pairs. Outside
them each relevant contribution vanishes for every choice of the
Brownian coordinates, which gives the asserted bound on ever failing.

* **Rows.** Discard pairs meeting a bottom row or a leftover middle
  row, at cost \(O((d+u)/n)\). The head product of two remaining
  words differs from the copied product only on at most four whole
  column groups. On each such group at least one of the two rows
  owns the corresponding template. Fix that row and apply (1) to a
  uniform comparison row. With probability \(1-O(n^{-c})\) the
  product sums to zero separately on every cube, where the multiplier
  from (2) is constant even when the two rows lie in the same block. The transposed assignment between
  the two choices of row owner has the same estimate. On a suffix
  selection group the product multiplier is constant on each full
  \(L\)-fibre, which gives the same cancellation.
  On a skew fibre the native word, its signed permutation and any
  scalar multiple of it carry either the same factor row label
  or its single partner. Two distinct retained labels violate
  these tests with probability \(O(1/L+1/K)\). Copied distinct native
  labels were orthogonal in each panel, and assigned pairs have
  already been handled exactly.

* **Two head columns.** Discard pairs meeting leftover columns,
  at cost \(O(u/n)\), and the \(O(d^{-1/2})\) bottom exceptions. In the middle
  head the copied dot can change on at most four row groups. On
  each, one of the columns belongs to the paired template. Conditional
  on that column, use (1) on the row cubes and a uniform other head
  column. The two multipliers are constant on each elementary row
  cube. Every contributing dot vanishes except on a set of
  probability \(O(n^{-c})\). The original head columns in the two
  banks had Gram \(2aI\).

* **Two suffix columns.** Discard leftover and skew columns, at
  cost \(O((u+d)/n)\), and the \(O(d^{-1/2})\) bottom exceptions. A changed term
  in the middle suffix is a constant multiplier on each elementary
  good row cube. Its two columns are orthogonal on every constituent
  \(W_T\)-fibre if their first tensor labels differ, with failure
  probability \(O(1/T)\). For the original two copied banks the
  Gram is \(2bI-2D^{\mathsf T}D\), with \(D\) the omitted donor
  rows. Each full omitted fibre gives zero when the corresponding
  column factor labels differ, with total exception probability
  \(O(1/L+1/K)\).

* **One column in each panel.** After the same discarded positions,
  the original native and middle cross terms cancel. The bottom cross
  term vanishes outside its \(O(d^{-1/2})\) exceptions. For head column \(c\) and suffix column
  \(l\), the change is supported on the union of the at most two
  row groups assigned to \(c\) and the at most two assigned to
  \(l\). An intersection of two such groups is empty or the same
  group, and the product multiplier is constant on every elementary
  row cube inside it, including coincident blocks. For a
  group assigned to \(c\), condition on \(c\). Its common spectral
  support has size at most \(2^{2e+1}\) by (1). A uniform suffix
  column has uniform first Walsh frequency, so the chance of
  meeting that support is at most \(2^{2e+1}/T\). For a group
  assigned to \(l\), condition instead on \(l\). Its frequency is
  fixed on every row cube of that group and a uniform head column
  hits it with probability \(O(n^{-c})\) by (1). The same physical
  \(W_T\)-label is used in both arguments. In the high-valuation
  case each estimate is simply \(1/T\).

These bounds can first be taken with independent uniform labels on
the full relevant panels and then restricted to distinct labels.
The partition into tested axis and panels only changes the mixture
weights. The costs \((u+d)/n,1/L,1/K,1/T,d^{-1/2}\) and
\(\exp(-\Omega(k))\) all admit a fixed power saving at the chosen
\(\rho\).

The number of changes in every nonskew column and every middle row
on each panel can also exceed \(n/\omega(n)\) for any prescribed
\(\omega(n)\to\infty\), while both probabilities of ever failing
tend to zero. Set \(w=\min(\omega(n)/4,n^{1/200})\), take
\(s\) the same rounded multiple just below \(n/w\), and choose
\(k\sim c\log w\) divisible by four with \(c>0\) small enough that
\(p^k\le\sqrt w\) for every prime on the fixed list. The source order
estimates still apply, as \(h<n^{1/1000}\) can be enforced by making
\(c\) smaller. The group allocation now loses proportion at most
\(O(w^{-1/2})+\exp(-\Omega(k))\), and \(Td/n\to0\),
\(T\to\infty\), \(s/d\to\infty\). The estimates on both axes
therefore tend to zero; no fixed power rate is asserted here.

## A compatibility test before choosing the Brownian coefficients

Let \(N=[A,-B]\) consist of the fixed upper rows, and let \(F=[U,V]\)
consist of the fixed bottom rows. An exact endpoint requires
\[
                  NF^{\mathsf T}=AU^{\mathsf T}-BV^{\mathsf T}=0 .
\]
This integer matrix is the same at the start and at absorption. A single
nonzero entry rules out every choice of switches for that particular
placement of the bottom columns. More quantitatively, if it has \(h\)
nonzero entries, these are \(h\) distinct failed row pairs at every
time. Their contribution alone to the mixed failure probability is
\(h/[n(n-1)]\). Any placement with \(h\ge n\) misses the strict target
before the motion starts. The exact bottom row Gram proved above
checks \(FF^{\mathsf T}=nI_d\). Achieving the cross equation as well
would give \(a+d=(n+d)/2\) mutually orthogonal complete sign rows.
The all-order construction does not establish this cross equation.

One can test the available bottom column signs before running the
diffusion. Switching column \(j\) of the bottom by a sign \(\eta_j\)
preserves its row Gram and the locations of all its zero column
products. With all other choices fixed, form the \(ad\)-by-\(n\)
integer matrix whose \(j\)-th column is
\(N_{:,j}\otimes F_{:,j}\). Call it \(K\). The cross equation after
switching is exactly \(K\eta=0\), by reading the \(ad\) entries of
the fixed cross Gram. The first \(a\) columns \(K_H\) are mutually
perpendicular with squared length \(ad\), since their upper parts
are columns of \(A\). Hence a proposed vector \(v\) of the \(b\)
suffix switches determines the only possible head switches,
\[
        w=-K_H^{\mathsf T}K_S v/(ad),
\]
where \(K_S\) consists of the suffix columns. The exact tests are
\((I-K_HK_H^{\mathsf T}/(ad))K_Sv=0\) and \(w\in\{-1,1\}^a\).
Full column rank of \(K\) rules out all switches of this particular
placement. The test requires no Brownian trajectories.

Choosing the switches independently and uniformly has exponentially
small probability of bringing even the *fixed* contributions under
the threshold. Fix one bottom row \(f\). Requiring it to be
perpendicular to \(a-t\) specified native rows imposes \(a-t\)
independent linear equations on \(\eta\), since multiplying those
rows by the signs of \(f\) preserves their rank. Pivot columns give
at most \(2^{n-a+t}\) sign solutions. If the entire fixed cross
Gram has fewer than \(n\) nonzeros, some bottom row has at most
\(t=\lfloor n/d\rfloor\) failures. A union bound over that row and
the \(t\) allowed exceptions gives probability at most
\(d\binom{a}{t}2^{-a+t}=2^{-a+o(n)}\). Thus the bottom signs and
their placement require a joint choice with the native rows for this
approach to have a substantial chance of meeting the target.

## Why the elementary cubes matter

For comparison, take \(W\) identically one in each regular head block.
This simpler motion has a deterministic obstruction.

At a sign endpoint all \(s\) columns of a good group \(C_i\) receive
the same diagonal row-sign change on the middle bank. Their Gram
over the first two banks is therefore \(2aI_s\). If \(U_i\) consists
of their bottom entries, \(U_i^{\mathsf T}U_i\) has trace \(ds\)
and rank at most \(d\). Its squared off-diagonal entries sum to at
least \(ds(s-d)\), and each is at most \(d^2\). Summing over the
disjoint groups, the probability of a failed uniform column pair is
at least
\[
                \frac{(a-u)(s-d)}{d\,n(n-1)}
                   =\Omega\!\left(\frac{s}{nd}\right)
\]
on every endpoint, for **any** bottom signs. Since \(s/d\to\infty\),
even this bound prevents the strict mixed-pair threshold.

A separate rank calculation explains the choice of bottom words.
For any bottom bank of rank \(M\), its row Gram has trace \(dn\),
squared Frobenius norm at least \(d^2n^2/M\), and diagonal contribution
\(dn^2\). Each off-diagonal squared entry is at most \(n^2\).
Consequently, even without testing a single middle row,
\[
                 p_r\ge\frac{d(d-M)}{M n(n-1)}.
\]
In particular the fair-axis target is impossible unless
\(M>d^2/(d+2n)\). Using only the original width-\(\min(L,K)\)
palette would force \(p_r\ge n^{-0.06+o(1)}\) at every draw. The
exactly orthogonal bottom above removes this particular obstruction.

## Independent changes leave many column failures

The following limits concern the stated choices of randomness. For a
general deterministic array \(W\) the endpoint bound proved above
remains an upper bound only.

First allow independent fair switches for the entries of the head
arrays, each applied to the four elementary rectangles indexed by
\((\alpha,\beta)\) with the signs \((-1)^{e+f}\). At the endpoints
these can be independent Brownian exit signs. Fix one regular
block and an elementary paired row cube \(I\) of its \(2T\) rows.
Condition on all randomness except the switches on that pair and
resample them independently. The expected number of changed head
columns is \(s\). For each changed column \(c\), half its difference
vector on \(I\) is a signed word \(v\) with \(\|v\|^2=2T\), extended
by zero on other rows. Since \(A A^{\mathsf T}=aI\),
\[
       \|A^{\mathsf T}v\|^2=2aT,\qquad
       \|A^{\mathsf T}v\|_\infty\le 2T.
\]
At least \(a/(2T)-2s\ge a/(4T)\) coefficient positions \(j\)
outside this head block are nonzero. Here \(Ts=o(n)\) by the
choice of \(k\) and \(p^k<n^{\rho/2}\). These physical columns
equal their native words on \(I\). The two draws therefore disagree
on their \((c,j)\) scores, so at least one of the scores fails.
After averaging the two draws, this one block alone costs
\(\Omega(s/(nT))\) in uniform column failure probability. If every
regular head block has such private switches, sum over blocks:
each ordered pair is charged only in the block of its first column,
and the complete bound is \(\Omega(1/T)\). The lower bound does
not depend on the bottom signs fixed in the conditioning.

Sharing one global driver in (2) removes the private resampling
step. There is still a lower bound if the spatial arrays themselves
are sampled independently with fair entries before starting the
driver. Fix a regular head column \(c\) and one paired row cube
\(I\) in its block. On \(I\) the coefficient of its array entry
\(W_{\alpha\beta}\) in that column's positive exit word is a
signed vector \(v\) as above. For each of the at least \(a/(4T)\)
positions \(j\) outside the block with \((A^{\mathsf T}v)_j\ne0\),
couple the two opposite global exits with identical leftover and
skew choices. The difference of the \((c,j)\) scores is affine in
this single array entry with nonzero coefficient
\(2(A^{\mathsf T}v)_j\): on \(I\) the other column is unchanged,
and elsewhere the coefficient is zero. Any other regular block
visited by \(j\) has its own independent array. Conditioning on the
other entries, the two exit scores differ with probability at least
one half; on this event a fair global exit fails with probability at
least one half. Counting ordered pairs gives \(p_c=\Omega(1/T)\)
for this **random-array law**. The probability of a bad spatial
distance array is exponentially small by (2)'s binomial estimate,
so conditioning on all distance requirements gives the same order
of lower bound. This argument does not exclude a coordinated choice
of the fixed arrays across blocks.
