# Extending prescribed sign heads at every sufficiently large odd index

At width \(N=2m\), \(m\) odd, fix some orthogonal rows and prescribe
the first \(a\) signs of each row to be added. We call those \(a\)
signs its head. How many heads can be extended simultaneously if the
fixed rows have just one imaginary entry each?

The [construction using active diagonal changes](active_markers_for_sign_heads.md)
now gives \(\asymp N/a\) independent positions for compatible
conference heads. The constructions here explain what can be achieved
with fixed column markers, a full real donor, or repairs directed at
specified pairs of rows.

For every sufficiently large \(N\), the construction below takes
\(a\asymp\log N\) and accepts arbitrary sign heads in
\(t\asymp\sqrt{N/\log N}\) positions. Choose any head at each position,
even the same one in all of them. Each position then offers at least
\(4^{cN/t}\) different tails, and all combinations work. This includes
heads from the transpose of the real tail panel \(B\).

A [second construction](#finding-enough-column-patterns) allows the
additional requirement that \(B\) consist of rows of a *full* real
Hadamard matrix. It gives \(a,t\asymp\log N\) and the same family
size. A [third construction](#coordinating-many-rows-at-one-position)
lets several rows start with the very same tail and coordinates their
changes after their heads are given. Extending all \(b=N-a\) reciprocal
heads to mutually compatible rows remains open. A [construction near half
the width](reciprocal_heads_of_tensor_frames.md) illustrates how the
choice of the fixed rows affects that question.

## Keeping the conference panel and a real tail

There is a stronger count if the fixed real tail need only be a rectangular
orthogonal frame. Let \(a=p+1\), \(p\equiv1\bmod4\) prime, and write
\(N=a+b\equiv2\bmod4\). For every sufficiently large \(N\) one can prescribe
any \(t\ge1\) with \(at(a+t)\le cN\), for a sufficiently small absolute
\(c>0\). A fixed frame \([C+iI_a\mid B]\), with \(C\) a normalized symmetric
Paley conference matrix and \(B\) real, then offers all sign heads independently
in each of \(t\) positions. Each head in each position has \(4^{\Omega(N/t)}\)
tails. In particular \(a=6\) allows \(t\asymp\sqrt N\); taking
\(a\asymp\log N\) allows \(t\asymp\sqrt{N/\log N}\), and one can take
\(a\asymp t\asymp N^{1/3}\). Primes \(1\bmod4\) exist in each sufficiently
large fixed-ratio interval by the prime number theorem in progressions.
Allowing further imaginary entries in the fixed frame gives
[more positions by a shorter construction](walsh_blocks_for_prescribed_heads.md).

**Preparing the tail.** Take \(b_2\) the largest power of two at most \(b/2\)
and \(b_1=b-b_2\). At the multiple of four \(b_1\) the
[real partial-frame theorem](partial_row_join.md) provides \(a+t\)
mutually orthogonal rows, since \(b_1\gg N\) and \(a+t=O(\sqrt N)\).
Write \(b_2=hu\) with \(h\) the least power of two at least \(a+t\).
Then \(u\gg N/(a+t)\); by choosing \(c\) small we can require \(u\ge16at\).
Index the second part of the tail by \((z,w)\) with \(h\) choices of \(z\)
and \(u\) of \(w\). Give baseline row \(s\) the value
\[
                      W_h(s,z)\,\omega_s(w),
\]
where the \(a+t\) Walsh row labels \(s\) are distinct. The signs
\(\omega_s(w)\) can be prescribed arbitrarily: summing over \(z\) at each
\(w\) proves that the rows are orthogonal. Adjoin the length-\(b_1\)
rows and call the first \(a\) baseline tails \(B_r\), the other \(t\)
tails \(D_i\). At \(z=0\) we may specify each length-\((a+t)\) column
of signs freely. The fixed rows are \([C+iI_a\mid B]\). Their Gram is
\(NI_a\).

**One block for all the heads.** Let \(L\) be the least power of two at
least \(t+1\). Form \(S\) by taking \(t\) nonconstant rows of \(W_L\)
and deleting the all-positive column. Each row sums to \(-1\), and the
inner product of any two distinct rows is \(-1\). At \(z=0\), reserve
\(a(L-1)\) columns indexed by \(k,q\), with \(1\le k\le a\) and
\(1\le q<L\). Put \(B_r(k,q)=1\) and \(D_i(k,q)=S_{iq}\).
For a head \(e_i\) at position \(i\), put \(v_i=(\mathbf1-e_i)/2\),
\(w_i=|v_i|_1\), and change that row's block entries to \(e_{ik}S_{iq}\).
This adds \(2w_i\) to the inner product against each fixed tail.
The inner product of two distinct new rows on the block changes from
\(-a\) to \(-e_i e_j^{\mathsf T}\), cancelling their head product
and leaving the constant \(a\) to repair.

**Imaginary entries.** Give each position its own columns for the following
changes, initially \(+1\) on every \(D_j\). Change one entry of \(D_i\)
to \(i\) at a column with \(B=\mathbf1\). For each negative coordinate
\(k\) of \(e_i\), change two more entries to \(i,-i\), respectively, at
columns with \(B=\mathbf1-2\mathbf e_k,\mathbf1\). Here \(\mathbf e_k\)
is a unit coordinate vector. These private changes have imaginary part
\(i e_i\) against the fixed tails and real part
\(-\mathbf1-2w_i\mathbf1+2v_i\). With the previous block and the head
\(e_i(C-iI)\) the remaining native score is \(e_i(C-I)\), all real.
Between \(i,j\) the two permanent imaginary entries cancel in imaginary
part; the score left is \(a-2-2w_i-2w_j\).

**Real sign corrections.** Flipping a \(+1\) at a private site subtracts
twice the vector of signs of its partners there. The required sums of
partner signs for row \(i\) are
\[
           e_i(C-I)/2\quad\hbox{on the fixed rows},\qquad
           r\,\mathbf1_{i<j}-w_i\quad\hbox{on }D_j,\ j\ne i,
           \qquad r=(a-2)/2 .
\]
The two sums for an unordered pair give exactly half its remaining score.
For the all-positive head the native target is \(r\mathbf e_{\rm border}\):
the normalized conference matrix has row sum \(a-1\) on the border and
one elsewhere. The integer \(r\) is even. Allocate \(r\) private sites
with \(D_i=1\); flip on all of them. On the first half all partners are
positive, and on the second half only the native border and the \(D_j\)
with \(j>i\) are positive. For each negative coordinate \(k\), flip on
one more private site with \(D_i=1\), all other \(D_j=-1\), and native
pattern \(-C_{k,*}+\mathbf e_k\). This is a sign vector. These changes
give precisely the displayed targets for any head, including a head
used at another position.

**Free phases.** The number of \(w\)-levels reserved so far is
\(P=a(L-1)+t(1+3a+r)\le6at\). From the remaining levels give each
position \(\lfloor(u-P)/(2t)\rfloor\) private pairs. Across the two
levels of each pair prescribe equal signs on every baseline row except
the owner's \(D_i\), where the two signs are opposite. This holds at
every \(z\), and all other changes leave these entries alone. For each
pair and each \(z\) rotate both entries by any one fourth root. The two
products against any other selected row cancel. This gives
\(\Omega(hu/t)=\Omega(N/t)\) independent phase choices.

The cost \(at(a+t)\) has a direct explanation for this implementation.
Its paired imaginary markers include \(at\) copies of the all-positive
column on the \(a+t\) baseline rows. These copies contribute
\(at\,\mathbf1\mathbf1^{\mathsf T}\) to the Gram \(bI\). The remaining
columns contribute a positive semidefinite matrix, so \(at(a+t)\le b\).
At width 2070 the exact replay checks all 64 sign heads at each of three
positions with varying pair phases. All 12,288 cross-position products
and all 1,152 products against the native rows vanish.
[Constructor](../code/walsh_head_sections.py) · [Exact replay](../tests/test_walsh_head_sections.py)

## Finding enough column patterns

Let \(x=(\log_2 N)/40\) and choose a dyadic modulus
\(Q=(\log N)^{o(1)}\), at least eight, for which all multiples of
\(Q\) up to \(2N\) are real Hadamard orders. Take a prime
\(x<p\le2x\) congruent to \(N-1\bmod Q\). Indeed \(Q=x^{o(1)}\)
and the residue is odd. The prime-power modulus estimate of Chen,
Gupta and Li, with interval length \(x\), applies since
\(x/\varphi(Q)\ge x^{17/30+1/20}\) for large \(x\). The weight of
proper prime powers is \(O(\sqrt x\log^2 x)\). Set \(a=p+1\) and
\(b=N-a\). Now \(p\equiv1\bmod4\), \(a\equiv2\bmod4\), and
\(Q\mid b\). Take the symmetric Paley conference matrix \(C\) of
order \(a\), with all-positive border off the diagonal, and a
normalized real Hadamard matrix \(H_b\) of order \(b\).
[Dyadic order theorem](friable_packet_orders.md#exact-orders-for-every-odd-part)
· [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)
· [Conference panel](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

Put \(t=\lfloor(\log_2 N)/20\rfloor\), \(s=a+t\). We can select
\(s\) distinct nonfirst rows of \(H_b\) so every sign pattern on
these rows occurs on at least \(\mu/2\) nonfirst columns, where
\(\mu=(b-1)2^{-s}\). Draw the row indices independently and
uniformly from *all* row labels at first. On any one nonfirst column
the sampled entries are independent fair signs. On two distinct
nonfirst columns the two patterns are independent: those columns
and the first (all-positive) column are mutually orthogonal, so
each sign pair occurs \(b/4\) times. The count for each pattern
has mean \(\mu\) and variance at most \(\mu\). The probability that
some count is below \(\mu/2\) is at most \(4\cdot 4^s/(b-1)=o(1)\).
Repeated row labels or use of the first row costs \(O(s^2/b)\) in
probability. This proves the claim.

Call the first \(a\) selected rows \(B_1,\ldots,B_a\) and the rest
\(D_1,\ldots,D_t\). The fixed rows are \([C+\mathrm iI_a\mid B]\);
their Gram is \(NI_a\). A physical column's *pattern* is its full
list of \(B\) and \(D\) signs. Make the following disjoint
reservations in advance.

* For each unordered pair of new positions reserve a block of
  \(a\) columns of the all-positive pattern.
* For each position \(i\) and each head \(e\), reserve one marker
  \(g_i(e)\) of pattern \((e;\mathbf1_t)\).
* Give each position a private set containing \(2a(t+1)+1\) copies
  of every pattern for sign corrections.

The number required of any one pattern is \(O(at^2)\), whereas
\(\mu\) grows as a positive power of \(N\). We return to the
unused copies below.

## Cancelling the interaction between two arbitrary heads

The unmodified tail at position \(i\) is \(D_i\). Given its head
\(e_i\), replace its entry at \(g_i(e_i)\) by \(\mathrm i\).
On the shared block for \(i,j\), replace its \(a\) entries by
\(e_i\) if \(i<j\), and by \(-e_i\) if \(j<i\). All other rows
keep their original entries there, except the partner when it is
installed. Thus the inner product of the two rows on their shared
block is \(-e_i e_j^{\mathsf T}\), exactly cancelling their heads.

Write \(k_{ij}\) for the number of negative entries installed by
\(i\) on this block and \(k_i=\sum_{j\ne i}k_{ij}\). Use the
Hermitian inner product linear in its first row. Against the native
rows the head gives \(e_iC-\mathrm i e_i\), the marker adds
\((\mathrm i-1)e_i\), and the shared blocks subtract \(2k_i\)
from each entry. Since \(D_i\) was perpendicular to \(B\), the
resulting vector of scores is \(e_iC-e_i-2k_i\mathbf1\).

For two new rows \(i<j\), the two markers change their mutual
score by \((\mathrm i-1)+(-\mathrm i-1)=-2\). The baseline
contribution on their joint block was \(a\); its replacement
cancels the head inner product. On the remaining blocks, only
one of these two rows changes, at a cost of twice its number of
negative entries there. Their score is consequently
\[
         -a-2-2(k_i-k_{ij})-2(k_j-k_{ji}).
\]
These remaining terms can be corrected by each row independently.
For position \(i\) prescribe the vector of sums against \(B_r\)
and \(D_j\), \(j\ne i\), by
\[
 h_{i,r}^{B}=(e_iC-e_i)_r/2-k_i,\qquad
 h_{i,j}^{D}=-(k_i-k_{ij})-
 \begin{cases}a/2+1,&i<j,\\0,&i>j.\end{cases}
\]
Flipping entries of \(D_i\) in its private set subtracts twice
the corresponding sums of \(D_iB_r\) and \(D_iD_j\).
The first targets cancel the native scores, and the two targets
for each unordered pair sum to half its remaining score.

It remains to realize each vector of prescribed sums. All its
entries have the same parity. To check the native entries, write
\(e_i=\mathbf1-2v\). The row sums of the normalized Paley matrix
are \(p\) on the border and one elsewhere, all one modulo four.
Modulo two, \(C\) has ones precisely off the diagonal. Hence
\((e_iC-e_i)_r/2\equiv |v|\bmod2\) for every \(r\).
Also \(k_{ij}\equiv |v|\bmod2\), since complementing a word of
even length preserves its weight parity. The term \(a/2+1\) is even.

Choose \(l_i\) to be \(2a(t+1)\) or \(2a(t+1)+1\) of the required
parity. This exceeds the absolute value of every target. To express
the vector \(h_i\) as a sum of \(l_i\) sign vectors, put a plus
in exactly \((l_i+h)/2\) places for each component with target \(h\).
Prescribe \(D_i=1\) and the other \(B,D\) entries as specified by
each sign vector. The private set contains enough copies of every
resulting pattern. Flipping one column per vector completes all the
corrections. Each operation at position \(i\) used only its own
head and the predetermined reservations.

## Independent choices of the remaining phases

Of the unused columns of each pattern, allocate
\(L=\lfloor\mu/(4t)\rfloor\) to each row position. For position
\(i\), pair its allocated columns across patterns differing only in
the sign of \(D_i\). This gives \(2^{s-1}L\gg b/t\) disjoint pairs.
On such a pair every native tail and every other new tail takes two
equal values; the new tail at \(i\) takes opposite signs. Multiply
its two entries by any one fourth root. Their sum against each other
row stays zero, and their squared norms stay one. The allocated
pairs for different positions are disjoint, so all phase choices
can be made independently of one another and of the heads. Forcing
both entries on every such pair to be imaginary still leaves two
choices per pair. This proves the asserted number of distinct tails.

An integer Gram check at \(a=6,\ t=2,\ b=32768\) exercises the
shared-block correction, including repeated heads. Use the Paley
conference matrix over \(\mathbb F_5\) and take eight coordinate
characters from the Walsh donor. Each of the 256 patterns then has
128 physical columns. Reserve 37 sign-correction columns per pattern
for each position, and eight more per pattern per position for the
phase choices, giving 1,024 pairs at each position. With one corrected
row and one choice of pair phases per head per position, all 768
products against the six native rows and all 4,096 products between
positions were zero in \(\mathbb Z[\mathrm i]\).

## Coordinating many rows at one position

For every sufficiently large \(N=2m\) with \(m\) odd, there is a fixed
frame of \(a\asymp\log N\) rows that extends **any prescribed list** of
\[
             \ell=\left\lfloor\sqrt{N/(1000a)}\right\rfloor
\]
sign heads of length \(a\). Repetitions are allowed. All \(\ell\) tails
start from the same sign row. We choose their phases together after the
heads are specified; at the end every product is zero in the Gaussian
integers. This gives order \(\sqrt{N/\log N}\) additional rows. It leaves
open the extension to a square at the prescribed width.

**The fixed frame.** Use the small prime from the start of this note,
now in the class \(N-1\bmod 2Q\). The modulus is still dyadic and
\(x^{o(1)}\), so the same prime estimate applies. Put \(a=p+1\),
\(b=N-a\). We have \(a\le (\log_2 N)/20+1\), and \(b/2\) is a
multiple of \(Q\). Select \(a\) nonfirst rows of a normalized real
Hadamard matrix of order \(b/2\). The column-pattern argument above
gives at least \((b/2-1)2^{-a-1}\) copies of every sign pattern on
those rows. Duplicate each selected column to give a panel \(B\) of
width \(b\). Each native row has head from \(C+\mathrm iI\) and tail
from \(B\); their Gram is \(NI_a\). Let \(D\) have the entries
\((1,-1)\) on every duplicated pair. A pair can now carry the entries
\((z,-z)\) for any fourth root \(z\), independently in each new row,
without affecting its products against the native rows.

**Preparing the prescribed rows.** Reserve \(4a+1\) pairs of each
\(B\)-pattern for sign corrections. Given the list of heads, choose
one further marker pair of pattern \(e_j\) for row \(j\). Make the
\(\ell\) markers distinct, even for repeated heads. There are enough
pairs since the least pattern count exceeds \(\ell+4a+1\). All pairs
outside these reservations remain available, including unused copies of
the marker patterns. If their number is \(F\), then
\[
       E=N-2F=a+2\ell+2(4a+1)2^a=o(N/\ell).                         \tag{1}
\]
In row \(j\) start with tail \(D\) and replace the \(+1\) on its
marker pair by \(\mathrm i\). Against the native rows the remaining
score is \(e_j C-e_j\). Flip the positive entry on \(l_j\) reserved
correction pairs to cancel it, using the sign-sum argument above with
target \((e_j C-e_j)/2\). Take \(l_j\) equal to \(4a\) or \(4a+1\)
with the parity of the number of minus signs in \(e_j\). The target
entries have precisely that parity and absolute value at most \(a\).
Different rows may use the same correction pair.

For the moment replace each imaginary marker by \(+1\) and denote the
Hamming distance between the resulting sign rows \(j,k\) by
\(d_{jk}\). Each sign row has an even number of minus signs: the head
weight and \(l_j\) have the same parity, and \(b/2\) is even. Hence
\(d_{jk}\) is even and \(0\le d_{jk}\le a+2(4a+1)=9a+2\). Restoring
the two distinct markers subtracts two from the real product and
cancels the imaginary contributions. The current product is therefore
\(N-2-2d_{jk}\).

**Changing just one pair of row products.** Choose a symmetric
Paley conference matrix \(K\) of order \(u\) with
\(\ell\le u\le3\ell\), using a prime \(1\bmod4\) between \(\ell\)
and \(2\ell\). Write \(P=K+\mathrm iI\), \(R=K+I\). In a packet of
\(u^2\) available physical pairs, indexed by \((r,s)\), give row
\(j\le\ell\) the phase \(P_{jr}R_{js}\). Distinct rows have zero
packet product: summing over \(r,s\) factors the product and \(P\)
is Hadamard.

For \(j<k\), look at the phases on the ordered pairs \((j,k)\) and
\((k,j)\). Every other row has the same phase at those two places.
On rows \(j,k\) the respective column vectors are
\((\mathrm i c,c)\) and \((c,\mathrm i c)\), with \(c=K_{jk}\).
Exchange row \(k\)'s entries at those two places. Its product with
row \(j\) gains two in the phase list, hence four in the physical
coordinates. All its other products are preserved. Distinct unordered
row pairs use disjoint ordered pairs of places, so any subset of
these changes can be made in the same packet.

**Filling the remaining pairs.** Use \(L=5a+3\) such packets,
occupying \(A_0=Lu^2\) physical pairs. For sufficiently large \(N\),
\(A_0<N/16\) by the choice of \(\ell\). The unswitched packets subtract
\(2A_0\) from each initial off-diagonal product. Put
\[
       T=(N-2)/2-A_0,\qquad S=4\lceil T/4\rceil,\qquad \delta=S-T.
\]
Here \((N-2)/2\) and \(u\) are even, so \(\delta\in\{0,2\}\).
Take a Walsh order \(q\) with \(\ell\le q\le2\ell\) and a real Paley
order \(v=p'+1\le3\ell\) from a prime \(p'\equiv3\bmod8\) between
\(\ell\) and \(2\ell\). The primes needed here and for \(K\) exist by
the prime number theorem in these fixed progressions. Since
\(\gcd(q,v)=4\), the two-coin theorem applied to \(q/4,v/4\) gives
\(S=q n_1+v n_2\) for some nonnegative integers \(n_1,n_2\):
\(S\asymp N\), whereas \(qv=O(N/a)=o(N)\).

Normalize these two Hadamard matrices to have their first column all
positive. On \(q-1\) available physical pairs, use \(\ell\) distinct
rows of the first matrix with that column deleted as the phase words.
Each row pair has phase product \(-1\) there in place of \(q-1\),
reducing its physical product by \(2q\). Do this \(n_1\) times and
use the analogous packet from the second matrix \(n_2\) times. Leave
the remaining phases equal to one. The number of physical pairs used is
\[
 A_0+(q-1)n_1+(v-1)n_2=(N-2)/2+\delta-(n_1+n_2)\le F,
\]
because \(n_1+n_2\ge S/\max(q,v)\gg N/\ell\), whereas (1) gives
\(E=o(N/\ell)\).

The current product for rows \(j,k\) is now exactly
\(-2(d_{jk}+\delta)\). Make the change for this pair in
\((d_{jk}+\delta)/2\) of the conference packets. This is an integer
between zero and \(L\), by the distance bound. Doing this for every
unordered pair gives the claimed extension. The [exact Gram
replay](../tests/test_quaternary_conference_pair_switches.py) checks
isolated and simultaneous changes at conference orders six and fourteen.
It also runs the entire construction with seven prescribed heads of
length six, including two repeated heads, on \(b=65{,}536\) tail
coordinates. The resulting thirteen rows have Gram matrix
\(65{,}542 I_{13}\). Run `./scripts/run_tests.sh theory/tests/test_quaternary_conference_pair_switches.py`.

Keeping all \(F\) available pairs in the form \((z,-z)\) also puts a
limit on subsequent rows. Those \(F\) disjoint coordinate conditions
define a subspace of dimension \(N-F\). Orthogonality to the \(a\)
native rows imposes \(a\) independent conditions on it, since the
first \(a\) coordinates are free and the native head matrix is
invertible. Thus at most \(N-F-a\) mutually orthogonal additional
rows can retain all these pairs. A construction at height \(N-3\)
would have to release all but at most three of the shared pairs
if the same coordinate conditions are imposed on every added row.

### Equal weights give a square-root number of prescribed heads

In the same fixed frame of \(a\asymp\log N\) native rows we can in fact
take **any list of \(\ell=\lfloor\sqrt N/20\rfloor\) sign heads**.
The improvement uses the coordinates on which the prepared rows differ
to cancel all their distances at once.

Reserve \(2a\) correction pairs per pattern and one distinct marker
pair for each prescribed row. For a head of weight \(w_j\) (number of
negative signs), use \(l_j=2a-w_j\) corrections. This still realizes
\((e_j C-e_j)/2\): its entries have parity \(w_j\) and absolute value
at most \(a\le l_j\). Let \(M\) consist of the \(a\) head coordinates
and the positive coordinates of all \(2a\,2^a\) reserved correction
pairs. Replace each marker temporarily by a positive sign. For a
coordinate \(c\in M\), let \(x_j(c)\) indicate that row \(j\) is negative
there. Outside \(M\) all the resulting sign rows agree. Inside it,
\(\sum_c x_j(c)=w_j+l_j=2a\) for every row. Upon restoring the
markers the products are again \(N-2-2d_{jk}\).

Take a Walsh order \(q\in[\ell,2\ell]\). For each \(c\in M\), use
\(q\) available physical pairs. Give row \(j\) a distinct Walsh row
multiplied by \(\mathrm i^{x_j(c)}\). Before any changes the packet
product between distinct rows is zero. Reset its first phase column
to one in every row. The resulting gain on the physical pairs is
\[
                   2\bigl(1-\mathrm i^{x_j(c)-x_k(c)}\bigr).
\]
Its real parts sum to \(2d_{jk}\) over \(M\), since every mismatch
contributes two. Its imaginary parts sum to zero because the two
weights are equal. Writing \(A_0=q|M|\), every remaining pair product
is now the same integer \(2T=N-2-2A_0\).

Take the quaternary Hadamard matrix \(K+\mathrm i I\) from a prime
\(1\bmod4\) between \(\ell\) and \(2\ell\). Its order \(u\le3\ell\)
is two modulo four. Multiply its rows by fourth roots to make its first
column all ones. Deleting that column gives pair product \(-1\), as
for the Walsh matrix. Here \(T\) is even and \(\gcd(q,u)=2\).
We have \(A_0=O(\ell a2^a)=o(N)\), so \(T\ge N/3\) eventually.
Also \(qu\le6\ell^2\le 6N/400\). Thus \(T/2>(q/2-1)(u/2-1)\),
and \(T=qn_1+un_2\) with \(n_1,n_2\ge0\). Use these two sorts of
deleted-column packets with their indicated multiplicities.

The available pairs number \(F=b/2-\ell-2a2^a\). The number required
is \(A_0+T-(n_1+n_2)=(N-2)/2-(n_1+n_2)\). There is room:
\(n_1+n_2\ge N/(9\ell)\ge(20/9)\sqrt N\), while
\((N-2)/2-F=\ell+2a2^a+a/2-1=(1/20+o(1))\sqrt N\). These packets
subtract exactly \(2T\), so all the prescribed rows are orthogonal.
The [integer replay](../tests/test_quaternary_conference_pair_switches.py)
checks the common intermediate score and full final Gram, including
repeated heads.

The exponent is sharp while these marker pairs are frozen. At each of
the \(\ell\) markers the sum of all the new rows has the two entries
\(\ell-1+\mathrm i,-\ell\). If these rows are perpendicular, their
sum has squared norm \(N\ell\). The marker pairs alone therefore give
\(2\ell^2-2\ell+2\le N\). Passing this scale requires changing what
other rows may do on a prescribed row's marker.

### Repairing prescribed products on a sparse graph

The individual pair switch also has a smaller implementation when few
products per row need repair. Suppose \(k\ge2\) rows are to receive
specified changes that are real multiples of four. Make a multigraph on
the rows, one signed edge for each change of \(+4\) or \(-4\), and let
\(\Delta\) be its maximum degree counting multiplicities. On neutral
physical pairs we can prepare packets with zero off-diagonal baseline
Gram and make all these changes using \(O(k\Delta)\) physical pairs.
This counts fresh packet space. If it replaces previously assigned
phases, their original contribution must first be subtracted.

Start with one matching. Put the endpoints of each edge in one group,
pair unmatched vertices into dummy groups, and leave at most one
singleton. Choose a real symmetric conference matrix \(K\) of order
\(u\ge\lceil k/2\rceil\) with \(u=O(k)\), using a Paley order as
above (enlarge the constant for bounded \(k\)). Assign each group a
distinct index \(s\) of \(K\). For each of the four choices of
\(\sigma,\tau\in\{1,-1\}\), use \(2u\) physical pairs and set
\[
    P=\sigma K+\mathrm i I,\qquad R=\sigma K+I .
\]
The two rows of group \(s\) take the phase words
\([P_s,R_s]\) and \(\tau[R_s,P_s]\), respectively. Use only the first
for a singleton. The same-type phase Gram on this panel is
\(PP^*+RR^*=2uI+2\sigma K\). Opposite-type products carry the factor
\(\tau\). Summing over both signs leaves the phase Gram \(8uI_k\);
using \((z,-z)\) on every pair doubles it in physical coordinates.

For a true edge in group \(s\), choose the panel with \(\sigma=1\)
and \(\tau\) its requested sign. At coordinate \(s\) of the two halves,
the phase values of the first row are \((\mathrm i,1)\), those of the
second row are \(\tau(1,\mathrm i)\), and all other rows agree across
the two places. Exchange the second row's values there. This changes
the designated physical product by \(4\tau\), and no other product.
The sites for different matching edges are disjoint. Greedily coloring
the multigraph uses at most \(2\Delta-1\) colors: when inserting an
edge, the other edges at its two endpoints forbid at most
\(2(\Delta-1)\) colors. One packet of \(8u\) physical pairs per color
suffices. The [Gram checks](../tests/test_quaternary_conference_pair_switches.py)
include overlapping edges, both signs and a repeated edge, at conference
orders six and fourteen.

This switch changes only real multiples of four. A zero-baseline packet
on \(L\) neutral pairs also has a phase matrix of width \(L\); allowing
\(k\) orthogonal rows requires \(L\ge k\) by rank. Thus even a single
such packet cannot fit in a tail of width \(b\) when \(k>b/2\).

## Using other rows' marker locations

At every sufficiently large prescribed \(N=2m\) with \(m\) odd, the
same fixed native frame extends **any list of \(\Omega(N^{2/3})\)
prescribed sign heads of length \(a\asymp\log N\)**. Here the tails of
other rows may change on a given row's marker pair. This is the
freedom missing in the square-root upper bound for frozen markers.

Let \(g\) be the greatest power of four at most \(N^{1/3}/100\), and
install \(k=g^2\) rows labeled \((s,r)\), in \(g\) groups of \(g\)
rows each. Continue to use \(2a\) reserved correction pairs per
\(B\)-pattern and \(2a-\operatorname{wt}(e_j)\) corrections for each
head. Before adding any imaginary markers, the product of two sign
rows is \(N-2d_{jk}\). Against the native rows the score of row \(j\)
is \((1-\mathrm i)e_j\). The preparations use only the head and its
reserved sign corrections, so far.

**The marker pairs.** Write \(g=2^{2v}\). On \(\mathbb F_2^{2v}\) use
the Walsh matrix \(W_g\) from the alternating form
\(\langle(x,y),(x',y')\rangle=x\cdot y'+y\cdot x'\), with
\(x,y\in\mathbb F_2^v\). Nondegeneracy gives orthogonality of its
rows. It is symmetric and its diagonal is positive. On a separate
copy of \(\mathbb F_2^{2v}\times\mathbb F_2^{2v}\), use the same
alternating form, now giving a Walsh matrix \(W_{g^2}\). Set
\(Z=W_g\otimes W_{g^2}\). The rows of interest have labels
\((s,r,0)\); assign the same labels to their respective marker columns.
At the intersection of a selected row and a marker column,
\[
             Z_{(s,r,0),(s',r',0)}=W_g(s,s').                          \tag{2}
\]

Assign the \(k\) marker columns to distinct physical pairs with the
required \(B\)-patterns, outside the correction reserve. This works
even if all heads coincide: the least pattern count exceeds
\(k+2a\) since \(2^a\le 2 N^{1/20}\). Fill the other \(g^3-k\)
columns of \(Z\) with arbitrary distinct available pairs. On all
\(g^3\) pairs use the chosen Walsh rows as phases. Their mutual
products there are zero. On its own positive physical marker site
replace the diagonal \(+1\) by \(\mathrm i\), leaving the other entry
of that pair at \(-1\). This contributes \((\mathrm i-1)e_j\) against
the native panel and finishes all those equations. For two distinct
new rows the two marker changes contribute
\[
           ((\mathrm i-1)+(-\mathrm i-1))W_g(s,s')=-2W_g(s,s').
\]
In particular the marker score depends only on the two groups, even
when the two heads within a group are different.

**Repair between groups.** On the group labels make a graph with an
edge \(s,s'\) where \(W_g(s,s')=-1\). Its diagonal is positive, so it
has no loops. Color its edges in at most \(2g-1\) matchings. For each
matching take the preceding zero-baseline packet on \(g\) group rows,
choosing a conference order \(\lceil g/2\rceil\le u\le2g\). Tensor
its *unswitched* phase matrix with a Walsh matrix of order \(g\) on
the internal labels \(r\). All \(g^2\) rows are now orthogonal on
these \(8ug\) physical pairs. For a designated group edge, make its
negative switch in the internal Walsh column zero only, on every row
of the selected endpoint group. In that column all internal phases
equal one. Thus the change is \(-4\) for every pair of rows across
that edge. Two rows in the switched group undergo the same exchange
there and preserve their product. Other pairs preserve theirs by the
matching calculation. The combined physical marker and switch score
is now \(-2\) for every distinct pair of installed rows: for unlike
groups with negative Walsh entry it is \(2-4\).

Use the equal-weight packets above on the set \(M\) of head and
correction coordinates, with Walsh order \(k\). They add \(2d_{jk}\)
to the zero-packet baseline, with zero imaginary part. Let \(A_0\)
count all the physical pairs used by the marker, matching and
equal-weight packets. The preceding product calculations have
replaced their old contribution \(2A_0\) by \(-2+2d_{jk}\). Thus the
remaining score is \(N-2A_0-2=2T\), independent of the pair. All
three packet sizes are even. Consequently \(T=m-A_0-1\) is even.
Moreover
\[
       A_0\le g^3+(2g-1)8(2g)g+k(a+2a2^a)
             \le 33g^3+o(N),\qquad T\ge N/3
\]
for sufficiently large \(N\).

**Filling the prescribed total.** Two Hadamard orders near \(k\)
need not represent \(T\) at this scale. Instead use the dyadic modulus
\(Q\) for which every positive multiple through \(2N\) is a real
Hadamard order. A Paley conference head gives a quaternary order
\(k\le u_0\le3k\) with \(u_0\equiv2\bmod4\); take a prime
\(1\bmod4\) between \(k\) and \(2k\). Since \(T\) is even, choose
\(0\le j<Q/2\) such that \(T-ju_0\equiv0\bmod Q\). We have
\(ju_0=o(N)\), since \(Q=N^{o(1)}\). Put \(L=Q\lceil k/Q\rceil\),
so \(k\le L\le2k\), and write \(T-ju_0=nL+r\), \(0\le r<L\).
If \(r>0\), take \(n-1\) orders \(L\) and one order \(L+r\);
otherwise take \(n\) orders \(L\). All are admissible multiples of
\(Q\). Together with \(j\) copies of \(u_0\) these orders sum to
\(T\), and their number \(w=n+j\) is \(\gg N/k\).

Use their deleted-column packets to subtract \(2T\) from all remaining
products. There are \(F=b/2-2a2^a\) available physical pairs: the
actual markers are *included* in the \(g^3\) packet and do not cost
any additional pairs. Occupancy is \(A_0+T-w=(N-2)/2-w\le F\),
because \(a/2+2a2^a=o(N/k)\). Any unused pair can keep its original
phase. This proves the assertion for all \(k=g^2\) heads, and hence
for any shorter list by extension with arbitrary heads. The result
still supplies fewer rows than a complete matrix.

The [grouped-marker replay](../tests/test_grouped_active_markers.py) uses
four groups of four at width \(65{,}542\), with repeated sign heads of
length six. It checks the marker products from (2), the common product
after the three group matchings and the distance corrections, and a grid
fill using orders 16, 24 and 30. The final Gram is \(65{,}542 I_{22}\).
