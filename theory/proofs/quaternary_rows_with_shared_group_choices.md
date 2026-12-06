# Independent row samples with an exact pair-conflict probability

Write \(N=2m\), where \(m\) is odd. Fix \(0<\epsilon\le1/4\).
At every sufficiently large such width there is a fixed quaternary
frame of at least \((1/2-\epsilon)N\) rows and a further
\(k\asymp\epsilon^2N\) individually selectable row positions. Each
position has a different family of \(5k\) distinct rows perpendicular
to the fixed frame. Draw one row independently and uniformly at each
position. **Each pair conflicts with probability exactly \(1/(5k)\).**
Repeatedly redrawing both members of any conflicting pair takes fewer
than \(k/6\) pair redraws in expectation and terminates almost surely.
The selected rows then extend to a larger frame by a deterministic step.

The same statement holds with **at least \((1-\epsilon)N\) fixed rows**
at all but \(O_{\epsilon,E}(H/(\log H)^E)\) of the indicated widths
in any interval of length \(H\), uniformly in its starting point, for
each fixed \(E>0\). One can also let the tolerance shrink. At every
sufficiently large width take \(\epsilon=(\log N)^{-A}\), for any
fixed \(A>0\). In the interval statement take
\(\epsilon=(\log H)^{-A}\). The constants in the exceptional count
then depend on \(A,E\). In both statements, allowing a second index
in each sample gives \(\asymp\epsilon N\) distinct words per position
with the same conflict probability.

## Why a conflict is exactly a repeated label

Use the [paired group construction](quaternary_scalar_group_frames.md#transferring-a-rectangular-quaternary-frame)
at real width \(n=2N=\ell G+M\), where \(d=G-M>0\).
It has \(G/2\) pairs of groups. Fix signed bases once and give each
pair a label \(g\). Its \(\ell\) bulk rows after complex compression
are \(b_{g,j}\), \(1\le j\le\ell\). Their Gram is
\[
 b_{g,j}b_{g',j'}^*=
 \mathbf 1_{g=g'}\bigl(N\mathbf 1_{j=j'}-M/2\bigr).
\]
This follows by dividing the real bulk Gram by two in paired coordinates.
Equivalently, appending the same donor row of squared norm \(M/2\) to
all \(\ell\) rows of a label restores the diagonal Gram \(NI\).

Take \(s\) mutually perpendicular fourth-root words \(u_i\) of length
\(M/2\), and put \(k=\lfloor d/8\rfloor\). The parameters below ensure
\(s\ge k\). Use \(s-k\) different labels for the first \(s-k\) donors,
fixing all their \(\ell(s-k)\) descendants. There remain at least
\[
            G/2-(s-k)\ \ge\ d/2+k\ \ge\ 5k
\]
unused labels. Choose the same \(5k\) available labels for each of the
remaining donors. At position \(i\) draw a label \(g_i\) and append
the candidate \((b_{g_i,1},u_i)\). These candidates are orthogonal to
every fixed row. For two different donors, distinct labels give inner
product zero and equal labels give \(N-M/2>0\). Different alternatives
for the same donor have inner product \(M/2\) and are distinct even
up to phase, because they share a nonempty unchanged tail.

One may additionally draw \(j_i\) uniformly from \(1,\ldots,\ell\),
independently at every position. When two different donors choose the
same label but different indices, their inner product is \(-M/2\).
Thus the label alone decides conflicts in the larger family of \(5k\ell\)
words. After resolving them, use all \(\ell\) descendants at each
selected label. This yields \(\ell s\) perpendicular rows in total
and includes the independently sampled rows. Given distinct labels,
the other descendants are determined; they do not require further draws.

The argument also preserves independent choices already available at
the input. Suppose its \(s\) rows are static and that it has further
row blocks for which every choice extends the same frame. Give those
further donors their own fixed labels before drawing any of the
\(k\) labels. The input has at most \(M/2\) rows including all those
blocks, so the lower bound \(d/2+k\) for the available labels still
holds. Every pair of donors in an admissible tuple is perpendicular.
The same collision test therefore works for every combination of
earlier block choices, independently of the new samples. Each earlier
row lifts to \(\ell\) rows sharing its choice, and keeping a single
descendant preserves its distinct alternatives in the tail. In
particular one can retain the additional rows introduced, separately
from the original donor rows, by the [multiscale quaternion construction](independent_quaternion_extensions_across_scales.md).

## How many redraws are needed?

For \(K=5k\) available labels let \(C\) count unordered pairs with a
repeated label. Initially \(\mathbb EC=\binom{k}{2}/K\). Pick any
conflicting pair using the current assignments, remove it and redraw
its two labels independently. Removal destroys at least one collision.
The two new labels have \(2(k-2)\) opportunities to hit labels of
other donors, and one opportunity to match each other. The expected
number of new collisions is exactly \((2k-3)/K\). Summing this drift
up to the stopping time truncated after \(b\) redraws and then letting
\(b\) tend to infinity gives
\[
        \mathbb E T\le \frac{\binom{k}{2}}{K-2k+3}<\frac{k}{6}.
\]
In particular each row has expected conflicts \((k-1)/(5k)<1/4\).
This verifies the [row-selection hypothesis](sections_of_sign_tensors.md)
with genuine independent draws. In implementation the labels can also
be sampled without replacement to obtain a valid assignment directly.
The distinction matters: the probability *all initial independent
draws* avoid a collision is \((K)_k/K^k\), which tends to zero.

There is also a running-time guarantee from an arbitrary initial
assignment. Call a redraw good if both its labels are different and
both were vacant just after removing the colliding pair. Its
conditional probability is at least
\((1-(k-2)/K)(1-(k-1)/K)\ge16/25\). A good redraw increases
the number of occupied labels by at least one, and any other redraw
decreases it by at most one. Consequently, survival past \(b\)
redraws requires fewer than \((k+b)/2\) good draws by time \(b\).
The conditional lower bound couples the good draws from below with
independent Bernoulli trials of parameter \(16/25\), continuing the
trials after stopping if needed. For \(b\ge8k\), Hoeffding's inequality
therefore gives \(\Pr(T>b)\le\exp(-b/100)\), since
\(16/25-9/16=31/400\). This high-probability bound concerns the
specified rows of the rectangular construction.

## Choosing the widths

Use \(t\) equal to the least power of two at least \(16/\epsilon\),
\(\ell=t-1\), and \(\delta=1/(16t^2)\). Work first on a cell of real
widths \(X\le n\le(1+\delta/4)X\), with \(t\) fixed on the cell
and bounded by a fixed power of \(\log X\) up to a constant. Choose a
power of two \(g\asymp \sqrt X\,t^2\log X\). There is a prime
\(p\equiv3\bmod4\) such that \(h=p+1\) satisfies
\[
               (1+\delta)X\le tgh\le(1+3\delta/2)X.
\]
Indeed the proposed \(p\)-interval has location
\(\asymp\sqrt X/(t^3\log X)\) and length comparable to \(\delta\)
times that location. It contains an interval of length equal to
the \(3/4\)-power of its right endpoint for large \(X\). The prime
estimate in the fixed progression modulo four applies uniformly here.
[Prime number theorem in short progressions, equation (1.2) and the following paragraph](https://arxiv.org/pdf/1707.05437#page=2)

Put \(G=gh,\ d=tG-n,\ M=G-d\). Then
\(\delta n/2\le d\le2\delta n\). To realize the grouped bulk, choose
\[
           a=\lfloor n/(th)\rfloor,\qquad
           c=(n-tah)/4,\qquad b=g-a-c .
\]
The width \(n\) is divisible by four. Thus \(c\) is an integer,
\(0\le c<th/4\), and \(g-a\gg\delta g\). Since
\(th/(\delta g)\ll X/(\delta g^2)=o(1)\), all weights are nonnegative.
They give the [paired dyadic design](quaternary_scalar_group_frames.md#a-signed-pairing-for-every-design-type)
and the required bulk, with the symmetric Walsh matrix at order \(t\).
Since \(8\mid G\), the input \(M\equiv n\pmod8\) is again a real
width \(4\bmod8\). In particular \(M/2\) is a valid complex width.

Write \(2s/M\ge \rho-\epsilon/8\) for the input height, where
\(\rho=1/2\) or \(1\). The fixed output occupies the proportion
\[
 \frac{\ell(s-k)}{N}\ge
 (\rho-\epsilon/8)(1-1/t)(1-\ell d/n)-\frac{2\ell k}{n}
 \ \ge\ \rho-\epsilon .
\]
The product is \(\ell M/n\), and the last inequality uses
\(d/n\le1/(8t^2)\) and \(t\ge16/\epsilon\).
These bounds give \(k\asymp\epsilon^2N\), \(5k\ell\asymp\epsilon N\),
and \(k<s\) at all sufficiently large widths.

For a prescribed \(N\) take \(X=2N\). At the resulting input width
\(M/2\asymp N/t\), the [pointwise conference construction](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)
supplies \(\rho=1/2\) with a power saving in the fractional loss, hence
with loss at most \(\epsilon/8\) in the stated regimes.

For a complex width interval of length \(H\), keep \(t\) fixed
throughout. Discard widths below \(\sqrt H\) and split the corresponding
real interval into cells as above, clipping the last cell to the endpoint.
This takes \(O(1+\delta^{-1}\log(2H))\) cells: the ratio of the largest
to the smallest remaining width is \(O(1+\sqrt H)\), even if the
original interval starts very far from zero. Discard cell intersections
of real length less than \(\sqrt H\). Together these discards cost
\(O_A(\sqrt H(\log H)^{2A+1})\) in the shrinking-tolerance case
and \(O_\epsilon(\sqrt H\log H)\) for fixed tolerance.
On a remaining cell \(N\mapsto M/2=N-\ell gh/2\) is a translation
by a fixed multiple of four. Apply the [uniform near-full frame theorem](quaternary_scalar_group_frames.md)
on this translated interval of length \(H'\ge\sqrt H/2\).
Its logarithm is comparable to \(\log H\), and the height exponent
can be chosen larger than \(A\). Taking the exception exponent \(E\)
and summing the lengths of the cells gives \(O_{A,E}(H/(\log H)^E)\)
exceptions (with constants depending on \(\epsilon,E\) for fixed
tolerance). This proves the near-full assertion.

## Distance to square completion

The shared pool supplies many alternatives without using a separate
group for every possible word. It changes which bulk rows are attached
to a donor. It does not increase the grouped transfer's maximum
\(\ell s\) output rows. Even a full donor leaves
\[
                    N-\ell M/2=(M+\ell d)/2
\]
rows uncovered. In particular our repair does not reach \(N-3\).
The [physical contrast equations](quaternary_group_contrasts.md) count
how many additional rows must vary inside groups. An [exact parity
test](group_scores_mod_eight.md) also identifies specific placements
where no further real sign row exists.

There is a reason to fix or narrow the sampled pools before searching
for the final rows. Suppose a uniform pool of \(B\) of our alternatives
remains in a larger independent sampling scheme meeting the same
\(1/4\) hypothesis at every position. Every subset of these \(B\)
words is linearly independent. Indeed the bulk Gram on an entire
group is \(NI_\ell-(M/2)J_\ell\), with least eigenvalue
\(N-\ell M/2>0\), and different groups have zero bulk cross Gram.
If the larger scheme reaches height \(N-e\), the [selection probability
inequality](sections_of_sign_tensors.md) gives a compatible choice
at the other \(N-e-1\) rows which accepts at least half the uniform
mass of this pool. The perpendicular complement of those rows has
dimension \(e+1\), so \(B\le 2(e+1)\). Reaching the three-row
completion stage while retaining a uniform pool of these linearly
independent candidates would require \(B\le8\).

There is a numerical limit to getting more independent donor positions
from this argument while keeping \((1-\epsilon)N\) rows fixed. Since
\(\ell(s-k)\le N(1-1/t)-\ell k\), the parameters necessarily obey
\[
      \frac{k}{N}\le \frac{y(\epsilon-y)}{1-y}
              \le (1-\sqrt{1-\epsilon})^2,\qquad y=1/t .
\]
The second inequality follows by maximizing the displayed rational
function over \(0\le y\le\epsilon\). Thus the \(\epsilon^2N\) scale
for independently placed donors has the correct power of \(\epsilon\)
for this construction. Filling the outstanding rows calls for words
outside this placement of the same donor frame.

The collision condition also explains the need for spare labels. For
independent label laws \(p_i\) on \(L\) available labels, put
\(b_g=\sum_i p_i(g)\). The sum of the expected conflicts over all
positions is exactly \(\sum_g b_g^2-\sum_i\sum_g p_i(g)^2\).
If each position has at most \(1/4\) expected conflicts and all its
atoms have probability at most \(1/B\), Cauchy–Schwarz gives
\(k/L\le1/4+1/B\). Thus broad independent label laws need close to
four labels per position, even when the different positions use
different, overlapping subsets. The five used above also give a
strict margin in the running-time bound.

For a finite replay at complex width 234, a full 42-row donor leaves
111 rows fixed and five variable positions. Of the 6,250 pairs of
candidates from distinct positions at the same inner index, exactly
250 conflict. Their inner product is 192. Distinct labels yield 126
rows after appending all descendants. [Exact Gram and collision checks](../tests/test_quaternary_group_assignments.py) ·
[Row construction and pair-redraw sampler](../code/quaternary_group_assignments.py)

## Choosing distinct labels with additional exclusions

One can use just \(k\) labels for the \(k\) variable donors while
preserving the full height \(\ell s\). Fix any \(k\) unused labels.
An experiment can exclude particular donor-label assignments, for
instance to keep a group reserved for another operation. If no donor
loses more than \(a\) labels and no label is excluded by more than
\(b\) donors, then \(a+b\le k\) suffices. Indeed a nonempty set of
at most \(k-a\) donors has at least that set's size in neighbors.
A larger set has more than \(b\) donors and hence has every label
as a neighbor. Hall's theorem gives an assignment by ordinary
bipartite matching. This includes losing half the assignments at
every donor and label when \(k\) is even. At the every-width and
translated-interval heights above this applies to the same
\(k\asymp\epsilon^2N\) positions.

There is also a polynomial expected-time test for exclusions that
involve *two* donors. For the general test let \(q\ge2\) be the
number of labels. Use up to \(q\) positions and pad to \(q\) with
dummy positions that have no constraints. A cell \((i,j)\) means
position \(i\) uses label \(j\). Mark the unavailable cells and the
forbidden pairs of available cells with distinct positions and labels.
A forbidden pair may be imposed by the experiment or by a nonzero
inner product. Let \(H_v,F_v\) count, respectively, the marked cells
and forbidden pairs incident to one position or label \(v\). If some
\(\theta>0\) satisfies, at every \(v\),
\[
  \frac{e^{2\theta}H_v}{q}+
  \frac{e^{4\theta}F_v}{q(q-1)}\le\theta,                         \tag{1}
\]
the permutation swapping algorithm finds a selection avoiding all the
exclusions. With no missing cells, \(\theta=1/4\) permits
\(F_v\le q(q-1)/(4e)\) at every position and label. Thus at the
grouped widths one may take \(q=k\) and keep every descendant,
even with these additional pair exclusions on donor placements.
The construction still uses the original \(s\) donor rows.

For the proof, in a uniform permutation a specified cell has
probability \(1/q\), and a specified pair of disjoint cells has
probability \(1/[q(q-1)]\). For an event \(B\) specifying \(j=1\)
or \(2\) cells put \(\mu_B=e^{2j\theta}\Pr(B)\) and
\(x_B=\mu_B/(1+\mu_B)\). Its inclusive dependency neighborhood is
covered by the \(2j\) positions and labels that it uses. By (1) the
sum of \(\mu\) over this neighborhood is at most \(2j\theta\), so
the product of \(1+\mu\) is at most \(e^{2j\theta}\). This is the
permutation local lemma with parameters \(x_B\). The expected number
of swaps of bad events is at most \(\sum_B\mu_B\le q\theta\), by
summing the loads over positions. The same theorem bounds the
probability that a particular cell belongs to the final assignment
by \(e^{2\theta}/q\), since its neighborhood uses only two resources.
These statements use the explicit event list and exact tests of
the affected exclusions. [Harris and Srinivasan, Theorem 6.1 and Proposition 6.3](https://theoryofcomputing.org/articles/v013a017/v013a017.pdf#page=19)

When trying to use assignments all the way to a square, the number
of *different projective words* represented by the same candidate
table matters. With two prescribed donor labels the terminal
three-row theorem gives a quantitative restriction on (1).
[Terminal obstruction for two physical donor labels](quaternary_donor_column_pools.md#how-many-extra-conflicts-do-two-donor-labels-leave)
