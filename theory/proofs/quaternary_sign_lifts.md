# Lifting imaginary supports to quaternary Hadamard rows

Let \(N\equiv2\bmod4\) and let \(1\le k<N\). Suppose we have
\(k\) mutually orthogonal rows of length \(N\) over
\(\{1,-1,i,-i\}\). By multiplying rows and columns by fourth roots
of unity, make the first row and the first column all ones. Keep
the row and column labels fixed after this normalization. We describe
all square completions that pass the parity conditions imposed by
orthogonality, and give the integer test that selects the exact ones.

The distinction is relevant at every sufficiently large odd index
\(m\). At width \(N=2m\) the joined construction gives
\(m-O(m^{21/40})\) exact quaternary rows. We show below that their
imaginary supports always extend and that each completed support
admits sign assignments passing all the parity checks. Whether an
assignment passes the integer test at every such width remains open.
An exact square would give a real Hadamard matrix of order \(4m\)
by Cohn's doubling.
[Joined rows and Cohn's map](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

## Extending the imaginary supports

Put \(l=N-1\) and \(r=k-1\). Delete the first coordinate and let
\(a_i\in\mathbb F_2^l\) record the imaginary positions of each of the
\(r\) nonfirst rows. A row perpendicular to the first row has equal
numbers of \(i\) and \(-i\), so \(|a_i|\) is even.
For distinct nonfirst rows \(a_i\cdot a_j=1\) in \(\mathbb F_2\).
Indeed, each nonfirst row has \(N/2\) entries with negative sign,
counting both \(-1\) and \(-i\). In the entrywise product of row \(i\)
with the conjugate of row \(j\), multiplying the two signs incurs an
extra minus exactly where \(a_j=1,a_i=0\). The total number of minus
signs in the product has parity \(|a_j|-a_i\cdot a_j\bmod2\).
Orthogonality requires this total to equal \(N/2\), which is odd.
[The support identity for three rows](imaginary_entries_in_quaternary_sources.md#the-imaginary-supports-of-three-rows)

Call a full list of \(l\) support rows *admissible* when all have even
weight and each two distinct rows have binary inner product one. For
their square matrix \(A\), over \(\mathbb F_2\) these conditions say
\[
                 A\mathbf1=0,\qquad AA^{\mathsf T}=I+J .
\]
Here \(J\) is the all-ones matrix of the indicated size. Since \(l\)
is odd, \(I+J\) has rank \(l-1\) and kernel spanned by \(\mathbf1\).
Thus \(A\) has rank \(l-1\). Its only row dependence is the sum of
all its rows: its left kernel is included in that of \(AA^{\mathsf T}\)
and both have dimension one.

**Support-extension criterion.** The prescribed \(r<l\) rows extend
to an admissible matrix exactly when they are linearly independent.
For even \(r\) this holds automatically. For odd \(r\) it suffices to
check that their sum is nonzero.

To prove sufficiency, consider the even-weight space
\(W=\mathbf1^\perp\subset\mathbb F_2^l\). Its dot product is
alternating and nondegenerate, since \(l\) is odd. The \(l\) vectors
\(u_j=\mathbf1+e_j\) have the required inner products and their only
dependence is their total sum. The map taking \(u_j\) to \(a_j\) for
\(1\le j\le r\) preserves inner products on their spans. This map
extends to a symplectic isomorphism of \(W\). Here is a direct
justification. The Gram matrix of any first \(s\) vectors is \(I_s+J_s\);
it is invertible for even \(s\), and for odd \(s\) has kernel spanned by
the all-ones vector. For even \(r\), split off the two nondegenerate
spans and identify their complements by choosing symplectic bases.
Such a basis is obtained by pairing a nonzero vector with one having
dot product one, splitting off the resulting plane, and repeating.
For odd \(r\), first split off the first \(r-1\) vectors. In each
complement the projection of the last vector is nonzero by independence.
Start the two symplectic bases with these projected vectors. The
projections onto the first spans already correspond by their Gram
equations. The resulting isomorphism again agrees on all \(r\) vectors.
Applying it to the remaining \(u_j\) gives the desired rows. The sole
dependence of a full list proves necessity, and the Gram ranks give the
two parity tests for independence.

This argument also counts the labeled support extensions of an
independent prefix. Write \(d=l-1\), and let \(\operatorname{Sp}(h,2)\)
denote the automorphism group of a nondegenerate alternating space of
even dimension \(h\), with the group at \(h=0\) trivial. For even \(r\)
the count is \(|\operatorname{Sp}(d-r,2)|\), since the map on the
nondegenerate prescribed span is fixed. For odd \(r\) put \(h=d-r+1\).
The count is \(|\operatorname{Sp}(h,2)|/(2^h-1)\), since the remaining
isomorphism must carry one prescribed nonzero vector to another.
The basis construction above proves transitivity on nonzero vectors.
Distinct isomorphisms give distinct completed lists because the \(u_j\)
span \(W\).

In the joined prefix each row has a single imaginary entry in a
different head column \(p_j\). Choose a real tail column as the first
column. Multiplying by the conjugates of the entries of the first row
makes that row constant and changes every imaginary mask by
\(e_{p_1}\). At the chosen tail column only real signs remain, so the
row sign changes that make this column positive preserve all masks.
After its deletion the nonfirst masks are \(e_{p_1}+e_{p_j}\),
\(2\le j\le k\). Each has its own pivot \(p_j\), which proves the
independence needed for support extension.

## Signs on a fixed support

Fix an admissible \(A\) extending the prescribed supports. Write the
nonfirst rows and columns of a proposed completion as
\(U_{ij}=(-1)^{X_{ij}}i^{A_{ij}}\). When the first row and column
are restored, their entries in both binary arrays are zero. All
matrix operations in this section are over \(\mathbb F_2\). Define
\[
                 q_i=|a_i|/2\bmod2,\qquad D=XA^{\mathsf T}.
\]
The necessary sign-balance parities are precisely
\[
       X\mathbf1=\mathbf1,\qquad D_{ii}=q_i,\qquad D=D^{\mathsf T}.
\]
In fact, against the first row, the imaginary positions must have
\(|a_i|/2\) negative signs and the real positions \((N-|a_i|)/2\).
Their parities give the diagonal equation and the odd row sum.

For two nonfirst rows let \(d=|a_i+a_j|\) and let \(c\) be the
integer size of their intersection, which is odd. On the \(N-d\)
coordinates with equal support bits, the parity of the negative
signs in row \(i\) times conjugate row \(j\) is
\[
            P=D_{ii}+D_{ij}+D_{ji}+D_{jj}.
\]
Indeed the bare sign exponents \(x_i+x_j\) sum to zero modulo two,
and their sum on the differing coordinates is
\((x_i+x_j)\cdot(a_i+a_j)=P\). On the \(d\) differing coordinates
the extra conjugation sign contributes \(|a_j|-c\), so the parity
of the negative imaginary terms is \(P+1\). The required parities
are \((N-d)/2\equiv q_i+q_j\) and \(d/2\equiv q_i+q_j+1\).
With the diagonal fixed, these equations are equivalent to
\(D_{ij}=D_{ji}\).

Each row of \(D\) sums to zero because \(A^{\mathsf T}\mathbf1=0\).
Conversely each even-weight row of \(D\) has exactly two preimages
under \(x\mapsto xA^{\mathsf T}\). These differ by \(\mathbf1\),
and \(l\) is odd, so exactly one preimage has odd weight. Thus the
off-diagonal part of \(D\) describes a simple graph on the \(l\)
nonfirst row labels, with degree parity \(q_i\) at vertex \(i\).
Its diagonal entries and all signs of \(U\) are determined by the graph.
The sum of the prescribed degree parities is zero. To see this use
\(q(v+w)=q(v)+q(w)+v\cdot w\) for even words,
\(\sum_i a_i=0\), and \(\binom l2\equiv0\bmod2\) since \(l\equiv1\bmod4\).

The \(r\) prescribed sign rows fix the corresponding \(r\) rows of
\(D\), including their edges to every other vertex. They agree on
mutual edges by their exact orthogonality. Let \(s=l-r=N-k\).
Subtract the fixed incident edges from the required degree parity at
each of the \(s\) free vertices. The remaining prescribed parities
have even sum, since the fixed vertex degrees count each fixed-to-fixed
edge twice. Choose the edges among any \(s-1\) free vertices
arbitrarily. Their required parities uniquely determine the edges
to the last free vertex, and the even sum gives its required parity
as well. This proves that each completed support has exactly
\[
                          2^{(s-1)(s-2)/2}
\]
distinct parity-compatible sign completions for \(s\ge1\), including
one at \(s=1\).

### Constructing the next row pool from a prescribed mask

Suppose \(d=N-k\ge2\) rows are missing, and the \(s=k-1\) prescribed
nonfirst masks \(a_i\) are independent. Write \(x_i\) for their sign
bits. Choose an even mask \(b\) independent of these masks with
\(a_i\cdot b=1\) for every \(i\). All possible signs \(x\) of a new
dephased row on \(b\) obey
\[
   x\cdot\mathbf1=1,\qquad x\cdot b=|b|/2\bmod2,\qquad
   x\cdot a_i=x_i\cdot b\quad(1\le i\le s).
\]
The \(s+1\) masks on the left are independent and even, and
\(\mathbf1\) has odd weight. Hence there are exactly \(2^{d-2}\)
sign assignments to test against the actual complex inner products.
The surviving rows give the entire eligible pool with that mask.
[Pool generator and pair-conflict counts](../code/quaternary_row_pools.py) ·
[Exhaustive checks](../tests/test_quaternary_row_pools.py)

There are \(2^{d-1}\) masks before imposing independence of the new
mask. Indeed the \(s\) dot products have independent functionals on
the nondegenerate even-weight space. When \(s\) is even, the Gram
\(I_s+J_s\) is invertible and exactly one candidate is in the span,
namely \(\sum_i a_i\). When \(s\) is odd, their sum is in the radical
of their span. A candidate has dot product one with that sum, so every
candidate lies outside the span. Thus every potentially completable
next row can be tested using
\[
       \big(2^{d-1}-\mathbf1_{\{s\ {\rm even}\}}\big)\,2^{d-2}
\]
normalized parity candidates. This count is for one more row, before
checking exact orthogonality. For an actual square completion all
proper subsets of its nonfirst masks are independent, as proved above.

## The integer test and a support with no lift

For each sign completion, restore both all-positive borders. For any
two rows, including the first row, count the real and imaginary
negative terms in their entrywise ratios. On the equal-support
coordinates count the ones of \(x_i+x_j\). On the differing
coordinates count the ones of \(x_i+x_j+a_j(1-a_i)\), with the
indicated operations taken entrywise modulo two. Write \(d=|a_i+a_j|\)
for the number of differing coordinates. The pair is orthogonal
exactly when the two integer counts are \((N-d)/2\) and \(d/2\),
respectively. Imposing these counts on every pair selects precisely
the quaternary Hadamard completions of the given prefix. Squareness
then gives column orthogonality as well.

The support \(A=I+J\) illustrates the difference between the parity
and integer tests at unbounded orders. Its row weights are \(N-2\),
so \(q_i=0\). Since the rows of \(X\) have odd weight, \(X=J+D\).
The complex submatrix away from the first row and column therefore
has the form \(-I+iS\), where \(S\) is symmetric, zero on the diagonal
and a sign off it. Exact orthogonality with the first row requires
\(S\mathbf1=0\), and the remaining Gram equations require
\(S^2=(N-1)I-J\). Equivalently
\[
                \begin{pmatrix}0&\mathbf1^{\mathsf T}\\
                                \mathbf1&S\end{pmatrix}
\]
is a real symmetric conference matrix of order \(N\). By Belevitch's
theorem this requires \(N-1\) to be a sum of two squares. For example
\(N-1=21u^2\) fails whenever \(u\) is odd, since the exponent of
the prime \(3\) is odd. This rules out the specified support throughout
that sequence. Other supports at the same widths have their own
integer tests. [Brouwer and Haemers, Theorem 10.4.2](https://aeb.win.tue.nl/2WF02/spectra.pdf#page=166)

## Exact enumeration at width six

For \(N=6\), enumerate ordered lists of five nonzero even masks on
five coordinates. Retain a mask at each step if its dot product with
every earlier mask is odd, and retain complete lists with zero sum.
For each list, enumerate graphs with the prescribed degree parities,
recover the unique odd sign rows, and apply the integer test above.
With only the all-positive first row prescribed, the labeled counts are

| Sorted support weights | Support matrices | Parity lifts per support | Exact lifts per support |
| --- | ---: | ---: | ---: |
| \(2,2,2,2,4\) | 600 | 64 | 12 |
| \(4,4,4,4,4\) | 120 | 64 | 12 |

This gives \(8{,}640\) dephased quaternary matrices with fixed labels.
For the particular support \(I+J\), the exact graphs are the twelve
labeled 5-cycles. The enumeration counts matrices before taking any
equivalence relation.

## Sampling all the free signs

Fix \(N\equiv2\pmod4\), \(N\ge6\), an admissible dephased support
\(A\), and any already prescribed orthogonal rows, including the all-ones
first row. Draw uniformly from the compatible sign completions counted
above. Write \(M=N/2\). With just the first row prescribed, the
probability of a full quaternary Hadamard matrix is at most
\[
       2^{M-1}(3/4)^{\lfloor M^2/4\rfloor}.
\]
If \(a=M-\Delta\) rows are prescribed and \(N/4\le a<M\), the
probability of retaining orthogonality even through row \(M\) is at most
\[
       2^\Delta(3/4)^{\Delta(\Delta+1)/2}.
\]
Both bounds are uniform in the admissible support. The following
first-row count explains one source of the loss. To obtain the
stronger displayed bounds we then impose orthogonality to all the
previously exposed rows.

**Balancing against the first row.** Initially prescribe only that row.
For a nonfirst row let \(w\) be its number of imaginary entries and
\(r=N-w\); both are even and at least two. Its sign bits off the
positive first column have two prescribed parities, one on each
kind of entry. Every assignment satisfying them has the same number
of graph completions. The probability of exact balance is therefore
\[
 p_i=\frac{\binom{w}{w/2}\binom{r-1}{r/2}}{2^{N-3}}
    =4\frac{\binom{w}{w/2}}{2^w}\frac{\binom{r}{r/2}}{2^r}
    =O(N^{-1/2}).
\]
The last bound follows from the central binomial coefficient bound
and \(\max(w,r)\ge N/2\).

We can count the graphs satisfying this balance at every vertex.
Order their edges, and let \(Y\) be uniform on those graphs if there
are any. Each star of incident edges is determined by a single
decoded row and has at most \(2^{N-3}p_i\) possible values. By the
entropy chain rule, the sum of all the star entropies is at least
twice the entropy of \(Y\): each edge occurs in two stars, and its
entropy conditional on the previous edges in one star is at least
its entropy conditional on all previous edges. Consequently the
number of graphs is at most \(\prod_i(2^{N-3}p_i)^{1/2}\).
Dividing by \(2^{(N-2)(N-3)/2}\) bounds the probability of all
first-row balances by \(2^{(N-3)/2}\prod_i p_i^{1/2}\).
At \(N=6\) with \(A=I+J\), direct enumeration of the 64 even-degree
graphs gives 48 balancing any specified row against the first,
12 balancing all rows against the first and 12 exact completions.

**Adding a row to \(k\) orthogonal rows.** Temporarily choose the
new signs \(\varepsilon_j\) independently with equal probabilities.
Let \(B\) have as rows the \(k\) previous rows, with each column
multiplied by the conjugate of the new row's base phase \(i^{A_{ij}}\)
(base phase one in the first column). Then \(BB^*=NI_k\).
The event of interest is \(B\varepsilon=0\). Define
\[
                 I(u)=\int_0^1|\cos(2\pi t)|^u\,dt .
\]
We claim \(\Pr(B\varepsilon=0)\le I(N/k)^k\). Fourier inversion and
the triangle inequality bound this probability by the integral of
\(\prod_j|\cos(2\pi c_j\cdot\theta)|\) on the unit torus in \(2k\)
real coordinates, where \(c_j\in\mathbb Z^{2k}\) lists the real
and imaginary parts of column \(j\).

For each \(k\)-subset \(S\) of columns put
\(w_S=|\det B_S|^2/N^k\). Cauchy–Binet gives \(\sum_Sw_S=1\) and
\(\sum_{S\ni j}w_S=k/N\). For the second identity, multiply the
\(j\)-th term of \(BB^*=\sum_j B_jB_j^*\) by \(1+t\) and compare
the coefficient of \(t\) in its determinant: \(\|B_j\|^2=k\).
The integrand is therefore the weighted geometric mean of
\(\prod_{j\in S}|\cos(2\pi c_j\cdot\theta)|^{N/k}\), with weights
\(w_S\). Whenever \(w_S>0\), the columns in \(S\) are complex
linearly independent. Their integer vectors \(c_j\) are real
linearly independent, so the map
\(\theta\mapsto(c_j\cdot\theta\bmod1)_{j\in S}\) takes uniform
torus measure to uniform measure on the \(k\)-torus. Indeed every
nonconstant character still has nonzero frequency on pullback.
Each of these integrals is \(I(N/k)^k\). Weighted Hölder gives the
claim. The use of column ranks and Fourier anti-concentration for
counting real Hadamard matrices is developed by Ferber, Jain and Zhao.
[Ferber, Jain and Zhao, §§1–2](https://doi.org/10.1017/S0963548321000377)

Fixing the first sign positive preserves the independent-sign
probability just computed, by invariance under simultaneous
negation. In the uniform parity graph the next row must additionally
meet the two first-row parity conditions and the \(k-1\) previously
specified incident edge bits. Its sign vector is uniform on the
resulting affine subspace of codimension at most \(k+1\) in the
\(N-1\) free signs. In fact each possible star has the same number
of completions: after removing it the residual graph has a prescribed
degree parity vector of even sum, as in the graph count above.
Hence the probability of adding an exactly orthogonal row, for
each possible history of \(k\) exact rows and \(k<M\), is at most
\(2^{k+1}I(N/k)^k\).

For \(k\le N/4\) use \(I(N/k)\le I(4)=3/8\).
For \(N/4\le k\le M\), Hölder interpolation between \(I(2)=1/2\)
and \(I(4)=3/8\) gives
\(I(u)\le(1/2)(3/4)^{(u-2)/2}\) for \(2\le u\le4\).
The conditional probability is thus at most
\(2(3/4)^{\min(k,M-k)}\) in both ranges. Multiplying over
\(1\le k<M\) proves the first bound, since
\(\sum_{k=1}^{M-1}\min(k,M-k)=\lfloor M^2/4\rfloor\).
Multiplying instead from \(a=M-\Delta\) through \(M-1\) proves
the second.

For the [prescribed-width construction with separated imaginary supports](quaternary_sources_at_odd_indices.md#a-quaternary-prefix-with-separated-imaginary-supports),
the prime interval giving the \(21/40\) exponent has
\(\Delta\asymp N^{21/40}\). Thus the probability of a full completion
of such a prefix under uniform parity-compatible sign choices is at
most \(\exp(-cN^{21/20})\) for an absolute \(c>0\) and sufficiently
large \(N\). Even if a tensor arranges many sections with these
marginals, the union bound multiplies the estimate by the number of
sections. Arbitrary dependence between sections is allowed. The
argument concerns sampling sign choices uniformly conditional on the
support and the prescribed rows. It leaves open how to construct an
exact section by deliberately choosing compatible signs.

## Deciding a sign section at three missing rows

Suppose we have proposed \(N-3\) rows at \(N\equiv2\bmod4\), \(N\ge6\),
including the all-positive first row. Dephase the first column as well.
We can decide all sign choices at once when the imaginary masks, the
parity of each row's total number of minus signs and its pairings with
the retained masks are fixed. This gives a test at exactly the height
where the last three rows are known to complete. The masks and pairings
must still be supplied.

Let \(a_1,\ldots,a_r\), \(r=N-4\), be the nonfirst rows' imaginary masks
with the first column deleted. Check \(a_i\cdot a_i=0\) and
\(a_i\cdot a_j=1\) for \(i\ne j\), all over \(\mathbb F_2\).
Their Gram \(I_r+J_r\) is nonsingular since \(r\) is even. Inside the
nondegenerate even-weight space of dimension \(N-2\), their orthogonal
complement is therefore a nondegenerate plane. Choose a basis \(u,v\)
of it. Then \(u\cdot v=1\). Restore a first coordinate zero on each.
Partition the physical columns into four sets \(C_h\), indexed by
\(h=(u_j,v_j)\in\mathbb F_2^2\). **Each set has odd size.** The
intersection of the supports has odd size, each support has even
size, and the whole width is even.

Write a proposed nonfirst row as \((-1)^{x_i}i^{a_i}\). Freezing
\(x_i\cdot\mathbf1\) and all \(x_i\cdot a_j\) leaves precisely
the four possibilities \(x_i+\alpha_i u+\beta_i v\). Conversely any
choice from these four rows preserves those pairings. In the graph
description above this freezes the submatrix of \(D\) on retained
nonfirst rows and columns. No row from the missing three is needed
to compute the plane. Pin the label \(\delta_i=(\alpha_i,\beta_i)\)
to zero for each row that must stay fixed, including the first.

For base rows \(b_i,b_j\) form the four Gaussian integers
\[
              g_{ij}(h)=\sum_{c\in C_h}b_{ic}\overline{b_{jc}}.
\]
The product of the corrected rows is
\(\sum_h(-1)^{(\delta_i+\delta_j)\cdot h}g_{ij}(h)\). Thus four
integer sums tell us exactly which differences of the two labels
are allowed. Each \(g_{ij}(h)\) is a sum of an odd number of units
and is nonzero modulo \(1+i\). Invertibility of the four-point Walsh
transform shows that at least one difference is forbidden for
**every** pair. For instance, keeping all four labels uniformly
available at each position would already give at least \(1/4\)
conflict per pair of such positions. This calculation also explains
why jointly selecting the labels can beat sampling them independently.

An empty allowed set rejects the section. A singleton or a pair of
allowed labels is an affine subspace of the plane. These constraints,
together with the frozen labels, are binary linear equations. Solve
them together. An allowed triple forbids just one value of
\(\delta_i+\delta_j\). Test an affine solution against these forbidden
values. For a violation, split on the first differing bit: either
the first bit differs, or it agrees and the second differs. Both
branches add linear equations. If the original affine solution space
has dimension \(h\), exhaustive branching tests at most \(2^h\)
assignments, with polynomial work per search node. With no allowed
triples, Gaussian elimination alone decides the section. A rejection
rules out precisely these sign changes; other mask or pairing
assignments constitute other sections.

The implementation returns the corrected rows on success. At width six
all 9,216 decisions in the replay agree with exhaustive label selection,
over representatives of all mask types, all their dephased base sign
assignments and all nonempty fixed-prefix lengths. The width-ten and
width-fourteen checks also include perturbations of known frames.
[Exact selector](../code/quaternary_parity_section.py) ·
[Independent Gram checks](../tests/test_quaternary_parity_section.py) ·
[Finishing three missing rows](quaternary_prefix_completion.md#how-to-add-a-pair)

## Four missing rows and the choice of signs

At every width \(N\equiv2\pmod4\), \(N\ge6\), an orthogonal prefix
of \(N-4\) quaternary rows completes if and only if its dephased
nonfirst support masks have nonzero sum over \(\mathbb F_2\).
If their sum is zero, even one further orthogonal row is impossible.
Indeed, its mask would have dot product one with each of the \(N-5\)
given nonfirst masks. Their number is odd.

For the converse, double the prefix to real sign rows in the paired
coordinates of [Cohn's construction](quaternary_prefix_completion.md#how-to-add-a-pair).
A quaternary entry \(z\) gives a pair of signs \((u,v)\) from
\((1+i)z\), and the partner row has entries \((-v,u)\). Their column
products on this pair are \((-uv,uv)\), with \(uv=1\) for real \(z\)
and \(uv=-1\) for imaginary \(z\). As \(N-4\) is even, the product
of all doubled rows has two equal signs on each pair. That sign is
negative precisely where the sum of the masks is one. The dephased
first column gives a positive pair. A nonzero sum therefore makes the
column products nonconstant. The [eight-row completion theorem](eight_row_completion.md#the-residual-columns)
supplies a real completion. Taking one new real sign row and its
partner gives a fourth-root row, and the [three-row theorem](quaternary_prefix_completion.md#how-to-add-a-pair)
fills the rest.

In particular, an orthogonal prefix of \(N-4\) rows on any prescribed
admissible support suffices to prove existence at that width. Its masks
belong to a proper subset of the full list, so they are independent.
The final four rows may use a different extension of those masks.
At width six, fixing the first row and column to ones leaves 100
possible orthogonal second rows. Direct enumeration of the remaining
fourth-root words gives 90 completable pairs and ten with no third
row. The ten have zero imaginary mask.

### How many candidate signs can carry the probability?

Fix a full admissible support and a dephased orthogonal prefix containing
the first row. Give each of several further row positions an independent
distribution on sign words with its designated mask, all perpendicular
to the prefix. Suppose that for each position the sum, over the other
positions, of the probabilities of a nonorthogonal pair is at most
\(1/4\). If the total number of prescribed and sampled rows is
\(N-d\), with \(d=3\) or \(4\), then **each distribution puts at
least half its mass on at most \(2^{d-1}\) dephased words**. In
particular, a uniform list of distinct words has size at most eight
for \(d=3\) and sixteen for \(d=4\).

To see this, fix a candidate position \(i\) and condition on mutual
orthogonality of the choices at all other positions. The
[independent row selection bound](sections_of_sign_tensors.md#when-a-row-dependent-section-works)
shows that the conditional probability of extending this selection
by the independent draw at \(i\) is at least \(1/2\). Thus some
orthogonal choice of the other positions is compatible with at
least half the law at \(i\). It fixes \(r=N-d-2\) nonfirst rows.
Their pairwise parity equations specify the dot products of the
missing sign vector \(x_i\) with each of their masks. Its diagonal
parity specifies its dot product with its own mask, and its sign sum
is odd. The \(r+1\) masks are independent members of the admissible
list. The all-ones vector is independent of them because it has odd
weight. This leaves at most \(2^{N-1-(r+2)}=2^{d-1}\) choices.

## Moving between sign assignments

With the support fixed, all the sign assignments satisfying the
parities and agreeing on the prescribed rows can be reached from one
another by changing triples of free rows. For a triple \(i,j,k\), put
\(c=(u_i u_j u_k)^2\), taking products entry by entry. Replace each
of these three rows \(u_s\) by \(c\overline{u_s}\). The three mutual
inner products are conjugated, and every comparison between two
untouched rows stays the same. Only pairs crossing the triple can
gain or lose orthogonality.

The new sign vector at \(i\) is \(x_i+a_j+a_k\) with its original
mask. Its row in \(D=XA^{\mathsf T}\) changes at exactly the entries
\(j,k\), by the Gram identity for \(A\). The same calculation on the
other two rows shows that the switch toggles precisely the three
edges of a triangle. This preserves each degree parity. Conversely,
the difference of two admissible graphs with the same prescribed
rows is a graph of even degrees on the free vertices. Fix any one
of them as pivot. For each difference edge away from the pivot,
toggle the triangle it forms with the pivot. Only edges at the
pivot could then remain, and even degrees force all of them to
vanish. The uniqueness of the sign assignment for its graph gives
the claimed connectivity. At width six on the support \(I+J\), these
switches cover respectively 64, eight and two assignments when zero,
one or two additional nonfirst rows of a reference assignment are
held fixed. Reaching an exact Gram matrix still depends on the
support and on how moves are chosen.
