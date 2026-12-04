# A sharp stopping rule from counting nonorthogonal pairs

Let \(X\) be any real square sign matrix of order \(n\). Write \(e_r\)
and \(e_c\) for the numbers of unordered, distinct nonorthogonal row
pairs and column pairs, respectively. At every failure one has
\[
                        e_r e_c\ \ge\ n^2/4,
       \qquad          e_r+e_c\ \ge\ n.                         \tag{1}
\]
The only alternative is \(XX^T=X^TX=nI\). No source, symmetry,
congruence, or margin assumption enters (1).

## Proof

Let \(c\) be the number of columns with a nonorthogonal partner and
\(r\) the corresponding row count. If either vanishes, the square
matrix is Hadamard. Otherwise let \(x_j\) be the columns having no
nonorthogonal partner, indexed by \(j\in J\). They have squared
norm \(n\), and
\[
         P=I-\frac1n\sum_{j\in J}x_jx_j^T
\]
is the orthogonal projector onto their joint perpendicular space.
Every diagonal entry of \(P\) equals \(1-|J|/n=c/n\) because the
entries of \(X\) are signs. Thus every \(v\) in this space satisfies
\[
       |v_i|^2=|\langle Pe_i,v\rangle|^2\le (c/n)\|v\|_2^2.
\]
A nonzero such vector must have at least \(n/c\) nonzero coordinates.

Set \(D=XX^T-nI\). A good column \(x_j\) satisfies
\(X^T x_j=n e_j\) and therefore \(Dx_j=0\).
Every column \(De_i\) is perpendicular to the good columns.
For a bad row \(i\) it is nonzero, and its support size is exactly
the number of nonorthogonal partners of row \(i\), since \(D_{ii}=0\).
Each of the \(r\) bad rows therefore has at least \(\lceil n/c\rceil\)
partners. Interchanging rows and columns gives
\[
               2e_r\ge r\lceil n/c\rceil,\qquad
               2e_c\ge c\lceil n/r\rceil .
\]
Multiplication proves the product bound, and the arithmetic-geometric
mean inequality proves the sum bound. The [perfect-matching examples](theta_determinant_gap.md#sharp-examples-in-the-finite-field-source)
at orders \(16\cdot 2^a\) have exactly \(n/2\) nonorthogonal pairs
on each axis. Both constants in (1) are sharp even in the dephased
finite-field source.

For a source in which every off-diagonal inner product on both axes
is divisible by \(q\), the two squared Frobenius defects are equal.
Write their common value as \(F\). Since
\(F\ge 2q^2\max(e_r,e_c)\), every failure satisfies \(F\ge q^2 n\).
The [equality analysis](gram_pair_equality.md) gives a further improvement
for the fixed-margin binary energy of the original design problem.
At \(n=4m\ge12\), either \(E=0\) or \(E\ge4m+4\).

## A one-pair target for a distribution on full sign matrices

Sample \(X\) by any law. Independently choose rows or columns with
equal probability, then an unordered pair of distinct labels
uniformly. Write \(p_n\) for the chance its ordinary inner product
is nonzero. Since \(p_n=\mathbb E(e_r+e_c)/(n(n-1))\), (1) gives
\[
            \Pr(XX^T=nI)\ \ge\ 1-(n-1)p_n.                      \tag{2}
\]
Thus \(p_n<1/(n-1)\) at a specified order proves existence.
A uniform estimate \((n-1)p_n\le1-\delta\) at all sufficiently
large multiples of four gives success probability at least \(\delta\)
at each order. The estimate \(p_n=o(1/n)\) gives success probability
tending to one. Mixtures of the matching failures with Hadamard
matrices at their known orders attain equality in (2).

There is a different criterion starting from odd integer squares available
at every sufficiently large admissible order. For the random Paley rows
and columns in that construction, an upper estimate $p_n=o(1)$ on
their pair failure would give success probability tending to one.
Independent verified draws then produce an ordinary sign sampler
meeting (2). The upper estimate for those odd squares remains open.
[All-order integer sampler and its pair test](paley_pair_sampler.md)

If the sampler has different row and column failure probabilities
\(p_r,p_c\), the product bound in (1) also gives
\[
  \Pr(XX^T\ne nI)\le \frac{2}{n}\mathbb E\sqrt{e_r e_c}
                 \le (n-1)\sqrt{p_rp_c}.
\]
The second inequality is Cauchy–Schwarz under the same matrix law
on both axes. Thus when one axis has fewer failures, a bound on the
geometric mean can suffice even if the arithmetic mean exceeds
\(1/(n-1)\).

### The geometric-mean boundary at orders \(n\equiv4\bmod8\)

At these orders a law with \((n-1)\sqrt{p_rp_c}\le1\) and
\(p_r\ne p_c\) suffices for existence. Suppose every draw fails.
The product inequality and Cauchy–Schwarz above would both be
equalities. Every draw would have \(e_re_c=n^2/4\) and the same
ratio \(e_r/e_c=p_r/p_c\ne1\). The
[equality classification](gram_pair_equality.md#the-equality-structure)
gives \(n=Mdf\), with \(d,f\) each one or even. For \(4\mid M\)
this forces \(d=f=1\), giving equal counts. The remaining case
\(M=2\) admits the [explicit block repair](gram_pair_equality.md#repair-by-substituting-a-smaller-ordinary-matrix).

There is a probability bound for sampling followed by that repair.
Write \(a=(n-1)p_r\), \(b=(n-1)p_c\), and \(t=\sqrt{b/a}\) when
\(a,b>0\). If either vanishes the input is already Hadamard almost surely.
On a failure to recover, the pair-product equality has \(e_r=e_c=n/2\),
or \(4e_re_c\ge n^2+4\) by integrality. The score
\(t e_r/n+e_c/(tn)\) has mean \(\sqrt{ab}\). Its value on such a
failure is at least
\[
  M_t=\min\!\left\{\frac{t+t^{-1}}2,\sqrt{1+4/n^2}\right\}.
\]
Hence the probability of recovering a matrix is at least
\(1-\sqrt{ab}/M_t\). At \(ab\le1\), a ratio \(a/b\) bounded away
from one gives a lower bound of order \(n^{-2}\) even at the boundary.

If every draw has a row perpendicular to all other rows and a column
perpendicular to all other columns, there is a quantitative gain,
including when \(p_r=p_c\). This hypothesis holds for normalized
fixed-margin squares. Every imperfect draw then satisfies
\[
       4 e_r e_c\ge n(n+2),\qquad
       \Pr(X\text{ is Hadamard})\ge
       1-\frac{(n-1)\sqrt{p_rp_c}}{\sqrt{1+2/n}},
\]
where the probability inequality concerns the full law. In particular
the old non-strict threshold gives success probability at least
\(1-(1+2/n)^{-1/2}\) per draw.

To see the gain, retain the active-label counts \(r,c\) from the first
proof. For an active row \(i\), the vector \(v=De_i\) has support size
\(k_i\) and is perpendicular to a clean sign column. Multiply its
coordinates by that column's signs. The positive and negative parts
now have the same mass, at most \(\lfloor k_i/2\rfloor\|v\|_\infty\),
because one part has at most \(\lfloor k_i/2\rfloor\) entries.
Consequently \(\|v\|_2^2\le2\lfloor k_i/2\rfloor\|v\|_\infty^2\).
Combining this with the projector bound \(\|v\|_\infty^2\le(c/n)\|v\|_2^2\)
shows that \(k_i\ge d=2\lceil n/(2c)\rceil\). The corresponding
column degree is at least \(f=2\lceil n/(2r)\rceil\).
Hence \(4e_re_c\ge (cd)(rf)\). Both factors on the right are even
and at least \(n\). If \(4e_re_c<n(n+2)\), then \(cd=rf=n\).

Transpose if necessary so that \(r\ge c\). If \(2e_c>cf\), the
difference is at least two by parity, and
\(4e_re_c\ge rd(cf+2)=n^2+2nr/c\ge n(n+2)\). Thus every active
column has degree exactly \(f=n/r\). Equality in the projector
bound on that axis makes its graph a disjoint union of \(K_{f,f}\)'s,
by the [one-axis argument](gram_pair_equality.md#the-equality-structure):
the neighborhoods attaining equality are equal or disjoint and pair
off. Thus \(c=2bf\) for some integer \(b\). Now \(n=cd=2bfd\) is
divisible by eight, since \(d,f\) are even. This is the contradiction
that proves the stronger product bound.

### Products and uniform bounds

There is an exact transfer of the mixed estimate between orders.
If \(X\) is drawn at order \(a\) and \(H\) is an ordinary Hadamard
matrix of order \(b\), the product sampler satisfies
\[
                   (ab-1)p_{ab}=(a-1)p_a .
\]
Indeed an ordered pair of tensor rows has nonzero inner product
precisely when both factor inner products are nonzero. Counting the
diagonal gives \(ab+2e_r(X\otimes H)=b(a+2e_r(X))\).
The same identity holds for columns. More generally, replacing \(H\)
by any sign square \(Y\) changes the right side of the row count to
\((a+2e_r(X))(b+2e_r(Y))\). Thus a strict estimate at one order
transfers to every product with a Hadamard order, with exactly the
same normalized probability. This transfer alone supplies no bound
at orders outside those products.

There is also a restriction on transferring the estimate between nearby
orders. Couple any two sampler outputs at orders \(a\) and \(a+k\),
where \(k>0\). Match the smaller square to any \(a\)-square submatrix
of the larger one, allowing permutations and sign switches first.
Let \(L_r,L_c\) count the matched rows and columns that agree on all
\(a\) matched coordinates. Write \(S_j=e_r+e_c\) at order \(j\). Then
\[
 \mathbb E(L_r+L_c)\le
 k+\sqrt{k^2+4k\,\mathbb E(S_a+S_{a+k})}.
\]
In particular if both normalized mixed failure probabilities are
bounded and \(k=o(a)\), only \(O(\sqrt{ak})\) matched rows and
columns in total can remain unchanged in expectation.

Indeed, for the \(s=L_r\) untouched rows record their signs on the
\(k\) additional columns as an \(s\times k\) matrix \(V\). Its Gram
has trace \(sk\) and rank at most \(k\), so the sum of its squared
entries is at least \(s^2k\). The diagonal contributes \(sk^2\)
and each off-diagonal square is at most \(k^2\). Hence at least
\(s(s-k)/(2k)\) unordered pairs have nonzero inner product on
the new columns. Each such pair fails at one of the two orders,
because the two full inner products differ by this quantity.
Sum the row and column inequalities and use
\(L_r^2+L_c^2\ge(L_r+L_c)^2/2\), then Jensen's inequality.
This argument allows the matching and every edit to depend on both
draws. For an exact starting Hadamard matrix there is a stronger
bound on the [number of individual signs that must change](cropped_core.md#how-many-core-entries-must-change-to-obtain-few-failed-pairs).

At every sufficiently large multiple of four, a nonsingular square
can have \(p_n=O((\log n)^{10}/n)\) while any postprocessing that
brings its mixed probability down to \(O(1/n)\) requires at least
\((1/2-o(1))n^2\) entry changes in expectation.
[Edit bound and proof](crt_pair_rank.md#how-many-entries-must-change-to-reach-the-pair-threshold)

The strict threshold on rows alone holds at a positive proportion
of admissible lengths in every sufficiently large fixed-ratio
interval. At those lengths a partial Hadamard matrix has \(n-w\)
rows with \(w\le n^{7/8+o(1)}\). Duplicating \(w\) different rows
gives exactly \(e_r=w\), hence \(p_r=2w/(n(n-1))\). For this same
square (1) gives \(e_c\ge n^2/(4w)\). Its mixed probability stays
above the threshold even as its row probability falls below it by
a growing factor. [Density and construction](scalar_group_interval.md)

For every fixed \(A>0\), one can take \(w\le n/(\log n)^A\)
at all but \(O_A(X/(\log X)^{2/5})\) admissible lengths in
\([X,2X]\). The same pair count therefore crosses the row threshold
at a set of lengths of relative density one.
[Almost-everywhere theorem](scalar_group_density_one.md)

One can average over label permutations, transposition and dephasing
without changing (2). Under this symmetrized law it suffices to bound
the failure probability for one specified pair of row labels. For the
binary theta source at odd parameter the test is whether the isometry
sends the corresponding root to a binary word of weight exactly \(n/2\).
At even parameter it is the same weight test on the image of the
difference of the two labels under the source map.
[Odd source](normalized_theta_kernels.md) · [Even source](theta_even_source.md)

This also gives a direct screening test on any individual candidate.
Sample \(n-1\) independent axis-and-pair choices as above, with
replacement. A failure passes all checks with probability at most
\((1-1/(n-1))^{n-1}\le e^{-1}\) for \(n>2\). A Hadamard matrix
always passes. A successful random screen still requires exact verification.

At every sufficiently large multiple of four, a symmetric sign square
of rank \(n-o(n)\) has
\(p_n=O((\log n)^{5/2}\log\log n/(n\sqrt{\log\log\log n}))\).
Whenever the regular principal block used for this bound has a
nonempty border, including every \(64\nmid n\) in this range, the
adjoining rectangle forces a matching lower bound for every filling
around that block. At multiples of \(16\)
one can achieve \(p_n\le(\log n)^{2+o(1)}/n\) with rank \(n-o(n)\).
[All-order estimate](crt_auxiliary_fourier_planes.md) ·
[Original transfer](crt_pair_transfer.md) ·
[Shared spatial coordinate](crt_shared_klein_rectangles.md)

For \(64\nmid n\), keeping this core fixes enough singular values to
exclude a Hadamard completion whatever signs are chosen at the border.
Any repair must alter entries in \(n/2-o(n)\) or more of its rows.
[Rank test for arbitrary borders](crt_core_completion.md)

A full-rank version on sufficiently large multiples of \(2^{28}\)
has \(p_r,p_c=O((\log n)^3(\log\log n)^7/n)\).
[Full-rank rectangular construction](crt_invertible_private_rectangles.md)

A [nonsingular symmetric construction](crt_flat_pair_bound.md) gives
\(p_n=O((\log n)^5/(n\log\log n))\) and an \(o(n)\) upper bound on
every off-diagonal inner product in the same matrix. The strict
estimate in (2) remains open. The earlier [weighted construction](weighted_pair_probability.md) gives
\(p_n=O(n^{-69/100})\) unconditionally at all sufficiently large
multiples of four. The [earlier block construction](sparse_gram_blocks.md)
gives \(O(n^{-2/3})\). At orders \(n\equiv4\pmod8\), every choice
inside that [specific construction](sparse_gram_blocks_optimum.md)
has \(p_n=\Omega(n^{-2/3})\). The missing estimate in (2) is for a
different law on the unrestricted source. Reweighting the known block
matrices cannot supply it.

With an all-positive row and column and every other row and column
balanced, a single square at each sufficiently large multiple of four
has \(p_n=O(n^{-2/3})\), rank \(n-o(n)\), and maximum absolute
off-diagonal inner product \(o(n)\) on both axes.
[Exact design margins and pair counts](flat_fixed_margin_pairs.md)

For every sufficiently large order divisible by eight, the
[binary-pair construction](even_pair_repetition.md) gives
\(p_n=O(n^{-5/6})\). At orders congruent to eight modulo sixteen,
three same-time partners necessarily fail for each label. The
[four-phase construction](quarter_phase_pair_probability.md) removes
those failures, but its other displacements give
\(p_n=\Theta(n^{-3/4})\).

## Drawing two independent sign words

There is also a sufficient test on a law \(\mu\) for a single sign
word of length \(n\). In this test the two draws \(u,v\) are independent
and a repeated word counts as a failure. Write
\(q(\mu)=\Pr_{\mu\otimes\mu}(\langle u,v\rangle\ne0)\). For \(4\mid n\)
and \(n>8\),
\[
               q(\mu)<\frac1{n-8}\quad\Longrightarrow\quad
               \text{a Hadamard matrix of order \(n\) exists}.
\]
The original mixed-pair test samples distinct labels in a square.
Independence in this word test includes a collision probability, equal
to \(1/n\) even for the uniform law on the rows of a Hadamard matrix.

For the original square sampler there is an exact with-replacement
version. Draw the square and the axis once, then draw both labels
independently on that same axis. The resulting conflict probability is
\[
                  q_{\rm shared}=1/n+(1-1/n)p_n .
\]
The event of equal labels accounts for the first term. Thus the mixed
target is exactly \(q_{\rm shared}<2/n\). Drawing a fresh square for
each word can change this probability completely. To see this at every
order, switch the signs of all rows and all columns independently and
uniformly before drawing labels. Both pair counts in each square are
preserved. Every single row or column is now uniformly distributed on
the sign cube. Two words taken from independently switched squares
therefore conflict with probability
\(1-2^{-n}\binom n{n/2}\), regardless of the original \(p_n\).

In fact \(\min_\mu q(\mu)=1/r(n)\), where \(r(n)\) is the maximum
size of an orthogonal set of sign words. To see this, put an edge
between two words when they are perpendicular. If two nonadjacent
vertices in the support have positive mass, transfer their combined
mass to whichever has greater total mass in its neighborhood. The
probability of an orthogonal pair cannot decrease, since the two
neighborhood masses stay fixed during this transfer. Iteration leaves
a clique of size \(k\) in the original support. Its collision
probability is at least \(1/k\) by Cauchy–Schwarz. Thus \(k\ge1/q(\mu)\).
A uniform law on a maximum clique attains equality. This is the
orthogonality-graph instance of the Motzkin–Straus theorem.
[Motzkin and Straus, Theorem 1](https://doi.org/10.4153/CJM-1965-053-6)

The stated strict inequality gives at least \(n-7\) perpendicular
words. Verheiden's completion theorem supplies the remaining at most
seven rows as signs, giving the ordinary Hadamard matrix. For an
explicit finite bank of words, the mass transfers extract the frame.
On the relative-density-one lengths of the interval theorem the
available frame of size \(n(1-O_A((\log n)^{-A}))\) already gives
\(q(\mu)=1/n+O_A(1/(n(\log n)^A))\) for each fixed \(A>0\).
The required excess above \(1/n\) is strictly smaller than
\(8/[n(n-8)]\), of order \(n^{-2}\).
[Verheiden, Theorem 4.5, p. 22](https://thesis.caltech.edu/2899/01/Verheiden_ep_1978.pdf#page=25) ·
[Frames at almost all lengths in every long interval](scalar_group_ramanujan_intervals.md)

The word law can also be used when only independent samples are
available. One can recover a verified matrix with probability at least
one half from \(O(n\log n)\) samples, uniformly in the gap below the
threshold. Moreover, one Hadamard matrix carries \(1-O(1/n)\) of the
law on its row directions, counting opposite signs together.
[Sample recovery and concentration](iid_word_recovery.md)

## Tensoring with exact Hadamard factors

Tensoring the current source with a known Hadamard matrix of order
\(L\) multiplies both failure counts by \(L\), and multiplies the
order by the same factor. The quantity \((n-1)p_n\) in (2) is
therefore unchanged. More generally, if \(a_r(X)=1+2e_r(X)/n\),
then \(a_r(X\otimes Y)=a_r(X)a_r(Y)\), and likewise for columns.
Indeed a Gram in the tensor is a Kronecker product. Its number of
nonzero entries, including all diagonal entries, is the product of
the corresponding counts in the factors. Since each \(a\) is at
least one, tensor products alone cannot lower the normalized
pair defect of either input.

In particular, multiplying independent samples from two successful
laws differs from multiplying by a verified Hadamard factor. For laws
at orders \(a,b\), put \(d_{r,i}=(n_i-1)p_{r,i}\) and define
\(d_{c,i}\) likewise, with \((n_1,n_2)=(a,b)\). Let
\(d_i=(d_{r,i}+d_{c,i})/2\) and \(s_i=(d_{r,i}-d_{c,i})/2\).
Taking expectations in the two product identities above gives the
normalized mixed probability at order \(ab\) as
\[
             d_1+d_2+d_1d_2+s_1s_2 .
\]
Transposing one whole source changes the last sign, so the smaller
of the two choices is \(d_1+d_2+d_1d_2-|s_1s_2|\). In either
orientation the result is at least \(d_1+d_2\). For a law invariant
under transposition with normalized probability \(d>0\), the raw
tensor of \(j\) independent draws has normalized probability
\((1+d)^j-1\). Even if the seed crosses the strict threshold, its
raw independent powers eventually exceed it. One can instead check
the seed matrices first. Inequality (2) gives success probability at
least \(1-d\) per trial when \(d<1\), and the tensor of verified
outputs is Hadamard.

### Passing to a smaller square

For comparison, consider the order transfer obtained by choosing
\(n\) rows and \(n\) columns independently and uniformly from an
order-\(N\) source, with \(4\mid n,N\) and \(n<N\). Even when
the source is Hadamard, the mixed pair failure probability after
restriction is exactly
\[
             1-\frac{\binom{N/2}{n/2}^2}{\binom Nn}.
\]
Indeed, a pair chosen on the row axis is a uniform distinct source
pair. Among the \(N\) coordinate products, half are positive. The
selected columns must contain equally many of each sign. Transposition
gives the same probability on the column axis. In fact this is the
*smallest* mixed failure probability under uniform restriction of any
order-\(N\) sign square. If a given pair has \(h\) positive products,
the favorable count is \(\binom h{n/2}\binom{N-h}{n/2}\), maximized
at \(h=N/2\) by the ratio of consecutive terms. Thus the restricted
pair failure tends to one whenever both \(n\) and \(N-n\) grow. The
central binomial estimates give success of order
\(\sqrt{N/[n(N-n)]}\).

There is also a bound for *arbitrary*, jointly selected row and column
sets of a Hadamard source. Put \(b=N-n>0\). Two retained rows are
perpendicular on the retained columns exactly when they are
perpendicular on the deleted ones. These deleted pieces are sign
words of length \(b\), so their largest orthogonal set has at most
\(b\) members. The clique bound above applied to the uniform law on
the \(n\) pieces, with repeated labels included, gives
\(n+2e_r\ge n^2/b\). The same argument yields
\(n+2e_c\ge n^2/b\). In particular
\[
                          (n-1)p_n\ge n/b-1 .
\]
This holds for every selection and hence every distribution over
selections. In fact whenever \(b<n\) a Hadamard output would require
\(n\) perpendicular words in dimension \(b\). Thus throughout
\(N/2<n<N\) the two-axis gap adds \((n-1)p_n\ge1\), and the
displayed bound grows without limit when \(b=o(n)\).
The [distance bounds for changing the retained entries](cropped_core.md#what-the-deletion-costs)
give corresponding necessary conditions for a repair.

## A sampler with at least four partners on every failure

There is a nonempty, explicitly specified class of sign matrices at
every positive \(n=4h\) for which a stronger inequality holds.
If a sampler supported on this class gives pair failure probability
\(p\), then
\[
                   \Pr(H)\ \ge\ 1-\frac{(n-1)p}{4}.              \tag{3}
\]
Consequently a uniform bound \((n-1)p\le4-\varepsilon\) for any
fixed \(\varepsilon>0\) would suffice throughout these orders.

Take four sign sequences \(f_i\) on \(C_h\) and let
\(S(t)=\sum_{i,x}f_i(x)f_i(x+t)\). Use two constraints. Require
\(\sum_i(\sum_x f_i(x))^2=4h\). For even \(h\) also require
\(S(h/2)=0\). Both are necessary for an exact Goethals–Seidel
construction. By summing \(S(t)\) over \(t\) and subtracting
\(S(0)=4h\), one gets
\[
                            \sum_{t\ne0}S(t)=0 .
\]
Every nonzero off-diagonal coefficient belongs to a pair of
distinct inverse displacements \(t,-t\), with the same value on
both. A single such pair cannot sum to zero. Hence the support
is empty or contains at least four displacements. The two Gram
matrices of the [four-sequence array](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)
have exactly that many failed partners per label. Taking expectations
proves (3).

To see that the constraints can always be met, first observe that for
every positive integer \(u\) there is a vector \(a\in\mathbb Z^4\) with
\(\|a\|^2=4u\), all entries congruent to \(u\) modulo two, and
\(|a_i|\le u\). Choose \(b\in\mathbb Z^4\) with \(\|b\|^2=u\) by
the four-square theorem. For even \(u\) take \(a=2b\). For odd \(u\)
apply the order-four Walsh matrix to \(b\). Its entries are odd
because \(\sum_i b_i\equiv\sum_i b_i^2\pmod2\), and its squared
norm is \(4u\). In either case each coordinate has magnitude at most
\(2\sqrt u<u+2\). Its parity then gives \(|a_i|\le u\).

For odd \(h\) use \(u=h\) and choose the four sequences with sums
\(a_i\); the parity and range just proved suffice. For even \(h=2u\)
first choose four sign sequences on \(u\) positions with sums \(a_i\).
Write \(v_x\) for their column of four signs at position \(x\). Fill the
first half of the length-\(h\) sequences with \(v_x\) and the second
half with \(Jv_x\), where
\(J(v_1,v_2,v_3,v_4)=(-v_2,v_1,-v_4,v_3)\). Each half-period
inner product \(v_x\cdot Jv_x\) vanishes. The four full sums form
\((I+J)a\), of squared norm \(2\|a\|^2=8u=4h\). This gives a
starting point; (3) applies to any law on all four-sequence inputs
satisfying the two constraints.

This also relates (3) to the original strict target. Suppose one draw
has \(d=(n-1)p<4\). Draw independently \(k\) times and keep a matrix
with fewest failed partners. Its expected degree is at most
\(d(d/4)^{k-1}\): it vanishes if any of draws two through \(k\)
succeeds, and otherwise is bounded by the degree of draw one.
For \(d\le 4-\varepsilon\), a fixed \(k\) depending only on
\(\varepsilon\) makes the expected degree less than one.

Feasibility of the constraints gives no upper bound on \(d\). In
particular the previous sparse-array estimate cannot simply be used
in (3). At \(n=8m\) with odd \(m\), the four sequences of the
[paired Golay construction](goethals_seidel_pair_probability.md) have
total squared sequence sum divisible by \(16\). Indeed the trivial
Fourier coefficient in (2) of that note is
\(q^2\sum_{\ell\in\{0,h_0\}} b_\ell S_\ell(1)^2\) with \(q=4\)
and \(h_0\) the nonzero direction. The required value \(8m\) is
\(8\bmod16\). [A duplicated block next to an alternating Golay
sequence](alternating_bulk_pair_probability.md) satisfies the margins
and gives \(O(n^{-1/2})\) throughout the sufficiently large multiples
of four. [Extra equations on the correlations](cyclic_pair_character_gap.md)
raise the minimum degree at a failure. No sampler here has been shown
to cross its corresponding strict threshold.

### What uniform sampling at these margins gives

There is a natural law on the starting points used in the feasibility
proof. At odd \(h\), choose the four words independently and uniformly
at their prescribed sums. At even \(h=2u\), make these uniform choices
for the four words of length \(u\), then fill the second half with
\(Jv_x\) as above. For this law, uniformly over the four-square
representations used to choose the margins,
\[
                     p=\tfrac14+O(n^{-1/2}).                    \tag{4}
\]
Thus sampling the words independently at the required sums misses
the target by a factor of order \(n\).

For odd \(h\) set \(u=h\). At every nonzero shift \(t\) its
correlation is the sum, over the four words, of the products along
the edges of \(x\mapsto x+t\) on \(C_u\). The undirected graph is a
union of cycles with \(u\) edges, each counted once. For even \(h=2u\)
and \(1\le t<u\), the terms crossing the half boundary cancel in
pairs by \(J^T=-J\), giving
\[
                       S(t)=2\sum_{x=0}^{u-1-t}v_x\cdot v_{x+t}.
\]
The graph on the first half is a union of paths with \(u-t\) edges.
The shifts \(2u-t\) have the same value, and \(S(u)=0\).

For either graph write \(M\) for its number of edges. We claim
\(\Pr(S(t)=0)=O(M^{-1/2})\) for \(M\ge1\). The graph has maximum
degree two and at least \(M\) nonisolated vertices. At least half
of these have the same degree \(d\in\{1,2\}\). Greedily choose from
them vertices at mutual distance at least three: each selection
removes at most five candidates. Pair the selected vertices, discarding
one if needed. This gives \(K\gg M\) pairs for all sufficiently large
\(M\), and all their closed neighborhoods are disjoint.

In the first word, swapping the signs at the two centers \(x,y\)
changes its edge sum by
\[
 (f(y)-f(x))
 \left(\sum_{z\sim x}f(z)-\sum_{z\sim y}f(z)\right).
\]
Call a pair effective when this is nonzero. The positive-sign
fraction in the first word is \(1/2+O(u^{-1/2})\). Under independent
signs with this same fraction as bias, effectiveness has probability
bounded below by an absolute constant for either degree. For any
fixed \(s\le12\) positions, the actual margin law differs from these
independent draws in total variation by at most \(\binom{s}{2}/u\):
couple sampling with and without replacement from the \(u\) positions.
Thus every pair is effective with probability bounded below and the
effectiveness indicators of two distinct pairs have covariance
\(O(1/u)\). Their count has variance \(O(K+K^2/u)\). By Chebyshev,
except with probability \(O(1/K)\), at least a fixed positive fraction
of the pairs are effective.

Reveal the other three words, the signs off the centers and the
unordered pair of signs at each pair of centers. This determines all
effectiveness indicators. The orientations of the effective pairs are
independent fair choices, since every orientation has exactly the same
total number of positive signs. Their changes to the edge sum add,
since centers of different pairs are never adjacent. At a fixed degree
there are at most two nonzero absolute sizes of change. At least half
the effective pairs have the same size. Conditional on all other
orientations, the largest point mass of their sum is at most the
largest point mass of a symmetric binomial distribution on that many
trials, hence \(O(K^{-1/2})\) when the effective count is large. This
proves the claim, enlarging the constant for bounded \(M\).

At odd \(h\) the expected number of off-diagonal shifts with zero
correlation is consequently \(O(\sqrt h)\). At even \(h\) the same
bound follows by summing \((u-t)^{-1/2}\) and including the single
forced zero. Every remaining shift gives exactly one failed partner
to each row and column. Dividing by \(n-1=4h-1\) gives (4).
