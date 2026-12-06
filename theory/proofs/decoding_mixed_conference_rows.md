# How many entries of a missing row need to be guessed?

At quaternary width \(N=2m\) with \(m\) odd, use the mixed frame
\([C+iI_a\mid B]\). Here \(C\) is a real symmetric conference matrix,
\(H\) is a real Hadamard matrix of order \(h\), and
\[
 B=\begin{pmatrix}H&H\\ K&-K\end{pmatrix},\qquad
 a=2h-v,\qquad N=a+2h.
\]
The rows of \(K\) are \(h-v\) distinct rows of \(H\), with \(0<v<h\).
Write \(V\) for the remaining \(v\) rows. Every square extending the
frame uses each of the \(2h\) columns of \(B\) once as an outside row
head, in its canonical phase. At every sufficiently large odd index
the donors can be chosen with \(v=O(N^{21/40})\).
[Head classification and donor hypotheses](forced_reciprocal_heads_in_mixed_frames.md)

For *any* such donors, the entire candidate list at one head can be
found in \(\exp(O((1+v^2/h)\log h))\) arithmetic operations. A full
completion of the fixed frame can be decided in
\(\exp(O((1+v^3/h)\log h))\). Thus at the every-width split the two
exponents are \(O(N^{1/20}\log N)\) and \(O(N^{23/40}\log N)\),
respectively. Both include polynomial work. These bounds allow the
omitted rows to be chosen deliberately to support local repairs.

## The error left by the native equations

Write \(A=C+iI_a\). At head \(e=B_{:j}^{\mathsf T}\), every eligible
tail \(w\) satisfies \(wB^{\mathsf T}=-eA^*\). Its minimum-norm
continuation is the row \(w_0=-eA^*B/(2h)\). Since
\(AA^*=aI\), \(\|e\|^2=a\), and \(BB^{\mathsf T}=2hI\),
\[
 \|w-w_0\|^2=2h-\frac{a^2}{2h}=\frac{vN}{2h}.
\]
The null space of \(B\) consists of pairs \((z,-z)\) with
\(z\) in the row space of \(V\). In the first half alone the squared
deviation from the predictor is therefore exactly \(E=vN/(4h)\).
The projection onto the possible changes in that half is
\(P=V^{\mathsf T}V/h\). Its diagonal entries are \(v/h\).

For a full square in canonical order, put \(W\) for its \(2h\)-square
tail and \(W_0=-B^{\mathsf T}A^*B/(2h)\). Both the row and column
equations hold, so \(W-W_0\) vanishes on the span of \(B^{\mathsf T}\)
on either side. Its top left quadrant differs from the corresponding
quadrant of \(W_0\) in a space with projection \(P\otimes P\) on
entries. Its squared deviation is exactly \(hE=vN/4\), by adding
the row budgets. Each diagonal entry of this projection is
\((v/h)^2\).

## Updating the prediction after each choice

Consider a deviation in a linear subspace with orthogonal projection
\(Q\). To change coordinate \(j\) from its current prediction to a
specified value at distance \(r\), the least squared norm needed
is \(r^2/Q_{jj}\). Indeed, \(Q\mathbf e_j\) represents the coordinate
functional on this subspace and has squared norm \(Q_{jj}\). When
the coordinate has been specified, subsequent changes are
perpendicular to this least-norm correction. The remaining space has
a smaller projection, so its diagonal entries can only decrease.
Choose independent coordinate functionals to keep the denominators
positive. Their number is \(v\) for a row or \(v^2\) for the quadrant.

At each step try the allowed fourth roots in order of distance to the
updated prediction, breaking ties consistently. Any choice other than
the first costs at least \(1/(2Q_{jj})\) in squared norm. Two distinct
roots are separated by at least \(\sqrt2\), so they cannot both be at
distance strictly less than \(1/\sqrt2\) from the prediction. The
successive costs add. It follows that a feasible row can depart from
the first choice at most
\[
       \left\lfloor 2E\,v/h\right\rfloor
       =\left\lfloor v^2N/(2h^2)\right\rfloor
\]
times. For the full quadrant this number is at most
\(\lfloor v^3N/(2h^2)\rfloor\). Among \(d\) decisions with at most
\(t\) departures there are at most
\(\sum_{\ell=0}^{\min(d,t)}\binom d\ell 3^\ell\) paths to full depth.
The number of prefixes tested is at most a polynomial factor larger,
including branches that exhaust their budget before reaching the last
coordinate. This proves the stated running times.

In the code, restrict \(Q\) to the chosen sites and factor the resulting
positive definite matrix as \(LDL^{\mathsf T}\), with unit lower triangular
\(L\). The difference \(b_j\) between the chosen value and its updated
prediction contributes \(|b_j|^2/D_{jj}\) to the cost and \(L_{ij}b_j\)
to each later prediction at \(i\). This is elimination in the quadratic
form for the minimum-norm correction. For a quadrant the two factors
come from the row and column bases by tensor product. All arithmetic
in the search is rational or Gaussian rational. The last step checks
the remaining entries and the exact Gram identity.
[Row and quadrant decoder](../code/mixed_conference_completion.py)

This also bounds the work of checking the quarter-conflict hypothesis for
specified uniform lists. Computing their pair probabilities, conditioning
on one pinned candidate, and omitting up to three prescribed heads all
take polynomial time in the complete list size and \(h\). At the
every-width split these checks therefore fit in
\(\exp(O(N^{1/20}\log N))\) arithmetic operations. A failed probability
test need not exclude a square. [Exact probabilities and the resampling rule](forced_reciprocal_heads_in_mixed_frames.md#sampling-the-mandatory-heads)

## When two rounds of rounding give the entire list

Let \(\mu=\max_{i\ne j}|(V^{\mathsf T}V)_{ij}|\) and put
\(s=\lfloor vN/(2h)\rfloor\). Start with the first half \(p\) of \(w_0\).
At each coordinate round to the nearest fourth root allowed by the
known sum of the two physical entries, obtaining \(q\). If a true first
half \(y\) exists then it differs from \(q\) on at most \(s\) sites:
each disagreement used at least \(1/2\) of the squared budget \(E\).
Round a second time, now from \(p+(q-p)P\). Its difference from \(y\)
is \((q-y)P\), since \((y-p)P=y-p\). If \(s>0\), each coordinate of
this difference has absolute value at most
\[
                 \frac{2(v+(s-1)\mu)}h .
\]
The bound allows for the diagonal term, with coefficient \(v/h\);
the others have coefficient of magnitude at most \(\mu/h\), and each
incorrect root differs from the true one by at most two. When this
bound is strictly below \(1/\sqrt2\), the second rounding must return
\(y\). If \(s=0\), the first rounding already returns it. A check of
the native equations then gives the unique row or proves the list empty.
There is also a simple one-round test. Each coordinate deviation has
squared magnitude at most \(E v/h\), by the diagonal of \(P\). When
\(v^2 N<2h^2\), this is less than \(1/2\), and the first rounding
alone recovers any eligible row.

For uniformly chosen omitted rows of any fixed \(H\), each off-diagonal
entry of \(V^{\mathsf T}V\) is a sample without replacement from a
balanced population of signs. Hence
\(\Pr(\mu\ge u)\le h(h-1)\exp(-u^2/(2v))\).
At \(v=O(h^{21/40})\), outside probability
\(\exp(-\Omega(h^{17/40}))\) the two-round test applies simultaneously
to all heads. Indeed \(v/h\to0\), \(s<2v\), and one may take \(u=h/(16v)\).
The claim is uniform in the conference matrix and in the ordering of
the retained rows. [Hoeffding's sampling comparison, Theorem 4](https://doi.org/10.1080/01621459.1963.10500830)

This last choice is often too restrictive for existence. On the same
event \(\mu(v-1)<h-v\), so each eligible outside row has exactly its
canonical \(+i\) marker. The real remainder of a completed square would
then be a symmetric conference matrix of order \(N\), since the
imaginary part of its Gram vanishes. This requires \(N-1\) to be a
sum of two squares. The count of such integers through \(2X\) is
\(O(X/\sqrt{\log X})\), so the probability bound excludes completion
with high probability for a relative-density-one set of odd \(m\).
The pairing of the physical columns in this frame creates a large
inner product between each pair of mates even for random omissions.
Using \(V\) isolates those mates and extends the earlier test on
unpaired random panels. The exhaustive search above still applies
at high coherence, which is where a nonconference completion must be
sought at these orders.
[Canonical marker proof](paired_rows_in_mixed_conference_frames.md#when-a-row-has-only-one-imaginary-entry) ·
[Conference condition](https://doi.org/10.1007/s10623-021-00858-8) ·
[Count of sums of two squares](https://mathworld.wolfram.com/Landau-RamanujanConstant.html) ·
[Earlier unpaired-row estimate](quaternary_sources_at_odd_indices.md#what-happens-when-the-real-donor-rows-are-chosen-uniformly)
