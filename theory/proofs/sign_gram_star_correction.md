# Correcting integer sign Grams on stars and matchings

Let \(L\) be an integral symmetric matrix of order \(k\), with common
diagonal \(M\). Assume \(L_{ij}\equiv M\bmod 2\) and that there exist
bits \(b_i\) with \((M-L_{ij})/2\equiv b_i+b_j\bmod 2\). There are
absolute constants \(c,C>0\) such that the conditions
\[
       \|L-MI\|\le cM,\qquad M\ge Ck^2\log(2k)
\]
give an \(M\times k\) sign matrix with Gram \(L\). The norm is the
Euclidean operator norm.

## An initial integer approximation

Reserve \(H\) rows, with \(H\) a multiple of four between \(M/3\) and
\(M/2\). Put \(M'=M-H\) and \(E=(L-MI)/M'\). There is a distribution
of sign rows whose off-diagonal correlations equal \(E_{ij}\). Indeed
\(I+\sin^{\circ}(\pi E/2)\), with sine taken entrywise, is a correlation
matrix for sufficiently small absolute \(c\). Each entrywise power of
\(E\) is a compression of its tensor power, so the norm of the sine is
at most \(\sinh(\pi\|E\|/2)<1\). Signs of a centered Gaussian with that
covariance have the required pair correlations by the Gaussian arcsine
identity. [Gaussian signs and the sign-Gram congruences](sign_gram_completion.md)

By Carathéodory's theorem the distribution may use at most
\(1+\binom{k}{2}\) words. Multiply its weights by \(M'\), then round
each independently to a neighboring integer with its original mean.
Hoeffding's inequality and a union bound give an outcome with error
\(O(k\sqrt{\log(2k)})\) in every pair sum and in the mass. Restore
the mass by adding or deleting that many words, increasing the same
error bound by at most a constant factor. Regard the reserved rows
as having Gram \(HI\) until the corrections are chosen. Such rows
exist for every sufficiently large multiple of four \(H\ge5k\), by
the partial sign frames below.

The remaining pair errors are even. Their halves modulo two are
\(c_i+c_j\) for bits \(c_i\), by the assumed congruences and the
corresponding identity for an actual sign Gram. Toggle all coordinates
with \(c_i=1\) in a single unreserved row. Now each remaining error
\(e_{ij}\) is divisible by four and satisfies
\(\max|e_{ij}|=O(k\sqrt{\log(2k)})\).

## A simultaneous correction at one vertex

For a sign word \(z\), write \(z^A\) for the result of toggling the
coordinates in \(A\). Given disjoint sets \(A,B\), start with one copy
of each of \(z,z^A,z^B,z^{A\cup B}\). Exchange the two middle words
for a second copy of both outside words, or make the reverse exchange.
The change in the \(ij\) entry of the Gram is \(\pm4z_i z_j\) when
one endpoint is in \(A\) and the other in \(B\), and zero otherwise.
This follows by multiplying the two coordinate toggle differences.

Use all \(K=2^{\lceil\log_2 k\rceil}\) Walsh words restricted to \(k\)
distinct characters. For fixed \(A,B\), the resulting \(4K\) rows
initially have diagonal Gram. With \(A=\{i\}\) and arbitrary \(B\),
an exchange at just one center implements a star correction of magnitude
four. Multiplying all Walsh words by the same coordinate signs gives
independent choices of the changes' signs at the edges of this star.

## Matching corrections at arbitrary multiples of eight

For all sufficiently large \(w\) divisible by four there are at least
\(w/4\) orthogonal sign columns of length \(w\). Graham and Shparlinski
give the stronger lower bound \(w/2-O(w^{113/132+o(1)})\). We use it
only at \(w\ge5k\).
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Given a matching on \(k\) vertices, assign a different orthogonal
column to each matched pair and to each unmatched vertex. In a
\(w\times k\) sign array, put the assigned column at each vertex
and choose the relative sign on each matched pair independently. In
a second copy reverse the relative sign on every matched pair. The two
copies together have Gram \(2wI\). Replacing the second copy by the
first therefore changes precisely the prescribed matching entries,
by \(2w\) each with their chosen signs.

Take \(w_0\) to be a multiple of four of size \(O(k)\) for which
\(w_0\ge5k\) and the partial-frame theorem applies at every multiple
of four at least \(w_0\). Apply the operation at \(w_0+4q\) and at
\(w_0\) with opposite signs. Starting with a diagonal Gram, the net
effect is a change of \(8q\) on every edge of any prescribed matching,
with independent signs, at a cost of \(4w_0+8q=O(k+q)\) rows.

Partition the edges of the complete graph into at most \(k\)
matchings by the round-robin factorization, adjoining a dummy vertex
when \(k\) is odd. On each matching process the binary digits of
\(\lfloor|e_{ij}|/8\rfloor\). For digit \(q=2^d\) keep only the
edges requiring that digit, with their prescribed signs. There are
\(O(\log(2k))\) digit levels and their \(q\)'s sum to
\(O(k\sqrt{\log(2k)})\). The total stock for these operations is
\(O(k^2\log(2k))\). Each remaining error has magnitude four or zero.
Assign each edge to its smaller endpoint. The single-center star
move at each of the \(k\) pivots corrects these errors using a
further \(O(k^2)\) rows.

Every stock size just used is divisible by four. Increasing \(C\) in
the hypothesis leaves at least \(5k\) unused reserved rows, in a
multiple of four above the partial-frame theorem's threshold. Fill
these with \(k\) orthogonal columns. Before the exchanges the reserve
has Gram \(HI\), and afterward all entries of the full Gram equal
those of \(L\).

## Application to the rational completion

In the [sign-core construction](sign_core_orthogonal_completion.md)
the group deficit is \(L_{\rm full}\otimes J\) with common diagonal
\(M=G-d\asymp n^{6/7}\). On the constant subspace,
\((t-1)L_{\rm full}=nI-B^{\mathsf T}B\), with
\(\|B\|^2=o(n)\) and \((t-1)M\sim n\). Thus
\(\|L_{\rm full}-MI\|=o(M)\) on either axis and on every principal
subset of groups. For representative sign columns \(x_i\) before
deletion, \(L_{ij}=-x_i^{\mathsf T}x_j\) off the diagonal. Their
length is \(n-M\). Since \(4\mid n\), the required congruences follow
from the parities of the negative counts of the \(x_i\).

Consequently any \(k=\lfloor c_0\sqrt{M/\log M}\rfloor\) retained
groups on each axis can be completed for a sufficiently small fixed
\(c_0>0\). Replicate the selected Gram columns \(t-1\) times, append
the original deleted sign rows, and map the rational tails to the
resulting sign tails by rational reflections. Applying the transposed
operation inside the last columns preserves the first operation.
The same rational square retains its near-full sign core and has
\(\Omega(n^{4/7}/\sqrt{\log n})\) complete sign rows and as many
complete sign columns. The remaining border entries are rational.
