# How many prescribed heads fit in a Walsh construction?

Fix \(N=2m\) with \(m\) odd. A head is the restriction of a row to its first
\(a\) coordinates. Suppose we choose several heads in advance, allowing
repetitions. Can we attach fourth-root entries to each one so that the
completed rows are mutually orthogonal? We give a construction in which
the tail of each row can be chosen independently once its position in the
construction is fixed.

**Theorem.** Let \(1\le a\le N/64\) be the order of a given quaternary
Hadamard matrix \(A\). For every sufficiently large \(N\equiv2\bmod4\),
there is a fixed quaternary frame of \(a\) rows beginning with \(A\), and
\(t\asymp N/a\) additional row positions. Each position accepts every
head in \(\mu_4^a\), where \(\mu_4=\{1,i,-1,-i\}\). For each head it
offers \(4^{\Omega(N/t)}\) distinct tails. All choices at distinct
positions are mutually orthogonal and perpendicular to the fixed rows.
All implied constants are absolute.

For instance, fix \(a=2\) or \(6\) to accommodate a number of heads
proportional to \(N\). One can also take \(a\asymp\log N\) and
\(t\asymp N/\log N\), or \(a\asymp t\asymp\sqrt N\), using a power
of two for \(a\). This tradeoff has the right order of magnitude.
Each position offers all heads, so the span of its rows projects onto
\(\mathbb C^a\). Different positions span orthogonal spaces in the
\((N-a)\)-dimensional complement of the fixed rows. Thus
\(at\le N-a\) in any construction with these guarantees.
[Dimension bound including the tail choices](sections_of_sign_tensors.md#phase-rotations-and-the-dimension-available-to-independent-row-choices)

## The columns that carry the head

Take \(L\) to be the largest power of two at most \(N/(8a)\). Thus
\(L\ge8\) and \(N/(16a)<L\le N/(8a)\). Set \(t=L-1\), and take
\(g=a\lfloor N/(4aL)\rfloor\). Then \(g\ge2a\),
\(N/8\le gL\le N/4\), and \(g-a\gg N/L\). Put \(R=N-gL\).
We have \(R\equiv2\bmod4\) and \(R\ge3N/4\). The prescribed-width
quaternary frame at width \(R\) supplies \(R/2-O(R^{21/40})\)
mutually orthogonal rows. We need only \(a+t\le N/64+N/8\).
Denote the chosen remainder rows by \(U_1,\ldots,U_a,V_1,\ldots,V_t\).
[Quaternary frame at every sufficiently large odd index](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

Use \(g\) blocks of \(L\) columns, followed by these \(R\) columns.
On the \(k\)-th block let fixed row \(r\) be constant with value
\(A_{r,k\bmod a}\), numbering blocks from zero. Each column of \(A\)
is used \(g/a\) times. Hence the fixed rows have Gram \(gL I_a\) on
the blocks and Gram \(R I_a\) on the remainder.

Write \(W\) for the normalized Walsh matrix of order \(L\). Position
\(i\) uses the \(i\)-th nonconstant row of \(W\). Given a head \(e\),
put \(u_k=e_k\) for \(0\le k<a\); the other \(g-a\) multipliers
\(u_k\) are arbitrary fourth roots. On block \(k\) write the row
\(u_k W_i\), then append \(V_i\). The first entry of every \(W_i\)
is \(1\). Move the first coordinate of the first \(a\) blocks to the
front, using the same permutation on all rows. This puts \(e\)
literally in the first \(a\) columns and puts \(A\) in the fixed corner.

Each new row sums to zero on each block, so its blockwise inner product
with a fixed row is zero. Distinct nonconstant Walsh rows are orthogonal
on each block, whatever the multipliers. The chosen remainder rows are
also orthogonal. There are exactly \(4^{g-a}\) different tails for a
given head at a given position.

## What a random choice of positions achieves

Give each proposed row a prescribed head. Independently choose a
uniform position from the \(t\) possibilities and use any permitted
tail there. Two different positions always work together. Two rows
in the same position have inner product
\[
                  R+L\sum_{k=0}^{g-1}u_k\overline{v_k}.
\]
Its real part is \(2\bmod4\). Thus the probability of a conflict is
**exactly \(1/t\)** for each pair, including pairs with equal heads.
With \(s\le t\) proposed rows the chance of an orthogonal selection
is \((t)_s/t^s\), the chance of drawing distinct labels. This tends
to one for \(s=o(\sqrt t)\). Assigning distinct labels directly makes
all \(s\le t\) rows work. For \(s>t\) every selection contains a
conflict.

For fixed \(a\), the pairwise failure probability is of order \(1/N\)
at every sufficiently large odd index. Summed over \(s-1\) partners
it is \((s-1)/t\). A full construction by three-row completion would
need \(s=N-a-3\), which exceeds \(t\) here. The distinction matters
even when the target heads are the rows of \(B^*\) for the fixed
frame \([A\mid B]\); these are among the heads allowed by the theorem.
[Row resampling criterion](sections_of_sign_tensors.md#when-a-row-dependent-section-works)

## A rank obstruction even if the remainder is changed

There is a stronger reason that this pattern cannot persist in a nearly
square matrix. Let \(k\) orthogonal quaternary rows of width
\(N\equiv2\bmod4\) have \(D\) designated columns. Suppose their
restriction \(P\) to those columns has every Gram entry in
\(4\mathbb Z[i]\). Then **\(k\le N-D\)**. To see this, write \(Y\)
for the other \(N-D\) columns and \(PP^*=4K\). The Gram on those
other columns is
\[
             YY^*=2\big[(N/2)I_k-2K\big].
\]
Over \(\mathbb Z[i]/(1+i)\cong\mathbb F_2\) the bracket reduces
to the identity. Its determinant is nonzero, so \(Y\) has rank \(k\).

This applies to any union of whole Walsh blocks of length divisible
by four on which each row is a fourth root times some Walsh row.
The labels may vary between blocks and each row may choose its own
remainder. One such block of length four already precludes \(N-3\)
orthogonal rows. More generally, suppose the actual designated panel
is \(P_0+E\), where \(P_0P_0^*\in4\mathbb Z[i]^{k\times k}\).
The Gram change \(E(P_0+E)^*+P_0E^*\) has rank at most
\(2\operatorname{rank}E\). Since \(NI_k-P_0P_0^*\) is invertible,
\[
          k\le N-D+2\operatorname{rank}E.
\]
At height \(N-3\) the departures from the Walsh pattern must therefore
have rank at least \(\lceil(D-3)/2\rceil\). This gives a quantitative
test for proposed local repairs.

The exact implementation accepts any admissible remainder frame.
At \(N=22\) the replay checks all sixteen quaternary heads of length
two and all sixteen free phase assignments in each of three positions.
[Constructor](../code/walsh_block_sections.py) · [Integer Gram replay](../tests/test_walsh_block_sections.py)
