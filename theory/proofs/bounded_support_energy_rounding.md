# Energy sufficient for rounding when the fractional mass is concentrated

Let \(n=4m\ge256\), \(v=n-1\), and suppose \(x\in[0,1]^{v\times v}\)
has all row and column sums \(2m-1\). Put
\[
 E=\|xx^T-mI-(m-1)J\|_F^2,\qquad 1\le k\le n/256
\]
with \(k\) an integer. On each line under consideration, retain the
\(k\) entries with largest distance to the nearest bit. Suppose the sum
of the remaining distances is at most \(\tau\). Ties in choosing the
positions do not matter. A line with at most \(k\) fractional entries
satisfies the condition with \(\tau=0\).

Write
\[
 D=k^{k/2},\quad L=\operatorname{lcm}(1,\ldots,\lfloor D\rfloor),\quad
 \Delta=32\sqrt{kE/n},\quad
 l=\tau+k^{(k+3)/2}(\tau+\Delta).
\]
Assume \(l\le1/(8D^2)\). Then the following are sufficient for unique
nearest rounding to a binary Hadamard core of order \(n\) after bordering.

* If the tail bound holds on **both axes**, no additional hypothesis is needed.
* If it holds only on **rows**, either of the following additional energy
  bounds suffices, with no restriction on the column tails:
  \[
       E<\frac{n}{16 D^2 L^2}
       \qquad\text{or}\qquad
       E<\frac{n^{2/3}}{64 D^{10/3}}.                              \tag{1}
  \]
  The same statement holds with rows and columns exchanged.

For a simpler sufficient form of the common hypothesis, one may take
\(\tau+\sqrt{E/n}\le [512(k+1)^{(3k+4)/2}]^{-1}\), since
\(l\le33k^{(k+4)/2}(\tau+\sqrt{E/n})\). At each fixed \(k\), both
the two-axis result and the first one-axis bound allow \(E<c_kn\) for
sufficiently small fixed tails. With zero tails and
\(k=o(\log n/\log\log n)\), the two-axis threshold is \(n^{1-o(1)}\)
and the second one-axis threshold is \(n^{2/3-o(1)}\). For one axis the
first bound also gives \(n^{1-o(1)}\) when
\(k=o(\log\log n/\log\log\log n)\), since \(L\le\lfloor D\rfloor!\).
These conditions concern the observed core. They do not assert that a
construction or diffusion meets them at any particular order.

## Reconstructing one row on a small rational grid

If \(E=0\), the norm equations already make every entry a bit. Assume
\(E>0\). Let \(G\) be an entrywise nearest-bit rounding of \(x\) and
put \(A=xx^T-mI-(m-1)J\). For row \(j\) put
\(d_j=\sum_a x_{ja}(1-x_{ja})=-A_{jj}\); define \(d'_a\) similarly on
columns. The column Gram defect has the same squared Frobenius norm
\(E\), since both margins are fixed. In particular
\(\sum_j d_j^2,\sum_a(d'_a)^2\le E\). A line's total distance to its
nearest bits is at most twice its deficit.

Fix a row \(i\), with retained set \(S\) of \(k\) columns. For any
other row \(j\), comparison with its prescribed intersection gives
\[
 \left|\sum_{a\in S}G_{ja}x_{ia}
       -\left(m-1-\sum_{a\notin S}G_{ja}G_{ia}\right)\right|
                   \le |A_{ij}|+2d_j+\tau.                        \tag{2}
\]
Indeed, replacing \(x_{ja}\) by \(G_{ja}\) in the full intersection
costs at most \(2d_j\); replacing \(x_{ia}\) outside \(S\) then costs
at most \(\tau\). The quantity in parentheses is an integer.

Discard row \(i\) and all rows with \(|A_{ij}|+2d_j>\Delta\). At most
\(1+9E/\Delta^2\) rows are discarded, by the Euclidean triangle
inequality. The remaining rows of \(G[:,S]\) span \(\mathbb R^k\).
To check this, the least singular value of \(x[:,S]\) is at least
\(\sqrt{m-\sqrt E}\) by the full column Gram. Moreover
\[
 \|(G-x)[:,S]\|_F^2\le\sum_{a\in S}d'_a\le\sqrt{kE},
\]
because the square of an entry's rounding distance is at most its
variance \(x_{ja}(1-x_{ja})\). Replacing all discarded rows by zero
costs at most \(\sqrt{k+9n/1024}\) in operator norm, since they are
binary. These two perturbations cannot consume the least singular
value: the common hypothesis implies \(E\le n/256\), whence
\(m-\sqrt E\ge 7n/32\), \((kE)^{1/4}\le\sqrt n/16\), and
\(\sqrt{k+9n/1024}\le\sqrt{13n/1024}\). This argument uses the fixed
column margins but no assumption on the number of fractional entries
in any column.

Choose any \(k\) independent surviving rows to form a binary matrix
\(B\) and use the integer right sides of (2) to solve for the entries
on \(S\). The solution's common denominator divides
\(d_i^*=|\det B|\le k^{k/2}=D\). By the cofactor formula and Hadamard's
minor inequality, \(\|B^{-1}\|_{\infty\to\infty}\le k^{(k+1)/2}\),
also for \(k=1\). Each recovered entry thus differs from \(x_{ia}\)
by at most \(k^{(k+1)/2}(\tau+\Delta)\). Clip to \([0,1]\); this
preserves the denominator and can only decrease the error. Outside
\(S\) use \(G_{ia}\). The resulting row \(y_i\) has total error at
most \(l\). Its margin is exact, since it lies on the \(1/d_i^*\) grid,
differs from the prescribed integer margin by at most \(l\), and
\(l<1/d_i^*\). This gives an explicit reconstruction by row selection
and linear algebra.

## Two axes

When both tail bounds hold, reconstruct again by columns. The two
answers at a cell differ by at most \(2l<1/D^2\). Distinct rationals
with denominators at most \(D\) differ by at least \(1/D^2\), so the
answers agree everywhere. The resulting cube matrix \(y\) has both
exact margins and total error at most \(l\) on every line. In either
axis a nonzero entry of its binary-core Gram defect has magnitude at
least \(1/D^2\), because the two lines in the dot product each have
one denominator at most \(D\).

For any two rows, including a row paired with itself, their dot
product changes by at most \(l\) between \(x\) and \(y\). Subtract
one factor at a time; a zero-sum row error pairs with any vector in
\([0,1]^v\) by at most half its absolute sum. This also works on the
columns. Thus every nonzero defect entry of \(y\) costs at least
\((D^{-2}-l)^2\) in the corresponding squared defect of \(x\).
If there are \(N_r,N_c\) nonzero entries on the two axes, the
[projector inequality](fractional_energy_gap.md#a-linear-energy-gap-on-a-prescribed-rational-grid)
gives \(N_rN_c\ge n^2\) unless \(y\) is exact. The bordered and core
counts coincide because the margins are exact. Hence failure would
give \(E\ge n(D^{-2}-l)^2\), whereas the choice of \(l\) already
implies \(\sqrt{E/n}\le l/32\). The exact core \(y\) is binary, and
each original entry is within \(l<1/2\) of its bit.

## One axis with unrestricted columns

Reconstruct the rows alone and write \(H\) for the square with positive
border and signed interior \(2y-J\). Its row Gram defect equals four
times the binary-core row defect in the interior block, with zero
border, using only the exact row margins. Each nonzero core residual
has magnitude at least \(1/D^2\); by the row dot-product bound above,
its magnitude is at most twice the magnitude of the corresponding
residual of \(x\). Therefore
\[
       W=\|HH^T-nI\|_F^2=\|H^TH-nI\|_F^2\le64E.                 \tag{3}
\]
The common denominator of all entries of \(H\) divides \(L\), whether
or not the column margins of \(y\) are exact. The smallest possible
nonzero Gram entry has modulus at least \(4/D^2\) on rows and
\(1/L^2\) on columns, in each case for the defect from \(nI\).
The projector inequality gives \(W\ge4n/(D^2L^2)\) at failure; this
contradicts the first bound in (1). In a particular reconstruction,
one may replace \(L\) by the least common multiple of the actual
reduced row denominators. This can be read off from \(y\) before testing
the bound.

For the second bound, let \(r\) be the number of nonzero defect rows
of \(HH^T-nI\). By the row grid, \(r\le D^4 W/16\). The other
\(n-r\) full rows of \(H\) have squared norm \(n\), consist of signs,
and are mutually orthogonal. The projector \(P\) onto their common
perpendicular space has every diagonal equal to \(r/n\). The symmetric
column defect \(C=H^TH-nI\) annihilates these good rows viewed as
column vectors. Thus \(C=PCP\) and
\[
                    |C_{jj}|\le (r/n)\sqrt W.
\]
If any core entry in column \(j\) is nonbinary, it equals \(a/d\)
with \(1\le a<d\le D\). Its contribution to the signed column norm
deficit is \(4(a/d)(1-a/d)\ge 2/D\). All such contributions have
the same sign. It follows that \(W^{3/2}\ge32n/D^5\). If instead
every entry is already binary, an imperfect sign square has
\(W\ge n\) by the same projector inequality with integer defect gaps
on both axes. Under the second bound in (1), (3) rules out either
failure. In both one-axis conclusions \(H\) is Hadamard, hence has
both exact margins in its binary core, and the rowwise error bound
makes \(y\) the unique nearest-bit rounding of \(x\).
