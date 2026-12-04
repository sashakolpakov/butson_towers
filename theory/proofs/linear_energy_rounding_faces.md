# Linear energy bounds for rounding fractional Hadamard cores

Let \(n=4m\), \(v=n-1\), and let \(x,z\in[0,1]^{v\times v}\) have all
margins \(2m-1\). Put
\[
 D=xx^T-mI-(m-1)J,\qquad E=\|D\|_F^2.
\]
The column defect has the same squared Frobenius norm. Suppose that the
maximum row and column \(\ell_1\) distances between \(x\) and \(z\) are
at most \(\epsilon\).

**Theorem.** On each row and column of \(z\), consider only the entries
strictly between zero and one. Suppose these entries sum to one, or
their differences from one sum to one, on every line containing any.
If
\[
                  E\le n/128,\qquad \epsilon\le1/200,
\]
then, at every sufficiently large \(n\), the same binary Hadamard
core is the unique nearest rounding of both \(x\) and \(z\).

In particular this holds if each line of \(z\) has at most three
fractional entries. Their sum is an integer strictly between zero and
their number, so it is one or one less than their number. The theorem
also allows arbitrarily many fractional entries on each line, for
example when the remaining row and column sums after fixing a set
of bits are all one. On the smaller class with at most two fractional
entries per line, the direct estimate below gives \(E<n/16\) at
\(\epsilon=0\) for \(n\ge256\).

## Column disagreements and the deficit of one row

Write \(b_j=\sum_k x_{jk}(1-x_{jk})=-D_{jj}\), and round \(x\) to bits
\(g\), breaking ties arbitrarily for this calculation. Each line has
rounding distance at most twice its deficit, since
\(\min(a,1-a)\le2a(1-a)\) on \([0,1]\). Thus every column moves by at
most \(2\sqrt E\) in \(\ell_1\). For distinct columns \(a,b\), let
\(N_{ab}\) count the rows in which the corresponding bits of \(g\)
differ. The column Gram identity gives
\(\|x_a-x_b\|_2^2\ge n/2-2\sqrt E\), using \(e_a-e_b\) as a test
vector. This squared distance is at most the \(\ell_1\) distance
between the columns. Consequently
\[
                           N_{ab}\ge n/2-6\sqrt E.                  \tag{1}
\]

Fix a row \(i\) of \(z\) meeting the fractional sum condition.
Let \(p_a\) be its fractional entries, or their complements, chosen
to sum to one; put \(p_a=0\) elsewhere. Its deficit is
\(b_i(z)=1-\sum_a p_a^2\). For every row \(g_j\), the distance of
\(z_i\cdot g_j\) from the integers equals the distance of
\(s_j=\sum_a p_a g_{ja}\) from the integers. Since \(0\le s_j\le1\),
that distance is at least \(s_j(1-s_j)\). Using (1) gives
\[
 \sum_j s_j(1-s_j)=\sum_{a<b}p_a p_b N_{ab}
                       \ge (n/4-3\sqrt E)b_i(z).                    \tag{2}
\]

For \(j\ne i\) the same distance is at most
\(b_j+|D_{ij}|+\epsilon/2\). In fact, if \(b_j<1/2\), binary rounding
of row \(j\) preserves its integer margin because the total error is
less than one. Testing this zero-sum error against \(x_i\) costs at
most \(b_j\); testing \(z_i-x_i\) against \(g_j\) costs at most
\(\epsilon/2\). In both estimates subtract \(1/2\) from the test
vector. If \(b_j\ge1/2\), the bound follows from the maximum distance
to the integers. The estimate
\(\sum_{j\ne i}(b_j^2+2D_{ij}^2)\le E\) uses disjoint diagonal terms
and both orientations of the off-diagonal terms. By Cauchy–Schwarz,
\[
 (n/4-3\sqrt E)b_i(z)\le
       \sqrt{3(v-1)E/2}+(v-1)\epsilon/2+1/4.                        \tag{3}
\]
The \(1/4\) bounds the omitted \(s_i(1-s_i)\). Integral rows
already have zero deficit, and transposition gives (3) on every
column meeting the same condition.

Under the theorem's hypotheses the right side of (3), divided by the
coefficient of \(b_i(z)\), is at most \(\sqrt3/4+1/100+o(1)<0.45\),
uniformly in the lines. The binary rounding \(G\) of \(z\) therefore
has \(\ell_1\) error below \(0.90\) on every line and preserves all
margins. On every line of \(x\) its error is below \(0.905\). This
error also has zero sum, so its largest coordinate has modulus less
than one half. Hence \(G\) is the unique nearest rounding of \(x\)
and \(z\). The integer-grid transfer gives exactness, since
\(1/128<(1-0.905)^2\). [Projector bound and integer-grid transfer](fractional_energy_gap.md#a-linear-energy-gap-on-a-prescribed-rational-grid)

## A sharper bound on independent alternating cycles

Take \(z=x\) and suppose every line has at most two fractional
entries. Any nonintegral row \(i\) has two fractional entries adding
to one, in columns \(a,b\). Write \(d_i\) for their common distance
to \(1/2\), and let \(d_i=1/2\) on an integral row. Use the same
convention for the columns.

Suppose \(d_i\le1/8\). Outside at most four rows the entries in
columns \(a,b\) are already bits. At least \(n/2-2\sqrt E-4\) rows
therefore take opposite bits in those two columns, by the lower
bound on their squared distance. Each such row \(j\) differs from
\(i\). Put \(a_j=1/2-d_j\). Its deficit is
\(b_j=2a_j(1-a_j)\). When \(a_j\ge1/4\) its diagonal supplies
\(b_j^2\ge9/64\). When \(a_j<1/4\), round row \(j\) to bits and the
two fractional entries in row \(i\) to halves. Both margins stay
exact. The resulting inner product is a half-integer because the bits
in columns \(a,b\) differ. The change costs at most \(d_i+a_j\)
by the zero-sum estimate. Thus
\[
 b_j^2+2D_{ij}^2\ \ge\ (3a_j/2)^2+2(3/8-a_j)^2
                  \ \ge\ (18/17)(3/8)^2>9/64 .
\]
Summing the disjoint costs gives
\(E\ge(9/64)(n/2-2\sqrt E-4)\). This contradicts \(E<n/16\) for
\(n\ge256\). Transposition excludes a column with \(d_i\le1/8\)
as well. Rounding the two fractional entries on every line to
their nearest bits now preserves its margin and costs at most
\(1-2d_i<3/4\) in \(\ell_1\). Integer-grid transfer again applies,
since \(E<n/16\).

## What four-column parities add at degrees four and five

There is a separate sufficient condition when up to five entries per
line of \(z\) are fractional, with arbitrary remaining integer margins.
Form the sign matrix \(\sigma=1-2g\) from a nearest binary rounding
of \(x\). For every four columns drawn from the fractional support of
a row of \(z\), require
\[
       \left|v^{-1}\sum_j\sigma_{ja}\sigma_{jb}
                           \sigma_{jc}\sigma_{jd}\right|\le1/100 . \tag{4}
\]
Impose its transpose for each fractional column support. If
\(E\le n/1000\) and \(\epsilon\le1/200\), these tests suffice to
certify the same unique binary Hadamard rounding for all sufficiently
large \(n\). In particular no triple-pattern hypothesis is needed.

To prove this, fix a row \(z_i\) with fractional support \(S\) and let
\(\delta_j\) be the distance of \(z_i\cdot g_j\) from the integers.
The upper estimate used for (3) gives
\[
 \left(v^{-1}\sum_j\delta_j^2\right)^{1/2}
       \le \sqrt{(3E/2+1/4)/v}+\epsilon/2=:R.
\]
Here \((b_j+|D_{ij}|)^2\le(3/2)(b_j^2+2D_{ij}^2)\);
the omitted index \(i\) costs at most \(1/4\) in squared distance.
Therefore the mean of \(\cos(2\pi z_i\cdot g_j)\) is at least
\(1-2\pi^2 R^2\). The fractional coefficients \(z_{ia}\), \(a\in S\),
have integer sum \(H\), so this cosine is the real part of
\[
 (-1)^H\prod_{a\in S}
        \big(\cos(\pi z_{ia})-\mathrm i\,\sigma_{ja}\sin(\pi z_{ia})\big).
\]
Only even products of signs occur. Each two-column bias is
\(O((1+\sqrt E)/v)=o(1)\) uniformly: the rounded squared distance
\(N_{ab}\) differs from \(\|x_a-x_b\|_2^2\) by at most
\(2(\|x_a-g_a\|_1+\|x_b-g_b\|_1)\le8\sqrt E\), and the latter is
within \(2\sqrt E\) of \(n/2\). The expansion has at most ten pair
terms and five four-column terms, all with coefficients of modulus
at most one. Consequently
\[
   1-\prod_{a\in S}|\cos(\pi z_{ia})|
             \le 2\pi^2 R^2+5/100+o(1)<1/10
\]
for the stated constants and all sufficiently large \(n\). Write
\(d_a=\min(z_{ia},1-z_{ia})\). Since
\(\cos(\pi d_a)\le1-2d_a^2\le e^{-2d_a^2}\), the total row rounding
error is at most \(\sqrt{(5/2)\log(10/9)}<0.52\). The column estimate
is identical. Exact margins, uniqueness, and integer-grid transfer
now follow as in the proof of the first theorem.

Condition (4) is an extra observable. Pairwise unbiased signs can
obey an exact relation \(\sigma_a\sigma_b\sigma_c\sigma_d=1\), for
example under the uniform distribution on sign patterns with this
product. Then a row with four coefficients equal to \(1/2\) gives
integer inner products against every such pattern. Its fractional
mass cannot be detected by those pairwise sign moments alone.

These bounds certify rounding if a fractional process attains the
specified energy and line conditions. They do not prove that it does
so at every order.
