# Rounding a fractional core with line deficits at most 11/20

Let \(n=4m\), \(v=n-1\), and let \(x\) be a real \(v\times v\) matrix with
entries in \([0,1]\) and all row and column sums \(2m-1\). For a line
\(a\) (a row or a column) write \(b(a)=\sum_j a_j(1-a_j)\).

**Theorem.** Suppose every line has \(b(a)\le 11/20\), and the inner
product of every pair of distinct rows and every pair of distinct
columns differs from \(m-1\) by less than \(1/1000\). Then rounding
each entry to the nearest bit gives a Hadamard core at order \(n\).
The same conclusion holds with \(11/20+10^{-5}\) in the hypothesis.

The obstruction to a rounding error is local. Two rows that each have
exactly two half entries and otherwise consist of bits cannot have an
integer inner product if their half entries share a column. One shared
half gives a quarter-integer at distance \(1/4\) from the integers. With
both halves shared, their contribution is \(1/2\) and all remaining
products are integers. The proof finds such a pair whenever a line
has appreciable rounding error.

## Quantizing a line

For a single entry let \(d=\min(a_j,1-a_j)\), and round it to \(1/2\)
if \(d>1/4\), otherwise to the nearest bit. Write \(w\) for the absolute
error of this quantization, \(L=\sum d\) for the error of binary rounding,
and \(q=\sum w\) for the error of quantization. Then
\[
 e=2b-L=\sum d(1-2d)=\sum w(1-2w),\qquad q\le 2e .
\]
If \(e<1/4\), then \(q<1/2\). The quantized line has the original
integer sum, since its sum is a multiple of \(1/2\). Its signed errors
sum to zero, so every \(w\le q/2\) and
\[
                           e\ge q(1-q).
\]
Each line has at most two entries quantized to halves, since three
would contribute more than \(9/16\) to \(b\). Whenever the quantized
margin is exact, the number of halves is even.

## Two overlapping rows

Use the slightly larger deficit bound \(b\le0.55001\) throughout.
Suppose a row has \(L\ge0.999\). Then \(e\le0.10102\), so \(q<0.115\)
by \(e\ge q(1-q)\) and \(q<1/2\). It has exactly two half entries,
since with none we would have \(q=L\). Write their distances to \(1/2\)
as \(s\le s'\) and let \(T\) be the sum of the other entries' rounding
distances. The formulas \(L=1-s-s'+T\) and \(q=s+s'+T\) give
\(4s\le q+0.001<0.116\).

Consider the column containing the entry with offset \(s<0.029\).
In any integer-sum line containing an entry at distance \(d\) from
the integers, the remaining entries have total distance at least
\(d\), by the triangle inequality modulo one. Hence this column has
\(L\ge1-2s\), \(e<0.15802\), and \(q<0.198\). Its quantized margin is
exact, so it contains a second half. Its offset \(t\le q/2<0.1\).
This locates a second row sharing a half with the first.

Put \(d=1/2-t>2/5\) on the shared column in the second row. If
every other entry had distance at most \(1/4\) to the bits, their
distances would still sum to at least \(d\). Reduce these distances
to total exactly \(d\). This only lowers their contributions to \(b\).
At this total, the sum of their squares is at most
\(1/16+(d-1/4)^2\), by filling one coordinate up to \(1/4\) before the
next. It follows that
\[
 b\ge d(1-d)+d-1/16-(d-1/4)^2
      =5d/2-2d^2-1/8\ge0.555,
\]
a contradiction. Thus the second row also has exactly two half
entries. Let \(u\le1/4\) be the other offset and let \(T\) now be the
total distance to bits on its remaining entries. Since a remaining
entry contributes at least \(3d_j/4\) to the deficit,
\[
             T\le (4/3)(0.05001+t^2+u^2)<0.164.
\]
The quantized sum is an integer and its distance from the true margin
is at most \(t+u+T<1\). The margin is therefore exact, giving
\(T\ge|u-t|\). Also \(T(1-T)\le\sum d_j(1-d_j)\le0.05001+t^2+u^2\)
over the remaining cells. These inequalities force \(u<0.23\).
Indeed, if \(u\ge0.23\), then \(0\le u-t\le T<1/2\) would give
\[
 (u-t)(1-u+t)-t^2-u^2\le0.05001.
\]
On \(0.23\le u\le1/4\), \(0\le t\le0.1\), the left side increases in
\(u\) and decreases in \(t\). Its minimum there is \(0.0502\). Using
\(u<0.23\) in the preceding bound on \(T\) now gives \(T<0.151\).

Let \(a,b\) be the two true rows and \(A,B\) their quantizations.
In \((a-A)\cdot b\) subtract \(1/2\) from each entry of \(b\), since the
error has zero sum. This gives an absolute bound \(0.115/2\).
In \(A\cdot(b-B)\) likewise subtract \(1/2\) from \(A\). The coefficient
on the shared column is then zero, removing the error \(t\). This term
has modulus at most \((u+T)/2\). Together the two errors are less than
\((0.115+0.23+0.151)/2=0.248\). The assumed Gram bound would put
\(A\cdot B\) within \(0.249\) of the integer \(m-1\). This contradicts
the quarter-integer obstruction.

It follows that every row has \(L<0.999\), and transposition proves
the same for the columns. Binary rounding now preserves every integer
margin. In particular a tie is impossible, since a line containing
one has \(L\ge1\). For a pair of rounded rows the change in their
inner product is less than \(0.999\), by the same zero-sum comparison.
The rounded inner product is an integer at distance strictly below one
from \(m-1\), so it equals \(m-1\). This proves the theorem.

## A scalar stopping test

Suppose a process on these cores keeps every row and column deficit
within \(o(1)\) of the same number and every off-diagonal Gram defect
within \(o(1)\) of zero, uniformly at the observation times in question.
If one observed line has deficit at most \(11/20\), all deficits are
at most \(0.55001\) for sufficiently large \(n\), so direct rounding
recovers a Hadamard matrix. The hypotheses also pass to a limit point
when the bounds hold throughout the trajectory. The all-order
fractional starting frames have equal singular values on the contrast
space, but their known deficit bound alone does not show that a line
reaches this stopping value. [Fractional starting frames](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values)
