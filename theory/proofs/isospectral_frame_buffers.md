# Releasing a prescribed frame below three eighths of the width

Fix \(\epsilon>0\), let \(4\mid n\), and put \(v=n-1\). For all
sufficiently large \(n\), the canonical squares for any two normalized
\(k\)-row orthogonal sign frames are joined by a continuous path in the
sign cube whenever \(r=k-1\le(3/8-\epsilon)n\). The path keeps both
design margins, the positive first row and column, and all singular
values. The initial frame may have no further perpendicular sign word.

Consequently, any such starting frame can reach a frame of height
\(n/2-O(n^{113/132+o(1)})\) at the same width along a path of
nonincreasing squared Gram energy. Take the first \(k\) rows of a
normalized near-half frame as the target of the constant-spectrum path,
then install its remaining rows one at a time. The original noninitial
rows may change. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6) ·
[Installing a specified row](prefix_gram_diffusion.md#installing-one-word)

## Putting the row directions on pairs of labels

Use the [canonical frame coordinates](isospectral_frame_repair.md#coordinates-for-a-normalized-frame).
Initially put both frames on the same \(r\) noninitial labels \(I\).
For \(r=0\) their squares coincide. The square \(X_1\) with only the
positive row prescribed has noninitial rows \(g_0=(1,-1/v,\ldots,-1/v)\).
Each endpoint has the form \(X_1+UB\), where \(U\) has centered
orthonormal columns on the \(v\) noninitial labels. The \(r\) rows of
\(B\) have length \(\sqrt n\), are mutually orthogonal, and are
perpendicular to \(\mathbf1_n,e_1\). Write \(P_i,Q_i\) for the two
sets of right rows. With \(p=r/v\) and \(\delta=\sqrt{1-p}\), their
entry magnitudes are at most \((1+1/v)/\delta\), strictly below
\(\sqrt2\) by a fixed margin here.

Choose a different unused partner for each label in \(I\). In column
\(i\) of \(W\) put \(c=1/\sqrt2\) at the installed label and \(-c\)
at its partner. Move \(U\) to \(W\) by multiplying \(xU+yW\) by
the positive inverse square root of its column Gram, with
\(x=1-t,y=t\). The [endpoint interpolation formulas](isospectral_frame_repair.md)
apply with this \(c\), since \(U^{\mathsf T}W=cM^{-1/2}\) for
\(M=I_r-J_r/v\). On installed labels the physical rows are convex
combinations of \(g_0\), the original row and the mean of the installed
rows, because \(c/\delta<1\). On any other label a noninitial entry
of the increment from \(X_1\) has magnitude at most
\[
 (1+1/v)\frac{q y+u x}{\sqrt{x^2+y^2+2qxy}},
 \qquad q=c/\delta,\quad u=p/(1-p).
\]
Both \(q,u\) lie below one by a fixed margin. The squared denominator
minus \((q y+u x)^2\) is
\((1-u^2)x^2+(1-q^2)y^2+2q(1-u)xy\), so the ratio is uniformly below
one. The factor \(1+1/v\) and the baseline magnitude \(1/v\) fit in
the slack for large \(n\). The first column stays fixed.

Throughout the rest of the path the square has the form \(X_1+AB\),
where \(A\) has centered orthonormal columns on the noninitial labels
and \(B\) has the right frame properties above. These conditions
preserve all margins and singular values, by orthogonality to the two
singular actions of \(X_1\).

## Three orders for the intermediate directions

We shall replace \(P\) by an orthogonal frame \(Z\), then \(Z\) by \(Q\),
one right row at a time. The order in which we *choose* the \(Z_i\)
may differ from both replacement orders. For each \(i\) define three
ranks, each running from 0 to \(r-1\) exactly once.

- \(a_i\) counts the old rows still present just after inserting \(Z_i\)
  in the first replacement order.
- \(b_i\) counts the final rows already present just before removing
  \(Z_i\) in the second replacement order.
- \(d_i\) counts the intermediate rows already constructed when we
  choose \(Z_i\).

Any three permutations serve. Insert in decreasing order of \(a_i\),
remove in increasing order of \(b_i\), and construct in increasing
order of \(d_i\). Choose \(Z_i\) perpendicular to \(\mathbf1_n,e_1\),
the indicated \(a_i\) old rows, the \(b_i\) final rows and the \(d_i\)
previously constructed intermediates. The available dimension is at
least \(n-2-a_i-b_i-d_i\). Every state before and after a replacement
is then an orthogonal frame.

For \(s\) indices, three permutations of \(0,\ldots,s-1\) can be
chosen with every sum equal to \(3(s-1)/2+O(1)\), with an absolute
error. For \(s=2m+1\), take \(i\), \(j=(i+m)\bmod(2m+1)\), and
\(3m-i-j\). The sums \(i+j\) cover \(m,\ldots,3m\), since the two
pieces of the cyclic shift supply the two parities. For even \(s\),
delete one index from the construction of size \(s+1\) and close
the gap in each rank list. Each sum changes by at most three. An empty
group needs no construction.

Assign two labels to \(L=r-H\) intermediate rows and four labels to
the other \(H\). If \(r\le n/4\), set \(H=0\). Otherwise take \(H\)
to be the integer part of the midpoint between \(\max(0,3r-n)\)
and \(n/2-r\). These endpoints are separated by at least
\(\min(n/8,4\epsilon n)\), and \(0\le H\le r\).
In each of the first two rank lists give the group of size \(H\) the
high interval \(L,\ldots,r-1\); in the third give it the low interval
\(0,\ldots,H-1\). The group of size \(L\) takes the complementary
intervals. In each group apply the three-permutation construction,
adding the starting point of each assigned interval. Thus
\[
 \begin{aligned}
 a_i+b_i+d_i&\le 3r/2-H/2+O(1)
                &&\text{in the two-label group},\\
 a_i+b_i+d_i&\le 2r-H/2+O(1)
                &&\text{in the four-label group}.
 \end{aligned}
\]
The first bound is below \(n/2\) by a fixed multiple of \(n\), and the
second is below \(3n/4\) by a fixed multiple of \(n\). When \(H=0\),
only the first bound is needed, and it is at most \(3n/8+O(1)\).

A vertex of the unit cube section of a \(D\)-dimensional subspace has
at least \(D\) saturated coordinates. Otherwise a nonzero vector in
the subspace fixing those coordinates would allow movement in both
directions from the vertex. Rescale the vertex to length \(\sqrt n\)
to obtain a vector of maximum entry magnitude at most \(\sqrt{n/D}\).
Use such a vector for each \(Z_i\). Its entry magnitudes are strictly
below \(\sqrt2\) in the first group and strictly below two in the
second, with slack depending only on \(\epsilon\).

## Rotating one right row at a time

For each index assigned four labels choose a new disjoint pair, with
the unit pattern \(+1/\sqrt2,-1/\sqrt2\). Rotate the old pair direction
toward the new one through angle \(\pi/4\). The four coefficients now
have magnitude \(1/2\). During this widening none exceeds
\(1/\sqrt2\), which fits every initial or final right row by the
endpoint bound. We use \(2r+2H\) labels, below \(v\) by a fixed
multiple of \(n\). On 32 unused labels let \(\gamma\) have equally
many entries \(+1/\sqrt{32}\) and \(-1/\sqrt{32}\).

Consider a replacement with right endpoints \(s,t\). They are both
perpendicular to the other current rows and the base directions, and
their entry magnitudes fit the assigned block with fixed slack. First
rotate the active left block direction onto \(\gamma\) by a quarter
circle, keeping the right row fixed. Their supports are disjoint, so
coefficients on the old block only decrease, and those on the new
block have magnitude at most \(1/\sqrt{32}\). All other blocks stay
fixed.

The two right endpoints need not be perpendicular to each other.
Choose \(h\) of length \(\sqrt n\) perpendicular to both, to the other
\(r-1\) current rows, and to \(\mathbf1_n,e_1\). The available
dimension is at least \(n-r-3\). The cube-section bound gives maximum
entry magnitude below two for large \(n\). Rotate \(s\) through \(h\)
to \(t\), using an orthogonal quarter circle for each part. Each right
entry has magnitude at most \(\sqrt{2^2+2^2}\), so on the reserved
labels the physical increment has magnitude at most \(1/2\). Now
reverse the left rotation with \(t\) in place. Each unchanged block
has just one active right row and obeys the entry bound already proved,
including the baseline \(1/v\). After the two replacement sequences
shrink each enlarged block back to its original pair and reverse the
endpoint interpolation for the final frame.

If the target label set differs from the original one, first place the
target words on the original set, preserving the intended assignments
on the intersection. Move each remaining target word to its still
vacant intended label by the
[one-row isospectral exchange](isospectral_row_exchange.md).
Its hypothesis \(r\le n/2-3\sqrt n\) holds for all sufficiently large
\(n\) in this range. Throughout the resulting exchange path the
squared Gram energy is \(n^2(n-k-1)\). The optimal range for such
paths is unknown.

To run the repair as a continuous diffusion, parameterize each of its finitely many
smooth arcs on \([0,1]\). Starting at zero, use the absolute value of a scalar
Brownian motion for the arc parameter and stop it on first hitting one.
This stop is almost surely finite. Use fresh Brownian motion for the next
arc. Backtracking on an arc costs no energy because its spectrum is constant.
After reaching the chosen near-half prefix, the [monotone installation with
drift](prefix_gram_diffusion.md#installing-one-word) installs the remaining
specified rows. This controlled diffusion uses the near-half frame as input.
The probability that the [uniform next-row diffusion](coordinated_margin_diffusion.md#a-diffusion-with-decreasing-energy-along-every-path)
finds a frame of the same height by itself is a separate question.
