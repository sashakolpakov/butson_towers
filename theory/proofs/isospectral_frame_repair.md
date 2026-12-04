# Connecting partial Hadamard frames at constant Gram energy

Let \(4\mid n\), and prescribe \(k\) perpendicular sign rows of length
\(n\) at distinct physical labels, including row one. Normalize the
first row and column to be positive. For a frame \(P\), write \(X(P)\)
for the square obtained by filling its unused rows with their canonical
mean. If \(n\ge144\) and \(k-1\le(n-1)/4\), **any two such squares
\(X(P),X(Q)\) can be joined inside the sign cube with every singular
value fixed**. The path keeps the positive first row and column and all
normalized design margins. The two frames can occupy different labels.

The path releases the noninitial rows of \(P\), even if no further
sign word is perpendicular to \(P\). Its constant squared Gram energy
is \(n^2(n-k-1)\). The endpoints carry the stated sign frames, and the
other rows can be fractional.

## Coordinates for a normalized frame

Put \(v=n-1\), \(r=k-1\). When \(r=0\) both endpoints are the same.
Assume \(r>0\). In the square \(X_1\) for the first row alone, each
remaining row is \(g_0^{\mathsf T}=(1,-1/v,\ldots,-1/v)\).
For \(X(P)\) the free row is \(g^{\mathsf T}\), where
\(g=(nI-P^{\mathsf T}P)e_1/(n-k)\). The row sums of a normalized
square are \(n,0,\ldots,0\), and the column sums are the same. In
binary coordinates its \((n-1)\)-square core therefore has both margins
\(n/2-1\). The normalized Gram \(X(P)X(P)^{\mathsf T}/n\) is a
projector of rank \(k+1\). [Canonical mean and Gram](prefix_gram_diffusion.md#the-center-for-a-given-prefix)

For now put both frames on the same set \(I\) of \(r\) noninitial
labels, in the same label order. Let \(E\) consist of their coordinate
vectors in \(\mathbb R^v\), and set
\[
 C=E-\mathbf1_v\mathbf1_r^{\mathsf T}/v,\qquad
 M=C^{\mathsf T}C=I_r-J_r/v,\qquad U=CM^{-1/2}.
\]
A \(v\)-row left factor is extended by a zero in physical row one.
The columns of \(U\) are orthonormal and centered. On \(I\) its rows
form \(M^{1/2}\). On the other labels its rows are
\(-\mathbf1_r^{\mathsf T}/(v\delta)\), where
\(p=r/v\) and \(\delta=\sqrt{1-p}\).

Let \(T\) have as rows the \(r\) prescribed sign words on \(I\) minus
\(g_0^{\mathsf T}\). Then
\[
            X(P)=X_1+UB_P,\qquad B_P=M^{-1/2}T .
\]
Indeed the increment gives \(T\) on \(I\), has zero column sums and is
constant across the remaining free labels. Its rows have zero initial
entry and zero coordinate sum. Orthogonality of the prescribed words
gives \(TT^{\mathsf T}=nM\). In detail, each noninitial word \(u\)
satisfies \(u_1=1\), \(\mathbf1^{\mathsf T}u=0\) and
\(u^{\mathsf T}g_0=\|g_0\|^2=n/v\). Thus the rows of \(B_P\) are
orthogonal of length \(\sqrt n\). Since \(M^{-1/2}\) is nonnegative
entrywise and has all row sums \(1/\delta\), we have the common
entry bound
\[
              \|B_P\|_{\max},\ \|B_Q\|_{\max}
                    \le b:=(1+1/v)/\delta.                       \tag{1}
\]

In any expression \(X_1+AB\) below, \(A\) has centered orthonormal
columns supported off row one, and \(BB^{\mathsf T}=nI_r\). Each row
of \(B\) is perpendicular to \(\mathbf1_n,e_1\). These conditions
preserve the margins and normalization. They make \(X_1^{\mathsf T}A=0\)
and \(X_1B^{\mathsf T}=0\), so the added \(r\) singular values are all
\(\sqrt n\), perpendicular on both axes to the two singular actions
of \(X_1\). This proves the spectrum and energy assertions as soon as
the entries of the path have been checked.

## Moving each row direction onto four labels

Choose disjoint sets of four labels among the \(v\) noninitial labels,
each containing exactly its own member of \(I\). There is room because
\(4r\le v\). In column \(j\) of \(W\) put \(c=1/2\) at its installed
label, and put \(c,-c,-c\) at the other three labels in its set. All
other entries are zero. The columns of \(W\) are centered and orthonormal,
and \(U^{\mathsf T}W=cM^{-1/2}\).

Keep \(B=B_P\) and move \(A\) from \(U\) to \(W\) by taking the matrix
\(xU+yW\) times the inverse square root of its column Gram, with
\(x=1-t,\ y=t,\ 0\le t\le1\). The Gram has positive eigenvalues on
\(\mathbf1_r^\perp\) and on the line spanned by \(\mathbf1_r\), respectively given by
\[
           a_0=x^2+y^2+2cxy,\qquad a_1=x^2+y^2+2cxy/\delta .
\]
Here and below the formulas also apply for \(r=1\), when the first
subspace has dimension zero.

To check the cube on \(I\), write \(\bar T\) for the mean row of \(T\).
At installed label \(j\), the increment to the baseline row is
\[
       d_0 T_j+(d_1-d_0)\bar T,\qquad
       d_0=F(c),\quad d_1=F(c/\delta),\quad
       F(z)=\frac{x+zy}{\sqrt{x^2+y^2+2zxy}} .
\]
This follows by multiplying the two scalar actions of \(A\) by those
of \(M^{-1/2}\). For \(0\le z\le1\), \(F\) increases and is at most
one. Its derivative is \(y^2(y+zx)/(x^2+y^2+2zxy)^{3/2}\).
Since \(c/\delta<1\), the row is a convex combination of its original
sign row, the mean of all installed noninitial sign rows, and \(g_0\).

At another label the row of \(W\) is either zero or \(\sigma c e_j^{\mathsf T}\),
where \(\sigma=\pm1\). The increment there is
\[
 \sigma cy\left(\frac{T_j}{\sqrt{a_0}}+
       \left[\frac1{\delta\sqrt{a_1}}-\frac1{\sqrt{a_0}}\right]\bar T\right)
       -\frac{xp}{\delta^2\sqrt{a_1}}\bar T ,
\]
with the first term omitted at a zero row of \(W\). The bracket is
nonnegative since \(\delta^2a_1\le a_0\). Every increment has initial
entry zero. Its other entries have absolute value at most
\[
 (1+1/v)\frac{cy/\delta+xp/\delta^2}{\sqrt{a_1}}
 \ \le\ (1+1/v)\sqrt{c^2/\delta^2+p^2/\delta^4}
 \ \le\ (1+1/v)\,2/3 .
\]
We used \(a_1\ge x^2+y^2\) and \(p\le1/4\). Adding the baseline
magnitude \(1/v\) keeps these entries in the cube. The reverse path
with \(B_Q\) obeys the same bounds.

## Changing the right directions

With \(A=W\), it suffices to control one row of \(B\) at a time
because every nonzero row of \(W\) has just one entry of magnitude \(1/2\).
Starting with \(B_P\), replace its rows in order by auxiliary rows.
At step \(j\), consider the space perpendicular to all \(r\) current
rows, to all \(r\) rows of \(B_Q\), and to \(\mathbf1_n,e_1\).
Its dimension is at least \(d=n-2r-2\). In that space one can choose
\(z_j\) with \(\|z_j\|_2=\sqrt n\) and
\(\|z_j\|_\infty\le\sqrt{n/d}\). A vertex of the subspace section of
\([-1,1]^n\) has at least \(d\) saturated coordinates, since otherwise
a nonzero direction preserving them would permit movement in both
directions. Rescale such a vertex to obtain \(z_j\).

Let \(u\) be the old row at this step. Use the quarter circle
\(\cos\theta\,u+\sin\theta\,z_j\), \(0\le\theta\le\pi/2\).
Perpendicularity to the entire current frame keeps the length and all
cross products correct during the rotation. Each new row is also
perpendicular to \(B_Q\). Once all replacements are made, rotate these
auxiliary rows in turn to their corresponding rows of \(B_Q\).
At each step the other rows are perpendicular to both endpoints.

Along these arcs every row entry has absolute value at most
\(\sqrt{b^2+n/d}\). Since \(4\mid n\) and \(4r\le n-1\), we have
\(r\le n/4-1\) and \(d\ge n/2\). The absolute value of a noninitial
entry of \(X_1+WB\) is therefore at most
\[
                  \frac1v+\frac12\sqrt{\tfrac43(1+1/v)^2+2}<1
                        \qquad(n\ge144).
\]
Together with the two left paths, this connects \(X(P)\) to \(X(Q)\)
at the specified common labels.

## Moving the labels and continuing the frame

Let \(I_P,I_Q\) be the actual sets of noninitial labels. Temporarily
place the words of \(Q\) on \(I_P\). Keep the intended labels on
\(I_P\cap I_Q\) and match \(I_P\setminus I_Q\) bijectively with
\(I_Q\setminus I_P\). After the common-label construction, move each
matched word to its intended, still vacant label while fixing the
other \(k-1\) prescribed rows. Both endpoints of each move are the
canonical matrices for the resulting labeled frames. The
[one-row exchange](isospectral_row_exchange.md) permits this at
constant energy with all margins and singular values fixed, since
\(k-1=r\le n/2-3\sqrt n\) for \(n\ge144\).

At every sufficiently large multiple of four \(n\), Graham and Shparlinski
give a partial Hadamard frame of height at least
\(n/2-O(n^{113/132+o(1)})\). Normalize such a frame and take any
\(k\) of its rows including the positive first row. From **every**
canonical \(k\)-frame in the range of this theorem, even one admitting
no further perpendicular word, the path reaches those \(k\) rows.
Install the remaining supplied rows successively at unused labels.
The straight rank-one installation preserves both margins and the cube
and decreases the squared Gram energy by \(n^2\) at each completed row.
Thus the entire path to the near-half frame has nonincreasing energy.
The original noninitial rows are allowed to change. The argument also
applies to any taller frame available at the same order, including a
full matrix if one is given. [Graham and Shparlinski, §3, p. 6](https://arxiv.org/pdf/0709.2704#page=6) · [One-row installation](prefix_gram_diffusion.md#installing-one-word)
