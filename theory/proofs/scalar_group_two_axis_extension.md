# Extending the grouped rows and columns together

At every sufficiently large multiple of four \(n\), use the parameters
\(n=\ell G+M\) of the [pointwise transfer](scalar_group_row_iteration.md).
Let \(F_r,F_c\) be sign frames of width \(M\), with \(u_r,u_c\ge1\)
mutually orthogonal rows respectively. One can construct a single
ordinary sign square of order \(n\) with the following prescribed parts.

* It keeps all \(\ell u_r\) grouped rows and adds one row perpendicular to them.
* It keeps all \(\ell u_c\) grouped columns and adds one column perpendicular to them.

The prescriptions agree at every crossing. A rational square of Gram
\(nI\) can have the same prescribed rows and columns. The input frames
can be fixed in advance. Their assignments to groups and their signs
are chosen jointly during the construction. In the ordinary sign square
the two added words can each be made perpendicular to every other
word on its axis, keeping all of the grouped rows and columns.

## The two matching conditions

The first \(\ell G\) labels on either axis are physical coordinates,
with group incidence matrix \(P=I_G\otimes{\bf1}_\ell\). The remaining
\(M\) labels on each axis are tail coordinates. Let \(X\) be the
physical square and \(B\) its action on group constants, so \(XP=PB\)
and \(X^{\mathsf T}P=PB^{\mathsf T}\). Write \(f_j,g_j\) for rows
of \(F_r,F_c\). Fix a tail row label \(a\) and tail column label \(b\).

Seek the extra row \(((Py_1)^{\mathsf T},t_1^{\mathsf T})\) at \(a\)
and the extra column with pieces \(Py_2,t_2\) at \(b\).
The \(y_i,t_i\) are sign words of lengths \(G,M\). For each \(j\)
on the row side match to a distinct group \(i\) satisfying
\[
          (y_2)_i (B y_1)_i=- (f_j)_b (f_j t_1).                 \tag{1}
\]
Assign \(f_j\) with sign \((y_2)_i(f_j)_b\) to this group. Its
\(b\)-entry now agrees with the extra column, and (1) says that
the extra row is perpendicular to every row of the group.
On the column side match each \(g_j\) to a distinct group \(i\) by
\[
          (y_1)_i (B^{\mathsf T}y_2)_i=- (g_j)_a (g_j t_2),     \tag{2}
\]
using the column tail \(g_j^{\mathsf T}\) with sign \((y_1)_i(g_j)_a\).
The same group may be used on both axes. The old row and column
assignments agree in the physical square \(X\). The only crossing
left is \((t_1)_b=(t_2)_a\).

## Enough groups for each signed score

For \((B,F_r)\) and \((B^{\mathsf T},F_c)\), independently construct
the biased sign words \(y_1,y_2\) and the fair sign words \(t_1,t_2\)
as in the [one-row matching proof](scalar_group_extra_row.md). Each
word has its own parity conditioning. Put \(L=\log M\) and
\(R=\sqrt{4ML}\). On either side there are at least \(M\) rows of
the coefficient matrix with score mean zero and a grid of target
means \(\zeta_i\) with magnitudes equally spaced from zero to \(R\).
Means here refer to the input before parity conditioning.

Fix signs \(\epsilon_i\) on the row labels of \(D=B\) or \(D=F_r\).
For \(r\equiv2\bmod4,\ |r|\le R\), count rows whose score is
\(\epsilon_i r\). The marginal probability is
\(4g_i(\epsilon_i r)+O(M^{-1}L^C)\), where \(g_i\) is the Gaussian
density with that row's mean and variance. The fourth central moment
of the count is \(O(ML^C)\), uniformly in \(\epsilon_i,r\).
In the [local probability proof](scalar_group_extra_row.md#local-probabilities-for-up-to-four-scores)
use the single target \((\epsilon_i r)_{i\in I}\) for each regular
tuple. Each singleton has leading term \(4g_i(\epsilon_i r)\).
The covariance and third-cumulant corrections depend on at most three
labels and cancel in the centered fourth moment with the same remainder
bound. The irregular tuple atom bounds and repeated-label calculation
also apply to signed targets. For rectangular \(F_r\) use Bessel's
inequality as in the pointwise transfer.

Condition on \(y_2\) for (1). On each zero-mean row the Gaussian
density at \((y_2)_i r\) is independent of that sign. The variance
comparison between \(M\) such rows and the \(u_r\le M\) rows of
\(F_r\) therefore has the same total error as in the one-row proof,
\(o(d/\sqrt{ML})\), where \(d=G-M\). This applies also to the fixed
signs \(-(f_j)_b\) on the right side.

For each signed level \(r\), there are \(\gg d/\sqrt L\) grid
indices with \(\big||\zeta_i|-|r|\big|\le\sqrt M\). On each such
index at least one sign of \((y_2)_i\) ensures
\(|\zeta_i-(y_2)_i r|\le\sqrt M\). Before its parity conditioning
the coordinates of \(y_2\) are independent with both sign probabilities
at least \(1/4\). A Chernoff bound gives a fixed positive fraction
with a suitable sign except with probability \(\exp(-c d/\sqrt L)\).
Conditioning on parity costs a bounded factor. A union bound gives
this property at every signed level, of which there are \(O(\sqrt{ML})\).
At each suitable index the signed marginal probability is
\(\gg M^{-1/2}\). Thus the conditional expected supply exceeds the
expected demand by \(\gg d/\sqrt{ML}\) throughout.

The signed fourth-moment bound and a union bound over levels give
failure probability \(O(M^{-1/2}L^{C'})\), including \(O(M^{-1})\)
for a target exceeding \(R\) in absolute value. This proves the
matching in (1). Interchanging the two samplers proves the same
bound for (2). Their failure probabilities add without an independence
assumption. Each designated bit of a fair word remains fair after
parity conditioning, and the two fair words are independent. Their
designated bits thus agree with probability \(1/2\). Sampling conditional
on that agreement at most doubles the failure bound. On success,
injection within each signed level gives both assignments.

## Completing the prescribed entries

The scalar Gram identities show that the old rows are mutually
orthogonal, and likewise the old columns. Equations (1) and (2)
supply the new same-axis orthogonalities. Filling every empty entry
with a sign gives an ordinary square containing both orthogonal
families. Alternatively, start with a rational square of Gram \(nI\),
match the prescribed rows by rational reflections and then match
the remaining parts of the prescribed columns. Their residual Grams
agree because their full Grams on those labels are \(nI\) and the
fixed rows coincide. [Rational completion proof](sign_core_orthogonal_completion.md)

Earlier extensions can be included among the input words of \(F_r,F_c\).
Every input word gives \(\ell\) descendants on its own axis. Thus the
additive terms in the [row iteration](scalar_group_row_iteration.md)
can be realized on both axes of a single square.

## Making the two new words perpendicular to every other label

Keep every prescribed word above, including the extra row \(a\) and
column \(b\). Put \(k=\ell d\), \(w=M+k\), \(q_c=M-u_c\) and
\(q_r=M-u_r\). The remaining
rectangle has width \(W=M+\ell(d+q_c)-1\) and height
\(H=M+\ell(d+q_r)-1\). We estimate how much of the inner product
with each new word has already been fixed.

For an unretained physical row in group \(i\), its inner product
with row \(a\) on the prescribed columns is the sum of
\(B_{ij}(y_1)_j\) over retained column groups \(j\), plus one
sign from column \(b\). Each omitted summand has magnitude at most
\(\ell\), and there are \(d+q_c\) of them. The absolute inner
product is therefore at most
\[
                    |(By_1)_i|+\ell(d+q_c)+1 .
\]
Before conditioning, the means of the scores \(By_1\) have maximum
magnitude at most \(\sqrt{wk}=o(M)\) by construction. Each score
is a sum of independent bounded variables with
\(\sum_j B_{ij}^2=w\sim M\). Hoeffding's inequality and a union
bound show that the maximum deviation from these means is
\(O(\sqrt{w\log M})\) with probability \(1-o(1)\). The parity and
crossing conditions cost only a fixed factor in probability.
The same bound holds for \(B^{\mathsf T}y_2\). We can thus require
both maxima to be \(o(M)\) on the same successful matching trial.

For a tail row \(s\ne a\), the two signs \((y_1)_i\) in a retained
column group cancel in the inner product. Those groups contribute
exactly \(\ell(F_c^{\mathsf T}F_c)_{as}\). Column \(b\) contributes
one sign. Since \(F_cF_c^{\mathsf T}=MI_{u_c}\), the matrix
\(MI_M-F_c^{\mathsf T}F_c\) is positive semidefinite with diagonal
\(q_c\). Its off-diagonal entries have magnitude at most \(q_c\).
Thus the absolute inner product already fixed is at most \(\ell q_c+1\).

Normalize row \(a\) and column \(b\) to ones by sign changes. For
each unprescribed row, the magnitude of its required sum in the free
rectangle equals the magnitude of the partial inner product just
estimated. We have therefore proved \(W-|s_i|\ge(1-o(1))M\)
for every required row sum \(s_i\). Transposition gives
\(H-|t_j|\ge(1-o(1))M\) for every required column sum \(t_j\).
Both \(H,W\ge M-1\), and \(M^2/n\to\infty\) in the pointwise
construction. These slacks exceed \(4n/H\) and \(4n/W\), respectively.
The [flow cut inequalities](partial_frame_margins.md#row-and-column-margins-in-the-free-rectangle)
now give a sign filling with every required sum. Reversing the sign
changes preserves all prescribed words and makes the two newly added
labels perpendicular to every other label on their respective axes.

For a bound entirely in terms of \(n\), the unconditional partial
Hadamard estimate supplies \(M/2-o(M)\) orthogonal sign rows at each
such \(M\). Use that many words on both axes. Since \(\ell M=n-w\)
and \(w=o(n)\), the resulting sign square contains at least
\(n/2-o(n)\) mutually orthogonal rows and as many mutually orthogonal
columns, with both of the added words perpendicular to every other
label on their respective axes. This holds at every sufficiently large
multiple of four. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

## What a sampler must change

When both input frames have all \(M\) rows, the prescribed groups on
the two axes already rule out a Hadamard completion. This holds for
every choice of their signs and assignments. In particular, randomizing
the remaining entries after the extension gives mixed pair failure
probability at least \(1/(n-1)\). If at most \(s\) physical labels
can be released per designated group on both axes, completion requires
\(s\ge(1/2-o(1))\sqrt\ell\). These bounds concern the entries fixed
by this construction.
[Gram and rank bounds](scalar_group_wings.md#how-large-is-the-gram-error-for-a-sign-filling) ·
[How many entries must be released](scalar_group_released_entries.md) ·
[Pair-count criterion](gram_pair_threshold.md#a-one-pair-target-for-a-distribution-on-full-sign-matrices)
