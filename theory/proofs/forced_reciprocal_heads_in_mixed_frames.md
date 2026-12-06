# The reciprocal heads are forced in the mixed conference frame

For the near-half frame in the [independent phase construction](independent_quaternary_panel_phases.md#mixing-four-choice-and-sixteen-choice-positions), all possible next rows can be listed without guessing their heads. At width $N=a+2h$ there are only $2h$ possible head lines. Every completion uses **each of these lines exactly once**. A standard corner calculation can therefore decide whether these particular native rows extend to a square. In general the same calculation requires the outside heads as input. [Earlier calculation with the two real panels supplied](quaternary_sources_at_odd_indices.md#an-exact-test-with-the-two-real-panels-fixed)

Let $C$ be a symmetric real conference matrix of order $a$, and $H$ a real Hadamard matrix of even order $h$. Take $0<k<h$ distinct rows of $H$ and write them, in order, as $K$. Suppose $a=h+k$ and $N=a+2h=2\bmod4$. The native rows form
\[
       P=[\,C+iI_a\mid B\,],\qquad
       B=\begin{pmatrix}H&H\\ K&-K\end{pmatrix}.
\]
Write $v=h-k=2h-a$. In the every-width construction $v=O(N^{21/40})$ and $a$ is just below $N/2$. These conclusions allow every symmetric conference donor and every choice of the $k$ rows for which the displayed hypotheses hold.

## All possible outside heads

The imaginary support of native row $s$ is the singleton $\{s\}$ in the head. An eligible fourth-root row, with imaginary support vector $w$, has odd weight since its distance to a native support is even. For any distinct native indices $s,t$ the [three-row identity](imaginary_entries_in_quaternary_sources.md#the-imaginary-supports-of-three-rows) gives $(w+e_s)\cdot(w+e_t)=1$ over $\mathbb F_2$. Hence $w_s=w_t$. After one row phase the entire head is real. Write it $e$, and let $g,g'$ be the imaginary parts of the two tail halves, as real column vectors. Native orthogonality gives
\[
           e_+=H(g+g'),\qquad e_-=K(g-g'),
\]
where $e_+$ consists of the first $h$ head signs. Since $\|e_+\|^2=h$ and $H^\mathsf TH=hI$, the integer vector $g+g'$ has squared norm one. Hence $g+g'=\pm e_c$ for one physical column $c$.

For a doubled label $j$ the two integers $u=(Hg)_j$ and $u'=(Hg')_j$ satisfy $u+u',u-u'\in\{\pm1\}$. One is therefore zero and the other is a sign. The parity of $(Hg)_j$ is independent of $j$ because every entry of $H$ is odd. The *same* one of $u,u'$ is zero on all doubled labels. With a common sign on the whole head we obtain
\[
              e=\begin{pmatrix}H[:,c]\\ \delta K[:,c]\end{pmatrix},
                    \qquad \delta\in\{1,-1\}.
\]
These are the $2h$ columns of $B$. They give distinct lines since the columns of $H$ are perpendicular and $k>0$. Some may have no eligible tail.

If a square exists, phase every added row to this convention. The added head matrix $E$ must satisfy $E^*E=2hI_a$ by the head column Gram. Write $n_{c,+},n_{c,-}$ for the numbers of rows with the two possible heads at $c$. On the first $h$ head coordinates this gives $H\operatorname{diag}(n_{c,+}+n_{c,-})H^\mathsf T=2hI$. The sums are thus two for every $c$. Between the first $h$ coordinates and any doubled coordinate the Gram is $H\operatorname{diag}(n_{c,+}-n_{c,-})K_j^\mathsf T=0$. Invert $H$ and use the nonzero entries of $K_j$ to see that the differences are zero. Therefore $n_{c,+}=n_{c,-}=1$. After a row permutation, **$E=B^\mathsf T$ is necessary**.

## Listing and assembling tails

Use the canonical order of the $2h$ heads and put
\[
     F=-B^\mathsf T(C-iI_a), \qquad L=F[:,1\!:\!h]\,H/h ,
\]
where the slice denotes the first $h$ columns. Row orthogonality with the native rows requires any outside tail $[Y_j,Z_j]$ to satisfy
\[
        Y_j+Z_j=L_j,\qquad
        (2Y_j-L_j)K^\mathsf T=F[j,h+1\!:\!a].
\]
These two equations also suffice once $Y_j,Z_j$ consist of fourth roots. For each physical position $s$, retain precisely those $z\in\mu_4$ for which $L_{js}-z\in\mu_4$. Let $V$ consist of the $v$ rows of $H$ omitted from $K$. Choose $v$ positions where the columns of $V$ are independent. Prescribing $Y_j$ there determines the whole tail by the second equation. This gives every possible row for that head in at most $4^v$ trials. The imaginary part of $L$ is two stacked copies of $I_h$. Thus on a possible row the sum $Y_{js}+Z_{js}$ is one of $0,\pm2$ away from its marker $c$, and is $\pm1+i$ at $c$.

Choosing perpendicular rows at *any specified $2h-3$ of the heads* suffices. Such a choice gives $N-3$ rows, and [the last-three theorem](quaternary_adjacent_column_completion.md) supplies the rest. Conversely any full square supplies the choices since every head is mandatory. If at least $2h-3$ of the exhaustive lists have at most two entries, this is a 2-SAT decision after the listings: every pair of incompatible choices excludes one joint assignment. A missing list also rules out a square. [Binary list selector](../code/quaternary_tail_candidates.py) · [Three-row recovery](../code/quaternary_simplex_completion.py)

There is a second finite test even for large lists. Denote the unknown $2h$-square tail by $W$ and its first $h$-square quadrant by $X$. Native row and column orthogonality give $WB^\mathsf T=F$ and $BW=F^\mathsf T$. Split $L$ into its top and bottom halves $L_+,L_-$. The row and column sums of each physical two-by-two cell force
\[
 W=
  \begin{pmatrix}
   X & L_+-X\\ L_+^\mathsf T-X & L_- - L_+^\mathsf T+X
  \end{pmatrix}.
\]
At each cell try the four possible entries of $X$ and discard those that give a non-fourth-root entry elsewhere in the cell. Put $D=(F[1\!:\!h,h+1\!:\!a]+L_+K^\mathsf T)/2$. Necessarily $XK^\mathsf T=D$ and $KX=D^\mathsf T$. Choose two column bases $I,J$ of $V$ and prescribe $X[I,J]$ from the retained lists. The column equations recover $X[:,J]$, and then the row equations recover $X$. For either step, to solve $Ky=r$ from values $y_T$ on a basis $T$, use
\[
 y_0=K^\mathsf T r/h,\qquad
 y=y_0+V^\mathsf T(V[:,T]^\mathsf T)^{-1}(y_T-y_0[T]).
\]
Indeed $KK^\mathsf T=hI$, and the columns of $V^\mathsf T$ span the null space of $K$. The final fourth-root and Gram checks decide each assignment. Distinct row and column bases can save work even though the equations for $X$ are related by transposition.

## How many entries need to be guessed?

Assign a position cost $\log_2 s$ if it retains $s$ options. Any impossible cell rules out the square immediately. The possible positive option counts are $1,2,4$. Each two-entry sum condition is the intersection of the four roots with a translated set of four roots. A nonzero translation leaves at most two, so an intersection of size at least three must leave all four.

For a single row, sorting positions by cost and taking the first linearly independent columns of $V$ produces a minimum-cost basis. At every cost threshold this choice has selected the full rank of the columns below that threshold. For a quadrant, write $c_{ij}$ for its cell costs. Apply the same rule first to row costs $\sum_j c_{ij}$, obtaining $I$, then to column costs $\sum_{i\in I}c_{ij}$, obtaining $J$. The cost of the resulting patch satisfies
\[
       \sum_{i\in I,j\in J}c_{ij}
            \ \le\ (v/h)^2\sum_{i,j}c_{ij}.
\]
To see why, give each basis $T$ probability $\det(V[:,T])^2/h^v$. Cauchy–Binet shows that these probabilities sum to one since $VV^\mathsf T=hI_v$. Every column has inclusion probability $v/h$. Indeed, varying its weight from one to $1+x$ changes the determinant of $VV^\mathsf T$ to $\det(hI_v+xww^\mathsf T)=h^v(1+xv/h)$ since that column $w$ has squared norm $v$. The coefficient of $x$ counts precisely the bases containing it. For any position weights the least basis cost is at most their expected basis cost. Apply this twice for the patch bound.

For head $j$ passing the coordinate checks, exactly $f_j=(\|\Re L_j\|^2-1)/4$ of its off-diagonal sums equal $2$ or $-2$. Each of these forces one choice. Its diagonal marker leaves two choices and the other off-diagonal sums leave four. The single-row algorithm therefore uses at most
\[
  2^{(v/h)(2h-1-2f_j)}
       =4^{\left(1-(1+\|\Re L_j\|^2)/(4h)\right)v}
\]
trials. For the quadrant, an off-diagonal sum $\pm2$ forces both entries on that physical row, and the known column sums then force the whole cell. Each cell contains only two row sums. Moreover,
\[
   \|\Re L\|_F^2=2h(a-1)
\]
because $\Re L=-B^\mathsf TC[:,1\!:\!h]H/h$, $BB^\mathsf T=2hI_a$, $C^\mathsf TC=(a-1)I_a$ and $HH^\mathsf T=hI_h$. Thus $\sum_j f_j=h(a-2)/2$, forcing at least $h(a-2)/4$ distinct off-diagonal cells. The $h$ diagonal cells each cost at most one bit. The total cost is at most $2h^2-ha/2$, and the number of quadrant assignments is at most
\[
               4^{(1-a/(4h))v^2}
                  =4^{(1/2+v/(4h))v^2}.
\]
This bounds the search needed to decide a given native frame. It gives no lower bound on the number of frames that extend.

At width fourteen a six-row native frame taken from the Paley matrix $C_{13}+iI$ has eight mandatory heads and exactly two eligible rows per head. The quadrant has eight forced off-diagonal cells. Its chosen $2\times2$ patch leaves only four assignments, and both algorithms recover a square. Changing the sign of one conference coordinate, on both axes of $C$ while keeping $B$ fixed, can destroy every eligible row. A separate calculation tries all $4^8$ possible tails in each case and recovers the head directly from the native equations. [Exact solver](../code/mixed_conference_completion.py) · [Independent replays](../tests/test_mixed_conference_completion.py)

## Sampling the mandatory heads

Let \(D_j\) be the list of eligible rows for head \(j\), in the physical
head gauge. Up to three specified heads can be left unexamined. An empty
list at an examined head excludes every completion of the native frame.
For each retained pair compute the exact probability \(p_{ij}\) that
independent uniform draws from \(D_i,D_j\) have nonzero inner product.
One may also pin a specific row and discard choices in other lists that
conflict with it, then recompute the probabilities for those restricted
lists.

Suppose \(k\ge2h-3\) heads remain and each incident sum
\(\sum_{j\ne i}p_{ij}\) is at most \(1/4\). Draw one row per head,
then redraw both endpoints of any conflicting pair. Conditional on
these lists and the chosen pin, this terminates almost surely with at
most \(4\sum_{i<j}p_{ij}\le k/2\) pair redraws in expectation.
The last-three theorem supplies any missing rows. Their forced heads
restore their phases and positions, yielding a full square in
canonical order. The estimate concerns the given lists; it gives no
probability that a choice of conference and Hadamard donors will pass
the test. [Pair resampling theorem](sections_of_sign_tensors.md#when-a-row-dependent-section-works)

In the order-14 control, all 28 unconditioned pair conflicts have
probability \(1/2\). Fixing one row leaves one row at each of the other
seven heads and every conflict probability drops to zero. The same
example recovers a square when three prescribed heads are never
enumerated. [Sampler](../code/mixed_conference_sampling.py) ·
[Finite replays](../tests/test_mixed_conference_sampling.py)
