# A perpendicular row with a rational head close to signs

For every sufficiently large multiple of four \(n\), choose the Hadamard
orders \(a+b=n\) with \(d=b-a\asymp n^{21/40}\) supplied by the
[near-half splitting theorem](partial_row_join.md). Take **any** real
Hadamard matrices \(A,H\) of those orders. One can choose, order and sign
\(a\) distinct rows of \(H\) to form \(B\), and find
\(y\in\{-1,1\}^b,\ z\in\{-1,1\}^a,\ x\in\mathbb Q^a\) such that
\[
       Ax+By=0,\qquad \|x\|_2^2=a,\qquad
       \|x-z\|_2^2\ll 1+\log\log n .
\]
Thus \((x,y)\) has squared norm \(n\) and is perpendicular to all \(a\)
sign rows of \([A\ B]\). For any fixed \(\epsilon>0\), at most
\(O((1+\log\log n)/\epsilon^2)\) coordinates of the head are farther
than \(\epsilon\) from their assigned signs. The theorem leaves open
whether every coordinate can be made a sign. If the representatives of
the two donor equivalence classes may be changed, column sign changes
can carry the target \((z,y)\) to any prescribed sign word.

## Choosing a larger list of scores

Write \(L=1+\log\log b\). Normalize the donors and draw \(z,y\)
independently and uniformly among the sign words of odd weight (the
weight counts minus signs). Every score in \(Az\) and \(Hy\) is two
modulo four. Normalization costs no generality: signing or permuting
columns just transports the sampled words, and row signs and
permutations can be absorbed into the choice of \(B\) and the row
ordering of the join.

Let \(Q=\Phi^{-1}\) be the standard normal quantile and set
\(q_{j,u}=Q((j-1/2)/u)\). For a sorted score list \(S_{(j)}\) from
either source of order \(u\), the
[scalar score estimate](scalar_hadamard_scores.md) and Markov's
inequality give, simultaneously with probability at least \(3/4\),
\[
             \sum_{j=1}^u(S_{(j)}-\sqrt u\,q_{j,u})^2\le K u L
             \qquad (u=a,b) .                                  \tag{1}
\]
Here and below the constants are independent of the two source
matrices. Conditioning a uniform word to have odd weight costs at
most a factor two in the expected nonnegative transport error.
Passing from the normal law to its \(u\) midpoint quantiles costs
\(O(1/u)\) in squared Wasserstein distance. Indeed
\(vQ'(v)\) is bounded on \(0<v\le1/2\) by the normal tail bound.
On each cell other than the two end cells its contribution to the
mean squared quantile error is \(O(1/(u\min(j,u+1-j)^2))\).
On the first cell use \(|Q(v)-Q(1/(2u))|\ll|\log(2uv)|\) and
integrate its square. Symmetry deals with the last cell.

Fix a sufficiently large absolute constant \(C\), specified below,
and take \(r=\lceil C\sqrt{bL}\rceil,\ m=a+r\). For all sufficiently
large \(n\), \(r<d\). We first keep \(m\) scores from the sorted
\(b\)-list. For each \(1\le j\le m\) take the rank nearest to
\[
       \psi(j)=\tfrac12+b\Phi\bigl(\sqrt{m/b}\ q_{j,m}\bigr),
\]
breaking ties consistently. These are distinct ranks between \(1\)
and \(b\). Indeed \(\psi(1)\ge1,\ \psi(m)\le b\), and its derivative
on \([1,m]\) is
\[
       \sqrt{b/m}\exp\bigl((1-m/b)q_{j,m}^2/2\bigr)=1+o(1)
\]
uniformly, with lower bound \(\sqrt{b/m}>1\). We used
\(\max_j q_{j,m}^2=O(\log b)\) and \(d\log b=o(b)\).
Denote the retained scores in order by \(v_1,\ldots,v_m\).
Rounding the indicated real ranks shifts the corresponding normal
scores by \(O(\sqrt b/\min(j,m+1-j))\), since
\(|Q'(v)|\ll1/\min(v,1-v)\) and the distinct rounded ranks are
at least \(j\) positions from the lower edge and \(m+1-j\) from
the upper edge, counting the rank itself. Summing the squared
shifts and restricting (1) gives
\[
                  \sum_{j=1}^m(v_j-\sqrt m\,q_{j,m})^2
                     \ll bL.                                    \tag{2}
\]
The constants in this bound do not depend on \(C\) for sufficiently
large \(n\). The midpoint estimate also gives
\(\big|(\sum_j m q_{j,m}^2)^{1/2}-m\big|=O(\sqrt m)\) by
comparison with the standard normal second moment. Hence the
integer \(M=\sum_j v_j^2\) satisfies
\[
                          |M-m^2|\le K_1 b^{3/2}\sqrt L .        \tag{3}
\]

## Removing exactly the required square mass

We must remove \(r\) scores with squared sum \(M-a^2\). At a positive
level \(4k+2\) write \((4k+2)^2=4+32T_k\) with
\(T_k=k(k+1)/2\). The target triangular sum is the integer
\[
                r\theta=(M-a^2-4r)/32 .
\]
In fact \(M\equiv4m\bmod32\), and \(4a-a^2\) is divisible by
32 since \(a\) is divisible by four. Choose \(k_0\) with
\(T_{k_0}\le\theta<T_{k_0+1}\). By (3),
\[
          32\theta=2a+r-4+O(K_1 b/C).
\]
Thus \(k_0\) lies in a deterministic interval about \(\sqrt{2b}/4\)
of radius \(O(K_1\sqrt b/C)+o(\sqrt b)\). In particular all the
positive levels used below lie strictly between \(\sqrt b\) and
\(2\sqrt b\) once \(C\) is large.

The [positive-level count for the larger source](partial_row_join.md#hitting-the-exact-norm-by-choosing-which-rows-to-omit)
gives, at each such fixed level, mean at least \(2\gamma\sqrt b\)
and variance \(O(\sqrt b)\) for the number of its occurrences in
\(Hy\). Enlarge the deterministic interval of possible \(k_0\) by
\(O(b^{1/4}+r/\sqrt b+1)\) on both sides, with constants sufficient
for the choices below. A union bound and Chebyshev's inequality put
the probability that any of these levels has fewer than
\(\gamma\sqrt b\) occurrences at \(O(K_1/C)+o(1)\). Fix \(C\) large
enough to make this probability less than \(1/4\). Thus with positive
probability both (1) and all these level counts hold, even though the
choice of \(k_0\) depends on \(M\).

The initial rank selection keeps at least \(\gamma\sqrt b/3\) copies
of each of these levels for large \(b\). To see this, (1) implies
convergence of the full standardized \(b\)-list to the normal law.
In particular fixed positive fractions of its scores are below
\(\sqrt b\) and above \(2\sqrt b\). The levels in question occupy
consecutive blocks of ranks between the first and last selected
ranks, since \(\psi(1)=o(b)\) and \(b-\psi(m)=o(b)\). The gap between
successive rounded ranks is at most two by the derivative bound.

Here is an integer selection using those retained copies. Choose the
least \(J\ge0\) such that \(R=4^{J+1}-1\ge2\sqrt b\). At each of
the offsets \(u=1,2,\ldots,2^J\) that are powers of two, reserve
three disjoint groups of four scores. A group has two center scores
at \(k_0\), one at \(k_0-u\), and one at \(k_0+u\). We will remove
two scores from each group. Removing the two outer scores instead
of the two centers increases the triangular sum by
\[
                      T_{k_0-u}+T_{k_0+u}-2T_{k_0}=u^2 .
\]
Thus the \(g=3(J+1)\) groups can supply every integer from
\(G=2gT_{k_0}\) through \(G+R\), by the base-four digits of the
desired increment. These groups use \(O(\log b)\) copies of the center.
Their largest offset is \(O(b^{1/4})\).

We still need \(s=r-2g\) scores. After the reservations each relevant
level has at least \(c\sqrt b\) unused copies for some absolute
\(c>0\). Take a consecutive window of levels of radius
\(h=4+\lceil2s/(c\sqrt b)\rceil\) about \(k_0\), and sort the unused
scores in that window. There are at least \(s\) at levels at most
\(k_0-1\) and at least \(s\) at levels at least \(k_0+2\).
Each score on the lower side has triangular value at most
\(\theta-k_0\), and each on the upper side has value at least
\(\theta+k_0\). Since
\(|G-2g\theta|\le2g(k_0+1)\), \(s\gg g\), and
\(s k_0\gg R\), the least and greatest sums of \(s\) values bracket
the whole interval \([r\theta-G-R,r\theta-G]\).
Advance the rightmost selected index through successive positions
to its largest possible value, then the next rightmost, and continue.
Each move increases the sum by at most \(k_0+h+1<R\), as every level
in the window has unused copies. Some selection therefore enters the
displayed interval. Complete its sum to \(r\theta\) using the reserved
groups. We have removed exactly \(r\) scores, all from positive levels
between \(\sqrt b\) and \(2\sqrt b\); the \(a\) survivors have squared
sum exactly \(a^2\).

## Matching the surviving scores to the smaller source

Let \(i_j\) be the original \(m\)-list rank of survivor \(j\), for
\(1\le j\le a\). By (2), \(v_i/\sqrt m\) converges in distribution
to the standard normal. Every removed score therefore had rank
between \(\delta m\) and \((1-\delta)m\), for an absolute
\(\delta>0\): for large \(b\) there are positive fractions of
standardized scores below \(1/2\) and above \(3\). Consequently
\(i_j=j\) for \(j/a<\delta/2\), and \(i_j=j+r\) for
\(j/a>1-\delta/2\). In the remaining range \(|i_j-j|\le r\).
It follows uniformly that
\[
                         |q_{i_j,m}-q_{j,a}|=O(r/a).
\]
In the central range this uses boundedness of \(Q'\) on a compact
subinterval of \((0,1)\). In the lower tail the two quantile
arguments have ratio \(a/m\), so integrate the bound \(vQ'(v)\ll1\).
In the upper tail use the reflected arguments and the same bound.
Changing the scale from \(\sqrt m\) to \(\sqrt a\) costs \(O(r^2)\)
in summed squares because \(\sum_j q_{j,a}^2=O(a)\). Restricting
(2) to survivors now gives
\[
                  \sum_{j=1}^a(v_{i_j}-\sqrt a\,q_{j,a})^2
                      \ll bL+r^2\ll bL .
\]
Pair the surviving scores with \(Az\) in sorted order using (1).
Take the corresponding rows of \(H\) in the physical order of the
coordinates of \(Az\), and negate them to form \(B\). We get
\(\|By+Az\|^2\ll bL\) and \(\|By\|^2=a^2\).
Finally \(x=-A^{\mathsf T}By/a\) is rational, \(Ax=-By\), and
\[
       \|x\|^2=\|By\|^2/a=a,\qquad
       \|x-z\|^2=\|By+Az\|^2/a\ll L .
\]

## Making most of the equations exact for the sign word

There is a tradeoff between the number of equations violated by the
*sign* row \((z,y)\) and the distance to its exactly perpendicular
rational companion \((x,y)\). Uniformly for every integer \(1\le h\le a\)
one can arrange
\[
  \#\{i:(Az+By)_i\ne0\}\ll n^{3/4}+a/h,
       \qquad \|x-z\|^2\ll h(1+\log\log n),\qquad \|x\|^2=a .
\]
For example \(h=\lceil1+\log\log n\rceil\) makes the fraction of
failed equations tend to zero while keeping the squared distance
\(O((1+\log\log n)^2)\). The same sampled words and omitted rows
work for every \(h\); their pairing may change.

To count the available exact matches, write \(N_u(s)\) for the number
of rows with signed raw score \(s\) at order \(u\), and
\(P_u(s)=2p_u(s)\) for one row's probability on \(s\equiv2\pmod4\).
The [one- and two-row probabilities](scalar_hadamard_scores.md) give
\[
                  \mathbb E\sum_s|N_u(s)-uP_u(s)|\ll u^{3/4}.
\]
Indeed, set \(t=s/\sqrt u\) and first take \(|t|\le\sqrt{12\log u}\).
The standard deviation at a level is at most
\(C[\sqrt{uP_u(s)}+\sqrt u(1+t^2)P_u(s)]\) by the two-row mass
estimate. The first terms sum to \(O(u^{3/4})\) by the Gaussian
bound on the lattice of spacing \(4/\sqrt u\). The second sum is
\(O(\sqrt u)\) by the second moment. The omitted tail costs \(o(1)\)
in expectation by the sign-sum tail bound. Also
\(bP_b(s)\ge aP_a(s)\). For this comparison, the binomial formula
gives
\[
 \frac{(u+2)p_{u+2}(s)}{up_u(s)}
 =\frac{(u+2)^2(u+1)}{u((u+2)^2-s^2)}\ge1
\]
on the support of \(p_u\); iterate up to \(b\).
Thus the expected number of unmatched target scores against the full
donor list is \(O(n^{3/4})\). Omitting any \(d\) scores increases the
unmatched count by at most \(d\). Markov's inequality with a sufficiently
large absolute constant allows this bound on the same event used above,
whose probability is bounded below independently of the donors.

It remains to combine the exact matches with the low squared cost.
Start with a minimum-cost pairing of the two lists of length \(a\),
and form a second partial pairing using a maximum number of equal values.
Make one vertex for each pair of the first assignment. Draw an arrow
from vertex \(i\) to vertex \(j\) when the second assignment matches
the source at \(i\) to the target at \(j\). Each component is a cycle
or a path, including isolated vertices as paths. On cycles use every
arrow, at zero cost. Split each path into consecutive blocks of at
most \(h\) vertices, using the minimum possible number of blocks.
Use the arrows inside a block and pair its last source with its first
target. Their difference telescopes into the sum of the original
source-minus-target differences on that block, so its squared cost is
at most \(h\) times their total squared cost. At most one pair fails
per block. The number of paths is the original unmatched count, and
subdivision adds at most \(\lfloor a/h\rfloor\) blocks in total.
The surviving donor scores keep their previous squared sum under this
permutation. These facts prove the claimed bounds together.
[Exact matching algorithm](../code/score_matching.py)
