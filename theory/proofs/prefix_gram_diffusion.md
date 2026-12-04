# A diffusion that installs an orthogonal sign row

Suppose \(P\) consists of \(k\) mutually orthogonal sign rows of length
\(n\), with \(4\mid n\) and \(1\le k<n\). By sign changes arrange that the
first row and the first column are all ones. There is a canonical fractional
square \(X_k\) with these rows, the normalized margins, and operator norm
\(\sqrt n\). Whenever a further perpendicular sign row exists, a continuous
process from \(X_k\) can install it at a uniformly chosen unused label with
certainty. The word may be chosen at the current stage. No completion of
the other rows enters this step.

One version is a bounded martingale. A version with drift makes the
column Gram increase in positive semidefinite order throughout the step.
The squared Frobenius Gram energy drops by exactly \(n^2\) between the
endpoints. The construction applies at every stage where an eligible
word exists, including stages near the end of a frame.

## The center for a given prefix

Put \(m=n-k\), \(C=nI-P^{\mathsf T}P\), and \(y=Ce_1/m\). The matrix
\(C/n\) is the orthogonal projection onto \(\ker P\), with diagonal
\(m/n\). Hence \(|C_{ij}|\le m\), \(y_1=1\), \(Py=0\), and
\(\|y\|^2=n/m\). The first row of \(P\) gives \(\sum_j y_j=0\).
For \(X_k\), keep the \(k\) sign rows and put \(y^{\mathsf T}\) on
each unused row. Its first column is ones, and its full column sum
vector is \(P^{\mathsf T}{\bf1}_k+my=ne_1\). This gives exactly the
signed margins of a normalized Hadamard square. In binary coordinates
the core obtained by removing the first row and column has both margins
\(n/2-1\).

The row Gram is \(nI_k\oplus(n/m)J_m\), grouping the unused labels
last. The column Gram is \(n\) times the orthogonal projection onto
\(\operatorname{span}(\operatorname{im}P^{\mathsf T},e_1)\).
In particular \(X_k\) lies in the cube and under the spectral cap, with
\[
                 \|nI-X_k^{\mathsf T}X_k\|_F^2=n^2(m-1).
\]
At \(m=1\), each entry of the remaining row is already a sign, since
\(|y_j|\le1\) and \(\|y\|^2=n\).

## Installing one word

Take \(m\ge2\) and any \(v\in\{-1,1\}^n\) with \(Pv=0\). Choose its
orientation to give \(v_1=1\), and put \(y'=(my-v)/(m-1)\). This is
the center belonging to the enlarged prefix, so it lies in the cube.
For each unused label \(i\), the matrix \(Y_i\) with \(v^{\mathsf T}\)
in row \(i\) and \(y'^{\mathsf T}\) on the other unused labels is
under the cap. Their uniform average is \(X_k\), for *each* eligible
choice of \(v\).

Let \(\rho\) be a probability vector on the \(m\) unused labels and
write \(H(\rho)=\sum_i\rho_iY_i\), \(u=\rho-{\bf1}/m\), extended by
zero on used labels, and \(h=v-y'\). Then
\[
 H(\rho)=X_k+uh^{\mathsf T},\qquad
 H(\rho)^{\mathsf T}H(\rho)=X_k^{\mathsf T}X_k+\|u\|^2hh^{\mathsf T}.
\]
Indeed \(X_k^{\mathsf T}u=0\). Also \(X_kh=0\): both \(v,y\) are
perpendicular to \(P\), and \(y^{\mathsf T}v=n/m=\|y\|^2\).
Thus \(\|h\|^2=nm/(m-1)\). At a simplex vertex the new squared
singular value on \(h\) is exactly \(n\), and all previous actions
survive. For \(m=2\) this gives the full matrix.

Starting \(\rho\) at the uniform vector, Brownian motion in the affine
span of its simplex until the boundary, then in each face as it is
reached, gives a bounded martingale. Each exit from a positive-dimensional
bounded face is almost surely finite. There are at most \(m-1\) exits,
and the terminal vertex is uniform by the martingale property. Applying
the affine map \(H\) proves the drift-free construction.

For a monotone column Gram, draw the terminal label \(i\) uniformly,
set \(a=e_i-{\bf1}/m\), and for \(m\ge3\) choose a unit vector \(b\)
orthogonal to both \(a\) and \({\bf1}\). For \(0\le r\le1\) put
\[
 \theta_r=\frac{1-r}{3m}\tanh B_r,\qquad
 \rho(r)=\frac{{\bf1}}m+
          r\big(\cos\theta_r\,a+\sin\theta_r\,\|a\|b\big)
\]
with scalar Brownian motion \(B\). This drifted diffusion stays in the
simplex. The straight radial path to \(e_i\) has every coordinate at
least \((1-r)/m\), and the angular perturbation has norm at most
\(r\|a\||\theta_r|\le(1-r)/(3m)\). At \(m=2\) use the radial segment
to the chosen vertex. Since \(\|u\|^2=r^2(m-1)/m\), the Gram gain is
exactly \(nr^2hh^{\mathsf T}/\|h\|^2\). The common energy on the
two axes is \(n^2[m-2+(1-r^2)^2]\). It is strictly decreasing and
every trajectory reaches its chosen vertex.

## Releasing an unwanted contact

Let \(X\) be any square in the sign cube under the cap with the same
prefix and the same all-one first column, with labels fixed as above.
The cap gives \(XX^{\mathsf T}e_i=ne_i\) at every specified sign row,
because the positive semidefinite deficit has zero diagonal there.
Likewise \(X^{\mathsf T}X e_1=ne_1\) gives the specified full column sums.
For \(D=X-X_k\) these identities imply
\[
            X_kD^{\mathsf T}=0,\qquad X_k^{\mathsf T}D=0 .
\]
The unused rows of \(D\) annihilate \(P\) and \(e_1\), hence also \(y\),
and their sum is zero. This proves the two identities. Consequently one
may contract \(D\) to \((1-\eta)D\) for any \(0<\eta\le1\), preserving
the cube, prefix, normalized margins and cap along the segment.
Every saturated action outside the prescribed span immediately becomes
strictly unsaturated. Every unused cell with \(|y_j|<1\) also enters the
open cube. If \(|y_j|=1\), the required sum of that column over unused
rows already forces every such entry to equal \(y_j\).

Write \(c=(1-\eta)^2\) and let \(a_j\in[0,1]\) be the \(m-1\) squared
singular values of \(D/\sqrt n\) on the complementary spaces, counting
zeroes. The cost of the reset in squared Gram energy is exactly
\[
 n^2\sum_{j=1}^{m-1}(1-c)a_j[2-(1+c)a_j]
       \le n^2(m-1)\frac{1-c}{1+c}\le 2\eta n^2(m-1).
\]
The first inequality maximizes the summand over \(a_j\in[0,1]\).
Thus a drift can release all extra contacts for arbitrarily small energy
cost. The option \(\eta=1\) returns exactly to the canonical center,
where the new-word construction starts. An arbitrarily small reset
does not itself supply a new perpendicular sign row.

## Adding columns to an arbitrary prescribed row frame

Fix \(0<\gamma<1/2\). For every sufficiently large multiple of four
\(n\) and **every** normalized orthogonal sign prefix \(P\) with
\(1\le k\le\gamma n\), one can choose a set \(J\) of at least
\(c_\gamma\sqrt n\) column labels, including the given first label,
and extend their signs across the remaining rows. There is a single
fractional square under the cap in which all the rows of \(P\) and
all these columns are sign lines, each perpendicular to every other
line on its axis. From \(X_k\) a drifted diffusion reaches this
square with both Grams increasing along every path. A bounded
martingale instead reaches a random permutation of its unused rows.

**Choosing the labels.** Keep \(m=n-k\) and \(C=nI-P^{\mathsf T}P\).
The identity \(C^2=nC\) gives
\(\sum_{i\ne j} C_{ij}^2=km\), and \(|C_{ij}|\le k\) off the diagonal.
Choose a small constant \(\delta>0\) with
\((\gamma/(1-\gamma)+\delta)/(1-\delta)<1\). Decrease it further
as needed for the rectangular extension below. Join labels \(i\ne j\)
if \(|C_{ij}|>\tau=\delta m/(A\log n)\), taking \(A\) a sufficiently
large absolute constant. The graph has maximum degree
\(km/\tau^2=O_{\gamma,\delta}(\log^2 n)\), and its square (pairs at
distance one or two) has maximum degree \(O_{\gamma,\delta}(\log^4 n)\).

Include each label other than 1 independently with probability
\(p=c/\sqrt n\), for a sufficiently small constant \(c>0\).
For each label \(j\), sum the weights \(|C_{ij}|\) from the sampled
labels \(i\ne j\) with \(|C_{ij}|\le\tau\). The mean is at most
\(p\sqrt{nkm}\le\delta m/8\) by reducing \(c\). The variance is
at most \(pkm\). Bernstein's inequality for independent summands in
\([0,\tau]\) bounds the probability that this sum exceeds \(\delta m/2\)
by \(n^{-3}\) for all large \(n\): the two exponents
\(m^2\delta^2/(pkm)\) and \(m\delta/\tau\) exceed suitable multiples of
\(\log n\). A union bound controls all labels. Including label 1 adds
at most \(\tau\) to any small-weight sum.

The sample has between \(c\sqrt n/2\) and \(2c\sqrt n\) labels with
probability tending to one. The expected number of sampled pairs at
distance at most two in the graph is \(O_{\gamma,\delta}(p^2 n\log^4 n)\),
hence \(o(\sqrt n)\). Remove the neighbors of 1 in the squared graph,
then remove an endpoint of each surviving conflicting pair. By Markov's
inequality a choice exists retaining at least \(c\sqrt n/4\) labels.
Adjoin 1 to form \(J\); write \(q=|J|\). No two selected labels are
adjacent or have a common neighbor in the original graph. Each selected
label therefore has total off-diagonal weight into \(J\) at most
\(\delta m\). For any unselected label \(j\), at most one of its
selected neighbors can have a large weight, so
\(\|C_{J,j}\|_1\le k+\delta m\).

**The new sign columns.** Put \(S=C_{J,J}\). Its diagonal is \(m\),
and the induced column-sum norm of \(S-mI\) is at most \(\delta m\).
In particular the operator norm has the same bound, and the Neumann
series gives \(\|S^{-1}\|_{1\to1}\le[(1-\delta)m]^{-1}\).
The [rectangular sign extension theorem](ordinary_prefix_extension.md)
appends \(m\) sign rows \(B\) to \(P_{:,J}\) and makes the resulting
columns orthogonal, provided
\[
 m\ge K\bigl(q^2+\|P_{:,J}^{\mathsf T}P_{:,J}-kI\|_{\rm op}\bigr)
    =K(q^2+\|S-mI\|_{\rm op})
\]
for an absolute \(K\). Our earlier choices allow
\(\delta<1/(4K)\) and \(K(2c\sqrt n+1)^2<m/2\), so this holds. We have
\(B^{\mathsf T}B=S\); changing signs of its rows makes its first
column ones. Order the labels in \(J\) with 1 first.

For the full square \(X_J\), put \(P\) on the prescribed rows and
\(BS^{-1}C_{J,:}\) on the remaining rows. At \(J\) the latter equals \(B\).
Every other entry has modulus at most
\[
        \|S^{-1}C_{J,j}\|_1\le
        \frac{k/m+\delta}{1-\delta}<1 .
\]
Its column Gram is
\[
 P^{\mathsf T}P+C_{:,J}S^{-1}C_{J,:}.
\]
Since \(C_{J,:}C_{:,J}=nS\), this is \(n\) times the projection onto
\(\operatorname{im}P^{\mathsf T}\oplus\operatorname{im}C_{:,J}\).
Thus the cap holds and exactly \(k+q\) squared singular values equal
\(n\); the others are zero. Every named row and column has squared norm
\(n\) and so is perpendicular to all its peers by the cap. In particular
the normalized margins hold.

**Reaching the new columns.** Write \(\Delta=X_J-X_k\). The actions
on \(\operatorname{im}P^{\mathsf T}\) and \(e_1\) are the same in
both matrices. The two matrices divided by \(\sqrt n\) are isometries
on nested initial spaces and vanish on their respective complements.
Consequently \(\Delta/\sqrt n\) is itself a partial isometry of rank
\(q-1\), orthogonal on both axes to \(X_k\).

Take a planar rotation \(O_\theta\) on any two directions of its left
range, extended by the identity elsewhere. Put \(\rho_0=1-k/m>0\) and
let \(H_r=X_k+r O_{\theta_r}\Delta\), where
\(\theta_r=\rho_0(1-r)\tanh(B_r)/(4\sqrt n)\) for \(0\le r\le1\).
The prescribed rows and first column are fixed. Every other cell of
\((1-r)X_k+rX_J\) has slack at least \((1-r)\rho_0\), and the
entrywise perturbation is bounded by \(r|\theta_r|\sqrt n\).
The path is feasible. The left Gram increment is
\(r^2\Delta\Delta^{\mathsf T}\), and the right increment is
\(r^2\Delta^{\mathsf T}\Delta\), since the rotation preserves the
left range projection. Thus these \(q-1\) new singular actions reach
the cap with probability one, with signed column partners compatible
with the *same* row frame. At the endpoint the common energy has fallen
by \((q-1)n^2\).

For a drift-free alternative, average \(X_J\) over all permutations of
the unused row labels. Its unchanged column sums make the barycenter
exactly \(X_k\). The finite set of permuted matrices lies in the convex
cube and cap and preserves the prescribed rows and first column.
Brownian motion on a simplex of mixing weights, as in the single-word
step, therefore terminates at a uniform permutation of \(X_J\).

## Keeping the same columns through successive row contacts

At every sufficiently large multiple of four put
\[
        k=\lfloor n/2-n/\log n\rfloor,\qquad g=n-2k .
\]
Given any normalized partial Hadamard matrix \(P\) of size \(k\times n\),
one can retain \(q\ge c\sqrt{n/\log n}\) complete sign columns while
installing the rows of \(P\) successively in groups of two or three.
The columns can themselves be installed first, starting with the
one-row center \(X_1\). On every path both Grams increase in positive
semidefinite order. All installed rows and columns keep their signs.
The last square has squared Gram error \(n^2(n-k-q)\).

**Choosing columns that work throughout.** Fix the all-ones row first
and randomly order the other rows. Write \(P_t\) for the first \(t\)
rows, \(m_t=n-t\), and \(C_t=nI-P_t^{\mathsf T}P_t\). Fix an ordering
in which, for every \(i\ne j\) and \(1\le t\le k\),
\[
      |(C_t)_{ij}-(t/k)(C_k)_{ij}|\le A_0\sqrt{n\log n}.
\]
For each triple, the fluctuating part is a sample without replacement
from a list of signs. Keeping the first row fixed changes the mean from
the stated center by at most two. Hoeffding's inequality and a union
bound over at most \(n^3\) triples give such an ordering.

Take a small absolute \(\zeta>0\) with \(\zeta<1/(4K)\) and
\(2\zeta/(1-\zeta)<1/2\), where \(K\) is the rectangular extension
constant. Put \(\tau=g/(A\log n)\) for sufficiently large absolute
\(A\). Join \(i\ne j\) in a graph if \(|(C_k)_{ij}|>\tau/2\).
Outside its edges all off-diagonal weights \(|(C_t)_{ij}|\) are at
most \(\tau\) at every stage, since \(\sqrt{n\log n}=o(\tau)\).
The maximum degree is \(O(n^2/\tau^2)=O(\log^4 n)\).

For each \((t,j)\) let \(M=\max_{i\ne j}|(C_t)_{ij}|\) and
\(R_{tj}=m_t-M\). Then \(g\le R_{tj}\le m_t\), since \(M\le t\).
Removing one maximizing entry leaves total squared off-diagonal weight
\[
    t m_t-M^2 =t m_t-(m_t-R_{tj})^2\le 2m_t R_{tj}.
\]
Sample labels other than 1 independently with probability
\(p=c_0\sqrt g/n\). For the sampled weights outside the graph,
still excluding the maximizing entry, the mean is at most
\(p\sqrt{2nm_t R_{tj}}\le \sqrt2 c_0 R_{tj}\).
The variance is at most \(2p m_t R_{tj}\) and each summand is at
most \(\tau\). Choose \(c_0\) small compared with \(\zeta\).
Bernstein's inequality bounds the probability of exceeding
\(\zeta R_{tj}/2\) by \(n^{-4}\). Indeed the two exponents are
bounded below by constant multiples of
\(\zeta^2 R_{tj}/(p m_t)\) and \(\zeta R_{tj}/\tau\), respectively.
The first grows at least as fast as \(\sqrt g\); the second exceeds
any prescribed multiple of \(\log n\) by choice of \(A\).
Restoring the maximizing entry when it is off the graph and adding
label 1 contribute at most \(2\tau\) to the light sum. A union bound
therefore gives the simultaneous upper bound \(\zeta R_{tj}\) for
every \((t,j)\).

The initial sample has size between \(pn/2\) and \(2pn\) with
probability tending to one. The graph of conflicts at distances one
or two has maximum degree \(O(\log^8 n)\). The expected count of
sampled conflicting pairs is \(O(np^2\log^8 n)=o(\sqrt g)\).
Remove all conflicts with 1 and one endpoint of each remaining pair.
One can thus keep a set \(J\) including 1 with \(q\asymp\sqrt g\) labels.
Every label has at most one neighbor in \(J\), and there are no edges
inside \(J\).

Set \(S_t=(C_t)_{J,J}\). At each selected label \(i\) the
off-diagonal column sum is at most \(\zeta R_{ti}\). Thus
\(\|S_t^{-1}\|_{1\to1}\le[(1-\zeta)m_t]^{-1}\).
For an exterior label \(j\) with no neighbor in \(J\) we have
\(\|S_t^{-1}(C_t)_{J,j}\|_1\le\zeta/(1-\zeta)\).
Otherwise let \(i\in J\) be its graph neighbor and
\(a=(C_t)_{ij}/m_t\). Subtract \(a\) times column \(i\) before
applying the inverse. Its \(i\)-th entry cancels. The remaining
column sum is bounded by
\[
 \|(C_t)_{J,j}-a(C_t)_{J,i}\|_1
 \le\zeta(R_{tj}+|a|R_{ti})\le2\zeta m_t(1-|a|).
\]
Consequently the coefficient norm is at most
\(|a|+[2\zeta/(1-\zeta)](1-|a|)\). Since \(1-|a|\ge g/n\),
every exterior coefficient norm is at most \(1-g/(2n)\).
The argument also holds for every subset of \(J\) containing 1.

**The nested squares.** Complete \(P_{:,J}\) once to an \(n\times q\)
sign matrix \(W\) with \(W^{\mathsf T}W=nI_q\) and first column ones.
The rectangular theorem applies since \(q^2=O(g)=o(n)\) and
\(\|S_k-m_k I\|\le\zeta m_k\). At time \(t\) and for \(J'\subseteq J\)
containing 1, retain \(P_t\) on its prescribed labels and fill the
remaining rows with
\[
     W_{\mathrm{rem},J'}(C_t)_{J',J'}^{-1}(C_t)_{J',:}.
\]
Here the columns of \(W\) carry their original labels and
\(\mathrm{rem}\) means the physical row labels outside \(P_t\).
The previous coefficient bound gives slack at least \(g/(2n)\)
in every cell outside the prescribed rows and columns. The Gram
calculation above applies since
\(W_{\mathrm{rem},J'}^{\mathsf T}W_{\mathrm{rem},J'}=(C_t)_{J',J'}\).
The resulting square, divided by \(\sqrt n\), is a partial isometry
of rank \(t+|J'|\). Its initial space is spanned by the rows of
\(P_t\) and the coordinate vectors with indices in \(J'\).
On these generators its actions are fixed by the specified sign rows
and the columns of \(W\).

Start at \(t=1,\ J'=\{1\}\). Enlarge \(J'\) to \(J\), then enlarge
\(P_t\) to \(P\) in the chosen order. Use groups of two or three
new labels, which is possible on both axes for large \(n\).
At each stage the old actions agree on nested initial spaces, so
the difference \(\Delta\) between successive squares is a
\(\sqrt n\)-scaled partial isometry orthogonal to the old square on
both axes. Its rank is the size of the group. Use the planar angular
diffusion above in two directions of its left range, with
\(\rho_0=g/(2n)\) in the angle bound. It leaves every installed line
fixed, obeys the cube and cap, and adds the two Gram increments
\(r^2\Delta\Delta^{\mathsf T}\) and \(r^2\Delta^{\mathsf T}\Delta\).
The finitely many stages concatenate to give the asserted continuous
process. In particular the column signs chosen at the first stages
remain compatible throughout all the row stages.

The unconditional partial Hadamard bound
\(r(n)\ge n/2-O(n^{113/132+o(1)})\) supplies the initial list of
\(k\) row words at every sufficiently large multiple of four. The
diffusion installs these words with simultaneous complete sign
columns. Finding a new eligible word once their supply runs out
is still an arithmetic problem. [Graham and Shparlinski, Section 3](https://arxiv.org/pdf/0709.2704#page=6)

## One further sign row while the columns stay fixed

At the last square write \(S=C_{J,J}\), and let \(B\) contain the unused
parts of the fixed columns. For a particular unused row \(i\), set
\(b=B_{i,:}^{\mathsf T}\). A new sign row there must be a solution of
\[
 v_J=b,\qquad P_{:,J^c}v_{J^c}=-P_{:,J}b,\qquad
 v_{J^c}\in\{-1,1\}^{n-q}.
\]
The second equation is perpendicularity to the existing rows.
At the square just constructed, any solution of these equations can
actually be installed while keeping the other lines and the cap.

Indeed, set \(Q=BS^{-1}B^{\mathsf T}\), \(h_i=Q_{ii}\), and
\(u=(I-Q)e_i\) on the unused row labels, with zeros on prescribed rows.
If \(x\) is the current row at \(i\), written as a column, put \(w=v-x\).
Here \(Q\) is a projection, \(\|u\|^2=1-h_i\), \(X^{\mathsf T}u=0\),
and \(w_J=0\). Also \(x=C_{:,J}S^{-1}b\), so
\(x^{\mathsf T}v=\|x\|^2=nh_i\) from \(Cv=nv\) and \(C^2=nC\).
Both \(P\) and \(C_{J,:}\) annihilate \(w\), giving \(Xw=0\) and
\(\|w\|^2=n(1-h_i)\). Thus for \(h_i<1\) the increment
\[
            D=uw^{\mathsf T}/(1-h_i)
\]
installs \(v\), preserves the old actions and adds one squared singular
value \(n\). The square \(X+D\) is the new canonical square, since it
has the prescribed actions and vanishes off their initial space.
At another unused row \(\ell\), the change to an entry is at most
\(2\sqrt{h_i h_\ell}/(1-h_i)\) by Cauchy–Schwarz applied to \(Q\).
Here \(\max_\ell h_\ell\le q/\lambda_{\min}(S)=O(q/n)\).
Since \(q=O(\sqrt g)\), this costs less than the available slack
\(g/(2n)\) for large \(n\). The whole segment \(X+sD\), \(0\le s\le1\),
is therefore feasible.

This step also admits fresh Brownian noise without drift. If the
remaining free cells at \(X\) have slack \(\rho\), run scalar Brownian
motion from zero along \(X+sD\) until \(s\) hits \(1\) or \(-\rho/2\).
Every entry change in \(D\) has magnitude at most two, and the new
squared singular value is \(ns^2\). This keeps the margins, cube and cap.
The probability of installing the chosen word in this attempt is exactly
\(\rho/(2+\rho)\). The bound is conditional on having such a word.

More generally, one can install \(L=\lfloor c_1 g/q\rfloor\) further
rows if compatible words can be supplied successively, by using the
positive segment each time. After \(L\) steps the residual block \(S\)
has lost a sum of \(L\) matrices \(bb^{\mathsf T}\) of operator norm
\(q\), so its smallest eigenvalue stays comparable to \(n\). The entry
changes away from each newly installed row sum to \(O(Lq/n)\).
A sufficiently small \(c_1\) leaves at least \(g/(4n)\) slack for all
remaining cells. Thus the geometry permits further steps from the
near-half stop. The sign equations above decide whether an individual
step is available.

## How far the arithmetic currently goes

Any partial row frame of size \(s<n\) can be installed from the
one-row center in \(s-1\) successive stages, with the full normalized
margins at every time. At every sufficiently large admissible order a
choice of \(s=(1/2-o(1))n\) is guaranteed by the classical theorem
on partial Hadamard matrices. This gives that many actual sign rows
orthogonal to every other row of the **fractional** square, with a
single fully orthogonal sign column. The row bound comes from the
input theorem. With rows chosen uniformly from the currently eligible
words instead of supplied in advance, the earlier estimate gives
\(s\ge c\sqrt{n/\log n}\) except with probability \(\exp(-\Omega(n))\).
Normalizing the first entry of each eligible word preserves this law
on words up to sign. [Graham and Shparlinski, Section 3](https://arxiv.org/pdf/0709.2704#page=6) · [Sequential estimate](rich_prefix_extension.md#choosing-each-next-row-uniformly)

There is an exact endgame test for a given prefix. Take \(m\) pivot
coordinates \(I\), including \(1\), so that \(C_{I,I}\) is
nonsingular. This is possible since \(C\) is a Gram matrix of rank
\(m\) and \(C_{11}=m>0\). Each perpendicular row with \(v_1=1\)
is determined by its signs on \(I\):
\[
           v=C_{:,I}(C_{I,I})^{-1}\epsilon,\qquad
           \epsilon\in\{-1,1\}^m,\quad \epsilon_1=1
\]
where the pivots are ordered with \(1\) first. Keep the outputs that
are signs throughout. Recursing on the resulting frames decides
completion in \(2^{O(m^2)}\operatorname{poly}(n)\) bit operations by
rational linear algebra. In particular this is polynomial for
\(m=O(\sqrt{\log n})\); it may decide against the supplied prefix.
Verheiden's completion theorem guarantees success for every prefix with
at most seven rows missing. The unresolved existence question is whether
one can choose a frame reaching that endgame at each large admissible
order. [Verheiden, Theorem 4.5](https://thesis.caltech.edu/2899/01/Verheiden_ep_1978.pdf#page=25)

## Why a martingale must sometimes give back a one-row energy gain

Consider any continuous martingale of physical matrices starting at \(X_k\) and ending almost surely at one of the canonical single-row endpoints \(Y_{i,v}\) above. Assume it is bounded, as it is in the sign cube. The terminal time may be finite or the process may converge as time tends to infinity. The word and label may be chosen jointly, with arbitrary dependence on the observed path. Whenever \(m=n-k\ge2\), such a martingale has a positive probability of an upward excursion in the common Gram energy before it finishes.

To quantify this, write \(Z=(X-X_k)/\sqrt n\). Each terminal increment \(Z_{i,v}\) is rank one with Frobenius and nuclear norms both equal to one. Let \(\delta\) be the minimum Frobenius distance between *distinct* supported terminal increments, counting repeated descriptions of the same matrix once. There are at least two, since their barycenter at time zero is zero. If \(E_{\min}=n^2(m-2)\) is the terminal energy, then with probability at least \(\delta^2/64\) the energy rises by at least \(3n^2\delta^4/256\) after its first visit to \(E_{\min}+n^2\delta^4/256\).

Indeed, \(Z\) equals the conditional mean of the terminal increment. It therefore lies in their convex hull throughout. Both old actions are orthogonal to these increments, so if \(s_j\) are the singular values of \(Z\), then
\[
 \sum_j s_j\le1,\qquad
 e:=\frac{E(X)-E_{\min}}{n^2}
       =1-2\sum_j s_j^2+\sum_j s_j^4.
\]
The first inequality is convexity of the nuclear norm. The conditional variance of the endpoint, in squared Frobenius norm, is \(V=1-\sum_j s_j^2\). Since \(1-\sum s_j^2\ge2\sum_{i<j}s_i s_j\),
\[
             \tfrac12 V^2\le e=V^2-2\sum_{i<j}s_i^2s_j^2\le V^2.
\]
In particular the only points of minimum energy in the hull are the terminal increments themselves. Every point of the hull with energy excess \(e\) lies within distance \((2e)^{1/4}\) of some endpoint. To see this for an arbitrary convex combination, take the associated law on endpoints. Its mean squared distance from the combination is exactly \(V\), so the nearest squared distance is at most \(V\).

Stop at the first visit to \(e=\delta^4/256\). This time is finite almost surely by continuity, since \(e\) starts at one and converges to zero and \(\delta\le2\). Let \(H\) be the closest supported endpoint there. It is unique, since \((2e)^{1/4}<\delta/2\). The conditional expectation of the squared terminal distance to \(H\) is at least \(V\) by the variance identity. It is at most four times the conditional probability of ending elsewhere, since all endpoints have norm one. Thus the probability of ending elsewhere is at least \(V/4\ge\sqrt e/4=\delta^2/64\), conditionally on every stopped history. The larger sublevel \(e\le\delta^4/64\) lies in disjoint closed endpoint balls of radius \(\delta/32^{1/4}<\delta/2\). A continuous path that ends elsewhere must leave this sublevel. This proves the excursion bound, including for processes that reach no edge of their convex hull before termination.

For all \(n\ge8\) here, \(\delta^2\ge8/n\). Within the same label, distinct balanced sign words differ in at least two entries, giving squared distance \(m\|v-w\|^2/[n(m-1)]\ge8/n\). For different labels when \(m\ge3\), the unit left singular directions have inner product \(-1/(m-1)\), up to orientation. Distinct endpoints on these labels consequently have squared distance at least \(2(1-1/(m-1))\ge1\). When \(m=2\) the canonical endpoints are sign squares. A changed sign in one free row forces a change in the other by the column sum, giving squared normalized distance at least \(8/n\). Thus the energy rebound is at least \(3/4\) with probability at least \(1/(8n)\). For a bank separated by constant \(\delta\), the same proof gives a rebound of order \(n^2\) with probability bounded away from zero. This obstruction concerns continuous martingales with the specified one-row terminal set. A drift changes the conditional-mean identity used in the proof.

## A consequence for martingales ending at sign squares

Suppose a continuous martingale takes values in the full sign cube, starts at a fixed matrix with positive Gram energy, and converges almost surely to a sign square. If its Gram energy is nonincreasing almost surely, its probability of ending at a Hadamard matrix is zero. This applies with or without prescribed margins and requires no spectral cap.

Indeed, if any entry vanishes then the squared norm of its row is at most \(n-1\). The corresponding diagonal term alone gives \(E=\|nI-XX^{\mathsf T}\|_F^2\ge1\). Choose \(0<b<\min(1,E(X_0))\) and stop at the first time \(E=b\). On the event of a finite stop, monotonicity keeps all subsequent entries nonzero. By continuity their signs are fixed forever. Since the limit is integral, its entire matrix is determined by those signs at the stop. A bounded martingale equals the conditional mean of its limit, so the stopped matrix must already equal this sign square. Its energy is an integer, contradicting \(0<b<1\). Convergence to a Hadamard matrix would require crossing that level. The argument permits energy rebounds in a martingale construction and also leaves open a diffusion with drift or a rule that rounds from a fractional stopping point.
