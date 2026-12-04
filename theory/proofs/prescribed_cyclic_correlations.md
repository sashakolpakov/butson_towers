# Prescribing zero correlations at every sufficiently large cyclic index

Fix a positive integer \(m\). A word \(F\) on \(\mathbb Z/m\mathbb Z\)
assigns a signed coordinate vector \(\pm e_i\), \(0\le i\le3\), to
each site. Write \(R(t)=\sum_x F(x)\cdot F(x+t)\). Thus \(R(0)=m\)
and \(R(t)=R(-t)\). A perfect word has \(R(t)=0\) at all nonzero lags.

**Theorem.** There is an absolute \(c>0\) with the following property.
At every sufficiently large \(m\), prescribe any \(k\ge1\)
nonzero lags, up to sign, with
\[
                   k^3\sqrt{\log(2k)}\le c m .
\]
There is a word with zero correlation at every prescribed lag.
The sites on axes 1 and 2 are invariant under negation, and the
vector of coordinate sums has squared norm exactly \(m\).
In fact one may prescribe any integral vector \(z\) with
\(\sum_i z_i^2=m\), labeling two coordinates of the same parity as
1 and 2. Such a vector exists by the four-square theorem.
The same word can be chosen to satisfy, at every other nonzero lag,
\[
              |R(t)|=O\big(\sqrt{k m\log m}+k^2\log m\big).
\]

The construction gives a sign square of order \(4m\). Rows in
different block rows are orthogonal. Within each block row every
pair at a prescribed displacement is orthogonal. All \(\lfloor m/2\rfloor\)
displacements would be needed to deduce a Hadamard matrix.

## Reserving independent corrections

Let \(T\) contain one representative of each prescribed pair of
opposite lags. Join \(x,y\) if \(y-x\in T\cup(-T)\). This graph
has degree at most \(2k\). For each \(s\in T\) and each
\(\epsilon\in\{-1,1\}\) reserve \(B\) copies of the following six
sites, where \(B\) will be an integer of order \(k\sqrt{\log(2k)}\).

| Site | \(u\) | \(u+s\) | \(v\) | \(-u\) | \(-u-s\) | \(-v\) |
|---|---:|---:|---:|---:|---:|---:|
| Axis | 1 | 2 | 1 | 1 | 2 | 1 |
| Sign | \(\epsilon\) | \(+\) | \(+\) | \(-\epsilon\) | \(-\) | \(-\) |

Keep the six sites distinct. Their only tested edges are
\(\{u,u+s\}\) and its reflection. Allow no tested edges between
different copies. Initially both edges join different axes. Swap
the axes at \(u+s\) and \(v\), both positive sites. The edge
\(\{u,u+s\}\) now contributes \(\epsilon\) to \(R(s)\). The
reflected edge continues to contribute zero. Each unordered edge
of difference \(\pm s\) contributes once to \(R(s)\) if \(2s\ne0\).
The switch then changes \(R(s)\) by exactly \(\epsilon\).
At the half-turn \(s=m/2\) for even \(m\), every edge is counted
twice. The switch changes \(R(s)\) by \(2\epsilon\), and every
possible initial \(R(s)\) is even.
It leaves the other prescribed correlations, the four coordinate
sums and the union of axes 1 and 2 unchanged. Edges from these
sites to the background on axis 0 always join different axes.

After \(M\) sites have been marked, avoid their closed
neighborhoods, a set of at most \((2k+1)M\) sites. The four sites
\(\pm u,\pm(u+s)\) exclude at most four times as many choices of
\(u\) for this reason. Apart from the two desired edges,
coincidences and forbidden adjacencies among these four sites give
\(O(k+1)\) further exclusions since the nonconstant differences have
the form \(2u+a\) up to sign. An equation \(2u=b\) has at most two
solutions in a cyclic group, including at even order. Choose \(v\)
the same way for the reflected pair
\(\pm v\), avoiding the four new sites and their neighbors.
Each step succeeds if \(C(k+1)(M+1)<m\) for a fixed constant \(C\).

The copies have signed sum zero on each axis. Next choose
\((|z_1|+|z_2|)/2\) fresh reflected pairs by the same rule, keeping
them isolated in the marked graph. Give \(|z_i|\) of these sites
the sign of \(z_i\) on axis \(i\) for \(i=1,2\). Choose \(|z_3|\)
further isolated sites for axis 3, all with its required sign.
The number marked is at most \(12kB+3\sqrt m\). For
\(B=\lceil C_0 k\sqrt{\log(2k)}\rceil\) with \(C_0\) fixed and \(c\)
sufficiently small, the placement count applies at every step.
The remaining \(n_0=m-O(kB+\sqrt m)\) sites receive axis 0.
Since \(m=\sum_i z_i^2\equiv\sum_i z_i\bmod 2\), we have
\(n_0\equiv z_0\bmod 2\). Also \(n_0\sim m\) and \(|z_0|\le\sqrt m\).

## Balancing the background before using the switches

For real variables \(w_x\in[-1,1]\) on the remaining sites \(U\), put
\[
       P_t(w)=\sum_{\{x:\,x,x+t\in U\}}w_x w_{x+t},\qquad t\in T .
\]
Initialize every variable at \(z_0/n_0\). Their sum is \(z_0\), and
\(0\le P_t(w)\le z_0^2/n_0=O(1)\).
We can preserve all \(k+1\) values while taking most variables to
one of the endpoints \(-1,1\).

As long as there are more than \((2k+1)(k+1)\) interior
variables, their induced graph contains an independent set of size
at least \(k+2\). Select a vertex and remove it and its at most
\(2k\) neighbors, repeatedly. On that independent set every \(P_t\)
is affine, since no monomial contains two of its variables.
Together with the sum there are at most \(k+1\) linear conditions
on a change to these variables. Move along a nonzero solution of
the homogeneous conditions until some variable reaches an endpoint,
and fix it. This procedure leaves at most \((2k+1)(k+1)\) interior
variables.

Round these last variables independently to signs with means equal
to their current values. Every product in \(P_t\) has distinct
endpoints, so each \(P_t\) and the sum retain their expectations.
Changing one sign changes \(P_t\) by at most four and the sum by
at most two. The bounded-differences inequality and a union bound
over the \(k+1\) quantities give a choice for which all deviations
from their means are \(O(k\sqrt{\log(2k)})\). The sum has the parity
of \(z_0\). Flip half the absolute sum error in signs of the
overrepresented sign. There are enough of them since \(|z_0|\le n_0\).
This restores the sum and increases the bound for any one \(P_t\)
by at most another \(O(k\sqrt{\log(2k)})\).

Initially the full \(R(t)\) is exactly the resulting integer \(P_t\).
The two sites of each reserved edge have different axes, and the
other marked sites are isolated at the prescribed lags. Choose
\(C_0\) larger than the absolute constant in the bound. For each
\(t\) use \(|R(t)|\le B\) switches of the required sign, or
\(|R(t)|/2\) at a half-turn. Corrections
for different lags commute and produce the desired word.

To obtain the sign square, apply the unscaled order-four Walsh matrix
at every site. The four binary words have total periodic correlation
\(4R(t)\). Their circulants commute with one another and with their
transposes. In the Goethals–Seidel array every off-diagonal block of
the Gram vanishes and each diagonal block has entries \(4R(y-x)\).
[Array and Gram calculation](quaternion_composition.md#a-periodic-yang-product-at-the-exact-order)

The same proof works on every abelian group of odd order \(m\),
since multiplication by two is bijective there and there are no
nonzero half-turns.

At the composite index 165, the [finite replay](../code/cyclic_lag_switches.py)
starts with coordinate sums \((11,2,2,6)\). Its correlations at lags
3 and 5 are \(1,-1\). One negative and one positive switch give
\(0,0\) while preserving the sums and the reflection. Lag 1 still
has correlation 3. The resulting order-660 sign square has 217,470
pairs of distinct rows. The regression checks the claimed inner
product for each pair, including inner product 12 at lag 1 in a
single block row. Run the module theory.code.cyclic_lag_switches from
the repository root. This earlier finite fixture permits edges between
fillers and counts their starting contribution directly.

With the --even option the same replay uses isolated fillers as in
the proof. At index 170 it keeps the signed sums \((-11,-6,2,-3)\).
Two ordinary switches and two half-turn switches change the
correlations at 5 and 85 from \(2,-4\) to \(0,0\). Lag 1 has final
correlation \(-7\). Direct integer multiplication of the order-680
sign square gives the predicted full Gram on both axes.

The [rational-arithmetic regression](../tests/test_cyclic_lag_switches.py)
also checks the continuous step of the proof. At length 35 it preserves
two quadratic forms and the prescribed sum through eleven affine moves,
until fifteen of the original twenty-six coordinates are still interior.
This is a finite check. The proof gives no bound on the bit lengths
needed by this particular rational implementation.

## How many switches can fit?

For \(T=\{1,\ldots,k\}\), the cyclic distances between successive
members of an independent set must be at least \(k+1\). The set
therefore has size at most \(\lfloor m/(k+1)\rfloor\). Each six-site
copy supplies four independent sites, by omitting one end of each
of its two edges. Since different copies have no tested edges
between them, reserving \(B\) switches of each sign per lag forces
\[
                       8kB(k+1)\le m .
\]
Thus, at a given reserve size \(B\), the order of the worst-case
space requirement in the placement proof is necessary for this
scheme. A bound on the initial integer errors smaller than
\(O(k\sqrt{\log(2k)})\) would reduce the reserve. Correcting all
displacements would also require changing the switches or allowing
them to interact: when every displacement is tested, the graph of
tested edges is complete.

## The correlations at the other lags

There is some freedom in choosing the affine moves. Use it to bound
all the nonzero correlations of the same finished word. Set \(d=k+2\).
While the number \(f\) of interior sites exceeds \(2d(2k+1)\),
choose \(d\) of them successively and uniformly from the sites still
eligible for an independent set. At each choice more than \(f/2\)
remain eligible. Thus, for any specified pair of distinct sites,
the probability that both are selected is at most \(4d^2/f^2\),
by summing over their ordered positions among the choices.

Choose a nonzero direction preserving the same \(k+1\) quantities.
The line through the current point reaches the boundary in both
directions. Randomize between its two endpoints with probabilities
making the vector increment \(\Delta\) have conditional mean zero
given the selected set. At least one site is fixed in either case.
Use zero values on sites outside the background \(U\). For each
nonzero \(r\) the quadratic part of the change in \(P_r\) is
\(\sum_x\Delta_x\Delta_{x+r}\). Its linear part has conditional
mean zero. At most \(f\) directed pairs have both sites interior,
and \(|\Delta_x|\le2\). Hence the absolute conditional drift per
step is at most \(16d^2/f\). The values of \(f\) strictly decrease,
so the sum of these drift bounds is \(O(d^2\log m)\).

Here are the variance estimates for this walk. At each step use the
history before the site choices and put \(e=\mathbb E(\|\Delta\|^2
\mid\text{history})\). For \(H=\|w\|^2\) the conditional drift is
exactly \(e\). The absolute changes of \(H\) and of any \(P_r\)
are at most \(4\sqrt d\,\|\Delta\|\). Indeed the linear coefficient
at each changed coordinate has magnitude at most two, and the
quadratic part is at most \(\|\Delta\|^2\le2\sqrt d\,\|\Delta\|\).
These inequalities bound the absolute centered increments by \(16d\)
and their conditional variances by \(16de\).

Temporarily stop if the accumulated \(e\)'s reach \(2m\). Their
stopped sum is at most \(2m+4d\). Since \(0\le H\le m\), reaching
this stopping threshold would give a deviation of at least \(m\)
in the martingale \(\sum e-H+H_{\mathrm{initial}}\).
Freedman's inequality with variance bound \(16d(2m+4d)\) gives
probability at most \(\exp(-c_1 m/d)\) for an absolute \(c_1>0\).
The same inequality in both directions for each stopped \(P_r\)
after subtracting its drift, followed by a union bound over \(r\),
bounds the maximum deviation by
\(O(\sqrt{dm\log m}+d\log m)\) with probability tending to one.
In particular a choice exists which never reaches the stopping
threshold and obeys all these bounds. [Freedman's scalar inequality,
Theorem 1.1](https://arxiv.org/pdf/1101.3039#page=2)

At the end only \(O(dk)\) interior sites remain. Their final
rounding can change any \(P_r\) by \(O(dk)\). Conditionally on
the chosen walk, the earlier bounded-differences argument still
gives the required \(O(k\sqrt{\log(2k)})\) errors on the prescribed
lags and sum; the constant \(C_0\) can absorb the larger terminal
threshold. Restoring the sum costs at most that order of additional
changes. Finally every edge involving one background and one marked
site has zero contribution. At most \(12kB+3\sqrt m\) terms per lag
start on a marked site, even after the switches. Adding these
bounds to the accumulated drift gives the uniform estimate stated
in the theorem.

## A terminal interval and arbitrary additional lags at odd index

Let \(m=2h+1\) be sufficiently large and prescribe \(k\ge1\) lags
\(T\subseteq[1,h]\). Under the condition
\(k^3\sqrt{\log(2k)}\le c m\), with a sufficiently small absolute
\(c>0\), there is a word of squared total norm \(m\) such that
\[
 R(s)=0\quad(s\in T\ \text{or}\ L\le s\le h),\qquad
 L=\lceil h/2\rceil+O\bigl(k^3\sqrt{\log(2k)}\bigr).
\]
In particular \(L\le3h/4\), and \(L=h/2+o(h)\) whenever
\(k^3\sqrt{\log(2k)}=o(h)\). At all other nonzero lags the same word
satisfies \(|R(s)|=O(\sqrt{k m\log m}+k^2\log m)\).

### Two blocks with the same interior coordinates

Concatenate a block \(A_0,\ldots,A_h\) on physical axes \(e_0,e_1\)
and a block \(B_0,\ldots,B_{h-1}\) on \(e_2,e_3\). Put \(A_h=e_1\).
For \(0\le x<h\) use a sign times one of the four pairs
\[
 w_0=(e_0,e_2),\quad w_1=(e_0,-e_2),\quad
 w_2=(e_1,e_3),\quad w_3=(e_1,-e_3)
\]
as \((A_x,B_x)\). The pairs are mutually orthogonal in the direct sum
and have squared norm two. Regard their signed labels \(X_x\) as unit
vectors on four axes. Write
\(P(s)=\sum_{0\le x<h-s}X_x\cdot X_{x+s}\).
The blocks use disjoint physical axes and neither contains an internal
displacement \(m-s>h\). Counting the edges of the two blocks gives
\[
               R(s)=2P(s)+A_{h-s}\cdot e_1\qquad(1\le s\le h).
\]
Thus the label at \(h-s\) must be 0 or 1 at a lag we force to zero.

Use any four-square representation
\[
        4h+2=(2b_0)^2+(2b_1)^2+(2b_2+1)^2+(2b_3+1)^2 .
\]
Exactly two roots are odd, by reduction modulo four. Give them signs
one modulo four, so \(b_2,b_3\) are even. If the four sums of \(X\)
are \(b_0,b_1,b_2,b_3\), the sums on physical axes \(0,2,1,3\), in
that order, are \(b_0+b_1,b_0-b_1,1+b_2+b_3,b_2-b_3\).
Their squared norm is \(2\sum_i b_i^2+2(b_2+b_3)+1=2h+1\). Each
\(b_i\) is \(O(\sqrt h)\), and \(h\equiv b_0+b_1\bmod2\).

### Placing the switches

Put \(J=\lceil h/2\rceil+1\) and
\(B=\lceil C_0(k+2)\sqrt{\log(2k)}\rceil\). Use
\[
 L=J+\lceil C_1(k+1)^2B\rceil+3,\qquad
 I=\{h-L+1,\ldots,h-1\}.
\]
Choose \(C_0,C_1\) first. The hypothesis makes \(L\le3h/4\) when
\(c\) is small enough. Marked sites will carry labels 2 or 3 and must
belong to \(I\). Keep the site \(\lfloor h/2\rfloor\) and all sites
\(h-t\) for \(t\in T\) unmarked.

Join two sites when their ordinary distance is in \(T\). For each
\(t\in T\) with \(t<J\) and each \(d=\pm1\), reserve \(B\) copies of a
four-site switch. Put \(x,y\) on axis 2 with signs \(+,-\), and \(x+t,z\)
on axis 3 with signs \(d,-d\). The sole tested edge of the copy joins
\(x,x+t\). Allow no tested edges between copies. Moving both \(x,y\)
to axis 3 preserves all sums and adds \(d\) to \(P(t)\), since the
designated edge first joins different axes and then has product \(d\).
The other prescribed correlations are unchanged.

There are \(|I|-t\ge L-1-J\) choices of \(x\) with \(x+t\in I\).
After marking \(M\) sites, at most \(2(2k+1)M+2(k+1)\) choices put
either endpoint in a previous closed neighborhood or a forbidden site.
While placing switches \(M\le8kB\), so a sufficiently large \(C_1\)
leaves an eligible pair. Choose \(y,z\) successively in \(I\) outside
all forbidden sites and marked closed neighborhoods, now including
those of the new pair. Once every switch is in place, reserve
\(|b_2|+|b_3|\) isolated sites in \(I\) to supply the sums on the
marked axes. For this step the forbidden count is
\(O(k^2B+k\sqrt h+k)\). Its first term is at most a fixed constant
times \(ch\), and \(k\sqrt h+k=o(h)\). Reducing \(c\) keeps the
total below \(|I|\ge h/2\). Placing these
fillers last preserves the supply of pairs at the largest corrected lag.

Give the unmarked sites in \([0,a)\) label 0 and all other unmarked
sites label 1, using \(a=\lfloor h/2\rfloor\) or one more. Changing
\(a\) transfers one unmarked site, so the first population can be made
congruent to \(b_0\bmod2\). The marked population is even because
each switch occupies four sites and \(b_2,b_3\) are even. Consequently
the second population is congruent to \(b_1\bmod2\). Both populations
are of order \(h\).

### Rounding and checking the endpoint

On each unmarked axis initialize every variable to its required sum
divided by its population. Each tested background correlation is \(O(1)\),
being a sum of at most \(h\) products of magnitude \(O(1/h)\).
Apply the affine rounding argument above with *both* sums fixed. The
unmarked graph still has degree at most \(2k\). An independent set of
\(k+3\) interior sites suffices to preserve the \(k\) quadratic forms
and two sums along a move. Thus \(O((k+2)^2)\) interior sites remain
at the end. Independent rounding and sign flips to restore each sum
give errors \(O((k+2)\sqrt{\log(2k)})\) in all tested correlations.

For \(t<J\) in \(T\), use the required number of reserved switches.
For \(t\ge J\), the two unmarked sections have at most \(J\) sites
each, hence no equal-label edges at that distance. At such \(t\in T\)
there are no tested edges between marked sites either. At every
\(s\ge L\) the marked sites have diameter less than \(L\), and
unmarked-to-marked edges always join different labels. The endpoint
term vanishes on \(T\) by the exclusions, and at \(s\ge L\) because
\(h-s\notin I\). The block identity now gives all the stated zeros.

For the remaining lags use the randomized affine moves above with
\(k+3\) chosen coordinates and two sums as constraints. Each
aperiodic lag still has at most one forward and one backward edge at
any site. Its linear coefficients, quadratic increments and
conditional variance have the same bounds as in the cyclic proof,
since only edges within a single unmarked axis enter a quadratic
form. The same drift and martingale estimates therefore give
\(O(\sqrt{k h\log h}+k^2\log h)\) for all unmarked contributions
simultaneously. At most \(8kB+O(\sqrt h)\) terms per lag start on
marked sites, even after correction. Multiplication by two and the
single endpoint term give the asserted physical correlation bound.

The resulting order-\(4m\) sign matrix has full rank. In fact this
holds for every assignment in this two-block layout. Let \(U\) record
the physical \(e_1\) entries of the long block, and \(V\) the \(e_3\)
entries of the short block, both indexed starting at zero. Away from
the long endpoint they have identical support, namely the sites of
labels 2 and 3. Thus their integer polynomials satisfy
\[
                         U(z)-V(z)\equiv z^h \pmod 2 .
\]
If a root of unity killed both, its monic cyclotomic polynomial
would divide both in \(\mathbb Z[z]\). Its reduction modulo two
still has positive degree and constant term one, so cannot divide
\(z^h\). Shifting \(V\) back to its physical position multiplies it
by a nonvanishing monomial. At every \(m\)-th root of unity at
least one physical channel is consequently nonzero. The eigenvalues
of each diagonal Gram block in the Goethals–Seidel matrix are four
times the sum of the squared absolute channel values at these roots.
Every such eigenvalue is positive.

### A longer terminal interval without additional prescriptions

Use the same block identity and partition \(0,\ldots,h-1\) into four
successive sections with labels \(0,1,2,3\). Give them lengths
\(h/3+O(1),h/3+O(1),h/6+O(1),h/6+O(1)\), each congruent to
\(b_i\bmod2\). Round the first three lengths to the indicated
parities and take the remainder for the last, using
\(\sum_i b_i\equiv h\bmod2\). The signs in each section can now
give its required sum. Let \(L_0\) be the larger of the longest
section length and one plus the combined length of the last two.
For \(s\ge L_0=h/3+O(1)\) no equal-label edge survives and \(A_{h-s}\)
lies on \(e_0\), so \(R(s)=0\). Independently shuffling the required
signs in each section gives pair-product means \(O(1/h)\) at
distinct sites in that section. A transposition changes at most
four edges by at most two each, so bounded differences gives
\(O(\sqrt{h\log h})\) simultaneously on the other lags.

There is a geometric limit to this last argument. To avoid the endpoint,
the first \(h-L_0+1\) sites may use only labels 0 and 1. Each label
can occur at most \(L_0\) times if its ordinary diameter is less than
\(L_0\). Thus \(h-L_0+1\le2L_0\). A smaller onset by this layout
would require cancellation among surviving edges.

### Exact completion in this particular layout

If \(R(s)=0\) at *every* nonzero lag, the even integer \(2P(s)\)
must cancel \(A_{h-s}\cdot e_1\in\{0,\pm1\}\). Hence the endpoint
contribution is zero at every site and only labels 0 and 1 occur.
Let \(U,V\) be their disjoint signed ternary words of length \(h\).
The remaining aperiodic equations are \(N(U)+N(V)=h\), where
\(N(f)=f(z)f(z^{-1})\). Consequently \(U+V,U-V\) are a binary
Golay pair. Conversely any binary Golay pair of length \(h\) gives
the required \(U,V\) by taking its half-sum and half-difference.

For completeness, an odd \(h>1\) cannot be a binary Golay length.
For a candidate pair \(C,D\) put \(b_i=C_iD_i\). At nonzero lag
\(s\), the terms \(C_iC_{i+s}+D_iD_{i+s}\) are nonzero exactly
where \(b_i=b_{i+s}\), and then equal \(2\) or \(-2\). Vanishing of
the sum requires an even number of matches. Thus
\(\prod_{i=0}^{h-1-s} b_i b_{i+s}=(-1)^{h-s}\) for \(1\le s<h\),
and the empty product gives the same identity at \(s=h\).
Dividing the identities at \(s\) and \(s+1\) gives
\(b_s b_{h-1-s}=-1\) for \(1\le s<h\). The middle index contradicts
this when \(h\) is odd. This obstruction applies to the paired
two-block alphabet just used. The earlier four-axis cyclic
construction with arbitrary prescribed lags imposes no such alphabet.
