# A tight frame of sign rows orthogonal to prescribed Hadamard rows

Fix $0<\epsilon<1$. At every sufficiently large multiple of four
$n$, one can form $q\asymp_\epsilon n/\log^7 n$ orthogonal sign
rows $P$ of length $n$, then draw another sign row $X$ such that
\[
 PX=0,\qquad
 \mathbb E[XX^{\mathsf T}]=\frac{n}{n-q}
       \left(I-\frac{P^{\mathsf T}P}{n}\right).                   \tag{1}
\]
Here $P$ is the matrix of the prescribed rows and $X$ is written as
a column. Within the panel construction below, the choice and ordering
of the $q$ matched source rows, and all of their panel signs, are
arbitrary. The law is finite and can be chosen rational. Thus equal
repetitions after clearing denominators give a tight frame of actual
sign vectors for the whole orthogonal complement.

## Widths with enough copies for rounding

Write $L=\log_2 n$, let $R$ be the least even integer at least
$L^6$, and take $B$ to be the largest power of two at most
$n/(1000RL)$. We use the prime-progression estimate and dyadic
existence bound of the comparable-width decomposition. They apply with
this $B$ since $B=n^{1-o(1)}$.
[Comparable Hadamard orders and the prime estimate](matched_panel_lengths.md)

Take $T=2^k$ as there, with
$k=\lceil C\log n/\log\log n\rceil$, and $J=\log_2(B/T)$.
Consider $g=2k+J+3=O(L)$ formal types of widths
\[
 B,\quad B+2^jT\ (0\le j\le J),\quad
 b_j\ (0\le j\le k),\quad c_j=2b_j-b_{j+1}\ (0\le j<k).
\]
Use distinct type names even when two widths coincide. For any multiple
of four $u\bmod T$ the cited prime estimate supplies Hadamard orders
$b_j\in[1.3B,1.4B]$ with $b_j\equiv 2^j u\pmod T$.
The $c_j$ and $b_k$ are multiples of $T$ in $[B,2B]$, so all
listed widths have Hadamard matrices.

Start with $R$ panels of every type and one extra $b_0$. Their total
width modulo $T$ is $(1-R)u$ because
$\sum_{j=0}^k 2^j=2T-1$. Choose
$u\equiv(1-R)^{-1}n\pmod T$. The inverse exists and $4\mid u$.
The remaining width is now a multiple of $T$ and exceeds $n/2$.
Let $S=\sum_{j=0}^J(B+2^jT)$. Append as many complete copies of this
list as possible while leaving at least $4B(J+1)$ width. Since
$B(J+1)\le S\le2B(J+1)$ and $J\asymp L$, this adds $O(R)$
copies per ladder type and leaves less than $6B(J+1)$.
Write the residue of what remains modulo $B$ as a sum of distinct
$2^jT$. For each summand append a panel of width $B+2^jT$.
This uses at most $2BJ$, and the remaining nonnegative multiple of
$B$ takes at most $6(J+1)$ panels of width $B$. Thus the formal
types have widths $w_i\in[B,2B]$ and multiplicities
\[
 R\le m_i\le C_0 R,\qquad \sum_i m_i w_i=n.                       \tag{2}
\]
The number of panels $D=\sum_i m_i$ satisfies $n/(2B)\le D\le n/B$.

The hyperplane $w^\perp\subset\mathbb R^g$ has a real basis of
integer vectors with coordinates bounded by $K=O(L)$. Indeed,
equal-width types give unit differences. The relations $2B=B+B$,
$2(B+2^jT)=B+(B+2^{j+1}T)$, the binary expansions of each
$c_j-B$ and $b_k-B$, and $2b_j=b_{j+1}+c_j$ give the rest.
In a binary expansion $d-B=\sum_{j\in U}2^jT$ the relation is
$d+(|U|-1)B=\sum_{j\in U}(B+2^jT)$. A linear functional
annihilating these relations takes on every type $i$ the value
$w_i$ times its value on the $B$-type divided by $B$, by descending
the two ladders. Hence the displayed relations span the hyperplane.
Selecting independent ones gives the claimed basis.

## An exact second moment on the width types

Let $1\le q\le(1-\epsilon)B$ and put $\lambda=n/(n-q)$. The
aggregate moment required for one matched source label will be
\[
 C=\lambda\left(\operatorname{diag}(m_i/w_i)-
                          \frac{mm^{\mathsf T}}n\right),             \tag{3}
\]
where $m=(m_1,\ldots,m_g)^{\mathsf T}$. Its kernel is
$\mathbb R w$. Its nonzero eigenvalues lie between
$cR/B$ and $C_1R/B$. Indeed, if $D_0=\operatorname{diag}(m_i/w_i)$
and $a_i=\sqrt{m_iw_i/n}$, then
$C=\lambda D_0^{1/2}(I-aa^{\mathsf T})D_0^{1/2}$. The nonzero
eigenvalues are those of the compression of $\lambda D_0$ to
$a^\perp$, which gives the bounds from (2).

Every point of $w^\perp$ is within Euclidean distance
$E=g^{3/2}K$ of an integer point of that hyperplane. Express it in
the chosen basis, then round each of the $g-1$ coefficients to its
nearest integer. Take $H=R/2$. For every unit vector $x\in w^\perp$,
round $Hx$ this way to $z$. Then
\[
 H-E\le\|z\|_2\le H+E<R,\qquad
 \left\|x-\frac{z}{\|z\|_2}\right\|_2\le2E/H=:\delta .
\]
In particular $g\delta=o(1)$. Let $\mathcal Z$ be the finite set
of all such integer relations in the displayed norm range. Then
\[
                      C=\sum_{z\in\mathcal Z}t_z zz^{\mathsf T},
                       \qquad t_z\ge0.                              \tag{4}
\]
To prove this, work on $w^\perp$ and let $Y$ be a nonzero symmetric
form nonnegative on each $z$. Proximity to a tested direction gives
$x^{\mathsf T}Yx\ge-2\delta\|Y\|_{\rm op}$ on the whole unit sphere.
For $2\delta<1$ the largest positive eigenvalue of $Y$ therefore
equals $\|Y\|_{\rm op}$. The positive and negative parts of $Y$
give
\[
 \operatorname{tr}(YC)\ge
 (\lambda_{\min}(C|_{w^\perp})-
      2g\delta\lambda_{\max}(C))\|Y\|_{\rm op}>0 .
\]
Separation from the finitely generated closed cone now proves (4).
Both the target matrix and the generators are rational, so a rational
nonnegative solution can be chosen by retaining a linearly independent
subset in a conic representation and solving the resulting linear
system. Taking traces in (4) gives
\[
                  M:=\sum_z t_z=O(g/(BR)),                          \tag{5}
\]
since every squared norm in (4) is at least $(H-E)^2$.

## Distributing a relation among actual panels

Write $h=(i,j)$ for copy $j$ of type $i$, and let
$\ell_h=w_i$. For one matched label we construct a finite measure on
ternary words $v=(v_h)_{h=1}^D$ satisfying $\sum_h\ell_h v_h=0$
and
\[
 \int v_hv_{h'}=
 \lambda\left(\frac{\mathbf 1_{h=h'}}{\ell_h}-\frac1n\right).       \tag{6}
\]
For each $z$ in (4) use mass $t_z$. In type $i$ choose
$|z_i|$ copies uniformly without replacement and give them the
common sign of $z_i$. Set all other coordinates to zero. This is
possible since $|z_i|<R\le m_i$. The aggregate of type $i$ is
$z_i$, so its aggregate covariance with type $j$ equals $C_{ij}$.
The individual diagonal contributions
$d_i^0=\sum_z t_z |z_i|/m_i\le M$
are smaller than $d_i=\lambda(1/w_i-1/n)$ for all large $n$.

Put $e_i=2\lfloor m_i/2\rfloor/m_i$ and
$p=\max_i(d_i-d_i^0)/e_i$. Add one event of mass $p$.
Independently in each type activate it with probability
$(d_i-d_i^0)/(p e_i)$. On activation put equally many plus and minus
signs uniformly on $2\lfloor m_i/2\rfloor$ distinct copies and set all
other entries to zero. Otherwise the entire type is zero. Each
type sum vanishes, every diagonal becomes $d_i$, and the whole
measure is exchangeable under permutations within types. For distinct
types the moment per pair is $C_{ij}/(m_i m_j)=-\lambda/n$.
Within a type the common moment between distinct coordinates is
\[
       \frac{C_{ii}-m_i d_i}{m_i(m_i-1)}=-\lambda/n.
\]
This proves (6). A final independent overall fair sign makes every
first moment zero. The mass used for one label is
\[
                m_* = M+p\le (1+o(1))/B,                            \tag{7}
\]
since $e_i=1-O(1/R)$, $q/n=O(1/D)$ and $g/R=o(1)$.
All masses and activation probabilities can be chosen rational.

## The distribution on sign rows

In each panel $h$ take a Hadamard matrix of order $\ell_h$.
Choose $q$ different rows and label them $1,\ldots,q$, allowing
independent sign changes in each panel and label. The concatenated
rows with the same label form $P$. Give each label its own disjoint
copy of the measure of mass $m_*$. The total is $qm_*<1$ for all
sufficiently large $n$ by (7). In an event attached to label $s$,
use $v_h$ times its row in every panel with $v_h\ne0$. In every
other panel use a uniformly chosen unused Hadamard row with an
independent fair sign. On the remaining event of mass $1-qm_*$ use
such unused rows everywhere. Every outcome is a sign vector. The dot
product with the selected label is $\sum_h\ell_hv_h=0$. The other
labels are orthogonal in every panel.

Use, in each panel, its signed Hadamard rows divided by
$\sqrt{\ell_h}$ as an orthonormal basis. The coordinates on label
$s$ are $\sqrt{\ell_h}v_h$ in its own events and zero elsewhere.
Equation (6) gives their covariance
$\lambda(I-aa^{\mathsf T})$, where now $a_h=\sqrt{\ell_h/n}$.
The anchor with this label has direction $a$. Different matched
labels have zero cross moment, as do distinct unused coordinates by
their independent signs across panels and disjoint selection within a
panel. The same signs kill mixed matched and unused moments.
Each unused basis coordinate in panel $h$ has second moment
\[
 \frac{\ell_h}{\ell_h-q}\left(1-q\lambda(1/\ell_h-1/n)\right)
 =\lambda .
\]
This proves (1). Taking $q=\lfloor(1-\epsilon)B\rfloor$ gives the
stated order of growth.

## Finite frames and square samples

Write $d=n-q$. Clear the denominators of the probability law, taking
a common multiple $N$ also divisible by $d$. The $N$ sign marks
form a rectangular matrix with column Gram $N\lambda(I-P^{\mathsf T}P/n)$.
Appending $N/d$ copies of each of the $q$ anchors gives $Nn/d$
rows with exactly orthogonal columns. The total number of rows depends
on the denominators in (4).

For a square completion formed from $P$ and $d$ independent marks,
\[
               \mathbb E\det(Y)^2=n^q d!\,(n/d)^d.
\]
In orthonormal coordinates on the complement, the determinant
expansion and independence give $d!\lambda^d$ for the expected
squared minor of the marks. The anchors contribute $n^q$.
For a fixed pair of distinct columns, write $s=(P^{\mathsf T}P)_{ij}$.
The inner product of those two columns in the same square completion
has the law
\[
              s+2\operatorname{Bin}\!\left(d,\frac{1-s/d}{2}\right)-d.
\]
Here $d-s$ is even since $n$ is even, and $|s|\le q=o(n)$.
Stirling's formula at the binomial mean gives probability
$(1+o(1))\sqrt{2/(\pi n)}$ of orthogonality, uniformly in the pair.
Thus exact isotropy gives an exact rectangular tight frame and a
determinant bound at square size. In that square model the probability
of a failed column pair tends to one.

One choice of the joint distribution of unused labels also controls
row pairs. Number the unused rows in each panel from zero and take its
label to be $\lfloor U(\ell_h-q)\rfloor$, using one uniform $U$ on
$[0,1)$ per mark. Keep all its free panel signs independent. This
gives the same covariance as before and still has a finite rational
output law, since the label changes only at rational breakpoints.
Two independent marks can share an unused label in any panel only if
$|U-U'|<1/(B-q)$. Sharing a matched label requires that both marks
choose the same one of the $q$ disjoint events of mass $m_*$. Without
either coincidence, the rows are orthogonal in every panel. Thus a pair
of marks fails with probability at most
\[
       2/(B-q)+q m_*^2=O_\epsilon(1/B)
                      =O_\epsilon(\log^7 n/n).
\]
All pairs involving a prescribed row are orthogonal. The binomial
calculation for columns applies to this choice as well.
