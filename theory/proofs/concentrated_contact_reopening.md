# Reopening contacts concentrated in a few rows or columns

Let $n=4m$, $v=n-1$, $h=n-2$, $Q=I-J/v$ and $\mu=(2m-1)/v$.
Suppose $x=\mu J+sO$ is in the unit cube, where $s>0$ and
$O^TO=OO^T=Q$. A contact is an entry equal to zero or one.

Fix $0<\delta<1$. There is $c_\delta>0$ such that the following holds
at every sufficiently large order. Suppose the contacts lie in a set
of $r\le c_\delta n$ rows. If every two of these rows have at least
$\delta n$ columns free of contacts in both, one can strictly reopen
every contact while increasing the scale. Include identical rows in
this condition if $r=1$. Transposition gives the column version.
In particular the hypothesis on the free columns holds, with some
fixed $\delta>0$, if each of the $r$ rows has at most
$(1/2-\varepsilon)n$ contacts for fixed $\varepsilon>0$. The total
number of contacts can be of order $n^2$, and their columns can
include all $v$ labels.

An explicit sufficient condition is $r+\Delta\le n/64$, where
$\Delta$ is the largest number of contacts in a covered row.

More precisely, there is a smooth disk about the starting frame in
which the squared scale is $s^2(1+\gamma|z|^2)$ for any fixed
$0<\gamma<1$. Every point of the punctured disk is strictly inside
the cube. The [circular Brownian construction](isotropic_tangent_noise.md#reopening-contacts-by-a-second-order-rotation)
then gives an Itô continuation with bounded drift and noise and a
deterministic increasing squared scale. The radius guaranteed by
this argument may depend on the starting frame.

## Two copies of the constrained rows

All operators below act on the $h$-dimensional contrast space.
For a covered row $i$ put $y_i=O^TQe_i$ and let $F_i$ be the span
of the vectors $Qe_j$ in its contact columns. The Gram matrix of the
$y_i$ is $I_r-J_r/v$. Write $U=\operatorname{span}\{y_i\}$. We want
two mutually orthogonal isometric copies of $U$ in $U^\perp$, in
both of which the image of $y_i$ is perpendicular to $F_i$.
Construct them one after the other. At either stage the working
space $W$ is perpendicular to $U$ and the copies already obtained.
Its codimension is at most $2r$. Inside $W$ put
$$
 S_i=W\cap F_i^\perp,\qquad D_i=W\ominus S_i,\qquad d_i=\dim S_i .
$$
Since $F_i+F_j$ is spanned by at most $v-\delta n$ vectors,
$$
               \dim(S_i\cap S_j)\ge\delta n-2r-1.                 \tag{1}
$$
This also bounds each $d_i$ below.

We construct vectors $z_i\in S_i$ with the prescribed Gram. Let $Z$
have the previously chosen vectors as its columns. Stop if any
$\|P_{D_j}Z\|_{\rm op}\ge1-\delta/16$. Before stopping,
$$
 Z^TP_{S_i}Z=Z^TZ-Z^TP_{D_i}Z\succeq(\delta/16)I
$$
when $r/n$ is sufficiently small in terms of $\delta$, because
$Z^TZ=I-J/v$ on the old indices. In $S_i$ take the minimum-norm
vector $u_i$ whose inner products with the old vectors are all
$-1/v$. It lies in $\operatorname{im}(P_{S_i}Z)$ and satisfies
$\|u_i\|^2\le16r/(\delta v^2)$. Set
$$
 z_i=u_i+\alpha_i g_i,\qquad
 \alpha_i=(1-1/v-\|u_i\|^2)^{1/2},
$$
where $g_i$ is conditionally uniform on the unit sphere of
$S_i\cap(\operatorname{im}Z)^\perp$. This preserves the claimed Gram
and $0\le\alpha_i\le1$. The dimension of that sphere's ambient space
is at least $d_i-r$. After any stop use zero increments in both
parts. The matrix of all the $u_i$ has operator norm bounded by its
Frobenius norm, at most $4r/(v\sqrt\delta)$.

Here is why a choice completing all $r$ steps exists. Write $N$ for
the matrix of columns $\alpha_i g_i$. Fix a unit $t\in\mathbb R^r$
and a forbidden space $D=D_j$. For every $b\in D$,
$$
 \mathbb E\exp\langle b,P_DNt\rangle\le
 \exp(b^TBb/2),\qquad
 B=\sum_i\frac{t_i^2 P_DP_{S_i}P_D}{d_i-r}.
$$
Indeed the even moments of a uniform coordinate in dimension $k$ are
$(2l-1)!!/[k(k+2)\cdots(k+2l-2)]$ in degree $2l$, and the odd moments
vanish. Thus its moment generating function is bounded by that of a
normal variable of variance $1/k$. Apply this to each conditional
draw and iterate. A stopped zero draw satisfies the same inequality.
By (1),
$$
 \|B\|_{\rm op}\le \frac{2}{\delta n},\qquad
 \operatorname{tr}B
 \le\max_i\frac{d_i-(\delta n-2r-1)}{d_i-r}
 \le 1-\delta/2
$$
for $c_\delta$ sufficiently small and $n$ large.

Integrating the directional bound at $b=\sqrt\lambda\,g$, where
$g$ is a standard Gaussian in $D$, gives
$\mathbb E\exp(\lambda\|P_DNt\|^2/2)\le\det(I-\lambda B)^{-1/2}$.
For $\lambda\|B\|_{\rm op}\le1/2$, the logarithm on the right is
at most $(\lambda/2)\operatorname{tr}B+
(\lambda^2/2)\|B\|_{\rm op}\operatorname{tr}B$. Taking
$\lambda=\delta^2n/32$ and using Markov's inequality shows that
$\|P_DNt\|^2>1-\delta/4$ has probability at most
$\exp(-c\delta^3 n)$ for an absolute $c>0$.
Apply this bound to each $D_j$ and a $\delta/64$-net of the unit
sphere in $\mathbb R^r$ of size at most $(1+128/\delta)^r$.
After decreasing $c_\delta$, with positive probability all $j$ satisfy
$$
 \|P_{D_j}N\|_{\rm op}\le
 \frac{\sqrt{1-\delta/4}}{1-\delta/64}\le 1-\delta/10 .
$$
The same bound holds for every prefix of $N$. Choose $c_\delta$
also so that $4r/(v\sqrt\delta)<\delta/40$. Adding the $u_i$ then
keeps every prefix below $1-\delta/16$ at every gate. No stop has
occurred on this event, and the chosen $z_i$ give the required copy.

For the explicit condition $r+\Delta\le n/64$, instead stop at
$\|P_{D_j}Z\|_{\rm op}\ge3/4$. The projected Gram is at least
$(1-r/v-9/16)I\succeq I/4$. Thus all the correction columns
together have Frobenius norm at most $2r/v$. At each of the two
stages $\dim D_j\le\Delta$ and $d_i-r\ge k=h-3r-\Delta$.
For fixed unit $b\in D_j,t\in\mathbb R^r$, the conditional moment
bound just proved yields
$\Pr(|\langle b,Nt\rangle|>1/3)\le2\exp(-k/18)$.
Use $1/4$-nets on both spheres. Replacing each vector of a bilinear
test by a net point costs at most half the operator norm in total.
Consequently all $\|P_{D_j}N\|_{\rm op}$ are at most $2/3$ except
with probability $2r\,9^{r+\Delta}\exp(-k/18)=o(1)$, because
$k\ge61n/64-2$. For large $n$, $2/3+2r/v<3/4$, so all gates pass.

## A cover using both rows and columns

There is a separate elementary condition for a mixed cover. Take $d$
rows and columns covering all contacts. A chosen row supplies the
vector $y_i=O^TQe_i$ and a chosen column supplies $y_i=Qe_i$.
For each cover vertex assign it its incident contacts and let $F_i$
span their vectors on the opposite axis. Write $\Delta=\max_i\dim F_i$
and $G_{ij}=\langle y_i,y_j\rangle$. Suppose
$$
 G_{ii}>\sum_{j\ne i}|G_{ij}|\quad\text{for all }i,\qquad
 h-2d-2\Delta\ge d(d+1)/2,\qquad 4d\le h.
$$
Then the same two target copies exist. Within $W$ as above, choose
mutually orthonormal vectors $f_i$ perpendicular to $F_i$ and
$f_{ij}$ perpendicular to $F_i+F_j$ for $i<j$. Each choice has
ambient dimension at least $h-2d-2\Delta$ even at the second stage.
At most $d(d+1)/2-1$ preceding vectors have to be avoided.

Give target $i$ the component
$\sqrt{G_{ii}-\sum_{j\ne i}|G_{ij}|}\,f_i$. On $f_{ij}$ give
targets $i,j$ components $\sqrt{|G_{ij}|}$ and
$\operatorname{sgn}(G_{ij})\sqrt{|G_{ij}|}$. These targets have
Gram $G$ and each target $i$ is perpendicular to $F_i$.
The diagonal dominance also gives $\dim U=d$. This applies, for
example, at a warm frame with $\max |O_{ij}|\le2/\sqrt n$ if
$d\le c_\varepsilon\sqrt n$ and
$\Delta\le(1/2-\varepsilon)n$ with $c_\varepsilon$ small.
Indeed the same-axis inner products off the diagonal are $-1/v$,
and mixed ones are entries of $O$.

## The rotation on the disk

Write $U_1,U_2$ for the two copies. Choose a third isometric copy
$U_3$ orthogonal to all three spaces, possible since $4r\le h$.
Identify $U\oplus U_1\oplus U_2\oplus U_3$ with a quaternionic space
using the three isometries. Left multiplication by the first two
imaginary units gives skew maps $K_1,K_2$ which take $U$ to $U_1,U_2$
by those chosen isometries. Extend the maps by zero on the complement.
On this four-copy space, $K(z)=z_1K_1+z_2K_2$ satisfies
$K(z)^2=-|z|^2I$. At any contact,
$\langle y_i,K(z)Qe_j\rangle=0$ by the choice of the copies. Thus
the corresponding entry of $O\exp K(z)$ on contrasts is exactly
$O_{ij}\cos|z|$. For a contact assigned to a column, apply the same
calculation with its column vector in $U$ and skewness on the other
axis. All rotations here extend as isometries on contrasts
and $O$ continues to annihilate constants.

Set $\Gamma(z)=\mu J+s\sqrt{1+\gamma |z|^2}\,O\exp K(z)$. At a
contact the displacement from $\mu$ is multiplied by
$\sqrt{1+\gamma |z|^2}\cos|z|$, strictly between zero and one for all
sufficiently small nonzero $z$. The remaining cells retain slack by
continuity. This proves the asserted interior disk and its scale law.
The rows participating in the contacts may change after a restart;
the theorem gives no lower bound on the probability of retaining
the common-free-column hypothesis through rounding.
