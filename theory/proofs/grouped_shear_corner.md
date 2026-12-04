# Joining the two sign borders on a pair of Walsh characters

At every sufficiently large multiple of four, the grouped sign core admits
two sign wings and a sign corner that simultaneously satisfy the row and
column Gram equations on the first character pair and its associated
border coordinates. We give the construction and count the ordinary
row and column pairs whose orthogonality still has to be decided.
[Construction of the core](grouped_shear_completion.md#an-exact-sign-core-by-separating-the-character-pairs)

## The two singular spaces

Fix a real exponent $a>0$, put $s=1024$, and take the core parameters of
the linked proof. In particular $t$ is dyadic of size $(\log n)^a$,
$\ell=t-1$, $b=m^2$, $h=sb$, $G=gh$, $r=gb$, and $n=\ell G+M$.
We have $u=tsv$, $n=tuh+4w$, and $M/G\to1-1/s$. The three real
outer coefficient matrices $U,V,W$ of order $g$ have disjoint supports,
self Grams $uI,vI,wI$ on either axis, and vanishing symmetrized mixed
Grams on either axis. The symmetric sign matrix $D$ of order $b$
satisfies $D^2=bI$. Write $X$ for the native sign core of side
$\ell G$ and $B$ for its compression to tag constants in orthonormal
coordinates. On tag contrasts the squared scale already equals $n$.

Use the two normalized characters $p/\sqrt s,q/\sqrt s$ from the
first pair, with common eigenvalue $\epsilon\sqrt s$ for the spatial
Hadamard matrix. On their span across all local blocks, $B$ is

$$
B_1=\begin{pmatrix}
 -\epsilon\sqrt s\,U\otimes D & \ell sV\otimes D-2W\otimes I_b\\
 -2W\otimes I_b &-\epsilon\sqrt s\,U\otimes D
\end{pmatrix}.
$$

Two isometries from $\mathbb R^r$ into this space are

$$
J_R=\frac1{\sqrt{u+sv}}\binom{U^{\mathsf T}}{\epsilon\sqrt s V^{\mathsf T}}
      \otimes I_b,\qquad
J_L=\frac1{\sqrt{u+sv}}\binom{\epsilon\sqrt s V}{U}\otimes I_b .
$$

Put $S_0=2W^{\mathsf T}\otimes I_b-sV^{\mathsf T}\otimes D$ and
$c=4w+s^2bv$. Multiplication gives $B_1J_R=J_L S_0$ and
$B_1^{\mathsf T}J_L=J_R S_0^{\mathsf T}$. Here the mixed terms use
anti-amicability, and the diagonal terms use $u=tsv$.
Both Grams of $S_0$ equal $cI$. On the orthogonal complement of
these isometries within the first pair, the squared singular value
is $n$ with multiplicity $r$, by the characteristic polynomial for
the core. The missing squared scale on the low space is
$n-c=\ell h(u+sv)$.

## Two sign wings with the same border subspace

Use $k=32$ and $m_0=s/4=256$. For all sufficiently large $n$, the
five highest outer dyadic levels belong to $U$. Group outer indices
in batches of $k$ by varying their five high bits at fixed lower
index. In this ordering every block of $V$ or $W$ between two
batches is a scalar times $I_k$.

Take the ordinary Walsh matrix $K_A$ of order $k$ and put
$K_B=\operatorname{diag}(\xi)K_A$, where
$\xi(x)=(-1)^{x_1x_2+x_3x_4}$ on five bits. The entries of
$K_A^{\mathsf T}K_B/k$ belong to $\{0,1/4,-1/4\}$.
Indeed, its Fourier sum splits into two sums on pairs of coordinates,
each of magnitude two, and a sum on the fifth coordinate equal to
zero or two. For each $\nu\in\{A,B\}$ form an orthogonal matrix
$T_\nu$ of order $r$, with diagonal blocks
$(K_\nu\otimes D)/\sqrt{kb}$ on the batches. Form the $r\times M$
integer matrix $S$ by taking every **column** of $\sqrt{kb}T_A$ and
$\sqrt{kb}T_B$ exactly $m_0$ times and then adding zero columns.
The active part uses $2m_0r=G/2<M$ columns. Since
$SS^{\mathsf T}=2m_0kbI=16hI$, the map $E=S^{\mathsf T}/\sqrt{16h}$
is an isometry into the border.

We need two $G\times M$ sign matrices $A,C$. At each of the $b$
spatial indices an anchor column $z$ of $S$ has at most $k$
nonzero entries. Prescribe the two unnormalized Walsh sums of the
local sign entries in these matrices by

$$
(P_A,Q_A)=a_0(\epsilon\sqrt s Vz,Uz),\qquad
(P_C,Q_C)=a_0(U^{\mathsf T}z,\epsilon\sqrt s V^{\mathsf T}z),
\qquad a_0=\sqrt s/4=8 .
$$

The operators act on the outer coordinate only. At each outer label
at most one of the selected entries meets $V$ (or $V^{\mathsf T}$).
Consequently both sums are multiples of eight with
$|P|+|Q|\le a_0(\sqrt s+k)\le s$.
After multiplying local signs by $p$, prescribe sums $(P+Q)/2$ and
$(P-Q)/2$ on the two cells of $pq$. Each cell has $2m_0$ sites.
Use two copies of a word of length $m_0$ with sum $(P\pm Q)/4$.
The parity and magnitude just checked ensure such a word exists.
Across the $m_0$ copies of each anchor, cycle the word through its
$m_0$ shifts. The mean in each cell is constant, so the packet mean
of the original signs equals its first-pair projection. Site orderings
can be chosen separately for each packet and cell. For the padded
columns take signs with both character sums zero.

With $\alpha=\sqrt{h(u+sv)}$, the individual sums determine the first
identity for each wing below, and averaging within packets gives the
second:

$$
 A^{\mathsf T}J_L=\alpha E,\quad AE=\alpha J_L,\qquad
 C^{\mathsf T}J_R=\alpha E,\quad CE=\alpha J_R .
$$

Indeed, on the normalized two-character coordinates the projected
columns are $a_0\sqrt{u+sv}\,J_L S/\sqrt s$ and
$a_0\sqrt{u+sv}\,J_R S/\sqrt s$, respectively. Both wings annihilate
the appropriate high space when transposed. The packet means can also
carry a third character while retaining all four identities.
[Rank of the packet means](grouped_shear_packet_rank.md)

## A sign corner with the required action and adjoint

Let $Z$ be an $M\times M$ sign matrix. In its active part the packet
of each anchor has $m_0$ rows or columns. Between an anchor in basis
$\nu$ and one in basis $\mu$, use a square sign block of side $m_0$
whose row and column sums are the corresponding entry of

$$
 N_{\nu\nu}=T_\nu^{\mathsf T}(-2W\otimes I_b)T_\nu,\qquad
 N_{\nu\mu}=T_\nu^{\mathsf T}(sV\otimes D)T_\mu\quad(\nu\ne\mu).
$$

For equal bases the possible sums are $0,\pm2$ because $W$ acts
identically on the five high bits. For distinct bases they are
$0,\pm s/4$ by the Fourier sum above and $D^{\mathsf T}DD/b=D$.
Each sum $N$ is even and $|N|\le m_0$. A circulant with
$(m_0+N)/2$ plus signs per row realizes it on both axes.
Between active and padded coordinates balance the signs over each
active packet. The padded-by-padded corner can have arbitrary signs.
Each active row packet now sees one contribution from each source
basis. Their sum, in common coordinates, is $-S_0^{\mathsf T}$.
The column sums give the adjoint identity. Thus

$$
             ZE=-ES_0^{\mathsf T},\qquad Z^{\mathsf T}E=-ES_0.
$$

Let $P_\ell=I_G\otimes\mathbf1_\ell$. The ordinary sign square is

$$
 Y=\begin{pmatrix}X&P_\ell A\\ C^{\mathsf T}P_\ell^{\mathsf T}&Z\end{pmatrix}.
$$

From $J_R\oplus E$ to $J_L\oplus E$ its matrix in isometric
coordinates is

$$
 \begin{pmatrix} S_0&\sqrt{n-c}I\\
                 \sqrt{n-c}I&-S_0^{\mathsf T}\end{pmatrix}.
$$

Both Grams of this block equal $nI$. The adjoint identities make it
a reducing block between the indicated right and left subspaces.
Including the $r$ high directions and the $(\ell-1)G$ tag contrasts,
at least $(\ell-1)G+3r$ singular values of $Y$ equal $\sqrt n$.
The complement has dimension $G+M-3r$.

## What remains for the probability estimate

Compress $Y$ to the normalized tag constants and the border. Its
matrix there is $K=\left(\begin{smallmatrix}B&\sqrt\ell A\\
\sqrt\ell C^{\mathsf T}&Z\end{smallmatrix}\right)$. In either
compressed Gram let $e_{gg},e_{gb},e_{bb}$ count unordered
off-diagonal nonzeros among group labels, across group and border
labels, and among border labels. Every diagonal of the full Grams
equals $n$ since the entries of $Y$ are signs. The contrasts then
force the compressed diagonal to equal $n$ as well and every pair
of distinct tags in the same group is orthogonal. Undoing the
compression gives the exact mixed failure probability

$$
 p(Y)=\frac{\sum_{\rm axes}(\ell^2 e_{gg}+\ell e_{gb}+e_{bb})}{n(n-1)} .
$$

A proof of the strict bound requires this numerator below $n$ in
expectation. Its support in the complementary singular spaces gives
no such count by itself. For the two-character packet averages above,
a rank bound actually puts the numerator above $n$ at large orders.
The third-character variant removes that rank obstruction. For the
corner just constructed, its cross-Gram errors still force many
ordinary pairs to fail, as we now show.
[Packet rank and pair bound](grouped_shear_packet_rank.md) ·
[Two-axis stopping criterion](gram_pair_threshold.md)

### Counting border partners after the third character is added

Use the extra swap-invariant character $\chi$ and the two packet
means in the [rank repair](grouped_shear_packet_rank.md#distinguishing-the-two-collections).
Throughout this calculation both wings use these repaired words.
Write $E_-$ for $E$ with the rows of the second collection negated.
Its columns are orthonormal and perpendicular to those of $E$.
Since the row and column sums of every active packet block in $Z$
were prescribed, the same calculation as before gives a reducing
action of $Z$ from $E_-$ to $E_-$, with matrix
$D_-=-2W\otimes I_b-sV\otimes D$. Padding makes zero contribution.

In the normalized $\chi$ slot use the left and right isometries
$U/\sqrt u$ and $U^{\mathsf T}/\sqrt u$ tensored with $I_b$.
Each wing couples this slot only to $E_-$, with coefficient
$\gamma=\sqrt{\ell uh}$ in the compressed square. Indeed its
individual $\chi$ scores are the scores using $U$ or $U^{\mathsf T}$
with opposite signs in the two collections, and the packet means
have only the three chosen characters. If the $H_s$ eigenvalue on
$\chi$ is $\eta\sqrt s$, then the core action in these isometries is

$$
 S_\chi=-\eta\sqrt s\, U^{\mathsf T}\otimes D+
                         2 W^{\mathsf T}\otimes I_b .
$$

This follows from $U^{\mathsf T}WU^{\mathsf T}/u=-W^{\mathsf T}$
and the coordinate swap fixing $\chi$. The square acts on this pair
of spaces by the block with diagonal $S_\chi,D_-$ and off-diagonals
$\gamma I$. In the row Gram its native-to-border block, applied to
$E_-$ and expressed in the physical outer coordinates of the
$\chi$ slot, is therefore a nonzero scalar multiple of

$$
    (U\otimes I_b)(S_\chi+D_-^{\mathsf T})
              =(-\eta\sqrt s\,uI-sUV^{\mathsf T})\otimes D .
$$

The lift to any physical tag and any spatial position multiplies the
corresponding row by a nonzero scalar. Every row of $UV^{\mathsf T}$
has squared norm $uv$, entries of magnitude at most $v$, and zero
diagonal by disjointness. It has at least $u/v=ts$ nonzero
off-diagonal entries. The identity contributes one more outer label.
All entries of $D$ are signs. A physical border index contributes
to this projection on at most one batch of 32 outer labels, since
its row in $E_-$ is supported on a single batch. Reaching all these
outer labels requires at least $\lceil(ts+1)/32\rceil$ distinct
failed border partners for **each** native row. The transpose uses
$U^{\mathsf T}V$, whose rows obey the same count.

Counting only native-to-border pairs gives the uniform lower bound

$$
          (n-1)p(Y)\ \ge 2(1-M/n)\left\lceil (ts+1)/32\right\rceil .
$$

This bound holds for every filling with the stated packet means and
the stated row and column sums in the corner. It grows with $t$.
Allowing arbitrary corner sums leads to a separate necessary
condition from compression to the packet means. With these bases,
that condition rules out every sign corner, even after all its
packet sums are freed.
[Feasibility of a different corner](grouped_shear_packet_rank.md)
