# Starting the fixed-margin walk below cubic energy

Let $n=4m$, $m\ge 2$. For every sufficiently large $n$ of this form we can
construct a binary core with the prescribed row and column sums and

    E <= n² exp(O(log n / log log n)).

Here $E$ is the squared Frobenius norm of the row-intersection defect in
the [walk proof](signed_birkhoff_walk.md). The bound holds at the start,
without any random switches or any assumption about a Hadamard matrix at
the target order. A uniformly chosen legal switch from these starts
typically *raises* the energy by about $8(m-1)$.

## Delete rows and columns, then restore the margins

Take a normalized real Hadamard matrix of order $h=n+d$. Keep its first
row and column and any other $n-1$ rows and columns. Order the indices so
that the source has blocks $[A,B;C,S]$, with $A$ the retained square.
Use $F(Y)=\|Y^TY-nI\|_F^2=\|YY^T-nI\|_F^2$ for sign matrices of order $n$.
Orthogonality of the source gives

    AAᵀ − nI = dI − BBᵀ,
    F(A) = tr((BBᵀ)²) − nd² <= h tr(BBᵀ) − nd² = n²d.

Indeed the squared operator norm of each submatrix is at most $h$, and
the $nd$ entries of $B$ are signs. When $d=0$ we already have the target.

In the binary core of $A$, let $L_R,L_C$ be the sums of the absolute row
and column deviations from $r=n/2-1$. For any nonfirst retained row,
twice its binary margin deviation equals its signed sum in $A$.
That sum equals the negative of the deleted-column sum of the row.
If $u$ indicates the deleted columns, the full source sends $u$ to
a vector of squared norm $hd$, whose first entry is $d$.
Cauchy–Schwarz on the retained nonfirst rows, followed by transposition,
gives

    L_R, L_C <= ½ sqrt((n−1)(hd−d²)) = ½ sqrt((n−1)nd).

Set every row to margin $r$ using $L_R$ binary flips. Its column
deviation total is now at most $L_C+L_R$. As long as a column exceeds
$r$, another is below $r$. The first has a one in a row where the
second has a zero, since its sum is larger. Exchange those entries.
The row sum stays fixed and the column deviation total falls by two.
This constructs a regular core, keeping the all-one border. Its bordered
sign matrix $Y=A+Z$ differs from $A$ in at most

    k <= 2L_R+L_C <= (3/2)n sqrt(d)

entries. Thus $\|Z\|_F=2\sqrt{k}$. Expanding the row Gram gives

    sqrt(F(Y)) <= n sqrt(d) + 4 sqrt(hk) + 4k.

For $1\le d\le n$ the right side is at most $(7+4\sqrt3)n\sqrt d$.
The fixed margins give $F(Y)=16E$, so $E=O(n^2d)$.

## A nearby source for every sufficiently large target

Mark's Theorem 6.1 supplies $0<d\le\exp(O(\log n/\log\log n))$.
The ingredients explain where the large-order restriction enters. Write
$(q-1)/2$, for odd $q>1$, as a sum of
$s=O(\log q/\log\log q)$ lengths of the form $2^a10^b$. Krenn,
Suppakitpaisarn and Wagner give this bound because 2 and 10 are
multiplicatively independent and ordinary binary digits already span
every positive integer. Each length admits a binary Golay pair.
Craigen's complementary-sequence construction then supplies order
$4^{s+1}q$. Doubling gives every greater dyadic exponent for the same
$q$. Choose a single $t=O(\log n/\log\log n)$ that suffices for all
odd $q\le2n$, including the finite small cases. The next integer
$2^t q>n$ with $q$ odd is at distance at most $2^{t+1}$ and has
$q\le2n$. Applying the margin construction at this order proves the
stated uniform energy bound. [Mark, Theorems 4.2 and 6.1](https://aixiv.online/pdf/2611.00465)
· [Krenn, Suppakitpaisarn and Wagner, Theorem 1](https://arxiv.org/pdf/1808.06330)
· [Craigen's construction in Livinskyi, Theorem 3.10](https://mspace.lib.umanitoba.ca/server/api/core/bitstreams/46d98169-d70f-4d13-b3c7-a657d0ce68e2/content)

Independently, the explicit gap exponent $3/23$ from the Du–Jiang
input gives $E=O(n^{49/23})$ by the same proof.
[Alexeev, Jasper and Mixon, Lemma 5](https://arxiv.org/html/2511.14653v2)

## What the deletion costs

Assume $0<d\le n$. The smallest $d$ singular values of $A$ are those of
$S$, counted with multiplicity. This follows from
$AA^T=hI-BB^T$ and $B^TB=hI-S^TS$, allowing zero eigenvalues of
$B^TB$. On their $d$-dimensional right singular subspace with
orthogonal projector $Q$, we have $\|AQ\|_F=\|S\|_F=d$. Any sign
matrix $Y$ at Hamming distance $k$ from $A$ has
$\|YQ\|_F\le d+2\sqrt k$. Compress its Gram defect to this subspace
and apply Cauchy–Schwarz to the trace. This gives

    F(Y) >= [nd − (d+2 sqrt(k))²]_+² / d.

In particular, along any sequence with $d\to\infty$, $d=o(n)$,
and $k=o(nd)$, the remaining energy satisfies
$F(Y)\ge(1-o(1))n^2d$. This includes the margin repairs above.
Removing a fixed fraction of that leading defect requires at least a constant times $nd$
changed signs measured from the original crop. The gap estimate supplies
an upper bound on $d$ and makes no assertion that the gaps must grow.

There is also a rank requirement at *every* positive gap. For
$u=\operatorname{rank}(Y-A)$, the subspaces
$\ker(Y-A)$ and $\ker C$ intersect in dimension at least
$n-d-u$. On their intersection the quadratic form of $Y^TY-nI$
equals $dI$, since $A^TA=hI-C^TC$. Compression gives

    F(Y) >= max(0,n−d−u) d².

In particular, every exact Hadamard endpoint differs from this crop by
a matrix of rank at least $n-d$. Correcting only the $d$ deficient
singular directions leaves the other squared singular values at $h$.

## Repairs supported on whole rows and columns

Take a crop of side $n$ from a Hadamard matrix of order $N=n+s$,
where $s>0$. Let $Y$ be any sign square of side $n$ that agrees with
the crop outside a union of $r$ rows and $c$ columns. For
$r+c+s\le n$, put $F=\|Y^TY-nI\|_F^2$. Then
$$
 F\ge \frac{[ns-(s+r)(s+c)]_+^2}{s},\qquad
 F\ge \frac n2\left(\sqrt{ns+rc}-\sqrt{(s+r)(s+c)}\right)^2 .
$$
In particular, if $s+r+c=o(n)$, achieving $F=o(n^2)$ requires
$rc/(ns^2)\to\infty$. These inequalities allow arbitrary correlated
changes on the indicated lines. They also apply before restoring the
binary margins.

Transpose if needed so that $r\le c$. Write $A$ for the common
$(n-r)$-by-$(n-c)$ rectangle and $S$ for its complementary rectangle
in the parent. Its $s+r$ rows on the retained columns form a matrix
$B$ with $BB^T=NI-SS^T$. Also $A^TA=NI-B^TB$. It follows that the
singular values of $A$, in decreasing order, are $\sqrt N$ repeated
$n-r-c-s$ times followed by the $s+r$ singular values of $S$.
These formulas include zeros and repeated values.

The bottom $s+r$ right singular directions of $A$ thus have total
squared image norm $\|S\|_F^2=(s+r)(s+c)$. Keep inputs zero on the
$c$ added columns and annihilate the $r$ added rows of $Y$. This
leaves an $s$-dimensional subspace of those directions on which the
total squared image norm under $Y$ is at most $(s+r)(s+c)$.
Compress $nI-Y^TY$ to this space and apply Cauchy–Schwarz to its
trace to obtain the first bound.

For the second bound, extend a polar factor of $Y$ to an orthogonal
matrix and multiply it by $\sqrt n$ to obtain $T$. The scalar
inequality $|t-\sqrt n|\le |t^2-n|/\sqrt n$ for $t\ge0$ gives
$\|Y-T\|_F\le\sqrt{F/n}$. Write $A'$ for the corresponding
rectangle in $T$ and $D'$ for its $r$-by-$c$ complementary corner.
The same calculation now at scale $n$ gives the singular list of
$A'$ as $\sqrt n$ repeated $n-r-c$ times followed by the singular
values of $D'$. Write $D$ for the corresponding sign corner of $Y$.
The Euclidean distance between the ordered singular lists of two
matrices is at most their Frobenius distance. Apply this first to
$A,A'$ and discard the first $n-r-c-s$ coordinates, then apply it
to $D,D'$. For decreasing singular lists $\sigma$ this gives
$$
 \big\|\sigma(S)-(\sqrt n\,\mathbf1_s,\sigma(D))\big\|_2
 \le\|A-A'\|_F+\|D-D'\|_F\le\sqrt{2F/n}.
$$
The two rectangles on the right are disjoint. On the left the vectors
have norms $\sqrt{(s+r)(s+c)}$ and $\sqrt{ns+rc}$ because both
corners consist of signs. Taking the difference proves the second
bound. When $s+r+c=o(n)$, rationalizing the difference gives
$F\gg n^3s^2/(ns+rc)$. Since $s\ge1$, the stated necessary
condition follows.

## Passing from unrestricted sign energy to exact margins

For every $4\mid n$, let $X$ be an arbitrary sign square and let
$F=\|XX^T-nI\|_F^2$. There is a deterministic margin repair after
row and column sign changes that uses at most $k=3F/(4n)$ entry
flips. For its normalized sign square $Y$ the bound is
$$
 \sqrt{F(Y)}\le\sqrt F+4\sqrt{(n+\sqrt F)k}+4k .
$$
Thus $F=o(n^2)$ for unrestricted sign squares is equivalent to the
existence of binary cores of exact margins and energy $o(n^2)$ at the
same orders. More quantitatively, throughout any regime $F=O(n^2)$
the constructed core has energy $O(F)$.

Choose a row whose sum of squared off-diagonal inner products is at
most $F/n$, and independently choose such a column. The column energy
equals the row energy by singular values. Normalize the chosen border
to all ones by permutations and sign changes. The absolute deviations
of the other binary row sums from $n/2-1$ now total half the sum of
the absolute row inner products with the distinguished row. Every dot
product $d$ is even, so $|d|\le d^2/2$. The binary deviations therefore
total at most $F/(4n)$ on each axis. The integer flips and column
transfers above cost at most twice the row total plus the column
total. If $Z$ is the net sign change, then $\|Z\|_F\le2\sqrt k$
and $\|X\|_{\rm op}\le\sqrt{n+\sqrt F}$, giving the displayed
energy bound by expansion. For the resulting core $G$, $F(Y)=16E(G)$.
Conversely the normalized sign border of an exact-margin core gives
an unrestricted square by the same identity.

One may equivalently seek unrestricted squares with
$|\det X|/n^{n/2}\to1$. To see this, let $\lambda_i$ be the
eigenvalues of $XX^T/n$. Their sum is $n$. At a nonsingular square,
$$
 -2\log(|\det X|/n^{n/2})=\sum_i(\lambda_i-1-\log\lambda_i),
 \qquad F/n^2=\sum_i(\lambda_i-1)^2 .
$$
Each summand in the first sum is nonnegative and bounded away from
zero outside any fixed neighborhood of one. Either sum tending to
zero therefore forces all $\lambda_i$ uniformly close to one. There
$t-1-\log t$ is comparable to $(t-1)^2$, so either limit implies
the other. If $F=o(n^2)$, nonsingularity itself follows for large
$n$. This reduction requires a determinant ratio tending to one.

## Which switches can improve the start?

Use $v=n-1$, $\lambda=m-1$, $D=GG^T-mI-\lambda J$,
$P=G^TG-mI-\lambda J$ and $M=DG$ for a fixed-margin binary core
$G$. Orient a legal rectangle so that $G_{ax}=G_{by}=1$. Directly
including the two selected rows in equation (1) of the walk proof gives

    delta E / 4 = 2λ + M_ay − M_ax − M_by + M_bx − 2D_ab − 2P_xy.

In fact the two added row terms contribute $2D_{ab}$ to the bilinear
sum, and there are $2(m-P_{xy}-1)$ unit square terms outside those
rows.

Fix $0<\epsilon\le1$ and set $s=\epsilon\lambda/4$. A rectangle
whose increment differs from $8\lambda$ by at least $8\epsilon\lambda$
must touch a row pair with $|D_{ab}|\ge s$, a column pair with
$|P_{xy}|\ge s$, or a cell with $|M_{ij}|\ge s$. Otherwise the sum
of the absolute values of the six weighted terms is strictly less than
$8s=2\epsilon\lambda$. The total number of flagged unordered row and
column pairs is at most $E/s^2$. There are at most
$(m+\sqrt E)E/s^2$ flagged cells, since

    ||DG||_F² = tr(D²GGᵀ) = mE + tr(D³) <= (m+sqrt(E))E.

Each pair lies in $b=\binom v2$ rectangles, and each cell in
$(v-1)^2$. There are $b m^2+E/2$ legal rectangles by equation (4)
of the walk proof. A uniform draw **among legal rectangles** therefore
satisfies

    Pr(|delta E − 8λ| >= 8ελ)
      <= [bE + (v−1)²(m+sqrt(E))E] / [s²(b m²+E/2)].

At the constructed starts this is $O_\epsilon(n^{-1+o(1)})$.
In particular, with probability tending to one a legal switch increases
the energy by at least $4(m-1)$. Invalid proposals are holds in the
original walk. For instance, fix a Metropolis temperature $T>0$ and
$0<\eta<1$. Until the first change, each proposal has probability at
most $n^{-1+o(1)}+\exp(-4(m-1)/T)$ of changing the state. A union bound
shows that the probability of any change in the first $n^{1-\eta}$
proposals tends to zero.

For an exact descent search take $s=\lambda/4$. Enumerate rectangles
incident to the flagged pairs or cells and evaluate the signed formula
on the legal ones. This finds every nonpositive move. Choose a canonical
incident flag to count each rectangle once. With classical matrix
multiplication the resulting search uses $O(v^2)$ storage and
$O(n^{3+o(1)})$ arithmetic operations at these starts, including
precomputation. The same bound applies after any sequence of energy
decreases from such a start. A positive count of strict descents is
needed to take a step. The count can vanish at positive energy.

## A move that can change all rows and columns at once

Choose a permutation matrix $P_1$ on ones of $G$ and another, $P_0$, on
zeros. Hall's theorem gives both because each support is a regular
bipartite graph of positive degree. The new state $G+Z$, with
$Z=P_0-P_1$, still has exactly the prescribed margins. For *any*
choice of $P_1$, there is a choice of $P_0$ giving the maximum possible
rank $v-1$ for a change with zero margins. Label columns so $P_1=I$.
Direct an arc $i\to j$ when $G_{ij}=0$. This loopless directed graph
has indegree and outdegree $v-r=(v+1)/2$ at every vertex. By
Ghouila-Houri's theorem it has a directed Hamilton cycle. Its permutation
matrix $P_0$ fixes only the constant vectors, so $P_0-I$ has rank $v-1$.
[Directed Hamilton cycle theorem](https://arxiv.org/abs/1308.0269)

There is a different way to choose the two matchings that guarantees
descent at sufficiently high energy. Take $P_1$ maximizing the sum
of the entries of $M=DG$ on the chosen ones and $P_0$ minimizing their
sum on the chosen zeros. Decompose the one-support into $r$ perfect
matchings and the zero-support into $v-r$ perfect matchings, by repeated
application of Hall's theorem. Since $\langle M,G\rangle=E$ and
$\langle M,J\rangle=0$, comparison to the respective averages gives

    ⟨M,Z⟩ <= −vE / (r(v−r)).

For $K=GZ^T+ZG^T+ZZ^T$, the exact increment is

    delta E = 4⟨M,Z⟩ + 2⟨D,ZZᵀ⟩ + ||K||_F².

We have $\|Z\|_{\rm op}\le2$, $\|Z\|_F^2=2v$, and $Z\mathbf1=0$.
Thus $\|GZ^T\|_F\le2\|G-(r/v)J\|_F=2\sqrt{r(v-r)}$. Together these
bounds give

    delta E <= −4vE / (r(v−r)) + 4 sqrt(2vE)
               + (4 sqrt(r(v−r)) + 2 sqrt(2v))².

For $v\ge 15$ and $E\ge4v^3$ this is at most $-8E/v$.
Indeed $r(v-r)\le v^2/4$, the second term is at most $3E/v$,
and the last term is at most $16v^2\le4E/v$. As the initial energy
is $O(v^4)$, iteration takes $O(v\log v)$ assignment steps to reach
$E<4v^3$ from any state. The optimizing assignments can give several
disjoint cycles. The Hamilton-cycle assertion proves availability of a
maximal-rank move and gives no sign for its energy change.

At the prepared starts the preceding upper bound already allows positive
increments. There is a quantitative cost to using only these matching
moves. In the notation of the crop, each move changes the bordered
sign matrix by a matrix of operator norm at most four. After $t$ moves
from the repaired core we have

    ||YQ||_F <= d + 2 sqrt(k) + 4t sqrt(d).

On the other hand, $F(Y)=o(n^2d)$ implies
$\|YQ\|_F^2\ge nd-\sqrt{dF(Y)}=(1-o(1))nd$. If $d\to\infty$ and
$d=o(n)$, the first two terms of the upper bound are $o(\sqrt{nd})$
for the stated margin repair. Thus reaching that energy, in particular
zero, takes at least $(1-o(1))\sqrt n/4$ such moves. This result still
allows a polynomial-length sequence of favorable choices.

The [initializer](../code/cropped_core.py) accepts a literal normalized
source of order at most 512 and checks both source Grams. The
[switch search](../code/downhill_switches.py) works on the resulting
fixed-margin state. The mathematical estimates above hold without the
executable size limits. The missing existence step is a construction or
walk that reaches the linear finishing range, or another exact
completion criterion, at every sufficiently large target order.

For a small replay, run the following from the repository root. It uses
normalized Sylvester sources and takes the lexicographically first
switch among those giving the largest strict energy decrease.

```python
from theory.code.cropped_core import cropped_core
from theory.code.downhill_switches import nonpositive_switches

for h, n in [(16, 12), (32, 28), (64, 60)]:
    source = [[1 - 2 * ((i & j).bit_count() % 2) for j in range(h)]
              for i in range(h)]
    state, audit = cropped_core(source, n)
    while True:
        moves = nonpositive_switches(state)
        if moves["decreasing_count"] == 0:
            break
        state.apply_switch(*moves["minimum_switch"])
    state.audit()
    print(n, audit["core_energy"], state.energy, moves["neutral_count"])
```

| Target order | Starting energy | Energy at first strict-descent stop | Neutral switches there |
|---:|---:|---:|---:|
| 12 | 32 | 24 | 4 |
| 28 | 400 | 272 | 1 |
| 60 | 2,184 | 1,584 | 6 |

These counts exhaust the legal two-switches at the three stated stops.
They leave open paths that pass through other states of equal energy or
use larger moves.

## How much of a smaller Hadamard matrix can a large determinant retain?

Let \(n=h+d\), with \(1\le d<h\), and let an order-\(n\) sign matrix
\(X\) contain an \(h\)-by-\(h\) block \(A\). Write \(B\) for the
\(h\)-by-\(d\) block beside it, and put \(W=\det(XX^{\mathsf T}/n)\).
These estimates apply to every sign matrix and thus to both binary
theta sources. They concern bordering a smaller square. The crop
above starts from a larger square.

If \(A\) equals a Hadamard matrix \(H\), then
\[
                       W\le (h/n)^h\,2^d .
\]
Indeed Fischer's determinant inequality bounds \(W\) by the product
of the determinants of the two diagonal Gram blocks. Each block has
unit diagonal after division by \(n\), so the second factor is at most
one. The first is \((h/n)^h\det(I_d+B^{\mathsf T}B/h)\). The latter
matrix has trace \(2d\), giving the assertion by AM–GM. For
\(d=o(h)\), the bound is \(\exp[-(1-\log 2+o(1))d]\).

Suppose instead that \(A\) differs from \(H\) in \(m\) entries. The
edits can occur anywhere. Choose a rank-\(d\) orthogonal projection
\(P\) whose image contains the columns of \(B\). With
\(G=(AA^{\mathsf T}+BB^{\mathsf T})/n\), put \(t=\operatorname{tr}(PG)-d\).
Since \(\|PH\|_F=\sqrt{hd}\) and \(\|A-H\|_F=2\sqrt m\),
\[
 t\ \ge\ \frac{hd+(\sqrt{hd}-2\sqrt m)_+^2}{n}-d .
\]
The traces on the two perpendicular subspaces are \(d+t\) and
\(h-d-t\). Applying Fischer and AM–GM in bases of these subspaces gives
\[
              W\le(1+t/d)^d(1-t/(h-d))^{h-d}.
\]
For \(t\ge0\) the right side is decreasing. Thus \(m=o(hd)\) and
\(d=o(h)\) give the same exponential upper bound as an intact bulk,
because then \(t\ge(1-o(1))d\). More generally, if \(W\ge c>0\)
and \(d\to\infty\), then \(t_+=O_c(\sqrt d)\): for positive \(t\)
the upper bound is at most \(\exp[d\log(1+t/d)-t]\).
Combining this with the lower bound for \(t\) gives
\(m\ge(1/4-o(1))hd\) when \(d=o(h)\). For an exact completion,
\(G=I_h\) and \(\|PA\|_F^2=nd-hd=d^2\), giving the finite
bound \(m\ge(\sqrt{hd}-d)^2/4\).

Where the edits occur also matters. If \(k\) rows of \(A\) retain their
original signs, their normalized Gram inside the full matrix is
\((hI_k+B_kB_k^{\mathsf T})/n\), where \(B_k\) consists of the
corresponding rows of \(B\). Its determinant gives
\[
                  W\le (h/n)^k(1+k/h)^d .
\]
Here \(\operatorname{tr}(B_k^{\mathsf T}B_k)=kd\).
For \(d=o(\sqrt h)\), put \(x=k/h\le1\). Taking logarithms and using
\(\log(1+x)\le x-x^2/4\) bounds \(\log W\) by
\(-dx^2/4+O(d^2/h)\). A constant lower bound on \(W\) therefore
requires \(k=O_c(h/\sqrt d)\). The same estimate applies to unchanged
columns. At an actual Hadamard endpoint the \(k\) appended sign rows
must be mutually orthogonal in \(\mathbb R^d\), so \(k\le d\).
In particular, when the gap grows subpolynomially, a constant-factor
construction must change at least about \(hd/4\) bulk signs spread
across all but \(O_c(h/\sqrt d)\) of the original rows and columns.

### How many core entries must change to obtain few failed pairs?

Let \(H\) be a Hadamard matrix of order \(M\). In a sign square
\(X\) of order \(n=M+s\), \(s>0\), suppose an \(M\)-square block
differs from \(H\) in \(k\) entries. Permute rows and columns so this
block is first. The remaining entries of \(X\) are arbitrary.
Write \(e_r,e_c\) for the numbers of unordered nonorthogonal
pairs of distinct rows and columns of the full square. On each
axis \(j\in\{r,c\}\) one has
\[
     k\ \ge\ \frac{Ms}{128(1+2e_j/M)}-\frac{s^2}{16}.
     \tag{1}
\]
In particular, if \(s=o(M)\), obtaining \(O(n)\) failed pairs on
even one axis requires \(\Omega(Ms)\) changes to the core.

For the row bound, take any \(t\) of the first \(M\) rows that are
mutually orthogonal at their full width \(n\). Write \([B\ W]\)
for these rows, where \(B\) has \(M\) columns and \(W\) has \(s\).
Write \(H_t\) for the corresponding rows of \(H\), and let \(k_t\)
count the entries in which \(B\) differs from \(H_t\). Project
\(\mathbb R^t\) orthogonally onto the column space of \(W\), using a
projector \(P\) of rank \(b\le s\). From \(H_tH_t^{\mathsf T}=MI_t\)
and \(BB^{\mathsf T}+WW^{\mathsf T}=nI_t\) we obtain
\[
       \|PH_t\|_F^2=Mb,\qquad
       \|PB\|_F^2=nb-ts.
\]
Here \(PW=W\) and \(\|W\|_F^2=ts\). For \(t>s\) subtract the
squared norms. The sum of the two norms is at most \(2\sqrt{Ms}\),
and their difference is at most \(\|B-H_t\|_F=2\sqrt{k_t}\).
Consequently
\[
                  s(t-s)_+^2\le16M k_t, \qquad x_+=\max(x,0).
                  \tag{2}
\]
For \(t\le s\) the inequality holds directly.

At least \(M/2\) core rows have at most \(2k/M\) changes each.
Among these \(v\ge M/2\) rows join pairs that fail orthogonality in
the full square. An independent set has \(t\) mutually perpendicular
rows, so \(k_t\le 2kt/M\). If \(t>s\), (2) gives
\(t-2s\le (t-s)^2/t\le32k/s\). Hence every independent set has
size at most \(2s+32k/s\). In a uniformly random ordering of the
\(v\) vertices, those preceding all their neighbors form an
independent set of expected size
\(\sum_i 1/(1+\deg i)\ge v^2/(v+2e_r)\), by Cauchy's inequality.
We conclude that
\[
                 2s+32k/s\ge \frac{M^2}{4(M+2e_r)} .
\]
Rearranging proves (1), and transposition proves the column bound.

For a random construction at fixed \(M,s\), let \(p\) be its failure
probability for a uniform distinct pair on a uniformly chosen axis.
The reference \(H\) and the location of the core may themselves be
chosen separately for each output. Apply (1) to the axis with fewer
failures and use the convexity of \(x\mapsto 1/(1+x)\). Since
\(\mathbb E(e_r+e_c)=n(n-1)p\), this gives
\[
       \mathbb E k\ \ge\
       \frac{Ms}{128\bigl(1+n(n-1)p/M\bigr)}-\frac{s^2}{16}.
\]
For \(s=o(M)\) and \((n-1)p\) bounded this is again \(\Omega(Ms)\).
The same conclusion applies to the number of edits on a set of
outputs of probability at least one half, since \(e_r+e_c\) is at
most twice its expectation with at least that probability.

### Low-rank edits and independent rounding

Even a dense correction can leave too many directions unchanged.
Write \(A=H+E\), let \(r=\operatorname{rank}_{\mathbb R} E\), and
put \(U=\ker E^{\mathsf T}\cap\ker B^{\mathsf T}\) inside the first
\(h\) row coordinates. Its dimension \(k\) is at least \(h-r-d\).
The full row Gram compresses to \(hI\) on \(U\), since the images
of its vectors are exactly their images under \(H^{\mathsf T}\).
Set \(\ell=n-k\) and \(u=kd/n\). Fischer's inequality and AM–GM on
the complementary subspace give
\[
 W\le(1-d/n)^k(1+u/\ell)^\ell
   \le \exp\!\left(-\frac{u^2}{2(\ell+u)}\right).
\]
Indeed the normalized Gram has trace \(n\), and
\(x-\log(1+x)\ge x^2/[2(1+x)]\) for \(x\ge0\).
If \(d\to\infty\), \(d=o(h)\) and \(r=O(d)\), then \(u\sim d\)
and \(\ell\le r+2d\), giving \(W\le e^{-\Omega(d)}\). For
\(r=o(h)\), a lower bound \(W\ge c\), \(0<c<1\), requires
\[
       r\ge\frac{(1-o(1))d^2}{2\log(1/c)}-3d.
\]
Thus a correction of rank comparable to the gap cannot supply a
constant determinant ratio along growing gaps. To reach
\(W\ge e^{-C/n}\) for fixed \(C\), the same inequality requires
\(u=O_C(1)\), hence \(r\ge h-d-O_C(n/d)\). For an exact Hadamard
matrix, the compression to \(U\) forces \(k=0\) and \(r\ge h-d\).

An interpolation that rounds each sign independently has a separate
variance bound, even when the rounded matrix changes in many real
directions. Let \(X\) be any square matrix of independent signs
with mean \(M\), entry variances \(v_{ij}\le q\), total variance
\(s=\sum v_{ij}\), and \(a=1-s/n^2\). When \(q<a\),
\[
               \mathbb E W\le\frac{a^n}{1-q/a}.
\]
To see this, expand the two determinants in \(\det(X)^2\) using
\(X=M+(X-M)\). Centering and independence kill every term unless
the two selections of random entries agree as partial permutations.
The exact second moment is the sum over equally sized index subsets
\(I,J\) of
\(\operatorname{per}(v_{I,J})\det(M_{I^c,J^c})^2\).
At size \(k\) bound the permanent by \(k!q^k\). Cauchy–Binet sums
the squared minors to the \((n-k)\)-th elementary symmetric function
of the eigenvalues of \(MM^{\mathsf T}\). Their mean is \(na\), so
Maclaurin's inequality bounds this function by
\(\binom nk(na)^{n-k}\). After division by \(n^n\) the sum is at
most \(\sum_{k=0}^n q^k a^{n-k}\), as claimed.

In particular, suppose that the individual flip probabilities tend
uniformly to zero and that the expected number of flips in the bulk
is at least \(c_0hd\). Then \(s\ge(4-o(1))c_0hd\), since a flip with
probability \(p\) gives variance \(4p(1-p)\). If the other entries
are deterministic or have the same weak randomization, \(q=o(1)\)
and \(a=1-o(1)\). For \(d=o(h)\) this gives
\(\mathbb E W\le e^{-\Omega(d)}\). Markov's inequality gives the
same order of upper bound for the probability of reaching any fixed
positive determinant ratio when \(d\to\infty\). This leaves open
correlated changes of sufficiently large realized rank.

## A strictly interior fixed-margin start with trace deficit of order \(nd\)

Let an exact normalized Hadamard matrix have order \(N=n+d\), where
\(4\mid n\) and \(0<d=o(n)\). Retain its all-one border and take any
crop of side \(n\). Write \(A\) for the interior sign block of the crop,
\(v=n-1\), \(h=n-2\), and \(Q=I-J/v\). In sign coordinates use the
interior block
\[
 B=tQAQ-J/v,\qquad t=\frac{n-2}{n-2+4d}.
\]
The binary-coordinate core \(x=(J+B)/2\) has every margin \(n/2-1\).
Its signed bordering \(X\) has operator norm \(\sqrt n\) and all of
its contrast singular values strictly below \(\sqrt n\). The entries
of the core are strictly between zero and one. Its full trace deficit is
\[
 T=n^2-\|X\|_F^2=8nd+O((d+1)^2).
\]

In the parent core, all row and column sums equal \(-1\). Deleting \(d\)
entries changes each sum by at most \(d\). Subtracting the row and
column means and restoring the grand mean therefore gives
\(QAQ=A+J/v+E\), where \(\|E\|_{\max}\le3d/v\). Consequently
\[
 \|B\|_{\max}\le t+(1-t)/v+3td/v=1-td/v.
\]
In particular every binary coordinate has slack at least \(td/(2v)\).
On the span of the first coordinate and the unit constant vector on
the core, \(X\) acts by the symmetric matrix with rows
\((1,\sqrt v)\) and \((\sqrt v,-1)\). Its square is \(nI\).
The remaining block is \(tQAQ\) on the contrasts. There
\(t\sqrt N<\sqrt n\), since
\((1+4d/(n-2))^2>1+d/n\).

For the full singular-value count, embed the retained contrasts as a
subspace \(U\) of codimension \(d\) in the parent contrasts. The full
parent core on those contrasts equals \(\sqrt N\) times an orthogonal
map \(O\), and \(QAQ\) is its compression to \(U\).
The intersection \(U\cap O^{-1}U\) has dimension at least \(h-d\).
Thus \(h-d\) singular values of \(QAQ\) equal \(\sqrt N\). The sum of
the squares of its remaining \(d\) singular values is at most
\[
                 \|A\|_F^2-(h-d)N=(d+1)^2.
\]
For the trace calculation, orthogonal projection off the constant
vectors on the two axes removes at most
\((\|A\mathbf 1\|_2^2+\|A^T\mathbf 1\|_2^2)/v\le2(d+1)^2\)
from the squared Frobenius norm. Hence
\(\|QAQ\|_F^2=v^2+O((d+1)^2)\). Substitution into
\(T=hn-t^2\|QAQ\|_F^2\), using \(hn=v^2-1\), proves the estimate.
Keeping the actions on the \(d\) remaining right singular directions
fixed leaves trace deficit at least \(nd-(d+1)^2\) under the spectral
cap, even if every other direction reaches the cap.

**Choosing the crop.** If \(d/\log N\to\infty\), the same construction
can start with
\[
        t=\sqrt{n/N}\,(1-n^{-2}),\qquad
        T=nd+O((d+1)^2).
\]
Choose the deleted columns uniformly among the \(N-1\) non-border
columns. In each non-border row the deleted sum has mean
\(-d/(N-1)\). Its tail for a deviation exceeding \(z\) is at most
\(2\exp(-z^2/(2d))\). Indeed Maclaurin's inequality on the positive
exponentials of the signs in that parent row bounds the moment
generating function for a uniform \(d\)-subset by that for \(d\)
independent draws. The second derivative of the log moment generating
function for one sign is a variance, at most one. Centering and
optimizing the exponential bound gives the stated tail. With
\(z=\sqrt{8d\log(2N)}\), the expected number of failing rows is
less than one. The same argument chooses deleted rows controlling
every column. Both choices can be made deterministically in polynomial
time. Use the integer deviation threshold
\(\lceil\sqrt{8d\lceil\log_2(2N)\rceil}\rceil\). At each deletion
choose a label that minimizes the conditional expected number of
failures. This number is a sum of exact hypergeometric tails for the
remaining labels. Its average over the next choice equals its current
value, so the final count is zero. Now \(\|E\|_{\max}=o(d/n)\), while
\(1-t\sim d/(2n)\), so the signed core has slack at least \(d/(4n)\)
for large \(n\). All contrast singular values remain strictly below
the cap. Their \(h-d\) common bulk directions have total deficit
\((h-d)n[1-(1-n^{-2})^2]=O(1)\). The remaining \(d\) directions
contribute between \(nd-(d+1)^2\) and \(nd\), as claimed.

For every sufficiently large \(4\mid n\), apply the
[nearby exact-order theorem](complementary_matrix_orders.md) above
\(n+(\log n)^2\). It gives \(d=n^{o(1)}\) with \(d/\log N\to\infty\).
The resulting core has trace deficit \(n^{1+o(1)}\). This is still
above the [rounding cutoff](fractional_energy_gap.md) \(\sqrt n/5\).
For \(d=0\) the normalized matrix is already an exact witness.

### How much trace a bounded martingale can gain from this start

Use the selected crop above, with \(d=n^{o(1)}\),
\(d/\log N\to\infty\), and \(t=\sqrt{n/N}(1-n^{-2})\). The crop
can be chosen so that the greatest expected decrease in \(T\) under
any fixed-margin signed-cube martingale with spectral cap \(\sqrt n\)
is of order \(d^2\). An explicit one-dimensional diffusion gains at
least \(c d^2\) at its terminal time on every path. This leaves most
of the initial trace deficit \(nd+O((d+1)^2)\).

Let \(R\) contain the \(d\) deleted parent rows restricted to the \(v\)
retained core columns, let \(S\) be the deleted \(d\)-square, and set
\(C=RQ\). Its row span \(V\) is the right exceptional space. Indeed,
for a retained contrast, membership in \(\ker C\) means that its image
under the full parent has zero deleted coordinates. Moreover
\[
 CC^T=N I_d-J_d-SS^T-(R\mathbf1)(R\mathbf1)^T/v.
\]
The last two subtracted matrices have operator norms at most \(d^2\)
and \(d(d+1)^2/v\). The least eigenvalue of \(CC^T\) is therefore
\((1-o(1))n\). Each column of \(C\) has squared length at most \(4d\),
so the diagonal entries of \(P_V=C^T(CC^T)^{-1}C\) are \(O(d/n)\).
Transposing gives the same estimate for the left exceptional space
\(U_{\rm e}\). Below, write \(P_L,P_R\) for these two projections.

Take a unit right vector \(q\) along a row of \(C\). On the left,
take a unit vector \(p\) in the span of two centered deleted columns
such that \(p^T QAQq=0\). The two spanning probes have bounded entries
and their Gram has least eigenvalue at least \(n/2\), by the transposed
calculation. It follows that \(\|p\|_\infty,\|q\|_\infty\le C_0/\sqrt n\)
with an absolute \(C_0\). To the initial signed core \(B\) add
\(c d\, b_t p q^T\), where \(b_t\) is standard Brownian motion stopped
on first hitting either endpoint of \([-1,1]\). For a sufficiently
small absolute \(c>0\) the entrywise displacement is below the signed
slack \(d/(4n)\). Both margins and the common bulk action are fixed.
On the exceptional space the operator norm is at most \(d+1+cd<\sqrt n\).
The trace decrease along the path is exactly \(c^2d^2 b_t^2\), since
the perturbation is Frobenius-orthogonal to the initial signed core.

For the converse, let \(W\) be the signed core displacement at any
stopping time, extending bounded martingales by their limits if needed.
Write \(Z=P_L W P_R\), \(D=W-Z\) and
\(\zeta=(h-d)(n-t^2N)=O(1)\).
For any unit bulk right vector \(q\), optional expectation and the
spectral cap give
\(\mathbb E\|Wq\|_2^2\le n-\|Bq\|_2^2=n-t^2N\).
Apply this inequality on an orthonormal bulk basis and its left
counterpart. Orthogonal projections on the two axes then give
\[
                    \mathbb E\|D\|_F^2\le2\zeta.
\]
Also \(\|W\|_{\rm op}\le2\sqrt n\), so the diagonal projection bounds
give \(\|Z\|_{\max}=O(d/\sqrt n)=o(1)\). Every rounded bit that differs
from the original crop requires \(|D_{ij}|\ge1/2\) for large \(n\),
since \(\|B-A\|_{\max}=O(d/n)\). The expected count of flipped bits
is at most \(8\zeta\). The [crop edit bound](#what-the-deletion-costs)
requires at least \((\sqrt{nd}-d)^2/4\) flips for a Hadamard matrix.
Thus the probability of seeing any Hadamard rounding is \(O(\zeta/(nd))\).
For a continuous martingale apply the stopping-time bound at the first
entrance into the closed union of the rounding regions of the sign
witnesses, first on a bounded time interval and then on increasing
intervals. This estimate uses the small bulk headroom of the selected
start. A diffusion with drift need not satisfy the martingale identity.

The chosen-pair probability also stays above the target. For the
literal \(n\)-square crop, let \(D_0\) comprise its \(d\) deleted
columns on the retained rows. Its squared Frobenius norm is \(nd\),
so \(\|D_0D_0^T\|_F^2\ge n^2d\) by the rank bound. The diagonal
contributes \(nd^2\), and each off-diagonal squared entry is at most
\(d^2\). Those entries are the squared row products of the crop.
Hence the failure rate is at least \((n-d)/(d(n-1))\), also on the
column axis. One flipped cell changes the status of at most \(n-1\)
unordered pairs on either axis. The rounded output at any stopping
time therefore has mixed failure probability \(p\) at least
\((n-d)/(d(n-1))-16\zeta/n\), which exceeds \(1/(n-1)\) for large \(n\).
Here the sample is the whole rounded square. Independently choose the
row or column axis with equal probabilities and an unordered distinct
pair uniformly on that axis; \(p\) is the probability of a nonzero dot
product, averaged over the sample as well.

**Allowing spectral overshoot or drift.** The following bound still
tests \(p\) when the squared operator norm may reach \(n+e\), with
\(0\le e=o(n)\). Suppose the signed displacement has decomposition
\(W=M_\tau+A_\tau\), with \(\mathbb E M_\tau=0\) and integrable
drift \(A_\tau\) at the stopping time. Write \(B_b=B(I-P_R)\) on the
contrasts, extended by zero on constants. The common singular vectors
give \(B_b=(I-P_L)B\) on contrasts. Expanding squared norms on the
two bulk bases as before yields
\[
 \mathbb E\|D\|_F^2
 \le 2\zeta+2(h-d)e-4\langle B_b,\mathbb E A_\tau\rangle_F .
\]
The exceptional term still has maximum entry \(O(d/\sqrt n)\), by the
operator cap on both endpoints. Hence the expected number \(\mathbb E k\)
of crop bits changed by rounding is at most \(4\mathbb E\|D\|_F^2\).

Conversely, any randomized sign square obtained by changing \(k\)
crop bits satisfies
\[
 \mathbb E k\ \ge\
 \frac{n^2d}{128N[1+(n-1)p]}-\frac{nd^2}{16N}.
\]
To see this, take \(l\) mutually orthogonal output rows. Let \(P\)
project onto the column span of their deleted \(l\)-by-\(d\) sign
block, of rank \(j\le d\). The projected rows of the output and the
crop have squared Frobenius norms \(nj\) and \(Nj-ld\), respectively.
If \(l>d\), subtract these norms and use that their sum is at most
\(2\sqrt{Nd}\). If \(k_l\) entries changed on these rows, the triangle
inequality gives \(d(l-d)_+^2\le16N k_l\). At least \(n/2\) rows have
at most \(2k/n\) changes each. Among them any orthogonal subset has
size \(l\le 2d+32Nk/(nd)\), since \(l-2d\le(l-d)^2/l\) for \(l>d\).
On an axis with \(e_j\) failed unordered pairs, the
[independent-set bound above](#how-many-core-entries-must-change-to-obtain-few-failed-pairs)
supplies an orthogonal subset of the light lines of size at least
\(n^2/[4(n+2e_j)]\). Choose the axis with fewer failures and apply
Jensen's inequality, using \(\mathbb E(e_r+e_c)=n(n-1)p\).
This proves the displayed bound. In particular, bounded \((n-1)p\)
requires \(\mathbb E k=\Omega(nd)\). A martingale with \(e=o(d)\)
cannot meet that target from the tuned start. With drift, meeting it
requires \((h-d)e-2\langle B_b,\mathbb E A_\tau\rangle_F=\Omega(nd)\).

For the sharp upper bound on variation, select the deleted rows so
that every four distinct rows in the selection have product sum at
most \(N/d^2\) in absolute value over all \(N\) columns of the parent.
This is compatible with the margin bound. For any fixed three distinct
rows, the sum of the squares of their product's inner products with
all parent rows is \(N^2\). At most \(d^4\) fourth rows exceed the
threshold. A uniformly chosen \(d\)-subset therefore has expected
number of failing quadruples \(O(d^8/N)=o(1)\). Add this count to the
conditional-expectation construction above. Each conditional term is
the probability that the remaining choices complete a specified
quadruple, computable by binomial coefficients. The deleted columns
may be chosen to satisfy the transposed condition as well.

For any coefficients \(\alpha\) on the selected rows, expand the
fourth power of their linear combination over the parent columns.
Paired indices contribute at most \(3N\|\alpha\|_2^4\). Terms with
two distinct indices of odd multiplicity vanish by row orthogonality.
Four distinct indices contribute in absolute value at most
\(N\|\alpha\|_1^4/d^2\le N\|\alpha\|_2^4\).
Restricting to the retained core columns can only decrease the fourth
norm and centering increases it by at most a factor of two. Together
with \(CC^T\succeq(n/2)I\) this shows that each \(z\in V\) satisfies
\[
 \|z\|_4\le C_1 n^{-1/4}\|z\|_2,\qquad
 \|z\|_1\ge c_1\sqrt n\,\|z\|_2 .
\]
The second inequality follows from
\(\|z\|_2^3\le\|z\|_1\|z\|_4^2\).

With this choice on both axes, each retained line of the original
crop already fails with at least \(N/4-d-1\) other retained lines.
Indeed take the \(d\) coefficients \(\alpha\) to be its deleted signs.
The sum \(g_j\) of the corresponding products with partner \(j\) has
\(\sum_j g_j^2=Nd\) over the full parent, by orthogonality. The fourth
moment calculation gives \(\sum_j g_j^4\le4Nd^2\). Cauchy's inequality
then counts at least \(N/4\) nonzero \(g_j\). Discard the deleted
partners and the given line itself. For the signed-cube martingale at
the original cap, the flip bound thus gives \(p\ge1/4-o(1)\) at every
stopping time.

Apply this to a row \(z=Z_i\). A displacement of \(W_{ij}\) in the
direction of the crop sign \(A_{ij}\) is at most
\(1-A_{ij}B_{ij}=O(d/n)\), by the cube bound. Therefore
\[
 \|z\|_1
 =2\sum_j(A_{ij}z_j)_+-\langle A_i,z\rangle
 \le O(d)+2\sqrt v\,\|D_i\|_2+\|P_R A_i^T\|_2\|z\|_2.
\]
Here \(\|P_R A_i^T\|_2\le d+1+O((d+1)/\sqrt v)\), using the
exceptional operator norm of \(QAQ\) and the entry bound on \(A-QAQ\).
Since \(d=o(\sqrt n)\), absorb the last term into the lower bound on
\(\|z\|_1\). Squaring and summing gives
\(\|Z\|_F^2=O(d^2+\|D\|_F^2)\). Finally the expected trace decrease
equals \(\mathbb E\|W\|_F^2\) by the martingale property. It is at most
\(O(d^2+\zeta)=O(d^2)\) by Frobenius orthogonality of \(Z\) and \(D\).

## Rescaling the crop over the rationals

Let \(A\) be an \(n\)-square crop of a Hadamard matrix of order
\(N=n+d\), with \(4\mid n\) and \(d>0\). Write \(C\) for the \(d\)
omitted rows on the retained columns. Then
\(A^{\mathsf T}A=NI-C^{\mathsf T}C\). The scalar
\(\alpha=\sqrt{n/N}\) gives the right norm on \(\ker C\).
If \(\alpha\) is irrational, every rational square \(Y\) satisfying
\(Y^{\mathsf T}Y=nI\) obeys
\[
             \operatorname{rank}(Y-\alpha A)
                      \ge \tfrac12(n+\operatorname{rank} C).
\]
Indeed, conjugation gives equal ranks for \(Y-\alpha A\) and
\(Y+\alpha A\). Their real kernels meet trivially since \(Y\) is
invertible. Both lie in \(\ker C\) by taking norms.
When \(d^2<N\), the omitted corner \(D\) gives
\(CC^{\mathsf T}=NI-DD^{\mathsf T}\succ0\), so the bound is \(N/2\).
When \(d<2\sqrt n+1\), irrationality holds automatically. A rational
ratio of the square roots would give \(n=gu^2,\ N=gv^2\) for integers
\(g\ge1,\ v>u\), forcing \(d\ge g(2u+1)\ge2\sqrt n+1\).

**A rational correction of rank at most \(d\).** Let \(T\) be any
rational square with \(T^{\mathsf T}T=(n/N)I\). Such a \(T\) can act
on successive groups of four coordinates separately. Write \(nN\)
as four integer squares and divide the resulting quaternion by \(N\).
Left multiplication by this quaternion has the required Gram on each
group. On \(K=\ker(CT)\), the map \(AT\) is an isometry from the
rational form \(nI\) to \(I\). The full forms are rationally
isometric by the same four-square argument applied to \(n\).
Witt's extension theorem now supplies a rational square
\(Y^{\mathsf T}Y=nI\) agreeing with \(AT\) on \(K\). Thus
\(\operatorname{rank}(Y-AT)\le d\).

**When can that correction have an integral endpoint?** Suppose an
integral square \(Y\) satisfies \(\operatorname{rank}(Y-AT)\le r\).
Choose \(r+1\) columns of \(T\) whose supports are pairwise disjoint,
and let \(k\) be the size of their union. For \(kd<N\), one must have
\[
             \sqrt{N/\gcd(N,n)}\ \le\ k^{k/2}.                 \tag{*}
\]
There is no Gram condition on \(Y\) in this bound.

Set \(b=N/\gcd(N,n)\) and
\(L=\prod_{p\mid b}p^{\lceil v_p(b)/2\rceil}\).
Write each selected column in lowest terms as \(q_j/h_j\) with
\(h_j>0\). Its squared norm \(n/N\) gives \(b\mid h_j^2\), so
\(L\mid h_j\) for every \(j\). Let \(S\) be the union of the
supports. The \(k\) columns \(A_S\) are linearly independent because
\(A_S^{\mathsf T}A_S=NI-C_S^{\mathsf T}C_S\succeq(N-kd)I\).
Choose any \(k\) rows on which their determinant \(\delta\) is nonzero.
Restrict \(Y-AT\) to these rows and the selected \(r+1\) columns,
clear the denominators column by column, and left multiply by the
adjugate of the chosen minor of \(A\). The result has rank at most
\(r\) and has columns \(h_j z_j-\delta\,q_j|_S\) for integral \(z_j\).

Fix \(p\mid L\). Each \(q_j\) has a coordinate prime to \(p\).
Choose one such coordinate per column. On these \(r+1\) distinct
coordinates the restricted \(q_j\)'s form a diagonal matrix of
units modulo \(p\). If \(v_p(\delta)<v_p(L)\), dividing all entries
of the restricted matrix by \(p^{v_p(\delta)}\) therefore gives an
invertible matrix modulo \(p\), contradicting the rank bound.
Consequently \(L\mid\delta\). Hadamard's determinant inequality gives
\(\sqrt b\le L\le|\delta|\le k^{k/2}\), proving \((*)\).

For independent four-coordinate blocks and \(r=d\), take one column
from each of \(d+1\) blocks. Then \(k\le4(d+1)\). Along any sequence
with \(n\to\infty\) and \(d=o(\log n/\log\log n)\), such blocks exist,
\(kd<N\), and \(\gcd(N,n)\le d\). The left side of \((*)\) is at least
\(\sqrt{N/d}\), while its right side is \(n^{o(1)}\). Thus the
rank-\(d\) rational repair above cannot end at an integral matrix
for these locally acting twists, even when every block is chosen
independently. This obstruction concerns the specified comparison
with \(AT\). The existence of a sign square at the target order
remains open in general.
