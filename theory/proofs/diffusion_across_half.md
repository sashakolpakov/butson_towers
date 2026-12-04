# More than half the singular directions from complete sign lines

For every sufficiently large \(4\mid n\), a controlled diffusion in the
normalized sign cube reaches a matrix \(X\) with \(a=n/2-O(n^{21/40})\)
complete sign rows and \(q\ge c n/\log n\) complete sign columns, for
an absolute \(c>0\). Every named line is perpendicular to every other
line on its axis, including the fractional ones. The two sets of
constraints give **exactly \(a+q\) squared singular values equal to
\(n\)**. The others are zero. In particular,
\[
        \operatorname{rank} X=a+q\ge n/2+c' n/\log n
\]
for an absolute \(c'>0\). Both Grams increase along every sample path.
The fixed lines also account for more than half the physical entries.
Their union contains \(an+(n-a)q=n^2/2+\Omega(n^2/\log n)\) signs.
The process installs the rows first. The column positions are fixed
in advance, and their lower sign vectors are chosen as it runs. The
signs of the unfilled rectangle are still needed for
a Hadamard matrix at the prescribed order.

## A partial isometry for each choice of columns

Take real Hadamard matrices of orders \(a<b\) with \(a+b=n\). Write
\(A\) for the smaller matrix and \(B\) for any \(a\) distinct rows of
the larger one. Their signs can be chosen individually. The
[close split](partial_row_join.md) gives \(b-a=O(n^{21/40})\).
Only \(b-a=o(n/\log n)\) is needed to cross half in this argument.

Choose distinct column indices \(j_1,\ldots,j_q\) in the smaller
panel. Denote its column \(j\) by \(A_j\). At stage \(s\) choose a
sign vector \(f_s\) of length \(b\), perpendicular to the previously
chosen \(f_i\). After orienting these vectors, form the following
square at stage \(k\):
\[
 X_k=
 \begin{pmatrix}
   A & B\\
   \displaystyle\sum_{s\le k} f_s e_{j_s}^{\mathsf T}
   &\displaystyle -{1\over b}\sum_{s\le k} f_s A_{j_s}^{\mathsf T} B
 \end{pmatrix}.
\]
The top rows are mutually orthogonal with squared norm \(n\). For
each \(j\) let \(w_j=(e_j,-B^{\mathsf T}A_j/b)\), as a column
vector in \(\mathbb R^n\). Since \(BB^{\mathsf T}=bI_a\), the top
rows annihilate \(w_j\), and
\[
                 w_i^{\mathsf T}w_j=(n/b)\mathbf1_{i=j}.
\]
The lower block is the sum of the outer products \(f_s w_{j_s}^{\mathsf T}\).
They act on mutually orthogonal spaces on both sides and each has
singular value \(\sqrt n\). Thus \(X_k/\sqrt n\) is a partial
isometry of rank \(a+k\). Its \(k\) named columns are signs throughout
and have squared norm \(n\). The positive semidefinite matrix
\(nI-X_k^{\mathsf T}X_k\) has zero diagonal on those labels, hence
vanishes on them. This proves full orthogonality of those columns
without an entrywise condition on the lower right block.

## Keeping the lower right block inside the sign cube

The following choice works for every continuation of the perpendicular
sign vectors. First orient the rows of \(B\), starting from a fixed
untwisted array \(B_0\). If the orientations are independent fair
signs, then for each physical column \(v\) the vector
\((B_{iv})_{i\le a}\) consists of independent signs. Write
\(h_{sv}=A_{j_s}^{\mathsf T}B_{:,v}\). There are row orientations
for which
\[
                 \max_{v\le b}\sum_{s\le q}h_{sv}^2\le 32 a q.       \tag{1}
\]
Indeed, for a fixed unit \(u\in\mathbb R^q\), the Rademacher sum
\(\sum_s u_s h_{sv}\) has variance proxy
\(\|\sum_s u_s A_{j_s}\|^2=a\). The exponential moment bound for
signs gives a tail \(2e^{-4q}\) at \(\sqrt{8aq}\). A \(1/2\)-net
of the unit sphere of size at most \(5^q\) controls its whole norm
within a factor of two. The union bound over the net and the \(b\)
columns proves (1) as soon as \(q/\log b\) is sufficiently large.
Fix such an orientation of \(B\).

At each stage the unoriented \(f_s\) may depend on all earlier
choices. For its orientation choose the sign that gives the smaller
potential below. Let \(S_{uv,k}=b^{-1}\sum_{s\le k} f_s(u)h_{sv}\),
\(V_{v,k}=b^{-2}\sum_{s>k}h_{sv}^2\), and \(V=32aq/b^2\). Use
\[
   \Phi_k=\sum_{u,v}2\cosh(\lambda S_{uv,k})
                              \exp(\lambda^2 V_{v,k}/2).
\]
For any proposed \(f_k\), the average of \(\Phi_k\) over its two
orientations is at most \(\Phi_{k-1}\), since
\(\cosh x\le\exp(x^2/2)\). The orientation rule therefore keeps
\(\Phi_k\le 2b^2\exp(\lambda^2V/2)\). This holds simultaneously for
every cell and prefix. Choosing \(\lambda=\sqrt{2\log(2b^2)/V}\)
gives
\[
       |S_{uv,k}|\le\sqrt{2V\log(2b^2)}\le \tfrac12
       \quad\text{when}\quad
       q\le\frac{b^2}{256a\log(2b^2)}.                              \tag{2}
\]
Take the floor of the last bound. For the stated split it is
\(\asymp n/\log n\), is less than \(a\), and satisfies the net bound.
In particular one may always choose \(f_s\) from the unused columns
of a Hadamard matrix of order \(b\), in any order. For other choices
the estimate applies for as long as perpendicular sign vectors are
supplied. Given the two source matrices, the initial orientation in
(1) can be found by sampling row signs and checking the displayed bound.

The physical positions can also be chosen during the run. Allow every
unused position in the smaller panel, and take
\(q=\lfloor c_0 n/(\log n\log\log n)\rfloor\), with \(c_0>0\)
sufficiently small. Write \(h_{jv}=A_j^{\mathsf T}B_{:,v}\) for all
\(a\) positions. The same net proof, now over all \(\binom aq\) subsets,
gives a single orientation satisfying
\[
     \max_{v,\ |J|=q}\ \sum_{j\in J} h_{jv}^2
                         \le C a q\log(\mathrm e a/q).
\]
Indeed the nets have at most \((5\mathrm e a/q)^q\) points in total;
apply the scalar sign tail at \(\sqrt{Caq\log(\mathrm e a/q)}/2\)
and then sum over the \(b\) columns. In the potential at time \(k\)
let \(V_{v,k}\) be \(b^{-2}\) times the sum of the \(q-k\) largest
remaining \(h_{jv}^2\). For any choice of the next position \(j\),
\(h_{jv}^2/b^2+V_{v,k+1}\le V_{v,k}\).
The same averaging proof thus works for every joint choice of new
position and perpendicular sign vector, made before its orientation.
Here \(V_{v,0}=O(c_0/\log n)\), so (2)'s \(1/2\) bound still holds.
Take the first position for the normalized border. Thereafter the
Brownian draws may choose both the positions and the donor words,
with the same interpolation as below. This gives rank
\(n/2+\Omega(n/(\log n\log\log n))\) at every large admissible order.

## The continuous path

Take one native row and smaller-panel column \(j_1\) as the normalized
border. Fix \(f_1\) before the other stages and change whole row and
column signs to put ones on this border. These sign changes apply to
the whole path. At \(k=1\), the \(b\) unused rows coincide after
normalization. Thus \(X_1\) in the display above is the canonical
one-column center for the \(a\) native rows. One can reach it from
the one-row, one-column center by installing native rows in groups
of two or three. At a native prefix of length \(l\), the common
remaining row is \((nI-P_l^{\mathsf T}P_l)e_{j_1}/(n-l)\), where
\(P_l\) contains the prescribed rows. Off the first column its
entries have absolute value at most \(l/(n-l)\le a/b<1\). These
centers are scaled partial isometries with nested actions. Their
differences are scaled partial isometries of the group size and
are orthogonal to the old center on both axes.
[One-column centers and interpolation](prefix_gram_diffusion.md#the-center-for-a-given-prefix)

Now install the other columns in groups of two or three. Choose
the labels and orientations in a group before moving through that
group. The formula for \(X_k\) gives the orthogonal increments
explicitly. Write \(\Delta\) for their sum in one group and \(X_0'\)
for that group's starting square. Take a rotation \(O_\theta\)
on two dimensions of the left range of \(\Delta\), fixing its
orthogonal complement. For \(0\le r\le1\), use the continuous path
\[
       X_0'+r O_{\theta_r}\Delta,\qquad
       \theta_r=\frac{\rho(1-r)}{4\sqrt n}\tanh W_r,
\]
where \(W\) is standard Brownian motion and \(\rho>0\) is a lower
bound on the starting slack off the fixed lines. In the native
phase \(\rho=1-a/b\) works. In the column phase the unselected
smaller-panel entries are zero and (2) leaves slack \(1/2\) in the
other free cells. The straight segment has slack at least
\((1-r)\rho\). Rotating it changes each entry by at most
\(r|\theta_r|\sqrt n\). The old rows and columns stay fixed.
The two Gram increments along the path are exactly
\(r^2\Delta\Delta^{\mathsf T}\) and \(r^2\Delta^{\mathsf T}\Delta\).
Thus the spectral cap and normalized margins hold at every time.

The process may use a fresh Brownian motion in every group. Applying
the standard normal distribution function to its final value gives
a uniform draw for choosing the next group of unused donor columns.
Earlier choices stay fixed, including their orientations. Every such
sequence reaches the stated rank, with final squared Gram error
\(n^2(n-a-q)\). The argument gives no bound for the probability of a
fully signed endpoint. [Stopping criterion on full sign squares](gram_pair_threshold.md)

## An integer test for the next sign row

At this crossing a free physical row already has prescribed signs
\(\xi\in\{\pm1\}^q\) on \(J\) in the smaller panel. Put \(K=[a]\setminus J\)
and let \(D\) be the \(d=b-a\) omitted rows of the larger source.
To search for the other entries take \(w\) odd integral on \(K\),
\(v\in\mathbb Z^d\), and set \(l=A_J\xi+A_K w\), using columns in
the order of their coordinates. Require
\[
                  D^{\mathsf T}v-B^{\mathsf T}l
                        \equiv b\mathbf1\pmod{2b}.
\]
The quotient \(z=(D^{\mathsf T}v-B^{\mathsf T}l)/b\) is then odd
integral, \(Bz=-l\), and \(Dz=v\). Conversely every sign row
perpendicular to the top panel with that trace gives such a pair.
Orthogonality of the two source matrices gives the identity
\[
 \|v\|^2+n\|w\|^2-n(b-q)
   = b\bigl(\|z\|^2-b+\|w\|^2-(a-q)\bigr) \ \in\ 8b\,\mathbb Z_{\ge0}.
\]
An odd integer has square one or at least nine. Thus a sign row exists
with the specified trace precisely when this affine lattice contains
a pair with \(\|v\|^2+n\|w\|^2<n(b-q)+8b\). Recover its smaller
part from \(\xi,w\), and use \(z\) for its larger part. There are
\((a-q)+d=b-q\) integer variables, fewer than \(n/2\) at this
crossing. Further installed sign rows impose their ordinary linear
orthogonality equations on these variables. Reaching the required
norm at every later stage remains open.

When the fixed columns lie in the larger panel, as in the construction
below, keep the entire odd head \(x\in\mathbb Z^a\). Use \(B\) with the
sign it has in the native join. Write \(z=(D^{\mathsf T}v-B^{\mathsf T}Ax)/b\),
require \(z\) odd integral, and impose \(z_J=\xi\). The test becomes
\[
       \|v\|^2+n\|x\|^2-nb
          =b\bigl(\|z\|^2-b+\|x\|^2-a\bigr)<8b.
\]
The \(q\) trace equations are independent over the reals. In fact the
linear map \((x,v)\mapsto z\) is invertible, by orthogonality of
\([B;D]\) and invertibility of \(A\). For an already installed
ordinary row \((x_i,z_i)\) beyond the native list, put \(v_i=Dz_i\).
Its orthogonality equation is \(n x_i^{\mathsf T}x+v_i^{\mathsf T}v=0\).
These tests concern rows of the full prescribed length and enforce
signs on both panels.

## Installing further ordinary rows after crossing half

A different split at the same prescribed order leaves genuine sign rows
available after the diffusion crosses half the singular directions.
Fix any \(0<\eta<13/60\). At every sufficiently large \(4\mid n\) the
diffusion can keep \(q\asymp n/\log n\) complete sign columns and install
at least \(n^{13/60-\eta}\) additional complete sign rows **after**
reaching rank \(n/2+\Omega(n/\log n)\). Each has many possible suffixes.
All choices are compatible, even when made during the process. Here
the initial panel has \(a=n/2-\Theta(n^{1-\eta/4})\) rows. The first
construction gives the closer initial split and allows the columns
themselves to be chosen during the run.

### The words and the fixed columns

Let \(C=10^5\), let \(M\) be the least power of two at least \(C\log n\), and put \(D=n^{1-\eta/4}\). Write \(\alpha=13/60-\eta/2\). Take a power of two \(L\asymp n^\alpha\) and \(K=4\cdot9^s\asymp n^\alpha\). Turyn's construction gives a Hadamard matrix of order \(K\). There is also a dyadic \(Q=n^{o(1)}\) such that every positive multiple of \(Q\) up to \(n\) is a Hadamard order. It suffices to use the bound \(O(\log u/\log\log u)\) on the dyadic exponent needed for each odd part \(u\), then double. [Turyn](https://www.sciencedirect.com/science/article/pii/0097316584900839) · [Uniform dyadic bound](symmetric_hadamard_orders.md)

Choose \(h\in\{1,2\}\) different from \(n\) modulo three. There is a prime \(p\) such that
\[
 n/2-2D<h(p+1)\le n/2-D,\qquad p\equiv n/h-1\pmod{MLKQ/h}.
\]
Indeed the modulus \(m_0=MLKQ/h=n^{13/30-\eta+o(1)}\) has radical six and the residue is coprime to six. With lower endpoint \(x\asymp n\), length \(H=D/h\), and \(\epsilon=\eta/4\), we have \(H/\varphi(m_0)\ge n^{17/30+3\eta/4-o(1)}\ge x^{17/30+\epsilon}\) and \(3\le x^{13/30-\epsilon/2}/m_0\). Iwaniec's zero-free width in Thorner–Zaman (3.1), multiplied by \(\log x\), tends to infinity for this fixed radical up to heights polynomial in \(x\). Their discussion below Corollary 3.1 rules out an exceptional zero for these growing moduli. The smooth-modulus clause of Chen–Gupta–Li, Corollary 1.4, gives von Mangoldt weight asymptotic to \(H/\varphi(m_0)\). Prime powers of exponent at least two contribute \(O(\sqrt x\log^2 x)\). [Chen–Gupta–Li](https://arxiv.org/html/2507.08296v2#S1) · [Thorner–Zaman](https://arxiv.org/pdf/2108.10878#page=6)

Set \(a=h(p+1)\), \(b=n-a\), \(d=b-a\). Paley gives order \(a\), using doubling of type I when \(h=2\) and \(p\equiv3\bmod4\). Then \(2D\le d<4D\), \(b=MLKz\), \(Q\mid z\), and
\[
 H_b=W_M\otimes W_L\otimes H_K\otimes H_z,\qquad
 J=\{\text{first Walsh coordinate }0\},\qquad q=|J|=b/M,\qquad d=o(q).
\]
The tag is the first Walsh coordinate. The raw donor rows fall into \(q\) classes \(g\) of \(M\) rows each, distinguished within a class only by their tag row. All rows in a class have trace \(w_g\) on \(J\), where \(w_gw_{g'}^{\mathsf T}=q\delta_{gg'}\).

Choose \(t=\lfloor d/[4(b/L+b/K)]\rfloor\asymp n^{13/60-3\eta/4}\) pivots with distinct \(L\) labels, distinct \(K\) labels and tag row zero. Retain these among the \(a\) native donor rows. For nonpivots exclude the pivot labels and one auxiliary label in each of the \(L,K\) factors. This excludes at most \((t+1)(b/L+b/K)<d\) donor labels. There are enough native labels, and each pivot has all \(M-1\) other rows in its class omitted. Designate one of these as its mate. Each class contains at most one pivot.

Fix a smaller-source column \(c\) and orient all \(A_r(c)=1\). Select a marker \(j_0\) at a nonzero tag column. Orient the larger native rows \(B_r\) so \(B_r(j_0)=1\), with the exception \(B_i(j_0)=-1\) at pivots when \(n\equiv4\bmod8\). The native rows are \([A_r,-B_r]\). The additional word at pivot \(i\) is \([x_i,y_i]\), with \(x_i\) obtained by flipping \(c\) in \(A_i\). Its suffix flips exactly \(d/2+1\) entries of \(B_i\), all outside \(J\).

Here are the suffix details. On each whole \(L\)- or \(K\)-fiber the restricted product sum between a pivot and any different retained row vanishes by factor orthogonality. For \(8\mid n\), take \(S_i\) of size \(d/2\) made of such fibers and flip \(S_i\cup\{j_0\}\), with the marker outside the fibers. For \(n\equiv4\bmod8\), start with fibers of total size \(d/2+2\) containing the marker fiber, omit \(j_0\), and apply the following corrections. For each ordered pair \(i,l\), toggle equal-sized disjoint sets \(O_{il}\) outside and \(I_{il}\) inside the starting fiber set. Their sums against \(B_iB_l\) are respectively \((2,0)\) if \(i<l\) and \((0,-2)\) if \(i>l\). Both sums against any other \(B_iB_r\), \(r\ne i,l\), vanish. In a width-\(w\) fiber, \(w=L,K\), take the half where the factor rows of \(i,l\) have product \(+1\) or \(-1\). This selects overlap \(\pm w/2\) on partner \(l\) and zero on every other partner. Replacing \(l\) by the unused label gives a neutral half of identical size. Bézout for \(L/4,K/4\) gives a signed sum of at most \(K/4\) terms of size \(L/2\) and \(L/4\) terms of size \(K/2\) equal to two. On fresh full fibers for each ordered pair, use the active halves and their neutral copies on opposite sides as prescribed.

The corrections and marker use \(O((t^2+1)LK)=o(d)\) columns, since \(t^2LK=O(n^{13/15-5\eta/2})=o(d)\). Reserve the corresponding whole \((L,K)\)-slices and place them outside \(J\). Fix fewer than \(L/4\) additional \(K\)-fibers to obtain the remaining size modulo \(L\), possible since \(\gcd(L,K)=4\) and the fixed inside size is divisible by four. On the remaining nonzero-tag slices each pivot can independently take any \(u\asymp d/L\) of \(F\asymp n/L\) disjoint whole \(L\)-fibers. This gives at least \(\exp(c_1(d/L)\log(n/d))\) suffixes per pivot.

At its own native pivot the head and suffix scores agree at \(a-2\). Against another native row the suffix-mask overlap is \(+1\). In the \(4\bmod8\) case the marker gives \(-1\) at other pivots and the corresponding ordered correction adds two. The two scores thus both equal \(-2\). Between two new rows the common head flip preserves zero head product. On the suffix side the two ordered corrections for the pair contribute opposite sums; the symmetric difference of the independent variable fibers also has zero product sum. This proves mutual orthogonality for every combination. It applies to every bijection pairing the smaller rows with the larger native labels. [Row corrections and packing](sign_row_join_extension.md#polynomially-many-added-rows-in-both-congruence-classes) · [Independent fiber choices](diffusion_from_extendible_join.md#independent-choices-of-which-columns-to-flip)

At every pivot orient the omitted mate so its trace equals \(B_i|_J=y_i|_J\). Orient the other omitted rows arbitrarily and call their full array, including the mates, \(D_1\). Fix the following \(n\times q\) sign columns:
\[
 W=\begin{bmatrix}-B_J\\ T\\ (D_1)_J\end{bmatrix},\qquad
 T=\text{any }q\text{ columns of }H_a\text{ with independent random column signs}.
\]
Their Gram is \(nI_q\) since \(T^{\mathsf T}T=aI_q\) and the other entries use every larger donor row once. The permutation pairing smaller rows to the native donor labels is independent of \(T\).

### The canonical completion

Install any subset of extra rows at their mates' physical positions. Write \(P\) for the \(k\) installed rows (including the \(a\) natives), \(D_0\) for the remaining omitted donor rows, and \(E=[T;(D_0)_J]\) for the restriction of the uninstalled positions to \(J\), stacked vertically. Only for writing blocks do we group the installed positions together. The physical labels stay fixed. Put
\[
 G=E^{\mathsf T}E=nI_q-P_J^{\mathsf T}P_J=aI_q+(D_0)_J^{\mathsf T}(D_0)_J .
\]
Let \(Y\) contain \(P\) at the installed positions and zeros elsewhere. Let \(U\) contain \(E\) at the uninstalled positions and zeros elsewhere. With \(e_J\) the matrix of selected coordinate vectors, put
\[
 V=(I-P^{\mathsf T}P/n)e_J,\qquad X=Y+nUG^{-1}V^{\mathsf T}.
\]
Here \(V^{\mathsf T}V=G/n\) and \(U^{\mathsf T}U=G\). The two summands act between mutually orthogonal initial spaces and mutually orthogonal final spaces. Thus \(X\) is a \(\sqrt n\)-scaled partial isometry of rank \(k+q\) with the prescribed rows and columns. Every installed row is perpendicular to every other row, and likewise on the column axis.

Write \(s_g\) for the number of \(D_0\) rows in class \(g\). For a physical column \(l\notin J\), the vector in its free part is
\[
 EG^{-1}C_l,\qquad C_l=-P_J^{\mathsf T}P_l=\sum_g c_g(l)w_g^{\mathsf T},
 \qquad Gw_g^{\mathsf T}=(a+s_gq)w_g^{\mathsf T}.
\]
On a smaller-panel column, \(|c_g(l)|\le M-s_g\) since the native and installed rows in that class number \(M-s_g\). On a larger-panel column, orthogonality between full donor columns in \(J\) and \(l\) gives
\[
 |c_g(l)|\le s_g+2\mathbf1_{\{g\text{ has an installed mate}\}}.
\]
Each remaining omitted row contributes a sign. Each installed mate changes its donor entry to the actual suffix entry with the same trace on \(J\). There is at most one such replacement per class.

A free entry in a remaining donor row belongs to a class with \(s=s_g\ge1\). Its absolute value is \(q|c_g(l)|/(a+sq)\). On a larger-panel column this is at most \((s+2)q/(a+sq)\le(b+2q)/n<3/5\) for large \(n\), since \(a>2q\) makes the ratio increasing in \(s\). On a smaller-panel column it is at most \((M-1)q/(a+q)\), since \((M-s)q/(a+sq)\) decreases in \(s\). The worst case \(s=1\) still leaves slack
\[
   1-\frac{(M-1)q}{a+q}=\frac{2q-d}{a+q}\ge\frac qn .
\]
These estimates apply to uninstalled mates as well, uniformly in all words already chosen.

### One choice of middle rows for every endpoint

At the baseline with no extra rows installed, a larger-panel column has \(\sum_g c_g(l)^2\le M d\). For the special smaller column \(c\), the orientation signs sum to zero in each full tag class before omitting rows and reversing any pivots. Indeed, for fixed \(g\) the raw sign at \(j_0\) is a constant times the nontrivial tag character at \(j_0\), evaluated over all \(M\) tag rows. The native minus sign is common. Omissions and the possible pivot reversal cost at most \(s_g+2\mathbf1_{\{g\text{ is a pivot class}\}}\) in absolute value. A pivot class has \(s_g=M-1\) at baseline. Hence \(\sum_g c_g(c)^2\le9Md\).

For any other smaller-panel column \(l\), the \(a\) values \(A_r(l)\) are balanced signs by orthogonality to \(A(c)\). Match them to the retained labels by a uniform permutation of the smaller rows. In each class \(c_g(l)\) is then a signed sum of the permuted values with fixed coefficients \(\pm1\). The pair covariance of distinct draws is \(-1/(a-1)\), so \(\mathbb E\sum_g c_g(l)^2\le a^2/(a-1)\). A transposition changes two class sums by at most two each, or one class sum by at most four if the two coefficients differ. The change in their sum of squares is at most \(16(M+1)\). Exposing one permutation image at a time, two candidate images have completions paired by a transposition. The Doob increments have the same uniform bound. Azuma gives
\[
 \Pr\left(\sum_g c_g(l)^2>3a\right)\le\exp(-\Omega(a/M^2)).
\]
A union bound fixes a pairing working for all these columns.

Now choose the random column signs of \(T\). A middle entry in column \(l\) is a Rademacher sum with squared coefficient norm
\[
 \|G^{-1}C_l\|^2=q\sum_g\frac{c_g(l)^2}{(a+s_gq)^2}\le\frac{32}{M}
\]
at the baseline, using \(d\le q/4\), \(Mq=b\), and \(b/a\to1\). Hoeffding's inequality gives, simultaneously with positive probability, all baseline middle entries outside \(J\) less than \(1/2\) in absolute value and
\[
       |T_m w_g^{\mathsf T}|\le 4\sqrt{q\log n}
       \qquad\text{for every middle row }m\text{ and class }g .
\]
The respective union bounds on failure are \(2n^2\exp(-M/256)\) and \(2n^{-6}\). Fix one successful signing.

Installing one word affects only the class of its mate. There \(s_g\) decreases by one, and \(c_g(l)\) changes by one in absolute value since the word has trace \(\pm w_g\) and a sign at \(l\). At all stages \(|c_g(l)|\le M+2\). The change in \(c_g(l)/(a+s_gq)\) is at most \(1/a+(M+2)q/a^2\le3/a\) for large \(n\). Together, any subset and its chosen suffixes change a middle entry by at most
\[
       12t\sqrt{q\log n}/a=o(1).
\]
This deterministic bound handles the entire Cartesian product without a union bound over the choices. Every unprescribed middle entry is at most \(3/4\) in absolute value for large \(n\). Together with the donor-row estimate this leaves at least \(q/n\) slack at every unprescribed cell. The prescribed sign lines are the only complete sign lines at each endpoint.

### A continuous path through the centers

Dephase once at a native row and a column of \(J\). All choices agree there. The first row and column are now all ones. The cap and the saturation of these lines imply that all other row and column sums vanish. The canonical center for just the first two lines has every other entry \(-1/(n-1)\) and is a scaled partial isometry of rank two.

The canonical right space for any specified set of rows and columns is the span of the row words and the coordinate vectors of the named columns. The left space is the span of the coordinate vectors of the named rows and the column words. On these spaces the actions of the matrix and its transpose are fixed by the named lines, including the identities \(XP^{\mathsf T}=n e_{\rm rows}\) and \(X^{\mathsf T}W=n e_J\). The same description applies to the one-row, one-column center. Consecutive centers for nested sets therefore agree on the old spaces. Their difference \(\Delta\) is a scaled partial isometry between the orthogonal increments on the two axes. The chord \(X_0+r\Delta\), \(0\le r\le1\), stays in the cube and each Gram increases from its starting value by \(nr^2\) times the projection onto its new space. This reaches the baseline directly from the two-line center, followed by any chosen single-row additions.

For Brownian noise inside a stage, group additions in twos or threes and use the same construction on the first jump to the baseline. Rotate two dimensions of the new left space by \(\theta_r=\epsilon(1-r)\tanh B_r\), with \(B\) a fresh standard Brownian motion, and use \(X_0+rO_{\theta_r}\Delta\). The rotation fixes both old actions. Both Gram increments equal those on the chord. For any old free cell with starting slack at least \(\kappa\), the chord has slack at least \((1-r)\kappa\) and the perturbation in any entry is at most \(r\sqrt n\epsilon(1-r)\). Take \(0<\epsilon<\kappa/(2\sqrt n)\) with \(\kappa=q/n\) or the larger initial slack at the two-line center. The Brownian draw from the preceding group can select the next suffixes, as in the first construction. A final single row can use the chord. This proves reachability without imposing any order of installation on the \(q\) individual columns.

At the first stop the rank exceeds \(n/2\) by \(q-d/2\). After all
the additional rows, the ordinary sign-row count is \(a+t<n/2\).
One can see exactly where the present choice of pivots runs out.
On any single whole \(L\)-fiber each pivot is perpendicular to every
other retained donor row. The common-set trace bound therefore gives
\(t\le dL/(b-L)\) for **any** family of pivots with this property.
Our \(t\) is within a constant factor of that bound, since \(K\asymp L\).
Two words from the same pivot have the same head and differ in at
most \(d+2<n/2\) suffix positions, so they cannot be orthogonal.
Thus further choices of suffix signs within this prescription cannot
provide the \(d/2\) rows needed to reach half on the row axis.
Whether the remaining entries can be signed orthogonally at every
large admissible order remains open. [Trace bound](diffusion_from_extendible_join.md#how-far-the-suffix-masks-must-move-to-reach-half-the-order)
