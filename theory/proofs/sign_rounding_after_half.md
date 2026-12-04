# A diffusion with fully signed endpoints after the rank crosses half

Fix \(0<\epsilon<1/20\). At every sufficiently large multiple of four \(n\),
a controlled diffusion in the normalized square has the following properties.
Its first stage installs \(a=n/2-\Theta(n^{1-\epsilon/8})\) complete sign
rows and \(q\asymp n/\log n\) complete sign columns. At this point exactly
\(a+q\) singular values equal \(\sqrt n\), and \(a+q>n/2+c n/\log n\)
for an absolute \(c>0\). It can then install any subset of
\(\asymp n^{5\epsilon/24}\) additional sign rows and any subset of at
least \(c_1\sqrt n\) additional sign columns. The choices can be interleaved
and each new row admits many choices for its signs.

From **every** such stopping point there is a continuous martingale which
finishes with signs in every cell. It keeps every previously installed
word unchanged. On each axis it makes \(k\asymp n^{13/30-\epsilon}\)
designated lines perpendicular to **every other line**. These rows may
include all the additional rows chosen during the run. All the installed
rows remain mutually perpendicular, as do all the installed columns.
The terminal matrix has conditional mean equal to the square at the
stopping point. The other row and column pairs need not be orthogonal.

There is a second choice of widths. For each fixed \(0<\eta<13/60\) it
gives at least \(n^{13/60-\eta}\) additional available rows **and**
at least \(n^{13/60-\eta}\) globally orthogonal lines on each axis at
the signed endpoint. In particular one can use the first \(n^{1/5}\)
extra rows (rounding down) and guarantee that all of them are globally
orthogonal after the rest of the square is signed.

## An order-\(4k\) matrix supplying the sign patterns on both axes

For dyadic \(k\) take a skew conference matrix \(C\) of order \(k\), so
\(C^{\mathsf T}=-C\) and \(CC^{\mathsf T}=(k-1)I\). Starting with
the order-one zero matrix, replace \(C\) by
\[
 \begin{pmatrix}C&I+C\\ C-I&-C\end{pmatrix}.
\]
Its diagonal blocks in the square are \(-(2k-1)I\) and the other two
are zero. This gives the required matrices by induction. Put \(S=I+C\).
Index the order-four Walsh matrix \(D\) by two-bit vectors, let \(P\)
interchange its row labels \(0,e_1\) and fix the other two, and set \(E=PD\).
Then
\[
                     H_L=D\otimes I_k+E\otimes C,\qquad L=4k
\]
has sign entries and Gram \(LI\). Indeed \(DE^{\mathsf T}=ED^{\mathsf T}=4P\).
Every block is a signed copy of \(S\) or \(S^{\mathsf T}\).

Read the \(k\) physical rows in block row zero. In these rows the
column patterns include all columns of both \(S\) and \(S^{\mathsf T}\)
up to sign, since both signs of the Walsh character of \(e_1\) occur.
Conversely read the \(k\) columns in one fixed block column on which
this character is negative. The fixed and transposed row labels of \(P\)
give both kinds of blocks, so the transposed patterns include all
rows of \(S\) and \(S^{\mathsf T}\) up to sign.

On each axis the \(i\)-th pair, oriented as \(S,-S^{\mathsf T}\),
differs at position \(i\) alone. For \(i\ne j\), the absolute inner
product of members of the two pairs is at most two, since \(S\) is
Hadamard and \(C\) is skew. Thus for \(k>4\) the pairs are disjoint
even after identifying a word with its negative. Orient each type to
have first coordinate one. For \(i=2,\ldots,k\) the \(i\)-th difference
is still \(\pm2e_i\). Together with one base word these types generate
all integer vectors whose coordinates have the same parity. The
coefficients are \(y_1\) for the base \(v\) and
\((y_i-y_1v_i)/2\) on the two members of the \(i\)-th difference,
with opposite signs. This is a linear right inverse whose maximum
absolute row sum is at most two. Multiplying coordinate signs by fixed
signs and reorienting each word leaves the same conclusion.

## The choice of widths at every order

Use the [two-axis construction](two_axis_after_half.md) with the second
Walsh tag of order \(N=2\). Use \(H_L\) in place of the Walsh matrix
on the \(L\) coordinate. The other factors of the larger source are a
Walsh tag \(M\asymp 10^5\log n\), the order-\(K\) Turyn matrix
(\(K=4\cdot9^j\)), and a Hadamard matrix of order \(z\). Write
\[
      L\asymp n^\alpha,\quad K\asymp n^\beta,\quad
      D_0=n^{1-\gamma},\quad b=2MLKz,\quad a+b=n,\quad d=b-a.
\]
Here \(\alpha=13/30-\epsilon,\ \beta=\epsilon/3,\ \gamma=\epsilon/8\).
The smaller order is \(a=h(p+1)\), with \(h\in\{1,2\}\) chosen
different from \(n\bmod3\). Choose \(p\) in the progression
\(p\equiv n/h-1\bmod 2MLKQ/h\) and in the interval
\(n/2-2D_0<h(p+1)\le n/2-D_0\). The uniform dyadic factor \(Q=n^{o(1)}\)
ensures that \(z\) is a Hadamard order. The modulus has radical six,
its residue is coprime to six, and its size is
\(n^{13/30-2\epsilon/3+o(1)}\).
The interval length divided by the totient is at least
\(n^{17/30+13\epsilon/24-o(1)}\). The fixed-radical prime estimate
used in the original split applies, for instance with error parameter
\(\epsilon/8\). It gives \(2D_0\le d<4D_0\). [Proof of the prime
step and the two source orders](diffusion_across_half.md#the-words-and-the-fixed-columns)
· [Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1)

The initial columns occupy the slice \(J\) where both tags are zero,
so \(q=b/(2M)\). A second set of \(q\) physical columns has \(M\)-tag
zero and the other tag one. The two-axis construction supplies the
selectable subset of size at least \(c_1\sqrt n\) there. It gives
slack at least \(1/5\) in every free cell for every allowed choice.
The estimates use \(d\log n=o(q)\), \(n/d\gg\log n\), \(t=o(\sqrt n)\),
and \(mq=b\) for the tag classes of size \(m=2M\).
They use no Walsh identity on the \(L\) coordinate.

For the additional rows choose
\[
                  t=\left\lfloor {d\over4(b/L+b/K)}\right\rfloor
                      \asymp n^{\beta-\gamma}.
\]
Pair \(t\) distinct \(L\)-labels with distinct \(K\)-labels. Retain
one native donor row per pair. All other retained donors avoid these
labels and an auxiliary label on each of the two coordinates. The
chosen rows furnish the pivots used in the [sign-row
construction](sign_row_join_extension.md#polynomially-many-added-rows-in-both-congruence-classes).
That proof uses whole fibres and the halves on which two factor rows
have prescribed product. In any Hadamard factor with rows \(u,v,w\)
and \(u\ne v\), the sum of \(uw\) on the half where \(uv=\pm1\) is
\((L/2)(\mathbf1_{u=w}\pm\mathbf1_{v=w})\) at width \(L\).
This justifies the use of \(H_L\). The corrections of size two in the
\(4\bmod8\) case use at most \(K/4\) fibres of width \(L\) and \(L/4\)
of width \(K\) per signed Bézout combination. A bounded number of
fresh \((L,K)\)-slices per ordered pivot pair suffices even for
unequal widths. Their total size is \(O((t^2+1)LK)=o(d)\).

## Making the selected rows survive the final rounding

Use different inner row labels of block row zero of \(H_L\) for the
\(t\) pivots. For each remaining one of those \(k\) inner labels retain
one ordinary native donor at a common eligible \(K\)-label. These
\(k\) donors use zero row indices on both tags and the same row of
the last factor \(H_z\). Choose the auxiliary \(L\)-label outside block
row zero. Protect the \(k-t\) chosen ordinary coarse classes when
allocating the optional omissions. There are \(b/(2M)\gg k\) coarse
classes and the fraction omitted tends to zero. All previously
required occupancies are still possible.

Reserve one nonzero value \(m_*\) of the \(M\)-tag on the column
side. Put the marker and every possible suffix change away from both
tag values \(0,m_*\). This leaves \(1-2/M\) of the tag values available,
including \(\asymp n/L\) whole fibres of width \(L\) after the corrections.
Choose one physical \(K\)-column, normalized to have all entries one.
On the slice with tag \(m_*\) and this \(K\)-column, a newly installed
pivot word agrees with its signed larger donor. The native row at
that pivot has the opposite suffix. We can therefore designate either
the installed word or its native parent as one of the \(k\) rows.
At nonpivot labels designate the chosen native. Every generator type
above occurs on at least \(b/(MLK)\) free physical columns. The tag
and last factor can multiply an entire type by a sign, and changing
an anchor from parent to added row switches a coordinate. Neither
operation changes the right-inverse bound.

For the \(k\) designated columns use the \(k\) inner labels in the
chosen block column of \(H_L\) at fixed \(K,z\) indices inside \(J\).
Consider any required \(L\)-row type on the opposite axis. At least
\(t-1\) pivot \(K\)-labels belong to a different pivot \(L\)-label.
All donors at these pairs were necessarily omitted, and none can be
promoted to a mate. Each required type therefore occurs at least
\(b(t-1)/(LK)\gg d/L\) times among free bottom rows (the lower bound
uses \(L\ge K\)). The orientations of omitted rows contribute only a
common sign. All these supplies remain available after every allowed
adaptive choice.

In this range \(b/(MLK)\gg k\) and \(d/L\gg k\), since
\(2\alpha+\beta<1\) and \(2\alpha+\gamma<1\).
Dephase at the first designated row and column before applying
[the unbiased rounding lemma](weighted_line_rounding.md). Independent
coordinate sign changes used to describe the patterns can be undone
afterward. The free bits have slack at least \(1/10\), the right
inverses have norm at most two, and the lemma needs only \(O(k)\)
copies of each designated type. It gives fully signed endpoints with
the asserted exact scores and conditional mean. In particular all
the additional rows actually installed can be among the globally
orthogonal rows during the whole final diffusion. The original dephased
border can be retained throughout by choosing a common ordinary anchor
as first row, and a designated column in \(J\) as first column.

If the remaining columns of the second tag slice are installed together
before rounding, the designation can also use its new columns. Each label
in the original list has a copy with the other \(N\)-tag and identical
remaining coordinates. Keep the original first column for the border.
For each of the other \(k-1\) positions use either copy. Restrict the
permanently omitted row supply above to \(N\)-tag row zero. The two
copies agree there, so only a factor of two in its size is lost. This
allows \(k-1\) of the columns installed in the group step to be globally
orthogonal at the signed endpoint.

For the balanced version take \(\alpha=\beta=13/60-\eta/2\) and
\(\gamma=\eta/4\). These are the widths of the original tagged
construction. The same estimates give \(k=L/4\) and
\(t\asymp n^{13/60-3\eta/4}\). The inequalities for the copies on
both axes still hold. In both versions the rounding preserves all
installed words pointwise, so their within-list orthogonality is
automatic. The spectral cap was used in the first stage. The affine
constraints kept in the second stage control only the indicated
inner products. The conditional mean by itself gives no upper bound
on the failure probability of an independent uniform pair from the
whole signed square. [Pair criterion for existence](gram_pair_threshold.md)

For example, if \(X\) is the stopping point and \(Y\) the signed output,
then
\[
 \mathbb E[Y^{\mathsf T}Y\mid X]
   =X^{\mathsf T}X+\mathbb E[(Y-X)^{\mathsf T}(Y-X)\mid X].
\]
Even an estimate making this mean Gram close to \(nI\) would allow
positive and negative inner products to cancel between samples.
The existence criterion instead counts the probability of a nonzero
inner product, with the tested pair drawn independently of \(Y\).

## Keeping both rows at each selected pivot globally orthogonal

A small change to the allowed suffixes lets each newly installed row
join its native parent among the globally orthogonal rows. Fix an
ordinary nonpivot as the first anchor. On the reserved \(m_*\) slice,
choose \(s=\lceil C(k+t)\rceil\) whole \(L\)-fibres for each pivot at
the same normalized \(K\)-column as above. Choose all these sets
disjointly. Here \(C\) is a sufficiently large absolute constant for
the rounding lemma. There are \(b/(MLK)\gg(t+1)s\) such fibres in
both width ranges. Keep at least \(s\) untouched fibres as well. On
the slice require each pivot's suffix mask to flip its own assigned
fibres and no others. The marker and the pair corrections still use
other tag values. Deduct the \(sL\) forced flips from that pivot's
ordinary whole-fibre quota. This preserves its required size modulo
\(L\) and leaves \(\asymp d/L\) free fibre choices. Indeed \(sL=o(d)\)
and \(tsL=o(d)\) in both ranges. Against a different relevant native
row the restricted product sums to zero on every such fibre. Between
two added words the symmetric difference contains the disjoint forced
fibres, each also of zero product sum. All the old orthogonality
checks and the estimates on the zero-tag slice are preserved.

Designate the \(k\) native anchors and all \(t'\le t\) installed extra
rows. On the untouched fibres orient the extra coordinates to duplicate
their native parents. The old generating pair for coordinate \(i>1\)
then gives \(2e_i\) if its pivot is unused, or \(2(e_i+e_{i'})\)
if its extra coordinate \(i'\) is present, up to the orientation of the
difference. On the forced fibres of \(i\), one endpoint of that same
pair also occurs with just coordinate \(i'\) reversed. This gives
\(2e_{i'}\) with \(s\) copies of each needed type. Use the old base
from the first pair, which belongs to a nonpivot. The coefficients
for the original differences are still \((y_i-v_i y_1)/2\). The new difference needs only \((y_{i'}-y_i)/2\). Distinct pivots
use distinct pairs, so each output coefficient has absolute row sum
at most four in the resulting right inverse. The number of required
types is at most \(2(k+t')\). The column-side reserve is unchanged.
The unequal-dimensional version of the same rounding lemma now makes
these \(k+t'\) rows and the \(k\) designated columns globally
orthogonal, with the same conditional mean as before.
