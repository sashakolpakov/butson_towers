# A column-pair criterion from prescribed orthogonal rows

At every sufficiently large multiple of four we can prescribe mutually
orthogonal sign rows and fill out a nonsingular sign square whose other
rows are perpendicular to them. A bound on the fraction of defective
column pairs would then suffice for Hadamard existence.

## Counting failed columns

Suppose a \(q\times n\) sign frame \(P\) satisfies
\[
  PP^{\mathsf T}=nI_q,\qquad
  \|Pv\|_2^2\ge(q/2)\|v\|_2^2
       \quad\text{if }|\operatorname{supp}v|\le s .                \tag{1}
\]
Let \(Y\) be a square sign matrix starting with \(P\). If its remaining
rows are perpendicular to \(P\), the column defect \(D=Y^{\mathsf T}Y-nI\)
satisfies \(PD=(PY^{\mathsf T})Y-nP=[nI_q\ \ 0]Y-nP=0\).
Every nonzero column of \(D\) must have at least \(s+1\) nonzero entries.
Its own diagonal entry is zero. In the graph of nonorthogonal columns,
each active vertex therefore has at least \(s+1\) partners and a nonempty
graph has at least \(s+2\) active vertices. For the fraction \(p_c(Y)\)
of unordered distinct column pairs that fail, this proves
\[
      p_c(Y)=0 \quad\text{or}\quad
      p_c(Y)\ge\frac{(s+1)(s+2)}{n(n-1)}.                        \tag{2}
\]
At zero, the square has both Hadamard Gram identities. For any law on
these fillings,
\[
  \Pr(Y\text{ is Hadamard})\ge
          1-\frac{n(n-1)\mathbb E p_c(Y)}{(s+1)(s+2)} .
\]
If the frame is sampled afresh, subtract the probability that (1) fails.
No independence between the frame and filling is needed.

If \(t\) prescribed rows have nonzero inner products with later rows,
deleting them removes at most \(ts\|v\|_2^2\) from the left side of
(1) on the stated supports. For \(ts<q/2\), the remaining rows still
detect every nonzero \(s\)-sparse vector and each kills \(D\).
Bound (2) survives.

## Two source matrices

Take Hadamard matrices \(A,H\) of orders \(a<b\) with \(a+b=n\)
and \(a/b\to1\). Match \(q=\lfloor a/3\rfloor\) distinct rows from
each source uniformly and independently sign the right half of each
concatenation. The resulting rows are mutually orthogonal. With
probability tending to one (1) holds with
\(s=\lfloor c q/(\log n)^3\rfloor\). Hence
\(\mathbb E p_c=o((\log n)^{-6})\) on admissible fillings would suffice.
This applies at every sufficiently large \(4\mid n\).
[Source orders](partial_row_join.md) · [Sampling estimate](matched_frame_sampling.md)

Concatenating two unused source rows with either relative sign always
gives a perpendicular sign row. These words span \(n-2q\) dimensions of
the \((n-q)\)-dimensional perpendicular space. Their sums and differences
isolate the two unused source directions. If the prescribed rows are
\((A_i,\sigma_i H_{j_i})\), the missing directions can be taken to be
\((bA_i,-a\sigma_i H_{j_i})\). For each perpendicular sign row \((x,y)\)
record its scores \(u_i=A_ix=-\sigma_i H_{j_i}y\), treating \(x,y\) as
columns in these products. In a full completion these scores satisfy
\[
                  \sum_{\text{additional rows}}uu^{\mathsf T}
                             =ab I_q .                             \tag{3}
\]
Indeed, the \(q\) missing directions are mutually orthogonal, each of
squared length \(abn\), and their inner products with a new row are
\(nu_i\). Apply \(Y^{\mathsf T}Y=nI\) to the missing directions. By
taking the trace and using \(\|u\|^2\le\|Ax\|^2=a^2\), at least
\(\lceil qb/a\rceil\) new rows must have a nonzero score.

## Filling the entire perpendicular space

There is a decomposition \(n=\ell_1+\cdots+\ell_m\) into
\(m=\Theta(\log n)\) Hadamard orders between \(B\) and \(2B\),
where \(B\asymp n/\log n\). The vectors
\(v\in\{0,1,-1\}^m\) with \(\sum_i v_i\ell_i=0\) span the hyperplane
perpendicular to \(\ell=(\ell_i)\).
[Construction of the lengths](matched_panel_lengths.md)

Take \(q=\lfloor B/2\rfloor\). In each panel \(i\), independently choose
a uniform ordered list of \(q\) distinct rows from an order-\(\ell_i\)
Hadamard matrix and independently sign them. Write \(h_{ir}\) for its
signed row in position \(r\). The prescribed rows are the concatenations
\(P_r=(h_{1r},\ldots,h_{mr})\), \(1\le r\le q\). All have squared norm
\(n\), and distinct rows are perpendicular in every panel. With
probability tending to one (1) holds for
\(s=\lfloor c n/(\log n)^6\rfloor\). Consequently the hypothesis
\(\mathbb E p_c=o((\log n)^{-12})\) suffices in (2).
[Sampling estimate for several panels](matched_frame_sampling.md)

The individual source rows, embedded with zeros in all other panels,
give orthogonal coordinate directions. The unused labels span a space
\(U\) of dimension \(n-mq\). For each \(r\), the matched labels give
a further \(m\)-dimensional space. Inside it, the vectors perpendicular
to \(P_r\) have coefficients \(v_i\) with \(\sum_i\ell_i v_i=0\).
These \(q\) hyperplanes and \(U\) are the perpendicular space of \(P\).

To generate an unused direction, concatenate one unused row per panel.
Keep all other panels fixed and use opposite signs on the chosen
direction in two words. Both words are perpendicular to every \(P_r\)
and their difference isolates the desired direction. Next, for each
matched position \(r\), take \(m-1\) independent ternary relations.
For each one, place \(v_i h_{ir}\) in every panel with \(v_i\ne0\)
and an unused row in each panel with \(v_i=0\). The word is perpendicular
to \(P_r\) by the relation and to every other prescribed row by source
orthogonality. Modulo \(U\) these words give a basis of the hyperplane
for \(r\). All these sign words therefore span dimension \(n-q\).
Selecting a basis from them produces a nonsingular square with the
prescribed rows orthogonal to every other row.

The free labels can be coordinated to leave only \(O(m)\) possible
failed partners per row. Number the \(L_i=\ell_i-q\) unused rows of
panel \(i\) from zero. Assign a number \(u\in[0,1)\) to each word,
and in every panel requiring an unused row take label \(\lfloor uL_i\rfloor\).
For the two words isolating label \(j\) of panel \(i\), use
\(u=(j+1/2)/L_i\) in both. For the \(q(m-1)\) words representing
relations, take equally spaced midpoints in \([0,1)\).

If two words share an unused label in any panel, their numbers differ
by less than \(1/(B-q)\). An interval of twice this length contains
only \(O(1)\) midpoints from each generating panel, since \(L_i\le2B\),
and \(O(1+qm/B)=O(m)\) from the relation words. Thus each word can
share an unused label with only \(O(m)\) partners across all panels
combined. It can share a matched label only with the at most \(m\)
words for the same position \(r\), including \(P_r\). All other
pairs are orthogonal in every panel. Selecting a basis preserves this
degree bound. The resulting nonsingular square has row-pair failure
probability \(O(\log n/n)\).

There is an arithmetic reason the remaining column estimate requires
other sign rows. If every row of the square uses just one signed source
row in panel \(i\), let \(N_{ij}\) be the number of uses of its label \(j\).
The Gram of the columns of that panel is
\(H_i^{\mathsf T}\operatorname{diag}(N_{ij})H_i\), with \(H_i\) the
order-\(\ell_i\) source. Equality to \(nI\) forces
\(N_{ij}=n/\ell_i\) for every \(j\). Thus a panel width that does not
divide \(n\) prevents a Hadamard completion inside this supply, regardless
of the choices of basis and signs. Bound (2) applies to **all** sign
rows perpendicular to \(P\). For a new existence proof the outstanding
step is to choose these rows jointly so that their column-pair failure
falls below that bound.

At least \(\ell_i\) rows must depart from the panel's signed source
rows whenever \(\ell_i\) does not divide \(n\). Let \(L_j\) count the
rows using its \(j\)-th source direction, and let \(Z\) consist of all
other rows restricted to that panel. Orthogonality of these columns
would give
\[
   Z^{\mathsf T}Z=nI-H_i^{\mathsf T}\operatorname{diag}(L_j)H_i .
\]
Its eigenvalues are \(n-\ell_i L_j\). Positivity and the nonzero
residue of \(n\) modulo \(\ell_i\) make each eigenvalue strictly
positive. Thus \(Z\) has rank \(\ell_i\).

There is a further restriction even when \(w=\ell_i\) divides \(n\).
For a proper panel \(w<n\), a full Hadamard square needs at least
\(w\) rows outside its signed source basis whenever \(2w\nmid n\).
The preceding rank argument covers \(w\nmid n\). For the remaining
case write \(n/w=L\), an odd integer. Multiply the panel matrix by the
unit source direction \(h_j^{\mathsf T}/\sqrt w\). The resulting vector \(u\)
of length \(n\) has squared norm \(n\), since the panel column Gram
is \(nI_w\). Each of the \(L_j\) rows using that direction
contributes \(w\) to its squared norm. If \(L_j=L\), then \(u\)
vanishes on every other row and has entries \(\pm\sqrt w\) on those
\(L\) rows. Every exterior column of the square is a sign vector,
so its dot product with \(u\) is nonzero by odd parity. But \(u\)
is a linear combination of panel columns, each perpendicular to
every exterior column. Consequently \(L_j\le L-1\) for every label.
At most \(w(L-1)=n-w\) rows can use the supplied basis.

In particular, if \(n\equiv4\bmod8\) and the columns are partitioned
into at least two Hadamard panels, each of width divisible by four,
every full solution requires at least \(\sum_i\ell_i=n\) departures
from the panel bases, counted as (row, panel) incidences. One row
can contribute in several panels. This applies also to the widths
that [pass the prime rank bounds](matched_panel_lengths.md#choosing-widths-that-pass-the-rank-bounds-at-every-prime).

An exceptional set of \(O(\ell_i)\) rows suffices for the column equations
inside panel \(i\), even with the \(q\) prescribed top rows retained. Start panel
\(i\) with \(\lfloor n/\ell_i\rfloor-3\) copies of its Hadamard
matrix, ordering and signing the first copy to realize the prescription.
The remaining height \(h_i\) satisfies \(3\ell_i\le h_i<4\ell_i\)
and is divisible by four. The general [partial-row theorem](partial_row_join.md)
supplies at least \(\ell_i\) orthogonal sign rows of width \(h_i\)
for large \(n\). Transpose them to finish the panel. Its column Gram
is exactly \(nI\). All panels can do this in the same square, with
the exceptional rows confined to its last \(8B\) positions. This
independent filling leaves the constraints between panels open, including
orthogonality of later rows to \(P\).

With more copies of each width, one can instead satisfy the prescribed
row equations and the desired column Gram in expectation. There is a
rational law on perpendicular sign rows \(X\) with
\(\mathbb E XX^{\mathsf T}=(nI-P^{\mathsf T}P)/(n-q)\).
For \(n-q\) independent draws, each column-pair inner product follows
a translated binomial law. Its probability of zero is asymptotic to
\(\sqrt{2/(\pi n)}\), despite its mean being exactly zero.
[Tight frame and binomial calculation](matched_frame_covariance.md)

## Enforcing orthogonality between groups of panels

Use the [comparable panel widths](matched_panel_lengths.md) at a sufficiently
large multiple of four \(n\). Write \(W=\max_i w_i\). The widths satisfy
\(w_i\asymp W\asymp n/\log n\), \(4\mid w_i\), and \(\sum_i w_i=n\).
In each panel prescribe its first \(q\le\min_i w_i\) rows by choosing
distinct rows of its Hadamard matrix in any order and with any signs.
Choose a power of two \(t\) with \(tW\le n/16\) and assign each panel
one of \(t\) colors. Require that the total widths \(n_c\) of the
colors differ by at most \(W\). Assigning each panel to a color of
least current width gives such a coloring.

There is a nonsingular \(n\)-square with the prescribed first rows,
column Gram \(nI\) in each panel, and orthogonality between every two
columns of different colors. Outside a common set of at most \(11tW\)
rows every panel uses a signed row of its supplied basis. The prescribed
rows are pairwise orthogonal. Their perpendicularity to all the
remaining rows would require further equations.

### The two heights

Choose a Paley order \(R\in[4tW,5tW]\) with \(R\equiv n\bmod 4t\).
Seek a prime in the class \(n-1\bmod 4t\) in the interval
\((4tW-1,5tW-1]\). The residue is odd, \(4t\) is dyadic, and the
interval length divided by \(\phi(4t)\) is \(W/2\). Since
\(W\asymp n/\log n\) and \(t=O(\log n)\), this exceeds
\((4tW)^{17/30+\delta}\) for some fixed \(\delta>0\). The prime
progression estimate gives von Mangoldt weight \((1+o(1))W/2\).
All higher prime powers together contribute
\(O(\sqrt{tW}\log^2(tW))=o(W)\). A prime in the class is three modulo
four, as required. [Prime progression estimate and Paley construction](matched_panel_lengths.md)

Put \(h=(n-R)/t\). Then \(4\mid h\), \(h\ge11W\), and the integers
\(k_c=n_c-h\) sum to \(R\). Balance gives \(k_c\ge R/t-W\ge3W\).
Partition the columns of an order-\(R\) Hadamard matrix among the
colors, giving \(k_c\) different columns to color \(c\).

In panel \(i\), stack \(\lfloor h/w_i\rfloor-3\) complete copies of
its source and finish with a rectangular sign array of height
\(h_i=h-(\lfloor h/w_i\rfloor-3)w_i\). We have
\(3w_i\le h_i<4w_i\) and \(4\mid h_i\). The partial-row theorem
at width \(h_i\), followed by transposition, gives \(w_i\) orthogonal
columns. The resulting base panel \(A_i\) has column Gram \(hI\).
We may permute and sign its rows. [Partial-row theorem](partial_row_join.md)

### Choosing independent columns

Work within one color. Choose integers \(0\le l_i\le w_i\) for its
panels with \(\sum_i l_i=h\), keeping \(l_1\ge q\) in one designated
panel. This is possible since \(n_c>h\ge w_1\). Partition the \(h\)
row positions into sets \(I_i\) of sizes \(l_i\), with all first \(q\)
positions in \(I_1\).

In each panel put its prescribed signed rows in their first \(q\)
positions. Arrange that the rows on \(I_i\) are distinct source
directions. For panel 1 extend its first \(q\) choices to \(l_1\)
distinct directions. Other panels can take their rows for \(I_i\)
from a separate full copy. At least two copies are available.
Place the \(h_i\) rows from the rectangular array within the last
\(6W\) positions, outside \(I_i\). These positions avoid the first \(q\),
and at least \(6W-l_i\ge5W\) of them remain available. Fill all other
positions with the unused rows of the complete copies.

Choose \(l_i\) columns of panel \(i\) with a nonzero minor on \(I_i\).
Their union over the color has size \(h\). Some choice of independent
row signs in the panels, acting only outside the prescribed rows,
makes this square nonsingular. Indeed, expand its determinant as a
function of the sign variables \(\epsilon_{xi}\). The coefficient of
the monomial
\[
              \prod_i\ \prod_{x\in I_i,\ x>q}\epsilon_{xi}
\]
is, up to sign, the product of the chosen minors. The monomial fixes
the panel of every ordinary row. Every panel except panel 1 has then
used all its \(l_i\) columns, so the \(q\) prescribed rows must use
panel 1. The coefficient is nonzero. Multilinear sign monomials are
linearly independent as functions on the sign cube, giving the
desired choice.

### Assembling the square

Let \(S\) be the order-\(t\) Walsh matrix with all-plus first row.
In each panel \(i\) of color \(c\), use \(S_{jc}A_i\) in group \(j\)
of \(h\) rows. This keeps the prescribed rows at the top. There are
\(k_c=n_c-h\) columns of that color outside the base minor just chosen.
Give their tails all \(k_c\) distinct Hadamard directions of color \(c\),
one each. Give the other columns any directions of that color that keep
the \(w_i\) tail columns in each individual panel distinct. There is
room since \(k_c\ge W\). Each use of a tail column can receive an
independent sign.

Inside a panel the two parts of the square contribute \(thI\) and
\(RI\) to the column Gram. Distinct colors are orthogonal in the first
part by Walsh orthogonality and in the tail by their disjoint Hadamard
directions. Only the final \(6W\) positions of each group and the \(R\)
tail rows can depart from the signed panel bases. Their total is at
most \(11tW\).

For rank, apply \(S^{\mathsf T}/t\) across the \(t\) copies of each
base position and apply the transposed order-\(R\) Hadamard matrix
divided by \(R\) to the tail rows. These invertible changes split the
square into independent color blocks of orders \(h+k_c=n_c\). Expand
the determinant of a block along its \(k_c\) tail coordinates. The sign
monomial involving precisely the \(k_c\) columns given the distinct tail
directions has nonzero coefficient. Its tail minor is a permutation
matrix up to signs, and its complementary base minor is nonsingular.
Choosing tail signs separately in each color makes all the block
determinants nonzero at once.

### Pair counts

For a uniformly chosen pair of distinct columns, the different-color
orthogonalities give
\[
       p_c\le\frac{\sum_c n_c(n_c-1)}{n(n-1)}
              \le \frac{n/t+W-1}{n-1}.
\]
Outside the common exceptional set, two rows can fail only if they
share a source label in some panel. In panel \(i\) a label occurs in
at most \(t\lfloor h/w_i\rfloor\le n/w_i\) such rows. Thus each
ordinary row has at most \(\sum_i n/w_i\) possible ordinary partners.
Pairs touching an exceptional row have probability at most \(22tW/n\).
Consequently
\[
    p_r\le \frac{22tW}{n}+\frac{n}{n-1}\sum_i\frac{1}{w_i}
        =O\left(\frac{tW}{n}+\frac{n}{W^2}\right).
\]
Taking \(t\asymp\sqrt{n/W}\) dyadic gives a mixed pair failure
probability \(O(1/\sqrt{\log n})\) with the prescribed first rows and
full rank. The strict mixed-axis threshold remains open.

At \(n\equiv4\bmod8\), take corresponding base positions in two
distinct Walsh groups \(j,j'\). Their inner product is
\(\sum_i w_i S_{jc_i}S_{j'c_i}\equiv n\bmod8\), with \(c_i\) the
color of panel \(i\). Changing a term's sign subtracts \(2w_i\), a
multiple of eight. All \(h\binom{t}{2}\) such pairs fail, giving
\[
        p_r\ge\frac{h\,t(t-1)}{n(n-1)}
               =\left(1-\frac Rn\right)\frac{t-1}{n-1}.
\]

### Which orders permit cancellation between repeated rows?

Suppose \(th=n-R>0\) rows are divided into \(h\) sets of size
\(t=2^a\). Within each set index the rows by \(j\in\mathbb F_2^a\).
Each column on those rows may be any signed Walsh character
\(j\mapsto\pm(-1)^{j\cdot c}\). Its label and sign may change
from set to set. Suppose the counts \(n_c\) of these labels within
each set are divisible by \(g\), a fixed divisor of \(n\).
The panel construction has \(g=4\). For unrestricted label counts
take \(g=1\). Write \(r=v_2(n/g)\), the exponent of two dividing
\(n/g\). The mixed pair probability satisfies
\[
  (n-1)p_{\rm mix}\ \ge\
  \frac{1-R/n}{2}\left(\max\{1,t/2^r\}-1\right).
\]
Whenever \(t\nmid n/g\), every such square has a failed row pair.
The [general pair bound](gram_pair_threshold.md) then also gives
\((n-1)p_{\rm mix}\ge1\).

For a single set write \(f(c)=n_c/g\). The inner product of rows
\(j,j+u\) is \(g\widehat f(u)\), where
\(\widehat f(u)=\sum_c f(c)(-1)^{u\cdot c}\). Its support \(S\)
contains zero because \(\widehat f(0)=n/g>0\). If \(r<a\), then
\(|S|\ge 2^{a-r}\). To prove this, suppose the support is smaller.
Starting with the zero subspace, grow a subspace \(V\) meeting \(S\)
only at zero. At dimension \(k\le r\) there are \(2^{a-k}>|S|\)
cosets of \(V\), so some coset misses \(S\). Adjoining its
representative doubles \(V\) and preserves the intersection.
At dimension \(r+1\) we would have
\[
   n/g=\sum_{u\in V}\widehat f(u)
       =2^{r+1}\sum_{c\in V^\perp}f(c),
\]
contrary to the definition of \(r\). Each of the \(|S|-1\)
nonzero displacements gives \(t/2\) distinct failed row pairs in
this set. Summing over the disjoint sets and dividing by \(n(n-1)\)
gives the mixed bound.

If \(t=t(n)\to\infty\) and a positive fraction of the rows uses
these characters, \((n-1)p_{\rm mix}\) tends to infinity in density
among the multiples of four. Indeed, for \(g=4\) the proportion
with \(2^k\mid n/4\) is \(2^{-k}\) for each fixed \(k\). On all
other orders \(2^r\le2^{k-1}\), while \(t\) grows. Taking \(k\)
arbitrarily large proves the assertion. The same argument applies
among multiples of eight and with \(g=1\), since
\(v_2(n)=2+v_2(n/4)\). Allowing a different character for each
individual column therefore still leaves a density-one obstruction.

There is a lower bound on the number of entries a repair must change.
If \(t<n\) and \(2t\nmid n\), a Hadamard square must use at least
\(t\) columns outside the signed Walsh basis on **each** set of \(t\)
rows. Apply the proper-panel bound above to the transposed square,
taking the \(t\) columns indexed by that set. Since the sets are
disjoint, any repair of the original square needs to change at
least \(th=n-R\) individual entries.

The exceptional entries must also be spread across columns. Suppose
\(t\nmid n\), and let \(k\) count the distinct columns which leave
their signed Walsh basis on at least one of the \(h\) sets. If \(Y\)
consists of these \(b=th\) rows of the square, then
\[
                \operatorname{rank}(YY^{\mathsf T}-nI_b)\ge b-k .
\]
In particular, orthogonality of all \(b\) rows requires at least \(b\)
distinct exceptional columns. This holds for any fixed Hadamard
basis of order \(t\) on each set, with the bases allowed to differ.

Apply the orthonormal basis transform separately on each set of
rows. The columns that use the supplied bases everywhere become
\(\sqrt t\) times integer vectors. Write them as \(\sqrt t B\), and
write the other columns as \(Z\). The transformed Gram is
\(tBB^{\mathsf T}+ZZ^{\mathsf T}\). The integer matrix
\(BB^{\mathsf T}\) has a monic integer characteristic polynomial,
so \(n/t\), a nonintegral rational number, cannot be an eigenvalue.
Hence \(tBB^{\mathsf T}-nI_b\) is invertible. Adding a matrix of
rank at most \(k\) gives the bound. Applying it to every subset of
the sets gives Hall's matching condition with \(t\) copies of each
set. In an orthogonal system one can therefore assign \(t\) distinct
exceptional columns to each set without reusing a column.

More generally, for an integer \(M\ge1\) let \(k_M\) count columns
whose transformed coordinates on some set do not all belong to
\((\sqrt t/M)\mathbb Z\). The same proof, with the integer matrix
scaled by \(t/M^2\), gives
\[
    t\nmid nM^2\quad\Longrightarrow\quad
    \operatorname{rank}(YY^{\mathsf T}-nI_b)\ge b-k_M .
\]
This also bounds the number of Walsh coefficients that must be
nonzero. For \(e=\log_2 t-v_2(n)>0\), take
\(M=2^{\lfloor(e-1)/2\rfloor}\). On each set in a full orthogonal
system one can assign \(t\) globally distinct columns for which
the Walsh expansion on this set has at least \(2M\) nonzero
coefficients. Indeed the preceding matching argument requires a
normalized Walsh coefficient with denominator greater than \(M\)
on each assigned column. Multiply that sign word by a character
to move this coefficient to frequency zero. If its denominator is
\(2^s\), its unnormalized coefficient has valuation
\(\log_2 t-s\). The subspace argument above, applied to this
integer sign word, gives at least \(2^s\ge2M\) frequencies in its
support.

### Removing every forced pair within the repeated groups

At every sufficiently large multiple of four the construction can
make each set of \(t\) rows mutually orthogonal while keeping full
rank and the prescribed first rows. Suppose \(t\to\infty\) through
powers of two with \(tW\le n/16\). Fewer than \(4t\) columns need
use patterns outside the Walsh basis on any of the sets. Moreover,
the same columns suffice in every set. The column failure satisfies
\[
                     p_c\le \frac1t+\frac{8t}{n}.
\]
All column pairs within each of the original panels remain orthogonal.

Keep the \(th\) columns chosen for the base minors, with their
original Walsh labels. Write
\[
      L=\lfloor n/t\rfloor-3,\qquad \rho=n-tL\in[3t,4t).
\]
Among the \(R\) complementary columns, give \(L-h\) columns to each
Walsh label and reserve the last \(\rho\). There are now \(L\)
columns with each label. As \(t\ge4\), the width \(\rho\) is
divisible by four. The [partial-row theorem](partial_row_join.md)
gives \(t\) orthogonal rows of length \(\rho\) for all large \(t\).
Let \(F\) be their matrix, changing column signs to make its first
row all ones. On the reserved columns use the columns of \(F\) in
place of Walsh characters as multipliers of the base entries.
Call the resulting full array of multipliers \(U\), of size \(t\)
by \(n\), and write \(A\) for the concatenation of the base panels.
The upper square entries are \(A_{xk}U_{jk}\). At each base position
\(x\) the row Gram is
\[
             UU^{\mathsf T}=LSS^{\mathsf T}+FF^{\mathsf T}=nI_t,
\]
where \(S\) is the order-\(t\) Walsh matrix. The all-plus first row
of \(U\) keeps the prescribed rows.

Assign distinct tail directions to **all** \(R\) complementary columns.
Every base-minor column reuses a tail direction assigned to a
complementary column of its own Walsh label, avoiding repetitions in
its original panel. There is room since \(L-h=\lfloor R/t\rfloor-3
\ge4W-3\ge W\). Inside each panel the upper inner product of two
distinct columns factors as their base inner product, which is zero,
times their multiplier inner product. Their tail directions are also
distinct. Across different ordinary Walsh labels both terms vanish.
Thus a failed column pair must have the same ordinary label or meet
one of the \(\rho\) reserved columns. The first possibility has
probability at most \((L-1)/(n-1)\le1/t\) and the second at most
\(2\rho/n\). For rank, expand the full determinant in independent
tail column signs. The coefficient for the \(R\) complementary
columns is nonzero. Their tail minor is an order-\(R\) Hadamard
matrix up to signs and reordering, and the other \(th\) columns
retain their invertible Walsh base minor.

For two different base positions \(x,y\), the \(t\)-by-\(t\) block
of row inner products is exactly
\[
   U\operatorname{diag}\big(A_{xk}A_{yk}:1\le k\le n\big)U^{\mathsf T}.
\]
The proof makes every diagonal block \(nI_t\). When \(t\nmid n\)
the other blocks contain at least \((th-\rho)/2\) failed unordered
row pairs by the rank bound, since a symmetric matrix with \(e\)
pairs of nonzero off-diagonal entries and zero diagonal has rank
at most \(2e\). Sharing these exceptional columns across every set
therefore prevents full orthogonality.

### Distributing the changes over different columns

One can keep the same \(h\) mutually orthogonal sets of \(t\) rows and
full rank while using a different set of \(t\) non-Walsh columns at
each base position. At least \(th\) distinct columns then leave the
signed Walsh basis somewhere, and fewer than \(th+4t\) columns do so.
The prescribed first \(q\) rows are retained. For the same admissible
orders and choices of \(t=2^a\to\infty\) as above, choose
\(2\le d\le a\) and put \(D=2^d\). Column-pair failure obeys
\[
                         p_c\le D/t+8t/n .
\]

Keep the \(h\) selected base-minor columns per original Walsh label.
Their base minor is invertible, so among these columns choose \(q\)
whose minor on the first \(q\) base positions is invertible. Call
these the pivot columns for that label. Set
\[
       L=\lfloor n/t\rfloor-4,\qquad
       \rho_0=n-t(L+1)\in[3t,4t).
\]
Form a pool of \(L+1\) columns for each Walsh label \(c\), including
its \(h\) selected columns and \(L+1-h=\lfloor R/t\rfloor-3\)
complementary columns. Keep the remaining \(\rho_0\) complementary
columns separate. On this last set use the columns of a \(t\times\rho_0\)
sign frame \(F\) with orthogonal rows and first row all plus, as in the
preceding construction.

On \(\mathbb F_2^a\) write \(\chi_c(j)=(-1)^{c\cdot j}\) and take
\[
             f(j)=1-2\,\mathbf1_{\{j_1=\cdots=j_d=1\}}.
\]
At each base
position \(x\), each pool has one distinguished column with multiplier
word \(f\chi_c\) and \(L\) columns with multiplier \(\chi_c\).
Multiply each word by its usual base entry \(A_{xk}\) in column \(k\).
For \(x\le q\), distinguish \(q\) different complementary columns
of the pool in succession. There is room since
\(\lfloor R/t\rfloor-3\ge4W-3\ge q\). For \(x>q\), use a bijection
from the other \(h-q\) base positions to the \(h-q\) selected nonpivot
columns. In the column distinguished at \((x,c)\) with \(x>q\), also
multiply the word on those \(t\) rows by a sign \(z_{xc}\).
On the first \(q\) positions take all these extra signs positive.
Since \(f(0)=1\) and \(F\) has all-plus first row, the first slab
retains the prescribed \(q\) rows.

At every \(x\), column signs cancel in the Gram of the \(t\) rows.
Writing \(D_f=\operatorname{diag}(f)\), the Gram is
\[
     LSS^{\mathsf T}+(D_fS)(D_fS)^{\mathsf T}+FF^{\mathsf T}=nI_t .
\]
The \(D\) nonzero Walsh coefficients of \(f\) are supported on
\(V=\operatorname{span}(e_1,\ldots,e_d)\). Indeed, the normalized
coefficient \(t^{-1}\sum_j f(j)\chi_u(j)\) is \(1-2/D\) at zero
and \(-(2/D)(-1)^{u_1+\cdots+u_d}\) on \(V\setminus\{0\}\).
Outside \(V\) the sum over a free bit vanishes. Thus \(f\chi_c\) lies
outside the signed Walsh basis. The distinguished
columns at different positions and labels are all distinct, giving
\(th\) such columns. Only the \(\rho_0\) fixed columns can add to
this count.

For rank, expand the determinant of the upper \(th\times th\) matrix
of selected columns as a multilinear polynomial in \(z_{xc}\).
Each variable occurs in just one column, on the rows at its assigned
base position. The coefficient of the product of all the variables
uses every selected nonpivot column on its assigned position \(x>q\).
At each such position its \(t\) columns fill the \(t\) rows and give
\(D_fS\) up to column signs. The remaining selected columns are the
\(tq\) pivots and the remaining rows have \(x\le q\). On those rows
the pivots have their ordinary characters; applying
\(S^{\mathsf T}/t\) across the slabs gives their \(q\times q\)
invertible minor separately for each label. Thus the indicated
coefficient is nonzero, and some choice of signs gives full upper
rank.

Give all \(R\) complementary columns distinct order-\(R\) Hadamard
directions in the tail. Each selected column can reuse a complementary
direction of its own pool. Independent signs on the tail columns
then give full square rank by the complementary-minor determinant
argument above. For labels in different cosets of \(V\), every
upper inner product vanishes separately at each base position:
the multiplier words have Walsh supports in disjoint cosets.
The tail directions for those pools are also orthogonal. Thus a
failed pair either lies in one coset, containing \(D(L+1)\) ordinary
columns, or meets the fixed set of \(\rho_0\) columns. Its probability
is at most
\[
           \frac{D(L+1)-1}{n-1}+\frac{2\rho_0}{n}
                         \le\frac Dt+\frac{8t}{n}.
\]

Set \(M=D/2\). The Walsh coefficients just computed put each
transformed ordinary column in \((\sqrt t/M)\mathbb Z^{th}\).
Since \(\rho_0<th\), the rank bound above requires \(t\mid M^2n\)
for full orthogonality.

With \(d=2\) one obtains \(p_c\le4/t+8t/n\), and full orthogonality
requires \(t\mid4n\) in this choice. Taking \(d=1+\lceil a/2\rceil\)
for large \(t\) gives \(t\mid M^2\) at every order. This meets the
necessary divisibility condition and still gives
\(p_c=O(t^{-1/2}+t/n)\), since \(D\le2\sqrt{2t}\).

There is still a restriction independent of \(d\). On the half of
each set indexed by \(j_1=0\), the multiplier \(f\) is identically
one. Every ordinary column is a signed Walsh character on that half.
Applying the rank bound to these \(th/2\) rows in sets of size \(t/2\)
shows that whenever \(t/2\nmid n\), the rank of their row Gram defect
is at least \(th/2-\rho_0\). Distributing the repairs removes the
original forced pairs while leaving an obstruction between sets.

### How many different changes to the Walsh signs are needed?

Suppose \(b=ht\) rows are partitioned into sets of size \(t=2^a\).
On each set choose at most \(s\) arbitrary sign functions of
\(j\in\mathbb F_2^a\). Except for \(K\) columns in the whole square,
every column on each set is a signed character multiplied by one of
these functions. The functions can differ between sets, and columns
need not make the same choice on different sets.

Fix \(k\le a\) with \(2^k\nmid n\), and \(0<\delta<1\). If
\[
                  t(\delta\,2^{-s})^{2^k}>2^k-1 ,
\]
then the rank of the Gram defect on these \(b\) rows is at least
\((1-\delta)b-K\). Thus a Hadamard square needs
\(K\ge(1-\delta)b\) under this hypothesis.

For the proof, a subset of density \(\alpha\) in \(\mathbb F_2^a\)
contains an affine \(k\)-flat whenever \(t\alpha^{2^k}>2^k-1\).
Indeed, sample \(x,v_1,\ldots,v_k\) independently and uniformly.
The probability that all \(x+\sum_i\omega_i v_i\),
\(\omega\in\{0,1\}^k\), belong to the subset is at least
\(\alpha^{2^k}\). Induct on \(k\) by intersecting the subset with
a uniform translate. The mean intersection density is \(\alpha^2\),
and Jensen's inequality gives the induction step. The probability
that the \(v_i\) are linearly dependent is at most
\((2^k-1)/t\) by successive exposure. This proves the assertion.

Within any of the \(h\) sets, remove disjoint affine \(k\)-flats
on which all the sign functions are constant. While at least a
\(\delta\) fraction of the points remains, one of the at most
\(2^s\) common sign patterns occupies a subset of the original
space of density at least \(\delta\,2^{-s}\). The previous argument
supplies another flat. The removed flats therefore cover at least
\((1-\delta)b\) rows in total. On each flat every ordinary column
restricts to a signed character in affine coordinates. The rank
bound for sets of size \(2^k\) now applies to this principal
submatrix of the Gram defect.

In particular, take a positive fraction of the rows, \(t\to\infty\),
\(K=o(n)\), and \(s=o(\log t)\). For any fixed bound on \(v_2(n)\)
choose \(k\) one greater than that bound. The displayed inequality
holds for all sufficiently large \(t\), for instance with
\(\delta=1/2\). Every square in this class then has a failed pair.
Since the proportion of admissible orders with \(2^j\mid n/4\)
is \(2^{-j}\), the strict mixed-pair threshold is impossible for
this class on a density-one set of admissible orders, also relative
to multiples of eight. The obstruction concerns how the sampler
represents its rows. It places no restriction on Hadamard existence
at those orders.
