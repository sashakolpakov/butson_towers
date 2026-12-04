# Protecting columns successively in a Walsh tensor product

Let \(n\) run through multiples of four. Choose any powers of two \(h\)
such that \(h\to\infty\) and \(x=n/h\to\infty\). There is a Hadamard
donor of order \(N=n+d\), with \(d\le h(\log(2x))^{o(1)}\), and an
\(n\)-square crop with the following repair. One can fix the entries of
\(h\) designated columns at the outset, then make each perpendicular
to every other column, in any order. Each step preserves every previously
imposed equation and every entry of every designated column.

Only \(O(h\log(2x))=o(n)\) rows of the crop are used for the repair.
Each column changes in \(O(d+h)\) entries. In the same final sign
square \(Y\), one has

- \(\operatorname{rank}_{\mathbb R}Y\ge n-L\) for an integer
  \(7h\le L<9h\).
- The columns fall into \(h\) prescribed classes of sizes
  \(\lfloor x\rfloor,\lceil x\rceil\). Columns from distinct classes
  are perpendicular, and each class has its own fully orthogonal
  designated column.
- The failure probability for a uniform pair of distinct columns is
  at most \((\lceil x\rceil-2)/(n-1)\). Every off-diagonal inner
  product has magnitude \(O(d+h)\).

In particular \(h\) can exceed \(\sqrt n\) by an arbitrarily large
factor, and \(n/h\) can tend to infinity arbitrarily slowly. These
are columns chosen through the tensor structure. The donor excess
and the number of rows reserved both depend on the chosen \(h\).

## Choosing the crop

Take a Hadamard order \(b>x\) with \(b-x\le(\log(2x))^{o(1)}\).
Normalize an order-\(b\) matrix \(H\) to have a positive column
labelled \(0\). Every other column is balanced. Use \(W_h\otimes H\)
as the donor, where \(W_h\) is the Walsh matrix of order \(h\).
Write \(w_v\) for its column indexed by \(v\); \(v\) is the class
of a donor column \((v,y)\). A full Walsh fibre at outer row \(a\)
consists of the \(h\) rows indexed by \((u,a)\). On this fibre,
column \((v,y)\) is precisely \(H_{ay}w_v\).
[Short-interval theorem](friable_packet_orders.md#exact-orders-for-every-odd-part)

Let \(L\) be the representative of \(n\bmod 2h\) in \([7h,9h)\).
It is divisible by four. For large \(h\), there are \(2h\) mutually
orthogonal sign words of length \(L\), since every sufficiently large
multiple of four admits at least \(L/3\) such words. Label them
\(z_v,z'_v\), one pair for each class. Choose
\[
 T=\lceil 64\log(2b)\rceil,\qquad t=(n-L)/h-T,\qquad g=b-t .
\]
Here \(t\) and \(T\) have the same parity, \(t>0\) eventually, and
\(g=T+(b-x)+L/h\le2T\) eventually.
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Choose \(t\) outer rows \(F\) such that, simultaneously for \(y\ne0\),
\[
                  a_y=\sum_{a\in F}H_{ay},\qquad |a_y|\le T-2 .
\]
Indeed \(a_y\) is the negative of the sum on the \(g\) omitted rows.
For a uniform \(g\)-subset, that sum has mean zero, and the probability
its magnitude exceeds \(T-2\) is at most
\(2\exp(-(T-2)^2/(2g))\) by sampling without replacement. Summing
over the \(b-1\) columns gives a bound less than one for large \(b\).

Freeze every entry on the \(t\) full fibres of \(F\). Take \(T\) further
full fibres on distinct outer rows \(S\) disjoint from \(F\), and fill
the last \(L\) row labels with any remaining donor rows. This is possible
since the donor has \(d+L\) rows after those \(t+T\) fibres. Retain
\(\lfloor x\rfloor\) or \(\lceil x\rceil\) distinct outer column labels
in each class, totaling \(n\), including \(y=0\) in every class. We
will use the freedom in these labels below to obtain the rank bound.

## The successive operations

The \(h\) designated columns are \((v,0)\). Keep their donor entries
on all full fibres and give each the word \(z_v\) on the last \(L\)
rows. Initialize every ordinary column \((v,y)\) on those rows with
\(z'_v\); either sign of this word is available. Its entries on \(S\)
start with their donor values.

On a complete fibre every column in class \(v\) will always be a sign
times \(w_v\). Thus two distinct classes contribute zero inner product
on each complete fibre. The words on the last \(L\) rows give zero
between classes as well. Within class \(v\), the frozen contribution
between its designated column and \((v,y)\) is \(h a_y\), and the
last \(L\) rows give zero. When processing \(v\), give the ordinary
column the words \(\sigma_a w_v\) on the \(T\) fibres in \(S\), with
\[
                    \sum_{a\in S}\sigma_a=-a_y .
\]
Both signs occur in any such choice: \(|a_y|\le T-2\) and
\(a_y\equiv t\equiv T\pmod 2\). The new contribution is \(-h a_y\).
Each ordinary column can be chosen independently. No other class is
touched, and no designated entry is ever revised. After this step
the only pairs that can fail within this class consist of two ordinary
columns. This proves the stated pair count.

For a bound on the number of edits, put \(s_y=\sum_{a\in S}H_{ay}\).
The original outer column sums to zero, so
\[
             |a_y+s_y|\le b-t-T=(d+L)/h .
\]
One can reach the prescribed sum from the original \(T\) signs with
exactly \(|a_y+s_y|/2\) reversals. We allow at most two more fibre
reversals below. Thus each ordinary column differs from its donor
column in at most \(L+(d+L)/2+2h=O(d+h)\) entries. Designated columns
can differ only on the last \(L\) rows. The crop's original pair
scores have magnitude at most \(d\); an edit in either column changes
its pair score by at most two. This proves the maximum-error bound.

## Retaining rank

The \(t\)-by-\(b\) matrix \(H[F,:]\) has rank \(t\). Select \(t\) of
its independent columns including column \(0\), which is nonzero.
Use these same outer labels in every class, then add distinct labels
as necessary to meet its prescribed size. There are enough slots,
as \(\lfloor x\rfloor\ge t+T\). Within any given class the \(t\)
chosen columns have independent restrictions to the frozen fibres.
Their span therefore contains no nonzero vector supported on the
reserved rows.

For each additional column take the minimum-edit choice of its \(T\)
signs. Also allow any choice obtained by interchanging one plus and
one minus, and either sign of its tail word \(z'_v\). The differences
of these options span the zero-sum hyperplane of dimension \(T-1\)
on the \(T\) fibre coefficients: the vectors \(e_i-e_j\) across a
nonempty bipartition span this hyperplane. Reversing the tail word
gives one further independent direction. The resulting \(T\)-dimensional
space of differences is the same for each additional column in this
class. It lies entirely on reserved rows. As long as the current
column span has dimension below \(t+T\), it cannot contain this space
together with the \(t\) independent frozen restrictions. Some allowed
choice for the next column then increases the dimension. This yields
rank at least \(t+T\) in each class, within the edit bound already
proved. The class spans are perpendicular, so the full rank is at least
\(h(t+T)=n-L\).

## Two obstructions to completing the same fibres

Suppose that \(h\nmid n\). In a class of \(k=\lceil n/h\rceil\) columns,
the restriction to a single frozen fibre is an \(h\)-by-\(k\) sign
matrix of rank one. Its squared operator norm is \(hk>n\). Consequently
the whole class cannot be mutually orthogonal, and its column Gram
has largest eigenvalue at least \(hk\). There are precisely \(n\bmod h\)
such classes.

There is also a bound applying to *any* subset of the columns, even
after arbitrary changes to the \(L\) tail rows. The Gram on all complete
fibres is entrywise divisible by \(h\). If \(s\) selected columns are
orthogonal in the whole square, their restriction \(Z\) to the tail
therefore satisfies
\[
                         Z^{\mathsf T}Z=nI_s-hM
\]
for an integral matrix \(M\). The right side is nonsingular: \(n/h\)
is a nonintegral rational, so it cannot be a root of the monic integral
characteristic polynomial of \(M\). Hence \(s\le L\). In the graph
whose edges are failed pairs, every independent set consequently has
size at most \(L\). If its average degree is \(\bar d\), a random
ordering selects an independent set of expected size
\(\sum_i1/(1+\deg i)\ge n/(1+\bar d)\) by keeping the vertices
earlier than all their neighbors. It follows that the failure probability
for a uniform pair satisfies
\[
                  p_{\rm col}=\frac{\bar d}{n-1}
                         \ \ge\ \frac{n-L}{L(n-1)} .
\]
For \(L\in[7h,9h)\) this has the same order \(1/h\) as the upper bound.
At \(n\equiv4\bmod8\) its hypothesis holds for every dyadic \(h\ge8\).

The same argument quantifies the bulk changes needed to go further.
A modification of real rank \(u\) on the complete fibres changes
their Gram by rank at most \(2u\), also after restriction to selected
columns. Now \(nI_s-hM\) is the sum of this Gram change and a tail
Gram of rank at most \(L\). Thus \(s\le L+2u\), so full orthogonality
at \(h\nmid n\) requires a bulk change of rank at least \((n-L)/2\).

## Mixed panels

How many sign patterns must replace the Walsh patterns on a full row
fibre? Write \(h\) for its height. An \(h\)-by-\(n\) panel \(P\)
taken from an order-\(n\) Hadamard must satisfy \(PP^{\mathsf T}=nI_h\).
Two complete Hadamard bases of height \(h\), however chosen, suffice
for this equation only if \(h\mid n\).

Indeed, let \(U,V\) be the two sign Hadamards, and let \(a_i,b_j\)
count the panel columns equal up to sign to their respective basis
columns. Assign a column belonging to both bases to either one. Put
\(U_0=U/\sqrt h,\ V_0=V/\sqrt h,\ S=U_0^{\mathsf T}V_0\), and
\(\alpha=n/h\). Dividing the row Gram by \(h\), then multiplying
on the left by \(U_0^{\mathsf T}\) and on the right by \(V_0\), gives
the equivalent scalar equations
\[
                    (a_i+b_j-\alpha)S_{ij}=0 .
\]
Each row of \(S\) contains a nonzero entry, so \(\alpha\) is an
integer. This also describes all feasible occupancies when \(h\mid n\).
In each connected component of the bipartite graph of nonzero \(S_{ij}\),
the \(a_i\) must have one common value and the \(b_j\) its complement
to \(\alpha\).

There is a quantitative version allowing \(r\) arbitrary additional
columns. Assume \(h\nmid n\). If the panel is orthogonal, each value
in either occupancy list occurs at most \(r\) times, including zero.
In fact, if \(Z\) collects the additional columns, then
\[
 U_0\operatorname{diag}(a)U_0^{\mathsf T}
 +V_0\operatorname{diag}(b)V_0^{\mathsf T}+ZZ^{\mathsf T}/h
 =\alpha I .
\]
An eigenspace of the first summand of dimension greater than \(r\)
would meet \(\ker Z^{\mathsf T}\) nontrivially. The second summand
would then have an eigenvalue \(\alpha-a_i\), although all its
eigenvalues are integers. Interchanging the bases proves the other
claim. In particular, if one basis uses just two occupancy values,
\(r\ge\lceil h/2\rceil\). With no assumption on those values one gets
\(r(n-r+h)\ge h^2\). To see this, each list sums to at least
\(\sum_{i=0}^{h-1}\lfloor i/r\rfloor\). Writing \(h=kr+t\),
\(0\le t<r\), twice that lower bound equals
\(h^2/r-h+t(r-t)/r\), and the two lists together sum to \(n-r\).

At \(n\equiv4\bmod8\) there is a stronger bound for signed Walsh
bases. Put \(h=2^a\ge8\). Multiply columns and rows by signs so that
the first row and column are positive, and encode the \(h-1\)
remaining rows by their negative-entry bits in a matrix \(C\).
Their weights are \(n/2\), and any two meet in \(n/4\) positions.
Thus \(CC^{\mathsf T}=I+J\) over \(\mathbb F_2\), of rank \(h-2\).
The column patterns of \(C\) include zero and have affine dimension
at least \(h-2\). For one Walsh basis these patterns, encoded
relative to the first row, lie in an affine space of dimension \(a\):
the Walsh characters are linear in the column label, and the row
signs only translate their evaluations. Column signs disappear on
taking relative signs. The affine hull of \(s\) such spaces has
dimension at most \(sa+s-1\), even if each basis permutes its rows
independently. With a common row indexing, all the spaces are translates
of the same space and the bound is \(a+s-1\). Hence respectively
\[
 s\ \ge\ \left\lceil\frac{h-1}{a+1}\right\rceil,\qquad
 s\ \ge\ h-a-1 .
\]
For \(h<n\) rows actually embedded in an order-\(n\) Hadamard,
replace \(h-1\) by \(h\) in the first numerator and \(h-a-1\)
by \(h-a\) in the second inequality. The normalized full binary
core has rank \(n-2\), by the same Gram calculation and its even
row weights. Its only row dependence is the sum of all rows,
since its columns also have even weight. Any proper subset is
therefore independent. [Full-core rank calculation](crop_edit_distance.md#binary-rank-of-the-edit-mask-at-orders-four-modulo-eight)

The linear scale in the common-index bound can be attained for the
panel equation. More precisely, at every large \(4\mid n\), for
dyadic \(h\to\infty\) with \(n/h\to\infty\), one can impose these
equations on row and column fibres in the **same square**, preserving
a prescribed tensor crop of side \(n-L\) with \(3h\le L<4h\).
Choose \(L\equiv n\bmod h\) in that interval and put \(t=(n-L)/h\).
The length \(L\) is divisible by four, so there is an \(h\)-by-\(L\)
sign matrix \(Q\) with \(QQ^{\mathsf T}=LI_h\): all sufficiently
large multiples of four admit at least \(L/3\) orthogonal sign
words. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Choose \(t\) complete row fibres and \(t\) complete column fibres of
the donor above. Their common square consists of \(t^2\) blocks
\(H_{ij}W_h\). Append \(Q\) on the right of each full row fibre,
and \(Q^{\mathsf T}\) below each full column fibre. Fill the remaining
\(L\)-square arbitrarily with signs. The row Gram within each full
fibre is \(th I_h+LI_h=nI_h\), as is its column counterpart. Indeed,
two bulk rows with different *inner* indices are perpendicular even
when their outer indices differ, by the Walsh row dots and then the
corresponding row dots of \(Q\). The transpose gives the same statement
for columns. On each panel the complete blocks use just the native
basis, and each added column \(z\) belongs to
\(\operatorname{diag}(z)W_h\), by its constant Walsh character.
Thus \(L+1\) signed bases with common row indexing suffice.

Cross-fibre pairs with the same inner index still require correction.
No choice of the borders alone can make the entire square Hadamard
when the donor has order \(N=n+d>n\) and \(n>2L+d\), as holds
eventually here. In fact, if \(A\) is a shared square of side \(n-L\),
the smaller Hadamard would imply \(AA^{\mathsf T}\preceq nI\).
The other \(N-(n-L)=d+L\) donor columns must then have Gram
\(NI-AA^{\mathsf T}\succeq dI\) on these rows, which requires
\(d+L\ge n-L\). Any full completion in this construction must
therefore change the bulk on both sides of the panel equations.

More precisely, the edits *inside the bulk square* of any successful
repair must contain a matching of at least \(n-d-2L\) entries, all
on different rows and columns. To see this, put \(k=n-L\), and form
the bipartite graph of edited entries in that \(k\)-square. A vertex
cover of size \(u\) leaves an unchanged rectangle with side lengths
summing to \(2k-u\). For a shared \(a\)-by-\(b\) rectangle the same
Gram proof gives \(a+b\le N\), so \(u\ge2k-N\). By König's theorem
this is also a lower bound for a maximum matching. The bound is
\(n-o(n)\) here, allowing arbitrary edits on both borders.

## Several successive choices in each Walsh class

Let \(4\mid n\), let \(h\) be a power of two, and put \(x=n/h\).
Suppose \(x\to\infty\) and \(s\ge1\) is an integer with
\(s^2\log(2x)=o(x)\). In one crop of the donor \(W_h\otimes H_b\)
one may choose up to \(s\) columns **in each** of the \(h\) classes.
The choices can be interleaved arbitrarily and depend on the current
square. Each chosen column becomes perpendicular to every other
column; every later step preserves its entries and its orthogonality.
Distinct classes stay perpendicular throughout. At every stage the
rank and the number of entire unchanged donor rows are at least
\[
          n-O\!\left(h\left[s^2\log(2x)+s(b-x)\right]\right)
          =n-o(n).
\]

Choose \(b>x\) by the short-interval theorem above and take the unique
\(L\equiv n\bmod 4h\) in
\([4h(s+1),4h(s+2))\). The tail has \(h(s+1)\) mutually orthogonal
sign words, since \(4\mid L\) and at least \(L/3\) such words exist
at every sufficiently large length. If \(L\) falls below the absolute
threshold in this bound, increase it by the least multiple of \(4h\)
reaching that threshold. We still have \(L=O(h(s+1))\).
Write \(\ell=(n-L)/h\), a multiple of four. Retain \(\ell\) full
Walsh fibres on any \(\ell\) of the \(b\) outer rows and any \(L\)
remaining donor rows for the tail. There are \(h(b-\ell)\ge L\)
available rows.

Consider the \(\ell\)-by-\(b\) array on these outer rows before
Walsh expansion. Each pair of its columns has inner product of
magnitude at most \(b-\ell\), by orthogonality in \(H_b\).
The [rectangular online repair](donor_order_descent.md#choosing-the-next-column-after-inspecting-the-square)
therefore reserves a common set of
\[
              T=O\!\left(s^2\log(2b)+s(b-\ell)\right)
\]
outer rows. In the sampling argument the union bound is over the
\(b\) column labels; the number of rows sampled from is \(\ell\).
The four parity rows apply since \(4\mid\ell\) and \(4\mid T\).
Here \(b-\ell=b-x+L/h\), with \(b-x\le(\log(2x))^{o(1)}\).
In particular \(T=o(\ell)\), as required for that repair. Its
frozen scores and full list of block positions work for every
sequence of at most \(s\) choices from the \(b\) columns.

Restrict each class to \(\lfloor x\rfloor\) or \(\lceil x\rceil\)
outer column labels, totaling \(n\). First include in every class
an independent set of \(\ell-T\) columns on the \(\ell-T\) frozen
outer rows; these rows of \(H_b\) have full row rank. There are
enough slots since \(\ell\le\lfloor x\rfloor\). Within each class
run a separate copy of the online repair on the **same** \(T\)
outer row positions. Replace a coefficient \(\pm1\) in class \(v\)
by the column \(\pm w_v\) on its full fibre. On the \(L\) tail
rows, assign each class \(s\) rank words and one spare from the
orthogonal family. All unchosen columns of a class use its spare;
a newly chosen column takes the word for its rank in that class.

The inner product between two distinct columns in one class is
\(h\) times their outer inner product plus their tail dot. Whenever
at least one is chosen, both terms vanish separately. Distinct
classes have zero dot on each fibre and across the tail. Carry out
the rectangular procedure one whole physical column at a time,
changing its tail when it takes a rank. An older chosen column is
never itself changed and remains orthogonal to each old or updated
column. Finally, the independent outer columns in each class still
have rank \(\ell-T\) on the frozen fibres. These restricted class
spans are mutually orthogonal, giving rank at least
\(h(\ell-T)=n-L-hT\) on unchanged donor rows alone.

For any fixed \(0<\eta<1\), the same construction at all sufficiently
large admissible orders can choose **two** columns in each class
and leave at least \((1-\eta)n\) entire donor rows unchanged. Choose
a sufficiently large constant \(X=X_\eta\) and take the largest
power of two \(h\le n/X\). Then \(X\le x<2X\). With \(s=2\), the
uniform bound on the changed fraction is \(O(\log(2X)/X)\) once
\(X\) exceeds the absolute thresholds. Also \(2h>n/X\), giving
a positive fraction of chosen columns at every such \(n\).
The column identities are free within their class quotas; the theorem
does not require the other pairs within one class to be perpendicular.
