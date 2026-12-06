# Orthogonal sign columns with few row patterns at a prescribed order

Let \(4\mid n\), let \(d\ge2\) be a power of two, and put \(k=n-d\).
For every such sequence with \(n\to\infty\) and \(d=o(n)\), there is a
\(k\)-by-\(d\) sign matrix \(T\) with first column all ones and
\(T^{\mathsf T}T=kI_d\). Its rows can be grouped into
\(g\in[6d,7d)\) labelled classes. Each label occurs \(\asymp k/d\)
times. Labels with identical rows are allowed and stay separate.

If \(V\) lists one row per label as a column, then
\[
 VV^{\mathsf T}=gI_d,\qquad VP=2I_d,\qquad P^{\mathsf T}P=2I_d
\]
for an integral \(g\)-by-\(d\) matrix \(P\).
Given any balanced assignment of two diagonal signs on the \(k\) sites,
one can arrange the rows so that their counts of the two signs differ
by at most one in *each* label. These are the pattern and population
hypotheses of the [symmetric margin rounding theorem](thin_symmetric_margin_rounding.md).

## Two complete packets and a short remainder

Let \(A\) be a skew Hadamard matrix of order \(d\), so
\(AA^{\mathsf T}=dI\) and \(A+A^{\mathsf T}=2I\). Such a matrix
exists at every power of two: start with \([1]\) and replace \(A\) by
\[
 \begin{pmatrix}A&A\\-A^{\mathsf T}&A^{\mathsf T}\end{pmatrix}.
\]
Its two row blocks are orthogonal, and adding its transpose gives
twice the identity. Use the rows of \(A\) and of
\(A'=A-2I=-A^{\mathsf T}\) as two separate packets of labels.

Choose an odd positive integer \(M\sim k/(20d)\) and a multiple of
four \(r\in[4d,5d)\) such that \(Mr\equiv k\pmod d\) and there are
\(d\) orthogonal sign rows of length \(r\). For all sufficiently large
\(d\), take the odd integer nearest to \(k/(20d)\) and the unique
\(r\) in that interval congruent to \(M^{-1}k\pmod d\). This residue
is divisible by four. Every sufficiently large multiple of four \(r\)
has \(r/2-O(r^{21/40})\) orthogonal sign rows, more than \(d\) here.
The fixed small dimensions are covered below. [Two-order row join](partial_row_join.md)

Transpose the \(d\) chosen rows to obtain a third packet of \(r\)
labels. Multiply every row in each packet by its first entry, including
both complete packets. If \(v_i,v'_i\) are the oriented columns of
\(V\) from row \(i\) of \(A,A'\), and \(s_i,s'_i\) their original first
entries, then
\[
 s_i v_i-s'_i v'_i=2e_i.
\]
Column \(i\) of \(P\) puts these two coefficients on the corresponding
labels. The supports of the columns of \(P\) are disjoint. Orientation
preserves outer products, so the three packets contribute respectively
\(dI,dI,rI\) to \(VV^{\mathsf T}\).

Put \(t=(k-Mr)/d\). Repeat each label of the three packets
\(\lfloor t/2\rfloor,\lceil t/2\rceil,M\) times, respectively. The three
contributions to \(T^{\mathsf T}T\) add to \(kI\). All three
multiplicities are comparable to \(k/d\) since \(4d\le r<5d\) and
\(M\sim k/(20d)\). To distribute the rows on the prescribed diagonal,
split every even multiplicity equally. There are an even number of odd
multiplicities since \(k\) is even. Give the extra positive site to half
of these labels and the extra negative site to the others. The resulting
counts use exactly the available sites of both signs.

### Choosing the remainder in fixed small dimensions

If \(d\mid k\), use \(r=4d\) and take four copies of the Walsh rows of
order \(d\) side by side. This includes \(d=2\). Otherwise write
\(2^s=\gcd(d,k)\) and \(x=d/2^s\); here \(s\ge2\) and \(x\ge2\)
is a power of two. We need one odd \(u\in[x,5x)\) for which an order
\(4u\) Hadamard matrix exists. The following short list starts the
construction:
\[
\begin{array}{c|rrrrr}
 x&2,4&8&16,32&64&128,256,512\\ \hline
 u&7&11&61&81&625
\end{array}
\]
The first three choices are Paley orders \(27+1,43+1,243+1\).
The last two are odd fourth powers. For \(x\ge1024\) use the least odd
fourth power at least \(x\): successive odd fourth powers from \(5^4\)
on have ratio at most \((7/5)^4<5\). For every odd \(j\) the
Muzychuk–Xiang difference set gives an ordinary Hadamard matrix of
order \(4j^4\) by translating its sign vector. [Difference-set identity and construction](fourth_power_orders.md#the-input-to-the-design)

Tensor the order-\(4u\) matrix with a Walsh matrix of order
\(2^{s-2}\). The resulting order \(b=2^s u\) is in \([d,5d)\).
Use any \(d\) of its rows; append copies of the order-\(d\) Walsh rows
until the length \(r=b+jd\) lies in \([4d,5d)\). Since \(r/2^s\)
is odd, \(M(r/2^s)\equiv k/2^s\pmod{x}\) specifies one odd residue
class for \(M\). Its closest representative to \(k/(20d)\) differs by
at most \(x\), which is bounded in the fixed range of \(d\) left by
the row join. This proves the same asymptotic for \(M\) in that range.

## Putting a symmetric Walsh head on the columns

Index the rows and columns of \(D\) by binary vectors, beginning at zero,
and set \(D_{ab}=(-1)^{a\cdot b}\). Then \(D=D^{\mathsf T}\),
\(D^2=dI\), the first row is all ones, and \(\operatorname{tr}D=0\)
since exactly half the binary vectors have odd weight. Consequently
the \(d\) columns of \(B=\binom DT\) are sign columns of length \(n\)
with \(B^{\mathsf T}B=nI_d\).

For a symmetric lower block \(X\), the first \(d\) rows of
\(\left(\begin{smallmatrix}D&T^{\mathsf T}\\T&X\end{smallmatrix}\right)\)
are perpendicular to all the remaining rows precisely when \(XT=-TD\).
For the binary version \(Y=(J-X)/2\), a row at a site of oriented
type \(e\) must have a vector \(b\) of counts against the labels satisfying
\[
                 Vb=h_e=(k e_1+De)/2.
\]
Indeed \(T^{\mathsf T}\mathbf1=k e_1\) because its first column is
all ones and its columns are orthogonal. The columns of \(V\) generate
exactly the lattice of integer vectors whose coordinates all have the
same parity. They are odd in every coordinate, and \(VP=2I\) supplies
every even vector.

Each \(h_e\) belongs to this lattice. For \(d\ge4\), each nonfirst
row of \(D\) differs from the first at \(d/2\) sites, an even number.
Their scores on \(e\) thus differ by a multiple of four, as does the
first-coordinate adjustment \(k\). For \(d=2\) the scores differ by
\(2e_2\), and \(k\equiv2\pmod4\) cancels that difference modulo four.
The numerators are even in either case.

There is also a global trace condition. For any real array \(Y^0\)
having those row scores, the first row of \(V\) being all ones gives
\[
  \sum_{ij}Y^0_{ij}=\sum_{i=1}^k (h_{T_{i,*}^{\mathsf T}})_1
   =\frac{k^2+kD_{11}}2\equiv\frac{k}{2}\pmod2 .
\]
A symmetric binary lower block of trace \(k/2\) therefore has the
correct parity, and the corresponding sign block has trace zero.
More explicitly, given symmetric integer block totals compatible with
these scores, the sum of their diagonal-block totals has this same
parity. Start with the balanced diagonal assigned above. The number of
classes with incorrect diagonal parity is even. Toggle one site in each
such class, half upwards and half downwards. Both signs occur in every
class for large \(n\). This meets all prescribed diagonal parities while
keeping exactly \(k/2\) binary ones. Exact orthogonality *among* the
remaining \(k\) rows is a further constraint on \(X\).

[Exact matrix and margin checks](../tests/test_thin_clean_row_bank.py)
