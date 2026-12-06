# Extending a quaternary Hadamard join by quarter turns

For every sufficiently large odd \(m\), put \(N=2m\). There are square
quaternary Hadamard matrices of orders \(a,b\), with \(a+b=N\) and
\[
 b-a\asymp N/(\log N)^{1/9},
\]
with the following property. Pair every row of the smaller matrix
with a distinct, individually phased row of the larger one and
concatenate them. A suitable pairing allows us to append
\(t\gg(\log N)^{1/6}\) mutually orthogonal quaternary rows to the
resulting \(a\)-row frame. All inner products vanish in the Gaussian
integers. Cohn's doubling therefore supplies \(2(a+t)\) orthogonal
sign rows of length \(4m\), with their quaternary coordinate pairing
intact. [Cohn's doubling map](quaternary_sources_at_odd_indices.md#cohns-doubling-map-and-its-inverse)

The result concerns the extensions of a chosen frame. Its total
height \(a+t\) is below \(N/2\). A different choice of widths
gives more rows outright, though the construction there gives no
such extension. [Near-half quaternary frames](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

## Matching the changes in the two panels

Write \(d=b-a\) and \(\iota=\sqrt{-1}\). Choose \(t\) rows as pivots
and label them \(1,\ldots,t\). Assign each pivot \(i\) a group \(M_i\)
of \(k\) marked columns in each panel, paired one-to-one. Different
pivots use disjoint groups. Let \(S\) be a set of \(s=d/2+k\) columns
in the larger panel containing all its marked columns. We require two
properties of the phased, retained rows \(A_r,B_r\).

1. For any pivot \(i\) and any other retained row \(r\),
   \(\sum_{j\in S}B_i(j)\overline{B_r(j)}=0\).
2. On the marked columns for \(i\), the entries of \(B_i\) equal the
   corresponding entries of \(A_i\). For \(r\ne i\), the entries of
   \(B_r\) there equal \(-\iota A_r\).

The old rows are \([A_r,-B_r]\). For pivot \(i\), multiply \(A_i\)
by \(\iota\) on its markers to make \(x_i\). Multiply \(B_i\) by
\(-1\) on \(S\), except that its multiplier on its own markers is
\(\iota\), to make \(y_i\). Append \([x_i,y_i]\).

Take the Hermitian product linear in its first argument. At its own
old row, the new row has equal inner products on the two unsigned
panels,
\[
  a+k(\iota-1)=b-2s+k(\iota+1).
\]
Against any other old row, the unrestricted products of the donor
rows vanish, as does the restricted \(S\)-product on the large panel.
The remaining contributions agree on each marker since
\((\iota+1)\iota=\iota-1\). The minus sign on the old tail gives zero.

Take distinct new rows \(i,j\). Flipping all of \(S\) in both tails
preserves their mutual inner product. Relative to this common flip,
a pivot multiplies its own marked tail entries by \(-\iota\).
On the markers of \(i\), the product \(B_i\overline{B_j}\) equals
\(\iota A_i\overline{A_j}\). The combined change on the two panels
has coefficient
\[
          (\iota-1)+(-\iota-1)\iota=0.
\]
On the markers of \(j\) the coefficient is its conjugate. The
\(a+t\) rows are thus mutually orthogonal.

## Choosing the orders

Let \(L\) be the greatest power of two at most \((\log N)^{1/3}\)
and \(t=\lfloor\sqrt L\rfloor\). Let \(k\) be the least positive
residue of \(m\bmod L\). Since \(m\) is odd, \(1\le k<L\).
Put \(M=kt\), \(T=2^{M-1}\) and \(D=N/L^{1/3}\).
Take the dyadic modulus \(Q\ge8\) for which all positive multiples
of \(Q\) through \(2N\) are real Hadamard orders. The bound
\(Q=N^{o(1)}\) suffices. Since \(M=O((\log N)^{1/2})\), we have
\(LTQ=N^{o(1)}\). [Uniform dyadic order bound](friable_packet_orders.md#exact-orders-for-every-odd-part)

Choose a prime \(N/2-2D<p\le N/2-D\) in the residue \(N-1\bmod LTQ\).
This is a reduced residue modulo a power of two. The interval has
length \(D\), and \(D/\varphi(LTQ)=N^{1-o(1)}\). The prime-power
asymptotic of Chen, Gupta and Li applies, and the weight of all
proper prime powers is \(O(\sqrt N\log^2 N)\).
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

Set \(a=p+1\), \(b=N-a\) and \(h=b/(LT)\). Then \(d\asymp D\), and
\(h\) is a multiple of \(Q\), so take a real Hadamard matrix \(H_h\).
The prime \(p\equiv1\bmod4\) supplies a real symmetric Paley conference
matrix \(C\) of order \(a\), with zero diagonal and \(C^2=(a-1)I\).
Set \(A=C+\iota I\). Since \(a\equiv N\bmod L\), we have
\(s=d/2+k=m-a+k\equiv0\bmod L\). Thus \(S\) can be a union of
fibers of size \(L\). [Paley conference construction](https://doi.org/10.1007/s10623-021-00858-8)

## Choosing marked columns in the small matrix

Choose \(M\) distinct columns of \(A\) so that each real sign
pattern on those columns, counted up to a common sign, occurs in
at most \(a/T+O(\sqrt a)\) rows. We will treat separately the \(M\)
rows with an imaginary entry on the markers.

To prove that such columns exist, sample the \(M\) columns uniformly
with replacement. Let \(n_f\) count rows that are real on all the
sampled columns and have sign pattern \(f\) up to sign. A pair of
distinct rows has opposite imaginary contributions at its two diagonal
positions. On the other \(a-2\) positions the row quotients are equally
divided between the two real signs by orthogonality. The probability
that the two rows are real throughout and have the same pattern up to
sign is at most \(2(1/2)^M=1/T\). Hence
\[
 \mathbb E\sum_f n_f^2\le a+a(a-1)/T,\qquad \sum_f n_f\ge a-M .
\]
It follows that
\(\mathbb E\sum_f(n_f-a/T)^2\le a+2aM/T=O(a)\).
By Markov's inequality the squared deviations sum to \(O(a)\) with
probability at least \(3/4\), for a suitable absolute constant.
The probability of a repeated column index is \(O(M^2/a)=o(1)\).
Take a choice meeting both requirements. Partition its columns into
\(t\) groups of size \(k\), then choose \(t\) pivot rows outside
the \(M\) diagonal positions.

## Realizing the marker patterns in the large matrix

Index rows of the larger matrix by \((\ell,u,v)\), columns by
\((w,j,z)\). The pairs \((\ell,w)\) and \((u,j)\) are binary-vector
indices for Walsh matrices of orders \(L,T\). The labels \(v,z\) run over the
\(h\) rows and columns of \(H_h\). Choose phases
\(\omega_v(j)\in\{1,\iota,-1,-\iota\}\). Set
\[
 B_{(\ell,u,v),(w,j,z)}
     =(-1)^{\ell\cdot w+u\cdot j}\omega_v(j)H_h(v,z).
\]
This is a quaternary Hadamard matrix for every phase choice. If the
\(v\) indices differ, sum the row product over \(z\) first. At equal
\(v\) the phases cancel and the Walsh factors give orthogonality.

Take markers at \(w=0\), at one fixed \(z\), and at
\(j=0,e_1,\ldots,e_{M-1}\). Varying \(u\) realizes every sign
pattern there up to an overall sign, exactly once at fixed \(\ell,v\)
when \(\omega_v=1\). At a chosen \(v\), assigning the values of
\(\omega_v\) on those \(M\) arguments allows any prescribed marker
word.

Give one private \(v\) to each pivot and each of the \(M\) rows whose
small-panel markers contain an imaginary entry. At that \(v\), choose
the phases to give the required marker word up to a common phase. Leave
all other \(\omega_v\) equal to 1. Give the pivots distinct \(\ell\)
labels. Use any remaining \(\ell\) for each of the \(M\) exceptional
rows. For ordinary nonpivot rows the required word is a real sign
pattern times \(-\iota\). Each sign pattern has at least
\((L-t)(h-M-t)\) available large-panel rows before selecting the
ordinary rows. This exceeds the demand, since
\[
 (L-t)(h-M-t)-a/T
 \ \ge\ (d-tb/L)/T-L(M+t)\ \gg\ \sqrt a .
\]
Indeed \(tb/L=O(N/\sqrt L)=o(d)\) and \(T=N^{o(1)}\). Match within
each sign pattern, using a common row phase to obtain the exact
entries. All retained labels are distinct.

Each full fiber in \(w\), at fixed \(j,z\), has zero restricted
inner product between rows with different \(\ell\). Every pivot's
\(\ell\) differs from every other retained row's \(\ell\). Include
the fibers of all \(M\) markers in \(S\), then add fibers until
there are \(s/L\) of them. This is possible since \(ML=o(s)\)
and \(s<b\). Both properties required for the quarter turns follow.

## Independent choices for the appended rows

The pivot rows need not use the same large-panel mask. For each pivot
\(i\) choose its own union \(S_i\) of \(s/L\) fibers, containing all
\(M\) marked fibers. The argument against each old row uses only \(S_i\).
For two new rows the baseline sign flips now differ on
\(S_i\mathbin{\triangle}S_j\). This is a union of whole fibers, and
the two pivots have distinct \(\ell\), so the extra contribution
\(-2\sum_{c\in S_i\triangle S_j} B_i(c)\overline{B_j(c)}\) vanishes.
All markers lie in both masks, so the two marker cancellations are
unchanged. Thus *every* choice of one mask for each pivot works
simultaneously with the same old rows.

There are
\[
 \binom{b/L-M}{s/L-M}
\]
independent choices per pivot, each giving a distinct labeled row.
The logarithm of this number is
\(\gg N\log L/L^{4/3}\), since \(s/L\asymp N/L^{4/3}\) and
\(b/L\asymp N/L\). One may also give each pivot its own disjoint
pool of coordinates to vary. Start from a common eligible mask.
Pair its unmarked fibers with distinct outside fibers, which are
more numerous for large \(N\). Give each pivot
\(\lfloor(s/L-M)/t\rfloor\) such pairs, disjoint over all pivots.
Each pivot can choose independently which of its pairs to swap,
giving it at least
\(2^{\lfloor(s/L-M)/t\rfloor}\) distinct possible rows on its private
pool. These counts use fixed row and column labels.

## An exact finite check

Take \(p=29\), \(a=30\), \(L=4\), \(t=2\), \(k=3\), \(T=32\),
\(h=16\). Then \(b=2048\), \(N=2078\), and \(s=1012\).
Normalize the Paley conference matrix to have a positive border.
Use its first six columns including the border, the last two rows
as pivots, a Walsh matrix for \(H_h\), and the markers
\(0,e_1,\ldots,e_5\). Assign the phase patterns as above, and fill
\(S\) with the marked fibers first. The \(32\times2078\) result
gives 496 zero off-diagonal products and squared norm 2078 for every
row. The same Gram check passes for all four combinations of two private
fiber swaps, one assigned to each pivot. Each pivot changes three
marked entries in the small panel.
