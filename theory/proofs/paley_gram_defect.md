# A sign square with \(n-n^{3/4+o(1)}\) exact singular values

For every sufficiently large multiple of four \(n\), there is an invertible
\(n\times n\) sign matrix \(Z\) satisfying
\[
 \operatorname{rank}(ZZ^{\mathsf T}-nI)
 =\operatorname{rank}(Z^{\mathsf T}Z-nI)
 \le n^{3/4+o(1)} .
\]
Thus a singular value equal to \(\sqrt n\) occurs with multiplicity at least
\(n-n^{3/4+o(1)}\). The ranks are over the rationals or the reals.
The same matrix can have largest singular value at most
\((1+o(1))\sqrt n\) and absolute determinant at least
\(n^{n/2}\exp(-n^{3/4+o(1)})\). The last section proves these joint
bounds and explains why its smallest singular value is \(o(\sqrt n)\).
Symmetry is a separate
requirement in the [symmetric construction](low_rank_gram_completion.md).

## Two matrices from the same finite field

Take \(q=3^{2j+1}\) and \(h=q+1=4s\), with \(s\) odd. The skew Paley
conference matrix \(S\) is indexed by \(\{\infty\}\cup\mathbb F_q\).
Its first row away from the diagonal consists of ones, its first column
below the diagonal consists of minus ones, and its finite entries are
\(S_{xy}=\chi(y-x)\), where the quadratic character has \(\chi(0)=0\).
The constant row sum of the finite block is zero. Its distinct rows have
inner product \(-1\) by the quadratic character sum, and each row has
squared norm \(q-1\). Adding the border gives \(SS^{\mathsf T}=qI\).
Since \(\chi(-1)=-1\), we have \(S^{\mathsf T}=-S\).
[Paley, *On Orthogonal Matrices*, 1933](https://doi.org/10.1002/sapm1933121311)

Let \(P\) send each field site to its negative and fix the infinity site
with sign \(-1\). Then \(P=P^{\mathsf T}=P^{-1}\) and \(PSP=-S\).
It follows that \(H=(I+S)P\) is a symmetric Hadamard matrix and
\(HS=-SH\).

Let \(b\) be a symmetric Hadamard order divisible by four, let \(H_b\) be
a symmetric Hadamard matrix at that order, and put \(a=hb\). Use the
following three matrices of order \(a\). Here \(|V|\) denotes entrywise
absolute value.

| Matrix \(V\) | Squared row norm | Rank of the support matrix |
| --- | ---: | ---: |
| \(A=H\otimes H_b\) | \(a\) | \(1\) |
| \(B=H\otimes I_b\) | \(h\) | \(b\) |
| \(C=S\otimes H_b\) | \(a-b\) | \(h\) |

All three have orthogonal rows and columns. For \(C\) the unsigned matrix
is \((J_h-I_h)\otimes J_b\). The symmetric matrices \(A,B\) commute, and
each anticommutes with the skew matrix \(C\). Consequently each pair
\(V,V'\) satisfies both \(VV'^{\mathsf T}=V'V^{\mathsf T}\) and
\(V^{\mathsf T}V'=V'^{\mathsf T}V\). Replacing \(A\) by \(C\) lowers
the weight by only \(b\).

## Assigning the weights

At every dyadic order \(r\ge8\), Robinson's orthogonal design gives
disjoint symmetric ternary coefficient matrices that pairwise anticommute.
Their squared row norms are one copy of \(1\) and two copies of each of
\(2,4,\ldots,r/4\), a total of \(r-3\). To obtain the symmetric form,
normalize one unit of the original design to \(I\) by a common signed
column permutation. The remaining matrices are skew and pairwise
anticommute. Form the product \(T\) of the other three weight-one
matrices. It is a symmetric signed involution and anticommutes with every
remaining skew coefficient. Discard the three factors and multiply each
retained coefficient, including \(I\), on the right by \(T\). This preserves
the disjoint supports and gives the stated symmetric coefficients.
[Robinson, Lemma 3.2, p. 303](https://doi.org/10.1017/S0004972700023327)

Suppose \(\gcd(s,b)=1\). Write \(R=ra\), take \(T_0\) to be the least
power of two at least \(2b\), and put \(\Delta=(r-3)a-n\). The following
two inequalities suffice for the allocation:
\[
                      4ab\le\Delta<rb/4 .
\]
They imply \(r>16a\), so all bits below \(T_0\) occur in the design.
Use sums of outer coefficient weights \(z,u,x\) with the respective
matrices \(A,B,C\), and discard coefficients of total weight \(w\).
The equations for the size of the allocation and for its loss of weight
are
\[
 z+u+x+w=r-3,\qquad
 \Delta=(a-h)u+b x+a w.                                      \tag{1}
\]

First solve \(hu\equiv n\pmod b\), which prescribes one residue class
modulo \(b/4\). Indeed \(h=4s\), \(4\mid n\), and \(s\) is coprime
to \(b\). For this residue
\[
                    E=\frac{\Delta-(a-h)u}{b}
\]
is integral. Increasing \(u\) by \(b/4\) changes \(E\) by
\(-s(b-1)\), an odd number. One of the eight representatives
\(0\le u<2b\) therefore makes \(E\) divisible by eight.

Next choose the unique \(0\le w<T_0/4\) satisfying
\(sw\equiv E/4\pmod{T_0/4}\). It is even. Then \(x=E-hw\) is a
multiple of \(T_0\). Since \(u<2b\), \(w<T_0/4<b\), and
\(\Delta\ge4ab\), we have \(x\ge0\). Also \(x\le\Delta/b<r/4\).
The binary expansions of \(u,w\) use only positions below \(T_0\).
When both use the same position the design supplies two copies, except
at weight one, which only \(u\) can use. The digits of \(x\) lie at or
above \(T_0\). Give every remaining coefficient to \(A\). This proves
(1), including \(z\ge0\), and hence \(az+hu+(a-b)x=n\).

Write \(D_z,D_u,D_x\) for the corresponding sums of outer matrices.
Anticommutation and the two identities for the three tensor factors give
\[
 W=D_z\otimes A+D_u\otimes B+D_x\otimes C,\qquad
 WW^{\mathsf T}=W^{\mathsf T}W=nI_R .                         \tag{2}
\]
Disjoint outer supports ensure that \(W\) is ternary and that its
unsigned matrix is the sum of the three unsigned tensor products. The
matrix \(L=J_R-|W|\), which indicates its zero entries, therefore satisfies
\[
                  \operatorname{rank} L\le 1+r(1+b+h).         \tag{3}
\]

## Choosing the orders

Fix \(0<\eta<1/8\). For every sufficiently large \(n\), choose the
largest \(h=3^{2j+1}+1\le n^{1/4-\eta}\), and the least dyadic
\(r\ge n^{1/2+\eta}\). Consecutive choices of \(h\) differ by a factor
less than nine, so \(h\asymp n^{1/4-\eta}\), \(r\asymp n^{1/2+\eta}\)
and \(b_*=n/(rh)\asymp n^{1/4}\).

The symmetric short-interval theorem supplies a common dyadic
\(Q=n^{o(1)}\), divisible by four, for which every multiple of \(Q\)
through \(n\) is a symmetric Hadamard order. Indeed its bound
\(e\le 2^{O(3^{\log^* n})}\) is uniform for odd parts through \(n\),
and a symmetric Walsh matrix supplies every further doubling. Taking
\(Q=2^{\lceil 2^{O(3^{\log^* n})}\rceil}\) with a sufficiently large
fixed constant in the upper bound gives the assertion.
[Short-interval manuscript, corollary on symmetric matrices](../../manuscripts/hadamard_orders_in_short_intervals.tex)

We may choose such a multiple \(b\) in
\([b_*+1,b_*+n^{o(1)}]\) with \(\gcd(b,s)=1\). To see this, write
\(b=Qj\) and \(k=\omega(s)\). In any interval of \(2\cdot4^k\)
consecutive integers, inclusion-exclusion counts at least
\(2\cdot4^k\varphi(s)/s-2^k>0\) choices coprime to \(s\).
Here \(\varphi(s)/s\ge2^{-k}\), and \(k!\le s\) gives
\(4^k=n^{o(1)}\). Since \(s\) is odd, \(Q\) costs no further
coprimality condition.

Thus \(R-n=rh(b-b_*)\) lies between \(rh\) and \(rh\,n^{o(1)}\).
We have \(rh/(ab)=r/b^2\to\infty\), whereas
\((R-n)/(rb)\le (h/b)n^{o(1)}\to0\).
After subtracting \(3a\) these bounds give both required inequalities
for \(\Delta\). They also give \(R-n\le n^{3/4+o(1)}\) and
\(r(1+b+h)=O(n^{3/4+\eta})\).

## Filling the zeros and choosing an invertible minor

Retain any \(n\) rows of \(W\). Their Gram matrix is \(nI\). By
Cauchy–Binet the squared determinants of their \(n\)-column minors sum
to \(n^n\). Thus there is a minor \(W_0\) with absolute determinant at
least \(n^{n/2}/\sqrt{\binom Rn}\). The columns can be chosen greedily.
With \(p>n\) columns left, each \(n\)-minor occurs in exactly \(p-n\)
of the \(p\) possible deletions. Keep the deletion with the largest
Gram determinant. The successive retained fractions multiply to
\(\prod_{p=n+1}^R(p-n)/p=1/\binom Rn\).

Within each retained row fill all its zeros with one sign \(d_i\).
If these signs are independent and uniform, the filled square \(Z\)
has \(\mathbb E\det Z=\det W_0\), by multilinearity in the rows.
They too can be chosen greedily. At each step one of the two signs
retains at least the current absolute determinant with the other
undecided rows still unfilled. This gives an invertible sign square with
\[
             |\det Z|\ge n^{n/2}\binom Rn^{-1/2}.
\]
In particular its determinant is within a factor
\(\exp(n^{3/4+o(1)})\) of the Hadamard bound. For any choices of the
row signs, \(Z-W_0\) is a submatrix of a signed row scaling of \(L\)
and has rank at most \(\operatorname{rank}L\).

The \(R-n\) deleted columns of \(W\), restricted to the retained rows,
form a matrix \(K\) with \(W_0 W_0^{\mathsf T}=nI-KK^{\mathsf T}\)
by (2). Expanding the difference of the two Grams as
\((Z-W_0)Z^{\mathsf T}+W_0(Z-W_0)^{\mathsf T}\) now gives
\[
 \operatorname{rank}(ZZ^{\mathsf T}-nI)
 \le R-n+2\operatorname{rank}L .
\]
Both Gram matrices have the same eigenvalues. Since the construction
works for every fixed \(\eta>0\) sufficiently small, the upper exponent
for the minimum defect rank is at most \(3/4\), as claimed.

The [finite checks](../tests/test_low_rank_gram_completion.py) compute
both literal Grams for a three-channel Paley tensor and replay the weight
allocation at \(h=4,28,244\). Two smaller sign crops of order 20 in the
same test have rational Gram defect ranks 12 and 14. These last controls
check the rank estimate directly.

## An exact completion test for each crop

Given the explicit weighing matrix \(W\) in (2), fix \(n\) rows and
\(n\) columns. Each retained row \(i\) has two possible sign vectors
\(v_i^+\) and \(v_i^-\), obtained by filling all its zeros with \(+1\)
or all with \(-1\). Let the Boolean variable \(d_i\) choose between
them. For every \(i<j\) and every \(\sigma,\tau\in\{+,-\}\) for which
\(v_i^\sigma\cdot v_j^\tau\ne0\), insert the clause
\[
                      (d_i\ne\sigma)\ \lor\ (d_j\ne\tau).
\]
This 2-SAT instance is satisfiable exactly when the crop admits a
Hadamard matrix under the rowwise filling rule. A satisfying assignment
gives the matrix itself, since its rows have squared norm \(n\) and
all their mutual inner products vanish. The test requires at most
\(4\binom n2\) clauses. Direct evaluation of all inner products takes
\(O(n^3)\) arithmetic operations, and the implication graph decides the
clauses in \(O(n^2)\) time.

With \(d=R-n\), there are \(\binom Rd^2\) choices of row and column
sets. Testing them all for this single \(W\) costs
\(2^{n^{3/4+o(1)}}\) operations as an upper bound, since
\(d\le n^{3/4+o(1)}\) and \(\binom Rd\le(eR/d)^d\) for \(d>0\).
One can sometimes discard a column set before enumerating its rows.
An even number of holes leaves the product of the signs in a row fixed
under either filling. Orthogonal sign rows of length \(4m\) disagree
in \(2m\) positions, so their sign products agree. If each of the two
fixed products occurs in more than \(d\) rows, deleting \(d\) rows
cannot give a Hadamard matrix.

For the scales of this theorem, a single inequality rules out **every**
crop under the rowwise filling rule. Each row and each column of the
original weighing matrix has \(d\) holes. Let \(t_i\) count the holes
left in selected row \(i\). Deleting \(d\) columns removes at most
\(d^2\) holes in total, so \(\sum_i t_i\ge d(n-d)\). Write \(J\)
for the selected columns. By (2), \(\|W\mathbf1_J\|_2=n\). If
the completed crop \(Z\) were Hadamard, \(\|Z\mathbf1\|_2=n\) as
well. The difference between the two vectors on the retained rows has
coordinates \(d_i t_i\), giving
\[
 \frac{d(n-d)}{\sqrt n}\le\Big(\sum_i t_i^2\Big)^{1/2}\le 2n .
\]
Here \(d\ge rh\asymp n^{3/4}\) and \(d=o(n)\), violating the
inequality for all sufficiently large \(n\). The same proof applies
when the sign at a hole is a product of a row sign and a column sign:
test both matrices on the vector of column signs.

The [exact checks](../tests/test_low_rank_gram_completion.py) compare the
implication graph with all 16 row assignments on three order-four crops
of \(\operatorname{diag}(H_4,H_4)\), using the reflected Paley
matrix above. They have respectively two, zero and four successful
assignments. A separate order-96 check verifies the inequality that
excludes every rowwise filling of every crop of one \(W(128,96)\).

## Filling the holes while controlling the largest singular value

At every sufficiently large \(n\) divisible by four there is an
invertible sign matrix \(Z\) satisfying the following bounds together:
\[
 \operatorname{rank}(ZZ^{\mathsf T}-nI)\le n^{3/4+o(1)},\qquad
 \|Z\|_{\rm op}\le(1+o(1))\sqrt n,\qquad
 |\det Z|\ge n^{n/2}\exp(-n^{3/4+o(1)}).
\]
The signs in a hole will now depend on the type of its outer block.

In (2) the outer coefficients assigned to \(A\) carry full sign
blocks. A block assigned to \(B\) has holes off the \(b\)-dimensional
diagonal in each of its \(h^2\) subblocks. A block assigned to \(C\)
has \(h\) whole \(b\times b\) subblocks missing, on the
\(h\)-dimensional diagonal. All other outer positions carry a
completely empty \(a\times a\) block. Their signed outer coefficient
\(D_0\) is the sum of the coefficients of total weight \(w\) and the
three discarded unit coefficients, after the common signed column
permutation. All still come from the same orthogonal design, so
\(D_0D_0^{\mathsf T}=(w+3)I\). Similarly
\(\|D_u\|_{\rm op}=\sqrt u\) and \(\|D_x\|_{\rm op}=\sqrt x\).

Let \(t\) be the largest power of two at most \(b/h\). Partition the
\(b\) physical indices into \(t\) classes of sizes differing by at most
one. If \(V\) is their \(b\times t\) indicator matrix and \(H_t\) is
Walsh, then \(T_b=VH_tV^{\mathsf T}\) is a sign matrix of rank at most
\(t\) and operator norm at most \(\lceil b/t\rceil\sqrt t\).
Write \(\operatorname{diag}(H_b)\) for the diagonal matrix with the
same diagonal as \(H_b\). Set
\[
\begin{split}
 F={}&D_0\otimes J_h\otimes H_b\\
    &+D_u\otimes J_h\otimes\big(H_b-\operatorname{diag}(H_b)\big)\\
    &+D_x\otimes I_h\otimes T_b .
\end{split}
\]
The outer supports are disjoint. Within each selected outer block the
indicated tensor is a sign exactly at the holes of \(W\), and zero
elsewhere. Consequently \(Y=W+F\) is a sign matrix, with
\(\operatorname{rank}F\le r(2b+ht)\le3rb\).

The tensor norm formula and the triangle inequality give
\[
 \|F\|_{\rm op}
 \le h\sqrt{(w+3)b}
    +h\sqrt u\,(\sqrt b+1)
    +\sqrt x\,\lceil b/t\rceil\sqrt t .
\]
We have \(u,w=O(b)\), \(t\asymp b/h\), and \(x\le d/b\). Thus the
right-hand side is \(O(a+\sqrt{dh})\). For the fixed \(\eta\) used
above it is at most \(n^{1/2-\eta/2+o(1)}\). All \(R\) singular
values of \(Y\) therefore lie between \(\sqrt n-\|F\|_{\rm op}\)
and \(\sqrt n+\|F\|_{\rm op}\).

Retain any \(n\) rows, writing \(Y_I\) for the resulting rectangle.
Its row Gram differs from \(nI\) by rank at most \(2\operatorname{rank}F\),
since the corresponding rows of \(W\) still have Gram \(nI\).
Write \(\epsilon=\|F\|_{\rm op}/\sqrt n\). All squared singular
values of \(Y_I\) are at least \(n(1-\epsilon)^2\), by restriction
of the full row Gram to \(I\). Applying Cauchy–Binet once more gives
an invertible minor \(Z\) with
\[
 |\det Z|\ge
   n^{n/2}(1-\epsilon)^{2\operatorname{rank}F}
            \binom Rn^{-1/2}.
\]
Every crop has operator norm at most \((1+\epsilon)\sqrt n\).
Its Gram defect rank is at most \(d+2\operatorname{rank}F\), by the
same crop calculation as before. At fixed \(\eta\) the rank is
\(O(n^{3/4+\eta})\) and \(\epsilon\le n^{-\eta/2+o(1)}\).
To obtain the displayed simultaneous asymptotics, take a sequence
\(\eta_j\downarrow0\) and increase its thresholds so that
\(\epsilon\le1/j\), the rank is at most \(n^{3/4+2\eta_j}\), and
the logarithmic determinant loss is at most \(n^{3/4+2\eta_j}\)
whenever \(n\) is beyond threshold \(j\). Use the latest applicable
value of \(j\) at each order.

There is a limitation at the other end of the spectrum. Let \(D\)
be the complementary \(d\times d\) corner of \(W\), with \(0<d<n\).
If \(K\) is the selected-row, deleted-column block, then
\(W_0W_0^{\mathsf T}=nI-KK^{\mathsf T}\) and
\(D^{\mathsf T}D=nI-K^{\mathsf T}K\). Thus the \(d\) smallest
singular values of \(W_0\) are those of \(D\), including
multiplicities. As \(\|D\|_F\le d\), we have
\(\sigma_{\min}(W_0)\le\sqrt d\). This gives
\(\sigma_{\min}(Z)\le\sqrt d+\|F\|_{\rm op}=o(\sqrt n)\) for this
fill. A completion giving an actual Hadamard matrix on such a crop
would require a perturbation of operator norm at least
\(\sqrt n-\sqrt d\).
