# A well-conditioned sign matrix with exact margins and a common singular value

At every sufficiently large order \(n=4m\), one can construct a normalized
sign matrix \(X\) whose binary core has every margin \(n/2-1\) and
\[
 c\sqrt n\le \sigma_{\min}(X)\le \sigma_{\max}(X)\le C\sqrt n,\qquad
 \|X^TX-nI\|_F^2=O(n^2d).
\]
Here \(h=n-d\) is a known Hadamard order with
\(\log n\ll d=n^{o(1)}\). At least \(n-O(d)\) singular values of \(X\)
equal \(\sqrt h\) exactly. The construction keeps an
\((h-O(d))\)-square rectangle of the original order-\(h\) Hadamard
matrix. The Gram energy has order \(n^2d\) for this construction.

We give the proof for a normalized Hadamard matrix \(H\) of order
\(h\), with \(4\mid h,n\), \(d=n-h>0\) and \(d=o(\sqrt h)\). In
this generality the count of exceptional singular values is
\(O(d+\log h)\). For the all-order assertion, choose
\(L=\lceil\exp(K(1+\log\log n)^3)\rceil\) with \(K\) larger than the
absolute constant in the [nearby-order theorem](complementary_matrix_orders.md).
Apply that theorem above \(n-2L\) to obtain \(L\le d\le 2L\).

## Choosing the border

Use the sign-bordering method of Brent, Osborn and Smith. Draw a
uniform sign column \(b\) of length \(h\) and take
\(c=\operatorname{sgn}(H^Tb)\), using independent fair signs at
ties. The second moment matrices of both vectors are \(I\). Indeed,
two coordinates of \(H^Tb\) have the form \(U+V,U-V\), where \(U,V\)
are independent identically distributed sums of \(h/2\) signs.
Exchanging \(U,V\) negates only the second coordinate, and fair
tie-breaking preserves the resulting sign symmetry. [Brent, Osborn
and Smith, §§2–3](https://arxiv.org/html/1501.06235)

The score \(q=c^TH^Tb/h=\|H^Tb\|_1/h\) is at most \(\sqrt h\).
Its mean is \(\mathbb E|S_h|\ge\sqrt{h/3}\), where \(S_h\) is a
sum of \(h\) independent signs. This follows by interpolation from
\(\mathbb ES_h^2=h\) and \(\mathbb ES_h^4\le3h^2\).
Retain the pair if \(q\ge\sqrt{h/12}\) and
\(|\mathbf1^Tb|,|\mathbf1^Tc|\le C_0\sqrt h\).
The score bound and Chebyshev's inequality for the two sums give a
positive absolute retention probability for large enough \(C_0\).
After conditioning, the two second moment matrices are still bounded
above by an absolute multiple of \(I\).

Take \(d\) independent retained pairs as the columns of \(B\) and the
rows of \(C\), respectively. For different pairs, the bounded second
moments give \(\mathbb E(u^TTv)^2=O(\|T\|_F^2)\) for one vector from
each pair. Applying this to \(I\) and \(H^T/h\) and summing gives,
with probability bounded away from zero,
\[
 \|B^TB-hI\|_F+\|CC^T-hI\|_F=O(d\sqrt h),\qquad
 \|\operatorname{offdiag}(C H^TB/h)\|_F=O(d).
\]
For any sign corner \(D\), the Schur complement \(D-CH^TB/h\)
has singular values between \(a\sqrt h\) and \(A\sqrt h\) for
absolute positive \(a,A\). Its diagonal score matrix has entries
between \(\sqrt{h/12}\) and \(\sqrt h\), and the off-diagonal and
corner have operator norms \(O(d)\). Also \(\|B\|,\|C\|=O(\sqrt h)\),
where unmarked matrix norms below are operator norms. The triangular
Schur factors for \(\left(\begin{smallmatrix}H&B\\C&D\end{smallmatrix}\right)\)
and their inverses have bounded norm, since \(\|H^{-1}\|=1/\sqrt h\).
Thus the full sign square has all singular values between
\(a_0\sqrt h\) and \(A_0\sqrt h\) for absolute \(a_0,A_0>0\).

Dephase using the first native row and column. This only changes
whole new rows or columns by signs. Balance every column of \(B\)
on its \(h\) native slots, keeping its first sign positive. Balance
every row of \(C\) in the same way. Each new line needs \(O(\sqrt h)\)
flips by the retention test. Hence each of these two block corrections
has norm \(O(h^{1/4}\sqrt d)=o(\sqrt h)\) by the maximum row and
column loads. Choose a sign corner with zero row and column sums,
for instance an alternating checkerboard. Changing the corner costs
at most \(2d\) in operator norm. All new lines now have the required
margins and the lower singular-value bound still exceeds
\((a_0/2)\sqrt h\) for large \(h\).

## Repairing the native margins on few rows and columns

In the native binary core both margins were \(s=h/2-1\). For each
nonborder native row \(i\) its new target is
\(s-(B\mathbf1)_i/2\). For each nonborder native column \(j\) it is
\(s-(C^T\mathbf1)_j/2\). These are integers within \(d/2\) of \(s\).
The total increase is \(d/2\) on either axis since the new lines were
balanced and the first native row and column of their borders have
all signs positive. Write \(a_i\) for the absolute row adjustments
and \(b_j\) for the absolute column adjustments. The operator bounds
on the balanced \(B,C\) give
\[
 \sum_i a_i^2+\sum_j b_j^2=O(hd),\qquad
 \sum_i a_i+\sum_j b_j=O(h\sqrt d).
\]
Take \(k=\lceil K_0(d+\log h)\rceil\), with a sufficiently large
absolute constant \(K_0\). The following repairs change binary
entries. Passing back to signs multiplies the perturbation by two.

1. Choose \(k\) native core columns in which each row has at least
   \(k/3\) entries of each type. Sampling without replacement and
   the union bound give such a set with probability tending to one.
   Repair the \(a_i\) entries of each row in these columns. When row
   \(i\) uses column \(j\), count one towards the ordinary load of
   \(j\) and \(a_i\) towards its weighted load. At every step one
   can choose an eligible, unused entry whose two previous loads
   are at most \(C h\sqrt d/k\) and \(C hd/k\), respectively. Indeed
   the two total loads are bounded by \(\sum a_i\) and \(\sum a_i^2\).
   For a sufficiently large absolute \(C\) each threshold excludes
   fewer than \(k/16\) columns, and at most \(d/2\) have already
   been used in the row. The maximum final weighted load is
   \(O(hd/k+d)\). For the perturbation \(E_1\), Cauchy's inequality
   in row \(i\) gives
   \(|(E_1x)_i|^2\le a_i\sum_{j\ {\rm changed}}|x_j|^2\);
   hence \(\|E_1\|^2=O(hd/k+d)\).

2. Adjust the \(k\) chosen columns among themselves, preserving the
   row margins. Give them interim targets equal to their final
   targets plus integer shifts as equal as possible, with the sum
   of the shifts chosen to keep their present total. The required
   total shift has magnitude at most \((k+1)d/2\), so each shift
   has magnitude at most \(d\). Each chosen column now requires at
   most \(O(h\sqrt d/k+d)\) further unit adjustments. Pair an excess
   column with a deficient one and switch the entries on one row
   from \((1,0)\) to \((0,1)\). Originally every ordered pair of
   distinct native core columns had \(h/4\) rows with pattern
   \((1,0)\), by Hadamard orthogonality and balance. Each column
   has changed and will change on at most \(O(h\sqrt d/k+d)\) rows
   through this stage, since its adjustments here are monotone.
   Thus at least \(h/5\) rows remain eligible when \(K_0\) is large.
   Use an eligible row with least switch count. There are
   \(O(h\sqrt d+kd)=O(h\sqrt d)\) switches in total, so each row
   receives \(O(\sqrt d)\) switches. The maximum row and column
   loads yield \(\|E_2\|^2=O(hd/k+d^{3/2})\).

3. Write \(\ell_j\) for the remaining absolute adjustment in column
   \(j\). It is at most \(d\), and
   \(\sum_j\ell_j^2=O(hd+kd^2)=O(hd)\). Choose \(k\) native rows
   containing at least \(k/10\) eligible rows for each ordered
   column pair in the current matrix. The full pools have size
   at least \(h/5\) as above. Sampling and a union bound over the
   column pairs give the required rows. Run monotone column switches
   on these rows. At least \(k/10-2d\ge k/20\) candidate rows remain
   for each switch. Charge its row \(\ell_j+\ell_l\) for a switch
   on columns \(j,l\), always choosing a least-charged eligible row.
   The total charge is \(\sum\ell_j^2\), so the largest row charge
   is \(O(hd/k+d)\). Cauchy's inequality on each column and the
   weighted row loads give \(\|E_3\|^2=O(hd/k+d)\).

The native perturbation has norm \(O(\sqrt{hd/k+d^{3/2}})\), less
than \((a_0/4)\sqrt h\) once \(K_0\) is fixed sufficiently large and
\(h\) is large. All row and column targets are met. The two initial
stages change only the \(k\) selected columns and the last changes
only the \(k\) selected rows, giving native perturbation rank at most
\(2k\). The total number of native flips is \(O(h\sqrt d)\).

Before the native repairs, the Gram differs from \(hI_n\) by rank
at most \(3d\). Its native principal block differs from \(hI_h\)
by a matrix of rank at most \(d\), and adding the border rows and
columns costs at most \(2d\) further in rank. A rank-\(2k\) change
of the sign square changes its Gram by rank at most \(4k\).
Consequently at least \(n-3d-4k\) singular values equal \(\sqrt h\).
For the energy estimate even when \(d<\log h\), the balanced bordered
square before native repairs has energy \(O(n^2d)\) by its rank and
operator bounds. The native change has Frobenius norm
\(O(\sqrt{h\sqrt d})\). The change in the Gram has Frobenius norm
at most this quantity times \(\|X\|+\|X_{\rm old}\|\), where
\(X_{\rm old}\) is the balanced bordered square before native
repairs. Both operator norms are \(O(\sqrt n)\), proving the
claimed energy bound.

## What the unchanged rectangle forces

Suppose a bounded-entry square \(Y\) of order \(n=h+d\) agrees with
the original \(H\) off \(r\) native rows and \(c'\) native columns.
Write its blocks as
\(\left(\begin{smallmatrix}A&B'\\C'&D'\end{smallmatrix}\right)\),
where \(A\) is the common \((h-r)\)-by-\((h-c')\) rectangle.
Assume \(|Y_{ij}|\le1\). In the \(h-r\) ordinary row coordinates
there is a subspace \(U\) of codimension at most \(c'\) on which
\(AA^T=hI\), by deleting the \(c'\) native columns. Some subspace
of dimension at least \(d\) of the \(c'+d\) remaining column
coordinates lies in \(\ker(P_{U^\perp} B')\). If
\(\sigma_{\min}(Y)\ge a\sqrt n\), then for any unit \(x\) there,
\[
 \|P_U B'x\|_2^2\ge a^2n-\|D'\|^2
                    \ge a^2n-(r+d)(c'+d).
\]
Compression of \(YY^T\) to \(U\) gives \(hI+(P_U B')(P_U B')^T\).
By min–max, whenever \(r+d,c'+d=o(\sqrt n)\), at least \(d\) Gram
eigenvalues exceed \(n+(a^2-o(1))n\). This proves the matching
energy lower bound \(\Omega(n^2d)\) in the construction.

For a sign square, take \(t\) mutually orthogonal full rows among
the \(h-r\) ordinary rows. Let \(K\) contain the \(c'\) old columns
on those rows and \(J'\) the \(c'+d\) new columns beyond the common
rectangle. Subtracting the two Gram identities gives
\(J'J'^T=dI_t+KK^T\), so \(t\le c'+d\). In a random ordering of the
ordinary rows, those preceding all their nonorthogonal neighbors
are pairwise orthogonal. Their expected count is at least
\((h-r)^2/(h-r+2e)\), where \(e\) counts failed unordered pairs,
by Cauchy's inequality. The same bound holds on the column axis
with \(r,c'\) exchanged. For the all-order construction above,
the failure probability of a uniform pair on either axis is
\(\Omega(1/d)\), above \(1/(n-1)\).

More generally, minimize \(r+c'\) over covers of the changed native
cells by rows and columns, and put \(s=(r+c'+2d)/(2n)\). Let \(p\)
be the failure probability for a uniformly chosen axis and a uniform
unordered pair. Adding the two bounds and combining the two fractions
by Cauchy's inequality gives
\[
              (n-1)p\ \ge\ \frac{(1-s)(1-2s)}s .
\]
Since the right side is \(1/s-3+2s\), it is convex, and the same
bound holds for a randomized square with \(s\) replaced by its mean.
Consequently \(p<1/(n-1)\) requires an expected minimum native
edit-cover size greater than \((2-\sqrt2)n-2d\). This count also
equals the expected largest matching of edited native cells by
König's theorem. For a Hadamard endpoint itself take \(t=h-r\)
in the rank bound to get the stronger \(r+c'\ge n-2d\).
