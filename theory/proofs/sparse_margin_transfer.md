# Repairing the margins of a sign square with few failed pairs

Let \(4\mid n\). Choose one row and one column of a real sign square
\(X\) and make both positive by sign changes. Move them to the border.
For the other labels let \(b_i,c_j\) be the signed row and column sums.
Their absolute values are the original absolute inner products with
the chosen row and column. Write \(d\) for the total number of nonzero
\(b_i,c_j\), and \(M\) for their maximum absolute value, or zero if
they all vanish. Write \(e_r,e_c\) for the numbers of nonorthogonal
unordered row and column pairs in the full square.

## An integral repair in one rectangle

Suppose \(d+M=o(n)\). One can obtain a sign square \(Y\) with positive
border and all other line sums zero by editing only a \(K\)-square
rectangle, where \(K=O(d+M+\log n)\). Consequently, on each axis
\[
       e_j(Y)\le e_j(X)+nK,\qquad j\in\{r,c\}.
\]
Deleting the border and encoding positive signs as ones gives a binary
core with all margins \(n/2-1\). In particular, an unrestricted
construction with \(e_r+e_c=o(n^{4/3})\) and one choice of row and
column with \(d+M=o(n^{1/3})\) would give the same pair bound at
these exact margins.

If \(d=0\) no repair is needed. Otherwise choose
\(K=\lceil C(d+M+\log n)\rceil\) for a sufficiently large absolute
\(C\). Include all offending ordinary rows in a set of \(K\) rows and
all offending ordinary columns in a set of \(K\) columns. Fill both
sets independently and uniformly without replacement from the
remaining ordinary labels on their axes. In any ordinary row the
fraction of positive entries before sampling is \(1/2+O(M/n)\).
Removing the border column and the at most \(d\) required columns
from its sampling pool changes that fraction by \(O((d+1)/n)\).
The hypergeometric tail bound therefore puts its positive fraction
on the random columns between \(0.46\) and \(0.54\) except with
probability \(2e^{-c(K-d)}\) for some absolute \(c>0\) and all
sufficiently large \(n\). The same applies to columns. A union bound
over the fewer than \(2n\) lines gives a choice for which all these
bounds hold. Including the required labels then leaves positive
fractions in \([0.4,0.6]\) on both sides of the rectangle.

Within this rectangle subtract \(b_i/2\) from each old row degree and
\(c_j/2\) from each old column degree, where a degree counts positive
entries. These differences are integers. The total required row change
equals the total required column change because the two border sums
are both \(n\), and every nonzero ordinary sum is included.
The new row and column fractions \(u_i,v_j\) belong to \([0.35,0.65]\)
for sufficiently large \(C\). If \(a\) is their common mean, then
\(u_i+v_j-a\in[0.05,0.95]\) is a fractional filling with exactly the
prescribed degrees. Integral bipartite flow gives a zero-one filling.
Converting back to signs balances every ordinary row and column.
Each new failure touches an edited label on its axis, giving the
claimed pair count.
[Related integral fillings with protected lines](simultaneous_margin_transport.md)

## How many labels must a repair touch?

Suppose \(Y\) has the same positive border and the exact margins above.
Let \(s_r,s_c\) count the rows and columns on which it differs from
the normalized \(X\). Then
\[
 \sum_i b_i^2\le4s_r\,[e_c(X)+e_c(Y)],\qquad
 \sum_j c_j^2\le4s_c\,[e_r(X)+e_r(Y)].                         \tag{1}
\]
Indeed the sum of all off-diagonal column Gram coefficients in \(X\),
counting both orientations, is \(\|X\mathbf1\|^2-n^2=\sum_i b_i^2\).
In \(Y\) this sum is zero. Each coefficient changes by at most
\(2s_r\), and at most \(2(e_c(X)+e_c(Y))\) coefficients occur in
the union of the two supports. This proves the first inequality.
Transposition gives the second.

For the original [single-omission CRT construction](crt_pair_probability.md),
the peak \(M\) is large whichever labels are chosen. Fix a row of
type \(i\) and change just one spatial coordinate \(j\ne i\), keeping
the copy and every other coordinate fixed. Through a column type
other than \(j\), the common-coordinate orthogonality calculation
retains the unequal \(j\) coordinate and gives zero. Through all
columns of type \(j\) the two restrictions coincide. Their dot product
is therefore exactly the whole width \(4a_jL/p_j\) of that type.
The calculation permits the original signs depending on the two types
and copy indices, and also holds on columns. The source allocation
has \(a_j>p_j\) and \(L\asymp n\log\log n/(\log n)^5\).

Thus on both axes at least one squared ordinary sum is \(\ge16L^2\)
after any such dephasing. The source has \(e_r,e_c=n(\log n)^{O(1)}\)
as upper bounds. Equation (1) shows that achieving
\(e_r(Y)+e_c(Y)=o(n^{4/3})\) from this source requires changes on at
least \(n^{2/3-o(1)}\) distinct rows and as many columns.
This calculation applies to the original coordinate projections and
copy signs. Constructions with additional signs on private spatial
coordinates have different Gram contributions.
