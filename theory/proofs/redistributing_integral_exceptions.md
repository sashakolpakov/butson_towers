# Keeping signs on every row and column of an integral frame

Let \(H\) be an ordinary Hadamard matrix of order \(b\), and let
\(n=8b+r\), where \(4\mid r\) and \(0\le r\le b\). There is an integer
matrix \(Y\) with \(YY^{\mathsf T}=Y^{\mathsf T}Y=nI\) such that
**each row and each column contains at least \(4(b-1)-r\) signs**.
On each axis, all but at most \(2r\) lines contain at least
\(8(b-1)-r\) signs. Consequently at most \(4nr+8n\) entries of
the whole matrix differ from \(1\) and \(-1\). If \(r=0\), the
ordinary tensor product is already a Hadamard matrix.

At every sufficiently large order divisible by four, the grid of
Hadamard donors gives \(r\le(\log n)^{o(1)}\). This yields at least
\(n/2-O(r+1)\) signs on every line, with only \(O(r)\) lines on each
axis falling below \(n-O(r+1)\). In the direct sum used to construct
the original frame, a padded row can have no signs at all.
[Eight-sheet frame and donor grid](integral_near_sign_frames.md)

## Which rows and columns can be mixed

Use the eight-sheet construction in the linked proof. Write a sheet
label as \((a_0,a')\in\mathbb F_2\times\mathbb F_2^2\). The first bit
chooses \(H\) or \(H^{\mathsf T}\). The Walsh matrix on the eight sheets
has entries \(F_{ac}=(-1)^{a\cdot c}\). At distinct inner indices
\(i,j\) the entry in row \((a,i)\), column \((c,j)\) is
\(F_{ac}H_{ij}\) or \(F_{ac}H_{ji}\), with the choice depending
only on the first bit of \(c\). At \(i=j\) one adds the corresponding
entry of
\[
                    E=F\sum_{\ell=1}^4 x_\ell S_\ell/2.
\]
The off-diagonal rectangles between the core and the padding are zero.
The padding is a direct sum of matrices \(2L(z)\), where \(L(z)\)
is left multiplication by an integer quaternion of norm \(n/4\).

The four signed permutations \(J_j\) used to make the \(S_\ell\)
send a column label to that label plus \((1,v_j)\), where the \(v_j\)
are the four elements of \(\mathbb F_2^2\). Indeed the nonzero row
of column \(c'\) in a quaternion unit matrix \(L(e_j)\) is \(c'+v_j\),
and the transpose has the same permutation. Put
\(\kappa=(0,v_0+v_1)=(0,v_2+v_3)\). For either pair of units
and either choice of sign, an entry of \(F(J_i\pm J_j)/2\)
is half the sum of two signs. It is odd exactly when the signs
agree. Their product is a column-dependent sign times
\((-1)^{a\cdot\kappa}\). In particular,
\[
          E_{ac}\equiv \lambda(a\cdot\kappa)+e_c\pmod2
\]
for constants \(e_c\in\mathbb F_2\) and the same
\(\lambda=\sum x_\ell\bmod2\) on every column. Thus two rows
differing only in the first sheet bit have the same parity pattern
at the same inner index. Among the four columns on sheets with
first bit zero, two have the same parity pattern at a fixed inner
index. Fix any such two sheet labels \(u,v\) for the rest of the proof.

## Integral changes on both axes

Inside each quaternion block, pair the row labels by the same nonzero
translation \(\delta\in\mathbb F_2^2\). For each
pair choose a fresh inner index \(i\), and adjoin the core rows with
labels \((0,0)\) and \((1,0)\) at \(i\). Act on these four rows by
the order-four Walsh matrix divided by two. The two core rows agree
modulo two, and the padded rows are even. Each transformed entry is
integral because the four summands have even sum. The quartets are
disjoint, and the change is orthogonal.

For the column changes, pair padded columns by \(\delta\) within each
quaternion block. For each pair take a new inner index \(j\), disjoint
from all the row indices \(i\), and adjoin columns on the sheets
\(u,v\) at \(j\). The full construction uses \(r/2\) row indices and
\(r/2\) column indices, which fits since \(r\le b\).

The paired core columns still agree modulo two after the row changes.
To see this on any transformed quartet, take their original
half-difference. Its padded entries vanish. At the two core rows
the first column and the second use the same donor entry since \(u,v\)
have the same first bit. The two Walsh signs disagree in one of these
rows exactly when they disagree in the other, since the two row
labels differ only in their first bit. The half-difference therefore
has even sum on the quartet. Applying the row change leaves the
full difference even there.

Paired padded columns also still agree modulo two. In a matching
quaternion block their original half-difference comes from the two
columns of \(L(z)\). Modulo two this matrix has entry \(z_{a'+c'}\),
since quaternion signs disappear. Both the row and column pair use
the same translation \(\delta\) of sheet labels. The four entries on
their two-by-two rectangle occur in equal pairs, so their sum is even.
On every other quaternion block the half-difference vanishes. This
proves the claim after each row change. We may now apply the same
Walsh transformation to each four-column group, using the equality
of parities within both of its pairs. Both Grams remain \(nI\).

## Counting signs

Before the column changes, each mixed row has at least \(4(b-1)\)
signs in the core. At every inner column index other than \(i\), its
eight entries are signed half-sums or half-differences of the two
original signs, with zeros from the padding. The two Walsh rows
agree on four sheets and disagree on four, so exactly four outputs
on those eight sheets are signs. The column changes touch only \(r\)
core columns. The resulting mixed row has at least \(4(b-1)-r\) signs.

For a mixed column, take the core rows outside the row changes and
omit the inner index \(j\). On these rows the two selected columns
use the same donor entry. Since \(u\ne v\), their Walsh characters
agree on four row sheets and disagree on four. Removing the \(r\)
selected core rows again leaves at least \(4(b-1)-r\) signs. Each
untouched line began with at least \(8(b-1)\) signs in the core
and loses at most \(r\) of those positions to changes on the
other axis. There are \(2r\) mixed lines on each axis, which gives
the stated total by counting rows.

## A strict increase in the entrywise absolute sum

Let \(X\) be the starting frame and \(Y_1\) the frame just after the row
changes. For \(r>0\), we can choose the padding and the translation
so that
\[
        \sum_{ij}|(Y_1)_{ij}|-\sum_{ij}|X_{ij}|
                    \ \ge\ r\sqrt n/64 .
\]
In particular the squared Frobenius distance to the nearest sign
matrix falls by at least \(r\sqrt n/32\). Indeed this distance for
any \(n\)-square frame of Gram \(nI\) equals \(2n^2-2\sum_{ij}|X_{ij}|\).
The estimate concerns the row changes. The sign counts above apply
after both stages.

In any column, a quartet before the row change is \((a,b,0,0)\) or
\((0,0,a,b)\). Its new absolute sum is \(|a+b|+|a-b|=2\max(|a|,|b|)\),
so its gain is exactly \(\big||a|-|b|\big|\). All these gains are
nonnegative. In a padded quaternion block \(2L(z)\) put
\(w_c=|z_c|\). Each of its two row pairs gains
\(2\sum_c|w_c-w_{c+\delta}|\) across the four columns. Choose
\(\delta\) to pair a largest coordinate with a smallest. The block
then gains at least \(8(\max w-\min w)\). Summing over \(r/4\)
blocks gives a gain of at least \(2r(\max w-\min w)\).

Here is a uniform choice with \(\max w-\min w\ge\sqrt{n/4}/64\),
including for orders with a large square power of two. Write
\(m=n/4=4^t u\), \(4\nmid u\). Choose a nonnegative four-square
representation of \(m\) whose first coordinate is as large as
possible, as in the implementation. For \(u\ge64\) take the largest
integer \(a\le\sqrt u\) that is even when \(u\equiv1,2\bmod4\)
and odd when \(u\equiv3\bmod4\). Then \(u-a^2\) is one or two
modulo four, hence is a sum of three squares. Scaling this representation
by \(2^t\) shows that the maximal first coordinate of \(m\) is at
least \(2^t(\sqrt u-2)\ge3\sqrt m/4\). One coordinate is at most
\(\sqrt m/2\).
[Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html)

For \(u<64\), take any nonnegative four-square representation of \(u\)
and call its largest coordinate \(M\). The coordinates cannot all
equal \(M\), since \(4\nmid u\). Thus
\[
   M-\sqrt u/2
    =\frac{4M^2-u}{4M+2\sqrt u}
    \ \ge\ \frac{2M-1}{8M}\ \ge\ \frac18 .
\]
After scaling, maximality gives \(\max w\ge\sqrt m/2+2^t/8\).
As \(\min w\le\sqrt m/2\), the range is at least
\(2^t/8\ge\sqrt m/64\). The row-stage bound follows and in
particular the chosen translation is always nonzero.

The [literal replay](../tests/test_redistributing_integral_exceptions.py)
uses nonsymmetric donors and checks the full integer Gram matrices,
the sign counts of individual rows and columns, and the exceptional
line counts. Run it from the repository root with

~~~sh
env PYTHONPATH=src:. .venv/bin/python -m pytest -q theory/tests/test_redistributing_integral_exceptions.py
~~~

## A sequence of strict improvements at every sufficiently large order

By choosing the donor and its four correction coefficients together,
we obtain \(b\sim n/8\) successive integer frames of strictly
increasing entrywise absolute sum. Each step increases this sum by
at least \(8L\), where \(L\) may grow and the padding has size
\(r\asymp L^2\). At the end the entire leading square of side
\(n-r\) contains no zero. The entries outside its eight block
diagonals per line are signs. Zeros in the rectangular blocks
between this square and the padding remain.

Here is the precise choice of scale. Let \(Q\) be the power of two
from the donor grid above. Take \(L\) divisible by \(2Q\) with
\(L\ge128Q\) and \(L=o(\sqrt n)\). Write \(m=n/4\) as four squares,
and reduce their four coordinates to residues \(0\le a_i<2Q\). Set
\[
       x=(L,0,L,0)+(a_1,a_2,a_3,a_4),\quad
       R=\|x\|^2,\quad b=(m-R)/2,\quad r=4R .
\]
Since \(R\equiv m\bmod 2Q\), the positive integer \(b\) belongs
to the Hadamard grid for all sufficiently large \(n\). Its eight
sheets leave exactly \(r\) coordinates for padding. Taking \(L=128Q\)
retains the bound \(r\le(\log n)^{o(1)}\). One may take a larger
multiple if a growing scale is desired.

Let \(D=\operatorname{diag}(-1,1,\ldots,1)\) have order eight and put
\(U=FDF^{\mathsf T}/8=I-J/4\), with \(J\) the all-ones matrix.
Apply this orthogonal reflection to the eight rows at one inner
index \(i\). In any other inner column the old vector is a signed
Walsh column, so the new one is again a signed Walsh column.
At the inner column \(i\) the old and new squares are
\[
      F\bigl(H_{ii} I+S(x)/2\bigr),\qquad
      FD\bigl(H_{ii} I+S(x)/2\bigr),
\]
where \(S(x)=\sum x_\ell S_\ell\) is the skew matrix in the
eight-sheet construction. Each \(FDS_\ell/2\) is integral, since
it is half the sum or difference of two sign matrices. Thus the
entire change is integral despite the denominator in \(U\).

To compute the gain, first set \(x=(1,0,1,0)\). Then \(S(x)\)
is \(T=J_0+J_1+J_2+J_3\). In the first four columns both
\(FT/2\) and \(FDT/2\) have all 32 entries of absolute value one.
In the last four columns \(FT/2\) has eight entries of absolute
value two and 24 zeros; \(FDT/2\) has 32 entries of absolute value
one. For example the columns in the upper right block of \(T\)
are the four columns of \(L(1,1,1,1)\). Each has an even number
of minus signs and is, up to sign, a column of the order-four
Walsh matrix. Flipping its first coordinate changes that number
to odd, so every order-four Walsh transform coordinate becomes
\(\pm2\). In the lower left block the columns of \(-L(1,1,1,1)^{\mathsf T}\)
already have odd sign parity. The first-coordinate flip acts only
on the upper block. This gives the stated counts directly.

At scale \(L\) the absolute sums are therefore \(48L\) and \(64L\).
Each of the four matrices \(FS_\ell/2\) and each \(FDS_\ell/2\)
has 32 entries of magnitude one and the others zero: its entries
are \(0,\pm1\) and its row norm squared is four. The triangle
inequality bounds the change in either absolute sum caused by the
residues by \(32\sum a_i\); the signed donor term costs at most
another 64. The gain per step is at least
\[
          16L-64\sum a_i-128\ \ge\ 8L .
\]
The steps at different inner indices use disjoint rows, so all
\(b\) gains add, in any order. This gives a total increase
\(\gg n\sqrt r\) and twice that decrease in the squared distance
to the nearest sign matrix. In the final square at each inner
index every entry has absolute value at least \(L-\sum a_i-1>0\).
All other core entries remain signs throughout. These steps use
one designated reflection per inner index; they provide no further
decrease once those reflections have been used.

## Why row changes alone leave zeros in the padding

Write \(n=4m=2^v u\) with \(u\) odd. After any sequence of orthogonal
row operations with dyadic rational coefficients, if the resulting
frame is integral, **each original four-column padding block is
supported on at most \(4^v\) rows**. Thus at least
\(r\max(0,n-4^v)\) entries of the padding columns remain zero. At
\(n\equiv4\bmod8\) each such block meets at most sixteen rows.
The transposed statement holds for column operations.

Let \(T\) be the product of the row operations. On the four padded
coordinates \(B\), the transformed columns equal \(T_{:,B}\,2L(z)\)
with \(L(z)L(z)^{\mathsf T}=mI_4\). Multiplying the integral columns
by \(L(z)^{\mathsf T}\) shows \(2mT_{:,B}\) is integral. Since the
entries of \(T\) are dyadic, \(2^{v-1}T_{:,B}\) is integral as well.
A unit column with this denominator has at most \(4^{v-1}\) nonzero
entries. Taking the union of four such supports proves the bound.
The same proof works when all denominators of \(T\) are coprime to \(u\).

There is a depth requirement even when both axes can move. Suppose
\(U Y V^{\mathsf T}=H\) is a Hadamard matrix, where \(Y\) is our
starting frame with positive padding and \(U,V\) are dyadic and
orthogonal. Choose an original padded row \(y^{\mathsf T}\) of \(Y\).
If \(D\) is a power of two for which \(D V y\) is integral and
\(V y\) has support size \(s\), then
\[
                              D\sqrt{s}\ge u/\sqrt n .
\]
Indeed \(H V y=n U e_i\), where \(i\) labels this row. At least one
component of \(H D V y\) is nonzero. Since this vector is integral
and \(U,D\) are dyadic, every component is divisible by \(u\).
Each component has absolute value at most
\(\|D V y\|_1\le D\sqrt{sn}\). Transposition gives the same
requirement on the row side.

For layers of disjoint four-coordinate Walsh matrices divided by two,
with arbitrary signed permutations between layers, after \(t\) column
layers we may take \(D=2^t\) and \(s\le4\cdot4^t\). Any completion
therefore requires \(4^t\ge u/(2\sqrt n)\) on **each** axis, however
many layers act on the other axis. Left and right multiplication
commute, so the bound holds for every interleaving. At
\(n\equiv4\bmod8\) it gives at least
\(\tfrac14\log_2 n-\tfrac32\) layers on each side. This requirement
concerns the specified starting frames and moves.
