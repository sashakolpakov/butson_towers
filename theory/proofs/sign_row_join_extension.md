# Extending a near-half Hadamard join by a growing set of sign rows

For every sufficiently large multiple of four \(n\), there are Hadamard
orders \(a+b=n\) with \(d=b-a\asymp n^{9/10}\) and a choice of joined
source rows with the following property. The join uses every row of the
smaller source and \(a\) distinct, individually signed rows of the larger
source. It extends by \(\gg n^{1/40}\) mutually orthogonal sign rows.
Each half of every added row differs from every signed source row.
We first give a common-fiber construction, which already gives the
power bound for \(8\mid n\) and a logarithmic bound for \(n\equiv4\pmod8\).
The last section proves the power bound throughout and gives at least
\(n^{13/60-\eta}\) extra rows for each fixed \(0<\eta<13/60\) when
\(d\asymp n/\log n\).

The smaller source can be any real Hadamard matrix of the chosen order.
The point of the order split is that it supplies a join with explicit
extensions. A closer split is already known if only the initial number
of rows is required. [Near-half partial row frames](partial_row_join.md)

## Choosing both source orders

Let \(L\) be the largest power of two at most \(n^{1/8}\), and let
\(K\) be the largest integer of the form \(4\cdot9^s\) at most \(n^{1/8}\).
Both are comparable to \(n^{1/8}\), and \(\gcd(L,K)=4\). Use a Walsh
matrix of order \(L\) and Turyn's real Hadamard matrix of order \(K\).
There is also a dyadic \(Q=n^{o(1)}\) such that every positive multiple
of \(Q\) up to \(n\) is a Hadamard order. Indeed the symmetric Golay
construction gives an order \(2^e u\) with \(e=O(\log u/\log\log u)\)
for every sufficiently large odd \(u\). Take
\(Q=2^{\lceil C\log n/\log\log n\rceil}\) and use ordinary doublings,
enlarging \(C\) to include the bounded odd parts.
[Turyn, *A special class of Williamson matrices and difference sets*](https://www.sciencedirect.com/science/article/pii/0097316584900839)
and [the dyadic order bound](symmetric_hadamard_orders.md)

Choose \(h\in\{1,2\}\) with \(h\not\equiv n\pmod 3\). Set
\(D=n^{9/10}\), \(q=LKQ/h\), and choose a prime \(p\) with
\[
    n/2-2D < h(p+1)\le n/2-D,\qquad
    p\equiv n/h-1\pmod q .
\]
The residue is odd and coprime to three. The modulus tends to infinity
with fixed radical six. For this class the short-interval prime number
theorem of Thorner and Zaman applies with upper endpoint
\(x=(n/2-D)/h-1\asymp n\) and interval length \(D/h\).
Indeed \((D/h)/\varphi(q)\ge n^{13/20-o(1)}>x^{7/12+1/100}\).
Their formula (3.2) gives a positive weighted prime count, uniformly
in the reduced residue. [Thorner and Zaman, Corollary 3.1 and (3.2)](https://arxiv.org/pdf/2108.10878#page=7)

Take \(a=h(p+1)\). When \(h=1\) the prime is \(3\pmod4\) and Paley's
first construction applies. When \(h=2\), use Paley's second construction
for \(p\equiv1\pmod4\) or double the first for \(p\equiv3\pmod4\).
Then \(b=n-a=LKz\) with \(Q\mid z\), and \(2D\le d<4D\).
Write \(A\) for the smaller matrix and choose the larger one as
\(H=W_L\otimes H_K\otimes H_z\). Index its rows and columns by triples.

## A set of columns with vanishing restricted inner products

Let \(s_0=d/2+\epsilon\), where \(\epsilon\in\{0,2\}\) makes \(4\mid s_0\).
Since both source orders are multiples of four, \(\epsilon=0\) precisely
when \(8\mid n\). Choose integers \(u\ge1,v\ge0\) with \(s_0=uL+vK\).
Explicitly, solve \(vK\equiv s_0\pmod L\) with \(0\le v<L/4\).
Then \(s_0\gg LK\) gives the required positive \(u\).

Build a set \(S\) of columns of \(H\) as a union of \(u\) whole fibers
in the first coordinate and \(v\) whole fibers in the second coordinate.
Use disjoint slices of the third coordinate for the two families.
This needs at most \(\lceil u/K\rceil+\lceil v/L\rceil
\le s_0/(LK)+2<z\) slices. Thus \(|S|=s_0\). For rows \(R,R'\) whose
first coordinates differ and whose second coordinates differ, we have
\[
                   \sum_{j\in S}R(j)R'(j)=0.                 \tag{1}
\]
On each fiber this is orthogonality of the corresponding factor rows.

Choose \(t\) pivot row labels of \(H\) with distinct first coordinates
and distinct second coordinates. For every other retained row forbid
all first and second coordinates used by the pivots. This excludes at
most \(t(b/L+b/K)\) labels, including the pivots themselves. Use each
pivot once. Equation (1) now holds between each pivot and every other
retained row. It survives all row sign choices.

## A common marker when \(8\mid n\)

Here \(|S|=d/2\). Take
\(t=\lfloor d/[2(b/L+b/K)]\rfloor\gg n^{1/40}\).
There are enough distinct pivot coordinates and at least \(b-d/2\ge a-t\)
eligible nonpivot rows. Pair any \(t\) rows of \(A\) to the pivots and
complete the pairing with eligible labels. Choose a column \(c\) of \(A\)
and a column \(j\notin S\) of \(H\). Orient each row of \(A\) at \(c\)
and each retained row of \(H\) at \(j\) so that these entries are \(+1\).
Denote the resulting paired rows by \(A_r,B_r\). The native rows are
\([A_r,-B_r]\), already mutually orthogonal.

For pivot \(i\), form \(x_i\) from \(A_i\) by flipping column \(c\), and
\(y_i\) from \(B_i\) by flipping \(S\cup\{j\}\). Against row \(i\), the
two half scores are \(a-2=b-2(|S|+1)\). Against every other native row
both scores are \(-2\), by (1). Hence \([x_i,y_i]\) is orthogonal to
every native row. Two added rows use the same column flips in each
half, so their inner product remains zero in each half separately.

## Different markers for orders four modulo eight

Here \(|S|=d/2+2\). Take \(t=\lfloor(\log_2 n)/100\rfloor\).
Call sign patterns of length \(t\) equivalent if they differ by a
global sign, and put \(G=2^{t-1}\le n^{1/100}\).
Fix one of the whole first-coordinate fibers in \(S\).
Choose \(t\) columns \(j_1,\ldots,j_t\) in this fiber with Walsh labels
\(0,e_1,\ldots,e_{t-1}\), using independent coordinate vectors.
There are enough coordinates since \(t-1\le\log_2 L\).
Each of the \(G\) patterns up to sign occurs in exactly \(b/G\) rows of
\(H\). The last two factors contribute only a common sign.

There are distinct columns \(c_1,\ldots,c_t\) of \(A\) on which each
pattern count \(N_f\) satisfies \(|N_f-a/G|\le2\sqrt a\). To see this,
first draw the \(t\) columns independently and uniformly. For two
different rows their coordinatewise products at the sampled columns
are independent fair signs. Their patterns agree up to sign with
probability \(1/G\). Counting ordered row collisions gives
\[
    \mathbb E\sum_f (N_f-a/G)^2
         =a+a(a-1)/G-a^2/G=a(1-1/G).
\]
The sum is at most \(4a\) with probability at least \(3/4\), and repeated
columns have probability at most \(t(t-1)/(2a)=o(1)\).

For each pivot \(i\), assign a fresh row of \(A\) whose pattern agrees
up to sign with that pivot's pattern after reversing coordinate \(i\).
Every type of \(A\) has at least \(a/G-2\sqrt a>t\) rows. Pair the
remaining rows of \(A\) by their unmodified patterns. In each type the
number of eligible rows of \(H\) is at least
\[
   b/G-t(b/L+b/K)\ \ge\ a/G+2\sqrt a .
\]
Indeed \(d/G\gg n^{89/100}\) and \(t(b/L+b/K)=O(n^{7/8}\log n)\).
Choose one sign on each retained row of \(H\), and index the paired
rows by \(r\), with the pivots indexed by \(1,\ldots,t\). This gives
\[
               B_r(j_i)=(-1)^{\mathbf1_{r=i}}A_r(c_i)
                   \quad(1\le i\le t).                       \tag{2}
\]

Add the row \([x_i,y_i]\) obtained from \(A_i,B_i\) by flipping
\(c_i\) in the first half and \(S\setminus\{j_i\}\) in the second.
Against native row \(i\) the two half scores are \(a-2=b-2(|S|-1)\).
For \(r\ne i\) they are
\[
       A_r x_i^{\mathsf T}=-2A_r(c_i)A_i(c_i),\qquad
       B_r y_i^{\mathsf T}= 2B_r(j_i)B_i(j_i).
\]
The second equality uses (1), and (2) equates the two scores. Thus the
new row is orthogonal to \([A_r,-B_r]\). For distinct added rows \(i,l\),
the common \(S\)-flip cancels from their suffix product. Their full
inner product is therefore
\[
 -2\sum_{u\in\{i,l\}}
       [A_i(c_u)A_l(c_u)+B_i(j_u)B_l(j_u)]=0 .
\]
At each of these two coordinates exactly one factor changes sign
under (2). This checks all pairs in the enlarged frame.

In both constructions each head is one flip from its pivot. Each
suffix is \(d/2+1\) flips from its pivot. These distances are positive
and less than half the respective source widths. Distinct source
rows are half a width apart, even after changing their signs. This
proves the assertion about both halves.

Independent random row signs behave differently for these one-flip
heads. For a fixed pairing and candidate \([x,y]\), a head one flip
from a source row has a nonzero score on every source row. Equality
of the two half scores therefore either fails or fixes every relative
row sign. The probability of a match is at most \(2^{-a}\). Even allowing
all such heads and all suffixes within \(o(n)\) flips of any signed
source row gives only \(2^{o(n)}\) candidates. The construction chooses
the row signs jointly. Extending these prescribed rows to a square,
or proving the uniform pair-failure estimate for a full sign square,
remains open. [Joint score conditions for a full extension](sign_row_histograms.md)

## Polynomially many added rows in both congruence classes

At the same split \(2n^{9/10}\le d<4n^{9/10}\), one can add
\(\gg n^{1/40}\) mutually orthogonal sign rows for **every** sufficiently
large \(4\mid n\). We give the construction for \(n\equiv4\pmod8\).
It uses one common column of each source. A separate correction for
each pair of pivots compensates for the parity of the flip count.

Put \(T=b/L+b/K\) and take \(t=\lfloor d/(4T)\rfloor\).
Use distinct first and distinct second coordinate labels for the \(t\)
pivots, and reserve one additional label in each of these two factors.
There are enough labels since \(t=o(\min(L,K))\). For the nonpivots
exclude every row with a pivot or reserved label in either factor.
This removes at most \((t+1)T\le d/2\) labels for large \(n\). Thus
any \(t\) rows of \(A\) may be assigned to the pivots, and all other
rows of \(A\) assigned to distinct eligible rows of \(H\).

We will choose \(S\) as a union of disjoint whole fibers with
\(|S|=d/2+2\). Reserve first a whole \(L\)-fiber for \(S\) and fix a
marker \(j_0\) in it. Fix a column \(c\) of \(A\). Orient all \(A_r\)
so \(A_r(c)=1\), and orient the paired \(B_r\) so \(B_r(j_0)=-1\) at
the pivots and \(+1\) at every other row. The initial suffix mask is
\(M=S\setminus\{j_0\}\). By (1), for a pivot \(i\) its overlap
\(\sum_{j\in M}B_i(j)B_r(j)\) is \(+1\) at every nonpivot and
\(-1\) at every other pivot. We need \(+1\) at all of them, since
every head will be flipped once at \(c\).

**A pair of correction sets.** For each ordered pair of distinct pivots
\(i,l\), reserve two private sets \(O_{il},I_{il}\), each made of halves
of whole fibers. The full supporting fibers of \(I_{il}\) will belong
to \(S\), and those of \(O_{il}\) will lie outside \(S\). All supporting
fibers are mutually disjoint and avoid the marker fiber. Write
\(h_{ir}(J)=\sum_{j\in J} B_i(j)B_r(j)\). We require
\[
 \begin{split}
 |O_{il}|&=|I_{il}|,\\
 (h_{il}(O_{il}),h_{il}(I_{il}))
   &=\begin{cases}(2,0), &i<l,\\ (0,-2), &i>l,\end{cases}\\
 h_{ir}(O_{il})&=h_{ir}(I_{il})=0\qquad(r\ne i,l\text{ retained}).
 \end{split}\tag{3}
\]

To build the sets, take a factor \(F\) of width \(w=L\) or \(K\). Let
\(u\) denote the label of pivot \(i\) in this factor, and \(v\ne u\)
another factor label. In a full \(w\)-fiber take those coordinates
\(y\) for which \(F_u(y)F_v(y)=\sigma\), where \(\sigma=\pm1\).
There are \(w/2\) such coordinates. For any label \(u'\),
\[
 \sum_{y:F_u(y)F_v(y)=\sigma}F_u(y)F_{u'}(y)
       =\frac{w}{2}\bigl(\mathbf1_{u'=u}
                         +\sigma\mathbf1_{u'=v}\bigr).           \tag{4}
\]
This follows by inserting the indicator \((1+\sigma F_uF_v)/2\).
The other two tensor factors and the chosen row signs multiply (4)
by a single sign on that fiber. With \(v\) set to the label of pivot
\(l\), only pivot \(l\) among the other retained rows can contribute,
and its signed contribution can be either \(+w/2\) or \(-w/2\).
With \(v\) set to the reserved label, every other retained row gives zero.

Choose integers \(e,f\) with \(eL/4+fK/4=1\), \(0\le e<K/4\),
\(|f|\le L/4\). They exist by \(\gcd(L/4,K/4)=1\).
Take \(e\) half-fibers of width \(L\) and \(|f|\) of width \(K\)
with pivot \(l\) as the second label. Choose the signs in (4) to
obtain either \(2=eL/2+fK/2\) or \(-2\), as required. Take a second
set of the same sizes using reserved labels. Putting the two sets
outside or inside as specified in (3) proves all three requirements.

**Space for the sets.** Each ordered pair needs at most \(2e\) full
\(L\)-fibers and \(2|f|\) full \(K\)-fibers. They occupy at most \(LK\)
columns in total. Four private third-coordinate slices suffice per
pair, one for each choice of factor and side of \(S\). A slice has
room for \(K\) full \(L\)-fibers or \(L\) full \(K\)-fibers.
Thus the reserved slices, including the marker slice, cover at most
\((4t(t-1)+1)LK=O(n^{3/10})=o(d)\) columns. The size already required
inside \(S\) is divisible by four and is \(o(d)\). The remaining
size to reach \(d/2+2\) is divisible by four and much larger than
\(LK\). Fill it with ordinary full fibers in fresh slices by the
congruence argument preceding (1). They occupy at most
\((d/2+2)/(LK)+2\) further slices, which fit since \(d=o(b)\).
Consequently (1) holds for the completed \(S\).

**Orthogonality.** For each pivot \(i\), set
\[
       U_i=\bigcup_{l\ne i}(O_{il}\cup I_{il}),\qquad
       M_i=M\mathbin{\triangle} U_i ,
\]
where the union runs over the other pivots. The two sets in (3) have
equal size, so \(|M_i|=|M|=d/2+1\). Flip \(c\) in \(A_i\) and \(M_i\)
in \(B_i\) to obtain \(x_i,y_i\). The two scores against native row
\(i\) are \(a-2=b-2|M_i|\). On a nonpivot \(r\) the overlap
\(h_{ir}(M_i)\) stays \(+1\). On another pivot \(l\), the change is
\(h_{il}(O_{il})-h_{il}(I_{il})=2\), so the overlap becomes \(+1\)
there as well. In either case the two scores are \(-2\). Hence every
added row is orthogonal to all the native rows.

For two distinct added rows \(i,l\), the heads remain orthogonal
because they have the same column flip. Their suffix masks differ
on \(U_i\cup U_l\), since the common \(M\) cancels and the private
sets are disjoint. The only contributions to \(h_{il}(U_i\cup U_l)\)
come from the two ordered pairs \((i,l),(l,i)\), by the last line of
(3). The two **sums** of the inside and outside overlaps in (3) are
\(+2\) and \(-2\), so the suffixes are orthogonal as well. Each half
has the same positive distance from its pivot as before. This gives
the claimed polynomial number of genuine extensions.

The exponent also admits a tradeoff with the size of the join. For
each fixed \(0<\eta<13/60\), every sufficiently large \(4\mid n\) has
a join with \(d\asymp n/\log n\) and at least \(n^{13/60-\eta}\) extra
rows. Take \(D=n/\log n\) in the source argument and choose
\(L,K\asymp n^\alpha\) by the same formulas, with
\(\alpha=13/60-\eta/2\).

For this choice use the smooth-modulus clause of Corollary 1.4 of
Chen, Gupta and Li. Write \(x\asymp n\) for the *lower* endpoint of
the prime interval and \(H=D/h\asymp n/\log n\) for its length.
The modulus is \(q=n^{13/30-\eta+o(1)}\) with radical six. Take
\(\epsilon=\eta/4\). Then \(H/\varphi(q)\ge x^{17/30+\epsilon}\)
and the largest prime divisor of \(q\) is at most
\(x^{13/30-\epsilon/2}/q\). Their zero-free-region hypothesis holds
here by Iwaniec's bound (3.1) in Thorner and Zaman. For this fixed
radical and large \(q\) there is no exceptional zero, as shown
immediately below their Corollary 3.1. At the required heights
\(T=x^{\epsilon/3}(x/H)^{1+o(1)}\), the zero-free width times
\(\log x\) is at least a constant times
\((\log x)^{1/4}/(\log\log x)^{3/4}\). Hence the von Mangoldt
weight in the required reduced class is \((1+o(1))H/\varphi(q)\).
All proper prime powers together contribute \(O(\sqrt n\log^2 n)\),
leaving a prime in the interval.
[Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1) ·
[Thorner and Zaman, Section 3.1](https://arxiv.org/pdf/2108.10878#page=6)

Take
\(t=\lfloor d/(4T)\rfloor\asymp n^\alpha/\log n\). The exclusion of
row labels still costs at most \(d/2\). The reserved slices use at
most \(O(t^2LK)=O(n^{4\alpha}/\log^2 n)=o(d)\) columns, and
\(LK=o(d)\) permits the same final fill. These parameter choices give
a growing extension of an explicitly chosen frame. The number of
rows still falls short of \(n/2\) in both bounds.
