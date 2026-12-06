# The entrywise accuracy needed to recover Hadamard signs

Let \(4\mid n\), \(YY^{\mathsf T}=nI\), and measure the largest
entrywise error in the unnormalized matrix by
\[
             \varepsilon=\max_{i,j}\bigl||Y_{ij}|-1\bigr|.
\]
Write \(R\) for its nearest signs. For every fixed \(c<2\), at all
sufficiently large admissible orders, \(\varepsilon\le c/n\)
forces \(R\) to be Hadamard. There are symmetric trace-zero
examples with \(\varepsilon=2/n\) for which one sign is wrong.
Allowing two sign changes gives the following stronger conclusion:
for every fixed \(\eta>0\), recovery is guaranteed at large \(n\) if
\[
             \varepsilon\le \frac2n+\frac{6-\eta}{n^2}.          \tag{1}
\]
There are symmetric trace-zero examples with error
\(2/n+6/n^2+O(n^{-3})\) whose sign matrices require at least \(n\)
changed entries. Thus the first two coefficients in (1) are sharp
for a guarantee of bounded repair. None of these examples presumes
that an unresolved order lacks a Hadamard matrix.

Jaming and Matolcsi's Proposition 2.1 guarantees exact rounding at
even orders when the squared moduli of the unnormalized entries differ
from one by less than \(2/n\). This gives leading constant one in the
amplitude \(\varepsilon\) used here. Their comparison of two rows
also supplies the first estimate below. Our second estimate uses the
whole set of rows of the opposite parity. [Jaming and Matolcsi,
*On the existence of flat orthogonal matrices*](https://arxiv.org/pdf/1505.03668#page=3)

## Exact signs below the leading constant

Assume \(\varepsilon<1\). In two orthogonal real rows, the sum of the
products of absolute values on the agreeing signs equals the sum on
the disagreeing signs. Each product lies between
\((1-\varepsilon)^2\) and \((1+\varepsilon)^2\). Solving the two
resulting inequalities gives
\[
          |\langle R_i,R_j\rangle|
                 \le\frac{2n\varepsilon}{1+\varepsilon^2}.
\]
If \(n\varepsilon<2\), the off-diagonal sign products are \(0,\pm2\).
At \(4\mid n\), the dot is two modulo four exactly when the two sign
rows have different parities of their numbers of negative entries.
Hence the graph of failures is complete bipartite between the two
parity classes. A failure supplies a row with at least \(d=n/2\)
nonorthogonal partners.

Put \(E=R-Y\). The identity \(RR^{\mathsf T}-nI=EY^{\mathsf T}+RE^{\mathsf T}\)
has \(|(RE^{\mathsf T})_{ij}|\le n\varepsilon\), while
\(\|(EY^{\mathsf T})_{i,*}\|_2=\sqrt n\,\|E_{i,*}\|_2\le n\varepsilon\).
Summing the squared discrepancies on the failed partners gives
\(\sqrt d(2-n\varepsilon)\le n\varepsilon\). Thus at *every* order
under discussion
\[
      \varepsilon<\frac{2}{n(1+\sqrt{2/n})}
          \quad\Longrightarrow\quad RR^{\mathsf T}=nI.           \tag{2}
\]

For sharpness take a normalized symmetric trace-zero Hadamard matrix
\(H=\left(\begin{smallmatrix}1&\mathbf1^{\mathsf T}\\\mathbf1&K\end{smallmatrix}\right)\).
The symmetric Sylvester matrices give infinitely many such orders.
Set \(z=-1+2/n\) and \(t=\sqrt{1+4/n^2}\). Then
\[
       Y=\begin{pmatrix}
           z&t\mathbf1^{\mathsf T}\\
           t\mathbf1&K+(2/n)J
         \end{pmatrix}
\]
satisfies \(Y^2=nI\). Indeed \(K\mathbf1=-\mathbf1\),
\(K^2=nI-J\), and \(z-1+(n-1)2/n=0\) cancels the cross block.
The first row has
squared norm \(z^2+(n-1)t^2=n\), and the coefficient of \(J\)
in the bottom Gram is \(t^2-1-4/n+4(n-1)/n^2=0\).
Its trace equals that of \(H\). The error is exactly \(2/n\), and
rounding reverses just the top-left sign of \(H\).

## Recovering at most two signs

For fixed \(\eta>0\), suppose (1) holds. The two-row estimate excludes
dots of magnitude six or more for all sufficiently large \(n\).
To exclude four, negate one of the two rows if necessary and suppose
their rounded dot is four. There are \(a=(n+4)/2\) agreements and
\(d=(n-4)/2\) disagreements, on sets \(A,D\). At each coordinate
write \(u=(|Y_{ik}|+|Y_{jk}|)/2\), \(v=(|Y_{ik}|-|Y_{jk}|)/2\).
Adding and subtracting row norm and orthogonality identities gives
\[
       \sum_Du^2+\sum_Av^2=n/2,\qquad
       \sum_Au^2+\sum_Dv^2=n/2 .
\]
Since \(|v|\le\varepsilon\) and \(|v|\le u-(1-\varepsilon)\),
Cauchy–Schwarz on \(A\) yields the necessary condition
\[
       n/2\le d(1+\varepsilon)^2+
        \varepsilon\left(\sqrt{an/2}-a(1-\varepsilon)\right).     \tag{3}
\]
It suffices to insert the upper bound for \(\varepsilon\) from (1):
each bound used here holds with that radius as well. At
\(\varepsilon=2/n+b/n^2\) with fixed \(b\), the quantity in parentheses
is \(O(1/n)\), and \(d(1+\varepsilon)^2=n/2+(b-6)/n+O(n^{-2})\).
Thus (3) fails for \(b=6-\eta\).

All sign dots are again \(0,\pm2\). If the smaller parity class has
size \(s\), the exact Gram energy is
\(F=\|RR^{\mathsf T}-nI\|_F^2=8s(n-s)\). On the other hand
\[
   \sqrt F\le2\sqrt n\,\|E\|_F+\|E\|_F^2,\qquad
             \|E\|_F\le n\varepsilon .
\]
Thus \(F\le(16+o(1))n\), whereas \(s\ge3\) gives
\(F\ge24(n-3)\). We have \(s\le2\) and \(F<16n\). The integer
Gram classification for \(n\ge64\) supplies a Hadamard matrix \(H\)
after at most two changes. [Two-entry repair](signed_gram_threshold.md#recovering-the-two-entries-at-the-next-energy)

If \(Y\) is symmetric then so is \(H\). Indeed two different Hadamard
matrices differ in at least \(n\) entries. If exactly \(k\) rows differ,
each changed row difference belongs to the complement of the common
rows. Its projector has diagonal \(k/n\). Since the nonzero entries of
a row difference have magnitude two, its support has size at least
\(n/k\). Summing proves the claim. Both \(H\) and \(H^{\mathsf T}\)
are within two entries of the same symmetric \(R\), so they coincide.
Also \(\|Y-H\|_{\rm op}\le n\varepsilon+2\sqrt2<2\sqrt n\) for
large \(n\). Their symmetric involutions have the same inertia: unequal
positive dimensions would give a common unit vector with eigenvalue
\(+\sqrt n\) for one and \(-\sqrt n\) for the other. In particular the
repair stays in the trace-zero orbit when \(Y\) starts there.

## A symmetric local maximum with \(n\) compulsory changes

Use the explicit \(8\)-square signs \(A,H_0\) and exchange matching
\(R_0=J_2\otimes I_4\), with \(J_2=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\),
from the [matched-Gram construction](theta_determinant_gap.md#sharp-examples-in-the-finite-field-source).
They satisfy \(AA^{\mathsf T}=8I+4R_0\),
\(H_0H_0^{\mathsf T}=8I\), and \(AH_0^{\mathsf T}=H_0A^{\mathsf T}\).
On both matrices take columns in the zero-based order
\((2,3,4,5,6,7,0,1)\) and apply column signs
\((1,1,-1,-1,1,1,-1,-1)\). Direct multiplication gives symmetric
sign matrices \(U,V\), respectively. The three displayed identities
then read \(U^2=8I+4R_0,\ V^2=8I,\ UV=VU\).

Take a prime \(p\equiv3\bmod4\), let \(q=p+1\) and \(n=8q\).
On \(\{\infty\}\cup\mathbb F_p\) take the skew conference matrix
\(K\) with \(K_{\infty,x}=1,\ K_{x,\infty}=-1,\ K_{xy}=\chi(y-x)\)
and \(K_{\infty,\infty}=0\), where \(\chi\) is the quadratic character
extended by zero. The character autocorrelation is \(-1\) at every
nonzero displacement, giving \(K^2=-(q-1)I\). Let \(P\) act by
\(x\mapsto-x\) on the field sites and by a minus sign at \(\infty\).
Then \(P=P^{\mathsf T}=P^{-1}\) and \(PKP=-K\). Consequently \(KP\)
is symmetric, \((KP)^2=(q-1)I\), and it anticommutes with \(P\).
These two outer matrices have disjoint supports covering the square.
It follows that
\[
      S=P\otimes U+(KP)\otimes V,\qquad
      S^2=nI+4L,\qquad L=I_q\otimes R_0
\]
is a symmetric sign matrix whose only failed pairs are a matching
with product four. On each joint eigenline of \(U,V\) the corresponding
outer matrix is \(uP+vKP\). It has trace zero since both \(P\) and
\(KP\) do, and its square is \((u^2+(q-1)v^2)I>0\). Thus \(S\)
has equally many positive and negative eigenvalues.

Set \(Y=\sqrt n\,S(S^2)^{-1/2}\). Then \(Y^2=nI\) and
\(\operatorname{tr}Y=0\). Since \(L^2=I\) and \(SL\) is again a
sign matrix, each entry of \(Y\) is the corresponding sign of \(S\)
times one of \((1+4/n)^{-1/2}\) and \((1-4/n)^{-1/2}\).
Both values occur: matched columns have dot four and therefore have
both agreements and disagreements for \(n>4\). In particular
\[
     \varepsilon=(1-4/n)^{-1/2}-1
              =2/n+6/n^2+O(n^{-3}).
\]
Each matched row pair needs at least two of its entries changed to
remove a dot of four. Each cell belongs to exactly one of the \(n/2\)
row pairs, so every repair changes at least \(n\) cells. These donor
orders do have symmetric Hadamard matrices: replacing \(U\) by \(V\)
gives \((P+KP)\otimes V\).

This \(Y\) is also a strict local maximum of the sum of absolute
entries on \(\sqrt n\,O(n)\), hence on the symmetric trace-zero orbit.
Indeed near \(Y\) the signs are \(S\), so the objective equals
\(\operatorname{tr}(S^{\mathsf T}Z)\). The invertible \(S\) has a
unique maximizing orthogonal polar factor, attained at \(Z=Y\).
This is the positive-polar criterion for an almost Hadamard matrix
of Banica, Nechita and Życzkowski. The construction here controls its
entrywise distance and its repair cost simultaneously. [Banica,
Nechita and Życzkowski, *Almost Hadamard matrices*](https://arxiv.org/abs/1202.2025)

The [all-order symmetric approximation](symmetric_ternary_frames.md#approximating-all-the-entries-at-a-prescribed-order)
has entrywise error \(n^{-1/2+o(1)}\). For that specific construction
the rounding is the deficient donor crop. A proof of existence using
only the error would need control at the smaller scale above. The
local maxima show why optimizing the sum of absolute entries needs
an additional argument to reach the Hadamard value.

## Sharpness after imposing a balanced Gram defect

Suppose \(Z\) is symmetric, its Gram defect \(G=Z^2-nI\) has entries
divisible by four, and \(G\mathbf1=0\) after a simultaneous sign
change on rows and columns. The corresponding sufficient entrywise
radius increases to \(c/n\) for every fixed \(c<4\) at large \(n\).
The constant four is sharp even with an invariant orthogonal bank of
\(n/4\) sign columns and a symmetric trace-zero integral action on it.
[Stopping bound after panel repair](symmetric_panel_repair.md#a-larger-entrywise-stopping-radius-after-panel-repair)

Here is a finite seed for the assertion. Let \(V\) be the standard
symmetric Walsh matrix of order eight, \(V_{ij}=(-1)^{|i\mathbin{\&}j|}\),
where the exponent counts common set bits. Specify the positive entries
in the eight rows of \(U\) by the hexadecimal masks
\[
                1e,\quad55,\quad87,\quad99,\quad7b,\quad30,\quad12,\quad0c ,
\]
with bit zero naming column zero. The matrices \(U,V\) are symmetric
and commute. Write \(G_0=U^2-8I\). Its nonzero upper-triangular
entries, divided by four, are \(+1\) on pairs \(06,07,56\) and
\(-1\) on pairs \(24,25,47\). They form a six-cycle. The matrices
\(G_0U,G_0V\) have entries \(0,\pm8\), with all three values present.
All these identities use only integer multiplication of the displayed
seed. The four-dimensional kernel of \(G_0\) consists exactly of the
vectors
\[
               (a,b,c,d,a,-a,c,-c).
\]
In particular sign vectors span it. On this kernel \(U=V\), as can be
checked on the four coordinate vectors of this parametrization.

Use the same outer \(P,K,q\) as above and again set \(n=8q\). Now
\[
    Z=P\otimes U+KP\otimes V,\qquad G=I_q\otimes G_0 .
\]
Indeed the cross terms cancel and \(V^2=8I\). Each joint eigenline of
\(U,V\) again gives a trace-zero outer block \(uP+vKP\) whose square
is positive definite. The polar \(Y=\sqrt n\, Z(Z^2)^{-1/2}\) is
symmetric, trace zero, and satisfies \(Y^2=nI\). Since the inner
blocks have fixed size, the expansion of \((I+G/n)^{-1/2}\) gives
entry by entry, with an absolute uniform remainder,
\[
        Y=Z-\frac{ZG}{2n}+O(n^{-2}).
\]
For example the absolute row sums of \(G_0\) are bounded by eight,
so every entry of \(ZG^k\) has magnitude at most \(8^k\).
The disjoint outer supports ensure that the largest entry of
\(|ZG|\) is exactly eight. Hence
\(\|Y-Z\|_{\max}=4/n+O(n^{-2})\), and \(Z\) is its nearest signing
for large \(n\). As above \(Y\) strictly locally maximizes the sum
of absolute entries, and replacing the inner \(U\) by \(V\) gives
a symmetric Hadamard matrix at this donor order.

The kernel of \(G\) has dimension \(4q=n/2\), is invariant under \(Z\),
and is spanned by signs. There is also a smaller explicit *orthogonal*
sign bank with exact prescribed action. Set \(C=P+KP\) and take
\[
       x=(1,1,1,1,1,-1,1,-1)^{\mathsf T},\qquad
       y=(1,1,-1,-1,1,-1,-1,1)^{\mathsf T},\qquad T=[x\ \ y].
\]
Directly \(T^{\mathsf T}T=8I_2\) and
\(UT=VT=T(2H_2)\), where \(H_2=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\).
Consequently \(B=C\otimes T\) has \(n/4\) columns,
and \(W=C\otimes(2H_2)\) satisfies
\[
 B^{\mathsf T}B=nI,\qquad ZB=BW,\qquad W=W^{\mathsf T},
 \qquad W^2=nI,\qquad \operatorname{tr}W=0 .
\]
All entries of \(W\) equal two modulo four, so all coordinates of
\(We\) are equal modulo four for every sign vector \(e\).
Conjugate \(Z,Y\) by the diagonal signs of the first column of \(B\)
and apply those signs to the rows of \(B\). Its first column now
equals \(\mathbf1\), giving \(G\mathbf1=0\) in this gauge.
The all-order panel construction also prescribes the type frequencies
of a much narrower bank. This example establishes sharpness for the
divisibility, balance, and invariant-bank hypotheses just verified.

The graph of actual failed row pairs consists of \(q\) disjoint
six-cycles and \(2q\) isolated vertices. A uniformly chosen unordered
pair therefore fails with probability \(6q/\binom n2=3/[2(n-1)]\);
the column probability is identical. Three disjoint edges per cycle
have dot of magnitude four, and each needs at least two changed
entries among its own rows. Thus at least \(6q=3n/4\) sign changes
are needed to reach any Hadamard matrix.
[Exact checks of the two families and their sign banks](../tests/test_entrywise_orthogonal_rounding.py)

## Sharp constants for two-sided flatness

For any positive integer \(n\), let
\[
 \Delta_n=\min_{YY^{\mathsf T}=nI}\ \max_{i,j}\bigl||Y_{ij}|-1\bigr|
 \qquad (Y\in\mathbb R^{n\times n}).
\]
Then
\[
 \liminf_{\substack{n\to\infty\\ n\ {\rm odd}}}\sqrt n\,\Delta_n
       =\sqrt2-1,\qquad
 \liminf_{\substack{n\to\infty\\ n\equiv2\pmod4}}\sqrt n\,\Delta_n
       =2-\sqrt2 .
\]
These constants bound departures of the entry magnitudes on both sides
of one. The first is attained asymptotically along orders \(1\bmod4\).
Jaming and Matolcsi introduced this flatness parameter and used sign
rounding to obtain a lower bound of order \(1/n\) at these widths.
[Jaming and Matolcsi, definition (4) and Proposition 2.1](https://math.bme.hu/~matolcsi/45onflatorthogonalmatrices.pdf#page=2)

Choose a minimizer \(Y\), which exists by compactness, and round it to
signs \(R\), breaking ties arbitrarily. On any set of \(k\) rows write
\(R_k=Y_k+E_k\). We have \(\|Y_k\|_{\rm op}=\sqrt n\) and
\(\|E_k\|_F\le\sqrt{kn}\,\Delta_n\). Expanding the Gram gives
\[
 \|R_kR_k^{\mathsf T}-nI_k\|_F
 \le 2\sqrt n\,\|E_k\|_F+\|E_k\|_F^2 .
\]
Put \(t=\sqrt n\,\Delta_n\). At odd \(n\), take all \(n\) rows.
Every off-diagonal dot product is odd, so
\(\sqrt{1-1/n}\le 2t+t^2\). At \(n\equiv2\pmod4\), take the \(k\ge n/2\)
rows in the larger of the two classes given by the product of the
entries in a row. Within this class Hamming distances are even, so
off-diagonal dot products are \(2\bmod4\). Consequently
\[
  2\sqrt{1-1/k}\le 2\sqrt{n/k}\,t+t^2\le2\sqrt2\,t+t^2 .
\]
Solving the two limiting quadratic inequalities gives the stated lower
bounds.

For the matching examples let \(q\) be an odd prime power and
\(n=2q^2+2q+1\). Brouwer's symmetric design has block size \(q^2\)
and pair multiplicity \(q(q-1)/2\). If \(D\) is its incidence matrix
and \(B=J-2D\), the design equations give
\[
 BB^{\mathsf T}=(n-1)I+J,\qquad
 B\mathbf1=B^{\mathsf T}\mathbf1=b\mathbf1,\qquad b=2q+1=\sqrt{2n-1}.
\]
[Brouwer, *An infinite series of symmetric designs*, with \(h=2\)](https://ir.cwi.nl/pub/6553/6553D.pdf#page=3)

Set \(\alpha=\sqrt{n/(n-1)}\), \(\beta=(\alpha b-\sqrt n)/n\), and
\(Y=\alpha B-\beta J\). On the constant vectors \(Y\) acts by
\(\sqrt n\). On their orthogonal complement it acts by \(\alpha B\),
whose singular values there are all \(\sqrt n\). Thus
\(YY^{\mathsf T}=nI\), and comparison with \(B\) gives
\[
 \Delta_n\le\alpha-1+\beta
          =(\sqrt2-1)n^{-1/2}+O(n^{-1}).
\]
Tensoring \(Y\) with the order-two sign Hadamard gives a matrix of order
\(2n\) with the same entry magnitudes and Gram \(2nI\). Multiplying the
last bound by \(\sqrt{2n}\) gives the second constant on this doubled
sequence.
