# A rational completion with a mixed kernel in the cubic conference construction

For every sufficiently large multiple of four \(n\), one can retain the
cubic construction's literal off-diagonal conference tiles and its entire
action on fibre contrasts in a rational matrix \(Y\) with
\(YY^{\mathsf T}=nI\). The construction changes the diagonal tiles and
uses rational entries in the border. On the fibre constants the native
square \(L\) has exactly \(h\) singular values equal to \(\sqrt n\), with
\(h\) strictly larger than the deficiency \(d\) needed to attach the
border. The corresponding rational subspace has no nonzero vector
supported on a single conference site. The compressed matrix and both
required border Gram matrices have entries in \(\mathbb Z[1/2]\).
Each required border Gram has diagonal \(\ell\), the length of a sign
border row. With a second choice of local contrasts, the whole completed
square has only powers of two in its denominators, including the borders
and their common corner. At most \(O(n^{5/3}(\log n)^4)\) entries lie
outside the conference tiles. [Cubic tiles and the sign-completion equations](exact_bulk_cubic_balance.md)

## Choosing widths with room for integral packets

Let \(x=n^{1/3}\), take a power of four \(K\in[64x,256x]\), and let \(v\)
be the least power of two above \((\log n)^8\). We use the integer widths
of the [one-sided reciprocal-width lemma](reciprocal_paley_product_tuning.md#a-one-sided-shrinking-window),
with two changes to its prime selection. The prime interval will be
slightly wider, and we prescribe a second fractional part. Write
\[
 g=mK,\quad T=t-1,\quad d=tg-n,\quad \ell=g-d,\quad
 h=Dm\left\lceil d/(Dm)\right\rceil,\quad e=h-d.
\]
We use the fixed packet dimension \(D=512\). The choices give
\(m\asymp x\sqrt v,\ t\asymp x/\sqrt v,\ d\sim g/v\)
and
\[
                      3\le e\le d^2/(2n).                 \tag{1}
\]
In particular \(q=h/m\) is a positive multiple of \(D\) and \(2q<K\).
The original cubic coefficients have the required small weights since
\(u/K=o(1)\) and \(b/K=O(v^{-1/2})\).

Here are the details of the simultaneous choice. Use the symmetric
dyadic grid \(Q=x^{o(1)}\) of the width lemma. Put
\(P=(vn/K)^{1/4}\), \(\eta=P^{-1/1000}\), \(N=\eta P\), and choose
independent primes \(p,r\equiv3\pmod4\) in
\([(1-2\eta)P,(1-\eta)P]\). There are
\(L_*\sim N/(2\log P)\) such primes by the fixed-modulus short-interval
prime number theorem used in the width lemma. Set
\[
 m=(p+1)(r+1),\quad z=n/(KQ),\quad
 Y_1=\{z/(m-1)\},\quad Y_2=\{n/(Dm)\}.
\]
We claim that with probability \((1+o(1))\delta\omega/2\) the two variables
belong to \([\delta/2,\delta)\) and \([\omega,2\omega)\), respectively, where
\(\delta=\eta/(10vQ)\) and \(\omega=c v^{-3/2}\) for a sufficiently
small absolute constant \(c>0\).
[Thorner and Zaman, Theorem 1.1 and its fixed-modulus consequence](https://arxiv.org/pdf/2108.10878#page=3)

Let \(J=\lfloor P^{1/32}\rfloor\). For integer frequencies
\(|j|,|k|<J\), with \(k\ne0\), apply Cauchy–Schwarz in the first prime
and extend its outer sum to all integers in the prime interval, as in
the [two-prime estimate](reciprocal_paley_product_tuning.md#an-exponential-sum-over-the-two-primes).
The ordered pairs \((r,r')\) with \(\Delta=|r-r'|\le P^{1/2}\) contribute
\(O(P^{1/2}N/L_*^2)\) to the squared normalized exponential sum.
For the other pairs put \(M(s,r)=(s+1)(r+1)\). The inner phase is the
difference at \(r,r'\) of
\[
              jz/(M(s,r)-1)+kn/(DM(s,r)).
\]
Its fifth derivative in \(s\) has constant sign and magnitude
\(\asymp |k|n\Delta P^{-8}\). Indeed the mixed derivative
\(\partial_r\partial_s^5(1/M)\) equals
\(120(s+1)^{-6}(r+1)^{-2}\). For \(1/(M-1)\) the same derivative is
\(O(P^{-8})\), by differentiating \((M-1)^{-1}\). Also
\(|j|z=o(|k|n)\). These statements are uniform on the interval of
summation. Three applications of van der Corput differencing, with
\(H=\lfloor P^{1/8}\rfloor\), leave a second derivative of constant sign
and magnitude comparable to
\(h_1h_2h_3|k|n\Delta P^{-8}\) on each overlap,
\(1\le h_i<H\). Here \(n=P^{6+o(1)}\), so this magnitude lies between
\(P^{-3/2-o(1)}\) and \(P^{-19/32+o(1)}\). The second-derivative
estimate, divided by \(N\), is \(O(P^{-1/5})\). Each differencing
bounds the square of a normalized sum by \(O(H^{-1})\) plus at most a
constant times the maximum normalized shifted sum. The normalized
inner sum is therefore \(O(P^{-1/64})\). The outer Cauchy–Schwarz step
gives \(|\mathbb E \exp(2\pi i(jY_1+kY_2))|\le P^{-1/128+o(1)}\).

When \(k=0\) and \(j\ne0\), use one differencing with the same \(H\) and
the third derivative of the first phase. The remaining second derivative
has size \(\asymp h|j|z\Delta P^{-6}\) between \(P^{-3/2-o(1)}\) and
\(P^{-27/32+o(1)}\), since \(z=P^{4+o(1)}\).
This gives at least the same Fourier bound. To pass to the box, convolve
its coordinate intervals, each enlarged or shrunk by \(\xi=P^{-1/200}\)
at each end, with the two degree-\(J-1\) Fejér kernels. The Fourier error
is \(O(P^{-1/128+o(1)}(\log J)^2)=o(\delta\omega)\), by the interval
coefficient bound \(O(1/|j|)\) at nonzero frequencies. The total kernel
mass outside the \(\xi\)-square is \(O(1/(J\xi))=o(\delta\omega)\).
Both changed boxes have area \((1+o(1))\delta\omega/2\). Positivity gives
the upper and lower bounds as in the one-dimensional proof. Equal primes
have probability \(1/L_*=o(\delta\omega)\).

Choose a successful distinct pair and put \(t=Q\lfloor z/(m-1)\rfloor\).
The elementary final estimates in the width lemma give
\(t\asymp x/\sqrt v\), \(d/(g/v)=1+O(\eta)\), \(u/K=O(\eta)\), and
\(b<t/2\). They use only \(K\asymp x\) and the stated location of the
prime interval. For large \(n\), we have \(D\mid K\) and hence \(e=DmY_2\) exactly.
The ratio \(d^2/(mn)\asymp v^{-3/2}\) has an absolute positive lower
comparison constant, and \(m v^{-3/2}\to\infty\). Taking \(c\) small
proves (1).

## The rational local blocks

Write \(s^2=(m-1)K\), \(G=H_K/\sqrt K\), and let \(C\) be the skew
conference matrix of order \(m\). In the cubic template multiply on
the right by \(I_m\otimes G^{\mathsf T}\). The transformed matrix
is \(A+sJ_0\), where \(J_0=-C\otimes I_K/\sqrt{m-1}\) is orthogonal
and \(A\) is block diagonal in the conference sites. The transformation
is rational because \(K\) is a square.

There is a rational orthonormal basis in which each basis vector is flat
both before and after application of \(G^{\mathsf T}\). In fact the
[dyadic seed](dyadic_two_weight_seed.md#allocating-the-digits) makes
\(G=W_K D_1\), where \(W_K\) is the normalized Walsh matrix and \(D_1\) a
signed permutation. Multiply each row \(x\) of \(W_K\) by
\((-1)^{\sum_i x_{2i-1}x_{2i}}\). The normalized Walsh transform of
the resulting columns is flat: on each two-bit factor the four-term
quadratic character sum has absolute value two. The signed permutation
on the left of this transform preserves flatness. Choose the first \(q\)
vectors of this basis for \(U\), the next \(q\) for \(V\), and the rest
for \(D_0\). Use the same three mutually orthogonal spaces at every site.

Put \(b_*=s^2=(m-1)K\) and \(E=n-tb_*=QY_1 b_*\).
The first prime window gives \(E\asymp\eta b_*/v\), in particular
\(E\) is a positive integer with \(E=o(d)\). Choose a positive even
integer \(j\) nearest \(b_*/t\). We need two integer vectors of length
ten satisfying
\[
  \|w\|^2=j,\qquad \|y\|^2=E,\qquad 2y\cdot w=b_*-tj .
\]
Put \(u_*=\lfloor\sqrt j/2\rfloor\). Start \(w\) with \((u_*,1)\),
represent \(j-u_*^2-1\) with its next four squared coordinates, and set
its final four coordinates to zero. The integer \((b_*-tj)/2\) has
magnitude at most \(t/2\). Write it as \(u_*y_1+y_2\) by nearest-integer
division, so \(y_1^2+y_2^2=O(t^2/j+j)\). This is less than \(E\)
for large \(n\): \(j\asymp n^{1/3}v\), \(t\asymp n^{1/3}/\sqrt v\)
and \(E=n^{2/3-1/6000+o(1)}\). Put zeros in the next four coordinates
of \(y\) and fill its remaining norm on the final four by four squares.

Define \(M(z)=z_1I+\sum_{i=1}^9z_{i+1}J_i\) on the exterior algebra
of \(\mathbb R^9\), of dimension \(D\). Here \(J_i\) is left exterior
multiplication by the \(i\)-th unit vector minus its transpose in the
orthonormal subset basis. In that basis the \(J_i\) are integral signed
permutations, \(J_i^{\mathsf T}=-J_i\), \(J_i^2=-I\) and
\(J_iJ_j=-J_jJ_i\) for distinct indices. Hence
\(M(z)M(z)^{\mathsf T}=M(z)^{\mathsf T}M(z)=\|z\|^2I\).
Set \(x_*=y+Tw\). On each pair of active packets put \(M(x_*)\) from
\(V\) to \(U\) and \(M(y)^{\mathsf T}\) from \(U\) to \(V\). In the
transformed native Gram the diagonal blocks on these banks are
\((b_*+\|x_*\|^2)I\) and \((b_*+E)I\).
The off-diagonal block is, up to sign, the Kronecker product of
\(-\sqrt K C\) and \(M(x_*-y)\). Its squared Gram is
\(b_*\|x_*-y\|^2 I\). Thus the eigenvalues come in pairs from the
same two-dimensional characteristic polynomial. One root is \(n\), since
\[
  n-b_*-\|x_*\|^2=Tj,\qquad n-b_*-E=Tb_*,\qquad
                  \|x_*-y\|^2=T^2j .
\]
The second root is \(\lambda=E+b_*-Tj=E+O(t+j)=o(d)\).
The off-diagonal operator is a nonzero scalar times an isometry which
sends a nonzero vector at one site to every other site. For a top
vector its second bank component is determined by applying the
transpose off-diagonal operator to the first and dividing by \(Tb_*\).
The eigenspace therefore has dimension \(h\), is rational, and has
no nonzero vector supported at a single site. Interchanging the two
banks and transposing the packet symbols gives the same conclusions
for the column Gram.

With zero local coefficients on the reservoir, the missing trace is
\[
 R=nd+\ell^2-h(n+\lambda)-(g-2h)b_* .
\]
At \(h=d\) it is \(d^2+(g-2d)K-d\lambda=(1+o(1))d^2\), since
\(gK/d^2=O(v^2/m)=o(1)\). Passing to \(h=d+e\) subtracts
\(e(n+\lambda-2b_*)\le(1+o(1))en\). Thus \(R\asymp d^2\).
The required additional squared Frobenius norm per site is
\[
     A_0=R/m=K(n-T\ell-b_*)-q(\|x_*\|^2+E).
\]
It is an integer divisible by eight and is congruent to \((K-2q)E\)
modulo \(T\), because \(x_*\equiv y\pmod T\) and \(n=tb_*+E\).
Divide the remaining \(K-2q\) coordinates into eight-dimensional
packets. Choose integer weights in each, congruent to \(E\) modulo
\(T\), summing to \(A_0/8\). This is possible because \(T\) is odd:
the total has the right residue after division by eight. Take the
two adjacent choices in that residue class bracketing the mean
\(A_0/(K-2q)\asymp d^2/g\gg T\). Each chosen weight is positive and
differs from the mean by at most \(T\). For a weight \(b'\) take an
integral quaternion matrix \(U'\) of norm \(b'\). The symmetric dilation
with off-diagonal blocks \(U'\) and \({U'}^{\mathsf T}\) squares to
\(b'I_8\). The reservoir part of the native operator now has norm at
most \(s+O(\sqrt{d^2/g+T})=o(\sqrt n)\).

All local coefficients are integral in the packet basis. Modulo the odd
integer \(T\) the local operator is symmetric and squares to \(EI\):
on the two active banks \(M(x_*)\equiv M(y)\), and on the reservoir
each weight has the required residue. Since the conference operator
is skew, commutes with the common local operator and has squared Gram
\(b_*I\), both native Grams are \((E+b_*)I\equiv nI\pmod T\) in
packet coordinates. Both changes of local basis are orthogonal over
\(\mathbb Z[1/2]\); the congruences carry back to the physical constants.
Consequently \(L\) and the two required border Grams have entries in
\(\mathbb Z[1/2]\).

The local squared row lengths have weights \(\|x_*\|^2,E,b'\) on
their respective packets; for column lengths the two active banks
are interchanged. Both local Grams are diagonal in the two flat bases.
Consequently every physical row and column of a local block has the same
squared norm. The conference contribution is also constant and occupies
different sites. Since the full native squared Frobenius norm is now
\(nd+\ell^2\), each diagonal entry of either native Gram equals
\((nd+\ell^2)/g=n-T\ell\). Their deficits are positive semidefinite
of rank \(g-h=\ell-e\).

## Completing on the fibre constants

The rational Gram matrix \((nI-LL^{\mathsf T})/T\) factors as
\(B_LB_L^{\mathsf T}\) with \(B_L\) rational of size \(g\times\ell\).
Indeed its rank is \(\ell-e\), and three spare coordinates suffice.
After rational diagonalization realize the positive coefficients in
succession as squared lengths in the remaining orthogonal complement.
For a target coefficient \(b_0>0\) the form \(f(x)-b_0y^2\) is
indefinite of dimension at least five. Meyer's theorem supplies a
rational zero and positivity gives \(y\ne0\).
[Proof of the rational Gram factorization and reference](sign_core_orthogonal_completion.md#completing-the-square-over-the-rationals)

For the rational metric \(D_T=TI_g\oplus I_\ell\) the rows
\([L,TB_L]\) have Gram \(nTI_g\). The whole space admits a rational
similarity of multiplier \(n\). Take an integral quaternion multiplication
matrix \(W\) of norm \(n\) by four squares and repeat it on both parts,
whose dimensions are multiples of four. An isometry for \(D_T\) sends the
first \(g\) reference rows to the prescribed ones. One can match them
in succession by reflecting in the perpendicular to the difference
of two equal-length rows; this fixes every previously matched row and
uses rational coefficients. Consequently there are rational \(B_R,F\)
such that
\[
 M=\begin{pmatrix}L&TB_L\\ B_R^{\mathsf T}&F\end{pmatrix},
                 \qquad MD_T M^{\mathsf T}=nD_T .
\]
In orthonormal coordinates the two border factors become
\(\sqrt T B_L\) and \(\sqrt T B_R^{\mathsf T}\). The native row and column
Gram equations give every row of \(B_L,B_R\) squared norm \(\ell\).
The orthogonal action on the remaining fibre contrasts comes unchanged
from the cubic construction. To return to physical coordinates add
\((L-L_{\rm original})\otimes J_T/T\) to its native square,
repeat the sign-border formula with \(B_L,B_R\), and insert \(F\).
This proves the opening assertion. At most \(O(n^2/m+n\ell)\) entries
lie outside the retained literal conference tiles, or
\(O(n^{5/3}(\log n)^4)\) for the widths above.

For literal diagonal sign tiles the compressed coefficients must take
the specific values \(-P_0\) and \((T-2)Q_0\) on the two occupied masks
and \(\pm T\) elsewhere. The proof establishes the Gram congruences;
the local lift itself contains the divisor \(T\), and the individual
coefficient conditions remain open. An ordinary Hadamard matrix
would also require sign factors \(B_L,B_R\) and a sign corner \(F\).
[Integer replay of the two native Gram identities, congruences and trace](../tests/test_cubic_rational_kernel.py)

## A physical native square over the dyadic rationals

There is a second choice of diagonal tiles which makes the entire native
square of side \(Tg\) dyadic rational. It preserves every conference
sign tile and still has Gram \(nI\) on every fibre contrast. Here the
diagonal part of the action on those contrasts changes.

Keep the same active packets. In packet coordinates choose a common
symmetric integral matrix \(V_0\) with \(V_0^2=EI\). On the active
bank its two off-diagonal maps are \(M(y),M(y)^{\mathsf T}\).
We shall choose the reservoir so that the full local constant
operator \(A_{\rm loc}\) satisfies \(A_{\rm loc}\equiv V_0\pmod T\)
entry by entry, with the very same required trace \(A_0\) there.

Divide the reservoir into \(N_0=(K-2q)/64\) packets. The exterior
algebra on five generators gives a 32-dimensional integral matrix for
six squared coordinates, by the formula for \(M\) above. Its symmetric
dilation has dimension 64. For \(V_0\) take the dilation coming from
\(z=(1,0,z_3,\ldots,z_6)\) with the last four coordinates of squared
norm \(E-1\). Leave a packet unchanged or increase its zero coordinate
by \(T\), or change its first coordinate by \(+T\) or \(-T\).
The three changes have weight increments \(T^2,T^2+2T,T^2-2T\);
all preserve the entrywise residue modulo \(T\).

The needed total increase, divided by \(64T\), is the integer
\[
 H_0=\frac{A_0-(K-2q)E}{64T}
     =\frac{K(d-K)-q(b_*-j)}{64}.
\]
Here \(K\) and \(q\) are multiples of 64. Choose the integer \(a_0\)
nearest \(H_0/T\) with \(a_0\equiv H_0\pmod2\). Then
\(|(H_0-Ta_0)/2|\le T/2\). For large \(n\) we have
\(T/2\le a_0\le N_0\). To see the lower bound, put
\(k_0=K/n^{1/3}\in[64,256]\). The prime widths give, with uniform
relative errors tending to zero,
\[
 m\sim x\sqrt{v/k_0},\qquad T\sim x/\sqrt{k_0v},\qquad
             \frac{d^2}{m T^3}\sim k_0^3 .
\]
We have \(A_0\ge(1/2-o(1))d^2/m\) by (1), and
\((K-2q)E=o(d^2/m)\) since \(gE/d^2=O(v\eta)\).
Thus \(H_0/T^2\ge(1/2-o(1))k_0^3/64>1\).
For the upper bound, \(H_0/(TN_0)=O(d^2/(g T^2))
=O(k_0^{3/2}/\sqrt v)=o(1)\).
Activate \(a_0\) packets, of which \(|(H_0-Ta_0)/2|\) receive the
appropriate signed change in their first coordinate. Use the zero
coordinate for the other activations. The total local trace now
equals its target. The largest weight is at most \(E+T^2+2T=o(n)\),
so all reservoir singular values remain below \(\sqrt n\).

Use \(A_{\rm loc},V_0\) now in the common local physical basis before
the final right multiplication by \(G\). On a diagonal conference site
take the physical fibre tile
\[
       (V_0G)\otimes I_T+
        ((A_{\rm loc}-V_0)G/T)\otimes J_T .
\]
Every entry is dyadic rational. On the constants this gives
\(A_{\rm loc}G\), precisely as required in the preceding argument.
On a contrast eigenspace of the cubic Hadamard core with eigenvalue
\(\lambda=\pm\sqrt t\), rotating the local right coordinates gives
\(\lambda\sqrt K C\otimes I_K+I_m\otimes V_0\). The mixed Gram vanishes
by skew symmetry of \(C\), symmetry of \(V_0\), and commutation of the
separate tensor factors. Both Grams are
\((t b_*+E)I=nI\). Thus the whole native square has entries in
\(\mathbb Z[1/2]\), including the unchanged conference signs. The
rational completion of its compressed border works at the same order.
The argument gives rational entries for the attached borders and
corner and does not specify their denominators.

This choice of contrast action also rules out sign entries on every
diagonal tile. Its two levels differ by the corresponding entry of
\(V_0G\). If every entry were a sign, these differences would lie in
\(\{0,\pm2\}\); each row of \(V_0G\) would then have squared norm
at most \(4K\). Its actual squared norm is \(E\asymp\eta(m-1)K/v\gg K\).
The variant retaining the original two-weight contrast action has
different local levels and is outside this obstruction.

## Clearing the remaining odd denominators

In the variant just constructed, one can in fact choose **the entire
completion** over \(\mathbb Z[1/2]\). The following argument also works
for other rational orthogonal completions with a prescribed dyadic
corner.

Suppose a rational square \(Y\) satisfies \(YY^{\mathsf T}=nI\) for a
positive integer \(n\), its leading square has entries in
\(\mathbb Z[1/2]\), and at least five coordinates remain on each axis.
There are rational orthogonal changes on the two remaining sets of
coordinates, fixing the prescribed square, after which every entry of
\(Y\) belongs to \(\mathbb Z[1/2]\).

First fix an odd prime \(p\). Any finite collection in the standard
quadratic space over \(\mathbb Q_p\) with pairwise dot products in
\(\mathbb Z_p\) lies in a unimodular lattice. To see this, add a
sufficiently large \(p\)-power times the standard lattice to get a
full integral lattice, then enlarge it to a maximal integral lattice
\(L_p\). Every enlargement lies in the dual of the initial full lattice,
so the process terminates. In a diagonal basis over \(\mathbb Z_p\)
the coefficients of \(L_p\) have valuations zero or one: a basis
vector with valuation at least two could be divided by \(p\).
In the block with valuation one, divide its form by \(p\) and reduce
modulo \(p\). It must be anisotropic, since any primitive isotropic
class could again be divided by \(p\) to enlarge \(L_p\).
Its dimension is therefore at most two and is even by the ambient
determinant. If it were two, with coefficients \(pu,pv\), then
\(-uv\) would be a nonsquare modulo \(p\). The Hilbert symbol
\((pu,pv)_p=(-uv\mid p)\) would be \(-1\). Each coefficient of the
unimodular block contributes two cancelling mixed Hilbert symbols,
and symbols between units are one. This contradicts the Hasse
invariant \(+1\) of the standard space. Thus \(L_p\) is unimodular.
Over odd \(p\), a unimodular lattice with square determinant is
isometric to the standard lattice of the same dimension, by the
classification of forms over \(\mathbb F_p\) and lifting across powers
of \(p\).
[Local quadratic forms and Hilbert symbols, Serre, Chapters III and IV](https://doi.org/10.1007/978-1-4684-9884-4)

Write \(E_{\rm in},E_{\rm out}\) for the prescribed coordinate bases
on the two axes. In the input space begin with \(E_{\rm in}\) and
\(Y^{\mathsf T}E_{\rm out}\). Their cross pairings are entries of the
prescribed square. Pairings within the latter set are entries of \(nI\),
so a unimodular lattice \(L_{\rm in}\) contains both sets. In the output
space take \(E_{\rm out}\) and \(Y L_{\rm in}\). Pairings between them
are integral since \(Y^{\mathsf T} E_{\rm out}\subset L_{\rm in}\);
pairings within \(Y L_{\rm in}\) are \(n\) times integral pairings.
Extend their span to a unimodular \(L_{\rm out}\). In particular
\(Y L_{\rm in}\subset L_{\rm out}\), including when \(p\mid n\).
Each lattice splits off its prescribed coordinate lattice, since it
contains that lattice's orthonormal basis. The perpendicular tail is
unimodular in its own standard rational space, hence is locally
isometric to the standard tail. At all odd primes where \(Y\) is
already integral choose both whole lattices to be standard.

To make the tail isometries simultaneous over the rationals, on each
axis choose the standard tail lattice at 2 and the specified lattices
at the odd primes. Their intersection with the rational tail is a
full integral unimodular lattice of rank \(\ell\). Indeed, only
finitely many lattices differ from the standard one. Enclose them
between \(D_2\mathbb Z_p^\ell\) and \(D_2^{-1}\mathbb Z_p^\ell\)
using one positive integer \(D_2\); the Chinese remainder theorem
on this finite quotient shows that the intersection has the prescribed
localizations. Its Gram determinant is a unit at every prime and the
form is positive definite. Kneser's neighbor theorem in dimension at
least five connects this unimodular lattice by 2-neighbors to one
rationally isometric to the standard lattice. Consecutive 2-neighbors
have the same localization at every odd prime, since their intersection
has index two in each. The terminal isometry is therefore a single
rational rotation or reflection carrying all the chosen odd-prime
tails onto their standard lattices.
[Schulze-Pillot, Theorem 9.34](https://www.math.uni-sb.de/~ag-schulze/rsp_lecturenotes_quadraticforms.pdf#page=141)

Apply these two isometries to the input and output tails. The transformed
map preserves the standard integral lattices at every odd prime, so
all its rational entries are dyadic. Its native square stays fixed,
and a rotation among appended coordinates preserves the constancy of
each rectangular border on native fibres. This proves that both
borders and their common corner can be taken dyadic in the same square.
The proof places no bound on the power of two required to clear the
denominators.
