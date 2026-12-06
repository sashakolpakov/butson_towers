# A bordered sign matrix at \(4q\) when \(q\) is three modulo four

Let \(q=2h+1\equiv3\bmod4\) be a sufficiently large prime power.
There is a real sign matrix \(Y\) of order \(4q\) with at least
\(4h+8=2q+6\) squared singular values exactly \(4q\). It satisfies
\[
 \max_{i\ne j}\bigl\{|(YY^{\mathsf T})_{ij}|,\ |(Y^{\mathsf T}Y)_{ij}|\bigr\}
       =O(q^{1/4}\sqrt{\log q}),\qquad
 \|YY^{\mathsf T}-4qI\|_{\rm op}=O(q^{3/4}\sqrt{\log q}).
\]
The construction enforces the full equations at both real characters.
Its remaining error comes from a single correlation function on a cycle
of length \(h\). Exact vanishing of that function away from the identity
would give an ordinary Hadamard matrix.

## Splitting a pair of field sequences

Let \(R\) be the group of nonzero squares in \(\mathbb F_q\). It is cyclic
of odd order \(h\). Write \(\delta\) for its identity mass and \(J\) for
the all-one word. For a word \(w\), put \(w^*(x)=w(x^{-1})\) and
write \(N(w)=ww^*\) for its periodic autocorrelation, using convolution.
Products of values at a single site will be written out explicitly.
With \(\chi\) the quadratic character, extended by zero, put
\[
 P(x)=\chi(x-1),\quad B(x)=\chi(x+1),\quad F=P+\delta .
\]
Here \(B,F\) are binary, \(P^*=-P\), and
\[
 N(P)+N(B)=q\delta-2J,\qquad N(F)+N(B)=(q+1)\delta-2J .
\]
Indeed the two summands at \(t\in R\) combine into
\(\sum_{x\ne0}\chi((x-1)(tx-1))\), by writing nonsquares as negatives
of squares. The value is \(q-2\) for \(t=1\) and \(-2\) otherwise by
the quadratic character sum for two distinct roots. The skew identity
removes the cross terms when adding \(\delta\). In particular
\(\sum P=0,\ \sum F=1,\ |\sum B|=1\).

Choose a generator \(c\) of \(R\), set \(B'(x)=B(cx)\) and
\(L_\pm=(B\pm B')/2\). Their supports partition \(R\), and
\(N(L_+)+N(L_-)=N(B)\). Take the two quadruples
\[
 U=(P,0,L_+,L_-),\qquad V^0=(\delta,F,L_-,L_+).
\]
Their respective total autocorrelations are \(q\delta-2J\) and
\((q+2)\delta-2J\). At every site in each channel precisely one
of \(U_i,V_i^0\) is nonzero. Keep \(U\) and the first component
of \(V^0\) fixed. Any signing \(V\) of the other three supports gives
four binary words \(X_i(e,x)=U_i(x)+(-1)^eV_i(x)\) on \(C_2\times R\).
In the \(C_2\)-trivial sector they already meet every required Fourier
equation.

The other sector needs \(\sum_i N(V_i)=q\delta\). In particular its
three free sums must have squares adding to \(q-1\), since the first
sum is one. The three-square theorem applies because \(q-1\equiv2\bmod4\).
Every representation has two odd coordinates and one even coordinate.
The three support sizes are \(h,|\operatorname{supp}L_-|,
|\operatorname{supp}L_+|\), the last two adding to the odd number \(h\).
Thus the required parities match after a permutation. The following
argument works for **any** such compatible representation \(z\).

## Changing the three sums together

Write \(w_i\) for any of the three mutable words of \(V^0\), \(M_i\)
for its support indicator, \(m_i=\sum M_i\) and \(s_i=\sum w_i\).
We need two bounds, uniform in \(c\ne1\) of odd order greater than one.
First, \(m_i\asymp h,\ |s_i|\le1\). Second, for every shift \(t\),
\[
       \left|\sum_x w_i(tx)M_i(x)\right|=O(\sqrt q).
\tag{1}
\]
For the full word \(F\) the sum in (1) is one. For a split word
the indicator is \((1\pm B(x)B(cx))/2\). Its weight is
\(h/2+O(\sqrt q)\), since the two linear factors of
\((1+x)(1+cx)\) have distinct roots. Expanding (1) gives sums of
one or three translates of \(B\). In each triple at least one
linear factor has odd multiplicity even when some translates
coincide. To sum over squares, use \((1+\chi(x))/2\) on \(x\ne0\).
In the second term this adds a root at zero distinct from the
roots already present. The quadratic character bound gives
\(O(\sqrt q)\) in both terms. [Weil's character sum bound](https://people.cs.uchicago.edu/~laci/HANDOUTS/weil.pdf)

Choose a fixed sufficiently large \(K\), put
\(\alpha=1-K/\sqrt h\) and \(\beta_i=(z_i-\alpha s_i)/m_i\).
In the pool of sites where \(w_i=t\), \(t=\pm1\), the proposed
fraction of signs to flip is \((1-\alpha-t\beta_i)/2\). These fractions
belong to \([0,1]\) for large \(h\), since \(|z_i|\le\sqrt{q-1}\) and
the supports have positive density. Both sign pools have size
\((m_i\pm s_i)/2\asymp h\). The proposed counts in the positive and
negative pools differ by the integer \((s_i-z_i)/2\). Round the two
counts with this difference preserved. Choose the indicated number
of sites uniformly without replacement in each pool, independently
across pools. Every draw attains \(z\) and makes \(O(\sqrt h)\) flips.
The expected word in channel \(i\) is
\(\alpha w_i+\beta_i M_i+O(1/h)\) pointwise, with zeros off its support.

At a nonidentity shift the two sites in each product are distinct.
Sampling within a pool changes the product expectation from the product
of the means by \(O(1/h)\), by the covariance formula for a uniform
fixed-size subset. Across pools there is no change. On summing the
three channels the \(\alpha^2\) terms total \(-2\alpha^2\) at that shift.
The mixed terms are \(O(1)\) by (1) and \(\beta_i=O(h^{-1/2})\).
The terms in \(\beta_i^2\) are also \(O(1)\). The unchanged spike has
zero off-peak correlation. Hence \(\mathbb E\sum_iN(V_i)(t)=O(1)\)
for all \(t\ne1\).

Exposing the \(O(\sqrt h)\) sampled sites gives bounded martingale
increments for each correlation. Indeed two choices for the next
site can be coupled by a transposition in the rest of the pool, and
at most four factors in a fixed correlation sum change sign.
The same argument bounds the real and imaginary parts of each Fourier
coefficient, since two changed signs contribute at most four in
absolute value. Azuma's inequality and a union bound over the \(O(h)\)
estimates give deviations \(O(h^{1/4}\sqrt{\log h})\) simultaneously
with probability \(1-O(h^{-2})\), on increasing the absolute constant.
In particular all off-peak correlations of \(V\) obey this bound.

To bound its Fourier powers as well, note that at a nontrivial
character \(\psi\) one has \(|\widehat M_i(\psi)|=O(h^{3/4})\).
For a split support put \(D(x)=B(x)B(cx)\).
At \(t\ne1\) the quadratic character product in \(N(D)(t)\) has an
unmatched root. Otherwise translation by \(t\) would preserve the
two-element set \(\{1,c\}\), which is impossible in the odd group
\(R\). The same character estimate gives \(N(D)(t)=O(\sqrt q)\).
Thus \(N(M_i)(t)=h/4+O(\sqrt q)\) off the identity. Fourier summation
cancels the constant and gives \(|\widehat M_i(\psi)|^2=O(h^{3/2})\).
For the full support the coefficient vanishes. Each original Fourier
coefficient is \(O(\sqrt q)\) at these characters by the total power
of \(V^0\). It follows that each changes by at most
\(O(h^{1/4}\sqrt{\log h})\), including both the change in its mean
and its sampling deviation. Consequently the new total power is
\(q+O(q^{3/4}\sqrt{\log q})\) there. At the trivial character of \(R\)
it is exactly \(1+\sum z_i^2=q\).

## Reading the error in the real matrix

The four ordinary sums of \(X_i\) are the sums of \(2U_i\), one
equal to \(\pm2\) and the others zero. Normalize their order and signs
and use the four-row border of Egan, Kotsireas, London and Ó Catháin.
Put \(A=\sum_iN(V_i)-q\delta\) on \(R\). In either Gram, the defect
from \(4qI\) vanishes on the border and between different block rows
(respectively columns). Within a block its entry at relative position
\((e,t)\) is \(2(-1)^e A(t)\). Indeed the four-word autocorrelation
on the product group is \(2\sum_i(N(U_i)(t)+(-1)^eN(V_i)(t))\);
the border adds four on each core block and the Goethals–Seidel
cross terms cancel. The four fixed constant rows and columns meet
the core by the normalized sums. [Border and sign conventions, Theorem 5, version 2](https://arxiv.org/pdf/2610.27175v2#page=4)

In each of four blocks the defect therefore kills the \(h\)-dimensional
space constant in the \(C_2\) coordinate, and the additional alternating
vector constant on \(R\), since \(\sum_t A(t)=0\). The four border
coordinates also lie in its kernel. On the remaining characters the
defect eigenvalues are \(4\widehat A(\psi)\). This proves both bounds
and the claimed multiplicity for the same sign matrix.

## Repairing prescribed displacements on the same matrix

Fix up to \(k\le(\log_2 h)/32\) nonidentity displacements in \(R\), one
from each chosen inverse pair. One can make \(A(t)=0\) at **every**
one of them, while retaining the first sector, both real-character
equations and the prescribed triple of sums. The entrywise and
operator bounds above then have the additional factor \(1+k\).
The translated split is chosen after the displacements are given.

Let \(T\) consist of the identity and the \(2k\) requested elements
and inverses. Choose a generator \(c\notin TT^{-1}\), so \(T\)
and \(cT\) are disjoint. Such a choice exists for large odd \(h\):
\(\varphi(h)\ge\sqrt h\), since
\(p^{a-1}(p-1)\ge p^{a/2}\) for every odd prime power \(p^a\).
This excludes at most \((2k+1)^2\) choices. All the preceding
estimates are uniform for this choice.

For any prescribed signs \(\eta_b\), \(b\in T\cup cT\), the number
of \(x\in R\) for which \(B(bx)=\eta_b\) simultaneously is
\[
           \frac{h}{2^{4k+2}}+O(k\sqrt q+\sqrt q).
\]
Indeed none of the tested factors \(1+bx\) vanish on \(R\).
Expand the product of their sign indicators. For any nonempty subset
of factors, the corresponding roots are distinct, and the character
sum over \(R\) is \(O((4k+3)\sqrt q)\) by the same Weil bound. The
normalizing factor cancels the number of subsets in this error estimate.
In particular each prescription has \(\gg h^{7/8}\) realizations.
At each \(b\in T\) the two independent binary prescriptions on
\(B(bx),B(cbx)\) can set \(L_+(bx)\) to any of \(0,1,-1\).

Start from a draw satisfying the preceding bounds and change only
the \(V\)-channel originally equal to \(L_+\). To change the
correlation at the requested displacement \(t\) by \(2\sigma\),
choose a center \(x\) with value \(+1\), value \(-\sigma\) at
\(tx\), and zero at every other \(bx\), \(b\in T\setminus\{1,t\}\).
Choose another center \(y\) with value \(-1\) and zero at every
tested neighbor. Choose their neighborhoods disjoint. Flip both
center signs. At \(t\) the single nonzero incident product at \(x\)
changes by \(2\sigma\). At every other requested displacement all
the incident products vanish, and the integer sum is preserved.

These patterns can be read from the original word. Each earlier edit
invalidates at most \(2k+1\) center choices, and disjointness for a
second neighborhood excludes at most \((2k+1)^2\) further choices.
All correlations to be repaired are even, because their unchanged
supports give the same parity as the original value \(-2\).
The required number of additional flips is
\(O(kq^{1/4}\sqrt{\log q})=o(\sqrt q)\); the initial draw used
\(O(\sqrt q)\). Thus the number of invalidated choices is always
\(O((k+1)\sqrt q+k^2)=o(h^{7/8})\). Repeating the two-sign change
achieves the assertion. A flip changes any other correlation by at
most four and any Fourier coefficient by at most two. The claimed
final error bounds follow. This supplies some of the remaining
integer equations on the very array whose first sector is exact.

## Which translated supports can pass the next parity test?

There is an inexpensive exact test before attempting to remove the
remaining error by changing signs on these supports. Write
\(S=\mathbf 1_{\operatorname{supp}L_+}\) and now work in
\(\mathbb F_2[R]\). Define \(D_0(x)=1\) if \(B(x)=-1\), zero otherwise.
With the generator \(c\) identifying \(R\) with a cyclic polynomial
ring, there is a signing with every off-peak \(V\)-correlation divisible
by four if and only if
\[
                 \gcd(D_0(X),1+X+\cdots+X^{h-1})=1 .
\]
This parity test allows all signings, without prescribing their sums.
The preceding sampling result prescribes sums and controls sizes.

Indeed \(V^0\) has off-peak correlation \(-2\). Flipping signs on
either ternary mask changes the correlation, after division by two
and reduction modulo two, by \(S^*W+SW^*\), where \(W\) flags the
flips on their union. The other mask is \(J+S\), and its extra two
\(J\)-terms cancel. The full binary channel does not affect this test,
since every binary autocorrelation at length \(h\) is \(h\bmod4\).
Every \(W\) is allowed. The desired change is \(\delta+J\).
At nontrivial roots of \(X^h-1\), \(S\) equals
\((1+X^{\pm1})D_0\), and \(D_0^*=D_0\) follows from \(B^*=B\).
A common nontrivial root of \(D_0\) and \(J\) therefore makes both
\(S,S^*\) vanish where the desired change is one.

Conversely suppose there is no such root. Since \(h\) is odd, the
ring splits as its augmentation component and the quotient by \(J\).
On the latter component \(SS^*\) is invertible. Take the symmetric
element \(Z\) equal to its inverse there and zero at augmentation.
Its identity coefficient is zero because its remaining coefficients
come in inverse pairs. Select one coefficient in each pair to obtain
\(Z=T+T^*\). Then \(W=ST\) gives \(S^*W+SW^*=\delta+J\), as required.
A failure here excludes exactly these translated supports. The complete
border still requires the actual integer error \(A(t)\) to vanish
at every shift. [Independent checks of the masks and both Grams](../tests/test_split_szekeres_border.py)

When the test passes, the same calculation decides whether specified
integer sums can be imposed **alongside every congruence modulo four**.
Translate the two split words and their supports together to center
the reflection \(x\mapsto c^{-1}x^{-1}\) at the identity. This is
possible since \(h\) is odd. The two masks are now symmetric, the
word on the plus mask is even under inversion and the word on the
minus mask is odd. The center belongs to the plus mask. With \(S\)
the translated plus mask, form the unique word \(Y_0\) of augmentation
zero satisfying \(SY_0=\delta+J\). This follows by inversion modulo
\(J\). Symmetry implies \(Y_0=Y_0^*\) and \(Y_0(1)=0\) at the center.
The flip indicators must satisfy \(W+W^*=Y_0\). On each inverse
pair this fixes the parity of the two flips, leaving one independent
choice. A pair on the plus mask can end with equal signs exactly
when its \(Y_0\)-coefficient is zero. On the minus mask it can end
with equal signs exactly when that coefficient is one.

Count these pairs as \(a_+,a_-\), respectively. For the plus word
the attainable sums are all odd integers of magnitude at most
\(2a_++1\), since each equal pair contributes either \(2\) or
\(-2\) and the center has either sign. For the minus word they
are the integers in \([-2a_-,2a_-]\) congruent to \(2a_-\bmod4\).
These choices are independent. The full binary channel can still
have any odd sum from \(-h\) to \(h\). Intersecting these three
explicit sets with the sphere of squared radius \(q-1\) gives a
necessary and sufficient joint test; a triple in the intersection
constructs a signing. The parity of the even sum agrees with the
square condition: summing any such modulo-four autocorrelation over
inverse pairs makes its total power \(q\bmod8\), including the fixed
spike. Exact integer autocorrelations require more than this joint test.

There is a whole residue class where this parity obstruction occurs.
Suppose \(q\equiv19\bmod24\). Then \(3\mid h\).
Let \(\omega\) be a primitive cube root in \(\mathbb F_4\), and let
\(D_F\) be the indicator of the negative entries of \(F\).
At every nontrivial \(h\)-th root, the Legendre-pair identity gives
\[
             D_F D_F^*+D_0 D_0^*=(q+1)/4 .
\]
To see the division by four, substitute \(F=J-2D_F,\ B=J-2D_0\)
in the integer identity, discard multiples of \(J\), and use that
\(\mathbb Z[X]/(J)\) is torsion free. Now evaluate modulo two.
The skew word \(P\) gives \(D_F+D_F^*=J-\delta\) over the integers.
Since inversion at \(\omega\) is Frobenius squaring,
\(a=D_F(\omega)\) obeys \(a+a^2=1\); hence \(aa^2=1\).
But \((q+1)/4\) is odd here. Subtraction gives
\(D_0(\omega)D_0(\omega)^2=0\), so \(D_0(\omega)=0\).

Even replacing the translate \(B'\) by **any** binary word with
\(N(B')=N(B)\) cannot repair this particular split. Its negative-site
indicator \(D'\) has \(D'(D')^*=D_0D_0^*\) modulo \(J\) by the
same integer division. Thus \(D'(\omega)=0\) as well. The common-sign
support now has indicator \(S=J+D_0+D'\) modulo two, so it and its
reverse both vanish at \(\omega\) and the parity equation still
fails. More precisely, for any signing with the required sums,
\((A/2)(\omega)=1\) in \(\mathbb F_4\). Each inverse pair at
exponents \(\pm j\) with \(3\nmid j\) contributes \(A(c^j)/2\bmod2\),
whereas a pair with \(3\mid j\) contributes zero. Thus an odd number
of pairs outside the index-three subgroup have error two modulo four.
Since \(A(1)=0\) at the identity and \(\sum_{t\in R}A(t)=0\) as
integers, the sum of \(A(t)/2\) over inverse-pair representatives
is zero; an odd number of pairs inside the subgroup must also have
error two modulo four. This covers infinitely many prime \(q\) by Dirichlet's theorem.
It explains how every small prescribed set of displacements can be
repaired while the full system on these supports is inconsistent.
An existence proof using this border on that class must also change
the first-sector construction or the way its supports are split.

## Splitting both field words after decimation

A different choice of four supports removes the preceding cubic obstruction.
More generally, fix an odd positive integer \(d\). For every sufficiently
large prime power \(q=2h+1\equiv3\pmod4\) with \(d\mid h\), one can solve
the **integer Fourier power equations at every character of the quotient
\(C_d\)** in the second sector, while retaining the entire first sector.
One may prescribe any four sums \(z_i\) of the parities of the new support
sizes with \(\sum_i z_i^2=q\). The resulting bordered sign matrix has at
least \(4h+4d+4\) squared singular values equal to \(4q\), with the same
two error bounds up to constants depending on \(d\). The prescribed
displacement repairs above are also available at their stated extra cost.
This includes \(d=3\) throughout the former obstruction class.

There is consequently a cutoff \(D(q)\to\infty\) for which a single panel
meets every second-sector equation of character order at most \(D(q)\).
For an integer \(s\), take the maximum of the finitely many thresholds for
odd divisors of \(\operatorname{lcm}(1,\ldots,s)\). Above this maximum
apply the theorem with \(d=\gcd(h,\operatorname{lcm}(1,\ldots,s))\).
Taking increasing thresholds as \(s\) grows gives the assertion. This
argument supplies no rate for \(D(q)\).

To change the supports, take \(P'(x)=P(x^2)\) and \(B'(x)=B(x^2)\).
Squaring permutes the odd group \(R\). It preserves the *sum*
\(N(P)+N(B)=q\delta-2J\) because this sum is constant off the identity.
Set
\[
 P_\pm=(P\pm P')/2,\qquad B_\pm=(B\pm B')/2,qquad
 U=(P_+,P_-,B_+,B_-),\quad V^0=(P_-+\delta,P_++\delta,B_-,B_+).
\]
The zeros of \(P,P'\) coincide, so all these words are ternary.
Off the identity \(P'(x)=P(x)B(x)\), and \(B,B'\) never vanish.
The first two split words are odd under inversion; the last two are
even. Therefore \(U_i,V_i^0\) have complementary supports and
\[
       \sum_i N(U_i)=q\delta-2J,\qquad
       \sum_i N(V_i^0)=(q+2)\delta-2J .
\]
The first two sums of \(U\) vanish, and the last two sums are
\(\sum B=\pm1\) and zero. The usual four-row border applies to
\(X_i(e,x)=U_i(x)+(-1)^eV_i(x)\).

Let \(M_i=|V_i^0|\). The first two supports contain the identity
and are inversion-invariant, so have odd size. The other two supports
are also inversion-invariant, and only one contains the identity.
Thus the four sizes have three odd parities and one even. Every
four-square representation of \(q\equiv3\pmod4\) has these parities
in some order. Here every channel has many freely choosable signs
in **each** quotient cell. To see this, away from the identity the
four masks have the form
\[
       (1\pm B(x))/2,\qquad (1\pm B(x)B(x^2))/2 .
\]
In each coset of \(R^d\) each count is \(h/(2d)+O_d(\sqrt q)\).
Indeed the characters in the two nonconstant terms are those of
\(1+x\) and \((1+x)(1+x^2)\). The latter has a simple linear factor
and its quadratic factor is irreducible. The same Weil estimate applies
on a coset: write it as \(x=a y^{2d}\) over the nonzero field elements
and divide the sum by \(2d\). The substitution preserves the odd
multiplicity of any nonzero root, since the characteristic is prime to
\(2d\). This argument will also apply to the fixed-coset estimates below.

### Integer sums on the quotient

Write \(m_i\in\mathbb Z[C_d]\) for the table of support sizes on the
cosets, and write \(*\) for inversion. The initial Gram identity, projected
and reduced modulo two, gives
\[
                        \sum_i m_i m_i^*=q\delta\pmod2.            \tag{4}
\]
We construct integer tables \(t_i\in\mathbb Z[C_d]\) satisfying
\[
 t_i\equiv m_i\pmod2,\qquad \sum_r t_i(r)=z_i,\qquad
                       \sum_i t_i t_i^*=q\delta.                 \tag{5}
\]
Evaluation at primitive roots embeds \(\mathbb Z[C_d]\) into
\(\prod_{a\mid d}\mathbb Z[\zeta_a]\). The cokernel is killed by \(d\):
inverse Fourier transformation of any tuple and all its Galois conjugates
has coefficients that are integer traces divided by \(d\). At \(a=1\)
take the four prescribed values \(z_i\).

For each \(a>1\) dividing \(d\), put \(K=\mathbb Q(\zeta_a)\) and
\(F=\mathbb Q(\zeta_a+\zeta_a^{-1})\). On the rank-eight
\(\mathcal O_F\)-lattice \(\mathcal O_K^4\) use the quadratic form
\(Q(y)=\sum_i y_i\bar y_i\), positive definite at every real embedding.
We need an integral representation of \(q\) subject to
\[
            y_i\equiv z_i\pmod{d\mathcal O_K},\qquad
            y_i\equiv m_i(\zeta_a)\pmod{2\mathcal O_K}.           \tag{6}
\]
At every odd finite place the vector \(z\) is already an exact local
representation satisfying the relevant congruence. At a place above two
the cyclotomic extensions are unramified, since \(a\) is odd. The local
residue algebra of \(K/F\) is a quadratic finite field extension or a
split pair of fields. Equation (4) represents one there. In the field
case the derivative in a nonzero coordinate is the surjective map
\(u\mapsto\operatorname{Tr}(\bar y_i u)\). In the split case some coordinate
has nonzero product of its two components, and varying one component
again gives a surjective derivative. Hensel lifting gives an exact local
representation in the prescribed class. The vector \(z\) handles all
real places.

Apply the theorem of Jöchner and Kitaoka to this fixed lattice and
the rank-one lattice with quadratic form \(s\mapsto q s^2\) over
\(\mathcal O_F\). Their theorem allows approximation of prescribed
local representations at a fixed finite set of places; Remark (ii)
states the totally real version. Include the places over \(2d\) and
any non-unimodular places. Fix the precision high enough for (6).
The rank condition is \(8\ge2\cdot1+3\), and the trace minimum of
the rank-one lattice increases at least linearly with \(q\). Thus
(6) holds for an integral representation once \(q\) is sufficiently
large in terms of \(d\), uniformly over the prescribed intersections
with local residue classes. [Jöchner and Kitaoka, Theorem, Section 5,
and Remark (ii)](https://doi.org/10.1006/jnth.1994.1055)

Take these representations in their respective cyclotomic components.
The first congruence in (6) makes the inverse Fourier tables integral:
subtract the tables \(z_i\delta\) and apply the cokernel bound.
Since \(d\) is odd, reduction modulo two of the Fourier embedding is
an isomorphism. Hence the second congruence, and the parity of \(z_i\)
at augmentation, give the first condition in (5). The norm identities
in every component give the last condition in (5). Every complex
conjugate of every chosen entry has absolute value at most \(\sqrt q\).
Inverse Fourier transformation therefore gives \(|t_i(r)|\le\sqrt q\)
in every cell. Each cell has the required parity and more than that many
support sites. Giving \((m_i(r)+t_i(r))/2\) of them a positive sign
realizes all four tables. This is where the four dense supports matter:
a local sum attached to a single spike cannot be chosen in this way.

### The full quotient and the remaining integral problem

At \(d=h\), (5) has an integral solution if and only if the four masks
admit signs of the prescribed sums \(z_i\) solving the second sector.
Indeed, the identity coefficient of the norm equation is
\(\sum_{i,r}t_i(r)^2=q\). Exactly \(q\) entries are odd under the
prescribed parities, by the identity coefficient of the Gram of \(V^0\).
Their squares use the entire total, so each odd entry has magnitude
one and every even entry vanishes. Conversely, a signing of the masks
with these sums and this Gram solves (5).

For every \(q\) and \(z\) under consideration, the full system (5) has
a solution over \(\mathbb Z_\ell[C_h]\) for **every** prime \(\ell\).
At odd primes, including divisors of \(h\), take \(t_i=z_i\delta\).
The parity condition is vacuous there. At two, the oddness of \(h\)
makes \(X^h-1\) separable modulo two. Hensel factorization decomposes
\(\mathbb Z_2[C_h]\) into unramified integer rings, and inversion
permutes their factors. On the trivial factor take \(z\) itself.
Its parity agrees with the augmentation of the masks. Each
nontrivial factor either forms a pair exchanged by inversion or has
a nonidentity involution on its residue field: a root of odd order
equal to its own inverse must be one. On each such orbit (4) gives
the norm sum one in the residue field. The product derivative on
paired factors or the residue trace on a self-reciprocal factor
is onto, as in the proof of (6). Hensel lifting gives the norm sum
\(q\) with the prescribed residues. The integral factorization at two
puts these components back into \(\mathbb Z_2[C_h]\), and the trivial
component fixes the four sums. The vector \(z\delta\) also gives a
real solution. The missing assertion at \(d=h=(q-1)/2\) is a single
integral solution satisfying all these conditions together. The
fixed-lattice theorem above gives no threshold uniform enough for
this substitution.

More precisely, one can confine all denominators to **any one prescribed
odd prime \(p\)**. There are solutions in \(\mathbb Z[1/p][C_h]\) with
the required parities and sums, arbitrarily close to any real solution
of the norm and sum equations. Here we apply the
[one-denominator argument](cyclic_one_denominator.md#keeping-one-denominator-prime-and-controlling-the-real-entries)
to four Hermitian coordinates.

For each \(a\mid h,\ a>1\), keep the fields \(K/F\) above and let
\(G=\mathrm{SU}(H)\) for the Hermitian form \(H(y)=\sum_i y_i\bar y_i\)
on \(K^4\). The point \(z\) has norm \(q\). Over each completion of
\(F\), \(G\) acts transitively on vectors of that norm. For a field
extension, Hermitian Witt extension first gives a unitary isometry
between any two such vectors. The orthogonal complement of the target
has dimension three and contains a nondegenerate line. Multiplying
on that line by the inverse determinant corrects the determinant and
fixes the target. In the split algebra a vector of norm \(q\) is a
vector and covector pairing to \(q\). A change of basis takes one
such pair to another, and its determinant can be corrected on the
kernel of the target covector.

At every place over \(p\), \(G\) is noncompact. In the split case it
is \(\mathrm{SL}_4\). In the field case choose \(x,y\) in the local
base field with \(x^2+y^2=-1\). In the odd residue field, the set
\(S\) of squares (including zero) and the set \(-1-S\) each contain
more than half the field, so a solution exists modulo the place;
one coordinate is nonzero, and Hensel lifting applies. The vector
\((x,y,1,0)\) is Hermitian-isotropic, giving a hyperbolic plane and
a noncompact split torus in \(G\).

The group \(G\) is simply connected and absolutely almost simple of
type \(A_3\). Strong approximation away from the places above \(p\)
allows us to move \(z\) arbitrarily close to the specified local vectors
at two and at the real places, and to keep physical coefficients integral
at every other prime away from \(p\). In detail, at each odd
\(\ell\ne p\) the identity action already gives the integral vector
\(z\delta\). At \(\ell\mid h\) choose small enough neighborhoods of
those identities in every cyclotomic component for inverse Fourier
transformation to retain integrality. At the other odd primes integral
group elements suffice: the Fourier decomposition is integral there.
At two prescribe the open parity classes of the local vector just
constructed. Use local transitivity to pull these open conditions and
the requested real neighborhoods back to the group, and keep the
trivial component equal to \(z\) throughout. Strong approximation for
the finitely many groups gives a rational vector obeying them all.
Its physical coefficients belong to \(\mathbb Z[1/p]\).
[Platonov–Prasad strong approximation, Theorem 13.6.5](https://math.jhu.edu/~sakellar/automorphic-files/book.pdf#page=169)

For example, put \(c=\sqrt{q/(q+2)}\) and \(b_i=\sum_x V_i^0(x)\).
The real solution \(cV_i^0+(z_i-cb_i)J/h\) scales each nontrivial
Fourier power from \(q+2\) to \(q\), while the trivial component is
\(z\). Since \(|b_i|\le1\) and \(|z_i|\le\sqrt q\), its physical entries
differ from \(V_i^0\) by \(O(q^{-1/2})\) uniformly. The same bound
holds for a sufficiently close one-denominator solution. Norm
saturation uses **integer** squares; it gives no bound on the required
power of \(p\) in these rational coefficients.

In fact one can compute the minimum squared Euclidean distance to
\(V^0\) among all real solutions with the given sums. Parseval and
the reverse triangle inequality in each nontrivial Fourier component
give
\[
  \frac{\|z-b\|_2^2}{h}
   +\frac{h-1}{h}(\sqrt{q+2}-\sqrt q)^2
   =2+O(q^{-1/2}).
\]
The displayed real solution attains equality by scaling every
nontrivial component in its original direction. Here
\(\|b\|_2^2=3\), by summing the initial Gram identity. If a rational
solution \(t\) satisfies the mask parities and has odd common
denominator \(s\), each nonzero increment from \(V^0\) has absolute
value at least \(2/s\). Summing over the sites gives
\[
    \|t-V^0\|_2^2
        \ \ge\ (2/s)\sum_{i,x}|t_i(x)-V_i^0(x)|
        \ \ge\ (2/s)\|z-b\|_1
        \ \ge\ 2(\sqrt q-\sqrt3)/s .
\]
Thus rational solutions within squared distance \(2+o(1)\) require
\(s\ge(1-o(1))\sqrt q\). Any integral endpoint would instead have
to reverse at least \((\sqrt q-\sqrt3)/2\) signs of the initial
mask filling, since each reversal contributes four to this distance.

### Error away from the chosen quotient

To keep the entrywise and operator bounds, use the preceding fixed-count
sampling separately in every support cell and in each of its two sign
pools. The initial sum in each cell is \(O_d(\sqrt q)\). For the
first pair this follows from the simple positive root of \(P(x)\)
in \(P(x)(1\pm B(x))/2\); for the second pair it follows by applying
the same bound to \(B(x)\) and \(B(x^2)\). Consequently all the pools
have size \(\asymp_d h\), their target sums are \(O(\sqrt q)\), and
\(O_d(\sqrt q)\) flips suffice. Use the same
\(\alpha=1-K_d/\sqrt h\) in all cells, and a separate
\(\beta_{i,r}=O_d(h^{-1/2})\) in each.

The mixed correlation estimates (1) hold over each coset. In a first-pair
word the factor \(P(tx)\) has a simple root \(1/t\in R\), different
from the roots of all linear factors \(1+x,1+tx\). In a second-pair
word the translate contributes either \(1+tx\) or \(1+t^2x^2\).
Multiplication by \((1+x)(1+x^2)\) leaves an unmatched root, even
if \(t=1\): the quadratics have no roots in the field and the matched
linear or quadratic would still leave the other factor. Finitely many
identity corrections cost \(O(1)\). This proves the expectation estimate
for the correlations. For a nontrivial shift each of the two nonconstant
mask terms also has correlation \(O(\sqrt q)\): its simple linear root
and the translated linear root are different. Consequently the
nontrivial Fourier coefficients of each mask are \(O(h^{3/4})\) by
the same autocorrelation argument as before. Restricting a mask to one
coset is a linear combination of its \(d\) Fourier translates. For
a character outside the chosen quotient all these translates are
nontrivial. The earlier martingale estimates now give the stated error
bounds with constants depending on \(d\).

The \(d\) characters of the quotient meet the second-sector equations
exactly by (5). Together with the entire first sector and the border,
this gives \(4h+4d+4\) exact squared singular values. To repair the
previously specified displacements as well, use the channel initially
equal to \(B_+\) and take both flips of each move in the same quotient
cell. For any distinct \(b\) in the chosen neighborhood the linear
and quadratic factors \(1+bx,1+b^2x^2\) have pairwise disjoint
root sets: the quadratic factors are irreducible and \(-1\notin R\).
After restricting to a coset by \(x=a y^{2d}\) their roots remain
disjoint and simple. The count of any required sign prescription in
that coset is therefore
\((h/d)2^{-4k-2}+O_d((k+1)\sqrt q)\), with \(k\) the number of requested
displacements. For the stated logarithmic cutoff this again leaves more
centers than the exclusions from previous edits. The moves preserve
(5) and the same bounds with the additional factor \(1+k\).

[The exact replay](../tests/test_split_szekeres_border.py) realizes the
integer tables on their actual supports for \((q,d)=(19,3),(31,5),(43,3)\)
and checks both Grams of each bordered matrix on the claimed subspaces.
