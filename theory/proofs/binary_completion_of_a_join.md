# Completing both panels of a Hadamard join modulo eight

Let \(n=a+b\equiv4\pmod8\), with \(8\mid a<b\), and put \(d=b-a\).
Fix a Hadamard matrix \(A\) of order \(a\). Independently choose \(a\)
rows \(B\) and \(a\) rows \(C\) from two Hadamard matrices of order
\(b\). The chosen rows may be signed and reordered. In the square
\[
                   X=\begin{pmatrix}A&B\\ C^{\mathsf T}&Z\end{pmatrix}
\]
all entries outside the sign corner \(Z\) are prescribed. There are
exactly
\[
                    2^{2d-3}\,|O^-(d-2,2)|                       \tag{1}
\]
labelled choices of \(Z\) satisfying \(XX^{\mathsf T}\equiv
X^{\mathsf T}X\equiv nI\pmod8\). Here \(O^-(2s,2)\) is the full
isometry group of the nonsplit binary quadratic space of dimension
\(2s\). The count depends only on \(d\).

At every sufficiently large \(n\equiv4\pmod8\), the sources can be
chosen with \(d=O(n^{21/40})\). For the choice below, a corner from
(1) completes an ordinary Hadamard matrix if and only if the two
mixed integer equations
\[
                   AC+BZ^{\mathsf T}=0,\qquad A^{\mathsf T}B+CZ=0       \tag{2}
\]
hold. Some prescribed exteriors have no ordinary completion. The
existence assertion for every such exterior concerns (1).

## The binary isometry and the prescribed entries

Change signs of whole rows and columns so that the first row and
first column of \(X\) are positive. These signs are determined by
the exterior and can be undone at the end. Encode a minus sign by
one. Delete the first coordinate from each row word or column word.
In \(\mathbb F_2^{n-1}\) put
\[
  V=\mathbf1^\perp,\qquad q(x)=\mathrm{wt}(x)/2\bmod2,\qquad
  t_i=\mathbf1+e_i\quad(1\le i\le n-1).
\]
The polar form of \(q\) on \(V\) is the dot product. It is
nondegenerate because \(n-1\) is odd. The \(t_i\) span \(V\);
their only relation is \(\sum_i t_i=0\). We have \(q(t_i)=1\) and
\(t_i\cdot t_j=1\) for \(i\ne j\).

An isometry \(T\) of \(V\) gives the nonfirst row words \(Tt_i\)
and column words \(T^{-1}t_j\). Indeed \(x\cdot t_j=x_j\) for
\(x\in V\). Each word and each difference of two distinct words on
the same axis has weight \(2\bmod4\), since this holds for the
labels \(t_i\) and their differences. The resulting off-diagonal
sign inner products are zero modulo eight. Conversely the row Gram
congruence alone in a normalized square implies these weight
congruences and gives the row words the same polar Gram \(I+J\)
as the \(t_i\). This Gram has rank \(n-2=\dim V\); the row words
therefore span \(V\), and their sum, perpendicular to all of them,
is zero. They determine a unique linear isometry \(T\). This
also proves the column congruence. A related border calculation
uses a nonsingular prescribed subspace after dropping a row and a
column. Here we keep both full panels and compute their radical.
[Binary parametrization for the smaller border](theta_border_stabilizer.md)

Let \(m=a-1\). Write \(R_i\) and \(c_j\) for the prescribed
nonfirst row and column words, \(1\le i,j\le m\). The required
part of \(T\) is
\[
                 t_i\longmapsto R_i,\qquad c_j\longmapsto t_j .
\]
Each known word has weight \(n/2\), and two distinct words of the
same kind have intersection \(n/4\). Their values of \(q\) and
their mutual polar products thus agree with those of the labels.
The mixed products agree because \(t_i\cdot c_j=(c_j)_i
=(R_i)_j=R_i\cdot t_j\) at each entry of the shared corner \(A\).

Both lists of \(2m\) vectors are independent. To see this for
\((t_i,c_j)\), restrict to the bottom \(b\) coordinates and take the
quotient by the constant word. Each \(t_i\) then vanishes. The
restrictions of the \(c_j\) are the binary differences of the
selected order-\(b\) donor rows from the base donor row, up to
constants introduced by normalization. Every nonbase donor
difference has even weight \(b/2\), and two distinct differences
have odd overlap \(b/4\), since \(b\equiv4\pmod8\). If a sum of
selected differences is constant, dotting with an unused donor
difference shows that the number of summands is even. Dotting with
each selected difference then shows that every coefficient is zero.
The \(m\) remaining \(t_i\) are independent. The same argument on
the right \(b\) coordinates proves independence for \((R_i,t_j)\).

We have an isometry on the span \(U=\langle t_i,c_j:1\le i,j\le m\rangle\),
of codimension \(d\) in \(V\). Witt's extension theorem in the
nondegenerate quadratic space \(V\) gives an ambient isometry.
All choices differ by the pointwise stabilizer of \(U\), acting
on the domain, and distinct choices give distinct sign squares.
[Taylor, *The Geometry of the Classical Groups*, §7.6](https://mail.maths.usyd.edu.au/u/don/papers/gcg.pdf#page=63)

## Counting the extensions

Let \(D\) be the binary core obtained by removing the base row and
column of the normalized \(A\). In the displayed basis of \(U\)
its polar Gram is
\[
           \begin{pmatrix}I+J&D\\D^{\mathsf T}&I+J\end{pmatrix}.
\]
All rows and columns of \(D\) have weight \(a/2\), divisible by
four. Distinct rows or columns intersect in \(a/4\), an even
integer. In particular \(D\mathbf1=D^{\mathsf T}\mathbf1=0\) and
the binary column span of \(D\) is doubly even.

Split each coefficient space \(\mathbb F_2^m\) as the constant
line and the even subspace \(H_0\), using that \(m\) is odd. The
two constant vectors are in the radical. Each has quadratic value
\(m+\binom m2=a(a-1)/2=0\bmod2\), so they span a totally singular
plane \(R\). On \(H_0\oplus H_0\) the restricted quadratic form is
\[
 q_0(x)+q_0(y)+x^{\mathsf T}Dy=q_0(x+Dy)+q_0(y),\qquad
                  q_0(x)=\mathrm{wt}(x)/2\bmod2 .
\]
Here \(Dy\in H_0\) and \(q_0(Dy)=0\) by double evenness. The form
\(q_0\) is nondegenerate on \(H_0\). The direct sum of two copies
is split, since its diagonal subspace is totally singular of half
the dimension. This gives a nonsingular split space \(N\) of
dimension \(2(a-2)\) and shows that \(R\) is the entire radical.

The Gauss sum of \(q\) on \(V\) is
\(\operatorname{Re}(1+i)^{n-1}=-2^{(n-2)/2}\), so \(V\) has minus
type. An isometry fixing \(U=N\oplus R\) pointwise is the identity
on \(N\) and fixes an ordered basis of \(R\) in the minus space
\(N^\perp\) of dimension \(d+2\). For clarity, in minus dimension
\(2s\) the number of nonzero singular vectors is
\[
 J_s=(2^{s-1}-1)(2^s+1).
\]
For a first singular vector \(v\), the quotient
\(v^\perp/\langle v\rangle\) has minus dimension \(2s-2\); each
nonzero singular vector there has two singular lifts. Hence the
number of ordered independent, mutually perpendicular singular
pairs is \(2J_sJ_{s-1}\). Witt's theorem gives transitivity.
Taking \(2s=d+2\), divide \(|O^-(2s,2)|\) by this count.
The orthogonal group order
\[
       |O^-(2s,2)|=2^{1+s(s-1)}(2^s+1)
                         \prod_{i=1}^{s-1}(2^{2i}-1)
\]
gives exactly (1), with base-two logarithm \(d(d-1)/2+O(1)\).
[Taylor, *The Geometry of the Classical Groups*, §§11.2–11.3](https://mail.maths.usyd.edu.au/u/don/papers/gcg.pdf#page=146)

## Constructing one extension

One can produce a member of (1) in polynomial time using binary linear
algebra. Drop one nonbase row prescription and one nonbase column
prescription. The smaller span is a complement to \(R\) in \(U\):
its basis omits one coefficient from each of the two constant vectors
that span \(R\). It is therefore nonsingular. Match binary quadratic
bases on its orthogonal complements to obtain any extension of these
remaining prescriptions. Two vectors still need their prescribed
images, the sums over each of the original lists. Both are singular
and perpendicular to the smaller span.

For each sum, write \(x\) for its current image and \(y\) for its
required image. If they agree, keep it fixed. If \(x\cdot y=1\), the
map \(v\mapsto v+(v\cdot u)u\) with \(u=x+y\) sends \(x\) to \(y\).
It preserves the quadratic form since \(q(u)=1\). If \(x\ne y\) and
\(x\cdot y=0\), solve for \(z\) perpendicular to all images fixed
so far and with \(z\cdot x=z\cdot y=1\). The equations are
consistent: neither \(x\) nor \(y\) lies in the fixed span, and any
relation involving both has right side zero. If \(q(z)=1\), replace
\(z\) by \(z+x\). This toggles its quadratic value and preserves the
pairings. Now use the two maps with normals \(x+z\) and \(z+y\).
They carry \(x\) through \(z\) to \(y\) and fix all earlier images.
This takes at most four such maps for the two missing prescriptions.
The resulting array satisfies the modular Gram conditions. Its exact
mixed equations can be checked directly.
[Binary constructor](../code/theta_border.py) · [Tests with independently signed panels](../tests/test_theta_border.py)

## When the two mixed equations suffice

Take the omitted rows of the two order-\(b\) matrices to be
\(D_0,E\), respectively, so \([B;D_0]\) and \([C;E]\) are complete
sources. Assume there is an integer matrix \(U_0\) with \(E U_0=2I_d\).
This is an additional condition on just the second omitted panel.
For a modular corner satisfying (2), set \(W=E ZD_0^{\mathsf T}/b\).
Resolving \(Z\) in the two orthogonal donor bases gives
\[
 Z=\frac{-C^{\mathsf T}A^{\mathsf T}B+E^{\mathsf T}W D_0}{b},
 \qquad
 XX^{\mathsf T}-nI=0_a\oplus \Delta,\qquad
 \Delta=E^{\mathsf T}K E,\quad K=(WW^{\mathsf T}-nI_d)/b .
\]
The first formula follows by expanding \(Z\) on the four pairs of
retained and omitted row spaces. The mixed equations set the two
off-diagonal coefficients to zero and determine the retained
coefficient. Substitution gives the second formula using
\(CC^{\mathsf T}=bI_a,\ EE^{\mathsf T}=bI_d,\ CE^{\mathsf T}=0\).
[Residual Gram identity](mixed_paley_rounding.md#a-larger-gram-defect-after-the-mixed-equations-vanish)

Every entry of \(\Delta\) is divisible by eight, hence
\(4K=U_0^{\mathsf T}\Delta U_0\) makes \(K\) an even integer matrix.
The diagonal of \(\Delta\) vanishes since all physical entries are
signs, so \(b\,\operatorname{tr}K=\operatorname{tr}\Delta=0\).
Furthermore \(2I_d+K=(d I_d+WW^{\mathsf T})/b\) is positive
definite. Its diagonal bound \(K_{ii}>-2\) makes every even
\(K_{ii}\) nonnegative, and their zero sum forces all to vanish.
The positive two-by-two principal minors now give \(|K_{ij}|<2\).
Evenness forces those entries to vanish as well. Thus \(XX^{\mathsf T}
=nI\). Conversely an ordinary Hadamard corner satisfies (2).

For each sufficiently large \(n\equiv4\pmod8\), take a step \(Q\)
on the uniform dyadic Hadamard grid with \(8\mid Q\). The
short-interval progression estimate above \(n/2\) supplies a prime
\(p\equiv n-1\bmod Q\) with \(n/2<p+1=n/2+O(n^{21/40})\).
Then \(b=p+1\equiv4\pmod8\) is Paley, and \(a=n-b\) lies on the
grid. We can omit \(d=b-a\) finite rows in a half-width interval
of the second Paley matrix. The integer column lattice of this
omitted panel contains \(2\mathbb Z^d\), as required. The count
(1) therefore supplies a nonempty finite family on which (2) is
equivalent to ordinary completion at each of these widths.
[Short-interval choice of the larger Paley order](mixed_paley_rounding.md) ·
[Integer inverse for the omitted panel](two_sided_paley_panel.md#the-unique-possible-sign-completion)

We can also choose both omitted panels from the Paley intervals.
In that case the existing integer decoder determines \(W\) modulo
\(b/2\) from the exterior alone. An ordinary completion would have
\(WW^{\mathsf T}=nI_d\), so its entries have magnitude at most
\(\sqrt n\). Once \(b/2>2\sqrt n\), there is at most one ordinary
completion of this exterior, and the decoder tests it in polynomial
time. Uniform sampling from the modular family then succeeds with
probability either zero or exactly \(1/(2^{2d-3}|O^-(d-2,2)|)\).
In the prescribed prime window one can take \(d\asymp n^{21/40}\);
even a completable exterior there has success probability
\(2^{-\Theta(n^{21/20})}\) under uniform sampling. Varying the
exterior and testing its single candidate avoids that enumeration.
[Decoder and uniqueness bound](two_sided_paley_panel.md#the-unique-possible-sign-completion)

Finding a passing exterior for every sufficiently large odd \(m=n/4\)
would give the all-large-orders theorem. Indeed, for \(n=2^v u\) with
\(u\) odd and \(v\ge2\), a matrix of order \(4u\) gives one of order
\(n\) by repeated doubling. Each of the finitely many remaining small
odd parts already has a matrix at some finite exponent. This reduction
is sufficient for existence. A Hadamard matrix at a given order need
not contain the particular exterior chosen here.
[Existence at a finite exponent for every odd part](friable_packet_orders.md#exact-orders-for-every-odd-part)

## Two exteriors at order 20

At \(a=8,\ b=12\), formula (1) gives \(2^5|O^-(2,2)|=192\)
modular corners for each of the following fixed exteriors. For the
Sylvester matrix \(A\) and \(B=C\) the first eight rows of the
normalized symmetric Paley matrix, none is an ordinary corner.
For the correlated exterior obtained by switching the seventh row
of \(A\) and using the specified twelve row masks for the second
donor, exactly two are ordinary. As a direct check, normalize each
exterior and list the twelve-bit sign endings of each lower row
whose full weight is two modulo four and whose binary intersection
with each nonfirst upper row is odd. Append these rows in order,
retaining odd intersections with every previous nonfirst row.
This enumerates 192 corners in each case. Checking their column
distances gives two modulo four throughout, and checking their exact
row distances gives zero and two ordinary completions respectively.
These are counts of labelled
completions of each prescribed exterior. The underlying Hadamard
order 20 is classical.
[Fixed panels, row masks, and independent ordinary enumeration](local_join_criterion.md#two-sign-corners-at-order-20) ·
[Exact control data](../tests/test_local_join_criterion.py)

## The distribution of a single lower row

Choose a modular corner uniformly for a fixed exterior. At each
specified lower row exactly \(2^{d-1}\) sign endings occur, all
equally often. The same statement holds for any specified right
column, by transposition.

Let \(U'\) be the image of \(U\) under the prescribed isometry, and
fix one extension \(T_0\). Write \(\mathcal C=(U')^\perp\), an even
binary code of dimension \(d\) supported on the right \(b\) coordinates.
Indeed \(U'\) contains the labels of the first \(a-1\) nonbase columns,
whose pairings read the corresponding coordinates. For a chosen lower
label \(t_i\), put \(w=T_0t_i\). Its possible row words are precisely
\[
                 w+c,\qquad c\in\mathcal C,\quad q(c)+w\cdot c=0.       \tag{3}
\]
Membership in this affine space gives every required pairing with
\(U'\), and the last equation gives the quadratic value. Put
\(r_0=\sum_{j=1}^{a-1}t_j\). This vector, supported on all the bottom
coordinates, is one of the two singular radical vectors of \(U\).
Since \(t_i\cdot r_0=1\), both \(t_i\) and \(w+c\) are independent
of their respective prescribed spaces. The second independence
follows by pairing with \(T_0r_0\). Witt's theorem now applies to
the enlarged map. Moreover, translation by
\(T_0r_0\in\operatorname{rad}\mathcal C\) interchanges the two values
of \(q(c)+w\cdot c\), proving the count in (3). The pointwise
stabilizer of \(U'\) acts transitively on the allowed words by the
same extension argument. Their probabilities are equal.

A physical basis of \(\mathcal C\) consists of the constant \(b\)-word
and the \(d-1\) binary differences of the omitted rows of the first
order-\(b\) donor from one fixed omitted row, with zeros on the left.
These vectors have even weight and pair to zero with every retained
donor difference. The proper-subset independence argument above
applied to the omitted differences relative to a retained base
proves that the \(d-1\) displayed vectors are independent modulo
the constant. Hence the listed basis spans \(\mathcal C\).

For any binary linear functional \(\ell\) on \(\mathcal C\),
\[
 \mathbb E[(-1)^{\ell(c)}]=
 \mathbf1_{\ell=0}+2^{-d}\sum_{u\in\mathcal C}
                            (-1)^{q(u)+w\cdot u+\ell(u)} .
\]
The sum vanishes unless \(\ell\) and \(u\mapsto w\cdot u\) agree on
the two-dimensional radical of \(\mathcal C\), where \(q\) vanishes.
If they agree, the normalized sum has magnitude \(2^{-(d-2)/2}\).
Factor out the radical and evaluate the Gauss sum on its nondegenerate
quotient. The marginal law of any collection of mixed entries involving
this row can thus be determined from (3), or by counting the
\(2^{d-1}\) endings and their integer scores.

## Forcing a whole row of mixed equations

Fix \(0<\epsilon<1/8\). For every sufficiently large \(n\equiv4\bmod8\)
there is an exterior with \(d\asymp n^{7/8+\epsilon}\), and a prescribed
lower row, such that exactly the fraction \(2^{1-d}\) of its modular
corners have that specified row. Every one of these corners satisfies
its \(a\) mixed row equations over the integers. The omitted panel on
the column side can still have the integer inverse required for (2).

Choose the larger Paley order \(b=p+1\) above \(n/2\) at distance
\(\asymp n^{7/8+\epsilon}\), with \(p\equiv n-1\bmod Q\) on the same
dyadic grid. The prime progression estimate used above applies in such
an interval, giving \(8\mid a=n-b\). In this range
\(b^{7/8}(\log b)^{13/8}=o(d)\) and \(d\le b/(\log b)^3\).
The donor-independent one-row construction supplies a signed selection
\(B\) and sign words \(x,y\) satisfying \(Ax+By=0\). It applies to
this Paley donor and to the chosen order-\(a\) matrix.
[One-row construction for arbitrary donors](donor_independent_sign_extension.md)

Independently select the retained labels of the second Paley panel
with its omissions in the half-width interval. Orient each retained
row so that the column of \(C\) at the specified physical index is
\(x\). The row \((x^{\mathsf T},y^{\mathsf T})\) now agrees with its
known left part and is perpendicular to every prescribed upper row
over the integers. After normalization its word has quadratic value
one and the required pairings with the known row words. The prescribed
left entries give its other pairings. It therefore occurs in (3).
Conditioning the uniform modular family on that word proves the
assertion. Orienting the retained rows preserves the omitted-row
lattice property. The two-axis construction treats a further row
and column together. [Two-axis construction](two_axis_score_extension.md)

## Simultaneous exact entries with one defect per planted row

Fix \(0<\theta<1/40\). At every sufficiently large \(n\equiv4\bmod8\)
there is an exterior at the closer split \(d\asymp n^{21/40}\) and
a nonempty family of modular corners with
\(t=\lfloor\theta\log_2 n\rfloor\) specified lower rows. The \(t\)
rows are mutually perpendicular over the integers. Of their \(at\)
inner products with the upper rows, exactly \(t\) are nonzero, one
per lower row and in a different upper row each time. Each has
absolute value \(a\). Every sign corner with the prescribed lower
heads has an obstruction to ordinary completion, as shown below.

Take the Paley-larger split above using a prime interval whose
endpoints are both at distance \(\asymp n^{21/40}\) above \(n/2\).
Choose \(B\) from its order-\(b\) donor and leave \(d\) rows
unused. The first source on \(a\) coordinates will provide the
heads of the designated lower rows. Choose \(t\) nonbase rows of
\(A\) and \(t\) columns of the second Paley donor as follows.

There are \(G=2^{t-1}\) projective sign patterns on \(t\) positions,
identifying a pattern with its negative. On the \(a\) columns of
the chosen rows of \(A\) require each pattern count to be
\(a/G+O(\sqrt n)\). On the \(b\) rows of the chosen columns of
the second donor require counts \(b/G+O(\sqrt n)\). Also require
counts \(|J|/G+O(\sqrt n)\) on a fixed interval \(J\) of \(b/2-O(1)\)
finite labels where omissions are permitted for the integer inverse.
To obtain all three estimates, draw row or column indices uniformly
with replacement. For every pair of distinct objects being counted,
their two projective patterns agree with probability \(1/G\),
because their coordinatewise ratios are balanced and the \(t\)
samples are independent. Thus on any fixed population of size \(s\)
the expected sum of squared deviations from \(s/G\) is \(s(1-1/G)\).
Markov's inequality gives the three stated estimates simultaneously
with positive probability, using a sufficiently large absolute
constant. Repeated labels and the base row of \(A\) can be excluded
at additional probability cost \(O(t^2/a+t^2/b)=o(1)\).

In each projective class delete the excess of its full donor count
over its count on \(A\), choosing all deletions from \(J\). This
excess is \(d/G+O(\sqrt n)\), positive and tending to infinity
because \(\theta<21/40-1/2\). The count on \(J\) exceeds the
required deletions because \(|J|\asymp b\) and \(d=o(b)\). In
the class of the constant pattern and in each of the \(t-1\)
classes with a single minus sign in one of the first \(t-1\)
positions, reserve at least one deleted donor row. For large \(n\)
these classes are distinct. Match the retained rows to the columns
of \(A\) class by class and choose their signs so that the patterns
agree entry by entry. The resulting \(C\) gives the desired heads
at the \(t\) specified physical indices and still satisfies the
omitted-panel lattice condition.

For each specified lower row choose a different omitted row of the
first order-\(b\) donor as its tail. Distinct lower rows are now
orthogonal on each side. On the tail side they are perpendicular to
all retained rows of \(B\). On the head side each is perpendicular
to every upper row other than its own source label, where its inner
product is \(a\). Since \(8\mid a\), all the mixed congruences hold.

To realize the rows in an actual modular square, enlarge the partial
isometry by the \(t\) prescriptions. After dephasing, the quadratic
and polar identities hold by the row distances, the mixed congruences
and agreement with the known left entries. The proposed images are
independent modulo \(U'\). Indeed their right parts, modulo constants,
are differences of \(t\) unused donor rows from the base row. Including
the \(a-1\) retained differences still uses a proper subset of the
\(b-1\) nonbase donor rows, so the earlier independence proof applies.

On the domain, suppose a combination of the \(t\) new physical
labels lies in \(U\). Pair it with \(U^\perp\), whose bottom-coordinate
basis is the transpose version of the code basis following (3), made
from the omitted rows of the second donor. The constant test shows
that the number of coefficients selected is even. Pairing with the
differences between the reserved constant-pattern row and the
reserved single-minus rows gives each of the first \(t-1\)
coefficients individually. Taking binary complements of these
restricted patterns has no effect because their coefficient sum
is even. All coefficients are therefore zero. Witt's theorem
extends the enlarged prescription. Every resulting modular square
has the stated \(t(a-1)\) exact mixed entries and squared mixed error
\(ta^2\) on the designated rows.

**Why the remaining defects cannot be repaired with these heads.**
For a head equal to row \(i\) of \(A\), an ordinary tail \(y\)
would satisfy \(By=-a e_i\). Put \(v=-B_{i,*}^{\mathsf T}\).
Then \(v^{\mathsf T}y=a\), so \(y-v\) has support \(d/2\).
On the retained donor rows its transform is \(d e_i\). Its full
Paley transform consequently has at most \(d+1\) nonzero entries.
The prime Paley uncertainty bound would give
\(d/2+d+1\ge b/2\), impossible when \(3d+2<b\). Switching signs
in a prescribed row gives the same conclusion. This many-line
construction measures how many exact equations can coexist with
those forced defects. Its exterior cannot yield an ordinary
completion. [Prime Paley uncertainty bound](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions)
