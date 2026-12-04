# Fourier tests and an obstruction to completing four cyclic sign words

Can the four words with two intervals of zero correlation be made
exact at all shifts? On the mask below, tying the two sign
orientations outside a single exceptional site rules this out.
Once eleven short correlations vanish, at least \(r/132-O(1)\)
middle correlations are \(8\bmod16\). Allowing the orientations to
vary independently removes the sign recurrence responsible for this
bound. Any full solution on these axes would then require a positive
proportion of changes in their relative sign across one pattern period.
[The eleven-shift bound](#eleven-initial-zeros-force-nonzero-middle-correlations) ·
[Independent orientations](#how-much-the-independent-orientations-must-change)

A different construction with four symmetric words meets all the
correlation congruences modulo sixteen at every sufficiently large
odd length. It keeps the prescribed row sums and also makes the
correlations vanish at any chosen set of at most
\(c(m/\log m)^{1/4}\) shifts.
[Symmetric construction](symmetric_cyclic_correlations.md) ·
[Exact shifts on the same words](symmetric_cyclic_correlations.md#prescribing-exact-shifts-while-keeping-all-the-congruences)

Fix a positive integer \(Q\). For every sufficiently large odd length
\(m=2r+1\) and every four odd integers \(g_i\) with \(\sum g_i^2=4m\),
there are four sign words of length \(m\) with these sums. Write
\(R(\ell)\) for their combined cyclic autocorrelation at shift \(\ell\).
The same four words satisfy
\[
 \begin{aligned}
 R(\ell)&=0 &&(1\le\ell\le c_Q r^{2/5}
                  \quad\text{or}\quad \lceil r/2\rceil\le\ell\le r),\\
 8&\mid R(\ell) &&(1\le\ell\le r),\\
 0&=\sum_{\ell=1}^r R(\ell)
       (\xi^\ell+\xi^{-\ell}) &&(\xi^Q=1).
 \end{aligned}                                                     \tag{1}
\]
Here \(c_Q>0\) and the threshold in \(m\) depend only on \(Q\). The
last line says that the middle correlations sum to zero in each
pair of opposite residue classes modulo \(Q\). It applies also when
\(Q\) and \(m\) share prime factors. The initial interval may more
generally be replaced by the prescribed shifts in the
[sign-interchange theorem](singleton_wrap_correlations.md#extending-the-initial-interval-by-filtering-two-golay-words),
with its size constant allowed to depend on \(Q\).

## Preparing the residue classes

Use the [singleton-wrap construction with prescribed word sums](singleton_wrap_correlations.md#the-entire-upper-half-of-the-shifts-with-prescribed-sums).
Its halfword consists of signed coordinate vectors \(x_t\in\mathbb Z^4\),
\(1\le t\le r\). Write \(X(z)=\sum x_tz^t\). The construction gives
a centre \(v\) with one signed coordinate in each of two planes, a
pivot \(j\in\{1,2\}\), and a vector \(\Delta\) supported in the
positive plane. Fix the pivot sign. In these coordinates the physical
word sums prescribe \(X(1)\), and \(b=2X(1)+v\) has squared norm
\(2m\). The Laurent polynomial and its norm are
\[
 Y=2X+v+\Delta(z^j-z^{-j}),\qquad
 Y^*Y=2m+\tfrac12\sum_{\ell=1}^r R(\ell)(z^\ell+z^{-\ell}).
                                                                    \tag{2}
\]
The star inverts \(z\) and transposes the vector. This is an identity
before any cyclic reduction. [Derivation of (2)](singleton_wrap_correlations.md#the-entire-upper-half-of-the-shifts-with-prescribed-sums)

We need many sites of each axis in each residue modulo \(Q\).
Start with the positive prefix through \(A\), where \(A\) is one of
\(\lfloor r/2\rfloor-1,\lfloor r/2\rfloor\) as fixed by the plane-count
parity. Replace its final portion by \(Q\) sections of the pattern
\(2j\) negative sites followed by \(2j\) positive sites. Each section
uses the same multiple of \(Q\) full repetitions. Separate successive
sections by one extra positive site. Choose the repetition count so
the total length, separators included, belongs to \([r/9,r/8]\).
The possible lengths have fixed spacing \(4jQ^2\), so this is possible
for all sufficiently large \(r\).

The section starts advance by one modulo \(Q\). At interior sites
of the pattern the two positions at distance \(j\) on either side
have opposite mask signs. The construction therefore assigns each
site there to the centre axis of its mask plane. One can discard the
first and last full repetitions of every section. At any fixed
remaining offset in a repetition the \(Q\) translated sections
together hit all \(Q\) residues. Both centre axes thus have
\(\gg_Q r\) sites in each residue. Both spare axes have an unbroken
interval of length \(\gg r\) in the constant prefix or suffix.

All patterned negative runs still have length \(2j\) and positive
neighbours of length at least \(2j\), so every patterned negative
site remains on its centre axis. The positive and negative axes
have the same support bounds used for the upper zeros. The inserted
positive sites change neither the evenness of the number of negative
sites before \(A\) nor the endpoint mask bits used to determine
the two centre-count parities. The finitely many signs near the pivot
and the terminal equations can be fixed as in the original proof.
Each of the four axis populations then has the parity of its required
total and more than enough sites for any required total of size
\(O(\sqrt r)\). Choose reference signs with those four totals.
In (2) they give \(8\mid R(\ell)\) at every nonzero shift. Evaluation
at one gives \(\sum_{\ell=1}^rR(\ell)=0\).

## Correcting the norm at two

Work in \(D=\mathbb Z_2[z]/(z^Q-1)\) with augmentation
\(f\mapsto f(1)\). Set \(Y_0=Y\) in this ring. The coordinate \(u\)
corresponding to the centre in the negative plane is the constant
one modulo two, since \(\Delta\) vanishes on the plane. It is a unit
in \(D\) for every \(Q\), by the convergent geometric series. Equation
(2) represents the initial error by a trace,
\[
 2m-Y_0^*Y_0=2^k(H+H^*),\qquad
 k=2,\qquad H=-\sum_{\ell=1}^r (R(\ell)/8)z^\ell,qquad H(1)=0.
\]
At any stage solve \(u^* h=H\) in \(D\), and add \(2^k h\) to that
coordinate. Its augmentation is unchanged because \(h(1)=0\). The
linear term removes the displayed error exactly. The new error is
\(-2^{2k}h^*h\), of the same form with exponent \(2k-1\) and
half-trace \(-h^*h\). The coordinate remains one modulo two. Since
\(2,3,5,9,\ldots\) tends to infinity, the corrections converge to
\(Y_2\in D^4\) with norm \(2m\), augmentation \(b\), and coefficient
residues \(Y_2\equiv Y_0\pmod4\). In every cyclotomic component at
two, the distinguished coordinate is still a unit. No division by
the order of the cyclic group enters this step.
[Finite ring and physical-sign checks](../tests/test_singleton_wrap_spectral.py)

## Integral representations with prescribed local coordinates

For \(d\mid Q\) put \(E_d=\mathbb Q(\zeta_d)\), and write \(F_d\)
for its maximal real subfield. At \(d=1\) prescribe the global answer
\(b\) exactly. For \(d=2\), when it occurs, take the four-square lattice
over \(\mathbb Z\). For every \(d>2\) use the rank-eight quadratic
lattice \(\mathcal O_{E_d}^4\) over \(\mathcal O_{F_d}\), with form
\(\sum_i y_i\bar y_i\). It is positive definite at every real place.
We will represent \(2m\) in each of these fixed lattices.

At places over two use the evaluation of \(Y_2\), with its residue
prescribed modulo the two-part of \(4Q\). At each odd rational prime
\(l\mid Q\), write \(a=v_l(Q)\). We need the constant vector \(b\)
modulo \(l^a\) in *every* field component, since the trivial component
has already been fixed. A constant local four-square vector with
this congruence and norm \(2m\) can be taken of content at most
\(l^a\), in the sense that its minimum coordinate valuation is at most
\(a\). If some coordinate of \(b\) has valuation below \(a\), use \(b\).
Otherwise \(l^{2a}\mid2m\). Over \(\mathbb Z_l\) the four-square
form is split: its nondegenerate reduction has square discriminant
and two hyperbolic planes, and the splitting lifts at odd residue
characteristic. A hyperbolic plane represents every local integer
primitively. Multiply a primitive vector of norm \(2m/l^{2a}\) by
\(l^a\). The resulting four coordinates have the required zero
residues. In each extension the bound on their content is multiplied
in valuation by at most the fixed ramification index. This gives
bounded imprimitivity even when all four prescribed word sums carry
large prime powers.

At all remaining odd places one may extend a primitive four-square
representation over the rational local integers as a constant
four-vector. It remains primitive and has the required hermitian
norm. At every auxiliary odd prime outside \(2Q\) the orthogonal
complement of the local unary representation is isotropic. In rank
four its hyperplane meets a totally isotropic plane of the split
four-square form in a line. In rank eight the complement has dimension
seven, so is isotropic over the nonarchimedean local field of odd
residue characteristic.

Schulze-Pillot’s Theorem 8 now applies whenever the valuation of the
target at a fixed auxiliary place is bounded and its unary minimum
is sufficiently large. Its remark (i) permits the congruences just
specified away from that auxiliary place. A rational positive integer
\(N\) gives unary minimum \(N^{[F_d:\mathbb Q]}\), since every nonzero
algebraic integer has absolute field norm at least one. The local
content bounds, fields and congruence depths are fixed by \(Q\);
there are finitely many residues at those depths. The thresholds
can thus be chosen independently of the word sums and of the
reference signs.
[Schulze-Pillot, Theorem 8 and Remark (i)](https://arxiv.org/pdf/0804.2158#page=6)

Here are the two auxiliary primes that handle arbitrary \(m\).
Fix an odd prime \(p\nmid 2Q\) and write \(m=p^{2e}m_0\) with
\(v_p(m_0)\le1\). At all places dividing \(2Q\), scale the local
vectors already obtained for \(2m\) by the unit \(p^{-e}\). They
now represent \(2m_0\) with the same imprimitivity bounds. At other
odd places choose primitive representations for the new target.
Take a place over \(p\) as auxiliary in each field: it is unramified,
so the target discriminant has valuation at most one. There is a
common threshold \(B_Q\) such that for \(m_0>B_Q\) all these lattices
represent \(2m_0\) with the scaled congruences. Multiplication by
\(p^e\) restores the required norm and residues. Only nontrivial
components were scaled: for the final trivial component use \(b\).

Choose a second odd prime \(p'>B_Q\) outside the divisors of \(2Qp\).
When \(m_0\le B_Q\), the prime \(p'\) exceeds \(m_0\) and differs
from \(p\), so \(v_{p'}(2m)=0\). Use a place over \(p'\) and
the original local vectors for target \(2m\). The same theorem applies
for all sufficiently large \(m\) in this remaining set. When \(Q=1\)
there are no nontrivial field components to construct.

## Inversion and the sign words

Let \(y_d\) be the integral vectors from the preceding step, with
\(y_1=b\). For each residue \(h\bmod Q\), take the vector
\[
 L_h=\frac1Q\sum_{d\mid Q}
      \operatorname{Tr}_{E_d/\mathbb Q}(y_d\zeta_d^{-h}).
\]
The numerator is integral. At each odd \(l\mid Q\) it agrees
modulo \(l^{v_l(Q)}\) with the numerator for the constant group-ring
vector \(b\). Thus the inverse coefficient is integral there. At two,
the congruence with all evaluations of \(Y_2\) modulo
\(2^{2+v_2(Q)}\) survives division by \(Q\) as a congruence modulo
four between coefficients. Therefore \(L=\sum_hL_hz^h\) belongs to
\(\mathbb Z[C_Q]^4\), has \(L(1)=b\), and is congruent to \(Y_0\)
modulo four. Every component has norm \(2m\), so \(L^*L=2m\).
At every complex embedding each scalar entry of \(y_d\) has absolute
value at most \(\sqrt{2m}\). The inverse is an average over the
\(Q\) individual roots, giving \(|(L_h)_i|\le\sqrt{2m}\).

In the integral group ring define the class totals
\[
 X'=\tfrac12\bigl(L-v-\Delta(z^j-z^{-j})\bigr).
\]
They are integers with the reference parities, have the same
augmentation \(X(1)\), and each is \(O(\sqrt r)\). In every one of
the \(4Q\) physical bins the capacity is \(\gg_Q r\), so these signed
totals are attainable with the fixed pivot and terminal orientations.
The [prescribed-shift theorem](singleton_wrap_correlations.md#extending-the-initial-interval-by-filtering-two-golay-words)
allows exactly these bin totals: switch centres are taken in one
residue, and the final compensation stays in each affected bin.
For the initial interval of \(K\) shifts its numerical condition is
\(K^{3/2}(4K+1)\le c(Q)r\), which holds for
\(K\le c_Q r^{2/5}\) after choosing \(c_Q\) small enough. For the
resulting physical halfword, (2) agrees with \(L\) on the entire
grid, proving (1).

Finally let \(Q_j=\operatorname{lcm}(1,\ldots,j)\). Choose thresholds
\(r_j\) strictly increasing to infinity so that the fixed-grid theorem
applies beyond \(r_j\) and \(1/\log r\le c_{Q_j}\) there. For
\(r_j\le r<r_{j+1}\) the construction at \(Q_j\) gives a single
quartet passing all roots of orders at most \(j\), all shifts up to
\(\lfloor r^{2/5}/\log r\rfloor\), and the entire upper half.
The cutoff in root order tends to infinity. Its rate is not supplied
by the fixed-field representation theorem.

## A positive run detects an integral obstruction

The following local parity test distinguishes the two pivots in (1). For
the first pivot, **no choice of signs gives a Hadamard matrix**.
At least \(r/36-O_Q(1)\) of the positive half-shifts have nonzero
correlation. The same mask still passes the fixed-grid tests in (1).

Consider a positive run of length \(2j\) inside a regular section.
Pair its first \(j\) sites with its last \(j\) sites, and write
\(u,u+j\) for one such pair. Discard runs within \(6j\) of the
start or end of the patterned interval or a separator. Let \(P\)
be the length of the constant positive prefix. Thus
\(P+4j<u<A-4j\). In the [lag formula](singleton_wrap_correlations.md#cancelling-the-initial-shifts-without-losing-the-terminal-interval)
write \(R(s)/8=C_x(s)+B_s/2\). The parity of \(C_x(s)\) counts
the pairs on the same axis at distance \(s\), regardless of their signs.

For \(s=u,u+j\) the only possible positive-centre pairs have
their lower site at \(j\) or \(2j\). These are precisely the
early positive-centre sites. All others on that axis lie between
\(P-j+1\) and \(A\), an interval of diameter less than \(u\).
Of \(u+j,u+2j,u+3j\), only the first is positive, so the two
counts on the positive centre axis are respectively one and zero.
The negative centre axis has diameter less than \(u\). The negative
spare axis is the full suffix of length \(L=r-A-j\), so its counts
are \(L-u,L-u-j\) and their sum has parity \(j\).

The positive spare sites lie in the long prefix or in a widened
positive run at a separator. Each widened run has length \(2j+1\),
with one spare site at its middle. No two prefix sites, and no two
separator sites, are \(u\) or \(u+j\) apart. For a separator site
\(w\), either both \(w-u,w-u-j\) belong to the ordinary spare
prefix or neither does. Their upper bounds are \(A-P<P-j\), and
whenever they are positive they are past the early exceptional
sites by the exclusion around \(w\). This axis contributes equally
at both shifts. Thus \(C_x(u)+C_x(u+j)\equiv1+j\bmod2\).

Both tested sites are on the positive centre axis. If their
orientations are \(\sigma_u,\sigma_{u+j}\), the centre and
exceptional terms give
\[
 B_u=c\sigma_u+d\sigma_{u+j},\qquad
 B_{u+j}=c\sigma_{u+j}-d\sigma_u
\]
for fixed \(c,d\in\{\pm1\}\). Only one of \((c+d)/2,(c-d)/2\)
is nonzero. Consequently \((B_u+B_{u+j})/2\) is odd, and
\[
              R(u)+R(u+j)\equiv 8j\pmod{16}.                    \tag{3}
\]
At \(j=1\) one shift in each pair is \(8\bmod16\). The pattern
has length at least \(r/9\), with one positive pair per four
regular sites and \(O_Q(1)\) discarded pairs. This proves the
lower bound. At \(j=2\), (3) allows both shifts to vanish.
[Physical dot products for both pivots](../tests/test_singleton_wrap_corrections.py)

The second pivot is available for **every admissible tuple of sums**
at the lengths covered by (1). Let \(W=\operatorname{diag}(H_2,H_2)\)
and write \(s=Wg/2\). Each coordinate plane has one odd and one
even entry because the two entries of \(g\) in that plane are odd.
On each odd coordinate choose a centre sign \(v_i\equiv s_i\bmod4\)
and put zero on the other coordinate. The required halfword totals
\(z=(s-v)/2\) are integral and their two centre entries are even.
Moreover \(\|s\|^2=2m\) gives \(r=\|z\|^2+v\cdot z\), so the four
population parities sum to \(r\bmod2\). These are the conditions for
the second pivot in the original mask. Equation (3) alone leaves
full cancellation on this pivot undecided.

## Eleven initial zeros force nonzero middle correlations

For either pivot \(j=1,2\), suppose that
\(R(2j)=R(4j)=\cdots=R(22j)=0\).
Then at least \(r/132-O(1)\) shifts in
\[
                  I=[\lceil r/6\rceil,\lfloor r/3\rfloor]
\]
have \(R(s)\equiv8\bmod16\). In particular the same words that
attain (1) have this many individual failures for all sufficiently
large \(r\) at every fixed \(Q\). No signing with the two orientations
tied away from the exceptional site gives full cancellation at either
pivot. The argument also covers the original one-section mask with a
shorter patterned interval, since only \(W\le r/8\) is used below.

Write \(W=A-P\) for the total length of the patterned interval,
including the \(Q-1\) extra positive sites. Thus \(r/9\le W\le r/8\)
and \(W\equiv Q-1\bmod2\). The ordinary positive spare sites in the
prefix are exactly \([1,P-j]\setminus\{j,2j\}\). Indeed, before the
last \(j\) sites of the prefix, the folded distances to the exceptional
site give two contributions to the axis-selection bit except at
\(j,2j\), where there is just one. The last \(j\) sites lie on the
centre axis. In the patterned interval all runs have length \(2j\)
except for the \(Q-1\) positive runs of length \(2j+1\) at the
section boundaries. The positions \(j\) steps to either side of
the middle of such a run are both positive, leaving precisely its
middle site on the spare axis. Each other site has neighbours of
opposite mask signs at these offsets.

For \(s\in I\), the ordinary positive spare prefix contributes
\(P-j-s-2\) matching-axis pairs at distance \(s\). Each hole removes
one pair starting there; no pair ends there. Every spare site \(u\)
in a widened run contributes one more, since \(2j<u-s\le P-j\).
These inequalities follow from \(P\ge3r/8-O(1)\), \(u\le A\le r/2\)
and \(s\in I\). No two widened-run sites can pair at such a distance,
since \(W<\min I\). The long negative spare suffix contributes
\(r-A-j-s\) pairs. Both centre axes contribute zero. The negative
centre support and the late positive centre support each have diameter
at most \(W+2j<\min I\). The two early positive centre sites \(j,2j\)
are less than \(\min I\) apart and farther than \(\max I\) from the
late positive centre support. These comparisons hold for both pivots
for all sufficiently large \(r\). Hence the aperiodic halfword
correlation has sign-independent parity
\[
 C_x(s)\equiv (P-j-s-2)+(Q-1)+(r-A-j-s)\equiv r\pmod2.
\]

The sites \(s-j,s,s+j\) are all ordinary positive spare sites. Write
\(x_t=\sigma_t e\) there. The centre has no component on \(e\),
and the special term in \(R(s)/8=C_x(s)+B_s/2\) reduces to
\(B_s=(\Delta\cdot e)(\sigma_{s+j}-\sigma_{s-j})\), with
\(\Delta\cdot e=\pm1\). Thus at any \(s\in I\) where \(16\mid R(s)\)
we have
\[
                      \sigma_{s+j}=(-1)^r\sigma_{s-j}.
\]
Put \(\eta=(-1)^r\) and \(f(z)=\sum_{a=0}^{11}\eta^a z^{2ja}\).
Taking the constant coefficient of \(f^*fY^*Y\) in (2), the eleven
zero correlations give total squared coefficient norm \(24m\) for
\(fY\). For each \(t\) with \(t,t-22j\in I\), all twelve sites
\(t-2ja\) lie on the same axis \(e\), with coefficients \(2\sigma_{t-2ja}\)
in \(Y\). If the eleven shifts \(t-j,t-3j,\ldots,t-21j\) all pass
the divisibility test, those coefficients add with the filter signs
to \(24\sigma_t e\). At most \(24m/24^2=m/24\) such windows can pass.

Let \(D\) count the shifts \(s\in I\) where \(16\nmid R(s)\).
There are \(|I|-22j\) windows, and each failing shift belongs to
at most eleven. Consequently
\[
                 D\ge\frac{|I|-22j-m/24}{11}
                    \ge\frac r{132}-O(1).
\]
All correlations are multiples of eight, so every counted shift has
the claimed residue modulo sixteen. The obstruction uses the common
orientation in the two planes away from one pivot and the spare-axis
supports of this mask. General singleton wraps allow other choices.

## How much the independent orientations must change

Now allow the sign in the other plane at each positive site to vary
independently. The occupied plane supplies the sum of the two
reflected physical columns, so these changes preserve the word sums.
Keep the axes of the mask fixed. Any full solution at these axes
must change the relative orientation between sites \(t\) and \(t+4j\)
at \(\gg_Q r\) positive sites of the same mask and unused axis.
In particular, changing the orientation on a bounded number of
intervals cannot repair this mask.

For the calculation use \(\mathbb F_2[C_m]\) and
\(b_t=z^t+z^{-t}\). Partition the positive sites into four sets
\(U_i\) according to their mask and their axis in the unused plane.
Put \(A_i=\sum_{t\in U_i} b_t\). To compare given orientations with
the tied reference having the same occupied signs, put
\(V_i=\sum_{t\in U_i\ {\rm flipped}}b_t\) and define
\[
 E=\sum_i(A_i V_i+V_i^2).
\]
Its coefficient at \(s=1,\ldots,r\) is the change in \(R(s)/8\)
modulo two. Indeed a pair \(t,u\) from the same set contributes at
the two folded displacements \(t-u,t+u\). It changes parity when
exactly one sign flips. Multiplying \(b_t A_i\) gives these
displacements and their negatives. The additional \(b_t^2\)
removes the spurious self-pair. This also gives a linear test for
the existence of orientations passing every lag modulo sixteen
when the occupied signs are fixed. [Exact solver](../code/singleton_orientation_lift.py)

Write \(T=4j\) and let \({\rm wt}\) count nonzero coefficients on
the cycle. Each \(A_i\) consists of constant runs and \(Q\)
sections periodic with period \(T\), together with their reflections
and the bounded exceptions at the pivot. Consequently
\({\rm wt}((1+z^T)A_i)=O(Q)\), by counting the \(T\) positions
next to each section boundary. Put
\(\mathcal V=\sum_i {\rm wt}((1+z^T)V_i)\). In characteristic two,
\[
 (1+z^{2T})E=\sum_i
    \big((1+z^T)A_i\big)\big((1+z^T)V_i\big)
           +\sum_i\big((1+z^T)V_i\big)^2 .
\]
Convolution multiplies the weight bounds, and squaring merely
doubles the indices. Hence \({\rm wt}((1+z^{2T})E)=O(Q\mathcal V)\).

In \(I\) write the occupied sign as \((-1)^{x_t}\). If all physical
correlations vanish, then \(x_{s+j}+x_{s-j}=r+E_s\bmod2\), by the
tied-reference calculation. Summing eight successive steps from
\(t\) to \(t+16j\) pairs the eight values of \(E\) at separation
\(8j=2T\). There are at most \(4\,{\rm wt}((1+z^{2T})E)\) exceptions
to \(x_t=x_{t+16j}\) when the entire segment lies in \(I\).

Apply \(f=\sum_{a=0}^{95}z^{16ja}\) to the four *physical* words on
\(C_m\). Full cancellation gives squared coefficient norm \(4m\cdot96\).
At all but \(O(Q\mathcal V)+O(1)\) endpoints in \(I\), the 96 terms of
the first physical row agree, since one exceptional step affects at most
95 endpoints. Each such endpoint contributes \(96^2\) to that norm.
It follows that \(|I|-O(Q\mathcal V)-O(1)\le4m/96\).
As \(|I|=r/6+O(1)\) and \(4m/96=r/12+O(1)\), this forces
\(\mathcal V\gg r/Q\). Apart from \(O(Q)\) boundary crossings and
the reflected copies, these are changes of relative sign between
sites \(T\) apart in the same set \(U_i\). This proves the claim for
fixed \(Q\).

### Testing the row sums together with all the parity equations

The unused-plane test fixes the occupied signs. These too can be
chosen before testing the exact correlation equations. Let \(U\)
be the span over \(\mathbb F_2\) of the unused flip columns on the
\(r\) positive lags and let \(\pi\) be the quotient map. For a
site \(t\) in an occupied mask/axis set with indicator polynomial
\(A\), its occupied-sign flip column is
\[
       W_t=b_t A+b_t^2+\gamma_t b_t .
\]
Here \(\gamma_t=1\) if the axis agrees with the centre axis of its
plane and zero otherwise. The first two terms count the pairs as
above. Flipping the occupied sign also negates the centre contribution
at lag \(t\) when \(\gamma_t=1\). Starting with orientations that
pass the modulo-eight condition, all these flips preserve it.

In an occupied set of \(N\) sites, the required signed sum fixes
the number \(c\) of negative signs. Group its sites by the label
\(\pi(W_t)\). If there are \(H\) distinct labels and
\(\min(c,N-c)\ge H\), any selection of the parities of the \(H\)
negative counts can be realized provided their sum is \(c\bmod2\).
Indeed the smallest admissible counts, zero or one, sum to at most
\(H\). The largest admissible counts sum to at least \(N-H\).
Adding two at a time fills every intermediate total of the correct parity.

Consequently, when this condition holds in all occupied sets,
existence of orientations with the given sums and \(16\mid R(s)\)
at every shift is decided by one linear system on the labels. Use
one variable per nonempty label in each set, four equations for the
parities of the numbers of negative signs, and the quotient syndrome
obtained by starting with all occupied signs positive. Once those
signs are assigned, the unused columns solve the remaining equations
in \(U\). In particular \(H\le 2^{r-\dim U}\), so a small quotient
requires only a small number of each sign in a set.

When a set falls below the capacity bound, the solver counts the less
frequent sign explicitly. For a label occurring \(n\) times it tries
each feasible count from zero to \(n\). After each label it retains
one assignment for every pair consisting of the count so far and the
resulting parity vector, reduced modulo the columns of the sets that
meet the bound. A label contributes its column precisely when its
count is odd. If positive signs were counted, subtracting their counts
from the label populations gives the negative counts. The solver
combines the attainable vectors from the small-capacity sets, then
solves the remaining linear system. A successful assignment is
checked against the four physical row sums and every cyclic
correlation modulo sixteen. This gives an exact decision for the
fixed axes even below the bound, although the number of distinct
parity vectors can grow exponentially. At length 773 the test
succeeds with row sums \((29,17,21,39)\) on a reference where
changing only the unused signs is provably insufficient.
[Joint orientation solver](../code/singleton_orientation_lift.py) ·
[Physical checks and exhaustive length-11 comparison](../tests/test_singleton_orientation_lift.py)

## A single prime test that would give the full matrix

Fix \(m\), a mask of the preceding form and a reference \(Y\).
Take any prime \(p>r+4\), put \(\zeta=\zeta_p\), and set \(s=Y(1)\).
A full solution with these axes, the common orientation away from
the pivot, the prescribed pivot sign and the prescribed sums exists
if and only if there is \(b\in\mathbb Z[\zeta]^4\) with
\[
  \sum_i b_i\overline{b_i}=2m,\qquad
  b\equiv Y(\zeta)\pmod4,\qquad b\equiv s\pmod{1-\zeta}.       \tag{A}
\]
In a full solution the terminal equations hold automatically.

Necessity follows by evaluation. Conversely write
\((b-Y(\zeta))/4=f(\zeta)\) with integral polynomial coordinates.
The last congruence gives \(f(1)=0\bmod p\), since
\(\mathbb Z[\zeta]/(1-\zeta)=\mathbb F_p\). Subtract a multiple of
\(\Phi_p\) in each coordinate to get \(f(1)=0\) exactly. Then
\(Z=Y+4f\bmod(z^p-1)\) agrees with \(b\) at \(\zeta\) and with
\(s\) at one. Its squared norm is \(2m\) at all \(p\)-th roots.

Parseval gives \(2m\) for the sum of the squared integer coefficients
of \(Z\). The reference attains this same sum and each coefficient
already has least absolute value in its class modulo four. Each
ordinary occupied site contributes one \(\pm2\). At \(j\) the
two positive-plane entries are those of \(p_j+q_j\), at \(-j\)
they are those of \(p_j-q_j\), and the centre entries come from
\(v\). These have magnitude at most one. The interval \([-j,r]\)
has distinct residues modulo \(p\). Equality of the sums of squares
forces \(Z\) to attain every individual minimum. All occupied sites
and axes are preserved, every odd coefficient is fixed, and the
remaining choices of \(\pm2\) give genuine signs.

Each coordinate support has diameter at most \(\lfloor r/2\rfloor+2\).
Both positive axes lie in \([-j,A]\), the negative centre axis in
\([0,A+j]\), and the negative spare axis in \([A+j+1,r]\), where
\(\lfloor r/2\rfloor-1\le A\le\lfloor r/2\rfloor\).
No two lags of the ordinary squared norm fold together on the
\(p\)-grid. Its constant value there forces every nonconstant
Laurent coefficient to vanish. The four physical sign words then
give a real Hadamard matrix of order \(4m\).

## Allowing denominators at one chosen prime

For every such \(m\) and \(p\), and every odd prime \(l\ne p\),
equations (A) have a solution over \(\mathbb Z[1/l,\zeta]\), with
the congruences interpreted in that ring. This allows the field and
its degree to grow with \(m\).

Put \(E=\mathbb Q(\zeta)\), \(K=E\cap\mathbb R\), and view
\(\sum b_i\overline{b_i}\) as a quadratic form of rank eight over
\(K\). Start with the rational vector \(s\) of norm \(2m\).
At each place over two the dyadic construction gives a local vector
of the same norm in the required class modulo four. At the place
over \(1-\zeta\), use \(s\) itself. At all other finite
places outside \(l\), it suffices to stay in the integral lattice.

At a dyadic place, Witt's extension theorem moves \(s\) to the
chosen local vector. A reflection in its perpendicular complement
allows determinant one. The complement has dimension seven over
a finite extension of \(\mathbb Q_2\), hence contains a hyperbolic
plane. Its special orthogonal group realizes every spinor norm:
compose reflections in two vectors of norms \(1\) and \(a\) in
that plane, for any \(a\ne0\). Composing with an element of this
stabilizer makes the spinor norm trivial, so the local motion lifts
to the spin group.

At a place above \(l\) the rank-eight space is again isotropic.
Strong approximation for the spin group away from this place
therefore supplies one \(K\)-rational motion satisfying all the
given open local conditions. At the dyadic places approximate the
chosen motions sufficiently to preserve their residues. At the
prime over \(p\) use a neighbourhood of the identity preserving the
class of \(s\). At the other finite places outside \(l\) require
the motion to stabilize the lattice. Its image of \(s\) is the
claimed solution. [Schulze-Pillot, Theorem 9.15](https://www.math.uni-sb.de/ag/schulze/rsp_lecturenotes_quadraticforms.pdf#page=134)

At either pivot, for all sufficiently large \(m\) in this fixed
mask family, (A) has no integral solution. Such a solution would give
zero at every shift, contradicting the eleven-shift obstruction. Yet
(A) is soluble after inverting each allowed prime separately. The
fixed-grid argument has a threshold depending on the field and its
congruences. The one-prime result meets the exact norm and congruences
at the required grid size, but permits powers of \(l\) in the
denominator. For example \(2/l\equiv2\bmod4\) in \(\mathbb Z[1/l]\),
although \(2/l\) has smaller magnitude than either integer of least
magnitude in that class. This is where recovering signs uses integrality.
