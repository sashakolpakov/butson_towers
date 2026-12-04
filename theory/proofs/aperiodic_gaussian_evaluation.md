# Making the fourth residual a Gaussian norm at \(i\)

At every sufficiently large odd length \(m\), the three binary words
in the [real fourth-word construction](aperiodic_real_completion.md)
can be chosen so that their residual
\[
                Q(w)=4m-\sum_{a=0}^2|f_a(w)|^2
                  \qquad (|w|=1)
\]
is the norm of a Gaussian **integer** at \(w=i\). The same words have
the specified squares at \(1,-1\), uniform residual
\(Q(w)=(1+o(1))m\) on the entire circle, and highest autocorrelation
coefficient \(-1\). In fact one can choose a fourth binary reference
word \(f_3\) so the four powers sum to \(4m\) at all four fourth roots
of unity. The theorem concerns those four evaluations. A single
polynomial factor with the required norm at every point on the circle
is a separate condition.

We use the symmetric order-four Walsh matrix \(W\), with first column
\(\mathbf1=(1,1,1,1)^{\mathsf T}\) and \(W^{\mathsf T}W=4I\).
Take a length-\(m\) ultraflat sign polynomial \(U\) and negate it if
necessary to make \(U(1)>0\). Let \(s=\operatorname{sgn} U(-1)\).
In particular \(U(i)\ne0\) for large \(m\).
[Two-sided ultraflat theorem and its formalization status](three_binary_cyclic_streams.md#the-real-completion-and-the-binary-distribution)

## The two endpoint vectors

Choose an even \(z_0=\sqrt m+O(1)\) just below \(\sqrt m\) for
which \(m-z_0^2\not\equiv7\pmod8\). The two even classes modulo
four have squares 0 and 4 modulo eight, so at least one choice works.
By the three-square theorem write
\[
                 m=z_0^2+z_1^2+z_2^2+z_3^2
\]
with \(z_j=O(m^{1/4})\) for \(j=1,2,3\). At least one small coordinate
is odd. The desired four sums at one are \(g=Wz\). At minus one
we want \(g'=Wz'\) with entries \(s\sqrt m+O(m^{1/4})\).
For a binary word of odd length its alternating sum must be congruent
to its ordinary sum modulo four at \(m\equiv1\pmod4\), and to its
negative at \(m\equiv3\pmod4\). Start with \(z'=sz\). If its Walsh
values have the wrong congruence, negate one small odd coordinate
of \(z'\). This changes all four residues by two, so the endpoint
compatibility now holds. Each coordinate of \(z'\) is still one of
\(z_j,-z_j\).

Put \(v=(z+z')/2\) and \(w=(z-z')/2\). Both are integral and
\(\|v\|^2+\|w\|^2=m\). The desired sums on the even and odd sites
are the vectors \(A=Wv\) and \(B=Ww\), respectively.

## Four residue classes of sites

For \(0\le h<4\) let \(n_h\) be the number of indices
\(0\le j<m\) congruent to \(h\bmod4\). Suppose the four values at
\(i\) are \(x+iy\), with \(x,y\in\mathbb Z^4\). The only possible
vectors of signed sums on these four classes, in order, are
\[
            (A+x)/2,\quad (B+y)/2,\quad (A-x)/2,\quad (B-y)/2 .
\]
These are integral with the required parities precisely when
\[
        x\equiv2n_0\mathbf1-A\pmod4,\qquad
        y\equiv2n_1\mathbf1-B\pmod4 .
\]
For example, the first condition gives the parity \(n_0\) in class
zero; the endpoint choice gave \(A\equiv(n_0+n_2)\mathbf1\pmod2\),
so class two then has parity \(n_2\) as well. The other pair works
the same way.

Seek \(x=Wu,\ y=Wt\). Sufficient initial residues for their
preimages are
\[
          u\equiv2n_0e_0-v\pmod4,\qquad
          t\equiv2n_1e_0-w\pmod4.                             \tag{1}
\]
For each small index \(j=1,2,3\), one of \(v_j,w_j\) is zero.
In the corresponding one of \(u_j,t_j\) reserve a free multiple
of four. If both vanish, reserve either. The other three small
coordinates will have fixed residues, at least one of them odd.

The sum of the eight squared residues in (1) already equals
\(m\bmod4\). If it differs from \(m\bmod8\), change by two both
an odd small residue and the zeroth residue in the same four-vector.
The latter was even since \(z_0\) is even. These changes add four
to the sum of squares modulo eight. They preserve that vector's
Walsh output modulo four: each output entry changes by two times
the sum of two signs. The three reserved multiples of four were
untouched. Call the resulting residue classes the chosen classes.

## An exact sum of eight squares near the desired phase

View \(\theta=U(i)/|U(i)|\) as a unit vector in the real plane.
Choose \((u_0,t_0)\) in its two classes modulo four within distance
three of \((\sqrt m-100)\theta\); rounding each coordinate to its
nearest representative costs at most two. Two of the three constrained
small coordinates take bounded representatives, leaving an odd one
for the last adjustment. The squares of integers in any fixed odd
class modulo four attain every residue equal to one modulo eight
modulo 128. Indeed
\[
           (h+4k)^2=h^2+8(hk+2k^2)
\]
and \(k\mapsto hk+2k^2\) permutes residues modulo 16 for odd
\(h\): the difference at two inputs is their difference times an
odd number. We may therefore give the last odd coordinate a bounded
value so that the remaining integer
\[
     R=m-u_0^2-t_0^2-\sum_{\text{three constrained small sites}}c_j^2
\]
is 16 modulo 128. The previously arranged congruence modulo eight
is exactly what allows this choice. For all sufficiently large
\(m\), one has \(0<R=O(\sqrt m)\): the inward displacement of 100
leaves a positive multiple of \(\sqrt m\) even after rounding and
subtracting the three bounded squares. Since \(R/16\equiv1\pmod8\),
it is a sum of three squares by Legendre's theorem. Put four times
their roots in the three free coordinates.

This gives \(\|u\|^2+\|t\|^2=m\), with all six small coordinates
\(O(m^{1/4})\). Consequently
\[
       \sum_{a=0}^3 |x_a+iy_a|^2=4m,\qquad
       x_a+iy_a=U(i)+o(\sqrt m)\quad(0\le a<4).
\]
Indeed all four have leading term \(u_0+it_0\), and ultraflatness
gives \(|U(i)|=(1+o(1))\sqrt m\). The construction determines the
four Gaussian integers and their actual phases; it uses no assumption
that an arbitrary phase of a norm factor can be prescribed.

## Realizing the values with signs

Start each of four sign words at \(U\). The chosen values at \(1,-1,i\)
differ from \(U\)'s by \(o(\sqrt m)\). The formulas for the four class
sums show that each class needs an adjustment of this same size, of
even parity. There are \(\gg m\) signs of both types in each class:
their initial sums are \(O(\sqrt m)\), by Fourier inversion at the
four fourth roots. Fix the first and last signs of the three input
words to give respective endpoint products \(+1,+1,-1\); exclude
those two sites from subsequent flips. One may likewise give the
reference word endpoint product \(-1\). Make the even adjustments
with exactly half as many sign flips as their absolute sizes. This
reaches all the specified class sums and perturbs each word by
\(o(\sqrt m)\) uniformly on the unit circle.

The three-word residual thus obeys \(Q(i)=x_3^2+y_3^2\). The
reference word has the desired complex value \(x_3+iy_3\) itself.
The four powers also agree with the target at \(-i\) by conjugation,
and at \(1,-1\) by the endpoint construction. The end products
give the stated top coefficient of \(Q\).

One can also force failure of this particular norm test at every
large odd length if the four Gaussian values are left free. Starting
from three words as above, swap opposite signs between classes
0 and 2, or between 1 and 3, away from the endpoints. The change
to the value at \(i\) is respectively \(\pm4\) or \(\pm4i\),
with no change to its values at \(1,-1\). Boundedly many swaps
therefore prescribe all three Gaussian residues modulo nine.
Choose two unit norms with sum \(4m-3\bmod9\), and the third
residue zero. For the two units choose the first different from
zero and \(4m\) modulo three. Every unit modulo nine is a Gaussian
norm modulo nine: the possible square residues \(0,1,4,7\) have
pairwise sums containing all six units. The resulting \(Q(i)\)
has 3-adic valuation one. Since three is inert in \(\mathbb Q(i)\),
this is impossible for a rational Gaussian norm. The edits preserve
the endpoint products and strict positivity throughout the circle.
