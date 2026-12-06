# Rounding a flat resolution in dimensions two and three

Let \(U\subset\mathbb C^N\) have dimension \(r\), and write \(K=N\Pi_U\)
for its scaled orthogonal projection. We seek \(r\) perpendicular columns
of fourth roots in \(U\). Their squared norms are \(N\), so this amounts
to writing \(K=\sum_{j=1}^r y_jy_j^*\). A weaker hypothesis is a positive
resolution \(K=\sum_y\alpha_y yy^*\) by fourth-root columns, where the
coefficients are positive real numbers. Such columns span \(U\), and the
trace identity gives \(\sum_y\alpha_y=r\). In particular \(K\) has
constant diagonal \(r\).

**In rank two every positive flat resolution gives a fourth-root basis.
In rank three the same holds whenever \(3\nmid N\).** At the target orders
\(N\equiv2\pmod4\) with \(3\nmid N\), the basis consists of the only three
flat lines in \(U\), and every positive resolution uses all three. Here a
flat line is a fourth-root column up to a common fourth-root phase. At
the remaining widths the classification below shows that a rank-three
component carrying a positive resolution either has a full fourth-root
basis or contains no perpendicular pair of flat lines.

## An exact local test

Assume \(K\) has constant diagonal \(r\). At rank two the following
arithmetic conditions are necessary and sufficient for a fourth-root
basis. At rank three they are necessary and sufficient once a single
fourth-root column \(y\in U\) is known, and that very column can be kept
in the basis.

1. Every entry of \(K\) is a Gaussian integer.
2. There are bits \(c_i\) on the physical coordinates such that
   \[
      K_{ij}\equiv r+(1+i)(c_i+c_j)\pmod{2\mathbb Z[i]} .
   \]

Necessity holds at every rank. Modulo \(2\), a fourth root with exponent
\(e\) is \(1+(1+i)(e\bmod2)\). Conjugation leaves this residue alone, and
\((1+i)^2=0\bmod2\). Summing the \(r\) outer products gives the second
condition, with \(c_i\) the sum modulo two of the imaginary-entry masks
at coordinate \(i\).

At rank two write \(S=K\). At rank three put \(S=K-yy^*\), now the
scaled projection on \(U\cap y^\perp\). Its diagonal is two. Subtracting
the mask of \(y\) updates the bits in the same formula and removes the
constant term modulo two. Since \(S\) is positive semidefinite,
\(|S_{ij}|\le2\). Same-color entries therefore belong to
\(\{0\}\cup 2\mu_4\), and opposite-color entries belong to
\((1+i)\mu_4\), where \(\mu_4=\{1,i,-1,-i\}\). One reference coordinate
determines the colors, up to interchanging the two color names.

Choose any coordinate \(p\) and denote its color class by \(A\).
Since \(S^2=NS\),
\[
 2N=\sum_j |S_{pj}|^2
    =4\,\#\{j\in A:|S_{pj}|=2\}+2(N-|A|).
\]
Exactly half of \(A\) has \(S_{pj}=0\). Choose such a \(q\), and let
\(a=S_{:p}\), \(b=S_{:q}\). They are perpendicular columns of squared
norm \(2N\); hence \(S=(aa^*+bb^*)/2\). For \(j\in A\) we have
\(|a_j|^2+|b_j|^2=4\), so one entry is zero and the other is twice a
fourth root. For \(j\notin A\), both entries are in \((1+i)\mu_4\).
The ratios \(b_j/a_j\) on this other color belong to one opposite pair
of fourth roots. Indeed, two such indices have \(|S_{jh}|=0\) or \(2\),
so their coefficient pairs \((a_j,b_j)\), \((a_h,b_h)\) are either
perpendicular or proportional. Their ratios consequently differ by
\(-1\) or \(1\).

Choose \(\eta\in\mu_4\) so that \(\eta b_j/a_j\in\{i,-i\}\) throughout
the other color, and take \(\eta=1\) if it is empty. Then
\[
       z_+=(a+\eta b)/2,\qquad z_-=(a-\eta b)/2
\]
have fourth-root entries on both colors. On the other color this follows
from \((1+i)(1\pm i)/2\in\mu_4\). Their outer products sum to \(S\)
and their inner product is zero. This constructs the rank-two basis and
proves the rank-three assertion after adjoining \(y\).

This test also applies when the outstanding space splits into many mutually
orthogonal components of ranks at most three. Every component must have
its own constant diagonal at the common physical scale \(N\). A rank-one
component needs one flat column, or one can check directly whether a column
of its scaled projection is flat. For a rank-three component take the first
column from the known positive resolution. The component bases together
give the desired full resolution. Failure on a component rules out a basis
respecting that decomposition; a basis of the whole space might mix
components. [Exact implementation](../code/quaternary_small_component.py)

When \(3\nmid N\), Gaussian integrality alone removes one possible
obstruction in the rank-two residual. In fact, any unit entry
\(|S_{pq}|=1\) forces \(3\mid N\). Rephase the two coordinates so
\(S_{pq}=1\), and put \(a=S_{pj}, b=S_{qj}\) at any coordinate \(j\).
The determinant of the three-coordinate Gram vanishes, which gives
\[
       |a|^2+|b|^2-\operatorname{Re}(\bar a b)=3 .
\]
Both entries are Gaussian integers of norm squared \(0,1,2\) or \(4\).
The only solutions are unit multiples of \((2,1),(1,2),(1,-1)\).
To check the mixed norms, the pair \(1,2\) would need real inner
product zero, whereas its real part is \(\pm1\). Norms \(2,2\)
would need real part one, whereas their product is twice a Gaussian
unit. Norms \(2,4\) or \(4,4\) would require real parts \(3\) or \(5\),
larger than the product of their moduli. A zero coordinate would
require a Gaussian integer of norm squared three. The remaining norm
pairs give the three displayed types directly. It follows from
\(2N=(S^2)_{pp}=4m+(N-m)\) that the multiplicity \(m\) of the first
type is \(N/3\). The same holds for the second type by using \(q\),
and then for the third by subtraction. Thus at \(3\nmid N\) all
entries of an integral residual are automatically multiples of \(1+i\);
the full modulo-two condition above still distinguishes the possible
two-color assignments.

## What fractional tightness alone gives

At rank two a positive flat resolution always gives an orthogonal
fourth-root basis. Choose independent flat columns \(x,y\) spanning the
space and dephase \(x\) to ones. If \(y\) takes exactly two values, the
space consists of words constant on the two classes. Each class has size
\(N/2\) since its projection diagonal is \(2/N\). The constant word and
the word switching sign between classes are perpendicular. If \(y\) takes
three or more values, a flat word \(a+by\) requires
\(\operatorname{Re}(\bar a b\, y_j)\) to be constant. A straight line
cannot contain three distinct points on the unit circle. Thus \(ab=0\)
and only the two original lines occur. A positive resolution of a
two-dimensional projection on just two lines makes them perpendicular:
the square coefficient matrix formed by their weighted unit vectors
times \(N^{-1/2}\) has orthonormal rows, hence orthonormal columns.

At rank three, divide \(N=3s\) coordinates into three equal classes and
let \(U\) consist of the words constant on each class. The sixteen
projective fourth-root triples \((1,u,v)\) each receive weight \(3/16\).
Their repeated columns give \(K=N\Pi_U\) by cancellation of every
cross-class phase sum. Its entries are \(3\) within a class and \(0\)
between classes. No two flat words in this space are perpendicular.
Their inner product is \(s\) times a sum of three fourth roots, which
is odd modulo \(1+i\). Taking \(s\equiv2\pmod4\) gives arbitrarily
large physical orders \(N\equiv2\pmod4\). The projector here is
Gaussian integral and fails the stated modulo-two condition.

### When the projector can be made real

The three equal classes account for **every failure at rank three** if
the projector can be made real by rephasing physical coordinates by
fourth roots. Work in this gauge and assume a positive flat resolution.
Conjugation preserves \(U\). Each term \(y\) gives two real sign words
\(s=\operatorname{Re}y+\operatorname{Im}y\) and
\(t=\operatorname{Re}y-\operatorname{Im}y\) in \(U\), with
\(\operatorname{Re}(yy^*)=(ss^{\mathsf T}+tt^{\mathsf T})/2\).
Taking real parts of the resolution supplies a positive resolution by
real signs. Choose three independent real signs, and multiply coordinates
by the first sign word so they become \(\mathbf1,u,v\).

The pairs \((u_i,v_i)\) take either three or four values. With three,
dimension shows that \(U\) contains every word constant on their three
classes, and the projection diagonal forces the sizes to equal \(N/3\).
With four, every real sign word in the span is the restriction of
\(a+bu+cv\) to the full sign square. Equating the coefficients of
\(u,v,uv\) in its square to zero gives \(ab=ac=bc=0\). The three
original sign lines are therefore all the real sign lines. As above a
positive resolution on exactly three lines makes them perpendicular.
The three balance equations for \(u,v,uv\) now give each coordinate
class size \(N/4\). This gives a real sign basis. In particular, at
\(N\equiv2\pmod4\), \(3\nmid N\), a real-gauge rank-three component
cannot have a positive flat resolution at all.

### Two ratio values in a complex component

There is a restriction at the same orders even when the projector cannot
be made real. Suppose \(U\) has a flat spanning set, rank three and
constant projection diagonal \(3/N\). If two distinct flat lines in \(U\)
have only two coordinatewise ratio values, then \(3\mid N\) or \(4\mid N\).
Consequently at \(N\equiv2\bmod4\) with \(3\nmid N\), every such pair
must have at least three ratio values.

Dephase the first line to ones. The two lines span the indicators of the
two ratio classes, of sizes \(m_1,m_2\). Choose a third independent flat
vector \(v\). On each class subtract its mean \(\mu_j\) from \(v\) to
obtain a vector \(h\) perpendicular to both indicators. The indicators
and \(h\) form an orthogonal basis. Its projection diagonal gives
\[
  \frac3N=\frac1{m_j}+\frac{|v_i-\mu_j|^2}{L},\qquad
  L=\|h\|^2>0,\quad i\text{ in class }j .
\]
Thus \(D_j=|v_i-\mu_j|^2\) is constant within each class. If \(D_j=0\),
then \(m_j=N/3\). If three or more distinct fourth roots occur in a
class, they determine their circumcenter uniquely: \(\mu_j=0\) and
\(D_j=1\). A zero mean requires equal counts of each pair of opposite
fourth roots, hence \(m_j\) is even. If exactly two roots occur in a
class, equidistance from their weighted mean forces equal multiplicities.
The mean is their midpoint, and \(D_j\) is \(1\) for opposite roots or
\(1/2\) for adjacent roots. Again \(m_j\) is even.

When both classes are nonconstant, \(L=m_1D_1+m_2D_2\). Equal values
of \(D_1,D_2\) give \(m_1=m_2=N/2\), both even. In the remaining case
rename the classes so \(D_1=2D_2\) and set \(p=m_1/N\). The first
diagonal equation becomes \(3=1/p+2/(1+p)\), which gives \(3p^2=1\),
impossible for rational \(p\). These exhaust the possible classes.

## Classification of positive rank-three resolutions

First finish the case of a pair with two ratio values. Keep the preceding
notation. If both classes are nonconstant, they have size \(N/2\), and
\(D_1=D_2\). Two perpendicular columns are the constant word and the
sign word switching between the classes. If \(D_1=D_2=1\), both means
are zero and \(v\) supplies a perpendicular third column. If
\(D_1=D_2=1/2\), the two values on each class are adjacent fourth roots
of equal multiplicity. The entries of the centered \(h\) are all in
\((1+i)\mu_4/2\), so \((1-i)h\) supplies the third column.

If one class is constant for \(v\), it has size \(m=N/3\).
The space splits into its constant line on that class and a space \(V\)
on the remaining \(2m\) sites spanned by \(\mathbf1\) and the restriction
of \(v\). Restrict the positive resolution to those sites and multiply
its weights by \(2/3\). This gives a positive resolution of
\(2m\Pi_V\), to which the rank-two result applies. If \(v\) takes two
values there, \(V\) is the space of words constant on two equal
classes, and \(U\) is the three-class obstruction. Otherwise \(v\)
has mean zero and takes all four values, since a zero mean requires
opposite roots in equal numbers. The only flat lines of \(V\) are
then its two perpendicular spanning lines. For any two flat words of
\(U\), their inner product on the first class is \(m\) times a fourth
root. Their inner product on the other sites is either zero or \(2m\)
times a fourth root. These contributions cannot cancel.

### Four lines with at least three ratios per pair

Now suppose every pair of distinct flat lines in \(U\) takes at least
three coordinatewise ratios. Every three distinct lines are independent.
Indeed, if a third were a mixture of two, dephase one of the two to
\(\mathbf1\). The calculation with \(|a+by_j|\) in the rank-two proof
excludes a nontrivial mixture on three or more fourth roots.

Take four distinct flat columns \(y_1,\ldots,y_4\). Their unique
dependence has coefficients in \(\mathbb Z[i]\) after clearing
denominators. We show that its primitive coefficients are all fourth
roots. Choose three independent physical coordinate rows of these
columns and take their signed \(3\times3\) minors. All four minors are
nonzero. Each is divisible by \(\pi^2\), where \(\pi=1+i\), because
subtracting the first row from the other two makes each of their entries
divisible by \(\pi\). Hadamard's determinant inequality bounds each
minor in modulus by \(3\sqrt3\). Divide by their common Gaussian gcd.
Each resulting coefficient \(c_j\) has squared modulus at most \(27/4\).

Modulo \(\pi\) each fourth root is one, so an even number of the \(c_j\)
are odd. At least one is odd by primitivity. Exactly two odd coefficients
would constrain the parity of the ratio of their columns at every site.
Indeed, for a fourth root of exponent \(e\), its residue modulo
\(\pi^2\) is \(1+\pi(e\bmod2)\). In each coordinate equation
\(\sum_j c_j y_j=0\), the two odd coefficients are the only ones
contributing to its variable term modulo \(\pi^2\), and both satisfy
\(\pi c_j\equiv\pi\). The sum of their two exponents has fixed parity.
This allows at most two ratio values, contrary to the hypothesis.
All four coefficients are therefore odd. A Gaussian integer of odd norm
at most \(27/4\) has norm \(1\) or \(5\).

Let \(t\) count the coefficients of norm \(5\).

- If \(t=1\), divide each coordinate equation by the fourth root on
  the large coefficient and move that term to the other side. Up to
  rotations and conjugation the remaining three unit terms sum to
  \(2+i\). Their multiset must be \(\{1,1,i\}\). Each individual
  small term thus has at most two ratios to the large one.
- If \(t=2\), call the two large coefficients \(a,b\). After division
  by the phase on \(a\), their sum \(a+zb\) has modulus at most two,
  because the two small terms cancel it. Opposite choices \(z,-z\)
  give squared moduli summing to \(2(|a|^2+|b|^2)=20\). At most one
  in either opposite pair can have modulus at most two. This gives
  at most two ratios between the two large columns.
- If \(t\ge3\), one of the two Gaussian primes above \(5\) divides
  at least two coefficients, and cannot divide all four by primitivity.
  Reducing modulo that prime leaves one or two nonzero terms. A single
  nonzero term cannot vanish. Two would force a fixed ratio at every
  site, since the four fourth roots are distinct in the residue field
  \(\mathbb F_5\).

All three cases are impossible. Hence \(t=0\), as claimed.

There are at most four flat lines altogether. To see this, use three
lines \(x_1,x_2,x_3\) as a basis and suppose two further lines have
representatives \(z=\sum u_jx_j\) and \(v=\sum v_jx_j\). All six
coefficients are fourth roots by the dependence result. In the basis
\(x_1,x_2,z\), the coefficient of \(x_1\) in \(v\) is
\(v_1-(v_3/u_3)u_1\). It is divisible by \(1+i\), since it is a
difference of fourth roots. The dependence result applied in this
basis says it is itself a fourth root, a contradiction.

### Weights on the remaining lines

Combine all copies of each projective line in the positive resolution.
If it uses three lines, their weighted vectors divided by \(\sqrt N\)
form a square Parseval matrix on \(U\). Its three columns are
perpendicular and all weights are one. No fourth line exists in the
present case: a combination of these three perpendicular columns with
three unit coefficients has squared norm \(3N\), whereas a flat
column has squared norm \(N\).

If the resolution uses four lines, let their weights be \(\alpha_j>0\).
The matrix \(F\) with columns \(\sqrt{\alpha_j/N}\,y_j\) satisfies
\(FF^*=\Pi_U\). Its Gram \(F^*F\) is the rank-three projection
\(I-cc^*/\|c\|^2\), with \(c_j\) a fourth root divided by
\(\sqrt{\alpha_j}\), using the relation just proved. Comparing diagonal
entries shows
\[
      0<\alpha_j<1,\qquad
      \alpha_j(1-\alpha_j)=\frac{1}{\sum_h\alpha_h^{-1}},
      \qquad \sum_j\alpha_j=3 .
\]
Two different weights would therefore sum to one, leaving the other two
to sum to two, impossible as both are below one. Every weight is \(3/4\).
The off-diagonal Gram formula now shows that every pair of the original
columns has inner product \(N/3\) times a fourth root. A fourth-root inner
product is a Gaussian integer, so \(3\mid N\). These four lines form a
regular simplex after rephasing, and none are perpendicular.

This four-line obstruction occurs, for example, in dimension \(N=18\).
Take the nine projective fourth-root rows of length four summing to zero,
normalize their first entry to one and repeat each row twice. On the
nine types, the column Gram has diagonal \(9\) and off-diagonal \(-3\).
Indeed the types are invariant under coordinate permutations followed
by a common rephasing, and all rows sum to zero. The repeated four
columns consequently give a positive resolution with weights \(3/4\).
To identify the flat lines of their span, use the three real row types
\[
  A=(1,1,-1,-1),\quad B=(1,-1,1,-1),\quad C=(1,-1,-1,1)
\]
as independent evaluation rows. For each pair \(P,Q\) among them, the
other types include \(((1+i)P+(1-i)Q)/2\) and its conjugate. If the
prescribed values at \(P,Q\) differ by a factor of \(i\) or \(-i\),
one of these evaluations vanishes. Thus the values at \(A,B,C\) of
any flat column differ only by signs, leaving just four possibilities
up to a common phase. The four original columns realize all of them.

Together the cases prove the all-width dichotomy. In particular when
\(N\equiv2\bmod4\), the balanced two-class construction requiring
\(4\mid N\) drops out. At \(3\nmid N\) there are exactly three eligible
flat lines and they are perpendicular. At \(3\mid N\) there are either
three perpendicular lines, a four-line simplex, or a constant class
of size \(N/3\) together with one of the two rank-two possibilities
on the other \(2N/3\) sites. Only the first case has a perpendicular
pair. For any order, if there is a perpendicular pair in a positive
rank-three component, the classification supplies a fourth-root basis.
Its Gram is therefore Gaussian integral; subtracting the outer products
of that pair leaves a rank-one Gram with diagonal one. A column of
this residual yields a literal fourth-root completion of the given pair.

The replays include each three-column subset of a quaternary order-six
donor, a nonterminal example resolved in several blocks, and the fractional
three-class obstruction. [Tests](../tests/test_quaternary_small_component.py)

## Rounding all the components of a prescribed complement

Let \(F\) have \(k\ge1\) perpendicular fourth-root columns of length
\(N\equiv2\bmod4\), and put \(w=N-k\). Suppose that
\[
            NI-FF^*=\sum_y \alpha_y yy^*,\qquad \alpha_y>0
\]
on distinct projective fourth-root lines. Join two lines when their inner
product is nonzero. Assume that the lines in each connected component
span at most three dimensions. This assumption concerns the dimension
of their span, so it can be checked from a list of candidates.

**If \(3\nmid N\), the given resolution is already an orthogonal basis.**
At widths divisible by three the same conclusion holds whenever
\[
          w-\operatorname{rank}_{\mathbb F_9}(FF^*\bmod3)<12 .
\]
In particular any such resolution with at most eleven columns missing
completes the square at its prescribed width. For the four-donor search,
when the weights satisfy the local donor counts, these conclusions also
preserve the donors for the next width. They require feasibility of the
weighted equations. A certificate with many small components can apply
even if the total missing dimension grows with \(N\).

To prove this, the spans of different components are perpendicular.
Restriction to a component with span \(U\) gives the positive resolution
of \(N\Pi_U\) studied above. A rank-two component with two ratio classes
would contain a phase times the indicator of a class of size \(N/2\).
The inner product with any column of \(F\) would have to be a vanishing
sum of an odd number of fourth roots. Reduction modulo \(1+i\) excludes
this. All other rank-two resolutions, and all rank-one resolutions,
consist of perpendicular lines with weight one after combining copies.
The classification at rank three gives either isolated unit-weight lines
or one of the three exceptional types at \(3\mid N\). Thus the original
weights are integral whenever all exceptional components are excluded.

Suppose there are \(b>0\) exceptional components. Put \(h=N/3\).
Each exceptional scaled projector has entries in
\((3/4)\mathbb Z[i]\). For the three equal classes its nonzero entries are
three times a unit. For the mixed case its restriction to the size-\(h\)
class has that same form, and on the complementary \(2h\) sites it is
\((3/2)(uu^*+vv^*)\) with perpendicular fourth-root words \(u,v\).
For the simplex use the four outer products with weights \(3/4\).
Adjoin all the isolated columns to \(F\) to form \(X\). The sum of the
exceptional projectors is \(K=NI-XX^*\), so it is integral. Since four
is invertible modulo three, \(L=K/3\) is Gaussian integral, with
diagonal \(b\), rank \(3b\), and \(L^2=hL\).

The number \(b\) is even. In each exceptional subspace take a basis
over \(\mathbb Q(i)\). For three equal classes take their phased
indicators, with Gram determinant \(h^3\). In the mixed case use the
phased indicator and the two supported words, with determinant \(4h^3\).
Three of the simplex columns have determinant of their **Gram** equal
to \(16h^3\), since their Gram is equivalent by phases to \(h(4I-J)\).
These bases and the columns of \(X\) form an invertible square matrix
over \(\mathbb Q(i)\). Its Gram determinant is a Gaussian norm and
therefore has even valuation at three, which is inert in \(\mathbb Z[i]\).
In the product of the displayed determinants the valuation has parity
\[
       (N-3b)v_3(N)+3b\,v_3(h)
                 =N v_3(N)-3b\equiv b\pmod2 .
\]

It remains to exclude two exceptional components. For \(b=2\) the
diagonal of \(L\) is two and every entry has modulus at most two.
Reducing \(3L=NI-XX^*\) modulo two gives the same two-color rule as
in the local test, since \(X\) has \(N-6\) columns. View \(L/2\) as a
Gram of unit vectors. Within each color their lines are identical or
perpendicular, and across colors the squared inner product equals \(1/2\).
If both colors occur, a unit vector of one color can have squared overlap
\(1/2\) with at most two perpendicular lines of the other. If the
other color has two lines they span that vector, by equality in Bessel's
inequality. This gives total dimension at most two, whereas \(L\) has
rank six. With one color, all coordinates split into six classes of
parallel lines. The diagonal of \(L^2=hL\) gives each class exactly
\(h/2=N/6\) coordinates. A column of \(L\) on such a class is a
phased indicator times two. Its inner product with each native column
of \(F\) vanishes, impossible since \(N/6\) is odd.

Thus \(b\ge4\). Finally reduce \(NI-XX^*=3L\) over
\(\mathbb F_9=\mathbb Z[i]/(3)\). Write \(X=[F\ Z]\), where \(Z\)
has \(w-3b\) isolated columns. Then \(FF^*=-ZZ^*\) over this field.
Rank gives \(3b\le w-\operatorname{rank}_{\mathbb F_9}(FF^*)\),
as claimed. A simpler sufficient test is that \(F\) has rank
greater than \((N-12)/2\) over this field, by the rank inequality
\(\operatorname{rank}(FF^*)\ge2\operatorname{rank}F-k\).
[Exact bound from a prefix](../code/quaternary_small_component.py)

For donor banks of height \(r>w/3\), each local projective direction
has at most two occurrences. If the only exceptional components were
simplices, each direction would receive an integer from isolated
lines plus \(3j/4\) for some nonnegative integer \(j\). The required
count is an integer at most two. Thus \(4\mid j\) and \(j=0\).
Every candidate has a direction in the bank, excluding all the
simplices in this case. A feasible nonintegral resolution in these
small components must therefore include at least one of the two
types with a separate size-\(N/3\) class.
[How the four local counts enter the search](quaternary_donor_column_pools.md)

One can test for that class before solving for the weights. In both
class types the inner product of any two distinct flat lines is
\(h\) times a Gaussian integer of squared modulus one or five. For three
equal classes it is \(h\) times a sum of three units. In the mixed case
the size-\(h\) class contributes \(h\) times a unit and the other sites
contribute either zero or \(2h\) times a unit. Equality of the modulus
with \(3h=N\) in either computation would mean the lines coincide.

Keep only pairs of catalogue lines with one of these scores. For every
triangle \(x,y,z\) among those pairs, dephase by \(x\) and count the
sixteen possible ordered ratios \((y_i/x_i,z_i/x_i)\). Look for one
ratio class \(C\) of exactly \(h\) sites whose type is off a complex
affine line containing all the remaining types, with at least two
remaining types. Three independent positive-weight columns spanning an
exceptional class component must pass this test. On \(C\) their rows
are proportional, and off \(C\) the restrictions span a plane. No row
outside \(C\) is proportional to the rows inside, since their physical
directions in the projection are perpendicular. Conversely the affine
linear function vanishing on the line can be scaled to one at the
exceptional type. Multiplying it by \(x\) gives \(x1_C\) in the span
of the three columns. Thus the test identifies an actual allowed
change of phase on \(C\), preserving orthogonality to the fixed prefix.
The change preserves membership in the three-dimensional span. Donor
counts must be checked separately for the changed word.

Consequently, for a donor bank of height greater than \(w/3\), absence
of such a triangle forces every positive resolution with component ranks
at most three to consist entirely of perpendicular columns, including at
widths divisible by three. The test uses at most a cubic number of
triples in the size of the catalogue, with linear work in \(N\) per
triple. [Exact catalogue test and physical sites of the phase change](../code/quaternary_small_component.py)
