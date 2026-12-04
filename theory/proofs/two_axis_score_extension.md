# One exact row and column at the same near-half join

For every sufficiently large multiple of four \(n\), one can choose
Hadamard orders \(a+b=n\) with
\[
                b-a=(2+o(1))n^{7/8}(\log n)^2 .
\]
Start with any real order-\(a\) donor \(A\) and any two real order-\(b\)
donors \(H,K\), possibly the same. One randomized trial selects and
signs \(a\) rows from each larger donor to form \(B,C\). In the join
\([A\ B;C^{\mathsf T}\ Z]\), the trial fills one whole row and one whole
column of the missing corner. With probability
\(1-O((\log n)^{-3/2})\) the resulting \(a+1\) full sign rows are mutually
perpendicular, and the \(a+1\) full sign columns are mutually perpendicular.
The two extensions agree at their common cell. The other corner entries
can be filled with signs so that the added row and column are each
perpendicular to every other line on their axis. The same fill can
protect that property for a growing number of the donor lines.
There is also a rational completion of Gram \(nI\). Whether a sign
completion has this full Gram at each such order remains open.
[Choosing the other globally perpendicular lines](global_join_marks.md)

The same assertion holds with \(d=b-a\asymp n^{7/8+\epsilon}\) for any
fixed \(0<\epsilon<1/8\), with failure probability
\(O(n^{-4\epsilon}(\log n)^{13/2})\). For either split, take the short
interval in the [near-half prime estimate](partial_row_join.md) to end
at \(n/2-D-2\), with \(D=n^{7/8}(\log n)^2\) or \(D=n^{7/8+\epsilon}\),
respectively. Its length \(O(n^{21/40})\) is \(o(D)\).
The probabilistic result below works for any prescribed split in the range
\(b^{7/8}(\log b)^{13/8}=o(d)\), \(d\le b/(\log b)^3\).
For wider gaps one may cap the squared planting bias at
\(\min(d,\lfloor b/(\log b)^3\rfloor)\). This removes the upper restriction
on \(d\): the unplanted score variance increases, and the available
rows still dominate the smaller donor's Gaussian count at every signed
level. [Wider-gap estimate](donor_independent_sign_extension.md#capping-the-planting-energy-for-wider-gaps)

## Matching signed scores on both axes

Normalize the donors to have first row and column positive. Draw two
independent uniform odd-weight sign words \(z,w\) of length \(a\).
Draw suffix words \(y,v\) for \(H,K\) respectively by the biased-sign
construction in the [one-row theorem](donor_independent_sign_extension.md),
conditioning each to have odd weight and first entry \(+1\).
Here odd weight counts minus signs. We require the following two
*signed* multiset containments, with multiplicities:
\[
       w\circ(Az)\ \subseteq\ Hy,\qquad
       z\circ(A^{\mathsf T}w)\ \subseteq\ Kv .
\]
The symbol \(\circ\) means coordinatewise multiplication. To see why
absolute values would be insufficient, the orientation of each retained
row of \(H\) must make the first column of \(B\) equal \(w\); likewise the
first column of \(C\) must equal \(z\).

Here are the changes needed in the one-row probability estimate. Put
\(L=\log b\) and \(s=\lfloor d/(8L)\rfloor\). In that construction the
\(s\) chosen donor rows have raw means \(\sqrt b\,\varepsilon_i\alpha_i\)
before conditioning on parity, with independent uniform planting signs
and uniformly spaced positive \(\alpha_i\) extending past \(\sqrt{5L}+1\).
For each allowed absolute score \(r\le\sqrt{5aL}\), its amplitude interval
\([r/\sqrt b,r/\sqrt b+1]\) contains at least \(c s/\sqrt L\) labels.
With probability at least \(1-O(\sqrt{bL}\exp(-c' s/\sqrt L))\), each
such interval contains at least a third of its labels of *each* planting
sign. This follows from the binomial tail bound and a union bound.
The bound in the one-row theorem also excludes excessive coordinate
bias. For the fixed acceptable planting, count each signed value
\(+r\) or \(-r\) separately. Use only the planted rows of the corresponding
sign in the amplitude interval. Their additional expected Gaussian
count is at least \(c''d/(\sqrt b L^{3/2})\) for each signed level.
The unplanted donor rows have zero mean and variance \(a\); their Gaussian
count for a signed level is at least that of the smaller source.

The fourth-moment estimate in the one-row theorem allows a single
prescribed signed level per row, including rows with fixed sign changes.
For the first containment condition on \(w\) and apply that estimate to
the independent odd word \(z\) with signed donor rows of \(A\).
For the second, condition on \(z\) and apply it to \(A^{\mathsf T}\)
with the independent word \(w\). On each axis the same proof now gives
a strict surplus at every signed level in range, with failure at most
\[
 O\!\left(b^{-3/2}+\frac{b^{7/2}L^{13/2}}{d^4}
               +b e^{-b/(8d)}+\sqrt{bL}\,e^{-c s/\sqrt L}\right).
\]
The comparison for the donor counts was first made under odd-weight
conditioning. Given coordinate means \(|u_j|\le1/2\), its conditional
chance of first sign \(+1\) is
\((1+u_1)(1-\prod_{j>1}u_j)/(2(1-\prod_j u_j))\), uniformly bounded
below. Imposing this first sign therefore costs at most a constant
factor. A union bound combines the axes without any independence
assumption on their two matching events.

Choose distinct donor rows according to each containment. Multiply the
selected rows of \(H\) by the entries of \(w\) and those of \(K\) by the
entries of \(z\), in target order. This gives
\[
 B_{:,1}=w,\quad By=Az,\qquad C_{:,1}=z,\quad Cv=A^{\mathsf T}w.
\]
The additional row is \((z^{\mathsf T},-y^{\mathsf T})\) and the
additional column is \((w;-v)\). Their intersection is \(-1\).
The displayed equations prove all new orthogonalities. Sampling and
checking use only the donors. The [single-trial implementation](../code/two_axis_score_extension.py)
returns an integer-Gram-verified witness or the failure of the given
trial. It then fills the unprescribed cells by the margin construction
below.

## Completing a sign square with exact design margins

The added row can be made perpendicular to every other row, and the
added column perpendicular to every other column. Write
\(s_0=y_1=v_1\), allowing either shared sign in a finite witness.
In \(F=\operatorname{diag}(v)Z\operatorname{diag}(y)\) the first row
and column are constant \(-s_0\). On deleting them the square of side
\(m=b-1\) needs the signed margins
\[
 R_i=v_i(C^{\mathsf T}z)_i+s_0,\qquad
 S_j=y_j(B^{\mathsf T}w)_j+s_0 \qquad(i,j>1).
\]
These are exactly the missing inner-product equations for the added
lines. They have equal totals by \(Cv=A^{\mathsf T}w\) and \(By=Az\);
the removed first entries in the two totals are both \(s_0a\).
Their parity is \(m\). Each magnitude is at most \(d+1\), because the
inner product of two distinct columns of a retained panel is the
negative of its omitted rows' contribution.

Convert signed sums \(R_i,S_j\) to binary degrees
\((m+R_i)/2,(m+S_j)/2\). Let \(l,h\) be the minimum and maximum degree
over the two sides. On the near-half splits \(l,h=m/2+o(m)\).
The Gale–Ryser inequalities hold for every number \(u\) of top row
degrees: for \(u\le l\) the column capacities sum to \(mu\), and for
\(u\ge h\) they sum to all the degrees. In between, the row demand
is at most \(h^2\le ml\) for large \(m\), which is at most the column
capacity. This gives an integral fill. Dephasing the completed square
at its added row and column gives a positive border. Deleting it
and recording the positive entries yields a binary core of order
\(n-1\) whose row and column sums are exactly \(n/2-1\).

There is also a continuous margin-preserving diffusion ending in such
a fill. For binary row and column degrees \(p_i,q_j\), with common total
\(T\), the fractional table \(p_i/m+q_j/m-T/m^2\) lies strictly
between zero and one for large \(n\), with exactly those margins.
The graph of fractional cells contains a cycle whenever it is nonempty:
a vertex incident with just one fractional entry would have a nonintegral
total. Run scalar Brownian motion in the alternating direction of a
chosen cycle until an entry first hits zero or one. At least one more
entry freezes and all margins are preserved throughout. Repeating
finishes almost surely in at most \(m^2\) stages. This diffusion takes
place in the transportation polytope specified by the two new lines.

Splitting the table into four rectangles can also keep a qualifying
native row and column perpendicular to all their partners. A finer
partition gives \(\lfloor(3/8)\log_2 b\rfloor\) native rows and as
many native columns with this property in one sign square.
[Four-rectangle construction](two_global_join_lines.md) ·
[Growing number of prescribed lines](global_join_marks.md)

## The remaining real and rational completions

Let \(r_i,c_j\) denote the prescribed rows (written as columns) and
columns; their labels are \(1,\ldots,a+1\) on each axis. A normalized
orthogonal completion must take \(e_j\) to \(c_j/\sqrt n\) and
\(r_i/\sqrt n\) to \(e_i\). The two lists have the same Gram matrix:
within each family this is orthogonality, and across families it is
exactly agreement at the shared entry. These assignments therefore give
an isometry between their spans and admit an orthogonal extension.

On the strict-surplus event the source span has dimension \(2a+2\).
Indeed \(y\) is independent of the rows of \(B\): on applying \(H\) to
their transposes all omitted coordinates vanish, whereas the omitted
coordinates of \(Hy\) include both \(+2\) and \(-2\). The first suffix
coordinate vector cannot belong to \(\operatorname{span}(B_{i,*},y)\),
since its image under \(H\) is all ones, which on the omitted indices
cannot be a scalar multiple of those scores. Deleting this coordinate
thus leaves the \(a+1\) suffix rows independent. This proves the
dimension assertion after the \(a+1\) prescribed coordinate vectors are
included. Exactly \(d-2\) free dimensions remain; real completions are
parametrized by \(O(d-2)\).

There is also an exact rational completion. Choose a block-diagonal
integer matrix \(J\) with \(J^{\mathsf T}J=nI\), using a four-square
representation of \(n\) and the four-by-four quaternion multiplication
matrix on each block. On rational vectors prescribe \(Ue_j=J^{-1}c_j\)
and \(Ur_i=J^{\mathsf T}e_i\). The Grams of these two lists again agree.
Extend this rational isometry to an orthogonal matrix by successive
reflections. When a vector's current image differs from its prescribed
image, their difference is rational and perpendicular to the images
already matched. Reflection in the hyperplane perpendicular to that
difference takes the current image to the required one. Now \(JU\)
has both the prescribed rows and columns and Gram \(nI\).

### Two reflections and a denominator bound

One can make the rational matrix with only two reflections, both in the
original \(d\)-dimensional free space. This also controls the size of
its entries' denominators. Write \(D,E\) for the omitted rows of
\(H,K\), respectively, and \(g,e\) for their first columns. Let \(W_0\)
be a \(d\)-square integer matrix with \(W_0^{\mathsf T}W_0=nI\), using the
same four-square construction; \(4\mid d\). The corners for the
original \(a\) rows and columns have the form
\[
           Z(W)=(-C^{\mathsf T}A^{\mathsf T}B+E^{\mathsf T}WD)/b,
               \qquad W^{\mathsf T}W=nI .
\]
[Derivation of the real completions](sign_window_join.md#the-residual-parameter-and-the-interval-test)
Since \(By=Az\), \(Cv=A^{\mathsf T}w\), the two added sign lines ask
precisely that \(W^{\mathsf T}e=-Dy\) and \(Wg=-Ev\).
Put \(W=W_0U\). The two assignments for the rational isometry \(U\) are
\[
             g\longmapsto -W_0^{\mathsf T}Ev/n,\qquad
             -Dy\longmapsto W_0^{\mathsf T}e .
\]
Both first vectors have squared norm \(d\); both second vectors have
squared norm \(nd\), since \(\|Dy\|^2=b^2-\|By\|^2=b^2-a^2=nd\)
and likewise for \(Ev\). Their mutual inner products agree:
\(g^{\mathsf T}Dy=by_1-w^{\mathsf T}Az=bv_1-z^{\mathsf T}A^{\mathsf T}w=e^{\mathsf T}Ev\).
Thus a reflection matching the first pair and a second one fixing its
image and matching the second pair suffice.

For an explicit height bound take the first reflection's integer
normal \(q_1=ng+W_0^{\mathsf T}Ev\), of squared norm
\(D_1\le4n^2d\). If the normal is zero, use the identity and put
\(D_1=1\). The first reflection \(U_1\) has denominator dividing
\(D_1\). A normal for the second reflection is
\(q_2=D_1(U_1(-Dy)-W_0^{\mathsf T}e)\), with squared norm
\(D_2\le4D_1^2nd\); use the same convention for zero. Consequently all
entries of the full rational square have a common denominator at most
\[
                   bD_1D_2\le256 b n^7 d^4.
\]
The corner change from \(Z(W_0)\) has rank at most two. Indeed the
product of the two reflections differs from the identity by rank at
most two. Its operator norm difference from the identity is at most
two. Since \(DD^{\mathsf T}=EE^{\mathsf T}=bI\), it follows that
\(\|Z(W)-Z(W_0)\|_F^2=\|W-W_0\|_F^2\le8n\).
The [rational completion routine](../code/two_axis_rational_completion.py)
computes the two reflections and verifies the entire rational Gram.

## Continuous sampling and contact

The random choices above have an exact diffusion realization. Start
independent Brownian coordinates at their prescribed means in
\([-1,1]\) and stop each on first reaching a sign. Optional stopping
gives the prescribed sign probabilities. To impose a positive first sign
and odd total weight, condition this process using the harmonic function
\[
             h(x)= (1+x_1)(1-\prod_{j>1}x_j)/4 .
\]
It is the conditional probability of the terminal event from \(x\),
including on the faces. Indeed it is affine in each still-active
coordinate and takes the required indicator values at the vertices.
The conditioned motion has drift \(\partial_j\log h\) on its active
coordinates. For just odd weight use \((1-\prod_jx_j)/2\).

Once the chosen exterior passes, any real orthogonal completion of its
original \(a\) rows and columns can reach the two new sign lines by a
continuous controlled diffusion that keeps the original lines fixed.
To see this, identify the initial free domain and range with
\(\mathbb R^d\). The two new prescriptions specify an isometry between
two-dimensional subspaces, by the Gram and rank calculations above.
Extend it to a map \(T_*\) in the same component of \(O(d)\) as the
initial map \(T_0\); either determinant is possible on the remaining
\(d-2>0\) dimensions. Choose a skew-symmetric \(S\) with
\(\exp S=T_0^{\mathsf T}T_*\). On \(0\le t\le1\) use
\(T_0\exp(tS)G_t\), where \(G_t\) is Brownian rotation on the
orthogonal complement of the two new domain directions, extended by
the identity on them and started at the identity. At time one the
required lines are exact on every path. The argument samples and
installs this pair once. Reapplying it would require a compatible
choice for two or more marked lines on the same axis of the same join.

## What can be reused for a second row?

In the first row match one may still permute donor labels having the
same signed score. This freedom alone does not allow the same procedure
to install a second row with high probability. More precisely, after
the first trial choose any second sign head and any means of magnitude
at most \(1/2\), using all the first-trial data. Draw a fresh suffix with
independent coordinates of those means. Even allowing a new choice of
every row assignment preserving the first signed scores, the probability
of matching all the second scores tends to zero. One may again condition
on odd parity and a first sign.

To see this, choose the level \(r\equiv2\bmod4\) nearest
\(\sqrt{(a/3)\log b}\). Its signed Gaussian count in the target
\(w\circ(Az)\) is \(\asymp b^{1/3}\). The same holds up to a constant
for the unplanted donor rows. All planted rows together have Gaussian
count \(O(s/\sqrt b)\) at that level, since each Gaussian point mass
is \(O(b^{-1/2})\). The uniform fourth moment \(O(b)\) bounds the
probability of a deviation of size a small constant times \(b^{1/3}\)
by \(O(b^{-1/3})\). Thus, with probability tending to one, a native
label requires score \(r\), and at most \(O(b^{1/3}+s/\sqrt b)\)
donor labels can serve it in any assignment. This includes unused
labels as well as the ones selected at the first step.

Condition on that first-trial data, the new head and the new means.
At any one donor label the next signed sum has maximum atom
\(O(b^{-1/2})\). Indeed the absolute characteristic function of a
single sign of mean \(u\) is \(\sqrt{1-(1-u^2)\sin^2 t}\); multiply
the bounds and integrate over a period. Fixing one bit removes one
factor, and further parity conditioning costs a bounded multiplier.
A union bound at this single native label gives conditional success
probability \(O(b^{-1/6}+s/b)=o(1)\).
This obstruction applies to sampling the next suffix with fresh
independent signs, even with adaptive means. A joint law for both
suffixes, or a diffusion that imposes more than parity and a fixed
bit on the second suffix, is outside its scope.

## Independent tie choices on the two axes

Even when the remaining corner is free to be chosen by any method,
independent uniform choices among the tied row assignments on the
two axes rarely leave a completable exterior. Fix the successful
words, their score groups, and the sets of selected donor labels
in those groups. Uniformly permute the labels inside each group,
independently in the two donor panels. If the two axes have
\(g_B,g_C\) groups, the probability that a uniformly chosen lower
head admits *any* sign suffix perpendicular to all native rows is
\[
             O\big((g_B+g_C)/a+a^{-1/2}\big).
\]
The chance the whole fixed exterior admits a Hadamard completion
obeys the same bound. On the good score event this is
\(O(\sqrt{\log b/b})\). Thus the high success probability for
installing the two pivots does not carry over to choosing the
remaining lines by rounding or by diffusion at this random exterior.
The independence assumption concerns the choice of the fixed panels;
the bound allows arbitrary subsequent coupling in the corner.

For a lower label \(l\), write \(c_l=C_{*,l}\). Its target at a
native position \(i\), before orienting the row of \(B\), is
\(-w_i(Ac_l)_i\). Fix the first-axis groups and draw \(I\) uniformly
among the \(a\) positions, then draw \(I'\) uniformly in the group
containing \(I\). Both indices are uniform marginally and they
coincide with probability \(g_B/a\). Conditional on \(C,l\), let
\(F_l\) be the probability that their two targets agree.

Let \(q_i=-w_i A_{i,*}\operatorname{diag}(z)\). These rows are
orthogonal sign words. Conditional on \(I\ne I'\), the vector
\(u=q_I-q_{I'}\) has squared norm \(2a\), with entries \(-2,0,2\).
The C-panel row orientations have been absorbed into \(q_i\).
If \(P\) projects onto the vectors constant on the \(C\)-groups,
then \(\mathbb E\|Pu\|^2\le4g_C\) before conditioning, by the two
uniform marginals. For a random physical column \(l\), let \(s_j\)
be the mean of its unoriented donor signs over group \(j\) of size
\(m_j\). Orthogonality gives
\(\mathbb E_l\sum_j m_j s_j^2=g_C\). Groups with \(|s_j|>1/2\)
therefore contain \(O(g_C)\) positions in expectation. Each such
position can contribute at most sixteen to the within-group sum of
squared deviations of \(u\). Except with probability
\(O((g_B+g_C)/a)\), the other groups together have within-group
squared deviations at least \(a\), by Markov's inequality.

Within each surviving group pair the positions to maximize the number
of pairs with unequal \(u\)-values, leaving one unpaired if needed.
A uniform pairing shows that this maximum is at least
\(\sum_{i\in j}(u_i-\bar u_j)^2/16\): a specified pair is selected
with probability at least \(1/m_j\), and its squared difference
is at most sixteen. After the donor signs are permuted, each selected
unequal pair has opposite signs with probability at least \(3/8\).
The number of such pairs is at least \(c a\) except with probability
\(O(1/a)\). Indeed its mean is at least \(3a/128\), and its variance
is \(O(a)\). Revealing the independent group permutations a position
at a time gives martingale differences bounded by two, since two
possible next labels are interchanged by a transposition.
Conditional on the unordered contents of all these pairs, the swaps
inside them are independent fair choices. Among the opposite-sign
pairs at least half have the same nonzero absolute \(u\)-difference,
either two or four. A sum of that many fair signs has maximum atom
\(O(a^{-1/2})\). This bounds the chance that the difference of the
two targets is zero. Averaging proves
\(\mathbb E_{C,l} F_l=O((g_B+g_C)/a+a^{-1/2})\).

It remains to allow all candidate suffixes. In group \(j\) of the
\(B\) panel let \(k_{js}\) count the prescribed second targets of
value \(s\), and let \(k_j=\sum_s k_{js}\). The number of different
target lists under group permutations is
\(L_0=\prod_j k_j!/\prod_s k_{js}!\). The elementary factorial
bounds give \(\log L_0\ge a(-1-\log F_l)\): the weighted mean
of the within-group entropies is at least minus the logarithm of
their weighted mean collision probability, by Jensen's inequality.
If \(F_l\le e^{-4}\), then \(L_0\ge e^{3a}\).
For each fixed sign suffix the probability over the independent
\(B\)-permutations of realizing the required list is zero or
\(1/L_0\). A union bound over its \(2^b\) possibilities is
exponentially small since \(b/a\to1\). Markov's inequality bounds
the chance \(F_l>e^{-4}\) by \(e^4\mathbb EF_l\), proving the claim.

## Keeping both exact lines in a square orthogonal modulo eight

At every sufficiently large \(n\equiv4\bmod 8\), the two-axis
sampler above can retain both of its exact lines in a sign square
whose row and column Grams are \(nI\bmod8\). In this square the
first \(a+1\) rows are mutually perpendicular over the integers,
as are the first \(a+1\) columns. Thus the first lower row satisfies
all \(a\) mixed row equations, and the first right-hand column
satisfies all \(a\) mixed column equations. The entries in their
common cell agree.

Use the dyadic grid for the smaller order \(a\). To do this in the
near-half prime estimate, place the prime \(p\equiv n-1\bmod Q\)
just *above* \(n/2+D\), where \(D=n^{7/8}(\log n)^2\) and \(Q\) is
the uniform dyadic grid step, at least eight. The same prime estimate
applies on an interval of length \(O(n^{21/40})\) there. Then \(b=p+1\)
is an order-\(b\) Paley source, \(b\equiv4\bmod8\), \(8\mid a=n-b\),
and \(d=b-a=(2+o(1))D\). The signed score matching works with these
sources. A trial has the strict surplus above with probability
\(1-O((\log n)^{-3/2})\). Every such trial admits the modular filling
claimed here. [Near-half prime estimate](partial_row_join.md)

**Testing additional rows and columns.** Normalize the first row
and column to be positive, and use negative bits as coordinates.
The binary parameter space is the even subspace \(V\) of length
\(n-1\), with \(q(x)=\mathrm{wt}(x)/2\bmod2\). An isometry \(T\)
sends \(t_i=\mathbf1+e_i\) to row word \(R_i\), and sends column
word \(c_j\) to \(t_j\). The original \(a-1\) nonfirst rows and
\(a-1\) nonfirst columns define an isometry on a subspace of
codimension \(d\). We describe how to test new data before completing
this isometry. [Binary parametrization and Witt extension](binary_completion_of_a_join.md#the-binary-isometry-and-the-prescribed-entries)

On the input side restrict to the \(b\) bottom coordinates. Choose
the base row \(h_0\) of the donor used for \(C\), and for every
other donor row \(h_i\) put \(u_i=\operatorname{bit}(h_i h_0)\),
with multiplication coordinatewise. The original \(a-1\) row
labels restrict to the constant word. The original column words
restrict, up to constants, to the \(a-1\) retained \(u_i\).
Write \(S\) for the span of these words and the constant. All
\(u_i\) have weight \(b/2\), and any two distinct ones intersect
in \(b/4\) positions. Their mutual dot products are thus one over
\(\mathbb F_2\), and their self-products are zero.

Choose any one omitted label \(o\). Define a \(d\)-bit linear map
on words \(v'\) of length \(b\) by
\[
   \sigma(v')=
     \bigl(\mathbf1\cdot v',\,((u_i+u_o)\cdot v')_{i\ne o
                                      \text{ omitted}}\bigr).
\]
Its kernel is precisely \(S\). All displayed functionals vanish on
\(S\). To see their independence, a sum of the \(u_i+u_o\) is an
even-length combination of omitted \(u_j\). Its dot product with
each omitted \(u_j\) recovers that label's coefficient. A constant
word has zero dot products with all these \(u_j\). This proves
independence, including the first functional. Also \(\dim S=a\):
dot a purported relation with an omitted \(u_j\) to find that it
uses an even number of retained terms, then dot with each retained
\(u_j\) to recover its coefficient. Hence the dimensions agree.
Restriction from \(V\) onto the bottom coordinates is surjective,
since a head bit can correct parity. The test \(\sigma\) therefore
identifies the quotient of \(V\) by the old input subspace with
\(\mathbb F_2^d\). Use the same test with the donor for \(B\), on
the right \(b\) coordinates, for the quotient on the output side.

Now prescribe \(r\) further rows and \(s\) further columns, agreeing
on all intersections with one another and the old data. Suppose the
prescribed rows are mutually perpendicular and the prescribed columns
are mutually perpendicular, including the old lines in both cases.
On the input side enter the new row labels \(t_i\) and new column
words \(c_j\) in the test. On the output side enter the respective
row words \(R_i\) and column labels \(t_j\). If **both** resulting
lists of \(r+s\) binary vectors have rank \(r+s\), all the prescriptions
extend together to a modular square. Indeed both full lists of
generators are then independent. Their \(q\)-values and their polar
products agree by the integer orthogonality within each axis and the
agreement at the row-column intersections. The assignment extends
linearly to an isometry of the two subspaces and hence to all of \(V\)
by Witt's theorem. Later choices of marks can use the same tests with
the earlier marks kept in the lists.

**The two marks pass.** The new row and column both use the first
position in the larger donor. Modulo constants their two input
restrictions are \(e_1\) and
\(\operatorname{bit}(v h_0)\), respectively. Both have odd weight
because \(v\) has odd weight and the normalized donor rows have even
weight. Choose two omitted rows \(h_i,h_j\) at which the scores
\(h_i\cdot v,h_j\cdot v\) are \(+2,-2\). Their difference
functional \(u_i+u_j\) is in the span used by \(\sigma\). It has
zero first entry because both donor rows begin with \(+1\). In
contrast,
\[
   (u_i+u_j)\cdot\operatorname{bit}(v h_0)
      \equiv\frac{h_i\cdot v-h_j\cdot v}{4}=1\pmod2 .
\]
For this identity expand each sign product in negative bits. The
two \(u\)'s have equal weight, so their weight terms cancel in the
difference. Thus the two test vectors are distinct and both have
first bit one. They are independent. The same proof on the output
side uses the omitted \(+2,-2\) scores against \(y\).

There are many modular completions of each successful boundary.
Write \(N_0\) for the number at its fixed exterior before installing
the two marks. The possible joint images of the two independent new
input vectors number at most \(2^d2^{d-1}\): their prescribed polar
products with the old image, and then with the first new image, give
independent linear equations in \(V\). The stabilizer of the old
data acts transitively on the attainable image pairs, so all fibers
have the same size. At least \(N_0/2^{2d-1}\) modular corners retain
the two exact lines. For \(h=r+s\) independent marks the analogous
fraction is at least \(2^{-hd+h(h-1)/2}\).
The remaining mixed integer equations are still needed for an
ordinary completion at this width. [Size of the unrestricted fiber](binary_completion_of_a_join.md#counting-the-extensions)
