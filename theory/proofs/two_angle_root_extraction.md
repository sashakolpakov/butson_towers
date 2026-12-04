# Extracting a Hadamard matrix from an isotropic law on sign words

Let \(X,Y\) be independent draws from a law on \(\{-1,1\}^n\) with
\(\mathbb E[XX^{\mathsf T}]=I_n\). Write
\[
 e=\Pr\{X^{\mathsf T}Y\notin\{0,\pm n/2,\pm n\}\}.
\]
If \(e=0\), the integer span of the support contains the rows of a
Hadamard matrix of order \(n\). The conclusion still holds for
\(e<1/(1536n^3)\). The extraction can introduce words absent from
the support.

In the exact case put \(q=\Pr(X^{\mathsf T}Y\ne0)\) and
\(c=\Pr(Y=\pm X)\). Isotropy gives
\(\mathbb E[(X^{\mathsf T}Y/n)^2]=1/n\), so \(q+3c=4/n\).
Thus half-order inner products can contribute to the input failure
rate. Both pair failure rates in the extracted square are zero.

**At orders \(n\equiv4\pmod8\), \(n>8\), the exact condition already
requires a Hadamard basis in the support.** Indeed, the parity of the
number of minus signs is well defined on antipodal pairs. Distinct
lines of the same parity are orthogonal, since distance \(n/4\) or
\(3n/4\) is odd. Between the two parities the absolute inner product is
\(n/2\). If both parities occur, Bessel's inequality against a unit
word of the opposite parity bounds the number of lines in each class
by four. Such a law cannot span \(\mathbb R^n\). A single parity
therefore occurs, with exactly \(n\) orthogonal lines by isotropy.
The same conclusion follows by examining the coordinates on which a
pair disagrees. [Quarter-order rigidity](modular_rigidity.md)

This gives a stronger probability estimate in the same residue class.
For \(n>16\) and \(e<2/n^2\), the support contains a whole Hadamard
basis. For \(e<16/n^2\), it contains \(n-7\) orthogonal directions,
enough to complete a matrix by Verheiden's theorem. To see this, let
\(u_i=x_i/\sqrt n\) represent the distinct rays of masses \(p_i\).
The matrix with rows \(\sqrt{np_i}\,u_i^{\mathsf T}\) has orthonormal
columns. Draw an \(n\)-row subset with probability its squared
determinant. Cauchy–Binet normalizes the law. The inclusion probability
of two different rows is \(n^2p_i p_j(1-\langle u_i,u_j\rangle^2)\),
by the two-row Gram minor identity for this projection.
The expected count of disallowed pairs is at most \(n^2e/2\).
Some draw has zero such pairs under the first bound, or at most seven
under the second. Delete one endpoint per disallowed pair. The
remaining distinct lines form a compatible set of size greater than
eight, so the parity argument makes them perpendicular. A single draw
has at most seven disallowed pairs with probability at least
\(1-n^2e/16\), by Markov's inequality. Verheiden's completion can use
words outside the original support.
[Projection minor identity](volume_pair_probability.md) ·
[Verheiden, Theorem 4.5](https://thesis.caltech.edu/2899/01/Verheiden_ep_1978.pdf#page=25)

## A compatible subset of the support

Call two words compatible if their inner product is allowed. In the
exact case let \(F\) be the whole support. Otherwise discard words
whose probability of incompatibility with a fresh draw exceeds
\(\lambda>0\), losing mass at most \(e/\lambda\).
Take an inclusion-maximal compatible subset \(F\) of the remaining
words. The vectors \(r_x=\sqrt{2/n}\,x\) for \(x\in F\) have squared
length two and integral pairings. They generate an even integral
lattice \(L\) in their span.

At rank \(k\), at most \(3k/2\) of these roots generate \(L\).
Start with \(k\) independent ones. Their lattice has covolume at most
\(2^{k/2}\) by the determinant bound, and its dual contains \(L\).
Each additional generator outside the current lattice reduces its
covolume by a factor of at least two. The final covolume is at least
one, since its square is a positive integer.

A remaining candidate compatible with those generators has integral
pairings with every vector of \(L\) after scaling. Its pairing with
any root of \(F\) lies between \(-2\) and \(2\), so maximality puts
the candidate in \(F\). Thus
\[
 \Pr(X\notin F)\le e/\lambda+(3n/2)\lambda\le\sqrt{6ne}
 \qquad\text{for }\lambda=\sqrt{2e/(3n)} .
\]
In either case \(h=n\Pr(X\notin F)<1/16\).
Put \(T=\mathbb E[XX^{\mathsf T}\mathbf 1_{X\in F}]\).
The positive semidefinite matrix \(I-T\) has trace \(h\). Thus
\((1-h)I\preceq T\preceq I\), and \(L\) has full rank.

## Recovering signs from roots

Each physical coordinate \(\phi_j(v)=\sqrt{n/2}\,v_j\) takes values
\(\pm1\) on the generators. These functionals are integral on \(L\)
and have the same reduction \(\chi\) modulo two. On a root \(r\)
with \(\chi(r)=1\), the \(n\) integers \(\phi_j(r)\) are odd and
their squared sum is \(n\). They are all signs.

The classification of root lattices decomposes \(L\) as an orthogonal
sum of components \(A_d,D_d,E_6,E_7,E_8\). Every root belongs to
one component, since a nonzero component vector has squared length
at least two. The following argument finds a basis of perpendicular
odd roots in each component. [Witt's classification](https://doi.org/10.1007/BF02940749)
· [Coordinate models of the root lattices](https://people.math.harvard.edu/~elkies/M272.19/sep30.pdf)

Fix a component \(C\) of dimension \(d\). If \(|\langle w,r_x\rangle|=1\)
on its retained generators, then \(2w^{\mathsf T}T_Cw=\operatorname{tr}T_C\),
where \(T_C\) is the restriction of \(T\) to \(C\). Both sides equal
\(n\) times the mass of its generators. Hence
\[
       (1-h)d/2\le\|w\|^2\le d/[2(1-h)].                   \tag{1}
\]
In particular (1) holds for the vector \(w\in C^*\) representing
any one physical coordinate. Pairing with this \(w\) gives \(\chi\)
on the component after reduction modulo two.

**The \(A\) and \(D\) components.** In \(A_d\) a parity on the
differences \(e_i-e_j\) assigns bits to \(d+1\) points. If the
ones form \(P\), of size \(a\), the vector
\(w=\mathbf1_P-a\mathbf1/(d+1)\) pairs to \(\pm1\) on every odd
difference. Its squared length is \(a(d+1-a)/(d+1)\le(d+1)/4\),
contradicting (1) for \(d\ge2\). A generating root suffices in \(A_1\).

In \(D_d\), write \(\chi(e_i-e_j)=p_i+p_j\).
All \(\chi(2e_i)\) take one value \(c\), so
\(\chi(e_i+e_j)=p_i+p_j+c\). If \(c=1\), the vector with coordinates
\((-1)^{p_i}/2\) pairs to \(\pm1\) on all odd roots, and its squared
length \(d/4\) contradicts (1). For \(c=0\) both signs on a cross
pair of the two bit classes give odd roots. With \(J\) diagonal,
equal to \(+1\) on one class and \(-1\) on the other, each retained
root satisfies \(r_x^{\mathsf T}Jr_x=0\). Hence
\[
 |\operatorname{tr}J|=|\operatorname{tr}(J(I_C-T_C))|
                       \le\operatorname{tr}(I_C-T_C)\le h<1 .
\]
The classes have equal size. Match them and take both \(e_i+e_j\)
and \(e_i-e_j\) on each pair. These are \(d\) perpendicular odd roots.

**The exceptional components.** Use the physical coordinate \(w\) in
(1). The Gram determinants of \(E_6,E_7,E_8\) are \(3,2,1\).
In \(E_6\), \(3w\in E_6\) shows \(3\|w\|^2\in\mathbb Z\) and
\(9\|w\|^2\in2\mathbb Z\). Thus \(\|w\|^2\in(2/3)\mathbb Z\),
which misses (1).

In the sum-zero model of \(E_7\) the roots are \(e_i-e_j\) and
\(r_S\), with \(+1/2\) on a four-subset \(S\) of eight points and
\(-1/2\) elsewhere. Here \(2w\in E_7\) forces \(2\|w\|^2\in\mathbb Z\).
The only value in (1) is \(7/2\). Pairings with differences give a
common fractional part \(s\) for all coordinates of \(w\).
Pairings with \(r_S\) give integral four-coordinate sums, hence
\(4s\in\mathbb Z\). Integer coordinates cannot give norm squared
\(7/2\), and eight half-integer coordinates have squared sum in
\(2+2\mathbb Z\), by the residues of odd squares modulo eight.

Up to sign write \(w_i=z_i+1/4\). Then \(\sum z_i=-2\) and
\(\sum z_i^2=4\), so permutation leaves the two forms
\[
 (-7/4,1/4,\ldots,1/4),\qquad
 (5/4,-3/4,-3/4,-3/4,1/4,1/4,1/4,1/4).
\]
Reflecting the second in \(r_{\{1,2,3,4\}}\) gives the negative of
the first. For the first vector every \(r_S\) pairs to \(\pm1\).
Take one half of each of the seven balanced rows of the order-eight
Sylvester matrix and undo the isometries. This gives the basis.

The self-dual \(E_8\) consists of integer vectors or vectors with
all coordinates in \(1/2+\mathbb Z\), in either case having even sum.
Evenness and (1) force \(\|w\|^2=4\). The possible absolute coordinate
patterns are one 2, four ones, or one \(3/2\) and seven \(1/2\)'s.
For the last pattern the number of negatives is odd, by the even-sum
condition. Permutations and even sign changes act transitively on
each pattern. Reflecting \(2e_1\) in the all-positive half root gives
the half-integral pattern. For four positive ones take a half root
negative at one occupied and one unoccupied place, positive at the
other six. Its inner product with the vector is one, so reflection
also gives the half-integral pattern. Thus we can take \(w=2e_1\).
Half of every row of the order-eight Sylvester matrix belongs to
\(E_8\) and pairs to \(\pm1\) with \(w\), giving eight orthogonal
odd roots.

Combine the component bases and return to the original scale.
The result has \(n\) perpendicular sign rows in the integer span
of \(F\). For an explicit law with known weights, the construction
uses its bad degrees, a maximal compatible subset and the norm-two
vectors of an integral lattice. These are finite exact operations.

## Why the existing all-order panel law misses the threshold

The matched-panel construction gives an isotropic law at every
sufficiently large \(4\mid n\). Mix the uniform law on its prescribed
rows with its tight law in their perpendicular space, giving the two
spaces masses in proportion to dimension. Every word restricts on each
panel of width \(b\) to a signed row of its order-\(b\) Hadamard matrix
\(H_b\). The same is true of every sign word in their integer span.
Indeed its panel restriction is \(z^{\mathsf T}H_b\) for an integral
\(z\), so its squared length \(b\) equals \(b\|z\|^2\). Exactly one
entry of \(z\) is \(\pm1\).

If the extraction succeeds, its \(n\) rows therefore use only native
directions on this panel. Denote their multiplicities by \(f_i\). The
principal column Gram gives \(H_b^{\mathsf T}\operatorname{diag}(f_i)H_b
=nI_b\), hence all \(f_i=n/b\). Every panel width must divide \(n\).

In the existing law the widths include \(B+T\) and \(B+2T\), with
\(T\mid B\), \(T=n^{o(1)}\) and \(B\asymp n/\log^7n\).
Their gcd is \(T\), so their least common multiple exceeds \(n\)
for all sufficiently large \(n\). Thus this law necessarily has
\(e\ge1/(1536n^3)\), irrespective of how its native words are coupled
within a draw. A different supply of sign words is needed to meet
the estimate. Existence of such a law at all large admissible orders
remains open.
[The all-order tight sign frame and its panel widths](matched_frame_covariance.md)

For \(n\equiv4\pmod8\), the same construction has the stronger lower
bound \(e\ge 2B/(25n^2)\). In any perpendicular set of its words, a
given native row on a panel of width \(b\) occurs at most
\(\lfloor n/b\rfloor\) times up to sign. Indeed its unit direction,
extended by zeros outside the panel, has squared projection \(b/n\)
onto each such unit word. Bessel's inequality therefore bounds the
whole set by \(b\lfloor n/b\rfloor\). Write \(q_0=n/B\) and take a
dyadic multiple \(t=2^jT\) between \(B/(16q_0)\) and \(B/(8q_0)\).
Such a \(t\) exists for large \(n\), and both \(B+t,B+2t\) occur on
the width ladder. The difference
\[
 \frac{n}{B+t}-\frac{n}{B+2t}
 =\frac{nt}{(B+t)(B+2t)}\in[1/24,1/8]
\]
for large \(n\). The two fractional parts cannot both lie below
\(1/25\). Some width thus has \(R=n\bmod b\ge B/25\), bounding a
perpendicular set by \(n-R\). Any compatible set of distinct lines
has size at most \(\max(8,n-R)=n-R\), by the parity argument.
Consequently every volume sample of \(n\) lines has at least \(R\)
disallowed pairs, since deleting one endpoint from each leaves a
compatible set. The expected count is at most \(n^2e/2\), proving
the claim.
