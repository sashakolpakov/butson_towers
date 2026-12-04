# Recovering the ordinary frame count from two neighbor steps

Let \(4\mid n\), let \(I=\mathbb Z^n\), and let \(h_n\) count ordered,
labeled sign matrices with Gram matrix \(nI_n\). There is an exact
signed formula for \(h_n\) using frames in lattices reached from \(I\)
in two prime-neighbor steps. Every endpoint used in the formula differs
from \(I\) as an embedded lattice. The coefficients can be computed
before counting any characteristic frames. A second inversion uses one fixed
prime and only cyclic displacements. In that formula the first \(ng\)
positive depths suffice, where \(g\) is the genus class number.

## Choosing the coefficients

Let \(X\) be the finite set of isometry classes in the genus of \(I\),
and put \(g=|X|\). For a good odd prime \(p\nmid n\) define
\[
 (T_p f)(L)=\sum_{J\text{ a }p\text{-neighbor of }L} f(J).
\]
Neighbors here are embedded lattices, counted once each. Write \(d_p\)
for their number. The operators are self-adjoint for the inner product
with weights \(1/|O(L)|\), by counting marked neighbor pairs. Operators
at distinct primes commute since the two local lattices can be chosen
in either order. [Chenevier, §§4–6](https://arxiv.org/pdf/2104.06846#page=13)

Choose \(g+1\) distinct good primes, and let \(e\) be the indicator
of the standard isometry class. The integral vectors \(T_p e\) in
\(\mathbb Q^X\) admit a nonzero relation
\[
         Ue=0,\qquad U=\sum_p a_pT_p,\qquad a_p\in\mathbb Z.
\]
One can find the relation from the Gram matrix of these vectors.
Up to the common factor \(1/|O(I)|\), its \((p,q)\) entry is
\((T_pT_q e)(I)\), a count of two-step paths ending in the standard
*isometry class*. To recognize that class, count antipodal unit pairs.
Distinct pairs are orthogonal, and \(n\) pairs give a unimodular
orthonormal basis. One may therefore assemble the Gram matrix without
constructing a Hadamard matrix or even tabulating the whole genus.
Adding primes until the Gram matrix becomes singular terminates by
dimension \(g\).

Write \(S_p f(I)\) for the sum of \(f(K)\) over paths \(I\to J\to K\)
of two \(p\)-steps with \(K\ne I\) as embedded lattices. Each of the
\(d_p\) choices of \(J\) permits exactly one step back to \(I\).
Thus \(S_p f(I)=(T_p^2 f)(I)-d_p f(I)\). Write
\(C_{pq} f(I)=(T_pT_q f)(I)\) for distinct primes. Put
\(c=\sum_p a_p^2d_p>0\). Since \(U\) is self-adjoint and \(Ue=0\),
we have \((U^2f)(I)=0\) for every genus function \(f\). Expansion gives
\[
 \boxed{\displaystyle
 f(I)=-\frac1c\left(\sum_p a_p^2 S_p f(I)
            +2\sum_{p<q}a_pa_q C_{pq} f(I)\right).}
 \tag{1}
\]
The right side can be counted directly on displaced lattices. In
particular, the subtraction used to *derive* \(S_p\) does not require
knowing \(f(I)\) to *enumerate* \(S_p\).

## Which theta coefficients enter

Take \(r(L)\) to count ordered orthogonal characteristic vectors of
squared norm \(n\) forming a full frame. Then \(r(I)=h_n\). Along
a \(p,q\) path with \(p\ne q\), \(K/(K\cap I)\) is cyclic of order
\(pq\), and \(K\) determines the intermediate lattice by its
localizations. Along two \(p\)-steps the order of this displacement
group divides \(p^2\). Indeed \((I+J+K)/I\) is an extension of a
quotient of \(K/(K\cap J)\) by \((I+J)/I\). Order \(p\) cannot occur:
a single \(p\)-step has odd local spinor-norm valuation, while two
steps have even valuation. Thus the nonreturning displacement groups
are cyclic of order \(p^2\) or elementary of order \(p^2\).
For these paths \(S_p\) counts the intermediate lattices as well.
[Chenevier, Corollary 4.4](https://arxiv.org/pdf/2104.06846#page=14)

For any such frame \(F\) in \(K\), its rows span \(K\) locally at
the primes used in the path because its Gram determinant \(n^n\) is
a unit there. At every other prime the ambient lattice is \(I\).
Consequently \(F\) recovers \(K\) from those local row spans.
Clearing denominators by the exponent \(D\) of the displacement group
produces an odd integer numerator with Gram \(nD^2 I_n\).
Conversely the local row spans of an odd numerator divided by \(D\)
determine whether it has the prescribed displacement. If they do,
they define a unique such \(K\) and the rows give its characteristic
frame. This gives a Gram-coefficient realization of every summand
of (1), with the path multiplicity above. The exponent \(D\) is
\(pq\), \(p^2\), or \(p\), respectively. The numerator cannot reduce
to an integral frame before this displacement is removed.
[Single-step correspondence](theta_neighbor_coefficient.md#rank-one-and-a-single-neighbor)

For a nonnegative \(r\), (1) gives a specific sufficient and
necessary inequality for \(h_n>0\):
\[
 2\sum_{p<q,\ a_pa_q<0}|a_pa_q| C_{pq}r(I)
 >
 \sum_p a_p^2 S_pr(I)
 +2\sum_{p<q,\ a_pa_q>0} a_pa_q C_{pq}r(I).
 \tag{2}
\]
A positive main term for each count settles neither side of this
strict comparison. More generally, if a convex combination of
normalized kernels recovers \(f(I)\) for every nonnegative \(f\),
its endpoint law must be the point mass at the standard class.
This follows by testing the indicator of its complement. In any
genus with several classes, the normalized large-prime single-step
kernels have positive mass on other classes by Chenevier's theorem
for this genus. Taking mixtures of these kernels cannot isolate the
standard class. Formula (1) specifies the signed correction exactly.
It supplies neither a uniform estimate for (2) nor an efficient
bound on the calibration cost.

## An independent two-class check

At rank nine the odd unimodular genus consists of \(I_9\) and
\(E=E_8\perp I_1\). They have 18 and 2 oriented units, respectively.
We test (1) on the count of vectors of squared norm two, whose values
are \(144=4\binom92\) and \(240\). This smaller genus tests the
inversion without using a Hadamard count. [Chenevier's classification tables](https://gaetan.chenevier.perso.math.cnrs.fr/unimodular_lattices/index_uni.html)

Here \(d_p=(p^8-1)/(p-1)\), and
\(e_p=(p^3+1)(p^4-1)/(p-1)\) is the number of isotropic lines
in the perpendicular of a coordinate unit in \(I_9/pI_9\).
If \(x_p\) neighbors of \(I_9\) are standard, summing oriented units
in all its neighbors gives
\[
 18x_p+2(d_p-x_p)=18e_p+r_9(p^2)-18,\qquad
 r_9(k)=[z^k](1+2\sum_{j=1}^{\lfloor\sqrt{k}\rfloor}z^{j^2})^9 .
\]
Each old unit occurs in \(e_p\) neighbors. Each new unit is \(w/p\)
for a vector \(w\) of norm squared \(p^2\) nonzero modulo \(p\), and
its residue line determines exactly one neighbor. There are 18 omitted
vectors \(w\) divisible by \(p\). The ratio of the automorphism orders
\(|O(E)|/|O(I_9)|=15/2\) gives the other row by detailed balance.
In the order \((I_9,E)\) the resulting counts are

| \(p\) | \(r_9(p^2)\) | First row of \(T_p\) | Second row |
|---|---:|---:|---:|
| 3 | 34,802 | (3,024, 256) | (1,920, 1,360) |
| 5 | 1,256,562 | (88,440, 9,216) | (69,120, 28,536) |
| 7 | 13,269,330 | (864,032, 96,768) | (725,760, 235,040) |

The first row at three has a separate check. An isotropic line has
support \(j=3,6,9\). Its neighbor has
\(2(9-j)+2\binom{j}{(9-j)/3}\) units: a nonintegral unit has centered
numerator entries of magnitude one on that support, and changing a
magnitude to two increases the squared norm by three. Only full
support gives two units, and there are \(2^8=256\) such lines.

The first columns give \((a_3,a_5,a_7)=(290646,-34880,2553)\)
and \(c=402150325930080\). For the norm-two test the three
nonreturning sums, in prime order, are
\[
 (1656478464,\ 1476762800256,\ 143141617737216).
\]
The three mixed sums, in the order \((3,5),(3,7),(5,7)\), are
\[
 (49501624320,\ 487673536512,\ 14540747304960).
\]
Substitution into (1) gives exactly 144.

## One prime and only cyclic displacements

Fix any odd \(p\nmid n\) with \(4\mid n\), and write \(n=2s\). Let
\(H_a\) sum over lattices \(K\) that agree with the starting lattice
away from \(p\) and for which \(K/(K\cap L)\) is cyclic of order
\(p^a\). Write \(d_a\) for their number, \(K_a=H_a/d_a\), and
\(K_0=H_0=1\) for the identity operator. There are rational numbers
\(b_a\), computable without the frame function, such that
\[
             f(I)=\sum_{a=1}^{ng} b_a (H_a f)(I)
             \quad\text{for every genus function }f.                \tag{3}
\]
In particular, only one denominator direction is needed.

**Proof.** The form at \(p\) is split: it is unimodular of rank
\(2s\) with \((-1)^s\det I=1\). Choose a hyperbolic basis and let
\(\lambda=e_1\) be the dominant coweight that multiplies one basis
vector by \(p\) and its partner by \(p^{-1}\). The Cartan decomposition
identifies the cyclic displacement of order \(p^a\) with the double
coset of \(a\lambda\). The connected special orthogonal group gives
the same lattice orbit as the full orthogonal group: a determinant
minus one unit reflection in the perpendicular of the chosen
hyperbolic plane fixes both lattices. Thus either determinant of an
integral isometry carrying one member of the orbit to another is
available. [Chenevier, §§4.2 and 6.2](https://arxiv.org/pdf/2104.06846#page=27)

Write \(W\) for the Weyl group, \(z^\nu\) for the torus monomial of
coweight \(\nu\), and \(\mathcal J\subset\mathcal K\) for an Iwahori
subgroup inside the connected hyperspecial subgroup. Macdonald's
formula for the *normalized* double-coset measure reads
\[
 \operatorname{Sat}(K_a)
  =[\mathcal K:\mathcal J]^{-1}
   \sum_{w\in W} w\!\left(\prod_{\alpha>0}
         \frac{1-pz^{\alpha^\vee}}{1-z^{\alpha^\vee}}\right)
             \big(p^{-(s-1)}z^{w\lambda}\big)^a
                       \qquad(a\ge0).
\]
Here \(\langle\rho,\lambda\rangle=s-1\) in type \(D_s\). The minus
sign in the exponent of \(p\) comes from the square root of the Borel
modulus in the dominant chamber. At \(a=0\) the formula gives the
constant 1, the transform of the identity measure.
[Haines–Kottwitz–Prasad, (5.2.3) and Theorem 5.5.1](https://www.math.umd.edu/~tjh/IHA.aug.03.pdf#page=16)

The orbit of \(\lambda\) consists of the \(n\) weights
\(\{\pm e_i:1\le i\le s\}\). Therefore the displayed sequence is
annihilated by the polynomial in the forward shift \(Z_a\mapsto
Z_{a+1}\) given by
\[
               P(t)=\prod_{\nu\in W\lambda}
                         (t-p^{-(s-1)}z^\nu).
\]
This follows first in the field of torus rational functions, term by
term. The coefficients of \(P\) and the transforms of the \(K_a\)
are invariant Laurent polynomials, so the recurrence also holds at
parameters where the individual fractions in Macdonald's formula
have poles. Its constant coefficient is \(p^{-n(s-1)}\).

The coefficients of \(P\) are invariant under all signed permutations.
In particular they are fixed by the outer action of determinant
minus one in the full orthogonal group. Their inverse Satake
transforms act on functions on the original full genus: one can
first pull those functions back to the connected hyperspecial level
at \(p\), where the operators commute with the extra determinant
coset and hence preserve the pullbacks. On this \(g\)-dimensional
space the spherical operators in the recurrence commute and admit a
common eigenbasis. Indeed inversion preserves the double cosets
since \(-1\in W(D_s)\) for even \(s\), and the real operators are
self-adjoint for genus mass.

For each joint character specialize \(P(t)\) to a scalar polynomial.
Their product, taking one for each distinct character on this space,
has degree at most \(ng\) and nonzero constant coefficient. It
annihilates the sequence of operators \((K_a)_{a\ge0}\), since it
annihilates it on each eigenvector. The recurrence at zero expresses
the identity as a linear combination of the positive-depth terms.
The vectors \(H_a e\) and \(e\) are integral, so the resulting linear
system has a rational solution. In practice one can solve
\(e=\sum b_a H_a e\) by the Gram test above; self-adjointness gives
(3). This argument bounds the required depth without computing any
Satake parameters.

For \(f=r\), every term \((H_a r)(I)\) counts odd integer matrices
\(M\) of Gram \(np^{2a}I_n\) with that exact cyclic displacement.
The rows of \(M/p^a\) must generate a self-dual lattice at \(p\)
whose quotient by its intersection with \(I_p\) is cyclic of order
\(p^a\). Self-duality follows from the integral Gram with determinant
a \(p\)-unit. At other primes one keeps \(I\). This gives a bijection
with characteristic frames at the stated endpoints, and the nonzero
image of \(M\bmod p\) has rank one. For \(a>1\) the full local
elementary divisors specify the cyclic condition. All counts in (3)
have positive depth, and the identity involves cancellation. Its
nonzero evaluation at each sufficiently large order would prove the
desired existence assertion.

### One-prime numerical check

The same rank-nine genus gives a check on (3), with the odd-rank
split group in this example. At \(p=3\) let \(H_1=T_3\) and let
\(H_2\) count cyclic nine-neighbors. Their number is
\(3280\cdot3^7=7173360\): an isotropic line modulo 3 has \(3^7\)
primitive projective isotropic lifts modulo 9. This is the smooth
quadric of dimension seven. Each cyclic nine-neighbor corresponds
to one such line. Indeed a primitive generator \(w\bmod9\) can be
lifted to have \(w^2=0\bmod81\), and the lattice is
\(\{z\in I_9:z\cdot w=0\bmod9\}+\mathbb Z(w/9)\).
The possible lifts of the same projective line give the same lattice
by the norm congruence.

Count the units in these endpoints according to their least
denominator. Each of the 18 integral units occurs in
\(1120\cdot3^6=816480\) endpoints, by lifting the lines in its
eight-dimensional perpendicular. Each unit \(w/9\) of denominator
nine determines its line and therefore one endpoint. There are
\(r_9(81)-r_9(9)\) of these.

A unit \(u=w/3\) of denominator three occurs in a unique
three-neighbor \(J\). The cyclic nine-neighbors containing it are
reached from \(J\) by the outgoing isotropic lines perpendicular to
\(u\) that pair nontrivially with the line \(b\) of the return edge.
To see the latter criterion, the kernel of \(J/3J\to (J+I_9)/I_9\)
is \(b^\perp\). An outgoing generator divided by three has
denominator nine exactly when its numerator is outside that kernel.
Every cyclic nine-neighbor has a unique intermediate three-neighbor:
its primitive isotropic line modulo nine reduces to the defining
line modulo three. Since \(u\notin I_9\), \(b\cdot u\ne0\bmod3\).
The projection of \(b\) in \(u^\perp\) has nonzero squared norm
\(-(b\cdot u)^2\). Its perpendicular within \(u^\perp\) therefore
has nondegenerate rank seven and \((3^6-1)/2=364\) isotropic lines.
Each such \(u\) occurs in \(1120-364=756\) endpoints.

The finite polynomial above gives \(r_9(81)=76168850\). The total
oriented unit count over cyclic nine-neighbors is therefore
\[
 18\cdot816480+(34802-18)\cdot756+76168850-34802=117127392.
\]
Solving for the two classes with 18 and 2 units gives the first
row of \(H_2\) as \((6423792,749568)\). Together with the independently
computed \(H_1\) row this gives, for every function on this genus,
\[
             2430480 f(I_9)=2928 (H_1 f)(I_9)-(H_2 f)(I_9).
\]
For the norm-two count the two entries are \(496896\) and
\(1104922368\). Their signed combination gives \(2430480\cdot144\).
