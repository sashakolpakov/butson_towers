# When a prescribed join can be completed at an odd prime

Let $a<b$ be Hadamard orders divisible by four and $n=a+b$. Fix an
order-$a$ Hadamard matrix $A$, and let $B,C$ be $a$ rows from two
order-$b$ Hadamard matrices. The three sign blocks in
\[
                 H=\begin{pmatrix} A&B\\ C^T&Z\end{pmatrix}
\]
are fixed. A completion over $\mathbb Z_\ell$ means a corner $Z$ with
$\ell$-adic integer entries such that $HH^T=H^TH=nI$.

**Theorem.** Suppose $\ell$ is an odd prime dividing $b$ and coprime
to $a$. Put $k=v_\ell(b)$. The join admits a completion over
$\mathbb Z_\ell$ if and only if the columns of $B$ and $AC$ generate
the same submodule of $(\mathbb Z/\ell^k)^a$. For $k=1$ it suffices
to compute the three ranks of $B$, $AC$ and $[B\mid AC]$ over
$\mathbb F_\ell$ and check that all are equal.

Write $R=\mathbb Z_\ell$, $K=\mathbb Q_\ell$, and $\Lambda_M=MR^b$
for the column span of an $a$-by-$b$ matrix $M$. The off-diagonal blocks
of the two Gram equations give
\[
                 AC=-BZ^T,\qquad A^TB=-CZ .
\]
If $Z$ is integral, the first gives $\Lambda_{AC}\subseteq\Lambda_B$.
Multiplying the second by $A$ gives the reverse inclusion, since
$AA^T=aI$ and $a$ is a unit. Both spans contain $bR^a$ because $BB^T=CC^T=bI$
and $A\in\mathrm{GL}_a(R)$. Their equality is therefore equivalent
to the stated finite test.

## Constructing a local completion

Assume $\Lambda_B=\Lambda_{AC}$. Let $s\in R$ be the square root
of $n/a$ congruent to one modulo $\ell$. It exists by Hensel's lemma,
since $n/a=1+b/a$ and $\ell$ is odd. Put $G=B^TB$ and
\[
 P=I_b+\frac{G}{a(s+1)},\qquad
 T=[-B^TA/a\mid I_b].
\]
Then $G^2=bG$, $P^2=I_b+G/a=TT^T$, and $PB^T=sB^T$.
In particular $P$ is invertible over $R$ (its eigenvalues over $K$
are $1$ and $s$, both units). The rows of $T$ span the perpendicular
complement of $[A\mid B]$. We seek the lower rows in the form
$SP^{-1}T$. They have Gram $nI_b$ and first $a$ columns $C^T$ as
soon as
\[
                SS^T=nI_b,\qquad SB^T=-sC^TA^T.                 \tag{1}
\]

Choose an integral $b$-by-$b$ matrix $Q$ with $Q^TQ=QQ^T=nI_b$.
Lagrange's four-square theorem gives an integer quaternion of norm $n$.
Repeat its four-dimensional left multiplication matrix along the diagonal
$b/4$ times. Both $Q$ and $Q^{-1}=Q^T/n$ are integral over $R$.

The linear map
\[
                B^Tx\longmapsto -sQ^{-1}C^TA^Tx,\qquad x\in K^a,
\]
is an isometry. Both sides have Gram form $b\,x^Tx$, since
$s^2a=n$. On the left its integral vectors correspond exactly to the
$x$ in the dual column lattice $\Lambda_B^*$, since integrality means
$x^T\Lambda_B\subseteq R$. On the right the condition is
$x\in\Lambda_{AC}^*$, since $s$ and $Q$ are units. The assumed
equality identifies the integral vectors on the two sides. Each is
the intersection of a vector subspace with $R^b$, hence a primitive
submodule (its quotient in $R^b$ is torsion-free). By the lemma below
the isometry extends to $U\in O_b(R)$. Taking $S=QU$ proves (1).
Stacking $[A\mid B]$ above $SP^{-1}T$ produces the required integral
corner. Its row Gram implies its column Gram because $H$ is square and
$n$ is nonzero.

## Extending the primitive isometry

Suppose an isometry matches bases $u_1,\ldots,u_r$ and $v_1,\ldots,v_r$
of two primitive submodules of the unimodular dot-product lattice $R^b$.
Both bases reduce to independent sets modulo $\ell$. Witt's extension
theorem over $\mathbb F_\ell$ gives an ambient isometry matching their
reductions, including when the form on the spanned subspace is
degenerate. One proof of this finite-field step splits off complementary
nondegenerate subspaces of the two spans, then chooses hyperbolic partners
for bases of their radicals in the perpendicular complements. The
remaining nondegenerate spaces have the same dimension and determinant
squareclass and so are isometric over the finite field.

Lift the ambient matrix to $G_0\in\mathrm{GL}_b(R)$. The iteration
$G\mapsto(G+G^{-T})/2$ doubles the precision of the Gram identity.
If $E=G^TG-I$ has entries in $\ell^j R$, the new
error is $E^2(I+E)^{-1}/4$, with entries in $\ell^{2j}R$. Successive
matrices agree modulo $\ell^j$ and converge to an orthogonal lift.

Suppose now $U_j$ is orthogonal and $U_j u_i\equiv v_i\pmod{\ell^j}$,
$j\ge1$. Write $h_i=(v_i-U_j u_i)/\ell^j\bmod\ell$. Equality of the
two Grams gives $\bar v_i^T h_t+h_i^T\bar v_t=0$. Choose a skew
matrix $X$ over $\mathbb F_\ell$ with $X\bar v_i=h_i$ by prescribing the
alternating form $\omega(z,\bar v_i)=z^T h_i$ on a basis extending
the $\bar v_i$, and give it zero values between pairs of extra basis
vectors. The Gram condition makes these prescriptions consistent.
Lift $X$ to a skew matrix over $R$. The Cayley transform
\[
          (I-\ell^j X/2)^{-1}(I+\ell^j X/2)
\]
is orthogonal and congruent to $I+\ell^j X$ modulo $\ell^{j+1}$.
Left multiplication by it gives $U_{j+1}$ with one more matching
digit. The limit takes each $u_i$ to $v_i$. This proves the extension
used above. [James, *On Witt's theorem for unimodular quadratic
forms II*, discussion of odd residue characteristic](https://msp.org/pjm/1970/33-3/pjm-v33-n3-p10-p.pdf#page=3)

## Exact controls and scope

Take the Sylvester matrix for $A$ and take $B=C$ to be the first $a$
rows of the normalized symmetric Paley matrix of order $b$. The following
dimensions are over $\mathbb F_\ell$. In these examples $v_\ell(b)=1$.

| $a$ | $b$ | $n$ | $\ell$ | $\dim\Lambda_B\bmod\ell$ | $\dim(\Lambda_B+\Lambda_{AC})\bmod\ell$ | Local completion |
| ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| 8 | 12 | 20 | 3 | 6 | 8 | impossible |
| 8 | 20 | 28 | 5 | 8 | 8 | exists |
| 16 | 20 | 36 | 5 | 10 | 16 | impossible |
| 64 | 68 | 132 | 17 | 34 | 64 | impossible |

The ranks of $AC$ and $B$ agree here since $C=B$ and $A$ is invertible.
Each failure rules out an integral corner for those three prescribed
blocks, even if the auxiliary matrix in the join has a denominator at
$\ell$.

The prime power in the theorem can matter. Take $a=20$, $b=36$,
and $\ell=3$. Start with the symmetric Paley matrix of order 20 for $A$
and negate rows $1,6,7,8,9,13,17$ in one-based indexing. Take $B$ to
be the first twenty rows of the symmetric Paley II matrix from the
conference matrix at 17. Take the rows of $C$ from $B$ in the signed
one-based order
$(3,4,-5,-7,6,2,-8,9,19,1,-12,-10,-13,-14,-11,-16,-20,-15,-17,18)$.
Modulo three, the column spans of $B$, $AC$ and $[B\mid AC]$ all
have dimension 18. Modulo nine their respective indices in
$(\mathbb Z/9)^{20}$ are $81,81,9$. Thus the two spans agree at the
first digit and differ at the second. The replay computes these indices
by adjoining the columns of $9I_{20}$ and taking the determinant of
the resulting integer Hermite basis.
[Exact replay](../tests/test_local_join_criterion.py)

## Two sign corners at order 20

With $(a,b)=(8,12)$ and $B=C$ as in the table, independently switch
an even number of rows and an even number of columns of $A$. All
$128^2$ ordered choices satisfy $\sum |C^TA^TB|\ge b a^2$, the
[necessary real inequality](partial_row_join.md). Every one fails the
ternary column-space test. One way to test all choices is to multiply
$AC$ on the left by the two independent ternary relations on the
rows of $B$. The product is nonzero for every choice.

One can construct a compatible $C$ by retaining $B$ and changing the
seventh row sign of the original $A$. For each sign row $z$ of length
12 with first sign positive, orthogonality to $[A\mid B]$ determines
the first eight entries $x=-zB^TA/8$. Retain the rows $[x\mid z]$
with $x$ all signs and join two when they are orthogonal. Twelve
pairwise orthogonal rows give a complete order-20 matrix. The first
eight columns of those rows give $C^T$, and extending $C$ by four
orthogonal sign rows supplies the second order-12 array $[C;E]$.
Using one for a positive entry in column $j$ and giving that bit
weight $2^{j-1}$, its twelve row masks are
$(268,3613,598,1840,2385,3172,3914,3478,1407,2855,1027,1989)$.

For these three prescribed sign blocks, $\sum|C^TA^TB|=832$ and
$b a^2=768$. An auxiliary matrix giving an ordinary sign corner is
\[
 W=\begin{pmatrix}3&3&-1&1\\3&-3&1&1\\
                   1&-1&-3&-3\\1&1&3&-3\end{pmatrix}.
\]
The first four columns of either tail matrix are independent, so the
first $4$-by-$4$ corner signs determine $W$. Testing all 65,536 choices
gives exactly two complete corners for these fixed inputs. This
recovers the known Hadamard order 20. Christou, Mitrouli and Seberry
previously exhibited an order-8 Hadamard submatrix in the Paley
matrix of order 20. [Earlier embedding, pp. 162–163](https://d-nb.info/1385324384/34#page=8)
· [Switch counts and exact completions](../tests/test_local_join_criterion.py)

## Other primes

At a prime $\ell\nmid b$, the rational corner formula in the
[partial join](partial_row_join.md) gives a local completion directly
upon taking its auxiliary matrix of dimension $b-a$ to be copies of the same
integer quaternion of norm $n$. When $n=4m$ with $m$ an odd prime,
two smaller Hadamard orders divisible by four and summing to $n$ have
no common odd prime factor. In that case the criterion tests every odd
prime dividing $b$. Common odd prime divisors of $a$ and $b$ require
separate analysis. The criterion concerns integral entries in one local
field. A single rational corner integral everywhere, with odd entries at
two, would be a sign corner by its row norms.

## Two splits of order 2396

Suppose $A$ is normalized and $C$ has an all-ones column, as happens
when its rows are drawn from a normalized larger matrix. Then the
corresponding column of $AC$ is $a e_0$, where $e_0$ selects the first
row of $B$. If $\ell\mid b$ and $\ell\nmid a$, an integral completion
at $\ell$ requires $e_0$ in the column span of $B$ modulo $\ell$.
Lifting its coefficient vector to the complete source $F$ of order
$b$ gives a codeword $y\in\operatorname{im} F$ which is one at the
first retained coordinate and zero on every other retained coordinate.
The remaining support lies among the $d=b-a$ omitted rows. The full
column code is self-orthogonal since $F^TF=bI$.

**A Paley source at $1172+1224$.** Take the symmetric normalized Paley I
arrays at primes 1171 and 1223. Take $B=C$ to be the first 1172 rows
of the larger array. This triple has no integral completion at 17.

More generally let $F$ be the normalized Paley I source from an odd
prime power $q=b-1$, with the infinity row first, and suppose this row
is the first retained row. Its finite rows are indexed by the additive
group of $\mathbb F_q$. Translation of the finite row labels fixes
infinity and permutes the finite columns up to a relabelling, since
the finite Paley entries depend on the difference of the two labels
(or their sum in the symmetric presentation). Thus all translates of
$y=(1,f)$ belong to the self-orthogonal code. For every translation $t$,
\[
                   1+\sum_{x\in\mathbb F_q} f(x)f(x+t)=0
                         \quad\hbox{in }\mathbb F_\ell .
\]
In particular the omitted finite set $S$ must satisfy
$S-S=\mathbb F_q$, hence $d(d-1)\ge b-2$. Over the prime field the
difference set of $d$ consecutive omissions has size at most $2d-1$.
The same bound holds for an arithmetic progression. Here $d=52$ and
$2d-1=103<1223$. This proves the stated failure at 17. It also applies
at 3. For $n=4m$ with $m$ prime, the smaller positive multiples of
four $a,b$ summing to $n$ share no odd prime. Thus a Paley split with
$b\equiv4\bmod8$ and $b>4$ always has an odd divisor of $b$ at which
this difference-set condition is necessary.

For a short numerical certificate, index the 1224 rows and columns
from zero, infinity first. Define $F_{ij}=1$ on the first row and
column. For $i,j>0$ set $F_{ij}=1$ when $2-i-j$ is a nonzero square
modulo 1223 and $-1$ otherwise. Let $J=(0,1,\ldots,52)$. In order
on $J$ take
\[
\begin{split}
w=(&8,1,3,10,10,1,7,2,12,12,1,9,6,4,4,7,12,9,\\
   &2,8,9,14,6,5,12,9,16,0,0,14,3,8,6,8,6,13,\\
   &0,6,9,9,10,5,15,0,8,11,11,16,5,15,5,12,15).
\end{split}
\]
These 53 coefficients satisfy $\sum_J w=1$ and
$F[1172:1224,J]w=0$ modulo 17. Set $z=B[:,J]w$. The columns of $F$
are self-orthogonal modulo 17, so $z^TB=0$. On the other hand $z_0=1$
and the first entry of $z^TAC$ is $1172\equiv16\pmod{17}$. Verifying
the 53 displayed linear equations needs only $53^2$ signs. Direct
multiplication also checks all 1224 entries of the zero relation.

**A four-row gap at $1196+1200$.** At any odd prime $\ell$ dividing
$b$, the column code of a Hadamard matrix of order $b$ has no nonzero
word of weight at most five. In fact such a codeword would give a
dependence of $k\le5$ rows of $F$ over $\mathbb F_\ell$, since
$F^Ty=0$. If $\ell\ge5$, these independent rational rows possess a
nonzero $k$-by-$k$ sign minor. Its determinant is a multiple of
$2^{k-1}$ with absolute value at most $k^{k/2}$. For $k\le5$ the
integer quotient has absolute value at most three, so the minor is
still nonzero modulo $\ell$. For $\ell=3$, lift the $k$ nonzero
coefficients to signs. The $b$ entries of the signed sum of rows have
mean square $k$, yet every entry must be divisible by three. For
$k=2,4$ all sums are even of magnitude at most four and therefore
zero. For $k=3,5$ all sums would have magnitude three. For $k=1$ a
single row has no zero entry modulo three. This proves the claim.

Consequently no such normalized triple with $b-a=4$ completes
integrally at any odd $\ell\mid b$ with $\ell\nmid a$. In particular
$1196+1200$ fails at both 3 and 5 for every choice of the four omitted
rows and every order-1200 Hadamard source.

There is also a real support bound for a sign corner. Write $u$ for
the first row of $B$ as a column vector. Its corresponding corner row
$z^T$ must satisfy $Bz=-ae_0$. Thus $x=(u+z)/2$ is a signed vector
on exactly $d/2$ positions. The vector $Fx$ is supported on at most
$d+1$ positions, since every retained row except the first is
orthogonal to $x$. Each entry of $Fx$ has magnitude at most $d/2$.
The equality $\|Fx\|^2=b\|x\|^2$ gives
\[
                          2b\le d(d+1).
\]
This also excludes an ordinary corner at $1196+1200$ for these
normalizations. The order-2396 exclusions concern the prescribed
three blocks. They impose no restriction on other constructions at
that order.

## A prime-field Paley support bound for arbitrary omissions

Let $F$ be a Paley I matrix of order $b=q+1$ with $q\equiv3\bmod4$
prime. Suppose some column $c$ of $C$ equals, up to sign, a row of
$A$ written as a column. Then a sign corner requires
\[
                          3d+2\ge b .
\]
If the corresponding retained row of $F$ is the infinity row, then
$3d\ge b$. For $1172+1224$ these inequalities fail for **every**
choice of the 52 omitted rows. The argument also excludes an ordinary
corner in the normalized [near-half construction](partial_row_join.md)
whenever its larger source is the specified prime-field Paley array
and $d=o(b)$. The rational Gram completion still exists.

To prove the bound, use the Paley matrix in its cyclic convention.
Row and column permutations or sign changes preserve the support
sizes in the argument. Write the finite part of a real input vector
$x$ as $f$ and the finite part of $Fx$ as $g$, reversing the output
labels if the symmetric convention was used. For the quadratic
character $\chi$, with $\chi(0)=0$,
\[
                g=x_\infty\mathbf1+(\chi-\delta_0)*f .
\]
Use the unnormalized discrete Fourier transform on $\mathbb F_q$
and set $\tau=\widehat\chi(1)$. At a nonzero frequency $j$ the
substitution $s=jx$ gives $\widehat\chi(j)=\chi(j)\tau$.
The number $\tau$ is purely imaginary since $\chi(-x)=-\chi(x)$.
It is nonzero by invertibility of the Fourier transform, since
$\widehat\chi(0)=0$ and $\chi$ is nonzero.

For $f\ne0$ the function $h=g+(1-\tau)f$ is nonzero, because $f,g$
are real. Its transform vanishes at the $(q-1)/2$ nonzero squares.
Tao's uncertainty principle on the cyclic group of prime order says
that the support sizes of any nonzero function and its Fourier
transform sum to at least $q+1$. Applying it to $h$ gives
\[
      |\operatorname{supp}f|+|\operatorname{supp}g|
        \ \ge\ |\operatorname{supp}h|\ \ge\ (q+1)/2 .
\]
[Tao, Theorem 1.1](https://arxiv.org/pdf/math/0308286#page=2)

If $c=\pm A^Te_k$ then $Ac=\pm ae_k$. Orient the corresponding
lower sign row so that its right part $z$ satisfies $Bz=-ae_k$,
and let $u$ be the $k$th retained row of $B$ as a column. The
vector $x=(u+z)/2$ has $d/2\ge2$ nonzero coordinates and hence
a nonzero finite part after any column permutation. At most $d+1$
finite output coordinates can survive, and at most $d$ if retained
row $k$ is infinity. The two inequalities on $d$ follow.

The same calculation tests an arbitrary prescribed column $c$. If
$h=Ac$, a sign corner requires
\[
               \|h\|_\infty\le 2\bigl(d+|\operatorname{supp}h|\bigr).
\]
Indeed choose $k$ with $|h_k|=\|h\|_\infty$, put
$\sigma=\operatorname{sgn}(h_k)$ and $x=(z+\sigma u)/2$, where
$Bz=-h$ and $u$ is retained row $k$ as a column. Then
$|\operatorname{supp}x|=(b-\|h\|_\infty)/2\ge d/2$ and
$Bx=(\sigma b e_k-h)/2$ is supported on
$\operatorname{supp}h$. The finite output therefore has support size
at most $d+|\operatorname{supp}h|$. Applying the same uncertainty
inequality proves the claim. [Exact finite checks](../tests/test_local_join_criterion.py)
