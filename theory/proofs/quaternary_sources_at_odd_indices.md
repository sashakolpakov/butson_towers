# Quaternary sources for real Hadamard matrices of order \(4m\), with \(m\) odd

Write \(\mu_k\) for the complex \(k\)-th roots of unity and
\(\mathrm{BH}(r,k)\) for the \(r\times r\) matrices over \(\mu_k\)
with \(AA^*=rI\). At an odd index \(m>1\), every construction of a
real Hadamard matrix of order \(4m\) by complete entrywise Butson
morphisms from a smaller matrix of order greater than one requires
a quaternary source of order exactly \(2m\). Conversely, each such
source gives the required real matrix.

The focus on odd \(m\) retains the full asymptotic problem. If
\(H(4u)\) exists for every odd \(u\ge u_0\), write an arbitrary
admissible order as \(2^j4u\) with \(u\) odd. For \(u\ge u_0\)
double \(j\) times. Each of the finitely many smaller odd parts
already has a Hadamard matrix at some dyadic exponent by the
[odd-part theorem](friable_packet_orders.md#exact-orders-for-every-odd-part), so
each leaves only finitely many missing orders. Thus eventual
existence at odd indices is equivalent to eventual existence at
all multiples of four.

## Complete entrywise morphisms

Fix the input alphabet \(\mu_k\), the output alphabet \(\mu_t\), and
a block size \(d\). A complete morphism is one function \(f\) from
\(\mu_k\) to \(d\times d\) blocks over \(\mu_t\) such that, for
*every* \(r\) and *every* \(A\in\mathrm{BH}(r,k)\), replacing each
entry \(a\) by \(f(a)\) gives a member of \(\mathrm{BH}(dr,t)\).
The same function must work in every position and at every source order.
This quantifier is essential in the structure theorem of Egan and
Ó Catháin. [Definition 1.1 and Theorem 2.2](https://arxiv.org/html/2610.28394v1#S2.Thmtheorem2.2)

**Theorem.** Suppose \(m>1\) is odd. A finite chain of these complete
morphisms, with matching alphabets at successive steps, produces a
real Hadamard matrix of order \(4m\) from some \(A\in\mathrm{BH}(r,k)\),
\(1<r<4m\), if and only if \(\mathrm{BH}(2m,4)\) is nonempty. In every
such chain \(r=2m\), \(k=4\), and the product of the block sizes is two.

**Proof.** Given complete morphisms \(f,g\) of block sizes \(d,e\),
form \(h(z)\) by applying \(g\) entrywise to \(f(z)\). Replacing
entries of any \(A\) by \(h(z)\) reproduces \((A^f)^g\) when we
index the coordinates by the source position and the two block
positions in that order. This is a complete morphism with block
size \(de\). Induction gives a single complete morphism with block
size \(D=4m/r>1\).

For a complete morphism to a real alphabet, Egan and Ó Catháin show
that \(k\) is a power of two and that \(Z=f(1)\) is a real Hadamard
matrix of order \(D\), where \(f\) now denotes the composite. The
alphabet of order one has no orthogonal rows of length \(r>1\), so
write \(k=2^a\), \(a\ge1\). The inner product of two distinct source
rows is a vanishing sum of \(r\) powers of \(\zeta_k\).
Reducing \(\mathbb Z[\zeta_k]\) modulo \(1-\zeta_k\) sends every
summand to \(1\) in \(\mathbb F_2\), since \(\Phi_{2^a}(1)=2\).
Thus \(r\) is even. [Theorem 2.2 and Corollary 2.7](https://arxiv.org/html/2610.28394v1#S2.SS2)

Now \(Dr=4m\), so \(4\nmid D\). A real Hadamard order greater
than two is divisible by four. Indeed, normalize its first row to
ones and place the positive entries of its second row in the first
half. Orthogonality with those rows forces the third row to have
the same number of positive and negative entries in each half.
Hence \(D=2\) and \(r=2m\).

By the same structure theorem, \(f(\zeta_k^j)=U^j Z\), with \(U\)
unitary and \(\Phi_k(U)=0\). The identity
\(U=f(\zeta_k)Z^{\mathsf T}/2\) makes \(U\) a rational \(2\times2\)
matrix. Its characteristic polynomial contains the irreducible factor
\(\Phi_k\), so \(\varphi(k)\le2\). Among powers of two this leaves
\(k=2,4\). The former would give a real Hadamard matrix of order
\(2m>2\) with \(4\nmid 2m\). Hence \(k=4\). The construction below
proves the converse. \(\square\)

## Cohn's doubling map and its inverse

Let \(R(a+ib)=\left(\begin{smallmatrix}a&-b\\ b&a\end{smallmatrix}\right)\)
and \(J=R(i)\). For \(A\in\mathrm{BH}(r,4)\), replace each \(z\)
by \(R((1+i)z)\). The real and imaginary parts of \((1+i)z\) are
signs. Block multiplication respects \(R\), and transposition
corresponds to complex conjugation. The real Gram is therefore the
block image of \(2AA^*=2rI\). This is Cohn's doubling, in paired
coordinates. It also describes the composite in the theorem up to
equivalence. Indeed, \(U\) is a real orthogonal \(2\times2\) matrix
with \(U^2=-I\), hence \(U=\pm J\). Using \(-J\) conjugates the
source entries. The columns of any \(Z\in\mathrm{BH}(2,2)\) are
the columns of \(R(1+i)\) up to signs and permutation, which give
one common change of column coordinates in each block column.
[Cohn, Theorem 1](https://doi.org/10.2307/2314122) ·
[Jedwab and Pender, §2](https://www.sfu.ca/~jed/Papers/Jedwab%20Pender.%20Quaternary%20Legendre.%202025.pdf#page=3)

There is an exact test for when a given real Hadamard matrix \(H\)
of order \(2r\) is equivalent, under independent signed permutations
of its rows and columns, to such a doubling. It is necessary and
sufficient that there be signed permutation matrices \(P,Q\) of
order \(2r\) satisfying
\[
P^2=Q^2=-I,\qquad PH=HQ.
\]
For a doubled matrix take \(P=Q=I_r\otimes J\). Independent
changes of signed coordinates conjugate these two operators
independently. Conversely, \(P^2=-I\) pairs the coordinate axes,
and on each pair the signed basis \((e,Pe)\) gives the matrix
\(J\). Do this on the row side for \(P\) and on the column side
for \(Q\). Every \(2\times2\) block of the transformed \(H\) then
commutes with \(J\) and has the form \(R(a+ib)\) with \(a,b=\pm1\).
Write \(a+ib=(1+i)z\) in each block. The resulting \(z\)'s lie
in \(\mu_4\), and the real Gram \(2rI\) implies \(AA^*=rI\)
for their matrix \(A\), by injectivity of \(R\). Finding these
symmetries on a given matrix is part of the inverse problem studied
by Östergård and Paavola. [Mappings of Butson-type Hadamard matrices, §4](https://doi.org/10.1016/j.disc.2018.05.012)

## Orthogonal source rows at every prescribed odd index

**Theorem.** For every sufficiently large odd \(m\), put \(N=2m\).
There is a matrix of \(a\) mutually orthogonal quaternary rows of
length \(N\), where
\[
             m-O(m^{21/40})\le a<m .
\]
Each row has exactly one imaginary entry, and these entries are in
different columns. Cohn's map gives \(2a\) mutually orthogonal sign
rows of length \(4m\). The quaternary coordinates retain the pairing
required by the doubling construction.

Take the power of two \(Q\ge8\) from the
[uniform dyadic order theorem](friable_packet_orders.md#exact-orders-for-every-odd-part),
large enough that every multiple of \(Q\) through \(2N\) is a real
Hadamard order. Here \(Q=(\log N)^{o(1)}\). Choose a prime \(p\)
just below \(N/2-1\) in the class \(N-1\bmod Q\), within
\(O(N^{21/40})\) of \(N/2\). The progression estimate in the
[proof of the two-order split](partial_row_join.md) applies verbatim:
it needs the residue to be odd. In the present application the residue
is \(1\bmod4\). Thus Paley gives a real symmetric conference matrix
\(C\) of order \(a=p+1\), with zero diagonal, signs elsewhere and
\(C^2=(a-1)I\). The other width \(b=N-a>a\) is divisible by \(Q\).
Let \(B\) consist of any \(a\) rows of a real Hadamard matrix of
order \(b\). The required frame is
\[
              P=[\,C+iI_a\mid B\,],\qquad PP^*=aI_a+bI_a=NI_a .
\]
This uses a prime near the *half-width* of the prescribed source.
The final number of columns is exactly \(2m\), for every allowed input.
[Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8) ·
[Paley conference construction](https://doi.org/10.1007/s10623-021-00858-8)

## A quaternary prefix with separated imaginary supports

For two quaternary rows \(u,v\), let \(d(u,v)\) count the imaginary
entries of their coordinatewise ratio \(u\bar v\). It is the Hamming
distance between the two sets of imaginary positions.

**Theorem.** Fix \(L>0\). For every sufficiently large odd \(m\),
at the prescribed width \(N=2m\) there are
\[
        a=N/2-O_L(N^{21/40}),\qquad a<N/2,
\]
mutually orthogonal quaternary rows such that every distinct pair satisfies
\[
        d(u,v)=N/4+O_L\bigl(N/(\log N)^L\bigr).
\]
The rows can be chosen so that their dephased imaginary supports extend
to a full admissible support, with all the sign-balance parities satisfied.
The minimum number of imaginary entries in the prefix, over all row and
column permutations and multiplication of rows and columns by fourth
roots of unity, is \((1/4+o(1))aN\). Exact sign completion still requires
the integer balance equations on a completed support.
[Support extension and the integer sign test](quaternary_sign_lifts.md)

**Choosing the widths.** Take \(q\) to be the least power of two at
least \((\log N)^{L+1}\), and put \(t=q^2\). Choose \(Q\ge8\), a
power of two with \(Q=(\log N)^{o(1)}\), such that every positive
multiple of \(Q\) through \(2N\) is a real Hadamard order.
There is a prime \(p<N/2-1\) within \(O(N^{21/40})\) of \(N/2\)
in the class \(N-1\bmod tQ\). Indeed, in the prime-in-progression
estimate used above, take \(x=3N/4\), \(z=x^{21/40}\) and use the
interval \((N/2-2z-2,N/2-z-2]\). The modulus \(tQ\) is a power of
two of size \((\log N)^{2L+2+o(1)}\) and the class is odd. Theorem
2.3 of Alweiss and Luo permits moduli through \(x^\eta\) for some
\(\eta>0\) at this length. In that theorem take the error
\(O_L(z/(\log x)^B)\) with \(B>2L+4\), so the main lower bound
\(\gg z/(\varphi(tQ)\log x)\) dominates.
[Uniform dyadic bound](friable_packet_orders.md#exact-orders-for-every-odd-part)
· [Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8)

Set \(a=p+1\), \(b=N-a\), and \(h=b/t\). As \(p\equiv1\bmod4\),
there is a real symmetric conference matrix \(C\) of order \(a\).
Since \(h\) is a positive multiple of \(Q\), there is a real Hadamard
matrix \(H\) of order \(h\). Also \(b>a\).

**The quaternary panel.** On \(V=\mathbb F_q^2\) let \(\operatorname{Tr}\)
be the field trace from \(\mathbb F_q\) to \(\mathbb F_2\). Choose
\(\gamma\in\mathbb F_q\setminus\{0,1\}\) and define
\[
  R(x,y)=\operatorname{Tr}(xy),\qquad Q_0(x,y)=\operatorname{Tr}(\gamma xy),
  \qquad f=(-1)^R i^{Q_0}.
\]
Every Walsh coefficient of \(f\) has absolute value \(q\). Indeed,
at a character \((-1)^{\operatorname{Tr}(\alpha x+\beta y)}\), summing
first over \(y\) gives a coefficient \(\pm q\) for
\((-1)^{\operatorname{Tr}(cxy)}\) when \(c\ne0\). Apply this with
\(c=1,1+\gamma\) and use
\[
            f=\tfrac{1+i}{2}(-1)^R+\tfrac{1-i}{2}(-1)^{R+Q_0}.
\]
The two coefficients in this linear combination are perpendicular in
the complex plane. Thus the squared Walsh magnitudes are constantly
\(q^2=t\). Their inverse Fourier transform gives zero autocorrelation
at every nonzero shift. Consequently \(K_{\lambda j}=f(j+\lambda)\),
for \(\lambda,j\in V\), gives \(KK^*=tI\). This is the four-phase
generalized bent-function criterion in even binary dimension.
[Tokareva, Shaporenko and Solé, Theorem 1](https://www.mathnet.ru/links/05e5eca8d3db1e74d6ab74bd05cf639b/semr1381.pdf#page=4)

Put \(D=\lceil\log_q h\rceil\). Choose \(h\) distinct polynomials
\(P_r\in\mathbb F_q[X]\) of degree at most \(D\) and with zero
constant coefficient, one per row of \(H\). There are \(q^D\) choices
and \(D<q\) for large \(N\). Define \(v_r(x,y)=\operatorname{Tr}(yP_r(x))\).
For \(r\ne r'\), the Hamming weight of \(v_r+v_{r'}\) after addition
of any affine binary form on \(V\) differs from \(t/2\) by at most
\(qD/2\). To see this, write the form as
\(\operatorname{Tr}(\alpha x+\beta y)+c\). In the corresponding sign
sum, the sum over \(y\) vanishes unless
\(P_r(x)+P_{r'}(x)+\beta=0\). This nonconstant polynomial has at most
\(D\) roots, each contributing at most \(q\) in absolute value.

Now form the order-\(b\) matrix
\[
     B_{(r,\lambda),(j,u)}=K_{\lambda j}\,i^{v_r(j)} H_{ru},
     \qquad \lambda,j\in V,\quad 1\le r,u\le h.
\]
Rows with distinct \(r\) are perpendicular after summing over \(u\)
for each \(j\). Rows with the same \(r\) and distinct \(\lambda\) are
perpendicular by the translate identity for \(K\). Every row has
squared norm \(b\). For a row pair its differing support bits are
given, at each of the \(h\) coordinates above \(j\), by
\[
  v_r(j)+v_{r'}(j)+Q_0(j+\lambda)+Q_0(j+\lambda').
\]
The last two terms give an affine binary form. When
\(\lambda\ne\lambda'\) its linear part is nonzero by nondegeneracy
of the trace pairing and \(\gamma\ne0\). Hence for \(r=r'\) the
differing positions number exactly \(b/2\). For \(r\ne r'\) their
number differs from \(b/2\) by at most \(bD/(2q)\).

Join \(C+iI_a\) to any \(a\) distinct rows of \(B\). Its row Gram
is \(NI_a\), and each pair gains exactly two differing positions in
the conference panel. Since \(b=N/2+O(N^{21/40})\) and
\(D/q=O_L((\log N)^{-L})\), this proves the pair estimate.

**Choice of rows and phases.** To ensure support extension as well,
compare two choices of \(a\) rows of \(B\) differing by one row.
Their total imaginary masks (sums modulo two) differ by the relative
mask of those two rows. This mask is nonconstant by the tail estimate,
so at least one choice has a nonconstant total mask. Upon dephasing
the joined rows, column phases preserve their total mask because
\(a\) is even. Row phases at most complement it. After deleting the
now zero first row and first column, the sum of the \(a-1\) nonfirst
supports is nonzero. As \(a-1\) is odd, this proves independence and
hence the claimed support and parity extensions.
[Support-extension criterion](quaternary_sign_lifts.md#extending-the-imaginary-supports)

The pair distance also explains why one cannot turn two of the joined
rows into rows with a single imaginary entry in the same phase choice.
Column phases cancel in the ratio and row phases can only interchange
\(d\) and \(N-d\). Both numbers exceed two for large \(N\).
To count the imaginary entries in the whole prefix, write \(M\) for
the \(a\)-by-\(b\) sign matrix whose negative entries mark the
imaginary tail positions. Its row Gram has diagonal \(b\) and
off-diagonal entries of magnitude at most \(bD/q\). Under any row
and column phases the tail's sign sum becomes \(s^{\mathsf T}Mz\)
for sign vectors \(s,z\). By Cauchy–Schwarz its magnitude is at most
\[
       \sqrt b\,\sqrt{s^{\mathsf T}MM^{\mathsf T}s}
                 \le ab\sqrt{1/a+D/q}=o(ab).
\]
Thus the tail contains \(ab/2+o(ab)\) imaginary entries under every
choice of phases. Permuting coordinates preserves the count. The
displayed construction has only \(a\) imaginary entries in the head,
so the minimum over all choices is \(ab/2+o(ab)=(1/4+o(1))aN\).

One may also obtain a power saving in both estimates. For any fixed
\(0<\epsilon<13/90\), choose \(q\) as the least power of two above
\(N^{13/90}\) and use a prime interval of length
\(Y=N^{77/90+\epsilon}\) immediately below \(N/2-1\). The modulus
\(tQ\) is a power of two of size \(N^{13/45+o(1)}\), and
\(Y/\varphi(tQ)\ge N^{17/30+\epsilon/2}\) for large \(N\).
Corollary 1.5 of Chen, Gupta and Li gives von Mangoldt weight
asymptotic to \(Y/\varphi(tQ)\) in the required reduced class.
Prime powers of exponent greater than one contribute at most
\(O(\sqrt N\log^2 N)\) even before the class restriction. This
provides a prime with \(a<N/2\) (the endpoint can be decreased by
one). Now \(D=O(1)\). The same construction gives
\[
       a=N/2-O_\epsilon(N^{77/90+\epsilon}),\qquad
       d(u,v)=N/4+O_\epsilon(N^{77/90+\epsilon})
\]
at every sufficiently large prescribed odd index, simultaneously for
all distinct rows, with the same choice ensuring support extension.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

For a finite arithmetic check, take \(q=h=4\), \(P_r(X)=rX\),
\(\gamma\) the class of \(X\) in \(\mathbb F_2[X]/(X^2+X+1)\), and
\(H\) the Walsh matrix of order four. Among the 2,016 pairs of rows
of \(B\), the counts of relative imaginary entries were 24, 32 and 40
with multiplicities 816, 480 and 720. All pairs had zero Hermitian
product. Adjoining the Paley panel with \(p=41\) to the first 42 rows
in lexicographic field order \(0,1,\gamma,1+\gamma\) gave a
\(42\)-by-\(106\) prefix with a nonconstant total support mask.

### Testing a prescribed third panel

For the quaternary panel just constructed, let \(B\) now denote the
\(a\)-by-\(b\) submatrix used in the prefix, and \(A=C+iI_a\).
One exact test fixes the lower-left panel to \(-B^*\). Set
\[
   M=\begin{pmatrix} A&B\\-B^*&D\end{pmatrix},\qquad
   D_0=B^*A^*B/b,\qquad P=I_b-B^*B/b,\qquad d=b-a.
\]
If \(M\) is a quaternary Hadamard matrix, the cross equations give
\(DB^*=B^*A^*\) and \(BD=A^*B\). Consequently \(R=D-D_0=PRP\).
The lower row Gram gives \(RR^*=NP\): the mixed products with
\(D_0\) vanish, and \(D_0D_0^*=(a/b)B^*B\). Since \(P\) is an
orthogonal projection with diagonal \(d/b\), Cauchy–Schwarz gives
\[
       |R_{ij}|\le \|Pe_i\|\,\|R\|_{\rm op}\,\|Pe_j\|
                     \le \sqrt N\,d/b .
\]
If the right-hand side is less than \(1/\sqrt2\), at most one fourth
root lies within that distance of each entry of \(D_0\). Take its
nearest fourth root at each position and check the full Gram matrix.
A tie or failed Gram test excludes every completion with these
three panels fixed. Conversely a successful test gives \(M\)
and hence a real Hadamard matrix of order \(2N\). The entries of
\(D_0\) are Gaussian rationals, so all comparisons can be made exactly.

For each fixed \(L\) the narrow split needed for this test is
available for almost every \(N\). On a dyadic interval \([X,2X]\)
choose the same \(q\) and \(Q\) throughout, using the upper endpoint
in their size bounds. In the short-progression argument
for [the two-order split](partial_row_join.md), use the modulus \(tQ\)
above and interval length \(X^{1/15+\epsilon}\), where
\(0<\epsilon<1/2-1/15\). The modulus is polylogarithmic, and the
arbitrarily large log saving in the exception count absorbs \(tQ\).
The starting points for \(N\equiv2\bmod4\) are distinct. Then
\(d=o(\sqrt N)\), and the construction has the same pair separation.
This proves uniqueness and gives a decision method for the chosen
three panels; it gives no lower bound on how often the test succeeds.
[Koukoulopoulos, Theorem 1.3](https://arxiv.org/pdf/1405.6592#page=3)

## The original single-pivot frame

Return to the prefix \([C+iI_a\mid B]\) in which \(B\) consists of
rows of a **real** Hadamard matrix. Its real tail is used throughout
the completion calculation below.

### What completing these rows requires

In any further orthogonal quaternary row, the first \(a\) entries
are either all real or all imaginary. To see this, normalize the
first row and a column of the real panel to ones by row and column
phases. The real panel column requires only sign changes on the
existing rows. The imaginary support of old row \(j>1\) becomes
\(e_1+e_j\) in the first panel. For any two nonfirst normalized
rows \(u,v\) of a quaternary frame, the binary inner product of
their imaginary supports is one: reduce
\((u-\mathbf1)(v-\mathbf1)^*/2=N/2\) modulo the Gaussian prime
\(1+i\), after dividing each row difference by \(1+i\).
Consequently the new normalized row has opposite support bits at
columns 1 and \(j\), for every \(j>1\). Undoing the column phases
flips just the first support bit. A row phase can now make the whole
first panel real.

It follows that any completion, with one phase choice for each added
row, has the form
\[
 U=\begin{pmatrix} C+iI_a & B\\ E&F+iG\end{pmatrix}.
\]
Here \(E\) consists of signs. The real ternary matrices \(F,G\)
have disjoint supports covering their \(b\)-by-\(b\) square. In
particular, any completion solves
\[
 E^{\mathsf T}E=bI_a,\quad
 FB^{\mathsf T}=-EC,\quad GB^{\mathsf T}=E,\quad
 E^{\mathsf T}F=-CB,\quad E^{\mathsf T}G=B .
\]
These follow from the first block columns or rows of the two Gram
identities. Conversely it suffices to impose the two equations
involving \(FB^{\mathsf T},GB^{\mathsf T}\) and
\[
 EE^{\mathsf T}+FF^{\mathsf T}+GG^{\mathsf T}=NI_b,\qquad
 GF^{\mathsf T}=FG^{\mathsf T}.
\]
They give every remaining block of \(UU^*=NI_N\). These equations
allow arbitrary signs and both imaginary phases everywhere in the
lower-right square. The simple choice \(G=I_b\) would leave a
single imaginary entry per line. That would require a symmetric
conference matrix of order \(N\), which in turn requires \(N-1\)
to be a sum of two squares.
[Imaginary support and the conference obstruction](imaginary_entries_in_quaternary_sources.md)

The gap in constructing a square is the passage from \(a\) rows to
\(N-3\) rows. At \(N-3\) the existing
[quaternary completion theorem](quaternary_prefix_completion.md)
supplies the last three. For the original frame the normalized
support rows \(e_1+e_j\) are linearly independent. This lets us
complete its binary imaginary support and impose all the row-pair
sign parities. The remaining equations require exact integer
balance. [Support and sign parametrization](quaternary_sign_lifts.md)

### An exact test with the two real panels fixed

Put \(d=b-a\). Fix \(B\) as above and any sign matrix \(E\) with
\(E^{\mathsf T}E=bI_a\). Such an \(E\) is available, for instance
\(B^{\mathsf T}\), though a successful completion could require a
different choice. To determine the remaining \(b\)-by-\(b\) block
\(D=F+iG\), it suffices to try at most \(4^{d^2}\) assignments of
fourth roots of unity. All other entries are determined by linear
equations over the Gaussian rationals.

Indeed the cross equations are
\[
 DB^{\mathsf T}=-E(C-iI),\qquad E^{\mathsf T}D=-(C-iI)B .
\]
They have the common particular solution \(D_0=-E(C-iI)B/b\).
Choose rational \(b\)-by-\(d\) basis matrices \(K_E,K_B\) for
\(\ker E^{\mathsf T}\) and \(\ker B\). Every solution has the
unique form \(D=D_0+K_E ZK_B^{\mathsf T}\), with \(Z\) a complex
\(d\)-by-\(d\) matrix: the columns of the difference lie in the
first kernel and its rows lie in the second. Choose \(d\) row
indices \(I\) of \(K_E\) and \(d\) row indices \(J\) of \(K_B\)
giving invertible minors. Reading the entries \(D_{I,J}\) now
determines \(Z\) by two rational inverses. For each assignment on
that square, test the reconstructed entries for membership in
\(\mu_4\) and test \(DD^*=NI_b-EE^{\mathsf T}\). These tests are
necessary and sufficient, and all arithmetic is exact.

Here \(d=O(N^{21/40})\) at every prescribed width, so the exponent
in this enumeration is \(O(N^{21/20})\). For each fixed
\(\epsilon,A>0\), all but \(O_{\epsilon,A}(X/(\log X)^A)\) of the
widths \(N\equiv2\bmod4\) in \([X,2X]\) admit a split with
\(d^2=O_\epsilon(N^{2/15+\epsilon})\). To see this, use the
almost-everywhere progression estimate in the
[two-order split](partial_row_join.md) with half the desired error
in the exponent. The starting points \(N/2-2H-2\) are distinct
integers and the new residue \(N-1\bmod Q\) is still reduced.
These bounds count choices for each *fixed* \(E\).
They neither supply that panel nor guarantee that any assignment
survives the full Gram test.
[Koukoulopoulos, Theorem 1.3](https://arxiv.org/pdf/1405.6592#page=3)

## When the two panel sizes are too close

**Theorem.** Suppose \(d=b-a<a/\sqrt N\). If the prescribed rows
\([C+iI_a\mid B]\) have a full quaternary completion, then a symmetric
real conference matrix of order \(N\) exists. This holds for every
choice of the real panel in a completion. In particular, for a set
of relative density one among odd \(m\), no split at \(N=2m\) in
this range can give a quaternary completion of these rows.

Write \(g\) for one row of \(G=\operatorname{Im}D\) and \(k\) for
its number of nonzero entries. The vector \(Bg^{\mathsf T}\) is a
sign vector by the cross equation. The columns of \(B\) have length
squared \(a\) and pairwise inner products of absolute value at most
\(d\): the \(d\) discarded rows of the parent Hadamard matrix
cancel the inner products of the retained rows. Thus
\[
          a=\|Bg^{\mathsf T}\|^2\ge ak-dk(k-1).
\]
Consequently \(k=1\) or \(k\ge a/d\). This bound uses only the
orthogonality of a candidate row to the given rows once its head
has been made real. A single additional row with several imaginary
entries already needs at least \(a/d\) of them.

A full completion gives an upper bound as well. Set
\(P_E=I_b-EE^{\mathsf T}/b\), \(P_B=I_b-B^{\mathsf T}B/b\), and let
\(R=D-D_0\) with \(D_0\) as above. These are real orthogonal
projections and \(R=P_E D P_B\). The row spaces of \(D_0\) and \(R\)
are orthogonal, since \(D_0 P_B=0\) and \(R=RP_B\). Using
\(DD^*=NI_b-EE^{\mathsf T}\) and
\(D_0D_0^*=(a/b)EE^{\mathsf T}\) gives \(RR^*=NP_E\).
Every diagonal entry of \(P_E\) is \(d/b\). The imaginary parts
of a row of \(D_0\) and the corresponding row of \(R\) are
orthogonal over the reals because \(P_B\) is real.
The first of these rows is a row of \(EB/b\) and has squared norm
\(a/b\). The second has squared norm at most \(Nd/b\). Hence
\[
                     k\le (a+Nd)/b .
\]
If \(k>1\), the bounds imply \(ab\le ad+Nd^2\), or
\(a^2\le Nd^2\). Under the stated strict inequality all rows of
\(G\) therefore have exactly one nonzero. The identity
\(E^{\mathsf T}G=B\) ensures that every column has one too. All
imaginary entries of the rephased full matrix now form a signed
permutation. Moving its pivots to the diagonal and making them
\(+i\) produces the form \(C'+iI_N\), whose Gram identity says
that \(C'\) is a symmetric conference matrix. Its necessary
sum-of-two-squares condition for \(N-1\) holds on a density-zero
set of these widths. [Conference obstruction and density proof](imaginary_entries_in_quaternary_sources.md)

The scale of the obstruction matters when choosing a prime.
For every sufficiently large prescribed \(N\), the prime minorant
above can place \(p\) in an interval of length comparable to
\(N^{21/40}\) at that same distance below \(N/2\), so that
\(d\asymp N^{21/40}\). This exceeds \(a/\sqrt N\).
For almost every width we have finer control: given any fixed
\(\lambda>1/2\), we may arrange \(d=\lambda\sqrt N+o(\sqrt N)\).
Indeed on \([X,2X]\) take \(h=\lceil X^{1/15+\epsilon}\rceil\)
with \(0<\epsilon<1/2-1/15\) and start the progression interval
at \(\lfloor N/2-\lambda\sqrt N/2-h-2\rfloor\). These starting
integers are distinct as \(N\) advances by four, and the
Koukoulopoulos estimate above bounds the exceptions in exactly
the same way. A prime in that interval gives
\(d=\lambda\sqrt N+O(h+1)\). Here the fixed-panel enumeration
has \(O(N)\) free fourth-root entries, and a row with more than
one imaginary entry requires \(\gg_\lambda\sqrt N\) of them.
Whether any of these wider splits completes at a prescribed
general index is open.

## A choice of panels with many imaginary entries at every odd index

There is also a way to satisfy both cross equations for the imaginary
part at every sufficiently large prescribed \(N=2m\). It gives an
explicit lower-left sign panel and roughly \(N^{1/5}\) imaginary
entries in each new row. With these choices the remaining problem is
to find a real matrix on a specified support.

Take \(t\) to be the greatest power of two at most \(N^{1/5}\), and
use the same dyadic grid modulus \(Q\). Choose a prime
\[
       N/2-2N/t <p\le N/2-N/t,\qquad p\equiv N-1\pmod{tQ}.
\]
This works for every sufficiently large \(N\). The modulus is a
power of two and the class is reduced. The interval length divided
by \(\varphi(tQ)\) is \(\gg N^{3/5}/Q\), which exceeds
\(N^{17/30+\epsilon}\) for some fixed \(\epsilon>0\).
Chen, Gupta and Li give the prime-power asymptotic in this range;
all higher prime powers together have weight \(O(\sqrt N\log^2 N)\).
[Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

Set \(a=p+1\), \(b=N-a\), \(h=b/t\). Then
\(a=N/2-O(N^{4/5})\), \(h\) is a multiple of \(Q\),
and \(b-a\ge h\). Use \(H(h)\otimes H(t)\), with \(H(t)\) the Walsh
matrix, as the donor of order \(b\). There are \(b-h\) rows in
which the Walsh row is nonconstant. Choose any \(a\) of them for
\(B\), and take \(C\) as in the prescribed-width construction.
Each row of \(B\) sums to zero on each block of \(t\) coordinates.

Let \(W=I_h\otimes (J_t/t)\) be orthogonal projection onto the
vectors constant on each of those blocks. Set
\[
 E=-B^{\mathsf T},\qquad G=tW-I_b,\qquad P=B^{\mathsf T}B/b,
 \qquad Z=I_b-P-W .
\]
Here \(BW=0\), so \(P,W,Z\) are orthogonal projections with
mutually perpendicular ranges. The integer matrix \(G\) has
exactly \(t-1\) ones per row, in the other columns of the same
block, and zeros elsewhere. It satisfies
\(GB^{\mathsf T}=E\) and \(E^{\mathsf T}G=B\).

It suffices to find a real symmetric \(F\) that commutes with \(W\)
and satisfies
\[
 FB^{\mathsf T}=B^{\mathsf T}C,\qquad
 F^2=NI_b-B^{\mathsf T}B-G^2 .
\]
The entries of \(F\) must be zero where \(G=1\) and signs in
every other position. Direct multiplication of the two block rows
then gives \(UU^*=NI_N\). These conditions are also necessary
within the stated symmetric choice of \(F\).

The algebraic equations themselves have an explicit real solution,
\[
 F_0=\frac{B^{\mathsf T}CB}{b}
           +\sqrt{N-(t-1)^2}\,W+\sqrt{N-1}\,Z .
\]
Indeed its three summands act on perpendicular spaces, its first
summand squares to \((a-1)P\), and \(G\) acts by \(t-1\) on
\(\operatorname{im} W\) and by \(-1\) on the other two spaces.
On \(\operatorname{im}W\) and \(\operatorname{im}Z\) one may
replace each positive square root by that scalar times any
symmetric orthogonal operator on the corresponding space. This
describes all symmetric solutions of the displayed equations:
the action on \(\operatorname{im}P\) is fixed by the first
equation, and symmetry and commutation preserve the other two spaces.

The remaining requirement is simultaneous entrywise flatness.
Choosing \(F_0\) gives exact orthogonality but gives real entries
without the required alphabet. One can instead put \(I_t\) on
each diagonal block of \(F\) and all ones on its off-diagonal
blocks. This gives the required entry alphabet, makes \(FG\)
symmetric and keeps every imaginary part of the full row Gram
zero. Its real Gram still needs to be solved. Neither choice
provides a full quaternary Hadamard matrix at the prescribed width.

### Which orders survive the regular imaginary pattern?

Keep \(E=-B^{\mathsf T}\) and \(G=tW-I_b\) as above. There exists a
rational \(b\)-by-\(b\) matrix \(F\) for which \(UU^*=NI_N\) **if and
only if \(N-1\) is a sum of two integer squares**. This criterion
allows arbitrary rational entries in \(F\). An exact quaternary matrix
would also require a sign in every position where \(G=0\) and a zero
in every position where \(G=1\).

To prove necessity, start with any rational \(F\). Since \(U\) is square,
the two Gram identities give
\[
 FB^{\mathsf T}=F^{\mathsf T}B^{\mathsf T}=B^{\mathsf T}C,\qquad
 FF^{\mathsf T}=F^{\mathsf T}F=K,\qquad
 K=NI_b-B^{\mathsf T}B-G^2.
\]
Thus \(F\) and \(F^{\mathsf T}\) preserve \(\operatorname{im}P\), and
\(F\) commutes with \(K\). On \((\operatorname{im}P)^\perp\), \(K\) acts by
\(N-(t-1)^2\) on \(\operatorname{im}W\) and by \(N-1\) on
\(\operatorname{im}Z\). These are distinct for \(t>2\), so \(F\)
preserves the two spaces separately. Symmetry follows because
\(GF^{\mathsf T}=FG\) on the lower block, and \(G\) acts by a
nonzero scalar on each space. On \(\operatorname{im}P\) symmetry
already follows from the first identity.

The unused donor rows with nonconstant Walsh factor form a rational
orthogonal basis of \(\operatorname{im}Z\), each of squared norm \(b\).
Their number is \(z=b-a-h\equiv2\pmod4\), since \(4\mid h,b\) and
\(a\equiv2\pmod4\). In this basis the restriction \(D\) of \(F\)
satisfies \(DD^{\mathsf T}=(N-1)I_z\). This makes the rational
quadratic forms \(I_z\) and \((N-1)I_z\) isometric. Write \(z=4v+2\).
A four-square representation of \(N-1\), by quaternion multiplication,
already gives an isometry between \(I_{4v}\) and \((N-1)I_{4v}\).
Witt cancellation leaves \(I_2\) isometric to \((N-1)I_2\). Thus
\(N-1\) is a sum of two rational squares, and the two-square theorem
makes it a sum of two integer squares.
[The same quadratic-form argument for weighing matrices](https://www.maths.tcd.ie/EMIS/journals/EJC/Volume_11/PDF/v11i1n1.pdf#page=2)

Conversely, if \(N-1=x^2+y^2\), take copies of
\(\begin{pmatrix}x&y\\y&-x\end{pmatrix}\) on the unused donor rows.
On \(\operatorname{im}W\) use the \(h\) block indicators as a basis.
They are orthogonal of equal norm, and \(4\mid h\). The integer
\(k=N-(t-1)^2\) is positive and \(1\bmod4\), so the three-square
theorem gives \(k=u^2+v_1^2+v_2^2\). With
\(A=\begin{pmatrix}v_1&v_2\\-v_2&v_1\end{pmatrix}\), the symmetric
block \(\begin{pmatrix}uI_2&A\\A^{\mathsf T}&-uI_2\end{pmatrix}\)
squares to \(kI_4\). Use copies of this block on the indicators
and retain \(B^{\mathsf T}CB/b\) on \(\operatorname{im}P\). These three
rational operators together give a symmetric \(F\) satisfying both
Gram identities.

The regular imaginary pattern therefore excludes almost every odd
index \(m\). Indeed Landau's theorem bounds the number of indices
\(m\le X\) for which \(2m-1\) is a sum of two squares by
\(O(X/\sqrt{\log X})\). For a simple infinite exclusion,
\(m\equiv11,17\pmod{18}\) gives \(v_3(2m-1)=1\). At the surviving
orders the signs and zeros of \(F\) still have to be constructed.
The restriction comes from fixing \(E\) and \(G\) in this way.
[Landau's counting theorem](https://msp.org/ant/2023/17-3/ant-v17-n3-p06-s.pdf#page=1)

## Partial maps with bounded blocks

For a partial map, specify exactly what the output certifies. Start
with one \(A\in\mathrm{BH}(r,k)\) and let \(S\subseteq\mu_k\) be
the set of its entries. Suppose there is a single invertible frame
\(F\) and a representation \(\rho\) of the cyclic group generated by
\(S\) on \(d\) coordinates, faithful on the subgroup generated by all
ratios \(s/t\), \(s,t\in S\). Each block \(B(s)=\rho(s)F\) used in
the output must be a real Hadamard matrix of order \(d\), and their
assembled matrix must be a real Hadamard matrix of order \(dr\).
These assumptions describe the endpoint. They apply to a sequence
of partial maps only when its actual composite has this form.

**Proposition.** Fix \(D_0\ge2\). Outside a set of odd \(m\) of
natural density zero, every such construction with \(dr=4m\),
\(r>1\) and \(2\le d\le D_0\) requires a member of
\(\mathrm{BH}(2m,4)\).

**Proof.** Write \(\mu_h\) for the subgroup generated by the phase
ratios. Each \(\rho(s/t)=B(s)B(t)^{-1}\) is rational, so the image
of a generator of \(\mu_h\) is a rational \(d\times d\) matrix of
order \(h\). Its characteristic polynomial is a product of cyclotomic
polynomials. Each eigenvalue order \(e\) satisfies \(\varphi(e)\le d\),
and their least common multiple is \(h\). There are only finitely
many such \(e\) for \(d\le D_0\), hence only finitely many effective
alphabets \(h\). Dividing \(A\) by any one entry puts it in
\(\mathrm{BH}(r,h)\).

If \(r\) is even and \(m>1\) is odd, the real Hadamard block has
order \(d=2\) by the same divisibility argument as above. Products
\(B(s)B(t)^{\mathsf T}/2\) are signed permutation matrices, since the
rows of any two order-two Hadamard matrices agree up to signs and
permutation. A \(2\times2\) signed permutation has order one, two
or four. Faithfulness gives \(h\in\{1,2,4\}\), and the source
order \(r=2m\) rules out \(1,2\).

Suppose instead that \(r\) is odd. For each fixed \(h\ge3\), put
\(\delta=\det A'\) for the rescaled \(A'\in\mathrm{BH}(r,h)\).
In \(\mathbb Z[\zeta_h]\) we have \(\delta\bar\delta=r^r\).
At any rational prime \(p\equiv-1\bmod h\), \(p\) is unramified
and the Frobenius automorphism \(\zeta_h\mapsto\zeta_h^p\) is
complex conjugation. It fixes each prime ideal above \(p\).
Taking the valuation at one of these ideals on both sides gives
\(2v_{\mathfrak p}(\delta)=r v_p(r)\). Hence \(v_p(r)\) is even
for every such \(p\). This is the determinant form of the classical
self-conjugate-prime obstruction. [Brock's Hermitian congruence theorem](https://doi.org/10.1016/0097-3165(88)90054-4)

For a finite set of those primes, the proportion of positive integers
avoiding \(v_p(r)=1\) for all of them tends, by the Chinese remainder
theorem, to \(\prod_p(1-(p-1)/p^2)\). The primes in the reduced
class \(-1\bmod h\) have divergent reciprocal sum, so this product
can be made arbitrarily small. Thus the possible odd \(r\) for
each \(h\) form a set of density zero. Alphabets of order at most
two give no such odd \(r>1\). For odd \(r\) we have \(4\mid d\)
and \(m=(d/4)r\). There are only finitely many dilations \(d/4\)
and finitely many \(h\), so their union still has density zero.
\(\square\)

The remaining existence question for complete morphisms is whether
\(\mathrm{BH}(2m,4)\) exists for every sufficiently large odd \(m\).
Turyn conjectured quaternary existence at every even order. General
real Hadamard constructions may use other designs, and a real
Hadamard matrix can be considered independently of the signed
symmetry in the inverse criterion.

## What happens when the real donor rows are chosen uniformly

In the original frame \([C+iI_a\mid B]\), the choice of the \(a\) donor
rows matters even if one wants to add just one row. At the guaranteed
split \(d=b-a=O(N^{21/40})\), a uniformly chosen subset of any fixed
real Hadamard donor of order \(b\) has probability at most
\(\exp(-\Omega(N^{17/40}))\) of admitting an extra row with more
than one imaginary entry after its head has been made real. The estimate
holds simultaneously for all heads and all assignments of the retained
rows to the rows of \(C\).

**A test for a given panel.** Let \(\mu\) be the largest absolute inner
product of two distinct columns of \(B\), without normalizing their
lengths. Let \(S\) be the greatest odd integer at most
\[
                    b-\frac{a(a-1)}b=\frac{a+Nd}b .
\]
After phasing the head real, write a proposed extra row as
\([e^{\mathsf T}\mid (x+iz)^{\mathsf T}]\), with \(e\) a sign
vector. If \(z\) has \(s\) nonzero entries, then \(\|x\|^2=b-s\).
The two cross equations give \(Bx=-Ce\) and \(Bz=e\). In particular
\(s\) is odd, since each coordinate of \(Bz\) is a sum of \(s\)
signs. The identities \(C^2=(a-1)I\) and \(BB^{\mathsf T}=bI\)
give \(a(a-1)=\|Bx\|^2\le b(b-s)\), hence \(s\le S\). On the other
hand,
\[
             a=\|Bz\|^2\ge as-\mu s(s-1).
\]
For \(s>1\) the latter inequality gives \(\mu s\ge a\). Thus
\(S<3\) or \(\mu S<a\) forces *every* extra row to have exactly
one imaginary entry. The head of such a row is a signed column
of \(B\). More precisely, any nonsingleton support must itself
contain two columns with absolute inner product at least \(a/s\);
this follows by applying the same inequality on its support.

If a full completion exists under this test, its \(b\) additional
rows have singleton imaginary supports. The identity
\(E^{\mathsf T}G=B\) for the completed blocks forces every one of
the \(b\) tail columns to receive a pivot. Including the \(a\)
native pivots gives a signed permutation of imaginary entries.
Moving them to the diagonal and making them \(+i\) yields
\(C'+iI_N\) with \(C'\) a real symmetric conference matrix. In
particular \(N-1\) must be a sum of two squares.
[Full completion equations](#what-completing-these-rows-requires) ·
[Conference obstruction](imaginary_entries_in_quaternary_sources.md)

**Random choice of the omitted rows.** Fix the whole donor matrix.
Write \(D\) for a uniformly random \(d\)-element set of omitted rows,
where \(d>0\). For two fixed columns \(j,k\), their retained inner
product is minus the sum on \(D\) of their entrywise product. The
whole product contains \(b/2\) signs of each kind. Hoeffding's
comparison with sampling with replacement therefore bounds the
exponential moment of that sum by \((\cosh t)^d\le\exp(dt^2/2)\).
Applying Markov's inequality to each sign of the sum with \(t=u/d\)
gives \(2\exp(-u^2/(2d))\) as a bound for absolute value at least
\(u>0\). [Hoeffding's sampling comparison, Theorem 4](https://doi.org/10.1080/01621459.1963.10500830)

A union bound over the \(\binom b2\) column pairs now gives
\[
  \Pr_D(\text{some extra row has }s>1)
  \ \le\ \Pr_D(\mu\ge a/S)
  \ \le\ \min\!\left(1,\ b(b-1)
           \exp\!\left[-\frac{a^2}{2dS^2}\right]\right).
\]
This probability is zero whenever \(S<3\). In a split with \(a\asymp b\)
we have \(S\le2d+1\). The bound tends to zero whenever
\(d=o((b^2/\log b)^{1/3})\). For \(d=O(N^{21/40})\) its exponent
\(a^2/(2dS^2)\) is \(\Omega(N^{17/40})\), which absorbs the
\(b(b-1)\) factor. For a relative-density-one set of odd \(m\),
\(N-1=2m-1\) fails the two-squares condition. At those widths the
same probability bound applies to *any full completion* of the
randomly chosen frame. It is uniform in the fixed square donor.
[Every-width split](#orthogonal-source-rows-at-every-prescribed-odd-index) ·
[Counting the two-square exceptions](imaginary_entries_in_quaternary_sources.md)

The earlier deterministic cutoff used \(\mu\le d\) and \(d<a/\sqrt N\);
it applies to every row subset in that range. The single-row norm
estimate above also gives this cutoff before any full completion is
assumed. Beyond it, two subsets of the same real donor can have
different outcomes in the coherence test. At \(a=242,\ b=256\), for
example, \(S=27\). One explicit omission of fourteen Walsh rows has
\(\mu=8\) and forces singleton supports. Omitting rows numbered 0
through 13 gives \(\mu=14\) and leaves the test inconclusive. The
certificate uses integer column products and reports a pair attaining
their maximum absolute value.
[Certificate](../code/quaternary_tail_candidates.py) ·
[Exact checks](../tests/test_quaternary_tail_candidates.py)

## Random relative signs at every prescribed width

Fix a real symmetric conference matrix \(C\) of order \(a\) and any
real sign matrix \(B\) with \(BB^{\mathsf T}=bI_a\). Multiply the
rows of \(B\) by independent uniform signs \(s_1,\ldots,s_a\), keeping
\(C\) fixed. Write \(S=\operatorname{diag}(s)\). For every fixed
\(\epsilon>0\), if \(a/b\ge\sqrt{2/\pi}+\epsilon\), the probability
that \([C+iI_a\mid SB]\) admits even one extra row with a singleton
imaginary support after its head is made real is at most
\(\exp(-c_\epsilon\sqrt b)\) for all sufficiently large \(b\).
The probability of a full completion with singleton supports has the
stronger bound \(\exp(-c'_\epsilon b)\). Both estimates are uniform
in the fixed panels.

In particular, at every sufficiently large \(N\equiv2\bmod4\), take
the split \(d=b-a=O(N^{21/40})\) above. Choose the retained subset
uniformly from a real Hadamard donor of order \(b\), assign its rows
to the native labels in any order before drawing the signs, and choose
the relative signs independently. Then
\[
   \Pr(\,[C+iI_a\mid SB]\text{ admits any further quaternary row}\,)
                 \le \exp(-\Omega(N^{17/40})).
\]
Indeed, a nonsingleton row requires a sufficiently correlated column
pair, whose probability has this bound by the preceding section. Row
signs preserve every column inner product. The singleton estimate
applies to each fixed subset and ordering, including at widths for
which \(N-1\) is a sum of two squares. This bounds the success of the
two random choices in this construction.

**A necessary inequality at the pivot.** Let \(v\) be column \(k\) of
\(B\), and suppose a new row has its only imaginary entry at tail
column \(k\). Orient it so that this entry is \(+i\). Its head is \(Sv\)
and its real tail \(x\), with \(x_k=0\), satisfies \(SBx=-CSv\).
Define
\[
          F=B^{\mathsf T}SCSB/b,\qquad R=\sqrt{a(a-1)}/b .
\]
Taking the inner product with \(CSv\) shows that
\(-x^{\mathsf T}F_{*k}=a(a-1)/b\). Hence an extra row at that
pivot requires \(b^{-1}\sum_j|F_{jk}|\ge R^2\).
In a full singleton completion every column is a pivot, so
\(b^{-2}\sum_{jk}|F_{jk}|\ge R^2\). Equivalently, after signing
and permuting the new rows, the real part of the completed matrix
is symmetric conference, with lower-right block \(D\). Its square
gives \(D(B^{\mathsf T}B/b)=-F\), whence
\(-\langle D,F\rangle_F=\|F\|_F^2=a(a-1)\).

For an exact test include the fact \(x_k=0\). Form
\(K=(SB)^{\mathsf T}C(SB)\) using the actual signed tail and discard
pivot \(k\) if \(\sum_{j\ne k}|K_{jk}|<a(a-1)\). If the coherence
test forces singleton support and this test discards every pivot,
the frame is maximal: even one more quaternary row is impossible.
For example take the Paley \(C\) of order 62, use rows numbered 2
through 63 of the order-64 Walsh matrix as \(B\), and negate every
third retained row starting with the first. Its coherence is two.
The greatest of its 64 pivot sums falls 536 below the required
value. The fixed 62 rows therefore cannot be extended, even though
width 126 itself has a full Paley quaternary matrix from \(\mathbb F_{125}\).
The positive control at width 14 attains equality at every pivot.
[Integer pivot margins](../code/quaternary_tail_candidates.py) ·
[Both controls](../tests/test_quaternary_tail_candidates.py)

**The size of a typical entry.** For columns \(j,k\) let \(D_j,D_k\)
be the diagonal matrices of their signs. The entry \(F_{jk}\) is
the quadratic form \(s^{\mathsf T}As\), where
\[
               A=(D_j C D_k+D_k C D_j)/(2b).
\]
This symmetric matrix has zero diagonal, \(|A_{rl}|\le1/b\) and
\(\|A\|_{\rm op}\le\sqrt{a-1}/b\). Put
\(\sigma_{jk}^2=2\|A\|_F^2=\mathbb E F_{jk}^2\). For a standard
normal \(g\) and smooth \(h\) with bounded third derivative, we have
\[
        |\mathbb E h(F_{jk})-\mathbb E h(\sigma_{jk}g)|
                         \le K\|h'''\|_\infty/\sqrt b
\]
with an absolute constant \(K\).

First replace the signs one at a time by independent standard normals.
In a single replacement the quadratic form is \(V+uW\), where \(u\)
is the variable being changed and \(W=2\sum_{l\ne r}A_{rl}u_l\).
A sign and a standard normal have the same first two moments, so
Taylor's formula at \(V\) leaves only third-order errors. The other
variables are independent and centered, with variance one and fourth
moment at most three. Expanding \(W^4\) gives
\(\mathbb E W^4\le3(4\sum_l A_{rl}^2)^2\), and therefore
\(\mathbb E|W|^3=O((a/b^2)^{3/2})\). The sum of the \(a\) errors
is \(O(\|h'''\|_\infty/\sqrt b)\), since \(a\le b\).

Diagonalize \(A\) in the resulting Gaussian form. Its trace is zero,
so this gives a sum \(\sum_r\lambda_r(g_r^2-1)\) of independent
centered variables. Replace each by a centered normal of the same
variance \(2\lambda_r^2\). The same Taylor estimate costs at most a
constant times \(\|h'''\|_\infty\sum_r|\lambda_r|^3\), and the sum
is at most \(\|A\|_{\rm op}\|A\|_F^2=O(b^{-1/2})\).

Set \(h(x)=\sqrt{x^2+\delta^2}\) for a fixed \(\delta>0\), so
\(|x|\le h(x)\le |x|+\delta\). Since
\(F^2=(a-1)B^{\mathsf T}B/b\), the average of \(\sigma_{jk}^2\)
over \(j\) is \(R^2\) for *each* \(k\). Cauchy–Schwarz and
\(\mathbb E|g|=\sqrt{2/\pi}\) give the uniform estimate
\[
        \mathbb E\, b^{-1}\sum_j h(F_{jk})
              \le \sqrt{2/\pi}\,R+\delta+O_\delta(b^{-1/2}).
\]
When \(a/b\ge\sqrt{2/\pi}+\epsilon\), choose \(\delta\) smaller
than a quarter of the eventual positive lower bound for
\(R^2-\sqrt{2/\pi}\,R\). A singleton row then requires a fixed
upward deviation, depending only on \(\epsilon\).

**Concentration for a fixed pivot.** We use this form of concentration
on the sign cube. For a function \(G\), write \(s^{(r)}\) for \(s\)
with coordinate \(r\) flipped, and set
\(V_G=\sup_s\sum_r(G(s)-G(s^{(r)}))^2\). Then
\[
          \Pr(G-\mathbb E G\ge u)\le \exp(-u^2/V_G),\qquad u>0
\]
when \(V_G>0\). To see this, on two equally likely points with
\(tG=v,w\), the entropy of \(e^{tG}\) is bounded by the covariance
of \(e^{tG}\) and \(tG\). That covariance is
\((e^v-e^w)(v-w)/4\le(e^v+e^w)(v-w)^2/8\).
Entropy tensorization now gives
\(\operatorname{Ent}(e^{tG})\le t^2 V_G\,\mathbb E e^{tG}/4\).
Integrate \((t^{-1}\log\mathbb E e^{tG})'\le V_G/4\) and apply
Markov's inequality. A constant \(G\) has no positive deviation.
[Entropy tensorization for product measures, equation (1.2)](https://www.numdam.org/item/AFST_2015_6_24_4_691_0.pdf#page=3)

Fix \(k\), again write \(v=B_{*k}\), and let \(y=CSv\).
Each \(y_r\) is a sum of \(a-1\) independent signs. Put \(M=b^{3/4}\)
and take a smooth function \(\psi\) equal to the identity on
\([-M,M]\), with
\[
 |\psi(x)|\le\min(|x|,2M),\quad |\psi'(x)|\le1,\quad
 |\psi''(x)|\le K/M .
\]
One obtains it by integrating a smooth even cutoff that is one on
\([-M,M]\), lies in \([0,1]\), and vanishes outside \([-2M,2M]\).
Define \(f=B^{\mathsf T}S\psi(y)/b\), applying \(\psi\) entrywise.
It agrees with the true column \(F_{*k}\) except on an event of
probability at most \(2a\exp[-M^2/(2(a-1))]\). Both \(f\) and
\(F_{*k}\) have norm at most \(\|y\|/\sqrt b\), and
\(\|y\|^2=a(a-1)\). Consequently their respective averages of \(h\)
are bounded by \(R+\delta\), and replacing the column by \(f\)
changes its mean average by \(O_\delta(a\exp[-M^2/(2(a-1))])\).

Let \(G=b^{-1}\sum_l h(f_l)\). The Jacobian of \(f\), regarding
\(s\) as real variables, is
\[
      J=b^{-1}B^{\mathsf T}
        [\,\operatorname{diag}(\psi(y))+
          S\operatorname{diag}(\psi'(y)) C\operatorname{diag}(v)\,].
\]
At a sign vector, \(\|J\|_{\rm op}\le(2M+\sqrt a)/\sqrt b\).
Thus \(\|\nabla G\|^2\le K_\delta M^2/b^2\).
To control a discrete flip, vary just \(s_r\) between \(-1\) and \(1\).
Throughout this segment \(y_r\) is constant, because \(C_{rr}=0\).
The column of \(J\) giving \(\partial_r f\) has norm at most
\((|\psi(y_r)|+\sqrt a)/\sqrt b\). In \(\partial_r^2 f\) the two
terms obtained by differentiating \(S\) once both vanish, again by
\(C_{rr}=0\). The remaining term is
\(b^{-1}B^{\mathsf T}S(\psi''(y_l)C_{lr}^2v_r^2)_{l=1}^a\).
Its norm is at most \(K/M\). The chain rule therefore gives
\[
        |\partial_r^2 G|\le K_\delta
        \left[\frac{|\psi(y_r)|^2+a}{b^2}+\frac1{M\sqrt b}\right]
\]
throughout the segment. Taylor's formula bounds a single flip by
\(2|\partial_rG(s)|+2\sup|\partial_r^2G|\).
The values \(y_r\) in these bounds may all be evaluated at the
same original sign vector \(s\). In particular,
\(\sum_r|\psi(y_r)|^4\le 4M^2\|y\|^2\le4M^2a^2\).
Squaring and summing the flip bounds gives
\[
             V_G\le K_\delta(M^2/b^2+1/M^2)=O_\delta(b^{-1/2}).
\]
The sign-cube inequality bounds the required upward deviation by
\(\exp(-c_\epsilon\sqrt b)\). The probability that any coordinate
was clipped has the same bound after adjusting the constant. Summing
over the \(b\) possible pivots proves the assertion about one extra row.

**The stronger bound for a full singleton completion.** Here one can
work directly with \(L=b^{-2}\sum_{jk}h(F_{jk})\). With \(E_r\)
the \(r\)th coordinate projection, set
\[
          T_r=\partial_{s_r}F
             =B^{\mathsf T}(E_r C S+S C E_r)B/b .
\]
The map \(X\mapsto B^{\mathsf T}XB/b\) preserves the Frobenius inner
product. At a sign vector the Gram matrix of the \(T_r\) is
\(2(a-2)I+2ss^{\mathsf T}\). Each derivative has squared norm
\(2(a-1)\), and distinct derivatives meet inside the embedding only
at their two common off-diagonal positions. Its largest eigenvalue
is at most \(4a\), so
\(\sum_r|\partial_r L|^2\le4a\|h'\|_\infty^2/b^2\).
Flipping \(s_r\) gives \(F-2s_rT_r\) exactly. The change in \(L\)
is \(-2s_r\partial_r L\) with error of absolute value at most
\(4(a-1)\|h''\|_\infty/b^2\), by Taylor's formula. Squaring and
summing gives \(V_L\le32(\|h'\|_\infty^2+\|h''\|_\infty^2)/b\).
A full singleton completion forces \(L\ge R^2\); the mean bound
averaged over columns again leaves a fixed gap. The sign-cube
inequality gives \(\exp(-c'_\epsilon b)\).
