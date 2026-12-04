# A finite-field code for the tail of a sign row

In the [scalar group construction](scalar_group_deficit.md), let
\(G=M+d,\ n=\ell G+M,\ w=n-\ell M=M+\ell d\), and \(k=\ell d\).
The group incidence matrix \(P\) repeats each label \(\ell\) times.
The sign square \(X\) satisfies
\[
 XX^{\mathsf T}=X^{\mathsf T}X=nI-MPP^{\mathsf T},\qquad
 XP=PB,\qquad P^{\mathsf T}X=BP^{\mathsf T},\qquad
 BB^{\mathsf T}=B^{\mathsf T}B=wI_G.
\]
Here \(B\) is integral. Choose \(M\) groups \(R\) and an order-\(M\)
Hadamard matrix \(H\). Prescribe the \(\ell M\) rows
\(A=[X_R\ \ P_RH]\), of Gram \(nI\). Write \(B_R\) for the selected
rows of \(B\) and \(P_R\) for the incidence matrix on these groups.
Assume an odd prime \(p\) divides \(w\) exactly once and does not
divide \(n\). Since \(n-w=\ell M\), both \(\ell\) and \(M\) are units
in \(\mathbb F_p\). Define
\[
       \mathcal C=\operatorname{im}_{\mathbb F_p}(H^{\mathsf T}B_R)
                   \subseteq\mathbb F_p^M,\qquad r=\dim\mathcal C .
\]
Every sign row orthogonal to \(A\) has its last \(M\) coordinates in
\(\mathcal C\) modulo \(p\). A full Hadamard completion requires that
these tails span \(\mathcal C\).

## Puncturing a self-dual code

The elementary divisor exponents of \(B\) at \(p\) are all zero or
one. Indeed \(wB^{-1}=B^{\mathsf T}\), so the nondecreasing list of
exponents satisfies \(e_i=1-e_{G+1-i}\). Hence \(B\) has rank \(G/2\)
over \(\mathbb F_p\). Its column space is orthogonal to itself under
the usual dot product, because \(B^{\mathsf T}B=0\) in that field.
Its dimension makes it self-dual.

Put \(U=\operatorname{im}_{\mathbb F_p}B_R\), obtained by deleting
the other \(d\) coordinates of every codeword. If \(u\in U^\perp\),
extend it by zeros on the deleted coordinates. The result is
perpendicular to \(\operatorname{im} B\) and hence lies in it.
Restriction gives \(u\in U\). Multiplication by \(H^{\mathsf T}\)
scales dot products by \(M\), a unit. It follows that
\[
       \mathcal C^\perp\subseteq\mathcal C,\qquad
       M/2\le r\le\min(M,G/2),\qquad
       \dim(\mathcal C/\mathcal C^\perp)=2r-M\le d .
\]

## Testing a row and its group sums

Write a proposed row as \([x^{\mathsf T}\ z^{\mathsf T}]\), where
\(x\) has \(\ell G\) coordinates and \(z\) has \(M\). Orthogonality
to the fixed rows implies
\[
      X_Rx=-P_RHz,\qquad B_R P^{\mathsf T}x=-\ell Hz.            \tag{1}
\]
The second equality follows by multiplying the first by
\(P_R^{\mathsf T}\). Applying \(H^{\mathsf T}\) and reducing
modulo \(p\) proves that \(z\bmod p\in\mathcal C\).

All sign rows satisfying (1) can be enumerated with at most
\(2^{r+k}\) assignments before the linear checks. Choose \(r\)
coordinates determining a codeword and enumerate their signs.
Recover the unique word each time and discard words having a coordinate
outside \(\{1,-1\}\). The two signs are distinct modulo \(p\), so a
surviving word determines a unique sign tail over the integers.
The rational rank of \(X_R\) is \(\ell M\). Indeed its row Gram
is \(nI-MP_RP_R^{\mathsf T}\), with eigenvalues \(w\) on the group
constants and \(n\) on their complement. Choose \(\ell M\) independent
columns of \(X_R\), enumerate the signs on its other \(k\) columns
and solve the first equation of (1) over the rationals for the remaining
coordinates of \(x\). Keep the solution precisely when they are signs.

The group-average equation alone also has an exact integer test.
Put \(s=P^{\mathsf T}x\) and
\[
                    y=(-\ell Hz-B_R{\bf1})/2\in\mathbb Z^M .
\]
Indeed \(B\) has odd entries, and \(G\) and \(M\) are both even.
Every group sum \(s_i\) is odd since \(\ell\) is odd. An odd integer
solution of \(B_Rs=-\ell Hz\) exists precisely when \(y\bmod w\)
belongs to the image of \(B_R\) over \(\mathbb Z/w\mathbb Z\).
In fact, given \(y-B_Ru=wc\) over the integers, one has
\(B_R(u+B_R^{\mathsf T}c)=y\), since \(B_RB_R^{\mathsf T}=wI_M\).
The solutions are \(s_0+2\ker_{\mathbb Z}B_R\), with
\(s_0={\bf1}+2(u+B_R^{\mathsf T}c)\). Each solution with
\(|s_i|\le\ell\) is realized by putting \((\ell+s_i)/2\) plus signs
in group \(i\). All such solutions can be found by enumerating the
\(\ell+1\) possible sums in each of the \(d\) nonpivot columns of
\(B_R\), solving for the other \(M\) sums and checking their ranges
and parity. This tests the averages. The first equation in (1) still
imposes the contrasts within each group.

## The code needed by a full completion

Suppose a full Hadamard completion has bottom rows \([Z\ \ T]\).
Its column Gram gives over \(\mathbb F_p\)
\[
       T^{\mathsf T}[Z\ \ T]=[-H^{\mathsf T}B_RP^{\mathsf T}\ \ 0].
\]
The full matrix is invertible modulo \(p\) by its Gram \(nI\).
Its bottom rows therefore have rank \(w\), and \([Z\ \ T]\) maps
onto \(\mathbb F_p^w\). Also \(P^{\mathsf T}\) is surjective.
Comparing images yields the necessary equality
\[
                         \operatorname{im}_{\mathbb F_p} T^{\mathsf T}
                              =\mathcal C.                      \tag{2}
\]
A proposed sign frame with integer Gram \(T^{\mathsf T}T=wI_M\) has
a lower rank bound of its own. If \(u,v\in\ker(T\bmod p)\), choose
integral lifts. Then \(w u^{\mathsf T}v=(Tu)^{\mathsf T}(Tv)\)
is divisible by \(p^2\), so \(u^{\mathsf T}v=0\bmod p\). Consequently
\(\ker(T\bmod p)\subseteq\operatorname{im}(T^{\mathsf T}\bmod p)\)
and \(\operatorname{rank}_{\mathbb F_p}T\ge M/2\). Its column space
in \(\mathbb F_p^w\) is self-orthogonal, giving the independent upper
bound \(w/2\). Equality (2) requires at most \(G/2\) and determines
the whole code.

## Choosing the column signs of a proposed tail

With the coordinate labels fixed, (2) can be tested for all column
sign changes at once. Let \(C_1=\operatorname{im}T^{\mathsf T}\)
and \(C_2=\mathcal C\), using rows for their generator matrices.
Their dimensions must agree. Diagonal sign changes preserve the rank
on every coordinate subset. Choose pivot coordinates for \(C_1\)
and check that \(C_2\) also has full rank on them. Order them first
and express the generators as \([I_r\mid A_1]\), \([I_r\mid A_2]\).
If \(s_i\) are the pivot signs and \(t_j\) the other signs, the
condition is
\[
                      (A_2)_{ij}=s_i(A_1)_{ij}t_j.
\]
The zero patterns must match. Every nonzero ratio must be \(+1\)
or \(-1\) in the field. Label the corresponding edge of the bipartite
row-column graph by this ratio. In each component choose one vertex
sign and propagate it along the edges. This succeeds exactly when the
edge labels around every cycle have product \(+1\). Isolated vertices
can have either sign. Every consistent assignment gives an orientation
satisfying (2). The physical equations (1) still require verification.
The [exact implementation](../code/tail_column_signs.py) takes the
rows of \(T\) and \(B_R^{\mathsf T}H\) as its two generator matrices.
It returns one assignment and the components whose signs can be
reversed independently, or reports that no assignment exists.

## Independent sign choices usually fail many groups

Replace \(H\) in \(A\) by \(H\operatorname{diag}(\sigma)\), where
the \(M\) signs of \(\sigma\) are independent and uniform. Fix the
candidate tails independently of \(\sigma\). Their physical coordinates
may be chosen after seeing \(\sigma\). A retained group fails for a
new row if at least one of its fixed rows has a nonzero inner product
with the new row.

If a fixed tail \(z\) passes every group outside \(S\), the second
equation of (1) holds with an error supported in \(S\), using the
changed \(H\). Multiply by the original \(H^{\mathsf T}\) modulo
\(p\) to obtain
\[
   \operatorname{diag}(\sigma)z\in\mathcal C+
                 H^{\mathsf T}\mathbb F_p^S .
\]
This space has dimension at most \(r+|S|\). A space of dimension \(b\)
contains at most \(2^b\) sign words by restriction to pivot coordinates.
The left side is uniform on all \(2^M\) sign words. Thus the probability
of at most \(s\) failed groups for some physical part is bounded by
\[
                         \binom Ms 2^{r+s-M}.                    \tag{3}
\]
Every set of fewer than \(s\) failures is included in a set of size
\(s\). Take \(s=\lfloor M/16\rfloor\). If \(d=o(M)\), the base-two
logarithm of (3) is at most \(M(H_2(1/16)+1/16-1/2+o(1))<-0.09M\)
for all sufficiently large \(M\), where \(H_2\) is binary entropy.
A union bound over \(w=M+o(M)\) candidate tails shows that with
probability \(1-e^{-\Omega(M)}\) every candidate misses more than
\(s\) groups. This gives at least \(wM/16\) distinct failed unordered
pairs between the prescribed and new rows. Throughout the density-one
schedule the resulting mixed failure probability is at least
\((1-o(1))wM/[16n(n-1)]\). This exceeds the target \(1/(n-1)\)
by a factor tending to infinity because \(w\sim M\sim n/\ell\)
and \(\ell\) is polylogarithmic in \(n\). Here the column signs of
one frame were chosen independently of the other. The graph test
allows the two orientations to be chosen together.

## Availability of the prime at the density-one lengths

Use the cells of the [density-one construction](scalar_group_density_one.md),
with \(X\le n\le2X,\ Y=X/t,\ w\asymp Y,\ h\asymp X/(tg)\), and
\(g=X^{1/2+o(1)}\). Write the auxiliary primes as \(p_1,q_1\), so
\(h=p_1+1,\ M=q_1+1\). The same argument covers the tunable margin
of the [compatible-tail construction](scalar_group_compatible_tail.md).
All logarithmic exponents there are fixed. The combined weight in the
cells is measured relative to \(XU=X^{3/2+o(1)}\).

If a prime divides \(n\) and \(w\), it divides \(\ell M=n-w\).
If it divides \(M\), then \(n=\ell gh+M\) shows it also divides
\(\ell gh\). Thus every common prime divisor divides \(\ell gh\).
If no prime of exact valuation one in \(w\) is coprime to \(n\),
the product of the primes of exact valuation one is bounded by
\[
             \operatorname{rad}(\ell gh)\le2\ell h
                              \le Y^{1/2+o(1)}.
\]
The other factor \(v\) of \(w\) is squarefull, meaning that every
prime dividing it has exponent at least two. Thus \(v\ge Y^{1/2-o(1)}\).
There are \(O(V^{1/2})\) squarefull integers up to \(V\), since each is
\(a^2b^3\) with squarefree \(b\) and \(\sum b^{-3/2}<\infty\).
Summing \(O(Y/v)\) multiples in dyadic ranges over such divisors
\(v\le O(Y)\) gives at most \(Y^{3/4+o(1)}\) possible heights \(w\).

For each \(w\), the representation by the two linear forms for
\(p_1,q_1\) in the compatible-tail proof uses \(O(B/g)=X^{1/2+o(1)}\)
integer parameters across all cells, up to bounded overlap. Each pair
has weight \(O((\log X)^2)\). The total weight at exceptional heights
is at most \(X^{5/4+o(1)}=o(XU)\). In fact there are at most
\(X^{3/4+o(1)}\) targets at which this removes a fixed positive
fraction of \(U\). Discarding them preserves the density-one conclusion,
including the good-tail condition in the earlier sieve. Finally
\(4\mid n\), so the resulting prime \(p\) coprime to \(n\) is odd.
