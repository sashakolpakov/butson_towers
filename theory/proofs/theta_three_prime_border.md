# A third of the rows and columns in the same rational frame

Fix \(\epsilon>0\). For every sufficiently large multiple of four \(n\),
one can prescribe at least
\[
                    n/3-O_\epsilon(n^{2/3+\epsilon})
\]
whole rows and the same number of whole columns of signs. For every
sufficiently large prime \(p\) at this fixed \(n\), there is an odd integer
matrix \(M\) for which \(X=M/p\) has those entries and
\[
           XX^{\mathsf T}=X^{\mathsf T}X=nI,\qquad
           \operatorname{rank}_{\mathbb F_p}(M\bmod p)=1 .
\]
The prescribed signs depend only on the order. Their union contains
at least \((5/9-o(1))n^2\) entries. Integrality of the remaining
rectangle would give an ordinary Hadamard matrix.

## Three Paley orders

Suppose first that \(n\equiv4\bmod8\). We need three orders
\(a,b,c\) satisfying
\[
\begin{gathered}
 a+b+c=n,\qquad a<b,c,\qquad
 a,b\equiv0\bmod8,\quad c\equiv4\bmod8,\\
 \max_{w\in\{a,b,c\}}|w-n/3|=O_\epsilon(n^{2/3+\epsilon}),\\
 a-1,\ b-1,\ c-1\text{ prime},\qquad
 \gcd(a,n)\text{ and }\gcd(b,c)\text{ powers of two}.
\end{gathered}
\]
Their coprimality ensures that the chosen columns span the same
integral lattice in the two frames that we will match. Here is the
count establishing all the conditions at once.

Write \(N=n-3,\ Y=n^{2/3+\eta}\), with \(0<\eta<\min(\epsilon,1/6)\),
and \(L=\log n\). Count prime triples \(P_a+P_b+P_c=N\), with \(P_b,P_c\)
both in \((N/3+Y,N/3+2Y]\) and in the respective classes \(7,3\bmod8\).
Then \(P_a\equiv7\bmod8\) and \(N/3-4Y\le P_a<N/3-2Y\).
Put \(a=P_a+1,\ b=P_b+1,\ c=P_c+1\).
Give each triple weight \((\log P_a)(\log P_b)(\log P_c)\).

For an odd prime \(\ell\) dividing \(n\), discard the triples with
\(a=0\bmod\ell\). This also discards any with \(b=c=0\bmod\ell\).
For \(\ell\nmid n\), discard just the triples with \(b=c=0\bmod\ell\).
To compute the local proportion \(g(\ell)\) discarded, take the
uniform measure on triples of nonzero residues summing to \(N\bmod\ell\).
There are \(T_\ell=(\ell-1)(\ell-2)\) such triples if \(\ell\mid N\),
and \(T_\ell=(\ell-1)(\ell-2)+1\) otherwise. This follows by first
choosing two nonzero residues and excluding the pairs summing to \(N\).
For \(\ell\mid n\), the bad triples have \(P_a=-1\) and
\(P_b+P_c=-2\), so there are \(\ell-2\) of them. For \(\ell\nmid n\)
the fixed values \(P_b=P_c=-1\) yield at most one. In particular,
\[
 0\le g(\ell)\le 1/(\ell-1),\qquad
 g(\ell)\le 1/((\ell-1)(\ell-2))\quad(\ell\nmid n).
\]

For squarefree odd \(d\), let \(A_d\) be the weight of triples meeting
the bad condition at every prime dividing \(d\). Put \(g(d)=\prod_{\ell\mid d}g(\ell)\).
For any fixed \(B,H>0\), uniformly for \(d\le L^B\), we have
\[
          A_d=Xg(d)+O_{B,H,\eta}\bigl(d^2Y^2L^{-H}\bigr),
          \qquad X\asymp Y^2 .
\]
Indeed the allowed residue pairs for \(P_b,P_c\) modulo \(8d\) form at
most \(d^2\) classes. In each of them apply Halupczok's Theorem 1.1
with \(q_1=q_2=8d,\ X_1=X_2=N/3+Y\), and with the two representatives
in \([1,8d]\). The theorem bounds a sum of absolute errors over the
moduli, hence bounds its individual term for these fixed representatives.
The constants are uniform in the representatives, and
\(a_1\le N-X_1-Y\) in the notation of that theorem. Here
\(N\ge X_1+X_2+2Y,\ N\ll X_1Y,\ X_i\ge Y\), and \(Y\) exceeds
both \(X_1^{3/5+\eta/2}\) and \((N-X_1)^{2/3+\eta/2}\).
The allowed modulus ranges \(YX_i^{-1/2}(\log Y)^{-B(H)}\) contain
\(8L^B\) for all large \(n\). In the Euler product for its main term,
specifying an admissible pair at \(\ell\mid d\) multiplies the
unrestricted local factor by \(1/T_\ell\). The dyadic pair contributes
\(1/16\) relative to odd prime triples, and the unrestricted odd local
factors are \(1-1/(\ell-1)^2\) for \(\ell\mid N\) and
\(1+1/(\ell-1)^3\) otherwise. Their product is bounded above and
away from zero uniformly in \(N\). This gives \(X\), and the Chinese
remainder theorem gives the indicated \(g(d)\).
[Halupczok, Theorem 1.1 and the Euler product in §3](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.839.pdf#page=4)

Take \(z=L^8,\ D=z^s\) for a sufficiently large fixed \(s\).
The estimates on \(g(\ell)\) and Mertens's product formula give
\[
 \prod_{w\le\ell<z,\ \ell\ {\rm odd}}(1-g(\ell))^{-1}
       \le \left(1+O(1/\log w)\right){\log z\over\log w}
       \qquad(2\le w<z).
\]
Indeed \(g(\ell)\le1/\ell+O(1/\ell^2)\) uniformly.
Thus the fundamental lemma of the dimension-one sieve gives a lower
bound \(\gg X/\log z\) for the weight surviving all odd primes below \(z\),
up to an error bounded by \(\sum_{d\le D}|A_d-Xg(d)|\) over squarefree
odd \(d\). To apply the usual divisibility form of the sieve, attach to
each triple the product of its bad odd primes below \(z\). Take \(B=8s\)
and \(H>3B+2\) above, so that this error is \(o(Y^2/\log z)\).
[Friedlander and Iwaniec, *Opera de Cribro*](https://doi.org/10.1090/coll/057) ·
[Fundamental lemma in the form of Theorem 2.2](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/superscars-for-arithmetic-point-scatters-ii/3CCB969E058792C1803466AE0EF29136)

For \(\ell\ge z\) dividing \(n\), the condition \(\ell\mid a\) allows
at most \(O(Y(Y/\ell+1))\) integer pairs in the two intervals.
Summing over the \(O(L)\) prime factors of \(n\) costs
\(O(Y^2L/z+YL)\) pairs. For \(\ell\ge z\) dividing both \(b,c\),
sum \(O((Y/\ell+1)^2)\) over \(\ell\le n\). This costs
\(O(Y^2/z+YL+n)\) pairs. Each weight is at most \(L^3\) and
\(Y^2\gg n^{4/3}\). These two tails together are \(o(Y^2/\log z)\).
A surviving triple gives the required three orders.

## Prescribing both sides

All three primes are \(3\bmod4\), so take ordinary Hadamard matrices of
orders \(a,b,c\) from Paley's construction. Let \(A\) be the full
order-\(a\) matrix. Choose \(a\) rows \(B,C\) from the other two,
respectively. The \(a\) rows of \(S=[A\ B\ C]\) have Gram \(nI_a\).
One can choose the rows in \(B\) to give a nonconstant product of the
rows of \(S\). For two choices differing in one row, the ratio of the
products on the middle block is the nonconstant product of two
distinct orthogonal rows, while the ratio on the first block is one.
The [prescribed-row theorem](partial_odd_frames.md) therefore extends
\(S\) to a rational frame \(Y_0\) with entries odd at two over
\(\mathbb Z[1/q]\), for any auxiliary prime \(q\nmid 2n\).
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

Put \(h=b+c\equiv4\bmod8\), and mark any \(k=a-1\) of the left
columns. In column coordinates make the source unimodular lattice
by taking the span of the full frame at \(q\), and the standard
lattice elsewhere. This lattice contains the first \(a\) coordinate
units because \(n e_i=\sum_jS_{ij}(Y_0)_{*j}\) and \(q\nmid n\).
Split them off to obtain the odd unimodular lattice \(K\) of rank \(h\).
The residual components \(u_1,\ldots,u_k\) of the marked columns
are characteristic in \(K\) and have Gram \(hI_k\). For the target
use any \(k\) distinct columns of the order-\(b\) matrix, stacked
over \(k\) distinct columns of the order-\(c\) matrix. They give
characteristic sign vectors \(u'_1,\ldots,u'_k\) of Gram \(hI_k\) in
\(I_h=\mathbb Z^h\).

For an odd prime \(\ell\nmid h\), the Gram already proves that the
vectors are linearly independent modulo \(\ell\) in either lattice.
If \(\ell\mid h\), our two coprimality conditions imply
\(\ell\nmid a,b,c\). The order-\(b\) Hadamard matrix is then invertible
modulo \(\ell\), so the selected rows of \(B\) are independent and
the target columns are independent. In \(K\), pair the marked
vectors with the residual parts of the \(b\) middle columns of
\(Y_0\). Their matrix of pairings is
\(-B^{\mathsf T}A_{*,J}\), where \(J\) indexes the marked columns.
Here \(B^{\mathsf T}\) is injective modulo \(\ell\), and the columns
of \(A_{*,J}\) are independent since \(\ell\nmid a\). Thus there is
no odd prime index in either marked span.

At two set \(z_j=(u_j-u_1)/2\) for \(2\le j\le k\). These vectors
are integral since both terms are characteristic in the same
unimodular lattice. They have squared norms \(h/2\) and mutual
inner products \(h/4\), so their Gram modulo two is \(I+J_{\rm all}\),
where \(J_{\rm all}\) is the all-ones matrix of size \(k-1\).
This matrix is nonsingular since \(k-1\) is even. Also \(u_1\) is
orthogonal to them modulo two and is nonzero there, since a
characteristic vector of an odd unimodular lattice cannot lie in
twice the lattice. It follows that \(u_1,z_2,\ldots,z_k\) are
independent modulo two. The same proof holds in \(I_h\).
These vectors therefore form a basis for the saturated marked
lattice \(F\) on both sides under the rational map \(u_j\mapsto u'_j\).

The complements of \(F\) are even, since \(u_1\) is characteristic.
They also have the same parity type in Chenevier's marked-neighbor
theorem. For a glued vector \(x+y\) in the ambient lattice, with
\(x\in F^\vee\) and \(y\) in the dual of its complement,
characteristicity gives
\[
                  y^2/2\equiv(x\cdot u_1-x^2)/2\pmod{\mathbb Z}.
\]
Every discriminant class of \(F\) occurs, by unimodularity and
primitivity. This formula gives the same quadratic refinement under
both gluing maps. The discriminant group has at most \(k\) generators,
and \(2k\le h-2\) since \(a\le b,c\). Corollary 7.12 thus gives one
inertial spinor genus for the complement, of rank at least three.
Theorem 7.10 supplies, at every sufficiently large prime
\(p\nmid 2n\det F\), a \(p\)-neighbor of \(I_h\) and an isometry of
\(K\) onto it carrying \(u_j\) to \(u'_j\).
[Chenevier, Theorem 7.10 and Corollary 7.12](https://arxiv.org/pdf/2104.06846#page=34)

Extend this isometry by the identity on the \(a\) marked units.
The transported columns form \(X\), have odd coordinates at two, and
retain the specified rows and columns of signs. At \(p\) they span
the neighbor since their Gram is \(nI\) and \(p\nmid n\). Multiplying
by \(p\) therefore gives an integral matrix whose image modulo \(p\)
is exactly the line defining the neighbor. The choice of the signed
border preceded the choice of \(p\). After one prescribed row is
dephased, these frames contribute the same nonzero Fourier weight to
the level-eight coefficient. [Theta series](theta_weil_kernel.md) ·
[Rank-one coefficient](theta_neighbor_coefficient.md)

## The dyadic factor

For general \(n\), write \(n=d n_0\), with \(d\) a power of two and
\(n_0\equiv4\bmod8\). Whenever the dyadic existence theorem
already gives an ordinary \(H_n\), take any \(\lfloor n/3\rfloor\)
rows and \(\lfloor n/3\rfloor-1\) columns from it. Split off the coordinate units for these
rows, and use the same residual sign columns in the same standard
lattice on both sides. The span of their saturation has rank at most
\(\lfloor n/3\rfloor-1\) and contains a characteristic vector. These
dimensions satisfy the inequality for the even complement. The same
marked-neighbor theorem produces the exact rank-one frame.
[Dyadic existence bound](symmetric_hadamard_orders.md)

On the other orders \(n_0\to\infty\) and
\(\log d=O(\log n_0/\log\log n_0)\) by that dyadic bound.
First choose an auxiliary prime \(q\) large enough for the theorem
at \(n_0\) and coprime to \(2dh_0 n_0\), where \(h_0=b+c\) at
the smaller order. Tensor the resulting frame with a Sylvester
matrix of order \(d\). All \(d\) copies of the prescribed rows
and columns are sign vectors, and the marked residual column Gram
is \(d h_0 I_{dk}\). Repeat the column-lattice construction at \(q\)
and split off the \(da\) coordinate units. The residual lattice and
the standard lattice coincide locally away from \(q\), and the
marked vectors are the same sign vectors in both. At \(q\) their
Gram is unimodular, so their local span is already saturated in
both. Their global saturations thus coincide. The same characteristic
vector supplies the parity-type condition, and \(2dk\le dh_0-2\).
Applying the marked-neighbor theorem at order \(n\) restores rank one
at every sufficiently large prime \(p\).

The losses in rows and columns are \(O(d n_0^{2/3+\eta})\). Since
\(d=n_0^{o(1)}\), these are \(O_\epsilon(n^{2/3+\epsilon})\) on
choosing \(\eta<\epsilon\). In this three-block construction the row
count is bounded by \(\min(a,b,c)\le n/3\), and the marked columns are
chosen inside its first block. Taking the three orders near \(n/3\)
therefore attains the largest simultaneous leading fraction available
from this choice of blocks.
