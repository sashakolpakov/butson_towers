# A cyclic zero correlation zone with prescribed coordinate sums

For every sufficiently large integer \(m\) and every integral vector
\(z=(z_0,z_1,z_2,z_3)\) with \(\sum_i z_i^2=m\), there is a word
\(F:C_m\to\{\pm e_0,\pm e_1,\pm e_2,\pm e_3\}\) with
\[
 \sum_x F(x)=z,\qquad R(s)=\sum_x F(x)\cdot F(x+s)=0\quad(1\le s\le b),
 \qquad b\gg \frac{m\log\log m}{\log m}.
\]
The union of the supports of any chosen two coordinates of the same
parity in \(z\) can be made invariant under \(x\mapsto-x\). Relabel
those coordinates as 1 and 2. Negative lags follow from \(R(-s)=R(s)\).
Obtaining a Hadamard matrix at order \(4m\) from this word would require
the remaining nonzero lags to vanish as well.

We first give an elementary bound \(b>m/(512\log_2(2m))\) using only
dyadic Golay blocks. The final section improves the choice of lengths.

## Two-dimensional blocks

For a scalar polynomial put \(A^*(v)=A(v^{-1})\). Starting from
\((1,1)\), replace a binary Golay pair of length \(l\) by
\((A+v^l B,A-v^l B)\). The two norms sum to \(4l\) after the replacement.
This gives a Golay pair at every dyadic length. In two coordinates put
\[
        G=((A+B)/2,(A-B)/2)^{\mathsf T}.
\]
Each coefficient is one signed coordinate vector and \(G^*G=l\),
where the star on a vector includes transposition. Its mate
\(H=v^{l-1}(-G_2^*,G_1^*)^{\mathsf T}\), using the two scalar
components here, satisfies \(H^*H=l\) and \(G^*H=0\) as Laurent
polynomials. Thus the aperiodic autocorrelations vanish off zero
and all cross-correlations between the mates vanish. Translating a
block multiplies the cross-correlation by a monomial, so the zero
identity persists under translation and cyclic folding.

At length \(l=q^2\), with \(q\) a power of two, evaluation at 1 gives
two integers with squares summing to \(q^2\). If \(q\) is even, both
integers are even. Dividing by four in the sum of squares brings us
eventually to \(q=1\). A signed coordinate permutation therefore makes
the block sum any one of \(\pm q e_i\) in its plane.

## Making the four sums

Write \(P=\operatorname{span}(e_1,e_2)\) and
\(Q=\operatorname{span}(e_0,e_3)\). Take the largest power of four
\(b\le m/(128\log_2(2m))\) and put \(L=\sqrt b\). First prepare
pairs of equal-length blocks in a common plane. Their individual signs
and axes can differ.

Write \(\lfloor |z_i|/2\rfloor\) as copies of \(L\) and distinct
binary digits smaller than \(L\). For each summand \(q\), prepare
two length-\(q^2\) blocks with sum \(\operatorname{sgn}(z_i)q e_i\)
apiece. Across all coordinates this uses at most
\(\sqrt{m/b}+4\log_2 L\) pairs, since \(\sum_i|z_i|\le2\sqrt m\).
Their total length is at most \(L\sum_i|z_i|\le2\sqrt{bm}\)
because \(q^2\le Lq\).

A plane containing two odd target sums needs one more signed unit on
each corresponding axis. Prepare a pair of length-one blocks carrying
these signs. In plane \(P\) this finishes the sums. For odd \(m\), plane
\(Q\) has one odd coordinate. Put its required signed unit at site zero.
For even \(m\), each plane has an even number of odd sums. Reserve two
opposite units on axis zero for sites 0 and \(m/2\). Their sum is zero.

Let \(W\) be the number of sites accounted for so far. Then
\(W\le2\sqrt{bm}+6=o(m)\), and \(W\equiv m\pmod2\), since each signed
unit contributes one to the sum of all coordinates modulo two. Set
\[
               a=4\left\lfloor\frac{m-W}{24b}\right\rfloor .
\]
We shall use \(6a\) large blocks of length \(b\). The remaining length
\(r=m-W-6ab\) is even and less than \(24b\). Write \(r/2\) as at most
eleven copies of \(b\) and distinct smaller binary digits. For each
summand prepare two opposite Golay blocks of that length in \(Q\).

There are at most \(\sqrt{m/b}+3\log_2 b+13\) block pairs. Since
\(b>m/(512\log_2(2m))\), the square-root term is \(O(\sqrt{\log m})\).
For sufficiently large \(m\) we have
\(a\ge m/(8b)-4\ge16\log_2(2m)-4\). Thus the number of pairs is at
most \(a-1\). Each member has length at most \(b\).

## Placing the blocks on the circle

On the first arc take the large blocks in the plane order
\(P^a Q^a P^a\). Take the reverse plane order on the return arc.
Each maximal cyclic run of a plane has either \(a\) or \(2a\) blocks,
both divisible by four. Going around the circle, assign the four phases
\(G,H,-G,-H\) repeatedly in each run. Hence the large blocks sum to zero.
Two successive large blocks in a common plane are mates up to sign,
including the pair straddling the cyclic seam.

For each prepared pair in \(P\), use a different interior gap of the
first arc's \(Q\)-run. Put the first member there and the other in the
reflected gap of the return arc. Place pairs in \(Q\) the same way
using the first \(P\)-run. Each run offers \(a-1\) interior gaps. The
reserved unit at site zero goes between the two arcs, adjacent on both
sides to a large \(P\)-block. For even \(m\), place the second reserved
unit at the other junction, also between two large \(P\)-blocks. Since
each pair has equal lengths in the two arcs, the second junction is
site \(m/2\) for even \(m\) and the edge opposite zero for odd \(m\).
Reflection exchanges blocks of equal length in the same plane, giving
the required invariance of the union of the supports in \(P\).

For a displacement \(1\le s\le b\), contributions within any one block
vanish by aperiodic complementarity. Successive large blocks give zero
in both directions by the mate identity or by orthogonality of their
planes. The identity holds even when an inserted block separates the
mates. Every inserted block, including either reserved unit, is
orthogonal to both neighboring large blocks. All other distinct block
pairs have at least one whole large block between them on either arc.
The closest two sites across \(b\) intervening sites are \(b+1\) steps
apart. This proves vanishing through the endpoint \(s=b\) on the cycle.

## More choices of block length

Write \(\mathcal G=\{2^u10^v:u,v\ge0\}\). The binary Golay pairs of
lengths 2 and 10 and Turyn multiplication give a binary Golay pair of
each length in \(\mathcal G\). Both seeds and the multiplication appear
in the [construction code](../code/symmetric_hadamard_orders.py).
[Turyn, *Hadamard matrices, Baumert-Hall units, four-symbol sequences,
pulse compression, and surface wave encodings*](https://doi.org/10.1016/0097-3165(74)90056-9)

For each \(q\in\mathcal G\) we need a square-length block with axial
sum \(q\). Starting with a length-\(q\) one-hot Golay block
\(G=(U,V)^{\mathsf T}\), let \(M(w)=[G,H]\) using the mate defined
above. Then \(M^*M=qI\). Form
\[
   C(w)=M(w)(U(w^q),-V(w^q))^{\mathsf T}.
\]
The coefficient at \(iq+j\), for \(0\le i,j<q\), selects a signed
copy of one column of the coefficient matrix \(M_j\). Each column is
a signed coordinate vector. Thus \(C\) is again supported on one
signed coordinate at every position and \(C^*C=q^2\). If
\(G(1)=(x,y)^{\mathsf T}\), then
\[
 C(1)=\begin{pmatrix}x&-y\\y&x\end{pmatrix}
          \binom{x}{-y}=\binom{q}{0}.
\]
A signed coordinate permutation supplies the sum required in either plane.

For large \(m\) set \(S_m=\log m/\log\log m\). Every integer
\(1\le x\le m\) is the sum of at most \(C_0S_m\) members of
\(\mathcal G\), with an absolute constant \(C_0\). This is the
greedy upper bound for two multiplicatively independent bases 2 and
10 with digits 0 and 1. The ordinary binary expansion gives a
representation of every positive integer, as their theorem requires.
[Krenn, Suppakitpaisarn and Wagner, Theorem 1 and Lemma 3](https://arxiv.org/pdf/1808.06330)

Choose a fixed \(C>16(5C_0+1)\) and take the largest power of four
\(b\le m/(CS_m)\). As before, first remove copies of \(L=\sqrt b\)
from each half-coordinate magnitude. Use the greedy representation
for the remainder below \(L\), replacing its terms \(q\) with the
square-length blocks just constructed. For the remaining length,
remove copies of \(b\) from \(r/2\) and represent the remainder
by lengths in \(\mathcal G\) below \(b\). The same bound
\(W\le2\sqrt{bm}+6\) holds. The pair count is now at most
\(\sqrt{m/b}+5C_0S_m+13\). Since
\(m/(4CS_m)<b\le m/(CS_m)\), the square-root term is \(o(S_m)\)
and \(a\ge CS_m/8-4\) for sufficiently large \(m\). There is room
for all the pairs. The placement and cyclic-distance arguments are
unchanged, proving the stated zone bound.

## Controlling long lags in the same word

Let \(b\) be the power of four chosen above, increasing the absolute
constant \(C\) if necessary. Put \(K=6a\asymp m/b\). Fix any power
of four \(t\le b\) before constructing the word. The same prescribed
sums, reflection and zero zone can be achieved with the two further
bounds
\[
 \max_{s\ne0}|R(s)|\ll \sqrt{mb\log K},\qquad
 |R(s)|\le 20t+12\quad(s\notin E_t),
 \qquad |E_t|\le 2Nm/t .
\]
Here \(N=O(K)\) is the total number of blocks, including the singletons.
The set \(E_t\) is determined by the block positions and lengths. For
example, taking \(t\) within a factor of four of \(\sqrt{mK}\) bounds
both the number of exceptional lags and the correlations at all other
lags by \(O(\sqrt{mK})\). The construction may depend on \(t\).

**A common factor for the longer blocks.** In each plane fix the same
two-column matrix \(M_t=[G_t,H_t]\) for all blocks there, using a
dyadic length-\(t\) pair. We have \(M_t^*M_t=tI\), and \(M_t(1)\)
is \(\sqrt t\) times a signed coordinate permutation, since \(t\) is
a power of four. For any two-coordinate block \(B\) we may now form
\[
                 M_t(w)B(w^t).
\]
Each site of the resulting word selects one signed column coefficient.
If \(B\) is complementary, so is the new block. One signed permutation
of the *input* axes restores the direction of its sum, which has been
multiplied by \(\sqrt t\). The same input permutation on a pair
preserves both its individual norms and its zero cross-correlation.

For the prescribed sums, remove copies of \(L=\sqrt b\) as before.
Split each remaining half-coordinate magnitude as \(\sqrt t\,u+v\),
where \(0\le v<\sqrt t\). Represent \(u,v\) separately by the greedy
sum. A summand \(q\) for \(u\) supplies the axial block of length
\(q^2\) composed with \(M_t\), so each copy contributes
\(\sqrt t\,q\) with the required axis and sign. The leading copies
of \(L\) use the same rule with \(q=L/\sqrt t\). Each summand for
\(v\) supplies the original square-length block without composition.
Write the leftover filler \(r/2\) as copies of \(b\), followed by a
multiple of \(t\) and a remainder below \(t\). Represent the quotient
and remainder separately, composing the former with \(M_t\).
Use the two transformed columns of a length-\(b/t\) Golay matrix as
the large blocks of length \(b\). All placements from the previous
proof are still available. Splitting each of the five greedy
remainders at most doubles its contribution to the pair count. The
old length bounds hold because each axial length still equals the
square of the magnitude contributed by one copy.

Every block of length at least \(t\) has the common matrix factor.
At \(t=1\) even a reserved unit has the identity factor. The total
length \(U_t\) of the shorter blocks is at most \(10t+6\). Indeed,
on each of four axes, the low remainder \(v\) uses
\(2\sum q^2\le2v^2<2t\) sites. The low filler contributes less than
\(2t\) more, and the parity units use at most six sites.

For two longer blocks of lengths \(d_i,d_j\) starting at \(p_i,p_j\)
in the same plane, their cross-correlation is a translate by
\(p_j-p_i\) of \(t B_i^*(w^t)B_j(w^t)\). Its possible lags modulo
\(m\) therefore lie in
\[
 \left\{p_j-p_i+tk:
       -(d_i/t-1)\le k\le d_j/t-1\right\}.
\]
Let \(E_t\) be the union of these sets for ordered pairs of *distinct*
longer blocks in a common plane, together with zero. Including the
same-block sets as well gives the upper bound \(2Nm/t\) by summing
\((d_i+d_j)/t\) over the ordered pairs. Each autocorrelation of one
block vanishes away from zero. At a lag outside the union, every
remaining summand has at least one endpoint among the \(U_t\) shorter
sites. There are at most \(2U_t\) such directed edges.

**Signs of the large blocks.** Keep the alternating choice of the two
column types inside each run. Within each of the four plane and type
classes independently, assign the signs uniformly subject to having
half positive and half negative. This preserves the zero total of the
large blocks, all orthogonal neighboring pairs, and the grouped support.

For \(s\ne0\), the large blocks alone contribute \(bX_s\), where
\(X_s\) is the sum of \(\epsilon_i\epsilon_j\) over ordered large
blocks of the same plane and type with \(p_j-p_i=s\bmod m\).
Indeed the cross-correlation of identical complementary blocks is
a single coefficient, and mates have zero cross-correlation.
There are at most \(K(K-1)\) lags to consider. At each lag the graph
on starts has at most one incoming and one outgoing edge per vertex.
In a class of size \(h\ge2\), two distinct signs have expected
product \(-1/(h-1)\); its at most \(h\) edges consequently contribute
at most two in absolute expectation. Hence \(|\mathbb E X_s|\le8\).

Interchanging two signs in one class changes at most four directed
edge terms by at most two each. Reveal the balanced permutations one
site at a time. Conditional completions for the two possible signs
at any site can be coupled by a single transposition, giving
martingale differences bounded by eight. Azuma's inequality and the
union bound over the \(K(K-1)\) lags give
\[
 \max_{s\ne0}|X_s|\ll_A\sqrt{K\log K}
\]
with probability at least \(1-K^{-A}\), for every fixed \(A>0\) and
all sufficiently large \(m\). The total length outside the \(K\)
large blocks is at most \(2\sqrt{bm}+6+24b\). At any lag these sites
supply at most twice their number in directed edges. Together with
\(K\asymp m/b\) this proves the uniform bound, on the same samples
that satisfy the deterministic small-error bound and the exact zone.

## Related constructions and exact replay

Zero correlation zones also occur in the sequence-design literature.
For example, Adhikary, Majhi, Liu and Guan construct two binary
sequences with an aperiodic zone at specified odd lengths. The object
here is a cyclic word on four signed axes, with a specified sum and an
invariant union of two supports at every sufficiently large length.
We make no priority claim for the zero-zone technique.
[Adhikary et al., *New Sets of Optimal Odd-length Binary Z-Complementary Pairs*](https://arxiv.org/abs/1909.10204)

From the repository root run `.venv/bin/python -m theory.code.cyclic_zero_correlation_zone`.
The code uses lengths from \(\mathcal G\) and forms the cyclic dot products
directly. It checks the signed coordinate sums and the grouped support
under reflection. At
\(m=3747\) and \(m=3326\) the prescribed sums are \((61,-1,3,4)\)
and \((57,-6,4,-5)\) and both words have \(R(1)=\cdots=R(16)=0\).
Their respective correlations at lag 32 are \(-2620\) and \(-2307\).
The [regression](../tests/test_cyclic_zero_correlation_zone.py) checks the
zone endpoints by rotating the words and also checks all 99 aperiodic
correlations of the \(q=10\) axial block.

For the prescribed-scale check the same test uses \(m=3747\), \(b=16\),
\(t=4\) and balanced signs from seed 941. Eleven sites belong to
shorter blocks. Direct integer dot products vanish through lag 16.
At all 18 lags outside the computed offset set, the terms with both
endpoints in longer blocks sum to zero, and the full correlation has
absolute value at most 22.
