# Lowering a frame denominator by changing both bases

For every sufficiently large \(n=4m\) there are rational squares of Gram
\(nI\) and odd numerators whose exact power-of-three denominator drops
by a factor of three at each of a sequence of simultaneous changes of
the row and column bases. Either change on its own leaves the current
denominator intact. One can make order \(\log n\) such steps while the
final denominator has order \(\sqrt n\). These frames remain at rank
distance four from one fixed even integral square. Exact Hadamard
existence at the prescribed width remains open.

## An orthogonal change on sixteen coordinates

Use quaternion coordinates \(1,i,j,k\). Write \(L(q)\) and \(R(q)\)
for left and right multiplication by \(q\), acting on real columns.
Left and right multiplication commute. For \(P=R(bi+cj+dk)\) with
\(b,c,d\in\{\pm1\}\), we have \(P^{\mathsf T}=-P\) and
\(P^{\mathsf T}P=3I_4\). The diagonal is zero. In every row the
product of the three off-diagonal signs is \(-bcd\), by the
quaternion multiplication table.

Let \(v_0=(3,1,1,1)^{\mathsf T}\), \(u_0=(1,-1,-1,-1)^{\mathsf T}\),
\(V=v_0\otimes I_4\), \(T=u_0\otimes P\), and set
\[
                   H_P=I_{16}-(V-T)(V-T)^{\mathsf T}/12.           \tag{1}
\]
Here \(V^{\mathsf T}T=0\) and \(V^{\mathsf T}V=T^{\mathsf T}T=12I_4\),
so this orthogonal reflection sends \(V\) to \(T\). Each four-square
block of \(H_P\) is a linear combination of \(I_4,P\). Thus \(H_P\)
commutes with \(I_4\otimes L(q)\).

All entries of \(V-T\) are odd. In row \((l,a)\) they are
\((v_0)_l\) in position \(a\) and \(-(u_0)_lP_{ab}\) off the
diagonal. Their product modulo four is independent of the row since
\((v_0)_l(u_0)_l\equiv-1\bmod4\) and the off-diagonal sign products
are constant. The sign representatives of two rows therefore differ
in an even number of coordinates, and their scalar product is zero
modulo four. This proves \(3H_P\) integral. The denominator is
exactly three: an integral orthogonal matrix would only permute
and sign coordinates, which could not send \(V\) to \(T\).

## One simultaneous step

Take integers \(x_1,\ldots,x_4\) satisfying \(\sum x_i^2=m\),
\(t=\sum x_i\equiv m\bmod8\), \(\sqrt{2m}\le t\le2\sqrt m\).
These exist at every sufficiently large order by the [prescribed-sum
four-square argument](odd_denominator_frames.md#a-square-root-denominator-at-every-sufficiently-large-order).
Put \(x=x_1+x_2i+x_3j+x_4k\) and
\[
        E=2I_m\otimes L(x),\qquad G=L(1+i+j+k).
\]
Then \(G\) is a Hadamard matrix of order four, and \(E\) is even
integral with both Grams \(nI\). For an even power \(h=3^{2a}\)
and odd \(v_i\) with \(\sum v_i^2=ht\), start at
\[
             V_0=v\otimes I_4,\qquad
             Y_0=E-V_0GV_0^{\mathsf T}/h .                        \tag{2}
\]
Both Grams equal \(nI\). Indeed \(V_0^{\mathsf T}V_0=htI_4\),
\(GG^{\mathsf T}=4I_4\), and
\(L(x)G^{\mathsf T}+G L(x)^{\mathsf T}=2tI_4\) cancel the cross
terms in the row Gram. Since the matrix is square its column Gram
then follows.

Use groups of four scalar entries \(v_0\) and take any remaining
entries as \(3w_i\) with \(w_i\) odd. Use \(H_P\) on each such group
and the identity at the remaining indices. The resulting \(H\)
commutes with \(E\), and \(HV_0=V_1P\). In the groups the blocks of
\(V_1\) are \((u_0)_l I_4\), and at a remaining index the block is
\(w_iP^{\mathsf T}\), since \(P^{\mathsf T}P=3I_4\). Now \(G\)
is left multiplication, so \(PGP^{\mathsf T}=3G\) and
\[
              HY_0H^{\mathsf T}=E-V_1GV_1^{\mathsf T}/(h/3).      \tag{3}
\]
Every row of \(V_1\) has odd coordinate sum. As \(G\equiv J_4\bmod2\),
all numerators over \(h/3\) are odd. Scalar blocks \(\pm I_4\)
give a submatrix \(\pm G\) of the correction, ensuring the
denominator is exactly \(h/3\).

On either side alone the denominator stays \(h\) when \(9\mid h\).
In fact \(hHE,hEH^{\mathsf T}\) are integral and zero modulo three.
At sites with unit scalars before and after factoring off \(P\),
the one-sided correction contains \(\pm PG\) or \(\pm GP^{\mathsf T}\).
Neither vanishes modulo three since \(G\) is invertible there.
The one-sided corrections themselves are integral before
division by \(h\), by \(HV_0=V_1P\). Orthogonality over
\(\mathbb Z[1/3]\) preserves the characteristic all-one vector
modulo two, hence the one-sided intermediates also have odd numerators.

## Iteration at each sufficiently large order

Let \(s\ge1\) be the required number of steps. Each group now has
\(4^s\) indices with initial scalar vector \(v_0^{\otimes s}\).
Choose the largest multiple \(k\) of \(3^s\) with \(4^sk\le m-3\).
Assume \(k>0\) and set \(b=m-4^sk\), so \(3\le b<3+12^s\).
Use \(k\) such groups and set the remaining \(b\) entries to
\(3^s w_i\). Choose an even power \(h\) of three divisible by
\(9^s\), with
\[
 ht\ge 3^s m+(9^s-3^s)b=12^s k+9^s b .
\]
Then \(N=(ht-12^sk)/9^s\) is integral, at least \(b\), and is
congruent to \(b\) modulo eight. This uses \(12^s\equiv4^s\bmod8\)
and \(h\equiv9^s\equiv1\bmod8\). The integer \(N-b+3\) is positive
and three modulo eight, so the three-square theorem represents it as
a sum of three odd squares. Together with \(b-3\) ones this supplies
the \(w_i\) with the required norm in (2).

At step \(j\), act on tensor coordinate \(j\) of each group by
\(H_{P_j}\), using the identity on the \(b\) remaining indices.
The three signs defining \(P_j\) can be chosen independently at
each step. After factoring the common \(P_j\) on the right, the
scalar tensor in a group has its \(j\)th factor replaced by \(u_0\);
the other factors are untouched. On a remaining index a block \(3M\)
becomes \(MP_j^{\mathsf T}\), since \(3M=MP_j^{\mathsf T}P_j\).
After \(j\) steps the blocks on these indices are consequently
\(3^{s-j}w_iP_1^{\mathsf T}\cdots P_j^{\mathsf T}\). Every row
there still has odd sum. At this point
\[
                  Y_j=E-V_j G V_j^{\mathsf T}/(h/3^j).
\]
A group always has scalar blocks \(\pm I_4\), including a site with
unit scalars before and after a step (choose an entry of magnitude
one from every factor). The argument for (3) proves that at every
step the joint denominator decreases by exactly three, and that each
unilateral denominator is unchanged.

These changes can be noncommuting. The coefficient of \(P\) in the
\((l,r)\) block of (1) is proportional to
\((v_0)_l(u_0)_r-(u_0)_l(v_0)_r\), nonzero for \(l=1,r=2\).
For two different tensor axes the scalar coefficient matrices commute,
so the commutator of the two changes is the tensor product of these
two nonzero coefficient matrices with \([P_j,P_{j'}]\), up to
reordering coordinates and identity factors. The quaternions
\(i+j+k\) and \(i+j-k\) have nonzero commutator.

For fixed \(0<\epsilon<1\) and \(1\le s\le(1-\epsilon)\log_{36}m\)
we have \(k>0\), \((3^s-1)b=O(36^s)=o(m)\) and \(3^s=o(\sqrt m)\).
For large \(m\) the least even three-power satisfying the size bound
is automatically divisible by \(9^s\), since \(h\ge3^s m/t\).
Thus the endpoint \(H=h/3^s\) satisfies
\[
        \frac{m+(3^s-1)b}{t}\ \le H
                 <9\,\frac{m+(3^s-1)b}{t}.
\]
In particular it has order \(\sqrt n\) even when the number of
consecutive decreases grows proportionally to \(\log n\).

## Comparison at a fixed even source

Take \(m=(4\cdot3^{2j-2}+1)^2\) as \(j\to\infty\). This odd
sequence admits \(t=2\sqrt m-O(1)\) by the prescribed-sum lemma.
Then \(m/t\sim2\cdot3^{2j-2}\). The least even power of three
at least \(m/t\) in the earlier construction is \(h=3^{2j}\).
With \(s=1\) the number \(b\) is bounded and \(ht/m\to9/2\),
so this same \(h\) meets \(ht\ge3m+6b\) and also \(ht<9m\).
The joint move with this even base \(E\) reaches \(3^{2j-1}\).
The [rank-four lower bound](odd_denominator_frames.md#a-square-root-denominator-at-every-sufficiently-large-order)
is \(H\ge\sqrt n/4=\sqrt m/2\), since \(H(Y-E)\) has \(n^2\)
odd entries, rank four and operator norm at most \(2H\sqrt n\).
Here \(3^{2j-1}\) is the smallest three-power passing that bound.

This comparison fixes \(x,E,t\). If one may choose a new even
source and \(m\) is odd, an earlier direct construction already
allows any odd denominator \(H\ge\sqrt m/2+C\) with a sufficiently
large absolute \(C\). Indeed take \(t<2\sqrt m\) close to that
endpoint with \(t\equiv H^{-1}m\bmod8\). The number \(4m-t^2\)
is three modulo eight, giving four squared coordinates of sum \(t\)
by the Walsh argument. Then \(Ht\ge m\) and \(Ht\equiv m\bmod8\)
give the odd vector. The new conclusion concerns the explicit
sequence on the same orbit, including phases for which the individual
left and right changes both fail. It gives no smaller unrestricted
height. [Adjustable source and denominator](two_sided_paley_panel.md#constructing-an-odd-residual-matrix-of-the-prescribed-norm)

The [integer replay](../tests/test_ternary_frame_descent.py) checks the
local changes, noncommutation, both Gram identities and the denominators.

## A descending path far from every integral square

A second choice in (1) lets the denominator in the transported even
base grow while that of the desired odd frame decreases. Keep the
tensor groups, the padding and (2), and use the same **left**
multiplication \(P=L(i+j+k)\) on every tensor axis. Formula (1) still
holds: this \(P\) is skew of norm multiplier three, has zero diagonal
and the same product of off-diagonal entries in every row. It commutes
with \(G=L(1+i+j+k)\), so \(PGP^{\mathsf T}=3G\) and the formulas for
\(V_j\) still hold. Write \(E_j\) for the conjugate of \(E\) after
\(j\) steps. We now have \(Y_j=E_j-V_jGV_j^{\mathsf T}/(h/3^j)\).

Suppose \(c=x_2+x_3+x_4\not\equiv0\bmod3\). At every sufficiently
large odd \(m\) we may meet this requirement. Choose the odd
\(t<2\sqrt m\) within a bounded distance of \(2\sqrt m\) with
\(t\equiv m\bmod8\) and \(t^2\not\equiv m\bmod3\), by the Chinese
remainder theorem. The three-square argument for \(4m-t^2\equiv3\bmod8\)
still gives \(x\) of sum \(t\). Some permutation has \(c\ne0\bmod3\),
since otherwise every \(x_i\equiv t\bmod3\) and hence \(m\equiv t^2\).
When \(m\equiv2\bmod3\), for either parity of \(m\), the original
choice of \(t\) already satisfies \(t^2\ne m\bmod3\).

Put \(p=i+j+k\). Decompose \(x=x_\parallel+x_\perp\) with
\(x_\parallel=x_1+(c/3)p\). The first summand commutes with \(p\);
the second anticommutes because their imaginary vectors are perpendicular.
In each active group one has
\[
 E_j=2\left[I_{4^s}\otimes L(x_\parallel)+
     T^{\otimes j}\otimes I_{4^{s-j}}\otimes L(x_\perp)\right],
 \qquad
 T=\operatorname{diag}\bigl(-1,\ I_3-\tfrac23 J_3\bigr).          \tag{4}
\]
Indeed left multiplication by \(x_\perp\) interchanges \(H_P\) and
\(H_{-P}\) when moved across the reflection. Their reflection spaces
are orthogonal: \((V-T_0)^{\mathsf T}(V+T_0)=0\) for
\(T_0=u_0\otimes P\). Their product is consequently
\[
 H_PH_{-P}=[I_4-v_0v_0^{\mathsf T}/6-u_0u_0^{\mathsf T}/2]\otimes I_4
           =T\otimes I_4.
\]
This proves (4) successively, since the previous scalar tensor factors
commute with the next reflection.

Equation (4) gives exact denominator \(3^{j+1}\) for \(E_j\) when
\(j\ge1\). Both \(3T\) and \(L(3x_\perp)\) are nonzero modulo three,
while its first summand multiplied by \(3^{j+1}\) vanishes there.
The ungrouped coordinates of \(E\) never change. In the growing range
above, \(h/3^s\) divided by \(3^{s+1}\) tends to infinity uniformly.
Hence \(E_j\) multiplied by the current denominator is even integral
and zero modulo three. The same holds for either unilateral change of
\(E_{j-1}\) multiplied by the incoming denominator: the changed base
has denominator at most \(3^{j+1}\). The earlier modular checks
therefore prove exact joint and unilateral heights for this path too.

For every integral square \(F\), the endpoint satisfies
\[
 \operatorname{rank}_{\mathbb R}(Y_s-F)
   \ \ge\ 2k\left(4^s-\binom{2s}{s}-\binom{2s}{s-1}\right)-4 .   \tag{5}
\]
Restrict to all the active groups. By (4), \(3(E_s-F)\) on that
submatrix is a direct sum of \(k\) copies of
\(2T^{\otimes s}\otimes L(3x_\perp)\) plus an integral matrix.
Adding an integral matrix does not alter the image of the source
\(\mathbb Z_3\)-lattice in the quotient of the target space by its
\(\mathbb Z_3\)-lattice. Smith normal form identifies the minimum
number of generators of this image with the number of negative
elementary exponents, which is at most the rational rank.

The elementary exponents of \(T\) at three are \(-1,0,0,1\).
Indeed \(3T\) has rank one modulo three and \(T^{-1}=T\) gives
reciprocal exponents. On the tensor power the exponents add, with
multiplicities recorded by
\((z^{-1}+2+z)^s=z^{-s}(1+z)^{2s}\). Also \(y=3x_\perp\) has norm
\[
       N(y)=3\bigl(3(x_2^2+x_3^2+x_4^2)-c^2\bigr)
\]
of valuation one. Modulo three \(L(y)=-cL(i+j+k)\) has rank two:
its square vanishes and its upper-left two-square minor is nonzero.
Its determinant \(N(y)^2\) has valuation two. Hence its four
elementary exponents are \(0,0,1,1\). A group contributes twice the
number of exponents of \(T^{\otimes s}\) below zero plus twice
the number below \(-1\). This is
\(2(4^s-\binom{2s}{s}-\binom{2s}{s-1})\). Subtracting the rank
four of \(Y_s-E_s\) proves (5).

If \(s\to\infty\) in the given range then
\(4^sk=m-b=(1-o(1))m\) and (5) is \((1/2-o(1))n\).
Thus this descending path can leave a neighborhood of every integral
square even when distance is measured by a positive fraction of the
rank. Its final height still has the square-root scale: \(E_s\) is
even at two and its denominator divides the final height, so the same
Frobenius argument applies.
