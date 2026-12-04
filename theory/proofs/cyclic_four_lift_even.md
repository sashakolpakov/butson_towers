# Three signed coordinate words at lengths \(4t+1\)

**Theorem.** Let \(t\ge4096\) and \(m=4t+1\). There is a word
\(F:C_m\to\{\pm e_1,\pm e_2,\pm e_3\}\) on three orthogonal unit vectors with
\[
 R(s)=\sum_{j\in C_m}F(j)\cdot F(j+s)\equiv0\pmod4
 \quad(s\ne0),\qquad \left\|\sum_j F(j)\right\|^2=m .
\]
In fact we can prescribe the three coordinate sums up to signs and permutation
to be any integers whose squares sum to \(m\). A fourth coordinate may
be set identically to zero. The [odd block length construction](cyclic_four_lift.md)
covers all sufficiently large \(m\equiv3\pmod4\). For a Hadamard matrix of
order \(4m\), the periodic T-matrix construction requires the integer
equalities \(R(s)=0\) at every nonzero lag.

## Two blocks and their reflection bits

Put \(h=2t\). Place two consecutive blocks on \(C_m\). The first, \(A\),
has length \(h\) and uses axis \(e_1\). The second, \(B\), has length
\(h+1\) and uses \(e_2,e_3\). Its endpoints are \(B_0=+e_2\) and
\(B_h=+e_3\). The interior colours are symmetric under \(j\mapsto h-j\).
Let \(P_j\) be the indicator of colour \(e_3\) for \(1\le j<h\) and put
\(P_0=0\). Our choices have \(P_t=0\). Let \(\rho_j\) record whether the
two signs at \(j,h-j\) differ, with \(\rho_0=\rho_t=0\). Call a reflected
pair *aligned* when its two signs agree. Its common orientation can change
its coordinate sum by four.

Write \(C_A(s),C_B(s)\) for the aperiodic correlations (sums over pairs
within the block at positive displacement \(s\)). For \(1\le s\le h\),
\(R(s)=C_A(s)+C_B(s)\). Cross-block pairs have orthogonal axes, and
\(m-s>h\) exceeds every internal displacement. At \(s=h\) the only pair
consists of the two distinct-colour endpoints. Also \(R(-s)=R(s)\).

For \(0<s<h\), the parity of \(C_B(s)\) is \(h-s\). Among the \(h-1-s\)
interior pairs, reflection puts mismatches in pairs, since a fixed pair
of the reflection has the same colour at both ends. Of the two remaining
pairs, exactly one has matching colours. We shall arrange that
\[
                   C_B(s)+C_B(h-s)\equiv h\pmod4
                   \quad(0<s<h).                                      \tag{1}
\]
Consequently the bits
\[
 S(0)=S(h)=0,\qquad S(s)=\tfrac12\bigl(h-s+C_B(s)\bigr)\bmod2
                    \quad(0<s<h)
\]
satisfy \(S(s)=S(h-s)\), since \(h\) is even. Number the entries of
\(A\) from zero and write \(A_j=(-1)^{a_j}e_1\). Prescribe
\[
 a_j+a_{h-1-j}=S(j+1)+S(j)\pmod2\qquad(0\le j<t).
\]
The prescribed bits on the other half agree by reflection. Expanding
\((-1)^{a_i+a_{i+s}}\) modulo four shows that
\(C_A(s)\equiv h-s-2\sum_{j<s}(a_j+a_{h-1-j})\pmod4\).
In the two shifted sums of sign bits, the full word occurs twice
and the prefix and suffix once, modulo two. The prefix sum of the
reflection bits telescopes to \(S(s)\). Thus (1) gives every lag congruence.

## The equation for the longer block

Fold the two endpoints of \(B\) onto position zero of \(C_h\), putting
\(v_0=e_2+e_3\) and \(v_j=B_j\) elsewhere. Its cyclic correlation at
\(0<s<h\) equals the left side of (1), since the original displacements
are \(s\) and \(s-h\). In the group ring write \(J=\sum_{j\in C_h}\delta_j\)
and \(\delta=\delta_0\). Multiplication is cyclic convolution, \(^*\) is
reflection about zero, and \(\odot\) denotes entrywise multiplication.
The two coordinate supports of \(v\) are \(J-P\) and \(P+\delta\), both symmetric.

With all signs positive their total Gram polynomial is
\((J-P)^2+(P+\delta)^2=hJ+\delta+2(P^2+P-|P|J)\), where \(|P|\) is
the weight of \(P\). Reversing signs at the indicator \(U\) on support
\(D=D^*\) adds \(-2D(U+U^*)\) modulo four. The reflected sign differences
on the two coordinates are \(\rho+P\odot\rho\) and \(P\odot\rho\) modulo
two. Both have even weight, since they consist of reflected pairs that
omit \(0,t\). The signed Gram polynomial is therefore
\[
 hJ+\delta+2\bigl(P^2+P-|P|J+P\rho+P\odot\rho\bigr)\pmod4 .
\]
It suffices to solve
\[
      P\rho+P\odot\rho=P^2+P+|P|J\qquad\text{in }\mathbb F_2[C_h].       \tag{2}
\]
Only the relative signs within each reflected pair occur in (2).

**Odd \(t\).** Let \(H\) be the even residues in \(C_{2t}\), a subgroup of
odd order \(t\). Take \(P=\delta+J_H\) and \(\rho=0\), where \(J_H\) is its
indicator. Doubling permutes \(H\), so \(P^2=P\) in characteristic two.
The weight \(t-1\) is even and \(P_0=P_t=0\). Equation (2) holds. Each
colour has exactly \((t-1)/2\) aligned interior pairs.

**Even \(t\).** On \(C_t\) define \(p\) to be the indicator of the odd
residues with the following positions removed,
\[
 \mathcal D=\{\pm(6j+3)\bmod t : j\ge0,\ 6j+3<t/4\}.
\]
Let \(P\) be its period-\(t\) repetition in \(C_{2t}\). Then \(P_0=P_t=0\),
\(|P|\) is even and \(P^2=0\) in characteristic two. Set
\(w_i=p_{i-2}+p_{i+2}\) on \(C_t\). It vanishes off the support of \(p\).
Indeed an even residue has two even neighbours, and each removed odd
residue has both neighbours occupied. Removed positions have circular
separation at least six, so their two neighbours at distance two are
all distinct and each has \(w_i=1\).

On the support of \(P\), set \(K_s=w_{s\bmod t}\). On its complement
set \(K_s=1\) at \(s=\pm2\pmod{2t}\) and zero elsewhere. Then \(K\) is
symmetric and \(K_0=K_t=0\). Folding \(K\) to \(C_t\) by adding its two
period halves leaves just \(\delta_2+\delta_{-2}\). Convolution with the
periodic \(P\) therefore gives \((PK)_s=w_{s\bmod t}\) everywhere.
This also equals \((P\odot K)_s\). Thus \(\rho=P+K\) solves (2).

There are at least \(t/24-1\) positive integers \(6j+3<t/4\).
Each removed position on \(C_t\) contributes two occupied neighbours
where \(w_i=1\). Above each neighbour both positions in \(C_{2t}\) have
\(P_s=K_s=1\) and \(\rho_s=0\). Accounting for the reflected pairing,
we obtain at least \(t/6-4\) aligned pairs on colour \(e_3\). The even
positions outside \(0,t,2,-2\) supply at least \(t/2-2\) aligned pairs
on colour \(e_2\).

## Setting the three sums

Put \(L=\lceil\sqrt m\rceil\). In both constructions each colour has
at least \(t/7\ge3L+2\) aligned pairs for \(t\ge4096\), and \(L<t\).
Reversing both signs of a pair \(j,h-j\) changes \(S(j)\) and \(S(h-j)\)
and leaves every other \(S(s)\) fixed. To see this, consider an interior
edge at displacement \(s\) with exactly one end in the flipped pair.
Its reflection is a distinct edge meeting the pair once, with the same
colour-match indicator. Their changes add to a multiple of four.
An edge joining the two flipped sites keeps its sign product. The two
endpoint edges matter only at lags \(j,h-j\), and exactly one matches
at each of these lags. Its contribution changes by two modulo four.
Likewise, changing the sign at the central singleton changes only \(S(t)\).

Orient pairs \(j,h-j\) for \(1\le j\le L\) so that \(S(1)=\cdots=S(L)=0\).
This reserves at most \(L\) aligned pairs of either colour and forces the
first \(L\) reflected pairs of \(A\) to be aligned. All subsequent
choices of \(B\) signs leave these first \(L\) bits fixed.

Every \(m\equiv1\pmod4\) is a sum of three squares, and exactly one of the
three roots is odd. Write \(m=x^2+y^2+z^2\), with \(x,y\) even and
\(z\) odd. [Gauss–Legendre three-square theorem](https://doi.org/10.1007/978-3-030-56694-4_14)

The \(e_3\) coordinate has the singleton \(+1\) at \(h\). The \(e_2\)
coordinate has \(+1\) at zero and a free sign at \(t\). In a colour with
\(N\) aligned pairs, the total contribution of those pairs is always
\(2N\pmod4\). Oppositely signed pairs contribute zero. Choose the sign
of \(z\) so the odd residue agrees on \(e_3\). Choose the centre sign
so the even residue agrees with \(y\) on \(e_2\). If \(k\le L\) aligned
pairs in a colour were reserved, the magnitude still required is at
most \(\sqrt m+2k+2\). The remaining \(N-k\) pairs attain every value
in their residue class from \(-2(N-k)\) to \(2(N-k)\), which contains
this target since \(N\ge3L+2\).

The \(B\) sums now equal \(y,z\). Choose any signing of \(A\) with the
prescribed reflection bits, and call its sum \(b\). The lag congruences give
\[
 b^2+y^2+z^2=m+2\sum_{s=1}^{h} R(s)\equiv m\pmod8.
\]
Thus \(b^2\equiv x^2\pmod8\). For even integers this determines the
residue modulo four, so \(b\equiv x\pmod4\). There are at least \(L\)
aligned pairs in \(A\), and \(|x|\le\sqrt m\). Choosing their common
signs realizes \(x\) without changing the reflection bits. This proves
both assertions.
