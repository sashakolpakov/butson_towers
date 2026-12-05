# Can a fixed-width packet be reduced to four channels?

A packet of width 32 can give an ordinary Hadamard matrix of order
\(32m\), yet have no constant four-channel binary quotient at its own
period \(m\). This occurs for the unbounded odd lengths
\[
                           m=2^{r+2}+3,\qquad r\ge1 .
\]
At every sufficiently large prescribed length \(m\) there is a packet
for which this descent to order \(4m\) fails, even when the four
retained directions vary independently at every position on each
axis. Its width still satisfies the bound from the short-interval
theorem. The obstruction concerns compression with the inherited
Gram scale. It leaves open other packets at the same length and
transformations that mix different positions.

## What a constant quotient must preserve

Write \(V(z)=\sum_i V_i z^i\) for a packet of width \(k\) and length
\(m\), so \(V^*V=2mI\). A constant four-channel quotient uses real
\(k\)-by-4 matrices \(L,R\) with orthonormal columns and four-by-four
coefficient matrices \(S_i\) satisfying
\[
                         V_i R=\lambda L S_i \qquad(0\le i<m).
\]
For a width-four packet at the same length, \(\lambda=1\).
For the Walsh-spread sign coefficients, replace \(V_i\) by the spread
coefficients and take \(\lambda^2=k/4\) to obtain the Gram scale of a
sign matrix of order \(4m\).

These intertwining identities are also necessary if one starts by
projecting, sets \(S_i=\lambda^{-1}L^TV_iR\), and asks only for the
target cyclic Gram at the inherited scale. Indeed, equality of the
zero-shift column Grams forces
\[
          \sum_i R^TV_i^T(I-LL^T)V_iR=0.
\]
Each term is positive semidefinite, so \((I-LL^T)V_iR=0\) separately.
Conversely an intertwiner inherits the polynomial column Gram by
multiplication. To produce an ordinary sign endpoint one must also
check the alphabet, directly for the spread coefficients or by checking
the two-colour support of a width-four packet and spreading it.

There is a particularly simple test for signed fibres. Every block
\(V_i[c,d]\) between one input colour \(d\) and one output colour \(c\)
is a signed permutation of \(k/2\) labels. At each of the four colour
vertices choose two disjoint equal-sized fibres covering its labels,
with a sign on each label. Their normalized signed indicator vectors
form a frame with two columns. A quotient preserving these fibres
exists exactly when each signed permutation carries its source frame to
its target frame up to permutation and column signs. One may choose
the frame at a single vertex and transport it along a spanning tree of
the connected bipartite colour graph. It then suffices to test the
remaining edges, or equivalently to test that every induced loop
preserves that frame up to signed permutation. This criterion is exact
because a signed permutation preserves all vector norms and can map
one full signed indicator into the span of two target indicators only
by mapping it onto one of them. The four quotient blocks are then signed
two-by-two permutations, as required by the packet support condition.

## A rational obstruction that also tests real embeddings

The full coefficient identity reads \(V(z)R=\lambda L S(z)\).
It gives \(S^*S=(2m/\lambda^2)I\), and hence
\(V^*L=\lambda R S^*\) by inversion over \(\mathbb R(z)\).
For every pair of taps,
\[
                        V_j^T V_i R=\lambda^2 R S_j^T S_i .       \tag{1}
\]
Suppose the proposed \(S_i\) are rational and \(\lambda^2\) is rational.
The simultaneous equations (1) are rational linear equations in the
entries of \(R\). If they have a real solution of rank four, they have a
rational solution of rank four. Indeed a rational basis spans their
real solution space, and some four-row minor stays nonzero in a
neighbourhood of the given solution. Thus the relative taps
\(V_j^TV_i\) must preserve a four-dimensional rational subspace.
This necessary condition also covers irrational choices of Walsh or
orthonormal bases when the proposed quotient coefficients are binary.

Take \(O_r\) to be the repository's binary Golay packet of length
\(2^r\), and let \(U\) be the length-one packet of width two. Apply
twice the ordinary wrap operation with the preceding packet as exterior
and \(U\) as centre. Write
\[
                  P_r=\operatorname{wrap}(
                        \operatorname{wrap}(O_r,U),U).
\]
Its width is 32 and its length is \(4\cdot2^r+3\). Start with \(r=1\)
and label the eleven taps of \(P_1\) by \(V_0,\ldots,V_{10}\).
The central tap satisfies \(V_5^T V_5=2I\). Set
\[
        A_i=V_5^T V_i,\qquad T=\sum_{i=0}^{10}(i+1)A_i+A_0A_7 .
\]
Modulo 13 the characteristic polynomial of \(T\) is \(f^2\), where
\[
\begin{aligned}
 f(x)={}&x^{16}+3x^{15}+10x^{14}+12x^{13}+12x^{12}+3x^{11}
          +5x^{10}+9x^9\\
        &+7x^7+5x^6+12x^5+9x^4+2x^3+11x^2+8x+4 .
\end{aligned}
\]
Here \(f\) is irreducible in \(\mathbb F_{13}[x]\) and \(f(T)=0\)
modulo 13, so \(f\) is also the minimal polynomial there. The replay
checks the characteristic polynomial by integer arithmetic, tests
irreducibility over the finite field and evaluates \(f(T)\) by Horner's
rule. Independently, modular polynomial powering gives
\(x^{13^{16}}=x\bmod f\) and \(\gcd(f,x^{13^8}-x)=1\). These two checks
suffice for irreducibility because 2 is the only prime dividing 16. If \(T\) had a rational invariant four-plane, its monic integer
characteristic polynomial would have a monic rational factor of degree
four. By Gauss's lemma that factor and its monic cofactor would have
integer coefficients. Reduction modulo 13 would retain their degrees,
contradicting the factorization. The same reasoning excludes every
dimension strictly between 0 and 32 except 16.
[Exact polynomial and coefficient replay](../tests/test_packet_fibre_obstruction.py)

## Why the eleven taps persist

The Golay doubling used here sends the words \((a,b)\) to
\((a\Vert b,(-a)\Vert b)\), starting from the pair \((1,1)\) of
one-letter words. For every \(r\ge1\) the first signs of the two words
are \((1,-1)\) and the last signs are \((1,1)\). The Golay tap at \(i\)
has rows \((a_i,b_i)\) and \((-b_{2^r-1-i},a_{2^r-1-i})\).
Thus the two taps of \(O_1\) occur at the first and last positions of
every \(O_r\), in the same order and with the same signs.

More generally suppose the taps of an exterior packet of length \(a\)
occur in one of length \(A\) at positions \(p_i\) with
\(p_{a-1-i}=A-1-p_i\), with the same colouring and width. After wrapping
each exterior around the same singleton, the old positions correspond,
in order, to
\[
                (p_i)_{0\le i<a},\quad A,\quad
                (A+1+p_i)_{0\le i<a}.
\]
The two outer parts of a wrap use the same constant colour projections
on the indicated taps. Its lower blocks use their transposed reversals,
which agree by the mirror identity. The singleton middle tap also agrees.
The new position list again respects reversal. Applying this observation
twice embeds the eleven taps, including the centre, in every \(P_r\).
Equation (1) on them gives the same contradiction at every stated length.

Finally, for the Walsh spreading matrix \(D\) on the two colours,
\(D^TD=16I\) and \(D\) and \(D^{-1}\) are rational. The relative taps
of \(V_iD\) are \(16D^{-1}V_j^TV_iD\). A rational invariant subspace
for these spread taps would therefore give one for the original relative
taps, completing the assertion for ordinary sign coefficients.

## Allowing the four directions to vary with position

Consider the cyclic matrix with block \(B_{x-y}\) at position
\((x,y)\) for \(x,y\in\mathbb Z/m\mathbb Z\). Assume the blocks are
rational and the full matrix has Gram \(gI\). Allow real orthonormal
four-frames \(L_x,R_y\) to depend on the row and column positions
independently. Suppose its projection gives rational blocks
\(S_{xy}=L_x^TB_{x-y}R_y/\lambda\), where \(\lambda>0\),
\(\lambda^2\) is rational and the full square \(S\) has Gram
\((g/\lambda^2)I\). No cyclic symmetry of \(S\) is required. For the
spread width-32 donor, \(g=32m\) and an ordinary sign endpoint at
order \(4m\) requires \(\lambda^2=8\).

There is an exact linear test once \(S\) is specified. Take rational
unknowns \(U_y,T_x\) of size \(k\)-by-4 and require
\[
 B_{x-y}U_y=T_x S_{xy},\qquad
 B_{x-y}^{T}T_x=\lambda^2 U_y S_{xy}^{T}.                         \tag{2}
\]
The projection exists exactly when (2) has a solution with all
\(U_y,T_x\) of rank four. To see necessity, place the frames in block
diagonal matrices on the two axes. Equality of the full Gram leaves
zero squared norm outside the left frame. The transposed Gram gives
the same identity for the right frame. Reading these two identities
block by block gives (2) with \(U_y=R_y,T_x=\lambda L_x\). A rational
solution with all these ranks exists by the density argument above.

Conversely let \(A=U_y^TU_y\) and \(C=T_x^TT_x\) at a given pair of
positions. Equation (2) implies \(CS_{xy}=\lambda^2 S_{xy}A\).
Diagonalizing these positive definite forms gives
\(S_{xy}A^{-1/2}=\lambda C^{-1/2}S_{xy}\). Thus the orthonormal
frames \(R_y=U_y A^{-1/2}\) and \(L_x=T_x C^{-1/2}\) give the
required projection at every pair of positions.

Two consecutive proportional blocks can enforce agreement between
neighbouring positions. Set
\[
                 Q_y=U_yU_y^T,\qquad P_x=T_xT_x^T/\lambda^2 .
\]
Then \(B_i Q_y=P_{y+i} B_i\) by (2). If \(B_{i+1}=\pm B_i\),
subtracting the two equations gives
\((P_{x+1}-P_x)B_i=0\) for every \(x\). When the images of these
repeated blocks span the donor channel space, all \(P_x\) coincide.
An invertible block then makes all \(Q_y\) coincide too. Transposing
the same relation shows that every \(B_j^TB_i\) commutes with the
common \(Q\). Its image is a rational four-plane by our choice of
solution in (2).

For the double wrap \(P_2\) of length 19, take the eight indices
\[
                 I=(0,2,5,7,10,12,15,17).
\]
In this order the signs in \(V_{i+1}=\pm V_i\) are
\((+,-,-,+,+,-,-,+)\). Direct multiplication gives
\(\sum_{i\in I}V_i V_i^T=16I_{32}\), so their images span. These
same eight adjacent pairs occur in \(P_r\) for every \(r\ge2\).
Indeed the first two and last two taps of \(O_2\) recur at the ends
of every \(O_r\). From length four onwards the Golay recurrence fixes
the first two and last two signs of each input word. The two
applications of the mirror-position formula above retain the adjacency
of each of these endpoint pairs. The central block stays invertible.
Spreading the coefficients on the right by \(D\) preserves their
column images, proportionality and the invertibility of the centre.
In both versions a rational output would give the rational invariant
four-plane already excluded by the degree-16 polynomial. This rules
out a sign endpoint at order \(4m\) by position-dependent compression
of these donors for all \(r\ge2\).

## Putting the obstruction at any prescribed length

An odd length \(m\ge21\) can be written \(2a+19\). Wrap any packet of
length \(a\) and width \(k\) around the length-19 packet just analyzed.
In the middle of the resulting polynomial, the tap at \(a+i\) is
\[
  B_{a+i}=
  \begin{pmatrix}0&I_k\otimes V_i\\-I_k\otimes V_{18-i}^T&0\end{pmatrix}.
\]
The eight signs for the adjacent pairs agree with their signs in
reverse order. Both \(\sum_{i\in I}V_iV_i^T\) and
\(\sum_{i\in I}V_i^TV_i\) equal \(16I_{32}\), and \(i\mapsto 17-i\)
permutes \(I\). Thus the eight consecutive pairs in the wrapped
middle have the same proportionalities and span the output channel
space. The central tap is still invertible. Equation (2) would
give a rational invariant four-plane for all relative middle taps.

Those products are block diagonal. On individual copies they act as
the right products \(V_j^TV_i\) or the left products \(V_{18-j}V_{18-i}^T\).
A nonzero invariant plane projects nontrivially onto at least one
copy, giving an invariant subspace of at most its original dimension.
The degree-16 calculation excludes rational dimensions 1 through 15
for the right products, since the length-19 packet contains the
eleven original taps. The left products have the same exclusion.
Indeed, for the invertible central tap \(C_0\), the product
\((C_0V_j^T)(V_iC_0^T)\) belongs to the algebra generated by the
left products. Conjugating back with \(C_0\), using \(C_0^TC_0=2I\),
gives every right product up to scale. This settles odd \(m\).

For even \(m\ge40\) use a middle packet of length 38. Multiply the
length-19 packet by a singleton of width 32 with tap \(C\), so
\(CC^T=C^TC=2I\). For the two complementary colour projections
\(D_0,D_1\), the resulting taps are
\[
       T_{2i+\delta}=V_iD_\delta C,\qquad
       T_{2i}+T_{2i+1}=V_iC .
\]
For \(i\in I\) and both values of \(\delta\), the duplicate occurs
two positions later, with the original sign. Their range Grams sum
to \(32I_{32}\) on each axis. On the output axis sum over \(\delta\)
using \(CC^T=2I\). On the input axis sum over \(i\) using
\(\sum_{i\in I}V_i^TV_i=16I_{32}\). Reversal sends the pair
starting at \(2i+\delta\) to the pair starting at
\(2(17-i)+1-\delta\), with the same sign.

Wrap any exterior of length \((m-38)/2\) around this middle.
The range sums on both axes remain nonsingular by the block formula.
Equation (2) gives \(P_{x+2}=P_x\). Its transpose gives \(Q_{y+2}=Q_y\)
by the input range sum. Adding two consecutive equations yields
\[
           B_i (Q_0+Q_1)=(P_0+P_1)B_i .
\]
Consequently \(Q_0+Q_1\) commutes with every \(B_j^TB_i\). Its image
is rational and has dimension between 4 and 8 by positivity. It
projects onto a nonzero invariant subspace for one of the two middle
product algebras. The right algebra contains every \((V_jC)^T(V_iC)\)
and the left algebra every \((V_jC)(V_iC)^T\), by summing the split
taps. These give the two original algebras up to rational conjugation
and nonzero scalars. Both exclude all the required dimensions.

Right Walsh spreading preserves proportional pairs and output images,
takes spanning input images to spanning input images, and conjugates
the relative products up to a common scalar. Choosing the exterior
by the [exact-length theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex) gives
a donor width with logarithm \(O(3^{\log^*m})\) in both constructions.
Thus knowing this width bound alone cannot justify a descent of an
individual donor to order \(4m\).

From the repository root, the finite replay command is
`PYTHONPATH=src:. .venv/bin/python -m pytest -q theory/tests/test_packet_fibre_obstruction.py`.

## The period eleven

For \(P_1\), write \(A_i=V_5^T V_i\) as above. In (2) take the
output position \(x=y+i\), so that the central block also connects
\(x\) to the input position \(y'=y+i-5\). The two identities give
\[
            A_i U_y=\lambda^2 U_{y'} S_{x y'}^T S_{xy}.
\]
Thus \(A_i\) carries the four-plane at \(y\) into the four-plane at
\(y+i-5\), with a rational matrix in their chosen frames. Every
triple product \(A_iA_jA_k\) with \(i+j+k=15\) returns to the
starting position. The output blocks may vary with both positions.

Let \(T\) be the sum of the six triple products indexed by
\[
 (4,8,3),\quad(8,1,6),\quad(6,2,7),\quad
 (2,9,4),\quad(0,9,6),\quad(9,6,0).
\]
Their indices all sum to 15. Modulo three the characteristic
polynomial of \(T\) is \((fg)^2\), where
\[
\begin{aligned}
 f(x)&=x^8+2x^6+x^5+2x^4+x^3+2x+1,\\
 g(x)&=x^8+2x^6+2x^5+2x^4+2x^3+x+1 .
\end{aligned}
\]
The two factors are distinct and irreducible. For each of \(f,g\),
modular powering gives \(x^{3^8}\equiv x\) and the gcd with
\(x^{3^4}-x\) is one. The [regression test](../tests/test_packet_fibre_obstruction.py)
also computes the integer characteristic polynomial from the donor taps
and checks its reduction.

At each starting position, a rank-four solution of (2) would therefore
give \(T U_y=U_y C_y\) with \(C_y\) a rational four-by-four matrix.
Its characteristic polynomial would divide that of \(T\). By Gauss's
lemma this would leave a factor of degree four after reduction modulo
three, contradicting the two octic factors. For the spread donor each
relative tap is \(16D^{-1}A_iD\), so the sum of the six products is
\(16^3D^{-1}TD\) and the same contradiction follows. This proves the
position-dependent obstruction also at \(m=11\).

## Four complementary sign words from one row

There is a weaker way to obtain order \(4m\). From a single row of a
width-\(k\), length-\(m\) packet, seek four sign words with zero sum
of periodic autocorrelations at every nonzero displacement. Their
circulants give order \(4m\) by the Goethals–Seidel array. The other
rows of the packet impose no conditions on this construction.
[Array and Gram identity](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

At site \(t\) the chosen row has one signed label
\((s_c(t),p_c(t))\) in each colour \(c=0,1\). Give each label \(v\)
an arbitrary pair of signs
\[
               b_v=(x_v,(-1)^{h_v}x_v),\qquad x_v\in\{\pm1\}, h_v\in\{0,1\}.
\]
The output at \(t\) consists of the two pairs \(s_c(t)b_{p_c(t)}\).
Take one representative \(\ell\) of each nonzero displacement up to
sign in \(C_m\). For an unordered pair \(e=\{v,w\}\) of distinct labels
of the same colour, let \(W_e(\ell)\) be the sum of \(s_c(t)s_c(t+\ell)\)
over transitions with this unordered label pair, in either orientation.
Then the requested order follows from this row and this rule exactly
when there are signs and bits as above with
\[
      \sum_{e=\{v,w\}:\ h_v=h_w} x_vx_w W_e=0 .                 \tag{3}
\]
Indeed, equal-label transitions contribute twice the original row's
scalar periodic correlation, zero by the packet row Gram. Distinct
labels contribute \(s_c(t)s_c(t+\ell)b_v\cdot b_w\), and this dot product
is \(2x_vx_w\) for equal bits and zero otherwise. Thus the four-word
correlation vector is exactly twice the left side of (3). Its
zero-displacement value is already \(4m\).

There are at most \(k(k-2)/4\) unordered same-colour label pairs, so at
most that many independent lag equations. One can check all \(4^k\)
assignments per row. For the short-interval packets this is a uniform
\(m^{1+o(1)}\)-bit-operation test, given their taps. Their exact-length
bound gives \(k=2^{O(3^{\log^*m})}\), whence \(4^k=m^{o(1)}\).
For each assignment form its four words and compute their cyclic
correlations by exact polynomial multiplication, using
\(m^{1+o(1)}\) bit operations on bounded coefficients. Equivalently,
precompute the \(W_e\) by these products on the signed indicator words
of the labels. Trying all \(k\) rows keeps the same asymptotic bound.
This cost is for deciding the readout and returning four words.
[Exact width bound](../../manuscripts/hadamard_orders_in_short_intervals.tex)

For a sufficient condition, put an edge at \(e\) when \(W_e\ne0\).
If both colour graphs are bipartite, use a bipartition for the bits
\(h_v\). More generally fix any such bits and put
\[
                  T=\sum_{\{v,w\}:h_v=h_w}\|W_{\{v,w\}}\|_2^2
\]
over same-colour distinct labels. Independent fair \(x_v\) give
expected squared norm \(4T\) of the four-word correlation vector,
since the sign products on distinct edges have expectation zero
when multiplied together. Each single binary cyclic correlation
is \(m\bmod4\): the two shifted copies have the same number of minus
signs, so their Hamming distance is even. The summed correlation
is therefore divisible by four at each lag. A nonzero vector has
squared norm at least 16. If \(T<4\), (3) succeeds with probability
at least \(1-T/4\).

**A wrap with an exact readout.** If the two inputs have width two
and lengths \(a,b\), their wrap has width eight and length \(m=2a+b\).
At any top row the two exterior intervals visit only the two exterior
column labels with the fixed middle coordinate. The middle interval
visits only the two middle labels with the fixed exterior coordinate,
on a separate block. In each colour at most two labels are visited.
Assign the two different bits to those labels. Equation (3) now holds
even for the aperiodic correlations, so one gets four complementary
sign words and an ordinary matrix of order \(4(2a+b)\). This applies
to every pair of binary Golay lengths. It asserts no priority for
these orders. [Golay and base-sequence constructions, Chapter 4](https://hdl.handle.net/1993/8915)

**When the sufficient conditions fail.** The signed margin of label
\(v\) is \(g_v=\sum_{t:p_c(t)=v}s_c(t)\). For two distinct labels the
sum of their signed transition counts over *all* cyclic displacements
is \(2g_vg_w\), and the term at zero vanishes. Consequently the
nonzero-margin labels in each colour form a clique.

For instance, start with the standard width-two singleton and wrap a
fresh standard singleton around it \(r\) times. At frequency one, the
new exterior block on its active coordinates is the square of the seed
\(U=\left(\begin{smallmatrix}1&1\\-1&1\end{smallmatrix}\right)\);
it has one nonzero entry in each row and column. The old middle
block or its transposed reversal supplies the other entries in
disjoint coordinates. By induction every row and column has exactly
\(r+2\) nonzero margins. For \(r\ge3\), every row has a clique of size
three in some colour. For \(r\ge7\), some clique has size at least
five. Every bipartition of five vertices leaves at least four edges
uncut, so every choice has \(T\ge4\). These arguments exclude the
two sufficient tests. Equation (3) still allows cancellation among
the uncut edges.

There is an obstruction to (3) itself in this same family. At all
sites except the centre its taps satisfy the reflection identity
\[
 (V_{m-1-t})_{ij}=-(-1)^{\chi(i)+\chi(j)}(V_t)_{ij},
                         \qquad t\ne (m-1)/2.                  \tag{4}
\]
For the two new exterior taps the ratio of the signs is
\(U_{i,1}U_{1,j}/(U_{i,0}U_{0,j})=-(-1)^{i+j}\) on the active
two-by-two factor. The unchanged middle coordinate cancels from
the sum of the two colours, and the transposed reversed lower block
has the same ratio. In the two middle blocks a common exterior
index cancels from the colours. Thus (4) follows from the previous
packet, also after transposed reversal. It is vacuous at length one.

The two readout words of the same colour as the chosen row are
skew under this reflection away from the centre. Their sums therefore
have absolute value one. If the quartet were complementary, evaluating
its scalar Gram at one would give \(s^2+t^2=4m-2\) for the two other
odd word sums. In particular
\[
               2m-1=((s+t)/2)^2+((s-t)/2)^2 .
\]
For \(m\equiv11,17\pmod{18}\), the left side is divisible by three
exactly once, whereas divisibility of a sum of two squares by three
forces both squares divisible by nine. No row of these donors admits
a readout (3). As the initial singleton does admit one, successive
wraps need not preserve the existence of an exact readout.

Changing the singleton at each wrap can remove this particular
obstruction. Take its exterior input to be
\(\operatorname{diag}(1,\eta)U\), with \(\eta=\pm1\) chosen independently
at each step. Follow the top row with exterior index zero at every
wrap. Its middle row is unchanged. Each new reflected pair occupies
one fresh label in each colour, disjoint from the labels used in the
middle. The exterior sign ratio in (4) acquires the factor \(\eta\).
Thus on each reflected pair we may choose which two output words are
symmetric and which two are skew, keeping the same two colour pairs
throughout. The four signs at one member of each pair and at the
centre are free through the label assignments.

For example choose roughly half the reflected pairs symmetric in
each colour. If a word has \(s\) symmetric pairs, its sum can be
\(c+2(x_1+\cdots+x_s)\), where the centre sign \(c\) and all
\(x_i\) are independent signs. This gives every odd integer of
absolute value at most \(2s+1\). Consequently at every sufficiently
large odd \(m\) these choices realize any four prescribed odd sums
with squared sum \(4m\), since each has magnitude at most
\(2\sqrt m\). Such tuples exist, for example by applying the
order-four Walsh matrix to a four-square representation of \(m\).
This construction settles the scalar Gram at frequency one.
It gives no general cancellation at the other frequencies, and these
successive singletons use width \(2\cdot4^{(m-1)/2}\).

The two sufficient tests are also not preserved by the packet product.
To see this using inputs that both pass, let \(D\) be the width-eight
wrap of the ordinary length-two Golay packet around \(U\). Its top
and bottom rows each visit two labels per colour, one from each
block. All four labels have nonzero margins. Indeed summing the
length-two taps gives \(2I_2\) for the Golay convention above, so
the exterior block at one is \(2U\), and the middle is \(U\).
Index a common width of 64 by \((c,u,v,e)\), where \(c\) is the colour,
\(u,v\) each take four values, and \(e\) is a bit. The first input acts
as \(D\) on \((c,u)\) with \(v,e\) fixed, followed by the column
permutation changing \(e\) to \(e+c\bmod2\). The second input acts
as \(D\) on \((c,v)\) with \(u,e\) fixed. These direct sums and the
colour-preserving permutation retain both packet identities and
the two-label readouts. In each row of the first input the four
nonzero margins have distinct tags \((u,e)\), because the two colours
now have different copy bits. The second input preserves the tags
and supplies two nonzero margins per final colour for each of the
four intermediates. At frequency one the product of the packets
is their ordinary matrix product. Thus every product row has eight
nonzero margins per colour. Its cliques rule out both sufficient tests.

There is a direct way to check compatibility before taking other
products. Write the proposed pairs as a \(k\)-by-four matrix \(F\),
with each row supported on the output pair for its own colour. For a
row \(r\) of an exterior packet \(A\) of length \(a\), put
\(v=A_r(z^{2b})\operatorname{diag}(z^{b\chi(j)})\), where \(b\) is
the length of the second packet \(B\). The product readout is
\(vB(z)F\). Its four-word norm is right precisely when
\[
                    v\bigl(BFF^TB^*-4bI\bigr)v^*=0
\]
in the cyclic ring of period \(2ab\), since \(vv^*=2a\). For example
it suffices that the rows of \(BF\) on all labels visited by \(v\)
have joint Gram \(4bI\) on those labels in that ring. Separate scalar
row identities alone do not provide the off-diagonal terms in this
test. A choice of length recipes that enforces (3) at every odd
length remains open.

## Exact correlations at prescribed shifts

Following one row through variable singleton wraps gives four binary
words at each odd length. The construction, integer lag equations,
and simultaneous short and long intervals of exact zeros are proved
in [Two intervals of exact cyclic correlations](singleton_wrap_correlations.md).
