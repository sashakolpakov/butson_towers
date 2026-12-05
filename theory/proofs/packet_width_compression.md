# How far can a polynomial packet be compressed?

Wrapping a singleton around the preceding packet \(r\) times gives
length \(2r+1\). With width-two singletons the donor has width
\(2\cdot4^r\). It has an exact quotient that is itself a signed packet
of width \(2^{r+1}\). Every constant quotient has dimension divisible
by \(2^r\), so four channels are impossible from the third wrap onward.

For the two operations in the manuscript, the bound on coverage survives
even if we choose a different row space and column space at each position
of the cycle. Starting with singletons, these operations and projections
give only \(O_{v,\epsilon}(X^\epsilon)\) distinct orders through \(X\)
with two-adic valuation \(v\). Here each projection preserves the full
Gram matrix and the final width is a power of two. The last section
counts what happens when we add more seed lengths.
[Packet definition, operations and Walsh spreading](../../manuscripts/hadamard_orders_in_short_intervals.tex)

## What is preserved

Write \(V(z)=\sum_{i=0}^{a-1}V_i z^i\) for a real packet with
\(V^*V=2aI\), where the star transposes the coefficients and reverses
the exponents. A constant quotient of dimension \(d\) consists of
two real isometries \(L,R:\mathbb R^d\to\mathbb R^k\) and square
real taps \(B_i\) such that

\[
              V_iR=LB_i,\qquad V_i^{\mathsf T}L=RB_i^{\mathsf T}.
\]

These identities imply \(B^*B=2aI_d\). Simply projecting to
\(B_i=L^{\mathsf T}V_iR\) can lose Gram scale. If both zero-shift
projected Grams are \(2aI_d\), the two intertwining identities follow:
the column deficit is \(\sum_iR^{\mathsf T}V_i^{\mathsf T}
(I-LL^{\mathsf T})V_iR\), so each positive semidefinite term must
vanish. The row deficit gives the transpose identity. The dimension
bound allows arbitrary frames. A signed packet also needs the entry
and color checks below.

## The quotient of the singleton wraps

Let \(F=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\)
and let \(X\) interchange the two coordinates. Any singleton donor \(V\)
of width at least two has the quotient tap \(F\): choose any two-frame
\(R\) and put \(L=VRF^{\mathsf T}/2\).

For the next wrap let \(V,C\) be its exterior and auxiliary singletons
of any common admissible width, and \(P_0,P_1\) the color projections.
The upper exterior taps are \(CP_0V,CP_1V\). The lower ones are their
transposes in reverse order. For a coordinate vector \(e\) of color
zero set \(a=V^{\mathsf T}e/\sqrt2\) and \(b=Ce/\sqrt2\). The first
upper tap takes \(a\) to \(2b\) and its transpose takes \(b\) to \(2a\);
the other tap and its transpose vanish on the respective lines.

Suppose the middle packet has quotient frames \(L,R\) and taps \(B_t\).
In the upper block use \(a\otimes L\) on the right and \(b\otimes L\)
on the left. In the lower block use \(b\otimes R\) on the right and
\(a\otimes R\) on the left. These expressions denote the corresponding
lists of columns. The middle blocks interchange the block indices and
act by the identity on the exterior coordinate, so both intertwining
identities hold. For \(D_t=B_{m-1-t}^{\mathsf T}\), with \(m\) the old
length, the inner quotient tap is
\(\left(\begin{smallmatrix}0&B_t\\-D_t&0\end{smallmatrix}\right)\).
The end taps are twice the two complementary block projections.

Change basis on the new bit by \(F/\sqrt2\) on both axes. The end
taps become \((I+X)\otimes I,(I-X)\otimes I\), and the inner tap is

\[
                \frac12\begin{pmatrix}
                    B_t-D_t&-B_t-D_t\\ B_t+D_t&-B_t+D_t
                \end{pmatrix}.                                    \tag{1}
\]

Number the bits \(0,\ldots,r\), starting with the bit of \(F\).
Write \(e_j\) for a bit flip. At step \(j\) the new ends have identical
support. Their relative sign is positive on diagonal bit pairs and
negative on off-diagonal pairs. At the next wrap (1) places these two
kinds in opposite new block positions, keeping every occupied entry
of magnitude one. In each row the two occupied columns now differ by
\(e_j+e_{j+1}\), and in each column the two rows have the same difference.
Once internal, a tap has its negative as its transposed mirror, by the
off-diagonal block formula before conjugation. Later wraps therefore
copy it into diagonal blocks and preserve the difference. The base
\(F\) is its own transposed mirror; its first wrap copies it into
off-diagonal blocks and preserves \(e_0\).

Thus at depth \(r\ge1\) the differences are \(e_0\), \(e_r\), and
\(e_j+e_{j+1}\) for \(1\le j<r\). They form a basis: from \(e_r\)
one recovers each preceding bit in turn. The linear functional on
\(\mathbb F_2^{r+1}\) taking value one on these basis vectors gives
a balanced coloring. Every tap has one sign of each color in each row
and column. This proves the claimed signed packet and, by Walsh
spreading, \(H(2^{r+1}(2r+1))\). This is the quotient's coloring;
its frames can mix colors of the donor.

For a finite check we expanded the actual donor taps and both frames.
With \(V=C=\left(\begin{smallmatrix}1&1\\-1&1\end{smallmatrix}\right)\)
at each of four wraps, the length-nine donor of width 512 gave the
quotient of width 32. Two further length-seven donors of width 512
used seed and exterior widths \((4;4,2,2)\) and \((2;2,4,4)\).
Their singletons used independent row and column signs and
color-preserving permutations of direct sums of \(F\). Both gave
width 16. In all three checks we cleared the common frame denominator
and verified both intertwining identities with integers at every tap,
as well as the quotient's supports, colors and full polynomial Gram.

## The lower bound on dimension

Consider unitary combinations \(M=\sum_i\alpha_iV_i\) with complex
weights satisfying \(\alpha_{a-1-i}=\overline{\alpha_i}\). We seek
families with

\[
                   M_i^*M_j+M_j^*M_i=0\qquad(i\ne j).              \tag{2}
\]

Here a constant matrix's star is its conjugate transpose. Unitarity
also gives the version of (2) with the stars on the right. Any exact
quotient inherits this family by complexifying its two frames.
If the family has \(h\) members, multiply on the left by the adjoint
of the first. The remaining \(h-1\) matrices \(U_j\) are pairwise
anticommuting skew-Hermitian unitaries. The Hermitian involutions
\(iU_1U_2,iU_3U_4,\ldots\) commute. Applying \(U_{2j-1}\) flips
exactly the \(j\)-th sign in a joint eigenspace, so all sign patterns
have the same eigenspace dimension. Consequently

\[
                        2^{\lfloor(h-1)/2\rfloor}\mid d.           \tag{3}
\]

The singleton wraps have \(h=2r+1\) such members. At depth zero use
\(V/\sqrt2\). Every middle combination \(M\) lifts with zero exterior
weights to \(\left(\begin{smallmatrix}0&Y\\-Y^*&0\end{smallmatrix}\right)\),
where \(Y=I\otimes M\). Half the sum and \(i\) times half the
difference of the two end taps give \(\operatorname{diag}(Z,Z^*)\)
with respective upper blocks
\[
             Z=(CV/2)\otimes I,\qquad
             Z=i\bigl(C(P_0-P_1)V/2\bigr)\otimes I .
\]
The weights on opposite ends are conjugate. Both blocks are unitary.
Writing the underlying real factors as \(A,E\), respectively, both
\(A^{\mathsf T}E\) and \(AE^{\mathsf T}\) are symmetric since
\(P_0-P_1\) is symmetric and \(C,V\) are scaled orthogonal. This proves
(2) for the new pair. Each satisfies (2) with the lifted middle
family because \(Y\) and \(Z^*\) act on different factors. Within
the middle family (2) follows on both diagonal blocks from the two
versions of the old identity. Equation (3) gives \(2^r\mid d\).

## Counting lengths in the two-operation grammar

The only seed length is one. The operations are the manuscript's
constant-width product of length \(2ab\), its wrap of length \(2a+b\),
and padding by direct sums of copies. One may also take a constant
exact quotient at any stage. To use it as an input to a later packet
operation, its taps must satisfy the packet entry and colouring
conditions. The initial singleton may have
any admissible width. A different auxiliary singleton \(C\) can be
chosen at each wrap. Constant basis changes preserving the packet
conditions preserve the argument.

Assign a cost \(h\) to the tree: a leaf has cost one, padding preserves
cost, a quotient preserves cost, a product takes the maximum, and a
wrap takes the sum. We show
that the packet has at least \(h\) unitary combinations satisfying
(2) and the conjugate reversal rule on weights.

The leaf and padding claims follow from \(V^{\mathsf T}V=2I\) and
block diagonal repetition. At a quotient, keep exactly the old weights
on the tap positions. Both intertwining identities restrict each
unitary combination to a unitary between the two frames, and restrict
(2) to those same frames. The weights retain their conjugate reversal
rule. This proves the induction step even for repeated quotients.
The product of \(A,B\) has coefficients
\(A_iP_\delta B_j\), indexed by \((i,\delta,j)\), where \(\delta=0,1\).
Reversal reverses \(i,j\) and interchanges \(\delta=0,1\).
Extending the weights of an \(A\)-combination independently of
\(\delta,j\), and dividing by \(\sqrt{2b}\), gives
\(M B(1)/\sqrt{2b}\). Right multiplication by this fixed unitary
preserves (2). Using weights from \(B\) gives \(A(1)M/\sqrt{2a}\).

In a wrap repeat an exterior combination's weights on both exterior
intervals, divide by \(\sqrt2\), and set them to zero in the middle.
The result is \(\operatorname{diag}(Z,Z^*)\) with
\(Z=((C/\sqrt2)M)\otimes I\). Middle combinations lift to the
off-diagonal blocks above. Reversal gives the stated adjoints in
the lower blocks. Both old families retain (2), and the mixed terms
vanish by commutation on the distinct tensor factors. This proves
the induction.

By (3), a tree admitting a \(d\)-dimensional quotient has
\(h\le2v_2(d)+2\). Its same length expression can be built from
width-two singletons at log-width at most \(2h-1\). Omit all quotients
in this length calculation since each leaves the length unchanged.
At a product
pad to the larger width. At a wrap the new log-width is at most
\(1+(2h_1-1)+(2h_2-1)=2h-1\). Only the length is being reproduced
by this smaller donor.

At any fixed log-width the number of lengths through \(X\) is
\(O_\epsilon(X^\epsilon)\). Products multiply the doubled lengths,
and each wrap uses two inputs from strictly lower levels, so the
Euler product over the resulting generators converges at every
positive exponent. Taking log-width \(4v_2(d)+3\) gives the stated
bound, including log-width eleven at \(d=4\).
[Fixed-width counting proof](friable_packet_orders.md#what-is-needed-at-exponent-two)

## Frames that vary around the cycle

For a packet of length \(a\) and width \(k\), write its cyclic
evaluation in blocks as \(\mathcal V_{xy}=V_{x-y}\) for \(x,y\in C_a\),
using the representative \(0,\ldots,a-1\) for the tap index.
Choose arbitrary real isometries \(L_x,R_x:\mathbb R^d\to\mathbb R^k\)
at each site. Project to \(\mathcal B_{xy}=L_x^{\mathsf T}V_{x-y}R_y\),
requiring the full inherited Gram \(2aI_{ad}\). The final square may
depend on both \(x\) and \(y\). If another packet operation follows,
its input must again consist of taps \(B_{x-y}\) with the prescribed
entries and colours. Any number of these reductions is allowed.

At any fixed two-adic valuation \(v\), only
\(O_{v,\epsilon}(X^\epsilon)\) orders through \(X\) can arise by
this route with the paper's power-of-two output width. In particular
letting the spaces vary on the cycle cannot give all orders \(4m\)
with \(m\) odd.

The additional fact about the combinations (2) is that the same
weights work at **every** frequency. For each family member put
\[
 M(\theta)=\sum_{i=0}^{a-1}\alpha_i
       e^{\,\mathrm i\theta(i-(a-1)/2)}V_i,\qquad\theta\in\mathbb R.
\]
These matrices are unitary and satisfy (2) at each common \(\theta\).
Centering makes reversal into complex conjugation, including at
even lengths. Let \(A_c(\theta),B_c(\theta)\) denote the centered
unweighted polynomials of the two inputs and put
\(D_t(\theta)=e^{-\mathrm i t\theta/2}P_0+e^{\mathrm i t\theta/2}P_1\).
In the product proof a combination from the first input becomes
\(M_A(2b\theta)D_b(\theta)B_c(\theta)/\sqrt{2b}\).
For a combination from the other input the common left factor is
\(A_c(2b\theta)D_b(\theta)/\sqrt{2a}\). Both common factors are
unitary by the original polynomial Grams. In a wrap the exterior
upper block uses \(Z=(CD_{a+b}(\theta)M_A(\theta)/\sqrt2)\otimes I\),
and the middle one uses \(Y=I\otimes M_B(\theta)\). Their opposite
blocks are the adjoints with the signs given above. Commutation on
the two tensor factors again proves (2).
For singleton exteriors the second combination inserts
\(\mathrm i(P_0-P_1)\) next to \(D_{a+b}(\theta)\). Since these
diagonal operators commute, the products of the two exterior
unitaries with one another's adjoints are skew-Hermitian, on either
side. Thus all \(2r+1\) singleton-wrap combinations work at every
frequency.

Let \(L,R\) be the block diagonal isometries with the chosen site
frames. Both Gram deficits vanish as in the first section, now
for the full cyclic square. Hence \(\mathcal V R=L\mathcal B\)
and \(\mathcal V^{\mathsf T}L=R\mathcal B^{\mathsf T}\).
These are separate equations at every block \((x,y)\). They hold
after weighting both operators at that block by any complex number
depending on \(x-y\), conjugating the weight in the adjoint equation.

Use the weights \(\alpha_i e^{\mathrm i\theta(i-(a-1)/2)}\).
Fourier transformation on \(C_a\) gives the weighted donor at
frequency \(\phi=2\pi j/a\) as \(M(\theta+\phi)\) times a scalar
phase common to the family. The physical donor therefore has a
unitary family satisfying (2), and the intertwining equations
transfer it to dimension \(ad\). For a stationary output
\(B_{x-y}\), restricting the weighted operators to the constant
Fourier mode gives \(M_B(\theta)\). This proves inheritance at
every \(\theta\) for the next operation. Applying the same argument
to the unweighted family \(V(\theta)/\sqrt{2a}\) shows that a
stationary output with full cyclic Gram retains the aperiodic Gram.

Equation (3) gives \(h\le2v_2(ad)+2\). For singleton wraps it gives
\(2^r\mid ad\). Omitting the reductions in the length expression
again realizes \(a\) at log-width at most \(2h-1\). At \(v_2(ad)=v\)
there are consequently \(O_{v,\epsilon}(X^\epsilon)\) possible
lengths \(a\le X\) and at most \(v+1\) possible final power-of-two
widths \(d\). A projection that loses Gram scale and rescales its
entries, or mixes coordinates from different sites, is outside
these hypotheses.

## How many new seed lengths would be needed?

The same argument allows additional seed packets of arbitrary widths.
Suppose the number of distinct seed lengths through \(X\) is
\(O_\eta(X^{\sigma+\eta})\) for every \(\eta>0\). At fixed output
valuation \(v=4u+j\), \(0\le j<4\), put \(r_v=8u+2^j\).
The number of orders through \(X\) is then
\[
                   O_{v,\epsilon}(X^{r_v\sigma+\epsilon})
\]
for every \(\epsilon>0\), with a constant also depending on the
seed set. In particular, adding all seed lengths in any fixed
finitely generated multiplicative semigroup still gives only
\(O_{v,\epsilon}(X^\epsilon)\) orders. At valuation two, a seed
set with counting exponent strictly below \(1/4\) cannot cover all
sufficiently large orders \(4m\) with \(m\) odd under these rules.

Every seed of length \(s\) has a frequency-wise unitary combination
given by the unweighted packet divided by \(\sqrt{2s}\).
All weights in the basic cost induction are real. A product repeats
weights, and a wrap copies them onto two intervals or into its
center. Thus at physical twist \(\theta=0\) the \(h\) combinations
are real orthogonal matrices even for site-dependent frames.
Multiplication by the transpose of the first gives \(h-1\)
pairwise anticommuting real skew orthogonal matrices. The
Hurwitz–Radon theorem bounds their number by \(r_v-1\).
[Hurwitz–Radon theorem](https://staff.math.su.se/mleites/books/prasolov-1994-problems.pdf#page=185)

For the target valuation two there is a short direct proof.
Four such skew operators \(J_1,\ldots,J_4\) would give the
involution \(J_1J_2J_3\). It commutes with \(J_1,J_2\) and
anticommutes with \(J_4\), so its two eigenspaces are isomorphic.
Within either eigenspace, a unit \(x\) gives four orthonormal
vectors \(x,J_1x,J_2x,J_1J_2x\). Their span and its orthogonal
complement are invariant under \(J_1,J_2\). Repeating shows that
each eigenspace has dimension divisible by four. The whole
dimension would be divisible by eight. Hence \(h\le4\) at \(4m\)
for odd \(m\).

To count lengths of cost at most
\(h\), double each length before counting. Products then multiply
the doubled lengths. Every other generator is either a doubled seed
or \(2(2a+b)\), where the child costs \(h_1,h_2\) are positive
and sum to at most \(h\). Inductively the number of generators
through \(X\) is \(O_{h,\eta}(X^{h\sigma+\eta})\). For each wrap
both \(a,b\le X\), so multiply their counting bounds, using
\(\eta/2\) in each. At \(h=1\) only seeds generate products.
For any \(w>h\sigma\) choose \(\eta<w-h\sigma\). Then the
generators \(g\ge2\) satisfy \(\sum_g g^{-w}<\infty\).
The Euler product \(\prod_g(1-g^{-w})^{-1}\) bounds the Dirichlet
series for all products, so the number of attainable lengths
is \(O_{h,w}(X^w)\). Quotients preserve lengths. Taking
\(h=r_v\) and summing over the power-of-two final widths proves
the bound.

## Can different positions retain different numbers of coordinates?

Let \(a\) be the length immediately before the final cyclic projection.
Allow the \(x\)-th output site to retain \(r_x\) rows and the \(y\)-th
input site to retain \(s_y\) columns. Zero ranks are allowed, and
\(\sum r_x=\sum s_y=n\). Write \(B_{xy}=L_x^{\mathsf T}V_{x-y}R_y\)
for the resulting rectangular blocks. Suppose the projection retains
the full Gram \(2aI_n\), and that orthogonal changes of basis inside each
site, followed by the one common rescaling \(\sqrt{n/(2a)}\), give
a sign matrix. This allows the usual Walsh spreading, whose normalization
is a change of basis within each site.

Write \(n/(2a)=u/w\) in lowest terms. Then
\[
              w\le4,\qquad u\mid r_xs_y\quad\hbox{for every }x,y.
\]
Indeed the vanishing Gram deficits again give both block intertwining
identities. Thus \(B_{xy}^{\mathsf T}B_{xy}\) is the restriction of
\(V_{x-y}^{\mathsf T}V_{x-y}\) to an invariant subspace, expressed
in an orthonormal basis. Take a nonzero eigenvalue \(\lambda\) of
any nonzero block Gram. It is an algebraic integer. Every conjugate
of \(\lambda\) lies in \((0,4]\), since the donor Gram is integral
and positive semidefinite, and every donor tap has absolute row and
column sums two. The sign block also has an integral Gram, so
\(u\lambda/w\) is an algebraic integer. Bézout's identity for
\(u,w\) gives the same assertion for \(\lambda/w\). Its field norm
is a positive integer at most \((4/w)^{[\mathbb Q(\lambda):\mathbb Q]}\).
This proves \(w\le4\). On each block the unscaled Gram trace is
\(wr_xs_y/u\), since every entry after rescaling is a sign. This
trace is both rational and a sum of algebraic integers, hence an
integer. The asserted divisibility follows.

In particular, suppose the desired order is \(4p\) for an odd prime
\(p\) which does not divide the donor length. Then
\(\gcd(2a,4p)\le4\), so \(a\le8\). Also \(p\mid r_xs_y\) for every
pair. Either all positive row ranks or all positive column ranks are
multiples of \(p\). That side has at most four occupied sites.

More generally, fix \(v=v_2(n)\). For the two operations starting
from singletons the number of achievable orders \(n\le X\) under
these final projections, subject to \(n/a\le W\), is
\(O_{v,\epsilon}((1+W)X^\epsilon)\) for every \(\epsilon>0\).
The intertwining proof with different ranks still transfers the real
orthogonal families to dimension \(n\), so the construction cost is
at most \(r_v\). The counting proof gives \(O_{v,\epsilon}(X^\epsilon)\)
possible lengths \(a\le2X\), where \(a\le2n\) follows from \(w\le4\).
For each length, \(1\le w\le4\) and \(u\le wW/2\) leave only
\(O(1+W)\) possible orders \(2au/w\). Thus allowing unequal fibre
sizes of subpolynomial average still cannot cover all large orders
\(4m\) with \(m\) odd under these rules. A projection mixing different
sites is a different operation.
