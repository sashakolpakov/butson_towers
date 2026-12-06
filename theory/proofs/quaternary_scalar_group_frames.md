# Near-full quaternary frames in every long interval

Let \(r_4(N)\) be the largest number of mutually orthogonal rows of
length \(N\) with entries in \(\{1,i,-1,-i\}\). Fix \(A,E>0\). For
every sufficiently large \(H\), uniformly in \(x\ge0\),
\[
 \#\{N\in[x,x+H]:\ N>0,\quad 2\mid N,\quad
             N-r_4(N)>N/(\log H)^A\}\ll_{A,E}H/(\log H)^E.
\]
In particular, in \([X,2X]\) a density-one set of widths \(N=2m\),
\(m\) odd, has \(N-O_A(N/(\log N)^A)\) orthogonal quaternary rows.
This crosses half the width by a positive proportion and approaches
the full width. A square matrix at every sufficiently large width
still requires a proof that the entire deficit can be filled.

The real scalar-group construction supplies many orthogonal sign rows
at width \(2N\). Turning these into quaternary rows requires a pairing
of both rows and columns. We construct the sign frame with those
pairings in place. [Real scalar-group construction](scalar_group_deficit.md)

## A signed pairing for every design type

A signed permutation \(J\) with \(J^2=-I\) pairs coordinate axes.
Choose one unit vector \(e\) from each pair and use \((e,Je)\) as its
ordered signed basis. Every pair then carries
\(K=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\).

**Lemma.** For each power of two \(g\ge4\), one such \(J_g\) has the
following property for every triple of nonnegative integers \(a+b+c=g\).
There exist matrices \(U,V,W\) with entries in \(\{0,\pm1\}\) and
disjoint supports covering the \(g\)-square, which commute with
\(J_g\) and satisfy
\[
  (xU+yV+zW)(xU+yV+zW)^{\mathsf T}=(ax^2+by^2+cz^2)I_g
\]
for all real variables \(x,y,z\). Seberry Wallis proved the existence
of these design types at dyadic orders. The point here is to preserve
the same pairing for all three coefficients. [Seberry Wallis, Lemmas
2–3 and Corollary 4](https://documents.uow.edu.au/~jennie/WEB/WEBSUNDRY/51_On_the_existence_of_Hadamard_matrices.pdf#page=3)

At order four take the matrix of left multiplication by a quaternion
in the basis \(1,i,j,k\). Put \(x,y,z\) in its four coefficients with
the indicated multiplicities. The quaternion norm gives the Gram
identity. Left multiplication commutes with right multiplication by
\(i\), which gives \(J_4\).

In passing from \(g\) to \(2g\), set \(J_{2g}=J_g\otimes I_2\) and
write \(H=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\).
If all desired weights are even, tensor the design of half those
weights with \(H\). Otherwise exactly two weights are odd. Permute
the variables so these weights are \(a\le b\), and take \(U_0,V_0,W_0\)
of weights \(a,(b-a)/2,c/2\) at order \(g\). Use
\[
       U_0\otimes(xI_2+yK)+(yV_0+zW_0)\otimes H .
\]
The supports still cover the full square. For either \(D=I_2\) or
\(D=K\), \(DH^{\mathsf T}=HD^{\mathsf T}\), since \(KH=-HK\).
Thus the mixed terms vanish by the coefficient identities at order
\(g\). Within the first term,
\((xI_2+yK)(xI_2+yK)^{\mathsf T}=(x^2+y^2)I_2\).
The new weights are \(a,b,c\), and each coefficient commutes
with \(J_g\otimes I_2\). This proves the lemma.

## Transferring a rectangular quaternary frame

Use the [scalar-group Gram identity](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products).
Here \(t\) has a symmetric sign Hadamard matrix, \(\ell=t-1\),
\(h=p+1\) for a prime power \(p\equiv3\pmod4\), and \(G=gh\).
The design weights give \(n=tah+4c=\ell G+M\), with \(0<M\le G\).
There are \(G\) groups of \(\ell\) coordinates. The bulk sign
square \(X\) of side \(\ell G\) satisfies
\[
          XX^{\mathsf T}=nI-M(I_G\otimes\mathbf1_\ell\mathbf1_\ell^{\mathsf T}).
\]
Its three tensor summands have outer coefficients \(U,V,W\).
Choosing these by the lemma makes \(X\) commute with
\(J_X=J_g\otimes I_h\otimes I_\ell\). On the group labels this
acts as \(J_G=J_g\otimes I_h\), with the same sign at every
coordinate within a group.

Take any \(s\) orthogonal quaternary rows at width \(M/2\).
Replace each entry \(z\) by the real matrix of multiplication
by \((1+i)z\). The resulting \(2s\)-by-\(M\) sign matrix \(F\)
has Gram \(MI_{2s}\), and its row and column pairings satisfy
\(J_F F=FJ_M\), where both operators are direct sums of \(K\).
[Cohn's doubling and its inverse](quaternary_sources_at_odd_indices.md#cohns-doubling-map-and-its-inverse)

Choose \(s\) pairs of group labels for \(J_G\), possible since
\(2s\le M\le G\). For a pair with \(J_Ge_j=\sigma e_k\), attach
the first row of a pair of \(F\) to every bulk row of group \(j\),
and \(\sigma\) times its partner to every bulk row of group \(k\).
Use a different pair of \(F\) for each selected pair of groups.
Keep the resulting \(2\ell s\) rows. Tails belonging to different
groups are orthogonal. Every tail inner product within one group
is \(M\). The displayed bulk Gram therefore gives real row Gram
\(nI_{2\ell s}\).

These rows are closed under the restricted signed pairing \(J_R\).
If \(Y\) is their matrix, our choice of signs gives
\(J_RY=Y(J_X\oplus J_M)\). Use paired signed bases on both sides.
Each \(2\)-by-\(2\) block then commutes with \(K\) and is the
matrix of multiplication by \(u+iv\), where \(u,v\in\{\pm1\}\).
Divide by \(1+i\) to obtain a fourth root of unity. The resulting
complex matrix has row Gram \((n/2)I_{\ell s}\). This proves
\[
                     r_4(n/2)\ge\ell\,r_4(M/2).
\]
Different stages may use different signed pairings, since every stage
takes an arbitrary rectangular quaternary input. For \(n\equiv4\pmod8\),
\(M=n-\ell gh\equiv4\pmod8\), so recursion stays in the width class
\(2\bmod4\).

## The terminal Paley width

The [prime-pair count in a dyadic interval](scalar_group_ramanujan_intervals.md#a-uniform-lower-bound-for-the-truncated-series)
gives the preceding parameters for all but \(O_{A,E}(Y/(\log Y)^E)\)
multiples of four in \([Y,2Y]\). There \(w=n-\ell M\le n/(\log n)^A\)
and \(M=q+1\) with \(q\equiv3\pmod4\) a prime power. We need a
full quaternary tail of order \(M/2\).

Choose one nonzero vector \(v_L\) on each projective line of
\(\mathbb F_q^2\). The matrix \(C_{L,L'}=\chi(\det(v_L,v_{L'}))\),
with \(\chi\) the quadratic character and \(\chi(0)=0\), is Paley's
skew conference matrix. Hence \(I+C\) is a sign Hadamard matrix
of order \(M\). For \(T=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\)
over \(\mathbb F_q\), write \(Tv_L=b_Lv_{TL}\) and define
\(Pe_L=\chi(b_L)e_{TL}\). Determinant preservation gives
\(P^{\mathsf T}CP=C\). Since \(T^2=-I\) and \(\chi(-1)=-1\),
\(P^2=-I\). This pairs both axes of \(I+C\); compression gives
the required quaternary tail. Taking \(s=M/2\) in the transfer
yields \(\ell M/2=(n-w)/2\) quaternary rows at width \(n/2\).
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

## Intervals arbitrarily far from the origin

Here are the parameters needed to carry that count to a translated
interval. For a sufficiently large dyadic modulus \(Q\) put \(y=n/Q\).
At every sufficiently large \(y\) the [residue-preserving
construction](scalar_group_uniform_intervals.md#a-smaller-order-in-the-prescribed-residue-class)
uses the same scalar-group identity, with dyadic outer size \(g=Qg_0\),
to give
\[
 M\equiv n\pmod Q,\qquad M/Q\le y^{15/16},\qquad
                          \ell M/n\ge1-Cy^{-1/16}.
\]
All three bounds hold for the paired transfer because the design
lemma permits the very same weights. Stop when the current real
width is at most \(QB\), with \(B=(\log Q)^{16(A+2)}\).
Reading the preceding scales backwards gives lower bounds
\(B^{(16/15)^j}\) for \(j\ge0\). The sum of all fractional losses is
therefore \(O(B^{-1/16})\).

Mark the residues modulo \(Q\) of admissible terminal widths below
\(\sqrt Q\) and of those in \([\sqrt Q,QB]\) where the dyadic
prime-pair count fails with exponents \(A+2\) and \(E+16(A+2)+2\).
Dyadic summation marks \(O_{A,E}(Q/(\log Q)^{E+2})\) residues.
Each unmarked positive admissible width reaches a terminal in its
own class, with fractional deficit \(O((\log Q)^{-A-2})\).
Multiplying the transfer bounds adds at most the same order of loss.
Thus every positive real width in an unmarked admissible class
supplies the claimed proportion at half its width.

Apply this to \(n=2N\) with \(H<Q\le2H\). Each marked class has
at most three representatives in \([2x,2x+2H]\).
The two spare logarithmic powers absorb constant factors in both
bounds for large \(H\). This proves the theorem, including intervals
in which the width greatly exceeds the interval length. Restricting
to \(N\equiv2\pmod4\) can only reduce the exceptional count. A width
in a marked residue class may also admit a near-full frame.

For \(N\equiv2\pmod4\) the same estimate allows us to require a full
square assignment of imaginary supports and signs satisfying the
balance parities and agreeing with the retained frame. To see this,
keep an odd number \(k\) of exact rows, dropping at most one, and
normalize the first row and column. The \(k-1\) nonfirst imaginary
masks have binary Gram \(I+J\) of even dimension, so they are
independent. They extend to an admissible square support, and on
each such support the sign-parity equations have a solution with
the retained signs fixed. The one-row loss is absorbed in the bound
by the two spare logarithmic powers, apart from the at most
\((\log H)^{A+1}\) widths below that size, which can be counted as
exceptions. The exact integer balances among the remaining rows
are still needed. [Support and sign extension](quaternary_sign_lifts.md)

The [finite replay](../tests/test_quaternary_scalar_group_frames.py)
checks the design identities and the compressed Gram, including a
width-234 frame with 126 rows and all three coefficients present.

## Choosing the tail and a frame for the missing contrasts

Fix \(A>0\). On a relative-density-one set of widths \(N=2m\) with
\(m\) odd, the one-step Paley transfer above can keep its full donor
and satisfy the following additional condition. Write \(n=2N\),
\(q=G/2\), \(b=M/2\), and use all \(s=b\) donor rows. Put
\[
       \delta=q-b,\qquad d=N-\ell b=b+\ell\delta,\qquad
       p=(\ell-1)\delta .
\]
There are fourth-root matrices \(T\) of size \(d\)-by-\(b\) and
\(V\) of size \(d\)-by-\(p\) such that
\[
                    [T\ V]^*[T\ V]=dI_{b+p}.
\]
The fixed frame has \(N-d\) rows and \(d\le N/(\log N)^A\) for all
sufficiently large widths in this set. The last \(b\) columns of
the fixed rows have Gram \(\ell b I_b\); adjoining \(T\) makes
their column Gram \(NI_b\). There are \(p\) missing physical contrast
directions, and \(V\) supplies that many orthogonal columns perpendicular
to \(T\).

Here are the order and counting details for this simultaneous choice.
Take \(n\in[X,2X]\), \(L=\log X\), \(a_*=A+2\), and the parameters of
the [compatible-tail sieve](scalar_group_compatible_tail.md#which-tail-lengths-suffice).
In its notation \(w=2d\), \(M=2b\), \(G-M=2\delta\), and
\[
  \ell\asymp L^{a_*},\qquad
  d\asymp b\asymp X/L^{a_*},\qquad
  \delta\asymp X/L^{2a_*+2}\asymp d/L^{a_*+2}.
\]
Choose exponent \(B>a_*+2\). At each candidate \(d\), require
\(r_4(d)\ge d-d/(\log d)^B\). Then \(r_4(d)\ge d-\delta=b+p\)
for all large \(X\), since \(\log d\asymp L\). The density-one
theorem at the beginning of this note applies to even \(d\):
in the target class \(n\equiv4\bmod8\), \(N,b\equiv2\bmod4\) and
\(d=N-\ell b\equiv0\bmod4\). For the counting argument, mark as
bad the real lengths \(w\) divisible by four where the requirement
fails at \(d=w/2\). Throughout the range \(w\asymp X/L^{a_*}\)
their number is \(O_{A,B,E}((X/L^{a_*})L^{-E})\) for every fixed
\(E>0\), by covering the range of \(d\) by finitely many intervals
of comparable size. The same marking may be used on all candidate
targets \(4\mid n\), since \(4\mid w\) there as well.

In the notation \(B_0=X/L^{2a_*+2}\), \(U\asymp B_0/(\ell g)\)
for the original prime count, the sum of the weights of all
representations at any one \(w\), after excluding proper prime
powers, is
\(O_A((B_0/g)(\log\log X)^{O(1)})\). This is the upper sieve on
the two linear forms with \(w\) fixed. The excluded prime powers
have total weight \(o(XU)\). The weight lost to the bad marked
lengths is therefore
\[
 O_{A,B,E}\!\left(
   (X/L^{a_*})L^{-E}(B_0/g)(\log\log X)^{O(1)}
             \right)=o(XU).
\]
Outside \(o(X)\) admissible targets the original representations have
weight at least \(cU\) for a fixed \(c>0\). At most \(o(X)\) targets
lose more than \(cU/2\).
This gives relative density one also on restriction to \(n\equiv4\bmod8\).
The same argument works if the prime \(\ell\equiv3\bmod4\) is
chosen in the subclass \(7\bmod8\). [Multiplicity bound and the weighted count](scalar_group_compatible_tail.md#multiplicity-of-one-tail-length)

At a surviving width take any \(b+p\) rows of the frame at \(d\).
Its conjugate transpose gives \([T\ V]\). To identify the role of
these columns, let \(\mathcal C\) be the space of bulk inputs whose
sum in each physical group is zero, with zero tail. The prescribed
rows act on \(\mathcal C\) as \(\sqrt N\) times a partial isometry
of rank \(b(\ell-1)\). Indeed the full bulk is a scaled isometry
on contrasts in both directions, and selecting all rows of \(b\)
groups restricts its range to the corresponding contrast spaces.
The missing input space \(\mathcal K\) in \(\mathcal C\) consequently
has dimension \(q(\ell-1)-b(\ell-1)=p\). Its contrasts are also
orthogonal in the residual column Gram to every tail coordinate,
because the prescribed tail is constant within each occupied group.
[Bulk Gram on contrasts](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)

For example, fix an orthonormal basis of \(\mathcal K\) and let \(U_0\)
be the isometry having these basis vectors as columns. On contrast
inputs, the lower block can act by \(\sqrt{N/d}\,VU_0^*\).
This gives exactly the missing Gram \(N U_0U_0^*\) there and pairs
to zero with \(T\). The columns of \(V\) have fourth-root entries
in this chosen description of the contrast space. A physical
coordinate also has a group-constant component. The relevant
existence problem is to combine the two components into fourth-root
physical entries with all required inner products. The [physical
moment calculation](quaternary_group_contrasts.md#a-common-equation-for-all-physical-position-pairs)
gives a restriction directly in those coordinates.

There is a simple reason to choose \(T\) independently of the old
donor. In any completion the missing tail must obey \(T^*T=dI_b\).
Thus \(dI_d-TT^*\) is positive semidefinite with diagonal \(r=d-b\).
Every two distinct tail rows have inner product of modulus at most
\(r\), by a two-by-two principal minor. Fix any list of \(b\) words
of length \(b\) over the fourth roots. If two tail rows each differ
from the same word, up to an overall phase, in fewer than
\((b-r)/4\) coordinates, then after aligning their phases they
differ from each other in fewer than \((b-r)/2\) coordinates.
Their inner product would have real part greater than \(r\).
Since \(r/b\asymp L^{-2}\), at least \(r\) of the missing tails
must differ in at least \((b-r)/4\) coordinates from every listed
word up to phase. This applies in particular when the list is the
original donor basis.
