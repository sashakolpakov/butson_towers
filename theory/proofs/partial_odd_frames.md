# Completing prescribed Hadamard rows with a single denominator prime

Let \(m\) be odd, \(n=4m\), and let \(S\) consist of \(t\) mutually
orthogonal ordinary sign rows of length \(n\), where \(0<t<n\).
Fix any odd prime \(p\) and write \(R=\mathbb Z[1/p]\). The following
are equivalent.

1. There is an \(n\)-by-\(n\) matrix \(Y\) over \(R\) whose first
   \(t\) rows are the specified rows, whose entries all reduce to one
   modulo two, and with \(YY^{\mathsf T}=Y^{\mathsf T}Y=nI\).
2. There is a single row in the perpendicular space of the given rows
   all of whose coordinates are odd rational numbers with odd denominator
   (numerator and denominator both odd in lowest terms).
3. Either \(t\) is odd, or the componentwise product of the \(t\)
   given rows is nonconstant.

In particular, every seed of positive codimension \(b=n-t\) with
\(8\nmid b\) admits the completion in (1). Every seed admits one
after dropping at most one prescribed row. For \(t=0\) the
[quaternion construction](odd_denominator_frames.md) already gives
the result, with an explicit bound for its denominator. For \(t=n\)
the input is an ordinary Hadamard matrix.

## The parity test

Negate columns so the first row of \(S\) is all plus. We undo these
negations at the end. For even \(t\) this leaves every column product
unchanged. Write \(D=\{v\in\mathbb Z^n:\sum v_j\in2\mathbb Z\}\)
and \(L=D\cup(\tfrac12\mathbf1+D)=D_n^+\).
Each \(x_i=S_i/2\) belongs to \(L\). Give the rational space the form
\((x,y)_m=x\cdot y/m\), for which the \(x_i\) are orthonormal.

Their reductions modulo \(mL\) span a totally isotropic subgroup
for the ordinary dot product. Choose a self-dual subgroup \(C\)
containing this span. To see such a choice exists even at prime
powers, split the problem by the Chinese remainder theorem. Over
\(\mathbb Z/\ell^a\) with \(\ell\) odd, \(L\) is split of rank \(2s=n\).
A primitive vector of the isotropic subgroup splits off a hyperbolic
plane, reducing the extension to rank \(2s-2\). If the subgroup lies
in \(\ell L\) and \(a\ge2\), divide it by \(\ell\) and reduce modulo
\(\ell^{a-2}\). Extend the resulting isotropic subgroup to \(C'\)
there. The subgroup of \(\ell z\) such that
\(z\bmod\ell^{a-2}\in C'\) is isotropic and has size \(\ell^{as}\),
which makes it self-dual. Exponents zero and one start this induction.
At \(m=1\) the quotient is trivial.
[Details of the construction](orthogonal_lattice_sampling.md).

Let \(M\) be the preimage of \(C\) in \(L\), with form \((\, ,\,)_m\).
It is positive definite, integral and unimodular. The orthonormal
vectors \(x_1,\ldots,x_t\) split it integrally as \(I_t\perp K\).
At two, \(M\) and \(L\) span the same 2-adic lattice because their
index is odd. The residual lattice \(K\) is even exactly when
\(z=\sum_i x_i\) is characteristic in \(M\): the condition means
\((z,v)_m\equiv(v,v)_m\bmod2\) for every \(v\), which already
holds on \(I_t\). Since \(m\) is odd, the characteristic condition
can be tested on \(L\) at two, using its ordinary dot product.

In \(L\otimes\mathbb Z_2\), the characteristic vectors \(z\) are the
integer-coordinate vectors with all coordinates of the same parity
and \(\sum_j z_j\equiv 2m\bmod4\). Indeed the elements \(e_i-e_j\)
and \(e_i+e_j\) generate \(D\); they require \(z_i-z_j\) and
\(z_i+z_j\) to be even. The additional test against \(\mathbf1/2\)
is precisely the sum condition. Here \(\sum_j z_j=2m\) because
all rows except the first sum to zero. Each coordinate of \(z\)
is \(t/2\) minus the number of negative entries in its column.
Consequently \(K\) is even exactly when \(t\) is even and all column
products agree. In particular this parity is independent of the choice
of \(C\). Positive definite even unimodular lattices have rank
divisible by eight, so at other positive codimensions \(K\) is odd.
[Elkies, characteristic norms and the rank congruence](https://arxiv.org/pdf/math/9906019#page=3).

If \(K\) is even, consider any proposed perpendicular row \(y\) with
odd 2-adic unit entries. Orthogonality to the first row gives
\(\sum_j y_j=0\). Thus \(v=y/2\) belongs to \(\mathbf1/2+D\otimes
\mathbb Z_2\): the entries of \((y-\mathbf1)/2\) are integral at
two and their sum is \(-n/2=-2m\). Its orthogonality to all \(x_i\)
places \(v\) in \(K\otimes\mathbb Z_2\). But its squared norm for
\((\, ,\,)_m\) is odd, since every odd 2-adic unit has square one
modulo eight and \(n=4m\). This contradiction proves (2) implies (3).
For example, repeat the four columns of \(H_4\) each \(m\) times.
When \(m>1\) is odd these four sign rows admit no further perpendicular
row of odd 2-adic units, despite their arbitrarily large width.

## Completing the odd residual lattice

Suppose \(K\) is odd and \(b=\operatorname{rank}K\).
The positive definite odd unimodular lattices of rank \(b\) form one
genus, containing the standard lattice \(I_b\).
[Chenevier, section 6.2](https://arxiv.org/pdf/2410.18788#page=32).
This genus is one spinor genus for \(b\ge3\), by Corollary 7.12 of
Chenevier with ambient lattice \(K\) and saturated subgroup \(A=0\).
The rank hypothesis reads \(0\le b-3\), the discriminant group is
trivial, and the inertial genus here is the ordinary genus.
The fixed-prime neighbor theorem then connects \(K\) to \(I_b\) by a
chain of \(p\)-neighbors for every odd \(p\), since \(p\nmid\det K=1\).
For \(1\le b\le 2\) the integral lattice is already \(I_b\).
[Fixed-prime connectivity, section 1.3](https://arxiv.org/pdf/2104.06846#page=4) ·
[Spinor genus, Corollary 7.12](https://arxiv.org/pdf/2104.06846#page=35) ·
[Griess, small ranks](https://sites.lsa.umich.edu/rlg/wp-content/uploads/sites/1335/2024/09/uniqe8.pdf).

Two \(p\)-neighbor lattices in the same rational space become
identical when \(p\) is inverted. The chain can be realized in the
space of \(K\), so \(K\otimes R\) has an orthonormal basis
\(u_1,\ldots,u_b\). This is a terminating construction. The genus
has finitely many classes; enumerate \(p\)-neighbors breadth first
and test for the standard class by its \(2b\) unit vectors. The
isometries along the chain transport a standard basis back to
\(K\otimes R\). This argument gives no uniform length bound. For
each *fixed* residual lattice of rank at least three, Chenevier's
Theorem A additionally gives a direct neighbor in the standard class
at every sufficiently large prime. In that regime the basis can
be chosen in \(p^{-1}K\).
[Direct-neighbor asymptotic, Theorem A](https://arxiv.org/pdf/2104.06846#page=4).

Take an exponent \(e\) such that \(p^e u_j\in K\subset L\) for
all \(j\). Its ordinary squared norm is \(mp^{2e}\), which is odd,
so each \(p^e u_j\) lies in \(\tfrac12\mathbf1+D\). The rows
\(2u_j\) therefore have entries in \(R\) with odd numerators. Appending
them to the \(2x_i\) gives \(YY^{\mathsf T}=4mI\). The matrix is
square and invertible, so its column Gram has the same value.
Undo the initial column negations. This proves (3) implies (1);
(1) implies (2) by taking any new row.

For every sufficiently large \(n=4m\) with \(m\) odd, the
[partial-row join](partial_row_join.md) supplies at least
\(n/2-O_\epsilon(n^{17/30+\epsilon})\) mutually orthogonal sign
rows. In that join we choose \(a\) rows from a Hadamard matrix of
larger order. Among two such subsets differing by one row, the ratio
of their column products is the nonconstant product of two distinct
orthogonal rows. At least one selection therefore makes the column
products of the join nonconstant, retaining all \(a\) prescribed rows.

The same bound for the number of ordinary sign rows holds at every
sufficiently large multiple of four. Write \(n=2^s4u\) with \(u\)
odd. If \(s+2\) meets the [dyadic existence bound](symmetric_hadamard_orders.md)
for \(u\), use the full ordinary matrix. Otherwise, as \(n\) grows we
have \(u\to\infty\) and \(s=O(\log u/\log\log u)\); bounded \(u\)
would have a bounded dyadic threshold. Tensor the odd-parameter
completion with the Sylvester matrix of order \(2^s\). The error in
the number of sign rows is then \(O_{\epsilon'}(2^s
u^{17/30+\epsilon'})=O_\epsilon(n^{17/30+\epsilon})\) on taking
\(0<\epsilon'<\epsilon\), since \(2^s=u^{o(1)}\). The denominator
prime remains the one prescribed in advance.

## One denominator line with prescribed rows

Let \(4\mid n\), let \(S\) have \(t\ge1\) prescribed rows, and put
\(b=n-t\ge3\). Suppose that for one odd prime \(q\nmid n\) there is
a completion \(Y\) over \(\mathbb Z[1/q]\) as in (1). Then for every
sufficiently large prime \(p\nmid 2n\) there is an odd integer matrix
\(M\) with
\[
 MM^{\mathsf T}=np^2I_n,\qquad
 M_{1:t,*}=pS,\qquad \operatorname{rank}_{\mathbb F_p}(M\bmod p)=1 .
\]
Thus \(M/p\) keeps the given sign rows and all its denominators are
carried by one line. At \(n=4m\) with \(m\) odd, condition (3) is
necessary and sufficient for the rational completion hypothesis.
The bound on \(p\) may depend on the seed. At \(b=1,2\) the
unimodular complement constructed below is already \(I_b\) by the
small-rank classification, giving an integral completion.

Work with the **columns** \(v_j\) of \(Y\). Give \(\mathbb Q^n\) its
ordinary dot product. At \(q\) take the lattice with basis \(v_j\),
and at all other primes take the standard lattice. Their intersection
in \(\mathbb Q^n\) is a unimodular lattice \(L_*\). At \(q\) the
Gram \(nI_n\) is unimodular of square determinant, hence isometric
to the standard form over \(\mathbb Z_q\) at this odd prime.
Each \(v_j\) is characteristic since its coordinates at two are odd.
Moreover,
\[
                  n e_i=\sum_{j=1}^n S_{ij} v_j \qquad (1\le i\le t).
\]
This places \(e_i\) in the local lattice at \(q\), since \(n\) is a
unit there. It belongs to the standard lattice at every other prime.
Splitting off these \(t\) orthonormal units gives \(L_*=I_t\perp K_*\),
where \(I_t=\bigoplus_{i=1}^t\mathbb Z e_i\).
The complement is positive definite and unimodular, with standard
completion at two. It is therefore odd and lies in the genus of
\(I_b\). [Belolipetsky and Gan, Proposition 6.1](https://arxiv.org/pdf/math/0307195#page=12)

For a lattice \(K\) in this genus, let \(r_S(K)\) count ordered
characteristic frames \(v_1,\ldots,v_n\) in \(I_t\perp K\) with
Gram \(nI_n\) and \(e_i\cdot v_j=S_{ij}\) for \(i\le t\).
In particular \(r_S(K_*)>0\). If \(J\) is a \(p\)-neighbor of \(I_b\)
isometric to \(K_*\), transport the frame by the identity on \(I_t\)
and by the isometry on \(K_*\). Assembling its vectors as columns and
multiplying by \(p\) gives \(M\). Indeed \(I_t\perp J\) is a
\(p\)-neighbor of \(I_n\), and the frame spans its completion at \(p\)
by its unit Gram determinant. Reduction after multiplication by \(p\)
has rank one.

In fact, if \(B_{1,S}(n,p)\) counts the matrices in the display above,
then
\[
 B_{1,S}(n,p)=\sum_{J\text{ a }p\text{-neighbor of }I_b} r_S(J).
\]
For the reverse direction apply the
[neighbor bijection](theta_neighbor_coefficient.md) to the transpose
of \(M\). The columns \(v_j=M_{*j}/p\) determine a unique neighbor
of \(I_n\). The displayed identity for \(n e_i\) puts each \(e_i\)
in this neighbor at \(p\), and it is standard away from \(p\). Hence
the neighbor splits as \(I_t\perp J\), with \(J\) a \(p\)-neighbor
of \(I_b\). Transposition returns the specified rows in their original
order.

Let \(d_{p,b}\) count all \(p\)-neighbors of \(I_b\). Its genus is a
single spinor genus by Corollary 7.12 with \(A=0\), since \(I_b\)
is odd unimodular and \(b\ge3\). Theorem A therefore gives
\[
 \lim_{p\to\infty}\frac{B_{1,S}(n,p)}{d_{p,b}}
 =\frac{\sum_{[K]\in\operatorname{Gen}(I_b)} r_S(K)/|O(K)|}
        {\sum_{[K]\in\operatorname{Gen}(I_b)} 1/|O(K)|}>0 .
\]
The sums run over isometry classes. [Chenevier, Theorem A](https://arxiv.org/pdf/2104.06846#page=4) ·
[Corollary 7.12](https://arxiv.org/pdf/2104.06846#page=35)

For the signed level-eight
coefficient, first change column signs so that the first row of \(S\)
is all plus. The first row of \(M\) then sums to \(pn\). Orthogonality
modulo four of its odd rows gives every row sum \(s_i\equiv0\bmod4\).
Since \(\sum_i s_i^2=n^2p^2\), each marked matrix has Fourier weight
\((-1)^{n/4}2^{-n^2/2}\). The marked coefficient is this scalar
times \(B_{1,S}(n,p)\). To impose the marked rows by finite residue
tests, require \(M_{ij}\equiv0\bmod p\) and
\(M_{ij}\equiv pS_{ij}\bmod4\) for \(i\le t\). The norm at the target
then forces their quotients by \(p\) to be the prescribed signs.

At every sufficiently large multiple of four, the preceding
partial-row construction supplies a rational completion retaining
\(t\ge n/2-O_\epsilon(n^{17/30+\epsilon})\) ordinary rows, with
\(b\ge3\) after choosing \(t\) near \(n/2\). Choose \(q\nmid 2n\)
for that construction. At orders requiring a Sylvester tensor,
apply the marked-neighbor theorem to the resulting rational frame
at the full order. This gives the same number of prescribed sign
rows and exactly one denominator line for every sufficiently large
\(p\) at that order.

## Keeping sign columns as well

Suppose first that the residual rank \(b=n-t\) is odd and squarefree,
with \(b\ge5\). In the one-line completion we may require any one
specified column to consist entirely of signs. To see this, write \(u\)
for the \(K_*\)-component of that column \(v_j\). Its squared norm is
\(b\), since the first \(t\) coordinates of \(v_j\) are signs. It is
characteristic in \(K_*\), and it is primitive since \(b\) is squarefree.
In \(I_b\) the all-ones vector has these same properties. We can
therefore mark the rank-one lattice \(\langle b\rangle\) by these two
embeddings. The neighbor argument with marked embeddings is given below.
It sends \(u\) to the all-ones vector while preserving the \(t\) rows.

At every sufficiently large \(4\mid n\) we can arrange **two** entire
sign columns simultaneously with \(n/2-O_\epsilon(n^{17/30+\epsilon})\)
entire sign rows, with the same rank-one denominator at every sufficiently
large prime. Start with a rational frame \(Y\) above having \(t_0\sim n/2\)
specified sign rows \(S_0\), retaining at most \(n/2\) of them.
Choose any column \(j\). For \(r_{jk}=(S_0^{\mathsf T}S_0)_{jk}\),
\[
           \sum_{k\ne j}r_{jk}^2=t_0(n-t_0),
\]
by \(S_0S_0^{\mathsf T}=nI\). Hence there is a second column \(k\)
with \(r_{jk}=O(\sqrt n)\). The two columns agree on
\((t_0+r_{jk})/2\) of the prescribed rows and differ on the rest.
Both sets have size \((1/4+o(1))n\).

With \(t\) retained rows, write \(r\) for the dot product of the two
retained columns. Set \(L_+=(n-t-r)/2\) and \(L_-=(n-t+r)/2\).
Dropping an agreeing row increases only \(L_+\) by one, and dropping
a disagreeing row increases only \(L_-\) by one. We can make both
lengths odd and squarefree and make them coprime by dropping
\(O(\sqrt n\log n)\) rows. Here are the details. Independently choose
each length uniformly among the first \(H=\lceil\sqrt n\log n\rceil\)
odd integers at least its initial value. All these choices are attainable
and below \(n\) for large \(n\). For an odd integer \(d\), the chance
that it divides one choice is at most \(1/d+1/H\). Sum over square
divisors \(d^2\) of either choice with \(3\le d\le\sqrt n\), and over
common divisors \(d\) with \(3\le d\le n\), in both sums using odd \(d\).
The total failure probability is at most
\[
 3\sum_{d\ge3,\ d\ {\rm odd}}d^{-2}
       +O\!\left(\frac{\sqrt n+\log n}{H}+\frac n{H^2}\right)
 \ \le\ \frac56+o(1).
\]
For the last inequality the sum is at most \(1/9+1/6\) by integration.
This row loss is smaller than the error in the stated row bound.

Reorder the retained rows of \(Y\) to the front, and form \(I_t\perp K_*\)
as above. The residual vectors \(u,v\) of columns \(j,k\) are characteristic
of squared norm \(b=n-t\) and have dot product \(-r\). Since \(K_*\) is
unimodular, characteristic vectors agree modulo \(2K_*\).
Thus \(z_\pm=(u\pm v)/2\) belong to \(K_*\). They are orthogonal and
have squared norms \(L_\pm\). Their span over \(\mathbb Z\) gives a
saturated embedding of \(A=\langle L_+\rangle\perp\langle L_-\rangle\)
in \(K_*\), since the square of the index in its saturation divides
the squarefree determinant \(L_+L_-\). In \(I_b\), embed \(A\) by the
indicator vectors of two disjoint blocks of lengths \(L_+,L_-\).
They partition the \(b\) coordinates and give another saturated embedding.

For both the one-column and two-column claims we use Chenevier's
Theorem 7.10 for these marked embeddings in rank \(b\). Their orthogonal
complements are even because the marked span contains a characteristic
vector on either side (\(u\) and the all-ones vector). Their discriminant
groups are anti-isometric to that of \(A\) by primitive unimodular
gluing. These groups have odd order. On such a group the homogeneous
quadratic refinement of the discriminant pairing is unique, since
\(2q(x)=(x,x)\) and \(q(x)\) has odd order. The embeddings therefore
have the same parity type, including the quadratic condition on their
gluing maps. The discriminant group of \(A\) is cyclic in each case.
Hence \(\operatorname{rank} A+g(\operatorname{res} A)\le3\le b-2\),
where \(g\) is the minimum number of generators. Corollary 7.12 gives
a single spinor genus for the marked orthogonal complement and rank
at least three. [Chenevier, Lemmas 7.4–7.6](https://arxiv.org/pdf/2104.06846#page=32) ·
[Theorem 7.10 and Corollary 7.12](https://arxiv.org/pdf/2104.06846#page=34)

It follows that for every sufficiently large prime \(p\nmid 2n\det A\),
some \(p\)-neighbor of \(I_b\) contains the chosen copy of \(A\) and is
isometric to \(K_*\) by an isometry respecting that copy pointwise under
the specified identifications. Extend this isometry by the identity on
\(I_t\). In the two-column case, \(u\) and \(v\) become the sum and
difference of the block indicators, both sign vectors. The first \(t\)
entries of both columns retain their original signs. Transferring the
full frame to this one neighbor gives \(\operatorname{rank}(M\bmod p)=1\)
as before. The rank and sign claims refer to \(M\bmod p\) and the indicated
rows and columns of \(M/p\), respectively.

It remains to make the other rows integral.
The following fixed seed shows that this can be impossible while
all its given rows are kept.

## An exact completion at denominator three

At order 20 use the eight sign rows encoded below by the bit masks
of their negative entries. Their column products are nonconstant.
Exhaustion of all sign words with first coordinate plus finds none
orthogonal to all eight. The twelve strings encode the rows of an
integer matrix \(F\) with odd entries: a digit \(d\) represents
\(2d-7\). The appended rational rows are \(F/3\). The replay checks
both full Gram matrices with integer arithmetic.

~~~python
masks = [0, 0x8de2a, 0xb7560, 0xdad18, 0xd19a6, 0x62c6e,
         0x4f8f0, 0xbaac2]
strings = """
43341645654225253132
40341345354522523465
64430132423555554342
46044345624522523432
43314315357555223432
43344342651555220435
46314342354225523165
73314642324522253435
64163435123255224345
43644345324525523105
43344372354552226132
43344612351525526432
""".split()
seed = [[1 - 2 * ((mask >> j) & 1) for j in range(20)]
        for mask in masks]
assert not any(all((word ^ mask).bit_count() == 10 for mask in masks)
               for word in range(0, 1 << 20, 2))
numerator = [[3*x for x in row] for row in seed]
numerator += [[2*int(d)-7 for d in word] for word in strings]
assert all(len(row) == 20 for row in numerator)
for rows in (numerator, list(zip(*numerator))):
    for i, x in enumerate(rows):
        for j, y in enumerate(rows):
            assert sum(a*b for a, b in zip(x, y)) == 180*(i == j)
~~~
