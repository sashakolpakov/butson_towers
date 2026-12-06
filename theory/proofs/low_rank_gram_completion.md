# Exact singular values at a prescribed Hadamard order

Let \(n\) be divisible by four. We ask how many of the singular values
of a single invertible \(n\times n\) sign matrix can be made exactly
\(\sqrt n\). A Hadamard matrix would give all \(n\).

**Theorem.** For every sufficiently large such \(n\) there is an invertible
symmetric sign matrix \(Z\) with
\[
 \operatorname{rank}(Z^2-nI)\le n^{4/5+o(1)}.
\]
Each of \(+\sqrt n\) and \(-\sqrt n\) is an eigenvalue of multiplicity
at least \(n/2-n^{4/5+o(1)}\). Without the symmetry requirement, a
different construction gives
\(\operatorname{rank}(Z^{\mathsf T}Z-nI)\le n^{3/4+o(1)}\).
The exponents describe upper bounds as \(n\) tends to infinity through
all multiples of four. [Proof of the second bound](paley_gram_defect.md)

For the symmetric bound we first construct a slightly larger ternary
square whose rows are orthogonal with squared length *exactly* \(n\).
The placement of its zeros lets us fill them with signs at low rank.
Deleting the extra coordinates then costs at most one dimension per
coordinate from each eigenspace. Starting with a larger Hadamard
matrix would give the wrong squared length.

## Three weights at one order

Take a sufficiently large power of two \(r\). Robinson's orthogonal
design of order \(r\) has four coefficients of weight one and two of
each weight \(2,4,\ldots,r/4\). Normalize one unit coefficient to the
identity by a common right signed permutation. The others are skew and
pairwise anticommute by the design identity. Let \(T\) be the product
of the three other unit coefficients. Then \(T=T^{\mathsf T}\),
\(T^2=I\), and \(T\) anticommutes with each remaining skew coefficient
\(K\). Consequently \(T\) and the matrices \(KT\) are symmetric and
pairwise anticommute. Their supports are still disjoint. Each squares
to its weight times \(I\), and each has trace zero since another
invertible member conjugates it to its negative. Their weights are one
copy of \(1\) and two copies of \(2,4,\ldots,r/4\), with total \(r-3\).
[Robinson, Lemma 3.2, p. 303](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/604A800E7E57C5C72A52BB7916AD3263/S0004972700023327a.pdf#page=7)

Let \(H_h,H_b\) be symmetric Hadamard matrices and put \(a=hb\).
The three symmetric matrices
\[
 A=H_h\otimes H_b,\qquad B=H_h\otimes I_b,\qquad C=I_h\otimes H_b
\]
commute. Their squares are \(aI,hI,bI\), respectively. Tensor each
chosen outer coefficient with one of \(A,B,C\), and add the tensors.
The resulting symmetric ternary matrix \(W\) has trace zero. Its
square is scalar because the cross terms cancel in pairs. If the outer
weights assigned to the three matrices have sums \(z,u,y\), then
\(W^2=(az+hu+by)I\).

Write \(|D|\) for the entrywise absolute value of a matrix \(D\).
The support matrices \(|A|,|B|,|C|\) have ranks \(1,b,h\).
In each of the three groups the sum of the unsigned outer coefficients
has rank at most \(r\). Disjoint supports therefore give
\[
  \operatorname{rank}|W|\le r(1+b+h).
\]

## Choosing the inner orders

Choose dyadic \(n^{3/5}\le r<2n^{3/5}\) and a Paley order
\(h=2(5^j+1)\asymp n^{1/5}\) with \(j\ge1\). These orders have
bounded successive ratios and \(h=4s\) with \(s\) odd. Paley's symmetric
conference matrix of order \(5^j+1\) gives a symmetric Hadamard matrix
of order \(h\) by the type II construction. [Paley](https://doi.org/10.1002/sapm1933121311)

We also need a dyadic \(Q=Q(n)=n^{o(1)}\), divisible by four, such
that every positive multiple of \(Q\) up to \(2n\) is a symmetric
Hadamard order. For each odd \(q\le 2n\), the symmetric dyadic-order
theorem gives a symmetric Hadamard matrix of order \(2^{e(q)}q\).
Its uniform bound \(e(q)\le 2^{O(3^{\log^* q})}\) is \(o(\log n)\)
over this range, after accommodating finitely many small \(q\).
Take \(Q\) to be two raised to the maximum of these exponents and two.
Tensoring with a Walsh matrix gives every required multiple.
[Symmetric dyadic-order theorem and proof](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Take the least \(b=Qj'\) at or above \((n+32n^{4/5})/(rh)\) with
\(\gcd(j',s)=1\). To see how far we must go, put \(k=\omega(s)\).
In an interval of length \(D\), inclusion-exclusion counts the integers
coprime to \(s\) with error at most \(2^k\) around \(D\varphi(s)/s\).
As \(\varphi(s)/s\ge2^{-k}\), an interval of length \(2\cdot4^k+2\)
suffices. The product of \(k\) distinct primes is at least \(k!\),
so \(4^k=n^{o(1)}\). It follows that \(b\asymp n^{1/5}\), that
\(\gcd(b,s)=1\), and that \(b\) belongs to the symmetric grid. Put
\(R=rhb=ra\). We have
\[
 32n^{4/5}\le R-n\le 32n^{4/5}+rhQ(2\cdot4^k+3)
                   \le n^{4/5+o(1)}.
\]
In particular \(a\le 2n^{2/5}\) for all sufficiently large \(n\).

## Paying the exact weight

Let \(P\) be the least dyadic integer at least \(2b\), and set
\(M=bP/4\). We seek \(n=az+hu+bPv\) with an even \(z\),
\(0\le u<2b\), and \(0\le v<s\). On dividing by four this becomes
\[
 n/4=s(bz+u)+Mv.
\]
Since \(s\) is odd and coprime to \(b\), let \(c\) be the least
nonnegative residue of \(s^{-1}(n/4)\) modulo \(M\).
Take \(u=c\bmod 2b\). The congruence
\[
 z\equiv(c-u)/b\pmod {P/4}
\]
then prescribes an even residue modulo an even modulus. Choose its
largest representative at most \((n-hu)/a\). This representative is
positive for large \(n\), since \(n/a\asymp r\) and \(P=O(b)\).
The difference \(n-az-hu\) is a nonnegative multiple of \(bP\)
strictly less than \(aP/4\). Its quotient \(v\) is therefore less
than \(h/4=s\).

It remains to realize these three integers with disjoint design
coefficients. Let \(L\) be the least power of two at least \(Ps\).
Reserve one coefficient of each weight \(1,2,\ldots,L/2\), where
only powers of two occur. The binary digits of \(u<P\) and \(Pv<L\)
use disjoint parts of this reserve. Assign the former to \(B\) and
the latter to \(C\). Since \(P<4b\), we have \(L\le2a\), and
\(L<r/4\) for large \(n\).

After removing the reserve, the weights have total \(r-L-2\).
They include one copy of each power of two from \(2\) through \(r/4\).
These already form all even sums through \(r/2-2\). Each remaining
weight is at most \(r/4\), so adjoining it extends this interval of
even sums by its full weight. Finally,
\[
 R-n\ge32n^{4/5}\ge a(L+2)
\]
for large \(n\), by \(L\le2a\) and \(a\le2n^{2/5}\).
Thus \(z\le n/a\le r-L-2\). Assign a subset of this remaining list
with sum \(z\) to \(A\), and omit all unused coefficients. This yields
the promised trace-zero matrix \(W\) of order \(R\) with \(W^2=nI_R\).

## Filling, cropping and restoring invertibility

Fill every zero in \(W\) with \(+1\). The added matrix \(J_R-|W|\)
has rank \(t\le1+r(1+h+b)\). Both eigenspaces of \(W\) have dimension
\(R/2\), since \(W^2=nI_R\) and its trace is zero. Intersect each
with the kernel of the added matrix and with the coordinate space
vanishing on any \(d=R-n\) prescribed indices. The surviving vectors
restrict to eigenvectors of the principal sign square obtained by
deleting those indices. For each sign at least \(R/2-t-d\) such
directions survive. In particular the Gram defect has rank at most
\(d+2t\).

If the sign square has nullity \(l>0\), choose a nonsingular principal
minor of order \(n-l\). Such a minor exists because the sum of the
principal minors of that order is the product of the nonzero
eigenvalues. Vary the \(l\) complementary diagonal signs. The
determinant is multilinear in them, with nonzero top coefficient
equal to the chosen principal minor. Some assignment in
\(\{-1,1\}^l\) therefore gives an invertible square. Changing these
diagonals loses at most \(l\) dimensions of each protected eigenspace.
Here \(l\le d+2t\), \(d\le n^{4/5+o(1)}\) and
\(t=O(n^{4/5})\), proving both symmetric bounds.

The remaining problem is to make the exceptional directions exact while
keeping every entry a sign. Even a defect of rank two can obstruct a
repair that fixes all previously exact directions. [Fixed-action repair
and obstruction](low_rank_fixed_action.md) · [Exact finite checks of the
construction](../tests/test_low_rank_gram_completion.py)

## A filling with controlled operator norm

The symmetric construction also bounds the largest singular value on
the same invertible sign square. For every prescribed function
\(M=M(n)\to\infty\) with \(M=n^{o(1)}\), one may require
\[
                 \|Z\|_{\rm op}\le (1+1/M)\sqrt n
\]
while keeping the defect rank \(n^{4/5+o(1)}\). This holds for every
choice of the \(d=R-n\) principal indices deleted from the stated donor.

Let \(g=\max(h,b)\). Choose a dyadic \(\ell=n^{o(1)}\) at least a
sufficiently large constant times \(M^2(1+dg/n)\). This is possible
since \(d\le n^{4/5+o(1)}\) and \(g\asymp n^{1/5}\). For each
\(s\in\{h,b\}\), partition its indices into \(\ell\) groups as equally
as possible and let \(D_s\) repeat a symmetric Walsh matrix of order
\(\ell\) on those groups. If \(U\) is the group indicator matrix, then
\(D_s=U H_\ell U^{\mathsf T}\). In particular
\[
 \operatorname{rank}D_s\le\ell,\qquad
 \|D_s\|_{\rm op}\le \lceil s/\ell\rceil\sqrt\ell.
\]

There are three kinds of holes in the outer tiles. Use the following
inner matrices to fill them, retaining every prescribed sign of \(W\).

| Outer tile | Inner fill |
|---|---|
| No coefficient used | \(D_h\otimes H_b\) |
| Coefficient assigned to \(B\) | \(D_h\otimes(H_b-\operatorname{diag}H_b)\) |
| Coefficient assigned to \(C\) | \((H_h-\operatorname{diag}H_h)\otimes D_b\) |

Here \(\operatorname{diag}\) keeps the diagonal and zeros the other
entries. Each fill has precisely the required support, rank
\(O(\ell g)\), and operator norm \(O(\sqrt{ag/\ell})\).
Use the signed sum of the available outer coefficients in each kind.
Each such sum has norm equal to the square root of its total weight
by anticommutation. The three omitted unit coefficients of the
original design also leave full blank tiles. After multiplication by
\(T\), these three signed permutations are skew since they commute
with \(T\) before multiplication. Their unsigned supports are symmetric
permutations. Use these separately with the first inner fill.
The supports partition the holes because Robinson's full list has
total weight \(r\).

Write \(F\) for the entire added matrix. Since a tile outside the
dense group loses at least \(a-g\) entries per inner row,
\((r-z)(a-g)\le d\). The triangle inequality over the three kinds and
the three individual permutations therefore gives
\[
 \operatorname{rank}F=O(r\ell g)=n^{4/5+o(1)},\qquad
 \|F\|_{\rm op}=O\!\left(\sqrt{dg/\ell}\right)
       \le \frac{\sqrt n}{2M}.
\]
After the principal crop, the earlier kernel intersection gives the
same eigenvalue multiplicities up to this rank cost. Restoring
invertibility by changing complementary diagonal signs adds at most
two to the operator norm. This proves the bound for \(Z\).
It also gives \(|\det Z|\ge n^{n/2}\exp(-n^{4/5+o(1)})\): after the
exact eigenvalue factors are removed, the remaining monic integer
factor of the characteristic polynomial has nonzero integer constant
term. For nonsquare \(n\), the exact factors occur in conjugate pairs.

A sign choice within this family gives a quantitative energy bound.
Let \(A\) and \(F_1\) denote the two cropped matrices, and let \(B_1\)
be the deleted panel of \(W\) on retained rows. Thus
\(P=B_1B_1^{\mathsf T}=nI-A^2\) has rank at most \(d\) and
\(0\le P\le nI\). Replace \(F_1\) by \(\eta U F_1 U\), where \(U\)
is diagonal with independent uniform signs and \(\eta\) is one further
independent sign. This preserves the filling, rank and operator norm.
With \(K=UF_1U\), the Gram error is \(-P+K^2+\eta(AK+KA)\).
Now \(\|K\|_F^2\le nd\), and \(\|K^2\|_F^2=o(n^2d)\) by the
operator bound. Averaging over \(\eta\) removes the mixed term.
Also \(\operatorname{tr}(PK^2)\ge0\) and
\(\|P\|_F^2\le n^2d\). For the remaining term,
\[
 \mathbb E\|AK+KA\|_F^2
   =2\mathbb E\operatorname{tr}(A^2K^2)
        +2\mathbb E\operatorname{tr}(AKAK)
   \le 2n^2d+O(n^2).
\]
In the second trace only terms with the four indices paired survive
the sign average. The pairing with factor \(A_{ij}^2(F_1)_{ij}^2\)
vanishes by disjoint support. Each of the other two pairings has at
most \(n^2\) terms of size one. As \(d\to\infty\), some assignment
therefore has squared Gram error at most \((3+o(1))n^2d\).
To restore invertibility changes the cropped matrix by a diagonal
matrix of norm at most two and Frobenius norm at most \(2\sqrt n\).
The resulting change of the Gram matrix is \(O(n)=o(n\sqrt d)\)
in Frobenius norm, so the same leading bound holds.

One can also isolate the leading contribution to this energy by choosing
the first inner donor to be a symmetric Bush-type matrix of order
\(h=4v^4\asymp n^{1/5}\), with \(v\) odd. Its \(\sqrt h\) classes have
constant diagonal blocks and zero row and column sums in the remaining
blocks. Thus \(H_h\) acts by \(\sqrt h\) on class-constant vectors.
Choose \(D_h\) by grouping whole Bush classes into \(\ell\) groups as
evenly as possible. Since \(\ell=n^{o(1)}\ll\sqrt h\), the group sizes
are \(O(h/\ell)\) and the preceding norm and rank bounds still hold.
We now also have \(H_hD_h=D_h H_h\).
Choose \(b\) on the same coprime grid, replacing the lower target
\(n+32n^{4/5}\) for \(rhb\) by \(n+n^{4/5}\log n\). The weight proof
still applies, with \(n^{4/5}\log n\le d\le n^{4/5+o(1)}\).
[Muzychuk and Xiang's Bush-type construction](https://arxiv.org/abs/math/0501026)

Let \(F_0\) consist of the wholly blank tiles filled using the omitted
*symmetric* outer coefficients. Each of those coefficients anticommutes
with the three used groups, while \(D_h\otimes H_b\) commutes with their
inner matrices. Hence \(WF_0+F_0W=0\) before the crop. The remaining
fill has at most \(a(u+y+3)=O(n^{4/5})=o(d)\) entries per row.
Its contribution to the anticommutator with the cropped donor has
Frobenius norm at most \(2\sqrt n\,\sqrt{R\,o(d)}=o(n\sqrt d)\).
The anticommutator of the crops of \(W,F_0\) is the negative sum of
the two cross products through the deleted sites. Each is bounded in
Frobenius norm by \(\sqrt n\,d\), since each deleted column of \(F_0\)
has at most \(d\) entries. The entire cropped fill has squared term
of Frobenius norm \(o(\sqrt n)\sqrt{nd}=o(n\sqrt d)\).
With \(B_1\) the erased panel, we have proved
\[
 \|Z^2-nI+B_1B_1^{\mathsf T}\|_F=o(n\sqrt d).
\]
This also holds after the diagonal invertibility correction. If \(C_1\)
is the deleted principal square, \(B_1^{\mathsf T}B_1=nI_d-C_1^2\)
and \(\|C_1\|_F^2\le d^2\). Therefore
\(dn^2-2nd^2\le\|B_1B_1^{\mathsf T}\|_F^2\le dn^2\). The resulting
symmetric signs have squared Gram error \((1+o(1))n^2 d\), with the
lost panel accounting for the leading term. The square still requires
a correction there to become Hadamard. [Exact anticommutator and energy checks](../tests/test_low_rank_gram_completion.py)
