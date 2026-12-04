# Modular Hadamard matrices at every sufficiently large multiple of four

**Theorem.** Fix \(0<\theta<5/24\). For every sufficiently large
multiple of four \(n\), there are a power of two \(K\ge n^\theta\) and
a symmetric nonsingular sign matrix \(Y\) of order \(n\) such that
\[
                            Y^2\equiv nI\pmod K.
\]
A signed permutation of its columns gives a skew modular Hadamard
matrix. The proof assembles a prescribed number of Paley cores whose
sizes add to \(n\). It applies directly to every admissible residue.
[Proof from independent Paley cores](independent_paley_cores.md).

There is a second conclusion about ordinary inner products. At all
sufficiently large multiples of four one can choose a symmetric,
nonsingular sign matrix with modulus \(K\ge n^{1/20}\) and expected
squared Gram error \(O_\epsilon(n^{431/150+\epsilon})\), for any
fixed \(\epsilon>0\). The mean is over random placements of explicitly
constructed blocks. On the same matrix at least \(h-2r\) Gram
eigenvalues equal \(h\), where \(h=n-o(n)\) is its Paley seed order
and \(r=o(n)\) is the number of expanded coordinates.
[Joint energy and eigenvalue bounds](dyadic_tournament_designs.md).

The following elementary argument already proves that every fixed
power of two works at every sufficiently large multiple of four.
Linnik's theorem alone gives an absolute positive power of \(n\)
in the first conclusion. The stronger exponent above uses a uniform
prime-counting estimate and Kneser's addition theorem.

The construction starts with a Paley matrix. It replaces one row and
column by a symmetric design, increasing the order while preserving
both Gram congruences. The choice of two admissible increments, with
greatest common divisor equal to the modulus, gives the threshold.
The direct sum is due to Lee and Szöllősi. Kuperberg used repeated
extensions for odd moduli. We use the sign core directly so that the
calculation also works when the order and modulus share a factor.
[Lee and Szöllősi](https://arxiv.org/abs/1307.1981) and
[Kuperberg, Lemmas 3.5 and 4.4](https://arxiv.org/pdf/1409.0148).

## Replacing one coordinate

Fix \(K=4M\), where \(M\ge2\) is a power of two. Suppose \(H\) is
a symmetric sign matrix of order \(h=4u\) with \(H^2\equiv hI\pmod K\).
Multiply by its top left entry and conjugate by diagonal signs to make
the first row and column all ones. Write \(C\) for the core after their
removal. Its row and column sums are \(-1\pmod K\). The inner product of
two distinct rows is also \(-1\pmod K\).

Let \(D\) be a symmetric zero-one matrix of order \(v\equiv1\pmod K\),
with common row sum \(k\equiv1\pmod{2M}\). For any two distinct rows
with intersection size \(b\), suppose \(k-b\equiv u\pmod M\).
Then
\[
            H'=\begin{pmatrix} C&J\\J&2D-J\end{pmatrix}
\]
is symmetric of order \(h'=h+v-1\) and satisfies \((H')^2\equiv h'I\pmod K\).
Here and below each \(J\) has the size of its block. Two old rows have
inner product congruent to \(v-1\). An old and a new row give
\(2k-v-1\pmod K\). Two new rows have ordinary inner product
\(h'-4(k-b)\). All three vanish modulo \(K\). Since \(h'\equiv h\pmod K\),
we may normalize again and repeat any of the extensions for this class.

For \(p\equiv3\pmod4\) prime there is a symmetric normalized Paley seed
at order \(p+1\). In the usual normalized Paley matrix the finite core
has entries \(f(y-x)\), where \(f\) is the quadratic character away
from zero and \(f(0)=-1\). Relabelling just its finite columns by
\(y\mapsto-y\) gives the symmetric core \(f(-y-x)\).

## Two polynomial-size increments suffice

First take \(n=4m\) with \(m\) odd. Choose a prime \(w\equiv n-1\pmod K\).
For each prime \(q\equiv w^{-1}\pmod K\), both \(w,q\) are \(3\pmod4\).
The inserted design has \(v=wq\) and degree \(k=(v+1)/2\). It is
obtained from two Paley tournaments. Multiplying by a column
permutation makes its incidence matrix symmetric. Its two possible
values of \(4(k-b)\) are
\[
                          w+1,\qquad w(q+1).
\]
Both are congruent to \(n\pmod K\). This gives one increment
\(s(q)=wq-1\) per prime \(q\) and a starting seed of order \(w+1\).
The [design calculation](dyadic_tournament_designs.md) derives both
intersection sizes.

Choose \(q_1\) prime with \(wq_1\equiv1+K\pmod{2K}\). Then
\(a=(wq_1-1)/K\) is odd and coprime to \(w\). Choose \(q_2\) prime
with \(wq_2\equiv1\pmod K\) and \(wq_2\equiv2\pmod a\). The Chinese
remainder theorem gives a reduced prime progression, including when
\(a=1\). It follows that \(b=(wq_2-1)/K\) is coprime to \(a\).
Every integer at least \((a-1)(b-1)\) is a nonnegative combination of
\(a,b\). Indeed the multiples \(0,b,\ldots,(a-1)b\) represent all
residues modulo \(a\), and an integer in a given residue smaller than
its representative is at most \((a-1)b-a\).
Thus all orders in the original residue class above
\[
                         w+1+K(a-1)(b-1)                         \tag{1}
\]
are reached. For fixed \(K\), Dirichlet's theorem alone suffices here.

Linnik's theorem gives absolute constants \(A,L\), with \(L\ge1\), for
which the least prime in a reduced class modulo \(t\ge2\) is at most
\(At^L\). Consequently \(w,q_1\ll K^L\), \(a\ll K^{2L-1}\),
\(q_2\ll(Ka)^L\ll K^{2L^2}\), and \(b\ll K^{2L^2+L-1}\).
The threshold in (1) is \(O(K^{2L^2+3L-1})\), uniformly in the odd residue
\(m\bmod M\).
[Xylouris, introductory statement of Linnik's theorem](https://www.impan.pl/shop/publication/transaction/download/product/83078).

## The remaining orders and nonsingularity

Write \(n=2^e(4u)\) with \(u\) odd. If \(K\nmid n\) then \(2^e<K\),
so it is enough to assume \(n\ge C K^{2L^2+3L}\) to apply the
odd-index bound to \(4u\). Tensor the result with the symmetric
Sylvester matrix of order \(2^e\). The Gram congruence is preserved.
For any witness in this case, put \(t=v_2(n)\). The integer matrix
\(Y^2/2^t\) reduces to the identity modulo two, so its determinant is
odd and \(Y\) is nonsingular over the rationals.

If \(K\mid n\), write \(n=2^t u\) with \(u\) odd. Tensor the symmetric
Sylvester matrix of order \(2^t\) with \(J_u-2I_u\). Its squared
matrix is divisible by \(2^t\). The eigenvalues of the odd-order
factor are \(u-2\) on the ones vector and \(-2\) on its orthogonal
complement, so it is nonsingular, including at \(u=1\).

For each sufficiently large \(n\), choose the largest power of two
\(K\) with \(CK^{2L^2+3L}\le n\). This gives
\(K\gg n^{1/(2L^2+3L)}\) and proves the theorem for any strictly
smaller positive exponent \(c\).

## An independent construction using projective space

A second family verifies the fixed-modulus conclusion using ordinary
symmetric designs. For \(m\) odd, take \(d=K\) and a prime
\(r\equiv m^{-1}\pmod M\). Index the rows and columns of \(D\) by
the points of projective \(d\)-space over the field with \(r\) elements.
Set \(D_{xy}=1\) when \(x\cdot y\ne0\). The test is independent of
representatives and is symmetric. Counting outside one hyperplane or
two distinct hyperplanes gives
\[
       v=1+r+\cdots+r^d,\qquad k=r^d,\qquad k-b=r^{d-1}.
\]
The increment \(s=v-1=r\prod_{0\le j<\log_2 d}(1+r^{2^j})\) is a
multiple of \(d\). Also \(r^d\equiv1\pmod K\) by Euler's theorem and
\(r^{d-1}\equiv m\pmod M\), as required.

Take one such prime \(r_1\). Choose a second prime in the same class
modulo \(M\) that is \(1\) modulo every odd prime dividing \(s_1\).
For each of those odd primes the second increment is congruent to
\(d\), a power of two. The greatest common divisor \(g\) of the two
increments is therefore a power of two divisible by \(K\). In each
relevant residue class \(h\bmod g\), choose a Paley seed from a prime
\(p\equiv h-1\pmod g\). The two-coin argument now applies after
division by \(g\). This also explains termination of the independent
replay that accumulates primes until the increment gcd is a power of two.

## What remains for real orthogonality

At the prescribed order, earlier work gives a different sign matrix
with off-diagonal inner products bounded by \(n^{o(1)}\). Any integer
divisible by \(K\ge n^c\) and bounded in absolute value by
\(n^{o(1)}\) must eventually be zero. It would suffice to establish
these two properties on the *same matrix*. The present insertion
cannot do that on its own. In the tournament construction, two new
rows with the same outer coordinate have ordinary inner product
\(h'-(w+1)\). Since \(q\ge3\) and \(h'=h+wq-1\), this is strictly
positive and grows at least linearly in \(h'\). Normalization preserves
its absolute value. The [small-correlation construction](modular_transversal.md)
gives divisibility by eight.

For the joint construction one can make this comparison directly in
squared energy \(F=\|Y^2-nI\|_F^2\). At \(K\asymp n^{1/20}\),
Markov's inequality gives \(\Pr(F\le n^{29/10})\to1\) by taking
\(\epsilon<29/10-431/150\) in the expectation bound. For any nonzero
two-sided modular Gram error the unrestricted sign-matrix gap gives
\(n<\sqrt F+F/K^2\). Its boundary is asymptotic to \(nK^2\)
in this range, or order \(n^{11/10}\). This explains quantitatively
why the probability estimate falls short of certifying zero.
[Gram gap on unrestricted sign matrices](signed_gram_threshold.md).

Eliahou and Kervaire constructed 32-modular matrices at every admissible
order. Egan and coauthors report Eliahou's announcement for modulus 64
and ask whether modulus 128 works at every such order. The
[all-orders proof](finite_mod128.md) answers this question affirmatively.
For each higher fixed power of two, the theorem here gives both Gram
congruences at every sufficiently large multiple of four.
[Eliahou and Kervaire](https://morfismos.cinvestav.mx/sites/default/files/Upload/vol07-n2-2.pdf)
and [Egan, Kotsireas, London and Ó Catháin, §5.4](https://arxiv.org/pdf/2610.27175).

The [integer replay](../code/dyadic_modular_orders.py) distinguishes
symbolic coverage bounds from literal sign matrices. Add
`--family projective` for the projective calculation. For the tournament
calculation, run from the repository root with `python -m theory.code.dyadic_modular_orders --modulus 128`.
