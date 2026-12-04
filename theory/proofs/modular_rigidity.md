# Exactness at and above an odd quarter-order modulus

Let \(4\mid n\) and \(H\in\{\pm1\}^{n\times n}\). Write \(MH(n,M)\)
for the row-Gram condition \(HH^T\equiv nI\pmod M\).
Two sign rows or columns are called proportional when they are equal
or negatives of one another.

**Theorem.**

1. If \(M\) is odd and \(M>n/4\), every \(MH(n,M)\) is already a
   real Hadamard matrix. No rank assumption is needed.
2. If \(n=4m\), with odd \(m>1\), an \(MH(n,m)\) with no proportional
   row pair **and** no proportional column pair is already Hadamard.
   In particular this holds whenever \(H\) is nonsingular over
   \(\mathbb R\) (equivalently over \(\mathbb Q\)).

This is an exactness theorem for a supplied matrix, not a construction
of that matrix. In particular, no all-order existence claim follows.
No novelty claim is made.

## Proof by a pair of rows

Every off-diagonal row inner product is even. If it is divisible by an
odd \(M\), it is therefore divisible by \(2M\).

First suppose \(M>n/4\). If a nonzero row inner product exists, then
\(4M>n\) forces its value to be \(2M\) or \(-2M\).
Negate one of the two rows if needed and call them \(x,y\), with
\(x\cdot y=2M\). Their disagreement set \(S\) has size
\[
                         d=n/2-M.
\]
This integer is positive and odd: \(n/2\) is even and \(M\) is odd,
so equality \(2M=n\) is impossible. Also \(d<M\).
For any third row \(z\), the two off-diagonal modular conditions give
\[
 2\sum_{j\in S}z_jx_j=z\cdot x-z\cdot y\equiv0\pmod M.
                                                               \tag{1}
\]
Since \(M\) is odd, the sum is divisible by \(M\). Its absolute value
is at most \(d<M\), so it must be zero. But it is a sum of an odd
number of signs, a contradiction. There is a third row because
\(n\geq4\). Thus all off-diagonal row inner products vanish.

At the boundary \(n=4m\), off-diagonal row inner products are among
\(0,\pm2m,\pm4m\). The values \(\pm4m\) give proportional rows, so
are excluded by hypothesis. If a value \(\pm2m\) occurs, orient its
two rows \(x,y\) to have inner product \(2m\). Now \(|S|=m\).
For every other row \(z\), (1) says the sum over \(S\) is divisible
by \(m\). It is odd and has absolute value at most \(m\), so is
\(+m\) or \(-m\). Hence \(z_jx_j\) is constant as \(j\) varies in
\(S\). The same constancy holds for \(z=x\) and \(z=y\), with
values \(+1\) and \(-1\).

Consequently all columns indexed by \(S\) are proportional:
for \(j,k\in S\),
\[
                         H_{\cdot j}=x_jx_k H_{\cdot k}.
\]
Since \(m>1\), there are at least two such columns, contradicting
the other hypothesis. Thus the boundary case also has
\(HH^T=nI\). Nonsingularity excludes both types of proportional pair,
proving the stated consequence.

## Boundaries and scope

The threshold is sharp even for nonsingular sign matrices. For every
odd \(M\), the matrix \(J_n-2I_n\) at \(n=4M+4\) is nonsingular,
is \(MH(n,M)\), and is not Hadamard:
\[
 (J_n-2I_n)(J_n-2I_n)^T=4I_n+(n-4)J_n.
\]
Here \(M=n/4-1\), immediately below the threshold.

At \(m=1,n=4\), a one-entry perturbation \(A_4\) of \(H_4\) is
nonsingular and non-Hadamard, while the congruence modulo one is
automatic. The all-one matrix shows why collisions or singularity
cannot simply be ignored at \(n=4m\).
Oddness is essential: for any supplied even-order Hadamard \(H_q\),
\(H_q\otimes A_4\) is a nonsingular non-Hadamard \(MH(4q,q)\).
Powers-of-two \(q\) supply an explicit infinite family of even-modulus
boundary counterexamples.

The proof uses no lattice classification, completion theorem, assumed
target Hadamard, or finite search. The earlier ADE proof of the
nonsingular odd-boundary case is preserved under
`recovery/modular-finish-20261130/geometry/ALTERNATIVE_ADE_PROOF.md`
on the local safety branch described in the research review.
Producing matrices at the required growing modulus remains a separate,
unproved source-construction problem.
