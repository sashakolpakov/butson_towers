# A uniform pair-failure bound with exponent \(0.693\)

At every sufficiently large multiple of four \(n\), there is an
\(n\)-by-\(n\) real sign matrix \(X\) such that
\[
                    p_r(X),p_c(X)=O(n^{-0.693}).
\]
Here \(p_r\) and \(p_c\) are the fractions of unordered pairs of
distinct rows and columns, respectively, with nonzero inner product.
The same \(X\) has rank at least \(n-O(n^{0.9985})\).
The construction uses a single Spence field of size 29. We repeat the
corner a bounded number of times to meet the congruence on its order.
An exact local calculation gives the probability that a pair can fail
on any of the selected sets of rows. [Weighted corner construction](weighted_pair_probability.md)

## Repeating a corner an odd number of times

Suppose \(n=Pm+\ell d\), where \(H_m,H_d\) are real Hadamard matrices,
\(P\) is even and \(\ell\) is a positive integer. The counting argument
works for every \(\ell\). We will choose a bounded odd value. Let \(A\)
be a \(P\)-by-\(P\) sign matrix with zero row and column sums. Form
\(B_0\) by listing rows of \(H_d\) with multiplicities \(w_i\), and
\(C_0\) by listing rows of \(H_d^{\mathsf T}\) with multiplicities \(v_i\).
Both lists have length \(m\). Repeat each table \(P\) times vertically
and \(\ell\) times horizontally to obtain \(B,C\), respectively. Put
\[
 X=\begin{pmatrix} A\otimes H_m&B\\ C^{\mathsf T}&J_\ell\otimes H_d\end{pmatrix},
\]
where \(J_\ell\) is the all-ones matrix. The balances of \(A\) give
\((A\otimes H_m)C=(A\otimes H_m)^{\mathsf T}B=0\).
Every upper row therefore has exactly \(\ell\) nonorthogonal lower
partners, one per copy of its native label. Within the upper block,
the contribution from \(BB^{\mathsf T}\) is still supported on pairs
with the same label in \(B_0\). The lower row Gram is
\[
 J_\ell\otimes
 \left(\ell d I_d+P H_d\operatorname{diag}(v)H_d^{\mathsf T}\right).
\]
Writing \(e(M)\) for the number of nonzero unordered off-diagonal pairs
in a symmetric matrix and \(e_r(X)\) for the row-failure count, we obtain
\[
\begin{split}
 e_r(X)\le {}&\ell Pm+m\binom P2+\sum_i\binom{P w_i}{2}\\
             &{}+d\binom{\ell}{2}
                +\ell^2 e\!\left(H_d\operatorname{diag}(v)H_d^{\mathsf T}\right).
\end{split}
\]
The column bound interchanges \(w,v\) and transposes \(H_d\).
These estimates allow a bounded choice of \(\ell\) without changing
their exponents.

If all weights are positive and \(A\) has rank \(P-1\), the rank
of \(X\) is exactly \((P-1)m+2d\). Indeed
\(\mathbf1_P^\perp\otimes\mathbb R^m\) contributes \((P-1)m\), and
\(\mathbf1_\ell^\perp\otimes\mathbb R^d\) lies in the kernel.
On the normalized constant directions in the two sets of copies the
matrix is
\[
 \begin{pmatrix}0&\sqrt{P\ell}\,B_0\\
    \sqrt{P\ell}\,C_0^{\mathsf T}&\ell H_d\end{pmatrix}.
\]
Both tables have column rank \(d\), so the kernel here consists of
\((y,0)\) with \(C_0^{\mathsf T}y=0\). This proves the rank formula.

## Cancellation on the binary sets

Set \(q=29\). In each of \(k\) Spence steps select the two row labels
\(0,1\). For a column with field coordinate \(x\), the chosen label
\(a\) acts on its incoming pair of signs by one of the matrices
\[
 Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
 F=\begin{pmatrix}1&0\\1&0\end{pmatrix},\qquad
 G=\begin{pmatrix}0&-1\\0&-1\end{pmatrix}.
\]
Call this matrix \(E_x(a)\). Use \(Z\) when \(x=a\), \(F\) when
\(\chi(x-a)=1\), and \(G\) when \(\chi(x-a)=-1\), where \(\chi\) is
the quadratic character. This is the Spence recurrence evaluated on a
single entry. For a pair of columns with coordinates \(x,y\), summing
over the two row choices acts on the tensor of incoming sign pairs by
\[
 T(x,y)=E_x(0)\otimes E_y(0)+E_x(1)\otimes E_y(1).
\]
Consequently a zero product \(T_k\cdots T_1\) makes the two columns
orthogonal on every selected \(2^k\)-element set, for all starter
labels and all outer design coefficients. The same calculation applies
to row pairs because the Spence matrices are symmetric. Independent
uniform labels give independent field coordinates at each step.
[Spence entry formula](spence_pair_reduction.md#a-set-of-columns-in-the-spence-construction)

When \(x,y\notin\{0,1\}\), the range of \(T(x,y)\) lies on the line
spanned by \(v=(1,1,1,1)^{\mathsf T}\). Call this a reset, including
when the image is zero. Its probability is \(a=(27/29)^2\).
Starting from \(v\), let \(c_j\) be the number of field-coordinate
words of length \(j\) whose first reset occurs at step \(j\) and whose
image survives, and let \(D_4\) count four-step words that survive
without a reset. Exact integer multiplication gives
\[
 (c_1,c_2,c_3,c_4)=(365,51968,5037396,513839984),\qquad D_4=114040640 .
\]
To replay the count, propagate the image of \(v\), dividing each
nonzero vector by its signed greatest common divisor. Drop zero
images and count first resets as they occur. For a single coordinate
\((E_x(0),E_x(1))\), the six types
\((Z,F),(F,Z),(F,F),(F,G),(G,F),(G,G)\)
have multiplicities \(1,1,6,7,7,7\). The first two are the collisions.
The other counts follow from the sums of \(\chi(x),\chi(x-1)\) and
\(\chi(x(x-1))\) over \(x\notin\{0,1\}\), each equal to \(-1\).
The exact replay runs from the repository root. [Transfer-count script](../code/spence_packet_renewal.py)

~~~sh
python3 -m theory.code.spence_packet_renewal
~~~

Let \(r_j\) be the probability of a surviving first reset at step \(j\)
from \(v\). For \(j\le4\) it is \(c_j/q^{2j}\). For longer words the
remaining wait to the next reset is geometric, and further zero
images can only lower the count. With \(\lambda=59/100>1-a\) we get
\[
 \sum_{j\ge1} r_j\lambda^{-j}
 \le \sum_{j=1}^4\frac{c_j}{q^{2j}\lambda^j}
       +\frac{D_4}{q^8\lambda^4}\frac{a}{\lambda-(1-a)}
 =\frac{8030158364830614518500}{8030453808744009592031}<1.
\]
If \(s_k\) is the survival probability from \(v\), conditioning
on the first reset gives
\(s_k\le(1-a)^k+\sum_{j=1}^k r_j s_{k-j}\).
The strict inequality above implies \(s_k=O(\lambda^k)\) by induction.
For an arbitrary initial state, the first reset either kills the
product or puts its whole range on the line of \(v\). The geometric
waiting time has finite \(\lambda^{-j}\)-weighted sum, so the probability
of a nonzero matrix product is also \(O(\lambda^k)\).
Finally \(59^{10000}58^{1297}<100^{10000}\). Hence the fraction
\(\rho\) of distinct pairs that can fail on any selected set on
either axis satisfies
\[
                         \rho=O\!\left(58^{-0.1297k}\right).
\]
Conditioning independent labels to be distinct costs at most \(d/(d-1)\).

## Choosing the two orders

Write \(n=4g u\) with \(u\) odd and \(g\) dyadic. Choose a dyadic
\(Q=n^{o(1)}\) large enough that every multiple of \(Q\) up to \(n\)
is a Hadamard order, by the dyadic existence bound.
For \(g\ge Q\) use that exact matrix. Otherwise \(g<Q\). Set
\[
 k=\left\lfloor\frac{0.6105\log n}{\log58}\right\rfloor,\quad
 L=2^k,\quad h=15\cdot29^k,\quad
 P=4^{\lfloor0.0015\log_4 n\rfloor},\quad d_*=n^{0.693}.
\]
Choose the unique odd \(\ell\in[1,15]\) satisfying
\(\ell h\equiv9u\pmod{16}\). Then \(u/(\ell h)\equiv9\pmod{16}\).
It has a square root equal to three modulo eight at every higher
dyadic modulus. Indeed a lift from \(2^e\) to \(2^{e+1}\) can toggle
the new bit by adding \(2^{e-1}\) to the old odd root for \(e\ge4\).
Use the resulting odd residue class modulo \(M=4PQ\).

There is a prime \(s\) in this class between \(x\) and \(2x\), where
\(x=\sqrt{d_*/(4gh)}\). Here \(x\ge n^{0.09}\) and \(M\le n^{0.002}\)
for all sufficiently large \(n\), since
\(0.6105\log29/\log58<0.507\) and \(g,Q=n^{o(1)}\).
In particular \(x/\phi(M)\ge x^{9/10}\). The prime number theorem for
prime-power moduli applies since \(9/10>17/30\), and higher prime
powers contribute \(O(\sqrt x\log^2x)\), less than the main term.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)
· [Dyadic existence bound](symmetric_hadamard_orders.md)

Take \(d=4gs^2h\), so \(d_*\le d\le4d_*\).
The prime \(s\equiv3\bmod8\) supplies T-matrices of order \(s^2\).
Substituting the size-\(h\) Turyn–Spence quadruple for the variables
of the corresponding orthogonal design and tensoring by \(H_g\)
gives \(H_d\). Also \(u-\ell h s^2\equiv0\pmod{4PQ}\), so
\(m=(n-\ell d)/P\) is positive and divisible by \(4Q\).
This supplies \(H_m\), even at orders \(n\equiv4\bmod8\).
[T-matrix theorem](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16)
· [Substitution and Gram calculation](spence_pair_reduction.md#a-set-of-columns-in-the-spence-construction)

Since \(s,h\) are odd, \(\gcd(d,L)\mid4g\mid m\). Also \(m/d\asymp
n^{0.3055}>L\), because \(0.6105\log2/\log58<0.105\).
Choose the largest integer \(b_0\le m/d\) satisfying
\(b_0d\equiv m\pmod L\). This gives \(b_0>0\) and
\(0\le m-db_0<Ld\). Assign this baseline to all labels. Distribute
the remaining \((m-db_0)/L\) units evenly among the \(d/h\) disjoint
selected sets, adding one to every label of a set per unit. The two
axes admit the same choice. The common baseline contributes a diagonal
Gram, and the excess has at most \(dL/h\) affected labels, each receiving
at most \(h\). Hence
\[
                  \sum_i w_i^2,\ \sum_i v_i^2\le m^2/d+dLh .
\]
[Multiplicity estimate](weighted_pair_probability.md#distributing-the-excess-copies)

The repeated-corner lemma now bounds each failure count by
\(O(nP+n^2/d+P^2dLh+d^2\rho)\). The powers of \(n\) in these four
terms are bounded respectively by
\[
             1.0015,\qquad 1.307,\qquad 1.3065,\qquad
             2(0.693)-0.1297(0.6105)=1.30681815.
\]
Dividing by \(\binom n2\) gives the stated probability bound.
A balanced sign \(A\) of rank \(P-1\) exists at the chosen powers
of four. The exact rank calculation then gives a deficit
\(m+(\ell-2)d=O(n^{0.9985})\) in the constructed branch.
Each upper row has \(\ell\) failed partners in the lower block
already. The unrestricted existence test for the entire square
requires a mixed pair probability strictly below \(1/(n-1)\).
[Balanced block](weighted_pair_probability.md#a-balanced-block-with-controlled-singular-values)
· [Strict pair threshold](gram_pair_threshold.md#a-one-pair-target-for-a-distribution-on-full-sign-matrices)
