# A power saving in row and column pair probabilities

For every sufficiently large multiple of four \(n\), there is a real
sign square for which
\[
                      p_r,p_c=O(n^{-69/100}).
\]
Here \(p_r,p_c\) are the probabilities that a uniformly chosen pair
of distinct rows or columns has nonzero ordinary inner product. Both
bounds apply to the same square. It can have rank \(n-O(n^{0.996})\),
with at least \(n-O(n^{0.996})\) singular values within relative
error \(O(n^{-0.001})\) of \(\sqrt n\). Its nuclear norm is at least
\((1-O(n^{-0.002}))n^{3/2}\).
A second parameter choice gives \(p_r,p_c=O(n^{-67/100})\) and the
stronger rank bound \(n-O(n^{1-(\log 2)/20})\). All logarithms are
natural. [Previous all-order exponent \(2/3\)](sparse_gram_blocks.md)

The corner is a Hadamard matrix of order comparable to \(n^{0.690}\).
In the rest of the square, we count failures by how often each of its
rows and columns is repeated. Inside the corner, the extra copies
come in sets. Two columns are orthogonal on every such set as soon as
one adjacent pair of their field coordinates meets a sign condition.

## Choosing multiplicities independently on both axes

Suppose \(n=Pm+d\), where \(H_m,H_d\) are real Hadamard matrices,
\(P\) is even and \(A\) is a \(P\)-square sign matrix with zero row
and column sums. Choose arbitrary nonnegative integer vectors \(w,v\)
of length \(d\), each summing to \(m\). Make an \(m\)-by-\(d\) table
\(B_0\) from the rows of \(H_d\), using label \(i\) exactly \(w_i\)
times. Make \(C_0\) independently from the rows of \(H_d^T\) with
frequencies \(v_i\). Set
\[
 M=A\otimes H_m,\qquad B=\mathbf1_P\otimes B_0,\qquad
 C=\mathbf1_P\otimes C_0,\qquad
 X=\begin{pmatrix}M&B\\ C^T&H_d\end{pmatrix}.
\]
There is no upper limit on an individual weight other than the total
\(m\). For \(P=2\) one can use the two opposite rows of the matrix
\(\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)\).
The number \(m\) of labels can vary independently of the corner width.
[Earlier weight construction](paired_corner_weights.md)

Write \(e(G)\) for the number of nonzero unordered off-diagonal entries
of a symmetric matrix. The numbers of failed row and column pairs obey
\[
\begin{aligned}
 e_r&\le Pm+m\binom P2+\sum_i\binom{Pw_i}{2}
                      +e(H_d\operatorname{diag}(v)H_d^T),\\
 e_c&\le Pm+m\binom P2+\sum_i\binom{Pv_i}{2}
                      +e(H_d^T\operatorname{diag}(w)H_d).
\end{aligned}                                                     \tag{1}
\]
In fact \(MC=M^TB=0\). The cross blocks \(BH_d^T\) and \(CH_d\)
each have exactly one nonzero entry per upper label, giving \(Pm\)
failures on each axis. In the upper row Gram,
\(MM^T=mAA^T\otimes I_m\) gives at most \(m\binom P2\) pairs.
The other term \(BB^T\) is nonzero exactly on matching labels, and
label \(i\) occurs \(Pw_i\) times. The corner Gram is exactly
\(dI_d+P H_d\operatorname{diag}(v)H_d^T\). Transposing proves the
second estimate.

## Sets of Spence directions with common orthogonal pairs

Take a prime \(q\equiv1\bmod4\), an integer \(k\ge1\), and the
Turyn starter followed by \(k\) Spence steps. Write
\(h=(q+1)q^k/2\), \(L=2^k\). For a prime \(s\equiv3\bmod8\) and a
power of two \(g\), the order-\(d\) matrix
\[
 H_d=H_g\otimes\sum_{a=0}^3 X_a\otimes A_a,\qquad d=4g s^2h,
\]
uses the four full orthogonal-design coefficients \(X_a\) at order
\(4s^2\) and the four Spence matrices \(A_a\). We use the
[entry formula and its Gram proof](spence_pair_reduction.md#a-set-of-columns-in-the-spence-construction).
The orthogonal design follows from the order-\(s^2\) T-matrices.
[Xia, Xia, Seberry and Zuo, Theorem 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16)

In \(H_d\) there are \(d/h\) disjoint sets of \(L\) row labels.
Fix one starter label. For each of the \(d/h\) outer labels, keep
that starter and let every one of the \(k\) field coordinates range
over the same two values \(0,1\). The transpose has a corresponding collection of column sets. A pair of
column labels may be tested for orthogonality on all the row sets at once,
since the same two field labels are used in every set.

## Distributing the excess copies

Suppose \(\gcd(d,L)\mid m\) and \(m/d>L\). Let \(b\) be the greatest
integer at most \(m/d\) with \(db\equiv m\pmod L\). Consecutive
solutions differ by \(L/\gcd(d,L)\), so \(b>0\) and \(0\le m-db<Ld\).
Give all \(d\) labels weight \(b\). Distribute the \((m-db)/L\)
remaining units as evenly as possible among the \(d/h\) disjoint row
sets. Each unit increases the weights of all \(L\) labels in its set
by one. Make the corresponding choice on column sets for \(v\).

There are fewer than \(d\) units. Each increase \(w_i-b\) is at most
\(h\), and at most \(dL/h\) labels receive any increase. Using the
fact that the mean minimizes the sum of squared deviations gives
\[
 \sum_i w_i^2=\frac{m^2}{d}+\sum_i(w_i-m/d)^2
              \le\frac{m^2}{d}+\sum_i(w_i-b)^2
              \le\frac{m^2}{d}+dLh .
\]
The same estimate holds for \(v\). The common weight contributes a
scalar matrix to the corresponding conjugate in (1). Suppose that
on either axis at most a fraction \(\rho\) of the distinct pairs
have nonzero inner product on any of the chosen sets. The union of
these potentially exceptional pairs is taken over all sets on that
axis. By (1),
\[
                  e_r,e_c=O(nP+n^2/d+P^2dLh+d^2\rho).            \tag{2}
\]

## Exact cancellation in consecutive field coordinates

Keep the field size fixed within each congruence class of target orders.
For incoming signs \((a,b)\) and packet label \(y\in\{0,1\}\),
the outgoing signs at field coordinate \(x\) are
\[
 \left(\frac{a-b}{2}+\frac{a+b}{2}(\chi(x-y)+{\bf1}_{x=y}),\quad
       \frac{a-b}{2}+\frac{a+b}{2}(\chi(x-y)-{\bf1}_{x=y})\right).
\]
At \(x\notin\{0,1\}\) the outgoing signs agree for either choice of
\(y\), whatever signs entered the step. If the incoming signs already
agree, both are multiplied by \(\chi(x-y)\). All later steps preserve
a common change of sign of their two inputs. This holds for either
of the two pairs of Spence matrices in the quadruple.

Take independent uniform column labels. Call a field coordinate safe if
it avoids \(0,1\). At such an \(x\), the two choices of \(y\) give
the same multiplier if \(\chi(x(x-1))=1\) and opposite multipliers
if \(\chi(x(x-1))=-1\).

Suppose the current coordinates of the two columns are safe and have
opposite character signs. Only the column with sign \(-1\) needs its
*preceding* coordinate to be safe. In that column the incoming signs
already agree, so changing \(y\) from zero to one negates both outgoing
signs. In the other column the whole update is identical for the two
choices, regardless of the incoming signs. Later steps preserve this
sign reversal. Pairing the summands that differ at this one coordinate
cancels the inner product on every complete row set at once, for all
starter labels and outer coefficients. The symmetric inner matrices
give the same argument on the other axis.

For one column write \(s_0=(q-2)/q\) for the probability of a safe
coordinate. The character sum \(\sum_x\chi(x(x-1))=-1\) gives
probabilities \((q-3)/(2q)\) and \((q-1)/(2q)\) for safe coordinates
of signs \(+1\) and \(-1\), respectively. Thus the probability that
both current coordinates are safe with opposite signs is
\[
                  B=\frac{(q-1)(q-3)}{2q^2}.
\]

Track the number \(j\in\{0,1,2\}\) of safe coordinates in the
preceding pair. Discard a transition when the cancellation above
occurs. Each of the \(j\) previously safe columns has probability
\(B/2\) of being the current negative column with a positive partner.
These events are disjoint and their probabilities are independent of
the earlier coordinates. Hence row \(j\) of the surviving transition
matrix \(T_q\), with columns ordered by the new count, is
\[
              \bigl((1-s_0)^2,\ 2s_0(1-s_0),\ s_0^2-jB/2\bigr).
\]
Start at \(j=0\) before the first coordinate. The probability that
all \(k\) steps survive is \((1,0,0)T_q^k\mathbf1\). The
characteristic polynomial of \(T_q\) is
\[
              z\bigl(z^2-(1-B)z-(1-s_0)B\bigr).
\]
The quadratic has roots of opposite signs, and the positive root
\(\lambda_q\) has greater absolute value because \(1-B>0\).
Consequently survival has probability \(O(\lambda_q^k)\), uniformly
on our finite list of primes. Conditioning on distinct full labels
costs at most \(d/(d-1)\), so \(\rho=O(\lambda_q^k)\) in (2).

For all \(53\le q\le113\) we have \(\lambda_q<(2q)^{-23/200}\).
Indeed, the quadratic equation gives \(\lambda_q>1-B\) and
\[
 \lambda_q=1-B+\frac{(1-s_0)B}{\lambda_q}
       \le 1-B+\frac{(1-s_0)B}{1-B}
       \le \tfrac12+\frac4q,
\]
since \(B<1/2\) and \(1-B=1/2+2/q-3/(2q^2)\).
The logarithm of \((1/2+4/q)(2q)^{23/200}\) has derivative
\((23/200-8/(q+8))/q\). Its maximum on the interval is therefore
at an endpoint. At those endpoints the required strict inequalities
reduce to \(61^{200}<106^{177}\) and \(121^{200}<226^{177}\).

## Choosing the orders

Write \(n=4g u_0\), with \(g\) a power of two and \(u_0\) odd.
Choose \(Q=2^{\lceil C\log n/\log\log n\rceil}\) with \(C\) large
enough that every positive multiple of \(Q\) up to \(n\) is a
Hadamard order. This follows by applying the [dyadic existence
bound](symmetric_hadamard_orders.md) to its odd part. If \(g\ge Q\),
use the exact matrix of order \(n\). Otherwise \(g<Q=n^{o(1)}\).

In the residue classes \(18u_0-1\bmod32\), ordered as
\(1,5,9,13,17,21,25,29\), take respectively the primes
\(97,101,73,109,113,53,89,61\). For the exponent \(0.690\) put
\[
 k=4\left\lfloor\frac{0.61\log n}{4\log(2q)}\right\rfloor,\quad
 L=2^k,\quad P=4^{\lfloor 0.004\log_4 n\rfloor},\quad
 d_*=n^{0.690}.
\]
Then \(Lh=O(n^{0.61})\) and \(\rho=O(n^{-0.07015})\), since
\(h=(q+1)q^k/2\) and \(0.61\cdot0.115=0.07015\). In particular
\(h=O(n^{0.61})\) and \(L\le n^{0.61\log 2/\log 106}<n^{0.1}\).

For \(4\mid k\) one has \(h\equiv9u_0\bmod16\), since
\(q\equiv18u_0-1\bmod32\) and \(q^4\equiv1\bmod16\). Thus the odd
unit \(u_0/h\equiv9\bmod16\) has a square root \(s\equiv3\bmod8\)
modulo the dyadic modulus \(M=4PQ\). Starting with three modulo 16,
adding \(2^{e-1}\) to a root changes its square by \(2^e\) modulo
\(2^{e+1}\) for \(e\ge4\). Set \(x=\sqrt{d_*/(4gh)}\). For large
\(n\) we have \(x\ge n^{0.039}\) and \(M\le n^{0.005}\). These give
\(x/\phi(M)\ge x^{13/20}\). The prime number theorem for prime-power
moduli supplies a prime \(s\) in the lifted class in \((x,2x]\),
since \(13/20>17/30\). Higher prime powers contribute
\(O(\sqrt{x}\log^2x)\), less than the main term.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

Now \(d=4gs^2h\) is a Hadamard order in \((d_*,4d_*]\), and
\(m=(n-d)/P\) is a positive multiple of \(4Q\), hence also a
Hadamard order. As \(s,h\) are odd, \(\gcd(d,L)\) divides \(4g\),
which divides \(4Q\). Also \(m/d\asymp n^{0.306}>L\) for large
\(n\), so the common weight is positive. In (2) the successive
exponents of \(n\) in the four upper bounds are
\[
             1.004,\qquad 1.310,\qquad
             2(0.004)+0.690+0.61=1.308,\qquad
             2(0.690)-0.07015=1.30985 .
\]
Division by \(\binom n2\) gives \(p_r,p_c=O(n^{-0.690})\).

In this branch the leading term can also be read off from the repeated
directions. If two upper row labels have different \(m\)-indices
but the same row of \(H_d\) in \(B_0\), their inner product is \(d\).
The contribution of \(MM^T=mAA^T\otimes I_m\) vanishes between
the two indices. There are exactly \(P^2\sum_i\binom{w_i}{2}\)
such pairs. This is at least
\(P^2(m^2/d-m)/2\). For the upper bound in (1) the repeated-label
term is at most \(P^2(m^2/d+dLh)/2\); the other terms total
\(O(nP+d^2\rho)\). Since \(P^2dLh=O(n^{1.308})\),
\(d^2\rho=O(n^{1.30985})\), and \((Pm)^2/d\asymp n^{1.310}\),
we obtain
\[
       p_r=\frac{1+o(1)}{d},\qquad p_c=\frac{1+o(1)}{d}.
\]
The second calculation uses the column weights \(v_i\).
Thus the repeated directions alone exceed the desired number of
failed partners by a factor of order \(n/d\).

For the stronger rank estimate in the second statement, take instead
\(k=4\lfloor(\log n)/80\rfloor\), \(P=L=2^k\) and \(d_*=n^{0.67}\).
The same root construction works since \(h=O(n^{(\log113)/20})\),
\(x\ge n^{0.21}\), and \(4PQ\le n^{0.036}\) for large \(n\).
We again have \(\gcd(d,L)\mid m\) and \(m/d\gg L\). Moreover
\(Lh=O(n^{(\log226)/20})\) and
\(\rho=O(n^{-0.115(\log106)/20})\).
In (2), \(nP\), \(P^2dLh\), and \(d^2\rho\) are all \(O(n^{1.33})\);
\(n^2/d\) has exactly this order. The rank calculation below applies
to both parameter choices. In the constructed branch, each cross
block contains \(n-d\) failed pairs, so these counts alone exceed
the [mixed stopping budget](gram_pair_threshold.md) when added.

## A balanced block with controlled singular values

Both parameter choices give \(P=t^2\) with \(t\) a power of two.
Index rows and columns by the additive group of \(\mathbb F_t^2\).
Write \(\psi(z)=(-1)^{\operatorname{Tr}_{\mathbb F_t/\mathbb F_2}(z)}\)
and \(f(x,y)=\psi(xy)\). The convolution matrix \(A_0\) has entries
\(f(u-v)\). Its eigenvalue at the character \((x,y)\mapsto\psi(ax+by)\)
is \(t\psi(ab)\), by summing first over \(y\). In particular \(A_0\)
is Hadamard and its row sums are \(t\). We will turn exactly \(t/2\)
plus values of \(f\) into minus values. The resulting convolution
matrix \(A\) will have zero row and column sums.

Start with the set \(S_0=\{(x,x^5):\operatorname{Tr}(x^3)=0\}\).
It consists of plus values since \(\operatorname{Tr}(x^6)=
\operatorname{Tr}(x^3)\). For \(c=0,1\) set
\[
     W(a,b,c)=\sum_{x\in\mathbb F_t}\psi(ax+bx^5+cx^3).
\]
The character sum on \(S_0\) is
\((W(a,b,0)+W(a,b,1))/2\). We claim
\(|W(a,b,c)|\le4\sqrt t\) whenever \((b,c)\ne(0,0)\).
To see this, square the sum and substitute \(x+z\) for its second
argument. The sum over \(x\) vanishes unless
\[
 \operatorname{Tr}\bigl(bzx^4+bz^4x+czx^2+cz^2x\bigr)=0
 \quad\text{for every }x.
\]
By trace invariance under squaring and nondegeneracy of the trace
pairing, this requires
\[
                    bz+b^4z^{16}+c^2z^2+c^4z^8=0.
\]
Indeed, squaring the \(x^2\) term and taking fourth powers of the
linear terms in the trace rewrites it as the trace of this coefficient
times \(x^4\), and \(x\mapsto x^4\) is a bijection.
The displayed polynomial is nonzero of degree at most 16, so at most
16 shifts survive, each contributing at most \(t\) to \(|W|^2\).
For \(b=c=0,\ a\ne0\), character orthogonality instead gives \(W=0\).

Consequently \(|S_0|=t/2+O(\sqrt t)\), and every nontrivial
character sums to \(O(\sqrt t)\) on \(S_0\). Adjust \(S_0\) to
exactly \(t/2\) plus positions by deleting excess points or adding
unused plus positions in a fixed order. There are \((P+t)/2\) plus
positions in total. The adjustment changes each character sum by
\(O(\sqrt t)\). Flipping the signs on the adjusted set gives
\[
           \lambda_{0,0}(A)=0,\qquad
           \lambda_{a,b}(A)=t\psi(ab)+O(\sqrt t)
                        \quad ((a,b)\ne(0,0)).
\]
Thus \(A\) has rank \(P-1\) for all sufficiently large \(P\).

## Rank, singular values and nuclear norm

The baseline \(b\) is positive for the chosen parameters. Thus
\(B_0,C_0\) both have column rank \(d\), since every corresponding
Hadamard direction appears. Split the first \(Pm\) coordinates along
\(\mathbf1_P\) and its perpendicular space. On the latter tensor
subspace \(\mathbf1_P^\perp\otimes\mathbb R^m\), the border blocks
vanish on both axes. This summand therefore contributes \(m\)
singular values \(\sqrt m\,|\lambda_{a,b}(A)|\) for each nontrivial
character. On the remaining
\(m+d\) coordinates the block matrix is
\(\left(\begin{smallmatrix}0&\sqrt P B_0\\
\sqrt P C_0^T&H_d\end{smallmatrix}\right)\). Its kernel consists
exactly of \((y,0)\) with \(C_0^T y=0\). The rank of \(X\) is therefore
\((P-1)m+2d=n-m+d\). In this branch the square remains singular,
and ranks approach \(n\) in relative terms as \(P\to\infty\).

In the first parameter choice these \((P-1)m\) singular values
equal \(\sqrt{Pm}(1+O(P^{-1/4}))\). Here \(Pm=n-d\),
\(d/n=O(n^{-0.310})\) and \(P\asymp n^{0.004}\), which give the
stated relative error from \(\sqrt n\).

Write \(\|X\|_*\) for the sum of the singular values. Test its
variational formula against the matrix equal to
\((A_0\otimes H_m)/\sqrt{Pm}\) on the leading block and zero elsewhere.
This test has operator norm one. The entrywise inner product of
\(A_0\) and \(A\) is \(P^2-Pt\), since every row has precisely \(t/2\)
flips. As \(\langle H_m,H_m\rangle=m^2\), we obtain
\[
       \frac{\|X\|_*}{n^{3/2}}
       \ \ge\ \frac{(P^2-Pt)m^2}{\sqrt{Pm}\,n^{3/2}}
       =(1-d/n)^{3/2}(1-P^{-1/2}).
\]
In the branch where the order \(n\) itself supplies an exact
matrix, every singular value is \(\sqrt n\) and this normalized
nuclear norm is one.
