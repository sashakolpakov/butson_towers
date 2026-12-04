# Making both pair probabilities small in an unbalanced join

Let \(n\) run through the multiples of four. For every real function
\(L=L(n)\to\infty\) with \(L=n^{o(1)}\), there is a nonsingular square
sign matrix of order \(n\) such that
\[
      (n-1)p_c=L+o(1),\qquad
      p_r\le \frac{6+o(1)}{L^2}.                                  \tag{1}
\]
Here \(p_c,p_r\) are the fractions of unordered pairs of distinct columns
and rows, respectively, with nonzero inner product, and \(w\) is the
largest power of two at most \(L\). At orders congruent to four
modulo eight the row probability in this construction has order
\(L^{-2}\). The join can be transposed to exchange
the two probabilities.

The [near-half construction](join_pair_probability.md#reaching-the-pair-threshold-on-one-axis)
attains \((n-1)p_c=1+o(1)\). The independent sampling of its residual
columns makes \(p_r\) tend to one. The [coordinated two-source construction](coordinated_two_source_pairs.md)
uses two row classes in the smaller source to bring the row bound down
to \(1/8+o(1)\). Here we make the smaller source a vanishing fraction of
the order. The normalized column cost can grow as slowly as prescribed
while both probabilities tend to zero. For a fair choice of axis the
normalized failure probability is at least \(L/2+o(1)\) from the
columns alone. The strict existence threshold is one in this
normalization. Even the intermediate aim of obtaining
\((n-1)p_c=1+o(1)\) together with \(p_r=o(1)\) remains open.

## Choosing the two source orders

Put \(t=w^2\), \(W=wt\), and \(v=4\cdot3^j\), taking the least
\(j\ge0\) for which \(v\ge W\). Thus \(W\le v<3W\) for large \(n\),
and \(\gcd(W,v)=4\). Use Walsh matrices at orders \(w,t\) and the
[ordinary tripling construction](theta_lattice_completion.md) at order
\(v\). Normalize all three to have an all-plus first row.

We will choose a Hadamard order \(a\asymp n/w\) to within \(O((n/w)^{9/10})\)
of any specified \(a_*\asymp n/w\). At the same time \(b=n-a\) will have
a Hadamard matrix of the form \(H_w\otimes H_t\otimes H_v\otimes F\).
Let \(Q=2^{\lceil C\log n/\log\log n\rceil}\), with \(C\) sufficiently
large for the [dyadic existence bound](symmetric_hadamard_orders.md),
and put \(M=WvQ\). Seek \(a=c(p+1)\) for a prime \(p\), with \(c=1\)
when \(3\nmid n-1\) and \(c=2\) otherwise. The required residue is
\[
                       p\equiv n/c-1\pmod{M/c}.
\]
It is odd. In the second case \(n\equiv1\pmod3\), so \(n/2-1\equiv1\pmod3\).
The only prime divisors of \(M\) are two and three, hence both choices
give a reduced residue.

There is a prime in this class in \((x-x^{9/10},x]\), where
\(x=a_*/c-1=n^{1-o(1)}\). For clarity, the modulus \(m=M/c=x^{o(1)}\)
can have both prime divisors. Thorner and Zaman's short-interval prime
number theorem applies to arbitrary moduli. In their notation the
exceptional-zero factor satisfies \(\lambda\ge x^{-o(1)}\) by (1.2)
and (1.7), also when it is present. Thus \(\lambda x^{9/10}/\phi(m)
\ge x^{32/37+1/100}\) eventually, and \(\log x/\log m\to\infty\). Their
asymptotic for the sum of \(\log p\) over these primes has a positive
main term. [Thorner and Zaman, Theorem 1.1 and section 1.2](https://arxiv.org/html/2108.10878#S1)

For \(c=1\), Paley I gives \(H_a\). For \(c=2\), use Paley II when
\(p\equiv1\pmod4\), and double Paley I when \(p\equiv3\pmod4\).
Since \(M\mid b\), the order \(b/(Wv)\) is a multiple of \(Q\); the
dyadic bound supplies \(F\). Write \(d=b-a=n-2a\).

## Packing the columns of the larger source

At a fixed index of \(F\), the columns of \(H_b\) form a \(W\)-by-\(v\)
array whose first index consists of a pair of Walsh labels. Select
whole fibers of lengths \(W\) and \(v\) in these two directions.

Write \(d=x_0W+yv\), taking \(0\le y<W/4\) with \(yv\equiv d\pmod W\).
This congruence is soluble because \(4\mid d\) and \(\gcd(W,v)=4\).
Its solution gives \(x_0\ge0\) as \(Wv=n^{o(1)}\). Select \(x_0\)
disjoint fibers of length \(W\) and \(y\) disjoint fibers of length
\(v\), using separate indices of \(F\) for the two orientations. The
number of these indices needed is at most
\[
       \lceil x_0/v\rceil+\lceil y/W\rceil
                 \le d/(Wv)+2\le b/(Wv),
\]
because \(b-d=a\ge2Wv\) for all sufficiently large \(n\). Thus the
packing works even though \(d/b\to1\).

Let \(K\) be the \(d\) selected columns, and \(J\) the other \(a\).
To form the \(a\)-by-\(d\) sign matrix \(D\), split each selected
length-\(W\) fiber into its \(t\) subfibers of length \(w\), fixing the
\(H_t\) label. In every subfiber use one column of \(H_a\) at all its
positions. Assign the resulting \(u=t x_0\) subfibers as evenly as
possible over the \(a\) source columns. Assign the \(y\) length-\(v\)
fibers to distinct source columns, keeping one label throughout each
fiber. There are enough labels since \(y<W\ll a\).
Use the square
\[
                  Y=\begin{pmatrix}H_a&H_a&D\\J&-J&K\end{pmatrix}.
\]
The sums and differences of its first \(a\) pairs of columns span the
full top coordinate space and the bottom column space of \(J\).
The remaining columns project onto the independent columns of \(K\),
perpendicular to \(J\), giving full rank.

## Counting the two kinds of pairs

Write \(m_i\) for the total number of times source column \(i\) occurs
in \(D\). Exactly \(a\) pairs among the first \(2a\) columns fail,
and each of the last \(d\) columns fails against the two copies of its
source label. Among the last columns, a pair fails exactly when the
two source labels coincide, since the columns of \(K\) are orthogonal.
Consequently
\[
       e_c=a+2d+\sum_{i=1}^a\binom{m_i}{2},\qquad
       (n-1)p_c=\frac{2a+3d+\sum_i m_i^2}{n}.                  \tag{2}
\]

For two bottom rows their off-diagonal inner product in \(Y\) is the
negative of their inner product on \(K\), because \([J\ K]\) is a
Hadamard matrix. It vanishes if the two rows have different combined
Walsh labels and different \(H_v\) labels. For a top and a bottom row
only the last \(d\) positions contribute. The top word is constant on
each length-\(w\) subfiber and each length-\(v\) fiber. Thus the inner
product is zero whenever the bottom row has nonprincipal labels in
both \(H_w\) and \(H_v\). Put \(\alpha=a/n\). Counting ordered distinct
pairs gives
\[
  p_r\le\frac{a^2+b^2(1/W+1/v)+2ab(1/w+1/v)}{n(n-1)}
       \le \alpha^2+2\alpha(1-\alpha)/w+O(w^{-3}).               \tag{3}
\]

It remains to set the leading column cost. For integers \(s\ge1,h\ge0\),
let \(T_s(h)\) be the sum of squares of the occupancies when \(h\)
objects are assigned as evenly as possible to \(s\) places. If
\(j=\lfloor h/s\rfloor\) then
\[
                    T_s(h)=(2j+1)h-j(j+1)s.
\]
Use the same piecewise-linear formula for real \(s>0,h\ge0\). It is
continuous, with bounded slopes wherever \(h/s\le3\). In (2) the
length-\(w\) subfibers contribute \(w^2T_a(u)\) to the second moment
before the other fibers are assigned. Each of the \(y\) other fibers
adds \(v\) copies to a different label. An initial occupancy of \(O(w)\)
grows in squared size by at most \(O(wv+v^2)\). Thus their total
change in the second moment is \(O(Wv^2)\) whenever \(u/a\le3\).

Choose the target size of the smaller panel as follows:
\[
 \frac{a_*}n=
 \begin{cases}
  (w+3-L)/(2w+4), & w\le L\le w+1,\\[2pt]
  [3(w+1)-L]/[2(w+1)(w+2)], & w+1\le L<2w .
 \end{cases}                                                       \tag{4}
\]
The formulas agree at \(w+1\). Put \(d_*=n-2a_*\) and \(h_*=d_*/w\).
In the first range \(0\le h_*/a_*\le1\), so \(T_{a_*}(h_*)=h_*\).
In the second range \(1\le h_*/a_*\le2\), giving
\(T_{a_*}(h_*)=3h_*-2a_*\). In either range, direct substitution in
(4) gives
\[
               [2a_*+3d_*+w^2T_{a_*}(h_*)]/n=L.
\]
The prime interval changes \(a_*\) by \(O((n/w)^{9/10})\), and
\(|u-h_*|\le(2|a-a_*|+yv)/w\). In particular \(u/a\le3\) eventually.
The bounded slopes and (2) bound the change in the last display by
\[
           O\big((w^2(n/w)^{9/10}+Wv^2)/n\big)=o(1)
\]
because \(w=n^{o(1)}\).

In the first range of (4), \(L/w=1+o(1)\) and \(\alpha L\le3/2+o(1)\).
In the second range, putting \(z=L/w\in[1,2]\) gives
\(\alpha L=z(3-z)/2+o(1)\le9/8+o(1)\). Inserting these bounds into
(3) gives (1), since \((3/2)^2+3<6\) and \((9/8)^2+4(9/8)<6\).

When \(n\equiv4\pmod8\), we also have \(d\equiv4\pmod8\) because
\(4\mid a\). A top pair has inner product equal to its inner product
on \(D\). Each length-\(w\) subfiber contributes \(\pm w\) and each
length-\(v\) fiber contributes \(\pm v\). These lengths are multiples
of four, so every top pair has inner product \(d\bmod8\) and fails.
Thus \(p_r\ge a(a-1)/(n(n-1))\asymp L^{-2}\) in this residue class.

## Polynomial choices of the column cost

The same bound \(p_r\le(6+o(1))/L^2\) holds for every \(L\to\infty\)
with \(L\le n^\delta\), for each fixed \(0<\delta<13/133\), at the
column cost \((n-1)p_c=(1+o(1))L\). In the range \(\delta<13/163\)
we retain the finer estimate \((n-1)p_c=L+o(1)\). In particular
choosing \(L=n^\delta\) gives polynomial decay on both axes of the
same square.

Keep \(w\) and \(a_*\) as above. Take the dyadic \(t\) between
\(w\log n\) and \(2w\log n\), set \(W=wt\), and choose \(v\) as
before in \([W,3W)\). Thus \(M=WvQ=w^4n^{o(1)}\), and
\(a_*\asymp n/w\) exceeds \(2Wv\) throughout the stated range.
All fibers still fit, and the \(y<W\) rare ones use distinct labels.
Since \(W,v\gg w^2\log n\), their contribution to the bottom-pair
bound in (3) is \(o(w^{-2})\).

For this choice the modulus \(m=M/c\) has fixed radical six. In
Thorner and Zaman's Corollary 3.1, equation (3.2) gives a prime
number theorem with main term \(h/\phi(m)\) once this quantity is
at least \(x^{7/12+\epsilon}\), for fixed \(\epsilon>0\) and all
sufficiently large \(m\) of this radical. For the polynomial
parameters below, \(\log(mx/h)=O(\log x)\); the denominator in
the exponential error in (3.2) is \(o(\log x)\), so the relative
error tends to zero. In particular a prime in the required class
lies in \((x-h,x]\), where \(x=a_*/c-1\asymp n/w\).
[Thorner and Zaman, Corollary 3.1 and equation (3.2)](https://arxiv.org/html/2108.10878#S3.SS1)

First suppose \(\delta<5/53\). For relative precision, take
\(h=x/\log x\). Using \(\phi(m)\le M\),
the ratio of \(h/\phi(m)\) to \(x^{7/12}\) is bounded below by
\[
          n^{5/12-o(1)}w^{-53/12}
             \ge n^{(5-53\delta)/12-o(1)}.
\]
Its positive power of \(n\) supplies the required fixed \(\epsilon\).
The error in (2) caused by placing \(a\) in the interval is
\(O(w^2h/n)=O(w/\log n)=o(L)\). The floor and fiber errors are
\(O(Wv^2/n)=n^{6\delta-1+o(1)}\) or smaller, which is \(o(1)\)
throughout this range. Formula (4) and the same row count now give
the claimed relative estimate.

For additive precision with \(\delta<1/13\), choose a constant \(\kappa\) strictly between
zero and \((5-65\delta)/12\), and take \(h=n^{1-\kappa}/w^2\).
The corresponding lower bound for the prime theorem is
\[
       n^{5/12-\kappa-o(1)}w^{-65/12}
          \ge n^{(5-65\delta)/12-\kappa-o(1)} .
\]
Again the exponent is positive, while \(w^2h/n=n^{-\kappa}\).
The placement and fiber errors are now both \(o(1)\).

To reach the stated ranges, apply Chen, Gupta and Li's Corollary 1.4
with exponent \(\theta=17/30\). Its zero-free condition holds uniformly
for the moduli here. Indeed (3.1) of Thorner and Zaman, together with
their exclusion of an exceptional zero for sufficiently large moduli
of fixed radical six, gives a zero-free width
\(\gg (\log x\log\log x)^{-3/4}\) at every required polynomial height.
Multiplying this width by \(\log x\) gives a quantity tending to
infinity. The smooth-modulus clause of Corollary 1.4 also applies:
when \(h/\phi(m)\ge x^{\theta+\epsilon_0}\) for fixed \(\epsilon_0>0\),
the bounds \(h\le x\) and \(m/\phi(m)=3\) give
\(m\le3x^{13/30-\epsilon_0}\). All prime divisors of \(m\) are at
most three, hence below \(x^{13/30-\epsilon/2}/m\) on taking
\(\epsilon>0\) smaller than \(\epsilon_0\). The theorem counts prime
powers; their total contribution from exponents at least two is
\(O(\sqrt{x}\log^2 x)\), smaller than the main term. Its interval
starts at the left endpoint; replacing \(x\) in the application by
\(x-h\asymp x\) preserves the range. [Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1) · [Thorner and Zaman, (3.1) and (3.2)](https://arxiv.org/html/2108.10878#S3.SS1)

With \(h=x/\log x\), the lower bound for
\(h/(\phi(m)x^\theta)\) is now
\(n^{1-\theta-o(1)}w^{-(5-\theta)}\), a positive power of \(n\)
for \(\delta<(1-\theta)/(5-\theta)=13/133\).
For \(h=n^{1-\kappa}/w^2\) it is
\(n^{1-\theta-\kappa-o(1)}w^{-(6-\theta)}\). A small fixed
\(\kappa>0\) works for \(\delta<(1-\theta)/(6-\theta)=13/163\).
The same collision and placement estimates then apply.

## A lower bound for joins with even multiplicities

At \(n\equiv4\pmod8\) the same counting argument constrains a wider
class of joins. Allow any two Hadamard sources of orders \(a<b\), any
choice of the \(d=b-a\) columns of \(K\), and any signed copies of the
columns of \(H_a\) in \(D\). If each source column occurs an even
number of times in \(D\), then the mixed probability satisfies
\[
       p=\tfrac12(p_r+p_c)\ \ge\ (\tfrac34-o(1))n^{-2/3}.
\]
This bound is uniform in the two orders and all the assignments, for
\(4\mid a,b\). Averaging over joins with these properties preserves it.

Write \(m_i=2q_i\) and attach to top row \(r\) the sign
\(\sigma_r=\prod_{i:\,q_i\ {\rm odd}}(H_a)_{ri}\).
The inner product of different top rows \(r,s\) is
\[
 d-4\sum_{i:\,(H_a)_{ri}\ne(H_a)_{si}}q_i
 \equiv 4-4\mathbf1_{\{\sigma_r\ne\sigma_s\}}\pmod8 .
\]
All pairs in either sign class fail. Even when the classes have equal
size, that gives at least \(a(a-2)/4\) failed row pairs. Equation (2)
and \(\sum_i m_i^2\ge d^2/a\) count the columns. Adding, using
\(d=n-2a\), gives
\[
  n(n-1)p\ge \frac{a^2}{4}+\frac{n^2}{2a}-\frac{a+n}{2}
            \ge \frac34 n^{4/3}-\frac{a+n}{2}.
\]
The last inequality minimizes the first two terms at \(a=n^{2/3}\).
If all \(m_i\) are multiples of four, every top pair fails. Using
\(a(a-1)/2\) for the row count improves the leading constant to
\(3/2^{5/3}\), by minimizing \(a^2/2+n^2/(2a)\).
Thus changing the relative sizes of the two sources cannot take
even-multiplicity joins past the exponent \(2/3\) throughout the
multiples of four.
