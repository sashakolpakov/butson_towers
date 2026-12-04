# Hadamard orders with a cubic iterated-logarithm exponent

There is an absolute constant \(C\) such that every positive odd integer \(q\)
admits real Hadamard matrices of order \(2^t q\) for every integer
\[
                 t\ge C(1+\log\log(3q))^3.                         \tag{1}
\]
In particular, every sufficiently large real \(x\) has a Hadamard order
in \((x,x+\exp(O((\log\log x)^3))]\). The result concerns ordinary real
Hadamard matrices. The construction also gives a binary complete
complementary code at every positive sequence length \(q\), with a
power-of-two width \(M\) satisfying \(\log M=O((1+\log\log(3q))^3)\).
All logarithms in the estimates are natural.

Using sums of three smooth numbers in the same identities gives the
smaller exponent \(2^{O(\sqrt{\log\log\log(16q)})}\) when combined
with low binary digit matching (using base-two logs). The planner below
constructs its cubic-bound recipe in time polynomial in the bit length.
[Smooth-summand proof](friable_packet_orders.md)

## Polynomial matrices with two signs per row

Write \(V^*(z)=V(z^{-1})^{\mathsf T}\). We use square polynomial
matrices \(V(z)=\sum_{j=0}^{a-1}V_j z^j\) of even order \(k\). The
indices have a balanced colouring \(\chi\) by zero and one, the same
on the rows and columns. We impose two conditions.

1. \(V^*V=2aI_k\). Since the matrix is square, also \(VV^*=2aI_k\).
2. Each coefficient \(V_j\) has precisely two nonzero entries in every
   row and column, each equal to \(+1\) or \(-1\). In each row the two occupied columns have
   opposite colours. In each column the two occupied rows have opposite
   colours.

Let \(\mathcal P_k\) be the possible lengths \(a\). We may always relabel
the two axes by the same permutation to match any prescribed balanced
colouring. Multiplication of paraunitary matrices with diagonal delays
is used in the construction of complementary sequences. We specify the
coefficient supports because they will also enter the final Hadamard
matrix. [Wang, Ma, Gong and Xue, §§3–6](https://arxiv.org/pdf/2001.04898).

Every dyadic length belongs to \(\mathcal P_2\). Given a binary Golay pair
\((p,q)\) of length \(g\), form
\[
    \begin{pmatrix}p&q\\-\widetilde q&\widetilde p\end{pmatrix},
    \qquad \widetilde p(z)=z^{g-1}p(z^{-1}).
\]
Its squared scale is \(2g\), and the two index colours are distinct.
Golay pairs at dyadic lengths follow from the one-letter pair by
concatenating \((p,q)\) and \((p,-q)\). Tensoring the polynomial
matrix with an identity shows that all dyadic lengths also belong
to \(\mathcal P_k\) for every even \(k\).

**Product.** If \(a,b\in\mathcal P_k\), then \(2ab\in\mathcal P_k\).
Choose witnesses \(A,B\) with the same colouring and put
\[
          A(z^{2b})\,\operatorname{diag}(z^{b\chi(j)})\,B(z).
\]
The squared scale is \(4ab\). A time index has a unique expression
\(2bi+be+j\), with \(0\le i<a,\ e\in\{0,1\},\ 0\le j<b\).
At this time each row of \(A_i\) selects just one intermediate index
of colour \(e\). The corresponding row of \(B_j\) has two signs at
opposite colours. Reading the paths backwards proves the column
condition. Thus no coefficients have been added at an occupied entry.

**Addition.** If \(g\) is dyadic and \(h\in\mathcal P_k\), then
\(N=2g+h\in\mathcal P_{4k}\). Let \((p,q)\) be a dyadic Golay pair of
length \(g\), and put
\[
  P=p+z^{g+h}q,\qquad Q=p-z^{g+h}q.
\]
These words occupy the two exterior intervals of length \(g\), with
the central interval of length \(h\) empty. They have total squared
norm \(4g\). For all matrices and scalars in this construction use
the same reversal \(T^\#=z^{N-1}T^*\). Put
\[
 G=\begin{pmatrix}P&Q\\-Q^\#&P^\#\end{pmatrix},\qquad
 A=G\otimes I_k,\qquad B=I_2\otimes z^g V(z),
 \qquad V\text{ a witness for }h.
\]
The exterior and central intervals are each invariant as sets under
reversal. Both \(A^*A=4gI\) and \(B^*B=2hI\) also hold in the reverse
order. Operators from the two tensor factors commute, including their
adjoints. Therefore
\[
             \begin{pmatrix}A&B\\-B^\#&A^\#\end{pmatrix}^{\!*}
             \begin{pmatrix}A&B\\-B^\#&A^\#\end{pmatrix}=2NI .
\]
For instance, the upper cross term is \(A^*B-BA^*=0\).
On an exterior tap only the diagonal blocks are active. On a central
tap only the off-diagonal blocks are active. Colour a triple of indices
\((e,i,j)\) by \(i+\chi(j)\bmod 2\), where \(e\) is the outer block bit
and \(i\) is the Golay matrix bit. The two neighbours differ in \(i\) on
an exterior tap, and have opposite old colours on a central tap. This
works on both axes, including in the transposed blocks.

## Spacing with constants uniform in the depth

Set \(k_r=2\cdot4^r\), \(\alpha_r=r/(r+1)\). We prove that there is
an absolute \(\kappa>0\) such that for every \(r\ge1\) and every real
\(x\ge1\) there is \(L\in\mathcal P_{k_r}\) with
\[
   0\le x-L\le x\exp(-d_r(\log x)^{\alpha_r}),\qquad
                     d_r=\frac{\kappa}{r+1}.                       \tag{2}
\]
Here the factor multiplying a current length at tier \(r+1\) is
\(2(2g+b)=4g(1+b/(2g))\), by addition followed by the product.
We reserve the dyadic factor \(4g\) and choose \(b\in\mathcal P_{k_r}\)
to correct the ratio.

Take \(J=\log x\). Start with the largest dyadic length at most \(x\),
and let \(u\) denote the logarithm of the ratio still to be supplied.
If it is zero we are done. Otherwise \(0<u<\log 2\), so
\(H=\log(1/u)\ge H_0=-\log\log 2>0\). For any desired \(w\ge0\),
choose dyadic \(g\ge1\) so that
\[
         e^w\le G=2g(e^u-1)\le 2e^w .
\]
Successive positive dyadic choices double \(G\), and at \(g=1\) its
value is at most two. The cost satisfies
\[
                  \log(4g)\le w+H+\log4.                          \tag{3}
\]
Choose \(b\le G\) by (2) at the lower tier. Concavity of the logarithm
gives
\[
 0\le u-\log(1+b/(2g))\le(1-b/G)u
              \le u\exp(-d_r w^{\alpha_r}).
\]
Thus the new \(H\), when finite, has increased by at least
\(d_r w^{\alpha_r}\).

To start at tier one, use dyadic \(b\) just below \(G\), so that
\(b/G>1/2\), and choose \(w=H\). Each step increases \(H\) by at
least \(\log 2\) at a cost \(O(1+H)\). Reaching \(H\ge A\) costs
at most \(C_0(1+A)^2\), with an absolute constant. Taking \(A=c\sqrt J\)
for sufficiently small absolute \(c\) fits the available budget
\(\lfloor\log_2 x\rfloor\log2\) for large \(x\). The dyadic fallback
covers the remaining bounded range after reducing \(c\). This proves
(2) at tier one for all \(x\).

For the induction put \(\alpha=\alpha_r\), \(\beta=1/(2-\alpha)\),
and target \(H\ge A=d_{r+1}J^\beta\). If \(A\le\log2\) a dyadic
length suffices. Otherwise choose
\[
       w=\min\{rH,\ ((A-H)/d_r)^{1/\alpha}\}
\]
at every step with \(H<A\). Fix an absolute \(C>1+\log(4)/H_0\).
A full step, with \(w=rH\), costs at most \((r+C)H\). Up to the
target, its guaranteed increment is \(d_r(rH)^\alpha\). Since
\(v^{1-\alpha}\) is increasing, its cost is bounded by the integral
of \((r+C)v^{1-\alpha}/(d_r r^\alpha)\) between the old \(H\)
and the smaller of the new \(H\) and \(A\). At a shortened last
step,
\[
      w=w^\alpha w^{1-\alpha}
           \le (A-H)(rH)^{1-\alpha}/d_r .
\]
The same integral covers this \(w\), leaving only \(H+\log4\)
from (3). The procedure terminates since a full step increases \(H\)
by at least \(d_r(rH_0)^\alpha>0\), and a shortened step reaches the
target. Its total cost is bounded by
\[
 \frac{r+C}{d_r r^\alpha(2-\alpha)}A^{2-\alpha}+CA .              \tag{4}
\]

To fit (4) into the original dyadic reserve, divide its first term by
\(J\) and call the result \(F\). Since \(2-\alpha=1+1/(r+1)\),
\[
 \log F\le C/r+\frac{\log\kappa}{r+1}.
\]
Indeed \((1-\alpha)\log r\) from \((r+C)/r^\alpha\) is at most
\((1-\alpha)\log(r+2)\) from \(d_{r+1}^{2-\alpha}\). The remaining
factors \((r+1)/(r+2)\) and \(1/(2-\alpha)\) are at most one.
Choose \(\kappa\) small enough that \(F\le 1-1/(r+1)\) for all
\(r\ge1\), and that the tier-one estimate still holds. Since
\(A>\log2\), we may assume \(J\ge1\) by taking \(\kappa<\log 2\).
The final overhead and the floor loss together satisfy
\[
             CA/J+\log(2)/J\le (C+1)d_{r+1}\le1/(r+1)
\]
after reducing \(\kappa\) once more. The chosen costs therefore fit
in \(\lfloor\log_2 x\rfloor\log2\). Use the unspent dyadic factor
as the start and apply all the selected multipliers. The resulting
integer has \(0\le\log(x/L)\le e^{-A}\), which implies (2).

## A binary polynomial matrix at every exact length

Write a positive integer \(N=\sum_{i=1}^m h_i\) by greedily subtracting
lengths from (2). While the remainder exceeds one, its logarithm \(y\)
falls by at least \(d_r y^{\alpha_r}\), or the remainder is zero.
By concavity of \(y^{1-\alpha_r}\), the number of terms is at most
\[
                m\le 2+(r+1)d_r^{-1}(\log N)^{1/(r+1)}.             \tag{5}
\]
The constant covers a last remainder equal to one.

We need an addition rule that also works when the exterior length
comes from (2). Suppose \(V,W\) have lengths \(a,b\) and widths
\(k,l\), respectively. Choose a constant length-one matrix \(C\)
of width \(k\) with the same colouring as \(V\), and put
\[
 E=C\,\operatorname{diag}(z^{(a+b)\chi(j)})\,V(z).
\]
Its Gram is \(4aI\). On either exterior interval of integer times
\([0,a)\) or \([a+b,2a+b)\), a row of \(C\) has just one
intermediate index of the selected colour. That row of \(V\) supplies
two signed entries of opposite colours. A column of \(V\) gives the
same argument backwards. Outside these intervals \(E\) vanishes.
Now put \(A=E\otimes I_l,\ B=I_k\otimes z^a W\). Use the same block
matrix \(\left(\begin{smallmatrix}A&B\\-B^\#&A^\#\end{smallmatrix}\right)\)
as in the addition rule, with reversal at length \(2a+b\).
The tensor factors commute, the exterior and central intervals are
each invariant as sets under reversal, and the sum of the two index
colours modulo two works on each axis. This proves
\[
         a\in\mathcal P_k,\quad b\in\mathcal P_l
                 \quad\Longrightarrow\quad 2a+b\in\mathcal P_{2kl}.
\]

For any target length \(q\ge1\), start with a width-two matrix of
length \(b_0=1\) for odd \(q\) or \(b_0=2\) for even \(q\). Decompose
\(N=(q-b_0)/2\) by (5), using no summands when \(N=0\). Wrap each
\(h_i\) around the current length by the displayed rule. The resulting
matrix \(V\) has length exactly \(q\) and width \(M=2\prod_i(2k_i)\),
where \(k_i=k_r\) suffices for every summand. At
\(r=\lceil\log\log(3q)\rceil\), (5) gives \(m=O((1+r)^2)\).
Thus \(\log_2 M\le 1+m(1+\log_2 k_r)=O((1+r)^3)\).

Put a Walsh matrix of order \(M/2\) on each colour class in a
block-diagonal matrix \(D\). Each row of each coefficient of \(V\)
has one signed entry in each of the two classes. Consequently \(VD\)
has \(q\) consecutive coefficients consisting entirely of signs and
\((VD)^*(VD)=(VD)(VD)^*=qM I_M\). Equivalently its rows form a
binary complete complementary code of width \(M\) and exact length
\(q\), with both the autocorrelation and cross-correlation identities
holding aperiodically. Evaluating at the cyclic shift of order \(q\)
puts one binary coefficient matrix in every block and gives a real
Hadamard matrix of order \(Mq\).

For odd \(q\), Walsh doubling gives (1) at every larger exponent
and covers \(q=1\) as well. For the interval assertion take a single
sufficient exponent for all odd parts at most \(2x\) and use the
next multiple of its power of two strictly above \(x\).

The construction sharpens the explicit ordinary-order estimate
\(t=O(\log q/\log\log q)\) obtained from sums of scalar Golay lengths.
The improvement comes from retaining the polynomial matrices when
forming the final square. All odd parts are allowed, including primes.
For a prescribed odd part, (1) still leaves open whether exponent
two suffices. [Mark, Theorems 4.2 and 6.1](https://aixiv.online/pdf/2611.00465)

There is a reason we let the width grow. Fix any width bound \(K\).
The lengths produced from dyadic seeds using just the product and
addition rules in this proof number \(x^{o(1)}\) up to \(x\).
To see this, call a set \(S\) of positive integers summable if
\(\sum_{s\in S}s^{-\sigma}<\infty\) for every \(\sigma>0\).
Dyadic lengths have this property. If \(A,B\) are summable, so is
\(\{2a+b:a\in A,\ b\in B\}\), since
\((2a+b)^{-\sigma}\le a^{-\sigma/2}b^{-\sigma/2}\).
Finite unions and fixed positive integer rescalings preserve
summability. So does forming the multiplicative semigroup on a
summable generator set \(G\) of integers at least two. Its series is
bounded above by \(\prod_{g\in G}(1-g^{-\sigma})^{-1}<\infty\).

Induct on the available width. Every addition at that width uses
smaller-width inputs. Tensoring a smaller packet with an identity
preserves its length. After the change of variable \(a\mapsto2a\),
the same-width product rule becomes ordinary multiplication. Thus
all doubled lengths at the given width lie in a multiplicative
semigroup on summable generators, and the lengths themselves are
summable. Their count up to \(x\) is \(O_\sigma(x^\sigma)\) for
every \(\sigma>0\), as claimed. Even allowing Walsh doublings,
there are only finitely many possible shifts by a power of two at
a fixed final dyadic exponent. A proof covering every odd part at
exponent two therefore needs a further construction or a way to
reduce the width of the resulting matrices. This count applies
only to the rules above.

At an arbitrary prescribed \(4\mid n\), take the larger order in the
interval bound and crop and repair its matrix. The binary core then
has energy at most \(n^2\exp(O((\log\log n)^3))\). No symmetry is
needed for this energy estimate. With the exact exponential guide at
inverse temperature one, the same bound holds with probability
tending to one after observing the diffusion for \(12\log(n-1)\)
and decoding with both margins. For orders in (1), taking inverse
temperature \((\frac12\log 2+\delta)n\) with fixed \(\delta>0\) gives
a stronger assertion. The construction supplies a zero-energy core,
so the finite-time chosen-pair failure probability at \(8\log(n-1)\)
is \(O(1/(n\sqrt{\log n}))\). The existence proof is the polynomial
matrix construction. [Crop estimate](cropped_core.md) ·
[Gibbs estimate](fixed_margin_diffusion_temperature.md) ·
[Finite-time pair estimate](fixed_margin_diffusion.md#how-much-observation-time-recovers-the-binary-core)

## Symmetric orders from the same polynomial matrices

The coefficient colouring also gives a symmetric conclusion. For every
odd \(q\) we can construct symmetric Hadamard matrices of order \(2^tq\)
for every
\[
             t\ge\exp\!\left(C\sqrt{1+\log\log(3q)}\right)
\]
with an absolute constant \(C\). Indeed, for a witness of length
\(h\in\mathcal P_{k_r}\), let \(e\) indicate the columns of colour
zero. Every coefficient of each of the \(k_r\) words in \(V(z)e\) is
a sign, and their total squared norm is \(2h\,e^{\mathsf T}e=k_rh\).
Thus they are an aperiodically complementary family.

Put \(b=k_r/2\) and write \((q-1)/2=bN+s\) with \(0\le s<b\).
Apply (5) to \(N\) when \(N\ge1\), pair the words within each family
and add \(s\) one-letter Golay pairs. The resulting number of pair
intervals is at most
\[
             O\!\left(k_r[1+(r+1)^2(\log(3q))^{1/(r+1)}]\right).
\]
The reflected-interval construction makes a symmetric Hadamard matrix
at odd part \(q\) with dyadic exponent at most sixteen times this
count plus one. Joint complementarity supplies precisely the sum of
the norms required there. Take
\(r=\lceil\sqrt{1+\log\log(3q)}\rceil\) and use \(k_r=2\cdot4^r\).
Walsh matrices cover \(q=1\) and every larger exponent.
[Symmetric reflected-interval construction](symmetric_hadamard_orders.md#the-cyclic-construction)

## Replaying the construction

From the repository root, the following command prints an integer
certificate for a positive odd part \(q\). Use `--length` for the binary
polynomial matrix at any positive length. The default depth grows
as \(\log\log q\). The optional flag `--verify` expands feasible
polynomial matrices and checks all lags of both Laurent Grams. The
arithmetic planner uses standard Python. For the dense verification
use the repository's Python environment with NumPy.

~~~sh
.venv/bin/python -m theory.code.complementary_matrix_lengths --odd-part "$q"
~~~

To find a certified order strictly above an integer \(n\) and read an
entry without storing the matrix, use

~~~sh
python3 -m theory.code.complementary_matrix_lengths --above "$n" --entry 0 0
~~~

At each exponent \(j\) this checks the next multiple of \(2^j\) and
uses the actual odd part of that multiple. It stops when its
two-adic valuation pays for the certificate. The next Walsh order
always terminates the procedure, and (1) gives the stated gap with
the default depth. Other constructions can supply nearer orders.

The planner uses the exact rational residual \(\rho=x/L-1\) in place
of \(\log(x/L)\). With \(s=b/G\) its update is
\(\rho'=\rho(1-s)/(1+s\rho)\le\rho(1-s)\), so the proof of (2)
also works with \(H=\log(1/\rho)\). If initially \(\rho>1/2\),
one choice \(g=1,b=1\) puts it below \(1/2\) at cost \(\log4\).
When this cost exceeds the reserve, the initial target is bounded.
For the remaining steps \(H\ge\log2\), so the same integral estimate
absorbs this constant after reducing \(\kappa\). The first tier
uses \(w=H\) and subsequent tiers use the full \(w=rH\) as long
as the reserve permits. The last multiplier can use up to the
remaining reserve. Until the target \(A\) is reached, all the
preceding full steps and the shortened step in (4) fit together.
At that last step the planner therefore chooses at least as large a
\(g\) as the proof requires, and the lower-tier bound on the relative
error improves as \(G=2g\rho\) grows. All comparisons for \(g\)
use integer powers, including on recursive rational inputs.

The certificate can use narrower packets for pieces whose trees
terminate early. The final width is \(2\prod_i(2k_i)\), including
the width-two centre. The tests evaluate a literal binary block circulant and
check both full Grams as well as the constituent polynomial identities.
[Integer planner](../code/complementary_matrix_lengths.py) ·
[Coefficient construction](../code/complementary_matrix_packets.py) ·
[Checks of the literal coefficients and final matrix](../tests/test_complementary_matrix_packets.py)

Both finding such an order and reading a specified sign take a number
of bit operations polynomial in the bit length of the lower bound.
For the size estimate put \(J=\lfloor\log_2 x\rfloor\) at a node of
the length planner. A call on a middle piece has bound
\(G=2^{j+1}\rho<2^{j+1}\), while the parent spends \(j+2\) units
of its reserve for that call. Thus the sum of
\(1+\lfloor\log_2 G\rfloor\) over the children is at most \(J\).
Induction bounds the whole tree by \(J+1\) nodes. Every greedy piece
exceeds half its current bound, so the entire decomposition has
\(O((1+\log q)^2)\) nodes. Along a path, the denominator of a rational
bound is multiplied by at most \(q\) per level. The default depth is
\(O(1+\log\log(3q))\), and the integer powers used in the comparisons
have exponents of that same size. All intermediate integers therefore
have polynomial bit length.

For an entry, choose its cyclic coefficient and the colour of the
requested column. The indexed calculation traces the unique signed
neighbour of that colour through the product and addition rules.
A product visits each of its two factors once. A coefficient in an
addition uses only the exterior or the middle, according to the time.
At the end a Walsh sign is obtained by the parity of a bitwise inner
product. The calculation traverses at most the size of the certificate
and uses labels of \(O(\log q+\log M)\) bits. The interval search
tries at most \(1+\lceil\log_2(n+1)\rceil\) exponents.
[Indexed entry evaluator](../code/complementary_matrix_entries.py) ·
[Entry comparisons with dense matrices](../tests/test_complementary_matrix_entries.py)

## Four-channel quotients

At every length \(m\ge40\) there is a packet satisfying the short-interval
width bound for which a four-channel binary quotient at the inherited Gram
scale is impossible. The four directions may vary independently at each
position on both axes. The proof gives a linear test for a specified
quotient and an integer certificate shared by the whole family.
[Proof and replay](packet_fibre_obstruction.md)
